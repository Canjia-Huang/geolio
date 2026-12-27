//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/9/19.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#include "mixed_integer_quadrangulation.h"
#include "miq_parameterization.h"
#include "nrosy_field.h"
#include <geolio/common/log.h>
#include <geogram/basic/geometry.h>
#include <limits>
#include <stdexcept>

namespace geolio
{
    MixedIntegerQuadrangulation::MixedIntegerQuadrangulation(
        const GEO::Mesh& mesh,
        GEO::Attribute<double>& mesh_fc_uv
        ) : mesh_(mesh), mesh_fc_uv_(mesh_fc_uv), surface_(mesh) {
        if (!mesh_fc_uv_.is_bound() || mesh_fc_uv_.dimension() != 2 ||
            mesh_fc_uv_.size() != mesh_.facet_corners.nb()) {
            LOG::Fail(std::invalid_argument("MIQ requires one UV pair per facet corner"));
        }
    }

    void MixedIntegerQuadrangulation::set_snap_boundary() {
        for (const auto& f : mesh_.facets) {
            for (GEO::index_t lv = 0; lv < 3; ++lv) {
                if (mesh_.facets.adjacent(f, lv) == GEO::NO_FACET) {
                    hard_features.push_back({static_cast<int>(f), static_cast<int>(lv)});
                }
            }
        }
    }

    void MixedIntegerQuadrangulation::initialize_cross_field(
        const GEO::index_t vectors_nb_per_facet,
        const double* crosses
        ) {
        Eigen::MatrixXd first, second;
        const bool supplied = vectors_nb_per_facet > 0 && crosses != nullptr;
        if (supplied) {
            if (vectors_nb_per_facet > std::numeric_limits<std::size_t>::max() / 3 / mesh_.facets.nb()) {
                LOG::Fail(std::overflow_error("MIQ field stride exceeds addressable size"));
            }
            const std::size_t stride = 3 * static_cast<std::size_t>(vectors_nb_per_facet);
            first.resize(surface_.face_count, 3);
            second.resize(surface_.face_count, 3);
            for (const auto face : mesh_.facets) {
                const double* axes = crosses + stride * face;
                first.row(face) = Eigen::Map<const Eigen::RowVector3d>(axes);
                if (vectors_nb_per_facet > 1) {
                    second.row(face) = Eigen::Map<const Eigen::RowVector3d>(axes + 3);
                }
            }
        } else {
            validate_features();
            // Fix the global rotation on the first edge when no features constrain the field.
            const std::size_t count = hard_features.empty() ? 1 : hard_features.size();
            NRosyField solver(surface_);
            for (std::size_t index = 0; index < count; ++index) {
                const int face = hard_features.empty() ? 0 : hard_features[index][0];
                const int local = hard_features.empty() ? 0 : hard_features[index][1];
                solver.set_hard_constraint(
                    face, surface_.point(surface_.vertex(face, (local + 1) % 3)) -
                              surface_.point(surface_.vertex(face, local))
                );
            }
            first = solver.compute();
            second.resize(surface_.face_count, 3);
        }

        if (!supplied || vectors_nb_per_facet == 1) {
            // Extend planar input with z = 0, including for feature directions.
            for (const auto face : mesh_.facets) {
                const auto position = [&](int local) {
                    const auto point = surface_.point(surface_.vertex(face, local));
                    return GEO::vec3(point.x(), point.y(), point.z());
                };
                const GEO::vec3 normal = GEO::Geom::triangle_normal(position(0), position(1), position(2));
                const GEO::vec3 axis(first(face, 0), first(face, 1), first(face, 2));
                const GEO::vec3 tangent = GEO::cross(normal, axis);
                if (!(GEO::dot(tangent, tangent) > 0)) {
                    LOG::Fail(std::invalid_argument("MIQ requires a nonzero tangent direction"));
                }
                const GEO::vec3 partner = GEO::normalize(tangent);
                second.row(face) << partner.x, partner.y, partner.z;
            }
        }
        if (!first.allFinite() || !second.allFinite() || (first.rowwise().squaredNorm().array() <= 0).any() ||
            (second.rowwise().squaredNorm().array() <= 0).any()) {
            LOG::Fail(std::invalid_argument("MIQ requires finite nonzero cross directions"));
        }
        PD1_.swap(first);
        PD2_.swap(second);
    }

    void MixedIntegerQuadrangulation::validate_features() const {
        for (const auto& feature : hard_features) {
            if (feature.size() != 2 || feature[0] < 0 || feature[0] >= surface_.face_count || feature[1] < 0 ||
                feature[1] >= 3) {
                LOG::Fail(std::invalid_argument("MIQ hard feature must identify a triangle and local edge"));
            }
        }
    }

    void MixedIntegerQuadrangulation::compute() {
        if (!mesh_fc_uv_.is_bound() || mesh_fc_uv_.dimension() != 2 ||
            mesh_fc_uv_.size() != mesh_.facet_corners.nb() || !(scale > 0) ||
            !std::isfinite(scale / surface_.diagonal) || !(scale / surface_.diagonal > 0) ||
            !std::isfinite(stiffness) || stiffness < 0 || iter < 0 || local_iter < 0) {
            LOG::Fail(std::invalid_argument("Invalid MIQ output binding, scale, stiffness or iteration count"));
        }
        if (PD1_.rows() != mesh_.facets.nb()) {
            initialize_cross_field();
        } else {
            validate_features();
        }

        Eigen::MatrixXd UV;
        Eigen::MatrixXi FUV;
        geolio::miq::miq(surface_, *this, PD1_, PD2_, UV, FUV);

        for (const auto face : mesh_.facets) {
            for (GEO::index_t local = 0; local < 3; ++local) {
                const auto corner = mesh_.facets.corner(face, local);
                mesh_fc_uv_[2 * corner] = UV(FUV(face, local), 0);
                mesh_fc_uv_[2 * corner + 1] = UV(FUV(face, local), 1);
            }
        }
    }

    void MixedIntegerQuadrangulation::get_cross_field(std::vector<double>& crosses) {
        if (PD1_.rows() != surface_.face_count || PD2_.rows() != surface_.face_count) {
            LOG::Fail(std::logic_error("Initialize the MIQ cross field before reading it"));
        }
        crosses.resize(6 * mesh_.facets.nb());
        for (const auto face : mesh_.facets) {
            for (GEO::index_t axis = 0; axis < 3; ++axis) {
                crosses[6 * face + axis] = PD1_(face, axis);
                crosses[6 * face + 3 + axis] = PD2_(face, axis);
            }
        }
    }

}
