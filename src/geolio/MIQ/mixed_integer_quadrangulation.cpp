//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/9/19.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#include "miq.h"
#include "details/miq.h"
#include "details/nrosy.h"
#include <geolio/common/log.h>
#include <geogram/basic/geometry.h>
#include <limits>
#include <stdexcept>

namespace geolio
{
    MixedIntegerQuadrangulation::MixedIntegerQuadrangulation(
        const GEO::Mesh& mesh,
        GEO::Attribute<double>& mesh_fc_uv
        ) : mesh_(mesh), mesh_fc_uv_(mesh_fc_uv) {
        constexpr int limit = std::numeric_limits<int>::max();
        if (!mesh_.facets.are_simplices() || mesh_.facets.nb() == 0 || mesh_.facets.nb() > limit / 12 ||
            mesh_.vertices.nb() > limit / 2 || (mesh_.vertices.dimension() != 2 && mesh_.vertices.dimension() != 3)) {
            LOG::Fail(std::invalid_argument("MIQ requires a nonempty 2D or 3D triangle mesh within solver limits"));
        }
        if (!mesh_fc_uv_.is_bound() || mesh_fc_uv_.dimension() != 2 ||
            mesh_fc_uv_.size() != mesh_.facet_corners.nb()) {
            LOG::Fail(std::invalid_argument("MIQ requires one UV pair per facet corner"));
        }

        initialize_mesh_vectors();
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
        const bool supplied = vectors_nb_per_facet > 0 && crosses != nullptr;
        if (supplied) {
            if (vectors_nb_per_facet > std::numeric_limits<std::size_t>::max() / 3 / mesh_.facets.nb()) {
                LOG::Fail(std::overflow_error("MIQ field stride exceeds addressable size"));
            }
            const std::size_t stride = 3 * static_cast<std::size_t>(vectors_nb_per_facet);
            PD1_.resize(F_.rows(), 3);
            PD2_.resize(F_.rows(), 3);
            for (const auto face : mesh_.facets) {
                const double* axes = crosses + stride * face;
                PD1_.row(face) = Eigen::Map<const Eigen::RowVector3d>(axes);
                if (vectors_nb_per_facet > 1) {
                    PD2_.row(face) = Eigen::Map<const Eigen::RowVector3d>(axes + 3);
                }
            }
            if (vectors_nb_per_facet > 1) {
                return;
            }
        } else {
            validate_features();
            // Fix the global rotation on the first edge when no features constrain the field.
            const std::size_t count = hard_features.empty() ? 1 : hard_features.size();
            Eigen::VectorXi constrained(count);
            Eigen::MatrixXd directions(count, 3);
            for (std::size_t index = 0; index < count; ++index) {
                const int face = hard_features.empty() ? 0 : hard_features[index][0];
                const int local = hard_features.empty() ? 0 : hard_features[index][1];
                constrained(index) = face;
                directions.row(index) = V_.row(F_(face, (local + 1) % 3)) - V_.row(F_(face, local));
            }
            Eigen::VectorXd indices;
            geolio::miq::nrosy(V_, F_, constrained, directions, 4, PD1_, indices);
            PD2_.resize(F_.rows(), 3);
        }

        // The snapshot pads planar input with z = 0, including for feature directions.
        for (const auto face : mesh_.facets) {
            const auto position = [&](int local) {
                const int vertex = F_(face, local);
                return GEO::vec3(V_(vertex, 0), V_(vertex, 1), V_(vertex, 2));
            };
            const GEO::vec3 normal = GEO::Geom::triangle_normal(position(0), position(1), position(2));
            const GEO::vec3 axis(PD1_(face, 0), PD1_(face, 1), PD1_(face, 2));
            const GEO::vec3 partner = GEO::normalize(GEO::cross(normal, axis));
            PD2_.row(face) << partner.x, partner.y, partner.z;
        }
    }

    void MixedIntegerQuadrangulation::validate_features() const {
        for (const auto& feature : hard_features) {
            if (feature.size() != 2 || feature[0] < 0 || feature[0] >= F_.rows() ||
                feature[1] < 0 || feature[1] >= 3) {
                LOG::Fail(std::invalid_argument("MIQ hard feature must identify a triangle and local edge"));
            }
        }
    }

    void MixedIntegerQuadrangulation::compute() {
        if (PD1_.rows() != mesh_.facets.nb()) {
            initialize_cross_field();
        } else {
            validate_features();
        }

        Eigen::MatrixXd UV;
        Eigen::MatrixXi FUV;
        geolio::miq::miq(
            V_, F_,
            PD1_, PD2_,
            UV, FUV,
            scale,
            stiffness,
            direct_round,
            iter,
            local_iter,
            DoRound,
            SingularityRound,
            round_vertices,
            hard_features);

        if (!UV.allFinite()) {
            LOG::Fail(std::runtime_error("MIQ produced non-finite UV coordinates"));
        }
        for (const auto face : mesh_.facets) {
            for (GEO::index_t local = 0; local < 3; ++local) {
                const auto corner = mesh_.facets.corner(face, local);
                mesh_fc_uv_[2 * corner] = UV(FUV(face, local), 0);
                mesh_fc_uv_[2 * corner + 1] = UV(FUV(face, local), 1);
            }
        }
    }

    void MixedIntegerQuadrangulation::get_cross_field(std::vector<double>& crosses) {
        if (PD1_.rows() != F_.rows() || PD2_.rows() != F_.rows()) {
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

    void MixedIntegerQuadrangulation::initialize_mesh_vectors() {
        V_.resize(mesh_.vertices.nb(), 3);
        F_.resize(mesh_.facets.nb(), 3);
        for (const auto vertex : mesh_.vertices) {
            const double* point = mesh_.vertices.point_ptr(vertex);
            V_.row(vertex) << point[0], point[1], mesh_.vertices.dimension() == 2 ? 0.0 : point[2];
        }
        for (const auto face : mesh_.facets) {
            for (GEO::index_t local = 0; local < 3; ++local) {
                const auto vertex = mesh_.facets.vertex(face, local);
                if (vertex >= mesh_.vertices.nb()) {
                    LOG::Fail(std::invalid_argument("Invalid MIQ vertex index"));
                }
                F_(face, local) = static_cast<int>(vertex);
            }
        }
    }
}
