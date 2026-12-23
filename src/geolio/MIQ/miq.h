//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/9/19.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#ifndef GEOLIO_MIQ_H
#define GEOLIO_MIQ_H
#include "detail/miq.h"
#include <geogram/mesh/mesh.h>
#include "detail/nrosy.h"
#include <cassert>

namespace geolio
{
    class MixedIntegerQuadrangulation {
    public:
        explicit MixedIntegerQuadrangulation(
            const GEO::Mesh& mesh,
            GEO::Attribute<double>& mesh_fc_uv
            ) : mesh_(mesh), mesh_fc_uv_(mesh_fc_uv)
        {
            assert(mesh_.facets.are_simplices());
            assert(mesh_fc_uv_.is_bound());
            assert(mesh_fc_uv_.dimension() == 2);
            assert(mesh_fc_uv_.size() == mesh_.facet_corners.nb());

            initialize_mesh_vectors();
        }

        void initialize_cross_field(
            const GEO::index_t vectors_nb_per_facet = 0,
            const double* crosses = nullptr
            ) {
            PD1_.resize(mesh_.facets.nb(), 3);
            PD2_.resize(mesh_.facets.nb(), 3);

            if (vectors_nb_per_facet > 0 && crosses != nullptr) {
                for (const auto& f : mesh_.facets) {
                    PD1_(f, 0) = crosses[3*vectors_nb_per_facet*f];
                    PD1_(f, 1) = crosses[3*vectors_nb_per_facet*f+1];
                    PD1_(f, 2) = crosses[3*vectors_nb_per_facet*f+2];
                    if (vectors_nb_per_facet == 1) {
                        const GEO::vec3 d0(PD1_(f, 0), PD1_(f, 1), PD1_(f, 2));
                        const GEO::vec3 n = GEO::Geom::triangle_normal(mesh_.facets.point(f, 0), mesh_.facets.point(f, 1), mesh_.facets.point(f, 2));
                        const GEO::vec3 d1 = GEO::normalize(GEO::cross(n, d0));
                        PD2_(f, 0) = d1.x;
                        PD2_(f, 1) = d1.y;
                        PD2_(f, 2) = d1.z;
                    }
                    else {
                        PD2_(f, 0) = crosses[3*vectors_nb_per_facet*f+3];
                        PD2_(f, 1) = crosses[3*vectors_nb_per_facet*f+4];
                        PD2_(f, 2) = crosses[3*vectors_nb_per_facet*f+5];
                    }
                }
            }
            else {
                Eigen::VectorXi b(1);
                b << 0;
                Eigen::MatrixXd bc(1, 3);
                bc << 1, 0, 0;
                Eigen::MatrixXd R;
                Eigen::VectorXd S;

                igl::copyleft::comiso::nrosy(V_, F_, b, bc, 4, R, S);

                for (const auto& f : mesh_.facets) {
                    PD1_(f, 0) = R(f, 0);
                    PD1_(f, 1) = R(f, 1);
                    PD1_(f, 2) = R(f, 2);

                    const GEO::vec3 d0(PD1_(f, 0), PD1_(f, 1), PD1_(f, 2));
                    const GEO::vec3 n = GEO::Geom::triangle_normal(mesh_.facets.point(f, 0), mesh_.facets.point(f, 1), mesh_.facets.point(f, 2));
                    const GEO::vec3 d1 = GEO::normalize(GEO::cross(n, d0));
                    PD2_(f, 0) = d1.x;
                    PD2_(f, 1) = d1.y;
                    PD2_(f, 2) = d1.z;
                }
            }
        }

        void compute(
            ) {
            if (PD1_.rows() != mesh_.facets.nb())
                initialize_cross_field();

            Eigen::MatrixXd UV;
            Eigen::MatrixXi FUV;
            igl::copyleft::comiso::miq(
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
                hard_features,
                snap_boundary);

            for (const auto& f : mesh_.facets) {
                for (GEO::index_t lv = 0; lv < 3; ++lv) {
                    const auto& fc = mesh_.facets.corner(f, lv);
                    mesh_fc_uv_[2*fc]   = UV(FUV(f, lv), 0);
                    mesh_fc_uv_[2*fc+1] = UV(FUV(f, lv), 1);
                }
            }
        }

        /// Global gradient scale controlling the resulting quad resolution.
        double scale = 30.0;
        /// Weight applied during stiffness optimization.
        double stiffness = 5.0;
        /// Whether to round all integer variables directly.
        bool direct_round = false;
        /// Number of stiffness iterations.
        int iter = 5;
        /// Number of local integer-rounding iterations.
        int local_iter = 5;
        /// Whether integer rounding is enabled.
        bool DoRound = true;
        /// Whether singularity-aware rounding is enabled.
        bool SingularityRound = true;
        /// Additional vertex indices to snap to integer coordinates.
        std::vector<int> round_vertices = std::vector<int>();
        /// (facet, local edge) pairs defining hard features to snap to integer grid lines.
        std::vector<std::vector<int>> hard_features = std::vector<std::vector<int>>();
        /// Whether open boundary edges are snapped to integer grid lines (default true).
        ///
        /// For a mesh with open boundaries the boundary is a natural cut, so MIQ needs no
        /// seam constraint along it; without this flag the boundary is however only driven
        /// by the Poisson energy and ends up at arbitrary real coordinates, i.e. the integer
        /// grid crosses the boundary wherever it wants. With the flag the boundary becomes a
        /// staircase of integer grid lines, so quads can be extracted right up to the border.
        bool snap_boundary = true;

        void get_cross_field(std::vector<double>& crosses) {
            crosses.resize(6*mesh_.facets.nb());
            for (const auto& f : mesh_.facets) {
                crosses[6*f]   = PD1_(f, 0);
                crosses[6*f+1] = PD1_(f, 1);
                crosses[6*f+2] = PD1_(f, 2);
                crosses[6*f+3] = PD2_(f, 0);
                crosses[6*f+4] = PD2_(f, 1);
                crosses[6*f+5] = PD2_(f, 2);
            }
        }

    protected:
        void initialize_mesh_vectors() {
            const GEO::index_t DIM = mesh_.vertices.dimension();

            V_.resize(mesh_.vertices.nb(), 3);
            F_.resize(mesh_.facets.nb(), 3);
            for (const auto& v : mesh_.vertices) {
                const auto& p = mesh_.vertices.point_ptr(v);
                V_(v, 0) = p[0];
                V_(v, 1) = p[1];
                if (DIM == 2)
                    V_(v, 2) = 0;
                else
                    V_(v, 2) = p[2];
            }
            for (const auto& f : mesh_.facets) {
                F_(f, 0) = mesh_.facets.vertex(f, 0);
                F_(f, 1) = mesh_.facets.vertex(f, 1);
                F_(f, 2) = mesh_.facets.vertex(f, 2);
            }
        }

        const GEO::Mesh& mesh_;
        GEO::Attribute<double>& mesh_fc_uv_;

        Eigen::MatrixXd V_;
        Eigen::MatrixXi F_;
        Eigen::MatrixXd PD1_, PD2_;
    };
}

#endif //GEOLIO_MIQ_H
