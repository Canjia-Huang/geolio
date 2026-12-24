//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/12/24.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#ifndef GEOLIO_CUBECOVER_H
#define GEOLIO_CUBECOVER_H
#include <cassert>
#include <vector>
#include <span>
#include <geogram/mesh/mesh.h>

namespace geolio
{
    class CubeCover {
    public:
        CubeCover(
            const GEO::Mesh& mesh,
            GEO::Attribute<double>& mesh_cc_uvw
            ) : mesh_(mesh), mesh_cc_uvw_(mesh_cc_uvw)
        {
            assert(mesh_.cells.are_simplices());
            assert(mesh_cc_uvw_.is_bound());
            assert(mesh_cc_uvw_.dimension() == 3);
            assert(mesh_cc_uvw_.size() == mesh_.cell_corners.nb());
        }

        struct Options {
            double scale = 1.0; // inverse grid spacing
            bool align_boundary = true;
            bool integer_grid = true; // false stops after the continuous solve
            // Optional arrays indexed by 4*cell + local facet. Matchings map
            // this cell to its neighbor (OCTAHEDRAL_ROTATIONS_3D index).
            // Boundary axes: 0..2, or -1 to leave a face unconstrained.
            std::vector<int> matchings;
            std::vector<int> boundary_axes;
        };

        struct Result {
            GEO::index_t singular_edges = 0;
            GEO::index_t flipped_or_flat = 0;
            double min_determinant = 0;
            double rms_error = 0;
            double max_constraint_error = 0;
        };

        // Three consecutive gradient vectors per tet (U,V,W). Both mesh and
        // output must outlive this object. Output is in the input local axes.
        Result solve(std::span<const double> frames, const Options& options);
        Result solve(std::span<const double> frames) { return solve(frames, Options{}); }

        // Equivalently, a 9-component Geogram cell attribute.
        Result solve(const GEO::Attribute<double>& frames, const Options& options);

        // Section 3.2: sample trilinear hex charts at tetrahedron barycenters.
        Result solve_meta_mesh(const GEO::Mesh& meta, Options options);

    private:
        const GEO::Mesh& mesh_;
        GEO::Attribute<double>& mesh_cc_uvw_;
    };
}

#endif //GEOLIO_CUBECOVER_H