//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/12/24.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#ifndef GEOLIO_CUBECOVER_H
#define GEOLIO_CUBECOVER_H
#include <cassert>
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

    private:
        const GEO::Mesh& mesh_;
        GEO::Attribute<double> mesh_cc_uvw_;
    };
}

#endif //GEOLIO_CUBECOVER_H