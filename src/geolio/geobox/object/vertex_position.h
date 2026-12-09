//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/12/8.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#ifndef GEOLIO_VERTEX_POSITION_H
#define GEOLIO_VERTEX_POSITION_H

#include <geogram/mesh/mesh.h>

namespace geolio::geobox
{
    /**
     * @brief Reads one coordinate of the position of a vertex of a mesh.
     * @details The vertices of a mesh are not always three doubles per vertex:
     *          a 2-D mesh stores two coordinates, and the vertices read from a
     *          file written in single precision are floats (see
     *          GEO::MeshVertices::single_precision()). Reading
     *          MeshVertices::point_ptr() directly is therefore only right for a
     *          mesh whose vertices are three doubles: the coordinates a vertex
     *          does not have are those of the vertices that follow it in the
     *          store, and a single precision store has no doubles at all.
     * @param[in] mesh The mesh the vertex belongs to.
     * @param[in] v Index of the vertex, in 0..mesh.vertices.nb()-1.
     * @param[in] coordinate Index of the coordinate, in
     *            0..mesh.vertices.dimension()-1.
     * @return The coordinate, as a double whatever the precision of the store.
     */
    inline double mesh_vertex_coordinate(
        const GEO::Mesh& mesh,
        const GEO::index_t v,
        const GEO::coord_index_t coordinate
        ) {
        if (mesh.vertices.single_precision())
            return static_cast<double>(
                mesh.vertices.single_precision_point_ptr(v)[coordinate]);
        return mesh.vertices.point_ptr(v)[coordinate];
    }

    /**
     * @brief Reads the position of a vertex of a mesh as three coordinates.
     * @details The coordinates a mesh does not have -- the z of the vertices of
     *          a 2-D mesh (see mesh_vertex_coordinate()) -- are set to 0, so
     *          that the position always names a point of the 3-D space the
     *          scene is drawn in. Coordinates past the third one are left out:
     *          they hold the position of the vertex at the end of the animation
     *          when the mesh is animated, not another position (see
     *          GEO::MeshGfx::set_animate()).
     * @param[in] mesh The mesh the vertex belongs to.
     * @param[in] v Index of the vertex, in 0..mesh.vertices.nb()-1.
     * @param[out] xyz The three coordinates of the vertex.
     */
    inline void mesh_vertex_position(
        const GEO::Mesh& mesh,
        const GEO::index_t v,
        double* xyz
        ) {
        const GEO::coord_index_t dimension = mesh.vertices.dimension();
        const GEO::coord_index_t nb =
            dimension < 3 ? dimension : GEO::coord_index_t(3);
        for (GEO::coord_index_t c = 0; c < 3; ++c)
            xyz[c] = 0.0;
        if (mesh.vertices.single_precision()) {
            const float* p = mesh.vertices.single_precision_point_ptr(v);
            for (GEO::coord_index_t c = 0; c < nb; ++c)
                xyz[c] = static_cast<double>(p[c]);
        }
        else {
            const double* p = mesh.vertices.point_ptr(v);
            for (GEO::coord_index_t c = 0; c < nb; ++c)
                xyz[c] = p[c];
        }
    }
}

#endif
