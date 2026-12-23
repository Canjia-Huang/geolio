//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/12/8.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#include <gtest/gtest.h>
#include <cmath>
#include <memory>
#include <vector>
#include <geogram/mesh/mesh.h>
#include <geolio/geobox/object/directional_object.h>
#include <geolio/geobox/object/mesh_object.h>
#include <geolio/geobox/object/vertex_position.h>

namespace geolio::test
{
    namespace
    {
        /**
         * @brief Fills \p mesh with a square made of two triangles, in a 2-D
         *        vertex store.
         * @details The square (0, 0), (1, 0), (1, 1), (0, 1). Its vertices have
         *          no z coordinate: reading a third one takes the x of the next
         *          vertex, which is what a pass that assumes three coordinates
         *          draws.
         */
        void make_square_mesh_2d(GEO::Mesh& mesh) {
            mesh.vertices.set_dimension(2);
            mesh.vertices.create_vertices(4);
            const double xy[8] = {0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0};
            for (GEO::index_t v = 0; v < 4; ++v) {
                double* p = mesh.vertices.point_ptr(v);
                p[0] = xy[2 * v];
                p[1] = xy[2 * v + 1];
            }
            mesh.facets.create_triangle(0, 1, 2);
            mesh.facets.create_triangle(0, 2, 3);
        }

        /**
         * @brief A frame field holding one unit frame per element, aligned with
         *        the axes: what a .fra file holds.
         * @param[in] nb_elements Number of frames to store.
         * @return The vectors, element by element.
         */
        std::vector<double> make_frames(const GEO::index_t nb_elements) {
            std::vector<double> vectors;
            for (GEO::index_t e = 0; e < nb_elements; ++e) {
                const double frame[9] = {
                    1.0, 0.0, 0.0,
                    0.0, 1.0, 0.0,
                    0.0, 0.0, 1.0
                };
                vectors.insert(vectors.end(), frame, frame + 9);
            }
            return vectors;
        }
    }

    /**
     * @brief The position of a vertex is read as three coordinates, whatever
     *        the dimension of the mesh.
     * @details A 2-D mesh stores no z: the position of its vertices is their
     *          (x, y), in the plane z = 0 the scene draws them in. Reading a
     *          third coordinate from the store takes the x of the next vertex.
     */
    TEST(VertexPositionTest, ReadsTheVerticesOfA2DMeshInThePlane) {
        GEO::Mesh mesh;
        make_square_mesh_2d(mesh);

        double p[3];
        geobox::mesh_vertex_position(mesh, 1, p);
        EXPECT_DOUBLE_EQ(p[0], 1.0);
        EXPECT_DOUBLE_EQ(p[1], 0.0);
        EXPECT_DOUBLE_EQ(p[2], 0.0);

        geobox::mesh_vertex_position(mesh, 3, p);
        EXPECT_DOUBLE_EQ(p[0], 0.0);
        EXPECT_DOUBLE_EQ(p[1], 1.0);
        EXPECT_DOUBLE_EQ(p[2], 0.0);
    }

    /**
     * @brief The position of a vertex is read whatever the precision it is
     *        stored in.
     * @details The vertices of a mesh read from a single precision file are
     *          floats, and have to be converted to the doubles the passes draw
     *          with, not read as doubles: such a store has no doubles at all.
     */
    TEST(VertexPositionTest, ReadsTheVerticesOfASinglePrecisionMesh) {
        GEO::Mesh mesh;
        make_square_mesh_2d(mesh);
        mesh.vertices.set_single_precision();
        ASSERT_TRUE(mesh.vertices.single_precision());

        double p[3];
        geobox::mesh_vertex_position(mesh, 2, p);
        EXPECT_DOUBLE_EQ(p[0], 1.0);
        EXPECT_DOUBLE_EQ(p[1], 1.0);
        EXPECT_DOUBLE_EQ(p[2], 0.0);
        EXPECT_DOUBLE_EQ(geobox::mesh_vertex_coordinate(mesh, 2, 1), 1.0);
    }

    /**
     * @brief Only the position of an animated vertex is read from its six
     *        coordinates.
     * @details A mesh animated by MeshGfx stores the position at t = 0 in the
     *          first three coordinates and the one at t = 1 in the last three
     *          (see GEO::MeshGfx::set_animate()): the second position is not a
     *          coordinate of the first one.
     */
    TEST(VertexPositionTest, ReadsThePositionAndNotTheAnimation) {
        GEO::Mesh mesh;
        mesh.vertices.set_dimension(6);
        mesh.vertices.create_vertices(1);
        const double xyz[6] = {1.0, 2.0, 3.0, 9.0, 9.0, 9.0};
        for (GEO::coord_index_t c = 0; c < 6; ++c)
            mesh.vertices.point_ptr(0)[c] = xyz[c];

        double p[3];
        geobox::mesh_vertex_position(mesh, 0, p);
        EXPECT_DOUBLE_EQ(p[0], 1.0);
        EXPECT_DOUBLE_EQ(p[1], 2.0);
        EXPECT_DOUBLE_EQ(p[2], 3.0);

        // The coordinates of the animation are still readable on their own, for
        // the check of the data of the mesh (see MeshObject::check_validity()).
        EXPECT_DOUBLE_EQ(geobox::mesh_vertex_coordinate(mesh, 0, 5), 9.0);
    }

    /**
     * @brief The bounding box of a 2-D mesh has no thickness, and the one of a
     *        single precision mesh is read from the vertices it has.
     * @details The box frames the camera and sizes the markers of the scene, so
     *          a box read past the vertex store puts the whole model out of
     *          view. GeoGram's get_bbox() requires three doubles per vertex,
     *          which a 2-D mesh (no z) and a single precision one (no doubles)
     *          do not have.
     */
    TEST(VertexPositionTest, BoundsA2DOrSinglePrecisionMesh) {
        for (const bool single_precision : {false, true}) {
            GEO::Mesh mesh;
            make_square_mesh_2d(mesh);
            if (single_precision)
                mesh.vertices.set_single_precision();

            const geobox::MeshObject object("mesh", "", mesh);

            double xyzmin[3];
            double xyzmax[3];
            object.get_bbox(xyzmin, xyzmax);
            for (GEO::coord_index_t c = 0; c < 3; ++c) {
                EXPECT_DOUBLE_EQ(xyzmin[c], 0.0);
                EXPECT_DOUBLE_EQ(xyzmax[c], c < 2 ? 1.0 : 0.0);
            }
            // The diagonal is the one of the square: the box has no thickness.
            EXPECT_NEAR(object.bbox_diagonal(), std::sqrt(2.0), 1e-6);
        }
    }

    /**
     * @brief The frames of a field sit on the elements of a 2-D single
     *        precision mesh.
     * @details The field is drawn from the center of the elements it describes,
     *          averaged from the positions of their vertices: those of a 2-D
     *          mesh have no z, and the ones of a single precision mesh are
     *          floats (see mesh_vertex_position()).
     */
    TEST(VertexPositionTest, FramesSitOnTheElementsOfASinglePrecision2DMesh) {
        GEO::Mesh mesh;
        make_square_mesh_2d(mesh);
        mesh.vertices.set_single_precision();

        const auto mesh_object =
            std::make_shared<geobox::MeshObject>("mesh", "", mesh);
        geobox::DirectionalObject object(
            "field", "", 3, make_frames(mesh.facets.nb()));

        ASSERT_TRUE(object.attach_to(mesh_object, GEO::MESH_FACETS));
        EXPECT_EQ(object.nb_elements(), mesh.facets.nb());

        // The first edge of the first element starts at the center of the first
        // triangle -- (0, 0), (1, 0), (1, 1) -- and stays in the plane.
        const double* start = object.mesh().vertices.point_ptr(0);
        EXPECT_NEAR(start[0], 2.0 / 3.0, 1e-6);
        EXPECT_NEAR(start[1], 1.0 / 3.0, 1e-6);
        EXPECT_DOUBLE_EQ(start[2], 0.0);
    }
}
