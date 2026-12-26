#include "sh_frame_field_visualization.h"
#include "../utils.h"
#include <geolio/directional/spherical_harmonics.h>
#include <geogram/mesh/mesh_geometry.h>
#include <geogram/points/nn_search.h>
#include <gtest/gtest.h>
#include <array>
#include <cmath>
#include <string>

namespace geolio::test
{
    void load_tetwild_mesh(GEO::Mesh& mesh) {
        ASSERT_TRUE(mesh.load(std::string(TEST_DATA_PATH) + "tetwild_79851_out.vtk"));
        ASSERT_TRUE(mesh.cells.are_simplices());
        ASSERT_EQ(mesh.cells.nb(), 123u);
        mesh.cells.connect();
    }

    void export_sh_frames(const GEO::Mesh& mesh, const Eigen::Matrix<double, 9, Eigen::Dynamic>& cells) {
        ASSERT_GE(mesh.cells.nb(), 2u);
        ASSERT_EQ(cells.cols(), mesh.cells.nb());
        const GEO::index_t count = mesh.cells.nb();
        GEO::Mesh frames;
        frames.vertices.create_vertices(8 * count);
        frames.cells.create_hexes(count);
        GEO::Attribute<GEO::index_t> frame_axis(frames.cell_facets.attributes(), "frame_axis");
        GEO::Attribute<double> coefficients;
        coefficients.create_vector_attribute(frames.cells.attributes(), "sh_coefficients", 9);

        Eigen::Matrix<double, 3, Eigen::Dynamic> centers(3, count);
        for (const GEO::index_t c : mesh.cells) {
            const GEO::vec3 center = GEO::Geom::mesh_tet_center(mesh, c);
            centers.col(c) << center.x, center.y, center.z;
        }

        const GEO::NearestNeighborSearch_var search = GEO::NearestNeighborSearch::create(3);
        search->set_points(count, centers.data());
        for (const GEO::index_t c : mesh.cells) {
            GEO::index_t neighbors[2];
            double squared_distances[2];
            search->get_nearest_neighbors(2, centers.col(c).data(), neighbors, squared_distances);
            ASSERT_GT(squared_distances[1], 0.);
            const double half_edge = std::sqrt(squared_distances[1] / 3.);

            const auto q = cells.col(c);
            Eigen::Map<sh4::Coefficients>(coefficients.data() + 9 * c) = q;
            ASSERT_TRUE(q.allFinite());
            EXPECT_NEAR(q.squaredNorm(), 12., 1e-10);
            const Eigen::Matrix3d rotation = sh4::project(q);

            // Geogram numbers corners by the x, y and z bits of the local index.
            for (GEO::index_t lv = 0; lv < 8; ++lv) {
                const Eigen::Vector3d signs(lv & 1 ? 1. : -1., lv & 2 ? 1. : -1., lv & 4 ? 1. : -1.);
                const Eigen::Vector3d point = centers.col(c) + half_edge * (rotation * signs);
                const GEO::index_t v = 8 * c + lv;
                frames.vertices.point(v) = GEO::vec3(point.x(), point.y(), point.z());
                frames.cells.set_vertex(c, lv, v);
            }

            // Geogram orders hex facets as -X, +X, -Y, +Y, -Z, +Z.
            for (GEO::index_t lf = 0; lf < frames.cells.nb_facets(c); ++lf)
                frame_axis[frames.cells.facet(c, lf)] = lf / 2;
        }

        const std::string filename = get_current_test_name() + ".geogram";
        ASSERT_TRUE(frames.save(filename));

        // Check the saved geometry independently of the projection's choice
        // among the 24 equivalent rotations.
        GEO::Mesh saved;
        ASSERT_TRUE(saved.load(filename));
        ASSERT_EQ(saved.cells.nb(), count);
        ASSERT_EQ(saved.vertices.nb(), 8 * count);
        GEO::Attribute<GEO::index_t> stored_axis;
        ASSERT_TRUE(stored_axis.bind_if_is_defined(saved.cell_facets.attributes(), "frame_axis"));
        ASSERT_EQ(stored_axis.dimension(), 1u);
        GEO::Attribute<double> stored;
        ASSERT_TRUE(stored.bind_if_is_defined(saved.cells.attributes(), "sh_coefficients"));
        ASSERT_EQ(stored.dimension(), 9u);
        for (const GEO::index_t c : saved.cells) {
            ASSERT_EQ(saved.cells.type(c), GEO::MESH_HEX);
            const GEO::vec3 center = GEO::Geom::mesh_cell_center(saved, c);
            EXPECT_LT((Eigen::Vector3d(center.x, center.y, center.z) - centers.col(c)).norm(), 1e-10);

            Eigen::Matrix3d axes;
            for (GEO::index_t i = 0; i < 3; ++i) {
                const GEO::vec3 edge = saved.cells.point(c, 1u << i) - saved.cells.point(c, 0);
                axes.col(i) = Eigen::Vector3d(edge.x, edge.y, edge.z).normalized();
            }
            EXPECT_NEAR(axes.determinant(), 1., 1e-10);

            std::array<GEO::index_t, 3> occurrences{};
            for (GEO::index_t lf = 0; lf < saved.cells.nb_facets(c); ++lf) {
                const GEO::index_t axis = stored_axis[saved.cells.facet(c, lf)];
                ASSERT_LT(axis, 3u);
                ++occurrences[axis];
                const GEO::vec3 normal = GEO::normalize(GEO::mesh_cell_facet_normal(saved, c, lf));
                const Eigen::Vector3d direction(normal.x, normal.y, normal.z);
                EXPECT_NEAR(std::abs(direction.dot(axes.col(axis))), 1., 1e-10);
            }
            for (const GEO::index_t frequency : occurrences)
                EXPECT_EQ(frequency, 2u);

            const Eigen::Map<const sh4::Coefficients> q(stored.data() + 9 * c);
            EXPECT_EQ(q, cells.col(c));
            EXPECT_LT((sh4::frame(axes) - q).norm(), 1e-8);
        }
    }
}
