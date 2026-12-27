#include <geolio/directional/field_singularities.h>
#include <gtest/gtest.h>
#include <cmath>
#include <numbers>

namespace geolio::test
{
    namespace
    {
        /// Each sector advances by 1/n of the requested total turn. Independent
        /// quarter turns merely relabel the two axes and must preserve the index.
        std::vector<double> rotating_field(
            const GEO::index_t sectors,
            const double turns,
            const bool relabel = false
            ) {
            std::vector<double> frames;
            for (GEO::index_t i = 0; i < sectors; ++i) {
                const double angle = 2 * std::numbers::pi * (turns * i / sectors + (relabel ? i * 0.25 : 0));
                const double x = std::cos(angle), y = std::sin(angle);
                frames.insert(frames.end(), {x, y, 0, -y, x, 0, 0, 0, 1});
            }
            return frames;
        }

        /// A planar fan and a bipyramid have the same oriented circular link.
        void make_ring(GEO::Mesh& mesh, const GEO::index_t sectors) {
            mesh.vertices.create_vertex(GEO::vec3(0, 0, 0));
            mesh.vertices.create_vertex(GEO::vec3(0, 0, 1));
            for (GEO::index_t i = 0; i < sectors; ++i) {
                const double angle = 2 * std::numbers::pi * i / sectors;
                mesh.vertices.create_vertex(GEO::vec3(std::cos(angle), std::sin(angle), 0));
            }
            for (GEO::index_t i = 0; i < sectors; ++i) {
                const auto next = 2 + (i + 1) % sectors;
                mesh.facets.create_triangle(0, i + 2, next);
                mesh.cells.create_tet(0, 1, i + 2, next);
            }
        }
    }

    TEST(FieldSingularities, SignedIndicesAndEquivalentRepresentatives) {
        GEO::Mesh mesh;
        make_ring(mesh, 8);
        for (const bool relabel : {false, true}) {
            const auto constant = rotating_field(8, 0, relabel);
            EXPECT_TRUE(frame_field_singularities(mesh, constant).empty());
            EXPECT_TRUE(cross_field_singularities(mesh, constant, 3).empty());
            for (const double turns : {-0.5, -0.25, 0.25, 0.5}) {
                const auto frames = rotating_field(8, turns, relabel);
                const auto edges = frame_field_singularities(mesh, frames);
                ASSERT_EQ(edges.size(), 1u);
                EXPECT_EQ(edges[0].vertices[0], 0u);
                EXPECT_EQ(edges[0].vertices[1], 1u);
                EXPECT_DOUBLE_EQ(edges[0].index, turns);
                const auto points = cross_field_singularities(mesh, frames, 3);
                ASSERT_EQ(points.size(), 1u);
                EXPECT_EQ(points[0].vertex, 0u);
                EXPECT_DOUBLE_EQ(points[0].index, turns);
            }
        }
        EXPECT_EQ(mesh.edges.nb(), 0u);
    }

    TEST(FieldSingularities, BoundarySectorIndices) {
        // Successive right-angle sectors about the z-axis. Two sectors
        // form a flat boundary even after independent chart relabeling.
        for (const bool relabel : {false, true}) {
            GEO::Mesh mesh;
            mesh.vertices.create_vertex(GEO::vec3(0, 0, 0));
            mesh.vertices.create_vertex(GEO::vec3(0, 0, 1));
            mesh.vertices.create_vertex(GEO::vec3(1, 0, 0));
            mesh.vertices.create_vertex(GEO::vec3(0, 1, 0));
            mesh.vertices.create_vertex(GEO::vec3(-1, 0, 0));
            mesh.vertices.create_vertex(GEO::vec3(0, -1, 0));
            for (GEO::index_t count = 1; count <= 3; ++count) {
                mesh.cells.create_tet(0, 1, count + 1, count + 2);
                const auto frames = rotating_field(count, 0, relabel);
                EXPECT_TRUE(frame_field_singularities(mesh, frames).empty());
                double index = 0;
                for (const auto& edge : frame_field_singularities(mesh, frames, true)) {
                    EXPECT_TRUE(edge.is_boundary);
                    EXPECT_NE(edge.index, 0);
                    if (edge.vertices[0] == 0 && edge.vertices[1] == 1) index = edge.index;
                }
                EXPECT_DOUBLE_EQ(index, (2.0 - count) / 4);
            }
        }
    }

    TEST(FieldSingularities, CurvatureOnClosedSurface) {
        // Euler characteristic 2, with identical angle defects pi/2 at all
        // eight cube corners. Each face cross follows its two coordinate axes.
        GEO::Mesh mesh;
        for (GEO::index_t v = 0; v < 8; ++v)
            mesh.vertices.create_vertex(GEO::vec3(v & 1, (v >> 1) & 1, v >> 2));
        std::vector<double> axes;
        for (GEO::index_t i = 0; i < 3; ++i) {
            const auto a = 1u << ((i + 1) % 3), b = 1u << ((i + 2) % 3);
            for (const auto base : {0u, 1u << i}) {
                mesh.facets.create_triangle(base, base | (base ? a : b), base | a | b);
                mesh.facets.create_triangle(base, base | a | b, base | (base ? b : a));
                for (int f = 0; f < 2; ++f)
                    for (GEO::index_t k = 0; k < 3; ++k)
                        axes.push_back(k == (i + 1) % 3 ? 1 : 0);
            }
        }
        const auto points = cross_field_singularities(mesh, axes, 1);
        ASSERT_EQ(points.size(), 8u);
        for (const auto& point : points) EXPECT_EQ(point.index, 0.25);
    }

    TEST(FieldSingularities, InvalidFieldsAndDisconnectedFans) {
        GEO::Mesh mesh;
        make_ring(mesh, 4);
        auto frames = rotating_field(4, 0.25);
        EXPECT_THROW((void)frame_field_singularities(mesh, {}), std::invalid_argument);
        EXPECT_THROW((void)cross_field_singularities(mesh, frames, 1), std::invalid_argument);
        mesh.vertices.create_vertex(GEO::vec3(2, 0, 0));
        mesh.vertices.create_vertex(GEO::vec3(0, 2, 0));
        mesh.cells.create_tet(0, 1, 6, 7);
        mesh.facets.create_triangle(0, 6, 7);
        frames = rotating_field(5, 0.25);
        EXPECT_THROW((void)frame_field_singularities(mesh, frames), std::invalid_argument);
        EXPECT_THROW((void)cross_field_singularities(mesh, frames, 3), std::invalid_argument);
        frames[0] = 0;
        EXPECT_THROW((void)frame_field_singularities(mesh, frames), std::invalid_argument);
        EXPECT_THROW((void)cross_field_singularities(mesh, frames, 3), std::invalid_argument);
    }
}
