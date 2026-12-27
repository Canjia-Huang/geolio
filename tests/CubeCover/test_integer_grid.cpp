#include <geolio/CubeCover/integer_grid.h>
#include <gtest/gtest.h>
#include <array>
#include <limits>
#include <stdexcept>

namespace geolio::test
{
    struct IntegerGridTest : testing::Test {
        GEO::Mesh mesh, wire;
        GEO::Attribute<GEO::vec3> uvw;

        void SetUp() override {
            for (const auto& p : {GEO::vec3(0, 0, 0), GEO::vec3(1, 0, 0), GEO::vec3(0, 1, 0), GEO::vec3(0, 0, 1)})
                mesh.vertices.create_vertex(p);
            mesh.cells.create_tet(0, 1, 2, 3);
            uvw.bind(mesh.cell_corners.attributes(), "uvw");
            assign(1, 0);
        }

        /// Diagonal affine chart, with an optional equal translation on all axes.
        void assign(double scale, double shift) {
            for (const auto t : mesh.cells)
                for (GEO::index_t i = 0; i < 4; ++i)
                    for (GEO::index_t k = 0; k < 3; ++k)
                        uvw[mesh.cells.corner(t, i)][k] =
                            scale * mesh.vertices.point(mesh.cells.vertex(t, i))[k] + shift;
        }
    };

    TEST_F(IntegerGridTest, CutFacesMatchSourceVerticesWithoutAdjacency) {
        mesh.vertices.create_vertex(GEO::vec3(0, 0, -1));
        mesh.cells.create_tet(0, 2, 1, 4);
        assign(1, 0);
        uvw[mesh.cells.corner(1, 1)].x += 1e-10;
        extract_integer_grid(mesh, uvw, wire, true);
        EXPECT_EQ(wire.facets.nb(), 0u);
        // Rotate the second chart by a quarter turn about W. The origin agrees.
        for (GEO::index_t j = 0; j < 4; ++j) {
            auto& p = uvw[mesh.cells.corner(1, j)];
            p = GEO::vec3(-p.y, p.x, p.z);
        }
        extract_integer_grid(mesh, uvw, wire);
        EXPECT_EQ(wire.facets.nb(), 0u);
        const auto vertices = wire.vertices.nb();
        const auto edges = wire.edges.nb();
        extract_integer_grid(mesh, uvw, wire, true);
        ASSERT_EQ(wire.facets.nb(), 1u);
        EXPECT_EQ(wire.vertices.nb(), vertices + 3);
        EXPECT_EQ(wire.edges.nb(), edges);
        GEO::Attribute<GEO::index_t> owner(wire.facets.attributes(), "cell_index");
        GEO::Attribute<GEO::index_t> other(wire.facets.attributes(), "adjacent_cell_index");
        EXPECT_EQ(owner[0], 1u);
        EXPECT_EQ(other[0], 0u);
        GEO::Attribute<GEO::index_t> marked(wire.vertices.attributes(), "is_grid_point");
        for (GEO::index_t j = 0; j < 3; ++j) {
            const auto v = wire.facets.vertex(0, j);
            EXPECT_EQ(marked[v], 0u);
            EXPECT_EQ(wire.vertices.point(v).z, 0.);
        }
        EXPECT_EQ(mesh.cells.tet_adjacent(0, 3), GEO::NO_CELL);
        EXPECT_EQ(mesh.facets.nb(), 0u);

        // Three incident tetrahedra are ambiguous. Preserve the previous output.
        mesh.vertices.create_vertex(GEO::vec3(0, 0, 2));
        mesh.cells.create_tet(0, 1, 2, 5);
        assign(1, 0);
        EXPECT_THROW(extract_integer_grid(mesh, uvw, wire, true), std::invalid_argument);
        EXPECT_EQ(wire.facets.nb(), 1u);
    }

    TEST_F(IntegerGridTest, IntegerSimplex) {
        assign(2, 0);
        extract_integer_grid(mesh, uvw, wire);
        // Nonnegative integer triples summing to at most two. Along each axis
        // the origin line has two unit intervals, two parallel lines have one.
        ASSERT_EQ(wire.vertices.nb(), 10u);
        ASSERT_EQ(wire.edges.nb(), 12u);
        EXPECT_EQ(wire.cells.nb(), 0u);
        EXPECT_EQ(wire.facets.nb(), 0u);
        GEO::Attribute<GEO::index_t> grid(wire.vertices.attributes(), "is_grid_point");
        GEO::Attribute<GEO::index_t> axis(wire.edges.attributes(), "grid_axis");
        for (const auto v : wire.vertices)
            EXPECT_EQ(grid[v], 1u);
        std::array<int, 3> counts{};
        for (const auto e : wire.edges) {
            ASSERT_LT(axis[e], 3u);
            ++counts[axis[e]];
            const auto delta =
                wire.vertices.point(wire.edges.vertex(e, 1)) - wire.vertices.point(wire.edges.vertex(e, 0));
            for (GEO::index_t k = 0; k < 3; ++k)
                EXPECT_NEAR(delta[k], k == axis[e] ? 0.5 : 0, 1e-12);
        }
        for (const auto count : counts)
            EXPECT_EQ(count, 4);
    }

    TEST_F(IntegerGridTest, InteriorPointAndClippedEnds) {
        // Only (0,0,0) is inside. It maps to (1/6,1/6,1/6) in physical space.
        assign(1.5, -0.25);
        extract_integer_grid(mesh, uvw, wire);
        ASSERT_EQ(wire.vertices.nb(), 7u);
        ASSERT_EQ(wire.edges.nb(), 6u);
        GEO::Attribute<GEO::index_t> grid(wire.vertices.attributes(), "is_grid_point");
        int marked = 0;
        for (const auto v : wire.vertices) {
            if (!grid[v])
                continue;
            ++marked;
            for (int k = 0; k < 3; ++k)
                EXPECT_NEAR(wire.vertices.point(v)[k], 1. / 6, 1e-12);
        }
        EXPECT_EQ(marked, 1);
        for (const auto e : wire.edges)
            EXPECT_NE(grid[wire.edges.vertex(e, 0)], grid[wire.edges.vertex(e, 1)]);
    }

    TEST_F(IntegerGridTest, FractionalSeamKeepsDistinctCharts) {
        mesh.vertices.create_vertex(GEO::vec3(0, 0, -1));
        mesh.cells.create_tet(0, 2, 1, 4);
        assign(1, 0);
        for (GEO::index_t i = 0; i < 4; ++i)
            uvw[mesh.cells.corner(1, i)][0] += 0.25;
        extract_integer_grid(mesh, uvw, wire);
        GEO::Attribute<GEO::index_t> grid(wire.vertices.attributes(), "is_grid_point");
        GEO::Attribute<GEO::index_t> vertex_cell(wire.vertices.attributes(), "cell_index");
        GEO::Attribute<GEO::index_t> edge_cell(wire.edges.attributes(), "cell_index");
        for (const auto e : wire.edges) {
            EXPECT_EQ(edge_cell[e], vertex_cell[wire.edges.vertex(e, 0)]);
            EXPECT_EQ(edge_cell[e], vertex_cell[wire.edges.vertex(e, 1)]);
        }
        int origins = 0, marked = 0, shifted = 0;
        for (const auto v : wire.vertices) {
            const auto& p = wire.vertices.point(v);
            if (GEO::length(p) < 1e-12) {
                EXPECT_EQ(vertex_cell[v], grid[v] ? 0u : 1u);
                ++origins;
                marked += grid[v];
            }
            if (GEO::length(p - GEO::vec3(0.75, 0, 0)) < 1e-12 && grid[v])
                ++shifted;
        }
        EXPECT_EQ(origins, 2);
        EXPECT_EQ(marked, 1);
        EXPECT_EQ(shifted, 1);
    }

    TEST_F(IntegerGridTest, QuadrilateralSlices) {
        // Centered tetrahedron in parameter space. Every coordinate plane cuts
        // four edges. The three axes meet at the physical barycenter.
        const GEO::vec3 corners[] = {{.5, .5, .5}, {.5, -.5, -.5}, {-.5, .5, -.5}, {-.5, -.5, .5}};
        for (GEO::index_t i = 0; i < 4; ++i)
            for (GEO::index_t k = 0; k < 3; ++k)
                uvw[i][k] = corners[i][k];
        extract_integer_grid(mesh, uvw, wire);
        ASSERT_EQ(wire.vertices.nb(), 7u);
        ASSERT_EQ(wire.edges.nb(), 6u);
        GEO::Attribute<GEO::index_t> grid(wire.vertices.attributes(), "is_grid_point");
        for (const auto v : wire.vertices) {
            const auto p = wire.vertices.point(v);
            if (grid[v]) {
                EXPECT_LT(GEO::length(p - GEO::vec3(.25, .25, .25)), 1e-12);
            } else {
                // Each endpoint is a midpoint of a distinct tetrahedron edge.
                int halves = 0;
                for (const auto w : {p.x, p.y, p.z, 1 - p.x - p.y - p.z}) {
                    if (w == 0.5)
                        ++halves;
                    else
                        EXPECT_EQ(w, 0);
                }
                EXPECT_EQ(halves, 2);
            }
        }
    }

    TEST_F(IntegerGridTest, SignedPermutationAndSnapping) {
        for (GEO::index_t i = 0; i < 4; ++i) {
            const auto p = mesh.vertices.point(i);
            uvw[i][0] = -p.y + 1e-10;
            uvw[i][1] = p.z;
            uvw[i][2] = p.x;
        }
        extract_integer_grid(mesh, uvw, wire);
        ASSERT_EQ(wire.edges.nb(), 3u);
        GEO::Attribute<GEO::index_t> axis(wire.edges.attributes(), "grid_axis");
        for (const auto e : wire.edges) {
            const auto d = wire.vertices.point(wire.edges.vertex(e, 1)) - wire.vertices.point(wire.edges.vertex(e, 0));
            EXPECT_EQ(d[(axis[e] + 1) % 3], axis[e] == 0 ? -1 : 1);
        }
    }

    TEST_F(IntegerGridTest, SourceIndexSurvivesSkippedCell) {
        mesh.vertices.create_vertex(GEO::vec3(0, 0, -1));
        mesh.cells.create_tet(0, 2, 1, 4);
        assign(1, 0);
        for (GEO::index_t i = 0; i < 4; ++i)
            uvw[i] = GEO::vec3(0, 0, 0);
        extract_integer_grid(mesh, uvw, wire);
        ASSERT_EQ(wire.vertices.nb(), 4u);
        ASSERT_EQ(wire.edges.nb(), 3u);
        GEO::Attribute<GEO::index_t> vertex_cell(wire.vertices.attributes(), "cell_index");
        GEO::Attribute<GEO::index_t> edge_cell(wire.edges.attributes(), "cell_index");
        for (const auto v : wire.vertices) EXPECT_EQ(vertex_cell[v], 1u);
        for (const auto e : wire.edges) EXPECT_EQ(edge_cell[e], 1u);
    }

    TEST_F(IntegerGridTest, EmptyAndInvalidInput) {
        uvw.fill(GEO::vec3(0, 0, 0));
        extract_integer_grid(mesh, uvw, wire);
        EXPECT_EQ(wire.vertices.nb(), 0u);
        EXPECT_TRUE(wire.edges.attributes().is_defined("grid_axis"));
        EXPECT_TRUE(GEO::Attribute<GEO::index_t>::is_defined(wire.vertices.attributes(), "cell_index", 1));
        EXPECT_TRUE(GEO::Attribute<GEO::index_t>::is_defined(wire.edges.attributes(), "cell_index", 1));
        assign(0.1, 0.2);
        extract_integer_grid(mesh, uvw, wire);
        EXPECT_EQ(wire.edges.nb(), 0u);
        wire.vertices.create_vertex(GEO::vec3(1, 2, 3));
        uvw[0].y = std::numeric_limits<double>::quiet_NaN();
        EXPECT_THROW(extract_integer_grid(mesh, uvw, wire), std::invalid_argument);
        uvw[0].y = 1e20;
        EXPECT_THROW(extract_integer_grid(mesh, uvw, wire), std::length_error);
        GEO::Attribute<GEO::vec3> wrong(mesh.vertices.attributes(), "wrong");
        EXPECT_THROW(extract_integer_grid(mesh, wrong, wire), std::invalid_argument);
        assign(1, 0);
        EXPECT_THROW(extract_integer_grid(mesh, uvw, mesh), std::invalid_argument);
        EXPECT_EQ(wire.vertices.nb(), 1u);
        EXPECT_EQ(mesh.cells.nb(), 1u);
    }
}
