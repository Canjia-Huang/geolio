//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/12/25.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#include <geolio/directional/sh_cross_frame_field.h>
#include <geolio/directional/spherical_harmonics.h>
#include <geogram/mesh/mesh_geometry.h>
#include <geogram/points/nn_search.h>
#include <Eigen/Cholesky>
#include <gtest/gtest.h>
#include "../utils.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <random>
#include <string>
#include <vector>

namespace geolio::test
{
    TEST(SHFrameField, BasisSymmetryAndDerivative) {
        sh4::Coefficients reference = sh4::Coefficients::Zero();
        reference[4] = std::sqrt(7.);
        reference[8] = std::sqrt(5.);
        EXPECT_LT((sh4::frame(Eigen::Matrix3d::Identity()) - reference).norm(), 1e-13);
        const Eigen::Matrix3d R =
            Eigen::AngleAxisd(.87, Eigen::Vector3d(2, 3, 5).normalized()).toRotationMatrix();

        const auto q = sh4::frame(R);
        std::array<GEO::index_t, 3> perm{0, 1, 2};
        do {
            for (GEO::index_t signs = 0; signs < 8; ++signs) {
                Eigen::Matrix3d M;
                for (GEO::index_t j = 0; j < 3; ++j)
                    M.col(j) = ((signs >> j) & 1 ? -1 : 1) * R.col(perm[j]);
                if (M.determinant() > 0)
                    EXPECT_LT((sh4::frame(M) - q).norm(), 1e-13);
            }
        } while (std::ranges::next_permutation(perm).found);

        const auto J = sh4::rotation_jacobian(q);
        for (GEO::index_t j = 0; j < 3; ++j) {
            const Eigen::AngleAxisd delta(1e-6, Eigen::Vector3d::Unit(j));
            const auto plus = sh4::frame(delta * R), minus = sh4::frame(delta.inverse() * R);
            EXPECT_LT(((plus - minus) / 2e-6 - J.col(j)).norm(), 1e-8);
            EXPECT_NEAR(q.dot(sh4::zonal(R.col(j))), std::sqrt(7.), 1e-12);
        }
    }

    TEST(SHFrameField, ProjectionRoundTrip) {
        std::mt19937 rng(2026);
        std::normal_distribution<double> gaussian;
        for (GEO::index_t j = 0; j < 256; ++j) {
            Eigen::Quaterniond r;
            for (GEO::index_t k = 0; k < 4; ++k)
                r.coeffs()[k] = gaussian(rng);
            const auto q = sh4::frame(r.normalized().toRotationMatrix());
            EXPECT_LT((sh4::frame(sh4::project(q)) - q).norm(), 1e-8);
        }
    }

    /// @brief Six tetrahedra around the body diagonal, with consistent orientation and cell adjacency.
    static void cube(GEO::Mesh& mesh, const Eigen::Matrix3d& transform) {
        for (GEO::index_t i = 0; i < 8; ++i) {
            const Eigen::Vector3d v = transform * Eigen::Vector3d(i & 1, (i >> 1) & 1, (i >> 2) & 1);
            mesh.vertices.create_vertex(v.data());
        }
        std::array<GEO::index_t, 3> axes{1, 2, 4};
        do {
            const bool even = axes[1] == (axes[0] == 4 ? 1 : 2 * axes[0]);
            const GEO::index_t a = axes[0], b = axes[0] + axes[1];
            mesh.cells.create_tet(0, even ? a : b, even ? b : a, 7);
        } while (std::next_permutation(axes.begin(), axes.end()));
        mesh.cells.connect();
    }

    TEST(SHFrameField, RotatedCube) {
        GEO::Mesh mesh;
        const Eigen::Matrix3d R =
            Eigen::AngleAxisd(.71, Eigen::Vector3d(1, 3, 2).normalized()).toRotationMatrix();
        cube(mesh, 2.7 * R);
        std::vector<double> result(9 * mesh.cells.nb());
        SphericalHarmonicsCrossFrameField(mesh).compute(result.data());
        ASSERT_EQ(result.size(), 54u);
        for (GEO::index_t i = 0; i < 6; ++i) {
            const Eigen::Map<const sh4::Coefficients> q(result.data() + 9 * i);
            EXPECT_LT((q - sh4::frame(R)).norm(), 1e-4);
        }
    }

    /// @brief Compare the projected cell initialization to a small dense reference system.
    TEST(SHFrameField, CellBasedInitialization) {
        GEO::Mesh mesh;
        cube(mesh, Eigen::Matrix3d::Identity());
        // Break the cube symmetries so the boundary normals span all nine modes.
        mesh.vertices.point(0) += GEO::vec3(-0.21, 0.13, 0.06);
        mesh.vertices.point(7) += GEO::vec3(0.17, 0.09, -0.25);
        mesh.vertices.point(3) += GEO::vec3(-0.08, 0.21, -0.17);
        mesh.vertices.point(5) += GEO::vec3(0.05, -0.11, 0.14);

        SphericalHarmonicsCrossFrameField field(mesh);
        EXPECT_EQ(field.discretization, SphericalHarmonicsCrossFrameField::Discretization::FaceBased);
        field.discretization = SphericalHarmonicsCrossFrameField::Discretization::CellBased;
        field.initial_weight = 10.;
        field.max_iterations = 0;
        std::vector<double> result(9 * mesh.cells.nb());
        field.compute(result.data());

        const GEO::index_t size = 9 * mesh.cells.nb();
        Eigen::MatrixXd laplacian = Eigen::MatrixXd::Zero(size, size);
        Eigen::MatrixXd boundary = Eigen::MatrixXd::Zero(size, size);
        Eigen::VectorXd rhs = Eigen::VectorXd::Zero(size);
        double area = 0., total = 0.;
        for (const GEO::index_t c : mesh.cells) {
            for (GEO::index_t lf = 0; lf < 4; ++lf) {
                const GEO::index_t adjacent = mesh.cells.tet_adjacent(c, lf);
                if (adjacent == GEO::NO_CELL) {
                    const GEO::vec3 n = GEO::mesh_cell_facet_normal(mesh, c, lf);
                    const double a = n.length() / 2;
                    const sh4::Coefficients normal = sh4::zonal(Eigen::Vector3d(n.x, n.y, n.z).normalized());
                    boundary.block<9, 9>(9 * c, 9 * c) += a * normal * normal.transpose();
                    rhs.segment<9>(9 * c) += a * std::sqrt(7.) * normal;
                    area += a;
                } else if (c < adjacent) {
                    const GEO::vec3 delta = GEO::Geom::mesh_tet_center(mesh, c) -
                                            GEO::Geom::mesh_tet_center(mesh, adjacent);
                    const double w = (GEO::mesh_cell_volume(mesh, c) + GEO::mesh_cell_volume(mesh, adjacent)) /
                                     GEO::dot(delta, delta);
                    total += w;
                    for (const GEO::index_t i : {c, adjacent}) {
                        for (const GEO::index_t j : {c, adjacent})
                            laplacian.block<9, 9>(9 * i, 9 * j).diagonal().array() += i == j ? w : -w;
                    }
                }
            }
        }

        const Eigen::MatrixXd system = laplacian / total + field.initial_weight * boundary / area;
        const Eigen::VectorXd solution = system.ldlt().solve(field.initial_weight * rhs / area);
        for (const GEO::index_t c : mesh.cells) {
            const sh4::Coefficients expected = sh4::frame(sh4::project(solution.segment<9>(9 * c)));
            const Eigen::Map<const sh4::Coefficients> actual(result.data() + 9 * c);
            EXPECT_LT((expected - actual).norm(), 1e-5);
        }
    }

    TEST(SHFrameField, CellBasedIsolatedTet) {
        GEO::Mesh mesh;
        mesh.vertices.create_vertex(GEO::vec3(0, 0, 0));
        mesh.vertices.create_vertex(GEO::vec3(1, 0, 0));
        mesh.vertices.create_vertex(GEO::vec3(0, 2, 0));
        mesh.vertices.create_vertex(GEO::vec3(0, 0, 3));
        mesh.cells.create_tet(0, 1, 2, 3);
        mesh.cells.connect();

        SphericalHarmonicsCrossFrameField field(mesh);
        field.discretization = SphericalHarmonicsCrossFrameField::Discretization::CellBased;
        sh4::Coefficients result;
        field.compute(result.data());
        ASSERT_TRUE(result.allFinite());
        EXPECT_NEAR(result.squaredNorm(), 12., 1e-10);
    }

    TEST(SHFrameField, SkewCells) {
        GEO::Mesh mesh;
        Eigen::Matrix3d A = Eigen::Matrix3d::Identity();
        A(0, 1) = .45;
        A(2, 0) = .23;
        cube(mesh, A);

        SphericalHarmonicsCrossFrameField field(mesh);
        field.max_iterations = 0;
        std::vector<double> initial(9 * mesh.cells.nb());
        field.compute(initial.data());
        field.max_iterations = 1000;
        std::vector<double> result(9 * mesh.cells.nb());
        field.compute(result.data());
        ASSERT_EQ(result.size(), 54u);

        // The first and last axes of each permutation are the two exterior
        // face normals of that tetrahedron before the shear.
        const Eigen::Matrix3d normals = A.inverse().transpose();
        const auto residual = [&](const std::vector<double>& data) {
            double sum = 0.;
            GEO::index_t cell = 0;
            std::array<GEO::index_t, 3> axes{0, 1, 2};
            do {
                const Eigen::Map<const sh4::Coefficients> q(data.data() + 9 * cell);
                for (const GEO::index_t axis : {axes.front(), axes.back()}) {
                    const double error = q.dot(sh4::zonal(normals.col(axis).normalized())) - std::sqrt(7.);
                    sum += error * error;
                }
                ++cell;
            } while (std::ranges::next_permutation(axes).found);
            return sum;
        };
        EXPECT_LT(residual(result), residual(initial));

        for (GEO::index_t i = 0; i < 6; ++i) {
            const Eigen::Map<const sh4::Coefficients> q(result.data() + 9 * i);
            EXPECT_NEAR(q.squaredNorm(), 12., 1e-10);
            EXPECT_LT((sh4::frame(sh4::project(q)) - q).norm(), 1e-8);
        }
    }

    TEST(SHFrameField, CellAttribute) {
        GEO::Mesh mesh;
        cube(mesh, Eigen::Matrix3d::Identity());
        GEO::Attribute<double> attribute;
        attribute.create_vector_attribute(mesh.cells.attributes(), "cell_sh", 9);

        const SphericalHarmonicsCrossFrameField field(mesh);
        field.compute(attribute.data());
        std::vector<double> expected(9 * mesh.cells.nb());
        field.compute(expected.data());
        for (GEO::index_t i = 0; i < expected.size(); ++i)
            EXPECT_DOUBLE_EQ(attribute[i], expected[i]);

        EXPECT_THROW(field.compute(nullptr), std::invalid_argument);
    }

    TEST(SHFrameField, WritesOnlyRequestedBuffer) {
        GEO::Mesh mesh;
        cube(mesh, Eigen::Matrix3d::Identity());
        constexpr double sentinel = -123.;
        std::vector<double> storage(9 * mesh.cells.nb() + 2, sentinel);

        SphericalHarmonicsCrossFrameField(mesh).compute(storage.data() + 1);

        EXPECT_EQ(storage.front(), sentinel);
        EXPECT_EQ(storage.back(), sentinel);
        for (GEO::index_t c = 0; c < mesh.cells.nb(); ++c) {
            const Eigen::Map<const sh4::Coefficients> q(storage.data() + 1 + 9 * c);
            EXPECT_LT((q - sh4::frame(Eigen::Matrix3d::Identity())).norm(), 1e-8);
        }
    }

    TEST(SHFrameField, PreservesMeshAttributes) {
        GEO::Mesh mesh;
        cube(mesh, Eigen::Matrix3d::Identity());
        const GEO::Mesh& input = mesh;
        GEO::Attribute<double> tag(input.cells.attributes(), "tag");
        GEO::Attribute<GEO::index_t> label(input.cell_facets.attributes(), "label");
        tag.fill(42.);
        label.fill(17);

        const auto check_attributes = [&]() {
            GEO::vector<std::string> cells, facets;
            input.cells.attributes().list_attribute_names(cells);
            input.cell_facets.attributes().list_attribute_names(facets);
            ASSERT_EQ(cells.size(), 1u);
            ASSERT_EQ(facets.size(), 1u);
            EXPECT_EQ(cells.front(), "tag");
            EXPECT_EQ(facets.front(), "label");
            for (const GEO::index_t c : input.cells)
                EXPECT_EQ(tag[c], 42.);
            for (const GEO::index_t f : input.cell_facets)
                EXPECT_EQ(label[f], 17u);
        };

        const SphericalHarmonicsCrossFrameField field(input);
        std::vector<double> result(9 * input.cells.nb());
        field.compute(result.data());
        check_attributes();

        // Simulate stale one-sided adjacency after a mesh edit.
        const GEO::index_t neighbor = input.cells.tet_adjacent(0, 1);
        ASSERT_NE(neighbor, GEO::NO_CELL);
        mesh.cells.set_adjacent(0, 1, GEO::NO_CELL);
        EXPECT_THROW(field.compute(result.data()), std::invalid_argument);
        check_attributes();

        mesh.cells.set_adjacent(0, 1, neighbor);
        field.compute(result.data());
        check_attributes();
    }

    TEST(SHFrameField, NonManifoldFace) {
        GEO::Mesh mesh;
        cube(mesh, Eigen::Matrix3d::Identity());
        mesh.cells.create_tet(0, 1, 3, 7);
        mesh.cells.connect();
        const SphericalHarmonicsCrossFrameField field(mesh);
        std::vector<double> output(9 * mesh.cells.nb());
        EXPECT_THROW(field.compute(output.data()), std::invalid_argument);
    }

    /**
     * @brief Export one oriented hex per tetrahedron of the TetWild model.
     * @details Cell c stores the SH coefficients of input tetrahedron c.
     *          The two faces normal to local axis i share the frame_axis label i.
     *          Axis labels are local to each cube, with no matching across cells.
     */
    static void export_tetwild_frames(const SphericalHarmonicsCrossFrameField::Discretization mode) {
        GEO::Mesh mesh;
        ASSERT_TRUE(mesh.load(std::string(TEST_DATA_PATH) + "tetwild_79851_out.vtk"));
        ASSERT_TRUE(mesh.cells.are_simplices());
        ASSERT_EQ(mesh.cells.nb(), 123u);
        mesh.cells.connect();

        if (mode == SphericalHarmonicsCrossFrameField::Discretization::FaceBased) {
            // Three near-coplanar tets in this fixture make the CR system ill-conditioned.
            // Lift their first vertex on the same side of the opposite face in memory only.
            constexpr double minimum_relative_height = 0.005;
            GEO::index_t adjusted = 0;
            for (const GEO::index_t c : mesh.cells) {
                const GEO::vec3& origin = mesh.cells.point(c, 1);
                const GEO::vec3 u = mesh.cells.point(c, 2) - origin;
                const GEO::vec3 v = mesh.cells.point(c, 3) - origin;
                const GEO::vec3 normal = GEO::normalize(GEO::cross(u, v));
                GEO::vec3& apex = mesh.vertices.point(mesh.cells.vertex(c, 0));
                const double height = GEO::dot(apex - origin, normal);
                const double minimum_height = minimum_relative_height * std::max(u.length(), v.length());
                if (std::abs(height) < minimum_height) {
                    apex += (std::copysign(minimum_height, height) - height) * normal;
                    ++adjusted;
                }
            }
            ASSERT_EQ(adjusted, 3u);
            for (const GEO::index_t c : mesh.cells) {
                const GEO::vec3& origin = mesh.cells.point(c, 0);
                ASSERT_GT(GEO::dot(mesh.cells.point(c, 1) - origin,
                                   GEO::cross(mesh.cells.point(c, 2) - origin,
                                              mesh.cells.point(c, 3) - origin)), 0.);
            }
            ASSERT_TRUE(mesh.save(get_current_test_name() + "_input.geogram"));
        }

        const GEO::index_t count = mesh.cells.nb();
        GEO::Mesh frames;
        frames.vertices.create_vertices(8 * count);
        frames.cells.create_hexes(count);
        GEO::Attribute<GEO::index_t> frame_axis(frames.cell_facets.attributes(), "frame_axis");
        GEO::Attribute<double> coefficients;
        coefficients.create_vector_attribute(frames.cells.attributes(), "sh_coefficients", 9);
        SphericalHarmonicsCrossFrameField field(mesh);
        field.discretization = mode;
        if (mode == SphericalHarmonicsCrossFrameField::Discretization::CellBased)
            field.initial_weight = field.alignment_weight;
        field.compute(coefficients.data());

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

            const Eigen::Map<const sh4::Coefficients> q(coefficients.data() + 9 * c);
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
            EXPECT_LT((sh4::frame(axes) - q).norm(), 1e-8);
        }
    }

    TEST(SHFrameField, TetWildHexFrames) {
        export_tetwild_frames(SphericalHarmonicsCrossFrameField::Discretization::FaceBased);
    }

    TEST(SHFrameField, TetWildCellBasedHexFrames) {
        export_tetwild_frames(SphericalHarmonicsCrossFrameField::Discretization::CellBased);
    }

    TEST(SHFrameField, EmptyAndInvalid) {
        GEO::Mesh mesh;

        SphericalHarmonicsCrossFrameField field(mesh);
        std::vector<double> output;
        EXPECT_NO_THROW(field.compute(nullptr));
        field.initial_weight = 0.;
        EXPECT_THROW(field.compute(output.data()), std::invalid_argument);
        field.initial_weight = .01;
        mesh.vertices.create_vertices(4);
        mesh.cells.create_tet(0, 1, 2, 3);
        output.resize(9 * mesh.cells.nb());
        EXPECT_THROW(field.compute(output.data()), std::invalid_argument);
    }
}
