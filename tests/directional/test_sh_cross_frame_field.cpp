//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/12/25.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#include <geolio/directional/sh_cross_frame_field.h>
#include <geolio/directional/spherical_harmonics.h>
#include <gtest/gtest.h>
#include <algorithm>
#include <array>
#include <random>
#include <vector>

namespace geolio::test
{
    TEST(SHFrameField, BasisSymmetryAndDerivative) {
        Eigen::Matrix<double, 9, 1> reference = Eigen::Matrix<double, 9, 1>::Zero();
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
            const Eigen::Map<const Eigen::Matrix<double, 9, 1>> q(result.data() + 9 * i);
            EXPECT_LT((q - sh4::frame(R)).norm(), 1e-4);
        }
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
                const Eigen::Map<const Eigen::Matrix<double, 9, 1>> q(data.data() + 9 * cell);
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
            const Eigen::Map<const Eigen::Matrix<double, 9, 1>> q(result.data() + 9 * i);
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
            const Eigen::Map<const Eigen::Matrix<double, 9, 1>> q(storage.data() + 1 + 9 * c);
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
