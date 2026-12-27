#include <geolio/MIQ/cross_field_matching.h>
#include <geolio/MIQ/nrosy_field.h>
#include <geolio/MIQ/mixed_integer_quadrangulation.h>
#include <cmath>
#include <limits>
#include <numbers>
#include <gtest/gtest.h>
#include <fstream>
#include <stdexcept>
#include <string>

namespace geolio::test
{
    namespace
    {
        /// Construct the original mesh without precomputing adjacency.
        void build_mesh(GEO::Mesh& mesh, const Eigen::MatrixXd& vertices, const Eigen::MatrixXi& faces) {
            mesh.vertices.create_vertices(vertices.rows());
            for (const auto vertex : mesh.vertices) {
                mesh.vertices.point(vertex) = GEO::vec3(vertices(vertex, 0), vertices(vertex, 1), vertices(vertex, 2));
            }
            for (Eigen::Index face = 0; face < faces.rows(); ++face) {
                mesh.facets.create_triangle(faces(face, 0), faces(face, 1), faces(face, 2));
            }
        }

        /// Read a matrix in facet or vertex order from the offline reference.
        template<typename Matrix>
        void read_matrix(std::istream& input, Matrix& matrix) {
            for (Eigen::Index row = 0; row < matrix.rows(); ++row) {
                for (Eigen::Index column = 0; column < matrix.cols(); ++column) {
                    ASSERT_TRUE(input >> matrix(row, column));
                }
            }
        }

        /// Compare both the worst coefficient and the RMS over the whole operator.
        void check_matrix(const Eigen::MatrixXd& actual, const Eigen::MatrixXd& expected) {
            ASSERT_EQ(actual.rows(), expected.rows());
            ASSERT_EQ(actual.cols(), expected.cols());
            const Eigen::MatrixXd error = actual - expected;
            EXPECT_LE(error.cwiseAbs().maxCoeff(), 1e-12);
            EXPECT_LE(std::sqrt(error.squaredNorm() / error.size()), 1e-13);
        }
    }

    TEST(MIQSurface, MatchesIndependentTetrahedronReference) {
        std::ifstream input(std::string(TEST_DATA_PATH) + "miq_reference/surface.txt");
        ASSERT_TRUE(input);
        Eigen::MatrixXd vertices(4, 3), first(4, 3), second(4, 3);
        Eigen::MatrixXi faces(4, 3), mismatch(4, 3), seams(4, 3);
        Eigen::VectorXi singular(4);
        Eigen::MatrixXd aligned_first(4, 3), aligned_second(4, 3);
        read_matrix(input, vertices);
        read_matrix(input, faces);
        read_matrix(input, first);
        read_matrix(input, second);
        read_matrix(input, mismatch);
        read_matrix(input, singular);
        read_matrix(input, seams);
        read_matrix(input, aligned_first);
        read_matrix(input, aligned_second);
        int count = 0;
        ASSERT_TRUE(input >> count);
        ASSERT_EQ(count, 6);
        Eigen::MatrixXd cut_vertices(count, 3), gradient(12, count);
        Eigen::MatrixXi cut_faces(4, 3);
        Eigen::VectorXd areas(4);
        read_matrix(input, cut_vertices);
        read_matrix(input, cut_faces);
        read_matrix(input, areas);
        read_matrix(input, gradient);
        ASSERT_FALSE(HasFatalFailure());

        GEO::Mesh mesh;
        build_mesh(mesh, vertices, faces);
        const geolio::miq::Surface surface(mesh);
        const auto field = geolio::CrossFieldMatching::compute(surface, first, second);
        EXPECT_EQ(field.mismatch, mismatch);
        EXPECT_EQ(field.singular, singular);
        EXPECT_EQ(field.seams, seams);
        check_matrix(field.first, aligned_first);
        check_matrix(field.second, aligned_second);

        Eigen::MatrixXi split_faces;
        const int split_count = geolio::miq::cut_surface(surface, field.seams, split_faces);
        EXPECT_EQ(split_faces, cut_faces);
        ASSERT_EQ(split_count, count);
        Eigen::MatrixXd matrix = Eigen::MatrixXd::Zero(12, count);
        Eigen::VectorXd double_area(4);
        for (int face = 0; face < 4; ++face) {
            const auto element = geolio::miq::gradient(surface, face);
            double_area(face) = element.double_area;
            for (int local = 0; local < 3; ++local) {
                const int index = split_faces(face, local);
                EXPECT_EQ(surface.point(surface.vertex(face, local)), cut_vertices.row(index));
                for (int axis = 0; axis < 3; ++axis) {
                    matrix(4 * axis + face, index) = element.basis(local, axis);
                }
            }
        }
        check_matrix(matrix, gradient);
        check_matrix(double_area, areas);
    }

    TEST(MIQSurface, PreservesOpenBoundaryAndPrunesInteriorEdge) {
        Eigen::MatrixXd vertices(4, 3);
        vertices << 0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0;
        Eigen::MatrixXi faces(2, 3);
        faces << 0, 1, 2, 0, 2, 3;
        Eigen::MatrixXd first(2, 3), second(2, 3);
        first << 1, 0, 0, 0, 1, 0;
        second << 0, 1, 0, -1, 0, 0;
        GEO::Mesh mesh;
        build_mesh(mesh, vertices, faces);
        const geolio::miq::Surface surface(mesh);
        EXPECT_EQ(surface.adjacent(0, 2), 1);
        EXPECT_EQ(surface.opposite(0, 2), 0);
        EXPECT_EQ(surface.adjacent(0, 0), -1);
        const auto field = geolio::CrossFieldMatching::compute(surface, first, second);
        EXPECT_TRUE(field.mismatch.isZero());
        EXPECT_TRUE(field.singular.isZero());
        EXPECT_EQ(field.seams.sum(), 4);
        EXPECT_EQ(field.seams(0, 2), 0);
        EXPECT_EQ(field.seams(1, 0), 0);
        Eigen::MatrixXi split_faces;
        const int split_count = geolio::miq::cut_surface(surface, field.seams, split_faces);
        EXPECT_EQ(split_count, vertices.rows());
        EXPECT_EQ(split_faces, faces);
    }

    TEST(MIQSurface, RejectsInconsistentOrientationAndInvalidTriangles) {
        Eigen::MatrixXd vertices(4, 3);
        vertices << 0, 0, 0, 1, 0, 0, 0, 1, 0, 2, 0, 0;
        Eigen::MatrixXi faces(2, 3);
        const auto check_invalid = [&]() {
            GEO::Mesh mesh;
            build_mesh(mesh, vertices, faces);
            EXPECT_THROW((void)geolio::miq::Surface(mesh), std::invalid_argument);
        };
        faces << 0, 1, 2, 0, 3, 2;
        check_invalid();
        faces.resize(1, 3);
        faces << 0, 1, 3;
        check_invalid();
        vertices(3, 1) = std::numeric_limits<double>::infinity();
        check_invalid();
    }

    TEST(MIQSurface, IndependentNRosyAndMatching) {
        GEO::Mesh mesh;
        mesh.vertices.create_vertices(4);
        mesh.vertices.point(0) = GEO::vec3(0, 0, 0);
        mesh.vertices.point(1) = GEO::vec3(1, 0, 0);
        mesh.vertices.point(2) = GEO::vec3(1, 1, 0);
        mesh.vertices.point(3) = GEO::vec3(0, 1, 0);
        mesh.facets.create_triangle(0, 1, 2);
        mesh.facets.create_triangle(0, 2, 3);
        const geolio::miq::Surface surface(mesh);
        geolio::NRosyField solver(surface);
        EXPECT_THROW((void)solver.compute(), std::invalid_argument);
        EXPECT_THROW(solver.set_hard_constraint(2, Eigen::Vector3d::UnitX()), std::invalid_argument);
        EXPECT_THROW(solver.set_hard_constraint(0, Eigen::Vector3d::UnitZ()), std::invalid_argument);
        EXPECT_THROW(solver.set_soft_alpha(-1), std::invalid_argument);
        solver.set_hard_constraint(0, Eigen::Vector3d::UnitX());
        EXPECT_THROW((void)solver.compute(0), std::invalid_argument);
        Eigen::VectorXd indices;
        const Eigen::MatrixXd directions = solver.compute(6, &indices);
        EXPECT_TRUE(indices.isZero());
        EXPECT_EQ(indices.size(), 4);
        Eigen::MatrixXd expected = Eigen::MatrixXd::Zero(2, 3);
        expected.col(0).setOnes();
        check_matrix(directions, expected);
        solver.set_soft_constraint(1, 0.5, Eigen::Vector3d::UnitX());
        check_matrix(solver.compute(4, nullptr, geolio::NRosyField::Solver::SimplicialLDLT), expected);
        solver.set_soft_alpha(1);
        check_matrix(solver.compute(), expected);
        solver.reset_constraints();
        solver.set_soft_constraint(1, 0.5, Eigen::Vector3d::UnitX());
        EXPECT_THROW((void)solver.compute(), std::invalid_argument);
        solver.set_soft_alpha(0.5);
        solver.set_hard_constraint(0, Eigen::Vector3d::UnitX());
        solver.set_hard_constraint(1, Eigen::Vector3d::UnitX());
        check_matrix(solver.compute(), expected);
        EXPECT_THROW((void)geolio::CrossFieldMatching::compute(surface, directions,
            Eigen::MatrixXd::Zero(2, 3)), std::invalid_argument);
        EXPECT_EQ(mesh.facets.adjacent(0, 2), GEO::NO_FACET);
    }

    TEST(MIQSurface, HardJumpsUseRequestedDegree) {
        GEO::Mesh mesh;
        mesh.vertices.create_vertices(5);
        mesh.vertices.point(0) = GEO::vec3(0, 0, 0);
        mesh.vertices.point(1) = GEO::vec3(1, 0, 0);
        mesh.vertices.point(2) = GEO::vec3(0, 1, 0);
        mesh.vertices.point(3) = GEO::vec3(-1, 0, 0);
        mesh.vertices.point(4) = GEO::vec3(0, -1, 0);
        for (GEO::index_t face = 0; face < 4; ++face) {
            mesh.facets.create_triangle(0, 1 + face, 1 + (face + 1) % 4);
        }
        const geolio::miq::Surface surface(mesh);
        geolio::NRosyField solver(surface);
        // Three 14-degree turns and a closing gap of 42 degrees. Only the
        // sixfold field crosses its half-period threshold (30 vs 45 degrees).
        for (const auto face : mesh.facets) {
            const double angle = face * 14.0 * std::numbers::pi / 180.0;
            solver.set_hard_constraint(face, {std::cos(angle), std::sin(angle), 0});
        }
        Eigen::VectorXd indices;
        (void)solver.compute(4, &indices);
        EXPECT_TRUE(indices.isZero());
        (void)solver.compute(6, &indices);
        EXPECT_NEAR(std::abs(indices(0)), 1.0 / 6, 1e-15);
        EXPECT_TRUE(indices.tail(4).isZero());
    }

    TEST(MIQSurface, PlanarInputAndInvalidFeaturePreserveCallerData) {
        GEO::Mesh mesh(2);
        mesh.vertices.create_vertices(3);
        mesh.vertices.point<2>(0) = GEO::vec2(0, 0);
        mesh.vertices.point<2>(1) = GEO::vec2(1, 0);
        mesh.vertices.point<2>(2) = GEO::vec2(0, 1);
        mesh.facets.create_triangle(0, 1, 2);
        GEO::Attribute<double> uv;
        EXPECT_THROW(geolio::MixedIntegerQuadrangulation(mesh, uv), std::invalid_argument);
        uv.create_vector_attribute(mesh.facet_corners.attributes(), "tex_coord", 2);
        uv[0] = 17;
        geolio::MixedIntegerQuadrangulation solver(mesh, uv);
        std::vector<double> field;
        EXPECT_THROW(solver.get_cross_field(field), std::logic_error);
        const double direction[] = {1, 0, 0};
        solver.initialize_cross_field(1, direction);
        solver.get_cross_field(field);
        EXPECT_EQ(field, (std::vector<double>{1, 0, 0, 0, 1, 0}));
        const double invalid[] = {0, 0, 1};
        EXPECT_THROW(solver.initialize_cross_field(1, invalid), std::invalid_argument);
        solver.get_cross_field(field);
        EXPECT_EQ(field, (std::vector<double>{1, 0, 0, 0, 1, 0}));
        solver.scale = 0;
        EXPECT_THROW(solver.compute(), std::invalid_argument);
        solver.scale = 30;
        solver.hard_features = {{0, 3}};
        EXPECT_THROW(solver.compute(), std::invalid_argument);
        EXPECT_EQ(uv[0], 17);

        // With the first vertex fixed and unit gradient scale, the combed
        // axes give u = y and v = -x on the entire reference triangle.
        solver.hard_features.clear();
        solver.scale = std::sqrt(2.0);
        solver.compute();
        for (GEO::index_t local = 0; local < 3; ++local) {
            const auto corner = mesh.facets.corner(0, local);
            const GEO::vec2 point = mesh.vertices.point<2>(local);
            EXPECT_NEAR(uv[2 * corner], point.y, 1e-10);
            EXPECT_NEAR(uv[2 * corner + 1], -point.x, 1e-10);
        }
    }
}
