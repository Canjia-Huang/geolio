#include <geolio/MIQ/details/surface.h>
#include <geolio/MIQ/miq.h>
#include <cmath>
#include <gtest/gtest.h>
#include <fstream>
#include <stdexcept>
#include <string>

namespace geolio::test
{
    namespace
    {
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

        const geolio::miq::Surface surface(vertices, faces);
        const auto field = geolio::miq::comb_field(vertices, faces, surface, first, second);
        EXPECT_EQ(field.mismatch, mismatch);
        EXPECT_EQ(field.singular, singular);
        EXPECT_EQ(field.seams, seams);
        check_matrix(field.first, aligned_first);
        check_matrix(field.second, aligned_second);

        Eigen::MatrixXd split_vertices;
        Eigen::MatrixXi split_faces;
        geolio::miq::cut_surface(vertices, faces, surface, field.seams, split_vertices, split_faces);
        EXPECT_EQ(split_faces, cut_faces);
        EXPECT_EQ(split_vertices, cut_vertices);
        Eigen::SparseMatrix<double> matrix;
        Eigen::VectorXd double_area;
        geolio::miq::gradient(split_vertices, split_faces, matrix, double_area);
        check_matrix(matrix.toDense(), gradient);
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
        const geolio::miq::Surface surface(vertices, faces);
        EXPECT_EQ(surface.adjacent(0, 2), 1);
        EXPECT_EQ(surface.opposite(0, 2), 0);
        EXPECT_EQ(surface.adjacent(0, 0), -1);
        const auto field = geolio::miq::comb_field(vertices, faces, surface, first, second);
        EXPECT_TRUE(field.mismatch.isZero());
        EXPECT_TRUE(field.singular.isZero());
        EXPECT_EQ(field.seams.sum(), 4);
        EXPECT_EQ(field.seams(0, 2), 0);
        EXPECT_EQ(field.seams(1, 0), 0);
        Eigen::MatrixXd split_vertices;
        Eigen::MatrixXi split_faces;
        geolio::miq::cut_surface(vertices, faces, surface, field.seams, split_vertices, split_faces);
        EXPECT_EQ(split_vertices, vertices);
        EXPECT_EQ(split_faces, faces);
    }

    TEST(MIQSurface, RejectsInconsistentOrientationAndInvalidTriangles) {
        Eigen::MatrixXd vertices(4, 3);
        vertices << 0, 0, 0, 1, 0, 0, 0, 1, 0, 2, 0, 0;
        Eigen::MatrixXi faces(2, 3);
        faces << 0, 1, 2, 0, 3, 2;
        EXPECT_THROW(geolio::miq::Surface(vertices, faces), std::invalid_argument);
        faces.resize(1, 3);
        faces << 0, 1, 3;
        EXPECT_THROW(geolio::miq::Surface(vertices, faces), std::invalid_argument);
        faces << 0, 1, 4;
        EXPECT_THROW(geolio::miq::Surface(vertices, faces), std::invalid_argument);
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
