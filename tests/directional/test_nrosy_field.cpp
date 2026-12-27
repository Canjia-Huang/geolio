#ifdef GEOLIO_ENABLE_COMISO
#include <geolio/directional/nrosy_field.h>
#include <gtest/gtest.h>
#include <cmath>
#include <numbers>

namespace geolio::test
{
    namespace
    {
        /// Compare both the worst coefficient and the RMS over the whole operator.
        void check_matrix(const Eigen::MatrixXd& actual, const Eigen::MatrixXd& expected) {
            ASSERT_EQ(actual.rows(), expected.rows());
            ASSERT_EQ(actual.cols(), expected.cols());
            const Eigen::MatrixXd error = actual - expected;
            EXPECT_LE(error.cwiseAbs().maxCoeff(), 1e-12);
            EXPECT_LE(std::sqrt(error.squaredNorm() / error.size()), 1e-13);
        }
    }

    TEST(NRosyFieldTest, ConstraintsAndSolverModes) {
        GEO::Mesh mesh;
        mesh.vertices.create_vertices(4);
        mesh.vertices.point(0) = GEO::vec3(0, 0, 0);
        mesh.vertices.point(1) = GEO::vec3(1, 0, 0);
        mesh.vertices.point(2) = GEO::vec3(1, 1, 0);
        mesh.vertices.point(3) = GEO::vec3(0, 1, 0);
        mesh.facets.create_triangle(0, 1, 2);
        mesh.facets.create_triangle(0, 2, 3);
        const geolio::TriangleSurface surface(mesh);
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
        EXPECT_EQ(mesh.facets.adjacent(0, 2), GEO::NO_FACET);
    }

    TEST(NRosyFieldTest, HardJumpsUseRequestedDegree) {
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
        const geolio::TriangleSurface surface(mesh);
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

    TEST(NRosyFieldTest, UnfoldingPreservesFacetOrderAndTangency) {
        GEO::Mesh mesh;
        mesh.vertices.create_vertices(4);
        mesh.vertices.point(0) = GEO::vec3(0, 0, 0);
        mesh.vertices.point(1) = GEO::vec3(1, 0, 0);
        mesh.vertices.point(2) = GEO::vec3(0, 1, 0);
        mesh.vertices.point(3) = GEO::vec3(0, 0, 1);
        mesh.facets.create_triangle(0, 1, 2);
        mesh.facets.create_triangle(1, 0, 3);

        // Unfolding around +X maps +Y to -Z. Use order one to exclude
        // equivalent rotated representatives. Allow roundoff from trig at pi/2.
        geolio::NRosyField field(mesh);
        field.degree = 1;
        field.set_hard_constraint(0, Eigen::Vector3d::UnitY());
        GEO::Attribute<double> directions;
        directions.create_vector_attribute(mesh.facets.attributes(), "directions", 3);
        ASSERT_EQ(field.value_count(), directions.size() * directions.dimension());
        field.compute(directions.data());
        const Eigen::Map<const Eigen::Matrix<double, 3, 2>> output(directions.data());
        Eigen::Matrix<double, 3, 2> expected;
        expected.col(0) = Eigen::Vector3d::UnitY();
        expected.col(1) = -Eigen::Vector3d::UnitZ();
        check_matrix(output, expected);
        EXPECT_EQ(mesh.facets.adjacent(0, 0), GEO::NO_FACET);
    }

    TEST(NRosyFieldTest, FacetBuffersAndDisconnectedPlanarComponents) {
        GEO::Mesh mesh(2);
        EXPECT_THROW((void)geolio::NRosyField(mesh), std::invalid_argument);
        mesh.vertices.create_vertices(6);
        for (GEO::index_t start : {0u, 3u}) {
            mesh.vertices.point<2>(start) = GEO::vec2(start, 0);
            mesh.vertices.point<2>(start + 1) = GEO::vec2(start + 1, 0);
            mesh.vertices.point<2>(start + 2) = GEO::vec2(start, 1);
            mesh.facets.create_triangle(start, start + 1, start + 2);
        }
        geolio::NRosyField field(mesh);
        ASSERT_EQ(field.value_count(), 6u);
        ASSERT_EQ(field.frame_value_count(), 24u);
        std::vector<double> directions(field.value_count(), 17);
        std::vector<double> indices(mesh.vertices.nb(), 18);
        EXPECT_THROW(field.compute(nullptr), std::invalid_argument);
        EXPECT_THROW(field.compute_frames(nullptr), std::invalid_argument);
        field.set_hard_constraint(0, Eigen::Vector3d::UnitX());
        EXPECT_THROW(field.compute(directions.data(), indices.data()), std::invalid_argument);
        EXPECT_EQ(directions, std::vector<double>(6, 17));
        EXPECT_EQ(indices, std::vector<double>(6, 18));
        field.anchor_components(std::numbers::pi / 2);
        field.degree = 3;
        field.compute(directions.data(), indices.data());
        EXPECT_EQ(indices, std::vector<double>(6, 0));
        ASSERT_EQ(field.frame_value_count(), 18u);
        std::vector<double> frames(field.frame_value_count());
        field.compute_frames(frames.data());
        for (const auto face : mesh.facets) {
            const Eigen::Map<const Eigen::Vector3d> axis(directions.data() + 3 * face);
            EXPECT_TRUE(axis.isApprox(Eigen::Vector3d::UnitY(), 1e-14));
            for (int k = 0; k < field.degree; ++k) {
                const Eigen::Map<const Eigen::Vector3d> ray(frames.data() + 9 * face + 3 * k);
                const double angle = 2 * k * std::numbers::pi / 3;
                EXPECT_TRUE(ray.isApprox(Eigen::Vector3d(-std::sin(angle), std::cos(angle), 0), 1e-14));
            }
        }
        field.degree = 0;
        EXPECT_THROW((void)field.frame_value_count(), std::invalid_argument);
        EXPECT_THROW(field.compute(directions.data()), std::invalid_argument);
    }
}
#endif
