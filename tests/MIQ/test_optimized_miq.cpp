#include <geolio/MIQ/optimized_miq.h>
#include <gtest/gtest.h>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace geolio::test
{
    /// The triangle's oriented tangent basis is the XY plane. A scale of
    /// sqrt(2) cancels its bounding-box diagonal, giving unit target stretch.
    class OptimizedMIQTest : public ::testing::Test {
    protected:
        void SetUp() override {
            mesh.vertices.create_vertex(GEO::vec3(0, 0, 0));
            mesh.vertices.create_vertex(GEO::vec3(1, 0, 0));
            mesh.vertices.create_vertex(GEO::vec3(0, 1, 0));
            mesh.facets.create_triangle(0, 1, 2);
            mesh.facets.connect();
            uv.create_vector_attribute(mesh.facet_corners.attributes(), "uv", 2);
        }

        GEO::Mesh mesh;
        GEO::Attribute<double> uv;
    };

    TEST_F(OptimizedMIQTest, MeasuresSignedAreaAndStretch) {
        geolio::MixedIntegerQuadrangulation solver(mesh, uv);
        solver.scale = std::sqrt(2.0);
        uv.fill(0);
        uv[2] = 2;
        uv[5] = -1;
        // diag(2,-1) has stretches (2,1) and signed area ratio -2.
        const auto quality = solver.quality();
        EXPECT_DOUBLE_EQ(quality.min_determinant, -2);
        EXPECT_EQ(quality.flipped, 1u);
        EXPECT_EQ(quality.flat, 0u);
        EXPECT_DOUBLE_EQ(quality.max_distortion, 1);
        EXPECT_DOUBLE_EQ(quality.rms_distortion, std::sqrt(0.5));
        uv[5] = 0;
        EXPECT_EQ(solver.quality().flat, 1u);
        uv[5] = std::numeric_limits<double>::infinity();
        EXPECT_THROW((void)solver.quality(), std::runtime_error);
    }

    TEST_F(OptimizedMIQTest, ReducesStretchBeforeRounding) {
        geolio::OptimizedMIQ solver(mesh, uv);
        solver.mode = geolio::MixedIntegerQuadrangulation::Mode::Seamless;
        solver.scale = std::sqrt(2.0);
        const double axes[] = {2, 0, 0, 0, 0.5, 0};
        solver.initialize_cross_field(2, axes);
        solver.repair_iterations = 0;
        solver.compute();
        const auto initial = solver.quality();
        EXPECT_DOUBLE_EQ(initial.max_distortion, 1);
        solver.repair_iterations = 30;
        solver.compute();
        const auto improved = solver.quality();
        EXPECT_GT(improved.min_determinant, 0);
        EXPECT_LT(improved.max_distortion, initial.max_distortion);
        EXPECT_LT(improved.rms_distortion, initial.rms_distortion);
        EXPECT_DOUBLE_EQ(uv[0], 0);
        EXPECT_DOUBLE_EQ(uv[1], 0);
    }

    TEST_F(OptimizedMIQTest, RepairsCollapsedContinuousChart) {
        geolio::OptimizedMIQ solver(mesh, uv);
        solver.mode = geolio::MixedIntegerQuadrangulation::Mode::Seamless;
        solver.scale = std::sqrt(2.0);
        solver.stiffening_iterations = 0;
        const double parallel[] = {1, 0, 0, 1, 0, 0};
        solver.initialize_cross_field(2, parallel);
        solver.repair_iterations = 0;
        solver.compute();
        EXPECT_EQ(solver.quality().flat, 1u);
        solver.repair_iterations = 30;
        solver.compute();
        EXPECT_GT(solver.quality().min_determinant, 0);
    }

    TEST_F(OptimizedMIQTest, RepairsInvertedPair) {
        uv.destroy();
        mesh.vertices.create_vertex(GEO::vec3(0, -1, 0));
        mesh.facets.create_triangle(1, 0, 3);
        mesh.facets.connect();
        uv.create_vector_attribute(mesh.facet_corners.attributes(), "uv", 2);
        geolio::OptimizedMIQ solver(mesh, uv);
        solver.mode = geolio::MixedIntegerQuadrangulation::Mode::Seamless;
        solver.stiffening_iterations = 0;
        solver.scale = std::sqrt(5.0);
        // Opposite rotations with sine 0.35, and a longer second axis
        // below the shared edge. The continuous fit averages the two
        // tangential derivatives, reversing the top triangle.
        constexpr double sine = 0.35;
        const double cosine = std::sqrt(1 - sine * sine);
        const double axes[] = {cosine, sine, 0, -sine, cosine, 0,
                               cosine, -sine, 0, 20 * sine, 20 * cosine, 0};
        solver.initialize_cross_field(2, axes);
        solver.repair_iterations = 0;
        solver.compute();
        EXPECT_EQ(solver.quality().flipped, 1u);
        solver.repair_iterations = 30;
        solver.compute();
        EXPECT_GT(solver.quality().min_determinant, 0);
    }

    TEST_F(OptimizedMIQTest, InvalidSettingsAndImpossibleCornersPreserveOutput) {
        geolio::OptimizedMIQ solver(mesh, uv);
        uv.fill(17);
        solver.repair_iterations = -1;
        EXPECT_THROW(solver.compute(), std::invalid_argument);
        solver.repair_iterations = 30;
        solver.distortion_weight = std::numeric_limits<double>::quiet_NaN();
        EXPECT_THROW(solver.compute(), std::invalid_argument);
        solver.distortion_weight = 0.1;
        EXPECT_THROW(solver.compute(), std::invalid_argument);
        for (GEO::index_t i = 0; i < 6; ++i) {
            EXPECT_DOUBLE_EQ(uv[i], 17);
        }
    }
}
