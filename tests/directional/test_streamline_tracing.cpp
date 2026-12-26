//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/10/27.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#include <geogram/voronoi/CVT.h>
#include <gtest/gtest.h>
#include <geolio/directional/streamline_tracing.h>
#include <geolio/directional/curvature_frame_field.h>
#include <geolio/directional/sh_frame_field.h>
#include <geolio/directional/algohex_sh_frame_field.h>

#include "../utils.h"

namespace geolio::test
{
    /// Multiple seeds at the same interior point must not all follow the first stored axis.
    static void check_initial_axes(StreamlineTracer& tracer, const double* axes, GEO::index_t count) {
        constexpr GEO::index_t seeds = 256;
        std::vector<double> points(3 * seeds, .2);
        tracer.set_initial_points(seeds, points.data());
        tracer.trace(1);
        const auto& path = tracer.traced_points();
        ASSERT_EQ(path.size(), 2 * seeds);
        std::vector<bool> seen(2 * count);
        for (GEO::index_t i = 0; i < seeds; ++i) {
            const GEO::vec3 step = path[seeds + i].point - path[i].point;
            ASSERT_GT(GEO::length(step), 1e-10);
            bool matched = false;
            for (GEO::index_t axis = 0; axis < count; ++axis) {
                const GEO::vec3 direction(axes + 3 * axis);
                const double cosine = GEO::dot(GEO::normalize(step), GEO::normalize(direction));
                if (std::abs(cosine) > 1. - 1e-10) {
                    seen[2 * axis + (cosine < 0.)] = true;
                    matched = true;
                }
            }
            ASSERT_TRUE(matched);
        }
        for (const bool visited : seen)
            EXPECT_TRUE(visited);
    }

    TEST(StreamlineInitialDirection, BothSHSolversUseAllCellAxes) {
        GEO::Mesh mesh;
        mesh.vertices.create_vertices(4);
        mesh.vertices.point(0) = GEO::vec3(0, 0, 0);
        mesh.vertices.point(1) = GEO::vec3(1, 0, 0);
        mesh.vertices.point(2) = GEO::vec3(0, 1, 0);
        mesh.vertices.point(3) = GEO::vec3(0, 0, 1);
        mesh.cells.create_tet(0, 1, 2, 3);
        mesh.cells.connect();
        const SphericalHarmonicsFrameField smooth(mesh);
        const AlgoHexSHFrameField algohex(mesh);
        const SHFrameFieldBase* solvers[] = {&smooth, &algohex};
        for (const auto* solver : solvers) {
            double axes[9];
            solver->compute_frames(axes);
            StreamlineVolumetricTracer tracer(mesh);
            tracer.set_per_cell_directions(3, axes);
            check_initial_axes(tracer, axes, 3);
        }
    }

    TEST(StreamlineInitialDirection, SurfaceUsesBothTangentsAndSkipsNormalAndZero) {
        GEO::Mesh mesh;
        mesh.vertices.create_vertices(3);
        mesh.vertices.point(0) = GEO::vec3(0, 0, 0);
        mesh.vertices.point(1) = GEO::vec3(1, 0, 0);
        mesh.vertices.point(2) = GEO::vec3(0, 1, 0);
        mesh.facets.create_triangle(0, 1, 2);
        mesh.facets.connect();
        const double directions[] = {0, 0, 1, 0, 0, 0, 2, 0, 0, 0, .5, 0};
        StreamlineSurficialTracer tracer(mesh);
        tracer.set_per_facet_directions(4, directions);
        check_initial_axes(tracer, directions + 6, 2);
        tracer.set_per_facet_directions(2, directions + 6);
        check_initial_axes(tracer, directions + 6, 2);
    }

    TEST(StreamlineInitialDirection, KeepsHeadingAcrossPermutedSurfaceAxes) {
        GEO::Mesh mesh;
        mesh.vertices.create_vertices(4);
        mesh.vertices.point(0) = GEO::vec3(0, 0, 0);
        mesh.vertices.point(1) = GEO::vec3(1, 0, 0);
        mesh.vertices.point(2) = GEO::vec3(0, 1, 0);
        mesh.vertices.point(3) = GEO::vec3(1, 1, 0);
        mesh.facets.create_triangle(0, 1, 2);
        mesh.facets.create_triangle(2, 1, 3);
        mesh.facets.connect();
        StreamlineSurficialTracer tracer(mesh);
        const double axes[] = {1, 0, 0, 0, 1, 0, 0, -1, 0, -1, 0, 0};
        tracer.set_per_facet_directions(2, axes);
        constexpr GEO::index_t seeds = 128;
        std::vector<double> points(3 * seeds, .25);
        tracer.set_initial_points(seeds, points.data());
        tracer.trace(1);
        tracer.trace(1);
        const auto& path = tracer.traced_points();
        GEO::index_t crossed = 0;
        for (GEO::index_t i = 0; i < seeds; ++i) {
            const auto& middle = path[seeds + i];
            if (middle.element != 1)
                continue;
            ++crossed;
            const auto first = middle.point - path[i].point;
            const auto second = path[2 * seeds + i].point - middle.point;
            ASSERT_GT(GEO::length(second), 1e-10);
            EXPECT_NEAR(GEO::dot(GEO::normalize(first), GEO::normalize(second)), 1., 1e-12);
        }
        EXPECT_GT(crossed, 0);
    }

    class StreamlineTracerTest : public ::testing::Test {
    protected:
        virtual void initialize_points() = 0;

        virtual void initialize_directions() = 0;

        virtual void initialize_tracer() = 0;

        void save_result(const std::shared_ptr<StreamlineTracer>& tracer) {
            GEO::Attribute<GEO::index_t> mesh_v_tracing_times(mesh_.vertices.attributes(), "tracing_times");
            GEO::Attribute<GEO::index_t> mesh_e_point_idx(mesh_.edges.attributes(), "point_idx");
            tracer->append_tracing_points_to_mesh(mesh_, &mesh_v_tracing_times, &mesh_e_point_idx);
            EXPECT_TRUE(mesh_.save(get_current_test_name()+".geogram"));
        }

        GEO::Mesh mesh_;

        const GEO::index_t points_nb_ = 1e3;
        std::vector<double> points_;

        const GEO::index_t N_ = 3;
        std::vector<double> directions_;
    };

    class StreamlineSurficialTracerTest : public StreamlineTracerTest {
    protected:
        void initialize_points() override {
            GEO::CentroidalVoronoiTesselation CVT(&mesh_);
            CVT.compute_initial_sampling(points_nb_);
            CVT.Newton_iterations(30);

            points_.reserve(3*points_nb_);
            for (GEO::index_t v = 0; v < points_nb_; ++v) {
                const auto& p = CVT.embedding(v);
                points_.push_back(p[0]);
                points_.push_back(p[1]);
                points_.push_back(p[2]);
            }
        }

        void initialize_directions() override {
            CurvatureFrameField field(mesh_);
            field.volumetric = false;
            ASSERT_EQ(N_, 3);
            directions_.resize(field.value_count());
            field.compute(directions_.data());
        }

        void initialize_tracer() override {
            tracer_ = std::make_shared<StreamlineSurficialTracer>(mesh_);
            tracer_->set_initial_points(points_nb_, points_.data());
            tracer_->set_per_facet_directions(N_, directions_.data());
        }

        void SetUp() override {
            ASSERT_TRUE(mesh_.load(std::string(TEST_DATA_PATH)+"three_holes.geogram"));

            initialize_points();
            initialize_directions();
            initialize_tracer();
        }

        std::shared_ptr<StreamlineSurficialTracer> tracer_;
    };

    TEST_F(StreamlineSurficialTracerTest, constant_steps) {
        tracer_->trace(30);
        tracer_->smooth();
        save_result(tracer_);
    }

    class StreamlineVolumetricTracerTest : public StreamlineTracerTest {
    protected:
        void initialize_points() override {
            GEO::CentroidalVoronoiTesselation CVT(&mesh_);
            CVT.set_volumetric(true);
            CVT.compute_initial_sampling(points_nb_);
            CVT.Newton_iterations(30);

            points_.reserve(3*points_nb_);
            for (GEO::index_t v = 0; v < points_nb_; ++v) {
                const auto& p = CVT.embedding(v);
                points_.push_back(p[0]);
                points_.push_back(p[1]);
                points_.push_back(p[2]);
            }
        }

        void initialize_directions() override {
            mesh_.cells.compute_borders();

            CurvatureFrameField field(mesh_);
            field.volumetric = true;
            ASSERT_EQ(N_, 3);
            directions_.resize(field.value_count());
            field.compute(directions_.data());
        }

        void initialize_tracer() override {
            tracer_ = std::make_shared<StreamlineVolumetricTracer>(mesh_);
            tracer_->set_initial_points(points_nb_, points_.data());
            tracer_->set_per_cell_directions(N_, directions_.data());
        }

        void SetUp() override {
            ASSERT_TRUE(mesh_.load(std::string(TEST_DATA_PATH)+"three_holes_tets.geogram"));

            initialize_points();
            initialize_directions();
            initialize_tracer();
        }

        std::shared_ptr<StreamlineVolumetricTracer> tracer_;
    };

    TEST_F(StreamlineVolumetricTracerTest, constant_steps) {
        tracer_->trace(30);
        tracer_->smooth();
        save_result(tracer_);
    }
}
