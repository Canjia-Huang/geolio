//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/12/24.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#include <geolio/CubeCover/cubecover.h>
#include <geolio/CubeCover/algohex_cubecover.h>
#include <geolio/CubeCover/scof_cubecover.h>
#include <geolio/common/log.h>
#include <geolio/common/octahedral_rotations.h>
#include <gtest/gtest.h>
#include <spdlog/sinks/ringbuffer_sink.h>
#include <algorithm>
#include <array>
#include <fstream>
#include <initializer_list>
#include <cmath>
#include <limits>
#include <memory>
#include <set>
#include <string>
#include <vector>

namespace geolio::test {
    namespace
    {
        /// Captures library diagnostics for one test without replacing existing sinks.
        class ScopedLogCapture final {
        public:
            /// Attach to the logger in the module that runs the solver.
            ScopedLogCapture() {
                sink_->set_pattern("%l %v");
                logger_->sinks().push_back(sink_);
            }

            ScopedLogCapture(const ScopedLogCapture&) = delete;
            ScopedLogCapture& operator=(const ScopedLogCapture&) = delete;

            /// Remove only this capture, including on early test exits.
            ~ScopedLogCapture() {
                std::erase(logger_->sinks(), sink_);
            }

            /// Return the most recent diagnostics with their severity.
            [[nodiscard]] std::vector<std::string> messages() const {
                return sink_->last_formatted();
            }

        private:
            const std::shared_ptr<spdlog::logger> logger_ = geolio::LOG::detail::LibraryDefaultLogger();
            const std::shared_ptr<spdlog::sinks::ringbuffer_sink_mt> sink_ =
                std::make_shared<spdlog::sinks::ringbuffer_sink_mt>(8);
        };
    }

    /// Supplies test constraints directly, independently of SCOF field generation.
    class PrescribedCubeCover final : public geolio::CubeCover {
    public:
        using geolio::CubeCover::CubeCover;
        GEO::Attribute<GEO::index_t> matching;
        GEO::Attribute<GEO::signed_index_t> axes;

    private:
        [[nodiscard]] FacetConstraints facet_constraints() const override {
            return {matching.is_bound() ? &matching : nullptr, axes.is_bound() ? &axes : nullptr};
        }
    };

    struct CubeCoverTest : testing::Test {
        GEO::Mesh mesh;
        GEO::Attribute<GEO::vec3> out;
        std::unique_ptr<geolio::CubeCover> solver;
        std::vector<double> frames;

        void setup() {
            out.bind(mesh.cell_corners.attributes(), "uvw");
            solver = std::make_unique<geolio::CubeCover>(mesh,out);
            for (GEO::index_t t=0; t<mesh.cells.nb(); ++t)
                frames.insert(frames.end(),{1,0,0,0,1,0,0,0,1});
        }
        void tet() {
            for (const GEO::vec3& v : {GEO::vec3(0,0,0),GEO::vec3(1,0,0),GEO::vec3(0,1,0),GEO::vec3(0,0,1)})
                mesh.vertices.create_vertex(v);
            mesh.cells.create_tet(0,1,2,3);
            setup();
        }
        void cube() {
            for (GEO::index_t i=0; i<8; ++i) mesh.vertices.create_vertex(GEO::vec3(i&1,(i>>1)&1,i>>2));
            constexpr GEO::index_t ring[] = {1,3,2,6,4,5,1};
            for (GEO::index_t i=0; i<6; ++i) mesh.cells.create_tet(0,ring[i],ring[i+1],7);
            setup();
        }
        /// Installs a solver whose facet attributes the test can bind explicitly.
        [[nodiscard]] PrescribedCubeCover& use_prescribed_constraints() {
            auto prescribed = std::make_unique<PrescribedCubeCover>(mesh,out);
            auto& instance = *prescribed;
            solver = std::move(prescribed);
            return instance;
        }

        [[nodiscard]] geolio::SCOFCubeCover& use_scof() {
            auto scof = std::make_unique<geolio::SCOFCubeCover>(mesh,out);
            auto& instance = *scof;
            solver = std::move(scof);
            return instance;
        }
        [[nodiscard]] std::set<std::string> facet_attributes() const {
            GEO::vector<std::string> names;
            mesh.cell_facets.attributes().list_attribute_names(names);
            return {names.begin(),names.end()};
        }
        void run() const { solver->solve(frames); }
        [[nodiscard]] double rms_error() const {
            return solver->parametrization_rms_error(frames);
        }
        // Recover rotations from output coordinates, independently of the input matchings.
        void check_edge_cycle(const std::initializer_list<GEO::index_t> ring, const bool singular) const {
            GEO::mat3 holonomy = geolio::OCTAHEDRAL_ROTATIONS_3D[0];
            GEO::index_t t = *(ring.end()-1);
            for (const GEO::index_t u : ring) {
                std::array<GEO::index_t,3> face{};
                GEO::index_t count = 0;
                for (GEO::index_t i=0; i<4; ++i) for (GEO::index_t j=0; j<4; ++j) {
                    if (mesh.cells.vertex(t,i)==mesh.cells.vertex(u,j)) {
                        ASSERT_LT(count,3u);
                        face[count++] = mesh.cells.vertex(t,i);
                    }
                }
                ASSERT_EQ(count,3u);
                GEO::index_t rotation = GEO::NO_INDEX;
                GEO::vec3 translation;
                geolio::compute_transition_function(
                    uv(t,face[0]),uv(t,face[1]),uv(t,face[2]),
                    uv(u,face[0]),uv(u,face[1]),uv(u,face[2]),rotation,translation);
                ASSERT_NE(rotation,GEO::NO_INDEX);
                holonomy = geolio::OCTAHEDRAL_ROTATIONS_3D[rotation]*holonomy;
                t = u;
            }
            const double trace = holonomy(0,0)+holonomy(1,1)+holonomy(2,2);
            EXPECT_EQ(trace,singular ? 1.0 : 3.0);
        }
        [[nodiscard]] GEO::vec3 uv(const GEO::index_t t, const GEO::index_t v) const {
            for (GEO::index_t j=0; j<4; ++j) if (mesh.cells.vertex(t,j)==v) {
                return out[mesh.cells.corner(t, j)];
            }
            throw std::logic_error("Missing vertex");
        }
    };

    TEST_F(CubeCoverTest, AlgoHexFrameFitThroughBase) {
        for (const GEO::vec3& p : {GEO::vec3(0,0,0),GEO::vec3(1,0,0),GEO::vec3(0,1,0),GEO::vec3(0,0,1),GEO::vec3(0,0,-3)})
            mesh.vertices.create_vertex(p);
        mesh.cells.create_tet(0,1,2,3);
        mesh.cells.create_tet(0,2,1,4);
        setup();
        solver = std::make_unique<geolio::AlgoHexCubeCover>(mesh,out);
        frames[9] = 3;
        run();
        // V1=1/6,V2=1/2. Minimize (s-1)^2/6+(s/3-1)^2/2, giving 3/2
        // instead of the original CubeCover slope 5/2. Remove chart origins.
        double sum_squared = 0, maximum = 0;
        for (const auto t : mesh.cells)
            for (GEO::index_t i=0; i<4; ++i) {
                const auto v = mesh.cells.vertex(t,i);
                GEO::vec3 expected = mesh.vertices.point(v);
                expected.x *= 1.5;
                const double error = GEO::length(uv(t,v)-uv(t,0)-expected);
                sum_squared += error*error;
                maximum = std::max(maximum,error);
            }
        // Small double-precision system with coordinates bounded by three.
        EXPECT_LT(maximum,1e-12);
        EXPECT_LT(std::sqrt(sum_squared/8),1e-12);
    }

    TEST_F(CubeCoverTest, AlgoHexSizingAndIntegerModes) {
        cube();
        geolio::AlgoHexCubeCover field(mesh,out);
        EXPECT_EQ(field.mode,geolio::CubeCover::Mode::Seamless);
        field.target_hex_cells = 8;
        field.edge_valences = {{0,7,4},{0,1,1}};
        for (auto mode : {geolio::CubeCover::Mode::Seamless,geolio::CubeCover::Mode::GridAutomorphism,
                          geolio::CubeCover::Mode::IntegerGridMap}) {
            field.mode = mode;
            field.solve(frames);
            EXPECT_NEAR(field.min_jacobian_determinant(),8,1e-10);
            EXPECT_EQ(field.count_flipped_tets(true),0u);
        }
        field.integer_solver = geolio::CubeCover::IntegerSolver::EigenDirectRounding;
        field.solve(frames);
        EXPECT_NEAR(field.min_jacobian_determinant(),8,1e-10);
    }

    TEST_F(CubeCoverTest, AlgoHexInversionRepair) {
        for (const GEO::vec3& p : {GEO::vec3(0,0,0),GEO::vec3(1,0,0),GEO::vec3(0,1,0),GEO::vec3(0,0,1),GEO::vec3(0,0,-1)})
            mesh.vertices.create_vertex(p);
        mesh.cells.create_tet(0,1,2,3);
        mesh.cells.create_tet(0,2,1,4);
        setup();
        frames = {1,0,-6, 0,1,0, 0,0,1, 1,0,1, 0,1,0, -6,0,-5};
        geolio::AlgoHexCubeCover field(mesh,out);
        field.repair_iterations = 0;
        field.solve(frames);
        EXPECT_LT(field.min_jacobian_determinant(),0);
        field.repair_iterations = 30;
        field.solve(frames);
        EXPECT_TRUE(field.is_locally_injective());
        field.max_stiffening_iters = 3;
        field.solve(frames);
        EXPECT_TRUE(field.is_locally_injective());
    }

    TEST_F(CubeCoverTest, AlgoHexRejectsInvalidInputsBeforePublishing) {
        tet();
        geolio::AlgoHexCubeCover field(mesh,out);
        out.fill(GEO::vec3(42, 42, 42));
        field.target_hex_cells = 0;
        EXPECT_THROW(field.solve(frames),std::invalid_argument);
        field.target_hex_cells.reset();
        field.edge_valences = {{0,1,1},{1,0,1}};
        EXPECT_THROW(field.solve(frames),std::invalid_argument);
        field.edge_valences = {{0,4,1}};
        EXPECT_THROW(field.solve(frames),std::invalid_argument);
        field.edge_valences.clear();
        field.quantization_paths.push_back({0,1,{},{1,0,0}});
        EXPECT_THROW(field.solve(frames),std::logic_error);
        field.quantization_paths.clear();
        field.stiffening_weight = std::numeric_limits<double>::quiet_NaN();
        EXPECT_THROW(field.solve(frames),std::invalid_argument);
        for (GEO::index_t i = 0; i < out.size(); ++i)
            for (GEO::index_t k = 0; k < 3; ++k)
                EXPECT_EQ(out[i][k], 42);
    }

    TEST_F(CubeCoverTest, AlgoHexChecksSuppliedBoundaryValence) {
        cube();
        geolio::AlgoHexCubeCover field(mesh,out);
        field.repair_iterations = 0;
        const ScopedLogCapture capture;
        field.edge_valences = {{0,1,1}};
        EXPECT_NO_THROW(field.solve(frames));
        field.edge_valences = {{0,1,2}};
        EXPECT_NO_THROW(field.solve(frames));
        const auto messages = capture.messages();
        ASSERT_EQ(messages.size(),1u);
        EXPECT_NE(messages.front().find("1 inconsistent edge"),std::string::npos);
    }

    TEST_F(CubeCoverTest, UnitCube) {
        cube();
        run();
        check_edge_cycle({0,1,2,3,4,5},false);
        EXPECT_EQ(solver->count_flipped_tets(true),0u);
        EXPECT_NEAR(solver->min_jacobian_determinant(),1,1e-10);
        EXPECT_LT(rms_error(),1e-10);
    }

    TEST_F(CubeCoverTest, AffineFrameOnSkewTet) {
        tet();
        mesh.vertices.point(1) = GEO::vec3(2,0.3,0.1);
        mesh.vertices.point(2) = GEO::vec3(0.4,1.5,0.2);
        solver->mode = geolio::CubeCover::Mode::Seamless;
        frames = {2,1,0, 0,3,1, 0,0,4};
        solver->scale = 0.5;
        run();
        EXPECT_NEAR(solver->min_jacobian_determinant(),3,1e-10);
        for (GEO::index_t i=1; i<4; ++i) {
            const auto p = mesh.vertices.point(i);
            const GEO::vec3 expected(2*p.x+p.y,3*p.y+p.z,4*p.z);
            EXPECT_LT(GEO::length(uv(0,i)-uv(0,0)-0.5*expected),1e-10);
        }
    }

    TEST_F(CubeCoverTest, IntegerSolverSelection) {
        cube();
        solver->scale = 1.7;
    #if defined(GEOLIO_ENABLE_COMISO) && GEOLIO_ENABLE_COMISO
        EXPECT_EQ(solver->integer_solver,geolio::CubeCover::IntegerSolver::CoMISo);
        run();
        EXPECT_LT(GEO::length(uv(0,7)-uv(0,0)-GEO::vec3(2,2,2)),1e-10);
    #else
        EXPECT_EQ(solver->integer_solver,geolio::CubeCover::IntegerSolver::EigenDirectRounding);
    #endif
        solver->integer_solver = geolio::CubeCover::IntegerSolver::EigenDirectRounding;
        run();
        EXPECT_LT(GEO::length(uv(0,7)-uv(0,0)-GEO::vec3(2,2,2)),1e-10);
        solver->integer_solver = static_cast<geolio::CubeCover::IntegerSolver>(99);
        out[0].x = 123;
        EXPECT_THROW(run(),std::invalid_argument);
        EXPECT_EQ(out[0].x,123);
    }

    #if defined(GEOLIO_ENABLE_COMISO) && GEOLIO_ENABLE_COMISO
    TEST_F(CubeCoverTest, CoMISoRangeCheckOnlyForIntegerVariables) {
        cube();
        solver->scale = 2.0*std::numeric_limits<int>::max();
        out[0].x = 123;
        EXPECT_THROW(run(),std::runtime_error);
        EXPECT_EQ(out[0].x,123);
        solver->mode = geolio::CubeCover::Mode::Seamless;
        EXPECT_NO_THROW(run());
        solver->mode = geolio::CubeCover::Mode::IntegerGridMap;
        solver->integer_solver = geolio::CubeCover::IntegerSolver::EigenDirectRounding;
        EXPECT_NO_THROW(run());
    }
    #endif

    TEST_F(CubeCoverTest, ContinuousThenSnap) {
        cube();
        solver->scale = 1.7;
        solver->mode = geolio::CubeCover::Mode::Seamless;
        run();
        EXPECT_LT(rms_error(),1e-10);
        EXPECT_NEAR(uv(0,7).x-uv(0,0).x,1.7,1e-10);
        solver->mode = geolio::CubeCover::Mode::GridAutomorphism;
        run();
        EXPECT_LT(rms_error(),1e-10);
        EXPECT_NEAR(uv(0,7).x-uv(0,0).x,1.7,1e-10);
        solver->mode = geolio::CubeCover::Mode::IntegerGridMap;
        run();
        EXPECT_NEAR(rms_error(),std::sqrt(3.)*0.3,1e-10);
        for (GEO::index_t t=0; t<6; ++t)
            EXPECT_LT(GEO::length(uv(t,7)-uv(t,0)-GEO::vec3(2,2,2)),1e-10);
    }

    TEST_F(CubeCoverTest, SCOFConstructionThrows) {
        tet();
        EXPECT_THROW(geolio::SCOFCubeCover(mesh,out),std::logic_error);
    }

    TEST_F(CubeCoverTest, ExplicitBoundaryWithFreeInteriorVariables) {
        tet();
        auto& axes = use_prescribed_constraints().axes;
        axes.bind(mesh.cell_facets.attributes(),"test_axes");
        axes.fill(-1);
        EXPECT_EQ(axes.size(),mesh.cell_facets.nb());
        EXPECT_EQ(axes[0],-1);
        EXPECT_THROW(run(),std::invalid_argument);
        solver->mode = geolio::CubeCover::Mode::GridAutomorphism;
        solver->align_boundary = true;
        for (GEO::index_t f=0; f<4; ++f) {
            bool on_plane = true;
            for (GEO::index_t i=0; i<3; ++i) on_plane &= mesh.cells.facet_vertex(0,f,i)!=3;
            if (on_plane) axes[mesh.cells.facet(0,f)] = 2;
        }
        solver->scale = 1.3;
        run();
        EXPECT_LT(rms_error(),1e-10);
        for (GEO::index_t i=0; i<3; ++i) EXPECT_NEAR(uv(0,i).z,0,1e-10);
        EXPECT_NEAR(uv(0,3).z,1.3,1e-10);
    }

    TEST_F(CubeCoverTest, TwentyFourLocalChartRotations) {
        cube();
        for (const auto& r : geolio::OCTAHEDRAL_ROTATIONS_3D) {
            for (GEO::index_t i=0; i<3; ++i)
                for (GEO::index_t j=0; j<3; ++j) frames[9+i*3+j] = r(i,j);
            run();
            EXPECT_LT(rms_error(),1e-9);
            check_edge_cycle({0,1,2,3,4,5},false);
            EXPECT_LT(GEO::length(uv(1,7)-uv(1,0)-r*GEO::vec3(1,1,1)),1e-9);
        }
    }

    TEST_F(CubeCoverTest, IndependentComponents) {
        for (const GEO::index_t i : {0,4}) {
            mesh.vertices.create_vertex(GEO::vec3(i,0,0));
            mesh.vertices.create_vertex(GEO::vec3(i+1,0,0));
            mesh.vertices.create_vertex(GEO::vec3(i,1,0));
            mesh.vertices.create_vertex(GEO::vec3(i,0,1));
            mesh.cells.create_tet(i,i+1,i+2,i+3);
        }
        setup();
        solver->mode = geolio::CubeCover::Mode::Seamless;
        run();
        EXPECT_LT(rms_error(),1e-10);
    }

    TEST_F(CubeCoverTest, SingularEdgeAndInverseMatching) {
        for (const GEO::vec3& p : {GEO::vec3(0,0,0),GEO::vec3(0,0,1),GEO::vec3(1,0,0),GEO::vec3(0,1,0),GEO::vec3(-1,0,0),GEO::vec3(0,-1,0)})
            mesh.vertices.create_vertex(p);
        for (GEO::index_t i=0; i<4; ++i) mesh.cells.create_tet(0,1,i+2,2+(i+1)%4);
        setup();
        auto& matching = use_prescribed_constraints().matching;
        matching.bind(mesh.cell_facets.attributes(),"test_matching");
        solver->mode = geolio::CubeCover::Mode::Seamless;
        matching.fill(0);
        const auto seam = [this](const GEO::index_t t) {
            for (GEO::index_t f=0; f<4; ++f) {
                bool found = true;
                for (GEO::index_t i=0; i<3; ++i) found &= mesh.cells.facet_vertex(t,f,i)<=2;
                if (found) return mesh.cells.facet(t,f);
            }
            throw std::logic_error("No seam");
        };
        GEO::index_t forward = GEO::NO_INDEX, backward = GEO::NO_INDEX;
        for (GEO::index_t i=0; i<24; ++i) {
            const auto& r = geolio::OCTAHEDRAL_ROTATIONS_3D[i];
            if (r(2,2)==1 && r(1,0)==1) forward = i;
            if (r(2,2)==1 && r(1,0)==-1) backward = i;
        }
        ASSERT_NE(forward, GEO::NO_INDEX);
        ASSERT_NE(backward, GEO::NO_INDEX);
        matching[seam(0)] = GEO::NO_INDEX;
        EXPECT_THROW(run(),std::invalid_argument);
        matching[seam(0)] = forward;
        EXPECT_THROW(run(),std::invalid_argument);
        matching[seam(3)] = backward;
        run();
        check_edge_cycle({0,1,2,3},true);
        for (GEO::index_t t=0; t<4; ++t) {
            EXPECT_LT(GEO::length(uv(t,1)-uv(t,0)-GEO::vec3(0,0,1)),1e-9);
            for (GEO::index_t k=0; k<2; ++k)
                EXPECT_NEAR(uv(t,0)[k],std::round(uv(t,0)[k]),1e-9);
        }
        const auto& r = geolio::OCTAHEDRAL_ROTATIONS_3D[forward];
        const GEO::vec3 gap = uv(3,0)-r*uv(0,0);
        for (const GEO::index_t v : {1,2}) EXPECT_LT(GEO::length(uv(3,v)-r*uv(0,v)-gap),1e-9);
    }

    // Three triangular prisms meet at the vertical edge (3,7). Their developed
    // cross section spans three quadrants with outer corners (+/-0.6,+/-0.6).
    // The last sector closes onto the first by a positive quarter turn.
    TEST_F(CubeCoverTest, FigureTwoTransitionAndSingularityConstraints) {
        for (const double z : {0.,1.}) {
            for (const GEO::vec3& p : {GEO::vec3(1,0,z),GEO::vec3(0,1,z),GEO::vec3(-1,-1,z),GEO::vec3(0,0,z)})
                mesh.vertices.create_vertex(p);
        }
        for (const auto& [a,b] : {std::pair{0,1},std::pair{1,2},std::pair{0,2}}) {
            // Keep the same diagonal on shared quads and opposite face windings.
            const auto add = [this,a,b](const GEO::index_t i, GEO::index_t j, GEO::index_t k) {
                if (a==0 && b==2) std::swap(j,k);
                mesh.cells.create_tet(i,j,k,7);
            };
            add(a,b,3);
            add(a,b+4,b);
            add(a,a+4,b+4);
        }
        setup();
        constexpr double sector[3][9] = {
            {0.6,-0.6,0, 0.6,0.6,0, 0,0,1},
            {1.2,-0.6,0, 0,0.6,0, 0,0,1},
            {0.6,0,0, -0.6,1.2,0, 0,0,1}
        };
        auto& matching = use_prescribed_constraints().matching;
        matching.bind(mesh.cell_facets.attributes(),"test_matching");
        matching.fill(0);
        GEO::index_t ccw = GEO::NO_INDEX, cw = GEO::NO_INDEX;
        for (GEO::index_t i=0; i<24; ++i) {
            const auto& r = geolio::OCTAHEDRAL_ROTATIONS_3D[i];
            if (r(2,2)==1 && r(1,0)==1) ccw = i;
            if (r(2,2)==1 && r(1,0)==-1) cw = i;
        }
        ASSERT_NE(ccw,GEO::NO_INDEX);
        ASSERT_NE(cw,GEO::NO_INDEX);
        for (GEO::index_t t=0; t<9; ++t) {
            std::copy_n(sector[t/3],9,frames.begin()+9*t);
            for (GEO::index_t f=0; f<4; ++f) {
                bool seam = true;
                for (GEO::index_t j=0; j<3; ++j) {
                    const auto v = mesh.cells.facet_vertex(t,f,j)%4;
                    seam &= (v==0 || v==3);
                }
                if (seam) matching[mesh.cells.facet(t,f)] = t<3 ? cw : ccw;
            }
        }
        mesh.cells.connect();
        for (const auto mode : {geolio::CubeCover::Mode::Seamless,geolio::CubeCover::Mode::GridAutomorphism,geolio::CubeCover::Mode::IntegerGridMap}) {
            SCOPED_TRACE(static_cast<int>(mode));
            solver->mode = mode;
            run();
            check_edge_cycle({0,3,6},true);
            EXPECT_EQ(solver->count_flipped_tets(true),0u);
            if (mode==geolio::CubeCover::Mode::Seamless) EXPECT_LT(rms_error(),1e-9);
            double gap_error = 0;
            GEO::index_t interior = 0, boundary = 0;
            for (GEO::index_t t=0; t<9; ++t) for (GEO::index_t f=0; f<4; ++f) {
                const auto u = mesh.cells.adjacent(t,f);
                if (u==GEO::NO_CELL) {
                    ++boundary;
                    if (mode==geolio::CubeCover::Mode::IntegerGridMap) {
                        bool aligned = false;
                        for (GEO::index_t k=0; k<3; ++k) {
                            const double plane = std::round(uv(t,mesh.cells.facet_vertex(t,f,0))[k]);
                            bool on_plane = true;
                            for (GEO::index_t j=0; j<3; ++j)
                                on_plane &= std::abs(uv(t,mesh.cells.facet_vertex(t,f,j))[k]-plane)<1e-9;
                            aligned |= on_plane;
                        }
                        EXPECT_TRUE(aligned);
                    }
                    continue;
                }
                if (u<t) continue;
                ++interior;
                const auto& r = geolio::OCTAHEDRAL_ROTATIONS_3D[matching[mesh.cells.facet(t,f)]];
                GEO::vec3 gap;
                for (GEO::index_t j=0; j<3; ++j) {
                    const auto v = mesh.cells.facet_vertex(t,f,j);
                    const auto d = uv(u,v)-r*uv(t,v);
                    if (j==0) gap = d;
                    EXPECT_LT(GEO::length(d-gap),1e-9);
                }
                for (GEO::index_t k=0; k<3; ++k)
                    gap_error = std::max(gap_error,std::abs(gap[k]-std::round(gap[k])));
            }
            EXPECT_EQ(interior,12u);
            EXPECT_EQ(boundary,12u);
            if (mode==geolio::CubeCover::Mode::Seamless) EXPECT_NEAR(gap_error,0.2,1e-9);
            else EXPECT_LT(gap_error,1e-9);

            for (const GEO::index_t t : {0u,3u,6u}) for (GEO::index_t k=0; k<2; ++k) {
                const double s = uv(t,3)[k];
                EXPECT_NEAR(uv(t,7)[k],s,1e-9);
                const double distance = std::abs(s-std::round(s));
                if (mode==geolio::CubeCover::Mode::GridAutomorphism) EXPECT_NEAR(distance,0.5,1e-9);
                if (mode==geolio::CubeCover::Mode::IntegerGridMap) EXPECT_LT(distance,1e-9);
            }

            // Moving the chart origin to the singular line leaves the exact
            // 0.6-wide sectors unchanged, including their fractional outer faces.
            EXPECT_FALSE(solver->align_singular_edges);
            if (mode == geolio::CubeCover::Mode::IntegerGridMap) continue;
            solver->align_singular_edges = true;
            run();
            solver->align_singular_edges = false;
            EXPECT_LT(rms_error(), 1e-9);
            for (const GEO::index_t t : {0u, 3u, 6u}) {
                for (GEO::index_t k = 0; k < 2; ++k) {
                    const double transverse = uv(t, 3)[k];
                    EXPECT_NEAR(transverse, std::round(transverse), 1e-9);
                    EXPECT_NEAR(uv(t, 7)[k], transverse, 1e-9);
                }
            }
        }
    }

    TEST_F(CubeCoverTest, CollapsedGridReported) {
        cube();
        solver->scale = 0.2;
        run();
        EXPECT_FALSE(solver->is_locally_injective());
        EXPECT_EQ(solver->count_flipped_tets(true),6u);
    }

    TEST_F(CubeCoverTest, WarnsOnceForRedundantGridAlignment) {
        cube();
        const ScopedLogCapture capture;
        EXPECT_NO_THROW(run());
        solver->align_boundary = true;
        EXPECT_NO_THROW(run());
        solver->align_boundary = false;
        solver->align_singular_edges = true;
        EXPECT_NO_THROW(run());
        solver->align_boundary = true;
        EXPECT_NO_THROW(run());
        solver->mode = geolio::CubeCover::Mode::Seamless;
        EXPECT_NO_THROW(run());
        solver->mode = geolio::CubeCover::Mode::GridAutomorphism;
        EXPECT_NO_THROW(run());

        const auto entries = capture.messages();
        ASSERT_EQ(entries.size(), 3u);
        for (const auto& entry : entries)
            EXPECT_TRUE(entry.starts_with("warning IntegerGridMap"));
        EXPECT_NE(entries[0].find("align_boundary."), std::string::npos);
        EXPECT_NE(entries[1].find("align_singular_edges."), std::string::npos);
        EXPECT_NE(entries[2].find("align_boundary, align_singular_edges."), std::string::npos);
    }

    TEST_F(CubeCoverTest, LogsEachFailureOnce) {
        tet();
        const ScopedLogCapture capture;
        EXPECT_NO_THROW(run());
        solver->scale = 0;
        EXPECT_THROW(run(),std::invalid_argument);
        solver->scale = std::numeric_limits<double>::max();
        frames[0] = 2;
        EXPECT_THROW(run(),std::runtime_error);
        EXPECT_THROW(geolio::SCOFCubeCover(mesh,out),std::logic_error);

        const auto entries = capture.messages();
        ASSERT_EQ(entries.size(),3u);
        EXPECT_TRUE(entries[0].starts_with("error Invalid frame count or scale"));
        EXPECT_TRUE(entries[1].starts_with("error Nonfinite CubeCover target"));
        EXPECT_TRUE(entries[2].starts_with("error SCOFCubeCover is not implemented yet"));
    }

    TEST_F(CubeCoverTest, RejectForeignAttributesWithIdenticalSizes) {
        tet();
        GEO::Mesh other;
        other.copy(mesh);
        GEO::Attribute<GEO::vec3> foreign_output;
        foreign_output.bind(other.cell_corners.attributes(), "foreign");
        foreign_output.fill(GEO::vec3(42, 42, 42));
        EXPECT_THROW(geolio::CubeCover(mesh,foreign_output),std::invalid_argument);

        GEO::Attribute<double> field;
        field.create_vector_attribute(other.cells.attributes(),"field",9);
        std::copy(frames.begin(),frames.end(),field.data());
        out.fill(GEO::vec3(17, 17, 17));
        EXPECT_THROW(solver->solve(field),std::invalid_argument);
        EXPECT_THROW((void)solver->parametrization_energy(field),std::invalid_argument);

        auto& axes = use_prescribed_constraints().axes;
        axes.bind(other.cell_facets.attributes(),"axes");
        axes.fill(0);
        EXPECT_THROW(run(),std::invalid_argument);
        for (GEO::index_t i = 0; i < out.size(); ++i)
            for (GEO::index_t k = 0; k < 3; ++k)
                EXPECT_EQ(out[i][k], 17);

        solver = std::make_unique<geolio::CubeCover>(mesh,out);
        out.unbind();
        out.bind(other.cell_corners.attributes(),"foreign");
        EXPECT_THROW(run(),std::invalid_argument);
        for (GEO::index_t i = 0; i < foreign_output.size(); ++i)
            for (GEO::index_t k = 0; k < 3; ++k)
                EXPECT_EQ(foreign_output[i][k], 42);
        out.unbind();
    }

    TEST_F(CubeCoverTest, RejectInvalidConstruction) {
        GEO::Attribute<GEO::vec3> unbound;
        EXPECT_THROW(geolio::CubeCover(mesh,unbound),std::invalid_argument);
        tet();
        EXPECT_THROW(geolio::CubeCover(mesh,unbound),std::invalid_argument);
        GEO::Attribute<double> scalar(mesh.cell_corners.attributes(),"scalar");
        EXPECT_FALSE(unbound.bind_if_is_defined(mesh.cell_corners.attributes(), "scalar"));
    }

    TEST_F(CubeCoverTest, RejectMalformedFieldWithoutWriting) {
        tet();
        out[0].x = 123;
        frames[0] = -1;
        EXPECT_THROW(run(),std::invalid_argument);
        frames[0] = std::numeric_limits<double>::quiet_NaN();
        EXPECT_THROW(run(),std::invalid_argument);
        frames.pop_back();
        EXPECT_THROW(run(),std::invalid_argument);
        EXPECT_EQ(out[0].x,123);
    }

    TEST_F(CubeCoverTest, RejectOverflowBeforeWriting) {
        tet();
        solver->scale = std::numeric_limits<double>::max();
        frames[0] = 2;
        out[0].x = 123;
        EXPECT_THROW(run(),std::runtime_error);
        EXPECT_EQ(out[0].x,123);
    }

    TEST_F(CubeCoverTest, RejectInvalidOptions) {
        tet();
        solver->mode = static_cast<geolio::CubeCover::Mode>(99);
        EXPECT_THROW(run(),std::invalid_argument);
        solver->mode = geolio::CubeCover::Mode::IntegerGridMap;
        solver->scale = 0;
        EXPECT_THROW(run(),std::invalid_argument);
    }

    TEST_F(CubeCoverTest, RejectInvalidBoundaryAxes) {
        tet();
        auto& axes = use_prescribed_constraints().axes;
        axes.bind(mesh.cell_facets.attributes(),"test_axes");
        axes.fill(-1);
        axes.fill(3);
        EXPECT_THROW(run(),std::invalid_argument);
        axes.fill(-2);
        EXPECT_THROW(run(),std::invalid_argument);
    }

    TEST_F(CubeCoverTest, RejectFlatTet) {
        tet();
        mesh.vertices.point(3) = GEO::vec3(1,1,0);
        EXPECT_THROW(run(),std::invalid_argument);
    }

    TEST_F(CubeCoverTest, RejectNonManifoldFace) {
        for (const GEO::vec3& p : {GEO::vec3(0,0,0),GEO::vec3(1,0,0),GEO::vec3(0,1,0),GEO::vec3(0,0,1),GEO::vec3(0,0,-1),GEO::vec3(0,0,2)})
            mesh.vertices.create_vertex(p);
        for (GEO::index_t i=3; i<6; ++i) mesh.cells.create_tet(0,1,2,i);
        setup();
        EXPECT_THROW(run(),std::invalid_argument);
    }

    TEST_F(CubeCoverTest, ResolveInteriorAfterRounding) {
        for (GEO::index_t i=0; i<8; ++i) mesh.vertices.create_vertex(GEO::vec3(i&1,(i>>1)&1,i>>2));
        mesh.vertices.create_vertex(GEO::vec3(0.4,0.55,0.6));
        for (const GEO::index_t k : {1,2,4}) for (const GEO::index_t side : {GEO::index_t(0),k}) {
            const GEO::index_t a = k==4 ? 1 : 2*k, b = 7-k-a;
            mesh.cells.create_tet(8,side,side+a,side+a+b);
            mesh.cells.create_tet(8,side,side+a+b,side+b);
        }
        setup();
        solver->scale = 1.8;
        run();
        EXPECT_NEAR(solver->min_jacobian_determinant(),8,1e-8);
        EXPECT_LT(GEO::length(uv(0,8)-uv(0,0)-GEO::vec3(0.8,1.1,1.2)),1e-9);
    }

    TEST_F(CubeCoverTest, MetaMeshScale) {
        cube();
        GEO::Mesh meta;
        for (GEO::index_t i=0; i<8; ++i) meta.vertices.create_vertex(GEO::vec3(2*(i&1),(i>>1)&1,(i>>2)&1));
        meta.cells.create_hex(0,1,2,3,4,5,6,7);
        solver->mode = geolio::CubeCover::Mode::Seamless;
        solver->solve(meta);
        for (const GEO::index_t t : mesh.cells) frames[9*t] = 0.5;
        EXPECT_LT(rms_error(),1e-10);
        EXPECT_NEAR(solver->min_jacobian_determinant(),0.5,1e-10);
        EXPECT_LT(GEO::length(uv(0,7)-uv(0,0)-GEO::vec3(0.5,1,1)),1e-10);
    }

    TEST_F(CubeCoverTest, RejectNonfiniteMetaHexBeforeWriting) {
        cube();
        GEO::Mesh meta;
        for (GEO::index_t i=0; i<8; ++i) meta.vertices.create_vertex(mesh.vertices.point(i));
        meta.cells.create_hex(0,1,2,3,4,5,6,7);
        meta.vertices.point(7).z = std::numeric_limits<double>::quiet_NaN();
        out.fill(GEO::vec3(17, 17, 17));
        EXPECT_THROW(solver->solve(meta),std::invalid_argument);
        for (GEO::index_t i = 0; i < out.size(); ++i)
            for (GEO::index_t k = 0; k < 3; ++k)
                EXPECT_EQ(out[i][k], 17);
    }

    TEST_F(CubeCoverTest, OutOfMetaMesh) {
        tet();
        GEO::Mesh meta;
        for (GEO::index_t i=0; i<8; ++i) meta.vertices.create_vertex(GEO::vec3(3+(i&1),(i>>1)&1,(i>>2)&1));
        meta.cells.create_hex(0,1,2,3,4,5,6,7);
        EXPECT_THROW(solver->solve(meta),std::invalid_argument);
    }

    TEST_F(CubeCoverTest, VolumeWeightedTangentialFit) {
        for (const GEO::vec3& p : {GEO::vec3(0,0,0),GEO::vec3(1,0,0),GEO::vec3(0,1,0),GEO::vec3(0,0,1),GEO::vec3(0,0,-3)})
            mesh.vertices.create_vertex(p);
        mesh.cells.create_tet(0,1,2,3);
        mesh.cells.create_tet(0,2,1,4);
        setup();
        solver->mode = geolio::CubeCover::Mode::Seamless;
        frames[9] = 3;
        run();
        // Eq. (8) on the common face gives (s-1)^2/6 + (s-3)^2/2.
        // Its minimizer s=5/2 gives E=1/2. Both normal gradients stay at 1.
        // Subtract each chart origin to remove its arbitrary translation.
        constexpr double tolerance = 1e-12; // Unit-scale coordinates and a small double LDLT solve.
        EXPECT_NEAR(solver->parametrization_energy(frames),0.5,tolerance);
        EXPECT_NEAR(rms_error(),std::sqrt(0.75),tolerance);
        std::ifstream reference(std::string(TEST_DATA_PATH)+"cubecover_reference/weighted.txt");
        ASSERT_TRUE(reference.is_open());
        double sum_squared = 0;
        double max_error = 0;
        for (const GEO::index_t t : mesh.cells) {
            for (GEO::index_t i=0; i<4; ++i) {
                const GEO::index_t v = mesh.cells.vertex(t,i);
                GEO::vec3 expected;
                ASSERT_TRUE(reference >> expected.x >> expected.y >> expected.z);
                const double error = GEO::length(uv(t,v)-uv(t,0)-expected);
                ASSERT_TRUE(std::isfinite(error));
                sum_squared += error*error;
                max_error = std::max(max_error,error);
            }
        }
        std::string extra;
        EXPECT_FALSE(reference >> extra);
        EXPECT_LT(std::sqrt(sum_squared/mesh.cell_corners.nb()),tolerance);
        EXPECT_LT(max_error,tolerance);
    }

    TEST_F(CubeCoverTest, RotatedMetaCharts) {
        for (const GEO::vec3& p : {GEO::vec3(1,0,0),GEO::vec3(1,1,0),GEO::vec3(1,0,1),GEO::vec3(0,0,0),GEO::vec3(2,0,0)})
            mesh.vertices.create_vertex(p);
        mesh.cells.create_tet(0,2,1,3);
        mesh.cells.create_tet(0,1,2,4);
        setup();
        GEO::Mesh meta;
        for (GEO::index_t x=0; x<3; ++x) for (GEO::index_t i=0; i<4; ++i)
            meta.vertices.create_vertex(GEO::vec3(x,i&1,i>>1));
        meta.cells.create_hex(0,4,1,5,2,6,3,7);
        meta.cells.create_hex(8,9,4,5,10,11,6,7);
        solver->mode = geolio::CubeCover::Mode::Seamless;
        solver->solve(meta);
        frames = {1,0,0, 0,1,0, 0,0,1, 0,1,0, -1,0,0, 0,0,1};
        EXPECT_LT(rms_error(),1e-10);
        EXPECT_LT(GEO::length(uv(1,4)-uv(1,0)-GEO::vec3(0,-1,0)),1e-10);
    }

    TEST_F(CubeCoverTest, GeogramCellFrameAttribute) {
        cube();
        GEO::Attribute<double> field;
        field.create_vector_attribute(mesh.cells.attributes(),"frames",9);
        std::copy(frames.begin(),frames.end(),field.data());
        solver->solve(field);
        EXPECT_LT(solver->parametrization_rms_error(field),1e-10);
        EXPECT_LT(solver->parametrization_energy(field),1e-20);
        GEO::Attribute<double> invalid(mesh.cells.attributes(), "scalar");
        EXPECT_THROW(solver->solve(invalid),std::invalid_argument);
        EXPECT_THROW((void)solver->parametrization_energy(invalid),std::invalid_argument);
        EXPECT_THROW((void)solver->parametrization_rms_error(invalid),std::invalid_argument);
    }

    TEST_F(CubeCoverTest, NonAffineTrilinearChart) {
        tet();
        GEO::Mesh meta;
        // (u,v,w) -> (u,v,w*(1+u*v)), evaluated at x=y=z=1/4.
        for (GEO::index_t i=0; i<8; ++i) meta.vertices.create_vertex(GEO::vec3(i&1,(i>>1)&1,i==7 ? 2 : i>>2));
        meta.cells.create_hex(0,1,2,3,4,5,6,7);
        solver->mode = geolio::CubeCover::Mode::Seamless;
        solver->solve(meta);
        EXPECT_NEAR(solver->min_jacobian_determinant(),16.0/17,1e-10);
        EXPECT_NEAR(uv(0,1).z-uv(0,0).z,-16.0/289,1e-10);
    }

    TEST_F(CubeCoverTest, InstanceSettingsAndTemporaryMatchings) {
        cube();
        GEO::Mesh meta;
        for (GEO::index_t i=0; i<8; ++i) meta.vertices.create_vertex(mesh.vertices.point(i));
        meta.cells.create_hex(0,1,2,3,4,5,6,7);
        solver->scale = 1.5;
        solver->mode = geolio::CubeCover::Mode::Seamless;
        solver->solve(meta);
        EXPECT_NEAR(solver->min_jacobian_determinant(),3.375,1e-10);
        EXPECT_TRUE(facet_attributes().empty());
        run();
        EXPECT_NEAR(solver->min_jacobian_determinant(),3.375,1e-10);

        const geolio::CubeCover other(mesh,out);
        other.solve(frames);
        EXPECT_NEAR(other.min_jacobian_determinant(),1,1e-10);
    }

    // TODO: Re-enable SCOF attribute lifecycle tests once construction is supported.
    TEST_F(CubeCoverTest, DISABLED_IndependentFacetAttributesAndVirtualDestruction) {
        cube();
        auto& manager = mesh.cell_facets.attributes();
        GEO::Attribute<GEO::index_t> existing(manager,"CubeCover:matching:user");
        existing.fill(21);
        const auto initial = facet_attributes();
        auto& first = use_scof();
        EXPECT_EQ(facet_attributes(),initial);
        auto& rotations = first.matchings();
        EXPECT_EQ(rotations.size(),mesh.cell_facets.nb());
        EXPECT_EQ(rotations[0],GEO::NO_INDEX);
        rotations.fill(0);
        first.boundary_axes().fill(2);
        const auto with_first = facet_attributes();
        EXPECT_EQ(with_first.size(),initial.size()+2);
        {
            geolio::SCOFCubeCover second(mesh,out);
            second.matchings().fill(1);
            second.boundary_axes().fill(0);
            EXPECT_EQ(facet_attributes().size(),initial.size()+4);
            EXPECT_EQ(first.matchings()[0],0u);
            EXPECT_EQ(first.boundary_axes()[0],2);
            solver.reset(); // Delete the first SCOF instance through CubeCover*.
            EXPECT_EQ(facet_attributes().size(),initial.size()+2);
            EXPECT_EQ(second.matchings()[0],1u);
            EXPECT_EQ(second.boundary_axes()[0],0);
        }
        EXPECT_EQ(facet_attributes(),initial);
        EXPECT_EQ(existing[0],21u);
        EXPECT_TRUE(out.is_bound());
        EXPECT_TRUE(mesh.cell_corners.attributes().is_defined("uvw"));
    }

    TEST_F(CubeCoverTest, DISABLED_RejectIncompleteSCOFAndRestoreInference) {
        cube();
        const auto initial = facet_attributes();
        auto& scof = use_scof();
        EXPECT_EQ(scof.matchings()[0],GEO::NO_INDEX);
        out[0].x = 123;
        EXPECT_THROW(run(),std::invalid_argument);
        EXPECT_EQ(out[0].x,123);
        scof.clear_constraints();
        EXPECT_EQ(facet_attributes(),initial);
        run();
        EXPECT_LT(rms_error(),1e-10);
        EXPECT_EQ(scof.matchings()[0],GEO::NO_INDEX);
        EXPECT_THROW(run(),std::invalid_argument);
        solver.reset();
        EXPECT_EQ(facet_attributes(),initial);
    }

    TEST_F(CubeCoverTest, PrescribedMatchingOverridesMetaMeshAndAttributeFrames) {
        cube();
        GEO::Mesh meta;
        for (GEO::index_t i=0; i<8; ++i) meta.vertices.create_vertex(mesh.vertices.point(i));
        meta.cells.create_hex(0,1,2,3,4,5,6,7);
        GEO::Attribute<double> field;
        field.create_vector_attribute(mesh.cells.attributes(),"frames",9);
        std::copy(frames.begin(),frames.end(),field.data());
        auto& matching = use_prescribed_constraints().matching;
        matching.bind(mesh.cell_facets.attributes(),"test_matching");
        matching.fill(GEO::NO_INDEX);
        EXPECT_THROW(solver->solve(meta),std::invalid_argument);
        EXPECT_THROW(solver->solve(field),std::invalid_argument);
        matching.fill(0);
        solver->solve(meta);
        EXPECT_LT(rms_error(),1e-10);
        solver->solve(field);
        EXPECT_LT(solver->parametrization_rms_error(field),1e-10);
        EXPECT_LT(solver->parametrization_energy(field),1e-20);
        EXPECT_EQ(facet_attributes().size(),1u);
    }

    TEST_F(CubeCoverTest, RegularLattice) {
        constexpr GEO::index_t side = 5;
        constexpr auto index = [](const GEO::index_t x, const GEO::index_t y, const GEO::index_t z) noexcept {
            return (z*side+y)*side+x;
        };
        for (GEO::index_t z=0; z<side; ++z) for (GEO::index_t y=0; y<side; ++y) for (GEO::index_t x=0; x<side; ++x)
            mesh.vertices.create_vertex(GEO::vec3(x,y,z));
        constexpr GEO::index_t ring[] = {1,3,2,6,4,5,1};
        for (GEO::index_t z=0; z<side-1; ++z) for (GEO::index_t y=0; y<side-1; ++y) for (GEO::index_t x=0; x<side-1; ++x) {
            const auto v = [=](const GEO::index_t i) {return index(x+(i&1),y+((i>>1)&1),z+(i>>2));};
            for (GEO::index_t i=0; i<6; ++i) mesh.cells.create_tet(v(0),v(ring[i]),v(ring[i+1]),v(7));
        }
        setup();
        run();
        EXPECT_EQ(solver->count_flipped_tets(true),0u);
        for (const GEO::index_t t : mesh.cells) for (GEO::index_t i=0; i<4; ++i) {
            const auto v = mesh.cells.vertex(t,i);
            EXPECT_LT(GEO::length(uv(t,v)-mesh.vertices.point(v)),1e-10);
        }
        EXPECT_LT(rms_error(),1e-9);
        for (GEO::index_t t=0; t<mesh.cells.nb(); ++t) for (GEO::index_t j=1; j<4; ++j) {
            const auto a = mesh.cells.vertex(t,0), b = mesh.cells.vertex(t,j);
            EXPECT_LT(GEO::length(uv(t,b)-uv(t,a)-(mesh.vertices.point(b)-mesh.vertices.point(a))),1e-9);
        }
    }

    // Two independent charts on the same tetrahedron with opposite vertex order.
    // The UVW origin differs between charts, which must not change the gradient.
    struct CubeCoverQualityTest : testing::Test {
        GEO::Mesh mesh;
        GEO::Attribute<GEO::vec3> uvw;
        static constexpr std::array<double,18> identity{
            1,0,0, 0,1,0, 0,0,1, 1,0,0, 0,1,0, 0,0,1
        };

        void SetUp() override {
            for (const GEO::vec3& p : {GEO::vec3(0,0,0),GEO::vec3(1,0,0),GEO::vec3(0,1,0),GEO::vec3(0,0,1)})
                mesh.vertices.create_vertex(p);
            mesh.cells.create_tet(0,1,2,3);
            mesh.cells.create_tet(0,2,1,3);
            uvw.bind(mesh.cell_corners.attributes(), "uvw");
            for (const GEO::index_t t : mesh.cells) {
                for (GEO::index_t i=0; i<4; ++i) {
                    const auto& p = mesh.vertices.point(mesh.cells.vertex(t,i));
                    for (GEO::index_t k=0; k<3; ++k)
                        uvw[mesh.cells.corner(t,i)][k] = p[k]+5*t;
                }
            }
        }
    };

    TEST_F(CubeCoverQualityTest, WindingAndTranslation) {
        geolio::CubeCover solver(mesh,uvw);
        EXPECT_TRUE(solver.is_locally_injective());
        EXPECT_EQ(solver.min_jacobian_determinant(),1);
        EXPECT_EQ(solver.count_flipped_tets(true),0u);
        EXPECT_DOUBLE_EQ(solver.parametrization_energy(identity),0);
        solver.scale = 2;
        EXPECT_DOUBLE_EQ(solver.parametrization_energy(identity),1);
        EXPECT_DOUBLE_EQ(solver.parametrization_rms_error(identity),std::sqrt(3.0));
    }

    TEST_F(CubeCoverQualityTest, DistinguishFlipsAndCollapse) {
        const geolio::CubeCover solver(mesh,uvw);
        uvw[mesh.cells.corner(0,1)][0] = -2;
        uvw[mesh.cells.corner(1,3)][2] = 5;
        EXPECT_FALSE(solver.is_locally_injective());
        EXPECT_EQ(solver.min_jacobian_determinant(),-2);
        EXPECT_EQ(solver.count_flipped_tets(),1u);
        EXPECT_EQ(solver.count_flipped_tets(true),2u);
        EXPECT_DOUBLE_EQ(solver.parametrization_energy(identity),10.0/6);
    }

    TEST_F(CubeCoverQualityTest, InvalidInputs) {
        geolio::CubeCover solver(mesh,uvw);
        EXPECT_THROW((void)solver.parametrization_energy(std::span<const double>{}),std::invalid_argument);
        solver.scale = 0;
        EXPECT_THROW((void)solver.parametrization_rms_error(identity),std::invalid_argument);
        uvw[0].x = std::numeric_limits<double>::quiet_NaN();
        EXPECT_THROW((void)solver.count_flipped_tets(),std::invalid_argument);
        uvw[0].x = 0;
        mesh.vertices.point(3) = GEO::vec3(1,1,0);
        EXPECT_THROW((void)solver.min_jacobian_determinant(),std::invalid_argument);
        mesh.vertices.point(3) = GEO::vec3(0,0,1);
        uvw.unbind();
        EXPECT_THROW((void)solver.is_locally_injective(),std::invalid_argument);
    }
} // namespace
