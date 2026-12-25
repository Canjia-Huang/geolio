#include <geolio/CubeCover/cubecover.h>
#include <geolio/common/octahedral_rotations.h>
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>

namespace {
using namespace GEO;
using geolio::CubeCover;
using Mode = CubeCover::Mode;
struct CubeCoverTest : testing::Test {
    Mesh mesh;
    Attribute<double> out;
    std::optional<CubeCover> solver;
    std::vector<double> frames;

    void setup() {
        out.create_vector_attribute(mesh.cell_corners.attributes(),"uvw",3);
        solver.emplace(mesh,out);
        for (index_t t=0; t<mesh.cells.nb(); ++t)
            frames.insert(frames.end(),{1,0,0,0,1,0,0,0,1});
    }
    void tet() {
        for (vec3 v : {vec3(0,0,0),vec3(1,0,0),vec3(0,1,0),vec3(0,0,1)})
            mesh.vertices.create_vertex(v);
        mesh.cells.create_tet(0,1,2,3);
        setup();
    }
    void cube() {
        for (int i=0; i<8; ++i) mesh.vertices.create_vertex(vec3(i&1,(i>>1)&1,i>>2));
        int ring[] = {1,3,2,6,4,5,1};
        for (int i=0; i<6; ++i) mesh.cells.create_tet(0,ring[i],ring[i+1],7);
        setup();
    }
    CubeCover::Result run() { return solver->solve(frames); }
    vec3 uv(int t,int v) {
        for (int j=0; j<4; ++j) if (int(mesh.cells.vertex(t,j))==v) {
            int i = 3*mesh.cells.corner(t,j);
            return vec3(out[i],out[i+1],out[i+2]);
        }
        throw std::logic_error("Missing vertex");
    }
};

TEST_F(CubeCoverTest, UnitCube) {
    cube();
    auto r = run();
    EXPECT_EQ(r.singular_edges,0u);
    EXPECT_EQ(r.flipped_or_flat,0u);
    EXPECT_NEAR(r.min_determinant,1,1e-10);
    EXPECT_LT(r.rms_error,1e-10);
}

TEST_F(CubeCoverTest, AffineFrameOnSkewTet) {
    tet();
    mesh.vertices.point(1) = vec3(2,0.3,0.1);
    mesh.vertices.point(2) = vec3(0.4,1.5,0.2);
    solver->mode = Mode::Seamless;
    frames = {2,1,0, 0,3,1, 0,0,4};
    solver->scale = 0.5;
    EXPECT_NEAR(run().min_determinant,3,1e-10);
    for (int i=1; i<4; ++i) {
        auto p = mesh.vertices.point(i);
        vec3 expected(2*p.x+p.y,3*p.y+p.z,4*p.z);
        EXPECT_LT(length(uv(0,i)-uv(0,0)-0.5*expected),1e-10);
    }
}

TEST_F(CubeCoverTest, ContinuousThenSnap) {
    cube();
    solver->scale = 1.7;
    solver->mode = Mode::Seamless;
    EXPECT_LT(run().rms_error,1e-10);
    EXPECT_NEAR(uv(0,7).x-uv(0,0).x,1.7,1e-10);
    solver->mode = Mode::GridAutomorphism;
    EXPECT_LT(run().rms_error,1e-10);
    EXPECT_NEAR(uv(0,7).x-uv(0,0).x,1.7,1e-10);
    solver->mode = Mode::IntegerGridMap;
    EXPECT_NEAR(run().rms_error,std::sqrt(3.)*0.3,1e-10);
    for (int t=0; t<6; ++t)
        EXPECT_LT(length(uv(t,7)-uv(t,0)-vec3(2,2,2)),1e-10);
}

TEST_F(CubeCoverTest, ExplicitBoundaryWithFreeInteriorVariables) {
    tet();
    solver->boundary_axes.assign(4,-1);
    EXPECT_THROW(run(),std::invalid_argument);
    solver->mode = Mode::GridAutomorphism;
    solver->align_boundary = true;
    for (int f=0; f<4; ++f) {
        bool on_plane = true;
        for (int i=0; i<3; ++i) on_plane &= mesh.cells.facet_vertex(0,f,i)!=3;
        if (on_plane) solver->boundary_axes[f] = 2;
    }
    solver->scale = 1.3;
    EXPECT_LT(run().rms_error,1e-10);
    for (int i=0; i<3; ++i) EXPECT_NEAR(uv(0,i).z,0,1e-10);
    EXPECT_NEAR(uv(0,3).z,1.3,1e-10);
}

TEST_F(CubeCoverTest, TwentyFourLocalChartRotations) {
    cube();
    for (const auto& r : geolio::OCTAHEDRAL_ROTATIONS_3D) {
        for (int i=0; i<3; ++i)
            for (int j=0; j<3; ++j) frames[9+i*3+j] = r(i,j);
        auto result = run();
        EXPECT_LT(result.rms_error,1e-9);
        EXPECT_EQ(result.singular_edges,0u);
        EXPECT_LT(length(uv(1,7)-uv(1,0)-r*vec3(1,1,1)),1e-9);
    }
}

TEST_F(CubeCoverTest, IndependentComponents) {
    for (int i : {0,4}) {
        mesh.vertices.create_vertex(vec3(i,0,0));
        mesh.vertices.create_vertex(vec3(i+1,0,0));
        mesh.vertices.create_vertex(vec3(i,1,0));
        mesh.vertices.create_vertex(vec3(i,0,1));
        mesh.cells.create_tet(i,i+1,i+2,i+3);
    }
    setup();
    solver->mode = Mode::Seamless;
    EXPECT_LT(run().rms_error,1e-10);
}

TEST_F(CubeCoverTest, SingularEdgeAndInverseMatching) {
    for (vec3 p : {vec3(0,0,0),vec3(0,0,1),vec3(1,0,0),vec3(0,1,0),vec3(-1,0,0),vec3(0,-1,0)})
        mesh.vertices.create_vertex(p);
    for (int i=0; i<4; ++i) mesh.cells.create_tet(0,1,i+2,2+(i+1)%4);
    setup();
    solver->mode = Mode::Seamless;
    solver->matchings.assign(16,0);
    auto seam = [&](int t) {
        for (int f=0; f<4; ++f) {
            bool found = true;
            for (int i=0; i<3; ++i) found &= mesh.cells.facet_vertex(t,f,i)<=2;
            if (found) return 4*t+f;
        }
        throw std::logic_error("No seam");
    };
    index_t forward = NO_INDEX, backward = NO_INDEX;
    for (index_t i=0; i<24; ++i) {
        auto r = geolio::OCTAHEDRAL_ROTATIONS_3D[i];
        if (r(2,2)==1 && r(1,0)==1) forward = i;
        if (r(2,2)==1 && r(1,0)==-1) backward = i;
    }
    ASSERT_NE(forward, NO_INDEX);
    ASSERT_NE(backward, NO_INDEX);
    solver->matchings[seam(0)] = NO_INDEX;
    EXPECT_THROW(run(),std::invalid_argument);
    solver->matchings[seam(0)] = forward;
    EXPECT_THROW(run(),std::invalid_argument);
    solver->matchings[seam(3)] = backward;
    auto result = run();
    EXPECT_EQ(result.singular_edges,1u);
    for (int t=0; t<4; ++t) {
        EXPECT_LT(length(uv(t,1)-uv(t,0)-vec3(0,0,1)),1e-9);
        for (int k=0; k<2; ++k)
            EXPECT_NEAR(uv(t,0)[k],std::round(uv(t,0)[k]),1e-9);
    }
    auto r = geolio::OCTAHEDRAL_ROTATIONS_3D[forward];
    vec3 gap = uv(3,0)-r*uv(0,0);
    for (int v : {1,2}) EXPECT_LT(length(uv(3,v)-r*uv(0,v)-gap),1e-9);
}

// Three triangular prisms meet at the vertical edge (3,7). Their developed
// cross section spans three quadrants with outer corners (+/-0.6,+/-0.6).
// The last sector closes onto the first by a positive quarter turn.
TEST_F(CubeCoverTest, FigureTwoTransitionAndSingularityConstraints) {
    for (double z : {0.,1.}) {
        for (vec3 p : {vec3(1,0,z),vec3(0,1,z),vec3(-1,-1,z),vec3(0,0,z)})
            mesh.vertices.create_vertex(p);
    }
    for (auto [a,b] : {std::pair{0,1},std::pair{1,2},std::pair{0,2}}) {
        // Keep the same diagonal on shared quads and opposite face windings.
        auto add = [&](index_t i, index_t j, index_t k) {
            if (a==0 && b==2) std::swap(j,k);
            mesh.cells.create_tet(i,j,k,7);
        };
        add(a,b,3);
        add(a,b+4,b);
        add(a,a+4,b+4);
    }
    setup();
    const double sector[3][9] = {
        {0.6,-0.6,0, 0.6,0.6,0, 0,0,1},
        {1.2,-0.6,0, 0,0.6,0, 0,0,1},
        {0.6,0,0, -0.6,1.2,0, 0,0,1}
    };
    solver->matchings.assign(36,0);
    index_t ccw = NO_INDEX, cw = NO_INDEX;
    for (index_t i=0; i<24; ++i) {
        const auto& r = geolio::OCTAHEDRAL_ROTATIONS_3D[i];
        if (r(2,2)==1 && r(1,0)==1) ccw = i;
        if (r(2,2)==1 && r(1,0)==-1) cw = i;
    }
    ASSERT_NE(ccw,NO_INDEX);
    ASSERT_NE(cw,NO_INDEX);
    for (index_t t=0; t<9; ++t) {
        std::copy_n(sector[t/3],9,frames.begin()+9*t);
        for (index_t f=0; f<4; ++f) {
            bool seam = true;
            for (index_t j=0; j<3; ++j) {
                auto v = mesh.cells.facet_vertex(t,f,j)%4;
                seam &= (v==0 || v==3);
            }
            if (seam) solver->matchings[4*t+f] = t<3 ? cw : ccw;
        }
    }
    mesh.cells.connect();
    for (auto mode : {Mode::Seamless,Mode::GridAutomorphism,Mode::IntegerGridMap}) {
        SCOPED_TRACE(static_cast<int>(mode));
        solver->mode = mode;
        const auto result = run();
        EXPECT_EQ(result.singular_edges,1u);
        EXPECT_EQ(result.flipped_or_flat,0u);
        if (mode==Mode::Seamless) EXPECT_LT(result.rms_error,1e-9);
        double gap_error = 0;
        index_t interior = 0, boundary = 0;
        for (index_t t=0; t<9; ++t) for (index_t f=0; f<4; ++f) {
            auto u = mesh.cells.adjacent(t,f);
            if (u==NO_CELL) {
                ++boundary;
                if (mode==Mode::IntegerGridMap) {
                    bool aligned = false;
                    for (index_t k=0; k<3; ++k) {
                        const double plane = std::round(uv(t,mesh.cells.facet_vertex(t,f,0))[k]);
                        bool on_plane = true;
                        for (index_t j=0; j<3; ++j)
                            on_plane &= std::abs(uv(t,mesh.cells.facet_vertex(t,f,j))[k]-plane)<1e-9;
                        aligned |= on_plane;
                    }
                    EXPECT_TRUE(aligned);
                }
                continue;
            }
            if (u<t) continue;
            ++interior;
            const auto& r = geolio::OCTAHEDRAL_ROTATIONS_3D[solver->matchings[4*t+f]];
            vec3 gap;
            for (index_t j=0; j<3; ++j) {
                auto v = mesh.cells.facet_vertex(t,f,j);
                auto d = uv(u,v)-r*uv(t,v);
                if (j==0) gap = d;
                EXPECT_LT(length(d-gap),1e-9);
            }
            for (index_t k=0; k<3; ++k)
                gap_error = std::max(gap_error,std::abs(gap[k]-std::round(gap[k])));
        }
        EXPECT_EQ(interior,12u);
        EXPECT_EQ(boundary,12u);
        if (mode==Mode::Seamless) EXPECT_NEAR(gap_error,0.2,1e-9);
        else EXPECT_LT(gap_error,1e-9);

        for (index_t t : {0u,3u,6u}) for (index_t k=0; k<2; ++k) {
            double s = uv(t,3)[k];
            EXPECT_NEAR(uv(t,7)[k],s,1e-9);
            double distance = std::abs(s-std::round(s));
            if (mode==Mode::GridAutomorphism) EXPECT_NEAR(distance,0.5,1e-9);
            if (mode==Mode::IntegerGridMap) EXPECT_LT(distance,1e-9);
        }
    }
}

TEST_F(CubeCoverTest, CollapsedGridReported) {
    cube();
    solver->scale = 0.2;
    EXPECT_EQ(run().flipped_or_flat,6u);
}

TEST_F(CubeCoverTest, RejectMalformedFieldWithoutWriting) {
    tet();
    out[0] = 123;
    frames[0] = -1;
    EXPECT_THROW(run(),std::invalid_argument);
    frames[0] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(run(),std::invalid_argument);
    frames.pop_back();
    EXPECT_THROW(run(),std::invalid_argument);
    EXPECT_EQ(out[0],123);
}

TEST_F(CubeCoverTest, RejectInvalidOptions) {
    tet();
    solver->mode = static_cast<Mode>(99);
    EXPECT_THROW(run(),std::invalid_argument);
    solver->mode = Mode::IntegerGridMap;
    solver->scale = 0;
    EXPECT_THROW(run(),std::invalid_argument);
    solver->scale = 1;
    solver->boundary_axes = {3,3,3,3};
    EXPECT_THROW(run(),std::invalid_argument);
    solver->boundary_axes.assign(4,-2);
    EXPECT_THROW(run(),std::invalid_argument);
    solver->boundary_axes.clear();
    solver->matchings = {0};
    EXPECT_THROW(run(),std::invalid_argument);
}

TEST_F(CubeCoverTest, RejectFlatTet) {
    tet();
    mesh.vertices.point(3) = vec3(1,1,0);
    EXPECT_THROW(run(),std::invalid_argument);
}

TEST_F(CubeCoverTest, RejectNonManifoldFace) {
    for (vec3 p : {vec3(0,0,0),vec3(1,0,0),vec3(0,1,0),vec3(0,0,1),vec3(0,0,-1),vec3(0,0,2)})
        mesh.vertices.create_vertex(p);
    for (int i=3; i<6; ++i) mesh.cells.create_tet(0,1,2,i);
    setup();
    EXPECT_THROW(run(),std::invalid_argument);
}

TEST_F(CubeCoverTest, ResolveInteriorAfterRounding) {
    for (int i=0; i<8; ++i) mesh.vertices.create_vertex(vec3(i&1,(i>>1)&1,i>>2));
    mesh.vertices.create_vertex(vec3(0.4,0.55,0.6));
    for (int k : {1,2,4}) for (int side : {0,k}) {
        int a = k==4 ? 1 : 2*k, b = 7-k-a;
        mesh.cells.create_tet(8,side,side+a,side+a+b);
        mesh.cells.create_tet(8,side,side+a+b,side+b);
    }
    setup();
    solver->scale = 1.8;
    auto r = run();
    EXPECT_NEAR(r.min_determinant,8,1e-8);
    EXPECT_LT(length(uv(0,8)-uv(0,0)-vec3(0.8,1.1,1.2)),1e-9);
}

TEST_F(CubeCoverTest, MetaMeshScale) {
    cube();
    Mesh meta;
    for (int i=0; i<8; ++i) meta.vertices.create_vertex(vec3(2*(i&1),(i>>1)&1,(i>>2)&1));
    meta.cells.create_hex(0,1,2,3,4,5,6,7);
    solver->mode = Mode::Seamless;
    auto r = solver->solve_meta_mesh(meta);
    EXPECT_LT(r.rms_error,1e-10);
    EXPECT_NEAR(r.min_determinant,0.5,1e-10);
    EXPECT_LT(length(uv(0,7)-uv(0,0)-vec3(0.5,1,1)),1e-10);
}

TEST_F(CubeCoverTest, OutOfMetaMesh) {
    tet();
    Mesh meta;
    for (int i=0; i<8; ++i) meta.vertices.create_vertex(vec3(3+(i&1),(i>>1)&1,(i>>2)&1));
    meta.cells.create_hex(0,1,2,3,4,5,6,7);
    EXPECT_THROW(solver->solve_meta_mesh(meta),std::invalid_argument);
}

TEST_F(CubeCoverTest, VolumeWeightedTangentialFit) {
    for (vec3 p : {vec3(0,0,0),vec3(1,0,0),vec3(0,1,0),vec3(0,0,1),vec3(0,0,-3)})
        mesh.vertices.create_vertex(p);
    mesh.cells.create_tet(0,1,2,3);
    mesh.cells.create_tet(0,2,1,4);
    setup();
    solver->mode = Mode::Seamless;
    frames[9] = 3;
    auto r = run();
    EXPECT_NEAR(r.rms_error,std::sqrt(0.75),1e-10);
    for (int t : {0,1}) EXPECT_NEAR(uv(t,1).x-uv(t,0).x,2.5,1e-10);
}

TEST_F(CubeCoverTest, RotatedMetaCharts) {
    for (vec3 p : {vec3(1,0,0),vec3(1,1,0),vec3(1,0,1),vec3(0,0,0),vec3(2,0,0)})
        mesh.vertices.create_vertex(p);
    mesh.cells.create_tet(0,2,1,3);
    mesh.cells.create_tet(0,1,2,4);
    setup();
    Mesh meta;
    for (int x=0; x<3; ++x) for (int i=0; i<4; ++i)
        meta.vertices.create_vertex(vec3(x,i&1,i>>1));
    meta.cells.create_hex(0,4,1,5,2,6,3,7);
    meta.cells.create_hex(8,9,4,5,10,11,6,7);
    solver->mode = Mode::Seamless;
    auto r = solver->solve_meta_mesh(meta);
    EXPECT_LT(r.rms_error,1e-10);
    EXPECT_LT(length(uv(1,4)-uv(1,0)-vec3(0,-1,0)),1e-10);
}

TEST_F(CubeCoverTest, GeogramCellFrameAttribute) {
    cube();
    Attribute<double> field;
    field.create_vector_attribute(mesh.cells.attributes(),"frames",9);
    std::copy(frames.begin(),frames.end(),field.data());
    EXPECT_LT(solver->solve(field).rms_error,1e-10);
    EXPECT_THROW(solver->solve(out),std::invalid_argument);
}

TEST_F(CubeCoverTest, NonAffineTrilinearChart) {
    tet();
    Mesh meta;
    // (u,v,w) -> (u,v,w*(1+u*v)), evaluated at x=y=z=1/4.
    for (int i=0; i<8; ++i) meta.vertices.create_vertex(vec3(i&1,(i>>1)&1,i==7 ? 2 : i>>2));
    meta.cells.create_hex(0,1,2,3,4,5,6,7);
    solver->mode = Mode::Seamless;
    auto r = solver->solve_meta_mesh(meta);
    EXPECT_NEAR(r.min_determinant,16.0/17,1e-10);
    EXPECT_NEAR(uv(0,1).z-uv(0,0).z,-16.0/289,1e-10);
}

TEST_F(CubeCoverTest, InstanceSettingsAndTemporaryMatchings) {
    cube();
    Mesh meta;
    for (int i=0; i<8; ++i) meta.vertices.create_vertex(mesh.vertices.point(i));
    meta.cells.create_hex(0,1,2,3,4,5,6,7);
    solver->scale = 1.5;
    solver->mode = Mode::Seamless;
    EXPECT_NEAR(solver->solve_meta_mesh(meta).min_determinant,3.375,1e-10);
    EXPECT_TRUE(solver->matchings.empty());
    EXPECT_NEAR(run().min_determinant,3.375,1e-10);

    CubeCover other(mesh,out);
    EXPECT_NEAR(other.solve(frames).min_determinant,1,1e-10);
    solver->matchings.assign(4*mesh.cells.nb(),0);
    EXPECT_NEAR(solver->solve_meta_mesh(meta).min_determinant,3.375,1e-10);
    EXPECT_EQ(solver->matchings,std::vector<index_t>(4*mesh.cells.nb(),0));
}

TEST_F(CubeCoverTest, RegularLattice) {
    constexpr int side = 5;
    auto index = [](int x,int y,int z) {return (z*side+y)*side+x;};
    for (int z=0; z<side; ++z) for (int y=0; y<side; ++y) for (int x=0; x<side; ++x)
        mesh.vertices.create_vertex(vec3(x,y,z));
    const int ring[] = {1,3,2,6,4,5,1};
    for (int z=0; z<side-1; ++z) for (int y=0; y<side-1; ++y) for (int x=0; x<side-1; ++x) {
        auto v = [&](int i) {return index(x+(i&1),y+((i>>1)&1),z+(i>>2));};
        for (int i=0; i<6; ++i) mesh.cells.create_tet(v(0),v(ring[i]),v(ring[i+1]),v(7));
    }
    setup();
    auto r = run();
    EXPECT_EQ(r.flipped_or_flat,0u);
    EXPECT_LT(r.max_constraint_error,1e-10);
    EXPECT_LT(r.rms_error,1e-9);
    for (index_t t=0; t<mesh.cells.nb(); ++t) for (int j=1; j<4; ++j) {
        auto a = mesh.cells.vertex(t,0), b = mesh.cells.vertex(t,j);
        EXPECT_LT(length(uv(t,b)-uv(t,a)-(mesh.vertices.point(b)-mesh.vertices.point(a))),1e-9);
    }
}
} // namespace
