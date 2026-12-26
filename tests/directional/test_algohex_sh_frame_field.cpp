#include <geolio/common/log.h>
#include <geolio/directional/algohex_sh_frame_field.h>
#include <geolio/directional/spherical_harmonics.h>
#include "sh_frame_field_visualization.h"
#include "sh_reference.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <set>
#include <spdlog/sinks/ostream_sink.h>
#include <sstream>
#include <vector>

namespace geolio::test
{
    /**
     * @brief Subdivide eight cubes along matching diagonals, optionally rounding their exterior.
     */
    static void make_grid(GEO::Mesh& mesh, const Eigen::Matrix3d& rotation, const bool round) {
        for (int i = 0; i < 27; ++i) {
            Eigen::Vector3d point(i % 3 - 1, i / 3 % 3 - 1, i / 9 - 1);
            if (round && i != 13)
                point.normalize();
            point = rotation * point;
            mesh.vertices.create_vertex(point.data());
        }
        for (GEO::index_t origin : {0, 1, 3, 4, 9, 10, 12, 13}) {
            std::array<GEO::index_t, 3> steps{1, 3, 9};
            do {
                auto a = origin + steps[0], b = a + steps[1];
                if (steps[1] != (steps[0] == 9 ? 1 : 3 * steps[0]))
                    std::swap(a, b);
                mesh.cells.create_tet(origin, a, b, origin + 13);
            } while (std::next_permutation(steps.begin(), steps.end()));
        }
        mesh.cells.connect();
    }

    /// The reduced normal equations eliminate three angle variables using (J^T J)^-1.
    TEST(AlgoHexSH, UnitFrameTangentProjector) {
        for (const double angle : {0., .48, 1.7}) {
            const Eigen::Matrix3d rotation =
                Eigen::AngleAxisd(angle, Eigen::Vector3d(1., 3., 2.).normalized()).toRotationMatrix();
            const sh4::Coefficients q = sh4::frame(rotation) / std::sqrt(12.);
            const auto jacobian = sh4::rotation_jacobian(q);
            EXPECT_LT((jacobian.transpose() * jacobian - (20. / 3.) * Eigen::Matrix3d::Identity()).norm(),
                      1e-12);
            const Eigen::Matrix<double, 9, 9> projector = .15 * jacobian * jacobian.transpose();
            EXPECT_LT((projector * projector - projector).norm(), 1e-12);
            EXPECT_LT((projector * q).norm(), 1e-12);
        }
    }

    TEST(AlgoHexSH, RotatedFeaturesAndOutputScale) {
        GEO::Mesh mesh;
        const Eigen::Matrix3d rotation =
            Eigen::AngleAxisd(.48, Eigen::Vector3d(1., 3., 2.).normalized()).toRotationMatrix();
        make_grid(mesh, rotation, false);
        AlgoHexSHFrameField field(mesh);
        std::vector<double> cells(field.value_count() + 1, -17.);
        field.compute(cells.data());
        EXPECT_EQ(cells.back(), -17.);
        for (const auto c : mesh.cells) {
            const Eigen::Map<const sh4::Coefficients> q(cells.data() + 9 * c);
            EXPECT_LT((q - sh4::frame(rotation)).norm(), 1e-6);
        }
        std::vector<double> vertices(9 * mesh.vertices.nb());
        field.compute_vertices(vertices.data());
        for (const auto v : mesh.vertices) {
            const Eigen::Map<const sh4::Coefficients> q(vertices.data() + 9 * v);
            EXPECT_LT((q * std::sqrt(12.) - sh4::frame(rotation)).norm(), 1e-6);
        }
    }

    /// Compare native unit SH blocks before and after AlgoHex's local refinement.
    TEST(AlgoHexSH, UpstreamRoundedGridReference) {
        GEO::Mesh mesh;
        make_grid(mesh, Eigen::Matrix3d::Identity(), true);
        AlgoHexSHFrameField field(mesh);
        std::vector<double> vertices(9 * mesh.vertices.nb());
        field.max_iterations = 0;
        field.compute_vertices(vertices.data());
        check_sh_reference("algohex_0.txt", vertices, .04, .015);

        field.max_iterations = 8;
        field.compute_vertices(vertices.data());
        check_sh_reference("algohex_8.txt", vertices, .08, .03);
    }

    /// The 2016 example emits three axes per vertex. Compare unoriented axis sets
    /// directly to allow equivalent signed permutations of the three columns.
    TEST(AlgoHexSH, RayRotatedGridReference) {
        GEO::Mesh mesh;
        const Eigen::Matrix3d rotation =
            Eigen::AngleAxisd(.48, Eigen::Vector3d(1., 3., 2.).normalized()).toRotationMatrix();
        make_grid(mesh, rotation, false);
        AlgoHexSHFrameField field(mesh);
        field.max_iterations = 0;
        std::vector<double> vertices(9 * mesh.vertices.nb());
        field.compute_vertices(vertices.data());

        std::ifstream input(std::string(TEST_DATA_PATH) + "sh_reference/ray_axes.txt");
        ASSERT_TRUE(input);
        for (const GEO::index_t v : mesh.vertices) {
            const Eigen::Map<const sh4::Coefficients> q(vertices.data() + 9 * v);
            const Eigen::Matrix3d axes = sh4::project(q);
            Eigen::Matrix3d reference;
            for (int j = 0; j < 9; ++j)
                ASSERT_TRUE(input >> reference.data()[j]) << "Vertex " << v;
            const Eigen::Matrix3d dots = (axes.transpose() * reference).cwiseAbs();
            for (int i = 0; i < 3; ++i) {
                EXPECT_NEAR(dots.row(i).maxCoeff(), 1., 2e-6) << "Vertex " << v;
                EXPECT_NEAR(dots.col(i).maxCoeff(), 1., 2e-6) << "Vertex " << v;
            }
        }
        EXPECT_TRUE((input >> std::ws).eof());
    }

    TEST(AlgoHexSH, RoundedGridIteration) {
        GEO::Mesh mesh;
        make_grid(mesh, Eigen::Matrix3d::Identity(), true);
        AlgoHexSHFrameField field(mesh);
        std::set<std::pair<GEO::index_t, GEO::index_t>> edges;
        for (const auto c : mesh.cells)
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < i; ++j)
                    edges.insert(std::minmax(mesh.cells.vertex(c, i), mesh.cells.vertex(c, j)));
        const auto energy = [&](GEO::index_t iterations) {
            field.max_iterations = iterations;
            Eigen::Matrix<double, 9, Eigen::Dynamic> result(9, mesh.vertices.nb());
            field.compute_vertices(result.data());
            for (const auto v : mesh.vertices) {
                EXPECT_NEAR(result.col(v).norm(), 1., 1e-11);
                EXPECT_LT((sh4::frame(sh4::project(result.col(v))) / std::sqrt(12.) - result.col(v)).norm(), 1e-7);
            }
            double value = 0;
            for (const auto& [a, b] : edges)
                value += (result.col(a) - result.col(b)).squaredNorm();
            return value;
        };
        const double initial = energy(0);
        EXPECT_GT(initial, 1.);
        EXPECT_LT(energy(8), initial);
    }

    TEST(AlgoHexSH, TetWildCellProjection) {
        GEO::Mesh mesh;
        ASSERT_NO_FATAL_FAILURE(load_tetwild_mesh(mesh));
        AlgoHexSHFrameField field(mesh);
        Eigen::Matrix<double, 9, Eigen::Dynamic> vertices(9, mesh.vertices.nb()), cells(9, mesh.cells.nb());
        field.compute_vertices(vertices.data());
        field.compute(cells.data());
        EXPECT_GT((vertices.colwise() - vertices.col(0)).norm(), 1e-3);
        for (const auto c : mesh.cells) {
            sh4::Coefficients target = sh4::Coefficients::Zero();
            for (GEO::index_t i = 0; i < 4; ++i)
                target += vertices.col(mesh.cells.vertex(c, i));
            EXPECT_LT((cells.col(c) - sh4::frame(sh4::project(target))).norm(), 1e-10);
        }
        export_sh_frames(mesh, cells);
    }

    TEST(AlgoHexSH, WarnsOncePerSolveOnlyForSplitCandidates) {
        GEO::Mesh mesh;
        for (const Eigen::Vector3d& point : std::array<Eigen::Vector3d, 4>{
                 Eigen::Vector3d::Zero(), Eigen::Vector3d::UnitX(),
                 Eigen::Vector3d::UnitY(), Eigen::Vector3d::UnitZ()})
            mesh.vertices.create_vertex(point.data());
        mesh.cells.create_tet(0, 1, 2, 3);
        mesh.cells.connect();
        AlgoHexSHFrameField field(mesh);
        std::vector<double> cells(field.value_count()), vertices(9 * mesh.vertices.nb());

        std::ostringstream log;
        const auto sink = std::make_shared<spdlog::sinks::ostream_sink_mt>(log);
        sink->set_pattern("%l %v");
        // A Windows DLL and its test executable can have separate spdlog registries.
        const LOG::Category category{"algohex_sh_frame_field"};
        const auto logger = category.Logger();
        logger->sinks().push_back(sink);
        struct RestoreSinks {
            std::shared_ptr<spdlog::logger> logger;
            ~RestoreSinks() { logger->sinks().pop_back(); }
        } restore{logger};

        // No interior chords or faces, and all boundary edges are smooth.
        field.dihedral_angle = 180.;
        field.compute(cells.data());
        EXPECT_EQ(log.str().find("split_for_dof"), std::string::npos);

        // All four faces qualify. Each solve should issue just one warning.
        field.dihedral_angle = 70.;
        for (const bool vertex_output : {false, true}) {
            log.str({});
            if (vertex_output)
                field.compute_vertices(vertices.data());
            else
                field.compute(cells.data());
            const auto message = log.str();
            EXPECT_NE(message.find("warning"), std::string::npos);
            const auto first = message.find("split_for_dof");
            ASSERT_NE(first, std::string::npos);
            EXPECT_EQ(message.find("split_for_dof", first + 1), std::string::npos);
        }
        EXPECT_EQ(mesh.vertices.nb(), 4);
        EXPECT_EQ(mesh.cells.nb(), 1);
    }

    TEST(AlgoHexSH, InvalidInputs) {
        GEO::Mesh mesh;
        AlgoHexSHFrameField field(mesh);
        field.compute(nullptr);
        field.compute_vertices(nullptr);
        make_grid(mesh, Eigen::Matrix3d::Identity(), false);
        EXPECT_THROW(field.compute(nullptr), std::invalid_argument);
        EXPECT_THROW(field.compute_vertices(nullptr), std::invalid_argument);
        std::vector<double> result(field.value_count());
        field.penalty = 0.;
        EXPECT_THROW(field.compute(result.data()), std::invalid_argument);
        field.penalty = 100.;
        field.dihedral_angle = 181.;
        EXPECT_THROW(field.compute(result.data()), std::invalid_argument);
        field.dihedral_angle = 70.;
        mesh.cells.create_tet(0, 0, 1, 2);
        EXPECT_THROW(field.compute(result.data()), std::invalid_argument);
    }
}
