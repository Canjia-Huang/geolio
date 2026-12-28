#include <geolio/MIQ/cross_field_matching.h>
#include <geolio/MIQ/optimized_miq.h>
#include <algorithm>
#include <cmath>
#include <span>
#include <type_traits>
#include <limits>
#include <gtest/gtest.h>
#include <fstream>
#include <stdexcept>
#include <string>

namespace geolio::test
{
    namespace
    {
        /// Construct the original mesh with facet adjacency.
        void build_mesh(GEO::Mesh& mesh, const Eigen::MatrixXd& vertices, const Eigen::MatrixXi& faces) {
            mesh.vertices.create_vertices(vertices.rows());
            for (const auto vertex : mesh.vertices) {
                mesh.vertices.point(vertex) = GEO::vec3(vertices(vertex, 0), vertices(vertex, 1), vertices(vertex, 2));
            }
            for (Eigen::Index face = 0; face < faces.rows(); ++face) {
                mesh.facets.create_triangle(faces(face, 0), faces(face, 1), faces(face, 2));
            }
            mesh.facets.connect();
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
        Eigen::Matrix<double, 6, 4> frames;
        frames << first.transpose(), second.transpose();
        const auto field = geolio::CrossFieldMatching::compute(mesh, {frames.data(), 24});
        EXPECT_EQ(field.mismatch, mismatch);
        EXPECT_EQ(field.singular, singular);
        EXPECT_EQ(field.seams, seams);
        ASSERT_EQ(field.cross_field.size(), 24u);
        const Eigen::Map<const Eigen::Matrix<double, 6, 4>> aligned(field.cross_field.data());
        check_matrix(aligned.topRows<3>().transpose(), aligned_first);
        check_matrix(aligned.bottomRows<3>().transpose(), aligned_second);

        Eigen::MatrixXi split_faces;
        const int split_count = field.cut_surface(mesh, split_faces);
        EXPECT_EQ(split_faces, cut_faces);
        ASSERT_EQ(split_count, count);
        Eigen::MatrixXd matrix = Eigen::MatrixXd::Zero(12, count);
        Eigen::VectorXd double_area(4);
        for (int face = 0; face < 4; ++face) {
            const auto element = geolio::miq::gradient(mesh, face);
            double_area(face) = element.double_area;
            for (int local = 0; local < 3; ++local) {
                const int index = split_faces(face, local);
                EXPECT_EQ(vertices.row(mesh.facets.vertex(face, local)), cut_vertices.row(index));
                for (int axis = 0; axis < 3; ++axis) {
                    matrix(4 * axis + face, index) = element.basis(local, axis);
                }
            }
        }
        check_matrix(matrix, gradient);
        check_matrix(double_area, areas);
    }

    TEST(MIQModes, BoundaryConstraintsAreLocalToEachSolve) {
        Eigen::MatrixXd vertices(4, 3);
        vertices << 0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0;
        Eigen::MatrixXi faces(2, 3);
        faces << 0, 1, 2, 0, 2, 3;
        GEO::Mesh mesh;
        build_mesh(mesh, vertices, faces);
        GEO::Attribute<double> uv;
        uv.create_vector_attribute(mesh.facet_corners.attributes(), "uv", 2);
        geolio::MixedIntegerQuadrangulation solver(mesh, uv);
        const double axes[] = {1, 0, 0, 1, 0, 0};
        solver.initialize_cross_field(1, axes);
        solver.scale = 2.25 * std::sqrt(2.0);
        ASSERT_EQ(solver.mode, geolio::MixedIntegerQuadrangulation::Mode::IntegerGridMap);

        // The unit square has diagonal sqrt(2). The unconstrained minimizer is
        // (2.25 y, -2.25 x), and the nearest integer side length is two.
        for (const auto mode : {geolio::MixedIntegerQuadrangulation::Mode::IntegerGridMap,
                                geolio::MixedIntegerQuadrangulation::Mode::GridAutomorphism,
                                geolio::MixedIntegerQuadrangulation::Mode::Seamless}) {
            solver.mode = mode;
            solver.align_boundary = mode == geolio::MixedIntegerQuadrangulation::Mode::GridAutomorphism;
            solver.compute();
            EXPECT_TRUE(solver.hard_features.empty());
            const double side = mode == geolio::MixedIntegerQuadrangulation::Mode::IntegerGridMap ? 2.0 : 2.25;
            Eigen::MatrixXd expected(mesh.facet_corners.nb(), 2);
            for (const auto corner : mesh.facet_corners) {
                const auto point = mesh.vertices.point(mesh.facet_corners.vertex(corner));
                expected.row(corner) << side * point.y, -side * point.x;
            }
            check_matrix(Eigen::Map<const Eigen::Matrix2Xd>(uv.data(), 2, uv.size()).transpose(), expected);
        }
        // Projecting a (4/5, 3/5) frame onto the boundary axes leaves
        // fractional side lengths of 2.25 * 4/5 without integer snapping.
        const double rotated[] = {0.8, 0.6, 0, 0.8, 0.6, 0};
        solver.initialize_cross_field(1, rotated);
        solver.align_boundary = true;
        solver.compute();
        for (const auto face : mesh.facets) {
            for (GEO::index_t local = 0; local < 3; ++local) {
                if (mesh.facets.adjacent(face, local) != GEO::NO_FACET) {
                    continue;
                }
                const auto start = mesh.facets.corner(face, local);
                const auto end = mesh.facets.corner(face, (local + 1) % 3);
                const double du = std::abs(uv[2 * start] - uv[2 * end]);
                const double dv = std::abs(uv[2 * start + 1] - uv[2 * end + 1]);
                EXPECT_NEAR(std::min(du, dv), 0.0, 1e-12);
                EXPECT_NEAR(std::max(du, dv), 1.8, 1e-12);
            }
        }

        solver.mode = static_cast<geolio::MixedIntegerQuadrangulation::Mode>(99);
        uv.fill(17);
        EXPECT_THROW(solver.compute(), std::invalid_argument);
        for (GEO::index_t i = 0; i < 2 * uv.size(); ++i) {
            EXPECT_EQ(uv[i], 17);
        }
    }

    TEST(MIQModes, ExplicitRoundingInSeamlessMode) {
        Eigen::MatrixXd vertices(3, 3);
        vertices << 0, 0, 0, 1, 0, 0, 0, 1, 0;
        Eigen::MatrixXi faces(1, 3);
        faces << 0, 1, 2;
        GEO::Mesh mesh;
        build_mesh(mesh, vertices, faces);
        GEO::Attribute<double> uv;
        uv.create_vector_attribute(mesh.facet_corners.attributes(), "uv", 2);
        geolio::MixedIntegerQuadrangulation solver(mesh, uv);
        solver.mode = geolio::MixedIntegerQuadrangulation::Mode::Seamless;
        solver.scale = 2.25 * std::sqrt(2.0);
        solver.direct_rounding = true;
        solver.round_vertices = {1, GEO::NO_VERTEX};
        const double direction[] = {1, 0, 0};
        solver.initialize_cross_field(1, direction);
        solver.compute();

        // With the right angle pinned, the two legs decouple. Only the
        // requested endpoint rounds from -2.25 to -2. Ignore the sentinel.
        Eigen::MatrixXd expected(3, 2);
        expected << 0, 0, 0, -2, 2.25, 0;
        check_matrix(Eigen::Map<const Eigen::Matrix2Xd>(uv.data(), 2, uv.size()).transpose(), expected);
    }

    /// Check both solvers against the independent transition data.
    template <typename Solver>
    void check_tetrahedron_modes() {
        // Quarter turns and seam locations are from the independent libigl
        // fixture documented in tests/data/miq_reference/README.md.
        std::ifstream input(std::string(TEST_DATA_PATH) + "miq_reference/surface.txt");
        ASSERT_TRUE(input);
        Eigen::MatrixXd vertices(4, 3), first(4, 3), second(4, 3);
        Eigen::MatrixXi faces(4, 3), mismatch(4, 3), seams(4, 3);
        Eigen::VectorXi singular(4);
        read_matrix(input, vertices);
        read_matrix(input, faces);
        read_matrix(input, first);
        read_matrix(input, second);
        read_matrix(input, mismatch);
        read_matrix(input, singular);
        read_matrix(input, seams);
        ASSERT_FALSE(::testing::Test::HasFatalFailure());

        GEO::Mesh mesh;
        build_mesh(mesh, vertices, faces);
        GEO::Attribute<double> uv;
        uv.create_vector_attribute(mesh.facet_corners.attributes(), "uv", 2);
        Solver solver(mesh, uv);
        Eigen::Matrix<double, 6, 4> frames;
        frames << first.transpose(), second.transpose();
        solver.initialize_cross_field(2, frames.data());
        solver.stiffening_iterations = 0;
        const auto position = [&](GEO::index_t face, GEO::index_t local) {
            return Eigen::Vector2d(Eigen::Map<const Eigen::Vector2d>(uv.data() + 2 * mesh.facets.corner(face, local)));
        };
        for (const auto mode : {geolio::MixedIntegerQuadrangulation::Mode::Seamless,
                                geolio::MixedIntegerQuadrangulation::Mode::GridAutomorphism,
                                geolio::MixedIntegerQuadrangulation::Mode::IntegerGridMap}) {
            solver.mode = mode;
            solver.compute();
            double fractional_shift = 0;
            double fractional_singularity = 0;
            for (const auto face : mesh.facets) {
                for (GEO::index_t local = 0; local < 3; ++local) {
                    const auto vertex = mesh.facets.vertex(face, local);
                    const auto point = position(face, local);
                    if (singular(vertex)) {
                        fractional_singularity = std::max(
                            fractional_singularity, (point.array() - point.array().round()).abs().maxCoeff());
                    }
                    if (!seams(face, local)) {
                        continue;
                    }
                    const auto neighbor = mesh.facets.adjacent(face, local);
                    const auto reverse = mesh.facets.find_adjacent(neighbor, face);
                    // Apply the inverse quarter turn in the UV plane. Equality
                    // at both endpoints implies equality along the entire edge.
                    const auto rotate = [&](Eigen::Vector2d value) {
                        for (int turn = 0; turn < mismatch(face, local); ++turn) {
                            value = Eigen::Vector2d(value.y(), -value.x());
                        }
                        return value;
                    };
                    const Eigen::Vector2d shift = position(neighbor, (reverse + 1) % 3) - rotate(point);
                    const Eigen::Vector2d other = position(neighbor, reverse) - rotate(position(face, (local + 1) % 3));
                    // Allow sparse elimination roundoff on coordinates of order 10.
                    EXPECT_LE((shift - other).norm(), 1e-9);
                    fractional_shift = std::max(fractional_shift, (shift.array() - shift.array().round()).abs().maxCoeff());
                }
            }
            if (mode == geolio::MixedIntegerQuadrangulation::Mode::IntegerGridMap) {
                EXPECT_LE(fractional_singularity, 1e-9);
            } else if (mode == geolio::MixedIntegerQuadrangulation::Mode::GridAutomorphism &&
                       std::is_same_v<Solver, geolio::MixedIntegerQuadrangulation>) {
                EXPECT_GT(fractional_singularity, 1e-3);
            }
            if (mode == geolio::MixedIntegerQuadrangulation::Mode::Seamless) {
                EXPECT_GT(fractional_shift, 1e-3);
            } else {
                EXPECT_LE(fractional_shift, 1e-9);
            }
        }

        solver.mode = geolio::MixedIntegerQuadrangulation::Mode::Seamless;
        solver.align_singular_vertices = true;
        solver.compute();
        // All four vertices are singular, including the vertex with three copies.
        ASSERT_TRUE(singular.all());
        for (GEO::index_t i = 0; i < 2 * uv.size(); ++i) {
            EXPECT_NEAR(uv[i], std::round(uv[i]), 1e-9);
        }
    }

    TEST(MIQModes, TetrahedronSeamTranslationsAndSingularVertices) {
        check_tetrahedron_modes<geolio::MixedIntegerQuadrangulation>();
    }

    TEST(MIQModes, OptimizedTetrahedronTransitions) {
        check_tetrahedron_modes<geolio::OptimizedMIQ>();
    }

    TEST(MIQSurface, PreservesOpenBoundaryAndPrunesInteriorEdge) {
        Eigen::MatrixXd vertices(4, 3);
        vertices << 0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0;
        Eigen::MatrixXi faces(2, 3);
        faces << 0, 1, 2, 0, 2, 3;
        GEO::Mesh mesh;
        build_mesh(mesh, vertices, faces);
        EXPECT_EQ(mesh.facets.adjacent(0, 2), 1u);
        EXPECT_EQ(mesh.facets.find_adjacent(1, 0), 0u);
        EXPECT_EQ(mesh.facets.adjacent(0, 0), GEO::NO_FACET);
        GEO::Attribute<double> axes;
        axes.create_vector_attribute(mesh.facets.attributes(), "axes", 6);
        const std::vector<double> input{1, 0, 0, 0, 1, 0, 0, 1, 0, -1, 0, 0};
        std::copy(input.begin(), input.end(), axes.data());
        const std::span<const double> frames(axes.data(), axes.size() * axes.dimension());
        const auto field = geolio::CrossFieldMatching::compute(mesh, frames);
        EXPECT_TRUE(std::equal(input.begin(), input.end(), frames.begin()));
        EXPECT_THROW((void)geolio::CrossFieldMatching::compute(mesh, frames.first(11)), std::invalid_argument);
        EXPECT_THROW((void)geolio::CrossFieldMatching::compute(mesh, frames.first(6)), std::invalid_argument);
        axes[9] = 0;
        EXPECT_THROW((void)geolio::CrossFieldMatching::compute(mesh, frames), std::invalid_argument);
        axes[9] = std::numeric_limits<double>::infinity();
        EXPECT_THROW((void)geolio::CrossFieldMatching::compute(mesh, frames), std::invalid_argument);
        EXPECT_EQ(field.cross_field, geolio::CrossFieldMatching::compute(mesh, input).cross_field);
        EXPECT_TRUE(field.mismatch.isZero());
        EXPECT_TRUE(field.singular.isZero());
        EXPECT_EQ(field.seams.sum(), 4);
        EXPECT_EQ(field.seams(0, 2), 0);
        EXPECT_EQ(field.seams(1, 0), 0);
        Eigen::MatrixXi split_faces;
        const int split_count = field.cut_surface(mesh, split_faces);
        EXPECT_EQ(split_count, vertices.rows());
        EXPECT_EQ(split_faces, faces);
    }

    TEST(MIQSurface, OwnsTwoAxesPerFacetAndPreservesThemOnFailure) {
        Eigen::MatrixXd vertices(4, 3);
        vertices << 0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0;
        Eigen::MatrixXi faces(2, 3);
        faces << 0, 1, 2, 0, 2, 3;
        GEO::Mesh mesh;
        build_mesh(mesh, vertices, faces);
        GEO::Attribute<double> uv;
        uv.create_vector_attribute(mesh.facet_corners.attributes(), "tex_coord", 2);
        geolio::MixedIntegerQuadrangulation solver(mesh, uv);
        double input[] = {2, 0, 0, 0, 3, 0, 0, 0, 1, 0, 4, 0, -5, 0, 0, 0, 0, 1};
        const std::vector<double> expected{2, 0, 0, 0, 3, 0, 0, 4, 0, -5, 0, 0};
        solver.initialize_cross_field(3, input);
        input[12] = 0;
        EXPECT_THROW(solver.initialize_cross_field(3, input), std::invalid_argument);
        std::vector<double> output;
        solver.get_cross_field(output);
        EXPECT_EQ(output, expected);
        solver.compute();
        solver.get_cross_field(output);
        EXPECT_EQ(output, expected);
    }

    TEST(MIQSurface, RejectsInvalidAdjacencyWithoutRepairingIt) {
        GEO::Mesh mesh;
        mesh.vertices.create_vertex(GEO::vec3(0, 0, 0));
        mesh.vertices.create_vertex(GEO::vec3(1, 0, 0));
        mesh.vertices.create_vertex(GEO::vec3(0, 1, 0));
        mesh.facets.create_triangle(0, 1, 2);
        mesh.facets.connect();
        mesh.facets.set_adjacent(0, 0, 0);

        const double axes[] = {1, 0, 0, 0, 1, 0};
        EXPECT_THROW((void)geolio::CrossFieldMatching::compute(mesh, axes), std::invalid_argument);
        EXPECT_EQ(mesh.facets.adjacent(0, 0), 0u);
    }

    TEST(MIQSurface, RejectsInconsistentOrientationAndInvalidTriangles) {
        Eigen::MatrixXd vertices(4, 3);
        vertices << 0, 0, 0, 1, 0, 0, 0, 1, 0, 2, 0, 0;
        Eigen::MatrixXi faces(2, 3);
        const auto check_invalid = [&]() {
            GEO::Mesh mesh;
            build_mesh(mesh, vertices, faces);
            const std::vector<double> axes(6 * mesh.facets.nb(), 1.0);
            EXPECT_THROW((void)geolio::CrossFieldMatching::compute(mesh, axes), std::invalid_argument);
        };
        faces << 0, 1, 2, 0, 3, 2;
        check_invalid();
        faces.resize(1, 3);
        faces << 0, 1, 3;
        check_invalid();
        vertices(3, 1) = std::numeric_limits<double>::infinity();
        check_invalid();
    }

    TEST(MIQSurface, PlanarInputAndInvalidFeaturePreserveCallerData) {
        GEO::Mesh mesh(2);
        mesh.vertices.create_vertices(3);
        mesh.vertices.point<2>(0) = GEO::vec2(0, 0);
        mesh.vertices.point<2>(1) = GEO::vec2(1, 0);
        mesh.vertices.point<2>(2) = GEO::vec2(0, 1);
        mesh.facets.create_triangle(0, 1, 2);
        mesh.facets.connect();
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

        solver.hard_features = {{GEO::NO_FACET, 0}};
        EXPECT_THROW(solver.initialize_cross_field(), std::invalid_argument);
        solver.hard_features.clear();
        solver.stiffening_iterations = -1;
        EXPECT_THROW(solver.compute(), std::invalid_argument);
        solver.stiffening_iterations = 5;
        solver.local_iterations = -1;
        EXPECT_THROW(solver.compute(), std::invalid_argument);
        solver.local_iterations = 5;
        EXPECT_EQ(uv[0], 17);

        // With the first vertex fixed and unit gradient scale, the combed
        // axes give u = y and v = -x on the entire reference triangle.
        solver.mode = geolio::MixedIntegerQuadrangulation::Mode::GridAutomorphism;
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
