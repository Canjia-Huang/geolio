//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/12/25.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#include "sh_cross_frame_field.h"
#include "spherical_harmonics.h"
#include <geolio/common/lbfgs_optimizer_geogram.h>
#include <geolio/common/log.h>
#include <Eigen/SVD>
#include <cassert>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace geolio
{
    namespace
    {
        constexpr double min_relative_determinant = 1e-14;
        constexpr double relative_residual = 1e-8;
        constexpr GEO::index_t max_linear_iterations = 2000;

        /// @brief Report invalid inputs and numerical failures at their origin.
        template <typename Exception>
        [[noreturn]] void fail(const Exception& error, const LOG::detail::SourceLocation& location = {}) {
            LOG::ERROR<const char*>("{}", error.what(), location);
            throw error;
        }

        /// @brief Per-solve storage indexed by the borrowed mesh's cells and local facets.
        struct SmoothField final : LbfgsOptimizerGeogram {
            const GEO::Mesh& mesh;
            const double alignment_weight;
            std::vector<GEO::index_t> face_dof;
            std::vector<Eigen::Matrix4d> stiffness;
            GEO::index_t count = 0;
            GEO::index_t boundary_count = 0;
            Eigen::VectorXd boundary_area;
            Eigen::Matrix<double, 9, Eigen::Dynamic> boundary_normal;
            Eigen::Matrix<double, 9, Eigen::Dynamic> rhs, q, gradient;
            std::vector<Eigen::Matrix3d> base;

            explicit SmoothField(const GEO::Mesh& mesh, const double alignment_weight)
                : mesh(mesh), alignment_weight(alignment_weight) {}

            /// @brief Number boundary faces first and share each interior face across both cells.
            void initialize_face_dofs() {
                if (mesh.vertices.dimension() < 3 || !mesh.cells.are_simplices())
                    fail(std::invalid_argument("Expected a 3D tetrahedral mesh"));

                face_dof.resize(mesh.cell_facets.nb());
                for (const GEO::index_t c : mesh.cells)
                    for (GEO::index_t lf = 0; lf < 4; ++lf)
                        if (mesh.cells.tet_adjacent(c, lf) == GEO::NO_CELL)
                            face_dof[mesh.cells.facet(c, lf)] = boundary_count++;

                count = boundary_count;
                for (const GEO::index_t c : mesh.cells) {
                    for (GEO::index_t lf = 0; lf < 4; ++lf) {
                        const GEO::index_t adjacent = mesh.cells.tet_adjacent(c, lf);
                        if (adjacent == GEO::NO_CELL)
                            continue;
                        if (adjacent >= mesh.cells.nb() || adjacent == c)
                            fail(std::invalid_argument("Invalid tetrahedral adjacency"));

                        const GEO::index_t opposite = mesh.cells.find_tet_facet(
                            adjacent, mesh.cells.tet_facet_vertex(c, lf, 2),
                            mesh.cells.tet_facet_vertex(c, lf, 1), mesh.cells.tet_facet_vertex(c, lf, 0));
                        if (opposite == GEO::NO_FACET || mesh.cells.tet_adjacent(adjacent, opposite) != c)
                            fail(std::invalid_argument("Inconsistent tetrahedral face adjacency"));

                        if (c < adjacent) {
                            face_dof[mesh.cells.facet(c, lf)] = count;
                            face_dof[mesh.cells.facet(adjacent, opposite)] = count++;
                        }
                    }
                }
            }

            /// @brief Cache the normalized CR matrices and only the boundary constraints.
            void precompute() {
                stiffness.resize(mesh.cells.nb());
                boundary_area.resize(boundary_count);
                boundary_normal.resize(9, boundary_count);
                const auto point = [&](const GEO::index_t v) -> Eigen::Vector3d {
                    if (v >= mesh.vertices.nb())
                        fail(std::invalid_argument("Invalid tetrahedron vertex"));
                    if (mesh.vertices.single_precision())
                        return Eigen::Map<const Eigen::Vector3f>(mesh.vertices.single_precision_point_ptr(v))
                            .cast<double>();
                    return Eigen::Map<const Eigen::Vector3d>(mesh.vertices.point_ptr(v));
                };

                double volume = 0.;
                for (const GEO::index_t c : mesh.cells) {
                    const Eigen::Vector3d origin = point(mesh.cells.tet_vertex(c, 0));
                    Eigen::Matrix3d D;
                    for (GEO::index_t i = 0; i < 3; ++i)
                        D.col(i) = point(mesh.cells.tet_vertex(c, i + 1)) - origin;

                    const double det = std::abs(D.determinant());
                    const double scale = D.cwiseAbs().maxCoeff();
                    if (!std::isfinite(det) || det <= min_relative_determinant * scale * scale * scale)
                        fail(std::invalid_argument("Degenerate tetrahedron"));
                    volume += det / 6;

                    // Face i is opposite vertex i. CR shape function w_i = 1 - 3 lambda_i.
                    Eigen::Matrix<double, 4, 3> G;
                    G.bottomRows<3>() = -3 * D.inverse();
                    G.row(0) = -G.bottomRows<3>().colwise().sum();
                    stiffness[c].noalias() = (det / 6) * G * G.transpose();

                    // Geogram face i is opposite vertex i. Its CR gradient is an
                    // outward normal scaled by face area divided by cell volume.
                    for (GEO::index_t i = 0; i < 4; ++i) {
                        const GEO::index_t face = face_dof[mesh.cells.facet(c, i)];
                        if (face >= boundary_count)
                            continue;
                        const double length = G.row(i).norm();
                        boundary_area[face] = (det / 6) * length;
                        boundary_normal.col(face) = sh4::zonal(G.row(i).transpose() / length);
                    }
                }

                const double area = boundary_area.sum();
                if (!(area > 0) || !std::isfinite(area) || !std::isfinite(volume))
                    fail(std::invalid_argument("Invalid volume or boundary"));

                boundary_area /= area;
                const double length_scale = std::cbrt(volume);
                for (Eigen::Matrix4d& matrix : stiffness)
                    matrix /= length_scale;
            }

            /// @brief Apply the quadratic part of Eq. 14 without assembling a 9F x 9F matrix.
            void apply(const Eigen::Matrix<double, 9, Eigen::Dynamic>& q, const double weight,
                       Eigen::Matrix<double, 9, Eigen::Dynamic>& out) const {
                assert(q.cols() == count);
                out.setZero(9, count);

                for (const GEO::index_t c : mesh.cells) {
                    const GEO::index_t* const face = &face_dof[mesh.cells.facet(c, 0)];
                    const Eigen::Matrix4d& K = stiffness[c];
                    Eigen::Matrix<double, 9, 4> local;
                    for (GEO::index_t i = 0; i < 4; ++i)
                        local.col(i) = q.col(face[i]) - q.col(face[0]);
                    for (GEO::index_t i = 0; i < 4; ++i)
                        out.col(face[i]).noalias() += local * K.col(i);
                }

                for (GEO::index_t i = 0; i < boundary_count; ++i) {
                    const auto normal = boundary_normal.col(i);
                    out.col(i) += (weight * boundary_area[i] * normal.dot(q.col(i))) * normal;
                }
            }

            /// @brief Right hand side of the relaxed normal equations.
            [[nodiscard]] Eigen::Matrix<double, 9, Eigen::Dynamic> make_rhs(const double weight) const {
                Eigen::Matrix<double, 9, Eigen::Dynamic> r =
                    Eigen::Matrix<double, 9, Eigen::Dynamic>::Zero(9, count);
                for (GEO::index_t i = 0; i < boundary_count; ++i)
                    r.col(i) = (weight * boundary_area[i] * std::sqrt(7.)) * boundary_normal.col(i);
                return r;
            }

            /// @brief Solve the unconstrained coefficient system to relative residual 1e-8.
            [[nodiscard]] Eigen::Matrix<double, 9, Eigen::Dynamic> initialize(const double weight) const {
                // Jacobi scaling alone misses low-energy constant SH modes.
                // Restrict the operator to constant fields: stiffness vanishes,
                // leaving only a 9x9 boundary Gram matrix. Regularize only this
                // preconditioner (e.g. a cube has just three distinct normals).
                Eigen::RowVectorXd diagonal = Eigen::RowVectorXd::Zero(count);
                for (const GEO::index_t c : mesh.cells) {
                    const Eigen::Matrix4d& K = stiffness[c];
                    for (GEO::index_t i = 0; i < 4; ++i)
                        diagonal[face_dof[mesh.cells.facet(c, i)]] += K(i, i);
                }

                Eigen::Matrix<double, 9, 9> gram = Eigen::Matrix<double, 9, 9>::Zero();
                for (GEO::index_t i = 0; i < boundary_count; ++i) {
                    diagonal[i] += weight * boundary_area[i] / 9;
                    gram.noalias() += boundary_area[i] * boundary_normal.col(i) * boundary_normal.col(i).transpose();
                }

                // Drop unconstrained directions rather than amplifying roundoff
                // along the null space of the boundary operator.
                Eigen::JacobiSVD<Eigen::Matrix<double, 9, 9>> coarse(
                    gram, Eigen::ComputeFullU | Eigen::ComputeFullV);
                coarse.setThreshold(relative_residual);
                const auto precondition = [&](const Eigen::Matrix<double, 9, Eigen::Dynamic>& residual,
                                              Eigen::Matrix<double, 9, Eigen::Dynamic>& result) {
                    result = residual.array().rowwise() / diagonal.array();
                    const Eigen::Matrix<double, 9, 1> correction =
                        coarse.solve(residual.rowwise().sum()) / weight;
                    result.colwise() += correction;
                };

                Eigen::Matrix<double, 9, Eigen::Dynamic> x =
                    Eigen::Matrix<double, 9, Eigen::Dynamic>::Zero(9, count);
                Eigen::Matrix<double, 9, Eigen::Dynamic> r = make_rhs(weight);
                Eigen::Matrix<double, 9, Eigen::Dynamic> p, z;
                const double tolerance = relative_residual * relative_residual * r.squaredNorm();
                precondition(r, p);
                double rz = r.cwiseProduct(p).sum();

                for (GEO::index_t i = 0; i < max_linear_iterations; ++i) {
                    apply(p, weight, z);
                    const double curvature = p.cwiseProduct(z).sum();
                    if (!(curvature > 0))
                        fail(std::runtime_error("SH initialization lost positive curvature"));

                    const double alpha = rz / curvature;
                    x += alpha * p;
                    r -= alpha * z;
                    if (r.squaredNorm() <= tolerance)
                        return x;

                    precondition(r, z);
                    const double next = r.cwiseProduct(z).sum();
                    p = z + (next / rz) * p;
                    rz = next;
                }
                fail(std::runtime_error("SH initialization did not converge"));
            }

            /// @brief Project each relaxed face independently before joint smoothing.
            void project_initial(const double initial_weight) {
                const auto initial = initialize(initial_weight);
                base.resize(count);
                for (GEO::index_t i = 0; i < count; ++i)
                    base[i] = sh4::project(initial.col(i));

                q.resize(9, count);
                rhs = make_rhs(alignment_weight);
            }

            /// @brief Evaluate normalized energy and its gradient in local XYZ angles.
            void funcgrad([[maybe_unused]] const unsigned int n, double* const x, double& f,
                          double* const g) override {
                assert(n == 3 * count);

                // Local XYZ increments about the initial rotation avoid the
                // singularity of absolute ZYZ angles at the identity.
                for (GEO::index_t i = 0; i < count; ++i) {
                    const double* a = x + 3 * i;
                    const Eigen::AngleAxisd X(a[0], Eigen::Vector3d::UnitX());
                    const Eigen::AngleAxisd Y(a[1], Eigen::Vector3d::UnitY());
                    const Eigen::AngleAxisd Z(a[2], Eigen::Vector3d::UnitZ());
                    q.col(i) = sh4::frame((Z * Y * X) * base[i]);
                }

                apply(q, alignment_weight, gradient);
                f = q.cwiseProduct(gradient).sum() - 2 * q.cwiseProduct(rhs).sum() + 7 * alignment_weight;

                gradient -= rhs;
                for (GEO::index_t i = 0; i < count; ++i) {
                    const double* a = x + 3 * i;
                    const Eigen::Vector3d v =
                        2 * sh4::rotation_jacobian(q.col(i)).transpose() * gradient.col(i);
                    const double c = std::cos(a[2]), s = std::sin(a[2]);
                    g[3 * i] = std::cos(a[1]) * (c * v.x() + s * v.y()) - std::sin(a[1]) * v.z();
                    g[3 * i + 1] = -s * v.x() + c * v.y();
                    g[3 * i + 2] = v.z();
                }
            }
        };
    }

    void SphericalHarmonicsCrossFrameField::compute(
        double* const coefficients
        ) const {
        if (!std::isfinite(initial_weight) || initial_weight <= 0 || !std::isfinite(alignment_weight) ||
            alignment_weight < 0)
            fail(std::invalid_argument("Invalid SH weights"));
        if (!mesh_.cells.nb())
            return;

        if (coefficients == nullptr)
            fail(std::invalid_argument("Expected a writable SH output buffer for a nonempty mesh"));

        if (mesh_.cells.nb() > std::numeric_limits<GEO::index_t>::max() / 9 ||
            max_iterations > std::numeric_limits<int>::max())
            fail(std::length_error("SH problem exceeds the supported index range"));

        SmoothField solver(mesh_, alignment_weight);
        solver.initialize_face_dofs();
        if (solver.count > std::numeric_limits<int>::max() / 3)
            fail(std::length_error("Too many faces for HLBFGS"));

        solver.precompute();
        solver.project_initial(initial_weight);
        solver.MAX_ITERATION = max_iterations;
        solver.GEOGRAM_DEBUG = false;
        solver.VERBOSE = 0;
        solver.EPSG = 1e-9;

        const auto n = static_cast<unsigned int>(3 * solver.count);
        Eigen::VectorXd x = Eigen::VectorXd::Zero(n), g(n);
        double f;
        solver.funcgrad(n, x.data(), f, g.data());
        if (max_iterations && g.norm() > solver.EPSG) {
            solver.optimize(n, x.data());
            solver.funcgrad(n, x.data(), f, g.data());
        }
        if (!std::isfinite(f) || !g.allFinite() || !solver.q.allFinite())
            fail(std::runtime_error("Nonfinite SH field after optimization"));

        for (const GEO::index_t c : mesh_.cells) {
            // All four CR functions equal 1/4 at the tetrahedron centroid.
            Eigen::Matrix<double, 9, 1> mean = Eigen::Matrix<double, 9, 1>::Zero();
            for (GEO::index_t i = 0; i < 4; ++i)
                mean += 0.25 * solver.q.col(solver.face_dof[mesh_.cells.facet(c, i)]);
            Eigen::Map<Eigen::Matrix<double, 9, 1>> block(coefficients + 9 * c);
            block = sh4::frame(sh4::project(mean));
        }
    }
}
