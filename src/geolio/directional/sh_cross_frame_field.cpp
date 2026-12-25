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
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>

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

        /// @brief Face indices opposite each vertex and normalized CR stiffness.
        struct Tet {
            std::array<GEO::index_t, 4> face;
            Eigen::Matrix4d stiffness;
        };

        /// @brief Area-weighted zonal constraint on a boundary triangle.
        struct Boundary {
            GEO::index_t face;
            double area;
            Eigen::Matrix<double, 9, 1> normal;
        };

        /// @brief Shared face numbering and matrix-free operators for Eq. 14.
        struct Domain {
            std::vector<Tet> cells;
            std::vector<Boundary> boundary;
            GEO::index_t count = 0;

            /// @brief Reconstruct topology and reject invalid tetrahedra before the solve.
            explicit Domain(const GEO::Mesh& mesh) {
                if (mesh.vertices.dimension() < 3)
                    fail(std::invalid_argument("Expected 3D coordinates"));
                const auto point = [&](const GEO::index_t v) -> Eigen::Vector3d {
                    if (mesh.vertices.single_precision())
                        return Eigen::Map<const Eigen::Vector3f>(mesh.vertices.single_precision_point_ptr(v))
                            .cast<double>();
                    return Eigen::Map<const Eigen::Vector3d>(mesh.vertices.point_ptr(v));
                };

                std::map<std::array<GEO::index_t, 3>, std::pair<GEO::index_t, GEO::index_t>> faces;
                double volume = 0, area = 0;
                cells.resize(mesh.cells.nb());

                for (GEO::index_t c = 0; c < mesh.cells.nb(); ++c) {
                    if (mesh.cells.type(c) != GEO::MESH_TET)
                        fail(std::invalid_argument("Expected tetrahedra only"));
                    Tet& tet = cells[c];
                    std::array<GEO::index_t, 4> v;
                    Eigen::Matrix3d D;
                    for (GEO::index_t i = 0; i < 4; ++i) {
                        v[i] = mesh.cells.vertex(c, i);
                        if (v[i] >= mesh.vertices.nb())
                            fail(std::invalid_argument("Invalid tetrahedron vertex"));
                        if (i)
                            D.col(i - 1) = point(v[i]) - point(v[0]);
                    }

                    const double det = std::abs(D.determinant());
                    const double scale = D.cwiseAbs().maxCoeff();
                    if (!std::isfinite(det) || det <= min_relative_determinant * scale * scale * scale)
                        fail(std::invalid_argument("Degenerate tetrahedron"));
                    volume += det / 6;

                    // Face i is opposite vertex i. CR shape function w_i = 1 - 3 lambda_i.
                    Eigen::Matrix<double, 4, 3> G;
                    G.bottomRows<3>() = -3 * D.inverse();
                    G.row(0) = -G.bottomRows<3>().colwise().sum();
                    tet.stiffness = (det / 6) * G * G.transpose();

                    for (GEO::index_t i = 0; i < 4; ++i) {
                        std::array<GEO::index_t, 3> key{v[(i + 1) % 4], v[(i + 2) % 4], v[(i + 3) % 4]};
                        std::sort(key.begin(), key.end());
                        auto& [id, degree] = faces[key];
                        if (degree++ == 0)
                            id = count++;
                        if (degree > 2)
                            fail(std::invalid_argument("Non-manifold tetrahedral face"));
                        tet.face[i] = id;
                    }
                }

                for (const auto& [key, entry] : faces) {
                    if (entry.second != 1)
                        continue;
                    const Eigen::Vector3d p = point(key[0]);
                    const Eigen::Vector3d n = (point(key[1]) - p).cross(point(key[2]) - p);
                    const double a = n.norm() / 2;
                    area += a;
                    // Degree four is even, so winding does not affect the constraint.
                    boundary.push_back({entry.first, a, sh4::zonal(n.normalized())});
                }

                if (!(area > 0) || !std::isfinite(area) || !std::isfinite(volume))
                    fail(std::invalid_argument("Invalid volume or boundary"));

                for (Tet& tet : cells)
                    tet.stiffness /= std::cbrt(volume);
                for (Boundary& b : boundary)
                    b.area /= area;
            }

            /// @brief Apply the quadratic part of Eq. 14 without assembling a 9F x 9F matrix.
            void apply(const Eigen::Matrix<double, 9, Eigen::Dynamic>& q, const double weight,
                       Eigen::Matrix<double, 9, Eigen::Dynamic>& out) const {
                assert(q.cols() == count);
                out.setZero(9, count);

                for (const Tet& t : cells) {
                    Eigen::Matrix<double, 9, 4> local;
                    for (GEO::index_t i = 0; i < 4; ++i)
                        local.col(i) = q.col(t.face[i]) - q.col(t.face[0]);
                    for (GEO::index_t i = 0; i < 4; ++i)
                        out.col(t.face[i]).noalias() += local * t.stiffness.col(i);
                }
                for (const auto& b : boundary)
                    out.col(b.face) += (weight * b.area * b.normal.dot(q.col(b.face))) * b.normal;
            }

            /// @brief Right hand side of the relaxed normal equations.
            [[nodiscard]] Eigen::Matrix<double, 9, Eigen::Dynamic> rhs(const double weight) const {
                Eigen::Matrix<double, 9, Eigen::Dynamic> r =
                    Eigen::Matrix<double, 9, Eigen::Dynamic>::Zero(9, count);
                for (const auto& b : boundary)
                    r.col(b.face) = (weight * b.area * std::sqrt(7.)) * b.normal;
                return r;
            }

            /// @brief Solve the unconstrained coefficient system to relative residual 1e-8.
            [[nodiscard]] Eigen::Matrix<double, 9, Eigen::Dynamic> initialize(const double weight) const {
                // Jacobi scaling alone misses low-energy constant SH modes.
                // Restrict the operator to constant fields: stiffness vanishes,
                // leaving only a 9x9 boundary Gram matrix. Regularize only this
                // preconditioner (e.g. a cube has just three distinct normals).
                Eigen::RowVectorXd diagonal = Eigen::RowVectorXd::Zero(count);
                for (const Tet& t : cells)
                    for (GEO::index_t i = 0; i < 4; ++i)
                        diagonal[t.face[i]] += t.stiffness(i, i);

                Eigen::Matrix<double, 9, 9> gram = Eigen::Matrix<double, 9, 9>::Zero();
                for (const auto& b : boundary) {
                    diagonal[b.face] += weight * b.area / 9;
                    gram.noalias() += b.area * b.normal * b.normal.transpose();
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
                Eigen::Matrix<double, 9, Eigen::Dynamic> r = rhs(weight);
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
        };

        /// @brief Eq. 14 restricted to rotations relative to the projected initial field.
        struct SmoothField final : LbfgsOptimizerGeogram {
            const Domain& domain;
            const double weight;
            const Eigen::Matrix<double, 9, Eigen::Dynamic> rhs;
            Eigen::Matrix<double, 9, Eigen::Dynamic> q, gradient;
            std::vector<Eigen::Matrix3d> base;

            /// @brief Project each relaxed face independently before joint smoothing.
            SmoothField(const Domain& d, const double w,
                        const Eigen::Matrix<double, 9, Eigen::Dynamic>& initial)
                : domain(d), weight(w), rhs(d.rhs(w)), q(9, d.count), base(d.count) {
                for (GEO::index_t i = 0; i < d.count; ++i)
                    base[i] = sh4::project(initial.col(i));
            }

            /// @brief Evaluate normalized energy and its gradient in local XYZ angles.
            void funcgrad([[maybe_unused]] const unsigned int n, double* const x, double& f,
                          double* const g) override {
                assert(n == 3 * domain.count);

                // Local XYZ increments about the initial rotation avoid the
                // singularity of absolute ZYZ angles at the identity.
                for (GEO::index_t i = 0; i < domain.count; ++i) {
                    const double* a = x + 3 * i;
                    const Eigen::AngleAxisd X(a[0], Eigen::Vector3d::UnitX());
                    const Eigen::AngleAxisd Y(a[1], Eigen::Vector3d::UnitY());
                    const Eigen::AngleAxisd Z(a[2], Eigen::Vector3d::UnitZ());
                    q.col(i) = sh4::frame((Z * Y * X) * base[i]);
                }

                domain.apply(q, weight, gradient);
                f = q.cwiseProduct(gradient).sum() - 2 * q.cwiseProduct(rhs).sum() + 7 * weight;

                gradient -= rhs;
                for (GEO::index_t i = 0; i < domain.count; ++i) {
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
        std::vector<double>& coefficients
        ) const {
        if (coefficients.size() != 9*mesh_.cells.nb())
            fail(std::invalid_argument("Expected nine SH coefficients per tetrahedron"));
        compute_impl(coefficients.data());
    }

    void SphericalHarmonicsCrossFrameField::compute(
        GEO::Attribute<double>& coefficients
        ) const {
        if (!coefficients.is_bound() || coefficients.dimension() != 9 ||
            coefficients.size() != mesh_.cells.nb())
            fail(std::invalid_argument("Expected nine SH coefficients per tetrahedron"));

        compute_impl(mesh_.cells.nb() ? &coefficients[0] : nullptr);
    }

    void SphericalHarmonicsCrossFrameField::compute_impl(
        double* const coefficients
        ) const {
        if (!std::isfinite(initial_weight) || initial_weight <= 0 || !std::isfinite(alignment_weight) ||
            alignment_weight < 0)
            fail(std::invalid_argument("Invalid SH weights"));
        if (!mesh_.cells.nb())
            return;

        assert(coefficients != nullptr);
        if (mesh_.cells.nb() > std::numeric_limits<GEO::index_t>::max() / 9 ||
            max_iterations > std::numeric_limits<int>::max())
            fail(std::length_error("SH problem exceeds the supported index range"));

        const Domain d(mesh_);
        if (d.count > std::numeric_limits<int>::max() / 3)
            fail(std::length_error("Too many faces for HLBFGS"));

        SmoothField solver(d, alignment_weight, d.initialize(initial_weight));
        solver.MAX_ITERATION = max_iterations;
        solver.GEOGRAM_DEBUG = false;
        solver.VERBOSE = 0;
        solver.EPSG = 1e-9;

        const auto n = static_cast<unsigned int>(3 * d.count);
        Eigen::VectorXd x = Eigen::VectorXd::Zero(n), g(n);
        double f;
        solver.funcgrad(n, x.data(), f, g.data());
        if (max_iterations && g.norm() > solver.EPSG) {
            solver.optimize(n, x.data());
            solver.funcgrad(n, x.data(), f, g.data());
        }
        if (!std::isfinite(f) || !g.allFinite() || !solver.q.allFinite())
            fail(std::runtime_error("Nonfinite SH field after optimization"));

        for (GEO::index_t c = 0; c < d.cells.size(); ++c) {
            // All four CR functions equal 1/4 at the tetrahedron centroid.
            Eigen::Matrix<double, 9, 1> mean = Eigen::Matrix<double, 9, 1>::Zero();
            for (GEO::index_t face : d.cells[c].face)
                mean += 0.25 * solver.q.col(face);
            Eigen::Map<Eigen::Matrix<double, 9, 1>> block(coefficients + 9 * c);
            block = sh4::frame(sh4::project(mean));
        }
    }
}
