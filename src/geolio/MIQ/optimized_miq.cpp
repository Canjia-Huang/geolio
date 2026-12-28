#include "optimized_miq.h"
#include "miq_problem.h"
#include <geolio/common/log.h>
#include <geolio/directional/triangle_field_geometry.h>
#include <Eigen/Geometry>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace geolio
{
    namespace
    {
        /// Dimensionless basis and target in an oriented orthonormal tangent frame.
        struct Element {
            Eigen::Matrix<double, 3, 2> basis;
            Eigen::Matrix2d target;
            double area;
            double shift = 0;
        };

        /// Precompute invariant quantities once for all line searches.
        std::vector<Element> elements(const miq::detail::Problem& problem) {
            std::vector<Element> result(problem.mesh.facets.nb());
            for (const auto face : problem.mesh.facets) {
                const auto& gradient = problem.gradients[face];
                Eigen::Matrix<double, 3, 2> tangent;
                tangent.col(0) = (triangle_field::corner(problem.mesh, face, 1) -
                                  triangle_field::corner(problem.mesh, face, 0)).normalized();
                tangent.col(1) = gradient.basis.row(2).normalized();
                const Eigen::Map<const Eigen::Matrix<double, 3, 2>> axes(
                    problem.field.cross_field.data() + 6 * face);
                auto& element = result[face];
                element.basis = gradient.basis * tangent / problem.scale;
                element.target = axes.transpose() * tangent;
                element.target.row(1) *= -1;
                element.area = 0.5 * gradient.double_area;
            }
            return result;
        }

        /// Pull cut coordinates into the triangle tangent frame.
        Eigen::Matrix2d jacobian(
            const miq::detail::Problem& problem,
            const Element& element,
            const Eigen::VectorXd& values,
            GEO::index_t face
            ) {
            Eigen::Matrix<double, 2, 3> uv;
            for (GEO::index_t local = 0; local < 3; ++local) {
                uv.col(local) = values.segment<2>(2 * problem.cut_faces(face, local));
            }
            return uv * element.basis;
        }

        /// Area-weighted frame residual plus regularized symmetric Dirichlet.
        /// In 2D ||cof J||² = ||J||². The determinant shift stays fixed during
        /// each line search, and zero shift protects already positive triangles.
        double energy(
            const miq::detail::Problem& problem,
            const std::vector<Element>& triangles,
            const Eigen::VectorXd& values,
            double weight,
            Eigen::VectorXd* gradient
            ) {
            if (gradient) {
                gradient->setZero(values.size());
            }
            double sum = 0;
            for (const auto face : problem.mesh.facets) {
                const auto& element = triangles[face];
                const Eigen::Matrix2d j = jacobian(problem, element, values, face);
                const double d = j.determinant() + element.shift;
                if (!(d > 0)) {
                    return std::numeric_limits<double>::infinity();
                }
                const double inverse = 1 / d;
                const double ratio = inverse * inverse;
                const Eigen::Matrix2d residual = j - element.target;
                sum += element.area * (residual.squaredNorm() + weight * (j.squaredNorm() * (1 + ratio) - 4));
                if (gradient) {
                    Eigen::Matrix2d cofactor;
                    cofactor << j(1, 1), -j(1, 0), -j(0, 1), j(0, 0);
                    const Eigen::Matrix2d derivative = 2 * element.area *
                        (residual + weight * ((1 + ratio) * j - j.squaredNorm() * ratio * inverse * cofactor));
                    for (GEO::index_t local = 0; local < 3; ++local) {
                        gradient->segment<2>(2 * problem.cut_faces(face, local)) +=
                            derivative * element.basis.row(local).transpose();
                    }
                }
            }
            return sum;
        }

        /// Reuse the constrained stiffness solve as an inverse metric. All
        /// equalities are homogeneous, including their translation variables.
        void improve(
            const miq::detail::Problem& problem,
            Eigen::VectorXd& values,
            int iterations,
            double weight
            ) {
            auto triangles = elements(problem);
            Eigen::VectorXd gradient;
            for (int step = 0; step < iterations; ++step) {
                for (const auto face : problem.mesh.facets) {
                    auto& element = triangles[face];
                    const double determinant = jacobian(problem, element, values, face).determinant();
                    // For inverted input start the shifted determinant at
                    // 0.01 of unit target area, as in AlgoHexCubeCover's later passes.
                    element.shift = determinant > 0 ? 0 : 0.01 - determinant;
                }
                const double initial = energy(problem, triangles, values, weight, &gradient);
                if (!std::isfinite(initial) || !gradient.allFinite()) {
                    LOG::Fail(std::runtime_error("Nonfinite optimized MIQ objective"));
                }
                // Normalize the step to UV units since the energy uses J / scale.
                gradient *= problem.scale * problem.scale;
                const Eigen::VectorXd direction = problem.quadratic(false, &gradient);
                const double descent = gradient.dot(direction) / (problem.scale * problem.scale);
                if (!std::isfinite(descent)) {
                    LOG::Fail(std::runtime_error("Nonfinite optimized MIQ descent"));
                }
                if (descent <= 1e-20) {
                    break;
                }
                double alpha = 1;
                Eigen::VectorXd candidate;
                while (alpha > 1e-24) {
                    candidate = values - alpha * direction;
                    if (energy(problem, triangles, candidate, weight, nullptr) <= initial - 1e-4 * alpha * descent) {
                        break;
                    }
                    alpha *= 0.5;
                }
                if (alpha <= 1e-24) {
                    break;
                }
                values.swap(candidate);
            }
        }
    }

    Eigen::MatrixXd OptimizedMIQ::fit(miq::detail::Problem& problem) const {
        if (repair_iterations < 0 || !std::isfinite(distortion_weight) || distortion_weight < 0) {
            LOG::Fail(std::invalid_argument("Expected nonnegative MIQ iterations and finite nonnegative weight"));
        }
        problem.prepare_constraints(true);
        Eigen::VectorXd best = problem.quadratic(false);
        Eigen::MatrixXd uv = problem.coordinates(best);
        auto remaining = problem.defects(uv);
        for (int pass = 1; pass < stiffening_iterations && remaining && problem.stiffen(uv); ++pass) {
            Eigen::VectorXd current = problem.quadratic(false);
            uv = problem.coordinates(current);
            const auto count = problem.defects(uv);
            if (count < remaining) {
                best.swap(current);
                remaining = count;
            }
        }
        if (repair_iterations && distortion_weight > 0) {
            improve(problem, best, repair_iterations, distortion_weight);
        }
        if (problem.needs_rounding()) {
            best = problem.quadratic(true, nullptr, &best);
        }
        return problem.coordinates(best);
    }
}
