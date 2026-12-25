//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/12/25.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#include "spherical_harmonics.h"
#include <stdexcept>
#include <geolio/common/log.h>
#include <cassert>
#include <array>
#include <geogram/basic/numeric.h>
#include <cmath>
#include <numbers>

namespace geolio::sh4
{

    Eigen::Matrix<double, 9, 1> zonal(const Eigen::Vector3d& n) {
        assert(std::abs(n.squaredNorm() - 1.) < 1e-8);

        // Real addition theorem: zonal(a).dot(zonal(b)) = P4(a.dot(b)).
        const double x = n.x(), y = n.y(), z = n.z();
        const double a = x * x - y * y, b = 2 * x * y, t = z * z;
        const double c1 = std::sqrt(10.) / 4 * z * (7 * t - 3);
        const double c2 = std::sqrt(5.) / 4 * (7 * t - 1);
        const double c3 = std::sqrt(70.) / 4 * z;
        const double c4 = std::sqrt(35.) / 8;
        Eigen::Matrix<double, 9, 1> q;
        q << c4 * 2 * a * b, c3 * (a * y + b * x), c2 * b, c1 * y, (35 * t * t - 30 * t + 3) / 8, c1 * x,
            c2 * a, c3 * (a * x - b * y), c4 * (a * a - b * b);
        return q;
    }

    Eigen::Matrix<double, 9, 1> frame(const Eigen::Matrix3d& R) {
        // P4(1) + 2 P4(0) = 7/4. Summation removes all signed permutations.
        return (4 / std::sqrt(7.)) * (zonal(R.col(0)) + zonal(R.col(1)) + zonal(R.col(2)));
    }

    Eigen::Matrix<double, 9, 3> rotation_jacobian(const Eigen::Matrix<double, 9, 1>& q) {
        // Real angular momentum ladder, with [Ey, Ez] = Ex.
        const auto dz = [](const Eigen::Matrix<double, 9, 1>& v) {
            Eigen::Matrix<double, 9, 1> w;
            // Signed harmonic orders make the z generator change sign at m = 0.
            for (int i = 0; i < 9; ++i)
                w[i] = (4 - i) * v[8 - i];
            return w;
        };
        const auto dy = [](const Eigen::Matrix<double, 9, 1>& v) {
            Eigen::Matrix<double, 9, 1> w = Eigen::Matrix<double, 9, 1>::Zero();
            for (GEO::index_t m = 0; m < 4; ++m) {
                const double k = m == 0 ? std::sqrt(10.) : .5 * std::sqrt(20. - m * (m + 1));
                w[5 + m] += k * v[4 + m];
                w[4 + m] -= k * v[5 + m];
                if (m > 0) {
                    w[3 - m] += k * v[4 - m];
                    w[4 - m] -= k * v[3 - m];
                }
            }
            return w;
        };
        Eigen::Matrix<double, 9, 3> J;
        J.col(1) = dy(q);
        J.col(2) = dz(q);
        J.col(0) = dy(J.col(2)) - dz(J.col(1));
        return J;
    }

    Eigen::Matrix3d project(const Eigen::Matrix<double, 9, 1>& target) {
        if (!target.allFinite()) {
            LOG::ERROR("Non-finite SH coefficients");
            throw std::invalid_argument("Non-finite SH coefficients");
        }

        const double norm = target.cwiseAbs().maxCoeff();
        if (norm == 0)
            return Eigen::Matrix3d::Identity();
        const Eigen::Matrix<double, 9, 1> unit = (target / norm).normalized();

        static const auto seeds = [] {
            std::array<Eigen::Matrix3d, 5> rotations;
            rotations[0].setIdentity();
            for (GEO::index_t i = 1; i <= 4; ++i) {
                Eigen::Vector3d axis;
                if (i == 4)
                    axis = Eigen::Vector3d(1, 1, 0).normalized();
                else
                    axis = Eigen::Vector3d::Unit(i - 1);
                rotations[i] = Eigen::AngleAxisd(std::numbers::pi / 4, axis);
            }
            return rotations;
        }();

        Eigen::Matrix3d best = seeds[0];
        double score = -4;
        for (const auto& R : seeds) {
            const double value = unit.dot(frame(R));
            if (value > score) {
                score = value;
                best = R;
            }
        }

        // Maximize the dot product on SO(3). For a legal target the local
        // negative Hessian is (80 / sqrt(12)) I at the optimum.
        constexpr GEO::index_t max_projection_iterations = 64;
        for (GEO::index_t i = 0; i < max_projection_iterations; ++i) {
            const Eigen::Vector3d step =
                (std::sqrt(12.) / 80) * (rotation_jacobian(frame(best)).transpose() * unit);
            const double angle = step.norm();
            if (angle < 1e-12)
                break;
            best = Eigen::AngleAxisd(angle, step / angle) * best;
        }
        return best;
    }
}
