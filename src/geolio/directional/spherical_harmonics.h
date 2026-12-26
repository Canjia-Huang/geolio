//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/12/25.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#ifndef GEOLIO_SPHERICAL_HARMONICS_H
#define GEOLIO_SPHERICAL_HARMONICS_H
#include <Eigen/Geometry>

/// Real degree-four spherical harmonics, ordered from m = -4 to 4.
/// Negative orders use sine and positive orders cosine, without Condon-Shortley phase.
/// @par References
/// - Frame representation, Eq. 7. Jin Huang, Yiying Tong, Hongyu Wei and Hujun Bao.
///   "Boundary Aligned Smooth 3D Cross-Frame Field." ACM Transactions on Graphics
///   30(6), Article 143, pp. 1–8, 2011. https://doi.org/10.1145/2024156.2024177
/// - Rotation generators and seeded projection. Nicolas Ray, Dmitry Sokolov and
///   Bruno Lévy. "Practical 3D Frame Field Generation." ACM Transactions on Graphics
///   35(6), Article 233, pp. 1–9, 2016. https://doi.org/10.1145/2980179.2982408
///   See the supplement, Algorithm 4. Here the five seeds are generated analytically
///   and each update is a single axis-angle rotation.
namespace geolio::sh4
{
    /// Real degree-four SH coefficients in order m = -4, ..., 4.
    using Coefficients = Eigen::Matrix<double, 9, 1>;

    /**
     * @brief Evaluates a unit zonal harmonic using the addition theorem.
     * @param[in] n Unit direction on the sphere.
     * @return Real basis values scaled by sqrt(4 pi / 9).
     */
    [[nodiscard]] Coefficients zonal(const Eigen::Vector3d& n);

    /**
     * @brief Encodes an octahedral frame following Huang et al. (2011), Eq. 7.
     * @param[in] R Orthonormal axes stored as columns.
     * @return Coefficients of norm sqrt(12). Divide by sqrt(12) for AlgoHex.
     */
    [[nodiscard]] Coefficients frame(const Eigen::Matrix3d& R);

    /**
     * @brief Differentiates a degree-four harmonic under active rotations.
     * @param[in] q Real coefficients in increasing order.
     * @return Derivatives for world-space x, y and z rotations in radians, by column.
     */
    [[nodiscard]] Eigen::Matrix<double, 9, 3> rotation_jacobian(const Coefficients& q);

    /**
     * @brief Approximates the closest frame by seeded rotation ascent.
     * @param[in] target Finite real coefficients of any scale.
     * @return Representative rotation, or identity for a zero input.
     * @throws std::invalid_argument If any coefficient is nonfinite.
     */
    [[nodiscard]] Eigen::Matrix3d project(const Coefficients& target);
}
#endif // GEOLIO_SPHERICAL_HARMONICS_H
