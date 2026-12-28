#pragma once

#include "miq.h"

namespace geolio
{
    /**
     * @brief Surface MIQ with continuous symmetric Dirichlet optimization.
     *
     * Adapts the repair stage of Geolio's AlgoHexCubeCover, based on AlgoHex
     * 27cd6e7e8557987f4ae79be6e2de1f92e5da9033, to oriented triangle charts.
     * Heng Liu and David Bommes, "Locally Meshable Frame Fields", ACM Transactions
     * on Graphics 42(4), Article 112, pp. 1–20, 2023. https://doi.org/10.1145/3592457
     *
     * This surface variant retains MIQ frame fitting and uses constrained descent
     * on dimensionless 2D Jacobians before integer fitting. At boundary corners
     * it minimizes length-weighted alignment loss when changing an automatic
     * axis. Sub-grid corner edges can continue onto a neighboring boundary
     * edge to avoid rounding both endpoints to the same grid point.
     * Incompatible local hard constraints throw before publishing UVs.
     * The final integer fit can reintroduce defects. Remaining nonpositive
     * areas produce a warning. No injectivity or global overlap guarantee.
     */
    class OptimizedMIQ final : public MixedIntegerQuadrangulation {
    public:
        using MixedIntegerQuadrangulation::MixedIntegerQuadrangulation;

        /// Maximum continuous nonlinear steps in total. Zero skips this stage.
        int repair_iterations = 30;
        /// Dimensionless symmetric Dirichlet weight. Zero disables nonlinear optimization.
        double distortion_weight = 0.1;

    private:
        /// Fit continuously, retain the best candidate and round once if required.
        [[nodiscard]] Eigen::MatrixXd fit(miq::detail::Problem& problem) const override;
    };
}
