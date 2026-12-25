//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/12/25.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#ifndef GEOLIO_SH_CROSS_FRAME_FIELD_H
#define GEOLIO_SH_CROSS_FRAME_FIELD_H
#include <geogram/mesh/mesh.h>

#include <vector>

namespace geolio
{
    /// @brief Boundary-aligned smooth 3D cross frames (Huang et al., 2011).
    class SphericalHarmonicsCrossFrameField {
    public:
        /// @param[in] mesh Borrowed tetrahedral mesh. It must outlive this object.
        explicit SphericalHarmonicsCrossFrameField(const GEO::Mesh& mesh) : mesh_(mesh) {}

        /**
         * @brief Solves on face barycenters and projects the mean at each cell center.
         * @param[out] coefficients Preallocated buffer of exactly 9 * mesh.cells.nb() doubles.
         *         Coefficients are written in cell order, m = -4,...,4.
         *         Each block has norm sqrt(12) and contains real SH coefficients,
         *         not a rotation matrix. Empty inputs yield empty output.
         * @pre Initialize Geogram first. Cell adjacency and surface facets are optional.
         * @warning The Geogram L-BFGS backend uses global callbacks. Serialize solves.
         * @throws std::invalid_argument On invalid mesh geometry or settings.
         * @throws std::runtime_error On a failed linear solve or nonfinite iterate.
         * @throws std::length_error If the problem exceeds the optimizer index range.
         */
        void compute(std::vector<double>& coefficients) const;

        /**
         * @brief Writes the same field directly into a caller-owned cell attribute.
         * @param[out] coefficients Bound nine-component double attribute, one tuple per cell.
         * @throws std::invalid_argument On an invalid attribute binding or dimension.
         * @see compute(std::vector<double>&)
         */
        void compute(GEO::Attribute<double>& coefficients) const;

        /// Positive alignment weight for the relaxed linear initialization.
        double initial_weight = 0.01;

        /// Nonnegative alignment weight for nonlinear smoothing (Eq. 14).
        double alignment_weight = 1000.;

        /// Maximum HLBFGS steps. Zero returns the projected initialization.
        GEO::index_t max_iterations = 1000;

    protected:
        const GEO::Mesh& mesh_;

    private:
        /// @brief Writes nine consecutive coefficients per cell into validated storage.
        void compute_impl(double* coefficients) const;
    };
}

#endif // GEOLIO_SH_CROSS_FRAME_FIELD_H
