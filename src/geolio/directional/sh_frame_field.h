//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/12/25.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#ifndef GEOLIO_SH_FRAME_FIELD_H
#define GEOLIO_SH_FRAME_FIELD_H
#include "sh_frame_field_base.h"

namespace geolio
{
    /**
     * @brief Boundary-aligned smooth 3D cross-frame field (Huang et al., 2011).
     * @par References
     * - FaceBased follows Jin Huang, Yiying Tong, Hongyu Wei and Hujun Bao.
     *   "Boundary Aligned Smooth 3D Cross-Frame Field." ACM Transactions on Graphics
     *   30(6), Article 143, pp. 1–8, 2011. https://doi.org/10.1145/2024156.2024177
     * - CellBased adapts the cell layout of Jiong Chen's software release
     *   "3D Cross Field Generation by Jiong CHEN" (README dated 19 July 2017).
     *   http://www.cad.zju.edu.cn/home/hj/11/SH-cross-frame-1607-JiongCHEN.7z
     *   Both modes use geolio's SH projection and rotation-increment optimization.
     */
    class SphericalHarmonicsFrameField : public SHFrameFieldBase {
    public:
        using SHFrameFieldBase::SHFrameFieldBase;

        /**
         * @brief Computes one boundary-aligned frame per tetrahedron.
         * @param[out] coefficients Caller-owned contiguous buffer of at least 9 * mesh.cells.nb() doubles.
         *         Coefficients are written in cell order, m = -4,...,4.
         *         Each block has norm sqrt(12) and contains real SH coefficients,
         *         not a rotation matrix. For an empty mesh, nullptr is allowed.
         * @pre Initialize Geogram first. Supply consistently oriented tetrahedra with
         *      current cell adjacency (mesh.cells.connect()). Surface facets are optional.
         * @details FaceBased projects the mean of four face values at the cell center.
         *          CellBased returns the optimized cell value directly. Interior pairs
         *          use the sum of cell volumes divided by squared centroid distance,
         *          normalized to unit total weight. Every boundary triangle contributes
         *          a separate area-weighted constraint to its incident cell.
         *          Pass vector.data() or a bound nine-component cell attribute via data().
         *          The caller guarantees capacity. The pointer is never retained.
         * @warning The Geogram L-BFGS backend uses global callbacks. Serialize solves.
         * @throws std::invalid_argument On a null output for a nonempty mesh, invalid geometry or settings.
         * @throws std::runtime_error On a failed linear solve or nonfinite iterate.
         * @throws std::length_error If the problem exceeds the optimizer index range.
         */
        void compute(double* coefficients) const override;

        /// @brief Location of the unknowns and corresponding smoothness operator.
        enum class Discretization {
            FaceBased, ///< Shared face barycenters and Crouzeix-Raviart gradients (Huang et al.).
            CellBased  ///< One frame per tetrahedron and weighted neighbor differences (Jiong Chen).
        };

        /// Switching discretization leaves both user-specified weights unchanged.
        Discretization discretization = Discretization::FaceBased;

        /// Positive alignment weight for the relaxed linear initialization.
        double initial_weight = 0.01;

        /// Nonnegative alignment weight for nonlinear smoothing (Eq. 14).
        double alignment_weight = 1000.;

        /// Maximum HLBFGS steps. Zero returns the projected initialization.
        GEO::index_t max_iterations = 1000;
    };
}

#endif // GEOLIO_SH_FRAME_FIELD_H
