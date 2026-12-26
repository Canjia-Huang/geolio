//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/10/3.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#ifndef GEOLIO_CURVATURE_FRAME_FIELD_H
#define GEOLIO_CURVATURE_FRAME_FIELD_H
#include <geogram/mesh/mesh.h>
#include <span>

namespace geolio
{
    /// Principal directions weighted by normal-cycle curvature measures on triangles.
    class CurvatureFrameField {
    public:
        /// Borrow a triangulated surface with facets.connect() adjacency for this object's lifetime.
        explicit CurvatureFrameField(const GEO::Mesh& mesh) : mesh_(mesh) {}

        /// Number of doubles per output, including the surface fallback when there are no cells.
        [[nodiscard]] std::size_t value_count() const;

        /**
         * @brief Write consecutive (U,V,N) triples per facet or tetrahedron in mesh order.
         * U and V carry the maximum and minimum curvature magnitudes and can vanish
         * on flat regions. N is the unit surface normal. Each tetrahedron inherits
         * the frame of the nearest facet by centroid distance.
         * @param[out] frames Caller-owned value_count() doubles. No facets means no writes.
         * @param[out] matrices Optional separate buffer of the same size for row-major
         * symmetric unit-determinant metrics computed with the unscaled magnitudes.
         * @param[in] max_aspect Maximum in-plane weight ratio. Values <= 1 give identity.
         * @throws std::invalid_argument Invalid settings, topology or missing required output.
         */
        void compute(double* frames, double* matrices = nullptr, double max_aspect = 1.0) const;

        /**
         * @brief Convert external (U,V,N) frames to row-major metrics using U and V lengths.
         * Both spans must contain 9 doubles per facet or, in volumetric mode, per cell.
         * Surface normals come from the mesh. Cell normals come from the supplied frames.
         * @throws std::invalid_argument Mismatched sizes or nonfinite aspect ratio.
         */
        void compute_anisotropy_matrices(
            std::span<const double> frames, double max_aspect, std::span<double> matrices) const;

        /// Extrapolate to tetrahedra. Without cells, compute() falls back to facets.
        bool volumetric = false;
        /// Positive values normalize the largest published magnitude. Zero keeps raw measures.
        double autoscale = 0.0;

    private:
        const GEO::Mesh& mesh_;
    };
}
#endif // GEOLIO_CURVATURE_FRAME_FIELD_H
