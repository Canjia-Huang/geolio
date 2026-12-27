#pragma once
#include "cubecover.h"
#include <array>
#include <optional>
#include <vector>

namespace geolio {
    /**
     * @brief Fixed-mesh AlgoHex-style parameterization of prescribed cell gradients.
     *
     * Based on Parametrization3D::parametrize_complete, FrameFittingElement3D and
     * SymmetricDirichletElement3D in https://github.com/cgg-bern/AlgoHex/tree/27cd6e7e8557987f4ae79be6e2de1f92e5da9033
     * See Heng Liu and David Bommes, Locally Meshable Frame Fields, ACM Transactions
     * on Graphics 42(4), Article 112, pp. 1–20, 2023. https://doi.org/10.1145/3592457
     *
     * All inherited solve overloads accept the CubeCover layout and preserve the
     * destination on error. Default mode here is Seamless. Use compute_frames()
     * for SH inputs, not the nine harmonic coefficients. No field generation,
     * topology edits, QGP3D execution or hex extraction. Integer modes use the
     * inherited rounding backend and can produce invalid cells (warning).
     * Inherited energy and RMS always measure the original gradient residual.
     */
    class AlgoHexCubeCover final : public CubeCover {
    public:
        /// Borrow mesh and three-scalar corner output as in CubeCover.
        AlgoHexCubeCover(const GEO::Mesh& mesh, GEO::Attribute<GEO::vec3>& mesh_cc_uvw);

        /// Optional positive target count. When set, replaces scale-based sizing.
        std::optional<GEO::index_t> target_hex_cells;
        /// Maximum quadratic solves including the first, >=1. Upstream default 1.
        GEO::index_t max_stiffening_iters = 1;
        /// Multiply invalid-cell weights by this finite factor >=1 per retry.
        double stiffening_weight = 4.0;
        /// Steps per regularization pass. Zero explicitly disables nonlinear repair.
        GEO::index_t repair_iterations = 30;

        /// Absolute expected angle sum in quarter turns, keyed by unordered vertex pair.
        /// Regular interior edges default to 4. Supply feature/boundary and singular
        /// targets explicitly because matching alone does not determine full winding.
        struct EdgeValence {
            GEO::index_t first, second, quarter_turns;
        };
        std::vector<EdgeValence> edge_valences;

        /// QGP3D interchange in Geogram indexing. Transport the end corner back
        /// across the ordered outgoing cell facets to the start chart. Missing
        /// offsets are unconstrained. Each present component is in integer grid units.
        struct QuantizationPath {
            GEO::index_t start_corner, end_corner;
            std::vector<GEO::index_t> crossed_facets;
            std::array<std::optional<int>,3> offset;
        };
        /// Reserved input, owned by the solver. Nonempty input throws logic_error.
        std::vector<QuantizationPath> quantization_paths;

        /// Optional borrowed scalar cell-facet attributes. Matchings map source UVW
        /// to target UVW (inverse of physical frame transition); both sides required.
        /// Boundary axes are 0..2 or -1 for free as in CubeCover::FacetConstraints.
        /// Keep attributes bound to this mesh through solve(), or reset to nullptr.
        const GEO::Attribute<GEO::index_t>* matchings = nullptr;
        const GEO::Attribute<GEO::signed_index_t>* boundary_axes = nullptr;

    private:
        [[nodiscard]] FacetConstraints facet_constraints() const override { return {matchings,boundary_axes}; }
        [[nodiscard]] bool needs_edge_valences() const noexcept override { return true; }
        void fit(const Problem& problem, std::span<double> result) const override;
    };
}
