//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/12/24.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#ifndef GEOLIO_CUBECOVER_H
#define GEOLIO_CUBECOVER_H
#include <span>
#include <geogram/mesh/mesh.h>

namespace geolio
{
    /**
     * @brief Computes a piecewise affine UVW parameterization of a tetrahedral mesh.
     *
     * M. Nieser, U. Reitebuch and K. Polthier, *CubeCover – Parameterization of
     * 3D Volumes*, Computer Graphics Forum 30(5), 1397–1406, 2011, Sections 3.1–3.2.
     * https://doi.org/10.1111/j.1467-8659.2011.02014.x
     *
     * The fit uses the 24 proper cube rotations. Sparse substitution eliminates
     * the equalities in Eq. (10) before an LDLT solve. Integer rounding is
     * heuristic and may collapse or invert cells. Hex extraction is separate.
     *
     * Each tetrahedron has a local chart. Across an interior face, neighboring charts
     * differ by a cube rotation and a constant translation. A geometric vertex can
     * therefore have different UVW coordinates in different cells.
     *
     * Solves read the instance settings and write to the caller-owned UVW attribute.
     * Calls sharing the same output must be serialized.
     * If validation or the numerical solve fails, the previous output is preserved.
     * @warning The solve does not check for flips or collapse. Before extracting a mesh,
     *          check the output with is_locally_injective().
     */
    class CubeCover {
    public:
        /**
         * @brief Binds the input mesh and the destination of subsequent solves.
         * @param[in] mesh Nonempty 3D tetrahedral mesh. Face adjacency is reconstructed
         *                from vertex indices, so precomputed cell adjacency is optional.
         * @param[out] mesh_cc_uvw Bound GEO::Attribute<GEO::vec3> on @p mesh cell corners.
         *                         Corner c stores its UVW triple at mesh_cc_uvw[c].
         * @pre Both arguments must outlive this instance. Keep the attribute bound to
         *      the same mesh throughout its lifetime.
         * @throws std::invalid_argument For an invalid domain or output binding.
         */
        CubeCover(const GEO::Mesh& mesh, GEO::Attribute<GEO::vec3>& mesh_cc_uvw);

        /// Allows derived integrators to release their own mesh attributes.
        virtual ~CubeCover() = default;

        /// Each solver borrows its domain and output and has a unique lifetime.
        CubeCover(const CubeCover&) = delete;
        CubeCover& operator=(const CubeCover&) = delete;
        CubeCover(CubeCover&&) = delete;
        CubeCover& operator=(CubeCover&&) = delete;

        /**
         * @brief Fits the UVW gradients to a prescribed frame field.
         * @param[in] frames Exactly nine doubles per tetrahedron in cell order. Each block
         *                   contains the XYZ components of the U, V and W gradients as
         *                   consecutive rows of a finite matrix with positive determinant.
         * @throws std::invalid_argument If the mesh, field, output binding, settings or
         *         matching topology fail validation.
         * @throws std::runtime_error If the reduced solve fails, a result is nonfinite
         *         or a checked constraint residual exceeds 1e-7.
         *
         * SphericalHarmonicsFrameField::compute_frames() can supply these rows.
         * Its CellBased mode adapts Jiong Chen's 3D Cross Field Generation
         * (README dated 19 July 2017). Software download:
         * http://www.cad.zju.edu.cn/home/hj/11/SH-cross-frame-1607-JiongCHEN.7z
         *
         * The continuous stage minimizes the volume-weighted squared gradient error.
         * The selected @ref mode determines which independent variables are rounded
         * before refitting the remaining coordinates. Seamless skips rounding unless
         * @ref align_singular_edges requests integer coordinates on singular edges.
         */
        void solve(std::span<const double> frames) const;

        /**
         * @brief Fits a frame field stored as a Geogram cell attribute.
         * @param[in] frames Nine-component attribute on this mesh’s cells, one row-major frame per cell.
         * @throws std::invalid_argument If the attribute or parameterization inputs are invalid.
         * @throws std::runtime_error If the solve or residual checks fail.
         * @see solve(std::span<const double>)
         */
        void solve(const GEO::Attribute<double>& frames) const;

        /**
         * @brief Derives frames from a coarse hexahedral mesh and fits the UVW map.
         * @param[in] meta_mesh Nonempty 3D hexahedral mesh covering every tetrahedron barycenter.
         * @throws std::invalid_argument If the inputs are invalid, a barycenter cannot be
         *         mapped to a valid hex chart or the chart rotations are incompatible.
         * @throws std::runtime_error If the solve or residual checks fail.
         *
         * At each barycenter, use the inverse Jacobian of the first valid trilinear
         * hex map. Derived classes may prescribe rotations. Inferred rotations are
         * local to this call and do not change the instance settings.
         */
        void solve(const GEO::Mesh& meta_mesh) const;

        /**
         * @name On-demand quality checks
         * Read the current UVW attribute without solving or caching results.
         * Energy and RMS use the current @ref scale and the supplied target field.
         * @{
         */
        /**
         * @brief Tests element-wise orientation and nondegeneracy of a UVW map.
         * @return True if every physical-to-UVW Jacobian has positive determinant.
         * @note Stops at the first nonpositive determinant. This does not check
         *       transitions, vertex links or global self-intersections.
         * @throws std::invalid_argument For malformed data or a degenerate domain cell.
         * @throws std::overflow_error If the computed metric is not finite.
         */
        [[nodiscard]] bool is_locally_injective() const;

        /**
         * @brief Computes the smallest signed Jacobian determinant of a UVW map.
         * @return Minimum ratio of signed UVW to physical tetrahedron volume.
         * @throws std::invalid_argument For malformed data or a degenerate domain cell.
         * @throws std::overflow_error If the computed metric is not finite.
         */
        [[nodiscard]] double min_jacobian_determinant() const;

        /**
         * @brief Counts orientation reversals in a tetrahedral UVW map.
         * @param[in] include_flat Also count zero determinants when true.
         * @return Number of negative determinants, optionally including collapsed cells.
         * @throws std::invalid_argument For malformed data or a degenerate domain cell.
         * @throws std::overflow_error If the computed metric is not finite.
         */
        [[nodiscard]] GEO::index_t count_flipped_tets(bool include_flat = false) const;

        /**
         * @brief Integrates squared gradient error over the physical domain.
         * @param[in] frames Nine doubles per cell, with target U, V and W gradients as rows.
         * @return Sum of cell volumes times the squared Frobenius norm of J - scale*F.
         * @throws std::invalid_argument For malformed data or a degenerate domain cell.
         * @throws std::overflow_error If the computed metric is not finite.
         */
        [[nodiscard]] double parametrization_energy(std::span<const double> frames) const;

        /// @overload
        /// @param[in] frames Nine-component cell attribute as accepted by solve().
        [[nodiscard]] double parametrization_energy(const GEO::Attribute<double>& frames) const;

        /**
         * @brief Computes volume-weighted RMS gradient error.
         * @param[in] frames Nine doubles per cell as in parametrization_energy().
         * @return The value sqrt(energy / total physical volume).
         * @throws std::invalid_argument For malformed data or a degenerate domain cell.
         * @throws std::overflow_error If the computed metric is not finite.
         */
        [[nodiscard]] double parametrization_rms_error(std::span<const double> frames) const;

        /// @overload
        /// @param[in] frames Nine-component cell attribute as accepted by solve().
        [[nodiscard]] double parametrization_rms_error(const GEO::Attribute<double>& frames) const;
        /// @}

        /// Positive gradient multiplier, default 1. Unit frames give grid spacing 1/scale in mesh units.
        double scale = 1.0;
        /**
         * @brief Nested constraints from Fig. 2 of H. Brückler, D. Bommes and
         * M. Campen, *Volume Parametrization Quantization for Hexahedral Meshing*,
         * ACM Transactions on Graphics 41(4), Article 60, 2022.
         * https://doi.org/10.1145/3528223.3530123
         *
         * These modes specify target constraints only. The quantization
         * algorithm of Brückler et al. is separate from this solver.
         * All modes use the 24 orientation-preserving cube rotations.
         */
        enum class Mode {
            Seamless,         ///< Real-valued translations (Definition 2).
            GridAutomorphism, ///< Integer translations only (Equation 3).
            IntegerGridMap    ///< Also snap boundaries and singularities (Equations 4–5).
        };

        /// Target constraints, independent of element-wise validity.
        Mode mode = Mode::IntegerGridMap;

        /// Mixed-integer strategy for independent variables after constraint elimination.
        enum class IntegerSolver {
            EigenDirectRounding, ///< Round simultaneously and refit the continuous variables.
#if defined(GEOLIO_ENABLE_COMISO) && GEOLIO_ENABLE_COMISO
            CoMISo, ///< Greedy multiple rounding with intermediate continuous updates.
#endif
        };

        /// Defaults to CoMISo when enabled by CMake, otherwise EigenDirectRounding.
        /// Ignored when there are no independent integer variables.
#if defined(GEOLIO_ENABLE_COMISO) && GEOLIO_ENABLE_COMISO
        IntegerSolver integer_solver = IntegerSolver::CoMISo;
#else
        IntegerSolver integer_solver = IntegerSolver::EigenDirectRounding;
#endif

        /// Also enforce constant boundary coordinates in the first two modes.
        /// These coordinates may be fractional. IntegerGridMap always aligns the boundary.
        bool align_boundary = false;

        /// Snap each interior singular edge to an integer grid line (Eq. 5).
        /// Holonomy already fixes its direction. Only the two transverse UVW
        /// coordinates are snapped, leaving the axial coordinate free. This
        /// does not require integer face translations in Seamless mode.
        /// IntegerGridMap always snaps singular edges regardless of this flag.
        bool align_singular_edges = false;

    protected:
        /// Read-only overrides indexed by mesh.cells.facet(cell, local_facet).
        struct FacetConstraints {
            /// Directed cube rotations. Null selects frame or meta-mesh matching.
            const GEO::Attribute<GEO::index_t>* matchings = nullptr;
            /// Boundary axes 0..2 or -1 for free. Null selects the nearest normal.
            const GEO::Attribute<GEO::signed_index_t>* boundary_axes = nullptr;
        };

        /**
         * @brief Lets field-specific subclasses supply discrete constraints.
         * @return Scalar attributes on this mesh’s cell facets, borrowed throughout this solve.
         *         The default implementation infers both from the input.
         */
        [[nodiscard]] virtual FacetConstraints facet_constraints() const { return {}; }

        struct Problem;

        /// Solve in reduced coordinates. Write the full corner and gap vector to result.
        /// The caller checks equality and integer residuals before publishing UVW.
        virtual void fit(const Problem& problem, std::span<double> result) const;

        /// Request the regular edge list only when a variant checks edge angles.
        [[nodiscard]] virtual bool needs_edge_valences() const noexcept { return false; }

        /// Borrowed tetrahedral domain.
        const GEO::Mesh& mesh_;

    private:
        /// Checks the cell attribute layout and borrows its contiguous frame data.
        [[nodiscard]] std::span<const double> frame_data(const GEO::Attribute<double>& frames) const;

        /**
         * @brief Assembles the common constrained gradient fit.
         * @param[in] frames Row-major gradient triples in tetrahedron order.
         * @param[in] meta Optional guide mesh for matching neighboring charts.
         * @param[in] owner Containing hex per tet when a guide mesh is present.
         */
        void solve_impl(
            std::span<const double> frames,
            const GEO::Mesh* meta,
            std::span<const GEO::index_t> owner
        ) const;

        /// Borrowed destination for local chart coordinates.
        GEO::Attribute<GEO::vec3>& mesh_cc_uvw_;
    };
}

#endif //GEOLIO_CUBECOVER_H