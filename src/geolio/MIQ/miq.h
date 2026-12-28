//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/9/19.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#ifndef GEOLIO_MIQ_H
#define GEOLIO_MIQ_H
#include <Eigen/Core>
#include <optional>
#include <vector>
#include <geogram/mesh/mesh.h>

namespace geolio::miq
{
    /// Rows are XYZ gradients of the three barycentric coordinates on the original face.
    struct TriangleGradient {
        Eigen::Matrix3d basis;
        double double_area;
    };

    /// Compute the linear finite element basis once, independently of cut indices.
    [[nodiscard]] TriangleGradient gradient(const GEO::Mesh& mesh, GEO::index_t face);
}

namespace geolio
{
    /**
     * @brief Computes a mixed-integer quadrangulation of a triangle mesh.
     *
     * @details David Bommes, Henrik Zimmer, and Leif Kobbelt, "Mixed-Integer Quadrangulation",
     *          ACM Transactions on Graphics 28(3), Article 77, 2009.
     *          https://doi.org/10.1145/1531326.1531383
     *          The CoMISo backend runs two steps:
     *            1. a 4-RoSy cross field is either given, or computed with nrosy
     *               and aligned with the hard features (`initialize_cross_field`);
     *            2. the parametrization is solved on the mesh cut along the
     *               field's singularities, with one translation pair per seam chain
     *               (`compute`).
     *          Solver settings are public members.
     *
     * @note The object refers to the mesh and to the UV attribute it was built
     *       with; both must outlive it. Geometry is read directly from the mesh. The
     *       geometry and topology must remain fixed for the solver lifetime.
     */
    class MixedIntegerQuadrangulation {
    public:
        /**
         * @brief Binds the computation to a mesh and to its per-corner UV attribute.
         *
         * @details Uses the existing facet adjacency and caches the bounding-box diagonal. Planar
         *          points are read with z = 0. No mesh attributes are created.
         *
         * @param[in] mesh Nonempty, consistently oriented triangle manifold to parameterize. Its facets must already be
         *            simplices with current facets.connect() adjacency and double-precision 2D or 3D vertices.
         * @param[out] mesh_fc_uv Caller-owned UV attribute in facet corner order that receives
         *            the result of `compute`.
         * @throws std::invalid_argument For unsupported input dimensions, sizes or UV binding.
         * @pre `mesh_fc_uv` is bound, has dimension 2 and one entry per facet corner.
         */
        MixedIntegerQuadrangulation(
            const GEO::Mesh& mesh,
            GEO::Attribute<double>& mesh_fc_uv);

        /**
         * @brief Adds every open boundary edge of the mesh to `hard_features`.
         *
         * @details An open boundary is a natural cut for MIQ, so no seam constraint is
         *          needed along it; but nothing constrains it either, and a free
         *          boundary edge would only follow the Poisson energy, ending at
         *          arbitrary real coordinates. Handing the boundary edges to MIQ as
         *          hard features snaps each of them to an integer grid line: the
         *          boundary becomes a staircase of grid lines and each boundary vertex
         *          gets at least one integer coordinate, which is what quad extraction
         *          needs to stop exactly at the border.
         *
         *          The edges added are the ones whose adjacent facet is
         *          `GEO::NO_FACET`, encoded as `{facet, local edge}` pairs like any
         *          other hard feature. The method only appends: it neither removes
         *          duplicates (calling it twice, or listing the same edge in
         *          `hard_features`, duplicates the constraint) nor touches
         *          `hard_features` otherwise. Meshes without boundary are unaffected.
         *
         * @pre Facet adjacency must be connected.
         * @note Call it before `compute()`. A cross field that was already
         *       initialized is not recomputed from the new hard features.
         */
        void set_snap_boundary();

        /**
         * @brief Sets the cross field, either from a given field or from nrosy.
         *
         * @details Fills `PD1_`/`PD2_` (one frame per facet) in one of two ways:
         *          the given field is used when both @p vectors_nb_per_facet is
         *          positive and @p crosses is not null; otherwise a smooth 4-RoSy field
         *          is computed with nrosy. In that case every hard feature becomes a
         *          hard constraint whose representative direction is the 3D direction
         *          of the feature edge, so the field follows sharp features and the
         *          boundary snapped by `set_snap_boundary()`. When `hard_features` is
         *          empty, a single hard constraint on facet 0 is kept to fix the
         *          global rotation of the field, which the energy leaves undetermined
         *          (without it the system is singular and the solution arbitrary).
         *
         *          For a single vector per facet (and for the field computed by nrosy)
         *          `PD2_` is derived as the in-plane direction orthogonal to `PD1_`;
         *          for two or more vectors per facet it is the second input vector.
         *          Usually called by `compute()` when no field has been set yet.
         *
         * @param[in] vectors_nb_per_facet Number of 3D vectors stored per facet in
         *            @p crosses, i.e. the stride is `3 * vectors_nb_per_facet` doubles.
         *            `1` means one direction per facet and the second one is derived
         *            orthogonally; `>= 2` means the first two vectors of each facet are
         *            used as PD1 and PD2. `0` (the default) always computes the field
         *            with nrosy, whatever @p crosses holds.
         * @param[in] crosses Flattened cross field, `3 * vectors_nb_per_facet` doubles per
         *            facet, facet after facet: `crosses[3*N*f + 0..2]` is the first
         *            vector of facet f and (for N >= 2) `crosses[3*N*f + 3..5]` the
         *            second one. Not owned and not kept: its content is copied into
         *            `PD1_`/`PD2_`. Must contain `3 * vectors_nb_per_facet *
         *            mesh.facets.nb()` values when used. May be null.
         * @pre The mesh facets are triangles (see the constructor).
         */
        void initialize_cross_field(
            const GEO::index_t vectors_nb_per_facet = 0,
            const double* crosses = nullptr);

        /**
         * @brief Solves the selected parametrization and writes the UV attribute.
         *
         * @details Computes the cross field first when none has been initialized yet
         *          (`initialize_cross_field` is then called without arguments), then runs
         *          the cut-mesh parameterization with the members of this class as
         *          parameters and `hard_features` as hard constraints. Finally the
         *          resulting per-corner UV coordinates, indexed through the cut topology
         *          returned by MIQ, are copied into the bound `mesh_fc_uv` attribute so
         *          that every facet corner holds its own (u, v) pair.
         *
         * @note The call can be repeated: the previous UV is overwritten while an
         *       already initialized cross field is reused. Changing `hard_features`
         *       between two calls therefore only affects the parametrization, not the
         *       cross field, unless `initialize_cross_field` is called explicitly again.
         * @pre A cross field is set, either by `initialize_cross_field` or by this call.
         * @pre The mesh and its UV attribute satisfy the constructor preconditions.
         */
        void compute();

        /**
         * @brief Surface analogues of the CubeCover constraints in Fig. 2 of
         * H. Brückler, D. Bommes and M. Campen, "Volume Parametrization Quantization
         * for Hexahedral Meshing", ACM Transactions on Graphics 41(4), Article 60,
         * 2022. https://doi.org/10.1145/3528223.3530123
         *
         * Use quarter turns in the UV plane. These are constraints on transitions,
         * boundaries and singularities, not a guarantee of injectivity or quad quality.
         */
        enum class Mode {
            Seamless,         ///< Real-valued seam translations.
            GridAutomorphism, ///< Integer seam translations.
            IntegerGridMap    ///< Also snap boundary lines and interior singular vertices.
        };

        /// Unset by default to preserve DoRound and SingularityRound for existing callers.
        /// An explicit mode overrides both switches. Changing modes reuses the field
        /// and never appends boundary edges to hard_features.
        std::optional<Mode> mode;

        /// Keep one UV coordinate constant per boundary edge, possibly fractional.
        /// IntegerGridMap always enforces an integer constant. Unlike set_snap_boundary(),
        /// this affects only the UV solve, leaving the N-RoSy constraints unchanged.
        bool align_boundary = false;

        /// Snap both coordinates of interior singular vertices in explicit modes.
        /// IntegerGridMap always does so.
        bool align_singular_vertices = false;

        /// Global gradient scale controlling the resulting quad resolution: larger
        /// values mean finer quads (the gradient is divided by the mesh's bounding-box
        /// diagonal by the backend).
        double scale = 30.0;
        /// Compatibility setting. The original implementation caps each
        /// stiffening increment at 5 regardless of this value.
        double stiffness = 5.0;
        /// Whether all integer variables are rounded greedily at once: faster, lower
        /// quality than the local rounding controlled by local_iter.
        bool direct_round = false;
        /// Number of stiffness iterations (0 disables the stiffening stages).
        int iter = 5;
        /// Number of local iterations of the mixed-integer rounding.
        int local_iter = 5;
        /// Without an explicit mode, round translations and round_vertices.
        bool DoRound = true;
        /// Without an explicit mode, snap interior singular vertices.
        bool SingularityRound = true;
        /// Indices of additional mesh vertices whose UV position is snapped to integer
        /// coordinates in all explicit modes, including Seamless.
        std::vector<int> round_vertices = std::vector<int>();
        /// Hard features to snap to integer grid lines in every mode, as (facet, local edge) pairs:
        /// entry `{f, lv}` denotes the edge from corner `lv` to corner `(lv + 1) % 3` of
        /// facet `f`. Used both as MIQ hard constraints and as alignment constraints of
        /// the cross field computed by `initialize_cross_field`. Entries must have
        /// exactly two values.
        std::vector<std::vector<int>> hard_features = std::vector<std::vector<int>>();

        /**
         * @brief Returns the cross field this object holds.
         *
         * @details One entry per facet: the two frame vectors PD1 and PD2 as six
         *          consecutive doubles, `{PD1.x, PD1.y, PD1.z, PD2.x, PD2.y, PD2.z}`,
         *          facet after facet (the layout `miq` expects, see
         *          `initialize_cross_field`). This is the field used by the last
         *          parametrization, whether it was given or computed.
         *
         * @param[out] crosses Resized to `6 * mesh.facets.nb()` and filled with the
         *            field. Its previous content is discarded.
         * @pre A cross field has been initialized or computed; before that `PD1_` and
         *      `PD2_` are empty and the call must not be made.
         */
        void get_cross_field(std::vector<double>& crosses);

    protected:
        const GEO::Mesh& mesh_;
        GEO::Attribute<double>& mesh_fc_uv_;
        Eigen::MatrixXd PD1_, PD2_;

    private:
        double diagonal_;

        /// Validate caller-supplied face and local edge indices before solver access.
        void validate_features() const;
    };
}

#endif //GEOLIO_MIQ_H
