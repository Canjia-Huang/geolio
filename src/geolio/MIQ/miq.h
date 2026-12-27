//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/9/19.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#ifndef GEOLIO_MIQ_H
#define GEOLIO_MIQ_H
#include <Eigen/Core>
#include <vector>
#include <geogram/mesh/mesh.h>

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
     *               field's singularities, with one integer variable per cut
     *               (`compute`).
     *          The parameters of both steps are public members: the ones of the
     *          second step mirror the arguments of `geolio::miq::miq`.
     *
     * @note The object refers to the mesh and to the UV attribute it was built
     *       with; both must outlive it. The geometry is copied once by the
     *       constructor, so the mesh topology must not change afterwards.
     */
    class MixedIntegerQuadrangulation {
    public:
        /**
         * @brief Binds the computation to a mesh and to its per-corner UV attribute.
         *
         * @details Copies the vertex positions (2D points are padded with z = 0) and
         *          the facet vertex indices into the Eigen matrices used by the MIQ
         *          backend. Nothing is solved here: call `initialize_cross_field` (or
         *          let `compute` do it) and `compute` afterwards.
         *
         * @param[in] mesh Nonempty, consistently oriented triangle manifold to parameterize. Its facets must already be
         *            simplices and its vertices 2D or 3D.
         * @param[out] mesh_fc_uv UV attribute on the mesh facet corners that receives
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
         * @brief Solves the integer-grid parametrization and writes the UV attribute.
         *
         * @details Computes the cross field first when none has been initialized yet
         *          (`initialize_cross_field` is then called without arguments), then runs
         *          `geolio::miq::miq` with the members of this class as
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

        /// Global gradient scale controlling the resulting quad resolution: larger
        /// values mean finer quads (the gradient is divided by the mesh's bounding-box
        /// diagonal by the backend).
        double scale = 30.0;
        /// Weight applied during the stiffness iterations that repair flipped facets.
        double stiffness = 5.0;
        /// Whether all integer variables are rounded greedily at once: faster, lower
        /// quality than the local rounding controlled by local_iter.
        bool direct_round = false;
        /// Number of stiffness iterations (0 disables the stiffening stages).
        int iter = 5;
        /// Number of local iterations of the mixed-integer rounding.
        int local_iter = 5;
        /// Whether the integer rounding is enabled (false is useful for debugging only).
        bool DoRound = true;
        /// Whether cones (singular vertices) are additionally rounded to integer
        /// coordinates.
        bool SingularityRound = true;
        /// Indices of additional mesh vertices whose UV position is snapped to integer
        /// coordinates.
        std::vector<int> round_vertices = std::vector<int>();
        /// Hard features to snap to integer grid lines, as (facet, local edge) pairs:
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
        /**
         * @brief Copies the mesh geometry and topology into the Eigen matrices.
         *
         * @details `V_` receives the vertex positions, with z = 0 added for 2D meshes
         *          (MIQ works in 3D); `F_` receives the three vertex indices of every
         *          facet in local corner order. Called once by the constructor, since
         *          the mesh topology is not expected to change afterwards.
         *
         * @pre The mesh vertices are 2D or 3D.
         */
        void initialize_mesh_vectors();

        const GEO::Mesh& mesh_;
        GEO::Attribute<double>& mesh_fc_uv_;

        Eigen::MatrixXd V_;
        Eigen::MatrixXi F_;
        Eigen::MatrixXd PD1_, PD2_;

    private:
        /// Validate caller-supplied face and local edge indices before solver access.
        void validate_features() const;
    };
}

#endif //GEOLIO_MIQ_H
