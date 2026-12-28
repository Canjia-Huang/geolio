//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/9/19.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#ifndef GEOLIO_MIQ_H
#define GEOLIO_MIQ_H
#include <Eigen/Core>
#include <array>
#include <vector>
#include <geogram/mesh/mesh.h>

namespace geolio::miq
{
    namespace detail
    {
        class Problem;
    }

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
        virtual ~MixedIntegerQuadrangulation() = default;

        /// Local diagnostics of the bound corner UVs. Positive areas alone do
        /// not exclude overlapping charts or multiple winding around a vertex.
        struct Quality {
            GEO::index_t flipped = 0;
            GEO::index_t flat = 0;
            double min_determinant = 0; ///< Signed UV area divided by physical area.
            double rms_distortion = 0; ///< Area-weighted RMS of normalized stretch errors.
            double max_distortion = 0; ///< Largest absolute normalized stretch error.
        };

        /// Read current corner UVs at the current scale. Throws for invalid
        /// binding, scale or nonfinite values. Flat means exactly zero area.
        [[nodiscard]] Quality quality() const;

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
         * @brief Sets the cross field, either from a given field or from nrosy.
         *
         * @details Stores one pair of XYZ axes per facet in one of two ways:
         *          the given field is used when both @p vectors_nb_per_facet is
         *          positive and @p crosses is not null; otherwise a smooth 4-RoSy field
         *          is computed with nrosy. In that case every hard feature becomes a
         *          hard constraint whose representative direction is the 3D direction
         *          of the feature edge. UV boundary settings do not constrain N-RoSy.
         *          When `hard_features` is empty, the first edge of facet 0 fixes
         *          the global rotation of the field. To constrain only the field,
         *          initialize it with the desired features and clear them before
         *          calling `compute()`.
         *
         *          For a single vector per facet (and for the field computed by nrosy)
         *          the second axis is derived in-plane, orthogonal to the first axis.
         *          For two or more vectors per facet it is the second input vector.
         *          Usually called by `compute()` when no field has been set yet.
         *
         * @param[in] vectors_nb_per_facet Number of 3D vectors stored per facet in
         *            @p crosses, i.e. the stride is `3 * vectors_nb_per_facet` doubles.
         *            `1` means one direction per facet and the second one is derived
         *            orthogonally; `>= 2` means the first two vectors of each facet are
         *            used as U and V. `0` (the default) always computes the field
         *            with nrosy, whatever @p crosses holds.
         * @param[in] crosses Flattened cross field, `3 * vectors_nb_per_facet` doubles per
         *            facet, facet after facet: `crosses[3*N*f + 0..2]` is the first
         *            vector of facet f and (for N >= 2) `crosses[3*N*f + 3..5]` the
         *            second one. Not owned and not kept: its content is copied into
         *            the solver. Must contain `3 * vectors_nb_per_facet *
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

        /// Default to integer seam translations, boundary lines and singular vertices.
        /// Changing modes reuses the field and never appends edges to hard_features.
        Mode mode = Mode::IntegerGridMap;

        /// Positive gradient multiplier divided by the mesh bounding-box diagonal.
        double scale = 30.0;

        /// Keep one UV coordinate constant per boundary edge, possibly fractional.
        /// IntegerGridMap always enforces an integer constant. This affects only UVs.
        bool align_boundary = false;

        /// Snap both coordinates of interior singular vertices. Always on in IntegerGridMap.
        bool align_singular_vertices = false;

        /// Maximum solve passes including the initial solve. Both 0 and 1 skip
        /// stiffening. Stop early if no inverted triangles remain.
        int stiffening_iterations = 5;
        /// Nonnegative number of local iterations for CoMISo rounding.
        int local_iterations = 5;
        /// Round integer variables simultaneously instead of using multiple rounding.
        bool direct_rounding = false;

        /// Snap the specified vertices to integer UVs in every mode. Out-of-range
        /// indices are ignored with a warning. Isolated vertices are invalid.
        std::vector<GEO::index_t> round_vertices;
        /// Pairs of facet and local edge indices. Each edge starts at its local
        /// corner and ends at the next corner. Snap it to an integer line in every
        /// mode and use its direction when computing a new N-RoSy field.
        std::vector<std::array<GEO::index_t, 2>> hard_features;

        /**
         * @brief Returns the cross field this object holds.
         *
         * @param[out] crosses Replaced with six doubles per facet in facet order
         *            (U.x, U.y, U.z, V.x, V.y, V.z), before matching.
         * @throws std::logic_error If no field has been initialized.
         */
        void get_cross_field(std::vector<double>& crosses) const;

    protected:
        /// Fit cut vertex UVs without writing to the destination attribute.
        [[nodiscard]] virtual Eigen::MatrixXd fit(miq::detail::Problem& problem) const;

        const GEO::Mesh& mesh_;
        GEO::Attribute<double>& mesh_fc_uv_;
        std::vector<double> cross_field_;

    private:
        double diagonal_;

        /// Validate caller-supplied face and local edge indices before solver access.
        void validate_features() const;
    };
}

#endif //GEOLIO_MIQ_H
