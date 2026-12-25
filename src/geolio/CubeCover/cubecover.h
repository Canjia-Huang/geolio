//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/12/24.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#ifndef GEOLIO_CUBECOVER_H
#define GEOLIO_CUBECOVER_H
#include <cassert>
#include <vector>
#include <span>
#include <geogram/mesh/mesh.h>

namespace geolio
{
    /**
     * @brief Computes a piecewise affine UVW parameterization of a tetrahedral mesh.
     *
     * Implements the frame-guided parameterization of Nieser, Reitebuch and Polthier,
     * *CubeCover – Parameterization of 3D Volumes* (2011), Sections 3.1 and 3.2.
     * Each tetrahedron has a local chart. Across an interior face, neighboring charts
     * differ by a cube rotation and a constant translation. A geometric vertex can
     * therefore have different UVW coordinates in different cells.
     *
     * Settings persist across calls. A successful solve replaces all corner coordinates.
     * If validation or the numerical solve fails, the previous output is preserved.
     * @warning Check Result::flipped_or_flat before using the map for mesh extraction.
     */
    class CubeCover {
    public:
        /**
         * @brief Binds the input mesh and the destination of subsequent solves.
         * @param[in] mesh Nonempty 3D tetrahedral mesh. Face adjacency is reconstructed
         *                from vertex indices, so precomputed cell adjacency is optional.
         * @param[out] mesh_cc_uvw Bound three-component attribute on @p mesh cell corners.
         *                         Corner c stores its UVW triple starting at scalar index 3*c.
         * @pre Both arguments must outlive this instance. Keep the attribute bound to
         *      the same mesh throughout its lifetime.
         */
        CubeCover(
            const GEO::Mesh& mesh,
            GEO::Attribute<double>& mesh_cc_uvw
            ) : mesh_(mesh), mesh_cc_uvw_(mesh_cc_uvw)
        {
            assert(mesh_.cells.are_simplices());
            assert(mesh_cc_uvw_.is_bound());
            assert(mesh_cc_uvw_.dimension() == 3);
            assert(mesh_cc_uvw_.size() == mesh_.cell_corners.nb());
        }

        /// Positive finite multiplier of target gradients. For unit frames, spacing is 1/scale.
        double scale = 1.0;
        /**
         * @brief Nested constraints in Fig. 2 of Brückler et al. (2022),
         * Volume Parametrization Quantization for Hexahedral Meshing.
         * All modes use the 24 orientation-preserving cube rotations.
         */
        enum class Mode {
            Seamless,         ///< Real-valued translations (Definition 2).
            GridAutomorphism, ///< Integer translations only (Equation 3).
            IntegerGridMap    ///< Also snap boundaries and singularities (Equations 4–5).
        };

        /// Target constraints. Check Result::flipped_or_flat separately for local validity.
        Mode mode = Mode::IntegerGridMap;

        /// Also enforce constant boundary coordinates in the first two modes.
        /// These coordinates may be fractional. IntegerGridMap always aligns the boundary.
        bool align_boundary = false;

        /**
         * @brief Optional directed face rotations, indexed by `4 * cell + local_facet`.
         *
         * Supply four entries per tetrahedron. Each interior entry indexes
         * OCTAHEDRAL_ROTATIONS_3D and maps this chart to its neighbor. Opposite
         * entries must be inverses. Boundary entries are ignored.
         * Leave empty to infer rotations from the frames or the meta-mesh.
         */
        std::vector<GEO::index_t> matchings;
        /**
         * @brief Optional boundary coordinate per directed facet, indexed like @ref matchings.
         *
         * Use 0, 1 or 2 to hold U, V or W constant. In the two relaxed modes,
         * -1 leaves a triangle free when @ref align_boundary is enabled.
         * IntegerGridMap requires a coordinate on every boundary triangle.
         * If empty, select the frame axis closest to the face normal up to sign.
         * Interior entries are ignored.
         */
        std::vector<int> boundary_axes;

        /// @brief Diagnostics for the final map, including any rounding and refitting.
        struct Result {
            /// Number of interior edges with nonidentity rotation around their link.
            GEO::index_t singular_edges = 0;
            /// Number of tetrahedra with nonpositive UVW Jacobian determinant.
            GEO::index_t flipped_or_flat = 0;
            /// Minimum signed determinant of the physical-to-UVW Jacobian over all cells.
            double min_determinant = 0;
            /// Volume-weighted RMS Frobenius norm of the gradient error against the scaled frames.
            double rms_error = 0;
            /// Largest absolute equality residual, including distance to integers when enabled.
            double max_constraint_error = 0;
        };

        /**
         * @brief Fits the UVW gradients to a prescribed frame field.
         * @param[in] frames Exactly nine doubles per tetrahedron in cell order. Each block
         *                   contains the XYZ components of the U, V and W gradients as
         *                   consecutive rows of a finite matrix with positive determinant.
         * @return Diagnostics for the map written to the bound cell-corner attribute.
         * @throws std::invalid_argument If the mesh, field, output binding, settings or
         *         matching topology fail validation.
         * @throws std::runtime_error If the reduced solve fails, a result is nonfinite
         *         or a checked constraint residual exceeds 1e-7.
         *
         * The continuous stage minimizes the volume-weighted squared gradient error.
         * The selected @ref mode determines which independent variables are rounded
         * before refitting the remaining coordinates. Seamless skips rounding.
         */
        Result solve(std::span<const double> frames);

        /**
         * @brief Fits a frame field stored as a Geogram cell attribute.
         * @param[in] frames Bound nine-component attribute with one row-major frame per cell.
         * @return Diagnostics for the resulting UVW map.
         * @throws std::invalid_argument If the attribute or parameterization inputs are invalid.
         * @throws std::runtime_error If the solve or residual checks fail.
         * @see solve(std::span<const double>)
         */
        Result solve(const GEO::Attribute<double>& frames);

        /**
         * @brief Derives frames from a coarse hexahedral mesh and fits the UVW map.
         * @param[in] meta Nonempty 3D hexahedral mesh covering every tetrahedron barycenter.
         * @return Diagnostics for the resulting UVW map.
         * @throws std::invalid_argument If the inputs are invalid, a barycenter cannot be
         *         mapped to a valid hex chart or the chart rotations are incompatible.
         * @throws std::runtime_error If the solve or residual checks fail.
         *
         * At each barycenter, use the inverse Jacobian of the first valid trilinear
         * hex map. Explicit @ref matchings take precedence. Inferred rotations are
         * local to this call and do not change the instance settings.
         */
        Result solve_meta_mesh(const GEO::Mesh& meta);

    private:
        /**
         * @brief Assembles and solves the constrained gradient fit for both input paths.
         * @param[in] frames Row-major gradient triples in tetrahedron order.
         * @param[in] face_matchings Directed rotation indices, or empty for closest-frame matching.
         * @return Diagnostics after validating the corner coordinates.
         */
        Result solve_impl(std::span<const double> frames, std::span<const GEO::index_t> face_matchings);

        /// Borrowed tetrahedral domain.
        const GEO::Mesh& mesh_;
        /// Borrowed destination for local chart coordinates.
        GEO::Attribute<double>& mesh_cc_uvw_;
    };
}

#endif //GEOLIO_CUBECOVER_H