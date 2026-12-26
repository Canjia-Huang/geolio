#pragma once
#include "sh_frame_field_base.h"

namespace geolio
{
    /**
     * @brief Vertex-based SH frame field adapted from the AlgoHex initialization stage.
     * @details The linear relaxation uses unique edges and partial direction constraints.
     * Auxiliary variables are eliminated before block-preconditioned CG. The optional
     * tangent-space iterations follow AlgoHex. The 2016 example only initializes the
     * field, counts edges per tetrahedron and takes one boundary normal per vertex.
     * @warning The mesh is borrowed without AlgoHex's split_for_dof refinement.
     * Vertices incident on more than two sharp edges are unconstrained. Components
     * with no usable directions return the identity even on a rotated coarse cube.
     *
     * @par References
     * - Nicolas Ray and Dmitry Sokolov. "On Smooth 3D Frame Field Design."
     *   arXiv:1507.03351 [cs.GR], 2015. https://arxiv.org/abs/1507.03351
     * - Nicolas Ray, Dmitry Sokolov and Bruno Lévy. "Practical 3D Frame Field Generation."
     *   ACM Transactions on Graphics 35(6), Article 233, pp. 1–9, 2016.
     *   https://doi.org/10.1145/2980179.2982408
     *   See also the implementation supplement, Algorithms 1–4, and FF.cpp (computeFF).
     * - AlgoHex, FieldConstraintGenerator and SmoothOctahedralFieldGenerator.
     *   https://github.com/cgg-bern/AlgoHex/tree/27cd6e7e8557987f4ae79be6e2de1f92e5da9033/src/AlgoHex
     *   The subsequent meshability repair in Heng Liu and David Bommes,
     *   "Locally Meshable Frame Fields," ACM Transactions on Graphics 42(4),
     *   Article 112, pp. 1–20, 2023, is outside this solver.
     *   https://doi.org/10.1145/3592457
     */
    class AlgoHexSHFrameField : public SHFrameFieldBase {
    public:
        using SHFrameFieldBase::SHFrameFieldBase;

        /**
         * @brief Project the average of the four vertex harmonics per tetrahedron.
         * @param[out] coefficients Caller-owned 9 * mesh.cells.nb() doubles in cell order.
         * Uses geolio's m=-4,...,4 convention and norm sqrt(12). Empty output permits nullptr.
         * @throws std::invalid_argument Invalid geometry, settings or buffer.
         * @throws std::runtime_error Linear solve or numerical failure.
         */
        void compute(double* coefficients) const override;

        /**
         * @brief Return the native vertex field before cell interpolation.
         * @param[out] coefficients Caller-owned 9 * mesh.vertices.nb() doubles, unit norm, m=-4,...,4.
         * Same exceptions as compute(). Isolated vertices receive the identity frame.
         */
        void compute_vertices(double* coefficients) const;

        /**
         * Row multiplier for direction and tangent space residuals. Must be positive.
         */
        double penalty = 100.;
        /**
         * Boundary normal angle above which an edge is sharp, in degrees [0,180].
         */
        double dihedral_angle = 70.;
        /**
         * Maximum local linearization steps. Zero returns the projected relaxation.
         */
        GEO::index_t max_iterations = 500;
    };
}
