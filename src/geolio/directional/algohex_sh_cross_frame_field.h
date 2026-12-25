#pragma once
#include <geogram/mesh/mesh.h>

namespace geolio
{
    /**
     * @brief Vertex-based Ray–Sokolov field following AlgoHex's default initial field pipeline.
     * @details Automatically detect boundary features. Vertices incident on more than two
     * sharp edges are unconstrained. Components with no usable directions default to identity.
     * Uses geolio's SH projector and block CG after eliminating auxiliary variables.
     */
    class AlgoHexSHCrossFrameField {
    public:
        /**
         * @param[in] mesh Borrowed consistently oriented tetrahedra with current cells.connect() adjacency.
         */
        explicit AlgoHexSHCrossFrameField(const GEO::Mesh& mesh) : mesh_(mesh) {}

        /**
         * @brief Project the average of the four vertex harmonics per tetrahedron.
         * @param[out] coefficients Caller-owned 9 * mesh.cells.nb() doubles in cell order.
         * Uses geolio's m=-4,...,4 convention and norm sqrt(12). Empty output permits nullptr.
         * @throws std::invalid_argument Invalid geometry, settings or buffer.
         * @throws std::runtime_error Linear solve or numerical failure.
         */
        void compute(double* coefficients) const;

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

    private:
        const GEO::Mesh& mesh_;
    };
}
