#pragma once
#include <geogram/mesh/mesh.h>
#include <cstddef>

namespace geolio
{
    /// Common cell output for degree-four spherical harmonic frame solvers.
    class SHFrameFieldBase {
    public:
        /// Borrow consistently oriented tetrahedra with current cells.connect() adjacency.
        /// The mesh must outlive this solver.
        explicit SHFrameFieldBase(const GEO::Mesh& mesh) : mesh_(mesh) {}
        virtual ~SHFrameFieldBase() = default;

        /// Number of doubles required by either cell output, in mesh cell order.
        [[nodiscard]] std::size_t value_count() const {
            return std::size_t{9} * mesh_.cells.nb();
        }

        /**
         * @brief Write real SH coefficients in order m = -4,...,4 with norm sqrt(12).
         * @param[out] coefficients Caller-owned value_count() doubles, never retained.
         * @throws std::invalid_argument If the output is null for a nonempty mesh.
         */
        virtual void compute(double* coefficients) const = 0;

        /**
         * @brief Solve and project each cell to one representative orthonormal frame.
         * @param[out] frames Caller-owned value_count() doubles, three consecutive XYZ
         * vectors per cell. Equivalent axis permutations and sign choices may vary.
         * Uses the same buffer and exception contract as compute().
         */
        void compute_frames(double* frames) const;

    protected:
        /// Return false for empty cell output. Reject missing storage for nonempty meshes.
        [[nodiscard]] bool has_cell_output(const double* coefficients) const;

        const GEO::Mesh& mesh_;
    };
}
