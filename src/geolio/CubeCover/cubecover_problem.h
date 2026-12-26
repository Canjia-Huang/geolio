#pragma once

#include "cubecover.h"
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <array>
#include <map>
#include <vector>

namespace geolio {
    /// Per-call geometry and equality elimination. All references expire after fit().
    struct CubeCover::Problem {
        struct Tet {
            Eigen::Matrix3d frame;
            Eigen::Matrix<double,3,4> grad;
            double volume;
        };

        const std::vector<Tet>& tets;
        double volume;
        const Eigen::SparseMatrix<double>& projection;
        const std::vector<GEO::index_t>& integers;
        const std::map<std::array<GEO::index_t,2>,std::vector<GEO::index_t>>& stars;
        const std::vector<std::array<GEO::index_t,2>>& regular_interior_edges;
        GEO::index_t singular_edges;

        /// Continuous minimizer of ||matrix*y-target||² in reduced coordinates.
        [[nodiscard]] static Eigen::VectorXd minimize(
            const Eigen::SparseMatrix<double>& matrix, const Eigen::VectorXd& target);

        /// Round selected independent variables and refit the rest.
        /// An empty y requests a continuous solve first, otherwise supply its minimizer.
        void solve_quadratic(const Eigen::SparseMatrix<double>& matrix, const Eigen::VectorXd& target,
                             IntegerSolver solver, Eigen::VectorXd& y) const;
    };
}
