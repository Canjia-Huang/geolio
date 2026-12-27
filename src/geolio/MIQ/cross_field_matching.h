#pragma once

#include <geolio/mesh/triangle_surface.h>

namespace geolio
{
    /**
     * @brief Comb a cross field and trace the cut graph independently of the UV solve.
     * David Bommes, Henrik Zimmer and Leif Kobbelt, "Mixed-Integer Quadrangulation",
     * ACM Transactions on Graphics 28(3), 2009, Article 77.
     * https://doi.org/10.1145/1531326.1531383
     */
    struct CrossFieldMatching {
        /// Owned XYZ axes per face, neighbor-to-face quarter turns and cut flags
        /// per outgoing corner, and interior singularity flags per original vertex.
        Eigen::MatrixXd first, second;
        Eigen::MatrixX3i mismatch, seams;
        Eigen::VectorXi singular;

        /// Match two nonzero finite XYZ directions per face. Throws std::invalid_argument
        /// for invalid arrays. The returned result owns all its data.
        [[nodiscard]] static CrossFieldMatching compute(
            const TriangleSurface& surface,
            const Eigen::MatrixXd& first,
            const Eigen::MatrixXd& second);
    };
}
