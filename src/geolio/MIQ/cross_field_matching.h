#pragma once

#include <geogram/mesh/mesh.h>
#include <Eigen/Core>
#include <span>
#include <vector>

namespace geolio
{
    /**
     * @brief Comb a cross field and trace the cut graph independently of the UV solve.
     * David Bommes, Henrik Zimmer and Leif Kobbelt, "Mixed-Integer Quadrangulation",
     * ACM Transactions on Graphics 28(3), 2009, Article 77.
     * https://doi.org/10.1145/1531326.1531383
     */
    struct CrossFieldMatching {
        /// Owned combed axes in facet order, six doubles per facet (U.xyz, V.xyz).
        std::vector<double> cross_field;
        /// Neighbor-to-face quarter turns and cut flags per outgoing corner.
        Eigen::MatrixX3i mismatch, seams;
        /// Interior singularity flags per original vertex.
        Eigen::VectorXi singular;

        /// Requires a fixed oriented triangle mesh with current facets.connect() adjacency.
        /// Borrow exactly six doubles per facet (U.xyz, V.xyz) for this call only.
        /// Throws std::invalid_argument for an invalid size or nonfinite or zero axes.
        /// The returned result owns all its data.
        [[nodiscard]] static CrossFieldMatching compute(
            const GEO::Mesh& mesh,
            std::span<const double> cross_field);

        /// Assign UV indices to connected fans in original corner order. Pass the
        /// same unchanged mesh. Return the number of cut vertices without editing it.
        [[nodiscard]] int cut_surface(const GEO::Mesh& mesh, Eigen::MatrixXi& cut_faces) const;
    };
}
