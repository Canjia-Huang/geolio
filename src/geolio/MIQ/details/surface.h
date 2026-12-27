#pragma once

#include <Eigen/Core>
#include <Eigen/SparseCore>

namespace geolio::miq
{
    /**
     * @brief Triangle connectivity in the signed index space of the CoMISo backend.
     * @details Corner k starts edge (k, k+1). Missing neighbors are -1.
     * Edges are ordered by increasing endpoint pair to preserve integer variable order.
     */
    struct Surface {
        /// Requires an oriented edge-manifold triangle mesh with finite XYZ positions.
        Surface(const Eigen::MatrixXd& vertices, const Eigen::MatrixXi& faces);

        Eigen::MatrixXi adjacent, opposite;
        Eigen::MatrixXi endpoints, face_edges, edge_faces;
        Eigen::MatrixXd normals;
    };

    /// Combed frame and quarter turns from the neighboring frame into the current face.
    struct Field {
        Eigen::MatrixXd first, second;
        Eigen::MatrixX3i mismatch, seams;
        Eigen::VectorXi singular;
    };

    /// Comb a pair of tangent directions and build the MIQ cut graph.
    [[nodiscard]] Field comb_field(
        const Eigen::MatrixXd& vertices,
        const Eigen::MatrixXi& faces,
        const Surface& surface,
        const Eigen::MatrixXd& first,
        const Eigen::MatrixXd& second);

    /// Split each vertex into connected fans, preserving face and corner order.
    void cut_surface(
        const Eigen::MatrixXd& vertices,
        const Eigen::MatrixXi& faces,
        const Surface& surface,
        const Eigen::MatrixX3i& seams,
        Eigen::MatrixXd& cut_vertices,
        Eigen::MatrixXi& cut_faces);

    /// Build the piecewise linear gradient in XYZ row blocks and twice each face area.
    void gradient(
        const Eigen::MatrixXd& vertices,
        const Eigen::MatrixXi& faces,
        Eigen::SparseMatrix<double>& matrix,
        Eigen::VectorXd& double_area);
}
