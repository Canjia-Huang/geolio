#pragma once

#include <Eigen/Core>
#include <geogram/mesh/mesh.h>

namespace geolio::miq
{
    /**
     * @brief Borrow an oriented manifold triangle mesh with finite 2D or 3D positions.
     * The mesh must outlive this cache and remain unchanged. No adjacency is required.
     * Corners start outgoing edges. Sorted endpoint pairs preserve CoMISo variable
     * order. Missing neighbors use -1 in the signed solver index space.
     * @throws std::invalid_argument For invalid triangles or unsupported sizes.
     */
    struct Surface {
        explicit Surface(const GEO::Mesh& mesh);

        /// Read coordinates directly, extending planar positions with zero.
        [[nodiscard]] Eigen::RowVector3d point(int index) const {
            const double* position = mesh.vertices.point_ptr(index);
            return {position[0], position[1], mesh.vertices.dimension() == 2 ? 0.0 : position[2]};
        }

        /// Return the original vertex of a local corner.
        [[nodiscard]] int vertex(int face, int local) const {
            return static_cast<int>(mesh.facets.vertex(face, local));
        }

        const GEO::Mesh& mesh;
        const int face_count;
        const int vertex_count;
        double diagonal;
        Eigen::MatrixXi adjacent, opposite, endpoints, face_edges, edge_faces;
        Eigen::MatrixXd normals;
    };

    /// Assign cut indices in face and corner order and return the number of UV variables per axis.
    [[nodiscard]] int cut_surface(const Surface& surface, const Eigen::MatrixX3i& seams, Eigen::MatrixXi& cut_faces);

    /// Rows are XYZ gradients of the three barycentric coordinates on the original face.
    struct TriangleGradient {
        Eigen::Matrix3d basis;
        double double_area;
    };

    /// Compute the linear finite element basis once, independently of cut indices.
    [[nodiscard]] TriangleGradient gradient(const Surface& surface, int face);
}
