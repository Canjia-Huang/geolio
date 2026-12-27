#pragma once

#include <Eigen/Core>
#include <geogram/mesh/mesh.h>

namespace geolio
{
    /**
     * @brief Borrow an oriented manifold triangle mesh with finite 2D or 3D positions.
     * The mesh must outlive this cache and remain unchanged. No adjacency is required.
     * Corners start outgoing edges. Sorted endpoint pairs preserve CoMISo variable
     * order. Missing neighbors use -1 in the signed solver index space.
     * @throws std::invalid_argument For invalid triangles or unsupported sizes.
     */
    struct TriangleSurface {
        explicit TriangleSurface(const GEO::Mesh& mesh);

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
}
