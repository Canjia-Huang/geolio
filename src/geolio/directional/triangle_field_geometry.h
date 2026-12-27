#pragma once

#include <geolio/common/log.h>
#include <geogram/mesh/mesh.h>
#include <Eigen/Geometry>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace geolio::triangle_field
{
    /// Read a double-precision vertex, extending planar positions with zero.
    [[nodiscard]] inline Eigen::RowVector3d point(const GEO::Mesh& mesh, GEO::index_t vertex) {
        const double* position = mesh.vertices.point_ptr(vertex);
        return {position[0], position[1], mesh.vertices.dimension() == 2 ? 0.0 : position[2]};
    }

    /// Read the position at a local triangle corner without copying mesh arrays.
    [[nodiscard]] inline Eigen::RowVector3d corner(
        const GEO::Mesh& mesh,
        GEO::index_t face,
        GEO::index_t local
        ) {
        return point(mesh, mesh.facets.vertex(face, local));
    }

    /// Find the reverse directed edge of an interior corner, including on two-sided triangles.
    [[nodiscard]] inline GEO::index_t opposite(
        const GEO::Mesh& mesh,
        GEO::index_t face,
        GEO::index_t local
        ) {
        const auto neighbor = mesh.facets.adjacent(face, local);
        if (neighbor >= mesh.facets.nb() || neighbor == face) {
            LOG::Fail(std::invalid_argument("Invalid adjacent triangle"));
        }
        const auto reverse = mesh.facets.find_edge(
            neighbor, mesh.facets.vertex(face, (local + 1) % 3), mesh.facets.vertex(face, local));
        if (reverse == GEO::NO_INDEX || mesh.facets.adjacent(neighbor, reverse) != face) {
            LOG::Fail(std::invalid_argument("Expected consistently oriented reciprocal triangle adjacency"));
        }
        return reverse;
    }

    /// Require current facets.connect() links. Never construct or repair adjacency.
    /// The signed limit bounds the sparse triplet counts before narrowing to int.
    /// Optionally write one unit normal per facet for parallel transport.
    inline void validate(const GEO::Mesh& mesh, Eigen::MatrixXd* normals = nullptr) {
        constexpr int limit = std::numeric_limits<int>::max();
        if (!mesh.facets.are_simplices() || !mesh.facets.nb() || mesh.facets.nb() > limit / 36 ||
            mesh.vertices.nb() > limit / 2 || mesh.vertices.single_precision() ||
            (mesh.vertices.dimension() != 2 && mesh.vertices.dimension() != 3)) {
            LOG::Fail(std::invalid_argument("Expected a nonempty double-precision 2D or 3D triangle mesh within solver limits"));
        }
        for (const auto vertex : mesh.vertices) {
            if (!point(mesh, vertex).allFinite()) {
                LOG::Fail(std::invalid_argument("Non-finite triangle mesh position"));
            }
        }
        if (normals) {
            normals->resize(mesh.facets.nb(), 3);
        }
        // An oriented manifold boundary has one outgoing halfedge per boundary vertex.
        std::vector<bool> outgoing(mesh.vertices.nb(), false);
        for (const auto face : mesh.facets) {
            for (GEO::index_t local = 0; local < 3; ++local) {
                const auto vertex = mesh.facets.vertex(face, local);
                if (vertex >= mesh.vertices.nb()) {
                    LOG::Fail(std::invalid_argument("Invalid triangle vertex"));
                }
                if (mesh.facets.adjacent(face, local) == GEO::NO_FACET) {
                    if (outgoing[vertex]) {
                        LOG::Fail(std::invalid_argument("Expected an oriented manifold boundary with connected facets"));
                    }
                    outgoing[vertex] = true;
                } else {
                    (void)opposite(mesh, face, local);
                }
            }
            const Eigen::Vector3d first = corner(mesh, face, 1) - corner(mesh, face, 0);
            const Eigen::Vector3d second = corner(mesh, face, 2) - corner(mesh, face, 0);
            const Eigen::Vector3d normal = first.cross(second);
            // Preserve row-wise reduction order before integer rounding.
            if (normals) {
                normals->row(face) = normal;
            }
            const double length = normals ? normals->row(face).norm() : normal.norm();
            if (!(length > 0) || !std::isfinite(length)) {
                LOG::Fail(std::invalid_argument("Degenerate triangle"));
            }
            if (normals) {
                normals->row(face) /= length;
            }
        }
    }
}
