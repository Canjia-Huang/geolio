#include "triangle_surface.h"
#include <geolio/common/log.h>
#include <Eigen/Geometry>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace geolio
{
    namespace
    {
        /// Bound signed solver indices and sparse storage before narrowing.
        int checked_faces(const GEO::Mesh& mesh) {
            constexpr int limit = std::numeric_limits<int>::max();
            if (!mesh.facets.are_simplices() || !mesh.facets.nb() || mesh.facets.nb() > limit / 36 ||
                mesh.vertices.nb() > limit / 2 || mesh.vertices.single_precision() ||
                (mesh.vertices.dimension() != 2 && mesh.vertices.dimension() != 3)) {
                LOG::Fail(
                    std::invalid_argument(
                        "Expected a nonempty double-precision 2D or 3D triangle mesh within solver limits"
                    )
                );
            }
            return static_cast<int>(mesh.facets.nb());
        }
    }

    TriangleSurface::TriangleSurface(const GEO::Mesh& input)
        : mesh(input), face_count(checked_faces(input)), vertex_count(static_cast<int>(input.vertices.nb())) {
        Eigen::RowVector3d minimum = Eigen::RowVector3d::Constant(std::numeric_limits<double>::max());
        Eigen::RowVector3d maximum = -minimum;
        for (int index = 0; index < vertex_count; ++index) {
            const auto position = point(index);
            if (!position.allFinite()) {
                LOG::Fail(std::invalid_argument("Non-finite triangle mesh position"));
            }
            minimum = minimum.cwiseMin(position);
            maximum = maximum.cwiseMax(position);
        }
        diagonal = (maximum - minimum).norm();
        const int count = face_count;
        adjacent.setConstant(count, 3, -1);
        opposite.setConstant(count, 3, -1);
        face_edges.resize(count, 3);
        normals.resize(count, 3);

        // Sort directed corners by their undirected endpoint pairs.
        std::vector<std::array<int, 3>> corners;
        corners.reserve(3 * count);
        for (int face = 0; face < count; ++face) {
            for (int local = 0; local < 3; ++local) {
                const int start = vertex(face, local);
                const int end = vertex(face, (local + 1) % 3);
                if (start < 0 || start >= vertex_count || start == end) {
                    LOG::Fail(std::invalid_argument("Invalid triangle index"));
                }
                corners.push_back({std::min(start, end), std::max(start, end), 3 * face + local});
            }
            const Eigen::Vector3d first = point(vertex(face, 1)) - point(vertex(face, 0));
            const Eigen::Vector3d second = point(vertex(face, 2)) - point(vertex(face, 0));
            normals.row(face) = first.cross(second);
            const double length = normals.row(face).norm();
            if (!(length > 0) || !std::isfinite(length)) {
                LOG::Fail(std::invalid_argument("Degenerate triangle"));
            }
            normals.row(face) /= length;
        }

        std::sort(corners.begin(), corners.end());
        endpoints.resize(3 * count, 2);
        edge_faces.setConstant(3 * count, 2, -1);
        int edge = -1;
        int previous = -1;
        for (const auto& [low, high, corner] : corners) {
            const int face = corner / 3;
            const int local = corner % 3;
            const int side = vertex(face, local) == low ? 0 : 1;
            if (edge < 0 || endpoints(edge, 0) != low || endpoints(edge, 1) != high) {
                endpoints.row(++edge) << low, high;
            } else {
                if (edge_faces(edge, side) != -1) {
                    LOG::Fail(std::invalid_argument("Triangle surface requires consistently oriented manifold edges"));
                }
                adjacent(face, local) = previous / 3;
                opposite(face, local) = previous % 3;
                adjacent(previous / 3, previous % 3) = face;
                opposite(previous / 3, previous % 3) = local;
            }
            face_edges(face, local) = edge;
            edge_faces(edge, side) = face;
            previous = corner;
        }
        endpoints.conservativeResize(edge + 1, 2);
        edge_faces.conservativeResize(edge + 1, 2);
    }
}
