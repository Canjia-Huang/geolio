#include "miq_surface.h"
#include <geolio/common/log.h>
#include <Eigen/Geometry>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace geolio::miq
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

    Surface::Surface(const GEO::Mesh& input)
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
                    LOG::Fail(std::invalid_argument("Invalid MIQ triangle index"));
                }
                corners.push_back({std::min(start, end), std::max(start, end), 3 * face + local});
            }
            const Eigen::Vector3d first = point(vertex(face, 1)) - point(vertex(face, 0));
            const Eigen::Vector3d second = point(vertex(face, 2)) - point(vertex(face, 0));
            normals.row(face) = first.cross(second);
            const double length = normals.row(face).norm();
            if (!(length > 0) || !std::isfinite(length)) {
                LOG::Fail(std::invalid_argument("Degenerate MIQ triangle"));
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
                    LOG::Fail(std::invalid_argument("MIQ requires consistently oriented manifold edges"));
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

    int cut_surface(const Surface& surface, const Eigen::MatrixX3i& seams, Eigen::MatrixXi& cut_faces) {
        // Each outgoing cut starts one fan. Keep the last fan at the original index.
        Eigen::VectorXi remaining = Eigen::VectorXi::Zero(surface.vertex_count);
        for (int face = 0; face < surface.face_count; ++face) {
            for (int local = 0; local < 3; ++local) {
                if (seams(face, local) || surface.adjacent(face, local) < 0) {
                    ++remaining(surface.vertex(face, local));
                }
            }
        }
        const Eigen::Index copies = (remaining.array() - 1).max(0).sum();
        if (surface.vertex_count + copies > std::numeric_limits<int>::max() / 2) {
            LOG::Fail(std::overflow_error("Too many MIQ cut vertices"));
        }
        cut_faces.resize(surface.face_count, 3);
        for (int face = 0; face < surface.face_count; ++face) {
            for (int local = 0; local < 3; ++local) {
                cut_faces(face, local) = surface.vertex(face, local);
            }
        }
        int next = static_cast<int>(surface.vertex_count);
        for (int face = 0; face < surface.face_count; ++face) {
            for (int local = 0; local < 3; ++local) {
                const int vertex = surface.vertex(face, local);
                if (!seams(face, local) || remaining(vertex) <= 1) {
                    continue;
                }
                --remaining(vertex);
                int current = face;
                int corner = local;
                while (true) {
                    if (cut_faces(current, corner) != vertex) {
                        LOG::Fail(std::invalid_argument("Inconsistent MIQ cut fan"));
                    }
                    cut_faces(current, corner) = next;
                    const int incoming = (corner + 2) % 3;
                    const int neighbor = surface.adjacent(current, incoming);
                    if (neighbor < 0 || seams(current, incoming)) {
                        break;
                    }
                    corner = surface.opposite(current, incoming);
                    current = neighbor;
                }
                ++next;
            }
        }
        assert(next == surface.vertex_count + copies);
        return next;
    }

    TriangleGradient gradient(const Surface& surface, int face) {
        TriangleGradient result;
        Eigen::Matrix<double, 2, 3> directions;
        const Eigen::RowVector3d ab =
            surface.point(surface.vertex(face, 1)) - surface.point(surface.vertex(face, 0));
        const Eigen::RowVector3d bc =
            surface.point(surface.vertex(face, 2)) - surface.point(surface.vertex(face, 1));
        const Eigen::RowVector3d ca =
            surface.point(surface.vertex(face, 0)) - surface.point(surface.vertex(face, 2));
        const Eigen::RowVector3d normal = bc.cross(ca);
        const double area = std::sqrt(normal.dot(normal));
        if (!(area > 0) || !std::isfinite(area)) {
            LOG::Fail(std::invalid_argument("Degenerate MIQ gradient"));
        }
        // Preserve the projected area and normalization order used before integer rounding.
        result.double_area = 0;
        for (int axis = 0; axis < 3; ++axis) {
            const int next = (axis + 1) % 3;
            const double projected = ca[axis] * -bc[next] - ca[next] * -bc[axis];
            result.double_area += projected * projected;
        }
        result.double_area = std::sqrt(result.double_area);
        const Eigen::RowVector3d unit = normal / area;
        directions.row(0) = unit.cross(ca);
        directions.row(1) = unit.cross(ab);
        // Use runtime-width reductions to retain the original Eigen summation order.
        directions.block(0, 0, 1, 3).normalize();
        directions.block(1, 0, 1, 3).normalize();
        directions.row(0) *= ca.norm() / area;
        directions.row(1) *= ab.norm() / area;
        result.basis.row(1) = directions.row(0);
        result.basis.row(2) = directions.row(1);
        result.basis.row(0) = -directions.row(0) - directions.row(1);
        if (!result.basis.allFinite() || !std::isfinite(result.double_area)) {
            LOG::Fail(std::runtime_error("Non-finite triangle gradient"));
        }
        return result;
    }
}
