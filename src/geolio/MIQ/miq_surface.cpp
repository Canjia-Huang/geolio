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
    int cut_surface(const TriangleSurface& surface, const Eigen::MatrixX3i& seams, Eigen::MatrixXi& cut_faces) {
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

    TriangleGradient gradient(const TriangleSurface& surface, int face) {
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
