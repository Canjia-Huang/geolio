#include "surface.h"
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
    Surface::Surface(const Eigen::MatrixXd& vertices, const Eigen::MatrixXi& faces) {
        constexpr int limit = std::numeric_limits<int>::max();
        if (vertices.cols() != 3 || faces.cols() != 3 || faces.rows() == 0 ||
            faces.rows() > limit / 12 || vertices.rows() > limit / 2 || !vertices.allFinite()) {
            LOG::Fail(std::invalid_argument("MIQ requires finite XYZ triangles within solver index limits"));
        }

        const int count = static_cast<int>(faces.rows());
        adjacent.setConstant(count, 3, -1);
        opposite.setConstant(count, 3, -1);
        face_edges.resize(count, 3);
        normals.resize(count, 3);

        // Sort directed corners by their undirected endpoint pairs.
        std::vector<std::array<int, 3>> corners;
        corners.reserve(3 * count);
        for (int face = 0; face < count; ++face) {
            for (int local = 0; local < 3; ++local) {
                const int start = faces(face, local);
                const int end = faces(face, (local + 1) % 3);
                if (start < 0 || start >= vertices.rows() || start == end) {
                    LOG::Fail(std::invalid_argument("Invalid MIQ triangle index"));
                }
                corners.push_back({std::min(start, end), std::max(start, end), 3 * face + local});
            }
            const Eigen::Vector3d first = vertices.row(faces(face, 1)) - vertices.row(faces(face, 0));
            const Eigen::Vector3d second = vertices.row(faces(face, 2)) - vertices.row(faces(face, 0));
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
            const int side = faces(face, local) == low ? 0 : 1;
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

    void cut_surface(
        const Eigen::MatrixXd& vertices,
        const Eigen::MatrixXi& faces,
        const Surface& surface,
        const Eigen::MatrixX3i& seams,
        Eigen::MatrixXd& cut_vertices,
        Eigen::MatrixXi& cut_faces
        ) {
        // Each outgoing cut starts one fan. Keep the last fan at the original index.
        Eigen::VectorXi remaining = Eigen::VectorXi::Zero(vertices.rows());
        for (int face = 0; face < faces.rows(); ++face) {
            for (int local = 0; local < 3; ++local) {
                if (seams(face, local) || surface.adjacent(face, local) < 0) {
                    ++remaining(faces(face, local));
                }
            }
        }
        const Eigen::Index copies = (remaining.array() - 1).max(0).sum();
        if (vertices.rows() + copies > std::numeric_limits<int>::max() / 2) {
            LOG::Fail(std::overflow_error("Too many MIQ cut vertices"));
        }
        cut_vertices.resize(vertices.rows() + copies, 3);
        cut_vertices.topRows(vertices.rows()) = vertices;
        cut_faces = faces;
        int next = static_cast<int>(vertices.rows());
        for (int face = 0; face < faces.rows(); ++face) {
            for (int local = 0; local < 3; ++local) {
                const int vertex = faces(face, local);
                if (!seams(face, local) || remaining(vertex) <= 1) {
                    continue;
                }
                --remaining(vertex);
                cut_vertices.row(next) = vertices.row(vertex);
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
        assert(next == cut_vertices.rows());
    }

    void gradient(
        const Eigen::MatrixXd& vertices,
        const Eigen::MatrixXi& faces,
        Eigen::SparseMatrix<double>& matrix,
        Eigen::VectorXd& double_area
        ) {
        const int count = static_cast<int>(faces.rows());
        std::vector<Eigen::Triplet<double>> entries;
        entries.reserve(9 * count);
        double_area.resize(count);
        Eigen::MatrixXd directions(2, 3);
        for (int face = 0; face < count; ++face) {
            const Eigen::RowVector3d ab = vertices.row(faces(face, 1)) - vertices.row(faces(face, 0));
            const Eigen::RowVector3d bc = vertices.row(faces(face, 2)) - vertices.row(faces(face, 1));
            const Eigen::RowVector3d ca = vertices.row(faces(face, 0)) - vertices.row(faces(face, 2));
            const Eigen::RowVector3d normal = bc.cross(ca);
            const double area = std::sqrt(normal.dot(normal));
            if (!(area > 0) || !std::isfinite(area)) {
                LOG::Fail(std::invalid_argument("Degenerate MIQ gradient"));
            }
            // Preserve the projected area and normalization order used before integer rounding.
            double_area(face) = 0;
            for (int axis = 0; axis < 3; ++axis) {
                const int next = (axis + 1) % 3;
                const double projected = ca[axis] * -bc[next] - ca[next] * -bc[axis];
                double_area(face) += projected * projected;
            }
            double_area(face) = std::sqrt(double_area(face));
            const Eigen::RowVector3d unit = normal / area;
            directions.row(0) = unit.cross(ca);
            directions.row(1) = unit.cross(ab);
            directions.row(0).normalize();
            directions.row(1).normalize();
            directions.row(0) *= ca.norm() / area;
            directions.row(1) *= ab.norm() / area;
            const auto second = directions.row(0);
            const auto third = directions.row(1);
            for (int axis = 0; axis < 3; ++axis) {
                const int row = axis * count + face;
                entries.emplace_back(row, faces(face, 0), -second[axis] - third[axis]);
                entries.emplace_back(row, faces(face, 1), second[axis]);
                entries.emplace_back(row, faces(face, 2), third[axis]);
            }
        }
        matrix.resize(3 * count, vertices.rows());
        matrix.setFromTriplets(entries.begin(), entries.end());
    }
}
