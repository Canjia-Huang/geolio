#include "cross_field_matching.h"
#include <geolio/common/log.h>
#include <Eigen/Geometry>
#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <queue>
#include <stdexcept>

namespace geolio
{
    namespace
    {
        constexpr double quarter = std::numbers::pi / 2;

        /// Return a positive angle in the local tangent frame.
        double wrap(const double angle) {
            return std::fmod(angle < 0 ? angle + 4 * quarter : angle, 4 * quarter);
        }

        /// Minimal rotation between face normals, with the legacy antipodal convention.
        Eigen::Vector3d transport(
            const Eigen::Vector3d& direction,
            const Eigen::Vector3d& from,
            const Eigen::Vector3d& to
            ) {
            if ((from - to).norm() < 1e-8) {
                return direction.normalized();
            }
            if ((from + to).norm() < 1e-8) {
                return Eigen::Vector3d(direction.x(), -direction.y(), -direction.z()).normalized();
            }
            const double cosine = std::clamp(from.normalized().dot(to.normalized()), -1.0, 1.0);
            const Eigen::AngleAxisd rotation(std::acos(cosine), from.cross(to).normalized());
            return (rotation.toRotationMatrix() * direction).normalized();
        }

        /// Traverse the dual graph in face and local edge order for deterministic combing and cuts.
        template<typename Visit>
        void traverse(const TriangleSurface& surface, Visit visit) {
            std::vector<bool> seen(surface.adjacent.rows(), false);
            std::queue<int> pending;
            for (int seed = 0; seed < surface.adjacent.rows(); ++seed) {
                if (seen[seed]) {
                    continue;
                }
                pending.push(seed);
                seen[seed] = true;
                while (!pending.empty()) {
                    const int face = pending.front();
                    pending.pop();
                    for (int local = 0; local < 3; ++local) {
                        const int neighbor = surface.adjacent(face, local);
                        if (neighbor >= 0 && !seen[neighbor] && visit(face, local, neighbor)) {
                            seen[neighbor] = true;
                            pending.push(neighbor);
                        }
                    }
                }
            }
        }

        /// Cut the complement of a dual spanning forest, then prune nonrotating leaves.
        Eigen::MatrixX3i cut_graph(
            const TriangleSurface& surface,
            const Eigen::MatrixX3i& mismatch,
            const Eigen::Index vertex_count
            ) {
            Eigen::MatrixX3i seams = Eigen::MatrixX3i::Ones(surface.face_count, 3);
            traverse(surface, [&](int face, int local, int neighbor) {
                const int opposite = surface.opposite(face, local);
                if (mismatch(face, local) || mismatch(neighbor, opposite)) {
                    return false;
                }
                seams(face, local) = seams(neighbor, opposite) = 0;
                return true;
            });

            Eigen::VectorXi degree = Eigen::VectorXi::Zero(vertex_count);
            std::vector<std::vector<int>> incident(vertex_count);
            for (int face = 0; face < surface.face_count; ++face) {
                for (int local = 0; local < 3; ++local) {
                    const int neighbor = surface.adjacent(face, local);
                    if (!seams(face, local) || neighbor > face) {
                        continue;
                    }
                    for (int vertex : {surface.vertex(face, local), surface.vertex(face, (local + 1) % 3)}) {
                        ++degree(vertex);
                        incident[vertex].push_back(3 * face + local);
                    }
                }
            }
            std::queue<int> leaves;
            for (int vertex = 0; vertex < vertex_count; ++vertex) {
                if (degree(vertex) == 1) {
                    leaves.push(vertex);
                }
            }
            while (!leaves.empty()) {
                const int vertex = leaves.front();
                leaves.pop();
                for (const int corner : incident[vertex]) {
                    const int face = corner / 3;
                    const int local = corner % 3;
                    const int neighbor = surface.adjacent(face, local);
                    const int opposite = surface.opposite(face, local);
                    if (!seams(face, local) || neighbor < 0 || mismatch(face, local) ||
                        mismatch(neighbor, opposite)) {
                        continue;
                    }
                    seams(face, local) = seams(neighbor, opposite) = 0;
                    for (int endpoint : {surface.vertex(face, local), surface.vertex(face, (local + 1) % 3)}) {
                        if (--degree(endpoint) == 1) {
                            leaves.push(endpoint);
                        }
                    }
                }
            }
            return seams;
        }
    }

    CrossFieldMatching CrossFieldMatching::compute(
        const TriangleSurface& surface,
        const Eigen::MatrixXd& first,
        const Eigen::MatrixXd& second
        ) {
        if (first.rows() != surface.face_count || second.rows() != surface.face_count || first.cols() != 3 ||
            second.cols() != 3 || !first.allFinite() || !second.allFinite()) {
            LOG::Fail(std::invalid_argument("MIQ expects two finite XYZ directions per triangle"));
        }
        Eigen::MatrixXd tangent(surface.face_count, 3), bitangent(surface.face_count, 3);
        Eigen::MatrixXd bisector(surface.face_count, 3), perpendicular(surface.face_count, 3);
        const auto angle = [&](int face, const Eigen::Vector3d& direction) {
            return std::atan2(bitangent.row(face).dot(direction), tangent.row(face).dot(direction));
        };
        for (int face = 0; face < surface.face_count; ++face) {
            const Eigen::Vector3d edge =
                surface.point(surface.vertex(face, 1)) - surface.point(surface.vertex(face, 0));
            const Eigen::Vector3d other =
                surface.point(surface.vertex(face, 2)) - surface.point(surface.vertex(face, 0));
            const Eigen::Vector3d axis = edge.normalized();
            tangent.row(face) = axis;
            bitangent.row(face) = axis.cross(other).normalized().cross(axis).normalized();
            if (!(first.row(face).squaredNorm() > 0) || !(second.row(face).squaredNorm() > 0)) {
                LOG::Fail(std::invalid_argument("MIQ requires nonzero directions"));
            }
            const double middle = (wrap(angle(face, first.row(face))) + wrap(angle(face, second.row(face)))) / 2;
            const double right = wrap(middle + quarter);
            bisector.row(face) = std::cos(middle) * tangent.row(face) + std::sin(middle) * bitangent.row(face);
            perpendicular.row(face) = std::cos(right) * tangent.row(face) + std::sin(right) * bitangent.row(face);
        }

        const auto transported = [&](int from, int to) {
            return transport(bisector.row(from), surface.normals.row(from), surface.normals.row(to));
        };
        traverse(surface, [&](int face, int, int neighbor) {
            const Eigen::Vector3d target = transported(face, neighbor);
            const Eigen::Vector3d normal = surface.normals.row(neighbor);
            Eigen::Vector3d axis = bisector.row(neighbor);
            const Eigen::Vector3d alternate = axis.cross(normal).normalized();
            if (std::abs(alternate.dot(target)) > std::abs(axis.dot(target))) {
                axis = alternate;
            }
            if (axis.dot(target) <= 0) {
                axis = -axis;
            }
            bisector.row(neighbor) = axis;
            perpendicular.row(neighbor) = normal.cross(axis).normalized();
            return true;
        });

        CrossFieldMatching field;
        field.first.resize(surface.face_count, 3);
        field.second.resize(surface.face_count, 3);
        field.mismatch.setZero(surface.face_count, 3);
        field.singular.setZero(surface.vertex_count);
        std::vector<bool> boundary(surface.vertex_count, false);
        for (int face = 0; face < surface.face_count; ++face) {
            // Select the original signed axes immediately on either side of the combed bisector.
            const std::array<Eigen::Vector3d, 4> axes = {
                first.row(face), -first.row(face), second.row(face), -second.row(face)
            };
            const double reference = angle(face, bisector.row(face));
            std::array<double, 4> offsets;
            for (int index = 0; index < 4; ++index) {
                offsets[index] = wrap(angle(face, axes[index]) - reference);
            }
            field.first.row(face) = axes[std::min_element(offsets.begin(), offsets.end()) - offsets.begin()];
            field.second.row(face) = axes[std::max_element(offsets.begin(), offsets.end()) - offsets.begin()];

            for (int local = 0; local < 3; ++local) {
                const int neighbor = surface.adjacent(face, local);
                const int vertex = surface.vertex(face, local);
                if (neighbor < 0) {
                    boundary[vertex] = true;
                    continue;
                }
                const Eigen::Vector3d direction = transported(neighbor, face);
                const double difference =
                    std::atan2(direction.dot(perpendicular.row(face)), direction.dot(bisector.row(face)));
                const int turns = (4 + static_cast<int>(std::floor(difference / quarter + 0.5))) % 4;
                field.mismatch(face, local) = turns;
                field.singular(vertex) = (field.singular(vertex) + turns) % 4;
            }
        }
        for (int vertex = 0; vertex < surface.vertex_count; ++vertex) {
            field.singular(vertex) = !boundary[vertex] && field.singular(vertex) != 0;
        }
        field.seams = cut_graph(surface, field.mismatch, surface.vertex_count);
        return field;
    }
}
