#include "cross_field_matching.h"
#include <geolio/directional/triangle_field_geometry.h>
#include <cassert>
#include <limits>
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
        void traverse(const GEO::Mesh& mesh, Visit visit) {
            std::vector<bool> seen(mesh.facets.nb(), false);
            std::queue<GEO::index_t> pending;
            for (const auto seed : mesh.facets) {
                if (seen[seed]) {
                    continue;
                }
                pending.push(seed);
                seen[seed] = true;
                while (!pending.empty()) {
                    const auto face = pending.front();
                    pending.pop();
                    for (GEO::index_t local = 0; local < 3; ++local) {
                        const auto neighbor = mesh.facets.adjacent(face, local);
                        if (neighbor != GEO::NO_FACET && !seen[neighbor] && visit(face, local, neighbor)) {
                            seen[neighbor] = true;
                            pending.push(neighbor);
                        }
                    }
                }
            }
        }

        /// Cut the complement of a dual spanning forest, then prune nonrotating leaves.
        Eigen::MatrixX3i cut_graph(
            const GEO::Mesh& mesh,
            const Eigen::MatrixX3i& mismatch
            ) {
            Eigen::MatrixX3i seams = Eigen::MatrixX3i::Ones(mesh.facets.nb(), 3);
            traverse(mesh, [&](GEO::index_t face, GEO::index_t local, GEO::index_t neighbor) {
                const auto opposite = triangle_field::opposite(mesh, face, local);
                if (mismatch(face, local) || mismatch(neighbor, opposite)) {
                    return false;
                }
                seams(face, local) = seams(neighbor, opposite) = 0;
                return true;
            });

            Eigen::VectorXi degree = Eigen::VectorXi::Zero(mesh.vertices.nb());
            std::vector<std::vector<GEO::index_t>> incident(mesh.vertices.nb());
            for (const auto face : mesh.facets) {
                for (GEO::index_t local = 0; local < 3; ++local) {
                    const auto neighbor = mesh.facets.adjacent(face, local);
                    if (!seams(face, local) || (neighbor != GEO::NO_FACET && neighbor > face)) {
                        continue;
                    }
                    for (const auto vertex : {mesh.facets.vertex(face, local), mesh.facets.vertex(face, (local + 1) % 3)}) {
                        ++degree(vertex);
                        incident[vertex].push_back(3 * face + local);
                    }
                }
            }
            std::queue<GEO::index_t> leaves;
            for (const auto vertex : mesh.vertices) {
                if (degree(vertex) == 1) {
                    leaves.push(vertex);
                }
            }
            while (!leaves.empty()) {
                const auto vertex = leaves.front();
                leaves.pop();
                for (const auto corner : incident[vertex]) {
                    const auto face = corner / 3;
                    const auto local = corner % 3;
                    const auto neighbor = mesh.facets.adjacent(face, local);
                    if (!seams(face, local) || neighbor == GEO::NO_FACET || mismatch(face, local)) {
                        continue;
                    }
                    const auto opposite = triangle_field::opposite(mesh, face, local);
                    if (mismatch(neighbor, opposite)) {
                        continue;
                    }
                    seams(face, local) = seams(neighbor, opposite) = 0;
                    for (const auto endpoint : {mesh.facets.vertex(face, local), mesh.facets.vertex(face, (local + 1) % 3)}) {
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
        const GEO::Mesh& mesh,
        std::span<const double> cross_field
        ) {
        if (cross_field.size() % 6 != 0 || cross_field.size() / 6 != mesh.facets.nb()) {
            LOG::Fail(std::invalid_argument("Expected six cross field values per triangle"));
        }
        Eigen::MatrixXd normals;
        triangle_field::validate(mesh, &normals);
        Eigen::MatrixXd tangent(mesh.facets.nb(), 3), bitangent(mesh.facets.nb(), 3);
        Eigen::MatrixXd bisector(mesh.facets.nb(), 3), perpendicular(mesh.facets.nb(), 3);
        const auto frame = [&](GEO::index_t face) {
            return Eigen::Map<const Eigen::Matrix<double, 3, 2>>(cross_field.data() + 6 * face);
        };
        const auto angle = [&](GEO::index_t face, const Eigen::Vector3d& direction) {
            return std::atan2(bitangent.row(face).dot(direction), tangent.row(face).dot(direction));
        };
        for (const auto face : mesh.facets) {
            const Eigen::Vector3d edge =
                triangle_field::corner(mesh, face, 1) - triangle_field::corner(mesh, face, 0);
            const Eigen::Vector3d other =
                triangle_field::corner(mesh, face, 2) - triangle_field::corner(mesh, face, 0);
            const Eigen::Vector3d axis = edge.normalized();
            tangent.row(face) = axis;
            bitangent.row(face) = axis.cross(other).normalized().cross(axis).normalized();
            const auto axes = frame(face);
            if (!axes.allFinite() || !(axes.col(0).squaredNorm() > 0) || !(axes.col(1).squaredNorm() > 0)) {
                LOG::Fail(std::invalid_argument("MIQ requires finite nonzero directions"));
            }
            const double middle = (wrap(angle(face, axes.col(0))) + wrap(angle(face, axes.col(1)))) / 2;
            const double right = wrap(middle + quarter);
            bisector.row(face) = std::cos(middle) * tangent.row(face) + std::sin(middle) * bitangent.row(face);
            perpendicular.row(face) = std::cos(right) * tangent.row(face) + std::sin(right) * bitangent.row(face);
        }

        const auto transported = [&](GEO::index_t from, GEO::index_t to) {
            return transport(bisector.row(from), normals.row(from), normals.row(to));
        };
        traverse(mesh, [&](GEO::index_t face, GEO::index_t, GEO::index_t neighbor) {
            const Eigen::Vector3d target = transported(face, neighbor);
            const Eigen::Vector3d normal = normals.row(neighbor);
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
        field.cross_field.resize(cross_field.size());
        field.mismatch.setZero(mesh.facets.nb(), 3);
        field.singular.setZero(mesh.vertices.nb());
        std::vector<bool> boundary(mesh.vertices.nb(), false);
        for (const auto face : mesh.facets) {
            // Select the original signed axes immediately on either side of the combed bisector.
            const auto input = frame(face);
            const std::array<Eigen::Vector3d, 4> axes = {
                input.col(0), -input.col(0), input.col(1), -input.col(1)
            };
            const double reference = angle(face, bisector.row(face));
            std::array<double, 4> offsets;
            for (int index = 0; index < 4; ++index) {
                offsets[index] = wrap(angle(face, axes[index]) - reference);
            }
            Eigen::Map<Eigen::Matrix<double, 3, 2>> output(field.cross_field.data() + 6 * face);
            output.col(0) = axes[std::min_element(offsets.begin(), offsets.end()) - offsets.begin()];
            output.col(1) = axes[std::max_element(offsets.begin(), offsets.end()) - offsets.begin()];

            for (GEO::index_t local = 0; local < 3; ++local) {
                const auto neighbor = mesh.facets.adjacent(face, local);
                const auto vertex = mesh.facets.vertex(face, local);
                if (neighbor == GEO::NO_FACET) {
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
        for (const auto vertex : mesh.vertices) {
            field.singular(vertex) = !boundary[vertex] && field.singular(vertex) != 0;
        }
        field.seams = cut_graph(mesh, field.mismatch);
        return field;
    }

    int CrossFieldMatching::cut_surface(const GEO::Mesh& mesh, Eigen::MatrixXi& cut_faces) const {
        if (seams.rows() != mesh.facets.nb() || singular.size() != mesh.vertices.nb()) {
            LOG::Fail(std::invalid_argument("Cut graph does not match mesh dimensions"));
        }
        // Each outgoing cut starts one fan. Keep the last fan at the original index.
        Eigen::VectorXi remaining = Eigen::VectorXi::Zero(mesh.vertices.nb());
        for (const auto face : mesh.facets) {
            for (GEO::index_t local = 0; local < 3; ++local) {
                if (seams(face, local) || mesh.facets.adjacent(face, local) == GEO::NO_FACET) {
                    ++remaining(mesh.facets.vertex(face, local));
                }
            }
        }
        const Eigen::Index copies = (remaining.array() - 1).max(0).sum();
        if (mesh.vertices.nb() + copies > std::numeric_limits<int>::max() / 2) {
            LOG::Fail(std::overflow_error("Too many MIQ cut vertices"));
        }
        cut_faces.resize(mesh.facets.nb(), 3);
        for (const auto face : mesh.facets) {
            for (GEO::index_t local = 0; local < 3; ++local) {
                cut_faces(face, local) = mesh.facets.vertex(face, local);
            }
        }
        int next = static_cast<int>(mesh.vertices.nb());
        for (const auto face : mesh.facets) {
            for (GEO::index_t local = 0; local < 3; ++local) {
                const auto vertex = mesh.facets.vertex(face, local);
                if (!seams(face, local) || remaining(vertex) <= 1) {
                    continue;
                }
                --remaining(vertex);
                auto current = face;
                auto corner = local;
                while (true) {
                    if (cut_faces(current, corner) != vertex) {
                        LOG::Fail(std::invalid_argument("Inconsistent MIQ cut fan"));
                    }
                    cut_faces(current, corner) = next;
                    const auto incoming = (corner + 2) % 3;
                    const auto neighbor = mesh.facets.adjacent(current, incoming);
                    if (neighbor == GEO::NO_FACET || seams(current, incoming)) {
                        break;
                    }
                    corner = triangle_field::opposite(mesh, current, incoming);
                    current = neighbor;
                }
                ++next;
            }
        }
        assert(next == mesh.vertices.nb() + copies);
        return next;
    }
}
