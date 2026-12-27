#include "field_singularities.h"
#include "frame_matching.h"
#include <geolio/common/log.h>
#include <Eigen/Dense>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace geolio
{
    namespace
    {
        constexpr double turn = 2 * std::numbers::pi;

        /// Lift 2D coordinates and support both Geogram position precisions.
        Eigen::Vector3d point(const GEO::Mesh& mesh, const GEO::index_t vertex) {
            Eigen::Vector3d result = Eigen::Vector3d::Zero();
            for (GEO::coord_index_t i = 0; i < mesh.vertices.dimension(); ++i)
                result[i] = mesh.vertices.single_precision()
                    ? mesh.vertices.single_precision_point_ptr(vertex)[i]
                    : mesh.vertices.point_ptr(vertex)[i];
            if (!result.allFinite())
                LOG::Fail(std::invalid_argument("Nonfinite mesh position"));
            return result;
        }

        /// Closest proper orientation of a right-handed frame with axes in rows.
        Eigen::Matrix3d orientation(const Eigen::Matrix3d& frame) {
            const Eigen::JacobiSVD<Eigen::Matrix3d> svd(frame, Eigen::ComputeFullU | Eigen::ComputeFullV);
            return svd.matrixV() * svd.matrixU().transpose();
        }

        /// Orient the dual walk by the right-hand rule about the source edge.
        /// For a half turn, follow the quaternion lift along the link to resolve
        /// the sign that is lost in the final rotation matrix alone.
        double signed_index(
            const GEO::Mesh& mesh,
            const FrameMatching::Edge& edge,
            const FrameMatching::Link& link,
            const std::vector<Eigen::Matrix3d>& frames
            ) {
            const auto origin = point(mesh, edge[0]);
            const Eigen::Vector3d direction = (point(mesh, edge[1]) - origin).normalized();
            const auto first = link.transport.front().first;
            const auto second = link.transport[1].first;
            Eigen::Vector3d before = Eigen::Vector3d::Zero();
            Eigen::Vector3d shared = Eigen::Vector3d::Zero();
            for (GEO::index_t i = 0; i < 4; ++i) {
                const auto v = mesh.cells.vertex(first, i);
                if (v == edge[0] || v == edge[1]) continue;
                bool in_second = false;
                for (GEO::index_t j = 0; j < 4; ++j)
                    in_second |= mesh.cells.vertex(second, j) == v;
                (in_second ? shared : before) = point(mesh, v) - origin;
            }
            const double winding = direction.dot(before.cross(shared));
            const auto basis = orientation(frames[first]);
            const Eigen::AngleAxisd rotation(link.loop);
            Eigen::Vector3d axis = basis * rotation.axis();
            if (link.loop.trace() == -1) {
                const Eigen::Quaterniond start(basis);
                auto previous = start;
                const auto follow = [&](const Eigen::Matrix3d& matrix) {
                    Eigen::Quaterniond next(matrix);
                    if (previous.dot(next) < 0) next.coeffs() *= -1;
                    previous = next;
                };
                for (const auto& [cell, transport] : link.transport)
                    follow(orientation(frames[cell]) * transport);
                follow(basis * link.loop);
                axis = (previous * start.conjugate()).vec();
            }
            // When the rotation axis is perpendicular to the edge there is no
            // intrinsic sign. Keep the singular edge and report its magnitude.
            const double alignment = direction.dot(axis);
            if (std::abs(alignment) < 1e-12) return rotation.angle() / turn;
            return std::copysign(rotation.angle() / turn, winding * alignment);
        }

        /// Compare signed normal axes as in AlgoHex 27cd6e7,
        /// SingularGraphExtraction::calculate_edge_valence (boundary branch).
        /// Use CubeCover's row frames and index (2 - sector count)/4, rather
        /// than AlgoHex's integer valence offset. No boundary mesh is required.
        double boundary_index(
            const GEO::Mesh& mesh,
            const FrameMatching::Edge& edge,
            const FrameMatching::Link& link,
            const std::vector<Eigen::Matrix3d>& frames
            ) {
            const auto origin = point(mesh, edge[0]);
            Eigen::Vector3d axis = (point(mesh, edge[1]) - origin).normalized();
            // The vertices opposite the edge form a path of radial rays.
            // Choose the first ray outside the second tet. Either ordering
            // works for a singleton because the axis follows the traversal.
            const auto opposite = [&](const GEO::index_t cell) {
                std::array<GEO::index_t, 2> pair;
                unsigned count = 0;
                for (GEO::index_t j = 0; j < 4; ++j) {
                    const auto v = mesh.cells.vertex(cell, j);
                    if (v != edge[0] && v != edge[1]) pair[count++] = v;
                }
                return pair;
            };
            const auto first = link.transport.front().first;
            auto [start, other] = opposite(first);
            if (link.transport.size() > 1) {
                const auto next = opposite(link.transport[1].first);
                if (start == next[0] || start == next[1]) std::swap(start, other);
            }
            const auto radial = [&](const GEO::index_t v) -> Eigen::Vector3d {
                return axis.cross(point(mesh, v) - origin).normalized();
            };
            if (axis.dot(radial(start).cross(radial(other))) < 0) axis = -axis;
            const Eigen::Vector3d outward = -radial(start);
            auto current = start;
            double sector = 0;
            Eigen::Vector3d normal = -outward;
            for (const auto& step : link.transport) {
                const auto pair = opposite(step.first);
                current = pair[0] == current ? pair[1] : pair[0];
                const auto next = radial(current);
                sector += std::atan2(normal.cross(next).norm(), normal.dot(next));
                normal = next;
            }

            const auto closest_axis = [&](const GEO::index_t cell, const Eigen::Vector3d& n) {
                const Eigen::Vector3d scores = frames[cell].rowwise().normalized() * n;
                Eigen::Index k;
                scores.cwiseAbs().maxCoeff(&k);
                Eigen::Vector3d result = Eigen::Vector3d::Zero();
                result[k] = std::copysign(1., scores[k]);
                return result;
            };
            const auto a = closest_axis(first, outward);
            const auto& [last, transport] = link.transport.back();
            const Eigen::Vector3d b = transport.transpose() * closest_axis(last, normal);
            if (a == b) return 0.;
            if (a == -b) return sector < std::numbers::pi ? 0.5 : -0.5;
            const double sign = axis.dot(orientation(frames[first]) * b.cross(a));
            return sign < -1e-12 ? -0.25 : 0.25;
        }
    }

    std::vector<SingularEdge> frame_field_singularities(
        const GEO::Mesh& mesh,
        const std::span<const double> frames,
        const bool include_boundary
        ) {
        if (mesh.vertices.dimension() != 3 || frames.size() != std::size_t{9} * mesh.cells.nb())
            LOG::Fail(std::invalid_argument("Expected three XYZ axes per tetrahedron"));
        FrameMatching matching(mesh);
        std::vector<Eigen::Matrix3d> rows(mesh.cells.nb());
        for (const auto cell : mesh.cells) {
            auto& frame = rows[cell];
            frame = Eigen::Map<const Eigen::Matrix3d>(frames.data() + std::size_t{9} * cell).transpose();
            if (!frame.allFinite() || !(frame.determinant() > 0) || !std::isfinite(frame.squaredNorm()))
                LOG::Fail(std::invalid_argument("Expected finite right-handed frames"));
            const auto origin = point(mesh, mesh.cells.vertex(cell, 0));
            Eigen::Matrix3d edges;
            for (GEO::index_t j = 0; j < 3; ++j)
                edges.col(j) = point(mesh, mesh.cells.vertex(cell, j + 1)) - origin;
            if (!(std::abs(edges.determinant()) > 1e-14 * std::pow(edges.norm(), 3)))
                LOG::Fail(std::invalid_argument("Degenerate tetrahedron"));
        }
        for (auto& [triangle, face] : matching.faces)
            if (face.b != GEO::NO_FACET)
                face.r = FrameMatching::closest(rows[face.a / 4], rows[face.b / 4]);

        std::vector<SingularEdge> result;
        for (const auto& [edge, star] : matching.stars) {
            const auto link = matching.link(edge, star);
            if (link.closed && link.loop != Eigen::Matrix3d::Identity()) {
                result.push_back({edge, signed_index(mesh, edge, link, rows)});
            } else if (!link.closed && include_boundary) {
                const double index = boundary_index(mesh, edge, link, rows);
                if (index != 0.) result.push_back({edge, index, true});
            }
        }
        return result;
    }

    std::vector<SingularPoint> cross_field_singularities(
        const GEO::Mesh& mesh,
        const std::span<const double> vectors,
        const GEO::index_t axes
        ) {
        const auto dimension = mesh.vertices.dimension();
        if ((dimension != 2 && dimension != 3) || !mesh.facets.nb() || !mesh.facets.are_simplices() ||
            !axes || axes > 4 || vectors.size() != std::size_t{3} * axes * mesh.facets.nb())
            LOG::Fail(std::invalid_argument("Expected a cross field on triangles"));

        // At vertex v a triangle (v,a,b) spans a sector from ray va to vb.
        // Express the tangent direction relative to va in the triangle plane.
        struct Sector {
            GEO::index_t end;
            double angle;
            double direction;
        };
        std::vector<std::map<GEO::index_t, Sector>> fans(mesh.vertices.nb());
        for (const auto facet : mesh.facets) {
            const Eigen::Map<const Eigen::Vector3d> axis(vectors.data() + std::size_t{3} * axes * facet);
            const auto vertex = [&](GEO::index_t j) { return mesh.facets.vertex(facet, j % 3); };
            const auto origin = point(mesh, vertex(0));
            const Eigen::Vector3d normal = (point(mesh, vertex(1)) - origin)
                .cross(point(mesh, vertex(2)) - origin).normalized();
            const Eigen::Vector3d tangent = axis - normal * axis.dot(normal);
            if (!normal.allFinite() || normal.isZero() || !tangent.allFinite() ||
                !(tangent.norm() > 1e-12 * axis.norm()))
                LOG::Fail(std::invalid_argument("Degenerate triangle or missing tangent direction"));
            for (GEO::index_t j = 0; j < 3; ++j) {
                const auto v = vertex(j), a = vertex(j + 1), b = vertex(j + 2);
                const Eigen::Vector3d start = point(mesh, a) - point(mesh, v);
                const Eigen::Vector3d end = point(mesh, b) - point(mesh, v);
                const double angle = std::atan2(start.cross(end).norm(), start.dot(end));
                const double direction = std::atan2(normal.dot(start.cross(tangent)), start.dot(tangent));
                if (!fans[v].emplace(a, Sector{b, angle, direction}).second)
                    LOG::Fail(std::invalid_argument("Non-manifold or inconsistently oriented triangles"));
            }
        }

        // Discrete cross index = (angle defect + transported field turns) / 2pi.
        // Across each shared ray, take the shortest difference modulo pi/2.
        // D. Bommes, H. Zimmer and L. Kobbelt, Mixed-Integer Quadrangulation,
        // ACM TOG 28(3), Article 77, 2009. https://doi.org/10.1145/1531326.1531383
        std::vector<SingularPoint> result;
        for (const auto vertex : mesh.vertices) {
            const auto& fan = fans[vertex];
            if (fan.empty()) continue;
            auto first = fan.begin();
            // An outgoing ray without a reverse halfedge starts a boundary fan.
            for (auto it = fan.begin(); it != fan.end(); ++it) {
                if (!fans[it->first].contains(vertex)) {
                    first = it;
                    break;
                }
            }
            auto current = first;
            double total = turn;
            std::size_t visited = 0;
            do {
                const auto& sector = current->second;
                ++visited;
                total -= sector.angle;
                current = fan.find(sector.end);
                if (current == fan.end()) break;
                const double delta = current->second.direction - sector.direction + sector.angle;
                total += std::remainder(delta, turn / 4);
            } while (current != first && visited < fan.size());
            if (visited != fan.size())
                LOG::Fail(std::invalid_argument("Disconnected vertex fan"));
            if (current == fan.end()) continue;
            const double index = std::round(total * 4 / turn) / 4;
            if (index != 0) result.push_back({vertex, index});
        }
        return result;
    }
}
