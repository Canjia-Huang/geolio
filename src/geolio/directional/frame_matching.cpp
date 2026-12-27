#include "frame_matching.h"
#include <geolio/common/log.h>
#include <geolio/common/octahedral_rotations.h>
#include <algorithm>
#include <limits>
#include <stdexcept>

namespace geolio
{
    Eigen::Matrix3d FrameMatching::closest(const Eigen::Matrix3d& a, const Eigen::Matrix3d& b) {
        Eigen::Matrix3d best = Eigen::Matrix3d::Identity();
        double score = std::numeric_limits<double>::infinity();
        for (const auto& symmetry : OCTAHEDRAL_ROTATIONS_3D) {
            Eigen::Matrix3d rotation;
            for (GEO::index_t i = 0; i < 3; ++i)
                for (GEO::index_t j = 0; j < 3; ++j)
                    rotation(i, j) = symmetry(i, j);
            const double distance = (rotation * a - b).squaredNorm();
            if (distance < score) {
                best = rotation;
                score = distance;
            }
        }
        return best;
    }

    FrameMatching::FrameMatching(const GEO::Mesh& mesh)
        : adjacency(mesh.cells.nb()), mesh_(mesh) {
        const auto& cells = mesh.cells;
        if (!cells.nb() || !cells.are_simplices())
            LOG::Fail(std::invalid_argument("Expected tetrahedra"));
        for (const GEO::index_t t : cells) {
            for (GEO::index_t i = 0; i < 4; ++i) {
                std::array<GEO::index_t, 3> triangle;
                for (GEO::index_t j = 0; j < 3; ++j)
                    triangle[j] = cells.facet_vertex(t, i, j);
                std::sort(triangle.begin(), triangle.end());
                auto& face = faces[triangle];
                if (face.b != GEO::NO_FACET)
                    LOG::Fail(std::invalid_argument("Non-manifold face"));
                (face.a == GEO::NO_FACET ? face.a : face.b) = cells.facet(t, i);
                for (GEO::index_t j = 0; j < i; ++j) {
                    Edge edge{cells.vertex(t, i), cells.vertex(t, j)};
                    std::sort(edge.begin(), edge.end());
                    stars[edge].push_back(t);
                }
            }
        }
        // Keep CubeCover's lexicographic face order for the dual spanning tree.
        for (auto& [triangle, face] : faces) {
            if (face.b == GEO::NO_FACET) continue;
            adjacency[face.a / 4].push_back(&face);
            adjacency[face.b / 4].push_back(&face);
        }
    }

    FrameMatching::Link FrameMatching::link(
        const Edge& edge,
        const std::vector<GEO::index_t>& star
        ) const {
        if (star.empty()) LOG::Fail(std::invalid_argument("Empty edge star"));
        const auto incident = [&](const Face& face, const GEO::index_t cell) {
            const auto local = (face.a / 4 == cell ? face.a : face.b) % 4;
            for (const auto vertex : edge) {
                GEO::index_t j = 0;
                while (j < 3 && mesh_.cells.facet_vertex(cell, local, j) != vertex) ++j;
                if (j == 3) return false;
            }
            return true;
        };

        // A boundary link is a path. Start at an end so the walk visits both
        // boundary and interior stars exactly once, including singletons.
        auto first = star.front();
        for (const auto cell : star) {
            unsigned degree = 0;
            for (const auto* face : adjacency[cell])
                if (incident(*face, cell)) ++degree;
            if (degree < 2) {
                first = cell;
                break;
            }
        }
        Link result;
        result.transport.reserve(star.size());
        auto cell = first;
        const Face* previous = nullptr;
        Eigen::Matrix3d rotation = Eigen::Matrix3d::Identity();
        do {
            result.transport.emplace_back(cell, rotation);
            const Face* next = nullptr;
            for (const auto* face : adjacency[cell]) {
                if (face != previous && incident(*face, cell)) {
                    next = face;
                    break;
                }
            }
            if (!next) break;
            rotation = next->from(cell) * rotation;
            cell = next->other(cell);
            previous = next;
            if (cell == first) {
                result.closed = true;
                result.loop = rotation;
                break;
            }
        } while (result.transport.size() < star.size());
        if (result.transport.size() != star.size())
            LOG::Fail(std::invalid_argument("Disconnected edge link"));
        return result;
    }
}
