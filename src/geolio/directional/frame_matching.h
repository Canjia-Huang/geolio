#pragma once

#include <geogram/mesh/mesh.h>
#include <Eigen/Core>
#include <array>
#include <map>
#include <vector>

namespace geolio
{
    /**
     * @brief Shared tetrahedral face transitions and edge holonomy.
     * @details M. Nieser, U. Reitebuch and K. Polthier, CubeCover – Parameterization
     * of 3D Volumes, Computer Graphics Forum 30(5), 1397–1406, 2011, Eq. (5).
     * https://doi.org/10.1111/j.1467-8659.2011.02014.x
     * Borrows a fixed tet mesh. No precomputed mesh adjacency is needed.
     * Assign each interior face rotation before walking links. The face map
     * owns the entries referenced by adjacency and must retain its keys.
     */
    class FrameMatching {
    public:
        using Edge = std::array<GEO::index_t, 2>;

        struct Face {
            GEO::index_t a = GEO::NO_FACET, b = GEO::NO_FACET;
            Eigen::Matrix3d r = Eigen::Matrix3d::Identity(); ///< Maps a's coordinates to b's.
            bool tree = false; ///< Optional dual spanning tree marker for integration.

            [[nodiscard]] Eigen::Matrix3d from(const GEO::index_t cell) const {
                if (a / 4 == cell) return r;
                return r.transpose();
            }

            [[nodiscard]] GEO::index_t other(const GEO::index_t cell) const {
                return a / 4 == cell ? b / 4 : a / 4;
            }
        };

        struct Link {
            /// Ordered incident cells and rotations from the first cell to each one.
            std::vector<std::pair<GEO::index_t, Eigen::Matrix3d>> transport;
            Eigen::Matrix3d loop = Eigen::Matrix3d::Identity();
            bool closed = false;
        };

        explicit FrameMatching(const GEO::Mesh& mesh);
        FrameMatching(const FrameMatching&) = delete;
        FrameMatching& operator=(const FrameMatching&) = delete;

        /// Cube rotation minimizing ||R a - b||_F for two frames stored by rows.
        [[nodiscard]] static Eigen::Matrix3d closest(const Eigen::Matrix3d& a, const Eigen::Matrix3d& b);

        /// Walk a complete star from stars. Disconnected links are invalid.
        [[nodiscard]] Link link(const Edge& edge, const std::vector<GEO::index_t>& star) const;

        std::map<std::array<GEO::index_t, 3>, Face> faces;
        std::map<Edge, std::vector<GEO::index_t>> stars;
        std::vector<std::vector<Face*>> adjacency;

    private:
        const GEO::Mesh& mesh_;
    };
}
