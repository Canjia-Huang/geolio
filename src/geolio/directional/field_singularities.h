#pragma once
#include <geogram/mesh/mesh.h>
#include <array>
#include <span>
#include <vector>

namespace geolio
{
    struct SingularEdge {
        std::array<GEO::index_t, 2> vertices;
        double index;
    };

    struct SingularPoint {
        GEO::index_t vertex;
        double index;
    };

    /**
     * @brief Nonidentity holonomy on interior edges, in turns around the edge.
     * @param mesh Borrowed tetrahedral mesh with XYZ coordinates.
     * @param frames Three consecutive XYZ axes per cell, right-handed and finite.
     * @return Source vertex pairs with signed principal rotations (usually ±1/4).
     * Perpendicular rotation axes have no intrinsic sign and use positive magnitude.
     * Full turns are invisible to cube matching. This measures field rotation,
     * not a repaired hex valence. Boundary links are excluded.
     * @throws std::invalid_argument For malformed geometry, topology or field.
     */
    [[nodiscard]] std::vector<SingularEdge> frame_field_singularities(
        const GEO::Mesh& mesh, std::span<const double> frames);

    /**
     * @brief Interior cross indices in turns on an oriented triangle surface.
     * @param mesh Borrowed XY or XYZ mesh. No stored adjacency is required.
     * @param vectors One to four XYZ vectors per triangle. The first tangent
     * direction represents the cross modulo a quarter turn, as in MIQ.
     * @param axes Number of vectors per triangle.
     * @return Source vertices with nonzero index, in multiples of 1/4.
     * @throws std::invalid_argument For invalid fans, geometry or field.
     */
    [[nodiscard]] std::vector<SingularPoint> cross_field_singularities(
        const GEO::Mesh& mesh, std::span<const double> vectors, GEO::index_t axes);
}
