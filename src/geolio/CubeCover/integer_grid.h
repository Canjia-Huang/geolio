#pragma once

#include <geogram/mesh/mesh.h>

namespace geolio {
    /**
     * @brief Extract a physical-space wireframe from piecewise affine UVW charts.
     * @param mesh Borrowed 3D tetrahedral mesh. No adjacency or chart matching required.
     * @param mesh_cc_uvw One finite UVW vector per cell corner. Read only, passed by
     * non-const reference because Geogram manager() requires a mutable handle.
     * @param wireframe Distinct destination, replaced on success. Grid vertices and edges by default.
     *
     * @param include_cut_faces Append each interior triangle once if any corresponding
     * corner differs by more than 1e-8 in any raw UVW component. Matching uses source
     * vertex IDs and requires manifold faces but no adjacency. Identical charts
     * cannot reveal explicit cuts. Even singular charts participate in this test.
     *
     * Scalar GEO::index_t attributes:
     * - vertices.is_grid_point is 1 at integer triples, 0 at other clipping endpoints.
     * - edges.grid_axis is the varying local coordinate (0=U, 1=V, 2=W).
     * - vertices.cell_index and edges.cell_index store the zero-based source
     *   tetrahedron index, including on clipping endpoints and isolated points.
     * - With cuts enabled, facets.cell_index and facets.adjacent_cell_index
     *   identify both cells. Each triangle owns three extra vertices with
     *   is_grid_point = 0 and cell_index matching its facet.
     * Lines split and share vertices at integer triples within one cell. No stitching
     * across cells, even on coincident faces: seamless transitions may have real
     * translations. Tangencies at integer triples are kept as isolated points.
     * UVW components within 1e-8 grid units of integers are snapped for display.
     * Reversed charts are supported. Numerically singular charts are skipped with
     * a warning. An empty grid still has all four attributes. For interactive use,
     * each of the plane, line, vertex and edge counts is capped at 5,000,000.
     *
     * @throws std::invalid_argument On invalid domain, binding, alias or nonfinite input.
     * @throws std::length_error For unsafe integer ranges or excessive preview sizes.
     */
    void extract_integer_grid(
        const GEO::Mesh& mesh,
        GEO::Attribute<GEO::vec3>& mesh_cc_uvw,
        GEO::Mesh& wireframe,
        bool include_cut_faces = false);
}
