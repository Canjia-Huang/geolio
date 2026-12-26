#pragma once

#include <geogram/mesh/mesh.h>

namespace geolio {
    /**
     * @brief Extract a physical-space wireframe from piecewise affine UVW charts.
     * @param mesh Borrowed 3D tetrahedral mesh. No adjacency or chart matching required.
     * @param mesh_cc_uvw Three finite doubles per cell corner in U,V,W order.
     * @param wireframe Distinct destination, replaced on success. Vertices and edges only.
     *
     * Scalar GEO::index_t attributes:
     * - vertices.is_grid_point is 1 at integer triples, 0 at other clipping endpoints.
     * - edges.grid_axis is the varying local coordinate (0=U, 1=V, 2=W).
     * - vertices.cell_index and edges.cell_index store the zero-based source
     *   tetrahedron index, including on clipping endpoints and isolated points.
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
    void extract_integer_grid(const GEO::Mesh& mesh, const GEO::Attribute<double>& mesh_cc_uvw,
                              GEO::Mesh& wireframe);

    /// Same extraction for HEXEX_IOHandler. The attribute is read only, but
    /// Geogram's vector attribute exposes manager() only on non-const handles.
    void extract_integer_grid(const GEO::Mesh& mesh, GEO::Attribute<GEO::vec3>& mesh_cc_uvw,
                              GEO::Mesh& wireframe);
}
