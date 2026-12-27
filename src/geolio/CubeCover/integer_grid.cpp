#include "integer_grid.h"
#include <geolio/common/log.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <stdexcept>
#include <limits>

namespace geolio
{
    namespace
    {
        constexpr double grid_tolerance = 1e-8;
        // Bound both memory and work for accidentally oversized parameter scales.
        constexpr GEO::index_t preview_limit = 5'000'000;

        struct Sample {
            GEO::vec3 xyz;
            GEO::vec3 uvw;
        };

        /// Snap only in parameter space, never move an input vertex.
        [[nodiscard]] double snap(const double value) {
            const double integer = std::round(value);
            return std::abs(value - integer) <= grid_tolerance ? integer : value;
        }

        /// Interpolate a point where the chosen coordinate crosses an integer plane.
        [[nodiscard]] Sample intersect(
            const Sample& a,
            const Sample& b,
            int axis,
            double level
            ) {
            const double t = (level - a.uvw[axis]) / (b.uvw[axis] - a.uvw[axis]);
            Sample point;
            for (int k = 0; k < 3; ++k) {
                point.xyz[k] = std::lerp(a.xyz[k], b.xyz[k], t);
                point.uvw[k] = std::lerp(a.uvw[k], b.uvw[k], t);
            }
            point.uvw[axis] = level;
            return point;
        }

        /// Intersect the convex hull of up to four samples with one grid plane.
        /// A tetrahedron yields at most four points. For a planar quadrilateral
        /// the diagonals may add interior samples, which do not change extrema.
        [[nodiscard]] int slice(
            const std::array<Sample, 4>& points,
            int count,
            int axis,
            double level,
            std::array<Sample, 4>& hits
            ) {
            int size = 0;
            for (int i = 0; i < count; ++i) {
                const double a = points[i].uvw[axis];
                if (a == level)
                    hits[size++] = points[i];
                for (int j = 0; j < i; ++j) {
                    const double b = points[j].uvw[axis];
                    if ((a < level && b > level) || (a > level && b < level))
                        hits[size++] = intersect(points[i], points[j], axis, level);
                }
            }
            return size;
        }

        /// Each chart owns its grid-point dictionary, including points on its boundary.
        class Wireframe {
        public:
            GEO::Mesh mesh;
            GEO::Attribute<GEO::index_t> grid_point{mesh.vertices.attributes(), "is_grid_point"};
            GEO::Attribute<GEO::index_t> grid_axis{mesh.edges.attributes(), "grid_axis"};

            void append(const std::array<Sample, 4>& tet) {
                vertices_.clear();
                for (int axis = 0; axis < 3; ++axis) {
                    const int first = (axis + 1) % 3;
                    const int second = (axis + 2) % 3;
                    const auto [low, high] =
                        std::minmax_element(tet.begin(), tet.end(), [first](const Sample& a, const Sample& b) {
                            return a.uvw[first] < b.uvw[first];
                        });
                    for (double i = std::ceil(low->uvw[first]); i <= high->uvw[first]; ++i) {
                        if (++planes_ > preview_limit)
                            too_large();
                        std::array<Sample, 4> polygon;
                        const int count = slice(tet, 4, first, i, polygon);
                        if (!count)
                            continue;
                        double minimum = std::numeric_limits<double>::infinity(), maximum = -minimum;
                        for (int k = 0; k < count; ++k) {
                            const double coordinate = snap(polygon[k].uvw[second]);
                            polygon[k].uvw[second] = coordinate;
                            minimum = std::min(minimum, coordinate);
                            maximum = std::max(maximum, coordinate);
                        }
                        for (double j = std::ceil(minimum); j <= maximum; ++j) {
                            if (++lines_ > preview_limit)
                                too_large();
                            std::array<Sample, 4> hits;
                            const int size = slice(polygon, count, second, j, hits);
                            if (!size)
                                continue;
                            const auto [a, b] = std::minmax_element(
                                hits.begin(), hits.begin() + size,
                                [axis](const Sample& p, const Sample& q) { return p.uvw[axis] < q.uvw[axis]; });
                            segment(*a, *b, axis);
                        }
                    }
                }
            }

        private:
            [[noreturn]] static void too_large() {
                LOG::Fail(std::length_error("Integer grid preview exceeds five million samples. Reduce UVW scale."));
            }

            /// An endpoint with a fractional varying coordinate belongs to only one line.
            GEO::index_t vertex(const Sample& point, bool integer) {
                if (integer) {
                    const std::array<double, 3> key{point.uvw.x, point.uvw.y, point.uvw.z};
                    const auto [it, inserted] = vertices_.try_emplace(key, mesh.vertices.nb());
                    if (!inserted)
                        return it->second;
                }
                if (mesh.vertices.nb() >= preview_limit)
                    too_large();
                const auto id = mesh.vertices.create_vertex(point.xyz);
                grid_point[id] = integer ? 1 : 0;
                return id;
            }

            /// Clip endpoints are ordered by the varying parameter, not world position.
            void segment(Sample a, Sample b, int axis) {
                const double low = a.uvw[axis] = snap(a.uvw[axis]);
                const double high = b.uvw[axis] = snap(b.uvw[axis]);
                if (low == high) {
                    if (low == std::round(low))
                        vertex(a, true);
                    return;
                }
                if (high - low > preview_limit)
                    too_large();
                auto previous = vertex(a, low == std::round(low));
                const auto connect = [&](GEO::index_t next) {
                    if (mesh.edges.nb() >= preview_limit)
                        too_large();
                    grid_axis[mesh.edges.create_edge(previous, next)] = static_cast<GEO::index_t>(axis);
                    previous = next;
                };
                for (double level = std::floor(low) + 1; level < high; ++level)
                    connect(vertex(intersect(a, b, axis, level), true));
                connect(vertex(b, high == std::round(high)));
            }

            std::map<std::array<double, 3>, GEO::index_t> vertices_;
            GEO::index_t planes_ = 0, lines_ = 0;
        };

        /// Compare the two charts at the same physical vertices, regardless of
        /// local winding. Keep cut geometry separate from grid line endpoints.
        void append_cut_faces(
            const GEO::Mesh& mesh,
            const GEO::Attribute<GEO::vec3>& uvw,
            Wireframe& wire,
            GEO::Attribute<GEO::index_t>& vertex_cell
            ) {
            const auto& cells = mesh.cells;
            using Triangle = std::array<GEO::index_t, 3>;
            std::map<Triangle, GEO::index_t> owners;
            GEO::Attribute<GEO::index_t> first(wire.mesh.facets.attributes(), "cell_index");
            GEO::Attribute<GEO::index_t> second(wire.mesh.facets.attributes(), "adjacent_cell_index");
            const auto parameter = [&](const GEO::index_t cell, const GEO::index_t vertex) -> const GEO::vec3& {
                GEO::index_t local = 0;
                while (local < 3 && cells.vertex(cell, local) != vertex) ++local;
                return uvw[cells.corner(cell, local)];
            };
            for (const auto cell : cells) {
                for (GEO::index_t f = 0; f < 4; ++f) {
                    Triangle face;
                    for (GEO::index_t j = 0; j < 3; ++j)
                        face[j] = cells.facet_vertex(cell, f, j);
                    auto key = face;
                    std::sort(key.begin(), key.end());
                    const auto [it, inserted] = owners.emplace(key, cell);
                    if (inserted) continue;
                    const auto other = it->second;
                    if (other == GEO::NO_CELL || other == cell)
                        LOG::Fail(std::invalid_argument("Invalid or non-manifold tetrahedral face"));
                    it->second = GEO::NO_CELL;
                    bool cut = false;
                    for (const auto v : face) {
                        const auto difference = parameter(cell, v) - parameter(other, v);
                        for (GEO::index_t k = 0; k < 3; ++k)
                            cut |= std::abs(difference[k]) > grid_tolerance;
                    }
                    if (!cut) continue;

                    if (wire.mesh.vertices.nb() > preview_limit - 3)
                        LOG::Fail(std::length_error("Cut faces exceed the integer grid preview limit"));
                    const auto base = wire.mesh.vertices.nb();
                    for (const auto v : face) {
                        GEO::vec3 xyz;
                        for (GEO::index_t k = 0; k < 3; ++k)
                            xyz[k] = mesh.vertices.single_precision()
                                ? mesh.vertices.single_precision_point_ptr(v)[k]
                                : mesh.vertices.point_ptr(v)[k];
                        const auto id = wire.mesh.vertices.create_vertex(xyz);
                        wire.grid_point[id] = 0;
                        vertex_cell[id] = cell;
                    }
                    const auto facet = wire.mesh.facets.create_triangle(base, base + 1, base + 2);
                    first[facet] = cell;
                    second[facet] = other;
                }
            }
        }
    }

    void extract_integer_grid(
        const GEO::Mesh& mesh,
        GEO::Attribute<GEO::vec3>& uvw,
        GEO::Mesh& output,
        const bool include_cut_faces
        ) {
        if (&mesh == &output || mesh.vertices.dimension() != 3 || !mesh.cells.are_simplices() || !uvw.is_bound() ||
            uvw.manager() != &mesh.cell_corners.attributes() ||
            uvw.size() != mesh.cell_corners.nb())
            LOG::Fail(std::invalid_argument("Expected a tetrahedral mesh, corner UVW triples and distinct output"));

        Wireframe wire;
        GEO::Attribute<GEO::index_t> vertex_cell(wire.mesh.vertices.attributes(), "cell_index");
        GEO::Attribute<GEO::index_t> edge_cell(wire.mesh.edges.attributes(), "cell_index");
        GEO::index_t skipped = 0;
        for (const auto cell : mesh.cells) {
            std::array<Sample, 4> tet;
            for (GEO::index_t i = 0; i < 4; ++i) {
                const auto v = mesh.cells.vertex(cell, i);
                const auto corner = mesh.cells.corner(cell, i);
                if (v >= mesh.vertices.nb())
                    LOG::Fail(std::invalid_argument("Invalid tetrahedron vertex"));
                for (int k = 0; k < 3; ++k) {
                    const double x = mesh.vertices.single_precision()
                        ? mesh.vertices.single_precision_point_ptr(v)[k]
                        : mesh.vertices.point_ptr(v)[k];
                    const double u = uvw[corner][k];
                    if (!std::isfinite(x) || !std::isfinite(u))
                        LOG::Fail(std::invalid_argument("Nonfinite integer grid input"));
                    if (std::abs(u) >= 0x1p52)
                        LOG::Fail(std::length_error("UVW magnitude exceeds safe integer sampling range"));
                    tet[i].xyz[k] = x;
                    tet[i].uvw[k] = snap(u);
                }
            }
            const GEO::vec3 a = tet[1].uvw - tet[0].uvw;
            const GEO::vec3 b = tet[2].uvw - tet[0].uvw;
            const GEO::vec3 c = tet[3].uvw - tet[0].uvw;
            const double scale = std::max({GEO::length(a), GEO::length(b), GEO::length(c)});
            if (std::abs(GEO::dot(a, GEO::cross(b, c))) <= 1e-14 * scale * scale * scale) {
                ++skipped;
                continue;
            }
            const auto first_vertex = wire.mesh.vertices.nb();
            const auto first_edge = wire.mesh.edges.nb();
            wire.append(tet);
            for (auto v = first_vertex; v < wire.mesh.vertices.nb(); ++v)
                vertex_cell[v] = cell;
            for (auto e = first_edge; e < wire.mesh.edges.nb(); ++e)
                edge_cell[e] = cell;
        }
        if (skipped)
            LOG::WARN("Skipped {} singular UVW charts in the integer grid preview.", skipped);
        if (include_cut_faces) append_cut_faces(mesh, uvw, wire, vertex_cell);
        output.copy(wire.mesh, true);
    }
}
