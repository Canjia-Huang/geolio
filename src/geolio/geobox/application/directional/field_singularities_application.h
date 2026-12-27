#pragma once
#include <geolio/directional/field_singularities.h>
#include <geolio/geobox/application/base_application.h>
#include <geolio/geobox/object/vertex_position.h>
#include <geolio/common/log.h>
#include <stdexcept>

namespace geolio::geobox
{
    /// Extract indexed singularities without solving a parametrization.
    class FieldSingularitiesApplication : public BaseApplication {
    public:
        explicit FieldSingularitiesApplication(ApplicationObjects& objects)
            : BaseApplication("Field Singularities", objects) {
            menu_tooltip_ = "Show singular edges of a frame field or singular points of a cross field.";
            references_ = {
                {"CubeCover – Parameterization of 3D Volumes\nM. Nieser, U. Reitebuch and K. Polthier. "
                 "Computer Graphics Forum 30(5), 1397–1406, 2011.",
                 "DOI 10.1111/j.1467-8659.2011.02014.x", "https://doi.org/10.1111/j.1467-8659.2011.02014.x"},
                {"Mixed-Integer Quadrangulation\nD. Bommes, H. Zimmer and L. Kobbelt. ACM TOG 28(3), Article 77, 2009.",
                 "DOI 10.1145/1531326.1531383", "https://doi.org/10.1145/1531326.1531383"}
            };
            reference_note_ = "Indices are signed turns (1/4 = 90 degrees). "
                              "Boundary edges compare transported normal axes. Surface indices exclude boundary points.";
        }

    protected:
        static bool accepts(const GEO::Mesh& mesh) {
            const auto dimension = mesh.vertices.dimension();
            return (dimension == 3 && mesh.cells.nb() && mesh.cells.are_simplices()) ||
                   ((dimension == 2 || dimension == 3) && mesh.facets.nb() && mesh.facets.are_simplices());
        }

        static bool compatible(const GEO::Mesh& mesh, const DirectionalObject& field) {
            if (field.attached_mesh() != &mesh) return false;
            const auto axes = field.vectors_nb_per_element();
            if (field.subelements() == GEO::MESH_CELLS)
                return mesh.vertices.dimension() == 3 && mesh.cells.nb() && mesh.cells.are_simplices() &&
                       axes == 3 && field.vectors().size() == std::size_t{9} * mesh.cells.nb();
            return field.subelements() == GEO::MESH_FACETS && mesh.facets.nb() && mesh.facets.are_simplices() &&
                   axes >= 1 && axes <= 4 && field.vectors().size() == std::size_t{3} * axes * mesh.facets.nb();
        }

        void draw_window_contents() override {
            if (draw_mesh_selector(selected_mesh_, accepts)) {
                selected_field_.reset();
                message_.clear();
            }
            const auto source = selected_mesh_.lock();
            if (!source) return;
            if (draw_directional_selector(selected_field_, [&](const DirectionalObject& field) {
                return compatible(source->mesh(), field);
            })) message_.clear();
            const auto field = selected_field_.lock();
            if (!field) return;
            if (field->subelements() == GEO::MESH_CELLS) {
                ImGui::Checkbox("Include boundary singular edges", &include_boundary_);
                ImGui::TextWrapped("Output: edges.singular_index and edges.is_boundary (0 interior, 1 boundary).");
                ImGui::TextWrapped("vertices.is_singular marks chain endpoints and junctions.");
            } else {
                ImGui::TextUnformatted("Output: vertices.singular_index");
            }
            if (ImGui::Button("Perform", ImVec2(-1, 0))) perform(source);
            if (!message_.empty()) ImGui::TextWrapped("%s", message_.c_str());
        }

        /// Mark endpoints of maximal chains on the extracted graph. A degree-two
        /// vertex continues a chain, including every vertex on a simple cycle.
        static void mark_chain_endpoints(GEO::Mesh& graph) {
            GEO::Attribute<GEO::index_t> singular(graph.vertices.attributes(), "is_singular");
            singular.fill(0);
            for (const auto edge : graph.edges) {
                ++singular[graph.edges.vertex(edge, 0)];
                ++singular[graph.edges.vertex(edge, 1)];
            }
            for (const auto v : graph.vertices)
                singular[v] = singular[v] == 1 || singular[v] > 2 ? 1 : 0;
        }

        /// Build a compact mesh privately. Preserve the scene on failure or empty output.
        void perform(const std::shared_ptr<MeshObject>& source) {
            const auto field = selected_field_.lock();
            if (!source || !accepts(source->mesh()) || !field || !compatible(source->mesh(), *field)) {
                message_ = "Select a compatible field on this mesh.";
                return;
            }
            try {
                const auto& mesh = source->mesh();
                const bool volume = field->subelements() == GEO::MESH_CELLS;
                GEO::Mesh result;
                GEO::Attribute<GEO::index_t> original(result.vertices.attributes(), "source_vertex");
                GEO::Attribute<double> index(volume ? result.edges.attributes() : result.vertices.attributes(),
                                             "singular_index");
                const auto add_vertex = [&](const GEO::index_t v) {
                    double xyz[3];
                    mesh_vertex_position(mesh, v, xyz);
                    const auto id = result.vertices.create_vertex(xyz);
                    original[id] = v;
                    return id;
                };
                if (volume) {
                    const auto edges = frame_field_singularities(mesh, field->vectors(), include_boundary_);
                    GEO::Attribute<GEO::index_t> boundary(result.edges.attributes(), "is_boundary");
                    std::vector<GEO::index_t> ids(mesh.vertices.nb(), GEO::NO_VERTEX);
                    for (const auto& edge : edges) {
                        const auto [a, b] = edge.vertices;
                        if (ids[a] == GEO::NO_VERTEX) ids[a] = add_vertex(a);
                        if (ids[b] == GEO::NO_VERTEX) ids[b] = add_vertex(b);
                        const auto id = result.edges.create_edge(ids[a], ids[b]);
                        index[id] = edge.index;
                        boundary[id] = edge.is_boundary ? 1 : 0;
                    }
                    mark_chain_endpoints(result);
                } else {
                    const auto points = cross_field_singularities(mesh, field->vectors(), field->vectors_nb_per_element());
                    for (const auto& point : points)
                        index[add_vertex(point.vertex)] = point.index;
                }
                if (!result.vertices.nb()) {
                    message_ = volume && include_boundary_ ? "No singularities found." : "No interior singularities found.";
                    return;
                }
                const auto name = result_name(volume ? "Singular Edges" : "Singular Points", source->name());
                const auto output = std::make_shared<MeshObject>(name, "", result);
                if (!output->display_attribute(volume ? "edges.singular_index" : "vertices.singular_index"))
                    LOG::Fail(std::runtime_error("Cannot display singular indices"));
                if (!volume) output->set_vertex_marker_size(0.015f * source->bbox_diagonal());
                message_ = std::to_string(index.size()) + (volume ? " singular edges." : " singular points.");
                objects_.push_back(output);
                field->set_visible(false);
                if (volume) source->set_visible(false);
            } catch (const std::exception& error) {
                message_ = error.what();
            }
        }

        std::weak_ptr<MeshObject> selected_mesh_;
        std::weak_ptr<DirectionalObject> selected_field_;
        bool include_boundary_ = true;
        std::string message_;
    };
}
