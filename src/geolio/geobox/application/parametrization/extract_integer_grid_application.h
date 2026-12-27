#pragma once
#include "integer_grid_preview.h"
#include <geolio/geobox/application/base_application.h>

namespace geolio::geobox
{
    /// Visualize existing cell-corner charts without solving or changing their values.
    class ExtractIntegerGridApplication : public BaseApplication {
    public:
        explicit ExtractIntegerGridApplication(ApplicationObjects& objects)
            : BaseApplication("Extract Integer Grid", objects) {
            menu_tooltip_ = "Extract integer grid lines and points from a tetrahedral UVW map.";
            reference_note_ = "Select three doubles or one vec3 per cell corner. Each tetrahedron "
                              "is clipped independently so chart seams remain separate.";
        }

    protected:
        static bool compatible(const MeshObject::AttributeInfo& attribute) {
            return attribute.subelements == GEO::MESH_CELL_CORNERS &&
                   ((attribute.holds<double>() && attribute.dimension == 3) ||
                    (attribute.holds<GEO::vec3>() && attribute.dimension == 1));
        }

        void draw_window_contents() override {
            if (draw_mesh_selector(selected_mesh_, accepts_integer_grid_mesh)) {
                selected_uvw_ = {};
                message_.clear();
            }
            const auto source = selected_mesh_.lock();
            if (!source) return;
            if (draw_attribute_selector(selected_uvw_, *source, compatible, "UVW"))
                message_.clear();
            if (selected_uvw_.subelements == GEO::MESH_NONE) return;
            ImGui::Checkbox("Include cut faces", &include_cut_faces_);
            if (ImGui::IsItemHovered())
                ImGui::SetTooltip("Show interior triangles where the UVW coordinates differ across the face.");
            ImGui::TextWrapped("New wireframe colored by edges.grid_axis (0 = U, 1 = V, 2 = W).");
            if (ImGui::Button("Perform", ImVec2(-1, 0))) perform(source);
            if (!message_.empty()) ImGui::TextWrapped("%s", message_.c_str());
        }

        /// Recheck the live store before binding so a stale selection never creates an attribute.
        void perform(const std::shared_ptr<MeshObject>& source) {
            if (!source || !accepts_integer_grid_mesh(source->mesh()) || !compatible(selected_uvw_)) {
                message_ = "Select a tetrahedral mesh and a cell-corner UVW attribute.";
                return;
            }
            try {
                const auto& mesh = source->mesh();
                auto& attributes = mesh.cell_corners.attributes();
                const auto& name = selected_uvw_.name;
                const auto title = result_name("Integer Grid", source->name());
                GEO::Attribute<GEO::vec3> uvw;
                if (!uvw.bind_if_is_defined(attributes, name)) {
                    message_ = "The selected UVW attribute is no longer available.";
                    return;
                }
                const auto grid = make_integer_grid_preview(mesh, uvw, title, include_cut_faces_);
                if (!grid) {
                    message_ = "No integer grid points or lines in these charts.";
                    return;
                }
                message_ = "Grid vertices: " + std::to_string(grid->mesh().vertices.nb()) +
                           ". Grid edges: " + std::to_string(grid->mesh().edges.nb());
                if (include_cut_faces_)
                    message_ += " Cut faces: " + std::to_string(grid->mesh().facets.nb());
                objects_.push_back(grid);
                source->set_visible(false);
            } catch (const std::exception& error) {
                message_ = error.what();
            }
        }

        std::weak_ptr<MeshObject> selected_mesh_;
        MeshObject::AttributeInfo selected_uvw_;
        bool include_cut_faces_ = false;
        std::string message_;
    };
}
