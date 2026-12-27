#pragma once

#include <geolio/common/log.h>
#include <geolio/directional/nrosy_field.h>
#include <geolio/geobox/application/base_application.h>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace geolio::geobox
{
    /// Generate an N-fold tangent field on the original triangle facets.
    class NRosyFieldApplication : public BaseApplication {
    public:
        explicit NRosyFieldApplication(ApplicationObjects& objects)
            : BaseApplication("N-RoSy Field", objects) {
            menu_tooltip_ = "Generate rotationally symmetric tangent directions on triangles.";
            references_ = {
                {"Mixed-Integer Quadrangulation\n"
                 "David Bommes, Henrik Zimmer and Leif Kobbelt. ACM TOG 28(3), Article 77, 2009.",
                 "DOI 10.1145/1531326.1531383", "https://doi.org/10.1145/1531326.1531383"}
            };
            reference_note_ = "The field stage supports any positive symmetry order. Each connected "
                              "component starts from the first edge of its first triangle.";
        }

    protected:
        /// Require a real facet domain for attachment. The solver uses existing facet adjacency.
        [[nodiscard]] static bool accepts(const GEO::Mesh& mesh) {
            const auto dimension = mesh.vertices.dimension();
            return mesh.facets.nb() && mesh.facets.are_simplices() && (dimension == 2 || dimension == 3);
        }

        /// DirectionalObject indexes its packed XYZ buffer with GEO::index_t.
        [[nodiscard]] bool valid_settings(const GEO::Mesh& mesh) const {
            return degree_ > 0 && std::isfinite(angle_degrees_) && mesh.facets.nb() &&
                   static_cast<std::size_t>(degree_) <=
                       std::numeric_limits<GEO::index_t>::max() / 3 / mesh.facets.nb();
        }

        void draw_window_contents() override {
            if (draw_mesh_selector(selected_mesh_, accepts)) {
                error_.clear();
            }
            const auto source = selected_mesh_.lock();
            if (!source) {
                ImGui::TextWrapped("Select a triangle surface.");
                return;
            }
            ImGui::PushItemWidth(slider_width_);
            ImGui::InputInt("Symmetry order", &degree_);
            ImGui::InputDouble("Anchor angle (degrees)", &angle_degrees_, 0., 0., "%.6g");
            ImGui::Checkbox("Use two-pass LDLT instead of CoMISo", &use_ldlt_);
            ImGui::PopItemWidth();
            const bool valid = valid_settings(source->mesh());
            if (!valid) {
                ImGui::TextWrapped("Use a finite angle and a positive order that fits the field buffer.");
            }
            ImGui::BeginDisabled(!valid);
            if (ImGui::Button("Perform", ImVec2(-1.0f, 0.0f))) {
                perform(source);
            }
            ImGui::EndDisabled();
            if (!error_.empty()) {
                ImGui::TextWrapped("%s", error_.c_str());
            }
        }

        /// Convert float coordinates on a private copy. Publish only after successful attachment.
        void perform(const std::shared_ptr<MeshObject>& source) {
            error_.clear();
            if (!source || !accepts(source->mesh()) || !valid_settings(source->mesh())) {
                error_ = "Check the triangle mesh, symmetry order and anchor angle.";
                return;
            }
            try {
                const GEO::Mesh* mesh = &source->mesh();
                GEO::Mesh converted;
                if (mesh->vertices.single_precision()) {
                    converted.copy(*mesh, false);
                    converted.vertices.set_double_precision();
                    mesh = &converted;
                }
                NRosyField field(*mesh);
                field.degree = degree_;
                if (use_ldlt_) {
                    field.solver = NRosyField::Solver::SimplicialLDLT;
                }
                field.anchor_components(angle_degrees_ * (std::numbers::pi / 180.0));
                std::vector<double> frames(field.frame_value_count());
                field.compute_frames(frames.data());
                const auto result = std::make_shared<DirectionalObject>(
                    result_name(application_name_, source->name()), "", static_cast<GEO::index_t>(degree_), frames);
                if (!result->attach_to(source, GEO::MESH_FACETS)) {
                    error_ = "Cannot attach N-RoSy directions to the mesh facets.";
                    return;
                }
                objects_.push_back(result);
            } catch (const std::exception& error) {
                error_ = error.what();
            }
        }

        int degree_ = 4;
        double angle_degrees_ = 0.0;
        bool use_ldlt_ = false;
        std::string error_;

    private:
        std::weak_ptr<MeshObject> selected_mesh_;
    };
}
