//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/11/1.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#ifndef GEOLIO_MIXED_INTEGER_QUADRANGULATION_APPLICATION_H
#define GEOLIO_MIXED_INTEGER_QUADRANGULATION_APPLICATION_H
#include <geolio/geobox/application/base_application.h>
#include <geolio/geobox/object/mesh_object.h>
#include <geolio/common/log.h>
#include <geolio/MIQ/miq.h>

namespace geolio::geobox
{
    class MixedIntegerQuadratulationApplication : public BaseApplication {
    public:
        explicit MixedIntegerQuadratulationApplication(ApplicationObjects& objects)
            : BaseApplication("mixed integer quadrangulation", objects)
        {
            menu_tooltip_ = "Compute a quad-aligned UV parameterization of a triangle mesh.";
            references_ = {
                {"Mixed-Integer Quadrangulation\n"
                 "David Bommes, Henrik Zimmer and Leif Kobbelt. ACM TOG 28(3), Article 77, 2009.",
                 "DOI 10.1145/1531326.1531383", "https://doi.org/10.1145/1531326.1531383"}
            };
            reference_note_ = "The libigl/CoMISo implementation uses a supplied frame field or computes "
                              "a 4-RoSy cross field to guide the UV grid.";
        }

    protected:
        void draw_window_contents() override {
            // The mesh picker, offering the meshes this application accepts.
            const bool selection_changed = draw_mesh_selector(
                selected_mesh_object_,
                [](const GEO::Mesh& mesh) {
                    return mesh.facets.nb() > 0 && mesh.facets.are_simplices();
                });

            ImGui::Separator();

            ImGui::BeginDisabled(selected_mesh_object_.expired());
            if (const auto mesh_object = selected_mesh_object_.lock();
                mesh_object != nullptr
                ) {
                {
                    ImGui::Checkbox("Use frame field", &use_precomputed_frame_field_);
                    if (ImGui::IsItemHovered())
                        ImGui::SetTooltip("Use a precomputed frame field, or automatically compute 4-RoSy directional field");
                    if (use_precomputed_frame_field_) {
                        draw_directional_selector(
                            selected_directional_object_,
                            [&mesh_object](const DirectionalObject& directional) {
                                return directional.attached() &&
                                       directional.subelements() == GEO::MESH_FACETS &&
                                       directional.attached_mesh() == &(mesh_object->mesh());
                            });
                    }
                }

                ImGui::Separator();

                {
                    ImGui::SetNextItemWidth(slider_width_);
                    ImGui::DragFloat("Scale", &scale_, 0.001, 0.001, 1e8);
                }

                ImGui::Separator();

                {
                    ImGui::Checkbox("Snap boundary", &snap_boundary_);
                }

                ImGui::Separator();

                const auto& mesh = mesh_object->mesh();
                if (ImGui::Button("Perform", ImVec2(-1.0f, 0.0f))) {
                    perform(mesh);
                    mesh_object->set_painting_mode(PaintingMode::TEXTURE);
                }
            }
            ImGui::EndDisabled();
        }

        void perform(const GEO::Mesh& mesh) const {
            LOG::TRACE("{}({})", application_name_, __FUNCTION__);

            GEO::Attribute<double> mesh_fc_uv;
            mesh_fc_uv.bind_if_is_defined(mesh.facet_corners.attributes(), "tex_coord");
            if (mesh_fc_uv.is_bound() && mesh_fc_uv.dimension() != 2)
                mesh_fc_uv.destroy();
            if (!mesh_fc_uv.is_bound())
                mesh_fc_uv.create_vector_attribute(mesh.facet_corners.attributes(), "tex_coord", 2);
            assert(mesh_fc_uv.is_bound());

            MixedIntegerQuadrangulation miq(mesh, mesh_fc_uv);
            miq.scale = scale_;
            if (snap_boundary_)
                miq.set_snap_boundary();

            const bool output_cross = !use_precomputed_frame_field_;
            if (use_precomputed_frame_field_) {
                const auto directional_object = selected_directional_object_.lock();
                if (directional_object != nullptr) {
                    miq.initialize_cross_field(
                        directional_object->vectors_nb_per_element(),
                        directional_object->frames());
                }
            }
            miq.compute();

            /* Create directional object */
            if (output_cross) {
                std::vector<double> out_cross;
                miq.get_cross_field(out_cross);
                const auto directional_object = std::make_shared<DirectionalObject>(
                    "cross field", "", 2, out_cross);

                // The cross field lives on the facets it was computed on: an
                // unattached field has nothing to be drawn on and stays invisible
                // (see DirectionalObject::draw_scene()), until its properties are
                // opened -- that panel is the only other place that attaches, so
                // the field only appeared once the object was picked in the list.
                // Attach it here, so that it shows up as soon as it is created.
                const auto mesh_object = selected_mesh_object_.lock();
                if (mesh_object == nullptr ||
                    !directional_object->attach_to(mesh_object, GEO::MESH_FACETS)) {
                    LOG::ERROR(
                        "The computed cross field does not describe the facets of "
                        "`{}`: it is left out of the scene.",
                        mesh_object != nullptr ? mesh_object->name() : "");
                    return;
                }
                objects_.push_back(directional_object);
            }

            LOG::INFO("Done {}({})!", application_name_, __FUNCTION__);
        }

        /** The mesh object picked with draw_mesh_selector(). */
        std::weak_ptr<MeshObject> selected_mesh_object_;

        bool use_precomputed_frame_field_ = false;
        std::weak_ptr<DirectionalObject> selected_directional_object_;

        float scale_ = 30.0;
        bool snap_boundary_ = true;
    };
}

#endif //GEOLIO_MIXED_INTEGER_QUADRANGULATION_APPLICATION_H
