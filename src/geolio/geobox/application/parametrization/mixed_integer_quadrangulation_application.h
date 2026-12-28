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
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace geolio::geobox
{
    class MixedIntegerQuadratulationApplication : public BaseApplication {
    public:
        explicit MixedIntegerQuadratulationApplication(ApplicationObjects& objects)
            : BaseApplication("Mixed Integer Quadrangulation", objects)
        {
            menu_tooltip_ = "Compute a quad-aligned UV parameterization of a triangle mesh.";
            references_ = {
                {"Mixed-Integer Quadrangulation\n"
                 "David Bommes, Henrik Zimmer and Leif Kobbelt. ACM TOG 28(3), Article 77, 2009.",
                 "DOI 10.1145/1531326.1531383", "https://doi.org/10.1145/1531326.1531383"},
                {"Volume Parametrization Quantization for Hexahedral Meshing\n"
                 "H. Brückler, D. Bommes and M. Campen. ACM TOG 41(4), Article 60, 2022.",
                 "DOI 10.1145/3528223.3530123", "https://doi.org/10.1145/3528223.3530123"}
            };
            reference_note_ = "This CoMISo-based parameterization requires a cross field on the selected "
                              "mesh's triangles. A single direction per facet defines its orthogonal partner. "
                              "The three constraint modes adapt Fig. 2 of Brückler et al. to surface UVs.";
        }

    protected:
        [[nodiscard]] static bool accepts(const GEO::Mesh& mesh) {
            const auto dimension = mesh.vertices.dimension();
            return (dimension == 2 || dimension == 3) && mesh.facets.nb() && mesh.facets.are_simplices();
        }

        /// MIQ reads the first two directions, or completes one supplied direction.
        [[nodiscard]] static bool compatible(
            const GEO::Mesh& mesh,
            const DirectionalObject& field
            ) {
            const auto count = field.vectors_nb_per_element();
            return field.attached_mesh() == &mesh && field.subelements() == GEO::MESH_FACETS &&
                   count > 0 && field.nb_frames() == mesh.facets.nb() &&
                   field.vectors().size() == std::size_t{3} * count * mesh.facets.nb() &&
                   field.vectors().size() <= std::numeric_limits<GEO::index_t>::max();
        }

        void draw_window_contents() override {
            if (draw_mesh_selector(selected_mesh_object_, accepts)) {
                selected_directional_object_.reset();
                message_.clear();
            }
            const auto source = selected_mesh_object_.lock();
            if (!source)
                return;

            if (draw_directional_selector(selected_directional_object_, [&](const DirectionalObject& field) {
                return compatible(source->mesh(), field);
            })) message_.clear();
            if (selected_directional_object_.expired())
                return;

            ImGui::Separator();
            ImGui::SetNextItemWidth(slider_width_);
            ImGui::DragFloat("Scale", &scale_, 0.001f, 0.001f, 1e8f);
            ImGui::Combo("Constraints", &mode_, "Seamless\0Grid automorphism\0Integer grid map\0");
            if (mode_ == static_cast<int>(MixedIntegerQuadrangulation::Mode::IntegerGridMap)) {
                ImGui::TextWrapped("Boundary edges snap to integer grid lines and singular vertices to grid points.");
            } else {
                if (mode_ == static_cast<int>(MixedIntegerQuadrangulation::Mode::Seamless)) {
                    ImGui::TextWrapped("Seam translations can be fractional.");
                } else {
                    ImGui::TextWrapped("Seam translations are integers.");
                }
                ImGui::Checkbox("Align boundary", &align_boundary_);
                if (ImGui::IsItemHovered()) {
                    ImGui::SetTooltip("Keep U or V constant along each boundary edge, allowing fractional values.");
                }
                ImGui::Checkbox("Align singular vertices", &align_singular_vertices_);
                if (ImGui::IsItemHovered()) {
                    ImGui::SetTooltip("Snap both UV coordinates of interior singular vertices to integers.");
                }
            }
            ImGui::Separator();
            if (ImGui::Button("Perform", ImVec2(-1.0f, 0.0f)))
                perform(*source);
            if (!message_.empty())
                ImGui::TextWrapped("%s", message_.c_str());
        }

        /// Require a live attachment even on direct calls. Stage UVs separately so errors
        /// leave the existing UVs, connectivity and painting mode unchanged.
        void perform(MeshObject& source) {
            message_.clear();
            const auto field = selected_directional_object_.lock();
            if (!accepts(source.mesh()) || !field || !compatible(source.mesh(), *field)) {
                message_ = "Select a cross field on this mesh's triangles.";
                return;
            }
            if (!std::isfinite(scale_) || scale_ <= 0) {
                message_ = "Scale must be finite and positive.";
                return;
            }

            try {
                constexpr auto name = "tex_coord";
                auto& attributes = source.mesh().facet_corners.attributes();
                const bool exists = attributes.is_defined(name);
                if (exists && !GEO::Attribute<double>::is_defined(attributes, name, 2))
                    LOG::Fail(std::invalid_argument("Incompatible facet corner tex_coord attribute."));

                GEO::Mesh converted;
                if (source.mesh().vertices.single_precision()) {
                    converted.copy(source.mesh(), false);
                    converted.vertices.set_double_precision();
                }
                const GEO::Mesh& mesh = source.mesh().vertices.single_precision() ? converted : source.mesh();

                const auto count = field->vectors_nb_per_element();
                for (const auto f : mesh.facets) {
                    const double* values = field->frames() + std::size_t{3} * count * f;
                    for (GEO::index_t k = 0; k < count && k < 2; ++k) {
                        const double* axis = values + 3 * k;
                        const double length = std::hypot(axis[0], axis[1], axis[2]);
                        if (!std::isfinite(length) || length == 0)
                            LOG::Fail(std::invalid_argument("Invalid MIQ cross field direction."));
                    }
                }

                GEO::AttributesManager scratch;
                scratch.resize(mesh.facet_corners.nb());
                GEO::Attribute<double> uv;
                uv.create_vector_attribute(scratch, name, 2);
                MixedIntegerQuadrangulation miq(mesh, uv);
                miq.scale = scale_;
                miq.mode = static_cast<MixedIntegerQuadrangulation::Mode>(mode_);
                miq.align_boundary = align_boundary_;
                miq.align_singular_vertices = align_singular_vertices_;
                miq.initialize_cross_field(count, field->frames());
                miq.compute();

                const auto size = std::size_t{2} * uv.size();
                if (!std::all_of(uv.data(), uv.data() + size, [](double v) { return std::isfinite(v); }))
                    LOG::Fail(std::runtime_error("MIQ returned nonfinite texture coordinates."));
                GEO::Attribute<double> output;
                if (exists)
                    output.bind(attributes, name);
                else
                    output.create_vector_attribute(attributes, name, 2);
                std::copy_n(uv.data(), size, output.data());
                source.mesh_changed();
                source.set_painting_mode(PaintingMode::TEXTURE);
            } catch (const std::exception& error) {
                message_ = error.what();
            }
        }

        std::weak_ptr<MeshObject> selected_mesh_object_;
        std::weak_ptr<DirectionalObject> selected_directional_object_;
        std::string message_;
        float scale_ = 30.0f;
        // Preserve the panel's previous default of snapping boundaries and singularities.
        int mode_ = static_cast<int>(MixedIntegerQuadrangulation::Mode::IntegerGridMap);
        bool align_boundary_ = false;
        bool align_singular_vertices_ = false;
    };
}

#endif //GEOLIO_MIXED_INTEGER_QUADRANGULATION_APPLICATION_H
