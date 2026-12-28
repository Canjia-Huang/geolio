//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/11/1.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#ifndef GEOLIO_MIXED_INTEGER_QUADRANGULATION_APPLICATION_H
#define GEOLIO_MIXED_INTEGER_QUADRANGULATION_APPLICATION_H
#include <geolio/geobox/application/base_application.h>
#include <geolio/geobox/object/mesh_object.h>
#include <geolio/common/log.h>
#include <geolio/MIQ/optimized_miq.h>
#include <memory>
#include <sstream>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace geolio::geobox
{
    class MixedIntegerQuadratulationApplication : public BaseApplication {
    public:
        explicit MixedIntegerQuadratulationApplication(ApplicationObjects& objects)
            : MixedIntegerQuadratulationApplication(objects, "Mixed integer quadrangulation") {}

    protected:
        MixedIntegerQuadratulationApplication(ApplicationObjects& objects, const char* title)
            : BaseApplication(title, objects) {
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

        /// Add variant-specific controls after common constraints.
        virtual void draw_options() {}

        /// Construct exactly one solver on the staged output.
        virtual std::unique_ptr<MixedIntegerQuadrangulation> make_solver(
            const GEO::Mesh& mesh,
            GEO::Attribute<double>& uv
            ) const {
            return std::make_unique<MixedIntegerQuadrangulation>(mesh, uv);
        }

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
                quality_.clear();
            }
            const auto source = selected_mesh_object_.lock();
            if (!source)
                return;

            if (draw_directional_selector(selected_directional_object_, [&](const DirectionalObject& field) {
                return compatible(source->mesh(), field);
            })) {
                message_.clear();
                quality_.clear();
            }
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
            draw_options();
            ImGui::Separator();
            if (ImGui::Button("Perform", ImVec2(-1.0f, 0.0f)))
                perform(*source);
            if (!message_.empty())
                ImGui::TextWrapped("%s", message_.c_str());
            if (!quality_.empty()) {
                ImGui::TextWrapped("%s", quality_.c_str());
            }
        }

        /// Require a live attachment even on direct calls. Stage UVs separately so errors
        /// leave the existing UVs, connectivity and painting mode unchanged.
        void perform(MeshObject& source) {
            message_.clear();
            quality_.clear();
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
                const auto miq = make_solver(mesh, uv);
                miq->scale = scale_;
                miq->mode = static_cast<MixedIntegerQuadrangulation::Mode>(mode_);
                miq->align_boundary = align_boundary_;
                miq->align_singular_vertices = align_singular_vertices_;
                miq->initialize_cross_field(count, field->frames());
                miq->compute();

                const auto quality = miq->quality();
                std::ostringstream summary;
                summary << "Last solve — flipped " << quality.flipped << ", flat " << quality.flat
                        << ", min det J " << quality.min_determinant
                        << ", RMS stretch error " << quality.rms_distortion
                        << ", max stretch error " << quality.max_distortion;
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
                quality_ = summary.str();
            } catch (const std::exception& error) {
                message_ = error.what();
            }
        }

        std::weak_ptr<MeshObject> selected_mesh_object_;
        std::weak_ptr<DirectionalObject> selected_directional_object_;
        std::string message_, quality_;
        float scale_ = 30.0f;
        // Preserve the panel's previous default of snapping boundaries and singularities.
        int mode_ = static_cast<int>(MixedIntegerQuadrangulation::Mode::IntegerGridMap);
        bool align_boundary_ = false;
        bool align_singular_vertices_ = false;
    };

    /// Surface MIQ with pre-rounding nonlinear repair and corner handling.
    class OptimizedMIQApplication : public MixedIntegerQuadratulationApplication {
    public:
        explicit OptimizedMIQApplication(ApplicationObjects& objects)
            : MixedIntegerQuadratulationApplication(objects, "Mixed integer quadrangulation (optimized)") {
            menu_tooltip_ = "Reduce UV distortion and repair collapsed or flipped triangles.";
            references_.push_back({
                "Locally Meshable Frame Fields\nHeng Liu and David Bommes. ACM TOG 42(4), Article 112, 2023.",
                "DOI 10.1145/3592457", "https://doi.org/10.1145/3592457"});
            reference_note_ += " This surface adaptation adjusts boundary corners and uses symmetric "
                               "Dirichlet optimization before integer fitting. Rounding can introduce defects.";
        }

    protected:
        void draw_options() override {
            ImGui::InputInt("Repair iterations", &repair_iterations_);
            ImGui::InputDouble("Distortion weight", &distortion_weight_);
        }

        std::unique_ptr<MixedIntegerQuadrangulation> make_solver(
            const GEO::Mesh& mesh,
            GEO::Attribute<double>& uv
            ) const override {
            auto solver = std::make_unique<OptimizedMIQ>(mesh, uv);
            solver->repair_iterations = repair_iterations_;
            solver->distortion_weight = distortion_weight_;
            return solver;
        }

        int repair_iterations_ = 30;
        double distortion_weight_ = 0.1;
    };
}

#endif //GEOLIO_MIXED_INTEGER_QUADRANGULATION_APPLICATION_H
