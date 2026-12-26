#pragma once

#include <geolio/CubeCover/cubecover.h>
#include <geolio/common/log.h>
#include <geolio/directional/sh_frame_field.h>
#include <geolio/geobox/application/base_application.h>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace geolio::geobox {
    /// Fit cell-corner coordinates using a supplied or automatically generated frame field.
    class CubeCoverApplication : public BaseApplication {
    public:
        explicit CubeCoverApplication(ApplicationObjects& objects)
            : BaseApplication("CubeCover", objects) {
            menu_tooltip_ = "Compute grid-aligned UVW coordinates on a tetrahedral mesh.";
            references_ = {
                {"CubeCover – Parameterization of 3D Volumes\nM. Nieser, U. Reitebuch and K. Polthier. "
                 "Computer Graphics Forum 30(5), 1397–1406, 2011.",
                 "DOI 10.1111/j.1467-8659.2011.02014.x", "https://doi.org/10.1111/j.1467-8659.2011.02014.x"},
                {"Boundary Aligned Smooth 3D Cross-Frame Field\nJ. Huang, Y. Tong, H. Wei and H. Bao. "
                 "ACM TOG 30(6), Article 143, 1–8, 2011.",
                 "DOI 10.1145/2024156.2024177", "https://doi.org/10.1145/2024156.2024177"}
            };
            reference_note_ = "Fits UVW gradients using CubeCover equations (8)–(10). "
                              "Automatic input uses face-based SH frames. Integer rounding may invert cells.";
        }

    protected:
        [[nodiscard]] static bool accepts(const GEO::Mesh& mesh) {
            return mesh.vertices.dimension()==3 && mesh.vertices.nb() &&
                   mesh.cells.nb() && mesh.cells.are_simplices();
        }

        /// A frame has three XYZ axes on each cell of this exact mesh.
        [[nodiscard]] static bool compatible(const GEO::Mesh& mesh, const DirectionalObject& field) {
            return field.attached_mesh()==&mesh && field.subelements()==GEO::MESH_CELLS &&
                   field.vectors_nb_per_element()==3 && field.nb_frames()==mesh.cells.nb();
        }

        void draw_window_contents() override {
            if (draw_mesh_selector(selected_mesh_, accepts)) {
                selected_field_.reset();
                message_.clear();
            }
            const auto source = selected_mesh_.lock();
            if (!source) {
                ImGui::TextWrapped("Select a tetrahedral mesh.");
                return;
            }
            if (ImGui::Checkbox("Use frame field", &use_field_)) message_.clear();
            if (use_field_) {
                if (draw_directional_selector(selected_field_, [&](const DirectionalObject& field) {
                    return compatible(source->mesh(), field);
                })) message_.clear();
            } else {
                ImGui::TextWrapped("Generate an SH frame field and attach it to the mesh on success.");
            }

            ImGui::InputDouble("Scale", &scale_, 0., 0., "%.8g");
            ImGui::Combo("Constraints", &mode_, "Seamless\0Grid automorphism\0Integer grid map\0");
            if (mode_!=static_cast<int>(CubeCover::Mode::IntegerGridMap))
                ImGui::Checkbox("Align boundary", &align_boundary_);
            else
                ImGui::TextWrapped("Boundary and singularities snap to the integer grid.");
#if defined(GEOLIO_ENABLE_COMISO) && GEOLIO_ENABLE_COMISO
            if (mode_!=static_cast<int>(CubeCover::Mode::Seamless))
                ImGui::Checkbox("CoMISo multiple rounding", &comiso_);
#endif
            ImGui::TextWrapped("Output: cell_corners.cubecover_uvw (replaced on success).");
            const bool valid = std::isfinite(scale_) && scale_>0;
            if (!valid) ImGui::TextWrapped("Scale must be finite and positive.");
            ImGui::BeginDisabled(!valid || (use_field_ && selected_field_.expired()));
            if (ImGui::Button("Perform", ImVec2(-1,0))) perform(source);
            ImGui::EndDisabled();
            if (!message_.empty()) ImGui::TextWrapped("%s", message_.c_str());
        }

        /// Prepare connectivity and solve on a private copy. Publish three doubles per
        /// original cell corner and the optional field only after all checks succeed.
        void perform(const std::shared_ptr<MeshObject>& source) {
            message_.clear();
            if (!source || !accepts(source->mesh()) || !std::isfinite(scale_) || scale_<=0) {
                message_ = "Select a tetrahedral mesh and a positive finite scale.";
                return;
            }
            const auto input = selected_field_.lock();
            if (use_field_ && (!input || !compatible(source->mesh(), *input))) {
                message_ = "Select a three-axis frame field on this mesh's cells.";
                return;
            }

            try {
                constexpr auto name = "cubecover_uvw";
                auto& attributes = source->mesh().cell_corners.attributes();
                const bool exists = attributes.is_defined(name);
                if (exists && !GEO::Attribute<double>::is_defined(attributes,name,3))
                    LOG::Fail(std::invalid_argument("Incompatible cubecover_uvw attribute."));

                GEO::Mesh mesh;
                mesh.copy(source->mesh(),false);
                mesh.vertices.set_double_precision();
                std::vector<double> frames;
                if (!use_field_) {
                    mesh.cells.connect();
                    SphericalHarmonicsFrameField field(mesh);
                    frames.resize(field.value_count());
                    field.compute_frames(frames.data());
                }

                GEO::Attribute<double> uvw;
                uvw.create_vector_attribute(mesh.cell_corners.attributes(),name,3);
                CubeCover solver(mesh,uvw);
                solver.scale = scale_;
                solver.mode = static_cast<CubeCover::Mode>(mode_);
                solver.align_boundary = align_boundary_;
#if defined(GEOLIO_ENABLE_COMISO) && GEOLIO_ENABLE_COMISO
                if (!comiso_) solver.integer_solver = CubeCover::IntegerSolver::EigenDirectRounding;
#endif
                solver.solve(use_field_ ? input->vectors() : frames);
                const auto invalid = solver.count_flipped_tets(true);
                const auto summary = "Updated cubecover_uvw. Inverted or flat cells: " + std::to_string(invalid);
                std::shared_ptr<DirectionalObject> generated;
                if (!use_field_) {
                    generated = std::make_shared<DirectionalObject>(
                        "CubeCover frames (" + source->name() + ")", "", 3, frames);
                    if (!generated->attach_to(source,GEO::MESH_CELLS))
                        LOG::Fail(std::runtime_error("Cannot attach generated CubeCover frames."));
                    objects_.reserve(objects_.size()+1);
                }
                GEO::Attribute<double> output;
                if (exists) output.bind(attributes,name);
                else output.create_vector_attribute(attributes,name,3);
                std::copy_n(uvw.data(),std::size_t{3}*uvw.size(),output.data());
                if (generated) objects_.push_back(generated);
                source->mesh_changed();
                message_ = summary;
            } catch (const std::exception& error) {
                message_ = error.what();
            }
        }

        std::weak_ptr<MeshObject> selected_mesh_;
        std::weak_ptr<DirectionalObject> selected_field_;
        std::string message_;
        double scale_ = 1.;
        int mode_ = static_cast<int>(CubeCover::Mode::IntegerGridMap);
        bool use_field_ = false;
        bool align_boundary_ = false;
#if defined(GEOLIO_ENABLE_COMISO) && GEOLIO_ENABLE_COMISO
        bool comiso_ = true;
#endif
    };
}
