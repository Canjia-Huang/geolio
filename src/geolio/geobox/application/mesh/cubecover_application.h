#pragma once

#include <geolio/CubeCover/cubecover.h>
#include <geolio/CubeCover/integer_grid.h>
#include <geolio/common/log.h>
#include <geolio/geobox/colormap.h>
#include <geolio/geobox/application/base_application.h>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace geolio::geobox {
    /// Fit cell-corner coordinates using a supplied cell frame field.
    class CubeCoverApplication : public BaseApplication {
    public:
        explicit CubeCoverApplication(ApplicationObjects& objects)
            : BaseApplication("CubeCover", objects) {
            menu_tooltip_ = "Compute grid-aligned UVW coordinates on a tetrahedral mesh.";
            references_ = {
                {"CubeCover – Parameterization of 3D Volumes\nM. Nieser, U. Reitebuch and K. Polthier. "
                 "Computer Graphics Forum 30(5), 1397–1406, 2011.",
                 "DOI 10.1111/j.1467-8659.2011.02014.x", "https://doi.org/10.1111/j.1467-8659.2011.02014.x"}
            };
            reference_note_ = "Fits UVW gradients using CubeCover equations (8)–(10). "
                              "Requires three axes per tetrahedron. Integer rounding may invert cells.";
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
            if (draw_directional_selector(selected_field_, [&](const DirectionalObject& field) {
                return compatible(source->mesh(), field);
            })) message_.clear();
            if (selected_field_.expired()) return;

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
            ImGui::TextWrapped("New wireframe colored by edges.grid_axis (0 = U, 1 = V, 2 = W).");
            const bool valid = std::isfinite(scale_) && scale_>0;
            if (!valid) ImGui::TextWrapped("Scale must be finite and positive.");
            ImGui::BeginDisabled(!valid);
            if (ImGui::Button("Perform", ImVec2(-1,0))) perform(source);
            ImGui::EndDisabled();
            if (!message_.empty()) ImGui::TextWrapped("%s", message_.c_str());
        }

        /// Prepare the grid before publishing either result. Keep local chart seams separate.
        [[nodiscard]] static std::shared_ptr<MeshObject> make_grid(
            const GEO::Mesh& mesh,
            const GEO::Attribute<double>& uvw,
            const std::string& source_name
            ) {
            GEO::Mesh wireframe;
            extract_integer_grid(mesh, uvw, wireframe);
            if (wireframe.vertices.nb() == 0)
                return nullptr;

            const auto grid = std::make_shared<MeshObject>(
                result_name("CubeCover Grid", source_name), "", wireframe);
            // A chart touching an integer triple may contribute only a point.
            const auto* attribute = wireframe.edges.nb() ? "edges.grid_axis" : "vertices.is_grid_point";
            if (!grid->display_attribute(attribute))
                LOG::Fail(std::runtime_error("Cannot display the CubeCover grid attribute."));
            // Match the second entry in the attribute palette (currently rainbow).
            if (const auto* second = ColormapLibrary::instance().colormap(1))
                grid->set_colormap(second->name);
            return grid;
        }

        /// Publish UVW to the source and add a separate visible wireframe to the scene.
        void perform(const std::shared_ptr<MeshObject>& source) {
            message_.clear();
            if (!source || !accepts(source->mesh()) || !std::isfinite(scale_) || scale_<=0) {
                message_ = "Select a tetrahedral mesh and a positive finite scale.";
                return;
            }
            const auto input = selected_field_.lock();
            if (!input || !compatible(source->mesh(), *input)) {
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
                GEO::Attribute<double> uvw;
                uvw.create_vector_attribute(mesh.cell_corners.attributes(),name,3);
                CubeCover solver(mesh,uvw);
                solver.scale = scale_;
                solver.mode = static_cast<CubeCover::Mode>(mode_);
                solver.align_boundary = align_boundary_;
#if defined(GEOLIO_ENABLE_COMISO) && GEOLIO_ENABLE_COMISO
                if (!comiso_) solver.integer_solver = CubeCover::IntegerSolver::EigenDirectRounding;
#endif
                solver.solve(input->vectors());
                const auto invalid = solver.count_flipped_tets(true);
                const auto grid = make_grid(mesh, uvw, source->name());
                auto summary = "Updated cubecover_uvw. Inverted or flat cells: " + std::to_string(invalid);
                if (grid) {
                    summary += ". Grid edges: " + std::to_string(grid->mesh().edges.nb());
                    objects_.reserve(objects_.size() + 1);
                } else {
                    summary += ". No integer grid points or lines in these charts.";
                }

                GEO::Attribute<double> output;
                if (exists) output.bind(attributes,name);
                else output.create_vector_attribute(attributes,name,3);
                std::copy_n(uvw.data(),std::size_t{3}*uvw.size(),output.data());
                source->mesh_changed();
                if (grid) {
                    objects_.push_back(grid);
                    // Keep the volume and its input frames from obscuring interior lines.
                    source->set_visible(false);
                    input->set_visible(false);
                }
                message_ = std::move(summary);
            } catch (const std::exception& error) {
                message_ = error.what();
            }
        }

        std::weak_ptr<MeshObject> selected_mesh_;
        std::weak_ptr<DirectionalObject> selected_field_;
        std::string message_;
        double scale_ = 1.;
        int mode_ = static_cast<int>(CubeCover::Mode::IntegerGridMap);
        bool align_boundary_ = false;
#if defined(GEOLIO_ENABLE_COMISO) && GEOLIO_ENABLE_COMISO
        bool comiso_ = true;
#endif
    };
}
