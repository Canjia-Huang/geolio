#pragma once

#include <geolio/CubeCover/cubecover.h>
#include <geolio/CubeCover/integer_grid.h>
#include <geolio/common/log.h>
#include <geolio/geobox/colormap.h>
#include <geolio/geobox/application/base_application.h>
#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>

namespace geolio::geobox
{
    /// Shared input selection, publication and wireframe display for volume integrators.
    class CubeCoverApplicationBase : public BaseApplication {
    protected:
        CubeCoverApplicationBase(
            const std::string& title,
            ApplicationObjects& objects,
            const std::string& attribute,
            CubeCover::Mode mode
            ) : BaseApplication(title, objects), attribute_(attribute), mode_(static_cast<int>(mode)) {
            menu_tooltip_ = "Compute grid-aligned UVW coordinates on a tetrahedral mesh.";
            references_ = {
                {"CubeCover – Parameterization of 3D Volumes\nM. Nieser, U. Reitebuch and K. Polthier. "
                 "Computer Graphics Forum 30(5), 1397–1406, 2011.",
                 "DOI 10.1111/j.1467-8659.2011.02014.x", "https://doi.org/10.1111/j.1467-8659.2011.02014.x"}
            };
        }

        /// Draw the sizing controls and any method-specific settings.
        virtual void draw_settings() {
            ImGui::InputDouble("Scale", &scale_, 0., 0., "%.8g");
        }

        /// Return null for valid settings or a user-facing error before solving.
        [[nodiscard]] virtual const char* settings_error() const {
            return std::isfinite(scale_) && scale_ > 0 ? nullptr : "Scale must be finite and positive.";
        }

        /// The returned solver borrows the private mesh and corner attribute for one solve.
        [[nodiscard]] virtual std::unique_ptr<CubeCover> make_solver(
            const GEO::Mesh& mesh,
            GEO::Attribute<double>& uvw
            ) const = 0;

        [[nodiscard]] static bool accepts(const GEO::Mesh& mesh) {
            return mesh.vertices.dimension() == 3 && mesh.vertices.nb() &&
                   mesh.cells.nb() && mesh.cells.are_simplices();
        }

        /// A frame has three XYZ axes on each cell of this exact mesh.
        [[nodiscard]] static bool compatible(const GEO::Mesh& mesh, const DirectionalObject& field) {
            return field.attached_mesh() == &mesh && field.subelements() == GEO::MESH_CELLS &&
                   field.vectors_nb_per_element() == 3 && field.nb_frames() == mesh.cells.nb();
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

            draw_settings();
            ImGui::Combo("Constraints", &mode_, "Seamless\0Grid automorphism\0Integer grid map\0");
            if (mode_ != static_cast<int>(CubeCover::Mode::IntegerGridMap)) {
                ImGui::Checkbox("Align boundary", &align_boundary_);
                ImGui::Checkbox("Align singular edges", &align_singular_edges_);
                if (ImGui::IsItemHovered())
                    ImGui::SetTooltip("Snap interior singular edges to integer grid lines.");
            } else
                ImGui::TextWrapped("Boundary and singularities snap to the integer grid.");
#if defined(GEOLIO_ENABLE_COMISO) && GEOLIO_ENABLE_COMISO
            if (mode_ != static_cast<int>(CubeCover::Mode::Seamless) || align_singular_edges_)
                ImGui::Checkbox("CoMISo multiple rounding", &comiso_);
#endif
            ImGui::TextWrapped("Output: cell_corners.%s (replaced on success).", attribute_.c_str());
            ImGui::TextWrapped("New wireframe colored by edges.grid_axis (0 = U, 1 = V, 2 = W).");
            const auto* error = settings_error();
            if (error)
                ImGui::TextWrapped("%s", error);
            ImGui::BeginDisabled(error != nullptr);
            if (ImGui::Button("Perform", ImVec2(-1, 0))) perform(source);
            ImGui::EndDisabled();
            if (!message_.empty()) ImGui::TextWrapped("%s", message_.c_str());
        }

        /// Prepare the grid before publishing either result. Keep local chart seams separate.
        [[nodiscard]] std::shared_ptr<MeshObject> make_grid(
            const GEO::Mesh& mesh,
            const GEO::Attribute<double>& uvw,
            const std::string& source_name
            ) const {
            GEO::Mesh wireframe;
            extract_integer_grid(mesh, uvw, wireframe);
            if (wireframe.vertices.nb() == 0)
                return nullptr;

            const auto grid = std::make_shared<MeshObject>(
                result_name(application_name_ + " Grid", source_name), "", wireframe);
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
            if (!source || !accepts(source->mesh())) {
                message_ = "Select a tetrahedral mesh.";
                return;
            }
            if (const auto* error = settings_error()) {
                message_ = error;
                return;
            }
            const auto input = selected_field_.lock();
            if (!input || !compatible(source->mesh(), *input)) {
                message_ = "Select a three-axis frame field on this mesh's cells.";
                return;
            }

            try {
                const auto& name = attribute_;
                auto& attributes = source->mesh().cell_corners.attributes();
                const bool exists = attributes.is_defined(name);
                if (exists && !GEO::Attribute<double>::is_defined(attributes, name, 3))
                    LOG::Fail(std::invalid_argument("Incompatible " + name + " attribute."));

                GEO::Mesh mesh;
                mesh.copy(source->mesh(), false);
                mesh.vertices.set_double_precision();
                GEO::Attribute<double> uvw;
                uvw.create_vector_attribute(mesh.cell_corners.attributes(), name, 3);
                auto solver = make_solver(mesh, uvw);
                solver->mode = static_cast<CubeCover::Mode>(mode_);
                solver->align_boundary = align_boundary_;
                solver->align_singular_edges = align_singular_edges_;
#if defined(GEOLIO_ENABLE_COMISO) && GEOLIO_ENABLE_COMISO
                if (!comiso_) solver->integer_solver = CubeCover::IntegerSolver::EigenDirectRounding;
#endif
                solver->solve(input->vectors());
                const auto invalid = solver->count_flipped_tets(true);
                const auto grid = make_grid(mesh, uvw, source->name());
                auto summary = "Updated " + name + ". Inverted or flat cells: " + std::to_string(invalid);
                if (grid) {
                    summary += ". Grid edges: " + std::to_string(grid->mesh().edges.nb());
                    objects_.reserve(objects_.size() + 1);
                } else {
                    summary += ". No integer grid points or lines in these charts.";
                }

                GEO::Attribute<double> output;
                if (exists) output.bind(attributes, name);
                else output.create_vector_attribute(attributes, name, 3);
                std::copy_n(uvw.data(), std::size_t{3} * uvw.size(), output.data());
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
        const std::string attribute_;
        int mode_;
        bool align_boundary_ = false;
        bool align_singular_edges_ = false;
#if defined(GEOLIO_ENABLE_COMISO) && GEOLIO_ENABLE_COMISO
        bool comiso_ = true;
#endif
    };
}
