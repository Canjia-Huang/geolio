#pragma once
#include <geolio/common/log.h>
#include <geolio/geobox/application/base_application.h>
#include <cmath>
#include <stdexcept>

namespace geolio::geobox
{
    /// Shared mesh selection, solve preparation and scene attachment for frame fields.
    class FrameFieldApplicationBase : public BaseApplication {
    protected:
        enum class Input { Surface, Tetrahedra };

        FrameFieldApplicationBase(std::string name, ApplicationObjects& objects, Input input)
            : BaseApplication(std::move(name), objects), input_(input) {}

        /// Surface solvers can extract missing triangles from a tetrahedral mesh.
        [[nodiscard]] bool accepts(const GEO::Mesh& mesh) const {
            if (!mesh.vertices.nb() || mesh.vertices.dimension() < 3)
                return false;
            if (input_ == Input::Surface && mesh.facets.nb())
                return mesh.facets.are_simplices();
            return mesh.cells.nb() && mesh.cells.are_simplices();
        }

        /// Never attach extracted boundary frames to facets absent from the source object.
        [[nodiscard]] GEO::MeshElementsFlags domain(const GEO::Mesh& mesh) const {
            if (input_ == Input::Tetrahedra)
                return vertices_ ? GEO::MESH_VERTICES : GEO::MESH_CELLS;
            if (!mesh.facets.nb() || (volumetric_ && mesh.cells.nb() && mesh.cells.are_simplices()))
                return GEO::MESH_CELLS;
            return GEO::MESH_FACETS;
        }

        /// Draw the solver-specific controls and return whether their values are valid.
        virtual bool draw_settings() = 0;

        /// Fill nine doubles per output element, with the three XYZ axes in sequence.
        virtual void compute(const GEO::Mesh& mesh, GEO::MeshElementsFlags elements,
                             std::vector<double>& frames) const = 0;

        void draw_window_contents() override {
            if (draw_mesh_selector(selected_mesh_, [this](const GEO::Mesh& mesh) { return accepts(mesh); }))
                error_.clear();
            const auto source = selected_mesh_.lock();
            if (!source) {
                ImGui::TextWrapped("%s", input_ == Input::Surface
                    ? "Select a triangle surface or a tetrahedral mesh."
                    : "Select a tetrahedral mesh.");
                return;
            }
            const auto& mesh = source->mesh();
            ImGui::Separator();
            if (input_ == Input::Surface) {
                bool cells = domain(mesh) == GEO::MESH_CELLS;
                ImGui::BeginDisabled(!mesh.facets.nb() || !mesh.cells.nb() || !mesh.cells.are_simplices());
                if (ImGui::Checkbox("Volumetric", &cells))
                    volumetric_ = cells;
                ImGui::EndDisabled();
            }
            ImGui::PushItemWidth(slider_width_);
            const bool valid = draw_settings();
            ImGui::PopItemWidth();
            ImGui::Separator();
            const auto elements = domain(mesh);
            ImGui::Text("Output: %zu frames on %s",
                        static_cast<std::size_t>(mesh.get_subelements_by_type(elements).nb()),
                        DirectionalObject::subelements_name(elements));
            if (!valid)
                ImGui::TextWrapped("Check the parameter ranges before computing.");
            ImGui::BeginDisabled(!valid);
            if (ImGui::Button("Perform", ImVec2(-1.0f, 0.0f)))
                perform(source);
            ImGui::EndDisabled();
            if (!error_.empty())
                ImGui::TextWrapped("%s", error_.c_str());
        }

        /// Connect a private copy so adjacency and generated borders never modify the scene.
        void perform(const std::shared_ptr<MeshObject>& source) {
            error_.clear();
            if (!source || !accepts(source->mesh())) {
                error_ = "Select a compatible mesh.";
                return;
            }
            const auto elements = domain(source->mesh());
            try {
                GEO::Mesh mesh;
                mesh.copy(source->mesh(), false);
                if (input_ == Input::Tetrahedra || !mesh.facets.nb())
                    mesh.cells.connect();
                if (input_ == Input::Surface) {
                    mesh.vertices.set_double_precision();
                    if (!mesh.facets.nb())
                        mesh.cells.compute_borders();
                    if (!mesh.facets.nb())
                        LOG::Fail(std::invalid_argument("The mesh has no boundary triangles."));
                    mesh.facets.connect();
                }

                std::vector<double> frames;
                compute(mesh, elements, frames);
                const auto count = source->mesh().get_subelements_by_type(elements).nb();
                if (frames.size() != std::size_t{9} * count ||
                    !std::all_of(frames.begin(), frames.end(), [](double x) { return std::isfinite(x); }))
                    LOG::Fail(std::runtime_error("Invalid frame field output."));
                const auto result = std::make_shared<DirectionalObject>(
                    application_name_ + " (" + source->name() + ")", "", 3, frames);
                if (!result->attach_to(source, elements))
                    LOG::Fail(std::runtime_error("Cannot attach frames to the selected mesh."));
                objects_.push_back(result);
            } catch (const std::exception& exception) {
                error_ = exception.what();
            }
        }

        bool volumetric_ = false;
        bool vertices_ = false;

    private:
        const Input input_;
        std::weak_ptr<MeshObject> selected_mesh_;
        std::string error_;
    };
}
