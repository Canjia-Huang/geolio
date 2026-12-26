#pragma once
#include <geolio/CubeCover/algohex_cubecover.h>
#include <geolio/geobox/application/base_application.h>
#include <geolio/common/log.h>
#include <cmath>
#include <stdexcept>

namespace geolio::geobox {
    /// Integrate an existing cell field, preserving the source field and connectivity.
    class AlgoHexCubeCoverApplication : public BaseApplication {
    public:
        explicit AlgoHexCubeCoverApplication(ApplicationObjects& objects)
            : BaseApplication("AlgoHex CubeCover",objects) {
            menu_tooltip_ = "Compute UVW coordinates from a tetrahedral cell frame field.";
            references_ = {
                {"CubeCover – Parameterization of 3D Volumes\nM. Nieser, U. Reitebuch and K. Polthier. CGF 30(5), 2011.",
                 "DOI 10.1111/j.1467-8659.2011.02014.x","https://doi.org/10.1111/j.1467-8659.2011.02014.x"},
                {"Locally Meshable Frame Fields\nH. Liu and D. Bommes. ACM TOG 42(4), Article 112, 2023.",
                 "DOI 10.1145/3592457","https://doi.org/10.1145/3592457"}
            };
            reference_note_ = "Fixed-mesh integration with regularized distortion repair. "
                              "Integer modes use direct rounding without QGP3D. No hex extraction.";
        }

    protected:
        /// Only three XYZ axes per tetrahedron, attached to a live mesh.
        [[nodiscard]] static bool accepts(const DirectionalObject& field) {
            const auto* mesh = field.attached_mesh();
            return mesh && field.subelements()==GEO::MESH_CELLS && mesh->cells.nb() &&
                   mesh->vertices.dimension()==3 && mesh->cells.are_simplices() &&
                   field.vectors_nb_per_element()==3 && field.nb_frames()==mesh->cells.nb();
        }

        [[nodiscard]] bool valid_settings() const {
            return (use_count_ ? count_>0 : std::isfinite(scale_) && scale_>0) &&
                   passes_>0 && std::isfinite(weight_) && weight_>=1 && repair_>=0;
        }

        void draw_window_contents() override {
            if (draw_directional_selector(selected_,accepts)) message_.clear();
            const auto field = selected_.lock();
            if (!field) {
                ImGui::TextWrapped("Select a frame field on tetrahedral cells.");
                return;
            }
            ImGui::Combo("Constraints",&mode_,"Seamless\0Grid automorphism\0Integer grid map\0");
            if (mode_!=2) ImGui::Checkbox("Align boundary",&boundary_);
#if defined(GEOLIO_ENABLE_COMISO) && GEOLIO_ENABLE_COMISO
            if (mode_!=0) ImGui::Checkbox("CoMISo multiple rounding",&comiso_);
#endif
            ImGui::Checkbox("Size by target count",&use_count_);
            if (use_count_) ImGui::InputInt("Target hex count",&count_);
            else ImGui::InputDouble("Gradient scale",&scale_);
            ImGui::InputInt("Stiffening passes",&passes_);
            ImGui::InputDouble("Stiffening weight",&weight_);
            ImGui::InputInt("Repair iterations",&repair_);
            ImGui::TextWrapped("Writes cell corner attribute algohex_uvw. Existing values are replaced on success.");
            if (!valid_settings())
                ImGui::TextWrapped("Use positive sizing and passes, weight >= 1 and iterations >= 0.");
            ImGui::BeginDisabled(!valid_settings());
            if (ImGui::Button("Perform",ImVec2(-1,0))) perform(*field);
            ImGui::EndDisabled();
            if (!message_.empty()) ImGui::TextWrapped("%s",message_.c_str());
        }

        /// Roll back a newly created output if validation or fitting fails.
        void perform(DirectionalObject& field) {
            message_.clear();
            const auto source = field.mesh_object().lock();
            if (!source || !accepts(field) || !valid_settings()) {
                message_ = "Invalid field or solver settings.";
                return;
            }
            auto& mesh = source->mesh();
            auto& attributes = mesh.cell_corners.attributes();
            constexpr auto name = "algohex_uvw";
            const bool create = !attributes.is_defined(name);
            GEO::Attribute<double> output;
            try {
                if (create) output.create_vector_attribute(attributes,name,3);
                else {
                    if (!GEO::Attribute<double>::is_defined(attributes,name,3))
                        LOG::Fail(std::invalid_argument("Incompatible algohex_uvw attribute."));
                    output.bind(attributes,name);
                }
                AlgoHexCubeCover solver(mesh,output);
                solver.mode = static_cast<CubeCover::Mode>(mode_);
                solver.align_boundary = boundary_;
                if (use_count_) solver.target_hex_cells = static_cast<GEO::index_t>(count_);
                else solver.scale = scale_;
                solver.max_stiffening_iters = static_cast<GEO::index_t>(passes_);
                solver.stiffening_weight = weight_;
                solver.repair_iterations = static_cast<GEO::index_t>(repair_);
#if defined(GEOLIO_ENABLE_COMISO) && GEOLIO_ENABLE_COMISO
                if (!comiso_) solver.integer_solver = CubeCover::IntegerSolver::EigenDirectRounding;
#endif
                solver.solve(field.vectors());
            } catch (const std::exception& error) {
                if (create && output.is_bound()) output.destroy();
                message_ = error.what();
                return;
            }
            source->mesh_changed();
            message_ = "Updated algohex_uvw. Check for invalid cells before extraction.";
        }

        std::weak_ptr<DirectionalObject> selected_;
        std::string message_;
        int mode_ = 0, count_ = 10000, passes_ = 1, repair_ = 30;
        double scale_ = 1, weight_ = 4;
        bool use_count_ = false, boundary_ = false;
#if defined(GEOLIO_ENABLE_COMISO) && GEOLIO_ENABLE_COMISO
        bool comiso_ = true;
#endif
    };
}
