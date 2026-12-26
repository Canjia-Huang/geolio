#pragma once
#include "frame_field_application_base.h"
#include <geolio/directional/algohex_sh_frame_field.h>
#include <geolio/directional/spherical_harmonics.h>

namespace geolio::geobox
{
    /// Display AlgoHex's native vertex field or its projection onto tetrahedra.
    class AlgoHexSHFrameFieldApplication : public FrameFieldApplicationBase {
    public:
        explicit AlgoHexSHFrameFieldApplication(ApplicationObjects& objects)
            : FrameFieldApplicationBase("AlgoHex SH frame field", objects, Input::Tetrahedra) {
            menu_tooltip_ = "Generate a feature-aligned vertex field and optionally project it to cells.";
        }

    protected:
        bool draw_settings() override {
            ImGui::Checkbox("Output on vertices", &vertices_);
            ImGui::InputDouble("Penalty", &penalty_, 0., 0., "%.6g");
            ImGui::SliderFloat("Dihedral angle", &dihedral_angle_, 0, 180, "%.1f deg");
            ImGui::InputInt("Max iterations", &max_iterations_);
            ImGui::TextWrapped("Use a positive penalty. Zero iterations skips local optimization.");
            if (vertices_)
                ImGui::TextWrapped("Streamline tracing requires cell output.");
            return std::isfinite(penalty_ * penalty_) && penalty_ > 0 && penalty_ * penalty_ > 0 &&
                   dihedral_angle_ >= 0 && dihedral_angle_ <= 180 && max_iterations_ >= 0;
        }

        void compute(const GEO::Mesh& mesh, GEO::MeshElementsFlags elements,
                     std::vector<double>& frames) const override {
            AlgoHexSHFrameField field(mesh);
            field.penalty = penalty_;
            field.dihedral_angle = dihedral_angle_;
            field.max_iterations = static_cast<GEO::index_t>(max_iterations_);
            if (elements == GEO::MESH_CELLS) {
                frames.resize(field.value_count());
                field.compute_frames(frames.data());
                return;
            }

            // The native unit SH coefficients need conversion to three XYZ axes too.
            frames.resize(std::size_t{9} * mesh.vertices.nb());
            field.compute_vertices(frames.data());
            for (const GEO::index_t v : mesh.vertices) {
                double* block = frames.data() + std::size_t{9} * v;
                const Eigen::Matrix3d rotation = sh4::project(Eigen::Map<const sh4::Coefficients>(block));
                Eigen::Map<Eigen::Matrix3d> axes(block);
                axes = rotation;
            }
        }

        double penalty_ = 100.;
        float dihedral_angle_ = 70.f;
        int max_iterations_ = 500;
    };
}
