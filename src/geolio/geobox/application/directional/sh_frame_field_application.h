#pragma once
#include "frame_field_application_base.h"
#include <geolio/directional/sh_frame_field.h>

namespace geolio::geobox
{
    /// Compute cell frames with either of the smooth SH discretizations.
    class SphericalHarmonicsFrameFieldApplication : public FrameFieldApplicationBase {
    public:
        explicit SphericalHarmonicsFrameFieldApplication(ApplicationObjects& objects)
            : FrameFieldApplicationBase("SH Frame Field", objects, Input::Tetrahedra) {
            menu_tooltip_ = "Generate boundary-aligned frames on a tetrahedral mesh.";
            references_ = {
                {"Boundary Aligned Smooth 3D Cross-Frame Field\n"
                 "Jin Huang, Yiying Tong, Hongyu Wei and Hujun Bao. ACM TOG 30(6), Article 143, 2011.",
                 "DOI 10.1145/2024156.2024177", "https://doi.org/10.1145/2024156.2024177"},
                {"3D Cross Field Generation by Jiong CHEN\nSoftware release, README dated 19 July 2017.",
                 "Download source (.7z)", "http://www.cad.zju.edu.cn/home/hj/11/SH-cross-frame-1607-JiongCHEN.7z"}
            };
            reference_note_ = "Face-based uses the paper's shared face unknowns. Cell-based adapts "
                              "the cell layout from Jiong Chen's release.";
        }

    protected:
        bool draw_settings() override {
            ImGui::Combo("Discretization", &mode_, "Face-based\0Cell-based\0");
            ImGui::InputDouble("Initial weight", &initial_weight_, 0., 0., "%.6g");
            ImGui::InputDouble("Alignment weight", &alignment_weight_, 0., 0., "%.6g");
            ImGui::InputInt("Max iterations", &max_iterations_);
            ImGui::TextWrapped("Use a positive initial weight and nonnegative alignment weight. "
                               "Zero iterations returns the projected initialization.");
            return std::isfinite(initial_weight_) && initial_weight_ > 0 &&
                   std::isfinite(alignment_weight_) && alignment_weight_ >= 0 && max_iterations_ >= 0;
        }

        void compute(const GEO::Mesh& mesh, GEO::MeshElementsFlags,
                     std::vector<double>& frames) const override {
            SphericalHarmonicsFrameField field(mesh);
            field.discretization = mode_ == 0 ? SphericalHarmonicsFrameField::Discretization::FaceBased
                                              : SphericalHarmonicsFrameField::Discretization::CellBased;
            field.initial_weight = initial_weight_;
            field.alignment_weight = alignment_weight_;
            field.max_iterations = static_cast<GEO::index_t>(max_iterations_);
            frames.resize(field.value_count());
            field.compute_frames(frames.data());
        }

        int mode_ = 0;
        double initial_weight_ = .01;
        double alignment_weight_ = 1000.;
        int max_iterations_ = 1000;
    };
}
