#pragma once
#include "frame_field_application_base.h"
#include <geolio/directional/curvature_frame_field.h>

namespace geolio::geobox
{
    /// Display curvature-weighted principal directions on triangles or tetrahedra.
    class CurvatureFrameFieldApplication : public FrameFieldApplicationBase {
    public:
        explicit CurvatureFrameFieldApplication(ApplicationObjects& objects)
            : FrameFieldApplicationBase("curvature frame field", objects, Input::Surface) {
            menu_tooltip_ = "Generate frames weighted by principal curvature magnitudes.";
        }

    protected:
        bool draw_settings() override {
            ImGui::InputDouble("Autoscale", &autoscale_, 0., 0., "%.6g");
            ImGui::TextWrapped("Zero keeps raw magnitudes. A positive value sets the longest tangent vector.");
            return std::isfinite(autoscale_) && autoscale_ >= 0;
        }

        void compute(const GEO::Mesh& mesh, GEO::MeshElementsFlags elements,
                     std::vector<double>& frames) const override {
            CurvatureFrameField field(mesh);
            field.volumetric = elements == GEO::MESH_CELLS;
            field.autoscale = autoscale_;
            frames.resize(field.value_count());
            field.compute(frames.data());
        }

        double autoscale_ = 0.;
    };
}
