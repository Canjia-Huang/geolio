//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/10/31.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#pragma once
#include "frame_field_application_base.h"
#include <geogram/mesh/mesh_frame_field.h>

namespace geolio::geobox
{
    /// Geogram's unweighted surface frame field and its nearest-facet extension.
    class GeogramFrameFieldApplication : public FrameFieldApplicationBase {
    public:
        explicit GeogramFrameFieldApplication(ApplicationObjects& objects)
            : FrameFieldApplicationBase("Geogram frame field", objects, Input::Surface) {
            menu_tooltip_ = "Generate a Geogram frame field from surface triangles.";
        }

    protected:
        bool draw_settings() override {
            ImGui::SliderFloat("Sharp angle", &sharp_angle_threshold_, 0, 180, "%.1f deg");
            return sharp_angle_threshold_ >= 0 && sharp_angle_threshold_ <= 180;
        }

        void compute(const GEO::Mesh& mesh, GEO::MeshElementsFlags elements,
                     std::vector<double>& frames) const override {
            GEO::FrameField field;
            field.create_from_surface_mesh(mesh, elements == GEO::MESH_CELLS, sharp_angle_threshold_);
            frames.assign(field.frames().begin(), field.frames().end());
        }

        float sharp_angle_threshold_ = 45;
    };
}
