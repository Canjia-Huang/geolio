#pragma once
#include "cubecover_application_base.h"
#include <geolio/CubeCover/algohex_cubecover.h>

namespace geolio::geobox
{
    /// Fixed-mesh frame fitting with optional distortion repair.
    class AlgoHexCubeCoverApplication : public CubeCoverApplicationBase {
    public:
        explicit AlgoHexCubeCoverApplication(ApplicationObjects& objects)
            : CubeCoverApplicationBase(
                "CubeCover (AlgoHex)", objects, "algohex_uvw", CubeCover::Mode::IntegerGridMap, "AlgoHex CubeCover Grid") {
            references_.push_back({
                "Locally Meshable Frame Fields\nH. Liu and D. Bommes. ACM TOG 42(4), Article 112, 1–20, 2023.",
                "DOI 10.1145/3592457", "https://doi.org/10.1145/3592457"
            });
            reference_note_ = "Fixed-mesh integration with regularized distortion repair. "
                              "Integer modes use direct rounding without QGP3D. No hex extraction.";
        }

    protected:
        void draw_settings() override {
            ImGui::Checkbox("Size by target count", &use_count_);
            if (use_count_)
                ImGui::InputInt("Target hex count", &count_);
            else
                CubeCoverApplicationBase::draw_settings();
            ImGui::InputInt("Stiffening passes", &passes_);
            ImGui::InputDouble("Stiffening weight", &weight_);
            ImGui::InputInt("Repair iterations", &repair_);
        }

        [[nodiscard]] const char* settings_error() const override {
            if (passes_ <= 0 || !std::isfinite(weight_) || weight_ < 1 || repair_ < 0)
                return "Use positive passes, weight >= 1 and iterations >= 0.";
            if (use_count_)
                return count_ > 0 ? nullptr : "Target hex count must be positive.";
            return CubeCoverApplicationBase::settings_error();
        }

        [[nodiscard]] std::unique_ptr<CubeCover> make_solver(
            const GEO::Mesh& mesh,
            GEO::Attribute<GEO::vec3>& uvw
            ) const override {
            auto solver = std::make_unique<AlgoHexCubeCover>(mesh, uvw);
            if (use_count_)
                solver->target_hex_cells = static_cast<GEO::index_t>(count_);
            else
                solver->scale = scale_;
            solver->max_stiffening_iters = static_cast<GEO::index_t>(passes_);
            solver->stiffening_weight = weight_;
            solver->repair_iterations = static_cast<GEO::index_t>(repair_);
            return solver;
        }

        int count_ = 10000, passes_ = 1, repair_ = 30;
        double weight_ = 4.;
        bool use_count_ = false;
    };
}
