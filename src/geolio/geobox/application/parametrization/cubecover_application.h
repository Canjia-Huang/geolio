#pragma once
#include "cubecover_application_base.h"

namespace geolio::geobox
{
    /// Fit cell-corner coordinates using a supplied cell frame field.
    class CubeCoverApplication : public CubeCoverApplicationBase {
    public:
        explicit CubeCoverApplication(ApplicationObjects& objects)
            : CubeCoverApplicationBase(
                "CubeCover", objects, "cubecover_uvw", CubeCover::Mode::IntegerGridMap, "CubeCover Grid") {
            reference_note_ = "Fits UVW gradients using CubeCover equations (8)–(10). "
                              "Requires three axes per tetrahedron. Integer rounding may invert cells.";
        }

    protected:
        [[nodiscard]] std::unique_ptr<CubeCover> make_solver(
            const GEO::Mesh& mesh,
            GEO::Attribute<GEO::vec3>& uvw
            ) const override {
            auto solver = std::make_unique<CubeCover>(mesh, uvw);
            solver->scale = scale_;
            return solver;
        }
    };
}
