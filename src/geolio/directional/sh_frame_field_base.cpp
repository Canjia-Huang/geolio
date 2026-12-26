#include "sh_frame_field_base.h"
#include "spherical_harmonics.h"
#include <geolio/common/log.h>
#include <stdexcept>

namespace geolio
{
    bool SHFrameFieldBase::has_cell_output(const double* coefficients) const {
        if (!mesh_.cells.nb())
            return false;
        if (!coefficients)
            LOG::Fail(std::invalid_argument("Missing cell SH output"));
        return true;
    }

    void SHFrameFieldBase::compute_frames(double* frames) const {
        compute(frames);
        for (const GEO::index_t c : mesh_.cells) {
            double* block = frames + std::size_t{9} * c;
            // Read all coefficients before replacing them with the three column vectors.
            const Eigen::Matrix3d rotation = sh4::project(Eigen::Map<const sh4::Coefficients>(block));
            Eigen::Map<Eigen::Matrix3d> axes(block);
            axes = rotation;
        }
    }
}
