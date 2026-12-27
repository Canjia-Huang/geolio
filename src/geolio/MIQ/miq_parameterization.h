// This file is part of libigl, a simple c++ geometry processing library.
//
// Copyright (C) 2014 Daniele Panozzo <daniele.panozzo@gmail.com>, Olga Diamanti <olga.diam@gmail.com>, Kevin
// Walliman <wkevin@student.ethz.ch>
//
// This Source Code Form is subject to the terms of the Mozilla Public License
// v. 2.0. If a copy of the MPL was not distributed with this file, You can
// obtain one at http://mozilla.org/MPL/2.0/.
#ifndef GEOLIO_MIQ_PARAMETERIZATION_H
#define GEOLIO_MIQ_PARAMETERIZATION_H
#include "miq_surface.h"
namespace geolio
{
    class MixedIntegerQuadrangulation;
}

namespace geolio::miq
{
    /// Solve on the cut mesh. uv contains one pair per cut vertex and indices
    /// maps original triangle corners to rows. Inputs remain caller-owned.
    void miq(
        const Surface& surface,
        const MixedIntegerQuadrangulation& settings,
        const Eigen::MatrixXd& first,
        const Eigen::MatrixXd& second,
        Eigen::MatrixXd& uv,
        Eigen::MatrixXi& indices);
}
#endif
