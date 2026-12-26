#pragma once
#include <geogram/mesh/mesh.h>
#include <Eigen/Core>

namespace geolio::test
{
    /**
     * @brief Load the shared TetWild fixture and connect its tetrahedra.
     * @param[out] mesh Input mesh for the frame field solver.
     */
    void load_tetwild_mesh(GEO::Mesh& mesh);

    /**
     * @brief Save one oriented hex per tetrahedron and verify the reloaded .geogram file.
     * @param[in] mesh Connected tetrahedral mesh with distinct cell centers.
     * @param[in] cells One SH column of norm sqrt(12) per cell in mesh order.
     * @details The current test name determines the output path. Opposite faces share
     *          a local frame_axis label. Each hex stores its input sh_coefficients.
     */
    void export_sh_frames(const GEO::Mesh& mesh, const Eigen::Matrix<double, 9, Eigen::Dynamic>& cells);
}
