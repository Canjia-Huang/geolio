#pragma once
#include <geolio/mesh/triangle_surface.h>

namespace geolio::miq
{
    /// Assign cut indices in face and corner order and return the number of UV variables per axis.
    [[nodiscard]] int cut_surface(const TriangleSurface& surface, const Eigen::MatrixX3i& seams, Eigen::MatrixXi& cut_faces);

    /// Rows are XYZ gradients of the three barycentric coordinates on the original face.
    struct TriangleGradient {
        Eigen::Matrix3d basis;
        double double_area;
    };

    /// Compute the linear finite element basis once, independently of cut indices.
    [[nodiscard]] TriangleGradient gradient(const TriangleSurface& surface, int face);
}
