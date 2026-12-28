// Offline reference only. Compile against libigl and Eigen without Geolio.
#include <igl/comb_cross_field.h>
#include <igl/comb_frame_field.h>
#include <igl/compute_frame_field_bisectors.h>
#include <igl/cross_field_mismatch.h>
#include <igl/cut_mesh.h>
#include <igl/cut_mesh_from_singularities.h>
#include <igl/find_cross_field_singularities.h>
#include <igl/grad.h>
#include <igl/doublearea.h>
#include <igl/local_basis.h>
#include <iomanip>
#include <iostream>

/// Generate the combing, cutting and gradient reference on an irregular tetrahedron.
int main() {
    Eigen::MatrixXd vertices(4, 3);
    vertices << 0, 0, 0, 2, 0, 0, 0.1, 1.5, 0, 0.4, 0.2, 1.1;
    Eigen::MatrixXi faces(4, 3);
    faces << 0, 2, 1, 0, 1, 3, 1, 2, 3, 2, 0, 3;
    Eigen::MatrixXd first, second, normals, bisector, perpendicular, combed, other;
    igl::local_basis(vertices, faces, first, second, normals);
    igl::compute_frame_field_bisectors(vertices, faces, first, second, bisector, perpendicular);
    igl::comb_cross_field(vertices, faces, bisector, perpendicular, combed, other);
    Eigen::MatrixXi mismatch, seams, cut_faces;
    Eigen::VectorXi singular, indices;
    igl::cross_field_mismatch(vertices, faces, combed, other, true, mismatch);
    igl::find_cross_field_singularities(vertices, faces, mismatch, singular, indices);
    igl::cut_mesh_from_singularities(vertices, faces, mismatch, seams);
    Eigen::MatrixXd cut_vertices, aligned_first, aligned_second;
    igl::comb_frame_field(vertices, faces, first, second, combed, other, aligned_first, aligned_second);
    igl::cut_mesh(vertices, faces, seams, cut_vertices, cut_faces);
    Eigen::SparseMatrix<double> gradient;
    Eigen::VectorXd area;
    igl::grad(cut_vertices, cut_faces, gradient);
    igl::doublearea(cut_vertices, cut_faces, area);
    std::cout << std::setprecision(17) << vertices << "\n" << faces << "\n"
              << first << "\n" << second << "\n" << mismatch << "\n" << singular << "\n"
              << seams << "\n" << aligned_first << "\n" << aligned_second << "\n"
              << cut_vertices.rows() << "\n" << cut_vertices << "\n" << cut_faces << "\n"
              << area << "\n" << Eigen::MatrixXd(gradient) << "\n";
}
