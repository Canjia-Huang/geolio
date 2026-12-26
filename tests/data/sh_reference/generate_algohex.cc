// Offline reference driver. Build against upstream AlgoHex, without linking geolio.
#include <AlgoHex/FieldConstraintGenerator.hh>
#include <AlgoHex/SmoothOctahedralFieldGenerator.hh>
#include <algorithm>
#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
int main() {
    AlgoHex::TetMesh mesh;
    for (int i = 0; i < 27; i++) {
        AlgoHex::Point p(i % 3 - 1, i / 3 % 3 - 1, i / 9 - 1);
        if (i != 13)
            p.normalize();
        mesh.add_vertex(p);
    }
    for (int origin : {0, 1, 3, 4, 9, 10, 12, 13}) {
        std::array<int, 3> steps{1, 3, 9};
        do {
            int a = origin + steps[0], b = a + steps[1];
            if (steps[1] != (steps[0] == 9 ? 1 : 3 * steps[0]))
                std::swap(a, b);
            mesh.add_cell(AlgoHex::VH(origin), AlgoHex::VH(a), AlgoHex::VH(b), AlgoHex::VH(origin + 13),
                          true);
        } while (std::next_permutation(steps.begin(), steps.end()));
    }
    auto faces = mesh.request_face_property<int>("AlgoHex::FeatureFaces", 0);
    for (auto f : mesh.faces())
        if (mesh.is_boundary(f))
            faces[f] = 1;
    AlgoHex::FaceNormalCache cache(mesh);
    AlgoHex::DihedralFeatureDetector detector(mesh, cache);
    auto edges = detector.compute(70.);
    AlgoHex::FieldConstraintGenerator cg(mesh, cache);
    cg.add_partial_constraints_from_feature_edges(edges);
    std::cerr << mesh.n_cells() << " tets " << edges.size() << " sharp "
              << AlgoHex::get_vertex_normal_constraints(mesh).size() << " constraints\n";
    AlgoHex::SmoothOctahedralFieldGenerator solver(mesh);
    solver.solve_spherical_harmonic_coefficients(100.);
    solver.project();
    auto projected =
        mesh.request_vertex_property<AlgoHex::SHCoeffs>("scaled vertex spherical harmonic coefficients");
    for (int steps : {0, 8}) {
        if (steps)
            solver.iterate(steps, 100.);
        std::ofstream out("algohex_" + std::to_string(steps) + ".txt");
        out << std::setprecision(17);
        for (auto v : mesh.vertices()) {
            for (int j = 0; j < 9; j++)
                out << (j ? " " : "") << projected[v][j];
            out << "\n";
        }
    }
}
