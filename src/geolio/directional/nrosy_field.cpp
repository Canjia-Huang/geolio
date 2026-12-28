// This file is part of libigl, a simple c++ geometry processing library.
//
// Copyright (C) 2014 Daniele Panozzo <daniele.panozzo@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public License
// v. 2.0. If a copy of the MPL was not distributed with this file, You can
// obtain one at http://mozilla.org/MPL/2.0/.

#include "nrosy_field.h"
#include "triangle_field_geometry.h"

#include <geolio/common/log.h>
#include <stdexcept>
#include <algorithm>
#include <array>
#include <cassert>
#include <limits>
#include <cmath>
#include <numbers>

#include <Eigen/Geometry>
#include <Eigen/Sparse>
#include <queue>

#include <gmm/gmm.h>
#include <CoMISo/Solver/ConstrainedSolver.hh>
#include <CoMISo/Solver/MISolver.hh>
#include <CoMISo/Solver/GMM_Tools.hh>

namespace geolio
{
    /// Check before converting fractional jumps to signed solver indices.
    static int checked_jump(double value) {
        const double jump = std::round(value);
        if (!(jump >= std::numeric_limits<int>::min() && jump <= std::numeric_limits<int>::max())) {
            LOG::Fail(std::runtime_error("N-RoSy jump outside signed index range"));
        }
        return static_cast<int>(jump);
    }

    void NRosyField::index_edges() {
        // Number each edge once. The first incident face traverses low to high.
        // Sorted pairs preserve the mixed-integer variable order across meshes.
        std::vector<std::array<GEO::index_t, 3>> edges;
        edges.reserve(mesh_.facet_corners.nb());
        for (const auto face : mesh_.facets) {
            for (GEO::index_t local = 0; local < 3; ++local) {
                const auto first = mesh_.facets.vertex(face, local);
                const auto second = mesh_.facets.vertex(face, (local + 1) % 3);
                if (first < second || mesh_.facets.adjacent(face, local) == GEO::NO_FACET) {
                    edges.push_back({std::min(first, second), std::max(first, second), 3 * face + local});
                }
            }
        }
        std::sort(edges.begin(), edges.end());
        endpoints.resize(edges.size(), 2);
        edge_faces.setConstant(edges.size(), 2, -1);
        face_edges.resize(mesh_.facets.nb(), 3);
        boundary.resize(edges.size());
        for (std::size_t edge = 0; edge < edges.size(); ++edge) {
            const auto [low, high, corner] = edges[edge];
            if (edge && edges[edge - 1][0] == low && edges[edge - 1][1] == high) {
                LOG::Fail(std::invalid_argument("N-RoSy requires manifold edges"));
            }
            const auto face = corner / 3;
            const auto local = corner % 3;
            const auto neighbor = mesh_.facets.adjacent(face, local);
            const int side = mesh_.facets.vertex(face, local) == low ? 0 : 1;
            endpoints.row(edge) << static_cast<int>(low), static_cast<int>(high);
            edge_faces(edge, side) = static_cast<int>(face);
            face_edges(face, local) = static_cast<int>(edge);
            boundary[edge] = neighbor == GEO::NO_FACET;
            if (!boundary[edge]) {
                edge_faces(edge, 1 - side) = static_cast<int>(neighbor);
                face_edges(neighbor, triangle_field::opposite(mesh_, face, local)) = static_cast<int>(edge);
            }
        }
    }

    NRosyField::NRosyField(const GEO::Mesh& mesh) : mesh_(mesh) {
        Eigen::MatrixXd normals;
        triangle_field::validate(mesh_, &normals);
        index_edges();

        // Generate reference frames
        bases.reserve(mesh_.facets.nb());
        for (const auto fid : mesh_.facets) {
            // First edge
            Eigen::Vector3d e1 = triangle_field::corner(mesh_, fid, 1) - triangle_field::corner(mesh_, fid, 0);
            e1.normalize();
            Eigen::Vector3d e2 = normals.row(fid);
            e2 = e2.cross(e1);
            e2.normalize();

            Eigen::Matrix<double, 2, 3> TP;
            TP << e1.transpose(), e2.transpose();
            bases.push_back(TP);
        }

        angles = Eigen::VectorXd::Zero(mesh_.facets.nb());
        jumps = Eigen::VectorXi::Zero(endpoints.rows());
        jump_fixed.resize(endpoints.rows());

        compute_transport(normals);
        reset_constraints();
    }

    void NRosyField::set_soft_alpha(double alpha) {
        if (!(alpha >= 0 && alpha <= 1)) {
            LOG::Fail(std::invalid_argument("Invalid N-RoSy soft weight"));
        }
        soft_alpha = alpha;
    }

    void NRosyField::assemble(const int degree) {
        // Edge energy (theta_i - theta_j + transport_angles + jump * 2 pi / N)^2.
        // Eliminate fixed entries directly, retaining face-then-edge variable order.
        int count = 0;
        angle_variable = Eigen::VectorXi::Constant(mesh_.facets.nb(), -1);
        for (const auto face : mesh_.facets) {
            if (!hard_fixed[face]) {
                angle_variable(face) = count++;
            }
        }
        jump_variable = Eigen::VectorXi::Constant(edge_faces.rows(), -1);
        for (int edge = 0; edge < edge_faces.rows(); ++edge) {
            if (!jump_fixed[edge]) {
                jump_variable(edge) = count++;
            }
        }
        const double step = 2 * std::numbers::pi / degree;
        b = Eigen::VectorXd::Zero(count);
        std::vector<Eigen::Triplet<double>> entries;
        entries.reserve(9 * edge_faces.rows());
        for (int edge = 0; edge < edge_faces.rows(); ++edge) {
            if (boundary[edge]) {
                continue;
            }
            const int first = edge_faces(edge, 0);
            const int second = edge_faces(edge, 1);
            const std::array<int, 3> variables = {
                angle_variable(first), angle_variable(second), jump_variable(edge)
            };
            const std::array<double, 3> fixed = {hard(first), hard(second), static_cast<double>(jumps(edge))};
            const std::array<double, 3> factors = {1, -1, step};
            for (int i = 0; i < 3; ++i) {
                const int row = variables[i];
                if (row < 0) {
                    continue;
                }
                for (int j = 0; j < 3; ++j) {
                    const double coefficient = 2 * factors[i] * factors[j];
                    if (variables[j] < 0) {
                        b(row) -= coefficient * fixed[j];
                    } else {
                        entries.emplace_back(row, variables[j], coefficient);
                    }
                }
                b(row) -= 2 * factors[i] * transport_angles(edge);
            }
        }

        A.resize(count, count);
        A.setFromTriplets(entries.begin(), entries.end());
        if (!soft_weights.isZero(0)) {
            A *= 1.0 - soft_alpha;
            b *= 1.0 - soft_alpha;
            for (const auto face : mesh_.facets) {
                const int row = angle_variable(face);
                if (row >= 0 && soft_weights(face) > 0) {
                    A.coeffRef(row, row) += soft_alpha * soft_weights(face);
                    b(row) += soft_weights(face) * soft(face) * soft_alpha;
                }
            }
        }
    }

    void NRosyField::solve_continuous() {
        Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> solver;
        solver.compute(A);
        if (solver.info() != Eigen::Success) {
            LOG::Fail(std::runtime_error("N-RoSy factorization failed"));
        }
        Eigen::VectorXd x = solver.solve(b);
        if (solver.info() != Eigen::Success || !x.allFinite()) {
            LOG::Fail(std::runtime_error("N-RoSy solve failed"));
        }

        for (const auto i : mesh_.facets) {
            if (angle_variable[i] != -1) {
                angles[i] = x(angle_variable[i]);
            } else {
                angles[i] = hard[i];
            }
        }

        for (int i = 0; i < edge_faces.rows(); ++i) {
            if (jump_variable[i] != -1) {
                jumps[i] = checked_jump(x[jump_variable[i]]);
            }
        }
    }

    void NRosyField::solve_integer(const Solver solver_type) {
        const int n = static_cast<int>(A.rows());

        gmm::col_matrix<gmm::wsvector<double>> gmm_A;
        std::vector<double> gmm_b;
        std::vector<int> ids_to_round;
        std::vector<double> x;

        gmm_A.resize(n, n);
        gmm_b.resize(n);
        x.resize(n);

        // Convert the reduced sparse system to CoMISo storage.
        for (int column = 0; column < A.outerSize(); ++column) {
            for (Eigen::SparseMatrix<double>::InnerIterator it(A, column); it; ++it) {
                gmm_A(it.row(), it.col()) += it.value();
            }
        }

        for (int i = 0; i < n; ++i) {
            gmm_b[i] = b[i];
        }

        // Only free jumps are integer variables.
        for (int i = 0; i < jump_variable.size(); ++i) {
            if (jump_variable[i] != -1) {
                ids_to_round.push_back(jump_variable[i]);
            }
        }

        // Hard constraints have already been eliminated.
        gmm::row_matrix<gmm::wsvector<double>> gmm_C(0, n);

        COMISO::ConstrainedSolver cs;
        cs.misolver().set_gurobi_rounding(solver_type == Solver::gurobi_rounding);
        cs.misolver().set_cplex_rounding(solver_type == Solver::cplex_rounding);
        cs.misolver().set_no_rounding(solver_type == Solver::no_rounding);
        cs.misolver().set_direct_rounding(solver_type == Solver::direct_rounding);
        cs.misolver().set_multiple_rounding(solver_type == Solver::multiple_rounding);
        // Iterative rounding is selected when all other flags are false.
        cs.solve(gmm_C, gmm_A, x, gmm_b, ids_to_round, 0.0, false, true);

        if (x.size() != n || !std::all_of(x.begin(), x.end(), [](double value) { return std::isfinite(value); })) {
            LOG::Fail(std::runtime_error("Invalid CoMISo N-RoSy solution"));
        }
        for (const auto i : mesh_.facets) {
            if (angle_variable[i] != -1) {
                angles[i] = x[angle_variable[i]];
            } else {
                angles[i] = hard[i];
            }
        }

        for (int i = 0; i < edge_faces.rows(); ++i) {
            if (jump_variable[i] != -1) {
                jumps[i] = checked_jump(x[jump_variable[i]]);
            }
        }
    }

    void NRosyField::fix_jumps() {
        for (int i = 0; i < jumps.rows(); ++i) {
            jump_fixed[i] = true;
        }
    }

    std::size_t NRosyField::frame_value_count() const {
        if (degree <= 0) {
            LOG::Fail(std::invalid_argument("N-RoSy degree must be positive"));
        }
        if (value_count() > std::numeric_limits<std::size_t>::max() / sizeof(double) / degree) {
            LOG::Fail(std::overflow_error("N-RoSy frame buffer exceeds addressable memory"));
        }
        return value_count() * degree;
    }

    void NRosyField::compute_frames(double* frames) {
        if (!frames) {
            LOG::Fail(std::invalid_argument("N-RoSy requires a frame buffer"));
        }
        (void)frame_value_count();
        solve(degree, nullptr, solver);
        const double step = 2 * std::numbers::pi / degree;
        for (const auto face : mesh_.facets) {
            for (int axis = 0; axis < degree; ++axis) {
                Eigen::Map<Eigen::Vector3d> output(frames);
                output = direction(face, angles(face) + axis * step);
                frames += 3;
            }
        }
    }

    void NRosyField::anchor_components(double angle) {
        if (!std::isfinite(angle)) {
            LOG::Fail(std::invalid_argument("N-RoSy anchor angle must be finite"));
        }
        std::vector<bool> visited(mesh_.facets.nb(), false);
        std::queue<int> pending;
        for (const auto start : mesh_.facets) {
            if (visited[start]) {
                continue;
            }
            set_hard_constraint(start, direction(start, angle));
            pending.push(start);
            visited[start] = true;
            while (!pending.empty()) {
                const int face = pending.front();
                pending.pop();
                for (int local = 0; local < 3; ++local) {
                    const auto neighbor = mesh_.facets.adjacent(face, local);
                    if (neighbor != GEO::NO_FACET && !visited[neighbor]) {
                        visited[neighbor] = true;
                        pending.push(neighbor);
                    }
                }
            }
        }
    }

    void NRosyField::compute(double* directions, double* indices) {
        if (!directions) {
            LOG::Fail(std::invalid_argument("N-RoSy requires a facet direction buffer"));
        }
        Eigen::VectorXd turns;
        solve(degree, indices ? &turns : nullptr, solver);
        for (const auto face : mesh_.facets) {
            Eigen::Map<Eigen::Vector3d> axis(directions + 3 * face);
            axis = direction(face, angles(face));
        }
        if (indices) {
            std::copy_n(turns.data(), mesh_.vertices.nb(), indices);
        }
    }

    Eigen::MatrixXd NRosyField::compute(int degree, Eigen::VectorXd* indices, Solver solver_type) {
        Eigen::MatrixXd result(mesh_.facets.nb(), 3);
        solve(degree, indices, solver_type);
        for (const auto face : mesh_.facets) {
            result.row(face) = direction(face, angles(face));
        }
        return result;
    }

    void NRosyField::solve(int degree, Eigen::VectorXd* indices, Solver solver_type) {
        if (degree < 1) {
            LOG::Fail(std::invalid_argument("N-RoSy degree must be positive"));
        }
        if (solver_type < Solver::SimplicialLDLT || solver_type > Solver::iterative) {
            LOG::Fail(std::invalid_argument("Unknown N-RoSy solver"));
        }
        std::fill(jump_fixed.begin(), jump_fixed.end(), false);
        jumps.setZero();
        reduce_space(degree);
        if (soft_alpha == 1.0 && !soft_weights.isZero(0)) {
            // With no smoothness term, free jumps and unconstrained angles
            // have zero diagonal. Read the prescribed angles directly.
            for (const auto face : mesh_.facets) {
                if (!hard_fixed[face] && soft_weights(face) == 0) {
                    LOG::Fail(std::invalid_argument("Fully soft N-RoSy requires a direction on every face"));
                }
                angles(face) = hard_fixed[face] ? hard(face) : soft(face);
            }
            for (int edge = 0; edge < edge_faces.rows(); ++edge) {
                if (!boundary[edge]) {
                    jumps(edge) = checked_jump((degree * 0.5) / std::numbers::pi *
                        (angles(edge_faces(edge, 1)) - angles(edge_faces(edge, 0)) - transport_angles(edge)));
                }
            }
        } else {
            solve_reduced(degree, solver_type);
        }
        if (!angles.allFinite()) {
            LOG::Fail(std::runtime_error("Non-finite N-RoSy angles"));
        }
        if (indices) {
            auto result_indices = singularities(degree);
            if (!result_indices.allFinite()) {
                LOG::Fail(std::runtime_error("Non-finite N-RoSy singularity index"));
            }
            indices->swap(result_indices);
        }
    }

    void NRosyField::solve_reduced(int degree, Solver solver_type) {
        assemble(degree);
        if (!A.rows()) {
            angles = hard;
        } else if (solver_type == Solver::SimplicialLDLT) {
            solve_continuous();
            fix_jumps();
            assemble(degree);
            if (A.rows()) {
                solve_continuous();
            }
        } else {
            solve_integer(solver_type);
        }
    }

    void NRosyField::set_hard_constraint(const int fid, const Eigen::Vector3d& v) {
        hard(fid) = local_angle(fid, v);
        hard_fixed[fid] = true;
    }

    void NRosyField::set_soft_constraint(const int fid, const double w, const Eigen::Vector3d& v) {
        if (!(w >= 0 && w <= 1)) {
            LOG::Fail(std::invalid_argument("Invalid N-RoSy constraint weight"));
        }
        soft(fid) = local_angle(fid, v);
        soft_weights(fid) = w;
    }

    void NRosyField::reset_constraints() {
        hard_fixed.assign(mesh_.facets.nb(), false);
        hard = Eigen::VectorXd::Zero(mesh_.facets.nb());

        soft = Eigen::VectorXd::Zero(mesh_.facets.nb());
        soft_weights = Eigen::VectorXd::Zero(mesh_.facets.nb());
    }

    void NRosyField::compute_transport(const Eigen::MatrixXd& normals) {
        transport_angles.setZero(endpoints.rows());

        // Dynamic Eigen products retain the original unfolding reduction order.
        for (int eid = 0; eid < edge_faces.rows(); ++eid) {
            if (!boundary[eid]) {
                int fid0 = edge_faces(eid, 0);
                int fid1 = edge_faces(eid, 1);

                Eigen::Vector3d N0 = normals.row(fid0);

                // find common edge on triangle 0 and 1
                int fid0_vc = -1;
                int fid1_vc = -1;
                for (int i = 0; i < 3; ++i) {
                    if (endpoints(eid, 0) == mesh_.facets.vertex(fid0, i)) {
                        fid0_vc = i;
                    }
                    if (endpoints(eid, 1) == mesh_.facets.vertex(fid1, i)) {
                        fid1_vc = i;
                    }
                }
                assert(fid0_vc != -1);
                assert(fid1_vc != -1);

                Eigen::Vector3d common_edge = triangle_field::corner(mesh_, fid0, (fid0_vc + 1) % 3) -
                                              triangle_field::corner(mesh_, fid0, fid0_vc);
                common_edge.normalize();

                // Map the two triangles in a new space where the common edge is the x axis and the N0 the z axis
                Eigen::MatrixXd P(3, 3);
                Eigen::VectorXd o = triangle_field::corner(mesh_, fid0, fid0_vc);
                Eigen::VectorXd tmp = -N0.cross(common_edge);
                P << common_edge, tmp, N0;
                P.transposeInPlace();

                Eigen::MatrixXd V0(3, 3);
                V0.row(0) = triangle_field::corner(mesh_, fid0, 0).transpose() - o;
                V0.row(1) = triangle_field::corner(mesh_, fid0, 1).transpose() - o;
                V0.row(2) = triangle_field::corner(mesh_, fid0, 2).transpose() - o;

                V0 = (P * V0.transpose()).transpose();

                Eigen::MatrixXd V1(3, 3);
                V1.row(0) = triangle_field::corner(mesh_, fid1, 0).transpose() - o;
                V1.row(1) = triangle_field::corner(mesh_, fid1, 1).transpose() - o;
                V1.row(2) = triangle_field::corner(mesh_, fid1, 2).transpose() - o;
                V1 = (P * V1.transpose()).transpose();

                // compute rotation R such that R * N1 = N0
                // i.e. map both triangles to the same plane
                double alpha = -std::atan2(V1((fid1_vc + 2) % 3, 2), V1((fid1_vc + 2) % 3, 1));

                Eigen::MatrixXd R(3, 3);
                R << 1, 0, 0, 0, std::cos(alpha), -std::sin(alpha), 0, std::sin(alpha), std::cos(alpha);
                V1 = (R * V1.transpose()).transpose();

                // measure the angle between the reference frames
                // k_ij is the angle between the triangle on the left and the one on the right
                Eigen::VectorXd ref0 = V0.row(1) - V0.row(0);
                Eigen::VectorXd ref1 = V1.row(1) - V1.row(0);

                ref0.normalize();
                ref1.normalize();

                double ktemp = std::atan2(ref1(1), ref1(0)) - std::atan2(ref0(1), ref0(0));

                if (!std::isfinite(ktemp)) {
                    LOG::Fail(std::runtime_error("Invalid N-RoSy transport angle"));
                }
                transport_angles[eid] = ktemp;
            }
        }
    }

    void NRosyField::reduce_space(int degree) {
        std::vector<bool> visited(mesh_.facets.nb(), false);
        std::vector<bool> starting(mesh_.facets.nb(), false);

        std::queue<int> q;
        for (const auto i : mesh_.facets) {
            if (hard_fixed[i] || (soft_alpha > 0 && soft_weights[i] != 0)) {
                q.push(i);
                starting[i] = true;
            }
        }

        // Fix one zero jump for each face reached by the spanning forest.
        while (!q.empty()) {
            int c = q.front();
            q.pop();

            visited[c] = true;
            for (int i = 0; i < 3; ++i) {
                int eid = face_edges(c, i);
                const auto fid = mesh_.facets.adjacent(c, i);

                // skip borders
                if (fid != GEO::NO_FACET) {
                    // for every neighbouring face
                    if (!visited[fid] && !starting[fid]) {
                        jump_fixed[eid] = true;
                        jumps[eid] = 0;
                        visited[fid] = true;
                        q.push(fid);
                    }
                } else {
                    // fix borders
                    jump_fixed[eid] = true;
                    jumps[eid] = 0;
                }
            }
        }

        if (std::find(visited.begin(), visited.end(), false) != visited.end()) {
            LOG::Fail(std::invalid_argument("N-RoSy requires a constraint in each connected component"));
        }

        // Measure the nearest jump in units of 2 pi / degree.
        for (const auto i : mesh_.facets) {
            if (hard_fixed[i]) {
                for (int j = 0; j < 3; ++j) {
                    const auto fid = mesh_.facets.adjacent(i, j);
                    if ((fid != GEO::NO_FACET) && (hard_fixed[fid])) {
                        // i and fid are adjacent and fixed
                        int eid = face_edges(i, j);
                        int fid0 = edge_faces(eid, 0);
                        int fid1 = edge_faces(eid, 1);

                        jump_fixed[eid] = true;
                        jumps[eid] = checked_jump(
                            (degree * 0.5) / std::numbers::pi * (hard(fid1) - hard(fid0) - transport_angles(eid))
                        );
                    }
                }
            }
        }
    }

    double NRosyField::local_angle(int fid, const Eigen::Vector3d& v) {
        if (fid < 0 || fid >= mesh_.facets.nb() || !v.allFinite()) {
            LOG::Fail(std::invalid_argument("Invalid N-RoSy face or constraint"));
        }
        Eigen::Vector2d vp = bases[fid] * v;

        if (!vp.allFinite() || vp.isZero(0)) {
            LOG::Fail(std::invalid_argument("Expected a nonzero tangent projection"));
        }
        return std::atan2(vp(1), vp(0));
    }

    Eigen::Vector3d NRosyField::direction(int fid, double a) {
        Eigen::Vector2d vp(std::cos(a), std::sin(a));
        return vp.transpose() * bases[fid];
    }

    Eigen::VectorXd NRosyField::angle_defect() const {
        Eigen::VectorXd defects = Eigen::VectorXd::Constant(mesh_.vertices.nb(), -2 * std::numbers::pi);

        for (const auto i : mesh_.facets) {
            for (int j = 0; j < 3; ++j) {
                Eigen::Vector3d a =
                    triangle_field::corner(mesh_, i, (j + 1) % 3) - triangle_field::corner(mesh_, i, j);
                Eigen::Vector3d b =
                    triangle_field::corner(mesh_, i, (j + 2) % 3) - triangle_field::corner(mesh_, i, j);
                double t = a.transpose() * b;
                t /= (a.norm() * b.norm());
                defects(mesh_.facets.vertex(i, j)) += std::acos(std::clamp(t, -1.0, 1.0));
            }
        }

        return defects;
    }

    Eigen::VectorXd NRosyField::singularities(int degree) const {
        // Combine oriented transport and angle defects before adding jumps.

        Eigen::VectorXd indices = Eigen::VectorXd::Zero(mesh_.vertices.nb());

        // Accumulate signed transport in sorted edge order.
        for (int i = 0; i < endpoints.rows(); ++i) {
            if (!boundary[i]) {
                indices(endpoints(i, 0)) -= transport_angles(i);
                indices(endpoints(i, 1)) += transport_angles(i);
            }
        }

        indices += angle_defect();

        // Convert radians to turns.
        indices = indices / (2 * std::numbers::pi);

        // Round the transport contribution to whole turns.
        for (int i = 0; i < indices.size(); ++i) {
            indices(i) = std::round(indices(i));
        }

        for (int i = 0; i < endpoints.rows(); ++i) {
            if (!boundary[i]) {
                indices(endpoints(i, 0)) -= double(jumps(i)) / double(degree);
                indices(endpoints(i, 1)) += double(jumps(i)) / double(degree);
            }
        }

        // Boundary vertices carry no interior index.
        for (int i = 0; i < endpoints.rows(); ++i) {
            if (boundary[i]) {
                indices(endpoints(i, 0)) = 0;
                indices(endpoints(i, 1)) = 0;
            }
        }

        return indices;
    }
}
