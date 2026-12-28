// This file is part of libigl, a simple c++ geometry processing library.
//
// Copyright (C) 2014 Daniele Panozzo <daniele.panozzo@gmail.com>, Olga Diamanti <olga.diam@gmail.com>, Kevin
// Walliman <wkevin@student.ethz.ch>
//
// This Source Code Form is subject to the terms of the Mozilla Public License
// v. 2.0. If a copy of the MPL was not distributed with this file, You can
// obtain one at http://mozilla.org/MPL/2.0/.

//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/9/19.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#include "miq_problem.h"
#include <geolio/directional/triangle_field_geometry.h>
#include "cross_field_matching.h"
#include <geolio/directional/nrosy_field.h>
#include <geolio/common/log.h>
#include <geogram/basic/geometry.h>
#include <Eigen/Geometry>
#include <Eigen/SVD>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <complex>
#include <limits>
#include <list>
#include <stdexcept>
#include <gmm/gmm.h>
#include <CoMISo/Solver/ConstrainedSolver.hh>
#include <CoMISo/Solver/MISolver.hh>
#include <CoMISo/Solver/GMM_Tools.hh>

namespace geolio::miq
{
    TriangleGradient gradient(const GEO::Mesh& mesh, GEO::index_t face) {
        if (face >= mesh.facets.nb() || mesh.facets.nb_vertices(face) != 3 ||
            mesh.vertices.single_precision() || (mesh.vertices.dimension() != 2 && mesh.vertices.dimension() != 3)) {
            LOG::Fail(std::invalid_argument("Expected a double-precision 2D or 3D triangle for MIQ gradient"));
        }
        TriangleGradient result;
        Eigen::Matrix<double, 2, 3> directions;
        const Eigen::RowVector3d ab =
            triangle_field::corner(mesh, face, 1) - triangle_field::corner(mesh, face, 0);
        const Eigen::RowVector3d bc =
            triangle_field::corner(mesh, face, 2) - triangle_field::corner(mesh, face, 1);
        const Eigen::RowVector3d ca =
            triangle_field::corner(mesh, face, 0) - triangle_field::corner(mesh, face, 2);
        const Eigen::RowVector3d normal = bc.cross(ca);
        const double area = std::sqrt(normal.dot(normal));
        if (!(area > 0) || !std::isfinite(area)) {
            LOG::Fail(std::invalid_argument("Degenerate MIQ gradient"));
        }
        // Preserve the projected area and normalization order used before integer rounding.
        result.double_area = 0;
        for (int axis = 0; axis < 3; ++axis) {
            const int next = (axis + 1) % 3;
            const double projected = ca[axis] * -bc[next] - ca[next] * -bc[axis];
            result.double_area += projected * projected;
        }
        result.double_area = std::sqrt(result.double_area);
        const Eigen::RowVector3d unit = normal / area;
        directions.row(0) = unit.cross(ca);
        directions.row(1) = unit.cross(ab);
        // Use runtime-width reductions to retain the original Eigen summation order.
        directions.block(0, 0, 1, 3).normalize();
        directions.block(1, 0, 1, 3).normalize();
        directions.row(0) *= ca.norm() / area;
        directions.row(1) *= ab.norm() / area;
        result.basis.row(1) = directions.row(0);
        result.basis.row(2) = directions.row(1);
        result.basis.row(0) = -directions.row(0) - directions.row(1);
        if (!result.basis.allFinite() || !std::isfinite(result.double_area)) {
            LOG::Fail(std::runtime_error("Non-finite triangle gradient"));
        }
        return result;
    }

    namespace detail
    {
        Problem::Problem(
            const GEO::Mesh& input,
            const double diagonal,
            const CrossFieldMatching& matching,
            const MixedIntegerQuadrangulation& options,
            Eigen::MatrixXi& indices
            ) : mesh(input), field(matching), cut_faces(indices),
              cut_count(field.cut_surface(mesh, indices)), scale(options.scale / diagonal), settings(options),
              weights(Eigen::VectorXd::Ones(mesh.facets.nb())) {
            index_seams();
            constexpr int limit = std::numeric_limits<int>::max();
            if (cut_count > (limit - 1) / 2 - translations || settings.hard_features.size() > limit / 2) {
                LOG::Fail(std::overflow_error("MIQ system exceeds signed solver index limits"));
            }
            gradients.reserve(mesh.facets.nb());
            first_cut_vertex.setConstant(mesh.vertices.nb(), -1);
            for (const auto face : mesh.facets) {
                gradients.push_back(gradient(mesh, face));
                for (GEO::index_t local = 0; local < 3; ++local) {
                    int& index = first_cut_vertex(mesh.facets.vertex(face, local));
                    if (index < 0) {
                        index = cut_faces(face, local);
                    }
                }
            }
        }

        std::vector<std::vector<Problem::VertexInfo>> Problem::seam_chains() const {
            std::vector<std::vector<VertexInfo>> chains;

            // Visit each undirected seam once, in original face order.
            std::vector<std::list<VertexInfo>> neighbors(mesh.vertices.nb());
            for (const auto face : mesh.facets) {
                for (GEO::index_t local = 0; local < 3; ++local) {
                    const auto other = mesh.facets.adjacent(face, local);
                    if (other == GEO::NO_FACET || other <= face || !field.seams(face, local)) {
                        continue;
                    }
                    const auto first = mesh.facets.vertex(face, local);
                    const auto second = mesh.facets.vertex(face, (local + 1) % 3);
                    const auto opposite = triangle_field::opposite(mesh, face, local);
                    neighbors[first].push_back({second, face, local, other, opposite});
                    neighbors[second].push_back({first, face, local, other, opposite});
                }
            }
            std::vector<bool> terminal(mesh.vertices.nb());
            for (const auto vertex : mesh.vertices) {
                terminal[vertex] = neighbors[vertex].size() != 2 || field.singular(vertex);
            }
            for (const auto start : mesh.vertices) {
                if (!terminal[start]) {
                    continue;
                }
                while (!neighbors[start].empty()) {
                    auto& chain = chains.emplace_back();
                    chain.push_back({start, GEO::NO_FACET, GEO::NO_INDEX, GEO::NO_FACET, GEO::NO_INDEX});
                    do {
                        const auto previous = chain.back();
                        auto& outgoing = neighbors[previous.v];
                        chain.push_back(outgoing.front());
                        outgoing.pop_front();
                        auto& incident = neighbors[chain.back().v];
                        const auto it = std::find(incident.begin(), incident.end(), previous);
                        assert(it != incident.end());
                        incident.erase(it);
                    } while (!terminal[chain.back().v]);
                }
            }
            return chains;
        }

        void Problem::index_seams() {
            const auto chains = seam_chains();

            for (const auto& seam : chains) {
                // Follow the same cut side throughout the chain.
                int previous_copy;
                if (seam.size() > 2) {
                    auto v1 = seam[1];
                    auto v2 = seam[2];
                    if (cut_faces(v1.f0, (v1.k0 + 1) % 3) == cut_faces(v2.f0, v2.k0) ||
                        cut_faces(v1.f0, (v1.k0 + 1) % 3) == cut_faces(v2.f1, v2.k1)) {
                        previous_copy = cut_faces(v1.f0, v1.k0);
                    } else {
                        previous_copy = cut_faces(v1.f1, v1.k1);
                        assert(
                            cut_faces(v1.f1, (v1.k1 + 1) % 3) == cut_faces(v2.f0, v2.k0) ||
                            cut_faces(v1.f1, (v1.k1 + 1) % 3) == cut_faces(v2.f1, v2.k1)
                        );
                    }
                } else {
                    const auto v1 = seam[1];
                    previous_copy = cut_faces(v1.f0, v1.k0);
                }

                // The first entry records only the starting vertex.
                for (auto it = seam.begin() + 1; it != seam.end(); ++it) {
                    const auto vertex = *it;
                    // choose the correct side of the seam
                    int f, k, ff, kk;
                    if (previous_copy == cut_faces(vertex.f0, vertex.k0)) {
                        f = vertex.f0;
                        ff = vertex.f1;
                        k = vertex.k0;
                        kk = vertex.k1;
                    } else {
                        f = vertex.f1;
                        ff = vertex.f0;
                        k = vertex.k1;
                        kk = vertex.k0;
                        assert(previous_copy == cut_faces(vertex.f1, vertex.k1));
                    }

                    assert(mesh.facets.adjacent(f, k) == ff);
                    const int start = cut_faces(f, k);
                    const int end = cut_faces(f, (k + 1) % 3);
                    const int turns = field.mismatch(f, k);
                    seams.push_back({start, cut_faces(ff, (kk + 1) % 3), turns, translations});
                    if (it + 1 == seam.end()) {
                        seams.push_back({end, cut_faces(ff, kk), turns, translations});
                    }
                    previous_copy = end;
                }
                ++translations;
            }
        }

        int Problem::first_copy(GEO::index_t v) const {
            if (v >= mesh.vertices.nb() || first_cut_vertex(v) < 0) {
                LOG::Fail(std::invalid_argument("MIQ constraint requires a vertex incident to a triangle"));
            }
            return first_cut_vertex(v);
        }

        void Problem::assemble(
            gmm::col_matrix<gmm::wsvector<double>>& matrix,
            Eigen::Ref<Eigen::VectorXd> rhs,
            bool fit_field
            ) const {
            // Scatter K_ij = area * stiffness * grad(phi_i).grad(phi_j) to both UV
            // blocks. Accumulate XYZ components in the former sparse product order
            // to preserve the rounding decisions at half-integer thresholds.
            for (int axis = 0; axis < 3; ++axis) {
                for (const auto face : mesh.facets) {
                    const auto& element = gradients[face];
                    for (int i = 0; i < 3; ++i) {
                        const int row = 2 * cut_faces(face, i);
                        const double weighted = element.basis(i, axis) * element.double_area * weights(face);
                        if (fit_field) {
                            rhs(row) += weighted * field.cross_field[6 * face + axis];
                            rhs(row + 1) -= weighted * field.cross_field[6 * face + 3 + axis];
                        }
                        for (int j = 0; j < 3; ++j) {
                            const int column = 2 * cut_faces(face, j);
                            const double value =
                                static_cast<double>(matrix(row, column)) + 0.5 * weighted * element.basis(j, axis);
                            if (!std::isfinite(value)) {
                                LOG::Fail(std::runtime_error("Non-finite MIQ triangle stiffness"));
                            }
                            matrix(row, column) = value;
                            matrix(row + 1, column + 1) = value;
                        }
                    }
                }
            }
            if (fit_field) {
                rhs *= 0.5 * scale;
            }
        }

        void Problem::prepare_constraints(bool resolve_conflicts) {
            const bool grid_map = settings.mode == MixedIntegerQuadrangulation::Mode::IntegerGridMap;
            prepare_vertices(grid_map || settings.align_singular_vertices);
            prepare_edges(grid_map, resolve_conflicts);
            if (8ULL * seams.size() + 2ULL * equal_coordinates.size() + 2 > std::numeric_limits<int>::max()) {
                LOG::Fail(std::overflow_error("MIQ constraints exceed signed solver index limits"));
            }
            if (settings.mode != MixedIntegerQuadrangulation::Mode::Seamless) {
                for (int index = 2 * cut_count; index < 2 * (cut_count + translations); ++index) {
                    integer_variables.push_back(index);
                }
            }
            std::sort(integer_variables.begin(), integer_variables.end());
            integer_variables.erase(
                std::unique(integer_variables.begin(), integer_variables.end()), integer_variables.end());
        }

        void Problem::prepare_vertices(bool snap_singular) {
            const auto snap_copy = [&](int copy) {
                integer_variables.push_back(2 * copy);
                integer_variables.push_back(2 * copy + 1);
            };

            // With integer translations one copy suffices. With real shifts
            // all cut copies of a requested vertex must be constrained.
            const bool all_copies = settings.mode == MixedIntegerQuadrangulation::Mode::Seamless &&
                (snap_singular || !settings.round_vertices.empty());
            std::vector<bool> requested(all_copies ? mesh.vertices.nb() : 0, false);
            const auto snap_vertex = [&](GEO::index_t vertex) {
                const int copy = first_copy(vertex);
                if (all_copies) {
                    requested[vertex] = true;
                } else {
                    snap_copy(copy);
                }
            };

            // Pin the first singularity, or vertex zero on a regular field.
            GEO::index_t anchor = GEO::NO_VERTEX;
            for (const auto vertex : mesh.vertices) {
                if (field.singular(vertex)) {
                    if (anchor == GEO::NO_VERTEX) {
                        anchor = vertex;
                    }
                    if (snap_singular) {
                        snap_vertex(vertex);
                    }
                }
            }
            fixed = 2 * first_copy(anchor == GEO::NO_VERTEX ? 0 : anchor);

            for (const auto vertex : settings.round_vertices) {
                if (vertex >= mesh.vertices.nb()) {
                    LOG::WARN("Ignoring invalid MIQ rounding vertex {}", vertex);
                    continue;
                }
                snap_vertex(vertex);
            }
            if (all_copies) {
                for (const auto face : mesh.facets) {
                    for (GEO::index_t local = 0; local < 3; ++local) {
                        const auto vertex = mesh.facets.vertex(face, local);
                        if (requested[vertex]) {
                            snap_copy(cut_faces(face, local));
                        }
                    }
                }
            }
        }

        void Problem::prepare_edges(bool grid_map, bool resolve_conflicts) {
            // The sign selects the transverse coordinate. Magnitude measures
            // how much alignment would be lost by switching that choice.
            const auto preference = [&](GEO::index_t face, GEO::index_t local) {
                const Eigen::Vector3d edge =
                    (triangle_field::corner(mesh, face, (local + 1) % 3) -
                     triangle_field::corner(mesh, face, local)).normalized();
                const Eigen::Map<const Eigen::Matrix<double, 3, 2>> axes(field.cross_field.data() + 6 * face);
                return std::abs(edge.dot(axes.col(0).normalized())) - std::abs(edge.dot(axes.col(1).normalized()));
            };
            const auto align_edge = [&](GEO::index_t face, GEO::index_t local, int offset, bool snap) {
                const auto next = (local + 1) % 3;
                const int start = 2 * cut_faces(face, local) + offset;
                const int end = 2 * cut_faces(face, next) + offset;
                equal_coordinates.push_back({start, end});
                if (snap) {
                    integer_variables.push_back(start);
                    integer_variables.push_back(end);
                }
            };
            const bool align = grid_map || settings.align_boundary;
            std::vector<bool> explicit_edges(align || resolve_conflicts ? mesh.facet_corners.nb() : 0, false);
            for (const auto& [face, local] : settings.hard_features) {
                align_edge(face, local, preference(face, local) > 0, true);
                if (!explicit_edges.empty()) {
                    explicit_edges[mesh.facets.corner(face, local)] = true;
                }
            }
            if (explicit_edges.empty()) {
                return;
            }
            std::vector<int> continuation(resolve_conflicts && align ? cut_count : 0, -1);
            struct BoundaryEdge {
                GEO::index_t face, local;
                int offset;
            };
            std::vector<BoundaryEdge> automatic;
            for (const auto face : mesh.facets) {
                std::array<GEO::index_t, 3> edges{};
                std::array<double, 3> scores{};
                std::array<bool, 3> hard{};
                GEO::index_t count = 0;
                for (GEO::index_t local = 0; local < 3; ++local) {
                    const bool feature = explicit_edges[mesh.facets.corner(face, local)];
                    if ((resolve_conflicts && feature) ||
                        (align && !feature && mesh.facets.adjacent(face, local) == GEO::NO_FACET)) {
                        edges[count] = local;
                        scores[count] = preference(face, local);
                        hard[count++] = feature;
                    }
                }
                // Two equal transverse coordinates force all three corners
                // onto one line. Preserve explicit feature directions.
                if (resolve_conflicts && count == 3) {
                    LOG::Fail(std::invalid_argument("Three axis-aligned edges force a flat MIQ triangle"));
                }
                GEO::index_t alternate = GEO::NO_INDEX;
                if (resolve_conflicts && count == 2 && (scores[0] > 0) == (scores[1] > 0)) {
                    if (hard[0] && hard[1]) {
                        LOG::Fail(std::invalid_argument("Conflicting MIQ feature directions force a flat triangle"));
                    }
                    // Weight alignment loss by edge length. Switching the long
                    // edge of a sliver can collapse it during integer fitting.
                    const auto loss = [&](GEO::index_t index) {
                        const auto local = edges[index];
                        return std::abs(scores[index]) * (triangle_field::corner(mesh, face, local) -
                            triangle_field::corner(mesh, face, (local + 1) % 3)).norm();
                    };
                    alternate = hard[0] || (!hard[1] && loss(0) >= loss(1)) ? 1 : 0;
                }
                for (GEO::index_t index = 0; index < count; ++index) {
                    if (!hard[index]) {
                        const int offset = (scores[index] > 0) != (index == alternate);
                        const auto local = edges[index];
                        if (resolve_conflicts && count == 1) {
                            automatic.push_back({face, local, offset});
                            continue;
                        }
                        align_edge(face, local, offset, grid_map);
                        // Two grid corners on a sub-grid edge force a zero
                        // or unit length. Continue its axis across the outer
                        // endpoint, only within the same cut chart.
                        if (index == alternate && grid_map && scale *
                            (triangle_field::corner(mesh, face, local) -
                             triangle_field::corner(mesh, face, (local + 1) % 3)).norm() < 1) {
                            const bool incoming = (local + 1) % 3 == edges[1 - index];
                            const auto outer = incoming ? local : (local + 1) % 3;
                            continuation[cut_faces(face, outer)] = offset;
                        }
                    }
                }
            }
            for (const auto& [face, local, offset] : automatic) {
                const int first = continuation[cut_faces(face, local)];
                const int second = continuation[cut_faces(face, (local + 1) % 3)];
                const int preferred = first >= 0 && second >= 0 && first != second ? offset : std::max(first, second);
                align_edge(face, local, preferred >= 0 ? preferred : offset, grid_map);
            }
        }

        void Problem::constrain(gmm::row_matrix<gmm::wsvector<double>>& constraints) const {
            // Use the inverse quarter turn to map the first cut side onto the second.
            constexpr std::array<std::complex<double>, 4> rotations = {{{1, 0}, {0, -1}, {-1, 0}, {0, 1}}};
            int row = 0;
            for (const auto& seam : seams) {
                const auto rotation = rotations[seam.turns];
                const int first = 2 * seam.first;
                const int second = 2 * seam.second;
                const int shift = 2 * (cut_count + seam.translation);
                constraints(row, first) += rotation.real();
                constraints(row, first + 1) -= rotation.imag();
                constraints(row + 1, first) += rotation.imag();
                constraints(row + 1, first + 1) += rotation.real();
                constraints(row, second) -= 1;
                constraints(row + 1, second + 1) -= 1;
                constraints(row, shift) = 1;
                constraints(row + 1, shift + 1) = 1;
                row += 2;
            }

            constraints(row++, fixed) = 1;
            constraints(row++, fixed + 1) = 1;
            for (const auto& [start, end] : equal_coordinates) {
                constraints(row, start) = 1;
                constraints(row, end) = -1;
                ++row;
            }
        }

        Eigen::VectorXd Problem::quadratic(
            bool round,
            const Eigen::VectorXd* force,
            const Eigen::VectorXd* target
            ) const {
            const int size = 2 * (cut_count + translations);
            const int rows = static_cast<int>(2 * seams.size() + 2 + equal_coordinates.size());
            assert(!force || (!target && force->size() == size));
            assert(!target || target->size() == size);
            // CoMISo eliminates constraints in place. Rebuild its working matrices each step.
            gmm::col_matrix<gmm::wsvector<double>> matrix(size, size);
            gmm::row_matrix<gmm::wsvector<double>> constraints(rows, size + 1);
            std::vector<double> rhs(size, 0.0), solution(size, 0.0);
            auto rounded = round ? integer_variables : std::vector<int>{};
            assemble(matrix, Eigen::Map<Eigen::VectorXd>(rhs.data(), 2 * cut_count), !force && !target);
            for (int index = 2 * cut_count; index < size; ++index) {
                matrix(index, index) = 1e-6;
            }
            if (force) {
                std::copy_n(force->data(), size, rhs.data());
            } else if (target) {
                // Match the repaired gradients during integer fitting.
                const std::vector<double> values(target->data(), target->data() + size);
                gmm::mult(matrix, values, rhs);
            }
            if (!Eigen::Map<const Eigen::VectorXd>(rhs.data(), size).allFinite()) {
                LOG::Fail(std::runtime_error("Non-finite MIQ right-hand side"));
            }
            constrain(constraints);
            COMISO::ConstrainedSolver solver;
            solver.misolver().set_local_iters(settings.local_iterations);
            solver.misolver().set_direct_rounding(settings.direct_rounding);
            solver.solve(constraints, matrix, solution, rhs, rounded, 0.0, false, false);
            if (solution.size() != static_cast<std::size_t>(size) ||
                !std::all_of(solution.begin(), solution.end(), [](double value) {
                    return std::isfinite(value);
                })) {
                LOG::Fail(std::runtime_error("Invalid CoMISo parameterization result"));
            }
            return Eigen::Map<const Eigen::VectorXd>(solution.data(), size);
        }

        Eigen::MatrixXd Problem::coordinates(const Eigen::VectorXd& solution) const {
            return Eigen::Map<const Eigen::Matrix2Xd>(solution.data(), 2, cut_count).transpose();
        }

        double Problem::distortion(int f, const Eigen::MatrixXd& cut_uv) const {
            const Eigen::Vector2d uv0 = cut_uv.row(cut_faces(f, 0));
            const Eigen::Vector2d uv1 = cut_uv.row(cut_faces(f, 1));
            const Eigen::Vector2d uv2 = cut_uv.row(cut_faces(f, 2));

            const Eigen::Vector3d p0 = triangle_field::corner(mesh, f, 0);
            const Eigen::Vector3d p1 = triangle_field::corner(mesh, f, 1);
            const Eigen::Vector3d p2 = triangle_field::corner(mesh, f, 2);

            Eigen::Vector3d norm = (p1 - p0).cross(p2 - p0);
            double area2 = norm.norm();
            double area2_inv = 1.0 / area2;
            norm *= area2_inv;

            // Singular values of the Jacobian
            const Eigen::Vector3d neg_t0 = norm.cross(p2 - p1);
            const Eigen::Vector3d neg_t1 = norm.cross(p0 - p2);
            const Eigen::Vector3d neg_t2 = norm.cross(p1 - p0);

            const Eigen::Vector3d diffu = (neg_t0 * uv0(0) + neg_t1 * uv1(0) + neg_t2 * uv2(0)) * area2_inv;
            const Eigen::Vector3d diffv = (neg_t0 * uv0(1) + neg_t1 * uv1(1) + neg_t2 * uv2(1)) * area2_inv;

            // first fundamental form
            double I00 = diffu.dot(diffu); // guaranteed non-neg
            double I01 = diffu.dot(diffv); // I01 = I10
            double I11 = diffv.dot(diffv); // guaranteed non-neg

            // eigenvalues of a 2x2 matrix
            // [a00 a01]
            // [a10 a11]
            // 1/2 * [ (a00 + a11) +/- std::sqrt((a00 - a11)^2 + 4 a01 a10) ]
            double trI = I00 + I11; // guaranteed non-neg
            double diffDiag = I00 - I11;
            double sqrtDet = std::sqrt(std::max(0.0, diffDiag * diffDiag + 4 * I01 * I01)); // guaranteed non-neg
            double sig1 = 0.5 * (trI + sqrtDet); // higher singular value
            double sig2 = 0.5 * (trI - sqrtDet); // lower singular value

            // Avoid sig2 < 0 due to numerical error
            if (std::fabs(sig2) < 1.0e-8) {
                sig2 = 0;
            }

            if (!(sig2 >= 0) || !std::isfinite(sig1)) {
                LOG::Fail(std::runtime_error("Invalid MIQ distortion eigenvalues"));
            }

            // Singular values are square roots of the metric eigenvalues.
            sig1 = std::sqrt(sig1);
            sig2 = std::sqrt(sig2);

            // Inversions use negative singular values.
            double tao = flipped(f, cut_uv) ? -1 : 1;
            double factor = tao / scale;
            double lam = std::fabs(factor * sig1 - 1) + std::fabs(factor * sig2 - 1);
            if (!std::isfinite(lam)) {
                LOG::Fail(std::runtime_error("Non-finite MIQ distortion"));
            }
            return lam;
        }

        bool Problem::stiffen(const Eigen::MatrixXd& cut_uv) {
            constexpr double max_increment = 5.0;
            bool inverted = false;
            for (GEO::index_t face = 0; face < mesh.facets.nb() && !inverted; ++face) {
                inverted = flipped(face, cut_uv);
            }
            if (!inverted) {
                return false;
            }
            Eigen::VectorXd errors(mesh.facets.nb());
            for (const auto face : mesh.facets) {
                errors(face) = this->distortion(face, cut_uv);
            }
            for (const auto face : mesh.facets) {
                double laplacian = 0;
                for (GEO::index_t local = 0; local < 3; ++local) {
                    const auto neighbor = mesh.facets.adjacent(face, local);
                    if (neighbor != GEO::NO_FACET) {
                        laplacian += errors(face) - errors(neighbor);
                    }
                }
                weights(face) += std::min(std::abs(laplacian), max_increment);
            }
            return true;
        }

        GEO::index_t Problem::defects(const Eigen::MatrixXd& uv) const {
            GEO::index_t count = 0;
            for (const auto face : mesh.facets) {
                count += flipped(face, uv);
            }
            return count;
        }

        bool Problem::flipped(int i, const Eigen::MatrixXd& cut_uv) const {
            const Eigen::Vector2d uv0 = cut_uv.row(cut_faces(i, 0));
            const Eigen::Vector2d uv1 = cut_uv.row(cut_faces(i, 1));
            const Eigen::Vector2d uv2 = cut_uv.row(cut_faces(i, 2));

            Eigen::Vector2d e0 = (uv1 - uv0);
            Eigen::Vector2d e1 = (uv2 - uv0);

            const double area = e0(0) * e1(1) - e0(1) * e1(0);
            if (!std::isfinite(area)) {
                LOG::Fail(std::runtime_error("Nonfinite MIQ triangle area"));
            }
            return area <= 0;
        }

    }
}

namespace geolio
{
    MixedIntegerQuadrangulation::MixedIntegerQuadrangulation(
        const GEO::Mesh& mesh,
        GEO::Attribute<double>& mesh_fc_uv
        ) : mesh_(mesh), mesh_fc_uv_(mesh_fc_uv), diagonal_(0) {
        triangle_field::validate(mesh);
        Eigen::RowVector3d minimum = Eigen::RowVector3d::Constant(std::numeric_limits<double>::max());
        Eigen::RowVector3d maximum = -minimum;
        for (const auto vertex : mesh.vertices) {
            const auto position = triangle_field::point(mesh, vertex);
            minimum = minimum.cwiseMin(position);
            maximum = maximum.cwiseMax(position);
        }
        diagonal_ = (maximum - minimum).norm();
        if (!mesh_fc_uv_.is_bound() || mesh_fc_uv_.dimension() != 2 ||
            mesh_fc_uv_.size() != mesh_.facet_corners.nb()) {
            LOG::Fail(std::invalid_argument("MIQ requires one UV pair per facet corner"));
        }
    }

    void MixedIntegerQuadrangulation::initialize_cross_field(
        const GEO::index_t vectors_nb_per_facet,
        const double* crosses
        ) {
        const bool supplied = vectors_nb_per_facet > 0 && crosses != nullptr;
        if (supplied && vectors_nb_per_facet > std::numeric_limits<std::size_t>::max() / 3 / mesh_.facets.nb()) {
            LOG::Fail(std::overflow_error("MIQ field stride exceeds addressable size"));
        }

        // Commit the new field only after every frame passes validation.
        std::vector<double> frames(std::size_t{6} * mesh_.facets.nb());
        if (supplied) {
            const std::size_t stride = std::size_t{3} * vectors_nb_per_facet;
            for (const auto face : mesh_.facets) {
                std::copy_n(crosses + stride * face, vectors_nb_per_facet == 1 ? 3 : 6, frames.data() + 6 * face);
            }
        } else {
            validate_features();
            // Fix the global rotation on the first edge when no features constrain the field.
            NRosyField solver(mesh_);
            const auto constrain = [&](GEO::index_t face, GEO::index_t local) {
                const Eigen::RowVector3d edge =
                    triangle_field::corner(mesh_, face, (local + 1) % 3) - triangle_field::corner(mesh_, face, local);
                solver.set_hard_constraint(static_cast<int>(face), edge);
            };
            if (hard_features.empty()) {
                constrain(0, 0);
            }
            for (const auto& [face, local] : hard_features) {
                constrain(face, local);
            }
            // N-RoSy writes one XYZ per face. Expand backwards in the same
            // buffer so no unread direction is overwritten.
            solver.compute(frames.data());
            for (GEO::index_t face = mesh_.facets.nb() - 1; face > 0; --face) {
                std::copy_n(frames.data() + 3 * face, 3, frames.data() + 6 * face);
            }
        }

        for (const auto face : mesh_.facets) {
            Eigen::Map<Eigen::Matrix<double, 3, 2>> axes(frames.data() + 6 * face);
            if (!supplied || vectors_nb_per_facet == 1) {
                const auto position = [&](int local) {
                    const auto point = triangle_field::corner(mesh_, face, local);
                    return GEO::vec3(point.x(), point.y(), point.z());
                };
                const GEO::vec3 normal = GEO::Geom::triangle_normal(position(0), position(1), position(2));
                const GEO::vec3 axis(axes(0, 0), axes(1, 0), axes(2, 0));
                const GEO::vec3 tangent = GEO::cross(normal, axis);
                if (!(GEO::dot(tangent, tangent) > 0)) {
                    LOG::Fail(std::invalid_argument("MIQ requires a nonzero tangent direction"));
                }
                const GEO::vec3 partner = GEO::normalize(tangent);
                axes.col(1) << partner.x, partner.y, partner.z;
            }
            if (!axes.allFinite() || !(axes.col(0).squaredNorm() > 0) || !(axes.col(1).squaredNorm() > 0)) {
                LOG::Fail(std::invalid_argument("MIQ requires finite nonzero cross directions"));
            }
        }
        cross_field_.swap(frames);
    }

    void MixedIntegerQuadrangulation::validate_features() const {
        for (const auto& [face, local] : hard_features) {
            if (face >= mesh_.facets.nb() || local >= 3) {
                LOG::Fail(std::invalid_argument("MIQ hard feature must identify a triangle and local edge"));
            }
        }
    }

    Eigen::MatrixXd MixedIntegerQuadrangulation::fit(miq::detail::Problem& problem) const {
        problem.prepare_constraints(false);
        Eigen::MatrixXd uv;
        for (int step = 0; step < std::max(1, stiffening_iterations); ++step) {
            uv = problem.coordinates(problem.quadratic(true));
            if (step + 1 >= stiffening_iterations || !problem.stiffen(uv)) {
                break;
            }
        }
        return uv;
    }

    MixedIntegerQuadrangulation::Quality MixedIntegerQuadrangulation::quality() const {
        const double density = scale / diagonal_;
        if (!mesh_fc_uv_.is_bound() || mesh_fc_uv_.dimension() != 2 ||
            mesh_fc_uv_.size() != mesh_.facet_corners.nb() || !(density > 0) || !std::isfinite(density)) {
            LOG::Fail(std::invalid_argument("Invalid MIQ UV binding or scale"));
        }
        Quality result;
        result.min_determinant = std::numeric_limits<double>::infinity();
        double area = 0;
        for (const auto face : mesh_.facets) {
            const auto element = miq::gradient(mesh_, face);
            const Eigen::Map<const Eigen::Matrix<double, 2, 3>> uv(
                mesh_fc_uv_.data() + 2 * mesh_.facets.corner(face, 0));
            const Eigen::Matrix2d edges = uv.rightCols<2>().colwise() - uv.col(0);
            const double determinant = edges.determinant() / element.double_area;
            const Eigen::Matrix<double, 2, 3> normalized = uv * element.basis / density;
            if (!std::isfinite(determinant) || !normalized.allFinite()) {
                LOG::Fail(std::runtime_error("Nonfinite MIQ Jacobian"));
            }
            result.min_determinant = std::min(result.min_determinant, determinant);
            result.flipped += determinant < 0;
            result.flat += determinant == 0;
            const Eigen::Vector2d errors = normalized.jacobiSvd().singularValues().array() - 1.0;
            result.max_distortion = std::max(result.max_distortion, errors.cwiseAbs().maxCoeff());
            result.rms_distortion += element.double_area * errors.squaredNorm();
            area += element.double_area;
        }
        result.rms_distortion = std::sqrt(result.rms_distortion / (2 * area));
        if (!std::isfinite(result.rms_distortion)) {
            LOG::Fail(std::runtime_error("Nonfinite MIQ stretch error"));
        }
        return result;
    }

    void MixedIntegerQuadrangulation::compute() {
        if (mode != Mode::Seamless && mode != Mode::GridAutomorphism && mode != Mode::IntegerGridMap) {
            LOG::Fail(std::invalid_argument("Invalid MIQ mode"));
        }
        if (!mesh_fc_uv_.is_bound() || mesh_fc_uv_.dimension() != 2 ||
            mesh_fc_uv_.size() != mesh_.facet_corners.nb() || !(scale > 0) ||
            !std::isfinite(scale / diagonal_) || !(scale / diagonal_ > 0) ||
            stiffening_iterations < 0 || local_iterations < 0) {
            LOG::Fail(std::invalid_argument("Invalid MIQ output binding, scale or iteration count"));
        }
        if (cross_field_.empty()) {
            initialize_cross_field();
        } else {
            validate_features();
        }

        const auto field = CrossFieldMatching::compute(mesh_, cross_field_);
        Eigen::MatrixXi cut_faces;
        miq::detail::Problem solver(mesh_, diagonal_, field, *this, cut_faces);
        const Eigen::MatrixXd uv = fit(solver);
        const auto remaining = solver.defects(uv);
        if (remaining) {
            LOG::WARN("MIQ retained {} flipped or flat triangles", remaining);
        }

        for (const auto face : mesh_.facets) {
            for (GEO::index_t local = 0; local < 3; ++local) {
                const auto corner = mesh_.facets.corner(face, local);
                mesh_fc_uv_[2 * corner] = uv(cut_faces(face, local), 0);
                mesh_fc_uv_[2 * corner + 1] = uv(cut_faces(face, local), 1);
            }
        }
    }

    void MixedIntegerQuadrangulation::get_cross_field(std::vector<double>& crosses) const {
        if (cross_field_.empty()) {
            LOG::Fail(std::logic_error("Initialize the MIQ cross field before reading it"));
        }
        crosses = cross_field_;
    }
}
