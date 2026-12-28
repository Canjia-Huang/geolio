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
#include "miq.h"
#include <geolio/directional/triangle_field_geometry.h>
#include "cross_field_matching.h"
#include <geolio/directional/nrosy_field.h>
#include <geolio/common/log.h>
#include <geogram/basic/geometry.h>
#include <Eigen/Geometry>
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

    namespace
    {
        /// One pair of cut vertices tied by a quarter turn and a shared translation.
        struct SeamInfo {
            int first, second, turns, translation;
        };

        /// Index seam chains in the original face order, then solve on the cut topology.
        class Problem {
        public:
            Problem(
                const GEO::Mesh& mesh,
                double diagonal,
                const CrossFieldMatching& field,
                const MixedIntegerQuadrangulation& settings,
                Eigen::MatrixXi& cut_faces);

            /// Return a UV pair per cut vertex after optional distortion stiffening.
            Eigen::MatrixXd solve();

        private:
            struct VertexInfo {
                GEO::index_t v;
                GEO::index_t f0, k0, f1, k1;
                bool operator==(const VertexInfo& other) const {
                    return other.v == v;
                }
            };

            /// Traverse unvisited seams between singularities or branch vertices.
            std::vector<std::vector<VertexInfo>> seam_chains() const;
            /// Associate one integer translation with every connected seam chain.
            void index_seams();
            /// Assemble linear triangle contributions in interleaved UV order.
            void assemble(gmm::col_matrix<gmm::wsvector<double>>& matrix, Eigen::Ref<Eigen::VectorXd> rhs) const;
            /// Resolve mode and feature constraints once, before distortion iterations.
            void prepare_constraints();
            /// Pin the origin and select integer coordinates on the cut mesh.
            void prepare_vertices(bool snap_singular);
            /// Select the transverse UV coordinate of each constrained edge.
            void prepare_edges(bool grid_map);
            /// Add seam, gauge and feature equations to the augmented CoMISo matrix.
            void constrain(gmm::row_matrix<gmm::wsvector<double>>& constraints) const;
            /// Return the first incident cut copy in original corner order.
            int first_copy(int vertex) const;
            /// Measure the signed singular value distortion of one triangle.
            double distortion(int face, const Eigen::MatrixXd& uv) const;
            /// Increase weights using the dual Laplacian if inversions remain.
            bool stiffen(const Eigen::MatrixXd& uv);
            /// Check the signed UV area.
            bool flipped(int face, const Eigen::MatrixXd& uv) const;

            const GEO::Mesh& mesh;
            const CrossFieldMatching& field;
            const MixedIntegerQuadrangulation& settings;
            const Eigen::MatrixXi& cut_faces;
            const int cut_count;
            const double scale;
            int translations = 0;
            int fixed = 0;
            std::vector<std::array<int, 2>> equal_coordinates;
            std::vector<int> integer_variables;
            std::vector<SeamInfo> seams;
            std::vector<TriangleGradient> gradients;
            Eigen::VectorXi first_cut_vertex;
            Eigen::VectorXd weights;
        };

        Problem::Problem(
            const GEO::Mesh& input,
            double diagonal,
            const CrossFieldMatching& matching,
            const MixedIntegerQuadrangulation& options,
            Eigen::MatrixXi& indices
            ) : mesh(input), field(matching), settings(options), cut_faces(indices),
              cut_count(field.cut_surface(mesh, indices)), scale(settings.scale / diagonal),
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
            prepare_constraints();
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
                    auto v1 = seam[1];
                    previous_copy = cut_faces(v1.f0, v1.k0);
                }

                // The first entry records only the starting vertex.
                for (auto it = seam.begin() + 1; it != seam.end(); ++it) {
                    auto vertex = *it;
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

        int Problem::first_copy(int v) const {
            if (v < 0 || v >= first_cut_vertex.size() || first_cut_vertex(v) < 0) {
                LOG::Fail(std::invalid_argument("MIQ constraint requires a vertex incident to a triangle"));
            }
            return first_cut_vertex(v);
        }

        void Problem::assemble(
            gmm::col_matrix<gmm::wsvector<double>>& matrix,
            Eigen::Ref<Eigen::VectorXd> rhs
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
                        rhs(row) += weighted * field.first(face, axis);
                        rhs(row + 1) -= weighted * field.second(face, axis);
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
            rhs *= 0.5 * scale;

            if (!rhs.allFinite()) {
                LOG::Fail(std::runtime_error("Non-finite MIQ right-hand side"));
            }
        }

        void Problem::prepare_constraints() {
            const bool grid_map = settings.mode == MixedIntegerQuadrangulation::Mode::IntegerGridMap;
            const bool snap_singular = grid_map ||
                (settings.mode ? settings.align_singular_vertices : settings.SingularityRound);
            const bool integer_shifts = settings.mode
                ? settings.mode != MixedIntegerQuadrangulation::Mode::Seamless
                : settings.DoRound;
            prepare_vertices(snap_singular);
            prepare_edges(grid_map);
            if (8ULL * seams.size() + 2ULL * equal_coordinates.size() + 2 > std::numeric_limits<int>::max()) {
                LOG::Fail(std::overflow_error("MIQ constraints exceed signed solver index limits"));
            }
            if (integer_shifts) {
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

            if (settings.mode || settings.DoRound) {
                for (const int vertex : settings.round_vertices) {
                    if (vertex < 0 || vertex >= mesh.vertices.nb()) {
                        LOG::WARN("Ignoring invalid MIQ rounding vertex {}", vertex);
                        continue;
                    }
                    snap_vertex(vertex);
                }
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

        void Problem::prepare_edges(bool grid_map) {
            // Only the coordinate transverse to the closest axis is constant.
            const auto align_edge = [&](GEO::index_t face, GEO::index_t local, bool snap) {
                const auto next = (local + 1) % 3;
                const Eigen::Vector3d edge =
                    (triangle_field::corner(mesh, face, next) - triangle_field::corner(mesh, face, local))
                        .normalized();
                const double u = std::abs(edge.dot(field.first.row(face).normalized()));
                const double v = std::abs(edge.dot(field.second.row(face).normalized()));
                const int offset = u > v ? 1 : 0;
                const int start = 2 * cut_faces(face, local) + offset;
                const int end = 2 * cut_faces(face, next) + offset;
                equal_coordinates.push_back({start, end});
                if (snap) {
                    integer_variables.push_back(start);
                    integer_variables.push_back(end);
                }
            };
            const bool align = grid_map || settings.align_boundary;
            std::vector<bool> explicit_edges(align ? mesh.facet_corners.nb() : 0, false);
            for (const auto& feature : settings.hard_features) {
                align_edge(feature[0], feature[1], true);
                if (align) {
                    explicit_edges[mesh.facets.corner(feature[0], feature[1])] = true;
                }
            }
            if (align) {
                for (const auto face : mesh.facets) {
                    for (GEO::index_t local = 0; local < 3; ++local) {
                        if (mesh.facets.adjacent(face, local) == GEO::NO_FACET &&
                            !explicit_edges[mesh.facets.corner(face, local)]) {
                            align_edge(face, local, grid_map);
                        }
                    }
                }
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

        Eigen::MatrixXd Problem::solve() {
            const int size = 2 * (cut_count + translations);
            const int rows = static_cast<int>(2 * seams.size() + 2 + equal_coordinates.size());
            Eigen::MatrixXd uv(cut_count, 2);
            for (int step = 0; step < std::max(1, settings.iter); ++step) {
                // CoMISo eliminates constraints in place. Rebuild its working matrices each step.
                gmm::col_matrix<gmm::wsvector<double>> matrix(size, size);
                gmm::row_matrix<gmm::wsvector<double>> constraints(rows, size + 1);
                std::vector<double> rhs(size, 0.0), solution(size, 0.0);
                auto rounded = integer_variables;
                assemble(matrix, Eigen::Map<Eigen::VectorXd>(rhs.data(), 2 * cut_count));
                for (int index = 2 * cut_count; index < size; ++index) {
                    matrix(index, index) = 1e-6;
                }
                constrain(constraints);
                COMISO::ConstrainedSolver solver;
                solver.misolver().set_local_iters(settings.local_iter);
                solver.misolver().set_direct_rounding(settings.direct_round);
                solver.solve(constraints, matrix, solution, rhs, rounded, 0.0, false, false);
                if (solution.size() != static_cast<std::size_t>(size) ||
                    !std::all_of(solution.begin(), solution.end(), [](double value) {
                        return std::isfinite(value);
                    })) {
                    LOG::Fail(std::runtime_error("Invalid CoMISo parameterization result"));
                }
                uv = Eigen::Map<const Eigen::Matrix<double, 2, Eigen::Dynamic>>(solution.data(), 2, cut_count)
                         .transpose();
                if (step + 1 >= settings.iter || !stiffen(uv)) {
                    break;
                }
            }
            return uv;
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
                weights(face) += std::min(std::abs(laplacian), 5.0);
            }
            return true;
        }

        bool Problem::flipped(int i, const Eigen::MatrixXd& cut_uv) const {
            const Eigen::Vector2d uv0 = cut_uv.row(cut_faces(i, 0));
            const Eigen::Vector2d uv1 = cut_uv.row(cut_faces(i, 1));
            const Eigen::Vector2d uv2 = cut_uv.row(cut_faces(i, 2));

            Eigen::Vector2d e0 = (uv1 - uv0);
            Eigen::Vector2d e1 = (uv2 - uv0);

            const double area = e0(0) * e1(1) - e0(1) * e1(0);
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

    void MixedIntegerQuadrangulation::set_snap_boundary() {
        for (const auto& f : mesh_.facets) {
            for (GEO::index_t lv = 0; lv < 3; ++lv) {
                if (mesh_.facets.adjacent(f, lv) == GEO::NO_FACET) {
                    hard_features.push_back({static_cast<int>(f), static_cast<int>(lv)});
                }
            }
        }
    }

    void MixedIntegerQuadrangulation::initialize_cross_field(
        const GEO::index_t vectors_nb_per_facet,
        const double* crosses
        ) {
        Eigen::MatrixXd first, second;
        const bool supplied = vectors_nb_per_facet > 0 && crosses != nullptr;
        if (supplied) {
            if (vectors_nb_per_facet > std::numeric_limits<std::size_t>::max() / 3 / mesh_.facets.nb()) {
                LOG::Fail(std::overflow_error("MIQ field stride exceeds addressable size"));
            }
            const std::size_t stride = 3 * static_cast<std::size_t>(vectors_nb_per_facet);
            first.resize(mesh_.facets.nb(), 3);
            second.resize(mesh_.facets.nb(), 3);
            for (const auto face : mesh_.facets) {
                const double* axes = crosses + stride * face;
                first.row(face) = Eigen::Map<const Eigen::RowVector3d>(axes);
                if (vectors_nb_per_facet > 1) {
                    second.row(face) = Eigen::Map<const Eigen::RowVector3d>(axes + 3);
                }
            }
        } else {
            validate_features();
            // Fix the global rotation on the first edge when no features constrain the field.
            const std::size_t count = hard_features.empty() ? 1 : hard_features.size();
            NRosyField solver(mesh_);
            for (std::size_t index = 0; index < count; ++index) {
                const int face = hard_features.empty() ? 0 : hard_features[index][0];
                const int local = hard_features.empty() ? 0 : hard_features[index][1];
                solver.set_hard_constraint(
                    face, triangle_field::corner(mesh_, face, (local + 1) % 3) -
                              triangle_field::corner(mesh_, face, local)
                );
            }
            first = solver.compute();
            second.resize(mesh_.facets.nb(), 3);
        }

        if (!supplied || vectors_nb_per_facet == 1) {
            // Extend planar input with z = 0, including for feature directions.
            for (const auto face : mesh_.facets) {
                const auto position = [&](int local) {
                    const auto point = triangle_field::corner(mesh_, face, local);
                    return GEO::vec3(point.x(), point.y(), point.z());
                };
                const GEO::vec3 normal = GEO::Geom::triangle_normal(position(0), position(1), position(2));
                const GEO::vec3 axis(first(face, 0), first(face, 1), first(face, 2));
                const GEO::vec3 tangent = GEO::cross(normal, axis);
                if (!(GEO::dot(tangent, tangent) > 0)) {
                    LOG::Fail(std::invalid_argument("MIQ requires a nonzero tangent direction"));
                }
                const GEO::vec3 partner = GEO::normalize(tangent);
                second.row(face) << partner.x, partner.y, partner.z;
            }
        }
        if (!first.allFinite() || !second.allFinite() || (first.rowwise().squaredNorm().array() <= 0).any() ||
            (second.rowwise().squaredNorm().array() <= 0).any()) {
            LOG::Fail(std::invalid_argument("MIQ requires finite nonzero cross directions"));
        }
        PD1_.swap(first);
        PD2_.swap(second);
    }

    void MixedIntegerQuadrangulation::validate_features() const {
        for (const auto& feature : hard_features) {
            if (feature.size() != 2 || feature[0] < 0 || feature[0] >= mesh_.facets.nb() || feature[1] < 0 ||
                feature[1] >= 3) {
                LOG::Fail(std::invalid_argument("MIQ hard feature must identify a triangle and local edge"));
            }
        }
    }

    void MixedIntegerQuadrangulation::compute() {
        if (mode && mode != Mode::Seamless && mode != Mode::GridAutomorphism && mode != Mode::IntegerGridMap) {
            LOG::Fail(std::invalid_argument("Invalid MIQ mode"));
        }
        if (!mesh_fc_uv_.is_bound() || mesh_fc_uv_.dimension() != 2 ||
            mesh_fc_uv_.size() != mesh_.facet_corners.nb() || !(scale > 0) ||
            !std::isfinite(scale / diagonal_) || !(scale / diagonal_ > 0) ||
            !std::isfinite(stiffness) || stiffness < 0 || iter < 0 || local_iter < 0) {
            LOG::Fail(std::invalid_argument("Invalid MIQ output binding, scale, stiffness or iteration count"));
        }
        if (PD1_.rows() != mesh_.facets.nb()) {
            initialize_cross_field();
        } else {
            validate_features();
        }

        const auto field = CrossFieldMatching::compute(mesh_, PD1_, PD2_);
        Eigen::MatrixXi cut_faces;
        miq::Problem solver(mesh_, diagonal_, field, *this, cut_faces);
        const Eigen::MatrixXd uv = solver.solve();

        for (const auto face : mesh_.facets) {
            for (GEO::index_t local = 0; local < 3; ++local) {
                const auto corner = mesh_.facets.corner(face, local);
                mesh_fc_uv_[2 * corner] = uv(cut_faces(face, local), 0);
                mesh_fc_uv_[2 * corner + 1] = uv(cut_faces(face, local), 1);
            }
        }
    }

    void MixedIntegerQuadrangulation::get_cross_field(std::vector<double>& crosses) {
        if (PD1_.rows() != mesh_.facets.nb() || PD2_.rows() != mesh_.facets.nb()) {
            LOG::Fail(std::logic_error("Initialize the MIQ cross field before reading it"));
        }
        crosses.resize(6 * mesh_.facets.nb());
        for (const auto face : mesh_.facets) {
            for (GEO::index_t axis = 0; axis < 3; ++axis) {
                crosses[6 * face + axis] = PD1_(face, axis);
                crosses[6 * face + 3 + axis] = PD2_(face, axis);
            }
        }
    }

}
