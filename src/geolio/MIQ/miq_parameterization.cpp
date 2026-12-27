// This file is part of libigl, a simple c++ geometry processing library.
//
// Copyright (C) 2014 Daniele Panozzo <daniele.panozzo@gmail.com>, Olga Diamanti <olga.diam@gmail.com>, Kevin
// Walliman <wkevin@student.ethz.ch>
//
// This Source Code Form is subject to the terms of the Mozilla Public License
// v. 2.0. If a copy of the MPL was not distributed with this file, You can
// obtain one at http://mozilla.org/MPL/2.0/.

#include "miq_parameterization.h"
#include "miq_surface.h"
#include <Eigen/Geometry>
#include "mixed_integer_quadrangulation.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <cassert>
#include <geolio/common/log.h>
#include <stdexcept>
#include <gmm/gmm.h>
#include <CoMISo/Solver/ConstrainedSolver.hh>
#include <CoMISo/Solver/MISolver.hh>
#include <CoMISo/Solver/GMM_Tools.hh>

#include "cross_field_matching.h"
#include <array>
#include <list>
#include <limits>

namespace geolio::miq
{
    namespace
    {
        /// One pair of cut vertices tied by a quarter turn and a shared translation.
        struct SeamInfo {
            int first, second, turns, translation;
        };

        /// Index seam chains in the original face order, then solve on the cut topology.
        class Parameterization {
        public:
            Parameterization(
                const Surface& surface,
                const CrossFieldMatching& field,
                const MixedIntegerQuadrangulation& settings,
                Eigen::MatrixXi& cut_faces);

            /// Return a UV pair per cut vertex after optional distortion stiffening.
            Eigen::MatrixXd solve();

        private:
            struct VertexInfo {
                int v;
                int f0, k0, f1, k1;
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
            /// Add seam, gauge and feature equations to the augmented CoMISo matrix.
            void constrain(gmm::row_matrix<gmm::wsvector<double>>& constraints, std::vector<int>& rounded) const;
            /// Return the first incident cut copy in original corner order.
            int first_copy(int vertex) const;
            /// Measure the signed singular value distortion of one triangle.
            double distortion(int face, const Eigen::MatrixXd& uv) const;
            /// Increase weights using the dual Laplacian if inversions remain.
            bool stiffen(const Eigen::MatrixXd& uv);
            /// Check the signed UV area.
            bool flipped(int face, const Eigen::MatrixXd& uv) const;

            const Surface& surface;
            const CrossFieldMatching& field;
            const MixedIntegerQuadrangulation& settings;
            const Eigen::MatrixXi& cut_faces;
            const int cut_count;
            const double scale;
            int translations = 0;
            std::vector<SeamInfo> seams;
            std::vector<TriangleGradient> gradients;
            Eigen::VectorXi first_cut_vertex;
            Eigen::VectorXd weights;
        };

        Parameterization::Parameterization(
            const Surface& input,
            const CrossFieldMatching& matching,
            const MixedIntegerQuadrangulation& options,
            Eigen::MatrixXi& indices
            ) : surface(input), field(matching), settings(options), cut_faces(indices),
              cut_count(cut_surface(surface, field.seams, indices)), scale(settings.scale / surface.diagonal),
              weights(Eigen::VectorXd::Ones(surface.face_count)) {
            index_seams();
            constexpr int limit = std::numeric_limits<int>::max();
            if (cut_count > (limit - 1) / 2 - translations || settings.hard_features.size() > limit / 2 ||
                8ULL * seams.size() + 2ULL * settings.hard_features.size() + 2 > limit) {
                LOG::Fail(std::overflow_error("MIQ system exceeds signed solver index limits"));
            }
            gradients.reserve(surface.face_count);
            first_cut_vertex.setConstant(surface.vertex_count, -1);
            for (int face = 0; face < surface.face_count; ++face) {
                gradients.push_back(gradient(surface, face));
                for (int local = 0; local < 3; ++local) {
                    int& index = first_cut_vertex(surface.vertex(face, local));
                    if (index < 0) {
                        index = cut_faces(face, local);
                    }
                }
            }
        }

        std::vector<std::vector<Parameterization::VertexInfo>> Parameterization::seam_chains() const {
            std::vector<std::vector<VertexInfo>> chains;

            // Visit each undirected seam once, in original face order.
            std::vector<std::list<VertexInfo>> neighbors(surface.vertex_count);
            for (int face = 0; face < surface.face_count; ++face) {
                for (int local = 0; local < 3; ++local) {
                    const int other = surface.adjacent(face, local);
                    if (other <= face || !field.seams(face, local)) {
                        continue;
                    }
                    const int first = surface.vertex(face, local);
                    const int second = surface.vertex(face, (local + 1) % 3);
                    const int opposite = surface.opposite(face, local);
                    neighbors[first].push_back({second, face, local, other, opposite});
                    neighbors[second].push_back({first, face, local, other, opposite});
                }
            }
            std::vector<bool> terminal(surface.vertex_count);
            for (int vertex = 0; vertex < surface.vertex_count; ++vertex) {
                terminal[vertex] = neighbors[vertex].size() != 2 || field.singular(vertex);
            }
            for (int start = 0; start < surface.vertex_count; ++start) {
                if (!terminal[start]) {
                    continue;
                }
                while (!neighbors[start].empty()) {
                    auto& chain = chains.emplace_back();
                    chain.push_back({start, -1, -1, -1, -1});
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

        void Parameterization::index_seams() {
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

                    assert(surface.adjacent(f, k) == ff);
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

        int Parameterization::first_copy(int v) const {
            if (v < 0 || v >= first_cut_vertex.size() || first_cut_vertex(v) < 0) {
                LOG::Fail(std::invalid_argument("MIQ constraint requires a vertex incident to a triangle"));
            }
            return first_cut_vertex(v);
        }

        void Parameterization::assemble(
            gmm::col_matrix<gmm::wsvector<double>>& matrix,
            Eigen::Ref<Eigen::VectorXd> rhs
            ) const {
            // Scatter K_ij = area * stiffness * grad(phi_i).grad(phi_j) to both UV
            // blocks. Accumulate XYZ components in the former sparse product order
            // to preserve the rounding decisions at half-integer thresholds.
            for (int axis = 0; axis < 3; ++axis) {
                for (int face = 0; face < surface.face_count; ++face) {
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

        void Parameterization::constrain(
            gmm::row_matrix<gmm::wsvector<double>>& constraints,
            std::vector<int>& rounded
            ) const {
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

            // Pin the first singularity, or vertex zero on a regular field.
            int anchor = -1;
            for (int vertex = 0; vertex < surface.vertex_count; ++vertex) {
                if (field.singular(vertex)) {
                    if (anchor < 0) {
                        anchor = vertex;
                    }
                    if (settings.SingularityRound) {
                        const int index = 2 * first_copy(vertex);
                        rounded.push_back(index);
                        rounded.push_back(index + 1);
                    }
                }
            }
            const int fixed = 2 * first_copy(std::max(0, anchor));
            constraints(row++, fixed) = 1;
            constraints(row++, fixed + 1) = 1;

            // Only the coordinate transverse to the closest axis is constant on a feature.
            for (const auto& feature : settings.hard_features) {
                const int face = feature[0];
                const int local = feature[1];
                const int next = (local + 1) % 3;
                const Eigen::Vector3d edge =
                    (surface.point(surface.vertex(face, next)) - surface.point(surface.vertex(face, local)))
                        .normalized();
                const double u = std::abs(edge.dot(field.first.row(face).normalized()));
                const double v = std::abs(edge.dot(field.second.row(face).normalized()));
                const int offset = u > v ? 1 : 0;
                const int start = 2 * cut_faces(face, local) + offset;
                const int end = 2 * cut_faces(face, next) + offset;
                constraints(row, start) = 1;
                constraints(row, end) = -1;
                ++row;
                rounded.push_back(start);
                rounded.push_back(end);
            }
            if (settings.DoRound) {
                for (int index = 2 * cut_count; index < 2 * (cut_count + translations); ++index) {
                    rounded.push_back(index);
                }
                for (const int vertex : settings.round_vertices) {
                    if (vertex < 0 || vertex >= surface.vertex_count) {
                        LOG::WARN("Ignoring invalid MIQ rounding vertex {}", vertex);
                        continue;
                    }
                    const int index = 2 * first_copy(vertex);
                    rounded.push_back(index);
                    rounded.push_back(index + 1);
                }
            }
            std::sort(rounded.begin(), rounded.end());
            rounded.erase(std::unique(rounded.begin(), rounded.end()), rounded.end());
        }

        Eigen::MatrixXd Parameterization::solve() {
            const int size = 2 * (cut_count + translations);
            const int rows = static_cast<int>(2 * seams.size() + 2 + settings.hard_features.size());
            Eigen::MatrixXd uv(cut_count, 2);
            for (int step = 0; step < std::max(1, settings.iter); ++step) {
                // CoMISo eliminates constraints in place. Rebuild its working matrices each step.
                gmm::col_matrix<gmm::wsvector<double>> matrix(size, size);
                gmm::row_matrix<gmm::wsvector<double>> constraints(rows, size + 1);
                std::vector<double> rhs(size, 0.0), solution(size, 0.0);
                std::vector<int> rounded;
                assemble(matrix, Eigen::Map<Eigen::VectorXd>(rhs.data(), 2 * cut_count));
                for (int index = 2 * cut_count; index < size; ++index) {
                    matrix(index, index) = 1e-6;
                }
                constrain(constraints, rounded);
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

        double Parameterization::distortion(int f, const Eigen::MatrixXd& cut_uv) const {
            const Eigen::Vector2d uv0 = cut_uv.row(cut_faces(f, 0));
            const Eigen::Vector2d uv1 = cut_uv.row(cut_faces(f, 1));
            const Eigen::Vector2d uv2 = cut_uv.row(cut_faces(f, 2));

            const Eigen::Vector3d p0 = surface.point(surface.vertex(f, 0));
            const Eigen::Vector3d p1 = surface.point(surface.vertex(f, 1));
            const Eigen::Vector3d p2 = surface.point(surface.vertex(f, 2));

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

        bool Parameterization::stiffen(const Eigen::MatrixXd& cut_uv) {
            bool inverted = false;
            for (int face = 0; face < surface.face_count && !inverted; ++face) {
                inverted = flipped(face, cut_uv);
            }
            if (!inverted) {
                return false;
            }
            Eigen::VectorXd errors(surface.face_count);
            for (int face = 0; face < surface.face_count; ++face) {
                errors(face) = this->distortion(face, cut_uv);
            }
            for (int face = 0; face < surface.face_count; ++face) {
                double laplacian = 0;
                for (int local = 0; local < 3; ++local) {
                    const int neighbor = surface.adjacent(face, local);
                    if (neighbor >= 0) {
                        laplacian += errors(face) - errors(neighbor);
                    }
                }
                weights(face) += std::min(std::abs(laplacian), 5.0);
            }
            return true;
        }

        bool Parameterization::flipped(int i, const Eigen::MatrixXd& cut_uv) const {
            const Eigen::Vector2d uv0 = cut_uv.row(cut_faces(i, 0));
            const Eigen::Vector2d uv1 = cut_uv.row(cut_faces(i, 1));
            const Eigen::Vector2d uv2 = cut_uv.row(cut_faces(i, 2));

            Eigen::Vector2d e0 = (uv1 - uv0);
            Eigen::Vector2d e1 = (uv2 - uv0);

            const double area = e0(0) * e1(1) - e0(1) * e1(0);
            return area <= 0;
        }

    }

    void miq(
        const Surface& surface,
        const MixedIntegerQuadrangulation& settings,
        const Eigen::MatrixXd& first,
        const Eigen::MatrixXd& second,
        Eigen::MatrixXd& uv,
        Eigen::MatrixXi& indices
        ) {
        const auto field = CrossFieldMatching::compute(surface, first, second);
        Parameterization solver(surface, field, settings, indices);
        uv = solver.solve();
    }
}
