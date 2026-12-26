//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/12/24.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#include "cubecover_problem.h"
#include <geolio/common/log.h>
#include <geolio/common/octahedral_rotations.h>
#include <Eigen/Dense>
#include <Eigen/Sparse>
#if defined(GEOLIO_ENABLE_COMISO) && GEOLIO_ENABLE_COMISO
#include <CoMISo/Solver/MISolver.hh>
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <limits>
#include <map>
#include <queue>
#include <stdexcept>
#include <vector>

namespace geolio {

    namespace {
        // Relative determinant threshold for both tetrahedra and trilinear hex charts.
        constexpr double min_relative_determinant = 1e-14;
        constexpr double coefficient_tolerance = 1e-12;
        constexpr double constraint_tolerance = 1e-7;

        // Eigen uses signed storage indices. Each tet contributes 12 corner
        // coordinates and at most 6 gap variables on average (3 per shared face).
        constexpr GEO::index_t max_tets =
            std::numeric_limits<Eigen::SparseMatrix<double>::StorageIndex>::max()/18;

        /**
         * @brief Validates caller-provided data in both debug and release builds.
         * @param[in] ok Condition that must hold.
         * @param[in] message Diagnostic for the caller.
         * @param[in] location Call site of the failed check.
         * @throws std::invalid_argument If @p ok is false.
         */
        void require(
            const bool ok, const char* const message, const LOG::detail::SourceLocation& location = {}
        ) {
            if (!ok) LOG::Fail(std::invalid_argument(message),location);
        }

        /**
         * @brief Converts a cube symmetry to an Eigen matrix.
         * @param[in] id Index in the 24-element rotation table.
         * @return The corresponding orientation-preserving signed permutation.
         * @pre @p id is a valid index into the cube rotation table.
         */
        [[nodiscard]] Eigen::Matrix3d rotation(const GEO::index_t id) {
            assert(id < OCTAHEDRAL_ROTATIONS_3D.size());
            Eigen::Matrix3d r;
            for (GEO::index_t i=0; i<3; ++i)
                for (GEO::index_t j=0; j<3; ++j)
                    r(i,j) = OCTAHEDRAL_ROTATIONS_3D[id](i,j);
            return r;
        }

        /**
         * @brief Finds the best discrete rotation between two frames.
         * @param[in] a Source gradient rows.
         * @param[in] b Target gradient rows.
         * @return The cube rotation R minimizing the Frobenius norm of R*a - b.
         */
        [[nodiscard]] Eigen::Matrix3d closest(const Eigen::Matrix3d& a, const Eigen::Matrix3d& b) {
            Eigen::Matrix3d best = Eigen::Matrix3d::Identity();
            double score = std::numeric_limits<double>::infinity();
            for (GEO::index_t i=0; i<OCTAHEDRAL_ROTATIONS_3D.size(); ++i) {
                const Eigen::Matrix3d r = rotation(i);
                const double d = (r*a-b).squaredNorm();
                if (d < score) {
                    best = r;
                    score = d;
                }
            }
            return best;
        }

        /// Incidences and chart transition of a triangular face.
        struct Face {
            GEO::index_t a = GEO::NO_FACET, b = GEO::NO_FACET; // directed facet ids
            Eigen::Matrix3d r = Eigen::Matrix3d::Identity();
            bool tree = false;

            /**
             * @brief Orients the face rotation for traversal from an incident cell.
             * @param[in] cell Source tetrahedron of an interior face.
             * @return Rotation from @p cell to its neighbor.
             */
            [[nodiscard]] Eigen::Matrix3d from(const GEO::index_t cell) const {
                if (a/4 == cell) return r;
                return r.transpose();
            }
            /**
             * @brief Crosses an interior face.
             * @param[in] cell Either incident tetrahedron.
             * @return The opposite tetrahedron index.
             */
            [[nodiscard]] constexpr GEO::index_t other(const GEO::index_t cell) const noexcept {
                return a/4 == cell ? b/4 : a/4;
            }
        };

        /**
         * @brief Accumulates a sparse coefficient and prunes near-zero entries.
         * @param[in,out] row Constraint row to update.
         * @param[in] i Column index.
         * @param[in] value Increment to the coefficient.
         */
        void add(std::map<GEO::index_t, double>& row, const GEO::index_t i, const double value) {
            if (std::abs(row[i] += value) < coefficient_tolerance) row.erase(i);
        }

        /**
         * @brief Eliminates homogeneous constraints by sparse substitution (Equation 10).
         * @param[in] equations Constraint rows in the full variable space.
         * @param[in] priority Pivot ranks. Lower ranks are eliminated first to retain snapped coordinates.
         * @param[out] free Initially empty list receiving the original indices of independent variables.
         * @return Matrix P mapping reduced coordinates y to feasible full coordinates x = P*y.
         */
        [[nodiscard]] Eigen::SparseMatrix<double> reduction(
            const std::vector<std::map<GEO::index_t, double>>& equations,
            const std::vector<GEO::index_t>& priority,
            std::vector<GEO::index_t>& free
        ) {
            const GEO::index_t n = static_cast<GEO::index_t>(priority.size());
            std::vector<std::map<GEO::index_t, double>> basis(n);
            std::vector<bool> used(n);
            std::vector<GEO::index_t> order;

            for (std::map<GEO::index_t, double> row : equations) {
                while (!row.empty()) {
                    const auto it = std::find_if(row.cbegin(), row.cend(),
                        [&used](const auto& v) { return used[v.first]; });
                    if (it == row.end()) break;
                    const auto [i,v] = *it;
                    row.erase(it);
                    for (const auto& [j,w] : basis[i]) add(row,j,v*w);
                }
                if (row.empty()) continue;

                // Keep snapped coordinates free in preference to gaps and ordinary UVW.
                const auto pivot = std::min_element(row.cbegin(), row.cend(), [&priority](const auto& a, const auto& b) {
                    if (priority[a.first] != priority[b.first])
                        return priority[a.first] < priority[b.first];
                    return std::abs(a.second) < std::abs(b.second);
                });
                const auto [i,v] = *pivot;
                row.erase(i);
                for (auto& entry : row) entry.second /= -v;
                used[i] = true;
                basis[i] = std::move(row);
                order.push_back(i);
            }

            for (GEO::index_t i=0; i<n; ++i) if (!used[i]) {
                basis[i][static_cast<GEO::index_t>(free.size())] = 1;
                free.push_back(i);
            }

            for (auto it=order.crbegin(); it!=order.crend(); ++it) {
                std::map<GEO::index_t, double> out;
                for (const auto& [i,v] : basis[*it])
                    for (const auto& [j,w] : basis[i]) add(out,j,v*w);
                basis[*it] = std::move(out);
            }

            std::vector<Eigen::Triplet<double>> entries;
            for (GEO::index_t i=0; i<n; ++i)
                for (const auto& [j,v] : basis[i]) entries.emplace_back(i,j,v);
            Eigen::SparseMatrix<double> p(n,free.size());
            p.setFromTriplets(entries.begin(),entries.end());
            return p;
        }

        /**
         * @brief Solves the continuous normal equations by sparse LDLT.
         * @param[in] normal Symmetric positive definite matrix.
         * @param[in] rhs Right-hand side of the normal equations.
         * @return Continuous minimizer.
         * @throws std::runtime_error If factorization fails or the solution is nonfinite.
         */
        [[nodiscard]] Eigen::VectorXd solve_normal_equations(
            const Eigen::SparseMatrix<double>& normal, const Eigen::VectorXd& rhs
        ) {
            if (!normal.cols()) return Eigen::VectorXd(0);

            Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> solver(normal);
            if (solver.info()!=Eigen::Success || solver.vectorD().minCoeff()<=0)
                LOG::Fail(std::runtime_error("Singular CubeCover system"));

            const Eigen::VectorXd x = solver.solve(rhs);
            if (solver.info()!=Eigen::Success || !x.allFinite())
                LOG::Fail(std::runtime_error("CubeCover solve failed"));
            return x;
        }

#if defined(GEOLIO_ENABLE_COMISO) && GEOLIO_ENABLE_COMISO
        /**
         * @brief Applies CoMISo multiple rounding to the reduced normal equations.
         * @param[in] normal Compressed column-major matrix of the reduced system.
         * @param[in] rhs Right-hand side of the reduced system.
         * @param[in] integers Independent columns requiring integer values.
         * @param[in,out] solution Continuous minimizer on entry, mixed-integer fit on exit.
         * @throws std::runtime_error If an initial value exceeds CoMISo's integer range.
         */
        void round_with_comiso(
            const Eigen::SparseMatrix<double>& normal, const Eigen::VectorXd& rhs,
            const std::vector<GEO::index_t>& integers, Eigen::VectorXd& solution
        ) {
            // MISolver rounds through signed int and modifies the CSC matrix and RHS.
            std::vector<int> columns;
            columns.reserve(integers.size());
            for (const GEO::index_t i : integers) {
                if (std::abs(solution[i]) > std::numeric_limits<int>::max())
                    LOG::Fail(std::runtime_error("CubeCover value exceeds CoMISo rounding range"));
                columns.push_back(static_cast<int>(i));
            }

            COMISO::MISolver::CSCMatrix matrix(normal.rows(),normal.cols());
            matrix.jc.assign(normal.outerIndexPtr(),normal.outerIndexPtr()+normal.cols()+1);
            matrix.ir.assign(normal.innerIndexPtr(),normal.innerIndexPtr()+normal.nonZeros());
            matrix.pr.assign(normal.valuePtr(),normal.valuePtr()+normal.nonZeros());
            std::vector<double> values(solution.data(),solution.data()+solution.size());
            std::vector<double> right_hand_side(rhs.data(),rhs.data()+rhs.size());

            COMISO::MISolver solver;
            solver.set_noise(0);
            solver.set_stats(false);
            solver.set_inital_full(false); // Reuse the checked Eigen minimizer.
            solver.set_multiple_rounding(true);
            solver.solve(matrix,values,right_hand_side,columns);
            solution = Eigen::Map<const Eigen::VectorXd>(values.data(),solution.size());
        }
#endif

        // Section 3.2. Invert a trilinear hex at the tet barycenter. The rows of
        // J^{-1} are the gradients of the three unit-cube coordinates.

        /**
         * @brief Decodes the local Geogram corner index of a hexahedron.
         * @param[in] i Corner index in [0, 7].
         * @return Unit-cube coordinates with X in the least significant bit.
         */
        [[nodiscard]] Eigen::Vector3d unit_corner(const GEO::index_t i) {
            return Eigen::Vector3d(i&1,(i>>1)&1,(i>>2)&1);
        }

        /**
         * @brief Inverts the trilinear hex map by Newton iteration.
         * @param[in] hex Physical corner positions in Geogram order.
         * @param[in] p Query point in physical space.
         * @param[out] frame Inverse Jacobian at the query point, valid only on success.
         * @return True if the iteration converges inside the unit cube with a valid Jacobian.
         */
        [[nodiscard]] bool sample(
            const std::array<Eigen::Vector3d, 8>& hex,
            const Eigen::Vector3d& p,
            Eigen::Matrix3d& frame
        ) {
            constexpr GEO::index_t max_iterations = 30;
            constexpr double relative_tolerance = 1e-11;
            constexpr double chart_tolerance = 1e-9;

            Eigen::Vector3d lo = hex[0], hi = hex[0];
            for (const Eigen::Vector3d& v : hex) {
                lo = lo.cwiseMin(v);
                hi = hi.cwiseMax(v);
            }
            const double tol = relative_tolerance*(hi-lo).norm();
            if ((p.array()<lo.array()-tol).any() || (p.array()>hi.array()+tol).any()) return false;

            Eigen::Vector3d u = Eigen::Vector3d::Constant(0.5);
            for (GEO::index_t iter=0; iter<max_iterations; ++iter) {
                Eigen::Vector3d residual = Eigen::Vector3d::Zero();
                Eigen::Matrix3d jac = Eigen::Matrix3d::Zero();
                for (GEO::index_t i=0; i<8; ++i) {
                    const Eigen::Vector3d signs = 2*unit_corner(i)-Eigen::Vector3d::Ones();
                    const Eigen::Vector3d w = Eigen::Vector3d::Constant(0.5)+signs.cwiseProduct(u-Eigen::Vector3d::Constant(0.5));
                    residual += w.prod()*(hex[i]-p);
                    for (GEO::index_t j=0; j<3; ++j)
                        jac.col(j) += signs[j]*w[(j+1)%3]*w[(j+2)%3]*(hex[i]-p);
                }

                if (!(jac.determinant()>min_relative_determinant*std::pow(jac.norm(),3))) return false;
                frame = jac.inverse();
                if (residual.norm()<=tol)
                    return u.minCoeff()>=-chart_tolerance && u.maxCoeff()<=1+chart_tolerance;
                u -= frame*residual;
            }
            return false;
        }

        /**
         * @brief Infers the rotation between hex charts from shared corner differences.
         * @param[in] meta Hexahedral guide mesh.
         * @param[in] a Source hex index.
         * @param[in] b Target hex index.
         * @param[in] source Sampled source frame.
         * @param[in] target Sampled target frame.
         * @return Index of the compatible rotation with the smallest frame discrepancy.
         * @throws std::invalid_argument If no rotation preserves the shared corner differences.
         */
        [[nodiscard]] GEO::index_t meta_rotation(
            const GEO::Mesh& meta, const GEO::index_t a, const GEO::index_t b,
            const Eigen::Matrix3d& source, const Eigen::Matrix3d& target
        ) {
            std::vector<std::pair<Eigen::Vector3d,Eigen::Vector3d>> common;
            for (GEO::index_t i=0; i<8; ++i)
                for (GEO::index_t j=0; j<8; ++j)
                    if (meta.cells.vertex(a,i)==meta.cells.vertex(b,j))
                        common.emplace_back(unit_corner(i),unit_corner(j));

            GEO::index_t id = GEO::NO_INDEX;
            double best = std::numeric_limits<double>::infinity();
            for (GEO::index_t i=0; i<OCTAHEDRAL_ROTATIONS_3D.size(); ++i) {
                const Eigen::Matrix3d r = rotation(i);
                bool compatible = true;
                for (const auto& [x,y] : common)
                    if (r*(x-common.front().first)!=y-common.front().second) compatible = false;
                const double score = (r*source-target).squaredNorm();
                if (compatible && score<best) {
                    id = i;
                    best = score;
                }
            }
            require(id!=GEO::NO_INDEX,"Incompatible meta-mesh charts");
            return id;
        }

        /// Validates the domain and attribute layout once per query.
        void validate_domain(const GEO::Mesh& mesh, const GEO::Attribute<double>& uvw) {
            if (mesh.vertices.dimension()!=3 || !mesh.cells.are_simplices() || mesh.cells.nb()==0)
                LOG::Fail(std::invalid_argument("Expected a nonempty tetrahedral domain in 3D"));
            if (!uvw.is_bound() || uvw.manager()!=&mesh.cell_corners.attributes() ||
                uvw.dimension()!=3 || uvw.size()!=mesh.cell_corners.nb())
                LOG::Fail(std::invalid_argument("Expected three UVW components on each cell corner of the input mesh"));
        }

        /// Corresponding physical and parameter-space edges, based at corner zero.
        struct CellMap {
            Eigen::Matrix3d physical;
            Eigen::Matrix3d parametric;
            double signed_volume6;

            CellMap(const GEO::Mesh& mesh, const GEO::Attribute<double>& uvw, const GEO::index_t t) {
                const auto position = [&](const GEO::index_t j) {
                    const auto& p = mesh.vertices.point(mesh.cells.vertex(t,j));
                    return Eigen::Vector3d(p[0],p[1],p[2]);
                };
                const auto parameter = [&](const GEO::index_t j) {
                    return Eigen::Map<const Eigen::Vector3d>(uvw.data()+3*mesh.cells.corner(t,j));
                };

                const Eigen::Vector3d origin = position(0);
                const Eigen::Vector3d base = parameter(0);
                for (GEO::index_t i=0; i<3; ++i) {
                    physical.col(i) = position(i+1)-origin;
                    parametric.col(i) = parameter(i+1)-base;
                }

                signed_volume6 = physical.determinant();
                if (!std::isfinite(signed_volume6) || signed_volume6==0 || !parametric.allFinite())
                    LOG::Fail(std::invalid_argument("Degenerate physical cell or nonfinite coordinates"));
            }

            /// Signed volume ratio avoids inverting the physical edge matrix.
            [[nodiscard]] double determinant() const {
                const double det = parametric.determinant()/signed_volume6;
                if (!std::isfinite(det)) LOG::Fail(std::overflow_error("Nonfinite UVW Jacobian determinant"));
                return det;
            }
        };

        /// Accumulates the integral and its normalization in one pass.
        struct GradientFit {
            double energy = 0;
            double volume = 0;
        };

        /// Integrates the current chart gradients without assembling a global system.
        [[nodiscard]] GradientFit gradient_fit(
            const GEO::Mesh& mesh, const GEO::Attribute<double>& uvw,
            const std::span<const double> frames, const double scale
        ) {
            validate_domain(mesh,uvw);
            if (frames.size()!=std::size_t(9)*mesh.cells.nb() || !std::isfinite(scale) || scale<=0)
                LOG::Fail(std::invalid_argument("Invalid frame count or scale"));

            GradientFit fit;
            for (const GEO::index_t t : mesh.cells) {
                const CellMap cell(mesh,uvw,t);
                const double volume = std::abs(cell.signed_volume6)/6;
                const Eigen::Matrix3d jacobian = cell.parametric*cell.physical.inverse();
                const Eigen::Matrix3d target = Eigen::Map<const Eigen::Matrix3d>(frames.data()+std::size_t(9)*t).transpose();
                if (!target.allFinite()) LOG::Fail(std::invalid_argument("Nonfinite target gradient"));
                fit.energy += volume*(jacobian-scale*target).squaredNorm();
                fit.volume += volume;
            }

            if (!std::isfinite(fit.energy) || !std::isfinite(fit.volume) || fit.volume==0)
                LOG::Fail(std::overflow_error("Nonfinite energy or invalid total volume"));
            return fit;
        }
    } // namespace

    CubeCover::CubeCover(const GEO::Mesh& mesh, GEO::Attribute<double>& mesh_cc_uvw)
        : mesh_(mesh), mesh_cc_uvw_(mesh_cc_uvw) {
        validate_domain(mesh_,mesh_cc_uvw_);
    }

    std::span<const double> CubeCover::frame_data(const GEO::Attribute<double>& frames) const {
        require(frames.is_bound() && frames.manager()==&mesh_.cells.attributes() &&
                frames.dimension()==9 && frames.size()==mesh_.cells.nb(),
                "Expected nine frame components on each cell of the input mesh");
        return {frames.data(),static_cast<std::size_t>(9)*frames.size()};
    }

    void CubeCover::solve(const GEO::Attribute<double>& frames) const {
        solve(frame_data(frames));
    }

    void CubeCover::solve(const std::span<const double> frames) const {
        require(mesh_.cells.nb() <= max_tets, "CubeCover system exceeds the sparse index range");
        require(frames.size()==9*mesh_.cells.nb(), "Invalid frame count or scale");
        solve_impl(frames, nullptr, {});
    }

    void CubeCover::solve_impl(
        const std::span<const double> frames,
        const GEO::Mesh* const meta,
        const std::span<const GEO::index_t> owner
        ) const {
        const auto& cells = mesh_.cells;
        const GEO::index_t n = cells.nb();

        require(mode == Mode::Seamless || mode == Mode::GridAutomorphism ||
                mode == Mode::IntegerGridMap, "Invalid CubeCover mode");
        const bool snap_grid = mode == Mode::IntegerGridMap;
        if (snap_grid && (align_boundary || align_singular_edges)) {
            LOG::WARN("IntegerGridMap always snaps boundaries and singular edges to the integer grid. "
                      "Redundant options: {}{}{}.", align_boundary ? "align_boundary" : "",
                      align_boundary && align_singular_edges ? ", " : "",
                      align_singular_edges ? "align_singular_edges" : "");
        }

        // Rank 1 marks face translations, rank 2 marks snapped coordinates.
        // Keep the same pivot order even when Seamless leaves translations free.
        const GEO::index_t integer_rank = mode == Mode::Seamless ? 2 : 1;

        assert(n <= max_tets);
        assert(frames.size()==9*n);
        assert(meta ? owner.size()==n : owner.empty());
        validate_domain(mesh_,mesh_cc_uvw_);
        require(std::isfinite(scale) && scale>0, "Invalid frame count or scale");

        const auto [matchings, boundary_axes] = facet_constraints();
        const auto valid = [this](const auto* const attr) {
            return !attr || (attr->is_bound() && attr->manager()==&mesh_.cell_facets.attributes() &&
                             attr->dimension()==1 && attr->size()==mesh_.cell_facets.nb());
        };
        require(valid(matchings) && valid(boundary_axes), "Expected scalar cell-facet constraints");

        const auto point = [this](const GEO::index_t v) {
            const auto p = mesh_.vertices.point(v);
            return Eigen::Vector3d(p[0],p[1],p[2]);
        };

        const auto dof = [&cells](const GEO::index_t t, const GEO::index_t v, const GEO::index_t k) {
            assert(t < cells.nb() && k < 3);
            // The vertex comes from a face or edge of this tetrahedron.
            GEO::index_t i = 0;
            while (i<3 && cells.vertex(t,i)!=v) ++i;
            assert(cells.vertex(t,i)==v);
            return 12*t+3*i+k;
        };

        std::vector<Problem::Tet> tets(n);
        std::map<std::array<GEO::index_t, 3>,Face> faces;
        std::map<std::array<GEO::index_t, 2>,std::vector<GEO::index_t>> stars;
        double volume = 0;
        for (GEO::index_t t=0; t<n; ++t) {
            auto& tet = tets[t];
            tet.frame = Eigen::Map<const Eigen::Matrix3d>(frames.data()+9*t).transpose();
            require(tet.frame.allFinite() && tet.frame.determinant()>0,"Invalid frame");

            Eigen::Matrix3d e;
            for (GEO::index_t i=0; i<3; ++i)
                e.col(i) = point(cells.vertex(t,i+1))-point(cells.vertex(t,0));
            const double det = std::abs(e.determinant());
            require(e.allFinite() && std::isfinite(det) && det>min_relative_determinant*std::pow(e.norm(),3),
                    "Degenerate tetrahedron");
            tet.volume = det/6;
            volume += tet.volume;
            tet.grad.rightCols<3>() = e.inverse().transpose();
            tet.grad.col(0) = -tet.grad.rightCols<3>().rowwise().sum();

            for (GEO::index_t i=0; i<4; ++i) {
                std::array<GEO::index_t, 3> tri;
                for (GEO::index_t j=0; j<3; ++j) tri[j] = cells.facet_vertex(t,i,j);
                std::sort(tri.begin(),tri.end());
                auto& f = faces[tri];
                require(f.b==GEO::NO_FACET,"Non-manifold face");
                (f.a==GEO::NO_FACET ? f.a : f.b) = cells.facet(t,i);

                for (GEO::index_t j=0; j<i; ++j) {
                    std::array<GEO::index_t, 2> edge{cells.vertex(t,i),cells.vertex(t,j)};
                    std::sort(edge.begin(),edge.end());
                    stars[edge].push_back(t);
                }
            }
        }

        std::vector<std::vector<Face*>> adj(n);
        std::vector<std::map<GEO::index_t, double>> constraints;
        // 0: continuous, 1: transition translation, 2: grid-aligned coordinate.
        // Retain gap variables during elimination even in the continuous solve.
        std::vector<GEO::index_t> priority(12*n,0);

        for (auto& [tri,f] : faces) {
            const GEO::index_t a = f.a/4;
            if (f.b!=GEO::NO_FACET) {
                const GEO::index_t b = f.b/4;
                if (matchings) {
                    const GEO::index_t forward = (*matchings)[f.a];
                    const GEO::index_t backward = (*matchings)[f.b];
                    require(forward < OCTAHEDRAL_ROTATIONS_3D.size() && backward < OCTAHEDRAL_ROTATIONS_3D.size(),
                            "Invalid CubeCover matching");
                    f.r = rotation(forward);
                    require(f.r.transpose()==rotation(backward),"Inconsistent inverse matching");
                } else if (meta) {
                    // Tets in one hex already use the same coordinate system.
                    if (owner[a]!=owner[b])
                        f.r = rotation(meta_rotation(*meta,owner[a],owner[b],tets[a].frame,tets[b].frame));
                } else {
                    f.r = closest(tets[a].frame,tets[b].frame);
                }
                adj[a].push_back(&f);
                adj[b].push_back(&f);
            } else if (snap_grid || align_boundary) {
                GEO::index_t k;
                if (!boundary_axes) {
                    const Eigen::Vector3d normal = (point(tri[1])-point(tri[0])).cross(point(tri[2])-point(tri[0]));
                    const Eigen::Vector3d scores = (tets[a].frame.rowwise().normalized()*normal).cwiseAbs();
                    scores.maxCoeff(&k);
                } else {
                    const GEO::signed_index_t axis = (*boundary_axes)[f.a];
                    if (axis == -1 && !snap_grid) continue;
                    require(axis >= 0 && axis < 3,"Invalid boundary axis");
                    k = static_cast<GEO::index_t>(axis);
                }

                const GEO::index_t base = dof(a,tri[0],k);
                if (snap_grid) priority[base] = 2;
                for (GEO::index_t j=1; j<3; ++j) {
                    const GEO::index_t id = dof(a,tri[j],k);
                    if (snap_grid) priority[id] = 2;
                    constraints.push_back({{base,1},{id,-1}});
                }
            }
        }

        std::vector<std::array<GEO::index_t,2>> regular_edges;
        GEO::index_t singular_edges = 0;
        const bool collect_edges = needs_edge_valences();
        // Walk each edge link once. A path is a boundary link, a cycle carries
        // the holonomy of Eq. (5). Transport its fixed axis to each local chart.
        for (const auto& [edge,star] : stars) {
            const auto contains = [&cells, &edge](const GEO::index_t t) {
                for (const GEO::index_t v : edge) {
                    GEO::index_t j=0;
                    while (j<4 && cells.vertex(t,j)!=v) ++j;
                    if (j==4) return false;
                }
                return true;
            };

            std::map<GEO::index_t,Eigen::Matrix3d> transport;
            std::queue<GEO::index_t> queue;
            queue.push(star.front());
            transport[star.front()] = Eigen::Matrix3d::Identity();
            Eigen::Matrix3d loop = Eigen::Matrix3d::Identity();
            while (!queue.empty()) {
                const GEO::index_t t = queue.front();
                queue.pop();
                for (const auto* const f : adj[t]) {
                    const GEO::index_t u = f->other(t);
                    if (!contains(u)) continue;
                    const Eigen::Matrix3d next = f->from(t)*transport[t];
                    if (transport.emplace(u,next).second) queue.push(u);
                    else if (next!=transport[u]) loop = transport[u].transpose()*next;
                }
            }

            require(transport.size()==star.size(),"Disconnected edge link");
            if (loop==Eigen::Matrix3d::Identity()) {
                if (collect_edges && star.size()>=3) {
                    // A closed link has exactly two neighbors per incident tet.
                    GEO::index_t degree_sum = 0;
                    for (const auto t : star)
                        for (const auto* f : adj[t])
                            if (contains(f->other(t))) ++degree_sum;
                    if (degree_sum==2*star.size()) regular_edges.push_back(edge);
                }
                continue;
            }
            ++singular_edges;
            GEO::index_t axis = 0;
            while (axis<3 && loop(axis,axis)!=1) ++axis;
            require(axis<3,"Singular edge has no fixed coordinate axis");

            // Holonomy fixes the edge direction in every mode. Integer gaps
            // alone may leave its two transverse coordinates half-integral.
            if (!snap_grid && !align_singular_edges) continue;
            for (const auto& [t,r] : transport)
                for (GEO::index_t k=0; k<3; ++k) if (r(k,axis)==0)
                    for (const GEO::index_t v : edge) priority[dof(t,v,k)] = 2;
        }

        // Set tree gaps to zero. Each component has three translation modes.
        // Choose a snapped origin per transported axis whenever possible.
        std::vector<bool> seen(n);
        std::vector<Eigen::Matrix3d> chart(n);
        for (GEO::index_t root=0; root<n; ++root) if (!seen[root]) {
            std::queue<GEO::index_t> queue;
            queue.push(root);
            seen[root] = true;
            chart[root] = Eigen::Matrix3d::Identity();
            GEO::index_t anchor[3] = {12*root,12*root+1,12*root+2};

            while (!queue.empty()) {
                const GEO::index_t t = queue.front();
                queue.pop();
                for (GEO::index_t i=0; i<12; ++i) {
                    GEO::index_t axis;
                    chart[t].row(i%3).cwiseAbs().maxCoeff(&axis);
                    if (priority[12*t+i]>priority[anchor[axis]]) anchor[axis] = 12*t+i;
                }

                for (auto* const f : adj[t]) {
                    const GEO::index_t u = f->other(t);
                    if (seen[u]) continue;
                    f->tree = seen[u] = true;
                    chart[u] = f->from(t)*chart[t];
                    queue.push(u);
                }
            }
            for (const GEO::index_t id : anchor) constraints.push_back({{id,1}});
        }

        // Eq. (2) uses one translation shared by all three face corners.
        // Subtracting two rows cancels that translation and gives Eq. (9).
        // Keep non-tree periods explicit, including cycles around handles.
        for (const auto& [tri,f] : faces) if (f.b!=GEO::NO_FACET) {
            for (GEO::index_t k=0; k<3; ++k) {
                GEO::index_t j;
                f.r.row(k).cwiseAbs().maxCoeff(&j);
                const GEO::index_t gap = static_cast<GEO::index_t>(priority.size());
                if (!f.tree) priority.push_back(1);
                for (const GEO::index_t v : tri) {
                    std::map<GEO::index_t, double> row{{dof(f.b/4,v,k),1},{dof(f.a/4,v,j),-f.r(k,j)}};
                    if (!f.tree) row[gap] = -1;
                    constraints.push_back(std::move(row));
                }
            }
        }

        std::vector<GEO::index_t> free;
        const Eigen::SparseMatrix<double> p = reduction(constraints,priority,free);

        std::vector<GEO::index_t> integers;
        for (GEO::index_t i = 0; i < free.size(); ++i)
            if (priority[free[i]] >= integer_rank) integers.push_back(i);

        Eigen::VectorXd x(p.rows());
        fit({tets,volume,p,integers,stars,regular_edges,singular_edges},{x.data(),static_cast<std::size_t>(x.size())});
        if (!x.allFinite()) LOG::Fail(std::runtime_error("Nonfinite CubeCover solution"));

        const auto check = [](const double v) {
            if (!std::isfinite(v) || std::abs(v)>constraint_tolerance)
                LOG::Fail(std::runtime_error("CubeCover constraints violated after elimination or rounding"));
        };
        for (const auto& row : constraints) {
            double residual = 0;
            for (const auto& [i,v] : row) residual += v*x[i];
            check(residual);
        }
        for (GEO::index_t i = 0; i < priority.size(); ++i)
            if (priority[i] >= integer_rank) check(x[i] - std::round(x[i]));

        for (GEO::index_t i=0; i<12*n; ++i) mesh_cc_uvw_[i] = x[i];
    }

    Eigen::VectorXd CubeCover::Problem::minimize(
        const Eigen::SparseMatrix<double>& matrix, const Eigen::VectorXd& target
    ) {
        return solve_normal_equations(matrix.transpose()*matrix,matrix.transpose()*target);
    }

    void CubeCover::Problem::solve_quadratic(
        const Eigen::SparseMatrix<double>& reduced, const Eigen::VectorXd& g,
        const IntegerSolver integer_solver, Eigen::VectorXd& y
    ) const {
        Eigen::SparseMatrix<double> normal;
        Eigen::VectorXd rhs;
        if (!y.size() || (!integers.empty() && integer_solver!=IntegerSolver::EigenDirectRounding)) {
            normal = reduced.transpose()*reduced;
            rhs = reduced.transpose()*g;
            if (!y.size()) y = solve_normal_equations(normal,rhs);
        }
        if (integers.empty()) return;
        switch (integer_solver) {
#if defined(GEOLIO_ENABLE_COMISO) && GEOLIO_ENABLE_COMISO
        case IntegerSolver::CoMISo:
            round_with_comiso(normal,rhs,integers,y);
            break;
#endif
        case IntegerSolver::EigenDirectRounding: {
            for (const GEO::index_t i : integers) y[i] = std::round(y[i]);
            if (integers.size()==static_cast<GEO::index_t>(reduced.cols())) break;

            std::vector<GEO::index_t> continuous;
            for (GEO::index_t i=0; i<static_cast<GEO::index_t>(reduced.cols()); ++i)
                if (!std::binary_search(integers.begin(),integers.end(),i)) continuous.push_back(i);
            Eigen::SparseMatrix<double> sub(g.size(),continuous.size());
            for (GEO::index_t j=0; j<continuous.size(); ++j) {
                sub.col(j) = reduced.col(continuous[j]);
                y[continuous[j]] = 0;
            }

            const Eigen::VectorXd z = solve_normal_equations(sub.transpose()*sub,sub.transpose()*(g-reduced*y));
            for (GEO::index_t j=0; j<continuous.size(); ++j) y[continuous[j]] = z[j];
            break;
        }
        default:
            LOG::Fail(std::invalid_argument("Invalid CubeCover integer solver"));
        }
    }

    void CubeCover::fit(const Problem& problem, const std::span<double> result) const {
        const auto& tets = problem.tets;
        const auto& p = problem.projection;
        const double volume = problem.volume;
        const GEO::index_t n = mesh_.cells.nb();
        std::vector<Eigen::Triplet<double>> entries;
        Eigen::VectorXd g(9*n);
        for (GEO::index_t t=0; t<n; ++t) {
            // Eq. (8) integrates a constant squared residual on each tet.
            // Normalizing by total volume leaves the minimizer unchanged.
            const double weight = std::sqrt(tets[t].volume/volume);
            for (GEO::index_t k=0; k<3; ++k) for (GEO::index_t j=0; j<3; ++j) {
                const GEO::index_t row = 9*t+3*k+j;
                g[row] = weight*scale*tets[t].frame(k,j);
                for (GEO::index_t i=0; i<4; ++i)
                    entries.emplace_back(row,12*t+3*i+k,weight*tets[t].grad(j,i));
            }
        }
        if (!g.allFinite()) LOG::Fail(std::runtime_error("Nonfinite CubeCover target"));

        Eigen::SparseMatrix<double> d(9*n,p.rows());
        d.setFromTriplets(entries.begin(),entries.end());

        // Eq. (10) restricted to x = P*y with C*P = 0 avoids Lagrange multipliers.
        const Eigen::SparseMatrix<double> reduced = d*p;
        Eigen::VectorXd y;
        problem.solve_quadratic(reduced,g,integer_solver,y);
        Eigen::Map<Eigen::VectorXd>(result.data(),p.rows()) = p*y;
    }

    void CubeCover::solve(const GEO::Mesh& meta_mesh) const {
        require(meta_mesh.vertices.dimension()==3 && meta_mesh.cells.nb()>0,"Expected a hex meta-mesh");
        std::vector<std::array<Eigen::Vector3d, 8>> hexes(meta_mesh.cells.nb());
        for (GEO::index_t h=0; h<meta_mesh.cells.nb(); ++h) {
            require(meta_mesh.cells.type(h)==GEO::MESH_HEX,"Meta-mesh must contain only hexes");
            for (GEO::index_t j=0; j<8; ++j) {
                const auto v = meta_mesh.vertices.point(meta_mesh.cells.vertex(h,j));
                hexes[h][j] = Eigen::Vector3d(v[0],v[1],v[2]);
                require(hexes[h][j].allFinite(),"Nonfinite meta-hex corner");
            }
        }

        const auto& cells = mesh_.cells;
        require(cells.are_simplices() && mesh_.vertices.dimension()==3,"Expected tetrahedra");
        require(cells.nb() <= max_tets, "CubeCover system exceeds the sparse index range");

        std::vector<GEO::index_t> owner(cells.nb(),GEO::NO_CELL);
        std::vector<double> frames(static_cast<std::size_t>(9)*cells.nb());
        for (GEO::index_t t=0; t<cells.nb(); ++t) {
            Eigen::Vector3d center = Eigen::Vector3d::Zero();
            for (GEO::index_t j=0; j<4; ++j) {
                const auto v = mesh_.vertices.point(cells.vertex(t,j));
                center += 0.25*Eigen::Vector3d(v[0],v[1],v[2]);
            }

            Eigen::Matrix3d frame;
            for (GEO::index_t h=0; h<hexes.size(); ++h) if (sample(hexes[h],center,frame)) {
                owner[t] = h;
                Eigen::Map<Eigen::Matrix3d>(frames.data()+9*t) = frame.transpose();
                break;
            }
            require(owner[t]!=GEO::NO_CELL,"No valid enclosing meta-hex at tetrahedron barycenter");
        }

        solve_impl(frames, &meta_mesh, owner);
    }

    bool CubeCover::is_locally_injective() const {
        validate_domain(mesh_,mesh_cc_uvw_);
        for (const GEO::index_t t : mesh_.cells)
            if (CellMap(mesh_,mesh_cc_uvw_,t).determinant()<=0) return false;
        return true;
    }

    double CubeCover::min_jacobian_determinant() const {
        validate_domain(mesh_,mesh_cc_uvw_);
        double minimum = std::numeric_limits<double>::infinity();
        for (const GEO::index_t t : mesh_.cells)
            minimum = std::min(minimum, CellMap(mesh_,mesh_cc_uvw_,t).determinant());
        return minimum;
    }

    GEO::index_t CubeCover::count_flipped_tets(const bool include_flat) const {
        validate_domain(mesh_,mesh_cc_uvw_);
        GEO::index_t count = 0;
        for (const GEO::index_t t : mesh_.cells) {
            const double det = CellMap(mesh_,mesh_cc_uvw_,t).determinant();
            if (det<0 || (include_flat && det==0)) ++count;
        }
        return count;
    }

    double CubeCover::parametrization_energy(const GEO::Attribute<double>& frames) const {
        return parametrization_energy(frame_data(frames));
    }

    double CubeCover::parametrization_energy(const std::span<const double> frames) const {
        return gradient_fit(mesh_,mesh_cc_uvw_,frames,scale).energy;
    }

    double CubeCover::parametrization_rms_error(const GEO::Attribute<double>& frames) const {
        return parametrization_rms_error(frame_data(frames));
    }

    double CubeCover::parametrization_rms_error(const std::span<const double> frames) const {
        const auto fit = gradient_fit(mesh_,mesh_cc_uvw_,frames,scale);
        const double rms = std::sqrt(fit.energy/fit.volume);
        if (!std::isfinite(rms)) LOG::Fail(std::overflow_error("Nonfinite RMS error"));
        return rms;
    }
} // namespace geolio
