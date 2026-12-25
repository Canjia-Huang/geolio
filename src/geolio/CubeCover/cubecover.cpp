#include "cubecover.h"
#include <geolio/common/octahedral_rotations.h>
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <algorithm>
#include <array>
#include <limits>
#include <map>
#include <queue>
#include <stdexcept>
#include <vector>

namespace geolio {

    namespace {
        using GEO::index_t;
        using Mat = Eigen::Matrix3d;
        using Vec = Eigen::Vector3d;
        using Sparse = Eigen::SparseMatrix<double>;
        using Triplet = Eigen::Triplet<double>;
        using Row = std::map<index_t,double>;
        using Triangle = std::array<index_t,3>;
        using Edge = std::array<index_t,2>;

        // Relative determinant threshold for both tetrahedra and trilinear hex charts.
        constexpr double min_relative_determinant = 1e-14;
        constexpr double coefficient_tolerance = 1e-12;
        constexpr double constraint_tolerance = 1e-7;

        // Eigen uses signed storage indices. Each tet contributes 12 corner
        // coordinates and at most 6 gap variables on average (3 per shared face).
        constexpr index_t max_tets = std::numeric_limits<Sparse::StorageIndex>::max()/18;

        /**
         * @brief Checks an input invariant.
         * @param[in] ok Condition that must hold.
         * @param[in] message Diagnostic for the caller.
         * @throws std::invalid_argument If @p ok is false.
         */
        void require(const bool ok, const char* const message) {
            if (!ok) throw std::invalid_argument(message);
        }

        /**
         * @brief Converts a cube symmetry to an Eigen matrix.
         * @param[in] id Index in the 24-element rotation table.
         * @return The corresponding orientation-preserving signed permutation.
         * @throws std::invalid_argument If @p id is outside [0, 23].
         */
        [[nodiscard]] Mat rotation(const index_t id) {
            require(id < OCTAHEDRAL_ROTATIONS_3D.size(), "Invalid CubeCover matching");
            Mat r;
            for (index_t i=0; i<3; ++i)
                for (index_t j=0; j<3; ++j)
                    r(i,j) = OCTAHEDRAL_ROTATIONS_3D[id](i,j);
            return r;
        }

        /**
         * @brief Finds the best discrete rotation between two frames.
         * @param[in] a Source gradient rows.
         * @param[in] b Target gradient rows.
         * @return The cube rotation R minimizing the Frobenius norm of R*a - b.
         */
        [[nodiscard]] Mat closest(const Mat& a, const Mat& b) {
            Mat best = Mat::Identity();
            double score = std::numeric_limits<double>::infinity();
            for (index_t i=0; i<OCTAHEDRAL_ROTATIONS_3D.size(); ++i) {
                const Mat r = rotation(i);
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
            index_t a = GEO::NO_FACET, b = GEO::NO_FACET; // directed facet ids
            Mat r = Mat::Identity();
            bool tree = false;

            /**
             * @brief Orients the face rotation for traversal from an incident cell.
             * @param[in] cell Source tetrahedron of an interior face.
             * @return Rotation from @p cell to its neighbor.
             */
            [[nodiscard]] Mat from(const index_t cell) const {
                if (a/4 == cell) return r;
                return r.transpose();
            }
            /**
             * @brief Crosses an interior face.
             * @param[in] cell Either incident tetrahedron.
             * @return The opposite tetrahedron index.
             */
            [[nodiscard]] constexpr index_t other(const index_t cell) const noexcept {
                return a/4 == cell ? b/4 : a/4;
            }
        };

        /// Target frame, barycentric gradients and unsigned volume for one tetrahedron.
        struct Tet {
            Mat frame;
            Eigen::Matrix<double,3,4> grad;
            double volume;
        };

        /**
         * @brief Accumulates a sparse coefficient and prunes near-zero entries.
         * @param[in,out] row Constraint row to update.
         * @param[in] i Column index.
         * @param[in] value Increment to the coefficient.
         */
        void add(Row& row, const index_t i, const double value) {
            if (std::abs(row[i] += value) < coefficient_tolerance) row.erase(i);
        }

        /**
         * @brief Eliminates homogeneous constraints by sparse substitution (Equation 10).
         * @param[in] equations Constraint rows in the full variable space.
         * @param[in] priority Pivot ranks. Lower ranks are eliminated first to retain snapped coordinates.
         * @param[out] free Initially empty list receiving the original indices of independent variables.
         * @return Matrix P mapping reduced coordinates y to feasible full coordinates x = P*y.
         */
        [[nodiscard]] Sparse reduction(
            const std::vector<Row>& equations,
            const std::vector<index_t>& priority,
            std::vector<index_t>& free
        ) {
            const index_t n = static_cast<index_t>(priority.size());
            std::vector<Row> basis(n);
            std::vector<bool> used(n);
            std::vector<index_t> order;
            for (Row row : equations) {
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
            for (index_t i=0; i<n; ++i) if (!used[i]) {
                basis[i][static_cast<index_t>(free.size())] = 1;
                free.push_back(i);
            }
            for (auto it=order.crbegin(); it!=order.crend(); ++it) {
                Row out;
                for (const auto& [i,v] : basis[*it])
                    for (const auto& [j,w] : basis[i]) add(out,j,v*w);
                basis[*it] = std::move(out);
            }
            std::vector<Triplet> entries;
            for (index_t i=0; i<n; ++i)
                for (const auto& [j,v] : basis[i]) entries.emplace_back(i,j,v);
            Sparse p(n,free.size());
            p.setFromTriplets(entries.begin(),entries.end());
            return p;
        }

        /**
         * @brief Solves the reduced least-squares problem by sparse LDLT.
         * @param[in] d Weighted gradient operator restricted to the remaining variables.
         * @param[in] target Weighted target after subtracting fixed contributions.
         * @return Minimizer of the squared Euclidean norm of d*x - target.
         * @throws std::runtime_error If factorization fails or the solution is nonfinite.
         */
        [[nodiscard]] Eigen::VectorXd fit(const Sparse& d, const Eigen::VectorXd& target) {
            if (!d.cols()) return Eigen::VectorXd(0);
            Eigen::SimplicialLDLT<Sparse> solver;
            solver.compute(d.transpose()*d);
            if (solver.info()!=Eigen::Success || solver.vectorD().minCoeff()<=0)
                throw std::runtime_error("Singular CubeCover system");
            const Eigen::VectorXd x = solver.solve(d.transpose()*target);
            if (solver.info()!=Eigen::Success || !x.allFinite())
                throw std::runtime_error("CubeCover solve failed");
            return x;
        }

        // Section 3.2. Invert a trilinear hex at the tet barycenter. The rows of
        // J^{-1} are the gradients of the three unit-cube coordinates.
        using Hex = std::array<Vec,8>;

        /**
         * @brief Decodes the local Geogram corner index of a hexahedron.
         * @param[in] i Corner index in [0, 7].
         * @return Unit-cube coordinates with X in the least significant bit.
         */
        [[nodiscard]] Vec unit_corner(const index_t i) {
            return Vec(i&1,(i>>1)&1,(i>>2)&1);
        }

        /**
         * @brief Inverts the trilinear hex map by Newton iteration.
         * @param[in] hex Physical corner positions in Geogram order.
         * @param[in] p Query point in physical space.
         * @param[out] frame Inverse Jacobian at the query point, valid only on success.
         * @return True if the iteration converges inside the unit cube with a valid Jacobian.
         */
        [[nodiscard]] bool sample(const Hex& hex, const Vec& p, Mat& frame) {
            constexpr index_t max_iterations = 30;
            constexpr double relative_tolerance = 1e-11;
            constexpr double chart_tolerance = 1e-9;
            Vec lo = hex[0], hi = hex[0];
            for (const Vec& v : hex) {
                lo = lo.cwiseMin(v);
                hi = hi.cwiseMax(v);
            }
            const double tol = relative_tolerance*(hi-lo).norm();
            if ((p.array()<lo.array()-tol).any() || (p.array()>hi.array()+tol).any()) return false;
            Vec u = Vec::Constant(0.5);
            for (index_t iter=0; iter<max_iterations; ++iter) {
                Vec residual = Vec::Zero();
                Mat jac = Mat::Zero();
                for (index_t i=0; i<8; ++i) {
                    const Vec signs = 2*unit_corner(i)-Vec::Ones();
                    const Vec w = Vec::Constant(0.5)+signs.cwiseProduct(u-Vec::Constant(0.5));
                    residual += w.prod()*(hex[i]-p);
                    for (index_t j=0; j<3; ++j)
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
        [[nodiscard]] index_t meta_rotation(
            const GEO::Mesh& meta, const index_t a, const index_t b,
            const Mat& source, const Mat& target
        ) {
            std::vector<std::pair<Vec,Vec>> common;
            for (index_t i=0; i<8; ++i)
                for (index_t j=0; j<8; ++j)
                    if (meta.cells.vertex(a,i)==meta.cells.vertex(b,j))
                        common.emplace_back(unit_corner(i),unit_corner(j));
            index_t id = GEO::NO_INDEX;
            double best = std::numeric_limits<double>::infinity();
            for (index_t i=0; i<OCTAHEDRAL_ROTATIONS_3D.size(); ++i) {
                const Mat r = rotation(i);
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
    } // namespace

    CubeCover::Result CubeCover::solve(const GEO::Attribute<double>& frames) const {
        require(frames.is_bound() && frames.dimension()==9 && frames.size()==mesh_.cells.nb(),
                "Expected nine frame components per cell");
        return solve(std::span<const double>(frames.data(),std::size_t(9)*frames.size()));
    }

    CubeCover::Result CubeCover::solve(const std::span<const double> frames) const {
        return solve_impl(frames, nullptr, {});
    }

    CubeCover::Result CubeCover::solve_impl(
        const std::span<const double> frames,
        const GEO::Mesh* const meta,
        const std::span<const index_t> owner
    ) const {
        const auto& cells = mesh_.cells;
        const index_t n = cells.nb();
        require(mode == Mode::Seamless || mode == Mode::GridAutomorphism ||
                mode == Mode::IntegerGridMap, "Invalid CubeCover mode");
        const bool snap_grid = mode == Mode::IntegerGridMap;
        const bool integer_transitions = mode != Mode::Seamless;
        require(n <= max_tets, "CubeCover system exceeds the sparse index range");
        require(n>0 && cells.are_simplices() && mesh_.vertices.dimension()==3,
                "Expected a nonempty 3D tetrahedral mesh");
        require(mesh_cc_uvw_.is_bound() && mesh_cc_uvw_.dimension()==3 &&
                mesh_cc_uvw_.size()==mesh_.cell_corners.nb(), "Invalid UVW output");
        require(frames.size()==9*cells.nb() && std::isfinite(scale) && scale>0,
                "Invalid frame count or scale");
        const auto [matchings, boundary_axes] = facet_constraints();
        const auto valid = [this](const auto* const attr) {
            return !attr || (attr->is_bound() && attr->dimension()==1 &&
                             attr->size()==mesh_.cell_facets.nb());
        };
        require(valid(matchings) && valid(boundary_axes), "Expected scalar cell-facet constraints");
        const auto point = [this](const index_t v) {
            const auto p = mesh_.vertices.point(v);
            return Vec(p[0],p[1],p[2]);
        };
        const auto dof = [&cells](const index_t t, const index_t v, const index_t k) {
            for (index_t i=0; i<4; ++i)
                if (cells.vertex(t,i)==v) return 12*t+3*i+k;
            throw std::logic_error("Invalid face incidence");
        };
        std::vector<Tet> tets(n);
        std::map<Triangle,Face> faces;
        std::map<Edge,std::vector<index_t>> stars;
        double volume = 0;
        for (index_t t=0; t<n; ++t) {
            auto& tet = tets[t];
            tet.frame = Eigen::Map<const Mat>(frames.data()+9*t).transpose();
            require(tet.frame.allFinite() && tet.frame.determinant()>0,"Invalid frame");
            Mat e;
            for (index_t i=0; i<3; ++i)
                e.col(i) = point(cells.vertex(t,i+1))-point(cells.vertex(t,0));
            const double det = std::abs(e.determinant());
            require(e.allFinite() && std::isfinite(det) && det>min_relative_determinant*std::pow(e.norm(),3),
                    "Degenerate tetrahedron");
            tet.volume = det/6;
            volume += tet.volume;
            tet.grad.rightCols<3>() = e.inverse().transpose();
            tet.grad.col(0) = -tet.grad.rightCols<3>().rowwise().sum();
            for (index_t i=0; i<4; ++i) {
                Triangle tri;
                for (index_t j=0; j<3; ++j) tri[j] = cells.facet_vertex(t,i,j);
                std::sort(tri.begin(),tri.end());
                auto& f = faces[tri];
                require(f.b==GEO::NO_FACET,"Non-manifold face");
                (f.a==GEO::NO_FACET ? f.a : f.b) = cells.facet(t,i);
                for (index_t j=0; j<i; ++j) {
                    Edge edge{cells.vertex(t,i),cells.vertex(t,j)};
                    std::sort(edge.begin(),edge.end());
                    stars[edge].push_back(t);
                }
            }
        }

        std::vector<std::vector<Face*>> adj(n);
        std::vector<Row> constraints;
        // 0: continuous, 1: transition translation, 2: grid-aligned coordinate.
        // Retain gap variables during elimination even in the continuous solve.
        std::vector<index_t> priority(12*n,0);
        for (auto& [tri,f] : faces) {
            const index_t a = f.a/4;
            if (f.b!=GEO::NO_FACET) {
                const index_t b = f.b/4;
                if (matchings) {
                    f.r = rotation((*matchings)[f.a]);
                    require(f.r.transpose()==rotation((*matchings)[f.b]),"Inconsistent inverse matching");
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
                index_t k;
                if (!boundary_axes) {
                    const Vec normal = (point(tri[1])-point(tri[0])).cross(point(tri[2])-point(tri[0]));
                    const Vec scores = (tets[a].frame.rowwise().normalized()*normal).cwiseAbs();
                    scores.maxCoeff(&k);
                } else {
                    const GEO::signed_index_t axis = (*boundary_axes)[f.a];
                    if (axis == -1 && !snap_grid) continue;
                    require(axis >= 0 && axis < 3,"Invalid boundary axis");
                    k = static_cast<index_t>(axis);
                }
                const index_t base = dof(a,tri[0],k);
                if (snap_grid) priority[base] = 2;
                for (index_t j=1; j<3; ++j) {
                    const index_t id = dof(a,tri[j],k);
                    if (snap_grid) priority[id] = 2;
                    constraints.push_back({{base,1},{id,-1}});
                }
            }
        }

        Result result;
        // Walk each edge link once. A path is a boundary link, a cycle carries
        // the holonomy of Eq. (5). Transport its fixed axis to each local chart.
        for (const auto& [edge,star] : stars) {
            const auto contains = [&cells, &edge](const index_t t) {
                for (const index_t v : edge) {
                    index_t j=0;
                    while (j<4 && cells.vertex(t,j)!=v) ++j;
                    if (j==4) return false;
                }
                return true;
            };
            std::map<index_t,Mat> transport;
            std::queue<index_t> queue;
            queue.push(star.front());
            transport[star.front()] = Mat::Identity();
            Mat loop = Mat::Identity();
            while (!queue.empty()) {
                const index_t t = queue.front();
                queue.pop();
                for (const auto* const f : adj[t]) {
                    const index_t u = f->other(t);
                    if (!contains(u)) continue;
                    const Mat next = f->from(t)*transport[t];
                    if (transport.emplace(u,next).second) queue.push(u);
                    else if (next!=transport[u]) loop = transport[u].transpose()*next;
                }
            }
            require(transport.size()==star.size(),"Disconnected edge link");
            if (loop==Mat::Identity()) continue;
            ++result.singular_edges;
            index_t axis = 0;
            while (axis<3 && loop(axis,axis)!=1) ++axis;
            require(axis<3,"Singular edge has no fixed coordinate axis");
            // Holonomy fixes the edge direction in every mode. Integer gaps
            // alone may leave its two transverse coordinates half-integral.
            if (!snap_grid) continue;
            for (const auto& [t,r] : transport)
                for (index_t k=0; k<3; ++k) if (r(k,axis)==0)
                    for (const index_t v : edge) priority[dof(t,v,k)] = 2;
        }

        // Set tree gaps to zero. Each component has three translation modes.
        // Choose a snapped origin per transported axis whenever possible.
        std::vector<bool> seen(n);
        std::vector<Mat> chart(n);
        for (index_t root=0; root<n; ++root) if (!seen[root]) {
            std::queue<index_t> queue;
            queue.push(root);
            seen[root] = true;
            chart[root] = Mat::Identity();
            index_t anchor[3] = {12*root,12*root+1,12*root+2};
            while (!queue.empty()) {
                const index_t t = queue.front();
                queue.pop();
                for (index_t i=0; i<12; ++i) {
                    index_t axis;
                    chart[t].row(i%3).cwiseAbs().maxCoeff(&axis);
                    if (priority[12*t+i]>priority[anchor[axis]]) anchor[axis] = 12*t+i;
                }
                for (auto* const f : adj[t]) {
                    const index_t u = f->other(t);
                    if (seen[u]) continue;
                    f->tree = seen[u] = true;
                    chart[u] = f->from(t)*chart[t];
                    queue.push(u);
                }
            }
            for (const index_t id : anchor) constraints.push_back({{id,1}});
        }
        // Keep non-tree periods explicit, including cycles around handles.
        for (const auto& [tri,f] : faces) if (f.b!=GEO::NO_FACET) {
            for (index_t k=0; k<3; ++k) {
                index_t j;
                f.r.row(k).cwiseAbs().maxCoeff(&j);
                const index_t gap = static_cast<index_t>(priority.size());
                if (!f.tree) priority.push_back(1);
                for (const index_t v : tri) {
                    Row row{{dof(f.b/4,v,k),1},{dof(f.a/4,v,j),-f.r(k,j)}};
                    if (!f.tree) row[gap] = -1;
                    constraints.push_back(std::move(row));
                }
            }
        }

        std::vector<index_t> free;
        const Sparse p = reduction(constraints,priority,free);
        std::vector<Triplet> entries;
        Eigen::VectorXd g(9*n);
        for (index_t t=0; t<n; ++t) {
            const double weight = std::sqrt(tets[t].volume/volume);
            for (index_t k=0; k<3; ++k) for (index_t j=0; j<3; ++j) {
                const index_t row = 9*t+3*k+j;
                g[row] = weight*scale*tets[t].frame(k,j);
                for (index_t i=0; i<4; ++i)
                    entries.emplace_back(row,12*t+3*i+k,weight*tets[t].grad(j,i));
            }
        }
        Sparse d(9*n,priority.size());
        d.setFromTriplets(entries.begin(),entries.end());
        const Sparse reduced = d*p;
        Eigen::VectorXd y = fit(reduced,g);
        if (integer_transitions) {
            std::vector<index_t> continuous;
            for (index_t i=0; i<free.size(); ++i) {
                if (priority[free[i]]) y[i] = std::round(y[i]);
                else continuous.push_back(i);
            }
            if (continuous.size()!=free.size() && !continuous.empty()) {
                Sparse sub(g.size(),continuous.size());
                for (index_t j=0; j<continuous.size(); ++j) {
                    sub.col(j) = reduced.col(continuous[j]);
                    y[continuous[j]] = 0;
                }
                const Eigen::VectorXd z = fit(sub,g-reduced*y);
                for (index_t j=0; j<continuous.size(); ++j) y[continuous[j]] = z[j];
            }
        }
        const Eigen::VectorXd x = p*y;
        const auto check = [&result](const double v) {
            if (!std::isfinite(v) || std::abs(v)>constraint_tolerance)
                throw std::runtime_error("CubeCover constraints violated after elimination or rounding");
            result.max_constraint_error = std::max(result.max_constraint_error,std::abs(v));
        };
        for (const auto& row : constraints) {
            double residual = 0;
            for (const auto& [i,v] : row) residual += v*x[i];
            check(residual);
        }
        if (integer_transitions)
            for (index_t i=0; i<priority.size(); ++i) if (priority[i]) check(x[i]-std::round(x[i]));
        result.rms_error = (d*x-g).norm();
        result.min_determinant = std::numeric_limits<double>::infinity();
        for (index_t t=0; t<n; ++t) {
            const Eigen::Map<const Eigen::Matrix<double,3,4>> uvw(x.data()+12*t);
            const double det = (uvw*tets[t].grad.transpose()).determinant();
            if (!std::isfinite(det) || !std::isfinite(result.rms_error))
                throw std::runtime_error("Nonfinite CubeCover result");
            result.min_determinant = std::min(result.min_determinant,det);
            if (det<=0) ++result.flipped_or_flat;
        }
        for (index_t i=0; i<12*n; ++i) mesh_cc_uvw_[i] = x[i];
        return result;
    }

    CubeCover::Result CubeCover::solve_meta_mesh(const GEO::Mesh& meta) const {
        require(meta.vertices.dimension()==3 && meta.cells.nb()>0,"Expected a hex meta-mesh");
        std::vector<Hex> hexes(meta.cells.nb());
        for (GEO::index_t h=0; h<meta.cells.nb(); ++h) {
            require(meta.cells.type(h)==GEO::MESH_HEX,"Meta-mesh must contain only hexes");
            for (index_t j=0; j<8; ++j) {
                const auto v = meta.vertices.point(meta.cells.vertex(h,j));
                hexes[h][j] = Vec(v[0],v[1],v[2]);
            }
        }
        const auto& cells = mesh_.cells;
        require(cells.are_simplices() && mesh_.vertices.dimension()==3,"Expected tetrahedra");
        require(cells.nb() <= max_tets, "CubeCover system exceeds the sparse index range");
        std::vector<index_t> owner(cells.nb(),GEO::NO_CELL);
        std::vector<double> frames(std::size_t(9)*cells.nb());
        for (GEO::index_t t=0; t<cells.nb(); ++t) {
            Vec center = Vec::Zero();
            for (index_t j=0; j<4; ++j) {
                const auto v = mesh_.vertices.point(cells.vertex(t,j));
                center += 0.25*Vec(v[0],v[1],v[2]);
            }
            Mat frame;
            for (index_t h=0; h<hexes.size(); ++h) if (sample(hexes[h],center,frame)) {
                owner[t] = h;
                Eigen::Map<Mat>(frames.data()+9*t) = frame.transpose();
                break;
            }
            require(owner[t]!=GEO::NO_CELL,"No valid enclosing meta-hex at tetrahedron barycenter");
        }
        return solve_impl(frames, &meta, owner);
    }

} // namespace geolio
