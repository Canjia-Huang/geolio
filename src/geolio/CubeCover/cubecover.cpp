#include "cubecover.h"
#include <geolio/common/octahedral_rotations.h>
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <algorithm>
#include <array>
#include <map>
#include <queue>
#include <stdexcept>

namespace geolio {

    namespace {
        using Mat = Eigen::Matrix3d;
        using Vec = Eigen::Vector3d;
        using Sparse = Eigen::SparseMatrix<double>;
        using Triplet = Eigen::Triplet<double>;
        using Row = std::map<int,double>;
        using Triangle = std::array<int,3>;
        using Edge = std::array<int,2>;

        /**
         * @brief Checks an input invariant.
         * @param[in] ok Condition that must hold.
         * @param[in] message Diagnostic for the caller.
         * @throws std::invalid_argument If @p ok is false.
         */
        void require(bool ok, const char* message) {
            if (!ok) throw std::invalid_argument(message);
        }

        /**
         * @brief Converts a cube symmetry to an Eigen matrix.
         * @param[in] id Index in the 24-element rotation table.
         * @return The corresponding orientation-preserving signed permutation.
         * @throws std::invalid_argument If @p id is outside [0, 23].
         */
        Mat rotation(int id) {
            require(id >= 0 && id < 24, "Invalid CubeCover matching");
            Mat r;
            for (int i=0; i<3; ++i)
                for (int j=0; j<3; ++j)
                    r(i,j) = OCTAHEDRAL_ROTATIONS_3D[id](i,j);
            return r;
        }

        /**
         * @brief Finds the best discrete rotation between two frames.
         * @param[in] a Source gradient rows.
         * @param[in] b Target gradient rows.
         * @return The cube rotation R minimizing the Frobenius norm of R*a - b.
         */
        Mat closest(const Mat& a, const Mat& b) {
            Mat best = Mat::Identity();
            double score = std::numeric_limits<double>::infinity();
            for (int i=0; i<24; ++i) {
                Mat r = rotation(i);
                double d = (r*a-b).squaredNorm();
                if (d < score) {
                    best = r;
                    score = d;
                }
            }
            return best;
        }

        /// Incidences and chart transition of a triangular face.
        struct Face {
            int a = -1, b = -1; // directed facet ids
            Mat r = Mat::Identity();
            bool tree = false;

            /**
             * @brief Orients the face rotation for traversal from an incident cell.
             * @param[in] cell Source tetrahedron of an interior face.
             * @return Rotation from @p cell to its neighbor.
             */
            Mat from(int cell) const {
                if (a/4 == cell) return r;
                return r.transpose();
            }
            /**
             * @brief Crosses an interior face.
             * @param[in] cell Either incident tetrahedron.
             * @return The opposite tetrahedron index.
             */
            int other(int cell) const { return a/4 == cell ? b/4 : a/4; }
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
        void add(Row& row, int i, double value) {
            if (std::abs(row[i] += value) < 1e-12) row.erase(i);
        }

        /**
         * @brief Eliminates homogeneous constraints by sparse substitution (Equation 10).
         * @param[in] equations Constraint rows in the full variable space.
         * @param[in] priority Pivot ranks. Lower ranks are eliminated first to retain snapped coordinates.
         * @param[out] free Initially empty list receiving the original indices of independent variables.
         * @return Matrix P mapping reduced coordinates y to feasible full coordinates x = P*y.
         */
        Sparse reduction(const std::vector<Row>& equations, const std::vector<int>& priority,
                         std::vector<int>& free) {
            int n = int(priority.size());
            std::vector<Row> basis(n);
            std::vector<bool> used(n);
            std::vector<int> order;
            for (Row row : equations) {
                while (!row.empty()) {
                    auto it = std::find_if(row.begin(),row.end(),[&](auto v){return used[v.first];});
                    if (it == row.end()) break;
                    auto [i,v] = *it;
                    row.erase(it);
                    for (auto [j,w] : basis[i]) add(row,j,v*w);
                }
                if (row.empty()) continue;
                // Keep snapped coordinates free in preference to gaps and ordinary UVW.
                auto pivot = std::min_element(row.begin(),row.end(),[&](auto a, auto b) {
                    if (priority[a.first] != priority[b.first])
                        return priority[a.first] < priority[b.first];
                    return std::abs(a.second) < std::abs(b.second);
                });
                auto [i,v] = *pivot;
                row.erase(i);
                for (auto& entry : row) entry.second /= -v;
                used[i] = true;
                basis[i] = std::move(row);
                order.push_back(i);
            }
            for (int i=0; i<n; ++i) if (!used[i]) {
                basis[i][int(free.size())] = 1;
                free.push_back(i);
            }
            for (auto it=order.rbegin(); it!=order.rend(); ++it) {
                Row out;
                for (auto [i,v] : basis[*it])
                    for (auto [j,w] : basis[i]) add(out,j,v*w);
                basis[*it] = std::move(out);
            }
            std::vector<Triplet> entries;
            for (int i=0; i<n; ++i)
                for (auto [j,v] : basis[i]) entries.emplace_back(i,j,v);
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
        Eigen::VectorXd fit(const Sparse& d, const Eigen::VectorXd& target) {
            if (!d.cols()) return Eigen::VectorXd(0);
            Eigen::SimplicialLDLT<Sparse> solver;
            solver.compute(d.transpose()*d);
            if (solver.info()!=Eigen::Success || solver.vectorD().minCoeff()<=0)
                throw std::runtime_error("Singular CubeCover system");
            Eigen::VectorXd x = solver.solve(d.transpose()*target);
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
        Vec unit_corner(int i) {
            return Vec(i&1,(i>>1)&1,(i>>2)&1);
        }

        /**
         * @brief Inverts the trilinear hex map by Newton iteration.
         * @param[in] hex Physical corner positions in Geogram order.
         * @param[in] p Query point in physical space.
         * @param[out] frame Inverse Jacobian at the query point, valid only on success.
         * @return True if the iteration converges inside the unit cube with a valid Jacobian.
         */
        bool sample(const Hex& hex, const Vec& p, Mat& frame) {
            Vec lo = hex[0], hi = hex[0];
            for (const Vec& v : hex) {
                lo = lo.cwiseMin(v);
                hi = hi.cwiseMax(v);
            }
            const double tol = 1e-11*(hi-lo).norm();
            if ((p.array()<lo.array()-tol).any() || (p.array()>hi.array()+tol).any()) return false;
            Vec u = Vec::Constant(0.5);
            for (int iter=0; iter<30; ++iter) {
                Vec residual = Vec::Zero();
                Mat jac = Mat::Zero();
                for (int i=0; i<8; ++i) {
                    Vec signs = 2*unit_corner(i)-Vec::Ones();
                    Vec w = Vec::Constant(0.5)+signs.cwiseProduct(u-Vec::Constant(0.5));
                    residual += w.prod()*(hex[i]-p);
                    for (int j=0; j<3; ++j)
                        jac.col(j) += signs[j]*w[(j+1)%3]*w[(j+2)%3]*(hex[i]-p);
                }
                if (!(jac.determinant()>1e-14*std::pow(jac.norm(),3))) return false;
                frame = jac.inverse();
                if (residual.norm()<=tol) return u.minCoeff()>=-1e-9 && u.maxCoeff()<=1+1e-9;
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
        int meta_rotation(const GEO::Mesh& meta, int a, int b, const Mat& source, const Mat& target) {
            std::vector<std::pair<Vec,Vec>> common;
            for (int i=0; i<8; ++i)
                for (int j=0; j<8; ++j)
                    if (meta.cells.vertex(a,i)==meta.cells.vertex(b,j))
                        common.emplace_back(unit_corner(i),unit_corner(j));
            int id = -1;
            double best = std::numeric_limits<double>::infinity();
            for (int i=0; i<24; ++i) {
                Mat r = rotation(i);
                bool compatible = true;
                for (const auto& [x,y] : common)
                    if (r*(x-common.front().first)!=y-common.front().second) compatible = false;
                double score = (r*source-target).squaredNorm();
                if (compatible && score<best) {
                    id = i;
                    best = score;
                }
            }
            require(id>=0,"Incompatible meta-mesh charts");
            return id;
        }
    } // namespace

    CubeCover::Result CubeCover::solve(const GEO::Attribute<double>& frames) {
        require(frames.is_bound() && frames.dimension()==9 && frames.size()==mesh_.cells.nb(),
                "Expected nine frame components per cell");
        return solve(std::span<const double>(frames.data(),9*frames.size()));
    }

    CubeCover::Result CubeCover::solve(std::span<const double> frames) {
        return solve_impl(frames, matchings);
    }

    CubeCover::Result CubeCover::solve_impl(std::span<const double> frames,
                                            std::span<const int> face_matchings) {
        const auto& cells = mesh_.cells;
        const int n = int(cells.nb());
        require(n>0 && cells.are_simplices() && mesh_.vertices.dimension()==3,
                "Expected a nonempty 3D tetrahedral mesh");
        require(mesh_cc_uvw_.is_bound() && mesh_cc_uvw_.dimension()==3 &&
                mesh_cc_uvw_.size()==mesh_.cell_corners.nb(), "Invalid UVW output");
        require(frames.size()==9*cells.nb() && std::isfinite(scale) && scale>0,
                "Invalid frame count or scale");
        require((face_matchings.empty() || face_matchings.size()==4*cells.nb()) &&
                (boundary_axes.empty() || boundary_axes.size()==4*cells.nb()),
                "Expected four facet entries per cell");
        auto point = [&](int v) {
            const auto p = mesh_.vertices.point(v);
            return Vec(p[0],p[1],p[2]);
        };
        auto dof = [&](int t,int v,int k) {
            for (int i=0; i<4; ++i)
                if (int(cells.vertex(t,i))==v) return 12*t+3*i+k;
            throw std::logic_error("Invalid face incidence");
        };
        std::vector<Tet> tets(n);
        std::map<Triangle,Face> faces;
        std::map<Edge,std::vector<int>> stars;
        double volume = 0;
        for (int t=0; t<n; ++t) {
            auto& tet = tets[t];
            tet.frame = Eigen::Map<const Mat>(frames.data()+9*t).transpose();
            require(tet.frame.allFinite() && tet.frame.determinant()>0,"Invalid frame");
            Mat e;
            for (int i=0; i<3; ++i)
                e.col(i) = point(cells.vertex(t,i+1))-point(cells.vertex(t,0));
            double det = std::abs(e.determinant());
            require(e.allFinite() && std::isfinite(det) && det>1e-14*std::pow(e.norm(),3),
                    "Degenerate tetrahedron");
            tet.volume = det/6;
            volume += tet.volume;
            tet.grad.rightCols<3>() = e.inverse().transpose();
            tet.grad.col(0) = -tet.grad.rightCols<3>().rowwise().sum();
            for (int i=0; i<4; ++i) {
                Triangle tri;
                for (int j=0; j<3; ++j) tri[j] = cells.facet_vertex(t,i,j);
                std::sort(tri.begin(),tri.end());
                auto& f = faces[tri];
                require(f.b<0,"Non-manifold face");
                (f.a<0 ? f.a : f.b) = 4*t+i;
                for (int j=0; j<i; ++j) {
                    Edge edge{int(cells.vertex(t,i)),int(cells.vertex(t,j))};
                    std::sort(edge.begin(),edge.end());
                    stars[edge].push_back(t);
                }
            }
        }

        std::vector<std::vector<Face*>> adj(n);
        std::vector<Row> constraints;
        std::vector<int> priority(12*n,0);
        for (auto& [tri,f] : faces) {
            int a = f.a/4;
            if (f.b>=0) {
                int b = f.b/4;
                if (face_matchings.empty()) f.r = closest(tets[a].frame,tets[b].frame);
                else {
                    f.r = rotation(face_matchings[f.a]);
                    require(f.r.transpose()==rotation(face_matchings[f.b]),"Inconsistent inverse matching");
                }
                adj[a].push_back(&f);
                adj[b].push_back(&f);
            } else if (align_boundary) {
                int k = -1;
                if (boundary_axes.empty()) {
                    Vec normal = (point(tri[1])-point(tri[0])).cross(point(tri[2])-point(tri[0]));
                    Vec scores = (tets[a].frame.rowwise().normalized()*normal).cwiseAbs();
                    scores.maxCoeff(&k);
                } else k = boundary_axes[f.a];
                require(k>=-1 && k<3,"Invalid boundary axis");
                if (k<0) continue;
                int base = dof(a,tri[0],k);
                priority[base] = 2;
                for (int j=1; j<3; ++j) {
                    int id = dof(a,tri[j],k);
                    priority[id] = 2;
                    constraints.push_back({{base,1},{id,-1}});
                }
            }
        }

        Result result;
        // Walk each edge link once. A path is a boundary link, a cycle carries
        // the holonomy of Eq. (5). Transport its fixed axis to each local chart.
        for (const auto& [edge,star] : stars) {
            auto contains = [&](int t) {
                for (int v : edge) {
                    int j=0;
                    while (j<4 && int(cells.vertex(t,j))!=v) ++j;
                    if (j==4) return false;
                }
                return true;
            };
            std::map<int,Mat> transport;
            std::queue<int> queue;
            queue.push(star.front());
            transport[star.front()] = Mat::Identity();
            Mat loop = Mat::Identity();
            while (!queue.empty()) {
                int t = queue.front();
                queue.pop();
                for (auto f : adj[t]) {
                    int u = f->other(t);
                    if (!contains(u)) continue;
                    Mat next = f->from(t)*transport[t];
                    if (transport.emplace(u,next).second) queue.push(u);
                    else if (next!=transport[u]) loop = transport[u].transpose()*next;
                }
            }
            require(transport.size()==star.size(),"Disconnected edge link");
            if (loop==Mat::Identity()) continue;
            ++result.singular_edges;
            int axis = 0;
            while (axis<3 && loop(axis,axis)!=1) ++axis;
            require(axis<3,"Singular edge has no fixed coordinate axis");
            for (const auto& [t,r] : transport)
                for (int k=0; k<3; ++k) if (r(k,axis)==0)
                    for (int v : edge) priority[dof(t,v,k)] = 2;
        }

        // Set tree gaps to zero. Each component has three translation modes.
        // Choose a snapped origin per transported axis whenever possible.
        std::vector<bool> seen(n);
        std::vector<Mat> chart(n);
        for (int root=0; root<n; ++root) if (!seen[root]) {
            std::queue<int> queue;
            queue.push(root);
            seen[root] = true;
            chart[root] = Mat::Identity();
            int anchor[3] = {12*root,12*root+1,12*root+2};
            while (!queue.empty()) {
                int t = queue.front();
                queue.pop();
                for (int i=0; i<12; ++i) {
                    int axis;
                    chart[t].row(i%3).cwiseAbs().maxCoeff(&axis);
                    if (priority[12*t+i]>priority[anchor[axis]]) anchor[axis] = 12*t+i;
                }
                for (auto f : adj[t]) {
                    int u = f->other(t);
                    if (seen[u]) continue;
                    f->tree = seen[u] = true;
                    chart[u] = f->from(t)*chart[t];
                    queue.push(u);
                }
            }
            for (int id : anchor) constraints.push_back({{id,1}});
        }
        // Keep non-tree periods explicit, including cycles around handles.
        for (const auto& [tri,f] : faces) if (f.b>=0) {
            for (int k=0; k<3; ++k) {
                int j;
                f.r.row(k).cwiseAbs().maxCoeff(&j);
                int gap = int(priority.size());
                if (!f.tree) priority.push_back(1);
                for (int v : tri) {
                    Row row{{dof(f.b/4,v,k),1},{dof(f.a/4,v,j),-f.r(k,j)}};
                    if (!f.tree) row[gap] = -1;
                    constraints.push_back(std::move(row));
                }
            }
        }

        std::vector<int> free;
        Sparse p = reduction(constraints,priority,free);
        std::vector<Triplet> entries;
        Eigen::VectorXd g(9*n);
        for (int t=0; t<n; ++t) {
            double weight = std::sqrt(tets[t].volume/volume);
            for (int k=0; k<3; ++k) for (int j=0; j<3; ++j) {
                int row = 9*t+3*k+j;
                g[row] = weight*scale*tets[t].frame(k,j);
                for (int i=0; i<4; ++i)
                    entries.emplace_back(row,12*t+3*i+k,weight*tets[t].grad(j,i));
            }
        }
        Sparse d(9*n,priority.size());
        d.setFromTriplets(entries.begin(),entries.end());
        Sparse reduced = d*p;
        Eigen::VectorXd y = fit(reduced,g);
        if (integer_grid) {
            std::vector<int> continuous;
            for (int i=0; i<y.size(); ++i) {
                if (priority[free[i]]) y[i] = std::round(y[i]);
                else continuous.push_back(i);
            }
            if (continuous.size()!=free.size() && !continuous.empty()) {
                Sparse sub(g.size(),continuous.size());
                for (int j=0; j<int(continuous.size()); ++j) {
                    sub.col(j) = reduced.col(continuous[j]);
                    y[continuous[j]] = 0;
                }
                Eigen::VectorXd z = fit(sub,g-reduced*y);
                for (int j=0; j<z.size(); ++j) y[continuous[j]] = z[j];
            }
        }
        Eigen::VectorXd x = p*y;
        auto check = [&](double v) {
            if (!std::isfinite(v) || std::abs(v)>1e-7)
                throw std::runtime_error("CubeCover constraints violated after elimination or rounding");
            result.max_constraint_error = std::max(result.max_constraint_error,std::abs(v));
        };
        for (const auto& row : constraints) {
            double residual = 0;
            for (auto [i,v] : row) residual += v*x[i];
            check(residual);
        }
        if (integer_grid)
            for (int i=0; i<x.size(); ++i) if (priority[i]) check(x[i]-std::round(x[i]));
        result.rms_error = (d*x-g).norm();
        result.min_determinant = std::numeric_limits<double>::infinity();
        for (int t=0; t<n; ++t) {
            Eigen::Map<const Eigen::Matrix<double,3,4>> uvw(x.data()+12*t);
            double det = (uvw*tets[t].grad.transpose()).determinant();
            if (!std::isfinite(det) || !std::isfinite(result.rms_error))
                throw std::runtime_error("Nonfinite CubeCover result");
            result.min_determinant = std::min(result.min_determinant,det);
            if (det<=0) ++result.flipped_or_flat;
        }
        for (int i=0; i<12*n; ++i) mesh_cc_uvw_[i] = x[i];
        return result;
    }

    CubeCover::Result CubeCover::solve_meta_mesh(const GEO::Mesh& meta) {
        require(meta.vertices.dimension()==3 && meta.cells.nb()>0,"Expected a hex meta-mesh");
        std::vector<Hex> hexes(meta.cells.nb());
        for (GEO::index_t h=0; h<meta.cells.nb(); ++h) {
            require(meta.cells.type(h)==GEO::MESH_HEX,"Meta-mesh must contain only hexes");
            for (int j=0; j<8; ++j) {
                auto v = meta.vertices.point(meta.cells.vertex(h,j));
                hexes[h][j] = Vec(v[0],v[1],v[2]);
            }
        }
        const auto& cells = mesh_.cells;
        require(cells.are_simplices() && mesh_.vertices.dimension()==3,"Expected tetrahedra");
        std::vector<int> owner(cells.nb(),-1);
        std::vector<double> frames(9*cells.nb());
        for (GEO::index_t t=0; t<cells.nb(); ++t) {
            Vec center = Vec::Zero();
            for (int j=0; j<4; ++j) {
                auto v = mesh_.vertices.point(cells.vertex(t,j));
                center += 0.25*Vec(v[0],v[1],v[2]);
            }
            Mat frame;
            for (int h=0; h<int(hexes.size()); ++h) if (sample(hexes[h],center,frame)) {
                owner[t] = h;
                Eigen::Map<Mat>(frames.data()+9*t) = frame.transpose();
                break;
            }
            require(owner[t]>=0,"No valid enclosing meta-hex at tetrahedron barycenter");
        }
        if (!matchings.empty()) return solve(frames);

        // These matchings belong only to the current meta-mesh.
        std::vector<int> generated(4*cells.nb());
        std::map<Triangle,int> first;
        for (int f=0; f<int(generated.size()); ++f) {
            Triangle tri;
            for (int j=0; j<3; ++j) tri[j] = cells.facet_vertex(f/4,f%4,j);
            std::sort(tri.begin(),tri.end());
            auto [it,inserted] = first.emplace(tri,f);
            if (inserted) continue;
            int g = it->second, a = g/4, b = f/4;
            if (owner[a]==owner[b]) continue;
            int id = meta_rotation(meta,owner[a],owner[b],
                Eigen::Map<const Mat>(frames.data()+9*a).transpose(),
                Eigen::Map<const Mat>(frames.data()+9*b).transpose());
            generated[g] = id;
            for (int j=0; j<24; ++j)
                if (rotation(j)==rotation(id).transpose()) generated[f] = j;
        }
        return solve_impl(frames, generated);
    }

} // namespace geolio
