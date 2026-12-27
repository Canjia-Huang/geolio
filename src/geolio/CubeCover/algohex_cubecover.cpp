#include "algohex_cubecover.h"
#include "cubecover_problem.h"
#include <geolio/common/log.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace geolio {
    namespace {
        /// Jacobian from four consecutive corner triples, one column per corner.
        [[nodiscard]] Eigen::Matrix3d jacobian(const Eigen::VectorXd& x, const GEO::index_t t,
                                               const Eigen::Matrix<double,3,4>& grad) {
            return Eigen::Map<const Eigen::Matrix<double,3,4>>(x.data()+12*t)*grad.transpose();
        }

        /// Regularized symmetric Dirichlet energy and derivative in dimensionless J.
        /// ||cof J||² is the second elementary invariant of J^T J, hence its
        /// derivative is 2 (||J||² J - J J^T J). The shift is fixed during line search.
        [[nodiscard]] double distortion(const Eigen::Matrix3d& j, const double epsilon,
                                        Eigen::Matrix3d* const derivative) {
            const double d = j.determinant()+epsilon;
            if (!(d>0)) return std::numeric_limits<double>::infinity();
            Eigen::Matrix3d cofactor;
            for (int k=0; k<3; ++k) cofactor.col(k) = j.col((k+1)%3).cross(j.col((k+2)%3));
            const double inverse_norm = (cofactor/d).squaredNorm();
            if (derivative)
                *derivative = 2*(j+(j.squaredNorm()*j-j*j.transpose()*j)/(d*d)-inverse_norm/d*cofactor);
            return j.squaredNorm()+inverse_norm-6;
        }

        /// Sum of interior dihedral angles around an edge, in quarter turns.
        /// Ignore links with invalid incident cells, which are counted separately.
        [[nodiscard]] double angle_sum(const GEO::Mesh& mesh, const Eigen::VectorXd& x,
            const std::array<GEO::index_t,2>& edge, const std::vector<GEO::index_t>& star,
            const std::vector<bool>& invalid) {
            double angle = 0;
            for (const auto t : star) {
                if (invalid[t]) return -1;
                Eigen::Matrix<double,3,4> p;
                int other = 2;
                for (GEO::index_t i=0; i<4; ++i) {
                    const auto v = mesh.cells.vertex(t,i);
                    p.col(v==edge[0] ? 0 : v==edge[1] ? 1 : other++) = x.segment<3>(12*t+3*i);
                }
                const Eigen::Vector3d axis = (p.col(1)-p.col(0)).normalized();
                const Eigen::Vector3d a = axis.cross(p.col(2)-p.col(0));
                const Eigen::Vector3d b = axis.cross(p.col(3)-p.col(0));
                angle += std::atan2(a.cross(b).norm(),a.dot(b));
            }
            return angle*2/std::numbers::pi;
        }
    }

    AlgoHexCubeCover::AlgoHexCubeCover(const GEO::Mesh& mesh, GEO::Attribute<GEO::vec3>& mesh_cc_uvw)
        : CubeCover(mesh,mesh_cc_uvw) {
        mode = Mode::Seamless;
    }

    void AlgoHexCubeCover::fit(const Problem& problem, const std::span<double> result) const {
        if (!quantization_paths.empty()) {
            // TODO(QGP3D): transport each endpoint backwards through crossed facets
            // and add selected integer offsets to an affine reduction x=P*y+x0.
            LOG::Fail(std::logic_error("AlgoHexCubeCover QGP3D path constraints are not implemented"));
        }
        if (target_hex_cells==0 || !max_stiffening_iters ||
            !std::isfinite(stiffening_weight) || stiffening_weight<1)
            LOG::Fail(std::invalid_argument("Invalid AlgoHex sizing or stiffening settings"));

        std::map<std::array<GEO::index_t,2>,GEO::index_t> targets;
        for (const auto& [a,b,valence] : edge_valences) {
            const std::array<GEO::index_t,2> edge{std::min(a,b),std::max(a,b)};
            if (!valence || !problem.stars.contains(edge) || !targets.emplace(edge,valence).second)
                LOG::Fail(std::invalid_argument("Invalid or duplicate AlgoHex edge valence"));
        }
        // TODO: obtain signed valences for all singular links from the field generator.
        if (problem.singular_edges && edge_valences.empty())
            LOG::WARN("No singular valences supplied. Only regular interior edge angles will be checked.");
        for (const auto& edge : problem.regular_interior_edges) targets.try_emplace(edge,4);

        const auto& projection = problem.projection;
        const auto& tets = problem.tets;
        const GEO::index_t n = mesh_.cells.nb();
        double frame_volume = 0;
        for (const auto& tet : tets) frame_volume += tet.volume*tet.frame.determinant();
        const double h = target_hex_cells ? std::cbrt(frame_volume / *target_hex_cells) : 1/scale;
        const double length = h*std::cbrt(problem.volume/frame_volume);
        if (!std::isfinite(h) || !std::isfinite(length) || h<=0 || length<=0)
            LOG::Fail(std::invalid_argument("Invalid AlgoHex physical frame scale"));

        // Parametrization3D::parametrize_complete compares defect pairs lexicographically.
        const auto defects = [&](const Eigen::VectorXd& x) {
            std::pair<GEO::index_t,GEO::index_t> counts{};
            std::vector<bool> invalid(n);
            for (GEO::index_t t=0; t<n; ++t) {
                const double d = jacobian(x,t,tets[t].grad).determinant();
                if (!std::isfinite(d)) LOG::Fail(std::runtime_error("Nonfinite AlgoHex Jacobian"));
                invalid[t] = d<=0;
                if (invalid[t]) ++counts.first;
            }
            for (const auto& [edge,expected] : targets) {
                const double v = angle_sum(mesh_,x,edge,problem.stars.at(edge),invalid);
                if (!std::isfinite(v)) LOG::Fail(std::runtime_error("Nonfinite AlgoHex dihedral angle"));
                if (v>=0 && std::abs(v-expected)>0.1) ++counts.second;
            }
            return counts;
        };

        // FrameFittingElement3D at alpha=1. Input rows are gradients G, so the
        // physical frame has columns F=h*G^{-1}. Minimize sum V ||J F-I||².
        std::vector<Eigen::Triplet<double>> entries;
        Eigen::VectorXd target = Eigen::VectorXd::Zero(9*n);
        for (GEO::index_t t=0; t<n; ++t) {
            const auto& tet = tets[t];
            const double weight = std::sqrt(tet.volume/problem.volume);
            const Eigen::Matrix<double,3,4> basis = weight*h*tet.frame.inverse().transpose()*tet.grad;
            if (!basis.allFinite()) LOG::Fail(std::invalid_argument("Invalid AlgoHex physical frame"));
            for (GEO::index_t k=0; k<3; ++k) {
                target[9*t+4*k] = weight;
                for (GEO::index_t j=0; j<3; ++j)
                    for (GEO::index_t i=0; i<4; ++i)
                        entries.emplace_back(9*t+3*k+j,12*t+3*i+k,basis(j,i));
            }
        }
        Eigen::SparseMatrix<double> full(9*n,projection.rows());
        full.setFromTriplets(entries.begin(),entries.end());
        const Eigen::SparseMatrix<double> matrix = full*projection;
        Eigen::VectorXd best = Problem::minimize(matrix,target);
        Eigen::VectorXd x = projection*best;
        auto quality = defects(x);
        if (quality.first && max_stiffening_iters>1 && stiffening_weight>1) {
            Eigen::VectorXd weights = Eigen::VectorXd::Ones(9*n);
            for (GEO::index_t pass=1; pass<max_stiffening_iters && quality.first; ++pass) {
                for (GEO::index_t t=0; t<n; ++t)
                    if (jacobian(x,t,tets[t].grad).determinant()<=0)
                        weights.segment<9>(9*t) *= std::sqrt(stiffening_weight);
                if (!weights.allFinite()) LOG::Fail(std::runtime_error("AlgoHex stiffening overflow"));
                const Eigen::VectorXd y = Problem::minimize(weights.asDiagonal()*matrix,weights.cwiseProduct(target));
                x = projection*y;
                const auto current = defects(x);
                if (current<quality) {
                    best = y;
                    quality = current;
                }
            }
        }

        // Work entirely in the null space, keeping all transition/feature equalities.
        // Use sparse preconditioned descent instead of upstream TinyAD projected Newton.
        if ((quality.first || quality.second) && repair_iterations && best.size()) {
            Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> metric(matrix.transpose()*matrix);
            if (metric.info()!=Eigen::Success || metric.vectorD().minCoeff()<=0)
                LOG::Fail(std::runtime_error("AlgoHex repair preconditioner failed"));
            Eigen::VectorXd y = best;
            std::vector<double> epsilon(n);
            const auto energy = [&](const Eigen::VectorXd& coordinates, Eigen::VectorXd* gradient) {
                double sum = 0;
                for (GEO::index_t t=0; t<n; ++t) {
                    const auto& tet = tets[t];
                    const double weight = tet.volume/problem.volume;
                    const Eigen::Matrix3d j = length*jacobian(coordinates,t,tet.grad);
                    Eigen::Matrix3d derivative;
                    const double value = distortion(j,epsilon[t],gradient ? &derivative : nullptr);
                    if (!std::isfinite(value)) return std::numeric_limits<double>::infinity();
                    sum += weight*value;
                    if (gradient)
                        Eigen::Map<Eigen::Matrix<double,3,4>>(gradient->data()+12*t) =
                            weight*length*derivative*tet.grad;
                }
                return sum;
            };
            x = projection*y;
            for (int pass=0; pass<3; ++pass) {
                for (GEO::index_t t=0; t<n; ++t) {
                    const double d = (length*jacobian(x,t,tets[t].grad)).determinant();
                    epsilon[t] = d>0 ? 0 : (pass==0 ? 0.001 : 0.01)-d;
                }
                Eigen::VectorXd gradient = Eigen::VectorXd::Zero(projection.rows());
                for (GEO::index_t step=0; step<repair_iterations; ++step) {
                    const double value = energy(x,&gradient);
                    if (!std::isfinite(value)) break;
                    const Eigen::VectorXd reduced_gradient = projection.transpose()*gradient;
                    const Eigen::VectorXd direction = metric.solve(reduced_gradient);
                    const double descent = reduced_gradient.dot(direction);
                    if (metric.info()!=Eigen::Success || !std::isfinite(descent))
                        LOG::Fail(std::runtime_error("AlgoHex repair direction failed"));
                    if (descent<=1e-20) break;
                    const Eigen::VectorXd delta = projection*direction;
                    double alpha = 1;
                    while (alpha>1e-24 && !(energy(x-alpha*delta,nullptr)<=value-1e-4*alpha*descent))
                        alpha *= 0.5;
                    if (alpha<=1e-24) break;
                    y -= alpha*direction;
                    x = projection*y;
                    const auto current = defects(x);
                    if (current<quality) {
                        best = y;
                        quality = current;
                    }
                    if (!quality.first && !quality.second) break;
                }
                if (!quality.first) break;
            }
        }

        if (!problem.integers.empty()) {
            LOG::WARN("AlgoHexCubeCover uses direct integer fitting without QGP3D. Check the resulting grid.");
            // Refit around the best continuous candidate, including any repair.
            problem.solve_quadratic(matrix,matrix*best,integer_solver,best);
            quality = defects(projection*best);
        }
        if (quality.first || quality.second)
            LOG::WARN("AlgoHexCubeCover retained {} invalid cells and {} inconsistent edge valences.",
                      quality.first,quality.second);
        Eigen::Map<Eigen::VectorXd>(result.data(),projection.rows()) = projection*best;
    }
}
