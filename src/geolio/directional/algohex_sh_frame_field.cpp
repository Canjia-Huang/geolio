#include "algohex_sh_frame_field.h"
#include "spherical_harmonics.h"
#include <geolio/common/log.h>
#include <Eigen/Cholesky>
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace geolio
{
    namespace
    {
        /**
         * @brief Directional constraint after eliminating both free Fourier coefficients.
         */
        struct Alignment {
            GEO::index_t vertex;
            sh4::Coefficients center;
            Eigen::Matrix<double, 9, 2> basis;

            /**
             * @brief Two frames separated by pi/8 span the cos(4t), sin(4t) plane about n.
             */
            Alignment(GEO::index_t v, const Eigen::Vector3d& n)
                : vertex(v), center(std::sqrt(7. / 12.) * sh4::zonal(n)) {
                const Eigen::Matrix3d rotation =
                    Eigen::Quaterniond::FromTwoVectors(Eigen::Vector3d::UnitZ(), n).toRotationMatrix();
                for (int i = 0; i < 2; ++i) {
                    const Eigen::AngleAxisd twist(i * std::numbers::pi / 8., n);
                    basis.col(i) = (sh4::frame(twist * rotation) / std::sqrt(12.) - center).normalized();
                }
            }
        };

        /**
         * @brief Extract the unique primal graph and directions from untagged tetrahedra.
         */
        struct VertexGraph {
            std::vector<std::pair<GEO::index_t, GEO::index_t>> edges;
            std::vector<Alignment> constraints;
            std::vector<double> degree;

            /**
             * @brief Compute consistently oriented boundary normals and sharp edge tangents.
             */
            VertexGraph(const GEO::Mesh& mesh, double angle) : degree(mesh.vertices.nb()) {
                if (!mesh.cells.are_simplices() || mesh.vertices.dimension() < 3)
                    LOG::Fail(std::invalid_argument("Expected a 3D tetrahedral mesh"));
                const auto point = [&](GEO::index_t v) -> Eigen::Vector3d {
                    if (v >= mesh.vertices.nb())
                        LOG::Fail(std::invalid_argument("Invalid vertex index"));
                    if (mesh.vertices.single_precision())
                        return Eigen::Map<const Eigen::Vector3f>(mesh.vertices.single_precision_point_ptr(v))
                            .cast<double>();
                    return Eigen::Map<const Eigen::Vector3d>(mesh.vertices.point_ptr(v));
                };
                struct BoundaryEdge {
                    Eigen::Vector3d first_normal;
                    bool sharp = false;
                };
                std::map<std::pair<GEO::index_t, GEO::index_t>, BoundaryEdge> boundary_edges;
                std::vector<std::vector<Eigen::Vector3d>> normals(degree.size()), tangents(degree.size());
                const double threshold = std::cos(angle * std::numbers::pi / 180.);
                for (const GEO::index_t c : mesh.cells) {
                    Eigen::Matrix3d sides;
                    for (int i = 0; i < 3; ++i)
                        sides.col(i) = point(mesh.cells.vertex(c, i + 1)) - point(mesh.cells.vertex(c, 0));
                    const double scale = sides.cwiseAbs().maxCoeff();
                    if (!sides.allFinite() || scale == 0 || std::abs((sides / scale).determinant()) < 1e-14)
                        LOG::Fail(std::invalid_argument("Invalid tetrahedron"));
                    for (GEO::index_t i = 0; i < 4; ++i) {
                        for (GEO::index_t j = 0; j < i; ++j)
                            edges.push_back(std::minmax(mesh.cells.vertex(c, i), mesh.cells.vertex(c, j)));
                        std::array<GEO::index_t, 3> face;
                        for (GEO::index_t j = 0; j < 3; ++j)
                            face[j] = mesh.cells.tet_facet_vertex(c, i, j);
                        const auto other = mesh.cells.tet_adjacent(c, i);
                        if (other != GEO::NO_CELL) {
                            if (other >= mesh.cells.nb() || other == c)
                                LOG::Fail(std::invalid_argument("Invalid adjacent cell"));
                            const auto opposite = mesh.cells.find_tet_facet(other, face[2], face[1], face[0]);
                            if (opposite == GEO::NO_FACET || mesh.cells.tet_adjacent(other, opposite) != c)
                                LOG::Fail(std::invalid_argument("Inconsistent adjacency"));
                            continue;
                        }
                        const Eigen::Vector3d normal = ((point(face[1]) - point(face[0])) / scale)
                            .cross((point(face[2]) - point(face[0])) / scale).normalized();
                        for (int j = 0; j < 3; ++j) {
                            const auto v = face[j], w = face[(j + 1) % 3];
                            normals[v].push_back(normal);
                            const auto [it, fresh] =
                                boundary_edges.try_emplace(std::minmax(v, w), BoundaryEdge{normal});
                            if (!fresh && it->second.first_normal.dot(normal) < threshold) {
                                it->second.sharp = true;
                                const Eigen::Vector3d direction = ((point(w) - point(v)) / scale).normalized();
                                tangents[v].push_back(direction);
                                tangents[w].push_back(-direction);
                            }
                        }
                    }
                }
                std::sort(edges.begin(), edges.end());
                edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
                // TODO: Implement AlgoHex split_for_dof on a temporary mesh and map
                // vertex and cell outputs back to the original mesh ordering.
                // With automatic tagging, all boundary faces are feature faces.
                bool needs_split = false;
                for (const auto& [v, w] : edges) {
                    ++degree[v];
                    ++degree[w];
                    if (needs_split || normals[v].empty() || normals[w].empty())
                        continue;
                    // An interior chord of the boundary, or a smooth boundary edge
                    // joining two vertices that both lie on sharp features.
                    const auto edge = boundary_edges.find({v, w});
                    needs_split = edge == boundary_edges.end() ||
                        (!edge->second.sharp && !tangents[v].empty() && !tangents[w].empty());
                }

                // Check the remaining face candidates on the original topology.
                for (const GEO::index_t c : mesh.cells) {
                    if (needs_split)
                        break;
                    for (GEO::index_t i = 0; i < 4 && !needs_split; ++i) {
                        const auto other = mesh.cells.tet_adjacent(c, i);
                        if (other != GEO::NO_CELL && other < c)
                            continue;
                        const auto a = mesh.cells.tet_facet_vertex(c, i, 0);
                        const auto b = mesh.cells.tet_facet_vertex(c, i, 1);
                        const auto d = mesh.cells.tet_facet_vertex(c, i, 2);
                        if (other != GEO::NO_CELL) {
                            needs_split = !normals[a].empty() && !normals[b].empty() && !normals[d].empty();
                        } else {
                            const int sharp_edges = boundary_edges.at(std::minmax(a, b)).sharp +
                                                    boundary_edges.at(std::minmax(b, d)).sharp +
                                                    boundary_edges.at(std::minmax(d, a)).sharp;
                            needs_split = sharp_edges >= 2;
                        }
                    }
                }
                if (needs_split) {
                    static const LOG::Category category{"algohex_sh_frame_field"};
                    LOG::WARN(category,
                              "AlgoHexSHFrameField detected a split_for_dof candidate. Continuing without "
                              "refinement may leave too few constraints for feature alignment. Components "
                              "without direction constraints default to the identity frame.");
                }

                for (const GEO::index_t v : mesh.vertices) {
                    const auto& directions = tangents[v];
                    if (directions.size() == 1) {
                        constraints.emplace_back(v, directions.front());
                    } else if (directions.size() == 2) {
                        const Eigen::Vector3d axis = directions[0] - directions[1];
                        if (axis.norm() > 1e-12)
                            constraints.emplace_back(v, axis.normalized());
                    } else if (directions.empty() && !normals[v].empty()) {
                        Eigen::Vector3d sum = Eigen::Vector3d::Zero();
                        for (const auto& normal : normals[v]) {
                            const double dot = normals[v].front().dot(normal);
                            if (std::abs(dot) < std::cos(70. * std::numbers::pi / 180.)) {
                                sum.setZero();
                                break;
                            }
                            sum += dot < 0 ? -normal : normal;
                        }
                        if (sum.norm() > 0)
                            constraints.emplace_back(v, sum.normalized());
                    }
                }
            }
        };

        /**
         * @brief Solve reduced normal equations by block-Jacobi preconditioned CG.
         * Elimination is local, so off-diagonal blocks are just -I on mesh edges.
         */
        void solve(const VertexGraph& graph, double weight, bool linearize,
                   Eigen::Matrix<double, 9, Eigen::Dynamic>& field) {
            const Eigen::Index count = field.cols();
            std::vector<Eigen::Matrix<double, 9, 9>> diagonal(count), inverse(count);
            Eigen::Matrix<double, 9, Eigen::Dynamic> residual(9, count), direction(9, count), work(9, count);
            residual.setZero();
            for (Eigen::Index i = 0; i < count; ++i) {
                diagonal[i].setIdentity();
                diagonal[i] *= std::max(1., graph.degree[i]);
                if (linearize) {
                    const auto tangent = sh4::rotation_jacobian(field.col(i));
                    // J^T J = (20/3) I for a unit octahedral harmonic. Eliminate the
                    // three incremental angles from ||x - q - J delta||^2.
                    diagonal[i].diagonal().array() += weight;
                    diagonal[i].noalias() -= (.15 * weight) * tangent * tangent.transpose();
                    residual.col(i) = weight * field.col(i);
                }
            }
            for (const auto& constraint : graph.constraints) {
                const auto v = constraint.vertex;
                diagonal[v].diagonal().array() += weight;
                diagonal[v].noalias() -= weight * constraint.basis * constraint.basis.transpose();
                residual.col(v) += weight * constraint.center;
            }
            const auto multiply = [&](const Eigen::Matrix<double, 9, Eigen::Dynamic>& x) {
                for (Eigen::Index i = 0; i < count; ++i)
                    work.col(i).noalias() = diagonal[i] * x.col(i);
                for (const auto& [v, w] : graph.edges) {
                    work.col(v) -= x.col(w);
                    work.col(w) -= x.col(v);
                }
            };
            for (Eigen::Index i = 0; i < count; ++i) {
                const auto factor = diagonal[i].llt();
                if (factor.info() != Eigen::Success)
                    LOG::Fail(std::runtime_error("Singular vertex block"));
                inverse[i] = factor.solve(Eigen::Matrix<double, 9, 9>::Identity());
            }
            if (!linearize)
                field.setZero();
            multiply(field);
            residual -= work;
            const double tolerance = residual.squaredNorm() * 1e-18;
            double previous = 0.;
            for (int iteration = 0; iteration < 2000; ++iteration) {
                if (!residual.allFinite() || !field.allFinite())
                    LOG::Fail(std::runtime_error("Nonfinite vertex field iterate"));
                if (residual.squaredNorm() <= tolerance)
                    return;
                for (Eigen::Index i = 0; i < count; ++i)
                    work.col(i).noalias() = inverse[i] * residual.col(i);
                const double product = residual.cwiseProduct(work).sum();
                if (iteration == 0)
                    direction = work;
                else
                    direction = work + (product / previous) * direction;
                multiply(direction);
                const double denominator = direction.cwiseProduct(work).sum();
                if (!(denominator > 0.))
                    LOG::Fail(std::runtime_error("Vertex field CG breakdown"));
                field += (product / denominator) * direction;
                residual -= (product / denominator) * work;
                previous = product;
            }
            LOG::Fail(std::runtime_error("Vertex field CG did not converge"));
        }

        /**
         * @brief Project after every solve and monitor the projected graph energy.
         */
        Eigen::Matrix<double, 9, Eigen::Dynamic> optimize(const GEO::Mesh& mesh,
                                                          const AlgoHexSHFrameField& settings) {
            const double weight = settings.penalty * settings.penalty;
            if (!(settings.penalty > 0 && weight > 0 && std::isfinite(weight) &&
                  settings.dihedral_angle >= 0 && settings.dihedral_angle <= 180))
                LOG::Fail(std::invalid_argument("Invalid AlgoHex field settings"));
            const VertexGraph graph(mesh, settings.dihedral_angle);
            Eigen::Matrix<double, 9, Eigen::Dynamic> field(9, mesh.vertices.nb());
            double previous = 0.;
            for (GEO::index_t iteration = 0; ; ++iteration) {
                solve(graph, weight, iteration != 0, field);
                for (auto column : field.colwise())
                    column = sh4::frame(sh4::project(column)) / std::sqrt(12.);
                double energy = 0.;
                for (const auto& [v, w] : graph.edges)
                    energy += (field.col(v) - field.col(w)).squaredNorm();
                if (iteration == settings.max_iterations || energy < 1e-7 ||
                    (iteration && previous - energy < 1e-5 * previous))
                    return field;
                previous = energy;
            }
        }
    }

    void AlgoHexSHFrameField::compute_vertices(double* coefficients) const {
        if (!mesh_.vertices.nb())
            return;
        if (!coefficients)
            LOG::Fail(std::invalid_argument("Missing vertex SH output"));
        Eigen::Map<Eigen::Matrix<double, 9, Eigen::Dynamic>> output(coefficients, 9, mesh_.vertices.nb());
        output = optimize(mesh_, *this);
    }

    void AlgoHexSHFrameField::compute(double* coefficients) const {
        if (!has_cell_output(coefficients))
            return;
        const auto field = optimize(mesh_, *this);
        for (const GEO::index_t c : mesh_.cells) {
            sh4::Coefficients sum = sh4::Coefficients::Zero();
            for (GEO::index_t i = 0; i < 4; ++i)
                sum += field.col(mesh_.cells.vertex(c, i));
            Eigen::Map<sh4::Coefficients> output(coefficients + 9ull * c);
            output = sh4::frame(sh4::project(sum));
        }
    }
}
