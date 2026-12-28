#pragma once

#include "miq.h"
#include "cross_field_matching.h"
#include <gmm/gmm.h>

namespace geolio::miq
{
    namespace detail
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

            /// Reuse the same homogeneous constraints for a continuous fit,
            /// a projected descent direction or an integer refit to a target.
            [[nodiscard]] Eigen::VectorXd quadratic(
                bool round,
                const Eigen::VectorXd* force = nullptr,
                const Eigen::VectorXd* target = nullptr) const;

            /// Extract one UV row per cut vertex from a full solution.
            [[nodiscard]] Eigen::MatrixXd coordinates(const Eigen::VectorXd& solution) const;

            /// Prepare equalities once. The optimized variant resolves boundary conflicts.
            void prepare_constraints(bool resolve_conflicts);
            /// Increase weights using the dual Laplacian if inversions remain.
            bool stiffen(const Eigen::MatrixXd& uv);

            const GEO::Mesh& mesh;
            const CrossFieldMatching& field;
            const Eigen::MatrixXi& cut_faces;
            const int cut_count;
            const double scale;
            std::vector<TriangleGradient> gradients;
            /// Return the number of nonpositive UV areas, rejecting nonfinite results.
            [[nodiscard]] GEO::index_t defects(const Eigen::MatrixXd& uv) const;

            [[nodiscard]] bool needs_rounding() const {
                return !integer_variables.empty();
            }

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
            void assemble(
                gmm::col_matrix<gmm::wsvector<double>>& matrix,
                Eigen::Ref<Eigen::VectorXd> rhs,
                bool fit_field) const;
            /// Pin the origin and select integer coordinates on the cut mesh.
            void prepare_vertices(bool snap_singular);
            /// Select the transverse UV coordinate of each constrained edge.
            void prepare_edges(bool grid_map, bool resolve_conflicts);
            /// Add seam, gauge and feature equations to the augmented CoMISo matrix.
            void constrain(gmm::row_matrix<gmm::wsvector<double>>& constraints) const;
            /// Return the first incident cut copy in original corner order.
            int first_copy(GEO::index_t vertex) const;
            /// Measure the signed singular value distortion of one triangle.
            double distortion(int face, const Eigen::MatrixXd& uv) const;
            /// Check the signed UV area.
            bool flipped(int face, const Eigen::MatrixXd& uv) const;

            const MixedIntegerQuadrangulation& settings;
            std::vector<int> integer_variables;
            int translations = 0;
            int fixed = 0;
            std::vector<std::array<int, 2>> equal_coordinates;
            std::vector<SeamInfo> seams;
            Eigen::VectorXi first_cut_vertex;
            Eigen::VectorXd weights;
        };
    }
}
