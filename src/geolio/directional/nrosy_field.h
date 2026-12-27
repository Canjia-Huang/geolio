// This file is part of libigl, a simple c++ geometry processing library.
//
// Copyright (C) 2014 Daniele Panozzo <daniele.panozzo@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public License
// v. 2.0. If a copy of the MPL was not distributed with this file, You can
// obtain one at http://mozilla.org/MPL/2.0/.
#pragma once

#include <geolio/mesh/triangle_surface.h>
#include <Eigen/Sparse>
#include <vector>
#include <memory>

namespace geolio
{
    /**
     * @brief Interpolate an N-fold symmetric tangent field with integer edge jumps.
     * David Bommes, Henrik Zimmer and Leif Kobbelt, "Mixed-Integer Quadrangulation",
     * ACM Transactions on Graphics 28(3), 2009, Article 77.
     * https://doi.org/10.1145/1531326.1531383
     * Uses the edge energy and spanning forest reduction of the field stage.
     * Adapted from libigl copyleft/comiso/nrosy (pre-75d60e40 version imported
     * in Geolio 9a26988). Fixed jumps use the selected degree instead of four.
     * The mesh must remain alive and unchanged. Constrain at least
     * one face per connected component. Repeated constraints use the last value.
     */
    class NRosyField {
    public:
        enum class Solver {
            SimplicialLDLT,
            gurobi_rounding,
            cplex_rounding,
            no_rounding,
            direct_rounding,
            multiple_rounding,
            iterative
        };

        /// Borrow a nonempty oriented double-precision 2D or 3D triangle mesh.
        /// Adjacency is optional. Empty or invalid input throws std::invalid_argument.
        explicit NRosyField(const GEO::Mesh& mesh);

        /// Reuse a validated cache. It must outlive the solver.
        explicit NRosyField(const TriangleSurface& surface);
        NRosyField(TriangleSurface&&) = delete;

        /// Positive rotational symmetry order. Four gives a cross field.
        int degree = 4;
        /// CoMISo multiple rounding by default.
        Solver solver = Solver::multiple_rounding;

        /// Number of doubles in the per-facet representative buffer.
        [[nodiscard]] std::size_t value_count() const {
            return std::size_t{3} * surface.face_count;
        }

        /**
         * @brief Solve once using degree and solver. Neither buffer is retained.
         * @param[out] directions Required value_count() doubles, unit XYZ per facet.
         * @param[out] indices Optional separate buffer of mesh.vertices.nb() doubles,
         * signed turns in vertex order, zero on the boundary.
         * @throws std::invalid_argument For null output or invalid settings or constraints.
         * @throws std::runtime_error For numerical failures. Outputs remain unchanged.
         */
        void compute(double* directions, double* indices = nullptr);

        /// Required doubles for compute_frames(). Reject nonpositive degree or size overflow.
        [[nodiscard]] std::size_t frame_value_count() const;

        /// Write all degree unit XYZ directions per facet into frame_value_count()
        /// caller-owned doubles. Start at the representative and rotate positively
        /// about the oriented normal in steps of 2 pi / degree. Same errors as compute().
        void compute_frames(double* frames);

        /// Set one hard direction on the first face of every connected component,
        /// along its first edge rotated about the face normal by angle radians.
        void anchor_components(double angle = 0.0);

        /// Constrain a face to the tangent projection of a finite XYZ direction.
        void set_hard_constraint(int face, const Eigen::Vector3d& direction);

        /// Set a soft alignment weight in [0,1]. Zero disables this constraint.
        void set_soft_constraint(int face, double weight, const Eigen::Vector3d& direction);

        /// Relative soft energy weight in [0,1], default 0.5. With positive
        /// soft weights and alpha = 1 every face must have a direction.
        void set_soft_alpha(double alpha);

        /// Clear both kinds of constraints.
        void reset_constraints();

        /// Matrix interface for callers such as MIQ. Use the configured settings.
        [[nodiscard]] Eigen::MatrixXd compute() {
            return compute(degree, nullptr, solver);
        }

        /// Return one unit XYZ representative per face. Optional signed vertex
        /// indices are in turns and zero on the boundary. Invalid input throws
        /// std::invalid_argument and numerical failures throw std::runtime_error.
        [[nodiscard]] Eigen::MatrixXd compute(
            int degree,
            Eigen::VectorXd* indices = nullptr,
            Solver solver = Solver::multiple_rounding);

    private:
        /// Initialize common reference frames for either ownership mode.
        void initialize();

        /// Solve into per-facet angles and optionally compute vertex indices.
        void solve(int degree, Eigen::VectorXd* indices, Solver solver_type);

        /// Fix jumps on a spanning forest rooted at constrained faces.
        void reduce_space(int degree);

        /// Assemble the normal equations for free angles and jumps.
        void assemble(int degree);

        /// Solve the reduced mixed system, including the all-fixed case.
        void solve_reduced(int degree, Solver solver_type);

        /// Solve the continuous relaxation.
        void solve_continuous();

        /// Solve with CoMISo rounding.
        void solve_integer(Solver solver_type);

        /// Freeze the rounded jump values.
        void fix_jumps();

        /// Project a direction into the local basis and return its angle in radians.
        double local_angle(int fid, const Eigen::Vector3d& v);

        /// Lift a local angle in radians to XYZ.
        Eigen::Vector3d direction(int fid, double a);

        /// Compute the signed angle defect per vertex.
        Eigen::VectorXd angle_defect() const;

        // Temporary variable for the field
        Eigen::VectorXd angles;

        // Hard constraints
        Eigen::VectorXd hard;
        std::vector<bool> hard_fixed;

        // Soft constraints
        Eigen::VectorXd soft;
        Eigen::VectorXd soft_weights;
        double soft_alpha = 0.5;

        // Jumps
        Eigen::VectorXi jumps;
        std::vector<bool> jump_fixed;

        std::unique_ptr<TriangleSurface> owned_surface;
        const TriangleSurface& surface;
        std::vector<bool> boundary;
        Eigen::VectorXd transport_angles;

        /// Unfold adjacent triangles to compare their first edges.
        void compute_transport();
        /// Signed index from angle defects and rounded jumps.
        Eigen::VectorXd singularities(int degree) const;
        // Reference frame per triangle
        std::vector<Eigen::Matrix<double, 2, 3>> bases;

        // Free variables and normal equations
        Eigen::SparseMatrix<double> A;
        Eigen::VectorXd b;
        Eigen::VectorXi angle_variable;
        Eigen::VectorXi jump_variable;
    };
}
