// This file is part of libigl, a simple c++ geometry processing library.
//
// Copyright (C) 2014 Daniele Panozzo <daniele.panozzo@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public License
// v. 2.0. If a copy of the MPL was not distributed with this file, You can
// obtain one at http://mozilla.org/MPL/2.0/.
#pragma once

#include "details/surface.h"
#include <Eigen/Sparse>
#include <vector>

namespace geolio
{
    /**
     * @brief Interpolate an N-fold symmetric tangent field with integer edge jumps.
     * David Bommes, Henrik Zimmer and Leif Kobbelt, "Mixed-Integer Quadrangulation",
     * ACM Transactions on Graphics 28(3), 2009, Article 77.
     * https://doi.org/10.1145/1531326.1531383
     * Uses the edge energy and spanning forest reduction of the field stage.
     * The borrowed surface must remain alive and unchanged. Constrain at least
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

        /// Build tangent bases and edge transport angles without solving.
        explicit NRosyField(const miq::Surface& surface);
        NRosyField(miq::Surface&&) = delete;

        /// Constrain a face to the tangent projection of a finite XYZ direction.
        void set_hard_constraint(int face, const Eigen::Vector3d& direction);

        /// Set a soft alignment weight in [0,1]. Zero disables this constraint.
        void set_soft_constraint(int face, double weight, const Eigen::Vector3d& direction);

        /// Relative soft energy weight in [0,1], default 0.5. With positive
        /// soft weights and alpha = 1 every face must have a direction.
        void set_soft_alpha(double alpha);

        /// Clear both kinds of constraints.
        void reset_constraints();

        /// Return one unit XYZ representative per face. Optional signed vertex
        /// indices are in turns and zero on the boundary. Invalid input throws
        /// std::invalid_argument and numerical failures throw std::runtime_error.
        [[nodiscard]] Eigen::MatrixXd compute(
            int degree = 4,
            Eigen::VectorXd* indices = nullptr,
            Solver solver = Solver::multiple_rounding);

    private:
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

        const miq::Surface& surface;
        const Eigen::MatrixXd& normals;
        const Eigen::MatrixXi& endpoints;
        const Eigen::MatrixXi& face_edges;
        const Eigen::MatrixXi& edge_faces;
        const Eigen::MatrixXi& adjacent;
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
