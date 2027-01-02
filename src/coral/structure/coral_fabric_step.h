/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

This file is part of REEF3D.

REEF3D is free software; you can redistribute it and/or modify it
under the terms of the GNU General Public License as published by
the Free Software Foundation; either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT
ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License
for more details.

You should have received a copy of the GNU General Public License
along with this program; if not, see <http://www.gnu.org/licenses/>.
--------------------------------------------------------------------
Architect: Hans Bihs
--------------------------------------------------------------------*/

#ifndef CORAL_FABRIC_STEP_H_
#define CORAL_FABRIC_STEP_H_

#include"coral/core/coral_block_lu.h"
#include<Eigen/Dense>
#include<Eigen/Sparse>
#include<vector>

// One backward-Euler step of a tension-only spring network (fabric of light nodes in water, coral_membrane).
//
// Unknowns: the velocities v at the end of the step, three per free node (group); the nodes end at x = x_b + h v.
// Everything that is linear in v is given by the caller as A0 v = b0 (mass, Robin matrix, dampers, bending hinges, collar).
// The springs carry k (L - L0) in tension and a small part of it in compression, a floor pushes a node back that goes
// below it. The step solves
//     g(v) = b0 - A0 v + h f(x_b + h v) = 0 ,
// the minimum of  1/2 v.A0 v - b0.v + E(x_b + h v).
//
// One linear solve about x_b (the linearised backward Euler) is not enough for fabric. An edge that is slack at x_b has no
// stiffness in it, so nothing stops its node in this step: a light node overshot the length of its edges by up to a
// quarter in a single step of a bag in waves and came back in the next one, a peak of 500 kN/m in the tension that no
// fabric ever carried. Here Newton's method with a line search goes on to the solution (E is convex but for the few per
// cent of stiffness in compression, whose negative part the matrix leaves out: every step goes downhill).
// The factors of the matrix are used again and again: conjugate gradients with them in front solve for the present stiffness,
// new ones are made when that takes more than a few iterations.
//
// No MPI, no REEF3D. The ranks call with identical data and get identical results.

class coral_fabric_step
{
public:
    struct spring
    {
        int a, b;                   // free nodes, -1: an end that is held
        Eigen::Vector3d xa, xb;     // positions at the start of the step
        Eigen::Vector3d va, vb;     // velocities of held ends
        double k, L0;               // stiffness [N/m], rest length
    };
    
    struct floor
    {
        int a;                      // free node
        double z, zf, k;            // height at the start of the step, height of the floor, stiffness [N/m]
    };
    
    std::vector<spring> springs;
    std::vector<floor> floors;
    double compression = 0.0;       // part of the stiffness in compression
    bool twod = false;              // no forces along y
    double rtol = 1.0e-4;           // last change of the velocities against their change over the step (1e-3 and more: it may
                                    // stop short of an edge that is about to go slack or tight, well away from the solution)
    double atol = 1.0e-7;           // and absolute (rms) [m/s]
    int itmax = 200;
    int cgmax = 6;                  // conjugate gradients with old factors
    
    // v: in, the guess (guess = true) or anything; out, the velocities. vn: the velocities at the start of the step
    // (measure of the tolerance). False: the matrix could not be factorised or the result is not finite
    bool solve(const Eigen::SparseMatrix<double> &A0, const Eigen::VectorXd &b0, const Eigen::VectorXd &vn, double h, Eigen::VectorXd &v, bool guess);
    
    int iterations() const {return its_;}
    int factorisations() const {return nfac_;}      // since the object was made
    bool converged() const {return conv_;}
    
    // checkpoints: the factors serve for many steps, a restart goes on with the same ones (made again from their matrix)
    void save_state(std::vector<double> &s) const;
    bool load_state(const std::vector<double> &s);
    
    // the residual g(v), for tests
    Eigen::VectorXd residual(const Eigen::SparseMatrix<double> &A0, const Eigen::VectorXd &b0, double h, const Eigen::VectorXd &v) const;
    
private:
    bool direction(const Eigen::SparseMatrix<double> &A0, const Eigen::VectorXd &g, bool fresh, Eigen::VectorXd &dv);
    void tangent(double h, const Eigen::VectorXd &v);
    void product(const Eigen::SparseMatrix<double> &A0, const Eigen::VectorXd &x, Eigen::VectorXd &y) const;
    bool factorise(const Eigen::SparseMatrix<double> &A0);
    void weak_couplings(const Eigen::SparseMatrix<double> &A0);
    bool factorise_ldlt();
    bool factorise_entries();
    bool back(const Eigen::VectorXd &g, Eigen::VectorXd &dv);
    
    std::vector<Eigen::Matrix3d> B_;                                // h^2 K of the springs
    std::vector<double> kf_;                                        // and of the floor, per node
    std::vector<Eigen::Triplet<double> > t_;                        // the entries of the factorised matrix
    std::vector<char> weak_;                                        // entries of A0 the factors go without
    size_t nspr_ = 0;                                               // springs at that decision
    coral::block_lu lu_;                                            // blocks of 3 x 3, the nodes
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<double> > ldlt_;      // where its residual is not small
    bool ill_ = false;                                              // ldlt_ holds the matrix
    Eigen::Index n_ = 0;
    int its_ = 0, nfac_ = 0;
    bool conv_ = false;
};

#endif
