/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2026 Hans Bihs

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

#ifndef CORAL_PANEL_HMATRIX_H_
#define CORAL_PANEL_HMATRIX_H_

// Hierarchical matrices for the influence of source panels at points (solver iterative of the Rankine method,
// coral_panel_rankine, of Dawson's method, coral_panel_resistance, and of the zero-speed solver, coral_panel_solver), and
// restarted GMRES.
//
// hmatrix: a cluster tree on the targets and one on the sources (bisection of the bounding box along its longest side;
// a source's box grows by its panel's size). A block of a target and a source cluster is admissible when
// max(diam_t, diam_s) <= eta dist(t, s), with the distance to the source cluster and, with mirror_y, to its image about
// y = 0 (the kernels of the half hull carry the image). Admissible blocks are low rank, by adaptive cross approximation
// with partial pivoting (Bebendorf 2000) to the relative accuracy eps in the Frobenius norm, per component; the others
// are dense. Several kernels (components) share the block structure: the kernel returns all of them per entry. Storage
// and work O(N log N) for the 1/r kernel instead of N^2.
//
// gmres: restarted GMRES with a right preconditioner for complex systems (modified Gram-Schmidt, complex Givens
// rotations); stops at |b - A x| <= tol |b|.

#include"coral/core/coral_types.h"
#include<complex>
#include<cstddef>
#include<functional>
#include<vector>

namespace coral
{
    struct hmatrix_options
    {
        double eps = 1.0e-6;     // relative accuracy of the low-rank blocks (ACA, per block and component)
        double eta = 3.0;        // admissibility: max(diam_t, diam_s) <= eta dist(t, s)
        int leaf = 64;           // the largest cluster that is not split
        bool mirror_y = false;   // the sources act together with their image about y = 0
    };

    class cluster_tree
    {
    public:
        struct node {int begin = 0, end = 0; Vec3 lo = Vec3::Zero(), hi = Vec3::Zero(); int child[2] = {-1, -1};};
        cluster_tree() = default;
        // points x with radius r (the box of a cluster covers x +- r), clusters of at most leaf points
        cluster_tree(const std::vector<Vec3> &x, const std::vector<double> &r, int leaf);
        std::vector<int> perm;   // perm[position] = point index (the clusters are ranges of positions)
        std::vector<node> nodes; // nodes[0] the root
        double diam(int n) const {return (nodes[n].hi - nodes[n].lo).norm();}
        bool leaf(int n) const {return nodes[n].child[0] < 0;}
    };

    class hmatrix
    {
    public:
        // all components of the entry (i, j), target i and source j, into k[0 .. nc-1]
        using kernel = std::function<void(int i, int j, double *k)>;
        hmatrix(const std::vector<Vec3> &targets, const std::vector<Vec3> &sources, const std::vector<double> &source_size,
                int nc, const kernel &f, const hmatrix_options &o);

        int rows() const {return nt;}
        int cols() const {return ns;}
        int components() const {return nc;}
        // Y[c] = K_(cs[c]) X for the components cs (X: cols x q, each Y[c]: rows x q)
        void apply(const std::vector<int> &cs, const Eigen::MatrixXd &X, std::vector<Eigen::MatrixXd> &Y) const;
        Eigen::MatrixXd apply(int c, const Eigen::MatrixXd &X) const;
        // complex X: the real kernels applied to the real and imaginary parts
        std::vector<Eigen::MatrixXcd> apply(const std::vector<int> &cs, const Eigen::MatrixXcd &X) const;
        Eigen::MatrixXcd apply(int c, const Eigen::MatrixXcd &X) const;
        // the entries of the dense (near) blocks: f(i, j, k[0 .. nc-1])
        void near_field(const std::function<void(int i, int j, const double *k)> &f) const;
        // the entry (i, j) of component c as stored (dense or low rank; for tests)
        double entry(int c, int i, int j) const;

        std::size_t stored() const;             // the numbers stored
        double ratio() const;                   // stored / (rows cols components)
        int max_rank() const {return maxrank;}
        std::size_t near_entries() const;       // entries of the dense blocks (per component)

    private:
        struct lowrank {Eigen::MatrixXd U, V; Eigen::MatrixXd D; bool dense = false;};   // K = U V^T, or D
        struct block
        {
            int t0, t1, s0, s1;                 // position ranges in the target and source trees
            bool admissible;
            Eigen::MatrixXd D;                  // dense block: (t1 - t0) x (s1 - s0) x nc, components side by side
            std::vector<lowrank> lr;            // admissible block: per component
        };
        int nt = 0, ns = 0, nc = 0, maxrank = 0;
        cluster_tree T, S;
        std::vector<block> blocks;
        std::vector<int> tpos, spos;            // index -> position
        void build(int t, int s, const hmatrix_options &o, std::vector<std::pair<int, int>> &dense,
                   std::vector<std::pair<int, int>> &adm) const;
    };

    struct gmres_result {int iterations = 0; double residual = 0.0; bool converged = false;};
    using cplx_operator = std::function<void(const Eigen::VectorXcd &x, Eigen::VectorXcd &y)>;
    using cplx_block_operator = std::function<void(const Eigen::MatrixXcd &X, Eigen::MatrixXcd &Y)>;
    // several right-hand sides (the columns of B), each its own Krylov space, stepped together: A and P are applied to
    // the columns still iterating at once (one pass over a hierarchical matrix for all of them)
    // progress (if given): called after every step with the steps so far, the columns still iterating and the largest of
    // their residual estimates
    using gmres_progress = std::function<void(int steps, int columns, double residual)>;
    std::vector<gmres_result> gmres(const cplx_block_operator &A, const cplx_block_operator &P, const Eigen::MatrixXcd &B,
                                    Eigen::MatrixXcd &X, double tol, int restart, int maxit,
                                    const gmres_progress &progress = {});
    // A x = b with the right preconditioner P (y = P x approximates A^-1 x; empty: none), from the x given (resized to
    // zero if its size differs); restart: the Krylov space per cycle, maxit: the matrix-vector products in all
    gmres_result gmres(const cplx_operator &A, const cplx_operator &P, const Eigen::VectorXcd &b, Eigen::VectorXcd &x,
                       double tol, int restart, int maxit);
}

#endif
