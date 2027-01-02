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

// REEF3D::CORAL: LU factorization in blocks of 3 x 3 for structures of many light nodes (nets, ropes, fabric): every node has
// three unknowns and a handful of neighbours, a body two blocks. The matrix is not symmetric (drag, rotations) but nearly so in
// its pattern: the elimination runs in one order for rows and columns (approximate minimum degree on the pattern of A + A^T)
// without pivoting between the blocks, which the masses on the diagonal of the time integration allow. Pattern, order and the
// addresses of all products are kept while the pattern of the blocks does not change; single entries may come and go in it.
//
// The elimination tree is cut into subtrees (the pens of a farm) that are eliminated on several threads (coral_parallel.h) and
// a top (their collars and the mooring grid) that follows; the cut does not depend on the number of threads.
//
// Without pivoting an ill-posed matrix is not recognized during the elimination: solve() checks the residual, refines once and
// returns false when it is not small; the caller then takes a pivoting solver (linear_solver does).

#ifndef CORAL_BLOCK_LU_H_
#define CORAL_BLOCK_LU_H_

#include"coral/core/coral_types.h"
#include<Eigen/Sparse>
#include<vector>

namespace coral
{
    class block_lu
    {
    public:
        // factorization of the N x N matrix of the entries (duplicates are added); false: a singular or non-finite pivot
        bool compute(int N, const std::vector<Eigen::Triplet<double>>&);
        // x = A^-1 b; false: the residual is not small against b
        bool solve(const VecX &b, VecX &x) const;
        // the matrix of the entries again
        void matrix(std::vector<Eigen::Triplet<double>>&) const;
        long products() const {return (long)at_.size();}          // 3 x 3 products of one factorization (half of them)

    private:
        void analyze(const std::vector<Eigen::Triplet<double>>&);
        // the places of other entries in the same blocks; false: the pattern of the blocks has changed
        bool replace(const std::vector<Eigen::Triplet<double>>&);
        void symbolic(const Eigen::SparseMatrix<double,Eigen::ColMajor,int>&, std::vector<std::vector<int>>&) const;
        // the pivots k0 .. k1 - 1; the products beyond k1 go to 'out' (diagonal, L, U), at the places of that subtree's list
        bool eliminate(int k0, int k1, double *out, size_t nd, size_t no);
        void substitute(std::vector<double>&) const;
        int N_ = 0, n_ = 0;                      // unknowns, blocks
        std::vector<int> row_, col_;             // the entries of the analysis
        std::vector<int> slot_;                  // where each entry goes: 9 * block + position; blocks: diagonal, lower, upper
        std::vector<int> row2_, col2_, slot2_;
        std::vector<char> own_;                  // of an entry of idx_: a block of the matrix, not only of its factors
        std::vector<int> seen_;
        int stamp_ = 0;
        long pairs_ = 0;                         // the blocks in own_
        std::vector<int> place_;                 // place of a block of A in the elimination order
        std::vector<int> cut_;                   // the subtrees: cut_[i] .. cut_[i+1] - 1; the top from cut_.back() on
        struct subtree {std::vector<int> d, q; std::vector<double> f;};      // what it adds to the top: the blocks, their sums
        std::vector<subtree> part_;
        std::vector<int> dl_;                    // of an entry of idx_ in the top: its place in d
        std::vector<int> ptr_, idx_;             // the blocks after the diagonal in column (row) k of L (U)
        std::vector<int> at_, atp_;              // the block (a, b) of the front of k, a < b: its address in L and U
        std::vector<double> A_, F_;              // the matrix and its factors: n diagonal blocks, then L, then U (column-major)
    };
}

#endif
