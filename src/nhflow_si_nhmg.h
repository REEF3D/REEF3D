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
Author: Hans Bihs
--------------------------------------------------------------------*/

#ifndef NHFLOW_SI_NHMG_H_
#define NHFLOW_SI_NHMG_H_

#include<vector>
#include<memory>
#include<utility>
#include<mpi.h>

// Multigrid for the coupled eta-phi system of the semi-implicit non-hydrostatic NHFLOW (nhflow_momentum_SI_nh.cpp),
// after the multilayer solver of Popinet 2020: the relaxation solves the unknowns of a whole column at
// once (eta and the K interface pressures, B = K+1), the neighbouring columns fixed.
//
// The system has a block 5-point structure over the columns of a rank (blocks B x B: the cell and its neighbours in
// +x, -x, +y, -y). Level 0 is the assembled operator (double: the products of FGMRES); the preconditioner (single
// precision by default, nhflow_si_nhmg_core) has its own copy of level 0 and the coarse levels, which aggregate 2 x 2
// columns of a rank, 2 x 1 or 1 x 2 where the columns are 1.5 times closer or more in that direction (setup: hx, hy).
// The coarse operator: R A P with the piecewise constant prolongation P and R = P^T (summed in double), the couplings
// between the aggregates scaled from the distance of the fine columns to that of the coarse ones, the rest added to the
// diagonal block (the row sums stay); it keeps the block 5-point structure. Without the scaling the coarse couplings are
// too stiff by the ratio of coarsening.
// Storage: the blocks of the neighbours by the pattern the caller gives (setup: mask; the rows of the coupled system:
// the mass row couples every unknown of the neighbour, a constraint row only eta, phi_k and phi_k+1), the diagonal block
// in full (this pattern in the layout of the vector kernels, arrow); without a mask, or when an entry outside it is set, every block in full (make_dense).
// Smoother: block Gauss-Seidel in red-black order (the inverses of the diagonal blocks, LU with pivoting in double).
// Cycle: V(1,1). FGMRES iterations per step against the K-cycle of Notay without the scaling (option kcycle, two GCR steps
// per coarse correction), which visits the coarse levels many times: basin 128^2 x 4 4.7 / 6.0, deep water 128^2 x 10
// 4.5 / 6.4, waves on a beach 400 x 128 x 8 4.0 / 5.0, the same with dy = 8 dx 7 / 12; the V-cycle without the scaling 10.8,
// 16.5, 6, 13.5.
// MPI: the halo of one column per level from the neighbouring ranks of the Cartesian partition (p->nb1..nb4); all ranks have the same number of levels; the coarsest
// level by sweeps.
template<class T> class nhflow_si_nhmg_core;

// an entry of the pattern of a block row: its column c and its place o in the stored block
struct nhmg_pent { int c, o; };

class nhflow_si_nhmg
{
public:
    // the level-0 box of the rank: nx x ny columns, B unknowns per column; nb: the ranks in -x, +x, -y, +y (< 0 none)
    // hx, hy: the distances of the columns (their ratio: the direction of the coarsening), the same on all ranks
    // mask (5 B^2, optional): the entries (d, r, c) that can be nonzero; the diagonal block (d = 0) is always stored in full
    void setup(MPI_Comm comm, int B, int nx, int ny, const int nb[4], const std::vector<char> *mask=nullptr,
               double hx=1.0, double hy=1.0);

    // block d (0 the cell, 1 +x, 2 -x, 3 +y, 4 -y) of the row of column (ix,iy) on level 0; set(): an entry (row r, column
    // c) and its place in the pattern of the products; get(): entry e = r B + c (0 where not stored); scale_rows(): the
    // rows r0 .. B-1 of a block times s; block(): B x B row-major, the full storage only (mark_all(): every block in full,
    // the entries written through block() and all in the pattern)
    void set(int ix, int iy, int d, int r, int c, double v)
    {
        const int sl = slot[(size_t)d*BB + r*B + c];
        if(sl<0) { if(v==0.0) return; make_dense(); set(ix,iy,d,r,c,v); return; }
        if(!done0[(size_t)(ix*ny0 + iy)]) zero_column((size_t)(ix*ny0 + iy));
        A0[(size_t)(ix*ny0 + iy)*CS + offs[d] + sl] = v;
        nz0[(size_t)d*BB + r*B + c] = 1;
    }
    double get(int ix, int iy, int d, int e) const
    {
        const int sl = slot[(size_t)d*BB + e];
        return (sl<0 || !done0[(size_t)(ix*ny0 + iy)]) ? 0.0 : A0[(size_t)(ix*ny0 + iy)*CS + offs[d] + sl];
    }
    void scale_rows(int ix, int iy, int d, int r0, double s);
    // the blocks 0 .. nd-1 of the column (ix,iy) at once from a full array A (block d, row r, column c at (d B + r) B + c;
    // the zeros not stored), the rows r0 .. B-1 times s; the same as set() of every nonzero entry and scale_rows()
    void set_column(int ix, int iy, int nd, const double *A, int r0, double s);
    // the arrow layout: the blocks of the column (ix,iy) to be written in full by the caller (the diagonal block by
    // columns at 0, block d at offs[d]: the mass row, the eta column, the diagonal, the entries phi_k+1, B each)
    double* arrow_column(int ix, int iy) { done0[(size_t)(ix*ny0 + iy)] = 1; return &A0[(size_t)(ix*ny0 + iy)*CS]; }
    double* block(int ix, int iy, int d) { return &A0[(size_t)(ix*ny0 + iy)*CS + offs[d]]; }
    void mark_all();
    void zero();
    void make_dense();

    // the storage of the blocks (the cores of the preconditioner use the same): entry (d, r, c) at offs[d] + slot[d B^2 +
    // r B + c] of the column (-1: not stored), CS entries per column; sl[d]: the stored entries (r B + c, place)
    std::vector<int> slot;
    int offs[5] = {0,0,0,0,0};
    int CS = 0;
    std::vector<std::vector<std::pair<int,int>>> sl;
    std::vector<std::vector<int>> offp;     // the entries outside the pattern per block (set_column)

    // the pattern of level 0 (the products skip the entries that are zero in every column); refresh: the preconditioner
    // from the current level-0 blocks (without: the one of an earlier step, FGMRES is flexible)
    void finalize(bool refresh=true);
    void pattern();     // the pattern of level 0 only (the products, no preconditioner)

    // y = A x (double) and z = M^-1 r (one cycle) on level 0, vectors of nx*ny*B (column (ix,iy), unknown t at (ix*ny + iy)*B + t)
    // vcycle into single precision (only with single: the preconditioner's own precision) and the product with it
    void matvec(const double *x, double *y);
    void matvec(const float *x, double *y);
    void vcycle(const double *r, double *z);
    void vcycle(const double *r, float *z);

    int levels() const;

    // options (read by finalize and vcycle); 2D standing wave 256^2 x 4, T/40, 5.1 iterations per step either way:
    // single precision about 10 % less time for the step than double, the fused residual about 5 % (measured with
    // the K-cycle)
    bool single = true;         // the preconditioner in single precision (vectors, blocks, the halo messages)
    bool kcycle = false;        // Krylov-accelerated coarse corrections (K-cycle); false: V-cycle (set before setup)
    bool fused = true;          // the residual after the pre-smoothing only on the colour relaxed first (zero on the one relaxed last)
    double omega_c = 1.0;       // over-correction of the coarse correction (V-cycle)
    double ktol = 0.0625;       // K-cycle: the second GCR step when |r|^2 after the first > ktol |b|^2
    int npre = 1, npost = 1, ncoarse = 20;

    std::vector<std::pair<int,int>> rat;    // the coarsening ratios in x and y of the levels 0 .. levels()-2

private:
    MPI_Comm comm;
    int B=0, BB=0, nx0=0, ny0=0, nlev=0;
    int nb[4];
    bool alone = true;      // no neighbouring rank: no halo exchange
    std::vector<double> A0, xh0, sbuf, rbuf;
    std::vector<char> nz0;
    std::vector<char> done0;    // the columns written since zero() (arrow layout)
    void zero_column(size_t q);
    template<class X> void product(const X *x, double *y);
    std::vector<std::vector<nhmg_pent>> pat0;
    bool dense = false;
public:
    bool arrow = false;     // the neighbour blocks in the layout of the mask of nh_mask: fixed-size kernels (bmul)
private:
    void layout(const std::vector<char> *mask);
    std::shared_ptr<nhflow_si_nhmg_core<float>> cf;
    std::shared_ptr<nhflow_si_nhmg_core<double>> cd;
};

#endif
