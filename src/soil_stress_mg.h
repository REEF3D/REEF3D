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
// Multigrid preconditioner of the soil stress model for large 3D soils: a symmetric V-cycle for the elastic block
// (3 components on the staggered faces) or the pressure block (1 component) of the coupled system, on the cells of
// the ranks. The direct factorisation of the whole soil takes minutes and gigabytes from some 10^4 cells in 3D.
//
// Coarse levels: the cells in blocks of two in the directions of the small spacings (semi-coarsening on flat
// cells), an unknown per component and block, the coarse matrix summed from the fine one (Galerkin with piecewise
// constant interpolation; the blocks do not cross the ranks, so that a rank makes its rows alone). Piecewise constant
// interpolation makes the coarse operator too stiff, by the coarsening factor 2 of a direction: its gradients are
// scaled by sqrt(f), f = 1/2 for a coarsened direction (Braess 1995), which keeps the matrix symmetric positive
// definite. Smoother: Gauss-Seidel in the rank, forward before and backward after the coarse correction, the
// couplings to other ranks in the diagonal (l1, Baker et al. 2011): the cycle is a symmetric positive definite
// preconditioner on any number of ranks, as MINRES needs it. Coarsest level: gathered on rank 0, Cholesky.

#ifndef SOIL_STRESS_MG_H_
#define SOIL_STRESS_MG_H_

#include<vector>
#include<mpi.h>

class soil_mg
{
public:
    // the grid of a rank: cells, neighbours (x-, x+, y-, y+, z-, z+; -2 none), periodic with itself
    struct grid
    {
        int n[3];
        int nb[6];
        bool per[3];
        double h[3];        // mean spacings (all ranks the same)
        bool dim3;
        MPI_Comm comm;
    };
    // the matrix by rows: unknowns and columns as c*N + ((i+1)*(ny+2) + (j+1))*(nz+2) + (k+1), the halo included; the
    // diagonal first in its row; mass: the part of the diagonal without gradients (storage, inertia)
    struct matrix
    {
        std::vector<int> row, ptr, col;
        std::vector<double> val, mass;
    };

    soil_mg(const grid&, int ncomp);
    ~soil_mg();
    bool setup(matrix&&);
    // z = B r on the unknowns of the rank (arrays with halo, ncomp blocks)
    void cycle(const double *r, double *z);
    int levels() const {return int(lev.size());}

private:
    struct level
    {
        int n[3], NY, NZ, N;
        double h[3], f[3];
        bool co[3];
        matrix A;
        std::vector<double> dinv, x, b;
        std::vector<int> num;                   // row number of an unknown, -1 none
        std::vector<int> agg;                   // the coarse unknown of the rows
        inline int id(int i, int j, int k) const {return ((i+1)*NY + (j+1))*NZ + (k+1);}
    };
    void size(level&) const;
    void finish(level&) const;
    void halo(const level&, double*) const;
    void coarsen(const level&, level&) const;
    void vcycle(size_t);
    bool coarse_factor(level&);
    void coarse_solve(level&);

    grid g;
    int nc;
    std::vector<level> lev;
    struct direct;
    direct *dir = nullptr;
    mutable std::vector<double> sbuf, rbuf;
};

#endif
