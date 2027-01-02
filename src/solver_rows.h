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

#ifndef SOLVER_ROWS_H_
#define SOLVER_ROWS_H_

#include<vector>

// The rows of bicgstab_ijk, bicgstab_ijk_2D in runs along k: q the array index of the first cell, n its row,
// len the number of cells.  A row without neighbours whose value solves it already (a cell left out of the
// equation: the air of the single phase, F 41) is not among them: its residual is 0 and stays 0, it adds
// nothing to the sums and its value does not change.  The same iterations, bitwise.
struct solver_run
{
    long q;
    int n,len;
};

class solver_rows
{
public:
    void clear() { r.clear(); }
    void add(long q, int n)
    {
        if(!r.empty() && r.back().q+r.back().len==q && r.back().n+r.back().len==n)
        ++r.back().len;
        else
        r.push_back({q,n,1});
    }
    std::vector<solver_run> r;
};

// The rows of these systems divided by their diagonal.  bcepsilon_matrix and bcomega_matrix set the wall values with
// 1e20 on the diagonal and the right-hand side: without the scaling these rows alone made the residual, the round-off
// of 1e20 hid the cells between, and every criterion was met after one iteration.  With it the residual has the unit
// of the solution.
template<class matrix>
inline void solver_line_scale(const solver_rows &rows, matrix &M, double *rhs, bool ydir)
{
    for(const solver_run &rr : rows.r)
    {
        int m=rr.n;

        for(long q=rr.q; q<rr.q+rr.len; ++q, ++m)
        {
        const double f = M.p[m]!=0.0 ? 1.0/M.p[m] : 1.0;

        M.p[m]*=f;
        M.n[m]*=f;
        M.s[m]*=f;
        M.t[m]*=f;
        M.b[m]*=f;

            if(ydir)
            {
            M.w[m]*=f;
            M.e[m]*=f;
            }

        rhs[q]*=f;
        }
    }
}

// The columns of the implicit diffusion as preconditioner (NHFLOW, startV with var 4): along each run the tridiagonal
// part of the matrix (diagonal, t, b) is solved exactly.  On the sigma grid the vertical coefficients grow with 1/WL^2:
// in the film-thin columns of a steep bank they reach some thousand times 1/dt, while the horizontal ones stay below
// it.  The diagonal alone (Jacobi) needed 25 to 150 iterations there, for a tenth of a percent of the cells.
// Factors: di = -1/pivot (the sign of the Jacobi preconditioner of bicgstab_ijk), lo and up the couplings to q-1, q+1.
// A pivot that is not positive (relative to the diagonal; the sigxx terms can outweigh it) starts a new block.  Small
// positive pivots are the rule in the stiff columns: diagonal 2370/dt, couplings 2352/dt, pivot 20/dt.
template<class matrix>
inline void solver_line_setup(const solver_rows &rows, const matrix &M, double *di, double *lo, double *up)
{
    for(const solver_run &rr : rows.r)
    {
        double c=0.0;
        int m=rr.n;

        for(long q=rr.q; q<rr.q+rr.len; ++q, ++m)
        {
        double l = q>rr.q ? M.b[m] : 0.0;
        double piv = M.p[m] - l*c;

            if(!(piv*M.p[m]>1.0e-8*M.p[m]*M.p[m]))
            {
            l=0.0;
            piv=M.p[m];
            }

        c = q+1<rr.q+rr.len ? M.t[m]/(piv+1.0e-19) : 0.0;

        di[q]=-1.0/(piv+1.0e-19);
        lo[q]=l;
        up[q]=c;
        }
    }
}

inline void solver_line_solve(const solver_rows &rows, double *f, const double *b, const double *di, const double *lo, const double *up)
{
    for(const solver_run &rr : rows.r)
    {
        const long qe=rr.q+rr.len;
        double g=f[rr.q]=b[rr.q]*di[rr.q];

        for(long q=rr.q+1; q<qe; ++q)
        f[q] = g = (b[q] + lo[q]*g)*di[q];

        for(long q=qe-2; q>=rr.q; --q)
        f[q] = g = f[q] - up[q]*g;
    }
}

// sum[0 .. N-1] += the sums over the cells, fn(q,s) adds those of cell q to s.  Each run has sums of its own: the additions
// of different runs do not wait for each other
template<int N, class F>
inline void solver_run_sums(const solver_rows &rows, double *sum, F &&fn)
{
    for(const solver_run &rr : rows.r)
    {
        double s[N] = {};

        for(long q=rr.q, qe=rr.q+rr.len; q<qe; ++q)
        fn(q,s);

        for(int l=0; l<N; ++l)
        sum[l] += s[l];
    }
}

// q: the array index, m: the row
#define ROWLOOP for(const solver_run &rr : rows.r) \
                for(long q=rr.q, qe=rr.q+rr.len, m=rr.n; q<qe; ++q, ++m)

#endif
