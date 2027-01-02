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

#ifndef MATRIX_DIAG_H_
#define MATRIX_DIAG_H_

#include <vector>

class lexer;

class matrix_diag
{
public:
    matrix_diag(lexer*);

    //  Explicit row count, for a solver path that knows it writes fewer rows
    //  than lexer's veclength allows for - see fdm_fnpf.
    matrix_diag(lexer*, int rows);
    virtual ~matrix_diag() = default;

    void resize(int);

    void reset();

    std::vector<double> n,s,e,w,b,t,p;

    //  Optional x-sigma and y-sigma couplings of the FNPF Laplace operator
    //  (A 328 1): nt = (i+1,k+1), nb = (i+1,k-1), st = (i-1,k+1), ...,
    //  w = j+1, e = j-1. Empty unless the Laplace assembly sizes them; only
    //  REEFMG's Krylov operator reads them.
    std::vector<double> nt,nb,st,sb,wt,wb,et,eb;

    //  Optional couplings of single rows to cells of their own column beyond
    //  k-1/k+1: row (i,j,k) to (i,j,kc), local indices. The FNPF theta-Robin
    //  surface rows (A 310 5): the Robin condition eliminated into the top
    //  Laplace row couples it to the lower nodes of the sz stencil. Empty
    //  unless that assembly fills them; only REEFMG's Krylov operator reads
    //  them, the V-cycle preconditions with the 7-point part.
    struct colcoupling {int i,j,k,kc; double v;};
    std::vector<colcoupling> xcol;

    //  Optional (N 27 1): the FNPF Laplace operator of a regular column without its stored rows, for
    //  REEFMG's products with the exact operator (fine_apply). Written by the assembly
    //  (fnpf_laplace_cds2) next to the rows, which stay complete (the V-cycle and the other columns
    //  read them); the bed row k = 0 of a regular column is copied into its column data. A column is regular if its rows k >= 1 are the interior formula:
    //  wet, its four neighbours wet and unknowns, no bed, wall, inflow or body condition, the free
    //  surface above the top row. Their couplings follow from the column's horizontal couplings and
    //  the sigma metrics, which are polynomials in sigma within a column (fnpf_sigma_col):
    //      s2 = sx^2 + sy^2 + sz^2 = g + s (d + s e),   sxx = a + s b
    //      mp = hxy + s2 A_k + s2 B_k,   mt = -(s2 A_k + sxx C_k),   mb = -(s2 B_k - sxx C_k)
    //  with A_k = 1/(DZP[k-1] DZN[k]), B_k = 1/(DZP[k-1] DZN[k-1]), C_k = 1/(DZN[k] + DZN[k-1]).
    //  The same operator as the rows to round-off (not bit for bit). on is set by every assembly that
    //  writes it and cleared by the solve that used it (reefmg::start_solver8).
    struct fnpf_columns
    {
        //  per column (i*ny + j, local i and j); p0 .. t0: the bed row k = 0 (read here and not from the
        //  stored rows: one element per column of each of the 7 row arrays would load a cache line of each)
        enum {mn,ms,mw,me,hxy,g,d,e,a,b,p0,n0,s0,w0,e0,t0,r1,r2,r3,r4,NC};   // r1 .. r4: the Robin top row on a device (0 here)
        bool on = false;
        int nz = 0, ny = 0;                     // rows per column, columns per i
        std::vector<double> col;                // NC per column
        std::vector<char> reg;                  // 1: a regular column
        std::vector<double> lay;                // s_k, A_k, B_k, C_k: four arrays of nz
        int check = 0;                          // N 27 2: compare with the rows in every solve
        //  set by the solver after a solve (reefmg, N 27 with the device in mode 2): the stored rows of the
        //  regular columns were read by nobody; the next assembly leaves them out (rows k = 0 .. nz-1;
        //  the bed row goes into col as before)
        bool norows = false;
        //  Mesh refinement with the solves on a device (fnpf_laplace_cds2_col.cpp): amr set by fnpf_amr for one assembly;
        //  the rows of the regular columns (reg) are then not stored, r1 and r2 are added to the diagonal and the k-1
        //  coupling of the top row (the Robin rows of A 310 5)
        bool amr = false;
        std::vector<char> need;                 // per column: 1 rows, but no right-hand side (under a finer patch), 2 nothing (around a patch)
        std::vector<char> geo;                  // regular by its flags (cleared with a new layout)
        std::vector<char> hull;                 // a hull in the column or next to it
        long hullgeo = -1;                      // ... at this geometry of the bodies (fdm_fnpf::bodygeo)
    };
    fnpf_columns mf;
};

#endif
