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

#include "lexer.h"
#include "nhflow_momentum_SI.h"
#include "sflow_momentum_SI_nh.h"

// The band of the coupled eta-phi system of one row of columns (j_dir 0, one rank; nh_solve: the band LU) from the
// column blocks of nh_assemble_col: the entries of nh_solve's direct (nh_assemble, then put) in the same order, without
// the two std::function calls per entry (the assembly that way: 8 % of a run with 2 layers, Beji-Battjes bar; now about
// 5 % less run time, the same results bit for bit). Blocks 0 the column, 1 +x, 2 -x; cell: the column number of i, or
// -1. In a file of its own, so that the code of nhflow_momentum_SI_nh.cpp stays as it was
void nhflow_momentum_SI::nh_band_assemble(lexer *p, sflow_si_nh_lu &S, const std::vector<int> &cell, int B)
{
    nh_assemble_col(p, [&](int ii, int jj, const double *A)
                    {
        const int n = cell[ii-p->imin];

        if(n<0)
        return;

        for(int dd=0;dd<3;++dd)
        {
        const int ij = ii + (dd==1 ? 1 : (dd==2 ? -1 : 0));

        if(ij<p->imin || ij>=p->imin+p->imax)
        continue;

        const int m = cell[ij-p->imin];

        if(m<0)
        continue;

            for(int tr=0;tr<B;++tr)
            for(int t=0;t<B;++t)
            {
            const double v = A[((size_t)dd*B + tr)*B + t];
            const int rr = B*n+tr, cc = B*m+t;

            if(v!=0.0 && cc-rr>=-S.kl && cc-rr<=S.ku)
            S.at(rr,cc) = v;
            }
        } });
}
