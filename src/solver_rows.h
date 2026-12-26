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

// q: the array index, m: the row
#define ROWLOOP for(const solver_run &rr : rows.r) \
                for(long q=rr.q, qe=rr.q+rr.len, m=rr.n; q<qe; ++q, ++m)

#endif
