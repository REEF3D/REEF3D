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

#ifndef HYDRO_SEWER_LU_H_
#define HYDRO_SEWER_LU_H_

#include<utility>
#include<vector>

/*--------------------------------------------------------------------
REEF3D::HYDRO sewer: direct solver of the head system. A sewer network is
almost a tree, so the elimination in the order of the smallest degree
makes hardly any fill and costs O(n). The pattern (symmetric) and the
order are set once (pattern()); the values may be unsymmetric (free falls,
weirs). No pivoting: the matrix is an M-matrix.
--------------------------------------------------------------------*/

class hydro_sewer_lu
{
public:
    // unknowns 0..n-1, edges (i,j) with i != j, repeated edges allowed; slot[e] is the entry of edge e
    void pattern(int n, const std::vector<std::pair<int,int>> &edges);

    void clear();
    void add_diag(int i, double v) {d[i] += v;}
    void add(int e, int row, double v) {(row==lowkey[slot[e]] ? up : lo)[slot[e]] += v;}   // entry (row, other end of edge e)
    void keep() {up0 = up; lo0 = lo;}            // the entries of a matrix whose diagonal changes only
    void restore();                             // ... back after a solve, the diagonal 0
    void solve(std::vector<double> &x);         // factorises, x: right-hand side in, solution out

    int size() const {return n;}
    int entries() const {return (int)lowkey.size();}

private:
    int n = 0;
    std::vector<int> slot, order;
    std::vector<int> lowkey;                    // per entry the end that is eliminated first
    std::vector<double> d, up, lo;              // up: row of the first end, lo: row of the second end
    std::vector<double> up0, lo0;
    std::vector<int> ptr, nbr, ent;             // per unknown (in elimination order) its later neighbours and their entries
    std::vector<int> tptr, tgt;                 // per unknown the entries (a,b), a<b, of its pairs of neighbours
};

#endif
