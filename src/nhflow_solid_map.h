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

#ifndef NHFLOW_SOLID_MAP_H_
#define NHFLOW_SOLID_MAP_H_

#include"lexer.h"
#include"ghostcell.h"
#include"increment.h"
#include<vector>
#include<cstdlib>

// The solid columns inside the grid (solid cells, S 10 ff. of DIVEMesh: piers, walls, breakwaters), known on every rank for
// its own columns and the three ghost rows beyond its edges. The flags of the ghost rows (flagslice4: one row) and the wet
// flags do not tell a solid from dry land there.
//
// p->solidcol   1 a solid column inside the grid, 0 water or outside. Empty: no such solids
// p->soliddist  for every solid column the number of columns to the water towards lower i, higher i, lower j, higher j
//               (1 the neighbour; 9 none within 8)
// p->solidedge  1 on all ranks if a solid lies at a rank edge: in the ghost rows of a rank, or next to them
//
// Not on the patches of the mesh refinement and the grids with blocks (empty there: a dry column is land, as before).

namespace nhflow_solid_map
{
inline bool at(const lexer *p, int q)
{
    return !p->solidcol.empty() && p->solidcol[q]==1;
}

// The ghost values in a solid come from the nearest water, in the middle of an odd number of cells from the side of the higher
// index: does the ghost column g behind the wall take its value from the water column c (slice indices, same row)?
// Outside of the grid and without solids: yes. A solid column of this rank whose nearest water belongs to the next rank
// takes the water of this one: the exchange brings values for the ghost rows only
inline bool nearest(const lexer *p, int c, int g)
{
    if(p->solidcol.empty() || p->solidcol[g]!=1)
    return true;

    const bool y = abs(g-c)<p->jmax;       // (the next row in x is jmax away)
    const int lo = p->soliddist[4*size_t(g) + (y ? 2 : 0)], hi = p->soliddist[4*size_t(g) + (y ? 3 : 1)];

    if(g>c ? lo<hi : hi<=lo)
    return true;

    const int i = g/p->jmax + p->imin, j = g%p->jmax + p->jmin;
    const int n = y ? p->knoy : p->knox, q = y ? j : i, w = g>c ? q+hi : q-lo;     // w: the water on the other side

    return i>=0 && i<p->knox && j>=0 && j<p->knoy && (w<0 || w>=n);
}

inline void build(lexer *p, ghostcell *pgc)
{
    const int marge = increment::marge;
    const int ni = p->gknox, nj = p->gknoy;
    int i,j,k;

    p->solidcol.clear();
    p->soliddist.clear();
    p->solidedge=0;

    if(p->geo_mb>0)
    return;

    int count=0;
    for(i=0;i<p->knox;++i)
    for(j=0;j<p->knoy;++j)
    if(p->flagslice4[IJ]<0)
    ++count;

    if(pgc->globalisum(count)==0)
    return;

    // all solid columns on every rank: 48 to a number, each a power of two set by one rank only, the sum is exact
    std::vector<double> g((size_t(ni)*nj)/48+1,0.0);

    for(i=0;i<p->knox;++i)
    for(j=0;j<p->knoy;++j)
    if(p->flagslice4[IJ]<0)
    {
    const size_t c = size_t(i+p->origin_i)*nj + j+p->origin_j;
    g[c/48] += double(1ULL<<(c%48));
    }

    pgc->globalsum_n(g.data(),g.size());

    auto inside = [&](int a, int b) { return a>=0 && a<ni && b>=0 && b<nj; };
    auto solid = [&](int a, int b)
    {
        const size_t c = size_t(a)*nj+b;
        return ((static_cast<unsigned long long>(g[c/48])>>(c%48))&1ULL)==1;
    };

    // columns to the water in the direction (di,dj)
    auto dist = [&](int a, int b, int di, int dj)
    {
        for(int n=1;n<9;++n)
        {
        if(!inside(a+n*di,b+n*dj))
        return 9;

        if(!solid(a+n*di,b+n*dj))
        return n;
        }
        return 9;
    };

    p->solidcol.assign(size_t(p->imax)*p->jmax,0);
    p->soliddist.assign(4*size_t(p->imax)*p->jmax,9);

    int edge=0;
    for(i=p->imin;i<p->imin+p->imax;++i)
    for(j=p->jmin;j<p->jmin+p->jmax;++j)
    {
    const int a=i+p->origin_i, b=j+p->origin_j;

        if(!inside(a,b) || !solid(a,b))
        continue;

        p->solidcol[IJ]=1;
        p->soliddist[4*(IJ)+0]=dist(a,b,-1,0);
        p->soliddist[4*(IJ)+1]=dist(a,b,1,0);
        p->soliddist[4*(IJ)+2]=dist(a,b,0,-1);
        p->soliddist[4*(IJ)+3]=dist(a,b,0,1);

        if(i<0 || i>=p->knox || j<0 || j>=p->knoy)
        edge=1;
    }

    p->solidedge = pgc->globalimax(edge);

    // the grid file leaves the rows with a solid at the rank edge out of the exchange lists of the slices (level, depth, wet
    // flags); the lists of the 3D fields have all rows, in the same order on both sides
    if(p->solidedge==1)
    {
        auto rows = [&](int **&sl, int &num, int **gc, int gcnum)
        {
            int m=0;
            for(int n=0;n<gcnum;++n)
            if(gc[n][2]==0)
            ++m;

            if(m==num)
            return;

            int **f;
            p->Iarray(f,m,2);

            m=0;
            for(int n=0;n<gcnum;++n)
            if(gc[n][2]==0)
            {
            f[m][0]=gc[n][0];
            f[m][1]=gc[n][1];
            ++m;
            }

            sl=f;      // (the list of the grid file stays allocated, a few rows, once per run)
            num=m;
        };

        rows(p->gcslpara1,p->gcslpara1_count,p->gcpara1,p->gcpara1_count);
        rows(p->gcslpara2,p->gcslpara2_count,p->gcpara2,p->gcpara2_count);
        rows(p->gcslpara3,p->gcslpara3_count,p->gcpara3,p->gcpara3_count);
        rows(p->gcslpara4,p->gcslpara4_count,p->gcpara4,p->gcpara4_count);
    }

    // the slices: the number of ghost cells behind the wall faces (gcbslice4, gcsl_depth) by the same rule; -1 none
    for(int n=0; n<p->gcbsl4_count; ++n)
    {
    const int cs = p->gcbsl4[n][3];
    const int di = cs==1 ? -1 : (cs==4 ? 1 : 0), dj = cs==3 ? -1 : (cs==2 ? 1 : 0);
    const int c = (p->gcbsl4[n][0]-p->imin)*p->jmax + (p->gcbsl4[n][1]-p->jmin);

        if(!at(p,c + di*p->jmax + dj))
        continue;

        int m=0;
        while(m<3 && at(p,c + (m+1)*(di*p->jmax + dj)) && nearest(p,c,c + (m+1)*(di*p->jmax + dj)))
        ++m;

        p->gcbsl4[n][2] = m>0 ? m : -1;
    }
}
}

#endif
