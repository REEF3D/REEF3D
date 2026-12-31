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

#ifndef FNPF_POCKETS_H_
#define FNPF_POCKETS_H_

#include<functional>
#include<vector>

// Core of fnpf_6DOF::close_pockets, free of the solver classes (Regression/unit/fnpf_pockets_test.cpp).
//
// A fluid pocket enclosed by the hull has a singular Laplace row block (body faces only): the solve leaves
// it at an arbitrary value. The pockets are found by a flood fill over the fluid nodes of one block (the
// interior nodes of a rank or of a mesh-refinement patch), started at the fluid nodes next to the hull.
// A search is open when it reaches the free surface (k = nz), a side of the block that is the edge of the
// grid (or of a patch; not a wall, block::wall) or more than maxp nodes. A side towards a neighbour rank is not an edge: a search
// that reaches a fluid ghost node there is undecided, the neighbour rank decides (resolve_sweep with an
// exchanged open marker). Before, every side of the block counted as open: a pocket that touched a rank
// boundary was never closed (one fluid node with six body neighbours on two ranks, Windmoor decay U2_dyn
// at t = 13.42 s: phi of 1.2e11 there, 1e24 N on the hull).
//
// shut(q,d): the face from node q in the direction d is closed by the hull (FBx, FBy, FBz >= 1), also between
// two fluid nodes: the search does not pass it, neither to a node, nor to an edge, nor to a neighbour rank.
// fbf(q) < -0.5: a fluid node with a part of its faces closed by body -fbf(q); it starts a search as well.
namespace fnpf_pockets
{

// direction 0..5: i-, i+, j-, j+, k-, k+ ; block side 0..3: i-, i+, j-, j+
const int di[6] = {-1,1,0,0,0,0}, dj[6] = {0,0,-1,1,0,0}, dk[6] = {0,0,0,0,-1,1};

struct block
{
    int nx=0, ny=0, nz=0;       // interior nodes i<nx, j<ny, k<=nz (k = nz: the free-surface node)
    bool jdir=true;             // false: 2D (x-z), the j-faces are left out
    int edge[4] = {0,0,0,0};    // per side 0: edge of the grid or patch (open), 1: neighbour rank
    int maxp=64;                // larger searches count as open
    // columns where a search may start (empty: every column). A search started inside may walk outside;
    // fnpf_6DOF::close_pockets restricts the starts to the device's band (columns near the body)
    std::function<bool(int,int)> start;
    // node q beyond a side with edge 0: a wall, e.g. the symmetry plane of half a hull, no way out (empty: every
    // edge is open)
    std::function<bool(int)> wall;
};

struct undecided
{
    int q;          // node index
    int i,j,k;      // its position in the block
    double bid;     // body id of the body next to the pocket
};

// Local pass. idx(i,j,k) -> node index (ghost nodes included), fluid(q), fbf(q) the body marker (> 0.5
// body). seen: stamps per node, stamp the running stamp counter. Closed pockets get the body id of the
// body next to them (set(q,bid)); the nodes of undecided pockets are appended to und. Returns the number
// of nodes closed.
template<class Idx, class Fluid, class Fbf, class Shut, class Set>
int local_pass(const block &B, Idx idx, Fluid fluid, Fbf fbf, Shut shut, Set set, std::vector<int> &seen, int &stamp, std::vector<undecided> &und)
{
    const int nn = B.jdir ? 6 : 4;
    const int ndir[4] = {0,1,4,5};

    auto side = [&](int a, int b) -> int
    {
        if(a<0) return 0;
        if(a>=B.nx) return 1;
        if(b<0) return 2;
        if(b>=B.ny) return 3;
        return -1;
    };

    const int open_mark = ++stamp;
    const int und_mark = ++stamp;
    std::vector<int> cells;
    int closed=0;

    for(int ii=0; ii<B.nx; ++ii)
    for(int jj=0; jj<B.ny; ++jj)
    if(!B.start || B.start(ii,jj))
    for(int kk=0; kk<B.nz; ++kk)
    {
        const int q0 = idx(ii,jj,kk);
        if(!fluid(q0) || seen[q0]==open_mark || seen[q0]==und_mark)
        continue;

        // only fluid nodes next to the hull start a search
        bool nearbody=false;
        double bid=0.0;
        for(int m=0; m<nn; ++m)
        {
            const int d = B.jdir ? m : ndir[m];
            const int a=ii+di[d], b=jj+dj[d], e=kk+dk[d];
            if(e<0 || e>B.nz)
            continue;
            const int s = side(a,b);
            if(s>=0 && B.edge[s]==0)
            continue;
            const double f = fbf(idx(a,b,e));
            if(f>0.5) {nearbody=true; bid=f;}
        }
        if(fbf(q0)<-0.5) {nearbody=true; bid=-fbf(q0);}
        if(!nearbody)
        continue;

        const int mark = ++stamp;
        cells.clear();
        cells.push_back(ii); cells.push_back(jj); cells.push_back(kk);
        seen[q0] = mark;
        bool open=false, rank=false;

        for(size_t n=0; n<cells.size() && !open; n+=3)
        {
            const int a0=cells[n], b0=cells[n+1], e0=cells[n+2];
            if(e0>=B.nz) {open=true; break;}
            const int qc = idx(a0,b0,e0);

            for(int m=0; m<nn && !open; ++m)
            {
                const int d = B.jdir ? m : ndir[m];
                const int a=a0+di[d], b=b0+dj[d], e=e0+dk[d];

                if(e<0 || shut(qc,d))
                continue;

                const int s = side(a,b);
                if(s>=0)
                {
                    if(B.edge[s]==0) open = !B.wall || !B.wall(idx(a,b,e));
                    else if(fluid(idx(a,b,e))) rank=true;
                    continue;
                }

                const int q = idx(a,b,e);
                if(!fluid(q) || seen[q]==mark) continue;
                if(seen[q]==open_mark) {open=true; break;}
                seen[q] = mark;
                cells.push_back(a); cells.push_back(b); cells.push_back(e);
                if((int)cells.size()/3 > B.maxp) open=true;
            }
        }

        if(open)
        {
            for(size_t n=0; n<cells.size(); n+=3)
            seen[idx(cells[n],cells[n+1],cells[n+2])] = open_mark;
        }
        else if(rank)
        {
            for(size_t n=0; n<cells.size(); n+=3)
            {
                const int q = idx(cells[n],cells[n+1],cells[n+2]);
                seen[q] = und_mark;
                und.push_back({q,cells[n],cells[n+1],cells[n+2],bid});
            }
        }
        else
        {
            for(size_t n=0; n<cells.size(); n+=3)
            set(idx(cells[n],cells[n+1],cells[n+2]),bid);
            closed += int(cells.size()/3);
        }
    }

    return closed;
}

// The open marker opn: 1 at every open fluid node, 0 at the body nodes and the undecided nodes; the ghost
// nodes from the neighbour ranks. One sweep: an undecided node with an open neighbour (interior or ghost)
// behind a face that is not shut becomes open, repeated until the block has no change. Returns the number of nodes opened. The caller
// exchanges opn and sweeps again until no rank opens a node; the undecided nodes left are closed.
template<class Idx, class Shut>
int resolve_sweep(const block &B, Idx idx, Shut shut, double *opn, const std::vector<undecided> &und)
{
    const int nn = B.jdir ? 6 : 4;
    const int ndir[4] = {0,1,4,5};
    int opened=0, ch=1;

    while(ch>0)
    {
        ch=0;
        for(size_t n=0; n<und.size(); ++n)
        {
            const int q = und[n].q;
            if(opn[q]>0.5)
            continue;

            const int a0=und[n].i, b0=und[n].j, e0=und[n].k;
            for(int m=0; m<nn; ++m)
            {
                const int d = B.jdir ? m : ndir[m];
                const int e = e0+dk[d];
                if(e<0 || e>B.nz || shut(q,d))
                continue;
                if(opn[idx(a0+di[d],b0+dj[d],e)]>0.5)
                {
                    opn[q]=1.0;
                    ++ch;
                    break;
                }
            }
        }
        opened += ch;
    }

    return opened;
}

}

#endif
