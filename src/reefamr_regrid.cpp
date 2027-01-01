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

#include<array>
#include"reefamr.h"
#include"lexer.h"
#include"ghostcell.h"
#include"reef3d_mpmd.h"
#include<mpi.h>
#include<cmath>
#include<iomanip>
#include<algorithm>
#include<iostream>
#include<functional>

namespace
{
// floor(a/2^l) for negative a as well
inline int fsh(int a, int l) { return (a>=0) ? (a>>l) : -(((-a)-1)>>l)-1; }
}

//  Regridding: the patches are rebuilt from the refinement flags of the module (tag), the
//  refinement boxes and the zone of the moving bodies, with a buffer of nbuf cells.  Flags
//  mark tiles of the global index space of each level; the tile maps are global, so the
//  refined region does not depend on the domain decomposition.  Marked tiles are merged into
//  rectangles and cut at the partition edges.  A patch with the same box as before is kept
//  with its state.

// rectangles of the marked tiles of a level in the tile range [t0i,t1i] x [t0j,t1j] (ta, tb, tj0, tj1), which cover every
// marked tile once
//  mode 0: row by row.  The run of marked tiles of a row continues the rectangle of the row before only when it starts and
//          ends at the same tiles, so a front that runs at an angle to the grid gives one strip per tile row
//  mode 1: the largest rectangle of marked tiles first, then the largest of what is left, until none is left (on a tie the
//          one with the shorter edge, then the first found).  Fewer and more compact patches: fewer of the cells a patch
//          computes around its box
static void tile_rects(const vector<unsigned char> &M, int gty, int t0i, int t1i, int t0j, int t1j, int mode, vector<std::array<int,4>> &done)
{
    done.clear();

    if(mode==0)
    {
        struct R { int ta,tb,tj0,tj1; };
        vector<R> open;

        for(int tj=t0j; tj<=t1j; ++tj)
        {
            vector<R> next;
            int ti=t0i;
            while(ti<=t1i)
            {
                if(!M[(size_t)ti*gty+tj]) { ++ti; continue; }
                int ta=ti;
                while(ti<=t1i && M[(size_t)ti*gty+tj]) ++ti;
                int tb=ti-1;

                bool ext=false;
                for(auto &o : open)
                if(o.ta==ta && o.tb==tb && o.tj1==tj-1)
                {
                    o.tj1=tj;
                    next.push_back(o);
                    o.ta=-1;
                    ext=true;
                    break;
                }
                if(!ext)
                next.push_back({ta,tb,tj,tj});
            }
            for(auto &o : open)
            if(o.ta>=0)
            done.push_back({o.ta,o.tb,o.tj0,o.tj1});
            open = next;
        }
        for(auto &o : open)
        done.push_back({o.ta,o.tb,o.tj0,o.tj1});
        return;
    }

    const int nx = t1i-t0i+1, ny = t1j-t0j+1;
    if(nx<=0 || ny<=0)
    return;

    vector<unsigned char> A((size_t)nx*ny,0);
    int ilo=nx, ihi=-1, jlo=ny, jhi=-1;
    for(int a=0; a<nx; ++a)
    for(int d=0; d<ny; ++d)
    if(M[(size_t)(t0i+a)*gty+t0j+d])
    {
        A[(size_t)a*ny+d]=1;
        ilo=MIN(ilo,a); ihi=MAX(ihi,a); jlo=MIN(jlo,d); jhi=MAX(jhi,d);
    }

    vector<int> h(nx), st(nx+1);
    while(ihi>=ilo)
    {
        // the largest rectangle below every row: the histogram of the heights of the marked columns
        long best=0;
        int ba=0, bb=0, bc=0, bd=0, bedge=0;
        std::fill(h.begin(),h.end(),0);
        for(int d=jlo; d<=jhi; ++d)
        {
            int sp=0;
            for(int a=ilo; a<=ihi+1; ++a)
            {
                const int ha = (a<=ihi && A[(size_t)a*ny+d]) ? h[a]+1 : 0;
                if(a<=ihi)
                h[a]=ha;
                while(sp>0 && h[st[sp-1]]>=ha)
                {
                    const int hh = h[st[--sp]];
                    const int left = (sp>0) ? st[sp-1]+1 : ilo;
                    const int w = a-left;
                    const long ar = (long)hh*w;
                    const int edge = MIN(hh,w);
                    if(ar>best || (ar==best && ar>0 && edge>bedge))
                    {
                        best=ar; ba=left; bb=a-1; bc=d-hh+1; bd=d; bedge=edge;
                    }
                }
                st[sp++]=a;
            }
        }
        if(best==0)
        break;

        done.push_back({t0i+ba,t0i+bb,t0j+bc,t0j+bd});
        for(int a=ba; a<=bb; ++a)
        for(int d=bc; d<=bd; ++d)
        A[(size_t)a*ny+d]=0;

        // the range of what is left
        int nilo=nx, nihi=-1, njlo=ny, njhi=-1;
        for(int a=ilo; a<=ihi; ++a)
        for(int d=jlo; d<=jhi; ++d)
        if(A[(size_t)a*ny+d])
        {
            nilo=MIN(nilo,a); nihi=MAX(nihi,a); njlo=MIN(njlo,d); njhi=MAX(njhi,d);
        }
        ilo=nilo; ihi=nihi; jlo=njlo; jhi=njhi;
    }
}

// rects 2 (G 14 2 of SFLOW): the rectangles of the marked tiles of every level, the largest first (rects 1), then merged:
// the box around two or more rectangles replaces them when it computes fewer cells than they do on their own.  A patch
// computes EXT cells beyond its box on every side and fills the ghost cells around them, so a front at an angle to the
// grid or a refined region with notches gives many small patches whose cells around the boxes cost more than the
// unmarked tiles a common box takes in.  Cost of a rectangle: (W + 2 g)(H + 2 gy) with W, H its cells, g = EXT + 1
// (the EXT cells and about one cell for the ghost cells it fills: a filled cell costs a fraction of a computed one),
// gy = EY + 1 (0 on a 2D grid: no cells beyond the box in y).  The box may only take tiles that the level may refine:
// not forbidden (in- and outflow, relaxation zones, dry band) and, on level 2 and above, properly nested in the
// tiles of the level below (as grown already: coarse first).  Merging stops when no box saves cells, so the cells
// the patches compute never grow; the refined area does (the unmarked tiles in the boxes), the levels above do not
// change (their tiles stay nested in the grown tiles).  The tile maps are global: every rank finds the same boxes.
// Multi-block grids: no merging (the rectangles of rects 1).
void reefamr::cluster_tiles(vector<vector<unsigned char>> &M, const std::function<bool(int,int,int)> &forbidden)
{
    const int T = tile;
    crect.assign(maxlev+1,vector<std::array<int,4>>());

    const double g = double(EXT+1);
    const double gy = (EY>0 || sy==1) ? double(EY+1) : 0.0;

    for(int l=1; l<=maxlev; ++l)
    {
        const int gx = gtnx[l], gyn = gtny[l];
        vector<std::array<int,4>> R;
        tile_rects(M[l],gyn,0,gx-1,0,gyn-1,1,R);

        if(nblk>0 || R.size()<2)
        {
            crect[l] = R;
            continue;
        }

        // the cells of a rectangle of tiles (clipped to the index space of the level)
        const int NXl = (GNXV<<l), NYl = (GNYV<<ysh(l));
        auto cost = [&](const std::array<int,4> &r)
        {
            const int I0 = r[0]*T, I1 = MIN((r[1]+1)*T-1,NXl-1);
            const int J0 = r[2]*T, J1 = MIN((r[3]+1)*T-1,NYl-1);
            return (double(I1-I0+1)+2.0*g)*(double(J1-J0+1)+2.0*gy);
        };

        // the tiles the level may refine: marked, or neither forbidden nor outside the proper nesting in level l-1
        vector<unsigned char> A(M[l].size(),0);
        for(int ti=0; ti<gx; ++ti)
        for(int tj=0; tj<gyn; ++tj)
        {
            const size_t t = (size_t)ti*gyn+tj;
            if(M[l][t])
            {
                A[t] = 1;
                continue;
            }
            if(forbidden(l,ti,tj))
            continue;

            bool ok = true;
            if(l>=2)
            {
                int a0 = (ti*T)/2-nest, a1 = ((ti+1)*T-1)/2+nest;
                int d0 = ((tj*T)>>sy)-nest, d1 = (((tj+1)*T-1)>>sy)+nest;
                a0 = MAX(a0,0)/T; a1 = MIN(a1,(GNXV<<(l-1))-1)/T;
                d0 = MAX(d0,0)/T; d1 = MIN(d1,(GNYV<<ysh(l-1))-1)/T;
                for(int a=a0; a<=a1 && ok; ++a)
                for(int d=d0; d<=d1 && ok; ++d)
                if(!M[l-1][(size_t)a*gtny[l-1]+d])
                ok = false;
            }
            if(ok)
            A[t] = 1;
        }

        // greedy: the merge that saves the most cells first, until none saves any.  A box takes the rectangles inside
        // it along; one that it cuts stops the merge
        vector<char> alive(R.size(),1);
        vector<double> c(R.size());
        for(size_t k=0; k<R.size(); ++k)
        c[k] = cost(R[k]);

        for(;;)
        {
            double best = 0.5;
            std::array<int,4> bbox = {0,0,0,0};
            const size_t n = R.size();
            for(size_t i=0; i<n; ++i)
            if(alive[i])
            for(size_t j=i+1; j<n; ++j)
            if(alive[j])
            {
                // only neighbours (at most two tiles apart): far rectangles hardly ever save cells
                const int gxp = MAX(R[i][0],R[j][0]) - MIN(R[i][1],R[j][1]) - 1;
                const int gyp = MAX(R[i][2],R[j][2]) - MIN(R[i][3],R[j][3]) - 1;
                if(gxp>2 || gyp>2)
                continue;

                const std::array<int,4> b = {MIN(R[i][0],R[j][0]),MAX(R[i][1],R[j][1]),MIN(R[i][2],R[j][2]),MAX(R[i][3],R[j][3])};
                double sum = 0.0;
                bool cut = false;
                for(size_t k=0; k<n && !cut; ++k)
                if(alive[k])
                {
                    const bool in = R[k][0]>=b[0] && R[k][1]<=b[1] && R[k][2]>=b[2] && R[k][3]<=b[3];
                    const bool out = R[k][1]<b[0] || R[k][0]>b[1] || R[k][3]<b[2] || R[k][2]>b[3];
                    if(in)
                    sum += c[k];
                    else if(!out)
                    cut = true;
                }
                if(cut)
                continue;

                const double gain = sum - cost(b);
                if(gain<=best)
                continue;

                bool ok = true;
                for(int a=b[0]; a<=b[1] && ok; ++a)
                for(int d=b[2]; d<=b[3] && ok; ++d)
                if(!A[(size_t)a*gyn+d])
                ok = false;
                if(!ok)
                continue;

                best = gain;
                bbox = b;
            }

            if(best<=0.5)
            break;

            for(size_t k=0; k<n; ++k)
            if(alive[k] && R[k][0]>=bbox[0] && R[k][1]<=bbox[1] && R[k][2]>=bbox[2] && R[k][3]<=bbox[3])
            alive[k] = 0;
            R.push_back(bbox);
            alive.push_back(1);
            c.push_back(cost(bbox));
            ++clu_merges;
        }

        for(size_t k=0; k<R.size(); ++k)
        if(alive[k])
        {
            crect[l].push_back(R[k]);
            for(int a=R[k][0]; a<=R[k][1]; ++a)
            for(int d=R[k][2]; d<=R[k][3]; ++d)
            if(!M[l][(size_t)a*gyn+d])
            {
                M[l][(size_t)a*gyn+d] = 1;
                ++clu_tiles;
            }
        }
    }
}

// body_whole: every hull whole in one patch of every level.  What a patch computes for a hull (its footprint, the
// cells that it cuts, the fill of its interior) is local to the patch and the cells around the patch hold no hull, so
// a patch edge through a hull leaves its two sides with different closed faces.  The union of the old and the new
// zone of a body that moves or turns is not a rectangle, and its rectangles (tile_rects) cut the hull.
//
// The box of a body on level l holds the tiles of its zone and of the footprint of its box on level l+1.  The box of
// the current layout stays while it holds that one, else it is the box around both, each with at most par.lazy times
// the tiles.  Boxes that overlap or touch become one, where the box around them has at most par.lazy times their tiles
// (touching ones: exactly their tiles); else overlapping boxes are cut between the hulls, and a box around both only
// where no such cut exists.  Next to cells that no patch may cover (relaxation zones, in- and outflow, dry band) the
// box is trimmed, down to the hull and a few cells; where the hull itself reaches them, the body is not refined on
// this level.

// the tiles of level l-1 that proper nesting needs below the tiles r of level l
std::array<int,4> reefamr::nest_tiles(int l, const std::array<int,4> &r) const
{
    const int T = tile;
    const int a0 = MAX((r[0]*T)/2-nest,0), a1 = MIN(((r[1]+1)*T-1)/2+nest,(GNXV<<(l-1))-1);
    const int d0 = MAX(((r[2]*T)>>sy)-nest,0), d1 = MIN((((r[3]+1)*T-1)>>sy)+nest,(GNYV<<ysh(l-1))-1);
    return {a0/T,a1/T,d0/T,d1/T};
}

// a tile that level l may refine: not forbidden, on level 2 and above with the tiles below it
bool reefamr::body_tile(int l, int ti, int tj, const std::function<bool(int,int,int)> &forbidden)
{
    unsigned char &b = body_ok[l][(size_t)ti*gtny[l]+tj];
    if(b==2)
    {
        bool good = !forbidden(l,ti,tj);
        if(good && l>1)
        {
            const std::array<int,4> n = nest_tiles(l,{ti,ti,tj,tj});
            for(int a=n[0]; a<=n[1] && good; ++a)
            for(int d=n[2]; d<=n[3] && good; ++d)
            good = body_tile(l-1,a,d,forbidden);
        }
        b = good ? 1 : 0;
    }
    return b==1;
}

// the tiles of the zone (body_zone) and of the hull with three cells of the level around it (body_hull) of every body
void reefamr::body_boxes_ini()
{
    lexer *p = p0;
    const int nb = (int)zones.size(), nl = maxlev+1, T = tile, BIG = 1<<28;

    body_ok.assign(nl,vector<unsigned char>());
    for(int l=1; l<=maxlev; ++l)
    body_ok[l].assign((size_t)gtnx[l]*gtny[l],2);
    body_zone.assign(nl,vector<std::array<int,4>>(nb,{0,-1,0,-1}));
    body_hull = body_zone;
    if(nb==0)
    return;

    // in the level-0 cells: the zone (as zone_test), then the hull per level; minima, and maxima with the sign changed
    vector<int> v((size_t)nb*nl*4,BIG);
    for(int m=0; m<nb; ++m)
    if(zones[m].smin<zones[m].smax)
    for(int l=0; l<nl; ++l)
    {
        const reefamr_zone &z = zones[m];
        int *q = &v[(size_t)(m*nl+l)*4];
        for(int ii=0; ii<NX0; ++ii)
        {
            const double x = p->XP[ii+marge], a = p->XN[ii+marge], b = p->XN[ii+marge+1], pad = 3.0*(b-a)/double(1<<l);
            if(l==0 ? (x>=z.cx+z.sback && x<=z.cx+z.sfront) : (b>=z.bx0-pad && a<=z.bx1+pad))
            {
            q[0] = MIN(q[0],ii+O0i);
            q[1] = MIN(q[1],-(ii+O0i));
            }
        }
        for(int jj=0; jj<NY0; ++jj)
        {
            const double y = p->YP[jj+marge], a = p->YN[jj+marge], b = p->YN[jj+marge+1], pad = 3.0*(b-a)/double(1<<ysh(l));
            if(l==0 ? (y>=z.cy+z.nlo && y<=z.cy+z.nhi) : (sy==0 || (b>=z.by0-pad && a<=z.by1+pad)))
            {
            q[2] = MIN(q[2],jj+O0j);
            q[3] = MIN(q[3],-(jj+O0j));
            }
        }
    }
    MPI_Allreduce(MPI_IN_PLACE,&v[0],(int)v.size(),MPI_INT,MPI_MIN,reef3d_comm());

    auto tiles = [&](int l, const int *q) -> std::array<int,4>
    {
        if(q[0]==BIG || q[2]==BIG)
        return {0,-1,0,-1};
        return {(q[0]<<l)/T,(((1-q[1])<<l)-1)/T,(q[2]<<ysh(l))/T,(((1-q[3])<<ysh(l))-1)/T};
    };
    for(int m=0; m<nb; ++m)
    for(int l=1; l<nl; ++l)
    {
        body_zone[l][m] = tiles(l,&v[(size_t)(m*nl)*4]);
        body_hull[l][m] = tiles(l,&v[(size_t)(m*nl+l)*4]);
    }
}

// level l (the finest first, M with the flags and the footprint of level l+1): the boxes body_new[l], filled in M
void reefamr::body_boxes(int l, vector<unsigned char> &M, const std::function<bool(int,int,int)> &forbidden)
{
    typedef std::array<int,4> box;
    const int gy = gtny[l];
    auto cnt = [](const box &b) {return (b[1]<b[0] || b[3]<b[2]) ? 0.0 : double(b[1]-b[0]+1)*double(b[3]-b[2]+1);};
    auto cup = [](const box &a, const box &b) {return box{MIN(a[0],b[0]),MAX(a[1],b[1]),MIN(a[2],b[2]),MAX(a[3],b[3])};};
    auto holds = [](const box &a, const box &b) {return a[0]<=b[0] && a[1]>=b[1] && a[2]<=b[2] && a[3]>=b[3];};
    auto meet = [](const box &a, const box &b) {return a[0]<=b[1] && b[0]<=a[1] && a[2]<=b[3] && b[2]<=a[3];};
    auto fits = [&](const box &b)
    {
        for(int a=b[0]; a<=b[1]; ++a)
        for(int d=b[2]; d<=b[3]; ++d)
        if(!body_tile(l,a,d,forbidden))
        return false;
        return true;
    };

    struct need { box z, core, hull; }; // the box wanted, what it has to hold at least, the hull
    vector<need> N;
    vector<box> none;                   // bodies without this level

    for(size_t m=0; m<body_zone[l].size(); ++m)
    {
        need q = {body_zone[l][m],body_hull[l][m],body_hull[l][m]};
        if(cnt(q.z)==0.0)
        continue;
        if(cnt(q.core)==0.0)
        q.core = q.hull = q.z;
        q.z = cup(q.z,q.core);
        
        // the footprint of the level above (its tiles may be refined here: body_tile)
        if(l<maxlev)
        for(const box &f : body_new[l+1])
        if(holds(f,body_hull[l+1][m]))
        {
            const box n = nest_tiles(l+1,f);
            q.core = n;
            q.z = cup(q.z,n);
        }

        if(!fits(q.core))
        {
            none.push_back(q.z);
            continue;
        }

        // trimmed: grown from the core on all sides in turn, as far as the level may refine
        if(!fits(q.z))
        {
            box b = q.core;
            for(bool more=true; more; )
            {
                more = false;
                for(int s=0; s<4; ++s)
                {
                    if(b[s]==q.z[s])
                    continue;
                    box e = b;
                    e[s] += (s%2==0) ? -1 : 1;
                    box strip = e;
                    strip[s-s%2] = strip[s-s%2+1] = e[s];
                    if(fits(strip))
                    {
                    b = e;
                    more = true;
                    }
                }
            }
            q.z = b;
        }

        // the box of the current layout
        for(const box &o : body_now[l])
        if(meet(o,q.z))
        {
            const box u = cup(o,q.z);
            if(cnt(u)<=par.lazy*cnt(q.z) && fits(u))
            {
            q.z = u;
            break;
            }
        }
        N.push_back(q);
    }

    // boxes that overlap or touch
    auto join = [&](size_t a, size_t b)
    {
        N[a].z = cup(N[a].z,N[b].z);
        N[a].hull = cup(N[a].hull,N[b].hull);
        N.erase(N.begin()+b);
    };
    for(bool again=true; again; )
    {
        again = false;
        for(size_t a=0; a<N.size() && !again; ++a)
        for(size_t b=a+1; b<N.size() && !again; ++b)
        {
            box &A = N[a].z, &B = N[b].z;
            const box u = cup(A,B);
            const box o = {MAX(A[0],B[0]),MIN(A[1],B[1]),MAX(A[2],B[2]),MIN(A[3],B[3])};
            const double both = cnt(A) + cnt(B) - cnt(o);
            
            // apart, or side by side
            if(!meet(A,B))
            {
                if(cnt(u)==both)
                {
                join(a,b);
                again = true;
                }
                continue;
            }

            const bool may = fits(u);
            if(may && cnt(u)<=par.lazy*both)
            {
            join(a,b);
            again = true;
            continue;
            }
            
            // cut in the overlap between the hulls, along x or y; the tiles that fall out of both boxes stay marked
            for(int s=0; s<4 && !again; s+=2)
            {
                const box &ha = N[a].hull, &hb = N[b].hull;
                const bool first = ha[s+1]<hb[s];
                if(!first && !(hb[s+1]<ha[s]))
                continue;
                box &lo = first ? A : B, &hi = first ? B : A;
                const int e0 = MAX(first ? ha[s+1] : hb[s+1],o[s]-1), e1 = MIN((first ? hb[s] : ha[s])-1,o[s+1]);
                if(e0>e1)
                continue;
                const int e = (e0+e1)/2;        // the last tile of the lower box
                for(const box *q : {&A,&B})
                for(int i=(*q)[0]; i<=(*q)[1]; ++i)
                for(int d=(*q)[2]; d<=(*q)[3]; ++d)
                M[(size_t)i*gy+d] = 1;
                lo[s+1] = MIN(lo[s+1],e);
                hi[s] = MAX(hi[s],e+1);
                again = true;
            }
            
            if(!again && may)
            {
            join(a,b);
            again = true;
            }
        }
    }

    for(const box &b : none)
    for(int a=b[0]; a<=b[1]; ++a)
    for(int d=b[2]; d<=b[3]; ++d)
    M[(size_t)a*gy+d] = 0;

    body_new[l].clear();
    for(const need &q : N)
    {
        for(int a=q.z[0]; a<=q.z[1]; ++a)
        for(int d=q.z[2]; d<=q.z[3]; ++d)
        M[(size_t)a*gy+d] = 1;
        body_new[l].push_back(q.z);
    }

    if(!none.empty() && !body_told && p0->mpirank==0)
    {
    cout<<par.name<<": a body reaches the cells that may not be refined (relaxation zone, in- or outflow, dry band): "
        <<"not refined on level "<<l<<" there"<<endl;
    body_told = true;
    }
}

// the rectangles of every level: the boxes of the bodies whole, the other marked tiles around them (the order of
// tile_rects)
void reefamr::body_rects(const vector<vector<unsigned char>> &M)
{
    crect.assign(maxlev+1,vector<std::array<int,4>>());
    for(int l=1; l<=maxlev; ++l)
    {
        const int gx = gtnx[l], gy = gtny[l];
        vector<unsigned char> R = M[l];
        vector<std::array<int,4>> all;
        for(const std::array<int,4> &b : body_new[l])
        {
            // two boxes that overlap (body_boxes could not join them): the second one in rectangles
            bool whole = true;
            for(int a=b[0]; a<=b[1] && whole; ++a)
            for(int d=b[2]; d<=b[3] && whole; ++d)
            whole = R[(size_t)a*gy+d]!=0;
            if(!whole)
            continue;
            all.push_back(b);
            for(int a=b[0]; a<=b[1]; ++a)
            for(int d=b[2]; d<=b[3]; ++d)
            R[(size_t)a*gy+d] = 0;
        }
        vector<std::array<int,4>> rest;
        tile_rects(R,gy,0,gx-1,0,gy-1,par.rects,rest);
        all.insert(all.end(),rest.begin(),rest.end());
        std::stable_sort(all.begin(),all.end(),[](const std::array<int,4> &a, const std::array<int,4> &b)
                         {return a[3]!=b[3] ? a[3]<b[3] : a[0]<b[0];});
        crect[l] = all;
    }
}

// the rectangles of level l in the tile range [t0i,t1i] x [t0j,t1j]
void reefamr::level_rects(int l, const vector<unsigned char> &Ml, int t0i, int t1i, int t0j, int t1j, vector<std::array<int,4>> &done)
{
    if((par.rects!=2 && !body_on) || l>=(int)crect.size())
    {
        tile_rects(Ml,gtny[l],t0i,t1i,t0j,t1j,par.rects,done);
        return;
    }

    done.clear();
    for(const auto &r : crect[l])
    {
        const std::array<int,4> q = {MAX(r[0],t0i),MIN(r[1],t1i),MAX(r[2],t0j),MIN(r[3],t1j)};
        if(q[0]<=q[1] && q[2]<=q[3])
        done.push_back(q);
    }
}

// rects 3: the same for the cells [cx0,cx1] x [cy0,cy1] (block b) of this rank, with the patches that are there.  A front
// that moves adds a few tiles at a time; rectangles made anew from the whole map then nearly all change, and every patch is
// built again.  The rectangle of a patch stays as long as all its tiles are marked and it has a certain size (KEEP tiles),
// the other tiles are divided anew, the largest rectangle first: the small pieces at the front grow together as it moves on.
// The layout thus depends on the one before; a restart on the same ranks takes the rectangles of the checkpoint
void reefamr::keep_rects(int l, const vector<unsigned char> &Ml, int cx0, int cx1, int cy0, int cy1, int b,
                         const vector<reefamr_patch*> &oldP, bool initial, bool restoring, vector<std::array<int,4>> &done)
{
    const int T = tile, gty = gtny[l];
    const int KEEP = (sy==0) ? 4 : 16;

    vector<unsigned char> R = Ml;
    vector<std::array<int,4>> held, rest;

    auto hold = [&](int I0, int I1, int J0, int J1, int nmin)
    {
        const std::array<int,4> q = {I0/T,I1/T,J0/T,J1/T};
        if(I0<cx0 || I1>cx1 || J0<cy0 || J1>cy1 || (q[1]-q[0]+1)*(q[3]-q[2]+1)<nmin)
        return;
        for(int a=q[0]; a<=q[1]; ++a)
        for(int d=q[2]; d<=q[3]; ++d)
        if(!R[(size_t)a*gty+d])
        return;
        for(int a=q[0]; a<=q[1]; ++a)
        for(int d=q[2]; d<=q[3]; ++d)
        R[(size_t)a*gty+d] = 0;
        held.push_back(q);
    };

    if(restoring)
    {
        if(keep_ranks)
        for(const reefamr_gpatch &g : GPckpt)
        if(g.lev==l && g.rank==p0->mpirank)
        hold(g.I0,g.I1,g.J0,g.J1,1);
    }
    else
    if(!initial)
    for(const reefamr_patch *c : oldP)
    if(c->lev==l && c->blk==b)
    hold(c->I0,c->I1,c->J0,c->J1,KEEP);

    tile_rects(R,gty,cx0/T,cx1/T,cy0/T,cy1/T,1,rest);
    done = held;
    done.insert(done.end(),rest.begin(),rest.end());
}

void reefamr::regrid(lexer *p, ghostcell *pgc, bool initial)
{
    // restart (I 45): the regrid to the layout of the checkpoint restores the hierarchy only; the
    // hysteresis ages of the tiles and the regrid count stay those of the checkpoint
    const bool restore_in = !layoutM.empty();
    const vector<vector<unsigned char>> tage_ckpt = restore_in ? tage : vector<vector<unsigned char>>();
    const int regrids_ckpt = regrids;

    // the measured cost model (G 41 0): the window since the last regrid is a sample
    load_window(p,!initial && !restore_in);
    const bool forced = force_place;
    force_place = false;

    amr_regrid_clock rclock;     // load statistics (G 43)
    const int T = tile;
    const int old_total = patches_total;

    // current hierarchy: final state with filled ghost cells
    double rt0 = MPI_Wtime();
    regrid_prepare(pgc);
    rgt[0] += MPI_Wtime()-rt0;
    rt0 = MPI_Wtime();

    // ---- tile maps, finest first: flags of the next coarser level, the refinement boxes
    //      and the footprint of the finer level grown by the nesting width
    vector<vector<unsigned char>> M(maxlev+1);

    if(par.zones)
    zone_setup(p);
    
    // every hull whole in one patch per level
    body_keep = false;
    body_on = par.body_whole && par.zones && par.zalign && nblk==0 && p->geo_curv!=1;
    if(body_on)
    {
    body_boxes_ini();
    body_new.assign(maxlev+1,vector<std::array<int,4>>());
    body_now.resize(maxlev+1);
    }

    // cells that no patch may cover now (dry or shallow cells of the module), grown by dryband
    const bool dyn = par.dryband>0;
    if(dyn)
    {
        const int B = par.dryband;
        forbidd.assign((size_t)GNXV*GNYV,0);
        for(int ii=0; ii<NX0; ++ii)
        for(int jj=0; jj<NY0; ++jj)
        if(cell_unfit(ii,jj))
        {
            int I=ii+O0i, J=jj+O0j;
            for(int a=MAX(I-B,0); a<=MIN(I+B,GNX-1); ++a)
            for(int d=MAX(J-B,0); d<=MIN(J+B,GNY-1); ++d)
            forbidd[(size_t)a*GNYV+d]=1;
        }

        // multi-block: the cells of the blocks 1.. (the band within the block)
        for(int id : lev[0])
        {
            reefamr_patch *c = P[id];
            for(int ii=EXT; ii<EXT+c->nx; ++ii)
            for(int jj=EXT; jj<EXT+c->ny; ++jj)
            if(cell_unfit_patch(c,ii,jj))
            {
                int I=ii-EXT+c->I0, J=jj-EXT+c->J0;
                for(int a=MAX(I-B,c->I0); a<=MIN(I+B,c->I1); ++a)
                for(int d=MAX(J-B,c->J0); d<=MIN(J+B,c->J1); ++d)
                forbidd[(size_t)a*GNYV+d]=1;
            }
        }
        global_or(forbidd);
    }

    auto tile_forbidden = [&](int l, int ti, int tj)
    {
        int a0 = (ti*T)>>l, a1 = (MIN((ti+1)*T,GNXV<<l)-1)>>l;
        int d0 = (tj*T)>>ysh(l), d1 = (MIN((tj+1)*T,GNYV<<ysh(l))-1)>>ysh(l);
        for(int a=a0; a<=a1; ++a)
        for(int d=d0; d<=d1; ++d)
        if(forbid0[(size_t)a*GNYV+d] || (dyn && forbidd[(size_t)a*GNYV+d]))
        return true;
        return false;
    };

    for(int l=maxlev; l>=1; --l)
    {
        M[l].assign((size_t)gtnx[l]*gtny[l],0);

        tag(l-1,M[l]);

        // every cell of the box, the solid ones as well: a box with solids in it (buildings, piers) stays one rectangle
        // of tiles instead of a frame of small patches around every tile that lies in a solid
        for(size_t q=0; q+3<par.rbox.size(); q+=4)
        SLICEBASELOOP
        {
            // curvilinear grid: the cell centres (as F 72), not the logical coordinates
            const double xc = (p->geo_curv==1) ? p->XC2D[(i-p->imin)*p->jmax+(j-p->jmin)] : p->XP[IP];
            const double yc = (p->geo_curv==1) ? p->YC2D[(i-p->imin)*p->jmax+(j-p->jmin)] : p->YP[JP];
            if(xc>=par.rbox[q] && xc<=par.rbox[q+1] && yc>=par.rbox[q+2] && yc<=par.rbox[q+3])
            {
                int I=i+O0i, J=j+O0j;
                if(nblk>0 && native_ring(I,J))
                continue;
                for(int ti=(I<<l)/T; ti<=(((I+1)<<l)-1)/T; ++ti)
                for(int tj=(J<<ysh(l))/T; tj<=(((J+1)<<ysh(l))-1)/T; ++tj)
                M[l][(size_t)ti*gtny[l]+tj]=1;
            }
        }

        // multi-block: the cells of the blocks of this rank
        for(size_t q=0; q+3<par.rbox.size(); q+=4)
        for(int id : lev[0])
        {
            reefamr_patch *c = P[id];
            lexer *pp = c->pp;
            for(int ii=EXT; ii<EXT+c->nx; ++ii)
            for(int jj=EXT; jj<EXT+c->ny; ++jj)
            {
                const int k = (ii-pp->imin)*pp->jmax+(jj-pp->jmin);
                if(pp->XC2D[k]>=par.rbox[q] && pp->XC2D[k]<=par.rbox[q+1] && pp->YC2D[k]>=par.rbox[q+2] && pp->YC2D[k]<=par.rbox[q+3])
                {
                    int I=ii-EXT+c->I0, J=jj-EXT+c->J0;
                    for(int ti=(I<<l)/T; ti<=(((I+1)<<l)-1)/T; ++ti)
                    for(int tj=(J<<ysh(l))/T; tj<=(((J+1)<<ysh(l))-1)/T; ++tj)
                    M[l][(size_t)ti*gtny[l]+tj]=1;
                }
            }
        }

        if(par.zones)
        SLICELOOP4
        if(p->geo_curv==1 ? zone_test(p->XC2D[(i-p->imin)*p->jmax+(j-p->jmin)],p->YC2D[(i-p->imin)*p->jmax+(j-p->jmin)])
                          : zone_test(p->XP[IP],p->YP[JP]))
        {
            // curvilinear grid: the cell centres (as the boxes above); multi-block: not the ring
            int I=i+O0i, J=j+O0j;
            if(nblk>0 && native_ring(I,J))
            continue;
            for(int ti=(I<<l)/T; ti<=(((I+1)<<l)-1)/T; ++ti)
            for(int tj=(J<<ysh(l))/T; tj<=(((J+1)<<ysh(l))-1)/T; ++tj)
            M[l][(size_t)ti*gtny[l]+tj]=1;
        }

        // multi-block: the zone in the cells of the blocks of this rank
        if(par.zones)
        for(int id : lev[0])
        {
            reefamr_patch *c = P[id];
            lexer *pp = c->pp;
            for(int ii=EXT; ii<EXT+c->nx; ++ii)
            for(int jj=EXT; jj<EXT+c->ny; ++jj)
            {
                const int k = (ii-pp->imin)*pp->jmax+(jj-pp->jmin);
                if(zone_test(pp->XC2D[k],pp->YC2D[k]))
                {
                    int I=ii-EXT+c->I0, J=jj-EXT+c->J0;
                    for(int ti=(I<<l)/T; ti<=(((I+1)<<l)-1)/T; ++ti)
                    for(int tj=(J<<ysh(l))/T; tj<=(((J+1)<<ysh(l))-1)/T; ++tj)
                    M[l][(size_t)ti*gtny[l]+tj]=1;
                }
            }
        }

        global_or(M[l]);

        // the current layout without the boxes of the bodies (body_boxes keeps or moves them): the tiles that the
        // hysteresis and the lazy layout may keep
        vector<unsigned char> own;
        if(body_on && gtile[l].size()==M[l].size())
        {
            own = gtile[l];
            for(const auto &b : body_now[l])
            for(int a=b[0]; a<=b[1]; ++a)
            for(int d=b[2]; d<=b[3]; ++d)
            own[(size_t)a*gtny[l]+d] = 0;
        }
        const vector<unsigned char> &cur = body_on ? own : gtile[l];

        // hysteresis: a refined tile is kept until it has not been flagged for keep
        // regrids, so that a flag which drops below the threshold for a moment does not remove
        // and rebuild the patch
        if(keep>0)
        {
            vector<unsigned char> &A = tage[l];
            if(A.size()!=M[l].size())
            A.assign(M[l].size(),255);

            const bool old = cur.size()==M[l].size();
            for(size_t t=0; t<M[l].size(); ++t)
            {
                if(M[l][t])
                A[t] = 0;
                else if(A[t]<255)
                ++A[t];

                if(!initial && old && !M[l][t] && cur[t] && A[t]<=keep)
                M[l][t] = 1;
            }
        }

        if(l<maxlev)
        for(int ti=0; ti<gtnx[l+1]; ++ti)
        for(int tj=0; tj<gtny[l+1]; ++tj)
        if(M[l+1][(size_t)ti*gtny[l+1]+tj])
        {
            int a0 = (ti*T)/2-nest, a1 = ((ti+1)*T-1)/2+nest;
            int d0 = ((tj*T)>>sy)-nest, d1 = (((tj+1)*T-1)>>sy)+nest;
            a0 = MAX(a0,0)/T; a1 = MIN(a1,(GNXV<<l)-1)/T;
            d0 = MAX(d0,0)/T; d1 = MIN(d1,(GNYV<<ysh(l))-1)/T;
            for(int a=a0; a<=a1; ++a)
            for(int d=d0; d<=d1; ++d)
            M[l][(size_t)a*gtny[l]+d]=1;
        }

        // multi-block: the refinement continues across the interfaces
        blocks_propagate(l,M[l],false);

        for(int ti=0; ti<gtnx[l]; ++ti)
        for(int tj=0; tj<gtny[l]; ++tj)
        if(M[l][(size_t)ti*gtny[l]+tj] && tile_forbidden(l,ti,tj))
        M[l][(size_t)ti*gtny[l]+tj]=0;

        blocks_propagate(l,M[l],true);

        if(body_on)
        body_boxes(l,M[l],tile_forbidden);

        // lazy layout: the refined tiles of the current layout stay as long as the union with the
        // flagged tiles is at most par.lazy times the flagged tiles.  A patch is kept only with
        // exactly its old box, so every tile that comes or goes rebuilds the patches of the rank
        // (lexer, fdm, kernels, multigrid, body grids); with the union a zone that oscillates
        // with the body settles after one period.  The map is global, all ranks decide alike
        if(par.lazy>0.0 && !initial && cur.size()==M[l].size())
        {
            long nflag=0, nunion=0;
            for(size_t t=0; t<M[l].size(); ++t)
            {
                nflag += M[l][t] ? 1 : 0;
                nunion += (M[l][t] || cur[t]) ? 1 : 0;
            }

            // (a tile of the layout that is forbidden now, e.g. fallen dry, is not kept)
            if(nflag>0 && double(nunion)<=par.lazy*double(nflag))
            for(size_t t=0; t<M[l].size(); ++t)
            if(cur[t] && !(dyn && tile_forbidden(l,(int)(t/gtny[l]),(int)(t%gtny[l]))))
            M[l][t] = 1;
        }
    }

    // proper nesting (the forbidden tiles can break it): coarse first
    for(int l=2; l<=maxlev; ++l)
    for(int ti=0; ti<gtnx[l]; ++ti)
    for(int tj=0; tj<gtny[l]; ++tj)
    if(M[l][(size_t)ti*gtny[l]+tj])
    {
        int a0 = (ti*T)/2-nest, a1 = ((ti+1)*T-1)/2+nest;
        int d0 = ((tj*T)>>sy)-nest, d1 = (((tj+1)*T-1)>>sy)+nest;
        a0 = MAX(a0,0)/T; a1 = MIN(a1,(GNXV<<(l-1))-1)/T;
        d0 = MAX(d0,0)/T; d1 = MIN(d1,(GNYV<<ysh(l-1))-1)/T;
        bool ok=true;
        for(int a=a0; a<=a1 && ok; ++a)
        for(int d=d0; d<=d1 && ok; ++d)
        if(!M[l-1][(size_t)a*gtny[l-1]+d])
        ok=false;

        if(!ok)
        M[l][(size_t)ti*gtny[l]+tj]=0;
    }

    // ---- restart (I 45): the tile maps of the checkpoint
    const bool restoring = !layoutM.empty();
    if(restoring)
    {
        for(int l=1; l<=maxlev && l<(int)layoutM.size(); ++l)
        if(layoutM[l].size()==M[l].size())
        M[l] = layoutM[l];
        layoutM.clear();

        // the boxes of the bodies: the tiles 2 + their number (ckpt_write_layout)
        if(body_on)
        body_keep = true;
        if(body_on)
        for(int l=1; l<=maxlev; ++l)
        {
            vector<std::array<int,4>> B;
            for(int ti=0; ti<gtnx[l]; ++ti)
            for(int tj=0; tj<gtny[l]; ++tj)
            {
                const int m = int(M[l][(size_t)ti*gtny[l]+tj])-2;
                if(m<0)
                continue;
                if(m>=(int)B.size())
                B.resize(m+1,{gtnx[l],-1,gtny[l],-1});
                B[m] = {MIN(B[m][0],ti),MAX(B[m][1],ti),MIN(B[m][2],tj),MAX(B[m][3],tj)};
            }
            body_new[l] = B;
            if(!B.empty())
            body_keep = false;
        }
        for(int l=1; l<=maxlev; ++l)
        for(unsigned char &m : M[l])
        m = m ? 1 : 0;
    }

    // ---- lazy layout: the tile maps did not change, the hierarchy stays as it is
    if(par.lazy>0.0 && !initial && !forced && !restoring)
    {
        bool same = true;
        for(int l=1; l<=maxlev && same; ++l)
        if(gtile[l]!=M[l] || (body_on && body_now[l]!=body_new[l]))
        same = false;

        if(same)
        {
            ++regrids_skipped;
            rgt[1] += MPI_Wtime()-rt0;
            return;
        }
    }

    regrid_change(pgc);

    // ---- rects 2: the rectangles of every level merged where that saves cells, the tile maps grown by them
    if(body_on)
    {
    body_rects(M);
    // (a restart from a layout without the boxes: all its rectangles, so that the next regrid does not keep them)
    body_now = body_keep ? crect : body_new;
    }
    else
    if(par.rects==2)
    cluster_tiles(M,tile_forbidden);

    // ---- patches: marked tiles merged into rectangles, cut at the rank box (multi-block: at the
    //      block faces as well; the level-0 blocks stay first in the patch list)
    vector<reefamr_patch*> oldP = P;
    vector<char> kept(oldP.size(),0);
    vector<reefamr_patch*> newP;
    vector<vector<int>> newlev(maxlev+1);

    for(size_t k=0; k<oldP.size(); ++k)
    if(oldP[k]->lev==0)
    {
        kept[k]=1;
        newlev[0].push_back((int)newP.size());
        newP.push_back(oldP[k]);
    }

    if(par.place>0)
    place_patches(p,pgc,M,oldP,kept,newP,newlev);
    else
    for(int l=1; l<=maxlev; ++l)
    {
        gtile[l] = M[l];

        // the marked tiles of the tile range, rectangles clipped to the cell box [cx0,cx1]x[cy0,cy1]
        auto merge = [&](int cx0, int cx1, int cy0, int cy1, int b)
        {
            vector<std::array<int,4>> done;
            if(par.rects==3 && !body_on)
            keep_rects(l,M[l],cx0,cx1,cy0,cy1,b,oldP,initial,restoring,done);
            else
            level_rects(l,M[l],cx0/T,cx1/T,cy0/T,cy1/T,done);

            for(auto &o : done)
            {
                int I0 = MAX(o[0]*T,cx0), I1 = MIN((o[1]+1)*T-1,cx1);
                int J0 = MAX(o[2]*T,cy0), J1 = MIN((o[3]+1)*T-1,cy1);

                // only solid cells: no patch
                int fluid=0;
                for(int a=(I0>>l); a<=(I1>>l) && fluid==0; ++a)
                for(int d=(J0>>ysh(l)); d<=(J1>>ysh(l)) && fluid==0; ++d)
                if(flag0(a,d)>0)
                fluid=1;
                if(fluid==0)
                continue;

                reefamr_patch *c=nullptr;
                for(size_t k=0; k<oldP.size(); ++k)
                if(!kept[k] && oldP[k]->lev==l && oldP[k]->I0==I0 && oldP[k]->I1==I1 && oldP[k]->J0==J0 && oldP[k]->J1==J1)
                {
                    kept[k]=1;
                    c = oldP[k];
                    c->fresh = false;
                    break;
                }

                if(c==nullptr)
                c = make_patch(p,pgc,l,I0,I1,J0,J1,b);

                newlev[l].push_back((int)newP.size());
                newP.push_back(c);
            }
        };

        if(nblk==0)
        merge(bxlo(l),bxhi(l),bylo(l),byhi(l),0);
        else
        {
            // block 0: the rank box without the ring; the blocks of this rank
            int X0,X1,Y0,Y1;
            block_region(l,0,X0,X1,Y0,Y1);
            X0 = MAX(X0,bxlo(l)); X1 = MIN(X1,bxhi(l));
            Y0 = MAX(Y0,bylo(l)); Y1 = MIN(Y1,byhi(l));
            if(X0<=X1 && Y0<=Y1)
            merge(X0,X1,Y0,Y1,0);

            for(int b=1; b<nblk; ++b)
            if(blk[b].rank==p->mpirank)
            {
                block_region(l,b,X0,X1,Y0,Y1);
                merge(X0,X1,Y0,Y1,b);
            }
        }
    }

    vector<reefamr_patch*> gone;
    for(size_t k=0; k<oldP.size(); ++k)
    if(!kept[k])
    gone.push_back(oldP[k]);

    P = newP;
    lev = newlev;
    regrid_ids();

    build_tiles();
    build_gtable();

    // ---- time-independent data of the new patches (bed)
    rgt[1] += MPI_Wtime()-rt0;
    rt0 = MPI_Wtime();
    regrid_static(pgc);
    rgt[2] += MPI_Wtime()-rt0;

    // ---- fill, restriction and flux matching plans of the new hierarchy
    rt0 = MPI_Wtime();
    build_plans(pgc);
    build_sibs(pgc);
    rgt[3] += MPI_Wtime()-rt0;

    // ---- state of the new patches, coarse to fine
    rt0 = MPI_Wtime();
    regrid_state(pgc,oldP);
    rgt[4] += MPI_Wtime()-rt0;

    for(auto c : P)
    if(c->lev>=1)
    {
        if(c->fresh)
        ++rg_fresh;
        else
        ++rg_kept;
    }

    for(auto c : gone)
    free_patch(c);

    for(auto c : P)
    c->fresh = false;

    // (the level-0 blocks of a multi-block grid are not counted)
    long cells=0;
    int npatch=0;
    for(auto c : P)
    if(c->lev>=1)
    {
        cells += (long)c->nx*c->ny;
        ++npatch;
    }

    patches_total = pgc->globalisum(npatch);
    nlevg.assign(maxlev+1,0);
    for(int l=1; l<=maxlev; ++l)
    nlevg[l] = pgc->globalisum((int)lev[l].size());
    cells_total = (long)pgc->globalsum(double(cells));
    cells_local = cells;

    // ---- level 0 consistent with the patches
    rt0 = MPI_Wtime();
    regrid_finish(pgc,old_total);
    rgt[5] += MPI_Wtime()-rt0;

    ++regrids;
    lmap_dirty = true;      // load map (G 45): a new layout
    keep_ranks = false;

    if(restore_in)
    {
        tage = tage_ckpt;
        regrids = regrids_ckpt;
    }
}

// --------------------------------------------------------------------- plans
void reefamr::build_plans(ghostcell *pgc)
{
    ++plan_gen;
    const int me = p0->mpirank;
    const int np = p0->mpi_size;

    match.assign(P.size()+1,vector<reefamr_match>());
    rmatch.assign(P.size()+1,vector<reefamr_match>());
    xmatch.assign(P.size()+1,vector<reefamr_match>());
    xrmatch.assign(P.size()+1,vector<reefamr_match>());

    // local source of a cell (l,I,J) held by this rank: a patch of level l or the coarser level
    int violations=0;
    auto source = [&](int l, int I, int J, reefamr_fill &f)
    {
        int q = patch_at(l,I,J);
        if(q>=0)
        {
            f.kind = 0;
            f.g = q;
            f.si = I-P[q]->I0+EXT;
            f.sj = J-P[q]->J0+EY;
            return true;
        }

        int Ic = I>>1, Jc = J>>sy;
        int g = patch_at(l-1,Ic,Jc);
        if(g<-1)
        {
            ++violations;
            return false;
        }
        int oi,oj;
        goff(g,oi,oj);
        f.kind = 1;
        f.g = g;
        f.si = Ic-oi;
        f.sj = Jc-oj;
        f.ox = (I-2*Ic==0) ? -1 : 1;
        f.oy = (sy==0) ? 0 : ((J-2*Jc==0) ? -1 : 1);     // (2D grid: 0, no offset in y)
        return true;
    };

    for(int l=1; l<=maxlev; ++l)
    {
        // ---- cells around the patches
        vector<vector<int>> req(np), srv;
        vector<vector<int>> dst(np);

        for(int id : lev[l])
        {
            reefamr_patch *c = P[id];
            lexer *pp = c->pp;
            c->fill.clear();

            for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
            for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
            {
                if(ii>=EXT && ii<EXT+c->nx && jj>=EY && jj<EY+c->ny)
                continue;

                if(pp->flagslice4[(ii-pp->imin)*pp->jmax + (jj-pp->jmin)]<0)
                continue;

                int I = ii-EXT+c->I0, J = jj-EY+c->J0;

                // multi-block: beyond a block face the cell it stands for (beyond a wall: none)
                if(nblk>0)
                {
                    int I2,J2;
                    if(!canon(l,c->blk,I,J,I2,J2))
                    continue;
                    I = I2;
                    J = J2;
                }

                int o = holder(l,I,J);
                if(o<0)
                continue;

                reefamr_fill f;
                f.di=ii; f.dj=jj; f.g=-1; f.si=f.sj=0; f.ox=f.oy=0; f.slot=-1;
                f.aux = fill_aux(c,ii,jj);

                if(o==me)
                {
                    if(source(l,I,J,f))
                    c->fill.push_back(f);
                    continue;
                }

                f.kind = 2;
                c->fill.push_back(f);
                req[o].push_back(I); req[o].push_back(J);
                dst[o].push_back(id); dst[o].push_back((int)c->fill.size()-1);
            }
        }

        xsetup(req,srv,2);

        reefamr_xplan &X = gplan[l];
        X = reefamr_xplan();
        gserve[l].clear();
        grecv[l].clear();

        for(int r=0; r<np; ++r)
        if(!srv[r].empty())
        {
            X.speer.push_back(r);
            vector<int> items;
            for(size_t k=0; k<srv[r].size(); k+=2)
            {
                int I=srv[r][k], J=srv[r][k+1];
                reefamr_fill f;
                f.di=f.dj=0; f.g=-1; f.si=f.sj=0; f.ox=f.oy=0; f.slot=-1;
                f.aux = serve_aux(l,I,J);
                f.kind = 0;
                if(!source(l,I,J,f))
                {
                    // no data: served as dry
                    f.kind = 3;
                }
                items.push_back((int)gserve[l].size());
                gserve[l].push_back(f);
            }
            X.sitem.push_back(items);
            X.sbuf.push_back(vector<double>());
        }

        // received cells: peer index in si, position in slot
        for(int r=0; r<np; ++r)
        if(!req[r].empty())
        {
            int kp = (int)X.rpeer.size();
            X.rpeer.push_back(r);
            X.rcount.push_back((int)req[r].size()/2);
            for(size_t k=0; k<dst[r].size(); k+=2)
            {
                reefamr_fill *f = &P[dst[r][k]]->fill[dst[r][k+1]];
                f->si = kp;
                f->slot = (int)(k/2);
                grecv[l].push_back(f);
            }
        }

        // G 40 1, 2: the value fill_aux of a served cell (SFLOW: the depth of the fine cell) is that of the
        // patch that takes it.  The serving rank holds the source patch, not always the level-0 cells
        // below: its own value (serve_aux, from its level-0 bed) is then that of the nearest cell of its
        // rank box, and the cells around a patch prolonged from a parent on another rank got a water level
        // for a wrong bed (not well balanced, the result depended on the placement)
        if(par.place>0 && np>1)
        {
            X.rbuf.resize(X.rpeer.size());
            for(size_t kp=0; kp<X.rpeer.size(); ++kp)
            X.rbuf[kp].assign(X.rcount[kp],0.0);
            for(const reefamr_fill *f : grecv[l])
            X.rbuf[f->si][f->slot] = f->aux;

            xrun_rev(X,1,7090+l);

            for(size_t kp=0; kp<X.speer.size(); ++kp)
            for(size_t m=0; m<X.sitem[kp].size(); ++m)
            gserve[l][X.sitem[kp][m]].aux = X.sbuf[kp][m];
        }

        // ---- restriction targets: the parent cell of every 2x2 block, on this rank or (-3) on
        //      the rank that holds it, through the block plans
        vector<vector<int>> breq(np), bsrq, bdst(np);
        bnloc[l] = 0;

        for(int id : lev[l])
        {
            reefamr_patch *c = P[id];
            const int nby = c->ny>>sy;
            int nb = (c->nx/2)*nby;
            c->rgrid.assign(nb,-2); c->ric.assign(nb,0); c->rjc.assign(nb,0);

            for(int bi=0; bi<c->nx/2; ++bi)
            for(int bj=0; bj<nby; ++bj)
            {
                int k = bi*nby+bj;
                int Ic = (c->I0>>1)+bi, Jc = (c->J0>>sy)+bj;
                if(flagl(l-1,Ic,Jc)<0)
                continue;
                int o = holder(l-1,Ic,Jc);
                if(o>=0 && o!=me)
                {
                    c->rgrid[k]=-3;
                    breq[o].push_back(Ic); breq[o].push_back(Jc);
                    bdst[o].push_back(id); bdst[o].push_back(k);
                    continue;
                }
                int g = patch_at(l-1,Ic,Jc);
                if(g<-1)
                {
                    ++violations;
                    continue;
                }
                int oi,oj;
                goff(g,oi,oj);
                c->rgrid[k]=g;
                c->ric[k]=Ic-oi;
                c->rjc[k]=Jc-oj;
                ++bnloc[l];
            }
        }

        xsetup(breq,bsrq,2);

        reefamr_xplan &BU = bup[l];
        reefamr_xplan &BD = bdn[l];
        BU = reefamr_xplan();
        BD = reefamr_xplan();
        bloc[l].clear();
        bsrv[l].clear();

        // my blocks with a parent on rank r: up to r, down from r
        for(int r=0; r<np; ++r)
        if(!breq[r].empty())
        {
            vector<int> items;
            for(size_t k=0; k<bdst[r].size(); k+=2)
            {
                items.push_back((int)bloc[l].size()/2);
                bloc[l].push_back(bdst[r][k]);
                bloc[l].push_back(bdst[r][k+1]);
            }
            BU.speer.push_back(r);
            BU.sitem.push_back(items);
            BU.sbuf.push_back(vector<double>());
            BD.rpeer.push_back(r);
            BD.rcount.push_back((int)breq[r].size()/2);
        }

        // the parents I hold for blocks of rank r
        for(int r=0; r<np; ++r)
        if(!bsrq[r].empty())
        {
            vector<int> items;
            for(size_t k=0; k<bsrq[r].size(); k+=2)
            {
                int Ic=bsrq[r][k], Jc=bsrq[r][k+1];
                reefamr_block b{-2,0,0};
                int g = patch_at(l-1,Ic,Jc);
                if(g>=-1)
                {
                    int oi,oj;
                    goff(g,oi,oj);
                    b = reefamr_block{g,Ic-oi,Jc-oj};
                }
                else
                ++violations;
                items.push_back((int)bsrv[l].size());
                bsrv[l].push_back(b);
            }
            BU.rpeer.push_back(r);
            BU.rcount.push_back((int)bsrq[r].size()/2);
            BD.speer.push_back(r);
            BD.sitem.push_back(items);
            BD.sbuf.push_back(vector<double>());
        }

        // ---- flux matching: coarse faces next to the patch boundary
        vector<vector<int>> freq(np), fsrv;
        fsend[l].clear();
        vector<vector<int>> fitems(np);

        // par.ring: the requests to the ranks of the grids that compute the face around their box
        vector<vector<int>> xreq(np), xsrv;
        xfsend[l].clear();
        vector<vector<int>> xitems(np);

        for(int id : lev[l])
        {
            reefamr_patch *c = P[id];

            for(int side=0; side<4; ++side)
            {
                int ns = (side<2) ? (c->ny>>sy) : c->nx/2;
                const int rk = (side<2) ? (1<<sy) : 2;     // fine faces per coarse face along the side
                for(int k=0; k<ns; ++k)
                {
                    int Ic,Jc,Ii,Ji;     // outside coarse cell, inside coarse cell
                    if(side==0) { Ic=(c->I0>>1)-1; Jc=(c->J0>>sy)+k; Ii=Ic+1; Ji=Jc; }
                    if(side==1) { Ic=(c->I1>>1)+1; Jc=(c->J0>>sy)+k; Ii=Ic-1; Ji=Jc; }
                    if(side==2) { Ic=(c->I0>>1)+k; Jc=(c->J0>>sy)-1; Ii=Ic; Ji=Jc+1; }
                    if(side==3) { Ic=(c->I0>>1)+k; Jc=(c->J1>>sy)+1; Ii=Ic; Ji=Jc-1; }

                    // the coarse face as seen from the outside cell: side2 (as side: 1/3 the inside
                    // cell lower), sgn -1 where it points against the fine faces (multi-block: the
                    // outside cell in the neighbour block, its indices turned)
                    int side2 = side, sgn = 1;
                    if(nblk>0 && !block_face_map(l-1,c->blk,side,Ic,Jc,Ii,Ji,side2,sgn))
                    continue;

                    if(flagl(l-1,Ic,Jc)<0 || flagl(l-1,Ii,Ji)<0)
                    continue;

                    int o = holder(l-1,Ic,Jc);
                    if(o<0)
                    continue;

                    // par.ring: the other level-(l-1) patches whose computed cells (box and EXT around
                    // it) hold both cells of the face (single-block grids)
                    if(par.ring && l-1>=1 && nblk==0 && !covered(l,2*Ic,ychild(Jc)))
                    for(size_t q=0; q<GP.size(); ++q)
                    {
                        const reefamr_gpatch &G = GP[q];
                        if(G.lev!=l-1)
                        continue;
                        const int a0 = G.I0-EXT, a1 = G.I1+EXT, b0 = G.J0-EY, b1 = G.J1+EY;
                        if(Ic<a0 || Ic>a1 || Ii<a0 || Ii>a1 || Jc<b0 || Jc>b1 || Ji<b0 || Ji>b1)
                        continue;
                        if(Ic>=G.I0 && Ic<=G.I1 && Jc>=G.J0 && Jc<=G.J1)
                        continue;       // the holder of the outside cell (match, rmatch)

                        if(G.rank==me)
                        {
                            reefamr_match mt;
                            mt.dir = side<2 ? 0 : 1;
                            mt.fi = Ic-a0 - (side==1 ? 1 : 0);
                            mt.fj = Jc-b0 - (side==3 ? 1 : 0);
                            mt.child = id;
                            mt.side = side;
                            mt.r = rk*k;
                            for(int v=0;v<reefamr_match::NVAL;++v) mt.val[v]=0.0;
                            xmatch[G.lid+1].push_back(mt);
                        }
                        else
                        {
                            xreq[G.rank].push_back(side); xreq[G.rank].push_back(Ic); xreq[G.rank].push_back(Jc); xreq[G.rank].push_back(G.lid);
                            xitems[G.rank].push_back(id); xitems[G.rank].push_back(side); xitems[G.rank].push_back(rk*k);
                        }
                    }

                    // par.ring, level 0: the rank of the covered cell, where it is not that of the outside cell.  The positivity
                    // limiter (SFLOW) takes the factor of the covered cell from all its faces: with the coarse flux of this
                    // one on its rank the factor, and with it the outside cell, changed with the partition
                    if(par.ring && l-1==0 && nblk==0 && !covered(l,2*Ic,ychild(Jc)))
                    {
                        const int oc = holder(0,Ii,Ji);
                        if(oc==me && o!=me)
                        {
                            reefamr_match mt;
                            mt.dir = side<2 ? 0 : 1;
                            mt.fi = Ic-O0i - (side==1 ? 1 : 0);
                            mt.fj = Jc-O0j - (side==3 ? 1 : 0);
                            mt.child = id;
                            mt.side = side;
                            mt.r = rk*k;
                            for(int v=0;v<reefamr_match::NVAL;++v) mt.val[v]=0.0;
                            xmatch[0].push_back(mt);
                        }
                        else if(oc>=0 && oc!=me && oc!=o)
                        {
                            xreq[oc].push_back(side); xreq[oc].push_back(Ic); xreq[oc].push_back(Jc); xreq[oc].push_back(-1);
                            xitems[oc].push_back(id); xitems[oc].push_back(side); xitems[oc].push_back(rk*k);
                        }
                    }

                    if(o==me)
                    {
                        if(covered(l,2*Ic,ychild(Jc)))
                        continue;

                        int g = patch_at(l-1,Ic,Jc);
                        if(g<-1)
                        {
                            ++violations;
                            continue;
                        }
                        int oi,oj;
                        goff(g,oi,oj);
                        reefamr_match mt;
                        mt.dir = side2<2 ? 0 : 1;
                        mt.fi = Ic-oi - (side2==1 ? 1 : 0);
                        mt.fj = Jc-oj - (side2==3 ? 1 : 0);
                        mt.child = id;
                        mt.side = side;
                        mt.side2 = side2;
                        mt.r = rk*k;
                        mt.sgn = sgn;
                        for(int q=0;q<reefamr_match::NVAL;++q) mt.val[q]=0.0;
                        match[g+1].push_back(mt);
                        continue;
                    }

                    freq[o].push_back(side2+(sgn<0 ? 4 : 0)); freq[o].push_back(Ic); freq[o].push_back(Jc);
                    fitems[o].push_back(id); fitems[o].push_back(side); fitems[o].push_back(rk*k);
                }
            }
        }

        xsetup(freq,fsrv,3);

        reefamr_xplan &F = fplan[l];
        F = reefamr_xplan();
        frecv[l].clear();

        // I send my fine faces to the ranks of the outside coarse cells
        for(int r=0; r<np; ++r)
        if(!freq[r].empty())
        {
            F.speer.push_back(r);
            vector<int> items;
            for(size_t k=0; k<fitems[r].size(); k+=3)
            {
                items.push_back((int)fsend[l].size()/3);
                fsend[l].push_back(fitems[r][k]);
                fsend[l].push_back(fitems[r][k+1]);
                fsend[l].push_back(fitems[r][k+2]);
            }
            F.sitem.push_back(items);
            F.sbuf.push_back(vector<double>());
        }

        // and receive the fine faces of other ranks next to my coarse cells
        for(int r=0; r<np; ++r)
        if(!fsrv[r].empty())
        {
            F.rpeer.push_back(r);
            F.rcount.push_back((int)fsrv[r].size()/3);

            for(size_t k=0; k<fsrv[r].size(); k+=3)
            {
                int side=fsrv[r][k]&3, Ic=fsrv[r][k+1], Jc=fsrv[r][k+2];
                const int sgn = (fsrv[r][k]&4) ? -1 : 1;
                int tgt=-1, idx=-1;

                if(!covered(l,2*Ic,ychild(Jc)))
                {
                    int g = patch_at(l-1,Ic,Jc);
                    if(g>=-1)
                    {
                        int oi,oj;
                        goff(g,oi,oj);
                        reefamr_match mt;
                        mt.dir = side<2 ? 0 : 1;
                        mt.fi = Ic-oi - (side==1 ? 1 : 0);
                        mt.fj = Jc-oj - (side==3 ? 1 : 0);
                        mt.child = -1;
                        mt.side = side;
                        mt.side2 = side;
                        mt.r = 0;
                        mt.sgn = sgn;
                        for(int q=0;q<reefamr_match::NVAL;++q) mt.val[q]=0.0;
                        tgt = g+1;
                        idx = (int)rmatch[g+1].size();
                        rmatch[g+1].push_back(mt);
                    }
                    else
                    ++violations;
                }
                frecv[l].push_back(tgt);
                frecv[l].push_back(idx);
            }
        }

        // par.ring: the same for the grids around whose box the face lies
        if(par.ring)
        {
            xsetup(xreq,xsrv,4);

            reefamr_xplan &X = xfplan[l];
            X = reefamr_xplan();
            xfrecv[l].clear();

            for(int r=0; r<np; ++r)
            if(!xreq[r].empty())
            {
                X.speer.push_back(r);
                vector<int> items;
                for(size_t k=0; k<xitems[r].size(); k+=3)
                {
                    items.push_back((int)xfsend[l].size()/3);
                    xfsend[l].push_back(xitems[r][k]);
                    xfsend[l].push_back(xitems[r][k+1]);
                    xfsend[l].push_back(xitems[r][k+2]);
                }
                X.sitem.push_back(items);
                X.sbuf.push_back(vector<double>());
            }

            for(int r=0; r<np; ++r)
            if(!xsrv[r].empty())
            {
                X.rpeer.push_back(r);
                X.rcount.push_back((int)xsrv[r].size()/4);

                for(size_t k=0; k<xsrv[r].size(); k+=4)
                {
                    const int side=xsrv[r][k], Ic=xsrv[r][k+1], Jc=xsrv[r][k+2], g=xsrv[r][k+3];
                    int tgt=-1, idx=-1;
                    if(g>=-1 && g<(int)P.size())
                    {
                        // (-1: level 0)
                        reefamr_match mt;
                        mt.dir = side<2 ? 0 : 1;
                        mt.fi = Ic-(g<0 ? O0i : P[g]->I0-EXT) - (side==1 ? 1 : 0);
                        mt.fj = Jc-(g<0 ? O0j : P[g]->J0-EY) - (side==3 ? 1 : 0);
                        mt.child = -1;
                        mt.side = side;
                        mt.r = 0;
                        for(int v=0;v<reefamr_match::NVAL;++v) mt.val[v]=0.0;
                        tgt = g+1;
                        idx = (int)xrmatch[g+1].size();
                        xrmatch[g+1].push_back(mt);
                    }
                    xfrecv[l].push_back(tgt);
                    xfrecv[l].push_back(idx);
                }
            }
        }
    }

    // corners0: does a patch take values from a cell of level 0 next to a corner of a rank box
    if(np>1 && maxlev>=1)
    {
        int need = 0;
        auto src0 = [&](const reefamr_fill &f) { if(f.kind==1 && f.g==-1 && at_corner0(f.si,f.sj)) need = 1; };
        for(const reefamr_fill &f : gserve[1])
        src0(f);
        for(const reefamr_block &b : bsrv[1])
        if(b.g==-1 && at_corner0(b.ic,b.jc))
        need = 1;
        for(int id : lev[1])
        {
            for(const reefamr_fill &f : P[id]->fill)
            src0(f);
            for(size_t k=0; k<P[id]->rgrid.size(); ++k)
            if(P[id]->rgrid[k]==-1 && at_corner0(P[id]->ric[k],P[id]->rjc[k]))
            need = 1;
        }
        need_c0 = pgc->globalimax(need)>0;
    }

    violations = pgc->globalisum(violations);
    if(violations>0 && p0->mpirank==0)
    cout<<par.name<<": "<<violations<<" cells without a coarser grid (nesting)"<<endl;
}

// --------------------------------------------------------------------- shares of a level (par.place 1, level_balance)
//  The rectangles of a level are divided into one share of about equal work per rank by a tree of cuts: a line at a tile
//  edge along x or y divides the rectangles into the parts of two groups of ranks, and so on until a group is one rank.  A
//  rectangle that a line crosses is cut there (one at a body: whole on the side of its centre).  The work of a piece counts
//  the cells computed around it, so the search sees what a cut costs.  At every group: both directions, the ranks divided
//  evenly and (up to 16 ranks) with one more or less, the lines next to the even division of the work, each judged by the
//  largest share two divisions further on; the one with the lowest is taken.
//  Before, the rectangles were cut one after the other along the longer side of the refined region: narrow refined bands
//  gave thin pieces and full columns of tiles only (12 ranks, sill of the validation: a step cost 1.85 times the ideal,
//  with the tree 1.34).
//  The tree of the last regrid stays where it is nearly as good (10 % at a group, 8 % in the largest share), so that most
//  pieces keep their box and their state; a level with the same rectangles keeps its tree without a search.
namespace
{
struct share_search
{
    const std::function<double(const std::array<int,4>&)> &work;
    typedef vector<reefamr_trect> rects;

    // x: 0, 1, y: 2, 3 in t; a rectangle at a body goes to the side of its centre
    static bool below(const reefamr_trect &c, int ax, int q)
    {
        return c.whole ? (c.t[2*ax]+c.t[2*ax+1]+1<2*q) : (c.t[2*ax+1]<q);
    }
    static bool above(const reefamr_trect &c, int ax, int q)
    {
        return c.whole ? !below(c,ax,q) : (c.t[2*ax]>=q);
    }
    static void cut(const reefamr_trect &c, int ax, int q, reefamr_trect &u, reefamr_trect &v)
    {
        u = c;
        v = c;
        u.t[2*ax+1] = q-1;
        v.t[2*ax] = q;
    }

    // the work on both sides of the line q and the rectangles it cuts
    void sides(const rects &S, int ax, int q, double &a, double &b, int &n) const
    {
        a = b = 0.0;
        n = 0;
        reefamr_trect u,v;
        for(const auto &c : S)
        {
            if(below(c,ax,q))
            a += work(c.t);
            else if(above(c,ax,q))
            b += work(c.t);
            else
            {
                cut(c,ax,q,u,v);
                a += work(u.t);
                b += work(v.t);
                ++n;
            }
        }
    }

    static void divide(const rects &S, int ax, int q, rects &A, rects &B)
    {
        A.clear();
        B.clear();
        reefamr_trect u,v;
        for(const auto &c : S)
        {
            if(below(c,ax,q))
            A.push_back(c);
            else if(above(c,ax,q))
            B.push_back(c);
            else
            {
                cut(c,ax,q,u,v);
                A.push_back(u);
                B.push_back(v);
            }
        }
    }

    // the first line q of lo+1..hi with at least s1/(s1+s2) of the work before it
    bool even(const rects &S, int ax, int s1, int s2, int &lo, int &hi, int &q) const
    {
        lo = 1<<30;
        hi = -1;
        for(const auto &c : S)
        {
            lo = MIN(lo,c.t[2*ax]);
            hi = MAX(hi,c.t[2*ax+1]);
        }
        if(hi<=lo)
        return false;

        int a = lo+1, b = hi;
        while(a<b)
        {
            const int m = (a+b)/2;
            double x,y;
            int n;
            sides(S,ax,m,x,y,n);
            if(x*s2<y*s1)
            a = m+1;
            else
            b = m;
        }
        q = a;
        return true;
    }

    // the largest share of s ranks, d divisions looked ahead: with the first line c / with the best one
    double value(const rects &S, const reefamr_cut &c, int s, int d) const
    {
        double x,y;
        int n;
        sides(S,c.ax,c.pos,x,y,n);
        if(!(x>0.0) || !(y>0.0))
        return 1.0e300;

        double v;
        if(d<=0 || s<=2)
        v = MAX(x/c.s1,y/(s-c.s1));
        else
        {
            rects A,B;
            divide(S,c.ax,c.pos,A,B);
            v = MAX(value(A,c.s1,d-1),value(B,s-c.s1,d-1));
        }
        return v*(1.0+0.01*MIN(n,5));       // on nearly the same balance the line that cuts fewer rectangles
    }
    double value(const rects &S, int s, int d) const
    {
        double w = 0.0;
        for(const auto &c : S)
        w += work(c.t);
        if(s==1)
        return w;
        if(d<=0)
        return w/s;

        double v = w;
        for(int ax=0; ax<2; ++ax)
        {
            int lo,hi,q;
            if(!even(S,ax,s/2,s-s/2,lo,hi,q))
            continue;
            for(int k=MAX(lo+1,q-1); k<=q; ++k)
            v = MIN(v,value(S,reefamr_cut{ax,k,s/2},s,d-1));
        }
        return v;
    }

    // the rectangles S on the ranks s0..s0+s-1; node: of the tree (preorder, s-1 nodes for s ranks).  old: the tree of the
    // last regrid, its line kept within tol of the best (tol<0: without a search)
    void run(const rects &S, int s0, int s, const vector<reefamr_cut> *old, double tol, vector<reefamr_cut> &tree, int node,
             rects &out, vector<int> &share) const
    {
        reefamr_cut best = {-1,0,0};
        if(s>1 && !S.empty())
        {
            const reefamr_cut o = (old!=nullptr) ? (*old)[node] : reefamr_cut{-1,0,0};
            const bool ouse = (o.ax>=0 && o.ax<2 && o.s1>=1 && o.s1<s);
            if(tol<0.0)
            {
                if(ouse)
                best = o;
            }
            else
            {
                const int d = 2, sp = (s>2 && s<=16) ? 1 : 0;
                double bv = 1.0e299;
                for(int s1=s/2-sp; s1<=s/2+sp; ++s1)
                if(s1>=1 && s1<s)
                for(int ax=0; ax<2; ++ax)
                {
                    int lo,hi,q;
                    if(!even(S,ax,s1,s-s1,lo,hi,q))
                    continue;
                    for(int k=MAX(lo+1,q-2); k<=MIN(hi,q+2); ++k)
                    {
                        const reefamr_cut c = {ax,k,s1};
                        const double v = value(S,c,s,d);
                        if(v<bv*(1.0-1.0e-9))
                        {
                            bv = v;
                            best = c;
                        }
                    }
                }
                if(ouse && best.ax>=0 && value(S,o,s,d)<=(1.0+tol)*bv)
                best = o;
            }
        }

        // one rank, or nothing to divide: the other ranks of the group get none of this level
        if(best.ax<0)
        {
            for(const auto &c : S)
            {
                out.push_back(c);
                share.push_back(s0);
            }
            return;
        }

        tree[node] = best;
        rects A,B;
        divide(S,best.ax,best.pos,A,B);
        run(A,s0,best.s1,old,tol,tree,node+1,out,share);
        run(B,s0+best.s1,s-best.s1,old,tol,tree,node+best.s1,out,share);
    }

    double largest(const rects &S, const vector<int> &share, int np) const
    {
        vector<double> w(np,0.0);
        for(size_t k=0; k<S.size(); ++k)
        w[share[k]] += work(S[k].t);
        return *std::max_element(w.begin(),w.end());
    }
};
}

// the rectangles R of level l as pieces S with their shares sh, share by share (tile ranges)
void reefamr::level_shares(int l, const vector<reefamr_trect> &R, int np, vector<reefamr_trect> &S, vector<int> &sh)
{
    const int T = tile;
    const std::function<double(const std::array<int,4>&)> work = [&](const std::array<int,4> &t)
    {
        const int I0 = t[0]*T, I1 = MIN((t[1]+1)*T-1,(GNX<<l)-1);
        const int J0 = t[2]*T, J1 = MIN((t[3]+1)*T-1,(GNY<<ysh(l))-1);
        return double(I1-I0+1+2*EXT)*double(J1-J0+1+2*EY);
    };
    const share_search F = {work};
    const vector<reefamr_cut> none(np,reefamr_cut{-1,0,0});

    S.clear();
    sh.clear();
    if(R.empty())
    {
        ptree[l].clear();
        pshare[l].clear();
        prect[l].clear();
        return;
    }

    // G 40 2, test: nothing kept
    const bool old = ((int)ptree[l].size()==np && par.place!=2);
    vector<reefamr_cut> tree = none;

    // the first regrid of a restart (keep_ranks) is that of the checkpoint again
    if(old && (keep_ranks || prect[l]==R))
    F.run(R,0,np,&ptree[l],-1.0,tree,0,S,sh);
    else
    {
        F.run(R,0,np,nullptr,0.0,tree,0,S,sh);

        bool keep = false;
        if(old)
        {
            vector<reefamr_cut> tk = none;
            vector<reefamr_trect> Sk;
            vector<int> shk;
            F.run(R,0,np,&ptree[l],0.10,tk,0,Sk,shk);
            keep = (F.largest(Sk,shk,np)<=1.08*F.largest(S,sh,np));
            if(keep)
            {
                S.swap(Sk);
                sh.swap(shk);
                tree.swap(tk);
            }
        }
        if(!keep)
        pshare[l].clear();
    }
    ptree[l] = tree;
    prect[l] = R;
}

// --------------------------------------------------------------------- placement (par.place 1)
//  The marked tiles of every level are merged into rectangles over the whole domain (not cut at
//  the rank boxes), the same on every rank.  Every rank computes the same placement and makes its
//  own patches.  A patch cell weighs G 41 level-0 cells (default 1); the work of a piece is that of
//  its cells with the EXT cells and layers.
//  Fixed model (G 41 > 0), one block: every level is balanced by itself (level_shares above).  A share
//  goes to the rank that holds most of its parent cells and stays there while that is nearly as good.
//  The total work of the ranks is then balanced as well.  G 40 2, a test of the messages: the shares anew at
//  every regrid and on ranks that do not hold their parents.
//  Multi-block grids: rectangles whose work is more than a quarter of the mean work of a rank are
//  split along their longer side at tile edges, and the pieces are placed largest first: on the
//  rank of the level-0 cell at their centre if it stays within 5 % of the mean work, else on the
//  rank with the least work.  The previous placement is kept (kept boxes on their rank, new pieces
//  placed as above) unless the new one lowers the predicted maximum work by more than par.rebalance.
//  The measured cost model (G 41 0, reefamr_load.cpp): the work of a rank is its level-0 cells that
//  are not solid, wp times the cells of its patches and ws times the parent cells it serves to
//  patches on other ranks (pieces on another rank than the level-0 cells below them; levels above 1
//  are counted against the level-0 ranks below as well), with wp and ws measured.  A piece goes to
//  the rank that gives the least maximum work (on a tie the rank of the level-0 cells at its centre;
//  the service is in the cost, so no preference for that rank beyond it).  G 44 mu > 0: the cost of a placement is the maximum work
//  plus mu times the maximum patch work (the ranks synchronise between the level-0 and the patch
//  phases, so the patch work needs a balance of its own).  The new placement replaces the old one
//  when it lowers that cost by more than par.rebalance, or when the measured imbalance of the last
//  window is above par.rebalance and the new placement is better at all.
void reefamr::place_patches(lexer *p, ghostcell *pgc, vector<vector<unsigned char>> &M, vector<reefamr_patch*> &oldP,
                            vector<char> &kept, vector<reefamr_patch*> &newP, vector<vector<int>> &newlev)
{
    const int T = tile;
    const int me = p->mpirank;
    const int np = p->mpi_size;

    struct piece { int lev, I0, I1, J0, J1; double w; int rank; int cx0, cx1, cy0, cy1, blk; };   // cx, cy: clip box (cells)
    vector<piece> pcs;

    // weight of a patch cell (G 41; G 41 0: measured)
    const bool newmodel = (lmeas || lmu>0.0);
    const double wpc = lmeas ? lwp : ((p->G41>0.0) ? p->G41 : 1.0);
    auto work = [&](int l, int I0, int I1, int J0, int J1)
    {
        return wpc*double(I1-I0+1+2*EXT)*double(J1-J0+1+2*EY)*double(p->knoz*vfac[l]);
    };

    // rectangles of marked tiles, all levels
    for(int l=1; l<=maxlev; ++l)
    {
        gtile[l] = M[l];

        vector<std::array<int,4>> done;
        level_rects(l,M[l],0,gtnx[l]-1,0,gtny[l]-1,done);

        // tile ranges for now; multi-block: one piece per block the rectangle reaches, clipped to it
        for(auto &o : done)
        if(nblk==0)
        pcs.push_back({l,o[0],o[1],o[2],o[3],0.0,-1,0,(GNX<<l)-1,0,(GNY<<ysh(l))-1,0});
        else
        for(int b=0; b<nblk; ++b)
        {
            int X0,X1,Y0,Y1;
            block_region(l,b,X0,X1,Y0,Y1);
            const int ta = MAX(o[0],X0/T), tb = MIN(o[1],X1/T);
            const int tc = MAX(o[2],Y0/T), td = MIN(o[3],Y1/T);
            if(ta<=tb && tc<=td)
            pcs.push_back({l,ta,tb,tc,td,0.0,-1,X0,X1,Y0,Y1,b});
        }
    }

    // work per rank on level 0 and the mean work per rank
    vector<double> base(np);
    double wtot = 0.0;
    if(lmeas && (int)lbase.size()!=np)
    load_base(p);
    for(int r=0; r<np; ++r)
    {
        base[r] = lmeas ? lbase[r] : double(rbx1[r]-rbx0[r]+1)*double(rby1[r]-rby0[r]+1)*double(p->knoz);
        wtot += base[r];
    }
    auto box = [&](const piece &c, int &I0, int &I1, int &J0, int &J1)
    {
        I0 = MAX(c.I0*T,c.cx0); I1 = MIN((c.I1+1)*T-1,c.cx1);
        J0 = MAX(c.J0*T,c.cy0); J1 = MIN((c.J1+1)*T-1,c.cy1);
    };
    for(auto &c : pcs)
    {
        int I0,I1,J0,J1;
        box(c,I0,I1,J0,J1);
        wtot += work(c.lev,I0,I1,J0,J1);
    }
    const double wmean = wtot/np;
    const double wmax = (par.place==2 ? 0.125 : 0.25)*wmean;

    // rectangles at a body: whole (par.place_whole_zones)
    auto whole_zone = [&](const piece &c)
    {
        if(!par.place_whole_zones)
        return false;
        // the boxes of the bodies (body_boxes); at a restart the bodies are not at their positions yet, and a layout
        // without the boxes stays whole
        if(body_on)
        {
            if(body_keep)
            return true;
            for(const auto &b : body_now[c.lev])
            if(c.I0<=b[1] && c.I1>=b[0] && c.J0<=b[3] && c.J1>=b[2])
            return true;
        }
        int I0,I1,J0,J1;
        box(c,I0,I1,J0,J1);
        for(const reefamr_zone &z : zones)
        {
            const double x0 = gnode(0,c.lev,I0), x1 = gnode(0,c.lev,I1+1);
            const double y0 = gnode(1,c.lev,J0), y1 = gnode(1,c.lev,J1+1);
            if(x1>=z.bx0-par.zr && x0<=z.bx1+par.zr && (p->j_dir==0 || (y1>=z.by0-par.zr && y0<=z.by1+par.zr)))
            return true;
        }
        return false;
    };

    // a piece (tile ranges) as cell box with its work into parts, if it holds fluid
    vector<piece> parts;
    auto add_part = [&](piece q)
    {
        int a0,a1,b0,b1;
        box(q,a0,a1,b0,b1);

        int fluid=0;
        for(int a=(a0>>q.lev); a<=(a1>>q.lev) && fluid==0; ++a)
        for(int d=(b0>>ysh(q.lev)); d<=(b1>>ysh(q.lev)) && fluid==0; ++d)
        if(flag0(a,d)>0)
        fluid=1;
        if(fluid==0)
        return false;

        q.I0=a0; q.I1=a1; q.J0=b0; q.J1=b1;
        q.w = work(q.lev,a0,a1,b0,b1);
        parts.push_back(q);
        return true;
    };

    // Fixed model (G 41 > 0), one block: every level balanced by itself.  The ranks meet after the stage of every
    // level (the fills, the fine fluxes, the restriction), so a step costs the slowest rank of every level, not
    // the rank with the most work in all (level_shares)
    const bool level_balance = (!newmodel && nblk==0 && np>1);
    vector<int> prank;
    if(level_balance)
    {
        ptree.resize(maxlev+1);
        pshare.resize(maxlev+1);
        prect.resize(maxlev+1);

        vector<int> below;          // the pieces of the level below (parts) with their ranks
        for(int l=1; l<=maxlev; ++l)
        {
            vector<reefamr_trect> R;
            for(const piece &c : pcs)
            if(c.lev==l)
            R.push_back({{c.I0,c.I1,c.J0,c.J1},whole_zone(c)});

            vector<reefamr_trect> S;
            vector<int> sh;
            level_shares(l,R,np,S,sh);

            const size_t first = parts.size();
            vector<int> psh;
            for(size_t k=0; k<S.size(); ++k)
            if(add_part({l,S[k].t[0],S[k].t[1],S[k].t[2],S[k].t[3],0.0,-1,0,(GNX<<l)-1,0,(GNY<<ysh(l))-1,0}))
            psh.push_back(sh[k]);

            // the rank of a share: the one that holds most of the parent cells of its pieces (level 1: the level-0
            // cells, above: the pieces of the level below), the largest overlap first
            struct over { double w; int s, r; };
            vector<over> ov;
            vector<double> os(np,0.0);
            vector<int> last;
            double all = 0.0, held = 0.0;
            const bool keepr = ((int)pshare[l].size()==np);

            // (the pieces come share by share)
            for(size_t m=first; m<parts.size(); )
            {
                const int s = psh[m-first];
                for(; m<parts.size() && psh[m-first]==s; ++m)
                {
                    const piece &c = parts[m];
                    all += double(c.I1-c.I0+1)*double(c.J1-c.J0+1);
                    auto add = [&](int r, int a0, int a1, int b0, int b1)
                    {
                        a0 = MAX(a0,c.I0); a1 = MIN(a1,c.I1);
                        b0 = MAX(b0,c.J0); b1 = MIN(b1,c.J1);
                        if(a0>a1 || b0>b1)
                        return;
                        if(os[r]==0.0)
                        last.push_back(r);
                        os[r] += double(a1-a0+1)*double(b1-b0+1);
                    };
                    if(l==1)
                    for(int r=0; r<np; ++r)
                    add(r,rbx0[r]<<1,((rbx1[r]+1)<<1)-1,rby0[r]<<ysh(1),((rby1[r]+1)<<ysh(1))-1);
                    else
                    for(int k : below)
                    add(prank[k],2*parts[k].I0,2*parts[k].I1+1,ychild(parts[k].J0),ychild(parts[k].J1)+sy);
                }
                if(keepr)
                held += os[pshare[l][s]];
                for(int r : last)
                {
                    ov.push_back({os[r],s,r});
                    os[r] = 0.0;
                }
                last.clear();
            }
            std::sort(ov.begin(),ov.end(),[](const over &a, const over &b)
            {
                if(a.w!=b.w) return a.w>b.w;
                if(a.s!=b.s) return a.s<b.s;
                return a.r<b.r;
            });

            vector<int> rs(np,-1);
            vector<char> used(np,0);
            double got = 0.0;
            for(const over &o : ov)
            if(rs[o.s]<0 && !used[o.r])
            {
                rs[o.s] = o.r;
                used[o.r] = 1;
                got += o.w;
            }
            for(int s=0, r=0; s<np; ++s)
            if(rs[s]<0)
            {
                while(used[r])
                ++r;
                rs[s] = r;
                used[r] = 1;
            }

            // the shares keep their ranks unless the new ones hold more of the parents by 30 % of the level (the
            // state of a piece that changes its rank goes through a message)
            if(keepr && (keep_ranks || got-held<=0.3*all))
            rs = pshare[l];
            pshare[l] = rs;

            // G 40 2, test: every share on the rank after, with another distance at every regrid: parents, neighbours
            // and old patches are on other ranks
            const int turn = (par.place==2) ? 1+(regrids+(keep_ranks ? 0 : 1))%(np-1) : 0;

            below.clear();
            for(size_t m=first; m<parts.size(); ++m)
            {
                prank.push_back((rs[psh[m-first]]+turn)%np);
                below.push_back((int)m);
            }
        }
    }

    // (measured model, multi-block) split the large rectangles at tile edges, then cell boxes, only pieces with fluid
    if(!level_balance)
    for(auto &c : pcs)
    {
        int I0,I1,J0,J1;
        box(c,I0,I1,J0,J1);
        const double w = work(c.lev,I0,I1,J0,J1);
        const int nti = c.I1-c.I0+1, ntj = c.J1-c.J0+1;
        int n = MAX(1,(int)ceil(w/wmax));

        // rectangles at a body: whole (par.place_whole_zones)
        if(whole_zone(c))
        n = 1;
        const bool alongx = (nti>=ntj);
        n = MIN(n,alongx ? nti : ntj);

        for(int s=0; s<n; ++s)
        {
            piece q = c;
            if(alongx)
            {
                q.I0 = c.I0 + (s*nti)/n;
                q.I1 = c.I0 + ((s+1)*nti)/n - 1;
            }
            else
            {
                q.J0 = c.J0 + (s*ntj)/n;
                q.J1 = c.J0 + ((s+1)*ntj)/n - 1;
            }
            add_part(q);
        }
    }

    // the mean work per rank of the pieces (their EXT cells add to the work of the rectangles)
    double wpl = 0.0;
    for(int r=0; r<np; ++r)
    wpl += base[r];
    for(auto &q : parts)
    wpl += q.w;
    const double wmeanp = wpl/np;

    // largest first (ties: level, box), deterministic
    vector<int> ord(parts.size());
    for(size_t k=0; k<ord.size(); ++k)
    ord[k]=(int)k;
    std::sort(ord.begin(),ord.end(),[&](int a, int b)
    {
        const piece &A = parts[a], &B = parts[b];
        if(A.w!=B.w) return A.w>B.w;
        if(A.lev!=B.lev) return A.lev<B.lev;
        if(A.I0!=B.I0) return A.I0<B.I0;
        return A.J0<B.J0;
    });

    vector<int> rnew(parts.size()), rold(parts.size(),-1);
    bool anyold = false, fresh = true;
    double mold=0.0, mnew=0.0;

    if(level_balance)
    {
        // the shares above; a step costs the slowest rank of every level
        vector<double> ld((size_t)(maxlev+1)*np,0.0);
        for(size_t k=0; k<parts.size(); ++k)
        {
            rnew[k] = prank[k];
            ld[(size_t)parts[k].lev*np+rnew[k]] += parts[k].w;
        }
        for(int r=0; r<np; ++r)
        {
            ld[r] = base[r];
            mnew = MAX(mnew,base[r]);
        }
        mnew = 0.0;
        for(int l=0; l<=maxlev; ++l)
        {
            double m=0.0;
            for(int r=0; r<np; ++r)
            m = MAX(m,ld[(size_t)l*np+r]);
            mnew += m;
        }
        mold = mnew;
        fresh = true;
    }
    else if(!newmodel)
    {
        auto least = [&](const vector<double> &ld)
        {
            int r=0;
            for(int q=1; q<np; ++q)
            if(ld[q]<ld[r])
            r=q;
            return r;
        };

        auto greedy = [&](const piece &c, vector<double> &ld)
        {
            const int o = owner(((c.I0+c.I1)/2)>>c.lev,((c.J0+c.J1)/2)>>ysh(c.lev));
            if(par.place==1 && o>=0 && ld[o]+c.w<=1.05*wmeanp)
            return o;
            return least(ld);
        };

        // the new placement
        vector<double> lnew = base;
        for(int k : ord)
        {
            rnew[k] = greedy(parts[k],lnew);
            lnew[rnew[k]] += parts[k].w;
        }

        // the previous placement: boxes of the last layout keep their rank
        vector<double> lold = base;
        for(int k : ord)
        {
            const piece &c = parts[k];
            for(const reefamr_gpatch &G : (keep_ranks ? GPckpt : GP))
            if(G.lev==c.lev && G.I0==c.I0 && G.I1==c.I1 && G.J0==c.J0 && G.J1==c.J1)
            {
                rold[k] = G.rank;
                anyold = true;
                break;
            }
            if(rold[k]>=0)
            lold[rold[k]] += c.w;
        }
        for(int k : ord)
        if(rold[k]<0)
        {
            rold[k] = greedy(parts[k],lold);
            lold[rold[k]] += parts[k].w;
        }

        for(int r=0; r<np; ++r)
        {
            mnew = MAX(mnew,lnew[r]);
            mold = MAX(mold,lold[r]);
        }
        fresh = !anyold || (mold-mnew > par.rebalance*mold) || par.place==2;
        if(keep_ranks && anyold)
        fresh = false;
    }
    else
    {
    // service: the parent cells of a piece on the level-0 ranks below it (ws times their cells),
    // counted against a rank other than the one of the piece
    vector<vector<pair<int,double>>> svc(parts.size());
    if(lmeas && lws>0.0)
    for(size_t k=0; k<parts.size(); ++k)
    {
        const piece &c = parts[k];
        const double kp = double(p->knoz*vfac[c.lev-1]);
        if(nblk>0 && c.blk>0)
        {
            if(blk[c.blk].rank>=0)
            svc[k].push_back({blk[c.blk].rank, lws*0.25*double(c.I1-c.I0+1)*double(c.J1-c.J0+1)*kp});
            continue;
        }
        for(int r=0; r<np; ++r)
        {
            const int a0 = MAX(c.I0,rbx0[r]<<c.lev), a1 = MIN(c.I1,((rbx1[r]+1)<<c.lev)-1);
            const int b0 = MAX(c.J0,rby0[r]<<ysh(c.lev)), b1 = MIN(c.J1,((rby1[r]+1)<<ysh(c.lev))-1);
            if(a0<=a1 && b0<=b1)
            svc[k].push_back({r, lws*0.25*double(a1-a0+1)*double(b1-b0+1)*kp});
        }
    }

    // cost of the loads: maximum work + mu maximum patch work
    auto cost = [&](const vector<double> &tot, const vector<double> &ph)
    {
        double mt=0.0, mp=0.0;
        for(int r=0; r<np; ++r)
        {
            mt = MAX(mt,tot[r]);
            mp = MAX(mp,ph[r]);
        }
        return mt + lmu*mp;
    };

    auto put = [&](size_t k, int r, vector<double> &tot, vector<double> &ph)
    {
        tot[r] += parts[k].w;
        ph[r] += parts[k].w;
        for(auto &s : svc[k])
        if(s.first!=r)
        tot[s.first] += s.second;
    };

    // the rank of the least cost for piece k; the rank of the level-0 cells at its centre when its
    // cost is within 5 % of the mean work of the best
    auto choose = [&](size_t k, const vector<double> &tot, const vector<double> &ph)
    {
        const piece &c = parts[k];
        double mt=0.0, mp=0.0;
        for(int r=0; r<np; ++r)
        {
            mt = MAX(mt,tot[r]);
            mp = MAX(mp,ph[r]);
        }
        auto J = [&](int r)
        {
            double t = MAX(mt,tot[r]+c.w);
            for(auto &s : svc[k])
            if(s.first!=r)
            t = MAX(t,tot[s.first]+s.second);
            return t + lmu*MAX(mp,ph[r]+c.w);
        };
        int best=0;
        double jb = J(0);
        for(int r=1; r<np; ++r)
        {
            const double jr = J(r);
            if(jr<jb)
            {
                jb = jr;
                best = r;
            }
        }
        // the rank of the level-0 cells at the centre: preferred within 5 % of the mean work (fixed
        // model), on a tie (measured model: the parent service is in the cost)
        const int o = (nblk>0 && c.blk>0) ? blk[c.blk].rank : owner(((c.I0+c.I1)/2)>>c.lev,((c.J0+c.J1)/2)>>ysh(c.lev));
        const double slack = lmeas ? 1.0e-12*jb : 0.05*wmeanp*(1.0+lmu);
        if(par.place==1 && o>=0 && o<np && J(o)<=jb+slack)
        return o;
        return best;
    };

    // the new placement
    vector<double> tn = base, pn(np,0.0);
    for(int k : ord)
    {
        rnew[k] = choose(k,tn,pn);
        put(k,rnew[k],tn,pn);
    }
    mnew = cost(tn,pn);

    // the previous placement: boxes of the last layout keep their rank
    vector<double> to = base, po(np,0.0);
    for(int k : ord)
    {
        const piece &c = parts[k];
        for(const reefamr_gpatch &G : (keep_ranks ? GPckpt : GP))
        if(G.lev==c.lev && G.I0==c.I0 && G.I1==c.I1 && G.J0==c.J0 && G.J1==c.J1)
        {
            rold[k] = G.rank;
            anyold = true;
            break;
        }
        if(rold[k]>=0)
        put(k,rold[k],to,po);
    }
    for(int k : ord)
    if(rold[k]<0)
    {
        rold[k] = choose(k,to,po);
        put(k,rold[k],to,po);
    }
    mold = cost(to,po);

    fresh = !anyold || (mold-mnew > par.rebalance*mold) || par.place==2
         || (lmeas && lmeasL-1.0 > par.rebalance && mnew < mold);
    if(keep_ranks && anyold)
    fresh = false;

    // predicted work max/mean (for the message)
    double mt=0.0, st=0.0, mo=0.0, so=0.0;
    for(int r=0; r<np; ++r)
    {
        mt = MAX(mt,tn[r]); st += tn[r];
        mo = MAX(mo,to[r]); so += to[r];
    }
    mnew = (st>0.0) ? mt/(st/np)*wmeanp : mnew;
    mold = (so>0.0) ? mo/(so/np)*wmeanp : mold;
    }

    const vector<int> &rk = fresh ? rnew : rold;

    // my patches, level by level in the order of the pieces (kept: same box, on this rank before)
    for(int l=1; l<=maxlev; ++l)
    for(size_t k=0; k<parts.size(); ++k)
    {
        const piece &c = parts[k];
        if(c.lev!=l || rk[k]!=me)
        continue;

        reefamr_patch *q=nullptr;
        for(size_t m=0; m<oldP.size(); ++m)
        if(!kept[m] && oldP[m]->lev==l && oldP[m]->I0==c.I0 && oldP[m]->I1==c.I1 && oldP[m]->J0==c.J0 && oldP[m]->J1==c.J1)
        {
            kept[m]=1;
            q = oldP[m];
            q->fresh = false;
            break;
        }

        if(q==nullptr)
        q = make_patch(p,pgc,l,c.I0,c.I1,c.J0,c.J1,c.blk);

        newlev[l].push_back((int)newP.size());
        newP.push_back(q);
    }

    if(me==0 && regrids>0 && fresh && anyold)
    cout<<par.name<<": patches placed anew, predicted load max/mean "<<setprecision(3)<<mold/wmeanp<<" -> "<<mnew/wmeanp<<endl;
}

// the blocks and cells of a restriction with a 4x4 stencil (sib_fill)
void reefamr::build_sibs(ghostcell *pgc)
{
    sib_any.assign(maxlev+1,0);
    if(!par.sibs)
    return;

    vector<int> any(maxlev+1,0);

    for(reefamr_patch *c : P)
    {
        const int l = c->lev;
        c->fillsib.clear();
        c->rin.clear();
        if(l<1)
        continue;

        for(size_t e=0; e<c->fill.size(); ++e)
        {
            const reefamr_fill &f = c->fill[e];
            if(f.di>=EXT-1 && f.di<=EXT+c->nx && f.dj>=EY-sy && f.dj<=EY+c->ny-1+sy && f.kind<=2
            && covered(l,f.di-EXT+c->I0,f.dj-EY+c->J0))
            c->fillsib.push_back((int)e);
        }
        if(!c->fillsib.empty())
        any[l] = 1;

        const int nby = c->ny>>sy;
        c->rin.assign((size_t)(c->nx/2)*nby,1);
        for(int bi=0; bi<c->nx/2; ++bi)
        for(int bj=0; bj<nby; ++bj)
        if(!(bi>0 && bi<c->nx/2-1 && (sy==0 || (bj>0 && bj<nby-1))))
        {
            bool in = true;
            for(int a=-1; a<=2 && in; ++a)
            for(int b=-sy; b<=2*sy && in; ++b)
            in = covered(l,c->I0+2*bi+a,c->J0+ychild(bj)+b);
            c->rin[bi*nby+bj] = in ? 1 : 0;
        }
    }

    for(int l=1; l<=maxlev; ++l)
    sib_any[l] = pgc->globalimax(any[l])>0 ? 1 : 0;
}
