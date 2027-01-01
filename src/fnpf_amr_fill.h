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

#ifndef FNPF_AMR_FILL_H_
#define FNPF_AMR_FILL_H_

// fill, restriction and interpolation templates of fnpf_amr (fnpf_amr.cpp, fnpf_amr_lap.cpp)

#include"fnpf_amr.h"
#include"lexer.h"
#include"fdm_fnpf.h"
#include"slice.h"
#include<cmath>
#include<limits>

// FIJK of lexer q (inline: the fills, the Laplace rows and vectors take it per node)
inline int fnpf_amr::fidx(lexer *q, int ii, int jj, int kk) const
{
    return (ii-q->imin)*q->jmax*q->kmaxF + (jj-q->jmin)*q->kmaxF + kk - q->kmin;
}

// --------------------------------------------------------------------- fill, restriction
// the ghost cells of level 0 behind the corners of the rank box, two deep (reefamr::corners0): ns slices with the wet
// flags, a field of columns
template<class SEL>
inline void fnpf_amr::corners_sl(int ns, SEL sel)
{
    corners0(2,ns+1,7462,
             [&](int ii, int jj, double *v)
             {
                 for(int m=0; m<ns; ++m)
                 v[m] = sel(-1,m)(ii,jj);
                 v[ns] = p0->wet[(ii-p0->imin)*p0->jmax + (jj-p0->jmin)];
             },
             [&](int ii, int jj, const double *v)
             {
                 for(int m=0; m<ns; ++m)
                 sel(-1,m)(ii,jj) = v[m];
                 p0->wet[(ii-p0->imin)*p0->jmax + (jj-p0->jmin)] = (int)v[ns];
             });
}

inline void fnpf_amr::corners_col(double *f)
{
    const int K = p0->knoz;
    corners0(2,K+1,7464,
             [&](int ii, int jj, double *v)
             {
                 for(int kk=0; kk<=K; ++kk)
                 v[kk] = f[fidx(p0,ii,jj,kk)];
             },
             [&](int ii, int jj, const double *v)
             {
                 for(int kk=0; kk<=K; ++kk)
                 f[fidx(p0,ii,jj,kk)] = v[kk];
             });
}

// cells around the level-l patches; sel(g,m) gives the slice m of grid g
template<class SEL>
inline void fnpf_amr::fill_sl(int l, int ns, int tag, SEL sel)
{
    if(l==1)
    corners_sl(ns,sel);

    fill_run(l,ns,tag,
             [&](const reefamr_fill &f, double *v)
             {
                 for(int m=0; m<ns; ++m)
                 {
                     if(f.kind==0)
                     v[m] = sel(f.g,m)(f.si,f.sj);
                     else if(f.kind==1)
                     v[m] = pq(sel(f.g,m),glex(f.g),f.si,f.sj,f.ox,f.oy);
                     else
                     v[m] = 0.0;
                 }
             },
             [&](reefamr_patch *c, int id, const reefamr_fill &f, const double *w)
             {
                 for(int m=0; m<ns; ++m)
                 sel(id,m)(f.di,f.dj) = w[m];
             });
}

// columns around the level-l patches; sel(g) gives the Fi-layout array of grid g; d1: only the
// columns next to the patch (fill1, the reach of the Laplace rows)
template<class SEL>
inline void fnpf_amr::fill_col(int l, int tag, SEL sel, bool d1)
{
    const int knf = p0->knoz*((vref==2) ? (1<<l) : 1);
    const int nv = knf+1;

    // G 7 1, the lowest level of a window above level 0: its parent columns are fixed (the parent
    // at the time of the stage output in the unknowns, 0 in the Krylov vectors)
    const bool edge = (lap_edge && l==wlo);

    if(l==1 && !edge)
    corners_col(sel(-1));

    auto ev = [&](const reefamr_fill &f, double *v)
             {
                 if(f.kind==1 && edge)
                 for(int kk=0; kk<=knf; ++kk)
                 v[kk] = std::numeric_limits<double>::quiet_NaN();
                 // X 36: a source grid outside the window of the solve (skip) holds 0
                 else if((f.kind==0 || f.kind==1) && f.g>=0 && skipped(f.g))
                 for(int kk=0; kk<=knf; ++kk)
                 v[kk] = 0.0;
                 else if(f.kind==0)
                 {
                     lexer *q = glex(f.g);
                     const double *src = sel(f.g);
                     for(int kk=0; kk<=knf; ++kk)
                     v[kk] = src[fidx(q,f.si,f.sj,kk)];
                 }
                 else if(f.kind==1)
                 pcol(f.g,f.si,f.sj,f.ox,f.oy,sel(f.g),knf,v);
                 else
                 for(int kk=0; kk<=knf; ++kk)
                 v[kk] = 0.0;
             };
    auto st = [&](reefamr_patch *c, int id, const reefamr_fill &f, const double *w)
             {
                 lexer *pp = c->pp;
                 double *dst = sel(id);
                 if(edge && std::isnan(w[0]))
                 {
                     if(lap_dir)
                     for(int kk=0; kk<=knf; ++kk)
                     dst[fidx(pp,f.di,f.dj,kk)] = 0.0;
                     return;
                 }
                 for(int kk=0; kk<=knf; ++kk)
                 dst[fidx(pp,f.di,f.dj,kk)] = w[kk];
             };
    // (d1: depth 1 on the finest level of the window; the levels below it two columns deep, as far as
    // the stencils of the fills of the next finer level reach around their parent columns)
    if(d1)
    fill_run_sub(l,nv,tag,ev,st,[&](reefamr_patch *c) -> const vector<int>* { return (l==wtop()) ? &FP(c)->fill1 : &FP(c)->fill2; });
    else
    fill_run(l,nv,tag,ev,st);
}

// restriction of point values to the coarse cell centre between the 2x2 children (i0..i0+1,
// j0..j0+1): cubic in x and y on the 4x4 fine cells around them (4th order), the plain
// average next to solids and in the outermost blocks of the refined area (rcub): there the 4x4
// stencil would reach into the cells around the patch, which are filled after the restriction
// from the coarse values it gives, and the composite Laplace operator would be no fixed linear
// map of the leaf unknowns
inline bool fnpf_amr::rcubic(lexer *pp, int i0, int j0)
{
    if(rorder<4)
    return false;
    const int b0 = (sy==1) ? -1 : 0, b1 = (sy==1) ? 2 : 0;     // (2D grid: x only)
    for(int a=-1; a<=2; ++a)
    for(int b=b0; b<=b1; ++b)
    {
    const int n = (i0+a-pp->imin)*pp->jmax + (j0+b-pp->jmin);
    if(pp->flagslice4[n]<0 || (wfill && pp->wet[n]==0))
    return false;
    }
    return true;
}

template<class F>
inline double fnpf_amr::rc4(F f)
{
    const double w[4] = {-1.0/16.0, 9.0/16.0, 9.0/16.0, -1.0/16.0};
    double r = 0.0;
    if(sy==0)       // 2D grid: cubic in x
    {
        for(int a=0; a<4; ++a)
        r += w[a]*f(a-1,0);
        return r;
    }
    for(int a=0; a<4; ++a)
    {
        double ra = 0.0;
        for(int b=0; b<4; ++b)
        ra += w[b]*f(a-1,b-1);
        r += w[a]*ra;
    }
    return r;
}

// covered cells: restricted from the 2x2 children, finest first (the parent may lie on another
// rank: block plans)
template<class SEL>
inline void fnpf_amr::restrict_sl(int ns, SEL sel)
{
    rcub_blocks();
    for(int l=wtop(); l>=wlo+1; --l)
    {
    if(rsib[l])
    fill_run(l,ns+1,7555+l,
             [&](const reefamr_fill &f, double *v)
             {
                 v[ns] = (f.kind==0) ? 1.0 : 0.0;
                 for(int m=0; m<ns; ++m)
                 v[m] = (f.kind==0) ? sel(f.g,m)(f.si,f.sj) : 0.0;
             },
             [&](reefamr_patch *c, int id, const reefamr_fill &f, const double *w)
             {
                 if(w[ns]>0.5)
                 for(int m=0; m<ns; ++m)
                 sel(id,m)(f.di,f.dj) = w[m];
             });
    block_up(l,ns,7550+l,
             [&](reefamr_patch *c, int id, int k, double *v)
             {
                 const int nby = c->ny>>sy;
                 const int bi = k/nby, bj = k%nby;
                 const int i0 = EXT+2*bi, j0 = EY+ychild(bj);
                 const bool hi = rcub[id][k] && rcubic(c->pp,i0,j0);
                 // wfill: the wet children only; none wet: the coarse value stays (NaN)
                 lexer *pp = c->pp;
                 double wc[4] = {1.0,1.0,1.0,1.0};
                 double nw = (sy==1) ? 4.0 : 2.0;
                 if(wfill)
                 {
                     nw = 0.0;
                     for(int a=0; a<2; ++a)
                     for(int b=0; b<=sy; ++b)
                     {
                     wc[2*a+b] = (pp->wet[(i0+a-pp->imin)*pp->jmax + (j0+b-pp->jmin)]==1) ? 1.0 : 0.0;
                     nw += wc[2*a+b];
                     }
                 }
                 for(int m=0; m<ns; ++m)
                 {
                     slice &f = sel(id,m);
                     if(nw==0.0)
                     v[m] = std::numeric_limits<double>::quiet_NaN();
                     else if(hi)
                     v[m] = rc4([&](int a, int b) { return f(i0+a,j0+b); });
                     else if(sy==0)
                     v[m] = (wc[0]*f(i0,j0)+wc[2]*f(i0+1,j0))/nw;
                     else
                     v[m] = (wc[0]*f(i0,j0)+wc[2]*f(i0+1,j0)+wc[1]*f(i0,j0+1)+wc[3]*f(i0+1,j0+1))/nw;
                 }
             },
             [&](const reefamr_block &B, int key, const double *v)
             {
                 for(int m=0; m<ns; ++m)
                 if(!std::isnan(v[m]))
                 sel(B.g,m)(B.ic,B.jc) = v[m];
             });
    }
}

template<class SEL>
inline void fnpf_amr::restrict_col(SEL sel)
{
    for(int l=wtop(); l>=wlo+1; --l)
    {
        const int knc = klev(l-1);
        if(rsib[l])
        {
        const int knf = klev(l);
        fill_run(l,knf+1,7565+l,
                 [&](const reefamr_fill &f, double *v)
                 {
                     if(f.kind!=0)
                     {
                         for(int kk=0; kk<=knf; ++kk)
                         v[kk] = std::numeric_limits<double>::quiet_NaN();
                         return;
                     }
                     const double *src = sel(f.g) + fidx(glex(f.g),f.si,f.sj,0);
                     for(int kk=0; kk<=knf; ++kk)
                     v[kk] = src[kk];
                 },
                 [&](reefamr_patch *c, int id, const reefamr_fill &f, const double *w)
                 {
                     if(std::isnan(w[0]))
                     return;
                     double *dst = sel(id) + fidx(c->pp,f.di,f.dj,0);
                     for(int kk=0; kk<=knf; ++kk)
                     dst[kk] = w[kk];
                 });
        }
        block_up(l,knc+1,7560+l,
                 [&](reefamr_patch *c, int id, int k, double *v)
                 {
                     lexer *pp = c->pp;
                     const double *src = sel(id);
                     const int nby = c->ny>>sy;
                     const int bi = k/nby, bj = k%nby;
                     const int fz = pp->knoz/knc;
                     const int i0 = EXT+2*bi, j0 = EY+ychild(bj);
                     const bool hi = rcub[id][k] && rcubic(pp,i0,j0);
                     const int sI = pp->jmax*pp->kmaxF, sJ = pp->kmaxF;
                     // wfill: the wet children only; none wet: the coarse column stays (NaN)
                     double wc[4] = {1.0,1.0,1.0,1.0};
                     double nw = (sy==1) ? 4.0 : 2.0;
                     if(wfill)
                     {
                         nw = 0.0;
                         for(int a=0; a<2; ++a)
                         for(int b=0; b<=sy; ++b)
                         {
                         wc[2*a+b] = (pp->wet[(i0+a-pp->imin)*pp->jmax + (j0+b-pp->jmin)]==1) ? 1.0 : 0.0;
                         nw += wc[2*a+b];
                         }
                     }
                     // (the 4x4 stencil of rc4 for the whole column, the sums in the same order)
                     if(hi && fz==1 && sy==1 && nw!=0.0)
                     {
                         const double w[4] = {-1.0/16.0, 9.0/16.0, 9.0/16.0, -1.0/16.0};
                         const double *const s0 = src + fidx(pp,i0,j0,0);
                         double *const __restrict r = v;
                         for(int K=0; K<=knc; ++K)
                         r[K] = 0.0;
                         for(int a=0; a<4; ++a)
                         {
                             const double *const __restrict c0 = s0+(a-1)*sI-sJ, *const __restrict c1 = c0+sJ;
                             const double *const __restrict c2 = c1+sJ, *const __restrict c3 = c2+sJ;
                             for(int K=0; K<=knc; ++K)
                             r[K] += w[a]*((((0.0 + w[0]*c0[K]) + w[1]*c1[K]) + w[2]*c2[K]) + w[3]*c3[K]);
                         }
                         return;
                     }
                     for(int K=0; K<=knc; ++K)
                     {
                         const int kf = fz*K;
                         const int n0 = fidx(pp,i0,j0,kf);
                         if(nw==0.0)
                         v[K] = std::numeric_limits<double>::quiet_NaN();
                         else if(hi)
                         v[K] = rc4([&](int a, int b) { return src[n0+a*sI+b*sJ]; });
                         else if(sy==0)
                         v[K] = (wc[0]*src[n0] + wc[2]*src[n0+sI])/nw;
                         else
                         v[K] = (wc[0]*src[n0] + wc[2]*src[n0+sI] + wc[1]*src[n0+sJ] + wc[3]*src[n0+sI+sJ])/nw;
                     }
                 },
                 [&](const reefamr_block &B, int key, const double *v)
                 {
                     // X 36: not into a parent outside the window of the solve (skip)
                     if(B.g>=0 && skipped(B.g))
                     return;
                     lexer *q = glex(B.g);
                     double *dst = sel(B.g);
                     for(int K=0; K<=knc; ++K)
                     if(!std::isnan(v[K]))
                     dst[fidx(q,B.ic,B.jc,K)] = v[K];
                 });
    }
}

// interior of the level-l patches with need(patch) from their parent grids (on the parent's rank)
template<class ND, class SEL>
inline void fnpf_amr::prolong_interior_sl(int l, ND need, int ns, SEL sel)
{
    // (the children of a block: 2x2, on a 2D grid 2x1 with no offset in y)
    const int ncy = 1<<sy;
    if(l==1)
    corners_sl(ns,sel);
    block_down_if(l,2*ncy*ns,7570+l,need,
                  [&](const reefamr_block &B, int key, double *v)
                  {
                      for(int a=0; a<2; ++a)
                      for(int d=0; d<ncy; ++d)
                      for(int m=0; m<ns; ++m)
                      v[(ncy*a+d)*ns+m] = pq(sel(B.g,m),glex(B.g),B.ic,B.jc,a==0?-1:1,(sy==0) ? 0 : (d==0?-1:1));
                  },
                  [&](reefamr_patch *c, int id, int k, const double *v)
                  {
                      const int nby = c->ny>>sy;
                      const int bi = k/nby, bj = k%nby;
                      for(int a=0; a<2; ++a)
                      for(int d=0; d<ncy; ++d)
                      for(int m=0; m<ns; ++m)
                      sel(id,m)(EXT+2*bi+a,EY+ychild(bj)+d) = v[(ncy*a+d)*ns+m];
                  });
}

// columns of the interior of the level-l patches with need(patch): src(g) on the parent's rank,
// dst(id) on the patch
template<class ND, class SRC, class DST>
inline void fnpf_amr::prolong_interior_col(int l, ND need, SRC src, DST dst)
{
    const int knf = klev(l);
    const int nc = knf+1;

    const int ncy = 1<<sy;
    if(l==1)
    corners_col(src(-1));
    block_down_if(l,2*ncy*nc,7580+l,need,
                  [&](const reefamr_block &B, int key, double *v)
                  {
                      // X 36: a parent outside the window of the solve (skip) holds 0
                      if(B.g>=0 && skipped(B.g))
                      {
                          for(int n=0; n<2*ncy*nc; ++n)
                          v[n] = 0.0;
                          return;
                      }
                      for(int a=0; a<2; ++a)
                      for(int d=0; d<ncy; ++d)
                      pcol(B.g,B.ic,B.jc,a==0?-1:1,(sy==0) ? 0 : (d==0?-1:1),src(B.g),knf,&v[(ncy*a+d)*nc]);
                  },
                  [&](reefamr_patch *c, int id, int k, const double *v)
                  {
                      lexer *pp = c->pp;
                      double *f = dst(id);
                      const int nby = c->ny>>sy;
                      const int bi = k/nby, bj = k%nby;
                      for(int a=0; a<2; ++a)
                      for(int d=0; d<ncy; ++d)
                      for(int kk=0; kk<=knf; ++kk)
                      f[fidx(pp,EXT+2*bi+a,EY+ychild(bj)+d,kk)] = v[(ncy*a+d)*nc+kk];
                  });
}


#endif
