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

#include"nhflow_amr.h"
#include"reef3d_mpmd.h"
#include"nhflow_amr_fill.h"
#include"nhflow_momentum_SI.h"
#include"nhflow_si_nhmg.h"
#include"nhflow_tracer_SI.h"
#include"nhflow_longrun.h"
#include"si_eta2D.h"
#include"reefmg2D.h"
#include"vec2D.h"
#include"matrix2D.h"
#include"reefamr_krylov.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"slice4.h"
#include"nhflow_curv.h"
#include"sflow_curv.h"
#include<mpi.h>
#include<map>
#include<Eigen/Sparse>
#include<Eigen/SparseLU>
#include<iomanip>
#include<algorithm>

// Hydrostatic semi-implicit free surface (A 510 12/13) on the multi-block grid (G 50 1, DIVEMesh R 20 1) and with mesh
// refinement (G 1).
//
// Every grid (the native grid -1, the blocks 1.. of lev[0], the patches of the levels) has its own
// nhflow_momentum_SI. The step runs its parts on all grids; between them the cells around the grids take the values
// of the cells they stand for (blocks, ring, siblings) or are interpolated from the coarser level, as the stages of
// the explicit integrators (fill_level0, fill_stage):
//   si_restore                       the water column of the step before
//   fill_level0, fill_stage, si_fillF   eta, WL, wet, U, V, W, UH, VH, WH, omega of t^n around the grids
//   si_begin                         t^n, face depths, bed friction, open boundaries
//   per predictor stage:  si_stage_vel, fill U, V, W, si_stage_rhs (finest level first: the coarse faces next to a
//                                    patch take the mean of its fine advective fluxes)
//   si_predictor_end, fill UHD, VHD, si_assemble   the face coefficients of every grid; the coarse faces next to a
//                                    patch take the fine q^E and q^n; si_rhs: the eta system of every grid
//   si_solve                         one eta system over the leaf cells of all grids (reefamr_si.cpp): BiCGStab,
//                                    preconditioned by one REEFMG2D V-cycle per level-0 grid on its own rows
//                                    (restricted additive Schwarz) and, with patches, the FAC sweep over the
//                                    levels; the wetting and drying iteration over all grids together
//   si_end_faces                     the layer face discharges; the coarse faces next to a patch take the fine
//                                    Q, T, q (the volume of the coarse cell changes by the fine fluxes)
//   si_end_cells                     WL, cells, omega
//   restriction                      the covered cells take the mean of their children (WL, UH, VH, WH, flags)
// A face between two blocks is computed by both from the same values (the filled cells hold the values of the cells
// they stand for), its discharge is the same on both sides.

using namespace nhflow_amr_detail;

namespace
{
typedef reefamr_comms_off comms_off;
}

nhflow_momentum_SI* nhflow_amr::gsi(int g)
{
    return static_cast<nhflow_momentum_SI*>(gmom(g));
}

// ---- the hooks of the eta system of all grids (reefamr_si.cpp)
bool nhflow_amr::rsi_rows_of(int g, rsi_rows &R)
{
    nhflow_momentum_SI *m = gsi(g);
    R.q = glex(g);
    R.e = m->psi;
    R.ax = &m->ax;
    R.ay = &m->ay;
    R.etaI = &m->etaI;
    R.rhsW = &m->rhsW;
    R.depth = &gfd(g)->depth;
    R.bdiag = &m->bdiag;
    return true;
}

// the water level boundaries of every grid: the boundary value in the ghost cell of eta^{n+1}
void nhflow_amr::rsi_bound()
{
    // the solve of the NHFLOW device path: the cells behind the domain edges from the device
    if(si_edge)
    {
    si_edge();
    return;
    }

    for(int g : rsi_grids())
    {
        nhflow_momentum_SI *m = gsi(g);

        for(const auto &f : m->bcf)
        if(f.type==nhflow_momentum_SI::bc_level)
        m->etaI(f.gi,f.gj) = m->etaB(f.gi,f.gj);
    }
}

void nhflow_amr::rsi_run(int g, const std::function<void()> &f)
{
    if(g<0)
    {
        f();
        return;
    }

    comms_off guard(sipgc);
    pscope ps(sipgc,NP(g)->d,d0);
    f();
}

// f(g, lexer, fdm, SI object, stage objects) on every level-0 grid: the native grid with the MPI exchanges of its
// partition, the blocks 1.. on their rank alone (pscope)
template<class F>
void nhflow_amr::si_each(ghostcell *pgc, F f)
{
    f(-1,p0,d0,gsi(-1),*S0p);

    comms_off guard(pgc);
    for(int id : lev[0])
    {
        nhflow_amr_patch *c = NP(id);
        pscope ps(pgc,c->d,d0);
        f(id,c->pp,c->d,gsi(id),c->S);
    }
}

// ... on the patches of level l (on their rank alone)
template<class F>
void nhflow_amr::si_level(ghostcell *pgc, int l, F f)
{
    if(l<1 || l>=(int)lev.size())
    return;

    comms_off guard(pgc);
    for(int id : lev[l])
    {
        nhflow_amr_patch *c = NP(id);
        pscope ps(pgc,c->d,d0);
        f(id,c->pp,c->d,gsi(id),c->S);
    }
}

template<class F>
void nhflow_amr::si_all(ghostcell *pgc, F f)
{
    si_each(pgc,f);

    if(si_lv)
    for(int l=1; l<=maxlev; ++l)
    si_level(pgc,l,f);
}

// nf layer arrays A(g,m) of every grid: the cells around the blocks and the ring of the native grid from the cells
// they stand for, then the partition halo of the native grid; with patches the cells around them, coarse to fine: a
// patch of the same level, or interpolated from the coarser level layer by layer (wet cells, as fill_stage)
template<class A>
void nhflow_amr::si_fill3(ghostcell *pgc, int nf, int tag, A arr)
{
    const int K = p0->knoz;
    const int nv = nf*K;

    if(nblk>0)
    fill_run0(nv,tag,
              [&](const reefamr_fill &f, double *v)
              {
                  if(f.kind!=0)
                  {
                      for(int m=0; m<nv; ++m)
                      v[m] = 0.0;
                      return;
                  }
                  lexer *q = glex(f.g);
                  for(int m=0; m<nf; ++m)
                  {
                      const double *src = arr(f.g,m);
                      for(int k=0; k<K; ++k)
                      v[m*K+k] = src[cidx(q,f.si,f.sj,k)];
                  }
              },
              [&](reefamr_patch *q, int id, const reefamr_fill &f, const double *w)
              {
                  lexer *pp = q->pp;
                  for(int m=0; m<nf; ++m)
                  {
                      double *dst = arr(id,m);
                      for(int k=0; k<K; ++k)
                      dst[cidx(pp,f.di,f.dj,k)] = w[m*K+k];
                  }
              },
              [&](const reefamr_fill &f, const double *w)
              {
                  for(int m=0; m<nf; ++m)
                  {
                      double *dst = arr(-1,m);
                      for(int k=0; k<K; ++k)
                      dst[cidx(p0,f.di,f.dj,k)] = w[m*K+k];
                  }
              });

    if(p0->mpi_size>1)
    for(int m=0; m<nf; ++m)
    {
        pgc->gcparaxV(p0,arr(-1,m),14);
        pgc->gcparacoxV(p0,arr(-1,m),14);
    }

    if(!si_lv)
    return;

    {
        vector<double*> c;
        for(int m=0; m<nf; ++m)
        c.push_back(arr(-1,m));
        rim_cols({},c,{},7464);
    }

    for(int l=1; l<=maxlev; ++l)
    fill_run(l,nv,tag+20+l,
             [&](const reefamr_fill &f, double *v)
             {
                 if(f.kind!=0 && f.kind!=1)
                 {
                     for(int m=0; m<nv; ++m)
                     v[m] = 0.0;
                     return;
                 }
                 lexer *q = glex(f.g);
                 if(f.kind==0)
                 {
                     for(int m=0; m<nf; ++m)
                     {
                         const double *src = arr(f.g,m);
                         for(int k=0; k<K; ++k)
                         v[m*K+k] = src[cidx(q,f.si,f.sj,k)];
                     }
                     return;
                 }
                 double w1[25];
                 pweights(q,f.si,f.sj,f.ox,f.oy,w1,1);
                 for(int m=0; m<nf; ++m)
                 for(int k=0; k<K; ++k)
                 v[m*K+k] = pq3w(arr(f.g,m),q,f.si,f.sj,k,true,w1);
             },
             [&](reefamr_patch *q, int id, const reefamr_fill &f, const double *w)
             {
                 lexer *pp = q->pp;
                 for(int m=0; m<nf; ++m)
                 {
                     double *dst = arr(id,m);
                     for(int k=0; k<K; ++k)
                     dst[cidx(pp,f.di,f.dj,k)] = w[m*K+k];
                 }
             });
}

// omega (sigma velocity, K+1 levels) of all grids: the cells around the blocks and the ring of the native grid from the
// cells they stand for (the face columns between two blocks take the omega of both cells, col_coef), then the
// partition halo of the native grid; the cells around the patches from a sibling or interpolated (pcol)
void nhflow_amr::si_fillF(ghostcell *pgc)
{
    const int K = p0->knoz;
    const int nv = K+1;

    if(nblk>0)
    {
    fill_run0(nv,7640,
              [&](const reefamr_fill &f, double *v)
              {
                  if(f.kind!=0)
                  {
                      for(int m=0; m<nv; ++m)
                      v[m] = 0.0;
                      return;
                  }
                  lexer *q = glex(f.g);
                  const double *src = gfd(f.g)->omegaF;
                  for(int k=0; k<=K; ++k)
                  v[k] = src[fidx(q,f.si,f.sj,k)];
              },
              [&](reefamr_patch *q, int id, const reefamr_fill &f, const double *w)
              {
                  lexer *pp = q->pp;
                  double *dst = NP(q)->d->omegaF;
                  for(int k=0; k<=K; ++k)
                  dst[fidx(pp,f.di,f.dj,k)] = w[k];
              },
              [&](const reefamr_fill &f, const double *w)
              {
                  for(int k=0; k<=K; ++k)
                  d0->omegaF[fidx(p0,f.di,f.dj,k)] = w[k];
              });

    if(p0->mpi_size>1)
    pgc->start7S(p0,d0->omegaF,17);
    }

    if(!si_lv)
    return;

    rim_cols({},{},{d0->omegaF},7465);

    for(int l=1; l<=maxlev; ++l)
    fill_run(l,nv,7660+l,
             [&](const reefamr_fill &f, double *v)
             {
                 if(f.kind==0)
                 {
                     lexer *q = glex(f.g);
                     const double *src = gfd(f.g)->omegaF;
                     for(int k=0; k<=K; ++k)
                     v[k] = src[fidx(q,f.si,f.sj,k)];
                     return;
                 }
                 if(f.kind==1)
                 {
                     pcol(f.g,f.si,f.sj,f.ox,f.oy,gfd(f.g)->omegaF,K,v,1);
                     return;
                 }
                 for(int m=0; m<nv; ++m)
                 v[m] = 0.0;
             },
             [&](reefamr_patch *q, int id, const reefamr_fill &f, const double *w)
             {
                 lexer *pp = q->pp;
                 double *dst = NP(q)->d->omegaF;
                 for(int k=0; k<=K; ++k)
                 dst[fidx(pp,f.di,f.dj,k)] = w[k];
             });
}

// a slice F(g) of every grid: the cells around the blocks and the ring of the native grid, and the cells around the patches
// from a patch of the same level, from the cells they stand for; those interpolated from a coarser grid become 0
void nhflow_amr::si_fill2(ghostcell *pgc, int tag, const std::function<slice&(int)> &F)
{
    if(nblk>0)
    fill_run0(1,tag,
              [&](const reefamr_fill &f, double *v) { v[0] = (f.kind==0) ? F(f.g)(f.si,f.sj) : 0.0; },
              [&](reefamr_patch *c, int id, const reefamr_fill &f, const double *w) { F(id)(f.di,f.dj) = w[0]; },
              [&](const reefamr_fill &f, const double *w) { F(-1)(f.di,f.dj) = w[0]; });

    // (the partition halo alone: the cells behind walls and open boundaries stay as they are)
    gsi(-1)->exchange4(p0,pgc,F(-1));

    if(si_lv)
    for(int l=1; l<=maxlev; ++l)
    fill_run(l,1,tag+20+l,
             [&](const reefamr_fill &f, double *v) { v[0] = (f.kind==0) ? F(f.g)(f.si,f.sj) : 0.0; },
             [&](reefamr_patch *c, int id, const reefamr_fill &f, const double *w) { F(id)(f.di,f.dj) = w[0]; });
}

// The fourth-order horizontal operators (nhflow_momentum_SI_ho.cpp) on the grids of the step. Their stencils run across the
// edges between blocks and between patches of a level, whose cells around hold the values of the neighbour (and hoC of the
// neighbour, so that both sides take the same order on a face they share). At the edge of a level the second-order terms
// stay: a stencil takes no cell interpolated from the coarser grid and no covered coarse cell.
// Uniform grids only: Cartesian with one spacing per direction on all level-0 grids, or curvilinear blocks that are parts of
// one uniform grid of rectangles (ho_turned)
int nhflow_amr::si_ho_uniform(ghostcell *pgc)
{
    if(ho_uni<0)
    {
        // smallest and largest spacing (the largest as -min) in x and y, whether blocks are turned against each other, and
        // whether a grid is not uniform
        double s[6] = {1.0e20,1.0e20,1.0e20,1.0e20,0.0,0.0};

        auto take = [&](int g)
        {
            lexer *q = glex(g);
            nhflow_momentum_SI *m = gsi(g);

            if(q->geo_curv==1)
            {
                if(m->hoT<0)
                m->ho_turned(q,pgc);

                if(m->hoT!=1)
                s[5] = -1.0;

            s[0] = MIN(s[0],m->hod1);
            s[1] = MIN(s[1],-m->hod1);
            s[2] = MIN(s[2],m->hod2);
            s[3] = MIN(s[3],-m->hod2);
            return;
            }

            for(int ii=0; ii<q->knox; ++ii)
            {
            s[0] = MIN(s[0],q->DXN[ii+marge]);
            s[1] = MIN(s[1],-q->DXN[ii+marge]);
            }
            for(int jj=0; jj<q->knoy; ++jj)
            {
            s[2] = MIN(s[2],q->DYN[jj+marge]);
            s[3] = MIN(s[3],-q->DYN[jj+marge]);
            }
        };

        take(-1);
        {
        comms_off guard(pgc);
        for(int id : lev[0])
        take(id);
        }

        for(const rblock &B : blk)
        for(const rseg &e : B.seg)
        if(e.perm[0]!=0)
        s[4] = -1.0;

        MPI_Allreduce(MPI_IN_PLACE,s,6,MPI_DOUBLE,MPI_MIN,pgc->mpi_comm);

        const double eps = p0->geo_curv==1 ? 1.0e-6 : 1.0e-8;
        bool ux = -s[1]-s[0] < eps*s[0], uy = p0->j_dir==1 && -s[3]-s[2] < eps*s[2];

        // blocks turned by a right angle: x of one is y of the other
        if(s[4]<-0.5 && !(ux && uy && fabs(s[0]-s[2]) < eps*s[0]))
        ux = uy = false;

        if(s[5]<-0.5)
        ux = uy = false;

        ho_uni = (ux ? 1 : 0) + (uy ? 2 : 0);

        if(p0->mpirank==0 && p0->geo_mb>0)
        cout<<"NHFLOW semi-implicit: "<<(ho_uni>0 ? "fourth-order horizontal operators across the blocks (uniform grid)"
            : "second-order horizontal operators (the blocks are not one uniform grid)")<<endl;
    }

    return ho_uni;
}

void nhflow_amr::si_ho_begin(ghostcell *pgc)
{
    si_ho_uniform(pgc);

    const bool uni[2] = {(ho_uni&1)!=0, (ho_uni&2)!=0};

    si_all(pgc,[&](int g, lexer *q, fdm_nhf *dd, nhflow_momentum_SI *m, nhflow_stage_obj &S)
    {
        m->ho_begin(q,dd,pgc,uni);

        // the covered cells
        if(m->ho && si_lv)
        for(int ii=0; ii<q->knox; ++ii)
        for(int jj=0; jj<q->knoy; ++jj)
        if(m->hoC(ii,jj)>0.5 && rsi_own(g,ii,jj) && !rsi_leaf(g,ii,jj))
        m->hoC(ii,jj) = 0.0;
    });

    if(ho_uni>0)
    si_fill2(pgc,7690,[&](int g) -> slice& { return gsi(g)->hoC; });
}

void nhflow_amr::si_solve(lexer *p, ghostcell *pgc)
{
    rsi_result r;
    rsi_solve(p,pgc,p->A537==1 ? 20 : 1,r);

    for(int g : rsi_grids())
    {
        nhflow_momentum_SI *m = gsi(g);
        m->psi_iter = r.iter;
        m->psi_time = r.time;
        m->wd_iter = r.wd_iter;
        m->wd_cells = r.dry;
    }
}

// the advection hooks of the grids: a coarse face next to a finer patch takes the mean of the two fine fluxes of every
// layer (multi-block: with the sign of the coarse face), a patch records the fluxes of its box faces; the records of
// a level are sent after its stage (si_step: finest first)
void nhflow_amr::si_hooks(bool on)
{
    for(int g : rsi_grids())
    {
        nhflow_momentum_SI *m = gsi(g);

        if(!on)
        {
            m->fhook = nullptr;
            continue;
        }

        m->fhook = [this,g](lexer *q, int comp, double *Fx, double *Fy)
        {
            const int K = q->knoz;

            rsm_take(g,[&](int dir, int fi, int fj, const double *v, int sgn)
            {
                double *F = (dir==1) ? Fx : Fy;
                for(int k=0; k<K; ++k)
                F[cidx(q,fi,fj,k)] = sgn*v[comp*K+k];
            });

            if(g<0 || P[g]->lev<1)
            return;

            for(int side=0; side<4; ++side)
            for(int r=0; r<rsm_count(g,side); ++r)
            {
                int dir,fi,fj;
                rsm_face(g,side,r,dir,fi,fj);
                double *s = rsm_slot(g,side,r);
                const double *F = (dir==1) ? Fx : Fy;
                for(int k=0; k<K; ++k)
                s[comp*K+k] = F[cidx(q,fi,fj,k)];
            }
        };
    }
}

// q^E and q^n of the coarse faces next to the patches: the means of the fine faces (the right-hand side of the coarse
// cell takes the fine fluxes); the gradient of eta^n of the face as well, which the cell momentum takes (a covered
// cell at the shoreline holds the mean water level of its children over their mean bed, above the lake at rest)
void nhflow_amr::si_match_faces()
{
    rsm_begin(3);

    for(int g : rsi_grids())
    {
        if(g<0 || P[g]->lev<1)
        continue;

        nhflow_momentum_SI *m = gsi(g);
        for(int side=0; side<4; ++side)
        for(int r=0; r<rsm_count(g,side); ++r)
        {
            int dir,fi,fj;
            rsm_face(g,side,r,dir,fi,fj);
            double *s = rsm_slot(g,side,r);
            s[0] = (dir==1) ? m->qxE(fi,fj) : m->qyE(fi,fj);
            s[1] = (dir==1) ? m->qxn(fi,fj) : m->qyn(fi,fj);
            s[2] = (dir==1) ? m->gx0(fi,fj) : m->gy0(fi,fj);
        }
    }

    for(int l=maxlev; l>=1; --l)
    rsm_send(l,8700);

    for(int g : rsi_grids())
    {
        nhflow_momentum_SI *m = gsi(g);
        rsm_take(g,[&](int dir, int fi, int fj, const double *v, int sgn)
        {
            if(dir==1)
            {
            m->qxE(fi,fj) = sgn*v[0];
            m->qxn(fi,fj) = sgn*v[1];
            m->gx0(fi,fj) = sgn*v[2];
            }
            else
            {
            m->qyE(fi,fj) = sgn*v[0];
            m->qyn(fi,fj) = sgn*v[1];
            m->gy0(fi,fj) = sgn*v[2];
            }
        });
    }
}

// Q, T and q of the coarse faces next to the patches after the face update: the means of the fine faces (the coarse
// cell gains the volume the fine faces carry; omega and the next step's Q^n follow)
void nhflow_amr::si_match_layers()
{
    const int K = p0->knoz;
    rsm_begin(2*K+1);

    for(int g : rsi_grids())
    {
        if(g<0 || P[g]->lev<1)
        continue;

        nhflow_momentum_SI *m = gsi(g);
        lexer *q = glex(g);
        for(int side=0; side<4; ++side)
        for(int r=0; r<rsm_count(g,side); ++r)
        {
            int dir,fi,fj;
            rsm_face(g,side,r,dir,fi,fj);
            double *s = rsm_slot(g,side,r);
            const double *Q = (dir==1) ? m->Qx : m->Qy;
            const double *T = (dir==1) ? m->Tx : m->Ty;
            for(int k=0; k<K; ++k)
            {
                s[k] = Q[cidx(q,fi,fj,k)];
                s[K+k] = T[cidx(q,fi,fj,k)];
            }
            s[2*K] = (dir==1) ? m->qx(fi,fj) : m->qy(fi,fj);
        }
    }

    for(int l=maxlev; l>=1; --l)
    rsm_send(l,8720);

    for(int g : rsi_grids())
    {
        nhflow_momentum_SI *m = gsi(g);
        lexer *q = glex(g);
        rsm_take(g,[&](int dir, int fi, int fj, const double *v, int sgn)
        {
            double *Q = (dir==1) ? m->Qx : m->Qy;
            double *T = (dir==1) ? m->Tx : m->Ty;
            for(int k=0; k<K; ++k)
            {
                Q[cidx(q,fi,fj,k)] = sgn*v[k];
                T[cidx(q,fi,fj,k)] = sgn*v[K+k];
            }
            if(dir==1)
            m->qx(fi,fj) = sgn*v[2*K];
            else
            m->qy(fi,fj) = sgn*v[2*K];
        });
    }
}

void nhflow_amr::si_step(lexer *p, fdm_nhf *d, ghostcell *pgc, nhflow_momentum_func *mom, nhflow_stage_obj &S0)
{
    S0p = &S0;
    sipgc = pgc;
    rsipgc = pgc;

    // no blocks and no patches (the adaptive refinement before its first patches): the step of the native grid alone
    if(!active())
    {
        gsi(-1)->step_single(p,d,pgc,S0);
        if(maxlev>=1)
        si_regrid_step(p,pgc);
        return;
    }

    si_lv = (maxlev>=1 && patches_total>0);

    // the time of the blocks and the patches
    for(auto q : P)
    {
        lexer *pp = q->pp;
        pp->dt = p->dt;
        pp->dt_old = p->dt_old;
        pp->simtime = p->simtime;
        pp->count = p->count;
        pp->amr_follow(*p);
    }

    // the beaches of the blocks: the explicit step of the native grid, also where that has no waves and no zones itself
    // (nhflow_momentum_SI::beach_weights)
    nhflow_momentum_SI::beach_step_explicit(p,d,pgc);

    // A 560: the turbulence of the patches and the old time level of the blocks (level 0 and the blocks have made
    // their step before the momentum, turb_composite0)
    turb_step(p,pgc);

    // the water column of the step before, then the state of t^n around the grids
    si_all(pgc,[&](int g, lexer *q, fdm_nhf *dd, nhflow_momentum_SI *m, nhflow_stage_obj &S)
    {
        m->si_restore(q,dd,pgc);
    });

    if(nblk>0)
    fill_level0(pgc,-1);
    if(si_lv)
    for(int l=1; l<=maxlev; ++l)
    fill_stage(pgc,l,-1);
    si_fillF(pgc);

    si_all(pgc,[&](int g, lexer *q, fdm_nhf *dd, nhflow_momentum_SI *m, nhflow_stage_obj &S)
    {
        m->si_begin(q,dd,pgc,S);
    });

    // A 510 11: the face depths and omega of every grid at t^{n+1/2} (nh_begin, from the levels of t^n and of the step
    // before of the grid itself; the cells around the grids hold the state of t^n)
    // (every predictor with the second-order time levels, tl2: the multi-block grid without refinement)
    if(gsi(-1)->onestep || gsi(-1)->nh || gsi(-1)->tl2)
    si_all(pgc,[&](int g, lexer *q, fdm_nhf *dd, nhflow_momentum_SI *m, nhflow_stage_obj &S)
    {
        m->nh_begin(q,dd,pgc);
    });

    // the fourth-order horizontal operators
    if(nhflow_momentum_SI::elm_mode(p)==0 && !nhflow_momentum_SI::blockform())
    si_ho_begin(pgc);

    // tp2: two passes as step_single, the first (the estimate) gives the advecting transport of the step,
    // theta Q^{n+1} + (1 - theta) Q^n, the second advects with it and solves again (the faces back to t^n)
    const int npass = (gsi(-1)->tl2 || gsi(-1)->tp2) ? 2 : 1;

    for(int pass=0; pass<npass; ++pass)
    {
        const bool estimate = (pass<npass-1);

        si_all(pgc,[&](int g, lexer *q, fdm_nhf *dd, nhflow_momentum_SI *m, nhflow_stage_obj &S)
        {
            m->si_pass = pass;
            if(pass>0)
            m->si_corrector(q,dd,pgc);
        });

        // tl2: omega of the transport of the estimate (omega_step) around the grids
        if(pass>0 && gsi(-1)->tl2)
        si_fillF(pgc);

        // the advection hooks (face matching with the patches)
        if(si_lv)
        si_hooks(true);

        // predictor: the velocities of a stage around the grids before its fluxes
        const int ns = gsi(-1)->si_stages();

        for(int s=0; s<ns; ++s)
        {
            si_all(pgc,[&](int g, lexer *q, fdm_nhf *dd, nhflow_momentum_SI *m, nhflow_stage_obj &S)
            {
                m->si_stage_vel(q,dd,pgc,S,s);
            });

            si_fill3(pgc,3,7601+s,[&](int g, int c) -> double*
            {
                fdm_nhf *dd = gfd(g);
                return c==0 ? dd->U : (c==1 ? dd->V : dd->W);
            });

            // the explicit terms, finest level first: the coarse faces next to the patches take the fine fluxes
            if(si_lv)
            {
                rsm_begin(3*p0->knoz);
                for(int l=maxlev; l>=1; --l)
                {
                    si_level(pgc,l,[&](int g, lexer *q, fdm_nhf *dd, nhflow_momentum_SI *m, nhflow_stage_obj &S)
                    {
                        m->si_stage_rhs(q,dd,pgc,S,s);
                    });
                    rsm_send(l,8740);
                }
            }

            si_each(pgc,[&](int g, lexer *q, fdm_nhf *dd, nhflow_momentum_SI *m, nhflow_stage_obj &S)
            {
                m->si_stage_rhs(q,dd,pgc,S,s);
            });
        }

        if(si_lv)
        si_hooks(false);

        // the cell predictor around the grids, then the face coefficients and the eta system of every grid
        si_all(pgc,[&](int g, lexer *q, fdm_nhf *dd, nhflow_momentum_SI *m, nhflow_stage_obj &S)
        {
            m->si_predictor_end(q,dd,pgc);
        });

        si_fill3(pgc,2,7610,[&](int g, int c) -> double*
        {
            return c==0 ? gsi(g)->UHD : gsi(g)->VHD;
        });

        // A 620: the density for the pressure gradient from the predictor of the tracers with the old part of the
        // transport (forward-backward with the step after the momentum); tracers on the level-0 grids only
        if(p->A620>0 && !estimate)
        {
            si_each(pgc,[&](int g, lexer *q, fdm_nhf *dd, nhflow_momentum_SI *m, nhflow_stage_obj &S)
            {
                m->si_old_closed(q,pgc);
                m->ptrc->save(dd);
            });

            si_tracer(p,pgc,1);

            si_each(pgc,[&](int g, lexer *q, fdm_nhf *dd, nhflow_momentum_SI *m, nhflow_stage_obj &S)
            {
                m->si_density(q,dd);
                m->ptrc->restore(dd);
            });
        }

        si_all(pgc,[&](int g, lexer *q, fdm_nhf *dd, nhflow_momentum_SI *m, nhflow_stage_obj &S)
        {
            m->si_assemble(q,dd,pgc);
        });

        if(si_lv)
        si_match_faces();

        si_all(pgc,[&](int g, lexer *q, fdm_nhf *dd, nhflow_momentum_SI *m, nhflow_stage_obj &S)
        {
            m->si_rhs(q,dd,pgc);
        });

        // one eta system over all grids; with the non-hydrostatic pressure (A 520 > 0) the coupled eta-phi system over
        // all grids (the estimate pass of tp2: the eta system with the phi face terms of the step before)
        if(gsi(-1)->nh && !estimate)
        si_nh_solve(p,pgc);

        else
        si_solve(p,pgc);

        // the estimate: the face discharges of t^{n+1} and with them the transport of the step (Tx, Ty), the coarse
        // faces next to the patches from the fine faces
        if(estimate)
        {
            si_all(pgc,[&](int g, lexer *q, fdm_nhf *dd, nhflow_momentum_SI *m, nhflow_stage_obj &S)
            {
                m->face_update(q,dd,pgc);
                m->df_faces(q,dd,pgc,false);
            });

            if(si_lv)
            si_match_layers();

            // eta^{n+1} of the estimate for the explicit part of its gradient in the second pass
            if(gsi(-1)->ho)
            {
                si_all(pgc,[&](int g, lexer *q, fdm_nhf *dd, nhflow_momentum_SI *m, nhflow_stage_obj &S)
                {
                    m->ho_estimate(q,dd,pgc);
                });

                si_fill2(pgc,7720,[&](int g) -> slice& { return gsi(g)->hoE; });
            }
        }
    }

    // faces, water level, cells
    si_all(pgc,[&](int g, lexer *q, fdm_nhf *dd, nhflow_momentum_SI *m, nhflow_stage_obj &S)
    {
        m->si_end_faces(q,dd,pgc);
    });

    if(si_lv)
    si_match_layers();

    si_all(pgc,[&](int g, lexer *q, fdm_nhf *dd, nhflow_momentum_SI *m, nhflow_stage_obj &S)
    {
        m->si_end_cells(q,dd,pgc,S);
    });

    // the covered cells: the mean of their children
    if(si_lv)
    {
        {
        comms_off guard(pgc);
        restrict_surface(0);
        restrict_momentum(0,false);
        }
        restrict_flags(pgc,0);
        halo0(pgc,0);

        // the restricted water level is the start of the next step of the coarse cell
        for(int g : rsi_grids())
        {
            lexer *q = glex(g);
            nhflow_momentum_SI *m = gsi(g);
            fdm_nhf *dd = gfd(g);
            for(int ii=q->imin; ii<q->imin+q->imax; ++ii)
            for(int jj=q->jmin; jj<q->jmin+q->jmax; ++jj)
            m->WLk(ii,jj) = dd->WL(ii,jj);
        }
    }

    // tl2: the acceleration of the implicit part of the step around the grids (the face states of the one-step predictor)
    si_fill_acc(pgc);

    // the state of t^{n+1} around the blocks and in the ring (output, time step)
    if(nblk>0)
    fill_level0(pgc,-1);
    si_fillF(pgc);

    // tracers (A 600) with the transport of the step
    if(p->A600>0)
    si_tracer(p,pgc);

    // the log of all grids: volume of the leaf cells, discharges over the open boundaries
    double loc[4] = {0.0,0.0,0.0,0.0}, all[4];

    for(int g : rsi_grids())
    {
        lexer *q = glex(g);
        fdm_nhf *dd = gfd(g);
        nhflow_momentum_SI *m = gsi(g);

        for(int ii=0; ii<q->knox; ++ii)
        for(int jj=0; jj<q->knoy; ++jj)
        if(rsi_leaf(g,ii,jj))
        loc[0] += dd->WL(ii,jj)*m->carea(q,ii,jj);

        // the native grid has summed its discharges over the ranks already
        if(g>=0)
        {
        loc[1] += m->Qin;
        loc[2] += m->Qout;
        loc[3] += m->vrelax;
        }
    }

    MPI_Allreduce(loc,all,4,MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);

    nhflow_momentum_SI *m0 = gsi(-1);
    m0->write_log(p,all[0],all[1]+m0->Qin,all[2]+m0->Qout,all[3]+m0->vrelax,m0->psi_iter,m0->wd_iter,m0->wd_cells);

    if(p->mpirank==0 && (p->count%p->P12==0))
    {
    cout<<"SI eta ("<<(si_lv ? "all grids" : "multi-block")<<"): iter "<<m0->psi_iter<<"  time "<<setprecision(3)<<m0->psi_time;

    if(p->A537==1)
    cout<<"  wetdry iterations "<<m0->wd_iter<<"  dry cells "<<m0->wd_cells;

    cout<<endl;
    }

    if(maxlev>=1)
    si_regrid_step(p,pgc);
}

// the one-step predictor (A 510 11) with the second-order time levels: the acceleration of the step before around the grids
void nhflow_amr::si_fill_acc(ghostcell *pgc)
{
    if(!gsi(-1)->tl2 || !gsi(-1)->onestep)
    return;

    si_fill3(pgc,3,7630,[&](int g, int c) -> double*
    {
        nhflow_momentum_SI *m = gsi(g);
        return c==0 ? m->accU : (c==1 ? m->accV : m->accW);
    });

    si_fill3(pgc,3,7640,[&](int g, int c) -> double*
    {
        nhflow_momentum_SI *m = gsi(g);
        return c==0 ? m->vaU : (c==1 ? m->vaV : m->vaW);
    });
}

// the refinement follows the flags; the cells around the patches at the end of the step (the output)
void nhflow_amr::si_regrid_step(lexer *p, ghostcell *pgc)
{
    if(regrid_hold)
    return;

    const int id = layout_id;
    si_fresh = false;
    si_lv = true;                   // (the fills around the patches, also of the first ones)
    regrid_step(p,pgc);

    // (the step on a device, the patches as they were: it has the cells around them)
    if(dev_state && id==layout_id)
    return;

    if(si_fresh)
    si_new_faces(pgc);

    // (new patches: their cells around)
    if(id!=layout_id && patches_total>0)
    si_fill_acc(pgc);

    // (the wet pattern of a patch without a solve, for a checkpoint and for a device: all wet)
    if(id!=layout_id)
    for(auto q : P)
    {
        nhflow_momentum_SI *m = static_cast<nhflow_momentum_SI*>(NP(q)->pmom);
        if(m==nullptr || m->psi==nullptr)
        continue;
        double *w = m->psi->wd_state();
        const size_t n = (size_t)q->pp->imax*q->pp->jmax;
        if(std::all_of(w,w+n,[](double v){ return v==0.0; }))
        std::fill(w,w+n,1.0);
    }

    if(patches_total>0)
    fill_out(pgc);
    if(nblk>0)
    fill_level0(pgc,-1);
}

// the regrid at the end of a step that a device has made (nhflow_device_runner)
bool nhflow_amr::device_regrid(lexer *p, ghostcell *pgc, const std::function<void(bool)> &state)
{
    if(!regrid_due(p))
    return false;

    sipgc = pgc;
    rsipgc = pgc;

    for(auto q : P)
    {
        q->pp->dt = p->dt;
        q->pp->dt_old = p->dt_old;
        q->pp->simtime = p->simtime;
        q->pp->count = p->count;
    }

    const int id = layout_id;
    dev_state = state;
    si_regrid_step(p,pgc);
    dev_state = nullptr;

    return layout_id!=id;
}

// the depth of the step before of the faces that a new patch has from the coarser grid: the depth of t^{n+1} (as si_begin of
// the next step makes it, with the cells around the patches) less the change of the coarse faces over the step
void nhflow_amr::si_new_faces(ghostcell *pgc)
{
    if(nblk>0)
    fill_level0(pgc,-1);
    for(int l=1; l<=maxlev; ++l)
    fill_stage(pgc,l,-1);
    si_fillF(pgc);

    for(int l=1; l<=maxlev; ++l)
    for(int id : lev[l])
    if(id<int(si_hxd.size()) && !si_hxd[id].empty())
    {
        lexer *pp = P[id]->pp;
        nhflow_momentum_SI *m = gsi(id);
        pscope ps(pgc,gfd(id),d0);
        m->face_depth(pp,gfd(id),pgc);

        for(int e=0; e<2; ++e)
        for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
        for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
        {
            double &o = (e==0 ? m->nHxo : m->nHyo)[lij(pp,ii,jj)];
            if(o>-1.5)
            continue;
            const double h = e==0 ? m->Hx(ii,jj) : m->Hy(ii,jj);
            o = h>0.0 ? h - (e==0 ? si_hxd : si_hyd)[id][lij(pp,ii,jj)] : 0.0;
        }
    }

    si_hxd.clear();
    si_hyd.clear();
}


// tracers (A 600) of all blocks: the substeps of every block in lockstep (the same number on all grids
// and ranks), the cells around the blocks and the ring filled before each; the log over the own cells,
// the gauges P 51 from the nearest own cell centre of all grids
void nhflow_amr::si_tracer(lexer *p, ghostcell *pgc, int phase)
{
    const int nt = gsi(-1)->ptrc->nt;

    auto arr = [&](int g, int c) -> double* { return nhflow_tracer_SI::field(gfd(g),c); };

    double r = 0.0;

    si_each(pgc,[&](int g, lexer *q, fdm_nhf *dd, nhflow_momentum_SI *m, nhflow_stage_obj &S)
    {
        r = max(r,m->ptrc->prepare(q,dd,phase));
    });

    double rg;
    MPI_Allreduce(&r,&rg,1,MPI_DOUBLE,MPI_MAX,pgc->mpi_comm);
    const int ns = nhflow_tracer_SI::substeps(p,rg);

    // the fluid mask around the blocks and in the halo (static, once): filled as a tracer
    if(!sitr_mask)
    {
        si_fill3(pgc,1,7674,[&](int g, int c) -> double* { return gsi(g)->ptrc->mask; });
        sitr_mask = true;
    }

    for(int s=0; s<ns; ++s)
    {
        si_fill3(pgc,nt,7670,arr);

        si_each(pgc,[&](int g, lexer *q, fdm_nhf *dd, nhflow_momentum_SI *m, nhflow_stage_obj &S)
        {
            m->ptrc->flushed(q,dd,s,ns);
        });

        si_fill3(pgc,nt,7676,[&](int g, int c) -> double* { return gsi(g)->ptrc->Cx[c]; });

        si_each(pgc,[&](int g, lexer *q, fdm_nhf *dd, nhflow_momentum_SI *m, nhflow_stage_obj &S)
        {
            m->ptrc->substep(q,dd,s,ns);
        });
    }

    si_fill3(pgc,nt,7672,arr);

    si_each(pgc,[&](int g, lexer *q, fdm_nhf *dd, nhflow_momentum_SI *m, nhflow_stage_obj &S)
    {
        m->ptrc->ghosts(q,dd);
    });

    if(phase==1)
    return;

    // the log: own cells of all grids
    nhflow_tracer_SI::stats st;
    nhflow_tracer_SI::stats_zero(st);

    for(int g : rsi_grids())
    gsi(g)->ptrc->sums(glex(g),gfd(g),[&](int ii, int jj){ return rsi_leaf(g,ii,jj); },st);

    nhflow_tracer_SI::reduce(p,st);
    gsi(-1)->ptrc->write_log(p,st,ns,rg);

    // gauges: the nearest own cell centre of the grids of this rank, then over the ranks
    if(p->P51>0)
    {
        const int ng = p->P51;

        if(sitr_dist.empty())
        {
            sitr_dist.assign(ng,1.0e30);
            sitr_cell.assign(ng,-1);
            sitr_grid.assign(ng,-2);

            for(int g : rsi_grids())
            {
                vector<double> dist;
                vector<int> cell;
                gsi(g)->ptrc->gauge_find(glex(g),[&](int ii, int jj){ return rsi_leaf(g,ii,jj); },dist,cell);

                for(int k=0; k<ng; ++k)
                if(cell[k]>=0 && dist[k]<sitr_dist[k])
                {
                sitr_dist[k] = dist[k];
                sitr_cell[k] = cell[k];
                sitr_grid[k] = g;
                }
            }
        }

        const size_t nv = 3*nt;
        vector<double> val((size_t)ng*nv,0.0), dist = sitr_dist;

        for(int g : rsi_grids())
        {
            vector<int> cell(ng,-1);
            for(int k=0; k<ng; ++k)
            if(sitr_grid[k]==g)
            cell[k] = sitr_cell[k];

            vector<double> v;
            gsi(g)->ptrc->gauge_values(glex(g),gfd(g),cell,v);

            for(int k=0; k<ng; ++k)
            if(sitr_grid[k]==g)
            for(size_t q=0; q<nv; ++q)
            val[k*nv+q] = v[k*nv+q];
        }

        nhflow_tracer_SI::gauge_combine(p,dist,val);
        nhflow_tracer_SI::gauge_write(p,val);
    }
}

// the time step of the semi-implicit step over the block cells (nhflow_timestep_SI::start): the
// advective limit per cell and the explicit horizontal diffusion of the predictor
void nhflow_amr::dt_si_cmin(double cfl, double &cmin, double &hmax)
{
    for(auto q : P)
    {
        nhflow_amr_patch *c = NP(q);
        lexer *pp = c->pp;
        fdm_nhf *dd = c->d;
        double *EVh = (pp->A561>0) ? dd->EVH : dd->EV;

        for(int ii=EXT; ii<EXT+c->nx; ++ii)
        for(int jj=EY; jj<EY+c->ny; ++jj)
        {
            const int n2 = lij(pp,ii,jj);

            if(pp->flagslice4[n2]<0 || pp->wet[n2]!=1 || dd->WL(ii,jj)<=pp->A544)
            continue;

            hmax = MAX(hmax,dd->WL(ii,jj));

            // the speed of the first internal mode (A 620)
            const double ci = pp->A620>0 ? nhflow_momentum_SI::internal_speed(pp,dd,ii,jj) : 0.0;

            for(int kk=0; kk<pp->knoz; ++kk)
            {
                const int n = cidx(pp,ii,jj,kk);

                // the Courant number of the flow and the internal speed; A 549 1: the flow up to A549_c
                cmin = MIN(cmin,nhflow_momentum_SI::adv_cmin(pp,dd->U[n],dd->V[n],ci,ii,jj,cfl));

                if(pp->A512>0 || pp->A560>0 || pp->A547_c>0.0 || pp->A547_nu0>0.0)
                {
                const double visc = dd->VISC[n] + EVh[n];
                const double lam = pp->geo_curv==1 ? sflow_curv::inv2(pp,ii,jj)
                                 : 1.0/(pp->DXN[ii+marge]*pp->DXN[ii+marge]) + pp->y_dir/(pp->DYN[jj+marge]*pp->DYN[jj+marge]);

                cmin = MIN(cmin, 0.25/(visc*lam + 1.0e-20)/(2.0*cfl));
                }
            }
        }
    }
}

// long-run statistics (P 160): the blocks 1.. (their own cells)
void nhflow_amr::longrun_grids(nhflow_longrun *lr)
{
    lr->hide = nring.empty() ? nullptr : nring.data();

    for(int id : lev[0])
    {
        nhflow_amr_patch *c = NP(id);
        reefamr_patch *q = P[id];
        lr->add_grid(c->pp,c->d,EXT,EXT+q->nx,EY,EY+q->ny);
    }
}

// ---------------------------------------------------------------------------------------------------------------------
// A 520 > 0 on a multi-block grid or with mesh refinement: the coupled eta-phi system of the non-hydrostatic pressure (nhflow_momentum_SI_nh.cpp)
// over the level-0 grids (the native grid and the blocks) and the patches, as one system in place of the eta system of
// si_solve.
//
// The unknowns are those of the own columns of every grid (rsi_own: the native grid without its ring, a block without
// the cells around it). Every grid keeps its operator, assembled from its face derivatives as on one grid
// (nh_mb_assemble). A face between two blocks couples an own column of a block to a column around it; that column
// stands for a column of the neighbouring block, whose value it takes before every product (fillbox: the own values of
// all grids into etaI and PHI, the level-0 fill of both, xslice and si_fill3, as the fills of the step, the filled values
// into the box vector), then every grid takes the product on its own rows. The face is computed by both blocks from the
// same values, as the faces of the explicit terms and of the eta system: two and four blocks of the same grid agree to
// 1e-10 m at A 506 1e-9.
//
// FGMRES(30) over the own rows of all grids (the stopping test of nh_solve_mg: A 506 of the max-norm of the starting
// residual of the step, rows in metres), right-preconditioned by restricted additive Schwarz with overlap: one V-cycle
// of every grid on its own columns and the columns within NOV of them (the rows the grid assembles there from the
// filled cells, the residual there from the grid that holds them), the result kept on the own columns. A block (and
// the native grid on one rank) cycles on the rectangle of its own and overlap columns. Internal seiche on two blocks of
// 50 x 8 columns, 50 layers (dx/H 0.02): overlap 0 50 - 300 iterations per step, 3: 13 - 300, 8: 11 - 19 (one
// Cartesian grid 7 - 16). No coarse space across the grids: 16 blocks of a dispersive basin took 20 iterations, 2
// blocks 10.
//
// A grid without a non-hydrostatic own column (A 630 outside the regions) has eta alone, one unknown per column
// (nh_mb_assemble_h): its phi rows are identity rows with phi = 0 and its faces carry no phi term, so the system is the
// same; the faces to non-hydrostatic columns around the grid take phi from the filled cells (nh_mb_matvec_h). Basin of
// 16 blocks of 32 x 8 columns, 8 layers, 4 s: all hydrostatic (A 520 0) 10.0 s, all non-hydrostatic 22.8 s, the
// non-hydrostatic pressure in 4 blocks (A 630, ramp 1 m) 19.4 s with eta and phi in all blocks, 13.9 s with eta alone in
// the other 12 (a quarter of the non-hydrostatic cost: 13.2 s); 7.5 iterations per step either way, at A 506 1e-10 the
// same water levels to 1e-11 m (1 and 2 ranks).
// Wetting and drying (A 537 1): the pattern of the mass rows iterated over all grids together, from all wet, at most 20
// passes. Not yet: the non-orthogonal iteration of nhco (one solve per step), the lagged preconditioner of nh_solve_mg
// (rebuilt every step).
//
// Patches (G 1, fixed or adaptive): the unknowns are those of the leaf columns of all grids, the native grid, the blocks and
// the patches of every level, as in the eta system (rsi_solve). A covered column holds the mean of its children
// (rsi_restrict, si_nh_restrict), the columns around a patch those of a patch of the same level or the values
// interpolated from the coarser level. A coarse face next to a patch carries the discharge of its two fine faces in every
// layer, in the residual (si_match_layers) and in the product (si_nh_match: the rows of the two columns of the face
// changed by the difference of the discharges), so volume and the layer constraint are kept across the levels. The
// preconditioner is one sweep over the levels, coarse to fine: the Schwarz cycle of the level-0 grids with rows on the
// covered columns too, interpolated to the patches, then the cycle of the patches of each level with the residual of
// the composite system. Standing wave with kh 3.1 (2 m long, 1 m deep, 16 coarse cells per wave) after 2 s: a patch over the
// whole basin gives the uniform fine grid to 8e-5 m (the start interpolated), inside a patch over the middle the error of
// the coarse grid falls from 9.7e-4 to 1.3e-4 m; 10 to 13 iterations at A 506 1e-8 (7 with the patch over the basin).
// Groups of dry columns (si_islands) that reach the edge of a patch count as connected to the water.
// ---------------------------------------------------------------------------------------------------------------------
namespace
{
// the overlap of the Schwarz preconditioner (columns around a block, in the ring of the native grid); environment NHMBOV:
// another overlap (test)
const int NOV = getenv("NHMBOV") ? atoi(getenv("NHMBOV")) : 8;

// the grids without a non-hydrostatic own column with eta alone (nh_mb_assemble_h); environment NHMBH=0: all grids with
// eta and phi (test)
const bool NHH = !(getenv("NHMBH") && atoi(getenv("NHMBH"))==0);

struct nhmb_grid
{
    int g = -1;
    lexer *q = nullptr;
    fdm_nhf *d = nullptr;
    nhflow_momentum_SI *m = nullptr;
    int lev = 0;
    int nx = 0, ny = 0, N = 0;
    bool h = false;                 // no non-hydrostatic own column: eta alone (Bg = 1), else Bg = B
    int Bg = 0;
    size_t off = 0, n = 0;          // the box of the grid in the composite vector (Bg per box column)
    std::vector<int> cix, ciy;      // the columns of the residual (SLICELOOP4 order)
    std::vector<char> own;          // per box column (ii ny + jj)
    std::vector<char> cov;          // the own columns that a finer patch covers (no row in the system)
    std::vector<double> xr, F0, y;  // residual vectors (SLICELOOP4 order)
    bool sub = false;               // the preconditioner on the own rectangle box (i0, j0, nx, ny)
    int box[4] = {0,0,0,0};
    std::vector<double> rs, zs;
};
}

int nhflow_amr::si_islands(std::vector<std::vector<char>> &pw, const std::function<bool(int ig, int dir, long q)> &open)
{
    std::vector<int> G(1,-1);
    std::vector<int> ig(P.size()+1,-1);
    ig[0] = 0;

    // (the native grid, the blocks, the patches by level: the order of si_all)
    for(int l=0; l<=(si_lv ? maxlev : 0); ++l)
    for(int id : lev[l])
    {
    ig[id+1] = int(G.size());
    G.push_back(id);
    }

    const int n = int(G.size());

    // the cells around the grids: the cell they stand for (of this rank; none: -1)
    std::vector<std::vector<std::pair<int,int>>> src(n);
    for(int m=0; m<n; ++m)
    {
        lexer *q = glex(G[m]);
        src[m].assign((size_t)q->imax*q->jmax,std::pair<int,int>(-1,0));
        const std::vector<reefamr_fill> &fl = m==0 ? nfill : P[G[m]]->fill;

        for(const reefamr_fill &f : fl)
        if(f.kind==0 && ig[f.g+1]>=0)
        src[m][lij(q,f.di,f.dj)] = std::pair<int,int>(ig[f.g+1],int(lij(glex(f.g),f.si,f.sj)));
    }

    std::vector<std::vector<char>> mark(n);
    for(int m=0; m<n; ++m)
    mark[m].assign(pw[m].size(),0);

    std::vector<std::pair<int,int>> comp;
    int nisl = 0;

    for(int m=0; m<n; ++m)
    {
        lexer *q0 = glex(G[m]);

        for(int ii=0; ii<q0->knox; ++ii)
        for(int jj=0; jj<q0->knoy; ++jj)
        {
            const int s0 = int(lij(q0,ii,jj));

            if(pw[m][s0]!=0 || mark[m][s0] || !rsi_leaf(G[m],ii,jj) || !rsi_own(G[m],ii,jj))
            continue;

            comp.assign(1,std::pair<int,int>(m,s0));
            mark[m][s0] = 1;
            bool out = false;

            for(size_t e=0; e<comp.size(); ++e)
            {
                const int a = comp[e].first, s = comp[e].second;
                lexer *q = glex(G[a]);
                const int jm = q->jmax;
                const bool yd = q->j_dir==1;
                const bool op[4] = {open(a,1,s), open(a,1,s-jm), yd && open(a,2,s), yd && open(a,2,s-1)};
                const int nb[4] = {s+jm, s-jm, s+1, s-1};

                for(int f=0; f<4; ++f)
                {
                    if(!op[f])
                    continue;

                    std::pair<int,int> t(a,nb[f]);
                    const int i1 = nb[f]/jm + q->imin, j1 = nb[f]%jm + q->jmin;

                    if(i1<0 || j1<0 || i1>=q->knox || j1>=q->knoy || q->flagslice4[nb[f]]<=0)
                    {
                    out = true;
                    continue;
                    }

                    if(!rsi_own(G[a],i1,j1))
                    t = src[a][nb[f]];

                    // (next to another level: open)
                    else if(!rsi_leaf(G[a],i1,j1))
                    t.first = -1;

                    if(t.first<0 || pw[t.first][t.second]!=0)
                    {
                    out = true;
                    continue;
                    }

                    if(!mark[t.first][t.second])
                    {
                    mark[t.first][t.second] = 1;
                    comp.push_back(t);
                    }
                }
            }

            if(!out)
            {
            for(const std::pair<int,int> &t : comp)
            pw[t.first][t.second] = 2;
            ++nisl;
            }
        }
    }

    return nisl;
}

// ---------------------------------------------------------------------------------------------------------------------
// The adaptive refinement (G 2 > 0) with the non-hydrostatic pressure: the state the semi-implicit step carries from one step
// to the next, besides the water level and the momentum (nhflow_amr::regrid_state): the face discharges Q^{n+1} and the transport
// of the step, the discharges of phi (the estimate of the next step), phi, omega and the levels of the step before (the second
// order in time, the initial guess). A patch that stays keeps its own; a new one takes the state of an old patch of its level where
// one was, else that of the coarser grid:
//  - phi linear with limited slopes, the changes over the step before constant in the coarse cell
//  - the discharges per width on the faces of the coarse cell linear along the face (the mean is that of the coarse face), on the
//    faces inside so that the four fine cells have the divergence of the coarse one (Toth & Roe 2002, J. Comput. Phys. 180)
// Without it a new patch began with the discharges of its cell velocities, without phi and with first-order time levels.
// Before a regrid the covered faces of the coarser grids take the mean of their fine faces: cells that are uncovered go on
// with them.
// ---------------------------------------------------------------------------------------------------------------------
bool nhflow_amr::si_regrids()
{
    return p0->A534==1 && p0->A520>0 && mom0!=nullptr && gsi(-1)->nh && gsi(-1)->qini;
}

void nhflow_amr::si_regrid_cover(ghostcell *pgc)
{
    const int K = p0->knoz;
    const int nf = 3*K;                     // Q, T, NQ of a face

    for(int l=maxlev; l>=1; --l)
    block_up(l,4*nf+2*(K+1)+1,7560+l,
             [&](reefamr_patch *q, int id, int kb, double *v)
             {
                 lexer *pp = q->pp;
                 nhflow_momentum_SI *m = gsi(id);
                 fdm_nhf *dd = gfd(id);
                 const int nby = q->ny>>sy;
                 const int i0 = EXT+2*(kb/nby), j0 = EY+ychild(kb%nby);
                 const double *X[3] = {m->Qx,m->Tx,m->NQx}, *Y[3] = {m->Qy,m->Ty,m->NQy};

                 for(int e=0; e<3; ++e)
                 for(int k=0; k<K; ++k)
                 {
                 const int o = e*K+k;
                 auto x = [&](int a){ return sy==1 ? 0.5*(X[e][cidx(pp,a,j0,k)] + X[e][cidx(pp,a,j0+1,k)]) : X[e][cidx(pp,a,j0,k)]; };
                 auto y = [&](int b){ return 0.5*(Y[e][cidx(pp,i0,b,k)] + Y[e][cidx(pp,i0+1,b,k)]); };
                 v[o] = x(i0-1);
                 v[nf+o] = x(i0+1);
                 v[2*nf+o] = sy==1 ? y(j0-1) : 0.0;
                 v[3*nf+o] = sy==1 ? y(j0+1) : 0.0;
                 }

                 double w[4] = {0.5,0.5,0.0,0.0};
                 if(sy==1)
                 w[0] = w[1] = w[2] = w[3] = 0.25;
                 if(pp->geo_curv==1)
                 cw4(pp,i0,j0,w);

                 for(int k=0; k<=K; ++k)
                 for(int e=0; e<2; ++e)
                 {
                 const double *f = e==0 ? dd->omegaF : m->nOmP.data();
                 double r = w[0]*f[fidx(pp,i0,j0,k)] + w[1]*f[fidx(pp,i0+1,j0,k)];
                 if(sy==1)
                 r += w[2]*f[fidx(pp,i0,j0+1,k)] + w[3]*f[fidx(pp,i0+1,j0+1,k)];
                 v[4*nf+e*(K+1)+k] = r;
                 }

                 // (a patch without a step, built before the checkpoint is read: nothing)
                 v[4*nf+2*(K+1)] = m->qini ? 1.0 : 0.0;
             },
             [&](const reefamr_block &B, int key, const double *v)
             {
                 if(v[4*nf+2*(K+1)]<0.5)
                 return;

                 lexer *q = glex(B.g);
                 nhflow_momentum_SI *m = gsi(B.g);
                 fdm_nhf *dd = gfd(B.g);
                 double *X[3] = {m->Qx,m->Tx,m->NQx}, *Y[3] = {m->Qy,m->Ty,m->NQy};
                 double s[4] = {0.0,0.0,0.0,0.0};

                 for(int k=0; k<K; ++k)
                 {
                 for(int e=0; e<3; ++e)
                 {
                 const int o = e*K+k;
                 X[e][cidx(q,B.ic-1,B.jc,k)] = v[o];
                 X[e][cidx(q,B.ic,B.jc,k)] = v[nf+o];
                     if(sy==1)
                     {
                     Y[e][cidx(q,B.ic,B.jc-1,k)] = v[2*nf+o];
                     Y[e][cidx(q,B.ic,B.jc,k)] = v[3*nf+o];
                     }
                 }
                 for(int f=0; f<4; ++f)
                 s[f] += q->DZN[k+marge]*v[f*nf+k];
                 }

                 m->qx(B.ic-1,B.jc) = s[0];
                 m->qx(B.ic,B.jc) = s[1];
                 if(sy==1)
                 {
                 m->qy(B.ic,B.jc-1) = s[2];
                 m->qy(B.ic,B.jc) = s[3];
                 }

                 if(!std::isnan(v[4*nf+K+1]))
                 for(int k=0; k<=K; ++k)
                 {
                 dd->omegaF[fidx(q,B.ic,B.jc,k)] = v[4*nf+k];
                 m->nOmP[fidx(q,B.ic,B.jc,k)] = v[4*nf+K+1+k];
                 }
             });
}

// The second-order time levels (tl2): the acceleration of the implicit part of the step before (accU .. accW, with A 510 11
// its vertical-advection part vaU .. vaW), hydrostatic or not. Before a regrid the covered cells take the mean of their
// children (cover), then a new patch the values of an old patch of its level or of the coarser grid, linear
int nhflow_amr::si_acc(int g, double **a)
{
    nhflow_momentum_SI *m = gsi(g);
    double *v[6] = {m->accU,m->accV,m->accW,m->vaU,m->vaV,m->vaW};
    int n = 0;
    for(double *x : v)
    if(x!=nullptr)
    a[n++] = x;
    return n;
}

bool nhflow_amr::si_regrids_acc()
{
    return p0->A534==1 && mom0!=nullptr && gsi(-1)->tl2 && gsi(-1)->qini;
}

void nhflow_amr::si_regrid_acc_cover(ghostcell *pgc)
{
    const int K = p0->knoz;
    double *A[6];
    const int na = si_acc(-1,A);

    for(int l=maxlev; l>=1; --l)
    block_up(l,na*K,7540+l,
             [&](reefamr_patch *q, int id, int kb, double *v)
             {
                 lexer *pp = q->pp;
                 const int nby = q->ny>>sy;
                 const int i0 = EXT+2*(kb/nby), j0 = EY+ychild(kb%nby);
                 double w[4] = {0.5,0.5,0.0,0.0};
                 if(sy==1)
                 w[0] = w[1] = w[2] = w[3] = 0.25;
                 if(pp->geo_curv==1)
                 cw4(pp,i0,j0,w);

                 double *a[6];
                 si_acc(id,a);
                 for(int e=0; e<na; ++e)
                 for(int k=0; k<K; ++k)
                 {
                 double r = w[0]*a[e][cidx(pp,i0,j0,k)] + w[1]*a[e][cidx(pp,i0+1,j0,k)];
                 if(sy==1)
                 r += w[2]*a[e][cidx(pp,i0,j0+1,k)] + w[3]*a[e][cidx(pp,i0+1,j0+1,k)];
                 v[e*K+k] = r;
                 }
             },
             [&](const reefamr_block &B, int key, const double *v)
             {
                 lexer *q = glex(B.g);
                 double *a[6];
                 si_acc(B.g,a);
                 for(int e=0; e<na; ++e)
                 for(int k=0; k<K; ++k)
                 a[e][cidx(q,B.ic,B.jc,k)] = v[e*K+k];
             });
}

void nhflow_amr::si_regrid_acc(ghostcell *pgc, int l, vector<reefamr_patch*> &oldP)
{
    const int K = p0->knoz;
    double *A[6];
    const int na = si_acc(-1,A);

    block_down_if(l,4*na*K,7550+l,[](reefamr_patch *q) { return q->fresh; },
                  [&](const reefamr_block &B, int key, double *v)
                  {
                      const int ic = B.ic, jc = B.jc;
                      lexer *q = glex(B.g);

                      auto ok = [&](int a, int b)
                      {
                          if(q->flagslice4[lij(q,a,b)]<=0 || q->wet[lij(q,a,b)]!=1)
                          return false;
                          if(B.g<0 && (a<0 || b<0 || a>=q->knox || b>=q->knoy))
                          return true;
                          return rsi_own(B.g,a,b);
                      };

                      const bool ex = ok(ic+1,jc) && ok(ic-1,jc);
                      const bool ey = sy==1 && ok(ic,jc+1) && ok(ic,jc-1);
                      double *s[6];
                      si_acc(B.g,s);

                      for(int a=0; a<2; ++a)
                      for(int b=0; b<=sy; ++b)
                      {
                          const double ox = a==0 ? -0.25 : 0.25, oy = b==0 ? -0.25 : 0.25;
                          for(int e=0; e<na; ++e)
                          for(int k=0; k<K; ++k)
                          {
                          double r = s[e][cidx(q,ic,jc,k)];
                          if(ex)
                          r += ox*0.5*(s[e][cidx(q,ic+1,jc,k)] - s[e][cidx(q,ic-1,jc,k)]);
                          if(ey)
                          r += oy*0.5*(s[e][cidx(q,ic,jc+1,k)] - s[e][cidx(q,ic,jc-1,k)]);
                          v[((2*a+b)*na+e)*K+k] = r;
                          }
                      }
                  },
                  [&](reefamr_patch *q, int id, int kb, const double *v)
                  {
                      if(!q->fresh)
                      return;
                      const int nby = q->ny>>sy;
                      const int i0 = EXT+2*(kb/nby), j0 = EY+ychild(kb%nby);
                      double *d[6];
                      si_acc(id,d);
                      for(int a=0; a<2; ++a)
                      for(int b=0; b<=sy; ++b)
                      for(int e=0; e<na; ++e)
                      for(int k=0; k<K; ++k)
                      d[e][cidx(q->pp,i0+a,j0+b,k)] = v[((2*a+b)*na+e)*K+k];
                  });

    old_run(l,na*K,7555+l,oldP,
            [&](reefamr_patch *o, int io, int jo, double *v)
            {
                nhflow_momentum_SI *m = static_cast<nhflow_momentum_SI*>(NP(o)->pmom);
                double *x[6] = {m->accU,m->accV,m->accW,m->vaU,m->vaV,m->vaW};
                int e = 0;
                for(double *y : x)
                if(y!=nullptr)
                {
                for(int k=0; k<K; ++k)
                v[e*K+k] = y[cidx(o->pp,io,jo,k)];
                ++e;
                }
            },
            [&](reefamr_patch *q, int id, int ii, int jj, const double *v)
            {
                double *d[6];
                si_acc(id,d);
                for(int e=0; e<na; ++e)
                for(int k=0; k<K; ++k)
                d[e][cidx(q->pp,ii,jj,k)] = v[e*K+k];
            });
}

void nhflow_amr::si_regrid_state(ghostcell *pgc, int l, vector<reefamr_patch*> &oldP)
{
    const int K = p0->knoz;
    const int nf = 3*K+1;                   // a face: Q, T, NQ of the layers, the change of the depth
    const int nc = 4*(K+1);                 // a cell: phi and its change, omega and its change (K+1 each; the last of phi: eta, WL)

    auto any = [](reefamr_patch *q) { return q->fresh; };

    // the arrays of the step before of the new patches and of the grids below them
    auto sized = [&](int g)
    {
        nhflow_momentum_SI *m = gsi(g);
        const size_t ns = m->nWLo.size();
        if(m->nEtaP.size()!=ns || m->nPhiP.size()!=m->nh_NC)
        {
        lexer *q = glex(g);
        m->nEtaP.assign(ns,0.0);
        m->nPhiP.assign(m->PHI,m->PHI+m->nh_NC);
        for(int ii=q->imin; ii<q->imin+q->imax; ++ii)
        for(int jj=q->jmin; jj<q->jmin+q->jmax; ++jj)
        m->nEtaP[lij(q,ii,jj)] = gfd(g)->eta(ii,jj);
        }
        if(std::isnan(m->nOmP[0]))
        m->nOmP.assign(gfd(g)->omegaF,gfd(g)->omegaF+m->nOmP.size());
    };

    si_fresh = true;
    si_hxd.resize(P.size());
    si_hyd.resize(P.size());

    sized(-1);
    for(size_t g=0; g<P.size(); ++g)
    if(P[g]->lev<l)
    sized(int(g));

    for(int id : lev[l])
    if(P[id]->fresh)
    {
        nhflow_momentum_SI *m = gsi(id);
        std::copy(gfd(id)->omegaF,gfd(id)->omegaF+m->nOmP.size(),m->nOmP.begin());
        sized(id);
        si_hxd[id].assign(m->nHxo.size(),0.0);
        si_hyd[id].assign(m->nHyo.size(),0.0);
    }

    // ---- from the coarser grid
    block_down_if(l,4*nc+4*2*nf,7570+l,any,
                  [&](const reefamr_block &B, int key, double *v)
                  {
                      const int ic = B.ic, jc = B.jc;
                      lexer *q = glex(B.g);
                      nhflow_momentum_SI *m = gsi(B.g);
                      fdm_nhf *dd = gfd(B.g);

                      // a neighbour whose values this grid holds (the halo of the native grid as well)
                      auto ok = [&](int a, int b)
                      {
                          if(q->flagslice4[lij(q,a,b)]<=0 || q->wet[lij(q,a,b)]!=1)
                          return false;
                          if(B.g<0 && (a<0 || b<0 || a>=q->knox || b>=q->knoy))
                          return true;
                          return rsi_own(B.g,a,b);
                      };
                      auto lim = [](double a, double b) { return a*b<=0.0 ? 0.0 : (fabs(a)<fabs(b) ? a : b); };

                      const bool ex = ok(ic+1,jc) && ok(ic-1,jc);
                      const bool ey = sy==1 && ok(ic,jc+1) && ok(ic,jc-1);

                      // the change of the water level over the step before
                      auto dwl = [&](int a, int b)
                      {
                          const double wo = m->nWLo[lij(q,a,b)];
                          return wo>0.0 ? dd->WL(a,b) - wo : 0.0;
                      };

                      for(int a=0; a<2; ++a)
                      for(int b=0; b<=sy; ++b)
                      {
                          double *c = v + (2*a+b)*nc;
                          const double ox = a==0 ? -0.25 : 0.25, oy = b==0 ? -0.25 : 0.25;

                          for(int k=0; k<K; ++k)
                          {
                          const double f = m->PHI[cidx(q,ic,jc,k)];
                          double r = f;
                          if(ex)
                          r += ox*0.5*(m->PHI[cidx(q,ic+1,jc,k)] - m->PHI[cidx(q,ic-1,jc,k)]);
                          if(ey)
                          r += oy*0.5*(m->PHI[cidx(q,ic,jc+1,k)] - m->PHI[cidx(q,ic,jc-1,k)]);
                          c[k] = r;
                          c[K+1+k] = f - m->nPhiP[cidx(q,ic,jc,k)];
                          }
                          c[K] = dd->eta(ic,jc) - m->nEtaP[lij(q,ic,jc)];
                          c[2*K+1] = dwl(ic,jc);

                          for(int k=0; k<=K; ++k)
                          {
                          c[2*(K+1)+k] = dd->omegaF[fidx(q,ic,jc,k)];
                          c[3*(K+1)+k] = dd->omegaF[fidx(q,ic,jc,k)] - m->nOmP[fidx(q,ic,jc,k)];
                          }
                      }

                      // the faces -x, +x, -y, +y, two halves each
                      const double *X[3] = {m->Qx,m->Tx,m->NQx}, *Y[3] = {m->Qy,m->Ty,m->NQy};
                      for(int s=0; s<4; ++s)
                      {
                          const bool xf = s<2;
                          const int fi = s==0 ? ic-1 : ic, fj = s==2 ? jc-1 : jc;
                          const bool sl = xf ? (ey && ok(fi,fj+1) && ok(fi,fj-1) && ok(fi+1,fj+1) && ok(fi+1,fj-1))
                                             : (ex && ok(fi+1,fj) && ok(fi-1,fj) && ok(fi+1,fj+1) && ok(fi-1,fj+1));

                          for(int h=0; h<2; ++h)
                          {
                              double *u = v + 4*nc + (2*s+h)*nf;
                              const double o = h==0 ? -0.25 : 0.25;
                              if(!xf && sy==0)
                              {
                              std::fill(u,u+nf,0.0);
                              continue;
                              }

                              for(int e=0; e<3; ++e)
                              for(int k=0; k<K; ++k)
                              {
                              const double *F = xf ? X[e] : Y[e];
                              const double f = F[cidx(q,fi,fj,k)];
                              u[e*K+k] = f;
                              if(sl)
                              u[e*K+k] += o*lim(0.5*(xf ? F[cidx(q,fi,fj+1,k)] - F[cidx(q,fi,fj-1,k)] : F[cidx(q,fi+1,fj,k)] - F[cidx(q,fi-1,fj,k)]),
                                                2.0*(xf ? F[cidx(q,fi,fj+1,k)] - F[cidx(q,fi,fj-1,k)] : F[cidx(q,fi+1,fj,k)] - F[cidx(q,fi-1,fj,k)]));
                              }

                              const int ri = fi + (xf ? 1 : 0), rj = fj + (xf ? 0 : 1);
                              u[3*K] = (ok(fi,fj) && ok(ri,rj)) ? 0.5*(dwl(fi,fj) + dwl(ri,rj)) : 0.0;
                          }
                      }
                  },
                  [&](reefamr_patch *q, int id, int kb, const double *v)
                  {
                      if(!q->fresh)
                      return;
                      lexer *pp = q->pp;
                      nhflow_momentum_SI *m = gsi(id);
                      fdm_nhf *dd = gfd(id);
                      const int nby = q->ny>>sy;
                      const int i0 = EXT+2*(kb/nby), j0 = EY+ychild(kb%nby);

                      for(int a=0; a<2; ++a)
                      for(int b=0; b<=sy; ++b)
                      {
                          const double *c = v + (2*a+b)*nc;
                          const int ii = i0+a, jj = j0+b;
                          for(int k=0; k<K; ++k)
                          {
                          m->PHI[cidx(pp,ii,jj,k)] = c[k];
                          m->nPhiP[cidx(pp,ii,jj,k)] = c[k] - c[K+1+k];
                          }
                          m->nEtaP[lij(pp,ii,jj)] = dd->eta(ii,jj) - c[K];
                          m->nWLo[lij(pp,ii,jj)] = MAX(dd->WL(ii,jj) - c[2*K+1],pp->A544);
                          for(int k=0; k<=K; ++k)
                          {
                          dd->omegaF[fidx(pp,ii,jj,k)] = c[2*(K+1)+k];
                          m->nOmP[fidx(pp,ii,jj,k)] = c[2*(K+1)+k] - c[3*(K+1)+k];
                          }
                      }

                      double *X[3] = {m->Qx,m->Tx,m->NQx}, *Y[3] = {m->Qy,m->Ty,m->NQy};
                      for(int s=0; s<4; ++s)
                      for(int h=0; h<2; ++h)
                      {
                          const bool xf = s<2;
                          if(xf ? (h>sy) : (sy==0))
                          continue;
                          const double *u = v + 4*nc + (2*s+h)*nf;
                          const int fi = s==0 ? i0-1 : (s==1 ? i0+1 : i0+h);
                          const int fj = xf ? j0+h : (s==2 ? j0-1 : j0+1);
                          for(int e=0; e<3; ++e)
                          for(int k=0; k<K; ++k)
                          (xf ? X[e] : Y[e])[cidx(pp,fi,fj,k)] = u[e*K+k];
                          (xf ? m->nHxo : m->nHyo)[lij(pp,fi,fj)] = -2.0;
                          (xf ? si_hxd : si_hyd)[id][lij(pp,fi,fj)] = u[3*K];
                      }
                  });

    // ---- from an old patch of the level; the cells it had
    std::vector<std::vector<char>> had(P.size());
    for(int id : lev[l])
    if(P[id]->fresh)
    had[id].assign((size_t)P[id]->pp->imax*P[id]->pp->jmax,0);

    const int nfo = 3*K+1;                  // ... the depth of the face in the step before
    old_run(l,nc+4*nfo,7580+l,oldP,
            [&](reefamr_patch *o, int io, int jo, double *v)
            {
                lexer *q = o->pp;
                fdm_nhf *dd = NP(o)->d;
                nhflow_momentum_SI *m = static_cast<nhflow_momentum_SI*>(NP(o)->pmom);
                const bool he = m->nEtaP.size()==m->nWLo.size();
                for(int k=0; k<K; ++k)
                {
                v[k] = m->PHI[cidx(q,io,jo,k)];
                v[K+1+k] = he ? m->nPhiP[cidx(q,io,jo,k)] : v[k];
                }
                v[K] = he ? m->nEtaP[lij(q,io,jo)] : dd->eta(io,jo);
                v[2*K+1] = m->nWLo[lij(q,io,jo)];
                const bool hw = !std::isnan(m->nOmP[0]);
                for(int k=0; k<=K; ++k)
                {
                v[2*(K+1)+k] = dd->omegaF[fidx(q,io,jo,k)];
                v[3*(K+1)+k] = hw ? m->nOmP[fidx(q,io,jo,k)] : v[2*(K+1)+k];
                }

                const double *X[3] = {m->Qx,m->Tx,m->NQx}, *Y[3] = {m->Qy,m->Ty,m->NQy};
                for(int s=0; s<4; ++s)
                {
                    const bool xf = s<2;
                    const int fi = s==0 ? io-1 : io, fj = s==2 ? jo-1 : jo;
                    double *u = v + nc + s*nfo;
                    for(int e=0; e<3; ++e)
                    for(int k=0; k<K; ++k)
                    u[e*K+k] = (xf ? X[e] : Y[e])[cidx(q,fi,fj,k)];
                    u[3*K] = (xf ? m->nHxo : m->nHyo)[lij(q,fi,fj)];
                }
            },
            [&](reefamr_patch *q, int id, int ii, int jj, const double *v)
            {
                lexer *pp = q->pp;
                fdm_nhf *dd = gfd(id);
                nhflow_momentum_SI *m = gsi(id);
                had[id][lij(pp,ii,jj)] = 1;
                for(int k=0; k<K; ++k)
                {
                m->PHI[cidx(pp,ii,jj,k)] = v[k];
                m->nPhiP[cidx(pp,ii,jj,k)] = v[K+1+k];
                }
                m->nEtaP[lij(pp,ii,jj)] = v[K];
                m->nWLo[lij(pp,ii,jj)] = v[2*K+1];
                for(int k=0; k<=K; ++k)
                {
                dd->omegaF[fidx(pp,ii,jj,k)] = v[2*(K+1)+k];
                m->nOmP[fidx(pp,ii,jj,k)] = v[3*(K+1)+k];
                }

                double *X[3] = {m->Qx,m->Tx,m->NQx}, *Y[3] = {m->Qy,m->Ty,m->NQy};
                for(int s=0; s<(sy==1 ? 4 : 2); ++s)
                {
                    const bool xf = s<2;
                    const int fi = s==0 ? ii-1 : ii, fj = s==2 ? jj-1 : jj;
                    const double *u = v + nc + s*nfo;
                    for(int e=0; e<3; ++e)
                    for(int k=0; k<K; ++k)
                    (xf ? X[e] : Y[e])[cidx(pp,fi,fj,k)] = u[e*K+k];
                    (xf ? m->nHxo : m->nHyo)[lij(pp,fi,fj)] = u[3*K];
                }
            });

    // ---- a face between two patches of the level has one value: that of the patch that held the state before. (With two, one
    // from the old fine faces and one from the coarse face, the volume changes.)  The cells around a patch: the change of the
    // water level and omega over the step before from the cell they stand for or from the coarse cell
    const int nr = 1+4*nfo;
    std::vector<std::vector<int>> rim(P.size());
    std::vector<std::vector<double>> rimv(P.size());
    fill_run(l,nr+K+3,7590+l,
             [&](const reefamr_fill &f, double *v)
             {
                 std::fill(v,v+nr+K+3,0.0);
                 if(f.kind!=0 && f.kind!=1)
                 return;

                 lexer *q = glex(f.g);
                 nhflow_momentum_SI *m = gsi(f.g);
                 const double wo = m->nWLo[lij(q,f.si,f.sj)];
                 v[nr] = 1.0;
                 v[nr+1] = wo>0.0 ? gfd(f.g)->WL(f.si,f.sj) - wo : 0.0;
                 for(int k=0; k<=K; ++k)
                 v[nr+2+k] = std::isnan(m->nOmP[0]) ? 0.0 : gfd(f.g)->omegaF[fidx(q,f.si,f.sj,k)] - m->nOmP[fidx(q,f.si,f.sj,k)];

                 if(f.kind!=0 || f.g<0 || P[f.g]->lev!=l)
                 return;

                 v[0] = (!P[f.g]->fresh || had[f.g][lij(q,f.si,f.sj)]) ? 1.0 : 0.0;
                 const double *X[3] = {m->Qx,m->Tx,m->NQx}, *Y[3] = {m->Qy,m->Ty,m->NQy};
                 for(int s=0; s<4; ++s)
                 {
                     const bool xf = s<2;
                     const int fi = s==0 ? f.si-1 : f.si, fj = s==2 ? f.sj-1 : f.sj;
                     double *u = v + 1 + s*nfo;
                     for(int e=0; e<3; ++e)
                     for(int k=0; k<K; ++k)
                     u[e*K+k] = (xf ? X[e] : Y[e])[cidx(q,fi,fj,k)];
                     u[3*K] = (xf ? m->nHxo : m->nHyo)[lij(q,fi,fj)];
                 }
             },
             [&](reefamr_patch *q, int id, const reefamr_fill &f, const double *w)
             {
                 // (also of a patch that stays: a cell may stand for a new one now; the same for any number of ranks)
                 if(w[nr]>0.5)
                 {
                 rim[id].push_back(f.di);
                 rim[id].push_back(f.dj);
                 rimv[id].insert(rimv[id].end(),w+nr+1,w+nr+K+3);
                 }

                 if(!q->fresh || w[0]<0.5)
                 return;

                 lexer *pp = q->pp;
                 nhflow_momentum_SI *m = gsi(id);

                 double *X[3] = {m->Qx,m->Tx,m->NQx}, *Y[3] = {m->Qy,m->Ty,m->NQy};
                 const int di[4] = {-1,1,0,0}, dj[4] = {0,0,-1,1};
                 for(int s=0; s<4; ++s)
                 {
                     const bool xf = s<2;
                     const int a = f.di+di[s], b = f.dj+dj[s];
                     if(a<EXT || a>=EXT+q->nx || b<EY || b>=EY+q->ny || had[id][lij(pp,a,b)])
                     continue;
                     const int fi = s==0 ? f.di-1 : f.di, fj = s==2 ? f.dj-1 : f.dj;
                     const double *u = w + 1 + s*nfo;
                     for(int e=0; e<3; ++e)
                     for(int k=0; k<K; ++k)
                     (xf ? X[e] : Y[e])[cidx(pp,fi,fj,k)] = u[e*K+k];
                     (xf ? m->nHxo : m->nHyo)[lij(pp,fi,fj)] = u[3*K];
                 }
             });

    // ---- the faces inside the coarse cells, the layer sums, the level of the next step
    for(int id : lev[l])
    if(P[id]->fresh)
    {
        reefamr_patch *q = P[id];
        lexer *pp = q->pp;
        nhflow_momentum_SI *m = gsi(id);
        fdm_nhf *dd = gfd(id);
        const bool cv = pp->geo_curv==1;

        // (fluxes through the faces; with one cell in y the mean)
        auto lx = [&](int a, int b) { return cv ? pp->LEN1[lij(pp,a,b)] : pp->DYN[b+marge]; };
        auto ly = [&](int a, int b) { return cv ? pp->LEN2[lij(pp,a,b)] : pp->DXN[a+marge]; };

        double *X[3] = {m->Qx,m->Tx,m->NQx}, *Y[3] = {m->Qy,m->Ty,m->NQy};

        for(int i0=EXT; i0<EXT+q->nx; i0+=2)
        for(int j0=EY; j0<EY+q->ny; j0+=(sy==1 ? 2 : 1))
        {
            if(had[id][lij(pp,i0,j0)])
            continue;

            for(int e=0; e<3; ++e)
            for(int k=0; k<K; ++k)
            {
                double *x = X[e], *y = Y[e];

                if(sy==0)
                {
                x[cidx(pp,i0,j0,k)] = 0.5*(x[cidx(pp,i0-1,j0,k)] + x[cidx(pp,i0+1,j0,k)]);
                continue;
                }

                auto FX = [&](int a, int b) { return x[cidx(pp,a,b,k)]*lx(a,b); };
                auto FY = [&](int a, int b) { return y[cidx(pp,a,b,k)]*ly(a,b); };
                const double cx = 0.25*(FY(i0+1,j0+1) - FY(i0,j0+1) - FY(i0+1,j0-1) + FY(i0,j0-1));
                const double cy = 0.25*(FX(i0+1,j0+1) - FX(i0-1,j0+1) - FX(i0+1,j0) + FX(i0-1,j0));
                for(int b=0; b<2; ++b)
                x[cidx(pp,i0,j0+b,k)] = (0.5*(FX(i0-1,j0+b) + FX(i0+1,j0+b)) + cx)/lx(i0,j0+b);
                for(int a=0; a<2; ++a)
                y[cidx(pp,i0+a,j0,k)] = (0.5*(FY(i0+a,j0-1) + FY(i0+a,j0+1)) + cy)/ly(i0+a,j0);
            }

            for(int b=0; b<=sy; ++b)
            {
            m->nHxo[lij(pp,i0,j0+b)] = -2.0;
            si_hxd[id][lij(pp,i0,j0+b)] = 0.5*(si_hxd[id][lij(pp,i0-1,j0+b)] + si_hxd[id][lij(pp,i0+1,j0+b)]);
            }
            if(sy==1)
            for(int a=0; a<2; ++a)
            {
            m->nHyo[lij(pp,i0+a,j0)] = -2.0;
            si_hyd[id][lij(pp,i0+a,j0)] = 0.5*(si_hyd[id][lij(pp,i0+a,j0-1)] + si_hyd[id][lij(pp,i0+a,j0+1)]);
            }
        }

        for(int ii=EXT-1; ii<EXT+q->nx; ++ii)
        for(int jj=EY-sy; jj<EY+q->ny; ++jj)
        {
            double a = 0.0, b = 0.0;
            for(int k=0; k<K; ++k)
            {
            a += pp->DZN[k+marge]*m->Qx[cidx(pp,ii,jj,k)];
            b += pp->DZN[k+marge]*m->Qy[cidx(pp,ii,jj,k)];
            }
            m->qx(ii,jj) = a;
            m->qy(ii,jj) = b;
        }

        for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
        for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
        m->WLk(ii,jj) = dd->WL(ii,jj);

        // (phi of the step before in the layout of the solver: the device starts from it)
        // (and the fourth-order part of the phi face terms extrapolates with it)
        m->lset(pp,m->PHIo,m->nPhiP.data());
        m->ho_phi = true;

        m->qini = true;
    }

    // (the water level and omega around the patches as at the start of a step)
    si_fillF(pgc);

    for(int id : lev[l])
    for(size_t e=0; e<rim[id].size(); e+=2)
    {
        lexer *pp = P[id]->pp;
        nhflow_momentum_SI *m = gsi(id);
        if(std::isnan(m->nOmP[0]))
        continue;
        const int a = rim[id][e], b = rim[id][e+1];
        const double *u = &rimv[id][e/2*(K+2)];
        m->nWLo[lij(pp,a,b)] = MAX(gfd(id)->WL(a,b) - u[0],pp->A544);
        for(int k=0; k<=K; ++k)
        m->nOmP[fidx(pp,a,b,k)] = gfd(id)->omegaF[fidx(pp,a,b,k)] - u[1+k];
    }
}

// PHI of the covered columns: the mean of their children (with their areas), finest level first
void nhflow_amr::si_nh_restrict()
{
    const int K = p0->knoz;

    for(int l=maxlev; l>=1; --l)
    block_up(l,K,7690+l,
             [&](reefamr_patch *q, int id, int kb, double *v)
             {
                 lexer *pp = q->pp;
                 const double *f = gsi(id)->PHI;
                 const int nby = q->ny>>sy;
                 const int i0 = EXT+2*(kb/nby), j0 = EY+ychild(kb%nby);
                 double w[4] = {0.5,0.5,0.0,0.0};
                 if(sy==1)
                 w[0] = w[1] = w[2] = w[3] = 0.25;
                 if(pp->geo_curv==1)
                 cw4(pp,i0,j0,w);

                 for(int k=0; k<K; ++k)
                 {
                 v[k] = w[0]*f[cidx(pp,i0,j0,k)] + w[1]*f[cidx(pp,i0+1,j0,k)];
                 if(sy==1)
                 v[k] += w[2]*f[cidx(pp,i0,j0+1,k)] + w[3]*f[cidx(pp,i0+1,j0+1,k)];
                 }
             },
             [&](const reefamr_block &B, int key, const double *v)
             {
                 double *f = gsi(B.g)->PHI;
                 for(int k=0; k<K; ++k)
                 f[cidx(glex(B.g),B.ic,B.jc,k)] = v[k];
             });
}

// etaI and PHI of level l-1 (own and covered columns set) interpolated to the children on level l, added to the columns
// vec(g,i,j) of a composite vector
void nhflow_amr::si_nh_prolong(int l, const std::function<double*(int g, int ii, int jj)> &vec)
{
    const int K = p0->knoz, nv = K+1;

    // the cells around the grids of the coarser levels
    xslice(1,7680,[&](int g, int k) -> slice* { return &gsi(g)->etaI; });

    for(int m=1; m<l; ++m)
    fill_run(m,1,7700+m,
             [&](const reefamr_fill &f, double *v)
             {
                 v[0] = f.kind==0 ? gsi(f.g)->etaI(f.si,f.sj)
                      : (f.kind==1 ? rsi_interp(f.g,gsi(f.g)->etaI,f.si,f.sj,f.ox,f.oy) : 0.0);
             },
             [&](reefamr_patch *c, int id, const reefamr_fill &f, const double *w) { gsi(id)->etaI(f.di,f.dj) = w[0]; });

    si_fill3(sipgc,1,7690,[&](int g, int c) -> double* { return gsi(g)->PHI; });

    block_down(l,4*nv,7710+l,
               [&](const reefamr_block &B, int key, double *w)
               {
                   lexer *q = glex(B.g);
                   for(int a=0;a<2;++a)
                   for(int e=0;e<=sy;++e)
                   {
                       const int ox = a==0 ? -1 : 1, oy = (sy==0) ? 0 : (e==0 ? -1 : 1);
                       double *v = w + (2*a+e)*nv;
                       double w1[25];
                       v[0] = rsi_interp(B.g,gsi(B.g)->etaI,B.ic,B.jc,ox,oy);
                       pweights(q,B.ic,B.jc,ox,oy,w1,1);
                       for(int k=0; k<K; ++k)
                       v[1+k] = pq3w(gsi(B.g)->PHI,q,B.ic,B.jc,k,true,w1);
                   }
               },
               [&](reefamr_patch *q, int id, int kb, const double *w)
               {
                   const int nby = q->ny>>sy;
                   for(int a=0;a<2;++a)
                   for(int e=0;e<=sy;++e)
                   {
                       double *v = vec(id,EXT+2*(kb/nby)+a,EY+ychild(kb%nby)+e);
                       if(v==nullptr)
                       continue;
                       const bool act = gsi(id)->nAct[lij(q->pp,EXT+2*(kb/nby)+a,EY+ychild(kb%nby)+e)]!=0;
                       for(int t=0; t<nv; ++t)
                       v[t] += (t==0 || act) ? w[(2*a+e)*nv+t] : 0.0;
                   }
               });
}

// the product of the coupled system next to the patches (etaI, PHI: the vector with the cells around the grids): a coarse
// face takes the mean discharge of its fine faces, the rows of the leaf columns on both sides change with it
void nhflow_amr::si_nh_match(const std::function<double*(int g, int ii, int jj)> &row)
{
    const int K = p0->knoz;
    std::vector<double> f(K);
    rsm_begin(K);

    for(int g : rsi_grids())
    {
        if(g<0 || P[g]->lev<1)
        continue;

        for(int side=0; side<4; ++side)
        for(int r=0; r<rsm_count(g,side); ++r)
        {
            int dir,fi,fj;
            rsm_face(g,side,r,dir,fi,fj);
            gsi(g)->nh_flux_lin(glex(g),dir,fi,fj,rsm_slot(g,side,r));
        }
    }

    for(int l=maxlev; l>=1; --l)
    rsm_send(l,8760);

    for(int g : rsi_grids())
    {
        nhflow_momentum_SI *m = gsi(g);
        lexer *q = glex(g);
        std::vector<int> col;
        std::vector<long> set;

        rsm_take(g,[&](int dir, int fi, int fj, const double *v, int sgn)
        {
            if(m->mCx.empty())
            {
            m->mCx.assign(m->lN,0.0);
            m->mCy.assign(m->lN,0.0);
            }

            m->nh_flux_lin(q,dir,fi,fj,f.data());
            std::vector<double> &C = dir==1 ? m->mCx : m->mCy;
            for(int k=0; k<K; ++k)
            {
            const int n = cidx(q,fi,fj,k);
            C[n] = sgn*v[k] - f[k];
            }

            set.push_back(dir==1 ? cidx(q,fi,fj,0) : -1-long(cidx(q,fi,fj,0)));
            col.push_back(fi);
            col.push_back(fj);
            col.push_back(fi + (dir==1 ? 1 : 0));
            col.push_back(fj + (dir==1 ? 0 : 1));
        });

        // every column once
        std::vector<std::pair<int,int>> cc;
        for(size_t n=0; n<col.size(); n+=2)
        cc.push_back(std::pair<int,int>(col[n],col[n+1]));
        std::sort(cc.begin(),cc.end());
        cc.erase(std::unique(cc.begin(),cc.end()),cc.end());

        for(const std::pair<int,int> &c : cc)
        if(double *r = row(g,c.first,c.second))
        m->nh_flux_row(q,c.first,c.second,r);

        for(long n : set)
        for(int k=0; k<K; ++k)
        (n>=0 ? m->mCx[n+k] : m->mCy[-1-n+k]) = 0.0;
    }
}

void nhflow_amr::si_nh_solve(lexer *p, ghostcell *pgc)
{
    const double t0 = pgc->timer();
    const int K = p0->knoz, B = K+1;
    const bool yd = (p0->j_dir==1);

    // ---- the grids, their own columns and their place in the composite vectors
    std::vector<nhmb_grid> G;
    size_t ntot = 0;

    // with patches (G 1): all grids, the rows of their leaf columns; the grids of a level in the order of si_all
    const bool lv = si_lv;

    if(lv && (rsi_layout!=regrids || rsi_ix.size()!=P.size()+1))
    rsi_setup();

    si_all(pgc,[&](int g, lexer *q, fdm_nhf *dd, nhflow_momentum_SI *m, nhflow_stage_obj &S)
    {
        nhmb_grid c;
        c.lev = g<0 ? 0 : P[g]->lev;
        c.g = g; c.q = q; c.d = dd; c.m = m;
        c.nx = q->knox; c.ny = q->knoy;
        c.own.assign((size_t)c.nx*c.ny,0);
        c.cov.assign((size_t)c.nx*c.ny,0);

        for(int ii=0; ii<c.nx; ++ii)
        for(int jj=0; jj<c.ny; ++jj)
        {
            const size_t qc = (size_t)(ii-q->imin)*q->jmax + (jj-q->jmin);
            if(q->flagslice4[qc]>0)
            {
                c.cix.push_back(ii);
                c.ciy.push_back(jj);
                if(rsi_own(g,ii,jj))
                (!lv || rsi_leaf(g,ii,jj) ? c.own : c.cov)[(size_t)ii*c.ny + jj] = 1;
            }
        }

        c.N = (int)c.cix.size();
        c.xr.assign((size_t)c.N*B,0.0);
        c.F0.assign((size_t)c.N*B,0.0);
        c.y.assign((size_t)c.N*B,0.0);

        m->nh_mb_begin(q,dd,pgc);

        // a grid without a non-hydrostatic own column (nAct of nh_prepare): eta alone; the native grid over its ranks
        int act = 0;
        for(int n=0; n<c.N; ++n)
        {
            const int ii = c.cix[n], jj = c.ciy[n];
            if(c.own[(size_t)ii*c.ny + jj] && m->nAct[(size_t)(ii-q->imin)*q->jmax + (jj-q->jmin)])
            act = 1;
        }
        if(g<0)
        MPI_Allreduce(MPI_IN_PLACE,&act,1,MPI_INT,MPI_MAX,pgc->mpi_comm);

        c.h = NHH && act==0 && !lv;
        c.Bg = c.h ? 1 : B;
        c.off = ntot;
        c.n = (size_t)c.nx*c.ny*c.Bg;
        ntot += c.n;

        G.push_back(std::move(c));
    });

    // the grids in the order of si_all (the native grid first, then the blocks of this rank, the patches by level)
    auto each = [&](const std::function<void(nhmb_grid&)> &f)
    {
        size_t ig = 0;
        si_all(pgc,[&](int g, lexer *q, fdm_nhf *dd, nhflow_momentum_SI *m, nhflow_stage_obj &S)
        {
            f(G[ig++]);
        });
    };

    // the explicit part of the phi face terms (fourth order), with the extrapolated phi around the grids
    if(gsi(-1)->ho)
    {
    si_fill3(pgc,1,7750,[&](int g, int c) -> double* { return gsi(g)->hoPS.data(); });
    each([&](nhmb_grid &c){ c.m->ho_phi_corr(c.q,c.d,pgc); });
    }

    std::vector<int> gix(P.size()+1,-1);
    for(size_t n=0; n<G.size(); ++n)
    gix[G[n].g+1] = int(n);

    // the cells around the grids: etaI and PHI from the cells they stand for
    // (patches: the covered columns are the mean of their children, the columns around a patch interpolated)
    auto fill_eta = [&]()
    {
        if(lv)
        rsi_fill(7680,[&](int g) -> slice& { return gsi(g)->etaI; });

        else
        xslice(1,7680,[&](int g, int k) -> slice* { return &gsi(g)->etaI; });
    };

    auto fill = [&]()
    {
        fill_eta();
        if(lv)
        si_nh_restrict();
        si_fill3(pgc,1,7690,[&](int g, int c) -> double* { return gsi(g)->PHI; });

        // a hydrostatic column has no phi (nh_faces relies on it, the product takes none of it): also one around a patch,
        // interpolated from non-hydrostatic ones further on. With it the rows of the state and the product differed in the
        // columns next to the patch, and the solution of the system did not satisfy the rows (shallow water at the edge of a
        // patch, 12 mm in the constraint rows; the levels there 0.2 mm off)
        if(lv)
        each([&](nhmb_grid &c)
        {
            nhflow_momentum_SI *m = c.m;
            for(int n=0; n<c.N; ++n)
            {
                const int ii = c.cix[n], jj = c.ciy[n];
                const size_t qb = (size_t)ii*c.ny + jj;
                if(!c.own[qb] && !c.cov[qb] && !m->nAct[(size_t)(ii-c.q->imin)*c.q->jmax + (jj-c.q->jmin)])
                for(int k=0; k<K; ++k)
                m->PHI[m->lso + ii*m->lsi + jj*m->lsj + k] = 0.0;
            }
        });
    };

    // the residual F(x) of every grid with the cells around it filled (x in SLICELOOP4 order, c.xr)
    auto residual = [&](bool zero, bool rows, bool useF0)
    {
        each([&](nhmb_grid &c){ c.m->nh_load(c.q,pgc,c.xr); });
        fill();

        // (rsi_fill sets the cells behind the open boundaries as well)
        if(lv)
        rsi_bound();

        each([&](nhmb_grid &c){ c.m->nh_eval(c.q,c.d,pgc,c.xr,useF0 ? c.F0 : c.y,zero,rows && !lv); });

        // the coarse faces next to the patches carry the discharge of the fine ones
        if(rows && lv)
        {
        si_match_layers();
        each([&](nhmb_grid &c){ c.m->nh_rows(c.q,c.d,pgc,c.xr,useF0 ? c.F0 : c.y); });
        }
    };

    // vf = v with the columns around the grids from the columns they stand for: the own values of all grids into etaI
    // and PHI (as numbers, B per column), the fill, the filled values into vf
    auto fillbox = [&](const double *v, std::vector<double> &vf)
    {
        each([&](nhmb_grid &c)
        {
            nhflow_momentum_SI *m = c.m;
            for(int n=0; n<c.N; ++n)
            {
                const int ii = c.cix[n], jj = c.ciy[n];
                if(!c.own[(size_t)ii*c.ny + jj])
                continue;
                const double *vc = v + c.off + ((size_t)ii*c.ny + jj)*c.Bg;
                m->etaI(ii,jj) = vc[0];
                for(int k=0; k<K; ++k)
                m->PHI[m->lso + ii*m->lsi + jj*m->lsj + k] = c.h ? 0.0 : vc[1+k];
            }
        });

        fill();

        vf.assign(v,v+ntot);

        each([&](nhmb_grid &c)
        {
            nhflow_momentum_SI *m = c.m;
            for(int n=0; n<c.N; ++n)
            {
                const int ii = c.cix[n], jj = c.ciy[n];
                if(c.own[(size_t)ii*c.ny + jj])
                continue;
                double *vc = vf.data() + c.off + ((size_t)ii*c.ny + jj)*c.Bg;
                vc[0] = m->etaI(ii,jj);
                if(!c.h)
                for(int k=0; k<K; ++k)
                vc[1+k] = m->PHI[m->lso + ii*m->lsi + jj*m->lsj + k];
            }
        });
    };

    auto zero_other = [&](nhmb_grid &c, double *v, bool cov=false)
    {
        for(int ii=0; ii<c.nx; ++ii)
        for(int jj=0; jj<c.ny; ++jj)
        if(!c.own[(size_t)ii*c.ny + jj] && !(cov && c.cov[(size_t)ii*c.ny + jj]))
        for(int t=0; t<c.Bg; ++t)
        v[c.off + ((size_t)ii*c.ny + jj)*c.Bg + t] = 0.0;
    };

    // y = A x on the own rows: the columns around the grids filled, the product of every grid (the native grid over
    // its ranks)
    std::vector<double> xf, rf;
    auto matvec = [&](const double *x, double *y)
    {
        fillbox(x,xf);

        each([&](nhmb_grid &c)
        {
            if(c.h)
            c.m->nh_mb_matvec_h(c.q,xf.data()+c.off,y+c.off);
            else
            c.m->nhmg->matvec(xf.data()+c.off,y+c.off);
            zero_other(c,y);
        });

        if(lv)
        si_nh_match([&](int g, int ii, int jj) -> double*
        {
            nhmb_grid &c = G[gix[g+1]];
            const size_t qb = (size_t)ii*c.ny + jj;
            return (ii>=0 && ii<c.nx && jj>=0 && jj<c.ny && c.own[qb]) ? y + c.off + qb*B : nullptr;
        });
    };

    // restricted additive Schwarz with overlap over the grids of a level, one cycle of every grid on its own and overlap rows
    // with the residual rf (the overlap from the grids that hold those columns), z kept on the own columns (and the covered
    // ones, which have a row in the matrix of the preconditioner)
    auto cycle = [&](int l, double *z)
    {
        each([&](nhmb_grid &c)
        {
            if(c.lev!=l)
            return;

            const int Bg = c.Bg;
            if(c.sub)
            {
                const size_t ns = (size_t)c.box[2]*c.box[3]*Bg;
                c.rs.resize(ns);
                c.zs.resize(ns);
                for(int a=0; a<c.box[2]; ++a)
                for(int e=0; e<c.box[3]; ++e)
                for(int t=0; t<Bg; ++t)
                c.rs[((size_t)a*c.box[3] + e)*Bg + t] = rf[c.off + ((size_t)(a+c.box[0])*c.ny + e+c.box[1])*Bg + t];

                (c.h ? c.m->nhmhs : c.m->nhmgs)->vcycle(c.rs.data(),c.zs.data());

                std::fill(z+c.off,z+c.off+c.n,0.0);
                for(int a=0; a<c.box[2]; ++a)
                for(int e=0; e<c.box[3]; ++e)
                for(int t=0; t<Bg; ++t)
                z[c.off + ((size_t)(a+c.box[0])*c.ny + e+c.box[1])*Bg + t] = c.zs[((size_t)a*c.box[3] + e)*Bg + t];
            }

            else
            (c.h ? c.m->nhmh : c.m->nhmg)->vcycle(rf.data()+c.off,z+c.off);

            zero_other(c,z,true);
        });
    };

    // v on the patches of level l += v of level l-1 interpolated (own and covered columns)
    auto prolong = [&](std::vector<double> &v, int l)
    {
        each([&](nhmb_grid &c)
        {
            nhflow_momentum_SI *m = c.m;
            for(int n=0; n<c.N; ++n)
            {
                const int ii = c.cix[n], jj = c.ciy[n];
                const size_t qb = (size_t)ii*c.ny + jj;
                const bool in = c.lev<l && (c.own[qb] || c.cov[qb]);
                const double *vc = v.data() + c.off + qb*B;
                m->etaI(ii,jj) = in ? vc[0] : 0.0;
                for(int k=0; k<K; ++k)
                m->PHI[m->lso + ii*m->lsi + jj*m->lsj + k] = in ? vc[1+k] : 0.0;
            }
        });

        si_nh_prolong(l,[&](int g, int ii, int jj) -> double*
        {
            nhmb_grid &c = G[gix[g+1]];
            const size_t qb = (size_t)ii*c.ny + jj;
            return (c.own[qb] || c.cov[qb]) ? v.data() + c.off + qb*B : nullptr;
        });
    };

    // z = M^-1 r.  Without patches one Schwarz cycle of the level-0 grids; with patches a sweep over the levels (FAC): the
    // cycle of level 0 with the covered rows (the mean of the residual of their children), interpolated to the patches,
    // then level by level the cycle of the patches with the residual of the composite system
    std::vector<double> zz, zw, zd;
    auto vcycle = [&](const double *r, double *z)
    {
        fillbox(r,rf);

        if(!lv)
        {
        cycle(0,z);
        return;
        }

        zz.assign(ntot,0.0);
        zw.assign(ntot,0.0);
        cycle(0,zz.data());

        for(int l=1; l<=maxlev; ++l)
        prolong(zz,l);

        for(int l=1; l<=maxlev; ++l)
        {
            // (the residual of the coarser columns too: the overlap of the patches takes it; 6 iterations, 10 without)
            matvec(zz.data(),zw.data());
            for(size_t q=0; q<ntot; ++q)
            zw[q] = r[q] - zw[q];
            each([&](nhmb_grid &c){ zero_other(c,zw.data()); });

            fillbox(zw.data(),rf);
            zd.assign(ntot,0.0);
            cycle(l,zd.data());

            for(int m=l+1; m<=maxlev; ++m)
            prolong(zd,m);

            for(size_t q=0; q<ntot; ++q)
            zz[q] += zd[q];
        }

        each([&](nhmb_grid &c){ zero_other(c,zz.data()); });
        std::copy(zz.begin(),zz.end(),z);
    };

    auto gsum = [&](double s) { MPI_Allreduce(MPI_IN_PLACE,&s,1,MPI_DOUBLE,MPI_SUM,pgc->mpi_comm); return s; };
    auto gmax = [&](double *v, int nv) { MPI_Allreduce(MPI_IN_PLACE,v,nv,MPI_DOUBLE,MPI_MAX,pgc->mpi_comm); };

    // ---- FGMRES(30) (as nh_solve_mg), max-norm stopping test relative to the starting residual of the step
    std::vector<double> b(ntot,0.0), x(ntot,0.0), wv(ntot,0.0);
    const int mres = 30, maxit = 300;
    int itall = 0;
    double r0max = 0.0, rmax = 0.0, tolmax = 0.0;

    auto fgmres = [&]() -> int
    {
        const size_t n = ntot;
        const double tol = p->A506;
        std::vector<std::vector<double>> V(mres+1), Z(mres);
        std::vector<double> H((mres+1)*mres,0.0), cs(mres,0.0), sn(mres,0.0), gg(mres+1,0.0), hv(mres+2);
        int it = 0, cyc = 0;

        auto dot = [&](const std::vector<double> &u, const std::vector<double> &v)
        {
            double s = 0.0;
            for(size_t q=0; q<n; ++q)
            s += u[q]*v[q];
            return gsum(s);
        };

        V[0].assign(n,0.0);

        while(true)
        {
            matvec(x.data(),wv.data());

            double mx[3] = {0.0, 0.0, 0.0};
            for(size_t q=0; q<n; ++q)
            {
            V[0][q] = b[q] - wv[q];
            mx[0] = MAX(mx[0],fabs(V[0][q]));
            mx[1] = MAX(mx[1],fabs(b[q]));
            mx[2] = MAX(mx[2],fabs(wv[q]));
            }
            gmax(mx,3);
            rmax = mx[0];
            const double beta = sqrt(dot(V[0],V[0]));

            if(cyc==0)
            {
            r0max = rmax;
            tolmax = MAX(tol*r0max,1.0e-12*MAX(mx[1],mx[2]));
            }

            if(rmax<=tolmax || it>=maxit || beta<=0.0)
            break;

            ++cyc;
            const double target = 0.9*beta*tolmax/rmax;

            for(size_t q=0; q<n; ++q)
            V[0][q] /= beta;

            std::fill(gg.begin(),gg.end(),0.0);
            gg[0] = beta;

            int jj=0;
            for(; jj<mres && it<maxit; ++jj, ++it)
            {
                Z[jj].assign(n,0.0);
                V[jj+1].assign(n,0.0);
                vcycle(V[jj].data(),Z[jj].data());
                matvec(Z[jj].data(),V[jj+1].data());

                std::vector<double> &wj = V[jj+1];
                double h1 = 0.0;

                for(int pass=0; pass<2; ++pass)
                {
                    std::fill(hv.begin(),hv.begin()+jj+2,0.0);
                    for(size_t q=0; q<n; ++q)
                    {
                    const double wq = wj[q];
                    for(int l=0; l<=jj; ++l)
                    hv[l] += wq*V[l][q];
                    hv[jj+1] += wq*wq;
                    }
                    MPI_Allreduce(MPI_IN_PLACE,hv.data(),jj+2,MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);

                    double nn = 0.0;
                    for(size_t q=0; q<n; ++q)
                    {
                    double s = wj[q];
                    for(int l=0; l<=jj; ++l)
                    s -= hv[l]*V[l][q];
                    wj[q] = s;
                    nn += s*s;
                    }
                    nn = gsum(nn);

                    for(int l=0; l<=jj; ++l)
                    H[l*mres+jj] = (pass==0 ? 0.0 : H[l*mres+jj]) + hv[l];

                    h1 = sqrt(MAX(nn,0.0));
                    if(h1*h1 > 0.5*hv[jj+1])
                    break;
                }

                H[(jj+1)*mres+jj] = h1;
                if(h1>0.0)
                for(size_t q=0; q<n; ++q)
                V[jj+1][q] /= h1;

                for(int l=0; l<jj; ++l)
                {
                const double tt = cs[l]*H[l*mres+jj] + sn[l]*H[(l+1)*mres+jj];
                H[(l+1)*mres+jj] = -sn[l]*H[l*mres+jj] + cs[l]*H[(l+1)*mres+jj];
                H[l*mres+jj] = tt;
                }

                const double a0 = H[jj*mres+jj], a1 = H[(jj+1)*mres+jj];
                const double rr = sqrt(a0*a0 + a1*a1);
                cs[jj] = rr>0.0 ? a0/rr : 1.0;
                sn[jj] = rr>0.0 ? a1/rr : 0.0;
                H[jj*mres+jj] = rr;
                H[(jj+1)*mres+jj] = 0.0;
                gg[jj+1] = -sn[jj]*gg[jj];
                gg[jj]   =  cs[jj]*gg[jj];

                if(fabs(gg[jj+1])<=target)
                {
                ++jj; ++it;
                break;
                }
            }

            std::vector<double> yk(jj,0.0);
            for(int l=jj-1; l>=0; --l)
            {
            double s = gg[l];
            for(int q=l+1; q<jj; ++q)
            s -= H[l*mres+q]*yk[q];
            yk[l] = s/H[l*mres+l];
            }

            for(size_t q=0; q<n; ++q)
            {
            double s = 0.0;
            for(int l=0; l<jj; ++l)
            s += yk[l]*Z[l][q];
            x[q] += s;
            }
        }

        return it;
    };

    // ---- wetting and drying: the pattern of the mass rows over all grids, from all wet
    const int itwd = p->A537==1 ? 20 : 1;
    const double rs = 0.5*p->dt*p->dt;
    int wdit = 0;
    bool guess = true, allhyd = false;      // from the guess of the step; the whole step hydrostatic (as nh_solve)

    std::vector<std::vector<char>> swg;     // the columns that still switch after three passes, per grid

    for(int itw=0; itw<itwd; ++itw)
    {
        ++wdit;

        // hydrostatic next to the columns that are dry in the pattern of this pass (as nh_solve; the first pass: all wet)
        // the pattern of the columns around the grids is that of the columns they stand for: a column that falls dry next to
        // the face of two blocks makes its neighbours hydrostatic on both sides, the discharge of the face is one
        if(itw>0)
        {
            // the groups of dry columns whose open faces lead only to each other (nh_islands)
            std::vector<std::vector<char>> pw(G.size());
            std::vector<nhflow_momentum_SI*> gm;
            for(size_t n=0; n<G.size(); ++n)
            {
                pw[n].assign((size_t)G[n].q->imax*G[n].q->jmax,1);
                gm.push_back(G[n].m);
                for(int c=0; c<G[n].N; ++c)
                if(G[n].own[(size_t)G[n].cix[c]*G[n].ny + G[n].ciy[c]])
                {
                const size_t qc = (size_t)(G[n].cix[c]-G[n].q->imin)*G[n].q->jmax + (G[n].ciy[c]-G[n].q->jmin);
                pw[n][qc] = G[n].m->nPw[qc]>0.5 ? 1 : 0;
                }
            }

            si_islands(pw,[&](int n, int dir, long q) { return (dir==1 ? gm[n]->Hx.V[q] : gm[n]->Hy.V[q])>0.0; });

            for(size_t n=0; n<G.size(); ++n)
            for(size_t q=0; q<pw[n].size(); ++q)
            if(pw[n][q]!=1)
            G[n].m->nPw[q] = pw[n][q]==2 ? 1.0e-6 : 0.0;

            // around the grids (etaI is free here: the residual sets it)
            for(int what=0; what<2; ++what)
            {
                if(what==1 && (swg.empty() || swg[0].empty()))
                break;

                for(int side=0; side<2; ++side)
                {
                    size_t ng = 0;
                    each([&](nhmb_grid &c)
                    {
                        for(int n=0; n<c.N; ++n)
                        {
                            const int ii = c.cix[n], jj = c.ciy[n];
                            const size_t qc = (size_t)(ii-c.q->imin)*c.q->jmax + (jj-c.q->jmin);
                            const bool own = c.own[(size_t)ii*c.ny + jj];

                            if(side==0)
                            c.m->etaI(ii,jj) = what==0 ? (own ? c.m->nPw[qc] : 1.0) : (own ? double(swg[ng][qc]) : 0.0);

                            else if(!own && what==0)
                            c.m->nPw[qc] = (lv && c.m->etaI(ii,jj)>0.4) ? 1.0 : c.m->etaI(ii,jj)>1.0e-7 ? (lv ? 1.0e-6 : c.m->etaI(ii,jj)) : 0.0;

                            else if(!own)
                            swg[ng][qc] = c.m->etaI(ii,jj)>0.5 ? 1 : 0;
                        }
                        ++ng;
                    });

                    if(side==0)
                    fill_eta();
                }
            }

            const std::vector<char> none;
            size_t ng = 0;
            each([&](nhmb_grid &c){ c.m->nh_wdhyd(c.q,pgc,ng<swg.size() ? swg[ng] : none); ++ng; });
        }

        // F(0): the affine part (the cells around the grids zero as well)
        each([&](nhmb_grid &c){ std::fill(c.xr.begin(),c.xr.end(),0.0); });
        residual(true,true,true);

        // the operators of the grids, the right-hand side b = -F(0) in metres, the initial guess (first pass; a further
        // pass starts from the solution of the pass before)
        each([&](nhmb_grid &c)
        {
            lexer *q = c.q;
            nhflow_momentum_SI *m = c.m;
            const int nbr[4] = {q->nb1, q->nb4, yd ? q->nb3 : -2, yd ? q->nb2 : -2};
            const int nbb[4] = {-2,-2,-2,-2};
            // the rows of the preconditioner: own, the overlap (columns within NOV of an own column, Chebyshev distance), the
            // rest identity; a block: the rectangle of its own and overlap columns (on its rank alone)
            std::vector<char> rows(c.own.size(),0);
            for(int n=0; n<c.N; ++n)
            {
                const int ii = c.cix[n], jj = c.ciy[n];
                if(c.own[(size_t)ii*c.ny + jj] || c.cov[(size_t)ii*c.ny + jj])
                {
                    rows[(size_t)ii*c.ny + jj] = 1;
                    continue;
                }
                bool near = false;
                for(int a=-NOV; a<=NOV && !near; ++a)
                for(int e=(yd ? -NOV : 0); e<=(yd ? NOV : 0) && !near; ++e)
                {
                    const int ia = ii+a, ja = jj+e;
                    if(ia>=0 && ia<c.nx && ja>=0 && ja<c.ny && (c.own[(size_t)ia*c.ny + ja] || c.cov[(size_t)ia*c.ny + ja]))
                    near = true;
                }
                if(near)
                rows[(size_t)ii*c.ny + jj] = 2;
            }

            int sub[4] = {0,0,0,0};
            bool rect = c.g>=0 || q->mpi_size==1;
            if(rect)
            {
                int i0=c.nx, i1=-1, j0=c.ny, j1=-1;
                for(int ii=0; ii<c.nx; ++ii)
                for(int jj=0; jj<c.ny; ++jj)
                if(rows[(size_t)ii*c.ny + jj])
                {
                    i0 = MIN(i0,ii); i1 = MAX(i1,ii);
                    j0 = MIN(j0,jj); j1 = MAX(j1,jj);
                }
                rect = i1>=i0 && j1>=j0;
                sub[0] = i0; sub[1] = j0; sub[2] = i1-i0+1; sub[3] = j1-j0+1;
            }
            c.sub = rect;
            for(int t=0; t<4; ++t)
            c.box[t] = sub[t];

            if(c.h)
            m->nh_mb_assemble_h(q,c.d,pgc,c.g<0 ? pgc->mpi_comm : MPI_COMM_SELF,c.g<0 ? nbr : nbb,rows,rect ? sub : nullptr);
            else
            m->nh_mb_assemble(q,c.d,pgc,c.g<0 ? pgc->mpi_comm : MPI_COMM_SELF,c.g<0 ? nbr : nbb,rows,rect ? sub : nullptr);

            for(int n=0; n<c.N; ++n)
            {
                const int ii = c.cix[n], jj = c.ciy[n];
                if(!c.own[(size_t)ii*c.ny + jj])
                continue;
                const size_t qc = (size_t)(ii-q->imin)*q->jmax + (jj-q->jmin);
                const size_t qb = c.off + ((size_t)ii*c.ny + jj)*c.Bg;
                for(int t=0; t<c.Bg; ++t)
                b[qb+t] = -c.F0[(size_t)B*n+t]*(t>0 && m->nAct[qc] ? rs : 1.0);
            }

            if(guess)
            {
                std::vector<double> xb((size_t)c.nx*c.ny*B,0.0);
                m->nh_mb_guess(q,xb,c.own);
                for(size_t qq=0; qq<(size_t)c.nx*c.ny; ++qq)
                for(int t=0; t<c.Bg; ++t)
                x[c.off + qq*c.Bg + t] = xb[qq*B + t];
            }
        });

        itall += fgmres();
        guess = false;

        if(itwd==1)
        break;

        // the new wet pattern from eta of x (as nh_solve)
        int change = 0;
        swg.clear();
        each([&](nhmb_grid &c)
        {
            lexer *q = c.q;
            nhflow_momentum_SI *m = c.m;
            swg.push_back(std::vector<char>(itw>=3 ? (size_t)q->imax*q->jmax : 0,0));
            std::vector<char> &sw = swg.back();
            for(int n=0; n<c.N; ++n)
            {
                const int ii = c.cix[n], jj = c.ciy[n];
                if(!c.own[(size_t)ii*c.ny + jj])
                continue;
                const size_t qc = (size_t)(ii-q->imin)*q->jmax + (jj-q->jmin);
                const bool coupled = m->Hx(ii,jj)>0.0 || m->Hx(ii-1,jj)>0.0 || (yd && (m->Hy(ii,jj)>0.0 || m->Hy(ii,jj-1)>0.0));
                const double pn = (x[c.off + ((size_t)ii*c.ny + jj)*c.Bg] + c.d->depth(ii,jj)>0.0 || !coupled) ? 1.0 : 0.0;
                if(pn!=m->nPw[qc])
                {
                    m->nPw[qc] = pn;
                    ++change;
                        if(itw>=3)
                        sw[qc] = 1;
                }
            }
        });

        MPI_Allreduce(MPI_IN_PLACE,&change,1,MPI_INT,MPI_SUM,pgc->mpi_comm);

        if(change==0)
        break;

        // not settled: once from all wet and the guess of the step (as nh_solve); not settled after all passes: the step hydrostatic
        const bool last = itw==itwd-1 && !allhyd;

        if(itw==3 || last)
        {
            each([&](nhmb_grid &c)
            {
                std::fill(c.m->nPw.begin(),c.m->nPw.end(),1.0);
                if(last)
                std::fill(c.m->nAct.begin(),c.m->nAct.end(),0);
            });
            guess = true;
        }

        if(last)
        {
            allhyd = true;
            itw = -1;
            if(p->mpirank==0)
            cout<<"NHFLOW semi-implicit non-hydrostatic (multi-block): wetting and drying not settled in "<<wdit<<" passes, hydrostatic step"<<endl;
        }
    }

    if(rmax>tolmax && p->mpirank==0)
    cout<<"!!! NHFLOW semi-implicit non-hydrostatic (multi-block): FGMRES not converged in "<<maxit<<" iterations, max |r| "<<rmax<<" m, target "<<tolmax<<" m !!!"<<endl;

    // ---- the solution: etaI, PHI, the face terms and discharges of every grid, the pressure for the output
    each([&](nhmb_grid &c)
    {
        for(int n=0; n<c.N; ++n)
        {
            const size_t qb = c.off + ((size_t)c.cix[n]*c.ny + c.ciy[n])*c.Bg;
            for(int t=0; t<B; ++t)
            c.xr[(size_t)B*n+t] = t<c.Bg ? x[qb+t] : 0.0;
        }
    });

    residual(false,false,false);

    int dry = 0;
    each([&](nhmb_grid &c)
    {
        c.m->nh_mb_end(c.q,c.d,pgc);
        for(int n=0; n<c.N; ++n)
        {
            const int ii = c.cix[n], jj = c.ciy[n];
            const size_t qc = (size_t)(ii-c.q->imin)*c.q->jmax + (jj-c.q->jmin);
            if(c.own[(size_t)ii*c.ny + jj] && c.m->nPw[qc]<0.5)
            ++dry;
        }
    });
    MPI_Allreduce(MPI_IN_PLACE,&dry,1,MPI_INT,MPI_SUM,pgc->mpi_comm);

    const double tt = pgc->timer() - t0;

    each([&](nhmb_grid &c)
    {
        c.m->nh_iter = itall;
        c.m->psi_iter = itall;
        c.m->psi_time = tt;
        c.m->wd_iter = wdit;
        c.m->wd_cells = dry;
    });

    if(getenv("NHLOG"))
    {
        // the grids with eta alone / all grids (the native grid once)
        int ng[2] = {0,0};
        each([&](nhmb_grid &c)
        {
            if(c.g<0 && p->mpirank>0)
            return;
            ++ng[1];
            if(c.h)
            ++ng[0];
        });
        MPI_Allreduce(MPI_IN_PLACE,ng,2,MPI_INT,MPI_SUM,pgc->mpi_comm);

        if(p->mpirank==0)
        cout<<"NHLOG mb "<<p->count<<" it "<<itall<<" wd "<<wdit<<" r0 "<<r0max<<" r "<<rmax<<" target "<<tolmax<<" eta-only grids "<<ng[0]<<"/"<<ng[1]<<endl;
    }
}
