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

#include"sflow_amr.h"
#include"hydro_sflow.h"
#include"sflow_momentum_SI.h"
#include"sflow_timestep_SI.h"
#include"sflow_curv.h"
#include"sflow_amr_ship.h"
#include"6DOF_sflow.h"
#include"sflow_fsf.h"
#include"si_eta2D.h"
#include"sflow_subgrid.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include<cmath>
#include<mpi.h>
#include<iomanip>

//  Semi-implicit free surface (A 210 12/13) on a multi-block grid (G 50 1) and with mesh refinement (G 1).
//
//  Every grid (the native grid -1, the blocks 1.. of lev[0], the patches of the levels) has its own
//  sflow_momentum_SI; the level-0 object hands its step over (sflow_momentum_SI::start -> si_step).  The parts of
//  the step run on all grids; between them the cells around the grids take the values of the cells they stand for
//  (blocks, ring, siblings) or are interpolated from the coarser level (the fills of the explicit stages: well
//  balanced surface, wet-dry flags of the source cell):
//    si_restore                      the water column of the step before
//    fill_level0, fill_level         WL, UH, VH, eta, U, V, wet of t^n around the grids
//    si_begin                        t^n, face depths, bed friction, open boundaries
//    per predictor stage:  si_stage_vel, fill U, V, UH, VH of the stage, si_stage_rhs (finest level first: the
//                                    coarse faces next to a patch take the mean of its fine advective fluxes)
//    si_predictor_end, fill UH*, VH*, si_assemble    the face coefficients of every grid; the coarse faces next to
//                                    a patch take the fine q^E and q^n; si_rhs the eta system of every grid
//    rsi_solve                       one eta system over the leaf cells of all grids (reefamr_si.cpp)
//    si_end_faces                    the face discharges; the coarse faces next to a patch take the fine q (the
//                                    volume of the coarse cell changes by the fine fluxes: exact volume)
//    si_end_cells                    WL, cells, relaxation zones
//    restriction                     the covered cells take the mean of their children (WL, UH, VH, flags)
//  One global time step: the advective limit over the cells of all grids (si_timestep).  Not with subcycling (G 7 1).

namespace
{
inline int lij(const lexer *q, int ii, int jj) { return (ii-q->imin)*q->jmax + (jj-q->jmin); }

inline double mmod(double a, double b)
{
    if(a*b<=0.0)
    return 0.0;
    return fabs(a)<fabs(b)?a:b;
}

typedef reefamr_comms_off comms_off;
}

void sflow_amr::si_attach(sflow_momentum_SI *m)
{
    si = 1;
    psim0 = m;
    m->prun = this;
    m->amrgrid = true;
}

sflow_momentum_SI* sflow_amr::gsi(int g)
{
    return (g<0) ? psim0 : SP(g)->psim;
}

bool sflow_amr::rsi_rows_of(int g, rsi_rows &R)
{
    sflow_momentum_SI *m = gsi(g);
    if(m==nullptr)
    return false;

    R.q = glex(g);
    R.e = m->psi;
    R.ax = &m->ax;
    R.ay = &m->ay;
    R.etaI = &m->etaI;
    R.rhsW = &m->rhsW;
    R.depth = (g<0) ? &b0->depth : &SP(g)->b->depth;
    R.bdiag = &m->bdiag;
    R.sg = (g<0) ? b0->sg : SP(g)->b->sg;
    return true;
}

// the water level boundaries of every grid: the boundary value in the ghost cell of eta^{n+1}
void sflow_amr::rsi_bound()
{
    for(int g : rsi_grids())
    {
        sflow_momentum_SI *m = gsi(g);

        for(const auto &f : m->bcf)
        if(f.type==sflow_momentum_SI::bc_level)
        m->etaI(f.gi,f.gj) = m->etaB(f.gi,f.gj);
    }
}

// f(g, lexer, fdm, SI object) on the level-0 grids: the native grid with the MPI exchanges of its partition, the
// blocks 1.. on their rank alone
template<class F>
void sflow_amr::si_level0(ghostcell *pgc, F f)
{
    f(-1,p0,b0,psim0);

    comms_off guard(pgc);
    for(int id : lev[0])
    f(id,SP(id)->pp,SP(id)->b,SP(id)->psim);
}

template<class F>
void sflow_amr::si_level(ghostcell *pgc, int l, F f)
{
    if(l<1 || l>=(int)lev.size())
    return;

    comms_off guard(pgc);
    for(int id : lev[l])
    f(id,SP(id)->pp,SP(id)->b,SP(id)->psim);
}

template<class F>
void sflow_amr::si_all(ghostcell *pgc, F f)
{
    si_level0(pgc,f);

    if(si_lv)
    for(int l=1; l<=maxlev; ++l)
    si_level(pgc,l,f);
}

// limited linear interpolation of a cell field of the coarse cell (ic,jc) into its child (ox,oy): minmod slopes over
// the wet fluid neighbours (velocities of a dry cell are 0)
double sflow_amr::si_interp(lexer *q, fdm2D *b, slice &x, int ic, int jc, int ox, int oy)
{
    const double c = x(ic,jc);
    auto ok = [&](int a, int d) { return q->flagslice4[lij(q,a,d)]>0 && q->wet[lij(q,a,d)]==1; };

    if(!ok(ic,jc))
    return c;

    double sx=0.0, sy=0.0;
    if(ok(ic+1,jc) && ok(ic-1,jc))
    sx = mmod(x(ic+1,jc)-c,c-x(ic-1,jc));
    if(oy!=0 && ok(ic,jc+1) && ok(ic,jc-1))
    sy = mmod(x(ic,jc+1)-c,c-x(ic,jc-1));

    return c + 0.25*ox*sx + 0.25*oy*sy;
}

// nf fields F(g,k) of every grid: the cells around the blocks and the ring of the native grid from the cells they
// stand for, the partition halo of the native grid; with patches the cells around them, coarse to fine: a patch of
// the same level, or interpolated from the coarser level
void sflow_amr::si_fillS(ghostcell *pgc, int nf, int tag, const std::function<slice&(int,int)> &F)
{
    if(nblk>0)
    {
        fill_run0(nf,tag,
                  [&](const reefamr_fill &f, double *v)
                  {
                      for(int k=0; k<nf; ++k)
                      v[k] = (f.kind==0) ? F(f.g,k)(f.si,f.sj) : 0.0;
                  },
                  [&](reefamr_patch *c, int id, const reefamr_fill &f, const double *w)
                  {
                      for(int k=0; k<nf; ++k)
                      F(id,k)(f.di,f.dj) = w[k];
                  },
                  [&](const reefamr_fill &f, const double *w)
                  {
                      for(int k=0; k<nf; ++k)
                      F(-1,k)(f.di,f.dj) = w[k];
                  });

        if(p0->mpi_size>1)
        for(int k=0; k<nf; ++k)
        {
            pgc->gcslparax(p0,F(-1,k),4);
            pgc->gcslparacox(p0,F(-1,k),10);
        }
    }

    if(!si_lv)
    return;

    for(int l=1; l<=maxlev; ++l)
    fill_run(l,nf,tag+20+l,
             [&](const reefamr_fill &f, double *v)
             {
                 if(f.kind==0)
                 {
                     for(int k=0; k<nf; ++k)
                     v[k] = F(f.g,k)(f.si,f.sj);
                     return;
                 }
                 if(f.kind==1)
                 {
                     gh G = grid(f.g);
                     for(int k=0; k<nf; ++k)
                     v[k] = si_interp(G.q,G.b,F(f.g,k),f.si,f.sj,f.ox,f.oy);
                     return;
                 }
                 for(int k=0; k<nf; ++k)
                 v[k] = 0.0;
             },
             [&](reefamr_patch *c, int id, const reefamr_fill &f, const double *w)
             {
                 for(int k=0; k<nf; ++k)
                 F(id,k)(f.di,f.dj) = w[k];
             });
}

// The face discharges of t^n and their time levels on the faces between two patches of a level: both patches take those of the
// one that holds the cell at the low side of the face.  They set the upwind side and the extrapolation of the face depth
// (sflow_momentum_SI::face_depth, nh_levels): where they differed, next to a patch new at a regrid, the face had two
// depths and two discharges, open for one patch and closed for the other, and the water one of them gave was not what the
// other got (bowl with a rough bed: +1.7e-3 of the volume in 280 steps)
// A 210 11: the transverse terms of the BCG face values take the faces between two cells around a patch as well. Next to
// a coarser cell they take the discharges of the coarse faces: a patch that was kept had values of its own there, a patch
// new at the regrid none, and which patches are kept depends on the ranks
void sflow_amr::si_fillq(ghostcell *pgc)
{
    const int nv = sflow_momentum_SI::NTL-1;    // (the last one, WL^{n-1}, is a cell value)
    const bool cfaces = psim0->onestep && nblk==0;

    if(cfaces && p0->mpi_size>1)
    {
    const std::array<slice*,sflow_momentum_SI::NTL> h = psim0->levels();

        for(int k=0; k<nv; ++k)
        if(k%2==0)
        psim0->exchange1(p0,pgc,*h[k]);

        else
        psim0->exchange2(p0,pgc,*h[k]);
    }

    for(int l=1; l<=maxlev; ++l)
    {
        // the cells of the coarser level (coarse cell: its face at the high side of the child, or the mean of its two faces)
        if(cfaces)
        fill_run(l,nv,8750+l,
                 [&](const reefamr_fill &f, double *v)
                 {
                     for(int k=0; k<nv; ++k)
                     v[k] = 0.0;
                     if(f.kind!=1)
                     return;
                     const std::array<slice*,sflow_momentum_SI::NTL> h = gsi(f.g)->levels();
                     for(int k=0; k<nv; ++k)
                     if(k%2==0 ? f.ox<0 : f.oy<0)
                     v[k] = 0.5*((*h[k])(f.si,f.sj) + (k%2==0 ? (*h[k])(f.si-1,f.sj) : (*h[k])(f.si,f.sj-1)));

                     else
                     v[k] = (*h[k])(f.si,f.sj);
                 },
                 [&](reefamr_patch *c, int id, const reefamr_fill &f, const double *w)
                 {
                     if(covered(c->lev,f.di-EXT+c->I0,f.dj-EY+c->J0))
                     return;
                     // (not the faces of the patch itself)
                     const bool own1 = f.di==EXT-1 && f.dj>=EY && f.dj<EY+c->ny;
                     const bool own2 = f.dj==EY-1 && f.di>=EXT && f.di<EXT+c->nx;
                     const std::array<slice*,sflow_momentum_SI::NTL> h = gsi(id)->levels();
                     for(int k=0; k<nv; ++k)
                     if(!(k%2==0 ? own1 : own2))
                     (*h[k])(f.di,f.dj) = w[k];
                 });

    // the cells of the other patches; with A 210 11 also their faces next to a cell of the coarser level at the low side,
    // which has the mean of two fine faces only
    const int nlo = cfaces ? nv : 0;

    fill_run(l,nv+nlo,8740+l,
             [&](const reefamr_fill &f, double *v)
             {
                 for(int k=0; k<nv+nlo; ++k)
                 v[k] = 0.0;
                 if(f.kind!=0)
                 return;
                 const std::array<slice*,sflow_momentum_SI::NTL> h = gsi(f.g)->levels();
                 for(int k=0; k<nv; ++k)
                 v[k] = (*h[k])(f.si,f.sj);
                 for(int k=0; k<nlo; ++k)
                 v[nv+k] = (k%2==0) ? (*h[k])(f.si-1,f.sj) : (*h[k])(f.si,f.sj-1);
             },
             [&](reefamr_patch *c, int id, const reefamr_fill &f, const double *w)
             {
                 // (cells of the coarser level: their faces keep the values of the patch)
                 const int I = f.di-EXT+c->I0, J = f.dj-EY+c->J0;
                 if(!covered(c->lev,I,J))
                 return;
                 const std::array<slice*,sflow_momentum_SI::NTL> h = gsi(id)->levels();
                 for(int k=0; k<nv; ++k)
                 (*h[k])(f.di,f.dj) = w[k];

                 if(nlo>0 && !covered(c->lev,I-1,J))
                 for(int k=0; k<nlo; k+=2)
                 (*h[k])(f.di-1,f.dj) = w[nv+k];

                 if(nlo>0 && sy==1 && !covered(c->lev,I,J-1))
                 for(int k=1; k<nlo; k+=2)
                 (*h[k])(f.di,f.dj-1) = w[nv+k];
             });
    }
}

// Subgrid bathymetry (A 237 1): the momentum lives on the faces. The faces around the blocks (and of the ring of the native
// grid) take the discharge of t^n and the velocity of the grid that holds the cell. Every cell sends those of its four faces,
// outward positive: a block can be turned against its neighbour. Which face is which: from the midpoints of the faces, once
void sflow_amr::si_subfaces(ghostcell *pgc)
{
    // side 0 +i, 1 -i, 2 +j, 3 -j
    static const int ca[4] = {0,-1,0,0}, cc[4] = {0,0,0,-1};
    auto F = [&](int g, int k) -> slice& { return *gsi(g)->sfl[k]; };

    auto mid = [](lexer *q, int s, int a, int c, double &x, double &y)
    {
        const int o[4][4] = {{1,0,1,1},{0,0,0,1},{0,1,1,1},{0,0,1,0}};
        const int n1 = q->nij(a+o[s][0],c+o[s][1]), n2 = q->nij(a+o[s][2],c+o[s][3]);
        x = 0.5*(q->XN2D[n1]+q->XN2D[n2]);
        y = 0.5*(q->YN2D[n1]+q->YN2D[n2]);
    };

    if(psim0->sfl.empty())
    {
        for(int g : rsi_grids())
        {
            sflow_momentum_SI *m = gsi(g);
            lexer *q = glex(g);

            for(int k=0; k<8; ++k)
            m->sfl.push_back(new slice4(q));

            for(int k=0; k<8; ++k)
            for(int a=q->imin; a<q->imin+q->imax; ++a)
            for(int c=q->jmin; c<q->jmin+q->jmax; ++c)
            (*m->sfl[k])(a,c) = 1.0e30;

            for(int a=0; a<q->knox; ++a)
            for(int c=0; c<q->knoy; ++c)
            if(rsi_own(g,a,c))
            for(int s=0; s<4; ++s)
            mid(q,s,a,c,(*m->sfl[2*s])(a,c),(*m->sfl[2*s+1])(a,c));
        }

        si_fillS(pgc,8,8900,F);

        for(int g : rsi_grids())
        {
            sflow_momentum_SI *m = gsi(g);
            lexer *q = glex(g);
            m->sring.clear();

            for(int a=0; a<q->knox; ++a)
            for(int c=0; c<q->knoy; ++c)
            if(q->flagslice4[lij(q,a,c)]>0 && !rsi_own(g,a,c))
            {
                std::array<int,6> e = {a,c,-1,-1,-1,-1};
                const double tol = 1.0e-3*sqrt(m->carea(q,a,c));

                for(int s=0; s<4; ++s)
                {
                double x,y;
                mid(q,s,a,c,x,y);

                    for(int k=0; k<4; ++k)
                    if(fabs((*m->sfl[2*k])(a,c)-x)<tol && fabs((*m->sfl[2*k+1])(a,c)-y)<tol)
                    e[2+s] = k;
                }

            m->sring.push_back(e);
            }
        }
    }

    if(!psim0->qini)
    return;

    for(int g : rsi_grids())
    {
        sflow_momentum_SI *m = gsi(g);
        lexer *q = glex(g);

        for(int a=0; a<q->knox; ++a)
        for(int c=0; c<q->knoy; ++c)
        for(int s=0; s<4; ++s)
        {
        const double sg = (s==0 || s==2) ? 1.0 : -1.0;
        (*m->sfl[s])(a,c) = sg*(s<2 ? m->qx(a+ca[s],c) : m->qy(a,c+cc[s]));
        (*m->sfl[4+s])(a,c) = sg*(s<2 ? m->fxU(a+ca[s],c) : m->fyU(a,c+cc[s]));
        }
    }

    si_fillS(pgc,8,8900,F);

    for(int g : rsi_grids())
    {
        sflow_momentum_SI *m = gsi(g);
        lexer *q = glex(g);

        for(const auto &e : m->sring)
        for(int s=0; s<4; ++s)
        {
            const int a = e[0], c = e[1], k = e[2+s];
            const int an = a + (s==0 ? 1 : (s==1 ? -1 : 0)), cn = c + (s==2 ? 1 : (s==3 ? -1 : 0));

            // the faces of the own cells are those of this grid
            if(k<0 || (an>=0 && an<q->knox && cn>=0 && cn<q->knoy && rsi_own(g,an,cn)))
            continue;

            const double sg = (s==0 || s==2) ? 1.0 : -1.0, Q = sg*(*m->sfl[k])(a,c), U = sg*(*m->sfl[4+k])(a,c);

            if(s<2)
            {
            m->qx(a+ca[s],c) = Q;
            m->fxU(a+ca[s],c) = U;
            }

            else
            {
            m->qy(a,c+cc[s]) = Q;
            m->fyU(a,c+cc[s]) = U;
            }
        }
    }

    psim0->exchange1(p0,pgc,psim0->qx);
    psim0->exchange1(p0,pgc,psim0->fxU);
    psim0->exchange2(p0,pgc,psim0->qy);
    psim0->exchange2(p0,pgc,psim0->fyU);
}

// the depth on the raster of the subgrid at the end of the run from all grids of this rank
void sflow_amr::sub_finish(lexer *p, ghostcell *pgc)
{
    std::vector<std::pair<lexer*,fdm2D*>> grids;
    std::vector<int> id;

    for(int g : rsi_grids())
    {
    grids.push_back({glex(g),g<0 ? b0 : SP(g)->b});
    id.push_back(g);
    }

    b0->sg->finish(p,pgc,grids,[&](int k, int a, int c) {return rsi_own(id[k],a,c);});
}

// the advection hooks: a coarse face next to a finer patch takes the mean of the two fine fluxes of UH and VH
// (multi-block: with the sign of the coarse face), a patch records the fluxes of its box faces
void sflow_amr::si_hooks(bool on)
{
    for(int g : rsi_grids())
    {
        sflow_momentum_SI *m = gsi(g);

        if(!on)
        {
            m->fhook = nullptr;
            continue;
        }

        m->fhook = [this,g](lexer *q, slice &fxU, slice &fxV, slice &fyU, slice &fyV)
        {
            rsm_take(g,[&](int dir, int fi, int fj, const double *v, int sgn)
            {
                if(dir==1)
                {
                fxU(fi,fj) = sgn*v[0];
                fxV(fi,fj) = sgn*v[1];
                }
                else
                {
                fyU(fi,fj) = sgn*v[0];
                fyV(fi,fj) = sgn*v[1];
                }
            });

            if(g<0 || P[g]->lev<1)
            return;

            for(int side=0; side<4; ++side)
            for(int r=0; r<rsm_count(g,side); ++r)
            {
                int dir,fi,fj;
                rsm_face(g,side,r,dir,fi,fj);
                double *s = rsm_slot(g,side,r);
                s[0] = (dir==1) ? fxU(fi,fj) : fyU(fi,fj);
                s[1] = (dir==1) ? fxV(fi,fj) : fyV(fi,fj);
            }
        };
    }
}

// the face values of the coarse faces next to the patches: the means of the fine faces
//  what 0: q^E and q^n before the right-hand sides of the eta systems, and the gradient of eta^n of the face, which the
//          cell momentum takes (a covered cell at the shoreline holds the mean water level of its children over their
//          mean bed, which lies above the lake at rest where children are dry)
//  what 1: q after the face update (the volume of the coarse cell changes by the fine fluxes)
void sflow_amr::si_match(int what)
{
    const int nv = (what==0) ? 3 : 1;
    rsm_begin(nv);

    for(int g : rsi_grids())
    {
        if(g<0 || P[g]->lev<1)
        continue;

        sflow_momentum_SI *m = gsi(g);
        for(int side=0; side<4; ++side)
        for(int r=0; r<rsm_count(g,side); ++r)
        {
            int dir,fi,fj;
            rsm_face(g,side,r,dir,fi,fj);
            double *s = rsm_slot(g,side,r);
            if(what==0)
            {
            s[0] = (dir==1) ? m->qxE(fi,fj) : m->qyE(fi,fj);
            s[1] = (dir==1) ? m->qxn(fi,fj) : m->qyn(fi,fj);
            s[2] = (dir==1) ? m->gx0(fi,fj) : m->gy0(fi,fj);
            }
            else
            s[0] = (dir==1) ? m->qx(fi,fj) : m->qy(fi,fj);
        }
    }

    for(int l=maxlev; l>=1; --l)
    rsm_send(l,(what==0) ? 8760 : 8780);

    for(int g : rsi_grids())
    {
        sflow_momentum_SI *m = gsi(g);
        rsm_take(g,[&](int dir, int fi, int fj, const double *v, int sgn)
        {
            if(what==0)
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
                return;
            }
            if(dir==1)
            m->qx(fi,fj) = sgn*v[0];
            else
            m->qy(fi,fj) = sgn*v[0];
        });
    }
}

// the still water depth of the coarse cells the cells around a patch lie in: the mean of their children (bed_at, sediment)
void sflow_amr::si_pdep(sflow_amr_patch &c)
{
    lexer *pp = c.pp;
    fdm2D *b = c.b;
    const int nx = c.nx+2*EXT, ny = c.ny+2*EY;

    if(b->pdep.empty())
    b->pdep.assign((size_t)pp->imax*pp->jmax,NAN);

    for(int i0=0; i0<nx; i0+=2)
    for(int j0=0; j0<ny; j0+=(1<<sy))
    {
        if(i0>=EXT && i0<EXT+c.nx && j0>=EY && j0<EY+c.ny)
        continue;

        // not the cells another patch of the level holds: their own bed counts.  With that of their parent a dry cell on the
        // other side of the edge between two patches closed the face for one of them and not for the other
        const bool sib = covered(c.lev,i0-EXT+c.I0,j0-EY+c.J0);

        double s=0.0, w=0.0;
        for(int a=0; a<2; ++a)
        for(int d=0; d<=sy; ++d)
        {
            const double A = (pp->geo_curv==1) ? pp->AREA2D[lij(pp,i0+a,j0+d)] : 1.0;
            s += A*b->depth(i0+a,j0+d);
            w += A;
        }
        for(int a=0; a<2; ++a)
        for(int d=0; d<=sy; ++d)
        b->pdep[lij(pp,i0+a,j0+d)] = sib ? NAN : s/w;
    }
}

// --------------------------------------------------------------------- the water at a regrid
// The dry cells of the semi-implicit step hold no water (si_restore); the film A 244 that sflow_eta::depth_update puts on
// them after the step is for the other modules only, the water of the step is WLk.  Before a regrid the patches take WLk,
// so that the new ones get the water of the cells they replace (with the film a fresh patch lost the water below A 244 of its thin
// cells, and the film of the dry children was taken from that of their parent).  si_water_new: the water of the new patches
// for their first step, then the film again.  Not with REEF3D::HYDRO rain and sources (the film is part of its budget) and
// with subgrid bathymetry (no film)
bool sflow_amr::si_water(const vector<reefamr_patch*> &oldP)
{
    film = p0->A244;

    // (the initial hierarchy: level 0 has the film as well, si_restore takes it off at the first step)
    if(si!=1 || ini_pass || hydro_sflow::wetting(p0) || b0->sg!=nullptr)
    return false;

    film = 0.0;

    auto take = [&](reefamr_patch *q)
    {
        sflow_amr_patch *c = SP(q);
        if(q->lev<1 || c->psim==nullptr || !(c->psim->qini || c->psim->wini))
        return;
        lexer *pp = c->pp;
        for(int ii=EXT; ii<EXT+q->nx; ++ii)
        for(int jj=EY; jj<EY+q->ny; ++jj)
        if(pp->flagslice4[lij(pp,ii,jj)]>0)
        {
        c->b->WL(ii,jj) = c->psim->WLk(ii,jj);
        c->b->eta(ii,jj) = c->psim->WLk(ii,jj) - c->b->depth(ii,jj);
        }
    };

    for(auto q : oldP)
    take(q);
    for(auto q : P)
    if(!q->fresh)
    take(q);

    return true;
}

void sflow_amr::si_water_new()
{
    film = p0->A244;

    for(auto q : P)
    {
        if(q->lev<1)
        continue;
        sflow_amr_patch *c = SP(q);
        lexer *pp = c->pp;
        for(int ii=EXT; ii<EXT+q->nx; ++ii)
        for(int jj=EY; jj<EY+q->ny; ++jj)
        if(pp->flagslice4[lij(pp,ii,jj)]>0)
        {
            double &wl = c->b->WL(ii,jj);

            if(q->fresh)
            c->psim->WLk(ii,jj) = wl;

            if(pp->wet[lij(pp,ii,jj)]==0 && wl<p0->A244)
            {
            wl = p0->A244;
            c->b->eta(ii,jj) = wl - c->b->depth(ii,jj);
            }
        }
        if(q->fresh)
        c->psim->wini = true;
    }
}

// the water of all grids for the log: WLk on the leaf cells, without the film
double sflow_amr::si_mass()
{
    double m = 0.0;

    for(int g=-1; g<(int)P.size(); ++g)
    {
        lexer *q = (g<0) ? p0 : SP(g)->pp;
        fdm2D *bb = (g<0) ? b0 : SP(g)->b;
        sflow_momentum_SI *sm = gsi(g);
        const bool wk = (sm!=nullptr && (sm->qini || sm->wini));
        const int i0 = (g<0) ? 0 : EXT, j0 = (g<0) ? 0 : EY;
        const int ni = (g<0) ? q->knox : P[g]->nx, nj = (g<0) ? q->knoy : P[g]->ny;

        for(int ii=i0; ii<i0+ni; ++ii)
        for(int jj=j0; jj<j0+nj; ++jj)
        if(q->flagslice4[lij(q,ii,jj)]>0 && rsi_leaf(g,ii,jj))
        {
            double wl = wk ? sm->WLk(ii,jj) : bb->WL(ii,jj);
            if(!wk && b0->sg==nullptr && !hydro_sflow::wetting(p0) && wl<=p0->A244+1.0e-6)
            wl = 0.0;
            m += wl*((q->geo_curv==1) ? q->AREA2D[lij(q,ii,jj)] : q->DXN[ii+marge]*q->DYN[jj+marge]);
        }
    }
    return m;
}

// the outputs after a step, also after the first patches of the adaptive refinement
void sflow_amr::si_outfill(ghostcell *pgc)
{
    // the outputs on the finest grid (gauges, probes, free surface) read the end-of-step state of the patches up to the cells
    // around them (fills_current), as the explicit step (step_end).  Without it an output within two cells of a rank boundary
    // through a patch came from level 0: a gauge at a dike gave another level on 4 ranks than on one
    if(nblk==0 && patches_total>0)
    {
    double t0 = MPI_Wtime();
    cache_stage(0);
    for(int l=1; l<=maxlev; ++l)
    fill_level(pgc,l,0);
    tm[0] += MPI_Wtime()-t0;

    comms_off guard(pgc);
    for(auto q : P)
    {
        sflow_amr_patch *c = SP(q);
        c->psim->face_velocities(c->pp,c->b,pgc,c->b->WL);
    }
    }
}

// --------------------------------------------------------------------- the step
void sflow_amr::si_step(lexer *p, fdm2D *b, ghostcell *pgc)
{
    sipgc = pgc;
    rsipgc = pgc;

    // A 750: the wave force of the patches after a wave step or a regrid (sflow_amr_wave.cpp)
    wave_sync(pgc);

    // no blocks and no patches (the adaptive refinement before its first patches): the step of the native grid alone
    if(!(nblk>0 || (maxlev>=1 && patches_total>0)))
    {
        psim0->step_single(p,b,pgc);

        if(maxlev>=1 && regrid_int>0 && p->count%regrid_int==0)
        {
        regrid(p,pgc,false);
        si_outfill(pgc);
        }
        load_step(p);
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

    // the water column of the step before, then the state of t^n around the grids
    si_all(pgc,[&](int g, lexer *q, fdm2D *bb, sflow_momentum_SI *m) { m->si_restore(q,bb,pgc); });

    // shoreline: the covered cells start the step with the surface of their wet children (depth_update at the end of the last
    // step set it from the mean water level and the mean bed)
    if(si_lv)
    for(int l=0; l<maxlev; ++l)
    sfc_stage(l);

    // X 10 3: the ship pressure of the step, of the time n+theta (step_single); the patches evaluate the
    // body of level 0 before and after it moves (ship_patches, sflow_amr_ship.cpp)
    if(shipmode==3)
    {
        if(si_lv)
        {
            ship_patches(true);
            for(auto q : P)
            if(q->lev>=1)
            {
            sflow_amr_ship *s = SP(q)->pship;
            lexer *pp = SP(q)->pp;
            for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
            for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
            s->press_n(ii,jj) = s->press(ii,jj);
            }
        }

        psim0->ship_begin(p,b,pgc,true);

        if(si_lv)
        {
            ship_patches(true);
            for(int l=1; l<=maxlev; ++l)
            si_level(pgc,l,[&](int g, lexer *q, fdm2D *bb, sflow_momentum_SI *m) { m->ship_begin(q,bb,pgc,false); });
        }
    }

    cache_stage(0);
    if(nblk>0)
    fill_level0(pgc,0);
    if(si_lv)
    for(int l=1; l<=maxlev; ++l)
    fill_level(pgc,l,0);

    // the dry cells around the patches: the prolongation gives them the film of the wetting criterion (WL = A 244), on
    // which a face toward a wet cell of the patch opens with the round-off of eta (H_f = A 244); without the film, as
    // the dry cells of the grids (sflow_momentum_SI::si_restore; not with REEF3D::HYDRO rain and sources)
    if(si_lv && !hydro_sflow::wetting(p))
    for(auto q : P)
    {
        if(q->lev<1)
        continue;
        sflow_amr_patch *c = SP(q);
        lexer *pp = c->pp;
        const double wd = p->A244;
        for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
        for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
        if(!(ii>=EXT && ii<EXT+q->nx && jj>=EY && jj<EY+q->ny) && fabs(c->b->WL(ii,jj)-wd)<=1.0e-12)
        {
        c->b->WL(ii,jj) = 0.0;
        c->b->eta(ii,jj) = -c->b->depth(ii,jj);
        }
    }

    // the bed of the coarse cells around the patches for the faces next to dry ones (sflow_momentum_SI::face_depth)
    if(si_lv)
    for(auto q : P)
    if(q->lev>=1)
    si_pdep(*SP(q));

    // X 402 2/3: the level of the rigid hull once more, now that the cells around the grids have the water of t^n (ship_begin was
    // before that: the two sides of a rank boundary had different levels there, and the step broke down)
    if(psim0->hull)
    for(int g : rsi_grids())
    gsi(g)->hull_level(glex(g),g<0 ? b0 : SP(g)->b);

    if(b0->sg!=nullptr)
    si_subfaces(pgc);

    // the face discharges of t^n of the patches new at the last regrid, then one value per face between two patches of a level
    if(si_lv && b0->sg==nullptr)
    {
        for(int l=1; l<=maxlev; ++l)
        si_level(pgc,l,[&](int g, lexer *q, fdm2D *bb, sflow_momentum_SI *m) { if(!m->qini) m->q_fresh(q,bb,pgc); });

        si_fillq(pgc);
    }

    si_all(pgc,[&](int g, lexer *q, fdm2D *bb, sflow_momentum_SI *m) { m->si_begin(q,bb,pgc); });

    // A 220 2/3 and A 210 11: the time levels of the nonlinear terms (the depths of t^{n+1/2} and t^{n+1} around the
    // grids)
    const bool nhs = psim0->nh;

    if(psim0->tlev)
    {
        si_all(pgc,[&](int g, lexer *q, fdm2D *bb, sflow_momentum_SI *m) { m->nh_levels(q,bb,pgc); });
        si_fillS(pgc,2,8700,[&](int g, int k) -> slice& { return k==0 ? gsi(g)->WLh : gsi(g)->WLq; });
    }

    // A 210 11 with A 220 2/3: the non-hydrostatic increment of the step before around the grids (the BCG source term)
    if(psim0->onestep && nhs)
    si_fillS(pgc,2,8710,[&](int g, int k) -> slice& { return k==0 ? gsi(g)->dNx : gsi(g)->dNy; });

    // predictor: the velocities and the input of a stage around the grids before its fluxes
    if(si_lv)
    si_hooks(true);

    const int ns = psim0->si_stages();

    for(int s=0; s<ns; ++s)
    {
        si_all(pgc,[&](int g, lexer *q, fdm2D *bb, sflow_momentum_SI *m) { m->si_stage_vel(q,bb,pgc,s); });

        si_fillS(pgc,4,8800+10*s,[&](int g, int k) -> slice&
        {
            sflow_momentum_SI *m = gsi(g);
            fdm2D *bb = (g<0) ? b0 : SP(g)->b;
            slice *UHs,*VHs,*UHo,*VHo;
            m->stage_io_si(s,UHs,VHs,UHo,VHo);
            return k==0 ? bb->U : (k==1 ? bb->V : (k==2 ? *UHs : *VHs));
        });

        // the explicit terms, finest level first: the coarse faces next to the patches take the fine fluxes
        if(si_lv)
        {
            rsm_begin(2);
            for(int l=maxlev; l>=1; --l)
            {
                si_level(pgc,l,[&](int g, lexer *q, fdm2D *bb, sflow_momentum_SI *m) { m->si_stage_rhs(q,bb,pgc,s); });
                rsm_send(l,8840);
            }
        }

        si_level0(pgc,[&](int g, lexer *q, fdm2D *bb, sflow_momentum_SI *m) { m->si_stage_rhs(q,bb,pgc,s); });
    }

    if(si_lv)
    si_hooks(false);

    // the cell predictor around the grids, then the face coefficients and the eta system of every grid
    si_all(pgc,[&](int g, lexer *q, fdm2D *bb, sflow_momentum_SI *m) { m->si_predictor_end(q,bb,pgc); });

    si_fillS(pgc,2,8860,[&](int g, int k) -> slice& { return k==0 ? gsi(g)->UHp : gsi(g)->VHp; });

    si_all(pgc,[&](int g, lexer *q, fdm2D *bb, sflow_momentum_SI *m) { m->si_assemble(q,bb,pgc); });

    if(si_lv)
    si_match(0);

    si_all(pgc,[&](int g, lexer *q, fdm2D *bb, sflow_momentum_SI *m) { m->si_rhs(q,bb,pgc); });

    // one eta system over the leaf cells of all grids; A 220 2/3: the coupled eta-P system (sflow_amr_sinh.cpp), with
    // the bed acceleration and the A 220 3 term of t^n of every grid around the grids
    rsi_result r;

    if(nhs)
    {
        // A 220 3: h^3 lap(eta^n) next to the patch edges with eta of the cells around the patches to second order
        if(psim0->Bdisp>0.0)
        si_nh_quad([&](int g) -> slice& { return g<0 ? b0->eta : SP(g)->b->eta; },true);

        si_all(pgc,[&](int g, lexer *q, fdm2D *bb, sflow_momentum_SI *m) { m->nh_predictor(q,bb,pgc); });
        si_fillS(pgc,2,8720,[&](int g, int k) -> slice& { return k==0 ? gsi(g)->Lc0 : gsi(g)->phiN; });
        si_nh_solve(p,pgc,r);
    }

    else
    {
    rsi_solve(p,pgc,hydro_sflow::wdpass(p),r);

        // X 402 2/3: the position of the rigid hull on the new water level, over the leaf cells of all grids, once more
        // (sflow_momentum_SI::step_single)
        if(psim0->hull)
        {
            for(int nb=0; nb<ship6->objects(); ++nb)
            {
            double s[9] = {0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0};

                for(int g : rsi_grids())
                ship6->rigid_sum(glex(g),g<0 ? b0 : SP(g)->b,gsi(g)->hull_eta(glex(g)),g<0 ? ship6->press_level0() : SP(g)->pship->press,
                                 nb,s,[&](int ii, int jj) {return rsi_leaf(g,ii,jj);});

            ship6->rigid_fit(p,pgc,s,ship6->rigid_pos(nb));
            }

            for(int g : rsi_grids())
            gsi(g)->hull_level(glex(g),g<0 ? b0 : SP(g)->b);

        si_all(pgc,[&](int g, lexer *q, fdm2D *bb, sflow_momentum_SI *m) { m->si_rhs(q,bb,pgc); });
        rsi_solve(p,pgc,hydro_sflow::wdpass(p),r);
        }
    }

    for(int g : rsi_grids())
    {
        sflow_momentum_SI *m = gsi(g);
        m->psi->iter = r.iter;
        m->psi->time = r.time;
        m->wd_iter = r.wd_iter;
        m->wd_cells = r.dry;
    }

    // faces, water level, cells
    si_all(pgc,[&](int g, lexer *q, fdm2D *bb, sflow_momentum_SI *m) { m->si_end_faces(q,bb,pgc); });

    if(si_lv)
    si_match(1);

    si_all(pgc,[&](int g, lexer *q, fdm2D *bb, sflow_momentum_SI *m) { m->si_end_cells(q,bb,pgc); });

    // X 402 3, no patches in this step
    if(!si_lv && shipmode==3 && ship6->cross())
    ship_cross_SI(p,pgc);

    // the covered cells: the mean of their children; the end of the step of the patches (as level 0 in the main loop)
    if(si_lv)
    {
        restrict_levels(p,2);

        // the face discharges of the covered faces from the fine faces (sflow_amr_sinh.cpp).  Without it the covered
        // faces of the hydrostatic step keep discharges of their own, which nothing resets: under a patch with a
        // shoreline of the fine bed (a dike half a coarse cell wide, dry on the patch, wet on level 0) they grew by
        // 10-1000 per step from the fourth step on, overflowed after about 20 steps, and the NaN reached the eta system
        // (sflow_2d_si_amr_finebed: N 61)
        si_qrestrict();

        if(shipmode==3 && ship6->cross())
        ship_cross_SI(p,pgc);

        exchange_level0(p,b,pgc,2);

        for(int g : rsi_grids())
        {
            lexer *q = glex(g);
            fdm2D *bb = (g<0) ? b0 : SP(g)->b;
            sflow_momentum_SI *m = gsi(g);
            for(int ii=q->imin; ii<q->imin+q->imax; ++ii)
            for(int jj=q->jmin; jj<q->jmin+q->jmax; ++jj)
            m->WLk(ii,jj) = bb->WL(ii,jj);
        }

        comms_off guard(pgc);
        for(auto q : P)
        {
            if(q->lev<1)
            continue;
            sflow_amr_patch *c = SP(q);
            lexer *pp = c->pp;
            if(p->A248==0)
            for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
            for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
            c->b->breaking(ii,jj)=0;
            c->pfsf->depth_update(pp,c->b,pgc,c->b->WL);
        }
    }

    // the blocks 1..: the end of their step (as level 0 in the main loop)
    if(nblk>0)
    {
        comms_off guard(pgc);
        for(int id : lev[0])
        {
            sflow_amr_patch *c = SP(id);
            lexer *pp = c->pp;
            if(p->A248==0)
            for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
            for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
            c->b->breaking(ii,jj)=0;
            c->pfsf->depth_update(pp,c->b,pgc,c->b->WL);
        }
    }

    si_log(p,pgc);

    // the refinement follows the flags
    if(maxlev>=1 && ((regrid_int>0 && p->count%regrid_int==0) || replace_due(p)))
    {
    double t0 = MPI_Wtime();
    regrid(p,pgc,false);
    tm[4] += MPI_Wtime()-t0;
    }

    // multi-block: the ring of level 0 again from the blocks, for the time step, the output and the next step
    if(nblk>0)
    {
    cache_stage(0);
    fill_level0(pgc,0);
    }

    si_outfill(pgc);

    load_step(p);
}

// X 402 3: the cross flow below the hull after the step of all grids, as ship_cross: the impulses from the discharge of level 0,
// the mean of the patches, to the cells and faces of every grid
void sflow_amr::ship_cross_SI(lexer *p, ghostcell *pgc)
{
    ship6->cross_stage(p,b0,pgc,psim0->hdr,b0->WL,b0->UH,b0->VH,0.0,0,true);

    for(int g : rsi_grids())
    {
    fdm2D *bb = (g<0) ? b0 : SP(g)->b;
    gsi(g)->hull_cross_grid(glex(g),bb,pgc,ship6);
    }
}

// the log of all grids: the volume of the leaf cells, the discharges over the open boundaries, the eta solve. The
// volume from the water column of the step (WLk): sflow_eta::depth_update of the blocks and the patches above has
// given their dry cells the film of the wetting criterion again, which the next step takes back (si_restore)
void sflow_amr::si_log(lexer *p, ghostcell *pgc)
{
    double loc[4] = {0.0,0.0,0.0,0.0}, all[4];

    for(int g : rsi_grids())
    {
        lexer *q = glex(g);
        sflow_momentum_SI *m = gsi(g);

        for(int ii=0; ii<q->knox; ++ii)
        for(int jj=0; jj<q->knoy; ++jj)
        if(rsi_leaf(g,ii,jj))
        loc[0] += m->WLk(ii,jj)*m->carea(q,ii,jj);

        // the native grid has summed its discharges over the ranks already
        if(g>=0)
        {
        loc[1] += m->Qin;
        loc[2] += m->Qout;
        loc[3] += m->vrelax;
        }
    }

    MPI_Allreduce(loc,all,4,MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);

    sflow_momentum_SI *m0 = psim0;

    if(p->mpirank==0)
    m0->silog<<p->count<<" "<<std::setprecision(10)<<p->simtime+p->dt<<" "<<p->dt<<" "<<std::setprecision(16)<<all[0]<<" "
             <<all[1]+m0->Qin<<" "<<all[2]+m0->Qout<<" "<<all[3]+m0->vrelax<<" "<<m0->psi->iter<<" "<<m0->wd_iter<<" "<<m0->wd_cells<<std::endl;

    if(p->mpirank==0 && (p->count%p->P12==0))
    {
    cout<<"SI eta ("<<(si_lv ? "all grids" : "multi-block")<<"): iter "<<m0->psi->iter<<"  time "<<std::setprecision(3)<<m0->psi->time;

    if(p->A229==1)
    cout<<"  wetdry iterations "<<m0->wd_iter<<"  dry cells "<<m0->wd_cells;

    cout<<endl;
    }
}

// the time step: the advective limit (and the explicit diffusion of A 212 1) over the cells of the blocks and the
// patches, as sflow_timestep_SI over level 0
void sflow_amr::si_timestep(lexer *p, ghostcell *pgc)
{
    const double cfl = p->N47;
    double cmin = 1.0e20, capw = 1.0e20;

    for(auto q : P)
    {
        sflow_amr_patch *c = SP(q);
        lexer *pp = c->pp;
        fdm2D *pb = c->b;
        for(int ii=EXT; ii<EXT+c->nx; ++ii)
        for(int jj=EY; jj<EY+c->ny; ++jj)
        if(pp->wet[lij(pp,ii,jj)]==1 && pp->flagslice4[lij(pp,ii,jj)]>0)
        {
            double sigma;

            if(pp->geo_curv==1)
            sigma = sflow_curv::sigma(pp,pb,ii,jj,0.0);

            else
            {
            sigma = fabs(pb->U(ii,jj))/pp->DXN[ii+marge];

            if(p->j_dir==1)
            sigma += fabs(pb->V(ii,jj))/pp->DYN[jj+marge];
            }

            // the factor of the advective limit (A 210 11: 2.5, A 220 2/3: 2, A 235: the flow Courant number; sflow_timestep_SI)
            sigma *= sflow_timestep_SI::flowfac_cell(p,sflow_timestep_SI::flowfac(p),pb->U(ii,jj),pb->V(ii,jj)*p->y_dir,pb->WL(ii,jj));

            if(sigma>1.0e-20)
            cmin = MIN(cmin,1.0/sigma);

            // the wave limit without A 228 > 0 with the cells of the patch (sflow_timestep_SI::wave_cap)
            if(p->A228<=0.0)
            {
            double dxc;

            if(pp->geo_curv==1)
            dxc = sqrt(2.0/MAX(sflow_curv::inv2(pp,ii,jj),1.0e-20));

            else
            dxc = (p->j_dir==1) ? MIN(pp->DXN[ii+marge],pp->DYN[jj+marge]) : pp->DXN[ii+marge];

            capw = MIN(capw,sflow_timestep_SI::wave_cap(p,dxc,pb->WL(ii,jj)));
            }

            // the explicit diffusion of the patches: A 212 1, and A 212 2 with the algebraic eddy viscosity (A 260 3/4)
            if(p->A212==1 || (p->A212==2 && (p->A260==3 || p->A260==4)))
            {
            double visc = p->W2 + pb->eddyv(ii,jj);

            if(p->A246==2 && pb->breaking(ii,jj)==1)
            visc += p->A250;

            if(p->A246==4)
            visc += pb->vb(ii,jj);

            const double lam = (pp->geo_curv==1) ? sflow_curv::inv2(pp,ii,jj)
                             : 1.0/(pp->DXN[ii+marge]*pp->DXN[ii+marge]) + p->y_dir/(pp->DYN[jj+marge]*pp->DYN[jj+marge]);

            cmin = MIN(cmin, 0.2/(visc*lam + 1.0e-20)/(2.0*cfl));
            }
        }
    }

    // X 10 3: the moving pressure travels at most about one cell of the patch per step (as sflow_timestep_SI)
    if(p->X10==3)
    for(auto q : P)
    {
        lexer *pp = SP(q)->pp;
        const double us = fabs(p->ufbi)/pp->DXM + p->y_dir*fabs(p->vfbi)/pp->DXM;

        if(us>1.0e-20)
        cmin = MIN(cmin,1.0/us);
    }

    const double dtp = pgc->globalmin(MIN(cfl*2.0*cmin,capw));

    if(p->N48>=1)
    p->dt = MIN(p->dt,dtp);

    p->dt = pgc->timesync(p->dt);
}
