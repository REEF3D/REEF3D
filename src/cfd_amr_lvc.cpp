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

#include"cfd_amr.h"
#include"reef3d_mpmd.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"heaviside.h"
#include"interface_width.h"
#include"cell_index.h"
#include"momentum_rk.h"
#include"pic_gfm.h"
#include"field4.h"
#include<cmath>
#include<cstdlib>
#include<fstream>
#include<iomanip>

//  F 69 with the mesh refinement (G 1, G 7 0): the local volume correction of the level set
//  (momentum_rk::levelset_volume_local) over the leaf cells of all grids.
//
//  At the start of the step H(phi) of every grid is kept (lvc_begin: the cells around the patches
//  filled from the coarser level first).  At the end of the step (lvc_correct) the volume of a
//  conservative transport of it: first-order upwind fluxes with the velocity of the transport of
//  each grid (ls_vel), summed over the leaf cells.  A face between two cells of the same grid takes
//  the flux of that grid.  At a patch edge the coarse leaf cell takes the fluxes of the fine faces
//  (the list cf, as a flux register): its own face to the covered parent is left out, so what leaves
//  the patch enters the coarse cell and the composite transport is conservative (G 40: over the
//  shadows to the rank of the coarse cell).  The difference to
//  the volume of the level set over the leaf cells is the water the step lost; it is put back where
//  the surface is curved, phi += lambda w h with w = min(|kappa| h, 1) of each grid, lambda by three
//  Newton steps on the composite volume, no correction with |lambda| > 0.5.  The cells next to an
//  open boundary and those the relaxation zones, the boundary values or the solids changed (on the
//  patches: their relaxation, patch_relax_phi), and 4 cells around them on their grid, are left out,
//  as on a uniform grid.  The covered cells take the mean of their children (restrict_level).

namespace
{
inline size_t lvc_asize(const lexer *q) { return (size_t)q->imax*q->jmax*q->kmax; }
}

// H(phi) of every grid at the start of the step (the interior and one cell around it)
void cfd_amr::lvc_begin(lexer *p)
{
    if(p->F69<=0 || bodies)
    return;

    const double t0 = MPI_Wtime();
    lvc_fill();

    lvc_hn.assign(npat+1,vector<double>());
    for(int g=-1; g<npat; ++g)
    {
        lexer *q = glex(g);
        field &f = gfd(g)->phi;
        vector<double> &h = lvc_hn[g+1];
        h.assign(lvc_asize(q),0.0);
        const int j0 = (q->j_dir==1) ? -1 : 0, j1 = (q->j_dir==1) ? q->knoy+1 : q->knoy;
        for(int i=-1; i<q->knox+1; ++i)
        for(int j=j0; j<j1; ++j)
        for(int k=-1; k<q->knoz+1; ++k)
        h[cell_index(q,i,j,k)] = heaviside(f(i,j,k),interface_width(q,f,i,j,k));
    }
    lvc_time += MPI_Wtime()-t0;
}

//  With subcycling (G 7 1) every step of a level has its own balance over the grids of that level, with the
//  routine of a uniform grid (momentum_rk::lvc_grids): level 0 in momentum_rk::levelset_finish, the patches
//  of a level l >= 1 here, together, at the start and at the end of each of their steps. The faces at the edge
//  of the patches take the flux of the patch with H(phi) of the cells around it from the coarser level at the
//  start of the step. The cells covered by the next finer level are not in the balance (their level set is
//  replaced by that of the finer level, water put back there would be lost). The coarser cells next to a patch
//  took their own flux: its difference to the sum of the fine ones over the two steps (lvc_flux, lvc_edge) goes
//  into the balance of the next step of the coarser level.
//
//  A level by itself cannot put back all of it: of a body of water on the edge of a patch one level has a small
//  part with little or no curved surface (no tip, or |lambda| > 0.5), and that step was not corrected (a block of
//  water falling through a patch: -3 to -4 %, at its two edges). In a closed domain (no cell left out on any
//  grid) the water at the end of the step of level 0 is that at its start: the difference, all that the levels
//  left and what went over the edges, is put back over the leaf cells of all levels (lvc_step_end).
void cfd_amr::lvc_cover(int l)
{
    vector<int> gs;
    if(l==0)
    gs.push_back(-1);
    else
    gs = lev[l];

    for(int g : gs)
    {
        vector<char> &c = gmom(g)->lvc_cov;
        c.clear();
        if(l==maxlev)
        continue;

        const lexer *q = glex(g);
        int og[3];
        goff(g,og);
        c.assign(lvc_asize(q),0);
        for(int i=0; i<q->knox; ++i)
        for(int j=0; j<q->knoy; ++j)
        for(int k=0; k<q->knoz; ++k)
        {
            const int I[3] = {i+og[0],j+og[1],k+og[2]};
            if(covered(l,I))
            c[cell_index(q,i,j,k)] = 1;
        }
    }
}

// the water through the faces at the edges of the patches into the coarser cells, upwind with H(phi) of the start of
// the step: fine: the faces of the patches of level l; else the coarse faces of level l at the patches of level l+1
void cfd_amr::lvc_flux(int l, double dt, bool fine)
{
    if(p0->F69<=0 || place || bodies)
    return;

    if((int)lvc_q.size()<=maxlev)
    lvc_q.resize(maxlev+1,0.0);

    const int lp = fine ? l : l+1;
    if(lp>maxlev)
    return;

    for(const cfd_amr_cf &F : cf)
    {
        if(glevel(F.pid)!=lp)
        continue;
        const lexer *qc = glex(F.gc);
        if(F.ci[0]<0 || F.ci[0]>=qc->knox || F.ci[1]<0 || F.ci[1]>=qc->knoy || F.ci[2]<0 || F.ci[2]>=qc->knoz)
        continue;
        if(qc->flagsf4[F.qc]<=0 || gmom(F.gc)->lvc_out(F.qc))
        continue;

        const lexer *qf = CP(F.pid)->pp;
        const double *dn[3] = {qf->DXN,qf->DYN,qf->DZN};
        double A = F.ap;
        for(int t=0; t<3; ++t)
        if(t!=F.d)
        A *= dn[t][F.fi[t]+marge];

        const double d = double(F.dir);
        if(fine)
        {
            momentum_rk *m = CP(F.pid)->pmom;
            const double v = m->ls_vel(CP(F.pid)->a,F.d)(F.ff[0],F.ff[1],F.ff[2]);
            lvc_q[lp] += d*v*(v*d>0.0 ? m->lvc_hs(F.qf) : m->lvc_hs(F.qm))*A*dt;
        }
        else
        {
            const double v = gmom(F.gface)->ls_vel(gfd(F.gface),F.d)(F.cf[0],F.cf[1],F.cf[2]);
            lvc_q[lp] -= d*v*(v*d>0.0 ? gmom(F.gp)->lvc_hs(F.qp) : gmom(F.gc)->lvc_hs(F.qc))*A*dt;
        }
    }
}

// after the two steps of the patches of level l
void cfd_amr::lvc_edge(int l)
{
    if(p0->F69<=0 || place || bodies)
    return;

    double v = lvc_q[l];
    lvc_q[l] = 0.0;
    MPI_Allreduce(MPI_IN_PLACE,&v,1,MPI_DOUBLE,MPI_SUM,reef3d_comm());

    if(l==1)
    mom0->lvc_add(v);
    else
    lvc_restl[l-1] += v;
}

// F 69 with subcycling in a closed domain: the water of all levels over the step of level 0 (see above)
void cfd_amr::lvc_step_begin()
{
    if(p0->F69<=0 || bodies)
    return;

    lvc_fill();
    vector<vector<char>> leaf;
    lvc_leaf(leaf);
    lvc_v0 = lvc_vol(leaf);
}

void cfd_amr::lvc_step_end()
{
    if(p0->F69<=0)
    return;

    if(bodies)
    {
        lvc_body_end();
        return;
    }

    lvc_fill();

    vector<vector<char>> leaf, ex(npat+1);
    lvc_leaf(leaf);

    double nex = 0.0;
    for(int g=-1; g<npat; ++g)
    {
        ex[g+1].assign(lvc_asize(glex(g)),0);
        for(int qq : lq[g+1])
        if(gmom(g)->lvc_out(qq))
        nex += 1.0;
    }
    MPI_Allreduce(MPI_IN_PLACE,&nex,1,MPI_DOUBLE,MPI_SUM,reef3d_comm());
    if(nex>0.5)
    return;

    // the balances of the levels start anew
    mom0->lvc_clear();
    std::fill(lvc_restl.begin()+1,lvc_restl.end(),0.0);

    // what is missing after the correction goes into the next step: with |lambda| > 0.5 a part only is put back (the
    // block on the edge of the patch, a few steps), and on cells longer than high the width of the interface moves with
    // the level set (as in momentum_rk::levelset_volume_local)
    const double Vt = lvc_v0 + lvc_restl[0];
    lvc_restl[0] = 0.0;
    double lam, V0;
    if(lvc_put(Vt-lvc_vol(leaf),leaf,ex,lam,V0,true))
    {
        lvc_fill();
        lvc_restl[0] = Vt - lvc_vol(leaf);
        lvc_covered_rovisc();
    }
}

// density and viscosity of the covered cells: the mean of their children as after every step of the patches
// (restrict_sub), not those of the mean level set (lvc_put); the coarser level steps with them
void cfd_amr::lvc_covered_rovisc()
{
    vector<std::function<field&(int)>> cells, none;
    cells.push_back([this](int g) -> field& { return gfd(g)->ro; });
    cells.push_back([this](int g) -> field& { return gfd(g)->visc; });
    for(int l=maxlev; l>=1; --l)
    restrict_level(l,cells,none);
    pgc0->start4(p0,a0->ro,1);
    pgc0->start4(p0,a0->visc,1);
}

// F 69 with floating bodies in a closed domain (driver_logic_cfd), G 7 0 and G 7 1: the water outside of the hulls,
// over the leaf cells of all levels, is that after the first step (lvc_vt, in the checkpoints).  What a step lost
// is put back at its end (lvc_put), not in the cells of a hull; without a tip or with |lambda| > 0.5 the rest later.
// The volume of the hull on the grid changes by a little as it moves, in both directions: against a fixed volume
// that does not add up.  No balance per level: the levels hold the hull at different poses during a step
void cfd_amr::lvc_body_end()
{
    lvc_fill();

    vector<vector<char>> leaf, ex(npat+1);
    lvc_leaf(leaf);

    // the share of the cells outside of the hulls
    lvc_sh.assign(npat+1,vector<double>());
    for(int g=-1; g<npat; ++g)
    {
        const size_t n = lvc_asize(glex(g));
        const field &b = gfd(g)->fbh4;
        ex[g+1].assign(n,0);
        lvc_sh[g+1].resize(n);
        for(size_t q=0; q<n; ++q)
        lvc_sh[g+1][q] = 1.0 - MAX(MIN(b.V[q],1.0),0.0);

        // not at the hull: the surface bends there without a tip, and moved there in calm water with every small
        // change of the volume of the hull on the grid (a box next to a gate: 0.7 m/s instead of 0.1)
        const lexer *q = glex(g);
        const int nh = 3, nj = (q->j_dir==1) ? nh : 0;
        for(int qq : lq[g+1])
        {
            const int jk = q->jmax*q->kmax, r2 = qq%jk;
            const int i = qq/jk + q->imin, j = r2/q->kmax + q->jmin, k = r2%q->kmax + q->kmin;
            bool hull = false;
            for(int ii=MAX(i-nh,-1); ii<=MIN(i+nh,q->knox) && !hull; ++ii)
            for(int jj=MAX(j-nj,(q->j_dir==1) ? -1 : 0); jj<=MIN(j+nj,(q->j_dir==1) ? q->knoy : q->knoy-1) && !hull; ++jj)
            for(int kk=MAX(k-nh,-1); kk<=MIN(k+nh,q->knoz) && !hull; ++kk)
            if(lvc_sh[g+1][cell_index(q,ii,jj,kk)]<1.0)
            hull = true;
            ex[g+1][qq] = hull ? 1 : 0;
        }
    }

    const double V = lvc_vol(leaf);
    double lam, V0;
    if(lvc_vt<0.0)
    lvc_vt = V;
    else if(lvc_put(lvc_vt-V,leaf,ex,lam,V0,true) && sub)
    lvc_covered_rovisc();

    lvc_sh.clear();
}

double cfd_amr::lvc_vol(const vector<vector<char>> &leaf)
{
    double v = 0.0;
    for(int g=-1; g<npat; ++g)
    {
        lexer *q = glex(g);
        field &f = gfd(g)->phi;
        for(int qq : lq[g+1])
        {
            if(!leaf[g+1][qq])
            continue;
            const int jk = q->jmax*q->kmax;
            const int i = qq/jk + q->imin, r2 = qq%jk;
            const int j = r2/q->kmax + q->jmin, k = r2%q->kmax + q->kmin;
            v += q->DXN[i+marge]*q->DYN[j+marge]*q->DZN[k+marge]*heaviside(f.V[qq],interface_width(q,f,i,j,k))*lvc_share(g,qq);
        }
    }
    MPI_Allreduce(MPI_IN_PLACE,&v,1,MPI_DOUBLE,MPI_SUM,reef3d_comm());
    return v;
}

// the level set of the cells around the patches (the curvature and the interface width of the cells at the edges)
void cfd_amr::lvc_fill()
{
    pgc0->start4(p0,a0->phi,gcval_phi);
    vector<fspec> fk;
    fk.push_back({CELL,0,[this](int g) -> field& { return gfd(g)->phi; }});
    for(int l=1; l<=maxlev; ++l)
    fill(l,fk);
}

// the leaf cells of the fluid: a row of the composite projection, not a solid of the direct forcing
void cfd_amr::lvc_leaf(vector<vector<char>> &leaf)
{
    leaf.resize(npat+1);
    for(int g=-1; g<npat; ++g)
    {
        lexer *q = glex(g);
        leaf[g+1].assign(lvc_asize(q),0);
        for(int qq : lq[g+1])
        if(q->flagsf4[qq]>0)
        leaf[g+1][qq] = 1;
    }
}

void cfd_amr::lvc_level_begin(int l)
{
    if(p0->F69<=0 || bodies)
    return;

    lvc_cover(l);
    for(int id : lev[l])
    CP(id)->pmom->lvc_start(CP(id)->pp,CP(id)->a);
}

// after the reinitialisation of the last stage s of the step
void cfd_amr::lvc_level(int l, int s)
{
    if(p0->F69<=0 || bodies)
    return;

    // the cells around the patches at the end of the step (the curvature at the edges)
    auto refill = [&]()
    {
        const int tp = tl_phi;
        vector<fspec> fo(1);
        fo[0].type = CELL;
        fo[0].mode = 0;
        fo[0].f = [this,l,s,tp](int g) -> field& { return glevel(g)==l ? gmom(g)->amr_phi_out(s) : tsf(g,tp); };
        fill(l,fo);
    };

    auto sum = [](double v)
    {
        MPI_Allreduce(MPI_IN_PLACE,&v,1,MPI_DOUBLE,MPI_SUM,reef3d_comm());
        return v;
    };

    refill();

    vector<momentum_rk::lvc_grid> G;
    for(int id : lev[l])
    G.push_back({CP(id)->pmom,CP(id)->pp,CP(id)->a,&CP(id)->pmom->amr_phi_out(s)});

    if(!momentum_rk::lvc_grids(G,sum,lvc_restl[l]))
    return;

    refill();
    for(momentum_rk::lvc_grid &g : G)
    {
        cfd_amr_scope ps(pgc0,g.a,a0);
        pgc0->start4(g.p,*g.f,gcval_phi);
    }

    double V = 0.0, dV = 0.0;
    for(momentum_rk::lvc_grid &g : G)
    g.m->lvc_volume(g.p,*g.f,0.0,V,dV);
    lvc_restl[l] -= sum(V);
}

// the loss of the step against the conservative transport of H(phi), put back where the surface is curved
void cfd_amr::lvc_correct(lexer *p, ghostcell *pgc)
{
    if(p->F69>0 && bodies)
    {
        lvc_body_end();
        return;
    }

    if(p->F69<=0 || (int)lvc_hn.size()!=npat+1)
    return;

    const int ng = npat+1;
    const double t0 = MPI_Wtime();

    // the level set of the end of the step around the patches (the curvature and the interface
    // width of the cells at the patch edges)
    lvc_fill();

    // per grid: the leaf cells and the cells left out
    vector<vector<char>> leaf, ex(ng);
    lvc_leaf(leaf);

    for(int g=-1; g<npat; ++g)
    {
        lexer *q = glex(g);
        fdm *a = gfd(g);
        momentum_rk *m = gmom(g);
        field &U = m->ls_vel(a,0), &V = m->ls_vel(a,1), &W = m->ls_vel(a,2);
        const bool y = q->j_dir==1;
        vector<char> &E = ex[g+1];
        E.assign(lvc_asize(q),0);

        auto out = [&](int ii, int jj, int kk) { return q->flag4[cell_index(q,ii,jj,kk)]<0 && !pic_gfm_fluid(q,ii,jj,kk); };
        for(int i=0; i<q->knox; ++i)
        for(int j=0; j<q->knoy; ++j)
        for(int k=0; k<q->knoz; ++k)
        {
            const int qq = cell_index(q,i,j,k);
            if((out(i-1,j,k) && fabs(U(i-1,j,k))>0.0) || (out(i+1,j,k) && fabs(U(i,j,k))>0.0)
            || (out(i,j,k-1) && fabs(W(i,j,k-1))>0.0) || (out(i,j,k+1) && fabs(W(i,j,k))>0.0)
            || (y && ((out(i,j-1,k) && fabs(V(i,j-1,k))>0.0) || (out(i,j+1,k) && fabs(V(i,j,k))>0.0))))
            E[qq] = 1;

            // (not in the solids of the direct forcing: momentum_rk::levelset_volume_local)
            if(q->flagsf4[qq]>0 && m->lvc_changed(qq))
            E[qq] = 1;
        }
        for(int it=0; it<4; ++it)
        {
            vector<char> e2 = E;
            for(int i=0; i<q->knox; ++i)
            for(int j=0; j<q->knoy; ++j)
            for(int k=0; k<q->knoz; ++k)
            {
                const int qq = cell_index(q,i,j,k);
                if(E[qq])
                continue;
                bool nb = (i>0 && E[cell_index(q,i-1,j,k)]) || (i<q->knox-1 && E[cell_index(q,i+1,j,k)])
                       || (k>0 && E[cell_index(q,i,j,k-1)]) || (k<q->knoz-1 && E[cell_index(q,i,j,k+1)]);
                if(y)
                nb = nb || (j>0 && E[cell_index(q,i,j-1,k)]) || (j<q->knoy-1 && E[cell_index(q,i,j+1,k)]);
                if(nb)
                e2[qq] = 1;
            }
            E.swap(e2);
        }
    }

    // the conservative transport and the volume now over the leaf cells not left out
    double s[5] = {0.0,0.0,0.0,0.0,0.0};    // Vt, Vn, Vr, the fine fluxes into the coarse cells, the cells left out
    for(int g=-1; g<npat; ++g)
    {
        lexer *q = glex(g);
        fdm *a = gfd(g);
        momentum_rk *m = gmom(g);
        field &U = m->ls_vel(a,0), &V = m->ls_vel(a,1), &W = m->ls_vel(a,2);
        field &f = a->phi;
        const vector<double> &Hn = lvc_hn[g+1];
        const bool y = q->j_dir==1;
        const int l = glevel(g);
        int og[3];
        goff(g,og);

        // a neighbour covered by a finer patch: the face is one of the patch edge, its flux from the
        // fine faces (cf below)
        auto cov = [&](int ii, int jj, int kk)
        {
            const int I[3] = {ii+og[0],jj+og[1],kk+og[2]};
            return in_domain(l,I) && covered(l,I);
        };
        // a face to a cell of a solid of the direct forcing closed; around the grid open (the ghost
        // values: in- and outflow, the cells around a patch)
        auto op = [&](int ii, int jj, int kk)
        {
            if(ii<0 || ii>=q->knox || jj<0 || jj>=q->knoy || kk<0 || kk>=q->knoz)
            return true;
            return q->flagsf4[cell_index(q,ii,jj,kk)]>0;
        };
        auto up = [&](double u, double hl, double hr, bool open) { return open ? u*(u>0.0 ? hl : hr) : 0.0; };
        auto H = [&](int ii, int jj, int kk) { return Hn[cell_index(q,ii,jj,kk)]; };

        for(int qq : lq[g+1])
        {
            if(!leaf[g+1][qq])
            continue;
            if(ex[g+1][qq])
            {
                s[4] += 1.0;
                continue;
            }
            const int jk = q->jmax*q->kmax;
            const int i = qq/jk + q->imin, r2 = qq%jk;
            const int j = r2/q->kmax + q->jmin, k = r2%q->kmax + q->kmin;

            const double dx = q->DXN[i+marge], dy = q->DYN[j+marge], dz = q->DZN[k+marge];
            double div = 0.0;
            if(!cov(i+1,j,k))
            div += up(U(i,j,k),H(i,j,k),H(i+1,j,k),op(i+1,j,k))/dx;
            if(!cov(i-1,j,k))
            div -= up(U(i-1,j,k),H(i-1,j,k),H(i,j,k),op(i-1,j,k))/dx;
            if(!cov(i,j,k+1))
            div += up(W(i,j,k),H(i,j,k),H(i,j,k+1),op(i,j,k+1))/dz;
            if(!cov(i,j,k-1))
            div -= up(W(i,j,k-1),H(i,j,k-1),H(i,j,k),op(i,j,k-1))/dz;
            if(y)
            {
            if(!cov(i,j+1,k))
            div += up(V(i,j,k),H(i,j,k),H(i,j+1,k),op(i,j+1,k))/dy;
            if(!cov(i,j-1,k))
            div -= up(V(i,j-1,k),H(i,j-1,k),H(i,j,k),op(i,j-1,k))/dy;
            }

            const double vol = dx*dy*dz;
            s[0] += vol*(H(i,j,k) - p->dt*div);
            s[1] += vol*heaviside(f(i,j,k),interface_width(q,f,i,j,k));
            s[2] += vol*m->lvc_dr(qq);
        }
    }

    // the coarse leaf cells at the patch edges: the flux of the fine faces (the coarse cell at +dir of
    // the face: its outward flux -dir u H A)
    // (G 40: the coarse cells of the shadows collect them for the ranks that hold the cells, as sc_reflux)
    vector<vector<double>> fc;
    if(place)
    {
        fc.resize(P.size()+1);
        for(int g=-1; g<(int)P.size(); ++g)
        if(g<0 || is_shadow(g))
        fc[g+1].assign(lvc_asize(glex(g)),0.0);
    }

    for(size_t n=0; n<cf.size(); ++n)
    {
        const cfd_amr_cf &F = cf[n];
        const bool sh = is_shadow(F.gc);
        if(!sh)
        {
            lexer *qc = glex(F.gc);
            if(F.ci[0]<0 || F.ci[0]>=qc->knox || F.ci[1]<0 || F.ci[1]>=qc->knoy || F.ci[2]<0 || F.ci[2]>=qc->knoz)
            continue;
            if(!leaf[F.gc+1][F.qc] || ex[F.gc+1][F.qc])
            continue;
        }

        lexer *qf = CP(F.pid)->pp;
        fdm *af = CP(F.pid)->a;
        const double *dn[3] = {qf->DXN,qf->DYN,qf->DZN};
        double A = F.ap;
        for(int t=0; t<3; ++t)
        if(t!=F.d)
        A *= dn[t][F.fi[t]+marge];

        field &uf = CP(F.pid)->pmom->ls_vel(af,F.d);
        const double vf = uf(F.ff[0],F.ff[1],F.ff[2]);
        const vector<double> &Hf = lvc_hn[F.pid+1];
        const double hup = (vf*double(F.dir)>0.0) ? Hf[F.qf] : Hf[F.qm];
        const double fl = double(F.dir)*vf*hup*A*p->dt;
        if(sh)
        {
            fc[F.gc+1][F.qc] += fl;
            continue;
        }
        s[0] += fl;
        s[3] += fl;
    }

    if(place)
    {
        auto tab = [&fc](int, int g) -> double* { return fc[g+1].data(); };
        cplan_run(pu_cc,1,tab,tab,true);
        for(int qq : lq[0])
        if(leaf[0][qq] && !ex[0][qq])
        {
            s[0] += fc[0][qq];
            s[3] += fc[0][qq];
        }
    }
    MPI_Allreduce(MPI_IN_PLACE,s,5,MPI_DOUBLE,MPI_SUM,reef3d_comm());

    // the volume the step lost (the change by the relaxation, the boundary values and the solids not counted)
    const double dVl = s[0] - s[1] + s[2];

    double lam, V0;
    const bool ok = lvc_put(dVl,leaf,ex,lam,V0,false);

    // REEF3D_AMR_LVC=1 in the environment (a diagnostic): per step the composite volume, the loss,
    // the part of the fine fluxes at the patch edges, lambda, the leaf cells left out
    static const bool diag = (getenv("REEF3D_AMR_LVC")!=nullptr && atoi(getenv("REEF3D_AMR_LVC"))==1);
    if(diag && p->mpirank==0)
    {
        static bool first = true;
        std::ofstream o("REEF3D_CFD_AMR_lvc.dat", first ? std::ios::trunc : std::ios::app);
        if(first)
        o<<"# count simtime dt V_leaf dV_loss dV_relax dt_Q_edges lambda corrected n_left_out time_F69[s]"<<std::endl;
        first = false;
        o<<std::setprecision(12)<<p->count<<" "<<p->simtime<<" "<<p->dt<<" "<<V0<<" "<<dVl<<" "<<s[2]<<" "<<s[3]
         <<" "<<lam<<" "<<(ok ? 1 : 0)<<" "<<s[4]<<" "<<lvc_time+MPI_Wtime()-t0<<std::endl;
    }

    lvc_time += MPI_Wtime()-t0;
}

// dVl put back over the leaf cells of all grids that are not left out (ex): the weights, lambda, the covered cells.
// part: with |lambda| > 0.5 as much of it as 0.5 gives. false: not corrected
bool cfd_amr::lvc_put(double dVl, const vector<vector<char>> &leaf, const vector<vector<char>> &ex, double &lam, double &V0, bool part)
{
    const int ng = npat+1;

    // the weights: min(|kappa| h, 1) h in the interface band of the leaf cells not left out
    vector<vector<double>> wh(ng);
    int tip = 0;    // a tip on any grid
    for(int g=-1; g<npat; ++g)
    {
        lexer *q = glex(g);
        field &f = gfd(g)->phi;
        const bool y = q->j_dir==1;
        vector<double> &w = wh[g+1];
        w.assign(lvc_asize(q),0.0);
        for(int qq : lq[g+1])
        {
            if(!leaf[g+1][qq] || ex[g+1][qq] || lvc_share(g,qq)<1.0)
            continue;
            const int jk = q->jmax*q->kmax;
            const int i = qq/jk + q->imin, r2 = qq%jk;
            const int j = r2/q->kmax + q->jmin, k = r2%q->kmax + q->kmin;
            const double eps = interface_width(q,f,i,j,k);
            if(fabs(f(i,j,k))>=eps)
            continue;
            const double dx = q->DXN[i+marge], dz = q->DZN[k+marge], dy = q->DYN[j+marge];
            const double fx = (f(i+1,j,k)-f(i-1,j,k))/(2.0*dx), fz = (f(i,j,k+1)-f(i,j,k-1))/(2.0*dz);
            const double fxx = (f(i+1,j,k)-2.0*f(i,j,k)+f(i-1,j,k))/(dx*dx), fzz = (f(i,j,k+1)-2.0*f(i,j,k)+f(i,j,k-1))/(dz*dz);
            const double fxz = (f(i+1,j,k+1)-f(i+1,j,k-1)-f(i-1,j,k+1)+f(i-1,j,k-1))/(4.0*dx*dz);
            double fy = 0.0, fyy = 0.0, fxy = 0.0, fyz = 0.0;
            if(y)
            {
                fy = (f(i,j+1,k)-f(i,j-1,k))/(2.0*dy);
                fyy = (f(i,j+1,k)-2.0*f(i,j,k)+f(i,j-1,k))/(dy*dy);
                fxy = (f(i+1,j+1,k)-f(i+1,j-1,k)-f(i-1,j+1,k)+f(i-1,j-1,k))/(4.0*dx*dy);
                fyz = (f(i,j+1,k+1)-f(i,j+1,k-1)-f(i,j-1,k+1)+f(i,j-1,k-1))/(4.0*dy*dz);
            }
            const double g2 = fx*fx + fy*fy + fz*fz;
            if(g2<1.0e-12)
            continue;
            const double num = fxx*(fy*fy+fz*fz) + fyy*(fx*fx+fz*fz) + fzz*(fx*fx+fy*fy) - 2.0*(fx*fy*fxy + fx*fz*fxz + fy*fz*fyz);
            const double h = y ? cbrt(dx*dy*dz) : sqrt(dx*dz);
            const double kap = fabs(num)/pow(g2,1.5);
            w[qq] = MIN(kap*h,1.0)*h;
            if(momentum_rk::lvc_tip(kap*h))
            tip = 1;
        }
    }

    MPI_Allreduce(MPI_IN_PLACE,&tip,1,MPI_INT,MPI_MAX,reef3d_comm());

    // lambda: the composite volume of phi + lambda w h (all leaf cells) equal to that now plus the loss
    auto vol_lam = [&](double lam, double &Vl, double &dV)
    {
        double t[2] = {0.0,0.0};
        for(int g=-1; g<npat; ++g)
        {
            lexer *q = glex(g);
            field &f = gfd(g)->phi;
            const vector<double> &w = wh[g+1];
            for(int qq : lq[g+1])
            {
                if(!leaf[g+1][qq])
                continue;
                const int jk = q->jmax*q->kmax;
                const int i = qq/jk + q->imin, r2 = qq%jk;
                const int j = r2/q->kmax + q->jmin, k = r2%q->kmax + q->kmin;
                const double vol = q->DXN[i+marge]*q->DYN[j+marge]*q->DZN[k+marge]*lvc_share(g,qq);
                const double eps = interface_width(q,f,i,j,k);
                const double ph = f.V[qq] + lam*w[qq];
                t[0] += vol*heaviside(ph,eps);
                if(w[qq]>0.0)
                t[1] += vol*w[qq]*heaviside_delta(ph,eps);
            }
        }
        MPI_Allreduce(MPI_IN_PLACE,t,2,MPI_DOUBLE,MPI_SUM,reef3d_comm());
        Vl = t[0];
        dV = t[1];
    };

    double dV0;
    vol_lam(0.0,V0,dV0);
    const double Vt0 = V0 + dVl;
    lam = 0.0;
    bool ok = true;
    for(int it=0; it<3; ++it)
    {
        double Vl, dV;
        if(it==0)
        {
        Vl = V0;
        dV = dV0;
        }
        else
        vol_lam(lam,Vl,dV);
        if(dV<=1.0e-30)
        {
        ok = false;
        break;
        }
        lam += (Vt0-Vl)/dV;
    }

    if(part)
    lam = MAX(MIN(lam,0.5),-0.5);

    // a lambda beyond 0.5: the loss cannot be put back where the surface is curved; no correction. Nor without a tip
    // (momentum_rk::lvc_tip)
    if(fabs(lam)>0.5 || tip==0)
    ok = false;

    if(!ok)
    return false;

    for(int g=-1; g<npat; ++g)
    {
        field &f = gfd(g)->phi;
        const vector<double> &w = wh[g+1];
        for(int qq : lq[g+1])
        if(w[qq]>0.0)
        f.V[qq] += lam*w[qq];
    }

    // the covered cells: the mean of their children, finest first
    {
        vector<std::function<field&(int)>> cells, none;
        cells.push_back([this](int g) -> field& { return gfd(g)->phi; });
        for(int l=maxlev; l>=1; --l)
        restrict_level(l,cells,none);
    }

    // density and viscosity of all grids (the ghost cells of level 0 with them)
    rovisc_all();
    return true;
}
