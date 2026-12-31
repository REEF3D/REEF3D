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

#ifndef SFLOW_DEVICE_TURB_KERNELS_H_
#define SFLOW_DEVICE_TURB_KERNELS_H_

//  The turbulence models of SFLOW (A 260) and the horizontal diffusion with their eddy viscosity on a device: a third
//  kernel text in the way of sflow_device_si_kernels.h, which includes it (sfl_par and the helpers are those of the two
//  before it).
//
//    stu_grad      the gradients of U and V of the cells (sflow_curv::grad5; Cartesian: sflow_ediff::algebraic_eddyv), a
//                  neighbour that is dry or no fluid with the value of the cell
//    stu_alg       A 260 3, 4: the algebraic eddy viscosity of the stage (sflow_ediff::algebraic_eddyv: with A 212 1 on a
//                  curvilinear grid) or of the end of the step (sflow_turb_prandtl, sflow_turb_parabolic)
//    stu_dexp      A 212 1: the explicit diffusion of the Cartesian grid (sflow_ediff, sflow_diffusion_flux.h)
//    stu_dcurv     A 212 1: ... of the curvilinear grid (sflow_ediff::curv_stress)
//    stu_dcset     A 212 2: the rows of the implicit diffusion of the curvilinear grid (sflow_idiff::curv_diff, diff_w)
//    stu_src       A 260 1, 2: production, shear velocity, k and eps (omega) of cells without turbulence, k and eps of t^n
//    stu_rate      A 260 1: eps/k of the sinks, for both equations of a pass
//    stu_rmax1/2   ... the largest sink over the step: one pass is enough below 0.1 (sflow_turb_ke_IM1::start)
//    stu_row       the row of k (P.dc 1) or eps, omega (P.dc 2) of a cell: implicit upwind convection, diffusion, sources
//    stu_rb        a half sweep of red-black Gauss-Seidel for the rows
//    stu_visc      the eddy viscosity from k and eps (omega)
//    stu_red       for the host, per SFL_RB cells of a row: the largest viscosity, viscosity over the square of the cell
//                  size (the time step with A 212 1), transport over sink and 1/dt (the sweeps of the next step)
//
//  The constants of the models in cn (TUA_CN): 0 cmu, 1 ce1, 2 ce2, 3 ceg (A 264), 4 sigma of k, 5 of eps or omega,
//  6 the limiter (A 263, T 31), 7 alpha, 8 beta of omega, 9 the lower limit of the eddy viscosity, 10 0.4 A 261, 11 A 262

#define SFL_DEVICE_SOURCE_TU(...)                                            \
    static const char *const sfl_tu_kernel_source = #__VA_ARGS__;            \
    namespace sfk32 { __VA_ARGS__ }                                          \
    namespace sfk64 { __VA_ARGS__ }

SFL_DEVICE_SOURCE_TU(

SFL_INL int stu_fluid(const device sfl_u8 *fl, const device sfl_u8 *wet, int k)
{
    return (int(fl[k])==1 && int(wet[k])==1) ? 1 : 0;
}

//  the viscosity of a cell: molecular, eddy, breaking (sflow_dflux::nu)
SFL_INL sfr stu_nu(const sfl_par P, const device sfr *nut, const device sfl_u8 *brk, int k)
{
    return P.nu + nut[k] + ((P.nub>0.0f && int(brk[k])>0) ? P.nub : 0.0f);
}

//  1/dx^2 + 1/dy^2 of cell k at i, j (sflow_dflux::inv2)
SFL_INL sfr stu_inv2(int i, int j, const device sfr *rdx, const device sfr *rdy)
{
    return rdx[i+3]*rdx[i+3] + rdy[j+3]*rdy[j+3];
}

SFL_INL sfr stu_cinv2(const sfl_par P, int k, const device sfr *met)
{
    const sfr a1 = 0.5f*(met[7*k+2] + met[7*(k-P.nj)+2]), a2 = 0.5f*(met[7*k+5] + met[7*(k-1)+5]);
    return (a1*a1 + a2*a2)/(met[7*k+6]*met[7*k+6]);
}

//  ... in the fluxes. Explicit (A 212 1, P.nux 1): the breaking part up to the limit of the step (sflow_dflux::nu)
SFL_INL sfr stu_nuf(const sfl_par P, const device sfr *nut, const device sfl_u8 *brk, int k, sfr lam)
{
    if(P.nux==0 || !(P.nub>0.0f) || int(brk[k])==0)
    return stu_nu(P,nut,brk,k);

    const sfr v = P.nu + nut[k];
    const sfr l = 0.2001f/(P.dt*lam) - v;
    return v + (P.nub<l ? P.nub : sfl_max(l,0.0f));
}

//  gradient of f from the differences over two cells along i and j
SFL_INL sis_v2 stu_g(const sfl_par P, int q, int i, int j, sfr fe, sfr fn, const device sfr *dpx, const device sfr *dpy,
                     const device sfr *cg)
{
    sis_v2 g;

    if(P.curv!=0)
    {
        const sfr det = cg[7*q+6];
        g.x = det!=0.0f ? (fe*cg[7*q+5] - cg[7*q+3]*fn)/det : 0.0f;
        g.y = det!=0.0f ? (cg[7*q+2]*fn - fe*cg[7*q+4])/det : 0.0f;
    }
    else
    {
        g.x = fe/(dpx[i+3] + dpx[i+2]);
        g.y = fn/(dpy[j+3] + dpy[j+2]);
    }

    return g;
}

//  gr: u_x u_y v_x v_y of a wet fluid cell, 0 otherwise; the cells and one layer around them
SFL_INL void stu_grad(const sfl_par P, int jj, int ii, const device sfr *U, const device sfr *V, const device sfl_u8 *wet,
                      const device sfl_u8 *fl, const device sfr *dpx, const device sfr *dpy, const device sfr *cg,
                      device sfr *gr)
{
    const int i = ii-1;
    const int j = jj-1;
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);

    if(stu_fluid(fl,wet,q)==0)
    {
        gr[4*q] = gr[4*q+1] = gr[4*q+2] = gr[4*q+3] = 0.0f;
        return;
    }

    const int e = stu_fluid(fl,wet,q+nj)==1 ? q+nj : q, w = stu_fluid(fl,wet,q-nj)==1 ? q-nj : q;
    const int n = stu_fluid(fl,wet,q+1)==1 ? q+1 : q, s = stu_fluid(fl,wet,q-1)==1 ? q-1 : q;
    const sis_v2 a = stu_g(P,q,i,j,U[e]-U[w],U[n]-U[s],dpx,dpy,cg);
    const sis_v2 b = stu_g(P,q,i,j,V[e]-V[w],V[n]-V[s],dpx,dpy,cg);

    gr[4*q] = a.x;
    gr[4*q+1] = a.y;
    gr[4*q+2] = b.x;
    gr[4*q+3] = b.y;
}

//  the velocity normal to the x-face between cell q and q+nj (i: the cell q), to the y-face between q and q+1
//  (sflow_momentum_func::face_velocities): the mean of two wet cells, 0 at a wall and next to a dry cell, the ghost value
//  at an inflow side, the mean with it at the other open sides
SFL_INL sfr stu_pface(const sfl_par P, int q, int i, const device sfr *U, const device sfl_u8 *wet, const device sfl_u8 *fl,
                      const device sfr *edx)
{
    const int nj = P.nj;

    if(int(fl[q])==1 && int(fl[q+nj])==1)
    return (int(wet[q])==1 && int(wet[q+nj])==1) ? 0.5f*(U[q] + U[q+nj]) : 0.0f;

    const int lo = i==-1 ? 1 : 0;
    const int s = lo==1 ? P.oxm : (i==P.nx-1 ? P.oxp : 0);
    const int c = lo==1 ? q+nj : q;

    if(s==0 || int(fl[c])==0)
    return 0.0f;

    //  the cell j along the edge
    const int k = sfl_kind(s,edx,(lo==1 ? 0 : 5*P.ny) + q - (i+3)*nj - 3);

    if(k==0)
    return 0.0f;

    if(k==2)
    return lo==1 ? U[q] : U[q+nj];

    return int(wet[c])==1 ? 0.5f*(U[q] + U[q+nj]) : 0.0f;
}

SFL_INL sfr stu_qface(const sfl_par P, int q, int j, const device sfr *V, const device sfl_u8 *wet, const device sfl_u8 *fl,
                      const device sfr *edy)
{
    if(int(fl[q])==1 && int(fl[q+1])==1)
    return (int(wet[q])==1 && int(wet[q+1])==1) ? 0.5f*(V[q] + V[q+1]) : 0.0f;

    const int lo = j==-1 ? 1 : 0;
    const int s = lo==1 ? P.oym : (j==P.ny-1 ? P.oyp : 0);
    const int c = lo==1 ? q+1 : q;

    if(s==0 || int(fl[c])==0)
    return 0.0f;

    const int k = sfl_kind(s,edy,(lo==1 ? 0 : 5*P.nx) + (q - j - 3)/P.nj - 3);

    if(k==0)
    return 0.0f;

    if(k==2)
    return lo==1 ? V[q] : V[q+1];

    return int(wet[c])==1 ? 0.5f*(V[q] + V[q+1]) : 0.0f;
}

//  A 260 3 (P.tu 3): (0.4 A 261 h)^2 |S|, 4: A 262 u* h.  P.tud 1: of the stage, from the gradients gr; 0: of the end of
//  the step, on the Cartesian grid from the face velocities, where the faces of both sides are inside the grid
SFL_INL void stu_alg(const sfl_par P, int jj, int ii, const device sfr *eta, const device sfr *el, const device sfr *dep,
                     const device sfl_u8 *wet, const device sfl_u8 *fl, const device sfr *U, const device sfr *V,
                     const device sfr *rdx, const device sfr *rdy, const device sfr *dpx, const device sfr *dpy,
                     const device sfr *ks2, const device sfr *gr, const device sfr *cn, device sfr *nut,
                     const device sfr *edx, const device sfr *edy)
{
    const int i = ii-1;
    const int j = jj-1;
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);

    if(int(fl[q])==0)
    return;

    if(int(wet[q])==0)
    {
        nut[q] = 0.0f;
        return;
    }

    const sfr h = sfl_wl(eta[q],el[q],dep[q]);

    if(P.tu==4)
    {
        const sfr cf = ks2[2*q]/sfl_cbrt(sfl_max(h,1.0e-6f));
        nut[q] = cn[11]*sfl_sqrt(cf*(U[q]*U[q] + V[q]*V[q]))*h;
        return;
    }

    sfr ux = gr[4*q], uy = gr[4*q+1], vx = gr[4*q+2], vy = gr[4*q+3];

    if(P.tud==0 && P.curv==0)
    {
        ux = uy = vx = vy = 0.0f;

        if(int(fl[q+nj])==1 && int(fl[q-nj])==1)
        ux = (stu_pface(P,q,i,U,wet,fl,edx) - stu_pface(P,q-nj,i-1,U,wet,fl,edx))*rdx[i+3];

        if(int(fl[q+1])==1 && int(fl[q-1])==1)
        vy = (stu_qface(P,q,j,V,wet,fl,edy) - stu_qface(P,q-1,j-1,V,wet,fl,edy))*rdy[j+3];

        int a = 1;

        for(int c=-1; c<=1; ++c)
        a = (int(fl[q+c*nj+1])==1 && int(fl[q+c*nj-1])==1) ? a : 0;

        if(a==1)
        uy = 0.5f*((stu_pface(P,q+1,i,U,wet,fl,edx) + stu_pface(P,q+1-nj,i-1,U,wet,fl,edx))
                 - (stu_pface(P,q-1,i,U,wet,fl,edx) + stu_pface(P,q-1-nj,i-1,U,wet,fl,edx)))/(dpy[j+3] + dpy[j+2]);

        a = 1;

        for(int c=-1; c<=1; ++c)
        a = (int(fl[q+nj+c])==1 && int(fl[q-nj+c])==1) ? a : 0;

        if(a==1)
        vx = 0.5f*((stu_qface(P,q+nj,j,V,wet,fl,edy) + stu_qface(P,q+nj-1,j-1,V,wet,fl,edy))
                 - (stu_qface(P,q-nj,j,V,wet,fl,edy) + stu_qface(P,q-nj-1,j-1,V,wet,fl,edy)))/(dpx[i+3] + dpx[i+2]);
    }

    const sfr l = cn[10]*h;
    nut[q] = l*l*sfl_sqrt(2.0f*ux*ux + 2.0f*vy*vy + (uy+vx)*(uy+vx));
}

//  (h nu) of the face between cell q and its neighbour k (sflow_dflux::hnu)
SFL_INL sfr stu_hnu(const sfl_par P, int q, int k, sfr hp, const device sfr *eta, const device sfr *el,
                    const device sfr *dep, const device sfl_u8 *wet, const device sfl_u8 *fl, const device sfr *nut,
                    const device sfl_u8 *brk, sfr lq, sfr lk)
{
    const sfr nq = stu_nuf(P,nut,brk,q,lq);

    if(int(fl[k])==0)
    return nq*hp;

    if(int(wet[k])==0)
    return 0.0f;

    const sfr hn = sfl_wl(eta[k],el[k],dep[k]);
    return 0.5f*(nq + stu_nuf(P,nut,brk,k,lk))*(hp<hn ? hp : hn);
}

//  A 212 1, Cartesian grid: the force of the diffusion on the momentum of the cell, component P.dc (3: W H).  P.tud 0: the
//  stage momentum mh with it over the step into md; 1: the force alone into md, 2: added to md
SFL_INL void stu_dexp(const sfl_par P, int j, int i, const device sfr *eta, const device sfr *el, const device sfr *dep,
                      const device sfl_u8 *wet, const device sfl_u8 *fl, const device sfr *U, const device sfr *V,
                      const device sfr *rdx, const device sfr *rdy, const device sfr *dpx, const device sfr *dpy,
                      const device sfr *nut, const device sfl_u8 *brk, const device sfr *mh, device sfr *md)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const device sfr *u = P.dc==1 ? U : V;
    sfr f = 0.0f;

    if(stu_fluid(fl,wet,q)==1)
    {
        const sfr hp = sfl_wl(eta[q],el[q],dep[q]);
        const sfr fx = P.dc==1 ? 2.0f : 1.0f, fy = P.dc==2 ? 2.0f : 1.0f;
        const sfr lq = stu_inv2(i,j,rdx,rdy);
        const sfr he = stu_hnu(P,q,q+nj,hp,eta,el,dep,wet,fl,nut,brk,lq,stu_inv2(i+1,j,rdx,rdy));
        const sfr hw = stu_hnu(P,q,q-nj,hp,eta,el,dep,wet,fl,nut,brk,lq,stu_inv2(i-1,j,rdx,rdy));
        const sfr hn = stu_hnu(P,q,q+1,hp,eta,el,dep,wet,fl,nut,brk,lq,stu_inv2(i,j+1,rdx,rdy));
        const sfr hs = stu_hnu(P,q,q-1,hp,eta,el,dep,wet,fl,nut,brk,lq,stu_inv2(i,j-1,rdx,rdy));

        f = fx*(he*(u[q+nj] - u[q])/dpx[i+3] - hw*(u[q] - u[q-nj])/dpx[i+2])*rdx[i+3]
          + fy*(hn*(u[q+1] - u[q])/dpy[j+3] - hs*(u[q] - u[q-1])/dpy[j+2])*rdy[j+3];

        int all = 1;

        for(int a=-1; a<=1; ++a)
        for(int c=-1; c<=1; ++c)
        all = stu_fluid(fl,wet,q+a*nj+c)==1 ? all : 0;

        if(all==1 && P.dc==1)
        {
            const sfr sx = dpx[i+3] + dpx[i+2];
            const sfr gn = 0.5f*((V[q+nj] - V[q-nj]) + (V[q+nj+1] - V[q-nj+1]))/sx;
            const sfr gs = 0.5f*((V[q+nj] - V[q-nj]) + (V[q+nj-1] - V[q-nj-1]))/sx;
            f += (hn*gn - hs*gs)*rdy[j+3];
        }

        if(all==1 && P.dc==2)
        {
            const sfr sy = dpy[j+3] + dpy[j+2];
            const sfr ge = 0.5f*((U[q+1] - U[q-1]) + (U[q+nj+1] - U[q+nj-1]))/sy;
            const sfr gw = 0.5f*((U[q+1] - U[q-1]) + (U[q-nj+1] - U[q-nj-1]))/sy;
            f += (he*ge - hw*gw)*rdx[i+3];
        }
    }

    md[q] = P.tud==0 ? mh[q] + P.dt*f : (P.tud==2 ? md[q] + f : f);
}

//  curvilinear grid: the diffusive flux of a face, nu h ( (f_N - f_P) L/dn + k.grad f + transposed part ), for u and v, and
//  its implicit coefficient without the factor of the normal stress
struct stu_fx {sfr u, v, c, nx, ny;};

SFL_INL stu_fx stu_cface(const sfl_par P, int q, int d, const device sfr *eta, const device sfr *el, const device sfr *dep,
                         const device sfr *U, const device sfr *V, const device sfr *gr, const device sfr *met,
                         const device sfr *cg, const device sfr *kv, const device sfr *nut, const device sfl_u8 *brk)
{
    //  d 0 east, 1 west, 2 north, 3 south: the neighbour k, the cell f that holds the face, the sign of its vector
    const int st = d<2 ? P.nj : 1;
    const int up = (d==0 || d==2) ? 1 : 0;
    const int k = up==1 ? q+st : q-st;
    const int f = up==1 ? q : q-st;
    const int o = d<2 ? 0 : 1;
    const sfr sg = up==1 ? 1.0f : -1.0f;
    const sfr len = met[7*f+3*o+2];
    const sfr Sx = sg*met[7*f+3*o], Sy = sg*met[7*f+3*o+1];
    const sfr kx = sg*kv[4*f+2*o], ky = sg*kv[4*f+2*o+1];
    const sfr dn = cg[7*f+o];
    const sfr ux = 0.5f*(gr[4*q] + gr[4*k]), uy = 0.5f*(gr[4*q+1] + gr[4*k+1]);
    const sfr vx = 0.5f*(gr[4*q+2] + gr[4*k+2]), vy = 0.5f*(gr[4*q+3] + gr[4*k+3]);
    const sfr hq = sfl_wl(eta[q],el[q],dep[q]), hk = sfl_wl(eta[k],el[k],dep[k]);
    const sfr nh = 0.5f*(stu_nuf(P,nut,brk,q,stu_cinv2(P,q,met)) + stu_nuf(P,nut,brk,k,stu_cinv2(P,k,met)))*(hq<hk ? hq : hk);
    stu_fx r;

    r.c = nh*len/dn;
    r.u = r.c*(U[k] - U[q]) + nh*(ux*kx + uy*ky + ux*Sx + vx*Sy);
    r.v = r.c*(V[k] - V[q]) + nh*(vx*kx + vy*ky + uy*Sx + vy*Sy);
    r.nx = len>0.0f ? met[7*f+3*o]/len : (o==0 ? 1.0f : 0.0f);
    r.ny = len>0.0f ? met[7*f+3*o+1]/len : (o==0 ? 0.0f : 1.0f);
    return r;
}

//  A 212 1, curvilinear grid: both components (P.tud as stu_dexp)
SFL_INL void stu_dcurv(const sfl_par P, int j, int i, const device sfr *eta, const device sfr *el, const device sfr *dep,
                       const device sfl_u8 *wet, const device sfl_u8 *fl, const device sfr *U, const device sfr *V,
                       const device sfr *gr, const device sfr *met, const device sfr *cg, const device sfr *kv,
                       const device sfr *nut, const device sfl_u8 *brk, const device sfr *uh, const device sfr *vh,
                       device sfr *ud, device sfr *vd)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    sfr su = 0.0f, sv = 0.0f;

    if(stu_fluid(fl,wet,q)==1)
    {
        for(int d=0; d<4; ++d)
        {
            const int k = d==0 ? q+nj : (d==1 ? q-nj : (d==2 ? q+1 : q-1));

            if(stu_fluid(fl,wet,k)==1)
            {
                const stu_fx r = stu_cface(P,q,d,eta,el,dep,U,V,gr,met,cg,kv,nut,brk);
                su += r.u;
                sv += r.v;
            }
        }

        su = su/met[7*q+6];
        sv = sv/met[7*q+6];
    }

    ud[q] = P.tud==0 ? uh[q] + P.dt*su : (P.tud==2 ? ud[q] + su : su);
    vd[q] = P.tud==0 ? vh[q] + P.dt*sv : (P.tud==2 ? vd[q] + sv : sv);
}

//  A 212 2, curvilinear grid: the row of component P.dc (sflow_idiff::curv_diff: the orthogonal part of the normal stress
//  implicit, the rest with the velocities of the stage; 3: W, diff_w), for the sweeps of sis_djac
//  A 212 1, P.dc 3 and P.tud 3: the force on W H over the step added to mh (rh the output)
SFL_INL void stu_dcset(const sfl_par P, int j, int i, const device sfr *eta, const device sfr *el, const device sfr *dep,
                       const device sfl_u8 *wet, const device sfl_u8 *fl, const device sfr *U, const device sfr *V,
                       const device sfr *gr, const device sfr *met, const device sfr *cg, const device sfr *kv,
                       const device sfr *nut, const device sfl_u8 *brk,
                       device sfr *ce, device sfr *cw, device sfr *cn, device sfr *cs, device sfr *dg, device sfr *rh,
                       device sfr *f0, const device sfr *mh)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const device sfr *u = P.dc==1 ? U : V;
    const sfr ia = 1.0f/((1.0f - P.a)*P.dt);
    const sfr wl = sfl_wl(eta[q],el[q],dep[q]);
    const int on = (stu_fluid(fl,wet,q)==1 && wl>0.0f) ? 1 : 0;
    sfr c0 = 0.0f, c1 = 0.0f, c2 = 0.0f, c3 = 0.0f, r = 0.0f, s = 0.0f;

    for(int d=0; d<4; ++d)
    {
        const int k = d==0 ? q+nj : (d==1 ? q-nj : (d==2 ? q+1 : q-1));

        if(on==1 && stu_fluid(fl,wet,k)==1)
        {
            const stu_fx t = stu_cface(P,q,d,eta,el,dep,U,V,gr,met,cg,kv,nut,brk);
            const sfr ih = 1.0f/(wl*met[7*q+6]);
            const sfr nc = P.dc==1 ? t.nx : t.ny;
            const sfr c = P.dc==3 ? t.c : t.c*(1.0f + nc*nc);

            if(P.dc!=3)
            r += ((P.dc==1 ? t.u : t.v) - c*(u[k] - u[q]))*ih;

            s += t.c*(u[k] - u[q]);

            c0 = d==0 ? c*ih : c0;
            c1 = d==1 ? c*ih : c1;
            c2 = d==2 ? c*ih : c2;
            c3 = d==3 ? c*ih : c3;
        }
    }

    if(P.tud==3)
    {
        rh[q] = mh[q] + (on==1 ? P.dt*s/met[7*q+6] : 0.0f);
        return;
    }

    const int f = int(fl[q]);
    const int w = int(wet[q]);

    ce[q] = c0;
    cw[q] = c1;
    cn[q] = c2;
    cs[q] = c3;
    dg[q] = (f==1 && w==1) ? c0 + c1 + c2 + c3 + ia : 1.0f;
    rh[q] = f==0 ? u[q] : (w==1 ? r + u[q]*ia : 0.0f);
    f0[q] = u[q];
}

//  1/h of the sources (HP of sflow_turb_ke_IM1)
SFL_INL sfr stu_ih(const sfl_par P, sfr h) {return h>P.a244 ? 1.0f/h : 1.0e-20f;}

//  the production Pk, |S|, the shear velocity us and cf of a cell; k and eps (omega) of t^n into kn, en; a cell without
//  turbulence from the last step takes the equilibrium of the bed sources (fresh_cells)
SFL_INL void stu_src(const sfl_par P, int j, int i, const device sfr *eta, const device sfr *el, const device sfr *dep,
                     const device sfl_u8 *wet, const device sfl_u8 *fl, const device sfr *U, const device sfr *V,
                     const device sfr *rdx, const device sfr *rdy, const device sfr *dpx, const device sfr *dpy,
                     const device sfr *ks2, const device sfr *gr, const device sfr *cn, const device sfr *nut,
                     device sfr *K, device sfr *E, device sfr *KN, device sfr *EN, device sfr *PK, device sfr *SS,
                     device sfr *US, device sfr *CF, const device sfr *edx, const device sfr *edy)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);

    KN[q] = K[q];
    EN[q] = E[q];

    if(int(fl[q])==0)
    {
        PK[q] = SS[q] = US[q] = CF[q] = 0.0f;
        return;
    }

    sfr ux = gr[4*q], uy = gr[4*q+1], vx = gr[4*q+2], vy = gr[4*q+3];

    if(P.curv==0)
    {
        const sfr pe = stu_pface(P,q,i,U,wet,fl,edx), pw = stu_pface(P,q-nj,i-1,U,wet,fl,edx);
        const sfr qn = stu_qface(P,q,j,V,wet,fl,edy), qs = stu_qface(P,q-1,j-1,V,wet,fl,edy);
        const sfr uc = 0.5f*(pe + pw), vc = 0.5f*(qn + qs);

        ux = (pe - pw)*rdx[i+3];
        vy = (qn - qs)*rdy[j+3];

        const sfr un = stu_fluid(fl,wet,q+1)==0 ? uc : 0.5f*(stu_pface(P,q+1,i,U,wet,fl,edx) + stu_pface(P,q+1-nj,i-1,U,wet,fl,edx));
        const sfr us = stu_fluid(fl,wet,q-1)==0 ? uc : 0.5f*(stu_pface(P,q-1,i,U,wet,fl,edx) + stu_pface(P,q-1-nj,i-1,U,wet,fl,edx));
        const sfr ve = stu_fluid(fl,wet,q+nj)==0 ? vc : 0.5f*(stu_qface(P,q+nj,j,V,wet,fl,edy) + stu_qface(P,q+nj-1,j-1,V,wet,fl,edy));
        const sfr vw = stu_fluid(fl,wet,q-nj)==0 ? vc : 0.5f*(stu_qface(P,q-nj,j,V,wet,fl,edy) + stu_qface(P,q-nj-1,j-1,V,wet,fl,edy));

        uy = (un - us)/(dpy[j+3] + dpy[j+2]);
        vx = (ve - vw)/(dpx[i+3] + dpx[i+2]);
    }

    const sfr s2 = 2.0f*ux*ux + 2.0f*vy*vy + (uy+vx)*(uy+vx);
    const sfr ih = stu_ih(P,sfl_wl(eta[q],el[q],dep[q]));
    const sfr cf = ks2[2*q]*sfl_cbrt(ih);
    const sfr us = sfl_sqrt(cf*(U[q]*U[q] + V[q]*V[q]));

    PK[q] = nut[q]*s2;
    SS[q] = sfl_sqrt(s2);
    US[q] = us;
    CF[q] = cf;

    if(int(wet[q])==1 && KN[q]<=0.0f && EN[q]<=0.0f && us>0.0f && cf>1.0e-20f)
    {
        const sfr c4 = cn[3]*sfl_sqrt(cn[0])*sfl_sqrt(sfl_sqrt(cf));

        K[q] = KN[q] = us*us/c4;
        E[q] = EN[q] = P.tu==1 ? us*us*us*ih/sfl_sqrt(cf) : cn[3]*cn[3]*us*ih/c4;
    }
}

SFL_INL void stu_rate(const sfl_par P, int j, int i, const device sfr *K, const device sfr *E, device sfr *rk)
{
    const int q = sfl_q(i,j,P.nj);
    rk[q] = K[q]>1.0e-10f ? sfl_max(E[q],0.0f)/K[q] : 0.0f;
}

SFL_INL void stu_rmax1(const sfl_par P, int i, const device sfr *rk, const device sfl_u8 *wet, const device sfl_u8 *fl,
                       const device sfr *cn, device sfr *rw)
{
    sfr m = 0.0f;

    for(int j=0; j<P.ny; ++j)
    {
        const int q = sfl_q(i,j,P.nj);
        const sfr r = cn[2]*P.dt*rk[q];
        m = (stu_fluid(fl,wet,q)==1 && r>m) ? r : m;
    }

    rw[i+1] = m;
}

SFL_INL void stu_rmax2(const sfl_par P, device sfr *rw)
{
    sfr m = 0.0f;

    for(int i=0; i<P.nx; ++i)
    m = rw[i+1]>m ? rw[i+1] : m;

    rw[0] = m;
}

//  f: k (P.dc 1) or eps, omega (P.dc 2), the start value of the sweeps; g: the other one.  P.tup 1: the second pass of the
//  k-eps model, nothing where the first is enough (rw[0] < 0.1)
SFL_INL void stu_row(const sfl_par P, int j, int i, const device sfr *f, const device sfr *g, const device sfr *fn,
                     const device sfr *U, const device sfr *V, const device sfr *nut, const device sfr *rk,
                     const device sfr *PK, const device sfr *US, const device sfr *CF,
                     const device sfr *eta, const device sfr *el, const device sfr *dep,
                     const device sfl_u8 *wet, const device sfl_u8 *fl, const device sfr *rdx, const device sfr *rdy,
                     const device sfr *met, const device sfr *cg, const device sfr *cn, const device sfr *rw,
                     device sfr *co, device sfr *dg, device sfr *rh, const device sfr *edx, const device sfr *edy)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);

    if(P.tup==1 && rw[0]<0.1f)
    return;

    if(int(fl[q])==0 || int(wet[q])==0)
    {
        co[4*q] = co[4*q+1] = co[4*q+2] = co[4*q+3] = 0.0f;
        dg[q] = 1.0f;
        rh[q] = (int(fl[q])==1 && int(wet[q])==0) ? 0.0f : f[q];
        return;
    }

    const sfr sig = P.dc==1 ? cn[4] : cn[5];
    const sfr vc = P.nu + nut[q]/sig;
    int k[4];
    int m[4];
    sfr c[4];

    k[0] = q+nj;
    k[1] = q-nj;
    k[2] = q+1;
    k[3] = q-1;

    //  convection: implicit upwind in advective form (sflow_ifou; sflow_turb_io::curv_convection); fo the velocity out of
    //  the cell through the face.  Diffusion with the mean of nu + nu_t/sigma of the two cells; a ghost cell has the
    //  viscosity of the cell, a dry one none
    for(int d=0; d<4; ++d)
    {
        m[d] = stu_fluid(fl,wet,k[d]);
        const int up = (d==0 || d==2) ? 1 : 0;
        const int fa = up==1 ? q : (d==1 ? q-nj : q-1);
        const int o = d<2 ? 0 : 1;
        sfr fo;
        sfr di;

        if(P.curv!=0)
        {
            const sfr ar = met[7*q+6];
            const sfr u = m[d]==1 ? 0.5f*(U[q] + U[k[d]]) : U[q], v = m[d]==1 ? 0.5f*(V[q] + V[k[d]]) : V[q];
            fo = (u*met[7*fa+3*o] + v*met[7*fa+3*o+1])/ar;
            di = met[7*fa+3*o+2]/(ar*cg[7*fa+o]);
        }
        else
        {
            const sfr r = d<2 ? rdx[i+3] : rdy[j+3];
            fo = (d<2 ? stu_pface(P,fa,up==1 ? i : i-1,U,wet,fl,edx) : stu_qface(P,fa,up==1 ? j : j-1,V,wet,fl,edy))*r;
            di = r/cg[d<2 ? (up==1 ? i+3 : i+2) : P.nx+6 + (up==1 ? j+3 : j+2)];
        }

        fo = up==1 ? fo : -fo;
        const sfr vn = int(fl[k[d]])==0 ? vc : P.nu + nut[k[d]]/sig;
        c[d] = (fo<0.0f ? -fo : 0.0f) + 0.5f*(vc + vn)*di;
    }

    const sfr ih = stu_ih(P,sfl_wl(eta[q],el[q],dep[q]));
    const sfr cf = CF[q]>1.0e-20f ? CF[q] : 1.0e20f;
    const sfr us = US[q];
    sfr sk = 0.0f;
    sfr so = 0.0f;

    if(P.tu==1 && P.dc==1)
    {
        sk = rk[q];
        so = PK[q] + us*us*us*ih/sfl_sqrt(cf);
    }

    if(P.tu==1 && P.dc==2)
    {
        const sfr r = sfl_sqrt(cf);
        sk = cn[2]*rk[q];
        so = cn[1]*rk[q]*PK[q] + (cn[3]*cn[2]/(r*sfl_sqrt(r)))*sfl_sqrt(cn[0])*(us*us*ih)*(us*us*ih);
    }

    if(P.tu==2 && P.dc==1)
    {
        sk = cn[0]*sfl_max(g[q],0.0f);
        so = PK[q] + us*us*us*ih/sfl_sqrt(cf);
    }

    if(P.tu==2 && P.dc==2)
    {
        const sfr wo = sfl_max(f[q],0.0f);
        sk = 2.0f*cn[8]*wo;
        so = cn[8]*wo*wo + cn[7]*(g[q]>1.0e-10f ? wo/g[q] : 0.0f)*PK[q] + (cn[3]*cn[3]*cn[8]/(cn[0]*sfl_sqrt(cf)))*(us*ih)*(us*ih);
    }

    const sfr it = 1.0f/P.dt;
    sfr rs = so + fn[q]*it;
    const sfr dd = c[0] + c[1] + c[2] + c[3] + sk + it;

    //  walls, open sides and dry neighbours: zero gradient with the value before the solve (sflow_turb_io::wall_bc)
    for(int d=0; d<4; ++d)
    {
        rs += m[d]==0 ? c[d]*f[q] : 0.0f;
        co[4*q+d] = m[d]==1 ? c[d] : 0.0f;
    }

    dg[q] = dd;
    rh[q] = rs;
}

SFL_INL void stu_rb(const sfl_par P, int x, int i, const device sfr *co, const device sfr *dg, const device sfr *rh,
                    const device sfr *rw, device sfr *f)
{
    const int j = 2*x + ((i + P.col)&1);

    if(j>=P.ny || (P.tup==1 && rw[0]<0.1f))
    return;

    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);

    f[q] = (rh[q] + co[4*q]*f[q+nj] + co[4*q+1]*f[q-nj] + co[4*q+2]*f[q+1] + co[4*q+3]*f[q-1])/dg[q];
}

SFL_INL void stu_visc(const sfl_par P, int j, int i, const device sfl_u8 *wet, const device sfl_u8 *fl,
                      const device sfr *SS, const device sfr *cn, device sfr *K, device sfr *E, device sfr *nut)
{
    const int q = sfl_q(i,j,P.nj);

    if(int(fl[q])==0)
    return;

    if(int(wet[q])==0)
    {
        K[q] = 0.0f;
        E[q] = 0.0f;
        nut[q] = 0.0f;
        return;
    }

    //  k^2/eps as (k/eps) k: k^2 of a cell with hardly any turbulence is below the range of a float
    const sfr kp = sfl_max(K[q],0.0f);
    const sfr r = E[q]>1.0e-20f ? kp/E[q] : 0.0f;
    const sfr v = P.tu==1 ? r*kp : r;
    const sfr l = sfl_abs(cn[6]*K[q])/sfl_max(SS[q],1.0e-20f);
    const sfr m = sfl_max(v<l ? v : l,cn[9]);

    nut[q] = P.tu==1 ? cn[0]*m : m;
}

SFL_INL void stu_red(const sfl_par P, int bj, int i, const device sfr *nut, const device sfl_u8 *wet, const device sfl_u8 *fl,
                     const device sfl_u8 *brk, const device sfr *rdx, const device sfr *rdy, const device sfr *met,
                     const device sfr *co, const device sfr *rk, const device sfr *E, const device sfr *cn, device sfr *red)
{
    const int nb = (P.ny + P.rb - 1)/P.rb;
    const int j0 = P.rb*bj;
    const int j1 = j0+P.rb<P.ny ? j0+P.rb : P.ny;
    sfr vm = 0.0f, vl = 0.0f, tr = 0.0f, bad = 0.0f;

    for(int j=j0; j<j1; ++j)
    {
        const int q = sfl_q(i,j,P.nj);
        const int w = stu_fluid(fl,wet,q);
        const sfr v = stu_nu(P,nut,brk,q);
        const sfr lam = P.curv!=0 ? stu_cinv2(P,q,met) : stu_inv2(i,j,rdx,rdy);

        //  the row of eps or omega; the one of k has a sigma of its own (P.tu 1: 1.0 and 1.3) and the smaller sink
        const sfr sk = P.tu==1 ? rk[q] : (P.tu==2 ? cn[0]*sfl_max(E[q],0.0f) : 0.0f);
        const sfr t = (P.tu==1 || P.tu==2) ? 1.3f*(co[4*q] + co[4*q+1] + co[4*q+2] + co[4*q+3])/(sk + 1.0f/P.dt) : 0.0f;

        vm = (w==1 && v>vm) ? v : vm;
        vl = (w==1 && v*lam>vl) ? v*lam : vl;
        tr = (w==1 && t>tr) ? t : tr;
        bad = (v - v)==0.0f ? bad : bad + 1.0f;
    }

    const int r = 4*(i*nb + bj);
    red[r] = vm;
    red[r+1] = vl;
    red[r+2] = tr;
    red[r+3] = bad;
}

)

#endif
