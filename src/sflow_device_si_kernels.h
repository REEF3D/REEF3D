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

#ifndef SFLOW_DEVICE_SI_KERNELS_H_
#define SFLOW_DEVICE_SI_KERNELS_H_

#include"sflow_device_kernels.h"

//  The kernels of the semi-implicit SFLOW step (sflow_momentum_SI, A 210 11,
//  hydrostatic, one Cartesian grid) on a device: a second kernel text in the
//  way of sflow_device_kernels.h (Metal Shading Language, C++ float in
//  sfk32, C++ double in sfk64), using its sfl_par and helpers.
//
//  The step (sflow_momentum_SI::step_single) by kernel:
//    sis_xface_a, sis_yface_a   face depth (face_depth), implicit bed friction (friction), the face depth of the
//                               gravity term (mlflux_faces), the time levels of the face (nh_levels), q^n
//    sis_cell_a                 time level of the depth, friction of the cell, cells of the fourth-order operators
//                               (ho_begin), stage velocities (stage_vel), the flag of src_setup
//    sis_xflux, sis_yflux       BCG face values and advective fluxes (advection_bcg, advection)
//    sis_pred                   predictor UH*, VH* (stage_rhs), the source part
//    sis_xasm, sis_yasm         face gradient of eta^n, q^E, the face coefficient of the eta system (si_assemble)
//    sis_rhs                    the eta system for the increment d = eta^{n+1} - eta^n: residual, reaction
//    sil_*                      conjugate gradients with a V(1,1) cycle (validation/04_si_solve), all on the device
//    sis_xqnew, sis_yqnew       q^{n+1} (face_update)
//    sis_eta                    eta^{n+1} from the conservative divergence (eta_update), in two numbers
//    sis_xmom, sis_ymom         UH, VH (cell_update), velocities (velcalc)
//    sis_reduce                 advective and wave limit of the time step (sflow_timestep_SI), volume
//
//  Faces: the x-face between i and i+1 is stored at cell i, i = -1 .. nx-1; i = -1 and i = nx-1 are the faces of
//  the edges.  What the step needs there comes from the host once per step (sflow_momentum_SI::bc_setup on the
//  cells along the edges), 14 numbers per cell of an edge: ed[(14*side + k)*n + c], side 0 the lower edge, n the
//  cells along it, k =
//    0 type: 0 wall, 1 Riemann, 2 Flather, 3 level, 4 discharge; +8: closed for the step (dry cell)
//    1 q0 = A - B eta_i (the discharge into the domain is q0 - B d, d the increment of the level of the cell)
//    2 B     3 qin (discharge)     4 face depth H (level)     5 friction factor of the face (level)
//    6 face gradient g0 of eta^n (level)     7 de = eta_b - eta_i (level)     8 1/dxp
//    9 1 if the ghost cell is wet at the level of the edge     10, 11 velocities u, v of the ghost cell
//    12 1: the discharge of the face is set to 13 (first step, closed faces, walls)
//  No ghost cell is read otherwise: the flag bca is 0 outside the grid (walls in src and in the BCG slopes), hoc is 0
//  outside (fourth-order stencils stay inside), the solver arrays are 0 there.
//
//  The level is two numbers as in the explicit device step; every difference of levels is formed from the
//  differences of the two numbers, and the eta system is solved for the increment of the level, so that single
//  precision carries a small wave on deep water.

#define SFL_DEVICE_SOURCE_SI(...)                                            \
    static const char *const sfl_si_kernel_source = #__VA_ARGS__;            \
    namespace sfk32 { __VA_ARGS__ }                                          \
    namespace sfk64 { __VA_ARGS__ }

#define device

SFL_DEVICE_SOURCE_SI(

//  eta(a) - eta(b)
SFL_INL sfr sis_de(const device sfr *eta, const device sfr *el, int a, int b)
{
    return (eta[a] - eta[b]) + (el[a] - el[b]);
}

SFL_INL sfr sis_ed(const device sfr *ed, int n, int side, int k, int c)
{
    return ed[(14*side + k)*n + c];
}

//  the type of the edge at cell c without the closed bit; 0 a wall
SFL_INL int sis_type(const device sfr *ed, int n, int side, int c)
{
    const int t = int(ed[(14*side)*n + c]);
    return t>=8 ? t-8 : t;
}

SFL_INL int sis_closed(const device sfr *ed, int n, int side, int c)
{
    const int t = int(ed[(14*side)*n + c]);
    return (t>=8 || t==0) ? 1 : 0;
}

//  one face, direction x (st = nj) or y (st = 1): q the lower cell
SFL_INL void sis_face_a(const sfl_par P, int q, int st,
                        const device sfr *eta, const device sfr *el, const device sfr *dep, const device sfl_u8 *wet,
                        const device sfr *T, const device sfr *mh, const device sfr *ks,
                        device sfr *qf, device sfr *hfo, device sfr *qfo,
                        device sfr *hf, device sfr *alf, device sfr *mff, device sfr *qfa, device sfr *qfn)
{
    const int qr = q + st;
    const int wl = int(wet[q]), wr = int(wet[qr]);
    const sfr dl = dep[q], dr = dep[qr];
    const sfr df = (wl==1 && wr==1) ? 0.5f*(dl + dr) : sfl_min(dl,dr);
    const sfr dlt = sis_de(eta,el,qr,q);
    const sfr qo = qf[q];

    //  face depth: the level upwind of the discharge, the higher one without flow
    const int su = (P.first==0 && qo>1.0e-12f) ? 0 : ((P.first==0 && qo<-1.0e-12f) ? 1 : (dlt>0.0f ? 1 : 0));
    const int qu = su==1 ? qr : q;
    const sfr h = (eta[qu] + df) + el[qu];
    const sfr hs = (eta[qu] + dep[qu]) + el[qu];
    const sfr H = (h>P.a244 && hs>(sfr(101.0f)/sfr(100.0f))*P.a244) ? h : 0.0f;

    //  first step: the discharge from the cells
    const sfr qq = P.first!=0 ? (H>0.0f ? 0.5f*(mh[q] + mh[qr]) : 0.0f) : qo;

    //  depth of the gravity term between two deep cells: the mean of the cells
    const sfr hl = sfl_wl(eta[q],el[q],dl), hr = sfl_wl(eta[qr],el[qr],dr);
    const int deep = (wl==1 && wr==1 && hl>10.0f*P.a244 && hr>10.0f*P.a244) ? 1 : 0;
    const sfr hm = 0.5f*(hl + hr);

    //  implicit bed friction
    sfr al = 1.0f;

    if(P.fric!=0 && H>0.0f)
    {
        const sfr hb = deep==1 ? hm : H;
        const sfr cf = P.g*sfl_cbrt(0.5f*(ks[q] + ks[qr]))/(400.0f*sfl_cbrt(hb));
        const sfr un = qq/hb;
        const sfr ut = 0.5f*(T[q] + T[qr]);
        al = 1.0f/(1.0f + P.dt*cf*sfl_sqrt(un*un + ut*ut)/hb);
    }

    const int mf = (H>0.0f && deep==1) ? 1 : 0;
    const sfr Hm = mf==1 ? hm : H;

    //  time levels: depth and advecting discharge at t^{n+1/2}
    const sfr e1 = 1.0f + 0.5f*P.r, e0 = 0.5f*P.r;
    const sfr ho = hfo[q];

    hf[q] = (Hm>0.0f && ho>0.0f) ? sfl_max(e1*Hm - e0*ho,P.a244) : Hm;
    hfo[q] = Hm;
    qfa[q] = P.first!=0 ? qq : e1*qq - e0*qfo[q];
    qfo[q] = qq;
    qfn[q] = Hm>0.0f ? qq : 0.0f;
    qf[q] = qq;
    alf[q] = al;
    mff[q] = mf==1 ? 1.0f : 0.0f;
}

//  the face of an edge
SFL_INL void sis_face_e(int q, const device sfr *ed, int n, int side, int c,
                        device sfr *qf, device sfr *qfo, device sfr *hf, device sfr *alf, device sfr *mff, device sfr *qfa, device sfr *qfn)
{
    const sfr qq = sis_ed(ed,n,side,12,c)!=0.0f ? sis_ed(ed,n,side,13,c) : qf[q];

    hf[q] = sis_ed(ed,n,side,4,c);
    alf[q] = sis_ed(ed,n,side,5,c);
    mff[q] = 0.0f;
    qf[q] = qq;
    qfn[q] = sis_closed(ed,n,side,c)==1 ? 0.0f : qq;
    qfo[q] = qfn[q];
    qfa[q] = 0.0f;
}

SFL_INL void sis_xface_a(const sfl_par P, int j, int gi,
                         const device sfr *eta, const device sfr *el, const device sfr *dep, const device sfl_u8 *wet,
                         const device sfr *V, const device sfr *uh, const device sfr *ks,
                         device sfr *qx, device sfr *hxo, device sfr *qxo,
                         device sfr *hx, device sfr *alx, device sfr *mfx, device sfr *qxa, device sfr *qxn,
                         const device sfr *ed)
{
    const int i = gi-1;
    const int q = sfl_q(i,j,P.nj);

    if(i>=0 && i<P.nx-1)
    sis_face_a(P,q,P.nj,eta,el,dep,wet,V,uh,ks,qx,hxo,qxo,hx,alx,mfx,qxa,qxn);
    else
    sis_face_e(q,ed,P.ny,i<0 ? 0 : 1,j,qx,qxo,hx,alx,mfx,qxa,qxn);
}

SFL_INL void sis_yface_a(const sfl_par P, int gj, int i,
                         const device sfr *eta, const device sfr *el, const device sfr *dep, const device sfl_u8 *wet,
                         const device sfr *U, const device sfr *vh, const device sfr *ks,
                         device sfr *qy, device sfr *hyo, device sfr *qyo,
                         device sfr *hy, device sfr *aly, device sfr *mfy, device sfr *qya, device sfr *qyn,
                         const device sfr *ed)
{
    const int j = gj-1;
    const int q = sfl_q(i,j,P.nj);

    if(j>=0 && j<P.ny-1)
    sis_face_a(P,q,1,eta,el,dep,wet,U,vh,ks,qy,hyo,qyo,hy,aly,mfy,qya,qyn);
    else
    sis_face_e(q,ed,P.nx,j<0 ? 0 : 1,i,qy,qyo,hy,aly,mfy,qya,qyn);
}

//  the cell at the start of the step; U, V in: the velocities of the end of the last step (friction), out: the
//  velocities of the predictor
SFL_INL void sis_cell_a(const sfl_par P, int j, int i,
                        const device sfr *eta, const device sfr *el, const device sfr *dep, const device sfl_u8 *wet,
                        device sfr *U, device sfr *V, const device sfr *uh, const device sfr *vh, const device sfr *ks2,
                        device sfr *wlo, device sfr *wlh, device sfr *alc, device sfl_u8 *hoc, device sfl_u8 *bca,
                        const device sfr *rdx, const device sfr *rdy, device sfr *wlq, device sfr *fwc)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const int w = int(wet[q]);
    const sfr h = sfl_wl(eta[q],el[q],dep[q]);

    //  time level of the depth: from two wet levels (nh_levels)
    const sfr e1 = 1.0f + 0.5f*P.r, e0 = 0.5f*P.r;
    const sfr ho = wlo[q];

    wlh[q] = (ho>P.a244 && h>P.a244) ? sfl_max(e1*h - e0*ho,P.a244) : h;
    wlq[q] = (ho>P.a244 && h>P.a244) ? sfl_max((1.0f + P.r)*h - P.r*ho,P.a244) : h;
    wlo[q] = h;

    //  implicit bed friction of the cell
    const sfr u = U[q], v = V[q];
    sfr al = 1.0f;

    if(P.fric!=0 && w==1 && h>P.a244)
    al = 1.0f/(1.0f + P.dt*(ks2[q]/sfl_cbrt(h))*sfl_sqrt(u*u + v*v)/h);

    alc[q] = al;

    //  fourth-order operators: wet deep cells in slow flow without a step of the depth to a neighbour, where the
    //  step resolves the gravity wave
    const sfr je = i+1<P.nx ? sfl_abs(sfl_wl(eta[q+nj],el[q+nj],dep[q+nj]) - h) : 0.0f;
    const sfr jw = i>0 ? sfl_abs(sfl_wl(eta[q-nj],el[q-nj],dep[q-nj]) - h) : 0.0f;
    const sfr jn = j+1<P.ny ? sfl_abs(sfl_wl(eta[q+1],el[q+1],dep[q+1]) - h) : 0.0f;
    const sfr js = j>0 ? sfl_abs(sfl_wl(eta[q-1],el[q-1],dep[q-1]) - h) : 0.0f;
    const sfr dxm = 1.0f/sfl_max(rdx[i+3],rdy[j+3]);
    const sfr mm = uh[q]*uh[q] + vh[q]*vh[q];
    const int f = (w==1 && h>10.0f*P.a244 && mm<0.25f*P.g*h*h*h && sfl_max(je,jw)<h/10.0f
                   && sfl_sqrt(P.g*h)*P.dt<=dxm && sfl_max(jn,js)<h/10.0f) ? 1 : 0;

    hoc[q] = sfl_u8((P.hox!=0 || P.hoy!=0) ? f : 0);

    //  velocities of the predictor; thin water: desingularised (A 232)
    const int ok = (w==1 && h>P.a244) ? 1 : 0;
    const sfr a4 = P.a232*P.a232*P.a232*P.a232;
    const sfr rr = h>=P.a232 ? 1.0f/sfl_max(h,1.0e-30f) : sfl_sqrt(2.0f)*h/sfl_sqrt(h*h*h*h + a4);

    U[q] = ok==1 ? (h>=P.a232 ? uh[q]/h : rr*uh[q]) : 0.0f;
    V[q] = ok==1 ? (h>=P.a232 ? vh[q]/h : rr*vh[q]) : 0.0f;
    bca[q] = sfl_u8(ok);

    //  weight of the stage state of fast flow (A 236, fast_begin): Froude number above 0.5, full from 1; A 236 2:
    //  also where the step resolves the gravity waves
    const sfr fr = sfl_sqrt(mm)/(sfl_max(h,1.0e-30f)*sfl_sqrt(P.g*sfl_max(h,1.0e-30f)));
    const sfr cg = sfl_sqrt(P.g*h)*P.dt/dxm;
    const sfr wf = fr<=0.5f ? 0.0f : (fr>=1.0f ? 1.0f : (fr - 0.5f)/0.5f);
    const sfr wg = cg<=1.0f ? 1.0f : (cg>=2.0f ? 0.0f : 2.0f - cg);
    const sfr wt = P.fast==2 ? sfl_max(wf,wg) : wf;

    fwc[q] = (P.fast!=0 && w==1 && h>sfl_max(10.0f*P.a244,P.a232)) ? wt : 0.0f;
}

//  limited slope of the BCG face values
SFL_INL sfr sis_slope(sfr fm, sfr f0, sfr fp, sfr dm, sfr dp, int om, int op)
{
    const sfr sl = (f0 - fm)/dm, sr = (fp - f0)/dp, sc = (fp - fm)/(dm + dp);
    const sfr th = sfr(13.0f)/sfr(10.0f);
    const sfr m = sfl_min(sfl_min(th*sfl_abs(sl),th*sfl_abs(sr)),sfl_abs(sc));

    return (om==0 || op==0 || sl*sr<=0.0f) ? 0.0f : (sl>0.0f ? m : -m);
}

//  gravity term of t^n in a cell, direction x (st = nj) or y (st = 1): -g d eta/dx over the wet neighbours, a wall
//  (wm, wp: the edge of the grid without an open edge) as a zero gradient (src_cell)
SFL_INL sfr sis_src(const sfl_par P, int q, int st, const device sfr *eta, const device sfr *el,
                    const device sfl_u8 *bca, sfr dm, sfr dp, int wm, int wp)
{
    const int op = int(bca[q+st]), om = int(bca[q-st]);
    const int mp = (op==1 || wp==1) ? 1 : 0, mm = (om==1 || wm==1) ? 1 : 0;
    const int qp = op==1 ? q+st : q, qm = om==1 ? q-st : q;
    const sfr d = sis_de(eta,el,qp,qm);

    return (mp==1 && mm==1) ? -P.g*d/(dm + dp) : (op==1 ? -P.g*d/dp : (om==1 ? -P.g*d/dm : 0.0f));
}

//  walls of cell (i,j): 1 x-, 2 x+, 4 y-, 8 y+
SFL_INL int sis_walls(const sfl_par P, int i, int j, const device sfr *edx, const device sfr *edy)
{
    const int a = (i==0 && sis_type(edx,P.ny,0,j)==0) ? 1 : 0;
    const int b = (i==P.nx-1 && sis_type(edx,P.ny,1,j)==0) ? 2 : 0;
    const int c = (j==0 && sis_type(edy,P.nx,0,i)==0) ? 4 : 0;
    const int d = (j==P.ny-1 && sis_type(edy,P.nx,1,i)==0) ? 8 : 0;

    return a + b + c + d;
}

//  advective fluxes of UH and VH through an x-face: the BCG face values upwind of the discharge at t^{n+1/2}
SFL_INL void sis_xflux(const sfl_par P, int j, int gi,
                       const device sfr *eta, const device sfr *el, const device sfr *dep, const device sfl_u8 *bca,
                       const device sfr *U, const device sfr *V,
                       const device sfr *hx, const device sfr *hy, const device sfr *qxa, const device sfr *qya,
                       const device sfr *qxn, device sfr *fxu, device sfr *fxv,
                       const device sfr *rdx, const device sfr *dpx, const device sfr *dpy,
                       const device sfr *edx, const device sfr *edy)
{
    const int nj = P.nj;
    const int i = gi-1;
    const int q = sfl_q(i,j,nj);
    sfr fu = 0.0f, fv = 0.0f;

    if(i>=0 && i<P.nx-1)
    {
        if(hx[q]>0.0f)
        {
            const sfr t = qxa[q];
            const int iu = t>=0.0f ? i : i+1;
            const int qu = sfl_q(iu,j,nj);

            fu = U[qu];
            fv = V[qu];

            if(int(bca[qu])==1)
            {
                const sfr hl = int(bca[q])==1 ? sfl_wl(eta[q],el[q],dep[q]) : 0.0f;
                const sfr hr = int(bca[q+nj])==1 ? sfl_wl(eta[q+nj],el[q+nj],dep[q+nj]) : 0.0f;
                const sfr uf = (hl + hr)>0.0f ? (hl*U[q] + hr*U[q+nj])/(hl + hr) : 0.0f;
                const sfr a = t>=0.0f ? 1.0f : -1.0f;
                const sfr dx = 1.0f/rdx[iu+3];
                const sfr c = sfl_min(sfl_abs(uf)*P.dt/dx,1.0f);
                const sfr dm = dpx[iu+2], dp = dpx[iu+3];
                const sfr em = dpy[j+2], ep = dpy[j+3];
                const int om = int(bca[qu-nj]), op = int(bca[qu+nj]);
                const int os = int(bca[qu-1]), on = int(bca[qu+1]);
                const int wb = sis_walls(P,iu,j,edx,edy);

                fu += a*(1.0f - c)*sis_slope(U[qu-nj],U[qu],U[qu+nj],dm,dp,om,op)*0.5f*dx
                    + 0.5f*P.dt*sis_src(P,qu,nj,eta,el,bca,dm,dp,wb&1,(wb>>1)&1);
                fv += a*(1.0f - c)*sis_slope(V[qu-nj],V[qu],V[qu+nj],dm,dp,om,op)*0.5f*dx
                    + 0.5f*P.dt*sis_src(P,qu,1,eta,el,bca,em,ep,(wb>>2)&1,(wb>>3)&1);

                const sfr hs = hy[qu-1] + hy[qu];

                if(hs>P.a244)
                {
                    const sfr v = (qya[qu-1] + qya[qu])/hs;

                    fu -= 0.5f*P.dt*v*sis_slope(U[qu-1],U[qu],U[qu+1],em,ep,os,on);
                    fv -= 0.5f*P.dt*v*sis_slope(V[qu-1],V[qu],V[qu+1],em,ep,os,on);
                }
            }

            fu *= t;
            fv *= t;
        }
    }
    else
    {
        //  an open edge: q^n with the velocity of the ghost cell (inflow) or of the cell
        const int side = i<0 ? 0 : 1;
        const int qc = i<0 ? q+nj : q;

        if(sis_closed(edx,P.ny,side,j)==0)
        {
            const sfr qn = qxn[q];
            const int in = (side==0 ? qn : -qn)>0.0f ? 1 : 0;

            fu = qn*(in==1 ? sis_ed(edx,P.ny,side,10,j) : U[qc]);
            fv = qn*(in==1 ? sis_ed(edx,P.ny,side,11,j) : V[qc]);
        }
    }

    fxu[q] = fu;
    fxv[q] = fv;
}

SFL_INL void sis_yflux(const sfl_par P, int gj, int i,
                       const device sfr *eta, const device sfr *el, const device sfr *dep, const device sfl_u8 *bca,
                       const device sfr *U, const device sfr *V,
                       const device sfr *hx, const device sfr *hy, const device sfr *qxa, const device sfr *qya,
                       const device sfr *qyn, device sfr *fyu, device sfr *fyv,
                       const device sfr *rdy, const device sfr *dpx, const device sfr *dpy,
                       const device sfr *edx, const device sfr *edy)
{
    const int nj = P.nj;
    const int j = gj-1;
    const int q = sfl_q(i,j,nj);
    sfr fu = 0.0f, fv = 0.0f;

    if(j>=0 && j<P.ny-1)
    {
        if(hy[q]>0.0f)
        {
            const sfr t = qya[q];
            const int ju = t>=0.0f ? j : j+1;
            const int qu = sfl_q(i,ju,nj);

            fu = U[qu];
            fv = V[qu];

            if(int(bca[qu])==1)
            {
                const sfr hl = int(bca[q])==1 ? sfl_wl(eta[q],el[q],dep[q]) : 0.0f;
                const sfr hr = int(bca[q+1])==1 ? sfl_wl(eta[q+1],el[q+1],dep[q+1]) : 0.0f;
                const sfr vf = (hl + hr)>0.0f ? (hl*V[q] + hr*V[q+1])/(hl + hr) : 0.0f;
                const sfr a = t>=0.0f ? 1.0f : -1.0f;
                const sfr dy = 1.0f/rdy[ju+3];
                const sfr c = sfl_min(sfl_abs(vf)*P.dt/dy,1.0f);
                const sfr dm = dpy[ju+2], dp = dpy[ju+3];
                const sfr em = dpx[i+2], ep = dpx[i+3];
                const int om = int(bca[qu-1]), op = int(bca[qu+1]);
                const int ow = int(bca[qu-nj]), oe = int(bca[qu+nj]);
                const int wb = sis_walls(P,i,ju,edx,edy);

                fu += a*(1.0f - c)*sis_slope(U[qu-1],U[qu],U[qu+1],dm,dp,om,op)*0.5f*dy
                    + 0.5f*P.dt*sis_src(P,qu,nj,eta,el,bca,em,ep,wb&1,(wb>>1)&1);
                fv += a*(1.0f - c)*sis_slope(V[qu-1],V[qu],V[qu+1],dm,dp,om,op)*0.5f*dy
                    + 0.5f*P.dt*sis_src(P,qu,1,eta,el,bca,dm,dp,(wb>>2)&1,(wb>>3)&1);

                const sfr hs = hx[qu-nj] + hx[qu];

                if(hs>P.a244)
                {
                    const sfr u = (qxa[qu-nj] + qxa[qu])/hs;

                    fu -= 0.5f*P.dt*u*sis_slope(U[qu-nj],U[qu],U[qu+nj],em,ep,ow,oe);
                    fv -= 0.5f*P.dt*u*sis_slope(V[qu-nj],V[qu],V[qu+nj],em,ep,ow,oe);
                }
            }

            fu *= t;
            fv *= t;
        }
    }
    else
    {
        const int side = j<0 ? 0 : 1;
        const int qc = j<0 ? q+1 : q;

        if(sis_closed(edy,P.nx,side,i)==0)
        {
            const sfr qn = qyn[q];
            const int in = (side==0 ? qn : -qn)>0.0f ? 1 : 0;

            fu = qn*(in==1 ? sis_ed(edy,P.nx,side,10,i) : U[qc]);
            fv = qn*(in==1 ? sis_ed(edy,P.nx,side,11,i) : V[qc]);
        }
    }

    fyu[q] = fu;
    fyv[q] = fv;
}

//  acceleration of gravity and bed friction at t^n in the deep wet cells (stage_accel), for the velocities of the
//  later stages of the SSP-RK predictors
SFL_INL void sis_accel(const sfl_par P, int j, int i,
                       const device sfr *eta, const device sfr *el, const device sfr *dep, const device sfl_u8 *wet,
                       const device sfl_u8 *bca, const device sfr *uh, const device sfr *vh, const device sfr *alc,
                       device sfr *acu, device sfr *acv,
                       const device sfr *dpx, const device sfr *dpy, const device sfr *edx, const device sfr *edy)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const sfr h = sfl_wl(eta[q],el[q],dep[q]);
    const int dp = (int(wet[q])==1 && h>10.0f*P.a244) ? 1 : 0;
    const int wb = sis_walls(P,i,j,edx,edy);
    sfr ax = dp==1 ? h*sis_src(P,q,nj,eta,el,bca,dpx[i+2],dpx[i+3],wb&1,(wb>>1)&1) : 0.0f;
    sfr ay = dp==1 ? h*sis_src(P,q,1,eta,el,bca,dpy[j+2],dpy[j+3],(wb>>2)&1,(wb>>3)&1) : 0.0f;

    if(dp==1 && P.fric!=0)
    {
        ax = (alc[q]*(uh[q] + P.dt*ax) - uh[q])/P.dt;
        ay = (alc[q]*(vh[q] + P.dt*ay) - vh[q])/P.dt;
    }

    acu[q] = ax;
    acv[q] = ay;
}

//  velocities of a later stage of the SSP-RK predictors (stage_vel): P.stc the part of the step the stage state
//  is at (acceleration of t^n, depth of the time level), P.fts the same for the stage state of fast flow
//  (fast_depth: the depth from the continuity equation with q^n)
SFL_INL void sis_stage_vel(const sfl_par P, int j, int i,
                           const device sfr *eta, const device sfr *el, const device sfr *dep, const device sfl_u8 *wet,
                           const device sfr *uhs, const device sfr *vhs, const device sfr *acu, const device sfr *acv,
                           const device sfr *wlh, const device sfr *wlq, const device sfr *fwc,
                           const device sfr *qxn, const device sfr *qyn, device sfr *U, device sfr *V,
                           const device sfr *rdx, const device sfr *rdy)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const sfr h = sfl_wl(eta[q],el[q],dep[q]);
    const int ok = (int(wet[q])==1 && h>P.a244) ? 1 : 0;
    const sfr hs = P.stc>0.75f ? wlq[q] : wlh[q];
    const sfr fw = fwc[q];
    sfr u = 0.0f, v = 0.0f;

    if(ok==1)
    {
        if(P.fts>0.0f && fw>0.0f)
        {
            const sfr dv = (qxn[q] - qxn[q-nj])*rdx[i+3] + (qyn[q] - qyn[q-1])*rdy[j+3];
            const sfr h0 = h>=P.a232 ? (P.fts>0.75f ? wlq[q] : wlh[q]) : h;
            const sfr hc = sfl_min(sfl_max(h - P.fts*P.dt*dv,0.5f*h),1.5f*h);
            const sfr hf = sfl_max(h0 + fw*(hc - h0),P.a232);
            const sfr wa = P.stc>0.0f ? 1.0f : fw;

            u = (uhs[q] + wa*P.fts*P.dt*acu[q])/hf;
            v = (vhs[q] + wa*P.fts*P.dt*acv[q])/hf;
        }
        else
        if(P.stc>0.0f && h>=P.a232 && hs>=P.a232)
        {
            u = (uhs[q] + P.stc*P.dt*acu[q])/hs;
            v = (vhs[q] + P.stc*P.dt*acv[q])/hs;
        }
        else
        if(h>=P.a232)
        {
            u = uhs[q]/h;
            v = vhs[q]/h;
        }
        else
        {
            const sfr a4 = P.a232*P.a232*P.a232*P.a232;
            const sfr rr = sfl_sqrt(2.0f)*h/sfl_sqrt(h*h*h*h + a4);

            u = rr*uhs[q];
            v = rr*vhs[q];
        }
    }

    U[q] = u;
    V[q] = v;
}

//  advective fluxes of a stage of the SSP-RK predictors through a face, direction x (st = nj) or y (st = 1): the
//  WENO states of the stage velocities upwind of q^n; in fast flow (P.fts > 0, fast_discharge) the discharge of
//  the stage.  n: the place of cell q in its row of nn cells; c: the WENO coefficients of the direction; mn: the
//  momentum normal to the face of the stage and of t^n
SFL_INL void sis_flux_rk(const sfl_par P, int q, int st, int n, const device sfr *c, int cs, sfr dp,
                         const device sfr *eta, const device sfr *el, const device sfr *U, const device sfr *V,
                         const device sfr *mns, const device sfr *mn0, const device sfr *fwc,
                         const device sfr *alf, const device sfr *hf, const device sfr *qfn,
                         device sfr *fu, device sfr *fv)
{
    const int q1 = q-2*st, q2 = q-st, q4 = q+st, q5 = q+2*st, q6 = q+3*st;
    const int o = n+3;
    sfr t = qfn[q];

    if(P.fts>0.0f)
    {
        const sfr wf = (fwc[q]>0.0f && fwc[q4]>0.0f) ? 0.5f*(fwc[q] + fwc[q4]) : 0.0f;

        if(wf>0.0f && hf[q]>0.0f)
        {
            const sfr dq = 0.5f*(mns[q] - mn0[q]) + 0.5f*(mns[q4] - mn0[q4]);
            const sfr af = alf[q]*(t - P.dt*P.g*hf[q]*sis_de(eta,el,q4,q)/dp) - t;

            t = t + wf*(dq + P.fts*af);
        }
    }

    const sfr ul = sfl_weno_l(U[q1],U[q2],U[q],U[q4],U[q5],c,o,cs,0,P.psi);
    const sfr ur = sfl_weno_r(U[q2],U[q],U[q4],U[q5],U[q6],c,o+18*cs,cs,0,P.psi);
    const sfr vl = sfl_weno_l(V[q1],V[q2],V[q],V[q4],V[q5],c,o,cs,0,P.psi);
    const sfr vr = sfl_weno_r(V[q2],V[q],V[q4],V[q5],V[q6],c,o+18*cs,cs,0,P.psi);

    fu[q] = t>=0.0f ? t*ul : t*ur;
    fv[q] = t>=0.0f ? t*vl : t*vr;
}

//  the face of an open edge: q^n with the velocity of the ghost cell (inflow) or of the cell
SFL_INL void sis_flux_e(int q, int qc, sfr s, const device sfr *ed, int ne, int side, int o,
                        const device sfr *U, const device sfr *V, const device sfr *qfn, device sfr *fu, device sfr *fv)
{
    sfr a = 0.0f, b = 0.0f;

    if(sis_closed(ed,ne,side,o)==0)
    {
        const sfr qn = qfn[q];
        const int in = s*qn>0.0f ? 1 : 0;

        a = qn*(in==1 ? sis_ed(ed,ne,side,10,o) : U[qc]);
        b = qn*(in==1 ? sis_ed(ed,ne,side,11,o) : V[qc]);
    }

    fu[q] = a;
    fv[q] = b;
}

SFL_INL void sis_xflux_rk(const sfl_par P, int j, int gi,
                          const device sfr *eta, const device sfr *el, const device sfr *U, const device sfr *V,
                          const device sfr *uhs, const device sfr *uh0, const device sfr *fwc,
                          const device sfr *alx, const device sfr *hx, const device sfr *qxo, const device sfr *qxn,
                          device sfr *fxu, device sfr *fxv,
                          const device sfr *cx, const device sfr *dpx, const device sfr *edx)
{
    const int i = gi-1;
    const int q = sfl_q(i,j,P.nj);

    if(i>=0 && i<P.nx-1)
    sis_flux_rk(P,q,P.nj,i,cx,P.nx+6,dpx[i+3],eta,el,U,V,uhs,uh0,fwc,alx,hx,qxo,fxu,fxv);
    else
    sis_flux_e(q,i<0 ? q+P.nj : q,i<0 ? 1.0f : -1.0f,edx,P.ny,i<0 ? 0 : 1,j,U,V,qxn,fxu,fxv);
}

SFL_INL void sis_yflux_rk(const sfl_par P, int gj, int i,
                          const device sfr *eta, const device sfr *el, const device sfr *U, const device sfr *V,
                          const device sfr *vhs, const device sfr *vh0, const device sfr *fwc,
                          const device sfr *aly, const device sfr *hy, const device sfr *qyo, const device sfr *qyn,
                          device sfr *fyu, device sfr *fyv,
                          const device sfr *cy, const device sfr *dpy, const device sfr *edy)
{
    const int j = gj-1;
    const int q = sfl_q(i,j,P.nj);

    if(j>=0 && j<P.ny-1)
    sis_flux_rk(P,q,1,j,cy,P.nj,dpy[j+3],eta,el,U,V,vhs,vh0,fwc,aly,hy,qyo,fyu,fyv);
    else
    sis_flux_e(q,j<0 ? q+1 : q,j<0 ? 1.0f : -1.0f,edy,P.nx,j<0 ? 0 : 1,i,U,V,qyn,fyu,fyv);
}

//  predictor of the explicit terms; fsx, fsy: the sources (Coriolis force)
SFL_INL void sis_pred(const sfl_par P, int j, int i,
                      const device sfr *uh, const device sfr *vh, const device sfr *uhs, const device sfr *vhs,
                      const device sfl_u8 *wet,
                      const device sfr *fxu, const device sfr *fxv, const device sfr *fyu, const device sfr *fyv,
                      device sfr *uhp, device sfr *vhp, device sfr *fsx, device sfr *fsy,
                      const device sfr *rdx, const device sfr *rdy, const device sfr *fc)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const int w = int(wet[q]);
    const sfr rx = rdx[i+3], ry = rdy[j+3];
    const sfr sx = P.cor!=0 ? fc[q]*vhs[q] : 0.0f;
    const sfr sy = P.cor!=0 ? -fc[q]*uhs[q] : 0.0f;
    const sfr F = -(fxu[q] - fxu[q-nj])*rx - (fyu[q] - fyu[q-1])*ry + sx;
    const sfr G = -(fxv[q] - fxv[q-nj])*rx - (fyv[q] - fyv[q-1])*ry + sy;

    //  stage of the predictor: a the weight of t^n (one-step predictor: 0, the stage state is t^n)
    uhp[q] = w==1 ? P.a*uh[q] + (1.0f - P.a)*(uhs[q] + P.dt*F) : 0.0f;
    vhp[q] = w==1 ? P.a*vh[q] + (1.0f - P.a)*(vhs[q] + P.dt*G) : 0.0f;
    fsx[q] = sx;
    fsy[q] = sy;
}

//  one face of the eta system, direction x (st = nj) or y (st = 1)
SFL_INL void sis_asm(const sfl_par P, int q, int st, int ho, sfr dp, sfr len,
                     const device sfr *eta, const device sfr *el, const device sfr *deta, const device sfl_u8 *hoc,
                     const device sfr *mp, const device sfr *hf, const device sfr *alf,
                     device sfr *g0, device sfr *c0, device sfr *qe, device sfr *af, device sfr *as)
{
    const int qr = q + st;
    const sfr H = hf[q];
    sfr g = 0.0f, c = 0.0f, e = 0.0f, a = 0.0f;

    if(H>0.0f)
    {
        const int h4 = (ho!=0 && int(hoc[q-st])==1 && int(hoc[q])==1 && int(hoc[qr])==1 && int(hoc[qr+st])==1) ? 1 : 0;
        sfr pr = 0.5f*(mp[q] + mp[qr]);

        g = sis_de(eta,el,qr,q)/dp;

        if(h4==1)
        {
            const sfr k = 1.0f/(12.0f*dp);
            const sfr d3e = sis_de(eta,el,qr+st,q-st) - 3.0f*sis_de(eta,el,qr,q);
            const sfr d3d = (deta[qr+st] - deta[q-st]) - 3.0f*(deta[qr] - deta[q]);
            const sfr rx = P.first!=0 ? 0.0f : P.r;

            g -= k*d3e;
            c = -k*(d3e + rx*d3d);
            pr = (9.0f*(mp[q] + mp[qr]) - mp[q-st] - mp[qr+st])/16.0f;
        }

        e = alf[q]*(pr - P.dt*P.g*H*((1.0f - P.th)*g + P.th*c));
        a = P.th*P.dt*(P.g*P.th*P.dt*alf[q]*H)/dp;
    }

    g0[q] = g;
    c0[q] = c;
    qe[q] = e;
    af[q] = a;
    as[q] = a*len;
}

//  the face of an edge: s = 1 at the lower edge, qc the cell
SFL_INL void sis_asm_e(const sfl_par P, int q, int qc, sfr s, const device sfr *ed, int n, int side, int c,
                       const device sfr *mp, device sfr *g0, device sfr *c0, device sfr *qe, device sfr *af, device sfr *as)
{
    const int t = int(sis_ed(ed,n,side,0,c));
    const sfr H = sis_ed(ed,n,side,4,c), al = sis_ed(ed,n,side,5,c), g = sis_ed(ed,n,side,6,c);
    sfr e = 0.0f, a = 0.0f;

    if(t==3 && H>0.0f)
    {
        e = al*(mp[qc] - P.dt*P.g*H*(1.0f - P.th)*g);
        a = P.th*P.dt*P.g*P.th*P.dt*al*H*sis_ed(ed,n,side,8,c);
    }

    e = t==4 ? s*sis_ed(ed,n,side,3,c) : e;
    e = (t==1 || t==2) ? s*sis_ed(ed,n,side,1,c) : e;

    g0[q] = t==3 ? g : 0.0f;
    c0[q] = 0.0f;
    qe[q] = e;
    af[q] = a;
    as[q] = 0.0f;
}

SFL_INL void sis_xasm(const sfl_par P, int j, int gi,
                      const device sfr *eta, const device sfr *el, const device sfr *deta, const device sfl_u8 *hoc,
                      const device sfr *uhp, const device sfr *hx, const device sfr *alx,
                      device sfr *gx0, device sfr *cx0, device sfr *qxe, device sfr *ax, device sfr *axs,
                      const device sfr *rdy, const device sfr *dpx, const device sfr *ed)
{
    const int i = gi-1;
    const int q = sfl_q(i,j,P.nj);

    if(i>=0 && i<P.nx-1)
    sis_asm(P,q,P.nj,P.hox,dpx[i+3],1.0f/rdy[j+3],eta,el,deta,hoc,uhp,hx,alx,gx0,cx0,qxe,ax,axs);
    else
    sis_asm_e(P,q,i<0 ? q+P.nj : q,i<0 ? 1.0f : -1.0f,ed,P.ny,i<0 ? 0 : 1,j,uhp,gx0,cx0,qxe,ax,axs);
}

SFL_INL void sis_yasm(const sfl_par P, int gj, int i,
                      const device sfr *eta, const device sfr *el, const device sfr *deta, const device sfl_u8 *hoc,
                      const device sfr *vhp, const device sfr *hy, const device sfr *aly,
                      device sfr *gy0, device sfr *cy0, device sfr *qye, device sfr *ay, device sfr *ays,
                      const device sfr *rdx, const device sfr *dpy, const device sfr *ed)
{
    const int j = gj-1;
    const int q = sfl_q(i,j,P.nj);

    if(j>=0 && j<P.ny-1)
    sis_asm(P,q,1,P.hoy,dpy[j+3],1.0f/rdx[i+3],eta,el,deta,hoc,vhp,hy,aly,gy0,cy0,qye,ay,ays);
    else
    sis_asm_e(P,q,j<0 ? q+1 : q,j<0 ? 1.0f : -1.0f,ed,P.nx,j<0 ? 0 : 1,i,vhp,gy0,cy0,qye,ay,ays);
}

//  the eta system of a cell for the increment d of the level, scaled with the cell area:
//  rr d - sum as (d_nb - d) = res,  res = area (-dt (th div q^E + (1-th) div q^n) + sum c (eta_nb - eta)),
//  an open edge with a level as Dirichlet value (its coefficient in rr), Riemann and Flather edges with the
//  reaction th dt B/dx (their q^E is the discharge at the level of t^n)
SFL_INL void sis_rhs(const sfl_par P, int j, int i,
                     const device sfr *eta, const device sfr *el,
                     const device sfr *qxe, const device sfr *qye, const device sfr *qxn, const device sfr *qyn,
                     const device sfr *ax, const device sfr *ay,
                     device sfr *res, device sfr *rr, device sfr *bd,
                     const device sfr *rdx, const device sfr *rdy, const device sfr *edx, const device sfr *edy)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const sfr rx = rdx[i+3], ry = rdy[j+3];
    const sfr area = 1.0f/(rx*ry);
    const sfr de = (qxe[q] - qxe[q-nj])*rx + (qye[q] - qye[q-1])*ry;
    const sfr dn = (qxn[q] - qxn[q-nj])*rx + (qyn[q] - qyn[q-1])*ry;
    const sfr cn = ax[q]*rx, cs = ax[q-nj]*rx, cw = ay[q]*ry, ce = ay[q-1]*ry;
    sfr r = -P.dt*(P.th*de + (1.0f - P.th)*dn);
    sfr re = 1.0f;

    //  x+
    if(i<P.nx-1)
    r += cn*sis_de(eta,el,q+nj,q);
    else
    {
        const int t = sis_type(edx,P.ny,1,j);
        r += cn*sis_ed(edx,P.ny,1,7,j);
        re += cn + ((t==1 || t==2) ? P.th*P.dt*sis_ed(edx,P.ny,1,2,j)*rx : 0.0f);
    }

    //  x-
    if(i>0)
    r += cs*sis_de(eta,el,q-nj,q);
    else
    {
        const int t = sis_type(edx,P.ny,0,j);
        r += cs*sis_ed(edx,P.ny,0,7,j);
        re += cs + ((t==1 || t==2) ? P.th*P.dt*sis_ed(edx,P.ny,0,2,j)*rx : 0.0f);
    }

    //  y+
    if(j<P.ny-1)
    r += cw*sis_de(eta,el,q+1,q);
    else
    {
        const int t = sis_type(edy,P.nx,1,i);
        r += cw*sis_ed(edy,P.nx,1,7,i);
        re += cw + ((t==1 || t==2) ? P.th*P.dt*sis_ed(edy,P.nx,1,2,i)*ry : 0.0f);
    }

    //  y-
    if(j>0)
    r += ce*sis_de(eta,el,q-1,q);
    else
    {
        const int t = sis_type(edy,P.nx,0,i);
        r += ce*sis_ed(edy,P.nx,0,7,i);
        re += ce + ((t==1 || t==2) ? P.th*P.dt*sis_ed(edy,P.nx,0,2,i)*ry : 0.0f);
    }

    res[q] = area*r;
    rr[q] = area*re;
    bd[q] = area*(re - 1.0f);
}

//  The wetting and drying iteration of the eta system (A 229, Casulli 2009; si_eta2D::solve_wetdry).  A row
//  predicted dry has no wet area: pw = 0.  For the increment d of the level:
//      rr = a area + bd,   r = r1 + (1 - a) area (eta0 + depth) - A d
//  with r1, rr1 the row of the all-wet pattern (sis_rhs), a = 1 (wet) or P.a (dry: 0, or 1.0e-6 for a system that
//  is solved again with regular dry rows) and A the matrix of the pattern.  P.pass 0: the first solve of the step
//  (all wet, d = 0): the row of sis_rhs as it is, and the pattern starts all wet.
SFL_INL void sis_wd_rows(const sfl_par P, int j, int i,
                         const device sfr *eta, const device sfr *el, const device sfr *dep,
                         const device sfr *r1, const device sfr *rr1, const device sfr *bd,
                         device sfr *pw, const device sfr *d,
                         const device sfr *ax, const device sfr *ay,
                         device sfr *r, device sfr *rr,
                         const device sfr *rdx, const device sfr *rdy)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);

    if(P.pass==0)
    {
        r[q] = r1[q];
        rr[q] = rr1[q];
        pw[q] = 1.0f;
    }
    else
    {
        const sfr area = 1.0f/(rdx[i+3]*rdy[j+3]);
        const int wet = pw[q]>0.5f ? 1 : 0;
        const sfr re = wet==1 ? rr1[q] : P.a*area + bd[q];
        const sfr dg = re + ax[q] + ax[q-nj] + ay[q] + ay[q-1];
        const sfr ad = dg*d[q] - ax[q]*d[q+nj] - ax[q-nj]*d[q-nj] - ay[q]*d[q+1] - ay[q-1]*d[q-1];
        const sfr h0 = (eta[q] + dep[q]) + el[q];

        r[q] = r1[q] + (wet==1 ? 0.0f : (1.0f - P.a)*area*h0) - ad;
        rr[q] = re;
    }
}

//  the wet pattern of the new level (si_eta2D::wd_update): dry where eta + depth <= 0 in a row with a coupling
SFL_INL void sis_wd_update(const sfl_par P, int j, int i,
                           const device sfr *eta, const device sfr *el, const device sfr *dep, const device sfr *d,
                           const device sfr *ax, const device sfr *ay, const device sfr *bd,
                           device sfr *pw, device sfr *pw0)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const int coupled = (ax[q]>0.0f || ax[q-nj]>0.0f || ay[q]>0.0f || ay[q-1]>0.0f || bd[q]>0.0f) ? 1 : 0;
    const sfr h = ((eta[q] + dep[q]) + el[q]) + d[q];

    pw0[q] = pw[q];
    pw[q] = (h>0.0f || coupled==0) ? 1.0f : 0.0f;
}

//  Dry islands (si_eta2D::wd_islands): dry rows whose open faces lead only to each other.  rch: 0 a wet row,
//  2 a dry row with an exit (a boundary coefficient, an open face to a wet row), 1 a dry row without one.
//  sis_wd_reach passes the exit on through the open faces between dry rows, in place (the marks only grow);
//  the rows left at 1 when a sweep changes nothing are the islands.
SFL_INL void sis_wd_seed(const sfl_par P, int j, int i,
                         const device sfr *ax, const device sfr *ay, const device sfr *bd,
                         const device sfr *pw, device sfr *rch)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    sfr m = 0.0f;

    if(pw[q]<0.5f)
    {
        const int ex = (bd[q]>0.0f
                     || (ax[q]>0.0f && pw[q+nj]>0.5f) || (ax[q-nj]>0.0f && pw[q-nj]>0.5f)
                     || (ay[q]>0.0f && pw[q+1]>0.5f) || (ay[q-1]>0.0f && pw[q-1]>0.5f)) ? 1 : 0;
        m = ex==1 ? 2.0f : 1.0f;
    }

    rch[q] = m;
}

SFL_INL void sis_wd_reach(const sfl_par P, int j, int i,
                          const device sfr *ax, const device sfr *ay, device sfr *rch)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);

    if(rch[q]==1.0f)
    {
        if((ax[q]>0.0f && rch[q+nj]==2.0f) || (ax[q-nj]>0.0f && rch[q-nj]==2.0f)
        || (ay[q]>0.0f && rch[q+1]==2.0f) || (ay[q-1]>0.0f && rch[q-1]==2.0f))
        rch[q] = 2.0f;
    }
}

//  numbers of rows per block of 64 (the sums as sil_sum1, sil_sum2): part: P.col 0 the rows whose pattern
//  changed, 1 the dry rows without an exit;  part2: the dry rows
SFL_INL void sis_wd_count(const sfl_par P, int jb, int i,
                          const device sfr *pw, const device sfr *pw0, const device sfr *rch,
                          device sfr *part, device sfr *part2)
{
    const int j0 = 64*jb;
    const int j1 = j0+64<P.ny ? j0+64 : P.ny;
    const int q0 = sfl_q(i,0,P.nj);
    sfr s = 0.0f, t = 0.0f;

    for(int j=j0; j<j1; ++j)
    {
        const int q = q0 + j;
        const int c = P.col==0 ? ((pw[q]>0.5f)!=(pw0[q]>0.5f) ? 1 : 0) : (rch[q]==1.0f ? 1 : 0);

        s += c==1 ? 1.0f : 0.0f;
        t += pw[q]<0.5f ? 1.0f : 0.0f;
    }

    part[i*P.nb + jb] = s;
    part2[i*P.nb + jb] = t;
}

//  q^{n+1} of a face
SFL_INL void sis_xqnew(const sfl_par P, int j, int gi,
                       const device sfr *eta, const device sfr *el, const device sfr *d,
                       const device sfr *hx, const device sfr *qxe, const device sfr *ax, device sfr *qx,
                       const device sfr *ed)
{
    const int nj = P.nj;
    const int i = gi-1;
    const int q = sfl_q(i,j,nj);
    const sfr tdt = P.th*P.dt;
    sfr v = 0.0f;

    if(i>=0 && i<P.nx-1)
    v = hx[q]>0.0f ? qxe[q] - ax[q]/tdt*(sis_de(eta,el,q+nj,q) + (d[q+nj] - d[q])) : 0.0f;
    else
    {
        const int side = i<0 ? 0 : 1;
        const int qc = i<0 ? q+nj : q;
        const sfr s = i<0 ? 1.0f : -1.0f;
        const int t = int(sis_ed(ed,P.ny,side,0,j));

        v = (t==3 && hx[q]>0.0f) ? qxe[q] - ax[q]/tdt*s*(d[qc] - sis_ed(ed,P.ny,side,7,j)) : v;
        v = t==4 ? s*sis_ed(ed,P.ny,side,3,j) : v;
        v = (t==1 || t==2) ? s*(sis_ed(ed,P.ny,side,1,j) - sis_ed(ed,P.ny,side,2,j)*d[qc]) : v;
    }

    qx[q] = v;
}

SFL_INL void sis_yqnew(const sfl_par P, int gj, int i,
                       const device sfr *eta, const device sfr *el, const device sfr *d,
                       const device sfr *hy, const device sfr *qye, const device sfr *ay, device sfr *qy,
                       const device sfr *ed)
{
    const int j = gj-1;
    const int q = sfl_q(i,j,P.nj);
    const sfr tdt = P.th*P.dt;
    sfr v = 0.0f;

    if(j>=0 && j<P.ny-1)
    v = hy[q]>0.0f ? qye[q] - ay[q]/tdt*(sis_de(eta,el,q+1,q) + (d[q+1] - d[q])) : 0.0f;
    else
    {
        const int side = j<0 ? 0 : 1;
        const int qc = j<0 ? q+1 : q;
        const sfr s = j<0 ? 1.0f : -1.0f;
        const int t = int(sis_ed(ed,P.nx,side,0,i));

        v = (t==3 && hy[q]>0.0f) ? qye[q] - ay[q]/tdt*s*(d[qc] - sis_ed(ed,P.nx,side,7,i)) : v;
        v = t==4 ? s*sis_ed(ed,P.nx,side,3,i) : v;
        v = (t==1 || t==2) ? s*(sis_ed(ed,P.nx,side,1,i) - sis_ed(ed,P.nx,side,2,i)*d[qc]) : v;
    }

    qy[q] = v;
}

//  eta^{n+1}: the level of t^n plus the conservative divergence, the round-off of the sum carried; not below the bed
SFL_INL void sis_eta(const sfl_par P, int j, int i,
                     const device sfr *eta, const device sfr *el, const device sfr *dep,
                     const device sfr *qx, const device sfr *qy, const device sfr *qxn, const device sfr *qyn,
                     device sfr *etao, device sfr *elo, device sfr *deta,
                     const device sfr *rdx, const device sfr *rdy)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const sfr rx = rdx[i+3], ry = rdy[j+3];
    const sfr d1 = (qx[q] - qx[q-nj])*rx + (qy[q] - qy[q-1])*ry;
    const sfr d0 = (qxn[q] - qxn[q-nj])*rx + (qyn[q] - qyn[q-1])*ry;
    const sfr inc = -P.dt*(P.th*d1 + (1.0f - P.th)*d0);
    const sfr a = eta[q];
    const sfr s = a + inc;
    const sfr bb = s - a;
    const sfr e = (a - (s - bb)) + (inc - bb);
    const sfr lo = (P.mode&2)!=0 ? el[q] + e : 0.0f;
    const sfr d = dep[q];
    const int dry = ((s + d) + lo)<0.0f ? 1 : 0;
    const sfr so = dry==1 ? -d : s;
    const sfr lq = dry==1 ? 0.0f : lo;

    etao[q] = so;
    elo[q] = lq;
    deta[q] = (so - a) + (lq - el[q]);
}

//  the momentum of the cell at t^{n+1} in direction x (st = nj, c = i, n = nx, o = j) or y (st = 1, c = j, n = ny,
//  o = i): the predictor plus the gravity term of the open faces (theta), with the fourth-order mean of four faces
//  where the cell allows it; the velocity (velcalc): Froude limiter, depth of t^{n+1}.  ed: the edges of the
//  direction, ne the cells along them
SFL_INL void sis_mom(const sfl_par P, int q, int st, int c, int n, int o, int ho,
                     const device sfr *eta, const device sfr *el, const device sfr *d, const device sfr *dep,
                     const device sfr *etan, const device sfr *eln, const device sfl_u8 *wetn, const device sfl_u8 *hoc,
                     const device sfr *mp, const device sfr *fs, const device sfr *hf, const device sfr *mff,
                     const device sfr *g0, const device sfr *c0, const device sfr *wlh, const device sfr *alc,
                     device sfr *mh, device sfr *W, const device sfr *dpf, const device sfr *ed, int ne)
{
    const int w = int(wetn[q]);
    const sfr hg = wlh[q];
    const sfr gdt = P.dt*P.g;
    sfr mo = 0.0f;

    if(w==1)
    {
        const int qp = q+st, qm = q-st;
        const int inp = c<n-1 ? 1 : 0, inm = c>0 ? 1 : 0;
        const int wnp = inp==1 ? (((eta[qp] + dep[qp]) + el[qp] + d[qp])>P.a244 ? 1 : 0) : int(sis_ed(ed,ne,1,9,o));
        const int wnm = inm==1 ? (((eta[qm] + dep[qm]) + el[qm] + d[qm])>P.a244 ? 1 : 0) : int(sis_ed(ed,ne,0,9,o));
        const sfr we = (hf[q]>0.0f && wnp==1) ? 1.0f : 0.0f;
        const sfr ww = (hf[qm]>0.0f && wnm==1) ? 1.0f : 0.0f;
        const int wlm = (inm==0 && sis_type(ed,ne,0,o)==0) ? 1 : 0;
        const int wlp = (inp==0 && sis_type(ed,ne,1,o)==0) ? 1 : 0;
        const sfr wx = (we + ww)>0.0f ? sfr(wlm + wlp) : 0.0f;
        const sfr ws = sfl_max(we + ww + wx,1.0f);
        const sfr fw = wx*fs[q];
        const sfr he = mff[q]>0.5f ? hf[q]/hg : 1.0f;
        const sfr hw = mff[qm]>0.5f ? hf[qm]/hg : 1.0f;
        const sfr g1e = (inp==1 ? (sis_de(eta,el,qp,q) + (d[qp] - d[q]))/dpf[c+3]
                                : (sis_ed(ed,ne,1,7,o) - d[q])*sis_ed(ed,ne,1,8,o)) + c0[q];
        const sfr g1w = (inm==1 ? (sis_de(eta,el,q,qm) + (d[q] - d[qm]))/dpf[c+2]
                                : (d[q] - sis_ed(ed,ne,0,7,o))*sis_ed(ed,ne,0,8,o)) + c0[qm];
        const sfr gn = (ww*hw*g0[qm] + we*he*g0[q])/ws;
        const sfr gn1 = (ww*hw*g1w + we*he*g1e)/ws;

        mo = alc[q]*(mp[q] - gdt*hg*(P.th*gn1 + (1.0f - P.th)*gn) - P.dt*fw/ws);

        //  fourth order: the gravity term of four faces
        int h4 = (ho!=0 && c>=2 && c<n-2) ? 1 : 0;

        if(h4==1)
        for(int m=-2; m<=2; ++m)
        {
            const int k = q + m*st;
            h4 = (int(hoc[k])==1 && ((eta[k] + dep[k]) + el[k] + d[k])>P.a244) ? h4 : 0;
        }

        if(h4==1)
        {
            sfr af[4];

            for(int m=0; m<4; ++m)
            {
                const int k = q + (m-2)*st;
                af[m] = hf[k]*(P.th*((sis_de(eta,el,k+st,k) + (d[k+st] - d[k]))/dpf[c+m+1] + c0[k]) + (1.0f - P.th)*g0[k]);
            }

            mo = alc[q]*(mp[q] - gdt*(9.0f*(af[1] + af[2]) - af[0] - af[3])/16.0f);
        }
    }

    const sfr h = sfl_wl(etan[q],eln[q],dep[q]);
    const sfr lim = P.a531*h*sfl_sqrt(P.g*h);
    const sfr hv = h>P.a244 ? h : 1.0e20f;

    mo = w==1 ? sfl_max(sfl_min(mo,lim),-lim) : 0.0f;

    mh[q] = mo;
    W[q] = mo/hv;
}

SFL_INL void sis_xmom(const sfl_par P, int j, int i,
                      const device sfr *eta, const device sfr *el, const device sfr *d, const device sfr *dep,
                      const device sfr *etan, const device sfr *eln, const device sfl_u8 *wetn, const device sfl_u8 *hoc,
                      const device sfr *uhp, const device sfr *fsx, const device sfr *hx, const device sfr *mfx,
                      const device sfr *gx0, const device sfr *cx0, const device sfr *wlh, const device sfr *alc,
                      device sfr *uh, device sfr *U, const device sfr *dpx, const device sfr *edx)
{
    sis_mom(P,sfl_q(i,j,P.nj),P.nj,i,P.nx,j,P.hox,eta,el,d,dep,etan,eln,wetn,hoc,uhp,fsx,hx,mfx,gx0,cx0,wlh,alc,uh,U,dpx,edx,P.ny);
}

SFL_INL void sis_ymom(const sfl_par P, int j, int i,
                      const device sfr *eta, const device sfr *el, const device sfr *d, const device sfr *dep,
                      const device sfr *etan, const device sfr *eln, const device sfl_u8 *wetn, const device sfl_u8 *hoc,
                      const device sfr *vhp, const device sfr *fsy, const device sfr *hy, const device sfr *mfy,
                      const device sfr *gy0, const device sfr *cy0, const device sfr *wlh, const device sfr *alc,
                      device sfr *vh, device sfr *V, const device sfr *dpy, const device sfr *edy)
{
    sis_mom(P,sfl_q(i,j,P.nj),1,j,P.ny,i,P.hoy,eta,el,d,dep,etan,eln,wetn,hoc,vhp,fsy,hy,mfy,gy0,cy0,wlh,alc,vh,V,dpy,edy,P.nx);
}

//  P.rb cells of row i from j = P.rb*bj, eight numbers per work item: the largest (|u|/dx + |v|/dy) flowfac and the largest
//  sqrt(g h)/min(dx,dy) of the wet cells (sflow_timestep_SI), the largest depth and velocities, the number of values
//  that are not finite, the volume, the number of coupled cells the solved level leaves without water (the wetting
//  and drying iteration would act there)
SFL_INL void sis_reduce(const sfl_par P, int bj, int i,
                        const device sfr *eta, const device sfr *el, const device sfr *dep,
                        const device sfr *U, const device sfr *V, const device sfl_u8 *wet,
                        const device sfr *eto, const device sfr *elo, const device sfr *d,
                        const device sfr *ax, const device sfr *ay,
                        const device sfr *rdx, const device sfr *rdy, device sfr *red)
{
    const int nb = (P.ny + P.rb - 1)/P.rb;
    const int j0 = P.rb*bj;
    const int j1 = j0+P.rb<P.ny ? j0+P.rb : P.ny;
    sfr sg = 0.0f, cp = 0.0f, hm = 0.0f, um = 0.0f, vm = 0.0f, bad = 0.0f, vol = 0.0f, neg = 0.0f;

    for(int j=j0; j<j1; ++j)
    {
        const int q = sfl_q(i,j,P.nj);
        const sfr u = sfl_abs(U[q]), v = sfl_abs(V[q]);
        const sfr h = sfl_wl(eta[q],el[q],dep[q]);
        //  factor of the advective limit (sflow_timestep_SI::flowfac_cell): in fast flow the limit of the stage state
        const sfr fr = sfl_sqrt(u*u + v*v)/sfl_sqrt(P.g*sfl_max(h,1.0e-30f));
        const sfr wf = fr<=0.5f ? 0.0f : (fr>=1.0f ? 1.0f : (fr - 0.5f)/0.5f);
        const sfr fc = (P.fast!=0 && h>sfl_max(10.0f*P.a244,P.a232)) ? P.ff + wf*(sfl_max(P.ff,P.ffm) - P.ff) : P.ff;
        const sfr s = (u*rdx[i+3] + v*rdy[j+3])*fc;
        const sfr c = sfl_sqrt(P.g*sfl_max(h,1.0e-6f))*sfl_max(rdx[i+3],rdy[j+3]);
        const int w = int(wet[q]);
        const sfr t = eta[q] + U[q] + V[q];
        const int cpl = (ax[q]>0.0f || ax[q-P.nj]>0.0f || ay[q]>0.0f || ay[q-1]>0.0f) ? 1 : 0;

        sg = (w==1 && s>sg) ? s : sg;
        cp = (w==1 && c>cp) ? c : cp;
        hm = (w==1 && h>hm) ? h : hm;
        um = (w==1 && u>um) ? u : um;
        vm = (w==1 && v>vm) ? v : vm;
        bad = (t - t)==0.0f ? bad : bad + 1.0f;
        vol += h/(rdx[i+3]*rdy[j+3]);
        neg += (cpl==1 && ((eto[q] + dep[q]) + elo[q] + d[q])<=0.0f) ? 1.0f : 0.0f;
    }

    const int r = 8*(i*nb + bj);
    red[r] = sg;
    red[r+1] = cp;
    red[r+2] = hm;
    red[r+3] = um;
    red[r+4] = vm;
    red[r+5] = bad;
    red[r+6] = vol;
    red[r+7] = neg;
}


//  ---------------------------------------------------------------- eta solve
//  Conjugate gradients, preconditioned by one multigrid V(1,1) cycle, all on the device (the kernels of
//  Metal GPU/SFLOW/validation/04_si_solve).  A level: lx x ly cells, row length lj, ghost width lg (level 0: the
//  layout of the step, coarse levels one ghost cell); j2, g2: the other level of a transfer.  The ghost entries of
//  all arrays are zero and stay zero.  ax at cell i is the coupling to i+1, ay at j to j+1; dg = rr + the four
//  couplings.  2 x 2 cells to one: restriction the sum of the four residuals, prolongation by injection, coarse
//  couplings half the sum of the two fine faces, coarse reaction the sum of the four (a row without couplings gives
//  none).  Red-black Gauss-Seidel, red-black before and black-red after the coarse level.  Scalars sc: 0 p.Ap,
//  1 r.r, 2 and 3 r.z of the last two iterations in turn.
SFL_INL int sil_q(int i, int j, int nj, int g)
{
    return (i+g)*nj + j+g;
}

SFL_INL void sil_diag(const sfl_par P, int j, int i,
                      const device sfr *ax, const device sfr *ay, const device sfr *rr, device sfr *dg)
{
    const int q = sil_q(i,j,P.lj,P.lg);
    dg[q] = rr[q] + ax[q] + ax[q-P.lj] + ay[q] + ay[q-1];
}

SFL_INL sfr sil_react(int q, int nj, const device sfr *ax, const device sfr *ay, const device sfr *rr)
{
    const sfr c = ax[q] + ax[q-nj] + ay[q] + ay[q-1];
    return c>0.0f ? rr[q] : 0.0f;
}

SFL_INL void sil_coarsen(const sfl_par P, int j, int i,
                         const device sfr *axf, const device sfr *ayf, const device sfr *rrf,
                         device sfr *axc, device sfr *ayc, device sfr *rrc, device sfr *dgc)
{
    const int nf = P.j2;
    const int q00 = sil_q(2*i,2*j,nf,P.g2), q10 = q00 + nf, q01 = q00 + 1, q11 = q10 + 1;
    const int q = sil_q(i,j,P.lj,P.lg);

    const sfr cn = 0.5f*(axf[q10] + axf[q11]);
    const sfr cs = 0.5f*(axf[q00-nf] + axf[q01-nf]);
    const sfr cw = 0.5f*(ayf[q01] + ayf[q11]);
    const sfr ce = 0.5f*(ayf[q00-1] + ayf[q10-1]);
    const sfr r = sil_react(q00,nf,axf,ayf,rrf) + sil_react(q10,nf,axf,ayf,rrf)
                + sil_react(q01,nf,axf,ayf,rrf) + sil_react(q11,nf,axf,ayf,rrf);

    axc[q] = cn;
    ayc[q] = cw;
    rrc[q] = r;
    dgc[q] = r + cn + cs + cw + ce;
}

SFL_INL void sil_smooth0(const sfl_par P, int j, int i,
                         device sfr *x, const device sfr *b, const device sfr *dg)
{
    const int q = sil_q(i,j,P.lj,P.lg);
    const int on = ((i + j + P.col)&1)==0 ? 1 : 0;
    const sfr d = dg[q];
    x[q] = (on==1 && d>0.0f) ? b[q]/d : 0.0f;
}

SFL_INL void sil_smooth(const sfl_par P, int j, int gi,
                        device sfr *x, const device sfr *b, const device sfr *ax, const device sfr *ay, const device sfr *dg)
{
    const int i = 2*gi + ((j + P.col)&1);

    if(i<P.lx)
    {
        const int q = sil_q(i,j,P.lj,P.lg);
        const sfr s = b[q] + ax[q]*x[q+P.lj] + ax[q-P.lj]*x[q-P.lj] + ay[q]*x[q+1] + ay[q-1]*x[q-1];
        const sfr d = dg[q];
        x[q] = d>0.0f ? s/d : 0.0f;
    }
}

SFL_INL sfr sil_res(int q, int nj, const device sfr *x, const device sfr *b,
                    const device sfr *ax, const device sfr *ay, const device sfr *dg)
{
    return b[q] - dg[q]*x[q] + ax[q]*x[q+nj] + ax[q-nj]*x[q-nj] + ay[q]*x[q+1] + ay[q-1]*x[q-1];
}

SFL_INL void sil_resrest(const sfl_par P, int j, int i,
                         const device sfr *xf, const device sfr *bf, const device sfr *axf, const device sfr *ayf,
                         const device sfr *dgf, device sfr *bc)
{
    const int nf = P.j2;
    const int q00 = sil_q(2*i,2*j,nf,P.g2), q10 = q00 + nf, q01 = q00 + 1, q11 = q10 + 1;

    bc[sil_q(i,j,P.lj,P.lg)] = sil_res(q00,nf,xf,bf,axf,ayf,dgf) + sil_res(q10,nf,xf,bf,axf,ayf,dgf)
                        + sil_res(q01,nf,xf,bf,axf,ayf,dgf) + sil_res(q11,nf,xf,bf,axf,ayf,dgf);
}

SFL_INL void sil_prolong(const sfl_par P, int j, int i, const device sfr *xc, device sfr *xf)
{
    xf[sil_q(i,j,P.lj,P.lg)] += xc[sil_q(i/2,j/2,P.j2,P.g2)];
}

SFL_INL void sil_ap(const sfl_par P, int j, int i,
                    const device sfr *p, const device sfr *ax, const device sfr *ay, const device sfr *dg, device sfr *ap)
{
    const int q = sil_q(i,j,P.lj,P.lg);
    ap[q] = dg[q]*p[q] - ax[q]*p[q+P.lj] - ax[q-P.lj]*p[q-P.lj] - ay[q]*p[q+1] - ay[q-1]*p[q-1];
}

SFL_INL void sil_dot(const sfl_par P, int jb, int i, const device sfr *a, const device sfr *b, device sfr *part)
{
    const int j0 = 64*jb;
    const int j1 = j0+64<P.ly ? j0+64 : P.ly;
    const int q0 = sil_q(i,0,P.lj,P.lg);
    sfr s = 0.0f;

    for(int j=j0; j<j1; ++j)
    s += a[q0+j]*b[q0+j];

    part[i*P.nb + jb] = s;
}

SFL_INL void sil_dot2(const sfl_par P, int jb, int i, const device sfr *a, const device sfr *b,
                      device sfr *part, device sfr *part2)
{
    const int j0 = 64*jb;
    const int j1 = j0+64<P.ly ? j0+64 : P.ly;
    const int q0 = sil_q(i,0,P.lj,P.lg);
    sfr s = 0.0f, t = 0.0f;

    for(int j=j0; j<j1; ++j)
    {
        s += a[q0+j]*b[q0+j];
        t += a[q0+j]*a[q0+j];
    }

    part[i*P.nb + jb] = s;
    part2[i*P.nb + jb] = t;
}

SFL_INL void sil_sum1(const sfl_par P, int i, const device sfr *part, device sfr *row)
{
    sfr s = 0.0f;

    for(int n=0; n<P.nb; ++n)
    s += part[i*P.nb + n];

    row[i] = s;
}

//  compensated, so that the scalar has all the digits of its type
SFL_INL void sil_sum2(const sfl_par P, const device sfr *row, device sfr *sc)
{
    sfr s = 0.0f, c = 0.0f;

    for(int n=0; n<P.lx; ++n)
    {
        const sfr y = row[n] - c;
        const sfr t = s + y;
        c = (t - s) - y;
        s = t;
    }

    sc[P.slot] = s;
}

SFL_INL void sil_xr(const sfl_par P, int j, int i, const device sfr *sc,
                    const device sfr *p, const device sfr *ap, device sfr *x, device sfr *r)
{
    const int q = sil_q(i,j,P.lj,P.lg);
    const sfr pap = sc[0];
    const sfr al = pap>0.0f ? sc[P.slot]/pap : 0.0f;

    x[q] += al*p[q];
    r[q] -= al*ap[q];
}

SFL_INL void sil_pupd(const sfl_par P, int j, int i, const device sfr *sc, const device sfr *z, device sfr *p)
{
    const int q = sil_q(i,j,P.lj,P.lg);
    const sfr old = sc[P.slot];
    const sfr be = (P.col==0 && old>0.0f) ? sc[5-P.slot]/old : 0.0f;

    p[q] = z[q] + be*p[q];
}

)

#undef device

//  the kernels of the semi-implicit step and of the eta solve, after the ones of sflow_device_kernels.h; the
//  arrays of a launch in the order of the kernel's arguments, the grid of work items in the launch
enum sfl_si_kernel {SIK_XFACE_A=SFK_N, SIK_YFACE_A, SIK_CELL_A, SIK_XFLUX, SIK_YFLUX, SIK_PRED, SIK_XASM, SIK_YASM,
                    SIK_RHS, SIK_XQNEW, SIK_YQNEW, SIK_ETA, SIK_XMOM, SIK_YMOM, SIK_REDUCE,
                    SIK_DIAG, SIK_COARSEN, SIK_SMOOTH0, SIK_SMOOTH, SIK_RESREST, SIK_PROLONG, SIK_AP, SIK_DOT, SIK_DOT2,
                    SIK_SUM1, SIK_SUM2, SIK_XR, SIK_PUPD,
                    SIK_ACCEL, SIK_SVEL, SIK_XFLUXR, SIK_YFLUXR,
                    SIK_WDROWS, SIK_WDUPD, SIK_WDSEED, SIK_WDREACH, SIK_WDCOUNT, SIK_N};

#define SFL_SI_LOOP(K,CALL) if(L.k==K){for(int y=r0;y<r1;++y) for(int x=0;x<L.gx;++x) CALL; return;}

#define SFL_HOST_LOOPS_SI                                                                                     \
inline void sfl_run_si(const sfl_par &P,const sfl_launch &L,char *base,const long *off,int r0,int r1)        \
{                                                                                                             \
    sfr *f[32];                                                                                               \
    sfl_u8 *b[32];                                                                                            \
    for(int n=0;n<L.na;++n){f[n]=(sfr*)(base+off[L.a[n]]); b[n]=(sfl_u8*)(base+off[L.a[n]]);}                \
    SFL_SI_LOOP(SIK_XFACE_A,sis_xface_a(P,x,y,f[0],f[1],f[2],b[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15])) \
    SFL_SI_LOOP(SIK_YFACE_A,sis_yface_a(P,x,y,f[0],f[1],f[2],b[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15])) \
    SFL_SI_LOOP(SIK_CELL_A,sis_cell_a(P,x,y,f[0],f[1],f[2],b[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],b[12],b[13],f[14],f[15],f[16],f[17])) \
    SFL_SI_LOOP(SIK_XFLUX,sis_xflux(P,x,y,f[0],f[1],f[2],b[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17])) \
    SFL_SI_LOOP(SIK_YFLUX,sis_yflux(P,x,y,f[0],f[1],f[2],b[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17])) \
    SFL_SI_LOOP(SIK_PRED,sis_pred(P,x,y,f[0],f[1],f[2],f[3],b[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15])) \
    SFL_SI_LOOP(SIK_XASM,sis_xasm(P,x,y,f[0],f[1],f[2],b[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14])) \
    SFL_SI_LOOP(SIK_YASM,sis_yasm(P,x,y,f[0],f[1],f[2],b[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14])) \
    SFL_SI_LOOP(SIK_RHS,sis_rhs(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14])) \
    SFL_SI_LOOP(SIK_XQNEW,sis_xqnew(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7]))                           \
    SFL_SI_LOOP(SIK_YQNEW,sis_yqnew(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7]))                           \
    SFL_SI_LOOP(SIK_ETA,sis_eta(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11]))         \
    SFL_SI_LOOP(SIK_XMOM,sis_xmom(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],b[6],b[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17],f[18],f[19])) \
    SFL_SI_LOOP(SIK_YMOM,sis_ymom(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],b[6],b[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17],f[18],f[19])) \
    SFL_SI_LOOP(SIK_REDUCE,sis_reduce(P,x,y,f[0],f[1],f[2],f[3],f[4],b[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13])) \
    SFL_SI_LOOP(SIK_DIAG,sil_diag(P,x,y,f[0],f[1],f[2],f[3]))                                                 \
    SFL_SI_LOOP(SIK_COARSEN,sil_coarsen(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6]))                            \
    SFL_SI_LOOP(SIK_SMOOTH0,sil_smooth0(P,x,y,f[0],f[1],f[2]))                                                \
    SFL_SI_LOOP(SIK_SMOOTH,sil_smooth(P,x,y,f[0],f[1],f[2],f[3],f[4]))                                        \
    SFL_SI_LOOP(SIK_RESREST,sil_resrest(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5]))                                 \
    SFL_SI_LOOP(SIK_PROLONG,sil_prolong(P,x,y,f[0],f[1]))                                                     \
    SFL_SI_LOOP(SIK_AP,sil_ap(P,x,y,f[0],f[1],f[2],f[3],f[4]))                                                \
    SFL_SI_LOOP(SIK_DOT,sil_dot(P,x,y,f[0],f[1],f[2]))                                                        \
    SFL_SI_LOOP(SIK_DOT2,sil_dot2(P,x,y,f[0],f[1],f[2],f[3]))                                                 \
    SFL_SI_LOOP(SIK_SUM1,sil_sum1(P,x,f[0],f[1]))                                                             \
    SFL_SI_LOOP(SIK_SUM2,sil_sum2(P,f[0],f[1]))                                                               \
    SFL_SI_LOOP(SIK_XR,sil_xr(P,x,y,f[0],f[1],f[2],f[3],f[4]))                                                \
    SFL_SI_LOOP(SIK_PUPD,sil_pupd(P,x,y,f[0],f[1],f[2]))                                                      \
    SFL_SI_LOOP(SIK_ACCEL,sis_accel(P,x,y,f[0],f[1],f[2],b[3],b[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13])) \
    SFL_SI_LOOP(SIK_SVEL,sis_stage_vel(P,x,y,f[0],f[1],f[2],b[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16])) \
    SFL_SI_LOOP(SIK_XFLUXR,sis_xflux_rk(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15])) \
    SFL_SI_LOOP(SIK_YFLUXR,sis_yflux_rk(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15])) \
    SFL_SI_LOOP(SIK_WDROWS,sis_wd_rows(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13])) \
    SFL_SI_LOOP(SIK_WDUPD,sis_wd_update(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8])) \
    SFL_SI_LOOP(SIK_WDSEED,sis_wd_seed(P,x,y,f[0],f[1],f[2],f[3],f[4])) \
    SFL_SI_LOOP(SIK_WDREACH,sis_wd_reach(P,x,y,f[0],f[1],f[2])) \
    SFL_SI_LOOP(SIK_WDCOUNT,sis_wd_count(P,x,y,f[0],f[1],f[2],f[3],f[4])) \
}

namespace sfk32 { SFL_HOST_LOOPS_SI SFL_HOST_LOOPS }
namespace sfk64 { SFL_HOST_LOOPS_SI SFL_HOST_LOOPS }

#endif
