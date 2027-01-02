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

//  A 221 2: the neighbour k of cell q is dry land and a wall for it (sflow_momentum_SI::wall, sflow_drywall): the cell
//  keeps the land as a wall (dwc) and the neighbour, in the grid, is dry with the wet flags of the time
SFL_INL int sis_dwall(const sfl_par P, int q, int k, int in, const device sfl_u8 *dwc, const device sfl_u8 *wet)
{
    return (P.dw!=0 && in==1 && int(dwc[q])==1 && int(wet[k])==0) ? 1 : 0;
}

//  the sides of cell (i,j) towards such a wall: 1 x-, 2 x+, 4 y-, 8 y+
SFL_INL int sis_dwbits(const sfl_par P, int i, int j, int q, const device sfl_u8 *dwc, const device sfl_u8 *wet)
{
    if(P.nwl!=0)
    return 0;

    const int nj = P.nj;

    return sis_dwall(P,q,q-nj,i>0 ? 1 : 0,dwc,wet) + 2*sis_dwall(P,q,q+nj,i<P.nx-1 ? 1 : 0,dwc,wet)
         + 4*sis_dwall(P,q,q-1,j>0 ? 1 : 0,dwc,wet) + 8*sis_dwall(P,q,q+1,j<P.ny-1 ? 1 : 0,dwc,wet);
}

//  one face, direction x (st = nj) or y (st = 1): q the lower cell
SFL_INL void sis_face_a(const sfl_par P, int q, int st,
                        const device sfr *eta, const device sfr *el, const device sfr *dep, const device sfl_u8 *wet,
                        const device sfr *T, const device sfr *mh, const device sfr *ks,
                        device sfr *qf, device sfr *hfo, device sfr *qfo,
                        device sfr *hf, device sfr *alf, device sfr *mff, device sfr *qfa, device sfr *qfn,
                        const device sfr *T2, const device sfr *mh2, const device sfr *met, device sfr *qfd, int mo)
{
    const int qr = q + st;
    const int wl = int(wet[q]), wr = int(wet[qr]);

    //  curvilinear grid (fnorm): the unit normal of the face; mo 0 an i-face (T = V, mh = UH, T2 = U, mh2 = VH), 3 a
    //  j-face (T = U, mh = VH, T2 = V, mh2 = UH)
    sfr nxf = 1.0f, nyf = 0.0f;
    if(P.curv!=0)
    {
        const sfr ln = met[7*q+mo+2];
        nxf = ln>0.0f ? met[7*q+mo]/ln : (mo==0 ? 1.0f : 0.0f);
        nyf = ln>0.0f ? met[7*q+mo+1]/ln : (mo==0 ? 0.0f : 1.0f);
    }
    const sfr dl = dep[q], dr = dep[qr];
    //  (the sheets of REEF3D::HYDRO: the higher bed on every face)
    const sfr df = (wl==1 && wr==1 && P.sht==0) ? 0.5f*(dl + dr) : sfl_min(dl,dr);
    const sfr dlt = sis_de(eta,el,qr,q);
    const sfr qo = qf[q];

    //  face depth: the level upwind of the discharge, the higher one without flow (qs: sflow_momentum_SI::face_depth)
    const sfr qs = P.sht!=0 ? 1.0e-12f : 1.0e-3f*P.a244*sfl_sqrt(P.g*P.a244);
    const int su = (P.first==0 && qo>qs) ? 0 : ((P.first==0 && qo<-qs) ? 1 : (dlt>0.0f ? 1 : 0));
    const int qu = su==1 ? qr : q;
    const sfr h = (eta[qu] + df) + el[qu];
    const sfr hs = (eta[qu] + dep[qu]) + el[qu];
    const sfr H = (h>P.hop && (P.sht!=0 || hs>(sfr(101.0f)/sfr(100.0f))*P.a244)) ? h : 0.0f;

    //  first step: the discharge from the cells
    //  (curvilinear grid: along the face normal, si_begin)
    const sfr uhm = mo==0 ? 0.5f*(mh[q] + mh[qr]) : 0.5f*(mh2[q] + mh2[qr]);
    const sfr vhm = mo==0 ? 0.5f*(mh2[q] + mh2[qr]) : 0.5f*(mh[q] + mh[qr]);
    const sfr qc = P.curv!=0 ? uhm*nxf + vhm*nyf : 0.5f*(mh[q] + mh[qr]);
    const sfr qq = P.first!=0 ? (H>0.0f ? qc : 0.0f) : qo;

    //  depth of the gravity term between two deep cells: the mean of the cells
    const sfr hl = sfl_wl(eta[q],el[q],dl), hr = sfl_wl(eta[qr],el[qr],dr);
    const int deep = (wl==1 && wr==1 && hl>10.0f*P.a244 && hr>10.0f*P.a244) ? 1 : 0;
    const sfr hm = 0.5f*(hl + hr);

    //  implicit bed friction
    sfr al = 1.0f;

    if(P.fric!=0 && H>0.0f)
    {
        const sfr hb = (deep==1 && P.sht==0) ? hm : H;
        //  (vegetation, A 239 1: bed and plants as one resistance)
        const sfr cb = P.g*sfl_cbrt(0.5f*(ks[2*q] + ks[2*qr]))/(400.0f*sfl_cbrt(hb));
        const sfr cf = P.vg>0 ? sfl_veg_face(P,ks,q,qr,cb,hb) : cb;
        const sfr un = qq/hb;
        //  curvilinear grid: the tangential part of the mean cell velocity (sflow_momentum_SI::friction)
        const sfr um = mo==0 ? 0.5f*(T2[q] + T2[qr]) : 0.5f*(T[q] + T[qr]);
        const sfr vm = mo==0 ? 0.5f*(T[q] + T[qr]) : 0.5f*(T2[q] + T2[qr]);
        const sfr ut = P.curv!=0 ? -um*nyf + vm*nxf : 0.5f*(T[q] + T[qr]);
        //  the waves at the bed (SFA_KS2)
        const sfr uw2 = 0.5f*P.wvr*P.wvr*(ks[2*q+1] + ks[2*qr+1]);
        al = 1.0f/(1.0f + P.dt*cf*sfl_sqrt(un*un + ut*ut + uw2)/hb);
    }

    //  the sheets of REEF3D::HYDRO: not where the water does not stand over the bed step of the face (mlflux_faces: step)
    const int ql = dlt>0.0f ? q : qr;
    const int stp = (P.sht!=0 && (eta[ql] + sfl_min(dl,dr)) + el[ql]<=10.0f*P.a244) ? 1 : 0;
    const int mf = (H>0.0f && deep==1 && stp==0) ? 1 : 0;
    const sfr Hm = mf==1 ? hm : H;

    //  time levels: depth and advecting discharge at t^{n+1/2}
    //  (none with the sheets of REEF3D::HYDRO and the hydrostatic A 210 12/13: tlev)
    const sfr tr = P.tlv!=0 ? P.r : 0.0f;
    const sfr e1 = 1.0f + 0.5f*tr, e0 = 0.5f*tr;
    const sfr ho = hfo[q];

    hf[q] = (Hm>0.0f && ho>0.0f) ? sfl_max(e1*Hm - e0*ho,P.a244) : Hm;
    hfo[q] = Hm;

    //  hydrostatic: the extrapolation limited with the rate of change of the step before (sflow_momentum_SI::nh_levels)
    const sfr w = P.first!=0 ? 0.0f : (qq - qfo[q])*(tr/P.dt);
    const sfr wo = qfd[q];
    sfr qh = P.first!=0 ? qq : e1*qq - e0*qfo[q];
    if(P.nh==0)
    {
        if(w*wo<=0.0f)
        qh = qq;
        else if(sfl_abs(w)>2.0f*sfl_abs(wo))
        qh = qq + P.dt*wo;
    }
    qfd[q] = w;
    qfa[q] = qh;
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

//  a face towards a solid inside the grid: closed, as a wall of the edge (sflow_momentum_SI::face_depth: no face depth)
SFL_INL void sis_face_w(int q, device sfr *qf, device sfr *hfo, device sfr *qfo, device sfr *hf, device sfr *alf,
                        device sfr *mff, device sfr *qfa, device sfr *qfn)
{
    hf[q] = 0.0f;
    hfo[q] = 0.0f;
    alf[q] = 1.0f;
    mff[q] = 0.0f;
    qf[q] = 0.0f;
    qfn[q] = 0.0f;
    qfo[q] = 0.0f;
    qfa[q] = 0.0f;
}

SFL_INL void sis_xface_a(const sfl_par P, int j, int gi,
                         const device sfr *eta, const device sfr *el, const device sfr *dep, const device sfl_u8 *wet,
                         const device sfr *V, const device sfr *uh, const device sfr *ks,
                         device sfr *qx, device sfr *hxo, device sfr *qxo,
                         device sfr *hx, device sfr *alx, device sfr *mfx, device sfr *qxa, device sfr *qxn,
                         const device sfr *ed, const device sfl_u8 *fl,
                         const device sfr *U, const device sfr *vh, const device sfr *met, device sfr *qxd)
{
    const int i = gi-1;
    const int q = sfl_q(i,j,P.nj);

    if(i>=0 && i<P.nx-1 && int(fl[q])==1 && int(fl[q+P.nj])==1)
    sis_face_a(P,q,P.nj,eta,el,dep,wet,V,uh,ks,qx,hxo,qxo,hx,alx,mfx,qxa,qxn,U,vh,met,qxd,0);
    else
    if(i>=0 && i<P.nx-1)
    sis_face_w(q,qx,hxo,qxo,hx,alx,mfx,qxa,qxn);
    else
    sis_face_e(q,ed,P.ny,i<0 ? 0 : 1,j,qx,qxo,hx,alx,mfx,qxa,qxn);
}

SFL_INL void sis_yface_a(const sfl_par P, int gj, int i,
                         const device sfr *eta, const device sfr *el, const device sfr *dep, const device sfl_u8 *wet,
                         const device sfr *U, const device sfr *vh, const device sfr *ks,
                         device sfr *qy, device sfr *hyo, device sfr *qyo,
                         device sfr *hy, device sfr *aly, device sfr *mfy, device sfr *qya, device sfr *qyn,
                         const device sfr *ed, const device sfl_u8 *fl,
                         const device sfr *V, const device sfr *uh, const device sfr *met, device sfr *qyd)
{
    const int j = gj-1;
    const int q = sfl_q(i,j,P.nj);

    if(j>=0 && j<P.ny-1 && int(fl[q])==1 && int(fl[q+1])==1)
    sis_face_a(P,q,1,eta,el,dep,wet,U,vh,ks,qy,hyo,qyo,hy,aly,mfy,qya,qyn,V,uh,met,qyd,3);
    else
    if(j>=0 && j<P.ny-1)
    sis_face_w(q,qy,hyo,qyo,hy,aly,mfy,qya,qyn);
    else
    sis_face_e(q,ed,P.nx,j<0 ? 0 : 1,i,qy,qyo,hy,aly,mfy,qya,qyn);
}

//  what the gravity term gets on top of A 227 at the Froude number fr (sflow_momentum_SI::gravity_theta)
SFL_INL sfr sis_gth(const sfl_par P, sfr fr)
{
    const sfr wf = fr<=0.5f ? 0.0f : (fr>=1.0f ? 1.0f : (fr - 0.5f)/0.5f);
    const sfr d = P.thg==1 ? sfr(6.0f)/sfr(10.0f)*fr*fr
                           : fr*(1.0f + 0.5f*fr)/(1.0f + fr) - (P.th - 0.5f)*(2.0f - fr*fr);

    return sfl_min((1.0f - wf)*sfl_max(d,0.0f),sfl_max(1.0f - P.th,0.0f));
}

//  the cell at the start of the step; U, V in: the velocities of the end of the last step (friction), out: the
//  velocities of the predictor
SFL_INL void sis_cell_a(const sfl_par P, int j, int i,
                        const device sfr *eta, const device sfr *el, const device sfr *dep, const device sfl_u8 *wet,
                        device sfr *U, device sfr *V, const device sfr *uh, const device sfr *vh, const device sfr *ks2,
                        device sfr *wlo, device sfr *wlh, device sfr *alc, device sfl_u8 *hoc, device sfl_u8 *bca,
                        const device sfr *rdx, const device sfr *rdy, device sfr *wlq, device sfr *fwc,
                        const device sfl_u8 *dwc, const device sfl_u8 *fl, const device sfr *met, device sfr *thg)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const int w = int(wet[q]);
    const sfr h = sfl_wl(eta[q],el[q],dep[q]);

    //  time level of the depth: from two wet levels (nh_levels)
    const sfr tr = P.tlv!=0 ? P.r : 0.0f;
    const sfr e1 = 1.0f + 0.5f*tr, e0 = 0.5f*tr;
    const sfr ho = wlo[q];

    wlh[q] = (ho>P.a244 && h>P.a244) ? sfl_max(e1*h - e0*ho,P.a244) : h;
    wlq[q] = (ho>P.a244 && h>P.a244) ? sfl_max((1.0f + tr)*h - tr*ho,P.a244) : h;
    wlo[q] = h;

    //  implicit bed friction of the cell
    const sfr u = U[q], v = V[q];
    sfr al = 1.0f;

    if(P.fric!=0 && w==1 && h>P.a244)
    {
        const sfr cb = ks2[2*q]/sfl_cbrt(h);
        const sfr cf = P.vg>0 ? sfl_veg_cell(P,ks2,q,cb,h) : cb;
        al = 1.0f/(1.0f + P.dt*cf*sfl_sqrt(u*u + v*v + P.wvr*P.wvr*ks2[2*q+1])/h);
    }

    alc[q] = al;

    //  fourth-order operators: wet deep cells in slow flow without a step of the depth to a neighbour, where the
    //  step resolves the gravity wave
    //  (A 221 2: not towards dry land the cell keeps as a wall)
    //  (a neighbour of the fluid: not outside the grid, not a solid)
    const sfr je = (int(fl[q+nj])==1 && sis_dwall(P,q,q+nj,1,dwc,wet)==0) ? sfl_abs(sfl_wl(eta[q+nj],el[q+nj],dep[q+nj]) - h) : 0.0f;
    const sfr jw = (int(fl[q-nj])==1 && sis_dwall(P,q,q-nj,1,dwc,wet)==0) ? sfl_abs(sfl_wl(eta[q-nj],el[q-nj],dep[q-nj]) - h) : 0.0f;
    const sfr jn = (int(fl[q+1])==1 && sis_dwall(P,q,q+1,1,dwc,wet)==0) ? sfl_abs(sfl_wl(eta[q+1],el[q+1],dep[q+1]) - h) : 0.0f;
    const sfr js = (int(fl[q-1])==1 && sis_dwall(P,q,q-1,1,dwc,wet)==0) ? sfl_abs(sfl_wl(eta[q-1],el[q-1],dep[q-1]) - h) : 0.0f;
    sfr dxm = 1.0f/sfl_max(rdx[i+3],rdy[j+3]);

    //  curvilinear grid: the cell width from inv2 (fast_begin, sflow_timestep_SI)
    if(P.curv!=0)
    {
        const sfr ar = met[7*q+6];
        const sfr a1 = 0.5f*(met[7*q+2] + met[7*(q-nj)+2]), a2 = 0.5f*(met[7*q+5] + met[7*(q-1)+5]);
        dxm = sfl_sqrt(2.0f/sfl_max((a1*a1 + a2*a2)/(ar*ar),1.0e-20f));
    }

    const sfr mm = uh[q]*uh[q] + vh[q]*vh[q];
    //  the Courant number of the shortest wave of the grid at most 1, with the phase speed of the model (non-hydrostatic:
    //  kh = pi h rd, rd = sqrt(1/dx^2 + 1/dy^2)); non-hydrostatic: that of the long wave at most 1.5, with A 220 3 1.3,
    //  or 1 with theta below 0.55 (sflow_momentum_SI::ho_begin)
    const sfr pi = sfr(3.14159274101257324f) - sfr(8.742278e-8f);     //  pi in float and (to 4e-15) in double
    const sfr rd = sfl_sqrt(rdx[i+3]*rdx[i+3] + rdy[j+3]*rdy[j+3]);
    const sfr kh = pi*h*rd;
    const sfr dk = P.nh!=0 ? (1.0f + P.bdisp*kh*kh)/(1.0f + (P.bdisp + 1.0f/3.0f)*kh*kh) : 1.0f;
    const sfr cr = sfl_sqrt(P.g*h)*P.dt*rd;
    const sfr cm = P.bdisp>0.0f ? (P.th<0.549f ? 1.0f : 1.3f) : 1.5f;
    const int fc = (cr*sfl_sqrt(dk)<=1.0f && (P.nh==0 || cr<=cm)) ? 1 : 0;
    const int f = (w==1 && h>10.0f*P.a244 && mm<0.25f*P.g*h*h*h && sfl_max(je,jw)<h/10.0f
                   && fc==1 && sfl_max(jn,js)<h/10.0f) ? 1 : 0;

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

    //  theta of the gravity term (fast_theta)
    thg[q] = (P.thg!=0 && w==1 && h>sfl_max(10.0f*P.a244,P.a232)) ? P.th + sis_gth(P,fr) : P.th;
}

//  limited slope of the BCG face values
SFL_INL sfr sis_slope(sfr fm, sfr f0, sfr fp, sfr dm, sfr dp, int om, int op)
{
    const sfr sl = (f0 - fm)/dm, sr = (fp - f0)/dp, sc = (fp - fm)/(dm + dp);
    const sfr th = sfr(13.0f)/sfr(10.0f);
    const sfr m = sfl_min(sfl_min(th*sfl_abs(sl),th*sfl_abs(sr)),sfl_abs(sc));

    return (om==0 || op==0 || sl*sr<=0.0f) ? 0.0f : (sl>0.0f ? m : -m);
}

//  the sheets of REEF3D::HYDRO (sflow_momentum_SI::fall): the factor of the gravity term of cell q towards its neighbour qn,
//  qo the cell on the other side; the levels of t^n
SFL_INL sfr sis_fall(const sfl_par P, int q, int qn, int qo, const device sfr *eta, const device sfr *el, const device sfr *dep,
                     const device sfl_u8 *fl)
{
    if(P.sht==0)
    return 1.0f;

    const sfr h = sfl_wl(eta[q],el[q],dep[q]);

    //  (the film with the round-off of the sum of the level and the bed, hop)
    if(h<=P.hop || (eta[q] + dep[qn]) + el[q]>0.0f)
    return 1.0f;

    if(int(fl[qo])!=1)
    return 0.0f;

    return 1.0f - sfl_min(sfl_max(((eta[qo] + dep[q]) + el[qo])/h,0.0f),1.0f);
}

//  ... the weight of the predictor of the lower cell q of the face to qr (sflow_momentum_SI::face_weights), 1/2 without them
SFL_INL sfr sis_weight(const sfl_par P, int q, int qr, const device sfr *eta, const device sfr *el, const device sfr *dep)
{
    if(P.sht==0)
    return 0.5f;

    const sfr df = sfl_min(dep[q],dep[qr]);
    const sfr h0 = (eta[q] + dep[q]) + el[q], h1 = (eta[qr] + dep[qr]) + el[qr];
    const sfr c0 = (eta[q] + df) + el[q], c1 = (eta[qr] + df) + el[qr];
    const sfr w0 = h0<=P.hop ? 0.0f : (c0<=0.0f ? 0.0f : (c0>=h0 ? 1.0f : c0/h0));
    const sfr w1 = h1<=P.hop ? 0.0f : (c1<=0.0f ? 0.0f : (c1>=h1 ? 1.0f : c1/h1));

    return (w0 + w1)>0.0f ? w0/(w0 + w1) : 0.5f;
}

//  gravity term of t^n in a cell, direction x (st = nj) or y (st = 1): -g d eta/dx over the wet neighbours, a wall
//  (wm, wp: the edge of the grid without an open edge) as a zero gradient (src_cell); with the ship pressure (X 10 3)
//  the level eta + sps (src_lev; here sps is that of t^n, SIA_SPN)
SFL_INL sfr sis_src(const sfl_par P, int q, int st, const device sfr *eta, const device sfr *el,
                    const device sfl_u8 *bca, sfr dm, sfr dp, int wm, int wp, const device sfr *sps, int sb,
                    const device sfr *dep, const device sfl_u8 *fl)
{
    //  sb: a hydraulic structure closes the side (1 the lower, 2 the upper one): the cell behind it does not count (src_ok)
    const int op = (sb&2)!=0 ? 0 : int(bca[q+st]), om = (sb&1)!=0 ? 0 : int(bca[q-st]);
    const int mp = (op==1 || wp==1) ? 1 : 0, mm = (om==1 || wm==1) ? 1 : 0;
    const int qp = op==1 ? q+st : q, qm = om==1 ? q-st : q;
    sfr d = P.ship!=0 ? sis_de(eta,el,qp,qm) + (sps[qp] - sps[qm]) : sis_de(eta,el,qp,qm);

    //  the sheets of REEF3D::HYDRO: the level of a neighbour as fall_lev takes it
    if(P.sht!=0)
    {
        const sfr dq = sis_de(eta,el,qp,q) + (P.ship!=0 ? sps[qp] - sps[q] : 0.0f), dr = sis_de(eta,el,qm,q) + (P.ship!=0 ? sps[qm] - sps[q] : 0.0f);
        d = sis_fall(P,q,qp,q-st,eta,el,dep,fl)*dq - sis_fall(P,q,qm,q+st,eta,el,dep,fl)*dr;
    }

    return (mp==1 && mm==1) ? -P.g*d/(dm + dp) : (op==1 ? -P.g*d/dp : (om==1 ? -P.g*d/dm : 0.0f));
}

//  walls of cell (i,j): 1 x-, 2 x+, 4 y-, 8 y+; the edges of the grid without an open edge, and solids inside it
//  (sflow_momentum_SI::wall)
SFL_INL int sis_walls(const sfl_par P, int i, int j, const device sfr *edx, const device sfr *edy, const device sfl_u8 *fl)
{
    if(P.nwl!=0)
    return 0;

    const int q = sfl_q(i,j,P.nj);
    const int a = (i==0 ? sis_type(edx,P.ny,0,j)==0 : int(fl[q-P.nj])==0) ? 1 : 0;
    const int b = (i==P.nx-1 ? sis_type(edx,P.ny,1,j)==0 : int(fl[q+P.nj])==0) ? 2 : 0;
    const int c = (j==0 ? sis_type(edy,P.nx,0,i)==0 : int(fl[q-1])==0) ? 4 : 0;
    const int d = (j==P.ny-1 ? sis_type(edy,P.nx,1,i)==0 : int(fl[q+1])==0) ? 8 : 0;

    return a + b + c + d;
}

//  A 221 2 (drywall_cells, sflow_drywall::cliff), at the start of the step: a wet cell deeper than its cell size whose
//  dry neighbours in the grid (the diagonals too) are all land above its level
SFL_INL void sis_cliff(const sfl_par P, int j, int i, const device sfr *eta, const device sfr *el, const device sfr *dep,
                       const device sfl_u8 *wet, const device sfr *rdx, const device sfr *rdy, device sfl_u8 *dwc, const device sfl_u8 *fl)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const sfr e = eta[q] + el[q];
    const sfr h = (eta[q] + dep[q]) + el[q];
    const sfr dx = sfl_max(1.0f/rdx[i+3],1.0f/rdy[j+3]);
    int ok = (int(wet[q])==1 && h>dx) ? 1 : 0;

    for(int a=-1; a<=1; ++a)
    for(int c=-1; c<=1; ++c)
    {
        const int in = (i+a>=0 && i+a<P.nx && j+c>=0 && j+c<P.ny && (a!=0 || c!=0)) ? 1 : 0;
        const int k = q + a*nj + c;

        //  a solid: as a cell outside the grid of sflow_drywall::cliff (a side one ends it, a corner one does not count)
        const int so = (in==1 && int(fl[k])==0) ? 1 : 0;

        ok = (so==0 && in==1 && int(wet[k])==0 && e + dep[k]>=0.0f) ? 0 : ok;
        ok = (so==1 && (a==0 || c==0)) ? 0 : ok;
    }

    dwc[q] = sfl_u8(ok);
}

//  the ghost cells of the solids inside the grid (sflow_momentum_func::vel_bc, wall_bc): the velocities mirrored, the
//  normal one reversed, in the order of the boundary list (an entry: cell, step outwards, ghost depth, 1 a face of x);
//  one work item
SFL_INL void sis_solid_ghost(const sfl_par P, int j, int i, const device sfr *gl, device sfr *U, device sfr *V,
                             const device sfr *gn)
{
    if(i!=0 || j!=0)
    return;

    for(int n=0; n<P.ngl; ++n)
    {
        const int q = int(gl[4*n]), d = int(gl[4*n+1]), gd = int(gl[4*n+2]);
        const sfr su = int(gl[4*n+3])==1 ? -1.0f : 1.0f;

        //  curvilinear grid: the normal component reversed (sflow_curv::wall_mirror)
        if(P.curv!=0)
        {
            const sfr nx = gn[2*n], ny = gn[2*n+1];
            for(int k=0; k<gd; ++k)
            {
                const sfr un = U[q-k*d]*nx + V[q-k*d]*ny;
                U[q+(k+1)*d] = U[q-k*d] - 2.0f*un*nx;
                V[q+(k+1)*d] = V[q-k*d] - 2.0f*un*ny;
            }
            continue;
        }

        for(int k=0; k<gd; ++k)
        {
            U[q+(k+1)*d] = su*U[q-k*d];
            V[q+(k+1)*d] = -su*V[q-k*d];
        }
    }
}

//  the same as single copies, each ghost cell once (the last entry of the list that writes it), when no copy reads a
//  ghost cell: a work item per copy
SFL_INL void sis_solid_ghost_p(const sfl_par P, int j, int i, const device sfr *gt, device sfr *U, device sfr *V,
                               const device sfr *gn)
{
    const int c = j;
    const int dst = int(gt[3*c]), src = int(gt[3*c+1]);
    const sfr su = gt[3*c+2];

    //  curvilinear grid: the normal component reversed (sflow_curv::wall_mirror); the normals of the copies in gn after
    //  those of the list
    if(P.curv!=0)
    {
        const sfr nx = gn[2*(P.gno+c)], ny = gn[2*(P.gno+c)+1];
        const sfr un = U[src]*nx + V[src]*ny;
        U[dst] = U[src] - 2.0f*un*nx;
        V[dst] = V[src] - 2.0f*un*ny;
        return;
    }

    U[dst] = su*U[src];
    V[dst] = -su*V[src];
}

//  The ghost cells of the solids inside the grid for the explicit step (A 210 2/3): the level of the cell at the solid
//  (sflow_eta::update, gcsl Neumann), the velocities mirrored with the normal one reversed (sflow_momentum_func::vel_bc)
//  and the momenta as the velocity times the depth of the ghost cell (sflow_momentum_func::ghostcells), in the order of
//  the boundary list (sis_solid_ghost); one work item
SFL_INL void sfl_solid_ghost_e(const sfl_par P, int j, int i, const device sfr *gl, device sfr *eta, device sfr *el,
                               device sfr *U, device sfr *V, device sfr *UH, device sfr *VH, const device sfr *dep,
                               const device sfr *gn)
{
    if(i!=0 || j!=0)
    return;

    for(int n=0; n<P.ngl; ++n)
    {
        const int q = int(gl[4*n]), d = int(gl[4*n+1]), gd = int(gl[4*n+2]);

        for(int k=0; k<gd; ++k)
        {
            eta[q+(k+1)*d] = eta[q];
            el[q+(k+1)*d] = el[q];
        }
    }

    //  the corners (ghostcell::dgcslpol4, Y 40 1/3): the diagonal ghost cell of a cell at a corner takes its level,
    //  after the list (entries ngl .. ngl+ndg-1: cell, step to the diagonal cell)
    for(int n=P.ngl; n<P.ngl+P.ndg; ++n)
    {
        const int q = int(gl[4*n]), d = int(gl[4*n+1]);
        eta[q+d] = eta[q];
        el[q+d] = el[q];
    }

    for(int n=0; n<P.ngl; ++n)
    {
        const int q = int(gl[4*n]), d = int(gl[4*n+1]), gd = int(gl[4*n+2]);
        const sfr su = int(gl[4*n+3])==1 ? -1.0f : 1.0f;

        //  curvilinear grid: the normal component reversed (sflow_curv::wall_mirror)
        if(P.curv!=0)
        {
            const sfr nx = gn[2*n], ny = gn[2*n+1];
            for(int k=0; k<gd; ++k)
            {
                const sfr un = U[q-k*d]*nx + V[q-k*d]*ny;
                U[q+(k+1)*d] = U[q-k*d] - 2.0f*un*nx;
                V[q+(k+1)*d] = V[q-k*d] - 2.0f*un*ny;
            }
            continue;
        }

        for(int k=0; k<gd; ++k)
        {
            U[q+(k+1)*d] = su*U[q-k*d];
            V[q+(k+1)*d] = -su*V[q-k*d];
        }
    }

    for(int n=0; n<P.ngl; ++n)
    {
        const int q = int(gl[4*n]), d = int(gl[4*n+1]), gd = int(gl[4*n+2]);

        for(int k=0; k<gd; ++k)
        {
            const int g = q+(k+1)*d;
            const sfr h = sfl_wl(eta[g],el[g],dep[g]);
            UH[g] = U[g]*h;
            VH[g] = V[g]*h;
        }
    }
}

//  the same as single copies, each ghost cell once (its last entry: ghost cell, source of the velocities, the cell whose
//  level it takes, sign of U; sign 0: a diagonal ghost cell of a corner only, the level alone), when no copy reads a
//  ghost cell: work item j per copy
SFL_INL void sfl_solid_ghost_ep(const sfl_par P, int j, int i, const device sfr *gx, device sfr *eta, device sfr *el,
                                device sfr *U, device sfr *V, device sfr *UH, device sfr *VH, const device sfr *dep,
                                const device sfr *gn)
{
    const int c = j;
    const int dst = int(gx[4*c]), src = int(gx[4*c+1]), cell = int(gx[4*c+2]);
    const sfr su = gx[4*c+3];

    eta[dst] = eta[cell];
    el[dst] = el[cell];

    if(su==0.0f)
    return;

    //  curvilinear grid: the normal component reversed (sflow_curv::wall_mirror); gn: after the entries of the list
    if(P.curv!=0)
    {
        const sfr nx = gn[2*(P.gno+c)], ny = gn[2*(P.gno+c)+1];
        const sfr un = U[src]*nx + V[src]*ny;
        U[dst] = U[src] - 2.0f*un*nx;
        V[dst] = V[src] - 2.0f*un*ny;
    }
    else
    {
        U[dst] = su*U[src];
        V[dst] = -su*V[src];
    }

    const sfr h = sfl_wl(eta[dst],el[dst],dep[dst]);
    UH[dst] = U[dst]*h;
    VH[dst] = V[dst]*h;
}

//  ------------------------------------------------------------------------------------------------------------------
//  The explicit step (A 210 2/3) with the non-hydrostatic pressure A 220 2/3 (sflow_pjm_quad, sflow_device_ex.cpp).
//  P (Pn) is p/W 1. xw: the walls of a cell, as the CPU step holds them (bits: 1 x+ a closed wall, 2 x- a closed wall,
//  4 x+ in- or outflow (pressure 0), 8 x- in- or outflow, 16 y+ outside, 32 y- outside). dpx, dpy: the distances of
//  the cell centres (DXP, DYP)

struct sis_v2 {sfr x, y;};

//  curvilinear grid: the gradient of the cell q from the values of its four neighbours (sflow_curv::grad5)
SFL_INL sis_v2 sis_g5(int q, sfr fE, sfr fW, sfr fN, sfr fS, const device sfr *cg)
{
    const sfr fe = fE - fW, fn = fN - fS;
    const sfr xe = cg[7*q+2], ye = cg[7*q+3], xn = cg[7*q+4], yn = cg[7*q+5], det = cg[7*q+6];
    sis_v2 g;
    g.x = sfl_abs(det)>0.0f ? (fe*yn - ye*fn)/det : 0.0f;
    g.y = sfl_abs(det)>0.0f ? (xe*fn - fe*xn)/det : 0.0f;
    return g;
}

//  the cell q2 is dry land that is a wall of a deep cell (sflow_drywall::wall, A 221 2)
SFL_INL int sfx_dwall(const sfl_par P, int q2, const device sfl_u8 *wet, const device sfl_u8 *fl)
{
    return (P.dw!=0 && int(fl[q2])==1 && int(wet[q2])==0) ? 1 : 0;
}

//  the velocity the update of the stage starts from (sflow_momentum_func::stage: Un, Vn)
SFL_INL void sfx_begin(const sfl_par P, int j, int i, const device sfr *eta0, const device sfr *el0, const device sfr *dep,
                       const device sfr *uh0, const device sfr *vh0, const device sfr *U, const device sfr *V,
                       const device sfl_u8 *fl, device sfr *un, device sfr *vn)
{
    const int q = sfl_q(i,j,P.nj);
    const sfr h = sfl_wl(eta0[q],el0[q],dep[q]);
    const sfr wln = h>P.a244 ? h : 1.0e20f;

    if(int(fl[q])==1)
    {
        un[q] = P.a*uh0[q]/wln + (1.0f - P.a)*U[q];
        vn[q] = P.a*vh0[q]/wln + (1.0f - P.a)*V[q];
    }
}

//  the flux of the vertical momentum WH of a face (sflow_HLL::aij_W with the face states of start_W; walls: none)
//  (curvilinear grid, sflow_curv::flux: the normal velocity of the face U nx + V ny of the reconstructed U and V, ot the
//  velocity of the other direction, mo 0 an i-face, 3 a j-face; walls none, sflow_curv::flux_bc)
SFL_INL sfr sfx_wf(const sfl_par P, int q, int st, int n, int nn, const device sfr *c, int cs,
                   const device sfr *e, const device sfr *l, const device sfr *un, const device sfr *wh,
                   const device sfr *dep, const device sfl_u8 *wet, const device sfl_u8 *flg, const device sfr *sp,
                   const device sfr *ot, const device sfr *met, int mo, const device sfr *lid, const device sfl_u8 *mld)
{
    const int q1 = q-2*st, q2 = q-st, q4 = q+st, q5 = q+2*st, q6 = q+3*st;
    const int o = n+3;
    const int wL = int(wet[q]), wR = int(wet[q4]);
    const int ww = wL*wR;
    const int mb = mo==0 ? 1 : 2;
    const int cl = sfl_code(P.g,wet,flg,mld,mb,e,l,dep,un,ot,q,st);
    const int cr = sfl_code(P.g,wet,flg,mld,mb,e,l,dep,un,ot,q4,st);

    //  X 402 1: the level of the faces from the surface of the pressure head, as sfl_face
    const sfr ps = P.xps!=0 ? -0.5f*(sp[q] + sp[q4]) : 0.0f;
    sfr el = P.xps!=0 ? sfl_weno_l(e[q1]+sp[q1],e[q2]+sp[q2],e[q]+sp[q],e[q4]+sp[q4],e[q5]+sp[q5],c,o,cs,cl,P.psi) + ps
                      : sfl_weno_l(e[q1],e[q2],e[q],e[q4],e[q5],c,o,cs,cl,P.psi);
    sfr er = P.xps!=0 ? sfl_weno_r(e[q2]+sp[q2],e[q]+sp[q],e[q4]+sp[q4],e[q5]+sp[q5],e[q6]+sp[q6],c,o+18*cs,cs,cr,P.psi) + ps
                      : sfl_weno_r(e[q2],e[q],e[q4],e[q5],e[q6],c,o+18*cs,cs,cr,P.psi);
    sfr ul = sfl_weno_l(un[q1],un[q2],un[q],un[q4],un[q5],c,o,cs,cl,P.psi);
    sfr ur = sfl_weno_r(un[q2],un[q],un[q4],un[q5],un[q6],c,o+18*cs,cs,cr,P.psi);
    sfr tl = sfl_weno_l(wh[q1],wh[q2],wh[q],wh[q4],wh[q5],c,o,cs,cl,P.psi);
    sfr tr = sfl_weno_r(wh[q2],wh[q],wh[q4],wh[q5],wh[q6],c,o+18*cs,cs,cr,P.psi);

    if(P.curv!=0)
    {
        const sfr fsx = met[7*q+mo], fsy = met[7*q+mo+1], fln = met[7*q+mo+2];
        const sfr nxf = fln>0.0f ? fsx/fln : (mo==0 ? 1.0f : 0.0f);
        const sfr nyf = fln>0.0f ? fsy/fln : (mo==0 ? 0.0f : 1.0f);
        const sfr vl = sfl_weno_l(ot[q1],ot[q2],ot[q],ot[q4],ot[q5],c,o,cs,cl,P.psi);
        const sfr vr = sfl_weno_r(ot[q2],ot[q],ot[q4],ot[q5],ot[q6],c,o+18*cs,cs,cr,P.psi);

        ul = mo==0 ? ul*nxf + vl*nyf : vl*nxf + ul*nyf;
        ur = mo==0 ? ur*nxf + vr*nyf : vr*nxf + ur*nyf;
    }

    const sfr df = sfl_df(dep[q],dep[q4],wL,wR);
    sfr Dl = sfl_max(el + df,P.a244);
    sfr Dr = sfl_max(er + df,P.a244);
    const sfr hL = sfl_wl(e[q],l[q],dep[q]), hR = sfl_wl(e[q4],l[q4],dep[q4]);

    Dl = ww==1 ? Dl : (wL==1 ? hL : (wR==1 ? hR : hL));
    Dr = ww==1 ? Dr : (wL==1 ? hL : hR);
    ul = ww==1 ? ul : 0.0f;
    ur = ww==1 ? ur : 0.0f;
    tl = ww==1 ? tl : 0.0f;
    tr = ww==1 ? tr : 0.0f;

    const sfr lf = P.rig!=0 ? 0.5f*(lid[q] + lid[q4]) : 0.0f;
    const sfl_speeds s = sfl_signal(ul,ur,Dl+lf,Dr+lf,wL,wR,P.g);
    const sfr ft = sfl_hll(s.sl,s.sr,ul*tl,ur*tr,tr-tl);

    return (int(flg[q])==0 || int(flg[q4])==0) ? 0.0f : ft;
}

SFL_INL void sfx_wxface(const sfl_par P, int j, int gi, const device sfr *eta, const device sfr *el, const device sfr *U,
                        const device sfr *WH, const device sfr *dep, const device sfl_u8 *wet, const device sfr *cx,
                        const device sfl_u8 *fl, device sfr *FW, const device sfr *sp, const device sfr *V,
                        const device sfr *met, const device sfr *lid, const device sfl_u8 *mld)
{
    const int i = gi - 1;
    const int q = sfl_q(i,j,P.nj);
    FW[q] = sfx_wf(P,q,P.nj,i,P.nx,cx,P.nx+6,eta,el,U,WH,dep,wet,fl,sp,V,met,0,lid,mld);
}

SFL_INL void sfx_wyface(const sfl_par P, int gj, int i, const device sfr *eta, const device sfr *el, const device sfr *V,
                        const device sfr *WH, const device sfr *dep, const device sfl_u8 *wet, const device sfr *cy,
                        const device sfl_u8 *fl, device sfr *FW, const device sfr *sp, const device sfr *U,
                        const device sfr *met, const device sfr *lid, const device sfl_u8 *mld)
{
    const int j = gj - 1;
    const int q = sfl_q(i,j,P.nj);
    FW[q] = sfx_wf(P,q,1,j,P.ny,cy,P.nj,eta,el,V,WH,dep,wet,fl,sp,U,met,3,lid,mld);
}

//  the non-hydrostatic cells (sflow_pressure_nh::active): wet (A 221 2: deep = wet), next to a dry cell only at a cliff
//  (sflow_drywall::cliff; a solid next to it as the wet flag of its ghost cell gs, the edge of the grid as the cell
//  itself), else not next to a step of the bed steeper than 1 per cell (fluid neighbours)
SFL_INL void sfx_act(const sfl_par P, int j, int i, const device sfr *eta, const device sfr *el, const device sfr *dep,
                     const device sfl_u8 *wet, const device sfl_u8 *fl, const device sfr *gs, const device sfr *dpx,
                     const device sfr *dpy, const device sfr *rdx, const device sfr *rdy, device sfl_u8 *act,
                     const device sfl_u8 *brk)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    int a = (int(fl[q])==1 && int(wet[q])==1) ? 1 : 0;

    //  a breaking cell (A 246): hydrostatic
    const int nb = (P.a246>0 && int(brk[q])>0) ? 1 : 0;

    //  the wet flag the CPU holds for a neighbour: a solid that of the cell its ghost cell copies, outside the grid the cell
    const int qe = q+nj, qw = q-nj, qn = q+1, qs = q-1;
    const int we = int(fl[qe])==1 ? int(wet[qe]) : (gs[qe]>=0.0f ? int(wet[int(gs[qe])]) : int(wet[q]));
    const int ww = int(fl[qw])==1 ? int(wet[qw]) : (gs[qw]>=0.0f ? int(wet[int(gs[qw])]) : int(wet[q]));
    const int wn = int(fl[qn])==1 ? int(wet[qn]) : (gs[qn]>=0.0f ? int(wet[int(gs[qn])]) : int(wet[q]));
    const int ws = int(fl[qs])==1 ? int(wet[qs]) : (gs[qs]>=0.0f ? int(wet[int(gs[qs])]) : int(wet[q]));

    //  next to a dry cell: the cliff decides (sflow_pressure_nh::active returns before the rule of the steps)
    const int nd = (we==0 || ww==0 || wn==0 || ws==0) ? 1 : 0;

    if(a==1 && nd==1)
    {
        //  sflow_drywall::cliff
        const sfr e = eta[q] + el[q];
        const sfr dxn = 1.0f/rdx[i+3], dyn = 1.0f/rdy[j+3];
        int c = (P.dw!=0 && e + dep[q] > sfl_max(dxn,dyn)) ? 1 : 0;

        //  reach: a dry neighbour the water of the cell runs onto (a side one outside the fluid ends the cliff, a
        //  corner one does not count)
        const int re = we!=0 ? 0 : (int(fl[qe])==0 ? 1 : (e + dep[qe]>=0.0f ? 1 : 0));
        const int rw = ww!=0 ? 0 : (int(fl[qw])==0 ? 1 : (e + dep[qw]>=0.0f ? 1 : 0));
        const int rn = wn!=0 ? 0 : (int(fl[qn])==0 ? 1 : (e + dep[qn]>=0.0f ? 1 : 0));
        const int rs = ws!=0 ? 0 : (int(fl[qs])==0 ? 1 : (e + dep[qs]>=0.0f ? 1 : 0));
        const int d1 = (int(fl[qe+1])==1 && int(wet[qe+1])==0 && e + dep[qe+1]>=0.0f) ? 1 : 0;
        const int d2 = (int(fl[qe-1])==1 && int(wet[qe-1])==0 && e + dep[qe-1]>=0.0f) ? 1 : 0;
        const int d3 = (int(fl[qw+1])==1 && int(wet[qw+1])==0 && e + dep[qw+1]>=0.0f) ? 1 : 0;
        const int d4 = (int(fl[qw-1])==1 && int(wet[qw-1])==0 && e + dep[qw-1]>=0.0f) ? 1 : 0;

        c = (re | rw | rn | rs | d1 | d2 | d3 | d4)!=0 ? 0 : c;
        a = c;
    }

    //  a step of the bed steeper than 1 per cell next to it (sflow_pressure_nh::nh_steep)
    const sfr d = dep[q];
    const int st = (int(fl[qe])==1 && sfl_abs(dep[qe] - d)>1.0f*dpx[i+3])
                 | (int(fl[qw])==1 && sfl_abs(d - dep[qw])>1.0f*dpx[i+2])
                 | (int(fl[qn])==1 && sfl_abs(dep[qn] - d)>1.0f*dpy[j+3])
                 | (int(fl[qs])==1 && sfl_abs(d - dep[qs])>1.0f*dpy[j+2]);

    //  2: a breaking cell, no pressure of its own, but the gradient of the pressure of its neighbours (nhcell)
    act[q] = sfl_u8((st!=0 && nd==0) ? 0 : (nb!=0 ? 2*a : a));
}

//  The targets of the relaxation wave generation (B 98 2) from a first-order irregular wave (iowave::wavegen_2D_precalc with
//  wave_lib_irregular_1st): the level, and the velocities as the mean of P.gwl + 1 levels from the still water bed level
//  -wd up to the level of the wave. cosh and sinh over sinh(k d) are (e + em/e) inv, (e - em/e) inv with e = exp(k z), em =
//  exp(-2 k d), inv = 1/(1 - em); over equidistant levels both parts are geometric series: the first from the top down, the
//  second from the bottom up, so that nothing overflows for short waves
SFL_INL void sis_gwave(const sfl_par P, int g, device sfr *gen, const device sfr *dep, const device sfr *ph,
                       const device sfr *cp, const device sfr *tm)
{
    const int q = int(gen[6*g]);
    const int M = P.gwm;
    const int o = 2*g*M;
    sfr et = 0.0f;

    for(int m=0; m<M; ++m)
    et += cp[7*m+3]*(ph[o+2*m]*tm[2*m] - ph[o+2*m+1]*tm[2*m+1]);

    const sfr zt = et + (dep[q] - P.gwd);
    const sfr dz = (et + dep[q])/sfr(P.gwl);
    sfr us = 0.0f, vs = 0.0f, ws = 0.0f;

    for(int m=0; m<M; ++m)
    {
        const sfr k = cp[7*m];
        const sfr r = sfl_exp(-k*dz);
        sfr e = sfl_exp(k*zt);
        sfr b = cp[7*m+1];
        sfr se = e, sb = b;

        for(int l=0; l<P.gwl; ++l)
        {
            e = e*r;
            b = b*r;
            se += e;
            sb += b;
        }

        const sfr c = (se + sb)*cp[7*m+2]*(ph[o+2*m]*tm[2*m] - ph[o+2*m+1]*tm[2*m+1]);
        us += cp[7*m+4]*c;
        vs += cp[7*m+5]*c;
        ws += cp[7*m+6]*(se - sb)*cp[7*m+2]*(ph[o+2*m+1]*tm[2*m] + ph[o+2*m]*tm[2*m+1]);
    }

    gen[6*g+2] = et;
    gen[6*g+3] = us;
    gen[6*g+4] = vs;
    gen[6*g+5] = ws;
}

//  REEF3D::SEASTATE (A 750; seastate_sflow): the wave force of the step into the stress of the cells (fc 1, 2: with W 200 on
//  top of the wind stress the kernels or the host just set), and for the semi-implicit step the Stokes mass source of the
//  cells wet at t^n.  wvf: force x, y, div(M), roughness of the sea state, Stokes transport x, y,
//  velocity of the breaker turbulence
SFL_INL void sfx_wvf(const sfl_par P, int jj, int ii, device sfr *fc, const device sfr *wvf, const device sfl_u8 *wet,
                     device sfr *wvs, device sfr *wvj)
{
    const int q = ii*P.nj + jj;
    const sfr tx = (P.mw & 1)!=0 ? fc[5*q+1] : 0.0f;
    const sfr ty = (P.mw & 1)!=0 ? fc[5*q+2] : 0.0f;

    fc[5*q+1] = tx + P.wvr*wvf[7*q];
    fc[5*q+2] = ty + P.wvr*wvf[7*q+1];

    if((P.wvf & 2)!=0)
    wvs[q] = int(wet[q])==1 ? -P.wvr*wvf[7*q+2] : 0.0f;

    if((P.wvf & 10)!=0)
    {
        wvj[2*q] = 0.0f;
        wvj[2*q+1] = 0.0f;
    }
}

//  the value of a face for the gradients of the vortex force: the mean with a wet neighbour, else that of the cell
SFL_INL sfr sfx_wvm(const device sfr *f, const device sfl_u8 *wet, const device sfl_u8 *fl, int q, int n)
{
    return (int(fl[n])==1 && int(wet[n])==1) ? 0.5f*(f[q] + f[n]) : f[q];
}

//  the mixing by the breaking waves through a face (seastate_sflow::mixing): h nu times its length over the distance of the
//  centres (g), over the area of the cell A, An that of the cell beyond; vb the velocity of the breaker turbulence
SFL_INL sfr sfx_mixw(const sfl_par P, sfr h, sfr vb, sfr hn, sfr vn, sfr g, sfr A, sfr An)
{
    const sfr nu = 0.5f*(vb*h + vn*hn);

    return nu>0.0f ? sfl_min(h,hn)*sfl_min(nu*g,0.125f*sfl_min(A,An)/P.dt)/A : 0.0f;
}

//  The part of the wave force with the current of the stage into the stress of the cells, in place of that of the stage
//  before (wvj): with A 751 2 J - u div(M) (seastate_sflow::vortex), with the roller (P.wvf & 8) the mixing by the breaking
//  waves div(h nu grad u) (seastate_sflow::mixing)
SFL_INL void sfx_wvj(const sfl_par P, int j, int i, device sfr *fc, device sfr *wvj, const device sfr *wvf,
                     const device sfr *U, const device sfr *V, const device sfl_u8 *wet, const device sfl_u8 *fl,
                     const device sfr *rdx, const device sfr *rdy, const device sfr *met,
                     const device sfr *eta, const device sfr *el, const device sfr *dep)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const int m = 7*q, mw = 7*(q-nj), ms = 7*(q-1);
    sfr jx = 0.0f, jy = 0.0f;

    if((P.wvf & 2)!=0)
    {
        const sfr dm = wvf[7*q+2], mx = wvf[7*q+4], my = wvf[7*q+5];
        const sfr ve = sfx_wvm(V,wet,fl,q,q+nj), vw = sfx_wvm(V,wet,fl,q,q-nj);
        const sfr un = sfx_wvm(U,wet,fl,q,q+1), us = sfx_wvm(U,wet,fl,q,q-1);
        sfr chi = (ve - vw)*rdx[i+3] - (un - us)*rdy[j+3];

        if(P.curv!=0)
        {
            const sfr vn = sfx_wvm(V,wet,fl,q,q+1), vs = sfx_wvm(V,wet,fl,q,q-1);
            const sfr ue = sfx_wvm(U,wet,fl,q,q+nj), uw = sfx_wvm(U,wet,fl,q,q-nj);

            chi = ((ve*met[m] - vw*met[mw] + vn*met[m+3] - vs*met[ms+3])
                 - (ue*met[m+1] - uw*met[mw+1] + un*met[m+4] - us*met[ms+4]))/met[m+6];
        }

        jx = chi*my - U[q]*dm;
        jy = -chi*mx - V[q]*dm;
    }

    if((P.wvf & 8)!=0)
    {
        const sfr h = sfl_max(sfl_wl(eta[q],el[q],dep[q]),0.0f), vb = wvf[7*q+6];
        const sfr dx = 1.0f/rdx[i+3], dy = 1.0f/rdy[j+3];
        const sfr A = P.curv!=0 ? met[m+6] : dx*dy;

        for(int f=0; f<4; ++f)
        {
            const int k = f==0 ? q+nj : (f==1 ? q-nj : (f==2 ? q+1 : q-1));

            if(int(fl[k])==1 && int(wet[k])==1)
            {
                sfr g = 0.0f, An = 0.0f;

                if(P.curv!=0)
                {
                    const sfr l = f==0 ? met[m+2] : (f==1 ? met[mw+2] : (f==2 ? met[m+5] : met[ms+5]));
                    An = met[7*k+6];
                    g = l*l/(0.5f*(A + An));
                }
                else
                {
                    const sfr dn = f==0 ? 1.0f/rdx[i+4] : (f==1 ? 1.0f/rdx[i+2] : (f==2 ? 1.0f/rdy[j+4] : 1.0f/rdy[j+2]));
                    An = f<2 ? dn*dy : dx*dn;
                    g = f<2 ? dy/(0.5f*(dx + dn)) : dx/(0.5f*(dy + dn));
                }

                const sfr w = sfx_mixw(P,h,vb,sfl_max(sfl_wl(eta[k],el[k],dep[k]),0.0f),wvf[7*k+6],g,A,An);
                jx += w*(U[k] - U[q]);
                jy += w*(V[k] - V[q]);
            }
        }
    }

    const sfr w = int(wet[q])==1 ? P.wvr : 0.0f;
    jx = w*jx;
    jy = w*jy;

    fc[5*q+1] += jx - wvj[2*q];
    fc[5*q+2] += jy - wvj[2*q+1];
    wvj[2*q] = jx;
    wvj[2*q+1] = jy;
}

//  Wave breaking (A 246 1/2; sflow_eta::breaking): the cells the level of which rises faster than A 247 sqrt(g h) since
//  eo, lo (the start of the stage; the semi-implicit step: the step before, over dt_old), with A 246 2 also those of a
//  level steeper than A 355, and the cells under a ship (X 10 3).  The flags add up over the stages of a step.  A 248 1: a cell
//  next to a breaking one breaks from A 249 sqrt(g h) on, so the flags move with the front (sflow_eta::breaking); the cells of
//  a stage are marked with its number, so a cell sees only those of the stages before, in any order of the cells.  The level of
//  a solid: that of the cell its ghost cell copies, outside the grid that of the cell
SFL_INL sfr sfx_brke(int k, int q, const device sfr *eta, const device sfr *el, const device sfl_u8 *fl, const device sfr *gs)
{
    const int c = int(fl[k])==1 ? k : (gs[k]>=0.0f ? int(gs[k]) : q);

    return (eta[c] - eta[q]) + (el[c] - el[q]);
}

SFL_INL void sfx_brk(const sfl_par P, int j, int i, const device sfr *eta, const device sfr *el, const device sfr *dep,
                     const device sfr *eo, const device sfr *lo, const device sfl_u8 *fl, const device sfr *gs,
                     const device sfl_u8 *bsh, device sfl_u8 *brk)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);

    if(int(fl[q])==0)
    return;

    const sfr hp = sfl_max(sfl_wl(eta[q],el[q],dep[q]),P.wdc);
    const sfr rise = (eta[q] - eo[q]) + (el[q] - lo[q]);
    int f = (rise/((1.0f - P.a)*P.dt) > P.a247*sfl_sqrt(P.bg*hp)) ? 1 : 0;

    if(P.a246==2)
    {
        const sfr sx = (sfx_brke(q+nj,q,eta,el,fl,gs) - sfx_brke(q-nj,q,eta,el,fl,gs))/(2.0f*P.dxm);
        const sfr sy = (sfx_brke(q+1,q,eta,el,fl,gs) - sfx_brke(q-1,q,eta,el,fl,gs))/(2.0f*P.dxm);
        f = (sfl_abs(sx)>P.a355 || sfl_abs(sy)>P.a355) ? 1 : f;
    }

    if(P.a248==1 && f==0)
    {
        const int e = int(brk[q+nj]), w = int(brk[q-nj]), n = int(brk[q+1]), s = int(brk[q-1]);

        if((e>0 && e<P.brl) || (w>0 && w<P.brl) || (n>0 && n<P.brl) || (s>0 && s<P.brl))
        f = (rise/((1.0f - P.a)*P.dt) > P.a249*sfl_sqrt(P.bg*hp)) ? 1 : 0;
    }

    if((f==1 || int(bsh[q])>0) && int(brk[q])==0)
    brk[q] = sfl_u8(P.brl);
}

//  the end of the step (sflow_eta::breaking_persist, sflow_f::breaking_count): the flags of the output; A 248 0: the flags
//  back to zero, A 248 1: those stay whose level still rises faster than A 249 sqrt(g h) over the step
SFL_INL void sfx_brkend(const sfl_par P, int j, int i, const device sfr *eta, const device sfr *el, const device sfr *dep,
                        const device sfr *eo, const device sfr *lo, device sfl_u8 *brk, device sfl_u8 *bpr)
{
    const int q = sfl_q(i,j,P.nj);
    const int f = int(brk[q])>0 ? 1 : 0;
    const sfr hp = sfl_max(sfl_wl(eta[q],el[q],dep[q]),P.wdc);
    const sfr rise = (eta[q] - eo[q]) + (el[q] - lo[q]);

    bpr[q] = sfl_u8(f);
    brk[q] = sfl_u8((P.a248==1 && f==1 && rise/P.dt > P.a249*sfl_sqrt(P.bg*hp)) ? 1 : 0);
}

//  A 220 3, the dispersion term (sflow_pjm_quad::upgrad): the gradient of the level, a dry neighbour at the level of the
//  cell (sflow_drywall::dry); every cell of the fluid
//  curvilinear grid (upgrad): the level of the cell k relative to the one of cell q, a dry cell of the grid the mean of
//  its wet neighbours in the grid (if any)
SFL_INL sfr sfx_clev(const sfl_par P, int k, int q, const device sfr *eta, const device sfr *el, const device sfl_u8 *wet,
                     const device sfl_u8 *fl)
{
    if(int(fl[k])==1 && int(wet[k])==0)
    {
        const int nb[4] = {k+P.nj, k-P.nj, k+1, k-1};
        sfr s = 0.0f;
        int n = 0;

        for(int m=0; m<4; ++m)
        if(int(fl[nb[m]])==1 && int(wet[nb[m]])==1)
        {
            s += (eta[nb[m]] - eta[q]) + (el[nb[m]] - el[q]);
            ++n;
        }

        if(n>0)
        return s/sfr(n);
    }

    return (eta[k] - eta[q]) + (el[k] - el[q]);
}

SFL_INL void sfx_grad(const sfl_par P, int j, int i, const device sfr *eta, const device sfr *el, const device sfl_u8 *wet,
                      const device sfl_u8 *fl, const device sfr *dpx, const device sfr *dpy, device sfr *gx, device sfr *gy,
                      const device sfr *sp, const device sfr *cg)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);

    if(int(fl[q])==0)
    return;

    //  curvilinear grid: by the chain rule (sflow_curv::grad) with the levels of sfx_clev
    if(P.curv!=0)
    {
        const sis_v2 g = sis_g5(q,sfx_clev(P,q+nj,q,eta,el,wet,fl),sfx_clev(P,q-nj,q,eta,el,wet,fl),
                                sfx_clev(P,q+1,q,eta,el,wet,fl),sfx_clev(P,q-1,q,eta,el,wet,fl),cg);
        gx[q] = g.x;
        gy[q] = g.y;
        return;
    }

    const int qe = (int(fl[q+nj])==1 && int(wet[q+nj])==0) ? q : q+nj;
    const int qw = (int(fl[q-nj])==1 && int(wet[q-nj])==0) ? q : q-nj;
    const int qn = (int(fl[q+1])==1 && int(wet[q+1])==0) ? q : q+1;
    const int qs = (int(fl[q-1])==1 && int(wet[q-1])==0) ? q : q-1;

    //  X 402 1: the slope of the surface of the pressure head eta - pbh (sps = -pbh)
    const sfr sx = P.xps!=0 ? sp[qe] - sp[qw] : 0.0f, sy = P.xps!=0 ? sp[qn] - sp[qs] : 0.0f;
    gx[q] = ((eta[qe] - eta[qw]) + (el[qe] - el[qw]) + sx)/(dpx[i+3] + dpx[i+2]);
    gy[q] = ((eta[qn] - eta[qs]) + (el[qn] - el[qs]) + sy)/(dpy[j+3] + dpy[j+2]);
}

//  the ghost cells of a field outside the grid (gcsl_start4, Neumann): x sides, work item (j, s), s 0..5
SFL_INL void sfx_hx(const sfl_par P, int j, int s, device sfr *f)
{
    const int k = s%3;
    const int i = s<3 ? -1-k : P.nx+k;
    const int ic = s<3 ? 0 : P.nx-1;
    f[sfl_q(i,j,P.nj)] = f[sfl_q(ic,j,P.nj)];
}

//  ... y sides, work item (s, i)
SFL_INL void sfx_hy(const sfl_par P, int s, int i, device sfr *f)
{
    const int k = s%3;
    const int j = s<3 ? -1-k : P.ny+k;
    const int jc = s<3 ? 0 : P.ny-1;
    f[sfl_q(i,j,P.nj)] = f[sfl_q(i,jc,P.nj)];
}

//  ... the solids inside the grid: the single copies (sfl_solid_ghost_ep: the cell whose level it takes), work item j
SFL_INL void sfx_sneu(const sfl_par P, int j, int i, const device sfr *gx, device sfr *f)
{
    f[int(gx[4*j])] = f[int(gx[4*j+2])];
}

//  ... the list in its order and the corners after it, one work item
SFL_INL void sfx_sneu1(const sfl_par P, int j, int i, const device sfr *gl, device sfr *f)
{
    if(i!=0 || j!=0)
    return;

    for(int n=0; n<P.ngl; ++n)
    {
        const int q = int(gl[4*n]), d = int(gl[4*n+1]), gd = int(gl[4*n+2]);

        for(int k=0; k<gd; ++k)
        f[q+(k+1)*d] = f[q];
    }

    for(int n=P.ngl; n<P.ngl+P.ndg; ++n)
    {
        const int q = int(gl[4*n]), d = int(gl[4*n+1]);
        f[q+d] = f[q];
    }
}

//  h^3 lap(eta) of the non-hydrostatic cells, the slope odd at a wall (a closed side of the grid or a solid, dry land of
//  A 221 2)
SFL_INL void sfx_ld(const sfl_par P, int j, int i, const device sfr *eta, const device sfr *el, const device sfr *dep,
                    const device sfl_u8 *wet, const device sfl_u8 *fl, const device sfl_u8 *act, const device sfl_u8 *xw,
                    const device sfr *gx, const device sfr *gy, const device sfr *dpx, const device sfr *dpy,
                    device sfr *ld, const device sfr *cg)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);

    if(int(fl[q])==0)
    return;

    //  curvilinear grid: the gradients of the gradient by the chain rule, the ghost cells as they are (Neumann)
    if(P.curv!=0)
    {
        const sfr h = sfl_wl(eta[q],el[q],dep[q]);
        const sfr lx = sis_g5(q,gx[q+nj],gx[q-nj],gx[q+1],gx[q-1],cg).x;
        const sfr ly = sis_g5(q,gy[q+nj],gy[q-nj],gy[q+1],gy[q-1],cg).y;
        ld[q] = int(act[q])==1 ? h*h*h*(lx + ly) : 0.0f;
        return;
    }

    const int w = int(xw[q]);
    const int xe = ((w&1)!=0 || sfx_dwall(P,q+nj,wet,fl)!=0) ? 1 : 0;
    const int xx = ((w&2)!=0 || sfx_dwall(P,q-nj,wet,fl)!=0) ? 1 : 0;
    const int yn = ((w&16)!=0 || sfx_dwall(P,q+1,wet,fl)!=0) ? 1 : 0;
    const int ys = ((w&32)!=0 || sfx_dwall(P,q-1,wet,fl)!=0) ? 1 : 0;
    const sfr h = sfl_wl(eta[q],el[q],dep[q]);
    const sfr gxe = xe==1 ? -gx[q] : gx[q+nj], gxw = xx==1 ? -gx[q] : gx[q-nj];
    const sfr gyn = yn==1 ? -gy[q] : gy[q+1], gys = ys==1 ? -gy[q] : gy[q-1];

    ld[q] = int(act[q])==1 ? h*h*h*((gxe - gxw)/(dpx[i+3] + dpx[i+2]) + (gyn - gys)/(dpy[j+3] + dpy[j+2])) : 0.0f;
}

//  B g grad(h^3 lap(eta)) of the non-hydrostatic cells, to the momentum of the stage (fdx, fdy)
SFL_INL void sfx_disp(const sfl_par P, int j, int i, const device sfr *ld, const device sfl_u8 *wet, const device sfl_u8 *fl,
                      const device sfl_u8 *act, const device sfr *dpx, const device sfr *dpy, device sfr *fdx, device sfr *fdy,
                      const device sfr *cg)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);

    //  curvilinear grid: sflow_curv::ddx, ddy
    if(P.curv!=0)
    {
        const int a = int(fl[q])==1 && int(act[q])!=0 ? 1 : 0;
        const sis_v2 g = sis_g5(q,ld[q+nj],ld[q-nj],ld[q+1],ld[q-1],cg);
        fdx[q] = a==1 ? P.bdisp*P.g*g.x : 0.0f;
        fdy[q] = a==1 ? P.bdisp*P.g*g.y : 0.0f;
        return;
    }
    const sfr le = sfx_dwall(P,q+nj,wet,fl)!=0 ? ld[q] : ld[q+nj], lw = sfx_dwall(P,q-nj,wet,fl)!=0 ? ld[q] : ld[q-nj];
    const sfr ln = sfx_dwall(P,q+1,wet,fl)!=0 ? ld[q] : ld[q+1], ls = sfx_dwall(P,q-1,wet,fl)!=0 ? ld[q] : ld[q-1];
    const int a = int(fl[q])==1 && int(act[q])!=0 ? 1 : 0;

    fdx[q] = a==1 ? P.bdisp*P.g*(le - lw)/(dpx[i+3] + dpx[i+2]) : 0.0f;
    fdy[q] = a==1 ? P.bdisp*P.g*(ln - ls)/(dpy[j+3] + dpy[j+2]) : 0.0f;
}

//  the conjugate gradients without waits: the residual of the start r0.r0 (sc 6: P.c, or the one of now if P.c < 0), the
//  counter of the iterations (sc 8); one work item
SFL_INL void sfx_cgini(const sfl_par P, int j, int i, device sfr *sc)
{
    if(i!=0 || j!=0)
    return;

    //  P.c -2 (A 233 1): the residual of the zero start value (sc 19, sflow_device::si_rows_guess)
    const sfr r1 = (P.c<-1.5f && sc[19]>0.0f) ? sc[19] : sc[1];
    sc[6] = P.c<0.0f ? r1 : P.c;
    sc[8] = 0.0f;
}

//  ... at the end of the solve of stage P.slot: r.r, r0.r0 and the iterations into sc 9 + 3 P.slot (read by the host at
//  the wait of the time step)
SFL_INL void sfx_cgsave(const sfl_par P, int j, int i, device sfr *sc)
{
    if(i!=0 || j!=0)
    return;

    sc[9+3*P.slot] = sc[1];
    sc[10+3*P.slot] = sc[6];
    sc[11+3*P.slot] = sc[8];
}

//  A 212 2 with the explicit step: the increments of the momenta of the stage by the implicit diffusion, per time, to the
//  terms of the stage (after the dispersion term of A 220 3, which sfx_disp writes in every stage; without it the
//  increments alone, A 220 2 too); a dry cell none (UHdiff = UH)
SFL_INL void sfx_dadd(const sfl_par P, int j, int i, const device sfr *uhd, const device sfr *vhd, const device sfr *uhs,
                      const device sfr *vhs, device sfr *fdx, device sfr *fdy)
{
    const int q = sfl_q(i,j,P.nj);
    const sfr r = 1.0f/P.dt;

    const int dd = (P.nh!=0 && P.bdisp>0.0f) ? 1 : 0;

    fdx[q] = (dd==1 ? fdx[q] : 0.0f) + (uhd[q] - uhs[q])*r;
    fdy[q] = (dd==1 ? fdy[q] : 0.0f) + (vhd[q] - vhs[q])*r;
}

//  the vertical momentum of the stage output (sflow_momentum_func::stage: no friction), its velocity (velcalc: the
//  Froude limiter, a dry cell none)
SFL_INL void sfx_wmom(const sfl_par P, int j, int i, const device sfr *etao, const device sfr *elo, device sfr *wh0,
                      const device sfr *whs, device sfr *who, device sfr *W, const device sfr *dep,
                      const device sfl_u8 *wet, const device sfl_u8 *wetn, const device sfr *FWx, const device sfr *FWy,
                      const device sfr *rdx, const device sfr *rdy, const device sfl_u8 *fl, const device sfr *whd,
                      const device sfr *met)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);

    if(int(fl[q])==0)
    return;

    const int w = int(wet[q]), wn = int(wetn[q]);
    //  curvilinear grid: the fluxes times the face lengths over the area of the cell (sflow_curv::divergence)
    sfr H = P.curv!=0 ? -(FWx[q]*met[7*q+2] - FWx[q-nj]*met[7*(q-nj)+2] + FWy[q]*met[7*q+5] - FWy[q-1]*met[7*(q-1)+5])/met[7*q+6]
                      : -(FWx[q] - FWx[q-nj])*rdx[i+3] - (FWy[q] - FWy[q-1])*rdy[j+3];
    H = w==1 ? H : 0.0f;

    //  A 212 2: the stage momentum after the implicit diffusion (WHdiff)
    const sfr s = whs[q], u0 = wh0[q];
    const sfr sd = P.xfd!=0 ? whd[q] : s;
    sfr wo = s + (P.a*(u0 - s) + (1.0f - P.a)*((sd + P.dt*H) - s));

    const sfr h = sfl_wl(etao[q],elo[q],dep[q]);
    const sfr lim = P.a531*h*sfl_sqrt(P.g*h);
    wo = sfl_max(sfl_min(wo,lim),-lim);
    wo = wn==1 ? wo : 0.0f;

    const sfr hv = h>P.a244 ? h : 1.0e20f;
    wh0[q] = wn==1 ? u0 : 0.0f;
    who[q] = wo;
    W[q] = wo/hv;
}

//  the ghost cells of W and WH: solids (the velocity mirrored, even; WH its velocity times the depth of the ghost cell),
//  the copies of the list (sfl_solid_ghost_ep), work item j
SFL_INL void sfx_wghost(const sfl_par P, int j, int i, const device sfr *gx, device sfr *W, device sfr *WH,
                        const device sfr *eta, const device sfr *el, const device sfr *dep)
{
    const int dst = int(gx[4*j]), src = int(gx[4*j+1]);

    if(gx[4*j+3]==0.0f)
    return;

    W[dst] = W[src];
    WH[dst] = W[dst]*sfl_wl(eta[dst],el[dst],dep[dst]);
}

//  ... in the order of the list, one work item
SFL_INL void sfx_wghost1(const sfl_par P, int j, int i, const device sfr *gl, device sfr *W, device sfr *WH,
                         const device sfr *eta, const device sfr *el, const device sfr *dep)
{
    if(i!=0 || j!=0)
    return;

    for(int n=0; n<P.ngl; ++n)
    {
        const int q = int(gl[4*n]), d = int(gl[4*n+1]), gd = int(gl[4*n+2]);

        for(int k=0; k<gd; ++k)
        W[q+(k+1)*d] = W[q-k*d];
    }

    for(int n=0; n<P.ngl; ++n)
    {
        const int q = int(gl[4*n]), d = int(gl[4*n+1]), gd = int(gl[4*n+2]);

        for(int k=0; k<gd; ++k)
        WH[q+(k+1)*d] = W[q+(k+1)*d]*sfl_wl(eta[q+(k+1)*d],el[q+(k+1)*d],dep[q+(k+1)*d]);
    }
}

//  ... outside the grid at its closed edges (vel_bc: mirrored, even), x sides: work item (j, s)
SFL_INL void sfx_whx(const sfl_par P, int j, int s, device sfr *W, device sfr *WH, const device sfr *eta,
                     const device sfr *el, const device sfr *dep)
{
    const int k = s%3;
    const int i = s<3 ? -1-k : P.nx+k;
    //  an inflow side of B 98 2: zero gradient (P.gsw 16 x-, 32 x+)
    const int im = (P.gsw & (s<3 ? 16 : 32))!=0 ? (s<3 ? 0 : P.nx-1) : (s<3 ? k : P.nx-1-k);
    const int q = sfl_q(i,j,P.nj);
    W[q] = W[sfl_q(im,j,P.nj)];
    WH[q] = W[q]*sfl_wl(eta[q],el[q],dep[q]);
}

SFL_INL void sfx_why(const sfl_par P, int s, int i, device sfr *W, device sfr *WH, const device sfr *eta,
                     const device sfr *el, const device sfr *dep)
{
    const int k = s%3;
    const int j = s<3 ? -1-k : P.ny+k;
    const int jm = (P.gsw & (s<3 ? 64 : 128))!=0 ? (s<3 ? 0 : P.ny-1) : (s<3 ? k : P.ny-1-k);
    const int q = sfl_q(i,j,P.nj);
    W[q] = W[sfl_q(i,jm,P.nj)];
    WH[q] = W[q]*sfl_wl(eta[q],el[q],dep[q]);
}

//  the neighbour value of hq = WL P across a face, mirrored at dry land of A 221 2 (sflow_pressure_nh::hqx)
SFL_INL sfr sfx_hq(const sfl_par P, int q, int q2, const device sfr *eta, const device sfr *el, const device sfr *dep,
                   const device sfr *pn, const device sfl_u8 *wet, const device sfl_u8 *fl)
{
    const int c = sfx_dwall(P,q2,wet,fl)!=0 ? q : q2;
    return sfl_wl(eta[c],el[c],dep[c])*pn[c];
}

//  the depth of a neighbour, mirrored at dry land (nbx(depth))
SFL_INL sfr sfx_nd(const sfl_par P, int q, int q2, const device sfr *dep, const device sfl_u8 *wet, const device sfl_u8 *fl)
{
    return sfx_dwall(P,q2,wet,fl)!=0 ? dep[q] : dep[q2];
}

//  curvilinear grid (sflow_pjm_quad::grad_q): the gradient of h P by the chain rule, the neighbours as they are; the
//  water depth of a ghost cell outside the grid the one of the cell (WL of the CPU: Neumann), P its own
SFL_INL sfr sfx_hqc(int k, int q, const device sfr *eta, const device sfr *el, const device sfr *dep,
                    const device sfr *pn, const device sfl_u8 *fl)
{
    const int c = int(fl[k])==1 ? k : q;
    return sfl_wl(eta[c],el[c],dep[c])*pn[k];
}

SFL_INL sis_v2 sfx_ghq(const sfl_par P, int q, const device sfr *eta, const device sfr *el, const device sfr *dep,
                       const device sfr *pn, const device sfl_u8 *fl, const device sfr *cg)
{
    const int nj = P.nj;
    return sis_g5(q,sfx_hqc(q+nj,q,eta,el,dep,pn,fl),sfx_hqc(q-nj,q,eta,el,dep,pn,fl),
                  sfx_hqc(q+1,q,eta,el,dep,pn,fl),sfx_hqc(q-1,q,eta,el,dep,pn,fl),cg);
}

//  ... the gradient of the depth (sflow_curv::grad(depth)), the neighbours as they are
SFL_INL sis_v2 sfx_gd(const sfl_par P, int q, const device sfr *dep, const device sfr *cg)
{
    const int nj = P.nj;
    const sfr d = dep[q];
    return sis_g5(q,dep[q+nj] - d,dep[q-nj] - d,dep[q+1] - d,dep[q-1] - d,cg);
}

//  sflow_pjm_quad::quad_limit: the Froude limiter A 531 of the velocities for their estimates
SFL_INL void sfx_qlim(const sfl_par P, int q, sfr h, device sfr *ue, device sfr *ve)
{
    const sfr lim = P.a531*sfl_sqrt(P.g*(h>0.0f ? h : 0.0f));

    ue[q] = ue[q]>lim ? lim : (ue[q]<-lim ? -lim : ue[q]);
    ve[q] = ve[q]>lim ? lim : (ve[q]<-lim ? -lim : ve[q]);
}

//  sflow_pjm_quad::quad_calc: the velocities estimated with the pressure of before (Uest, Vest); other cells and the
//  ghost cells their velocity
SFL_INL void sfx_quad(const sfl_par P, int j, int i, const device sfl_u8 *act, const device sfr *uh, const device sfr *vh,
                      const device sfr *U, const device sfr *V, const device sfr *eta, const device sfr *el,
                      const device sfr *dep, const device sfl_u8 *wet, const device sfl_u8 *fl, const device sfr *pn,
                      const device sfr *dpx, const device sfr *dpy, device sfr *ue, device sfr *ve, const device sfr *cg)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);

    //  the ghost cells outside the grid next to a cell of the fluid: their velocity (quad_calc, quad_calc_curv: the
    //  boundary cells of gcbsl4); phi reads them
    if(int(fl[q])==1)
    {
        const int gq[4] = {q+nj, q-nj, q+1, q-1};

        for(int m=0; m<4; ++m)
        if(int(fl[gq[m]])==0)
        {
            ue[gq[m]] = U[gq[m]];
            ve[gq[m]] = V[gq[m]];
        }
    }

    //  curvilinear grid: quad_calc_curv
    if(P.curv!=0)
    {
        if(int(fl[q])==1 && int(act[q])==1)
        {
            const sfr ad = (1.0f - P.a)*P.dt;
            const sfr h = sfl_wl(eta[q],el[q],dep[q]);
            const sfr hp = h>1.0e-20f ? h : 1.0e20f;
            const sis_v2 gq = sfx_ghq(P,q,eta,el,dep,pn,fl,cg), gd = sfx_gd(P,q,dep,cg);

            ue[q] = (uh[q] - ad*(gq.x - 1.5f*pn[q]*gd.x))/hp;
            ve[q] = (vh[q] - ad*(gq.y - 1.5f*pn[q]*gd.y))/hp;
            sfx_qlim(P,q,h,ue,ve);
        }
        else
        {
            ue[q] = U[q];
            ve[q] = V[q];
        }

        return;
    }

    if(int(fl[q])==1 && int(act[q])==1)
    {
        const sfr dx = dpx[i+3] + dpx[i+2], dy = dpy[j+3] + dpy[j+2];
        const sfr ad = (1.0f - P.a)*P.dt;
        const sfr h = sfl_wl(eta[q],el[q],dep[q]);
        const sfr hp = h>1.0e-20f ? h : 1.0e20f;
        const sfr cb = 1.5f;

        ue[q] = (uh[q] - ad*((sfx_hq(P,q,q+nj,eta,el,dep,pn,wet,fl) - sfx_hq(P,q,q-nj,eta,el,dep,pn,wet,fl))/dx
                         - cb*pn[q]*(sfx_nd(P,q,q+nj,dep,wet,fl) - sfx_nd(P,q,q-nj,dep,wet,fl))/dx))/hp;
        ve[q] = (vh[q] - ad*((sfx_hq(P,q,q+1,eta,el,dep,pn,wet,fl) - sfx_hq(P,q,q-1,eta,el,dep,pn,wet,fl))/dy
                         - cb*pn[q]*(sfx_nd(P,q,q+1,dep,wet,fl) - sfx_nd(P,q,q-1,dep,wet,fl))/dy))/hp;
        sfx_qlim(P,q,h,ue,ve);
    }
    else
    {
        ue[q] = U[q];
        ve[q] = V[q];
    }
}

//  ... the bed acceleration phi = D w_b/Dt of the non-hydrostatic cells
SFL_INL void sfx_phi(const sfl_par P, int j, int i, const device sfl_u8 *act, const device sfr *ue, const device sfr *ve,
                     const device sfr *un, const device sfr *vn, const device sfr *dep, const device sfl_u8 *wet,
                     const device sfl_u8 *fl, const device sfr *dpx, const device sfr *dpy, const device sfr *rdx,
                     const device sfr *rdy, device sfr *phi, const device sfr *cg)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);

    if(int(fl[q])==0)
    return;

    if(int(act[q])!=1)
    {
        phi[q] = 0.0f;
        return;
    }

    //  curvilinear grid (quad_calc_curv): the gradients by the chain rule, the second derivatives of the depth as the
    //  gradients of its gradient (outside the grid the one of the cell next to it: Neumann), the neighbours of Uest as
    //  they are
    if(P.curv!=0)
    {
        const sfr ad = (1.0f - P.a)*P.dt;
        const sis_v2 gC = sfx_gd(P,q,dep,cg);
        const sis_v2 gE = int(fl[q+nj])==1 ? sfx_gd(P,q+nj,dep,cg) : gC, gW = int(fl[q-nj])==1 ? sfx_gd(P,q-nj,dep,cg) : gC;
        const sis_v2 gN = int(fl[q+1])==1 ? sfx_gd(P,q+1,dep,cg) : gC, gS = int(fl[q-1])==1 ? sfx_gd(P,q-1,dep,cg) : gC;
        const sis_v2 gxx = sis_g5(q,gE.x,gW.x,gN.x,gS.x,cg), gyy = sis_g5(q,gE.y,gW.y,gN.y,gS.y,cg);
        const int dg = (int(fl[q+nj+1])==1 && int(fl[q+nj-1])==1 && int(fl[q-nj+1])==1 && int(fl[q-nj-1])==1) ? 1 : 0;
        const sfr dddxy = dg==1 ? 0.5f*(gxx.y + gyy.x) : 0.0f;
        const sfr u = ue[q], v = ve[q];
        const sis_v2 gu = sis_g5(q,ue[q+nj],ue[q-nj],ue[q+1],ue[q-1],cg), gv = sis_g5(q,ve[q+nj],ve[q-nj],ve[q+1],ve[q-1],cg);
        const sfr dudt = (u - un[q])/ad + u*gu.x + v*gu.y;
        const sfr dvdt = (v - vn[q])/ad + u*gv.x + v*gv.y;

        phi[q] = -dudt*gC.x - u*u*gxx.x - dvdt*gC.y - v*v*gyy.y - 2.0f*u*v*dddxy;
        return;
    }

    const int de = sfx_dwall(P,q+nj,wet,fl), dw = sfx_dwall(P,q-nj,wet,fl), dn = sfx_dwall(P,q+1,wet,fl), ds = sfx_dwall(P,q-1,wet,fl);
    const sfr dx = dpx[i+3] + dpx[i+2], dy = dpy[j+3] + dpy[j+2];
    const sfr ad = (1.0f - P.a)*P.dt;
    const sfr d = dep[q];
    const sfr d_e = de!=0 ? d : dep[q+nj], d_w = dw!=0 ? d : dep[q-nj], d_n = dn!=0 ? d : dep[q+1], d_s = ds!=0 ? d : dep[q-1];
    const sfr u = ue[q], v = ve[q];

    const sfr dddx = (d_e - d_w)/dx;
    const sfr dddxx = ((d_e - d)/dpx[i+3] - (d - d_w)/dpx[i+2])*rdx[i+3];
    const sfr dudt = (u - un[q])/ad + u*((de!=0 ? -u : ue[q+nj]) - (dw!=0 ? -u : ue[q-nj]))/dx
                   + v*((dn!=0 ? u : ue[q+1]) - (ds!=0 ? u : ue[q-1]))/dy;
    sfr ph = -dudt*dddx - u*u*dddxx;

    const sfr dddy = (d_n - d_s)/dy;
    const sfr dddyy = ((d_n - d)/dpy[j+3] - (d - d_s)/dpy[j+2])*rdy[j+3];
    const int dg = (int(fl[q+nj+1])==1 && int(fl[q+nj-1])==1 && int(fl[q-nj+1])==1 && int(fl[q-nj-1])==1
                 && sfx_dwall(P,q+nj+1,wet,fl)==0 && sfx_dwall(P,q+nj-1,wet,fl)==0 && sfx_dwall(P,q-nj+1,wet,fl)==0
                 && sfx_dwall(P,q-nj-1,wet,fl)==0) ? 1 : 0;
    const sfr dddxy = dg==1 ? (dep[q+nj+1] - dep[q+nj-1] - dep[q-nj+1] + dep[q-nj-1])/(dx*dy) : 0.0f;
    const sfr dvdt = (v - vn[q])/ad + u*((de!=0 ? v : ve[q+nj]) - (dw!=0 ? v : ve[q-nj]))/dx
                   + v*((dn!=0 ? -v : ve[q+1]) - (ds!=0 ? -v : ve[q-1]))/dy;
    ph += -dvdt*dddy - v*v*dddyy - 2.0f*u*v*dddxy;

    phi[q] = ph;
}

//  the rows of the pressure (sflow_pjm_quad::rhs, sflow_pressure_nh::poisson), divided by the water depth of the row:
//  couplings ax (x+ face), ay (y+ face) of two non-hydrostatic cells, reaction rr (the bed term and the faces towards a
//  pressure 0), right-hand side rb; a hydrostatic cell the row of P = 0
SFL_INL void sfx_rows(const sfl_par P, int j, int i, const device sfl_u8 *act, const device sfr *U, const device sfr *V,
                      const device sfr *W, const device sfr *eta, const device sfr *el, const device sfr *dep,
                      const device sfl_u8 *wet, const device sfl_u8 *fl, const device sfl_u8 *xw, const device sfr *phi,
                      const device sfr *dpx, const device sfr *dpy, const device sfr *rdx, const device sfr *rdy,
                      device sfr *ax, device sfr *ay, device sfr *rr, device sfr *rb,
                      const device sfr *pn, const device sfr *met, const device sfr *cg, const device sfr *kv)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);

    if(int(fl[q])==0 || int(act[q])!=1)
    {
        ax[q] = 0.0f;
        ay[q] = 0.0f;
        rr[q] = 1.0f;
        rb[q] = 0.0f;
        return;
    }

    const int w = int(xw[q]);
    const int de = sfx_dwall(P,q+nj,wet,fl), dw = sfx_dwall(P,q-nj,wet,fl), dn = sfx_dwall(P,q+1,wet,fl), ds = sfx_dwall(P,q-1,wet,fl);
    const sfr dx = dpx[i+3] + dpx[i+2], dy = dpy[j+3] + dpy[j+2];
    const sfr ad = (1.0f - P.a)*P.dt;
    const sfr h = sfl_wl(eta[q],el[q],dep[q]);
    const sfr hp = h>1.0e-20f ? h : 1.0e20f;
    const sfr d = dep[q];
    const sfr d_e = de!=0 ? d : dep[q+nj], d_w = dw!=0 ? d : dep[q-nj], d_n = dn!=0 ? d : dep[q+1], d_s = ds!=0 ? d : dep[q-1];
    const sfr u = U[q], v = V[q];

    //  the couplings of the faces, divided by the depth of the row: 1/(dxp dxn); curvilinear grid: the rows times the
    //  area of the cell as well, L/dn of the faces (sflow_curv::lapcoef times A: symmetric)
    sfr ce, cw, cn, cs, ar = 1.0f;

    if(P.curv!=0)
    {
        //  sflow_pjm_quad::rhs, curvilinear: the gradients by the chain rule, the neighbours as they are; the
        //  non-orthogonal part of the operator on the pressure of before (sflow_curv::kflux, deferred correction) to
        //  the faces of non-hydrostatic neighbours
        const sis_v2 gu = sis_g5(q,U[q+nj],U[q-nj],U[q+1],U[q-1],cg), gv = sis_g5(q,V[q+nj],V[q-nj],V[q+1],V[q-1],cg);
        const sis_v2 gd = sfx_gd(P,q,dep,cg);
        const sis_v2 g0 = sis_g5(q,pn[q+nj],pn[q-nj],pn[q+1],pn[q-1],cg);
        const int qa[4] = {q+nj, q-nj, q+1, q-1};
        const int qk[4] = {4*q, 4*(q-nj), 4*q+2, 4*(q-1)+2};
        sfr kf = 0.0f;

        for(int f=0; f<4; ++f)
        {
            const int c = qa[f];

            if(int(fl[c])==0 || int(act[c])!=1)     // a breaking cell (2) has no pressure: not in the flux
            continue;

            const sis_v2 ga = sis_g5(c,pn[c+nj],pn[c-nj],pn[c+1],pn[c-1],cg);
            const sfr sg = (f==0 || f==2) ? 1.0f : -1.0f;
            kf += sg*0.5f*((g0.x + ga.x)*kv[qk[f]] + (g0.y + ga.y)*kv[qk[f]+1]);
        }

        ar = met[7*q+6];
        rb[q] = ar*(-(h*(gu.x + gv.y) + 2.0f*(W[q] + u*gd.x + v*gd.y))/ad - 0.5f*phi[q])/h + kf;

        ce = met[7*q+2]/cg[7*q];
        cw = met[7*(q-nj)+2]/cg[7*(q-nj)];
        cn = met[7*q+5]/cg[7*q+1];
        cs = met[7*(q-1)+5]/cg[7*(q-1)+1];
    }
    else
    {
        const sfr dudx = ((de!=0 ? -u : U[q+nj]) - (dw!=0 ? -u : U[q-nj]))/dx;
        const sfr dvdy = ((dn!=0 ? -v : V[q+1]) - (ds!=0 ? -v : V[q-1]))/dy;
        const sfr dddx = (d_e - d_w)/dx, dddy = (d_n - d_s)/dy;

        rb[q] = (-(h*(dudx + dvdy) + 2.0f*(W[q] + u*dddx + v*dddy))/ad - 0.5f*phi[q])/h;

        ce = rdx[i+3]/dpx[i+3];
        cw = rdx[i+3]/dpx[i+2];
        cn = rdy[j+3]/dpy[j+3];
        cs = rdy[j+3]/dpy[j+2];
    }

    //  a face: to a non-hydrostatic cell (coupled), a closed wall or dry land of A 221 2 (dP/dn = 0), else a pressure 0
    const int ae = int(fl[q+nj])==1 ? (int(act[q+nj])==1 ? 1 : (de!=0 ? 2 : 0)) : ((w&1)!=0 ? 2 : 0);
    const int aw = int(fl[q-nj])==1 ? (int(act[q-nj])==1 ? 1 : (dw!=0 ? 2 : 0)) : ((w&2)!=0 ? 2 : 0);
    const int an = int(fl[q+1])==1 ? (int(act[q+1])==1 ? 1 : (dn!=0 ? 2 : 0)) : 2;
    const int as = int(fl[q-1])==1 ? (int(act[q-1])==1 ? 1 : (ds!=0 ? 2 : 0)) : 2;

    ax[q] = ae==1 ? ce : 0.0f;
    ay[q] = an==1 ? cn : 0.0f;
    rr[q] = ar*(2.0f*P.cwn/(h*hp)) + (ae==0 ? ce : 0.0f) + (aw==0 ? cw : 0.0f) + (an==0 ? cn : 0.0f) + (as==0 ? cs : 0.0f);
}

//  the residual of the pressure of before, the increment zero
SFL_INL void sfx_res(const sfl_par P, int j, int i, const device sfr *pn, const device sfr *rb, const device sfr *ax,
                     const device sfr *ay, const device sfr *dg, device sfr *r, device sfr *d, const device sfl_u8 *fl)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);

    //  the rows of the solids hold the ghost values of P: no residual there
    r[q] = int(fl[q])==1 ? rb[q] - (dg[q]*pn[q] - ax[q]*pn[q+nj] - ax[q-nj]*pn[q-nj] - ay[q]*pn[q+1] - ay[q-1]*pn[q-1]) : 0.0f;
    d[q] = 0.0f;
}

//  the new pressure; the numerical beach (pm_relax) on it
SFL_INL void sfx_pupd(const sfl_par P, int j, int i, const device sfr *d, const device sfl_u8 *act, const device sfl_u8 *fl,
                      const device sfr *nb, device sfr *pn)
{
    const int q = sfl_q(i,j,P.nj);

    if(int(fl[q])==0)
    return;

    const sfr p = int(act[q])==1 ? pn[q] + d[q] : 0.0f;
    pn[q] = P.xbeach!=0 ? p*nb[q] : p;
}

//  the correction of the stage momenta (ucorr, vcorr, wcorr)
SFL_INL void sfx_corr(const sfl_par P, int j, int i, const device sfl_u8 *act, const device sfr *pn, const device sfr *phi,
                      const device sfr *eta, const device sfr *el, const device sfr *dep, const device sfl_u8 *wet,
                      const device sfl_u8 *fl, const device sfr *dpx, const device sfr *dpy, device sfr *uh,
                      device sfr *vh, device sfr *wh, const device sfr *cg)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);

    if(int(fl[q])==0 || int(act[q])==0)
    return;

    //  curvilinear grid: the gradients by the chain rule (sflow_pjm_quad::ucorr, vcorr, curvilinear)
    if(P.curv!=0)
    {
        const sfr ad = (1.0f - P.a)*P.dt;
        const sfr h = sfl_wl(eta[q],el[q],dep[q]);
        const sfr qb = 1.5f*pn[q] + P.adisp*0.25f*h*phi[q];
        const sis_v2 gq = sfx_ghq(P,q,eta,el,dep,pn,fl,cg), gd = sfx_gd(P,q,dep,cg);

        uh[q] -= ad*(gq.x - qb*gd.x);
        vh[q] -= ad*(gq.y - qb*gd.y);
        wh[q] += ad*(P.cwn*pn[q] + 0.25f*h*phi[q]);
        return;
    }

    const sfr dx = dpx[i+3] + dpx[i+2], dy = dpy[j+3] + dpy[j+2];
    const sfr ad = (1.0f - P.a)*P.dt;
    const sfr h = sfl_wl(eta[q],el[q],dep[q]);
    const sfr qb = 1.5f*pn[q] + P.adisp*0.25f*h*phi[q];

    uh[q] -= ad*((sfx_hq(P,q,q+nj,eta,el,dep,pn,wet,fl) - sfx_hq(P,q,q-nj,eta,el,dep,pn,wet,fl))/dx
                 - qb*(sfx_nd(P,q,q+nj,dep,wet,fl) - sfx_nd(P,q,q-nj,dep,wet,fl))/dx);
    vh[q] -= ad*((sfx_hq(P,q,q+1,eta,el,dep,pn,wet,fl) - sfx_hq(P,q,q-1,eta,el,dep,pn,wet,fl))/dy
                 - qb*(sfx_nd(P,q,q+1,dep,wet,fl) - sfx_nd(P,q,q-1,dep,wet,fl))/dy);
    wh[q] += ad*(P.cwn*pn[q] + 0.25f*h*phi[q]);
}

//  velcalc after the correction: the Froude limiter and the velocities of the wet cells, a dry cell none; then the
//  numerical beach on the vertical momentum (wm_relax; P.xbeach: with a beach)
SFL_INL void sfx_vel(const sfl_par P, int j, int i, const device sfr *eta, const device sfr *el, const device sfr *dep,
                     const device sfl_u8 *wet, const device sfl_u8 *fl, const device sfr *nb, device sfr *uh, device sfr *vh,
                     device sfr *wh, device sfr *U, device sfr *V, device sfr *W)
{
    const int q = sfl_q(i,j,P.nj);

    if(int(fl[q])==0)
    return;

    const int w = int(wet[q]);
    const sfr h = sfl_wl(eta[q],el[q],dep[q]);
    const sfr lim = P.a531*h*sfl_sqrt(P.g*h);
    const sfr hv = h>P.a244 ? h : 1.0e20f;
    sfr a = w==1 ? sfl_max(sfl_min(uh[q],lim),-lim) : 0.0f;
    sfr b = w==1 ? sfl_max(sfl_min(vh[q],lim),-lim) : 0.0f;
    sfr c = w==1 ? sfl_max(sfl_min(wh[q],lim),-lim) : 0.0f;

    //  curvilinear grid (velcalc): the horizontal momentum limited on its magnitude
    if(P.curv!=0)
    {
        const sfr m = sfl_sqrt(uh[q]*uh[q] + vh[q]*vh[q]);
        const sfr f = m>lim ? lim/m : 1.0f;
        a = w==1 ? (m>lim ? uh[q]*f : uh[q]) : 0.0f;
        b = w==1 ? (m>lim ? vh[q]*f : vh[q]) : 0.0f;
    }

    uh[q] = a;
    vh[q] = b;
    U[q] = w==1 ? a/hv : 0.0f;
    V[q] = w==1 ? b/hv : 0.0f;

    const sfr wv = w==1 ? c/hv : 0.0f;
    const sfr r = P.xbeach!=0 ? nb[q] : 1.0f;

    if(r<1.0f)
    {
        c = r*c;
        wh[q] = c;
        W[q] = w==1 ? c/hv : 0.0f;
    }
    else
    {
        wh[q] = c;
        W[q] = wv;
    }
}

//  the numerical beach on the pressure once more at the end of the stage (stage_finish: pm_relax; the ghost cells keep the
//  value after the first one)
SFL_INL void sfx_prelax(const sfl_par P, int j, int i, const device sfl_u8 *fl, const device sfr *nb, device sfr *pn)
{
    const int q = sfl_q(i,j,P.nj);

    if(int(fl[q])==1)
    pn[q] = pn[q]*nb[q];
}

//  the end of the step: a cell that dried has no vertical momentum (sflow_eta::wetdry)
SFL_INL void sfx_dryw(const sfl_par P, int j, int i, device sfr *wh, device sfr *W, const device sfl_u8 *wet,
                      const device sfl_u8 *fl)
{
    const int q = sfl_q(i,j,P.nj);
    const int w = int(fl[q])==1 ? int(wet[q]) : 1;

    wh[q] = w==1 ? wh[q] : 0.0f;
    W[q] = w==1 ? W[q] : 0.0f;
}

//  the time step of the dispersion term (sflow_etimestep): the largest (1/dx^2 + 1/dy^2) sqrt(g B h^3) of the wet cells of
//  row i, P.rb cells per work item
SFL_INL void sfx_dtd(const sfl_par P, int bj, int i, const device sfr *eta, const device sfr *el, const device sfr *dep,
                     const device sfl_u8 *wet, const device sfr *rdx, const device sfr *rdy, device sfr *red,
                     const device sfr *met, const device sfr *lid)
{
    const int nb = (P.ny + P.rb - 1)/P.rb;
    const int j0 = P.rb*bj;
    const int j1 = j0+P.rb<P.ny ? j0+P.rb : P.ny;
    sfr m = 0.0f;

    for(int j=j0; j<j1; ++j)
    {
        const int q = sfl_q(i,j,P.nj);
        const sfr hh = sfl_max(sfl_wl(eta[q],el[q],dep[q]),P.wdc);
        //  curvilinear grid: sflow_curv::inv2, the mean face lengths over the area
        sfr iv = rdx[i+3]*rdx[i+3] + rdy[j+3]*rdy[j+3];
        if(P.curv!=0)
        {
            const sfr ar = met[7*q+6];
            const sfr l1 = 0.5f*(met[7*q+2] + met[7*(q-P.nj)+2]), l2 = 0.5f*(met[7*q+5] + met[7*(q-1)+5]);
            iv = (l1*l1 + l2*l2)/(ar*ar);
        }
        const sfr s = iv*sfl_sqrt(P.g*P.bdisp*hh*hh*(hh + (P.rig!=0 ? lid[q] : 0.0f)));
        m = (int(wet[q])==1 && s>m) ? s : m;
    }

    red[i*nb + bj] = m;
}

//  the explicit step: the numerical beach (B 99 1/2, B 107; iowave::eta_relax towards still water) on the level of the
//  wet cells of the zones after the continuity of a stage; nb the weight of the cell (1 outside)
SFL_INL void sfl_relax_eta(const sfl_par P, int j, int i, const device sfr *nb, device sfr *eta, device sfr *el,
                           const device sfl_u8 *wet)
{
    const int q = sfl_q(i,j,P.nj);
    const sfr w = nb[q];

    if(w<1.0f && int(wet[q])==1)
    {
        eta[q] = w*eta[q];
        el[q] = w*el[q];
    }
}

//  ... and on the momenta of the stage output (um_relax, vm_relax towards rest), the velocities of the wet cells from them
//  (velcalc after the relaxation)
SFL_INL void sfl_relax_mom(const sfl_par P, int j, int i, const device sfr *nb, device sfr *uh, device sfr *vh,
                           device sfr *U, device sfr *V, const device sfr *eta, const device sfr *el,
                           const device sfr *dep, const device sfl_u8 *wet)
{
    const int q = sfl_q(i,j,P.nj);
    const sfr w = nb[q];

    if(w<1.0f)
    {
        const sfr a = w*uh[q];
        const sfr b = w*vh[q];
        uh[q] = a;
        vh[q] = b;

        const sfr h = sfl_wl(eta[q],el[q],dep[q]);
        const sfr hv = h>P.a244 ? h : 1.0e20f;
        U[q] = int(wet[q])==1 ? a/hv : 0.0f;
        V[q] = int(wet[q])==1 ? b/hv : 0.0f;
    }
}

//  the relaxation wave generation (B 98 2, iowave::eta_relax): the level of the cells of the generation zone towards the
//  wave theory, eta = (1 - w) ramp e + w eta, in every cell of the zone; work item k per cell of the list gen (6 numbers
//  each: the cell, its weight w, the targets e, u, v, w of the wave theory of the step), P.gr the ramp of the step
SFL_INL void sfl_gen_eta(const sfl_par P, int k, int i, const device sfr *gen, device sfr *eta, device sfr *el)
{
    const int q = int(gen[6*k]);
    const sfr w = gen[6*k+1];

    eta[q] = ((1.0f - w)*P.gr)*gen[6*k+2] + w*eta[q];
    el[q] = w*el[q];
}

//  ... the momenta of the stage output of its wet cells towards the wave velocities times the depth (um_relax, vm_relax,
//  wm_relax of P.gsw: 2 u, 4 v, 8 w), then limited (A 531) and the velocities from them (velcalc after the relaxation)
SFL_INL void sfl_gen_mom(const sfl_par P, int k, int i, const device sfr *gen, device sfr *uh, device sfr *vh,
                         device sfr *wh, device sfr *U, device sfr *V, device sfr *W, const device sfr *eta,
                         const device sfr *el, const device sfr *dep, const device sfl_u8 *wet)
{
    const int q = int(gen[6*k]);

    if(int(wet[q])==0)
    return;

    const sfr w = gen[6*k+1];
    const sfr f = (1.0f - w)*P.gr;
    const sfr h = sfl_wl(eta[q],el[q],dep[q]);
    const sfr lim = P.a531*h*sfl_sqrt(P.g*h);
    const sfr hv = h>P.a244 ? h : 1.0e20f;

    if((P.gsw&2)!=0)
    {
        const sfr a = sfl_max(sfl_min((f*gen[6*k+3])*h + w*uh[q],lim),-lim);
        uh[q] = a;
        U[q] = a/hv;
    }

    if((P.gsw&4)!=0)
    {
        const sfr b = sfl_max(sfl_min((f*gen[6*k+4])*h + w*vh[q],lim),-lim);
        vh[q] = b;
        V[q] = b/hv;
    }

    if((P.gsw&8)!=0)
    {
        const sfr c = sfl_max(sfl_min((f*gen[6*k+5])*h + w*wh[q],lim),-lim);
        wh[q] = c;
        W[q] = c/hv;
    }
}

//  the semi-implicit step, once per step (sflow_momentum_SI::relax): the level of the generation zone before the beach
//  and the clamp of the level (sis_relax), its change in deta
SFL_INL void sis_gen_eta(const sfl_par P, int k, int i, const device sfr *gen, device sfr *eta, device sfr *el,
                         device sfr *deta)
{
    const int q = int(gen[6*k]);
    const sfr w = gen[6*k+1];
    const sfr e0 = eta[q], l0 = el[q];

    eta[q] = ((1.0f - w)*P.gr)*gen[6*k+2] + w*eta[q];
    el[q] = w*el[q];
    deta[q] = deta[q] + ((eta[q] - e0) + (el[q] - l0));
}

//  ... after it the velocities and momenta of the wet cells with the depth after the clamp (um_relax, vm_relax; wm_relax
//  with the non-hydrostatic pressure), the change of the momenta in duh, dvh for the face discharges (sis_xrelax)
SFL_INL void sis_gen_mom(const sfl_par P, int k, int i, const device sfr *gen, device sfr *uh, device sfr *vh,
                         device sfr *U, device sfr *V, device sfr *duh, device sfr *dvh, device sfr *wh,
                         const device sfr *eta, const device sfr *el, const device sfr *dep, const device sfl_u8 *wet)
{
    const int q = int(gen[6*k]);

    if(int(wet[q])==0)
    return;

    const sfr w = gen[6*k+1];
    const sfr f = (1.0f - w)*P.gr;
    const sfr h = sfl_wl(eta[q],el[q],dep[q]);

    if((P.gsw&2)!=0)
    {
        const sfr t = f*gen[6*k+3];
        const sfr u0 = uh[q];
        U[q] = t + w*U[q];
        uh[q] = t*h + w*u0;
        duh[q] = duh[q] + (uh[q] - u0);
    }

    if((P.gsw&4)!=0)
    {
        const sfr t = f*gen[6*k+4];
        const sfr v0 = vh[q];
        V[q] = t + w*V[q];
        vh[q] = t*h + w*v0;
        dvh[q] = dvh[q] + (vh[q] - v0);
    }

    if((P.gsw&8)!=0 && P.nh!=0)
    wh[q] = (f*gen[6*k+5])*h + w*wh[q];
}

//  the explicit step: a wet cell of an outflow side that is no open edge takes the level of the outflow at the end of the
//  step (sflow_eta::depth_update, F 50 2/3); work item j per cell of the list ol. olv keeps the level before (the fields
//  of the step, from which the host takes the face discharges of an output: sflow_device::pull). P.fall (all but the
//  explicit step on a curvilinear grid): not a cell whose depth at the level of the outflow is at most A 244, a free
//  outfall that keeps its water (the face over the brink: sflow_momentum_SI::bc_setup, sfl_face)
SFL_INL void sfl_outlevel(const sfl_par P, int j, int i, const device sfr *ol, device sfr *eta, device sfr *el,
                          const device sfl_u8 *wet, device sfr *olv, const device sfr *dep)
{
    const int q = int(ol[j]);

    olv[2*j] = eta[q];
    olv[2*j+1] = el[q];

    if(int(wet[q])==1 && (P.fall==0 || (P.lvo + dep[q]) + P.lvl > P.a244))
    {
        eta[q] = P.lvo;
        el[q] = P.lvl;
    }
}

//  the explicit step with in- and outflow (B 60): the discharge over face j of the outflow side, weighted as the stages
//  (sflow_eta::update: qoface), P.pass 0: the mass flux of the stage; 1: and the water the level of the outflow (F 62,
//  sfl_outlevel between the two) takes out of the cell.  s: 7 numbers per face, 0 the cell, 1 the face, 2 its direction (0 x,
//  1 y), 3 its length with the sign of the outflow, 4 the area of the cell, 5 and 6 the level before sfl_outlevel
SFL_INL void sfl_qout(const sfl_par P, int j, int i, device sfr *s, const device sfr *eta, const device sfr *el,
                      const device sfl_u8 *wet, const device sfr *FEx, const device sfr *FEy, device sfr *qo)
{
    const int o = 7*j;
    const int q = int(s[o]), f = int(s[o+1]);

    if(P.pass==0)
    {
        const sfr F = int(wet[q])==1 ? s[o+3]*(s[o+2]<0.5f ? FEx[f] : FEy[f]) : 0.0f;
        qo[j] = (1.0f - P.a)*((P.a==0.0f ? 0.0f : qo[j]) + F);
        s[o+5] = eta[q];
        s[o+6] = el[q];
    }
    else
    qo[j] += ((s[o+5] - eta[q]) + (s[o+6] - el[q]))*s[o+4]/P.dt;
}

//  the semi-implicit step: the level of the cells of the outflow sides as it was before sfl_outlevel (olv), after the
//  wetting and drying sweep that saw the level of the outflow (sflow_eta::depth_update, flags only: the step keeps the
//  water column, si_restore)
SFL_INL void sfl_outrestore(const sfl_par P, int j, int i, const device sfr *ol, device sfr *eta, device sfr *el,
                            const device sfr *olv)
{
    const int q = int(ol[j]);

    eta[q] = olv[2*j];
    el[q] = olv[2*j+1];
}

//  the second level of a sum (sil_sum2a): the rows in 64 blocks, compensated; work item t
SFL_INL void sil_sum2a(const sfl_par P, int t, device sfr *row)
{
    const int c = (P.lx + 63)/64;
    const int n0 = t*c;
    const int n1 = n0+c<P.lx ? n0+c : P.lx;
    sfr s = 0.0f, e = 0.0f;

    for(int n=n0; n<n1; ++n)
    {
        const sfr y = row[n] - e;
        const sfr u = s + y;
        e = (u - s) - y;
        s = u;
    }

    row[P.lx + t] = s;
}

//  the numerical beach at the end of the step (sflow_momentum_SI::relax with iowave::eta_relax, um_relax, vm_relax;
//  B 99 1/2, still water): the level of a wet cell, the velocities and the momenta times the weight of the cell (1
//  outside the zones); the depth not below zero; duh, dvh the change of the momenta (for the faces); deta, the change
//  of the level over the step (the fourth-order operators: eta^n - eta^{n-1}, ho_begin), gets that of the level
//  (... the weight to the power P.nbf, the explicit steps this one is long: sflow_momentum_SI::beach_factor)
SFL_INL sfr sis_beach(const sfl_par P, sfr w)
{
    if(P.nbf>1.0f && w>0.0f && w<1.0f)
    return sfl_exp(P.nbf*sfl_log(w));

    return w;
}

SFL_INL void sis_relax(const sfl_par P, int j, int i, const device sfr *nb, device sfr *eta, device sfr *el,
                       const device sfr *dep, const device sfl_u8 *wet, device sfr *uh, device sfr *vh,
                       device sfr *U, device sfr *V, device sfr *duh, device sfr *dvh, const device sfl_u8 *fl,
                       device sfr *deta)
{
    const int q = sfl_q(i,j,P.nj);
    const sfr w = sis_beach(P,nb[q]);

    if(int(fl[q])==0)
    {
        duh[q] = 0.0f;
        dvh[q] = 0.0f;
        return;
    }

    const sfr e0 = eta[q], l0 = el[q];

    if(int(wet[q])==1)
    {
        eta[q] = w*eta[q];
        el[q] = w*el[q];
    }

    //  WL = max(eta + d, 0), eta = WL - d (in one number: as the CPU, in two: the clamp only)
    const sfr h = (eta[q] + dep[q]) + el[q];

    if((P.mode&2)==0)
    eta[q] = sfl_max(h,0.0f) - dep[q];
    else
    if(h<0.0f)
    {
        eta[q] = -dep[q];
        el[q] = 0.0f;
    }

    deta[q] = deta[q] + ((eta[q] - e0) + (el[q] - l0));

    const sfr u0 = uh[q], v0 = vh[q];

    U[q] = w*U[q];
    V[q] = w*V[q];
    uh[q] = w*u0;
    vh[q] = w*v0;
    duh[q] = uh[q] - u0;
    dvh[q] = vh[q] - v0;
}

//  the face discharges follow the change of the momenta of the two cells (relax)
SFL_INL void sis_xrelax(const sfl_par P, int j, int i, const device sfr *hx, const device sfr *duh, device sfr *qx)
{
    const int q = sfl_q(i,j,P.nj);

    if(i<P.nx-1 && hx[q]>0.0f)
    qx[q] = qx[q] + 0.5f*(duh[q] + duh[q+P.nj]);
}

SFL_INL void sis_yrelax(const sfl_par P, int j, int i, const device sfr *hy, const device sfr *dvh, device sfr *qy)
{
    const int q = sfl_q(i,j,P.nj);

    if(j<P.ny-1 && hy[q]>0.0f)
    qy[q] = qy[q] + 0.5f*(dvh[q] + dvh[q+1]);
}

//  the same for the non-hydrostatic pressure (iowave::wm_relax, pm_relax): W H and P times the weight
SFL_INL void nhs_relax(const sfl_par P, int j, int i, const device sfr *nb, device sfr *wh, device sfr *p)
{
    const int q = sfl_q(i,j,P.nj);

    const sfr w = sis_beach(P,nb[q]);

    wh[q] = w*wh[q];
    p[q] = w*p[q];
}

//  A 212 2: the implicit horizontal diffusion of a stage (sflow_idiff::diff_u, diff_v; sflow_diffusion_flux.h) with the
//  molecular viscosity W 2 (P.nu): (h nu) of a face the viscosity times the smaller depth, towards a dry cell 0, towards
//  a solid or the edge of the grid the cell's own (with the ghost value of the velocity on the right-hand side). The
//  system of component P.dc (1 u, 2 v) for the velocity f of the cell,
//    (sum c + 1/(alpha dt)) f - sum c f_nb = dxy + u/(alpha dt),   alpha = 1 - P.a,
//  is solved by Jacobi sweeps (sis_djac): sum c is less than 1/(alpha dt) by orders of magnitude for water
SFL_INL sfr sis_hnu(const sfl_par P, int q, int k, sfr hp, const device sfr *eta, const device sfr *el,
                    const device sfr *dep, const device sfl_u8 *wet, const device sfl_u8 *fl, const device sfl_u8 *brk,
                    const device sfr *nut)
{
    //  the viscosity of the two cells: A 246 2 with A 250 in the breaking ones (sflow_dflux::nu), P.nub 0 without; the
    //  eddy viscosity of A 260
    const sfr nq = ((P.nub>0.0f && int(brk[q])>0) ? P.nu + P.nub : P.nu) + (P.tu>0 ? nut[q] : 0.0f);

    if(int(fl[k])==0)
    return nq*hp;

    if(int(wet[k])==0)
    return 0.0f;

    const sfr hn = sfl_max(sfl_wl(eta[k],el[k],dep[k]),0.0f);
    const sfr nk = ((P.nub>0.0f && int(brk[k])>0) ? P.nu + P.nub : P.nu) + (P.tu>0 ? nut[k] : 0.0f);

    return 0.5f*(nq + nk)*(hp<hn ? hp : hn);
}

SFL_INL void sis_dset(const sfl_par P, int j, int i,
                      const device sfr *eta, const device sfr *el, const device sfr *dep, const device sfl_u8 *wet,
                      const device sfl_u8 *fl, const device sfr *U, const device sfr *V,
                      const device sfr *rdx, const device sfr *rdy, const device sfr *dpx, const device sfr *dpy,
                      device sfr *ce, device sfr *cw, device sfr *cn, device sfr *cs, device sfr *dg, device sfr *rh,
                      device sfr *f0, const device sfl_u8 *brk, const device sfr *nut)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const device sfr *u = P.dc==1 ? U : V;
    const sfr ia = 1.0f/((1.0f - P.a)*P.dt);
    const sfr wl = sfl_wl(eta[q],el[q],dep[q]);
    sfr cxp = 0.0f, cxm = 0.0f, cyp = 0.0f, cym = 0.0f, dxy = 0.0f;

    f0[q] = u[q];

    if(int(fl[q])==0)
    {
        ce[q] = cw[q] = cn[q] = cs[q] = 0.0f;
        dg[q] = 1.0f;
        rh[q] = u[q];
        return;
    }

    if(int(wet[q])==1 && wl>0.0f)
    {
        const sfr ih = 1.0f/wl;
        const sfr hp = wl;
        const sfr fx = P.dc==1 ? 2.0f : 1.0f, fy = P.dc==2 ? 2.0f : 1.0f;
        const sfr he = sis_hnu(P,q,q+nj,hp,eta,el,dep,wet,fl,brk,nut), hw = sis_hnu(P,q,q-nj,hp,eta,el,dep,wet,fl,brk,nut);
        const sfr hn = sis_hnu(P,q,q+1,hp,eta,el,dep,wet,fl,brk,nut), hs = sis_hnu(P,q,q-1,hp,eta,el,dep,wet,fl,brk,nut);

        cxp = fx*he*ih*rdx[i+3]/dpx[i+3];
        cxm = fx*hw*ih*rdx[i+3]/dpx[i+2];
        cyp = fy*hn*ih*rdy[j+3]/dpy[j+3];
        cym = fy*hs*ih*rdy[j+3]/dpy[j+2];

        //  the cross term, explicit with the other component (sflow_dflux::cross): 0 unless the eight neighbours are
        //  wet fluid cells
        int all = 1;

        for(int a=-1; a<=1; ++a)
        for(int c=-1; c<=1; ++c)
        {
            const int k = q + a*nj + c;
            all = (int(fl[k])==1 && int(wet[k])==1) ? all : 0;
        }

        //  (the vertical velocity, P.dc 3: none, sflow_idiff::diff_w)
        if(all==1 && P.dc!=3)
        {
            if(P.dc==1)
            {
                const sfr sx = dpx[i+3] + dpx[i+2];
                const sfr gn = 0.5f*((V[q+nj] - V[q-nj]) + (V[q+nj+1] - V[q-nj+1]))/sx;
                const sfr gs = 0.5f*((V[q+nj] - V[q-nj]) + (V[q+nj-1] - V[q-nj-1]))/sx;
                dxy = (hn*gn - hs*gs)*rdy[j+3]*ih;
            }
            else
            {
                const sfr sy = dpy[j+3] + dpy[j+2];
                const sfr ge = 0.5f*((U[q+1] - U[q-1]) + (U[q+nj+1] - U[q+nj-1]))/sy;
                const sfr gw = 0.5f*((U[q+1] - U[q-1]) + (U[q-nj+1] - U[q-nj-1]))/sy;
                dxy = (he*ge - hw*gw)*rdx[i+3]*ih;
            }
        }
    }

    sfr r = dxy + u[q]*ia;
    sfr d = cxp + cxm + cyp + cym + ia;

    //  solids and the edge of the grid: the ghost value of the velocity on the right-hand side (sflow_idiff::bc)
    if(int(fl[q+nj])==0) {r += cxp*u[q+nj]; cxp = 0.0f;}
    if(int(fl[q-nj])==0) {r += cxm*u[q-nj]; cxm = 0.0f;}
    if(int(fl[q+1])==0)  {r += cyp*u[q+1];  cyp = 0.0f;}
    if(int(fl[q-1])==0)  {r += cym*u[q-1];  cym = 0.0f;}

    //  a dry cell: f = 0
    if(int(wet[q])==0)
    {
        cxp = cxm = cyp = cym = 0.0f;
        d = 1.0f;
        r = 0.0f;
    }

    ce[q] = cxp;
    cw[q] = cxm;
    cn[q] = cyp;
    cs[q] = cym;
    dg[q] = d;
    rh[q] = r;
}

SFL_INL void sis_djac(const sfl_par P, int j, int i,
                      const device sfr *ce, const device sfr *cw, const device sfr *cn, const device sfr *cs,
                      const device sfr *dg, const device sfr *rh, const device sfr *f0, device sfr *f1)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);

    const sfr r = (rh[q] + ce[q]*f0[q+nj] + cw[q]*f0[q-nj] + cn[q]*f0[q+1] + cs[q]*f0[q-1])/dg[q];

    //  P.c > 0: its weight of the Chebyshev iteration, f1 holds the iterate before f0 (the viscosity of breaking cells)
    f1[q] = P.c>0.0f ? f1[q] + P.c*(r - f1[q]) : r;
}

//  the stage momentum after the diffusion: mh + H (f - u) in the wet cells (sflow_idiff: UHdiff)
SFL_INL void sis_dfin(const sfl_par P, int j, int i,
                      const device sfr *eta, const device sfr *el, const device sfr *dep, const device sfl_u8 *wet,
                      const device sfr *U, const device sfr *V, const device sfr *mh, const device sfr *f, device sfr *md)
{
    const int q = sfl_q(i,j,P.nj);
    const device sfr *u = P.dc==1 ? U : V;

    //  (the vertical momentum, P.dc 3: h f, sflow_idiff::diff_w)
    const sfr h = sfl_wl(eta[q],el[q],dep[q]);
    md[q] = int(wet[q])==1 ? (P.dc==3 ? h*f[q] : mh[q] + h*(f[q] - u[q])) : mh[q];
}

//  curvilinear grid: the level of the neighbour qn of cell q for the gradient, relative to the level of q
//  (sflow_momentum_SI::src_nlev): its own if the slopes may use it, the one of q at a wall, extrapolated through q
//  from the other side qo towards a dry cell
SFL_INL sfr sis_nlev(const sfl_par P, const device sfr *eta, const device sfr *el, const device sfl_u8 *bca, int q, int qn, int qo,
                     int wn, int wo, const device sfr *dep, const device sfl_u8 *fl)
{
    return int(bca[qn])==1 ? sis_de(eta,el,qn,q)*sis_fall(P,q,qn,qo,eta,el,dep,fl)
         : (wn==1 ? 0.0f : (int(bca[qo])==1 ? -sis_de(eta,el,qo,q) : 0.0f));
}

//  ... the gradient of the level of cell q (sflow_curv::grad5 with the levels of src_nlev; walls wb of sis_walls),
//  cg: the Jacobian of the cell (xe ye xn yn det)
//  the factors of the divergence of cell q: the face lengths over the area of the cell (curvilinear grid,
//  sflow_momentum_SI::div), else 1/dx and 1/dy; and the area
struct sis_dv {sfr xp, xm, yp, ym, area;};

SFL_INL sis_dv sis_divf(const sfl_par P, int q, sfr rx, sfr ry, const device sfr *met)
{
    sis_dv f;

    if(P.curv!=0)
    {
        const sfr ar = met[7*q+6];
        f.xp = met[7*q+2]/ar;
        f.xm = met[7*(q-P.nj)+2]/ar;
        f.yp = met[7*q+5]/ar;
        f.ym = met[7*(q-1)+5]/ar;
        f.area = ar;
    }
    else
    {
        f.xp = f.xm = rx;
        f.yp = f.ym = ry;
        f.area = 1.0f/(rx*ry);
    }

    return f;
}

SFL_INL sis_v2 sis_grad5(const sfl_par P, int q, int wb, const device sfr *eta, const device sfr *el,
                         const device sfl_u8 *bca, const device sfr *cg, const device sfr *dep, const device sfl_u8 *fl)
{
    const int nj = P.nj;
    const sfr fE = sis_nlev(P,eta,el,bca,q,q+nj,q-nj,(wb>>1)&1,wb&1,dep,fl);
    const sfr fW = sis_nlev(P,eta,el,bca,q,q-nj,q+nj,wb&1,(wb>>1)&1,dep,fl);
    const sfr fN = sis_nlev(P,eta,el,bca,q,q+1,q-1,(wb>>3)&1,(wb>>2)&1,dep,fl);
    const sfr fS = sis_nlev(P,eta,el,bca,q,q-1,q+1,(wb>>2)&1,(wb>>3)&1,dep,fl);
    const sfr fe = fE - fW, fn = fN - fS;
    const sfr xe = cg[7*q+2], ye = cg[7*q+3], xn = cg[7*q+4], yn = cg[7*q+5], det = cg[7*q+6];

    sis_v2 g;
    g.x = sfl_abs(det)>0.0f ? (fe*yn - ye*fn)/det : 0.0f;
    g.y = sfl_abs(det)>0.0f ? (xe*fn - fe*xn)/det : 0.0f;
    return g;
}

//  ... the gradient of the depth of cell q, a neighbour outside the grid (or a solid) or, A 221 2, dry land mirrored
//  (nh_predictor: dep)
SFL_INL sfr sis_dnb(const sfl_par P, int qn, int q, const device sfr *dep, const device sfl_u8 *fl, const device sfl_u8 *wet)
{
    return (int(fl[qn])==1 && !(P.dw!=0 && int(wet[qn])==0)) ? dep[qn] - dep[q] : 0.0f;
}

SFL_INL sis_v2 sis_dgrad(const sfl_par P, int q, const device sfr *dep, const device sfl_u8 *fl, const device sfl_u8 *wet, const device sfr *cg)
{
    const int nj = P.nj;
    return sis_g5(q,sis_dnb(P,q+nj,q,dep,fl,wet),sis_dnb(P,q-nj,q,dep,fl,wet),sis_dnb(P,q+1,q,dep,fl,wet),sis_dnb(P,q-1,q,dep,fl,wet),cg);
}

//  advective fluxes of UH and VH through an x-face: the BCG face values upwind of the discharge at t^{n+1/2}
SFL_INL void sis_xflux(const sfl_par P, int j, int gi,
                       const device sfr *eta, const device sfr *el, const device sfr *dep, const device sfl_u8 *bca,
                       const device sfr *U, const device sfr *V,
                       const device sfr *hx, const device sfr *hy, const device sfr *qxa, const device sfr *qya,
                       const device sfr *qxn, device sfr *fxu, device sfr *fxv,
                       const device sfr *rdx, const device sfr *dpx, const device sfr *dpy,
                       const device sfr *edx, const device sfr *edy, const device sfl_u8 *fl,
                       const device sfr *sps, const device sfr *met, const device sfr *cg, const device sfl_u8 *sts)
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

            //  curvilinear grid (advection_bcg): the normal velocity of the face, the slopes per index (dx 1), the
            //  Courant number with the normal distance of the centres, the source by sflow_curv::grad5, the
            //  transverse term over the distance along the face
            if(int(bca[qu])==1 && P.curv!=0)
            {
                const sfr hl = int(bca[q])==1 ? sfl_wl(eta[q],el[q],dep[q]) : 0.0f;
                const sfr hr = int(bca[q+nj])==1 ? sfl_wl(eta[q+nj],el[q+nj],dep[q+nj]) : 0.0f;
                const sfr ln = met[7*q+2];
                const sfr nxf = ln>0.0f ? met[7*q]/ln : 1.0f, nyf = ln>0.0f ? met[7*q+1]/ln : 0.0f;
                const sfr uf = (hl + hr)>0.0f ? (hl*(U[q]*nxf + V[q]*nyf) + hr*(U[q+nj]*nxf + V[q+nj]*nyf))/(hl + hr) : 0.0f;
                const sfr a = t>=0.0f ? 1.0f : -1.0f;
                const sfr c = sfl_min(sfl_abs(uf)*P.dt/cg[7*q],1.0f);
                const int om = int(bca[qu-nj]), op = int(bca[qu+nj]);
                const int os = int(bca[qu-1]), on = int(bca[qu+1]);
                const int wb = sis_walls(P,iu,j,edx,edy,fl);
                const sis_v2 gg = sis_grad5(P,qu,wb,eta,el,bca,cg,dep,fl);
                const sfr gx = gg.x, gy = gg.y;

                fu += a*(1.0f - c)*sis_slope(U[qu-nj],U[qu],U[qu+nj],1.0f,1.0f,om,op)*0.5f + 0.5f*P.dt*(-(P.g*gx));
                fv += a*(1.0f - c)*sis_slope(V[qu-nj],V[qu],V[qu+nj],1.0f,1.0f,om,op)*0.5f + 0.5f*P.dt*(-(P.g*gy));

                const sfr hs = hy[qu-1] + hy[qu];

                if(hs>P.a244)
                {
                    const sfr v = (qya[qu-1] + qya[qu])/hs;
                    const sfr ds = 0.5f*(cg[7*(qu-1)+1] + cg[7*qu+1]);

                    fu -= 0.5f*P.dt*v*sis_slope(U[qu-1],U[qu],U[qu+1],1.0f,1.0f,os,on)/ds;
                    fv -= 0.5f*P.dt*v*sis_slope(V[qu-1],V[qu],V[qu+1],1.0f,1.0f,os,on)/ds;
                }
            }
            else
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
                const int wb = sis_walls(P,iu,j,edx,edy,fl);
                const int sb = P.nst>0 ? int(sts[qu]) : 0;

                fu += a*(1.0f - c)*sis_slope(U[qu-nj],U[qu],U[qu+nj],dm,dp,om,op)*0.5f*dx
                    + 0.5f*P.dt*sis_src(P,qu,nj,eta,el,bca,dm,dp,wb&1,(wb>>1)&1,sps,sb&3,dep,fl);
                fv += a*(1.0f - c)*sis_slope(V[qu-nj],V[qu],V[qu+nj],dm,dp,om,op)*0.5f*dx
                    + 0.5f*P.dt*sis_src(P,qu,1,eta,el,bca,em,ep,(wb>>2)&1,(wb>>3)&1,sps,(sb>>2)&3,dep,fl);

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
                       const device sfr *edx, const device sfr *edy, const device sfl_u8 *fl,
                       const device sfr *sps, const device sfr *met, const device sfr *cg, const device sfl_u8 *sts)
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

            //  curvilinear grid: as sis_xflux
            if(int(bca[qu])==1 && P.curv!=0)
            {
                const sfr hl = int(bca[q])==1 ? sfl_wl(eta[q],el[q],dep[q]) : 0.0f;
                const sfr hr = int(bca[q+1])==1 ? sfl_wl(eta[q+1],el[q+1],dep[q+1]) : 0.0f;
                const sfr ln = met[7*q+5];
                const sfr nxf = ln>0.0f ? met[7*q+3]/ln : 0.0f, nyf = ln>0.0f ? met[7*q+4]/ln : 1.0f;
                const sfr vf = (hl + hr)>0.0f ? (hl*(U[q]*nxf + V[q]*nyf) + hr*(U[q+1]*nxf + V[q+1]*nyf))/(hl + hr) : 0.0f;
                const sfr a = t>=0.0f ? 1.0f : -1.0f;
                const sfr c = sfl_min(sfl_abs(vf)*P.dt/cg[7*q+1],1.0f);
                const int om = int(bca[qu-1]), op = int(bca[qu+1]);
                const int ow = int(bca[qu-nj]), oe = int(bca[qu+nj]);
                const int wb = sis_walls(P,i,ju,edx,edy,fl);
                const sis_v2 gg = sis_grad5(P,qu,wb,eta,el,bca,cg,dep,fl);
                const sfr gx = gg.x, gy = gg.y;

                fu += a*(1.0f - c)*sis_slope(U[qu-1],U[qu],U[qu+1],1.0f,1.0f,om,op)*0.5f + 0.5f*P.dt*(-(P.g*gx));
                fv += a*(1.0f - c)*sis_slope(V[qu-1],V[qu],V[qu+1],1.0f,1.0f,om,op)*0.5f + 0.5f*P.dt*(-(P.g*gy));

                const sfr hs = hx[qu-nj] + hx[qu];

                if(hs>P.a244)
                {
                    const sfr u = (qxa[qu-nj] + qxa[qu])/hs;
                    const sfr ds = 0.5f*(cg[7*(qu-nj)] + cg[7*qu]);

                    fu -= 0.5f*P.dt*u*sis_slope(U[qu-nj],U[qu],U[qu+nj],1.0f,1.0f,ow,oe)/ds;
                    fv -= 0.5f*P.dt*u*sis_slope(V[qu-nj],V[qu],V[qu+nj],1.0f,1.0f,ow,oe)/ds;
                }
            }
            else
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
                const int wb = sis_walls(P,i,ju,edx,edy,fl);
                const int sb = P.nst>0 ? int(sts[qu]) : 0;

                fu += a*(1.0f - c)*sis_slope(U[qu-1],U[qu],U[qu+1],dm,dp,om,op)*0.5f*dy
                    + 0.5f*P.dt*sis_src(P,qu,nj,eta,el,bca,em,ep,wb&1,(wb>>1)&1,sps,sb&3,dep,fl);
                fv += a*(1.0f - c)*sis_slope(V[qu-1],V[qu],V[qu+1],dm,dp,om,op)*0.5f*dy
                    + 0.5f*P.dt*sis_src(P,qu,1,eta,el,bca,dm,dp,(wb>>2)&1,(wb>>3)&1,sps,(sb>>2)&3,dep,fl);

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
                       const device sfr *dpx, const device sfr *dpy, const device sfr *edx, const device sfr *edy,
                       const device sfr *dnx, const device sfr *dny, const device sfl_u8 *dwc, const device sfl_u8 *fl,
                       const device sfr *sps, const device sfr *cg, const device sfl_u8 *sts)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const sfr h = sfl_wl(eta[q],el[q],dep[q]);
    const int dp = (int(wet[q])==1 && h>10.0f*P.a244) ? 1 : 0;
    const int wb = sis_walls(P,i,j,edx,edy,fl) | sis_dwbits(P,i,j,q,dwc,wet);
    const int sb = P.nst>0 ? int(sts[q]) : 0;
    sfr ax = 0.0f, ay = 0.0f;

    //  curvilinear grid: src_cell by sflow_curv::grad5
    if(P.curv!=0)
    {
        if(dp==1)
        {
            const sis_v2 gg = sis_grad5(P,q,wb,eta,el,bca,cg,dep,fl);
            ax = h*(-(P.g*gg.x));
            ay = h*(-(P.g*gg.y));
        }
    }
    else
    {
        ax = dp==1 ? h*sis_src(P,q,nj,eta,el,bca,dpx[i+2],dpx[i+3],wb&1,(wb>>1)&1,sps,sb&3,dep,fl) : 0.0f;
        ay = dp==1 ? h*sis_src(P,q,1,eta,el,bca,dpy[j+2],dpy[j+3],(wb>>2)&1,(wb>>3)&1,sps,(sb>>2)&3,dep,fl) : 0.0f;
    }

    //  non-hydrostatic pressure (src_nh): the increment of the cell momentum of the step before over dt_old
    if(P.nh!=0 && P.first==0 && dp==1)
    {
        ax += P.r*dnx[q]/P.dt;
        ay += P.r*dny[q]/P.dt;
    }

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
                           const device sfr *rdx, const device sfr *rdy, const device sfr *met)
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
            const sis_dv f = sis_divf(P,q,rdx[i+3],rdy[j+3],met);
            const sfr dv = P.curv!=0 ? (qxn[q]*f.xp - qxn[q-nj]*f.xm) + (qyn[q]*f.yp - qyn[q-1]*f.ym)
                                     : (qxn[q] - qxn[q-nj])*f.xp + (qyn[q] - qyn[q-1])*f.yp;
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
                         device sfr *fu, device sfr *fv,
                         const device sfr *mns2, const device sfr *mn02, const device sfr *met, const device sfr *cg, int mo,
                         const device sfr *dep)
{
    const int q1 = q-2*st, q2 = q-st, q4 = q+st, q5 = q+2*st, q6 = q+3*st;
    const int o = n+3;
    sfr t = qfn[q];

    if(P.fts>0.0f)
    {
        const sfr wf = (fwc[q]>0.0f && fwc[q4]>0.0f) ? 0.5f*(fwc[q] + fwc[q4]) : 0.0f;

        if(wf>0.0f && hf[q]>0.0f)
        {
            const sfr wl = sis_weight(P,q,q4,eta,el,dep), wr = 1.0f - wl;
            sfr dq = wl*(mns[q] - mn0[q]) + wr*(mns[q4] - mn0[q4]);

            //  curvilinear grid (fast_discharge): the increments along the face normal, the normal distance
            if(P.curv!=0)
            {
                const sfr ln = met[7*q+mo+2];
                const sfr nxf = ln>0.0f ? met[7*q+mo]/ln : (mo==0 ? 1.0f : 0.0f);
                const sfr nyf = ln>0.0f ? met[7*q+mo+1]/ln : (mo==0 ? 0.0f : 1.0f);
                const sfr du0 = mo==0 ? mns[q] - mn0[q] : mns2[q] - mn02[q], du4 = mo==0 ? mns[q4] - mn0[q4] : mns2[q4] - mn02[q4];
                const sfr dv0 = mo==0 ? mns2[q] - mn02[q] : mns[q] - mn0[q], dv4 = mo==0 ? mns2[q4] - mn02[q4] : mns[q4] - mn0[q4];
                dq = wl*(du0*nxf + dv0*nyf) + wr*(du4*nxf + dv4*nyf);
                dp = cg[7*q+(mo==0 ? 0 : 1)];
            }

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

//  the face of an open edge: q^n with the velocity of the ghost cell (inflow) or of the cell. The outflow side of B 60
//  (kind 3) and a patch outlet (4): the ghost cell of the stage (sfl_edge_x/y: zero gradient, vel_bc in stage_vel), the
//  other edges the ghost velocity the host set for the step
SFL_INL void sis_flux_e(int q, int qc, sfr s, const device sfr *ed, int ne, int side, int o,
                        const device sfr *U, const device sfr *V, const device sfr *qfn, device sfr *fu, device sfr *fv,
                        int kind, int qg)
{
    sfr a = 0.0f, b = 0.0f;

    if(sis_closed(ed,ne,side,o)==0)
    {
        const sfr qn = qfn[q];
        const int in = s*qn>0.0f ? 1 : 0;
        const sfr ug = (kind==3 || kind==4) ? U[qg] : sis_ed(ed,ne,side,10,o);
        const sfr vg = (kind==3 || kind==4) ? V[qg] : sis_ed(ed,ne,side,11,o);

        a = qn*(in==1 ? ug : U[qc]);
        b = qn*(in==1 ? vg : V[qc]);
    }

    fu[q] = a;
    fv[q] = b;
}

SFL_INL void sis_xflux_rk(const sfl_par P, int j, int gi,
                          const device sfr *eta, const device sfr *el, const device sfr *U, const device sfr *V,
                          const device sfr *uhs, const device sfr *uh0, const device sfr *fwc,
                          const device sfr *alx, const device sfr *hx, const device sfr *qxo, const device sfr *qxn,
                          device sfr *fxu, device sfr *fxv,
                          const device sfr *cx, const device sfr *dpx, const device sfr *edx,
                          const device sfr *vhs, const device sfr *vh0, const device sfr *met, const device sfr *cg,
                          const device sfr *ed, const device sfr *dep)
{
    const int i = gi-1;
    const int q = sfl_q(i,j,P.nj);

    if(i>=0 && i<P.nx-1)
    sis_flux_rk(P,q,P.nj,i,cx,P.nx+6,dpx[i+3],eta,el,U,V,uhs,uh0,fwc,alx,hx,qxo,fxu,fxv,vhs,vh0,met,cg,0,dep);
    else
    sis_flux_e(q,i<0 ? q+P.nj : q,i<0 ? 1.0f : -1.0f,edx,P.ny,i<0 ? 0 : 1,j,U,V,qxn,fxu,fxv,i<0 ? sfl_kind(P.oxm,ed,j) : sfl_kind(P.oxp,ed,5*P.ny+j),
               i<0 ? q : q+P.nj);
}

SFL_INL void sis_yflux_rk(const sfl_par P, int gj, int i,
                          const device sfr *eta, const device sfr *el, const device sfr *U, const device sfr *V,
                          const device sfr *vhs, const device sfr *vh0, const device sfr *fwc,
                          const device sfr *aly, const device sfr *hy, const device sfr *qyo, const device sfr *qyn,
                          device sfr *fyu, device sfr *fyv,
                          const device sfr *cy, const device sfr *dpy, const device sfr *edy,
                          const device sfr *uhs, const device sfr *uh0, const device sfr *met, const device sfr *cg,
                          const device sfr *ed, const device sfr *dep)
{
    const int j = gj-1;
    const int q = sfl_q(i,j,P.nj);

    if(j>=0 && j<P.ny-1)
    sis_flux_rk(P,q,1,j,cy,P.nj,dpy[j+3],eta,el,U,V,vhs,vh0,fwc,aly,hy,qyo,fyu,fyv,uhs,uh0,met,cg,3,dep);
    else
    sis_flux_e(q,j<0 ? q+1 : q,j<0 ? 1.0f : -1.0f,edy,P.nx,j<0 ? 0 : 1,i,U,V,qyn,fyu,fyv,j<0 ? sfl_kind(P.oym,ed,i) : sfl_kind(P.oyp,ed,5*P.nx+i),
               j<0 ? q : q+1);
}

//  the exchange of momentum along a hydraulic jump (sflow_momentum_SI::jump_cell, ::jump_exchange): the weight of a jump
//  between the cells q and qn = q + s st, across a face with the normal nx, ny
SFL_INL sfr sis_jump_pair(const sfl_par P, int q, int qn, sfr s, sfr nx, sfr ny,
                          const device sfr *eta, const device sfr *el, const device sfr *dep, const device sfl_u8 *fl,
                          const device sfr *uh, const device sfr *vh, sfr h)
{
    if(int(fl[qn])!=1)
    return 0.0f;

    const sfr hn = sfl_wl(eta[qn],el[qn],dep[qn]);

    if(hn<=10.0f*P.a244)
    return 0.0f;

    //  level and depth rise to the same side
    const sfr de = sis_de(eta,el,qn,q), dh = de + (dep[qn] - dep[q]), hm = sfl_min(h,hn);
    const sfr d = sfl_min(sfl_abs(dh),sfl_abs(de));

    if(dh*de<=0.0f || d<=sfr(2.0f)/sfr(10.0f)*hm)
    return 0.0f;

    //  fast flow in one of the two cells that slows down from the one to the other (by more than the round-off)
    if(sfl_max((uh[q]*uh[q] + vh[q]*vh[q])/(h*h*h),(uh[qn]*uh[qn] + vh[qn]*vh[qn])/(hn*hn*hn))<=P.g)
    return 0.0f;

    if(s*((uh[qn]*nx + vh[qn]*ny)/hn - (uh[q]*nx + vh[q]*ny)/h)>=-1.0e-6f*sfl_sqrt(P.g*hm))
    return 0.0f;

    return sfl_min((d/hm - sfr(2.0f)/sfr(10.0f))/(sfr(3.0f)/sfr(10.0f)),1.0f);
}

//  ... the weight of the cell q for a jump along x (st = nj, mo 0) or y (st = 1, mo 3)
SFL_INL sfr sis_jump_cell(const sfl_par P, int q, int st, int mo,
                          const device sfr *eta, const device sfr *el, const device sfr *dep, const device sfl_u8 *fl,
                          const device sfr *uh, const device sfr *vh, const device sfr *met)
{
    const sfr h = sfl_wl(eta[q],el[q],dep[q]);

    if(int(fl[q])!=1 || h<=10.0f*P.a244)
    return 0.0f;

    sfr nxp = mo==0 ? 1.0f : 0.0f, nyp = mo==0 ? 0.0f : 1.0f, nxm = nxp, nym = nyp;

    if(P.curv!=0)
    {
        const sfr lp = met[7*q+mo+2], lm = met[7*(q-st)+mo+2];
        nxp = lp>0.0f ? met[7*q+mo]/lp : nxp;
        nyp = lp>0.0f ? met[7*q+mo+1]/lp : nyp;
        nxm = lm>0.0f ? met[7*(q-st)+mo]/lm : nxm;
        nym = lm>0.0f ? met[7*(q-st)+mo+1]/lm : nym;
    }

    return sfl_max(sis_jump_pair(P,q,q-st,-1.0f,nxm,nym,eta,el,dep,fl,uh,vh,h),
                   sis_jump_pair(P,q,q+st,1.0f,nxp,nyp,eta,el,dep,fl,uh,vh,h));
}

//  ... the fluxes of U and V of the face between q and qr = q + sf, w the weight, dn the distance of the centres
SFL_INL void sis_jump_face(const sfl_par P, int q, int qr, sfr w, sfr H, sfr hm, sfr dn, const device sfr *U, const device sfr *V,
                           device sfr *fu, device sfr *fv)
{
    const sfr u = 0.5f*(sfl_sqrt(U[q]*U[q] + V[q]*V[q]) + sfl_sqrt(U[qr]*U[qr] + V[qr]*V[qr]));
    const sfr k = w*sfl_min(0.5f*P.adis*(u + sfl_sqrt(P.g*H))*H,sfr(2.0f)/sfr(10.0f)*dn/P.dt*hm);

    fu[q] -= k*(U[qr] - U[q]);
    fv[q] -= k*(V[qr] - V[q]);
}

SFL_INL void sis_jump(const sfl_par P, int j, int i,
                      const device sfr *eta, const device sfr *el, const device sfr *dep, const device sfl_u8 *fl,
                      const device sfr *uh, const device sfr *vh, const device sfr *U, const device sfr *V,
                      const device sfr *hx, const device sfr *hy, device sfr *fxu, device sfr *fxv,
                      device sfr *fyu, device sfr *fyv, const device sfr *dpx, const device sfr *dpy,
                      const device sfr *met, const device sfr *cg)
{
    const int q = sfl_q(i,j,P.nj), qx = q + P.nj, qy = q + 1;

    if(i<P.nx-1 && hx[q]>P.a244 && int(fl[q])==1 && int(fl[qx])==1)
    {
        const sfr hm = sfl_min(sfl_wl(eta[q],el[q],dep[q]),sfl_wl(eta[qx],el[qx],dep[qx]));

        if(hm>10.0f*P.a244)
        {
        const sfr w = sfl_max(sis_jump_cell(P,q,1,3,eta,el,dep,fl,uh,vh,met),sis_jump_cell(P,qx,1,3,eta,el,dep,fl,uh,vh,met));

        if(w>0.0f)
        sis_jump_face(P,q,qx,w,hx[q],hm,P.curv!=0 ? cg[7*q] : dpx[i+3],U,V,fxu,fxv);
        }
    }

    if(j<P.ny-1 && hy[q]>P.a244 && int(fl[q])==1 && int(fl[qy])==1)
    {
        const sfr hm = sfl_min(sfl_wl(eta[q],el[q],dep[q]),sfl_wl(eta[qy],el[qy],dep[qy]));

        if(hm>10.0f*P.a244)
        {
        const sfr w = sfl_max(sis_jump_cell(P,q,P.nj,0,eta,el,dep,fl,uh,vh,met),sis_jump_cell(P,qy,P.nj,0,eta,el,dep,fl,uh,vh,met));

        if(w>0.0f)
        sis_jump_face(P,q,qy,w,hy[q],hm,P.curv!=0 ? cg[7*q+1] : dpy[j+3],U,V,fyu,fyv);
        }
    }
}

//  predictor of the explicit terms; fsx, fsy: the sources (met_forcing::source_sflow: the wind stress and the air pressure
//  gradient of W 200 with the depth at t^n (WL0 of sflow_momentum_SI), the Coriolis force of the stage state)
SFL_INL void sis_pred(const sfl_par P, int j, int i,
                      const device sfr *uh, const device sfr *vh, const device sfr *uhs, const device sfr *vhs,
                      const device sfl_u8 *wet,
                      const device sfr *fxu, const device sfr *fxv, const device sfr *fyu, const device sfr *fyv,
                      device sfr *uhp, device sfr *vhp, device sfr *fsx, device sfr *fsy,
                      const device sfr *rdx, const device sfr *rdy, const device sfr *fc,
                      const device sfr *uhd, const device sfr *vhd, const device sfr *met,
                      const device sfr *eta, const device sfr *el, const device sfr *dep)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const int w = int(wet[q]);
    const sfr rx = rdx[i+3], ry = rdy[j+3];
    sfr sx = 0.0f, sy = 0.0f;
    if((P.mw & 13)!=0 && w==1)
    {
        sx += fc[5*q+1];
        sy += fc[5*q+2];
    }
    if((P.mw & 2)!=0 && w==1)
    {
        const sfr h0 = sfl_wl(eta[q],el[q],dep[q]);
        sx -= h0*fc[5*q+3];
        sy -= h0*fc[5*q+4];
    }
    if(P.cor!=0)
    {
        sx += fc[5*q]*vhs[q];
        sy -= fc[5*q]*uhs[q];
    }
    sfr F, G;

    //  curvilinear grid: the fluxes per face length over the face lengths and the area of the cell (sflow_curv::div)
    if(P.curv!=0)
    {
        const sfr l1 = met[7*q+2], l1m = met[7*(q-nj)+2], l2 = met[7*q+5], l2m = met[7*(q-1)+5], ar = met[7*q+6];
        F = -((fxu[q]*l1 - fxu[q-nj]*l1m) + (fyu[q]*l2 - fyu[q-1]*l2m))/ar + sx;
        G = -((fxv[q]*l1 - fxv[q-nj]*l1m) + (fyv[q]*l2 - fyv[q-1]*l2m))/ar + sy;
    }
    else
    {
        F = -(fxu[q] - fxu[q-nj])*rx - (fyu[q] - fyu[q-1])*ry + sx;
        G = -(fxv[q] - fxv[q-nj])*rx - (fyv[q] - fyv[q-1])*ry + sy;
    }

    //  stage of the predictor: a the weight of t^n (one-step predictor: 0, the stage state is t^n)
    //  uhd, vhd: the stage momenta after the implicit diffusion (A 212 2), else uhs, vhs
    uhp[q] = w==1 ? P.a*uh[q] + (1.0f - P.a)*(uhd[q] + P.dt*F) : 0.0f;
    vhp[q] = w==1 ? P.a*vh[q] + (1.0f - P.a)*(vhd[q] + P.dt*G) : 0.0f;
    fsx[q] = sx;
    fsy[q] = sy;
}

//  mass flux dissipation of fast flow (A 231, sflow_momentum_SI::dissipation): the coefficient k of face q, direction x
//  (st = nj) or y (st = 1), and j, the difference of eta the limited slopes of its two cells explain.  dl, dp, dr: the
//  centre distances of the faces before, of and after q; cl, cr the widths of the two cells (curvilinear: 1)
struct sis_kj {sfr k, j;};

SFL_INL sis_kj sis_diss(const sfl_par P, int q, int st, sfr H, sfr dn, sfr dl, sfr dp, sfr dr, sfr cl, sfr cr,
                     const device sfr *eta, const device sfr *el, const device sfr *qn, const device sfr *dep,
                     const device sfl_u8 *bca, const device sfl_u8 *fl)
{
    sis_kj r;
    r.k = r.j = 0.0f;

    if(P.adis<=0.0f || H<=P.a244)
    return r;

    const sfr u = sfl_abs(qn[q])/H, c = sfl_sqrt(P.g*H);
    const sfr fr = u/c;

    if(fr<=0.5f)
    return r;

    const int qm = q-st, qr = q+st, qp = q+2*st;
    const sfr hd = 10.0f*P.a244;
    const sfr h0 = sfl_wl(eta[q],el[q],dep[q]), h1 = sfl_wl(eta[qr],el[qr],dep[qr]);

    if(int(bca[q])!=1 || int(bca[qr])!=1 || h0<=hd || h1<=hd)
    return r;

    const sfr wd = sfl_max(sfl_min(2.0f - 2.0f*sfl_abs(dep[q] - dep[qr])/sfl_min(h0,h1),1.0f),0.0f);

    if(wd<=0.0f)
    return r;

    const int om = (int(bca[qm])==1 && sfl_wl(eta[qm],el[qm],dep[qm])>hd) ? 1 : 0;
    const int op = (int(bca[qp])==1 && sfl_wl(eta[qp],el[qp],dep[qp])>hd) ? 1 : 0;

    //  the levels as differences to the first cell of the face
    const sfr em = sis_de(eta,el,qm,q), er = sis_de(eta,el,qr,q), ep = sis_de(eta,el,qp,q);

    //  at the edge of the grid and at solids the slope to the inner cell
    const sfr sl = int(fl[qm])==1 ? sis_slope(em,0.0f,er,dl,dp,om,1) : er/dp;
    const sfr sr = int(fl[qp])==1 ? sis_slope(0.0f,er,ep,dp,dr,1,op) : er/dp;

    r.j = 0.5f*(sl*cl + sr*cr);

    r.k = P.adis*0.5f*(u + c)*dn*sfl_min((fr - 0.5f)/0.5f,1.0f)*wd;

    return r;
}

//  one face of the eta system, direction x (st = nj) or y (st = 1)
SFL_INL void sis_asm(const sfl_par P, int q, int st, int ho, sfr dp, sfr len,
                     const device sfr *eta, const device sfr *el, const device sfr *deta, const device sfl_u8 *hoc,
                     const device sfr *mp, const device sfr *hf, const device sfr *alf,
                     device sfr *g0, device sfr *c0, device sfr *qe, device sfr *af, device sfr *as, const device sfr *sps,
                     const device sfr *mp2, const device sfr *met, const device sfr *cg, int mo,
                     const device sfr *qn, const device sfr *dep, const device sfl_u8 *bca, const device sfl_u8 *fl, sfr dl, sfr dr, sfr cl, sfr cr,
                     const device sfr *thg)
{
    const int qr = q + st;
    const sfr H = hf[q];
    const sfr tf = 0.5f*(thg[q] + thg[qr]);     //  theta of the gravity term
    sfr g = 0.0f, c = 0.0f, e = 0.0f, a = 0.0f;
    const sfr wl = sis_weight(P,q,qr,eta,el,dep), wr = 1.0f - wl;

    //  curvilinear grid (si_assemble): the normal distance of the centres, the face length, the predictor along the
    //  face normal (mo 0 an i-face, mp = UH, mp2 = VH; 3 a j-face, mp = VH, mp2 = UH); second order only (hox, hoy 0)
    if(P.curv!=0)
    {
        const sfr ln = met[7*q+mo+2];
        const sfr nxf = ln>0.0f ? met[7*q+mo]/ln : (mo==0 ? 1.0f : 0.0f);
        const sfr nyf = ln>0.0f ? met[7*q+mo+1]/ln : (mo==0 ? 0.0f : 1.0f);
        dp = cg[7*q+(mo==0 ? 0 : 1)];
        len = ln;

        if(H>0.0f)
        {
            const sfr um = mo==0 ? wl*mp[q] + wr*mp[qr] : wl*mp2[q] + wr*mp2[qr];
            const sfr vm = mo==0 ? wl*mp2[q] + wr*mp2[qr] : wl*mp[q] + wr*mp[qr];

            g = sis_de(eta,el,qr,q)/dp;
            e = alf[q]*(um*nxf + vm*nyf - P.dt*P.g*H*(1.0f - tf)*g);
            const sis_kj K = sis_diss(P,q,st,H,dp,1.0f,1.0f,1.0f,1.0f,1.0f,eta,el,qn,dep,bca,fl);

            e += K.k/dp*K.j;
            a = P.th*P.dt*(P.g*tf*P.dt*alf[q]*H + K.k)/dp;
        }

        g0[q] = g;
        c0[q] = 0.0f;
        qe[q] = e;
        af[q] = a;
        as[q] = a*len;
        return;
    }

    if(H>0.0f)
    {
        const int h4 = (ho!=0 && int(hoc[q-st])==1 && int(hoc[q])==1 && int(hoc[qr])==1 && int(hoc[qr+st])==1) ? 1 : 0;
        sfr pr = P.sht!=0 ? wl*mp[q] + wr*mp[qr] : 0.5f*(mp[q] + mp[qr]);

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

        e = alf[q]*(pr - P.dt*P.g*H*((1.0f - tf)*g + tf*c));
        const sis_kj K = sis_diss(P,q,st,H,dp,dl,dp,dr,cl,cr,eta,el,qn,dep,bca,fl);

        e += K.k/dp*K.j;
        a = P.th*P.dt*(P.g*tf*P.dt*alf[q]*H + K.k)/dp;

        //  X 10 3: the ship pressure as the level it holds, its face gradient with the gravity term (si_assemble)
        if(P.ship!=0)
        e -= alf[q]*P.dt*P.g*H*(sps[qr] - sps[q])/dp;
    }

    g0[q] = g;
    c0[q] = c;
    qe[q] = e;
    af[q] = a;
    as[q] = a*len;
}

//  the face of an edge: s = 1 at the lower edge, qc the cell
SFL_INL void sis_asm_e(const sfl_par P, int q, int qc, sfr s, const device sfr *ed, int n, int side, int c,
                       const device sfr *mp, device sfr *g0, device sfr *c0, device sfr *qe, device sfr *af, device sfr *as,
                       const device sfr *mp2, const device sfr *met, int mo, const device sfr *thg)
{
    const int t = int(sis_ed(ed,n,side,0,c));
    const sfr H = sis_ed(ed,n,side,4,c), al = sis_ed(ed,n,side,5,c), g = sis_ed(ed,n,side,6,c);
    sfr e = 0.0f, a = 0.0f;

    if(t==3 && H>0.0f)
    {
        //  curvilinear grid (si_assemble, open faces): the predictor of the cell along the normal of the edge face (mo 0
        //  an i-face, mp = UH, mp2 = VH; 3 a j-face, mp = VH, mp2 = UH)
        sfr up = mp[qc];

        if(P.curv!=0)
        {
            const sfr ln = met[7*q+mo+2];
            const sfr nxf = ln>0.0f ? met[7*q+mo]/ln : (mo==0 ? 1.0f : 0.0f);
            const sfr nyf = ln>0.0f ? met[7*q+mo+1]/ln : (mo==0 ? 0.0f : 1.0f);
            up = mo==0 ? mp[qc]*nxf + mp2[qc]*nyf : mp2[qc]*nxf + mp[qc]*nyf;
        }

        e = al*(up - P.dt*P.g*H*(1.0f - thg[qc])*g);
        a = P.th*P.dt*P.g*thg[qc]*P.dt*al*H*sis_ed(ed,n,side,8,c);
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
                      const device sfr *rdy, const device sfr *dpx, const device sfr *ed, const device sfr *sps,
                      const device sfr *vhp, const device sfr *met, const device sfr *cg, const device sfr *qxn,
                      const device sfr *dep, const device sfl_u8 *bca, const device sfr *rdx, const device sfl_u8 *fl,
                      const device sfr *thg)
{
    const int i = gi-1;
    const int q = sfl_q(i,j,P.nj);

    if(i>=0 && i<P.nx-1)
    sis_asm(P,q,P.nj,P.hox,dpx[i+3],1.0f/rdy[j+3],eta,el,deta,hoc,uhp,hx,alx,gx0,cx0,qxe,ax,axs,sps,vhp,met,cg,0,
            qxn,dep,bca,fl,dpx[i+2],dpx[i+4],1.0f/rdx[i+3],1.0f/rdx[i+4],thg);
    else
    sis_asm_e(P,q,i<0 ? q+P.nj : q,i<0 ? 1.0f : -1.0f,ed,P.ny,i<0 ? 0 : 1,j,uhp,gx0,cx0,qxe,ax,axs,vhp,met,0,thg);
}

SFL_INL void sis_yasm(const sfl_par P, int gj, int i,
                      const device sfr *eta, const device sfr *el, const device sfr *deta, const device sfl_u8 *hoc,
                      const device sfr *vhp, const device sfr *hy, const device sfr *aly,
                      device sfr *gy0, device sfr *cy0, device sfr *qye, device sfr *ay, device sfr *ays,
                      const device sfr *rdx, const device sfr *dpy, const device sfr *ed, const device sfr *sps,
                      const device sfr *uhp, const device sfr *met, const device sfr *cg, const device sfr *qyn,
                      const device sfr *dep, const device sfl_u8 *bca, const device sfr *rdy, const device sfl_u8 *fl,
                      const device sfr *thg)
{
    const int j = gj-1;
    const int q = sfl_q(i,j,P.nj);

    if(j>=0 && j<P.ny-1)
    sis_asm(P,q,1,P.hoy,dpy[j+3],1.0f/rdx[i+3],eta,el,deta,hoc,vhp,hy,aly,gy0,cy0,qye,ay,ays,sps,uhp,met,cg,3,
            qyn,dep,bca,fl,dpy[j+2],dpy[j+4],1.0f/rdy[j+3],1.0f/rdy[j+4],thg);
    else
    sis_asm_e(P,q,j<0 ? q+1 : q,j<0 ? 1.0f : -1.0f,ed,P.nx,j<0 ? 0 : 1,i,vhp,gy0,cy0,qye,ay,ays,uhp,met,3,thg);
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
                     const device sfr *rdx, const device sfr *rdy, const device sfr *edx, const device sfr *edy,
                     const device sfr *met, const device sfr *wvs, const device sfr *hsr)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const sis_dv f = sis_divf(P,q,rdx[i+3],rdy[j+3],met);
    const sfr area = f.area;
    const sfr de = P.curv!=0 ? (qxe[q]*f.xp - qxe[q-nj]*f.xm) + (qye[q]*f.yp - qye[q-1]*f.ym)
                             : (qxe[q] - qxe[q-nj])*f.xp + (qye[q] - qye[q-1])*f.yp;
    const sfr dn = P.curv!=0 ? (qxn[q]*f.xp - qxn[q-nj]*f.xm) + (qyn[q]*f.yp - qyn[q-1]*f.ym)
                             : (qxn[q] - qxn[q-nj])*f.xp + (qyn[q] - qyn[q-1])*f.yp;
    const sfr cn = ax[q]*f.xp, cs = ax[q-nj]*f.xm, cw = ay[q]*f.yp, ce = ay[q-1]*f.ym;
    sfr r = -P.dt*(P.th*de + (1.0f - P.th)*dn);
    sfr re = 1.0f;

    //  REEF3D::SEASTATE, vortex force (A 751 2): the Stokes transport over the step (sflow_momentum_SI::si_rhs)
    r = (P.wvf & 2)!=0 ? r + P.dt*wvs[q] : r;
    //  REEF3D::HYDRO: rain and sources, on wet and dry cells
    r = P.hyd!=0 ? r + P.dt*sfl_hsrc(P,hsr,q) : r;

    //  x+
    if(i<P.nx-1)
    r += cn*sis_de(eta,el,q+nj,q);
    else
    {
        const int t = sis_type(edx,P.ny,1,j);
        r += cn*sis_ed(edx,P.ny,1,7,j);
        re += cn + ((t==1 || t==2) ? P.th*P.dt*sis_ed(edx,P.ny,1,2,j)*f.xp : 0.0f);
    }

    //  x-
    if(i>0)
    r += cs*sis_de(eta,el,q-nj,q);
    else
    {
        const int t = sis_type(edx,P.ny,0,j);
        r += cs*sis_ed(edx,P.ny,0,7,j);
        re += cs + ((t==1 || t==2) ? P.th*P.dt*sis_ed(edx,P.ny,0,2,j)*f.xm : 0.0f);
    }

    //  y+
    if(j<P.ny-1)
    r += cw*sis_de(eta,el,q+1,q);
    else
    {
        const int t = sis_type(edy,P.nx,1,i);
        r += cw*sis_ed(edy,P.nx,1,7,i);
        re += cw + ((t==1 || t==2) ? P.th*P.dt*sis_ed(edy,P.nx,1,2,i)*f.yp : 0.0f);
    }

    //  y-
    if(j>0)
    r += ce*sis_de(eta,el,q-1,q);
    else
    {
        const int t = sis_type(edy,P.nx,0,i);
        r += ce*sis_ed(edy,P.nx,0,7,i);
        re += ce + ((t==1 || t==2) ? P.th*P.dt*sis_ed(edy,P.nx,0,2,i)*f.ym : 0.0f);
    }

    res[q] = area*r;
    rr[q] = area*re;
    bd[q] = area*(re - 1.0f);
}

//  X 402 2/3: the rigid hull in the eta system (sflow_momentum_SI::ship_level; 6DOF_sflow_rigid.cpp).  Below a hull the
//  system is solved for the increment d of phi = eta + e, e = k (eta + d_h - z_hull) its pressure head (e^n is in sps).
//  Only the storage changes, eta^{n+1} - eta^n = d/(1 + k) + s, s = (e^n - k (eta^n + d_h - z_hull))/(1 + k):
//  hk: k, hs: s, both zero without a hull
SFL_INL void sis_hull(const sfl_par P, int j, int i, const device sfr *hk, const device sfr *hs, device sfr *res,
                      device sfr *rr, const device sfr *rdx, const device sfr *rdy)
{
    const int q = sfl_q(i,j,P.nj);
    const sfr area = 1.0f/(rdx[i+3]*rdy[j+3]);

    res[q] = res[q] - area*hs[q];
    rr[q] = rr[q] - area*hk[q]/(1.0f + hk[q]);
}

//  Hydraulic structures (A 238 1; sflow_device_struc.cpp), after the faces and the cells of t^n.  A face of the list
//  (sflow_structures::close_faces, ::friction): closed, without depth, friction and time level; it keeps the discharge of
//  the law for the advection.  The face of an open bridge: the pier loss on its friction factor
SFL_INL void sis_struc_f(const sfl_par P, int k, const device sfr *stf,
                         device sfr *hx, device sfr *hxo, device sfr *alx, device sfr *mfx, device sfr *qxn, device sfr *qx,
                         device sfr *qxo, device sfr *qxa,
                         device sfr *hy, device sfr *hyo, device sfr *aly, device sfr *mfy, device sfr *qyn, device sfr *qy,
                         device sfr *qyo, device sfr *qya)
{
    const int q = sfl_q(int(stf[5*k]),int(stf[5*k+1]),P.nj);
    const sfr ga = stf[5*k+4];

    if(stf[5*k+2]<0.5f)
    {
        if(stf[5*k+3]>0.5f)
        {
            hx[q] = 0.0f;
            hxo[q] = 0.0f;
            alx[q] = 1.0f;
            mfx[q] = 0.0f;
            qxn[q] = 0.0f;
            if(P.first!=0)
            {
                qx[q] = 0.0f;
                qxo[q] = 0.0f;
                qxa[q] = 0.0f;
            }
        }
        else
        alx[q] = 1.0f/(1.0f/alx[q] + ga);
    }
    else
    {
        if(stf[5*k+3]>0.5f)
        {
            hy[q] = 0.0f;
            hyo[q] = 0.0f;
            aly[q] = 1.0f;
            mfy[q] = 0.0f;
            qyn[q] = 0.0f;
            if(P.first!=0)
            {
                qy[q] = 0.0f;
                qyo[q] = 0.0f;
                qya[q] = 0.0f;
            }
        }
        else
        aly[q] = 1.0f/(1.0f/aly[q] + ga);
    }
}

//  ... the cells next to them: the pier loss of the open bridges, no fourth-order operators next to a closed face (ho_begin)
SFL_INL void sis_struc_c(const sfl_par P, int k, const device sfr *stc, device sfr *alc, device sfl_u8 *hoc)
{
    const int q = sfl_q(int(stc[4*k]),int(stc[4*k+1]),P.nj);

    if(stc[4*k+2]>0.0f)
    alc[q] = 1.0f/(1.0f/alc[q] + stc[4*k+2]);

    if(stc[4*k+3]>0.5f)
    hoc[q] = sfl_u8(0);
}

//  ... one-step predictor (advection_bcg): over a closed face the water keeps the velocity of the cell it comes from
SFL_INL void sis_struc_u(const sfl_par P, int k, const device sfr *stf, const device sfr *qxa, const device sfr *qya,
                         const device sfr *U, const device sfr *V, device sfr *fxu, device sfr *fxv, device sfr *fyu, device sfr *fyv)
{
    if(stf[5*k+3]>0.5f)
    {
        const int q = sfl_q(int(stf[5*k]),int(stf[5*k+1]),P.nj);

        if(stf[5*k+2]<0.5f)
        {
            const sfr t = qxa[q];
            const int qu = t>=0.0f ? q : q+P.nj;
            fxu[q] = t*U[qu];
            fxv[q] = t*V[qu];
        }
        else
        {
            const sfr t = qya[q];
            const int qu = t>=0.0f ? q : q+1;
            fyu[q] = t*U[qu];
            fyv[q] = t*V[qu];
        }
    }
}

//  ... after the level of the step: their discharges on the closed faces, for the advection of the next one
SFL_INL void sis_struc_q(const sfl_par P, int k, const device sfr *stf, const device sfr *stv, device sfr *qx, device sfr *qy)
{
    if(stf[5*k+3]>0.5f)
    {
        const int q = sfl_q(int(stf[5*k]),int(stf[5*k+1]),P.nj);

        if(stf[5*k+2]<0.5f)
        qx[q] = stv[k];
        else
        qy[q] = stv[k];
    }
}

//  The wetting and drying iteration of the eta system (A 229, Casulli 2009; si_eta2D::solve_wetdry).  A row
//  predicted dry has no wet area: pw = 0.  For the increment d of the level:
//      rr = a area + bd,   r = r1 + (1 - a) area (eta0 + depth) - A d
//  with r1, rr1 the row of the all-wet pattern (sis_rhs), a = 1 (wet) or P.a (dry: 0, or 1.0e-6 for a system that
//  is solved again with regular dry rows) and A the matrix of the pattern.  P.pass 0: the first solve of the step
//  (all wet, d = 0): the row of sis_rhs as it is, and the pattern starts all wet.  P.pass 2: the same with the
//  start value d of A 233 1 (sis_guess): r = r1 - A d.
SFL_INL void sis_wd_rows(const sfl_par P, int j, int i,
                         const device sfr *eta, const device sfr *el, const device sfr *dep,
                         const device sfr *r1, const device sfr *rr1, const device sfr *bd,
                         device sfr *pw, const device sfr *d,
                         const device sfr *ax, const device sfr *ay,
                         device sfr *r, device sfr *rr,
                         const device sfr *rdx, const device sfr *rdy, const device sfr *met)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);

    if(P.pass==0)
    {
        r[q] = r1[q];
        rr[q] = rr1[q];
        pw[q] = 1.0f;
    }
    else if(P.pass==2)
    {
        //  A 233 1: the first solve of the step from the start value d (sis_guess): all wet, r = r1 - A d
        const sfr dg = rr1[q] + ax[q] + ax[q-nj] + ay[q] + ay[q-1];
        const sfr ad = dg*d[q] - ax[q]*d[q+nj] - ax[q-nj]*d[q-nj] - ay[q]*d[q+1] - ay[q-1]*d[q-1];

        r[q] = r1[q] - ad;
        rr[q] = rr1[q];
        pw[q] = 1.0f;
    }
    else
    {
        const sfr area = P.curv!=0 ? met[7*q+6] : 1.0f/(rdx[i+3]*rdy[j+3]);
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

//  back to the pattern before sis_wd_update: when the wet/dry counts were queued with a solve that was found
//  unconverged at the wait (sflow_device::si_solve_wd), the solve goes on and the pattern is made again
SFL_INL void sis_wd_back(const sfl_par P, int j, int i, device sfr *pw, const device sfr *pw0)
{
    const int q = sfl_q(i,j,P.nj);
    pw[q] = pw0[q];
}

//  A 233 1 (sflow_momentum_SI::eta_guess): the start value of the eta solve, the increment of the last step scaled
//  with the ratio of the time steps P.r, eta^n + (dt/dt_old)(eta^n - eta^{n-1}), in the wet cells deeper than A 232;
//  zero elsewhere (P.r 0: zero everywhere).  d: the increment of the last step
SFL_INL void sis_guess(const sfl_par P, int j, int i, device sfr *d,
                       const device sfr *eta, const device sfr *el, const device sfr *dep, const device sfl_u8 *wet)
{
    const int q = sfl_q(i,j,P.nj);
    const sfr h = (eta[q] + dep[q]) + el[q];

    d[q] = (int(wet[q])==1 && h>P.a232) ? P.r*d[q] : 0.0f;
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
                       const device sfr *ed, const device sfr *qnh)
{
    const int nj = P.nj;
    const int i = gi-1;
    const int q = sfl_q(i,j,nj);
    const sfr tdt = P.th*P.dt;
    sfr v = 0.0f;

    if(i>=0 && i<P.nx-1)
    v = hx[q]>0.0f ? qxe[q] - ax[q]/tdt*(sis_de(eta,el,q+nj,q) + (d[q+nj] - d[q])) + (P.nh!=0 ? qnh[q] : 0.0f) : 0.0f;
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
                       const device sfr *ed, const device sfr *qnh)
{
    const int j = gj-1;
    const int q = sfl_q(i,j,P.nj);
    const sfr tdt = P.th*P.dt;
    sfr v = 0.0f;

    if(j>=0 && j<P.ny-1)
    v = hy[q]>0.0f ? qye[q] - ay[q]/tdt*(sis_de(eta,el,q+1,q) + (d[q+1] - d[q])) + (P.nh!=0 ? qnh[q] : 0.0f) : 0.0f;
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
                     const device sfr *rdx, const device sfr *rdy, const device sfr *met, const device sfr *wvs,
                     const device sfr *stq, const device sfr *hsr)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const sis_dv f = sis_divf(P,q,rdx[i+3],rdy[j+3],met);
    const sfr d1 = P.curv!=0 ? (qx[q]*f.xp - qx[q-nj]*f.xm) + (qy[q]*f.yp - qy[q-1]*f.ym)
                             : (qx[q] - qx[q-nj])*f.xp + (qy[q] - qy[q-1])*f.yp;
    const sfr d0 = P.curv!=0 ? (qxn[q]*f.xp - qxn[q-nj]*f.xm) + (qyn[q]*f.yp - qyn[q-1]*f.ym)
                             : (qxn[q] - qxn[q-nj])*f.xp + (qyn[q] - qyn[q-1])*f.yp;
    sfr inc = -P.dt*(P.th*d1 + (1.0f - P.th)*d0);
    inc = (P.wvf & 2)!=0 ? inc + P.dt*wvs[q] : inc;
    inc = P.hyd!=0 ? inc + P.dt*sfl_hsrc(P,hsr,q) : inc;
    //  the discharges of the hydraulic structures (A 238 1)
    inc = P.nst>0 ? inc + P.dt*stq[q] : inc;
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
                     device sfr *mh, device sfr *W, const device sfr *dpf, const device sfr *ed, int ne,
                     const device sfr *qnh, device sfr *dn, const device sfl_u8 *dwc, const device sfl_u8 *fl,
                     const device sfr *sps, const device sfr *thg)
{
    sfr dnh = 0.0f;

    const int w = int(wetn[q]);
    const sfr hg = wlh[q];
    const sfr tc = thg[q];      //  theta of the gravity term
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
        //  wall sides: the edge of the grid without an open edge, a solid, dry land (A 221 2)
        const int wlm = P.nwl!=0 ? 0 : inm==0 ? (sis_type(ed,ne,0,o)==0 ? 1 : 0) : (int(fl[qm])==0 ? 1 : sis_dwall(P,q,qm,1,dwc,wetn));
        const int wlp = P.nwl!=0 ? 0 : inp==0 ? (sis_type(ed,ne,1,o)==0 ? 1 : 0) : (int(fl[qp])==0 ? 1 : sis_dwall(P,q,qp,1,dwc,wetn));
        const sfr wx = (we + ww)>0.0f ? sfr(wlm + wlp) : 0.0f;
        const sfr ws = sfl_max(we + ww + wx,1.0f);
        const sfr fw = wx*fs[q];
        //  (REEF3D::HYDRO: water that falls over a bed step into the cell)
        const sfr he = mff[q]>0.5f ? hf[q]/hg : sis_fall(P,q,qp,qm,eta,el,dep,fl);
        const sfr hw = mff[qm]>0.5f ? hf[qm]/hg : sis_fall(P,q,qm,qp,eta,el,dep,fl);
        const sfr g1e = (inp==1 ? (sis_de(eta,el,qp,q) + (d[qp] - d[q]))/dpf[c+3]
                                : (sis_ed(ed,ne,1,7,o) - d[q])*sis_ed(ed,ne,1,8,o)) + c0[q];
        const sfr g1w = (inm==1 ? (sis_de(eta,el,q,qm) + (d[q] - d[qm]))/dpf[c+2]
                                : (d[q] - sis_ed(ed,ne,0,7,o))*sis_ed(ed,ne,0,8,o)) + c0[qm];
        const sfr gn = (ww*hw*g0[qm] + we*he*g0[q])/ws;
        sfr gn1 = (ww*hw*g1w + we*he*g1e)/ws;

        //  X 10 3: the face gradients of the level of the ship pressure, with weight 1 (cell_update)
        if(P.ship!=0)
        gn1 += (ww*hw*(inm==1 ? (sps[q] - sps[qm])/dpf[c+2] : 0.0f) + we*he*(inp==1 ? (sps[qp] - sps[q])/dpf[c+3] : 0.0f))/(ws*tc);

        mo = alc[q]*(mp[q] - gdt*hg*(tc*gn1 + (1.0f - tc)*gn) - P.dt*fw/ws);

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
                const sfr tf = 0.5f*(thg[k] + thg[k+st]);
                af[m] = hf[k]*(tf*((sis_de(eta,el,k+st,k) + (d[k+st] - d[k]))/dpf[c+m+1] + c0[k]) + (1.0f - tf)*g0[k]);
            }

            mo = alc[q]*(mp[q] - gdt*(9.0f*(af[1] + af[2]) - af[0] - af[3])/16.0f);
        }

        //  non-hydrostatic pressure (nh_cell): the mean of the face terms of the open faces; fourth order as gravity
        if(P.nh!=0)
        {
            const sfr wei = inp==1 ? we : 0.0f, wwi = inm==1 ? ww : 0.0f;

            dnh = h4==1 ? (9.0f*(qnh[qm] + qnh[q]) - qnh[qm-st] - qnh[qp])/16.0f
                        : (wwi*qnh[qm] + wei*qnh[q])/sfl_max(wei + wwi + sfr(wlm + wlp),1.0f);
            mo += dnh;
        }
    }

    if(P.nh!=0)
    dn[q] = dnh;

    const sfr h = sfl_wl(etan[q],eln[q],dep[q]);
    const sfr lim = sfl_froude_lim(P,q,st==1 ? o : c,st==1 ? c : o,h,wetn,fl);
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
                      device sfr *uh, device sfr *U, const device sfr *dpx, const device sfr *edx,
                      const device sfr *qxnh, device sfr *dnx, const device sfl_u8 *dwc, const device sfl_u8 *fl,
                      const device sfr *sps, const device sfr *thg)
{
    sis_mom(P,sfl_q(i,j,P.nj),P.nj,i,P.nx,j,P.hox,eta,el,d,dep,etan,eln,wetn,hoc,uhp,fsx,hx,mfx,gx0,cx0,wlh,alc,uh,U,dpx,edx,P.ny,qxnh,dnx,dwc,fl,sps,thg);
}

SFL_INL void sis_ymom(const sfl_par P, int j, int i,
                      const device sfr *eta, const device sfr *el, const device sfr *d, const device sfr *dep,
                      const device sfr *etan, const device sfr *eln, const device sfl_u8 *wetn, const device sfl_u8 *hoc,
                      const device sfr *vhp, const device sfr *fsy, const device sfr *hy, const device sfr *mfy,
                      const device sfr *gy0, const device sfr *cy0, const device sfr *wlh, const device sfr *alc,
                      device sfr *vh, device sfr *V, const device sfr *dpy, const device sfr *edy,
                      const device sfr *qynh, device sfr *dny, const device sfl_u8 *dwc, const device sfl_u8 *fl,
                      const device sfr *sps, const device sfr *thg)
{
    sis_mom(P,sfl_q(i,j,P.nj),1,j,P.ny,i,P.hoy,eta,el,d,dep,etan,eln,wetn,hoc,vhp,fsy,hy,mfy,gy0,cy0,wlh,alc,vh,V,dpy,edy,P.nx,qynh,dny,dwc,fl,sps,thg);
}

//  the non-hydrostatic increment of the momentum of a cell of the curvilinear grid (nh_cell): per index direction the
//  mean normal of the open faces inside the grid and of the wall faces, the mean of the normal discharges of the open
//  faces over both, the cell vector from the two (as the gravity term of sis_cmom); 0 in a cell dry at t^{n+1}
SFL_INL void nhs_cvec(const sfl_par P, int j, int i,
                      const device sfr *eta, const device sfr *el, const device sfr *d, const device sfr *dep,
                      const device sfl_u8 *wetn, const device sfr *hx, const device sfr *hy,
                      const device sfr *edx, const device sfr *edy, const device sfl_u8 *fl, const device sfr *met,
                      const device sfr *qxnh, const device sfr *qynh, device sfr *dnx, device sfr *dny)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const int w = int(wetn[q]);
    sfr nhx = 0.0f, nhy = 0.0f;

    if(w==1)
    {
        //  the faces: x+ (q), x- (q-nj), y+ (q), y- (q-1); open: the neighbour inside the grid, wet at t^{n+1}
        const int wb = sis_walls(P,i,j,edx,edy,fl);
        const int ins[4] = {i<P.nx-1 ? 1 : 0, i>0 ? 1 : 0, j<P.ny-1 ? 1 : 0, j>0 ? 1 : 0};
        const int qn[4] = {q+nj, q-nj, q+1, q-1};
        const int qf[4] = {q, q-nj, q, q-1};
        const sfr Hf[4] = {hx[q], hx[q-nj], hy[q], hy[q-1]};
        //  wall bits of sis_walls: 1 x-, 2 x+, 4 y-, 8 y+
        const int wbit[4] = {2, 1, 8, 4};
        int wn[4];

        for(int f=0; f<4; ++f)
        {
            const int c = qn[f];
            wn[f] = ins[f]==1 ? (((eta[c] + dep[c]) + el[c] + d[c])>P.a244 ? 1 : 0) : 0;
        }

        sfr hx_ = 0.0f, hy_ = 0.0f, hg_ = 0.0f, kx_ = 0.0f, ky_ = 0.0f, kg_ = 0.0f, ca = 0.0f, cb = 0.0f;

        for(int f=0; f<4; ++f)
        {
            const int x = f<2 ? 1 : 0;
            const int open = (ins[f]==1 && Hf[f]>0.0f && wn[f]==1) ? 1 : 0;
            const int wf = (wb & wbit[f])!=0 ? 1 : 0;

            if(open==0 && wf==0)
            continue;

            const int fq = qf[f];
            const int mo = x==1 ? 0 : 3;
            const sfr ln = met[7*fq+mo+2];
            const sfr nxf = ln>0.0f ? met[7*fq+mo]/ln : (x==1 ? 1.0f : 0.0f);
            const sfr nyf = ln>0.0f ? met[7*fq+mo+1]/ln : (x==1 ? 0.0f : 1.0f);
            const sfr qv = open==1 ? (x==1 ? qxnh[fq] : qynh[fq]) : 0.0f;

            if(x==1)
            {
                hx_ += nxf; hy_ += nyf; hg_ += qv; ca += sfr(open + wf);
            }
            else
            {
                kx_ += nxf; ky_ += nyf; kg_ += qv; cb += sfr(open + wf);
            }
        }

        const sfr l1 = sfl_sqrt(hx_*hx_ + hy_*hy_), l2 = sfl_sqrt(kx_*kx_ + ky_*ky_);
        const sfr a1 = hg_/sfl_max(ca,1.0f), b1 = kg_/sfl_max(cb,1.0f);
        hx_ = l1>0.0f ? hx_/l1 : 0.0f;
        hy_ = l1>0.0f ? hy_/l1 : 0.0f;
        kx_ = l2>0.0f ? kx_/l2 : 0.0f;
        ky_ = l2>0.0f ? ky_/l2 : 0.0f;

        const sfr dt2 = hx_*ky_ - hy_*kx_;

        if(l1>0.0f && l2>0.0f && sfl_abs(dt2)>1.0e-3f)
        {
            nhx = (a1*ky_ - hy_*b1)/dt2;
            nhy = (hx_*b1 - a1*kx_)/dt2;
        }
        else
        if(l1>0.0f)
        {
            nhx = a1*hx_;
            nhy = a1*hy_;
        }
        else
        if(l2>0.0f)
        {
            nhx = b1*kx_;
            nhy = b1*ky_;
        }
    }

    dnx[q] = nhx;
    dny[q] = nhy;
}

//  curvilinear grid (cell_update): the cell momentum at t^{n+1} from the gravity term of its open faces, per index
//  direction the mean unit normal and the mean normal gradient of its faces, the cell vector from the two (from one
//  direction only its component along that normal). A wall face counts with the gradient that keeps the discharge
//  through it zero, the sources normal to it over g H (only with an open face in that direction, else zero). The
//  Froude limiter on the magnitude (velcalc), the velocities with the depth of t^{n+1}.  dnx: the non-hydrostatic increment;
//  in the hydrostatic step theta of the gravity term (the Metal limit of 31 buffers)
SFL_INL void sis_cmom(const sfl_par P, int j, int i,
                      const device sfr *eta, const device sfr *el, const device sfr *d, const device sfr *dep,
                      const device sfr *etan, const device sfr *eln, const device sfl_u8 *wetn,
                      const device sfr *uhp, const device sfr *vhp, const device sfr *fsx, const device sfr *fsy,
                      const device sfr *hx, const device sfr *hy, const device sfr *mfx, const device sfr *mfy,
                      const device sfr *gx0, const device sfr *gy0, const device sfr *wlh, const device sfr *alc,
                      device sfr *uh, device sfr *vh, device sfr *U, device sfr *V,
                      const device sfr *edx, const device sfr *edy, const device sfl_u8 *fl,
                      const device sfr *met, const device sfr *cg, const device sfr *dnx, const device sfr *dny)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const int w = int(wetn[q]);
    const sfr hg = wlh[q];
    const sfr tc = P.nh!=0 ? P.th : dnx[q];     //  theta of the gravity term
    sfr mu = 0.0f, mv = 0.0f;

    if(w==1)
    {
        //  the faces: x+ (q), x- (q-nj), y+ (q), y- (q-1); the neighbour, inside the grid, wet at t^{n+1}
        const int wb = sis_walls(P,i,j,edx,edy,fl);
        const int ins[4] = {i<P.nx-1 ? 1 : 0, i>0 ? 1 : 0, j<P.ny-1 ? 1 : 0, j>0 ? 1 : 0};
        const int qn[4] = {q+nj, q-nj, q+1, q-1};
        const int qf[4] = {q, q-nj, q, q-1};
        int wn[4];

        for(int f=0; f<4; ++f)
        {
            const int c = qn[f];
            const device sfr *ed = f<2 ? edx : edy;
            wn[f] = ins[f]==1 ? (((eta[c] + dep[c]) + el[c] + d[c])>P.a244 ? 1 : 0)
                             : int(sis_ed(ed,f<2 ? P.ny : P.nx,(f==0 || f==2) ? 1 : 0,9,f<2 ? j : i));
        }

        const sfr H0 = hx[q], H1 = hx[q-nj], H2 = hy[q], H3 = hy[q-1];
        const sfr Hf[4] = {H0, H1, H2, H3};
        const int o1 = ((H0>0.0f && wn[0]==1) || (H1>0.0f && wn[1]==1)) ? 1 : 0;
        const int o2 = ((H2>0.0f && wn[2]==1) || (H3>0.0f && wn[3]==1)) ? 1 : 0;
        //  wall bits of sis_walls: 1 x-, 2 x+, 4 y-, 8 y+
        const int wbit[4] = {2, 1, 8, 4};
        sfr ax = 0.0f, ay = 0.0f, ag = 0.0f, bx = 0.0f, by = 0.0f, bg = 0.0f;
        int na = 0, nb = 0;

        for(int f=0; f<4; ++f)
        {
            const int x = f<2 ? 1 : 0;
            const int open = (Hf[f]>0.0f && wn[f]==1) ? 1 : 0;
            const int wf = (open==0 && (wb & wbit[f])!=0) ? 1 : 0;

            if(open==0 && wf==0)
            continue;

            const int fq = qf[f];
            const int mo = x==1 ? 0 : 3;
            const sfr ln = met[7*fq+mo+2];
            const sfr nxf = ln>0.0f ? met[7*fq+mo]/ln : (x==1 ? 1.0f : 0.0f);
            const sfr nyf = ln>0.0f ? met[7*fq+mo+1]/ln : (x==1 ? 0.0f : 1.0f);
            sfr G = 0.0f;

            if(wf==1)
            G = ((x==1 ? o1 : o2)==1 && hg>0.0f) ? (fsx[q]*nxf + fsy[q]*nyf)/(P.g*hg) : 0.0f;
            else
            {
                //  the face gradient of eta^{n+1} (the faces of the edges of the grid: open edges are refused here)
                const int lo = (f==0 || f==2) ? q : qn[f], hi = (f==0 || f==2) ? qn[f] : q;
                const sfr dn = cg[7*fq+(x==1 ? 0 : 1)];
                //  an open edge with a level: the level of the ghost cell (sis_ed 7, relative to eta^n of the cell) over
                //  the normal distance (sis_ed 8, 1/fdn of bc_setup)
                const device sfr *ed = x==1 ? edx : edy;
                const int ne = x==1 ? P.ny : P.nx, eo = x==1 ? j : i, es = (f==0 || f==2) ? 1 : 0;
                const sfr ge = (sis_ed(ed,ne,es,7,eo) - d[q])*sis_ed(ed,ne,es,8,eo);
                const sfr G1 = ins[f]==1 ? (sis_de(eta,el,hi,lo) + (d[hi] - d[lo]))/dn : (es==1 ? ge : -ge);
                const sfr G0 = x==1 ? gx0[fq] : gy0[fq];
                const sfr mf = x==1 ? mfx[fq] : mfy[fq];
                const sfr hr = mf>0.5f ? Hf[f]/hg : sis_fall(P,q,qn[f],2*q-qn[f],eta,el,dep,fl);
                G = hr*(tc*G1 + (1.0f - tc)*G0);
            }

            if(x==1)
            {
                ax += nxf; ay += nyf; ag += G; ++na;
            }
            else
            {
                bx += nxf; by += nyf; bg += G; ++nb;
            }
        }

        const sfr la = sfl_sqrt(ax*ax + ay*ay), lb = sfl_sqrt(bx*bx + by*by);
        ax = la>0.0f ? ax/la : 0.0f;
        ay = la>0.0f ? ay/la : 0.0f;
        ag = na>0 ? ag/sfr(na) : 0.0f;
        bx = lb>0.0f ? bx/lb : 0.0f;
        by = lb>0.0f ? by/lb : 0.0f;
        bg = nb>0 ? bg/sfr(nb) : 0.0f;

        sfr gx = 0.0f, gy = 0.0f;
        const sfr det = ax*by - ay*bx;

        if(na>0 && nb>0 && sfl_abs(det)>1.0e-3f)
        {
            gx = (ag*by - ay*bg)/det;
            gy = (ax*bg - ag*bx)/det;
        }
        else
        if(na>0)
        {
            gx = ag*ax;
            gy = ag*ay;
        }
        else
        if(nb>0)
        {
            gx = bg*bx;
            gy = bg*by;
        }

        const sfr gdt = P.dt*P.g;
        mu = alc[q]*(uhp[q] - gdt*hg*gx);
        mv = alc[q]*(vhp[q] - gdt*hg*gy);

        //  non-hydrostatic pressure (nh_cell): the cell vector of the face terms (nhs_cvec)
        if(P.nh!=0)
        {
            mu += dnx[q];
            mv += dny[q];
        }
    }

    //  Froude limiter on the magnitude (velcalc, curvilinear grid)
    const sfr h = sfl_wl(etan[q],eln[q],dep[q]);
    const sfr lim = sfl_froude_lim(P,q,i,j,h,wetn,fl);
    const sfr hv = h>P.a244 ? h : 1.0e20f;
    const sfr mag = sfl_sqrt(mu*mu + mv*mv);

    if(w==1 && mag>lim)
    {
        const sfr fac = lim/mag;
        mu *= fac;
        mv *= fac;
    }

    mu = w==1 ? mu : 0.0f;
    mv = w==1 ? mv : 0.0f;

    uh[q] = mu;
    vh[q] = mv;
    U[q] = mu/hv;
    V[q] = mv/hv;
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
                        const device sfr *rdx, const device sfr *rdy, device sfr *red, const device sfr *met)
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
        //  factor of the advective limit (sflow_timestep_SI::flowfac_cell): in fast flow its own limit (ffm; 0: none)
        const sfr fr = sfl_sqrt(u*u + v*v)/sfl_sqrt(P.g*sfl_max(h,1.0e-30f));
        const sfr wf = fr<=0.5f ? 0.0f : (fr>=1.0f ? 1.0f : (fr - 0.5f)/0.5f);
        const sfr fc = h>sfl_max(10.0f*P.a244,P.a232) ? P.ff + wf*(sfl_max(P.ff,P.ffm) - P.ff) : P.ff;
        sfr s = (u*rdx[i+3] + v*rdy[j+3])*fc;
        sfr dxi = sfl_max(rdx[i+3],rdy[j+3]);

        //  curvilinear grid (sflow_curv::sigma without the wave speed, the cell width from inv2)
        if(P.curv!=0)
        {
            const int m = 7*q, mw = 7*(q-P.nj), ms = 7*(q-1);
            const sfr s1x = 0.5f*(met[m]+met[mw]), s1y = 0.5f*(met[m+1]+met[mw+1]);
            const sfr s2x = 0.5f*(met[m+3]+met[ms+3]), s2y = 0.5f*(met[m+4]+met[ms+4]);
            const sfr l1 = sfl_sqrt(s1x*s1x + s1y*s1y), l2 = sfl_sqrt(s2x*s2x + s2y*s2y);
            const sfr ar = met[m+6];
            const sfr a1 = 0.5f*(met[m+2] + met[mw+2]), a2 = 0.5f*(met[m+5] + met[ms+5]);
            const sfr iv = (a1*a1 + a2*a2)/(ar*ar);
            sfr sc = 0.0f;
            sc += l1>0.0f ? (sfl_abs(U[q]*s1x + V[q]*s1y)/l1)*l1/ar : 0.0f;
            sc += l2>0.0f ? (sfl_abs(U[q]*s2x + V[q]*s2y)/l2)*l2/ar : 0.0f;
            s = sc*fc;
            dxi = 1.0f/sfl_sqrt(2.0f/sfl_max(iv,1.0e-20f));
        }

        //  wave limit: hydrostatic the gravity wave speed over dx; with the non-hydrostatic pressure (wave_cap) the phase
        //  speed of a wave of 10 cells in the dispersion of the model over its length
        const sfr hc = sfl_max(h,1.0e-6f);
        const sfr kh = P.kw*dxi*hc;
        const sfr c = P.nh==0 ? sfl_sqrt(P.g*hc)*dxi
                              : sfl_sqrt(P.g*hc*(1.0f + P.bdisp*kh*kh)/(1.0f + P.adisp*kh*kh/3.0f))*dxi/10.0f;
        const int w = int(wet[q]);
        const sfr t = eta[q] + U[q] + V[q];
        const int cpl = (ax[q]>0.0f || ax[q-P.nj]>0.0f || ay[q]>0.0f || ay[q-1]>0.0f) ? 1 : 0;

        sg = (w==1 && s>sg) ? s : sg;
        cp = (w==1 && c>cp) ? c : cp;
        hm = (w==1 && h>hm) ? h : hm;
        um = (w==1 && u>um) ? u : um;
        vm = (w==1 && v>vm) ? v : vm;
        bad = (t - t)==0.0f ? bad : bad + 1.0f;
        vol += P.curv!=0 ? h*met[7*q+6] : h/(rdx[i+3]*rdy[j+3]);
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

//  the coarse part of the V cycle of sflow_device::si_vcycle in one launch of one group of work items (sfl_launch::one):
//  from level l0 (P.lx, P.ly; lg 1) its P.nlv levels down and up, the half sweeps, restrictions and prolongations of
//  si_vcycle in its order, each a phase of the group (the work items wait for each other between the phases). The same
//  operations on the same cells as the launches they replace: the same numbers. Levels k of the launch: x, b, ax, ay,
//  dg of level l0 + k (unused ones: any arrays). Work item t of P.tg
SFL_INL void sil_cpart(const sfl_par P, int k, int t, int op, int col,
                       device sfr *xk, device sfr *bk, const device sfr *axk, const device sfr *ayk, const device sfr *dgk,
                       device sfr *xk1, device sfr *bk1)
{
    //  the geometry of level k (and k+1): the dimensions halve from those of level l0
    sfl_par Q = P;
    int lx = P.lx, ly = P.ly;
    for(int m=0; m<k; ++m) {lx = (lx+1)/2; ly = (ly+1)/2;}
    const int lx1 = (lx+1)/2, ly1 = (ly+1)/2;
    Q.lx = lx; Q.ly = ly; Q.lg = 1; Q.lj = ly + 2; Q.col = col;

    //  0 smooth0, 1 half sweep, 2 restriction to k+1, 3 prolongation from k+1
    if(op==0)
    for(int n=t; n<lx*ly; n+=P.tg) sil_smooth0(Q,n%ly,n/ly,xk,bk,dgk);

    if(op==1)
    {
        const int hx = (lx+1)/2;
        for(int n=t; n<hx*ly; n+=P.tg) sil_smooth(Q,n%ly,n/ly,xk,bk,axk,ayk,dgk);
    }

    if(op==2)
    {
        Q.lx = lx1; Q.ly = ly1; Q.lj = ly1 + 2; Q.j2 = ly + 2; Q.g2 = 1;
        for(int n=t; n<lx1*ly1; n+=P.tg) sil_resrest(Q,n%ly1,n/ly1,xk,bk,axk,ayk,dgk,bk1);
    }

    if(op==3)
    {
        Q.j2 = ly1 + 2; Q.g2 = 1;
        for(int n=t; n<lx*ly; n+=P.tg) sil_prolong(Q,n%ly,n/ly,xk1,xk);
    }
}

SFL_INL void sil_coarse(const sfl_par P, int t, int u,
                        device sfr *x0, device sfr *b0, const device sfr *ax0, const device sfr *ay0, const device sfr *dg0,
                        device sfr *x1, device sfr *b1, const device sfr *ax1, const device sfr *ay1, const device sfr *dg1,
                        device sfr *x2, device sfr *b2, const device sfr *ax2, const device sfr *ay2, const device sfr *dg2,
                        device sfr *x3, device sfr *b3, const device sfr *ax3, const device sfr *ay3, const device sfr *dg3)
{
    const int nl = P.nlv;
    const int nc = 4;

    //  down: smooth0 and the half sweep of colour 1, the restriction; the coarsest level: the sweeps of si_vcycle
    for(int k=0; k<nl; ++k)
    {
        device sfr *x = k==0 ? x0 : (k==1 ? x1 : (k==2 ? x2 : x3));
        device sfr *b = k==0 ? b0 : (k==1 ? b1 : (k==2 ? b2 : b3));
        const device sfr *ax = k==0 ? ax0 : (k==1 ? ax1 : (k==2 ? ax2 : ax3));
        const device sfr *ay = k==0 ? ay0 : (k==1 ? ay1 : (k==2 ? ay2 : ay3));
        const device sfr *dg = k==0 ? dg0 : (k==1 ? dg1 : (k==2 ? dg2 : dg3));
        device sfr *xn = k==0 ? x1 : (k==1 ? x2 : x3);
        device sfr *bn = k==0 ? b1 : (k==1 ? b2 : b3);

        sil_cpart(P,k,t,0,0,x,b,ax,ay,dg,xn,bn);
        SFL_BARRIER();
        sil_cpart(P,k,t,1,1,x,b,ax,ay,dg,xn,bn);
        SFL_BARRIER();

        if(k==nl-1)
        {
            for(int s=1; s<nc; ++s)
            {
                sil_cpart(P,k,t,1,0,x,b,ax,ay,dg,xn,bn);
                SFL_BARRIER();
                sil_cpart(P,k,t,1,1,x,b,ax,ay,dg,xn,bn);
                SFL_BARRIER();
            }
            for(int s=0; s<nc; ++s)
            {
                sil_cpart(P,k,t,1,1,x,b,ax,ay,dg,xn,bn);
                SFL_BARRIER();
                sil_cpart(P,k,t,1,0,x,b,ax,ay,dg,xn,bn);
                SFL_BARRIER();
            }
            break;
        }

        sil_cpart(P,k,t,2,0,x,b,ax,ay,dg,xn,bn);
        SFL_BARRIER();
    }

    //  up: the prolongation, the half sweeps of colours 1 and 0
    for(int k=nl-2; k>=0; --k)
    {
        device sfr *x = k==0 ? x0 : (k==1 ? x1 : x2);
        device sfr *b = k==0 ? b0 : (k==1 ? b1 : b2);
        const device sfr *ax = k==0 ? ax0 : (k==1 ? ax1 : ax2);
        const device sfr *ay = k==0 ? ay0 : (k==1 ? ay1 : ay2);
        const device sfr *dg = k==0 ? dg0 : (k==1 ? dg1 : dg2);
        device sfr *xn = k==0 ? x1 : (k==1 ? x2 : x3);
        device sfr *bn = k==0 ? b1 : (k==1 ? b2 : b3);

        sil_cpart(P,k,t,3,0,x,b,ax,ay,dg,xn,bn);
        SFL_BARRIER();
        sil_cpart(P,k,t,1,1,x,b,ax,ay,dg,xn,bn);
        SFL_BARRIER();
        sil_cpart(P,k,t,1,0,x,b,ax,ay,dg,xn,bn);
        SFL_BARRIER();
    }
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

//  compensated, so that the scalar has all the digits of its type: the 64 block sums of sil_sum2a
SFL_INL void sil_sum2(const sfl_par P, const device sfr *row, device sfr *sc)
{
    sfr s = 0.0f, c = 0.0f;

    for(int n=P.lx; n<P.lx+64; ++n)
    {
        const sfr y = row[n] - c;
        const sfr t = s + y;
        c = (t - s) - y;
        s = t;
    }

    sc[P.slot] = s;
}

//  sflow_device::si_sums in one launch of one group: sil_sum1, sil_sum2a, sil_sum2 as phases, the same numbers
SFL_INL void sil_sums(const sfl_par P, int t, int u, const device sfr *part, device sfr *row, device sfr *sc)
{
    for(int i=t; i<P.lx; i+=P.tg) sil_sum1(P,i,part,row);
    SFL_BARRIER();
    for(int b=t; b<64; b+=P.tg) sil_sum2a(P,b,row);
    SFL_BARRIER();
    if(t==0) sil_sum2(P,row,sc);
}

//  W 200 on the device: the drag coefficient of met_drag (W 207 laws 1-6; 7 without a sea state is 5)
SFL_INL sfr sis_mdrag(const sfl_par P, sfr U)
{
    //  the constants as quotients of integers: in double precision the values of the literals of met_drag (bit for bit),
    //  in single precision their nearest floats
    const sfr k1000 = sfr(1000.0f), k100 = sfr(100.0f);
    const sfr milli = sfr(1.0f)/k1000;
    const int law = P.mlaw;
    sfr Cd = 0.0f;
    if(law==1)
    Cd = (U<sfr(41.0f)) ? milli*(sfr(0.75f) + (sfr(67.0f)/k1000)*U) : milli*sfr(3.5f);
    if(law==2)
    Cd = (U<sfr(7.5f)) ? sfr(12875.0f)/sfr(10000000.0f) : milli*(sfr(8.0f)/sfr(10.0f) + (sfr(65.0f)/k1000)*U);
    if(law==3)
    Cd = milli*(sfr(63.0f)/k100 + (sfr(66.0f)/k1000)*U);
    if(law==4)
    {
        const sfr x = U/sfr(31.5f);
        Cd = milli*(sfr(55.0f)/k100 + (sfr(297.0f)/k100)*x - (sfr(149.0f)/k100)*x*x);
        Cd = Cd>0.0f ? Cd : 0.0f;
    }
    if(law==5 || law==7)
    {
        Cd = milli*(sfr(0.75f) + (sfr(67.0f)/k1000)*U);
        Cd = Cd<P.mcap ? Cd : P.mcap;
    }
    if(law==6)
    {
        const sfr x = U/sfr(31.5f);
        Cd = milli*(sfr(55.0f)/k100 + (sfr(297.0f)/k100)*x - (sfr(149.0f)/k100)*x*x);
        if(x>(sfr(297.0f)/k100)/(sfr(298.0f)/k100))
        Cd = Cd>P.mflo ? Cd : P.mflo;
    }
    return Cd;
}

//  ... bilinear in a record (met_file::space: nested linear interpolation, a uniform field bitwise)
SFL_INL sfr sis_mbil(const device sfr *f, int a, int ai, int aj, int aij, sfr wx, sfr wy)
{
    const sfr f0 = f[a] + wx*(f[ai] - f[a]);
    const sfr f1 = f[aj] + wx*(f[aij] - f[aj]);
    return f0 + wy*(f1 - f0);
}

//  ... u10, v10, pa of every cell of the grid (ghost cells included: the gradient takes them) from the two records
//  (met_file::at: linear in time), and the wind stress Tx, Ty (met_forcing::update) into fc
SFL_INL void sis_mcell(const sfl_par P, int jj, int ii, const device sfr *st, const device sfr *r0, const device sfr *r1,
                       device sfr *fc, device sfr *muv, const device sfr *wvf, const device sfr *z0c)
{
    const int q = ii*P.nj + jj;
    const device sfr *s = st + 6*q;
    if(s[0]<0.0f)
    return;

    const int a = int(s[0]), ai = int(s[1]), aj = int(s[2]), aij = int(s[3]);
    const sfr wx = s[4], wy = s[5];
    const int nw = P.mnw;

    sfr u = sis_mbil(r0,a,ai,aj,aij,wx,wy);
    sfr v = sis_mbil(r0+nw,a,ai,aj,aij,wx,wy);
    sfr pa = sis_mbil(r0+2*nw,a,ai,aj,aij,wx,wy);

    if(P.mtw>0.0f)
    {
        const sfr u1 = sis_mbil(r1,a,ai,aj,aij,wx,wy);
        const sfr v1 = sis_mbil(r1+nw,a,ai,aj,aij,wx,wy);
        const sfr p1 = sis_mbil(r1+2*nw,a,ai,aj,aij,wx,wy);
        u = u + P.mtw*(u1 - u);
        v = v + P.mtw*(v1 - v);
        pa = pa + P.mtw*(p1 - pa);
    }

    const sfr speed = sfl_sqrt(u*u + v*v);
    sfr Cd = sis_mdrag(P,speed);

    //  W 207 7: the drag over the sea state (met_forcing::update, met_drag_z0): the roughness of the waves, at least that of
    //  Charnock (W 229 1; the table of met_forcing over the wind speed, steps of 0.05 m/s); without waves law 5
    if((P.wvf & 4)!=0 && wvf[7*q+3]>=0.0f)
    {
        sfr z = wvf[7*q+3];
        if(P.mzf!=0)
        {
            const sfr x = speed*20.0f;
            const int n = x<2999.0f ? int(x) : 2999;
            const sfr w = sfl_min(x - sfr(n),1.0f);
            z = sfl_max(z,(1.0f - w)*z0c[n] + w*z0c[n+1]);
        }
        z = sfl_min(sfl_max(z,1.0e-7f),1.0f);
        const sfr c = (sfr(2.0f)/sfr(5.0f))/sfl_log(10.0f/z);
        Cd = sfl_min(c*c,P.mzc);
    }

    fc[5*q+1] = P.mra*Cd*speed*u;
    fc[5*q+2] = P.mra*Cd*speed*v;
    muv[3*q] = u;
    muv[3*q+1] = v;
    muv[3*q+2] = pa;
}

//  ... the kinematic air pressure gradient Gx, Gy of the cells of the grid (met_forcing::update: central differences,
//  lexer::geo_grad on a curvilinear grid)
SFL_INL void sis_mgrad(const sfl_par P, int j, int i, const device sfr *gg, const device sfr *muv, device sfr *fc)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const device sfr *g = gg + 5*q;
    const sfr pE = muv[3*(q+nj)+2], pW = muv[3*(q-nj)+2], pN = muv[3*(q+1)+2], pS = muv[3*(q-1)+2];
    sfr gx = 0.0f, gy = 0.0f;

    if(P.mcurv!=0)
    {
        const sfr fe = pE - pW, fn = pN - pS;
        const sfr det = g[4];
        if(sfl_abs(det)>0.0f)
        {
            gx = P.mrp*((fe*g[3] - g[1]*fn)/det);
            gy = P.mrp*((g[0]*fn - fe*g[2])/det);
        }
    }
    else
    {
        gx = P.mrp*(pE - pW)/g[0];
        gy = P.mrp*(pN - pS)/g[3];
    }

    fc[5*q+3] = gx;
    fc[5*q+4] = gy;
}

//  the maxima of the run (P 112, P 115; sflow_print_max::update) at the end of a step, the state as pull gives it to the
//  host: sc 24 the time, 25 the part of the step in the window, 26 1 at the start of the window, 27 P 114, 28 y_dir. A cell is wet
//  when its wet flag is set and its depth exceeds P 114; the flood duration in two numbers (d, dl)
SFL_INL void sis_max(const sfl_par P, int j, int i, const device sfr *eta, const device sfr *el, const device sfr *dep,
                     const device sfr *U, const device sfr *V, const device sfl_u8 *wet, const device sfl_u8 *fl,
                     const device sfr *sc, device sfr *me, device sfr *mte, device sfr *mh, device sfr *mu, device sfr *mtu,
                     device sfr *md, device sfr *mdl, device sfr *mf, device sfr *mc,
                     const device sfr *muv, device sfr *mw, device sfr *mpa)
{
    const int q = sfl_q(i,j,P.nj);
    if(fl[q]==0)
    return;

    const sfr unset = -1.0e30f;
    const sfr t = sc[24];
    const sfr wl = sfl_wl(eta[q],el[q],dep[q]);
    const int w = (wet[q]==1 && wl>sc[27]) ? 1 : 0;

    if(sc[26]>0.5f)
    {
        me[q] = unset;
        mte[q] = unset;
        mh[q] = 0.0f;
        mu[q] = 0.0f;
        mtu[q] = unset;
        md[q] = 0.0f;
        mdl[q] = 0.0f;
        mf[q] = unset;
        mc[q] = w==1 ? 2.0f : 1.0f;
        if(P.mev!=0)
        {
            mw[q] = 0.0f;
            mpa[q] = -unset;
        }
    }

    //  W 200 evaluated on the device: the largest wind and the lowest air pressure of every cell
    if(P.mev!=0)
    {
        const sfr ws = sfl_sqrt(muv[3*q]*muv[3*q] + muv[3*q+1]*muv[3*q+1]);
        mw[q] = sfl_max(mw[q],ws);
        mpa[q] = sfl_min(mpa[q],muv[3*q+2]);
    }

    if(w==0)
    return;

    const sfr e = eta[q] + el[q];
    const sfr u = sfl_sqrt(U[q]*U[q] + sc[28]*V[q]*V[q]);

    if(e>me[q])
    {
        me[q] = e;
        mte[q] = t;
    }

    mh[q] = sfl_max(mh[q],wl);

    if(u>mu[q] || mtu[q]<=0.5f*unset)
    {
        mu[q] = sfl_max(u,mu[q]);
        mtu[q] = t;
    }

    const sfr y = sc[25] - mdl[q];
    const sfr s = md[q] + y;
    mdl[q] = (s - md[q]) - y;
    md[q] = s;

    if(mc[q]<1.5f)
    {
        mc[q] = 3.0f;
        mf[q] = t;
    }
}

//  multi-block grids: the direction p = z + beta p on the rows of this grid only; the cells around it take p of the cells
//  they stand for from the host (sflow_device::mb_fill_pp), in the same command buffer
SFL_INL void sil_pupdm(const sfl_par P, int j, int i, const device sfr *sc, const device sfr *z, device sfr *p, const device sfl_u8 *m)
{
    const int q = sil_q(i,j,P.lj,P.lg);
    const sfr old = sc[P.slot];
    const sfr be = (P.col==0 && old>0.0f) ? sc[5-P.slot]/old : 0.0f;

    if(m[q]!=0)
    p[q] = z[q] + be*p[q];
}

//  multi-block grids, the eta system with the GPU alone (sflow_f::device_mb_si_solve): the copies between the grids as
//  launches of the grid that takes them, the scalars of the conjugate gradients summed over the grids on the device.
//  qd, qs: the cells of the copy list of the target grid and of the source grid, as numbers (exact up to 2^24 cells);
//  the entries P.lx .. P.lx + P.ly - 1 of the list, one work item each

//  sil_xcp: the arrays d0 .. d(P.col-1) take s0 .. of the source cells (the unused pairs are the first one again)
SFL_INL void sil_xcp(const sfl_par P, int j, int i, const device sfr *qd, const device sfr *qs,
                     device sfr *d0, const device sfr *s0, device sfr *d1, const device sfr *s1,
                     device sfr *d2, const device sfr *s2, device sfr *d3, const device sfr *s3,
                     device sfr *d4, const device sfr *s4, device sfr *d5, const device sfr *s5)
{
    if(j>=P.ly)
    return;

    const int a = int(qd[P.lx+j]), b = int(qs[P.lx+j]);

    d0[a] = s0[b];
    if(P.col>1) d1[a] = s1[b];
    if(P.col>2) d2[a] = s2[b];
    if(P.col>3) d3[a] = s3[b];
    if(P.col>4) d4[a] = s4[b];
    if(P.col>5) d5[a] = s5[b];
}

//  ... the byte arrays (the wet flags)
SFL_INL void sil_xcpb(const sfl_par P, int j, int i, const device sfr *qd, const device sfr *qs,
                      device sfl_u8 *d0, const device sfl_u8 *s0, device sfl_u8 *d1, const device sfl_u8 *s1)
{
    if(j>=P.ly)
    return;

    const int a = int(qd[P.lx+j]), b = int(qs[P.lx+j]);

    d0[a] = s0[b];
    if(P.col>1) d1[a] = s1[b];
}

//  sflow_device::mb_fill_pp: the cells of the list take p = z + beta p of the source cells, as the source grid's update
//  of p will set them (P.col 1: p = z); beta from the scalars of the source grid
SFL_INL void sil_xfpp(const sfl_par P, int j, int i, const device sfr *qd, const device sfr *qs,
                      device sfr *p, const device sfr *ps, const device sfr *zs, const device sfr *scs)
{
    if(j>=P.ly)
    return;

    const int a = int(qd[P.lx+j]), b = int(qs[P.lx+j]);
    const sfr old = scs[P.slot];
    const sfr be = (P.col==0 && old>0.0f) ? scs[5-P.slot]/old : 0.0f;

    p[a] = zs[b] + be*ps[b];
}

//  the scalar P.slot (and P.col >= 0) summed over the P.lx grids s0 .. (in their order, as the host sums them) into
//  every one of them; one work item
SFL_INL void sil_xsum(const sfl_par P, int j, int i, device sfr *s0, device sfr *s1, device sfr *s2, device sfr *s3,
                      device sfr *s4, device sfr *s5, device sfr *s6, device sfr *s7, device sfr *s8, device sfr *s9,
                      device sfr *s10, device sfr *s11, device sfr *s12, device sfr *s13, device sfr *s14, device sfr *s15)
{
    if(i!=0 || j!=0)
    return;

    for(int r=0; r<2; ++r)
    {
        const int k = r==0 ? P.slot : P.col;
        if(k<0)
        continue;

        const int n = P.lx;
        sfr t = 0.0f;
        t += s0[k];
        if(n>1) t += s1[k];
        if(n>2) t += s2[k];
        if(n>3) t += s3[k];
        if(n>4) t += s4[k];
        if(n>5) t += s5[k];
        if(n>6) t += s6[k];
        if(n>7) t += s7[k];
        if(n>8) t += s8[k];
        if(n>9) t += s9[k];
        if(n>10) t += s10[k];
        if(n>11) t += s11[k];
        if(n>12) t += s12[k];
        if(n>13) t += s13[k];
        if(n>14) t += s14[k];
        if(n>15) t += s15[k];

        s0[k] = t;
        if(n>1) s1[k] = t;
        if(n>2) s2[k] = t;
        if(n>3) s3[k] = t;
        if(n>4) s4[k] = t;
        if(n>5) s5[k] = t;
        if(n>6) s6[k] = t;
        if(n>7) s7[k] = t;
        if(n>8) s8[k] = t;
        if(n>9) s9[k] = t;
        if(n>10) s10[k] = t;
        if(n>11) s11[k] = t;
        if(n>12) s12[k] = t;
        if(n>13) s13[k] = t;
        if(n>14) s14[k] = t;
        if(n>15) s15[k] = t;
    }
}

//  sil_smooth0 (P.col 0) and the half sweep of colour 1 that follows it in one launch over all cells of the level: a cell of
//  colour 0 takes b/d, a cell of colour 1 the sweep with the values of its colour-0 neighbours inside the level computed as
//  sil_smooth0 sets them (the same numbers; the neighbours outside the level as they are)
SFL_INL sfr sil_s0v(const sfl_par P, int i, int j, const device sfr *x, const device sfr *b, const device sfr *dg)
{
    const int q = sil_q(i,j,P.lj,P.lg);
    if(i<0 || i>=P.lx || j<0 || j>=P.ly)
    return x[q];
    const int on = ((i + j)&1)==0 ? 1 : 0;
    const sfr d = dg[q];
    return (on==1 && d>0.0f) ? b[q]/d : 0.0f;
}

SFL_INL void sil_smooth01(const sfl_par P, int j, int i, device sfr *x, const device sfr *b, const device sfr *ax,
                          const device sfr *ay, const device sfr *dg)
{
    if(i>=P.lx || j>=P.ly)
    return;
    const int q = sil_q(i,j,P.lj,P.lg);
    const sfr d = dg[q];
    if(((i + j)&1)==0)
    {
        x[q] = d>0.0f ? b[q]/d : 0.0f;
        return;
    }
    const sfr s = b[q] + ax[q]*sil_s0v(P,i+1,j,x,b,dg) + ax[q-P.lj]*sil_s0v(P,i-1,j,x,b,dg)
                       + ay[q]*sil_s0v(P,i,j+1,x,b,dg) + ay[q-1]*sil_s0v(P,i,j-1,x,b,dg);
    x[q] = d>0.0f ? s/d : 0.0f;
}

//  multi-block grids with the GPU alone: sil_ap with the mask of the rows (sil_ap, then sil_mask, in one launch)
SFL_INL void sil_apm(const sfl_par P, int j, int i, const device sfr *p, const device sfr *ax, const device sfr *ay,
                     const device sfr *dg, device sfr *ap, const device sfl_u8 *m)
{
    const int q = sil_q(i,j,P.lj,P.lg);
    ap[q] = m[q]!=0 ? dg[q]*p[q] - ax[q]*p[q+P.lj] - ax[q-P.lj]*p[q-P.lj] - ay[q]*p[q+1] - ay[q-1]*p[q-1] : 0.0f;
}

//  ... the two sums of si_dots in one launch of one group (sil_sums twice, the same numbers): slot P.slot and slot 1
SFL_INL void sil_sums2(const sfl_par P, int t, int u, const device sfr *part, device sfr *row, const device sfr *part2,
                       device sfr *row2, device sfr *sc)
{
    for(int i=t; i<P.lx; i+=P.tg)
    {
        sil_sum1(P,i,part,row);
        sil_sum1(P,i,part2,row2);
    }
    SFL_BARRIER();
    for(int b=t; b<64; b+=P.tg)
    {
        sil_sum2a(P,b,row);
        sil_sum2a(P,b,row2);
    }
    SFL_BARRIER();
    if(t==0)
    {
        sil_sum2(P,row,sc);
        sfl_par Q = P;
        Q.slot = 1;
        sil_sum2(Q,row2,sc);
    }
}

//  multi-block grids: the cells that are no rows of this grid (around it, the ring) out of a vector of the eta system
SFL_INL void sil_mask(const sfl_par P, int j, int i, device sfr *v, const device sfl_u8 *m)
{
    const int q = sil_q(i,j,P.lj,P.lg);
    if(m[q]==0)
    v[q] = 0.0f;
}

SFL_INL void sil_xr(const sfl_par P, int j, int i, device sfr *sc,
                    const device sfr *p, const device sfr *ap, device sfr *x, device sfr *r)
{
    const int q = sil_q(i,j,P.lj,P.lg);
    const sfr pap = sc[0];

    //  the explicit step (P.ctol > 0): converged when r.r <= tol^2 r0.r0 (sc 1, sc 6); then x and r stay, the work
    //  item (0,0) counts the iterations that changed them (sc 8)
    const int done = (P.ctol>0.0f && sc[1]<=P.ctol*sc[6]) ? 1 : 0;
    const sfr al = (pap>0.0f && done==0) ? sc[P.slot]/pap : 0.0f;

    if(P.ctol>0.0f && done==0 && i==0 && j==0)
    sc[8] += 1.0f;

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

//  ------------------------------------------------------------------------------------------------------------
//  The non-hydrostatic pressure (A 220 2/3; sflow_momentum_SI_nh.cpp) of the step with the SSP-RK predictors:
//  the level and the pressure from one coupled system.  The unknowns of a cell are the increment d of the level
//  and P (the pressure over W 1); what the operator does with the level of t^n is in the constants, from
//  differences of the two numbers of the level, so that single precision is not spent on the level itself.
//
//    nhs_pre       W predictor (upwind with q^n, Adams-Bashforth 2), U^n and V^n, the non-hydrostatic cells
//    nhs_phi       bed acceleration, h^3 lap(eta^n), the coefficients of the cell (cc) and the constant of the
//                  constraint, U^{n-1}
//    nhs_xcoef, nhs_ycoef   the face form of the discharge of the step (5 numbers) and its constants
//    nhs_mat       the matrix of psi (eta eliminated in the cell) and the one of the A 220 3 term
//    nhs_rhs       right-hand side; P.pass 0: the start values
//    nhs_lap ... nhs_add    operator, preconditioner (multigrid for the matrix of psi, sweeps for the other one)
//                  and the vector kernels of FGMRES (validation/10_nh_ship of the Metal GPU work)
//    nhs_xqn, nhs_yqn       the non-hydrostatic part of q^{n+1}
//    nhs_cvec      curvilinear grid: the non-hydrostatic increment of the cell momentum (nh_cell), for sis_cmom
//    nhs_fin       W H of t^{n+1}, P of the hydrostatic cells
//
//  Curvilinear grid (G 50): the face form of nhs_coef along the face normal (fdn) times the face length, 3 and 4 of
//  cc 1/A (the rows the divergence with the face lengths over the area), 6-9 the orthogonal Laplacian L/(A dn)
//  (sflow_curv::lapcoef), the gradients of nhs_phi by the chain rule (sflow_curv::grad5); nhs_xqn and nhs_yqn per
//  face length.
//
//  cc, 18 numbers per cell: 0 in the grid, 1 non-hydrostatic, 2 free, 3 1/dx, 4 1/dy, 5 h^3, 6-9 the weights of
//  the Laplacian (i+1, i-1, j+1, j-1), 10 the factor of P in the constraint, 11-15 the slope stencil of d (cell,
//  i+1, i-1, j+1, j-1), 16 and 17 the psi coefficients of d and P.  Face form, 5 numbers per face: the factors of
//  d and P of the lower and the upper cell, the factor of the difference of the A 220 3 term.  Matrices: 5 per
//  cell (cell, i+1, i-1, j+1, j-1).

SFL_INL sfr nhs_wn(const sfl_par P, int q, int in, const device sfr *eta, const device sfr *el, const device sfr *dep,
                   const device sfr *wh)
{
    const sfr h = sfl_wl(eta[q],el[q],dep[q]);

    return (in==1 && h>P.a244) ? wh[q]/h : 0.0f;
}

SFL_INL void nhs_pre(const sfl_par P, int j, int i,
                     const device sfr *eta, const device sfr *el, const device sfr *dep, const device sfl_u8 *wet,
                     const device sfr *wh, device sfr *awo, device sfr *whp, const device sfr *qx, const device sfr *qy,
                     const device sfr *uh, const device sfr *vh, device sfr *nu, device sfr *nv,
                     device sfr *um1, device sfr *vm1, device sfr *act, const device sfr *rdx, const device sfr *rdy,
                     device sfr *pw, const device sfl_u8 *dwc, const device sfl_u8 *fl, const device sfr *met)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const int w = int(wet[q]);
    const sfr h = sfl_wl(eta[q],el[q],dep[q]);
    //  the neighbours of the fluid (not outside the grid, not a solid)
    const int ie = int(fl[q+nj]), iw = int(fl[q-nj]), jn = int(fl[q+1]), js = int(fl[q-1]);
    const sfr wc = nhs_wn(P,q,1,eta,el,dep,wh);
    const sfr we = nhs_wn(P,q+nj,ie,eta,el,dep,wh), ww = nhs_wn(P,q-nj,iw,eta,el,dep,wh);
    const sfr wn = nhs_wn(P,q+1,jn,eta,el,dep,wh), ws = nhs_wn(P,q-1,js,eta,el,dep,wh);
    const sfr qe = qx[q], qw = qx[q-nj], qn = qy[q], qs = qy[q-1];
    const sfr fe = qe>=0.0f ? qe*wc : qe*we;
    const sfr fw = qw>=0.0f ? qw*ww : qw*wc;
    const sfr fn = qn>=0.0f ? qn*wc : qn*wn;
    const sfr fs = qs>=0.0f ? qs*ws : qs*wc;
    //  (curvilinear grid: the fluxes over the face lengths and the area of the cell)
    const sis_dv dv = sis_divf(P,q,rdx[i+3],rdy[j+3],met);
    const sfr A = w==1 ? (P.curv!=0 ? (fe*dv.xp - fw*dv.xm) + (fn*dv.yp - fs*dv.ym) : (fe - fw)*rdx[i+3] + (fn - fs)*rdy[j+3]) : 0.0f;

    whp[q] = w==1 ? wh[q] - P.dt*(P.first!=0 ? A : (1.0f + 0.5f*P.r)*A - 0.5f*P.r*awo[q]) : 0.0f;
    awo[q] = A;

    const int ok = (w==1 && h>P.a244) ? 1 : 0;
    const sfr u = ok==1 ? uh[q]/h : 0.0f;
    const sfr v = ok==1 ? vh[q]/h : 0.0f;

    nu[q] = u;
    nv[q] = v;

    if(P.first!=0)
    {
        um1[q] = u;
        vm1[q] = v;
    }

    //  hydrostatic: dry and shallow cells and the cells next to a dry one (nh_active)
    const int dry = ((iw==1 && int(wet[q-nj])==0) || (ie==1 && int(wet[q+nj])==0)
                  || (js==1 && int(wet[q-1])==0) || (jn==1 && int(wet[q+1])==0)) ? 1 : 0;

    //  (A 221 2: a cell that keeps the dry land next to it as a wall stays non-hydrostatic)
    act[q] = (w==1 && h>10.0f*P.a244 && (dry==0 || int(dwc[q])==1)) ? 1.0f : 0.0f;

    //  the wet pattern of the mass rows: all wet first (A 229)
    pw[q] = 1.0f;
}

SFL_INL void nhs_phi(const sfl_par P, int j, int i,
                     const device sfr *eta, const device sfr *el, const device sfr *dep,
                     const device sfr *U, const device sfr *V, const device sfr *nu, const device sfr *nv, device sfr *um1, device sfr *vm1, const device sfr *act,
                     const device sfr *wlh, const device sfr *wlq, const device sfr *whp,
                     device sfr *phi, device sfr *lc0, device sfr *cc, device sfr *cst,
                     const device sfr *rdx, const device sfr *rdy, const device sfr *dpx, const device sfr *dpy,
                     const device sfl_u8 *wet, const device sfl_u8 *fl, const device sfr *met, const device sfr *cg,
                     const device sfr *sps)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const int a = act[q]>0.5f ? 1 : 0;
    //  the neighbours of the fluid (not outside the grid, not a solid)
    const int ie0 = int(fl[q+nj]), iw0 = int(fl[q-nj]), jn0 = int(fl[q+1]), js0 = int(fl[q-1]);
    const int dg0 = (int(fl[q+nj+1])==1 && int(fl[q+nj-1])==1 && int(fl[q-nj+1])==1 && int(fl[q-nj-1])==1) ? 1 : 0;
    //  A 221 2: a dry cell of the grid next to the cell is a wall (sflow_drywall::wall)
    const int we = (P.dw!=0 && ie0==1 && int(wet[q+nj])==0) ? 1 : 0, ww = (P.dw!=0 && iw0==1 && int(wet[q-nj])==0) ? 1 : 0;
    const int wn = (P.dw!=0 && jn0==1 && int(wet[q+1])==0) ? 1 : 0, ws = (P.dw!=0 && js0==1 && int(wet[q-1])==0) ? 1 : 0;
    const int ie = (ie0==1 && we==0) ? 1 : 0, iw = (iw0==1 && ww==0) ? 1 : 0, jn = (jn0==1 && wn==0) ? 1 : 0, js = (js0==1 && ws==0) ? 1 : 0;
    const sfr dxe = dpx[i+3], dxw = dpx[i+2], dyn = dpy[j+3], dys = dpy[j+2];
    const sfr rx = rdx[i+3], ry = rdy[j+3];
    const sfr dx = dxe + dxw, dy = dyn + dys;
    const sfr u = nu[q], v = nv[q];
    const sfr tdt = P.th*P.dt;
    const int bdv = (P.bdisp>0.0f && a==1) ? 1 : 0;
    const sfr hh = wlh[q];
    sfr ph = 0.0f, lc = 0.0f, cs = 0.0f, w2 = 0.0f;
    sfr z0 = 0.0f, z1 = 0.0f, z2 = 0.0f, z3 = 0.0f, z4 = 0.0f;

    //  curvilinear grid: the compact Laplacian with the orthogonal parts of the faces (sflow_curv::lapcoef), the
    //  divergence of the rows with the face lengths over the area (in the face form of nhs_coef: 1/A here)
    sfr lE = 0.0f, lW = 0.0f, lN = 0.0f, lS = 0.0f, ia = 0.0f;

    if(P.curv!=0)
    {
        const sfr ar = met[7*q+6];
        lE = met[7*q+2]/(ar*cg[7*q]);
        lW = met[7*(q-nj)+2]/(ar*cg[7*(q-nj)]);
        lN = met[7*q+5]/(ar*cg[7*q+1]);
        lS = met[7*(q-1)+5]/(ar*cg[7*(q-1)+1]);
        ia = 1.0f/ar;
    }

    if(bdv==1 && P.curv!=0)
    lc = hh*hh*hh*((ie==1 ? lE*sis_de(eta,el,q+nj,q) : 0.0f) - (iw==1 ? lW*sis_de(eta,el,q,q-nj) : 0.0f)
                 + (jn==1 ? lN*sis_de(eta,el,q+1,q) : 0.0f) - (js==1 ? lS*sis_de(eta,el,q,q-1) : 0.0f));
    else
    if(bdv==1)
    lc = hh*hh*hh*(((ie==1 ? sis_de(eta,el,q+nj,q)/dxe : 0.0f) - (iw==1 ? sis_de(eta,el,q,q-nj)/dxw : 0.0f))*rx
                 + ((jn==1 ? sis_de(eta,el,q+1,q)/dyn : 0.0f) - (js==1 ? sis_de(eta,el,q,q-1)/dys : 0.0f))*ry);

    //  X 10 3: the level of the term with the ship pressure, eta + sps (nh_predictor); the differences of the two levels
    //  are added before the Laplacian, which is zero under a ship at rest
    if(bdv==1 && P.ship!=0)
    {
        const sfr de = ie==1 ? sis_de(eta,el,q+nj,q) + (sps[q+nj] - sps[q]) : 0.0f;
        const sfr dw = iw==1 ? sis_de(eta,el,q,q-nj) + (sps[q] - sps[q-nj]) : 0.0f;
        const sfr dn = jn==1 ? sis_de(eta,el,q+1,q) + (sps[q+1] - sps[q]) : 0.0f;
        const sfr ds = js==1 ? sis_de(eta,el,q,q-1) + (sps[q] - sps[q-1]) : 0.0f;

        lc = P.curv!=0 ? hh*hh*hh*(lE*de - lW*dw + lN*dn - lS*ds)
                       : hh*hh*hh*((de/dxe - dw/dxw)*rx + (dn/dyn - ds/dys)*ry);
    }

    const sfr us = (1.0f + P.r)*u - P.r*um1[q];
    const sfr vs = (1.0f + P.r)*v - P.r*vm1[q];

    //  curvilinear grid (nh_predictor, nh_assemble): the gradients by the chain rule (sflow_curv::grad5), the second
    //  derivatives of the bed as the gradients of its gradient, neighbours outside the grid mirrored
    if(a==1 && P.curv!=0)
    {
        const sis_v2 gC = sis_dgrad(P,q,dep,fl,wet,cg);
        const sis_v2 gE = ie0==1 ? sis_dgrad(P,q+nj,dep,fl,wet,cg) : gC, gW = iw0==1 ? sis_dgrad(P,q-nj,dep,fl,wet,cg) : gC;
        const sis_v2 gN = jn0==1 ? sis_dgrad(P,q+1,dep,fl,wet,cg) : gC, gS = js0==1 ? sis_dgrad(P,q-1,dep,fl,wet,cg) : gC;
        const sis_v2 gxx = sis_g5(q,gE.x - gC.x,gW.x - gC.x,gN.x - gC.x,gS.x - gC.x,cg);
        const sis_v2 gyy = sis_g5(q,gE.y - gC.y,gW.y - gC.y,gN.y - gC.y,gS.y - gC.y,cg);
        const sfr dddxy = dg0==1 ? 0.5f*(gxx.y + gyy.x) : 0.0f;
        const sfr uE = ie0==1 ? nu[q+nj] : U[q+nj], uW = iw0==1 ? nu[q-nj] : U[q-nj];
        const sfr uN = jn0==1 ? nu[q+1] : U[q+1], uS = js0==1 ? nu[q-1] : U[q-1];
        const sfr vE = ie0==1 ? nv[q+nj] : V[q+nj], vW = iw0==1 ? nv[q-nj] : V[q-nj];
        const sfr vN = jn0==1 ? nv[q+1] : V[q+1], vS = js0==1 ? nv[q-1] : V[q-1];
        const sis_v2 gu = sis_g5(q,uE,uW,uN,uS,cg), gv = sis_g5(q,vE,vW,vN,vS,cg);
        const sfr dto = P.dt/P.r;
        const sfr dudt = (u - um1[q])/dto + u*gu.x + v*gu.y;
        const sfr dvdt = (v - vm1[q])/dto + u*gv.x + v*gv.y;

        ph = -dudt*gC.x - dvdt*gC.y - u*u*gxx.x - v*v*gyy.y - 2.0f*u*v*dddxy;

        //  the slope of the constraint, the gradient of 2 d - H (H = eta + d at t^n), a neighbour outside the grid
        //  the cell itself
        const sfr dC = dep[q];
        const sfr sE = ie0==1 ? (dep[q+nj] - dC) - sis_de(eta,el,q+nj,q) : 0.0f, sW = iw0==1 ? (dep[q-nj] - dC) - sis_de(eta,el,q-nj,q) : 0.0f;
        const sfr sN = jn0==1 ? (dep[q+1] - dC) - sis_de(eta,el,q+1,q) : 0.0f, sS = js0==1 ? (dep[q-1] - dC) - sis_de(eta,el,q-1,q) : 0.0f;
        const sis_v2 ns = sis_g5(q,sE,sW,sN,sS,cg);
        const sfr H = wlq[q];

        w2 = 2.0f*P.dt*P.cwn/H;
        cs = 2.0f*(whp[q] + P.dt*0.25f*H*ph)/H + ns.x*us + ns.y*vs;

        //  the slope of the change of the level over the step, implicit: -(U* d/dx + V* d/dy) d with the weights of
        //  the four neighbours in grad5
        const sfr xe = cg[7*q+2], ye = cg[7*q+3], xn = cg[7*q+4], yn = cg[7*q+5], det = cg[7*q+6];
        const sfr idt = sfl_abs(det)>0.0f ? 1.0f/det : 0.0f;
        const sfr cE = -(us*yn - vs*xn)*idt, cW = (us*yn - vs*xn)*idt;
        const sfr cN = -(-us*ye + vs*xe)*idt, cS = (-us*ye + vs*xe)*idt;

        z1 = ie0==1 ? cE : 0.0f;
        z2 = iw0==1 ? cW : 0.0f;
        z3 = jn0==1 ? cN : 0.0f;
        z4 = js0==1 ? cS : 0.0f;
        z0 = (ie0==1 ? 0.0f : cE) + (iw0==1 ? 0.0f : cW) + (jn0==1 ? 0.0f : cN) + (js0==1 ? 0.0f : cS);
    }
    else
    if(a==1)
    {
        const sfr dC = dep[q];
        const sfr dE = ie==1 ? dep[q+nj] : dC, dW = iw==1 ? dep[q-nj] : dC;
        const sfr dN = jn==1 ? dep[q+1] : dC, dS = js==1 ? dep[q-1] : dC;
        //  a neighbour outside the grid: its ghost cell as the last stage of the predictor left it (nh_predictor: b->U);
        //  dry land as a wall (A 221 2): the cell mirrored, the normal velocity reversed
        const sfr uE = ie==1 ? nu[q+nj] : (we==1 ? -u : U[q+nj]), uW = iw==1 ? nu[q-nj] : (ww==1 ? -u : U[q-nj]);
        const sfr uN = jn==1 ? nu[q+1] : (wn==1 ? u : U[q+1]), uS = js==1 ? nu[q-1] : (ws==1 ? u : U[q-1]);
        const sfr vE = ie==1 ? nv[q+nj] : (we==1 ? v : V[q+nj]), vW = iw==1 ? nv[q-nj] : (ww==1 ? v : V[q-nj]);
        const sfr vN = jn==1 ? nv[q+1] : (wn==1 ? -v : V[q+1]), vS = js==1 ? nv[q-1] : (ws==1 ? -v : V[q-1]);
        const int dwd = (P.dw!=0 && (int(wet[q+nj+1])==0 || int(wet[q+nj-1])==0 || int(wet[q-nj+1])==0 || int(wet[q-nj-1])==0)) ? 1 : 0;
        const sfr dto = P.dt/P.r;
        const sfr dddx = (dE - dW)/dx, dddy = (dN - dS)/dy;
        const sfr dddxx = ((dE - dC)/dxe - (dC - dW)/dxw)*rx;
        const sfr dddyy = ((dN - dC)/dyn - (dC - dS)/dys)*ry;
        const sfr dddxy = (ie0==1 && iw0==1 && jn0==1 && js0==1 && dg0==1 && dwd==0)
                        ? (dep[q+nj+1] - dep[q+nj-1] - dep[q-nj+1] + dep[q-nj-1])/(dx*dy) : 0.0f;
        const sfr dudt = (u - um1[q])/dto + u*(uE - uW)/dx + v*(uN - uS)/dy;
        const sfr dvdt = (v - vm1[q])/dto + u*(vE - vW)/dx + v*(vN - vS)/dy;

        ph = -dvdt*dddy - v*v*dddyy - 2.0f*u*v*dddxy;
        ph += -dudt*dddx - u*u*dddxx;

        //  slope of the constraint: U (2 d_x - H_x) + V (2 d_y - H_y), H = eta + d at t^n; a step of the bed steeper
        //  than 2 per cell mirrored as a wall (sflow_momentum_SI::nh_steep)
        const int se = (ie==1 && sfl_abs(dE - dC)<=2.0f*dxe) ? 1 : 0, sw = (iw==1 && sfl_abs(dW - dC)<=2.0f*dxw) ? 1 : 0;
        const int sn = (jn==1 && sfl_abs(dN - dC)<=2.0f*dyn) ? 1 : 0, ss = (js==1 && sfl_abs(dS - dC)<=2.0f*dys) ? 1 : 0;
        const int qe = se==1 ? q+nj : q, qw = sw==1 ? q-nj : q, qn = sn==1 ? q+1 : q, qs = ss==1 ? q-1 : q;
        const sfr nsx = (((se==1 ? dE : dC) - (sw==1 ? dW : dC)) - sis_de(eta,el,qe,qw))/dx;
        const sfr nsy = (((sn==1 ? dN : dC) - (ss==1 ? dS : dC)) - sis_de(eta,el,qn,qs))/dy;
        const sfr H = wlq[q];

        w2 = 2.0f*P.dt*P.cwn/H;
        cs = 2.0f*(whp[q] + P.dt*0.25f*H*ph)/H + nsx*us + nsy*vs;

        //  the slope of the change of the level over the step, implicit: -(U* d/dx + V* d/dy) d
        const sfr cE = -us/dx, cW = us/dx, cN = -vs/dy, cS = vs/dy;

        z1 = ie==1 ? cE : 0.0f;
        z2 = iw==1 ? cW : 0.0f;
        z3 = jn==1 ? cN : 0.0f;
        z4 = js==1 ? cS : 0.0f;
        z0 = (ie==1 ? 0.0f : cE) + (iw==1 ? 0.0f : cW) + (jn==1 ? 0.0f : cN) + (js==1 ? 0.0f : cS);
    }

    phi[q] = ph;
    lc0[q] = lc;
    cst[q] = cs;
    um1[q] = u;
    vm1[q] = v;

    cc[q] = 1.0f;
    cc[1*P.ncc + q] = sfr(a);
    cc[2*P.ncc + q] = 1.0f;
    cc[3*P.ncc + q] = P.curv!=0 ? ia : rx;
    cc[4*P.ncc + q] = P.curv!=0 ? ia : ry;
    cc[5*P.ncc + q] = bdv==1 ? hh*hh*hh : 0.0f;
    cc[6*P.ncc + q] = (bdv==1 && ie==1) ? (P.curv!=0 ? lE : rx/dxe) : 0.0f;
    cc[7*P.ncc + q] = (bdv==1 && iw==1) ? (P.curv!=0 ? lW : rx/dxw) : 0.0f;
    cc[8*P.ncc + q] = (bdv==1 && jn==1) ? (P.curv!=0 ? lN : ry/dyn) : 0.0f;
    cc[9*P.ncc + q] = (bdv==1 && js==1) ? (P.curv!=0 ? lS : ry/dys) : 0.0f;
    cc[10*P.ncc + q] = w2;
    cc[11*P.ncc + q] = z0;
    cc[12*P.ncc + q] = z1;
    cc[13*P.ncc + q] = z2;
    cc[14*P.ncc + q] = z3;
    cc[15*P.ncc + q] = z4;
    cc[16*P.ncc + q] = a==1 ? tdt*w2 : 1.0f;
    cc[17*P.ncc + q] = a==1 ? 1.0f : 0.0f;
}

//  one face between two cells of the grid, direction x (st = nj) or y (st = 1): q the lower cell
//  (curvilinear grid: dp the distance of the cell centres along the face normal (fdn), L the length of the face; the
//  face terms times L, the rows divide by the area of the cell)
SFL_INL void nhs_coef(const sfl_par P, int q, int st, sfr dp, sfr L, int ho, const device sfl_u8 *hoc,
                      const device sfr *p, const device sfr *po,
                      const device sfr *eta, const device sfr *el, const device sfr *dep,
                      const device sfr *hf, const device sfr *alf, const device sfr *af, const device sfr *qe,
                      const device sfr *wlh, const device sfr *wlq, const device sfr *phi, const device sfr *lc0,
                      const device sfr *act, device sfr *cf, device sfr *k1, device sfr *k2)
{
    const int qr = q + st;
    const int k = 5*q;
    const sfr tdt = P.th*P.dt;
    sfr fl = 0.0f, fr = 0.0f, pl = 0.0f, pr = 0.0f, cb = 0.0f, c1 = 0.0f, c2 = 0.0f;

    if(hf[q]>0.0f)
    {
        const sfr dd = dep[qr] - dep[q];
        const sfr HL = P.hq!=0 ? wlh[q] : wlq[q], HR = P.hq!=0 ? wlh[qr] : wlq[qr];
        const sfr s = P.dt*alf[q]/dp;
        //  a step of the bed steeper than 2 per cell: a wall for the pressure terms (sflow_momentum_SI::nh_steep)
        const int sf = sfl_abs(dd)>2.0f*dp ? 0 : 1;
        const sfr cR = sf==1 ? s*(HR - 0.75f*dd) : 0.0f, cL = sf==1 ? s*(HL + 0.75f*dd) : 0.0f;

        c1 = sf==1 ? s*0.125f*P.adisp*(HL*phi[q] + HR*phi[qr])*dd : 0.0f;

        if(sf==1 && P.bdisp>0.0f && act[q]>0.5f && act[qr]>0.5f)
        {
            const sfr sb = s*P.g*P.bdisp;

            cb = sb*P.th;
            c1 += sb*(lc0[qr] - lc0[q]);
        }

        //  fourth order (ho_phi_corr): the part -delta^2/12 of the pressure terms, explicit with P extrapolated; not
        //  with A 220 3
        const int qm = q - st, qp = qr + st;

        if(ho!=0 && P.bdisp<=0.0f && int(hoc[qm])==1 && int(hoc[q])==1 && int(hoc[qr])==1 && int(hoc[qp])==1
           && act[qm]>0.5f && act[q]>0.5f && act[qr]>0.5f && act[qp]>0.5f)
        {
            const sfr rr = P.first!=0 ? 0.0f : P.r;
            const sfr em = (1.0f + rr)*p[qm] - rr*po[qm], e0 = (1.0f + rr)*p[q] - rr*po[q];
            const sfr e1 = (1.0f + rr)*p[qr] - rr*po[qr], e2 = (1.0f + rr)*p[qp] - rr*po[qp];

            c1 += (cR*((e2 - e1) - (e1 - e0)) - cL*((e1 - e0) - (e0 - em)))/12.0f;
        }

        fl = af[q]/tdt;
        fr = -af[q]/tdt;
        pl = cL;
        pr = -cR;
        c2 = c1 + qe[q] - af[q]/tdt*sis_de(eta,el,qr,q);
    }

    cf[k] = L*fl;
    cf[k+1] = L*fr;
    cf[k+2] = L*pl;
    cf[k+3] = L*pr;
    cf[k+4] = L*cb;
    k1[q] = L*c1;
    k2[q] = L*c2;
}

//  the face of an edge: s = 1 at the lower edge (the cell inside is the upper one of the face)
SFL_INL void nhs_coef_e(const sfl_par P, int q, sfr s, sfr L, const device sfr *ed, int n, int side, int c,
                        const device sfr *hf, const device sfr *af, const device sfr *qe,
                        device sfr *cf, device sfr *k1, device sfr *k2)
{
    const int t = int(sis_ed(ed,n,side,0,c));
    const int k = 5*q;
    const sfr tdt = P.th*P.dt;
    sfr ci = 0.0f, c2 = qe[q];

    if(t==3 && hf[q]>0.0f)
    {
        ci = -s*af[q]/tdt;
        c2 += af[q]/tdt*s*sis_ed(ed,n,side,7,c);
    }

    if(t==1 || t==2)
    ci = -s*sis_ed(ed,n,side,2,c);

    cf[k] = s<0.0f ? L*ci : 0.0f;
    cf[k+1] = s>0.0f ? L*ci : 0.0f;
    cf[k+2] = 0.0f;
    cf[k+3] = 0.0f;
    cf[k+4] = 0.0f;
    k1[q] = 0.0f;
    k2[q] = L*c2;
}

SFL_INL void nhs_xcoef(const sfl_par P, int j, int gi,
                       const device sfr *eta, const device sfr *el, const device sfr *dep,
                       const device sfr *hx, const device sfr *alx, const device sfr *ax, const device sfr *qxe,
                       const device sfr *wlh, const device sfr *wlq, const device sfr *phi, const device sfr *lc0,
                       const device sfr *act, device sfr *cx, device sfr *k1, device sfr *k2,
                       const device sfr *dpx, const device sfr *ed, const device sfl_u8 *hoc,
                       const device sfr *p, const device sfr *po, const device sfr *met, const device sfr *cg)
{
    const int i = gi-1;
    const int q = sfl_q(i,j,P.nj);
    const sfr L = P.curv!=0 ? met[7*q+2] : 1.0f;

    if(i>=0 && i<P.nx-1)
    nhs_coef(P,q,P.nj,P.curv!=0 ? cg[7*q] : dpx[i+3],L,i>=1 && i<P.nx-2 ? P.hox : 0,hoc,p,po,eta,el,dep,hx,alx,ax,qxe,wlh,wlq,phi,lc0,act,cx,k1,k2);
    else
    nhs_coef_e(P,q,i<0 ? 1.0f : -1.0f,L,ed,P.ny,i<0 ? 0 : 1,j,hx,ax,qxe,cx,k1,k2);
}

SFL_INL void nhs_ycoef(const sfl_par P, int gj, int i,
                       const device sfr *eta, const device sfr *el, const device sfr *dep,
                       const device sfr *hy, const device sfr *aly, const device sfr *ay, const device sfr *qye,
                       const device sfr *wlh, const device sfr *wlq, const device sfr *phi, const device sfr *lc0,
                       const device sfr *act, device sfr *cy, device sfr *k1, device sfr *k2,
                       const device sfr *dpy, const device sfr *ed, const device sfl_u8 *hoc,
                       const device sfr *p, const device sfr *po, const device sfr *met, const device sfr *cg)
{
    const int j = gj-1;
    const int q = sfl_q(i,j,P.nj);
    const sfr L = P.curv!=0 ? met[7*q+5] : 1.0f;

    if(j>=0 && j<P.ny-1)
    nhs_coef(P,q,1,P.curv!=0 ? cg[7*q+1] : dpy[j+3],L,j>=1 && j<P.ny-2 ? P.hoy : 0,hoc,p,po,eta,el,dep,hy,aly,ay,qye,wlh,wlq,phi,lc0,act,cy,k1,k2);
    else
    nhs_coef_e(P,q,j<0 ? 1.0f : -1.0f,L,ed,P.nx,j<0 ? 0 : 1,i,hy,ay,qye,cy,k1,k2);
}

//  A 220 3: the ratio of the fourth-order term to the second-order one at a face between qa and qb
SFL_INL sfr nhs_rho(const sfl_par P, const device sfr *cf, int kf, const device sfr *cc, int qa, int qb)
{
    const sfr tdt = P.th*P.dt;
    const sfr aE = 0.5f*(cc[16*P.ncc + qa] + cc[16*P.ncc + qb]);
    const sfr K = cf[kf]*tdt*aE + tdt*0.5f*(cf[kf+2] - cf[kf+3]);
    const sfr h3 = 0.5f*(cc[5*P.ncc + qa] + cc[5*P.ncc + qb]);

    return (cf[kf+4]>0.0f && K>0.0f) ? tdt*cf[kf+4]*h3*aE/K : 0.0f;
}

SFL_INL void nhs_mat(const sfl_par P, int j, int i,
                     const device sfr *cc, const device sfr *cx, const device sfr *cy, const device sfr *pw,
                     device sfr *m5, device sfr *m2)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const int m = 5*q;
    const int ke = 5*q, kw = 5*(q-nj), kn = 5*q, ks = 5*(q-1);
    const sfr tdt = P.th*P.dt;
    const sfr tx = tdt*cc[3*P.ncc + q], ty = tdt*cc[4*P.ncc + q];
    const sfr ae = cc[16*P.ncc + q], ap = cc[17*P.ncc + q];

    m5[m] = pw[q]*ae + tx*(cx[ke]*ae + cx[ke+2]*ap) - tx*(cx[kw+1]*ae + cx[kw+3]*ap)
                     + ty*(cy[kn]*ae + cy[kn+2]*ap) - ty*(cy[ks+1]*ae + cy[ks+3]*ap);
    m5[m+1] = tx*(cx[ke+1]*cc[16*P.ncc + (q+nj)] + cx[ke+3]*cc[17*P.ncc + (q+nj)]);
    m5[m+2] = -tx*(cx[kw]*cc[16*P.ncc + (q-nj)] + cx[kw+2]*cc[17*P.ncc + (q-nj)]);
    m5[m+3] = ty*(cy[kn+1]*cc[16*P.ncc + (q+1)] + cy[kn+3]*cc[17*P.ncc + (q+1)]);
    m5[m+4] = -ty*(cy[ks]*cc[16*P.ncc + (q-1)] + cy[ks+2]*cc[17*P.ncc + (q-1)]);

    const sfr re = P.bdisp>0.0f ? nhs_rho(P,cx,ke,cc,q,q+nj)*cc[6*P.ncc + q] : 0.0f;
    const sfr rw = P.bdisp>0.0f ? nhs_rho(P,cx,kw,cc,q-nj,q)*cc[7*P.ncc + q] : 0.0f;
    const sfr rn = P.bdisp>0.0f ? nhs_rho(P,cy,kn,cc,q,q+1)*cc[8*P.ncc + q] : 0.0f;
    const sfr rs = P.bdisp>0.0f ? nhs_rho(P,cy,ks,cc,q-1,q)*cc[9*P.ncc + q] : 0.0f;

    m2[m] = 1.0f + re + rw + rn + rs;
    m2[m+1] = -re;
    m2[m+2] = -rw;
    m2[m+3] = -rn;
    m2[m+4] = -rs;
}

//  the depth of t^n that a cell which runs dry in this step (pw 0) loses: its level ends at the bed (nhs_slope)
SFL_INL sfr nhs_fall(int q, const device sfr *eta, const device sfr *el, const device sfr *dep, const device sfr *pw)
{
    return pw[q]>0.5f ? 0.0f : (eta[q] + dep[q]) + el[q];
}

SFL_INL void nhs_rhs(const sfl_par P, int j, int i,
                     const device sfr *eta, const device sfr *el, const device sfr *dep, const device sfr *pw,
                     const device sfr *r1, const device sfr *k1x, const device sfr *k1y,
                     const device sfr *k2x, const device sfr *k2y, const device sfr *cc, const device sfr *cst,
                     const device sfr *dl, device sfr *be, device sfr *bp, device sfr *d, device sfr *p, device sfr *po)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const sfr rx = cc[3*P.ncc + q], ry = cc[4*P.ncc + q];
    const sfr tdt = P.th*P.dt;
    const sfr wl0 = (eta[q] + dep[q]) + el[q];
    const int a = cc[1*P.ncc + q]>0.5f ? 1 : 0;

    //  r1 scaled with the cell area (sis_rhs): 1/A of the curvilinear grid in rx
    be[q] = (P.curv!=0 ? r1[q]*rx : r1[q]*rx*ry) + (1.0f - pw[q])*wl0 - tdt*((k1x[q] - k1x[q-nj])*rx + (k1y[q] - k1y[q-1])*ry);
    bp[q] = a==1 ? -(((k2x[q] - k2x[q-nj])*rx + (k2y[q] - k2y[q-1])*ry) + cst[q]) : 0.0f;

    //  the cells that run dry: from the level of t^n to the bed (nhs_slope)
    if(a==1)
    bp[q] += cc[11*P.ncc + q]*nhs_fall(q,eta,el,dep,pw) + cc[12*P.ncc + q]*nhs_fall(q+nj,eta,el,dep,pw)
           + cc[13*P.ncc + q]*nhs_fall(q-nj,eta,el,dep,pw) + cc[14*P.ncc + q]*nhs_fall(q+1,eta,el,dep,pw)
           + cc[15*P.ncc + q]*nhs_fall(q-1,eta,el,dep,pw);

    if(P.pass==0)
    {
        const sfr p0 = p[q];

        d[q] = P.first!=0 ? 0.0f : P.r*dl[q];
        p[q] = a==1 ? (P.first!=0 ? p0 : (1.0f + P.r)*p0 - P.r*po[q]) : 0.0f;
        po[q] = p0;
    }
}

SFL_INL void nhs_lap(const sfl_par P, int j, int i, const device sfr *e, const device sfr *cc, device sfr *lp)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);

    lp[q] = cc[5*P.ncc + q]*(cc[6*P.ncc + q]*(e[q+nj] - e[q]) - cc[7*P.ncc + q]*(e[q] - e[q-nj]) + cc[8*P.ncc + q]*(e[q+1] - e[q]) - cc[9*P.ncc + q]*(e[q] - e[q-1]));
}

SFL_INL void nhs_xface(const sfl_par P, int j, int gi, const device sfr *e, const device sfr *p, const device sfr *lp,
                       const device sfr *cx, device sfr *fx)
{
    const int nj = P.nj;
    const int q = sfl_q(gi-1,j,nj);
    const int k = 5*q;
    sfr v = cx[k]*e[q] + cx[k+1]*e[q+nj] + cx[k+2]*p[q] + cx[k+3]*p[q+nj];

    if(P.lap!=0)
    v += cx[k+4]*(lp[q+nj] - lp[q]);

    fx[q] = v;
}

SFL_INL void nhs_yface(const sfl_par P, int gj, int i, const device sfr *e, const device sfr *p, const device sfr *lp,
                       const device sfr *cy, device sfr *fy)
{
    const int q = sfl_q(i,gj-1,P.nj);
    const int k = 5*q;
    sfr v = cy[k]*e[q] + cy[k+1]*e[q+1] + cy[k+2]*p[q] + cy[k+3]*p[q+1];

    if(P.lap!=0)
    v += cy[k+4]*(lp[q+1] - lp[q]);

    fy[q] = v;
}

//  the slope of the change of the level in the constraint; a cell that runs dry in this step (pw 0) has the level of its
//  bed (the constant in nhs_rhs), its e is the multiplier of its volume (sflow_momentum_SI::nh_solve)
SFL_INL sfr nhs_slope(const sfl_par P, int q, const device sfr *e, const device sfr *cc, const device sfr *pw)
{
    const int nj = P.nj;

    return cc[11*P.ncc + q]*(pw[q]>0.5f ? e[q] : 0.0f) + cc[12*P.ncc + q]*(pw[q+nj]>0.5f ? e[q+nj] : 0.0f)
         + cc[13*P.ncc + q]*(pw[q-nj]>0.5f ? e[q-nj] : 0.0f) + cc[14*P.ncc + q]*(pw[q+1]>0.5f ? e[q+1] : 0.0f)
         + cc[15*P.ncc + q]*(pw[q-1]>0.5f ? e[q-1] : 0.0f);
}

//  the face terms of nhs_xface, nhs_yface for the fused kernels below (the same expressions)
SFL_INL sfr nhs_fxv(const sfl_par P, int q, int st, const device sfr *e, const device sfr *p, const device sfr *lp,
                    const device sfr *cf)
{
    const int k = 5*q;
    sfr v = cf[k]*e[q] + cf[k+1]*e[q+st] + cf[k+2]*p[q] + cf[k+3]*p[q+st];

    if(P.lap!=0)
    v += cf[k+4]*(lp[q+st] - lp[q]);

    return v;
}

//  y = A x as nhs_xface, nhs_yface and nhs_rows in one pass (the faces of the cell computed where they are needed)
SFL_INL void nhs_rows_f(const sfl_par P, int j, int i, const device sfr *e, const device sfr *p, const device sfr *lp,
                        const device sfr *cx, const device sfr *cy, const device sfr *cc, const device sfr *pw,
                        device sfr *ye, device sfr *yp)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const sfr fxe = nhs_fxv(P,q,nj,e,p,lp,cx), fxw = nhs_fxv(P,q-nj,nj,e,p,lp,cx);
    const sfr fyn = nhs_fxv(P,q,1,e,p,lp,cy), fys = nhs_fxv(P,q-1,1,e,p,lp,cy);
    const sfr dv = (fxe - fxw)*cc[3*P.ncc + q] + (fyn - fys)*cc[4*P.ncc + q];
    const sfr con = dv + cc[10*P.ncc + q]*p[q] + nhs_slope(P,q,e,cc,pw);

    ye[q] = pw[q]*e[q] + P.th*P.dt*dv;
    yp[q] = cc[1*P.ncc + q]<0.5f ? p[q] : con;
}

//  the local part of nhs_pre_b of cell k, 0 outside the grid (where nhs_pre_b does not write)
SFL_INL sfr nhs_ce(const sfl_par P, int k, int in, const device sfr *ve, const device sfr *vp, const device sfr *cc)
{
    return in==1 ? (cc[1*P.ncc + k]>0.5f ? ve[k] - P.th*P.dt*vp[k] : 0.0f) : 0.0f;
}

SFL_INL sfr nhs_cp(const sfl_par P, int k, int in, const device sfr *vp, const device sfr *cc)
{
    return in==1 ? (cc[1*P.ncc + k]>0.5f ? 0.0f : vp[k]) : 0.0f;
}

//  nhs_pre_b, nhs_xface, nhs_yface (without the A 220 3 term) and nhs_pre_r in one pass
SFL_INL void nhs_pre_br(const sfl_par P, int j, int i, const device sfr *ve, const device sfr *vp, const device sfr *cc,
                        const device sfr *cx, const device sfr *cy, device sfr *r)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const int ie = i<P.nx-1 ? 1 : 0, iw = i>0 ? 1 : 0, jn = j<P.ny-1 ? 1 : 0, js = j>0 ? 1 : 0;
    const sfr ec = nhs_ce(P,q,1,ve,vp,cc), pc = nhs_cp(P,q,1,vp,cc);
    const sfr ee = nhs_ce(P,q+nj,ie,ve,vp,cc), pe = nhs_cp(P,q+nj,ie,vp,cc);
    const sfr ew = nhs_ce(P,q-nj,iw,ve,vp,cc), pw_ = nhs_cp(P,q-nj,iw,vp,cc);
    const sfr en = nhs_ce(P,q+1,jn,ve,vp,cc), pn = nhs_cp(P,q+1,jn,vp,cc);
    const sfr es = nhs_ce(P,q-1,js,ve,vp,cc), ps = nhs_cp(P,q-1,js,vp,cc);

    const int ke = 5*q, kw = 5*(q-nj), kn = 5*q, ks = 5*(q-1);
    const sfr fxe = cx[ke]*ec + cx[ke+1]*ee + cx[ke+2]*pc + cx[ke+3]*pe;
    const sfr fxw = cx[kw]*ew + cx[kw+1]*ec + cx[kw+2]*pw_ + cx[kw+3]*pc;
    const sfr fyn = cy[kn]*ec + cy[kn+1]*en + cy[kn+2]*pc + cy[kn+3]*pn;
    const sfr fys = cy[ks]*es + cy[ks+1]*ec + cy[ks+2]*ps + cy[ks+3]*pc;
    const sfr dv = (fxe - fxw)*cc[3*P.ncc + q] + (fyn - fys)*cc[4*P.ncc + q];

    r[q] = ve[q] - (ec + P.th*P.dt*dv);
}

//  nhs_pre_z with the local part of nhs_pre_b again
SFL_INL void nhs_pre_zb(const sfl_par P, int j, int i, const device sfr *ve, const device sfr *vp, const device sfr *z,
                        const device sfr *cc, device sfr *ze, device sfr *zp)
{
    const int q = sfl_q(i,j,P.nj);
    const sfr ce = nhs_ce(P,q,1,ve,vp,cc), cp = nhs_cp(P,q,1,vp,cc);

    ze[q] = ce + cc[16*P.ncc + q]*z[q];
    zp[q] = cp + cc[17*P.ncc + q]*z[q];
}

SFL_INL void nhs_rows(const sfl_par P, int j, int i, const device sfr *e, const device sfr *p,
                      const device sfr *fx, const device sfr *fy, const device sfr *cc, const device sfr *pw,
                      device sfr *ye, device sfr *yp)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const sfr dv = (fx[q] - fx[q-nj])*cc[3*P.ncc + q] + (fy[q] - fy[q-1])*cc[4*P.ncc + q];
    const sfr con = dv + cc[10*P.ncc + q]*p[q] + nhs_slope(P,q,e,cc,pw);

    ye[q] = pw[q]*e[q] + P.th*P.dt*dv;
    yp[q] = cc[1*P.ncc + q]<0.5f ? p[q] : con;
}

SFL_INL void nhs_res(const sfl_par P, int j, int i, const device sfr *be, const device sfr *bp,
                     const device sfr *ye, const device sfr *yp, device sfr *ve, device sfr *vp)
{
    const int q = sfl_q(i,j,P.nj);

    ve[q] = be[q] - ye[q];
    vp[q] = bp[q] - yp[q];
}

//  preconditioner: the local part of a vector (eta eliminated in the cell)
SFL_INL void nhs_pre_b(const sfl_par P, int j, int i, const device sfr *ve, const device sfr *vp, const device sfr *cc,
                       device sfr *ce, device sfr *cp)
{
    const int q = sfl_q(i,j,P.nj);
    const int a = cc[1*P.ncc + q]>0.5f ? 1 : 0;

    ce[q] = a==1 ? ve[q] - P.th*P.dt*vp[q] : 0.0f;
    cp[q] = a==0 ? vp[q] : 0.0f;
}

SFL_INL void nhs_pre_r(const sfl_par P, int j, int i, const device sfr *ve, const device sfr *ce,
                       const device sfr *fx, const device sfr *fy, const device sfr *cc, device sfr *r)
{
    const int nj = P.nj;
    const int q = sfl_q(i,j,nj);
    const sfr dv = (fx[q] - fx[q-nj])*cc[3*P.ncc + q] + (fy[q] - fy[q-1])*cc[4*P.ncc + q];

    r[q] = ve[q] - (ce[q] + P.th*P.dt*dv);
}

//  half a red-black sweep of a 5-point matrix on the level of the launch; P.col + 2: the first one, from zero
SFL_INL void nhs_smooth(const sfl_par P, int j, int gi, device sfr *x, const device sfr *b, const device sfr *m)
{
    const int nj = P.lj;
    const int i = 2*gi + ((j + P.col)&1);

    if(i<P.lx)
    {
        const int q = sil_q(i,j,nj,P.lg);
        const int k = 5*q;
        const sfr d = m[k];
        const sfr s = (P.col&2)!=0 ? b[q] : b[q] - m[k+1]*x[q+nj] - m[k+2]*x[q-nj] - m[k+3]*x[q+1] - m[k+4]*x[q-1];

        x[q] = d!=0.0f ? s/d : 0.0f;
    }
}

//  the matrix of a level by colour for the smoother (nhs_smooth_p): coefficient k of cell (i,j) of colour c = (i+j)&1
//  at ((2k + c) lx + i) ljh + j/2, ljh = (ly+1)/2; a half sweep reads only the coefficients of its colour
SFL_INL void nhs_pack(const sfl_par P, int j, int i, const device sfr *m, device sfr *mp)
{
    const int q = sil_q(i,j,P.lj,P.lg);
    const int c = (i + j)&1;
    const int ljh = (P.ly + 1)/2;

    for(int k=0; k<5; ++k)
    mp[((2*k + c)*P.lx + i)*ljh + j/2] = m[5*q + k];
}

//  nhs_smooth with the matrix by colour: work item (t, i) the cell j = 2t + ((i + c)&1) of row i, c the colour of the
//  half sweep (the same update)
SFL_INL void nhs_smooth_p(const sfl_par P, int t, int i, device sfr *x, const device sfr *b, const device sfr *mp)
{
    const int nj = P.lj;
    const int c = P.col&1;
    const int j = 2*t + ((i + c)&1);

    if(j<P.ly)
    {
        const int q = sil_q(i,j,nj,P.lg);
        const int ljh = (P.ly + 1)/2;
        const int pl = P.lx*ljh;
        const int k = (c*P.lx + i)*ljh + t;
        const sfr d = mp[k];
        const sfr s = (P.col&2)!=0 ? b[q] : b[q] - mp[k+2*pl]*x[q+nj] - mp[k+4*pl]*x[q-nj] - mp[k+6*pl]*x[q+1] - mp[k+8*pl]*x[q-1];

        x[q] = d!=0.0f ? s/d : 0.0f;
    }
}

//  the row sum of a fine row with couplings; a negative one counts as zero (rows of psi where a hydrostatic cell
//  meets a non-hydrostatic one are not diagonally dominant, and a coarse row that inherits that lets the sweeps
//  grow the round-off of single precision)
SFL_INL sfr nhs_rowsum(int q, const device sfr *m)
{
    const int k = 5*q;
    const int on = (m[k+1]!=0.0f || m[k+2]!=0.0f || m[k+3]!=0.0f || m[k+4]!=0.0f) ? 1 : 0;
    const sfr r = m[k] + m[k+1] + m[k+2] + m[k+3] + m[k+4];

    return (on==1 && r>0.0f) ? r : 0.0f;
}

//  coarse row: 2 x 2 cells to one, couplings half the sum of the two fine ones across the coarse face
SFL_INL void nhs_coarsen(const sfl_par P, int j, int i, const device sfr *mf, device sfr *mc)
{
    const int nf = P.j2;
    const int q00 = sil_q(2*i,2*j,nf,P.g2), q10 = q00 + nf, q01 = q00 + 1, q11 = q10 + 1;
    const int k = 5*sil_q(i,j,P.lj,P.lg);
    const sfr cn = 0.5f*(mf[5*q10+1] + mf[5*q11+1]);
    const sfr cs = 0.5f*(mf[5*q00+2] + mf[5*q01+2]);
    const sfr cw = 0.5f*(mf[5*q01+3] + mf[5*q11+3]);
    const sfr ce = 0.5f*(mf[5*q00+4] + mf[5*q10+4]);
    const sfr r = nhs_rowsum(q00,mf) + nhs_rowsum(q10,mf) + nhs_rowsum(q01,mf) + nhs_rowsum(q11,mf);

    mc[k] = r - (cn + cs + cw + ce);
    mc[k+1] = cn;
    mc[k+2] = cs;
    mc[k+3] = cw;
    mc[k+4] = ce;
}

SFL_INL sfr nhs_res1(int q, int nj, const device sfr *x, const device sfr *b, const device sfr *m)
{
    const int k = 5*q;

    return b[q] - (m[k]*x[q] + m[k+1]*x[q+nj] + m[k+2]*x[q-nj] + m[k+3]*x[q+1] + m[k+4]*x[q-1]);
}

//  the residuals of the fine cells of a coarse cell, summed (the half sweep of colour 1 came last: its cells have
//  none); a fine cell outside the level has a zero row and no right-hand side
SFL_INL void nhs_resrest(const sfl_par P, int j, int i, const device sfr *x, const device sfr *b, const device sfr *m,
                         device sfr *bc)
{
    const int nf = P.j2;
    const int q00 = sil_q(2*i,2*j,nf,P.g2);

    bc[sil_q(i,j,P.lj,P.lg)] = nhs_res1(q00,nf,x,b,m) + nhs_res1(q00+nf+1,nf,x,b,m);
}

SFL_INL void nhs_prolong(const sfl_par P, int j, int i, const device sfr *xc, device sfr *x)
{
    x[sil_q(i,j,P.lj,P.lg)] += xc[sil_q(i/2,j/2,P.j2,P.g2)];
}

//  the coarse part of the V cycle of sflow_device::nh_vcycle in one launch of one group of work items (as sil_coarse):
//  from level l0 (P.lx, P.ly) its P.nlv levels, the sweeps P.nnu (P.nnc on the coarsest level). Levels k of the launch:
//  x, b, the matrix by colour (nhs_pack) and the matrix of 5 numbers per cell of level l0 + k
SFL_INL void nhs_cpart(const sfl_par P, int k, int t, int op, int col,
                       device sfr *xk, device sfr *bk, const device sfr *mpk, const device sfr *mk,
                       device sfr *xk1, device sfr *bk1)
{
    sfl_par Q = P;
    int lx = P.lx, ly = P.ly;
    for(int m=0; m<k; ++m) {lx = (lx+1)/2; ly = (ly+1)/2;}
    const int lx1 = (lx+1)/2, ly1 = (ly+1)/2;
    Q.lx = lx; Q.ly = ly; Q.lg = 1; Q.lj = ly + 2; Q.col = col;

    //  1 half sweep, 2 restriction to k+1, 3 prolongation from k+1
    if(op==1)
    {
        const int hy = (ly+1)/2;
        for(int n=t; n<hy*lx; n+=P.tg) nhs_smooth_p(Q,n%hy,n/hy,xk,bk,mpk);
    }

    if(op==2)
    {
        Q.lx = lx1; Q.ly = ly1; Q.lj = ly1 + 2; Q.j2 = ly + 2; Q.g2 = 1;
        for(int n=t; n<lx1*ly1; n+=P.tg) nhs_resrest(Q,n%ly1,n/ly1,xk,bk,mk,bk1);
    }

    if(op==3)
    {
        Q.j2 = ly1 + 2; Q.g2 = 1;
        for(int n=t; n<lx*ly; n+=P.tg) nhs_prolong(Q,n%ly,n/ly,xk1,xk);
    }
}

SFL_INL void nhs_coarse(const sfl_par P, int t, int u,
                        device sfr *x0, device sfr *b0, const device sfr *mp0, const device sfr *m0,
                        device sfr *x1, device sfr *b1, const device sfr *mp1, const device sfr *m1,
                        device sfr *x2, device sfr *b2, const device sfr *mp2, const device sfr *m2,
                        device sfr *x3, device sfr *b3, const device sfr *mp3, const device sfr *m3)
{
    const int nl = P.nlv;

    for(int k=0; k<nl; ++k)
    {
        device sfr *x = k==0 ? x0 : (k==1 ? x1 : (k==2 ? x2 : x3));
        device sfr *b = k==0 ? b0 : (k==1 ? b1 : (k==2 ? b2 : b3));
        const device sfr *mp = k==0 ? mp0 : (k==1 ? mp1 : (k==2 ? mp2 : mp3));
        const device sfr *m = k==0 ? m0 : (k==1 ? m1 : (k==2 ? m2 : m3));
        device sfr *xn = k==0 ? x1 : (k==1 ? x2 : x3);
        device sfr *bn = k==0 ? b1 : (k==1 ? b2 : b3);
        const int last = k==nl-1 ? 1 : 0;
        const int n = last==1 ? P.nnc : P.nnu;

        for(int s=0; s<n; ++s)
        {
            nhs_cpart(P,k,t,1,s==0 ? 2 : 0,x,b,mp,m,xn,bn);
            SFL_BARRIER();
            nhs_cpart(P,k,t,1,1,x,b,mp,m,xn,bn);
            SFL_BARRIER();
        }

        if(last==1)
        {
            for(int s=0; s<n; ++s)
            {
                if(s>0)
                {
                    nhs_cpart(P,k,t,1,1,x,b,mp,m,xn,bn);
                    SFL_BARRIER();
                }
                nhs_cpart(P,k,t,1,0,x,b,mp,m,xn,bn);
                SFL_BARRIER();
            }
            break;
        }

        nhs_cpart(P,k,t,2,0,x,b,mp,m,xn,bn);
        SFL_BARRIER();
    }

    for(int k=nl-2; k>=0; --k)
    {
        device sfr *x = k==0 ? x0 : (k==1 ? x1 : x2);
        device sfr *b = k==0 ? b0 : (k==1 ? b1 : b2);
        const device sfr *mp = k==0 ? mp0 : (k==1 ? mp1 : mp2);
        const device sfr *m = k==0 ? m0 : (k==1 ? m1 : m2);
        device sfr *xn = k==0 ? x1 : (k==1 ? x2 : x3);
        device sfr *bn = k==0 ? b1 : (k==1 ? b2 : b3);

        nhs_cpart(P,k,t,3,0,x,b,mp,m,xn,bn);
        SFL_BARRIER();

        for(int s=0; s<P.nnu; ++s)
        {
            nhs_cpart(P,k,t,1,1,x,b,mp,m,xn,bn);
            SFL_BARRIER();
            nhs_cpart(P,k,t,1,0,x,b,mp,m,xn,bn);
            SFL_BARRIER();
        }
    }
}

SFL_INL void nhs_pre_z(const sfl_par P, int j, int i, const device sfr *ce, const device sfr *cp, const device sfr *z,
                       const device sfr *cc, device sfr *ze, device sfr *zp)
{
    const int q = sfl_q(i,j,P.nj);

    ze[q] = ce[q] + cc[16*P.ncc + q]*z[q];
    zp[q] = cp[q] + cc[17*P.ncc + q]*z[q];
}

//  64 cells of a row: a.b of two vectors (d part and P part)
SFL_INL void nhs_dot(const sfl_par P, int jb, int i, const device sfr *ae, const device sfr *ap,
                     const device sfr *be, const device sfr *bp, device sfr *part)
{
    const int j0 = 64*jb;
    const int j1 = j0+64<P.ny ? j0+64 : P.ny;
    const int q0 = sfl_q(i,0,P.nj);
    sfr s = 0.0f;

    for(int j=j0; j<j1; ++j)
    s += ae[q0+j]*be[q0+j] + ap[q0+j]*bp[q0+j];

    part[i*P.nb + jb] = s;
}

SFL_INL void nhs_axpy(const sfl_par P, int j, int i, const device sfr *sc, const device sfr *we, const device sfr *wp,
                      device sfr *ve, device sfr *vp)
{
    const int q = sfl_q(i,j,P.nj);
    const sfr h = sc[P.slot];

    ve[q] -= h*we[q];
    vp[q] -= h*wp[q];
}

SFL_INL void nhs_scale(const sfl_par P, int j, int i, const device sfr *sc, device sfr *ve, device sfr *vp)
{
    const int q = sfl_q(i,j,P.nj);
    const sfr h = sc[P.slot];
    const sfr f = h>0.0f ? 1.0f/sfl_sqrt(h) : 0.0f;

    ve[q] *= f;
    vp[q] *= f;
}

SFL_INL void nhs_add(const sfl_par P, int j, int i, const device sfr *ze, const device sfr *zp, device sfr *xe, device sfr *xp)
{
    const int q = sfl_q(i,j,P.nj);

    xe[q] += P.c*ze[q];
    xp[q] += P.c*zp[q];
}

//  copies of whole arrays (the halo with them), work item (j, i) of the padded grid: the state of a step to run it again
SFL_INL void sfx_copy(const sfl_par P, int j, int i, const device sfr *a, device sfr *b)
{
    const int q = i*P.nj + j;
    b[q] = a[q];
}

SFL_INL void sfx_copyb(const sfl_par P, int j, int i, const device sfl_u8 *a, device sfl_u8 *b)
{
    const int q = i*P.nj + j;
    b[q] = a[q];
}

//  FGMRES(m) of the coupled solve with its scalars on the device (nh_solve): the state after the m+16 scalars of sc,
//  g0 = m+16: bn, beta, rel, done, the steps to convergence, the steps, the tolerance; the Hessenberg matrix (m+1 rows
//  of m) from g0+16, then cs, sn, g (m+1), y. One work item each.
SFL_INL int nhs_g0(const sfl_par P) {return P.nhm + 16;}

//  the start of a cycle: beta = |v0| (sc 0); with P.col 1 the norm of the right-hand side bn first (sc m+4..m+6, as
//  nh_solve); P.c the tolerance
SFL_INL void nhs_gini(const sfl_par P, int j, int i, device sfr *sc)
{
    if(i!=0 || j!=0)
    return;

    const int m = P.nhm, g0 = nhs_g0(P);
    const int ig = g0 + 16 + (m+1)*m + 2*m;

    if(P.col==1)
    {
        const sfr b = sc[m+4] + 2.0f*sc[m+5] + sc[m+6];
        sc[g0] = sfl_max(sfl_sqrt(sfl_max(b,0.0f)),1.0e-30f);
        sc[g0+6] = P.c;
    }

    const sfr beta = sfl_sqrt(sfl_max(sc[0],0.0f));
    sc[g0+1] = beta;
    sc[g0+2] = beta/sc[g0];
    sc[g0+3] = (beta>sc[g0+6]*sc[g0]) ? 0.0f : 1.0f;
    sc[g0+4] = 0.0f;
    sc[g0+5] = 0.0f;

    for(int l=0; l<=m; ++l)
    sc[ig+l] = 0.0f;

    sc[ig] = beta;
}

//  the column P.slot of the Hessenberg matrix from the dots of the step (sc 1..P.slot+1, the norm sc P.slot+2), the Givens
//  rotations, the residual; nothing once converged
SFL_INL void nhs_givens(const sfl_par P, int j, int i, device sfr *sc)
{
    if(i!=0 || j!=0)
    return;

    const int m = P.nhm, g0 = nhs_g0(P), jj = P.slot;
    const int ih = g0 + 16, ic = ih + (m+1)*m, is = ic + m, ig = is + m;

    if(sc[g0+3]!=0.0f)
    return;

    for(int l=0; l<=jj; ++l)
    sc[ih + l*m + jj] = sc[1+l];

    sc[ih + (jj+1)*m + jj] = sfl_sqrt(sfl_max(sc[2+jj],0.0f));

    for(int l=0; l<jj; ++l)
    {
        const sfr a = sc[ih + l*m + jj], b = sc[ih + (l+1)*m + jj];
        sc[ih + l*m + jj] = sc[ic+l]*a + sc[is+l]*b;
        sc[ih + (l+1)*m + jj] = -sc[is+l]*a + sc[ic+l]*b;
    }

    const sfr a0 = sc[ih + jj*m + jj], a1 = sc[ih + (jj+1)*m + jj];
    const sfr rr = sfl_sqrt(a0*a0 + a1*a1);
    const sfr c = rr>0.0f ? a0/rr : 1.0f, s = rr>0.0f ? a1/rr : 0.0f;
    sc[ic+jj] = c;
    sc[is+jj] = s;
    sc[ih + jj*m + jj] = rr;
    sc[ih + (jj+1)*m + jj] = 0.0f;
    sc[ig+jj+1] = -s*sc[ig+jj];
    sc[ig+jj] = c*sc[ig+jj];

    const sfr rel = sfl_abs(sc[ig+jj+1])/sc[g0];
    sc[g0+2] = rel;
    sc[g0+5] = sfr(jj+1);

    if(!(rel>sc[g0+6]))
    {
        sc[g0+3] = 1.0f;
        sc[g0+4] = sfr(jj+1);
    }
}

//  y of the first P.slot steps (back substitution), 0 beyond
SFL_INL void nhs_ysolve(const sfl_par P, int j, int i, device sfr *sc)
{
    if(i!=0 || j!=0)
    return;

    //  P.col 1: the step the solve converged at when it did (sc[g0+3], sc[g0+4]), else P.slot
    const int m = P.nhm, g0 = nhs_g0(P);
    const int k = (P.col==1 && sc[g0+3]!=0.0f) ? int(sc[g0+4] + 0.5f) : P.slot;
    const int ih = g0 + 16, ig = ih + (m+1)*m + 2*m, iy = ig + m + 1;

    for(int l=m-1; l>=0; --l)
    {
        sfr s = 0.0f;

        if(l<k)
        {
            s = sc[ig+l];
            for(int q=l+1; q<k; ++q) s -= sc[ih + l*m + q]*sc[iy+q];
            s = sc[ih + l*m + l]!=0.0f ? s/sc[ih + l*m + l] : 0.0f;
        }

        sc[iy+l] = s;
    }
}

//  x += y_l z_l, l = P.slot
SFL_INL void nhs_adds(const sfl_par P, int j, int i, const device sfr *sc, const device sfr *ze, const device sfr *zp,
                      device sfr *xe, device sfr *xp)
{
    const int q = sfl_q(i,j,P.nj);
    const int m = P.nhm;
    const sfr y = sc[nhs_g0(P) + 16 + (m+1)*m + 3*m + 1 + P.slot];

    xe[q] += y*ze[q];
    xp[q] += y*zp[q];
}

//  the non-hydrostatic part of the discharge of a face (lp: the A 220 3 term of the increment)
SFL_INL void nhs_xqn(const sfl_par P, int j, int gi, const device sfr *p, const device sfr *lp, const device sfr *cx,
                     const device sfr *k1, device sfr *qn, const device sfr *met)
{
    const int nj = P.nj;
    const int q = sfl_q(gi-1,j,nj);
    const int k = 5*q;
    //  curvilinear grid: per face length (the face terms of nhs_coef times L)
    const sfr iL = P.curv!=0 ? 1.0f/met[7*q+2] : 1.0f;

    qn[q] = iL*(cx[k+2]*p[q] + cx[k+3]*p[q+nj] + cx[k+4]*(lp[q+nj] - lp[q]) + k1[q]);
}

SFL_INL void nhs_yqn(const sfl_par P, int gj, int i, const device sfr *p, const device sfr *lp, const device sfr *cy,
                     const device sfr *k1, device sfr *qn, const device sfr *met)
{
    const int q = sfl_q(i,gj-1,P.nj);
    const int k = 5*q;
    const sfr iL = P.curv!=0 ? 1.0f/met[7*q+5] : 1.0f;

    qn[q] = iL*(cy[k+2]*p[q] + cy[k+3]*p[q+1] + cy[k+4]*(lp[q+1] - lp[q]) + k1[q]);
}

//  W H of t^{n+1} (nh_cell), limited as U H and V H (velcalc: A 531; with in- and outflow, B 60, a tenth of it in the
//  thin water next to a dry cell); P of a hydrostatic cell is zero
SFL_INL void nhs_fin(const sfl_par P, int j, int i, const device sfl_u8 *wetn, const device sfr *whp,
                     const device sfr *cc, device sfr *p, const device sfr *wlq, const device sfr *phi, device sfr *wh,
                     const device sfr *etan, const device sfr *eln, const device sfr *dep, const device sfl_u8 *fl)
{
    const int q = sfl_q(i,j,P.nj);
    const int a = cc[1*P.ncc + q]>0.5f ? 1 : 0;
    const int w = int(wetn[q]);
    const sfr h = sfl_wl(etan[q],eln[q],dep[q]);
    const sfr lim = sfl_froude_lim(P,q,i,j,h,wetn,fl);
    const sfr v = whp[q] + (a==1 ? P.dt*(P.cwn*p[q] + 0.25f*wlq[q]*phi[q]) : 0.0f);

    wh[q] = w==1 ? sfl_max(sfl_min(v,lim),-lim) : 0.0f;
    p[q] = a==1 ? p[q] : 0.0f;
}

)

#include"sflow_device_turb_kernels.h"
#include"sflow_device_sub_kernels.h"

#undef device

//  the kernels of the semi-implicit step and of the eta solve, after the ones of sflow_device_kernels.h; the
//  arrays of a launch in the order of the kernel's arguments, the grid of work items in the launch
enum sfl_si_kernel {SIK_XFACE_A=SFK_N, SIK_YFACE_A, SIK_CELL_A, SIK_XFLUX, SIK_YFLUX, SIK_PRED, SIK_XASM, SIK_YASM,
                    SIK_RHS, SIK_XQNEW, SIK_YQNEW, SIK_ETA, SIK_XMOM, SIK_YMOM, SIK_CMOM, SIK_REDUCE,
                    SIK_DIAG, SIK_COARSEN, SIK_SMOOTH0, SIK_SMOOTH, SIK_RESREST, SIK_PROLONG, SIK_AP, SIK_DOT, SIK_DOT2,
                    SIK_SUM1, SIK_SUM2, SIK_XR, SIK_PUPD,
                    SIK_ACCEL, SIK_SVEL, SIK_XFLUXR, SIK_YFLUXR,
                    SIK_WDROWS, SIK_WDUPD, SIK_WDSEED, SIK_WDREACH, SIK_WDCOUNT,
                    NHK_PRE, NHK_PHI, NHK_XCOEF, NHK_YCOEF, NHK_MAT, NHK_RHS, NHK_LAP, NHK_XFACE, NHK_YFACE,
                    NHK_ROWS, NHK_RES, NHK_PRE_B, NHK_PRE_R, NHK_SMOOTH, NHK_COARSEN, NHK_RESREST, NHK_PROLONG, NHK_PRE_Z,
                    NHK_DOT, NHK_AXPY, NHK_SCALE, NHK_ADD, NHK_XQN, NHK_YQN, NHK_FIN, SIK_CLIFF, SIK_SGHOST, SIK_RELAX, SIK_XRELAX, SIK_YRELAX, NHK_RELAX,
                    SIK_DSET, SIK_DJAC, SIK_DFIN, SIK_SGHOSTP, SIK_SUM2A, NHK_ROWS_F, NHK_PRE_BR, NHK_PRE_ZB, NHK_PACK, NHK_SMOOTH_P, SFK_SGHOST_E, SFK_SGHOST_EP, SFK_OUTLV, SFK_RLXE, SFK_RLXM,
                    XK_BEGIN, XK_WXFACE, XK_WYFACE, XK_ACT, XK_GRAD, XK_HX, XK_HY, XK_SNEU, XK_SNEU1, XK_LD, XK_DISP, XK_WMOM, XK_WGHOST, XK_WGHOST1, XK_WHX, XK_WHY, XK_QUAD, XK_PHI, XK_ROWS, XK_RES, XK_PUPD, XK_CORR, XK_VEL, XK_DRYW, XK_DTD, XK_PRELAX, XK_DADD, XK_CGINI, XK_CGSAVE, NHK_GINI, NHK_GIVENS, NHK_YSOLVE, NHK_ADDS, XK_COPY, XK_COPYB, SFK_GENE, SFK_GENM, SIK_GENE, SIK_GENM, SFK_OUTRS, NHK_CVEC, SIK_COARSE, SIK_SUMS, NHK_COARSE, SIK_WDBACK, SIK_MBMASK, SIK_PUPDM, SIK_MAX, SIK_MCELL, SIK_MGRAD, SIK_XCP, SIK_XCPB, SIK_XFPP, SIK_XSUM, SIK_APM, SIK_SUMS2, SIK_SMOOTH01, SIK_GUESS, XK_BRK, XK_BRKEND, SIK_GWAVE, XK_WVF, SIK_HULL, XK_WVJ, SIK_JUMP,
                    SIK_STRUC_F, SIK_STRUC_C, SIK_STRUC_U, SIK_STRUC_Q,
                    TUK_GRAD, TUK_ALG, TUK_DEXP, TUK_DCURV, TUK_DCSET, TUK_SRC, TUK_RATE,
                    TUK_RMAX1, TUK_RMAX2, TUK_ROW, TUK_RB, TUK_VISC, TUK_RED,
                    SGK_XFACE, SGK_YFACE, SGK_SRC, SGK_XVEL, SGK_YVEL, SGK_XASM, SGK_YASM, SGK_ROWS, SGK_COUNT,
                    SGK_ETA, SGK_XUF, SGK_YUF, SGK_STRUC, SGK_CELL, SFK_HSINK, SFK_QOUT, SFK_HADD, SIK_N};

#define SFL_SI_LOOP(K,CALL) if(L.k==K){for(int y=r0;y<r1;++y) for(int x=0;x<L.gx;++x) CALL; return;}

#define SFL_HOST_LOOPS_SI                                                                                     \
inline void sfl_run_si(const sfl_par &P,const sfl_launch &L,char *base,const long *off,int r0,int r1)        \
{                                                                                                             \
    sfr *f[32];                                                                                               \
    sfl_u8 *b[32];                                                                                            \
    for(int n=0;n<L.na;++n){f[n]=(sfr*)(base+off[L.a[n]]); b[n]=(sfl_u8*)(base+off[L.a[n]]);}                \
    SFL_SI_LOOP(SIK_XFACE_A,sis_xface_a(P,x,y,f[0],f[1],f[2],b[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],b[16],f[17],f[18],f[19],f[20])) \
    SFL_SI_LOOP(SIK_YFACE_A,sis_yface_a(P,x,y,f[0],f[1],f[2],b[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],b[16],f[17],f[18],f[19],f[20])) \
    SFL_SI_LOOP(SIK_CELL_A,sis_cell_a(P,x,y,f[0],f[1],f[2],b[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],b[12],b[13],f[14],f[15],f[16],f[17],b[18],b[19],f[20],f[21])) \
    SFL_SI_LOOP(SIK_XFLUX,sis_xflux(P,x,y,f[0],f[1],f[2],b[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17],b[18],f[19],f[20],f[21],b[22])) \
    SFL_SI_LOOP(SIK_YFLUX,sis_yflux(P,x,y,f[0],f[1],f[2],b[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17],b[18],f[19],f[20],f[21],b[22])) \
    SFL_SI_LOOP(SIK_PRED,sis_pred(P,x,y,f[0],f[1],f[2],f[3],b[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17],f[18],f[19],f[20],f[21])) \
    SFL_SI_LOOP(SIK_XASM,sis_xasm(P,x,y,f[0],f[1],f[2],b[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17],f[18],f[19],f[20],b[21],f[22],b[23],f[24])) \
    SFL_SI_LOOP(SIK_YASM,sis_yasm(P,x,y,f[0],f[1],f[2],b[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17],f[18],f[19],f[20],b[21],f[22],b[23],f[24])) \
    SFL_SI_LOOP(SIK_RHS,sis_rhs(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17])) \
    SFL_SI_LOOP(SIK_XQNEW,sis_xqnew(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8])) \
    SFL_SI_LOOP(SIK_YQNEW,sis_yqnew(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8])) \
    SFL_SI_LOOP(SIK_ETA,sis_eta(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15])) \
    SFL_SI_LOOP(SIK_XMOM,sis_xmom(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],b[6],b[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17],f[18],f[19],f[20],f[21],b[22],b[23],f[24],f[25])) \
    SFL_SI_LOOP(SIK_YMOM,sis_ymom(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],b[6],b[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17],f[18],f[19],f[20],f[21],b[22],b[23],f[24],f[25])) \
    SFL_SI_LOOP(SIK_CMOM,sis_cmom(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],b[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17],f[18],f[19],f[20],f[21],f[22],f[23],f[24],b[25],f[26],f[27],f[28],f[29])) \
    SFL_SI_LOOP(SIK_REDUCE,sis_reduce(P,x,y,f[0],f[1],f[2],f[3],f[4],b[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14])) \
    SFL_SI_LOOP(SIK_DIAG,sil_diag(P,x,y,f[0],f[1],f[2],f[3])) \
    SFL_SI_LOOP(SIK_COARSEN,sil_coarsen(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6])) \
    SFL_SI_LOOP(SIK_SMOOTH0,sil_smooth0(P,x,y,f[0],f[1],f[2])) \
    SFL_SI_LOOP(SIK_SMOOTH,sil_smooth(P,x,y,f[0],f[1],f[2],f[3],f[4])) \
    SFL_SI_LOOP(SIK_RESREST,sil_resrest(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5])) \
    SFL_SI_LOOP(SIK_PROLONG,sil_prolong(P,x,y,f[0],f[1])) \
    SFL_SI_LOOP(SIK_AP,sil_ap(P,x,y,f[0],f[1],f[2],f[3],f[4])) \
    SFL_SI_LOOP(SIK_DOT,sil_dot(P,x,y,f[0],f[1],f[2])) \
    SFL_SI_LOOP(SIK_DOT2,sil_dot2(P,x,y,f[0],f[1],f[2],f[3])) \
    SFL_SI_LOOP(SIK_SUM1,sil_sum1(P,x,f[0],f[1])) \
    SFL_SI_LOOP(SIK_SUM2,sil_sum2(P,f[0],f[1])) \
    SFL_SI_LOOP(SIK_SUM2A,sil_sum2a(P,x,f[0])) \
    SFL_SI_LOOP(NHK_ROWS_F,nhs_rows_f(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8])) \
    SFL_SI_LOOP(NHK_PRE_BR,nhs_pre_br(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5])) \
    SFL_SI_LOOP(NHK_PRE_ZB,nhs_pre_zb(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5])) \
    SFL_SI_LOOP(NHK_PACK,nhs_pack(P,x,y,f[0],f[1])) \
    SFL_SI_LOOP(NHK_SMOOTH_P,nhs_smooth_p(P,x,y,f[0],f[1],f[2])) \
    SFL_SI_LOOP(SIK_XR,sil_xr(P,x,y,f[0],f[1],f[2],f[3],f[4])) \
    SFL_SI_LOOP(SIK_PUPD,sil_pupd(P,x,y,f[0],f[1],f[2])) \
    SFL_SI_LOOP(SIK_ACCEL,sis_accel(P,x,y,f[0],f[1],f[2],b[3],b[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],b[16],b[17],f[18],f[19],b[20])) \
    SFL_SI_LOOP(SIK_SVEL,sis_stage_vel(P,x,y,f[0],f[1],f[2],b[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17])) \
    SFL_SI_LOOP(SIK_XFLUXR,sis_xflux_rk(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17],f[18],f[19],f[20],f[21])) \
    SFL_SI_LOOP(SIK_YFLUXR,sis_yflux_rk(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17],f[18],f[19],f[20],f[21])) \
    SFL_SI_LOOP(SIK_WDROWS,sis_wd_rows(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14])) \
    SFL_SI_LOOP(SIK_WDUPD,sis_wd_update(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8])) \
    SFL_SI_LOOP(SIK_WDSEED,sis_wd_seed(P,x,y,f[0],f[1],f[2],f[3],f[4])) \
    SFL_SI_LOOP(SIK_WDREACH,sis_wd_reach(P,x,y,f[0],f[1],f[2])) \
    SFL_SI_LOOP(SIK_WDCOUNT,sis_wd_count(P,x,y,f[0],f[1],f[2],f[3],f[4])) \
    SFL_SI_LOOP(NHK_PRE,nhs_pre(P,x,y,f[0],f[1],f[2],b[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17],f[18],b[19],b[20],f[21])) \
    SFL_SI_LOOP(NHK_PHI,nhs_phi(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17],f[18],f[19],f[20],b[21],b[22],f[23],f[24],f[25])) \
    SFL_SI_LOOP(NHK_XCOEF,nhs_xcoef(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],b[17],f[18],f[19],f[20],f[21])) \
    SFL_SI_LOOP(NHK_YCOEF,nhs_ycoef(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],b[17],f[18],f[19],f[20],f[21])) \
    SFL_SI_LOOP(NHK_MAT,nhs_mat(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5])) \
    SFL_SI_LOOP(NHK_RHS,nhs_rhs(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16])) \
    SFL_SI_LOOP(NHK_LAP,nhs_lap(P,x,y,f[0],f[1],f[2])) \
    SFL_SI_LOOP(NHK_XFACE,nhs_xface(P,x,y,f[0],f[1],f[2],f[3],f[4])) \
    SFL_SI_LOOP(NHK_YFACE,nhs_yface(P,x,y,f[0],f[1],f[2],f[3],f[4])) \
    SFL_SI_LOOP(NHK_ROWS,nhs_rows(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7])) \
    SFL_SI_LOOP(NHK_RES,nhs_res(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5])) \
    SFL_SI_LOOP(NHK_PRE_B,nhs_pre_b(P,x,y,f[0],f[1],f[2],f[3],f[4])) \
    SFL_SI_LOOP(NHK_PRE_R,nhs_pre_r(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5])) \
    SFL_SI_LOOP(NHK_SMOOTH,nhs_smooth(P,x,y,f[0],f[1],f[2])) \
    SFL_SI_LOOP(NHK_COARSEN,nhs_coarsen(P,x,y,f[0],f[1])) \
    SFL_SI_LOOP(NHK_RESREST,nhs_resrest(P,x,y,f[0],f[1],f[2],f[3])) \
    SFL_SI_LOOP(NHK_PROLONG,nhs_prolong(P,x,y,f[0],f[1])) \
    SFL_SI_LOOP(NHK_PRE_Z,nhs_pre_z(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5])) \
    SFL_SI_LOOP(NHK_DOT,nhs_dot(P,x,y,f[0],f[1],f[2],f[3],f[4])) \
    SFL_SI_LOOP(NHK_AXPY,nhs_axpy(P,x,y,f[0],f[1],f[2],f[3],f[4])) \
    SFL_SI_LOOP(NHK_SCALE,nhs_scale(P,x,y,f[0],f[1],f[2])) \
    SFL_SI_LOOP(NHK_ADD,nhs_add(P,x,y,f[0],f[1],f[2],f[3])) \
    SFL_SI_LOOP(NHK_XQN,nhs_xqn(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5])) \
    SFL_SI_LOOP(NHK_YQN,nhs_yqn(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5])) \
    SFL_SI_LOOP(NHK_FIN,nhs_fin(P,x,y,b[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],b[10])) \
    SFL_SI_LOOP(SIK_CLIFF,sis_cliff(P,x,y,f[0],f[1],f[2],b[3],f[4],f[5],b[6],b[7])) \
    SFL_SI_LOOP(SIK_SGHOST,sis_solid_ghost(P,x,y,f[0],f[1],f[2],f[3])) \
    SFL_SI_LOOP(SIK_RELAX,sis_relax(P,x,y,f[0],f[1],f[2],f[3],b[4],f[5],f[6],f[7],f[8],f[9],f[10],b[11],f[12])) \
    SFL_SI_LOOP(SIK_XRELAX,sis_xrelax(P,x,y,f[0],f[1],f[2])) \
    SFL_SI_LOOP(SIK_YRELAX,sis_yrelax(P,x,y,f[0],f[1],f[2])) \
    SFL_SI_LOOP(NHK_RELAX,nhs_relax(P,x,y,f[0],f[1],f[2])) \
    SFL_SI_LOOP(SIK_DSET,sis_dset(P,x,y,f[0],f[1],f[2],b[3],b[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17],b[18],f[19])) \
    SFL_SI_LOOP(SIK_DJAC,sis_djac(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7])) \
    SFL_SI_LOOP(SIK_DFIN,sis_dfin(P,x,y,f[0],f[1],f[2],b[3],f[4],f[5],f[6],f[7],f[8])) \
    SFL_SI_LOOP(SIK_SGHOSTP,sis_solid_ghost_p(P,x,y,f[0],f[1],f[2],f[3])) \
    SFL_SI_LOOP(SFK_SGHOST_E,sfl_solid_ghost_e(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8])) \
    SFL_SI_LOOP(SFK_SGHOST_EP,sfl_solid_ghost_ep(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8])) \
    SFL_SI_LOOP(SFK_RLXE,sfl_relax_eta(P,x,y,f[0],f[1],f[2],b[3])) \
    SFL_SI_LOOP(SFK_RLXM,sfl_relax_mom(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],b[8])) \
    SFL_SI_LOOP(XK_BEGIN,sfx_begin(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],b[7],f[8],f[9])) \
    SFL_SI_LOOP(XK_WXFACE,sfx_wxface(P,x,y,f[0],f[1],f[2],f[3],f[4],b[5],f[6],b[7],f[8],f[9],f[10],f[11],f[12],b[13])) \
    SFL_SI_LOOP(XK_WYFACE,sfx_wyface(P,x,y,f[0],f[1],f[2],f[3],f[4],b[5],f[6],b[7],f[8],f[9],f[10],f[11],f[12],b[13])) \
    SFL_SI_LOOP(XK_ACT,sfx_act(P,x,y,f[0],f[1],f[2],b[3],b[4],f[5],f[6],f[7],f[8],f[9],b[10],b[11])) \
    SFL_SI_LOOP(XK_GRAD,sfx_grad(P,x,y,f[0],f[1],b[2],b[3],f[4],f[5],f[6],f[7],f[8],f[9])) \
    SFL_SI_LOOP(XK_HX,sfx_hx(P,x,y,f[0])) \
    SFL_SI_LOOP(XK_HY,sfx_hy(P,x,y,f[0])) \
    SFL_SI_LOOP(XK_SNEU,sfx_sneu(P,x,y,f[0],f[1])) \
    SFL_SI_LOOP(XK_SNEU1,sfx_sneu1(P,x,y,f[0],f[1])) \
    SFL_SI_LOOP(XK_LD,sfx_ld(P,x,y,f[0],f[1],f[2],b[3],b[4],b[5],b[6],f[7],f[8],f[9],f[10],f[11],f[12])) \
    SFL_SI_LOOP(XK_DISP,sfx_disp(P,x,y,f[0],b[1],b[2],b[3],f[4],f[5],f[6],f[7],f[8])) \
    SFL_SI_LOOP(XK_WMOM,sfx_wmom(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],b[7],b[8],f[9],f[10],f[11],f[12],b[13],f[14],f[15])) \
    SFL_SI_LOOP(XK_WGHOST,sfx_wghost(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5])) \
    SFL_SI_LOOP(XK_WGHOST1,sfx_wghost1(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5])) \
    SFL_SI_LOOP(XK_WHX,sfx_whx(P,x,y,f[0],f[1],f[2],f[3],f[4])) \
    SFL_SI_LOOP(XK_WHY,sfx_why(P,x,y,f[0],f[1],f[2],f[3],f[4])) \
    SFL_SI_LOOP(XK_QUAD,sfx_quad(P,x,y,b[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],b[8],b[9],f[10],f[11],f[12],f[13],f[14],f[15])) \
    SFL_SI_LOOP(XK_PHI,sfx_phi(P,x,y,b[0],f[1],f[2],f[3],f[4],f[5],b[6],b[7],f[8],f[9],f[10],f[11],f[12],f[13])) \
    SFL_SI_LOOP(XK_ROWS,sfx_rows(P,x,y,b[0],f[1],f[2],f[3],f[4],f[5],f[6],b[7],b[8],b[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17],f[18],f[19],f[20],f[21],f[22])) \
    SFL_SI_LOOP(XK_RES,sfx_res(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],b[7])) \
    SFL_SI_LOOP(XK_PUPD,sfx_pupd(P,x,y,f[0],b[1],b[2],f[3],f[4])) \
    SFL_SI_LOOP(XK_CORR,sfx_corr(P,x,y,b[0],f[1],f[2],f[3],f[4],f[5],b[6],b[7],f[8],f[9],f[10],f[11],f[12],f[13])) \
    SFL_SI_LOOP(XK_VEL,sfx_vel(P,x,y,f[0],f[1],f[2],b[3],b[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11])) \
    SFL_SI_LOOP(XK_DRYW,sfx_dryw(P,x,y,f[0],f[1],b[2],b[3])) \
    SFL_SI_LOOP(XK_DTD,sfx_dtd(P,x,y,f[0],f[1],f[2],b[3],f[4],f[5],f[6],f[7],f[8])) \
    SFL_SI_LOOP(XK_PRELAX,sfx_prelax(P,x,y,b[0],f[1],f[2])) \
    SFL_SI_LOOP(XK_DADD,sfx_dadd(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5])) \
    SFL_SI_LOOP(XK_CGINI,sfx_cgini(P,x,y,f[0])) \
    SFL_SI_LOOP(XK_CGSAVE,sfx_cgsave(P,x,y,f[0])) \
    SFL_SI_LOOP(NHK_GINI,nhs_gini(P,x,y,f[0])) \
    SFL_SI_LOOP(NHK_GIVENS,nhs_givens(P,x,y,f[0])) \
    SFL_SI_LOOP(NHK_YSOLVE,nhs_ysolve(P,x,y,f[0])) \
    SFL_SI_LOOP(NHK_ADDS,nhs_adds(P,x,y,f[0],f[1],f[2],f[3],f[4])) \
    SFL_SI_LOOP(XK_COPY,sfx_copy(P,x,y,f[0],f[1])) \
    SFL_SI_LOOP(XK_COPYB,sfx_copyb(P,x,y,b[0],b[1])) \
    SFL_SI_LOOP(SFK_GENE,sfl_gen_eta(P,x,y,f[0],f[1],f[2])) \
    SFL_SI_LOOP(SFK_GENM,sfl_gen_mom(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],b[10])) \
    SFL_SI_LOOP(SIK_GENE,sis_gen_eta(P,x,y,f[0],f[1],f[2],f[3])) \
    SFL_SI_LOOP(SIK_GENM,sis_gen_mom(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],b[11])) \
    SFL_SI_LOOP(SFK_OUTLV,sfl_outlevel(P,x,y,f[0],f[1],f[2],b[3],f[4],f[5])) \
    SFL_SI_LOOP(SFK_OUTRS,sfl_outrestore(P,x,y,f[0],f[1],f[2],f[3])) \
    SFL_SI_LOOP(SIK_COARSE,sil_coarse(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17],f[18],f[19])) \
    SFL_SI_LOOP(NHK_COARSE,nhs_coarse(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15])) \
    SFL_SI_LOOP(SIK_SUMS,sil_sums(P,x,y,f[0],f[1],f[2])) \
    SFL_SI_LOOP(SIK_WDBACK,sis_wd_back(P,x,y,f[0],f[1])) \
    SFL_SI_LOOP(SIK_MBMASK,sil_mask(P,x,y,f[0],b[1])) \
    SFL_SI_LOOP(SIK_PUPDM,sil_pupdm(P,x,y,f[0],f[1],f[2],b[3])) \
    SFL_SI_LOOP(SIK_MAX,sis_max(P,x,y,f[0],f[1],f[2],f[3],f[4],b[5],b[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17],f[18],f[19])) \
    SFL_SI_LOOP(SIK_MCELL,sis_mcell(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6])) \
    SFL_SI_LOOP(SIK_MGRAD,sis_mgrad(P,x,y,f[0],f[1],f[2])) \
    SFL_SI_LOOP(SIK_XCP,sil_xcp(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13])) \
    SFL_SI_LOOP(SIK_XCPB,sil_xcpb(P,x,y,f[0],f[1],b[2],b[3],b[4],b[5])) \
    SFL_SI_LOOP(SIK_XFPP,sil_xfpp(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5])) \
    SFL_SI_LOOP(SIK_XSUM,sil_xsum(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15])) \
    SFL_SI_LOOP(SIK_APM,sil_apm(P,x,y,f[0],f[1],f[2],f[3],f[4],b[5])) \
    SFL_SI_LOOP(SIK_SUMS2,sil_sums2(P,x,y,f[0],f[1],f[2],f[3],f[4])) \
    SFL_SI_LOOP(SIK_SMOOTH01,sil_smooth01(P,x,y,f[0],f[1],f[2],f[3],f[4])) \
    SFL_SI_LOOP(SIK_GUESS,sis_guess(P,x,y,f[0],f[1],f[2],f[3],b[4])) \
    SFL_SI_LOOP(XK_BRK,sfx_brk(P,x,y,f[0],f[1],f[2],f[3],f[4],b[5],f[6],b[7],b[8])) \
    SFL_SI_LOOP(XK_WVF,sfx_wvf(P,x,y,f[0],f[1],b[2],f[3],f[4])) \
    SFL_SI_LOOP(XK_WVJ,sfx_wvj(P,x,y,f[0],f[1],f[2],f[3],f[4],b[5],b[6],f[7],f[8],f[9],f[10],f[11],f[12])) \
    SFL_SI_LOOP(SIK_JUMP,sis_jump(P,x,y,f[0],f[1],f[2],b[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17])) \
    SFL_SI_LOOP(SIK_HULL,sis_hull(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5])) \
    SFL_SI_LOOP(SIK_STRUC_F,sis_struc_f(P,x,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16])) \
    SFL_SI_LOOP(SIK_STRUC_C,sis_struc_c(P,x,f[0],f[1],b[2])) \
    SFL_SI_LOOP(SIK_STRUC_U,sis_struc_u(P,x,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8])) \
    SFL_SI_LOOP(SIK_STRUC_Q,sis_struc_q(P,x,f[0],f[1],f[2],f[3])) \
    SFL_SI_LOOP(SIK_GWAVE,sis_gwave(P,x,f[0],f[1],f[2],f[3],f[4])) \
    SFL_SI_LOOP(XK_BRKEND,sfx_brkend(P,x,y,f[0],f[1],f[2],f[3],f[4],b[5],b[6])) \
    SFL_SI_LOOP(NHK_CVEC,nhs_cvec(P,x,y,f[0],f[1],f[2],f[3],b[4],f[5],f[6],f[7],f[8],b[9],f[10],f[11],f[12],f[13],f[14])) \
    SFL_SI_LOOP(TUK_GRAD,stu_grad(P,x,y,f[0],f[1],b[2],b[3],f[4],f[5],f[6],f[7])) \
    SFL_SI_LOOP(TUK_ALG,stu_alg(P,x,y,f[0],f[1],f[2],b[3],b[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16])) \
    SFL_SI_LOOP(TUK_DEXP,stu_dexp(P,x,y,f[0],f[1],f[2],b[3],b[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],b[12],f[13],f[14])) \
    SFL_SI_LOOP(TUK_DCURV,stu_dcurv(P,x,y,f[0],f[1],f[2],b[3],b[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],b[12],f[13],f[14],f[15],f[16])) \
    SFL_SI_LOOP(TUK_DCSET,stu_dcset(P,x,y,f[0],f[1],f[2],b[3],b[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],b[12],f[13],f[14],f[15],f[16],f[17],f[18],f[19],f[20])) \
    SFL_SI_LOOP(TUK_SRC,stu_src(P,x,y,f[0],f[1],f[2],b[3],b[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17],f[18],f[19],f[20],f[21],f[22],f[23],f[24])) \
    SFL_SI_LOOP(TUK_RATE,stu_rate(P,x,y,f[0],f[1],f[2])) \
    SFL_SI_LOOP(TUK_RMAX1,stu_rmax1(P,x,f[0],b[1],b[2],f[3],f[4])) \
    SFL_SI_LOOP(TUK_RMAX2,stu_rmax2(P,f[0])) \
    SFL_SI_LOOP(TUK_ROW,stu_row(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],b[13],b[14],f[15],f[16],f[17],f[18],f[19],f[20],f[21],f[22],f[23],f[24],f[25])) \
    SFL_SI_LOOP(TUK_RB,stu_rb(P,x,y,f[0],f[1],f[2],f[3],f[4])) \
    SFL_SI_LOOP(TUK_VISC,stu_visc(P,x,y,b[0],b[1],f[2],f[3],f[4],f[5],f[6])) \
    SFL_SI_LOOP(TUK_RED,stu_red(P,x,y,f[0],b[1],b[2],b[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11])) \
    SFL_SI_LOOP(SGK_XFACE,sgs_xface(P,x,y,f[0],f[1],b[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17],f[18])) \
    SFL_SI_LOOP(SGK_YFACE,sgs_yface(P,x,y,f[0],f[1],b[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17],f[18])) \
    SFL_SI_LOOP(SGK_SRC,sgs_src(P,x,y,f[0],f[1],b[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11])) \
    SFL_SI_LOOP(SGK_XVEL,sgs_xvel(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],b[6],f[7],f[8],f[9],f[10])) \
    SFL_SI_LOOP(SGK_YVEL,sgs_yvel(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],b[6],f[7],f[8],f[9],f[10])) \
    SFL_SI_LOOP(SGK_XASM,sgs_xasm(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],b[9],b[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17],f[18],f[19],f[20],f[21],f[22],f[23],f[24])) \
    SFL_SI_LOOP(SGK_YASM,sgs_yasm(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],b[9],b[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17],f[18],f[19],f[20],f[21],f[22],f[23],f[24])) \
    SFL_SI_LOOP(SGK_ROWS,sgs_rows(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],b[16])) \
    SFL_SI_LOOP(SGK_COUNT,sgs_count(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],b[7],f[8],f[9])) \
    SFL_SI_LOOP(SGK_ETA,sgs_eta(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13],f[14],f[15],f[16],f[17],b[18],b[19],b[20],f[21])) \
    SFL_SI_LOOP(SFK_HSINK,sfl_hsink(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],b[10],f[11],f[12],f[13],f[14],f[15],f[16])) \
    SFL_SI_LOOP(SFK_QOUT,sfl_qout(P,x,y,f[0],f[1],f[2],b[3],f[4],f[5],f[6])) \
    SFL_SI_LOOP(SFK_HADD,sfl_hadd(P,x,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],b[11],f[12],f[13])) \
    SFL_SI_LOOP(SGK_XUF,sgs_xuf(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13])) \
    SFL_SI_LOOP(SGK_YUF,sgs_yuf(P,x,y,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12],f[13])) \
    SFL_SI_LOOP(SGK_STRUC,sgs_struc(P,x,f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10])) \
    SFL_SI_LOOP(SGK_CELL,sgs_cell(P,x,y,b[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8],f[9],f[10],f[11],f[12])) \
}

namespace sfk32 { SFL_HOST_LOOPS_SI SFL_HOST_LOOPS }
namespace sfk64 { SFL_HOST_LOOPS_SI SFL_HOST_LOOPS }

//  the names of the kernels (their Metal entry points), in the order of sfl_kernel and sfl_si_kernel
inline const char *const sfl_kernel_names[SIK_N]={"k_xface","k_yface","k_limit","k_eta","k_wetdry_a","k_wetdry_b","k_mom",
                                                   "k_edge_x","k_edge_y","k_reduce","k_dry",
                                                   "k_sis_xface_a","k_sis_yface_a","k_sis_cell_a","k_sis_xflux","k_sis_yflux","k_sis_pred","k_sis_xasm",
                                                   "k_sis_yasm","k_sis_rhs","k_sis_xqnew","k_sis_yqnew","k_sis_eta","k_sis_xmom","k_sis_ymom","k_sis_cmom","k_sis_reduce",
                                                   "k_sil_diag","k_sil_coarsen","k_sil_smooth0","k_sil_smooth","k_sil_resrest","k_sil_prolong",
                                                   "k_sil_ap","k_sil_dot","k_sil_dot2","k_sil_sum1","k_sil_sum2","k_sil_xr","k_sil_pupd","k_sis_accel",
                                                   "k_sis_stage_vel","k_sis_xflux_rk","k_sis_yflux_rk","k_sis_wd_rows","k_sis_wd_update","k_sis_wd_seed",
                                                   "k_sis_wd_reach","k_sis_wd_count","k_nhs_pre","k_nhs_phi","k_nhs_xcoef","k_nhs_ycoef","k_nhs_mat",
                                                   "k_nhs_rhs","k_nhs_lap","k_nhs_xface","k_nhs_yface","k_nhs_rows","k_nhs_res","k_nhs_pre_b","k_nhs_pre_r",
                                                   "k_nhs_smooth","k_nhs_coarsen","k_nhs_resrest","k_nhs_prolong","k_nhs_pre_z","k_nhs_dot","k_nhs_axpy",
                                                   "k_nhs_scale","k_nhs_add","k_nhs_xqn","k_nhs_yqn","k_nhs_fin","k_sis_cliff","k_sis_solid_ghost","k_sis_relax","k_sis_xrelax","k_sis_yrelax","k_nhs_relax",
                                                   "k_sis_dset","k_sis_djac","k_sis_dfin","k_sis_solid_ghost_p","k_sil_sum2a","k_nhs_rows_f","k_nhs_pre_br","k_nhs_pre_zb","k_nhs_pack","k_nhs_smooth_p","k_sfl_solid_ghost_e","k_sfl_solid_ghost_ep","k_sfl_outlevel","k_sfl_relax_eta","k_sfl_relax_mom",
                                                   "k_sfx_begin","k_sfx_wxface","k_sfx_wyface","k_sfx_act","k_sfx_grad","k_sfx_hx","k_sfx_hy","k_sfx_sneu","k_sfx_sneu1","k_sfx_ld","k_sfx_disp","k_sfx_wmom","k_sfx_wghost","k_sfx_wghost1","k_sfx_whx","k_sfx_why","k_sfx_quad","k_sfx_phi","k_sfx_rows","k_sfx_res","k_sfx_pupd","k_sfx_corr","k_sfx_vel","k_sfx_dryw","k_sfx_dtd","k_sfx_prelax","k_sfx_dadd","k_sfx_cgini","k_sfx_cgsave","k_nhs_gini","k_nhs_givens","k_nhs_ysolve","k_nhs_adds","k_sfx_copy","k_sfx_copyb","k_sfl_gen_eta","k_sfl_gen_mom","k_sis_gen_eta","k_sis_gen_mom","k_sfl_outrestore","k_nhs_cvec","k_sil_coarse","k_sil_sums","k_nhs_coarse","k_sis_wd_back","k_sil_mask","k_sil_pupdm","k_sis_max","k_sis_mcell","k_sis_mgrad","k_sil_xcp","k_sil_xcpb","k_sil_xfpp","k_sil_xsum","k_sil_apm","k_sil_sums2","k_sil_smooth01","k_sis_guess","k_sfx_brk","k_sfx_brkend","k_sis_gwave","k_sfx_wvf","k_sis_hull","k_sfx_wvj","k_sis_jump",
                                                   "k_sis_struc_f","k_sis_struc_c","k_sis_struc_u","k_sis_struc_q",
                                                   "k_stu_grad","k_stu_alg","k_stu_dexp","k_stu_dcurv","k_stu_dcset","k_stu_src","k_stu_rate","k_stu_rmax1","k_stu_rmax2","k_stu_row","k_stu_rb","k_stu_visc","k_stu_red",
                                                   "k_sgs_xface","k_sgs_yface","k_sgs_src","k_sgs_xvel","k_sgs_yvel","k_sgs_xasm","k_sgs_yasm","k_sgs_rows","k_sgs_count","k_sgs_eta","k_sgs_xuf","k_sgs_yuf","k_sgs_struc","k_sgs_cell","k_sfl_hsink","k_sfl_qout","k_sfl_hadd"};

#endif
