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

#ifndef NHFLOW_DEVICE_KERNELS_SI_H_
#define NHFLOW_DEVICE_KERNELS_SI_H_

//  The hydrostatic semi-implicit step of NHFLOW on a device (N 60 with A 510 12/13; nhflow_device_si.cpp): the parts of
//  nhflow_momentum_SI on one grid in the form of the blocks (tp2: two passes, the first an estimate of the transport of the
//  step; the non-orthogonal part of the face gradients explicit, A 539 1).  Written in the same subset of C++ and MSL as
//  nhflow_device_kernels.h (stringified into nhf_kernel_source_si for the Metal GPU).  The 2D eta system is solved by the
//  host (si_eta2D::solve_wetdry of the CPU object) from ax, ay, rhsW, bdiag of the device.
//
//    nhk_sfdep   face_depth: the depth of the x- and y-faces (Hx, Hy), open above A 544
//    nhk_sqini   the first step: the layer face discharges from the cells (si_begin, !qini)
//    nhk_sfric   friction: the implicit log-law bed friction of the faces and cells (A 519 1); bdiag = 0
//    nhk_smlf    mlflux_faces: the mean depth of the gravity term between two wet deep cells
//    nhk_sbcw    bc_setup: the boundary faces of the domain edges (walls: closed)
//    nhk_scopy   copies (and zeros) of arrays: the state of t^n, Q^n, the corrector of the second pass
//    nhk_svel    si_stage_vel: the velocities of a predictor stage on the depth of t^n (desingularised below A 546)
//    nhk_sadvx   advection: the x-face fluxes of U, V, W with the layer transport T (WENO face values upwind of T)
//    nhk_sadvy   ... the y-faces
//    nhk_srhs    si_stage_rhs: the divergence of the fluxes, the horizontal diffusion, the stage update
//    nhk_spend   si_predictor_end: the cell predictor to the faces (UHD, VHD)
//    nhk_sasmx   si_assemble: the column of an x-face, the explicit column discharge, the coefficient of the eta system
//    nhk_sasmy   ... of a y-face
//    nhk_srhsw   si_rhs: the right-hand side of the eta system, the initial guess
//    nhk_sfupx   face_update: the layer face discharges of the x-faces from eta^{n+1}
//    nhk_sfupy   ... of the y-faces
//    nhk_stx     the layer transport of the step, theta Q^{n+1} + (1 - theta) Q^n
//    nhk_seta    eta_update: WL^{n+1} from the divergence of the layer transport, eta, deta/dt
//    nhk_scell   cell_update: the cell momenta (gravity term from the open faces, column operator)
//    nhk_srz     rz_targets: the rates and targets of the relaxation zones (A 505 1); relax: the zones after the solve (A 505 0)
//    nhk_srzf    relax: the layer face discharges in the zones
//    nhk_scup    curv_corr_update: the non-orthogonal part of the gradient from the solve before; nhk_sdry dry_level
//    nhk_tlf     nh_begin: the face depths at t^{n+1/2} (the second-order time levels of one grid, tl2)
//    nhk_tlm     mid_depths: those of the gravity term in the second pass, from eta^{n+1} of the estimate
//    nhk_tlo     nh_begin: omega at t^{n+1/2}
//    nhk_tlc     ho_begin: the cells of the fourth-order stencils
//    nhk_tld     omega_step: deta/dt of the transport of the estimate
//    nhk_tla     finish: the acceleration of the implicit part of the step
//    nhk_tlw     wall_sides: the open boundary faces of the step
//    nhk_sred    the time step of nhflow_timestep_SI: per row the smallest advective limit (and the maxima)
//
//  The geometry of a column (24 numbers, nhf_sgeo, from the CPU's own functions at the start): 0, 1 the normal distance
//  of the centres across face i+1/2, j+1/2 (fdn), 2, 3 the face lengths (flen), 4 the area (carea), 5 .. 8 the unit
//  normals of the two faces (fnorm), 9 .. 12 the non-orthogonal vectors (sflow_curv::kvec), 13, 14 x, y of the centre
//  of i+1 minus that of i, 15, 16 of j+1 minus j, 17 .. 20 the coefficients of the compact Laplacian (lapcoef),
//  21, 22 1/width1, 1/width2 (the curvilinear advective limit), 23 sflow_curv::inv2.

#define NHF_SG 24
#define NHF_SKZ 32

#define NHF_DEVICE_SOURCE_SI(...)                                            \
    static const char *const nhf_kernel_source_si = #__VA_ARGS__;            \
    namespace nhk32 { __VA_ARGS__ }                                          \
    namespace nhk64 { __VA_ARGS__ }

NHF_DEVICE_SOURCE_SI(

NHF_INL sfr nhf_sg(const device sfr *F, int g0, int q, int m)
{
    return F[g0 + 24*q + m];
}

//  nhflow_momentum_SI::bed_gamma: the implicit log-law bed friction of the bottom layer, gamma = |u|/(u+^2 dn)
NHF_INL sfr nhf_sgam(sfr ut, sfr dn, sfr ks)
{
    if(ks<=0.0f)
    ks = 0.0001f;

    sfr z0 = 0.5f*dn;

    if(30.0f*z0<ks)
    z0 = ks/30.0f;

    const sfr uplus = 2.5f*nhf_max(1.0f,nhf_log(30.0f*(z0/ks)));

    return dn>1.0e-12f ? ut/(uplus*uplus*dn) : 0.0f;
}

//  col_coef (the flux form): the vertical diffusion and the vertical advection of a face (the mean of the two columns
//  f1, f2 of omega) or a cell (f1 = f2); nu the layer viscosities.  The implicit part of the advection: all of it (thv 1),
//  half of it with the second-order time levels (P.si 16: thv 1/2, the explicit half by nhf_sadvr with va, 3 x 32 numbers:
//  the coefficients of the layer above, the layer below and the rest of the diagonal)
NHF_INL void nhf_scoef(const nhf_par P, const device sfr *om, int f1, int f2, sfr h, const thread sfr *nu,
                       const device sfr *dzn, const device sfr *dzp, thread sfr *cu, thread sfr *cl, thread sfr *cd,
                       thread sfr *va)
{
    const int K = P.knoz;
    const sfr thv = (P.si&16)!=0 ? 0.5f : 1.0f;
    const sfr hh = nhf_max(h,P.a544);
    const sfr s2 = 1.0f/(hh*hh);
    const int mg = P.mg;

    for(int q=0; q<K; ++q)
    {
    cu[q] = q<K-1 ? P.dt*0.5f*(nu[q]+nu[q+1])*s2/(dzp[q+mg]*dzn[q+mg]) : 0.0f;
    cl[q] = q>0 ? P.dt*0.5f*(nu[q]+nu[q-1])*s2/(dzp[q-1+mg]*dzn[q+mg]) : 0.0f;

    const sfr a = P.dt/(dzn[q+mg]*hh);
    const sfr ot = (q+1<=0 || q+1>=K) ? 0.0f : 0.5f*(om[f1+q+1] + om[f2+q+1]);
    const sfr ob = (q<=0 || q>=K) ? 0.0f : 0.5f*(om[f1+q] + om[f2+q]);

    // col_vadv_central: the interface values between the layer centres, blended to upwind from the vertical Courant
    // number 1/2
    const sfr dq = dzn[q+mg];
    sfr wt = 0.5f, wb = 0.5f;

    if(q<K-1)
    wt = dzn[q+1+mg]/(dq + dzn[q+1+mg]);

    if(q>0)
    wb = dq/(dzn[q-1+mg] + dq);

    const sfr bt = nhf_max(0.0f,nhf_min(1.0f,2.0f - 2.0f*a*nhf_abs(ot)));
    const sfr bb = nhf_max(0.0f,nhf_min(1.0f,2.0f - 2.0f*a*nhf_abs(ob)));

    const sfr ctq =  (1.0f-bt)*nhf_max(ot,0.0f)  + bt*ot*wt;
    const sfr ctp = -(1.0f-bt)*nhf_max(-ot,0.0f) + bt*ot*(1.0f-wt);
    const sfr cbm =  (1.0f-bb)*nhf_max(ob,0.0f)  + bb*ob*wb;
    const sfr cbq = -(1.0f-bb)*nhf_max(-ob,0.0f) + bb*ob*(1.0f-wb);

    const sfr vau = -a*ctp;
    const sfr val =  a*cbm;
    const sfr vad =  a*(ctq - cbq) - vau - val;

    cu[q] += thv*vau;
    cl[q] += thv*val;
    cd[q] = thv*vad;
    va[q] = vau;
    va[32+q] = val;
    va[64+q] = vad;
    }
}

//  col_adv_rhs: the explicit half of the vertical advection, b -= (1 - thv) dt V x0
NHF_INL void nhf_sadvr(int K, const thread sfr *va, const thread sfr *x0, thread sfr *b)
{
    for(int q=0; q<K; ++q)
    {
    sfr v = (va[q] + va[32+q] + va[64+q])*x0[q];
    if(q<K-1) v -= va[q]*x0[q+1];
    if(q>0) v -= va[32+q]*x0[q-1];
    b[q] -= 0.5f*v;
    }
}

//  ho_face: the four cells of the stencil of the face between q and q+st are wet deep cells (hoC)
NHF_INL bool nhf_shof(const device sfr *hoC, int q, int st)
{
    return hoC[q-st]>0.5f && hoC[q]>0.5f && hoC[q+st]>0.5f && hoC[q+2*st]>0.5f;
}

//  col_solve: the tridiagonal column, the Thomas algorithm
NHF_INL void nhf_ssolve(int K, const thread sfr *cu, const thread sfr *cl, const thread sfr *cd, sfr dtgam,
                        const thread sfr *b, thread sfr *x, thread sfr *cp)
{
    sfr diag = 1.0f + cu[0] + cl[0] + cd[0] + dtgam;
    cp[0] = -cu[0]/diag;
    x[0] = b[0]/diag;

    for(int q=1; q<K; ++q)
    {
    diag = 1.0f + cu[q] + cl[q] + cd[q] + cl[q]*cp[q-1];
    cp[q] = -cu[q]/diag;
    x[q] = (b[q] + cl[q]*x[q-1])/diag;
    }

    for(int q=K-2; q>=0; --q)
    x[q] -= cp[q]*x[q+1];
}

//  col_nu: the layer viscosities of a column or the mean of two (VISC + EV), 0 without the diffusion
NHF_INL void nhf_snu(const nhf_par P, const device sfr *vis, const device sfr *ev, int c1, int c2, thread sfr *nu)
{
    for(int k=0; k<P.knoz; ++k)
    {
    if((P.si&2)==0)
    nu[k] = 0.0f;
    else
    {
    const sfr n1 = vis[c1+k] + ev[c1+k];
    const sfr n2 = vis[c2+k] + ev[c2+k];
    nu[k] = 0.5f*(n1 + n2);
    }
    }
}

//  cgrad: the cell gradient of eta from the centres of the wet neighbours (sflow_curv::grad5 where an index direction
//  has no fluid neighbour on either side); fs4, wet bytes
NHF_INL void nhf_scgrad(const nhf_par P, const device sfr *F, int g0, const device sfr *f, const device nhf_u8 *fs4,
                        const device nhf_u8 *wet, int i, int j, thread sfr &fx, thread sfr &fy)
{
    const int q = nhf_s(P,i,j);
    const int jm = P.jmax;

    const bool inE = fs4[q+jm]>0, inW = fs4[q-jm]>0, inN = fs4[q+1]>0, inS = fs4[q-1]>0;
    const bool wtE = inE && wet[q+jm]==1, wtW = inW && wet[q-jm]==1, wtN = inN && wet[q+1]==1, wtS = inS && wet[q-1]==1;

    // x, y of the centre of i+1 minus i (dE), of i minus i-1 (dW), of j+1 minus j (dN), of j minus j-1 (dS)
    const sfr dEx = nhf_sg(F,g0,q,13), dEy = nhf_sg(F,g0,q,14);
    const sfr dWx = nhf_sg(F,g0,q-jm,13), dWy = nhf_sg(F,g0,q-jm,14);
    const sfr dNx = nhf_sg(F,g0,q,15), dNy = nhf_sg(F,g0,q,16);
    const sfr dSx = nhf_sg(F,g0,q-1,15), dSy = nhf_sg(F,g0,q-1,16);

    sfr xe, ye, fe, xn, yn, fn;

    if((!inE && !inW) || (!inN && !inS))
    {
    // sflow_curv::grad: central over two cells with the values of the ghost cells
    xe = dEx + dWx;
    ye = dEy + dWy;
    xn = dNx + dSx;
    yn = dNy + dSy;
    fe = f[q+jm] - f[q-jm];
    fn = f[q+1] - f[q-1];
    }
    else
    {
    if(wtE || wtW)
    {
    xe = (wtE ? dEx : 0.0f) + (wtW ? dWx : 0.0f);
    ye = (wtE ? dEy : 0.0f) + (wtW ? dWy : 0.0f);
    fe = f[wtE ? q+jm : q] - f[wtW ? q-jm : q];
    }
    else
    {
    xe = (inE ? dEx : 0.0f) + (inW ? dWx : 0.0f);
    ye = (inE ? dEy : 0.0f) + (inW ? dWy : 0.0f);
    fe = 0.0f;
    }

    if(wtN || wtS)
    {
    xn = (wtN ? dNx : 0.0f) + (wtS ? dSx : 0.0f);
    yn = (wtN ? dNy : 0.0f) + (wtS ? dSy : 0.0f);
    fn = f[wtN ? q+1 : q] - f[wtS ? q-1 : q];
    }
    else
    {
    xn = (inN ? dNx : 0.0f) + (inS ? dSx : 0.0f);
    yn = (inN ? dNy : 0.0f) + (inS ? dSy : 0.0f);
    fn = 0.0f;
    }
    }

    const sfr det = xe*yn - ye*xn;

    if(nhf_abs(det)>0.0f)
    {
    fx = (fe*yn - ye*fn)/det;
    fy = (xe*fn - fe*xn)/det;
    }
    else
    fx = fy = 0.0f;
}

//  fcorr: the non-orthogonal part of the normal gradient of face dir of column (i,j), k.grad(f)/L with the mean of the
//  cell gradients (0 on a Cartesian grid and on an orthogonal one)
NHF_INL sfr nhf_sfcorr(const nhf_par P, const device sfr *F, int g0, const device sfr *f, const device nhf_u8 *fs4,
                       const device nhf_u8 *wet, int dir, int i, int j)
{
    if(P.cv<0 || (P.si&4)==0)
    return 0.0f;

    const int q = nhf_s(P,i,j);
    const sfr kx = nhf_sg(F,g0,q,dir==1 ? 9 : 11);
    const sfr ky = nhf_sg(F,g0,q,dir==1 ? 10 : 12);

    sfr fx1, fy1, fx2, fy2;
    nhf_scgrad(P,F,g0,f,fs4,wet,i,j,fx1,fy1);

    if(dir==1)
    nhf_scgrad(P,F,g0,f,fs4,wet,i+1,j,fx2,fy2);
    else
    nhf_scgrad(P,F,g0,f,fs4,wet,i,j+1,fx2,fy2);

    const sfr l = nhf_sg(F,g0,q,dir==1 ? 2 : 3);

    return l>0.0f ? 0.5f*(kx*(fx1+fx2) + ky*(fy1+fy2))/l : 0.0f;
}

//  ------------------------------------------------------------------------------------------------------ step_depth
//  the largest depth of a face over a steep bed step (nhflow_momentum_SI::step_depth): el, er the levels, dl, dr the still
//  water depths of the two columns, dn their distance
NHF_INL sfr nhf_sstep(sfr el, sfr er, sfr dl, sfr dr, sfr dn)
{
    if(nhf_abs(dl-dr)<=0.5f*dn)
    return 1.0e20f;

    return 1.5f*nhf_max(nhf_max(el,er) + nhf_min(dl,dr),0.0f);
}

//  ------------------------------------------------------------------------------------------------------ face_depth
//  i 0..knox-1, j 0..knoy-1: the x-face i+1/2 (i < knox - ulast, flagslice1 > 0), the y-face j+1/2 (j < knoy - vlast,
//  flagslice2 > 0)
//  a: [0] Hx, [1] Hy, [2] WL, [3] eta, [4] depth, [5] qx, [6] qy; b: [7] flagslice4 > 0, [8] wet, [9] flagslice1 > 0,
//  [10] flagslice2 > 0; a: [11] the geometry
NHF_INL sfr nhf_sface(const nhf_par P, const device sfr *F, const device nhf_u8 *B, int q, int r, sfr qf, sfr dn)
{
    const device sfr *WL = F + P.a[2];
    const device sfr *eta = F + P.a[3];
    const device sfr *dep = F + P.a[4];
    const device nhf_u8 *fs4 = B + P.a[7];
    const device nhf_u8 *wet = B + P.a[8];

    if(!(fs4[q]>0 && fs4[r]>0))
    return -1.0f;

    const int wL = wet[q], wR = wet[r];
    sfr h;

    if(wL==1 && wR==1)
    {
    const sfr df = (P.a548==1 || (P.a548==2 && nhf_min(WL[q],WL[r])<10.0f*P.a544)) ? nhf_min(dep[q],dep[r]) : 0.5f*(dep[q] + dep[r]);
    sfr eu;

    if((P.si&1)!=0 && qf>1.0e-12f)
    eu = eta[q];
    else
    if((P.si&1)!=0 && qf<-1.0e-12f)
    eu = eta[r];
    else
    eu = nhf_max(eta[q],eta[r]);

    h = nhf_min(eu + df,nhf_sstep(eta[q],eta[r],dep[q],dep[r],dn));
    }

    else
    if(wL==1 || wR==1)
    h = (wL==1 ? eta[q] : eta[r]) + nhf_min(dep[q],dep[r]);

    else
    h = 0.0f;

    return h>P.a544 ? h : 0.0f;
}

NHF_INL void nhk_sfdep(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);

    if(i<P.knox-P.ulast && B[P.a[9]+q]>0)
    {
    const sfr h = nhf_sface(P,F,B,q,q+P.jmax,F[P.a[5]+q],nhf_sg(F,P.a[11],q,0));
    F[P.a[0]+q] = h<0.0f ? 0.0f : h;
    }

    if(P.jdir==1 && j<P.knoy-P.vlast && B[P.a[10]+q]>0)
    {
    const sfr h = nhf_sface(P,F,B,q,q+1,F[P.a[6]+q],nhf_sg(F,P.a[11],q,1));
    F[P.a[1]+q] = h<0.0f ? 0.0f : h;
    }
}

//  ---------------------------------------------------------------------------------------------- the first step
//  the layer face discharges from the cell values where the face is open: i, j as nhk_sfdep
//  a: [0] Hx, [1] Hy, [2] UH, [3] VH, [4] Qx, [5] Qy, [6] qx, [7] qy, [8] DZN, [9] the geometry; b: [10] flagslice1 > 0,
//  [11] flagslice2 > 0
NHF_INL void nhk_sqini(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);
    const int c = nhf_c(P,i,j,0);
    const device sfr *UH = F + P.a[2];
    const device sfr *VH = F + P.a[3];
    const device sfr *dzn = F + P.a[8];
    const int g0 = P.a[9];

    if(i<P.knox-P.ulast && B[P.a[10]+q]>0)
    {
    const sfr nx = nhf_sg(F,g0,q,5), ny = nhf_sg(F,g0,q,6);
    sfr s = 0.0f;

        if(F[P.a[0]+q]>0.0f)
        for(int k=0; k<P.knoz; ++k)
        {
        const sfr Q = 0.5f*(UH[c+k] + UH[c+k+P.sjk])*nx + 0.5f*(VH[c+k] + VH[c+k+P.sjk])*ny*P.ydir;
        F[P.a[4]+c+k] = Q;
        s += dzn[k+P.mg]*Q;
        }

    F[P.a[6]+q] = s;
    }

    if(P.jdir==1 && j<P.knoy-P.vlast && B[P.a[11]+q]>0)
    {
    const sfr nx = nhf_sg(F,g0,q,7), ny = nhf_sg(F,g0,q,8);
    sfr s = 0.0f;

        if(F[P.a[1]+q]>0.0f)
        for(int k=0; k<P.knoz; ++k)
        {
        const sfr Q = 0.5f*(UH[c+k] + UH[c+k+P.kmax])*nx + 0.5f*(VH[c+k] + VH[c+k+P.kmax])*ny;
        F[P.a[5]+c+k] = Q;
        s += dzn[k+P.mg]*Q;
        }

    F[P.a[7]+q] = s;
    }
}

//  ------------------------------------------------------------------------------------------------------- friction
//  i 0..knox-1, j 0..knoy-1: gmx, gmy of the faces (as nhk_sfdep), gmc of the cell (flagslice4 > 0); bdiag = 0
//  a: [0] gmx, [1] gmy, [2] gmc, [3] Hx, [4] Hy, [5] Qx, [6] Qy, [7] U, [8] V, [9] ks, [10] WL, [11] DZN, [12] the
//  geometry, [13] bdiag; b: [14] flagslice1 > 0, [15] flagslice2 > 0, [16] flagslice4 > 0, [17] wet
NHF_INL void nhk_sfric(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);
    const int c = nhf_c(P,i,j,0);
    const device sfr *U = F + P.a[7];
    const device sfr *V = F + P.a[8];
    const device sfr *ks = F + P.a[9];
    const int g0 = P.a[12];
    const bool on = (P.si&8)!=0;
    const sfr ds0 = F[P.a[11]+P.mg];

    if(i<P.knox-P.ulast && B[P.a[14]+q]>0)
    {
    sfr gm = 0.0f;
    const sfr H = F[P.a[3]+q];

        if(on && H>0.0f)
        {
        const sfr nx = nhf_sg(F,g0,q,5), ny = nhf_sg(F,g0,q,6);
        const sfr un = F[P.a[5]+c]/H;
        const sfr ut = (-ny*0.5f*(U[c] + U[c+P.sjk]) + nx*0.5f*(V[c] + V[c+P.sjk]))*P.ydir;
        gm = nhf_sgam(nhf_sqrt(un*un + ut*ut),ds0*H,0.5f*(ks[q] + ks[q+P.jmax]));
        }

    F[P.a[0]+q] = gm;
    }

    if(P.jdir==1 && j<P.knoy-P.vlast && B[P.a[15]+q]>0)
    {
    sfr gm = 0.0f;
    const sfr H = F[P.a[4]+q];

        if(on && H>0.0f)
        {
        const sfr nx = nhf_sg(F,g0,q,7), ny = nhf_sg(F,g0,q,8);
        const sfr un = F[P.a[6]+c]/H;
        const sfr ut = -ny*0.5f*(U[c] + U[c+P.kmax]) + nx*0.5f*(V[c] + V[c+P.kmax]);
        gm = nhf_sgam(nhf_sqrt(un*un + ut*ut),ds0*H,0.5f*(ks[q] + ks[q+1]));
        }

    F[P.a[1]+q] = gm;
    }

    if(B[P.a[16]+q]>0)
    {
    sfr gm = 0.0f;
    const sfr wl = F[P.a[10]+q];

        if(on && B[P.a[17]+q]==1 && wl>P.a544)
        {
        const sfr un = U[c];
        const sfr ut = V[c]*P.ydir;
        gm = nhf_sgam(nhf_sqrt(un*un + ut*ut),ds0*wl,ks[q]);
        }

    F[P.a[2]+q] = gm;
    F[P.a[13]+q] = 0.0f;
    }
}

//  ---------------------------------------------------------------------------------------------------- mlflux_faces
//  a: [0] Hx, [1] Hy, [2] WL; b: [3] flagslice4 > 0, [4] wet, [5] flagslice1 > 0, [6] flagslice2 > 0; a: [7] eta,
//  [8] depth, [9] the geometry
NHF_INL bool nhf_sdeep(const nhf_par P, const device sfr *F, const device nhf_u8 *B, int q)
{
    return B[P.a[3]+q]>0 && B[P.a[4]+q]==1 && F[P.a[2]+q]>P.a545;
}

NHF_INL void nhk_smlf(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);
    const device sfr *WL = F + P.a[2];
    const device sfr *eta = F + P.a[7];
    const device sfr *dep = F + P.a[8];

    if(i<P.knox-P.ulast && B[P.a[5]+q]>0)
    {
    if((P.si&1024)!=0)
    F[P.a[10]+q] = -1.0f;

    if(F[P.a[0]+q]>0.0f && nhf_sdeep(P,F,B,q) && nhf_sdeep(P,F,B,q+P.jmax))
    {
    const sfr hm = 0.5f*(WL[q] + WL[q+P.jmax]);
    const sfr hs = nhf_sstep(eta[q],eta[q+P.jmax],dep[q],dep[q+P.jmax],nhf_sg(F,P.a[9],q,0));
    F[P.a[0]+q] = nhf_min(hm,hs);

    if((P.si&1024)!=0 && hs<hm)
    F[P.a[10]+q] = hs;
    }
    }

    if(P.jdir==1 && j<P.knoy-P.vlast && B[P.a[6]+q]>0)
    {
    if((P.si&1024)!=0)
    F[P.a[11]+q] = -1.0f;

    if(F[P.a[1]+q]>0.0f && nhf_sdeep(P,F,B,q) && nhf_sdeep(P,F,B,q+1))
    {
    const sfr hm = 0.5f*(WL[q] + WL[q+1]);
    const sfr hs = nhf_sstep(eta[q],eta[q+1],dep[q],dep[q+1],nhf_sg(F,P.a[9],q,1));
    F[P.a[1]+q] = nhf_min(hm,hs);

    if((P.si&1024)!=0 && hs<hm)
    F[P.a[11]+q] = hs;
    }
    }
}

//  --------------------------------------------------------------------------------------- the second-order time levels
//  nh_begin, the faces: the face depth of the mass flux hMx, hMy between two wet deep cells (WL of the upwind cell of t^n
//  extrapolated to the face, minmod) and the depth of the gravity term at t^{n+1/2} (P.r[42] = dt/dt_old)
//  a: [0] Hx, [1] Hy, [2] WL; b: [3] flagslice4 > 0, [4] wet, [5] flagslice1 > 0, [6] flagslice2 > 0; a: [7] eta,
//  [8] depth, [9] the geometry, [10] hMx, [11] hMy, [12] qx, [13] qy, [14] nHxo, [15] nHyo; b: [16] deep
NHF_INL bool nhf_tlw(const nhf_par P, const device nhf_u8 *B, int q)
{
    return B[P.a[3]+q]>0 && B[P.a[4]+q]==1 && B[P.a[16]+q]==1;
}

NHF_INL void nhk_tlf(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);
    const device sfr *WL = F + P.a[2];
    const device sfr *eta = F + P.a[7];
    const device sfr *dep = F + P.a[8];

    for(int d=0; d<2; ++d)
    {
        if(d==0 ? !(i<P.knox-P.ulast && B[P.a[5]+q]>0) : !(P.jdir==1 && j<P.knoy-P.vlast && B[P.a[6]+q]>0))
        continue;

        const int st = d==0 ? P.jmax : 1;
        const sfr h = F[P.a[d]+q];

        if(h>0.0f && nhf_tlw(P,B,q) && nhf_tlw(P,B,q+st) && nhf_tlw(P,B,q-st) && nhf_tlw(P,B,q+2*st))
        {
        const sfr a = F[P.a[12+d]+q]/h>=0.0f ? 1.0f : -1.0f;
        const int u = a>0.0f ? q : q+st;
        const sfr sl = WL[u] - WL[u-st];
        const sfr sr = WL[u+st] - WL[u];
        const sfr gl = sl*sr<=0.0f ? 0.0f : (sl>0.0f ? nhf_min(nhf_abs(sl),nhf_abs(sr)) : -nhf_min(nhf_abs(sl),nhf_abs(sr)));
        F[P.a[10+d]+q] = nhf_min(nhf_max(WL[u] + a*0.5f*gl,P.a544),nhf_sstep(eta[q],eta[q+st],dep[q],dep[q+st],nhf_sg(F,P.a[9],q,d)));
        }

        const sfr ho = F[P.a[14+d]+q];
        if(h>0.0f && ho>0.0f)
        F[P.a[d]+q] = nhf_max(h + 0.5f*P.r[42]*(h - ho),P.a544);
        F[P.a[14+d]+q] = h;
    }
}

//  mid_depths: the depth of the gravity term in the second pass, the mean of t^n and of eta^{n+1} of the estimate
//  a: [0] Hx, [1] Hy, [2] WL (t^n); b: [3] flagslice4 > 0, [4] wet, [5] flagslice1 > 0, [6] flagslice2 > 0; a: [7] eta,
//  [8] depth, [9] the geometry, [10] etaI
NHF_INL void nhk_tlm(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);
    const device sfr *WL = F + P.a[2];
    const device sfr *eta = F + P.a[7];
    const device sfr *dep = F + P.a[8];
    const device sfr *eI = F + P.a[10];

    for(int d=0; d<2; ++d)
    {
        if(d==0 ? !(i<P.knox-P.ulast && B[P.a[5]+q]>0) : !(P.jdir==1 && j<P.knoy-P.vlast && B[P.a[6]+q]>0))
        continue;

        const int s = q + (d==0 ? P.jmax : 1);

        if(!(F[P.a[d]+q]>0.0f) || !nhf_sdeep(P,F,B,q) || !nhf_sdeep(P,F,B,s))
        continue;

        const sfr h0 = eI[q] + dep[q];
        const sfr h1 = eI[s] + dep[s];

        if(!(h0>P.a545 && h1>P.a545))
        continue;

        const sfr hm = 0.5f*(0.5f*(WL[q] + h0) + 0.5f*(WL[s] + h1));

        if(hm<nhf_sstep(eta[q],eta[s],dep[q],dep[s],nhf_sg(F,P.a[9],q,d)))
        F[P.a[d]+q] = hm;
    }
}

//  nh_begin, omega at t^{n+1/2}: item q of the array; P.r[43] the factor of the extrapolation, P.form 1: no level before
//  a: [0] omegaF, [1] nOmP
NHF_INL void nhk_tlo(const nhf_par P, int q, device sfr *F, device nhf_u8 *B, device int *I)
{
    const sfr o = F[P.a[0]+q];
    const sfr v = P.form==1 ? o : F[P.a[1]+q];
    F[P.a[0]+q] = o + P.r[43]*(o - v);
    F[P.a[1]+q] = o;
}

//  ho_begin: the cells of the fourth-order stencils, wet deep cells of Froude number below 0.8 in every layer
//  a: [0] hoC, [1] U, [2] V, [3] WL0; b: [4] flagslice4 > 0, [5] wet, [6] deep
NHF_INL void nhk_tlc(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);
    const int c = nhf_c(P,i,j,0);
    sfr v = (B[P.a[4]+q]>0 && B[P.a[5]+q]==1 && B[P.a[6]+q]==1) ? 1.0f : 0.0f;
    const sfr h = F[P.a[3]+q];

    // the grids of nhflow_amr: the own cells no patch covers (the cells around: the fill after this)
    if(P.a[7]>=0 && B[P.a[7]+q]==0)
    v = 0.0f;

    if(v>0.5f && h>P.a544)
    for(int k=0; k<P.knoz; ++k)
    {
    const sfr a = F[P.a[1]+c+k];
    const sfr b = P.jdir==1 ? F[P.a[2]+c+k] : 0.0f;

    if(a*a + b*b > sfr(64)/sfr(100)*P.g*h)
    v = 0.0f;
    }

    F[P.a[0]+q] = v;
}

//  omega_step: deta/dt of the layer transport of the estimate pass
//  a: [0] Tx, [1] Ty, [2] deta/dt, [3] DZN, [4] DXN, [5] DYN, [6] the geometry; b: [7] flagslice4 > 0
NHF_INL sfr nhf_sdiv(const nhf_par P, const device sfr *F, int g0, const device sfr *fx, const device sfr *fy, int n, int q,
                     sfr dxn, sfr dyn);

NHF_INL void nhk_tld(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);

    if(B[P.a[7]+q]==0)
    return;

    const int c = nhf_c(P,i,j,0);
    sfr s = 0.0f;

    for(int k=0; k<P.knoz; ++k)
    s += F[P.a[3]+k+P.mg]*nhf_sdiv(P,F,P.a[6],F+P.a[0],F+P.a[1],c+k,q,F[P.a[4]+i+P.mg],F[P.a[5]+j+P.mg]);

    F[P.a[2]+q] = -s;
}

//  finish: the acceleration of the implicit part of the step, (u^{n+1} - UH*/WL^{n+1})/dt
//  a: [0] UH, [1] VH, [2] WH, [3] UHp, [4] VHp, [5] WHp, [6] accU, [7] accV, [8] accW, [9] WL, [10] WL0; b: [11] flag4, [12] wet
NHF_INL void nhk_tla(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int k = g%P.nk + P.k0;
    const int j = (g/P.nk)%P.nj + P.j0;
    const int i = g/(P.nk*P.nj) + P.i0;
    const int n = nhf_c(P,i,j,k);

    if(B[P.a[11]+n]==0)
    return;

    const int q = nhf_s(P,i,j);
    const sfr h1 = F[P.a[9]+q];
    const bool on = B[P.a[12]+q]==1 && h1>10.0f*P.a544 && F[P.a[10]+q]>10.0f*P.a544;

    for(int m=0; m<3; ++m)
    F[P.a[6+m]+n] = (on && !(m==1 && P.jdir!=1)) ? (F[P.a[m]+n]/h1 - F[P.a[3+m]+n]/h1)/P.dt : 0.0f;
}

//  wall_sides: the sides of the cells with an open boundary face are no walls in the step where the face is open
//  i: [0] the faces; a: [1] the numbers of the step of the faces, [2] the walls (4 per column: x-, x+, y-, y+)
NHF_INL void nhk_tlw(const nhf_par P, int e, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device int *L = I + P.a[0] + 10*e;

    if(L[8]==0)
    return;

    const int side = L[7]==1 ? 0 : (L[7]==4 ? 1 : (L[7]==3 ? 2 : 3));
    F[P.a[2]+4*nhf_s(P,L[3],L[4])+side] = F[P.a[1]+5*e]!=0.0f ? 0.0f : 1.0f;
}

//  ------------------------------------------------------------------------------------------------ boundary faces
//  bc_setup: one work item per boundary face of the edges (ghostcell gcbsl4, in its order)
//  i: [0] per face 10 numbers: fi, fj, 1 x 2 y, i, j (the interior cell), gi, gj (the first ghost cell), cs, the type
//  (0 wall, 1 discharge, 2 level, 3 Riemann, 4 Flather), s (+1 / -1: the inward normal in the face direction)
//  a: [1] Hx, [2] Hy, [3] alx, [4] aly, [5] gmx, [6] gmy, [7] ax, [8] ay, [9] kx, [10] ky, [11] qxE, [12] qyE, [13] gx0,
//  [14] gy0, [15] qx, [16] qy, [17] Qx, [18] Qy, [19] the static numbers of the faces (dxp, dxn, ds, nx, ny), [20] the
//  numbers of the step (active, qin, A, B, the part of bdiag), [21] its layers (Qg, wo, ug, vg, wg; K each), [22] U, [23] V,
//  [24] W, [25] WL0, [26] eta0, [27] WLb, [28] etaB (the ghost level of fsfinflow_nhflow), [29] depth, [30] UH0, [31] VH0,
//  [32] etaI, [33] ks, [34] DZN; b: [35] wet
NHF_INL void nhk_sbc(const nhf_par P, int e, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device int *L = I + P.a[0] + 10*e;
    const int fi = L[0], fj = L[1];
    const int x = L[2]==1 ? 0 : 1;
    const int i = L[3], j = L[4], gi = L[5], gj = L[6];
    const int type = L[8];
    const sfr s = sfr(L[9]);
    const int K = P.knoz;
    const int qf = nhf_s(P,fi,fj);
    const int cf = nhf_c(P,fi,fj,0);
    const int q = nhf_s(P,i,j);
    const int c = nhf_c(P,i,j,0);
    const int qg = nhf_s(P,gi,gj);
    const int cg = nhf_c(P,gi,gj,0);
    const device sfr *fs = F + P.a[19] + 5*e;
    device sfr *fd = F + P.a[20] + 5*e;
    device sfr *fl = F + P.a[21] + 5*K*e;
    const device sfr *dzn = F + P.a[34] + P.mg;
    const device sfr *U = F + P.a[22];
    const device sfr *V = F + P.a[23];
    const device sfr *W = F + P.a[24];
    device sfr *Hf = F + P.a[1+x];
    device sfr *qq = F + P.a[15+x];
    device sfr *Qf = F + P.a[17+x];
    const sfr nx = fs[3], ny = fs[4];

    Hf[qf] = 0.0f;
    F[P.a[3+x]+qf] = 1.0f;
    F[P.a[5+x]+qf] = 0.0f;
    F[P.a[7+x]+qf] = 0.0f;
    F[P.a[9+x]+qf] = 0.0f;
    F[P.a[11+x]+qf] = 0.0f;
    F[P.a[13+x]+qf] = 0.0f;

    fd[0] = 0.0f;
    fd[1] = 0.0f;
    fd[2] = 0.0f;
    fd[3] = 0.0f;
    fd[4] = 0.0f;

    // a wall, a dry boundary cell (but for an inflowing discharge): the face is closed
    const sfr hi = F[P.a[25]+q];

    if(type==0 || ((B[P.a[35]+q]==0 || hi<=P.a544) && type!=1))
    {
    qq[qf] = 0.0f;
    for(int k=0; k<K; ++k)
    Qf[cf+k] = 0.0f;
    return;
    }

    const sfr etai = F[P.a[26]+q];
    const sfr hg = F[P.a[27]+qg];
    const bool qini = (P.si&1)!=0;
    sfr ung = 0.0f, uni = 0.0f;

    for(int k=0; k<K; ++k)
    {
    fl[2*K+k] = U[cg+k];
    fl[3*K+k] = V[cg+k]*P.ydir;
    // (a fixed discharge: zero gradient, bc_faces)
    fl[4*K+k] = type==1 ? W[c+k] : W[cg+k];
    fl[k] = 0.0f;
    fl[K+k] = 1.0f;
    ung += dzn[k]*s*(U[cg+k]*nx + V[cg+k]*ny);
    uni += dzn[k]*s*(U[c+k]*nx + V[c+k]*ny);
    }

    if(type==1)
    {
    const sfr h = hg>P.a544 ? hg : hi;
    sfr qin = 0.0f;

        for(int k=0; k<K; ++k)
        {
        fl[k] = s*(U[cg+k]*nx + V[cg+k]*ny)*h;
        qin += dzn[k]*fl[k];
        }

        if(!qini)
        {
        for(int k=0; k<K; ++k)
        Qf[cf+k] = s*fl[k];
        qq[qf] = s*qin;
        }

    fd[1] = qin;
    }

    if(type==3 || type==4)
    {
    // the layer profiles: the inflow of the ghost column, the outflow of the interior (1 where not a profile)
    bool ok = nhf_abs(ung)>1.0e-6f;
    for(int k=0; k<K && ok; ++k)
    {
    fl[k] = s*(U[cg+k]*nx + V[cg+k]*ny)/ung;
    if(fl[k]<0.0f || fl[k]>3.0f)
    ok = false;
    }
    if(!ok)
    for(int k=0; k<K; ++k)
    fl[k] = 1.0f;

    ok = nhf_abs(uni)>1.0e-6f;
    for(int k=0; k<K && ok; ++k)
    {
    fl[K+k] = s*(U[c+k]*nx + V[c+k]*ny)/uni;
    if(fl[K+k]<0.0f || fl[K+k]>3.0f)
    ok = false;
    }
    if(!ok)
    for(int k=0; k<K; ++k)
    fl[K+k] = 1.0f;

        if(type==3)
        {
        const sfr ci = nhf_sqrt(P.g*hi);
        const sfr R = ung + 2.0f*nhf_sqrt(P.g*nhf_max(hg,1.0e-6f));
        fd[3] = nhf_max(3.0f*ci - R, 0.0f);
        fd[2] = hi*(R - 2.0f*ci) + fd[3]*etai;

        // single precision: R - 2 ci without the cancellation of the two speeds of deep water, 2 g (hg - hi) / (cg + ci)
        // with hg - hi the difference of the levels above still water (a[28] the ghost level)
        if(sizeof(sfr)==4 && hg>1.0e-6f)
        {
        const sfr dR = ung + 2.0f*P.g*(F[P.a[28]+qg] - etai)/(nhf_sqrt(P.g*hg) + ci);
        fd[3] = nhf_max(ci - dR, 0.0f);
        fd[2] = hi*dR + fd[3]*etai;
        }
        }

        else
        {
        fd[3] = nhf_sqrt(P.g*hi);
        fd[2] = hi*(ung + nhf_sqrt(P.g/hi)*etai);
        }

        if(!qini)
        {
        sfr sq = 0.0f;
        for(int k=0; k<K; ++k)
        {
        Qf[cf+k] = hi*(U[c+k]*nx + V[c+k]*ny);
        sq += dzn[k]*Qf[cf+k];
        }
        qq[qf] = sq;
        }
    }

    if(type==2)
    {
    const device sfr *dep = F + P.a[29];
    const sfr etab = F[P.a[28]+qg];
    const sfr df = 0.5f*(dep[q] + dep[qg]);

        if(!qini)
        {
        sfr sq = 0.0f;
        for(int k=0; k<K; ++k)
        {
        Qf[cf+k] = F[P.a[30]+c+k]*nx + F[P.a[31]+c+k]*ny;
        sq += dzn[k]*Qf[cf+k];
        }
        qq[qf] = sq;
        }

    const sfr qn = s*qq[qf];
    sfr eu;

    if(qn>1.0e-12f)
    eu = etab;
    else
    if(qn<-1.0e-12f)
    eu = etai;
    else
    eu = nhf_max(etab,etai);

    const sfr h = eu + df;

        if(h<=P.a544)
        {
        qq[qf] = 0.0f;
        for(int k=0; k<K; ++k)
        Qf[cf+k] = 0.0f;
        return;
        }

    Hf[qf] = h;

        if((P.si&8)!=0)
        {
        const sfr un = Qf[cf]/h;
        const sfr ut = (-ny*U[c] + nx*V[c])*P.ydir;
        F[P.a[5+x]+qf] = nhf_sgam(nhf_sqrt(un*un + ut*ut),dzn[0]*h,F[P.a[33]+q]);
        }

    // the boundary value of the face gradients of t^n and t^{n+1} (held over the step)
    F[P.a[32]+qg] = etab;
    F[P.a[13+x]+qf] = s*(etai - etab)/fs[0];
    }

    fd[0] = 1.0f;
}

//  the advection of the open boundary faces: first-order upwind, the inflow with the ghost velocities (one work item per face
//  and layer, the active faces); P.form: 1 the x-faces, 2 the y-faces of the list
//  i: [0] the faces; a: [1] the numbers of the step, [2] its layers, [3] Tx, [4] Ty, [5] U, [6] V, [7] W, [8] FXU, [9] FXV,
//  [10] FXW, [11] FYU, [12] FYV, [13] FYW
NHF_INL void nhk_sadvbc(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int K = P.knoz;
    const int e = g/K;
    const int k = g%K;

    if(F[P.a[1]+5*e]==0.0f)
    return;

    const device int *L = I + P.a[0] + 10*e;
    const int x = L[2]==1 ? 0 : 1;
    const int nf = nhf_c(P,L[0],L[1],k);
    const int nc = nhf_c(P,L[3],L[4],k);
    const sfr s = sfr(L[9]);
    const device sfr *fl = F + P.a[2] + 5*K*e;

    const sfr t = F[P.a[3+x]+nf];
    const bool inw = s*t>0.0f;

    F[P.a[8+3*x]+nf]  = t*(inw ? fl[2*K+k] : F[P.a[5]+nc]);
    F[P.a[9+3*x]+nf]  = t*(inw ? fl[3*K+k] : F[P.a[6]+nc]);
    F[P.a[10+3*x]+nf] = t*(inw ? fl[4*K+k] : F[P.a[7]+nc]);
}

//  si_assemble of the open boundary faces: the column of a level face with the interior predictor, q^E of a discharge face, of a
//  radiating face (A) and its part of bdiag (B)
//  i: [0] the faces; a: [1] the numbers of the step, [2] its layers, [3] the static numbers, [4] Hx, [5] Hy, [6] gmx, [7] gmy,
//  [8] alx, [9] aly, [10] ax, [11] ay, [12] qxE, [13] qyE, [14] gx0, [15] gy0, [16] QAx, [17] QAy, [18] Rx, [19] Ry, [20] UHD,
//  [21] VHD, [22] omegaF, [23] VISC, [24] EV, [25] DZN, [26] DZP
NHF_INL void nhk_sasmbc(const nhf_par P, int e, device sfr *F, device nhf_u8 *B, device int *I)
{
    device sfr *fd = F + P.a[1] + 5*e;
    fd[4] = 0.0f;

    if(fd[0]==0.0f)
    return;

    const device int *L = I + P.a[0] + 10*e;
    const int x = L[2]==1 ? 0 : 1;
    const int type = L[8];
    const sfr s = sfr(L[9]);
    const int qf = nhf_s(P,L[0],L[1]);
    const int cf = nhf_c(P,L[0],L[1],0);
    const int c = nhf_c(P,L[3],L[4],0);
    const device sfr *fs = F + P.a[3] + 5*e;
    const sfr H = F[P.a[4+x]+qf];
    const int K = P.knoz;

    if(type==2 && H>0.0f)
    {
    sfr nu[32], cu[32], cl[32], cd[32], b[32], r[32], cp[32], x0[32], va[96];
    const sfr nx = fs[3], ny = fs[4];
    const device sfr *dzn = F + P.a[25];

    nhf_snu(P,F+P.a[23],F+P.a[24],c,c,nu);
    const int f1 = nhf_f(P,L[3],L[4],0);
    nhf_scoef(P,F+P.a[22],f1,f1,H,nu,dzn,F+P.a[26],cu,cl,cd,va);

    for(int k=0; k<K; ++k)
    b[k] = F[P.a[20]+c+k]*nx + F[P.a[21]+c+k]*ny;

    if((P.si&16)!=0)
    {
    for(int k=0; k<K; ++k)
    x0[k] = F[P.a[27]+c+k]*nx + F[P.a[28]+c+k]*ny;
    nhf_sadvr(K,va,x0,b);
    }

    const sfr dtg = P.dt*F[P.a[6+x]+qf];
    nhf_ssolve(K,cu,cl,cd,dtg,b,r,cp);

    sfr qh = 0.0f;
    for(int k=0; k<K; ++k)
    {
    F[P.a[16+x]+cf+k] = r[k];
    qh += dzn[k+P.mg]*r[k];
    b[k] = 1.0f;
    }

    nhf_ssolve(K,cu,cl,cd,dtg,b,r,cp);

    sfr al = 0.0f;
    for(int k=0; k<K; ++k)
    {
    F[P.a[18+x]+cf+k] = r[k];
    al += dzn[k+P.mg]*r[k];
    }

    F[P.a[8+x]+qf] = al;
    F[P.a[12+x]+qf] = qh - P.dt*P.g*H*al*(1.0f-P.th)*F[P.a[14+x]+qf];
    F[P.a[10+x]+qf] = P.th*P.dt*P.g*P.th*P.dt*al*H/fs[0];
    }

    if(type==1)
    F[P.a[12+x]+qf] = s*fd[1];

    if(type==3 || type==4)
    {
    F[P.a[12+x]+qf] = s*fd[2];
    fd[4] = P.th*P.dt*fd[3]/fs[1];
    }
}

//  bdiag of the cells with open boundary faces: the parts of their faces in the order of the list
//  i: [0] per cell 6 numbers (q, n, the faces); a: [1] the numbers of the step of the faces, [2] bdiag
NHF_INL void nhk_sbcd(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device int *L = I + P.a[0] + 6*g;
    sfr b = 0.0f;

    for(int m=0; m<L[1]; ++m)
    b += F[P.a[1]+5*L[2+m]+4];

    F[P.a[2]+L[0]] = b;
}

//  face_update of the open boundary faces (the active faces)
//  i: [0] the faces; a: [1] the numbers of the step, [2] its layers, [3] the static numbers, [4] Hx, [5] Hy, [6] gx0, [7] gy0,
//  [8] QAx, [9] QAy, [10] Rx, [11] Ry, [12] Qx, [13] Qy, [14] qx, [15] qy, [16] etaI, [17] DZN
NHF_INL void nhk_sfupbc(const nhf_par P, int e, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device sfr *fd = F + P.a[1] + 5*e;

    if(fd[0]==0.0f)
    return;

    const device int *L = I + P.a[0] + 10*e;
    const int x = L[2]==1 ? 0 : 1;
    const int type = L[8];
    const sfr s = sfr(L[9]);
    const int qf = nhf_s(P,L[0],L[1]);
    const int cf = nhf_c(P,L[0],L[1],0);
    const int qi = nhf_s(P,L[3],L[4]);
    const int qg = nhf_s(P,L[5],L[6]);
    const device sfr *fs = F + P.a[3] + 5*e;
    const device sfr *fl = F + P.a[2] + 5*P.knoz*e;
    const device sfr *eI = F + P.a[16];
    const device sfr *dzn = F + P.a[17] + P.mg;
    const int K = P.knoz;
    device sfr *Q = F + P.a[12+x];
    sfr sq = 0.0f;

    if(type==2)
    {
    const sfr H = F[P.a[4+x]+qf];

        if(H>0.0f)
        {
        const sfr G1 = s*(eI[qi] - eI[qg])/fs[0];
        const sfr G = P.dt*P.g*H*(P.th*G1 + (1.0f-P.th)*F[P.a[6+x]+qf]);
        for(int k=0; k<K; ++k)
        {
        Q[cf+k] = F[P.a[8+x]+cf+k] - G*F[P.a[10+x]+cf+k];
        sq += dzn[k]*Q[cf+k];
        }
        }

        else
        for(int k=0; k<K; ++k)
        Q[cf+k] = 0.0f;
    }

    if(type==1)
    for(int k=0; k<K; ++k)
    {
    Q[cf+k] = s*fl[k];
    sq += dzn[k]*Q[cf+k];
    }

    if(type==3 || type==4)
    {
    const sfr qv = s*(fd[2] - fd[3]*eI[qi]);
    // (the coupled system: inflow or outflow as at eta^n, a[18], so that it is linear; after the solve, P.form 1, from this q)
    const bool inw = (P.si&128)!=0 && P.form==0 ? fd[2] - fd[3]*F[P.a[18]+qi]>0.0f : s*qv>0.0f;

        for(int k=0; k<K; ++k)
        {
        Q[cf+k] = qv*(inw ? fl[k] : fl[K+k]);
        sq += dzn[k]*Q[cf+k];
        }
    }

    F[P.a[14+x]+qf] = sq;
}

//  level_ghosts: the ghost level of the radiating and level faces (3 ghost cells, the boundary state of the step)
//  i: [0] the faces; a: [1] the numbers of the step, [2] eta, [3] WL, [4] etaB, [5] WLb
NHF_INL void nhk_slg(const nhf_par P, int e, device sfr *F, device nhf_u8 *B, device int *I)
{
    if(F[P.a[1]+5*e]==0.0f)
    return;

    const device int *L = I + P.a[0] + 10*e;

    if(L[8]==1)
    return;

    const int di = L[5]-L[3], dj = L[6]-L[4];
    const int qg = nhf_s(P,L[5],L[6]);
    const sfr eb = F[P.a[4]+qg];
    const sfr wb = F[P.a[5]+qg];

    for(int m=1; m<=3; ++m)
    {
    const int r = nhf_s(P,L[3]+m*di,L[4]+m*dj);
    F[P.a[2]+r] = eb;
    F[P.a[3]+r] = wb;
    }
}

//  ----------------------------------------------------------------------------------------------------- copies
//  one work item per entry 0 .. n-1 of a block of arrays: a[0] the number of pairs, then dst, src (src -1: 0); with
//  P.form 1 the layer transport dst = theta src + (1 - theta) a[3] (one pair, a[3] the second source)
NHF_INL void nhk_scopy(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    if(P.form==1)
    {
    F[P.a[1]+g] = P.th*F[P.a[2]+g] + (1.0f-P.th)*F[P.a[3]+g];
    F[P.a[4]+g] = P.th*F[P.a[5]+g] + (1.0f-P.th)*F[P.a[6]+g];
    return;
    }

    // (up to four pairs, each with its own constant index: an index known only at run time puts the parameters of the
    // launch into the memory of every thread on the GPU)
    if(P.a[0]>0) F[P.a[1]+g] = P.a[2]>=0 ? F[P.a[2]+g] : 0.0f;
    if(P.a[0]>1) F[P.a[3]+g] = P.a[4]>=0 ? F[P.a[4]+g] : 0.0f;
    if(P.a[0]>2) F[P.a[5]+g] = P.a[6]>=0 ? F[P.a[6]+g] : 0.0f;
    if(P.a[0]>3) F[P.a[7]+g] = P.a[8]>=0 ? F[P.a[8]+g] : 0.0f;
}

//  ------------------------------------------------------------------------------------------------- stage velocities
//  LOOP: a: [0] UHs, [1] VHs, [2] WHs, [3] U, [4] V, [5] W, [6] WL0; b: [7] flag4, [8] wet
NHF_INL void nhk_svel(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int k = g%P.nk + P.k0;
    const int j = (g/P.nk)%P.nj + P.j0;
    const int i = g/(P.nk*P.nj) + P.i0;
    const int n = nhf_c(P,i,j,k);

    if(B[P.a[7]+n]==0)
    return;

    const int q = nhf_s(P,i,j);
    const sfr h = F[P.a[6]+q];

    if(B[P.a[8]+q]==1 && h>P.a544)
    {
        if(h>=P.a546)
        {
        F[P.a[3]+n] = F[P.a[0]+n]/h;
        F[P.a[4]+n] = F[P.a[1]+n]/h*P.ydir;
        F[P.a[5]+n] = F[P.a[2]+n]/h;
        }

        else
        {
        const sfr hv4 = P.a546*P.a546*P.a546*P.a546;
        const sfr r = nhf_sqrt(2.0f)*h/nhf_sqrt(h*h*h*h + hv4);
        F[P.a[3]+n] = r*F[P.a[0]+n];
        F[P.a[4]+n] = r*F[P.a[1]+n]*P.ydir;
        F[P.a[5]+n] = r*F[P.a[2]+n];
        }

        // the second-order time levels: the acceleration of the step up to the time of the stage (P.r[41])
        if(P.r[41]>0.0f)
        {
        F[P.a[3]+n] += P.r[41]*F[P.a[9]+n];
        F[P.a[4]+n] += P.r[41]*F[P.a[10]+n]*P.ydir;
        F[P.a[5]+n] += P.r[41]*F[P.a[11]+n];
        }
    }

    else
    {
    F[P.a[3]+n] = 0.0f;
    F[P.a[4]+n] = 0.0f;
    F[P.a[5]+n] = 0.0f;
    }
}

//  ------------------------------------------------------------------------------------------------------- advection
//  the x-faces i -1 .. knox-1, all j, k: FXU, FXV, FXW = T u_up where the face is open (i < knox - ulast, flagslice1 > 0,
//  Hx > 0; the WENO face values of reconstruct_3D_x where flag1 > 0), else 0 (the boundary faces: nhk_sadvbc)
//  a: [0] U, [1] V, [2] W, [3] Tx, [4] Hx, [5] CX, [6] FXU, [7] FXV, [8] FXW; b: [9] flagslice1 > 0, [10] flag1
NHF_INL void nhk_sadvx(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int k = g%P.nk + P.k0;
    const int j = (g/P.nk)%P.nj + P.j0;
    const int i = g/(P.nk*P.nj) + P.i0;
    const int n = nhf_c(P,i,j,k);
    const int q = nhf_s(P,i,j);

    sfr fu = 0.0f, fv = 0.0f, fw = 0.0f;

    if(i>=0 && i<P.knox-P.ulast && B[P.a[9]+q]>0 && F[P.a[4]+q]>0.0f)
    {
    const sfr t = F[P.a[3]+n];

        // the state on the side the transport comes from
        if(B[P.a[10]+n]>0)
        {
        const device sfr *c = F + P.a[5] + 36*(i + P.mg);
        fu = t*nhf_weno_up(c,F+P.a[0]+n,P.sjk,P.psi,P.eps,t>=0.0f);
        fv = t*nhf_weno_up(c,F+P.a[1]+n,P.sjk,P.psi,P.eps,t>=0.0f);
        fw = t*nhf_weno_up(c,F+P.a[2]+n,P.sjk,P.psi,P.eps,t>=0.0f);
        }
    }

    F[P.a[6]+n] = fu;
    F[P.a[7]+n] = fv;
    F[P.a[8]+n] = fw;
}

//  the y-faces: all i, j -1 .. knoy-1, k; a: as nhk_sadvx with Ty, Hy, CY, FYU, FYV, FYW; b: flagslice2 > 0, flag2
NHF_INL void nhk_sadvy(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int k = g%P.nk + P.k0;
    const int j = (g/P.nk)%P.nj + P.j0;
    const int i = g/(P.nk*P.nj) + P.i0;
    const int n = nhf_c(P,i,j,k);
    const int q = nhf_s(P,i,j);

    sfr fu = 0.0f, fv = 0.0f, fw = 0.0f;

    if(j>=0 && j<P.knoy-P.vlast && B[P.a[9]+q]>0 && F[P.a[4]+q]>0.0f)
    {
    const sfr t = F[P.a[3]+n];

        // the state on the side the transport comes from
        if(B[P.a[10]+n]>0)
        {
        const device sfr *c = F + P.a[5] + 36*(j + P.mg);
        fu = t*nhf_weno_up(c,F+P.a[0]+n,P.kmax,P.psi,P.eps,t>=0.0f);
        fv = t*nhf_weno_up(c,F+P.a[1]+n,P.kmax,P.psi,P.eps,t>=0.0f);
        fw = t*nhf_weno_up(c,F+P.a[2]+n,P.kmax,P.psi,P.eps,t>=0.0f);
        }
    }

    F[P.a[6]+n] = fu;
    F[P.a[7]+n] = fv;
    F[P.a[8]+n] = fw;
}

//  ------------------------------------------------------------------------------------------- the stage of the predictor
//  LOOP: F = sources - div(fluxes) + WL0 div(nu grad u) (wet cells), the output of the stage
//  a: [0] FXU, [1] FXV, [2] FXW, [3] FYU, [4] FYV, [5] FYW, [6] UHs, [7] VHs, [8] WHs, [9] UHo, [10] VHo, [11] WHo,
//  [12] UH0, [13] VH0, [14] WH0, [15] WL0, [16] DXN, [17] DYN, [18] the geometry, [19] U, [20] V, [21] W, [22] VISC,
//  [23] EV, [24] DXP, [25] DYP, [26] the Coriolis parameter of the columns (-1 none); b: [27] flag4, [28] wet,
//  [29] flagslice4 > 0
NHF_INL sfr nhf_sdiv(const nhf_par P, const device sfr *F, int g0, const device sfr *fx, const device sfr *fy, int n, int q,
                     sfr dxn, sfr dyn)
{
    if(P.cv>=0)
    return (fx[n]*nhf_cg(P,F,q,4) - fx[n-P.sjk]*nhf_cg(P,F,q-P.jmax,4)
          + fy[n]*nhf_cg(P,F,q,5) - fy[n-P.kmax]*nhf_cg(P,F,q-1,5))/nhf_cg(P,F,q,6);

    sfr s = (fx[n] - fx[n-P.sjk])/dxn;

    if(P.jdir==1)
    s += (fy[n] - fy[n-P.kmax])/dyn;

    return s;
}

NHF_INL void nhk_srhs(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int k = g%P.nk + P.k0;
    const int j = (g/P.nk)%P.nj + P.j0;
    const int i = g/(P.nk*P.nj) + P.i0;
    const int n = nhf_c(P,i,j,k);

    if(B[P.a[27]+n]==0)
    return;

    const int q = nhf_s(P,i,j);
    const device nhf_u8 *wet = B + P.a[28];
    const sfr dxn = F[P.a[16]+i+P.mg];
    const sfr dyn = F[P.a[17]+j+P.mg];
    const int g0 = P.a[18];

    sfr fu = 0.0f, fv = 0.0f, fw = 0.0f;

    if(wet[q]==1)
    {
    // the Coriolis force (met_forcing::source_nhflow) with the momenta of the stage input
    if(P.a[26]>=0)
    {
    const sfr fc = F[P.a[26]+q];
    fu += fc*F[P.a[7]+n];
    fv -= fc*F[P.a[6]+n];
    }

    // the turbulence model (isource, jsource, ksource): T 33 1 -(2/3) D grad k, the divergence of the extra stresses
    if(P.a[30]>=0 || P.a[31]>=0)
    {
    const device sfr *tc = F + P.a[32];
    const nhf_tgeo G = nhf_tgeo_of(P,F,B+P.a[27],i,j,k,P.a[33],P.a[34],P.a[35],P.a[24],P.a[25],P.a[36],P.a[37],P.a[38],P.a[39],tc);
    sfr tu = 0.0f, tv = 0.0f, tw = 0.0f;
    nhf_tsrc(P,F+(P.a[30]>=0 ? P.a[30] : 0),P.a[30]>=0 ? 1 : 0,F+(P.a[31]>=0 ? P.a[31] : 0),P.a[31]>=0 ? 1 : 0,
             P.imax*P.sjk,G,1,0,G.wl,tc,tu,tv,tw);
    fu += tu;
    fv += tv;
    fw += tw;
    }

    // the sources for the wall sides of the cell term (FSx, FSy)
    if((P.si&16)!=0)
    {
    F[P.a[40]+n] = fu;
    F[P.a[41]+n] = P.jdir==1 ? fv : 0.0f;
    }

    fu -= nhf_sdiv(P,F,g0,F+P.a[0],F+P.a[3],n,q,dxn,dyn);
    if(P.jdir==1)
    fv -= nhf_sdiv(P,F,g0,F+P.a[1],F+P.a[4],n,q,dxn,dyn);
    fw -= nhf_sdiv(P,F,g0,F+P.a[2],F+P.a[5],n,q,dxn,dyn);

    // hdiffusion: WL0 div_h(nu_h grad_h u), the compact Laplacian, no flux through walls and to dry cells
    if((P.si&2)!=0)
    {
    const device sfr *U = F + P.a[19];
    const device sfr *V = F + P.a[20];
    const device sfr *W = F + P.a[21];
    const device sfr *vis = F + P.a[22];
    const device sfr *ev = F + P.a[23];
    const device nhf_u8 *fs4 = B + P.a[29];
    sfr cE, cW, cN, cS;

        if(P.cv>=0)
        {
        cE = nhf_sg(F,g0,q,17);
        cW = nhf_sg(F,g0,q,18);
        cN = nhf_sg(F,g0,q,19);
        cS = nhf_sg(F,g0,q,20);
        }

        else
        {
        cE = 1.0f/(F[P.a[24]+i+P.mg]*dxn);
        cW = 1.0f/(F[P.a[24]+i-1+P.mg]*dxn);
        cN = P.jdir==1 ? 1.0f/(F[P.a[25]+j+P.mg]*dyn) : 0.0f;
        cS = P.jdir==1 ? 1.0f/(F[P.a[25]+j-1+P.mg]*dyn) : 0.0f;
        }

    const sfr nu0 = vis[n] + ev[n];
    sfr du = 0.0f, dv = 0.0f, dw = 0.0f, cc;

        if(fs4[q+P.jmax]>0 && wet[q+P.jmax]==1)
        {
        const int m = n+P.sjk;
        cc = 0.5f*(nu0 + vis[m] + ev[m])*cE;
        du += cc*(U[m] - U[n]);
        dv += cc*(V[m] - V[n]);
        dw += cc*(W[m] - W[n]);
        }

        if(fs4[q-P.jmax]>0 && wet[q-P.jmax]==1)
        {
        const int m = n-P.sjk;
        cc = 0.5f*(nu0 + vis[m] + ev[m])*cW;
        du += cc*(U[m] - U[n]);
        dv += cc*(V[m] - V[n]);
        dw += cc*(W[m] - W[n]);
        }

        if(P.jdir==1)
        {
            if(fs4[q+1]>0 && wet[q+1]==1)
            {
            const int m = n+P.kmax;
            cc = 0.5f*(nu0 + vis[m] + ev[m])*cN;
            du += cc*(U[m] - U[n]);
            dv += cc*(V[m] - V[n]);
            dw += cc*(W[m] - W[n]);
            }

            if(fs4[q-1]>0 && wet[q-1]==1)
            {
            const int m = n-P.kmax;
            cc = 0.5f*(nu0 + vis[m] + ev[m])*cS;
            du += cc*(U[m] - U[n]);
            dv += cc*(V[m] - V[n]);
            dw += cc*(W[m] - W[n]);
            }
        }

    const sfr wl = F[P.a[15]+q];
    fu += wl*du;
    fv += wl*dv*P.ydir;
    fw += wl*dw;
    }

    F[P.a[9]+n] = P.sa*F[P.a[12]+n] + P.sal*(F[P.a[6]+n] + P.dt*fu);
    F[P.a[10]+n] = P.jdir==1 ? P.sa*F[P.a[13]+n] + P.sal*(F[P.a[7]+n] + P.dt*fv) : 0.0f;
    F[P.a[11]+n] = P.sa*F[P.a[14]+n] + P.sal*(F[P.a[8]+n] + P.dt*fw);
    }

    else
    {
    F[P.a[9]+n] = 0.0f;
    F[P.a[10]+n] = 0.0f;
    F[P.a[11]+n] = 0.0f;
    }
}

//  -------------------------------------------------------------------------------------------- hdiffusion_implicit
//  A 512 2 on one grid (nhflow_momentum_SI_hdiff.cpp): the horizontal diffusion of the predictor along the layers, implicit
//  for the velocity u = UH / WL0 (desingularised below A 546), one system per component and layer, W u - sum_f c_f (u_nb - u)
//  = W u* with c_f = dt L_f / dn_f nu_f; Jacobi-preconditioned CG per system, each with its own scalars and its own stop
//  (|r|^2 <= N 44^2 |b|^2); then UH += WL0 (u - u*).  All list launches (n work items); the arrays:
//  [0] X, [1] R, [2] P, [3] A = M p (3 N each: component a at a N), [4] the face coefficients FX, FY (2 N), [5] the diagonal,
//  [6] the scalars of the systems (8 each: bb, rz, alpha, beta, on, -, iterations), [7] the partial sums (3 ns nblk, then
//  3 ns 32 of nhk_hdsum),
//  [8] the geometry of the columns, [9] WL0, [10] VISC, [11] EV (EVH with A 561), [12] UHp, [13] VHp, [14] WHp;
//  b: [16] flagslice4, [17] wet, [18] flagslice1, [19] flagslice2; [20] N, [21] the components, [22] the systems, [23] the
//  parts of the columns (256 each), [24] the mode, [25] the vector of nhk_hdapl (0 X, 1 P); r[0] N 44^2

NHF_INL sfr nhf_hdvel(const nhf_par P, sfr uh, sfr h)
{
    if(h>=P.a546)
    return uh/h;

    const sfr h4 = P.a546*P.a546*P.a546*P.a546;
    return nhf_sqrt(sfr(2.0f))*h/nhf_sqrt(h*h*h*h + h4)*uh;
}

// the input array of component a (0 u, 1 v, 2 w; without v: 0 u, 1 w); P.a only with constant indices (an index that
// is not known when compiling keeps the whole parameter block in the memory of the thread on the GPU: the kernels with
// it took ten times as long)
NHF_INL int nhf_hdcomp(const nhf_par P, int a)
{
    const int c = P.a[21]==3 ? a : (a==0 ? 0 : 2);
    return c==0 ? P.a[12] : (c==1 ? P.a[13] : P.a[14]);
}

// the face coefficients: x-face (i,j)-(i+1,j) and y-face (i,j)-(i,j+1) of every layer, of the columns -1 .. knox-1
NHF_INL void nhk_hdface(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int K = P.knoz;
    const int k = g%K;
    const int c = g/K;
    const int j = c%(P.knoy+1) - 1;
    const int i = c/(P.knoy+1) - 1;
    const int n = nhf_c(P,i,j,k);
    const int q = nhf_s(P,i,j);
    const device nhf_u8 *fs4 = B + P.a[16];
    const device nhf_u8 *wet = B + P.a[17];
    const device sfr *vis = F + P.a[10];
    const device sfr *ev = F + P.a[11];
    const int g0 = P.a[8];
    device sfr *FX = F + P.a[4];
    device sfr *FY = FX + P.a[20];

    sfr fx = 0.0f, fy = 0.0f;

    if(i>=0 && j>=0 && j<P.knoy && i<P.knox-P.ulast && B[P.a[18]+q]>0 && fs4[q]>0 && wet[q]==1 && fs4[q+P.jmax]>0 && wet[q+P.jmax]==1)
    {
    const sfr r = P.dt*nhf_sg(F,g0,q,2)/nhf_sg(F,g0,q,0);
    const int m = n+P.sjk;
    fx = r*sfr(0.5f)*(vis[n] + ev[n] + vis[m] + ev[m]);
    }

    if(P.jdir==1 && i>=0 && j>=0 && i<P.knox && j<P.knoy-P.vlast && B[P.a[19]+q]>0 && fs4[q]>0 && wet[q]==1 && fs4[q+1]>0 && wet[q+1]==1)
    {
    const sfr r = P.dt*nhf_sg(F,g0,q,3)/nhf_sg(F,g0,q,1);
    const int m = n+P.kmax;
    fy = r*sfr(0.5f)*(vis[n] + ev[n] + vis[m] + ev[m]);
    }

    FX[n] = fx;
    FY[n] = fy;
}

// the cells: the diagonal, x0 = u* (0 in a cell that is not active: dry or at or below A 544)
NHF_INL void nhk_hdini(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int K = P.knoz;
    const int k = g%K;
    const int c = g/K;
    const int j = c%P.knoy;
    const int i = c/P.knoy;
    const int n = nhf_c(P,i,j,k);
    const int q = nhf_s(P,i,j);
    const int NN = P.a[20];
    device sfr *X = F + P.a[0];
    device sfr *R = F + P.a[1];
    device sfr *Pv = F + P.a[2];
    device sfr *A = F + P.a[3];
    device sfr *D = F + P.a[5];

    if(B[P.a[16]+q]==0)
    {
    for(int a=0; a<P.a[21]; ++a)
    {
    X[a*NN+n] = 0.0f;
    R[a*NN+n] = 0.0f;
    Pv[a*NN+n] = 0.0f;
    A[a*NN+n] = 0.0f;
    }
    D[n] = 1.0f;
    return;
    }

    const device sfr *FX = F + P.a[4];
    const device sfr *FY = FX + NN;
    const sfr W = nhf_sg(F,P.a[8],q,4);
    D[n] = W + FX[n] + FX[n-P.sjk] + (P.jdir==1 ? FY[n] + FY[n-P.kmax] : sfr(0.0f));

    const sfr h = F[P.a[9]+q];
    const bool act = B[P.a[17]+q]==1 && h>P.a544;

    for(int a=0; a<P.a[21]; ++a)
    {
    X[a*NN+n] = act ? nhf_hdvel(P,F[nhf_hdcomp(P,a)+n],h) : sfr(0.0f);
    Pv[a*NN+n] = 0.0f;
    }
}

// A x of every component: W x + sum_f c_f (x - x_nb) (x: [25] 0 X, 1 P)
NHF_INL void nhk_hdapl(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int K = P.knoz;
    const int k = g%K;
    const int c = g/K;
    const int j = c%P.knoy;
    const int i = c/P.knoy;
    const int q = nhf_s(P,i,j);

    if(B[P.a[16]+q]==0)
    return;

    const int n = nhf_c(P,i,j,k);
    const int NN = P.a[20];
    const device sfr *FX = F + P.a[4];
    const device sfr *FY = FX + NN;
    const sfr d = F[P.a[5]+n];
    const device sfr *x0 = F + (P.a[25]==0 ? P.a[0] : P.a[2]);
    device sfr *A = F + P.a[3];

    for(int a=0; a<P.a[21]; ++a)
    {
    const device sfr *x = x0 + a*NN;
    sfr s = d*x[n] - FX[n]*x[n+P.sjk] - FX[n-P.sjk]*x[n-P.sjk];

        if(P.jdir==1)
        s -= FY[n]*x[n+P.kmax] + FY[n-P.kmax]*x[n-P.kmax];

    A[a*NN+n] = s;
    }
}

// r0 = W x0 - A x0, p0 = r0 / D
NHF_INL void nhk_hdr0(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int K = P.knoz;
    const int k = g%K;
    const int c = g/K;
    const int j = c%P.knoy;
    const int i = c/P.knoy;
    const int q = nhf_s(P,i,j);

    if(B[P.a[16]+q]==0)
    return;

    const int n = nhf_c(P,i,j,k);
    const int NN = P.a[20];
    const sfr W = nhf_sg(F,P.a[8],q,4);
    const sfr d = F[P.a[5]+n];

    for(int a=0; a<P.a[21]; ++a)
    {
    const int m = a*NN+n;
    const sfr r = W*F[P.a[0]+m] - F[P.a[3]+m];
    F[P.a[1]+m] = r;
    F[P.a[2]+m] = r/d;
    }
}

// the partial sums of a system over a part of 256 columns: [24] 0 (b.b, r.r, r.r/D), 1 (p.Ap), 2 (r.r, r.r/D)
NHF_INL void nhk_hdpart(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int nblk = P.a[23];
    const int ns = P.a[22];
    const int s = g%ns;
    const int b = g/ns;
    const int K = P.knoz;
    const int a = s/K;
    const int k = s%K;
    const int NN = P.a[20];
    const int nc = P.knox*P.knoy;
    const int mode = P.a[24];
    const int c1 = (b+1)*256 < nc ? (b+1)*256 : nc;
    const device sfr *X = F + P.a[0] + a*NN;
    const device sfr *R = F + P.a[1] + a*NN;
    const device sfr *Pv = F + P.a[2] + a*NN;
    const device sfr *A = F + P.a[3] + a*NN;
    const device sfr *D = F + P.a[5];
    sfr s0 = 0.0f, s1 = 0.0f, s2 = 0.0f;

    for(int c=b*256; c<c1; ++c)
    {
    const int i = c/P.knoy;
    const int j = c%P.knoy;
    const int q = nhf_s(P,i,j);

        if(B[P.a[16]+q]==0)
        continue;

    const int n = nhf_c(P,i,j,k);

        if(mode==0)
        {
        const sfr bv = nhf_sg(F,P.a[8],q,4)*X[n];
        s0 += bv*bv;
        s1 += R[n]*R[n];
        s2 += R[n]*R[n]/D[n];
        }

        else
        if(mode==1)
        s0 += Pv[n]*A[n];

        else
        {
        s0 += R[n]*R[n];
        s1 += R[n]*R[n]/D[n];
        }
    }

    device sfr *PS = F + P.a[7];
    PS[b*ns + s] = s0;
    PS[(nblk + b)*ns + s] = s1;
    PS[(2*nblk + b)*ns + s] = s2;
}

// the partial sums of a system over the parts b = j, j + 32, ..: 32 sums per system and kind (the work items: the systems
// fastest, then j); out at PS + 3 nblk ns
NHF_INL void nhk_hdsum(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int nblk = P.a[23];
    const int ns = P.a[22];
    const int s = g%ns;
    const int jj = g/ns;
    device sfr *PS = F + P.a[7];
    sfr s0 = 0.0f, s1 = 0.0f, s2 = 0.0f;

    for(int b=jj; b<nblk; b+=32)
    {
    s0 += PS[b*ns + s];
    s1 += PS[(nblk + b)*ns + s];
    s2 += PS[(2*nblk + b)*ns + s];
    }

    device sfr *Q = PS + 3*nblk*ns;
    Q[jj*ns + s] = s0;
    Q[(32 + jj)*ns + s] = s1;
    Q[(64 + jj)*ns + s] = s2;
}

// the scalars of a system from its partial sums ([24] the mode of nhk_hdpart)
NHF_INL void nhk_hdfin(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int nblk = P.a[23];
    const int ns = P.a[22];
    const int s = g;
    const int mode = P.a[24];
    const device sfr *Q = F + P.a[7] + 3*nblk*ns;
    device sfr *S = F + P.a[6] + 8*s;
    sfr s0 = 0.0f, s1 = 0.0f, s2 = 0.0f;

    for(int jj=0; jj<32; ++jj)
    {
    s0 += Q[jj*ns + s];
    s1 += Q[(32 + jj)*ns + s];
    s2 += Q[(64 + jj)*ns + s];
    }

    const sfr tol2 = P.r[0];

    if(mode==0)
    {
    S[0] = s0;
    S[1] = s2;
    S[2] = 0.0f;
    S[3] = 0.0f;
    S[4] = (s0>0.0f && s1>tol2*s0) ? 1.0f : 0.0f;
    S[6] = 0.0f;
    }

    else
    if(mode==1)
    {
    const bool on = S[4]>0.5f;
    S[2] = (on && s0>0.0f) ? S[1]/s0 : sfr(0.0f);
    if(on)
    S[6] += 1.0f;
    }

    else
    {
    if(S[4]>0.5f && s0<=tol2*S[0])
    S[4] = 0.0f;
    S[3] = S[1]>0.0f ? s1/S[1] : sfr(0.0f);
    S[1] = s1;
    }
}

// x += alpha p, r -= alpha A p
NHF_INL void nhk_hdupd(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int K = P.knoz;
    const int k = g%K;
    const int c = g/K;
    const int j = c%P.knoy;
    const int i = c/P.knoy;
    const int q = nhf_s(P,i,j);

    if(B[P.a[16]+q]==0)
    return;

    const int n = nhf_c(P,i,j,k);
    const int NN = P.a[20];

    for(int a=0; a<P.a[21]; ++a)
    {
    const sfr al = F[P.a[6] + 8*(a*K+k) + 2];
    const int m = a*NN+n;
    F[P.a[0]+m] += al*F[P.a[2]+m];
    F[P.a[1]+m] = F[P.a[1]+m] - al*F[P.a[3]+m];
    }
}

// p = r / D + beta p (a converged system: p = 0)
NHF_INL void nhk_hdpupd(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int K = P.knoz;
    const int k = g%K;
    const int c = g/K;
    const int j = c%P.knoy;
    const int i = c/P.knoy;
    const int q = nhf_s(P,i,j);

    if(B[P.a[16]+q]==0)
    return;

    const int n = nhf_c(P,i,j,k);
    const int NN = P.a[20];
    const sfr d = F[P.a[5]+n];

    for(int a=0; a<P.a[21]; ++a)
    {
    const device sfr *S = F + P.a[6] + 8*(a*K+k);
    const int m = a*NN+n;

        if(S[4]>0.5f)
        F[P.a[2]+m] = F[P.a[1]+m]/d + S[3]*F[P.a[2]+m];

        else
        F[P.a[2]+m] = 0.0f;
    }
}

// UH** = UH* + WL0 (u** - u*) in the active cells
NHF_INL void nhk_hdend(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int K = P.knoz;
    const int k = g%K;
    const int c = g/K;
    const int j = c%P.knoy;
    const int i = c/P.knoy;
    const int q = nhf_s(P,i,j);
    const sfr h = F[P.a[9]+q];

    if(B[P.a[16]+q]==0 || B[P.a[17]+q]!=1 || !(h>P.a544))
    return;

    const int n = nhf_c(P,i,j,k);
    const int NN = P.a[20];

    for(int a=0; a<P.a[21]; ++a)
    {
    device sfr *U = F + nhf_hdcomp(P,a);
    const sfr u0 = nhf_hdvel(P,U[n],h);
    U[n] += h*(F[P.a[0]+a*NN+n] - u0);
    }
}

//  -------------------------------------------------------------------------------------------- si_predictor_end
//  LOOP: a: [0] UHp, [1] VHp, [2] UHD, [3] VHD; b: [4] flag4, [5] wet
NHF_INL void nhk_spend(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int k = g%P.nk + P.k0;
    const int j = (g/P.nk)%P.nj + P.j0;
    const int i = g/(P.nk*P.nj) + P.i0;
    const int n = nhf_c(P,i,j,k);

    if(B[P.a[4]+n]==0)
    return;

    const int w = B[P.a[5]+nhf_s(P,i,j)];
    F[P.a[2]+n] = w==1 ? F[P.a[0]+n] : 0.0f;
    F[P.a[3]+n] = (w==1 && P.jdir==1) ? F[P.a[1]+n] : 0.0f;
}

//  ------------------------------------------------------------------------------------------------------ si_assemble
//  one face (SLICELOOP1 / SLICELOOP2): i 0..knox-1, j 0..knoy-1; P.form 1 the x-faces, 2 the y-faces
//  a: [0] H, [1] gm, [2] eta, [3] WL0, [4] UHD, [5] VHD, [6] omegaF, [7] VISC, [8] EV, [9] QA, [10] R, [11] al, [12] g0
//  (the face gradient of eta^n), [13] c0 (its non-orthogonal part), [14] qE, [15] k (dissipation), [16] a (the coefficient),
//  [17] q^n, [18] Q^n, [19] DZN, [20] DZP, [21] the geometry; b: [22] flagslice1 / 2 > 0, [23] flagslice4 > 0, [24] wet;
//  P.si 256 (A 505 1): [31] the rates of the relaxation zones, [32], [33] their targets UH, VH
NHF_INL void nhk_sasm(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const bool xf = P.form==1;

    if(xf ? i>=P.knox-P.ulast : (P.jdir!=1 || j>=P.knoy-P.vlast))
    return;

    const int q = nhf_s(P,i,j);

    if(B[P.a[22]+q]==0)
    return;

    const int st = xf ? P.jmax : 1;      // the other column of the face
    const int sc = xf ? P.sjk : P.kmax;
    const int sf = xf ? P.sjf : P.kmaxF;
    const int K = P.knoz;
    const int g0 = P.a[21];
    const sfr H = F[P.a[0]+q];
    const int c = nhf_c(P,i,j,0);
    const device sfr *dzn = F + P.a[19];

    if(H>0.0f)
    {
    const sfr nx = nhf_sg(F,g0,q,xf ? 5 : 7);
    const sfr ny = nhf_sg(F,g0,q,xf ? 6 : 8);
    const sfr dn = nhf_sg(F,g0,q,xf ? 0 : 1);
    const device sfr *eta = F + P.a[2];

    sfr cc = nhf_sfcorr(P,F,g0,eta,B+P.a[23],B+P.a[24],xf ? 1 : 2,i,j);
    sfr gg = (eta[q+st] - eta[q])/dn + cc;

    // one curvilinear grid (P.si 512, cvE): the non-orthogonal part of the gradient of eta^{n+1} from eta of the estimate
    if((P.si&512)!=0)
    cc = nhf_sfcorr(P,F,g0,F+P.a[30],B+P.a[23],B+P.a[24],xf ? 1 : 2,i,j);

    // ho_gradient: the fourth-order part of the gradient of eta^n and, explicit, of eta^{n+1} (a[30]: eta^n in the
    // estimate pass, eta of the estimate in the second one)
    const bool hof = (P.si&(xf ? 32 : 64))!=0 && nhf_shof(F+P.a[29],q,st);

    if(hof)
    {
    const device sfr *e1 = F + P.a[30];
    const sfr c12 = 1.0f/(12.0f*dn);
    gg -= c12*(eta[q+2*st] - 3.0f*eta[q+st] + 3.0f*eta[q] - eta[q-st]);
    cc -= c12*(e1[q+2*st] - 3.0f*e1[q+st] + 3.0f*e1[q] - e1[q-st]);
    }

    F[P.a[13]+q] = cc;
    F[P.a[12]+q] = gg;

    sfr nu[32], cu[32], cl[32], cd[32], b[32], r[32], cp[32], x0[32], va[96];

    nhf_snu(P,F+P.a[7],F+P.a[8],c,c+sc,nu);
    const int f1 = nhf_f(P,i,j,0);
    nhf_scoef(P,F+P.a[6],f1,f1+sf,H,nu,dzn,F+P.a[20],cu,cl,cd,va);

    const device sfr *UHD = F + P.a[4];
    const device sfr *VHD = F + P.a[5];

    // the weights of the two cell transports: one half, between deep cells over a steep bed step the depth of step_depth
    // times the mean of the two velocities (hMx, hMy of nhflow_momentum_SI::mlflux_faces)
    sfr fl = 0.5f, fr = 0.5f;
    const sfr hl = F[P.a[3]+q], hr = F[P.a[3]+q+st];

        // the second-order time levels, the non-hydrostatic pressure: the face depth hMx, hMy of the mass flux (nhk_tlf), -1 none
        if((P.si&1024)!=0)
        {
        const sfr hm = F[P.a[26]+q];

            if(hm>=0.0f)
            {
            const sfr dl = B[P.a[24]+q]==1 ? hl : 0.0f;
            const sfr dr = B[P.a[24]+q+st]==1 ? hr : 0.0f;
            fl = dl>P.a544 ? 0.5f*hm/dl : 0.0f;
            fr = dr>P.a544 ? 0.5f*hm/dr : 0.0f;
            }
        }

        else
        if(B[P.a[23]+q]>0 && B[P.a[23]+q+st]>0 && B[P.a[24]+q]==1 && B[P.a[24]+q+st]==1 && hl>P.a545 && hr>P.a545)
        {
        const sfr hs = nhf_sstep(eta[q],eta[q+st],hl-eta[q],hr-eta[q+st],dn);

            if(hs<0.5f*(hl+hr))
            {
            fl = 0.5f*hs/hl;
            fr = 0.5f*hs/hr;
            }
        }

    for(int k=0; k<K; ++k)
    b[k] = fl*(UHD[c+k]*nx + VHD[c+k]*ny) + fr*(UHD[c+k+sc]*nx + VHD[c+k+sc]*ny);

    if((P.si&16)!=0)
    {
    const device sfr *U0 = F + P.a[27];
    const device sfr *V0 = F + P.a[28];

    for(int k=0; k<K; ++k)
    x0[k] = fl*(U0[c+k]*nx + V0[c+k]*ny) + fr*(U0[c+k+sc]*nx + V0[c+k+sc]*ny);

        // ho_predictor: (-1, 9, 9, -1)/16 of four cells
        if(hof)
        {
        // (the momentum normal to the face: on a turned uniform grid from both components)
        const device sfr *h0 = F + P.a[3];
        const sfr hm = F[P.a[26]+q];
        const sfr c0 = hm<0.0f ? 1.0f : hm/h0[q-st];
        const sfr c1 = hm<0.0f ? 1.0f : hm/h0[q];
        const sfr c2 = hm<0.0f ? 1.0f : hm/h0[q+st];
        const sfr c3 = hm<0.0f ? 1.0f : hm/h0[q+2*st];

            for(int k=0; k<K; ++k)
            {
            const int m = c+k;
            b[k]  = (9.0f*(c1*(nx*UHD[m] + ny*VHD[m]) + c2*(nx*UHD[m+sc] + ny*VHD[m+sc])) - c0*(nx*UHD[m-sc] + ny*VHD[m-sc])
                     - c3*(nx*UHD[m+2*sc] + ny*VHD[m+2*sc]))/16.0f;
            x0[k] = (9.0f*(c1*(nx*U0[m] + ny*V0[m]) + c2*(nx*U0[m+sc] + ny*V0[m+sc])) - c0*(nx*U0[m-sc] + ny*V0[m-sc])
                     - c3*(nx*U0[m+2*sc] + ny*V0[m+2*sc]))/16.0f;
            }
        }

    nhf_sadvr(K,va,x0,b);
    }

    // the baroclinic pressure gradient of the face (A 620; a[25] BFx or BFy, -1 none)
    if(P.a[25]>=0)
    for(int k=0; k<K; ++k)
    b[k] -= P.dt*H*F[P.a[25]+c+k];

    // the damping of the relaxation zones (A 505 1): sigma dt on the diagonal, sigma dt Q_T on the right-hand side
    if((P.si&256)!=0)
    {
    const sfr sf = 0.5f*(F[P.a[31]+4*q+(xf ? 0 : 1)] + F[P.a[31]+4*(q+st)+(xf ? 0 : 1)]);
    const device sfr *TU = F + P.a[32];
    const device sfr *TV = F + P.a[33];

        if(sf>0.0f)
        for(int k=0; k<K; ++k)
        {
        cd[k] += sf;
        b[k] += sf*0.5f*((TU[c+k] + TU[c+k+sc])*nx + (TV[c+k] + TV[c+k+sc])*ny);
        }
    }

    const sfr dtg = P.dt*F[P.a[1]+q];
    nhf_ssolve(K,cu,cl,cd,dtg,b,r,cp);

    sfr qh = 0.0f;
    for(int k=0; k<K; ++k)
    {
    F[P.a[9]+c+k] = r[k];
    qh += dzn[k+P.mg]*r[k];
    b[k] = 1.0f;
    }

    nhf_ssolve(K,cu,cl,cd,dtg,b,r,cp);

    sfr al = 0.0f;
    for(int k=0; k<K; ++k)
    {
    F[P.a[10]+c+k] = r[k];
    al += dzn[k+P.mg]*r[k];
    }

    F[P.a[11]+q] = al;
    F[P.a[14]+q] = qh - P.dt*P.g*H*al*((1.0f-P.th)*gg + P.th*cc);

    // dissipation (A 538): the Rusanov dissipation of the continuity equation from Froude number 0.5 to 1
    sfr Kd = 0.0f;
    const sfr qn = F[P.a[17]+q];

        if(P.a538>0.0f && H>P.a544)
        {
        const sfr u = nhf_abs(qn)/H;
        const sfr cg = nhf_sqrt(P.g*H);
        const sfr fr = u/cg;
        const sfr phi = nhf_max(nhf_min((fr-0.5f)/0.5f,1.0f),0.0f);
        Kd = P.a538*0.5f*(u + cg)*dn*phi;
        }

    F[P.a[15]+q] = Kd;
    F[P.a[16]+q] = P.th*P.dt*(P.g*P.th*P.dt*al*H + Kd)/dn;
    }

    else
    {
    F[P.a[12]+q] = 0.0f;
    F[P.a[13]+q] = 0.0f;
    F[P.a[14]+q] = 0.0f;
    F[P.a[15]+q] = 0.0f;
    F[P.a[16]+q] = 0.0f;

    // si_old_closed: no old discharge on a closed face
    F[P.a[17]+q] = 0.0f;
    for(int k=0; k<K; ++k)
    F[P.a[18]+c+k] = 0.0f;
    }
}

//  ----------------------------------------------------------------------------------------------------------- si_rhs
//  SLICELOOP4: a: [0] rhsW, [1] WL0, [2] qxE, [3] qyE, [4] qxn, [5] qyn, [6] etaI, [7] eta0, [8] DXN, [9] DYN,
//  [10] the geometry; b: [11] flagslice4 > 0
NHF_INL sfr nhf_sdiv2(const nhf_par P, const device sfr *F, int g0, const device sfr *fx, const device sfr *fy, int q, int i, int j)
{
    if(P.cv>=0)
    return (fx[q]*nhf_sg(F,g0,q,2) - fx[q-P.jmax]*nhf_sg(F,g0,q-P.jmax,2)
          + fy[q]*nhf_sg(F,g0,q,3) - fy[q-1]*nhf_sg(F,g0,q-1,3))/nhf_sg(F,g0,q,4);

    sfr s = (fx[q] - fx[q-P.jmax])/F[P.a[8]+i+P.mg];

    if(P.jdir==1)
    s += (fy[q] - fy[q-1])/F[P.a[9]+j+P.mg];

    return s;
}

NHF_INL void nhk_srhsw(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);

    if(B[P.a[11]+q]==0)
    return;

    const int g0 = P.a[10];
    const sfr d = P.dt*(P.th*nhf_sdiv2(P,F,g0,F+P.a[2],F+P.a[3],q,i,j) + (1.0f-P.th)*nhf_sdiv2(P,F,g0,F+P.a[4],F+P.a[5],q,i,j));

    // single precision (ti[10] 1): rhsW - depth (the host adds the depth in double), from eta^n where WL0 = eta^n + depth,
    // so that a deep column keeps the digits of eta (a[12] depth)
    if(P.ti[10]==1)
    {
    const sfr wl0 = F[P.a[1]+q], e0 = F[P.a[7]+q], dep = F[P.a[12]+q];
    F[P.a[0]+q] = (nhf_abs(e0 + dep - wl0) <= P.r[54]*(wl0 + 1.0f) ? e0 : wl0 - dep) - d;
    }
    else
    F[P.a[0]+q] = F[P.a[1]+q] - d;

    // the damping of the level in the relaxation zones (A 505 1; [13] the rates and targets, [14] bdiag)
    if((P.si&256)!=0)
    {
    const sfr sl = F[P.a[13]+4*q+2];
    F[P.a[14]+q] += sl;
    F[P.a[0]+q] += sl*F[P.a[13]+4*q+3];
    }

    // the start of the solve: eta^n; the second pass (ti[11] 1) the level of the estimate, already there
    if(P.ti[11]==0)
    F[P.a[6]+q] = F[P.a[7]+q];
}

//  curv_corr_update, one face (P.form 1 x, 2 y): the non-orthogonal part of the gradient of eta^{n+1} from the level of the
//  solve before (a[0]) in qE and c0; a: [1] H, [2] al, [3] c0, [4] qE, [5] the geometry; b: [6] flagslice1 / 2, [7]
//  flagslice4 > 0, [8] wet
NHF_INL void nhk_scup(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const bool xf = P.form==1;

    if(xf ? i>=P.knox-P.ulast : (P.jdir!=1 || j>=P.knoy-P.vlast))
    return;

    const int q = nhf_s(P,i,j);
    const sfr H = F[P.a[1]+q];

    if(B[P.a[6]+q]==0 || !(H>0.0f))
    return;

    const sfr c = nhf_sfcorr(P,F,P.a[5],F+P.a[0],B+P.a[7],B+P.a[8],xf ? 1 : 2,i,j);
    F[P.a[4]+q] -= P.dt*P.g*H*F[P.a[2]+q]*P.th*(c - F[P.a[3]+q]);
    F[P.a[3]+q] = c;
}

//  dry_level: the level of the explicit gradient terms, not below the bed; a: [0] the level, [1] depth, [2] the source;
//  b: [3] flagslice4 > 0
NHF_INL void nhk_sdry(const nhf_par P, int q, device sfr *F, device nhf_u8 *B, device int *I)
{
    const sfr e = F[P.a[2]+q];
    F[P.a[0]+q] = (P.form==1 && B[P.a[3]+q]>0 && e + F[P.a[1]+q]<0.0f) ? -F[P.a[1]+q] : e;
}

//  eta^{n+1} of the entry b less that of a; with the coupled system (P.si 128) from eta^n (e0) and its change (de)
NHF_INL sfr nhf_sde(const nhf_par P, const device sfr *F, const device sfr *eI, int e0, int de, int a, int b)
{
    if((P.si&128)!=0)
    return (F[e0+b] - F[e0+a]) + (F[de+b] - F[de+a]);

    return eI[b] - eI[a];
}

//  ------------------------------------------------------------------------------------------------------ face_update
//  one face as nhk_sasm (P.form 1 x, 2 y): Q_k = QA_k - dt g H (theta G^{n+1} + (1-theta) G^n) R_k - K G^{n+1}, q
//  a: [0] H, [1] etaI, [2] c0, [3] g0, [4] QA, [5] R, [6] k, [7] Q, [8] q, [9] DZN, [10] the geometry; b: [11] flagslice1 / 2;
//  a: [12] the discharges of phi (-1 none), [13] eta^n, [14] the change of eta, [15] the rates of the relaxation zones (P.si 256)
NHF_INL void nhk_sfup(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const bool xf = P.form==1;

    if(xf ? i>=P.knox-P.ulast : (P.jdir!=1 || j>=P.knoy-P.vlast))
    return;

    const int q = nhf_s(P,i,j);

    if(B[P.a[11]+q]==0)
    return;

    const int st = xf ? P.jmax : 1;
    const int c = nhf_c(P,i,j,0);
    const int K = P.knoz;
    const sfr H = F[P.a[0]+q];
    const device sfr *dzn = F + P.a[9];

    sfr s = 0.0f;

    if(H>0.0f)
    {
    const device sfr *eI = F + P.a[1];
    const sfr G1 = nhf_sde(P,F,eI,P.a[13],P.a[14],q,q+st)/nhf_sg(F,P.a[10],q,xf ? 0 : 1) + F[P.a[2]+q];
    const sfr G = P.dt*P.g*H*(P.th*G1 + (1.0f-P.th)*F[P.a[3]+q]);
    const sfr kk = F[P.a[6]+q];
    const int rs = P.a[15] + (xf ? 0 : 1);
    const sfr fz = (P.si&256)!=0 ? 1.0f/(1.0f + 0.5f*(F[rs+4*q] + F[rs+4*(q+st)])) : 1.0f;

        for(int k=0; k<K; ++k)
        {
        const sfr Q = F[P.a[4]+c+k] - G*F[P.a[5]+c+k] - kk*G1 + (P.a[12]>=0 ? fz*F[P.a[12]+c+k] : 0.0f);
        F[P.a[7]+c+k] = Q;
        s += dzn[k+P.mg]*Q;
        }
    }

    else
    for(int k=0; k<K; ++k)
    F[P.a[7]+c+k] = 0.0f;

    F[P.a[8]+q] = s;
}

//  ------------------------------------------------------------------------------------------------------- eta_update
//  SLICELOOP4: a: [0] Tx, [1] Ty, [2] WL0, [3] WL, [4] eta, [5] detadt, [6] depth, [7] DZN, [8] DXN, [9] DYN, [10] the
//  geometry; b: [11] flagslice4 > 0; [12] eta^n (ti[10] 1, single precision: eta from eta^n where WL0 = eta^n + depth, so
//  that a deep column keeps the digits of eta: WL = 650 m holds it to 6e-5 m in float); P.si 256 (A 505 1): [13] the rates and
//  targets of the relaxation zones, [14] etaI, [15] the change of eta of the coupled system, [16] deta/dt without the damping
NHF_INL void nhk_seta(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);

    if(B[P.a[11]+q]==0)
    return;

    const int c = nhf_c(P,i,j,0);
    const sfr dxn = F[P.a[8]+i+P.mg];
    const sfr dyn = F[P.a[9]+j+P.mg];
    sfr s = 0.0f;

    for(int k=0; k<P.knoz; ++k)
    s += F[P.a[7]+k+P.mg]*nhf_sdiv(P,F,P.a[10],F+P.a[0],F+P.a[1],c+k,q,dxn,dyn);

    const sfr wl0 = F[P.a[2]+q];

    // the damping of the level in the relaxation zones, as in the rows of the solve
    sfr dv = 0.0f;

    if((P.si&256)!=0)
    {
    const device sfr *S = F + P.a[13] + 4*q;
    const sfr e1 = (P.si&128)!=0 ? F[P.a[12]+q] + F[P.a[15]+q] : F[P.a[14]+q];
    dv = S[2]*(S[3] - e1);
    }

    const sfr w = wl0 - P.dt*s + dv;
    const sfr wl = nhf_max(w,0.0f);

    const sfr dep = F[P.a[6]+q];
    sfr eta = wl - dep;

    if(P.ti[10]==1 && w>0.0f)
    {
    const sfr e0 = F[P.a[12]+q];
    if(nhf_abs(e0 + dep - wl0) <= P.r[54]*(wl0 + 1.0f))
    eta = e0 - P.dt*s + dv;
    }

    F[P.a[3]+q] = wl;
    F[P.a[4]+q] = eta;
    F[P.a[5]+q] = (wl - wl0)/P.dt;

    if((P.si&256)!=0)
    F[P.a[16]+q] = (wl - wl0)/P.dt - dv/P.dt;
}

//  ------------------------------------------------------------------------------------------------------ cell_update
//  SLICELOOP4: a: [0] Hx, [1] Hy, [2] etaI, [3] depth, [4] gx0, [5] gy0, [6] cx0, [7] cy0, [8] WL0, [9] gmc, [10] UHD,
//  [11] VHD, [12] UHp (WH of the predictor in [12] + 2 N), [13] UH, [14] VH, [15] WH, [16] omegaF, [17] VISC, [18] EV,
//  [19] DXP, [20] DYP, [21] DZN, [22] DZP, [23] the geometry, [24] WHp; b: [25] flagslice4 > 0, [26] wet; P.si 256: [44] the
//  rates of the relaxation zones, [45], [46] their targets UH, VH
NHF_INL void nhk_scell(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);

    if(B[P.a[25]+q]==0)
    return;

    const int c = nhf_c(P,i,j,0);
    const int K = P.knoz;
    device sfr *UH = F + P.a[13];
    device sfr *VH = F + P.a[14];
    device sfr *WH = F + P.a[15];

    if(B[P.a[26]+q]==0)
    {
    for(int k=0; k<K; ++k)
    {
    UH[c+k] = 0.0f;
    VH[c+k] = 0.0f;
    WH[c+k] = 0.0f;
    }
    return;
    }

    const device sfr *Hx = F + P.a[0];
    const device sfr *Hy = F + P.a[1];
    const device sfr *eI = F + P.a[2];
    const device sfr *dep = F + P.a[3];
    const device sfr *gx0 = F + P.a[4];
    const device sfr *gy0 = F + P.a[5];
    const device sfr *cx0 = F + P.a[6];
    const device sfr *cy0 = F + P.a[7];
    const int g0 = P.a[23];
    const int jm = P.jmax;
    const sfr dt = P.dt;
    const sfr th = P.th;

    // a neighbour wet at the end of the step (eta^{n+1} + d > A 544)
    const bool wnE = eI[q+jm] + dep[q+jm] > P.a544;
    const bool wnW = eI[q-jm] + dep[q-jm] > P.a544;
    const bool wnN = eI[q+1] + dep[q+1] > P.a544;
    const bool wnS = eI[q-1] + dep[q-1] > P.a544;
    const bool wn0 = eI[q] + dep[q] > P.a544;

    sfr gu, gv;

    // the non-hydrostatic pressure (P.si 128, nh_cell_faces): the terms of phi of the cell from those of its open faces
    const bool nhc = (P.si&128)!=0;
    sfr px[32], py[32];

    // (the curvilinear grid: below)
    if(nhc && P.cv<0)
    for(int d=0; d<2; ++d)
    {
    const int st = d==0 ? jm : 1;
    const int sc = d==0 ? P.sjk : P.kmax;
    const device sfr *Hf = d==0 ? Hx : Hy;
    const device sfr *NQ = F + (d==0 ? P.a[40] : P.a[41]) + c;
    const device sfr *wall = F + P.a[33] + 4*q + 2*d;
    const device sfr *hoC = F + P.a[36];
    bool h4 = (P.si&(d==0 ? 32 : 64))!=0;

    if(h4)
    for(int m=-2; m<=2; ++m)
    if(hoC[q+m*st]<0.5f || eI[q+m*st] + dep[q+m*st] <= P.a544)
    h4 = false;

    const sfr wr = (Hf[q]>0.0f && (d==0 ? wnE : wnN)) ? 1.0f : 0.0f;
    const sfr wl = (Hf[q-st]>0.0f && (d==0 ? wnW : wnS)) ? 1.0f : 0.0f;
    // (a wall side counts with the second-order time levels)
    const sfr ws = nhf_max(wr + wl + ((P.si&16)!=0 ? wall[0] + wall[1] : 0.0f),1.0f);

        for(int k=0; k<K; ++k)
        {
        const sfr v = !wn0 ? 0.0f : (h4 ? (9.0f*(NQ[k-sc] + NQ[k]) - NQ[k-2*sc] - NQ[k+sc])/16.0f : (wl*NQ[k-sc] + wr*NQ[k])/ws);

        if(d==0)
        px[k] = v;
        else
        py[k] = v;
        }
    }

    if(P.cv<0)
    {
    const device sfr *dxp = F + P.a[19];
    const device sfr *dyp = F + P.a[20];
    sfr we = (Hx[q]>0.0f && wnE) ? 1.0f : 0.0f;
    sfr ww = (Hx[q-jm]>0.0f && wnW) ? 1.0f : 0.0f;

    // the second-order time levels: a wall side counts in the mean, with the sources of the predictor
    const bool tl = (P.si&16)!=0;
    const device sfr *dz = F + P.a[21];
    sfr w1 = (tl && we+ww>0.0f) ? F[P.a[33]+4*q] + F[P.a[33]+4*q+1] : 0.0f;
    sfr fs = 0.0f;

    if(w1>0.0f)
    for(int k=0; k<K; ++k)
    fs += dz[k+P.mg]*dt*(F[P.a[34]+c+k] - (P.a[27]>=0 ? F[P.a[8]+q]*F[P.a[27]+c+k] : 0.0f));

    sfr wsum = nhf_max(we + ww + w1,1.0f);

    gu = (dt*P.g*(ww*Hx[q-jm]*(th*(nhf_sde(P,F,eI,P.a[37],P.a[38],q-jm,q)/dxp[i-1+P.mg] + (tl ? cx0[q-jm] : 0.0f)) + (1.0f-th)*gx0[q-jm])
                + we*Hx[q]*(th*(nhf_sde(P,F,eI,P.a[37],P.a[38],q,q+jm)/dxp[i+P.mg] + (tl ? cx0[q] : 0.0f)) + (1.0f-th)*gx0[q])) + w1*fs)/wsum;
    gv = 0.0f;

        if(P.jdir==1)
        {
        we = (Hy[q]>0.0f && wnN) ? 1.0f : 0.0f;
        ww = (Hy[q-1]>0.0f && wnS) ? 1.0f : 0.0f;
        w1 = (tl && we+ww>0.0f) ? F[P.a[33]+4*q+2] + F[P.a[33]+4*q+3] : 0.0f;
        fs = 0.0f;

        if(w1>0.0f)
        for(int k=0; k<K; ++k)
        fs += dz[k+P.mg]*dt*(F[P.a[35]+c+k] - (P.a[28]>=0 ? F[P.a[8]+q]*F[P.a[28]+c+k] : 0.0f));

        wsum = nhf_max(we + ww + w1,1.0f);

        gv = (dt*P.g*(ww*Hy[q-1]*(th*(nhf_sde(P,F,eI,P.a[37],P.a[38],q-1,q)/dyp[j-1+P.mg] + (tl ? cy0[q-1] : 0.0f)) + (1.0f-th)*gy0[q-1])
                    + we*Hy[q]*(th*(nhf_sde(P,F,eI,P.a[37],P.a[38],q,q+1)/dyp[j+P.mg] + (tl ? cy0[q] : 0.0f)) + (1.0f-th)*gy0[q])) + w1*fs)/wsum;
        }

    // ho_cell_gravity: (-1, 9, 9, -1)/16 of the terms of four faces
    if(tl)
    for(int d=0; d<2; ++d)
    if((P.si&(d==0 ? 32 : 64))!=0)
    {
        const int st = d==0 ? jm : 1;
        const device sfr *hoC = F + P.a[36];
        bool in = true;

        for(int m=-2; m<=2; ++m)
        if(hoC[q+m*st]<0.5f || eI[q+m*st] + dep[q+m*st] <= P.a544)
        in = false;

        if(!in)
        continue;

        const device sfr *Hf = d==0 ? Hx : Hy;
        const device sfr *c0 = d==0 ? cx0 : cy0;
        const device sfr *g1 = d==0 ? gx0 : gy0;
        const device sfr *dp = d==0 ? dxp+i+P.mg : dyp+j+P.mg;
        sfr af[4];

        for(int m=0; m<4; ++m)
        {
        const int f = q + (m-2)*st;
        af[m] = Hf[f]*(th*(nhf_sde(P,F,eI,P.a[37],P.a[38],f,f+st)/dp[m-2] + c0[f]) + (1.0f-th)*g1[f]);
        }

        const sfr gt = dt*P.g*(9.0f*(af[1] + af[2]) - af[0] - af[3])/16.0f;

        if(d==0)
        gu = gt;
        else
        gv = gt;
    }
    }

    else
    {
    // the curvilinear grid: per index direction the mean normal and the mean of H_f times the normal gradient of the open
    // faces, the cell vector from the two
    sfr ax = 0.0f, ay = 0.0f, ag = 0.0f, bx = 0.0f, by = 0.0f, bg = 0.0f;
    int na = 0, nb = 0;

        if(Hx[q]>0.0f && wnE)
        {
        const sfr G1 = nhf_sde(P,F,eI,P.a[37],P.a[38],q,q+jm)/nhf_sg(F,g0,q,0) + cx0[q];
        ax += nhf_sg(F,g0,q,5); ay += nhf_sg(F,g0,q,6); ag += Hx[q]*(th*G1 + (1.0f-th)*gx0[q]); ++na;
        }

        if(Hx[q-jm]>0.0f && wnW)
        {
        const sfr G1 = nhf_sde(P,F,eI,P.a[37],P.a[38],q-jm,q)/nhf_sg(F,g0,q-jm,0) + cx0[q-jm];
        ax += nhf_sg(F,g0,q-jm,5); ay += nhf_sg(F,g0,q-jm,6); ag += Hx[q-jm]*(th*G1 + (1.0f-th)*gx0[q-jm]); ++na;
        }

        if(Hy[q]>0.0f && wnN)
        {
        const sfr G1 = nhf_sde(P,F,eI,P.a[37],P.a[38],q,q+1)/nhf_sg(F,g0,q,1) + cy0[q];
        bx += nhf_sg(F,g0,q,7); by += nhf_sg(F,g0,q,8); bg += Hy[q]*(th*G1 + (1.0f-th)*gy0[q]); ++nb;
        }

        if(Hy[q-1]>0.0f && wnS)
        {
        const sfr G1 = nhf_sde(P,F,eI,P.a[37],P.a[38],q-1,q)/nhf_sg(F,g0,q-1,1) + cy0[q-1];
        bx += nhf_sg(F,g0,q-1,7); by += nhf_sg(F,g0,q-1,8); bg += Hy[q-1]*(th*G1 + (1.0f-th)*gy0[q-1]); ++nb;
        }

    sfr l = nhf_sqrt(ax*ax + ay*ay);
    ax = l>0.0f ? ax/l : 0.0f;
    ay = l>0.0f ? ay/l : 0.0f;

    l = nhf_sqrt(bx*bx + by*by);
    bx = l>0.0f ? bx/l : 0.0f;
    by = l>0.0f ? by/l : 0.0f;

    // the second-order time levels (curv_wall_sides): a wall side of a direction with an open face counts in the mean, with
    // the column mean of the sources of the predictor along the normal
    sfr wa = 0.0f, wb = 0.0f;

    if((P.si&16)!=0)
    {
    const device sfr *wall = F + P.a[33] + 4*q;
    wa = na>0 ? wall[0] + wall[1] : 0.0f;
    wb = nb>0 ? wall[2] + wall[3] : 0.0f;

        if(wa+wb>0.0f)
        {
        const device sfr *dz = F + P.a[21];
        sfr sx = 0.0f, sy = 0.0f;

            for(int k=0; k<K; ++k)
            {
            sx += dz[k+P.mg]*(F[P.a[34]+c+k] - (P.a[27]>=0 ? F[P.a[8]+q]*F[P.a[27]+c+k] : 0.0f));
            sy += dz[k+P.mg]*(F[P.a[35]+c+k] - (P.a[28]>=0 ? F[P.a[8]+q]*F[P.a[28]+c+k] : 0.0f));
            }

        ag += wa*(sx*ax + sy*ay)/P.g;
        bg += wb*(sx*bx + sy*by)/P.g;
        }
    }

    const sfr sa = sfr(na) + wa;
    const sfr sb = sfr(nb) + wb;
    ag = na>0 ? ag/sa : 0.0f;
    bg = nb>0 ? bg/sb : 0.0f;

    const sfr det = ax*by - ay*bx;
    sfr gx = 0.0f, gy = 0.0f;

        if(na>0 && nb>0 && nhf_abs(det)>1.0e-3f)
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

    gu = dt*P.g*gx;
    gv = dt*P.g*gy;

    // a turned uniform grid: the parts along the two face normals with (-1, 9, 9, -1)/16 of four faces (ho_cell_gravity)
    const sfr n1x = nhf_sg(F,g0,q,5), n1y = nhf_sg(F,g0,q,6);
    const sfr n2x = nhf_sg(F,g0,q,7), n2y = nhf_sg(F,g0,q,8);
    bool h1 = (P.si&32)!=0;
    bool h2 = (P.si&64)!=0;

        if(h1 || h2)
        {
        const device sfr *hoC = F + P.a[36];

            for(int m=-2; m<=2; ++m)
            {
            if(h1 && (hoC[q+m*jm]<0.5f || eI[q+m*jm] + dep[q+m*jm] <= P.a544))
            h1 = false;
            if(h2 && (hoC[q+m]<0.5f || eI[q+m] + dep[q+m] <= P.a544))
            h2 = false;
            }

        sfr a1 = gu*n1x + gv*n1y;
        sfr a2 = gu*n2x + gv*n2y;

            for(int d=0; d<2; ++d)
            if(d==0 ? h1 : h2)
            {
            const int st = d==0 ? jm : 1;
            const device sfr *Hf = d==0 ? Hx : Hy;
            const device sfr *c0 = d==0 ? cx0 : cy0;
            const device sfr *g1 = d==0 ? gx0 : gy0;
            const sfr dn = nhf_sg(F,g0,q,d);
            sfr af[4];

                for(int m=0; m<4; ++m)
                {
                const int f = q + (m-2)*st;
                af[m] = Hf[f]*(th*(nhf_sde(P,F,eI,P.a[37],P.a[38],f,f+st)/dn + c0[f]) + (1.0f-th)*g1[f]);
                }

            const sfr gt = dt*P.g*(9.0f*(af[1] + af[2]) - af[0] - af[3])/16.0f;

            if(d==0)
            a1 = gt;
            else
            a2 = gt;
            }

        gu = a1*n1x + a2*n2x;
        gv = a1*n1y + a2*n2y;
        }

        // the terms of phi as a Cartesian vector (nh_cell_faces_curv)
        if(nhc)
        for(int k=0; k<K; ++k)
        {
        const device sfr *NX = F + P.a[40] + c;
        const device sfr *NY = F + P.a[41] + c;
        const sfr pa = na>0 ? ((Hx[q]>0.0f && wnE ? NX[k] : 0.0f) + (Hx[q-jm]>0.0f && wnW ? NX[k-P.sjk] : 0.0f))/sa : 0.0f;
        const sfr pb = nb>0 ? ((Hy[q]>0.0f && wnN ? NY[k] : 0.0f) + (Hy[q-1]>0.0f && wnS ? NY[k-P.kmax] : 0.0f))/sb : 0.0f;
        sfr vx = 0.0f, vy = 0.0f;

            if(na>0 && nb>0 && nhf_abs(det)>1.0e-3f)
            {
            vx = (pa*by - ay*pb)/det;
            vy = (ax*pb - pa*bx)/det;
            }

            else
            if(na>0)
            {
            vx = pa*ax;
            vy = pa*ay;
            }

            else
            if(nb>0)
            {
            vx = pb*bx;
            vy = pb*by;
            }

            if(h1 || h2)
            {
            sfr a1 = vx*n1x + vy*n1y;
            sfr a2 = vx*n2x + vy*n2y;

            if(h1)
            a1 = (9.0f*(NX[k-P.sjk] + NX[k]) - NX[k-2*P.sjk] - NX[k+P.sjk])/16.0f;

            if(h2)
            a2 = (9.0f*(NY[k-P.kmax] + NY[k]) - NY[k-2*P.kmax] - NY[k+P.kmax])/16.0f;

            vx = a1*n1x + a2*n2x;
            vy = a1*n1y + a2*n2y;
            }

        px[k] = wn0 ? vx : 0.0f;
        py[k] = wn0 ? vy : 0.0f;
        }
    }

    // a cell that is dry at the end of the step gets no gravity term
    if(!wn0)
    gu = gv = 0.0f;

    sfr nu[32], cu[32], cl[32], cd[32], b[32], r[32], x[32], cp[32], x0[32], va[96];

    const int f1 = nhf_f(P,i,j,0);
    const sfr h0 = F[P.a[8]+q];
    const sfr dtg = dt*F[P.a[9]+q];

    // col_depth: the depth of the column operator, with the second-order time levels that of t^{n+1/2} (a[29]: WL^{n+1})
    sfr hc = h0;

    if((P.si&16)!=0 && h0>10.0f*P.a544)
    {
    const sfr h = 0.5f*(h0 + F[P.a[29]+q]);
    hc = h>10.0f*P.a544 ? h : h0;
    }

    // (with the non-hydrostatic pressure the depth of w* of the constraint, nhk_cprep)
    if(nhc && (P.si&16)!=0)
    hc = (h0>10.0f*P.a544 && F[P.a[39]+q]>10.0f*P.a544) ? F[P.a[39]+q] : h0;

    nhf_snu(P,F+P.a[17],F+P.a[18],c,c,nu);
    nhf_scoef(P,F+P.a[16],f1,f1,hc,nu,F+P.a[21],F+P.a[22],cu,cl,cd,va);

    // the damping of the relaxation zones (A 505 1), of u and v with the rate of u
    const sfr su = (P.si&256)!=0 ? F[P.a[44]+4*q] : 0.0f;

    if(su>0.0f)
    for(int k=0; k<K; ++k)
    cd[k] += su;

    for(int k=0; k<K; ++k)
    b[k] = 1.0f;

    nhf_ssolve(K,cu,cl,cd,dtg,b,r,cp);

    // the baroclinic pressure gradient of the cell (A 620; a[27] Bx, a[28] By, -1 none)
    for(int k=0; k<K; ++k)
    b[k] = F[P.a[10]+c+k] - (P.a[27]>=0 ? dt*h0*F[P.a[27]+c+k] : 0.0f) + (nhc ? px[k] : 0.0f);

    if(su>0.0f)
    for(int k=0; k<K; ++k)
    b[k] += su*F[P.a[45]+c+k];

    // (UH, VH, WH hold the state of t^n until they are written below)
    if((P.si&16)!=0)
    {
    for(int k=0; k<K; ++k)
    x0[k] = UH[c+k];
    nhf_sadvr(K,va,x0,b);
    }

    nhf_ssolve(K,cu,cl,cd,dtg,b,x,cp);

    sfr VH0[32];

    for(int k=0; k<K; ++k)
    {
    VH0[k] = VH[c+k];
    UH[c+k] = x[k] - gu*r[k];
    VH[c+k] = 0.0f;
    }

    if(P.jdir==1)
    {
    for(int k=0; k<K; ++k)
    b[k] = F[P.a[11]+c+k] - (P.a[28]>=0 ? dt*h0*F[P.a[28]+c+k] : 0.0f) + (nhc ? py[k] : 0.0f);

    if(su>0.0f)
    for(int k=0; k<K; ++k)
    b[k] += su*F[P.a[46]+c+k];

    if((P.si&16)!=0)
    {
    for(int k=0; k<K; ++k)
    x0[k] = VH0[k];
    nhf_sadvr(K,va,x0,b);
    }

    nhf_ssolve(K,cu,cl,cd,dtg,b,x,cp);

    for(int k=0; k<K; ++k)
    VH[c+k] = x[k] - gv*r[k];
    }

    // WH: the vertical advection alone
    for(int k=0; k<K; ++k)
    {
    nu[k] = 0.0f;
    b[k] = F[P.a[24]+c+k];
    }

    nhf_scoef(P,F+P.a[16],f1,f1,hc,nu,F+P.a[21],F+P.a[22],cu,cl,cd,va);

    if((P.si&16)!=0)
    {
    for(int k=0; k<K; ++k)
    x0[k] = WH[c+k];
    nhf_sadvr(K,va,x0,b);
    }

    nhf_ssolve(K,cu,cl,cd,0.0f,b,x,cp);

    for(int k=0; k<K; ++k)
    WH[c+k] = x[k];

    // nh_cell: -dt [phi]_k/dsig_k, the limit of |w| of A 558 (r[49])
    if(nhc && wn0)
    {
    const device sfr *ph = F + P.a[42] + c;
    const device sfr *ds = F + P.a[21] + P.mg;

    if(F[P.a[43]+q]>0.5f)
    for(int k=0; k<K; ++k)
    WH[c+k] -= dt*((k<K-1 ? ph[k+1] : 0.0f) - ph[k])/ds[k];

        if(P.r[49]>0.0f)
        {
        const sfr h = nhf_max(eI[q] + dep[q],0.0f);
        const sfr wm = P.r[49]*nhf_sqrt(P.g*h)*h;
        for(int k=0; k<K; ++k)
        WH[c+k] = nhf_max(nhf_min(WH[c+k],wm),-wm);
        }
    }
}


//  ------------------------------------------------------------------------------------- the relaxation zones of the step
//  one column of the zones (a list): the targets of the wave (nhk_wtarget) and of the background.
//  P.form 0, A 505 1 (rz_targets): the rates sigma dt of the column [15] (4 per column: u, v, the level; the target of eta) and
//  the targets of UH, VH [16], [17]; the factors of the zones r are exp(-sigma dt) (iowave: (1-r) target + r state)
//  P.form 1, A 505 0 (relax, after the solve): the level, the momenta of the cells relaxed; [16], [17] their target part
//  i: [0] i, [1] j of the columns; b: [2] their flags; a: [3] relax4_wg, [4] relax4_nb, [5] eta of the wave, [6] u, [7] v,
//  [8] w of the wave (z knoz + k), [9] depth, [10] UH, [11] VH, [12] WH; b: [13] wet, [14] deep; a: [18] the background
//  levels (2 z), [19] its velocities (4 (z knoz + k)), [20] -ln relax4_wg, [21] -ln relax4_nb, [22] eta, [23] WL
NHF_INL void nhk_srz(const nhf_par P, int z, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int fl = B[P.a[2]+z];
    const int i = I[P.a[0]+z];
    const int j = I[P.a[1]+z];
    const int q = nhf_s(P,i,j);
    const int c = nhf_c(P,i,j,0);
    const int K = P.knoz;
    const sfr dep = F[P.a[9]+q];
    const bool wet = B[P.a[13]+q]==1;
    const bool gen = (fl&1)!=0 && wet && B[P.a[14]+q]==1;
    const bool gu = gen && (P.wsw&2)!=0;
    const bool gv = gen && (P.wsw&4)!=0 && P.jdir==1;
    const bool gw = gen && (P.wsw&8)!=0;
    const bool ge = gen && (P.wsw&1)!=0;
    const bool bu = (fl&4)!=0;
    const bool be = (fl&2)!=0 && wet;
    const bool bgg = (fl&8)!=0;
    const bool bgb = (fl&16)!=0;
    const sfr rg = F[P.a[3]+z];
    const sfr rb = F[P.a[4]+z];

    // the levels of the targets (from still water), the depths
    const sfr tg = (bgg ? F[P.a[18]+2*z] : 0.0f) + P.wrp*F[P.a[5]+z];
    const sfr tb = bgb ? F[P.a[18]+2*z+1] : 0.0f;
    const sfr hg = dep + (bgg ? tg : F[P.a[5]+z]);
    const sfr hb = dep + tb;

    device sfr *S = F + P.a[15] + 4*q;
    device sfr *TU = F + P.a[16] + c;
    device sfr *TV = F + P.a[17] + c;

    if(P.form==0)
    {
    const sfr sg = F[P.a[20]+z];
    const sfr sb = F[P.a[21]+z];
    const sfr mx = 690.775527898213682f;

    S[0] = nhf_min((gu ? sg : 0.0f) + (bu ? sb : 0.0f),mx);
    S[1] = P.jdir==1 ? nhf_min((gv ? sg : 0.0f) + (bu ? sb : 0.0f),mx) : 0.0f;
    S[2] = nhf_min((ge ? sg : 0.0f) + (be ? sb : 0.0f),mx);
    S[3] = 0.0f;

    // the target of one zone, or of the generation zone and then the beach: ((1-rg) rb Tg + (1-rb) Tb)/(1 - rg rb)
    const sfr both = 1.0f/nhf_max(1.0f - rg*rb,1.0e-30f);
    const sfr cg = both*(1.0f-rg)*rb;
    const sfr cb = both*(1.0f-rb);

    if(S[2]>0.0f)
    S[3] = (ge && be) ? cg*tg + cb*tb : (ge ? tg : tb);

        for(int k=0; k<K; ++k)
        {
        const int t = z*K + k;
        const sfr ug = bgg ? hg*(F[P.a[19]+4*t] + P.wrp*F[P.a[6]+t]) : P.wrp*(hg*F[P.a[6]+t]);
        const sfr vg = bgg ? hg*(F[P.a[19]+4*t+1] + P.wrp*F[P.a[7]+t]) : P.wrp*(hg*F[P.a[7]+t]);
        const sfr ub = bgb ? F[P.a[19]+4*t+2]*hb : 0.0f;
        const sfr vb = bgb ? F[P.a[19]+4*t+3]*hb : 0.0f;

        TU[k] = S[0]>0.0f ? ((gu && bu) ? cg*ug + cb*ub : (gu ? ug : ub)) : 0.0f;
        TV[k] = S[1]>0.0f ? ((gv && bu) ? cg*vg + cb*vb : (gv ? vg : vb)) : 0.0f;
        }

    return;
    }

    // the level
    if(ge || be)
    {
    sfr e = F[P.a[22]+q];

        if(ge)
        e = (1.0f-rg)*tg + rg*e;

        if(be)
        e = (1.0f-rb)*tb + rb*e;

    const sfr wl = nhf_max(e + dep,0.0f);
    F[P.a[22]+q] = e + dep>0.0f ? e : -dep;
    F[P.a[23]+q] = wl;
    }

    device sfr *UH = F + P.a[10] + c;
    device sfr *VH = F + P.a[11] + c;
    device sfr *WH = F + P.a[12] + c;
    S[0] = 1.0f;

    // the weight of the zones on the velocities, for the face discharges (nhk_srzf)
    S[1] = (gu ? rg : 1.0f)*(bu ? rb : 1.0f);

    for(int k=0; k<K; ++k)
    {
    const int t = z*K + k;
    const sfr u0 = UH[k];
    const sfr v0 = VH[k];

        if(gu)
        UH[k] = (1.0f-rg)*(bgg ? hg*(F[P.a[19]+4*t] + P.wrp*F[P.a[6]+t]) : P.wrp*(hg*F[P.a[6]+t])) + rg*UH[k];

        if(gv)
        VH[k] = (1.0f-rg)*(bgg ? hg*(F[P.a[19]+4*t+1] + P.wrp*F[P.a[7]+t]) : P.wrp*(hg*F[P.a[7]+t])) + rg*VH[k];

        if(gw)
        WH[k] = (1.0f-rg)*(P.wrp*(hg*F[P.a[8]+t])) + rg*WH[k];

        if(bu)
        {
        UH[k] = (1.0f-rb)*(bgb ? F[P.a[19]+4*t+2]*hb : 0.0f) + rb*UH[k];

            if(P.jdir==1)
            VH[k] = (1.0f-rb)*(bgb ? F[P.a[19]+4*t+3]*hb : 0.0f) + rb*VH[k];

        WH[k] = rb*WH[k];
        }

    TU[k] = UH[k] - S[1]*u0;
    TV[k] = P.jdir==1 ? VH[k] - S[1]*v0 : 0.0f;
    }
}

//  relax: the layer face discharges relaxed as the cells in the zones, Q = r Q + (1-r) T (P.form 1 the x-faces, 2 the y-faces)
//  a: [0] H, [1] the marks and the weight of nhk_srz, [2] the target part of UH or VH, [3] Q, [4] q, [5] DZN; b: [6] flagslice1 / 2
NHF_INL void nhk_srzf(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const bool xf = P.form==1;

    if(xf ? i>=P.knox-P.ulast : (P.jdir!=1 || j>=P.knoy-P.vlast))
    return;

    const int q = nhf_s(P,i,j);
    const int st = xf ? P.jmax : 1;

    if(B[P.a[6]+q]==0 || !(F[P.a[0]+q]>0.0f) || !(F[P.a[1]+4*q]>0.0f || F[P.a[1]+4*(q+st)]>0.0f))
    return;

    const int c = nhf_c(P,i,j,0);
    const int sc = xf ? P.sjk : P.kmax;
    const device sfr *D = F + P.a[2] + c;
    device sfr *Q = F + P.a[3] + c;
    sfr s = 0.0f;

    // the mean weight and the mean target part of the two cells (nhflow_momentum_SI::relax)
    const sfr r = 0.5f*((F[P.a[1]+4*q]>0.0f ? F[P.a[1]+4*q+1] : 1.0f) + (F[P.a[1]+4*(q+st)]>0.0f ? F[P.a[1]+4*(q+st)+1] : 1.0f));

    // a curvilinear grid: along the normal of the face (a[7] the geometry, a[2] the target part of UH, a[8] that of VH)
    if(P.cv>=0)
    {
    const sfr nx = nhf_sg(F,P.a[7],q,xf ? 5 : 7);
    const sfr ny = nhf_sg(F,P.a[7],q,xf ? 6 : 8);
    const device sfr *V = F + P.a[8] + c;

        for(int k=0; k<P.knoz; ++k)
        {
        Q[k] = r*Q[k] + 0.5f*(D[k] + D[k+sc])*nx + 0.5f*(V[k] + V[k+sc])*ny;
        s += F[P.a[5]+k+P.mg]*Q[k];
        }

    F[P.a[4]+q] = s;
    return;
    }

    for(int k=0; k<P.knoz; ++k)
    {
    Q[k] = r*Q[k] + 0.5f*(D[k] + D[k+sc]);
    s += F[P.a[5]+k+P.mg]*Q[k];
    }

    F[P.a[4]+q] = s;
}

//  ------------------------------------------------------------------------------------------------------- time step
//  nhflow_timestep_SI::limit per part of a row (as nhk_reduce): the largest |U|, |V|, |W| of the wet cells, the largest
//  water depth and the smallest advective and viscous limits of the wet cells above A 544 (P.c0 the Courant number N 47)
//  a: [0] U, [1] V, [2] W, [3] WL, [4] VISC, [5] EV, [6] the results (8 per part), [7] DXN, [8] DYN, [9] the geometry;
//  b: [10] flag4, [11] wet
NHF_INL void nhk_sred(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int part = g%NHF_RED;
    const int i = g/NHF_RED;
    const int jn = (P.knoy + NHF_RED - 1)/NHF_RED;
    const int ja = part*jn;
    const int jb = (ja + jn < P.knoy) ? ja + jn : P.knoy;
    const int g0 = P.a[9];

    sfr um = 0.0f, vm = 0.0f, wm = 0.0f, hm = 0.0f, ca = 1.0e20f, cv = 1.0e20f;

    for(int j=ja; j<jb; ++j)
    {
        const int q = nhf_s(P,i,j);

        // the own cells of a block (a[13] .. a[16]: i0 i1 j0 j1; the multi-block grid: not the cells around it)
        if(B[P.a[11]+q]!=1 || i<P.a[13] || i>=P.a[14] || j<P.a[15] || j>=P.a[16])
        continue;

        const sfr wl = F[P.a[3]+q];

        // A 620: the speed of the first internal mode of the column (nhflow_momentum_SI::internal_speed; a[12] RO, r[0]
        // rho0)
        sfr ci = 0.0f;

        if(P.a[12]>=0)
        {
            const device sfr *RO = F + P.a[12] + nhf_c(P,i,j,0);
            sfr lo = 1.0e30f, hi = -1.0e30f;

            for(int k=0; k<P.knoz; ++k)
            {
            lo = nhf_min(lo,RO[k]);
            hi = nhf_max(hi,RO[k]);
            }

            const sfr gp = P.g*nhf_max(hi-lo,0.0f)/P.r[0];
            ci = 0.5f*nhf_sqrt(gp*nhf_max(wl,0.0f));
        }

        for(int k=0; k<P.knoz; ++k)
        {
            const int n = nhf_c(P,i,j,k);

            if(B[P.a[10]+n]==0)
            continue;

            const sfr u = F[P.a[0]+n];
            const sfr v = F[P.a[1]+n];
            um = nhf_max(um,nhf_abs(u));
            vm = nhf_max(vm,nhf_abs(v));
            wm = nhf_max(wm,nhf_abs(F[P.a[2]+n]));

            if(wl>P.a544)
            {
            sfr sigma, lam;

                if(P.cv>=0)
                {
                const sfr sp = nhf_sqrt(u*u + v*v) + ci;
                sigma = sp*nhf_sg(F,g0,q,21) + sp*nhf_sg(F,g0,q,22);
                lam = nhf_sg(F,g0,q,23);
                }

                else
                {
                const sfr dx = F[P.a[7]+i+P.mg];
                const sfr dy = F[P.a[8]+j+P.mg];
                sigma = (nhf_abs(u) + ci)/dx;
                if(P.jdir==1)
                sigma += (nhf_abs(v) + ci)/dy;
                lam = 1.0f/(dx*dx) + P.ydir/(dy*dy);
                }

            ca = nhf_min(ca,sigma>1.0e-20f ? 1.0f/sigma : 1.0e20f);
            hm = nhf_max(hm,wl);

                if((P.si&2)!=0)
                {
                const sfr visc = F[P.a[4]+n] + F[P.a[5]+n];
                cv = nhf_min(cv,0.25f/(visc*lam + 1.0e-20f)/(2.0f*P.c0));
                }
            }
        }
    }

    device sfr *red = F + P.a[6] + 8*(i*NHF_RED + part);
    red[0] = um;
    red[1] = vm;
    red[2] = wm;
    red[3] = hm;
    red[4] = ca;
    red[5] = cv;
}


//  eta_update after nhflow_fsf_f::wetdry: a dry cell with water above 2 A 544 (filled through a flooding face) is wet
//  a: [0] WL; b: [1] wet, [2] flagslice4 > 0
NHF_INL void nhk_swet(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);

    if(B[P.a[1]+q]==0 && B[P.a[2]+q]>0 && F[P.a[0]+q]>2.0f*P.a544)
    B[P.a[1]+q] = 1;
}


//  eddy_algebraic (A 547 c nu0, no turbulence model): nu_t = c kappa u* z' (1 - z'/h) + nu0 at the centres of the layers,
//  u* from the log law of the bottom layer (col_ustar); every column with its ghost cells (cells kind with nk 1)
//  a: [0] WL, [1] U, [2] V, [3] ks, [4] DZN, [5] EV (out); b: [6] wet
NHF_INL void nhk_sev(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = (g/P.nk)%P.nj + P.j0;
    const int i = g/(P.nk*P.nj) + P.i0;
    const int q = nhf_s(P,i,j);
    const int c = nhf_c(P,i,j,0);
    const device sfr *dzn = F + P.a[4];
    const sfr h = F[P.a[0]+q];

    sfr ustar = 0.0f;

    if(h>P.a544 && B[P.a[6]+q]==1)
    {
    const sfr dn = dzn[P.mg]*h;
    sfr ks = F[P.a[3]+q];
    if(ks<=0.0f)
    ks = 0.0001f;
    sfr z0 = 0.5f*dn;
    if(30.0f*z0<ks)
    z0 = ks/30.0f;
    const sfr uplus = 2.5f*nhf_max(1.0f,nhf_log(30.0f*(z0/ks)));
    const sfr u = F[P.a[1]+c], v = F[P.a[2]+c];
    const sfr ub = nhf_sqrt(u*u + v*v*P.ydir);
    ustar = ub/uplus;
    }

    sfr zs = 0.0f;

    for(int k=0; k<P.knoz; ++k)
    {
    const sfr sc = zs + 0.5f*dzn[k+P.mg];
    zs += dzn[k+P.mg];
    const sfr nun = P.a547c*ustar*sc*(1.0f-sc)*nhf_max(h,0.0f);

        if(P.a[7]<0)
        F[P.a[5]+c+k] = nun + P.a547n;

        // A 623: damped by the stability functions of the gradient Richardson number (nhflow_ri, nhflow_fm, nhflow_fh;
        // a[7] N2, [8] KV, [9] ZP; r[6] sigma_t, r[18] .. r[21] A 625)
        else
        {
            const int K = P.knoz;
            const sfr n2 = F[P.a[7]+c+k] - P.r[50];   // N^2 above its noise floor, r[51] the floor of S^2 (as nhflow_ri)
            sfr Ri = 0.0f;

            if(K>=2 && h>P.a544 && n2>0.0f)
            {
            const int k0 = k>0 ? k-1 : 0, k1 = k<K-1 ? k+1 : K-1;
            const sfr dz = (F[P.a[9]+k1+P.mg] - F[P.a[9]+k0+P.mg])*h;
            const sfr du = (F[P.a[1]+c+k1] - F[P.a[1]+c+k0])/dz;
            const sfr dv = P.jdir==1 ? (F[P.a[2]+c+k1] - F[P.a[2]+c+k0])/dz : 0.0f;
            const sfr s2 = du*du + dv*dv;
            Ri = n2/(s2>P.r[51] ? s2 : P.r[51]);
            }

            const sfr fm = Ri>0.0f ? nhf_pow(1.0f + P.r[18]*Ri,P.r[19]) : 1.0f;
            const sfr fh = Ri>0.0f ? nhf_pow(1.0f + P.r[20]*Ri,P.r[21]) : 1.0f;
            F[P.a[5]+c+k] = nun*fm + P.a547n;
            F[P.a[8]+c+k] = (nun*fh + P.a547n)/P.r[6];
        }
    }
}

)

#endif
