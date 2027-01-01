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

#ifndef NHFLOW_DEVICE_KERNELS_NH_H_
#define NHFLOW_DEVICE_KERNELS_NH_H_

//  The non-hydrostatic pressure in the semi-implicit step (A 510 12/13 with A 520 > 0) of the NHFLOW device path (N 60):
//  the coupled system of the free surface and the pressure of nhflow_momentum_SI_nh.cpp on one grid, Cartesian or
//  curvilinear (P.cv >= 0: the distances, lengths, areas and normals of the faces from NA_SGE).  Included
//  in nhflow_device_kernels.h, written in the same subset of C++ and MSL (stringified into nhf_kernel_source_nh for the
//  Metal GPU).  The driver: nhflow_device_nh.cpp.
//
//  Unknowns of a column: B = K+1 numbers, the change of the water level over the step, de = eta^{n+1} - eta^n, and phi of
//  the K layers (on their lower interfaces).  The change, not the level: in single precision a level of some metres holds
//  a change of 1e-7 m only.  The rows as the CPU, in metres (times dt^2/2 h_k ..: nh_solve_mg).  The system is
//  solved for the correction of the state (de, phi) with the residual of the full step as the right-hand side.
//
//  The step
//    nhk_cprep     nh_levels, nh_prepare: the depth of t^{n+1/2}, the non-hydrostatic columns, w*
//    nhk_cguess    the state of the start of the solve, phi of the fourth-order part (ho_phi_corr)
//    nhk_cnq       nh_faces, ho_phi_corr: the discharges of phi on the faces
//    nhk_ccor      nh_curv_phi_corr: their explicit part on a curvilinear grid that is not orthogonal
//    nhk_cres      nh_eval: the residual of the rows of a column, b = -F
//    nhk_casm      nh_dfaces, nh_assemble_col: the blocks of a column
//    nhk_cupd      the correction of the solve
//
//  The solver (the vectors have one ghost column on every side, zero: column (ix,iy) at ((ix+1)(ny+2) + iy+1) B).  The
//  matrix of a level, per column q = ix ny + iy: D the diagonal block in full, row-major (B B numbers); O the couplings to
//  the columns +x, -x, +y, -y, 4 B - 4 numbers each: row 0 in full (B), the rows r = 1 .. B-1 their entries at the unknowns
//  0, r, r+1 (the last row 0, r); V the inverse of D.
//  Multigrid as nhflow_si_nhmg: red-black block Gauss-Seidel over the columns (all unknowns of a column at once), V(1,1);
//  aggregates of rx x ry columns, restriction the sum, prolongation constant, the coarse couplings the sum of the fine ones
//  over the distance of the coarse columns in fine ones, the rest to the diagonal block.  From zero, after the half sweeps
//  of colour 0 and 1 the residual is zero in colour 1 and -O x in colour 0; the half sweep of colour 0 after the coarse
//  correction does not read colour 0, so only colour 1 is corrected.
//    nhk_csmo      half a sweep of colour ti[6]; ti[7] 1: x = 0 before (no neighbours), 2: as 1, and x = 0 written into the
//                  other colour (several grids: the columns around them are copies of it)
//    nhk_crst      the coarse right-hand side from the residuals of colour 0 (ti[6]: the colour 0 of column (0,0))
//    nhk_cprl      x += P x_coarse in colour 1
//    nhk_ccrs      D and O of a coarse column
//    nhk_cinv      V = D^-1
//    nhk_capl      y = A x; form 1: y = b - A x, 2: y = b + A x
//    nhk_cdot      partial sums of w.v0 .. w.v(nv-1) per part of 32 columns, nv = ti[7] <= 4; form 1: w.w and max |w|;
//                  form 2: w.w as the fifth sum
//    nhk_csum      ti[7] sums (form 1: the second one the maximum) of the partial sums, in two stages: ti[6] 0 groups of 96
//                  parts, 1 the sums of the groups into the scalars at ti[8]
//    nhk_csub      w -= s0 v0 + .. , nv = ti[7] vectors, the scalars at ti[8]; form 1: the partial sums of w.w of the result
//    nhk_cscl      w /= sqrt(s) of the scalar at ti[8]; form 1: y = w / sqrt(s)
//    nhk_cadd      x += r[45] z0 + .. + r[48] z3
//  ti: [0] nx, [1] ny, [2] cx, [3] cy (the next coarser level), [4] rx, [5] ry, [6] colour, [7] first, [8] slot, [9] parts,
//  [10] 1: the smoother and the restriction in half precision (the couplings and the inverses as nhk_cinv leaves them)
//
//  NHF_KB: the number of unknowns of a column; on Metal a constant of the compilation (nhflow_device_metal.cpp)

//  (1: the eta system of the refined grids alone, the launches with knoz 0).  NHF_NS: the numbers of a coupling block.  With
//  one unknown D holds the sum of the row and not the diagonal entry (nhk_cerow): the product takes the differences of the
//  columns, so that a small level on deep water keeps its digits in single precision

//
//  nhf_h: a number in half precision (half in MSL), the couplings and inverses of the smoother.  The reference device keeps
//  them as sfr, rounded to the 11 digits (and to 2^-24 below 2^-14) of half precision

namespace nhk32
{
typedef float nhf_h;
inline float nhf_hf(nhf_h h) {return h;}
inline nhf_h nhf_toh(float x)
{
    if(x<6.103515625e-5f && x>-6.103515625e-5f)
    return std::nearbyint(x*16777216.0f)/16777216.0f;
    const volatile float c = 8193.0f*x;
    const volatile float d = c - x;
    return c - d;
}
}

namespace nhk64
{
typedef double nhf_h;
inline double nhf_hf(nhf_h h) {return h;}
inline nhf_h nhf_toh(double x) {return x;}
}

#define NHF_KB (P.knoz+1)
#define NHF_NS (NHF_KB>1 ? 4*NHF_KB-4 : 1)

#define NHF_DEVICE_SOURCE_NH(...)                                            \
    static const char *const nhf_kernel_source_nh = #__VA_ARGS__;            \
    namespace nhk32 { __VA_ARGS__ }                                          \
    namespace nhk64 { __VA_ARGS__ }

NHF_DEVICE_SOURCE_NH(

//  the limit of the interface slopes (r[46]: tan 30 deg)
NHF_INL sfr nhf_clim(sfr dz, sfr dx, sfr mx)
{
    const sfr s = dz/dx;
    return dx*(nhf_abs(s)<mx ? s : (s>0.0f ? mx : -mx));
}

//  ------------------------------------------------------------------------------------------------------ nh_prepare
//  a: [0] WL0, [1] WLh, [2] WLo, [3] the non-hydrostatic columns (0, 1), [4] w* (WH), [5] omegaF, [6] WH0, [7] WHp, [8] VISC,
//  [9] EV, [10] DZN, [11] DZP; b: [12] flagslice4 > 0, [13] wet, [14] deep; r: [45] dt/dt_old; P.si 256 (A 505 1): a: [15] the
//  rates of the relaxation zones, the inner part of a zone (sigma dt > 3, rz_nhcut) is hydrostatic.  form 1: a further solve of
//  the step, WLh as it is; [16] etaI of the estimate (tl2, else -1), [17] the depth
NHF_INL void nhk_cprep(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);
    const int K = P.knoz;

    if(B[P.a[12]+q]==0)
    {
    F[P.a[3]+q] = 0.0f;
    return;
    }

    const int c = nhf_c(P,i,j,0);
    const sfr h0 = F[P.a[0]+q];
    const sfr wo = F[P.a[2]+q];
    sfr hh = P.form==1 ? F[P.a[1]+q] : ((wo>0.0f && h0>P.a544) ? nhf_max(h0 + 0.5f*P.r[45]*(h0 - wo),P.a544) : h0);

    // the second pass of tl2: with eta^{n+1} of the estimate (mid_depths)
    if(P.form!=1 && P.a[16]>=0 && B[P.a[13]+q]==1 && h0>P.a545)
    {
    const sfr h1 = F[P.a[16]+q] + F[P.a[17]+q];

        if(h1>P.a545)
        hh = 0.5f*(h0 + h1);
    }

    F[P.a[1]+q] = hh;
    F[P.a[2]+q] = h0;

    const device nhf_u8 *fs = B + P.a[12];
    const device nhf_u8 *wt = B + P.a[13];
    const int jm = P.jmax;
    const bool dry = (fs[q-jm]>0 && wt[q-jm]!=1) || (fs[q+jm]>0 && wt[q+jm]!=1) || (fs[q-1]>0 && wt[q-1]!=1) || (fs[q+1]>0 && wt[q+1]!=1);
    F[P.a[3]+q] = (wt[q]==1 && h0>10.0f*P.a544 && B[P.a[14]+q]==1 && !dry) ? 1.0f : 0.0f;

    if((P.si&256)!=0 && nhf_max(F[P.a[15]+4*q],F[P.a[15]+4*q+2])>3.0f)
    F[P.a[3]+q] = 0.0f;

    if(wt[q]!=1)
    {
    for(int k=0; k<K; ++k)
    F[P.a[4]+c+k] = 0.0f;
    return;
    }

    sfr nu[32], cu[32], cl[32], cd[32], b[32], x[32], cp[32], x0[32], va[96];
    const int f1 = nhf_f(P,i,j,0);

    for(int k=0; k<K; ++k)
    {
    nu[k] = 0.0f;
    b[k] = F[P.a[7]+c+k];
    x0[k] = F[P.a[6]+c+k];
    }

    // (col_depth; without the second-order time levels the depth of t^n)
    const sfr hc = ((P.si&16)!=0 && h0>10.0f*P.a544 && hh>10.0f*P.a544) ? hh : h0;

    nhf_scoef(P,F+P.a[5],f1,f1,hc,nu,F+P.a[10],F+P.a[11],cu,cl,cd,va);
    if((P.si&16)!=0)
    nhf_sadvr(K,va,x0,b);
    nhf_ssolve(K,cu,cl,cd,0.0f,b,x,cp);

    for(int k=0; k<K; ++k)
    F[P.a[4]+c+k] = x[k];
}

//  the start of the solve: de and phi extrapolated in time (r[45] dt/dt_old, form 1: no step before), phi of the
//  fourth-order part of the faces (ho_phi_corr) the same one, everywhere
//  a: [0] de, [1] eta^n, [2] eta^{n-1}, [3] phi, [4] phi of the step before, [5] phi of the fourth-order part, [6] the
//  non-hydrostatic columns, [7] etaI; b: [8] flagslice4 > 0
//  form 2, a further solve of the step (nhco_it > 0): from eta^n and phi of the solve before
NHF_INL void nhk_cguess(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);

    // the boundary state of the open faces around the grid (nhk_sbc: etaI)
    if(B[P.a[8]+q]==0)
    {
    F[P.a[0]+q] = F[P.a[7]+q] - F[P.a[1]+q];
    return;
    }

    const int c = nhf_c(P,i,j,0);

    if(P.form==2)
    {
    F[P.a[0]+q] = 0.0f;
    F[P.a[7]+q] = F[P.a[1]+q];

        for(int k=0; k<P.knoz; ++k)
        {
        const sfr f = F[P.a[3]+c+k];
        F[P.a[5]+c+k] = f;
        F[P.a[3]+c+k] = F[P.a[6]+q]>0.5f ? f : 0.0f;
        }
    return;
    }

    const sfr r = P.form==1 ? 0.0f : P.r[45];
    const sfr e0 = F[P.a[1]+q];
    const sfr de = r*(e0 - F[P.a[2]+q]);
    const bool act = F[P.a[6]+q]>0.5f;

    F[P.a[0]+q] = de;
    F[P.a[7]+q] = e0 + de;
    F[P.a[2]+q] = e0;

    for(int k=0; k<P.knoz; ++k)
    {
    const sfr f = F[P.a[3]+c+k];
    const sfr e = f + r*(f - F[P.a[4]+c+k]);
    F[P.a[5]+c+k] = e;
    F[P.a[4]+c+k] = f;
    F[P.a[3]+c+k] = act ? e : 0.0f;
    }
}

//  -------------------------------------------------------------------------------------------------------- nh_faces
//  one face as nhk_sfup (P.form 1 x, 2 y), the discharges of phi per unit sigma, with the explicit fourth-order part
//  a: [0] H, [1] NQ, [2] phi, [3] phi of the fourth-order part, [4] WLh, [5] the bed, [6] DZN, [7] sigma of the interfaces,
//  [8] DXP / DYP, [9] hoC; b: [10] flagslice1 / 2, [11] flagslice4 > 0; r: [46] the limit of the slopes; a: [12] the geometry
//  (curvilinear grid), [13] the explicit part of a grid that is not orthogonal (nhk_ccor), -1 none
NHF_INL void nhk_cnq(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const bool xf = P.form==1;

    if(xf ? i>=P.knox-P.ulast : (P.jdir!=1 || j>=P.knoy-P.vlast))
    return;

    const int q = nhf_s(P,i,j);
    const int K = P.knoz;
    const int c = nhf_c(P,i,j,0);
    const int st = xf ? P.jmax : 1;
    const sfr H = F[P.a[0]+q];
    device sfr *NQ = F + P.a[1] + c;

    if(B[P.a[10]+q]==0 || B[P.a[11]+q]==0 || B[P.a[11]+q+st]==0 || !(H>0.0f))
    {
    for(int k=0; k<K; ++k)
    NQ[k] = 0.0f;
    return;
    }

    const int sc = xf ? P.sjk : P.kmax;
    const device sfr *ph = F + P.a[2] + c;
    const device sfr *pe = F + P.a[3] + c;
    const sfr hL = F[P.a[4]+q];
    const sfr hR = F[P.a[4]+q+st];
    const sfr zL = F[P.a[5]+q];
    const sfr zR = F[P.a[5]+q+st];
    const sfr dn = P.cv>=0 ? nhf_sg(F,P.a[12],q,xf ? 0 : 1) : F[P.a[8]+(xf ? i : j)+P.mg];
    const device sfr *dz = F + P.a[6] + P.mg;
    const device sfr *zn = F + P.a[7];
    const sfr cf = (hL+hR)>0.0f ? H/(dn*(hL + hR)) : 0.0f;
    const bool ho = (P.si&(xf ? 32 : 64))!=0 && nhf_shof(F+P.a[9],q,st);

    sfr sl = nhf_clim((zR + zn[0]*hR) - (zL + zn[0]*hL),dn,P.r[46]);
    sfr fL = ph[0];
    sfr fR = ph[sc];

    if(ho)
    {
    fL -= (pe[sc] - 2.0f*pe[0] + pe[-sc])/12.0f;
    fR -= (pe[2*sc] - 2.0f*pe[sc] + pe[0])/12.0f;
    }

    for(int k=0; k<K; ++k)
    {
    const sfr s = dz[k];
    const sfr su = nhf_clim((zR + zn[k+1]*hR) - (zL + zn[k+1]*hL),dn,P.r[46]);
    sfr uL = 0.0f;
    sfr uR = 0.0f;

        if(k<K-1)
        {
        uL = ph[k+1];
        uR = ph[sc+k+1];

            if(ho)
            {
            uL -= (pe[sc+k+1] - 2.0f*pe[k+1] + pe[k+1-sc])/12.0f;
            uR -= (pe[2*sc+k+1] - 2.0f*pe[sc+k+1] + pe[k+1])/12.0f;
            }
        }

    // (h_L - s_l) phi_L - (h_R + s_l) phi_R + (h_L + s_u) phi_L^up - (h_R - s_u) phi_R^up, the layer h = WL dsig
    NQ[k] = P.dt*((s*hL - sl)*fL - (s*hR + sl)*fR + (s*hL + su)*uL - (s*hR - su)*uR)*cf/s;

    sl = su;
    fL = uL;
    fR = uR;
    }

    if(P.a[13]>=0)
    for(int k=0; k<K; ++k)
    NQ[k] += F[P.a[13]+c+k];
}

//  fcorr of a face as the sum of differences: per cell of the face the factors of f(E) - f(W) and f(N) - f(S) and the sides
//  that enter (nhf_scgrad: the wet neighbours; without a fluid neighbour on both sides of a direction no difference)
//  sd: E, W, N, S of the cell (1 the neighbour, 0 the cell itself)
NHF_INL void nhf_cgcoef(const nhf_par P, const device sfr *F, int g0, const device nhf_u8 *fs4, const device nhf_u8 *wet, int q,
                        sfr kx, sfr ky, thread sfr *cf, thread int *sd)
{
    const int jm = P.jmax;
    const bool inE = fs4[q+jm]>0, inW = fs4[q-jm]>0, inN = fs4[q+1]>0, inS = fs4[q-1]>0;
    const bool gh = (!inE && !inW) || (!inN && !inS);
    bool e = inE && (gh || wet[q+jm]==1), w = inW && (gh || wet[q-jm]==1);
    bool n = inN && (gh || wet[q+1]==1), s = inS && (gh || wet[q-1]==1);

    sd[0] = e ? 1 : 0;
    sd[1] = w ? 1 : 0;
    sd[2] = n ? 1 : 0;
    sd[3] = s ? 1 : 0;

    // the geometry of a direction without a wet neighbour: the fluid neighbours, without one the ghost cells
    if(gh)
    e = w = n = s = true;

    if(!e && !w)
    {
    e = inE;
    w = inW;
    }

    if(!n && !s)
    {
    n = inN;
    s = inS;
    }

    const sfr xe = (e ? nhf_sg(F,g0,q,13) : 0.0f) + (w ? nhf_sg(F,g0,q-jm,13) : 0.0f);
    const sfr ye = (e ? nhf_sg(F,g0,q,14) : 0.0f) + (w ? nhf_sg(F,g0,q-jm,14) : 0.0f);
    const sfr xn = (n ? nhf_sg(F,g0,q,15) : 0.0f) + (s ? nhf_sg(F,g0,q-1,15) : 0.0f);
    const sfr yn = (n ? nhf_sg(F,g0,q,16) : 0.0f) + (s ? nhf_sg(F,g0,q-1,16) : 0.0f);
    const sfr det = xe*yn - ye*xn;

    cf[0] = nhf_abs(det)>0.0f ? (kx*yn - ky*xn)/det : 0.0f;
    cf[1] = nhf_abs(det)>0.0f ? (ky*xe - kx*ye)/det : 0.0f;
}

//  nh_curv_phi_corr: one face (P.form 1 x, 2 y), the non-orthogonal part of the discharges of phi with a phi of the step
//  before (extrapolated) or of the solve before; the bed, the depth and dsig h phi of the layers by nhf_cgcoef
//  a: [0] H, [1] the part, [2] phi, [3] WLh, [4] the bed, [5] DZN, [6] sigma of the interfaces, [7] the geometry; b: [8]
//  flagslice1 / 2, [9] flagslice4 > 0, [10] wet
NHF_INL void nhk_ccor(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const bool xf = P.form==1;

    if(xf ? i>=P.knox-P.ulast : (P.jdir!=1 || j>=P.knoy-P.vlast))
    return;

    const int q = nhf_s(P,i,j);
    const int K = P.knoz;
    const int c = nhf_c(P,i,j,0);
    const int st = xf ? P.jmax : 1;
    const int sc = xf ? P.sjk : P.kmax;
    const int g0 = P.a[7];
    const sfr H = F[P.a[0]+q];
    device sfr *NC = F + P.a[1] + c;
    const device sfr *hh = F + P.a[3];
    const device sfr *bed = F + P.a[4];
    const device nhf_u8 *fs = B + P.a[9];
    const sfr hf = 0.5f*(hh[q] + hh[q+st]);
    const sfr len = nhf_sg(F,g0,q,xf ? 2 : 3);

    // (a face of columns that are nearly dry: H_f/h_f has no bound)
    if(B[P.a[8]+q]==0 || fs[q]==0 || fs[q+st]==0 || !(H>0.0f) || !(hf>5.0f*P.a544) || !(len>0.0f))
    {
    for(int k=0; k<K; ++k)
    NC[k] = 0.0f;
    return;
    }

    const sfr kx = 0.5f*nhf_sg(F,g0,q,xf ? 9 : 11)/len;
    const sfr ky = 0.5f*nhf_sg(F,g0,q,xf ? 10 : 12)/len;

    // the eight columns of the two gradients
    sfr cf[4];
    int sd[8];
    nhf_cgcoef(P,F,g0,fs,B+P.a[10],q,kx,ky,cf,sd);
    nhf_cgcoef(P,F,g0,fs,B+P.a[10],q+st,kx,ky,cf+2,sd+4);

    sfr wg[8];
    int qs[8], cs[8];
    sfr cb = 0.0f, ch = 0.0f;

    for(int m=0; m<8; ++m)
    {
    const int s = m&3;
    const int dq = s==0 ? P.jmax : (s==1 ? -P.jmax : (s==2 ? 1 : -1));
    const int dc = s==0 ? P.sjk : (s==1 ? -P.sjk : (s==2 ? P.kmax : -P.kmax));
    wg[m] = ((s&1)==0 ? 1.0f : -1.0f)*cf[(m>>2)*2+(s>>1)];
    qs[m] = q + (m>3 ? st : 0) + sd[m]*dq;
    cs[m] = c + (m>3 ? sc : 0) + sd[m]*dc;
    // (the differences to the column of the face: the digits of the bed level)
    cb += wg[m]*(bed[qs[m]] - bed[q]);
    ch += wg[m]*(hh[qs[m]] - hh[q]);
    }

    const device sfr *ph = F + P.a[2];
    const device sfr *dz = F + P.a[5] + P.mg;
    const device sfr *zn = F + P.a[6];
    const sfr r = P.dt*H/hf;

    for(int k=0; k<K; ++k)
    {
    const bool up = k<K-1;
    sfr ca = 0.0f;

    for(int m=0; m<8; ++m)
    ca += wg[m]*hh[qs[m]]*0.5f*(ph[cs[m]+k] + (up ? ph[cs[m]+k+1] : 0.0f));

    const sfr fm = 0.5f*(ph[c+k] + ph[c+sc+k]);
    const sfr um = up ? 0.5f*(ph[c+k+1] + ph[c+sc+k+1]) : 0.0f;
    NC[k] = r*(-ca + (um*(cb + zn[k+1]*ch) - fm*(cb + zn[k]*ch))/dz[k]);
    }
}

//  the interface slopes of a column (nh_prepare): the slope of t^n and the factor of the change of the level (0 at the
//  limit) of the interfaces m = 0 .. K; en: the four neighbours of the slope +x, -x, +y, -y as offsets in the slice (st, 0:
//  the column itself, -9999: an open boundary, no change); dd: [0], [1] the distances, on a curvilinear grid those along the
//  index directions, [2] .. [5] the transform of the velocities to them (nh_curv_metric, nh_curv_vel)
//  a (as nhk_casm): [6] the bed, [7] WL0, [13] DXP, [14] DYP, [16] sigma, [21] the walls, [22] WL of the boundary state
NHF_INL void nhf_cslope(const nhf_par P, const device sfr *F, const device nhf_u8 *B, int i, int j, int q, thread sfr *sx, thread sfr *sy,
                        thread sfr *fc, thread int *en, thread sfr *dd)
{
    const device nhf_u8 *fs = B + P.a[25];
    const device sfr *bed = F + P.a[6];
    const device sfr *wl = F + P.a[7];
    const device sfr *wall = F + P.a[21] + 4*q;
    const device sfr *zn = F + P.a[16];
    const device sfr *dxp = F + P.a[13] + i + P.mg;
    const device sfr *dyp = F + P.a[14] + j + P.mg;
    const int jm = P.jmax;
    const bool ie = fs[q+jm]>0;
    const bool iw = fs[q-jm]>0;
    const bool in = fs[q+1]>0;
    const bool is = fs[q-1]>0;
    // (the walls: x-, x+, y-, y+)
    const bool oe = !ie && wall[1]<0.5f;
    const bool ow = !iw && wall[0]<0.5f;
    const bool on = !in && wall[3]<0.5f;
    const bool os = !is && wall[2]<0.5f;

    const sfr b0 = bed[q];
    const sfr h0 = wl[q];
    const sfr be = ie ? bed[q+jm] : b0;
    const sfr he = ie ? wl[q+jm] : (oe ? nhf_max(F[P.a[22]+q+jm],0.0f) : h0);
    const sfr bw = iw ? bed[q-jm] : b0;
    const sfr hw = iw ? wl[q-jm] : (ow ? nhf_max(F[P.a[22]+q-jm],0.0f) : h0);
    const sfr bn = in ? bed[q+1] : b0;
    const sfr hn = in ? wl[q+1] : (on ? nhf_max(F[P.a[22]+q+1],0.0f) : h0);
    const sfr bs = is ? bed[q-1] : b0;
    const sfr hs = is ? wl[q-1] : (os ? nhf_max(F[P.a[22]+q-1],0.0f) : h0);

    en[0] = oe ? -9999 : (ie ? jm : 0);
    en[1] = ow ? -9999 : (iw ? -jm : 0);
    en[2] = on ? -9999 : (in ? 1 : 0);
    en[3] = os ? -9999 : (is ? -1 : 0);

    dd[0] = ((ie || oe) ? dxp[0] : 0.0f) + ((iw || ow) ? dxp[-1] : 0.0f);
    dd[1] = ((in || on) ? dyp[0] : 0.0f) + ((is || os) ? dyp[-1] : 0.0f);

    if(P.cv>=0)
    {
    const int g0 = P.a[42];
    // the vectors to the neighbours: their centres, at an open side the normal distance of the face
    sfr e1x = ie ? nhf_sg(F,g0,q,13) : (oe ? nhf_sg(F,g0,q,5)*nhf_sg(F,g0,q,0) : 0.0f);
    sfr e1y = ie ? nhf_sg(F,g0,q,14) : (oe ? nhf_sg(F,g0,q,6)*nhf_sg(F,g0,q,0) : 0.0f);
    e1x += iw ? nhf_sg(F,g0,q-jm,13) : (ow ? nhf_sg(F,g0,q-jm,5)*nhf_sg(F,g0,q-jm,0) : 0.0f);
    e1y += iw ? nhf_sg(F,g0,q-jm,14) : (ow ? nhf_sg(F,g0,q-jm,6)*nhf_sg(F,g0,q-jm,0) : 0.0f);
    sfr e2x = in ? nhf_sg(F,g0,q,15) : (on ? nhf_sg(F,g0,q,7)*nhf_sg(F,g0,q,1) : 0.0f);
    sfr e2y = in ? nhf_sg(F,g0,q,16) : (on ? nhf_sg(F,g0,q,8)*nhf_sg(F,g0,q,1) : 0.0f);
    e2x += is ? nhf_sg(F,g0,q-1,15) : (os ? nhf_sg(F,g0,q-1,7)*nhf_sg(F,g0,q-1,1) : 0.0f);
    e2y += is ? nhf_sg(F,g0,q-1,16) : (os ? nhf_sg(F,g0,q-1,8)*nhf_sg(F,g0,q-1,1) : 0.0f);
    dd[0] = nhf_sqrt(e1x*e1x + e1y*e1y);
    dd[1] = nhf_sqrt(e2x*e2x + e2y*e2y);

        // no neighbour along a direction: the direction of its face normal
        if(!(dd[0]>0.0f))
        {
        e1x = nhf_sg(F,g0,q,5);
        e1y = nhf_sg(F,g0,q,6);
        }

        if(!(dd[1]>0.0f))
        {
        e2x = nhf_sg(F,g0,q,7);
        e2y = nhf_sg(F,g0,q,8);
        }

    const sfr det = e1x*e2y - e1y*e2x;
    const sfr r1 = nhf_abs(det)>0.0f ? dd[0]/det : 0.0f;
    const sfr r2 = nhf_abs(det)>0.0f ? dd[1]/det : 0.0f;
    dd[2] = e2y*r1;
    dd[3] = -e2x*r1;
    dd[4] = -e1y*r2;
    dd[5] = e1x*r2;
    }

    const sfr mx = P.r[46];

    for(int m=0; m<=P.knoz; ++m)
    {
    const sfr ax = dd[0]>0.0f ? ((be + zn[m]*he) - (bw + zn[m]*hw))/dd[0] : 0.0f;
    const sfr ay = dd[1]>0.0f ? ((bn + zn[m]*hn) - (bs + zn[m]*hs))/dd[1] : 0.0f;
    const sfr sm = nhf_sqrt(ax*ax + ay*ay);

        if(sm>mx)
        {
        sx[m] = ax*(mx/sm);
        sy[m] = ay*(mx/sm);
        fc[m] = 0.0f;
        }

        else
        {
        sx[m] = ax;
        sy[m] = ay;
        fc[m] = 1.0f;
        }
    }
}

//  ------------------------------------------------------------------------------------------------ the rows of a column
//  the arrays of nhk_casm and nhk_cres
//  a: [0] Hx, [1] Hy, [2] Rx, [3] Ry, [4] kx, [5] ky, [6] the bed, [7] WL0, [8] WLh, [9] the non-hydrostatic columns, [10] the
//  wet area of the mass rows, [11] DXN, [12] DYN, [13] DXP, [14] DYP, [15] DZN, [16] sigma of the interfaces, [17] UHD,
//  [18] VHD, [19] accU, [20] accV, [21] the walls (4 per column), [22] WL of the boundary state, [23] D, [24] O, [26] eta^n,
//  [27] de, [28] Tx, [29] Ty, [30] Qx, [31] Qy, [32] phi, [33] w*, [34] b, [35] the still water depth, [37] the numbers of the
//  step of the boundary faces, [38] their static numbers, [39] their layers; b: [25] flagslice4 > 0; i: [36] per column the
//  boundary faces of its sides +x, -x, +y, -y (-1 none), [40] the boundary faces (nhk_sbc); P.si 256 (A 505 1): a: [41] the
//  rates and targets of the relaxation zones; P.cv >= 0: a: [42] the geometry
//  b = -F(de, phi): the mass row, the constraint rows of a non-hydrostatic column in metres
NHF_INL void nhk_cres(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);
    const int K = P.knoz;
    device sfr *b = F + P.a[34] + ((g/P.nj+1)*(P.nj+2) + g%P.nj+1)*NHF_KB;

    for(int r=0; r<=K; ++r)
    b[r] = 0.0f;

    if(B[P.a[25]+q]==0)
    return;

    const int c = nhf_c(P,i,j,0);
    const device sfr *dz = F + P.a[15] + P.mg;
    const device sfr *de = F + P.a[27];
    // the face lengths over the area of the column
    sfr rE = 1.0f/F[P.a[11]+i+P.mg];
    sfr rN = 1.0f/F[P.a[12]+j+P.mg];
    sfr rW = rE;
    sfr rS = rN;

    if(P.cv>=0)
    {
    const int g0 = P.a[42];
    const sfr ra = 1.0f/nhf_sg(F,g0,q,4);
    rE = nhf_sg(F,g0,q,2)*ra;
    rW = nhf_sg(F,g0,q-P.jmax,2)*ra;
    rN = nhf_sg(F,g0,q,3)*ra;
    rS = nhf_sg(F,g0,q-1,3)*ra;
    }

    const sfr wl0 = F[P.a[7]+q];
    const sfr pw = F[P.a[10]+q];
    const sfr e0 = F[P.a[26]+q];
    const sfr dep = F[P.a[35]+q];

    const device sfr *Tx = F + P.a[28] + c;
    const device sfr *Ty = F + P.a[29] + c;
    sfr s = 0.0f;

    for(int k=0; k<K; ++k)
    s += dz[k]*(P.cv>=0 ? Tx[k]*rE - Tx[k-P.sjk]*rW + Ty[k]*rN - Ty[k-P.kmax]*rS
                        : (Tx[k] - Tx[k-P.sjk])*rE + (Ty[k] - Ty[k-P.kmax])*rN);

    if(pw>0.5f && nhf_abs(e0 + dep - wl0)<=P.r[54]*(wl0 + 1.0f))
    b[0] = -(de[q] + P.dt*s);
    else
    b[0] = -(pw*(e0 + de[q] + dep) - wl0 + P.dt*s);

    if((P.si&256)!=0)
    b[0] -= F[P.a[41]+4*q+2]*(e0 + de[q] - F[P.a[41]+4*q+3]);

    if(F[P.a[9]+q]<0.5f)
    return;

    sfr sx[33], sy[33], fc[33], dd[6];
    int en[4];
    nhf_cslope(P,F,B,i,j,q,sx,sy,fc,en,dd);

    // the interface slopes of the geometry of t^{n+1}
    const sfr gx = dd[0]>0.0f ? ((en[0]>-9999 ? de[q+en[0]] : 0.0f) - (en[1]>-9999 ? de[q+en[1]] : 0.0f))/dd[0] : 0.0f;
    const sfr gy = dd[1]>0.0f ? ((en[2]>-9999 ? de[q+en[2]] : 0.0f) - (en[3]>-9999 ? de[q+en[3]] : 0.0f))/dd[1] : 0.0f;

    const sfr H1 = nhf_max(2.0f*F[P.a[8]+q] - wl0,P.a544);
    const sfr iH = 1.0f/H1;
    const device sfr *zn = F + P.a[16];
    const device sfr *Qx = F + P.a[30] + c;
    const device sfr *Qy = F + P.a[31] + c;
    const device sfr *ph = F + P.a[32] + c;
    const sfr dh = P.dt*H1;

    // u, v of [u . grad z]: the predictor and the acceleration of the step before
    sfr um = (F[P.a[17]+c] + dh*F[P.a[19]+c])*iH;
    sfr vm = (F[P.a[18]+c] + dh*F[P.a[20]+c])*iH;

        if(P.cv>=0)
        {
        const sfr u = um, v = vm;
        um = dd[2]*u + dd[3]*v;
        vm = dd[4]*u + dd[5]*v;
        }

    sfr ax = sx[0] + fc[0]*zn[0]*gx;
    sfr ay = sy[0] + fc[0]*zn[0]*gy;
    sfr wlo = um*ax + vm*ay;

    for(int k=0; k<K; ++k)
    {
    const sfr h = H1*dz[k];
    sfr uk = (F[P.a[17]+c+k] + dh*F[P.a[19]+c+k])*iH;
    sfr vk = (F[P.a[18]+c+k] + dh*F[P.a[20]+c+k])*iH;

        if(P.cv>=0)
        {
        const sfr u = uk, v = vk;
        uk = dd[2]*u + dd[3]*v;
        vk = dd[4]*u + dd[5]*v;
        }

    const sfr bx = sx[k+1] + fc[k+1]*zn[k+1]*gx;
    const sfr by = sy[k+1] + fc[k+1]*zn[k+1]*gy;
    const sfr up = k<K-1 ? ph[k+1] : 0.0f;

    sfr D = dz[k]*(P.cv>=0 ? Qx[k]*rE - Qx[k-P.sjk]*rW + Qy[k]*rN - Qy[k-P.kmax]*rS
                           : (Qx[k] - Qx[k-P.sjk])*rE + (Qy[k] - Qy[k-P.kmax])*rN);
    D -= uk*bx + vk*by - (um*ax + vm*ay);

    const sfr wk = F[P.a[33]+c+k]*iH - P.dt*(up - ph[k])/h;
    const sfr wup = 2.0f*wk - wlo;
    D += wup - wlo;
    wlo = wup;

    b[1+k] = -D*h*P.dt;

    um = uk;
    vm = vk;
    ax = bx;
    ay = by;
    }
}

//  the blocks of a column: the derivatives of the rows with respect to (de, phi) of the column and its four neighbours
NHF_INL void nhk_casm(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);
    const int K = P.knoz;
    const int NB = NHF_KB;
    const int NS = 4*NB-4;
    const int qc = g;
    device sfr *O = F + P.a[24] + qc*4*NS;
    device sfr *Do = F + P.a[23] + qc*NB*NB;
    sfr D[33*33];

    for(int r=0; r<NB*NB; ++r)
    D[r] = 0.0f;

    for(int r=0; r<4*NS; ++r)
    O[r] = 0.0f;

    const bool fl = B[P.a[25]+q]>0;
    const bool act = fl && F[P.a[9]+q]>0.5f;

    const bool rz = (P.si&256)!=0;

    D[0] = fl ? F[P.a[10]+q] + (rz ? F[P.a[41]+4*q+2] : 0.0f) : 1.0f;

    if(!act)
    for(int r=1; r<NB; ++r)
    D[r*NB+r] = 1.0f;

    if(fl)
    {
    const int c = nhf_c(P,i,j,0);
    const device sfr *dz = F + P.a[15] + P.mg;
    const device sfr *zn = F + P.a[16];
    const sfr wl0 = F[P.a[7]+q];
    const sfr H1 = nhf_max(2.0f*F[P.a[8]+q] - wl0,P.a544);
    const sfr dt = P.dt;

        // the faces +x, -x, +y, -y
        for(int f=0; f<4; ++f)
        {
        const bool xf = f<2;
        const bool lo = (f==0 || f==2);              // the column is the left (lower) one of the face
        const int st = xf ? P.jmax : 1;
        const int nb = lo ? q+st : q-st;             // the neighbour
        const int qf = lo ? q : q-st;                // the index of the face
        const int cf = c - (lo ? 0 : (xf ? P.sjk : P.kmax));
        const sfr area = P.cv>=0 ? (lo ? 1.0f : -1.0f)*nhf_sg(F,P.a[42],qf,xf ? 2 : 3)/nhf_sg(F,P.a[42],q,4)
                                 : (lo ? 1.0f : -1.0f)/(xf ? F[P.a[11]+i+P.mg] : F[P.a[12]+j+P.mg]);
        const sfr H = xf ? F[P.a[0]+qf] : F[P.a[1]+qf];
        const device sfr *R = F + (xf ? P.a[2] : P.a[3]) + cf;
        const int bf = I[P.a[36]+4*q+f];
        device sfr *Of = O + f*NS;

            // an open boundary face of the step: the derivative with respect to the level of the column
            if(bf>=0 && F[P.a[37]+5*bf]!=0.0f)
            {
            const device sfr *fd = F + P.a[37] + 5*bf;
            const device sfr *lay = F + P.a[39] + 5*K*bf;
            const int type = I[P.a[40]+10*bf+8];
            const sfr s = sfr(I[P.a[40]+10*bf+9]);
            const bool inw = fd[2] - fd[3]*F[P.a[26]+q]>0.0f;

                for(int k=0; k<K; ++k)
                {
                sfr a = 0.0f;

                if(type==2 && H>0.0f)
                a = -dt*P.g*H*P.th*s/F[P.a[38]+5*bf]*R[k];

                if(type==3 || type==4)
                a = -s*fd[3]*(inw ? lay[k] : lay[K+k]);

                D[0] += dt*P.th*dz[k]*area*a;

                if(act)
                D[(1+k)*NB] += H1*dz[k]*dt*dz[k]*area*a;
                }
            continue;
            }

        if(!(H>0.0f) || B[P.a[25]+nb]==0)
        continue;

        const sfr dn = P.cv>=0 ? nhf_sg(F,P.a[42],qf,xf ? 0 : 1)
                               : (xf ? F[P.a[13]+(lo ? i : i-1)+P.mg] : F[P.a[14]+(lo ? j : j-1)+P.mg]);
        const sfr kk = xf ? F[P.a[4]+qf] : F[P.a[5]+qf];
        const int L = lo ? q : nb;
        const int Q = lo ? nb : q;
        const sfr hL = F[P.a[8]+L];
        const sfr hR = F[P.a[8]+Q];
        const sfr zL = F[P.a[6]+L];
        const sfr zR = F[P.a[6]+Q];
        const sfr aL = F[P.a[9]+L]>0.5f ? 1.0f : 0.0f;
        const sfr aR = F[P.a[9]+Q]>0.5f ? 1.0f : 0.0f;
        const sfr fz = rz ? 1.0f/(1.0f + 0.5f*(F[P.a[41]+4*L+(xf ? 0 : 1)] + F[P.a[41]+4*Q+(xf ? 0 : 1)])) : 1.0f;
        const sfr cc = (hL+hR)>0.0f ? fz*H/(dn*(hL + hR)) : 0.0f;
        sfr sl = nhf_clim((zR + zn[0]*hR) - (zL + zn[0]*hL),dn,P.r[46]);

            for(int k=0; k<K; ++k)
            {
            const sfr s = dz[k];
            const sfr su = nhf_clim((zR + zn[k+1]*hR) - (zL + zn[k+1]*hL),dn,P.r[46]);
            const sfr fk = dt*cc/s;
            const sfr a = (dt*P.g*H*P.th*R[k] + kk)/dn;
            const sfr pL0 =  aL*fk*(s*hL - sl);
            const sfr pR0 = -aR*fk*(s*hR + sl);
            const sfr pL1 = k<K-1 ?  aL*fk*(s*hL + su) : 0.0f;
            const sfr pR1 = k<K-1 ? -aR*fk*(s*hR - su) : 0.0f;
            sl = su;

            const sfr es = lo ? a : -a;
            const sfr s0 = lo ? pL0 : pR0;
            const sfr s1 = lo ? pL1 : pR1;
            const sfr n0 = lo ? pR0 : pL0;
            const sfr n1 = lo ? pR1 : pL1;

            // the mass row
            const sfr w0 = dt*P.th*s*area;
            D[0] += w0*es;
            D[1+k] += w0*s0;
            Of[0] -= w0*es;
            Of[1+k] += w0*n0;

                if(k<K-1)
                {
                D[2+k] += w0*s1;
                Of[2+k] += w0*n1;
                }

                // the constraint row of the layer
                if(act)
                {
                const sfr w = H1*s*dt*s*area;
                const int r = (1+k)*NB;
                const int e = NB + 3*k;
                D[r] += w*es;
                D[r+1+k] += w*s0;
                Of[e] -= w*es;
                Of[e+1] += w*n0;

                    if(k<K-1)
                    {
                    D[r+2+k] += w*s1;
                    Of[e+2] += w*n1;
                    }
                }
            }
        }

        if(act)
        {
        sfr sx[33], sy[33], fc[33], dd[6];
        int en[4];
        nhf_cslope(P,F,B,i,j,q,sx,sy,fc,en,dd);

        const sfr iH = 1.0f/H1;
        const sfr dh = dt*H1;
        sfr um = (F[P.a[17]+c] + dh*F[P.a[19]+c])*iH;
        sfr vm = (F[P.a[18]+c] + dh*F[P.a[20]+c])*iH;
        sfr wl[32];

            if(P.cv>=0)
            {
            const sfr u = um, v = vm;
            um = dd[2]*u + dd[3]*v;
            vm = dd[4]*u + dd[5]*v;
            }

        for(int k=0; k<K; ++k)
        wl[k] = 0.0f;

            for(int k=0; k<K; ++k)
            {
            const int r = (1+k)*NB;
            const int e = NB + 3*k;
            const sfr sc = H1*dz[k]*dt;
            sfr uk = (F[P.a[17]+c+k] + dh*F[P.a[19]+c+k])*iH;
            sfr vk = (F[P.a[18]+c+k] + dh*F[P.a[20]+c+k])*iH;

                if(P.cv>=0)
                {
                const sfr u = uk, v = vk;
                uk = dd[2]*u + dd[3]*v;
                vk = dd[4]*u + dd[5]*v;
                }

            // -[u . grad z]: the change of the level in the interface slopes
            const sfr cx = dd[0]>0.0f ? sc*(uk*zn[k+1]*fc[k+1] - um*zn[k]*fc[k])/dd[0] : 0.0f;
            const sfr cy = dd[1]>0.0f ? sc*(vk*zn[k+1]*fc[k+1] - vm*zn[k]*fc[k])/dd[1] : 0.0f;

            if(en[0]==0) D[r] -= cx; else if(en[0]>-9999) O[e] -= cx;
            if(en[1]==0) D[r] += cx; else if(en[1]>-9999) O[NS+e] += cx;
            if(en[2]==0) D[r] -= cy; else if(en[2]>-9999) O[2*NS+e] -= cy;
            if(en[3]==0) D[r] += cy; else if(en[3]>-9999) O[3*NS+e] += cy;

            um = uk;
            vm = vk;

            // the Keller box: w_k = w* - dt (phi_{k+1} - phi_k)/h_k, 2 w_k - 2 w_lo, w_lo' = 2 w_k - w_lo
            const sfr wc = dt/(H1*dz[k]);

                for(int m=0; m<K; ++m)
                {
                const sfr v = m==k ? wc : (m==k+1 ? -wc : 0.0f);
                D[r+1+m] += sc*(2.0f*v - 2.0f*wl[m]);
                wl[m] = 2.0f*v - wl[m];
                }
            }
        }
    }

    for(int r=0; r<NB*NB; ++r)
    Do[r] = D[r];
}

//  the correction of the solve; form 1: x = (0, phi) of the state (the residual of the start without phi)
//  a: [0] x, [1] de, [2] eta^n, [3] etaI, [4] phi, [5] the non-hydrostatic columns; b: [6] fs4 > 0
NHF_INL void nhk_cupd(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    // the columns of the solver from i0, j0 of the grid on (the blocks: without the columns around them)
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);
    const int c = nhf_c(P,i,j,0);
    const int v = ((g/P.nj+1)*(P.nj+2) + g%P.nj+1)*NHF_KB;

    if(P.form==1)
    {
    const bool on = B[P.a[6]+q]>0 && F[P.a[5]+q]>0.5f;
    device sfr *y = F + P.a[0] + v;
    y[0] = 0.0f;

    for(int k=0; k<P.knoz; ++k)
    y[1+k] = on ? F[P.a[4]+c+k] : 0.0f;

    return;
    }

    if(B[P.a[6]+q]==0)
    return;

    const device sfr *x = F + P.a[0] + v;
    const sfr de = F[P.a[1]+q] + x[0];
    F[P.a[1]+q] = de;
    F[P.a[3]+q] = F[P.a[2]+q] + de;

    if(F[P.a[5]+q]>0.5f)
    for(int k=0; k<P.knoz; ++k)
    F[P.a[4]+c+k] += x[1+k];
}

//  ------------------------------------------------------------------------------------------------------ the solver
NHF_INL int nhf_cv(const nhf_par P, int ix, int iy)
{
    return ((ix+1)*(P.ti[1]+2) + iy+1)*NHF_KB;
}

//  t += s (coupling block o) x
NHF_INL void nhf_cnb(const nhf_par P, const device sfr *o, const device sfr *x, thread sfr *t, sfr s)
{
    const int NB = NHF_KB;
    sfr a = 0.0f;

    for(int c=0; c<NB; ++c)
    a += o[c]*x[c];

    t[0] += s*a;

    if(NB==1)
    return;

    const sfr x0 = x[0];

    for(int r=1; r<NB-1; ++r)
    {
    const int e = NB+3*(r-1);
    t[r] += s*(o[e]*x0 + o[e+1]*x[r] + o[e+2]*x[r+1]);
    }

    const int e = NB+3*(NB-2);
    t[NB-1] += s*(o[e]*x0 + o[e+1]*x[NB-1]);
}

NHF_INL void nhf_cnbs(const nhf_par P, int ix, int iy, const device sfr *O, const device sfr *x, thread sfr *t, sfr s)
{
    const int NS = NHF_NS;
    const int q = (ix*P.ti[1] + iy)*4*NS;
    nhf_cnb(P,O+q,     x+nhf_cv(P,ix+1,iy),t,s);
    nhf_cnb(P,O+q+NS,  x+nhf_cv(P,ix-1,iy),t,s);
    nhf_cnb(P,O+q+2*NS,x+nhf_cv(P,ix,iy+1),t,s);
    nhf_cnb(P,O+q+3*NS,x+nhf_cv(P,ix,iy-1),t,s);
}

//  the same with the couplings in half precision; o: 4 NHF_NS numbers, sc: the scales of the column ([2] of the entries at the
//  first unknown, [3] of the others)
NHF_INL void nhf_cnbh(const nhf_par P, int ix, int iy, const device nhf_h *o, const device sfr *sc, const device sfr *X, thread sfr *t)
{
    const int NB = NHF_KB;
    const int NS = NHF_NS;
    const sfr s0 = sc[2];
    const sfr s1 = sc[3];

    for(int d=0; d<4; ++d)
    {
    const device sfr *x = X + nhf_cv(P,d==0 ? ix+1 : (d==1 ? ix-1 : ix),d==2 ? iy+1 : (d==3 ? iy-1 : iy));
    const device nhf_h *h = o + d*NS;
    const sfr x0 = s0*x[0];
    sfr a = 0.0f;

    for(int c=1; c<NB; ++c)
    a += nhf_hf(h[c])*x[c];

    t[0] -= nhf_hf(h[0])*x0 + s1*a;

    for(int r=1; r<NB; ++r)
    {
    const int e = NB+3*(r-1);
    t[r] -= nhf_hf(h[e])*x0 + s1*(nhf_hf(h[e+1])*x[r] + (r<NB-1 ? nhf_hf(h[e+2])*x[r+1] : 0.0f));
    }
    }
}

//  a: [0] O, [1] V, [2] b, [3] x; ti[10] 1: V in half precision, [4] O in half precision, [5] the scales (nhk_cinv)
NHF_INL void nhk_csmo(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int NB = NHF_KB;
    const int n2 = (P.ti[1]+1)/2;
    const int ix = g/n2;
    const int iy = 2*(g%n2) + ((ix^P.ti[6])&1);

    if(iy>=P.ti[1])
    {
    if(P.ti[7]==2)
    for(int r=0; r<NB; ++r)
    F[P.a[3]+nhf_cv(P,ix,iy^1)+r] = 0.0f;
    return;
    }

    const int v = nhf_cv(P,ix,iy);
    const device sfr *b = F + P.a[2] + v;
    const device sfr *V = F + P.a[1] + (ix*P.ti[1] + iy)*NB*NB;
    device sfr *x = F + P.a[3];
    sfr t[33];

    for(int r=0; r<NB; ++r)
    t[r] = b[r];

    if(P.ti[10]==1)
    {
    const int q = ix*P.ti[1] + iy;
    const device sfr *sc = F + P.a[5] + 4*q;
    const device nhf_h *h = (const device nhf_h*)(F + P.a[1]) + q*NB*NB;

    if(P.ti[7]==0)
    nhf_cnbh(P,ix,iy,(const device nhf_h*)(F + P.a[4]) + q*4*NHF_NS,sc,x,t);

    for(int r=0; r<NB; ++r)
    {
    sfr a = 0.0f;
    for(int c=0; c<NB; ++c)
    a += nhf_hf(h[r*NB+c])*t[c];
    x[v+r] = (r==0 ? sc[0] : sc[1])*a;
    }
    }

    else
    {
    if(P.ti[7]==0)
    nhf_cnbs(P,ix,iy,F+P.a[0],x,t,-1.0f);

    for(int r=0; r<NB; ++r)
    {
    sfr a = 0.0f;
    for(int c=0; c<NB; ++c)
    a += V[r*NB+c]*t[c];
    x[v+r] = a;
    }
    }

    if(P.ti[7]==2)
    {
    const int iz = iy^1;
    if(iz<P.ti[1])
    for(int r=0; r<NB; ++r)
    x[nhf_cv(P,ix,iz)+r] = 0.0f;
    }
}

//  a: [0] O, [1] x, [2] the coarse b; ti[10] 1: [3] O in half precision, [4] the scales
NHF_INL void nhk_crst(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int NB = NHF_KB;
    const int cx = g/P.ti[3];
    const int cy = g%P.ti[3];
    sfr t[33];

    for(int r=0; r<NB; ++r)
    t[r] = 0.0f;

    for(int a=0; a<P.ti[4]; ++a)
    for(int e=0; e<P.ti[5]; ++e)
    {
    const int ix = cx*P.ti[4]+a;
    const int iy = cy*P.ti[5]+e;
    if(ix<P.ti[0] && iy<P.ti[1] && ((ix+iy)&1)==P.ti[6])
    {
    const int q = ix*P.ti[1] + iy;
    if(P.ti[10]==1)
    nhf_cnbh(P,ix,iy,(const device nhf_h*)(F + P.a[3]) + q*4*NHF_NS,F+P.a[4]+4*q,F+P.a[1],t);
    else
    nhf_cnbs(P,ix,iy,F+P.a[0],F+P.a[1],t,-1.0f);
    }
    }

    device sfr *bc = F + P.a[2] + ((cx+1)*(P.ti[3]+2) + cy+1)*NB;

    for(int r=0; r<NB; ++r)
    bc[r] = t[r];
}

//  a: [0] the coarse x, [1] x
NHF_INL void nhk_cprl(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int n2 = (P.ti[1]+1)/2;
    const int ix = g/n2;
    const int iy = 2*(g%n2) + ((ix^1^P.ti[6])&1);

    if(iy>=P.ti[1])
    return;

    device sfr *x = F + P.a[1] + nhf_cv(P,ix,iy);
    const device sfr *xc = F + P.a[0] + ((ix/P.ti[4]+1)*(P.ti[3]+2) + iy/P.ti[5]+1)*NHF_KB;

    for(int r=0; r<NHF_KB; ++r)
    x[r] += xc[r];
}

//  t (B x B) += s (coupling block o)
NHF_INL void nhf_cfull(const nhf_par P, const device sfr *o, device sfr *t, sfr s)
{
    const int NB = NHF_KB;

    for(int c=0; c<NB; ++c)
    t[c] += s*o[c];

    for(int r=1; r<NB; ++r)
    {
    const int e = NB+3*(r-1);
    t[r*NB] += s*o[e];
    t[r*NB+r] += s*o[e+1];
    if(r<NB-1)
    t[r*NB+r+1] += s*o[e+2];
    }
}

//  a: [0] D, [1] O of the fine level, [2] D, [3] O of the coarse one
NHF_INL void nhk_ccrs(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int NB = NHF_KB;
    const int NS = NHF_NS;
    const int nx = P.ti[0];
    const int ny = P.ti[1];
    const int rx = P.ti[4];
    const int ry = P.ti[5];
    const int cx = g/P.ti[3];
    const int cy = g%P.ti[3];
    device sfr *D = F + P.a[2] + g*NB*NB;
    device sfr *O = F + P.a[3] + g*4*NS;

    for(int c=0; c<NB*NB; ++c)
    D[c] = 0.0f;

    for(int c=0; c<4*NS; ++c)
    O[c] = 0.0f;

    for(int a=0; a<rx; ++a)
    for(int e=0; e<ry; ++e)
    {
    const int ix = cx*rx+a;
    const int iy = cy*ry+e;

    if(ix>=nx || iy>=ny)
    continue;

    const device sfr *f = F + P.a[0] + (ix*ny + iy)*NB*NB;

    for(int c=0; c<NB*NB; ++c)
    D[c] += f[c];

        for(int d=0; d<4; ++d)
        {
        const int jx = ix + (d==0 ? 1 : (d==1 ? -1 : 0));
        const int jy = iy + (d==2 ? 1 : (d==3 ? -1 : 0));
        const device sfr *o = F + P.a[1] + (ix*ny + iy)*4*NS + d*NS;

        // (one unknown: D the sums of the rows, which a coupling inside the coarse column and the rest of a scaled one leave)
        if(jx>=0 && jy>=0 && jx<nx && jy<ny && jx/rx==cx && jy/ry==cy)
        {
        if(NB>1)
        nhf_cfull(P,o,D,1.0f);
        }

        else
        for(int c=0; c<NS; ++c)
        O[d*NS+c] += o[c];
        }
    }

    //  the couplings over the distance of the coarse columns (in fine ones), the row sums kept
    for(int d=0; d<4; ++d)
    {
    const bool xd = d<2;
    const int rr = xd ? rx : ry;
    const int nf = xd ? nx : ny;
    const int m = xd ? cx : cy;
    const int n = (d==0 || d==2) ? m+1 : m-1;

    if(rr==1)
    continue;

    // (beyond the edge the columns of another grid: a full coarse column; without another grid the coupling is 0)
    const int wi = (rr*(m+1)<nf ? rr*(m+1) : nf) - rr*m;
    const int wj = (n<0 || rr*n>=nf) ? rr : (rr*(n+1)<nf ? rr*(n+1) : nf) - rr*n;
    const sfr fc = 2.0f/sfr(wi+wj);
    if(NB>1)
    nhf_cfull(P,O+d*NS,D,1.0f-fc);

    for(int c=0; c<NS; ++c)
    O[d*NS+c] *= fc;
    }
}

//  a: [0] D, [1] V, [2] O (one unknown: the diagonal entry is D less the couplings): Gauss-Jordan in place, partial pivoting
//  by rows (a zero pivot: 1).  ti[10] 1: V in half precision and so the couplings at [3], with four scales per column at [4]:
//  the largest entry of the first row of V and of its other rows, of O at the first unknown (eta) and at the others (phi)
NHF_INL void nhk_cinv(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int NB = NHF_KB;
    const device sfr *D = F + P.a[0] + g*NB*NB;
    device sfr *V = F + P.a[1] + g*NB*NB;

    if(NB==1)
    {
    const device sfr *o = F + P.a[2] + 4*g;
    const sfr d = D[0] - (o[0] + o[1] + o[2] + o[3]);
    V[0] = d!=0.0f ? 1.0f/d : 1.0f;
    return;
    }

    sfr a[33*33];
    int pv[33];

    for(int c=0; c<NB*NB; ++c)
    a[c] = D[c];

    for(int k=0; k<NB; ++k)
    {
    int pr = k;
    sfr pm = nhf_abs(a[k*NB+k]);

    for(int r=k+1; r<NB; ++r)
    if(nhf_abs(a[r*NB+k])>pm)
    {
    pm = nhf_abs(a[r*NB+k]);
    pr = r;
    }

    pv[k] = pr;

    if(pr!=k)
    for(int c=0; c<NB; ++c)
    {
    const sfr h = a[k*NB+c];
    a[k*NB+c] = a[pr*NB+c];
    a[pr*NB+c] = h;
    }

    const sfr d = a[k*NB+k]!=0.0f ? 1.0f/a[k*NB+k] : 1.0f;
    a[k*NB+k] = 1.0f;

    for(int c=0; c<NB; ++c)
    a[k*NB+c] *= d;

        for(int r=0; r<NB; ++r)
        if(r!=k)
        {
        const sfr f = a[r*NB+k];
        a[r*NB+k] = 0.0f;
        if(f!=0.0f)
        for(int c=0; c<NB; ++c)
        a[r*NB+c] -= f*a[k*NB+c];
        }
    }

    for(int k=NB-1; k>=0; --k)
    if(pv[k]!=k)
    for(int r=0; r<NB; ++r)
    {
    const sfr h = a[r*NB+k];
    a[r*NB+k] = a[r*NB+pv[k]];
    a[r*NB+pv[k]] = h;
    }

    if(P.ti[10]==1)
    {
    const int NS = NHF_NS;
    const device sfr *o = F + P.a[2] + g*4*NS;
    device nhf_h *hv = (device nhf_h*)(F + P.a[1]) + g*NB*NB;
    device nhf_h *ho = (device nhf_h*)(F + P.a[3]) + g*4*NS;
    device sfr *sc = F + P.a[4] + 4*g;
    sfr m[4];

    for(int c=0; c<4; ++c)
    m[c] = 0.0f;

    for(int c=0; c<NB*NB; ++c)
    {
    const int b = c<NB ? 0 : 1;
    const sfr w = nhf_abs(a[c]);
    if(w>m[b])
    m[b] = w;
    }

    for(int c=0; c<4*NS; ++c)
    {
    const int e = c%NS;
    const int b = (e==0 || (e>=NB && (e-NB)%3==0)) ? 2 : 3;
    const sfr w = nhf_abs(o[c]);
    if(w>m[b])
    m[b] = w;
    }

    for(int c=0; c<4; ++c)
    {
    sc[c] = m[c];
    m[c] = m[c]>0.0f ? 1.0f/m[c] : 0.0f;
    }

    for(int c=0; c<NB*NB; ++c)
    hv[c] = nhf_toh(a[c]*m[c<NB ? 0 : 1]);

    for(int c=0; c<4*NS; ++c)
    {
    const int e = c%NS;
    ho[c] = nhf_toh(o[c]*m[(e==0 || (e>=NB && (e-NB)%3==0)) ? 2 : 3]);
    }

    return;
    }

    for(int c=0; c<NB*NB; ++c)
    V[c] = a[c];
}

//  a: [0] D, [1] O, [2] x, [3] y, [4] b (form 1: y = b - A x, 2: y = b + A x)
NHF_INL void nhk_capl(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int NB = NHF_KB;
    const int ix = g/P.ti[1];
    const int iy = g%P.ti[1];
    const int v = nhf_cv(P,ix,iy);
    const device sfr *x = F + P.a[2];
    const device sfr *D = F + P.a[0] + g*NB*NB;
    const sfr s = P.form==1 ? -1.0f : 1.0f;

    // one unknown: the sum of the row, and the differences
    if(NB==1)
    {
    const device sfr *o = F + P.a[1] + 4*g;
    const sfr c = x[v];
    const sfr a = D[0]*c + o[0]*(x[nhf_cv(P,ix+1,iy)] - c) + o[1]*(x[nhf_cv(P,ix-1,iy)] - c)
                         + o[2]*(x[nhf_cv(P,ix,iy+1)] - c) + o[3]*(x[nhf_cv(P,ix,iy-1)] - c);
    F[P.a[3]+v] = P.form>0 ? F[P.a[4]+v] + s*a : a;
    return;
    }

    sfr t[33];

    for(int r=0; r<NB; ++r)
    {
    sfr a = 0.0f;
    for(int c=0; c<NB; ++c)
    a += D[r*NB+c]*x[v+c];
    t[r] = s*a + (P.form>0 ? F[P.a[4]+v+r] : 0.0f);
    }

    nhf_cnbs(P,ix,iy,F+P.a[1],x,t,s);

    for(int r=0; r<NB; ++r)
    F[P.a[3]+v+r] = t[r];
}

//  a: [0] w, [1] .. [4] v0 .. v3, [5] the parts
NHF_INL void nhk_cdot(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int n1 = (P.ti[0]+2)*(P.ti[1]+2)*NHF_KB;
    const int L = 32*NHF_KB;
    const int e = (g+1)*L<n1 ? (g+1)*L : n1;
    const device sfr *w = F + P.a[0];
    sfr s0 = 0.0f;
    sfr s1 = 0.0f;
    sfr s2 = 0.0f;
    sfr s3 = 0.0f;
    sfr s4 = 0.0f;
    const int nv = P.ti[7];

    if(P.form==1)
    for(int q=g*L; q<e; ++q)
    {
    const sfr a = w[q];
    s0 += a*a;
    // (a value that is not finite must not get lost in the maximum)
    s1 = nhf_abs(a)<=s1 ? s1 : nhf_abs(a);
    }

    else
    for(int q=g*L; q<e; ++q)
    {
    const sfr a = w[q];
    s0 += a*F[P.a[1]+q];
    if(nv>1) s1 += a*F[P.a[2]+q];
    if(nv>2) s2 += a*F[P.a[3]+q];
    if(nv>3) s3 += a*F[P.a[4]+q];
    if(P.form==2) s4 += a*a;
    }

    F[P.a[5]+5*g] = s0;
    F[P.a[5]+5*g+1] = s1;
    F[P.a[5]+5*g+2] = s2;
    F[P.a[5]+5*g+3] = s3;
    F[P.a[5]+5*g+4] = s4;
}

//  a: [5] the parts, behind them the groups, [6] the scalars; the sums with the round-off carried along.  Two stages: one
//  thread of the GPU needs 0.1 us per term, 1 ms for the 8000 parts of 512 x 512 columns
NHF_INL void nhk_csum(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int ns = P.ti[7];
    const int m = g%ns;
    const int b = P.ti[6]==0 ? (g/ns)*96 : 0;
    const int n = P.ti[6]==0 ? P.ti[9] : (P.ti[9]+95)/96;
    const int l = P.ti[6]==0 ? (b+96<n ? 96 : n-b) : n;
    const int o = 5*P.ti[9];
    const device sfr *p = F + P.a[5] + (P.ti[6]==0 ? 5*b : o) + m;
    sfr s = 0.0f;
    sfr e = 0.0f;

    if(P.form==1 && m==1)
    for(int q=0; q<l; ++q)
    s = p[5*q]<=s ? s : p[5*q];

    else
    for(int q=0; q<l; ++q)
    {
    const sfr y = p[5*q]-e;
    const sfr t = s+y;
    e = (t-s)-y;
    s = t;
    }

    if(P.ti[6]==0)
    F[P.a[5]+o+5*(g/ns)+m] = s;
    else
    F[P.a[6]+P.ti[8]+m] = s;
}

//  a part of 32 columns; a: [0] w, [1] .. [4] v0 .. v3, [5] the parts, [6] the scalars
NHF_INL void nhk_csub(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int n1 = (P.ti[0]+2)*(P.ti[1]+2)*NHF_KB;
    const int L = 32*NHF_KB;
    const int e = (g+1)*L<n1 ? (g+1)*L : n1;
    const device sfr *h = F + P.a[6] + P.ti[8];
    const int nv = P.ti[7];
    const sfr h0 = h[0];
    const sfr h1 = h[1];
    const sfr h2 = h[2];
    const sfr h3 = h[3];
    sfr s = 0.0f;

    for(int r=g*L; r<e; ++r)
    {
    sfr t = h0*F[P.a[1]+r];
    if(nv>1) t += h1*F[P.a[2]+r];
    if(nv>2) t += h2*F[P.a[3]+r];
    if(nv>3) t += h3*F[P.a[4]+r];

    const sfr a = F[P.a[0]+r] - t;
    F[P.a[0]+r] = a;
    s += a*a;
    }

    if(P.form==1)
    F[P.a[5]+5*g] = s;
}

//  a: [0] w, [1] y (form 1), [6] the scalars
NHF_INL void nhk_cscl(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int v = nhf_cv(P,g/P.ti[1],g%P.ti[1]);
    const sfr a = F[P.a[6]+P.ti[8]];
    const sfr f = a>0.0f ? 1.0f/nhf_sqrt(a) : 0.0f;

    for(int r=v; r<v+NHF_KB; ++r)
    {
    if(P.form==1)
    F[P.a[1]+r] = f*F[P.a[0]+r];
    else
    F[P.a[0]+r] *= f;
    }
}

//  a: [0] x, [1] .. [4] z0 .. z3, the first ti[7] of them; form 1: x = 0 before
NHF_INL void nhk_cadd(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int v = nhf_cv(P,g/P.ti[1],g%P.ti[1]);
    const int nv = P.ti[7];

    for(int r=v; r<v+NHF_KB; ++r)
    {
    sfr t = (P.form==1 ? 0.0f : F[P.a[0]+r]) + P.r[45]*F[P.a[1]+r];
    if(nv>1) t += P.r[46]*F[P.a[2]+r];
    if(nv>2) t += P.r[47]*F[P.a[3]+r];
    if(nv>3) t += P.r[48]*F[P.a[4]+r];
    F[P.a[0]+r] = t;
    }
}

//  ------------------------------------------------------------------------------------------------------ the refined patches
//  (G 1, nhflow_device_mb_lv.cpp): the vectors of the solver of all grids, patches included.  The table of the vectors a[1]:
//  the start of the vector per grid; places are those of the vectors (the first unknown of a column)

//  the columns around a patch (form 0), or the columns of a patch (form 1), from the coarser level: eta linear from the column
//  and its four neighbours (a neighbour behind a closed face: the value of the column, reefamr::rsi_interp), phi with the
//  weights of its list (nhflow_amr::pweights); form 1: every unknown as eta.  a: [0] the list, 20 numbers each: the grid and
//  the place of the target, of the coarse column, of its neighbours +x, -x, +y, -y (-1: none), the grid, column and stride of
//  i of the faces of the coarse column, the child ox, oy, the number of sources of phi and the first one; [1] the table,
//  [2] the sources (a grid and a place), [3] their weights, [4] the table of the grids (24 each: 0 Hx, 1 Hy)
NHF_INL void nhk_clint(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device int *e = I + P.a[0] + 20*g;
    const device int *t = I + P.a[1];
    const device int *tb = I + P.a[4] + 24*e[12];
    device sfr *y = F + t[e[0]] + e[1];
    const device sfr *x = F + t[e[2]] + e[3];
    const int q = e[13];
    const int jm = e[14];
    sfr w[4];

    for(int m=0; m<4; ++m)
    {
    const sfr h = m==0 ? F[tb[0]+q] : (m==1 ? F[tb[0]+q-jm] : (m==2 ? F[tb[1]+q] : F[tb[1]+q-1]));
    const sfr o = 0.125f*sfr(m<2 ? e[15] : e[16]);
    w[m] = (e[4+2*m]>=0 && h>0.0f) ? ((m&1)==0 ? o : -o) : 0.0f;
    }

    const int n1 = P.form==1 ? NHF_KB : 1;

    for(int r=0; r<n1; ++r)
    {
    sfr v = x[r];
    for(int m=0; m<4; ++m)
    if(w[m]!=0.0f)
    v += w[m]*(F[t[e[4+2*m]]+e[5+2*m]+r] - x[r]);
    y[r] = v;
    }

    if(P.form==1)
    return;

    for(int r=1; r<NHF_KB; ++r)
    y[r] = 0.0f;

    for(int m=0; m<e[17]; ++m)
    {
    const device int *s = I + P.a[2] + 2*(e[18]+m);
    const device sfr *z = F + t[s[0]] + s[1];
    const sfr c = F[P.a[3]+e[18]+m];

        for(int r=1; r<NHF_KB; ++r)
        y[r] += c*z[r];
    }
}

//  the covered columns: the mean of their four children (form 0), or 0 (form 1); a: [0] the list, 8 numbers each: the grid and
//  the place of the column, the patch and the places of the children; [1] the table, [2] the weights of the children
NHF_INL void nhk_clrst(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device int *e = I + P.a[0] + 8*g;
    const device int *t = I + P.a[1];
    device sfr *y = F + t[e[0]] + e[1];

    if(P.form==1)
    {
    for(int r=0; r<NHF_KB; ++r)
    y[r] = 0.0f;
    return;
    }

    const device sfr *x = F + t[e[2]];
    const device sfr *w = F + P.a[2] + 4*g;

    for(int r=0; r<NHF_KB; ++r)
    y[r] = w[0]*x[e[3]+r] + w[1]*x[e[4]+r] + w[2]*x[e[5]+r] + w[3]*x[e[6]+r];
}

//  the coarse faces next to the patches: the coefficients of the discharge per layer of the coarse face and of its two fine
//  faces (those of nhk_casm: of eta_L - eta_R, phi_L, phi_R of the layer, phi_L, phi_R of the layer above), 5 K numbers per
//  face.  a: [0] the list, 20 numbers each: three times the grid, the direction (1 x, 2 y), the column of the left cell, the
//  index of its distance, the places of both columns; then the sign of the fine faces; [1] the coefficients, [2] DZN, [3] the
//  sigma of the interfaces, [4] the table of the grids: 0 Hx, 1 Hy, 2 Rx, 3 Ry, 4 kx, 5 ky, 6 the bed, 7 WLh, 8 the
//  non-hydrostatic columns, 9 DXP, 10 DYP, 11 the geometry, 12 WL0, 13 DXN, 14 DYN, 15 the stride of i, 16 flagslice4 > 0 (B)
NHF_INL void nhk_clcf(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int f = g%3;
    const device int *e = I + P.a[0] + 20*(g/3) + 6*f;
    const device int *tb = I + P.a[4] + 24*e[0];
    const int K = P.knoz;
    device sfr *C = F + P.a[1] + 5*K*g;
    const bool xf = e[1]==1;
    const int st = xf ? tb[15] : 1;
    const int L = e[2];
    const int Q = L+st;
    const sfr H = F[tb[xf ? 0 : 1]+L];
    const device nhf_u8 *fs = B + tb[16];

    for(int k=0; k<5*K; ++k)
    C[k] = 0.0f;

    if(!(H>0.0f) || fs[L]==0 || fs[Q]==0)
    return;

    const device sfr *R = F + tb[xf ? 2 : 3] + L*P.kmax - P.kmin;
    const device sfr *dz = F + P.a[2] + P.mg;
    const device sfr *zn = F + P.a[3];
    const sfr dn = P.cv>=0 ? nhf_sg(F,tb[11],L,xf ? 0 : 1) : F[tb[xf ? 9 : 10]+e[3]];
    const sfr kk = F[tb[xf ? 4 : 5]+L];
    const sfr hL = F[tb[7]+L];
    const sfr hR = F[tb[7]+Q];
    const sfr zL = F[tb[6]+L];
    const sfr zR = F[tb[6]+Q];
    const sfr aL = F[tb[8]+L]>0.5f ? 1.0f : 0.0f;
    const sfr aR = F[tb[8]+Q]>0.5f ? 1.0f : 0.0f;
    const sfr cc = (hL+hR)>0.0f ? H/(dn*(hL + hR)) : 0.0f;
    sfr sl = nhf_clim((zR + zn[0]*hR) - (zL + zn[0]*hL),dn,P.r[46]);

    for(int k=0; k<K; ++k)
    {
    const sfr s = dz[k];
    const sfr su = nhf_clim((zR + zn[k+1]*hR) - (zL + zn[k+1]*hL),dn,P.r[46]);
    const sfr fk = P.dt*cc/s;
    C[5*k] = (P.dt*P.g*H*P.th*R[k] + kk)/dn;
    C[5*k+1] =  aL*fk*(s*hL - sl);
    C[5*k+2] = -aR*fk*(s*hR + sl);
    C[5*k+3] = k<K-1 ?  aL*fk*(s*hL + su) : 0.0f;
    C[5*k+4] = k<K-1 ? -aR*fk*(s*hR - su) : 0.0f;
    sl = su;
    }
}

//  ... the difference of the discharges of a vector, the mean of the fine faces less the coarse face, K numbers per coarse face
//  (a[2]); a: [0] the list, [1] the coefficients, [3] the table of the vectors
NHF_INL void nhk_cldif(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device int *e = I + P.a[0] + 20*g;
    const device int *t = I + P.a[3];
    const int K = P.knoz;
    device sfr *d = F + P.a[2] + K*g;

    for(int k=0; k<K; ++k)
    d[k] = 0.0f;

    for(int f=0; f<3; ++f)
    {
    const device sfr *C = F + P.a[1] + 5*K*(3*g+f);
    const device sfr *x = F + t[e[6*f]] + e[6*f+4];
    const device sfr *y = F + t[e[6*f]] + e[6*f+5];
    const sfr s = f==0 ? -1.0f : 0.5f*sfr(e[18]);
    const sfr de = x[0] - y[0];

        for(int k=0; k<K; ++k)
        d[k] += s*(C[5*k]*de + C[5*k+1]*x[1+k] + C[5*k+2]*y[1+k] + (k<K-1 ? C[5*k+3]*x[2+k] + C[5*k+4]*y[2+k] : 0.0f));
    }
}

//  ... added to the rows of the coarse columns next to the patches (form 1: y = b - A x, else y = A x); a: [0] the list, 12
//  numbers each: the grid, the place, the column, the indices of DXN and DYN, the number of its faces, up to three times (the
//  coarse face, the side 0 +x, 1 -x, 2 +y, 3 -y); [1] the table of the vectors, [2] the differences, [3] DZN, [4] the grids
NHF_INL void nhk_cladd(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device int *e = I + P.a[0] + 16*g;
    const device int *tb = I + P.a[4] + 24*e[0];
    device sfr *y = F + I[P.a[1]+e[0]] + e[1];
    const device sfr *dz = F + P.a[3] + P.mg;
    const int K = P.knoz;
    const int q = e[2];
    const bool act = F[tb[8]+q]>0.5f;
    const sfr H1 = nhf_max(2.0f*F[tb[7]+q] - F[tb[12]+q],P.a544);
    const sfr sg = P.form==1 ? -1.0f : 1.0f;

    for(int m=0; m<e[5]; ++m)
    {
    const device sfr *d = F + P.a[2] + K*e[6+2*m];
    const int s = e[7+2*m];
    const bool xf = s<2;
    const bool lo = (s&1)==0;
    const int qf = lo ? q : q-(xf ? tb[15] : 1);
    const sfr area = (lo ? 1.0f : -1.0f)*(P.cv>=0 ? nhf_sg(F,tb[11],qf,xf ? 2 : 3)/nhf_sg(F,tb[11],q,4)
                                                 : 1.0f/F[tb[xf ? 13 : 14]+e[xf ? 3 : 4]]);

        for(int k=0; k<K; ++k)
        {
        const sfr c = sg*P.dt*dz[k]*area*d[k];
        y[0] += P.th*c;
        if(act)
        y[1+k] += H1*dz[k]*c;
        }
    }
}

//  the change of eta of the covered cells (the mean of their children) and phi: the fields of the state.  a: [0] the list of
//  nhk_lvrest, [1] the weights, [4] the table of the grids: 17 de, 18 phi, 19 etaI, 20 eta^n
NHF_INL void nhk_clfr(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device int *e = I + P.a[0] + 12*g;
    const device int *td = I + P.a[4] + 24*e[0];
    const device int *ts = I + P.a[4] + 24*e[3];
    const device sfr *w = F + P.a[1] + 4*g;
    const device sfr *f = F + ts[17];
    const sfr de = w[0]*f[e[4]] + w[1]*f[e[6]] + w[2]*f[e[8]] + w[3]*f[e[10]];
    F[td[17]+e[1]] = de;
    F[td[19]+e[1]] = F[td[20]+e[1]] + de;
    f = F + ts[18];

    for(int k=0; k<P.knoz; ++k)
    F[td[18]+e[2]+k] = w[0]*f[e[5]+k] + w[1]*f[e[7]+k] + w[2]*f[e[9]+k] + w[3]*f[e[11]+k];
}

//  the change of eta of the cells around the patches of a level: that of the cell they stand for, or eta^{n+1} linear from the
//  coarser grid (reefamr::rsi_interp) less their eta^n.  A hydrostatic one has no phi, also where it was interpolated from
//  non-hydrostatic ones (the fill of nhflow_amr::si_nh_solve).  a: [0] the list of nhk_lvfill, [4] the table of the grids
NHF_INL void nhk_clfe(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device int *e = I + P.a[0] + 16*g;
    const int sg = e[0];
    const int q = e[2];
    const device int *td = I + P.a[4] + 24*e[12];
    sfr de = 0.0f;

    if(sg<0 || e[1]==3)
    de = -F[td[20]+e[13]];

    else
    {
    const device int *ts = I + P.a[4] + 24*sg;
    const device sfr *d = F + ts[17];
    const device sfr *e0 = F + ts[20];
    de = d[q];

        if(e[1]==1)
        {
        const device nhf_u8 *fs = B + ts[16];
        const int jm = e[7];
        sfr a = 0.0f;
        sfr b = 0.0f;

            for(int m=0; m<4; ++m)
            {
            const int n = m==0 ? q+jm : (m==1 ? q-jm : (m==2 ? q+1 : q-1));
            const sfr h = m==0 ? F[ts[0]+q] : (m==1 ? F[ts[0]+q-jm] : (m==2 ? F[ts[1]+q] : F[ts[1]+q-1]));
            const sfr o = ((m&1)==0 ? 0.125f : -0.125f)*sfr(m<2 ? e[5] : e[6]);

                if(fs[n]>0 && h>0.0f)
                {
                a += o*(d[n] - d[q]);
                b += o*(e0[n] - e0[q]);
                }
            }

        // (eta^n of the cell is interpolated with other weights: fill_stage)
        de += a + (b - (F[td[20]+e[13]] - e0[q]));
        }
    }

    F[td[17]+e[13]] = de;
    F[td[19]+e[13]] = F[td[20]+e[13]] + de;

    if(!(F[td[8]+e[13]]>0.5f))
    for(int k=0; k<P.knoz; ++k)
    F[td[18]+e[14]+k] = 0.0f;
}

//  ------------------------------------------------------------------------------ the eta system of the refined grids alone
//  (nhflow_device_mb_ev.cpp: the estimate of the coupled step and the hydrostatic step, as reefamr::rsi_solve): one unknown per
//  column, the vectors and the solver of the coupled system with NHF_KB 1.  The launches over the columns of a grid (nh_box):
//  the list of its columns at a[0], one number each: -1 no fluid, else the faces towards cells outside the domain (1 i+1,
//  2 i-1, 4 j+1, 8 j-1: the level of the cell there is given)

//  the level of the columns as a vector; a: [1] eta, [2] the vector
NHF_INL void nhk_cest(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj;
    const int i = g/P.nj;
    F[P.a[2] + (i+1)*(P.nj+2) + j+1] = I[P.a[0]+g]<0 ? 0.0f : F[P.a[1] + nhf_s(P,i+P.i0,j+P.j0)];
}

//  the rows (si_eta2D::wd_rows, assemble) and the residual of the level e: rhs - react e - sum c (e - e_nb).  D the sum of a
//  row (react and the faces towards a given level), O the couplings; a: [1] eta, [2] ax, [3] ay, [4] bdiag, [5] rhsW (form 1)
//  or rhsW - depth, [6] the depth, [7] DXN, [8] DYN, [9] the geometry, [10] D, [11] O, [12] the residual, [13] the right-hand
//  side, [14] e, [15] the wet pattern
NHF_INL void nhk_cerow(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj;
    const int i = g/P.nj;
    const int st = P.nj+2;
    const int v = (i+1)*st + j+1;
    const int m = I[P.a[0]+g];
    device sfr *O = F + P.a[11] + 4*g;

    F[P.a[10]+g] = 1.0f;
    O[0] = 0.0f;
    O[1] = 0.0f;
    O[2] = 0.0f;
    O[3] = 0.0f;
    F[P.a[12]+v] = 0.0f;
    F[P.a[13]+v] = 0.0f;

    if(m<0)
    return;

    const int q = nhf_s(P,i+P.i0,j+P.j0);
    const int jm = P.jmax;
    const device sfr *eta = F + P.a[1];
    const device sfr *e = F + P.a[14] + v;
    const device sfr *ax = F + P.a[2] + q;
    const device sfr *ay = F + P.a[3] + q;
    sfr c[4];

    if(P.cv>=0)
    {
    const sfr A = nhf_sg(F,P.a[9],q,4);
    c[0] = ax[0]*(nhf_sg(F,P.a[9],q,2)/A);
    c[1] = ax[-jm]*(nhf_sg(F,P.a[9],q-jm,2)/A);
    c[2] = P.jdir==1 ? ay[0]*(nhf_sg(F,P.a[9],q,3)/A) : 0.0f;
    c[3] = P.jdir==1 ? ay[-1]*(nhf_sg(F,P.a[9],q-1,3)/A) : 0.0f;
    }

    else
    {
    const sfr dx = F[P.a[7]+i+P.i0+P.mg];
    const sfr dy = F[P.a[8]+j+P.j0+P.mg];
    c[0] = ax[0]/dx;
    c[1] = ax[-jm]/dx;
    c[2] = P.jdir==1 ? ay[0]/dy : 0.0f;
    c[3] = P.jdir==1 ? ay[-1]/dy : 0.0f;
    }

    const sfr pw = F[P.a[15]+g];
    const sfr a = pw>0.5f ? pw : 0.0f;
    const sfr h = F[P.a[6]+q];
    const sfr react = a + F[P.a[4]+q];

    // (no open face, no water: the level stays)
    if(!(react + c[0] + c[1] + c[2] + c[3]>0.0f))
    return;

    const sfr rhs = P.form==1 ? F[P.a[5]+q] - a*h : F[P.a[5]+q] + (1.0f-a)*h;
    const sfr x = e[0];
    sfr D = react;
    sfr b = rhs;
    sfr res = rhs - react*x;

    for(int d=0; d<4; ++d)
    if(c[d]!=0.0f)
    {
        if((m&(1<<d))!=0)
        {
        const sfr y = eta[d==0 ? q+jm : (d==1 ? q-jm : (d==2 ? q+1 : q-1))];
        D += c[d];
        b += c[d]*y;
        res -= c[d]*(x - y);
        }

        else
        {
        O[d] = -c[d];
        res -= c[d]*(x - e[d==0 ? st : (d==1 ? -st : (d==2 ? 1 : -1))]);
        }
    }

    F[P.a[10]+g] = D;
    F[P.a[12]+v] = res;
    F[P.a[13]+v] = b;
}

//  eta += the correction; a: [1] eta, [2] x
NHF_INL void nhk_ceup(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj;
    const int i = g/P.nj;
    if(I[P.a[0]+g]>=0)
    F[P.a[1] + nhf_s(P,i+P.i0,j+P.j0)] += F[P.a[2] + (i+1)*(P.nj+2) + j+1];
}

//  the wet pattern of the next pass (si_eta2D::wd_update; form 1: all wet); a: [1] eta, [2] ax, [3] ay, [4] bdiag, [6] the
//  depth, [15] the pattern, [12] a vector: 1 where it changed, [13] 1 where the column is dry
NHF_INL void nhk_cepw(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    if(P.form==1)
    {
    F[P.a[15]+g] = 1.0f;
    return;
    }

    const int j = g%P.nj;
    const int i = g/P.nj;
    const int v = (i+1)*(P.nj+2) + j+1;
    const int q = nhf_s(P,i+P.i0,j+P.j0);
    const device sfr *ax = F + P.a[2] + q;
    const device sfr *ay = F + P.a[3] + q;
    F[P.a[12]+v] = 0.0f;
    F[P.a[13]+v] = 0.0f;

    if(I[P.a[0]+g]<0)
    return;

    const bool cp = ax[0]>0.0f || ax[-P.jmax]>0.0f || F[P.a[4]+q]>0.0f || (P.jdir==1 && (ay[0]>0.0f || ay[-1]>0.0f));
    const sfr pn = (F[P.a[1]+q] + F[P.a[6]+q]>0.0f || !cp) ? 1.0f : 0.0f;
    F[P.a[12]+v] = (pn>0.5f)!=(F[P.a[15]+g]>0.5f) ? 1.0f : 0.0f;
    F[P.a[13]+v] = pn>0.5f ? 0.0f : 1.0f;
    F[P.a[15]+g] = pn;
}

//  eta of the covered cells: the mean of their children; a: as nhk_clfr
NHF_INL void nhk_cefr(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device int *e = I + P.a[0] + 12*g;
    const device sfr *w = F + P.a[1] + 4*g;
    const device sfr *f = F + I[P.a[4]+24*e[3]+19];
    F[I[P.a[4]+24*e[0]+19]+e[1]] = w[0]*f[e[4]] + w[1]*f[e[6]] + w[2]*f[e[8]] + w[3]*f[e[10]];
}

//  eta of the cells around the patches of a level: that of the cell they stand for, or linear from the coarser grid
//  (reefamr::rsi_interp); a: as nhk_clfe, the faces 0, 1 of the table ax, ay
NHF_INL void nhk_cefe(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device int *e = I + P.a[0] + 16*g;
    const int sg = e[0];
    const int q = e[2];
    sfr v = 0.0f;

    if(sg>=0 && e[1]!=3)
    {
    const device int *ts = I + P.a[4] + 24*sg;
    const device sfr *d = F + ts[19];
    v = d[q];

        if(e[1]==1)
        {
        const device nhf_u8 *fs = B + ts[16];
        const int jm = e[7];
        sfr a = 0.0f;

            for(int m=0; m<4; ++m)
            {
            const int n = m==0 ? q+jm : (m==1 ? q-jm : (m==2 ? q+1 : q-1));
            const sfr h = m==0 ? F[ts[0]+q] : (m==1 ? F[ts[0]+q-jm] : (m==2 ? F[ts[1]+q] : F[ts[1]+q-1]));
            const sfr o = ((m&1)==0 ? 0.125f : -0.125f)*sfr(m<2 ? e[5] : e[6]);
                if(fs[n]>0 && h>0.0f)
                a += o*(d[n] - d[q]);
            }

        v += a;
        }
    }

    F[I[P.a[4]+24*e[12]+19]+e[13]] = v;
}

//  the coarse faces next to the patches: the mean of the fluxes c (e_L - e_R) of the two fine faces less that of the coarse
//  face; a: [0] the list of nhk_clcf, [2] the differences, [3] the table of the vectors, [4] the grids: 0 ax, 1 ay
NHF_INL void nhk_cedif(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device int *e = I + P.a[0] + 20*g;
    const device int *t = I + P.a[3];
    sfr d = 0.0f;

    for(int f=0; f<3; ++f)
    {
    const device int *tb = I + P.a[4] + 24*e[6*f];
    const device sfr *x = F + t[e[6*f]];
    const sfr c = F[tb[e[6*f+1]==1 ? 0 : 1]+e[6*f+2]];
    d += (f==0 ? -1.0f : 0.5f*sfr(e[18]))*c*(x[e[6*f+4]] - x[e[6*f+5]]);
    }

    F[P.a[2]+g] = d;
}

//  ... added to the rows of the coarse columns (form 1: y = b - A x); a: as nhk_cladd
NHF_INL void nhk_ceadd(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device int *e = I + P.a[0] + 16*g;
    const device int *tb = I + P.a[4] + 24*e[0];
    const int q = e[2];
    sfr s = 0.0f;

    for(int m=0; m<e[5]; ++m)
    {
    const int k = e[7+2*m];
    const bool xf = k<2;
    const bool lo = (k&1)==0;
    const int qf = lo ? q : q-(xf ? tb[15] : 1);
    const sfr area = (lo ? 1.0f : -1.0f)*(P.cv>=0 ? nhf_sg(F,tb[11],qf,xf ? 2 : 3)/nhf_sg(F,tb[11],q,4)
                                                 : 1.0f/F[tb[xf ? 13 : 14]+e[xf ? 3 : 4]]);
    s += area*F[P.a[2]+e[6+2*m]];
    }

    F[I[P.a[1]+e[0]] + e[1]] += P.form==1 ? -s : s;
}

)

#endif
