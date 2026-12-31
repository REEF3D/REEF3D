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

#ifndef FNPF_DEVICE_KERNELS_H_
#define FNPF_DEVICE_KERNELS_H_

#include <cmath>

//  The kernels of the FNPF device path (N 60): the RK3 step of a plain wave
//  basin, written once and compiled three times (the pattern of
//  nhflow_device_kernels.h):
//
//    - as Metal Shading Language for the Apple GPU (N 60 1): the text below,
//      stringified into fnk_kernel_source and compiled at run time
//      (fnpf_device_metal.cpp adds the entry points),
//    - as C++ in namespace fnk32 (sfr = float): the reference device
//      (N 60 2), the same arithmetic in loops on the CPU,
//    - as C++ in namespace fnk64 (sfr = double): the same scheme in double
//      (N 60 3), which agrees with the CPU step to round-off.
//
//  The text stays inside the common subset of C++ and MSL: int, sfr, fnk_u8,
//  structs, no long, no double, no library calls but fnk_fma, fnk_exp, fnk_log and fnk_sqrt, no
//  preprocessor directives.  A constant that is not exact in single
//  precision comes in the parameters.
//
//  The state - eta, Fifsf and the potential Fi - is held in double-float: two
//  numbers of sfr per value, h + l (the arithmetic of reefmg_device_kernels.h,
//  N 28).  Its differences are formed in double-float and rounded once; the
//  tendencies, the gradients and the sigma metrics are single numbers.  So in
//  single precision a difference of the state keeps its digits however large
//  the mean of the potential is, and an update loses nothing of the state.
//  These kernels must be compiled without fast math (the error terms of
//  fnk_two_sum are zero for a reassociating compiler).
//
//  The slices (eta, Fifsf, the gradients, ...) have the layout of the CPU
//  slices of the rank (lexer imin, jmin, jmax: IJ) with their three ghost
//  cells; the potential Fi, the right-hand side and the column data of the
//  Laplace operator have the layout of level 0 of the REEFMG device
//  (reefmg_device_kernels.h: fnk_rq is rmg_q), where the solve reads and
//  writes them without a copy.  Layer k of that layout is the node k of the
//  column (FIJK), k = 0 .. knoz-1; the node knoz at the free surface is
//  Fifsf.
//
//  A work item is a column (i,j) of the launch, or an entry of a list:
//    fnk_tend    fnpf_fsfbc::kfsfbc and dfsfbc (A 314 2, the terms of
//                fnpf_fsfbc_terms.h): the tendencies of eta and Fifsf
//    fnk_rk      the stage values of fnpf_RK3: out = in + ca (x0 - in) + cdt K
//    fnk_relax   the relaxation zones (iowave::eta_relax, fifsf_relax) as
//                f += w (target - f) at the columns of the zones
//    fnk_ghostd  a ghost cell list of a double-float slice, f[t] = f[s]
//    fnk_disc    fnpf_fsfbc::fsfdisc with WENO5 (A 311 4, 5): WL, Fx, Ex, Exu,
//                Exx, Fy, Ey, Eyu, Eyy
//    fnk_col     fnpf_sigma_col and the column data of the Laplace operator
//                (matrix_diag::fnpf_columns, fnpf_laplace_cds2): sigz, the
//                metrics of the column, planes 5 .. 15 of RMG_MC
//    fnk_bedg    fnpf_bed_update::bedbc_sig: the increment of the ghost node
//                below the bed
//    fnk_rhs     the right-hand side of fnpf_laplace_cds2::start: the sigma
//                cross-derivatives of the current Fi and the free-surface
//                value in the top row
//    fnk_sv      the start value of the solve (A 321): Fi += svb (Fn - Fi),
//                and Fn = Fi of the time level; X 10: Fi = Fn (sv 4)
//    fnk_fz      fnpf_fsfbc::fsfwvel: Fz at the free surface (fnpf_sz_weights)
//    fnk_vels    fnpf_fsf_update::velcalc_sig, the surface values Us, Vs, Ws
//    fnk_psid    X 10: the free-surface value of a psi solve (fnpf_6DOF::forces,
//                sixdof_obj_fnpf::chi_fsf), or 0 (the unit modes)

#define FNK_INL inline __attribute__((always_inline))

//  numbers per index of the tables of x and y: qf 12, cf 6, isf 18 of
//  weno_nug_func, then DXP, DXN, DXP + DXP of the cell below
#define FNK_TW 40

#define FNK_DEVICE_SOURCE(...)                                               \
    static const char *const fnk_kernel_source = #__VA_ARGS__;               \
    namespace fnk32 { typedef float sfr; typedef unsigned char fnk_u8;       \
                      FNK_INL sfr fnk_fma(sfr a, sfr b, sfr c){return std::fma(a,b,c);} \
                      FNK_INL sfr fnk_exp(sfr a){return std::exp(a);}        \
                      FNK_INL sfr fnk_log(sfr a){return std::log(a);}        \
                      FNK_INL sfr fnk_sqrt(sfr a){return std::sqrt(a);}      \
                      __VA_ARGS__ }                                          \
    namespace fnk64 { typedef double sfr; typedef unsigned char fnk_u8;      \
                      FNK_INL sfr fnk_fma(sfr a, sfr b, sfr c){return std::fma(a,b,c);} \
                      FNK_INL sfr fnk_exp(sfr a){return std::exp(a);}        \
                      FNK_INL sfr fnk_log(sfr a){return std::log(a);}        \
                      FNK_INL sfr fnk_sqrt(sfr a){return std::sqrt(a);}      \
                      __VA_ARGS__ }

#define device

FNK_DEVICE_SOURCE(

struct fnk_par
{
    int imin, jmin, jmax;        // the layout of the slices of the rank (lexer): IJ
    int ns;                      // entries of a slice
    int knox, knoy, knoz;
    int jdir;                    // j_dir
    int i0, j0, ni, nj;          // the columns of the launch (j fastest)
    int n;                       // work items of a list launch
    int hh, si, sk;              // the layout of level 0 (rmg_layout)
    int l0b;                     // the arrays of level 0 lie in the byte block (the REEFMG device) or in the numbers (0)
    int npt;                     // fnk_fz: the points of the stencil
    int sv;                      // fnk_sv: 1 the start value, 2 Fn is stored, 4 Fi = Fn
    int wt;                      // WENO weights: 0 JS, 1 Z (A 318)
    int icl;                     // fnk_vels: the columns i <= icl are limited to N 61
    int l0o;                     // with l0b: the byte offset of level 0 in the byte block
    int wd, wk, cr;              // the static coastline (A 343 1): the bytes of the cells, the constants, the factors
                                 // of the coastline (-1: none)
    sfr g;                       // |W 22|
    sfr ydir;                    // y_dir
    sfr psi, eps;                // WENO5 (weno_nug_func: psi 1e-6, epsilon 0)
    sfr ca, cdt;                 // fnk_rk
    sfr svb;                     // fnk_sv
    sfr n61;                     // N 61
    sfr wtiny, wmin;             // fnpf_sigma_col: 1e-20, 1e-5
    sfr c95;                     // 0.95
    sfr pad1;
    sfr svw0, svw1, svw2, svw3;  // fnk_sv, sv 16: the weights of the solutions kept
    sfr svch, svcl;              // fnk_sv, sv 8, 16: the constant taken off the solutions kept (double-float)
    int a[32];                   // the arrays of the launch (element offsets in their block)
};

//  ---------------------------------------------------------------- indices
FNK_INL int fnk_s(const fnk_par P, int i, int j)
{
    return (i-P.imin)*P.jmax + (j-P.jmin);
}

//  rmg_q of reefmg_device_kernels.h
FNK_INL int fnk_rq(const fnk_par P, int i, int j, int k)
{
    return k*P.sk + (i+1)*P.si + ((i+j)&1)*P.hh + ((j+1)>>1);
}

//  an array of level 0: a[a] its offset in numbers, from the start of level 0 or of the numbers
FNK_INL device sfr* fnk_l0(const fnk_par P, device sfr *F, device fnk_u8 *B, int a)
{
    if(P.l0b!=0)
    return (device sfr*)(B + P.l0o) + P.a[a];

    return F + P.a[a];
}

FNK_INL sfr fnk_abs(sfr a){return a<0.0f ? -a : a;}

//  ------------------------------------------------------------ double-float
struct fnk_df
{
    sfr h, l;
};

FNK_INL fnk_df fnk_dfv(sfr h, sfr l)
{
    fnk_df r;
    r.h = h;
    r.l = l;
    return r;
}

//  s + e = a + b exactly
FNK_INL fnk_df fnk_two_sum(sfr a, sfr b)
{
    const sfr s = a + b;
    const sfr bb = s - a;
    const sfr e = (a - (s - bb)) + (b - bb);
    return fnk_dfv(s,e);
}

//  the same for |a| >= |b|
FNK_INL fnk_df fnk_quick_two_sum(sfr a, sfr b)
{
    const sfr s = a + b;
    const sfr e = b - (s - a);
    return fnk_dfv(s,e);
}

//  p + e = a b exactly
FNK_INL fnk_df fnk_two_prod(sfr a, sfr b)
{
    const sfr p = a*b;
    const sfr e = fnk_fma(a,b,-p);
    return fnk_dfv(p,e);
}

FNK_INL fnk_df fnk_df_add(const fnk_df a, const fnk_df b)
{
    fnk_df s = fnk_two_sum(a.h,b.h);
    const fnk_df t = fnk_two_sum(a.l,b.l);
    s.l += t.h;
    s = fnk_quick_two_sum(s.h,s.l);
    s.l += t.l;
    return fnk_quick_two_sum(s.h,s.l);
}

FNK_INL fnk_df fnk_df_sub(const fnk_df a, const fnk_df b)
{
    return fnk_df_add(a,fnk_dfv(-b.h,-b.l));
}

//  rmg_df_adds, rmg_df_muls and rmg_df_mul of reefmg_device_kernels.h: the rows of the device operator
//  are formed with them, and the free-surface value of the top row here with the same numbers
FNK_INL fnk_df fnk_df_adds(const fnk_df a, const fnk_df b)
{
    const fnk_df t = fnk_two_sum(a.h,b.h);
    return fnk_quick_two_sum(t.h,t.l + (a.l + b.l));
}

FNK_INL fnk_df fnk_df_muls(const fnk_df a, const fnk_df b)
{
    const sfr p = a.h*b.h;
    sfr e = fnk_fma(a.h,b.h,-p);
    e = fnk_fma(a.h,b.l,e);
    e = fnk_fma(a.l,b.h,e);
    return fnk_quick_two_sum(p,e);
}

FNK_INL fnk_df fnk_df_mul(const fnk_df a, const fnk_df b)
{
    fnk_df p = fnk_two_prod(a.h,b.h);
    p.l += a.h*b.l + a.l*b.h;
    return fnk_quick_two_sum(p.h,p.l);
}

FNK_INL sfr fnk_val(const fnk_df a)
{
    return a.h + a.l;
}

//  a - b of two values of the state, rounded once
FNK_INL sfr fnk_dif(const fnk_df a, const fnk_df b)
{
    return fnk_val(fnk_df_sub(a,b));
}

//  entry q of a double-float array
FNK_INL fnk_df fnk_ld(const device sfr *f, int q)
{
    return fnk_dfv(f[2*q],f[2*q+1]);
}

FNK_INL void fnk_st(device sfr *f, int q, const fnk_df v)
{
    f[2*q] = v.h;
    f[2*q+1] = v.l;
}

//  the static coastline (A 343 1): the byte of a cell (the kernels of the coastline below); 249 without it
FNK_INL int fnk_wdb(const fnk_par P, const device fnk_u8 *B, int q)
{
    return P.wd>=0 ? int(B[P.wd+q]) : 249;
}

//  a double-float divided by a number
FNK_INL fnk_df fnk_df_divs(const fnk_df a, sfr b)
{
    const sfr q1 = a.h/b;
    const fnk_df r = fnk_df_sub(a,fnk_two_prod(q1,b));
    const sfr q2 = r.h/b;
    return fnk_quick_two_sum(q1,q2);
}


//  -------------------------------------------------------------------- WENO
//  weno_nug_func::weno_min_x (r 0, q1..q5 the five face differences from i-3) and weno_max_x (r 3, from i-2)
//  with the coefficients of the index: T the row of the table
FNK_INL sfr fnk_weno(const device sfr *T, int r, sfr q1, sfr q2, sfr q3, sfr q4, sfr q5, sfr psi, sfr eps, int wt)
{
    const sfr dq12 = q1 - q2;
    const sfr dq23 = q2 - q3;
    const sfr dq32 = q3 - q2;
    const sfr dq34 = q3 - q4;
    const sfr dq43 = q4 - q3;
    const sfr dq54 = q5 - q4;

    const int s = 18 + 3*r;
    const sfr is1 = T[s]  *dq54*dq54 + T[s+1]*(dq54)*(dq34) + T[s+2]*dq34*dq34;
    const sfr is2 = T[s+3]*dq23*dq23 + T[s+4]*(dq43)*(dq23) + T[s+5]*dq43*dq43;
    const sfr is3 = T[s+6]*dq12*dq12 + T[s+7]*(dq32)*(dq12) + T[s+8]*dq32*dq32;

    const sfr c1 = T[12+r];
    const sfr c2 = T[13+r];
    const sfr c3 = T[14+r];

    sfr w1, w2, w3;

    if(wt==0)
    {
        const sfr i1 = is1 + psi;
        const sfr i2 = is2 + psi;
        const sfr i3 = is3 + psi;
        const sfr a1 = i1*i1;
        const sfr a2 = i2*i2;
        const sfr a3 = i3*i3;
        const sfr sum = c1/a1 + c2/a2 + c3/a3;

        w1 = c1/(eps + a1*sum);
        w2 = c2/(eps + a2*sum);
        w3 = c3/(eps + a3*sum);
    }
    else
    {
        //  WENO-Z (weno_weights_zt, type 1)
        const sfr tau = fnk_abs(is1 - is3);
        const sfr r1 = tau/(is1 + psi);
        const sfr r2 = tau/(is2 + psi);
        const sfr r3 = tau/(is3 + psi);
        const sfr a1 = c1*(1.0f + r1*r1);
        const sfr a2 = c2*(1.0f + r2*r2);
        const sfr a3 = c3*(1.0f + r3*r3);
        const sfr inv = 1.0f/(a1 + a2 + a3);

        w1 = a1*inv;
        w2 = a2*inv;
        w3 = a3*inv;
    }

    const int m = 2*r;

    if(r==0)
    return w1*(q4 + T[m]  *(q3-q4) - T[m+1]*(q5-q4))
         + w2*(q3 + T[m+2]*(q4-q3) - T[m+3]*(q2-q3))
         + w3*(q2 + T[m+4]*(q1-q2) + T[m+5]*(q3-q2));

    return w1*(q4 + T[m]  *(q3-q4) + T[m+1]*(q5-q4))
         + w2*(q3 + T[m+2]*(q2-q3) - T[m+3]*(q4-q3))
         + w3*(q2 + T[m+4]*(q3-q2) - T[m+5]*(q1-q2));
}

//  the WENO gradients of fnpf_fsfbc::fsfdisc in one direction: f a double-float slice, q the cell, st the
//  stride of the direction, T the table of the direction with the row of the cell at T; gm, gp the gradients
//  biased to the left and to the right; dm, dp the face differences next to the cell, for the second derivative
struct fnk_bias
{
    sfr gm, gp, dm, dp;
};

//  a speed and the face differences next to the cell (fnk_fbd)
struct fnk_grad
{
    sfr g, dm, dp;
};

FNK_INL fnk_bias fnk_dweno(const fnk_par P, const device sfr *f, const device sfr *T, int q, int st)
{
    const fnk_df v0 = fnk_ld(f,q-3*st);
    const fnk_df v1 = fnk_ld(f,q-2*st);
    const fnk_df v2 = fnk_ld(f,q-st);
    const fnk_df v3 = fnk_ld(f,q);
    const fnk_df v4 = fnk_ld(f,q+st);
    const fnk_df v5 = fnk_ld(f,q+2*st);
    const fnk_df v6 = fnk_ld(f,q+3*st);

    //  dq(ii) = (f(ii+1) - f(ii))/DXP[ii], ii = i-3 .. i+2
    const sfr d0 = fnk_dif(v1,v0)/T[36-3*FNK_TW];
    const sfr d1 = fnk_dif(v2,v1)/T[36-2*FNK_TW];
    const sfr d2 = fnk_dif(v3,v2)/T[36-FNK_TW];
    const sfr d3 = fnk_dif(v4,v3)/T[36];
    const sfr d4 = fnk_dif(v5,v4)/T[36+FNK_TW];
    const sfr d5 = fnk_dif(v6,v5)/T[36+2*FNK_TW];

    fnk_bias G;
    G.gm = fnk_weno(T,0,d0,d1,d2,d3,d4,P.psi,P.eps,P.wt);
    G.gp = fnk_weno(T,3,d1,d2,d3,d4,d5,P.psi,P.eps,P.wt);
    G.dm = d2;
    G.dp = d3;

    return G;
}

//  the gradient upwinded by vel, 0 at zero speed
FNK_INL sfr fnk_up(const fnk_bias G, sfr vel)
{
    return vel>0.0f ? G.gm : (vel<0.0f ? G.gp : 0.0f);
}

//  fnpf_godunov_grad (fnpf_fsfbc_terms.h): the Godunov gradient of Fifsf from its left-biased gradient pm and its
//  right-biased gradient pp, 0 at a dip, the larger one at a peak
FNK_INL sfr fnk_god(sfr pm, sfr pp)
{
    if(pm<=pp)
    return pm>=0.0f ? pm : (pp<=0.0f ? pp : 0.0f);

    return pm*pm>=pp*pp ? pm : pp;
}

//  REEF3D_FNPF_DEVICE_CHECK: the numbers inside fnk_weno (the Jiang-Shu weights) and fnk_dweno, one of them per launch:
//  k 1 .. 3 the smoothness indicators, 4 .. 6 the weights, 7 .. 11 the face differences, 12 .. 14 the three stencils,
//  15 the gradient
FNK_INL sfr fnk_weno_dbg(const device sfr *T, int r, sfr q1, sfr q2, sfr q3, sfr q4, sfr q5, sfr psi, sfr eps, int k)
{
    const sfr dq12 = q1 - q2;
    const sfr dq23 = q2 - q3;
    const sfr dq32 = q3 - q2;
    const sfr dq34 = q3 - q4;
    const sfr dq43 = q4 - q3;
    const sfr dq54 = q5 - q4;

    const int s = 18 + 3*r;
    const sfr is1 = T[s]  *dq54*dq54 + T[s+1]*(dq54)*(dq34) + T[s+2]*dq34*dq34;
    const sfr is2 = T[s+3]*dq23*dq23 + T[s+4]*(dq43)*(dq23) + T[s+5]*dq43*dq43;
    const sfr is3 = T[s+6]*dq12*dq12 + T[s+7]*(dq32)*(dq12) + T[s+8]*dq32*dq32;

    const sfr c1 = T[12+r];
    const sfr c2 = T[13+r];
    const sfr c3 = T[14+r];

    const sfr i1 = is1 + psi;
    const sfr i2 = is2 + psi;
    const sfr i3 = is3 + psi;
    const sfr a1 = i1*i1;
    const sfr a2 = i2*i2;
    const sfr a3 = i3*i3;
    const sfr sum = c1/a1 + c2/a2 + c3/a3;

    const sfr w1 = c1/(eps + a1*sum);
    const sfr w2 = c2/(eps + a2*sum);
    const sfr w3 = c3/(eps + a3*sum);

    const int m = 2*r;
    sfr s1, s2, s3;

    if(r==0)
    {
    s1 = q4 + T[m]  *(q3-q4) - T[m+1]*(q5-q4);
    s2 = q3 + T[m+2]*(q4-q3) - T[m+3]*(q2-q3);
    s3 = q2 + T[m+4]*(q1-q2) + T[m+5]*(q3-q2);
    }
    else
    {
    s1 = q4 + T[m]  *(q3-q4) + T[m+1]*(q5-q4);
    s2 = q3 + T[m+2]*(q2-q3) - T[m+3]*(q4-q3);
    s3 = q2 + T[m+4]*(q3-q2) - T[m+5]*(q1-q2);
    }

    if(k==1) return is1;
    if(k==2) return is2;
    if(k==3) return is3;
    if(k==4) return w1;
    if(k==5) return w2;
    if(k==6) return w3;
    if(k==7) return q1;
    if(k==8) return q2;
    if(k==9) return q3;
    if(k==10) return q4;
    if(k==11) return q5;
    if(k==12) return s1;
    if(k==13) return s2;
    if(k==14) return s3;

    return w1*s1 + w2*s2 + w3*s3;
}

FNK_INL sfr fnk_dweno_dbg(const fnk_par P, const device sfr *f, const device sfr *T, int q, int st, sfr vel, int k)
{
    const fnk_df v0 = fnk_ld(f,q-3*st);
    const fnk_df v1 = fnk_ld(f,q-2*st);
    const fnk_df v2 = fnk_ld(f,q-st);
    const fnk_df v3 = fnk_ld(f,q);
    const fnk_df v4 = fnk_ld(f,q+st);
    const fnk_df v5 = fnk_ld(f,q+2*st);
    const fnk_df v6 = fnk_ld(f,q+3*st);

    const sfr d0 = fnk_dif(v1,v0)/T[36-3*FNK_TW];
    const sfr d1 = fnk_dif(v2,v1)/T[36-2*FNK_TW];
    const sfr d2 = fnk_dif(v3,v2)/T[36-FNK_TW];
    const sfr d3 = fnk_dif(v4,v3)/T[36];
    const sfr d4 = fnk_dif(v5,v4)/T[36+FNK_TW];
    const sfr d5 = fnk_dif(v6,v5)/T[36+2*FNK_TW];

    sfr g = 0.0f;

    if(vel>0.0f)
    g = fnk_weno_dbg(T,0,d0,d1,d2,d3,d4,P.psi,P.eps,k);

    if(vel<0.0f)
    g = fnk_weno_dbg(T,3,d1,d2,d3,d4,d5,P.psi,P.eps,k);

    return g;
}

//  ----------------------------------------------------------------- kernels
//  the column of work item g
FNK_INL int fnk_ci(const fnk_par P, int g){return P.i0 + g/P.nj;}
FNK_INL int fnk_cj(const fnk_par P, int g){return P.j0 + g - (g/P.nj)*P.nj;}

//  a: Fx, Fy, Ex, Ey, Fz, eta of the stage input (double-float), [9] Exu, [10] Eyu; out: [6] K of eta, [7] K of Fifsf
//  (fnpf_kfsfbc_term, fnpf_dfsfbc_term: the transport with the upwinded slope, the squares with the symmetric one)
FNK_INL void fnk_tend(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const int q = fnk_s(P,fnk_ci(P,g),fnk_cj(P,g));

    const sfr fx = F[P.a[0]+q];
    const sfr fy = F[P.a[1]+q];
    const sfr ex = F[P.a[2]+q];
    const sfr ey = F[P.a[3]+q];
    const sfr fz = F[P.a[4]+q];
    const sfr eta = fnk_val(fnk_ld(F+P.a[5],q));
    const sfr exu = F[P.a[9]+q];
    const sfr eyu = F[P.a[10]+q];

    F[P.a[6]+q] = - fx*ex - fy*ey + fz*(1.0f + exu*exu + eyu*eyu);

    F[P.a[7]+q] = - 0.5f*fx*fx - 0.5f*fy*fy + 0.5f*fz*fz*(1.0f + exu*exu + eyu*eyu) - P.g*eta;

    //  the static coastline (A 343 1): no tendency in a dry cell (fnpf_fsfbc_wd::kfsfbc, dfsfbc)
    if((fnk_wdb(P,B,q)&1)==0)
    {
    F[P.a[6]+q] = 0.0f;
    F[P.a[7]+q] = 0.0f;
    }

    //  A 350 5 (a[8] the coefficients): the absorbing surface pressure, Fi_t -= pa eta_t (fnpf_breaking::absorb)
    if(P.a[8]>=0)
    F[P.a[7]+q] -= F[P.a[8]+q]*F[P.a[6]+q];
}

//  a: [0] eta of the time level, [1] of the stage input, [2] of the output, [3] K; [4] .. [7] the same of Fifsf
FNK_INL void fnk_rk(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const int q = fnk_s(P,fnk_ci(P,g),fnk_cj(P,g));

    for(int m=0; m<2; ++m)
    {
        const fnk_df x0 = fnk_ld(F+P.a[4*m],q);
        const fnk_df xi = fnk_ld(F+P.a[4*m+1],q);
        fnk_df o = xi;

        if(P.ca!=0.0f)
        o = fnk_df_add(o,fnk_two_prod(P.ca,fnk_dif(x0,xi)));

        o = fnk_df_add(o,fnk_two_prod(P.cdt,F[P.a[4*m+3]+q]));

        fnk_st(F+P.a[4*m+2],q,o);
    }
}

//  list: a: [0] the slice (double-float), [1] the targets of the zone columns (double-float), [2] their weights
//  1 - A; I: [3] the cells of the zone columns
FNK_INL void fnk_relax(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const int q = I[P.a[3]+g];
    const fnk_df f = fnk_ld(F+P.a[0],q);
    const sfr d = fnk_dif(fnk_ld(F+P.a[1],g),f);

    fnk_st(F+P.a[0],q,fnk_df_add(f,fnk_two_prod(F[P.a[2]+g],d)));
}

//  the targets of the generation zone (iowave::fnpf_precalc_relax with wave_eta_c and wave_fi_c of a first-order
//  irregular wave, wave_lib_irregular_1st::eta_c, fi_c): eta, and the potential at z = eta (not below -wD)
//  list of the columns of the zone: a: [0] the constants (5 per component: k, exp(-2 k d), 1/(1 - exp(-2 k d)), A,
//  w A / k), [1] cos, sin of - w t - e per component, [2] cos, [3] sin of the spatial phase per column and component,
//  [4] the factors of the targets of the column (eta, Fifsf: the part of the target in the relaxed value over the
//  weight of the zone), [5] the targets of eta, [6] of Fifsf (double-float, out), [8] the components;
//  I: [7] the place of the column among the targets of eta, of Fifsf (-1: none)
//  ca: 1 inside the time window of the wave (else eta is 0), cdt: wD, svb: the ramp
FNK_INL void fnk_wave(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const int M = P.a[8];
    const device sfr *cp = F + P.a[0];
    const device sfr *tm = F + P.a[1];
    const device sfr *cs = F + P.a[2] + g*M;
    const device sfr *ss = F + P.a[3] + g*M;

    sfr eta = 0.0f;

    for(int m=0; m<M; ++m)
    eta += cp[5*m+3]*(cs[m]*tm[2*m] - ss[m]*tm[2*m+1]);

    eta *= P.ca;

    sfr z = eta;

    if(z<-P.cdt)
    z = -P.cdt;

    sfr fi = 0.0f;

    for(int m=0; m<M; ++m)
    {
    const sfr e = fnk_exp(cp[5*m]*z);
    const sfr r = cp[5*m+1]/e;
    const sfr ch = (e + r)*cp[5*m+2];

    fi += cp[5*m+4]*ch*(ss[m]*tm[2*m] + cs[m]*tm[2*m+1]);
    }

    const int se = I[P.a[7]+2*g];
    const int sf = I[P.a[7]+2*g+1];

    if(se>=0)
    {
    F[P.a[5]+2*se] = F[P.a[4]+2*g]*P.svb*eta;
    F[P.a[5]+2*se+1] = 0.0f;
    }

    if(sf>=0)
    {
    F[P.a[6]+2*sf] = F[P.a[4]+2*g+1]*P.svb*fi;
    F[P.a[6]+2*sf+1] = 0.0f;
    }
}

//  list: a: [0] the slice (double-float); I: [1] pairs target, source
FNK_INL void fnk_ghostd(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const int t = I[P.a[1]+2*g];
    const int s = I[P.a[1]+2*g+1];

    F[P.a[0]+2*t] = F[P.a[0]+2*s];
    F[P.a[0]+2*t+1] = F[P.a[0]+2*s+1];
}

//  A 316 1 (fnpf_ddweno_f_nug::fallback_x): Fx where the upwind stencil is not wet, from the wet faces next to the cell
//  (dm the face below, dp above): both wet the upwind face; one wet face only if the flow goes towards the dry side
FNK_INL sfr fnk_fb(sfr dm, sfr dp, bool bw, bool fw, sfr vel)
{
    if(vel==0.0f)
    return 0.0f;

    if(bw && fw)
    return vel>0.0f ? dm : (vel<0.0f ? dp : 0.5f*(dm+dp));

    if(bw)
    return dm>0.0f ? dm : 0.0f;

    if(fw)
    return dp<0.0f ? dp : 0.0f;

    return 0.0f;
}

//  ... the face differences and the speed of the upwinding and of fnk_fb: in double (N 60 3, the margin P.wk+4 0)
//  from the numbers of the CPU (the double of every double-float), whose differences are 0 where the device keeps low
//  parts (a rewetted cell takes Fifsf of its neighbour: the front of A 336 then takes the mean of both sides as the CPU
//  does); in double-float a difference below 1e-13 of Fifsf is 0
FNK_INL fnk_grad fnk_fbd(const fnk_par P, const device sfr *F, const device sfr *f, const device sfr *T, int q, int st,
                         const fnk_bias gf, sfr vel)
{
    fnk_grad G;
    G.g = vel; G.dm = gf.dm; G.dp = gf.dp;

    if(P.wk>=0 && F[P.wk+4]==0.0f)
    {
        const sfr c0 = fnk_val(fnk_ld(f,q)), cm = fnk_val(fnk_ld(f,q-st)), cp = fnk_val(fnk_ld(f,q+st));
        G.dm = (c0-cm)/T[36-FNK_TW];
        G.dp = (cp-c0)/T[36];
        G.g = cp-cm;
    }

    //  in double-float the double of the CPU only to its 48th bit: differences below that are 0
    if(P.wk>=0 && F[P.wk+4]>0.0f)
    {
        const sfr c0 = fnk_val(fnk_ld(f,q));
        const sfr tol = 1.0e-13f*(c0<0.0f ? -c0 : c0);
        const sfr av = G.g<0.0f ? -G.g : G.g;
        const sfr am = G.dm*T[36-FNK_TW], ap = G.dp*T[36];

        if(av<=tol) G.g = 0.0f;
        if((am<0.0f ? -am : am)<=tol) G.dm = 0.0f;
        if((ap<0.0f ? -ap : ap)<=tol) G.dp = 0.0f;
    }

    return G;
}

//  a: [0] eta, [1] Fifsf (double-float, with their ghost cells), [3] the still water depth, [10] the table of x,
//  [11] of y, [12] 1: A 316 1; out: [2] WL, [4] Fx, [5] Ex, [6] Exx, [7] Fy, [8] Ey, [9] Eyy, [13] Exu, [14] Eyu.
//  Fx, Fy: the Godunov gradient of Fifsf; Ex, Ey upwinded by it, where it is 0 by the central difference of Fifsf; Exu,
//  Eyu the mean of both biases
FNK_INL void fnk_disc(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const int i = fnk_ci(P,g), j = fnk_cj(P,g);
    const int q = fnk_s(P,i,j);
    const device sfr *e = F + P.a[0];
    const device sfr *f = F + P.a[1];

    const sfr wl = fnk_val(fnk_df_add(fnk_ld(e,q),fnk_dfv(F[P.a[3]+q],0.0f)));

    //  the static coastline (A 343 1, P.wd, P.wk; WL not below A 344): a dry cell keeps
    //  its gradients (fnpf_fsfbc_wd::fsfdisc, WETDRY); the Godunov gradient needs both stencils wet, with one of them the
    //  gradient upwinded by the central difference, and Fx, Fy of an upwind stencil that is not wet are 0 (A 316 0;
    //  Ex, Ey are the plain WENO of eta, as on the CPU); at the front of A 336 Ex, Ey, Exu, Eyu from the wet neighbours
    //  with Exx = Eyy = 0
    const sfr wmn = P.wk>=0 ? F[P.wk] : 0.0f;
    F[P.a[2]+q] = wl>wmn ? wl : wmn;

    const int b = fnk_wdb(P,B,q);

    if((b&1)==0)
    return;

    {
    const device sfr *T = F + P.a[10] + (i+3)*FNK_TW;
    const sfr vel = fnk_dif(fnk_ld(f,q+P.jmax),fnk_ld(f,q-P.jmax));
    const fnk_bias gf = fnk_dweno(P,f,T,q,P.jmax);
    const fnk_bias ge = fnk_dweno(P,e,T,q,P.jmax);

    const fnk_grad d = fnk_fbd(P,F,f,T,q,P.jmax,gf,vel);
    const bool wl = (b&8)!=0;
    const bool wr = (b&16)!=0;

    sfr fx = 0.0f;
    if(wl && wr) fx = fnk_god(gf.gm,gf.gp);
    else if((d.g>0.0f && wl) || (d.g<0.0f && wr)) fx = fnk_up(gf,vel);
    else if(P.a[12]==1) fx = fnk_fb(d.dm,d.dp,(fnk_wdb(P,B,q-P.jmax)&1)!=0,(fnk_wdb(P,B,q+P.jmax)&1)!=0,d.g);

    F[P.a[4]+q] = fx;
    F[P.a[5]+q] = fnk_up(ge,fx!=0.0f ? fx : vel);
    F[P.a[13]+q] = 0.5f*(ge.gm + ge.gp);
    F[P.a[6]+q] = (ge.dp - ge.dm)/T[37];

    if((b&2)!=0)
    {
    const bool bw = (fnk_wdb(P,B,q-P.jmax)&1)!=0;
    const bool fw = (fnk_wdb(P,B,q+P.jmax)&1)!=0;
    const sfr gb = bw ? fnk_dif(fnk_ld(e,q),fnk_ld(e,q-P.jmax))/T[36-FNK_TW] : 0.0f;
    const sfr gw = fw ? fnk_dif(fnk_ld(e,q+P.jmax),fnk_ld(e,q))/T[36] : 0.0f;

    sfr ex = 0.0f;
    if(fx>0.0f && bw) ex = gb;
    else if(fx<0.0f && fw) ex = gw;
    else if(bw && fw) ex = 0.5f*(gb+gw);
    else if(bw) ex = gb;
    else if(fw) ex = gw;

    F[P.a[5]+q] = ex;
    F[P.a[13]+q] = bw && fw ? 0.5f*(gb+gw) : gb+gw;
    F[P.a[6]+q] = 0.0f;
    }
    }

    //  a[31]: 0, or for REEF3D_FNPF_DEVICE_CHECK 1: the stride of y from a[30] (1), 10 + k: number k of fnk_weno_dbg
    //  as Fy and Ey
    if(P.jdir!=0 && P.a[31]==0)
    {
    const device sfr *T = F + P.a[11] + (j+3)*FNK_TW;
    const sfr vel = fnk_dif(fnk_ld(f,q+1),fnk_ld(f,q-1));
    const fnk_bias gf = fnk_dweno(P,f,T,q,1);
    const fnk_bias ge = fnk_dweno(P,e,T,q,1);

    const fnk_grad d = fnk_fbd(P,F,f,T,q,1,gf,vel);
    const bool wl = (b&32)!=0;
    const bool wr = (b&64)!=0;

    sfr fy = 0.0f;
    if(wl && wr) fy = fnk_god(gf.gm,gf.gp);
    else if((d.g>0.0f && wl) || (d.g<0.0f && wr)) fy = fnk_up(gf,vel);
    else if(P.a[12]==1) fy = fnk_fb(d.dm,d.dp,(fnk_wdb(P,B,q-1)&1)!=0,(fnk_wdb(P,B,q+1)&1)!=0,d.g);

    F[P.a[7]+q] = fy;
    F[P.a[8]+q] = fnk_up(ge,fy!=0.0f ? fy : vel);
    F[P.a[14]+q] = 0.5f*(ge.gm + ge.gp);
    F[P.a[9]+q] = (ge.dp - ge.dm)/T[37];

    if((b&2)!=0)
    {
    const bool bw = (fnk_wdb(P,B,q-1)&1)!=0;
    const bool fw = (fnk_wdb(P,B,q+1)&1)!=0;
    const sfr gb = bw ? fnk_dif(fnk_ld(e,q),fnk_ld(e,q-1))/T[36-FNK_TW] : 0.0f;
    const sfr gw = fw ? fnk_dif(fnk_ld(e,q+1),fnk_ld(e,q))/T[36] : 0.0f;

    sfr ey = 0.0f;
    if(fy>0.0f && bw) ey = gb;
    else if(fy<0.0f && fw) ey = gw;
    else if(bw && fw) ey = 0.5f*(gb+gw);
    else if(bw) ey = gb;
    else if(fw) ey = gw;

    F[P.a[8]+q] = ey;
    F[P.a[14]+q] = bw && fw ? 0.5f*(gb+gw) : gb+gw;
    F[P.a[9]+q] = 0.0f;
    }
    }

    if(P.jdir!=0 && P.a[31]==1)
    {
    const int sy = P.a[30];
    const device sfr *T = F + P.a[11] + (j+3)*FNK_TW;
    const sfr vel = fnk_dif(fnk_ld(f,q+sy),fnk_ld(f,q-sy));
    const fnk_bias gf = fnk_dweno(P,f,T,q,sy);
    const fnk_bias ge = fnk_dweno(P,e,T,q,sy);

    const fnk_grad d = fnk_fbd(P,F,f,T,q,sy,gf,vel);
    const bool wl = (b&32)!=0;
    const bool wr = (b&64)!=0;

    sfr fy = 0.0f;
    if(wl && wr) fy = fnk_god(gf.gm,gf.gp);
    else if((d.g>0.0f && wl) || (d.g<0.0f && wr)) fy = fnk_up(gf,vel);
    else if(P.a[12]==1) fy = fnk_fb(d.dm,d.dp,(fnk_wdb(P,B,q-sy)&1)!=0,(fnk_wdb(P,B,q+sy)&1)!=0,d.g);

    F[P.a[7]+q] = fy;
    F[P.a[8]+q] = fnk_up(ge,fy!=0.0f ? fy : vel);
    F[P.a[14]+q] = 0.5f*(ge.gm + ge.gp);
    F[P.a[9]+q] = (ge.dp - ge.dm)/T[37];

    if((b&2)!=0)
    {
    const bool bw = (fnk_wdb(P,B,q-sy)&1)!=0;
    const bool fw = (fnk_wdb(P,B,q+sy)&1)!=0;
    const sfr gb = bw ? fnk_dif(fnk_ld(e,q),fnk_ld(e,q-sy))/T[36-FNK_TW] : 0.0f;
    const sfr gw = fw ? fnk_dif(fnk_ld(e,q+sy),fnk_ld(e,q))/T[36] : 0.0f;

    sfr ey = 0.0f;
    if(fy>0.0f && bw) ey = gb;
    else if(fy<0.0f && fw) ey = gw;
    else if(bw && fw) ey = 0.5f*(gb+gw);
    else if(bw) ey = gb;
    else if(fw) ey = gw;

    F[P.a[8]+q] = ey;
    F[P.a[14]+q] = bw && fw ? 0.5f*(gb+gw) : gb+gw;
    F[P.a[9]+q] = 0.0f;
    }
    }

    if(P.jdir!=0 && P.a[31]>=10)
    {
    const device sfr *T = F + P.a[11] + (j+3)*FNK_TW;
    const sfr vel = fnk_dif(fnk_ld(f,q+1),fnk_ld(f,q-1));

    F[P.a[7]+q] = fnk_dweno_dbg(P,f,T,q,1,vel,P.a[31]-10);
    F[P.a[8]+q] = fnk_dweno_dbg(P,e,T,q,1,vel,P.a[31]-10);
    }
}

//  the sigma metrics of a column at s (fnpf_sigma_col): c the four numbers bx/W, ex/W, by/W, ey/W
FNK_INL sfr fnk_sx(const device sfr *c, int ns, int q, sfr s)
{
    return (1.0f - s)*c[q] - s*c[ns+q];
}

FNK_INL sfr fnk_sy(const device sfr *c, int ns, int q, sfr s)
{
    return (1.0f - s)*c[2*ns+q] - s*c[3*ns+q];
}

//  a: [0] WL, [1] Ex, [2] Ey, [3] Exx, [4] Eyy, [5] Bx, [6] By, [7] Bxx, [8] Byy, [13] the table of x, [14] of y,
//  [15] the walls of the column (bytes: 1 i-1, 2 i+1, 4 j-1, 8 j+1), [16] of the bed node ZN, DZN, DZN below, DZP
//  below; out: [9] sigz, [10] bx/W, ex/W, by/W, ey/W (four slices), [11] RMG_MC of level 0: planes 5 .. 15 (g, d, e,
//  a, b, the bed row), [12] RMG_MCL: plane 10 (with l0b)
FNK_INL void fnk_col(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const int i = fnk_ci(P,g), j = fnk_cj(P,g);
    const int q = fnk_s(P,i,j);
    const int ns = P.ns;

    const sfr wl = F[P.a[0]+q];
    const sfr W = fnk_abs(wl)>P.wtiny ? wl : P.wmin;
    const sfr W2 = W*W;
    const sfr ex = F[P.a[1]+q], ey = F[P.a[2]+q];
    const sfr exx = F[P.a[3]+q], eyy = F[P.a[4]+q];
    const sfr bx = F[P.a[5]+q], by = F[P.a[6]+q];
    const sfr bxx = F[P.a[7]+q], byy = F[P.a[8]+q];

    const sfr sz = 1.0f/W;
    const sfr bxW = bx/W, exW = ex/W;
    const sfr byW = by/W, eyW = ey/W;
    const sfr tbx = bxx - bx*bx/W;
    const sfr tex = exx - ex*ex/W;
    const sfr tby = byy - by*by/W;
    const sfr tey = eyy - ey*ey/W;
    const sfr sbex = bx + ex, bex = bx*ex;
    const sfr sbey = by + ey, bey = by*ey;

    F[P.a[9]+q] = sz;

    device sfr *c = F + P.a[10];
    c[q] = bxW;
    c[ns+q] = exW;
    c[2*ns+q] = byW;
    c[3*ns+q] = eyW;

    //  s2 = sx^2 + sy^2 + sz^2 = g + s (d + s e), sxx = a + s b
    const sfr ux = bxW + exW;
    const sfr uy = byW + eyW;

    device sfr *mc = fnk_l0(P,F,B,11);
    const int qc = fnk_rq(P,i,j,0);
    const int sk = P.sk;

    mc[5*sk+qc] = bxW*bxW + byW*byW + sz*sz;
    mc[6*sk+qc] = -2.0f*(bxW*ux + byW*uy);
    mc[7*sk+qc] = ux*ux + uy*uy;
    mc[8*sk+qc] = (tbx + tby)/W - (bxW*sbex + byW*sbey)/W - (bex + bey)/W2;
    mc[9*sk+qc] = -(tbx + tby + tex + tey)/W + (ux*sbex + uy*sbey)/W + 2.0f*(bex + bey)/W2;

    //  the bed row (k = 0) of fnpf_laplace_cds2::start
    const device sfr *TX = F + P.a[13] + (i+3)*FNK_TW;
    const device sfr *TY = F + P.a[14] + (j+3)*FNK_TW;
    const device sfr *zb = F + P.a[16];
    const int wall = B[P.a[15]+q];

    const sfr dxn = 1.0f/(TX[36]*TX[37]);
    const sfr dxs = 1.0f/(TX[36-FNK_TW]*TX[37]);
    const sfr dyw = 1.0f/(TY[36]*TY[37])*P.ydir;
    const sfr dye = 1.0f/(TY[36-FNK_TW]*TY[37])*P.ydir;
    const sfr dxc = TX[38];
    const sfr dyc = TY[38];

    const sfr s = zb[0];
    const sfr sx = (1.0f - s)*bxW - s*exW;
    const sfr sy = (1.0f - s)*byW - s*eyW;
    const sfr sxx = ((1.0f - s)/W)*tbx
                  - (s/W)*tex
                  - (sx/W)*sbex
                  - ((1.0f - 2.0f*s)/W2)*bex
                  + ((1.0f - s)/W)*tby
                  - (s/W)*tey
                  - (sy/W)*sbey
                  - ((1.0f - 2.0f*s)/W2)*bey;
    const sfr s2 = sx*sx + sy*sy + sz*sz;
    const sfr dzc = zb[1] + zb[2];

    sfr mn = -dxn;
    sfr ms = -dxs;
    sfr mw = -dyw;
    sfr me = -dye;
    sfr mt = -(s2/(zb[3]*zb[1]) + sxx/dzc);
    const sfr mb = -(s2/(zb[3]*zb[2]) - sxx/dzc);

    //  KBEDBC
    const sfr denom = sz + bx*sx + by*sy;

    mn +=  mb*2.0f*zb[1]*bx/(denom*dxc);
    ms += -mb*2.0f*zb[1]*bx/(denom*dxc);
    mw +=  mb*2.0f*zb[1]*by/(denom*dyc);
    me += -mb*2.0f*zb[1]*by/(denom*dyc);
    mt += mb;

    //  B 98 3, 4: the south coupling of the bed row at the inflow face, before it goes to the diagonal (the
    //  right-hand side takes ms Uin dx, fnpf_laplace_cds2::start)
    if(P.a[17]>=0 && (wall&16)!=0)
    F[P.a[17]+q] = ms;

    //  B 99 3, 4, 5, 7: the north coupling at the active beach
    if(P.a[17]>=0 && (wall&32)!=0)
    F[P.a[17]+q] = mn;

    //  a wall: the coupling goes to the diagonal
    if((wall&1)!=0) ms = 0.0f;
    if((wall&2)!=0) mn = 0.0f;
    if((wall&4)!=0) me = 0.0f;
    if((wall&8)!=0) mw = 0.0f;

    if(P.knoz<2)
    mt = 0.0f;

    //  the diagonal from the sum of the row, in double-float: a constant potential is in the null space of the
    //  operator of the device to its last digit
    fnk_df sp = fnk_two_sum(mn,ms);
    sp = fnk_df_add(sp,fnk_two_sum(mw,me));
    sp = fnk_df_add(sp,fnk_dfv(mt,0.0f));

    mc[10*sk+qc] = -sp.h;
    mc[11*sk+qc] = mn;
    mc[12*sk+qc] = ms;
    mc[13*sk+qc] = mw;
    mc[14*sk+qc] = me;
    mc[15*sk+qc] = mt;

    //  the Robin top row of A 310 5 (planes 16 .. 19, fnk_rob after this kernel): none
    for(int m=16; m<20; ++m)
    mc[m*sk+qc] = 0.0f;

    if(P.l0b!=0)
    {
    device sfr *mcl = fnk_l0(P,F,B,12);
    mcl[10*sk+qc] = -sp.l;

    for(int m=16; m<20; ++m)
    mcl[m*sk+qc] = 0.0f;
    }
    else
    mc[10*sk+qc] = -(sp.h + sp.l);
}

//  the walls of a column: its neighbour column in a direction, or itself (ghostcell::fivec: the ghost column
//  holds the values of the column)
FNK_INL int fnk_in(int wall, int i){return (wall&2)!=0 ? i : i+1;}
FNK_INL int fnk_is(int wall, int i){return (wall&1)!=0 ? i : i-1;}
FNK_INL int fnk_jw(int wall, int j){return (wall&8)!=0 ? j : j+1;}
FNK_INL int fnk_je(int wall, int j){return (wall&4)!=0 ? j : j-1;}

//  a: [0] Fi (level 0, double-float), [1] Bx, [2] By, [3] sigz, [4] the metrics of the columns (fnk_col), [6] the
//  table of x, [7] of y, [8] the walls (bytes), [9] of the bed node ZN, DZN; out: [5] Fi(k = -1) - Fi(k = 0)
FNK_INL void fnk_bedg(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const int i = fnk_ci(P,g), j = fnk_cj(P,g);
    const int q = fnk_s(P,i,j);
    const device sfr *X = fnk_l0(P,F,B,0);
    const int wall = B[P.a[8]+q];

    fnk_df fn = fnk_ld(X,fnk_rq(P,fnk_in(wall,i),j,0));
    fnk_df fs = fnk_ld(X,fnk_rq(P,fnk_is(wall,i),j,0));
    const fnk_df fw = fnk_ld(X,fnk_rq(P,i,fnk_jw(wall,j),0));
    const fnk_df fe = fnk_ld(X,fnk_rq(P,i,fnk_je(wall,j),0));

    //  B 98 3, 4: the ghost column of the inflow is Fi - Uin dx (ghostcell::fivec), with Uin of the stage before (the
    //  ghost nodes are those of the last start7V when bedbc_sig runs)
    if(P.a[10]>=0 && (wall&16)!=0)
    fs = fnk_df_sub(fs,fnk_dfv(F[P.a[10]+q]*F[P.a[6]+(i+2)*FNK_TW+36],0.0f));

    //  B 99 3, 4, 5, 7: the ghost column of the active beach is Fi + Uin dx with Uin of this stage
    //  (iowave::active_beach_fnpf writes the ghost nodes)
    if(P.a[10]>=0 && (wall&32)!=0)
    fn = fnk_df_add(fn,fnk_dfv(F[P.a[10]+q]*F[P.a[6]+(i+4)*FNK_TW+36],0.0f));

    const sfr bx = F[P.a[1]+q], by = F[P.a[2]+q];
    const device sfr *zb = F + P.a[9];

    const sfr bcval = (bx*fnk_dif(fn,fs)/F[P.a[6]+(i+3)*FNK_TW+38]

                    +  by*fnk_dif(fw,fe)/F[P.a[7]+(j+3)*FNK_TW+38]);

    const sfr sgx = fnk_sx(F+P.a[4],P.ns,q,zb[0]);
    const sfr sgy = fnk_sy(F+P.a[4],P.ns,q,zb[0]);

    const sfr denom = F[P.a[3]+q] + bx*sgx + by*sgy;

    F[P.a[5]+q] = (bcval/denom)*(1.0f*zb[1]);
}

//  the node k of a column for the cross-derivatives: Fifsf at the free surface, the ghost node below the bed
FNK_INL fnk_df fnk_node(const fnk_par P, const device sfr *X, const device sfr *fs, const device sfr *bg, int i, int j, int k)
{
    if(k>=P.knoz)
    return fnk_ld(fs,fnk_s(P,i,j));

    if(k<0)
    return fnk_df_add(fnk_ld(X,fnk_rq(P,i,j,0)),fnk_dfv(bg[fnk_s(P,i,j)],0.0f));

    return fnk_ld(X,fnk_rq(P,i,j,k));
}

//  a: [0] Fi (level 0), [2] Fifsf (double-float slice), [3] the bed ghost increments (fnk_bedg), [4] the metrics of
//  the columns, [5] RMG_MC, [6] RMG_MCL, [7] RMG_ML, [8] RMG_MLL of level 0, [9] the table of x, [10] of y, [11] the
//  walls (bytes), [12] per layer ZN and DZN + DZN below; out: [1] the right-hand side (level 0, double-float)
//  A 310 5: [16] >= 0 B/D of the Robin rows (double-float slice, fnk_rob), else -1
//  A 430 (fnpf_laplace_cds2: the tolerance of the solve relative to the right-hand side without the mean fm of the
//  surface potential, bm = b + mt fm in the top rows): [15] > 0, six numbers per column for the sums of the host,
//  made with a constant cref near fm (svch, svcl) so that they do not cancel: the sum of b^2, the sum of e^2 with
//  e = b + mt cref in the top row and b below, e mt' and mt'^2 of the top row (mt' = - mt), Fifsf - cref, 1
FNK_INL void fnk_rhs(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const int i = fnk_ci(P,g), j = fnk_cj(P,g);
    const int q = fnk_s(P,i,j);
    const device sfr *X = fnk_l0(P,F,B,0);
    device sfr *R = fnk_l0(P,F,B,1);
    const device sfr *fs = F + P.a[2];
    const device sfr *bg = F + P.a[3];
    const device sfr *zk = F + P.a[12];
    const int wall = B[P.a[11]+q];
    const int nz = P.knoz;

    const int inn = fnk_in(wall,i), iss = fnk_is(wall,i);
    const int jw = fnk_jw(wall,j), je = fnk_je(wall,j);

    //  the static coastline (A 343 1): a dry column is not solved (act 0)
    if((fnk_wdb(P,B,q)&1)==0)
    {
    for(int k=0; k<nz; ++k)
    fnk_st(R,fnk_rq(P,i,j,k),fnk_dfv(0.0f,0.0f));

    if(P.a[15]>0)
    for(int m=0; m<6; ++m)
    F[P.a[15]+6*q+m] = 0.0f;

    return;
    }

    const sfr dxc = F[P.a[9]+(i+3)*FNK_TW+38];
    const sfr dyc = F[P.a[10]+(j+3)*FNK_TW+38];

    //  A 430 (a[15], see there): the sums of the column
    const fnk_df cref = fnk_dfv(P.svch,P.svcl);
    sfr sb = 0.0f, se = 0.0f, sem = 0.0f, smm = 0.0f;

    for(int k=0; k<nz; ++k)
    {
        const sfr s = zk[2*k];
        const sfr dzc = zk[2*k+1];
        const sfr sx = fnk_sx(F+P.a[4],P.ns,q,s);
        const sfr sy = fnk_sy(F+P.a[4],P.ns,q,s);

        //  f(i+1,k+1) - f(i-1,k+1) - f(i+1,k-1) + f(i-1,k-1)
        fnk_df dx = fnk_df_sub(fnk_node(P,X,fs,bg,inn,j,k+1),fnk_node(P,X,fs,bg,iss,j,k+1));
        dx = fnk_df_sub(dx,fnk_node(P,X,fs,bg,inn,j,k-1));
        dx = fnk_df_add(dx,fnk_node(P,X,fs,bg,iss,j,k-1));

        fnk_df dy = fnk_df_sub(fnk_node(P,X,fs,bg,i,jw,k+1),fnk_node(P,X,fs,bg,i,je,k+1));
        dy = fnk_df_sub(dy,fnk_node(P,X,fs,bg,i,jw,k-1));
        dy = fnk_df_add(dy,fnk_node(P,X,fs,bg,i,je,k-1));

        sfr rv = 2.0f*sx*fnk_val(dx)/(dxc*dzc)
               + 2.0f*sy*fnk_val(dy)/(dyc*dzc)*P.ydir;

        //  B 98 3, 4: the inflow face (fnpf_laplace_cds2::start, A 329 1): the ghost column is Fi - Uin dx
        //  (ghostcell::fivec; at the node below the bed the mirror), and ms Uin dx with the south coupling of the
        //  row (the bed row with its KBEDBC part, fnk_col)
        if(P.a[13]>=0 && (wall&16)!=0)
        {
            const device sfr *U = F + P.a[13];
            const sfr dxm = F[P.a[9]+(i+2)*FNK_TW+36];
            const sfr ms = k==0 ? F[P.a[14]+q] : -1.0f/(dxm*F[P.a[9]+(i+3)*FNK_TW+37]);
            const sfr um = U[(k>0 ? k-1 : 0)*P.ns+q];

            rv += 2.0f*sx*dxm*(U[(k+1)*P.ns+q] - um)/(dxc*dzc);
            rv += ms*U[k*P.ns+q]*dxm;
        }

        //  B 99 3, 4, 5, 7: the active beach (fnpf_laplace_cds2::start, B 99 > 2, A 329 1): the cross-derivative in x
        //  is that of Uin (0 at the node below the bed, as on the CPU), and - mn Uin dx with the north coupling
        if(P.a[13]>=0 && (wall&32)!=0)
        {
            const device sfr *U = F + P.a[13];
            const sfr dxp = F[P.a[9]+(i+3)*FNK_TW+36];
            const sfr mn = k==0 ? F[P.a[14]+q] : -1.0f/(dxp*F[P.a[9]+(i+3)*FNK_TW+37]);
            const sfr um = k>0 ? U[(k-1)*P.ns+q] : 0.0f;

            rv = 2.0f*sx*(U[(k+1)*P.ns+q] - um)/dzc
               + 2.0f*sy*fnk_val(dy)/(dyc*dzc)*P.ydir
               - mn*U[k*P.ns+q]*F[P.a[9]+(i+4)*FNK_TW+36];
        }

        //  the psi solves of the bodies (X 10; a[13] -2): Uin 0 at the active beach, no cross-derivative in x there
        if(P.a[13]==-2 && (wall&32)!=0)
        rv = 2.0f*sy*fnk_val(dy)/(dyc*dzc)*P.ydir;

        fnk_df b = fnk_dfv(rv,0.0f);

        //  the free surface: - mt Fifsf with mt of the operator of the device (rmg_df_cellrow: s2 A + sxx C)
        if(k==nz-1 && k>0)
        {
            const device sfr *mc = fnk_l0(P,F,B,5);
            const device sfr *ml = fnk_l0(P,F,B,7);
            const int qc = fnk_rq(P,i,j,0);
            const int sk = P.sk;

            fnk_df cg, cd, ce, ca, cb, ds, dA, dC;

            if(P.l0b!=0)
            {
            const device sfr *mcl = fnk_l0(P,F,B,6);
            const device sfr *mll = fnk_l0(P,F,B,8);
            cg = fnk_dfv(mc[5*sk+qc],mcl[5*sk+qc]);
            cd = fnk_dfv(mc[6*sk+qc],mcl[6*sk+qc]);
            ce = fnk_dfv(mc[7*sk+qc],mcl[7*sk+qc]);
            ca = fnk_dfv(mc[8*sk+qc],mcl[8*sk+qc]);
            cb = fnk_dfv(mc[9*sk+qc],mcl[9*sk+qc]);
            ds = fnk_dfv(ml[k],mll[k]);
            dA = fnk_dfv(ml[nz+k],mll[nz+k]);
            dC = fnk_dfv(ml[3*nz+k],mll[3*nz+k]);
            }
            else
            {
            cg = fnk_dfv(mc[5*sk+qc],0.0f);
            cd = fnk_dfv(mc[6*sk+qc],0.0f);
            ce = fnk_dfv(mc[7*sk+qc],0.0f);
            ca = fnk_dfv(mc[8*sk+qc],0.0f);
            cb = fnk_dfv(mc[9*sk+qc],0.0f);
            ds = fnk_dfv(ml[k],0.0f);
            dA = fnk_dfv(ml[nz+k],0.0f);
            dC = fnk_dfv(ml[3*nz+k],0.0f);
            }

            const fnk_df s2 = fnk_df_adds(cg,fnk_df_muls(ds,fnk_df_adds(cd,fnk_df_muls(ds,ce))));
            const fnk_df sxx = fnk_df_adds(ca,fnk_df_muls(ds,cb));
            const fnk_df s2A = fnk_df_muls(s2,dA);
            const fnk_df sC = fnk_df_muls(sxx,dC);

            //  A 310 5 (a[16] >= 0): the Robin row eliminated, B/D in place of Fifsf (fnk_rob)
            b = fnk_df_add(b,fnk_df_mul(fnk_df_add(s2A,sC),P.a[16]>=0 ? fnk_ld(F+P.a[16],q) : fnk_ld(fs,q)));

            //  the row without the constant cref of the potential: b - (s2A + sC) cref
            const fnk_df mt = fnk_df_add(s2A,sC);
            const sfr e = fnk_val(fnk_df_sub(b,fnk_df_mul(mt,cref)));
            const sfr bv = fnk_val(b);
            sb += bv*bv;
            se += e*e;
            sem += e*fnk_val(mt);
            smm += fnk_val(mt)*fnk_val(mt);
        }
        else
        {
            const sfr bv = fnk_val(b);
            sb += bv*bv;
            se += bv*bv;
        }

        fnk_st(R,fnk_rq(P,i,j,k),b);
    }

    if(P.a[15]>0)
    {
        F[P.a[15]+6*q] = sb;
        F[P.a[15]+6*q+1] = se;
        F[P.a[15]+6*q+2] = sem;
        F[P.a[15]+6*q+3] = smm;
        F[P.a[15]+6*q+4] = fnk_dif(fnk_ld(fs,q),cref);
        F[P.a[15]+6*q+5] = 1.0f;
    }
}

//  A 430: the sums of fnk_rhs per row i of the grid (list of the knox rows); a: [0] the six numbers of the columns,
//  [1] out, six per row
FNK_INL void fnk_bsum(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    for(int m=0; m<6; ++m)
    {
        sfr v = 0.0f;

        for(int j=0; j<P.knoy; ++j)
        v += F[P.a[0]+6*fnk_s(P,g,j)+m];

        F[P.a[1]+6*g+m] = v;
    }
}

//  a: [0] Fi (level 0, double-float), [1] Fn (the same layout, in the numbers)
//  sv 8, 16 (the start value from the solutions of this stage in the steps before): a [2] .. [5] the solutions
//  kept, one number per cell of level 0, each less its constant. 8: Fi - c into [2]; 16: Fi = svb Fi + c + the sum
//  of svw0..3 times [2]..[5] in the wet columns (c the weighted sum of their constants)
FNK_INL void fnk_sv(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const int i = fnk_ci(P,g), j = fnk_cj(P,g);
    device sfr *X = fnk_l0(P,F,B,0);
    device sfr *N = F + P.a[1];
    const bool wet = (fnk_wdb(P,B,fnk_s(P,i,j))&1)!=0;

    if((P.sv&24)!=0)
    {
        const fnk_df c = fnk_dfv(P.svch,P.svcl);

        for(int k=0; k<P.knoz; ++k)
        {
            const int q = fnk_rq(P,i,j,k);

            if((P.sv&8)!=0)
            F[P.a[2]+q] = fnk_dif(fnk_ld(X,q),c);

            if((P.sv&16)!=0 && wet)
            {
                const sfr v = P.svw0*F[P.a[2]+q] + P.svw1*F[P.a[3]+q] + P.svw2*F[P.a[4]+q] + P.svw3*F[P.a[5]+q];
                fnk_df x = fnk_df_add(c,fnk_dfv(v,0.0f));

                if(P.svb!=0.0f)
                x = fnk_df_add(x,fnk_df_mul(fnk_ld(X,q),fnk_dfv(P.svb,0.0f)));

                fnk_st(X,q,x);
            }
        }

        return;
    }

    for(int k=0; k<P.knoz; ++k)
    {
        const int q = fnk_rq(P,i,j,k);
        const fnk_df f = fnk_ld(X,q);

        if((P.sv&1)!=0 && P.svb!=0.0f && wet)
        fnk_st(X,q,fnk_df_add(f,fnk_two_prod(P.svb,fnk_dif(fnk_ld(N,q),f))));

        if((P.sv&2)!=0)
        fnk_st(N,q,f);

        //  X 10: Fi = N (the potential put back after a psi solve, the start value of a psi solve)
        if((P.sv&4)!=0)
        fnk_st(X,q,fnk_ld(N,q));
    }
}

//  a: [0] Fi (level 0), [1] Fifsf (double-float slice), [2] sigz, [4] the weights of the stencil (the free
//  surface first); out: [3] Fz
FNK_INL void fnk_fz(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const int i = fnk_ci(P,g), j = fnk_cj(P,g);
    const int q = fnk_s(P,i,j);
    const device sfr *X = fnk_l0(P,F,B,0);
    const fnk_df f0 = fnk_ld(F+P.a[1],q);

    //  the weights sum to zero: sum w_m (f_m - f_0)
    sfr v = 0.0f;

    for(int m=1; m<P.npt; ++m)
    v += F[P.a[4]+m]*fnk_dif(fnk_ld(X,fnk_rq(P,i,j,P.knoz-m)),f0);

    //  the static coastline (A 343 1): 0 in a dry cell (fnpf_fsfbc_wd::fsfwvel), times the factor of the coastline
    //  (P.cr, coastline_Fz)
    sfr fz = (fnk_wdb(P,B,q)&1)!=0 ? F[P.a[2]+q]*v : 0.0f;

    if(P.cr>=0)
    fz *= F[P.cr+q];

    F[P.a[3]+q] = fz;
}

//  a: [0] Fi (level 0), [1] Fifsf (double-float slice), [2] the metrics of the columns, [3] Fz, [7] the table of x,
//  [8] of y, [9] the walls (bytes), [10] of the surface node ZN, DZN; out: [4] Us, [5] Vs, [6] Ws
FNK_INL void fnk_vels(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const int i = fnk_ci(P,g), j = fnk_cj(P,g);
    const int q = fnk_s(P,i,j);
    const device sfr *X = fnk_l0(P,F,B,0);
    const device sfr *fs = F + P.a[1];
    const device sfr *zt = F + P.a[10];
    const int wall = B[P.a[9]+q];

    const fnk_df f0 = fnk_ld(fs,q);
    const sfr dz = fnk_dif(f0,fnk_ld(X,fnk_rq(P,i,j,P.knoz-1)))/zt[1];

    const sfr sgx = fnk_sx(F+P.a[2],P.ns,q,zt[0]);
    const sfr sgy = fnk_sy(F+P.a[2],P.ns,q,zt[0]);

    sfr u = fnk_dif(fnk_ld(fs,fnk_s(P,fnk_in(wall,i),j)),fnk_ld(fs,fnk_s(P,fnk_is(wall,i),j)))/F[P.a[7]+(i+3)*FNK_TW+38]
          + sgx*dz;

    //  B 98 3, 4: the ghost column of the inflow is Fi - Uin dx (ghostcell::fivec)
    if(P.a[11]>=0 && (wall&16)!=0)
    u += F[P.a[11]+P.knoz*P.ns+q]*F[P.a[7]+(i+2)*FNK_TW+36]/F[P.a[7]+(i+3)*FNK_TW+38];

    //  B 99 3, 4, 5, 7: Fi + Uin dx at the active beach (ghostcell::fivec takes the same dx as at the inflow)
    if(P.a[11]>=0 && (wall&32)!=0)
    u += F[P.a[11]+P.knoz*P.ns+q]*F[P.a[7]+(i+2)*FNK_TW+36]/F[P.a[7]+(i+3)*FNK_TW+38];

    sfr v = fnk_dif(fnk_ld(fs,fnk_s(P,i,fnk_jw(wall,j))),fnk_ld(fs,fnk_s(P,i,fnk_je(wall,j))))/F[P.a[8]+(j+3)*FNK_TW+38]
          + sgy*dz;

    sfr w = F[P.a[3]+q];

    if(i<=P.icl)
    {
        if(u<=-P.n61) u = -P.c95*P.n61;
        if(u>=P.n61)  u =  P.c95*P.n61;
        if(v<=-P.n61) v = -P.c95*P.n61;
        if(v>=P.n61)  v =  P.c95*P.n61;
        if(w<=-P.n61) w = -P.c95*P.n61;
        if(w>=P.n61)  w =  P.c95*P.n61;
    }

    //  the static coastline (A 343 1): 0 next to a dry cell, times the factor of the coastline (P.cr, coastline_vel_sl)
    if((fnk_wdb(P,B,q)&4)!=0)
    u = v = w = 0.0f;

    if(P.cr>=0)
    {
    const sfr r = F[P.cr+q];
    u *= r;
    v *= r;
    w *= r;
    }

    F[P.a[4]+q] = u;
    F[P.a[5]+q] = v;
    F[P.a[6]+q] = w;
}

//  ------------------------------------------------------ the static coastline (A 343 1)
//  fnpf_fsfbc_wd: one byte per cell of a slice (with its ghost cells), from the wet mask of the run, which A 343 1
//  does not change: 1 wet, 2 the front of A 336 (a dry cell within three cells), 4 a dry cell among the eight
//  neighbours (velcalc_sig: the velocities 0), 8, 16 the WENO stencil of x upwind from the left, from the right is
//  wet, 32, 64 of y, 128 a donor of the clamp (wet inside the domain). Without them (a[slot] < 0) every cell is wet.
//  (fnk_wdb, before the kernels)

//  a double-float slice times a factor per cell (the coastline band, fnpf_fsfbc_wd::coastline_eta, _fi): a: [0] the
//  slice, [1] the factors (1: unchanged)
FNK_INL void fnk_cmul(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const int q = fnk_s(P,fnk_ci(P,g),fnk_cj(P,g));
    const sfr r = F[P.a[1]+q];

    if(r!=1.0f)
    fnk_st(F+P.a[0],q,fnk_df_muls(fnk_ld(F+P.a[0],q),fnk_dfv(r,0.0f)));
}

//  the dry columns keep their potential (REEFMG leaves them out of the solve; the outer iteration of the device adds
//  its corrections everywhere): list of the dry columns: a: [0] Fi (level 0), [2] their potential (double-float, nz
//  per column), [3] 0 the potential back to Fi, 1 Fi kept as their potential (A 343 2: after a change of the flags),
//  2 Fi 0 (no unknowns of the solve, as the CPU's REEFMG has them);
//  I: [1] i, j per column
FNK_INL void fnk_dryx(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    device sfr *X = fnk_l0(P,F,B,0);
    const int i = I[P.a[1]+2*g], j = I[P.a[1]+2*g+1];

    if(P.a[3]==1)
    for(int k=0; k<P.knoz; ++k)
    fnk_st(F+P.a[2],g*P.knoz+k,fnk_ld(X,fnk_rq(P,i,j,k)));
    else if(P.a[3]==2)
    for(int k=0; k<P.knoz; ++k)
    fnk_st(X,fnk_rq(P,i,j,k),fnk_dfv(0.0f,0.0f));
    else
    for(int k=0; k<P.knoz; ++k)
    fnk_st(X,fnk_rq(P,i,j,k),fnk_ld(F+P.a[2],g*P.knoz+k));
}

//  fnpf_fsfbc_wd::wetdry, A 343 1, A 337 >= 1, first part: a wet cell with WL <= A 344 gets eta = 1.1 A 344 - depth
//  and Fifsf the mean of its wet neighbours (wet_nb_average), the volume added (wd_dvol) and the number of its
//  donors (wd_nwet). a: [0] eta, [1] Fifsf (double-float), [2] the depth, [3] its low parts, [4] the bytes, [5] the
//  volume (double-float), [6] the donors, [7] Fifsf of the clamped cell (double-float), [8] 1 where clamped; P.wk the
//  constants A 344, 1.1 A 344 (double-float) and the margin of A 343 2
FNK_INL void fnk_wd1(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const int i = fnk_ci(P,g), j = fnk_cj(P,g);
    const int q = fnk_s(P,i,j);
    device sfr *e = F + P.a[0];
    const device sfr *f = F + P.a[1];
    const device sfr *k = F + P.wk;
    const int b = fnk_wdb(P,B,q);
    const fnk_df dep = fnk_dfv(F[P.a[2]+q],F[P.a[3]+q]);

    fnk_df dv = fnk_dfv(0.0f,0.0f);
    sfr nw = 0.0f, cf = 0.0f;

    //  a[14] 1: wetdry of this stage was done by the CPU (A 343 2, the first stage of a step): nothing is clamped, only
    //  WL in fnk_wd2
    if(P.a[14]==1)
    {
    fnk_st(F+P.a[5],q,dv);
    F[P.a[6]+q] = nw;
    F[P.a[8]+q] = cf;
    return;
    }

    //  A 343 2 (a[12] 1, a[13] the bytes of FB_WD2; fnpf_fsfbc_wd::wetdry_dynamic, the constraints): only the cells
    //  that may wet and dry; a dry one is held at WL = A 344 with the volume of the step if it was wet at its start,
    //  a wet one below A 344 (not equal) is clamped as with A 343 1
    const int b2 = P.a[12]==1 ? int(B[P.a[13]+q]) : 1;

    if(P.a[12]==1 && (b2&1)!=0 && (b&1)==0)
    {
        const fnk_df et = fnk_ld(e,q);
        fnk_df ed = fnk_df_sub(fnk_dfv(k[0],k[1]),dep);

        //  in double (k[4] 0) the CPU's rounding of A 344 - depth: a cell rewetted without water is then on the
        //  criterion as on the CPU
        if(k[4]==0.0f)
        ed.l = 0.0f;

        if((b2&2)!=0)
        dv = fnk_df_sub(ed,et);

        fnk_st(e,q,ed);
    }

    if((b&1)!=0 && (b2&1)!=0)
    {
        const fnk_df et = fnk_ld(e,q);
        const fnk_df ws = fnk_df_add(et,dep);
        const sfr wl = fnk_dif(ws,fnk_dfv(k[0],k[1]));

        //  A 343 2: the CPU's eta + depth < A 344 in its own rounding (in double eta + depth of a cell rewetted on the
        //  criterion is A 344 exactly there, not to the last digit of the double-float sum); with double-float numbers
        //  with the margin k[4]
        if(P.a[12]==1 ? (k[4]==0.0f ? fnk_val(ws)<k[0] : wl<-k[4]) : wl<=0.0f)
        {
            const fnk_df ew = fnk_df_sub(fnk_dfv(k[2],k[3]),dep);
            dv = fnk_df_sub(ew,et);
            fnk_st(e,q,ew);

            const int sx = P.jmax;
            fnk_df s = fnk_dfv(0.0f,0.0f);
            sfr n = 0.0f;

            if((fnk_wdb(P,B,q-sx)&128)!=0) {s = fnk_df_add(s,fnk_ld(f,q-sx)); n += 1.0f;}
            if((fnk_wdb(P,B,q+sx)&128)!=0) {s = fnk_df_add(s,fnk_ld(f,q+sx)); n += 1.0f;}

            if(P.jdir==1)
            {
            if((fnk_wdb(P,B,q-1)&128)!=0) {s = fnk_df_add(s,fnk_ld(f,q-1)); n += 1.0f;}
            if((fnk_wdb(P,B,q+1)&128)!=0) {s = fnk_df_add(s,fnk_ld(f,q+1)); n += 1.0f;}
            }

            fnk_st(F+P.a[7],q,n>0.0f ? fnk_df_divs(s,n) : fnk_ld(f,q));
            cf = 1.0f;
        }
    }

    if(dv.h!=0.0f || dv.l!=0.0f)
    {
        const int sx = P.jmax;
        if((fnk_wdb(P,B,q-sx)&128)!=0) nw += 1.0f;
        if((fnk_wdb(P,B,q+sx)&128)!=0) nw += 1.0f;

        if(P.jdir==1)
        {
        if((fnk_wdb(P,B,q-1)&128)!=0) nw += 1.0f;
        if((fnk_wdb(P,B,q+1)&128)!=0) nw += 1.0f;
        }
    }

    fnk_st(F+P.a[5],q,dv);
    F[P.a[6]+q] = nw;
    F[P.a[8]+q] = cf;
}

//  ... second part: the clamped cells take their Fifsf, a donor gives its share of the volume of the clamped
//  neighbours (wd_redistribute, a[11] 1: A 334 1), not below A 344, and WL = eta + depth everywhere.
//  a: as fnk_wd1, [10] WL (out)
FNK_INL void fnk_wd2(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const int i = fnk_ci(P,g), j = fnk_cj(P,g);
    const int q = fnk_s(P,i,j);
    device sfr *e = F + P.a[0];
    const device sfr *k = F + P.wk;
    const device sfr *dv = F + P.a[5];
    const device sfr *nw = F + P.a[6];
    const int b = fnk_wdb(P,B,q);
    const fnk_df dep = fnk_dfv(F[P.a[2]+q],F[P.a[3]+q]);

    if(F[P.a[8]+q]>0.5f)
    fnk_st(F+P.a[1],q,fnk_ld(F+P.a[7],q));

    if(P.a[11]==1 && (b&128)!=0)
    {
        fnk_df take = fnk_dfv(0.0f,0.0f);
        const int sx = P.jmax;

        if(i>0 && nw[q-sx]>0.5f)        take = fnk_df_add(take,fnk_df_divs(fnk_ld(dv,q-sx),nw[q-sx]));
        if(i<P.knox-1 && nw[q+sx]>0.5f) take = fnk_df_add(take,fnk_df_divs(fnk_ld(dv,q+sx),nw[q+sx]));

        if(P.jdir==1)
        {
        if(j>0 && nw[q-1]>0.5f)        take = fnk_df_add(take,fnk_df_divs(fnk_ld(dv,q-1),nw[q-1]));
        if(j<P.knoy-1 && nw[q+1]>0.5f) take = fnk_df_add(take,fnk_df_divs(fnk_ld(dv,q+1),nw[q+1]));
        }

        if(fnk_val(take)>0.0f)
        {
            fnk_df lim = fnk_df_sub(fnk_df_add(fnk_ld(e,q),dep),fnk_dfv(k[0],k[1]));

            if(fnk_val(lim)<0.0f)
            lim = fnk_dfv(0.0f,0.0f);

            if(fnk_dif(take,lim)>0.0f)
            take = lim;
        }

        fnk_st(e,q,fnk_df_sub(fnk_ld(e,q),take));
    }

    F[P.a[10]+q] = fnk_val(fnk_df_add(fnk_ld(e,q),dep));
}

//  ------------------------------------------------------ A 310 5 (theta-Robin, fnpf_theta::step)
//  The sums of the slices of the step, the columns of the launch; sv the part:
//  1  after the tendencies at t^n: a: [0] ek, [1] fk, [2] Fz, [3] eta, [4] Fifsf (double-float); out: [5] wn, [6] Ne,
//     [7] Nf, [10] nEm, [11] nFm, [12] R0, [13] Rs, [14] erk1, [15] frk1 (12 .. 15 double-float), [18] en (double-
//     float); in, out: [8] Neo, [9] Nfo (in), [16] eko, [17] fko (in, then ek, fk). svw0, svw1: the weights of
//     Adams-Bashforth 2, ca: - g dt, svw2: - g (TL - BL) dt^2, svw3: - g TL dt^2, cdt: dt
//  2  eta of the solution: a: [0] en (double-float), [1] wnew, [2] wn, [3] nEm; out: [4] (double-float);
//     svw2: TL, cdt: dt
//  3  f -> R f + T of the zones: a: [0] f (double-float, in and out), [1] R, [2] T (double-float)
//  4  N of the corrector state: a: [0] K of kfsfbc, [1] of dfsfbc, [2] wnew, [3] erk2 (double-float), [4] Ne, [5] Nf;
//     in, out: [6] nEm, [7] nFm; out: [8], [9] nEm, nFm of the pass before
//  6  Rs: a: [0] R0 (double-float), [1] nEm, [2] nFm; out: [3] (double-float); svw3: - g TL dt^2, cdt: dt
//  7  copies: a: [0] to [1], [2] to [3]
FNK_INL void fnk_th(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const int q = fnk_s(P,fnk_ci(P,g),fnk_cj(P,g));

    if(P.sv==1)
    {
        const sfr ek = F[P.a[0]+q];
        const sfr fk = F[P.a[1]+q];
        const sfr fz = F[P.a[2]+q];
        const fnk_df eta = fnk_ld(F+P.a[3],q);
        const fnk_df ff = fnk_ld(F+P.a[4],q);
        const sfr ne = ek - fz;
        const sfr nf = fk + P.g*fnk_val(eta);
        const sfr nem = P.svw0*ne + P.svw1*F[P.a[8]+q];
        const sfr nfm = P.svw0*nf + P.svw1*F[P.a[9]+q];

        fnk_df r0 = fnk_df_add(ff,fnk_df_mul(fnk_dfv(P.ca,0.0f),eta));
        r0 = fnk_df_add(r0,fnk_two_prod(P.svw2,fz));

        fnk_df rs = fnk_df_add(r0,fnk_two_prod(P.svw3,nem));
        rs = fnk_df_add(rs,fnk_two_prod(P.cdt,nfm));

        fnk_st(F+P.a[12],q,r0);
        fnk_st(F+P.a[13],q,rs);
        fnk_st(F+P.a[14],q,fnk_df_add(eta,fnk_two_prod(P.cdt,P.svw0*ek + P.svw1*F[P.a[16]+q])));
        fnk_st(F+P.a[15],q,fnk_df_add(ff,fnk_two_prod(P.cdt,P.svw0*fk + P.svw1*F[P.a[17]+q])));
        fnk_st(F+P.a[18],q,eta);

        F[P.a[5]+q] = fz;
        F[P.a[6]+q] = ne;
        F[P.a[7]+q] = nf;
        F[P.a[10]+q] = nem;
        F[P.a[11]+q] = nfm;
        F[P.a[16]+q] = ek;
        F[P.a[17]+q] = fk;
    }

    if(P.sv==2)
    {
        const sfr w = P.svw2*F[P.a[1]+q] + (1.0f-P.svw2)*F[P.a[2]+q] + F[P.a[3]+q];

        fnk_st(F+P.a[4],q,fnk_df_add(fnk_ld(F+P.a[0],q),fnk_two_prod(P.cdt,w)));
    }

    if(P.sv==3)
    fnk_st(F+P.a[0],q,fnk_df_add(fnk_df_mul(fnk_dfv(F[P.a[1]+q],0.0f),fnk_ld(F+P.a[0],q)),fnk_ld(F+P.a[2],q)));

    if(P.sv==4)
    {
        const sfr nem = F[P.a[6]+q];
        const sfr nfm = F[P.a[7]+q];

        F[P.a[8]+q] = nem;
        F[P.a[9]+q] = nfm;
        F[P.a[6]+q] = 0.5f*(F[P.a[4]+q] + F[P.a[0]+q] - F[P.a[2]+q]);
        F[P.a[7]+q] = 0.5f*(F[P.a[5]+q] + F[P.a[1]+q] + P.g*fnk_val(fnk_ld(F+P.a[3],q)));
    }

    if(P.sv==6)
    {
        fnk_df rs = fnk_df_add(fnk_ld(F+P.a[0],q),fnk_two_prod(P.svw3,F[P.a[1]+q]));

        fnk_st(F+P.a[3],q,fnk_df_add(rs,fnk_two_prod(P.cdt,F[P.a[2]+q])));
    }

    if(P.sv==7)
    {
        F[P.a[1]+q] = F[P.a[0]+q];
        F[P.a[3]+q] = F[P.a[2]+q];
    }
}

//  a / b in double-float (one correction of the quotient of the leading parts)
FNK_INL fnk_df fnk_df_div(const fnk_df a, const fnk_df b)
{
    const sfr q1 = a.h/b.h;
    const fnk_df r = fnk_df_sub(a,fnk_df_mul(fnk_dfv(q1,0.0f),b));
    const sfr q2 = fnk_val(r)/b.h;

    return fnk_quick_two_sum(q1,q2);
}

//  The Robin rows of a pass (fnpf_theta::robin_build_mg), after fnk_col of the sigma grid of the pass: the row of
//  the surface node, Fs + A dFi/dz = B with A = relR g beta dt^2 sigz and B = relR R + relT, is eliminated into the
//  top Laplace row of the column: with D = 1 + A w0 and the coupling mt of the top row to the surface node
//  (- (s2 A + sxx C) of rmg_df_cellrow), the planes 16 .. 19 of the column data get - mt (A/D) w_m, m = 1 .. 4, the
//  right-hand side takes - mt B/D (fnk_rhs, a[16]).
//  a: [0] relR, [1] relT (double-float), [2] R (double-float), [3] sigz, [4] the weights of the stencil (the free
//  surface first), [5] RMG_MC, [6] RMG_MCL, [7] RMG_ML, [8] RMG_MLL of level 0; out: [9] A/D, [10] B/D (double-float
//  slices), the planes 16 .. 19 of [5], [6]. cdt: g beta dt^2
FNK_INL void fnk_rob(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const int i = fnk_ci(P,g), j = fnk_cj(P,g);
    const int q = fnk_s(P,i,j);
    const int nz = P.knoz;
    const int k = nz-1;
    device sfr *mc = fnk_l0(P,F,B,5);
    const device sfr *ml = fnk_l0(P,F,B,7);
    const int qc = fnk_rq(P,i,j,0);
    const int sk = P.sk;

    fnk_st(F+P.a[9],q,fnk_dfv(0.0f,0.0f));
    fnk_st(F+P.a[10],q,fnk_dfv(0.0f,0.0f));

    if((fnk_wdb(P,B,q)&1)==0 || nz<2)
    return;

    fnk_df cg, cd, ce, ca, cb, ds, dA, dC;

    if(P.l0b!=0)
    {
    const device sfr *mcl = fnk_l0(P,F,B,6);
    const device sfr *mll = fnk_l0(P,F,B,8);
    cg = fnk_dfv(mc[5*sk+qc],mcl[5*sk+qc]);
    cd = fnk_dfv(mc[6*sk+qc],mcl[6*sk+qc]);
    ce = fnk_dfv(mc[7*sk+qc],mcl[7*sk+qc]);
    ca = fnk_dfv(mc[8*sk+qc],mcl[8*sk+qc]);
    cb = fnk_dfv(mc[9*sk+qc],mcl[9*sk+qc]);
    ds = fnk_dfv(ml[k],mll[k]);
    dA = fnk_dfv(ml[nz+k],mll[nz+k]);
    dC = fnk_dfv(ml[3*nz+k],mll[3*nz+k]);
    }
    else
    {
    cg = fnk_dfv(mc[5*sk+qc],0.0f);
    cd = fnk_dfv(mc[6*sk+qc],0.0f);
    ce = fnk_dfv(mc[7*sk+qc],0.0f);
    ca = fnk_dfv(mc[8*sk+qc],0.0f);
    cb = fnk_dfv(mc[9*sk+qc],0.0f);
    ds = fnk_dfv(ml[k],0.0f);
    dA = fnk_dfv(ml[nz+k],0.0f);
    dC = fnk_dfv(ml[3*nz+k],0.0f);
    }

    const fnk_df s2 = fnk_df_adds(cg,fnk_df_muls(ds,fnk_df_adds(cd,fnk_df_muls(ds,ce))));
    const fnk_df sxx = fnk_df_adds(ca,fnk_df_muls(ds,cb));
    //  s2 A + sxx C = - mt
    const fnk_df mtn = fnk_df_add(fnk_df_muls(s2,dA),fnk_df_muls(sxx,dC));

    const sfr relR = F[P.a[0]+q];
    const sfr A = relR*P.cdt*F[P.a[3]+q];
    const fnk_df D = fnk_df_add(fnk_dfv(1.0f,0.0f),fnk_two_prod(A,F[P.a[4]]));
    const fnk_df AD = fnk_df_div(fnk_dfv(A,0.0f),D);
    const fnk_df BD = fnk_df_div(fnk_df_add(fnk_df_mul(fnk_dfv(relR,0.0f),fnk_ld(F+P.a[2],q)),fnk_ld(F+P.a[1],q)),D);

    fnk_st(F+P.a[9],q,AD);
    fnk_st(F+P.a[10],q,BD);

    const fnk_df ma = fnk_df_mul(mtn,AD);

    for(int m=1; m<=4; ++m)
    {
        fnk_df v = fnk_dfv(0.0f,0.0f);

        if(m<P.npt && nz-m>=0)
        v = fnk_df_mul(ma,fnk_dfv(F[P.a[4]+m],0.0f));

        if(P.l0b!=0)
        {
        device sfr *mcl = fnk_l0(P,F,B,6);
        mc[(15+m)*sk+qc] = v.h;
        mcl[(15+m)*sk+qc] = v.l;
        }
        else
        mc[(15+m)*sk+qc] = v.h + v.l;
    }
}

//  After the solve of a pass (fnpf_theta::robin_solve_mg): Fs = B/D - (A/D) sum_m>=1 w_m Fi(N-m) and
//  w = sigz (w0 Fs + sum), and the change of the pass: the largest |Fs - Fs of the start|, |Fi - Fi before| and the
//  largest |Fs|, |Fi| of the column.
//  a: [0] Fi (level 0), [1] A/D, [2] B/D (double-float slices), [3] sigz, [4] the weights, [9] Fs of the start of the
//  pass (double-float slice, may be [5]); out: [5] Fs (double-float slice), [6] w, [7] two numbers per column: the
//  change and the size; in, out: [8] Fi of the pass before (a float per cell, layer by layer).
//  sv 1: only [8] = Fi (before pass 0); sv 2: only Fi = [8] (the start value of a repeated step)
FNK_INL void fnk_unp(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const int i = fnk_ci(P,g), j = fnk_cj(P,g);
    const int q = fnk_s(P,i,j);
    const int nz = P.knoz;
    const device sfr *X = fnk_l0(P,F,B,0);

    if(P.sv==1)
    {
        for(int k=0; k<nz; ++k)
        F[P.a[8]+k*P.ns+q] = fnk_val(fnk_ld(X,fnk_rq(P,i,j,k)));

        return;
    }

    if(P.sv==2)
    {
        device sfr *Y = fnk_l0(P,F,B,0);

        for(int k=0; k<nz; ++k)
        fnk_st(Y,fnk_rq(P,i,j,k),fnk_dfv(F[P.a[8]+k*P.ns+q],0.0f));

        return;
    }

    const fnk_df f0 = fnk_ld(F+P.a[9],q);
    fnk_df fs = f0;
    sfr w = 0.0f;

    if((fnk_wdb(P,B,q)&1)!=0 && nz>=2)
    {
        fnk_df sm = fnk_dfv(0.0f,0.0f);

        for(int m=1; m<P.npt; ++m)
        if(nz-m>=0)
        sm = fnk_df_add(sm,fnk_df_mul(fnk_dfv(F[P.a[4]+m],0.0f),fnk_ld(X,fnk_rq(P,i,j,nz-m))));

        fs = fnk_df_sub(fnk_ld(F+P.a[2],q),fnk_df_mul(fnk_ld(F+P.a[1],q),sm));
        w = F[P.a[3]+q]*fnk_val(fnk_df_add(fnk_df_mul(fnk_dfv(F[P.a[4]],0.0f),fs),sm));
    }

    sfr dm = fnk_abs(fnk_dif(fs,f0));
    sfr xm = fnk_abs(fnk_val(fs));

    for(int k=0; k<nz; ++k)
    {
        const sfr xv = fnk_val(fnk_ld(X,fnk_rq(P,i,j,k)));
        const sfr d = fnk_abs(xv - F[P.a[8]+k*P.ns+q]);

        dm = d>dm ? d : dm;
        xm = fnk_abs(xv)>xm ? fnk_abs(xv) : xm;
        F[P.a[8]+k*P.ns+q] = xv;
    }

    fnk_st(F+P.a[5],q,fs);
    F[P.a[6]+q] = w;
    F[P.a[7]+2*q] = dm;
    F[P.a[7]+2*q+1] = xm;
}

//  A 310 5, the list launches of a pass:
//  sv 1: per row i the largest surface Courant number |Fx| dt/dx + |Fy| dt/dy (fnpf_theta::step): a: [0] Fx, [1] Fy,
//  [2], [3] the tables of x and y, [4] out (one per row); cdt: dt
//  sv 2: one work item, the largest of the rows: a: [4] the rows, [5] out
//  sv 3: per row the largest change and size of a pass: a: [0] two numbers per column (fnk_unp), [4] out (two per row)
FNK_INL void fnk_adr(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    if(P.sv==1)
    {
        const sfr rx = P.cdt/F[P.a[2]+(g+3)*FNK_TW+37];
        sfr cm = 0.0f;

        for(int j=0; j<P.knoy; ++j)
        {
            const int q = fnk_s(P,g,j);

            if((fnk_wdb(P,B,q)&1)==0)
            continue;

            sfr cs = fnk_abs(F[P.a[0]+q])*rx;

            if(P.jdir==1)
            cs += fnk_abs(F[P.a[1]+q])*P.cdt/F[P.a[3]+(j+3)*FNK_TW+37];

            if(cs>cm)
            cm = cs;
        }

        F[P.a[4]+g] = cm;
    }

    if(P.sv==2)
    {
        sfr cm = 0.0f;

        for(int i=0; i<P.knox; ++i)
        if(F[P.a[4]+i]>cm)
        cm = F[P.a[4]+i];

        F[P.a[5]] = cm;
    }

    if(P.sv==3)
    {
        sfr dm = 0.0f, xm = 0.0f;

        for(int j=0; j<P.knoy; ++j)
        {
            const int q = fnk_s(P,g,j);
            const sfr d = F[P.a[0]+2*q];
            const sfr x = F[P.a[0]+2*q+1];

            if(d>dm)
            dm = d;

            if(x>xm)
            xm = x;
        }

        F[P.a[4]+2*g] = dm;
        F[P.a[4]+2*g+1] = xm;
    }
}

//  fnpf_theta::precond_adv on the device: the change of N of a corrector pass, x = nEm - nEo and nFm - nFo, through
//  (1 + dt/2 (|Fx|/dx + |Fy|/dy)) y - dt/2 (|Fx|/dx y_upwind + |Fy|/dy y_upwind) = x (first-order upwind, a wall
//  without its coupling), by Jacobi sweeps: a sweep takes the error down by at least c/(1+c), c = half the surface
//  Courant number. Nothing is done where the largest surface Courant number (a[8], fnk_adr) is not above ca, so the
//  host need not know it. Both fields together, two numbers per column in the arrays of the sweeps
//  a: [0] nEm, [1] nFm, [2] nEo, [3] nFo; [4] y of the sweep before, [5] y (out); [6] Fx, [7] Fy, [8] the Courant
//  number, [9], [10] the tables of x and y, [11] the walls; cdt: dt/2
//  sv 1: y = x into [5]; 2: a sweep; 3: nEm = nEo + y, nFm = nFo + y from [4]
FNK_INL void fnk_adv(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    if(!(F[P.a[8]]>P.ca))
    return;

    const int i = fnk_ci(P,g), j = fnk_cj(P,g);
    const int q = fnk_s(P,i,j);

    if(P.sv==3)
    {
        F[P.a[0]+q] = F[P.a[2]+q] + F[P.a[4]+2*q];
        F[P.a[1]+q] = F[P.a[3]+q] + F[P.a[4]+2*q+1];
        return;
    }

    sfr re = F[P.a[0]+q] - F[P.a[2]+q];
    sfr rf = F[P.a[1]+q] - F[P.a[3]+q];

    if(P.sv==2 && (fnk_wdb(P,B,q)&1)!=0)
    {
        const device sfr *Y = F + P.a[4];
        const int wall = int(B[P.a[11]+q]);
        const sfr ux = F[P.a[6]+q];
        const sfr ax = P.cdt*fnk_abs(ux)/F[P.a[9]+(i+3)*FNK_TW+37];
        sfr d = 1.0f + ax;

        if(ux>0.0f && (wall&1)==0)
        {
        re += ax*Y[2*(q-P.jmax)];
        rf += ax*Y[2*(q-P.jmax)+1];
        }

        if(ux<0.0f && (wall&2)==0)
        {
        re += ax*Y[2*(q+P.jmax)];
        rf += ax*Y[2*(q+P.jmax)+1];
        }

        if(P.jdir==1)
        {
        const sfr uy = F[P.a[7]+q];
        const sfr ay = P.cdt*fnk_abs(uy)/F[P.a[10]+(j+3)*FNK_TW+37];
        d += ay;

        if(uy>0.0f && (wall&4)==0)
        {
        re += ay*Y[2*(q-1)];
        rf += ay*Y[2*(q-1)+1];
        }

        if(uy<0.0f && (wall&8)==0)
        {
        re += ay*Y[2*(q+1)];
        rf += ay*Y[2*(q+1)+1];
        }
        }

        re /= d;
        rf /= d;
    }

    F[P.a[5]+2*q] = re;
    F[P.a[5]+2*q+1] = rf;
}

//  A 310 5, the zones of the step as the affine map f -> R f + T of the columns (fnpf_theta::relax_affine) from the
//  targets and the weights w = 1 - A of the zone columns (f -> f + w (target - f)): R = 1 - v, T = v target. sv 0: v = w
//  (the zones per step); 1: the strength of A 303, v = 1 - (1 - w)^s; 2: v = 1 - F(1 - w)^s with the three stages of a
//  step of RK3, F(r) = r (1/3 + 2/3 r (3/4 + r/4)) = 1 - w (11/6 - w + w^2/6) (fnpf_theta::relax_scale); s: cdt
//  list: a: [0] the targets (double-float), [1] the weights, [3] R (out), [4] T (double-float, out); I: [2] the cells
FNK_INL void fnk_zmap(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const int q = I[P.a[2]+g];
    const sfr w = F[P.a[1]+g];
    sfr v = w;

    if(P.sv>0 && w>0.0f && w<1.0f)
    {
        const sfr G = P.sv==2 ? w*(11.0f/6.0f - w + w*w/6.0f) : w;

        //  log(1 - G) and exp(x) - 1 without the loss of the small values
        const sfr l = G<0.03f ? -G*(1.0f + G*(0.5f + G*(1.0f/3.0f + G*(0.25f + G*(0.2f + G/6.0f))))) : fnk_log(1.0f - G);
        const sfr x = P.cdt*l;

        v = x>-0.1f ? -x*(1.0f + x*(0.5f + x*(1.0f/6.0f + x*(1.0f/24.0f + x*(1.0f/120.0f + x/720.0f))))) : 1.0f - fnk_exp(x);
    }

    const fnk_df t = fnk_ld(F+P.a[0],g);

    F[P.a[3]+q] = 1.0f - v;
    fnk_st(F+P.a[4],q,fnk_df_add(fnk_two_prod(v,t.h),fnk_dfv(v*t.l,0.0f)));
}

//  the time step of the cut-off mode (fnpf_timestep, rules 2 and 3): the cell of every row with the largest rate
//  sqrt(g gq(k h)/h) + pi umax/dx + pi vmax/dy; the host evaluates its formula in these cells only
//  a: [0] the largest |Us|, |Vs|, |Ws| of the rows (fnk_vrow), [1] kx^2, [2] pi/dx of the rows, [3] ky^2, [4] pi/dy of
//  the columns, [5] the table gq over log10(k h) with [6] entries, [7] umax, vmax, [8] out: j of the cell (-1: none),
//  [9] WL, [10] the first row that counts for umax, vmax; svw: the first entry of the table, its spacing
//  sv 1: one work item, umax and vmax of the rows; 2: a row
FNK_INL void fnk_rate(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    if(P.sv==1)
    {
        sfr um = 0.0f, vm = 0.0f;

        for(int i=P.a[10]; i<P.knox; ++i)
        {
            if(F[P.a[0]+3*i]>um)
            um = F[P.a[0]+3*i];

            if(F[P.a[0]+3*i+1]>vm)
            vm = F[P.a[0]+3*i+1];
        }

        F[P.a[7]] = um;
        F[P.a[7]+1] = vm;
        return;
    }

    const int nt = P.a[6];
    const device sfr *T = F + P.a[5];
    const sfr ux = F[P.a[7]]*F[P.a[2]+g];
    const sfr kx = F[P.a[1]+g];
    sfr rm = -1.0f;
    int jm = -1;

    for(int j=0; j<P.knoy; ++j)
    {
        const int q = fnk_s(P,g,j);

        if((fnk_wdb(P,B,q)&1)==0)
        continue;

        sfr h = F[P.a[9]+q];

        if(h<1.0e-10f)
        h = 1.0e-10f;

        const sfr kh = fnk_sqrt(kx + F[P.a[3]+j])*h;
        const sfr r = (fnk_log(kh)*0.43429448f - P.svw0)/P.svw1;
        sfr gq;

        if(r<=0.0f)
        gq = T[0]*fnk_exp(2.0f*2.30258509f*r*P.svw1);
        else
        if(r>=sfr(nt-1))
        gq = T[nt-1]*fnk_exp(2.30258509f*(r-sfr(nt-1))*P.svw1);
        else
        {
        const int n = int(r)<nt-2 ? int(r) : nt-2;
        const sfr d = r - sfr(n);
        gq = (1.0f-d)*T[n] + d*T[n+1];
        }

        if(gq<0.0f)
        gq = 0.0f;

        const sfr ra = fnk_sqrt(P.g*gq/h) + ux + F[P.a[7]+1]*F[P.a[4]+j];

        if(ra>rm)
        {
        rm = ra;
        jm = j;
        }
    }

    F[P.a[8]+g] = sfr(jm);
}

//  ------------------------------------------------------ breaking (A 350 1)
//  fnpf_breaking::breaking_baquet_wd and fnpf_fsfbc::damping. The flags are kept as numbers (0, 1, 2, 10, 20).

//  a double-float slice copied: a: [0] from, [1] to; the columns of the launch
FNK_INL void fnk_copyd(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const int q = fnk_s(P,fnk_ci(P,g),fnk_cj(P,g));

    F[P.a[1]+2*q] = F[P.a[0]+2*q];
    F[P.a[1]+2*q+1] = F[P.a[0]+2*q+1];
}

//  ... all its entries, the ghost cells as well: list of the n entries of a slice
FNK_INL void fnk_copya(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    F[P.a[1]+2*g] = F[P.a[0]+2*g];
    F[P.a[1]+2*g+1] = F[P.a[0]+2*g+1];
}

//  the ghost cells of a slice of numbers: list: a: [0] the slice; I: [1] pairs target, source
FNK_INL void fnk_ghosts(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    F[P.a[0]+I[P.a[1]+2*g]] = F[P.a[0]+I[P.a[1]+2*g+1]];
}

//  the criteria: a: [0] eta of the stage (double-float), [1] eta of the time level (double-float), [2] WL, [3] Ex,
//  [4] Ey of the last fsfdisc; out: [5] the steepness flag of x (10: Ex < -A 355, 20: Ex > A 355), [6] of y, [7] the
//  depth flag (2: the rise of eta over alpha dt above A 354 sqrt(9.81 WL)); a[8]: 1 the steepness, 2 the depth
//  criterion is on; ca: A 355, cdt: A 354, svb: alpha dt, g: 9.81; A 310 5: svw0: gamma, a: [9] Fifsf (double-float, with
//  its ghost cells), [10], [11] the tables of x and y
FNK_INL void fnk_brk1(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const int q = fnk_s(P,fnk_ci(P,g),fnk_cj(P,g));
    sfr bx = 0.0f, by = 0.0f, bd = 0.0f;

    if((P.a[8]&1)!=0)
    {
        const sfr ex = F[P.a[3]+q];
        const sfr ey = F[P.a[4]+q];

        if(ex<-P.ca)
        bx = 10.0f;

        if(ex>P.ca)
        bx = 20.0f;

        if(P.jdir==1 && ey<-P.ca)
        by = 10.0f;

        if(P.jdir==1 && ey>P.ca)
        by = 20.0f;
    }

    if((P.a[8]&2)!=0 && (fnk_wdb(P,B,q)&1)!=0)
    {
        const sfr et = fnk_dif(fnk_ld(F+P.a[0],q),fnk_ld(F+P.a[1],q))/P.svb;

        if(et>P.cdt*fnk_sqrt(P.g*F[P.a[2]+q]))
        bd = 2.0f;
    }

    //  A 310 5 (svw0 = gamma > 0): the travelling part of the crest above gamma times the still-water depth
    //  (fnfp_breaking_baquet_wd)
    if(P.svw0>0.0f && (P.a[8]&2)!=0 && (fnk_wdb(P,B,q)&1)!=0)
    {
        const sfr eta = fnk_val(fnk_ld(F+P.a[0],q));
        const sfr h = F[P.a[2]+q] - eta;

        if(h>0.0f && eta>P.svw0*h)
        {
        const device sfr *TX = F + P.a[10] + (fnk_ci(P,g)+3)*FNK_TW;
        const sfr u = fnk_dif(fnk_ld(F+P.a[9],q+P.jmax),fnk_ld(F+P.a[9],q-P.jmax))/(TX[36]+TX[36-FNK_TW]);
        sfr v = 0.0f;

        if(P.jdir==1)
        {
        const device sfr *TY = F + P.a[11] + (fnk_cj(P,g)+3)*FNK_TW;
        v = fnk_dif(fnk_ld(F+P.a[9],q+1),fnk_ld(F+P.a[9],q-1))/(TY[36]+TY[36-FNK_TW]);
        }

        const sfr ep = fnk_sqrt(h*(u*u+v*v)/P.g);

        if(0.5f*(eta + (ep<eta ? ep : eta))>P.svw0*h)
        bd = 2.0f;
        }
    }

    F[P.a[5]+q] = bx;
    F[P.a[6]+q] = by;
    F[P.a[7]+q] = bd;
}

//  the flag of the cell from the flags around it: a: [0] the steepness flag of x, [1] of y, [2] the depth flag (with
//  their ghost cells), [3] breaking (in, out); a[8]: 1 the steepness, 2 the depth criterion is on, 4 the first call
//  of the step (the flag starts from 0)
FNK_INL void fnk_brk2(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const int q = fnk_s(P,fnk_ci(P,g),fnk_cj(P,g));
    const int sx = P.jmax;
    const device sfr *bx = F + P.a[0];
    const device sfr *by = F + P.a[1];
    const device sfr *bd = F + P.a[2];

    sfr b = (P.a[8]&4)!=0 ? 0.0f : F[P.a[3]+q];

    if((P.a[8]&1)!=0)
    {
        if(bx[q]==10.0f || bx[q-sx]==10.0f || bx[q+sx]==10.0f || bx[q+2*sx]==10.0f)
        b = 1.0f;

        if(bx[q]==20.0f || bx[q-sx]==20.0f || bx[q-2*sx]==20.0f || bx[q+sx]==20.0f)
        b = 1.0f;

        if(by[q]==10.0f || by[q-1]==10.0f || by[q+1]==10.0f || by[q+2]==10.0f)
        b = 1.0f;

        if(by[q]==20.0f || by[q-1]==20.0f || by[q-2]==20.0f || by[q+1]==20.0f)
        b = 1.0f;
    }

    if((P.a[8]&2)!=0)
    {
        if(bd[q]==2.0f || bd[q-sx]==2.0f || bd[q-2*sx]==2.0f || bd[q+sx]==2.0f || bd[q+2*sx]==2.0f)
        b = 2.0f;

        if(P.jdir==1)
        if(bd[q]==2.0f || bd[q-1]==2.0f || bd[q-2]==2.0f || bd[q+1]==2.0f || bd[q+2]==2.0f)
        b = 2.0f;
    }

    F[P.a[3]+q] = b;
}

//  breaking of a cell next to (i,j) for the viscosity: the ghost cells hold the flags of the call before (the
//  exchange at the start of breaking_baquet_wd), which are 0 in the first call of a step (zg)
FNK_INL sfr fnk_bk(const fnk_par P, const device sfr *F, int i, int j, int zg)
{
    if(zg!=0 && (i<0 || i>=P.knox || j<0 || j>=P.knoy))
    return 0.0f;

    return F[P.a[0]+fnk_s(P,i,j)];
}

//  1 if breaking >= 2 at the cell (i,j) and it is wet (the coastline), the ghost cells of a side as the cell at the
//  side (the exchange in zone_viscosity), the corners 0
FNK_INL int fnk_bz(const fnk_par P, const device sfr *F, const device fnk_u8 *B, int i, int j)
{
    const int oi = (i<0 || i>=P.knox) ? 1 : 0;
    const int oj = (j<0 || j>=P.knoy) ? 1 : 0;

    if(oi+oj==2)
    return 0;

    const int ic = i<0 ? 0 : (i>=P.knox ? P.knox-1 : i);
    const int jc = j<0 ? 0 : (j>=P.knoy ? P.knoy-1 : j);

    return (F[P.a[0]+fnk_s(P,ic,jc)]>=2.0f && (fnk_wdb(P,B,fnk_s(P,ic,jc))&1)!=0) ? 1 : 0;
}

//  the breaking viscosity: a: [0] breaking, [1] vb (out), [2] WL, [3] the table of x, [4] of y; a[8]: 1 the first
//  call of the step, 2 the zone viscosity (A 352 5), 4 the thin film of A 337 2, 3; a[5] the least vb of the coastline
//  (A 358 1; -1: none); ca: A 365, cdt: the wetting criterion, g: |W 22|, svb: pi, svw0: A 346
FNK_INL void fnk_vb(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const int i = fnk_ci(P,g), j = fnk_cj(P,g);
    const int q = fnk_s(P,i,j);
    const int zg = P.a[8]&1;
    const sfr b0 = F[P.a[0]+q];
    sfr vb = 0.0f;

    if(P.jdir==0)
    {
        const sfr bm = fnk_bk(P,F,i-1,j,zg), bp = fnk_bk(P,F,i+1,j,zg);

        if(b0>0.0f || bm>0.0f || bp>0.0f)
        vb = P.ca;

        if(b0==0.0f && (bm>0.0f || bp>0.0f || fnk_bk(P,F,i-2,j,zg)>0.0f || fnk_bk(P,F,i+2,j,zg)>0.0f))
        vb = 0.5f*P.ca;
    }
    else
    {
        if(b0>0.0f || fnk_bk(P,F,i-1,j,zg)>0.0f || fnk_bk(P,F,i+1,j,zg)>0.0f || fnk_bk(P,F,i,j-1,zg)>0.0f
           || fnk_bk(P,F,i,j+1,zg)>0.0f)
        vb = P.ca;

        if(b0==0.0f && (fnk_bk(P,F,i-1,j-1,zg)>0.0f || fnk_bk(P,F,i-1,j+1,zg)>0.0f || fnk_bk(P,F,i+1,j-1,zg)>0.0f
           || fnk_bk(P,F,i+1,j+1,zg)>0.0f || fnk_bk(P,F,i-2,j,zg)>0.0f || fnk_bk(P,F,i+2,j,zg)>0.0f
           || fnk_bk(P,F,i,j-2,zg)>0.0f || fnk_bk(P,F,i,j+2,zg)>0.0f))
        vb = 0.5f*P.ca;
    }

    // coast_viscosity (A 358 1)
    if(P.a[5]>=0 && (fnk_wdb(P,B,q)&1)!=0)
    {
        const sfr vc = F[P.a[5]+q];

        if(vc>vb)
        vb = vc;

        if((P.a[8]&4)!=0 && F[P.a[2]+q]<10.0f*P.cdt && P.svw0>vb)
        vb = P.svw0;
    }

    // zone_viscosity: dx c / 2 of the 2 dx wave where the depth criterion holds within two cells
    if((P.a[8]&2)!=0)
    {
        int hit = 0;

        for(int qi=-2; qi<=2; ++qi)
        for(int qj=-2*P.jdir; qj<=2*P.jdir; ++qj)
        if(fnk_bz(P,F,B,i+qi,j+qj)==1)
        hit = 1;

        if(hit==1 && (fnk_wdb(P,B,q)&1)!=0)
        {
            sfr wl = F[P.a[2]+q];

            if(wl<P.cdt)
            wl = P.cdt;

            sfr dx = F[P.a[3]+(i+3)*FNK_TW+37];
            const sfr dy = F[P.a[4]+(j+3)*FNK_TW+37];

            if(P.jdir==1 && dy<dx)
            dx = dy;

            const sfr k = P.svb/dx;
            const sfr e2 = fnk_exp(-2.0f*k*wl);
            const sfr th = (1.0f - e2)/(1.0f + e2);
            const sfr zv = dx*fnk_sqrt(P.g*th/k)*0.5f;

            if(zv>vb)
            vb = zv;
        }
    }

    F[P.a[1]+q] = vb;
}

//  per row i of the grid: the largest vb and the number of breaking cells; list of the knox rows: a: [0] breaking,
//  [1] vb, [2] out (2 per row)
FNK_INL void fnk_brow(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    sfr vm = 0.0f, nb = 0.0f;

    for(int j=0; j<P.knoy; ++j)
    {
        const int q = fnk_s(P,g,j);
        const sfr v = fnk_abs(F[P.a[1]+q]);

        if(v>vm)
        vm = v;

        if(F[P.a[0]+q]>0.0f)
        nb += 1.0f;
    }

    F[P.a[2]+2*g] = vm;
    F[P.a[2]+2*g+1] = nb;
}

//  the free-surface value of a psi solve: Kf - Fz Ke + V . (Us, Vs, Ws), V = uc + w x r the velocity of the body at the
//  free-surface node, r from its centre: a: [0] out (double-float slice), [1] Ke, [2] Kf, [3] Fz, [4] eta (double-float),
//  [5] .. [7] Us, Vs, Ws, [8] V (double-float: three numbers, the parts of x, y, z; -1: without V), its entries 0 uc_y,
//  1 w_x, 2 w_y, 3 wd - c_z, then per row i w_z r_x, uc_z - w_y r_x, then per j uc_x - w_z r_y, w_x r_y.
//  a[1] < 0: the value 0
FNK_INL void fnk_psid(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const int i = fnk_ci(P,g), j = fnk_cj(P,g);
    const int q = fnk_s(P,i,j);

    if(P.a[1]<0)
    {
    fnk_st(F+P.a[0],q,fnk_dfv(0.0f,0.0f));
    return;
    }

    fnk_df d = fnk_df_add(fnk_dfv(F[P.a[2]+q],0.0f),fnk_two_prod(-F[P.a[3]+q],F[P.a[1]+q]));

    if(P.a[8]>=0)
    {
    const device sfr *t = F + P.a[8];
    const int ti = 4 + 2*i, tj = 4 + 2*P.knox + 2*j;

    const fnk_df rz = fnk_df_add(fnk_ld(F+P.a[4],q),fnk_ld(t,3));
    const fnk_df vx = fnk_df_add(fnk_ld(t,tj),fnk_df_mul(fnk_ld(t,2),rz));
    const fnk_df wr = fnk_df_mul(fnk_ld(t,1),rz);
    const fnk_df vy = fnk_df_sub(fnk_df_add(fnk_ld(t,0),fnk_ld(t,ti)),wr);
    const fnk_df vz = fnk_df_add(fnk_ld(t,ti+1),fnk_ld(t,tj+1));

    d = fnk_df_add(d,fnk_df_mul(vx,fnk_dfv(F[P.a[5]+q],0.0f)));
    d = fnk_df_add(d,fnk_df_mul(vy,fnk_dfv(F[P.a[6]+q],0.0f)));
    d = fnk_df_add(d,fnk_df_mul(vz,fnk_dfv(F[P.a[7]+q],0.0f)));
    }

    fnk_st(F+P.a[0],q,d);
}

//  per row i of the grid the largest |Us|, |Vs|, |Ws| (for the time step, fnpf_timestep): list of the knox rows:
//  a: [0] Us, [1] Vs, [2] Ws, [3] out (3 per row)
FNK_INL void fnk_vrow(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    sfr um = 0.0f, vm = 0.0f, wm = 0.0f;

    for(int j=0; j<P.knoy; ++j)
    {
        const int q = fnk_s(P,g,j);
        const sfr u = fnk_abs(F[P.a[0]+q]);
        const sfr v = fnk_abs(F[P.a[1]+q]);
        const sfr w = fnk_abs(F[P.a[2]+q]);

        if(u>um)
        um = u;

        if(v>vm)
        vm = v;

        if(w>wm)
        wm = w;
    }

    F[P.a[3]+3*g] = um;
    F[P.a[3]+3*g+1] = vm;
    F[P.a[3]+3*g+2] = wm;
}

//  A 343 2 in double-float: the number of cells of row g whose flag the flag update of the step can change
//  (fnpf_fsfbc_wd::wd_flag_update), a superset with the tolerance k[6]: of the cells that may wet and dry a dry one with
//  a wet neighbour in the domain higher by the margin k[5] whose water is above A 344 + k[5], or with a wet neighbour in
//  the ghost cells; a wet one with WL at most A 344, or without wet face neighbours with WL at most A 344 + 2 k[5].
//  a: [0] eta of the stage (double-float), [1] the still water depth, [2] its low part, [3] the bytes of FB_WD2,
//  [4] out: the number per row; P.wd the bytes of the cells (1 wet, 128 wet and in the domain), P.wk the constants
FNK_INL void fnk_wdc(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const device sfr *k = F + P.wk;
    const fnk_df cr = fnk_dfv(k[0],k[1]);
    const sfr mg = k[5], tl = k[6];
    const int di[4] = {-1,1,0,0}, dj[4] = {0,0,-1,1};
    const int nd = P.jdir!=0 ? 4 : 2;
    int n = 0;

    for(int j=0; j<P.knoy; ++j)
    {
        const int q = fnk_s(P,g,j);

        if((B[P.a[3]+q]&1)==0)
        continue;

        const int b = int(B[P.wd+q]);
        const fnk_df et = fnk_ld(F+P.a[0],q);
        const sfr wl = fnk_dif(fnk_df_add(et,fnk_dfv(F[P.a[1]+q],F[P.a[2]+q])),cr);

        if((b&1)==0)
        {
            int c = 0;

            for(int m=0; m<nd; ++m)
            {
                const int ii = g+di[m], jj = j+dj[m];
                const int qn = fnk_s(P,ii,jj);

                if((B[P.wd+qn]&128)==0)
                continue;

                if(ii<0 || ii>=P.knox || jj<0 || jj>=P.knoy)
                {
                c = 1;
                break;
                }

                const fnk_df en = fnk_ld(F+P.a[0],qn);
                const sfr wn = fnk_dif(fnk_df_add(en,fnk_dfv(F[P.a[1]+qn],F[P.a[2]+qn])),cr);

                if(fnk_dif(en,et)>mg-tl && wn>mg-tl)
                {
                c = 1;
                break;
                }
            }

            n += c;
        }
        else
        {
            int nw = 0;

            for(int m=0; m<nd; ++m)
            if((B[P.wd+fnk_s(P,g+di[m],j+dj[m])]&128)!=0)
            ++nw;

            if(wl<=tl || (nw==0 && wl<=2.0f*mg+tl))
            ++n;
        }
    }

    F[P.a[4]+g] = sfr(n);
}

//  one Jacobi sweep of the implicit damping (fnpf_fsfbc::damping: f/(alpha dt) - div(visc grad f) = f0/(alpha dt),
//  visc = ca vb of the cell): a: [0] f0, [1] f of the sweep before (both double-float, the ghost cells those of f0),
//  [2] f (out), [3] vb, [4] the table of x, [5] of y; cdt: alpha dt, ca: 1 or A 366. The residual is formed from
//  differences of the state, so the sweeps converge to the double-float solution; a cell without viscosity keeps f0
FNK_INL void fnk_damp(const fnk_par P, int g, device sfr *F, device fnk_u8 *B, device int *I)
{
    const int i = fnk_ci(P,g), j = fnk_cj(P,g);
    const int q = fnk_s(P,i,j);
    const device sfr *x = F + P.a[1];
    const device sfr *TX = F + P.a[4] + (i+3)*FNK_TW;
    const device sfr *TY = F + P.a[5] + (j+3)*FNK_TW;
    const sfr visc = P.ca*F[P.a[3]+q];
    const fnk_df xc = fnk_ld(x,q);

    const sfr as = visc/(TX[36-FNK_TW]*TX[37]);
    const sfr an = visc/(TX[36]*TX[37]);
    const sfr ae = P.ydir*visc/(TY[36-FNK_TW]*TY[37]);
    const sfr aw = P.ydir*visc/(TY[36]*TY[37]);

    //  the coastline, fnpf_fsfbc_wd::damping: a dry cell becomes 0 (A 343 1) or keeps its value (a[8] 1: A 343 2);
    //  a wall takes no coupling (the zero gradient of the new value), a dry neighbour the old value of the cell
    if(P.wd>=0)
    {
        if((B[P.wd+q]&1)==0)
        {
        fnk_st(F+P.a[2],q,P.a[8]==1 ? fnk_ld(F+P.a[0],q) : fnk_dfv(0.0f,0.0f));
        return;
        }

        const fnk_df f0 = fnk_ld(F+P.a[0],q);
        const int sx = P.jmax;
        const sfr A[4] = {as,an,ae,aw};
        const int o[4] = {-sx,sx,-1,1};
        const bool in[4] = {i>0, i<P.knox-1, j>0, j<P.knoy-1};
        sfr r = 0.0f, d = 0.0f;

        for(int m=0; m<(P.jdir==1 ? 4 : 2); ++m)
        if(in[m])
        {
            d += A[m];

            if((B[P.wd+q+o[m]]&1)!=0)
            r += A[m]*fnk_dif(fnk_ld(x,q+o[m]),xc);
            else
            r += A[m]*fnk_dif(f0,xc);
        }

        r = fnk_dif(f0,xc) + P.cdt*r;

        fnk_st(F+P.a[2],q,fnk_df_add(xc,fnk_dfv(r/(1.0f + P.cdt*d),0.0f)));
        return;
    }

    sfr r = as*fnk_dif(fnk_ld(x,q-P.jmax),xc) + an*fnk_dif(fnk_ld(x,q+P.jmax),xc);

    if(P.jdir==1)
    r += ae*fnk_dif(fnk_ld(x,q-1),xc) + aw*fnk_dif(fnk_ld(x,q+1),xc);

    r = fnk_dif(fnk_ld(F+P.a[0],q),xc) + P.cdt*r;

    fnk_st(F+P.a[2],q,fnk_df_add(xc,fnk_dfv(r/(1.0f + P.cdt*(as + an + ae + aw)),0.0f)));
}

)

#undef device

//  the kernels: name, kind of launch (2: columns, 1: a list)
#define FNK_KERNELS(X) \
    X(tend,2) X(rk,2) X(relax,1) X(ghostd,1) X(disc,2) X(col,2) X(bedg,2) X(rhs,2) X(sv,2) X(fz,2) X(vels,2) X(wave,1) \
    X(copyd,2) X(copya,1) X(ghosts,1) X(brk1,2) X(brk2,2) X(vb,2) X(brow,1) X(damp,2) X(vrow,1) X(wdc,1) \
    X(cmul,2) X(wd1,2) X(wd2,2) X(dryx,1) X(psid,2) X(bsum,1) X(th,2) X(rob,2) X(unp,2) \
    X(adr,1) X(adv,2) X(zmap,1) X(rate,1)

enum fnk_kernel {
#define FNK_ENUM(name,kind) FNK_##name,
FNK_KERNELS(FNK_ENUM)
#undef FNK_ENUM
FNK_N};

//  the parameters of a launch, in double; a backend converts them to its precision
struct fnk_host_par
{
    int imin=0, jmin=0, jmax=0, ns=0, knox=0, knoy=0, knoz=0, jdir=0;
    int i0=0, j0=0, ni=0, nj=0, n=0, hh=0, si=0, sk=0, l0b=0, npt=0, sv=0, wt=0, icl=5, l0o=0, wd=-1, wk=-1, cr=-1;
    double g=9.81, ydir=1.0, psi=1.0e-6, eps=0.0, ca=0.0, cdt=0.0, svb=0.0, n61=500.0, wtiny=1.0e-20, wmin=1.0e-5, c95=0.95;
    double svw[4]={0.0,0.0,0.0,0.0}, svc=0.0;
    int a[32]={0};
};

template<class PAR,class REAL> void fnk_par_from(PAR &Q,const fnk_host_par &H)
{
    Q.imin=H.imin; Q.jmin=H.jmin; Q.jmax=H.jmax; Q.ns=H.ns; Q.knox=H.knox; Q.knoy=H.knoy; Q.knoz=H.knoz; Q.jdir=H.jdir;
    Q.i0=H.i0; Q.j0=H.j0; Q.ni=H.ni; Q.nj=H.nj; Q.n=H.n; Q.hh=H.hh; Q.si=H.si; Q.sk=H.sk; Q.l0b=H.l0b;
    Q.npt=H.npt; Q.sv=H.sv; Q.wt=H.wt; Q.icl=H.icl; Q.l0o=H.l0o; Q.wd=H.wd; Q.wk=H.wk; Q.cr=H.cr;
    Q.g=REAL(H.g); Q.ydir=REAL(H.ydir); Q.psi=REAL(H.psi); Q.eps=REAL(H.eps); Q.ca=REAL(H.ca); Q.cdt=REAL(H.cdt);
    Q.svb=REAL(H.svb); Q.n61=REAL(H.n61); Q.wtiny=REAL(H.wtiny); Q.wmin=REAL(H.wmin); Q.c95=REAL(H.c95); Q.pad1=REAL(0.0);
    Q.svw0=REAL(H.svw[0]); Q.svw1=REAL(H.svw[1]); Q.svw2=REAL(H.svw[2]); Q.svw3=REAL(H.svw[3]);
    Q.svch=REAL(H.svc); Q.svcl=REAL(H.svc-double(Q.svch));
    for(int m=0;m<32;++m) Q.a[m]=H.a[m];
}

//  the work items of a launch
inline long fnk_items(int kernel,const fnk_host_par &H)
{
    if(kernel==FNK_relax || kernel==FNK_ghostd || kernel==FNK_wave || kernel==FNK_copya || kernel==FNK_ghosts || kernel==FNK_brow || kernel==FNK_vrow || kernel==FNK_wdc || kernel==FNK_dryx || kernel==FNK_bsum || kernel==FNK_adr || kernel==FNK_zmap || kernel==FNK_rate)
    return H.n;

    return long(H.ni)*H.nj;
}

//  The kernels in loops on the CPU (the reference device), in both precisions: work items g0 .. g1-1
#define FNK_HOST_LOOPS                                                                                        \
inline void fnk_run(int kernel,const fnk_par &P,sfr *F,fnk_u8 *B,int *I,long g0,long g1)                    \
{                                                                                                             \
    switch(kernel)                                                                                            \
    {                                                                                                         \
    case FNK_tend:   for(long g=g0;g<g1;++g) fnk_tend(P,int(g),F,B,I); break;                                 \
    case FNK_rk:     for(long g=g0;g<g1;++g) fnk_rk(P,int(g),F,B,I); break;                                   \
    case FNK_relax:  for(long g=g0;g<g1;++g) fnk_relax(P,int(g),F,B,I); break;                                \
    case FNK_wave:   for(long g=g0;g<g1;++g) fnk_wave(P,int(g),F,B,I); break;                                 \
    case FNK_ghostd: for(long g=g0;g<g1;++g) fnk_ghostd(P,int(g),F,B,I); break;                               \
    case FNK_disc:   for(long g=g0;g<g1;++g) fnk_disc(P,int(g),F,B,I); break;                                 \
    case FNK_col:    for(long g=g0;g<g1;++g) fnk_col(P,int(g),F,B,I); break;                                  \
    case FNK_bedg:   for(long g=g0;g<g1;++g) fnk_bedg(P,int(g),F,B,I); break;                                 \
    case FNK_rhs:    for(long g=g0;g<g1;++g) fnk_rhs(P,int(g),F,B,I); break;                                  \
    case FNK_sv:     for(long g=g0;g<g1;++g) fnk_sv(P,int(g),F,B,I); break;                                   \
    case FNK_bsum:   for(long g=g0;g<g1;++g) fnk_bsum(P,int(g),F,B,I); break;                                 \
    case FNK_fz:     for(long g=g0;g<g1;++g) fnk_fz(P,int(g),F,B,I); break;                                   \
    case FNK_vels:   for(long g=g0;g<g1;++g) fnk_vels(P,int(g),F,B,I); break;                                 \
    case FNK_copyd:   for(long g=g0;g<g1;++g) fnk_copyd(P,int(g),F,B,I); break; \
    case FNK_copya:   for(long g=g0;g<g1;++g) fnk_copya(P,int(g),F,B,I); break; \
    case FNK_ghosts:  for(long g=g0;g<g1;++g) fnk_ghosts(P,int(g),F,B,I); break; \
    case FNK_brk1:    for(long g=g0;g<g1;++g) fnk_brk1(P,int(g),F,B,I); break; \
    case FNK_brk2:    for(long g=g0;g<g1;++g) fnk_brk2(P,int(g),F,B,I); break; \
    case FNK_vb:      for(long g=g0;g<g1;++g) fnk_vb(P,int(g),F,B,I); break; \
    case FNK_brow:    for(long g=g0;g<g1;++g) fnk_brow(P,int(g),F,B,I); break; \
    case FNK_damp:    for(long g=g0;g<g1;++g) fnk_damp(P,int(g),F,B,I); break; \
    case FNK_vrow:    for(long g=g0;g<g1;++g) fnk_vrow(P,int(g),F,B,I); break; \
    case FNK_wdc:     for(long g=g0;g<g1;++g) fnk_wdc(P,int(g),F,B,I); break; \
    case FNK_cmul:    for(long g=g0;g<g1;++g) fnk_cmul(P,int(g),F,B,I); break; \
    case FNK_wd1:     for(long g=g0;g<g1;++g) fnk_wd1(P,int(g),F,B,I); break; \
    case FNK_wd2:     for(long g=g0;g<g1;++g) fnk_wd2(P,int(g),F,B,I); break; \
    case FNK_dryx:    for(long g=g0;g<g1;++g) fnk_dryx(P,int(g),F,B,I); break; \
    case FNK_psid:    for(long g=g0;g<g1;++g) fnk_psid(P,int(g),F,B,I); break; \
    case FNK_th:      for(long g=g0;g<g1;++g) fnk_th(P,int(g),F,B,I); break; \
    case FNK_rob:     for(long g=g0;g<g1;++g) fnk_rob(P,int(g),F,B,I); break; \
    case FNK_unp:     for(long g=g0;g<g1;++g) fnk_unp(P,int(g),F,B,I); break; \
    case FNK_adr:     for(long g=g0;g<g1;++g) fnk_adr(P,int(g),F,B,I); break; \
    case FNK_zmap:     for(long g=g0;g<g1;++g) fnk_zmap(P,int(g),F,B,I); break; \
    case FNK_rate:     for(long g=g0;g<g1;++g) fnk_rate(P,int(g),F,B,I); break; \
    case FNK_adv:     for(long g=g0;g<g1;++g) fnk_adv(P,int(g),F,B,I); break; \
    default: break;                                                                                           \
    }                                                                                                         \
}

namespace fnk32 { FNK_HOST_LOOPS }
namespace fnk64 { FNK_HOST_LOOPS }

#endif
