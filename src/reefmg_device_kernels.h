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

#ifndef REEFMG_DEVICE_KERNELS_H_
#define REEFMG_DEVICE_KERNELS_H_

#include <cmath>

//  The kernels of the REEFMG device path (N 16), written once and compiled
//  twice:
//
//    - as C++ in namespace rmg_kern, for the reference device (N 16 3, 4)
//      that runs them in plain loops on the CPU, and
//    - as Metal Shading Language (MSL) for the Apple GPU (N 16 1, 2): the same
//      text, stringified into rmg_kernel_source and compiled at run time by
//      the Metal framework (reefmg_device_metal.cpp adds the entry points).
//      No offline Metal compiler is needed.
//
//  The text must stay inside the common subset of C++ and MSL: int,
//  unsigned, float, structs of int, no long, no double (Apple GPUs have no
//  fp64), no library calls, no preprocessor directives, no string literals.
//  Pointers to level arrays carry the MSL address space 'device'; in C++ the
//  word is defined away while the text is expanded (and 'constant', the
//  address space of the tail's parameters, becomes const).  The stringified
//  copy is taken by the # operator, before expansion, so the MSL keeps them.
//  Four names are defined outside the text, for C++ below and for MSL in
//  reefmg_device_metal.cpp: rmg_h (half precision storage: half in MSL, its
//  16 bits in C++), rmg_hf (rmg_h to float), rmg_toh (float to rmg_h, round
//  to nearest even) and rmg_barrier (a threadgroup barrier; nothing in C++,
//  where one work item does all the work of the group).
//
//  Device layout (not reefmg_core's): k SLOWEST, one halo cell in x and y,
//  none in z, and every row (i,k) split by the red-black colour (i+j)&1:
//
//      q = k*sk + (i+1)*si + c*hh + (j+1)/2,   c = (i+j)&1,
//      hh = (ny+3)/2 entries per colour,  si = 2*hh,  sk = (nx+2)*si.
//
//  A half-sweep of one colour then reads and writes one contiguous half of
//  every row - its own coefficients only - and its j-neighbours are the
//  contiguous other half: no cache line is loaded for the colour that is
//  not being smoothed.  The halo positions j = -1 and j = ny exist in both
//  layouts.  Work items run on a grid in memory order (the place in a half,
//  then colour and row, then the layer), see rmg_cell; a level holds fewer
//  than 2^31 entries.  rmg_q is also what reefmg_core uses to write the fine
//  level.
//
//  One work item each:
//    rmg_smooth    one column of one colour: red-black (zebra) line
//                  Gauss-Seidel with the stored column factorisation, in
//                  place; columns without an active cell are skipped; the
//                  first half-sweep of a cycle from u = 0 without reading u
//    rmg_smooth_h  the same with the coefficients in half precision (N 21,
//                  the default): every coupling divided by the pivot of the
//                  column's LU factorisation, dimensionless, so 16 bits hold
//                  it to 5e-4 without a range problem
//    rmg_restrict_residual
//                  one interior coarse cell: f = mean of the fine residuals
//                  f - A u of its children, computed in place, u = 0
//    rmg_prolong   one interior fine cell: u += P u_coarse, masked by act
//    rmg_coarsen   one interior coarse cell: the coarse operator from the
//                  fine one (reefmg_core::coarsen_t) and its activity
//    rmg_factor    one column: the LU factors of its tridiagonal matrix
//                  (reefmg_core::factor_lines_t)
//    rmg_factor_h  the same, and the scaled couplings of rmg_smooth_h
//    rmg_wrap      one halo cell of a periodic direction
//    rmg_zero      one entry of an array
//    rmg_apply     one cell: y = A u or f - A u (the Krylov solve, N 16 2, 4)
//    rmg_smooth_mf, rmg_restrict_residual_mf, rmg_apply_mf
//                  the same on level 0 with N 27: a regular FNPF column takes
//                  its couplings from its column data (no stored rows read)
//    rmg_axpy3     one entry: w = c0 w + c1 a + c2 b
//    rmg_dot2      one partial sum each of two dot products
//    rmg_axpy3_dot rmg_axpy3 on the entries of one partial sum, and the
//                  partial sums of (w,w) and (w,h)
//    rmg_df_resid, rmg_df_apply, rmg_df_supd, rmg_df_xr, rmg_df_p
//                  the outer BiCGStab on the device in double-float (N 28):
//                  the entries (resid, apply: the columns) of one partial sum
//                  each, see the block below
//
//  And one threadgroup:
//    rmg_tail_run  the whole V-cycle of the small coarse levels at the bottom
//                  of the hierarchy - smoothing, residual-restriction,
//                  prolongation, the coarsest level - with barriers instead
//                  of one dispatch per step (reefmg_device::cycle)

//  C++ side of the four names (and rmg_fma, a*b+c rounded once, for the
//  double-float arithmetic of N 28)
namespace rmg_kern
{
    inline float rmg_fma(float a, float b, float c){return std::fma(a,b,c);}

    typedef unsigned short rmg_h;

    inline float rmg_hf(rmg_h h)
    {
        union {unsigned u; float f;} o, magic;
        magic.u = 113u << 23;
        const unsigned shifted_exp = 0x7c00u << 13;
        o.u = (unsigned)(h & 0x7fffu) << 13;
        const unsigned e = shifted_exp & o.u;
        o.u += (127u - 15u) << 23;
        if(e == shifted_exp)            // inf, nan
        o.u += (128u - 16u) << 23;
        else if(e == 0)                 // zero, subnormal
        {
            o.u += 1u << 23;
            o.f -= magic.f;
        }
        o.u |= (unsigned)(h & 0x8000u) << 16;
        return o.f;
    }

    //  round to nearest even, as the GPU converts
    inline rmg_h rmg_toh(float x)
    {
        union {unsigned u; float f;} v, inf32, max16, dmagic;
        inf32.u = 255u << 23;
        max16.u = (127u + 16u) << 23;
        dmagic.u = ((127u - 15u) + (23u - 10u) + 1u) << 23;
        v.f = x;
        const unsigned sign = v.u & 0x80000000u;
        v.u ^= sign;
        unsigned o;
        if(v.u >= max16.u)
        o = (v.u > inf32.u) ? 0x7e00u : 0x7c00u;
        else if(v.u < (113u << 23))     // subnormal half
        {
            v.f += dmagic.f;
            o = v.u - dmagic.u;
        }
        else
        {
            const unsigned odd = (v.u >> 13) & 1u;
            v.u += ((unsigned)(15 - 127) << 23) + 0xfffu;
            v.u += odd;
            o = v.u >> 13;
        }
        return (rmg_h)(o | (sign >> 16));
    }

    inline void rmg_barrier(){}
    inline void rmg_tbarrier(){}

    inline float rmg_sqrt(float x){return std::sqrt(x);}
}

#define RMG_DEVICE_SOURCE(...)                                               \
    static const char *const rmg_kernel_source = #__VA_ARGS__;               \
    namespace rmg_kern { __VA_ARGS__ }

#define device
#define constant const
#define threadgroup

RMG_DEVICE_SOURCE(

//  one level
struct rmg_lp
{
    int nx, ny, nz;
    int hh, si, sk;
    int perx, pery;
    int h16;          // the smoother's coefficients in half precision
};

//  a fine level and the next coarser one
struct rmg_tp
{
    int fnx, fny, nz, fhh, fsi, fsk;
    int cnx, cny, chh, csi, csk;
    int rx, ry;
    int perx, pery;
    int pc;           // rmg_prolong: only the cells of this colour (-1: every cell), see reefmg_device::cycle
    int rc;           // rmg_resid_at_mf: no residual in the regular columns of this colour (-1: every cell)
    int sd;           // rmg_coarsen: the sides with a fixed value beyond the domain (1 x-, 2 x+, 4 y-, 8 y+)
    float wx, wy;     // rmg_restrict_residual: the share of the first child in the last coarse cell of x and y (0.5: equal)
    int ed;           // rmg_coarsen: 1 a coupling to an inactive cell is one to the value 0 there (the patches of a refined
                      // grid, reefmg_composite), 0 as any other
};

inline int rmg_q(int i, int j, int k, int hh, int si, int sk)
{
    return k*sk + (i+1)*si + ((i+j)&1)*hh + ((j+1)>>1);
}

//  Work items run on a grid (m, r, k): m the place in a colour half of a row
//  (0 .. hh-1), r = 2*i + c the row i and colour c (0 .. 2*nx-1), k the
//  layer - memory order, and no integer division.  rmg_cell gives the cell;
//  ok is false for the halo positions of a row, which have no work.
struct rmg_ijk
{
    int i, j, k, c, b;   // b = (j+1)&1: the parity of the place in the row
    bool ok;
};

inline rmg_ijk rmg_cell(int m, int r, int k, int ny)
{
    rmg_ijk x;
    x.i = r >> 1;
    x.c = r & 1;
    x.k = k;
    x.b = (x.c + x.i + 1) & 1;
    x.j = 2*m + x.b - 1;
    x.ok = (x.j>=0 && x.j<ny);
    return x;
}

//  r = f - A u at cell (i,j,k) of colour c: the j-neighbours are the other
//  colour half of the row, at places m+b (j+1) and m+b-1 (j-1); the
//  i-neighbours are the other half of the neighbouring rows, same place
inline float rmg_resid_at(const rmg_lp P, const rmg_ijk x,
                          const device float *f, const device float *u,
                          const device float *cp, const device float *cn,
                          const device float *cs, const device float *cw,
                          const device float *ce, const device float *ct,
                          const device float *cb)
{
    const int q = rmg_q(x.i,x.j,x.k,P.hh,P.si,P.sk);
    const int o = (1-2*x.c)*P.hh;
    float y = cp[q]*u[q] + cn[q]*u[q+P.si+o] + cs[q]*u[q-P.si+o]
                         + cw[q]*u[q+o+x.b] + ce[q]*u[q+o+x.b-1];
    if(x.k<P.nz-1)
    y += ct[q]*u[q+P.sk];
    if(x.k>0)
    y += cb[q]*u[q-P.sk];
    return f[q] - y;
}

//  Red-black line Gauss-Seidel, the column (i, place m) of one colour.
//  zero: the first half-sweep from u = 0 - the other colour is taken as zero
//  and set to zero (place m of the other half, every layer), which replaces
//  zeroing u before the cycle.
inline void rmg_smooth(const rmg_lp P, int colour, int m, int i, int zero,
                       const device float *f, device float *u,
                       const device float *cn, const device float *cs,
                       const device float *cw, const device float *ce,
                       const device float *cb, const device float *ctc,
                       const device float *cti, const device unsigned char *act)
{
    if(i>=P.nx || m>=P.hh)
    return;
    const int b = (colour+i+1)&1;
    const int j = 2*m + b - 1;

    const int si = P.si, sk = P.sk, nz = P.nz;
    const int q0 = (i+1)*si + colour*P.hh + m;
    const int o  = (1-2*colour)*P.hh;    // to the other colour of the row
    const int dw = o + b;                // j+1: place m+b of the other half
    const int de = o + b - 1;            // j-1: place m+b-1

    if(zero!=0)
    for(int k=0; k<nz; ++k)
    u[q0+o+k*sk] = 0.0f;

    if(j<0 || j>=P.ny)
    return;

    bool any = false;
    for(int k=0; k<nz; ++k)
    if(act[q0+k*sk]!=0)
    {
        any = true;
        break;
    }
    if(!any)
    {
        //  no cell of the system in the column: from zero its u is zero too, not what an earlier solve left there
        //  (a column that has fallen dry since): the residual and the matrix product read it
        if(zero!=0)
        for(int k=0; k<nz; ++k)
        u[q0+k*sk] = 0.0f;
        return;
    }

    float prev = 0.0f;
    for(int k=0; k<nz; ++k)
    {
        const int q = q0 + k*sk;
        float r = f[q];
        if(zero==0)
        r -= cn[q]*u[q+si+o] + cs[q]*u[q-si+o] + cw[q]*u[q+dw] + ce[q]*u[q+de];
        if(k>0)
        r -= cb[q]*prev;
        r *= cti[q];
        u[q] = r;
        prev = r;
    }

    for(int k=nz-2; k>=0; --k)
    {
        const int q = q0 + k*sk;
        u[q] -= ctc[q]*u[q+sk];
    }
}

//  rmg_smooth with the factorisation folded into the couplings (rmg_factor_h):
//  an..ab = cn..cb times the inverse pivot ti of the cell, hc = ctc, all in
//  half precision; f is scaled by ti in single precision.  The same
//  forward and backward substitution as rmg_smooth, to the rounding of the
//  16-bit couplings (relative 2^-11).
inline void rmg_smooth_h(const rmg_lp P, int colour, int m, int i, int zero,
                         const device float *f, device float *u,
                         const device rmg_h *an, const device rmg_h *as,
                         const device rmg_h *aw, const device rmg_h *ae,
                         const device rmg_h *ab, const device rmg_h *hc,
                         const device float *cti, const device unsigned char *act)
{
    if(i>=P.nx || m>=P.hh)
    return;
    const int b = (colour+i+1)&1;
    const int j = 2*m + b - 1;

    const int si = P.si, sk = P.sk, nz = P.nz;
    const int q0 = (i+1)*si + colour*P.hh + m;
    const int o  = (1-2*colour)*P.hh;
    const int dw = o + b;
    const int de = o + b - 1;

    if(zero!=0)
    for(int k=0; k<nz; ++k)
    u[q0+o+k*sk] = 0.0f;

    if(j<0 || j>=P.ny)
    return;

    bool any = false;
    for(int k=0; k<nz; ++k)
    if(act[q0+k*sk]!=0)
    {
        any = true;
        break;
    }
    if(!any)
    {
        //  no cell of the system in the column: from zero its u is zero too, not what an earlier solve left there
        //  (a column that has fallen dry since): the residual and the matrix product read it
        if(zero!=0)
        for(int k=0; k<nz; ++k)
        u[q0+k*sk] = 0.0f;
        return;
    }

    float prev = 0.0f;
    for(int k=0; k<nz; ++k)
    {
        const int q = q0 + k*sk;
        float r = f[q]*cti[q];
        if(zero==0)
        r -= rmg_hf(an[q])*u[q+si+o] + rmg_hf(as[q])*u[q-si+o] + rmg_hf(aw[q])*u[q+dw] + rmg_hf(ae[q])*u[q+de];
        if(k>0)
        r -= rmg_hf(ab[q])*prev;
        u[q] = r;
        prev = r;
    }

    for(int k=nz-2; k>=0; --k)
    {
        const int q = q0 + k*sk;
        u[q] -= rmg_hf(hc[q])*u[q+sk];
    }
}

//  Coarse cell (I,J,k): f = mean of the residuals f - A u of its fine
//  children, computed here (the fine residual is never stored), summed in
//  the order of reefmg_core::restrict_xy: (a,b) = (0,0),(0,1),(1,0),(1,1);
//  u = 0.
inline void rmg_restrict_residual(const rmg_tp T, const rmg_lp F, int M, int R, int K,
                                  const device float *f, const device float *u,
                                  const device float *cp, const device float *cn,
                                  const device float *cs, const device float *cw,
                                  const device float *ce, const device float *ct,
                                  const device float *cb,
                                  device float *cf, device float *cu)
{
    if(M>=T.chh)
    return;
    const rmg_ijk X = rmg_cell(M,R,K,T.cny);
    if(!X.ok || X.i>=T.cnx)
    return;
    const int I = X.i, J = X.j, k = K;

    const int i0 = T.rx*I, j0 = T.ry*J;
    const int i1 = (T.rx==2 && i0+1<T.fnx) ? i0+1 : -1;
    const int j1 = (T.ry==2 && j0+1<T.fny) ? j0+1 : -1;

    rmg_ijk y;
    y.k = k; y.ok = true;

    y.i = i0; y.j = j0; y.c = (i0+j0)&1; y.b = (j0+1)&1;
    const float r00 = rmg_resid_at(F,y,f,u,cp,cn,cs,cw,ce,ct,cb);
    float s = r00;

    if(i1>=0 && j1>=0)
    {
        y.i = i0; y.j = j1; y.c = (i0+j1)&1; y.b = (j1+1)&1;
        const float r01 = rmg_resid_at(F,y,f,u,cp,cn,cs,cw,ce,ct,cb);
        y.i = i1; y.j = j0; y.c = (i1+j0)&1; y.b = (j0+1)&1;
        const float r10 = rmg_resid_at(F,y,f,u,cp,cn,cs,cw,ce,ct,cb);
        y.i = i1; y.j = j1; y.c = (i1+j1)&1; y.b = (j1+1)&1;
        const float r11 = rmg_resid_at(F,y,f,u,cp,cn,cs,cw,ce,ct,cb);
        const float wx = (I==T.cnx-1) ? T.wx : 0.5f, wy = (J==T.cny-1) ? T.wy : 0.5f;
        if(wx==0.5f && wy==0.5f)
        s = (((r00 + r01) + r10) + r11)*0.25f;
        else
        s = wx*(wy*r00 + (1.0f-wy)*r01) + (1.0f-wx)*(wy*r10 + (1.0f-wy)*r11);
    }
    else if(i1>=0)
    {
        y.i = i1; y.j = j0; y.c = (i1+j0)&1; y.b = (j0+1)&1;
        const float wx = (I==T.cnx-1) ? T.wx : 0.5f, r1 = rmg_resid_at(F,y,f,u,cp,cn,cs,cw,ce,ct,cb);
        s = wx==0.5f ? (r00 + r1)*0.5f : wx*r00 + (1.0f-wx)*r1;
    }
    else if(j1>=0)
    {
        y.i = i0; y.j = j1; y.c = (i0+j1)&1; y.b = (j1+1)&1;
        const float wy = (J==T.cny-1) ? T.wy : 0.5f, r1 = rmg_resid_at(F,y,f,u,cp,cn,cs,cw,ce,ct,cb);
        s = wy==0.5f ? (r00 + r1)*0.5f : wy*r00 + (1.0f-wy)*r1;
    }

    const int qc = rmg_q(I,J,k,T.chh,T.csi,T.csk);
    cf[qc] = s;
    cu[qc] = 0.0f;
}

//  Fine cell: u += cell-centred bilinear interpolation of the coarse u in
//  the plane, identity in z (reefmg_core::prolong_xy), masked by act.  T.pc:
//  only the cells of that colour (the other colour is the one the first
//  post-smoothing half-sweep writes without reading it).  The
//  coarse places: J and Ja = J -+ 1 are of the other parity, so the four
//  coarse values are at place (J+1)/2 and (Ja+1)/2 of their halves.
inline void rmg_prolong(const rmg_tp T, int m, int r, int k,
                        const device float *cu, device float *fu,
                        const device unsigned char *act)
{
    if(m>=T.fhh)
    return;
    const rmg_ijk x = rmg_cell(m,r,k,T.fny);
    if(!x.ok || x.i>=T.fnx)
    return;
    if(T.pc>=0 && x.c!=T.pc)
    return;
    const int i = x.i, j = x.j;

    const int q = k*T.fsk + (i+1)*T.fsi + x.c*T.fhh + m;
    if(act[q]==0)
    return;

    int I = i, Ia = i, J = j, Ja = j;
    float wx = 1.0f, wy = 1.0f;

    if(T.rx==2)
    {
        I = i >> 1;
        Ia = (i&1) ? I+1 : I-1;
        wx = 0.75f;
    }
    if(T.ry==2)
    {
        J = j >> 1;
        Ja = (j&1) ? J+1 : J-1;
        wy = 0.75f;
    }
    Ia = Ia<0 ? 0 : (Ia>T.cnx-1 ? T.cnx-1 : Ia);
    Ja = Ja<0 ? 0 : (Ja>T.cny-1 ? T.cny-1 : Ja);

    const float w00 = wx*wy, w10 = (1.0f-wx)*wy, w01 = wx*(1.0f-wy), w11 = (1.0f-wx)*(1.0f-wy);

    const int bI  = k*T.csk + (I +1)*T.csi;
    const int bIa = k*T.csk + (Ia+1)*T.csi;
    const int pJ  = (J +1)>>1, pJa = (Ja+1)>>1;

    const float c00 = cu[bI  + ((I +J )&1)*T.chh + pJ ];
    const float c10 = cu[bIa + ((Ia+J )&1)*T.chh + pJ ];
    const float c01 = cu[bI  + ((I +Ja)&1)*T.chh + pJa];
    const float c11 = cu[bIa + ((Ia+Ja)&1)*T.chh + pJa];

    fu[q] += w00*c00 + w10*c10 + w01*c01 + w11*c11;
}

//  N 27: the couplings of row k of a regular FNPF column from its column data
//  (see the level-0 block below: mc, ml)
struct rmg_c7
{
    float p, n, s, w, e, t, b;
};

inline rmg_c7 rmg_mf_row(const device float *mc, const device float *ml, int qc, int sk, int k, int nz)
{
    rmg_c7 c;
    if(k==0)
    {
        c.p = mc[10*sk+qc];
        c.n = mc[11*sk+qc];
        c.s = mc[12*sk+qc];
        c.w = mc[13*sk+qc];
        c.e = mc[14*sk+qc];
        c.t = (nz>1) ? mc[15*sk+qc] : 0.0f;
        c.b = 0.0f;
        return c;
    }
    const float s = ml[k];
    const float s2 = mc[5*sk+qc] + s*(mc[6*sk+qc] + s*mc[7*sk+qc]);
    const float sxx = mc[8*sk+qc] + s*mc[9*sk+qc];
    const float t1 = s2*ml[nz+k];
    const float t2 = s2*ml[2*nz+k];
    const float t3 = sxx*ml[3*nz+k];
    c.p = mc[4*sk+qc] + t1 + t2;
    c.n = mc[qc];
    c.s = mc[sk+qc];
    c.w = mc[2*sk+qc];
    c.e = mc[3*sk+qc];
    c.t = (k<nz-1) ? -(t1 + t3) : 0.0f;
    c.b = -(t2 - t3);
    //  the Robin top row (FNPF A 310 5, fnk_rob): the surface node eliminated into the row, planes 16 and 17. The
    //  couplings to k-2 and k-3, planes 18 and 19, are in the double-float product only; the rows of the V-cycle
    //  take them at k-1 (the sum of the row is kept; without them the V-cycle is a third as good a
    //  preconditioner of the product). 0 without
    if(k==nz-1)
    {
        const float rp = mc[16*sk+qc], rb = mc[17*sk+qc];
        if(rp!=0.0f || rb!=0.0f)
        {
            c.p += rp;
            c.b += rb + mc[18*sk+qc] + mc[19*sk+qc];
        }
    }
    return c;
}


//  Coarse operator of one coarse cell, reefmg_core::coarsen_t in single
//  precision: the face coefficients recovered from the fine rows,
//  averaged over the fine faces of the coarse face and rebuilt with the
//  coarse widths; the row sum carried over.  Widths hx/hy have one ghost
//  entry each side, index i+1 for cell i.
inline void rmg_coarsen(const rmg_tp T, int M, int R, int K,
                        const device float *fp, const device float *fn, const device float *fs,
                        const device float *fw, const device float *fe, const device float *ft,
                        const device float *fb, const device unsigned char *fact,
                        const device float *fhx, const device float *fhy,
                        device float *cp, device float *cn, device float *cs,
                        device float *cw, device float *ce, device float *ct,
                        device float *cb, device unsigned char *cact,
                        const device float *chx, const device float *chy,
                        const device float *mc, const device float *ml)
{
    if(M>=T.chh)
    return;
    const rmg_ijk x = rmg_cell(M,R,K,T.cny);
    if(!x.ok || x.i>=T.cnx)
    return;
    const int I = x.i, J = x.j, k = K;
    const int rx = T.rx, ry = T.ry;

    int ihi = rx*I, jhi = ry*J;
    for(int a=0; a<rx; ++a) if(rx*I+a<T.fnx) ihi = rx*I+a;
    for(int b=0; b<ry; ++b) if(ry*J+b<T.fny) jhi = ry*J+b;

    float volsum = 0.0f, tsum = 0.0f, bsum = 0.0f, xsum = 0.0f, psum = 0.0f;
    float an = 0.0f, as = 0.0f, aw = 0.0f, ae = 0.0f;
    float wn = 0.0f, ws = 0.0f, ww = 0.0f, we = 0.0f;
    int na = 0;

    for(int i=rx*I; i<=ihi; ++i)
    for(int j=ry*J; j<=jhi; ++j)
    {
        const int qf = rmg_q(i,j,k,T.fhh,T.fsi,T.fsk);
        if(fact[qf]==0)
        continue;
        ++na;

        //  N 27: a regular FNPF column (act 2) of level 0 has no stored rows:
        //  its couplings from its column data (rmg_mf_row)
        float vp, vn, vs, vw, ve, vt, vb;
        if(fact[qf]==2)
        {
            const rmg_c7 c = rmg_mf_row(mc,ml,rmg_q(i,j,0,T.fhh,T.fsi,T.fsk),T.fsk,k,T.nz);
            vp = c.p; vn = c.n; vs = c.s; vw = c.w; ve = c.e; vt = c.t; vb = c.b;
        }
        else
        {
            vp = fp[qf]; vn = fn[qf]; vs = fs[qf]; vw = fw[qf];
            ve = fe[qf]; vt = ft[qf]; vb = fb[qf];
        }
        if(T.ed!=0)
        {
            if(fact[rmg_q(i+1,j,k,T.fhh,T.fsi,T.fsk)]==0) vn = 0.0f;
            if(fact[rmg_q(i-1,j,k,T.fhh,T.fsi,T.fsk)]==0) vs = 0.0f;
            if(fact[rmg_q(i,j+1,k,T.fhh,T.fsi,T.fsk)]==0) vw = 0.0f;
            if(fact[rmg_q(i,j-1,k,T.fhh,T.fsi,T.fsk)]==0) ve = 0.0f;
        }
        const float hxf = fhx[i+1], hyf = fhy[j+1];
        const float vol = hxf*hyf;

        volsum += vol;
        tsum += vt*vol;
        bsum += vb*vol;

        //  what the diagonal holds beyond the couplings: a fixed value beyond a face. On a side of T.sd it lies at a
        //  distance that does not grow with the cells: the half width more of the coarse cell is a resistance in
        //  series, with the coupling to the inner neighbour as conductance. The mean alone makes the side stiffer
        //  by 2 on every level, and the V-cycle leaves the level of the whole domain
        if(T.sd==0)
        xsum += (vp+vn+vs+vw+ve+vt+vb)*vol;
        else
        {
            float ex = (vp+vn+vs+vw+ve+vt+vb)*vol;
            const bool hasv = ex>1.0e-5f*(vp<0.0f ? -vp : vp)*vol;
            const float gx = 0.5f*(chx[I+1]-hxf), gy = 0.5f*(chy[J+1]-hyf);
            float rs = 0.0f;
            if(hasv && (T.sd&2)!=0 && i==T.fnx-1 && vs<0.0f)
            rs = gx/(-vs*0.5f*(hxf+fhx[i])*vol);
            else if(hasv && (T.sd&1)!=0 && i==0 && vn<0.0f)
            rs = gx/(-vn*0.5f*(hxf+fhx[i+2])*vol);
            else if(hasv && (T.sd&8)!=0 && j==T.fny-1 && ve<0.0f)
            rs = gy/(-ve*0.5f*(hyf+fhy[j])*vol);
            else if(hasv && (T.sd&4)!=0 && j==0 && vw<0.0f)
            rs = gy/(-vw*0.5f*(hyf+fhy[j+2])*vol);
            if(rs>0.0f)
            ex = ex/(1.0f + ex*rs);
            xsum += ex;
        }
        psum += (vp<0.0f ? -vp : vp)*vol;

        if(i==ihi)
        {
            const float d = 0.5f*(hxf+fhx[i+2]);
            an += (-vn*d*hxf)*hyf;
            wn += hyf;
        }
        if(i==rx*I)
        {
            const float d = 0.5f*(hxf+fhx[i]);
            as += (-vs*d*hxf)*hyf;
            ws += hyf;
        }
        if(j==jhi)
        {
            const float d = 0.5f*(hyf+fhy[j+2]);
            aw += (-vw*d*hyf)*hxf;
            ww += hxf;
        }
        if(j==ry*J)
        {
            const float d = 0.5f*(hyf+fhy[j]);
            ae += (-ve*d*hyf)*hxf;
            we += hxf;
        }
    }

    const int qc = rmg_q(I,J,k,T.chh,T.csi,T.csk);

    if(na==0)
    {
        cp[qc] = 1.0f;
        cn[qc] = 0.0f; cs[qc] = 0.0f; cw[qc] = 0.0f; ce[qc] = 0.0f; ct[qc] = 0.0f; cb[qc] = 0.0f;
        cact[qc] = 0;
        return;
    }
    cact[qc] = 1;

    const float HX = chx[I+1], HY = chy[J+1];
    const float DXn = 0.5f*(HX+chx[I+2]), DXs = 0.5f*(HX+chx[I]);
    const float DYw = 0.5f*(HY+chy[J+2]), DYe = 0.5f*(HY+chy[J]);

    float vt = tsum/volsum;
    float vb = bsum/volsum;
    float vn = (wn>0.0f) ? -(an/wn)/(DXn*HX) : 0.0f;
    float vs = (ws>0.0f) ? -(as/ws)/(DXs*HX) : 0.0f;
    float vw = (ww>0.0f) ? -(aw/ww)/(DYw*HY) : 0.0f;
    float ve = (we>0.0f) ? -(ae/we)/(DYe*HY) : 0.0f;

    if(I==0       && T.perx==0) vs = 0.0f;
    if(I==T.cnx-1 && T.perx==0) vn = 0.0f;
    if(J==0       && T.pery==0) ve = 0.0f;
    if(J==T.cny-1 && T.pery==0) vw = 0.0f;
    if(k==0)        vb = 0.0f;
    if(k==T.nz-1)   vt = 0.0f;

    // a vanishing diagonal (an island of a pure-Neumann block, reefmg_core::coarsen_t): the sum of the couplings,
    // without any an identity row
    float vp = xsum/volsum - (vn+vs+vw+ve+vt+vb);
    const float off = (vn<0.0f?-vn:vn)+(vs<0.0f?-vs:vs)+(vw<0.0f?-vw:vw)+(ve<0.0f?-ve:ve)+(vt<0.0f?-vt:vt)+(vb<0.0f?-vb:vb);
    if(!(vp > 1.0e-6f*psum/volsum))
    {
        if(off > 0.0f)
        vp = off;
        else
        {
            cp[qc] = 1.0f;
            cn[qc] = 0.0f; cs[qc] = 0.0f; cw[qc] = 0.0f; ce[qc] = 0.0f; ct[qc] = 0.0f; cb[qc] = 0.0f;
            cact[qc] = 0;
            return;
        }
    }
    cp[qc] = vp;
    cn[qc] = vn; cs[qc] = vs; cw[qc] = vw; ce[qc] = ve; ct[qc] = vt; cb[qc] = vb;
}

//  LU factors of one column, reefmg_core::factor_lines_t
inline void rmg_factor(const rmg_lp P, int m, int r,
                       const device float *cp, const device float *ct, const device float *cb,
                       device float *ctc, device float *cti, const device unsigned char *act)
{
    if(m>=P.hh)
    return;
    const rmg_ijk x = rmg_cell(m,r,0,P.ny);
    if(!x.ok || x.i>=P.nx)
    return;
    const int sk = P.sk;
    const int q0 = rmg_q(x.i,x.j,0,P.hh,P.si,sk);

    //  N 27: a regular FNPF column (act 2 at its bed, level 0) is smoothed
    //  from its column data and needs no factors
    if(act[q0]==2)
    return;

    bool any = false;
    for(int k=0; k<P.nz; ++k)
    if(act[q0+k*sk]!=0)
    {
        any = true;
        break;
    }
    if(!any)
    return;

    float inv = 1.0f/cp[q0];
    float tcp = ct[q0]*inv;
    cti[q0] = inv;
    ctc[q0] = tcp;

    for(int k=1; k<P.nz; ++k)
    {
        const int q = q0 + k*sk;
        inv = 1.0f/(cp[q] - cb[q]*tcp);
        tcp = ct[q]*inv;
        cti[q] = inv;
        ctc[q] = tcp;
    }
}

//  rmg_factor, and for rmg_smooth_h the couplings of every cell divided by
//  its pivot, ti = 1/pivot in single precision, hc = ctc
inline void rmg_factor_h(const rmg_lp P, int m, int r,
                         const device float *cp, const device float *cn, const device float *cs,
                         const device float *cw, const device float *ce, const device float *ct,
                         const device float *cb, device float *cti,
                         device rmg_h *an, device rmg_h *as, device rmg_h *aw, device rmg_h *ae,
                         device rmg_h *ab, device rmg_h *hc, const device unsigned char *act)
{
    if(m>=P.hh)
    return;
    const rmg_ijk x = rmg_cell(m,r,0,P.ny);
    if(!x.ok || x.i>=P.nx)
    return;
    const int sk = P.sk;
    const int q0 = rmg_q(x.i,x.j,0,P.hh,P.si,sk);

    //  N 27: a regular FNPF column (act 2 at its bed, level 0) is smoothed
    //  from its column data and needs no factors
    if(act[q0]==2)
    return;

    bool any = false;
    for(int k=0; k<P.nz; ++k)
    if(act[q0+k*sk]!=0)
    {
        any = true;
        break;
    }
    if(!any)
    return;

    float tcp = 0.0f;
    for(int k=0; k<P.nz; ++k)
    {
        const int q = q0 + k*sk;
        const float inv = (k==0) ? 1.0f/cp[q] : 1.0f/(cp[q] - cb[q]*tcp);
        tcp = ct[q]*inv;
        cti[q] = inv;
        hc[q] = rmg_toh(tcp);
        an[q] = rmg_toh(cn[q]*inv);
        as[q] = rmg_toh(cs[q]*inv);
        aw[q] = rmg_toh(cw[q]*inv);
        ae[q] = rmg_toh(ce[q]*inv);
        ab[q] = rmg_toh(cb[q]*inv);
    }
}

//  periodic halo: work items 0 .. ny*nz-1 the x direction, then nx*nz the y
//  direction; the halo corners are never read
inline void rmg_wrap(const rmg_lp P, unsigned t, device float *u)
{
    const int it = int(t);
    const int nx_ = P.nx, ny_ = P.ny, nz_ = P.nz;

    if(it < ny_*nz_)
    {
        if(P.perx==0)
        return;
        const int j = it % ny_;
        const int k = it / ny_;
        u[rmg_q(-1 ,j,k,P.hh,P.si,P.sk)] = u[rmg_q(nx_-1,j,k,P.hh,P.si,P.sk)];
        u[rmg_q(nx_,j,k,P.hh,P.si,P.sk)] = u[rmg_q(0    ,j,k,P.hh,P.si,P.sk)];
        return;
    }

    const int iy = it - ny_*nz_;
    if(P.pery==0 || iy>=nx_*nz_)
    return;
    const int i = iy % nx_;
    const int k = iy / nx_;
    u[rmg_q(i,-1 ,k,P.hh,P.si,P.sk)] = u[rmg_q(i,ny_-1,k,P.hh,P.si,P.sk)];
    u[rmg_q(i,ny_,k,P.hh,P.si,P.sk)] = u[rmg_q(i,0    ,k,P.hh,P.si,P.sk)];
}

inline int rmg_nwrap(const rmg_lp P)
{
    return P.ny*P.nz + P.nx*P.nz;
}

inline void rmg_zero(unsigned t, device float *a)
{
    a[t] = 0.0f;
}

//  ------------------------------------------- the Krylov solve (N 16 2, 4)
//  Vector operations of reefmg_device::krylov on level 0; they run over
//  every entry n of the level, halo and padding included - those entries
//  are zero in every vector whose dot product is taken (only the cells are
//  written by rmg_apply).
struct rmg_vp
{
    float c0, c1, c2;
    int n;            // entries of the level
    int g;            // work items of a dot product (RMG_DOTG)
    int ks;           // rmg_axpy3k: c0, c1, c2 are the scalars ks, ks+1, ks+2 of krylov_gpu
};

//  y = A u (mode 0) or y = f - A u (mode 1) at one cell, the sums of
//  rmg_resid_at
inline void rmg_apply(const rmg_lp P, int m, int r, int k, int mode,
                      const device float *f, const device float *u, device float *y,
                      const device float *cp, const device float *cn,
                      const device float *cs, const device float *cw,
                      const device float *ce, const device float *ct,
                      const device float *cb)
{
    if(m>=P.hh)
    return;
    const rmg_ijk x = rmg_cell(m,r,k,P.ny);
    if(!x.ok || x.i>=P.nx)
    return;
    const int q = rmg_q(x.i,x.j,x.k,P.hh,P.si,P.sk);
    const int o = (1-2*x.c)*P.hh;
    float a = cp[q]*u[q] + cn[q]*u[q+P.si+o] + cs[q]*u[q-P.si+o]
                         + cw[q]*u[q+o+x.b] + ce[q]*u[q+o+x.b-1];
    if(x.k<P.nz-1)
    a += ct[q]*u[q+P.sk];
    if(x.k>0)
    a += cb[q]*u[q-P.sk];
    y[q] = (mode!=0) ? f[q] - a : a;
}

//  rmg_apply at the cells with lf not 0, 0 at the others (the composite solve of a refined grid, reefmg_composite)
inline void rmg_apply_mask(const rmg_lp P, int m, int r, int k, int mode,
                           const device float *f, const device float *u, device float *y,
                           const device float *cp, const device float *cn,
                           const device float *cs, const device float *cw,
                           const device float *ce, const device float *ct,
                           const device float *cb, const device unsigned char *lf)
{
    if(m>=P.hh)
    return;
    const rmg_ijk x = rmg_cell(m,r,k,P.ny);
    if(!x.ok || x.i>=P.nx)
    return;
    const int q = rmg_q(x.i,x.j,x.k,P.hh,P.si,P.sk);
    if(lf[q]==0)
    {
        y[q] = 0.0f;
        return;
    }
    rmg_apply(P,m,r,k,mode,f,u,y,cp,cn,cs,cw,ce,ct,cb);
}

//  entry t of the partial sums of another level added
inline void rmg_kadd(int t, device float *d, const device float *s)
{
    d[t] += s[t];
}

//  layer k of column t of a list of n columns: d = sum of w s (mode 0) or d += (mode 1) over the up to nm source columns
//  of the list; li: the places of the columns in layer 0, the destination first, -1 none; lw the weights
struct rmg_gp
{
    int n, nm, mode;
    int skd, sks;
};

inline void rmg_gather(const rmg_gp G, int t, int k, device float *d, const device float *s,
                       const device int *li, const device float *lw)
{
    float a = 0.0f;
    for(int m=0; m<G.nm; ++m)
    {
        const int q = li[(m+1)*G.n+t];
        if(q>=0)
        a += lw[m*G.n+t]*s[q+k*G.sks];
    }
    const int o = li[t] + k*G.skd;
    d[o] = (G.mode!=0) ? d[o] + a : a;
}

//  rmg_apply on a level 0 of several grids (RMG_RS): a neighbour that stands for a cell of another grid takes the
//  value of that cell
inline float rmg_ring_u(const device float *u, const device int *rs, int q)
{
    const int s = rs[q];
    return (s>=0) ? u[s] : u[q];
}

inline void rmg_apply_ring(const rmg_lp P, int m, int r, int k, int mode,
                           const device float *f, const device float *u, device float *y,
                           const device float *cp, const device float *cn,
                           const device float *cs, const device float *cw,
                           const device float *ce, const device float *ct,
                           const device float *cb, const device int *rs)
{
    if(m>=P.hh)
    return;
    const rmg_ijk x = rmg_cell(m,r,k,P.ny);
    if(!x.ok || x.i>=P.nx)
    return;
    const int q = rmg_q(x.i,x.j,x.k,P.hh,P.si,P.sk);
    const int o = (1-2*x.c)*P.hh;
    float a = cp[q]*u[q] + cn[q]*rmg_ring_u(u,rs,q+P.si+o) + cs[q]*rmg_ring_u(u,rs,q-P.si+o)
                         + cw[q]*rmg_ring_u(u,rs,q+o+x.b) + ce[q]*rmg_ring_u(u,rs,q+o+x.b-1);
    if(x.k<P.nz-1)
    a += ct[q]*u[q+P.sk];
    if(x.k>0)
    a += cb[q]*u[q-P.sk];
    y[q] = (mode!=0) ? f[q] - a : a;
}

//  ------------------------------------ level 0 without its stored rows (N 27)
//  FNPF (matrix_diag::fnpf_columns, written by reefmg_core::device_upload):
//  mc holds 16 planes of one layer each, plane c at c*sk, the column (i,j) at
//  its place rmg_q(i,j,0): 0-3 the horizontal couplings n s w e of the rows
//  k >= 1, 4 their sum hxy (0: not a regular column, the stored rows are
//  used), 5-7 g d e (s2 = g + s (d + s e)), 8-9 a b (sxx = a + s b), 10-15
//  the bed row k = 0: p n s w e t.  ml: s_k, A_k, B_k, C_k, four arrays of nz.
//  The couplings of row k, as the assembly (fnpf_laplace_cds2) builds them, in
//  single precision; the top row has no t.
//  rmg_smooth on level 0: a regular column takes its couplings from mc and
//  eliminates its tridiagonal on the fly (the LU of rmg_factor, the
//  substitution of rmg_smooth; up to 64 layers), reading no stored rows and
//  no factors; the other columns rmg_smooth_h or rmg_smooth as before
inline void rmg_smooth_mf(const rmg_lp P, int colour, int m, int i, int zero,
                          const device float *f, device float *u,
                          const device rmg_h *an, const device rmg_h *as,
                          const device rmg_h *aw, const device rmg_h *ae,
                          const device rmg_h *ab, const device rmg_h *hc,
                          const device float *cti, const device unsigned char *act,
                          const device float *cn, const device float *cs,
                          const device float *cw, const device float *ce,
                          const device float *cb, const device float *ctc,
                          const device float *mc, const device float *ml)
{
    if(i>=P.nx || m>=P.hh)
    return;
    const int b = (colour+i+1)&1;
    const int j = 2*m + b - 1;
    const int si = P.si, sk = P.sk, nz = P.nz;
    const int q0 = (i+1)*si + colour*P.hh + m;

    if(j>=0 && j<P.ny && nz<=64 && mc[4*sk+q0]>0.0f)
    {
        const int o  = (1-2*colour)*P.hh;
        const int dw = o + b;
        const int de = o + b - 1;

        if(zero!=0)
        for(int k=0; k<nz; ++k)
        u[q0+o+k*sk] = 0.0f;

        float tc[64];
        float tcp = 0.0f, prev = 0.0f;
        for(int k=0; k<nz; ++k)
        {
            const int q = q0 + k*sk;
            const rmg_c7 c = rmg_mf_row(mc,ml,q0,sk,k,nz);
            const float inv = (k==0) ? 1.0f/c.p : 1.0f/(c.p - c.b*tcp);
            tcp = c.t*inv;
            tc[k] = tcp;
            float r = f[q];
            if(zero==0)
            r -= c.n*u[q+si+o] + c.s*u[q-si+o] + c.w*u[q+dw] + c.e*u[q+de];
            if(k>0)
            r -= c.b*prev;
            r *= inv;
            u[q] = r;
            prev = r;
        }

        for(int k=nz-2; k>=0; --k)
        {
            const int q = q0 + k*sk;
            u[q] -= tc[k]*u[q+sk];
        }
        return;
    }

    if(P.h16!=0)
    rmg_smooth_h(P,colour,m,i,zero,f,u,an,as,aw,ae,ab,hc,cti,act);
    else
    rmg_smooth(P,colour,m,i,zero,f,u,cn,cs,cw,ce,cb,ctc,cti,act);
}

//  rmg_resid_at with the couplings of a regular column from mc
//  rc: the colour the last half-sweep before the restriction smoothed (-1: none).  A regular
//  column of that colour was solved with these very couplings (rmg_smooth_mf), its residual
//  is the round-off of that solve: taken as zero, nothing of the column is read.
inline float rmg_resid_at_mf(const rmg_lp P, const rmg_ijk x, int rc,
                             const device float *f, const device float *u,
                             const device float *cp, const device float *cn,
                             const device float *cs, const device float *cw,
                             const device float *ce, const device float *ct,
                             const device float *cb,
                             const device float *mc, const device float *ml)
{
    const int qc = rmg_q(x.i,x.j,0,P.hh,P.si,P.sk);
    if(mc[4*P.sk+qc]<=0.0f)
    return rmg_resid_at(P,x,f,u,cp,cn,cs,cw,ce,ct,cb);
    if(x.c==rc && P.nz<=64)
    return 0.0f;

    const int q = qc + x.k*P.sk;
    const int o = (1-2*x.c)*P.hh;
    const rmg_c7 c = rmg_mf_row(mc,ml,qc,P.sk,x.k,P.nz);
    float y = c.p*u[q] + c.n*u[q+P.si+o] + c.s*u[q-P.si+o]
                       + c.w*u[q+o+x.b] + c.e*u[q+o+x.b-1];
    if(x.k<P.nz-1)
    y += c.t*u[q+P.sk];
    if(x.k>0)
    y += c.b*u[q-P.sk];
    return f[q] - y;
}

//  rmg_restrict_residual from level 0 with rmg_resid_at_mf
inline void rmg_restrict_residual_mf(const rmg_tp T, const rmg_lp F, int M, int R, int K,
                                     const device float *f, const device float *u,
                                     const device float *cp, const device float *cn,
                                     const device float *cs, const device float *cw,
                                     const device float *ce, const device float *ct,
                                     const device float *cb,
                                     device float *cf, device float *cu,
                                     const device float *mc, const device float *ml)
{
    if(M>=T.chh)
    return;
    const rmg_ijk X = rmg_cell(M,R,K,T.cny);
    if(!X.ok || X.i>=T.cnx)
    return;
    const int I = X.i, J = X.j, k = K;

    const int i0 = T.rx*I, j0 = T.ry*J;
    const int i1 = (T.rx==2 && i0+1<T.fnx) ? i0+1 : -1;
    const int j1 = (T.ry==2 && j0+1<T.fny) ? j0+1 : -1;

    rmg_ijk y;
    y.k = k; y.ok = true;

    y.i = i0; y.j = j0; y.c = (i0+j0)&1; y.b = (j0+1)&1;
    const float r00 = rmg_resid_at_mf(F,y,T.rc,f,u,cp,cn,cs,cw,ce,ct,cb,mc,ml);
    float s = r00;

    if(i1>=0 && j1>=0)
    {
        y.i = i0; y.j = j1; y.c = (i0+j1)&1; y.b = (j1+1)&1;
        const float r01 = rmg_resid_at_mf(F,y,T.rc,f,u,cp,cn,cs,cw,ce,ct,cb,mc,ml);
        y.i = i1; y.j = j0; y.c = (i1+j0)&1; y.b = (j0+1)&1;
        const float r10 = rmg_resid_at_mf(F,y,T.rc,f,u,cp,cn,cs,cw,ce,ct,cb,mc,ml);
        y.i = i1; y.j = j1; y.c = (i1+j1)&1; y.b = (j1+1)&1;
        const float r11 = rmg_resid_at_mf(F,y,T.rc,f,u,cp,cn,cs,cw,ce,ct,cb,mc,ml);
        s = (((r00 + r01) + r10) + r11)*0.25f;
    }
    else if(i1>=0)
    {
        y.i = i1; y.j = j0; y.c = (i1+j0)&1; y.b = (j0+1)&1;
        s = (r00 + rmg_resid_at_mf(F,y,T.rc,f,u,cp,cn,cs,cw,ce,ct,cb,mc,ml))*0.5f;
    }
    else if(j1>=0)
    {
        y.i = i0; y.j = j1; y.c = (i0+j1)&1; y.b = (j1+1)&1;
        s = (r00 + rmg_resid_at_mf(F,y,T.rc,f,u,cp,cn,cs,cw,ce,ct,cb,mc,ml))*0.5f;
    }

    const int qc = rmg_q(I,J,k,T.chh,T.csi,T.csk);
    cf[qc] = s;
    cu[qc] = 0.0f;
}

//  rmg_restrict_residual_mf for one coarse column, all its layers in one thread
//  (the column data of its fine columns read once per layer from the cache, not
//  by one thread per layer)
inline void rmg_restrict_residual_mfc(const rmg_tp T, const rmg_lp F, int M, int R,
                                      const device float *f, const device float *u,
                                      const device float *cp, const device float *cn,
                                      const device float *cs, const device float *cw,
                                      const device float *ce, const device float *ct,
                                      const device float *cb,
                                      device float *cf, device float *cu,
                                      const device float *mc, const device float *ml)
{
    for(int k=0; k<T.nz; ++k)
    rmg_restrict_residual_mf(T,F,M,R,k,f,u,cp,cn,cs,cw,ce,ct,cb,cf,cu,mc,ml);
}

//  rmg_apply on level 0 with rmg_resid_at_mf's couplings
inline void rmg_apply_mf(const rmg_lp P, int m, int r, int k, int mode,
                         const device float *f, const device float *u, device float *y,
                         const device float *cp, const device float *cn,
                         const device float *cs, const device float *cw,
                         const device float *ce, const device float *ct,
                         const device float *cb,
                         const device float *mc, const device float *ml)
{
    if(m>=P.hh)
    return;
    const rmg_ijk x = rmg_cell(m,r,k,P.ny);
    if(!x.ok || x.i>=P.nx)
    return;
    const int qc = rmg_q(x.i,x.j,0,P.hh,P.si,P.sk);
    if(mc[4*P.sk+qc]<=0.0f)
    {
        rmg_apply(P,m,r,k,mode,f,u,y,cp,cn,cs,cw,ce,ct,cb);
        return;
    }
    const int q = qc + x.k*P.sk;
    const int o = (1-2*x.c)*P.hh;
    const rmg_c7 c = rmg_mf_row(mc,ml,qc,P.sk,x.k,P.nz);
    float a = c.p*u[q] + c.n*u[q+P.si+o] + c.s*u[q-P.si+o]
                       + c.w*u[q+o+x.b] + c.e*u[q+o+x.b-1];
    if(x.k<P.nz-1)
    a += c.t*u[q+P.sk];
    if(x.k>0)
    a += c.b*u[q-P.sk];
    y[q] = (mode!=0) ? f[q] - a : a;
}

//  rmg_apply_mask of one column, all its layers in one thread, with rmg_resid_at_mf's couplings (rmg_mf_row written out: the
//  numbers of the column loaded once)
inline void rmg_apply_mask_mf(const rmg_lp P, int m, int r, int mode,
                              const device float *f, const device float *u, device float *y,
                              const device float *cp, const device float *cn,
                              const device float *cs, const device float *cw,
                              const device float *ce, const device float *ct,
                              const device float *cb, const device unsigned char *lf,
                              const device float *mc, const device float *ml)
{
    if(m>=P.hh)
    return;
    const rmg_ijk x = rmg_cell(m,r,0,P.ny);
    if(!x.ok || x.i>=P.nx)
    return;
    const int sk = P.sk, nz = P.nz;
    const int qc = rmg_q(x.i,x.j,0,P.hh,P.si,sk);
    const float hxy = mc[4*sk+qc];
    if(hxy<=0.0f)
    {
        for(int k=0; k<nz; ++k)
        rmg_apply_mask(P,m,r,k,mode,f,u,y,cp,cn,cs,cw,ce,ct,cb,lf);
        return;
    }

    const int o = (1-2*x.c)*P.hh;
    const int dn = P.si+o, ds = o-P.si, dw = o+x.b, de = o+x.b-1;
    const float mn = mc[qc], ms = mc[sk+qc], mw = mc[2*sk+qc], me = mc[3*sk+qc];
    const float g = mc[5*sk+qc], d = mc[6*sk+qc], e = mc[7*sk+qc], a = mc[8*sk+qc], b = mc[9*sk+qc];
    const float rp = mc[16*sk+qc], rb = mc[17*sk+qc];

    float um = 0.0f, uc = u[qc];
    for(int k=0; k<nz; ++k)
    {
        const int q = qc + k*sk;
        const float up = (k<nz-1) ? u[q+sk] : 0.0f;
        float v;
        if(k==0)
        v = mc[10*sk+qc]*uc + mc[11*sk+qc]*u[q+dn] + mc[12*sk+qc]*u[q+ds]
                            + mc[13*sk+qc]*u[q+dw] + mc[14*sk+qc]*u[q+de] + mc[15*sk+qc]*up;
        else
        {
            const float s = ml[k];
            const float s2 = g + s*(d + s*e);
            const float t1 = s2*ml[nz+k];
            const float t2 = s2*ml[2*nz+k];
            const float t3 = (a + s*b)*ml[3*nz+k];
            float p = hxy + t1 + t2, c = -(t2 - t3);
            if(k==nz-1 && (rp!=0.0f || rb!=0.0f))
            {
                p += rp;
                c += rb + mc[18*sk+qc] + mc[19*sk+qc];
            }
            v = p*uc + mn*u[q+dn] + ms*u[q+ds] + mw*u[q+dw] + me*u[q+de] - (t1 + t3)*up + c*um;
        }
        y[q] = (lf[q]==0) ? 0.0f : ((mode!=0) ? f[q] - v : v);
        um = uc;
        uc = up;
    }
}

//  w = c0 w + c1 a + c2 b at entry t; w is not read if c0 = 0
inline void rmg_axpy3(const rmg_vp V, unsigned t, device float *w,
                      const device float *a, const device float *b)
{
    const int q = int(t);
    if(q>=V.n)
    return;
    float s = V.c1*a[q] + V.c2*b[q];
    if(V.c0!=0.0f)
    s += V.c0*w[q];
    w[q] = s;
}

//  rmg_axpy3 at the entries t, t+g, t+2g, ... (the work items of rmg_dot2),
//  and the partial sums of (w,w) and (w,h) of the new w; h may be w
inline void rmg_axpy3_dot(const rmg_vp V, unsigned t, device float *w,
                          const device float *a, const device float *b,
                          const device float *h, device float *part)
{
    const int g = V.g;
    float s1 = 0.0f, s2 = 0.0f;
    for(int q=int(t); q<V.n; q+=g)
    {
        float s = V.c1*a[q] + V.c2*b[q];
        if(V.c0!=0.0f)
        s += V.c0*w[q];
        w[q] = s;
        s1 += s*s;
        s2 += s*h[q];
    }
    part[t] = s1;
    part[g+int(t)] = s2;
}

//  work item t of g: the partial sums of (a,b) and (c,d) over the entries
//  t, t+g, t+2g, ... into part[t] and part[g+t]
inline void rmg_dot2(const rmg_vp V, unsigned t,
                     const device float *a, const device float *b,
                     const device float *c, const device float *d,
                     device float *part)
{
    const int g = V.g;
    float s1 = 0.0f, s2 = 0.0f;
    for(int q=int(t); q<V.n; q+=g)
    {
        s1 += a[q]*b[q];
        s2 += c[q]*d[q];
    }
    part[t] = s1;
    part[g+int(t)] = s2;
}


//  ------------------------ krylov_gpu: the scalars of BiCGStab on the device
//  The scalars live after the partial sums in RMG_KD (ks = part + 2 g), in single precision. k_kstep is one
//  step of reefmg_device::krylov's scalar arithmetic; the run gate RMG_KS_RUN is 1 while the iteration goes
//  on, RMG_KS_RUN2 while its second half does (not after s has converged); the kernels of the iteration read
//  them (kgate) and do nothing at 0.
enum {RMG_KS_BN=0, RMG_KS_RHO, RMG_KS_RHO1, RMG_KS_ALPHA, RMG_KS_OMEGA, RMG_KS_RN, RMG_KS_IT, RMG_KS_DONE,
      RMG_KS_TOL, RMG_KS_MAXIT, RMG_KS_HALF, RMG_KS_RUN, RMG_KS_RUN2, RMG_KS_SN, RMG_KS_QQ,
      RMG_KS_QO=20,
      RMG_KS_CP=16, RMG_KS_CS=20, RMG_KS_CX=24, RMG_KS_CR=28, RMG_KS_SUM=64};
enum {RMG_KOP_INIT=0, RMG_KOP_BEGIN, RMG_KOP_ALPHA, RMG_KOP_S, RMG_KOP_OMEGA, RMG_KOP_R,
      RMG_KOP_MB, RMG_KOP_MA, RMG_KOP_MR};
//  The last three: the residual-minimising iteration of krylov_gpu (set_method(1)), one V-cycle each: y = V r, v = A y,
//  both made orthogonal to the last two v (MB), alpha = (v,r)/(v,v) (MA), x += alpha y, r -= alpha v and the stop (MR);
//  RMG_KS_QQ, RMG_KS_QO (v,v) of the last two iterations

struct rmg_kp
{
    int op, first, g, pad;
    float tol, maxit, pad2, pad3;   // RMG_KOP_INIT: pad2 the floor of the reduction (reefmg_device::set_floor), pad3 the residual to reach (set_target)
};

//  work item t of 256: the sums of the partial sums g/256 t .. g/256 (t+1) - 1 of both products
inline void rmg_ksum(const rmg_kp K, unsigned t, const device float *part, device float *ks)
{
    const int m = K.g/256;
    float s1 = 0.0f, s2 = 0.0f;
    for(int q=int(t)*m; q<(int(t)+1)*m; ++q)
    {
        s1 += part[q];
        s2 += part[K.g+q];
    }
    ks[RMG_KS_SUM+int(t)] = s1;
    ks[RMG_KS_SUM+256+int(t)] = s2;
}

inline float rmg_kabs(float x){return x<0.0f ? -x : x;}

//  one step of the scalars (one work item); d1, d2 the two dot products of k_ksum
inline void rmg_kstep(const rmg_kp K, device float *ks)
{
    const float tiny = 1.0e-30f;
    float d1 = 0.0f, d2 = 0.0f;
    if(K.op!=RMG_KOP_BEGIN)
    for(int t=0; t<256; ++t)
    {
        d1 += ks[RMG_KS_SUM+t];
        d2 += ks[RMG_KS_SUM+256+t];
    }

    if(K.op==RMG_KOP_INIT)
    {
        ks[RMG_KS_BN] = rmg_sqrt(d1>0.0f ? d1 : 0.0f);
        ks[RMG_KS_RHO] = 1.0f;
        ks[RMG_KS_RHO1] = d1;
        ks[RMG_KS_ALPHA] = 1.0f;
        ks[RMG_KS_OMEGA] = 1.0f;
        ks[RMG_KS_RN] = ks[RMG_KS_BN];
        ks[RMG_KS_IT] = 0.0f;
        ks[RMG_KS_DONE] = d1>0.0f ? 0.0f : 3.0f;
        //  the floor: the residual below pad2 |b| (d2 = |b|^2, set_floor), not below tol
        float tl = K.tol;
        if(K.pad2>0.0f && d1>0.0f && d2>0.0f)
        {
            const float f = K.pad2*rmg_sqrt(d2)/rmg_sqrt(d1);
            if(f>tl) tl = f;
        }
        //  the residual the caller wants (reefmg_device::set_target), whatever the start
        if(K.pad3>0.0f && d1>0.0f)
        {
            const float f = K.pad3/rmg_sqrt(d1);
            if(f>tl) tl = f;
        }
        ks[RMG_KS_TOL] = tl;
        ks[RMG_KS_MAXIT] = K.maxit;
        ks[RMG_KS_HALF] = 0.0f;
        ks[RMG_KS_RUN] = 0.0f;
        ks[RMG_KS_RUN2] = 0.0f;
        return;
    }

    if(K.op==RMG_KOP_BEGIN)
    {
        ks[RMG_KS_RUN] = 0.0f;
        ks[RMG_KS_RUN2] = 0.0f;
        if(ks[RMG_KS_DONE]!=0.0f)
        return;
        if(!(ks[RMG_KS_RN]/ks[RMG_KS_BN]>ks[RMG_KS_TOL] && ks[RMG_KS_IT]<ks[RMG_KS_MAXIT]))
        {
            ks[RMG_KS_DONE] = 1.0f;
            return;
        }
        if(rmg_kabs(ks[RMG_KS_RHO1])<tiny)
        {
            ks[RMG_KS_DONE] = 2.0f;
            return;
        }
        //  p = r, or r + beta (p - omega v)
        if(K.first!=0)
        {
            ks[RMG_KS_CP] = 0.0f; ks[RMG_KS_CP+1] = 1.0f; ks[RMG_KS_CP+2] = 0.0f;
        }
        else
        {
            const float beta = (ks[RMG_KS_RHO1]/ks[RMG_KS_RHO])*(ks[RMG_KS_ALPHA]/ks[RMG_KS_OMEGA]);
            ks[RMG_KS_CP] = beta; ks[RMG_KS_CP+1] = 1.0f; ks[RMG_KS_CP+2] = -beta*ks[RMG_KS_OMEGA];
        }
        ks[RMG_KS_RHO] = ks[RMG_KS_RHO1];
        ks[RMG_KS_HALF] = 0.0f;
        ks[RMG_KS_RUN] = 1.0f;
        ks[RMG_KS_RUN2] = 1.0f;
        return;
    }

    if(ks[RMG_KS_RUN]==0.0f)
    return;

    if(K.op==RMG_KOP_ALPHA)
    {
        if(rmg_kabs(d1)<tiny)
        {
            ks[RMG_KS_DONE] = 2.0f;
            ks[RMG_KS_RUN] = 0.0f;
            ks[RMG_KS_RUN2] = 0.0f;
            return;
        }
        const float alpha = ks[RMG_KS_RHO]/d1;
        ks[RMG_KS_ALPHA] = alpha;
        //  s = r - alpha v (r = f in the first iteration)
        if(K.first!=0)
        {
            ks[RMG_KS_CS] = 0.0f; ks[RMG_KS_CS+1] = 1.0f; ks[RMG_KS_CS+2] = -alpha;
        }
        else
        {
            ks[RMG_KS_CS] = 1.0f; ks[RMG_KS_CS+1] = -alpha; ks[RMG_KS_CS+2] = 0.0f;
        }
        return;
    }

    if(K.op==RMG_KOP_S)
    {
        const float sn = rmg_sqrt(d1>0.0f ? d1 : 0.0f);
        ks[RMG_KS_SN] = sn;
        if(sn/ks[RMG_KS_BN]<=ks[RMG_KS_TOL])
        {
            ks[RMG_KS_HALF] = 1.0f;
            ks[RMG_KS_RUN2] = 0.0f;
        }
        return;
    }

    if(K.op==RMG_KOP_OMEGA)
    {
        //  x += alpha y + omega z (omega 0 where s has converged: x += alpha y)
        float omega = 0.0f;
        if(ks[RMG_KS_HALF]==0.0f)
        {
            omega = d1>0.0f ? d2/d1 : 0.0f;
            ks[RMG_KS_OMEGA] = omega;
        }
        ks[RMG_KS_CX] = 1.0f; ks[RMG_KS_CX+1] = ks[RMG_KS_ALPHA]; ks[RMG_KS_CX+2] = omega;
        //  r = s - omega t
        ks[RMG_KS_CR] = 1.0f; ks[RMG_KS_CR+1] = -omega; ks[RMG_KS_CR+2] = 0.0f;
        return;
    }

    if(K.op==RMG_KOP_R)
    {
        ks[RMG_KS_IT] = ks[RMG_KS_IT] + 1.0f;
        if(ks[RMG_KS_HALF]!=0.0f)
        {
            ks[RMG_KS_RN] = ks[RMG_KS_SN];
            ks[RMG_KS_DONE] = 1.0f;
            ks[RMG_KS_RUN] = 0.0f;
            return;
        }
        ks[RMG_KS_RN] = rmg_sqrt(d1>0.0f ? d1 : 0.0f);
        ks[RMG_KS_RHO1] = d2;
        if(rmg_kabs(ks[RMG_KS_OMEGA])<tiny)
        ks[RMG_KS_DONE] = 2.0f;
        return;
    }

    if(K.op==RMG_KOP_MB)
    {
        const float qq = ks[RMG_KS_QQ], qo = ks[RMG_KS_QO];
        ks[RMG_KS_CP] = 1.0f;
        ks[RMG_KS_CP+1] = qq>0.0f ? -d1/qq : 0.0f;
        ks[RMG_KS_CP+2] = (K.first==0 && qo>0.0f) ? -d2/qo : 0.0f;
        return;
    }

    if(K.op==RMG_KOP_MA)
    {
        if(!(d1>0.0f))
        {
            ks[RMG_KS_DONE] = 2.0f;
            ks[RMG_KS_RUN] = 0.0f;
            return;
        }
        const float alpha = d2/d1;
        ks[RMG_KS_QO] = ks[RMG_KS_QQ];
        ks[RMG_KS_QQ] = d1;
        ks[RMG_KS_CX] = 1.0f; ks[RMG_KS_CX+1] = alpha; ks[RMG_KS_CX+2] = 0.0f;
        //  r = r - alpha v (r = f in the first iteration)
        if(K.first!=0)
        {
            ks[RMG_KS_CR] = 0.0f; ks[RMG_KS_CR+1] = 1.0f; ks[RMG_KS_CR+2] = -alpha;
        }
        else
        {
            ks[RMG_KS_CR] = 1.0f; ks[RMG_KS_CR+1] = -alpha; ks[RMG_KS_CR+2] = 0.0f;
        }
        return;
    }

    if(K.op==RMG_KOP_MR)
    {
        const float rn = rmg_sqrt(d1>0.0f ? d1 : 0.0f);
        const float ro = ks[RMG_KS_RN];
        ks[RMG_KS_IT] = ks[RMG_KS_IT] + 1.0f;
        ks[RMG_KS_RN] = rn;
        if(!(rn/ks[RMG_KS_BN]>ks[RMG_KS_TOL] && ks[RMG_KS_IT]<ks[RMG_KS_MAXIT]))
        ks[RMG_KS_DONE] = 1.0f;
        //  no way on: the caller has the other method
        else if(!(rn<0.98f*ro))
        ks[RMG_KS_DONE] = 2.0f;
        if(ks[RMG_KS_DONE]!=0.0f)
        ks[RMG_KS_RUN] = 0.0f;
        return;
    }
}

//  the step K.op and, with K.pad 1, the start of the next iteration (RMG_KOP_BEGIN) after it, in one work item (k_kred: the
//  sums of rmg_ksum, a barrier and this in one launch)
inline void rmg_kstep2(const rmg_kp K, device float *ks)
{
    rmg_kstep(K,ks);
    if(K.pad==1)
    {
        rmg_kp Q = K;
        Q.op = RMG_KOP_BEGIN;
        rmg_kstep(Q,ks);
    }
}

//  rmg_axpy3 with c0, c1, c2 the scalars ks[V.ks ..]
inline void rmg_axpy3k(const rmg_vp V, unsigned t, device float *w,
                       const device float *a, const device float *b, const device float *ks)
{
    const int q = int(t);
    if(q>=V.n)
    return;
    const float c0 = ks[V.ks], c1 = ks[V.ks+1], c2 = ks[V.ks+2];
    float s = c1*a[q] + c2*b[q];
    if(c0!=0.0f)
    s += c0*w[q];
    w[q] = s;
}

//  rmg_axpy3_dot with c0, c1, c2 the scalars ks[V.ks ..]
inline void rmg_axpy3k_dot(const rmg_vp V, unsigned t, device float *w,
                           const device float *a, const device float *b,
                           const device float *h, device float *part, const device float *ks)
{
    const int g = V.g;
    const float c0 = ks[V.ks], c1 = ks[V.ks+1], c2 = ks[V.ks+2];
    float s1 = 0.0f, s2 = 0.0f;
    for(int q=int(t); q<V.n; q+=g)
    {
        float s = c1*a[q] + c2*b[q];
        if(c0!=0.0f)
        s += c0*w[q];
        w[q] = s;
        s1 += s*s;
        s2 += s*h[q];
    }
    part[t] = s1;
    part[g+int(t)] = s2;
}


//  ------------------------ the outer iteration in double-float (N 28)
//  BiCGStab of reefmg_core::solve on level 0, with the exact operator: a value
//  is a pair of floats h + l, |l| <= ulp(h)/2 (about 48 bits; Dekker, Knuth).
//  The products with the operator, x, the residual and A of the preconditioned
//  directions are double-float; the directions themselves and everything the
//  V-cycle reads or writes are single, as the CPU path rounds them (the
//  V-cycle is single precision anyway); the dot products are double-float
//  sums of the single-precision products of the leading parts - enough for
//  the scalars and the convergence test, which need a few digits, not 48 bits.
//  The operator, as reefmg::fine_apply: act 1 the stored rows (rmg_array
//  RMG_P..RMG_B, their low parts RMG_PL..RMG_BL), act 2 a regular FNPF column
//  from its column data (mc, ml and their low parts mcl, mll; the formula of
//  reefmg.cpp mf_column), act 0 zero.
//  These must be compiled without fast math: the error terms of rmg_two_sum
//  are zero for any reassociating compiler (reefmg_device_metal.cpp builds
//  them into a library of their own, with fast math off).
//  Every kernel is one work item of g (RMG_DOTG), at the entries t, t+g, ...
//  of the level (halo and padding included, zero in every vector), as
//  rmg_dot2; the partial sums go to part[t] and part[g+t], double-float.
struct rmg_df
{
    float h, l;
};

struct rmg_dfp
{
    int nx, ny, nz, hh, si, sk;
    int n;            // entries of the level
    int g;            // work items (RMG_DOTG)
    int mode;
    float ah, al;     // the scalars of the update: alpha (or beta) ...
    float bh, bl;     // ... and omega, in double-float
    int sc;           // 1: the scalars (and the mode of rmg_df_xr) from the scalar area of outer_df_gpu instead
    int pad;
};

inline rmg_df rmg_dfv(float h, float l)
{
    rmg_df r;
    r.h = h;
    r.l = l;
    return r;
}

//  s + e = a + b exactly
inline rmg_df rmg_two_sum(float a, float b)
{
    const float s = a + b;
    const float bb = s - a;
    const float e = (a - (s - bb)) + (b - bb);
    return rmg_dfv(s,e);
}

//  the same for |a| >= |b|
inline rmg_df rmg_quick_two_sum(float a, float b)
{
    const float s = a + b;
    const float e = b - (s - a);
    return rmg_dfv(s,e);
}

//  p + e = a b exactly
inline rmg_df rmg_two_prod(float a, float b)
{
    const float p = a*b;
    const float e = rmg_fma(a,b,-p);
    return rmg_dfv(p,e);
}

inline rmg_df rmg_df_add(const rmg_df a, const rmg_df b)
{
    rmg_df s = rmg_two_sum(a.h,b.h);
    const rmg_df t = rmg_two_sum(a.l,b.l);
    s.l += t.h;
    s = rmg_quick_two_sum(s.h,s.l);
    s.l += t.l;
    return rmg_quick_two_sum(s.h,s.l);
}

inline rmg_df rmg_df_sub(const rmg_df a, const rmg_df b)
{
    return rmg_df_add(a,rmg_dfv(-b.h,-b.l));
}

inline rmg_df rmg_df_mul(const rmg_df a, const rmg_df b)
{
    rmg_df p = rmg_two_prod(a.h,b.h);
    p.l += a.h*b.l + a.l*b.h;
    return rmg_quick_two_sum(p.h,p.l);
}

inline rmg_df rmg_df_mulf(const rmg_df a, float b)
{
    rmg_df p = rmg_two_prod(a.h,b);
    p.l += a.l*b;
    return rmg_quick_two_sum(p.h,p.l);
}

//  s += a b: the product exact, its leading part added by two_sum, the error terms
//  collected in s.l without renormalising (a partial sum; the host adds h + l in double)
inline rmg_df rmg_df_acc(const rmg_df s, float a, float b)
{
    const rmg_df p = rmg_two_prod(a,b);
    const rmg_df t = rmg_two_sum(s.h,p.h);
    return rmg_dfv(t.h,s.l + (t.l + p.l));
}

//  a / b: the quotient of the leading parts, corrected once by the remainder
inline rmg_df rmg_df_div(const rmg_df a, const rmg_df b)
{
    const float q1 = a.h/b.h;
    const rmg_df r = rmg_df_sub(a,rmg_df_mulf(b,q1));
    const float q2 = r.h/b.h;
    return rmg_quick_two_sum(q1,q2);
}

//  a > b
inline bool rmg_df_gt(const rmg_df a, const rmg_df b)
{
    return a.h>b.h || (a.h==b.h && a.l>b.l);
}

//  ---------------------------------------- the outer BiCGStab with its scalars on the device
//  reefmg_device::outer_df_gpu: the scalars of reefmg_device::outer_df in double-float (pairs h, l) and the state
//  of the iteration in a scalar area after the partial sums of RMG_DD; the gate of the kernels of the iteration
//  (RMG_DFS_RUN while it goes on, RMG_DFS_RUN2 while its second half does) as in krylov_gpu. rmg_df_step: one
//  threadgroup; the partial sums of the last kernel (part[t] and part[g+t]) summed, then one step of the scalar
//  arithmetic of outer_df (op). The stop test |r| / |b| > tol as |r|^2 / |b|^2 > tol^2.
enum {RMG_DFS_RUN=0, RMG_DFS_RUN2, RMG_DFS_DONE, RMG_DFS_IT, RMG_DFS_HALF, RMG_DFS_MAXIT,
      RMG_DFS_RHO=8, RMG_DFS_RHO1=10, RMG_DFS_ALPHA=12, RMG_DFS_OMEGA=14, RMG_DFS_BETA=16, RMG_DFS_BN2=18,
      RMG_DFS_RN2=20, RMG_DFS_SN2=22, RMG_DFS_TOL2=24, RMG_DFS_R02=26, RMG_DFS_N=32};
enum {RMG_DFOP_INIT=0, RMG_DFOP_BEGIN, RMG_DFOP_ALPHA, RMG_DFOP_S, RMG_DFOP_OMEGA, RMG_DFOP_R};

struct rmg_dfk
{
    int op, first, g, tolrel;   // tolrel: the tolerance relative to the first residual (outer_df's tol < 0)
    float th, tl, maxit, pad;   // the tolerance in double-float
};

inline rmg_df rmg_dfs_get(const device float *s, int k)
{
    return rmg_dfv(s[k],s[k+1]);
}

inline void rmg_dfs_set(device float *s, int k, const rmg_df v)
{
    s[k] = v.h;
    s[k+1] = v.l;
}

inline void rmg_df_step(constant rmg_dfk &K, unsigned tid, unsigned tg, const device rmg_df *part, device float *s,
                        threadgroup rmg_df *sh)
{
    const rmg_df z = rmg_dfv(0.0f,0.0f);
    rmg_df d1 = z, d2 = z;

    if(K.op!=RMG_DFOP_BEGIN)
    {
        rmg_df a1 = z, a2 = z;
        for(int t=int(tid); t<K.g; t+=int(tg))
        {
            a1 = rmg_df_add(a1,part[t]);
            a2 = rmg_df_add(a2,part[K.g+t]);
        }
        sh[tid] = a1;
        sh[tg+tid] = a2;
        rmg_tbarrier();
        if(tid!=0u)
        return;
        for(int t=0; t<int(tg); ++t)
        {
            d1 = rmg_df_add(d1,sh[t]);
            d2 = rmg_df_add(d2,sh[int(tg)+t]);
        }
    }
    else
    if(tid!=0u)
    return;

    const rmg_df one = rmg_dfv(1.0f,0.0f);

    if(K.op==RMG_DFOP_INIT)
    {
        // d1 = (b,b), d2 = (r,r) of rmg_df_resid
        rmg_dfs_set(s,RMG_DFS_BN2,d1);
        rmg_dfs_set(s,RMG_DFS_RN2,d2);
        rmg_dfs_set(s,RMG_DFS_R02,d2);
        rmg_dfs_set(s,RMG_DFS_RHO,one);
        rmg_dfs_set(s,RMG_DFS_RHO1,d2);
        rmg_dfs_set(s,RMG_DFS_ALPHA,one);
        rmg_dfs_set(s,RMG_DFS_OMEGA,one);
        rmg_dfs_set(s,RMG_DFS_BETA,z);
        rmg_dfs_set(s,RMG_DFS_SN2,z);
        const rmg_df tol = rmg_dfv(K.th,K.tl);
        rmg_df t2 = rmg_df_mul(tol,tol);
        if(K.tolrel!=0 && d1.h>0.0f)
        t2 = rmg_df_mul(t2,rmg_df_div(d2,d1));
        rmg_dfs_set(s,RMG_DFS_TOL2,t2);
        s[RMG_DFS_IT] = 0.0f;
        s[RMG_DFS_MAXIT] = K.maxit;
        s[RMG_DFS_HALF] = 0.0f;
        s[RMG_DFS_RUN] = 0.0f;
        s[RMG_DFS_RUN2] = 0.0f;
        s[RMG_DFS_DONE] = d1.h>0.0f ? 0.0f : 3.0f;
        return;
    }

    if(K.op==RMG_DFOP_BEGIN)
    {
        s[RMG_DFS_RUN] = 0.0f;
        s[RMG_DFS_RUN2] = 0.0f;
        if(s[RMG_DFS_DONE]!=0.0f)
        return;
        const rmg_df q = rmg_df_div(rmg_dfs_get(s,RMG_DFS_RN2),rmg_dfs_get(s,RMG_DFS_BN2));
        if(!(rmg_df_gt(q,rmg_dfs_get(s,RMG_DFS_TOL2)) && s[RMG_DFS_IT]<s[RMG_DFS_MAXIT]))
        {
            s[RMG_DFS_DONE] = 1.0f;
            return;
        }
        const rmg_df rho1 = rmg_dfs_get(s,RMG_DFS_RHO1);
        if(rho1.h==0.0f)
        {
            s[RMG_DFS_DONE] = 2.0f;
            return;
        }
        if(K.first==0)
        {
            const rmg_df beta = rmg_df_mul(rmg_df_div(rho1,rmg_dfs_get(s,RMG_DFS_RHO)),
                                           rmg_df_div(rmg_dfs_get(s,RMG_DFS_ALPHA),rmg_dfs_get(s,RMG_DFS_OMEGA)));
            rmg_dfs_set(s,RMG_DFS_BETA,beta);
        }
        rmg_dfs_set(s,RMG_DFS_RHO,rho1);
        s[RMG_DFS_HALF] = 0.0f;
        s[RMG_DFS_RUN] = 1.0f;
        s[RMG_DFS_RUN2] = 1.0f;
        return;
    }

    if(s[RMG_DFS_RUN]==0.0f)
    return;

    if(K.op==RMG_DFOP_ALPHA)
    {
        // d1 = (rhat, v)
        if(d1.h==0.0f)
        {
            s[RMG_DFS_DONE] = 2.0f;
            s[RMG_DFS_RUN] = 0.0f;
            s[RMG_DFS_RUN2] = 0.0f;
            return;
        }
        rmg_dfs_set(s,RMG_DFS_ALPHA,rmg_df_div(rmg_dfs_get(s,RMG_DFS_RHO),d1));
        return;
    }

    if(K.op==RMG_DFOP_S)
    {
        // d1 = (s,s): converged with s, the second half is left out and x += alpha y only
        rmg_dfs_set(s,RMG_DFS_SN2,d1);
        if(!rmg_df_gt(rmg_df_div(d1,rmg_dfs_get(s,RMG_DFS_BN2)),rmg_dfs_get(s,RMG_DFS_TOL2)))
        {
            s[RMG_DFS_HALF] = 1.0f;
            s[RMG_DFS_RUN2] = 0.0f;
        }
        return;
    }

    if(K.op==RMG_DFOP_OMEGA)
    {
        // d1 = (t,t), d2 = (t,s)
        if(s[RMG_DFS_HALF]==0.0f)
        rmg_dfs_set(s,RMG_DFS_OMEGA,d1.h>0.0f ? rmg_df_div(d2,d1) : z);
        return;
    }

    if(K.op==RMG_DFOP_R)
    {
        // d1 = (r,r), d2 = (rhat, r)
        s[RMG_DFS_IT] += 1.0f;
        if(s[RMG_DFS_HALF]!=0.0f)
        {
            rmg_dfs_set(s,RMG_DFS_RN2,rmg_dfs_get(s,RMG_DFS_SN2));
            s[RMG_DFS_DONE] = 1.0f;
            return;
        }
        rmg_dfs_set(s,RMG_DFS_RN2,d1);
        rmg_dfs_set(s,RMG_DFS_RHO1,d2);
        if(s[RMG_DFS_OMEGA]==0.0f)
        {
            s[RMG_DFS_DONE] = 2.0f;
            return;
        }
        // the stop test of the next BEGIN, here: the host sees a converged solve at the sync after the
        // iteration that converged it, and the iterations queued after it are gated from their start
        if(!(rmg_df_gt(rmg_df_div(d1,rmg_dfs_get(s,RMG_DFS_BN2)),rmg_dfs_get(s,RMG_DFS_TOL2))
             && s[RMG_DFS_IT]<s[RMG_DFS_MAXIT]))
        s[RMG_DFS_DONE] = 1.0f;
    }
}

//  the same cheap arithmetic for the rows of rmg_df_cellrow: a + b and a b with one
//  quick_two_sum each (error relative to |a| + |b|, |a b|: about 2^-46)
inline rmg_df rmg_df_adds(const rmg_df a, const rmg_df b)
{
    const rmg_df t = rmg_two_sum(a.h,b.h);
    return rmg_quick_two_sum(t.h,t.l + (a.l + b.l));
}

inline rmg_df rmg_df_muls(const rmg_df a, const rmg_df b)
{
    const float p = a.h*b.h;
    float e = rmg_fma(a.h,b.h,-p);
    e = rmg_fma(a.h,b.l,e);
    e = rmg_fma(a.l,b.h,e);
    return rmg_quick_two_sum(p,e);
}

//  a row as a sum of terms: the leading parts summed by two_sum into S.h, every error
//  term into S.l, one renormalisation at the end (rmg_df_end)
//  S += c x, c and x double-float (x.l may be unnormalised)
inline rmg_df rmg_df_term(const rmg_df S, const rmg_df c, const rmg_df x)
{
    const float p = c.h*x.h;
    float e = rmg_fma(c.h,x.h,-p);
    e = rmg_fma(c.h,x.l,e);
    e = rmg_fma(c.l,x.h,e);
    const rmg_df t = rmg_two_sum(S.h,p);
    return rmg_dfv(t.h,S.l + (t.l + e));
}

inline rmg_df rmg_df_end(const rmg_df S)
{
    return rmg_quick_two_sum(S.h,S.l);
}

//  a - b of two double-float values, exact leading part, not renormalised
inline rmg_df rmg_df_diff(const rmg_df a, const rmg_df b)
{
    const rmg_df t = rmg_two_sum(a.h,-b.h);
    return rmg_dfv(t.h,t.l + (a.l - b.l));
}

//  the entries t, t+g, t+2g, ... of a work item without a division per entry: q = k sk +
//  i1 si + w, advanced by g = gi si + gw (sk = (nx+2) si, rmg_layout)
struct rmg_dfit
{
    int q, k, i1, w, gi, gw;
};

inline rmg_dfit rmg_dfit_start(const rmg_dfp P, int t)
{
    rmg_dfit it;
    it.q = t;
    it.k = t / P.sk;
    const int r = t - it.k*P.sk;
    it.i1 = r / P.si;
    it.w = r - it.i1*P.si;
    it.gi = P.g / P.si;
    it.gw = P.g - it.gi*P.si;
    return it;
}

inline rmg_dfit rmg_dfit_next(const rmg_dfp P, rmg_dfit it)
{
    it.q += P.g;
    it.w += it.gw;
    it.i1 += it.gi;
    if(it.w>=P.si)
    {
        it.w -= P.si;
        ++it.i1;
    }
    while(it.i1>=P.nx+2)
    {
        it.i1 -= P.nx+2;
        ++it.k;
    }
    return it;
}

//  the cell of the entry; ok false for the halo and the padding
inline rmg_ijk rmg_dfit_cell(const rmg_dfp P, const rmg_dfit it)
{
    rmg_ijk x;
    x.k = it.k;
    x.c = (it.w>=P.hh) ? 1 : 0;
    const int m = it.w - x.c*P.hh;
    x.i = it.i1 - 1;
    x.b = (x.c + x.i + 1) & 1;
    x.j = 2*m + x.b - 1;
    x.ok = (x.i>=0 && x.i<P.nx && x.j>=0 && x.j<P.ny && x.k<P.nz);
    return x;
}

//  plane c of the column data at the column's place qc
inline rmg_df rmg_dfc(const device float *mc, const device float *mcl, int c, int sk, int qc)
{
    return rmg_dfv(mc[c*sk+qc],mcl[c*sk+qc]);
}

//  The operator kernels walk whole columns: work item t takes the columns t, t+g, ... of
//  the plane (rmg_dfit over the first sk entries) and goes up each column, x0, xp, xm in
//  registers and a regular column's data (RMG_MC, RMG_MCL) read once for all its layers - not
//  once per layer, which costs about 80 bytes per cell (the 20 planes of a regular column
//  do not stay in the cache between the layers when the grid is walked plane by plane).

//  the per-column data of a regular column (act 2) for the layers k >= 1, double-float
struct rmg_dfcol
{
    rmg_df mn, ms, mw, me, hxy, g, d, e, a, b;
};

inline rmg_dfcol rmg_dfcol_load(const device float *mc, const device float *mcl, int sk, int qc)
{
    rmg_dfcol C;
    C.mn = rmg_dfc(mc,mcl,0,sk,qc);
    C.ms = rmg_dfc(mc,mcl,1,sk,qc);
    C.mw = rmg_dfc(mc,mcl,2,sk,qc);
    C.me = rmg_dfc(mc,mcl,3,sk,qc);
    C.hxy = rmg_dfc(mc,mcl,4,sk,qc);
    C.g = rmg_dfc(mc,mcl,5,sk,qc);
    C.d = rmg_dfc(mc,mcl,6,sk,qc);
    C.e = rmg_dfc(mc,mcl,7,sk,qc);
    C.a = rmg_dfc(mc,mcl,8,sk,qc);
    C.b = rmg_dfc(mc,mcl,9,sk,qc);
    return C;
}

inline rmg_dfcol rmg_dfcol_zero()
{
    rmg_dfcol C;
    const rmg_df z = rmg_dfv(0.0f,0.0f);
    C.mn = z; C.ms = z; C.mw = z; C.me = z; C.hxy = z;
    C.g = z; C.d = z; C.e = z; C.a = z; C.b = z;
    return C;
}

//  (A x) of the active cell q (layer k, column place qc) from its operand values, double-float:
//  a sum of exact products (rmg_df_term) renormalised once; act 1 the stored rows and their
//  low parts, act 2 a regular column in the difference form of mf_column (its coefficients
//  s2, sxx, s2 A, s2 B, sxx C with rmg_df_adds, rmg_df_muls), the bed layer from planes 10..15
inline rmg_df rmg_df_cellrow(const rmg_dfp P, int a, int k, int q, int qc,
                             const rmg_df x0, const rmg_df xn, const rmg_df xs,
                             const rmg_df xw, const rmg_df xe, const rmg_df xp, const rmg_df xm,
                             const device float *cp, const device float *cn,
                             const device float *cs, const device float *cw,
                             const device float *ce, const device float *ct,
                             const device float *cb,
                             const device float *lp, const device float *ln,
                             const device float *ls, const device float *lw,
                             const device float *le, const device float *lt,
                             const device float *lb,
                             const rmg_dfcol C,
                             const device float *mc, const device float *mcl,
                             const device float *ml, const device float *mll)
{
    rmg_df S = rmg_dfv(0.0f,0.0f);
    const bool top = (k==P.nz-1), bed = (k==0);
    if(a==1)
    {
        S = rmg_df_term(S,rmg_dfv(cp[q],lp[q]),x0);
        S = rmg_df_term(S,rmg_dfv(cn[q],ln[q]),xn);
        S = rmg_df_term(S,rmg_dfv(cs[q],ls[q]),xs);
        S = rmg_df_term(S,rmg_dfv(cw[q],lw[q]),xw);
        S = rmg_df_term(S,rmg_dfv(ce[q],le[q]),xe);
        if(!top)
        S = rmg_df_term(S,rmg_dfv(ct[q],lt[q]),xp);
        if(!bed)
        S = rmg_df_term(S,rmg_dfv(cb[q],lb[q]),xm);
        return rmg_df_end(S);
    }
    const int sk = P.sk;
    if(bed)
    {
        S = rmg_df_term(S,rmg_dfc(mc,mcl,10,sk,qc),x0);
        S = rmg_df_term(S,rmg_dfc(mc,mcl,11,sk,qc),xn);
        S = rmg_df_term(S,rmg_dfc(mc,mcl,12,sk,qc),xs);
        S = rmg_df_term(S,rmg_dfc(mc,mcl,13,sk,qc),xw);
        S = rmg_df_term(S,rmg_dfc(mc,mcl,14,sk,qc),xe);
        if(!top)
        S = rmg_df_term(S,rmg_dfc(mc,mcl,15,sk,qc),xp);
        return rmg_df_end(S);
    }
    const int nz = P.nz;
    const rmg_df s = rmg_dfv(ml[k],mll[k]);
    const rmg_df s2 = rmg_df_adds(C.g,rmg_df_muls(s,rmg_df_adds(C.d,rmg_df_muls(s,C.e))));
    const rmg_df sxx = rmg_df_adds(C.a,rmg_df_muls(s,C.b));
    const rmg_df s2A = rmg_df_muls(s2,rmg_dfv(ml[nz+k],mll[nz+k]));
    const rmg_df s2B = rmg_df_muls(s2,rmg_dfv(ml[2*nz+k],mll[2*nz+k]));
    const rmg_df sC = rmg_df_muls(sxx,rmg_dfv(ml[3*nz+k],mll[3*nz+k]));

    //  hxy x0 + mn xn + ms xs + mw xw + me xe
    S = rmg_df_term(S,C.hxy,x0);
    S = rmg_df_term(S,C.mn,xn);
    S = rmg_df_term(S,C.ms,xs);
    S = rmg_df_term(S,C.mw,xw);
    S = rmg_df_term(S,C.me,xe);
    //  + s2 (A (x0 - xp) + B (x0 - xm)) - sxx C (xp - xm); at the top xp = 0
    S = rmg_df_term(S,s2A,rmg_df_diff(x0,xp));
    S = rmg_df_term(S,s2B,rmg_df_diff(x0,xm));
    S = rmg_df_term(S,rmg_dfv(-sC.h,-sC.l),rmg_df_diff(xp,xm));
    //  the Robin top row (see rmg_mf_row)
    if(top)
    {
        const rmg_df rp = rmg_dfc(mc,mcl,16,sk,qc);
        const rmg_df rb = rmg_dfc(mc,mcl,17,sk,qc);
        if(rp.h!=0.0f || rb.h!=0.0f)
        {
            S = rmg_df_term(S,rp,x0);
            S = rmg_df_term(S,rb,xm);
        }
    }
    return rmg_df_end(S);
}

//  the Robin top row of a regular column: the couplings to the layers k-2 and k-3 (planes 18 and 19 of the column
//  data, the 5-point stencil of the vertical derivative at the surface), added to the row y of the top cell
inline rmg_df rmg_df_robx(const rmg_df y, const device float *mc, const device float *mcl, int sk, int qc,
                          const rmg_df x2, const rmg_df x3)
{
    const rmg_df r3 = rmg_dfc(mc,mcl,18,sk,qc);
    const rmg_df r4 = rmg_dfc(mc,mcl,19,sk,qc);
    if(r3.h==0.0f && r4.h==0.0f)
    return y;
    rmg_df S = y;
    S = rmg_df_term(S,r3,x2);
    S = rmg_df_term(S,r4,x3);
    return rmg_df_end(S);
}

//  r = b - A x, h = p = r in single precision; partial sums of (b,b) and (r,r)
inline void rmg_df_resid(const rmg_dfp P, unsigned t,
                         const device rmg_df *b, const device rmg_df *x, device rmg_df *r,
                         device float *h, device float *p, const device unsigned char *act,
                         const device float *cp, const device float *cn,
                         const device float *cs, const device float *cw,
                         const device float *ce, const device float *ct,
                         const device float *cb,
                         const device float *lp, const device float *ln,
                         const device float *ls, const device float *lw,
                         const device float *le, const device float *lt,
                         const device float *lb,
                         const device float *mc, const device float *mcl,
                         const device float *ml, const device float *mll,
                         device rmg_df *part)
{
    const rmg_df z = rmg_dfv(0.0f,0.0f);
    rmg_df s1 = z, s2 = z;
    for(rmg_dfit it=rmg_dfit_start(P,int(t)); it.q<P.sk; it=rmg_dfit_next(P,it))
    {
        const rmg_ijk c = rmg_dfit_cell(P,it);
        if(!c.ok)
        continue;
        const int qc = it.q;
        const int o = (1-2*c.c)*P.hh;
        const int dn = P.si+o, ds = o-P.si, dw = o+c.b, de = o+c.b-1;
        rmg_dfcol C = rmg_dfcol_zero();
        bool have = false;
        rmg_df xm = z, x0 = x[qc];
        for(int k=0; k<P.nz; ++k)
        {
            const int q = qc + k*P.sk;
            const rmg_df xp = (k<P.nz-1) ? x[q+P.sk] : z;
            const int a = act[q];
            rmg_df y = z;
            if(a!=0)
            {
                if(a==2 && !have)
                {
                    C = rmg_dfcol_load(mc,mcl,P.sk,qc);
                    have = true;
                }
                y = rmg_df_cellrow(P,a,k,q,qc,x0,x[q+dn],x[q+ds],x[q+dw],x[q+de],xp,xm,
                                   cp,cn,cs,cw,ce,ct,cb,lp,ln,ls,lw,le,lt,lb,C,mc,mcl,ml,mll);
                if(a==2 && k==P.nz-1 && k>=2)
                y = rmg_df_robx(y,mc,mcl,P.sk,qc,x[q-2*P.sk],k>=3 ? x[q-3*P.sk] : z);
            }
            const rmg_df bq = b[q];
            const rmg_df rq = rmg_df_sub(bq,y);
            r[q] = rq;
            h[q] = rq.h;
            p[q] = rq.h;
            s1 = rmg_df_acc(s1,bq.h,bq.h);
            s2 = rmg_df_acc(s2,rq.h,rq.h);
            xm = x0;
            x0 = xp;
        }
    }
    part[t] = s1;
    part[P.g+int(t)] = s2;
}

//  y = A u for a single-precision u; partial sums of (y,h) (mode 0) or of
//  (y,y) and (y,s) (mode 1, s double-float)
inline void rmg_df_apply(const rmg_dfp P, unsigned t,
                         const device float *u, device rmg_df *y,
                         const device float *h, const device rmg_df *s,
                         const device unsigned char *act,
                         const device float *cp, const device float *cn,
                         const device float *cs, const device float *cw,
                         const device float *ce, const device float *ct,
                         const device float *cb,
                         const device float *lp, const device float *ln,
                         const device float *ls, const device float *lw,
                         const device float *le, const device float *lt,
                         const device float *lb,
                         const device float *mc, const device float *mcl,
                         const device float *ml, const device float *mll,
                         device rmg_df *part)
{
    const rmg_df z = rmg_dfv(0.0f,0.0f);
    rmg_df s1 = z, s2 = z;
    for(rmg_dfit it=rmg_dfit_start(P,int(t)); it.q<P.sk; it=rmg_dfit_next(P,it))
    {
        const rmg_ijk c = rmg_dfit_cell(P,it);
        if(!c.ok)
        continue;
        const int qc = it.q;
        const int o = (1-2*c.c)*P.hh;
        const int dn = P.si+o, ds = o-P.si, dw = o+c.b, de = o+c.b-1;
        rmg_dfcol C = rmg_dfcol_zero();
        bool have = false;
        float xm = 0.0f, x0 = u[qc];
        for(int k=0; k<P.nz; ++k)
        {
            const int q = qc + k*P.sk;
            const float xp = (k<P.nz-1) ? u[q+P.sk] : 0.0f;
            const int a = act[q];
            rmg_df v = z;
            if(a!=0)
            {
                if(a==2 && !have)
                {
                    C = rmg_dfcol_load(mc,mcl,P.sk,qc);
                    have = true;
                }
                v = rmg_df_cellrow(P,a,k,q,qc,rmg_dfv(x0,0.0f),rmg_dfv(u[q+dn],0.0f),rmg_dfv(u[q+ds],0.0f),
                                   rmg_dfv(u[q+dw],0.0f),rmg_dfv(u[q+de],0.0f),rmg_dfv(xp,0.0f),rmg_dfv(xm,0.0f),
                                   cp,cn,cs,cw,ce,ct,cb,lp,ln,ls,lw,le,lt,lb,C,mc,mcl,ml,mll);
                if(a==2 && k==P.nz-1 && k>=2)
                v = rmg_df_robx(v,mc,mcl,P.sk,qc,rmg_dfv(u[q-2*P.sk],0.0f),rmg_dfv(k>=3 ? u[q-3*P.sk] : 0.0f,0.0f));
            }
            y[q] = v;
            if(P.mode==0)
            s1 = rmg_df_acc(s1,v.h,h[q]);
            else
            {
                s1 = rmg_df_acc(s1,v.h,v.h);
                s2 = rmg_df_acc(s2,v.h,s[q].h);
            }
            xm = x0;
            x0 = xp;
        }
    }
    part[t] = s1;
    part[P.g+int(t)] = s2;
}

//  s = r - alpha v in place of r, its single-precision copy s1; partial sum of (s,s)
inline void rmg_df_supd(const rmg_dfp P, unsigned t,
                        device rmg_df *r, const device rmg_df *v, device float *s1,
                        device rmg_df *part, const device float *ks)
{
    const rmg_df al = P.sc!=0 ? rmg_dfs_get(ks,RMG_DFS_ALPHA) : rmg_dfv(P.ah,P.al);
    rmg_df a1 = rmg_dfv(0.0f,0.0f);
    for(int q=int(t); q<P.n; q+=P.g)
    {
        const rmg_df sq = rmg_df_sub(r[q],rmg_df_mul(al,v[q]));
        r[q] = sq;
        s1[q] = sq.h;
        a1 = rmg_df_acc(a1,sq.h,sq.h);
    }
    part[t] = a1;
    part[P.g+int(t)] = rmg_dfv(0.0f,0.0f);
}

//  mode 1: x += alpha y + omega z, r = s - omega t (s in r), partial sums of
//  (r,r) and (h,r); mode 0: x += alpha y only
inline void rmg_df_xr(const rmg_dfp P, unsigned t,
                      device rmg_df *x, const device float *y, const device float *z,
                      device rmg_df *r, const device rmg_df *tv, const device float *h,
                      device rmg_df *part, const device float *ks)
{
    // outer_df_gpu: the scalars and the mode (0 where s converged) from the scalar area
    const rmg_df al = P.sc!=0 ? rmg_dfs_get(ks,RMG_DFS_ALPHA) : rmg_dfv(P.ah,P.al);
    const rmg_df om = P.sc!=0 ? rmg_dfs_get(ks,RMG_DFS_OMEGA) : rmg_dfv(P.bh,P.bl);
    const int mode = P.sc!=0 ? (ks[RMG_DFS_HALF]!=0.0f ? 0 : 1) : P.mode;
    rmg_df a1 = rmg_dfv(0.0f,0.0f), a2 = rmg_dfv(0.0f,0.0f);
    for(int q=int(t); q<P.n; q+=P.g)
    {
        rmg_df xq = rmg_df_add(x[q],rmg_df_mulf(al,y[q]));
        if(mode!=0)
        {
            xq = rmg_df_add(xq,rmg_df_mulf(om,z[q]));
            const rmg_df rq = rmg_df_sub(r[q],rmg_df_mul(om,tv[q]));
            r[q] = rq;
            a1 = rmg_df_acc(a1,rq.h,rq.h);
            a2 = rmg_df_acc(a2,h[q],rq.h);
        }
        x[q] = xq;
    }
    part[t] = a1;
    part[P.g+int(t)] = a2;
}

//  p = r + beta (p - omega v), single precision from the leading parts
//  (beta in ah, omega in bh)
inline void rmg_df_p(const rmg_dfp P, unsigned t,
                     device float *p, const device rmg_df *r, const device rmg_df *v, const device float *ks)
{
    const float beta = P.sc!=0 ? ks[RMG_DFS_BETA] : P.ah;
    const float omega = P.sc!=0 ? ks[RMG_DFS_OMEGA] : P.bh;
    for(int q=int(t); q<P.n; q+=P.g)
    p[q] = r[q].h + beta*(p[q] - omega*v[q].h);
}

//  ------------------------------------------------------ the tiled smoothing
//  reefmg_device::cycle on one level with rx = ry = 2 in two launches instead of one per half-sweep:
//    mode 0  the pre-smoothing and the residual-restriction to the next level (k_smooth .. k_restrict)
//    mode 1  the prolongation and the post-smoothing (k_prolong, k_smooth ..)
//  One threadgroup per tile of TT x TT columns. Its threadgroup memory holds u of the tile and a halo of H
//  columns (W = TT + 2 H per side, every layer); every half-sweep is done in it, each on the columns whose
//  distance from the tile (|di| + |dj|) still lets the later half-sweeps and the residual see correct values
//  (half-sweep s of n: up to n-1-s, plus 1 for the residual), so the tile's own columns end as the sweeps
//  over the whole level leave them. The level is read from memory once and the tile written once, instead
//  of once per half-sweep. The same arithmetic per column as rmg_smooth_mf, rmg_smooth_h, rmg_smooth,
//  rmg_restrict_residual(_mf) and rmg_prolong: red-black line Gauss-Seidel does not read the old values of
//  the colour it smooths, so the order of the columns does not matter.
//  zero (mode 0): from u = 0 as reefmg_device::smooth's first half-sweep: the colour of half-sweep 0 keeps
//  the old u of the columns it does not smooth, the other colour (the j-halo too) is zero. The tile writes its
//  own columns (and in zero mode the zeroed j-halo at the ends of its rows) into another array than the one
//  it reads; the halo rows and columns of that array are not written (finite, and not coupled).
struct rmg_tile
{
    rmg_lp P;       // the level
    rmg_tp T;       // the level and the next coarser one
    int W, TT, H;   // region side, tile side, halo
    int n;          // half-sweeps
    int col;        // bit s: the colour of half-sweep s
    int zero;
    int mode;
    int mf;         // level 0, N 27: 1 the regular columns smoothed from their column data, 2 their residual too
};

//  the bilinear correction of rmg_prolong at fine cell (i,j,k)
inline float rmg_prolong_at(const rmg_tp T, int i, int j, int k, const device float *cu)
{
    int I = i, Ia = i, J = j, Ja = j;
    float wx = 1.0f, wy = 1.0f;

    if(T.rx==2)
    {
        I = i >> 1;
        Ia = (i&1) ? I+1 : I-1;
        wx = 0.75f;
    }
    if(T.ry==2)
    {
        J = j >> 1;
        Ja = (j&1) ? J+1 : J-1;
        wy = 0.75f;
    }
    Ia = Ia<0 ? 0 : (Ia>T.cnx-1 ? T.cnx-1 : Ia);
    Ja = Ja<0 ? 0 : (Ja>T.cny-1 ? T.cny-1 : Ja);

    const float w00 = wx*wy, w10 = (1.0f-wx)*wy, w01 = wx*(1.0f-wy), w11 = (1.0f-wx)*(1.0f-wy);

    const int bI  = k*T.csk + (I +1)*T.csi;
    const int bIa = k*T.csk + (Ia+1)*T.csi;
    const int pJ  = (J +1)>>1, pJa = (Ja+1)>>1;

    const float c00 = cu[bI  + ((I +J )&1)*T.chh + pJ ];
    const float c10 = cu[bIa + ((Ia+J )&1)*T.chh + pJ ];
    const float c01 = cu[bI  + ((I +Ja)&1)*T.chh + pJa];
    const float c11 = cu[bIa + ((Ia+Ja)&1)*T.chh + pJa];

    return w00*c00 + w10*c10 + w01*c01 + w11*c11;
}

//  the distance |di| + |dj| of column (i,j) from the tile at (i0,j0)
inline int rmg_tile_dist(int i, int j, int i0, int j0, int tt)
{
    const int di = i<i0 ? i0-i : (i>i0+tt-1 ? i-(i0+tt-1) : 0);
    const int dj = j<j0 ? j0-j : (j>j0+tt-1 ? j-(j0+tt-1) : 0);
    return di + dj;
}

//  one column (i,j) at place t0 of the region, the smoothing of rmg_smooth_mf / _h / rmg_smooth on U;
//  the neighbours i+1, i-1, j+1, j-1 at t0+W, t0-W, t0+1, t0-1
inline void rmg_tile_column(constant rmg_tile &X, int i, int j, int t0, int zero,
                            threadgroup float *U, const device float *f,
                            const device rmg_h *an, const device rmg_h *as,
                            const device rmg_h *aw, const device rmg_h *ae,
                            const device rmg_h *ab, const device rmg_h *hc,
                            const device float *cti, const device unsigned char *act,
                            const device float *cn, const device float *cs,
                            const device float *cw, const device float *ce,
                            const device float *cb, const device float *ctc,
                            const device float *mc, const device float *ml)
{
    const rmg_lp P = X.P;
    const int sk = P.sk, nz = P.nz, W = X.W, R = X.W*X.W;
    const int q0 = rmg_q(i,j,0,P.hh,P.si,sk);

    if(X.mf!=0 && nz<=64 && mc[4*sk+q0]>0.0f)
    {
        float tc[64];
        float tcp = 0.0f, prev = 0.0f;
        for(int k=0; k<nz; ++k)
        {
            const int q = q0 + k*sk, t = t0 + k*R;
            const rmg_c7 c = rmg_mf_row(mc,ml,q0,sk,k,nz);
            const float inv = (k==0) ? 1.0f/c.p : 1.0f/(c.p - c.b*tcp);
            tcp = c.t*inv;
            tc[k] = tcp;
            float r = f[q];
            if(zero==0)
            r -= c.n*U[t+W] + c.s*U[t-W] + c.w*U[t+1] + c.e*U[t-1];
            if(k>0)
            r -= c.b*prev;
            r *= inv;
            U[t] = r;
            prev = r;
        }

        for(int k=nz-2; k>=0; --k)
        {
            const int t = t0 + k*R;
            U[t] -= tc[k]*U[t+R];
        }
        return;
    }

    bool any = false;
    for(int k=0; k<nz; ++k)
    if(act[q0+k*sk]!=0)
    {
        any = true;
        break;
    }
    if(!any)
    {
        if(zero!=0)
        for(int k=0; k<nz; ++k)
        U[t0+k*R] = 0.0f;
        return;
    }

    float prev = 0.0f;
    if(P.h16!=0)
    {
        for(int k=0; k<nz; ++k)
        {
            const int q = q0 + k*sk, t = t0 + k*R;
            float r = f[q]*cti[q];
            if(zero==0)
            r -= rmg_hf(an[q])*U[t+W] + rmg_hf(as[q])*U[t-W] + rmg_hf(aw[q])*U[t+1] + rmg_hf(ae[q])*U[t-1];
            if(k>0)
            r -= rmg_hf(ab[q])*prev;
            U[t] = r;
            prev = r;
        }

        for(int k=nz-2; k>=0; --k)
        {
            const int q = q0 + k*sk, t = t0 + k*R;
            U[t] -= rmg_hf(hc[q])*U[t+R];
        }
        return;
    }

    for(int k=0; k<nz; ++k)
    {
        const int q = q0 + k*sk, t = t0 + k*R;
        float r = f[q];
        if(zero==0)
        r -= cn[q]*U[t+W] + cs[q]*U[t-W] + cw[q]*U[t+1] + ce[q]*U[t-1];
        if(k>0)
        r -= cb[q]*prev;
        r *= cti[q];
        U[t] = r;
        prev = r;
    }

    for(int k=nz-2; k>=0; --k)
    {
        const int q = q0 + k*sk, t = t0 + k*R;
        U[t] -= ctc[q]*U[t+R];
    }
}

//  f - A u at fine cell (i,j,k), place t of the region: rmg_resid_at / rmg_resid_at_mf on U
inline float rmg_tile_resid(constant rmg_tile &X, int i, int j, int k, int t,
                            threadgroup float *U, const device float *f,
                            const device float *cp, const device float *cn,
                            const device float *cs, const device float *cw,
                            const device float *ce, const device float *ct,
                            const device float *cb,
                            const device float *mc, const device float *ml)
{
    const rmg_lp P = X.P;
    const int W = X.W, R = X.W*X.W;
    const int qc = rmg_q(i,j,0,P.hh,P.si,P.sk);
    const int q = qc + k*P.sk;
    if(X.mf==2 && mc[4*P.sk+qc]>0.0f)
    {
        //  as rmg_resid_at_mf: the colour smoothed last
        if(((i+j)&1)==X.T.rc && P.nz<=64)
        return 0.0f;
        const rmg_c7 c = rmg_mf_row(mc,ml,qc,P.sk,k,P.nz);
        float y = c.p*U[t] + c.n*U[t+W] + c.s*U[t-W] + c.w*U[t+1] + c.e*U[t-1];
        if(k<P.nz-1)
        y += c.t*U[t+R];
        if(k>0)
        y += c.b*U[t-R];
        return f[q] - y;
    }
    float y = cp[q]*U[t] + cn[q]*U[t+W] + cs[q]*U[t-W] + cw[q]*U[t+1] + ce[q]*U[t-1];
    if(k<P.nz-1)
    y += ct[q]*U[t+R];
    if(k>0)
    y += cb[q]*U[t-R];
    return f[q] - y;
}

//  tile (gx,gy); work item tid of tg does every tg-th column of every step. u is read from u and written to
//  uo, another array: the tiles read the halos of their neighbours as they were before the launch
inline void rmg_tile_run(constant rmg_tile &X, int gx, int gy, unsigned tid, unsigned tg,
                         threadgroup float *U,
                         const device float *f, const device float *u, device float *uo,
                         const device rmg_h *an, const device rmg_h *as,
                         const device rmg_h *aw, const device rmg_h *ae,
                         const device rmg_h *ab, const device rmg_h *hc,
                         const device float *cti, const device unsigned char *act,
                         const device float *cp, const device float *cn,
                         const device float *cs, const device float *cw,
                         const device float *ce, const device float *ct,
                         const device float *cb, const device float *ctc,
                         const device float *mc, const device float *ml,
                         device float *cf, device float *cu)
{
    const rmg_lp P = X.P;
    const int W = X.W, R = X.W*X.W, nz = P.nz;
    const int i0 = gx*X.TT, j0 = gy*X.TT;
    const int ia = i0 - X.H, ja = j0 - X.H;
    const int zc = 1 - (X.col&1);    // zero: the colour set to zero

    //  1. u of the region (mode 1 with the prolongation)
    for(int c=int(tid); c<R; c+=int(tg))
    {
        const int a = c / W, b = c - a*W;
        const int i = ia + a, j = ja + b;
        const bool inlay = (i>=-1 && i<=P.nx && j>=-1 && j<=P.ny);
        if(!inlay || rmg_tile_dist(i,j,i0,j0,X.TT)>X.H)
        {
            for(int k=0; k<nz; ++k)
            U[c+k*R] = 0.0f;
            continue;
        }
        const bool inner = (i>=0 && i<P.nx && j>=0 && j<P.ny);
        const int q0 = rmg_q(i,j,0,P.hh,P.si,P.sk);
        const bool zc0 = (X.zero!=0 && i>=0 && i<P.nx && ((i+j)&1)==zc);
        for(int k=0; k<nz; ++k)
        {
            const int q = q0 + k*P.sk;
            float v = zc0 ? 0.0f : u[q];
            if(X.mode==1 && inner && act[q]!=0)
            v = u[q] + rmg_prolong_at(X.T,i,j,k,cu);
            U[c+k*R] = v;
        }
    }
    rmg_tbarrier();

    //  2. the half-sweeps
    for(int s=0; s<X.n; ++s)
    {
        const int colour = (X.col>>s)&1;
        const int dmax = X.n-1-s + (X.mode==0 ? 1 : 0);
        const int zs = (X.zero!=0 && s==0) ? 1 : 0;
        for(int c=int(tid); c<R; c+=int(tg))
        {
            const int a = c / W, b = c - a*W;
            const int i = ia + a, j = ja + b;
            if(i<0 || i>=P.nx || j<0 || j>=P.ny || ((i+j)&1)!=colour)
            continue;
            if(rmg_tile_dist(i,j,i0,j0,X.TT)>dmax)
            continue;
            rmg_tile_column(X,i,j,c,zs,U,f,an,as,aw,ae,ab,hc,cti,act,cn,cs,cw,ce,cb,ctc,mc,ml);
        }
        rmg_tbarrier();
    }

    //  3. mode 0: the residual-restriction of the tile's coarse columns (rmg_restrict_residual)
    if(X.mode==0)
    {
        const rmg_tp T = X.T;
        const int h = X.TT/2;
        for(int c=int(tid); c<h*h; c+=int(tg))
        {
            const int A = c / h, B = c - A*h;
            const int I = gx*h + A, J = gy*h + B;
            if(I>=T.cnx || J>=T.cny)
            continue;

            const int f0 = 2*I, g0 = 2*J;
            const int f1 = (f0+1<T.fnx) ? f0+1 : -1;
            const int g1 = (g0+1<T.fny) ? g0+1 : -1;
            const int t00 = (f0-ia)*W + (g0-ja);

            for(int k=0; k<nz; ++k)
            {
                const int t = t00 + k*R;
                const float r00 = rmg_tile_resid(X,f0,g0,k,t,U,f,cp,cn,cs,cw,ce,ct,cb,mc,ml);
                float sm = r00;

                if(f1>=0 && g1>=0)
                {
                    const float r01 = rmg_tile_resid(X,f0,g1,k,t+1,U,f,cp,cn,cs,cw,ce,ct,cb,mc,ml);
                    const float r10 = rmg_tile_resid(X,f1,g0,k,t+W,U,f,cp,cn,cs,cw,ce,ct,cb,mc,ml);
                    const float r11 = rmg_tile_resid(X,f1,g1,k,t+W+1,U,f,cp,cn,cs,cw,ce,ct,cb,mc,ml);
                    sm = (((r00 + r01) + r10) + r11)*0.25f;
                }
                else if(f1>=0)
                sm = (r00 + rmg_tile_resid(X,f1,g0,k,t+W,U,f,cp,cn,cs,cw,ce,ct,cb,mc,ml))*0.5f;
                else if(g1>=0)
                sm = (r00 + rmg_tile_resid(X,f0,g1,k,t+1,U,f,cp,cn,cs,cw,ce,ct,cb,mc,ml))*0.5f;

                const int qc = rmg_q(I,J,k,T.chh,T.csi,T.csk);
                cf[qc] = sm;
                cu[qc] = 0.0f;
            }
        }
    }

    //  4. the tile's columns back (zero: the j-halo of the zeroed colour at the ends of its rows as well)
    for(int c=int(tid); c<X.TT*(X.TT+2); c+=int(tg))
    {
        const int a = c / (X.TT+2), b = c - a*(X.TT+2) - 1;
        const int i = i0 + a, j = j0 + b;
        if(i>=P.nx)
        continue;
        const int q0 = rmg_q(i,j,0,P.hh,P.si,P.sk);
        if(b>=0 && b<X.TT && j<P.ny)
        {
            const int t0 = (i-ia)*W + (j-ja);
            for(int k=0; k<nz; ++k)
            uo[q0+k*P.sk] = U[t0+k*R];
        }
        else if(X.zero!=0 && ((i+j)&1)==zc && ((j==-1) || (j==P.ny && j0+X.TT>=P.ny)))
        for(int k=0; k<nz; ++k)
        uo[q0+k*P.sk] = 0.0f;
    }
}

//  ------------------------------------------------------------ the tail
//  The small coarse levels lt .. nuse-1 of the hierarchy, one block of
//  memory from level lt on (B); every array of a level at a byte offset.
struct rmg_tlv
{
    rmg_lp P;
    rmg_tp T;     // to the next coarser level (not used by the last one)
    int of, ou, op, on, os, ow, oe, ot, ob, otc, oti, oact;
    int ohn, ohs, ohw, ohe, ohb, ohc;
};

struct rmg_tail
{
    int nlev, pre, post, dpre, dpost, csweeps, pcol, pad1;
    rmg_tlv L[12];
};

inline device float *rmg_pf(device char *B, int o)
{
    return (device float*)(B + o);
}

inline device rmg_h *rmg_ph(device char *B, int o)
{
    return (device rmg_h*)(B + o);
}

inline device unsigned char *rmg_pa(device char *B, int o)
{
    return (device unsigned char*)(B + o);
}

inline void rmg_tail_wrap(constant rmg_tlv &V, device char *B, unsigned tid, unsigned tg)
{
    const rmg_lp P = V.P;
    const int nw = rmg_nwrap(P);
    for(int t=int(tid); t<nw; t+=int(tg))
    rmg_wrap(P,unsigned(t),rmg_pf(B,V.ou));
    rmg_barrier();
}

//  reefmg_device::smooth: the periodic halo before every half-sweep
inline void rmg_tail_smooth(constant rmg_tlv &V, device char *B, int sweeps, int dir,
                            unsigned tid, unsigned tg)
{
    const rmg_lp P = V.P;
    const int n = P.nx*P.hh;
    const bool per = (P.perx!=0 || P.pery!=0);
    for(int sw=0; sw<sweeps; ++sw)
    for(int h=0; h<2; ++h)
    {
        if(per)
        rmg_tail_wrap(V,B,tid,tg);
        const int colour = (dir==1) ? 1-h : h;
        for(int t=int(tid); t<n; t+=int(tg))
        {
            const int m = t % P.hh, i = t / P.hh;
            if(P.h16!=0)
            rmg_smooth_h(P,colour,m,i,0,rmg_pf(B,V.of),rmg_pf(B,V.ou),
                         rmg_ph(B,V.ohn),rmg_ph(B,V.ohs),rmg_ph(B,V.ohw),rmg_ph(B,V.ohe),
                         rmg_ph(B,V.ohb),rmg_ph(B,V.ohc),rmg_pf(B,V.oti),rmg_pa(B,V.oact));
            else
            rmg_smooth(P,colour,m,i,0,rmg_pf(B,V.of),rmg_pf(B,V.ou),
                       rmg_pf(B,V.on),rmg_pf(B,V.os),rmg_pf(B,V.ow),rmg_pf(B,V.oe),
                       rmg_pf(B,V.ob),rmg_pf(B,V.otc),rmg_pf(B,V.oti),rmg_pa(B,V.oact));
        }
        rmg_barrier();
    }
}

//  reefmg_device::cycle from level lt (L[0]) down, without recursion (MSL
//  has none): work item tid of tg does every tg-th item of every step
inline void rmg_tail_run(constant rmg_tail &X, device char *B, unsigned tid, unsigned tg)
{
    const int nl = X.nlev;

    for(int l=0; l<nl-1; ++l)
    {
        rmg_tail_smooth(X.L[l],B,X.pre,X.dpre,tid,tg);
        const rmg_lp P = X.L[l].P;
        if(P.perx!=0 || P.pery!=0)
        rmg_tail_wrap(X.L[l],B,tid,tg);

        const rmg_tp T = X.L[l].T;
        const int nr = 2*T.cnx;
        const int n = T.chh*nr*T.nz;
        for(int t=int(tid); t<n; t+=int(tg))
        {
            const int M = t % T.chh, w = t / T.chh;
            rmg_restrict_residual(T,P,M,w%nr,w/nr,
                                  rmg_pf(B,X.L[l].of),rmg_pf(B,X.L[l].ou),rmg_pf(B,X.L[l].op),
                                  rmg_pf(B,X.L[l].on),rmg_pf(B,X.L[l].os),rmg_pf(B,X.L[l].ow),
                                  rmg_pf(B,X.L[l].oe),rmg_pf(B,X.L[l].ot),rmg_pf(B,X.L[l].ob),
                                  rmg_pf(B,X.L[l+1].of),rmg_pf(B,X.L[l+1].ou));
        }
        rmg_barrier();
    }

    rmg_tail_smooth(X.L[nl-1],B,X.csweeps,2,tid,tg);

    //  the prolongation only onto the colour the first post-smoothing half-sweep reads (X.pcol, see
    //  reefmg_device::cycle)
    for(int l=nl-2; l>=0; --l)
    {
        rmg_tp T = X.L[l].T;
        T.pc = X.pcol;
        const int nr = 2*T.fnx;
        const int n = T.fhh*nr*T.nz;
        for(int t=int(tid); t<n; t+=int(tg))
        {
            const int m = t % T.fhh, w = t / T.fhh;
            rmg_prolong(T,m,w%nr,w/nr,rmg_pf(B,X.L[l+1].ou),rmg_pf(B,X.L[l].ou),rmg_pa(B,X.L[l].oact));
        }
        rmg_barrier();
        rmg_tail_smooth(X.L[l],B,X.post,X.dpost,tid,tg);
    }
}

//  The outer iteration of the composite solve of a refined grid (reefmg_composite::solve_outer) in double-float: x and b of
//  every level as rmg_df, the residual with the exact rows in single precision for the inner solve. The regular columns
//  from their RMG_MCN numbers (planes as rmg_dfcol_load, mc the leading, mcl the low parts) and the factors of the layers
//  (ml, mll), the other unknowns from a list of rows. cls, one byte per column: 1 a regular column, 2 all its nodes are
//  unknowns of the leaf. Compiled without fast math, as the block of N 28

//  f = sc (b - A x) in the regular leaf column of work item (m,r)
inline void rmg_dx_resid(const rmg_lp P, float sc, int m, int r, const device rmg_df *b, const device rmg_df *x,
                         device float *f, const device unsigned char *cls,
                         const device float *mc, const device float *mcl, const device float *ml, const device float *mll)
{
    if(m>=P.hh)
    return;
    const rmg_ijk c = rmg_cell(m,r,0,P.ny);
    if(!c.ok || c.i>=P.nx)
    return;
    const int qc = rmg_q(c.i,c.j,0,P.hh,P.si,P.sk);
    if((cls[qc] & 2)==0)
    return;
    const int o = (1-2*c.c)*P.hh;
    const int dn = P.si+o, ds = o-P.si, dw = o+c.b, de = o+c.b-1;
    rmg_dfp D;
    D.nx = P.nx; D.ny = P.ny; D.nz = P.nz; D.hh = P.hh; D.si = P.si; D.sk = P.sk;
    D.n = 0; D.g = 0; D.mode = 0; D.ah = 0.0f; D.al = 0.0f; D.bh = 0.0f; D.bl = 0.0f; D.sc = 0; D.pad = 0;
    const rmg_dfcol C = rmg_dfcol_load(mc,mcl,P.sk,qc);
    const rmg_df z = rmg_dfv(0.0f,0.0f);
    rmg_df xm = z, x0 = x[qc];
    for(int k=0; k<P.nz; ++k)
    {
        const int q = qc + k*P.sk;
        const rmg_df xp = (k<P.nz-1) ? x[q+P.sk] : z;
        rmg_df y = rmg_df_cellrow(D,2,k,q,qc,x0,x[q+dn],x[q+ds],x[q+dw],x[q+de],xp,xm,
                                  mc,mc,mc,mc,mc,mc,mc,mc,mc,mc,mc,mc,mc,mc,C,mc,mcl,ml,mll);
        if(k==P.nz-1 && k>=2)
        y = rmg_df_robx(y,mc,mcl,P.sk,qc,x[q-2*P.sk],k>=3 ? x[q-3*P.sk] : z);
        f[q] = sc*rmg_df_sub(b[q],y).h;
        xm = x0;
        x0 = xp;
    }
}

//  f = sc (b - A x) at the unknown t of a list of n rows with up to w couplings: li its place, then those of the couplings
//  (-1 none), cf the coefficients, both by planes of cap entries
struct rmg_dxr
{
    int n, w, cap;
    float sc;
};

inline void rmg_dx_rows(const rmg_dxr G, int t, const device int *li, const device rmg_df *cf,
                        const device rmg_df *b, const device rmg_df *x, device float *f)
{
    rmg_df S = rmg_dfv(0.0f,0.0f);
    for(int m=0; m<G.w; ++m)
    {
        const int q = li[(m+1)*G.cap+t];
        if(q>=0)
        S = rmg_df_term(S,cf[m*G.cap+t],x[q]);
    }
    const int o = li[t];
    f[o] = G.sc*rmg_df_sub(b[o],rmg_df_end(S)).h;
}

//  rmg_gather of a double-float vector, its weights are exact in single precision (fractions with a power of 2)
inline void rmg_dx_gather(const rmg_gp G, int t, int k, device rmg_df *d, const device rmg_df *s,
                          const device int *li, const device float *lw)
{
    rmg_df S = rmg_dfv(0.0f,0.0f);
    for(int m=0; m<G.nm; ++m)
    {
        const int q = li[(m+1)*G.n+t];
        if(q>=0)
        S = rmg_df_term(S,rmg_dfv(lw[m*G.n+t],0.0f),s[q+k*G.sks]);
    }
    d[li[t]+k*G.skd] = rmg_df_end(S);
}

//  x += s u at the entries where lf is not 0
inline void rmg_dx_add(int t, float s, device rmg_df *x, const device float *u, const device unsigned char *lf)
{
    if(lf[t]!=0)
    x[t] = rmg_df_add(x[t],rmg_two_prod(s,u[t]));
}

//  the single-precision couplings of the regular column of work item (m,r) from its numbers; full 0: not the horizontal
//  ones above the bed row, which do not change in time. The couplings of the top row beyond k-1 are added to that of k-1
inline void rmg_dx_coef(const rmg_lp P, int full, int m, int r, const device unsigned char *cls,
                        const device float *mc, const device float *ml,
                        device float *cp, device float *cn, device float *cs, device float *cw, device float *ce,
                        device float *ct, device float *cb)
{
    if(m>=P.hh)
    return;
    const rmg_ijk c = rmg_cell(m,r,0,P.ny);
    if(!c.ok || c.i>=P.nx)
    return;
    const int qc = rmg_q(c.i,c.j,0,P.hh,P.si,P.sk);
    if((cls[qc] & 1)==0)
    return;
    const int sk = P.sk, nz = P.nz;
    cp[qc] = mc[10*sk+qc];
    cn[qc] = mc[11*sk+qc];
    cs[qc] = mc[12*sk+qc];
    cw[qc] = mc[13*sk+qc];
    ce[qc] = mc[14*sk+qc];
    ct[qc] = mc[15*sk+qc];
    cb[qc] = 0.0f;
    const float mn = mc[qc], ms = mc[sk+qc], mw = mc[2*sk+qc], me = mc[3*sk+qc], hxy = mc[4*sk+qc];
    const float g = mc[5*sk+qc], d = mc[6*sk+qc], e = mc[7*sk+qc], a = mc[8*sk+qc], b = mc[9*sk+qc];
    for(int k=1; k<nz; ++k)
    {
        const int q = qc + k*sk;
        const float s = ml[k];
        const float s2 = g + s*(d + s*e);
        const float X = (a + s*b)*ml[3*nz+k];
        const float A = s2*ml[nz+k], B = s2*ml[2*nz+k];
        const bool top = (k==nz-1);
        cp[q] = hxy + A + B + (top ? mc[16*sk+qc] : 0.0f);
        ct[q] = top ? 0.0f : -(A + X);
        cb[q] = -(B - X) + (top ? mc[17*sk+qc] + mc[18*sk+qc] + mc[19*sk+qc] : 0.0f);
        if(full!=0)
        {
            cn[q] = mn;
            cs[q] = ms;
            cw[q] = mw;
            ce[q] = me;
        }
    }
}

)

#undef device
#undef constant
#undef threadgroup

#endif
