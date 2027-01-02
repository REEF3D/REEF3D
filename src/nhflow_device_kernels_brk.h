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

#ifndef NHFLOW_DEVICE_KERNELS_BRK_H_
#define NHFLOW_DEVICE_KERNELS_BRK_H_

//  Wave breaking (A 550 1, 3; nhflow_breaking) of the NHFLOW device path (N 60): included in nhflow_device_kernels.h,
//  written in the same subset of C++ and MSL (stringified into nhf_kernel_source_brk for the Metal GPU).  The breaking
//  viscosity acts in the implicit diffusion (nhk_dmat) and, with A 543, in the production of k (nhk_tpk).
//
//    nhk_brslope  Ex, Ey of nhflow_sigma_update at the stage input (the detection of A 550 1, A 582)
//    nhk_brrow    a row of the grid: the widest band in cells, (A 542 h/dx)^2, the breaking columns, the onsets
//    nhk_brflt    A 542: deta/dt of the columns that take part (form 0), one pass of onset_filter (form 1)
//    nhk_brken    kennedy_part 1: the age, the threshold and the viscosity of a column
//    nhk_brband   kennedy_part 3: one pass of the band
//    nhk_brdet    breaking_detect: bits 0, 1 bx 10, 20, bits 2, 3 by 10, 20, bit 4 bd 2
//    nhk_brflag   breaking_flags
//    nhk_brvb     breaking_vb: the viscosity from the flags
//    nhk_brlim    vb_limit (A 582, A 579), swash_taper (A 597, A 553)
//
//  The ghost cells of the CPU next to the grid hold the value of the cell at the wall (gcsl_start4 1, gcsl_start4int 50):
//  a neighbour outside is the column at the edge here; beyond a periodic side (C 22) the one at the other side.

#define NHF_DEVICE_SOURCE_BRK(...)                                           \
    static const char *const nhf_kernel_source_brk = #__VA_ARGS__;           \
    namespace nhk32 { __VA_ARGS__ }                                          \
    namespace nhk64 { __VA_ARGS__ }

NHF_DEVICE_SOURCE_BRK(

NHF_INL int nhf_bcl(int a, int n)
{
    return a<0 ? 0 : (a>=n ? n-1 : a);
}

//  the column (i,j) or the one at the edge next to it; with periodic sides in y (ti[0] 1) the one at the other side
NHF_INL int nhf_bs(const nhf_par P, int i, int j)
{
    const int jp = P.ti[0]==0 ? nhf_bcl(j,P.knoy) : (j<0 ? j+P.knoy : (j>=P.knoy ? j-P.knoy : j));
    return nhf_s(P,nhf_bcl(i,P.knox),nhf_bcl(jp,P.knoy));
}

//  the small width of a column (the band, the filter)
NHF_INL sfr nhf_bdx(const nhf_par P, const device sfr *dxn, const device sfr *dyn, int i, int j)
{
    const sfr dx = dxn[i+P.mg];
    const sfr dy = dyn[j+P.mg];
    return (P.jdir==1 && dy<dx) ? dy : dx;
}

//  the width of the band of a column in cells: ceil(A 502 h/dx) without the round-off at a whole number (r[7])
NHF_INL int nhf_bwid(sfr x, sfr tol)
{
    const sfr v = x - (1.0e-9f + tol*x);
    const int m = int(v);
    return v<=0.0f ? 0 : (sfr(m)<v ? m+1 : m);
}

//  a: eta (stage input), DXP, DYP, EX (out), EY (out); b: [5] wet
NHF_INL void nhk_brslope(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);
    const device sfr *e = F + P.a[0];
    const device sfr *dxp = F + P.a[1];
    const device sfr *dyp = F + P.a[2];

    sfr ex = nhf_glim((e[q+P.jmax] - e[q])/dxp[i+P.mg], (e[q] - e[q-P.jmax])/dxp[i-1+P.mg]);
    sfr ey = 0.0f;

    if(P.jdir==1)
    ey = nhf_glim((e[q+1] - e[q])/dyp[j+P.mg], (e[q] - e[q-1])/dyp[j-1+P.mg]);

    if(B[P.a[5]+q]==0)
    {
    ex = 0.0f;
    ey = 0.0f;
    }

    F[P.a[3]+q] = ex;
    F[P.a[4]+q] = ey;
}

//  a: WL, DXN, DYN, the results (4 numbers per row, out); b: [4] wet, [5] the zones, [6] the flags, [7] the onsets
//  r: [0] A 502, [1] A 542, [7] the round-off of the band; form 1: the widths, 2: the counts, 3: both
NHF_INL void nhk_brrow(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device sfr *wl = F + P.a[0];
    const device sfr *dxn = F + P.a[1];
    const device sfr *dyn = F + P.a[2];
    device sfr *R = F + P.a[3] + 4*g;
    int band = 0;
    int nb = 0;
    int no = 0;
    sfr r2 = 0.0f;

    for(int j=0; j<P.knoy; ++j)
    {
        const int q = nhf_s(P,g,j);

        if((P.form&1)!=0 && B[P.a[4]+q]==1)
        {
        const sfr dx = nhf_bdx(P,dxn,dyn,g,j);
        const sfr h = nhf_max(wl[q],0.0f);
        const sfr l = P.r[1]*h;
        r2 = nhf_max(r2,l*l/(dx*dx));

            if(B[P.a[5]+q]==0)
            {
            const int w = nhf_bwid(P.r[0]*h/dx,P.r[7]);
            band = w>band ? w : band;
            }
        }

        if((P.form&2)!=0)
        {
        nb += B[P.a[6]+q]>0 ? 1 : 0;
        no += B[P.a[7]+q]>0 ? 1 : 0;
        }
    }

    if((P.form&1)!=0)
    {
    R[0] = sfr(band);
    R[1] = r2;
    }

    if((P.form&2)!=0)
    {
    R[2] = sfr(nb);
    R[3] = sfr(no);
    }
}

//  the coefficient of the filter to the column at qn (0 closed), l = A 542 h of the column, dx the distance
NHF_INL sfr nhf_bcoef(const nhf_par P, const device sfr *wl, const device nhf_u8 *wt, const device nhf_u8 *zn, int qn, sfr l,
                      sfr dx)
{
    if(wt[qn]!=1 || zn[qn]!=0)
    return 0.0f;

    const sfr ln = 0.5f*(l + P.r[1]*nhf_max(wl[qn],0.0f));
    return nhf_min(0.25f,ln*ln/(24.0f*sfr(P.n)*dx*dx));
}

//  a: deta/dt (form 0) or the field of the pass before, the field (out), WL, DXP, DYP; b: [5] wet, [6] the zones
//  r: [1] A 542; n the number of passes
NHF_INL void nhk_brflt(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);
    const device sfr *f = F + P.a[0];
    const device nhf_u8 *wt = B + P.a[5];
    const device nhf_u8 *zn = B + P.a[6];
    const bool on = wt[q]==1 && zn[q]==0;

    if(P.form==0)
    {
    F[P.a[1]+q] = on ? f[q] : 0.0f;
    return;
    }

    sfr sum = 0.0f;

    if(on)
    {
    const device sfr *wl = F + P.a[2];
    const device sfr *dxp = F + P.a[3];
    const device sfr *dyp = F + P.a[4];
    const sfr l = P.r[1]*nhf_max(wl[q],0.0f);
    const sfr c = f[q];

    if(i<P.knox-1)
    sum += nhf_bcoef(P,wl,wt,zn,q+P.jmax,l,dxp[i+P.mg])*(f[q+P.jmax] - c);

    if(i>0)
    sum += nhf_bcoef(P,wl,wt,zn,q-P.jmax,l,dxp[i-1+P.mg])*(f[q-P.jmax] - c);

        if(P.jdir==1)
        {
        sfr sy = 0.0f;

        // (at a wall the neighbour is the column itself: no flux)
        const int qw = nhf_bs(P,i,j+1);
        const int qe = nhf_bs(P,i,j-1);
        sy += nhf_bcoef(P,wl,wt,zn,qw,l,dyp[j+P.mg])*(f[qw] - c);
        sy += nhf_bcoef(P,wl,wt,zn,qe,l,dyp[j-1+P.mg])*(f[qe] - c);

        sum += sy;
        }
    }

    F[P.a[1]+q] = f[q] + sum;
}

//  a: WL, deta/dt (filtered with A 542), the ages of the last step, the ages (out), VB (out); b: [5] wet, [6] the zones,
//  [7] the flags (out), [8] the onsets (out)
//  r: [2] A 554, [3] A 501, [4] A 503, [5] A 504; form 1: breaking on (count > 1)
NHF_INL void nhk_brken(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);
    sfr vb = 0.0f;
    sfr agen = 0.0f;
    int flag = 0;
    int onset = 0;

    if(P.form==1 && B[P.a[5]+q]==1 && B[P.a[6]+q]==0)
    {
        const device sfr *an = F + P.a[2];
        const sfr h = nhf_max(F[P.a[0]+q],0.0f);
        const sfr et = F[P.a[1]+q];

        // the largest age of the column and its neighbours
        sfr age = nhf_max(an[q],nhf_max(an[nhf_bs(P,i-1,j)],an[nhf_bs(P,i+1,j)]));

        if(P.jdir==1)
        age = nhf_max(age,nhf_max(an[nhf_bs(P,i,j-1)],an[nhf_bs(P,i,j+1)]));

        const sfr c = nhf_sqrt(P.g*h);
        const sfr tstar = P.r[4]*nhf_sqrt(h/P.g);
        const sfr eti = P.r[2]*c;
        const sfr etf = P.r[3]*c;
        const sfr ets = (age>0.0f && tstar>0.0f) ? eti + nhf_min(age/tstar,1.0f)*(etf - eti) : eti;

        if(et>ets && ets>0.0f)
        {
        const sfr b = et>=2.0f*ets ? 1.0f : et/ets - 1.0f;
        vb = b*P.r[5]*P.r[5]*h*et;
        agen = age + P.dt;
        flag = 1;
        onset = age<=0.0f ? 1 : 0;
        }
    }

    F[P.a[3]+q] = agen;
    F[P.a[4]+q] = vb;
    B[P.a[7]+q] = flag;
    B[P.a[8]+q] = onset;
}

//  a: VB of the pass before, VB (out), WL, DXN, DYN; b: [5] wet, [6] the zones; r: [0] A 502, [7] the round-off; n the pass
NHF_INL void nhk_brband(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);
    const device sfr *v = F + P.a[0];
    sfr m = v[q];

    if(B[P.a[5]+q]==1 && B[P.a[6]+q]==0
       && P.n<nhf_bwid(P.r[0]*nhf_max(F[P.a[2]+q],0.0f)/nhf_bdx(P,F+P.a[3],F+P.a[4],i,j),P.r[7]))
    {
        m = nhf_max(m,nhf_max(v[nhf_bs(P,i-1,j)],v[nhf_bs(P,i+1,j)]));

        if(P.jdir==1)
        m = nhf_max(m,nhf_max(v[nhf_bs(P,i,j-1)],v[nhf_bs(P,i,j+1)]));
    }

    F[P.a[1]+q] = m;
}

//  a: EX, EY, WL, deta/dt; b: [5] wet, [6] the bits (out); r: [2] A 554, [6] A 555; form: A 551, 0 no breaking (count 1)
NHF_INL void nhk_brdet(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);
    int m = 0;

    if(P.form==2 || P.form==3)
    {
        const sfr ex = F[P.a[0]+q];
        const sfr ey = F[P.a[1]+q];

        if(ex<-P.r[6])
        m |= 1;
        if(ex>P.r[6])
        m |= 2;

        if(P.jdir==1)
        {
        if(ey<-P.r[6])
        m |= 4;
        if(ey>P.r[6])
        m |= 8;
        }
    }

    if((P.form==1 || P.form==3) && B[P.a[5]+q]==1 && F[P.a[3]+q]>P.r[2]*nhf_sqrt(P.g*nhf_max(F[P.a[2]+q],0.0f)))
    m |= 16;

    B[P.a[6]+q] = m;
}

//  b: [0] the bits, [1] the flags (in, out: they stay over the stages of a step); wsw 1: the first stage (flags 0)
NHF_INL void nhk_brflag(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);
    const device nhf_u8 *D = B + P.a[0];
    int f = P.wsw==1 ? 0 : int(B[P.a[1]+q]);

    const int m0 = D[q];
    const int xm = D[nhf_bs(P,i-1,j)];
    const int xp = D[nhf_bs(P,i+1,j)];
    const int xmm = D[nhf_bs(P,i-2,j)];
    const int xpp = D[nhf_bs(P,i+2,j)];
    int ym = 0;
    int yp = 0;
    int ymm = 0;
    int ypp = 0;

    if(P.jdir==1)
    {
    ym = D[nhf_bs(P,i,j-1)];
    yp = D[nhf_bs(P,i,j+1)];
    ymm = D[nhf_bs(P,i,j-2)];
    ypp = D[nhf_bs(P,i,j+2)];
    }

    // the steepness: the slope down to +x (+y) reaches one cell back and two ahead, the other way round for the slope up
    if((m0&15)!=0 || ((xm|xp|xpp)&1)!=0 || ((xm|xmm|xp)&2)!=0 || ((ym|yp|ypp)&4)!=0 || ((ym|ymm|yp)&8)!=0)
    f = 1;

    if(((m0|xm|xmm|xp|xpp|ym|ymm|yp|ypp)&16)!=0)
    f = 2;

    B[P.a[1]+q] = f;
}

//  a: VB (out); b: [1] the flags; r: [0] A 557
NHF_INL void nhk_brvb(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);
    const device nhf_u8 *D = B + P.a[1];
    int near = D[q] + D[nhf_bs(P,i-1,j)] + D[nhf_bs(P,i+1,j)];
    int far = D[nhf_bs(P,i-2,j)] + D[nhf_bs(P,i+2,j)];

    if(P.jdir==1)
    {
    near += D[nhf_bs(P,i,j-1)] + D[nhf_bs(P,i,j+1)];
    far += D[nhf_bs(P,i,j-2)] + D[nhf_bs(P,i,j+2)] + D[nhf_bs(P,i-1,j-1)] + D[nhf_bs(P,i-1,j+1)]
         + D[nhf_bs(P,i+1,j-1)] + D[nhf_bs(P,i+1,j+1)];
    }

    F[P.a[0]+q] = near>0 ? P.r[0] : (far>0 ? 0.5f*P.r[0] : 0.0f);
}

//  a: VB (in, out), WL, eta (stage output), deta/dt, EX, EY
//  r: [0] A 579, [1] A 597, [2] A 598, [3] A 553, [4] tan(A 582); form 1: A 582, 2: A 579, 4: A 597, 8: A 553
NHF_INL void nhk_brlim(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);
    const sfr h = nhf_max(F[P.a[1]+q],0.0f);
    sfr v = F[P.a[0]+q];

    if((P.form&1)!=0 && F[P.a[3]+q]>0.0f)
    {
        const sfr ex = F[P.a[4]+q];
        const sfr ey = P.jdir==1 ? F[P.a[5]+q] : 0.0f;

        if(nhf_sqrt(ex*ex + ey*ey)>P.r[4])
        v = 0.0f;
    }

    if((P.form&2)!=0)
    v = nhf_min(v,P.r[0]*h*nhf_sqrt(P.g*h));

    if((P.form&4)!=0)
    v *= nhf_max(0.0f,nhf_min(1.0f,(F[P.a[1]+q] - F[P.a[2]+q] + P.r[2])/P.r[1]));

    if((P.form&8)!=0)
    v *= nhf_max(0.0f,nhf_min(1.0f,h/P.r[3] - 1.0f));

    F[P.a[0]+q] = v;
}

)

#endif
