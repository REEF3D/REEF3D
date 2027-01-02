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

#ifndef NHFLOW_DEVICE_KERNELS_TR_H_
#define NHFLOW_DEVICE_KERNELS_TR_H_

//  The tracers (A 600) and the density (A 620) of the semi-implicit step on a device (nhflow_device_tr.cpp): the step of
//  nhflow_tracer_SI on one grid and nhflow_momentum_SI::density, baroclinic, the stratified mixing of eddy_algebraic
//  (A 623, nhflow_stratification.cpp).  Every kernel has the same arrays (nhflow_device::tr_par):
//
//    a: [0] [1] the tracers (salinity, temperature), [2] [3] Co (the values at the start of the substep), [4] [5] Cx (the
//    outflow value of a flushed layer, -1e30 elsewhere), [6] [7] the x-face values, [8] [9] the y-face values, [10] tx
//    [11] ty (the transport of the step, STX STY, or of the predictor), [12] wn0 [13] wn1 (the depths of the face Courant
//    numbers), [14] wl0 [15] wl1 (the depths of the step), [16] omega of the transport (K+1 per column), [17] the boundary
//    values (per face and layer, per tracer sbw K apart), [18] the geometry of the columns (NHF_SG), [19] the numbers of
//    the boundary faces of the step (5 each: active first), [20] the faces (I, 10 each), [21] the face of a slice (I, x: NS,
//    y: NS more; -1 none), [22] flagslice4 > 0 (B), [23] [24] the smallest value of a column, [25] [26] the largest,
//    [27] EV, [28] KV (-1 without A 623), [29] DZN, [30] ZP, [31] Hx, [32] Hy, [33] tht, [34] [35] thc (the Thatcher-
//    Harleman state per cell), [36] the results of the reduction, [37] WL0, [38] WL, [39] Qxn, [40] Qyn, [41] RO, [42] BFx,
//    [43] BFy, [44] Bx, [45] By, [46] the bed (single precision: bed - wd), [47] U, [48] V, [49] N2, [50] [51] the saved
//    tracers, [52] the inflow, [53] the clipped mass per column and tracer (nt NS), [54] the clipped values per column,
//    [55] the sums of the log, [56] the values of the gauges, [57] the cells of the gauges (I), [58] flagslice4 < 0 (B),
//    [59] the boundary cells and their faces (I, 5 numbers each)
//    ti: [0] A 609, [1] A 613 (the default), [2] the tracers, [3] A 620, [4] A 622, [5] the phase (0 the step, 1 the
//    predictor of the density), [6] the gauges, [7] the boundary faces
//    r: [0] rho0, [1] alpha, [2] beta, [3] T0, [4] S0 (A 621), [5] A 604, [6] sigma_t, [7] K0 (A 605), [8] [9] the river
//    values (A 606), [10] [11] the sea values (A 607), [12] A 608, [13] fr0, [14] fr1, [15] the length of the substep,
//    [16] its start (fraction of the step), [17] its end, [18] .. [21] A 625 am pm ah ph, [22] theta, [23] pi, the constants
//    that are not exact in single precision: [24] 0.2, [25] 1/12, [26] 0.9, [27] 1e-9 (single precision 4e-7), [28] 1e-12, [29] 1e-6, [30] 1e-14,
//    [31] 1e-3, [32] 1e-30, [33] .. [47] those of UNESCO 1981 (A 620 2; [33] less [48]), [48] the density the arrays
//    RO are relative to (single precision: rho0, else 0), [49] rho0 - [48]
//    ti[8]: 1 the density relative to rho0 (single precision)

//  the parameters of a launch in the kernels of the tracers: a reference to the constant buffer on the GPU (the MSL prelude of
//  nhflow_device_metal.cpp defines NHF_TP as constant nhf_par &), so that an index known only at run time (P.a[2+n] for
//  tracer n) reads the buffer instead of a copy of the parameters in the memory of every thread
#define NHF_TP const nhf_par &

#define NHF_DEVICE_SOURCE_TR(...)                                            \
    static const char *const nhf_kernel_source_tr = #__VA_ARGS__;            \
    namespace nhk32 { __VA_ARGS__ }                                          \
    namespace nhk64 { __VA_ARGS__ }

NHF_DEVICE_SOURCE_TR(

NHF_INL bool nhf_tfluid(NHF_TP P, const device nhf_u8 *B, int i, int j)
{
    // the multi-block grid: the fluid mask of the CPU (nhflow_tracer_SI::fluid), also around a block (a[60])
    if(P.a[60]>=0)
    return i>=P.imin && i<P.imin+P.imax && j>=P.jmin && j<P.jmin+P.jmax && B[P.a[60]+nhf_s(P,i,j)]>0;

    return i>=0 && i<P.knox && j>=0 && j<P.knoy && B[P.a[22]+nhf_s(P,i,j)]>0;
}

NHF_INL sfr nhf_tlim(NHF_TP P, sfr a, sfr b)
{
    if(a*b<=0.0f)
    return 0.0f;

    if(P.ti[0]==3)
    {
    const sfr s = a>0.0f ? 1.0f : -1.0f;
    return s*nhf_min(nhf_min(2.0f*nhf_abs(a),2.0f*nhf_abs(b)),0.5f*nhf_abs(a+b));
    }

    return 2.0f*a*b/(a+b);
}

//  the boundary face of a slice in direction dir that is open in this step (-1 none)
NHF_INL int nhf_tbf(NHF_TP P, const device sfr *F, const device int *I, int dir, int q)
{
    const int e = I[P.a[21] + (dir==1 ? 0 : P.imax*P.jmax) + q];

    if(e<0 || F[P.a[19]+5*e]==0.0f)
    return -1;

    return e;
}

//  nhflow_tracer_SI::face_value: the value of tracer n on face (dir, ii, jj), layer kk, with the transport T
NHF_INL sfr nhf_tfv(NHF_TP P, const device sfr *F, const device nhf_u8 *B, const device int *I, int n, int dir,
                    int ii, int jj, int kk, sfr T, bool cxon)
{
    const device sfr *C = F + P.a[2+n];
    const device sfr *Cx = F + P.a[4+n];
    const int K = P.knoz;
    const int g0 = P.a[18];

    const int b = nhf_tbf(P,F,I,dir,nhf_s(P,ii,jj));

    if(b>=0)
    {
        const device int *L = I + P.a[20] + 10*b;

        if(sfr(L[9])*T>0.0f)
        return F[P.a[17] + n*P.ti[7]*K + b*K + kk];

        const int ci = nhf_c(P,L[3],L[4],kk);
        return (cxon && Cx[ci]>-1.0e29f) ? Cx[ci] : C[ci];
    }

    const int di = dir==1 ? 1 : 0, dj = dir==2 ? 1 : 0;
    int ui, uj, dni, dnj, uui, uuj;

    if(T>=0.0f)
    {
    ui = ii; uj = jj;
    dni = ii+di; dnj = jj+dj;
    uui = ii-di; uuj = jj-dj;
    }

    else
    {
    ui = ii+di; uj = jj+dj;
    dni = ii; dnj = jj;
    uui = ii+2*di; uuj = jj+2*dj;
    }

    const int cu_ = nhf_c(P,ui,uj,kk);
    const sfr cu = C[cu_];

    if(cxon && Cx[cu_]>-1.0e29f)
    return Cx[cu_];

    if(P.ti[0]==1)
    return cu;

    const sfr cd = nhf_tfluid(P,B,dni,dnj) ? C[nhf_c(P,dni,dnj,kk)] : cu;
    const sfr cuu = nhf_tfluid(P,B,uui,uuj) ? C[nhf_c(P,uui,uuj,kk)] : cu;

    const int qu = nhf_s(P,ui,uj);
    const sfr w0 = F[P.a[12]+qu];
    const sfr wu = w0 + (P.r[13] + P.r[16]*(P.r[14]-P.r[13]))*(F[P.a[13]+qu] - w0);
    const sfr L = nhf_sg(F,g0,nhf_s(P,ii,jj),dir==1 ? 2 : 3);
    sfr nu = wu>P.r[28] ? nhf_abs(T)*L*P.r[15]/(nhf_sg(F,g0,qu,4)*wu) : 1.0f;
    nu = nu>1.0f ? 1.0f : nu;

    return cu + 0.5f*(1.0f-nu)*nhf_tlim(P,cu-cuu,cd-cu);
}

//  the depths of the step (prepare_step), every column: wn0 = wl0 = WL0, wn1 = WL, wl1 (the predictor: from nhk_tw1)
NHF_INL void nhk_tw(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = (g/P.nk)%P.nj + P.j0;
    const int i = g/(P.nk*P.nj) + P.i0;
    const int q = nhf_s(P,i,j);
    const sfr w0 = F[P.a[37]+q];
    const sfr w1 = F[P.a[38]+q];

    F[P.a[12]+q] = w0;
    F[P.a[14]+q] = w0;
    F[P.a[13]+q] = w1;
    F[P.a[15]+q] = P.ti[5]==1 ? w0 + P.r[14]*(w1 - w0) : w1;

    for(int n=0; n<P.ti[2]; ++n)
    {
    F[P.a[52]+n*P.imax*P.jmax+q] = 0.0f;
    F[P.a[53]+n*P.imax*P.jmax+q] = 0.0f;
    }
    F[P.a[54]+q] = 0.0f;
}

//  the predictor of the density: the old part of the transport (1 - theta) Q^n (one work item per entry)
NHF_INL void nhk_tq1(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const sfr f = 1.0f - P.r[22];
    F[P.a[10]+g] = f*F[P.a[39]+g];
    F[P.a[11]+g] = P.jdir==1 ? f*F[P.a[40]+g] : 0.0f;
}

//  the divergence of the layer transport of column (i,j), layer k (face lengths)
NHF_INL sfr nhf_tdiv(NHF_TP P, const device sfr *F, int i, int j, int k)
{
    const int g0 = P.a[18];
    const int q = nhf_s(P,i,j);
    const int c = nhf_c(P,i,j,k);
    const device sfr *tx = F + P.a[10];
    const device sfr *ty = F + P.a[11];

    sfr v = tx[c]*nhf_sg(F,g0,q,2) - tx[c-P.sjk]*nhf_sg(F,g0,q-P.jmax,2);

    if(P.jdir==1)
    v += ty[c]*nhf_sg(F,g0,q,3) - ty[c-P.kmax]*nhf_sg(F,g0,q-1,3);

    return v;
}

//  the predictor: wl1 of the own columns from the old transport (empty where it drains the column)
NHF_INL void nhk_tw1(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);
    if(B[P.a[58]+q]!=0)
    {
    F[P.a[15]+q] = F[P.a[12]+q];
    return;
    }

    sfr dv = 0.0f;
    for(int k=0; k<P.knoz; ++k)
    dv += F[P.a[29]+k+P.mg]*nhf_tdiv(P,F,i,j,k);

    F[P.a[15]+q] = nhf_max(F[P.a[12]+q] - P.dt*dv/nhf_sg(F,P.a[18],q,4),0.0f);
}

//  omega of the transport from the layer continuity (own columns)
NHF_INL void nhk_tom(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);
    const int K = P.knoz;
    device sfr *om = F + P.a[16] + q*(K+1);

    for(int k=0; k<=K; ++k)
    om[k] = 0.0f;

    if(B[P.a[58]+q]!=0)
    return;

    const sfr dw = (F[P.a[15]+q] - F[P.a[14]+q])/P.dt;
    const sfr ar = nhf_sg(F,P.a[18],q,4);
    sfr w = 0.0f;

    for(int k=0; k<K; ++k)
    {
    w -= F[P.a[29]+k+P.mg]*(dw + nhf_tdiv(P,F,i,j,k)/ar);
    om[k+1] = w;
    }
}

//  the boundary values of the open faces of the step per layer, the Thatcher-Harleman state (the step only); one work item
//  per boundary cell and layer (a[59]: per cell its faces, 5 numbers: the number, the faces in the order of the CPU)
NHF_INL void nhk_tbv(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int K = P.knoz;
    const int k = g%K;
    const device int *cf = I + P.a[59] + 5*(g/K);
    device sfr *tht = F + P.a[33];

    for(int m=0; m<cf[0]; ++m)
    {
        const int e = cf[1+m];

        if(F[P.a[19]+5*e]==0.0f)
        continue;

        const device int *L = I + P.a[20] + 10*e;
        const bool xf = L[2]==1;
        const int c = nhf_c(P,L[3],L[4],k);
        const sfr T = F[(xf ? P.a[10] : P.a[11]) + nhf_c(P,L[0],L[1],k)];
        const bool inw = sfr(L[9])*T>0.0f;

        if(P.ti[5]==0)
        {
            if(inw)
            tht[c] += P.dt;

            else
            tht[c] = 0.0f;
        }

        for(int n=0; n<P.ti[2]; ++n)
        {
            device sfr *thc = F + P.a[34+n];

            if(!inw && P.ti[5]==0)
            thc[c] = F[P.a[n]+c];

            sfr v;
            const sfr tt = tht[c];

            if(L[8]==1)
            v = P.r[8+n];

            else
            if(P.r[12]<=0.0f || tt>=P.r[12])
            v = P.r[10+n];

            else
            v = thc[c] + (P.r[10+n] - thc[c])*0.5f*(1.0f - nhf_cos(P.r[23]*tt/P.r[12]));

            F[P.a[17] + n*P.ti[7]*K + e*K + k] = v;
        }
    }
}

//  the horizontal diffusion part of the bound of a column (kh sum Hf L / dn of its open faces)
NHF_INL sfr nhf_tdif(NHF_TP P, const device sfr *F, int i, int j)
{
    if(P.r[5]<=0.0f)
    return 0.0f;

    const int g0 = P.a[18];
    const int q = nhf_s(P,i,j);
    const device sfr *Hx = F + P.a[31];
    const device sfr *Hy = F + P.a[32];
    const sfr kh = P.r[5];
    sfr dif = 0.0f;

    if(Hx[q]>0.0f)
    dif += kh*Hx[q]*nhf_sg(F,g0,q,2)/nhf_sg(F,g0,q,0);
    if(Hx[q-P.jmax]>0.0f)
    dif += kh*Hx[q-P.jmax]*nhf_sg(F,g0,q-P.jmax,2)/nhf_sg(F,g0,q-P.jmax,0);

    if(P.jdir==1)
    {
    if(Hy[q]>0.0f)
    dif += kh*Hy[q]*nhf_sg(F,g0,q,3)/nhf_sg(F,g0,q,1);
    if(Hy[q-1]>0.0f)
    dif += kh*Hy[q-1]*nhf_sg(F,g0,q-1,3)/nhf_sg(F,g0,q-1,1);
    }

    return dif;
}

//  the largest ratio of outflow plus diffusion to content of a layer over the step, per part of a row (as nhk_reduce)
NHF_INL void nhk_tred(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int part = g%NHF_RED;
    const int i = g/NHF_RED;
    const int jn = (P.knoy + NHF_RED - 1)/NHF_RED;
    const int ja = part*jn;
    const int jb = (ja + jn < P.knoy) ? ja + jn : P.knoy;
    const int g0 = P.a[18];
    const device sfr *tx = F + P.a[10];
    const device sfr *ty = F + P.a[11];
    sfr rmax = 0.0f;

    for(int j=ja; j<jb; ++j)
    {
        const int q = nhf_s(P,i,j);

        if(B[P.a[58]+q]!=0)
        continue;

        const sfr h = nhf_min(F[P.a[14]+q],F[P.a[15]+q]);

        if(h<=10.0f*P.a544)
        continue;

        const sfr dif = nhf_tdif(P,F,i,j);
        const sfr ar = nhf_sg(F,g0,q,4);

        for(int k=0; k<P.knoz; ++k)
        {
            const int c = nhf_c(P,i,j,k);
            const sfr te = tx[c]*nhf_sg(F,g0,q,2), tw = tx[c-P.sjk]*nhf_sg(F,g0,q-P.jmax,2);
            sfr outw = nhf_max(te,0.0f) + nhf_max(-tw,0.0f);
            sfr inw = nhf_max(-te,0.0f) + nhf_max(tw,0.0f);

            if(P.jdir==1)
            {
            const sfr tn = ty[c]*nhf_sg(F,g0,q,3), ts = ty[c-P.kmax]*nhf_sg(F,g0,q-1,3);
            outw += nhf_max(tn,0.0f) + nhf_max(-ts,0.0f);
            inw += nhf_max(-tn,0.0f) + nhf_max(ts,0.0f);
            }

            const sfr f = P.ti[0]==1 ? outw + dif : inw + 2.0f*outw + dif;
            rmax = nhf_max(rmax,P.dt*f/(ar*h));
        }
    }

    F[P.a[36] + i*NHF_RED + part] = rmax;
}

//  the start of a substep: Co = C, Cx = -1e30 (one work item per entry)
NHF_INL void nhk_tco(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    for(int n=0; n<P.ti[2]; ++n)
    {
    F[P.a[2+n]+g] = F[P.a[n]+g];
    F[P.a[4+n]+g] = -1.0e30f;
    }
}

//  pass 1 of a substep (flushed): the layers beyond the bound of the substep, their content mixed with their inflow
NHF_INL void nhk_tfl(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);

    if(B[P.a[58]+q]!=0)
    return;

    const int g0 = P.a[18];
    const sfr dts = P.r[15];
    const sfr wa = F[P.a[14]+q] + P.r[16]*(F[P.a[15]+q] - F[P.a[14]+q]);
    const sfr V = wa*nhf_sg(F,g0,q,4);
    const sfr dif = nhf_tdif(P,F,i,j);
    const int nf = P.jdir==1 ? 4 : 2;
    const int fd[4] = {1,1,2,2};
    const int fi[4] = {i,i-1,i,i};
    const int fj[4] = {j,j,j,j-1};
    const sfr sg[4] = {1.0f,-1.0f,1.0f,-1.0f};

    for(int k=0; k<P.knoz; ++k)
    {
        sfr inw = 0.0f, outw = 0.0f, tq[4], tt[4];

        for(int m=0; m<nf; ++m)
        {
        const int qf = nhf_s(P,fi[m],fj[m]);
        tt[m] = F[(fd[m]==1 ? P.a[10] : P.a[11]) + nhf_c(P,fi[m],fj[m],k)];
        tq[m] = sg[m]*tt[m]*nhf_sg(F,g0,qf,fd[m]==1 ? 2 : 3);
        outw += nhf_max(tq[m],0.0f);
        inw += nhf_max(-tq[m],0.0f);
        }

        const sfr f = P.ti[0]==1 ? outw + dif : inw + 2.0f*outw + dif;

        if(V>P.r[28] && dts*f<=P.r[26]*V)
        continue;

        const int c = nhf_c(P,i,j,k);

        for(int n=0; n<P.ti[2]; ++n)
        {
            const sfr co = F[P.a[2+n]+c];
            sfr num = V*co;

            for(int m=0; m<nf; ++m)
            if(tq[m]<0.0f)
            num -= dts*tq[m]*nhf_tfv(P,F,B,I,n,fd[m],fi[m],fj[m],k,tt[m],false);

            F[P.a[4+n]+c] = (V + dts*inw)>P.r[32] ? num/(V + dts*inw) : co;
        }
    }
}

//  the range of the values of every fluid column (all columns: the bounds of the substep)
NHF_INL void nhk_trg(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = (g/P.nk)%P.nj + P.j0;
    const int i = g/(P.nk*P.nj) + P.i0;

    if(!nhf_tfluid(P,B,i,j))
    return;

    const int q = nhf_s(P,i,j);

    for(int n=0; n<P.ti[2]; ++n)
    {
        const device sfr *C = F + P.a[2+n];
        sfr lo = C[nhf_c(P,i,j,0)], hi = lo;

        for(int k=1; k<P.knoz; ++k)
        {
        lo = nhf_min(lo,C[nhf_c(P,i,j,k)]);
        hi = nhf_max(hi,C[nhf_c(P,i,j,k)]);
        }

        F[P.a[23+n]+q] = lo;
        F[P.a[25+n]+q] = hi;
    }
}

//  the face values of the substep (pass 2: the faces of the own cells); P.form 1 the x-faces (i -1 .. knox-1), 2 the y-faces
NHF_INL void nhk_tfvk(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int k = g%P.nk + P.k0;
    const int j = (g/P.nk)%P.nj + P.j0;
    const int i = g/(P.nk*P.nj) + P.i0;
    const bool xf = P.form==1;

    if(!(nhf_tfluid(P,B,i,j) || (xf ? nhf_tfluid(P,B,i+1,j) : nhf_tfluid(P,B,i,j+1))))
    return;

    const int c = nhf_c(P,i,j,k);
    const sfr T = F[(xf ? P.a[10] : P.a[11]) + c];

    for(int n=0; n<P.ti[2]; ++n)
    F[P.a[(xf ? 6 : 8)+n]+c] = nhf_tfv(P,F,B,I,n,xf ? 1 : 2,i,j,k,T,true);
}

//  pass 2 of a substep: the fluxes, the column (implicit upwind advection with omega, diffusion; A 613 2 the TVD correction),
//  the bounds
NHF_INL void nhk_tsub(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);

    if(B[P.a[58]+q]!=0)
    return;

    const int K = P.knoz;
    const int mg = P.mg;
    const int g0 = P.a[18];
    const sfr dts = P.r[15];
    const device sfr *dzn = F + P.a[29];
    const device sfr *zp = F + P.a[30];
    const device sfr *tx = F + P.a[10];
    const device sfr *ty = F + P.a[11];
    const sfr w0 = F[P.a[14]+q], w1 = F[P.a[15]+q];
    const sfr wa = w0 + P.r[16]*(w1 - w0);
    const sfr wb = w0 + P.r[17]*(w1 - w0);

    if(wb<P.r[29])
    {
        for(int n=0; n<P.ti[2]; ++n)
        for(int k=0; k<K; ++k)
        {
        const int c = nhf_c(P,i,j,k);
        const sfr x = F[P.a[4+n]+c];
        if(x>-1.0e29f)
        F[P.a[n]+c] = x;
        }
        return;
    }

    const sfr A = nhf_sg(F,g0,q,4);
    const device sfr *om = F + P.a[16] + q*(K+1);
    const int bx0 = nhf_tbf(P,F,I,1,q), bx1 = nhf_tbf(P,F,I,1,q-P.jmax);
    const int by0 = P.jdir==1 ? nhf_tbf(P,F,I,2,q) : -1, by1 = P.jdir==1 ? nhf_tbf(P,F,I,2,q-1) : -1;
    const device sfr *Hx = F + P.a[31];
    const device sfr *Hy = F + P.a[32];
    const sfr kh = P.r[5];

    sfr ca[32], cb[32], cc[32], cr[32], cx[32], cs[32];

    for(int n=0; n<P.ti[2]; ++n)
    {
        // the column operator (built again per tracer: the elimination changes cb)
        for(int k=0; k<K; ++k)
        {
        ca[k] = 0.0f;
        cc[k] = 0.0f;
        cb[k] = dzn[k+mg]*wb;
        cs[k] = cb[k];
        }

        for(int k=0; k<K-1; ++k)
        {
            const int c = nhf_c(P,i,j,k);
            const sfr w = om[k+1];
            const sfr wp = nhf_max(w,0.0f), wm = nhf_max(-w,0.0f);
            const sfr kv = (P.a[28]>=0 ? 0.5f*(F[P.a[28]+c] + F[P.a[28]+c+1]) : 0.5f*(F[P.a[27]+c] + F[P.a[27]+c+1])/P.r[6]) + P.r[7];
            const sfr dz = wb*(zp[k+1+mg] - zp[k+mg]);
            const sfr D = dz>0.0f ? kv/dz : 0.0f;

            cb[k] += dts*(wp + D);
            cc[k] = -dts*(wm + D);
            cb[k+1] += dts*(wm + D);
            ca[k+1] = -dts*(wp + D);
            cs[k] += dts*(wp - wm);
            cs[k+1] += dts*(wm - wp);
        }

        {
        const sfr ct = cb[K-1] + dts*om[K];
        const sfr cm = 0.5f*dzn[K-1+mg]*wb;
        cs[K-1] = ct>=cm ? cs[K-1] + dts*om[K] : cm + ca[K-1];
        cb[K-1] = nhf_max(ct,cm);
        }

        const device sfr *C = F + P.a[2+n];
        const device sfr *Cx = F + P.a[4+n];
        const device sfr *fvx = F + P.a[6+n];
        const device sfr *fvy = F + P.a[8+n];
        sfr ilo = 1.0e30f, ihi = -1.0e30f;

        for(int k=0; k<K; ++k)
        {
            const int c = nhf_c(P,i,j,k);
            const sfr dz = dzn[k+mg];
            sfr Fh = 0.0f, v, T;

            T = tx[c]; v = fvx[c];
            Fh += T*v*nhf_sg(F,g0,q,2);
            if(T<0.0f) { ilo = nhf_min(ilo,v); ihi = nhf_max(ihi,v); }

            T = tx[c-P.sjk]; v = fvx[c-P.sjk];
            Fh -= T*v*nhf_sg(F,g0,q-P.jmax,2);
            if(-T<0.0f) { ilo = nhf_min(ilo,v); ihi = nhf_max(ihi,v); }

            if(P.jdir==1)
            {
            T = ty[c]; v = fvy[c];
            Fh += T*v*nhf_sg(F,g0,q,3);
            if(T<0.0f) { ilo = nhf_min(ilo,v); ihi = nhf_max(ihi,v); }

            T = ty[c-P.kmax]; v = fvy[c-P.kmax];
            Fh -= T*v*nhf_sg(F,g0,q-1,3);
            if(-T<0.0f) { ilo = nhf_min(ilo,v); ihi = nhf_max(ihi,v); }
            }

            if(kh>0.0f)
            {
                if(Hx[q]>0.0f && bx0<0)
                Fh -= kh*Hx[q]*(C[c+P.sjk] - C[c])/nhf_sg(F,g0,q,0)*nhf_sg(F,g0,q,2);
                if(Hx[q-P.jmax]>0.0f && bx1<0)
                Fh -= kh*Hx[q-P.jmax]*(C[c-P.sjk] - C[c])/nhf_sg(F,g0,q-P.jmax,0)*nhf_sg(F,g0,q-P.jmax,2);

                if(P.jdir==1)
                {
                if(Hy[q]>0.0f && by0<0)
                Fh -= kh*Hy[q]*(C[c+P.kmax] - C[c])/nhf_sg(F,g0,q,1)*nhf_sg(F,g0,q,3);
                if(Hy[q-1]>0.0f && by1<0)
                Fh -= kh*Hy[q-1]*(C[c-P.kmax] - C[c])/nhf_sg(F,g0,q-1,1)*nhf_sg(F,g0,q-1,3);
                }
            }

            // the tracer over the open boundary faces of the cell, inward positive (the log)
            const int bb[4] = {bx0,bx1,by0,by1};

            for(int m=0; m<4; ++m)
            {
                const int b = bb[m];

                if(b<0)
                continue;

                const device int *L = I + P.a[20] + 10*b;
                const bool xb = L[2]==1;
                const int cf = nhf_c(P,L[0],L[1],k);
                const int qf = nhf_s(P,L[0],L[1]);
                const sfr Tf = F[(xb ? P.a[10] : P.a[11]) + cf];
                const sfr Lf = nhf_sg(F,g0,qf,xb ? 2 : 3);

                F[P.a[52]+n*P.imax*P.jmax+q] += dts*sfr(L[9])*Tf*F[P.a[(xb ? 6 : 8)+n]+cf]*Lf*dz;
            }

            cr[k] = dz*(wa*C[c] - dts*Fh/A);
        }

        // A 613 2: the explicit TVD correction of the vertical advection
        if(P.ti[1]==2 && P.ti[0]>1)
        for(int k=0; k<K-1; ++k)
        {
            const sfr w = om[k+1];

            if(w==0.0f)
            continue;

            const int ku = w>0.0f ? k : k+1, kd = w>0.0f ? k+1 : k, kuu = w>0.0f ? k-1 : k+2;
            const int cu_ = nhf_c(P,i,j,ku), cd_ = nhf_c(P,i,j,kd);

            if(Cx[cu_]>-1.0e29f || Cx[cd_]>-1.0e29f)
            continue;

            const sfr cu = C[cu_], cd = C[cd_];
            const sfr cuu = (kuu>=0 && kuu<K) ? C[nhf_c(P,i,j,kuu)] : cu;
            const sfr hu = dzn[ku+mg]*wa;
            sfr nu = hu>P.r[28] ? nhf_abs(w)*dts/hu : 1.0f;
            nu = nu>1.0f ? 1.0f : nu;

            const sfr fc = dts*w*0.5f*(1.0f-nu)*nhf_tlim(P,cu-cuu,cd-cu);
            cr[k] -= fc;
            cr[k+1] += fc;
        }

        // single precision (ti[8] 1): the elimination with the row sums cs (the volumes of the layers and the advection),
        // without the difference of the large diffusion terms of a thin column (cb' = e - cc, e = cs - ca e'/cb')
        if(P.ti[8]==1)
        {
            sfr e = cs[0];

            for(int k=1; k<K; ++k)
            {
                const sfr w = ca[k]/cb[k-1];
                e = cs[k] - w*e;
                cb[k] = e - cc[k];
                cr[k] -= w*cr[k-1];
            }
        }

        else
        for(int k=1; k<K; ++k)
        {
            const sfr w = ca[k]/cb[k-1];
            cb[k] -= w*cc[k-1];
            cr[k] -= w*cr[k-1];
        }

        cx[K-1] = cr[K-1]/cb[K-1];

        for(int k=K-2; k>=0; --k)
        cx[k] = (cr[k] - cc[k]*cx[k+1])/cb[k];

        // the bounds: the columns around and the inflow values
        sfr lo = ilo, hi = ihi;
        const int nb[5][2] = {{0,0},{1,0},{-1,0},{0,1},{0,-1}};

        for(int m=0; m<(P.jdir==1 ? 5 : 3); ++m)
        if(m==0 || nhf_tfluid(P,B,i+nb[m][0],j+nb[m][1]))
        {
        const int s2 = nhf_s(P,i+nb[m][0],j+nb[m][1]);
        lo = nhf_min(lo,F[P.a[23+n]+s2]);
        hi = nhf_max(hi,F[P.a[25+n]+s2]);
        }

        for(int k=0; k<K; ++k)
        {
            const sfr tol = P.r[27]*(1.0f + nhf_abs(hi) + nhf_abs(lo));
            sfr v = cx[k];

            if(v>hi+tol || v<lo-tol)
            {
            F[P.a[54]+q] += 1.0f;
            const sfr vc = nhf_min(nhf_max(v,lo),hi);
            F[P.a[53]+n*P.imax*P.jmax+q] += (vc - v)*dzn[k+mg]*wb*A;
            v = vc;
            }

            F[P.a[n]+nhf_c(P,i,j,k)] = v;
        }
    }
}

//  -------------------------------------------------------------------------------------------------------- density
NHF_INL sfr nhf_teos(NHF_TP P, sfr S, sfr T)
{
    if(P.ti[3]==2)
    {
        const sfr T2=T*T, T3=T2*T, T4=T3*T, T5=T4*T;
        // (the constants of UNESCO 1981 in r[33] .. r[47], as the CPU has them)
        const sfr rw = P.r[33] + P.r[34]*T + P.r[35]*T2 + P.r[36]*T3 + P.r[37]*T4 + P.r[38]*T5;
        const sfr a = P.r[39] + P.r[40]*T + P.r[41]*T2 + P.r[42]*T3 + P.r[43]*T4;
        const sfr b = P.r[44] + P.r[45]*T + P.r[46]*T2;
        const sfr c = P.r[47];
        const sfr Sp = S>0.0f ? S : 0.0f;
        return rw + a*Sp + b*Sp*nhf_sqrt(Sp) + c*Sp*Sp;
    }

    // single precision (ti[8] 1): rho - rho0, the anomaly keeps its digits
    if(P.ti[8]==1)
    return P.r[0]*(P.r[2]*(S - P.r[4]) - P.r[1]*(T - P.r[3]));

    return P.r[0]*(1.0f - P.r[1]*(T - P.r[3]) + P.r[2]*(S - P.r[4]));
}

//  the density of all cells (every column; the layers below and above from the bottom and the top layer)
NHF_INL void nhk_trho(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = (g/P.nk)%P.nj + P.j0;
    const int i = g/(P.nk*P.nj) + P.i0;
    const int K = P.knoz;
    device sfr *RO = F + P.a[41];

    for(int k=0; k<K; ++k)
    {
    const int c = nhf_c(P,i,j,k);
    const sfr S = F[P.a[0]+c];
    const sfr T = P.ti[2]>1 ? F[P.a[1]+c] : P.r[3];
    RO[c] = nhf_teos(P,S,T);
    }

    const int c0 = nhf_c(P,i,j,0);
    RO[c0-1] = RO[c0];
    RO[c0+K] = RO[c0+K-1];
}

//  the height of the centre of layer k of column q (bed + sigma WL; in single precision above the still water level)
NHF_INL sfr nhf_tz(NHF_TP P, const device sfr *F, int q, int k)
{
    return F[P.a[46]+q] + F[P.a[30]+k+P.mg]*F[P.a[38]+q];
}

//  baroclinic_column: p' = g int_z^eta (rho - rho0) dz' at the layer centres of column (a,b)
NHF_INL void nhf_tbcol(NHF_TP P, const device sfr *F, int a, int b, thread sfr *Pp)
{
    const int K = P.knoz;
    const int q = nhf_s(P,a,b);
    const sfr g = P.g;
    const bool sm = P.ti[4]!=2;
    sfr r[32], z[32], dr[32], dz[32];

    for(int k=0; k<K; ++k)
    {
    r[k] = F[P.a[41]+nhf_c(P,a,b,k)] - P.r[49];
    z[k] = nhf_tz(P,F,q,k);
    }

    const sfr eta = F[P.a[46]+q] + F[P.a[38]+q];

    if(K==1)
    {
    Pp[0] = g*r[0]*(eta - z[0]);
    return;
    }

    for(int k=0; k<K; ++k)
    {
        const int ka = k<K-1 ? k : K-2, kb = k>0 ? k-1 : 0;
        const sfr ru = r[ka+1] - r[ka], rd = r[kb+1] - r[kb];
        const sfr zu = z[ka+1] - z[ka], zd = z[kb+1] - z[kb];
        const sfr c = 2.0f*ru*rd;

        dr[k] = c>P.r[30] ? c/(ru + rd) : 0.0f;
        dz[k] = (zu + zd)>0.0f ? 2.0f*zu*zd/(zu + zd) : 0.0f;
    }

    const sfr c2 = 0.5f*(r[K-1] - r[K-2])*(eta - z[K-1])/(z[K-1] - z[K-2]);
    Pp[K-1] = g*(r[K-1] + c2)*(eta - z[K-1]);

    const sfr f12 = P.r[25];

    for(int k=K-2; k>=0; --k)
    {
        sfr v = (r[k+1] + r[k])*(z[k+1] - z[k]);

        if(sm)
        v -= P.r[24]*((dr[k+1] - dr[k])*(z[k+1] - z[k] - f12*(dz[k+1] + dz[k])) - (dz[k+1] - dz[k])*(r[k+1] - r[k] - f12*(dr[k+1] + dr[k])));

        Pp[k] = Pp[k+1] + 0.5f*g*v;
    }
}

NHF_INL bool nhf_twet(NHF_TP P, const device sfr *F, const device nhf_u8 *B, int a, int b)
{
    const int q = nhf_s(P,a,b);
    return B[P.a[22]+q]>0 && F[P.a[38]+q]>P.a544;
}

NHF_INL sfr nhf_tharm(sfr a, sfr b, sfr e)
{
    const sfr c = 2.0f*a*b;
    return c>e ? c/(a+b) : 0.0f;
}

//  baroclinic_face: the normal component of (1/rho0) grad_z p' on the open faces between two wet cells, per layer; the x-faces
//  i -1 .. knox-1 (P.form 1), the y-faces j -1 .. knoy-1 (P.form 2), columns kind
NHF_INL void nhk_tbcf(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const bool xf = P.form==1;
    const int K = P.knoz;
    const int q = nhf_s(P,i,j);
    device sfr *BF = F + (xf ? P.a[42] : P.a[43]);
    const int c0 = nhf_c(P,i,j,0);

    for(int k=0; k<K; ++k)
    BF[c0+k] = 0.0f;

    const int ri = xf ? i+1 : i, rj = xf ? j : j+1;

    if(!(F[(xf ? P.a[31] : P.a[32])+q]>0.0f && nhf_twet(P,F,B,i,j) && nhf_twet(P,F,B,ri,rj)))
    return;

    const int lli = xf ? i-1 : i, llj = xf ? j : j-1;
    const int rri = xf ? ri+1 : ri, rrj = xf ? rj : rj+1;
    const sfr dn = nhf_sg(F,P.a[18],q,xf ? 0 : 1);
    const sfr g9 = P.g, rho0 = P.r[0];
    const bool sm = P.ti[4]!=2;
    const bool hl = sm && nhf_tfluid(P,B,lli,llj) && F[P.a[38]+nhf_s(P,lli,llj)]>P.a544;
    const bool hr = sm && nhf_tfluid(P,B,rri,rrj) && F[P.a[38]+nhf_s(P,rri,rrj)]>P.a544;

    sfr pl[32], pr[32];
    nhf_tbcol(P,F,i,j,pl);
    nhf_tbcol(P,F,ri,rj,pr);

    const sfr f12 = P.r[25];
    const device sfr *RO = F + P.a[41];
    const int ql = q, qr = nhf_s(P,ri,rj), qll = nhf_s(P,lli,llj), qrr = nhf_s(P,rri,rrj);

    for(int k=0; k<K; ++k)
    {
        const sfr rL = RO[nhf_c(P,i,j,k)] - P.r[49], rR = RO[nhf_c(P,ri,rj,k)] - P.r[49];
        const sfr fc = rR - rL, az = nhf_tz(P,F,qr,k) - nhf_tz(P,F,ql,k);

        sfr v = (rR + rL)*az;

        if(sm)
        {
            const sfr fl = hl ? rL - (RO[nhf_c(P,lli,llj,k)] - P.r[49]) : fc;
            const sfr zl = hl ? nhf_tz(P,F,ql,k) - nhf_tz(P,F,qll,k) : az;
            const sfr fr = hr ? (RO[nhf_c(P,rri,rrj,k)] - P.r[49]) - rR : fc;
            const sfr zr = hr ? nhf_tz(P,F,qrr,k) - nhf_tz(P,F,qr,k) : az;

            const sfr dRl = nhf_tharm(fl,fc,P.r[30]), dRr = nhf_tharm(fc,fr,P.r[30]);
            const sfr dZl = nhf_tharm(zl,az,P.r[30]), dZr = nhf_tharm(az,zr,P.r[30]);

            v -= P.r[24]*((dRr - dRl)*(az - f12*(dZr + dZl)) - (dZr - dZl)*(fc - f12*(dRr + dRl)));
        }

        BF[c0+k] = ((pr[k] - pl[k]) + 0.5f*g9*v)/(dn*rho0);
    }
}

//  baroclinic: the cell vector from the faces of the cell (own columns)
NHF_INL void nhk_tbcc(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const int q = nhf_s(P,i,j);
    const int K = P.knoz;
    const int c = nhf_c(P,i,j,0);
    device sfr *Bx = F + P.a[44];
    device sfr *By = F + P.a[45];

    for(int k=0; k<K; ++k)
    {
    Bx[c+k] = 0.0f;
    By[c+k] = 0.0f;
    }

    if(!nhf_twet(P,F,B,i,j))
    return;

    const device sfr *Hx = F + P.a[31];
    const device sfr *Hy = F + P.a[32];
    const device sfr *BFx = F + P.a[42];
    const device sfr *BFy = F + P.a[43];
    const int g0 = P.a[18];

    const bool oe = Hx[q]>0.0f && nhf_twet(P,F,B,i+1,j);
    const bool ow = Hx[q-P.jmax]>0.0f && nhf_twet(P,F,B,i-1,j);
    const bool on = P.jdir==1 && Hy[q]>0.0f && nhf_twet(P,F,B,i,j+1);
    const bool os = P.jdir==1 && Hy[q-1]>0.0f && nhf_twet(P,F,B,i,j-1);
    const int na = (oe?1:0) + (ow?1:0), nb = (on?1:0) + (os?1:0);

    if(na==0 && nb==0)
    return;

    // the second-order time levels of one grid: a wall side counts as a face without force (ti[9]: the walls)
    sfr da = sfr(na), db = sfr(nb);

    if(P.ti[9]>=0)
    {
    const device sfr *wl = F + P.ti[9] + 4*q;
    if(na>0) da += wl[0] + wl[1];
    if(nb>0) db += wl[2] + wl[3];
    }

    sfr ax=1.0f, ay=0.0f, bx=0.0f, by=1.0f;

    if(P.cv>=0)
    {
        ax = ay = bx = by = 0.0f;
        if(oe) {ax+=nhf_sg(F,g0,q,5); ay+=nhf_sg(F,g0,q,6);}
        if(ow) {ax+=nhf_sg(F,g0,q-P.jmax,5); ay+=nhf_sg(F,g0,q-P.jmax,6);}
        if(on) {bx+=nhf_sg(F,g0,q,7); by+=nhf_sg(F,g0,q,8);}
        if(os) {bx+=nhf_sg(F,g0,q-1,7); by+=nhf_sg(F,g0,q-1,8);}

        const sfr la = nhf_sqrt(ax*ax+ay*ay), lb = nhf_sqrt(bx*bx+by*by);
        if(la>0.0f) {ax/=la; ay/=la;}
        if(lb>0.0f) {bx/=lb; by/=lb;}
    }

    const sfr det = ax*by - ay*bx;

    for(int k=0; k<K; ++k)
    {
        const sfr ga = na>0 ? ((oe?BFx[c+k]:0.0f) + (ow?BFx[c+k-P.sjk]:0.0f))/da : 0.0f;
        const sfr gb = nb>0 ? ((on?BFy[c+k]:0.0f) + (os?BFy[c+k-P.kmax]:0.0f))/db : 0.0f;
        sfr gx=0.0f, gy=0.0f;

        if(na>0 && nb>0 && nhf_abs(det)>P.r[31])
        {
        gx = (ga*by - ay*gb)/det;
        gy = (ax*gb - ga*bx)/det;
        }

        else
        if(na>0)
        {
        gx = ga*ax;
        gy = ga*ay;
        }

        else
        {
        gx = gb*bx;
        gy = gb*by;
        }

        Bx[c+k] = gx;
        By[c+k] = P.jdir==1 ? gy : 0.0f;
    }
}

//  A 623: the buoyancy frequency N^2 at the layer centres of every column (nhflow_n2; cells kind with nk 1)
NHF_INL void nhk_tn2(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = (g/P.nk)%P.nj + P.j0;
    const int i = g/(P.nk*P.nj) + P.i0;
    const int q = nhf_s(P,i,j);
    const int K = P.knoz;
    const sfr h = F[P.a[38]+q];
    device sfr *N2 = F + P.a[49];

    if(K<2 || !(h>P.a544))
    {
    for(int k=0; k<K; ++k)
    N2[nhf_c(P,i,j,k)] = 0.0f;
    return;
    }

    sfr r[32], z[32];

    for(int k=0; k<K; ++k)
    {
    const int c = nhf_c(P,i,j,k);
    r[k] = nhf_teos(P,F[P.a[0]+c],P.ti[2]>1 ? F[P.a[1]+c] : P.r[3]);
    z[k] = nhf_tz(P,F,q,k);
    }

    for(int k=0; k<K; ++k)
    {
    const int k0 = k>0 ? k-1 : 0, k1 = k<K-1 ? k+1 : K-1;
    N2[nhf_c(P,i,j,k)] = -(P.g/P.r[0])*(r[k1] - r[k0])/(z[k1] - z[k0]);
    }
}

//  ghosts: the values of the cells that are not fluid from the first fluid one of the eight around, the layers below and
//  above every column (every column of the rank; cells kind with nk 1)
NHF_INL void nhk_tgh(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int j = (g/P.nk)%P.nj + P.j0;
    const int i = g/(P.nk*P.nj) + P.i0;
    const int K = P.knoz;
    const int c = nhf_c(P,i,j,0);
    const int off[8][2] = {{1,0},{-1,0},{0,1},{0,-1},{1,1},{1,-1},{-1,1},{-1,-1}};

    for(int n=0; n<P.ti[2]; ++n)
    {
        device sfr *C = F + P.a[n];

        if(!nhf_tfluid(P,B,i,j))
        for(int m=0; m<8; ++m)
        {
            const int a = i+off[m][0], b = j+off[m][1];

            if(P.jdir==0 && off[m][1]!=0)
            continue;

            if(nhf_tfluid(P,B,a,b))
            {
            const int s = nhf_c(P,a,b,0);
            for(int k=0; k<K; ++k)
            C[c+k] = C[s+k];
            break;
            }
        }

    C[c-1] = C[c];
    C[c+K] = C[c+K-1];
    }
}

//  si_old_closed: no old discharge on a closed face (P.form 1 the x-faces, 2 the y-faces of SLICELOOP1/2 as nhk_sasm;
//  P.form 3 the boundary faces with a level: n = sbw); a: [0] H of the faces, [1] Qn, [2] qn, [3] the flags of the faces
//  (B), [4] the faces (I), [6] Hx, [7] Hy, [8] Qxn, [9] Qyn, [10] qxn, [11] qyn
NHF_INL void nhk_tsold(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    if(P.form==3)
    {
        const device int *L = I + P.a[4] + 10*g;

        if(L[8]!=2)
        return;

        const bool xf = L[2]==1;
        const int qf = nhf_s(P,L[0],L[1]);

        if(F[(xf ? P.a[6] : P.a[7])+qf]>0.0f)
        return;

        F[(xf ? P.a[10] : P.a[11])+qf] = 0.0f;
        const int c = nhf_c(P,L[0],L[1],0);
        for(int k=0; k<P.knoz; ++k)
        F[(xf ? P.a[8] : P.a[9])+c+k] = 0.0f;
        return;
    }

    const int j = g%P.nj + P.j0;
    const int i = g/P.nj + P.i0;
    const bool xf = P.form==1;

    if(xf ? i>=P.knox-P.ulast : (P.jdir!=1 || j>=P.knoy-P.vlast))
    return;

    const int q = nhf_s(P,i,j);

    if(B[P.a[3]+q]==0 || F[P.a[0]+q]>0.0f)
    return;

    F[P.a[2]+q] = 0.0f;
    const int c = nhf_c(P,i,j,0);
    for(int k=0; k<P.knoz; ++k)
    F[P.a[1]+c+k] = 0.0f;
}

//  the sums of the log per part of a row (as nhk_reduce): per tracer the mass, the inflow, the clipped mass, the range of
//  the wet cells; the clipped values (12 numbers)
NHF_INL void nhk_tst(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int part = g%NHF_RED;
    const int i = g/NHF_RED;
    const int jn = (P.knoy + NHF_RED - 1)/NHF_RED;
    const int ja = part*jn;
    const int jb = (ja + jn < P.knoy) ? ja + jn : P.knoy;
    const int NS = P.imax*P.jmax;
    sfr m[2] = {0.0f,0.0f}, bi[2] = {0.0f,0.0f}, cl[2] = {0.0f,0.0f}, lo[2] = {1.0e30f,1.0e30f}, hi[2] = {-1.0e30f,-1.0e30f};
    sfr nv = 0.0f;

    for(int j=ja; j<jb; ++j)
    {
        const int q = nhf_s(P,i,j);

        if(B[P.a[58]+q]!=0)
        continue;

        // the multi-block grid: the own cells (a[61]; not the ring of the native grid, not the cells around a block)
        if(P.a[61]>=0 && B[P.a[61]+q]==0)
        continue;

        nv += F[P.a[54]+q];
        const sfr h = F[P.a[38]+q];
        const sfr ar = nhf_sg(F,P.a[18],q,4);

        for(int n=0; n<P.ti[2]; ++n)
        {
            const device sfr *C = F + P.a[n] + nhf_c(P,i,j,0);

            for(int k=0; k<P.knoz; ++k)
            m[n] += F[P.a[29]+k+P.mg]*h*C[k]*ar;

            bi[n] += F[P.a[52]+n*NS+q];
            cl[n] += F[P.a[53]+n*NS+q];

            if(h>P.a544)
            for(int k=0; k<P.knoz; ++k)
            {
            lo[n] = nhf_min(lo[n],C[k]);
            hi[n] = nhf_max(hi[n],C[k]);
            }
        }
    }

    device sfr *r = F + P.a[55] + 12*(i*NHF_RED + part);
    r[0] = m[0]; r[1] = m[1]; r[2] = bi[0]; r[3] = bi[1]; r[4] = cl[0]; r[5] = cl[1];
    r[6] = nv; r[7] = lo[0]; r[8] = lo[1]; r[9] = hi[0]; r[10] = hi[1]; r[11] = 0.0f;
}

//  the gauges (gauge_values): per gauge and tracer the depth mean, the bottom and the top layer of its cell (one work item per
//  gauge, a[57] its column, -1 none)
NHF_INL void nhk_tgv(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int q = I[P.a[57]+g];
    const int nt = P.ti[2];
    device sfr *v = F + P.a[56] + 3*nt*g;

    for(int n=0; n<nt; ++n)
    {
    v[3*n] = 0.0f;
    v[3*n+1] = 0.0f;
    v[3*n+2] = 0.0f;
    }

    if(q<0)
    return;

    const int i = q/P.jmax + P.imin, j = q%P.jmax + P.jmin;

    for(int n=0; n<nt; ++n)
    {
        const device sfr *C = F + P.a[n] + nhf_c(P,i,j,0);
        sfr cm = 0.0f;

        for(int k=0; k<P.knoz; ++k)
        cm += F[P.a[29]+k+P.mg]*C[k];

        v[3*n] = cm;
        v[3*n+1] = C[0];
        v[3*n+2] = C[P.knoz-1];
    }
}

)

#endif
