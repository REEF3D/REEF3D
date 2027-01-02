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

#ifndef NHFLOW_DEVICE_KERNELS_EDGE_H_
#define NHFLOW_DEVICE_KERNELS_EDGE_H_

//  The open edges of NHFLOW on a device (N 60; iowave_nhflow_tide.cpp): the Riemann (B 520 method 3), Flather (4),
//  clamped level (5) and clamped discharge (6) edges with the background of B 510-514 / B 523 at their boundary faces
//  (nhflow_device_waves.h: the host gives it every step).  Written in the same subset of C++ and MSL as
//  nhflow_device_kernels.h (stringified into nhf_kernel_source_edge for the Metal GPU).
//
//    nhk_edge    iowave::nhflow_open_edges at the start of the step (inflow_nhflow): the ghost cells of U, V, W, UH,
//                VH, WH of the state from the characteristics (Riemann), the level of the interior and the background
//                (Flather, clamped level) or the discharge (clamped discharge, B 525), and those of the momenta of
//                the stage outputs as copies of them (nhflow_open_edges_rk); the ghost level of the step (edge_h)
//    nhk_edgewl  iowave::nhflow_open_edges_wl in every stage (fsfinflow_nhflow, before the ghost cells of the level):
//                the ghost level of the Riemann and clamped level edges of the step, else the level of the edge cell
//    nhk_oflux   ghostcell::start1V, start2V at an open edge (inflow, outflow 1): the fluxes of the boundary faces
//                from the ghost cell of the state, FEx = UH, FU = UH U + 0.5 g eta^2 + g eta d, FV = VH U, FW = WH U
//                (part 0 the continuity flux after the reconstruction, part 1 the momentum fluxes after the level)

#define NHF_DEVICE_SOURCE_EDGE(...)                                          \
    static const char *const nhf_kernel_source_edge = #__VA_ARGS__;          \
    namespace nhk32 { __VA_ARGS__ }                                          \
    namespace nhk64 { __VA_ARGS__ }

NHF_DEVICE_SOURCE_EDGE(

//  one work item per edge cell e
//  a: [0] the edge cells (i, j, side), [1] per side the method (0..4), B 525 Q given (5..9) and a
//  profiled background (B 513, 10..14), [2] the background at
//  the faces (3 per cell: eta, u, v), [3] its profile (knoz per cell), [4] r(t) Q per side, [5] the ghost level of the
//  step (2 per cell: h, eta; out), [6] U, [7] V, [8] W, [9] UH, [10] VH, [11] WH of the state, [12..14] UH, VH, WH of
//  stage 1, [15..17] of stage 2 (-1: RK2), [18] WL, [19] eta of the state, [20] depth, [21] wet, [22] DZN, [23] DXN,
//  [24] DYN, [25] the number of edge cells, [26] B 98 0 (the x- ghost cells of iowave::nhflow_inflow_plain), [27] the
//  curvilinear grid: normals and lengths of the edge faces
NHF_INL void nhk_edge(const nhf_par P, int e, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int i = I[P.a[0]+3*e];
    const int j = I[P.a[0]+3*e+1];
    const int side = I[P.a[0]+3*e+2];
    const int method = I[P.a[1]+side];
    const int hasq = I[P.a[1]+5+side];

    // the open side of a coast: the ghost cells from the host (nhflow_device::lateral_start)
    if(method==7)
    return;

    const int di = side==1 ? -1 : (side==2 ? 1 : 0);
    const int dj = side==3 ? -1 : (side==4 ? 1 : 0);
    const bool xedge = side<=2;
    const sfr nn = xedge ? sfr(-di) : sfr(-dj);
    const int q = nhf_s(P,i,j);

    device sfr *U  = F + P.a[6];
    device sfr *V  = F + P.a[7];
    device sfr *W  = F + P.a[8];
    device sfr *UH = F + P.a[9];
    device sfr *VH = F + P.a[10];
    device sfr *WH = F + P.a[11];

    const sfr h0 = F[P.a[20]+q];
    const sfr hi = F[P.a[18]+q];
    const sfr ei = F[P.a[19]+q];
    const int wet = B[P.a[21]+q];

    const bool skip = wet==0 || hi<=1.0e-6f || (h0<=1.0e-6f && method!=6);

    if(!skip)
    {
        const sfr g = P.g;
        const sfr eb = F[P.a[2]+3*e];
        const sfr ub = F[P.a[2]+3*e+1];
        const sfr vb = F[P.a[2]+3*e+2];

        // the curvilinear grid (G 50): [27] the inward unit normal of the edge face and its length (3 per cell)
        const bool cv = P.cv>=0;
        const sfr cx = cv ? F[P.a[27]+3*e] : 0.0f;
        const sfr cy = cv ? F[P.a[27]+3*e+1] : 0.0f;

        // the depth average of the normal velocity of the edge cell (iowave::nhflow_col_ubar); the curvilinear grid: of
        // both components along the inward normal of the face, times nn
        sfr ui = 0.0f;
        if(cv)
        {
        sfr su = 0.0f, sv = 0.0f;
        for(int k=0; k<P.knoz; ++k)
        su += U[nhf_c(P,i,j,k)]*F[P.a[22]+k+P.mg];
        for(int k=0; k<P.knoz; ++k)
        sv += V[nhf_c(P,i,j,k)]*F[P.a[22]+k+P.mg];
        ui = nn*(su*cx + sv*cy);
        }
        else
        for(int k=0; k<P.knoz; ++k)
        ui += (xedge ? U[nhf_c(P,i,j,k)] : V[nhf_c(P,i,j,k)])*F[P.a[22]+k+P.mg];

        // clamped discharge with B 525: Q / the area of the wet cells of the edge
        sfr uq = 0.0f;
        if(method==6 && hasq==1)
        {
            sfr area = 0.0f;
            for(int m=0; m<P.a[25]; ++m)
            if(I[P.a[0]+3*m+2]==side)
            {
            const int im = I[P.a[0]+3*m];
            const int jm = I[P.a[0]+3*m+1];
            const int qm = nhf_s(P,im,jm);

            if(B[P.a[21]+qm]==1)
            area += F[P.a[18]+qm]*(cv ? F[P.a[27]+3*m+2] : (xedge ? F[P.a[24]+jm+P.mg] : F[P.a[23]+im+P.mg]));
            }

            uq = area>1.0e-12f ? F[P.a[4]+side]/area : 0.0f;
        }

        // the normal velocity of the background (inward)
        const sfr ubn = cv ? ub*cx + vb*cy : (xedge ? nn*ub : nn*vb);
        const sfr unb = ubn;
        const sfr uni = nn*ui;
        sfr ung, hg, eg;

        // the level of the interior above still water: the CPU's WL - depth; in single precision eta itself
        const sfr de = sizeof(sfr)==4 ? ei : hi-h0;

        if(method==3)
        {
            const sfr hb = nhf_max(h0+eb,1.0e-6f);
            const sfr Rin  = unb + 2.0f*nhf_sqrt(g*hb);
            const sfr Rout = uni - 2.0f*nhf_sqrt(g*hi);

            hg  = (Rin-Rout)*(Rin-Rout)/(16.0f*g);
            ung = 0.5f*(Rin+Rout);
            eg = hg - h0;

            // single precision: the level of the ghost cell above still water without the cancellation of hg - h0,
            // (Rin - Rout)^2/(16 g) - h0 with S = sqrt(g hb) + sqrt(g hi), d = unb - uni
            if(sizeof(sfr)==4)
            {
            const sfr sb = nhf_sqrt(hb*hi);
            const sfr S = nhf_sqrt(g*hb) + nhf_sqrt(g*hi);
            const sfr dd = unb - uni;
            const sfr ebs = (h0+eb>1.0e-6f) ? eb : hb - h0;
            eg = 0.25f*(ebs + ei) + (h0*(ebs + ei) + ebs*ei)/(2.0f*(sb + h0)) + S*dd/(4.0f*g) + dd*dd/(16.0f*g);

            // the normal velocity without the cancellation of sqrt(g hb) - sqrt(g hi) in deep water (80 m/s at 650 m):
            // 0.5 (unb + uni) + g (hb - hi) / S, hb - hi = eb - eta of the interior
            ung = 0.5f*(unb + uni) + g*(ebs - ei)/S;
            }
        }
        else
        if(method==4)
        {
            hg = hi;
            eg = de;
            ung = ubn - nhf_sqrt(g/hi)*(de - eb);
        }
        else
        if(method==5)
        {
            hg = nhf_max(h0+eb,1.0e-6f);
            eg = (sizeof(sfr)==4 && h0+eb>1.0e-6f) ? eb : hg - h0;
            ung = uni;
        }
        else
        {
            hg = hi;
            eg = de;
            ung = hasq==1 ? uq : ubn;
        }

        F[P.a[5]+2*e] = hg;
        F[P.a[5]+2*e+1] = eg;

        const bool in = ung>0.0f;
        const bool prof = in && I[P.a[1]+10+side]==1;

        for(int k=0; k<P.knoz; ++k)
        {
            const int n = nhf_c(P,i,j,k);
            sfr ug, vg;

            if(xedge)
            {
            ug = nn*ung;
            vg = in ? vb : V[n];
            }
            else
            {
            vg = nn*ung;
            ug = in ? ub : U[n];
            }

            // inflow with a vertical profile of the background current (B 513)
            if(prof)
            {
                const sfr fp = F[P.a[3]+e*P.knoz+k];

                if(xedge)
                {
                ug = nn*ung*fp;
                vg = vb*fp;
                }
                else
                {
                vg = nn*ung*fp;
                ug = ub*fp;
                }
            }

            // the curvilinear grid: the normal part from the characteristics, the tangential part (-cy, cx) of the
            // background or of the interior
            if(cv)
            {
                const sfr tx = -cy, ty = cx;
                const sfr fp = prof ? F[P.a[3]+e*P.knoz+k] : 1.0f;
                const sfr ut = in ? (ub*fp)*tx + (vb*fp)*ty : U[n]*tx + V[n]*ty;

                ug = (ung*fp)*cx + ut*tx;
                vg = (ung*fp)*cy + ut*ty;
            }

            const sfr wg = in ? 0.0f : W[n];

            for(int s=1; s<=3; ++s)
            {
                const int c = nhf_c(P,i+s*di,j+s*dj,k);
                U[c] = ug;
                V[c] = vg;
                W[c] = wg;
                UH[c] = hg*ug;
                VH[c] = hg*vg;
                WH[c] = hg*wg;
            }
        }
    }
    else
    if(P.a[26]==1 && side==1)
    {
        // B 98 0: iowave::nhflow_inflow_plain at the start of the step (p->Ui 0: no W 10 on the device)
        for(int k=0; k<P.knoz; ++k)
        for(int s=1; s<=3; ++s)
        {
            const int c = nhf_c(P,i-s,j,k);
            U[c] = V[c] = W[c] = 0.0f;
            UH[c] = VH[c] = WH[c] = 0.0f;
        }
    }

    // the momenta of the stage outputs (iowave::nhflow_open_edges_rk): copies of the state
    for(int k=0; k<P.knoz; ++k)
    for(int s=1; s<=3; ++s)
    {
        const int c = nhf_c(P,i+s*di,j+s*dj,k);

        for(int r=0; r<2; ++r)
        {
            const int b = 12 + 3*r;

            if(P.a[b]<0)
            continue;

            F[P.a[b]+c]   = UH[c];
            F[P.a[b+1]+c] = VH[c];
            F[P.a[b+2]+c] = WH[c];
        }
    }
}

//  one work item per edge cell e
//  a: [0] the edge cells, [1] the methods, [5] the ghost level of the step (h, eta), [18] WL of the stage, [19] eta of
//  the stage output, [20] depth
NHF_INL void nhk_edgewl(const nhf_par P, int e, device sfr *F, device nhf_u8 *B, device int *I)
{
    const int i = I[P.a[0]+3*e];
    const int j = I[P.a[0]+3*e+1];
    const int side = I[P.a[0]+3*e+2];
    const int method = I[P.a[1]+side];
    const int di = side==1 ? -1 : (side==2 ? 1 : 0);
    const int dj = side==3 ? -1 : (side==4 ? 1 : 0);
    const int q = nhf_s(P,i,j);

    device sfr *WL = F + P.a[18];
    device sfr *E  = F + P.a[19];

    // Riemann, clamped level, open side of a coast: the ghost level of the step; Flather, clamped discharge: zero gradient
    const sfr hs = F[P.a[5]+2*e];
    const bool own = (method==3 || method==5 || method==7) && hs>0.0f;
    const sfr hg = own ? hs : WL[q];
    const sfr eg = own ? F[P.a[5]+2*e+1] : (sizeof(sfr)==4 ? E[q] : WL[q] - F[P.a[20]+q]);

    for(int s=1; s<=3; ++s)
    {
        const int c = nhf_s(P,i+s*di,j+s*dj);
        WL[c] = hg;
        E[c] = eg;
    }
}

//  one work item per open face (5 numbers: the face, the ghost cell of the state, its column, the column of the depth
//  of the face, 0 x 1 y)
//  a: [0] the list, [1] part (0 the continuity flux, 1 the momentum fluxes), [2] UH, [3] VH, [4] WH of the state,
//  [5] U, [6] V of the state, [7] eta of the stage output, [8] DFXD, [9] DFYD, [10] FXE, [11] FXU, [12] FXV, [13] FXW,
//  [14] FYE, [15] FYU, [16] FYV, [17] FYW
NHF_INL void nhk_oflux(const nhf_par P, int e, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device int *L = I + P.a[0] + 5*e;
    const int f = L[0];
    const int c = L[1];
    const int y = L[4];

    const sfr uh = F[P.a[2]+c];
    const sfr vh = F[P.a[3]+c];
    const sfr wh = F[P.a[4]+c];

    // the curvilinear grid (nhflow_curv::bc_fluxes): through the normal of the face, the normal velocity of the ghost cell
    if(P.cv>=0)
    {
    const int nq = f/P.kmax;
    const sfr nx = nhf_cg(P,F,nq,y==0 ? 0 : 2);
    const sfr ny = nhf_cg(P,F,nq,y==0 ? 1 : 3);

    if(P.a[1]==0)
    {
    F[P.a[y==0 ? 10 : 14]+f] = uh*nx + vh*ny;
    return;
    }

    const sfr et = F[P.a[7]+L[2]];
    const sfr dd = F[P.a[y==0 ? 8 : 9]+L[3]];
    const sfr un = F[P.a[5]+c]*nx + F[P.a[6]+c]*ny;

    F[P.a[y==0 ? 11 : 15]+f] = uh*un + 0.5f*P.g*et*et*nx + P.g*et*dd*nx;
    F[P.a[y==0 ? 12 : 16]+f] = vh*un + 0.5f*P.g*et*et*ny + P.g*et*dd*ny;
    F[P.a[y==0 ? 13 : 17]+f] = wh*un;
    return;
    }

    if(P.a[1]==0)
    {
    F[P.a[y==0 ? 10 : 14]+f] = y==0 ? uh : vh;
    return;
    }

    const sfr et = F[P.a[7]+L[2]];
    const sfr un = y==0 ? F[P.a[5]+c] : F[P.a[6]+c];

    if(y==0)
    {
    const sfr dd = F[P.a[8]+L[3]];
    F[P.a[11]+f] = uh*un + 0.5f*P.g*et*et + P.g*et*dd;
    F[P.a[12]+f] = vh*un;
    F[P.a[13]+f] = wh*un;
    }
    else
    {
    const sfr dd = F[P.a[9]+L[3]];
    F[P.a[16]+f] = vh*un + 0.5f*P.g*et*et + P.g*et*dd;
    F[P.a[15]+f] = uh*un;
    F[P.a[17]+f] = wh*un;
    }
}

//  the curvilinear grid (G 50, nhflow_curv::pair_bc after ghostcell::start4V of U, V or UH, VH): the ghost cells of the side
//  walls mirror the normal velocity of the wall face; one work item per ghost cell (4 numbers: the ghost cell, its
//  source, the column of the face, 1 a face i+1/2, 2 j+1/2); a: [0] the list, [1] u, [2] v
NHF_INL void nhk_pair(const nhf_par P, int e, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device int *L = I + P.a[0] + 4*e;
    const int gg = L[0];
    const int a = L[1];
    const int fq = L[2];
    const sfr nx = nhf_cg(P,F,fq,L[3]==1 ? 0 : 2);
    const sfr ny = nhf_cg(P,F,fq,L[3]==1 ? 1 : 3);

    device sfr *u = F + P.a[1];
    device sfr *v = F + P.a[2];

    const sfr un = u[a]*nx + v[a]*ny;
    u[gg] = u[a] - 2.0f*un*nx;
    v[gg] = v[a] - 2.0f*un*ny;
}

)

#endif
