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

#ifndef NHFLOW_DEVICE_KERNELS_MB_H_
#define NHFLOW_DEVICE_KERNELS_MB_H_

//  The multi-block grid on a device (nhflow_device_mb.cpp): all grids in one memory (nhf_arena).  The cells around the blocks
//  and the ring of the native grid take the values of the cells they stand for (nhflow_amr::fill_level0, si_fill3, si_fillF):
//  one work item per fill, 8 numbers each (a[0]): the source grid (-1: zero), its column, the first cell of the column,
//  the first node of the column (the F7 arrays), the same of the destination.  a[1]: the table of the offsets per grid and
//  slot (a[2] slots per grid, a[3] grids), then the kind of every slot (0 a slice, 1 K layers, 2 K+1 nodes, 3 a slice of
//  bytes).  The fields of a launch: a[4] of them, their slots a[5] ..

#define NHF_DEVICE_SOURCE_MB(...)                                            \
    static const char *const nhf_kernel_source_mb = #__VA_ARGS__;            \
    namespace nhk32 { __VA_ARGS__ }                                          \
    namespace nhk64 { __VA_ARGS__ }

NHF_DEVICE_SOURCE_MB(

//  the coupled system of eta and the pressure of several grids (nhflow_device_nh.cpp): the columns around the grids of a vector
//  of the solver from the columns they stand for; a: [0] the list (4 numbers: the grid and the place of the source, of the
//  target), [1] the start of the vector per grid; ti[6] the unknowns of a column
NHF_INL void nhk_cfill(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device int *e = I + P.a[0] + 4*g;
    const device int *t = I + P.a[1];
    device sfr *y = F + t[e[2]] + e[3];
    const device sfr *x = F + t[e[0]] + e[1];

    for(int r=0; r<P.ti[6]; ++r)
    y[r] = x[r];
}

//  the scalars slot (ti[8]) + g of all grids: their sum, the largest (form 1, g 1), into every grid; a: [1] the start of the
//  scalars per grid, [2] the grids
NHF_INL void nhk_cgs(const nhf_par P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device int *t = I + P.a[1];
    const int q = P.ti[8]+g;
    sfr s = 0.0f;

    for(int n=0; n<P.a[2]; ++n)
    {
    const sfr v = F[t[n]+q];
    if(P.form==1 && g==1)
    s = v<=s ? s : v;
    else
    s += v;
    }

    for(int n=0; n<P.a[2]; ++n)
    F[t[n]+q] = s;
}

NHF_INL void nhk_mbfill(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device int *e = I + P.a[0] + 8*g;
    const int sg = e[0], dg = e[4];
    const int ns = P.a[2];
    const int K = P.knoz;
    const device int *tab = I + P.a[1];
    const device int *kind = tab + P.a[3]*ns;

    for(int m=0; m<P.a[4]; ++m)
    {
        const int s = P.a[5+m];
        const int kd = kind[s];
        const int dof = tab[dg*ns + s];
        const int sof = sg>=0 ? tab[sg*ns + s] : 0;

        if(kd==0)
        F[dof + e[5]] = sg>=0 ? F[sof + e[1]] : 0.0f;

        else
        if(kd==1)
        for(int k=0; k<K; ++k)
        F[dof + e[6] + k] = sg>=0 ? F[sof + e[2] + k] : 0.0f;

        else
        if(kd==2)
        for(int k=0; k<=K; ++k)
        F[dof + e[7] + k] = sg>=0 ? F[sof + e[3] + k] : 0.0f;

        else
        B[dof + e[5]] = sg>=0 ? B[sof + e[1]] : 0;
    }
}

//  the river outflow of a block (B 60 with G 54 2 on the +i face, nhflow_curv::pair_bc on the curvilinear grid): the normal
//  velocity of the three ghost cells of a layer of an outflow cell advected out and kept outwards, the tangential one zero
//  gradient.  Per entry (4 numbers at a[0]): the cell, the cell before it, its column; a[1], a[2] the pair u, v, a[3] the
//  geometry of the columns (NHF_SG: 21 1/width1), r[0] the mean outflow velocity Uo (ioflow_amr_block::discharge_nhflow)
NHF_INL void nhk_rivout(NHF_TP P, int e, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device int *L = I + P.a[0] + 4*e;
    const int a = L[0], am = L[1], q = L[2];
    const sfr nx = F[P.cv + 45*q];
    const sfr ny = F[P.cv + 45*q + 1];
    device sfr *u = F + P.a[1];
    device sfr *v = F + P.a[2];

    const sfr un = u[a]*nx + v[a]*ny, unm = u[am]*nx + v[am]*ny;
    const sfr ut = -u[a]*ny + v[a]*nx;
    const sfr iw = F[P.a[3] + 24*q + 21];

    for(int r=1; r<=3; ++r)
    {
        const sfr t = r==1 ? un - P.dt*iw*P.r[0]*(un-unm) : un;
        const sfr ung = t>0.0f ? t : 0.0f;
        const int g = a + r*P.sjk;
        u[g] = ung*nx - ut*ny;
        v[g] = ung*ny + ut*nx;
    }
}

//  The refined patches (G 1, nhflow_amr::si_step with patches): the cells around the patches of a level (fill_stage, si_fill3,
//  si_fillF), the coarse faces next to the patches (the hooks of the fluxes, si_match_faces, si_match_layers) and the covered
//  cells (restrict_surface, restrict_momentum).

//  the weights of nhflow_amr::pweights without the shoreline (G 30 0: a cell counts if flagslice4 > 0): the 5x5 cells around
//  the coarse cell, centre at the column c of fs (stride sJ of i), the child (ox, oy); bicubic where the 4x4 cells are fluid
//  (pord 4), else biquadratic on the 3x3
NHF_INL void nhf_pw(const device nhf_u8 *fs, int c, int sJ, int ox, int oy, int pord, thread sfr *w)
{
    for(int m=0; m<25; ++m)
    w[m] = 0.0f;

    const sfr cp0 = -0.0546875f, cp1 = 0.8203125f, cp2 = 0.2734375f, cp3 = -0.0390625f;

    if(oy==0)
    {
        const int a0 = (ox>0) ? -1 : -2;
        bool fullc = (pord>=4);
        for(int a=a0; a<a0+4 && fullc; ++a)
        if(fs[c + a*sJ]==0)
        fullc = false;
        if(fullc)
        {
            for(int a=0; a<4; ++a)
            {
            const int m = ox>0 ? a : 3-a;
            w[(a0+a+2)*5+2] = m==0 ? cp0 : (m==1 ? cp1 : (m==2 ? cp2 : cp3));
            }
            return;
        }
        const sfr x = 0.25f*sfr(ox);
        w[12] = 1.0f;
        if(fs[c + sJ]>0 && fs[c - sJ]>0)
        {
            w[17] += 0.5f*x + 0.5f*x*x;
            w[7] += -0.5f*x + 0.5f*x*x;
            w[12] -= x*x;
        }
        return;
    }

    if(pord>=4)
    {
        bool fullc = true;
        const int a0 = (ox>0) ? -1 : -2, b0 = (oy>0) ? -1 : -2;
        for(int a=a0; a<a0+4 && fullc; ++a)
        for(int b=b0; b<b0+4 && fullc; ++b)
        if(fs[c + a*sJ + b]==0)
        fullc = false;

        if(fullc)
        {
            sfr wx[4], wy[4];
            for(int m=0; m<4; ++m)
            {
                const int mx = ox>0 ? m : 3-m, my = oy>0 ? m : 3-m;
                wx[m] = mx==0 ? cp0 : (mx==1 ? cp1 : (mx==2 ? cp2 : cp3));
                wy[m] = my==0 ? cp0 : (my==1 ? cp1 : (my==2 ? cp2 : cp3));
            }
            for(int a=0; a<4; ++a)
            for(int b=0; b<4; ++b)
            w[(a0+a+2)*5+(b0+b+2)] = wx[a]*wy[b];
            return;
        }
    }

    const bool ex = fs[c + sJ]>0 && fs[c - sJ]>0;
    const bool ey = fs[c + 1]>0 && fs[c - 1]>0;
    const bool exy = ex && ey && fs[c + sJ + 1]>0 && fs[c - sJ + 1]>0 && fs[c + sJ - 1]>0 && fs[c - sJ - 1]>0;

    const sfr x = 0.25f*sfr(ox), y = 0.25f*sfr(oy);

    w[12] = 1.0f;

    if(ex)
    {
        w[17] += 0.5f*x + 0.5f*x*x;
        w[7] += -0.5f*x + 0.5f*x*x;
        w[12] -= x*x;
    }
    if(ey)
    {
        w[13] += 0.5f*y + 0.5f*y*y;
        w[11] += -0.5f*y + 0.5f*y*y;
        w[12] -= y*y;
    }
    if(exy)
    {
        const sfr cc = 0.25f*x*y;
        w[18] += cc; w[8] -= cc; w[16] -= cc; w[6] += cc;
    }
}

//  the weighted sum of the 5x5 cells (pqw, pq3w, pcol): f at the centre, strides sI of i, sJ of j
NHF_INL sfr nhf_pws(const device sfr *f, int sI, int sJ, const thread sfr *w)
{
    sfr r = 0.0f;
    for(int di=-2; di<=2; ++di)
    for(int dj=-2; dj<=2; ++dj)
    {
        const sfr c = w[(di+2)*5+(dj+2)];
        if(c!=0.0f)
        r += c*f[di*sI + dj*sJ];
    }
    return r;
}

//  the cells around the patches of a level: one work item per cell, 16 numbers each (a[0]): the source grid (-1: none), the
//  kind (0 a copy, 1 interpolated from the coarser grid, 3 zero), its column, the first cell, the first node of its column,
//  the child ox, oy, the strides of the source (columns in i; cells in i, j; nodes in i, j), the destination grid, its column,
//  first cell, first node.  a[1] the table of the slots (a[2] per grid, a[3] grids, then their kinds); a[4] the mode:
//  0 the fields of the slots a[6] .. (a[5] of them, K layers: si_fill3), 1 omega (the slot a[6], K+1 nodes: si_fillF), 2 the
//  state of fill_stage (eta, wet, deep, U, V, W; WL from eta and the depth of the patch, UH = WL U); the slots of the flags
//  of the source a[20], the depth a[21], eta a[22], WL a[23], wet a[24], deep a[25], U .. WH a[26] .. a[31]; ti[1] pord
NHF_INL void nhk_lvfill(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device int *e = I + P.a[0] + 16*g;
    const int sg = e[0], kind = e[1], dg = e[12];
    const int ns = P.a[2];
    const int K = P.knoz;
    const device int *tab = I + P.a[1];
    const bool sv = sg>=0 && kind!=3;

    sfr w[25];
    for(int m=0; m<25; ++m)
    w[m] = 0.0f;

    if(sv && kind==1)
    nhf_pw(B + tab[sg*ns + P.a[20]],e[2],e[7],e[5],e[6],P.ti[1],w);
    else
    w[12] = 1.0f;

    const int mode = P.a[4];

    if(mode==0)
    {
        for(int m=0; m<P.a[5]; ++m)
        {
            const int s = P.a[6+m];
            device sfr *d = F + tab[dg*ns + s] + e[14];
            const device sfr *f = sv ? F + tab[sg*ns + s] + e[3] : F;

            for(int k=0; k<K; ++k)
            d[k] = !sv ? 0.0f : (kind==0 ? f[k] : nhf_pws(f+k,e[8],e[9],w));
        }
        return;
    }

    if(mode==1)
    {
        const int s = P.a[6];
        device sfr *d = F + tab[dg*ns + s] + e[15];
        const device sfr *f = sv ? F + tab[sg*ns + s] + e[4] : F;

        for(int k=0; k<=K; ++k)
        d[k] = !sv ? 0.0f : (kind==0 ? f[k] : nhf_pws(f+k,e[10],e[11],w));
        return;
    }

    // fill_stage
    const sfr eta = !sv ? 0.0f : (kind==0 ? F[tab[sg*ns + P.a[22]] + e[2]] : nhf_pws(F + tab[sg*ns + P.a[22]] + e[2],e[7],1,w));
    const nhf_u8 wt = sv ? B[tab[sg*ns + P.a[24]] + e[2]] : 0;
    const nhf_u8 dp = sv ? B[tab[sg*ns + P.a[25]] + e[2]] : 0;

    sfr wl = eta + F[tab[dg*ns + P.a[21]] + e[13]];
    wl = wl>P.a544 ? wl : P.a544;

    F[tab[dg*ns + P.a[22]] + e[13]] = eta;
    F[tab[dg*ns + P.a[23]] + e[13]] = wl;
    B[tab[dg*ns + P.a[24]] + e[13]] = wt;
    B[tab[dg*ns + P.a[25]] + e[13]] = dp;

    for(int m=0; m<3; ++m)
    {
        device sfr *u = F + tab[dg*ns + P.a[26+m]] + e[14];
        device sfr *uh = F + tab[dg*ns + P.a[29+m]] + e[14];
        const device sfr *f = sv ? F + tab[sg*ns + P.a[26+m]] + e[3] : F;

        for(int k=0; k<K; ++k)
        {
            const sfr v = !sv ? 0.0f : (kind==0 ? f[k] : nhf_pws(f+k,e[8],e[9],w));
            u[k] = v;
            uh[k] = wl*v;
        }
    }
}

//  the coarse faces next to the patches take the mean of the two fine faces (with the sign of the coarse face): one work item
//  per coarse face, 12 numbers each (a[0]): the grid, the direction (1 x, 2 y), the column and the first cell of the face; the
//  patch, the direction of its faces, the column and the first cell of the two fine faces, the sign.  a[1] .. a[3] the table
//  as nhk_lvfill; a[4] pairs of slots (the x- and the y-faces) from a[5]
NHF_INL void nhk_lvmatch(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device int *e = I + P.a[0] + 12*g;
    const int dg = e[0], sg = e[4];
    const sfr sgn = P.form==1 ? 1.0f : sfr(e[10]);     // (1: coefficients)
    const int ns = P.a[2];
    const int K = P.knoz;
    const device int *tab = I + P.a[1];
    const device int *kd = tab + P.a[3]*ns;

    for(int m=0; m<P.a[4]; ++m)
    {
        const int ds = P.a[5+2*m + (e[1]==1 ? 0 : 1)];
        const int ss = P.a[5+2*m + (e[5]==1 ? 0 : 1)];
        device sfr *d = F + tab[dg*ns + ds];
        const device sfr *s = F + tab[sg*ns + ss];

        if(kd[ds]==0)
        d[e[2]] = sgn*(0.5f*(s[e[6]] + s[e[8]]));
        else
        for(int k=0; k<K; ++k)
        d[e[3]+k] = sgn*(0.5f*(s[e[7]+k] + s[e[9]+k]));
    }
}

//  the covered cells: the mean of their four children (restrict_surface: WL, eta, deta/dt; restrict_momentum: UH, VH, WH and
//  U = UH/WL): one work item per covered cell, 12 numbers each (a[0]): the grid, its column, its first cell; the patch, the
//  column and the first cell of the children (i0, j0), (i0+1, j0), (i0, j0+1), (i0+1, j0+1).  The weights of the children at
//  a[11] in F (4 per cell; the curvilinear grid: the areas, else none: the mean, ti[2] 1).  The slots a[20] ..: WL, eta, the
//  depth, deta/dt, UH, VH, WH, U, V, W.  ti[3] 1 (single precision): eta from the children's eta and depths, not WL - depth
NHF_INL void nhk_lvrest(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device int *e = I + P.a[0] + 12*g;
    const int dg = e[0], sg = e[3];
    const int ns = P.a[2];
    const int K = P.knoz;
    const device int *tab = I + P.a[1];
    const bool curv = P.ti[2]==0;
    const device sfr *cw = F + P.a[11] + 4*g;

    // a field of the four children: their mean, per area on the curvilinear grid
    const device sfr *f;
    sfr r;

    sfr wl, det;
    f = F + tab[sg*ns + P.a[20]];
    wl = curv ? cw[0]*f[e[4]] + cw[1]*f[e[6]] + cw[2]*f[e[8]] + cw[3]*f[e[10]] : 0.25f*(f[e[4]] + f[e[6]] + f[e[8]] + f[e[10]]);
    f = F + tab[sg*ns + P.a[23]];
    det = curv ? cw[0]*f[e[4]] + cw[1]*f[e[6]] + cw[2]*f[e[8]] + cw[3]*f[e[10]] : 0.25f*(f[e[4]] + f[e[6]] + f[e[8]] + f[e[10]]);

    // eta of the coarse cell: WL - depth, as the mean of eta of the children and the depths (single precision: the digits of
    // a small level on deep water)
    sfr et;
    f = F + tab[sg*ns + P.a[21]];
    et = curv ? cw[0]*f[e[4]] + cw[1]*f[e[6]] + cw[2]*f[e[8]] + cw[3]*f[e[10]] : 0.25f*(f[e[4]] + f[e[6]] + f[e[8]] + f[e[10]]);
    f = F + tab[sg*ns + P.a[22]];
    const sfr dpf = curv ? cw[0]*f[e[4]] + cw[1]*f[e[6]] + cw[2]*f[e[8]] + cw[3]*f[e[10]] : 0.25f*(f[e[4]] + f[e[6]] + f[e[8]] + f[e[10]]);

    F[tab[dg*ns + P.a[20]] + e[1]] = wl;
    F[tab[dg*ns + P.a[21]] + e[1]] = P.ti[3]==1 ? et + (dpf - F[tab[dg*ns + P.a[22]] + e[1]]) : wl - F[tab[dg*ns + P.a[22]] + e[1]];
    F[tab[dg*ns + P.a[23]] + e[1]] = det;

    const sfr wlvl = (wl>=0.0f ? wl : -wl)>P.a544 ? wl : 1.0e20f;

    for(int m=0; m<3; ++m)
    {
        f = F + tab[sg*ns + P.a[24+m]];
        device sfr *uh = F + tab[dg*ns + P.a[24+m]] + e[2];
        device sfr *u = F + tab[dg*ns + P.a[27+m]] + e[2];

        for(int k=0; k<K; ++k)
        {
            r = curv ? cw[0]*f[e[5]+k] + cw[1]*f[e[7]+k] + cw[2]*f[e[9]+k] + cw[3]*f[e[11]+k]
                     : 0.25f*(f[e[5]+k] + f[e[7]+k] + f[e[9]+k] + f[e[11]+k]);
            uh[k] = r;
            u[k] = r/wlvl;
        }
    }
}

//  The eta system of all level-0 grids on the GPU alone (nhflow_device_mb::gsolve): the rows of the own cells of the grids into
//  level 0 of the REEFMG hierarchy of all grids, whose arrays lie in B (kmg), as si_eta2D::assemble after si_eta2D::wd_rows,
//  and the residual b - A eta of the start in the row-sum form, rhs - react eta - sum c (eta - eta_nb): the differences of
//  eta, not the products (the digits of a small level on deep water).  One work item per own cell, 4 numbers each (a[0]):
//  the grid, the cell (its slice index), its place in level 0, the faces towards cells outside the domain (1 i+1, 2 i-1,
//  4 j+1, 8 j-1; flagslice4 < 0: Dirichlet, the level of the cell in the right-hand side).  The face factors at a[1] in F
//  (4 per cell, n s w e: 1/DXN, 1/DYN or the face lengths over the area of the curvilinear grid); the wet pattern at a[2] in F
//  (one per cell; ti[0] 1: all wet, the first pass, si_eta2D::wd_start).  The arrays of the grids at a[3] in I (8 per grid):
//  eta, ax, ay, bdiag, rhsW - depth, depth, the stride of i.  The byte offsets in B of level 0: a[4] P, a[5] N (i+1),
//  a[6] S (i-1), a[7] W (j+1), a[8] E (j-1), a[9] F, a[10] the right-hand side b (the floor of the reduction of the solve,
//  reefmg_device::set_floor; 0 at the other places, nhk_kbz)
NHF_INL void nhk_krows(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device int *e = I + P.a[0] + 4*g;
    const device int *t = I + P.a[3] + 8*e[0];
    const int q = e[1], r = e[2], m = e[3];
    const int st = t[6];
    const device sfr *eta = F + t[0];
    const device sfr *ax = F + t[1];
    const device sfr *ay = F + t[2];
    const device sfr *fc = F + P.a[1] + 4*g;

    const sfr cn = ax[q]*fc[0];
    const sfr cs = ax[q-st]*fc[1];
    const sfr cw = ay[q]*fc[2];
    const sfr ce = ay[q-1]*fc[3];

    const sfr pw = P.ti[0]==1 ? 1.0f : F[P.a[2]+g];
    if(P.ti[0]==1)
    F[P.a[2]+g] = 1.0f;
    const bool wet = pw>0.5f;
    const sfr react = (wet ? pw : 0.0f) + F[t[3]+q];
    const sfr rhs = wet ? F[t[4]+q] + (1.0f-pw)*F[t[5]+q] : F[t[4]+q] + F[t[5]+q];

    const sfr x = eta[q];
    sfr pp = react + cn + cs + cw + ce;
    sfr res = rhs - react*x;
    sfr b = rhs;
    if((m&1) && cn!=0.0f) b += cn*eta[q+st];
    if((m&2) && cs!=0.0f) b += cs*eta[q-st];
    if((m&4) && cw!=0.0f) b += cw*eta[q+1];
    if((m&8) && ce!=0.0f) b += ce*eta[q-1];
    if(cn!=0.0f) res -= cn*(x - eta[q+st]);
    if(cs!=0.0f) res -= cs*(x - eta[q-st]);
    if(cw!=0.0f) res -= cw*(x - eta[q+1]);
    if(ce!=0.0f) res -= ce*(x - eta[q-1]);

    sfr an = (m&1) ? 0.0f : -cn;
    sfr as = (m&2) ? 0.0f : -cs;
    sfr aw = (m&4) ? 0.0f : -cw;
    sfr ae = (m&8) ? 0.0f : -ce;

    if(pp<=0.0f)
    {
    pp = 1.0f;
    an = as = aw = ae = 0.0f;
    res = 0.0f;
    b = x;
    }

    ((device float*)(B + P.a[4]))[r] = float(pp);
    ((device float*)(B + P.a[5]))[r] = float(an);
    ((device float*)(B + P.a[6]))[r] = float(as);
    ((device float*)(B + P.a[7]))[r] = float(aw);
    ((device float*)(B + P.a[8]))[r] = float(ae);
    ((device float*)(B + P.a[9]))[r] = float(res);
    ((device float*)(B + P.a[10]))[r] = float(b);
}

//  ... the right-hand side 0 at the places of level 0 that are no own cell (a[5] the activity in B, a[10] b)
NHF_INL void nhk_kbz(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    if(B[P.a[5]+g]==0)
    ((device float*)(B + P.a[10]))[g] = 0.0f;
}

//  a launch queued behind the solve it follows (ti[1] 1): it runs only if the solve has stopped (the scalar "done" of
//  reefmg_device::krylov_gpu, byte offset a[19] in B, is not 0) with a finite residual (a[20]); the host sends it again after
//  more iterations
NHF_INL bool nhf_kgo(NHF_TP P, const device nhf_u8 *B)
{
    if(P.ti[1]!=1)
    return true;
    const float rn = *((const device float*)(B + P.a[20]));
    return *((const device float*)(B + P.a[19]))!=0.0f && rn>=0.0f && rn<1.0e30f;
}

//  ... the correction of the solve, level 0 u (byte offset a[4] in B), added to eta of the own cells (the entries of nhk_krows)
NHF_INL void nhk_kupd(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    if(!nhf_kgo(P,B))
    return;

    const device int *e = I + P.a[0] + 4*g;
    const device int *t = I + P.a[3] + 8*e[0];
    F[t[0]+e[1]] += sfr(((const device float*)(B + P.a[4]))[e[2]]);
}

//  ... the wet pattern of the next pass on the device (si_eta2D::wd_update): pw = 1 where eta + depth > 0 or the cell is not
//  coupled (no open face, no bdiag), else 0; the pattern of the pass before kept at a[11] in F (the entries and the table as
//  nhk_krows: a[0], a[3]; the pattern a[2])
NHF_INL void nhk_kwd(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    if(!nhf_kgo(P,B))
    return;

    const device int *e = I + P.a[0] + 4*g;
    const device int *t = I + P.a[3] + 8*e[0];
    const int q = e[1], st = t[6];
    const device sfr *ax = F + t[1];
    const device sfr *ay = F + t[2];
    const sfr bd = F[t[3]+q];

    const bool coupled = ax[q]>0.0f || ax[q-st]>0.0f || bd>0.0f || (P.jdir==1 && (ay[q]>0.0f || ay[q-1]>0.0f));
    const sfr pn = (F[t[0]+q] + F[t[5]+q]>0.0f || !coupled) ? 1.0f : 0.0f;

    F[P.a[11]+g] = F[P.a[2]+g];
    F[P.a[2]+g] = pn;
}

//  ... the dry islands (si_eta2D::wd_islands): a dry row reaches an exit if it has bdiag > 0 or an open face towards a wet row,
//  a cell that is no own cell of its grid (outside it, another grid, no cell) ...  The neighbours at a[12] in I (4 per entry:
//  the entries of i+1, i-1, j+1, j-1, -1 none), the reach at a[13] in I (2 wet, 1 reached, 0 not yet)
NHF_INL bool nhf_kopen(NHF_TP P, const device sfr *ax, const device sfr *ay, int q, int st, int d)
{
    if(d==0) return ax[q]>0.0f;
    if(d==1) return ax[q-st]>0.0f;
    if(P.jdir!=1) return false;
    if(d==2) return ay[q]>0.0f;
    return ay[q-1]>0.0f;
}

NHF_INL void nhk_kseed(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    device int *R = I + P.a[13];
    if(F[P.a[2]+g]>0.5f)
    {
    R[g] = 2;
    return;
    }

    const device int *e = I + P.a[0] + 4*g;
    const device int *t = I + P.a[3] + 8*e[0];
    const device int *nb = I + P.a[12] + 4*g;
    const int q = e[1], st = t[6];
    const device sfr *ax = F + t[1];
    const device sfr *ay = F + t[2];

    bool ex = F[t[3]+q]>0.0f;
    for(int d=0; d<4; ++d)
    if(nhf_kopen(P,ax,ay,q,st,d) && (nb[d]<0 || F[P.a[2]+nb[d]]>0.5f))
    ex = true;

    R[g] = ex ? 1 : 0;
}

//  ... one sweep of the reach through the open faces between dry rows
NHF_INL void nhk_kreach(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    device int *R = I + P.a[13];
    if(R[g]!=0)
    return;

    const device int *e = I + P.a[0] + 4*g;
    const device int *t = I + P.a[3] + 8*e[0];
    const device int *nb = I + P.a[12] + 4*g;
    const int q = e[1], st = t[6];
    const device sfr *ax = F + t[1];
    const device sfr *ay = F + t[2];

    for(int d=0; d<4; ++d)
    if(nb[d]>=0 && R[nb[d]]==1 && nhf_kopen(P,ax,ay,q,st,d))
    {
    R[g] = 1;
    return;
    }
}

//  ... the rows whose pattern changed and the dry rows not reached: partial sums over a[15] entries each (P.n entries in all,
//  a[16] of them), into a[14] in F (2 per work item)
NHF_INL void nhk_kcnt(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device int *R = I + P.a[13];
    const int b = P.a[15];
    const int e1 = (g+1)*b < P.a[16] ? (g+1)*b : P.a[16];
    sfr c = 0.0f, u = 0.0f;
    for(int m=g*b; m<e1; ++m)
    {
    if((F[P.a[2]+m]>0.5f) != (F[P.a[11]+m]>0.5f)) c += 1.0f;
    if(R[m]==0) u += 1.0f;
    }
    F[P.a[14]+2*g] = c;
    F[P.a[14]+2*g+1] = u;
}

//  ... their sums (one work item) into a[17] in F
NHF_INL void nhk_ksum(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    sfr c = 0.0f, u = 0.0f;
    for(int m=0; m<P.a[18]; ++m)
    {
    c += F[P.a[14]+2*m];
    u += F[P.a[14]+2*m+1];
    }
    F[P.a[17]] = c;
    F[P.a[17]+1] = u;
}

//  ... the ghost cells of the faces of the open water level take their level (nhflow_amr::rsi_bound): two numbers per cell
//  (a[0]), the place of eta in F and of the level in F
NHF_INL void nhk_kbcl(NHF_TP P, int g, device sfr *F, device nhf_u8 *B, device int *I)
{
    const device int *e = I + P.a[0] + 2*g;
    F[e[0]] = F[e[1]];
}

)

#endif
