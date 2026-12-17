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

)

#endif
