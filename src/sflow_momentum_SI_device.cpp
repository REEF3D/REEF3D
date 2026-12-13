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

#include"sflow_momentum_SI.h"
#include"sflow_device.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"ioflow.h"
#include<vector>

// SFLOW on a device (A 270), semi-implicit step: the open boundaries of a step.
//
// On the CPU, si_begin sets the ghost cells of the open edges (inflow: ioflow, iowave) and bc_setup turns them into
// the boundary faces of the step: a discharge, a level, or a radiating condition q_in = A - B eta^{n+1}. Both read
// only the cells along the edges. Here these cells come from the device, the same code runs on them, and the faces go
// to the device as 14 numbers per cell of an edge (sflow_device_si_kernels.h). Work per step: the cells along the
// open edges.
void sflow_momentum_SI::device_edges(lexer *p, fdm2D *b, ghostcell *pgc, sflow_device *pdev)
{
    bool any = false;

    for(int side=1; side<=4; ++side)
    if(pdev->edge_open(side))
    {
        any = true;

        for(int m=0; m<pdev->edge_cells(side); ++m)
        {
        i = side==1 ? 0 : side==2 ? p->knox-1 : m;
        j = side==3 ? 0 : side==4 ? p->knoy-1 : m;

        double eta,wl,u,v,uh,vh,q;
        int wet;
        pdev->si_edge_get(side,m,eta,wl,u,v,uh,vh,wet,q);

        b->eta(i,j) = eta;
        b->WL(i,j) = wl;
        b->hp(i,j) = wl;
        b->U(i,j) = u;
        b->V(i,j) = v;
        b->W(i,j) = 0.0;
        b->UH(i,j) = uh;
        b->VH(i,j) = vh;
        p->wet[IJ] = wet;
        eta0(i,j) = eta;
        WL0(i,j) = wl;
        UH0(i,j) = uh;
        VH0(i,j) = vh;

        if(side==1) qx(i-1,j) = q;
        if(side==2) qx(i,j) = q;
        if(side==3) qy(i,j-1) = q;
        if(side==4) qy(i,j) = q;
        }
    }

    // walls on all sides: the edges of the device as it set them
    if(!any)
    return;

    const bool first = pdev->si_first();
    qini = !first;

    // in- and outflow (B 60, ioflow_f): the depth of the ghost cells of the inflow side as the CPU holds it (hp, of zero
    // gradient), from which Qin2D takes the discharge
    if(p->B60>=1)
    pgc->gcsl_start4(p,b->hp,50 + p->F50);

    // ghost cells of the open edges (si_begin: inflow), the boundary faces (bc_setup)
    pflow->device_background(p);
    pflow->discharge2D(p,b,pgc);
    pflow->inflow2D(p,b,pgc,b->U,b->V,b->bed,b->eta);

    dev_strips = true;
    bc_setup(p,b,pgc);
    dev_strips = false;

    // to the device: a wall where bc_setup left none
    std::vector<double> E[5];

    for(int side=1; side<=4; ++side)
    {
    E[side].assign(size_t(14*pdev->edge_cells(side)),0.0);

        for(int m=0; m<pdev->edge_cells(side); ++m)
        {
        E[side][14*m+5] = 1.0;
        E[side][14*m+12] = 1.0;
        }
    }

    auto entry = [&](const bc_face &f) -> double*
    {
        const int side = f.cs==1 ? 1 : (f.cs==4 ? 2 : (f.cs==3 ? 3 : 4));
        const int m = (f.cs==1 || f.cs==4) ? f.j : f.i;
        return &E[side][size_t(14*m)];
    };

    // type of the device: 1 Riemann, 2 Flather, 3 level, 4 discharge
    auto code = [](int t) { return t==bc_riemann ? 1.0 : (t==bc_flather ? 2.0 : (t==bc_level ? 3.0 : 4.0)); };

    for(const bc_face &f : bco)
    {
    double *e = entry(f);
    e[0] = 8.0 + code(f.type);
    e[12] = 1.0;
    e[13] = 0.0;
    }

    for(const bc_face &f : bcf)
    {
    double *e = entry(f);
    const bool xf = (f.cs==1 || f.cs==4);
    slice &Hf  = xf ? (slice&)Hx  : (slice&)Hy;
    slice &alf = xf ? (slice&)alx : (slice&)aly;
    slice &gf  = xf ? (slice&)gx0 : (slice&)gy0;
    slice &qf  = xf ? (slice&)qx  : (slice&)qy;
    const bool lev = (f.type==bc_level);

    e[0] = code(f.type);
    e[1] = f.A - f.B*eta0(f.i,f.j);
    e[2] = f.B;
    e[3] = f.qin;
    e[4] = Hf(f.fi,f.fj);
    e[5] = alf(f.fi,f.fj);
    e[6] = gf(f.fi,f.fj);
    e[7] = lev ? etaB(f.gi,f.gj) - eta0(f.i,f.j) : 0.0;
    e[8] = 1.0/f.dxp;
    e[9] = (lev && etaB(f.gi,f.gj) + b->depth(f.gi,f.gj) > p->A244) ? 1.0 : 0.0;
    e[10] = b->U(f.gi,f.gj);
    e[11] = b->V(f.gi,f.gj)*p->y_dir;
    e[12] = first ? 1.0 : 0.0;
    e[13] = qf(f.fi,f.fj);
    }

    for(int side=1; side<=4; ++side)
    if(pdev->edge_open(side))
    for(int m=0; m<pdev->edge_cells(side); ++m)
    {
    pdev->si_edge_set(side,m,&E[side][size_t(14*m)]);

    // the velocities of the ghost cells (the reconstruction of the SSP-RK predictors reads them)
    const int ci = side==1 ? 0 : side==2 ? p->knox-1 : m;
    const int cj = side==3 ? 0 : side==4 ? p->knoy-1 : m;
    const int di = side==1 ? -1 : side==2 ? 1 : 0;
    const int dj = side==3 ? -1 : side==4 ? 1 : 0;

    pdev->edge_set(side,m,false,0.0,b->U(ci+di,cj+dj),b->V(ci+di,cj+dj)*p->y_dir);
    }

    qini = true;
}
