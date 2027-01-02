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

#include"outflow_level.h"
#include"sflow_momentum_SI.h"
#include"hydro_sflow.h"
#include"sflow_device.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"ioflow.h"
#include<vector>
#include<cmath>

// SFLOW on a device (N 60), semi-implicit step: the open boundaries of a step.
//
// On the CPU, si_begin sets the ghost cells of the open edges (inflow: ioflow, iowave) and bc_setup turns them into
// the boundary faces of the step: a discharge, a level, or a radiating condition q_in = A - B eta^{n+1}. Both read
// only the cells along the edges. Here these cells come from the device, the same code runs on them, and the faces go
// to the device as 14 numbers per cell of an edge (sflow_device_si_kernels.h). Work per step: the cells along the
// open edges.
void sflow_momentum_SI::device_edges(lexer *p, fdm2D *b, ghostcell *pgc, sflow_device *pdev)
{
    bool any = false;

    // the discharges of the boundary faces of the step before, for the outflow of the log (eta_update)
    std::vector<double> qbo;
    for(const bc_face &f : bcf)
    qbo.push_back((f.cs==1 || f.cs==4) ? qx(f.fi,f.fj) : qy(f.fi,f.fj));

    for(int side=1; side<=4; ++side)
    if(pdev->edge_open(side))
    {
        any = true;

        for(int m=0; m<pdev->edge_cells(side); ++m)
        {
        // the cell of the lexer (a block with an open face: the device's grid begins at the face, sflow_device tlo)
        pdev->edge_lij(side,m,i,j);

        double eta,wl,u,v,uh,vh,q;
        int wet;
        pdev->si_edge_get(side,m,eta,wl,u,v,uh,vh,wet,q);

            // REEF3D::HYDRO: the film of a dry cell to the last digit (bc_setup: dry by its water column, the depth from
            // the sum of the level and the bed has a round-off that opened the faces of a free outfall)
            if(hydro_sflow::wetting(p) && wl<=p->A244*(1.0+1.0e-6))
            wl = MIN(wl,p->A244);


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

            // subgrid bathymetry (A 237 1): the velocity of the edge face (bc_setup: its friction)
            if(b->sg!=nullptr)
            {
            const double uf = pdev->sub_edge_u(side,m);
            if(side==1) fxU(i-1,j) = uf;
            if(side==2) fxU(i,j) = uf;
            if(side==3) fyU(i,j-1) = uf;
            if(side==4) fyU(i,j) = uf;
            }
        }
    }

    // walls on all sides: the edges of the device as it set them
    if(!any)
    return;

    const bool first = pdev->si_first();
    qini = !first;

    // the ghost cells of the open edges as the CPU has them at the start of the step, from the cells along the edges
    // (the state of the end of the step before): the velocities of velcalc in cell_update (vel_bc: zero gradient, on a
    // curvilinear grid the outflow clipped along the outward normal), the level of sflow_eta::depth_update in the main
    // loop (gcsl_start4 with the wet cells of the outflow sides at the level of the outflow, F 50 2/3). Without it the
    // ghost cells kept the values of the last pull of the fields (an output, the regression dump): the inflow discharge
    // of the ghost depth and the ghost velocities of the reconstruction depended on how often the host read the fields
    ghost_velocities(p,b,pgc);

    {
    std::vector<double> keep;

        // (subgrid bathymetry: not the level of the outflow, sflow_eta::depth_update)
        if((p->F50==2 || p->F50==3) && b->sg==nullptr)
        {
        double wsfout = p->phimean;

            if(p->F62>-1.0e20)
            wsfout = outflow_level(p,p->F62);

            for(n=0; n<p->gcslout_count; ++n)
            {
            i = p->gcslout[n][0];
            j = p->gcslout[n][1];
            const int cs = p->gcslout[n][3];
            keep.push_back(b->eta(i,j));

                if((cs==4 && p->open_xp==1) || (cs==3 && p->open_ym==1) || (cs==2 && p->open_yp==1) || (cs==1 && p->open_xm==1))
                continue;

                if(p->wet[IJ]==1)
                b->eta(i,j) = wsfout - p->wd;
            }
        }

    pgc->gcsl_start4(p,b->eta,gcval_eta);

        for(n=0; n<int(keep.size()); ++n)
        b->eta(p->gcslout[n][0],p->gcslout[n][1]) = keep[n];
    }

    // in- and outflow (B 60, ioflow_f): the depth of the ghost cells of the inflow side as the CPU holds it (hp, of zero
    // gradient), from which Qin2D takes the discharge
    if(p->B60>=1)
    pgc->gcsl_start4(p,b->hp,50 + p->F50);

    // ghost cells of the open edges (si_begin: inflow), the boundary faces (bc_setup)
    pflow->device_background(p);
    b->qoset = !first && !bcf.empty();
    b->qoface = 0.0;
    for(size_t k=0; k<bcf.size(); ++k)
    if(bcf[k].out)
    b->qoface -= bcf[k].s*(theta*((bcf[k].cs==1 || bcf[k].cs==4) ? qx(bcf[k].fi,bcf[k].fj) : qy(bcf[k].fi,bcf[k].fj)) + (1.0-theta)*qbo[k])*bcf[k].ds;

    io_faces(p,b);
    pflow->discharge2D(p,b,pgc);
    pflow->inflow2D(p,b,pgc,b->U,b->V,b->bed,b->eta);

    dev_strips = true;
    bc_setup(p,b,pgc);
    dev_strips = false;

    // the cells the level of an edge floods
    pdev->set_edgewet(b->edgewet);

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
        const int m = (f.cs==1 || f.cs==4) ? f.j : pdev->dev_i(f.i);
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
    int ci, cj;
    pdev->edge_lij(side,m,ci,cj);
    const int di = side==1 ? -1 : side==2 ? 1 : 0;
    const int dj = side==3 ? -1 : side==4 ? 1 : 0;

    pdev->edge_set(side,m,false,0.0,b->U(ci+di,cj+dj),b->V(ci+di,cj+dj)*p->y_dir);
    }

    qini = true;
}

// the discharges over the open boundaries of the step the device just made, theta weighted (as eta_update): qx, qy of the
// boundary faces still hold q^n
bool sflow_momentum_SI::device_flows(lexer *p, fdm2D *b, sflow_device *pdev, double &qin, double &qout)
{
    qin = qout = 0.0;

    for(const bc_face &f : bcf)
    {
    const bool xf = (f.cs==1 || f.cs==4);
    const int side = f.cs==1 ? 1 : (f.cs==4 ? 2 : (f.cs==3 ? 3 : 4));
    const double qn = xf ? qx(f.fi,f.fj) : qy(f.fi,f.fj);
    const double q = f.s*(theta*pdev->si_edge_q(side,xf ? f.j : pdev->dev_i(f.i)) + (1.0-theta)*qn)*f.ds;

        if(q>0.0)
        qin += q;

        else
        qout -= q;

        // REEF3D::HYDRO coupled (R 100 2): the outflow volume of the boundary cell, returned to the catchment model
        if(q<0.0 && b->hydro!=nullptr && b->hydro->cpl)
        b->hydro->Bq(f.i,f.j) -= q*p->dt;
    }

    return true;
}
