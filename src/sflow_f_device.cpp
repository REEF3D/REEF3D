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

#include"sflow_momentum_SI.h"
#include"outflow_level.h"
#include"sflow_f.h"
#include"sflow_device.h"
#include"seastate_sflow.h"
#include"sflow_amr.h"
#include"slice4.h"
#include"6DOF.h"
#include"hydro_sflow.h"
#include"hydro_couple.h"
#include"sediment_rows.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"sflow_momentum.h"
#include"ioflow.h"
#include"sflow_vtp_fsf.h"
#include"sflow_vtp_bed.h"
#include"sflow_print_max.h"
#include"sflow_turb_io.h"
#include"met_forcing.h"
#include"met_provider.h"
#include"lagoon_output.h"
#include"regression_dump.h"
#include"netcdf_output.h"
#include<iostream>
#include<iomanip>
#include"reefrun_ckpt.h"
#include"coral/reef3d/coral_reef3d.h"

namespace
{
// time of the main thread for the output of a run on the device
struct { int pulls=0; double pull=0.0, fsf=0.0, bed=0.0, met=0.0; } dev_out;

// ... for the ships (X 10 3): their motion with the draft and the level set, the hulls in the step (X 402 2/3), the loads
struct { double move=0.0, hull=0.0, load=0.0; } dev_ship;

struct ship_clock
{
    ship_clock(ghostcell *pgc, double &sum) : g(pgc), s(sum), t(pgc->timer()) {}
    ~ship_clock() {s += g->timer()-t;}
    ghostcell *g;
    double &s;
    const double t;
};
}

// X 402 2/3 on a device: the fields of the hulls in the layout of the host, filled in their windows
struct sflow_f::device_hull
{
    device_hull(lexer *p) : WL(p), UH(p), VH(p), k(p), zd(p), dr(p), e(p), s(p), sps(p), spn(p), en(p) {}
    slice4 WL, UH, VH;          // explicit step: the output of a stage
    slice4 k, zd, dr, e, s;     // semi-implicit step: sflow_momentum_SI::hull_level; s: sis_hull
    slice4 sps, spn, en;        // ... the level of the ship pressure of the step, at t^n; with e^n
    bool rigid = false;         // X 402 2/3, else the friction A 218 1 only
    std::vector<sflow_device::win> w;
    void windows(sixdof *p6dof)
    {
        w.clear();
        for(int nb=0; nb<p6dof->sflow_windows(); ++nb)
        {
        sflow_device::win v;
        p6dof->sflow_window_cells(nb,v.i0,v.i1,v.j0,v.j1);
            if(v.i1>v.i0 && v.j1>v.j0)
            w.push_back(v);
        }
    }
};

// SFLOW on a device (N 60, sflow_device.h). The device holds the state and runs the steps; the fields of fdm2D are
// the state of the last output. The CPU path is not touched: sflow_f::start branches here per step.

void sflow_f::device_ini(lexer *p, fdm2D *b, ghostcell *pgc)
{
    const string why = sflow_device::unsupported(p,b,pflow);

    if(!why.empty())
    {
        if(p->mpirank==0)
        cout<<"!!! SFLOW on a device (N 60 "<<p->N60<<"): not available with "<<why<<" !!!"<<endl;
        pgc->final(true);
    }

    // the relaxation wave generation (B 98 2): the cells of the generation zone, their weights
    std::vector<int> gi, gj;
    std::vector<double> gw;
    int gsw = 0;
    const bool gen = pflow->device_gen(p,gi,gj,gw,gsw);

    // W 200: the records of the file around the start, so that the devices can take it (sflow_device: mev)
    if(b->met!=nullptr && b->met->wind)
    b->met->provider()->update(p,pgc,p->simtime);

    string err;
    // ... a first-order irregular wave: the device evaluates the targets itself
    sflow_device_waves gwaves;
    // (REEF3D_SFLOW_DEVICE_WAVES=0: on the host, for the comparison)
    const char *gwenv = getenv("REEF3D_SFLOW_DEVICE_WAVES");
    const bool gwon = gen && !(gwenv!=nullptr && atoi(gwenv)==0) && pflow->device_gen_waves(p,gwaves);
    pdev = new sflow_device(p,b,err,gen ? (int)gi.size() : 0,0,0,gwon ? &gwaves : nullptr);

    if(!pdev->ok())
    {
        if(p->mpirank==0)
        cout<<"!!! SFLOW on a device (N 60 "<<p->N60<<"): "<<err<<" !!!"<<endl;
        pgc->final(true);
    }

    // the ship pressure (X 10 3): the bodies compute their level set, draft and pressure in windows around the hulls
    if(p->X10==3 && !p6dof->sflow_window(p,true))
    {
        if(p->mpirank==0)
        cout<<"!!! SFLOW on a device (N 60 "<<p->N60<<"): the ship pressure (X 10 3) only with a box (X 400 2) or an STL hull (X 400 10) !!!"<<endl;
        pgc->final(true);
    }

    device_hull_ini(p,b,pgc);

    // hydraulic structures (A 238 1)
    if(b->struc!=nullptr)
    pdev->struc_ini(p,b,pgc);

    // the relaxation wave generation (B 98 2): the cells (the semi-implicit step gets beach weights 1, replaced by those of a
    // numerical beach below)
    if(gen)
    pdev->set_gen(p,gi,gj,gw,gsw,gwon ? &gwaves : nullptr);

    // the numerical beach (B 99 1/2, the zones of B 107): the weights of the cells, from the relaxation of a unit velocity (iowave::um_relax:
    // U = w U towards still water); 1 outside the zones
    if(pflow->device_beach(p))
    {
        slice4 w1(p), w2(p), w3(p);
        SLICELOOP4
        {
        w1(i,j) = 1.0;
        w2(i,j) = 1.0;
        w3(i,j) = 1.0;
        }
        pflow->um_relax(p,pgc,w1,w2,w3);
        std::vector<double> w(size_t(p->imax*p->jmax),1.0);
        SLICELOOP4
        w[size_t(IJ)] = w1(i,j);

        // the cells of the wave generation (B 98 2): um_relax relaxed them towards the waves; the zones do not overlap
        // (iowave::device_unsupported), there the beach leaves them
        for(size_t k=0; k<gi.size(); ++k)
        {
        i = gi[k];
        j = gj[k];
        w[size_t(IJ)] = 1.0;
        }

        pdev->set_beach(p,w);

        if(p->A226==1 && !(p->B95!=0.0 && p->B98==2))
        pdev->beach_dte = sflow_momentum_SI::beach_dt(p,b,pgc);
    }

    device_walls(p,b,pgc);

    pdev->push(p,b);
    device_turb(p,b,pgc,true);
    device_pulled = p->count;
    device_step_t = p->simtime;

    // a multi-block grid (G 50 1): the blocks 1.. on devices of their own (sflow_f_device_mb.cpp)
    if(p->geo_mb>0)
    device_mb_ini(p,b,pgc);

    // a restart (I 45) from a checkpoint of the device: its state as it was (else the device starts from the fields of
    // the checkpoint, as from an initial state)
    if(!device_ckpt.empty())
    {
        string msg;

        if(!pdev->restore(device_ckpt,msg))
        {
            if(p->mpirank==0)
            cout<<"!!! SFLOW on a device (N 60 "<<p->N60<<"): no restart, "<<msg<<" !!!"<<endl;
            pgc->final(true);
        }

        device_ckpt.clear();
        device_ckpt.shrink_to_fit();
    }

    // REEF3D::HYDRO: the sums of the cells at the start
    if(b->hydro!=nullptr)
    {
    b->hydro->device_start(p,b,pdev);

        // the pipe network (R 120): on the host, in the step
        if(b->hydro->sewer!=nullptr)
        pdev->hydro_step = [this,p,b,pgc](){b->hydro->device_exchange(p,b,pgc,pdev);};
    }

    if(p->mpirank==0)
    cout<<"SFLOW device: "<<pdev->name()<<", "<<p->knox<<" x "<<p->knoy<<" cells, "
        <<setprecision(4)<<double(pdev->memory_bytes())/1048576.0<<" MB"<<endl;

    if(p->mpirank==0 && !pdev->solid_ghost_info().empty())
    cout<<"SFLOW device: "<<pdev->solid_ghost_info()<<endl;
}

// the host reads the fields in this step: the outputs of sflow_vtp_fsf::start and sflow_vtp_bed::start (the same
// conditions), the regression dump, the end of the run
bool sflow_f::device_fields_due(lexer *p, regression_dump &rdump)
{
    if(rdump.active())
    return true;

    // a multi-block grid: the outputs of sflow_amr::print (the gauges every step, the mass with the log) read the cells
    // around the gauges and the mass from the devices (device_mb_outputs), unless a gauge lies at the edge of its grid
    if(pdmb!=nullptr && device_mb_gauges_full())
    return true;

    // the end of the run: the last output, the final state
    if(p->count>=p->N45 || p->simtime>=p->N41)
    return true;

    // maxima of the run, significant wave height: every step (the wave gauges P 51 read their cells: device_gauges);
    // the maxima on the device (device_max) need the fields only when they are written
    if((sflow_print_max::active(p) && dmax!=1) || p->P110==1)
    return true;

    if(p->P181>0 && p->P10>0 && p->P182<0.0 && p->count%p->P181==0)
    return true;

    if(p->simtime>p->printtime && p->P182>0.0 && p->P10>0)
    return true;

    // NetCDF output (P 17)
    if(netcdf_output::pending(p))
    return true;

    if((p->P52>0 || p->P56>0) && ((p->count%p->P54==0 && p->P55<0.0) || (p->simtime>p->probeprinttime && p->P55>0.0)))
    return true;

    // the depth-averaged probes: from the cells around them (device_probes), next to an edge of the grid all fields
    if(p->P63>0 && p->count%p->P54==0 && !device_probes_local(p))
    return true;

    if(p->P40>0 && p->P41>0 && p->count%p->P41==0 && p->P42<0.0)
    return true;

    if(p->P40>0 && p->P42>0.0 && p->simtime>p->stateprinttime)
    return true;

    return false;
}

// the state of the device in fdm2D: the cells from the device, then the ghost cells and the diagnostics the
// CPU step leaves behind (sflow_eta::wetdry, sflow_momentum_func::velcalc)
// The wave gauges (P 51) are written every step from the level around each gauge (sflow_print_wsf: bilinear between
// the cell centres). In a step without the fields of the host only those cells come from the device, which shares
// its memory with the host: the device keeps going, the gauge files are the same.
void sflow_f::device_gauges(lexer *p, fdm2D *b, ghostcell *pgc)
{
    if(p->P51<=0 || device_pulled==p->count)
    return;

    bool edge = false;

    for(int n=0; n<p->P51; ++n)
    {
    const int ic = p->posc_i(p->P51_x[n]);
    const int jc = p->posc_j(p->P51_y[n]);

        if(ic<0 || ic>=p->knox || jc<0 || jc>=p->knoy)
        continue;

    pdev->pull_box(p,b,ic-2,ic+2,jc-2,jc+2);

        if(ic<2 || ic>=p->knox-2 || jc<2 || jc>=p->knoy-2)
        edge = true;
    }

    // the ghost cells of the level, only for a gauge next to an edge of the grid (they take a pass over the grid)
    if(edge)
    {
    const int gcval_eta = 50 + p->F50;

    pgc->gcsl_start4Vint(p,p->wet,50);
    device_waterlevel(p,b,pgc);
    pgc->gcsl_start4(p,b->eta,gcval_eta);
    }
}

// the depth-averaged probes (P 63, sflow_print_probe_da) at least three cells from the edges of the grid
bool sflow_f::device_probes_local(lexer *p)
{
    for(int n=0; n<p->P63; ++n)
    {
    const int ic = p->posc_i(p->P63_x[n]);
    const int jc = p->posc_j(p->P63_y[n]);

        if(ic<3 || ic>=p->knox-3 || jc<3 || jc>=p->knoy-3)
        return false;
    }

    return true;
}

// The depth-averaged probes read P, Q, ws, press, eta and the bed around them. In a step without the fields of the host
// only the cells around each probe come from the device, as device_pull does it: the staggered diagnostics of the
// end of the step before the wetting and drying sweep (sflow_momentum_func::device_fields, face_velocities: P and Q
// the mean of the velocities of two wet cells, ws the vertical velocity of velcalc), then the fields after the sweep
void sflow_f::device_probes(lexer *p, fdm2D *b, ghostcell *pgc)
{
    if(device_pulled==p->count)
    return;

    const double g = fabs(p->W22);

    for(int n=0; n<p->P63; ++n)
    {
    const int ic = p->posc_i(p->P63_x[n]);
    const int jc = p->posc_j(p->P63_y[n]);

    pdev->pull_box(p,b,ic-3,ic+3,jc-3,jc+3,true);

        for(i=ic-3; i<=ic+3; ++i)
        for(j=jc-3; j<=jc+3; ++j)
        {
            if(p->flagslice4[IJ]>0)
            {
            const double h = b->WL(i,j);
            double wh = b->WH(i,j);

                if(p->wet[IJ]==1)
                {
                const double lim = p->A531*h*sqrt(g*h);
                wh = MAX(MIN(wh, lim), -lim);
                b->ws(i,j) = wh/(fabs(h)>p->A244 ? h : 1.0e20);
                }

                else
                b->ws(i,j) = 0.0;
            }

            if(i<ic+3 && p->flagslice1[IJ]>0)
            b->P(i,j) = (p->wet[IJ]==1 && p->wet[Ip1J]==1) ? 0.5*(b->U(i,j) + b->U(i+1,j)) : 0.0;

            if(j<jc+3 && p->flagslice2[IJ]>0)
            b->Q(i,j) = (p->wet[IJ]==1 && p->wet[IJp1]==1) ? 0.5*(b->V(i,j) + b->V(i,j+1)) : 0.0;
        }

    pdev->faces_before(p,b,ic-3,ic+2,jc-3,jc+2);
    pdev->pull_box(p,b,ic-3,ic+3,jc-3,jc+3,false);
    }
}

// The maxima of the run (P 112, P 115, sflow_print_max) on the device (sflow_device::max_step after every step): the
// host takes them (pull true) when it reads the fields, so the outputs and checkpoints that write them have them. With
// wind and pressure (W 200) the host keeps the largest wind and the lowest pressure (its met_forcing has them). A
// continued run (I 45: the window of the checkpoint is on the host) keeps them on the host, and so does
// REEF3D_SFLOW_DEVICE_MAXHOST=1.
void sflow_f::device_max(lexer *p, fdm2D *b, bool pull)
{
    if(dmax<0)
    {
        sflow_print_max *m = pprint!=nullptr ? pprint->maxima() : nullptr;
        const char *e = getenv("REEF3D_SFLOW_DEVICE_MAXHOST");
        dmax = (m!=nullptr && pdev->max_active() && p->I45==0 && !(e!=nullptr && atoi(e)==1)) ? 1 : 0;

        // a multi-block grid: the blocks on their devices too (sflow_amr::max_set)
        if(dmax==1 && pdmb!=nullptr && !device_mb_max_active())
        dmax = 0;

        if(dmax==1)
        {
            m->device = true;
            m->device_wp = pdev->met_on_device();
        }

        if(dmax==1 && pdmb!=nullptr)
        {
            pamr->max_device = true;
            pamr->max_device_wp = pdev->met_on_device();
        }
    }

    if(pull && dmax==1 && dmax_started)
    {
        sflow_print_max *m = pprint->maxima();
        pdev->max_pull([m](long q, const double *v) { m->device_set(q,v); });
        m->device_started();

        // a multi-block grid: the blocks (sflow_amr::max_set)
        if(pdmb!=nullptr)
        device_mb_max_pull();
    }
}

// the ghost cells of the fields from the device, the wet faces; stag: the staggered diagnostics of the end of the step
void sflow_f::device_fields(lexer *p, fdm2D *b, ghostcell *pgc, bool stag)
{
    const int gcval_eta = 50 + p->F50;

    pgc->gcsl_start4Vint(p,p->wet,50);

    // the level of the ghost cells of open edges (waterlevel2D sets the wet cells of the outflow sides as well: those
    // after the step as the device left them, sflow_eta::depth_update below)
    {
    std::vector<double> ek(size_t(p->gcslout_count)), hk(size_t(p->gcslout_count));

        for(int n=0; n<p->gcslout_count; ++n)
        {
        ek[n] = b->eta(p->gcslout[n][0],p->gcslout[n][1]);
        hk[n] = b->hp(p->gcslout[n][0],p->gcslout[n][1]);
        }

    device_waterlevel(p,b,pgc);

        // (the depth hp as well: the bed shear stress of the sediment takes it)
        for(int n=0; n<p->gcslout_count; ++n)
        {
        b->eta(p->gcslout[n][0],p->gcslout[n][1]) = ek[n];
        b->hp(p->gcslout[n][0],p->gcslout[n][1]) = hk[n];
        }
    }
    pgc->gcsl_start4(p,b->eta,gcval_eta);
    pgc->gcsl_start4(p,b->WL,gcval_eta);
    pgc->gcsl_start4(p,b->hp,gcval_eta);

    sed_rows(p,[&](int i0, int i1)
    {
    SLICEROWS1
    b->wet1(i,j) = (p->wet[IJ]==1 && p->wet[Ip1J]==1)?1:0;

    SLICEROWS2
    b->wet2(i,j) = (p->wet[IJ]==1 && p->wet[IJp1]==1)?1:0;
    });

    pgc->gcsl_start1int(p,b->wet1,50);
    pgc->gcsl_start2int(p,b->wet2,50);

    sed_rows(p,[&](int i0, int i1)
    {
    SLICEROWS4
    b->eta_n(i,j) = b->eta(i,j);
    });

    pgc->gcsl_start4(p,b->eta_n,gcval_eta);

    if(stag)
    pmom->device_fields(p,b,pgc);
}

// turbulence (A 260): k, epsilon (omega) and the eddy viscosity to the device (set) or from it, with their ghost cells and
// the values of t^n of the CPU model: for the outputs, the checkpoints and the bed shear stress from k (S 16 4)
void sflow_f::device_turb(lexer *p, fdm2D *b, ghostcell *pgc, bool set)
{
    if(!pdev->turbulence_on())
    return;

    sed_rows(p,[&](int i0, int i1)
    {
    SLICEROWS4
    {
        double k = 0.0, e = 0.0, nut = 0.0;

        if(set)
        {
        pdev->turb_set(IJ,pturb->kinval(i,j),pturb->epsval(i,j),b->eddyv(i,j));
        continue;
        }

        pdev->turb_get(IJ,k,e,nut);
        b->eddyv(i,j) = nut;

        if(p->A260==1 || p->A260==2)
        {
        pturb->kinget(i,j,k);
        pturb->epsget(i,j,e);
        b->kin(i,j) = k;
        }
    }
    });

    if(set)
    return;

    pgc->gcsl_start4(p,b->eddyv,24);

    sflow_turb_io *pt = (p->A260==1 || p->A260==2) ? dynamic_cast<sflow_turb_io*>(pturb) : nullptr;

    if(pt!=nullptr)
    {
    pgc->gcsl_start4(p,pt->kin,pt->gcval_kin);
    pgc->gcsl_start4(p,pt->eps,pt->gcval_eps);
    pgc->gcsl_start4(p,b->kin,pt->gcval_kin);
    pt->ktimesave(p,b,pgc);
    pt->etimesave(p,b,pgc);
    }
}

// the still water depth of the wall faces as the CPU step holds it (sflow_reconstruct_*::reconstruct_WL: the mean of
// the two cells, the ghost faces from gcsl_start1/2)
void sflow_f::device_walls(lexer *p, fdm2D *b, ghostcell *pgc)
{
    slice1 fx(p);
    slice2 fy(p);
    sed_rows(p,[&](int i0, int i1)
    {
    SLICEROWS1
    fx(i,j) = 0.5*(b->depth(i+1,j)+b->depth(i,j));

    SLICEROWS2
    fy(i,j) = 0.5*(b->depth(i,j+1)+b->depth(i,j));
    });

    pgc->gcsl_start1(p,fx,1);
    pgc->gcsl_start2(p,fy,1);
    const size_t nv = size_t(p->imax*p->jmax);
    const std::vector<double> dx(fx.V,fx.V+nv), dy(fy.V,fy.V+nv);

    pdev->set_walls(p,dx,dy);
}

void sflow_f::device_pull(lexer *p, fdm2D *b, ghostcell *pgc)
{
    if(device_pulled==p->count)
    return;

    // semi-implicit step: the staggered diagnostics are those of the end of the step, before the wetting and drying
    // sweep after it (sflow_momentum_SI::cell_update); then the fields after the sweep
    // (the wet flags of the outflow sides before the sweep: sflow_eta::depth_update sets the level of the cells wet then)
    std::vector<int> wout(size_t(p->gcslout_count),-1);

    for(int pass = pdev->semi_implicit() ? 0 : 1; pass<2; ++pass)
    {
    pdev->pull(p,b,pass==0);

        if(pass==0)
        for(int n=0; n<p->gcslout_count; ++n)
        {
        i = p->gcslout[n][0];
        j = p->gcslout[n][1];
        wout[n] = p->wet[IJ];
        }

    device_fields(p,b,pgc,pass==0 || !pdev->semi_implicit());
    }

    // explicit step: the same for the faces next to cells the sweep wetted or dried
    pdev->faces_before(p,b,0,p->knox-1,0,p->knoy-1);

    device_turb(p,b,pgc,false);

    // the level of the wet cells of an outflow side that is no open edge (F 50 2/3; sflow_eta::depth_update after the
    // step): the fields of the output as those of the CPU. The step itself takes the water column it kept
    // (sflow_momentum_SI::si_restore), on the CPU as on the device. The explicit step with B 60 sets it on the device
    // (in every stage and before the sweep at the end of the step)
    // (subgrid bathymetry: not the level of the outflow)
    if((p->F50==2 || p->F50==3) && b->sg==nullptr && !(p->B60>=1 && !pdev->semi_implicit()))
    {
        double wsfout = p->phimean;

        if(p->F62>-1.0e20)
        wsfout = outflow_level(p,p->F62,device_step_t);

        for(int n=0; n<p->gcslout_count; ++n)
        {
        i = p->gcslout[n][0];
        j = p->gcslout[n][1];
        const int cs = p->gcslout[n][3];

            if((cs==4 && p->open_xp==1) || (cs==3 && p->open_ym==1) || (cs==2 && p->open_yp==1) || (cs==1 && p->open_xm==1))
            continue;

            // a free outfall (the level at or below the bed of the cell; the explicit step on a curvilinear grid not yet):
            // the cell keeps its water (sflow_eta::depth_update)
            if((pdev->semi_implicit() || p->geo_curv!=1) && wsfout - b->bed(i,j) <= p->A244)
            continue;

            if((wout[n]>=0 ? wout[n] : p->wet[IJ])==1)
            {
            b->eta(i,j) = wsfout - p->wd;
            b->WL(i,j) = MAX(b->eta(i,j) + b->depth(i,j), 0.0);

                // semi-implicit step: a cell the sweep after the step dried at that level shows the film (sflow_eta::wetdry)
                if(wout[n]==1 && p->wet[IJ]==0)
                {
                b->WL(i,j) = p->A244;
                b->eta(i,j) = p->A244 - b->depth(i,j);
                }
            }
        }

    pgc->gcsl_start4(p,b->eta,50 + p->F50);
    pgc->gcsl_start4(p,b->WL,50 + p->F50);
    }

    // the pressure of the ghost cells, for the nodes of the output at the walls
    if(p->A220==2 || p->A220==3)
    pgc->gcsl_start4(p,b->press,40);

    // wave breaking (A 246): the flags of the output (sflow_f::breaking_count)
    if(pdev->breaking_on())
    {
    pdev->breaking_pull(b);
    pgc->gcsl_start4(p,b->breaking_print,1);
    }

    // REEF3D::HYDRO: the cumulative rain and infiltration, the volumes
    if(b->hydro!=nullptr)
    b->hydro->device_fields(p,pdev);

    device_pulled = p->count;
}

// REEF3D::SEASTATE at the start of a step (seastate_sflow::start of the CPU step): when a wave step (A 750 1) or an exchange
// with the wave model (A 750 2) is due, the fields of the end of the last step come from the devices; the wave fields go to
// them when they changed (the first time those of the set-up)
void sflow_f::device_waves(lexer *p, fdm2D *b, ghostcell *pgc)
{
    if(b->wave->step_due(p))
    {
        // the count of the state on the device (device_pull)
        --p->count;
        device_pull(p,b,pgc);

        if(pdmb!=nullptr)
        device_mb_pull(p,b,pgc);
        ++p->count;

        b->wave->start(p,b,pgc);
    }

    if(b->wave->updates()==device_waves_n)
    return;

    device_waves_n = b->wave->updates();
    pdev->waves_set(p,b);

    if(pdmb!=nullptr)
    device_mb_waves_set(p,pgc);
}

// the level of the ghost cells of the open edges in the fields after a step: with F 64 that of the step, as the CPU has it
// (the simulation time is already at the end of the step)
void sflow_f::device_waterlevel(lexer *p, fdm2D *b, ghostcell *pgc)
{
    const double t = p->simtime;

    if(p->F64>0.0)
    p->simtime = device_step_t;

    pflow->waterlevel2D(p,b,pgc,b->eta);
    p->simtime = t;
}

void sflow_f::device_step(lexer *p, fdm2D *b, ghostcell *pgc, regression_dump &rdump)
{
    ++p->count;
    device_step_t = p->simtime;
    starttime=pgc->timer();

    // REEF3D::HYDRO coupled with the catchment model (R 100 2): the exchange when due, the step ends on the next one
    if(pcpl!=nullptr)
    {
        if(pcpl->due(p))
        b->hydro->device_fields(p,pdev);

    pcpl->step(p,b,pgc);
    }

    screen_step(p);

    // REEF3D::HYDRO: rain and sources of the step
    if(b->hydro!=nullptr)
    b->hydro->device_prepare(p,b,pgc,pdev);

    // the step on the device, then the time step of the next one from its state (waits for the device)
    double temptime=pgc->timer();
    bool good;

    // the relaxation wave generation (B 98 2): the targets of the wave theory at the start of the step (as the CPU:
    // wavegen_2D_precalc before the step), to the device while it is idle
    if(pdev->generation() && pdev->gen_waves_on())
    pdev->gen_waves(p->simtime,pflow->device_gen_ramp(p));

    else
    if(pdev->generation())
    {
        pflow->wavegen_2D_precalc(p,b,pgc);
        std::vector<double> t;
        const double r = pflow->device_gen_targets(p,t);
        pdev->gen_targets(t,r);
    }

    // REEF3D::SEASTATE (A 750): the wave step or the exchange when due, the wave fields to the devices
    if(b->wave!=nullptr)
    device_waves(p,b,pgc);

    // W 200: the wind stress and the air pressure gradient at the start of the step (met_forcing::update on the host, as
    // the CPU step: met_forcing::source_sflow), to the devices
    if(pdev->met_forcing_on())
    {
        const double mt0=pgc->timer();

        // the file of W 200 2 evaluated by the devices (met_step), else met_forcing on the host (met_set)
        if(pdev->met_on_device())
        {
            b->met->provider()->update(p,pgc,p->simtime);
            pdev->met_step(p);
        }
        else
        {
            b->met->update(p,pgc);
            pdev->met_set(p,b);
        }

        if(pdmb!=nullptr)
        device_mb_met(p,pgc);

        dev_out.met+=pgc->timer()-mt0;
    }

    // the wave force on top of it, with the ramp of the step
    if(b->wave!=nullptr)
    {
        const double r = b->wave->stokes_ramp(p);
        pdev->waves_step(r);

        if(pdmb!=nullptr)
        device_mb_waves_step(p,r);
    }

    // sediment transport (S 10): a step with a bed update
    device_sediment_set(p,b,pgc);

    if(pdev->semi_implicit())
    {
    // the open boundaries of the step from the cells along the edges, the step, the time step of the next one
    pmom->device_edges(p,b,pgc,pdev);

    // the level of the outflow sides for the wetting and drying sweep after the step (F 50 2/3, sflow_eta::depth_update)
    if(p->F50==2 || p->F50==3)
    {
        double wsfout = p->phimean;

        if(p->F62>-1.0e20)
        wsfout = outflow_level(p,p->F62,p->simtime);

        pdev->set_outlevel(wsfout - p->wd);
    }

    // the ship pressure (X 10 3): on the host while the device runs the first stage of the step (A 246 2: before the step)
    if(p->X10==3)
    pdev->si_step(p,[&](){device_ship(p,b,pgc);});

    else
    if(pdmb!=nullptr)
    device_mb_si_step(p,pgc);

    else
    pdev->si_step(p);

    p->simtime+=p->dt;

    // multi-block grid: the reductions of all grids start together
    if(pdmb!=nullptr)
    device_mb_ts_launch();

    good = pdev->si_timestep(p,pgc);

    // hydraulic structures (A 238 1): their discharge and levels at the end of the step
    if(b->struc!=nullptr)
    pdev->struc_log(p,pgc,p->simtime);

    if(pdmb!=nullptr)
    good = device_mb_si_timestep(p,pgc) && good;

    if(pdev->si_wd_singular() && p->mpirank==0)
    cout<<"SI eta on the device: singular wetting and drying system (dry cells connected only among themselves), solved again with regular dry rows"<<endl;

    if(!good && p->mpirank==0 && !pdev->failure().empty())
    cout<<"!!! SFLOW on a device (N 60 "<<p->N60<<"): "<<pdev->failure()<<" !!!"<<endl;
    }
    else
    {
    device_edges(p,b,pgc);

    // the level of the outflow sides at the end of the step (F 50 2/3, sflow_eta::depth_update)
    if(p->F50==2 || p->F50==3)
    {
        double wsfout = p->phimean;

        if(p->F62>-1.0e20)
        wsfout = outflow_level(p,p->F62,p->simtime);

        pdev->set_outlevel(wsfout - p->wd);
    }

    // the ship pressure (X 10 3): the body moves at the end of the step, its pressure acts in the next one
    // (sixdof_sflow::start_shipwave in the last stage, sflow_forcing); on the host while the device runs the step, to
    // the device once it has finished it
    if(pdhull!=nullptr && pdhull->rigid)
    {
    ship_clock tm(pgc,dev_ship.hull);
    device_hull_head(p,b,pgc);
    }

    if(p->X10==3)
    {
    // X 402 2/3: the ships move while the device runs the first stage; the stages take them where they were
    const bool ahead = pdhull!=nullptr && p6dof->sflow_ahead(p);
    pdev->hull_ahead = ahead;

    pdev->step(p,[&]()
    {
    ship_clock tm(pgc,dev_ship.move);
    p6dof->start_sflow(p,b,pgc,p->count,b->fs,b->U,b->V,b->W,b->fx,b->fy,b->eta,true);

        if(ahead)
        p6dof->sflow_hold(true);
    });

    if(ahead)
    p6dof->sflow_hold(false);
    }

    else
    if(pdmb!=nullptr)
    device_mb_step(p);

    else
    pdev->step(p);

    p->simtime+=p->dt;

    good = pdev->timestep(p,pgc);

    if(pdmb!=nullptr)
    good = device_mb_timestep(p,pgc) && good;

    if(p->X10==3)
    device_press(p,b);
    }

    // REEF3D::HYDRO: the discharges over the open boundaries, the volumes of the step, the budget, the time step of the cells
    // the point sources fill
    if(b->hydro!=nullptr)
    {
    double qin,qout;
        if(pmom->device_flows(p,b,pdev,qin,qout))
        b->hydro->boundary(qin,qout);

    b->hydro->device_step(p);
    b->hydro->device_budget(p,b,pgc,pdev);
    b->hydro->device_timestep(p,b,pgc,pdev);
    }

    // the loads on the hulls and their squat, REEF3D::CORAL for the ships it moves (sflow_f::start: sflow_step_end)
    if(p->X10==3)
    device_loads(p,b,pgc);

    double mtime=pgc->timer()-temptime;

    if(p->mpirank==0 && (p->count%p->P12==0))
    {
    cout<<"umax: "<<setprecision(3)<<p->umax<<endl;
    cout<<"vmax: "<<setprecision(3)<<p->vmax<<endl;
    cout<<"devicetime: "<<setprecision(3)<<mtime<<endl;
    if(pdev->semi_implicit())
    {
    cout<<"SI eta on the device: iter "<<pdev->si_iterations();

    if(pdev->si_wd())
    cout<<"  wetdry iterations "<<pdev->si_wd_iterations()<<"  dry cells "<<pdev->si_wd_dry();

    if(pdev->si_wd_islands()>0)
    cout<<"  islands made wet "<<pdev->si_wd_islands();

    cout<<"  volume "<<setprecision(9)<<pdev->si_volume()<<endl;
    }

    // the explicit step with the non-hydrostatic pressure: the iterations of its last solve
    if(pdev->explicit_nh())
    cout<<"piter (device): "<<pdev->ex_iterations()<<endl;

    // turbulence: the passes and sweeps of the step
    if(p->A260==1)
    cout<<"k-epsilon on the device: max ce2 dt eps/k "<<setprecision(3)<<pdev->turb_rate()<<", passes "<<pdev->turb_passes()<<", sweeps "<<pdev->turb_sweeps()<<endl;

    if(p->A260==2)
    cout<<"k-omega on the device: passes "<<pdev->turb_passes()<<", sweeps "<<pdev->turb_sweeps()<<endl;

    // breaking cells of the step (breaking_count)
    if(pdev->breaking_on())
    cout<<"breaking: "<<pdev->breaking_cells()<<endl;
    }

    // the maxima of the run on the device: the step just made
    if(dmax<0)
    device_max(p,b,false);

    if(dmax==1 && p->simtime>=p->P113)
    {
    pdev->max_step(p->simtime,MIN(p->dt_old,p->simtime-p->P113),!dmax_started,p->P114,p->y_dir);

    if(pdmb!=nullptr)
    device_mb_max_step(p,!dmax_started);

    dmax_started = true;
    }

    // the fields for the host when it reads them
    const double pullstart=pgc->timer();

    if(!good || p->umax>p->N61 || p->vmax>p->N61 || device_fields_due(p,rdump))
    {
    device_pull(p,b,pgc);
    device_max(p,b,true);

    // W 200 evaluated on the devices: the fields of the host met_forcing for the outputs that write them
    if(pdev->met_on_device())
    b->met->update(p,pgc);

    if(pdmb!=nullptr)
    {
    device_mb_pull(p,b,pgc);

    // semi-implicit step: the water without the film of the dry cells, which is not on the host
    if(p->A226==1)
    device_mb_mass();
    }

    ++dev_out.pulls;
    dev_out.pull+=pgc->timer()-pullstart;
    }
    else
    {
    device_gauges(p,b,pgc);

    if(p->P63>0 && p->count%p->P54==0)
    device_probes(p,b,pgc);

    // multi-block grid: the mass and the cells around the gauges of sflow_amr::print from the devices
    if(pdmb!=nullptr)
    device_mb_outputs(p,b,pgc);
    }

    // REEF3D::CORAL (Z 40): structural model to the end of the step (simtime), the water at its points from the device
    if(pcoral!=nullptr)
    pcoral->step_to(p,p->simtime);

    // printer
    double printstart=pgc->timer();

    // a multi-block grid: the gauges, the mass and the grids of all blocks (sflow_amr::print)
    if(pdmb!=nullptr)
    pamr->print(p,b,pgc);

    pprint->start(p,b,pgc,pflow,pturb,psed);
    dev_out.fsf+=pgc->timer()-printstart;

    const double bedstart=pgc->timer();
    pprintbed->start(p,b,pgc,psed);
    dev_out.bed+=pgc->timer()-bedstart;
    lagoon_output::poll_all(p,pgc);  // outputs of the LAGOON store written by now (P 18)
    rdump.sflow_step(p,b,pgc);

    p->printouttime=pgc->timer()-printstart;

    screen_timing(p,pgc,mtime);

    emergency_stop(p,b,pgc);

    // checkpoint (P 48), stop signal: the state at the end of the step (the write pulls the fields of the device)
    ckpt(p,b,pgc).step();
}

// X 10 3: the body moves to the end of the step and its pressure of the start is kept (sixdof_sflow::start_shipwave,
// as sflow_momentum_SI::ship_begin); the pressure of the step (n+theta), of the cells of the window around the
// hull to the device (sflow_momentum_SI::ship_level)
void sflow_f::device_ship(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // X 402 2/3: the position of the hulls from the water at the start of the step (sflow_momentum_SI::ship_begin)
    if(pdhull!=nullptr && pdhull->rigid)
    p6dof->sflow_hull_plane(p,b,pgc);

    {
    ship_clock tm(pgc,dev_ship.move);
    p6dof->start_sflow(p,b,pgc,p->count,b->fs,b->U,b->V,b->W,b->fx,b->fy,b->eta,true);
    }

    device_press(p,b);

    if(pdhull!=nullptr && pdhull->rigid)
    {
    ship_clock tm(pgc,dev_ship.hull);
    device_hull_level(p,b,true);
    }
}

// ... the pressure of the hulls to the device, each in its window
void sflow_f::device_press(lexer *p, fdm2D *b)
{
    int i0,i1,j0,j1;
    std::vector<double> v,vn;

    pdev->breaking_ships_off();

    for(int nb=0; nb<p6dof->sflow_windows(); ++nb)
    if(p6dof->sflow_press_window(p,nb,i0,i1,j0,j1,v,vn))
    {
    pdev->set_ship(p,i0,i1,j0,j1,v,vn);
    pdev->breaking_ship(p,b,i0,i1,j0,j1);

        if(pdhull!=nullptr)
        {
        const double rg = p->W1*fabs(p->W22);
        size_t k = 0;

        for(int ii=i0; ii<i1; ++ii)
        for(int jj=j0; jj<j1; ++jj)
        {
        pdhull->sps(ii,jj) = -v[k]/rg;
        pdhull->spn(ii,jj) = -vn[k++]/rg;
        }
        }
    }

    pdev->set_ship_end();
}

// X 402 2/3: the parts of the step on the host (sflow_device_hull.cpp)
void sflow_f::device_hull_ini(lexer *p, fdm2D *b, ghostcell *pgc)
{
    const bool rigid = p6dof->sflow_hull_on(), fric = p->X10==3 && p->A218==1;

    if(!rigid && !fric)
    return;

    pdhull = new device_hull(p);
    pdhull->rigid = rigid;

    // friction between hull and water: before the sources of a stage (sixdof_sflow::sflow_hull_friction)
    if(fric)
    pdev->hull_fric = [=,this](int s)
    {
        device_hull &h = *pdhull;

        if(s==0)
        h.windows(p6dof);

        for(const sflow_device::win &w : h.w)
        pdev->hull_vel(p,b,w);

        p6dof->sflow_hull_shear(p,b,h.UH,h.VH);
        pdev->hull_friction(h.w,s,h.UH.V,h.VH.V);
    };

    if(!pdev->semi_implicit())
    {
    pdev->hull_stage = [=,this](int s, int lv, double a, bool last) {device_hull_stage(p,b,pgc,s,lv,a,last);};
    return;
    }

    if(!rigid)
    return;

    pdev->hull_storage(true);

    // the position of the hulls on the level of the first solve (sflow_momentum_SI::step_single)
    pdev->hull_solve = [=,this]()
    {
        device_hull &h = *pdhull;
        ship_clock tm(pgc,dev_ship.hull);

        for(const sflow_device::win &w : h.w)
        {
        pdev->hull_phi(b,w,h.s.V);

            // eta = (phi - k zd)/(1 + k), phi = eta^n + e^n + d; the level of the ship pressure is not part of it
            for(int ii=w.i0; ii<w.i1; ++ii)
            for(int jj=w.j0; jj<w.j1; ++jj)
            h.WL(ii,jj) = (b->eta(ii,jj) + h.e(ii,jj) + h.s(ii,jj) - h.k(ii,jj)*h.zd(ii,jj))/(1.0 + h.k(ii,jj));
        }

        p6dof->sflow_hull_plane_new(p,b,pgc,h.WL);
        device_hull_level(p,b,false);

        return true;
    };

    // the cross flow below the hulls at the end of the step (sflow_momentum_SI::hull_cross)
    pdev->hull_end = [=,this]()
    {
        device_hull &h = *pdhull;
        ship_clock tm(pgc,dev_ship.hull);

        if(p->X402!=3)
        return;

        for(const sflow_device::win &w : h.w)
        pdev->hull_get_si(p,b,w);

        if(p6dof->sflow_hull_cross_SI(p,b,pgc,h.dr,b->WL,b->UH,b->VH))
        for(const sflow_device::win &w : h.w)
        pdev->hull_put_si(w,b->WL.V,b->UH.V,b->VH.V);
    };
}

// semi-implicit step: the pressure head e at the start, the storage of the hulls in the eta system; first: before the
// solve, else the change by the new position of the hulls after it
void sflow_f::device_hull_level(lexer *p, fdm2D *b, bool first)
{
    device_hull &h = *pdhull;

    if(first)
    h.windows(p6dof);

    else
    for(const sflow_device::win &w : h.w)
    for(int ii=w.i0; ii<w.i1; ++ii)
    for(int jj=w.j0; jj<w.j1; ++jj)
    h.s(ii,jj) = h.k(ii,jj)*h.zd(ii,jj)/(1.0 + h.k(ii,jj));

    p6dof->sflow_hull_SI(p,b,h.k,h.zd,h.dr,h.e);

    // eta^{n+1} - eta^n = d/(1 + k) + s (sis_hull)
    for(const sflow_device::win &w : h.w)
    {
        if(first)
        {
        for(int ii=w.i0; ii<w.i1; ++ii)
        for(int jj=w.j0; jj<w.j1; ++jj)
        {
        h.s(ii,jj) = (h.e(ii,jj) - h.k(ii,jj)*(b->eta(ii,jj) + h.zd(ii,jj)))/(1.0 + h.k(ii,jj));
        h.WL(ii,jj) = h.sps(ii,jj) + h.e(ii,jj);
        h.en(ii,jj) = h.spn(ii,jj) + h.e(ii,jj);
        }

        pdev->hull_store(w,h.WL.V,h.en.V,h.k.V,h.s.V);
        }
    }

    if(first)
    return;

    // (windows that overlap: the difference of all of them first, hull_shift takes a cell once)
    for(const sflow_device::win &w : h.w)
    for(int ii=w.i0; ii<w.i1; ++ii)
    for(int jj=w.j0; jj<w.j1; ++jj)
    h.WL(ii,jj) = h.s(ii,jj) - h.k(ii,jj)*h.zd(ii,jj)/(1.0 + h.k(ii,jj));

    for(const sflow_device::win &w : h.w)
    pdev->hull_shift(w,h.WL.V);
}

// explicit step: the pressure head and the draft of the hulls on the water of b->eta (sflow_momentum_func::stage)
void sflow_f::device_hull_head(lexer *p, fdm2D *b, ghostcell *pgc)
{
    device_hull &h = *pdhull;

    p6dof->sflow_hull_rigid(p,b,pgc);

    h.windows(p6dof);

    for(const sflow_device::win &w : h.w)
    pdev->hull_head(w,b->pbh.V,b->lid->V);

    pdev->hull_head_end();
}

// ... after the momentum of stage s, its output in the arrays lv: the cross flow, then the hulls for the next stage
void sflow_f::device_hull_stage(lexer *p, fdm2D *b, ghostcell *pgc, int s, int lv, double a, bool last)
{
    device_hull &h = *pdhull;
    ship_clock tm(pgc,dev_ship.hull);

    if(!h.rigid)
    return;

    for(const sflow_device::win &w : h.w)
    pdev->hull_get(p,b,w,lv,h.WL.V,h.UH.V,h.VH.V);

    if(p->X402==3)
    {
    p6dof->sflow_hull_cross(p,b,pgc,h.WL,h.UH,h.VH,a,s,last);

    for(const sflow_device::win &w : h.w)
    pdev->hull_put(w,lv,h.WL.V,h.UH.V,h.VH.V);
    }

    if(!last)
    device_hull_head(p,b,pgc);
}

// X 10 3: the water in the windows around the hulls at the end of the step from the device, which shares its memory with
// the host (the time step has waited for it)
void sflow_f::device_windows(lexer *p, fdm2D *b)
{
    int i0,i1,j0,j1;

    for(int nb=0; nb<p6dof->sflow_windows(); ++nb)
    {
    p6dof->sflow_window_cells(nb,i0,i1,j0,j1);

        if(i1>i0 && j1>j0)
        pdev->pull_box(p,b,i0-1,i1,j0-1,j1);
    }
}

void sflow_f::device_loads(lexer *p, fdm2D *b, ghostcell *pgc)
{
    ship_clock tm(pgc,dev_ship.load);
    device_windows(p,b);

    p6dof->sflow_step_end(p,b,pgc);

    // a ship on external dynamics in the semi-implicit step (sixdof_sflow::ext_dt)
    p->dt = MIN(p->dt, p6dof->sflow_dt_cap());
}

void sflow_f::device_end(lexer *p)
{
    if(p->mpirank!=0)
    return;

    cout<<"SFLOW device: "<<pdev->name()<<", "<<p->count<<" steps";

    if(pdev->busy_time()>0.0)
    cout<<", device busy "<<setprecision(4)<<pdev->busy_time()<<" s";

    cout<<", host waited "<<setprecision(4)<<pdev->wait_time()<<" s"<<endl;

    // what the output cost the main thread (the device waits meanwhile)
    cout<<"SFLOW device: fields to the host "<<dev_out.pulls<<" times, "<<setprecision(4)<<dev_out.pull<<" s; printer of the free surface "
        <<dev_out.fsf<<" s, of the bed "<<dev_out.bed<<" s";

    if(pdev->met_forcing_on())
    cout<<"; wind and air pressure (W 200: met_forcing on the host, to the devices) "<<dev_out.met<<" s";

    if(device_sed_n>0)
    cout<<"; sediment (S 10: "<<device_sed_n<<" bed updates on the host) "<<device_sed_t<<" s";

    cout<<endl;

    // the launches the host queued and the times it waited for the device
    const double st = double(std::max(p->count,1));
    cout<<"SFLOW device: "<<pdev->launches()<<" launches ("<<setprecision(4)<<double(pdev->launches())/st<<" per step), queued in "
        <<pdev->launch_time()<<" s on the host; "<<pdev->syncs()<<" waits ("<<double(pdev->syncs())/st<<" per step)"<<endl;

    if(pdev->explicit_nh() && pdev->ex_misses()>0)
    cout<<"SFLOW device: "<<pdev->ex_misses()<<" pressure solves of the explicit step ended above the tolerance without waits (the largest relative residual "<<setprecision(3)<<pdev->ex_maxrel()<<"), "<<pdev->ex_redos()<<" steps run again with waits"<<endl;

    if(p->X10==3)
    cout<<"SFLOW device: ships on the host "<<setprecision(3)<<1000.0*(dev_ship.move+dev_ship.hull+dev_ship.load)/st<<" ms per step: position, draft and level set "
        <<1000.0*dev_ship.move/st<<", hulls in the step (X 402 2/3) "<<1000.0*dev_ship.hull/st<<", loads "<<1000.0*dev_ship.load/st<<endl;

    cout<<pdev->profile(p->count);

    if(pdmb!=nullptr)
    device_mb_end(p);
}

// Open edges (B 520 methods 3-6: Riemann, Flather, clamped level and discharge, with the backgrounds B 510): the
// ghost cells of a step are set once, at its start, from the cells along the edges (sflow_momentum_func::inflow ->
// iowave::sflow_open_edges). Those cells come from the device, the host code sets the ghost cells in fdm2D as in a CPU
// step, and their state goes back to the device, which holds it over the stages.
void sflow_f::device_edges(lexer *p, fdm2D *b, ghostcell *pgc)
{
    bool any = false;

    for(int side=1; side<=4; ++side)
    if(pdev->edge_open(side))
    {
        any = true;

        for(n=0; n<pdev->edge_cells(side); ++n)
        {
        i = side==1 ? 0 : side==2 ? p->knox-1 : n;
        j = side==3 ? 0 : side==4 ? p->knoy-1 : n;

        double eta,wl,u,v;
        int wet;
        pdev->edge_get(side,n,eta,wl,u,v,wet);

        b->eta(i,j) = eta;
        b->WL(i,j) = wl;
        b->hp(i,j) = wl;
        b->U(i,j) = u;
        b->V(i,j) = v;
        b->W(i,j) = 0.0;
        p->wet[IJ] = wet;
        }
    }

    if(!any)
    return;

    // in- and outflow (B 60, ioflow_f): the depth of the ghost cells of the inflow side as the CPU holds it (hp of the
    // cells at the end of the step before, of zero gradient: sflow_eta::wetdry); the discharge and the velocities of
    // the inflow ghost cells from it (Qin2D, inflow2D); the level of the outflow side of F 50 2/3 (waterlevel2D: the
    // ghost cells of a wet cell, held over the step)
    if(p->B60>=1)
    pgc->gcsl_start4(p,b->hp,50 + p->F50);

    pflow->device_background(p);
    // the discharge over the outflow side of the step before (sflow_eta::update)
    b->qoset = pdev->outflow(b->qoface);
    sflow_momentum_func::io_faces(p,b);
    pflow->discharge2D(p,b,pgc);
    pflow->inflow2D(p,b,pgc,b->U,b->V,b->bed,b->eta);

    // (the cells the level of a patch floods: edgewet)
    b->edgewet.clear();

    if(p->B60>=1 || pdev->edge_patches())
    pflow->waterlevel2D(p,b,pgc,b->eta);

    pdev->set_edgewet(b->edgewet);

    for(int side=1; side<=4; ++side)
    if(pdev->edge_open(side))
    {
        const int di = side==1 ? -1 : side==2 ? 1 : 0;
        const int dj = side==3 ? -1 : side==4 ? 1 : 0;
        for(n=0; n<pdev->edge_cells(side); ++n)
        {
        i = side==1 ? 0 : side==2 ? p->knox-1 : n;
        j = side==3 ? 0 : side==4 ? p->knoy-1 : n;

        const int kind = pdev->edge_kind(side,n);
        double hg = 0.0;
        bool own = kind==1 && pflow->device_edge_level(p,side,i,j,hg);

        // a patch with a given water level (B 413, B 422: patchBC_waterlevel2D)
        if(pdev->edge_fsf(side,n))
        {
        own = true;
        hg = b->eta(i+di,j+dj) + b->depth(i,j);
        }

        // the outflow side of B 60 with F 50 2/3: the level of the ghost cells of a wet cell
        if(kind==3 && (p->F50==2 || p->F50==3) && p->wet[IJ]==1)
        {
        own = true;
        hg = b->eta(i+di,j+dj) + b->depth(i,j);
        }

        // ... of a cell that is dry now, for the stages it is wet in (waterlevel2D)
        else
        if(kind==3 && (p->F50==2 || p->F50==3) && !pdev->semi_implicit())
        {
        own = true;
        const double ws = p->F62>-1.0e20 ? outflow_level(p,p->F62) : p->phimean;
        const bool fall = ws - b->bed(i,j) <= p->A244 && p->geo_curv!=1;
        hg = (fall ? MAX(ws,b->bed(i,j)) : ws) - p->wd + b->depth(i,j);
        }

        pdev->edge_set(side,n,own ? ((kind==3 && !pdev->semi_implicit()) ? 2 : 1) : 0,own ? hg - b->depth(i,j) : 0.0,b->U(i+di,j+dj),b->V(i+di,j+dj));
        }
    }
}
