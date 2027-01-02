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

#include"nhflow_device_runner.h"
#include"host_threads.h"
#include"nhflow_device.h"
#include"nhflow_device_mb.h"
#include"nhflow_amr.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"ioflow.h"
#include"regression_dump.h"
#include"netcdf_output.h"
#include"nhflow_momentum_SI.h"
#include<iostream>
#include<iomanip>
#include<cstdlib>
#include<cmath>
#include<algorithm>

// N 60 > 0
bool nhflow_device_runner::wanted(lexer *p)
{
    return p->N60>0;
}

nhflow_device_runner* nhflow_device_runner::create(lexer *p, fdm_nhf *d, ghostcell *pgc, nhflow_momentum *pmom,
                                                   nhflow_timestep *pstep, ioflow *pflow, regression_dump *preg,
                                                   nhflow_turbulence *pturb, nhflow_amr *amr)
{
    nhflow_momentum_func *mf = dynamic_cast<nhflow_momentum_func*>(pmom);

    // the multi-block grid (G 50 1 with blocks): the devices of all grids (nhflow_device_mb.h)
    if(p->geo_mb>0 && amr!=nullptr && mf!=nullptr)
    return create_mb(p,d,pgc,mf,pstep,pflow,preg,amr);

    // the refined patches (G 1) with the semi-implicit step: the native grid and the patches as the grids of nhflow_device_mb
    if(p->G1>0 && p->A534==1 && amr!=nullptr && mf!=nullptr)
    return create_mb(p,d,pgc,mf,pstep,pflow,preg,amr);

    std::string why = nhflow_device::unsupported(p,d,pflow);

    if(mf==nullptr && why.empty())
    why = "this momentum scheme";

    if(!why.empty())
    {
        if(p->mpirank==0)
        cout<<"!!! NHFLOW on a device (N 60 "<<p->N60<<"): not available with "<<why<<"; the CPU step !!!"<<endl;
        return nullptr;
    }

    std::string err;
    nhflow_device *dev = new nhflow_device(p,d,pgc,pflow,err,pturb);

    if(!dev->ok())
    {
        if(p->mpirank==0)
        cout<<"!!! NHFLOW on a device (N 60 "<<p->N60<<"): "<<err<<"; the CPU step !!!"<<endl;
        delete dev;
        return nullptr;
    }

    // the semi-implicit step (A 510 12/13): the CPU object of the step (the eta solve on the host)
    if(p->A534==1 && !dev->si_attach(p,d,pgc,dynamic_cast<nhflow_momentum_SI*>(pmom),err))
    {
        if(p->mpirank==0)
        cout<<"!!! NHFLOW on a device (N 60 "<<p->N60<<"): not available with "<<err<<"; the CPU step !!!"<<endl;
        delete dev;
        return nullptr;
    }

    nhflow_device_runner *r = new nhflow_device_runner;
    r->dev = dev;
    r->pmom = mf;
    r->preg = preg;

    const char *c = getenv("REEF3D_NHFLOW_DEVICE_CHECK");
    r->check = (c!=nullptr && atoi(c)>0) ? 1 : 0;
    r->turb = dev->turbulence_model()>0;

    mf->attach_runner(r);

    if(r->check==0)
    pstep->pdev = r;

    dev->push(p,d);

    // a restart (I 45): the state of the semi-implicit step (the face discharges, the transport) from the checkpoint
    dev->si_push(p);

    r->tstart = pgc->timer();

    if(p->mpirank==0)
    {
    cout<<"NHFLOW device: "<<dev->name()<<", "<<p->knox<<" x "<<p->knoy<<" x "<<p->knoz<<" cells, "<<(p->A534==1 ? "semi-implicit, " : "")<<"SSP-RK"<<(p->A510==3?3:2)
        <<", "<<setprecision(4)<<double(dev->memory_bytes())/1048576.0<<" MB, "<<dev->ghost_entries()<<" ghost cells from the CPU's boundary routines, "<<dev->ghost_entries_step()<<" of them in the step"<<endl;

    if(!dev->solve_info().empty())
    cout<<"NHFLOW device: "<<dev->solve_info()<<endl;

    if(dev->zone_columns()>0)
    cout<<"NHFLOW device: relaxation zones in "<<dev->zone_columns()<<" columns, the wave of the generation zone on the device"<<endl;

    if(r->check==1)
    cout<<"NHFLOW device: REEF3D_NHFLOW_DEVICE_CHECK, every step the device against the CPU step from the CPU's state"<<endl;
    }

    return r;
}

nhflow_device_runner* nhflow_device_runner::create_mb(lexer *p, fdm_nhf *d, ghostcell *pgc, nhflow_momentum_func *mf,
                                                      nhflow_timestep *pstep, ioflow *pflow, regression_dump *preg,
                                                      nhflow_amr *amr)
{
    std::string why = nhflow_device::unsupported(p,d,pflow,true);
    std::string err;
    nhflow_device_mb *mb = nullptr;

    if(why.empty())
    mb = nhflow_device_mb::create(p,d,pgc,pflow,amr,err);

    if(mb==nullptr)
    {
        if(p->mpirank==0)
        cout<<"!!! NHFLOW on a device (N 60 "<<p->N60<<"): not available on the multi-block or refined grid with "<<(why.empty() ? err : why)<<"; the CPU step !!!"<<endl;
        return nullptr;
    }

    nhflow_device_runner *r = new nhflow_device_runner;
    r->mb = mb;
    r->amr = amr;
    r->pflow = pflow;
    r->ptime = pstep;
    r->dev = mb->grid(0);
    r->pmom = mf;
    r->preg = preg;

    const char *c = getenv("REEF3D_NHFLOW_DEVICE_CHECK");
    r->check = (c!=nullptr && atoi(c)>0) ? 1 : 0;

    // the runner takes the step of all grids in place of nhflow_amr (its CPU step in the check mode)
    mf->attach_runner(r);

    if(r->check==0)
    pstep->pdev = r;

    mb->push(p);
    r->tstart = pgc->timer();

    if(p->mpirank==0)
    {
    cout<<"NHFLOW device: "<<mb->name()<<", "<<(p->geo_mb>0 ? "multi-block" : "refined")<<" grid of "<<mb->grids()<<" grids, "<<mb->cells()<<" cells, semi-implicit, "
        <<setprecision(4)<<double(mb->memory_bytes())/1048576.0<<" MB, the eta system of all grids: "
        <<(mb->lev_on() ? "on the device" : mb->ksolve_on() ? "on one REEFMG device, the residual on the host" :
           (mb->vcycles_on() ? "BiCGStab on the host, the V-cycles of the grids on their REEFMG devices" : "on the host"))<<endl;

    if(r->check==1)
    cout<<"NHFLOW device: REEF3D_NHFLOW_DEVICE_CHECK, every step the device against the CPU step from the CPU's state"<<endl;
    }

    return r;
}

// ---------------------------------------------------------------------------------------------------------------------

void nhflow_device_runner::step(lexer *p, fdm_nhf *d, ghostcell *pgc, nhflow_momentum_func *mf, nhflow_stage_obj &S)
{
    if(check==1)
    {
    check_step(p,d,pgc,mf,S);
    return;
    }

    const double t0 = pgc->timer();

    // (no devices for the grids of a regrid: the CPU goes on)
    if(amr!=nullptr && mb==nullptr)
    {
    amr->si_step(p,d,pgc,mf,S);
    return;
    }

    if(mb!=nullptr)
    {
    mb->step(p,pgc);
    ++steps;
    follow(p,d,pgc);
    p->utime = p->vtime = p->wtime = 0.0;
    tstep += pgc->timer()-t0;
    return;
    }

    // the forces of CORAL's nets
    if(dev->nets())
    {
    dev->net_forces(p,d,pgc);
    tnet += pgc->timer()-t0;
    }

    dev->set_solver(pgc,S.ppoissonsolv);
    dev->set_dsolver(S.psolv);
    dev->step(p);
    ++steps;

    // the edge mass balance (B 529) at the start of the next step reads the fluxes and the level
    if(p->B529>0)
    dev->balance(p,d);

    // the timers of the terminal output (nhflow_timestep::start): the device does not split them
    p->utime = p->vtime = p->wtime = 0.0;

    tstep += pgc->timer()-t0;
}

void nhflow_device_runner::follow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(p->G1<=0)
    return;

    const double t0 = pgc->timer();
    double tf = 0.0;

    // (the check mode: the objects of the grids hold the state of the CPU step)
    const bool fresh = amr->device_regrid(p,pgc,[&](bool all)
    {
        if(check==1)
        return;

        const double t = pgc->timer();
        if(all)
        mb->pull_regrid(p);
        else
        mb->pull(p,false);
        tf += pgc->timer()-t;
    });

    trg1 += tf;

    if(fresh)
    {
        const double t = pgc->timer();
        std::string err;
        nhflow_device_mb *old = mb;
        mb = nhflow_device_mb::create(p,d,pgc,pflow,amr,err,old);
        delete old;
        dev = nullptr;
        ++regrids;

        if(mb==nullptr)
        {
            if(p->mpirank==0)
            cout<<"!!! NHFLOW on a device (N 60 "<<p->N60<<"): "<<err<<" after the regrid of step "<<p->count<<"; the CPU step !!!"<<endl;
            ptime->pdev = nullptr;
        }
        else
        {
            dev = mb->grid(0);
            if(check==0)
            {
            mb->push(p);
            mb->reduce_queue(p);
            }
        }
        trg2 += pgc->timer()-t;
    }

    trg += pgc->timer()-t0;
}

bool nhflow_device_runner::turb_step(lexer *p, fdm_nhf *d, ghostcell *pgc, solver *psolv, solver *ppoissonsolv)
{
    if(!turb)
    return false;

    if(check==0)
    return true;

    // the check mode: the device step from the state before the turbulence step of the CPU
    dev->net_forces(p,d,pgc);
    dev->set_solver(pgc,ppoissonsolv);
    dev->set_dsolver(psolv);
    dev->push(p,d);
    dev->si_push(p);
    dev->step(p);
    predone = true;

    return false;
}

void nhflow_device_runner::check_step(lexer *p, fdm_nhf *d, ghostcell *pgc, nhflow_momentum_func *mf, nhflow_stage_obj &S)
{
    // the multi-block grid: the devices of all grids from the state of the CPU, then the CPU step of nhflow_amr (its regrid
    // after the comparison)
    if(amr!=nullptr)
    {
    if(mb==nullptr)
    {
    amr->si_step(p,d,pgc,mf,S);
    return;
    }

    mb->push(p);
    mb->step(p,pgc);
    amr->hold(true);
    mb->cpu_step(p,d,pgc,S);
    amr->hold(false);

    double mx[5];
    bool dry;
    double wlmin;
    mb->reduce(mx,dry,wlmin);

    std::vector<std::pair<std::string,double>> res;
    mb->check(p,res);

    if(p->mpirank==0)
    {
    cout<<"NHFLOW device check "<<p->count<<":";
    for(auto &x : res)
    cout<<"  "<<x.first<<" "<<setprecision(3)<<x.second;
    cout<<endl;
    }

    follow(p,d,pgc);
    ++steps;
    return;
    }

    // the semi-implicit step: the device from the state of the CPU and of its object, then the CPU step
    if(dev->si_on())
    {
    // (with a turbulence model the device has made its step in turb_step, from the state before the turbulence step of
    // the CPU)
    if(!predone)
    {
    dev->push(p,d);
    dev->si_push(p);
    dev->step(p);
    }

    predone = false;

    dynamic_cast<nhflow_momentum_SI*>(mf)->step_single(p,d,pgc,S);

    double mx[5];
    bool dry;
    double wlmin;
    dev->reduce(mx,dry,wlmin);

    std::vector<std::pair<std::string,double>> res;
    dev->si_check(p,d,res);

    if(p->mpirank==0)
    {
    cout<<"NHFLOW device check "<<p->count<<":";
    for(auto &x : res)
    cout<<"  "<<x.first<<" "<<setprecision(3)<<x.second;
    cout<<endl;
    }

    ++steps;
    return;
    }

    // the device from the state of the CPU (with a turbulence model done in turb_step)
    if(!predone)
    {
    dev->net_forces(p,d,pgc);
    dev->set_solver(pgc,S.ppoissonsolv);
    dev->set_dsolver(S.psolv);
    dev->push(p,d);
    dev->step(p);
    }

    predone = false;

    // the CPU step (nhflow_momentum_RK2/RK3::start without the runner)
    mf->step_begin(p,d,pgc,S);

    for(int s=0; s<mf->stages(); ++s)
    {
    mf->phase_F(p,d,pgc,S,s);
    mf->phase_M(p,d,pgc,S,s);
    mf->phase_P(p,d,pgc,S,s);
    mf->phase_E(p,d,pgc,S,s);
    }

    // nhflow_momentum_RK2/RK3::start: the sigma metrics of the final level for the turbulence step of the next step
    if(p->A560>0)
    mf->sigma_update(p,d,pgc,d->WL);

    double mx[5];
    bool dry;
    double wlmin;
    dev->reduce(mx,dry,wlmin);

    std::vector<std::pair<std::string,double>> res;
    dev->check(p,d,mf->stage_UH(d,0,0),mf->stage_UH(d,0,1),mf->stage_UH(d,0,2),mf->stage_WL(d,0).V,res);

    if(p->mpirank==0)
    {
    cout<<"NHFLOW device check "<<p->count<<":";
    for(auto &x : res)
    cout<<"  "<<x.first<<" "<<setprecision(3)<<x.second;
    cout<<endl;
    }

    ++steps;
}

// ---------------------------------------------------------------------------------------------------------------------

// the host reads all fields in this step: the field outputs of printer_nhflow::start and the other outputs that read
// more than the level (the same conditions), the regression dump, the end of the run
bool nhflow_device_runner::fields_due(lexer *p) const
{
    if(preg!=nullptr && preg->active())
    return true;

    if(p->count>=p->N45 || p->simtime>=p->N41)
    return true;

    // NetCDF output (P 17)
    if(netcdf_output::pending(p))
    return true;

    if(p->count%p->P20==0 && p->P30<0.0 && p->P34<0.0 && p->P20>0)
    return true;

    if(p->simtime>p->printtime && p->P30>0.0 && p->P34<0.0)
    return true;

    // the windows of P 35 and P 185, the intervals of P 184: every step inside them
    for(int qn=0; qn<p->P35; ++qn)
    if(p->simtime>=p->P35_ts[qn] && p->simtime<=(p->P35_te[qn]+0.5*p->P35_dt[qn]))
    return true;

    if(p->P180==1)
    {
        if(p->count%p->P181==0 && p->P182<0.0 && p->P183<0.0 && p->P181>0)
        return true;

        if(p->simtime>p->fsfprinttime && p->P182>0.0 && p->P183<0.0)
        return true;

        for(int qn=0; qn<p->P184; ++qn)
        if(p->count%p->P184_dit[qn]==0 && p->count>=p->P184_its[qn] && p->count<=(p->P184_ite[qn]))
        return true;

        for(int qn=0; qn<p->P185; ++qn)
        if(p->simtime>=p->P185_ts[qn] && p->simtime<=(p->P185_te[qn]+0.5*p->P185_dt[qn]))
        return true;
    }

    // the emergency stop of driver::stop (N 61): print_stop writes the fields
    if(p->umax>p->N61 || p->vmax>p->N61 || p->wmax>p->N61)
    return true;

    // every step: the force boxes P 81, the ALE forces P 85 (the acceleration from the step before), the scour gauges
    // P 83, P 84, P 198 and the bed velocity statistics P 187
    if(p->P81>0 || p->P85>0 || p->P83>0 || p->P84>0)
    return true;

    if((p->P187==1 || p->P198>0) && p->G1<=0)
    return true;

    // velocity profiles P 67 and depth-averaged lines P 144 at the interval of the probes (P 54, P 55)
    if((p->P67>0 || p->P144>0) && ((p->count%p->P54==0 && p->P55<0.0) || (p->simtime>p->probeprinttime && p->P55>0.0)))
    return true;

    // the time averages P 145 and P 148: the steps that reach into their window (dt_old: the step just done)
    for(int qn=0; qn<p->P145; ++qn)
    if(p->simtime>p->P145_tbegin[qn] && p->simtime-p->dt_old<p->P145_tend[qn])
    return true;

    for(int qn=0; qn<p->P148; ++qn)
    if(p->simtime>p->P148_tbegin[qn] && p->simtime-p->dt_old<p->P148_tend[qn])
    return true;

    // state files P 40
    if(p->P40>0 && p->P41>0 && p->count%p->P41==0 && p->P42<0.0 && (p->P46==0 || (p->count>=p->P46_is && p->count<p->P46_ie)))
    return true;

    if(p->P40>0 && p->P42>0.0 && p->simtime>p->stateprinttime && (p->P47==0 || (p->simtime>=p->P47_ts && p->simtime<p->P47_te)))
    return true;

    return false;
}

// the time step of nhflow_timestep::start from the maxima of the device; the fields of the outputs of this step
void nhflow_device_runner::dt_device(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    const double t0 = pgc->timer();

    double mx[5];
    bool dry;
    double wlmin;

    const bool finite = mb!=nullptr ? mb->reduce(mx,dry,wlmin) : dev->reduce(mx,dry,wlmin);

    // a state that is not finite (wetting and drying is on the device: a column that dries is set to A 544)
    if(!finite)
    {
        if(p->mpirank==0)
        cout<<"!!! NHFLOW on a device (N 60 "<<p->N60<<"): "<<(mb!=nullptr ? mb->failure() : dev->failure())<<" (step "<<p->count<<") !!!"<<endl;
        if(mb!=nullptr) mb->pull(p,true); else dev->pull(p,d,true);
        pgc->final(true);
    }
    (void)dry;
    (void)wlmin;

    twait += pgc->timer()-t0;

    // the semi-implicit step (nhflow_timestep_SI::start): the advective and viscous limits of the device, the cap A 536
    if(mb!=nullptr || dev->si_on())
    {
    double um,vm,wm,hm,ca,cv;
    if(mb!=nullptr)
    mb->maxima(um,vm,wm,hm,ca,cv);
    else
    dev->si_maxima(um,vm,wm,hm,ca,cv);

    const double g = fabs(p->W22);
    const double cfl = p->N47;

    p->dt_old = p->dt;
    p->umax = pgc->globalmax(um);
    p->vmax = pgc->globalmax(vm);
    p->wmax = pgc->globalmax(wm);
    p->omegamax = pgc->globalmax(mx[4]);
    p->viscmax = 0.0;

    const double cmin = pgc->globalmin(MIN(ca,cv));
    hm = pgc->globalmax(hm);
    // the multi-block grid: the smallest cell of all grids (nhflow_timestep_SI::limit with dt_cell_size)
    const double dxm = pgc->globalmin(mb!=nullptr ? mb->dxmin() : p->DXM);
    const double cap = p->A536>0.0 ? p->A536 : cfl*dxm/sqrt(g*MAX(hm,p->A544));

    p->dt = MIN(MIN(cfl*2.0*cmin, cap), 1.2*p->dt_old);
	p->dt = pgc->timesync(p->dt);

    if(p->N48==0)
    p->dt = p->N49;

    if(p->mpirank==0 && (p->count%p->P12==0))
    {
	cout<<"umax: "<<setprecision(5)<<p->umax<<endl;
	cout<<"vmax: "<<setprecision(5)<<p->vmax<<endl;
	cout<<"wmax: "<<setprecision(5)<<p->wmax<<endl;
    cout<<"omegamax: "<<setprecision(5)<<p->omegamax<<endl;
    cout<<"SI Courant number gravity waves: "<<setprecision(3)<<p->dt*sqrt(g*MAX(hm,p->A544))/dxm<<endl;
    }

    p->recontime=0.0;
    p->fsftime=0.0;
    p->dftime=0.0;
    }

    else
    {
    const double depthmax = mx[3];

    p->dt_old = p->dt;
    p->umax = mx[0];
    p->vmax = mx[1];
    p->wmax = mx[2];
    p->omegamax = mx[4];
    p->viscmax = 0.0;

    if(p->mpirank==0 && (p->count%p->P12==0))
    {
	cout<<"umax: "<<setprecision(5)<<p->umax<<" \t utime: "<<p->utime<<endl;
	cout<<"vmax: "<<setprecision(5)<<p->vmax<<" \t vtime: "<<p->vtime<<endl;
	cout<<"wmax: "<<setprecision(5)<<p->wmax<<" \t wtime: "<<p->wtime<<endl;
    cout<<"omegamax: "<<setprecision(5)<<p->omegamax<<endl;
    cout<<"recontime: "<<p->recontime<<endl;
    cout<<"forcingtime: "<<p->dftime<<endl;
    cout<<"fsftime: "<<p->fsftime<<endl;
    }

	p->umax=MAX(p->umax,p->ufbmax);
	p->vmax=MAX(p->vmax,p->vfbmax);
	p->wmax=MAX(p->wmax,p->wfbmax);

    // nhflow_timestep::start: the smallest cell over the same speeds is the smallest step (the division is monotone)
    double cu=1.0e10, cv=1.0e10, cw=1.0e10;
    const double dx = dev->dxmin();

    if(dx<1.0e19)
    {
    cu = MIN(cu, dx/(p->umax + sqrt(9.81*depthmax)));

    if(p->j_dir==1)
    cv = MIN(cv, dx/(p->vmax + sqrt(9.81*depthmax)));

    cw = MIN(cw, dx/(p->wmax));
    }

    cu = pgc->globalmin(cu);
    cw = pgc->globalmin(cw);

    if(p->j_dir==1)
    {
    cv = pgc->globalmin(cv);
    cu = MIN(cu,cv);
    }

    cu = MIN(cu,cw);

   	p->dt=p->N47*cu;

    // both horizontal directions together, as nhflow_timestep::start
    p->dt=MIN(p->dt,nhflow_timestep::limit_xy(p,p->umax + sqrt(9.81*depthmax),p->vmax + sqrt(9.81*depthmax),
                                              pgc->globalmin(dev->dxmin_x()),pgc->globalmin(dev->dxmin_y())));
	p->dt=pgc->timesync(p->dt);

    if(p->N48==0)
    p->dt=p->N49;

    else
	p->dt=MIN(p->dt,p->N49);

    p->recontime=0.0;
    p->fsftime=0.0;
    p->dftime=0.0;

    d->maxF=0.0;
	d->maxG=0.0;
	d->maxH=0.0;

    }

    // the fields of this step's outputs: the level always (gauges, lines, Hs), all fields when an output is due
    const double t1 = pgc->timer();
    const bool all = fields_due(p);

    if(mb!=nullptr)
    mb->pull(p,all);
    else
    dev->pull(p,d,all);

    if(all)
    {
    // the derived fields of the outputs: sigma coordinates, ZSN, ZSP of the pulled level
    pmom->sigma_update(p,d,pgc,d->WL);
    ++fulls;
    }

    tpull += pgc->timer()-t1;

    if(p->count>=p->N45 || p->simtime>=p->N41)
    summary(p);
}

// a checkpoint (P 48): all fields and the state of the semi-implicit step to the host, as the CPU step leaves them (the
// fields on the host are those of the last output)
void nhflow_device_runner::state_host(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(mb!=nullptr)
    {
    mb->pull(p,true);
    mb->si_pull(p);
    }

    else
    {
    dev->pull(p,d,true);
    dev->si_pull(p);
    }

    pmom->sigma_update(p,d,pgc,d->WL);
}

// CORAL (Z 40) after the step: the level and the velocities around its points (coral_sampler_nhflow)
void nhflow_device_runner::points_host(lexer *p, fdm_nhf *d, ghostcell *pgc, const std::vector<double> &xyz)
{
    const double t0 = pgc->timer();

    // (the check mode: fdm_nhf holds the state of the CPU step)
    if(mb==nullptr && check==0)
    dev->points(p,d,xyz);

    tpoint += pgc->timer()-t0;
}

void nhflow_device_runner::summary(lexer *p)
{
    if(done || p->mpirank!=0)
    return;

    done = true;

    const double n = double(MAX(steps,1L));

    cout<<"NHFLOW device: "<<steps<<" steps on "<<dev->name()<<", "<<setprecision(4)<<double(dev->launches())/n<<" launches per step, "
        <<double(dev->syncs())/n<<" waits per step, the host "<<1000.0*tstep/n<<" ms queuing and "<<1000.0*twait/n
        <<" ms waiting per step, "<<1000.0*tpull/n<<" ms for the fields ("<<fulls<<" times all), device busy "
        <<dev->busy_time()<<" s"<<endl;

    if(tpoint>0.0 || tnet>0.0)
    cout<<"NHFLOW device: CORAL (Z 40) on the host, "<<1000.0*tpoint/n<<" ms per step the wait for the step and the water at its points, "
        <<1000.0*tnet/n<<" ms the forces of its nets"<<endl;

    if(regrids>0)
    cout<<"NHFLOW device: "<<regrids<<" new layouts of the patches (G 2), "<<1000.0*trg/n<<" ms per step: "<<1000.0*trg1/n<<" ms the fields to the host, "
        <<1000.0*(trg-trg1-trg2)/n<<" ms the patches, "<<1000.0*trg2/n<<" ms the devices of the new grids"<<endl;

    if(dev->lateral_time()>0.0)
    cout<<"NHFLOW device: the open sides of the coast on the host "<<1000.0*dev->lateral_time()/n<<" ms per step ("<<host_threads()<<" threads)"<<endl;

    if(!dev->solve_info().empty())
    cout<<"NHFLOW device: "<<dev->solve_info()<<endl;

    if(!dev->si_info().empty())
    cout<<"NHFLOW device: "<<dev->si_info()<<endl;

    if(mb!=nullptr && !mb->info().empty())
    cout<<"NHFLOW device: "<<mb->info()<<endl;

    const std::string prof = dev->profile_report(n);
    if(!prof.empty())
    cout<<"NHFLOW device: the GPU time per kernel (REEF3D_NHFLOW_DEVICE_PROFILE)"<<endl<<prof;
}
