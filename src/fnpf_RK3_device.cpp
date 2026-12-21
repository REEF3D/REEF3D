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

#include"fnpf_RK3.h"
#include"fnpf_device.h"
#include"reefcouple.h"
#include"lexer.h"
#include"fdm_fnpf.h"
#include"ghostcell.h"
#include"ioflow.h"
#include"fnpf_laplace_cds2.h"
#include"fnpf_fsf.h"
#include"fnpf_body.h"
#include"fnpf_amr.h"
#include<cstdlib>

// FNPF on a device (N 60, fnpf_device.h): the time step of fnpf_RK3::start on the device. The CPU step is not
// touched; without N 60 nothing of this exists.
//
// After a step the host takes the slices of the state (the wave gauges, the free-surface outputs, the time step); the
// potential comes from the device when something asks for the 3D velocities (fdm_fnpf::vel3D_fill: a volume output,
// the regression dump) and at the end of the run.
//
// N 60 3 (the reference device in double): the stages on the device, the Laplace equation of every stage solved on
// the host by the CPU's own stage solve from the stage values of the device; the kernels of the Laplace equation
// are compared with the CPU's (fnpf_device::check).

// false: the CPU step takes this time step
bool fnpf_RK3::device_step(lexer *p, fdm_fnpf *c, ghostcell *pgc, solver *psolv, ioflow *pflow)
{
    if(p->N60<=0 || dev_off)
    return false;

    if(pdev==nullptr)
    {
        std::string why = pamr!=nullptr ? std::string("mesh refinement (G 1)") : fnpf_device::unsupported(p,c);

        if(!why.empty())
        {
        if(p->mpirank==0)
        cout<<"!!! FNPF on a device (N 60 "<<p->N60<<"): not available with "<<why<<"; the CPU step !!!"<<endl;

        dev_off = true;
        return false;
        }

        std::string err;
        pdev = new fnpf_device(p,c,pgc,pflow,err);

        if(!pdev->ok())
        {
        cout<<"!!! FNPF on a device (N 60 "<<p->N60<<"): "<<err<<"; the CPU step !!!"<<endl;

        delete pdev;
        pdev = nullptr;
        dev_off = true;
        return false;
        }

        pdev->set_fsf(p,pf);
        pdev->push(p,c);

        cout<<"FNPF on a device (N 60 "<<p->N60<<"): "<<pdev->name()<<", "<<setprecision(4)<<double(pdev->memory_bytes())/1.0e6
            <<" MB, "<<pdev->zone_columns()<<" zone columns, fsfdisc text "<<pdev->disc_text()<<"; "<<pdev->solve_info()<<endl;

        if(pdev->dynamic_coast())
        cout<<"FNPF on a device: dynamic wetting and drying (A 343 2): the flag update by the CPU on the host"
            <<(p->N60==3 ? ", every step with wetdry of the first stage" : " in the steps in which a cell can change its flag")<<endl;

        if(p->A430>0.0 && !pdev->host_solve())
        cout<<"FNPF on a device: A 430 is not used, the solves stop at N 44"<<endl;

        // X 10: the bodies on the host, as fnpf_rk calls them: stage() with the tendencies of the device after its
        // tendencies, surface() on the stage values of the device before its fsfdisc (the stage values over the
        // footprints back to the device). N 60 3: the state of the host and the solves of the host. N 60 1, 2: the
        // solves on the device, the host state in the band of the body (bod_mask, colmask)
        if(pbody->present())
        {
        if(pdev->host_solve())
        cout<<"FNPF on a device: resolved bodies (X 10) on the host, the stage solves and the psi solves of their loads "
            <<"by the CPU's solver"<<endl;
        else
        {
        cout<<"FNPF on a device: resolved bodies (X 10) on the host with its state in the band of "<<int(bod_r)
            <<" columns around them; the phi and psi solves on the device, the columns at a body with the rows of the host"<<endl;

        // the psi solves of the loads on the device: the rows and the right-hand side of the body columns from the
        // host assembly (the face data of the solve), then the potential of the device back
        // the operator of the initial state with the rows of its body columns (the psi solves of the first stage
        // come before the first stage's own operator)
        body_band(p,c);
        pdev->operator_init(p);
        pgc->start7V(p,c->Fi,c->bc,gcval);
        c->colmask = bod_mask.data();
        plap0->assemble_only = true;
        plap0->start(p,c,pgc,psolv,pf,c->Fi,c->Fifsf);
        plap0->assemble_only = false;
        c->colmask = nullptr;
        pdev->body_rows(p,c);
        pdev->coarsen();

        pbody->set_psi_solver([this,psolv](lexer *pp, fdm_fnpf *cc, ghostcell *pg, double *f, slice &D)
        {
            plap0->assemble_only = true;
            plap0->start(pp,cc,pg,psolv,pf,f,D);
            plap0->assemble_only = false;

            if(!pdev->psi_solve(pp,cc,f,D,bod_mask.data(),bod_r))
            {
            cout<<"!!! FNPF on a device (N 60 "<<pp->N60<<"): "<<pdev->failure()<<" (a psi solve, step "<<pp->count<<") !!!"<<endl;
            pg->final(true);
            exit(1);
            }
        });
        }

        pdev->body_hook = [this,p,c,pgc,psolv](int s, int phase)
        {
            if(phase==0)
            {
            pdev->slice_to_host(FA_KE,false,ek);
            pdev->slice_to_host(FA_KF,false,fk);
            pdev->slice_to_host(FA_FZ,false,c->Fz);

            // with the solve on the device the host state of the bodies is that of the band (velcalc_sig, the
            // assembly of the psi solves)
            if(!pdev->host_solve())
            {
            // the velocities of the free-surface nodes outside the band from the device (chi_fsf reads them on the
            // whole free surface); velcalc_sig of the body makes those of the band
            pdev->surface_vel(p,s,c,bod_mask.data(),4);
            c->colmask = bod_mask.data();
            }

            pbody->stage(p,c,pgc,psolv,pf,ek,fk,s);
            c->colmask = nullptr;
            return;
            }

            slice &e = s==0 ? static_cast<slice&>(erk1) : (s==1 ? static_cast<slice&>(erk2) : static_cast<slice&>(c->eta));
            slice &f = s==0 ? static_cast<slice&>(frk1) : (s==1 ? static_cast<slice&>(frk2) : static_cast<slice&>(c->Fifsf));

            pdev->slice_to_host(fnpf_device::stage_e(s),true,e);
            pdev->slice_to_host(fnpf_device::stage_f(s),true,f);
            pbody->surface(p,c,pgc,e,f,gcval_eta,gcval_fifsf);
            pdev->slice_to_device(fnpf_device::stage_e(s),true,e);
            pdev->slice_to_device(fnpf_device::stage_f(s),true,f);
        };
        }

        // the state for whoever reads it on the host, the maxima of the step for the time step
        c->state_fill = [this,c](lexer *pp, ghostcell *pg, int level){ device_state(pp,c,pg,level); };
        c->step_max = [this](lexer *pp, double *m)
        {
            if(pdev==nullptr || dev_off)
            return false;

            pdev->step_max(pp,m);
            return true;
        };

        // the potential for whoever asks for the 3D velocities
        const std::function<void(lexer*,ghostcell*)> fill = c->vel3D_fill;

        c->vel3D_local = [this,c,fill](lexer *pp, ghostcell *pg){ return device_local(pp,c,pg,fill); };

        c->vel3D_fill = [this,c,fill](lexer *pp, ghostcell *pg)
        {
            device_state(pp,c,pg,2);
            device_fields(pp,c,pg);

            // the 3D velocities only where they are kept (fdm_fnpf::vel3D_make; the printer asks without them, e.g.
            // for the breaking log P 59)
            if(fill && c->U!=nullptr)
            fill(pp,pg);
        };

        dev_t0 = pgc->timer();
    }

    const double t0 = pgc->timer();

    // the relaxation zones of the step: the factors of the stage as stage_surface sets them, then the routines of
    // the CPU on the probe slices
    pflow->wavegen_stage_fnpf(p,c,pgc,p->simtime+p->dt,1.0);

    if(!pdev->zones(p,pgc,pflow))
    {
    cout<<"!!! FNPF on a device (N 60 "<<p->N60<<"): "<<pdev->failure()<<" (step "<<p->count<<"); the CPU step from here !!!"<<endl;

    pdev->waves_off();

    dev_fi = false;
    device_state(p,c,pgc,2);
    device_fields(p,c,pgc);
    dev_off = true;
    c->state_fill = nullptr;
    c->step_max = nullptr;
    return false;
    }

    {
    const std::string wn = pdev->wave_note();
    if(!wn.empty())
    cout<<"FNPF on a device: "<<wn<<endl;
    }

    // A 430: the tolerance of the stage solves, A 321: their start values (fnpf_RK3::start)
    fnpf_laplace_cds2::stage_tol = true;
    const bool sv = (p->A321>=1);
    const bool kc = (p->A321>=2 && p->N10==1);

    // A 350 4, 5: the relaxation zones without crest points (fnpf_rk::stage_surface; once)
    if(p->A350==4 || p->A350==5)
    pf->breaking_zones(p,pflow);

    for(int s=0; s<3; ++s)
    {
        pdev->stage(p,s);

        if(pdev->host_solve())
        {
            slice &e = s==0 ? static_cast<slice&>(erk1) : (s==1 ? static_cast<slice&>(erk2) : static_cast<slice&>(c->eta));
            slice &f = s==0 ? static_cast<slice&>(frk1) : (s==1 ? static_cast<slice&>(frk2) : static_cast<slice&>(c->Fifsf));

            pdev->sync();
            pdev->break_info();
            pdev->pull_stage(p,c,s,e,f);

            // as stage_surface after fsfdisc
            pgc->gcsl_start4(p,c->WL,50);
            pgc->gcsl_start4(p,c->Ex,1);
            pgc->gcsl_start4(p,c->Ey,1);
            sigma_update(p,c,pgc,pf,e);
            fsfbc_sig(p,c,pgc,f,c->Fi);
            bedbc_sig(p,c,pgc,c->Fi,pf);
            pdev->check_bed(p,c);

            // every row stored (N 27 0), for the comparison
            const int n27 = p->N27;
            p->N27 = 0;
            stage_solve(p,c,pgc,psolv,e,f,sv ? (s==0 ? 1 : (s==1 ? 3 : 2)) : 0,s==0 ? 1.0 : 0.0,kc && s>0);
            p->N27 = n27;

            pdev->check(p,c);
            pdev->push_fi(p,c);
            pdev->fz(s);
            pdev->sync();
            pdev->check_fz(p,c);
        }

        else
        {
            // X 10: the sigma grid and the boundary conditions of Fi on the host, the body geometry, the rows and
            // the right-hand side of the body columns (fnpf_laplace_6DOF::start without the solve)
            const bool bodies = pdev->bodies();

            if(bodies)
            {
            slice &e = s==0 ? static_cast<slice&>(erk1) : (s==1 ? static_cast<slice&>(erk2) : static_cast<slice&>(c->eta));
            slice &f = s==0 ? static_cast<slice&>(frk1) : (s==1 ? static_cast<slice&>(frk2) : static_cast<slice&>(c->Fifsf));

            pdev->sync();
            pdev->pull_stage(p,c,s,e,f);
            pgc->gcsl_start4(p,c->WL,50);
            pgc->gcsl_start4(p,c->Ex,1);
            pgc->gcsl_start4(p,c->Ey,1);

            // the band of the last geometry (the body moves less than a few columns in a stage)
            c->colmask = bod_mask.data();
            sigma_update(p,c,pgc,pf,e);
            fsfbc_sig(p,c,pgc,f,c->Fi);
            bedbc_sig(p,c,pgc,c->Fi,pf);
            pgc->start7V(p,c->Fi,c->bc,gcval);

            pbody->solve_pre(p,c,pgc);

            // the band of the new geometry: the rows of its body columns
            body_band(p,c);
            c->colmask = bod_mask.data();
            plap0->assemble_only = true;
            plap0->start(p,c,pgc,psolv,pf,c->Fi,f);
            plap0->assemble_only = false;
            c->colmask = nullptr;
            pdev->body_rows(p,c);
            }

            if(!pdev->solve(p,s))
            {
            cout<<"!!! FNPF on a device (N 60 "<<p->N60<<"): "<<pdev->failure()<<" (step "<<p->count<<") !!!"<<endl;
            pgc->final(true);
            exit(1);
            }

            // the body band (fnpf_6DOF::post_solve) on the host, the body nodes back
            if(bodies)
            {
            pdev->x_to_host(p,c->Fi,bod_mask.data(),bod_r);
            pbody->solve_post(p,c,pgc,c->Fi);
            pdev->x_from_host(p,c->Fi,bod_mask.data(),1);
            }

            pdev->break_info();
            pdev->fz(s);
        }
    }

    if(pdev->has_breaking() && p->mpirank==0 && (p->count%p->P12==0))
    cout<<"breaking: "<<pdev->breaking_cells()<<endl;

    // X 10: the velocities of the end of the step on the host (fnpf_rk::step_velocity: the body nodes, the loads of
    // the next stage and the body output read them)
    const bool bodies = pbody->present();

    fnpf_laplace_cds2::stage_tol = false;

    pdev->velocities(p);

    if(!pdev->sync())
    {
    cout<<"!!! FNPF on a device (N 60 "<<p->N60<<"): "<<pdev->failure()<<" (step "<<p->count<<") !!!"<<endl;
    pgc->final(true);
    exit(1);
    }

    // B 98 3, 4: ZSN of the inflow columns as the last sigma_update of the step leaves them (the wave theory of the
    // next step, fnpf_precalc_dirichlet, reads them)
    if(pdev->has_inflow())
    pdev->inflow_zsn(p);

    const double t1 = pgc->timer();

    // the state stays on the device: the host takes eta, the slices of the state or the potential when something
    // reads them (fdm_fnpf::state_fill, vel3D_fill; the time step takes its maxima from the device, step_max).
    // Every step: with the regression dump, a coupled receiver, the solve on the host (N 60 3)
    dev_fi = dev_st = dev_eta = dev_loc = false;

    if(getenv("REEF3D_REGRESSION_DIR")!=nullptr || reefcouple::sender!=nullptr || pdev->host_solve() || bodies)
    device_state(p,c,pgc,2);

    if(bodies)
    {
    if(!pdev->host_solve())
    c->colmask = bod_mask.data();
    step_velocity(p,c,pgc);
    c->colmask = nullptr;
    }

    const bool last = (p->count>=p->N45 || p->simtime+p->dt>=p->N41);

    // REEF3D_FNPF_DEVICE_STEPFILL=0: the regression dump without the fields of every step (only the steps the
    // outputs fill, e.g. the columns of the point outputs, and the last)
    const char *sf = getenv("REEF3D_FNPF_DEVICE_STEPFILL");
    const bool stepfill = getenv("REEF3D_REGRESSION_DIR")!=nullptr && !(sf!=nullptr && atoi(sf)==0);

    if(stepfill || last)
    {
    device_state(p,c,pgc,2);
    device_fields(p,c,pgc);
    }

    dev_tstep += t1-t0;
    ++dev_steps;

    if(last)
    device_summary(p);

    return true;
}

// the state of the device on the host: level 1 eta (the gauges), 2 the slices of the state, sigma and the ghost cells
// as the CPU step leaves them
void fnpf_RK3::device_state(lexer *p, fdm_fnpf *c, ghostcell *pgc, int level)
{
    if(pdev==nullptr || dev_off || dev_st || (level<2 && dev_eta))
    return;

    const double t1 = pgc->timer();

    if(level<2)
    {
    pdev->pull_eta(c);
    dev_eta = true;
    dev_tpull += pgc->timer()-t1;
    return;
    }

    // the 3D sigma metrics are stored (P 85, P 88, P 140): sigma_update takes them from the gradients of fsfdisc, so
    // these come along
    const bool sig3D = p->sigx!=nullptr;

    pdev->pull(p,c,sig3D);

    if(sig3D)
    {
    pgc->gcsl_start4(p,c->Ex,1);
    pgc->gcsl_start4(p,c->Ey,1);
    }

    {
    // sigz (and ZSN, ZSP while allocated) of the state, the ghost cells of WL
    pgc->gcsl_start4(p,c->WL,50);
    sigma_update(p,c,pgc,pf,c->eta);

    // the ghost cells of Us, Vs, Ws and eta_n as velcalc_sig sets them
    slice *const vs[3] = {&c->Us,&c->Vs,&c->Ws};

    for(slice *v : vs)
    {
        k=p->knoz;
        ILOOP
        JLOOP
        if(p->flag7[FIJK]>0)
        {
            slice &g = *v;

            if(p->flag7[FIm1JK]<0)
            g(i-1,j) = g(i-2,j) = g(i-3,j) = g(i,j);

            if(p->flag7[FIp1JK]<0)
            g(i+1,j) = g(i+2,j) = g(i+3,j) = g(i,j);

            if(p->flag7[FIJm1K]<0)
            g(i,j-1) = g(i,j-2) = g(i,j-3) = g(i,j);

            if(p->flag7[FIJp1K]<0)
            g(i,j+1) = g(i,j+2) = g(i,j+3) = g(i,j);
        }
    }

    SLICELOOP4
    c->eta_n(i,j) = c->eta(i,j);

    pgc->gcsl_start4(p,c->eta_n,1);

    c->vel_state = 2;
    }

    dev_st = dev_eta = true;
    ++dev_states;
    dev_tpull += pgc->timer()-t1;
}

// the point outputs (P 65, P 85, P 88, P 140) read the 3D velocities and sigma metrics only in a few columns: the
// slices and the potential of the columns within 7 of their points from the device, sigma_update, fsfbc_sig and
// bedbc_sig within 6, velcalc_sig within 4 (its stencil reaches 2, the outputs interpolate and differentiate within 2),
// the same routines of the CPU as the full fill with fdm_fnpf::colmask; false: the printer fills all
bool fnpf_RK3::device_local(lexer *p, fdm_fnpf *c, ghostcell *pgc, const std::function<void(lexer*,ghostcell*)> &fill)
{
    if(pdev==nullptr || dev_off)
    return false;

    // the whole grid is on the host already (the slices and the potential): the full fill makes the velocities
    if(dev_st && dev_fi)
    return false;

    if(dev_loc)
    return true;

    if(dev_mask_state==0)
    {
        dev_mask_state = -1;

        const char *env = getenv("REEF3D_FNPF_LOCAL_FILL");
        bool ok = !(env!=nullptr && atoi(env)==0) && p->mpi_size==1 && c->U!=nullptr && p->X10==0;

        std::vector<std::pair<double,double>> xy;
        for(int n=0; n<p->P65; ++n)  xy.push_back({p->P65_x[n],p->P65_y[n]});
        for(int n=0; n<p->P85; ++n)  xy.push_back({p->P85_x[n],p->P85_y[n]});
        for(int n=0; n<p->P88; ++n)  xy.push_back({p->P88_x[n],p->P88_y[n]});
        for(int n=0; n<p->P140; ++n) xy.push_back({p->P140_x[n],p->P140_y[n]});

        // the slices with their ghost cells: IJ of i = imin .. imax-1, j = jmin .. jmax-1
        dev_mask.assign(size_t(p->imax)*size_t(p->jmax),127);

        for(const auto &x : xy)
        {
            const int ip = p->posc_i(x.first);
            const int jp = p->j_dir==1 ? p->posc_j(x.second) : 0;

            // next to the edge of the grid the ghost cells come in: the full fill
            if(ip<8 || ip>p->knox-9 || (p->j_dir==1 && (jp<8 || jp>p->knoy-9)))
            ok = false;

            for(i=ip-7; i<=ip+7; ++i)
            for(j=jp-7; j<=jp+7; ++j)
            if(i>=0 && i<p->knox && j>=0 && j<p->knoy)
            {
                const int d = MAX(abs(i-ip),p->j_dir==1 ? abs(j-jp) : 0);
                signed char &m = dev_mask[IJ];
                m = MIN(int(m),d);
            }
        }

        if(ok && !xy.empty())
        dev_mask_state = 1;

        if(p->mpirank==0)
        cout<<"FNPF on a device: the point outputs "<<(dev_mask_state==1 ? "fill only the columns around their points" : "fill the whole grid")<<endl;
    }

    if(dev_mask_state!=1)
    return false;

    const double t0 = pgc->timer();

    if(!pdev->sync())
    return false;

    pdev->pull_cols(p,c,dev_mask.data(),7);

    c->colmask = dev_mask.data();

    if(p->sigx!=nullptr)
    {
    pgc->gcsl_start4(p,c->Ex,1);
    pgc->gcsl_start4(p,c->Ey,1);
    }

    pgc->gcsl_start4(p,c->WL,50);
    sigma_update(p,c,pgc,pf,c->eta);

    SLICELOOP4
    c->eta_n(i,j) = c->eta(i,j);

    pgc->gcsl_start4(p,c->eta_n,1);

    c->vel_state = 2;

    fsfbc_sig(p,c,pgc,c->Fifsf,c->Fi);
    pgc->start7V(p,c->Fi,c->bc,gcval);
    bedbc_sig(p,c,pgc,c->Fi,pf);

    if(fill)
    fill(p,pgc);

    c->colmask = nullptr;

    dev_loc = true;
    ++dev_locals;
    dev_tpull += pgc->timer()-t0;

    return true;
}

// the fields the slices of a step do not hold: the gradients of fsfdisc and the potential with its ghost nodes, as
// the CPU step leaves them
void fnpf_RK3::device_fields(lexer *p, fdm_fnpf *c, ghostcell *pgc)
{
    if(pdev==nullptr || dev_fi)
    return;

    const double t0 = pgc->timer();

    pdev->pull(p,c,true);

    pgc->gcsl_start4(p,c->Ex,1);
    pgc->gcsl_start4(p,c->Ey,1);

    fsfbc_sig(p,c,pgc,c->Fifsf,c->Fi);
    pgc->start7V(p,c->Fi,c->bc,gcval);

    // X 10: the body nodes as the last solve left them (fsfbc_sig set the free-surface nodes of the footprints)
    if(pbody->present())
    pbody->solve_post(p,c,pgc,c->Fi);

    bedbc_sig(p,c,pgc,c->Fi,pf);

    // ... with the solve on the device the velocities of the step were made in the band of the bodies: all of them
    if(pbody->present() && !pdev->host_solve())
    step_velocity(p,c,pgc);

    dev_fi = true;
    ++dev_fulls;
    dev_tpull += pgc->timer()-t0;
}

void fnpf_RK3::device_summary(lexer *p)
{
    if(dev_done || pdev==nullptr || p->mpirank!=0)
    return;

    dev_done = true;

    const double n = double(MAX(dev_steps,1L));

    cout<<"FNPF device: "<<dev_steps<<" steps on "<<pdev->name()<<", "<<setprecision(4)<<double(pdev->launches())/n<<" launches and "
        <<double(pdev->syncs())/n<<" waits per step, "<<1000.0*dev_tstep/n<<" ms per step ("<<1000.0*pdev->wait_time()/n
        <<" ms waiting for the device), "<<1000.0*dev_tpull/n<<" ms for the fields ("<<dev_states<<" times the slices of the state, "<<dev_fulls<<" times the potential, "<<dev_locals<<" times the columns of the point outputs), device busy "
        <<pdev->busy_time()<<" s"<<endl;

    cout<<"FNPF device: "<<pdev->solve_info()<<endl;

    if(pdev->has_breaking())
    cout<<"FNPF device: breaking (A 350 "<<p->A350<<(p->A350>=4 ? ", the crest tracking on the host" : (p->A350>=2 ? ", the model on the host" : ""))<<(p->A352>=1 && p->A352<=3 ? ", the filter of A 352 on the host" : "")<<"), "<<pdev->damp_fields()<<" damped fields, "<<setprecision(4)<<pdev->damp_sweeps()<<" sweeps per field"<<endl;

    if(pdev->has_inflow())
    cout<<"FNPF device: the wave generation at the inflow face (B 98 "<<p->B98<<") on the host, "<<setprecision(4)
        <<1000.0*pdev->inflow_time()/n<<" ms per step"<<endl;

    if(pdev->dynamic_coast())
    cout<<"FNPF device: wetting and drying (A 343 2): "<<pdev->flag_updates()<<" flag updates ("<<pdev->quiet_updates()
        <<" without a cell whose flag can change), "<<pdev->flag_changes()<<" flags changed, "<<setprecision(4)
        <<1000.0*pdev->wd_host_time()/n<<" ms per step on the host"<<endl;

    for(const fnpf_device::diff &d : pdev->differences())
    cout<<"FNPF device check: "<<d.name<<": largest difference from the CPU "<<setprecision(3)<<d.d<<" (largest value "<<d.v<<")"<<endl;

    cout<<pdev->details();

    const std::string prof = pdev->profile_report(n);
    if(!prof.empty())
    cout<<"FNPF device: the GPU time per kernel (REEF3D_FNPF_DEVICE_PROFILE)"<<endl<<prof;
}

// X 10: the Chebyshev distance in columns from the columns with a body node (the free-surface node too), at most 127
void fnpf_RK3::body_band(lexer *p, fdm_fnpf *c)
{
    const int nx = p->knox, ny = p->knoy, nz = p->knoz;
    bod_mask.assign(size_t(p->imax)*size_t(p->jmax),127);

    if(c->FBF==nullptr)
    return;

    std::vector<int> d(size_t(nx)*size_t(ny),127);

    ILOOP
    JLOOP
    {
        k=0;
        const int c0 = FIJK;

        for(int kk=0; kk<=nz; ++kk)
        if(c->FBF[c0+kk]>0.5)
        {
        d[size_t(i)*ny+j] = 0;
        break;
        }
    }

    // two passes of the 8-neighbour distance (exact for the Chebyshev distance)
    for(int ii=0; ii<nx; ++ii)
    for(int jj=0; jj<ny; ++jj)
    {
        int &v = d[size_t(ii)*ny+jj];
        for(int di=-1; di<=0; ++di)
        for(int dj=-1; dj<=1; ++dj)
        if((di<0 || dj<0) && ii+di>=0 && jj+dj>=0 && jj+dj<ny)
        v = MIN(v,d[size_t(ii+di)*ny+jj+dj]+1);
    }

    for(int ii=nx-1; ii>=0; --ii)
    for(int jj=ny-1; jj>=0; --jj)
    {
        int &v = d[size_t(ii)*ny+jj];
        for(int di=0; di<=1; ++di)
        for(int dj=-1; dj<=1; ++dj)
        if((di>0 || dj>0) && ii+di<nx && jj+dj>=0 && jj+dj<ny)
        v = MIN(v,d[size_t(ii+di)*ny+jj+dj]+1);
    }

    ILOOP
    JLOOP
    bod_mask[IJ] = (signed char)MIN(d[size_t(i)*ny+j],127);
}
