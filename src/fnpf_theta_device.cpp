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


#include"fnpf_theta.h"
#include"fnpf_device.h"
#include"lexer.h"
#include"fdm_fnpf.h"
#include"ghostcell.h"
#include"ioflow.h"
#include"solver.h"
#include"fnpf_laplace_cds2.h"
#include"fnpf_fsf.h"
#include"fnpf_body.h"
#include"fnpf_prof.h"
#include"reefcouple.h"
#include<string>
#include<functional>
#include<iomanip>
#include<cstdlib>

// A 310 5 on a device (N 60, fnpf_device.h): fnpf_theta::step with the free surface of the step on the device. The CPU
// step is not touched; without N 60 nothing of this exists.
//
// N 60 1, 2 (step_device): the whole step on the device: the damping of the breaking, the tendencies, the sums of the
// step (fnk_th), the zones, the Robin problem of every pass (th_robin), precond_adv (fnk_adv), the breaking with its
// criterion eta > gamma h, w and the surface velocities of the end of the step. The host decides on the passes, and
// evaluates the wave targets where the device cannot (fnpf_device::zones). The state stays on the device: the host
// takes it when something reads it (fdm_fnpf::state_fill, vel3D_fill, step_max), as with RK3 (fnpf_RK3_device.cpp).
//
// N 60 3 (the reference device in double): the Robin problem on the host. The device has eta, Fifsf and the slices of
// the step and does the damping, the tendencies at t^n and at every corrector state, the sums of the step, fsfdisc of
// the corrector states and of the end of the step, the breaking, and w^n+1. The host does the zones, the sigma grid,
// the boundary values of Fi, robin_solve_mg, precond_adv, the consistency solve, and the velocities. The slices go to
// the host and come back where the other side needs them; the state of the host is complete after every step.
//
// Not with resolved bodies, wetting and drying, mesh refinement, A 306 2, A 308, A 379, B 98 3/4, B 99 3 to 7
// (fnpf_device::unsupported). A step that fails is repeated with half the step (A 406) with N 60 1, 2, as on the CPU; with
// N 60 3 the run stops.

void fnpf_theta::device_free()
{
    delete pdev;
    pdev = nullptr;
}

// the time level before, for a checkpoint
void fnpf_theta::ckpt_pull()
{
    if(pdev==nullptr)
    return;

    pdev->slice_to_host(FA_TNEO,false,Neo);
    pdev->slice_to_host(FA_TNFO,false,Nfo);
    pdev->slice_to_host(FA_TEKO,false,eko);
    pdev->slice_to_host(FA_TFKO,false,fko);
}

// false: the CPU step takes this time step
bool fnpf_theta::device_step(lexer *p, fdm_fnpf *c, ghostcell *pgc, solver *psolv, ioflow *pflow)
{
    if(p->N60<=0 || dev_off)
    return false;

    if(pdev==nullptr)
    {
        std::string why = pamr!=nullptr ? std::string("mesh refinement (G 1)") : fnpf_device::unsupported(p,c);

        if(why.empty() && lsolv!=1)
        why = "a solver other than REEFMG (A 306 1, N 10 1)";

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

        // the slices of the step before (after a hot start they are those of the CPU steps)
        pdev->slice_to_device(FA_TNEO,false,Neo);
        pdev->slice_to_device(FA_TNFO,false,Nfo);
        pdev->slice_to_device(FA_TEKO,false,eko);
        pdev->slice_to_device(FA_TFKO,false,fko);

        cout<<"FNPF on a device (N 60 "<<p->N60<<"), A 310 5: "<<pdev->name()<<", "<<setprecision(4)<<double(pdev->memory_bytes())/1.0e6
            <<" MB; the free surface of the step on the device, the Robin problem of every pass "
            <<(pdev->host_solve() ? "on the host" : "on the device ("+pdev->solve_info()+")")<<endl;

        // N 60 1, 2: the state for whoever reads it on the host, the maxima of the step for the time step
        if(!pdev->host_solve())
        {
        pf->wetdry(p,c,pgc,c->eta,c->Fifsf);

        c->state_fill = [this,c](lexer *pp, ghostcell *pg, int level){ device_state(pp,c,pg,level); };

        c->step_max = [this](lexer *pp, double *m)
        {
            pdev->step_max(pp,m);
            return true;
        };

        c->step_cells = [this](lexer *pp, std::vector<double> &cl){ return pdev!=nullptr && pdev->step_cells(pp,cl); };

        const std::function<void(lexer*,ghostcell*)> fill = c->vel3D_fill;

        c->vel3D_fill = [this,c,fill](lexer *pp, ghostcell *pg)
        {
            device_state(pp,c,pg,2);
            device_fields(pp,c,pg);

            // the 3D velocities only where they are kept (fdm_fnpf::vel3D_make)
            if(fill && c->U!=nullptr)
            fill(pp,pg);
        };
        }
    }

    // N 60 1, 2: the whole step on the device
    if(!pdev->host_solve())
    {
    // after a rejected step: grow by at most 2 per step (fnpf_theta::start)
    if(retry_steps>0 && dt_prev>0.0)
    {
    p->dt = MIN(p->dt, 2.0*dt_prev);
    --retry_steps;
    }

    if(p->A406>0)
    pdev->th_save();

    sv_dtprev = dt_prev;
    sv_nstep = nstep;

    for(int q=0; ; ++q)
    {
    dev_last = (q>=p->A406);

    if(step_device(p,c,pgc,pflow))
    return true;

    const char *why = fail_why==1 ? "a Laplace solve failed" : (fail_why==2 ? "surface velocity jump" : "state not finite");

    if(dev_last)
    {
    cout<<"!!! FNPF on a device (N 60 "<<p->N60<<"), A 310 5: "<<why<<" (step "<<p->count<<", "<<pdev->failure()<<"), "
        <<q<<" repeats of the step (A 406) !!!"<<endl;
    pgc->final(true);
    exit(1);
    }

    cout<<"A 310 5: step at t = "<<setprecision(8)<<p->simtime<<setprecision(4)<<" s with dt = "<<p->dt<<" s rejected ("<<why
        <<"), repeated with dt = "<<0.5*p->dt<<" s (A 406)"<<endl;

    pdev->th_restore();
    dt_prev = sv_dtprev;
    nstep = sv_nstep;
    p->dt *= 0.5;
    ++retrysum;
    retry_steps = 4;
    }
    }

    const double dt = p->dt;
    int i,j;

    step_fail = false;
    fail_why = 0;

    // the damping of the breaking of the last step
    pdev->th_damp(p);

    // the wave targets at t^n+1 (the zones are on the host)
    {
    const double st = p->simtime;
    p->simtime = st + dt;
    pflow->wavegen_precalc_fnpf(p,c,pgc);
    p->simtime = st;
    }

    // the tendencies at t^n, the predictor
    pdev->th_tend(FA_E0);

    beta = theta*theta;
    betasum += beta;

    double ab0=1.0, ab1=0.0;

    if(nstep>0 && dt_prev>0.0)
    {
    const double r = dt/dt_prev;
    ab0 = 1.0 + 0.5*r;
    ab1 = -0.5*r;
    }

    pdev->th_predict(p,ab0,ab1,theta,beta);
    pdev->sync();

    pdev->slice_to_host(FA_EN,true,en);
    pdev->slice_to_host(FA_E1,true,erk1);
    pdev->slice_to_host(FA_F1,true,frk1);
    pdev->slice_to_host(FA_TRS,true,Rs);

    // the zones of eta as an affine map, the predicted state through them (fnpf_theta::step)
    relax_affine(p,c,pgc,pflow,0,relRe,relTe);

    SLICELOOP4
    erk1(i,j) = relRe(i,j)*erk1(i,j) + relTe(i,j);

    pgc->gcsl_start4(p,erk1,gcval_eta);
    pflow->fifsf_relax(p,pgc,frk1);
    pgc->gcsl_start4(p,frk1,gcval_fifsf);
    pgc->gcsl_start4(p,Rs,gcval_fifsf);

    pflow->inflow_fnpf(p,c,pgc,c->Fi,c->Uin,frk1,erk1);

    pdev->slice_to_device(FA_TRE,false,relRe);
    pdev->slice_to_device(FA_TTE,true,relTe);
    pdev->slice_to_device(FA_E1,true,erk1);
    pdev->slice_to_device(FA_F1,true,frk1);

    // fsfdisc of the predicted state on the device, the sigma grid and the boundary values of Fi on the host
    pdev->th_disc(FA_E1,FA_F1);
    pdev->sync();
    pdev->pull_stage(p,c,0,erk1,frk1);
    pgc->gcsl_start4(p,c->WL,50);
    pgc->gcsl_start4(p,c->Ex,1);
    pgc->gcsl_start4(p,c->Ey,1);

    // pass 0: the zones of Fifsf as an affine map (the Robin rows)
    relax_affine(p,c,pgc,pflow,1,relR,relT);

    sigma_update(p,c,pgc,pf,erk1);
    fsfbc_sig(p,c,pgc,frk1,c->Fi);
    bedbc_sig(p,c,pgc,c->Fi,pf);
    pgc->start7V(p,c->Fi,c->bc,gcval);

    robin_solve_mg(p,c,pgc,psolv,frk1,Rs,fnew,0);

    pdev->slice_to_device(FA_F2,true,fnew);
    pdev->slice_to_device(FA_FZ,false,wnew);

    // the corrector passes
    for(int q=0; q<npass; ++q)
    {
    passq = q;

    // corrector_state: eta of the solution, fsfdisc, the tendencies, N trapezoidal
    pdev->th_eta(p,FA_E2,theta);
    pdev->th_disc(FA_E2,FA_F2);
    pdev->th_corr(p,FA_E2);
    pdev->sync();

    pdev->pull_stage(p,c,1,erk2,fnew);
    pgc->gcsl_start4(p,c->WL,50);
    pgc->gcsl_start4(p,c->Ex,1);
    pgc->gcsl_start4(p,c->Ey,1);

    SLICELOOP4
    c->Fz(i,j) = wnew(i,j);

    // the surface Courant number of the pass: above 0.5 the change of N through precond_adv (on the host)
    double cs=0.0;
    SLICELOOP4
    if(p->wet[IJ]==1)
    cs = MAX(cs, fabs(c->Fx(i,j))*dt/p->DXN[IP] + (p->j_dir==1 ? fabs(c->Fy(i,j))*dt/p->DYN[JP] : 0.0));
    cs = pgc->globalmax(cs);

    csmaxsum = MAX(csmaxsum,cs);

    if(cs>0.5)
    {
    ++padvsum;

    pdev->slice_to_host(FA_TNEM,false,nEm);
    pdev->slice_to_host(FA_TNFM,false,nFm);
    pdev->slice_to_host(FA_TNEP,false,nEo);
    pdev->slice_to_host(FA_TNFP,false,nFo);

    SLICELOOP4
    {
    pxe(i,j) = nEm(i,j) - nEo(i,j);
    pxf(i,j) = nFm(i,j) - nFo(i,j);
    }

    precond_adv(p,c,pgc,pxe);
    precond_adv(p,c,pgc,pxf);

    SLICELOOP4
    {
    nEm(i,j) = nEo(i,j) + pxe(i,j);
    nFm(i,j) = nFo(i,j) + pxf(i,j);
    }

    pdev->slice_to_device(FA_TNEM,false,nEm);
    pdev->slice_to_device(FA_TNFM,false,nFm);
    }

    pdev->th_rs(p,theta);

    pdev->sync();
    pdev->slice_to_host(FA_TRS,true,Rs);
    pgc->gcsl_start4(p,Rs,gcval_fifsf);

    sigma_update(p,c,pgc,pf,erk2);
    fsfbc_sig(p,c,pgc,fnew,c->Fi);
    bedbc_sig(p,c,pgc,c->Fi,pf);
    pgc->start7V(p,c->Fi,c->bc,gcval);

    const double chg = robin_solve_mg(p,c,pgc,psolv,fnew,Rs,fnew,1);

    pdev->slice_to_device(FA_F2,true,fnew);
    pdev->slice_to_device(FA_FZ,false,wnew);

    ++passsum;

    if(passtol>0.0 && chg<=passtol)
    break;
    }

    passq = -1;
    ++stepsum;

    // eta^n+1 through the zones, Fifsf^n+1 = fnew
    pdev->th_eta(p,FA_E0,theta);
    pdev->th_end(p);
    pdev->sync();

    dt_prev = dt;
    ++nstep;

    pdev->slice_to_host(FA_E0,true,c->eta);
    pdev->slice_to_host(FA_F0,true,c->Fifsf);
    pgc->gcsl_start4(p,c->eta,gcval_eta);
    pgc->gcsl_start4(p,c->Fifsf,gcval_fifsf);

    // the surface of the solve (the edits below change it: then the consistency solve)
    SLICELOOP4
    {
    erk1(i,j) = c->eta(i,j);
    frk1(i,j) = c->Fifsf(i,j);
    }

    pf->wetdry(p,c,pgc,c->eta,c->Fifsf);
    pgc->gcsl_start4(p,c->eta,gcval_eta);
    pf->coastline_eta(p,c,pgc,c->eta);
    pf->coastline_fi(p,c,pgc,c->Fifsf);
    pgc->gcsl_start4(p,c->Fifsf,gcval_fifsf);

    pdev->slice_to_device(FA_E0,true,c->eta);
    pdev->slice_to_device(FA_F0,true,c->Fifsf);

    // the breaking on the device (the criteria with WL, Ex of the last fsfdisc, as on the CPU)
    if(pdev->has_breaking())
    {
    pdev->th_break(p);
    pdev->sync();
    pdev->break_info();

    if(p->mpirank==0 && (p->count%p->P12==0))
    cout<<"breaking: "<<pdev->breaking_cells()<<endl;

    // the viscosity and the flags of the CPU step, for the outputs
    SLICELOOP4
    {
    c->vb(i,j) = pdev->slice_value(FA_VB,false,IJ);
    c->breaking(i,j) = int(pdev->slice_value(FA_BRK,false,IJ)+0.5);
    c->breaklog(i,j) = c->breaking(i,j)>0 ? 1 : 0;
    }

    pdev->slice_to_host(FA_E0,true,c->eta);
    pdev->slice_to_host(FA_F0,true,c->Fifsf);
    pgc->gcsl_start4(p,c->eta,gcval_eta);
    pgc->gcsl_start4(p,c->Fifsf,gcval_fifsf);
    }

    pflow->inflow_fnpf(p,c,pgc,c->Fi,c->Uin,c->Fifsf,c->eta);

    // fsfdisc and the sigma metrics of the state on the device, the grid of the host from them
    pdev->th_grid(p,FA_E0,FA_F0);
    pdev->sync();
    pdev->pull_stage(p,c,2,c->eta,c->Fifsf);
    pgc->gcsl_start4(p,c->eta,gcval_eta);
    pgc->gcsl_start4(p,c->Fifsf,gcval_fifsf);
    pgc->gcsl_start4(p,c->WL,50);
    pgc->gcsl_start4(p,c->Ex,1);
    pgc->gcsl_start4(p,c->Ey,1);

    sigma_update(p,c,pgc,pf,c->eta);

    fsfbc_sig(p,c,pgc,c->Fifsf,c->Fi);
    bedbc_sig(p,c,pgc,c->Fi,pf);
    pgc->start7V(p,c->Fi,c->bc,gcval);

    // the consistency solve after an edit of the surface
    {
    double emax=0.0, escale=0.0;

    SLICELOOP4
    {
    emax = MAX(emax, MAX(fabs(c->eta(i,j)-erk1(i,j)), fabs(c->Fifsf(i,j)-frk1(i,j))));
    escale = MAX(escale, MAX(fabs(erk1(i,j)), fabs(frk1(i,j))));
    }

    emax = pgc->globalmax(emax);
    escale = pgc->globalmax(escale);

    if(emax>1.0e-12*MAX(escale,1.0e-20))
    {
    plap->start(p,c,pgc,psolv,pf,c->Fi,c->Fifsf);
    pgc->start7V(p,c->Fi,c->bc,gcval);
    solve_check(p);

    ++editsum;
    }
    }

    // w^n+1 on the device; the velocities on the host
    pdev->push_fi(p,c);
    pdev->fz(2);
    pdev->sync();
    pf->fsfwvel(p,c,pgc,c->eta,c->Fifsf);

    SLICELOOP4
    c->Fz(i,j) = pdev->slice_value(FA_FZ,false,IJ);

    bedbc_sig(p,c,pgc,c->Fi,pf);
    velcalc_sig(p,c,pgc,c->Fi);

    if(c->U!=nullptr)
    {
    pf->coastline_vel(p,c,pgc,c->U);
    pf->coastline_vel(p,c,pgc,c->V);
    pf->coastline_vel(p,c,pgc,c->W);
    }

    else
    {
    pf->coastline_vel_sl(p,c,pgc,c->Us);
    pf->coastline_vel_sl(p,c,pgc,c->Vs);
    pf->coastline_vel_sl(p,c,pgc,c->Ws);
    }

    c->vel_state = 2;

    device_report(p,pgc);

    return true;
}

// the lines of the step; a failed solve stops the run
void fnpf_theta::device_report(lexer *p, ghostcell *pgc)
{
    if(p->mpirank==0 && (p->count%p->P12==0))
    {
    cout<<"theta-Robin solve: "<<setprecision(3)<<solvetime<<" s total, corrector passes per step "<<double(passsum)/double(MAX(stepsum,1L))
        <<", consistency solves "<<editsum<<", advection-preconditioned passes "<<padvsum<<" (max surface Courant "<<csmaxsum<<")"
        <<", REEFMG cycles per step: pass 0 "<<double(cycsum0)/double(MAX(stepsum,1L))<<", corrector "<<double(cycsumc)/double(MAX(stepsum,1L));

    if(retrysum>0)
    cout<<", rejected steps (A 406) "<<retrysum;

    cout<<endl;
    }

    if(step_fail)
    {
    cout<<"!!! FNPF on a device (N 60 "<<p->N60<<"), A 310 5: a Laplace solve of the step failed (step "<<p->count
        <<"); with N 60 3 a step is not repeated (A 406) !!!"<<endl;
    pgc->final(true);
    exit(1);
    }
}

// N 60 1, 2: fnpf_theta::step on the device. false: the step failed (fail_why), the state is that of a step half done
bool fnpf_theta::step_device(lexer *p, fdm_fnpf *c, ghostcell *pgc, ioflow *pflow)
{
    const double t0 = pgc->timer();
    const double dt = p->dt;
    int i,j;

    step_fail = false;
    fail_why = 0;

    beta = theta*theta;
    betasum += beta;

    double ab0=1.0, ab1=0.0;

    if(nstep>0 && dt_prev>0.0)
    {
    const double r = dt/dt_prev;
    ab0 = 1.0 + 0.5*r;
    ab1 = -0.5*r;
    }

    // the damping of the breaking of the last step, the tendencies at t^n, the predictor: under way on the device ...
    pdev->th_damp(p);
    pdev->th_tend(FA_E0);
    pdev->th_predict(p,ab0,ab1,theta,beta);
    pdev->flush();

    // the zones: the targets at t^n+1 and the weights (fnpf_device::zones, as with RK3: the wave theory of the generation
    // zone on the device where it can), then their affine maps (relax_affine) with the strength of A 303. The predicted
    // Fifsf takes the zones per step (without A 303), as fifsf_relax in fnpf_theta::step
    {
    const double st = p->simtime;
    p->simtime = st + dt;
    pflow->wavegen_precalc_fnpf(p,c,pgc);
    p->simtime = st;

    // the ramp of the waves (B 101) is that of t^n, as in relax_affine
    if(!pdev->zones(p,pgc,pflow))
    {
    cout<<"!!! FNPF on a device (N 60 "<<p->N60<<"): "<<pdev->failure()<<" (step "<<p->count<<") !!!"<<endl;
    pgc->final(true);
    exit(1);
    }

    const std::string wn = pdev->wave_note();
    if(!wn.empty())
    cout<<"FNPF on a device: "<<wn<<endl;

    int rk3eq = 0;
    const double fac = relax_fac(p,p->A303,true,rk3eq);
    pdev->th_zones(fac,rk3eq==1);
    }

    const double t1 = pgc->timer();
    dev_thost += t1-t0;

    // the predicted state, pass 0; the tolerance of the solves: A 307 of the start residual when corrector passes follow
    const double rtol = (ctol>0.0 && npass>0) ? -ctol : p->N44;

    pdev->th_pred_zones();
    pdev->th_disc(FA_E1,FA_F1);

    if(pdev->th_robin(p,0,FA_E1,FA_F1,beta,rtol)<0.0)
    step_fail = true;

    cycsum0 += pdev->last_iterations();

    // the corrector passes: eta of the solution, fsfdisc, the tendencies, N trapezoidal and its change through the
    // advection (precond_adv) above a surface Courant number of 0.5
    for(int q=0; q<npass && !step_fail; ++q)
    {
    pdev->th_eta(p,FA_E2,theta);
    pdev->th_disc(FA_E2,FA_F2);
    pdev->th_corr(p,FA_E2);
    pdev->th_adv(p);
    pdev->th_rs(p,theta);

    const double chg = pdev->th_robin(p,1,FA_E2,FA_F2,beta,rtol);

    cycsumc += pdev->last_iterations();

    if(chg<0.0)
    {
    step_fail = true;
    break;
    }

    csmaxsum = MAX(csmaxsum,pdev->th_courant());

    if(pdev->th_courant()>0.5)
    ++padvsum;

    ++passsum;

    if(passtol>0.0 && chg<=passtol)
    break;
    }

    solvetime += pgc->timer()-t1;

    if(step_fail)
    {
    fail_why = 1;
    return false;
    }

    // eta^n+1 through the zones, Fifsf^n+1 = fnew
    pdev->th_eta(p,FA_E0,theta);
    pdev->th_end(p);

    dt_prev = dt;
    ++nstep;

    // the breaking (the criteria with WL, Ex of the last fsfdisc, as on the CPU). Only the filters A 352 1 to 3 edit
    // the surface of the solve: then the consistency solve
    bool edit = false;

    if(pdev->has_breaking())
    {
    const bool filter = p->A352>=1 && p->A352<=3;

    if(filter)
    {
    pdev->sync();
    pdev->slice_to_host(FA_E0,true,erk1);
    pdev->slice_to_host(FA_F0,true,frk1);
    }

    pdev->th_break(p);

    if(filter)
    {
    pdev->sync();
    double emax=0.0, escale=0.0;

    SLICELOOP4
    {
    emax = MAX(emax, MAX(fabs(pdev->slice_value(FA_E0,true,IJ)-erk1(i,j)), fabs(pdev->slice_value(FA_F0,true,IJ)-frk1(i,j))));
    escale = MAX(escale, MAX(fabs(erk1(i,j)), fabs(frk1(i,j))));
    }

    edit = emax>1.0e-12*MAX(escale,1.0e-20);
    }
    }

    // fsfdisc and the sigma metrics of the state, the consistency solve, w^n+1 and the surface velocities
    pdev->th_grid(p,FA_E0,FA_F0);

    if(edit)
    {
    if(!pdev->th_dirichlet(p))
    {
    step_fail = true;
    fail_why = 1;
    return false;
    }

    ++editsum;
    }

    pdev->fz(2);
    pdev->velocities(p);

    if(!pdev->sync())
    {
    cout<<"!!! FNPF on a device (N 60 "<<p->N60<<"): "<<pdev->failure()<<" (step "<<p->count<<") !!!"<<endl;
    pgc->final(true);
    exit(1);
    }

    // the state finite and no jump of the surface velocity, as at the end of fnpf_theta::step
    {
    double m[4];
    pdev->step_max(p,m);
    const double us = m[0]+m[1];

    if(!pdev->finite())
    {
    step_fail = true;
    fail_why = 3;
    return false;
    }

    if(!dev_last && dev_us>=0.0 && us>3.0*dev_us+1.0)
    {
    step_fail = true;
    fail_why = 2;
    return false;
    }

    dev_us = us;
    }

    ++stepsum;

    if(pdev->has_breaking())
    {
    pdev->break_info();

    if(p->mpirank==0 && (p->count%p->P12==0))
    cout<<"breaking: "<<pdev->breaking_cells()<<endl;
    }

    dev_tstep += pgc->timer()-t0;
    dev_fi = dev_st = dev_eta = false;

    device_report(p,pgc);

    // the fields of every step only for the regression dump and a coupled receiver; the last step for whatever follows
    const bool last = (p->count>=p->N45 || p->simtime+p->dt>=p->N41);

    if(getenv("REEF3D_REGRESSION_DIR")!=nullptr || reefcouple::sender!=nullptr || last)
    {
    device_state(p,c,pgc,2);
    device_fields(p,c,pgc);

    if(c->U!=nullptr && c->vel3D_fill)
    c->vel3D_fill(p,pgc);
    }

    if(last && p->mpirank==0 && !dev_done)
    {
    dev_done = true;
    const double n = double(MAX(stepsum,1L));

    cout<<"FNPF device: "<<stepsum<<" steps on "<<pdev->name()<<", "<<setprecision(4)<<double(pdev->launches())/n<<" launches and "
        <<double(pdev->syncs())/n<<" waits per step, "<<1000.0*dev_tstep/n<<" ms per step ("<<1000.0*solvetime/n<<" ms the passes, "
        <<1000.0*dev_thost/n<<" ms the wave targets and zones, "<<1000.0*pdev->wait_time()/n
        <<" ms waiting for the device), "<<1000.0*dev_tpull/n<<" ms for the fields ("<<dev_states<<" times the slices of the state, "
        <<dev_fulls<<" times the potential), device busy "<<pdev->busy_time()<<" s"<<endl;
    cout<<"FNPF device: "<<pdev->solve_info()<<endl;

    const std::string pr = pdev->profile_report(n);
    if(!pr.empty())
    cout<<pr<<endl;
    }

    return true;
}

// N 60 1, 2: the state of the device on the host: level 1 eta (the gauges), 2 the slices of the
// state, sigma and the ghost cells as the CPU step leaves them (fnpf_RK3::device_state)
void fnpf_theta::device_state(lexer *p, fdm_fnpf *c, ghostcell *pgc, int level)
{
    if(pdev==nullptr || dev_st || (level<2 && dev_eta))
    return;

    const double t0 = pgc->timer();
    int i,j,k;

    if(level<2)
    {
    pdev->pull_eta(c);
    dev_eta = true;
    dev_tpull += pgc->timer()-t0;
    return;
    }

    // with the 3D sigma metrics (P 85, P 88, P 140) sigma_update takes the gradients of fsfdisc
    const bool sig3D = p->sigx!=nullptr;

    pdev->pull(p,c,sig3D);

    if(sig3D)
    {
    pgc->gcsl_start4(p,c->Ex,1);
    pgc->gcsl_start4(p,c->Ey,1);
    }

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

    dev_st = dev_eta = true;
    ++dev_states;
    dev_tpull += pgc->timer()-t0;
}

// ... the gradients of fsfdisc and the potential with its ghost nodes, as the CPU step leaves them
void fnpf_theta::device_fields(lexer *p, fdm_fnpf *c, ghostcell *pgc)
{
    if(pdev==nullptr || dev_fi)
    return;

    const double t0 = pgc->timer();

    pdev->pull(p,c,true);

    pgc->gcsl_start4(p,c->Ex,1);
    pgc->gcsl_start4(p,c->Ey,1);

    fsfbc_sig(p,c,pgc,c->Fifsf,c->Fi);
    pgc->start7V(p,c->Fi,c->bc,gcval);
    bedbc_sig(p,c,pgc,c->Fi,pf);

    dev_fi = true;
    ++dev_fulls;
    dev_tpull += pgc->timer()-t0;
}
