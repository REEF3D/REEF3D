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
Author: Hans Bihs
--------------------------------------------------------------------*/

#include"godunov_device.h"
#include"idiff2_FS_device.h"
#include"cfd_share.h"
#include"vrans_f.h"
#include<cstdlib>
#include"momentum_rk.h"
#include<cstring>
#include<algorithm>
#include"lexer.h"
#include"ckpt_registry.h"
#include"fdm.h"
#include"ghostcell.h"
#include"bcmom.h"
#include"convection.h"
#include"godunov.h"
#include"cfd_singlephase.h"
#include"pic_gfm.h"
#include"air_skip.h"
#include"cfd_ice.h"
#include"diffusion.h"
#include"pressure.h"
#include"6DOF.h"
#include"poisson.h"
#include"ioflow.h"
#include"turbulence.h"
#include"vrans.h"
#include"solver.h"
#include"reini.h"
#include"levelset_band.h"
#include"levelset_solid_extend.h"
#include"picard.h"
#include"picard_f.h"
#include"picard_lsm.h"
#include"picard_void.h"
#include"fluid_update_fsf.h"
#include"host_threads.h"
#include"cfd_ghost_device.h"
#include"fluid_update_fsf_heat.h"
#include"fluid_update_fsf_heat_Bouss.h"
#include"fluid_update_fsf_comp.h"
#include"fluid_update_fsf_concentration.h"
#include"fluid_update_rheology.h"
#include"fluid_update_void.h"
#include"interface_width.h"
#include"cfd_rowloop.h"
#include"porosity_row.h"
#include"cfd_ghost_device.h"
#include"kepsilon_void.h"
#include"komega_IM1.h"
#include"iowave.h"
#include"ioflow_void.h"
#include"ioflow_f.h"
#include"heaviside.h"
#include"cell_index.h"
#include"pic.h"
#include"heat.h"
#include"concentration.h"
#include"density_f.h"
#include"cfd_device.h"
#include"density_df.h"
#include"density_comp.h"
#include"density_conc.h"
#include"density_heat.h"
#include"density_vof.h"
#include"density_rheo.h"
#include"rheology_cfd_wall.h"

// F 41: the momentum is made in the water and this many cells into the air around it (component_ssp)
static const int AIR_CELLS = 2;

// loop over the cells of velocity component c (0 u, 1 v, 2 w); cpor is the porosity factor CPOR1/2/3
#define MOMRK_LOOP(c, ...) \
    if((c)==0)      {ULOOP {const double cpor=CPOR1; (void)cpor; __VA_ARGS__}} \
    else if((c)==1) {VLOOP {const double cpor=CPOR2; (void)cpor; __VA_ARGS__}} \
    else            {WLOOP {const double cpor=CPOR3; (void)cpor; __VA_ARGS__}}

// no turbulence model, or k-omega without the normal stress of k (T 33 0): it adds nothing to the sources of the
// momentum and reads no velocity between the predictor and the projection
static bool turb_nosource(const lexer *p, turbulence *pturb)
{
    return dynamic_cast<kepsilon_void*>(pturb)!=nullptr || (p->T33==0 && dynamic_cast<komega_IM1*>(pturb)!=nullptr);
}

momentum_rk::momentum_rk(lexer *p, fdm *a, ghostcell *pgc, convection *pconvection, convection *ppfsfdisc, diffusion *pdiffusion,
                         pressure* ppressure, poisson* ppoisson, turbulence *pturbulence, solver *psolver, solver *ppoissonsolver,
                         ioflow *pioflow, heat *&pheat, concentration *&pconc, reini *ppreini, fsi *ppfsi)
                        :momentum_forcing(p),bcmom(p),urk1(p),urk2(p),fx(p),vrk1(p),vrk2(p),fy(p),wrk1(p),wrk2(p),fz(p),
                         ls(nullptr),frk1(nullptr),frk2(nullptr),ur(nullptr),vr(nullptr),wr(nullptr),pd(nullptr),
                         Dtmp(nullptr),Du(nullptr),Dv(nullptr),Dw(nullptr),
                         pupdate(nullptr),ppicard(nullptr)
{
    // N 60 on one rank: the loops of the host next to the device in the threads of the machine
    host_par_use(p->N60>0 && p->M10==1);

    for(int q=0; q<3; ++q)
    {
    Mx[q]=rox[q]=nullptr;
    My[q]=roy[q]=nullptr;
    Mz[q]=roz[q]=nullptr;
    }

	gcval_u=10;
	gcval_v=11;
	gcval_w=12;

    gcval_phi=51;

    if(p->F50==2)
    gcval_phi=52;

    if(p->F50==3)
    gcval_phi=53;

    if(p->F50==4)
    gcval_phi=54;

	pconvec=pconvection;
    pfsfdisc=ppfsfdisc;
	pdiff=pdiffusion;
	ppress=ppressure;
	ppois=ppoisson;
	pturb=pturbulence;
	psolv=psolver;
    ppoissonsolv=ppoissonsolver;
	pflow=pioflow;
    preini=ppreini;
    pfsi=ppfsi;
    p6dof=nullptr;

    // time integration
    scheme = SSP;
    stages = 3;
    twoproj = false;
    levelset = false;

    if(p->N40==2 || p->N40==22 || p->N40==12)
    stages = 2;

    // the one-step scheme (P9 of the CFD AMR performance plan): one stage, the Godunov convection
    // (godunov) of the momentum and the level set, one projection (N 40 5)
    if(p->N40==5)
    stages = 1;

    // the one-step scheme with two projections (N 40 6): the half step u(n+1/2), p(n+1/2) is
    // projected, the level set moves with it, then the full step (step_twoproj)
    if(p->N40==6)
    {
    stages = 1;
    twoproj = true;
    }

    if(p->N40==4 || p->N40==24 || p->N40==44)
    scheme = LOWSTORAGE;

    if(p->N40==5 || p->N40==6 || p->N40==2 || p->N40==22 || p->N40==3 || p->N40==23 || p->N40==4 || p->N40==24 || p->N40==33)
    levelset = true;

    // PIC (F 81 1, 2): the free surface comes from the particles (pic_f), not from the level set
    if(p->F81==1 || p->F81==2)
    levelset = false;

    conservative = (p->N40==33);

    // one step (the convection is time-centred), SSP-RK2 (Heun) and SSP-RK3 (Shu-Osher)
    if(stages==1)
    {
    ssp_a[0]=0.0;       ssp_b[0]=1.0;
    ssp_a[1]=0.0;       ssp_b[1]=0.0;
    ssp_a[2]=0.0;       ssp_b[2]=0.0;
    }

    if(stages==2)
    {
    ssp_a[0]=0.0;       ssp_b[0]=1.0;
    ssp_a[1]=0.5;       ssp_b[1]=0.5;
    ssp_a[2]=0.0;       ssp_b[2]=0.0;
    }

    if(stages==3)
    {
    ssp_a[0]=0.0;       ssp_b[0]=1.0;
    ssp_a[1]=0.75;      ssp_b[1]=0.25;
    ssp_a[2]=1.0/3.0;   ssp_b[2]=2.0/3.0;
    }

    // low-storage RK3 (Spalart, Moser, Rogers 1991)
    ls_alpha[0]=4.0/15.0;   ls_alpha[1]=1.0/15.0;    ls_alpha[2]=1.0/6.0;
    ls_gamma[0]=8.0/15.0;   ls_gamma[1]=5.0/12.0;    ls_gamma[2]=3.0/4.0;
    ls_zeta[0] =0.0;        ls_zeta[1] =-17.0/60.0;  ls_zeta[2] =-5.0/12.0;

    // PIC with the mesh refinement (pic_f_amr): phi comes from the particles in the stages, the level set
    // of the stages the refinement asks for (amr_phi_in, amr_phi_out) is a->phi
    if(!levelset && p->F81==1 && p->G1>0)
    {
    ls = frk1 = frk2 = &a->phi;
    phiown = false;
    }

    // level set inside the stages
    if(levelset)
    {
    ls = new field4(p);
    frk1 = new field4(p);
    frk2 = new field4(p);

        // N 63 2, 3: the stages of the level set of the one-step schemes (the scheme of F 35)
        if(stages==1 && (p->N63==2 || p->N63==3))
        {
        lsrk_n = p->N63;
        lsrk = new field4(p);
        }

        if(p->F30>0 && p->H10==0 && p->W30==0 && p->F300==0 && p->W90==0)
        pupdate = new fluid_update_fsf(p,a,pgc);

        if(p->F30>0 && p->H10==0 && p->W30==1 && p->F300==0 && p->W90==0)
        pupdate = new fluid_update_fsf_comp(p,a,pgc);

        if(p->F30>0 && p->H10>0 && p->W90==0 && p->F300==0 && p->H3==1)
        pupdate = new fluid_update_fsf_heat(p,a,pgc,pheat);

        if(p->F30>0 && p->H10>0 && p->W90==0 && p->F300==0 && p->H3==2)
        pupdate = new fluid_update_fsf_heat_Bouss(p,a,pgc,pheat);

        if(p->F30>0 && p->C10>0 && p->W90==0 && p->F300==0)
        pupdate = new fluid_update_fsf_concentration(p,a,pgc,pconc);

        if(p->F30>0 && p->H10==0 && p->W30==0 && p->F300==0 && p->W90>0)
        pupdate = new fluid_update_rheology(p);

        // single phase (F 30 0) or multiphase: no density/viscosity update from the level set
        if(p->F300>0 || p->F30==0 || pupdate==nullptr)
        pupdate = new fluid_update_void();

        if(p->F46==2)
        ppicard = new picard_f(p);

        if(p->F46==3)
        ppicard = new picard_lsm(p);

        if(p->F46!=2 && p->F46!=3)
        ppicard = new picard_void(p);
    }

    // second-order implicit diffusion
    imex = (p->D20==2 && p->D23==2 && pdiff->apply_available());
    imex_valid = 0.0;
    ckid_imex = ckpt_registry::add_raw(p,&imex_valid,1);

    // N 59 with the one-step scheme (N 40 5): the level set before its last transport
    phiold = (stages==1 && !twoproj && levelset && p->N59>0 && p->F30>0);

    // F 41 1, 2: the single-phase level set
    if((p->F41==1 || p->F41==2) && p->F30>0 && p->F81==0)
    psingle = new cfd_singlephase(p);

    // W 135: side-wall friction of the rheological phase in a channel the grid does not resolve
    if(p->W130>0 && p->W135_dw>0.0 && p->W135_b>0.0)
    pwall = new rheology_cfd_wall(p);

    // N 67 1 with N 40 5: the pressure gradient of the momentum step with the face density of the
    // level set before its last transport (frk1), the one the projection of p(n) divided by
    pgold = (stages==1 && !twoproj && levelset && p->N67==1 && p->F30>0);

    keepold = (phiold || pgold);
    phiold_valid = 0.0;
    ckid_phiold = keepold ? ckpt_registry::add_raw(p,&phiold_valid,1) : 0;
    if(p->F69>0 && p->X10>0 && p->G1==0)
    {
    lvc_b0 = new field4(p);
    lvc_b1 = new field4(p);
    }
    ckid_lvc = lvc_own(p) ? ckpt_registry::add_raw(p,&lvc_rest,1) : 0;

    if(imex)
    {
    Dtmp = new field1(p);
    Du = new field1(p);
    Dv = new field2(p);
    Dw = new field3(p);
    }

    // conservative form
    gcval_ro=1;
    ro_threshold = p->F91*p->W1 + p->W3;

    if(conservative)
    {
    ur = new field1(p);
    vr = new field2(p);
    wr = new field3(p);

        for(int q=0; q<3; ++q)
        {
        Mx[q] = new field1(p);
        My[q] = new field2(p);
        Mz[q] = new field3(p);
        rox[q] = new field1(p);
        roy[q] = new field2(p);
        roz[q] = new field3(p);
        }

        // face density
        if((p->F80==0) && p->H10==0 && p->W30==0  && p->F300==0 && p->W90==0 && p->X10==0)
        pd = new density_f(p);

        if((p->F80==0) && p->H10==0 && p->W30==0  && p->F300==0 && p->W90==0 && p->X10==1)
        pd = new density_df(p);

        if(p->F80==0 && p->H10==0 && p->W30==1  && p->F300==0 && p->W90==0)
        pd = new density_comp(p);

        if(p->F80==0 && p->H10>0 && p->F300==0 && p->W90==0)
        pd = new density_heat(p,pheat);

        if(p->F80==0 && p->C10>0 && p->F300==0 && p->W90==0)
        pd = new density_conc(p,pconc);

        if(p->F80>0 && p->H10==0 && p->W30==0  && p->F300==0 && p->W90==0)
        pd = new density_vof(p);

        if((p->F30>0 && p->H10==0 && p->W30==0  && p->F300==0 && p->W90>0) || p->F300>=1)
        pd = new density_rheo(p);
    }
}

momentum_rk::~momentum_rk()
{
    delete psingle;
    delete pwall;
    ckpt_registry::remove(ckid_imex);
    if(keepold)
    ckpt_registry::remove(ckid_phiold);
    if(ckid_lvc!=0)
    ckpt_registry::remove(ckid_lvc);
    if(phiown)
    {
    delete ls;
    delete frk1;
    delete frk2;
    delete lvc_b0;
    delete lvc_b1;
    }
    delete lsrk;
    delete ur;
    delete vr;
    delete wr;
    delete Dtmp;
    delete Du;
    delete Dv;
    delete Dw;

    for(int q=0; q<3; ++q)
    {
    delete Mx[q];
    delete My[q];
    delete Mz[q];
    delete rox[q];
    delete roy[q];
    delete roz[q];
    }
}

void momentum_rk::start(lexer *p, fdm *a, ghostcell *pgc, vrans *pvrans, sixdof *pp6dof)
{
    p6dof = pp6dof;

    // (the SSP step sets the weights of the implicit diffusion in amr_step_begin)
    if(scheme==SSP && twoproj)
    step_twoproj(p,a,pgc,pvrans,p6dof);

    if(scheme==SSP && !twoproj)
    step_ssp(p,a,pgc,pvrans,p6dof);

    if(scheme==LOWSTORAGE)
    {
    imex_step_setup(p);
    step_lowstorage(p,a,pgc,pvrans,p6dof);
    }
}

// ---------------------------------------------------------------------------------------------
// SSP Runge-Kutta
// ---------------------------------------------------------------------------------------------

// N 40 5 with PIC: the time over which the velocities go in this step (step_ssp), the particles go over dtpos
double momentum_rk::pic_dt_velocity(lexer *p, double dtpos)
{
    // the first step from a start: the velocities half a step (they are at the time of the positions)
    if(dtlast<0.0)
    dtlast = (p->I45>0 && pic::dtposition>0.0) ? pic::dtposition : ((p->I40>0 || p->I45>0) ? dtpos : 0.0);   // I 45: that of the checkpoint

    const double dtv = 0.5*(dtlast + dtpos);
    dtlast = dtpos;
    pic::dtposition = dtpos;

    return dtv;
}

void momentum_rk::step_ssp(lexer *p, fdm *a, ghostcell *pgc, vrans *pvrans, sixdof *p6dof)
{
    amr_step_begin(p,a,pgc);

    // one step: the momentum and the projection first, with the density of the level set as it is;
    // the level set then moves with the projected u(n+1). The level set is thus half a step ahead of
    // the velocities, as in the leapfrog (Stoermer-Verlet) scheme: the waves of the interface keep
    // their amplitude and phase. With the level set moved by u(n) the scheme would be the forward Euler
    // step, with the mean of u(n) and the predicted u* it amplifies the waves; both were tried.
    if(stages==1)
    {
        cfd_step_clock::lap(cfd_step_clock::BEGIN);

        // ice floes (A 380): their loads on the surface of the step
        if(a->ice!=nullptr)
        a->ice->stage(p,a,pgc,0,1,0.0,1.0,a->u,a->v,a->w);

        // PIC (F 81 1, 2): the velocities lie in the middle of the steps of the positions. With a time step that
        // changes they go from the middle of the last step to that of this one, over (dt(n-1) + dt(n))/2, the
        // particles then over dt(n). Both over dt(n), the sloshing tank lost energy with the time step that follows
        // its velocities (0.7 % per period at 1 cell of amplitude, 2.3 % at 5 cells; 0.0 and 0.2 % so)
        const double dtpos = p->dt;

        if(ppic!=nullptr && ppic->flip())
        {
        p->dt = pic_dt_velocity(p,dtpos);
        }

        amr_momentum(p,a,pgc,pvrans,p6dof,0,1);
        cfd_step_clock::lap(cfd_step_clock::MOMENTUM);

        projection(p,a,pgc,a->u,a->v,a->w,1.0);
        cfd_step_clock::lap(cfd_step_clock::PROJECTION);

        pic::dtvelocity = p->dt;
        p->dt = dtpos;

        amr_ls_transport(p,a,pgc,0);
        cfd_step_clock::lap(cfd_step_clock::LSTRANSPORT);

        if(levelset)
        amr_ls_finish(p,a,pgc,0,true,-1);
        cfd_step_clock::lap(cfd_step_clock::LSFINISH);

        amr_stage_end(p,a,pgc,0);
        cfd_step_clock::lap(cfd_step_clock::STAGEEND);

        return;
    }

    for(int s=0; s<stages; ++s)
    {
        amr_ls_transport(p,a,pgc,s);

        if(levelset)
        amr_ls_finish(p,a,pgc,s,true,-1);

        // PIC (F 81 1, 2, F 76 1): the particles and their surface to the time of the stage
        if(ppic!=nullptr && stages==3 && s>0)
        ppic->stage(p,a,pgc,s,vel(a,0,s-1),vel(a,1,s-1),vel(a,2,s-1));

        // ice floes (A 380): the floes of the stage and their loads on the new surface
        if(a->ice!=nullptr)
        a->ice->stage(p,a,pgc,s,stages,ssp_a[s],ssp_b[s],vel(a,0,s),vel(a,1,s),vel(a,2,s));

        amr_momentum(p,a,pgc,pvrans,p6dof,s,1);

        projection(p,a,pgc,velout(a,0,s),velout(a,1,s),velout(a,2,s),ssp_b[s]);
        
        // X 198 2: the bodies refitted to the projected velocity, the hulls forced again, a second projection
        if(p->X198==2 && p->X10>0)
        {
        p6dof->refit_cfd(p,a,pgc,s,velout(a,0,s),velout(a,1,s),velout(a,2,s),fx,fy,fz,ssp_b[s]);
        projection(p,a,pgc,velout(a,0,s),velout(a,1,s),velout(a,2,s),ssp_b[s]);
        }

        amr_stage_end(p,a,pgc,s);
    }

    // PIC (F 76 1): the particles to the end of the step with the input velocity of the last stage
    if(ppic!=nullptr && stages==3)
    ppic->stage(p,a,pgc,3,vel(a,0,2),vel(a,1,2),vel(a,2,2));
}

// ---------------------------------------------------------------------------------------------
// the one-step scheme with two projections (N 40 6), see momentum_rk.h
// urk1/vrk1/wrk1: u(n) (amr_step_begin); urk2/vrk2/wrk2: u(n+1/2); a->u: u(n+1)
// ---------------------------------------------------------------------------------------------

void momentum_rk::step_twoproj(lexer *p, fdm *a, ghostcell *pgc, vrans *pvrans, sixdof *p6dof)
{
    amr_step_begin(p,a,pgc);

    // 1. the half step: u(n) -> u*, projected with dt/2: u(n+1/2), divergence free, and p(n+1/2)
    amr_twoproj_momentum(p,a,pgc,pvrans,p6dof,true,1);

    projection(p,a,pgc,urk2,vrk2,wrk2,0.5);

    // 2. the level set from n to n+1 with u(n+1/2), reinitialised, the volume correction (F 46);
    // the density and viscosity of the mid-step level set (phi(n) + phi(n+1))/2 for the full step
    if(levelset)
    {
        amr_ls_transport(p,a,pgc,0);
        levelset_finish(p,a,pgc,0,true,-1);
        amr_twoproj_mid(p,a,pgc);
    }

    // 3. the full step: u(n) -> u*, projected with dt: u(n+1), p(n+1)
    amr_twoproj_momentum(p,a,pgc,pvrans,p6dof,false,1);

    projection(p,a,pgc,a->u,a->v,a->w,1.0);

    // 4. the level set, density and viscosity of n+1
    amr_stage_end(p,a,pgc,0);
}

// the momentum of a step of N 40 6 (step_twoproj; the mesh refinement calls it grid by grid)
// half: u* = u(n) + dt/2 [C(u(n); u(n)) + S - grad p(n)/rho(n) + g] + dt/2 D(u*) into urk2, the
//       forces of time n (the pressure gradient of p(n) with the face density of phi(n), gravity,
//       the sources) and the Godunov convection of u(n) with u(n)
// full: u* = u(n) + dt [C(u(n); u(n+1/2)) + S - grad p(n+1/2)/rho(n+1/2) + g]
//       + dt/2 [D(u(n)) + D(u*)] into a->u, the diffusion Crank-Nicolson where the operator is
//       available (otherwise backward Euler)
// N 59: the momentum carried with the mass flux, the update of the half step over dt/2; phi(n)
// kept in frk1 (with its ghost cells and, on a patch, the cells around it) for the density at the
// start of the full step
void momentum_rk::amr_twoproj_momentum(lexer *p, fdm *a, ghostcell *pgc, vrans *pvrans, sixdof *p6dof, bool half, int forcing)
{
    convection *pgod = (p->N59>0 && levelset && pconvec->consistent()) ? pconvec : nullptr;

    if(half)
    {
        if(pgod!=nullptr)
        {
            const size_t nn = size_t(p->imax)*p->jmax*p->kmax;
            std::copy(a->phi.V, a->phi.V + nn, frk1->V);

            pgod->consistent_set(nullptr,0.5*p->dt);
        }

        pconvec->hold(true);
        for(int c=0; c<3; ++c)
        component_onestep(p,a,pgc,pvrans,c,comp(a,urk1,vrk1,wrk1,c),urk1,vrk1,wrk1,comp(a,urk2,vrk2,wrk2,c),0.5,false);
        pconvec->hold(false);

        if(pgod!=nullptr)
        pgod->consistent_set(nullptr,0.0);

        twoproj_forcing(p,a,pgc,p6dof,urk2,vrk2,wrk2,0.5,false,forcing);

        return;
    }

    const bool cn = imex;

    if(cn)
    {
        pdiff->apply_u(p,a,pgc,DC(0),urk1,vrk1,wrk1);

        if(p->j_dir==1)
        pdiff->apply_v(p,a,pgc,DC(1),urk1,vrk1,wrk1);

        pdiff->apply_w(p,a,pgc,DC(2),urk1,vrk1,wrk1);
    }

    // N 59: the full step from the density of phi(n), a->phi is that of the middle of the step
    if(pgod!=nullptr)
    pgod->consistent_set(frk1,p->dt,true);

    pconvec->hold(true);
    for(int c=0; c<3; ++c)
    component_onestep(p,a,pgc,pvrans,c,comp(a,urk1,vrk1,wrk1,c),urk2,vrk2,wrk2,comp(a,a->u,a->v,a->w,c),1.0,cn);
    pconvec->hold(false);

    if(pgod!=nullptr)
    pgod->consistent_set(nullptr,0.0);

    twoproj_forcing(p,a,pgc,p6dof,a->u,a->v,a->w,1.0,true,forcing);
}

// the forcing of a step of N 40 6 (1: all, as momentum_forcing_start; 2: solids and topography only,
// the patches of the mesh refinement; 0: none)
void momentum_rk::twoproj_forcing(lexer *p, fdm *a, ghostcell *pgc, sixdof *p6dof, field &u, field &v, field &w,
                                  double alpha, bool final, int forcing)
{
    // the floating bodies (X 10 1): stage 0 the half step, stage 1 the full step (position Verlet,
    // sixdof_obj::rkmid)
    if(forcing==1)
    momentum_forcing_start(a, p, pgc, p6dof, pfsi, u, v, w, fx, fy, fz, final ? 1 : 0, alpha, final);

    if(forcing==2)
    amr_solid_forcing(p,a,pgc,u,v,w,alpha);
}

// the middle of a step of N 40 6: the level set (phi(n) + phi(n+1))/2 with phi(n+1) in ls, its
// density and viscosity (on a patch the cells around it from the coarser level afterwards,
// cfd_amr::step_comp)
void momentum_rk::amr_twoproj_mid(lexer *p, fdm *a, ghostcell *pgc)
{
    if(!levelset)
    return;

    LOOP
    a->phi(i,j,k) = 0.5*(a->phi(i,j,k) + (*ls)(i,j,k));

    pgc->start4(p,a->phi,gcval_phi);
    pupdate->start(p,a,pgc,urk2,vrk2,wrk2);
}

// one component of a step of the one-step schemes with the weight w of dt:
// out = uin + w dt [C(uin; U, V, W) + S + forces] + w dt D(out)                      (cn false)
// out = uin + w dt [C + S + forces] + w dt/2 [D(uin) + D(out)], D(uin) in DC(c)       (cn true)
// uin is a component of u(n) in urk1, vrk1, wrk1
void momentum_rk::component_onestep(lexer *p, fdm *a, ghostcell *pgc, vrans *pvrans, int c, field &uin,
                                    field &U, field &V, field &W, field &out, double w, bool cn)
{
	starttime=pgc->timer();

    field &F = FGH(a,c);

	sources(p,a,pgc,pvrans,c,uin,urk1,vrk1,wrk1);
	rhs(p,a,c);
    convection_start(p,a,c,uin,U,V,W);

    MOMRK_LOOP(c, out(i,j,k) = uin(i,j,k) + w*p->dt*cpor*F(i,j,k); )

    if(cn)
    {
    field &D = DC(c);
    MOMRK_LOOP(c, out(i,j,k) += 0.5*w*p->dt*D(i,j,k); )
    }

    // VRANS resistance, point-implicit with the weight of the step (B 268 1)
    pvrans->implicit_drag(p,a,c,w,out,U,V,W);
    if(pwall!=nullptr)
    pwall->implicit(p,a,c,w,out,U,V,W);

    MOMRK_LOOP(c, F(i,j,k) = 0.0; )

    diffusion_start(p,a,pgc,c,out,U,V,W,cn ? 0.5*w : w);

	// explicit diffusion (D 20 1) adds to F; zero for the implicit schemes
    MOMRK_LOOP(c, out(i,j,k) += w*p->dt*cpor*F(i,j,k); )

    MOMRK_LOOP(c, F(i,j,k) = 0.0; )

    double &t = (c==0) ? p->utime : ((c==1) ? p->vtime : p->wtime);

    if(w<1.0)
    t = pgc->timer()-starttime;
    else
    t += pgc->timer()-starttime;
}

// ---------------------------------------------------------------------------------------------
// the parts of an SSP step (step_ssp; the mesh refinement cfd_amr calls them grid by grid, with the
// fills of the patches and the composite projection in between)
// ---------------------------------------------------------------------------------------------

void momentum_rk::amr_step_begin(lexer *p, fdm *a, ghostcell *pgc)
{
    // weights of the second-order implicit diffusion of this step (also on the grids of the mesh
    // refinement, which call the parts of the step without start)
    imex_step_setup(p);

    pflow->discharge(p,a,pgc);
    pflow->inflow(p,a,pgc,a->u,a->v,a->w);
	pflow->rkinflow(p,a,pgc,urk1,vrk1,wrk1);

    // one step: u(n) with its ghost cells as the input of the stage
    if(stages==1)
    {
    const size_t nn = size_t(p->imax)*p->jmax*p->kmax;
    host_range(long(nn),[&](long q0, long q1){std::copy(a->u.V+q0,a->u.V+q1,urk1.V+q0);});
    host_range(long(nn),[&](long q0, long q1){std::copy(a->v.V+q0,a->v.V+q1,vrk1.V+q0);});
    host_range(long(nn),[&](long q0, long q1){std::copy(a->w.V+q0,a->w.V+q1,wrk1.V+q0);});

    idiff2_FS_device::mirror_start(p,a->u.V,a->v.V,a->w.V,urk1.V,vrk1.V,wrk1.V);
    }

    if(stages==3 || twoproj)
	pflow->rkinflow(p,a,pgc,urk2,vrk2,wrk2);

    // reference volume of the level set at the start of the step (F 46)
    if(levelset)
    ppicard->volcalc(p,a,pgc,a->phi);
}

// face density of the stage (conservative form) and the level-set transport into the stage output
void momentum_rk::amr_ls_transport(lexer *p, fdm *a, ghostcell *pgc, int s)
{
    // N 60: the level sets the schemes have on the device are those before the transport
    cfd_share::drop(cfd_share::PHI);
    cfd_share::drop(cfd_share::PHIN);

    // face density of the stage, before the level set is advanced
    if(conservative)
    {
    pgc->start4(p,a->ro,gcval_ro);
    face_density(p,a,pgc,RO(0,s),RO(1,s),RO(2,s));
    }

    // N 59 with N 40 5: the level set before the transport (with the projected u(n+1), which is the
    // advecting velocity of the next momentum step); the next momentum step starts its mass transport
    // from it
    if(keepold)
    {
    host_range(long(p->imax)*p->jmax*p->kmax,[&](long q0, long q1){std::copy(a->phi.V+q0,a->phi.V+q1,frk1->V+q0);});
    phiold_valid = 1.0;
    }

    if(levelset)
    levelset_transport(p,a,pgc,s);
}

void momentum_rk::amr_ls_finish(lexer *p, fdm *a, ghostcell *pgc, int s, bool picard, int iters)
{
    levelset_finish(p,a,pgc,s,picard,iters);
}

// iterations of the reinitialisation of the stage output (iters > 0)
void momentum_rk::amr_ls_reini(lexer *p, fdm *a, ghostcell *pgc, int s, int iters)
{
    p->reini_iter = iters;
    preini->resume();
    preini->start(a,p,amr_phi_out(s),pgc,pflow);
}

int momentum_rk::amr_reini_iters(lexer *p, int s) const
{
    return (s==stages-1) ? p->F44 : MAX(p->F44-1,1);
}

// convection, sources, diffusion of the three components and the direct forcing of stage s
// (forcing 1: all, as step_ssp; 2: solids and topography only, the grids of the mesh refinement)
void momentum_rk::amr_momentum(lexer *p, fdm *a, ghostcell *pgc, vrans *pvrans, sixdof *p6dof, int s, int forcing)
{
    const bool final = (s==stages-1);

    if(conservative)
    convection_conservative(p,a,pgc,s);

    // N 59 with N 40 5: the level set is half a step ahead of the velocities; the current one was
    // moved by u(n), the advecting velocity of this step. The density of the control volumes at the
    // start of the mass transport is therefore that of the level set before its last transport, so
    // that the density rho* of the update is that of the current level set, with which the
    // projection divides (with the current level set, rho* moved the water a second time: the
    // momentum of the interface was off by the distance the interface moves in a step, which grew
    // with N 47). Without it (the first step, a new patch) the current level set.
    convection *pgod = (phiold && phiold_valid>0.5 && pconvec->consistent()) ? pconvec : nullptr;

    if(pgod!=nullptr)
    pgod->consistent_set(frk1,0.0);

    columns = (p->N70>0 && pgod!=nullptr && !conservative);

    // N 60, one step on one rank with the projection on the device and nothing that forces: the
    // velocities stay on the device from the diffusion to the projection (idiff2_FS_device::hold). Between
    // the two the host has them in the cells next to ghost cells only, which is all the ghost cell
    // routines of the forcing and of the projection read. Not with a turbulence model that has a source
    // (turb_nosource) or a porous medium, whose sources read the new velocities (REEF3D_CFD_DEVICE_HOLD=0: off)
    static const bool holdenv = [](){const char *e=getenv("REEF3D_CFD_DEVICE_HOLD"); return !(e!=nullptr && e[0]=='0');}();
    idiff2_FS_device *hd = nullptr;

    if(holdenv && !columns && forcing==1 && stages==1 && !conservative && devpred_ok(p,pvrans,s) && turb_nosource(p,pturb) && p->B240==0
       && dynamic_cast<godunov_device*>(pconvec)!=nullptr && ppress->device_projection(p))
    hd = dynamic_cast<idiff2_FS_device*>(pdiff);

    if(hd!=nullptr)
    {
        // solids and a bed that do not move force the velocities where they are (idiff2_FS_device::force;
        // REEF3D_CFD_DEVICE_FORCING=0: on the host, and nothing is held)
        static const bool fon = [](){const char *e=getenv("REEF3D_CFD_DEVICE_FORCING"); return !(e!=nullptr && e[0]=='0');}();

        quiet_pre = forcing_state(p,a,pgc,p6dof,pfsi);

        if(quiet_pre!=QUIET && !((quiet_pre==STATIC || quiet_pre==BODY) && fon))
        hd = nullptr;
    }

    if(hd!=nullptr)
    hd->hold(true);

    // the velocities of the stage and the level sets are the same for the three components
    pconvec->hold(true);
    for(int c=0; c<3; ++c)
    component_ssp(p,a,pgc,pvrans,c,s);
    pconvec->hold(false);

    // not all three are held (a system the solver of the host took): to the host
    if(hd!=nullptr)
    {
        hd->hold(false);

        if(!hd->held(velout(a,0,s).V,velout(a,1,s).V,velout(a,2,s).V))
        hd->flush();
    }

    if(pgod!=nullptr)
    pgod->consistent_set(nullptr,0.0);

    field &uout = velout(a,0,s);
    field &vout = velout(a,1,s);
    field &wout = velout(a,2,s);

    if(columns)
    {
    column_return(p,a,pgc,0,uout,lost[0]);
    column_return(p,a,pgc,1,vout,lost[1]);
    }

    if(conservative)
    {
    pgc->start1(p,uout,gcval_u);
    pgc->start2(p,vout,gcval_v);
    pgc->start3(p,wout,gcval_w);
    }

    if(forcing==1)
    momentum_forcing_start(a, p, pgc, p6dof, pfsi,
                           uout, vout, wout, fx, fy, fz, s, ssp_b[s], final);

    if(forcing==2)
    amr_solid_forcing(p,a,pgc,uout,vout,wout,ssp_b[s]);
}

void momentum_rk::amr_forcing(lexer *p, fdm *a, ghostcell *pgc, sixdof *p6dof, int s)
{
    momentum_forcing_start(a, p, pgc, p6dof, pfsi,
                           velout(a,0,s), velout(a,1,s), velout(a,2,s), fx, fy, fz, s, ssp_b[s], s==stages-1);
}

// the direct forcing of solids and topography alone (as momentum_forcing_start), and the drag of the parcels of
// CPM on the mesh refinement
void momentum_rk::amr_solid_forcing(lexer *p, fdm *a, ghostcell *pgc, field &u, field &v, field &w, double alpha)
{
    std::fill(fx.V, fx.V + p->imax*p->jmax*p->kmax, 0.0);
    std::fill(fy.V, fy.V + p->imax*p->jmax*p->kmax, 0.0);
    std::fill(fz.V, fz.V + p->imax*p->jmax*p->kmax, 0.0);

    pgc->solid_forcing(p,a,alpha,u,v,w,fx,fy,fz);

    ULOOP
    u(i,j,k) += alpha*p->dt*CPOR1*fx(i,j,k);

    VLOOP
    v(i,j,k) += alpha*p->dt*CPOR2*fy(i,j,k);

    WLOOP
    w(i,j,k) += alpha*p->dt*CPOR3*fz(i,j,k);

    // CPM on the mesh refinement, two-way coupling (Q 50 1): the drag of the parcels
    if(amr_psed)
    amr_psed(p,a,alpha,u,v,w);
}

// after the projection: the level set of the stage, density and viscosity, the explicit diffusion
// of the second-order implicit scheme
void momentum_rk::amr_stage_end(lexer *p, fdm *a, ghostcell *pgc, int s)
{
    const bool final = (s==stages-1);

    // REEF3D_CFD_DEVICE_TIME=1: where the time of the stage end goes (rank 0, per step)
    static double tse[4] = {0.0,0.0,0.0,0.0};
    static long nse = 0;
    const bool tm = cfd_device_clock::on();
    double t0 = tm ? cfd_device_clock::now() : 0.0;
    auto lap = [&](int q){if(tm){const double t=cfd_device_clock::now(); tse[q]+=t-t0; t0=t;}};

    if(conservative)
    clear_FGH(p,a);

    if(levelset)
    {
        field4 &fout = final ? *ls : (s==0 ? *frk1 : *frk2);

        cfd_rows(p,3).copy(a->phi.V,fout.V);
        lap(0);

        cfd_host_start4(p,pgc,a->phi,gcval_phi);
        lap(1);

        pupdate->start(p,a,pgc,velout(a,0,s),velout(a,1,s),velout(a,2,s));
        lap(2);
    }

    imex_accumulate(p,a,pgc,s,velout(a,0,s),velout(a,1,s),velout(a,2,s));
    lap(3);

    if(tm && final)
    {
        ++nse;

        if(p->mpirank==0 && p->P12>0 && p->count%p->P12==0)
        {
            const double n = double(nse);

            cout<<"N 60 time stage end: per step level set copy "<<tse[0]/n<<" + ghost cells of the level set "<<tse[1]/n
                <<" + density and viscosity "<<tse[2]/n<<" (loop "<<fluid_update_fsf::tloop/n<<", volume sums "<<fluid_update_fsf::tsum/n
                <<", ghost cells "<<fluid_update_fsf::tgc/n<<") + velocities of the implicit part "<<tse[3]/n<<" s"<<endl;

            for(int q=0; q<4; ++q)
            tse[q] = 0.0;
            fluid_update_fsf::tloop = fluid_update_fsf::tsum = fluid_update_fsf::tgc = 0.0;
            nse = 0;
        }
    }
}

field& momentum_rk::amr_vel(fdm *a, int c, int s)
{
    // N 40 6: both steps start from u(n) in urk1
    if(twoproj)
    return comp(a,urk1,vrk1,wrk1,c);

    return vel(a,c,s);
}

// N 40 6: the half step (s 0) into urk2, the full step (s 1) into a->u; the input of both is u(n)
// in urk1 (vel)
field& momentum_rk::amr_velout(fdm *a, int c, int s)
{
    if(twoproj)
    return (s==0) ? comp(a,urk2,vrk2,wrk2,c) : comp(a,a->u,a->v,a->w,c);

    return velout(a,c,s);
}

// N 40 6: the level set of both steps in ls
field4& momentum_rk::amr_phi_in(int s)
{
    if(twoproj)
    return *ls;

    return (s==0) ? *ls : (s==1 ? *frk1 : *frk2);
}

field4& momentum_rk::amr_phi_out(int s)
{
    if(twoproj)
    return *ls;

    return (s==stages-1) ? *ls : (s==0 ? *frk1 : *frk2);
}

// N 63 2, 3: the level set of the one-step schemes in SSP-RK2 (Heun) or SSP-RK3 (Shu-Osher) stages of
// the scheme of F 35 with the velocity of the step held fixed: phi1 = phi + dt L(phi), then
// phi_k+1 = a_k phi(n) + b_k (phi_k + dt L(phi_k)); phi(n) in lsrk, the stages in ls
void momentum_rk::ls_rk_begin(lexer *p, fdm *a)
{
    cfd_share::drop(cfd_share::PHI);
    cfd_share::drop(cfd_share::PHIN);

    // N 59 with N 40 5: the level set before the transport, as amr_ls_transport keeps it (the stages
    // of the mesh refinement start here and do not pass amr_ls_transport)
    if(keepold)
    {
    host_range(long(p->imax)*p->jmax*p->kmax,[&](long q0, long q1){std::copy(a->phi.V+q0,a->phi.V+q1,frk1->V+q0);});
    phiold_valid = 1.0;
    }

    const cfd_rows R(p,3);
    R.copy(ls->V,a->phi.V);
    R.copy(lsrk->V,a->phi.V);
}

// F 48: the mask of the narrow band for the transport that follows, from its input f
void momentum_rk::ls_band_begin(lexer *p, field &f)
{
    lsband_w = p->F48;
    if(lsband_w>0.0)
    levelset_band_mask(p,f,lsband_w,lsband,lsband_work);
}

void momentum_rk::ls_rk_stage(lexer *p, fdm *a, int st, field &U, field &V, field &W)
{
    static const double a2[2] = {0.0, 0.5},       b2[2] = {1.0, 0.5};
    static const double a3[3] = {0.0, 0.75, 1.0/3.0}, b3[3] = {1.0, 0.25, 2.0/3.0};
    const double ak = (lsrk_n==3) ? a3[st] : a2[st];
    const double bk = (lsrk_n==3) ? b3[st] : b2[st];

    cfd_rows(p,3).set(a->L.V,0.0);

    if(st==0)
    ls_band_begin(p,*ls);
    if(lsband_w>0.0)
    levelset_band_active = lsband.data();
    pfsfdisc->start(p,a,*ls,4,U,V,W);
    levelset_band_active = nullptr;

    const cfd_rows R(p,3);
    const double dt = p->dt;
    R.columns([&](int, int, long q)
    {
        const int *__restrict const fl = R.flag+q;
        const double *__restrict const f0 = lsrk->V+q, *__restrict const L = a->L.V+q;
        double *__restrict const f = ls->V+q;

        #pragma omp simd
        for(int kk=0; kk<R.nk; ++kk)
        {
        const double v = ak*f0[kk] + bk*(f[kk] + dt*L[kk]);
        f[kk] = fl[kk]>0 ? v : f[kk];
        }
    });
}

// the velocity that moves the level set of the one-step schemes: N 40 5 the projected u(n+1), N 40 6
// the projected half-step velocity u(n+1/2)
field& momentum_rk::ls_vel(fdm *a, int c)
{
    return twoproj ? comp(a,urk2,vrk2,wrk2,c) : comp(a,a->u,a->v,a->w,c);
}

void momentum_rk::ls_rk_ghost(lexer *p, ghostcell *pgc)
{
    pgc->start4(p,*ls,gcval_phi);
}

// all stages on one grid (a uniform grid, level 0 with subcycling)
void momentum_rk::ls_rk_all(lexer *p, fdm *a, ghostcell *pgc, field &U, field &V, field &W)
{
    ls_rk_begin(p,a);

    // N 60: the stages with the level set kept on the device (convection::ls_stages)
    if(p->N60>0)
    {
    ls_band_begin(p,*ls);
    if(lsband_w>0.0)
    levelset_band_active = lsband.data();
    const bool done = pfsfdisc->ls_stages(p,a,pgc,*ls,U,V,W,lsrk_n,gcval_phi);
    levelset_band_active = nullptr;

    if(done)
    return;
    }

    for(int st=0; st<lsrk_n; ++st)
    {
        if(st>0)
        ls_rk_ghost(p,pgc);
        ls_rk_stage(p,a,st,U,V,W);
    }
}

// F 69 of this grid by itself (levelset_finish): a uniform grid, level 0 with subcycling (G 7 1; its patches:
// cfd_amr::lvc_level). With one time step for all levels (G 7 0): cfd_amr::lvc_correct
bool momentum_rk::lvc_own(lexer *p) const
{
    // (floating bodies with the mesh refinement: cfd_amr::lvc_body_end)
    return p->F69>0 && p->amr_patch==0 && (p->G1==0 || (p->G7==1 && p->X10==0));
}

// F 69: H(phi) of the start of the step, one cell around the grid included (the outermost cells have no neighbour)
void momentum_rk::lvc_start(lexer *p, fdm *a)
{
    const bool y = p->j_dir==1;
    lvc_h.assign(p->imax*p->jmax*p->kmax,0.0);
    for(int i=-1; i<p->knox+1; ++i)
    for(int j=(y ? -1 : 0); j<(y ? p->knoy+1 : 1); ++j)
    for(int k=-1; k<p->knoz+1; ++k)
    lvc_h[cell_index(p,i,j,k)] = heaviside_cell(p,a->phi,i,j,k);

    // floating bodies: the hull of the last correction (the first step: that of the start)
    if(lvc_b0!=nullptr && !lvc_b_set)
    {
        if(p->I45==0 || p->count_statestart==0)
        lvc_body(p,a,*lvc_b0);
        lvc_b_set = true;
    }
}

// F 69: the share of the cells outside of the hull of the floating bodies (0 in a cell taken out of the fluid by the
// solids or a hull now, flagsf4)
void momentum_rk::lvc_body(lexer *p, fdm *a, field4 &b)
{
    for(int i=0; i<p->knox; ++i)
    for(int j=0; j<p->knoy; ++j)
    for(int k=0; k<p->knoz; ++k)
    b(i,j,k) = p->flagsf4[cell_index(p,i,j,k)]>0 ? 1.0 - MAX(MIN(a->fbh4(i,j,k),1.0),0.0) : 0.0;
}

void momentum_rk::levelset_transport(lexer *p, fdm *a, ghostcell *pgc, int s)
{
    // F 69: H(phi) at the start of the step, for the conservative transport of the local volume
    // correction (levelset_volume_local)
    if(lvc_own(p) && s==0)
    lvc_start(p,a);

    const bool final = (s==stages-1);
    field4 &fout = final ? *ls : (s==0 ? *frk1 : *frk2);

    if(s==0)
    {
        const cfd_rows R(p,3);
        R.set(a->L.V,0.0);
        R.copy(ls->V,a->phi.V);

        // (the one-step scheme N 40 5: a->u is the projected u(n+1) here; N 40 6: phi(n+1) = phi(n)
        // + dt L(phi(n); u(n+1/2)) with the projected half-step velocity in urk2); N 63 2, 3: the
        // SSP-RK stages with that velocity
        if(twoproj)
        pgc->start4(p,*ls,gcval_phi);

        if(lsrk_n>1)
        ls_rk_all(p,a,pgc,ls_vel(a,0),ls_vel(a,1),ls_vel(a,2));
        else
        {
        ls_band_begin(p,*ls);
        if(lsband_w>0.0)
        levelset_band_active = lsband.data();
        pfsfdisc->start(p,a,*ls,4,ls_vel(a,0),ls_vel(a,1),ls_vel(a,2));
        levelset_band_active = nullptr;

        LOOP
        fout(i,j,k) = (*ls)(i,j,k)
                    + p->dt*a->L(i,j,k);
        }
    }

    if(s>0)
    {
        field4 &fin = (s==1) ? *frk1 : *frk2;

        LOOP
        a->L(i,j,k)=0.0;

        ls_band_begin(p,fin);
        if(lsband_w>0.0)
        levelset_band_active = lsband.data();
        pfsfdisc->start(p,a,fin,4,vel(a,0,s),vel(a,1,s),vel(a,2,s));
        levelset_band_active = nullptr;

        const double as=ssp_a[s];
        const double bs=ssp_b[s];

        LOOP
        fout(i,j,k) = as*(*ls)(i,j,k)
                    + bs*fin(i,j,k)
                    + bs*p->dt*a->L(i,j,k);
    }
}

void momentum_rk::levelset_finish(lexer *p, fdm *a, ghostcell *pgc, int s, bool picard, int iters)
{
    const bool final = (s==stages-1);
    field4 &fout = final ? *ls : (s==0 ? *frk1 : *frk2);

    // F 69: the change of the volume by the relaxation zones, the boundary values of phi and the level
    // set inside the solids is no loss of the transport: it goes into the target of the local volume correction
    // (with the mesh refinement on every grid, for cfd_amr::lvc_correct; a patch takes it before its
    // relaxation, lvc_pre_relax)
    if(final && p->F69>0 && !lvc_r0_set)
    lvc_before(p,fout);
    lvc_r0_set = false;

    // REEF3D_CFD_DEVICE_TIME=1: where the time of the level set finish goes (rank 0, per step)
    static double tlf[4] = {0.0,0.0,0.0,0.0};
    static long nlf = 0;
    const bool tm = cfd_device_clock::on();
    double t0 = tm ? cfd_device_clock::now() : 0.0;
    auto lap = [&](int q){if(tm){const double t=cfd_device_clock::now(); tlf[q]+=t-t0; t0=t;}};

    pflow->phi_relax(p,pgc,fout);
    lap(0);

    cfd_host_start4(p,pgc,fout,gcval_phi);
    lap(1);
    pflow->fsfoutflow(p,fout);      // B 77 2: the ghost cells at the outflow at the level there

    // the level set inside the solids of the direct forcing from the fluid around (X 48 2)
    lap(2);
    levelset_solid_extend(p,a,pgc,fout,gcval_phi);
    lap(3);

    if(tm && final)
    {
        ++nlf;

        if(p->mpirank==0 && p->P12>0 && p->count%p->P12==0)
        {
            const double n = double(nlf);

            cout<<"N 60 time level set finish: per step relaxation zones "<<tlf[0]/n<<" + ghost cells "<<tlf[1]/n
                <<" + outflow "<<tlf[2]/n<<" + level set inside the solids and bodies "<<tlf[3]/n<<" s"<<endl;

            for(int q=0; q<4; ++q)
            tlf[q] = 0.0;
            nlf = 0;
        }
    }

    if(final && p->F69>0)
    {
        levelset_h(p,fout,lvc_r1);
        // only where the level set itself was changed: on cells longer than high H depends on its slope as
        // well (interface_width), and next to a wall that changed with the ghost cells. Those cells and
        // 4 around them were left out, up to 70 % of the surface of a closed tank
        for(size_t q=0; q<lvc_r1.size(); ++q)
        if(fout.V[q]==lvc_p0[q])
        lvc_r1[q] = lvc_r0[q];
    }

    // F44 iterations in the final stage, one less in the others (default 3 / 2)
    p->reini_iter = final ? p->F44 : MAX(p->F44-1,1);
    if(iters>0)
    p->reini_iter = iters;
    cfd_step_clock::lap(cfd_step_clock::LSFINISH);
    preini->start(a,p,fout,pgc,pflow);
    cfd_step_clock::lap(cfd_step_clock::REINI);
    
    // F 69: the local volume correction, after the reinitialisation of the step
    if(final && lvc_own(p) && !lvc_h.empty())
    levelset_volume_local(p,a,pgc,fout);


    // volume correction once per time step (it also adds Qi*dt-Qo*dt to the target volume)
    if(final && picard)
    ppicard->correct_ls(p,a,pgc,fout);
}

// F 69: H(phi) of the cells of the grid (the fluid cells, 0 elsewhere)
void momentum_rk::levelset_h(lexer *p, field &f, std::vector<double> &h)
{
    h.assign(p->imax*p->jmax*p->kmax,0.0);
    for(int i=0; i<p->knox; ++i)
    for(int j=0; j<p->knoy; ++j)
    for(int k=0; k<p->knoz; ++k)
    h[cell_index(p,i,j,k)] = heaviside_cell(p,f,i,j,k);
}

// F 69 with the mesh refinement: H(phi) of the stage output before the relaxation of the patch
void momentum_rk::lvc_pre_relax(lexer *p, field &f)
{
    lvc_before(p,f);
    lvc_r0_set = true;
}

// F 69: the level set and H(phi) before the relaxation zones, the boundary values and the solids
void momentum_rk::lvc_before(lexer *p, field &f)
{
    levelset_h(p,f,lvc_r0);
    lvc_p0.assign(f.V,f.V+lvc_r0.size());
}

// F 69: the water volume of a level set (as fluid_update_fsf: the fluid cells, not those of the solids of the direct forcing)
double momentum_rk::levelset_volume(lexer *p, ghostcell *pgc, field &f)
{
    const int m = p->margin;
    double v = 0.0;
    for(int i=0; i<p->knox; ++i)
    for(int j=0; j<p->knoy; ++j)
    for(int k=0; k<p->knoz; ++k)
    if(p->flag4[cell_index(p,i,j,k)]>0 && p->flagsf4[cell_index(p,i,j,k)]>0)
    v += p->DXN[i+m]*p->DYN[j+m]*p->DZN[k+m]*heaviside_cell(p,f,i,j,k);
    return pgc->globalsum(v);
}

// F 69: the water volume of the step from a conservative transport of H(phi) of the start of the step
// (first-order upwind fluxes with the velocity of the transport, ls_vel; the faces to a non-fluid cell
// with the velocity there, 0 at a wall, the in- and outflow with the ghost values of phi), and the
// difference to the volume of the level set after the transport and the reinitialisation put back
// where the surface is curved: phi += lambda w h in the cells of the interface band, w = min(|kappa| h, 1).
// The level set loses its water at the tips of tongues, jets and breakers (|kappa| h >= 0.3: the defect
// against the conservative transport of the dam break, validation CFD AMR speed/32); a flat surface
// (w = 0) is not moved. lambda by three Newton steps on the volume; with |lambda| > 0.5 the step is not corrected
void momentum_rk::levelset_volume_local(lexer *p, fdm *a, ghostcell *pgc, field &f)
{
    std::vector<lvc_grid> G(1,lvc_grid{this,p,a,&f});

    if(lvc_b1!=nullptr)
    lvc_body(p,a,*lvc_b1);

    if(lvc_grids(G,[pgc](double v) { return pgc->globalsum(v); },lvc_rest))
    {
        pgc->start4(p,f,gcval_phi);

        // on cells longer than high the width of the interface moves with the level set: what is missing now
        // goes into the next step
        double V = 0.0, dV = 0.0;
        lvc_volume(p,f,0.0,V,dV);
        lvc_rest -= pgc->globalsum(V);
    }

    if(lvc_b1!=nullptr)
    std::copy(lvc_b1->V,lvc_b1->V+size_t(p->imax)*p->jmax*p->kmax,lvc_b0->V);
}

// F 69 over the grids G (the grid of this rank, or the patches of a level of the mesh refinement with G 7 1,
// cfd_amr::lvc_level), sum: the sum over the ranks. rest: the water the last correction left, taken into the
// target; out: the target, 0 without a correction. true: the level set was changed
bool momentum_rk::lvc_grids(std::vector<lvc_grid> &G, const std::function<double(double)> &sum, double &rest)
{
    double Vt = 0.0, Vn = 0.0, Vr = 0.0, V0 = 0.0, dV = 0.0;
    for(lvc_grid &g : G)
    g.m->lvc_loss(g.p,g.a,*g.f,Vt,Vn,Vr);

    // floating bodies: a step without a correction keeps what is missing for the next one. The volume of the hull on the
    // grid changes by a little in both directions as it moves; with the larger of these steps dropped one side was left.
    // Only where no cell is left out (a closed tank): the balance is exact there
    double nex = 0.0;
    bool body = false;
    for(lvc_grid &g : G)
    {
        body = body || g.m->lvc_b1!=nullptr;
        for(char c : g.m->lvc_ex)
        nex += c;
    }
    const bool keep = body && sum(nex)<0.5;

    // no tip, no loss there: a calm surface, waves
    double tips = 0.0;
    for(lvc_grid &g : G)
    tips += g.m->lvc_tips ? 1.0 : 0.0;
    if(!(sum(tips)>0.0))
    {
        rest = keep ? sum(Vt) - sum(Vn) + sum(Vr) + rest : 0.0;
        return false;
    }

    // the volume the step lost (over the cells away from the open boundaries), the change of the
    // relaxation, the boundary values and the solids not counted
    const double dVr = sum(Vr);
    const double dVl = sum(Vt) - sum(Vn) + dVr;

    // lambda: the volume of phi + lambda w h (all fluid cells) equal to its volume now plus the loss, and what
    // the last correction left (rest)
    for(lvc_grid &g : G)
    g.m->lvc_volume(g.p,*g.f,0.0,V0,dV);
    const double Vnow = sum(V0);
    const double Vt0 = Vnow + dVl + rest;
    rest = 0.0;

    double lam = 0.0;
    for(int it=0; it<3; ++it)
    {
        double Vl = 0.0;
        dV = 0.0;
        for(lvc_grid &g : G)
        g.m->lvc_volume(g.p,*g.f,lam,Vl,dV);
        Vl = sum(Vl);
        dV = sum(dV);
        if(dV<=1.0e-30)
        {
        rest = keep ? Vt0-Vnow : 0.0;
        return false;
        }
        lam += (Vt0-Vl)/dV;
    }

    // a lambda beyond 0.5: the loss cannot be put back where the surface is curved (a flat surface, waves:
    // the defect is that of the upwind transport against the level set at the edge of the cells left out,
    // not a loss at a tip); no correction in this step.  With floating bodies 0.5 is done and the rest in the next
    // steps: left out, it added up, and no step was corrected any more (a box in a collapsing column: -13 % in 1 s)
    if(!(fabs(lam)<=0.5))
    {
        if(!keep)
        {
        rest = 0.0;
        return false;
        }
        lam = lam>0.0 ? 0.5 : -0.5;
    }

    for(lvc_grid &g : G)
    for(int i=0; i<g.p->knox; ++i)
    for(int j=0; j<g.p->knoy; ++j)
    for(int k=0; k<g.p->knoz; ++k)
    (*g.f)(i,j,k) += lam*g.m->lvc_w[cell_index(g.p,i,j,k)];

    rest = Vt0;
    return true;
}

// F 69: the volume of the conservative transport of H(phi) of the start of the step (Vt), that of the level set now
// (Vn), its change by the relaxation zones and the boundary values (Vr) over the cells of this grid that are not
// left out, added to the arguments; the weights lvc_w
void momentum_rk::lvc_loss(lexer *p, fdm *a, field &f, double &Vt, double &Vn, double &Vr)
{
    const int m = p->margin;
    const bool y = p->j_dir==1;
    field &U = ls_vel(a,0), &V = ls_vel(a,1), &W = ls_vel(a,2);
    // the fluid: not a solid of the direct forcing either (flagsf4, as the volume of fluid_update_fsf); the
    // faces to such a cell closed (the level set there is extended from the fluid, not transported)
    auto fluid = [&](int i, int j, int k) { const int q = cell_index(p,i,j,k); return p->flag4[q]>0 && p->flagsf4[q]>0; };
    auto Hn = [&](int i, int j, int k) { return lvc_h[cell_index(p,i,j,k)]; };

    // the cells next to an open boundary (a face to a cell outside the domain with a velocity: in- and
    // outflow) and those the relaxation zones or the boundary values changed, and 4 cells
    // around them, are left out of the defect and of the correction: the level set there follows the
    // boundary values of the ghost cells (an outflow level drawn down, an inflow level) or the zones,
    // which a conservative transport does not see
    const int n = p->imax*p->jmax*p->kmax;
    std::vector<char> &ex = lvc_ex;
    ex.assign(n,0);
    for(int i=0; i<p->knox; ++i)
    for(int j=0; j<p->knoy; ++j)
    for(int k=0; k<p->knoz; ++k)
    {
        // (across a periodic side: the cells of the other side)
        auto out = [&](int ii, int jj, int kk) { return p->flag4[cell_index(p,ii,jj,kk)]<0 && !pic_gfm_fluid(p,ii,jj,kk); };
        if((out(i-1,j,k) && fabs(U(i-1,j,k))>0.0) || (out(i+1,j,k) && fabs(U(i,j,k))>0.0)
        || (out(i,j,k-1) && fabs(W(i,j,k-1))>0.0) || (out(i,j,k+1) && fabs(W(i,j,k))>0.0)
        || (y && ((out(i,j-1,k) && fabs(V(i,j-1,k))>0.0) || (out(i,j+1,k) && fabs(V(i,j,k))>0.0))))
        ex[cell_index(p,i,j,k)] = 1;

        // the cells of the fluid whose level set the relaxation zones or the boundary values changed in this
        // step: the zones generate and absorb the waves there. Not those in the solids of the direct forcing,
        // whose level set is extended from the fluid in every step: the faces to them are closed below, and
        // with 4 cells around a wall left out its water was not kept (a box in a tank: -4 %)
        const int q = cell_index(p,i,j,k);
        // nor those in or at the hull of a floating body: the balance counts the water outside of it
        if(fluid(i,j,k) && !lvc_r0.empty() && !lvc_r1.empty() && fabs(lvc_r1[q]-lvc_r0[q])>1.0e-12 && lvc_open(lvc_b1,q)>=1.0)
        ex[q] = 1;
    }
    const bool none = std::find(ex.begin(),ex.end(),char(1))==ex.end();
    for(int it=0; it<4 && !none; ++it)
    {
        std::vector<char> e2 = ex;
        for(int i=0; i<p->knox; ++i)
        for(int j=0; j<p->knoy; ++j)
        for(int k=0; k<p->knoz; ++k)
        {
            const int q = cell_index(p,i,j,k);
            if(ex[q])
            continue;
            bool nb = (i>0 && ex[cell_index(p,i-1,j,k)]) || (i<p->knox-1 && ex[cell_index(p,i+1,j,k)])
                   || (k>0 && ex[cell_index(p,i,j,k-1)]) || (k<p->knoz-1 && ex[cell_index(p,i,j,k+1)]);
            if(y)
            nb = nb || (j>0 && ex[cell_index(p,i,j-1,k)]) || (j<p->knoy-1 && ex[cell_index(p,i,j+1,k)]);
            if(nb)
            e2[q] = 1;
        }
        ex.swap(e2);
    }

    // the target: the conservative transport of H(phi(n)), and the volume of the level set now, over the
    // fluid cells away from the open boundaries
    for(int i=0; i<p->knox; ++i)
    for(int j=0; j<p->knoy; ++j)
    for(int k=0; k<p->knoz; ++k)
    {
        if(ex[cell_index(p,i,j,k)] || lvc_covered(cell_index(p,i,j,k)))
        continue;
        if(!fluid(i,j,k))
        {
            // the water of a cell that a hull has taken out of the fluid since the last correction: it was left out
            // of the balance and lost, a box in a collapsing column 17 % of the water in 1 s
            if(lvc_b0!=nullptr)
            Vt += p->DXN[i+m]*p->DYN[j+m]*p->DZN[k+m]*Hn(i,j,k)*lvc_b0->V[cell_index(p,i,j,k)];
            continue;
        }
        // (a face to a cell of a solid of the direct forcing closed; to a cell outside the domain, the in-
        // and outflow, with its ghost value)
        auto up = [&](double u, double hl, double hr, bool open) { return open ? u*(u>0.0 ? hl : hr) : 0.0; };
        auto op = [&](int ii, int jj, int kk)
        {
            if(ii<0 || ii>=p->knox || jj<0 || jj>=p->knoy || kk<0 || kk>=p->knoz)
            return true;
            return p->flagsf4[cell_index(p,ii,jj,kk)]>0;
        };
        double div = (up(U(i,j,k),Hn(i,j,k),Hn(i+1,j,k),op(i+1,j,k)) - up(U(i-1,j,k),Hn(i-1,j,k),Hn(i,j,k),op(i-1,j,k)))/p->DXN[i+m]
                   + (up(W(i,j,k),Hn(i,j,k),Hn(i,j,k+1),op(i,j,k+1)) - up(W(i,j,k-1),Hn(i,j,k-1),Hn(i,j,k),op(i,j,k-1)))/p->DZN[k+m];
        if(y)
        div += (up(V(i,j,k),Hn(i,j,k),Hn(i,j+1,k),op(i,j+1,k)) - up(V(i,j-1,k),Hn(i,j-1,k),Hn(i,j,k),op(i,j-1,k)))/p->DYN[j+m];
        const int q = cell_index(p,i,j,k);
        Vt += p->DXN[i+m]*p->DYN[j+m]*p->DZN[k+m]*(Hn(i,j,k)*lvc_open(lvc_b0,q) - p->dt*div);
        Vn += p->DXN[i+m]*p->DYN[j+m]*p->DZN[k+m]*heaviside_cell(p,f,i,j,k)*lvc_open(lvc_b1,q);
        // the change by the relaxation zones, the boundary values and the solids
        if(!lvc_r0.empty() && !lvc_r1.empty() && lvc_open(lvc_b1,q)>=1.0)
        Vr += p->DXN[i+m]*p->DYN[j+m]*p->DZN[k+m]*(lvc_r1[cell_index(p,i,j,k)] - lvc_r0[cell_index(p,i,j,k)]);
    }

    // the weights: |kappa| h in the interface band
    std::vector<double> &wh = lvc_w;
    wh.assign(n,0.0);
    lvc_tips = false;
    for(int i=0; i<p->knox; ++i)
    for(int j=0; j<p->knoy; ++j)
    for(int k=0; k<p->knoz; ++k)
    {
        if(!fluid(i,j,k) || ex[cell_index(p,i,j,k)] || lvc_covered(cell_index(p,i,j,k)) || lvc_open(lvc_b1,cell_index(p,i,j,k))<1.0)
        continue;
        // not at a hull: the surface bends there without a tip (cfd_amr::lvc_body_end)
        if(lvc_b1!=nullptr && a->fb(i,j,k)<3.0*MAX(p->DXN[i+m],p->DZN[k+m]))
        continue;
        if(fabs(f(i,j,k)) > interface_band_widest(p,i,j,k))
        continue;
        const double eps = interface_width(p,f,i,j,k);
        if(fabs(f(i,j,k))>=eps)
        continue;
        const double dx = p->DXN[i+m], dz = p->DZN[k+m], dy = p->DYN[j+m];
        const double fx = (f(i+1,j,k)-f(i-1,j,k))/(2.0*dx), fz = (f(i,j,k+1)-f(i,j,k-1))/(2.0*dz);
        const double fxx = (f(i+1,j,k)-2.0*f(i,j,k)+f(i-1,j,k))/(dx*dx), fzz = (f(i,j,k+1)-2.0*f(i,j,k)+f(i,j,k-1))/(dz*dz);
        const double fxz = (f(i+1,j,k+1)-f(i+1,j,k-1)-f(i-1,j,k+1)+f(i-1,j,k-1))/(4.0*dx*dz);
        double fy = 0.0, fyy = 0.0, fxy = 0.0, fyz = 0.0;
        if(y)
        {
            fy = (f(i,j+1,k)-f(i,j-1,k))/(2.0*dy);
            fyy = (f(i,j+1,k)-2.0*f(i,j,k)+f(i,j-1,k))/(dy*dy);
            fxy = (f(i+1,j+1,k)-f(i+1,j-1,k)-f(i-1,j+1,k)+f(i-1,j-1,k))/(4.0*dx*dy);
            fyz = (f(i,j+1,k+1)-f(i,j+1,k-1)-f(i,j-1,k+1)+f(i,j-1,k-1))/(4.0*dy*dz);
        }
        const double g2 = fx*fx + fy*fy + fz*fz;
        if(g2<1.0e-12)
        continue;
        // the mean curvature (sum of the principal curvatures) of the level sets of phi
        const double num = fxx*(fy*fy+fz*fz) + fyy*(fx*fx+fz*fz) + fzz*(fx*fx+fy*fy) - 2.0*(fx*fy*fxy + fx*fz*fxz + fy*fz*fyz);
        const double h = y ? cbrt(dx*dy*dz) : sqrt(dx*dz);
        const double kap = fabs(num)/pow(g2,1.5);
        wh[cell_index(p,i,j,k)] = MIN(kap*h,1.0)*h;
        lvc_tips = lvc_tips || lvc_tip(kap*h);
    }
}

// F 69: the water volume of phi + lam lvc_w (all fluid cells of this grid) and its derivative, added to Vl, dV
void momentum_rk::lvc_volume(lexer *p, field &f, double lam, double &Vl, double &dV)
{
    const int m = p->margin;
    for(int i=0; i<p->knox; ++i)
    for(int j=0; j<p->knoy; ++j)
    for(int k=0; k<p->knoz; ++k)
    {
        const int q = cell_index(p,i,j,k);
        if(p->flag4[q]<=0 || p->flagsf4[q]<=0 || lvc_covered(q))
        continue;
        const double vol = p->DXN[i+m]*p->DYN[j+m]*p->DZN[k+m]*lvc_open(lvc_b1,q);
        const double w = lvc_w[q];
        const double ph = f(i,j,k) + lam*w;
        // beyond the widest band the step is 0 or 1 (heaviside_cell)
        if(fabs(ph) > interface_band_widest(p,i,j,k))
        {
            if(ph>0.0)
            Vl += vol;
            continue;
        }
        const double eps = interface_width(p,f,i,j,k);
        Vl += vol*heaviside(ph,eps);
        if(w>0.0)
        dV += vol*w*heaviside_delta(ph,eps);
    }
}

// REEF3D_CFD_DEVICE_TIME=1: where the time of the momentum of a step goes (rank 0, at the steps of P 12)
namespace
{
    enum {MT_SRC, MT_PGRAD, MT_RHS, MT_CONV, MT_UPD, MT_DRAG, MT_DIFF, MT_N};
    double momt[MT_N] = {};
    long momn = 0;
    double momt0 = 0.0;

    inline void mom_lap(int k)
    {
        if(!cfd_device_clock::on())
        return;

        const double t = cfd_device_clock::now();
        momt[k] += t-momt0;
        momt0 = t;
    }
}

void momentum_rk::component_ssp(lexer *p, fdm *a, ghostcell *pgc, vrans *pvrans, int c, int s)
{
	starttime=pgc->timer();
    if(cfd_device_clock::on())
    momt0 = cfd_device_clock::now();

    field &un  = comp(a,a->u,a->v,a->w,c);     // u(n)
    field &uin = vel(a,c,s);                    // u(s)
    field &out = velout(a,c,s);                 // u(s+1)
    field &U = vel(a,0,s);
    field &V = vel(a,1,s);
    field &W = vel(a,2,s);
    field &F = FGH(a,c);

    const double as=ssp_a[s];
    const double bs=ssp_b[s];

    // F 41: the air further than AIR_CELLS from the water is left out, its faces keep u(s) (air_skip.h)
    const unsigned char *const air = (psingle!=nullptr && !conservative && p->N60==0) ? psingle->air_faces(p,a,c,AIR_CELLS) : nullptr;
    const air_skip_scope as_(air);

    // N 60: the convection stays on the device and the predictor is made there, into the first
    // iterate of the diffusion (idiff2_FS_device::predict); the host does nothing of it
    godunov_device *gd = (!conservative && devpred_ok(p,pvrans,s)) ? dynamic_cast<godunov_device*>(pconvec) : nullptr;
    idiff2_FS_device *dd = (gd!=nullptr) ? dynamic_cast<idiff2_FS_device*>(pdiff) : nullptr;

    if(dd==nullptr)
    gd = nullptr;

    // the pressure gradient in that predictor too: the pressure and the face densities go out, and
    // sources() leaves the gradient out of F (the face densities of the level set sources() takes)
    pgskip = false;

    if(gd!=nullptr)
    {
        const bool pold = (pgold && phiold_valid>0.5);
        const double *rx=nullptr, *ry=nullptr, *rz=nullptr;

        // the density of the faces from the level set in the kernel: no arrays of the host
        // (REEF3D_CFD_DEVICE_PGRAD_LS=0: the arrays)
        static const bool pgls = [](){const char *e=getenv("REEF3D_CFD_DEVICE_PGRAD_LS"); return !(e!=nullptr && e[0]=='0');}();

        if(pgls && ppress->pgrad_level_set(p))
        pgskip = dd->pgrad_send(p,a,pgc,c,a->press.V,nullptr,nullptr,nullptr,pold ? frk1->V : a->phi.V);

        else
        {
        if(pold) std::swap(a->phi.V,frk1->V);
        const bool have = ppress->pgrad_arrays(p,a,rx,ry,rz);
        if(pold) std::swap(a->phi.V,frk1->V);

        pgskip = have && dd->pgrad_send(p,a,pgc,c,a->press.V,rx,ry,rz);
        }
    }

    const bool pgdevice = pgskip;
    const bool dkept = (dd!=nullptr && dd->explicit_held(c));
    mom_lap(MT_PGRAD);

    // velocities held on the device, and nothing but the wall law among the sources: the kernel of the predictor
    // has it from a list of the faces, F and rhsvec of the host stay empty
    const bool fdev = pgdevice && sources_device(p,a,c,dd);

    if(!fdev)
	sources(p,a,pgc,pvrans,c,uin,U,V,W);
    pgskip = false;
    mom_lap(MT_SRC);

    // gravity and W 29 in the predictor kernel too, where rhs() finds no other source: no loop over
    // the cells for them (REEF3D_CFD_DEVICE_GRAVITY=0: the loop)
    static const bool gker = [](){const char *e=getenv("REEF3D_CFD_DEVICE_GRAVITY"); return !(e!=nullptr && e[0]=='0');}();
    gdev = (gd!=nullptr && gker);
    gleft = false;
    fempty = fdev;
	rhs(p,a,c);
    fempty = false;
    gdev = false;
    const bool gkernel = gleft;
    const double gconst = (c==0) ? a->gi + p->W29_x : ((c==1) ? a->gj + p->W29_y : a->gk + p->W29_z);

    if(gkernel)
    dd->gravity(c,gconst);
    mom_lap(MT_RHS);

	// combine the explicit terms first, then solve the implicit diffusion with the stage weight
    bool devpred = false;

    if(!conservative)
    {
        convection_div(p,a,c,uin,U,V,W);

        // the sweeps of the diffusion read the velocities the convection holds on the device
        if(c==0)
        if(idiff2_FS_device *dp = dynamic_cast<idiff2_FS_device*>(pdiff))
        dp->partner(dynamic_cast<godunov_device*>(pconvec));

        // F and D of the predictor go out before the kernels of the convection are launched: the
        // convection kept on the device adds nothing to F, and sending waits for the queue
        if(gd!=nullptr)
        {
        dd->predict_send(p,a,pgc,c,fdev ? nullptr : &F,(imex && imex_use[s]) ? &DC(c) : nullptr,out);
        gd->keep_result(true);
        }

        if(columns && c<2)
        {
        lost[c].assign(size_t(p->imax)*p->jmax*p->kmax,0.0);
        pconvec->lost_to(lost[c].data());
        }

        convection_start(p,a,c,uin,U,V,W);

        if(columns)
        pconvec->lost_to(nullptr);

        if(gd!=nullptr)
        gd->keep_result(false);

        mom_lap(MT_CONV);

        if(gd!=nullptr)
        {
            devpred = dd->predict(p,a,pgc,c,gd,F,(imex && imex_use[s]) ? &DC(c) : nullptr,p->dt,fdev);

            if(!devpred)
            {
                // the predictor of the host: with the wall law and the gradient the device was to make
                if(fdev)
                {
                pgskip = true;
                sources(p,a,pgc,pvrans,c,uin,U,V,W);
                pgskip = false;
                }

                if(pgdevice)
                {
                    const bool pold = (pgold && phiold_valid>0.5);

                    if(pold) std::swap(a->phi.V,frk1->V);
                    if(c==0) ppress->upgrad(p,a,a->eta,a->eta_n);
                    if(c==1) ppress->vpgrad(p,a,a->eta,a->eta_n);
                    if(c==2) ppress->wpgrad(p,a,a->eta,a->eta_n);
                    if(pold) std::swap(a->phi.V,frk1->V);
                }

                // and with gravity and W 29, which the kernel was to add
                if(gkernel)
                {
                MOMRK_LOOP(c, F(i,j,k) += gconst; )
                }

                gd->fetch(p,a,c+1);
            }
        }

        if(!devpred)
        {
            const cfd_rows R(p,c);
            const porosity_row cpor(p);
            const long st = c==0 ? R.si : (c==1 ? R.sj : 1);
            const double dt = p->dt, bdt = bs*p->dt;

            R.columns([&](int, int, long q)
            {
                const int *__restrict const fl = R.flag+q;
                const double *const por = a->porosity.V+q, *const x0 = un.V+q, *const x1 = uin.V+q, *const f = F.V+q;
                double *const x = out.V+q;

                if(s==0)
                #pragma omp simd
                for(int kk=0; kk<R.nk; ++kk)
                {
                const double v = x0[kk] + dt*cpor(0.5*(por[kk+st]+por[kk]))*f[kk];
                x[kk] = fl[kk]>0 ? v : x[kk];
                }

                else
                #pragma omp simd
                for(int kk=0; kk<R.nk; ++kk)
                {
                const double v = as*x0[kk] + bs*x1[kk] + bdt*cpor(0.5*(por[kk+st]+por[kk]))*f[kk];
                x[kk] = fl[kk]>0 ? v : x[kk];
                }
            });
        }

        // PIC (F 81 1, 2): u(n) has the convection of the whole step already, from the particles (pic.h)
        if(s>0 && ppic!=nullptr && ppic->flip())
        ppic->stage_convection(p,c,bs-as,out);
    }

    // conservative form: the convection is already in the reconstructed velocity ur
    if(conservative)
    {
        field &urc = UR(c);

        if(s==0)
        {
        MOMRK_LOOP(c, out(i,j,k) = urc(i,j,k) + p->dt*cpor*F(i,j,k); )
        }

        if(s>0)
        {
        MOMRK_LOOP(c, out(i,j,k) = urc(i,j,k) + bs*p->dt*cpor*F(i,j,k); )
        }
    }

    mom_lap(MT_UPD);

    // VRANS resistance, point-implicit with the stage weight (B 268 1)
    pvrans->implicit_drag(p,a,c,bs,out,U,V,W);
    if(pwall!=nullptr)
    pwall->implicit(p,a,c,bs,out,U,V,W);

    if(!fdev || !devpred)
    cfd_rows(p,c).set(F.V,0.0);
    mom_lap(MT_DRAG);

    // with the predictor of the device, D is in it: cleared only
    // (held on the device since the end of the step before: it is 0 on the host already)
    if(devpred && imex && imex_use[s] && !dkept)
    {
    double *D = DC(c).V;
    const cfd_rows R(p,3);

    R.columns_par([&](int, int, long q){std::fill(D+q,D+q+R.nk,0.0);});
    }

    if(!devpred)
    imex_pre(p,a,c,s,out);

    if(air!=nullptr)
    {
    MOMRK_LOOP(c, if(air[IJK]) out(i,j,k) = uin(i,j,k); )
    }

    diffusion_start(p,a,pgc,c,out,U,V,W,imex ? imex_g[s] : bs);

	// explicit diffusion (D 20 1) adds to F; zero for the implicit schemes: nothing to add to a solution
    // the diffusion holds on the device, whose field on the host is not current either
    idiff2_FS_device *hd = dynamic_cast<idiff2_FS_device*>(pdiff);
    const bool onhold = (hd!=nullptr && hd->holds(c,out.V));

    if(!onhold)
    {
        const cfd_rows R(p,c);
        const porosity_row cpor(p);
        const long st = c==0 ? R.si : (c==1 ? R.sj : 1);
        const double bdt = s==0 ? p->dt : bs*p->dt;

        R.columns([&](int, int, long q)
        {
            const int *__restrict const fl = R.flag+q;
            const double *__restrict const por = a->porosity.V+q, *__restrict const f = F.V+q;
            double *__restrict const x = out.V+q;

            #pragma omp simd
            for(int kk=0; kk<R.nk; ++kk)
            {
            const double v = x[kk] + bdt*cpor(0.5*(por[kk+st]+por[kk]))*f[kk];
            x[kk] = fl[kk]>0 ? v : x[kk];
            }
        });
    }

    mom_lap(MT_DIFF);

    if(cfd_device_clock::on() && c==2 && s==stages-1)
    {
        ++momn;

        if(p->mpirank==0 && p->P12>0 && p->count%p->P12==0)
        {
            cout<<"N 60 time momentum: per step sources "<<momt[MT_SRC]/double(momn)<<" + pressure gradient "<<momt[MT_PGRAD]/double(momn)
                <<" + gravity and rhs "<<momt[MT_RHS]/double(momn)<<" + convection "<<momt[MT_CONV]/double(momn)
                <<" + update "<<momt[MT_UPD]/double(momn)<<" + drag and wall "<<momt[MT_DRAG]/double(momn)
                <<" + diffusion "<<momt[MT_DIFF]/double(momn)<<" s"<<endl;

            for(int q=0; q<MT_N; ++q)
            momt[q] = 0.0;
            momn = 0;
        }
    }

    double &t = (c==0) ? p->utime : ((c==1) ? p->vtime : p->wtime);

    if(s==0)
    t = pgc->timer()-starttime;

    if(s>0)
    t += pgc->timer()-starttime;
}

// conservative form: advance u, rho u and the face density rho with the convection of the stage,
// then reconstruct the velocity ur = rho u / rho (limited in the interface region)
void momentum_rk::convection_conservative(lexer *p, fdm *a, ghostcell *pgc, int s)
{
    field &U = vel(a,0,s);
    field &V = vel(a,1,s);
    field &W = vel(a,2,s);

    const double as=ssp_a[s];
    const double bs=ssp_b[s];
    const int so = (s==stages-1) ? 0 : s+1;     // index of the stage output in M, RO

    if(s==0)
    {
    pgc->start1(p,a->u,gcval_u);
	pgc->start2(p,a->v,gcval_v);
	pgc->start3(p,a->w,gcval_w);
    }

    // u: convected velocity, into the stage output
    for(int c=0; c<3; ++c)
    convection_start(p,a,c,vel(a,c,s),U,V,W);

    for(int c=0; c<3; ++c)
    {
    field &un  = comp(a,a->u,a->v,a->w,c);
    field &uin = vel(a,c,s);
    field &out = velout(a,c,s);
    field &F = FGH(a,c);

        if(s==0)
        {
        MOMRK_LOOP(c, out(i,j,k) = un(i,j,k) + p->dt*cpor*F(i,j,k); )
        }

        if(s>0)
        {
        MOMRK_LOOP(c, out(i,j,k) = as*un(i,j,k) + bs*uin(i,j,k) + bs*p->dt*cpor*F(i,j,k); )
        }
    }

    clear_FGH(p,a);

    // rho u
    for(int c=0; c<3; ++c)
    {
    field &Ms = M(c,s);
    field &ros = RO(c,s);
    field &uin = vel(a,c,s);

    MOMRK_LOOP(c, Ms(i,j,k) = ros(i,j,k)*uin(i,j,k); )
    }

    pgc->start1(p,M(0,s),gcval_u);
	pgc->start2(p,M(1,s),gcval_v);
	pgc->start3(p,M(2,s),gcval_w);

    for(int c=0; c<3; ++c)
    convection_start(p,a,c,M(c,s),U,V,W);

    for(int c=0; c<3; ++c)
    {
    field &Mn = M(c,0);
    field &Ms = M(c,s);
    field &Mo = M(c,so);
    field &F = FGH(a,c);

        if(s==0)
        {
        MOMRK_LOOP(c, Mo(i,j,k) = Mn(i,j,k) + p->dt*cpor*F(i,j,k); )
        }

        if(s>0)
        {
        MOMRK_LOOP(c, Mo(i,j,k) = as*Mn(i,j,k) + bs*Ms(i,j,k) + bs*p->dt*cpor*F(i,j,k); )
        }
    }

    clear_FGH(p,a);

    // rho
    pgc->start1(p,RO(0,s),gcval_u);
    pgc->start2(p,RO(1,s),gcval_v);
    pgc->start3(p,RO(2,s),gcval_w);

    for(int c=0; c<3; ++c)
    convection_start(p,a,c,RO(c,s),U,V,W);

    for(int c=0; c<3; ++c)
    {
    field &ron = RO(c,0);
    field &ros = RO(c,s);
    field &roo = RO(c,so);
    field &F = FGH(a,c);

        if(s==0)
        {
        MOMRK_LOOP(c, roo(i,j,k) = ron(i,j,k) + p->dt*cpor*F(i,j,k); )
        }

        if(s>0)
        {
        MOMRK_LOOP(c, roo(i,j,k) = as*ron(i,j,k) + bs*ros(i,j,k) + bs*p->dt*cpor*F(i,j,k); )
        }
    }

    clear_FGH(p,a);

    // reconstruct u
    for(int c=0; c<3; ++c)
    {
    field &urc = UR(c);
    field &out = velout(a,c,s);
    field &Mo = M(c,so);
    field &roo = RO(c,so);
    field &ros = RO(c,s);

    MOMRK_LOOP(c, urc(i,j,k) = vel_limiter(p,a,out,Mo,roo,ros); )
    }

    pgc->start1(p,*ur,gcval_u);
	pgc->start2(p,*vr,gcval_v);
	pgc->start3(p,*wr,gcval_w);
}

// ---------------------------------------------------------------------------------------------
// low-storage Runge-Kutta
// ---------------------------------------------------------------------------------------------

void momentum_rk::step_lowstorage(lexer *p, fdm *a, ghostcell *pgc, vrans *pvrans, sixdof *p6dof)
{
    pflow->discharge(p,a,pgc);
    pflow->inflow(p,a,pgc,a->u,a->v,a->w);

    // reference volume of the level set at the start of the step (F 46)
    if(levelset)
    ppicard->volcalc(p,a,pgc,a->phi);

    for(int s=0; s<3; ++s)
    {
        const bool final = (s==2);
        const double al2 = 2.0*ls_alpha[s];

        pflow->rkinflow(p,a,pgc,urk1,vrk1,wrk1);

        if(levelset)
        levelset_lowstorage(p,a,pgc,s);

        for(int c=0; c<3; ++c)
        component_lowstorage(p,a,pgc,pvrans,c,s);

        momentum_forcing_start(a, p, pgc, p6dof, pfsi,
                               urk1, vrk1, wrk1, fx, fy, fz, s, al2, final);

        ULOOP
        {
        a->u(i,j,k) = urk1(i,j,k);

        if(p->count<10)
        a->maxF = MAX(fabs(al2*CPOR1*fx(i,j,k)), a->maxF);

        p->sfmax = MAX(fabs(al2*CPOR1*fx(i,j,k)), p->sfmax);
        }

        VLOOP
        {
        a->v(i,j,k) = vrk1(i,j,k);

        if(p->count<10)
        a->maxG = MAX(fabs(al2*CPOR2*fy(i,j,k)), a->maxG);

        p->sfmax = MAX(fabs(al2*CPOR2*fy(i,j,k)), p->sfmax);
        }

        WLOOP
        {
        a->w(i,j,k) = wrk1(i,j,k);

        if(p->count<10)
        a->maxH = MAX(fabs(al2*CPOR3*fz(i,j,k)), a->maxH);

        p->sfmax = MAX(fabs(al2*CPOR3*fz(i,j,k)), p->sfmax);
        }

        projection(p,a,pgc,a->u,a->v,a->w,al2);

        imex_accumulate(p,a,pgc,s,a->u,a->v,a->w);
    }
}

void momentum_rk::levelset_lowstorage(lexer *p, fdm *a, ghostcell *pgc, int s)
{
    field4 &Cf = *frk1;     // convection of the previous stage

    // the convection adds to L, and the reinitialisation leaves its last right-hand side in L
    LOOP
    a->L(i,j,k)=0.0;

    pfsfdisc->start(p,a,a->phi,4,a->u,a->v,a->w);

    LOOP
    a->phi(i,j,k) += ls_gamma[s]*p->dt*a->L(i,j,k) + ls_zeta[s]*p->dt*Cf(i,j,k);

    LOOP
    Cf(i,j,k)=a->L(i,j,k);

    pflow->phi_relax(p,pgc,a->phi);

    pgc->start4(p,a->phi,gcval_phi);

    // the level set inside the solids of the direct forcing from the fluid around (X 48 2)
    levelset_solid_extend(p,a,pgc,a->phi,gcval_phi);

    // F44 iterations in the final stage, one less in the others (default 3 / 2)
    p->reini_iter = (s==2) ? p->F44 : MAX(p->F44-1,1);
    preini->start(a,p,a->phi,pgc,pflow);
    
    // volume correction once per time step (it also adds Qi*dt-Qo*dt to the target volume)
    if(s==2)
    ppicard->correct_ls(p,a,pgc,a->phi);

    pupdate->start(p,a,pgc,a->u,a->v,a->w);
}

void momentum_rk::component_lowstorage(lexer *p, fdm *a, ghostcell *pgc, vrans *pvrans, int c, int s)
{
    starttime=pgc->timer();

    field &un = comp(a,a->u,a->v,a->w,c);      // u(s)
    field &uk = comp(a,urk1,vrk1,wrk1,c);       // u(s+1)
    field &C  = comp(a,urk2,vrk2,wrk2,c);       // convection of the previous stage
    field &F  = FGH(a,c);

    const double al2 = 2.0*ls_alpha[s];
    const double gs = ls_gamma[s];
    const double zs = ls_zeta[s];

    sources(p,a,pgc,pvrans,c,un,a->u,a->v,a->w);
    rhs(p,a,c);

    // combine the explicit terms first (sources, pressure, convection), then solve the implicit diffusion
    MOMRK_LOOP(c, uk(i,j,k) = un(i,j,k) + al2*p->dt*cpor*F(i,j,k); )

    MOMRK_LOOP(c, F(i,j,k) = 0.0; )

    convection_start(p,a,c,un,a->u,a->v,a->w);
    convection_div(p,a,c,un,a->u,a->v,a->w);

    MOMRK_LOOP(c, uk(i,j,k) += gs*p->dt*cpor*F(i,j,k) + zs*p->dt*cpor*C(i,j,k); )

    // VRANS resistance, point-implicit with the source weight 2 alpha_s (B 268 1)
    pvrans->implicit_drag(p,a,c,al2,uk,a->u,a->v,a->w);
    if(pwall!=nullptr)
    pwall->implicit(p,a,c,al2,uk,a->u,a->v,a->w);

    MOMRK_LOOP(c, C(i,j,k) = F(i,j,k); )

    MOMRK_LOOP(c, F(i,j,k) = 0.0; )

    imex_pre(p,a,c,s,uk);
    diffusion_start(p,a,pgc,c,uk,a->u,a->v,a->w,imex ? imex_g[s] : al2);

    // explicit diffusion (D 20 1) adds to F; zero for the implicit schemes
    MOMRK_LOOP(c, uk(i,j,k) += al2*p->dt*cpor*F(i,j,k); )

    double &t = (c==0) ? p->utime : ((c==1) ? p->vtime : p->wtime);

    if(s==0)
    t = pgc->timer()-starttime;

    if(s>0)
    t += pgc->timer()-starttime;
}

// ---------------------------------------------------------------------------------------------
// common parts of a stage
// ---------------------------------------------------------------------------------------------

// ust: the velocity component c of the stage, U, V, W: the three of them, used by the explicit wall shear
void momentum_rk::sources(lexer *p, fdm *a, ghostcell *pgc, vrans *pvrans, int c, field &ust, field &U, field &V, field &W)
{
    // N 67 1 (N 40 5): the pressure gradient of p(n) over the face density of the level set before its
    // last transport (frk1), the one the projection of p(n) divided by. With the current level set the
    // faces the interface crossed in the last step take p(n), balanced over the density of the other
    // fluid, over their new density: (1/rho_new - 1/rho_old) grad p(n) is not a gradient, the projection
    // does not remove it, and it grows with the distance the interface moves in a step (N 47). Without
    // it (the first step, a new patch of the mesh refinement) the current level set.
    if(a->ice!=nullptr)
    a->ice->source(p,a,c);

    const bool pold = (pgold && phiold_valid>0.5);
    auto pswap = [&](){ if(pold) std::swap(a->phi.V,frk1->V); };

    if(c==0)
    {
	pturb->isource(p,a);
	pflow->isource(p,a,pgc,pvrans);
	bcmom_start(a,p,pgc,pturb,ust,U,V,W,gcval_u);
	mom_lap(MT_SRC);
	if(!pgskip)
	{
	pswap();
	ppress->upgrad(p,a,a->eta,a->eta_n);
	pswap();
	}
	mom_lap(MT_PGRAD);
    }

    if(c==1)
    {
	pturb->jsource(p,a);
	pflow->jsource(p,a,pgc,pvrans);
	bcmom_start(a,p,pgc,pturb,ust,U,V,W,gcval_v);
	mom_lap(MT_SRC);
	if(!pgskip)
	{
	pswap();
	ppress->vpgrad(p,a,a->eta,a->eta_n);
	pswap();
	}
	mom_lap(MT_PGRAD);
    }

    if(c==2)
    {
	pturb->ksource(p,a);
	pflow->ksource(p,a,pgc,pvrans);
	bcmom_start(a,p,pgc,pturb,ust,U,V,W,gcval_w);
	mom_lap(MT_SRC);
	if(!pgskip)
	{
	pswap();
	ppress->wpgrad(p,a,a->eta,a->eta_n);
	pswap();
	}
	mom_lap(MT_PGRAD);
    }
}

// every entry is 0 (either sign)
static bool momrk_all_zero(const double *v, long nv)
{
    std::atomic<unsigned long long> all{0};

    host_range(nv,[&](long q0, long q1)
    {
        unsigned long long acc = 0;

        for(long q=q0; q<q1; ++q)
        {
        unsigned long long b;
        memcpy(&b,v+q,sizeof(b));
        acc |= b;
        }

        all.fetch_or(acc,std::memory_order_relaxed);
    });

    return (all.load()<<1)==0;
}

// N 60, velocities held on the device (idiff2_FS_device::hold): component c has no source but the wall law, and the
// device has the list of its faces. The list is made again when the loops or the faces change.
// REEF3D_CFD_DEVICE_WALL=0: the sources of the host
bool momentum_rk::sources_device(lexer *p, fdm *a, int c, idiff2_FS_device *dd)
{
    static const bool on = [](){const char *e=getenv("REEF3D_CFD_DEVICE_WALL"); return !(e!=nullptr && e[0]=='0');}();
    static const bool gker = [](){const char *e=getenv("REEF3D_CFD_DEVICE_GRAVITY"); return !(e!=nullptr && e[0]=='0');}();

    // hold: no turbulence model, no porous medium (B 240), nothing forced (amr_momentum); the flows whose
    // sources are those of a porous medium only (a closed tank: and of the rheology); the drag of a porous medium (vrans_f) is not here (devpred_ok)
    if(!on || !gker || dd==nullptr || !dd->holding_on() || !turb_nosource(p,pturb)
       || (dynamic_cast<iowave*>(pflow)==nullptr && dynamic_cast<ioflow_f*>(pflow)==nullptr
           && !(dynamic_cast<ioflow_v*>(pflow)!=nullptr && p->W90==0)))
    return false;

    // ice floes (A 380): the source of the lid pressure is made on the host (sources)
    if(a->ice!=nullptr)
    return false;

    // external forces of the host (Fext): rhs() adds them to F
    const double *E = (c==0) ? a->Fext.V : ((c==1) ? a->Gext.V : a->Hext.V);

    if(!momrk_all_zero(E,long(p->imax)*p->jmax*p->kmax))
    return false;

    const long key = dd->walls_key(p,c);

    if(!dd->walls_known(c,key))
    {
        cfd_wall_list L;
        bool ok = wall_list(p,a,c,L);

        if(ok)
        ok = dd->walls_set(c,key,L);
        else
        dd->walls_none(c,key);

        static bool said = false;
        if(p->mpirank==0 && !said)
        cout<<"N 60 "<<p->N60<<": the wall law of the momentum "<<(ok ? "in the predictor of the device" : "on the host")<<endl;
        said = true;
    }

    if(!dd->walls_ok(c))
    return false;

    // the faces of a floating body: they and its level set move
    if(p->X10>0)
    {
        cfd_wall_list L;

    return wall_list_body(p,a,c,L) && dd->walls_body(c,L);
    }

    return true;
}

// gravity, external forces and the source terms collected in rhsvec, added to F, G, H
// the acceleration term of the time step (maxF, maxG, maxH): the sources, the pressure gradient W 29 and
// gravity; with N 54 without gravity: gravity is balanced by the pressure of the projection (the
// gravity-wave limit of the time step takes its place)
void momentum_rk::rhs(lexer *p, fdm *a, int c)
{
	n=0;
    const bool nog = (p->N54>0.0);

    // N 60, the predictor on the device (gdev): with no source in rhsvec and no external force, what is
    // added to F is gravity and W 29, the same in every cell. The kernel adds it (gleft), and the loop
    // below, which would add it, take the largest acceleration and write the zeros again, is left out
    if(gdev)
    {
        const double *E = (c==0) ? a->Fext.V : ((c==1) ? a->Gext.V : a->Hext.V);
        const double g = (c==0) ? a->gi : ((c==1) ? a->gj : a->gk);
        const double w29 = (c==0) ? p->W29_x : ((c==1) ? p->W29_y : p->W29_z);
        double &mx = (c==0) ? a->maxF : ((c==1) ? a->maxG : a->maxH);

        // the entries of rhsvec the sources set to 0 before they wrote (NLOOP4), which hold those of the loop
        const long nr = MIN(long(a->rhsvec.V.size()),long(p->sizeM4[1]));

        if(fempty || (p->sizeM4[0]==0 && momrk_all_zero(a->rhsvec.V.data(),nr) && momrk_all_zero(E,long(p->imax)*p->jmax*p->kmax)))
        {
            mx = MAX(nog ? fabs(0.0 + w29) : fabs(0.0 + g + w29),mx);
            gleft = true;
            return;
        }
    }

    // by columns: F += (rhsvec + g + W 29 + Fext) por, the largest of the first ones, and the two cleared
    const cfd_rows R(p,c);
    const double *const E0 = (c==0) ? a->Fext.V : ((c==1) ? a->Gext.V : a->Hext.V);
    double *const E = const_cast<double*>(E0);
    double *const FV = (c==0) ? a->F.V : ((c==1) ? a->G.V : a->H.V);
    const double g = (c==0) ? a->gi : ((c==1) ? a->gj : a->gk);
    const double w29 = (c==0) ? p->W29_x : ((c==1) ? p->W29_y : p->W29_z);
    double &mx = (c==0) ? a->maxF : ((c==1) ? a->maxG : a->maxH);
    const long st = c==0 ? R.si : (c==1 ? R.sj : 1);
    double big = mx;

    R.columns([&](int, int, long q)
    {
        const int *__restrict const fl = R.flag+q;
        const double *__restrict const por = a->porosity.V+q;
        double *__restrict const f = FV+q, *__restrict const e = E+q, *__restrict const r = &a->rhsvec.V[n];
        int m = 0;

        #pragma omp simd reduction(+:m)
        for(int kk=0; kk<R.nk; ++kk)
        m += fl[kk]>0 ? 1 : 0;

        if(m==R.nk)
        #pragma omp simd reduction(max:big)
        for(int kk=0; kk<R.nk; ++kk)
        {
        const double s = nog ? fabs(r[kk] + w29) : fabs(r[kk] + g + w29);
        big = s>big ? s : big;
        f[kk] += (r[kk] + g + w29 + e[kk])*(0.5*(por[kk+st]+por[kk]));
        r[kk] = 0.0;
        e[kk] = 0.0;
        }

        else
        {
            int b = 0;
            for(int kk=0; kk<R.nk; ++kk)
            if(fl[kk]>0)
            {
            big = MAX(nog ? fabs(r[b] + w29) : fabs(r[b] + g + w29),big);
            f[kk] += (r[b] + g + w29 + e[kk])*(0.5*(por[kk+st]+por[kk]));
            r[b] = 0.0;
            e[kk] = 0.0;
            ++b;
            }
        }

        n += m;
    });

    mx = big;
}

// PIC (F 81 1, 2): no convection on the faces in the water, the particles carry the momentum there
pic *momentum_rk::ppic = nullptr;

void momentum_rk::convection_start(lexer *p, fdm *a, int c, field &f, field &U, field &V, field &W)
{
    // F 81 1 (single phase): no convection on the grid at all. The particles carry it on the faces
    // next to the water (by the mean of phi, as for F 81 2, the faces from the water to the air
    // got the convection with the extended velocities: 0.2 % more decay per period in the sloshing
    // tank), and those in the air are extended from the water after the projection (pic_f::air_velocity)
    // N 60: the predictor of the device takes the velocities from the scheme of the convection, and 0 for the term
    if(ppic!=nullptr && ppic->singlephase())
    {
        if(godunov_device *gd = dynamic_cast<godunov_device*>(pconvec))
        gd->still(p,f,c+1,U,V,W);

        return;
    }

    if(ppic!=nullptr && ppic->flip())
    {
        field &F = FGH(a,c);
        csave.assign(F.V, F.V + size_t(p->imax)*p->jmax*p->kmax);
        pconvec->start(p,a,f,c+1,U,V,W);
        ppic->mask_convection(p,a,c,csave.data(),F);
        return;
    }

    pconvec->start(p,a,f,c+1,U,V,W);
}

// the single-phase level set with a scheme in flux form: all but D 10 5 and 8, and the Godunov convection of the
// one-step schemes (N 40 5, 6)
bool momentum_rk::convection_div_on(lexer *p)
{
    return psingle!=nullptr && !conservative && p->D10!=0 && p->D10!=5 && p->D10!=8 && p->N40!=5 && p->N40!=6;
}

// The convection in flux form gives -div(f u) = -u grad f - f div u. The cells of the water are free of
// divergence and the last term is 0, but not the cells of the air next to it where cfd_singlephase::band has no
// solution (a pocket of air closed by water) or keeps the extension as it is. Where such a pocket fills, the
// water runs together in it, div u is negative, and -f div u makes the jets into it faster from step to step.
// The control volume of a face lies half in either cell: f div u of the half in the air is taken out again,
// and the convection there is u grad f. The other cells keep the flux form.
void momentum_rk::convection_div(lexer *p, fdm *a, int c, field &f, field &U, field &V, field &W)
{
    if(!convection_div_on(p) || (c==1 && p->j_dir==0))
    return;

    field &F = FGH(a,c);

    const bool y = p->j_dir==1;
    const int M = p->margin;
    const long sJ = p->kmax, sI = (long)p->jmax*p->kmax;
    const long st = c==0 ? sI : (c==1 ? sJ : 1);
    const double wl = pic_gfm_wet41_level(p);
    const double *const ph = a->phi.V;
    const double *const u = U.V, *const v = V.V, *const w = W.V;

    MOMRK_LOOP(c,
        const long q0 = IJK;
        const bool w0 = ph[q0]>=wl;
        const bool w1 = ph[q0+st]>=wl;

        // (a face between two cells in the air takes the velocity of the water after the projection)
        if(w0!=w1)
        {
            // the cell of the air
            const long q = w0 ? q0+st : q0;
            const int ii = i+((w0 && c==0) ? 1 : 0);
            const int jj = j+((w0 && c==1) ? 1 : 0);
            const int kk = k+((w0 && c==2) ? 1 : 0);

            double d = (u[q]-u[q-sI])/p->DXN[ii+M] + (w[q]-w[q-1])/p->DZN[kk+M];
            if(y)
            d += (v[q]-v[q-sJ])/p->DYN[jj+M];

            F(i,j,k) += 0.5*f(i,j,k)*d;
        }
    )
}

void momentum_rk::diffusion_start(lexer *p, fdm *a, ghostcell *pgc, int c, field &f, field &U, field &V, field &W, double weight)
{
    if(c==0)
    pdiff->diff_u(p,a,pgc,psolv,f,f,U,V,W,weight);

    if(c==1)
    pdiff->diff_v(p,a,pgc,psolv,f,f,U,V,W,weight);

    if(c==2)
    pdiff->diff_w(p,a,pgc,psolv,f,f,U,V,W,weight);
}

void momentum_rk::projection(lexer *p, fdm *a, ghostcell *pgc, field &u, field &v, field &w, double weight)
{
    pflow->pressure_io(p,a,pgc);
	ppress->start(a,p,ppois,ppoissonsolv,pgc,pflow,u,v,w,weight);

    // X 14 11: the added mass of the hull on the grid, with the matrix of this projection
    if(p->X14==11 && p->X10>0 && p->G1==0 && p6dof!=nullptr)
    p6dof->added_mass_cfd(p,a,pgc,ppoissonsolv);

    amr_project_after(p,a,pgc,u,v,w);
}

// the projection of the SSP stage s (as step_ssp)
void momentum_rk::amr_projection(lexer *p, fdm *a, ghostcell *pgc, int s)
{
    projection(p,a,pgc,velout(a,0,s),velout(a,1,s),velout(a,2,s),ssp_b[s]);
}

// after the pressure correction: relaxation zones and the ghost cells of the velocities
void momentum_rk::amr_project_after(lexer *p, fdm *a, ghostcell *pgc, field &u, field &v, field &w)
{
    // REEF3D_CFD_DEVICE_TIME=1: line 'N 60 time after the projection'
    const bool tm = cfd_device_clock::on();
    double tl = tm ? cfd_device_clock::now() : 0.0;
    auto lap = [&](int q){if(tm){const double t=cfd_device_clock::now(); apt[q]+=t-tl; tl=t;}};

    // velocities the diffusion holds on the device, corrected by the projection there: the relaxation
    // zones on the device too where the flow has them as a kernel, then to the host
    bool relaxed = false, ghosts = false, air = false;

    if(idiff2_FS_device *hd = idiff2_FS_device::holding(u.V,v.V,w.V))
    {
    relaxed = pflow->vel_relax_device(p,a,pgc,hd);
    lap(0);

    // the single phase: the velocity into the air there too
    if(psingle!=nullptr && relaxed)
    air = psingle->air_velocity_device(p,a,hd);
    lap(5);

    ghosts = hd->flush() && relaxed;
    lap(1);
    }

    else
    idiff2_FS_device::flush_held();

    if(!relaxed)
    {
	pflow->u_relax(p,a,pgc,u);
	pflow->v_relax(p,a,pgc,v);
	pflow->w_relax(p,a,pgc,w);
    }
    lap(2);

	pflow->p_relax(p,a,pgc,a->press);
    lap(3);

    // the kernel has set them (flush)
    if(!ghosts)
    {
	pgc->start1(p,u,gcval_u);
	pgc->start2(p,v,gcval_v);
	pgc->start3(p,w,gcval_w);
    }
    lap(4);

    if(tm)
    {
        ++apn;

        if(p->mpirank==0 && p->P12>0 && p->count%p->P12==0)
        {
            const double s = double(apn);
            cout<<"N 60 time after the projection: per step relaxation on the device "<<apt[0]/s<<" + read of the velocities "<<apt[1]/s
                <<" + relaxation of the velocities "<<apt[2]/s<<" + relaxation of the pressure "<<apt[3]/s<<" + ghost cells "<<apt[4]/s
                <<" + velocity into the air "<<apt[5]/s<<" s"<<endl;

            for(int q=0; q<6; ++q)
            apt[q] = 0.0;
            apn = 0;
        }
    }

    // the velocities of the device are no longer those of the host (ppic is there without particles too, pic_void:
    // asked by the key)
    if((psingle!=nullptr && !air) || p->F81>0)
    idiff2_FS_device::mirror_end();

    // PIC single phase (F 81 1): the faces in the air from the water
    if(ppic!=nullptr && ppic->singlephase())
    ppic->air_velocity(p,a,pgc,u,v,w);

    // the single-phase level set (F 41 1): the faces in the air from the water
    if(psingle!=nullptr && !air)
    psingle->air_velocity(p,a,pgc,u,v,w);

    if(psingle!=nullptr && air)
    psingle->air_check(p,a,pgc,u,v,w);

    // (in the line above from the next step on)
    lap(5);
}

// ---------------------------------------------------------------------------------------------
// second-order implicit diffusion
// ---------------------------------------------------------------------------------------------

void momentum_rk::imex_step_setup(lexer *p)
{
    if(!imex)
    return;

    for(int s=0; s<3; ++s)
    {
    imex_use[s]=false;
    imex_w[s]=0.0;
    }

    // one step: Crank-Nicolson, u(n+1) = u* + dt/2 D(u(n)) + dt/2 D(u(n+1)); D(u(n)) from the end of
    // the step before (imex_w[0]); the first step, and the first step of a new patch, backward Euler.
    // N 40 6 takes D(u(n)) of the step itself (step_twoproj), so nothing is kept for it
    if(scheme==SSP && stages==1 && !twoproj)
    {
        if(imex_valid)
        {
        imex_g[0]=0.5;      imex_use[0]=true;
        }

        if(!imex_valid)
        imex_g[0]=1.0;

    imex_w[0]=0.5;      // D(u(n+1)) for the next step
    }

    if(scheme==SSP && stages==3)
    {
    // (u1, u2, u3): [1], [1/4, 1/4], [-1/2, 1, 1/2]; Shu-Osher inherits b3*(row 2) = [1/6, 1/6]
    imex_g[0]=1.0;      imex_w[0]=-2.0/3.0;
    imex_g[1]=0.25;     imex_w[1]=5.0/6.0;
    imex_g[2]=0.5;      imex_use[2]=true;
    }

    if(scheme==SSP && stages==2)
    {
        // (u0, u1, u2): [0, 1], [1/2, -1/2, 1]; Shu-Osher inherits b2*(row 1) = [0, 1/2]
        if(imex_valid)
        {
        imex_g[0]=1.0;      imex_w[0]=-1.0;
        imex_g[1]=1.0;      imex_use[1]=true;
        }

        if(!imex_valid)
        {
        imex_g[0]=1.0;
        imex_g[1]=0.5;
        }

    imex_w[1]=0.5;      // D(u(n+1)) for the next step
    }

    if(scheme==LOWSTORAGE)
    {
    // stage s: beta_s D(u_s) + (2 alpha_s - beta_s) D(u_s+1)
    const double beta[3] = {4.0/15.0, 0.0, 29.0/150.0};

        for(int s=0; s<3; ++s)
        {
        double b = beta[s];

        if(s==0 && !imex_valid)
        b = 0.0;

        imex_g[s] = 2.0*ls_alpha[s] - b;
        imex_use[s] = (b!=0.0);
        imex_w[s] = beta[(s+1)%3];
        }
    }

    imex_valid = (scheme==LOWSTORAGE || stages==2 || stages==1) ? 1.0 : 0.0;
}

// before the implicit solve of stage s: add the accumulated explicit diffusion of earlier stages
void momentum_rk::imex_pre(lexer *p, fdm *a, int c, int s, field &f)
{
    if(!imex || !imex_use[s])
    return;

    idiff2_FS_device::explicit_flush();

    field &D = DC(c);

    cfd_rows(p,c).add(f.V,p->dt,D.V);

    // used: clear all cells (also those that are not fluid in this stage)
    ILOOP
    JLOOP
    KLOOP
    D(i,j,k) = 0.0;
}

// end of stage s: accumulate the weighted diffusion of the projected stage velocities for later stages
void momentum_rk::imex_accumulate(lexer *p, fdm *a, ghostcell *pgc, int s, field &U, field &V, field &W)
{
    if(!imex || imex_w[s]==0.0)
    return;

    const double ws = imex_w[s];

    for(int c=0; c<3; ++c)
    {
        if(c==1 && p->j_dir==0)
        continue;

        // N 60, one step: left on the device for the predictor of the next step
        if(stages==1 && !twoproj)
        if(idiff2_FS_device *dd = dynamic_cast<idiff2_FS_device*>(pdiff))
        if(dd->apply_hold(p,a,pgc,c,DC(c),ws,U,V,W))
        continue;

        // F 41: no diffusion in the air that the next predictor leaves out
        const air_skip_scope as_((psingle!=nullptr && !conservative && p->N60==0) ? psingle->air_faces(p,a,c,AIR_CELLS) : nullptr);

        if(c==0)
        pdiff->apply_u(p,a,pgc,*Dtmp,U,V,W);

        if(c==1)
        pdiff->apply_v(p,a,pgc,*Dtmp,U,V,W);

        if(c==2)
        pdiff->apply_w(p,a,pgc,*Dtmp,U,V,W);

    field &D = DC(c);
    field &T = *Dtmp;

    cfd_rows(p,c).add(D.V,ws,T.V);
    }
}

// N 60: the predictor of the one-step scheme on the device covers the run: no implicit drag or wall,
// no particles that change the convection (F 81 single phase, FLIP), the convective form. REEF3D_CFD_DEVICE_PREDICTOR=0: on the host
bool momentum_rk::devpred_ok(lexer *p, vrans *pv, int s)
{
    static const bool on = [](){const char *e=getenv("REEF3D_CFD_DEVICE_PREDICTOR"); return !(e!=nullptr && e[0]=='0');}();

    return on && p->N60>0 && stages==1 && s==0 && !conservative && pwall==nullptr
        && (ppic==nullptr || ppic->singlephase() || !ppic->flip())
        && dynamic_cast<vrans_f*>(pv)==nullptr;
}

field& momentum_rk::DC(int c)
{
    if(c==0)
    return *Du;

    if(c==1)
    return *Dv;

    return *Dw;
}

// ---------------------------------------------------------------------------------------------
// stage fields
// ---------------------------------------------------------------------------------------------

field& momentum_rk::comp(fdm *a, field &u, field &v, field &w, int c)
{
    if(c==0)
    return u;

    if(c==1)
    return v;

    return w;
}

field& momentum_rk::vel(fdm *a, int c, int s)
{
    // one step: the output is a->u, the input the copy of u(n) in urk1 (amr_step_begin), so that
    // the convection of v and w sees u(n)
    if(s==0 && stages==1)
    return comp(a,urk1,vrk1,wrk1,c);

    if(s==0)
    return comp(a,a->u,a->v,a->w,c);

    if(s==1)
    return comp(a,urk1,vrk1,wrk1,c);

    return comp(a,urk2,vrk2,wrk2,c);
}

field& momentum_rk::velout(fdm *a, int c, int s)
{
    if(s==stages-1)
    return comp(a,a->u,a->v,a->w,c);

    if(s==0)
    return comp(a,urk1,vrk1,wrk1,c);

    return comp(a,urk2,vrk2,wrk2,c);
}

field& momentum_rk::FGH(fdm *a, int c)
{
    if(c==0)
    return a->F;

    if(c==1)
    return a->G;

    return a->H;
}

void momentum_rk::clear_FGH(lexer *p, fdm *a)
{
    ULOOP
    a->F(i,j,k) = 0.0;

    VLOOP
    a->G(i,j,k) = 0.0;

    WLOOP
    a->H(i,j,k) = 0.0;
}

// ---------------------------------------------------------------------------------------------
// conservative form
// ---------------------------------------------------------------------------------------------

field& momentum_rk::M(int c, int idx)
{
    if(c==0)
    return *Mx[idx];

    if(c==1)
    return *My[idx];

    return *Mz[idx];
}

field& momentum_rk::RO(int c, int idx)
{
    if(c==0)
    return *rox[idx];

    if(c==1)
    return *roy[idx];

    return *roz[idx];
}

field& momentum_rk::UR(int c)
{
    if(c==0)
    return *ur;

    if(c==1)
    return *vr;

    return *wr;
}

void momentum_rk::face_density(lexer *p, fdm *a, ghostcell *pgc, field &rx, field &ry, field &rz)
{
    ULOOP
    rx(i,j,k) = pd->roface(p,a,1,0,0);

    VLOOP
    ry(i,j,k) = pd->roface(p,a,0,1,0);

    WLOOP
    rz(i,j,k) = pd->roface(p,a,0,0,1);

    pgc->start1(p,rx,50);
	pgc->start2(p,ry,50);
	pgc->start3(p,rz,50);
}

double momentum_rk::vel_limiter(lexer *p, fdm *a, field &vel, field &Mf, field &ro, field &ro_n)
{
    if(ro(i,j,k)>=ro_threshold)
    val = Mf(i,j,k)/ro(i,j,k);

    else
    if(ro(i,j,k)>p->W3 && ro(i,j,k)<ro_threshold && ro(i,j,k)<ro_n(i,j,k))
    val = (Mf(i,j,k)/ro_filter(p,a,ro))*(ro_filter(p,a,ro)/ro_threshold) + vel(i,j,k)*(ro_threshold-ro_filter(p,a,ro))/ro_threshold;

    else
    val = vel(i,j,k);

    return val;
}

double momentum_rk::ro_filter(lexer *p, fdm *a, field &ro)
{
    if(ro(i,j,k)<p->W3)
    return p->W3;

    return ro(i,j,k);
}
