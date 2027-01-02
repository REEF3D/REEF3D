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

 #include"driver.h"
#include"cfd_pocket.h"
#include"regression_dump.h"
#include"coral/reef3d/coral_reef3d.h"
#include"dem.h"
#include"pic.h"
#include"lexer.h"
#include"cfd_share.h"
#include"idiff2_FS_device.h"
#include"fdm.h"
#include"ghostcell.h"
#include"freesurface_header.h"
#include"turbulence_header.h"
#include"momentum_header.h"
#include"pressure_header.h"
#include"fdm_header.h"
#include"sediment_header.h"
#include"heat_header.h"
#include"concentration_header.h"
#include"benchmark_header.h"
#include"convection_header.h"
#include"solver_header.h"
#include"field_header.h"
#include"6DOF_header.h"
#include"runlog.h"
#include"lagoon_output.h"
#include"cfd_amr.h"
#include"reefrun_ckpt.h"
#include"reefcouple.h"
#include"wave_lib_fnpf_couple.h"
#include"soil_stress.h"
#include"rheology_cfd_3phase.h"
#include"sound_cfd.h"
#include"step_repeat.h"
#include"6DOF_prof.h"
#include"cfd_device.h"
#include"cfd_ice.h"
#include"cfd_press_time.h"


// a 6DOF body (X 10 1) with a free degree of freedom (X 11, X 111: 1 free, 2 prescribed, 0 fixed); also the default of N 40 (control_parse)
bool cfd_free_body(lexer *p)
{
    if(p->X10!=1)
    return false;

    const int nb = MAX(p->X20,1);

    for(int b=0; b<nb; ++b)
    {
        int dof[6] = {p->X11_u,p->X11_v,p->X11_w,p->X11_p,p->X11_q,p->X11_r};

        for(int n=0; n<p->X111; ++n)
        if(p->X111_id[n]==b)
        {
        dof[0] = p->X111_u[n];
        dof[1] = p->X111_v[n];
        dof[2] = p->X111_w[n];
        dof[3] = p->X111_p[n];
        dof[4] = p->X111_q[n];
        dof[5] = p->X111_r[n];
        }

        for(int q=0; q<6; ++q)
        if(dof[q]==1 && !(p->j_dir==0 && (q==1 || q==3 || q==5)))
        return true;
    }

    return false;
}

void driver::loop_cfd(fdm* a)
{
    if(p->mpirank==0)
    cout<<"starting mainloop.CFD"<<endl;

    step_repeat srep;   // N 66
    
//-----------MAINLOOP CFD----------------------------
	while(p->count<p->N45 && p->simtime<p->N41  && p->sedtime<p->S19)
	{		
        ++p->count;
        starttime=pgc->timer();
        cfd_step_clock::start();
        p->poissontime=0.0;     // the projections of the step add their time (pjm_corr, cfd_amr)
        
        if(p->mpirank==0 && (p->count%p->P12==0))
        {
        cout<<"------------------------------------"<<endl;
        cout<<p->count<<endl;
        
        cout<<"simtime: "<<p->simtime<<endl;
		cout<<setprecision(5)<<"timestep: "<<p->dt<<endl;
        
        if(p->X10>0)
        cout<<"fbtimestep: "<<p->fbdt<<" fbmax: "<<p->fbmax<<endl;
        
		if(p->B90>0 && p->B92<=11)
		cout<<"t/T: "<<p->simtime/p->wT<<endl;
        
        if(p->B90>0 && p->B92>11)
		cout<<"t/T: "<<p->simtime/p->wTp<<endl;
        }
        
        // N 66: the state of the start of the step is kept; the step is done again with half the time
        // step when the time step after it shows that the velocities jumped within it (step_repeat.h).
        // Not where a step does more than the state of a checkpoint takes back: the runtime coupling,
        // floating bodies, sediment, DEM, PIC particles, FSI and CORAL (their logs and exchanges)
        {
        string refuse;
        if(p->N66!=0.0)
        {
        if(reefcouple::source() || reefcouple::receiver()) refuse = "the runtime coupling B 92 62";
        else if(p->X10>0) refuse = "floating bodies X 10";
        else if(p->S10>0) refuse = "sediment S 10";
        else if(p->E10>0) refuse = "DEM E 10";
        else if(p->A380>0) refuse = "ice floes A 380";
        else if(p->F81>0) refuse = "PIC F 81";
        else if(p->Z10>0 || p->Z30>0 || p->Z40>0) refuse = "FSI, FEM or CORAL";
        else if(p->W140>0) refuse = "the three-phase slide W 140";
        else if(p->S200>0) refuse = "the soil stress model S 200";
        else if(p->W60>0) refuse = "the underwater sound W 60";
        }
        srep.begin(p,ckpt(),p->N66,p->N48>0,refuse);
        }

        do
        {
        pflow->flowfile(p,a,pgc,pturb);
        
        // runtime coupling (B 92 62): feedback to FNPF at the start of the step (I 243, I 244)
        if(reefcouple::recv!=nullptr)
        reefcouple::recv->feedback(p,pgc,p6dof,a);
        
        pflow->wavegen_precalc(p,pgc);
        pflow->fsfoutflow_open(p,a,pgc);
        pflow->fsfoutflow(p,a->phi);     // the water level at the outflow (F 62, F 64)
        cfd_step_clock::lap(cfd_step_clock::WAVEGEN);

		    
            // three-phase slide model (W 140): the slide fraction and the pore pressure over the step
            if(p3ph!=nullptr)
            p3ph->start(p,a,pgc,psolv);

            pfsf->start(a,p, pfsfdisc,psolv,pgc,pflow,preini,a->phi);
            cfd_step_clock::lap(cfd_step_clock::LSSOLVER);
            // (the k-omega model on a device gives its eddy viscosity to the other schemes)
            if(p->T10>0)
            cfd_share::drop(cfd_share::EDDY);
            pturb->start(a,p,pturbdisc,pturbdiff,psolv,pgc,pflow,pvrans);
            cfd_step_clock::lap(cfd_step_clock::TURB);
            // with the mesh refinement it transports heat and concentration on all grids
            if(pcfdamr==nullptr || !pcfdamr->scalars())
            {
            pheat->start(a,p,pheatdisc,pdiff,psolv,pgc,pflow);
            pconc->start(a,p,pconcdisc,pconcdiff,pturb,psolv,pgc,pflow);
            }
            pmp->start(p,a,pgc,pmpconvec,psolv,pflow,preini);
        
        psed->start_susp(p,a,pgc,pflow,psolv);
        psed->start_cfd(p,a,pgc,pflow,preto,psolv);
        if(pcfdamr!=nullptr)
        pcfdamr->cpm_step(p,a,pgc);
        
        cfd_step_clock::lap(cfd_step_clock::TRANSPORT);
        // N 60: the cells of the zones relaxed on the device where the flow has that (iowave_relax_device.cpp)
        if(!pflow->vel_relax_start_device(p,a,pgc))
        {
        // (the velocities the device has from the step before are those without the zones)
        if(!pflow->vel_relax_none(p))
        idiff2_FS_device::mirror_end();

        pflow->u_relax(p,a,pgc,a->u);
        pflow->v_relax(p,a,pgc,a->v);
        pflow->w_relax(p,a,pgc,a->w);
        }
        cfd_step_clock::lap(cfd_step_clock::RELAX);
        pfsf->update(p,a,pgc,a->phi);
        cfd_step_clock::lap(cfd_step_clock::FLUID);
        pdem->start_cfd(p,a,pgc);
        ppic->pockets(p,a,pgc);      // PIC with F 41 2: the closed air pockets, with the velocity of the projection
        ppic->step_begin(p,a,pgc);   // PIC (F 81 2): the particle velocities to the water faces
        // F 41 2: the pressures of the closed air pockets from their volumes (cfd_pocket.h)
        cfd_pocket_update(p,a,pgc,pmom,pcfdamr);
        // underwater sound (W 60) over the time step, before the bodies move and their brains hear it
        if(psound!=nullptr)
        psound->step(p,a,pgc);
        cfd_step_clock::lap(cfd_step_clock::PARTICLES);
        // ice floes (A 380): their state and footprints at t^n
        if(a->ice!=nullptr)
        a->ice->prestep(p,a,pgc);
        if(pcfdamr!=nullptr)
        pcfdamr->step(p,a,pgc,pvrans,p6dof);
        else
        pmom->start(p,a,pgc,pvrans,p6dof); 
        cfd_step_clock::lap(cfd_step_clock::MOMOTHER);
        // ice floes: contact, breaking, output
        if(a->ice!=nullptr)
        a->ice->poststep(p,a,pgc);
        pbench->start(p,a,pgc,pconvec);
		
        //save previous timestep
        pturb->ktimesave(p,a,pgc);
        pturb->etimesave(p,a,pgc);
        pflow->veltimesave(p,a,pgc,pvrans);
        psed->ctimesave(p,a);

        // REEF3D::CORAL (Z 40): structural model from simtime to simtime + dt
        if(pcoral!=nullptr)
        pcoral->step(p,pgc);

        //timestep control
        cfd_press_taken(p->dt);
        p->simtime+=p->dt;

        // PIC particles (F 81): moved over the step with the new velocity, exchanged, output
        ppic->start(p,a,pgc);

        // soil stress model (S 200), at the new time level
        if(psoil!=nullptr)
        psoil->step(p,a,pgc);

        cfd_step_clock::lap(cfd_step_clock::SAVE);
        ptstep->start(a,p,pgc,pturb);
        if(a->ice!=nullptr)
        a->ice->timestep(p,a,pgc);
        cfd_step_clock::lap(cfd_step_clock::TIMESTEP);

        // floating bodies with free DOFs and the one-step scheme (N 40 5): the loads of p(n) answer
        // the velocity change of the body over the last step, divided by the new step. A step much
        // longer than the last one (after the first steps, which the forcing limits) turns the loads
        // of the short step into a kick of the body: the step grows by 10 % per step at most
        if(p->N40==5 && p->N48>0 && cfd_free_body(p))
        p->dt = MIN(p->dt, 1.1*p->dt_old);

        if(pcfdamr!=nullptr)
        pcfdamr->timestep(p,a,pgc);
        }
        while(srep.again(p,ckpt(),p->umax>p->N61 || p->vmax>p->N61 || p->wmax>p->N61));
        
        // printer
        if(pcfdamr!=nullptr)
        pcfdamr->print(p,pgc);
        pprint->start(p,a,pgc,pturb,pheat,pflow,pdata,pconc,pmp,psed);
        lagoon_output::poll_all(p,pgc);  // outputs of the LAGOON store written by now (P 18)
        preg->cfd_step(p,a,pgc,pturb,pconc);
        cfd_step_clock::lap(cfd_step_clock::OUTPUT);
        cfd_step_clock::step(p);

        // 6DOF step profile: the step time of this rank (handoff 6 of Metal GPU, phase 0)
        if(p->X10>0)
        sixdof_prof::step_end(pgc->timer()-starttime);
        
        // Shell-Printout
        if(p->mpirank==0)
        {
        endtime=pgc->timer();
        
		p->itertime=endtime-starttime;
		p->totaltime+=p->itertime;
		p->gctotaltime+=p->gctime;
		p->Xtotaltime+=p->xtime;
		p->poissontotaltime+=p->poissontime;
		p->meantime=(p->totaltime/double(p->count));
		p->gcmeantime=(p->gctotaltime/double(p->count));
		p->Xmeantime=(p->Xtotaltime/double(p->count));
        
            if( (p->count%p->P12==0))
            {
            if(p->B90>0)
            cout<<"wavegentime: "<<setprecision(3)<<p->wavecalctime<<endl;
            if(p->X10>0)
            cout<<"fbtime: "<<setprecision(3)<<p->fbtime<<endl;
            cout<<"reinitime: "<<setprecision(3)<<p->reinitime<<endl;
            // all Poisson solves of the step (every stage; with the mesh refinement every projection of all levels)
            cout<<"poissontime: "<<setprecision(3)<<p->poissontime<<"\t total poissontime: "<<setprecision(6)<<p->poissontotaltime
                <<"   poisson cost: "<<setprecision(3)<<(p->itertime>0.0 ? 100.0*p->poissontime/p->itertime : 0.0)<<" %"<<endl;
            cout<<"gctime: "<<setprecision(3)<<p->gctime<<"\t average gctime: "<<setprecision(3)<<p->gcmeantime<<endl;
            cout<<"Xtime: "<<setprecision(3)<<p->xtime<<"\t average Xtime: "<<setprecision(3)<<p->Xmeantime<<endl;		
            cout<<"total time: "<<setprecision(6)<<p->totaltime<<"   average time: "<<setprecision(3)<<p->meantime<<endl;
            cout<<"timer per step: "<<setprecision(3)<<p->itertime<<endl;
            }
        // Write log files
        mainlog(p);
        maxlog(p);
        solverlog(p);
        }
    p->gctime=0.0;
    p->xtime=0.0;
	p->reinitime=0.0;
	p->wavecalctime=0.0;
	p->field4time=0.0;
    
    pgc->gcparax(p,a->press,4);
    
    // 6DOF step profile every 100 steps (collective: every rank has the same count)
    if(p->X10>0 && p->count%100==0)
    sixdof_prof::report(p,pgc,false);

    // checkpoint on any decomposition (P 48), rebalance on the measured load (G 46)
    ckpt().step();
    
    stop(p,a,pgc);
	}

	// 6DOF step profile: the steps since the last report
	if(p->X10>0)
	sixdof_prof::report(p,pgc,true);
	
	// the state at the end of the run (N 45, N 41, S 19), unless the last step wrote it: before the
	// checkpoint, which keeps the output counters
	pprint->print_end(p,a,pgc,pturb,pheat,pflow,pdata,pconc,pmp,psed);

	// underwater sound (W 60): the levels and the map
	if(psound!=nullptr)
	psound->finish(p);

	// a checkpoint at the end of the run (P 48): it can be continued with a later end (I 45 1)
	ckpt().finish();

	// the last outputs of the LAGOON store are counted (P 18)
	lagoon_output::finish_all(p,pgc);

	if(p->mpirank==0)
	{
	cout<<endl<<"******************************"<<endl<<endl;

	if(p->plog)
	p->plog->end(p,"finished");

	cout<<"modelled time: "<<p->simtime<<endl;
	cout << endl;

    mainlogout.close();
    maxlogout.close();
    solvlogout.close();
	}

    preg->cfd_final(p,a,pgc,pturb,pconc);

    pgc->final();
}

