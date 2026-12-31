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
Author: Hans Bihs
--------------------------------------------------------------------*/

#include"driver.h"
#include"dem.h"
#include"human_coupling.h"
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
#include"nhflow_header.h"
#include"lexer.h"
#include"soil_stress.h"
#include"fdm_nhf.h"
#include"slide2D.h"
#include"nhflow_lock.h"
#include"seastate_nhflow.h"
#include"nhflow_amr.h"
#include"nhflow_longrun.h"
#include"regression_dump.h"
#include"coral/reef3d/coral_reef3d.h"
#include"runlog.h"
#include"lagoon_output.h"
#include"reefrun_ckpt.h"
#include"reefcouple.h"
#include"surfer_coupling.h"
#include"wave_lib_fnpf_couple.h"
#include"nhflow_rankprof.h"
#include"6DOF_prof.h"
#include"nhflow_ice.h"

void nhflow_shipbl_sample(lexer*, fdm_nhf*, ghostcell*);
void nhflow_cvbox_sample(lexer*, fdm_nhf*, ghostcell*);

void driver::loop_nhflow()
{
    if(p->mpirank==0)
    cout<<"starting mainloop.NHFLOW"<<endl;
    
    // wave generation by rank: the main loop only (not the initialisation)
    nhflow_rankprof::reset();
    
//-----------MAINLOOP NHFLOW----------------------------
	while(p->count<p->N45 && p->simtime<p->N41  && p->sedtime<p->S19)
	{		
        ++p->count;
        starttime=pgc->timer();

        if(p->mpirank==0 && (p->count%p->P12==0))
        {
        cout<<"------------------------------------"<<endl;
        cout<<p->count<<endl;
        
        cout<<"simtime: "<<setprecision(6)<<p->simtime<<endl;
        cout<<"timestep: "<<setprecision(4)<<p->dt<<endl;
        
		if(p->B90>0 && p->B92<=11)
		cout<<"t/T: "<<p->simtime/p->wT<<endl;
        
        if(p->B90>0 && p->B92>11)
		cout<<"t/T: "<<p->simtime/p->wTp<<endl;
        }
        
        pflow->flowfile(p,a,pgc,pturb);
        
        // runtime coupling (B 92 62): feedback of the bodies to FNPF at the start of the step (I 243)
        if(reefcouple::recv!=nullptr)
        reefcouple::recv->feedback(p,pgc,p6dof,nullptr);
        
        pflow->wavegen_precalc_nhflow(p,d,pgc);
        
        // REEF3D::SEASTATE: wave step and wave forcing (A 750 1)
        if(d->wave!=nullptr)
        d->wave->start(p,d,pgc);
			
        // NHFLOW on a device (N 60): the device takes the step of the turbulence model
        if(!pnhfmom->device_turb(p,d,pgc,psolv,ppoissonsolv))
        pnhfturb->start(p,d,pgc,pnhfscalarconvec,pnhfturbdiff,psolv,pflow,pnhfvrans);
        
		// Sediment Computation
        psed->start_susp_nhflow(p,d,pgc,pflow,psolv);
        psed->start_nhflow(p,d,pgc,pflow);
        
        // two-layer landslide (W 150): the slide over the step with the water of t^n, then the bed z_b + h_s; the
        // water column is kept (the surface moves with the bed)
        if(d->slide!=nullptr)
        d->slide->start(p,d,pgc);
        
        pnhfsf->depth_update(p,d,pgc,pflow);
        
        // ship lock (lock.txt): valves, network of the filling system, gates
        if(d->lock!=nullptr)
        d->lock->step(p,d,pgc);
        
        // Lagrangian particles: release, velocity at t^n
        pnhfpart->step_begin(p,d,pgc);

        // DEM
        pdem->start_nhflow(p,d,pgc);

        // people in the flood (Z 50)
        if(phuman!=nullptr)
        phuman->start_nhflow(p,d,pgc);
        
        // ice floes (A 380): their state and footprints at t^n
        if(d->ice!=nullptr)
        d->ice->prestep(p,d,pgc);

        // FEM strong coupling (Z 30): the momentum step is repeated until the motion of the
        // rigid bodies converges (no repetition without it)
        pnhfdf->fem_step_begin(p,d,pgc);
        do
        {
        pnhfmom->start(p,d,pgc,pflow,pss,precon,pnhfconvec,pnhfdiff,
                       pnhpress,ppoissonsolv,psolv,pnhf,pnhfsf,pnhfturb,pnhfvrans); 
        }
        while(pnhfdf->fem_step_redo(p,d,pgc));

        // ice floes: contact, breaking, output
        if(d->ice!=nullptr)
        d->ice->poststep(p,d,pgc);

        //save previous timestep
        pnhfturb->ktimesave(p,d,pgc);
        pnhfturb->etimesave(p,d,pgc);
        
        // REEF3D::CORAL (Z 40): structural model from simtime to simtime + dt
        if(pcoral!=nullptr)
        pcoral->step(p,pgc);

        // surfers (Z 60): on the waves of this step
        if(psurf!=nullptr)
        psurf->start_nhflow(p,d,pgc);

        //timestep control
        p->simtime+=p->dt;

        // ship waves (X 10 3): the loads on the hulls, REEF3D::CORAL for the ships it moves
        p6dof->nhflow_step_end(p,d,pgc);

        if(d->lock!=nullptr)
        d->lock->print(p,d,pgc,false);

        // soil stress model (S 200), at the new time level
        if(psoil!=nullptr)
        psoil->step(p,d,pgc);

        // ship boundary layer from the mean flow of the run (NHF_BL=2, 3; nhflow_shipbl_apply.cpp)
        nhflow_shipbl_sample(p,d,pgc);

        // momentum budget in x of boxes of water around a body (NHF_CV; nhflow_cvbox.cpp), fields at the end of the step
        nhflow_cvbox_sample(p,d,pgc);

        // long-run statistics (P 160), weight dt of the step just done
        if(plongrun!=nullptr)
        plongrun->step(p,d,pgc,pnhfamr);
        
        // Lagrangian particles: Heun corrector with the new field, exchange, output
        pnhfpart->step_end(p,d,pgc);
        
        pnhfstep->start(p,d,pgc);
        
        if(d->ice!=nullptr)
        d->ice->timestep(p,d,pgc);

        // printer
        pprint->start(p,d,pgc,pflow,pnhfturb,psed);
        lagoon_output::poll_all(p,pgc);  // outputs of the LAGOON store written by now (P 18)
        preg->nhflow_step(p,d,pgc);
        
        if(pnhfamr!=nullptr)
        pnhfamr->print(p,d,pgc);

        // the step and the wave generation of this rank, before the global maximum below
        nhflow_rankprof::step_end(pgc->timer()-starttime,p->wavecalctime);

        // 6DOF step profile: the step time of this rank (handoff 6 of Metal GPU, phase 0)
        if(p->X10>0)
        sixdof_prof::step_end(pgc->timer()-starttime);
        
        // Shell-Printout
        p->wavecalctime = pgc->globalmax(p->wavecalctime);
        
        if(p->mpirank==0)
        {
        endtime=pgc->timer();
        
		p->itertime=endtime-starttime;
		p->totaltime+=p->itertime;
		p->gctotaltime+=p->gctime;
		p->Xtotaltime+=p->xtime;
		p->meantime=(p->totaltime/double(p->count));
		p->gcmeantime=(p->gctotaltime/double(p->count));
		p->Xmeantime=(p->Xtotaltime/double(p->count));
		
		
        if(p->count%p->P12==0)
        {
        if(p->B90>0)
		cout<<"wavegentime: "<<setprecision(5)<<p->wavecalctime<<endl;
		if(p->X10>0)
        cout<<"fbtime: "<<setprecision(3)<<p->fbtime<<endl;
        cout<<"poissontime: "<<setprecision(3)<<p->poissontime<<"   matrixtime: "<<setprecision(3)<<p->matrixtime<<"   poisson cost: "<<100.0*p->poissontime/p->itertime<<" %"<<endl;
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
        
    volumelog(p);
    
    p->gctime=0.0;
    p->xtime=0.0;
	p->reinitime=0.0;
	p->wavecalctime=0.0;
	p->field4time=0.0;
    p->fbtime=0.0;
    p->matrixtime=0.0;
    p->poissontime=0.0;
    
    // 6DOF step profile every 100 steps (collective: every rank has the same count)
    if(p->X10>0 && p->count%100==0)
    sixdof_prof::report(p,pgc,false);

    // checkpoint on any decomposition (P 48), rebalance on the measured load (G 46): after the logs of the
    // step, so that a restart cuts them back behind this step (reefckpt_open)
    ckpt().step();
	
    stop(p,a,pgc);
	}

	// 6DOF step profile: the steps since the last report
	if(p->X10>0)
	sixdof_prof::report(p,pgc,true);
	
	// the state at the end of the run (N 45, N 41, S 19), unless the last step wrote it: before the
	// checkpoint, which keeps the output counters
	pprint->print_end(p,d,pgc,pflow,pnhfturb,psed);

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
	cout<<endl;

    mainlogout.close();
    maxlogout.close();
    vollogout.close();
    solvlogout.close();
	}

    // the wave generation by rank (relaxation zone, B 98 2): collective
    if(p->B90>0 && p->B98==2 && p->mpi_size>1)
    nhflow_rankprof::report(p,pgc);

    preg->nhflow_final(p,d,pgc);

    pgc->final();
}

