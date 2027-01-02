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

#include"sflow_f.h"
#include"lexer.h"
#include"fdm2D.h"
#include"sflow_ice.h"
#include"ghostcell.h"
#include"6DOF.h"
#include"iowave.h"
#ifdef REEF3D_USE_HYPRE
#include"hypre_struct2D.h"
#endif
#include"sflow_etimestep.h"
#include"sflow_eta.h"
#include"sflow_momentum.h"
#include"sflow_vtp_fsf.h"
#include"sflow_vtp_bed.h"
#include"sflow_turbulence.h"
#include"sflow_amr.h"
#include"lagoon_output.h"
#include"regression_dump.h"
#include"seastate_sflow.h"
#include"hydro_sflow.h"
#include<iostream>
#include<fstream>
#include<sys/stat.h>
#include<sys/types.h>
#include"runlog.h"
#include"reefckpt.h"
#include"reefrun_ckpt.h"
#include"hydro_core.h"
#include"hydro_couple.h"
#include"slide2D.h"
#include"sflow_level_file.h"
#include"sflow_memory.h"
#include"sflow_subgrid.h"
#include"sflow_structures.h"
#include"sflow_transport.h"
#include"nhflow_rankprof.h"
#include"coral/reef3d/coral_reef3d.h"

sflow_f::sflow_f(lexer *p, fdm2D *b, ghostcell* pgc, patchBC_interface *ppBC)
{
    pBC = ppBC;
    
	maxcoor(p,b,pgc);
}

sflow_f::~sflow_f()
{
    delete pcoral;
}

void sflow_f::start(lexer *p, fdm2D* b, ghostcell* pgc)
{	
    // REEF3D::HYDRO catchment model only (R 100 1): no hydrodynamics
    if(p->R100==1)
    {
        {
        hydro_core hc(p,pgc);
        hc.run(p,pgc);
        }
        pgc->final();
    }
	
	// logic
	logic(p,b,pgc);
	
	// ini
	ini(p,b,pgc);

    // REEF3D::SEASTATE coupling (A 750 1 in-process, A 750 2 remote waves on their own grid)
    if(p->A750==1 || p->A750==2)
    {
    b->wave = new seastate_sflow(p,b,pgc);
    b->wave->ini(p,b,pgc);

    // remote waves (A 750 2) on a multi-block grid: the wave fields of the blocks, then the set-up exchange
    if(pamr!=nullptr)
    b->wave->attach(p,b,pgc,pamr);
    }
	
	regression_dump rdump(p);
	rdump.sflow_ini(p,b,pgc);

    // SFLOW on a device (N 60): the state goes to the device, which runs the steps
    if(p->N60>0)
    device_ini(p,b,pgc);

    // REEF3D::CORAL (Z 40 1): the CORAL model of coral.txt, in step with the fluid time
    if(p->Z40>0)
    coral_ini(p,b,pgc);

    // the memory the set-up has freed back to the system (sflow_memory.h)
    sflow_malloc_trim();
	
	// Mainloop
    if(p->mpirank==0)
    cout<<"starting mainloop.SFLOW"<<endl;

    // wave generation by rank: the main loop only (not the initialisation)
    nhflow_rankprof::reset();

//-----------MAINLOOP SFLOW----------------------------
	while(p->count<p->N45 && p->simtime<p->N41 && p->sedtime<p->S19)
	{		
        // SFLOW on a device (N 60): the step of the device (sflow_f_device.cpp)
        if(pdev!=nullptr)
        {
        device_step(p,b,pgc,rdump);
        continue;
        }

        ++p->count;
        starttime=pgc->timer();

        // REEF3D::HYDRO coupled (R 100 2): the catchment step and the exchange when due, the step ends on the next exchange
        if(pcpl!=nullptr)
        pcpl->step(p,b,pgc);

        screen_step(p);

        pflow->wavegen_2D_precalc(p,b,pgc);

        // REEF3D::SEASTATE: wave step and wave forcing (A 750 1)
        if(b->wave!=nullptr)
        b->wave->start(p,b,pgc);

        // REEF3D::HYDRO: rain and point sources of the step (with the mesh refinement or multi-block grids: of all grids)
        if(b->hydro!=nullptr)
        {
            if(pamr!=nullptr)
            pamr->hydro_prepare(p,b,pgc);
            else
            b->hydro->prepare(p,b,pgc);
        }

        // ice floes (A 380): their state and footprints at t^n
        if(b->ice!=nullptr)
        b->ice->prestep(p,b,pgc);

        // momentum and free surface step
		double temptime=pgc->timer();
		pmom->start(p,b,pgc);
		double mtime=pgc->timer()-temptime;

        // REEF3D::HYDRO: evaporation, infiltration and abstraction after the continuity of the step
        if(b->hydro!=nullptr)
        {
        double qin,qout;
        if(pmom->boundary_flow(qin,qout))
        b->hydro->boundary(qin,qout);

            if(pamr!=nullptr)
            pamr->hydro_sinks(p,b,pgc);
            else
            b->hydro->sinks(p,b,pgc);

        pmom->water_column(p,b);
        }

        // ice floes: contact, breaking, output
        if(b->ice!=nullptr)
        b->ice->poststep(p,b,pgc);

        // turbulence
        pturb->start(p,b,pgc,pdiff,psolv,pflow);

        // A 260 1/2 with mesh refinement: the models of the patches (sflow_amr_turb.cpp)
        if(pamr!=nullptr)
        pamr->turb_step(p,b,pgc);
        
        breaking_count(p,b,pgc);

        // transport of substances, water quality, mud (A 245)
        if(b->trans!=nullptr)
        b->trans->start(p,b,pgc);

        // sediment transport
        psed->start_sflow(p,b,pgc,pflow,b->P,b->Q);

        // two-layer landslide (W 150): the slide over the step, the bed of the water z_b + h_s
        if(b->slide!=nullptr)
        b->slide->start(p,b,pgc);

        // F 74: the blocks released in this step leave the bed and join the water column
        if(prelease!=nullptr)
        prelease->step(p,b,pgc);

        pfsf->depth_update(p,b,pgc,b->WL);

        // timesave
        pturb->ktimesave(p,b,pgc);
        pturb->etimesave(p,b,pgc);

		
        p->simtime+=p->dt;

        // ship waves (X 10 3): the loads on the hull and its squat
        if(pamr!=nullptr)
        pamr->ship_loads(p,pgc);

        p6dof->sflow_step_end(p,b,pgc);

        // REEF3D::CORAL (Z 40): structural model to simtime, the end of the step (the ship of X 10 3 may have taken it there)
        if(pcoral!=nullptr)
        pcoral->step_to(p,p->simtime);

        // REEF3D::HYDRO: volume budget at the end of the step
        if(b->hydro!=nullptr)
        b->hydro->budget(p,b,pgc);

        // time step of the next step
        ptime->start(p,b,pgc);

        if(b->hydro!=nullptr)
        b->hydro->timestep(p,b,pgc);

        if(b->ice!=nullptr)
        b->ice->timestep(p,b,pgc);

        // two-layer landslide (W 150): at most W 159 slide sub-steps per water step
        if(b->slide!=nullptr && p->N48>0)
        p->dt = MIN(p->dt, b->slide->dt_cap(p,pgc));
        
        // X 10 3: a ship on external dynamics in the semi-implicit step (sixdof_sflow::ext_dt)
        if(p->N48>0)
        p->dt = MIN(p->dt, p6dof->sflow_dt_cap());

        if(pamr!=nullptr)
        pamr->timestep(p,b,pgc);

        // printer
		double printstart=pgc->timer();

        if(pamr!=nullptr)
        pamr->print(p,b,pgc);
        
        pprint->start(p,b,pgc,pflow,pturb,psed);
		pprintbed->start(p,b,pgc,psed);
        lagoon_output::poll_all(p,pgc);  // outputs of the LAGOON store written by now (P 18)
        rdump.sflow_step(p,b,pgc);
		
		p->printouttime=pgc->timer()-printstart;

        // the step and the wave generation of this rank (screen_timing resets wavecalctime)
        nhflow_rankprof::step_end(pgc->timer()-starttime,p->wavecalctime);

        screen_timing(p,pgc,mtime);

        emergency_stop(p,b,pgc);

        // checkpoint on any decomposition (P 48), rebalance on the measured load (G 46): the state at the
        // end of the step
        ckpt(p,b,pgc).step();
	}

    // SFLOW on a device (N 60): where the time went
    if(pdev!=nullptr)
    device_end(p);

	// the state at the end of the run (N 45, N 41, S 19), unless the last step wrote it: before the
	// checkpoint, which keeps the output counters
	pprint->print_end(p,b,pgc,pturb,psed);
	pprintbed->print_end(p,b,pgc,psed);

	// the maxima of the run (P 112, P 115)
	pprint->finish(p,b,pgc);

	// subgrid bathymetry (A 237 1): the water depth on its raster
	if(b->sg!=nullptr)
	{
	if(pamr!=nullptr)
	pamr->sub_finish(p,pgc);

	else
	b->sg->finish(p,pgc,{{p,b}},[](int,int,int) {return true;});
	}

	if(b->struc!=nullptr)
	b->struc->flush();

	if(b->trans!=nullptr)
	b->trans->flush();

	// a checkpoint at the end of the run (P 48): it can be continued with a later end (I 45 1)
	ckpt(p,b,pgc).finish();

	// the last outputs of the LAGOON store are counted (P 18)
	lagoon_output::finish_all(p,pgc);

	if(p->mpirank==0)
	{
	cout<<endl<<"******************************"<<endl<<endl;

	if(p->plog)
	p->plog->end(p,"finished");

	cout<<"modelled time: "<<p->simtime<<endl;
	cout << endl;
	}
    
    // the wave generation by rank (relaxation zone, B 98 2): collective
    if(pdev==nullptr && p->B90>0 && p->B98==2 && p->mpi_size>1)
    nhflow_rankprof::report(p,pgc,"SFLOW");

    rdump.sflow_final(p,b,pgc);

    if(pcpl!=nullptr)
    pcpl->final(p,b,pgc);
    
    pgc->final();
	
}

void sflow_f::screen_step(lexer *p)
{
    if(p->mpirank==0 && (p->count%p->P12==0))
    {
    cout<<"------------------------------------"<<endl;
    cout<<p->count<<endl;

    cout<<"simtime: "<<p->simtime<<endl;
    cout<<"timestep: "<<p->dt<<endl;

    if(p->B90>0)
    cout<<"t/T: "<<p->simtime/p->wT<<endl;
    }
}

void sflow_f::breaking_count(lexer *p, fdm2D* b, ghostcell* pgc)
{
    // breaking cells of the step: into breaking_print for the output, counted on the screen
    int count=0;
    SLICELOOP4
    if(b->breaking(i,j)>0)
    {
    b->breaking_print(i,j)=1;
    ++count;
    }
    pgc->gcsl_start4(p,b->breaking_print,1);

    count=pgc->globalisum(count);

    if(p->mpirank==0 && (p->count%p->P12==0))
    cout<<"breaking: "<<count<<endl;

    // A 248 0: the breaking flags are not kept to the next step
    if(p->A248==0)
    SLICELOOP4
    b->breaking(i,j)=0;
}

void sflow_f::screen_timing(lexer *p, ghostcell* pgc, double mtime)
{
    // timers of the step on the screen and in the main log, then reset for the next step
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
        cout<<"mtime: "<<setprecision(3)<<mtime<<endl;
        if(p->X10>0)
        cout<<"fbtime: "<<setprecision(3)<<p->fbtime<<endl;
        cout<<"wavegentime: "<<setprecision(3)<<p->wavecalctime<<endl;
        cout<<"printouttime: "<<setprecision(3)<<p->printouttime<<endl;
        cout<<"gctime: "<<setprecision(3)<<p->gctime<<"\t average gctime: "<<setprecision(3)<<p->gcmeantime<<endl;
        cout<<"Xtime: "<<setprecision(3)<<p->xtime<<"\t average Xtime: "<<setprecision(3)<<p->Xmeantime<<endl;
        cout<<"total time: "<<setprecision(6)<<p->totaltime<<"   average time: "<<setprecision(3)<<p->meantime<<endl;
        cout<<"timer per step: "<<setprecision(3)<<p->itertime<<endl;
        }

    mainlog(p);
    }

    p->gctime=0.0;
    p->xtime=0.0;
    p->reinitime=0.0;
    p->wavecalctime=0.0;
    p->lsmtime=0.0;
    p->printouttime=0.0;
    p->fbtime=0.0;
}

void sflow_f::emergency_stop(lexer *p, fdm2D* b, ghostcell* pgc)
{
    // velocities above N 61 or NaN, or a linear solver that broke down: the state is written and the run stops
    p->solver_error = pgc->globalimax(p->solver_error);

    if(p->umax>p->N61 || p->vmax>p->N61 || p->umax!=p->umax || p->vmax!=p->vmax)
    {
        if(p->mpirank==0)
        cout<<endl<<"EMERGENCY STOP  --  velocities exceeding critical value N 61"<<endl<<endl;

        pprint->print2D(p,b,pgc,pturb,psed);

    pgc->final(true);
    }

    if(p->solver_error>=1)
    {
        if(p->mpirank==0)
        cout<<endl<<"!!! EMERGENCY STOP  --  linear solver broke down (NaN in the system or the solution)!  !!!     "<<p->solver_error<<endl<<endl;

        pprint->print2D(p,b,pgc,pturb,psed);

    pgc->final(true);
    }
}

void sflow_f::log_ini(lexer *p)
{

	// Create Folder
	if(p->mpirank==0)
	mkdir("./REEF3D_SFLOW_Log",0777);

    if(p->mpirank==0)
    {
    if(reefckpt_open(mainlogout,"./REEF3D_SFLOW_Log/REEF3D_SFLOW_mainlog.dat",p->I45))   // I 45: continued
    {
    mainlogout<<"number of cells:  "<<p->cellnumtot2D<<endl;
    mainlogout<<"#iteration \t #timestep \t #simtime \t #itertime \t #piter \t #ptime \t #Inflow \t #Outflow "<<endl;
    }
    }    
}

void sflow_f::mainlog(lexer *p)
{
	 if(p->count%p->P12==0)
	 {
     mainlogout<<fixed<<p->count<<" \t "<<setprecision(5)<<p->dt<<" \t "<<setprecision(5)<<p->simtime<<" \t ";
	 mainlogout<<fixed<<setprecision(4)<<p->itertime<<" \t ";
	 mainlogout<<p->poissoniter<<" \t "<<setprecision(4)<<p->poissontime<<" \t ";
      mainlogout<<fixed<<setprecision(6)<<p->Qi<<" \t "<<setprecision(6)<<p->Qo<<" \t ";
	 mainlogout<<endl;
	 }
}

