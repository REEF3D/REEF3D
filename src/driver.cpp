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

#include"driver.h"
#include"outflow_level.h"
#include"nhflow_memory.h"
#include"nhflow_device_runner.h"
#include"regression_dump.h"
#include"ghostcell.h"
#include"fdm.h"
#include"fdm2D.h"
#include"fdm_fnpf.h"
#include"fnpf.h"
#include"fdm_nhf.h"
#include"lexer.h"
#include"waves_header.h"
#include"patchBC.h"
#include"runlog.h"
#include"reefckpt.h"
#include"seastate_f.h"
#include"met_provider.h"
#include"cfd_amr.h"
#include"pic.h"
#include"reefcouple.h"
#include"seastate_remote.h"
#include"coral/reef3d/coral_reef3d.h"
#include"nhflow_convection.h"
#include"nhflow_thinbody.h"
#include"nhflow_momentum.h"
#include"coral/reef3d/coral_fluid_sampler.h"
#include"surfer_coupling.h"
#include"fnpf_amr.h"
#include"gpu_filler.h"

driver::driver(int& argc, char **argv)
{
	p = new lexer;
	pgc = new ghostcell(argc,argv,p);

	if(p->mpirank==0)
    {
    cout<<endl<<"REEF3D (c) 2008-2027 Hans Bihs"<<endl;
    sprintf(version,"v_270102");
    cout<<endl<<":: Open-Source Hydrodynamics" <<endl;
    cout<<endl<<version<<endl;
    cout<<endl<<"github branch: "<<BRANCH<<endl;
    cout<<endl<<"github version: "<<VERSION<<endl;
    }

    pgc->mpi_check(p);
    
	p->lexer_read(pgc);
    
    // coupled run (several models in one MPI job): roles and intercommunicators
    reefcouple::roles(p,pgc);

    // SEASTATE remote waves (A 750 2): host and wave model
    seastate_remote::roles(p,pgc);
    
    p->vellast();

    // I 45 <count>: the restart from REEF3D_Checkpoint/<count> instead of the latest
    reefckpt::restart_from(p->I45_count);

    // a restart: the sizes of the outputs at its checkpoint (the outputs are cut back to them when opened)
    if(p->I45==1)
    reefckpt_outputs_restart();
    
	pgc->gc_ini(p);
    pgc->gcx_ini(p);
    
    p->gridini(pgc);
    patchBC_logic();

    // run log: REEF3D_Case/REEF3D_<SOLVER>_run.jsonl (rank 0 writes)
    p->plog = new runlog(p,VERSION);

    // Metal: launches in the gaps of the GPU keep its clock up (rank 0 launches the work of all models)
    if(p->mpirank==0)
    gpu_filler::enable();

    if(p->mpirank==0)
    {
    if(p->A10==2)
    cout<<endl<<"REEF3D::SFLOW" <<endl<<endl;

    if(p->A10==3)
    cout<<endl<<"REEF3D::FNPF" <<endl<<endl;

    if(p->A10==5)
    cout<<endl<<"REEF3D::NHFLOW"<<endl<<endl;

    if(p->A10==6)
    cout<<endl<<"REEF3D::CFD" <<endl<<endl;

    if(p->A10==7)
    cout<<endl<<"REEF3D::SEASTATE" <<endl<<endl;

    // F 64: the level at the outflow goes to F 62 within a time (outflow_level.h); before a number of iterations
    if(p->F64>0.0 && p->F62>-1.0e19 && (p->A10==2 || p->A10==5 || p->A10==6))
    {
        if(p->F60>-1.0e19)
        cout<<"F 64: the water level at the outflow from "<<p->F60<<" m (F 60) to "<<p->F62<<" m (F 62) in the first "<<p->F64<<" s"<<endl;

        if(p->F60>-1.0e19 && p->F64>p->N41-p->I50)
        cout<<"!!! F 64 "<<p->F64<<" s is longer than the run (N 41 "<<p->N41<<" s): F 64 is a time in seconds, no longer a number of iterations !!!"<<endl;

        if(p->F60<=-1.0e19)
        cout<<"!!! F 64 needs the level at the start, F 60: without it the level at the outflow is "<<p->F62<<" m (F 62) at once !!!"<<endl;

        cout<<endl;
    }

    // B 77 5: the long waves leave at the outflow (outflow_level.h)
    if(p->B77==5)
    {
        if(outflow_open(p))
        cout<<"B 77 5: outflow open for long waves, water level "<<p->F62<<" m (F 62) at the discharge "<<p->W10<<" m^3/s (W 10)"<<endl<<endl;

        else
        cout<<"!!! B 77 5 is for NHFLOW, SFLOW and CFD with a constant discharge (B 60 1, W 10) and the level F 62 (F 50 2; SFLOW: on one grid, no G 1, G 54, A 237; CFD: level set F 30): not used here !!!"<<endl<<endl;
    }
    }

    // periodic sides (DIVEMesh C 21, C 22) of the models on the free surface: the fields of a water column cross them only
    // between subdomains (gcslparax), not on one, and only with the exchange lists of DIVEMesh for them
    if(p->A10==2 || p->A10==3 || p->A10==5 || p->A10==7)
    {
        const int per[2] = {p->periodic1,p->gknoy>1 ? p->periodic2 : 0};

        for(int q=0;q<2;++q)
        if(per[q]>0)
        {
            const bool edge = q==0 ? p->origin_i==0 : p->origin_j==0;
            const int lists = pgc->globalisum(edge ? (q==0 ? p->gcslpara1_count : p->gcslpara3_count) : 0);

            if(p->mpirank==0 && per[q]==1)
            cout<<"!!! periodic sides in "<<(q==0 ? "x" : "y")<<" on one subdomain: a wall for the water level, waves are reflected. At least two"
                <<" subdomains in this direction are needed (DIVEMesh M 10 2, M 20 3, M 30 "<<(q==0 ? "2 1 1" : "1 2 1")<<") !!!"<<endl<<endl;

            if(p->mpirank==0 && per[q]>1 && lists==0)
            cout<<"!!! periodic sides in "<<(q==0 ? "x" : "y")<<": no exchange lists for the water level in the grid files, a wall there: the grid is"
                <<" from an older DIVEMesh !!!"<<endl<<endl;
        }
    }

    // PTF (A 10 4) was removed
    if(p->A10==4)
    {
        if(p->mpirank==0)
        cout<<endl<<"A 10 4: REEF3D::PTF has been removed, use REEF3D::FNPF (A 10 3) or REEF3D::CFD (A 10 6)."<<endl<<endl;

        pgc->final(true);
    }

    // DEM (E 10): only CFD and NHFLOW have it, the others ran on without the particles and without a word
    if(p->E10>0 && p->A10!=5 && p->A10!=6)
    {
        if(p->mpirank==0)
        cout<<endl<<"E 10: REEF3D::DEM works with REEF3D::CFD (A 10 6) and REEF3D::NHFLOW (A 10 5) only."<<endl<<endl;

        pgc->final(true);
    }

    // atmospheric forcing (W 200): input checks for every model
    met_provider::check(p,pgc);

    // checkpoints (P 48): a case they do not cover says so now, not only at the first checkpoint (reefrun_ckpt)
    if((p->A10==3 || p->A10==5 || p->A10==6) && (p->P48>0 || p->P48_dt>0.0))
    ckpt();

// 2D Framework - SFLOW
    if(p->A10==2)
    {
        p->flagini2D();
        p->gridini2D();
        makegrid2D(p,pgc);
        pBC->patchBC_ini(p,pgc);
        sflow_driver();
    }

// 2D Framework - SEASTATE
    if(p->A10==7)
    {
        p->flagini2D();
        p->gridini2D();
        makegrid2D(p,pgc);
        seastate_driver();
    }

// 3D Framework
    // sigma grid - FNPF
    if(p->A10==3)
    {
        p->flagini();
        pgc->flagfield(p);
        makegrid_sigma(p,pgc);
        makegrid2D_basic(p,pgc);

        fnpf_driver();
    }

    // sigma grid - NHFLOW
    if(p->A10==5)
    {
        BASELOOP
        if(p->flagslice4[IJ]<0)
        p->flag4[IJK]=-10;

        p->flagini();
        pgc->flagfield(p);
        makegrid_sigma(p,pgc);
        makegrid2D(p,pgc);
        pBC->patchBC_ini(p,pgc);

        nhflow_driver();
    }

    // fixed grid - CFD
    if(p->A10==6)
    {
        p->flagini();
        pgc->flagfield(p);
        makegrid(p,pgc);
        makegrid2D(p,pgc);

        cfd_driver();
    }
}

void driver::sflow_driver()
{
    if(p->mpirank==0)
	cout<<"initialize fdm"<<endl;

    b=new fdm2D(p);
    bb=b;
    
    pgc->fdm2D_update(b);

    psflow = new sflow_f(p,b,pgc,pBC);

    makegrid2D_cds(p,pgc,b);

    // the boundary lists of the 3D grid and the sigma heights are read by the grid set-up only (lexer_gridini.cpp)
    p->gridfree_sflow();

    // Start SFLOW
	psflow->start(p,b,pgc);
}

void driver::seastate_driver()
{
    // 2D grid set-up of SFLOW without the SFLOW fdm (makegrid2D_cds)
    p->flagini2D();
    p->gridini2D();
    pgc->sizeS_update(p);

    // remote waves (A 750 2): driven by the host model of the MPI job (seastate_remote)
    if(p->A750==2)
    {
    seastate_remote_wave *pr = new seastate_remote_wave(p);
    pr->run(p,pgc);
    return;
    }

    pseastate = new seastate_f(p,pgc);

    // Start SEASTATE
    pseastate->start(p,pgc);
}

void driver::fnpf_driver()
{
    if(p->mpirank==0)
	cout<<"initialize fdm"<<endl;

    p->grid2Dsize();

    c=new fdm_fnpf(p);

    pgc->fdm_fnpf_update(c);

    makegrid_sigma_cds(p,pgc);

    logic_fnpf();

    driver_ini_fnpf();

    preg = new regression_dump(p);
    preg->fnpf_ini(p,c,pgc);

    coral_ini();
    
    // the 3D flags only the grid set-up reads (CFD velocity and solid forcing flags) are given back;
    // kept with mesh refinement, floating bodies and CORAL, which build or move geometry later
    if(pfamr==nullptr && p->X10==0 && pcoral==nullptr)
    p->flagfree_fnpf();
    
    // ZSN/ZSP (the heights of the sigma nodes and cells): read in the time steps only by floating
    // bodies (X 10), velocity probes (P 65, P 66), kinematics and forces (P 85, P 88), Dirichlet wave
    // generation and the active beach (B 98, B 99 > 2), mesh refinement and the ice; otherwise given
    // back after the initialisation (fivec_relax, I 30 0) and no longer filled by sigma_update
    if(pfamr==nullptr && pcoral==nullptr && p->X10==0 && p->P65==0 && p->P66==0 && p->P85==0 && p->P88==0
    && p->P140==0 && p->B98<=2 && p->B99<=2 && p->A380==0)
    {
    p->del_Darray(p->ZSN,p->imax*p->jmax*(p->kmax+1));
    p->del_Darray(p->ZSP,p->imax*p->jmax*p->kmax);
    }

    // Start MAINLOOP
    loop_fnpf();
}

void driver::nhflow_driver()
{
    if(p->mpirank==0)
	cout<<"initialize fdm"<<endl;

	d=new fdm_nhf(p);

    pgc->fdm_nhf_update(d);

    makegrid_sigma_cds(p,pgc);

    logic_nhflow();

    driver_ini_nhflow();

    preg = new regression_dump(p);
    preg->nhflow_ini(p,d,pgc);

    coral_ini();

    // surfers on the waves (Z 60)
    if(p->Z60>0)
    psurf = new surfer_coupling(p,pgc);

    // NHFLOW on a device (N 60): the device takes the momentum step and the time step control (nhflow_device_runner.h);
    // a case it cannot run stays on the CPU step
    if(nhflow_device_runner::wanted(p))
    nhflow_device_runner::create(p,d,pgc,pnhfmom,pnhfstep,pflow,preg,pnhfturb,pnhfamr);

    // the semi-implicit NHFLOW (A 510 11-13) after the initialisation: with the one-step predictor (A 510 11) on one
    // Cartesian grid, without mesh refinement, CORAL, floating bodies, sediment and DEM, the 3D flags only the grid
    // set-up reads are given back (lexer::flagfree_nhflow_si); always the zero pages of the fields (nhflow_memory.h)
    if(p->A534==1)
    {
        if(p->A510==1 && !nhflow_hll_faces(p) && pnhfamr==nullptr && pcoral==nullptr && p->X10==0 && p->S10==0
        && p->E10==0)
        p->flagfree_nhflow_si();

        nhflow_memory_trim(p,d,pgc);
    }

    // Start MAINLOOP
    loop_nhflow();
}

void driver::cfd_driver()
{
    if(p->mpirank==0)
	cout<<"initialize fdm "<<endl;

    a=new fdm(p);

	aa=a;
    pgc->fdm_update(a);

    logic_cfd();

    driver_ini_cfd();

    // mesh refinement (G 1 > 0): patches from the boxes G 15, initialised from level 0
    if(cfd_amr::scope(p,pgc))
    {
        pcfdamr = new cfd_amr(p,a,pgc,pmom,ppress,ppois,pflow,pvrans,pfsi,pini,pturb,p6dof);
        pcfdamr->scalar_objects(pheat,pconc);
        pcfdamr->ini(p,a,pgc);
        ppic->refinement(p,a,pgc,pcfdamr);
        pprint->amr_probes(pcfdamr);
    }

    // restart from the latest checkpoint (I 45 1): the state at the end of its step
    if(p->I45==1)
    ckpt_read();

    preg = new regression_dump(p);
    preg->cfd_ini(p,a,pgc,pturb,pconc);

    coral_ini();

    // Start MAINLOOP
    loop_cfd(a);
}

// REEF3D::CORAL (Z 40 1): the CORAL model of coral.txt, in step with the fluid time
void driver::coral_ini()
{
    if(p->Z40>0)
    {
        pcoral = new coral_reef3d(p,pgc);
        
        // the fluid at points for CORAL's sampled wave kinematics (fluid_kinematics)
        if(p->A10==3)
        pcoral->set_sampler(new coral_sampler_fnpf(p,c,pgc,pfamr));
        
        if(p->A10==5)
        pcoral->set_sampler(new coral_sampler_nhflow(p,d,[this](const std::vector<double> &xyz)
        {
            // NHFLOW on a device (N 60): the water around the points from the device
            if(pnhfstep->pdev!=nullptr)
            pnhfstep->pdev->points_host(p,d,pgc,xyz);
        }));
        
        if(p->A10==6)
        pcoral->set_sampler(new coral_sampler_cfd(p,a,pgc));
        
        // shells on the free surface (fluid_sheet)
        if(p->A10==3)
        pcoral->set_fnpf(p,c,pgc);
        
        // closed cages, bags and skirts as walls of the resolved water (wall)
        if(p->A10==5)
        pcoral->set_nhflow(d);
        
        // lines on the stones of REEF3D::DEM (rocks <name> fluid)
        if((p->A10==5 || p->A10==6) && p->E10>0)
        pcoral->set_dem(pdem);
        
        // restart from a checkpoint (I 45 1): the state of CORAL read with the fluid
        if(p->I45==1)
        {
        pcoral->restart(coral_ckpt);
        coral_ckpt.clear();
        }
        
        pcoral->ini(p,pgc);

        // the walls in the fluxes
        if(p->A10==5 && d->wall!=nullptr)
        pnhfconvec->set_hook(d->thinbody,0);
        
        // restart: the fields of the walls on the grid, now that they are there
        if(p->I45==1 && p->A10==5 && d->wall!=nullptr)
        {
            reefckpt ck;
            std::string msg;
            bool ok = ck.read_open(p,"",msg);
            if(ok)
            ckpt_walls([&](const char *n, char k, double *V)
            { ok = ck.has(n) && (k=='S' ? ck.get_S(n,V) : (k=='F' ? ck.get_F(n,V) : ck.get_C(n,V))) && ok; },true);
            if(!ok)
            {
                if(p->mpirank==0)
                cout<<endl<<"!!! I 45: the checkpoint has no fields of the walls of coral.txt "<<msg<<" !!!"<<endl<<endl;
                pgc->final(true);
                exit(1);
            }
        }
        
        if(pcoral->walls_changed())
        pnhfmom->inidisc(p,d,pgc,pnhfsf);

        // the free surface lowered by the draft of the shells: sigma grid and boundary values again
        if(pcoral->sheet_changed())
        ppfsg->inidisc_step2(p,c,pgc,pflow,psolv);
    }
}

driver::~driver()
{
    delete pcoral;
}
