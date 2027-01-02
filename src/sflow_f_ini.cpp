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

#include"gcsl_side.h"
#include"sflow_f.h"
#include"ks_map.h"
#include"sflow_level_file.h"
#include"lexer.h"
#include"driver.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"iowave.h"
#ifdef REEF3D_USE_HYPRE
#include"hypre_struct2D.h"
#endif
#include"sflow_etimestep.h"
#include"sflow_eta.h"
#include"sflow_ice.h"
#include"sflow_potential.h"
#include"sflow_momentum.h"
#include"sflow_vtp_fsf.h"
#include"sflow_vtp_bed.h"
#include"6DOF_sflow.h"
#include"sflow_amr.h"
#include"hydro_sflow.h"
#include"hydro_couple.h"
#include"slide2D.h"
#include"sflow_subgrid.h"
#include"sflow_structures.h"
#include"sflow_vegetation.h"
#include"sflow_transport.h"
#include"reefrun_ckpt.h"

void sflow_f::ini(lexer *p, fdm2D* b, ghostcell* pgc)
{
    const int gcval_eta = 50 + p->F50;     // free surface boundary condition F 50 1-4: ghost-cell labels 51-54
    
    
    p->count=0;
	p->printcount=0;

    int count=0;
	p->pointnum2D=0;
	p->cellnum2D=0;
	p->polygon_sum=0;


    TPSLICELOOP
	{
	++count;
	++p->pointnum2D;
	b->nodeval(i,j)=count;
    }

	SLICEBASELOOP
	++p->polygon_sum;

	p->polygon_sum*=2;

	SLICELOOP4
	++p->cellnum2D;

    p->cellnumtot2D=pgc->globallsum(p->cellnum2D);


    if(p->mpirank==0)
    cout<<"number of cells: "<<p->cellnumtot2D<<endl;


    if(p->mpirank==0)
    cout<<"starting driver_ini"<<endl;

    ptime->ini(p,b,pgc);
    
    
    // bed ini
	ILOOP
    JLOOP
	b->bed(i,j) = p->bed[IJ];
    
    ILOOP
    JLOOP
	b->solidbed(i,j) = p->solidbed[IJ];

    ILOOP
    JLOOP
	b->topobed(i,j) = p->topobed[IJ];


    pgc->gcsl_start4(p,b->bed,50);
    pgc->gcsl_start4(p,b->solidbed,50);
    pgc->gcsl_start4(p,b->topobed,50);

    
    // multi-block grid: the sweeps over all blocks (sflow_amr::bed_sweeps), below over the native grid
    const bool mbsweep = (p->geo_mb>0 && p->A209>0 && pamr!=nullptr);
    const int nsweep = mbsweep ? 0 : p->A209;

    if(mbsweep)
    {
    pamr->bed_sweeps(p,b->bed,true);

    SLICELOOP4
    b->bed0(i,j) = b->bed(i,j);

    pgc->gcsl_start4(p,b->bed,50);
    }

	for(int qn=0; qn<nsweep;++qn)
    {
    // the sweep from the old values (a copy with the ghost cells): in place the bed depended on the direction of the
    // loops and on the ranks (1 against 2 ranks: eta differed by 1e-4 m after 30 s in a basin with beach and island)
    slice4 bs(p);

    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    bs(ii,jj) = b->bed(ii,jj);

	SLICELOOP4
    {
    // (one cell in y: the y neighbours are the cell itself, the value of its Neumann ghost cells)
    const int js = (p->j_dir==1) ? j-1 : j, jn = (p->j_dir==1) ? j+1 : j;
	b->bed(i,j) = b->bed0(i,j) = 0.5*bs(i,j) + 0.125*(bs(i-1,j) + bs(i+1,j) + bs(i,js) + bs(i,jn));
    }
    
    pgc->gcsl_start4(p,b->bed,50);
    }
    
    // sediment transport (S 10): the bed of the flow is the bed of the sediment, max(erodible bed, solids)
    // (sediment_f::ini_sflow, update_sflow). It is set here, before the water depth, the wet cells and the
    // inflow are initialised with it, and the erodible bed takes the sweeps A 209 of the flow bed. Before,
    // the sediment replaced the smoothed bed by the unsmoothed one after the water depth was set: the still
    // water surface started with the difference of the two beds.
    if(p->S10>0)
    {
        if(mbsweep)
        {
        pamr->bed_sweeps(p,b->topobed,false);
        pgc->gcsl_start4(p,b->topobed,50);
        }

        for(int qn=0; qn<nsweep;++qn)
        {
        // the sweep from the old values (Jacobi), as the flow bed above: in place a symmetric bed came out
        // asymmetric, and the bed depended on the number of ranks
        slice4 ts(p);

        for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
        for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
        ts(ii,jj) = b->topobed(ii,jj);

        SLICELOOP4
        {
        const int js = (p->j_dir==1) ? j-1 : j, jn = (p->j_dir==1) ? j+1 : j;
        b->topobed(i,j) = 0.5*ts(i,j) + 0.125*(ts(i-1,j) + ts(i+1,j) + ts(i,js) + ts(i,jn));
        }
        
        pgc->gcsl_start4(p,b->topobed,50);
        }
    }

    // fine bed of the mesh refinement (G 60 1): the level-0 cells inside a tile of amr-bed.dat take the mean of their
    // samples (sflow_amr_bed.cpp), after the sweeps A 209; with S 10 as the erodible bed
    sflow_amr::fbed_level0(p,b,pgc);

    if(p->S10>0)
    {
        SLICELOOP4
        b->bed(i,j) = b->bed0(i,j) = MAX(b->topobed(i,j),b->solidbed(i,j));
        
        pgc->gcsl_start4(p,b->bed,50);
    }
    

    // subgrid bathymetry (A 237 1): the bed of the cells is the mean of the raster in them
    if(sflow_subgrid::on(p))
    b->sg = new sflow_subgrid(p,b,pgc);

    // two-layer landslide (W 150): the initial slide on the bed, the bed of the water z_b + h_s
    if(p->W150>0)
    {
    b->slide = new slide2D(p,b,pgc);
    b->slide->ini(p,b,pgc);

    if(p->N48>0)
    p->dt = MIN(p->dt, b->slide->dt_cap(p,pgc));
    }

    // FSF ini
    ini_fsf(p,b,pgc);

    SLICELOOP4
    p->wet[IJ]=1;
    
    SLICELOOP1
    {
    b->wet1(i,j)=1;
    b->deep1(i,j)=1;
    }
    
    SLICELOOP2
    {
    b->wet2(i,j)=1;
    b->deep2(i,j)=1;
    }
    
    pgc->gcsl_start4Vint(p,p->wet,50);
    pgc->gcsl_start1int(p,b->wet1,50);
    pgc->gcsl_start2int(p,b->wet2,50);


    SLICELOOP4
    b->breaking(i,j)=0;

	pgc->gcsl_start4(p,b->depth,50);

	SLICELOOP4
	b->ws(i,j) = 0.0;


    pgc->gcsl_start4(p,b->eta_n,50);

    SLICELOOP4
	b->hp(i,j) = MAX(b->eta(i,j) + p->wd - b->bed(i,j),0.0);
    
    // water depth WL from eta
    ini_wl(p,b,pgc);

    pflow->ini2D(p,b,pgc);
    
    // A 246 4: the breaking masks (relaxation zones, open boundaries)
    if(pfsf!=nullptr)
    pfsf->breaking_zones(p,pflow);

    if(p->mpirank==0 && p->A246==2 && p->A212==1)
    cout<<"A 246 2 with the explicit diffusion A 212 1: the breaking viscosity A 250 up to the limit of the time step; all of it with A 212 2"<<endl;
    
    pgc->gcsl_start4(p,b->eta,gcval_eta);
    pgc->gcsl_start4(p,b->bed,50);
    
    ini_wl(p,b,pgc);
    
    // U,V ini in the relaxation zones
	pflow->um_relax(p,pgc,b->U,b->UH,b->WL);
	pflow->vm_relax(p,pgc,b->V,b->VH,b->WL);
    
    // potential flow ini: sets the cell-centred U,V directly (I 11 1)
    potflow->start(p,b,ppoissonsolv,pgc);
    
    // steady 1D river flow (F 65 2): velocities of the wet cells
    ini_river(p,b,pgc,1);
    
    // FSF ini
    ini_fsf_2(p,b,pgc);
    
    // 6DOF ini: ship-wave draft depresses eta (X 10 3, X 207 0); must precede ini_wl so WL, wet/dry and UH,VH follow
    // SFLOW on a device (N 60) with the ship pressure (X 10 3): the body computes its level set, draft and pressure in
    // a window around the hull from the start (sixdof_obj_2D::ship_window)
    if(p->N60>0 && p->X10==3)
    p6dof->sflow_window(p,true);

    p6dof->initialize(p, b, pgc);

    // ice floes (A 380): read, place at the equilibrium draft, depress eta under the footprints
    if(p->A380>0)
    {
    sflow_ice::check(p,pgc);
    b->ice = new sflow_ice(p,b,pgc);
    b->ice->ini(p,b,pgc);
    }

    pgc->gcsl_start4(p,b->eta,gcval_eta);
    
    ini_wl(p,b,pgc);
    
    // conserved variables UH,VH,WH and ghost cells
    pmom->ini(p,b,pgc);

    //roughness ini
    SLICELOOP4
    {
    b->ks(i,j) = p->B50;
    b->cl(i,j) = 0.0;
    }

    // B 58 1: the bed roughness from the map ./ks-map.dat (ks_map.h) at the cell centroids, as NHFLOW
    if(p->B58==1)
    {
    const ks_map &km = ks_map::get(p);
    SLICELOOP4
    b->ks(i,j) = km.at(p->XC2D[IJ],p->YC2D[IJ],p->B50);
    }
    
    // a roughness without bed friction (A 218 0): B 50 then acts only in the turbulence models and the sediment
    if(p->mpirank==0 && p->A218==0 && p->B50!=0.0001)
    cout<<"!!! B 50 "<<p->B50<<" is set but A 218 0: no bed friction (A 218 1: Manning, n = ks^(1/6)/20)"<<endl;

    pgc->gcsl_start4(p,b->ks,50);

    // REEF3D::HYDRO (R 10 - R 50): the level-0 object with the inputs of all grids (the patches and blocks: sflow_amr_hydro.cpp)
    if(hydro_sflow::active(p))
    {
        if(p->R130>0 && pamr!=nullptr)
        {
            if(p->mpirank==0)
            cout<<"!!! HYDRO: groundwater (R 130 1) with mesh refinement and multi-block grids is not available yet !!!"<<endl;
            pgc->final(true);
        }

        if((p->R120>0 || p->R100==2) && pamr!=nullptr && (p->G1>0 || p->geo_mb==0))
        {
            if(p->mpirank==0)
            cout<<"!!! HYDRO: the pipe network (R 120 1) and the catchment model (R 100 2) with mesh refinement are not available yet !!!"<<endl;
            pgc->final(true);
        }

    b->hydro = new hydro_sflow(p,b,pgc);
    b->hydro->ini(p,b,pgc);

        if(pamr==nullptr)
        b->hydro->sewer_ini(p,b,pgc,{{p,b}});

    b->hydro->ground_ini(p,b,pgc);
    }

    // REEF3D::HYDRO catchment model coupled with SFLOW (R 100 2): before a restart reads its state
    if(p->R100==2 && pamr==nullptr)
    {
    pcpl = new hydro_couple(p,b,pgc);
    pcpl->ini(p,b,pgc,{{p,b}});
    }

    // hydraulic structures (A 238 1): before a restart reads their state
    if(sflow_structures::on(p))
    b->struc = new sflow_structures(p,b,pgc);

    // vegetation (A 239 1)
    if(sflow_vegetation::on(p))
    b->veg = new sflow_vegetation(p,b,pgc);

    // transport of substances (A 245 1): before a restart reads their state
    if(sflow_transport::on(p))
    b->trans = new sflow_transport(p,b,pgc);

    //sediment ini
    psed->ini_sflow(p,b,pgc);
    
    // mesh refinement: patches from the initial level-0 state
    if(pamr!=nullptr)
    {
    pamr->ini(p,b,pgc);

    // REEF3D::HYDRO on a multi-block grid: the pipe network and the catchment model on the cells of all blocks
    if(b->hydro!=nullptr && (p->R120>0 || p->R100==2))
    {
        vector<pair<lexer*,fdm2D*>> grids;
        pamr->hydro_grids(p,pgc,grids);
        b->hydro->sewer_ini(p,b,pgc,grids);

        if(p->R100==2)
        {
        pcpl = new hydro_couple(p,b,pgc);
        pcpl->ini(p,b,pgc,grids);
        }

        // the water of all blocks at the start (hydro_sflow::ini has that of the native grid)
        b->hydro->Vstore0 = b->hydro->Vstore = pamr->hydro_storage(p,pgc);
        b->hydro->store0_leaf = true;
    }

    pprint->amr_columns(pamr);      // the wave gauges and probes on the finest grid
    pprintbed->rim = pamr->block_rim();
    pamr->max_attach(p,pprint->maxima());   // multi-block: the maxima of the run on the blocks (P 112, P 115)
    pamr->sed_attach(psed);
    pamr->timestep(p,b,pgc);
    if(p->I45!=1)
    pamr->print(p,b,pgc);
    }

    // checkpoints (P 48): a case they do not cover says so now, not only at the first checkpoint
    if(p->P48>0 || p->P48_dt>0.0)
    ckpt(p,b,pgc);

    // restart from the latest checkpoint (I 45 1): the state at the end of its step
    if(p->I45==1)
    ckpt(p,b,pgc).read();

    // print
    log_ini(p);
    if(p->I45!=1)
    {
    pprint->start(p,b,pgc,pflow,pturb,psed);
	pprintbed->start(p,b,pgc,psed);
    }
}

void sflow_f::ini_fsf(lexer *p, fdm2D* b, ghostcell* pgc)
{
    int istart,iend,jstart,jend;
    p->phimean = 0.0;
    p->phiout = 0.0; 
    
    // depth
    if(p->F60>-1.0e20)
    {
    p->phimean=p->F60;
    p->phiout=p->F60;
    p->wd=p->F60;
    }
    
    // river free-surface initialisation (F 65): reference level at the outflow when F 60 is not given
    if(p->F65>0 && p->F60<-1.0e19 && p->F62>-1.0e19)
    {
    p->phimean=p->F62;
    p->phiout=p->F62;
    p->wd=p->F62;
    }

    // eta plain
    SLICELOOP4
    b->eta(i,j)=0.0;

    // eta slope
    if(p->A251==1)
    SLICELOOP4
    b->eta(i,j)= -p->A251_val*(p->XP[IP]-p->global_xmin);

    // eta box area (curvilinear grid: the cells whose centroid lies in the box)
    if(p->geo_curv==1)
    for(int qn=0;qn<p->F72;++qn)
    {
        SLICELOOP4
        if(p->XC2D[IJ]>=p->F72_xs[qn] && p->XC2D[IJ]<p->F72_xe[qn] && p->YC2D[IJ]>=p->F72_ys[qn] && p->YC2D[IJ]<p->F72_ye[qn])
        b->eta(i,j) = p->F72_h[qn]-p->wd;
    }
    
    if(p->geo_curv==0)
    for(int qn=0;qn<p->F72;++qn)
    {
		istart = p->posc_i(p->F72_xs[qn]);
        iend = p->posc_i(p->F72_xe[qn]);

        jstart = p->posc_j(p->F72_ys[qn]);
        jend = p->posc_j(p->F72_ye[qn]);

        SLICELOOP4
        if(i>=istart && i<iend && j>=jstart && j<jend)
        b->eta(i,j) = p->F72_h[qn]-p->wd;
	}
    
    // F 73: the initial level from a file (a slide mass or lake from a terrain difference)
    if(p->F73>0)
    {
    if(p->F74>0 && prelease==nullptr)
    prelease = new sflow_release(p,pgc);
    
    sflow_level_file().start(p,b,pgc,prelease);
    }

    // river free-surface initialisation along the i-direction (F 65)
    ini_river(p,b,pgc,0);
    
    
    
    // ini hxy
    SLICELOOP1
    b->hx(i,j) = MAX(0.5*(b->eta(i+1,j)+b->eta(i,j)) + p->wd - 0.5*(b->bed(i+1,j)+b->bed(i,j)),0.0);
    
    SLICELOOP2
    b->hy(i,j) = MAX(0.5*(b->eta(i,j+1)+b->eta(i,j)) + p->wd - 0.5*(b->bed(i,j+1)+b->bed(i,j)),0.0);

        // fix inflow fsf
        for(n=0;n<p->gcslin_count;n++)
        {
        i=p->gcslin[n][0];
        j=p->gcslin[n][1];
        const gcsl_side sd(p->gcslin[n][3]);

            for(int q=1;q<=3;++q)
            {
            b->eta(sd.gi(i,q),sd.gj(j,q)) = p->F65>0 ? b->eta(i,j) : 0.0;
            b->hp(sd.gi(i,q),sd.gj(j,q))  = MAX(b->eta(sd.gi(i,q),sd.gj(j,q)) + p->wd - b->bed(i,j),0.0);
            }
        }
        
        // fix outflow fsf
        for(n=0;n<p->gcslout_count;n++)
        {
        i=p->gcslout[n][0];
        j=p->gcslout[n][1];
        const gcsl_side sd(p->gcslout[n][3]);

            for(int q=1;q<=3;++q)
            {
            b->eta(sd.gi(i,q),sd.gj(j,q)) = 0.0;
            b->hp(sd.gi(i,q),sd.gj(j,q))  = MAX(p->wd - b->bed(i,j),0.0);
            }
        }
    

        GCSL1LOOP
        {
        i = p->gcbsl1[n][0];
        j = p->gcbsl1[n][1];
                
        
            if(p->gcbsl1[n][4]==1)
            {
            const double wli = p->F65>0 ? b->eta(i,j) + p->wd : p->wd;
            b->hx(i-1,j) = MAX(wli - b->bed(i,j),0.0);
            b->hx(i-2,j) = MAX(wli - b->bed(i,j),0.0);
            b->hx(i-3,j) = MAX(wli - b->bed(i,j),0.0);
            }
            
            if(p->gcbsl1[n][4]==2)
            {
            b->hx(i+1,j) = MAX(p->wd - b->bed(i,j),0.0);
            b->hx(i+2,j) = MAX(p->wd - b->bed(i,j),0.0);
            b->hx(i+3,j) = MAX(p->wd - b->bed(i,j),0.0);
            }
        }

        GCSL2LOOP
        {
        i = p->gcbsl2[n][0];
        j = p->gcbsl2[n][1];

            if(p->gcbsl2[n][4]==1)
            {
            const double wli = p->F65>0 ? b->eta(i,j) + p->wd : p->wd;
            b->hy(i-1,j) = MAX(wli - b->bed(i,j),0.0);
            b->hy(i-2,j) = MAX(wli - b->bed(i,j),0.0);
            b->hy(i-3,j) = MAX(wli - b->bed(i,j),0.0);
            }
            
            if(p->gcbsl2[n][4]==2)
            {
            b->hy(i+1,j) = MAX(p->wd - b->bed(i,j),0.0);
            b->hy(i+2,j) = MAX(p->wd - b->bed(i,j),0.0);
            b->hy(i+3,j) = MAX(p->wd - b->bed(i,j),0.0);
            }
        }
        
        
    if(p->F61>-1.0e20)
    {
        GCSL1LOOP
        {
        i = p->gcbsl1[n][0];
        j = p->gcbsl1[n][1];
                
        
            if(p->gcbsl1[n][4]==1)
            {
            b->hx(i-1,j) = MAX(p->F61 - b->bed(i,j),0.0);
            b->hx(i-2,j) = MAX(p->F61 - b->bed(i,j),0.0);
            b->hx(i-3,j) = MAX(p->F61 - b->bed(i,j),0.0);
            }
        }

        GCSL2LOOP
        {
        i = p->gcbsl2[n][0];
        j = p->gcbsl2[n][1];

            if(p->gcbsl2[n][4]==1)
            {
            b->hy(i-1,j) = MAX(p->F61 - b->bed(i,j),0.0);
            b->hy(i-2,j) = MAX(p->F61 - b->bed(i,j),0.0);
            b->hy(i-3,j) = MAX(p->F61 - b->bed(i,j),0.0);
            }
        }
        
    }
    
    
    
    if(p->F62>-1.0e20 && p->F64<=0.0)
    {
        GCSL1LOOP
        {
        i = p->gcbsl1[n][0];
        j = p->gcbsl1[n][1];
                
            if(p->gcbsl1[n][4]==2)
            {
            b->hx(i+1,j) = MAX(p->F62 - b->bed(i,j),0.0);
            b->hx(i+2,j) = MAX(p->F62 - b->bed(i,j),0.0);
            b->hx(i+3,j) = MAX(p->F62 - b->bed(i,j),0.0);
            }
        }

        GCSL2LOOP
        {
        i = p->gcbsl2[n][0];
        j = p->gcbsl2[n][1];
            
            if(p->gcbsl2[n][4]==2)
            {
            b->hy(i+1,j) = MAX(p->F62 - b->bed(i,j),0.0);
            b->hy(i+2,j) = MAX(p->F62 - b->bed(i,j),0.0);
            b->hy(i+3,j) = MAX(p->F62 - b->bed(i,j),0.0);
            }
        }
        
        for(n=0;n<p->gcslout_count;n++)
        {
        i=p->gcslout[n][0];
        j=p->gcslout[n][1];
        const gcsl_side sd(p->gcslout[n][3]);
        
        b->eta(i,j) = p->F62-p->wd;
        b->hp(i,j)  = MAX(p->F62 - b->bed(i,j),0.0);
        
            for(int q=1;q<=3;++q)
            {
            b->eta(sd.gi(i,q),sd.gj(j,q)) = p->F62-p->wd;
            b->hp(sd.gi(i,q),sd.gj(j,q))  = MAX(p->F62 - b->bed(i,j),0.0);
            }
        }
    }
      
	ini_wl(p,b,pgc);
    
    const int gcval_eta = 50 + p->F50;     // free surface boundary condition F 50 1-4: ghost-cell labels 51-54
    
    pgc->gcsl_start1(p,b->hx,gcval_eta);    
	pgc->gcsl_start2(p,b->hy,gcval_eta);  

}

void sflow_f::ini_fsf_2(lexer *p, fdm2D* b, ghostcell* pgc)
{   
    const int gcval_eta = 50 + p->F50;     // free surface boundary condition F 50 1-4: ghost-cell labels 51-54
    
    // eta ini
	pflow->eta_relax(p,pgc,b->eta);
    pgc->gcsl_start4(p,b->eta,gcval_eta);

    // eta_n ini
    SLICELOOP4
    b->eta_n(i,j) = b->eta(i,j);
    
    pgc->gcsl_start4(p,b->eta_n,gcval_eta);
}

void sflow_f::ini_wl(lexer *p, fdm2D* b, ghostcell* pgc)
{   
    // still water depth and water column from eta
    SLICELOOP4
	b->depth(i,j) = p->wd - b->bed(i,j);
    
    pgc->gcsl_start4(p,b->depth,50);
    
    // subgrid bathymetry (A 237 1): the water in the cell below the level
    if(b->sg!=nullptr)
    {
    b->sg->set_datum(p->wd);
    b->sg->from_eta(p,b,pgc);
    pfsf->depth_update(p,b,pgc,b->WL);
    return;
    }
    
    SLICELOOP4
    b->WL(i,j) = MAX(b->eta(i,j) + b->depth(i,j), 0.0);
    
    pgc->gcsl_start4(p,b->WL,50);
    
    pfsf->depth_update(p,b,pgc,b->WL);
}
