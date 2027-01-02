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

#include"driver.h"
#include"cfd_amr.h"
#include"lexer.h"
#include"turb_single.h"
#include"ghostcell.h"
#include"freesurface_header.h"
#include"turbulence_header.h"
#include"momentum_header.h"
#include"pressure_header.h"
#include"fdm_header.h"
#include"sediment_header.h"
#include"convection_header.h"
#include"solver_header.h"
#include"field_header.h"
#include"heat_header.h"
#include"concentration_header.h"
#include"benchmark_header.h"
#include"6DOF_header.h"
#include"dem_header.h"
#include"fsi_interface.h"
#include"coral/reef3d/coral_strips.h"
#include"vrans_header.h"
#include"waves_header.h"
#include"pic_f.h"
#include"pic_air.h"
#include"pic_f_amr.h"
#include"pic_void.h"
#include"pic_gfm.h"

// stop for input options whose code was removed
static void removed_option(lexer *p, ghostcell *pgc, bool used, const char *msg)
{
    if(!used)
    return;

    if(p->mpirank==0)
    cout<<endl<<msg<<endl<<endl;

    pgc->final(true);
}

void driver::logic_cfd()
{
	makegrid_cds();
	pini = new initialize(p);

    if(p->mpirank==0)
	cout<<"starting ini"<<endl;
	pini->start(a,p,pgc);

	if(p->mpirank==0)
    cout<<"creating objects"<<endl;

    // removed options
    removed_option(p,pgc,p->N40==1,"N 40 1: the one-step scheme is N 40 5 now (N 40 6: with two projections).");
    removed_option(p,pgc,p->T10==12,"T 10 12: EARSM has been removed, use T 10 2 (k-omega; the EARSM stresses were not coupled to the momentum equations).");
    removed_option(p,pgc,p->F80==1 || p->F80==3,"F 80 1/3: VOF_AB and VOF_RK3 have been removed, use F 80 4 (PLIC) or the level set (F 30).");
    removed_option(p,pgc,p->F85>=51 && p->F85<=53,"F 85 51/52/53: HRIC, HRIC_mod and CICSAM have been removed.");

    // VOF PLIC (F 80 4): momentum schemes that transport the volume fraction, and the interface normal
    removed_option(p,pgc,p->F80==4 && !(p->N40==3 || p->N40==23 || p->N40==33 || p->N40==12 || p->N40==13),"F 80 4: VOF PLIC needs N 40 3, 23 (VOF in the Runge-Kutta stages), 33 (conservative momentum), 12 or 13 (VOF once per time step).");
    removed_option(p,pgc,p->F80==4 && (p->F88<4 || p->F88>14),"F 88: unknown interface normal for VOF PLIC; use 4 (Youngs), 5 (least squares), 6 (WENO), 8 (mass centre), 9-12 (2D: ELVIRA, centred columns, mixed Youngs-centred) or 13, 14 (3D centred columns).");

    // F 88 9-12 give normals in the x-z plane only (ny = 0)
    if(p->F80==4 && p->j_dir==1 && p->F88>=9 && p->F88<=12)
    {
        if(p->mpirank==0)
        cout<<"F 88 "<<p->F88<<" is a 2D interface normal (ny = 0): F 88 13 (3D centred columns) used for this 3D run"<<endl;

        p->F88=13;
    }
    
    // unknown turbulence options: no model or convection scheme would be created and the run would crash later
    const bool T10_ok = (p->T10==0 || p->T10==1 || p->T10==21 || p->T10==2 || p->T10==22 || p->T10==31 || p->T10==33 || p->T10==12);
    removed_option(p,pgc,!T10_ok,"T 10: unknown turbulence model; use 0 (laminar), 1/21 (k-epsilon), 2/22 (k-omega), 31 (LES Smagorinsky) or 33 (LES WALE).");
    removed_option(p,pgc,p->T10>0 && p->T12!=0 && p->T12!=1 && p->T12!=5 && p->T12!=55,"T 12: unknown convection scheme for k, epsilon/omega; use 0, 1 (first-order upwind), 5 or 55 (WENO).");
    removed_option(p,pgc,(p->T10==31 || p->T10==33) && p->T21!=0 && p->T21!=1 && p->T21!=2,"T 21: unknown LES filter; use 0, 1 or 2.");
    removed_option(p,pgc,p->T46_I>0.0 && p->T46_L<=0.0,"T 46 I L: give the turbulence length scale L > 0.");

    // T 41: stabilization of k-epsilon and k-omega for waves (strain::stab_ratio), the default with waves
    {
        const bool rans = (p->T10==1 || p->T10==21 || p->T10==2 || p->T10==22);

        removed_option(p,pgc,rans && (p->T41<-1 || p->T41>1),"T 41: 1 the stabilization of k-epsilon and k-omega for waves, 0 off.");
        removed_option(p,pgc,rans && p->T41!=0 && p->T42<=0.0,"T 42: lambda2 of the stabilization T 41 1 has to be above 0 (0.05); T 41 0 switches it off.");

        const bool given = (p->T41!=-1);

        if(!given || !rans)
        p->T41 = (rans && p->B90>0) ? 1 : 0;

        if(p->mpirank==0 && p->T41==1)
        cout<<"turbulence: stabilization for waves (Larsen & Fuhrman 2018), T 41 1"<<(given ? "" : ", the default with waves; T 41 0 switches it off")<<endl;

        // T 45: buoyancy. With waves of two phases the shear between water and air at the free surface makes turbulence that takes the
        // height from the waves, also with T 41 1; the stable stratification there takes it away. The air of the single phase
        // (F 41 1, 2, F 81 1) has no part in the models
        removed_option(p,pgc,rans && (p->T45<-1 || p->T45>2),"T 45: 1 the buoyancy term of k-epsilon and k-omega, 2 its sink only, 0 off.");

        const bool given45 = (p->T45!=-1);

        if(!given45 || !rans)
        p->T45 = (rans && p->B90>0 && !turb_single(p)) ? 2 : 0;

        if(p->mpirank==0 && p->T45>0)
        cout<<"turbulence: buoyancy term"<<(p->T45==2 ? ", sink only (free surface)" : "")<<", T 45 "<<p->T45<<(given45 ? "" : ", the default with waves; T 45 0 switches it off")<<endl;
    }


// time stepping
    if(p->N48==0)
	ptstep=new fixtimestep(p);

    // N 48 2 (FNPF: stability step of the grid) as N 48 1
    if((p->N48>=1)  && (p->D20!=0&&p->D20!=2))
	ptstep=new etimestep(p);

	if((p->N48>=1) && (p->D20==0||p->D20>=2))
	ptstep=new ietimestep(p);


// Multiphase
	if(p->F300==0)
	pmp = new multiphase_v();
	
	if(p->F300>0)
	pmp = new multiphase_f(p,a,pgc);

   
//discretization scheme

    //Convection
	if(p->D10==0)
	pconvec=new convection_void(p);

	if(p->D10==1)
	pconvec=new fou(p);

	if(p->D10==2)
	pconvec=new cds2(p);

	if(p->D10==60)
	pconvec=new hcds6(p);

	if(p->D10==3)
	pconvec=new quick(p);

	if(p->D10==4)
    {
    weno_flux_nug *pweno = new weno_flux_nug(p);
    pweno->set_weno_weights(p->D12,p->D13);   // D 12: 0 WENO-JS, 1 WENO-Z, 2 TENO5
	pconvec=pweno;
    }

	if(p->D10==5)
    {
    weno_hj_nug *pweno = new weno_hj_nug(p);
    pweno->set_weno_weights(p->D12,p->D13);
	pconvec=pweno;
    }

	if(p->D10==6)
	pconvec=new cds4(p);

    if(p->D10==7)
	pconvec=new weno3_flux(p);

    if(p->D10==8)
	pconvec=new weno3_hj(p);

	if(p->D10>=10 && p->D10<30)
	pconvec=new hires(p,p->D10);

    // the one-step schemes (N 40 5, 6): the Godunov convection, time-centred, whatever D 10 is
    if(p->N40==5 || p->N40==6)
    {
    delete pconvec;
        // N 60 2, 3: its two loops as kernels on a device
        if(godunov_device::use(p))
        pconvec=new godunov_device(p);
        else
        pconvec=new godunov(p);
    }


	// Convection Turbulence
    // subcycling (G 7 1): every level at the time step limit of its own cells, 2 to 4 times the step per cell of
    // the coarser levels with G 7 0. The WENO convection (T 12 5) with one Euler step is not bounded there: omega
    // ran off to -1e13 and k to 1e9 m2/s2 in deep water, and the weir stopped (validation CFD AMR speed/35)
    if(p->G1>0 && p->G7==1 && (p->T10==1 || p->T10==21 || p->T10==2 || p->T10==22) && (p->T12==5 || p->T12==55))
    {
        if(p->mpirank==0)
        cout<<"T 12 "<<p->T12<<": the WENO convection of k and epsilon/omega is not bounded with subcycling (G 7 1): first-order upwind T 12 1 used"<<endl;
        p->T12=1;
    }

	if(p->T12==0)
	pturbdisc=new convection_void(p);

	if(p->T12==1)
	pturbdisc=new ifou(p);

    if(p->T12==5)
	pturbdisc=new iweno_hj_df_nug(p);

    // T 12 55 (implicit WENO for uniform grids) is T 12 5
    if(p->T12==55)
	pturbdisc=new iweno_hj_df_nug(p);


	//  Convection FSF
	if(p->F35==0 && p->F85==0)
	pfsfdisc=new convection_void(p);

	if(p->F35==1)
	pfsfdisc=new fou(p);

	if(p->F35==2)
	pfsfdisc=new cds2_alt(p);

	if(p->F35==3)
	pfsfdisc=new quick(p);

	if(p->F35==4)
    {
    weno_flux_nug *pweno = new weno_flux_nug(p);
    pweno->set_weno_weights(p->F37,p->F38);   // F 37: 0 WENO-JS, 1 WENO-Z, 2 TENO5
	pfsfdisc=pweno;
    }

	if(p->F35==5)
    {
        // N 60 2, 3 with N 40 5, 6 and N 63 1-3: its loop over the cells as a kernel on a device
        if(weno_hj_df_device::use(p))
        pfsfdisc=new weno_hj_df_device(p);
        else
        {
        weno_hj_df_nug *pweno = new weno_hj_df_nug(p);
        pweno->set_weno_weights(p->F37,p->F38);
        pfsfdisc=pweno;
        }
    }

    if(p->F35==6)
	pfsfdisc=new cds4(p);

    if(p->F35==7)
	pfsfdisc=new weno3_flux(p);

    if(p->F35==8)
	pfsfdisc=new weno3_hj(p);

	if(p->F35>=10 && p->F35<30)
	pfsfdisc=new hires(p,p->F35);

	if(p->F35>=40 && p->F35<50)
	pfsfdisc=new hires(p,p->F35);

    // the one-step schemes (N 40 5, 6): the level set with the Godunov convection as well; N 63 1, 2,
    // 3: with the scheme of F 35 in one forward-Euler step, in SSP-RK2 or SSP-RK3 stages (the Godunov
    // reconstruction of the level set gained water in thin fast jets at N 47 0.25 and above,
    // validations 82, 83)
    if((p->N40==5 || p->N40==6) && p->F30>0 && p->N63==0)
    {
    delete pfsfdisc;
        if(godunov_device::use(p))
        pfsfdisc=new godunov_device(p);
        else
        pfsfdisc=new godunov(p);
    }
  
//  Convection Multiphase LSM
	if(p->F305==0)
	pmpconvec=new convection_void(p);
	
	if(p->F305==1)
	pmpconvec=new fou(p);

	if(p->F305==2)
	pmpconvec=new cds2(p);

	if(p->F305==3)
	pmpconvec=new quick(p);

	if(p->F305==4)
    {
    weno_flux_nug *pweno = new weno_flux_nug(p);
    pweno->set_weno_weights(p->F37,p->F38);
	pmpconvec=pweno;
    }

	if(p->F305==5)
    {
    weno_hj_nug *pweno = new weno_hj_nug(p);
    pweno->set_weno_weights(p->F37,p->F38);
	pmpconvec=pweno;
    }
	
	if(p->F305==6)
	pmpconvec=new cds4(p);
	
	if(p->F305>=10 && p->F305<30)
	pmpconvec=new hires(p,p->F305);
	
	if(p->F305>=40 && p->F305<50)
	pmpconvec=new hires(p,p->F305);


//  Convection Concentration
	if(p->C15==0)
	pconcdisc=new convection_void(p);

	if(p->C15==1)
	pconcdisc=new fou(p);

	if(p->C15==2)
	pconcdisc=new cds2_alt(p);

	if(p->C15==3)
	pconcdisc=new quick(p);

	if(p->C15==4)
	pconcdisc=new weno_flux_nug(p);

	if(p->C15==5)
	pconcdisc=new weno_hj_nug(p);

	if(p->C15==6)
	pconcdisc=new cds4(p);

    if(p->C15==7)
	pconcdisc=new weno3_flux(p);

    if(p->C15==8)
	pconcdisc=new weno3_hj(p);

	if(p->C15>=10 && p->C15<30)
	pconcdisc=new hires(p,p->C15);

	if(p->C15>=40 && p->C15<50)
	pconcdisc=new hires(p,p->C15);

	if(p->S12>=1)
	pconcdisc=new iweno_hj_df_nug(p);
    
  
//turbulence model
	if(p->T10==0)
	pturb = new kepsilon_void(p,a,pgc);

	//ke
	if(p->T10==1 || p->T10==21)
	pturb = new kepsilon_IM1(p,a,pgc);

    //kw
	if((p->T10==2 || p->T10==22) && p->F80!=4)
	pturb = new komega_IM1(p,a,pgc);
    
    //kw PLIC
    if((p->T10==2 || p->T10==22) && p->F80==4)
    pturb = new komega_IM1_PLIC(p,a,pgc);


    // LES
	if(p->T10==31)
	pturb =new LES_smagorinsky(p,a);

    if(p->T10==33)
	pturb =new LES_WALE(p,a);

//Heat
    if(p->H10==0)
	pheat =  new heat_void(p,a,pgc);

	if(p->H10==1)
	pheat =  new heat_AB(p,a,pgc,pheat);

	if(p->H10==2)
	pheat =  new heat_RK2(p,a,pgc,pheat);

	if(p->H10==3)
	pheat =  new heat_RK3(p,a,pgc,pheat);

	if(p->H10==4)
	pheat =  new heat_RK3CN(p,a,pgc,pheat);

    //Convection Heat
	if(p->H15==0)
	pheatdisc=new convection_void(p);

	if(p->H15==1)
	pheatdisc=new fou(p);

	if(p->H15==2)
	pheatdisc=new cds2(p);

	if(p->H15==60)
	pheatdisc=new hcds6(p);

	if(p->H15==3)
	pheatdisc=new quick(p);

	if(p->H15==4)
	pheatdisc=new weno_flux_nug(p);

	if(p->H15==5)
	pheatdisc=new weno_hj_nug(p);

	if(p->H15==6)
	pheatdisc=new cds4(p);

    if(p->H15==7)
	pheatdisc=new weno3_flux(p);

    if(p->H15==8)
	pheatdisc=new weno3_hj(p);

    // H 15 9 (WENO flux for uniform grids) is H 15 4
    if(p->H15==9)
	pheatdisc=new weno_flux_nug(p);

	if(p->H15>=10 && p->H15<30)
	pheatdisc=new hires(p,p->H15);

// Concentration
    if(p->C10==0)
	pconc =  new concentration_void(p,a,pgc);

	if(p->C10==1)
	pconc =  new concentration_AB(p,a,pgc);

	if(p->C10==2)
	pconc =  new concentration_RK2(p,a,pgc);

	if(p->C10==3)
	pconc =  new concentration_RK3(p,a,pgc);

//Diffusion
	// momentum and scalars
	if(p->D20==0)
	pdiff=new diff_void;
    
    if(p->D20==0 && p->T10>0 && p->mpirank==0)
    cout<<"CFD warning: turbulence model T 10 "<<p->T10<<" with D 20 0: no diffusion, the eddy viscosity does not enter the momentum equations and k, eps/omega are not diffused"<<endl;

	if(p->D20==1 && p->j_dir==1)
	pdiff=new ediff2(p);
    
    if(p->D20==1 && p->j_dir==0)
	pdiff=new ediff2_2D(p);

	if(p->D20==2 && p->j_dir==1)
	pdiff=idiff2_FS_device::use(p) ? static_cast<diffusion*>(new idiff2_FS_device(p)) : static_cast<diffusion*>(new idiff2_FS(p));

	if(p->D20==3 && p->j_dir==1)
	pdiff=new idiff2_CN(p);

    if(p->D20==2 && p->j_dir==0)
	pdiff=new idiff2_FS_2D(p);
    
    if((p->D20==2 && p->j_dir==0) && (p->F80==4))
    pdiff=new idiff2_PLIC_2D(p);
    
    if((p->D20==2 && p->j_dir==1) && (p->F80==4))
    pdiff=new idiff2_PLIC(p);

	// turbulence
	if(p->D20==0 || p->T10==0)
	pturbdiff=new diff_void;

	if(p->T10>0 && p->D20>0)
	pturbdiff=new idiff2(p);

	// concentration
	if(p->D20==0 || p->C10==0)
	pconcdiff=new diff_void;

	if(p->D20==1 && p->C10<=10 && p->C10>0)
	pconcdiff=new ediff2(p);

	if(p->D20>=2 && p->C10<=10 && p->C10>0)
	pconcdiff=new idiff2_FS(p);

   
// Free Surface
    if(((p->F30==0) || (p->N40==2||p->N40==3||p->N40==4||p->N40==5||p->N40==6||p->N40==22||p->N40==23||p->N40==24||p->N40==33)) && p->F80==0)
	pfsf = new levelset_void(p,a,pgc,pheat,pconc);
    
	if(p->F30==2 && (p->N40==44||p->N40==12||p->N40==13||p->N40==14))
	pfsf = new levelset_RK2(p,a,pgc,pheat,pconc);

	if(p->F30==3  &&  (p->N40==44||p->N40==12||p->N40==13||p->N40==14))
	pfsf = new levelset_RK3(p,a,pgc,pheat,pconc);

    // PIC (F 81 1, 2): the free surface from the particles (pic_f), no level set transport
    if((p->F81==1 || p->F81==2) && p->F30>0 && p->F80==0)
    pfsf = new levelset_void(p,a,pgc,pheat,pconc);


	if(p->F40==0)
	preini = new reini_void(p);

    if(p->F40==3 || p->F40==23)
    preini = new reini_RK3(p,1);


    if(p->F80>0 && (p->N40==2||p->N40==3||p->N40==22||p->N40==23||p->N40==33))
    pfsf = new VOF_void(p,a,pgc,pheat);

	if(p->F80==4 &&  (p->N40==12||p->N40==13))
	pfsf = new VOF_PLIC(p,a,pgc,pheat);
    
    
    //  Convection VOF
	if(p->F85==0 && p->F35==0)
	pfsfdisc=new convection_void(p);

	if(p->F85==1)
	pfsfdisc=new fou(p);

	if(p->F85==2)
	pfsfdisc=new cds2_alt(p);

	if(p->F85==3)
	pfsfdisc=new quick(p);

	if(p->F85==4)
	pfsfdisc=new weno_flux_nug(p);

	if(p->F85==5)
	pfsfdisc=new weno_hj_nug(p);

	if(p->F85==6)
	pfsfdisc=new cds4(p);

	if(p->F85>=10 && p->F85<30)
	pfsfdisc=new hires(p,p->F85);

	if(p->F85>=40 && p->F85<50)
	pfsfdisc=new hires(p,p->F85);


//air compressibility
    if(p->W32>0 && ((p->D30!=1 && p->D30!=2 && p->D30!=3) || p->F80>0 || p->W30>0))
    {
    if(p->mpirank==0)
    cout<<"W 32 requires D 30 1, 2 or 3 and the level set method (F 80 0), and cannot be combined with W 30"<<endl;

    exit(1);
    }

    if(p->W32>0 && p->mpirank==0 && (p->B200==1 || (p->B200==0 && p->S10==2 && p->Q10==0) || p->X10>0))
    cout<<"W 32 is not verified with porous media (B 210 to B 214, S 10 2) or floating bodies (X 10): the compressibility is not scaled by the porosity"<<endl;

//pressure scheme
	if(p->D30==0)
	ppress = new pressure_void(p);

    if((p->D30==1 || p->D30==2 || p->D30==3))
	ppress = new pjm_corr(p,a,pgc,pheat,pconc);

    if(p->D30==10)
	ppress = new pjm_hydrostatic(p,a,pheat,pconc);


//poisson scheme for pressure
    if((p->D30==1 || p->D30==2 || p->D30==3))
	ppois = new poisson_pcorr(p,pheat,pconc);

//Solver
    if(p->j_dir==0)
	psolv = new bicgstab_ijk_2D(p,a,pgc);

    if(p->j_dir==1)
	psolv = new bicgstab_ijk(p,a,pgc);

//Poison Solver
	if(p->N10==0)
	ppoissonsolv = new solver_void(p,a,pgc);

    if(p->N10==1)
	ppoissonsolv = new reefmg(p,pgc,p->N10,p->N11);

    if(p->N10==3 && p->j_dir==0)
	ppoissonsolv = new bicgstab_ijk_2D(p,a,pgc);

    if(p->N10==3 && p->j_dir==1)
	ppoissonsolv = new bicgstab_ijk(p,a,pgc);

#ifdef REEF3D_USE_HYPRE
	if(p->N10>=10 && p->N10<20)
	ppoissonsolv = new hypre_struct(p,pgc,p->N10,p->N11);

	if(p->N10>=20 && p->N10<30)
	ppoissonsolv = new hypre_aij(p,a,pgc);

	if(p->N10>=30 && p->N10<40)
	ppoissonsolv = new hypre_sstruct(p,a,pgc);
#endif

//VRANS
    // porous structures (B 200 1) or the continuum VRANS sediment bed (S 10 2, Q 10 0); the particle
    // sediment (Q 10 >= 1) has its own vrans_f for the porosity, its drag is in the particle coupling
    const bool vrans_porous = p->B200==1 || (p->B200==0 && p->S10==2 && p->Q10==0);

    if(p->B200==0 && !vrans_porous)
	pvrans = new vrans_v(p,pgc);

	if(vrans_porous)
	pvrans = new vrans_f(p,pgc);

    if(p->B200==2)
	pvrans = new vrans_veg(p,pgc);

//IOFlow
	if(p->B60==0 && p->B90==0 && p->B180==0)
	pflow = new ioflow_v(p,pgc,pBC);

	if(p->B60>=1)
	pflow = new ioflow_f(p,pgc,pBC);

	if(p->B90>=1)
	pflow = new iowave(p,pgc,pBC);

	if(p->B180==1||p->B191==1||p->B192==1)
	pflow = new ioflow_gravity(p,pgc,pBC);

//Potential Flow Solver
    if(p->I11==0)
    potflow = new potential_v;

    if(p->I11==1)
    potflow = new potential_f(p);

    if(p->I11==2)
    potflow = new potential_water(p);

// Benchmark
    if(p->F150==0)
    pbench = new benchmark_void;

    if(p->F150==1)
    pbench = new benchmark_vortex(p,a);

	if(p->F150==2)
    pbench = new benchmark_disk(p,a);
    
    if(p->F150==21)
    pbench = new benchmark_disk_yz(p,a);
    
    if(p->F150==22)
    pbench = new benchmark_disk_xy(p,a);

	if(p->F150==3)
    pbench = new benchmark_vortex3D(p,a);

	if(p->F150==4)
    pbench = new benchmark_TaylorGreen(p,a);

    if(p->F150==11)
    pbench = new benchmark_convection(p,a);

// Printer
    pprint = new printer_CFD(p,a,pgc);

    if(p->P150==0)
	pdata = new expdata_void(p,a,pgc);

	if(p->P150>0)
	pdata = new expdata_f(p,a,pgc);

// Sediment
    // CPM on the mesh refinement (G 1 > 0): the refinement runs it on the grid of its finest level
    // (cfd_amr_cpm.cpp), level 0 has no sediment step of its own
    const bool amrcpm = p->S10==1 && p->Q10>=1 && p->G1>0 && cfd_amr::scope(p,pgc);
    
    if(p->S10>0 && !amrcpm)
    {
        if(p->Q10==0)
        psed = new sediment_f(p,pgc,pturb,pBC);
        
		if(p->Q10>=1)
        psed = new sediment_part(p,a,pgc,pturb,pBC);
		
	}
	else
	psed = new sediment_void();

    if(p->S10>0 || p->G501==1 || p->toporead==1)
    {
    if(p->G540==0)
    preto = new reinitopo_void();
    
    if(p->G540>0)
    preto = new reinitopo_RK3(p);
    }

    if(p->solidread==0 || p->G540==0)
    preso = new reinitopo_void();

    if(p->solidread==1 && p->G540>0)
    preso = new reinitopo_RK3(p,"solid");
    
// 6DOF
    // X 49 and X 46 not set in the control file: on for the 6DOF bodies with the one-step scheme N 40 5
    // and the loads on the triangles of the hull (X 60 1), not with the fluid-momentum coupling X 198.
    // There the closed projection gave the added mass of the fine grid (a square oscillating in a
    // closed box: 54.3 kg/m at dx 0.02, 53.2 at dx 0.01); with the stages of N 40 3 and N 40 6 it is
    // 20 and 10 % too high, they keep the open projection
    // With the mesh refinement (G 1) where a degree of freedom is free.  Several bodies (X 20 > 1): a lock with a ship, four gate
    // leaves and two valves stopped at 7.1 s on 12 ranks (level 0 of 20 mm), and it was off there.  The closed projection had the
    // added mass of X 197 then, and the loads were read from inside the hull at the edge of a patch (6DOF_probe.h).  The same lock
    // now runs past that time on 2 ranks (validation CFD Direct Forcing/18).  (G 7 1: the 9 mm in the heave of a box after 0.6 s were the
    // subcycling itself, level 0 without the hull, cfd_amr::hull_share.)  The drift of a box in waves is no reason for
    // either: at 5 mm it lies between the open and the closed projection at 10 mm (validation CFD AMR speed/50)
    // X 14 11: the forcing of X 14 1 with the added mass of the hull on the grid in the coupling (one Poisson solve
    // per free degree of freedom with the matrix of the closed projection, 6DOF_obj_cfd_addedmass.cpp) instead of
    // the artificial one of X 197. One body, the one-step scheme, the loads on the triangles, the closed
    // projection; else X 14 1
    // X 14 not set: 11 with the single phase (F 41 1) where it is possible, else 1. Without air the water meets a falling
    // hull at once, there is no cushion of air in between: the loads of the step before are then too small, the body
    // went 7 % too deep (a box dropped 5 cm onto the water; validation CFD AMR speed/43)
    // The single phase of the particles (F 81 1) as well: with the estimate of X 197 a ship between the gates of a lock was
    // thrown out after 0.8 s, 4e5 N on a weight of 588 N (validation PICFSF/67)
    // In two phases as well: the added mass of X 197 1 is that of an ellipse or ellipsoid in deep, open water. A small gap
    // under the keel or walls beside the hull make it larger (a barge of 0.8 m with 0.07 m of water below: 9.9 kg on the
    // grid, 5.8 kg with the estimate): the load of the barge at rest jumped by half its weight from step to step, in
    // a slice of two cells between walls (19.8 and 1.8 kg) it grew 2.3 times per step to 1e7 N. And a box of density 100
    // dropped onto the water bounced off at -41 mm (now -74 mm, single phase -77) (validation CFD AMR speed/52)
    // With the mesh refinement (G 1) both for a body with a free degree of freedom (cfd_amr::body_added_mass): with the open
    // projection the first turning point of a box in heave came 3, 8 and 16 % early with steps of 3, 7 and 14 ms (G 7 0;
    // validation CFD Direct Forcing/17).  A body with a prescribed motion alone keeps the open projection there
    // Nor with the subcycling and compressible air (G 7 1, W 32): the closed projection stopped there, 1000 m/s and more in the
    // air at the patch edge as a falling box came to it (3 of 4 time steps, with G 7 0 or W 32 0 none; not solved yet)
    // Several bodies (X 20 > 1): both where one of them has free degrees of freedom and the others are prescribed or fixed
    // (a ship between the gates of a lock)
    int nfree = 0;      // the bodies with a free degree of freedom (X 11, X 111 for single bodies)
    
    for(int nb=0; nb<MAX(p->X20,1); ++nb)
    {
        bool fr = p->X11_u==1 || p->X11_v==1 || p->X11_w==1 || p->X11_p==1 || p->X11_q==1 || p->X11_r==1;
        
        for(int n=0; n<p->X111; ++n)
        if(p->X111_id[n]==nb)
        fr = p->X111_u[n]==1 || p->X111_v[n]==1 || p->X111_w[n]==1 || p->X111_p[n]==1 || p->X111_q[n]==1 || p->X111_r[n]==1;
        
        if(fr)
        ++nfree;
    }
    
    const bool one_body = p->X20<=1 || nfree==1;
    const bool amr_free = p->G1==0 || (nfree>0 && !(p->G7==1 && p->W32>0));
    
    if(p->X14<0)
    p->X14 = (p->F30>0 && p->X10>0 && one_body && p->N40==5 && p->X60==1 && p->X198==0 && amr_free && p->X49!=0
              && (p->F41==1 || p->F81==1 || (p->X197<=0.0 && p->X195==0 && p->F81==0))) ? 11 : 1;

    if(p->X14==11 && !(p->X10>0 && one_body && p->N40==5 && p->X60==1 && p->X198==0 && p->X49!=0))
    {
        if(p->mpirank==0)
        cout<<"!!! X 14 11 (added mass of the hull on the grid) needs one body with free degrees of freedom at most, N 40 5, X 60 1, the closed projection X 49 1, and no X 198: X 14 1 instead"<<endl;
        
        p->X14 = 1;
    }
    
    if(p->X49<0)
    p->X49 = (p->X10>0 && p->N40==5 && p->X60==1 && p->X198==0 && amr_free && one_body) ? 1 : 0;

    // X 51 (friction of a body on its foundation): the normal force is the weight less the vertical loads, which is
    // the force on the foundation only for a body that cannot heave; the steps N 40 3 and N 40 5
    if(p->X51>0.0 && !(p->X10>0 && p->X11_w==0 && (p->N40==3 || p->N40==5)))
    {
        if(p->mpirank==0)
        cout<<"!!! X 51 (friction of a body on its foundation) needs a body with fixed heave (X 11) and N 40 3 or N 40 5: no friction"<<endl;
        
        p->X51 = 0.0;
    }

    if(p->X46<0)
    p->X46 = (p->X49>0) ? 1 : 0;

    // X 34 not given: the loads of a rigid body from two probe points and a parabola (X 34 3, 6DOF_obj_forces_stl.cpp).  From
    // one point with the gradient of the wall (X 34 2) the added mass is too large with few cells on the hull, by a tenth at 12
    // cells per diameter of a sphere in heave, and the period too long.  Deforming bodies (X 195): X 34 2 as before, their gaits are
    // set with it
    if(p->X34==0 && p->X49>0 && p->X10>0 && p->X195==0)
    p->X34 = 3;

    // X 49: a body does not leak any more and the fluid answers its acceleration with the full added
    // mass.  The explicit coupling of the loads is then unstable for a light body (a box of density
    // 500 in heave), which the leak of the open projection damped.  The stabilised coupling X 197
    // with its consistent added mass on both sides is switched on with it (not with X 198)
    if(p->X49>0 && p->X10>0 && p->X197<=0.0 && p->X198==0)
    p->X197 = 1.0;

    // so with the free surface from the particles (F 81 1, 2) and SSP-RK3 (N 40 3, control_parse): a box of density
    // 500 in heave ran away at a small time step (N 47 0.025) without it
    if((p->F81==1 || p->F81==2) && p->N40==3 && p->X10>0 && p->X197<=0.0 && p->X198==0)
    p->X197 = 1.0;

    // so with the mesh refinement (G 1) and the schemes with several stages (N 40 3, N 40 6). Half the displaced water, the
    // default there before, was too little for a body that is light or meets the water: the load changed its sign from step to
    // step and grew until the body was thrown out (a box of density 500 dropped from 5 cm, one of density 100 in heave, a wide
    // box of density 550 in shallow water; one and two phases). N 40 5 stays without: its loads carry the reaction to the last
    // two steps (cfd_amr), and it is the more accurate one at an impact of a light body (validation CFD AMR speed/48)
    if(p->G1>0 && p->X10>0 && p->N40!=5 && p->X197<=0.0 && (p->X198==0 || p->G7==0))
    p->X197 = 1.0;

    // X 10 2 (prescribed body), 3 (ship pressure) and 4 (wavemaker) are options of NHFLOW, SFLOW and FNPF; the CFD
    // module has the body X 10 1, a prescribed motion with X 11 2 (X 210, X 211 or the motion file X 240). Any other
    // X 10 left p6dof unset and the run stopped with a segmentation fault in driver_ini_cfd
    if(p->X10<0 || p->X10>1)
    {
        if(p->mpirank==0)
        cout<<endl<<"!!! CFD: X 10 "<<p->X10<<" is not available; a body with a prescribed motion is X 10 1 with X 11 2 (X 210, X 211 or X 240) !!!"<<endl<<endl;

    pgc->final(true);
    }

    if(p->X10==0)
    p6dof = new sixdof_void(p,pgc);
    
    if(p->X10==1)
    p6dof = new sixdof_cfd(p,a,pgc);

// DEM
    if(p->E10>0)
    pdem = new dem_f(p,pgc);
    else
    pdem = new dem_void();

    momentum_forcing::pdem = pdem;
    pdem->structures(p6dof);

// PIC (F 81 1, 2: the free surface and the momentum of the water from the particles; F 81 1
// single phase (p = 0 at the surface, no air), F 81 2 with the air on the grid;
// F 81 10: passive particles)
    const bool picfsf = (p->F81==1 || p->F81==2);
    removed_option(p,pgc,p->F81!=0 && p->F81!=1 && p->F81!=2 && p->F81!=10,"F 81: unknown PIC option; use 1 (single-phase), 2 (water particles, Eulerian air) or 10 (passive particles).");
    removed_option(p,pgc,p->F81>0 && (p->F30<=0 || p->F80>0),"F 81: the PIC particles are seeded in the water of the level set (F 30); not with VOF (F 80) yet.");

    removed_option(p,pgc,picfsf && p->X10>0 && p->E10>0 && p->E11>=2,"F 81 1/2: 6DOF bodies (X 10) together with resolved DEM bodies (E 11 2, 3) not with the free surface from the particles yet.");

    // with the mesh refinement (pic_f_amr.h)
    if(p->F81>0 && p->G1>0)
    if(const char *w = pic_f_amr::why(p))
    removed_option(p,pgc,true,(std::string("F 81: PIC with the mesh refinement (G 1) needs ")+w+".").c_str());

    removed_option(p,pgc,p->F81>0 && p->F83<1,"F 83: PIC needs at least 1 particle per cell and direction.");
    removed_option(p,pgc,picfsf && p->B90>0 && (p->B98<0 || p->B98>4 || p->B98==1 || p->B99<0 || p->B99>5),"F 81 1/2: the waves with the free surface from the particles come from the relaxation zones (B 98 2, B 99 1 or 2) or from the boundary (B 98 3 or 4, active absorption B 99 3, 4 or 5).");
    removed_option(p,pgc,p->F81==1 && p->F75!=0 && p->F75!=1,"F 75: the faces at the free surface of F 81 1 take the velocity of the particles (0, the default) or keep that of the grid (1).");
    removed_option(p,pgc,picfsf && p->F76!=0 && p->F76!=1,"F 76: the particles of F 81 1, 2 move in the stages of the SSP-RK3 step (1, the default) or once per step (0).");
    removed_option(p,pgc,picfsf && (p->F77<0 || p->F77>2),"F 77: the velocity transfer of the particles is 0 (FLIP/PIC, F 82), 1 (APIC) or 2 (FLIP/PIC with the affine velocities of APIC).");
    removed_option(p,pgc,picfsf && (p->N40==0 || p->N40==33),"F 81 1/2: the momentum of the particles needs the non-conservative Runge-Kutta momentum (N 40 2, 3, 4, 5, 12, 13, 22, 23, 24, 44).");
    removed_option(p,pgc,p->F81==1 && (p->D30<1 || p->D30>3 || p->W32>0),"F 81 1: the single phase (p = 0 at the free surface) needs the incompressible projection (D 30 1, 2, 3, no W 32).");
    removed_option(p,pgc,picfsf && p->F46>0,"F 81 1/2: the volume correction of the level set (F 46) does not apply to the free surface from the particles.");

// F 99: the reinitialisation that holds the zero level, by itself with the single phase in waves without a
// current, floating bodies or porous structures. The transport alone then gains water in breaking waves (the
// reinitialisation used to take it away again): F 69 1 goes with it (validation PICFSF/52)
    if(p->F99<0)
    p->F99 = (p->F41==1 && p->F81==0 && p->F30>0 && (p->F40==3 || p->F40==23) && p->B90>0 && p->X10==0 && !(p->B200==1 || p->S10==2)
             && p->B60==0 && p->B180==0
             && p->B440==0 && p->B441==0 && p->B442==0) ? 1 : 0;
    removed_option(p,pgc,p->F99>1,"F 99: the reinitialisation holds the zero level of the level set (1) or not (0).");
    removed_option(p,pgc,p->F99>0 && (p->F30<=0 || p->F80>0 || p->F81>0 || p->F300>0 || !(p->F40==3 || p->F40==23)),"F 99 1: the reinitialisation that holds the zero level needs the level set (F 30) with F 40 3, without VOF (F 80), PIC (F 81) or multiphase (F 300).");
    if(p->F99>0)
    {
    if(p->mpirank==0)
    cout<<"F 99 1: the reinitialisation holds the zero level of the level set"<<(p->F49>0 ? ", on the CPU (F 49 0)" : "")<<endl;
    p->F49 = 0;
    }

// F 69: the local volume correction of the level set (momentum_rk::levelset_volume_local). By itself in a closed
// domain, where the water has to stay the same, with the single phase and with two phases (a violent dam break lost 13 to
// 31 % of it). With open boundaries (in- and outflow, waves, patches B 440 to 442) they set the volume: there on request (a
// weir on cells of 0.2 m and less: no change; on 0.4 m the hydraulic jump was swept out more often with it, validation CFD
// AMR speed/41). Not with porous structures (B 200 1, S 10 2): the volume of the correction counts the whole cells, so the
// water that goes into the pores looks like a gain and is taken away elsewhere (Benchmark/cases/cfd_porous_dambreak_lin1998)
    // With floating bodies and the mesh refinement in a closed domain only (cfd_amr::lvc_body_end)
    if(p->F69<0 || (p->F69>0 && p->G1>0 && p->X10>0))
    {
    const bool porous = p->B200==1 || p->S10==2;
    const bool closed = pgc->globalisum(p->gcin_count+p->gcout_count)==0 && p->B60==0 && p->B90==0 && p->B180==0
                     && p->B440==0 && p->B441==0 && p->B442==0;
    const bool waves = p->F99==1 && p->F41==1 && p->B90>0 && p->X10==0;   // F 99
    const bool on = (closed || waves) && !porous && p->F30>0 && p->F80==0 && p->F81==0 && p->F300==0 && p->F46==0 && !(p->G1>0 && p->X10>1);
    if(p->F69>0 && !on && p->mpirank==0)
    cout<<"!!! F 69 1 with floating bodies and the mesh refinement (G 1) needs a closed domain and water only: F 69 0 instead"<<endl;
    p->F69 = on ? 1 : 0;
    }
    removed_option(p,pgc,p->F69<0 || p->F69>1,"F 69: the local volume correction of the level set is 0 or 1.");
    removed_option(p,pgc,p->F69>0 && (p->F30<=0 || p->F80>0 || p->F81>0 || p->F300>0),"F 69 1: the local volume correction needs the level set (F 30), without VOF (F 80), PIC (F 81) or multiphase (F 300).");
    removed_option(p,pgc,p->F69>0 && p->F46>0,"F 69 1: one volume correction at a time (F 46 or F 69).");

// F 41 1: the keys the single phase needs are on by themselves; a value in ctrl.txt counts (0: off). Without them
// waves lost 30 % of their height over 20 wavelengths, and still water moved at the patch edges
    {
    const bool on = (p->F41==1 && p->F30>0);
    if(p->F66<0.0)
    p->F66 = on ? 0.05 : 0.0;
    if(p->F67<0)
    p->F67 = on ? 2 : 0;
    // (G 18 with the single phase of PIC, F 81 1, as well)
    if(p->G18<0)
    p->G18 = (on || p->F81==1) ? 1 : 0;
    if(p->G19<0)
    p->G19 = on ? 1 : 0;
    // the level set in a narrow band (below), not with the mesh refinement: at the patch edges the surface
    // moved by up to a tenth of a cell in 60 steps, without it by a thousandth (validation CFD AMR speed/39)
    if(p->F48<0.0)
    p->F48 = (on && p->G1==0 && (p->F40==3 || p->F40==23)) ? 6.0 : 0.0;
    }

// F 41 1: the single-phase level set (cfd_singlephase.h): the water only, p = 0 at the free surface
    if(p->F41!=0)
    {
    removed_option(p,pgc,p->F41!=1 && p->F41!=2,"F 41: the single-phase level set is F 41 1, with the closed air pockets F 41 2 (0: two phases).");
    removed_option(p,pgc,p->F30<=0 || p->F80>0 || (p->F81>0 && !(p->F81==1 && p->F41==2)),"F 41 1: the single phase of the level set needs the level set (F 30), without VOF (F 80) or PIC (F 81; F 81 1 is the single phase of PIC, with F 41 2 its closed air pockets).");
    removed_option(p,pgc,p->D30<1 || p->D30>3 || p->W32>0 || p->W30>0,"F 41 1: the single phase (p = 0 at the free surface) needs the incompressible projection (D 30 1, 2, 3, no W 30 or W 32).");
    removed_option(p,pgc,p->F41==2 && p->G1>0 && p->G7!=0,"F 41 2: the closed air pockets with the mesh refinement (G 1) need one time step for all levels (G 7 0) yet.");
    removed_option(p,pgc,p->F41==2 && p->G1>0 && p->G40!=0,"F 41 2: the closed air pockets with the mesh refinement need the patches on the ranks of their level-0 cells (G 40 0) yet.");
    removed_option(p,pgc,p->F41==2 && p->X10>0,"F 41 2: the closed air pockets work without floating bodies (X 10) yet; F 41 1 works with them.");
    removed_option(p,pgc,p->H10>0 || p->C10>0 || p->F300>0 || p->W90>0 || p->Z10>0,"F 41 1: the single-phase level set works without heat (H 10), concentration (C 10), multiphase (F 300), rheology (W 90) or FSI (Z 10) yet.");

        // F 66: the level set from which a cell counts as water in the ghost fluid method
        removed_option(p,pgc,p->F66<0.0 || p->F66>0.5,"F 66: the cells of the water of the single phase from phi >= F 66 h, F 66 in [0, 0.5].");
        removed_option(p,pgc,p->F66>0.0 && p->F41!=1,"F 66 works with F 41 1 (the closed air pockets of F 41 2 not yet).");
        pic_gfm_wet41(p->F66);

        // F 67: the band of the extended velocities free of divergence
        removed_option(p,pgc,p->F67<0 || p->F67>2,"F 67: the layers of the band free of divergence of the single phase are 0, 1 or 2.");
        removed_option(p,pgc,p->F67>0 && p->F41!=1,"F 67 works with F 41 1 (the closed air pockets of F 41 2 not yet).");

        pic_air::keep(p);

        // the air takes the density and viscosity of the water: the faces of the water at the surface
        // have the density of the water (the smoothed Heaviside of density_f would give them less)
        p->W3 = p->W1;
        p->W4 = p->W2;

        // N 59 (rho u with the mass flux) has no density jump to follow; N 57, N 58, N 65 no air
        if(p->N59>0)
        {
        if(p->mpirank==0)
        cout<<"F 41 1: N 59 has no density jump to carry in the single phase: N 59 0"<<endl;
        p->N59=0;
        }

        if(p->mpirank==0 && p->F41==1)
        cout<<"F 41 1: single-phase level set, the water only, p = 0 at the free surface (F 66 "<<p->F66<<", F 67 "<<p->F67<<", G 18 "<<p->G18<<", G 19 "<<p->G19<<", F 48 "<<p->F48<<", F 69 "<<p->F69<<")"<<endl;
        if(p->mpirank==0 && p->F41==2)
        cout<<"F 41 2: "<<(p->F81==1 ? "PIC single phase (F 81 1)" : "single-phase level set")<<", the water only, p = 0 at the free surface of the atmosphere, the closed air pockets adiabatic (W 33 "<<p->W33<<", W 36 "<<p->W36<<" Pa)"<<endl;
    }

    // F 81 1, as F 41 1: the air takes the density and viscosity of the water. The faces of the water
    // at the surface have then the density of the water in the projection and the pressure gradient; the
    // smoothed Heaviside of density_f gave them less, down to that of the air: the pressure of the
    // whole water was that of 0.36 cells less of it (a floating body sat too deep by it), and the
    // water at the surface was too light in the waves
    if(p->F81==1)
    {
    pic_air::keep(p);
    p->W3 = p->W1;
    p->W4 = p->W2;
    }

    if(p->F81>0)
    {
    pic_f *ppart = new pic_f(p,a,pgc,preini,pflow,pheat,pconc,ppois,ppoissonsolv);

    // (where the refinement does not take the set-up the run goes on without it, the particles on level 0)
    if(p->G1>0 && cfd_amr::scope(p,pgc))
    ppic = new pic_f_amr(ppart,preini,pflow);
    else
    ppic = ppart;
    }
    else
    ppic = new pic_void();
    momentum_rk::ppic = ppic;

// FSI
    if(p->Z10==0)
    pfsi = new fsi();
	
    if(p->Z10==1)
    pfsi = new coral_strips(p,pgc);


// Velocities
	if(p->N40==0)
	pmom = new momentum_void();

    // the one-step schemes (N 40 5, 6): the level set or single phase flow, no VOF yet; PIC (F 81) with N 40 5: the
    // particles move with the projected velocity after the step (pic_f::start), as the level set does;
    // floating bodies (X 10 1, with their mooring lines X 310 and nets X 320): with N 40 6 the bodies
    // take position Verlet with the half step and the full step (sixdof_obj::rkmid), with
    // N 40 5 one semi-implicit Euler step (sixdof_rigidbody::step_symplectic)
    if((p->N40==5 || p->N40==6) && (p->X10>1 || p->F80>0 || (p->F81>0 && p->N40==6) || p->F300>0 || p->Z10>0 || p->E10>0))
    {
        if(p->mpirank==0)
        cout<<"N 40 "<<p->N40<<" (the one-step scheme) works with the level set or single phase flow, without VOF (F 80), PIC (F 81; with N 40 5 it works), multiphase (F 300), FSI (Z 10) or DEM (E 10); floating bodies: X 10 1"<<endl;

        exit(1);
    }
    
    // RK2, RK3 and low-storage RK3 with the level set outside (12, 13, 44) or inside the stages
    // (2, 3, 4), conservative form (33)
    bool mom_rk=false;

    // N 59 (the momentum carried with the mass flux): the one-step schemes with the level set (also on
    // the mesh refinement, whose patches take the same Godunov convection), the density of the
    // level set (density_f) and no single-phase PIC
    if(p->N59>0 && (!(p->N40==5 || p->N40==6) || p->F30<=0
       || p->H10>0 || p->C10>0 || p->W30>0 || p->W90>0 || p->F81>0))
    {
        if(p->mpirank==0)
        cout<<"N 59 works with N 40 5 or 6 and the level set (F 30), without heat (H 10), concentration (C 10), compressible air (W 30), rheology (W 90) or PIC (F 81) yet"<<endl;

        exit(1);
    }

    // N 70: the momentum of breaking fronts back to its column of water (momentum_rk::column_return)
    removed_option(p,pgc,p->N70>1,"N 70: the momentum that breaking fronts lose goes back to the column of water (1) or not (0).");
    if(p->N70>0 && !(p->N40==5 && p->N59>0))
    {
        if(p->mpirank==0)
        cout<<"N 70 1 works with N 40 5 and the momentum with the mass flux (N 59 1, 2, 3): N 70 0 instead"<<endl;
        p->N70=0;
    }

    if(p->mpirank==0 && p->N60>0 && p->N40==5 && p->N59>0 && p->N70==0)
    cout<<"N 60: the momentum that breaking fronts lose (N 70) is not given back on the device; N 70 1 does, with the Godunov convection on the CPU"<<endl;

    // the momentum at the free surface of two phases: which one it is, and a hint for waves
    if(p->mpirank==0 && p->N40==5 && p->F30>0 && p->F80==0 && p->F81==0 && p->F41<=0)
    cout<<"N 40 5: momentum "<<(p->N59>0 ? "with the mass flux" : "not with the mass flux")<<" (N 59 "<<p->N59<<"), level set N 63 "<<p->N63
        <<(p->N70>0 ? ", the momentum breaking fronts lose back to their columns (N 70 1)" : "")<<endl;

    if(p->mpirank==0 && p->N40==33 && p->F80==4)
    cout<<"N 40 33: VOF PLIC with F 91 "<<p->F91<<", F 92 "<<p->F92<<endl;

    if(p->mpirank==0 && p->B90>0 && p->F81==0 && ((p->F30>0 && p->F80==0 && p->F41<=0) || p->F80==4)
       && (p->N40==3 || p->N40==23 || p->N40==13 || (p->N40==5 && p->N59==0)))
    cout<<"!!! waves with N 40 "<<p->N40<<(p->N40==5 ? ", N 59 0" : "")<<": the momentum does not go with the mass at the free surface, breaking waves break too late. "
        <<(p->F80==4 ? "N 40 33 does" : "N 40 5 does (N 59 2), also F 41 1 with N 40 5 (without air)")<<endl;

    if(p->N40==5 || p->N40==6 || p->N40==2 || p->N40==22 || p->N40==12 || p->N40==44
    || ((p->N40==3 || p->N40==23 || p->N40==4 || p->N40==24 || p->N40==13 || p->N40==33) && p->F80!=4))
    {
	pmom = new momentum_rk(p,a,pgc,pconvec,pfsfdisc,pdiff,ppress,ppois,pturb,psolv,ppoissonsolv,pflow,pheat,pconc,preini,pfsi);
    mom_rk=true;
    }

    // N 65 (the air beyond the band of N 57 semi-Lagrangian): the one-step schemes with N 57
    if(p->N65>0 && !((p->N40==5 || p->N40==6) && p->F30>0 && p->N57>0.0 && p->N48>0))
    {
        if(p->mpirank==0)
        cout<<"N 65 needs N 40 5 or 6 with the level set (F 30) and N 57 > 0 (adaptive time step N 48): not used"<<endl;
        p->N65=0;
    }

    // G 28: one half width of the smoothed interface of the density and the viscosity on all levels
    // of the mesh refinement (interface_width.h), that of level 0 (1) or of the finest level G 1 (2),
    // F 45 times the spacing of that level (as initialize::inipsi).  Without it every level smears
    // the free surface over F 45 of its own cells, so a coarse and a fine cell at the same distance
    // from the free surface have different densities (at the patch edges across the free surface
    // and under the patches)
    // D 1: the static solids and the bed, 1 direct forcing, 2 cut cells (solid_aperture.h).  The cut
    // cells with the mesh refinement on every grid, the faces of the patch edges on the grid of the
    // fine cell (cfd_amr::pr_apertures); not with the patches placed on other ranks (G 40: the coarse
    // faces of the shadows), and the particle bed (S 10 1 with Q 10) moves inside its top cell every
    // step: direct forcing there
    if(p->D1!=1 && p->D1!=2)
    {
        if(p->mpirank==0)
        cout<<"D 1 "<<p->D1<<": 1 direct forcing or 2 cut cells; D 1 1 used"<<endl;
        p->D1=1;
    }
    if(p->D1==2 && p->G1>0 && p->G40>0)
    {
        if(p->mpirank==0)
        cout<<"D 1 2 (cut cells) is not built for the placement of the patches (G 40) yet: the direct forcing (D 1 1) used"<<endl;
        p->D1=1;
    }
    if(p->D1==2 && p->S10==1 && p->Q10>0)
    {
        if(p->mpirank==0)
        cout<<"D 1 2 (cut cells) is not tested with the particle bed (S 10 1 with Q 10): the direct forcing (D 1 1) used"<<endl;
        p->D1=1;
    }

    // one interface width of the fluid properties on all levels (the former G 28): not used
    p->psi_rho=0.0;

    // The CFD mesh refinement with the free surface at a patch edge. Not keys: what the code does.
    // G8: the coarse value at a fine cell of a patch edge from the level set of the coarse column
    // G17: the hydrostatic columns of a patch edge start at the coarse cell above the patch
    // G9: the density of the faces of a patch edge with the mean of the interface widths of the two levels
    // (cfd_amr::pr_weights): two-phase level set
    // G29: the pressure under the patches restricted relative to the hydrostatic pressure of each grid
    // (cfd_amr::restrict_press_hydro): two-phase level set, gravity along z, one time step for all levels
    p->G8 = 1;
    p->G17 = 1;
    p->G9 = 1;
    p->G29 = 1;
    if(p->F30<=0 || p->F80>0 || p->F41>0 || p->F81>0 || !cfd_amr::scope(p,pgc))
    p->G9 = p->G29 = 0;
    if(p->W20!=0.0 || p->W21!=0.0 || p->W22==0.0 || p->G7!=0)
    p->G29 = 0;

    // F 48 (the narrow band of the level set, levelset_band.h): the reinitialisation reini_RK3 (F 40 3)
    // and the transport of the level set of momentum_rk with F 35 5.  At least the cells that read
    // the level set as a distance: the smoothed interface and the stencil next to it (F 45 + 3), the
    // flag of the mesh refinement (G 24 interface thicknesses), the band of the time step (N 57)
    // The free surface from the particles (F 81 1, 2): always. The particles set phi in the 2 cells at the
    // surface (pic_f::phi_build), the reinitialisation continues it from there, and nothing of F 81 reads
    // it further away than a few cells
    const bool picband = p->F81==1 || p->F81==2;

    if(picband && p->F48<=0.0 && (p->F40==3 || p->F40==23))
    p->F48=6.0;

    if(p->F48>0.0)
    {
        if((p->F30<=0 && !picband) || p->F80>0 || (p->F81>0 && !picband) || !(p->F40==3 || p->F40==23))
        {
            if(p->mpirank==0)
            cout<<"F 48 (the narrow band of the level set) needs the level set (F 30) with the reinitialisation F 40 3: not used"<<endl;
            p->F48=0.0;
        }
        else
        {
            double wmin = MAX(MAX(p->F45+3.0,p->G24*p->F45+1.0),p->N57+2.0);
            // G 28: the smoothed interface in cells of the finest level
            if(p->psi_rho>0.0)
            {
                const double h0 = (p->j_dir==0) ? 0.5*(p->DXM+p->DZM) : (1.0/3.0)*(p->DXM+p->DYM+p->DZM);
                wmin = MAX(wmin,p->psi_rho/(h0/pow(2.0,p->G1))+3.0);
            }
            if(p->F48<wmin)
            {
                if(p->mpirank==0)
                cout<<"F 48 "<<p->F48<<": the narrow band is at least F 45 + 3 (G 28: the interface width + 3), G 24 F 45 + 1 and N 57 + 2 cells: F 48 "<<wmin<<endl;
                p->F48=wmin;
            }
            if(p->mpirank==0 && !picband)
            cout<<"F 48 "<<p->F48<<": the level set in a narrow band, the reinitialisation"<<(p->F35==5 ? " and the transport" : " (the transport on all cells: F 35 is not 5)")<<" within "<<p->F48<<" cells of the free surface"<<endl;
        }
    }

    // N 67 (the face density of the pressure gradient p(n) in the momentum step): the one-step scheme N 40 5
    if(p->N67>0 && p->mpirank==0 && !(p->N40==5 && p->F30>0))
    cout<<"N 67 needs the one-step scheme N 40 5 with the level set (F 30): not used"<<endl;

    // N 57 (the time step with the band around the free surface) is in ietimestep and etimestep (level 0)
    // and in cfd_amr::timestep (the patches of the mesh refinement)
    if(p->N57>0.0 && p->mpirank==0 && (p->F30<=0 || p->N48==0))
    cout<<"N 57 needs the level set (F 30) and the adaptive time step (N 48 1): not used"<<endl;

    // N 54 (gravity out of the acceleration term of the time step) is in the Runge-Kutta momentum
    if(p->N54>0.0 && !mom_rk)
    {
        if(p->mpirank==0)
        cout<<"N 54 needs the Runge-Kutta momentum (N 40 2, 3, 4, 12, 13, 22, 23, 24, 33, 44, F 80 not 4): the time step with gravity (N 54 0)"<<endl;

        p->N54=0.0;
    }

    // the point-implicit VRANS resistance (B 268 1) is in momentum_rk, explicit for the other schemes
    if(!mom_rk && p->B268==1)
    {
    p->B268=0;

        if(p->mpirank==0 && (p->B200==1 || p->S10==2))
        cout<<"VRANS: B 268 1 needs momentum_rk, explicit resistance used"<<endl;
    }

    if((p->N40==3 || p->N40==23) && p->F80==4)
    pmom = new momentum_FC3_PLIC(p,a,pgc,pconvec,pdiff,ppress,ppois,pturb,psolv,ppoissonsolv,pflow,pheat,pconc,preini,pfsi);

    if(p->N40==13 && p->F80==4)
    pmom = new momentum_RK3_PLIC(p,a,pgc,pconvec,pdiff,ppress,ppois,pturb,psolv,ppoissonsolv,pflow,pheat,pconc,pfsi);

    if(p->N40==33 && p->F80==4)
    pmom = new momentum_FCC3_PLIC(p,a,pgc,pconvec,pdiff,ppress,ppois,pturb,psolv,ppoissonsolv,pflow,pheat,pconc,preini,pfsi);


}

void driver::patchBC_logic()
{
    if((p->B440>0 || p->B441>0 || p->B442>0) && p->A10==2)
    pBC = new patchBC_2D(p,pgc);

    if((p->B440>0 || p->B441>0 || p->B442>0) && p->A10==6)
    pBC = new patchBC(p,pgc);

    // NHFLOW: the semi-implicit step (A 510 11/12/13) only, on the slice faces as SFLOW (nhflow_momentum_SI::bc_setup)
    if((p->B440>0 || p->B441>0 || p->B442>0) && p->A10==5)
    {
        if(p->A534!=1)
        {
        if(p->mpirank==0)
        cout<<"!!! NHFLOW: patch boundary conditions (B 411-422 on B 440-442) only with the semi-implicit step (A 510 11/12/13) !!!"<<endl;
        exit(1);
        }

    pBC = new patchBC_2D(p,pgc);
    }

    if((p->B440==0 && p->B441==0 && p->B442==0) || (p->A10!=2 && p->A10!=5 && p->A10!=6))
    pBC = new patchBC_void(p);
}
