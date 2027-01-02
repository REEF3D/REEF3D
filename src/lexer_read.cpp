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

#include"lexer.h"
#include"ghostcell.h"
#include<fstream>
#include<string>

void lexer::lexer_read(ghostcell *pgc)
{
    ii_recv=ii_send=0;
    dd_recv=dd_send=0;

    if(mpirank==0)
    control::read_control(this);

    // SFLOW: A 212 not given in ctrl.txt -> horizontal diffusion when a turbulence model is on (A 260 > 0), so that the
    // eddy viscosity reaches the momentum equations: explicit (A 212 1) with the explicit step A 210 2/3, implicit
    // (A 212 2) with the semi-implicit step A 210 11/12/13 (the explicit limit 0.2/(nu (1/dx^2+1/dy^2)) would set its
    // time step: C6 bend with k-epsilon 1e-4 s instead of 2.6e-3 s; the algebraic models A 260 3/4 stay explicit, they
    // are computed by each grid in its explicit diffusion on curvilinear and refined grids); no diffusion otherwise
    if(mpirank==0 && A212<0)
    {
    const bool si = (A210==11 || A210==12 || A210==13);
    A212 = (A260>0) ? ((si && (A260==1 || A260==2)) ? 2 : 1) : ((A246==4) ? 2 : 0);   // A 246 4: the breaking viscosity acts through the implicit diffusion (explicit: the viscosity grows within the step beyond the limit of the step)
    }

    // FNPF: A 316 not given -> the first-order wet-dry gradient fallback only with the moving wet-dry front
    // (A 343 2/3); with the static coastline (A 343 0/1) the legacy zero gradient: the fallback lowered the
    // wave heights at the gauges of static-coastline cases and made them unstable without coastline viscosity
    if(mpirank==0 && A316<0)
    A316 = (A343>=2) ? 1 : 0;

    // SFLOW: A 210 11 / 12 / 13 the semi-implicit theta step (sflow_momentum_SI, A 227, A 228, wetting and drying A 243) with a
    // one-step (BCG advection) / SSP-RK2 / RK3 predictor of the explicit terms; inside REEF3D A226 = 1 marks the semi-implicit
    // step and A210 = 1 / 2 / 3 is its predictor (A 226 itself is no longer a ctrl.txt key)
    if(mpirank==0 && (A210==11 || A210==12 || A210==13))
    {
    A226 = 1;
    A210 -= 10;
    }

    // NHFLOW: the drag of the vegetation (A 239 1) is part of the VRANS step (vrans_nhflow_f); without porous structures (B 210
    // - B 230) the porosity stays 1
    if(mpirank==0 && A10==5 && A239==1 && B200==0)
    B200 = 1;

    // SFLOW: any other A 210 would run the explicit RK3 step without a word (sflow_f_logic: A210 != 2 -> RK3)
    if(mpirank==0 && A10==2 && A226==0 && A210!=2 && A210!=3)
    {
    cout<<"!!! ctrl.txt: A 210 "<<A210<<" is not a SFLOW time scheme: explicit A 210 2 / 3 (SSP-RK2 / RK3), semi-implicit A 210 11 / 12 / 13 (one-step / SSP-RK2 / SSP-RK3 predictor) !!!"<<endl;
    exit(1);
    }

    // N 47 not given in ctrl.txt -> 0.3; SFLOW A 210 11 (inside A226 = 1, A210 = 1): 0.5, the flow Courant number at most
    // 0.4 there (sflow_timestep_SI: u dt/dx <= 0.8 N 47), the accuracy limit of the one-step predictor at bores; with 0.3 a
    // flow-limited run took 1.5 - 2.6 times as long as A 210 13 for the same time error
    if(mpirank==0 && N47<0.0)
    N47 = (A10==2 && A226==1 && A210==1) ? 0.5 : 0.3;

    // N 15 not given in ctrl.txt -> 1 for CFD, 0 otherwise.  The CFD pressure correction is Neumann at every face with a
    // prescribed normal velocity (poisson_pcorr), its smooth modes are left to the coarsest level of REEFMG, and that
    // level grows with the ranks: without the agglomerated coarse solve the iterations grow with them (2D wave tank,
    // 1600 x 80 cells, 1 / 4 / 8 / 16 ranks: 4.0 / 6.2 / 8.9 / 14.4 iterations per solve, with it 4.0 / 4.7 / 5.3 / 6.0;
    // reefmg::start_solver5, cfd_amr::pr_setup).  FNPF and NHFLOW have the Dirichlet free surface and do not need it
    if(mpirank==0 && N15<0)
    N15 = (A10==6) ? 1 : 0;

    // SFLOW semi-implicit with the rheology core (W 120): the gravity wave Courant number 2 when A 228 is not given (10
    // otherwise). The friction factor of the step comes from eta^n; at Courant number 10 the slope relaxes within the
    // step and the yield stress no longer holds the material (the Carbopol deposit of Validation/rheology 02 ran 25 %
    // too far), at 2 the deposit, the arrest and the accelerations equal the explicit runs (case 10)
    if(mpirank==0 && A10==2 && A226==1 && W120>0 && A228==0.0)
    {
    A228 = -2.0;
    cout<<"SFLOW A 210 11/12/13 with W 120: A 228 -2 (gravity wave Courant number 2 for the friction of the step)"<<endl;
    }

    // SFLOW: wetting and drying is A 243 for both schemes; the semi-implicit step (A 210 12/13) runs its Newton
    // iteration on the wet pattern (Casulli 2009) for A 243 > 0 (inside REEF3D: A229 = 1; A 229 itself is no longer a
    // ctrl.txt key)
    if(mpirank==0)
    A229 = (A243>0) ? 1 : 0;

    // NHFLOW: A 510 11 / 12 / 13 the semi-implicit theta step (nhflow_momentum_SI, A 535, A 536) with a one-step (BCG
    // advection) / SSP-RK2 / SSP-RK3 predictor of the explicit terms; inside REEF3D A534 = 1 marks the
    // semi-implicit step and A510 = 1 / 2 / 3 its predictor (A 534 itself is no longer a ctrl.txt key)
    if(mpirank==0 && (A510==11 || A510==12 || A510==13))
    {
    A534 = 1;
    A510 -= 10;
    }

    // NHFLOW: X 13 not given in ctrl.txt -> 1 for a floating body in the semi-implicit step. With X 13 0 the level of the
    // columns under the hull is their own, centimetres off that of the columns next to them. Their layers then do not line
    // up, the water below the keel is shut in, and the load on the hull alternates from step to step and grows (moored
    // cylinder of 23 N in waves: 10^2 to 10^5 N in four of six runs, CORAL validation 133). X 13 0 keeps it off
    if(mpirank==0 && X13<0)
    X13 = (A10==5 && A534==1 && X10==1 && X15>=0 && X15<=7 && X16==0 && G1==0 && G50==0) ? 1 : 0;

    // CFD: D 22 not given in ctrl.txt.  D 22 1 takes the gradient at the walls off and leaves the wall stress to the wall
    // law (B 10); without the law the walls and the solids are free slip.  A laminar flow (T 10 0) without it gets no-slip
    // walls (D 22 2): Stokes flow through an array of cylinders came out 11 times too fast with D 22 1 (diff_forced.h).
    // Not with slip walls (B 20 1) and not with a sediment bed (S 10 1, CPM)
    if(mpirank==0 && D22<0)
    {
    D22 = (A10==6 && T10==0 && B10==0 && B20!=1 && S10!=1 && Q10==0) ? 2 : 1;

    if(D22==2 && D20==2)
    cout<<"D 22 2: no-slip walls in the implicit momentum diffusion (laminar, T 10 0, without the wall law, B 10 0; D 22 1 for free slip)"<<endl;
    }

    // CFD: W 130 > 0 the rheology core; inside REEF3D W90 > 0 selects the rheology fluid update, density and
    // pressure classes of the CFD logic (W 90 itself stays the legacy model when W 130 is 0)
    if(mpirank==0 && A10==6 && W130>0)
    {
        if(W90>0)
        cout<<"W 130 "<<W130<<" replaces W 90 "<<W90<<endl;
        
    W90 = 1;
    W110 = 1;
    
    // the implicit momentum diffusion with viscosity contrasts of 1e4 - 1e7 needs many more solver iterations than
    // the default cap: with N 46 250 the u, v, w systems stop unconverged and the yield surfaces oscillate
        if(N46<2000)
        {
        cout<<"W 130: N 46 "<<N46<<" -> 2000 (solver iterations of the implicit momentum diffusion with the rheology)"<<endl;
        N46 = 2000;
        }

    // the wall boundary of the implicit diffusion: D 22 1 folds the wall ghost cells into the diagonal (zero
    // gradient), which leaves the wall stress to the log law of bcmom; a viscous or viscoplastic material has no wall
    // law and slipped freely along the walls (viscous gravity current, case 09 of Validation/rheology: front 0.31 m at
    // 1 s against 0.14 m of Huppert 1982). D 22 2 takes the ghost cells of the boundary conditions (no slip)
        if(D22==1)
        {
        cout<<"W 130: D 22 1 -> 2 (no-slip walls in the implicit momentum diffusion; D 22 1 is free slip for viscous flows)"<<endl;
        D22 = 2;
        }
    }
    
    // CFD rheology: the effective pressure W 131, by default 3 (the interface band holds) with the three-phase model
    // and with the rheology core in two phases (W 130): with W 131 2 a mu(I) wedge at 15 deg (friction angle 20.9 deg)
    // did not stay at rest, its band flowed down the surface, the toe advanced 70 mm in 2 s and drove a jet of air at
    // 0.8 m/s (W 131 3: 0, 0.05 m/s); the two-phase collapses slumped after the arrest and kept their deposit slopes
    // 4-6 deg below the friction angle (Validation/rheology 07: with W 131 3 and the side walls of the channel 20.8 deg
    // at a = 0.5, repose 22 deg); 2 otherwise (the legacy model W 90)
    if(mpirank==0 && W131<0)
    W131 = (A10==6 && (W140>0 || W130>0)) ? 3 : 2;

    // CFD three-phase slide model (W 140): the slide phase takes its rheology from the core (W 130)
    if(mpirank==0 && A10==6 && W140>0 && W130<=0)
    {
    cout<<"!!! ctrl.txt: W 140 (three-phase slide) needs the rheology of the slide, W 130 1 - 5 (W 130 1 with W 125 0 K 1 is Newtonian) !!!"<<endl;
    exit(1);
    }

    // CFD: the dynamic form of the implicit momentum diffusion (D 24) for the rheology core and the three-phase
    // model: across the density jump between a viscous material and air or water the kinematic form
    // div(nu (grad u + grad u^T)) gets the stress wrong by the density ratio
    if(mpirank==0 && D24<0)
    {
    // harmonic shear viscosities (D 24 2): the HB film under air within 1.1 % of the exact profile (arithmetic 2.2 %,
    // kinematic 92 %, Validation/rheology 11), and the explicit cross terms of the air next to a viscous material
    // stay small (arithmetic: mu of the material / rho of the air)
    // (else decided below, with the grid: an open channel in a tilted frame)
    D24 = (A10==6 && (W130>0 || W140>0)) ? 2 : -1;

        if(D24>0)
        cout<<"W 130/W 140: D 24 2 (dynamic form of the implicit momentum diffusion, harmonic shear viscosities)"<<endl;
    }

    if(mpirank==0 && A10==6 && D24>0 && D20!=2)
    cout<<"D 24 "<<D24<<" acts in the implicit momentum diffusion D 20 2 only (D 20 "<<D20<<")"<<endl;

    // CFD: the legacy rheology source terms W 110 2 - 7 are retired (inconsistent units and directions, only with the
    // void inflow): the viscosity form W 110 1, or the rheology core W 130
    if(mpirank==0 && A10==6 && W90>0 && W110>=2)
    {
    cout<<"!!! ctrl.txt: W 110 "<<W110<<" is retired: the rheology acts through the viscosity (W 110 1), see the rheology core W 130 !!!"<<endl;
    exit(1);
    }
    
    // NHFLOW: A 519 not given in ctrl.txt -> bed friction (log law in the bottom layer) with a turbulence model (A 560)
    // or sediment transport (S 10): without it the flow slips over the bed, the velocity profile of an open channel
    // stays a plug and the bed shear stress of the sediment is too high; no bed friction otherwise (the previous default)
    if(mpirank==0 && A519<0)
    A519 = (A560>0 || S10>0) ? 1 : 0;

#ifndef REEF3D_USE_HYPRE
    // built without hypre (the default; hypre is opt-in via make HYPRE=1): the hypre solvers N 10 10-39 are replaced by REEFMG (N 10 1)
    if(mpirank==0 && N10>=10)
    {
        std::cout<<"N 10 "<<N10<<": this build has no hypre (hypre is opt-in: make HYPRE=1), using REEFMG (N 10 1)"<<std::endl;
        N10=1;
    }
#endif

    // the buffers have to hold the values of all repeated keys (F 72, A 581, R 40, P 51, ...): at most the number of
    // words in ctrl.txt on top of the single keys. With a fixed size, 6378 boxes F 72 wrote past the end of the
    // buffer, with no message: a corrupted heap, and a NaN in the solver some steps later
    if(mpirank==0)
    {
        std::ifstream words("ctrl.txt");
        std::string w;
        while(words>>w)
        ++ctrlsize;
    }
    ctrlsize = pgc->globalimax(ctrlsize);

    Iarray(ictrl,ctrlsize);
    Darray(dctrl,ctrlsize);

    if(mpirank==0)
    control::ctrlsend();

    pgc->globalctrl(this);

    if(mpirank>0)
    control::ctrlrecv();

    del_Iarray(ictrl,ctrlsize);
    del_Darray(dctrl,ctrlsize);

    read_grid();

    // CFD, D 24 not given and no rheology: the dynamic form also for water under air in a tilted frame (W 20 or
    // W 21 with the initial water level F 60 below the top of the grid: an open channel with a bed slope, a film).
    // The air above takes the same acceleration as the water, and the kinematic form hands its momentum down as if
    // the air had the density of the water: a periodic channel with a slope was driven by rho_water g_x (h + h_air)
    // instead of rho_water g_x h (bed shear stress 2.30 and 1.20 times the momentum balance with 7 cm and 1 cm of air
    // over 5 cm of water; 1.001 with D 24 1 or 2; CPM validation 63). Without air (a lid: F 60 above the grid) or
    // without W 20 and W 21 nothing changes
    if(D24<0)
    {
        const bool tilted = A10==6 && D20==2 && F30>0 && (W20!=0.0 || W21!=0.0) && F60>-1.0e19 && F60<global_zmax-1.0e-9;

        D24 = tilted ? 2 : 0;

        if(tilted && mpirank==0)
        cout<<"W 20/W 21 with air above the water (F 60 "<<F60<<" m below the top of the grid): D 24 2 (dynamic form of the implicit momentum diffusion); D 24 0 for the kinematic form"<<endl;
    }

    control::parse(this);

    lexer_ini();
}
