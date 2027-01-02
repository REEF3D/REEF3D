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

#include "control.h"
#include "lexer.h"

bool cfd_free_body(lexer*);     // a body with a free degree of freedom (driver_loop_cfd)

void control::parse(lexer* p)
{
    // REEF3D::HYDRO (R): SFLOW only so far
    if(A10!=2 && (R10>0 || R20>0.0 || R30>0 || R40>0 || R50>0 || R100>0 || R120>0 || R130>0))
    {
        if(p->mpirank==0)
        cout<<"!!! HYDRO keywords R 10 - R 130 work with SFLOW (A 10 2) only so far, they are ignored"<<endl;
    R10=R30=R40=R41=R50=R100=R120=R130=0;
    R20=0.0;
    }

    if(R100<0 || R100>2)
    {
        if(p->mpirank==0)
        cout<<"!!! HYDRO: R 100 "<<R100<<": 1 the catchment model alone, 2 coupled with SFLOW; ignored"<<endl;
    R100=0;
    }

    // I 45 <count>: the restart from the checkpoint of that step, otherwise as I 45 1
    if(I45>1)
    {
        I45_count=I45;
        I45=1;
    }

    // I 30 2 (masked full initialization) is FNPF only: the other models use I 30 1
    if(I30==2 && A10!=3)
    I30=1;

    if(B98==1)
    B98=2;
    
    else if(B98==3 && A10==5)// && p->B92<20 && p->B92>29) 
    B98=4;
    
    else if(B98==5 && A10==5)
    B98=3;

    // SFLOW semi-implicit: theta where A 227 is not given. 0.55 lets rivers, tides and surge settle, but damps waves by
    // about (theta - 1/2) w^2 dt per second, w = 2 pi/T: a wave of 2 s lost 9 % of its height over 15 m at 77 steps per
    // period, 21 % at 33 steps. With generated waves (B 90, B 92 with a zone or an edge B 98): 0.5, no damping in time.
    // The same for the waves of a ship (X 10 3): at a bank 3.5 m beside a hull of 2 m they had a third of their height with
    // 0.55. With an inflow (B 60) 0.55, the river has to settle
    if(A227<0.0)
    {
    const bool waves = B90>0 && B92>0 && B98>=2;
    const bool ship = X10==3 && B60==0;

    A227 = (A10==2 && (waves || ship)) ? 0.5 : 0.55;
    }

    // mean set-down and return current (B 537): FNPF, or NHFLOW / SFLOW with the beach relative to the
    // wave theory (B 532 1, B 99 3 / 4). The beaches of the other solvers absorb towards still water at
    // rest (Riemann edge, relaxation zones), so the return current has no outlet there; in NHFLOW with
    // B 98 4 / B 99 3 the mean level went to -1.05 mm against -0.35 mm of theory and +0.08 mm without
    // B 537 (validation 27).
    if(B537>0 && A10!=3 && !(B532==1 && (A10==5 || A10==2) && (B99==3 || B99==4)))
    {
        if(p->mpirank==0)
        std::cout<<"B 537: the mean set-down and return current need FNPF (A 10 3) or B 532 1 with B 99 3 / 4, ignored"<<std::endl;
        
        B537=0;
    }
    
    // NHFLOW active generation (B 98 3 / 4) with B 537: the flux of the generating edge over the actual depth
    // (A 515 2). The still-water flux of A 515 1 / 4 carries no wave mass flux and not its slow modulation, so
    // with the return current the boundary drained the flume (mean level -1.0 mm against -0.35 mm of the
    // set-down) and it sent a free long wave of 0.6 mm (a quarter of the bound wave) into the flume; with
    // A 515 2: -0.40 mm and 0.16 mm (validation 28).
    if(B537==1 && A10==5 && (B98==3 || B98==4) && A515!=2)
    {
        if(p->mpirank==0)
        std::cout<<"B 537 with NHFLOW active generation: A 515 "<<A515<<" -> 2 (flux over the actual depth)"<<std::endl;
        
        A515=2;
    }
    
    // B 533: the mean wave mass flux out of the NHFLOW generating edge needs the flux over the actual depth
    if(B533==1 && (A10!=5 || A515!=2))
    {
        if(p->mpirank==0)
        std::cout<<"B 533: for NHFLOW with A 515 2 only, ignored"<<std::endl;
        
        B533=0;
    }

    if(X10>0)
    D22=2;

    if(F80>0 && F35>0)
    F35=0;

    G501=0;
    if(S10>0 || p->toporead>0 || p->solidread==1)
    G501=1;

    if(A10==3 || A10==5)
    G502=1;

    if(I10==1)
    {
        I11=1;
        I12=2;
        I13=1;
    }
    else if(I10==2)
    {
        I11=2;
        I12=2;
        I13=1;
    }

    if(I40>0)
    {
        I10=0;
        I11=0;
        I12=0;
        I13=0;
    }

    if(T10==0)
    I13=0;

    // T 46 I L: the prescribed turbulence is also the initial field, so the turbulence is initialised (as I 10 1)
    if(T46_I>0.0 && T10>0 && I40==0)
    I13=1;

    // N 40 not given: SSP-RK3 (N 40 3). A CFD run with a floating body and the mesh refinement (G 1): the one-step scheme
    // N 40 5. The loads of N 40 3 need the artificial added mass X 197 there (driver_logic_cfd), which holds a light body
    // back when it meets the water: a box of density 100 dropped from 5 cm went 115 mm down, with N 40 5 81 mm, on the fine
    // grid without refinement 77 mm; and N 40 5 takes about a third of the time (validation CFD AMR speed/49). Not where
    // N 40 5 is not available (VOF F 80, F 300, Z 10, E 10, heat and concentration with refinement) or not tested with
    // bodies (PIC F 81, W 30, W 90, X 198)
    if(N40<0)
    {
        N40=3;

        if(A10==6 && G1>0 && F30>0 && cfd_free_body(p)
           && F80==0 && F81==0 && F300==0 && Z10==0 && E10==0 && H10==0 && C10==0 && W30==0 && W90==0 && X198==0)
        {
            N40=5;

            if(p->mpirank==0)
            cout<<"N 40 not given, floating body with mesh refinement (G 1): the one-step scheme N 40 5 (N 40 3 for SSP-RK3)"<<endl;
        }
    }

    // N 59, N 63 not given: with the one-step scheme N 40 5 and the level set of two phases the momentum goes with the mass flux
    // (N 59 2) and the level set with the scheme of F 35 in SSP-RK3 stages (N 63 3). Without it the crest of a wave takes on the
    // velocity of the air: the spilling breaker of Ting & Kirby had its largest wave at 15.7 m, measured 12.7 m, with N 59 2 and
    // N 63 3 at 12.8 m (PICFSF validation 47). Not where N 59 is not available (driver_logic_cfd) or has no density jump (F 41)
    const bool twophase = (A10==6 && F30>0 && F80==0 && F81==0 && F41<=0 && F300==0 && H10==0 && C10==0 && W30==0 && W90==0);

    if(N59<0)
    N59 = (N40==5 && twophase) ? 2 : 0;

    if(N63<0)
    N63 = (N40==5 && twophase) ? 3 : 0;

    // N 70 not given: with them the momentum of breaking fronts back to its column (momentum_column.cpp); not by itself with a
    // device (N 60), where the convection would go to the CPU for it
    if(N70<0)
    N70 = (N40==5 && twophase && N59>0 && N60==0) ? 1 : 0;

    // D 32 not given: closed solids and bed with the free surface from the particles (F 81 1, 2). The particles in the half cell at a
    // wall take up to half of their velocity from the face behind it. With closed walls that is the velocity along the wall
    // (pic_f::wall_velocity), with the open ones (D 32 0) the 0 of the forcing: in the culverts of a lock, 2 cells wide and high,
    // the grid had 0.84 m/s and the particles 0.62 m/s, and the chamber filled 27 % too slowly (validation PICFSF/67)
    if(D32<0)
    D32 = (A10==6 && F30>0 && (F81==1 || F81==2) && D1!=2) ? 2 : 0;

    // F 91, F 92 not given: VOF PLIC with the conservative momentum (N 40 33) needs the density of the faces from the
    // reconstructed interface and a low threshold for its velocity, for the same reason (the same breaker: 14.5 m with F 91 0.1,
    // F 92 2, 13.0 m with 0.01, 3)
    if(F92<0)
    F92 = (F80==4 && N40==33) ? 3 : 2;

    if(F91<0.0)
    F91 = (F80==4 && N40==33) ? 0.01 : 0.1;

    // X 28 not given: the added mass of the bodies in every step. CFD in two phases (X 14 11): in every fifth, which gave the
    // same motion as every step, also for a light box dropped onto the water (validation CFD AMR speed/52); the single
    // phase, where the water meets a hull without air in between, and the particles (F 81) in every step
    if(X28<0)
    X28 = (A10==6 && F41!=1 && F81==0) ? 5 : 1;

    // floating bodies: low-storage RK3; with the CFD mesh refinement (G 1 > 0, SSP stages only)
    // the SSP-RK3 of the input (the bodies have its stage weights). So with the free surface from the particles
    // (F 81 1, 2): they move in the stages of SSP-RK3 (F 76 1), and their convection is a source of its
    // stages (pic_f::stage_convection). With the low-storage scheme they moved once per step, which damps
    // the waves, and the pressure at the end of the step had no part of their convection
    if((N40==3 || N40==23 ) && X10>0 && G1==0 && !((F81==1 || F81==2) && N40==3))
    N40=4;
    else if(N40==13 && X10>0)
    N40=44;

    // N 40 14 (low-storage RK3, before with its own time loop and momentum classes) is N 40 44
    if(N40==14)
    N40=44;

    if(S10>=1 || p->toporead==1)
    P27=1;
    
    // A 550 1, 3, 4: the breaking viscosity acts through the implicit diffusion (before A550>1, so that
    // A 550 1 without A 512 2 computed vb but never used it)
    if(A550==1 || A550>=3 || A560>0)
    A512=2;
}
