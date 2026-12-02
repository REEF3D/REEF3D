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

#include "control.h"
#include "lexer.h"

void control::parse(lexer* p)
{
    // REEF3D::HYDRO (R): SFLOW only so far
    if(A10!=2 && (R10>0 || R20>0.0 || R30>0 || R40>0 || R50>0 || R100>0))
    {
        if(p->mpirank==0)
        cout<<"!!! HYDRO keywords R 10 - R 106 work with SFLOW (A 10 2) only so far, they are ignored"<<endl;
    R10=R30=R40=R41=R50=R100=0;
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

    // mean set-down and return current (B 537): FNPF only. The beaches of the other solvers absorb
    // towards still water at rest (NHFLOW and SFLOW Riemann edge, relaxation zones), so the return
    // current has no outlet there; in NHFLOW with B 98 4 / B 99 3 the mean level went to -1.05 mm
    // against -0.35 mm of theory and +0.08 mm without B 537 (validation 27).
    if(B537>0 && A10!=3)
    {
        if(p->mpirank==0)
        std::cout<<"B 537: the mean set-down and return current are for FNPF (A 10 3) only, ignored"<<std::endl;

        B537=0;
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

    // floating bodies: low-storage RK3; with the CFD mesh refinement (G 1 > 0, SSP stages only)
    // the SSP-RK3 of the input (the bodies have its stage weights)
    if((N40==3 || N40==23 ) && X10>0 && G1==0)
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
