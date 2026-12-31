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

#include"CPM.h"
#include"lexer.h"
#include"ghostcell.h"
#include<cmath>

/*--------------------------------------------------------------------
control parameters without a meaning for CPM: the run stops at the start with the card and the reason.
They gave a division by zero, a time step of zero or an endless loop later on, or a bed that never moves.
--------------------------------------------------------------------*/
void CPM::input_check(lexer *p, ghostcell *pgc)
{
    if(p->Q11!=2)
    return;
    
    int nerr=0;
    
    // written so that a NaN fails as well
    auto need = [&](bool ok, const char *card, double val, const char *txt)
    {
        if(ok)
        return;
        
        ++nerr;
        
        if(p->mpirank==0)
        cout<<"CPM input error: "<<card<<" = "<<val<<": "<<txt<<endl;
    };
    
    need(p->S20>0.0, "S 20", p->S20, "the grain size must be > 0");
    need(p->S22>p->W1, "S 22", p->S22, "the sediment density must be larger than the water density W 1");
    need(p->S24>0.0 && p->S24<1.0, "S 24", p->S24, "the porosity must be between 0 and 1");
    need(p->S14>0.0, "S 14", p->S14, "the particle CFL number must be > 0");
    need(p->Q18>0.0, "Q 18", p->Q18, "the CFL number of the particle stress must be > 0");
    need(p->Q28>=1, "Q 28", p->Q28, "at least one sub-step is needed");
    need(p->Q26>0.0 && p->Q26<=1.0, "Q 26", p->Q26, "the threshold of the bed must be in (0,1]");
    need(p->Q94>=0, "Q 94", p->Q94, "the number of the realisation must not be negative");
    need(p->Q95==0 || p->Q95==1, "Q 95", p->Q95, "0 or 1");
    
    if(p->Q12==2)
    {
        need(p->Q36>0.0, "Q 36", p->Q36, "the friction coefficient mu_s must be > 0");
        need(theta_max>theta_0, "Q 32", theta_max, "the close packing must be larger than the packing of the bed 1 - S 24");
    }
    
    if(p->Q58>0)
    {
        need(p->Q60>0.0, "Q 60", p->Q60, "the critical Shields number must be > 0");
        need(p->Q62>0.0, "Q 62", p->Q62, "the hop length must be > 0");
        need(p->Q64>0.0, "Q 64", p->Q64, "the mobile surface layer needs a thickness > 0");
        need(p->Q65>=0.0, "Q 65", p->Q65, "the morphological factor must not be negative");
        need(sqrt(p->W20*p->W20 + p->W21*p->W21 + p->W22*p->W22)>0.0, "W 22", p->W22, "the bedload layer needs gravity");
    }
    
    if(nerr>0)
    {
        if(p->mpirank==0)
        cout<<"CPM: "<<nerr<<" input error"<<(nerr>1?"s":"")<<", the run stops."<<endl;
        
        pgc->final(true);
        exit(1);
    }
}

// a parcel or a force that is not a number: where and what, then all ranks stop
void CPM::nan_stop(lexer *p, int q, const char *where)
{
    cout<<"CPM: value that is not a number ("<<where<<"), rank "<<p->mpirank<<" step "<<p->count<<" parcel "<<q<<endl;
    cout<<"  X: "<<P.X[q]<<" "<<P.Y[q]<<" "<<P.Z[q]<<"  U: "<<P.U[q]<<" "<<P.V[q]<<" "<<P.W[q]<<"  d: "<<P.D[q]<<" weight: "<<P.Wt[q]<<" hop: "<<P.Hop[q]<<endl;
    cout<<"  fluid velocity at the parcel: "<<uf<<" "<<vf<<" "<<wf<<"  drag: "<<Dpx<<"  Ts: "<<Tsval<<endl;
    cout<<"  gradient of the pressure: "<<dPx_val<<" "<<dPy_val<<" "<<dPz_val<<"  of the particle stress: "<<dTx_val<<" "<<dTy_val<<" "<<dTz_val<<endl;
    
    if(uf!=uf || vf!=vf || wf!=wf || dPx_val!=dPx_val || dPz_val!=dPz_val)
    cout<<"  the flow is not a number: the fluid solution failed first"<<endl;
    
    cout.flush();
    MPI_Abort(MPI_COMM_WORLD,1);
    exit(1);
}
