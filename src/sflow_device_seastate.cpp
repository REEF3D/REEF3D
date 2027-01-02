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

#include"sflow_device.h"
#include"sflow_device_si_kernels.h"
#include"seastate_sflow.h"
#include"met_forcing.h"
#include"lexer.h"
#include"fdm2D.h"
#include<algorithm>

//  REEF3D::SEASTATE with SFLOW on the device (A 750 1/2, N 60).  The wave model runs as with the CPU path: in-process (A 750 1)
//  or as its own model in the same MPI job (A 750 2), on the CPU or, with N 60 of its own, on the GPU (seastate_device).
//  Every coupling interval (A 706) sflow_f::device_waves takes the level and the velocities from the device
//  (seastate_coupling::step_due), the wave step or the exchange runs on the host, and the wave force, div(M) and the
//  roughness of the sea state go back.  In between the device holds them; the ramp (A 752) is of the step.

void sflow_device::waves_set(lexer *p,fdm2D *b)
{
    if(P.wvf==0 || b->wave==nullptr)
    return;

    std::string e;
    be->sync(e);

    const slice4 &Fw=b->wave->force_x(), &Gw=b->wave->force_y(), &dM=b->wave->div_m();
    const slice4 *z0=(P.wvf&4)!=0 ? b->met->wave_roughness() : nullptr;

    for(long q=0;q<N;++q)
    {
        const long h=q+qo;
        set(SIA_WVF,7*q,Fw.V[h]);
        set(SIA_WVF,7*q+1,Gw.V[h]);
        set(SIA_WVF,7*q+2,dM.V[h]);
        set(SIA_WVF,7*q+3,z0!=nullptr ? z0->V[h] : -1.0);

        set(SIA_WVF,7*q+4,b->wave->stokes_x().V[h]);
        set(SIA_WVF,7*q+5,b->wave->stokes_y().V[h]);
        set(SIA_WVF,7*q+6,b->wave->breaker_speed().V[h]);

        //  the orbital motion at the bed in the bed friction (seastate_coupling::friction_speed2), the ramp in the kernels
        const double ur=b->wave->orbital().V[h], uw2=1.16*1.16*ur*ur;
        set(SFA_KS2,2*q+1,uw2);
        if(si)
        set(SIA_KS,2*q+1,uw2);
    }

    //  W 207 7: the table of the Charnock roughness (met_forcing::charnock)
    if(z0!=nullptr)
    {
        const std::vector<double> &c=b->met->charnock_table();
        for(long k=0;k<3001;++k)
        set(SIA_Z0C,k,k<(long)c.size() ? c[k] : 0.0);
    }
}

void sflow_device::waves_step(double ramp)
{
    if(P.wvf==0)
    return;

    P.wvr=ramp;

    const int a[5]={SFA_FC,SIA_WVF,SFA_WET0+wc,(P.wvf&2)!=0 ? SIA_WVS : SFA_FC,(P.wvf&10)!=0 ? SIA_WVJ : SFA_FC};
    launch(XK_WVF,a,5,nj,ni);
}

//  the part of the vortex force (A 751 2) with the current, from that of the stage (seastate_sflow::vortex), and the mixing by
//  the breaking waves (seastate_sflow::mixing), before the momentum of every stage; E, L, W: the level and the wet flags of the
//  stage
void sflow_device::waves_vortex(int E,int L,int W)
{
    if((P.wvf&10)==0)
    return;

    const int a[13]={SFA_FC,SIA_WVJ,SIA_WVF,SFA_U,SFA_V,W,SFA_FL,SFA_RDX,SFA_RDY,SFA_MET,E,L,SFA_DEP};
    launch(XK_WVJ,a,13,ny,nx);
}
