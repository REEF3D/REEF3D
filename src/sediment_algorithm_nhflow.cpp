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

#include"sediment_f.h"
#include"sediment_fdm.h"
#include"lexer.h"
#include"soil_stress.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"ioflow.h"
#include"topo.h"
#include"reinitopo.h"
#include"nhflow_suspended.h"
#include"nhflow_diffusion.h"
#include"nhflow_scalar_convection.h"
#include"bedload.h"
#include"bedconc_VR.h"
#include"bedshear.h"
#include"sandslide.h"
#include"topo_relax.h"
#include"bedslope.h"
#include"bedshear_reduction.h"
#include"bedload_direction.h"
#include"sediment_roughness.h"
#include"sediment_mixture.h"
#include"sediment_waves.h"
#include"bedload_waves.h"
#include"seastate_nhflow.h"

void sediment_f::sediment_algorithm_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, ioflow *pflow)
{
    starttime=pgc->timer();
    
    ++p->sediter;
    
    // mesh refinement, multi-block grids: all grids together (sediment_amr.cpp)
    if(grids!=nullptr)
    {
    grids->sediment_step_nhflow(p,d,pgc,pflow,this);
    }
    else
    {
    // prep NHFLOW -------
    prep_nhflow(p,d,pgc);
    
    // waves of SEASTATE with the radiation stress (S 110 1, S 119 0): the Eulerian current of the bottom layer
    if(pwaves!=nullptr)
    pwaves->eulerian_nhflow(p,d,pgc,s);
    
    // bedslope cds ******
    pslope->slope_cds(p,pgc,s);
    
    // bedslope reduction ******
    preduce->start(p,pgc,s);
    
    // bed roughness -------
    pks->start(p,pgc,s,d->WL);
    
    // bedshear stress -------
	pbedshear->taubed(p,d,pgc,s);
    
    // waves (S 110): the wave parameters, the wave and current bed shear stress
    if(pwaves!=nullptr)
    {
    pwaves->start(p,d->wave,pgc,s);
    pwaves->bedshear(p,pgc,s);
    }
    
    // seepage through the beach (S 150): the modified Shields parameter, the infiltration into the bed
    if(p->S150>0 && p->geo_curv==0)
    seepage_nhflow(p,d,pgc);
    
    // transient pore pressure, the upward gradient of the rundown (S 156)
    if(p->S156>0.0 && p->geo_curv==0)
    porepressure_nhflow(p,d,pgc);
    
    pbedshear->taucritbed(p,d,pgc,s);

    // the critical Shields number from the seepage at the bed (soil stress model, S 218)
    if(p->S218>0 && soil_stress::instance!=nullptr)
    soil_stress::instance->critical_shields(p,s);
    
    // wave formulas (S 11 6-9): the depth-averaged current of the log profile through the bottom layer
    if(pbedw!=nullptr)
    sediment_waves::depth_mean_nhflow(p,pgc,s);
    
    // bedload *******
    if(s->pmix==nullptr)
    pbed->start(p,pgc,s);
    
    if(s->pmix!=nullptr)
    s->pmix->bedload_fractions(p,pgc,s,pbed);
    
    // wave formulas (S 11 6-9): the Exner step in the direction of the transport
    if(pbedw!=nullptr)
    transport_direction(p,pgc,1);
    
    // bedload_direction *******
    pbeddir->start(p,pgc,s);
    
    // suspended load -------
    pcbed->start(p,pgc,s);
    
    // thin water (S 131, S 132): limits of the bed load and the pick-up
    thin_water(p,pgc,1);
    
    // S 134 1: no pick-up where the bed is at the solid surface
    no_pickup(p);
	
    // relax *******
	prelax->start(p,pgc,s);
    
    // suspended load: the mean exchange rate of several flow steps since the last bed update (S 62 1)
    pnhfsusp->bed_rate(p,pgc,s);
    
    // Exner *******
    ptopo->start(p,pgc,s);
    p->sedtime+=p->dtsed;
    
    pnhfsusp->bed_done(p,s);
    
    if(pbedw!=nullptr)
    transport_direction(p,pgc,0);
    
    // sandslide ********
    drained_slope_nhflow(p,d,pgc);

    if(p->sediter%p->S94==0)
    pslide->start(p,pgc,s);
    
    // S 134 1: no sediment out of the solids
    rigid_bed(p,pgc,d->bed);

    // relax *******
	prelax->start(p,pgc,s);
    
    // update sflow  --------
    update_nhflow(p,d,pgc,pflow);
    }
    
    // sediment print
    print_probes(p,pgc,s,pflow);
    
    // sediment log
    sedimentlog(p);
    
    if(s->pmix!=nullptr)
    s->pmix->print_log(p,pgc);
    
    
    if(p->mpirank==0 && p->count>0)
    cout<<"Sediment Iter: "<<p->sediter<<" Sediment Timestep: "<<p->dtsed<<"  Total Time: "<<setprecision(7)<<p->sedtime<<endl;

	if(p->mpirank==0)
    cout<<"Sediment CompTime: "<<setprecision(5)<<pgc->timer()-starttime<<endl;
}

void sediment_f::start_susp_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, ioflow *pflow, solver *psolv)
{
    // multi-block grids: all grids together (nhflow_amr_susp.cpp)
    if(grids!=nullptr && grids->susp_step_nhflow(p,d,pgc,pflow,psolv,this))
    return;

    pnhfsusp->start(p,d,pgc,pnhfsuspdisc,pnhfsuspdiff,psolv,pflow,s);
}




