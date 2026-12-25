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

#include"sediment_f.h"
#include"sediment_fdm.h"
#include"lexer.h"
#include"soil_stress.h"
#include"fdm.h"
#include"ghostcell.h"
#include"ioflow.h"
#include"topo.h"
#include"reinitopo.h"
#include"suspended.h"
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

void sediment_f::sediment_algorithm_cfd(lexer *p, fdm *a, ghostcell *pgc, ioflow *pflow, reinitopo *preto, solver *psolv)
{
    starttime=pgc->timer();
    
    ++p->sediter;
    
    // prep CFD -------
    prep_cfd(p,a,pgc);
    
    // bedslope cds ******
    pslope->slope_cds(p,pgc,s);
    
    // bedslope reduction ******
    preduce->start(p,pgc,s);
    
    // bed roughness -------
    pks->start(p,pgc,s,a->WL);
    
    // bedshear stress -------
	pbedshear->taubed(p,a,pgc,s);
    pbedshear->taucritbed(p,a,pgc,s);

    // the critical Shields number from the seepage at the bed (soil stress model, S 218)
    if(p->S218>0 && soil_stress::instance!=nullptr)
    soil_stress::instance->critical_shields(p,s);

    // bedload *******
    if(s->pmix==nullptr)
    pbed->start(p,pgc,s);
    
    if(s->pmix!=nullptr)
    s->pmix->bedload_fractions(p,pgc,s,pbed);
    
    // bedload_direction *******
    pbeddir->start(p,pgc,s);
    
    // suspended load -------
    pcbed->start(p,pgc,s);
    
    // relax  *******
	prelax->start(p,pgc,s);
    
    // suspended load: the mean exchange rate since the last bed update (S 62 1)
    psusp->bed_rate(p,pgc,s);

    for(int qqn=0;qqn<p->S27;++qqn)
    {
    // Exner *******
    ptopo->start(p,pgc,s);
    
    // sandslide ********
    if(p->sediter%p->S94==0)
    pslide->start(p,pgc,s);
    
    // control time step ********
    p->sedtime+=p->dtsed;
    }
    
    psusp->bed_done(p,s);

    // no sediment from below the grid
    rigid_bed(p,pgc,a->bed);

    // relax  *******
	prelax->start(p,pgc,s);
    
    // update cfd  --------
    update_cfd(p,a,pgc,pflow,preto);
    
    // sediment print
    print_probes(p,pgc,s,pflow);
    
    // sediment log
    sedimentlog(p);
    
    if(s->pmix!=nullptr)
    s->pmix->print_log(p,pgc);
    
    if(p->mpirank==0 && p->count>0)
    cout<<"Sediment Iter: "<<p->sediter<<" Sediment Timestep: "<<p->dtsed<<"  Sediment Time: "<<setprecision(7)<<p->sedtime<<endl;

	if(p->mpirank==0)
    cout<<"Sediment CompTime: "<<setprecision(5)<<pgc->timer()-starttime<<endl;
}

void sediment_f::start_susp(lexer *p, fdm *a, ghostcell *pgc, ioflow *pflow, solver *psolv)
{
    psusp->start(a,p,psuspdisc,psuspdiff,psolv,pgc,pflow,s);
}




