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
#include"sediment_rows.h"
#include"lexer.h"
#include"fdm.h"
#include"fdm_nhf.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"ioflow.h"
#include"sediment_fdm.h"
#include"sediment_exner.h"
#include"reinitopo.h"
#include"vrans.h"

void sediment_f::update_cfd(lexer *p, fdm *a,ghostcell *pgc, ioflow *pflow, reinitopo *preto)
{
    topo_zh_update(p,a,pgc,s);
    preto->start(p,a,pgc,a->topo);
    bedchange_update(p, pgc);
    
    volume_calc(p,a,pgc);
    
    pgc->start1(p,a->u,10);
	pgc->start2(p,a->v,11);
	pgc->start3(p,a->w,12);
    
    if(p->mpirank==0)
    cout<<"Topo: update grid..."<<endl;
    
    
    if(p->S10==1)
    {
    if(p->D22==1)
    pgc->solid_forcing_flag_update(p,a);
    
    pgc->gcdf_update(p,a);
    }
    
    if(p->S10==2)
    pvrans->sed_update(p,a,pgc);
    
    pflow->gcio_update(p,a,pgc);
    
    bedlevel(p,pgc); 
    
    active_cfd(p,a,pgc);
	
	pgc->start4(p,a->conc,40);
}

void sediment_f::update_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, ioflow *pflow)
{
    bedlevel(p,pgc); 
    
    SLICEBASELOOP
	d->bed(i,j) = s->bedzh(i,j);
    
    pgc->gcsl_start4(p,d->bed,50);
    pgc->solid_forcing_bed(p,s->bedzh);
    
    bedchange_update(p,pgc);
    
    active_nhflow(p,d,pgc);
}

void sediment_f::update_sflow(lexer *p, fdm2D *b, ghostcell *pgc, ioflow *pflow)
{
    bedlevel(p,pgc); 
    
    sed_rows(p,[&](int i0, int i1)
    {
    BASEROWS
    b->topobed(i,j) = s->bedzh(i,j);
    });
    
    sed_rows(p,[&](int i0, int i1)
    {
    BASEROWS
    b->bed(i,j) = MAX(b->topobed(i,j),b->solidbed(i,j));
    });
    
    pgc->gcsl_start4(p,b->bed,50);
    pgc->gcsl_start4(p,b->topobed,50);
    
    bedchange_update(p,pgc);
    
    active_sflow(p,b,pgc);

    // S 98: the intensity of the spiral flow for the momentum of the flow (sflow_momentum_func::spiral_source)
    if(p->S98>0.0 && p->S95>0)
    {
        SLICEBASELOOP
        b->spiral(i,j) = (p->DFBED[IJ]>0) ? exner()->spiral_I(p,i,j) : 0.0;

        pgc->gcsl_start4(p,b->spiral,1);
    }
    
}