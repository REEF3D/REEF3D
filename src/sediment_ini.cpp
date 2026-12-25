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
#include"lexer.h"
#include"fdm.h"
#include"fdm_nhf.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"sediment_fdm.h"
#include"sediment_susp2D.h"
#include"patchBC_interface.h"
#include"bedslope.h"
#include"sediment_mixture.h"

void sediment_f::ini_cfd(lexer *p, fdm *a,ghostcell *pgc)
{
	double h;
    
    SLICELOOP4
    s->reduce(i,j) = 1.0;

	ILOOP
    JLOOP
	{
        h = p->ZN[0+marge];   // no crossing in the column: bottom of the grid (h was uninitialised)
        
		KLOOP
		PBASECHECK
		{
        // zero crossing between the cell centres k-1 and k (distance DZP[KM1]; DZP[KP] is k to k+1)
        if(a->topo(i,j,k-1)<0.0 && a->topo(i,j,k)>0.0)
        h = -(a->topo(i,j,k-1)*p->DZP[KM1])/(a->topo(i,j,k)-a->topo(i,j,k-1)) + p->pos_z()-p->DZP[KM1];
		}
		s->bedzh(i,j)=h;
        s->bedzh0(i,j)=h;
	}
    
    // ks ini
    SLICELOOP4
    {
    s->ks(i,j) = p->S21*p->S20;
    s->ks_eff(i,j) = p->S21*p->S20;
    s->ro(i,j) = p->W1;
    }
	
	pgc->gcsl_start4(p,s->bedzh,1);
    pgc->gcsl_start4(p,s->bedzh0,1);
    pgc->gcsl_start4(p,s->ro,1);
    
    if(p->S10==1)
    {
    if(p->D22==1)
    pgc->solid_forcing_flag_update(p,a);
    
    pgc->gcdf_update(p,a);
    }
	
    active_ini_cfd(p,a,pgc);
    
    topo_zh_update(p,a,pgc,s);
    waterlevel(p,a,pgc);
    
    if(s->pmix!=nullptr)
    s->pmix->ini(p,pgc,s);
    
    ini_parameters(p,pgc);
    ini_guard(p,pgc);
    if(amrgrid==0)
    log_ini(p);
}

void sediment_f::ini_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    SLICELOOP4
    s->reduce(i,j) = 1.0;
    
    SLICELOOP4
    {
    s->ks(i,j) = p->S21*p->S20;
    s->ks_eff(i,j) = p->S21*p->S20;
    
    s->bedzh(i,j)=d->bed(i,j);
    s->bedzh0(i,j)=d->bed(i,j);
    
    s->ro(i,j) = p->W1;
    }
    
    pgc->gcsl_start4(p,s->bedzh,1);
    pgc->gcsl_start4(p,s->bedzh0,1);
    pgc->gcsl_start4(p,s->ro,1);
    
    rigid_ini(p,pgc);
    active_ini_nhflow(p,d,pgc);
    
    if(s->pmix!=nullptr)
    s->pmix->ini(p,pgc,s);
    
    ini_parameters(p,pgc);
    ini_guard(p,pgc);
    if(amrgrid==0)
    log_ini(p);
    
    pslope->slope_cds(p,pgc,s);
}

void sediment_f::ini_sflow(lexer *p, fdm2D *b, ghostcell *pgc)
{
    SLICELOOP4
    {
    s->ks(i,j) = p->S21*p->S20;
    s->ks_eff(i,j) = p->S21*p->S20;
    
    // where the solids are higher than the topography there is no sediment: the bed is the solid surface. With the
    // topography below it the bed load was deposited out of sight inside the solid until it reached its surface, and the bed
    // slopes and the sand slide next to the solid saw the hidden bed
    b->topobed(i,j) = MAX(b->topobed(i,j),b->solidbed(i,j));

    s->bedzh(i,j)=b->topobed(i,j);
    s->bedzh0(i,j)=b->topobed(i,j);
    
    s->ro(i,j) = p->W1;
    }
    
    SLICELOOP4
    b->bed(i,j) = MAX(b->topobed(i,j),b->solidbed(i,j));
    
    pgc->gcsl_start4(p,s->bedzh,1);
    pgc->gcsl_start4(p,s->bedzh0,1);
    pgc->gcsl_start4(p,s->ro,1);
    
    rigid_ini(p,pgc);
    active_ini_sflow(p,b,pgc);
    
    // depth-averaged suspended load (S 120)
    if(psusp2D!=nullptr)
    psusp2D->ini(p,b,pgc,s);
    
    if(s->pmix!=nullptr)
    s->pmix->ini(p,pgc,s);
    
    ini_parameters(p,pgc);
    ini_guard(p,pgc);
    if(amrgrid==0)
    log_ini(p);
}

void sediment_f::ini_parameters(lexer *p, ghostcell *pgc)
{
    double rhosed=p->S22;
    double rhowat=p->W1;
    double g=9.81;
    double d50=p->S20;
    double visc=p->W2;
    
    // van Rijn / USACE
    if(p->S25==0)
    s->ws = p->S23;
    
    if(p->S25==1)
    {
    if(d50<0.0001)
    s->ws = (rhosed/rhowat-1.0)*g*d50*d50/(18.0*visc);
    
    if(d50>=0.0001 && d50<0.001)
    s->ws = (10.0*visc/d50)*(sqrt(1.0 + 0.01*g*d50*d50*d50*(rhosed/rhowat-1.0)/(visc*visc)) - 1.0);   
        
    if(d50>=0.001)
    s->ws = 1.1*sqrt(g*d50*(rhosed/rhowat-1.0));
    }
    
    if(p->mpirank==0)
    cout<<"sediment fall velocity ws: "<<s->ws<<endl;
    
    // exchange velocity of the suspended load with the bed before the first suspended solve
    for(int n=0; n<p->imax*p->jmax; ++n)
    s->wsx.V[n] = s->ws;
}

void sediment_f::ini_guard(lexer *p, ghostcell *pgc)
{
    SLICELOOP4
    s->guard(i,j)=1.0;
    
    if(p->S78==1)
    {
        // the inflow cells are held: their bed load is the supply of the cells downstream. SFLOW: the 2D list
        // gcslin (the 3D list gcin is not filled for SFLOW: its zero entries held the bed of the cell (0,0), a
        // corner of the domain, on Cartesian grids); on a curvilinear grid the inflow faces are closed as well
        // (dfbed_inflow).  With a sediment supply at the inflow (S 129 > 0) the cells are not held: the supply
        // enters through the open inflow faces (sediment_exner::qb_inflow) and changes the bed of the first cells.
        if(p->S129==0 && p->A10==2)
        for(n=0;n<p->gcslin_count;++n)
        {
        i=p->gcslin[n][0];
        j=p->gcslin[n][1];

        s->guard(i,j)=0.0;
        }

        if(p->S129==0 && p->A10!=2)
        for(n=0;n<p->gcin_count;++n)
        {
        i=p->gcin[n][0];
        j=p->gcin[n][1];

        s->guard(i,j)=0.0;
        }
            
        for(int qq=0;qq<pBC->obj_count;++qq)
        for(n=0;n<pBC->patch[qq]->gcb_count;++n)
        {
        i=pBC->patch[qq]->gcb[n][0];
        j=pBC->patch[qq]->gcb[n][1];
            
            
        s->guard(i,j)=0.0;
        }
    }

    // S 76: fixed-bed zones, the bed is held but the cells keep their bed load (supply)
    for(n=0;n<p->S76;++n)
    SLICELOOP4
    if(p->pos_x()>=p->S76_xs[n] && p->pos_x()<=p->S76_xe[n] && p->pos_y()>=p->S76_ys[n] && p->pos_y()<=p->S76_ye[n])
    s->guard(i,j)=0.0;

    pgc->gcsl_start4(p,s->guard,1);
}