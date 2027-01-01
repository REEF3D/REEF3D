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

#include"outflow_level.h"
#include"ioflow_f.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"patchBC_interface.h"

// B 77 5: the level at the outflow for which the long waves leave the domain (outflow_level.h), from the cells next to it
double ioflow_f::outflow_open_level(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL, double level)
{
    outflow_section S;
    
    for(n=0;n<p->gcslout_count;n++)
    {
        i=p->gcslout[n][0];
        j=p->gcslout[n][1];
        
        if(p->wet[IJ]==1 && p->wet[Im1J]==1)
        {
        const double b = p->geo_curv==1 ? p->LEN1[IJ] : p->DYN[JP];
        const double h = MAX(WL(i-1,j) + d->bed(i-1,j) - d->bed(i,j),0.0);
        double qn=0.0;
        
        KLOOP
        if(p->DF[Im1JK]>0)
        qn += p->DZN[KP]*(p->geo_curv==1 ? d->U[Im1JK]*p->SX1[IJ] + d->V[Im1JK]*p->SY1[IJ] : d->U[Im1JK]*b);
        
        S.add(b,d->bed(i,j),h,h*qn);
        }
    }
    
    S.sum(pgc);
    
    return S.open_level(p,level,p->A544);
}

void ioflow_f::fsfinflow_nhflow(lexer *p, fdm_nhf* d, ghostcell* pgc, slice &WL)
{
    // -------------------------------------
     // fsf out
    // mean surface over the wet outflow cells only: a dry cell holds eta = bed - wd + A 544,
    // so an outflow edge that also crosses dry land (a river in a wider domain) would lift
    // the mean by the height of the banks
    p->phiout=0.0;
    count=0;
    for(n=0;n<p->gcslout_count;n++)
    {
        i=p->gcslout[n][0];
        j=p->gcslout[n][1];

        if(p->wet[IJ]==1)
        {
        p->phiout+=d->eta(i,j);

        ++count;
        }
    }
    
    p->phiout=pgc->globalsum(p->phiout);
    count=pgc->globalisum(count);
    
    p->phiout=p->phiout/(int(count)>0?int(count):1.0e20);
    
    p->phiout += p->phimean;
    
    
    // -------------------------------------
    // Find Hi
    // mean surface over the wet inflow cells only (see fsf out): with dry cells on the inflow
    // edge, Hi was lifted to the mean bank height and the ghost water level of the wet inflow
    // cells, Hi - bed, became far too large.  Without a wet inflow cell the surface is taken
    // at rest (eta 0).
    double eta_in;
    count=0;
    zval=0.0;
    for(n=0;n<p->gcslin_count;n++)
    {
        i=p->gcslin[n][0];
        j=p->gcslin[n][1];

        if(p->wet[IJ]==1)
        {
        zval+=d->eta(i,j);
        ++count;
        }
    }

    count=pgc->globalisum(count);
    zval=pgc->globalsum(zval);

    eta_in = count>0 ? zval/double(count) : 0.0;
    
    p->Hi = p->wd+eta_in;
    
    // -------------------------------------
    // set fsf  inflow
    for(n=0;n<p->gcslin_count;n++)
    {
        i=p->gcslin[n][0];
        j=p->gcslin[n][1];

        if(p->F50==2 || p->F50==4)
        if(p->wet[IJ]==1)
        {
        WL(i-1,j) = p->Hi - d->bed(i,j);
        WL(i-2,j) = p->Hi - d->bed(i,j);
        WL(i-3,j) = p->Hi - d->bed(i,j);
        
        d->eta(i-1,j) = WL(i-1,j) - d->depth(i,j);
        d->eta(i-2,j) = WL(i-2,j) - d->depth(i,j);
        d->eta(i-3,j) = WL(i-3,j) - d->depth(i,j);
        }
    }
    
    // -------------------------------------
    // set fsf  outflow
    double wsfout=p->phimean;
    
    // F 62 given (any level, also zero or below the datum; not given: -1.0e20)
    if(p->F62>-1.0e19)
    {
        wsfout=outflow_level(p,p->F62);
        
        if(outflow_open(p))
        wsfout=outflow_open_level(p,d,pgc,WL,wsfout);
    }
    
    for(n=0;n<p->gcslout_count;n++)
    {
        i=p->gcslout[n][0];
        j=p->gcslout[n][1];
        
        if(p->F50==2 || p->F50==4)
        if(p->wet[IJ]==1)
        {
        WL(i,j)   = wsfout - d->bed(i,j);
        WL(i+1,j) = wsfout - d->bed(i,j);
        WL(i+2,j) = wsfout - d->bed(i,j);
        WL(i+3,j) = wsfout - d->bed(i,j);
        
        d->eta(i,j)   = WL(i,j)   - d->depth(i,j);
        d->eta(i+1,j) = WL(i+1,j) - d->depth(i,j);
        d->eta(i+2,j) = WL(i+2,j) - d->depth(i,j);
        d->eta(i+3,j) = WL(i+3,j) - d->depth(i,j);
        }
        
    }
}