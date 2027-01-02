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

#include"outflow_level.h"
#include"ioflow_f.h"
#include"lexer.h"
#include"ghostcell.h"
#include"slice.h"
#include"fdm2D.h"
#include"patchBC_interface.h"
#include"gcsl_side.h"

// B 77 5: the level at the outflow for which the long waves leave the domain (outflow_level.h). From the depth and the velocity
// of the boundary cells themselves: with those of the cells upstream the level is one cell late, and several times more comes back
double ioflow_f::outflow_open_level(lexer *p, fdm2D *b, ghostcell *pgc, slice &eta, double level)
{
    outflow_section S;

    for(n=0;n<p->gcslout_count;n++)
    {
        i=p->gcslout[n][0];
        j=p->gcslout[n][1];

        const gcsl_side sd(p->gcslout[n][3]);

        if(p->wet[IJ]==1)
        {
        const double dl = p->geo_curv==1 ? p->LEN1[IJ] : (sd.xdir() ? p->DYN[JP] : p->DXN[IP]);
        const double h  = MAX(eta(i,j) + p->wd - b->bed(i,j),0.0);
        const double un = p->geo_curv==1 ? (b->U(i,j)*p->SX1[IJ] + b->V(i,j)*p->SY1[IJ])/dl : b->U(i,j)*sd.di + b->V(i,j)*sd.dj;

        S.add(dl,b->bed(i,j),h,dl*h*un);
        }
    }

    S.sum(pgc);

    return S.open_level(p,level,p->A244);
}

void ioflow_f::waterlevel2D(lexer *p, fdm2D *b, ghostcell* pgc, slice &eta)
{
    // -------------------------------------
    // set fsf 
    double wsfout=p->phimean;
    
    // F 62 given (unset -1.0e20): also a level at or below the datum z = 0
    if(p->F62>-1.0e20)
    {
        wsfout=outflow_level(p,p->F62);
        
        // semi-implicit: the given level, the outflow faces are radiating there (sflow_momentum_SI::bc_setup)
        if(outflow_open(p) && p->A226!=1)
        wsfout=outflow_open_level(p,b,pgc,eta,wsfout);
    }
        
        if(p->F50==2 || p->F50==3)
        for(n=0;n<p->gcslout_count;n++)
        {
        i=p->gcslout[n][0];
        j=p->gcslout[n][1];
        
            // the boundary cell and its ghost cells across the side of the outflow (x+, x-, y+, y-); a free outfall
            // (the level at or below the bed of the boundary cell): the ghost cells only, the cell keeps its water and
            // the flow leaves over the brink (semi-implicit: sflow_momentum_SI::bc_setup, si_outfall; explicit: the
            // brink flux of sflow_HLL::boundary into the dry ghost cells, whose level is held at their bed; not on a
            // curvilinear grid yet: there the level as before)
            if(p->wet[IJ]==1)
            {
            const gcsl_side sd(p->gcslout[n][3]);
            const bool fall = wsfout - b->bed(i,j) <= p->A244 && (p->A226==1 || p->geo_curv!=1);
            
                if(!fall)
                {
                eta(i,j)   = wsfout-p->wd;
                b->hp(i,j) = MAX(wsfout - b->bed(i,j),0.0);
                }
            
                for(int q=1;q<=3;++q)
                {
                eta(sd.gi(i,q),sd.gj(j,q))   = (fall && p->A226!=1) ? MAX(wsfout,b->bed(i,j)) - p->wd : wsfout-p->wd;
                b->hp(sd.gi(i,q),sd.gj(j,q)) = MAX(wsfout - b->bed(i,j),0.0);
                }
            }
        }


    pBC->patchBC_waterlevel2D(p,b,pgc,eta);
}