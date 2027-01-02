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

#include"bedload_stochastic.h"
#include"lexer.h"
#include"ghostcell.h"
#include"sediment_fdm.h"

/*--------------------------------------------------------------------
probabilistic bed load, part of the bed shear stress closure S 16 10 and 11

  The bed load formulas (S 11 1-5) are written for the mean bed shear stress and have a sharp threshold.
  The grains, however, move with the instantaneous stress, which fluctuates around the mean: on a flat bed
  in equilibrium with a standard deviation of about 0.4 times the mean (Grass 1970). Where the mean stress
  is near or below the critical stress (clear-water scour), the sharp threshold switches between no
  transport and too much; the mean over the distribution goes smoothly to zero below the threshold.

    qb = E[ qb(tau) ],   tau ~ N(tau_eff, (c tau_eff)^2),   c = 0.4,   negative values clipped to zero

  tau_eff is the bed shear stress of S 16. The mean is a quadrature over 33 points in -4..4 standard
  deviations (Gaussian weights): the formula is called at each point with the Shields parameter
  theta_eff (1 + c xi) and the shear velocity scaled with it, theta_crit unchanged. The bedload
  direction and the suspended load are not changed.

  NHFLOW, S 16 10: tau_eff already has the turbulence that the mean flow at the bed does not make. The fluctuation is c times
  the log law part of it (qlog), and the net bed load is the share qmean in the direction of the mean flow.
--------------------------------------------------------------------*/
bedload_stochastic::bedload_stochastic(lexer *p, bedload *pbed) : pinner(pbed)
{
    csig = 0.4;
    nq = 33;
    
    p->Darray(xq,nq);
    p->Darray(wq,nq);
    
    double wsum=0.0;
    
    for(int q=0;q<nq;++q)
    {
    xq[q] = -4.0 + 8.0*double(q)/double(nq-1);
    wq[q] = exp(-0.5*xq[q]*xq[q]);
    wsum += wq[q];
    }
    
    for(int q=0;q<nq;++q)
    wq[q] /= wsum;
    
    nsave = 0;
    Tsave = Usave = Qsum = nullptr;
}

bedload_stochastic::~bedload_stochastic()
{
    delete pinner;
}

void bedload_stochastic::start(lexer* p, ghostcell* pgc, sediment_fdm *s)
{
    int n;
    
    // local slice size (allocated on the first call)
    if(nsave==0)
    {
    n=0;
    SLICELOOP4
    ++n;
    
    nsave = n>0 ? n : 1;
    Tsave = new double[nsave];
    Usave = new double[nsave];
    Qsum  = new double[nsave];
    }
    
    n=0;
    SLICELOOP4
    {
    Tsave[n] = s->shields_eff(i,j);
    Usave[n] = s->shearvel_eff(i,j);
    Qsum[n]  = 0.0;
    ++n;
    }
    
    for(int q=0;q<nq;++q)
    {
        // the tail below 1e-6 of the weight cannot move grains anywhere it would not move them already
        if(wq[q]<1.0e-6)
        continue;
        
        n=0;
        SLICELOOP4
        {
        const double fac = MAX(0.0, 1.0 + csig*s->qlog(i,j)*xq[q]);

        s->shields_eff(i,j) = Tsave[n]*fac;
        s->shearvel_eff(i,j) = Usave[n]*sqrt(fac);
        ++n;
        }
        
        pinner->start(p,pgc,s);
        
        n=0;
        SLICELOOP4
        {
        Qsum[n] += wq[q]*s->qbe(i,j);
        ++n;
        }
    }
    
    n=0;
    SLICELOOP4
    {
    s->shields_eff(i,j) = Tsave[n];
    s->shearvel_eff(i,j) = Usave[n];
    s->qbe(i,j) = Qsum[n]*s->qmean(i,j);
    ++n;
    }
    
    pgc->gcsl_start4(p,s->qbe,1);
}
