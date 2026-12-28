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

#include"nhflow_idiff.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"solver.h"
#include"nhflow_curv.h"

void nhflow_idiff::diff_scalar(lexer *p, fdm_nhf *d, ghostcell *pgc, solver *psolv, double *F, double sig, double alpha)
{
    double visc_IP,visc_IM1,visc_IP1,visc_JM1,visc_JP1,visc_KM1,visc_KP1;
    
    // the sigma cross terms read the diagonal neighbours
    pgc->start4V_edges(p,F);
    
	n=0;
	LOOP
	{
            visc_IP = d->VISC[IJK] + d->EV0[IJK]/sig;
            
            visc_IM1 = 0.5*(visc_IP + d->VISC[Im1JK] + d->EV0[Im1JK]/sig);
            visc_IP1 = 0.5*(visc_IP + d->VISC[Ip1JK] + d->EV0[Ip1JK]/sig);
            
            visc_JM1 = 0.5*(visc_IP + d->VISC[IJm1K] + d->EV0[IJm1K]/sig);
            visc_JP1 = 0.5*(visc_IP + d->VISC[IJp1K] + d->EV0[IJp1K]/sig);
            
            visc_KM1 = 0.5*(visc_IP + d->VISC[IJKm1] + d->EV0[IJKm1]/sig);
            visc_KP1 = 0.5*(visc_IP + d->VISC[IJKp1] + d->EV0[IJKp1]/sig);
    
    sigxyz2 = pow(0.5*(p->sigx[FIJK]+p->sigx[FIJKp1]),2.0) + pow(0.5*(p->sigy[FIJK]+p->sigy[FIJKp1]),2.0) + pow(p->sigz[IJ],2.0);
	
    // curvilinear grid (G 50): compact horizontal rows, the non-orthogonal part and the sigma cross
    // terms by the chain rule explicit (nhflow_curv.h)
    if(p->geo_curv==1)
    {
    double cIp,cIm,cJp,cJm,qx,qy;
    nhflow_curv::lapcoef(p,i,j,cIp,cIm,cJp,cJm);
    
	d->M.p[n]  +=        visc_IP1*cIp + visc_IM1*cIm + visc_JP1*cJp + visc_JM1*cJm
					+   (visc_KP1*sigxyz2)/(p->DZN[KP]*p->DZP[KP])
					+   (visc_KM1*sigxyz2)/(p->DZN[KP]*p->DZP[KM1]);
    
	 d->M.n[n] -= visc_IP1*cIp;
     d->M.s[n] -= visc_IM1*cIm;
     d->M.w[n] -= visc_JP1*cJp;
	 d->M.e[n] -= visc_JM1*cJm;
	 
	 d->M.t[n] -= (visc_KP1*sigxyz2)/(p->DZP[KP]*p->DZN[KP])     
                        + visc_KP1*p->sigxx[FIJK]/(p->DZN[KP]+p->DZN[KM1]);
                        
	 d->M.b[n] -= (visc_KM1*sigxyz2)/(p->DZP[KM1]*p->DZN[KP]) 
                        - visc_KM1*p->sigxx[FIJK]/(p->DZN[KP]+p->DZN[KM1]);
     
     nhflow_curv::grad_dsig(p,F,i,j,k,qx,qy);
     d->rhsvec.V[n] += visc_IP*(nhflow_curv::kflux3(p,F,i,j,k)
                      + 2.0*0.5*(p->sigx[FIJK]+p->sigx[FIJKp1])*qx + 2.0*0.5*(p->sigy[FIJK]+p->sigy[FIJKp1])*qy);
     
     ++n;
     continue;
    }
    
//   M
	d->M.p[n]  +=        visc_IP1/(p->DXN[IP]*p->DXP[IP])
					+   visc_IM1/(p->DXN[IP]*p->DXP[IM1])
                    
					+   visc_JP1/(p->DYN[JP]*p->DYP[JP])*p->y_dir
					+   visc_JM1/(p->DYN[JP]*p->DYP[JM1])*p->y_dir
                    
					+   (visc_KP1*sigxyz2)/(p->DZN[KP]*p->DZP[KP])
					+   (visc_KM1*sigxyz2)/(p->DZN[KP]*p->DZP[KM1]);
    
	 d->M.n[n] -= visc_IP1/(p->DXP[IP]*p->DXN[IP]);
     d->M.s[n] -= visc_IM1/(p->DXP[IM1]*p->DXN[IP]);
	 
     d->M.w[n] -= visc_JP1/(p->DYP[JP]*p->DYN[JP])*p->y_dir;
	 d->M.e[n] -= visc_JM1/(p->DYP[JM1]*p->DYN[JP])*p->y_dir;
	 
	 d->M.t[n] -= (visc_KP1*sigxyz2)/(p->DZP[KP]*p->DZN[KP])     
                        + visc_KP1*p->sigxx[FIJK]/(p->DZN[KP]+p->DZN[KM1]);
                        
	 d->M.b[n] -= (visc_KM1*sigxyz2)/(p->DZP[KM1]*p->DZN[KP]) 
                        - visc_KM1*p->sigxx[FIJK]/(p->DZN[KP]+p->DZN[KM1]);
                        
	 
     d->rhsvec.V[n] +=  visc_IP*2.0*0.5*(p->sigx[FIJK]+p->sigx[FIJKp1])*(F[Ip1JKp1] - F[Im1JKp1] - F[Ip1JKm1] + F[Im1JKm1])
                        /((p->DXP[IP]+p->DXP[IM1])*(p->DZN[KP]+p->DZN[KM1]))
                        
                      + visc_IP*2.0*0.5*(p->sigy[FIJK]+p->sigy[FIJKp1])*(F[IJp1Kp1] - F[IJm1Kp1] - F[IJp1Km1] + F[IJm1Km1])
                        /((p->DYP[JP]+p->DYP[JM1])*(p->DZN[KP]+p->DZN[KM1]))*p->y_dir;
	 
	 ++n;
	}
}
