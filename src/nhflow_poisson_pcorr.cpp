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

#include"nhflow_poisson_pcorr.h"
#include"nhflow_xwall.h"
#include"nhflow_drywall.h"
#include"lexer.h"
#include"nhflow_curv.h"
#include"fdm_nhf.h"
#include"nhflow_membrane_beta.h"
#include"heat.h"
#include"concentration.h"
#include"density_f.h"
#include"density_comp.h"
#include"density_conc.h"
#include"density_heat.h"
#include"density_vof.h"
#include"vrans.h"
#include"vrans_definitions.h"
#include"nhflow_poisson_cross.h"

nhflow_poisson_pcorr::nhflow_poisson_pcorr(lexer *p) 
{
}

nhflow_poisson_pcorr::~nhflow_poisson_pcorr()
{
}

void nhflow_poisson_pcorr::start(lexer* p, fdm_nhf *d, double *P)
{	
    double cP,cN,cS,cW,cE,cT,cB;
    
    // sigma cross terms: A 529 implicit / explicit, A 530 in porous cells (nhflow_poisson_cross.h)
    const bool cross_impl = nhflow_poisson_cross::implicit(p,d);
    nhflow_poisson_cross::ini(p,d,cross_impl);
    
    if(p->A529==1 && !cross_impl && p->mpirank==0 && p->count==0)
    cout<<"NHFLOW Poisson: A 529 1 needs N 10 1 on the Cartesian grid without mesh refinement, multi-block grid or membranes, explicit cross terms used"<<endl;
    
    n=0;
    FBASELOOP
    {
        d->M.p[n]  =  1.0;

        d->M.n[n] = 0.0;
        d->M.s[n] = 0.0;

        d->M.w[n] = 0.0;
        d->M.e[n] = 0.0;
        
        d->M.t[n] = 0.0;
        d->M.b[n] = 0.0;
        
    ++n;
    }
    
	n=0;
    LOOP
	{
        WETDRYDEEP
        {
            const double rhs0 = d->rhsvec.V[n];
            double kopen = 0.0;
            
            sigxyz2 = pow(p->sigx[FIJK],2.0) + pow(p->sigy[FIJK],2.0) + pow(p->sigz[IJ],2.0);
            
            
            // VRANS: variable-coefficient operator div(C grad p) with C = CPORNH, the same factor
            // that scales the momentum predictor (ucorr/vcorr/wcorr use it too).
            // Without porosity C = 1 exactly and the operator is unchanged.
            cP = 0.5*(CPORNHval(d->POR[IJK]) + CPORNHval(d->POR[IJKm1]));
            cN = 0.5*(cP + 0.5*(CPORNHval(d->POR[Ip1JK]) + CPORNHval(d->POR[Ip1JKm1])));
            cS = 0.5*(cP + 0.5*(CPORNHval(d->POR[Im1JK]) + CPORNHval(d->POR[Im1JKm1])));
            cW = 0.5*(cP + 0.5*(CPORNHval(d->POR[IJp1K]) + CPORNHval(d->POR[IJp1Km1])));
            cE = 0.5*(cP + 0.5*(CPORNHval(d->POR[IJm1K]) + CPORNHval(d->POR[IJm1Km1])));
            cT = CPORNHval(d->POR[IJK]);
            cB = CPORNHval(d->POR[IJKm1]);
            
            // curvilinear grid (G 50): compact horizontal rows (face length over area and the centre
            // distance along the normal), the cross terms by the chain rule, the non-orthogonal part of
            // the horizontal Laplacian deferred with the pressure P of the right-hand side (nhflow_curv.h)
            if(p->geo_curv==1)
            {
            double cIp,cIm,cJp,cJm;
            nhflow_curv::lapcoef(p,i,j,cIp,cIm,cJp,cJm);
            
            d->M.p[n]  =  (cN*cIp + cS*cIm + cW*cJp + cE*cJm)/p->W1
                        
                        + cT*(sigxyz2)/(p->W1*p->DZP[KM1]*p->DZN[KP])
                        + cB*(sigxyz2)/(p->W1*p->DZP[KM1]*p->DZN[KM1]);
            
            d->M.n[n] = -cN*cIp/p->W1;
            d->M.s[n] = -cS*cIm/p->W1;
            d->M.w[n] = -cW*cJp/p->W1;
            d->M.e[n] = -cE*cJm/p->W1;
            
            d->M.t[n] = - cT*sigxyz2/(p->W1*p->DZP[KM1]*p->DZN[KP])     
                        - cP*p->sigxx[FIJK]/(p->W1*(p->DZN[KP]+p->DZN[KM1]));
                        
            d->M.b[n] = - cB*sigxyz2/(p->W1*p->DZP[KM1]*p->DZN[KM1]) 
                        + cP*p->sigxx[FIJK]/(p->W1*(p->DZN[KP]+p->DZN[KM1]));
            
            const int kk=k;
            auto ok = [&](int a, int b)
            {
                const int fq = (a-p->imin)*p->jmax*p->kmaxF + (b-p->jmin)*p->kmaxF + kk-p->kmin;
                const int q = (a-p->imin)*p->jmax + (b-p->jmin);
                return p->flag7[fq]>0 && p->wet[q]==1 && p->deep[q]==1;
            };
            
            // near a fixed solid with open faces through these, after the row (nhflow_membrane_row)
            const bool fo = nhflow_bodyflux::active(p,d) && nhflow_bodyflux::near(p,d,i,j);
            
            if(fo)
            kopen = nhflow_bodyflux::kflux_open(p,d,P,i,j,k,ok)/p->W1;
            
            const double kf = fo ? 0.0 : nhflow_curv::kflux_level(p,P,i,j,k,ok);
            
            if(nhflow_poisson_cross::active(p,d,i,j,k))
            d->rhsvec.V[n] += cP*(nhflow_curv::sigma_cross(p,P,i,j,k)
                                + kf)/p->W1;
            
            else
            d->rhsvec.V[n] += cP*kf/p->W1;
            }
            
            if(p->geo_curv==0)
            {
                d->M.p[n]  =  cN/(p->W1*p->DXP[IP]*p->DXN[IP])
                            + cS/(p->W1*p->DXP[IM1]*p->DXN[IP])
                        
                            + cW/(p->W1*p->DYP[JP]*p->DYN[JP])*p->y_dir
                            + cE/(p->W1*p->DYP[JM1]*p->DYN[JP])*p->y_dir
                        
                            + cT*(sigxyz2)/(p->W1*p->DZP[KM1]*p->DZN[KP])
                            + cB*(sigxyz2)/(p->W1*p->DZP[KM1]*p->DZN[KM1]);


                d->M.n[n] = -cN/(p->W1*p->DXP[IP]*p->DXN[IP]);
                d->M.s[n] = -cS/(p->W1*p->DXP[IM1]*p->DXN[IP]);

                d->M.w[n] = -cW/(p->W1*p->DYP[JP]*p->DYN[JP])*p->y_dir;
                d->M.e[n] = -cE/(p->W1*p->DYP[JM1]*p->DYN[JP])*p->y_dir;

                d->M.t[n] = - cT*sigxyz2/(p->W1*p->DZP[KM1]*p->DZN[KP])     
                            - cP*p->sigxx[FIJK]/(p->W1*(p->DZN[KP]+p->DZN[KM1]));
                        
                d->M.b[n] = - cB*sigxyz2/(p->W1*p->DZP[KM1]*p->DZN[KM1]) 
                            + cP*p->sigxx[FIJK]/(p->W1*(p->DZN[KP]+p->DZN[KM1]));
            
            
                if(nhflow_poisson_cross::active(p,d,i,j,k))
                {
                    if(cross_impl)
                    nhflow_poisson_cross::assemble(p,d,P,i,j,k,n,cP);
                    
                    else
                    d->rhsvec.V[n] += cP*(2.0*p->sigx[FIJK]*(P[FIp1JKp1] - P[FIm1JKp1] - P[FIp1JKm1] + P[FIm1JKm1])
                                    /(p->W1*(p->DXP[IP]+p->DXP[IM1])*(p->DZN[KP]+p->DZN[KM1]))
                        
                                    + 2.0*p->sigy[FIJK]*(P[FIJp1Kp1] - P[FIJm1Kp1] - P[FIJp1Km1] + P[FIJm1Km1])
                                    /(p->W1*(p->DYP[JP]+p->DYP[JM1])*(p->DZN[KP]+p->DZN[KM1]))*p->y_dir);
                }
            
            }
            
            // impermeable membranes (X 330): reduced mobility in the membrane layer
            if(d->MBETA!=nullptr)
            nhflow_membrane_row(p,d,i,j,k,n,
                                - cT*sigxyz2/(p->W1*p->DZP[KM1]*p->DZN[KP]),
                                - cB*sigxyz2/(p->W1*p->DZP[KM1]*p->DZN[KM1]),
                                cP*p->sigxx[FIJK]/(p->W1*(p->DZN[KP]+p->DZN[KM1])),
                                rhs0);
            
            d->rhsvec.V[n] += kopen;
        }
        
        if(p->wet[IJ]==0 || p->deep[IJ]==0 || p->flag7[FIJK]<0)
        {
        d->M.p[n]  =  1.0;


        d->M.n[n] = 0.0;
        d->M.s[n] = 0.0;

        d->M.w[n] = 0.0;
        d->M.e[n] = 0.0;

        d->M.t[n] = 0.0;
        d->M.b[n] = 0.0;
        
        d->rhsvec.V[n] =  0.0;
        }
	
	++n;
	}
    
    // walls at the x sides: slip walls with dp/dn = 0, except where waves along x are generated / absorbed (nhflow_xwall.h)
    const bool xslip_s = nhflow_xwall_slip(p,1);
    const bool xslip_n = nhflow_xwall_slip(p,4);
    
    n=0;
	LOOP
	{
        WETDRYDEEP 
        {
            // G 52 1 (curvilinear, multi-block): the i-walls as the j-walls (homogeneous Neumann)
            if(p->G52==1 && p->geo_curv==1 && p->flag7[FIm1JK]<0 && p->IO[Im1JK]==0)
            {
            d->M.p[n] += d->M.s[n];
            d->M.s[n] = 0.0;
            }
            
            if(p->G52==1 && p->geo_curv==1 && p->flag7[FIp1JK]<0 && p->IO[Ip1JK]==0)
            {
            d->M.p[n] += d->M.n[n];
            d->M.n[n] = 0.0;
            }
            
            // South
            // solid wall (IO 0): homogeneous Neumann dp/dn=0 as at the East / West walls. The term below
            // (rhs -= M.s P) is the Neumann condition of nhflow_poisson for the pressure itself, but P is the
            // correction here, 0 before the solve, so it left p=0 at the wall: in a flume along y the walls at
            // x took out most of the non-hydrostatic pressure of the narrow channel and the waves decayed
            if(p->flag7[FIm1JK]<0 && p->IO[Im1JK]==0 && xslip_s)
            {
            d->M.p[n] += d->M.s[n];
            d->M.s[n] = 0.0;
            }
            
            // dry land next to deep water (A 541, nhflow_drywall.h): a wall, dp/dn = 0
            if(nhflow_drywall::wall(p,Im1J) && p->IO[Im1JK]==0)
            {
            d->M.p[n] += d->M.s[n];
            d->M.s[n] = 0.0;
            }
            // dry / shallow neighbour, or the side where waves along x are generated (nhflow_xwall.h): p=0
            if((p->flag7[FIm1JK]<0 || p->wet[Im1J]==0 || p->deep[Im1J]==0) && p->IO[Im1JK]==0)
            {
            d->rhsvec.V[n] -= d->M.s[n]*P[FIJK];
            d->M.s[n] = 0.0;
            }
            
            
            // pcorr inflow
            // piston paddle (B 98 9): a moving wall, homogeneous Neumann
            if((p->flag7[FIm1JK]<0 || p->wet[Im1J]==0 || p->deep[Im1J]==0) && p->IO[Im1JK]==1 && p->paddle_xm==1)
            {
            d->M.p[n] += d->M.s[n];
            d->M.s[n] = 0.0;
            }
            
            if((p->flag7[FIm1JK]<0 || p->wet[Im1J]==0 || p->deep[Im1J]==0) && p->IO[Im1JK]==1 && p->paddle_xm==0)
            {
                if(p->B76==0 || p->B90==1)
                {
                // iowave open edge with waves: the non-hydrostatic pressure of the incoming waves
                pval = d->Pbc!=nullptr ? d->Pbc[FIm1JK] : 0.0;
                d->rhsvec.V[n] -= d->M.s[n]*(-d->P[FIJK]+pval);
                d->M.s[n] = 0.0;
                }
                
                if(p->B76==1 && p->B90==0)
                {
                pval=0.0;
                
                d->rhsvec.V[n] -= d->M.s[n]*(-d->P[FIJK]+pval);
                d->M.s[n] = 0.0;
                }
            }
            
            // North: solid wall Neumann, dry / shallow neighbour or beach of waves along x p=0 (as South)
            if(p->flag7[FIp1JK]<0 && p->IO[Ip1JK]==0 && xslip_n)
            {
            d->M.p[n] += d->M.n[n];
            d->M.n[n] = 0.0;
            }
            
            if(nhflow_drywall::wall(p,Ip1J) && p->IO[Ip1JK]==0)
            {
            d->M.p[n] += d->M.n[n];
            d->M.n[n] = 0.0;
            }
            if((p->flag7[FIp1JK]<0 || p->wet[Ip1J]==0 || p->deep[Ip1J]==0) && p->IO[Ip1JK]==0)
            {
            d->M.n[n] = 0.0;
            }
            
            // pcorr outflow
            // piston paddle (B 99 9): a moving wall, homogeneous Neumann
            if((p->flag7[FIp1JK]<0) && p->IO[Ip1JK]==2 && p->paddle_xp==1)
            {
            d->M.p[n] += d->M.n[n];
            d->M.n[n] = 0.0;
            }
            
            if((p->flag7[FIp1JK]<0) && p->IO[Ip1JK]==2 && p->paddle_xp==0)
            {
            // 0, or the non-hydrostatic pressure of the outgoing wave predicted at an absorbing edge (B 99 8)
            pval = d->Pbc!=nullptr ? d->Pbc[FIp1JK] : 0.0;
            d->rhsvec.V[n] -= d->M.n[n]*(-d->P[FIJK]+pval);
            d->M.n[n] = 0.0;
            }
            
            // East
            // solid wall: homogeneous Neumann dp/dn=0 (ghost = cell value), i.e. the
            // coupling moves onto the diagonal; dry / shallow neighbour: p=0
            if(p->flag7[FIJm1K]<0 && p->j_dir==1)
            {
            d->M.p[n] += d->M.e[n];
            d->M.e[n] = 0.0;
            }
            
            if(nhflow_drywall::wall(p,IJm1) && p->j_dir==1)
            {
            d->M.p[n] += d->M.e[n];
            d->M.e[n] = 0.0;
            }
            if(p->wet[IJm1]==0 || p->deep[IJm1]==0)
            {
            d->M.e[n] = 0.0;
            }
            
            // West
            if(p->flag7[FIJp1K]<0 && p->j_dir==1)
            {
            d->M.p[n] += d->M.w[n];
            d->M.w[n] = 0.0;
            }
            
            if(nhflow_drywall::wall(p,IJp1) && p->j_dir==1)
            {
            d->M.p[n] += d->M.w[n];
            d->M.w[n] = 0.0;
            }
            if(p->wet[IJp1]==0 || p->deep[IJp1]==0)
            {
            d->M.w[n] = 0.0;
            }
            
            // BED
            if(p->flag7[FIJKm1]<0)
            {
            d->M.b[n] = 0.0;
            }
            
            // FSFBC
            if(p->flag7[FIJKp2]<0 && p->flag7[FIJKp1]>0)
            {
            d->rhsvec.V[n] -= 0.0; // fsf: p=0
            d->M.t[n] = 0.0;
            }
            
        }
	++n;
	}
}
