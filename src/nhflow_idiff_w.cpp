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

#include"nhflow_idiff.h"
#include"nhflow_idiff_cons.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"nhflow_breaking_profile.h"
#include"nhflow_thinbody.h"
#include"ghostcell.h"
#include"ioflow.h"
#include"solver.h"
#include"slice.h"
#include"vrans.h"
#include"nhflow_curv.h"

void nhflow_idiff::diff_w(lexer *p, fdm_nhf *d, ghostcell *pgc, ioflow *pflow, solver *psolv, double *WHdiff, double *WHin, double *UH, double *VH, double *WH, slice &WL, double alpha)
{
	starttime=pgc->timer();
    
    double visc_IP,visc_IM1,visc_IP1,visc_JM1,visc_JP1,visc_KM1,visc_KP1;
    
    LOOP
    WHdiff[IJK] = WHin[IJK];
    
    pgc->start4V(p,WHdiff,gcval_wh);
    
    
    pflow->rkinflow_nhflow(p,d,pgc,WHdiff,WHin);


    n=0;
    LOOP
	{
        if(p->wet[IJ]==1 && p->DF[IJK]>0)
        {
            visc_IP = d->VISC[IJK] + d->EV[IJK];
            
            visc_IM1 = 0.5*(visc_IP + d->VISC[Im1JK] + d->EV[Im1JK]);
            visc_IP1 = 0.5*(visc_IP + d->VISC[Ip1JK] + d->EV[Ip1JK]);
            
            visc_JM1 = 0.5*(visc_IP + d->VISC[IJm1K] + d->EV[IJm1K]);
            visc_JP1 = 0.5*(visc_IP + d->VISC[IJp1K] + d->EV[IJp1K]);
            
            visc_KM1 = 0.5*(visc_IP + d->VISC[IJKm1] + d->EV[IJKm1]);
            visc_KP1 = 0.5*(visc_IP + d->VISC[IJKp1] + d->EV[IJKp1]);
            
            // breaking viscosity vb, face values the mean of the two cells (both cells of a face use the same coefficient):
            //  A 550 1: in the top layer only; the face to the layer below takes vb/2 from both sides (k = knoz-1, knoz-2)
            //  A 550 3: in all layers on all faces, the eddy viscosity of Kennedy et al. (2000) as a turbulent viscosity of
            //           the column (with the horizontal faces only, the surf zone depended on the number of layers)
            //  A 550 4: as A 550 3 with the depth profile of the orbital velocity (nhflow_breaking_profile.h)
            //  A 556: share of vb on the faces between the layers (the vertical stress), 1 in full (nhflow_vbv); with
            //         A 556 < 1 vb acts along the sigma layers: the explicit mixed terms do not take it (nhflow_vbsig)
            if(p->A550>=3 || k==p->knoz-1)
            {
            if(!nhflow_vbsig(p))
            visc_IP +=  nhflow_vbz(p,d,i,j,p->ZP[KP]);
            visc_IM1 += 0.5*(nhflow_vbz(p,d,i,j,p->ZP[KP]) + nhflow_vbz(p,d,i-1,j,p->ZP[KP]));
            visc_IP1 += 0.5*(nhflow_vbz(p,d,i,j,p->ZP[KP]) + nhflow_vbz(p,d,i+1,j,p->ZP[KP]));
            visc_JM1 += 0.5*(nhflow_vbz(p,d,i,j,p->ZP[KP]) + nhflow_vbz(p,d,i,j-1,p->ZP[KP]));
            visc_JP1 += 0.5*(nhflow_vbz(p,d,i,j,p->ZP[KP]) + nhflow_vbz(p,d,i,j+1,p->ZP[KP]));
            }

            if(p->A550<3 && k==p->knoz-1)
            {
            visc_KM1 += 0.5*nhflow_vbv(p)*d->vb(i,j);
            visc_KP1 += nhflow_vbv(p)*d->vb(i,j);
            }

            if(p->A550<3 && k==p->knoz-2)
            {
            visc_KP1 += 0.5*nhflow_vbv(p)*d->vb(i,j);
            }

            if(p->A550>=3)
            {
            visc_KM1 += nhflow_vbv(p)*nhflow_vbz(p,d,i,j,p->ZN[KP]);
            visc_KP1 += nhflow_vbv(p)*nhflow_vbz(p,d,i,j,p->ZN[KP1]);
            }

            
            // vertical coefficient at the faces k-1/2 (sigma metrics at FIJK) and k+1/2 (FIJKp1); w: the transpose stress adds sigz^2 d2w/dsigma2 once (2 dw/dz)
            sigxyz2_b = pow(p->sigx[FIJK],2.0) + pow(p->sigy[FIJK],2.0) + pow(p->sigz[IJ],2.0) + pow(p->sigz[IJ],2.0);
            sigxyz2_t = pow(p->sigx[FIJKp1],2.0) + pow(p->sigy[FIJKp1],2.0) + pow(p->sigz[IJ],2.0) + pow(p->sigz[IJ],2.0);
            
            
            // curvilinear grid (G 50): compact horizontal rows, the rest explicit (nhflow_curv.h)
            if(p->geo_curv==1)
            {
            double cIp,cIm,cJp,cJm;
            nhflow_curv::lapcoef(p,i,j,cIp,cIm,cJp,cJm);
            
            d->M.p[n]  =  visc_IP1*cIp + visc_IM1*cIm + visc_JP1*cJp + visc_JM1*cJm
                        
                        + (visc_KP1*sigxyz2_t)/(p->DZP[KP]*p->DZN[KP])
                        + (visc_KM1*sigxyz2_b)/(p->DZP[KM1]*p->DZN[KP])
                        
                        + CPORNH/(alpha*p->dt);
            
            d->M.n[n] = -visc_IP1*cIp;
            d->M.s[n] = -visc_IM1*cIm;
            d->M.w[n] = -visc_JP1*cJp;
            d->M.e[n] = -visc_JM1*cJm;
            
            d->M.t[n] = -(visc_KP1*sigxyz2_t)/(p->DZP[KP]*p->DZN[KP])
                        - visc_KP1*p->sigxx[FIJK]/((p->DZP[KP]+p->DZP[KM1]));
                        
            d->M.b[n] = -(visc_KM1*sigxyz2_b)/(p->DZP[KM1]*p->DZN[KP])
                        + visc_KM1*p->sigxx[FIJK]/((p->DZP[KP]+p->DZP[KM1]));
            
            d->rhsvec.V[n] = (CPORNH*WHin[IJK])/(alpha*p->dt) + visc_IP*nhflow_curv::diff_explicit(p,3,i,j,k,UH,VH,WH);
            }
            
            if(p->geo_curv==0)
            {
            // stresses in terms of the velocities, the same flux for both cells of a face (nhflow_idiff_cons.h),
            // the breaking viscosity (vbn .. on the faces) on the momentum
            const double vbn = nhflow_idiff_cons::vbf(p,d,i,j,k,i+1,j);
            const double vbs = nhflow_idiff_cons::vbf(p,d,i,j,k,i-1,j);
            const double vbw = nhflow_idiff_cons::vbf(p,d,i,j,k,i,j+1);
            const double vbe = nhflow_idiff_cons::vbf(p,d,i,j,k,i,j-1);
            const double vm = nhflow_vbsig(p) ? 1.0 : 0.0;     // A 556 < 1: no breaking viscosity in the mixed terms
            const double cn = visc_IP1/(p->DXP[IP]*p->DXN[IP]);
            const double cs = visc_IM1/(p->DXP[IM1]*p->DXN[IP]);
            const double cw = visc_JP1/(p->DYP[JP]*p->DYN[JP])*p->y_dir;
            const double ce = visc_JM1/(p->DYP[JM1]*p->DYN[JP])*p->y_dir;

            double r[3][3];
            for(int a=0;a<3;++a)
            for(int b=0;b<3;++b)
            r[a][b] = nhflow_idiff_cons::r(p,WL,i,j,i+a-1,j+b-1);

            d->M.p[n]  =  cn*nhflow_idiff_cons::wb(p,WL,i,j,k,i+1,j,i,j,vbn,visc_IP1)
                        + cs*nhflow_idiff_cons::wb(p,WL,i,j,k,i-1,j,i,j,vbs,visc_IM1)
                        
                        + cw*nhflow_idiff_cons::wb(p,WL,i,j,k,i,j+1,i,j,vbw,visc_JP1)
                        + ce*nhflow_idiff_cons::wb(p,WL,i,j,k,i,j-1,i,j,vbe,visc_JM1)
                        
                        + (visc_KP1*sigxyz2_t)/(p->DZP[KP]*p->DZN[KP])
                        + (visc_KM1*sigxyz2_b)/(p->DZP[KM1]*p->DZN[KP])
                        
                        + CPORNH/(alpha*p->dt);


            d->M.n[n] = -cn*nhflow_idiff_cons::wb(p,WL,i,j,k,i+1,j,i+1,j,vbn,visc_IP1);
            d->M.s[n] = -cs*nhflow_idiff_cons::wb(p,WL,i,j,k,i-1,j,i-1,j,vbs,visc_IM1);

            d->M.w[n] = -cw*nhflow_idiff_cons::wb(p,WL,i,j,k,i,j+1,i,j+1,vbw,visc_JP1);
            d->M.e[n] = -ce*nhflow_idiff_cons::wb(p,WL,i,j,k,i,j-1,i,j-1,vbe,visc_JM1);

            d->M.t[n] = -(visc_KP1*sigxyz2_t)/(p->DZP[KP]*p->DZN[KP]);
                        
            d->M.b[n] = -(visc_KM1*sigxyz2_b)/(p->DZP[KM1]*p->DZN[KP]);
            
            
            d->rhsvec.V[n] =  visc_IP*((UH[Ip1JKp1]*r[2][1]-UH[Ip1JKm1]*r[2][1]) - (UH[Im1JKp1]*r[0][1]-UH[Im1JKm1]*r[0][1]))/((p->DZP[KP]+p->DZP[KM1])*(p->DXP[IP]+p->DXP[IM1]))*p->sigz[IJ]
						 +  visc_IP*((VH[IJp1Kp1]*r[1][2]-VH[IJp1Km1]*r[1][2]) - (VH[IJm1Kp1]*r[1][0]-VH[IJm1Km1]*r[1][0]))/((p->DYP[JP]+p->DYP[JM1])*(p->DZP[KP]+p->DZP[KM1]))*p->sigz[IJ]

						 + (CPORNH*WHin[IJK])/(alpha*p->dt)
                            
                            + nhflow_idiff_cons::mixed(p,WL,WH,p->sigx,i,j,k,1,0,p->DXP[IP],p->DXP[IM1],p->DXN[IP],visc_IM1-vm*vbs,visc_IP1-vm*vbn,visc_KM1,visc_KP1)

                            + nhflow_idiff_cons::mixed(p,WL,WH,p->sigy,i,j,k,0,1,p->DYP[JP],p->DYP[JM1],p->DYN[JP],visc_JM1-vm*vbe,visc_JP1-vm*vbw,visc_KM1,visc_KP1)*p->y_dir;
            }
        }
        
        if(p->wet[IJ]==0 || p->flag4[IJK]<0 || p->DF[IJK]<0)
        {
        d->M.p[n]  =  1.0;


        d->M.n[n] = 0.0;
        d->M.s[n] = 0.0;

        d->M.w[n] = 0.0;
        d->M.e[n] = 0.0;

        d->M.t[n] = 0.0;
        d->M.b[n] = 0.0;
        
        d->rhsvec.V[n] =  0.0;

        // X 15 11: a cell with its centre in the hull is water by up to one half and the forcing hardly sets its
        // velocity (6DOF_obj_forcing_nhflow.cpp): it keeps its momentum. With zero here the change by the explicit
        // fluxes of the stage came on top of the loss of the whole momentum, and the velocity towards the hull grew
        // from step to step from about N 47 0.65
        if(p->X15==11 && p->X10>0 && p->wet[IJ]==1 && p->flag4[IJK]>0 && p->DF[IJK]==-2)
        d->rhsvec.V[n] = WHin[IJK];
        }
	
	++n;
	}
    
    if(p->A513==1)
    {
    n=0;
	LOOP
	{
        if(p->wet[IJ]==1 && p->DF[IJK]>0)
        {
            if(p->flag4[Im1JK]<0 || p->DF[Im1JK]<0)
            {
            d->rhsvec.V[n] -= d->M.s[n]*WH[IJK];
            d->M.s[n] = 0.0;
            }
            
            if(p->flag4[Ip1JK]<0 || p->DF[Ip1JK]<0)
            {
            d->rhsvec.V[n] -= d->M.n[n]*WH[IJK];
            d->M.n[n] = 0.0;
            }
            
            if(p->flag4[IJm1K]<0 || p->DF[IJm1K]<0)
            {
            d->rhsvec.V[n] -= d->M.e[n]*WH[IJK]*p->y_dir;
            d->M.e[n] = 0.0;
            }
            
            if(p->flag4[IJp1K]<0 || p->DF[IJp1K]<0)
            {
            d->rhsvec.V[n] -= d->M.w[n]*WH[IJK]*p->y_dir;
            d->M.w[n] = 0.0;
            }
            
            if(p->flag4[IJKm1]<0 || p->DF[IJKm1]<0)
            {
            d->rhsvec.V[n] -= d->M.b[n]*WH[IJK];
            d->M.b[n] = 0.0;
            }
            
            if(p->flag4[IJKp1]<0 || p->DF[IJKp1]<0)
            {
            d->rhsvec.V[n] -= d->M.t[n]*WH[IJK];
            d->M.t[n] = 0.0;
            }
  
        }
	++n;
	}
    }
    
    // A 513 2: neighbour values; at a direct forcing solid (DF < 0 inside the domain) the mirrored value of the
    // cell, as in the ghost cells of the domain walls (start4V): tangential symmetric, normal antisymmetric.
    // The forced velocity (0) of the solid cell would make the solid a no-slip wall, the domain walls are slip
    // walls (wall friction only with A 519 2, nhflow_wall.h).
    if(p->A513==2)
    {
    n=0;
	LOOP
	{
        if(p->wet[IJ]==1 && p->DF[IJK]>0)
        {
            if(p->flag4[Im1JK]<0 || p->DF[Im1JK]<0)
            {
            d->rhsvec.V[n] -= d->M.s[n]*(p->DF[Im1JK]<0 && p->flag4[Im1JK]>0 ? WH[IJK] : WH[Im1JK]);
            d->M.s[n] = 0.0;
            }
            
            if(p->flag4[Ip1JK]<0 || p->DF[Ip1JK]<0)
            {
            d->rhsvec.V[n] -= d->M.n[n]*(p->DF[Ip1JK]<0 && p->flag4[Ip1JK]>0 ? WH[IJK] : WH[Ip1JK]);
            d->M.n[n] = 0.0;
            }
            
            if(p->flag4[IJm1K]<0 || p->DF[IJm1K]<0)
            {
            d->rhsvec.V[n] -= d->M.e[n]*(p->DF[IJm1K]<0 && p->flag4[IJm1K]>0 ? WH[IJK] : WH[IJm1K])*p->y_dir;
            d->M.e[n] = 0.0;
            }
            
            if(p->flag4[IJp1K]<0 || p->DF[IJp1K]<0)
            {
            d->rhsvec.V[n] -= d->M.w[n]*(p->DF[IJp1K]<0 && p->flag4[IJp1K]>0 ? WH[IJK] : WH[IJp1K])*p->y_dir;
            d->M.w[n] = 0.0;
            }
            
            if(p->flag4[IJKm1]<0 || p->DF[IJKm1]<0)
            {
            d->rhsvec.V[n] -= d->M.b[n]*(p->DF[IJKm1]<0 && p->flag4[IJKm1]>0 ? -WH[IJK] : WH[IJKm1]);
            d->M.b[n] = 0.0;
            }
            
            if(p->flag4[IJKp1]<0 || p->DF[IJKp1]<0)
            {
            d->rhsvec.V[n] -= d->M.t[n]*(p->DF[IJKp1]<0 && p->flag4[IJKp1]>0 ? -WH[IJK] : WH[IJKp1]);
            d->M.t[n] = 0.0;
            }
  
        }
	++n;
	}
    }
	
    // sharp thin bodies (X 330 'mobility sharp'): no diffusive exchange through the body
    if(d->thinbody!=nullptr)
    d->thinbody->matrix_walls(p,d,WH);
    
    psolv->startV(p,pgc,WHdiff,d->rhsvec,d->M,4);
	
    pgc->start4V(p,WHdiff,gcval_wh);
    
	time=pgc->timer()-starttime;
	p->witer=p->solveriter;
	if(p->mpirank==0 && p->D21==1 && (p->count%p->P12==0))
	cout<<"wdiffiter: "<<p->witer<<"  wdifftime: "<<setprecision(4)<<time<<endl;
}
