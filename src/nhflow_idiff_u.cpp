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
#include"nhflow_bcmom.h"
#include"slice.h"
#include"vrans.h"
#include"nhflow_curv.h"

nhflow_idiff::nhflow_idiff(lexer* p)
{
	gcval_u=10;
	gcval_v=11;
	gcval_w=12;
    
    gcval_uh=14;
	gcval_vh=15;
	gcval_wh=16;
}

nhflow_idiff::~nhflow_idiff()
{
}

void nhflow_idiff::diff_u(lexer *p, fdm_nhf *d, ghostcell *pgc, ioflow *pflow, solver *psolv, double *UHdiff, double *UHin, double *UH, double *VH, double *WH, slice &WL, double alpha)
{
	starttime=pgc->timer();
    
    double visc_IP,visc_IM1,visc_IP1,visc_JM1,visc_JP1,visc_KM1,visc_KP1;
    double visc_IPh,visc_KM1h,visc_KP1h,cvt,cvb;
    
    // HLES split (A 561): horizontal stresses (xx, yy, xy) with nu_h = EVH, stresses with a z index with nu_v = EV
    double *EVh = (p->A561>0) ? d->EVH : d->EV;

    LOOP
    UHdiff[IJK] = UHin[IJK];
    
    pgc->start4V(p,UHdiff,gcval_uh);
    
    pflow->rkinflow_nhflow(p,d,pgc,UHdiff,UHin);
    
    // the mixed terms of diff_u, diff_v and diff_w read the diagonal neighbours
    pgc->start4V_edges(p,UH);
    pgc->start4V_edges(p,VH);
    pgc->start4V_edges(p,WH);
    
    if(p->geo_curv==1)
    nhflow_curv::diff_div(p,UH,VH);

    n=0;
    LOOP
	{
        if(p->wet[IJ]==1 && p->DF[IJK]>0)
        {  
            visc_IP = d->VISC[IJK] + d->EV[IJK];
            visc_IPh = d->VISC[IJK] + EVh[IJK];
            
            visc_IM1 = 0.5*(visc_IPh + d->VISC[Im1JK] + EVh[Im1JK]);
            visc_IP1 = 0.5*(visc_IPh + d->VISC[Ip1JK] + EVh[Ip1JK]);
            
            visc_JM1 = 0.5*(visc_IPh + d->VISC[IJm1K] + EVh[IJm1K]);
            visc_JP1 = 0.5*(visc_IPh + d->VISC[IJp1K] + EVh[IJp1K]);
            
            visc_KM1 = 0.5*(visc_IP + d->VISC[IJKm1] + d->EV[IJKm1]);
            visc_KP1 = 0.5*(visc_IP + d->VISC[IJKp1] + d->EV[IJKp1]);
            
            visc_KM1h = 0.5*(visc_IPh + d->VISC[IJKm1] + EVh[IJKm1]);
            
            // A 518 2 resolved no-slip bed: the bed face has the molecular viscosity of the cell, nu_t = 0 at the
            // wall (the ghost cells of VISC (0) and EV (copied) are not wall values)
            if(p->A518==2 && p->flag4[IJKm1]<0)
            visc_KM1 = visc_KM1h = d->VISC[IJK];
            visc_KP1h = 0.5*(visc_IPh + d->VISC[IJKp1] + EVh[IJKp1]);
            
            // breaking viscosity vb, face values the mean of the two cells (both cells of a face use the same coefficient):
            //  A 550 1: in the top layer only; the face to the layer below takes vb/2 from both sides (k = knoz-1, knoz-2)
            //  A 550 3: in all layers on all faces, the eddy viscosity of Kennedy et al. (2000) as a turbulent viscosity of
            //           the column (with the horizontal faces only, the surf zone depended on the number of layers)
            //  A 550 4: as A 550 3 with the depth profile of the orbital velocity (nhflow_breaking_profile.h)
            //  A 556: share of vb on the faces between the layers (the vertical stress), 1 in full (nhflow_vbv). With A 556 < 1
            //         vb acts along the sigma layers (horizontal faces only): the sigx, sigy parts of the sigma faces, the
            //         sigxx terms and the explicit mixed terms do not take it (nhflow_vbsig)
            if(p->A550>=3 || k==p->knoz-1)
            {
            if(!nhflow_vbsig(p))
            {
            visc_IP +=  nhflow_vbz(p,d,i,j,p->ZP[KP]);
            visc_IPh += nhflow_vbz(p,d,i,j,p->ZP[KP]);
            }
            visc_IM1 += 0.5*(nhflow_vbz(p,d,i,j,p->ZP[KP]) + nhflow_vbz(p,d,i-1,j,p->ZP[KP]));
            visc_IP1 += 0.5*(nhflow_vbz(p,d,i,j,p->ZP[KP]) + nhflow_vbz(p,d,i+1,j,p->ZP[KP]));
            visc_JM1 += 0.5*(nhflow_vbz(p,d,i,j,p->ZP[KP]) + nhflow_vbz(p,d,i,j-1,p->ZP[KP]));
            visc_JP1 += 0.5*(nhflow_vbz(p,d,i,j,p->ZP[KP]) + nhflow_vbz(p,d,i,j+1,p->ZP[KP]));
            }

            if(p->A550<3 && k==p->knoz-1)
            {
            visc_KM1 += 0.5*nhflow_vbv(p)*d->vb(i,j);
            visc_KP1 += nhflow_vbv(p)*d->vb(i,j);
            if(!nhflow_vbsig(p)) visc_KM1h += 0.5*d->vb(i,j);
            if(!nhflow_vbsig(p)) visc_KP1h += d->vb(i,j);
            }

            if(p->A550<3 && k==p->knoz-2)
            {
            visc_KP1 += 0.5*nhflow_vbv(p)*d->vb(i,j);
            if(!nhflow_vbsig(p)) visc_KP1h += 0.5*d->vb(i,j);
            }

            if(p->A550>=3)
            {
            visc_KM1 += nhflow_vbv(p)*nhflow_vbz(p,d,i,j,p->ZN[KP]);
            visc_KP1 += nhflow_vbv(p)*nhflow_vbz(p,d,i,j,p->ZN[KP1]);
            if(!nhflow_vbsig(p)) visc_KM1h += nhflow_vbz(p,d,i,j,p->ZN[KP]);
            if(!nhflow_vbsig(p)) visc_KP1h += nhflow_vbz(p,d,i,j,p->ZN[KP1]);
            }

            
            // vertical coefficient at the faces k-1/2 (sigma metrics at FIJK) and k+1/2 (FIJKp1)
            sigxyz2_b = pow(p->sigx[FIJK],2.0) + pow(p->sigy[FIJK],2.0) + pow(p->sigz[IJ],2.0);
            sigxyz2_t = pow(p->sigx[FIJKp1],2.0) + pow(p->sigy[FIJKp1],2.0) + pow(p->sigz[IJ],2.0);
            
            // vertical faces: the sigx, sigy parts belong to the horizontal stresses (nu_h), the sigz part to the
            // vertical one (nu_v); identical to visc*sigxyz2 without the split
            if(p->A561>0 || nhflow_vbv(p)<1.0)
            {
            cvt = visc_KP1h*(pow(p->sigx[FIJKp1],2.0) + pow(p->sigy[FIJKp1],2.0)) + visc_KP1*pow(p->sigz[IJ],2.0);
            cvb = visc_KM1h*(pow(p->sigx[FIJK],2.0) + pow(p->sigy[FIJK],2.0)) + visc_KM1*pow(p->sigz[IJ],2.0);
            }
            else
            {
            cvt = visc_KP1*sigxyz2_t;
            cvb = visc_KM1*sigxyz2_b;
            }
            
            // curvilinear grid (G 50): compact horizontal rows, the rest explicit (nhflow_curv.h)
            if(p->geo_curv==1)
            {
            double cIp,cIm,cJp,cJm;
            nhflow_curv::lapcoef(p,i,j,cIp,cIm,cJp,cJm);
            
            d->M.p[n]  =  visc_IP1*cIp + visc_IM1*cIm + visc_JP1*cJp + visc_JM1*cJm
                        
                        + cvt/(p->DZP[KP]*p->DZN[KP])
                        + cvb/(p->DZP[KM1]*p->DZN[KP])
                        
                        + CPORNH/(alpha*p->dt);
            
            d->M.n[n] = -visc_IP1*cIp;
            d->M.s[n] = -visc_IM1*cIm;
            d->M.w[n] = -visc_JP1*cJp;
            d->M.e[n] = -visc_JM1*cJm;
            
            d->M.t[n] = -cvt/(p->DZP[KP]*p->DZN[KP])
                        - visc_KP1h*p->sigxx[FIJK]/((p->DZP[KP]+p->DZP[KM1]));
                        
            d->M.b[n] = -cvb/(p->DZP[KM1]*p->DZN[KP])
                        + visc_KM1h*p->sigxx[FIJK]/((p->DZP[KP]+p->DZP[KM1]));
            
            d->rhsvec.V[n] = (CPORNH*UHin[IJK])/(alpha*p->dt) + (p->A561>0 ? nhflow_curv::diff_explicit_hv(p,1,i,j,k,UH,VH,WH,visc_IPh,visc_IP) : visc_IP*nhflow_curv::diff_explicit(p,1,i,j,k,UH,VH,WH));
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
            const double cn = 2.0*visc_IP1/(p->DXP[IP]*p->DXN[IP]);
            const double cs = 2.0*visc_IM1/(p->DXP[IM1]*p->DXN[IP]);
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
                        
                        + cvt/(p->DZP[KP]*p->DZN[KP])
                        + cvb/(p->DZP[KM1]*p->DZN[KP])
                        
                        + CPORNH/(alpha*p->dt);
            

            d->M.n[n] = -cn*nhflow_idiff_cons::wb(p,WL,i,j,k,i+1,j,i+1,j,vbn,visc_IP1);
            d->M.s[n] = -cs*nhflow_idiff_cons::wb(p,WL,i,j,k,i-1,j,i-1,j,vbs,visc_IM1);

            d->M.w[n] = -cw*nhflow_idiff_cons::wb(p,WL,i,j,k,i,j+1,i,j+1,vbw,visc_JP1);
            d->M.e[n] = -ce*nhflow_idiff_cons::wb(p,WL,i,j,k,i,j-1,i,j-1,vbe,visc_JM1);

            d->M.t[n] = -cvt/(p->DZP[KP]*p->DZN[KP]);
                        
            d->M.b[n] = -cvb/(p->DZP[KM1]*p->DZN[KP]);
            
            
            d->rhsvec.V[n] = visc_IPh*((VH[Ip1Jp1K]*r[2][2]-VH[Im1Jp1K]*r[0][2]) - (VH[Ip1Jm1K]*r[2][0]-VH[Im1Jm1K]*r[0][0]))/((p->DXP[IP]+p->DXP[IM1])*(p->DYP[JP]+p->DYP[JM1]))*p->y_dir
                           + visc_IP*((WH[Ip1JKp1]*r[2][1]-WH[Im1JKp1]*r[0][1]) - (WH[Ip1JKm1]*r[2][1]-WH[Im1JKm1]*r[0][1]))/((p->DXP[IP]+p->DXP[IM1])*(p->DZP[KP]+p->DZP[KM1]))*p->sigz[IJ]


						 + (CPORNH*UHin[IJK])/(alpha*p->dt)
                            
                            + nhflow_idiff_cons::mixed(p,WL,UH,p->sigx,i,j,k,1,0,p->DXP[IP],p->DXP[IM1],p->DXN[IP],visc_IM1-vm*vbs,visc_IP1-vm*vbn,visc_KM1h,visc_KP1h)
                            
                            + nhflow_idiff_cons::mixed(p,WL,UH,p->sigy,i,j,k,0,1,p->DYP[JP],p->DYP[JM1],p->DYN[JP],visc_JM1-vm*vbe,visc_JP1-vm*vbw,visc_KM1h,visc_KP1h)*p->y_dir;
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
        d->rhsvec.V[n] = UHin[IJK];
        }
        
	++n;
	}
    
    // bed face (A 518), implicit, before A 513 (which takes the faces to solid or ghost cells with the values of the
    // stage input UH, explicitly: lagged by the stage, an error of the order nu dt/dz^2 of the bed cell)
    //  1 wall-function bed: zero gradient, the bed shear is the friction of A 519 on the diagonal of the bed cell
    //  2 resolved no-slip bed: u = 0 on the bed face. The no-slip condition holds for the velocity of the stage,
    //    X + dt F: the explicit sources F (pressure gradient, convection) are added to the solution X of this
    //    system afterwards (nhflow_momentum_RK2/RK3). With dt F of zero gradient the ghost of X is -X - 2 dt F of
    //    the cell; the ghost -X alone left the splitting error dt D(F) in the steady state, 2 nu dt/dz^2 of the
    //    bed shear (laminar channel with 10 layers: +3.5 % in the bed cell, growing with finer layers)
    n=0;
	LOOP
	{
        if(p->wet[IJ]==1 && p->DF[IJK]>0 && p->flag4[IJKm1]<0)
        {
            if(p->A518==2)
            {
            d->M.p[n] -= d->M.b[n];
            d->rhsvec.V[n] += 2.0*d->M.b[n]*p->dt*CPORNH*d->F[IJK];
            }
            else
            {
            d->M.p[n] += d->M.b[n];
            
                // bed friction of the wall-function bed (A 519), implicit: gamma (X + dt F) in the bed cell
                // (nhflow_bcmom::bed_gamma), so that bed shear and vertical diffusion are solved together
                if(k==0 && nhflow_bcmom::bed_implicit(p))
                {
                const double gam = nhflow_bcmom::bed_gamma(p,d,i,j,k,WL(i,j));
                
                d->M.p[n] += gam;
                d->rhsvec.V[n] -= gam*p->dt*CPORNH*d->F[IJK];
                }
            }
            
        d->M.b[n] = 0.0;
        }
	++n;
	}
    
    // free surface: zero gradient, implicit as the bed face, before A 513. With the value of the stage input
    // (A 513 1) or its ghost cell (A 513 2) the face carried the flux nu (UH - X)/dz^2 = nu dt F/dz^2 in the
    // steady state, a shear stress at the free surface in the direction of the forcing (uniform open-channel flow,
    // k-epsilon, 10 layers, dt 1 s: the normal depth 4 % too small, in proportion to dt).
    // Not in a breaking column (vb > 0, A 550): there the face keeps A 513, as before. The breaking viscosity of
    // A 550 1 sits on that face in full (visc_KP1), and A 513 ties the top layer to the velocity of the stage input
    // with it, part of the dissipation the breaking model was calibrated with; with the zero gradient the solitary wave
    // of the conical island (Briggs et al. 1995, case C, RK2) ran over the top of the island, run-up error 0.22 d
    // instead of 0.066 d
    n=0;
	LOOP
	{
        if(p->wet[IJ]==1 && p->DF[IJK]>0 && k==p->knoz-1 && !(p->A550>0 && d->vb(i,j)>0.0))
        {
        d->M.p[n] += d->M.t[n];
        d->M.t[n] = 0.0;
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
            d->rhsvec.V[n] -= d->M.s[n]*UH[IJK];
            d->M.s[n] = 0.0;
            }
            
            if(p->flag4[Ip1JK]<0 || p->DF[Ip1JK]<0)
            {
            d->rhsvec.V[n] -= d->M.n[n]*UH[IJK];
            d->M.n[n] = 0.0;
            }
            
            if(p->flag4[IJm1K]<0 || p->DF[IJm1K]<0)
            {
            d->rhsvec.V[n] -= d->M.e[n]*UH[IJK]*p->y_dir;
            d->M.e[n] = 0.0;
            }
            
            if(p->flag4[IJp1K]<0 || p->DF[IJp1K]<0)
            {
            d->rhsvec.V[n] -= d->M.w[n]*UH[IJK]*p->y_dir;
            d->M.w[n] = 0.0;
            }
            
            if(p->flag4[IJKm1]<0 || p->DF[IJKm1]<0)
            {
            d->rhsvec.V[n] -= d->M.b[n]*UH[IJK];
            d->M.b[n] = 0.0;
            }
            
            if(p->flag4[IJKp1]<0 || p->DF[IJKp1]<0)
            {
            d->rhsvec.V[n] -= d->M.t[n]*UH[IJK];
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
            d->rhsvec.V[n] -= d->M.s[n]*(p->DF[Im1JK]<0 && p->flag4[Im1JK]>0 ? -UH[IJK] : UH[Im1JK]);
            d->M.s[n] = 0.0;
            }
            
            if(p->flag4[Ip1JK]<0 || p->DF[Ip1JK]<0)
            {
            d->rhsvec.V[n] -= d->M.n[n]*(p->DF[Ip1JK]<0 && p->flag4[Ip1JK]>0 ? -UH[IJK] : UH[Ip1JK]);
            d->M.n[n] = 0.0;
            }
            
            if(p->flag4[IJm1K]<0 || p->DF[IJm1K]<0)
            {
            d->rhsvec.V[n] -= d->M.e[n]*(p->DF[IJm1K]<0 && p->flag4[IJm1K]>0 ? UH[IJK] : UH[IJm1K])*p->y_dir;
            d->M.e[n] = 0.0;
            }
            
            if(p->flag4[IJp1K]<0 || p->DF[IJp1K]<0)
            {
            d->rhsvec.V[n] -= d->M.w[n]*(p->DF[IJp1K]<0 && p->flag4[IJp1K]>0 ? UH[IJK] : UH[IJp1K])*p->y_dir;
            d->M.w[n] = 0.0;
            }
            
            if(p->flag4[IJKm1]<0 || p->DF[IJKm1]<0)
            {
            d->rhsvec.V[n] -= d->M.b[n]*(p->DF[IJKm1]<0 && p->flag4[IJKm1]>0 ? UH[IJK] : UH[IJKm1]);
            d->M.b[n] = 0.0;
            }
            
            if(p->flag4[IJKp1]<0 || p->DF[IJKp1]<0)
            {
            d->rhsvec.V[n] -= d->M.t[n]*UH[IJK];
            d->M.t[n] = 0.0;
            }
        }
	++n;
	}
    }
	
    // sharp thin bodies (X 330 'mobility sharp'): no diffusive exchange through the body
    if(d->thinbody!=nullptr)
    d->thinbody->matrix_walls(p,d,UH);
    
    psolv->startV(p,pgc,UHdiff,d->rhsvec,d->M,4);
    
    pgc->start4V(p,UHdiff,gcval_uh);
    
	time=pgc->timer()-starttime;
	p->uiter=p->solveriter;
	if(p->mpirank==0 && p->D21==1 && (p->count%p->P12==0))
	cout<<"udiffiter: "<<p->uiter<<"  udifftime: "<<setprecision(4)<<time<<endl;
}
