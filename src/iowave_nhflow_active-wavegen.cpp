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

#include"iowave.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"

void iowave::nhflow_active_wavegen(lexer *p, fdm_nhf *d, ghostcell *pgc, double *U, double *V, double *W, double *UH, double *VH, double *WH, slice &WL)
{
    double eta_R,Uc,eta_T,eta_M;
        
        double etaval=0.0;
        
        // B 98 8 (wavemakers; the wave theories generate at a Riemann edge, nhflow_gen_edge): gauges and filter once
        // per step on all ranks (global sums), non-hydrostatic pressure of the predicted reflected wave at the edge
        // (Poisson boundary value)
        if(sirw_in.on)
        {
        sirw_in.update(p,pgc,d->eta,p->simtime);
        
            if(d->Pbc==nullptr)
            p->Darray(d->Pbc,p->imax*p->jmax*(p->kmax+2));
            
            for(n=0;n<p->gcslin_count;n++)
            {
            i=p->gcslin[n][0];
            j=p->gcslin[n][1];
            
                for(k=0; k<=p->knoz; ++k)
                d->Pbc[FIm1JK] = k<p->knoz ? p->W1*sirw_in.pressure(p->simtime,p->ZN[KP]*d->WL(i,j) + d->bed(i,j) - p->phimean) : 0.0;
            }
        }
        
        // B 98 9: gauge on the paddle face and filter once per step on all ranks (global sums), one paddle velocity
        double Upad = 0.0;
        if(paddle_in.on)
        {
        const double e = paddle_gauge(p,d,pgc,-1);
        paddle_in.update(p,e,p->simtime);
        Upad = paddle_in.velocity(p->simtime);
        }
        
        // wave theory
        if(p->B92<20 || p->B92>29)
        for(n=0;n<p->gcslin_count;n++)
        {
        i=p->gcslin[n][0];
        j=p->gcslin[n][1];
        
            if(p->A515==1)
            etaval = d->eta(i,j);
            
            if(p->A515==2 || p->A515==4)
            {
            etaval = d->eta(i,j);
            }
            
            if(p->A515==3)
            {
            etaval = eta(i-1,j);
            
            WL(i-1,j) = etaval + d->depth(i,j);
            WL(i-2,j) = etaval + d->depth(i,j);
            WL(i-3,j) = etaval + d->depth(i,j);
            }
        
        d->eta(i-1,j) = etaval;
        d->eta(i-2,j) = etaval;
        d->eta(i-3,j) = etaval;
        }
        
        // wave maker
        if(p->B92>=20 && p->B92<=29)
        for(n=0;n<p->gcslin_count;n++)
        {
        i=p->gcslin[n][0];
        j=p->gcslin[n][1];
        
            if(p->A515==1)
            etaval = d->eta(i,j);
            
            if(p->A515==2 || p->A515==4)
            {
            etaval = d->eta(i,j);
            }
            
            if(p->A515==3)
            {
            etaval = eta(i-1,j);
            
            WL(i-1,j) = etaval + d->depth(i,j);
            WL(i-2,j) = etaval + d->depth(i,j);
            WL(i-3,j) = etaval + d->depth(i,j);
            }
        d->eta(i-1,j) = etaval;
        d->eta(i-2,j) = etaval;
        d->eta(i-3,j) = etaval;
        }
        
        
        // B 98 9: the second-order discharge of the paddle per unit width (signal and correction, without the current,
        // times the surface elevation) for the moving face (arc_paddle::face). The face covers the correction alone,
        // not the signal twice, where the signal has its own: A 515 4 (the flux of the signal over the still-water
        // depth, no net <u eta>), or the paddle table of B 119 with B 114 f2min < 0 (the slow difference frequencies,
        // most of the slow part: 70 % in a 2D flume with regular waves).
        double qsum=0.0, wsum=0.0;
        const bool face_signal = !(p->A515==4 || (p->B119==1 && p->B114_f2min<0.0 && p->B92>=21 && p->B92<=23));
        
        // wavegen
        count=0;
		for(n=0;n<p->gcin_count;n++)
		{
		i=p->gcin[n][0];
		j=p->gcin[n][1];
		k=p->gcin[n][2];	
        
            WETDRYDEEP
            {
            uvel=uval[count]*ramp(p);
            vvel=vval[count]*ramp(p);
            wvel=wval[count]*ramp(p);

                U[Im1JK]=uvel+p->Ui;
                U[Im2JK]=uvel+p->Ui;
                U[Im3JK]=uvel+p->Ui;
                    
                V[Im1JK]=vvel;
                V[Im2JK]=vvel;
                V[Im3JK]=vvel;
                    
                W[Im1JK]=wvel;
                W[Im2JK]=wvel;
                W[Im3JK]=wvel;
            
            uvel=UHval[count]*ramp(p);
            vvel=VHval[count]*ramp(p);
            wvel=WHval[count]*ramp(p);
            
                UH[Im1JK]=uvel;
                UH[Im2JK]=uvel;
                UH[Im3JK]=uvel;
                
                VH[Im1JK]=vvel;
                VH[Im2JK]=vvel;
                VH[Im3JK]=vvel;
                
                WH[Im1JK]=wvel;
                WH[Im2JK]=wvel;
                WH[Im3JK]=wvel;
            
                
                // fsf deviation
                // target at this column, ramped like the velocities
                eta_T = ramp(p)*wave_eta(p,pgc,xgen(p),ygen(p));
                
                // B 536 1: piston wavemaker against the linear surface elevation of the paddle signal at this
                // cell (progressive and evanescent modes) instead of the shallow-water estimate
                if(p->B536==1 && p->B92>=20 && p->B92<=29 && wave_arc())
                eta_T = wave_eta_arc(p,pgc,p->XP[IP]-p->global_xmin);
                
                eta_M = d->eta(i,j); 
                eta_R = eta_T-eta_M;
				
                Uc=eta_R*sqrt(9.81/p->wd);
                
                // B 98 8 (SIRW): the band from the two gauges, shallow water for the deviation from target and
                // predicted reflected wave
                if(sirw_in.on)
                Uc = (eta_R + sirw_in.eta(p->simtime))*sqrt(9.81/p->wd) + sirw_in.velocity(p->simtime,p->ZSP[IJK]-p->phimean);
                
                U[Im1JK] += Uc;
                U[Im2JK] += Uc;
                U[Im3JK] += Uc;
                
                UH[Im1JK] += (eta_R+d->depth(i,j))*Uc;
                UH[Im2JK] += (eta_R+d->depth(i,j))*Uc;
                UH[Im3JK] += (eta_R+d->depth(i,j))*Uc;
                
                // B 98 9: the paddle velocity of the filter, uniform over the depth (piston); the paddle as a moving
                // slip wall, the ghost cells mirrored about the paddle velocity (U, UH, flux over the actual depth) and
                // symmetric (V, W). A ghost velocity equal to the paddle velocity with a zero-gradient surface lets half
                // of the incoming flux out: the B 98 3 paddle at rest absorbed 66-96 % of the returning waves.
                if(paddle_in_req)
                {
                const double Dc = d->eta(i,j)+d->depth(i,j);
                const double Upaddle = uval[count]*ramp(p) + Upad;
                const double Up = Upaddle + p->Ui + paddle_in.face_velocity(Dc);
                qsum += p->DZN[KP]*p->DYN[JP]*d->eta(i,j)*(face_signal ? Upaddle : Upad);
                wsum += p->DZN[KP]*p->DYN[JP];
                const int c[3] = {Im1JK,Im2JK,Im3JK};
                const int m[3] = {IJK,Ip1JK,Ip2JK};
                
                    for(int q=0; q<3; ++q)
                    {
                    U[c[q]]  = 2.0*Up - U[m[q]];
                    UH[c[q]] = 2.0*Dc*Up - UH[m[q]];
                    V[c[q]]  = V[m[q]];
                    VH[c[q]] = VH[m[q]];
                    W[c[q]]  = W[m[q]];
                    WH[c[q]] = WH[m[q]];
                    }
                }
                
                // curvilinear grid (G 50): current and correction along the normal of the inflow face
                if(p->geo_curv==1)
                {
                const int qf = (i-1-p->imin)*p->jmax + (j-p->jmin);
                const double len = p->LEN1[qf];
                const double nx = len>0.0 ? p->SX1[qf]/len : 1.0, ny = len>0.0 ? p->SY1[qf]/len : 0.0;
                const int c[3] = {Im1JK,Im2JK,Im3JK};
                
                    for(int q=0; q<3; ++q)
                    {
                    U[c[q]]  = uval[count]*ramp(p) + p->Ui*nx + Uc*nx;
                    V[c[q]]  = vval[count]*ramp(p) + p->Ui*ny + Uc*ny;
                    UH[c[q]] = UHval[count]*ramp(p) + (eta_R+d->depth(i,j))*Uc*nx;
                    VH[c[q]] = VHval[count]*ramp(p) + (eta_R+d->depth(i,j))*Uc*ny;
                    }
                }
         }
         ++count;
		}
        
        if(paddle_in_req)
        {
        qsum = pgc->globalsum(qsum);
        wsum = pgc->globalsum(wsum);
        paddle_in.face(p,wsum>0.0 ? qsum/wsum : 0.0,p->dt);
        }
}