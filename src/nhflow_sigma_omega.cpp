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

#include"nhflow_sigma.h"
#include"lexer.h"
#include"nhflow_curv.h"
#include"fdm_nhf.h"
#include"vrans_definitions.h"
#include"ghostcell.h"
#include"nhflow_lock.h"

#define WLVL (fabs(d->WL(i,j))>0.00005?d->WL(i,j):1.0e20)
#define HX (fabs(d->hx(i,j))>1.0e-20?d->hx(i,j):1.0e20)
#define HXP (fabs(0.5*(d->WL(i,j)+d->WL(i+1,j)))>1.0e-20?0.5*(d->WL(i,j)+d->WL(i+1,j)):1.0e20)
#define HY (fabs(d->hy(i,j))>1.0e-20?d->hy(i,j):1.0e20)

void nhflow_sigma::omega_update(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL, double *U, double *V, double *W)
{ 
    if(p->geo_curv==1)
    {
        FLOOP
        d->omegaF[FIJK] = 0.0;

        LOOP
        d->omegaF[FIJKp1] =   d->omegaF[FIJK]
                            - p->DZN[KP]*(d->detadt(i,j) + nhflow_curv::divh(p,d->FEx,d->FEy,i,j,k));
    }

    if(p->geo_curv==0)
    {
    const int K = p->knoz;
    const int si = p->jmax*p->kmax, sj = p->kmax;

        SLICEBASELOOP
        {
        k=0;
        const int q = IJK;
        const int *fl = p->flag4+q, *f7 = p->flag7+FIJK;
        const double *__restrict fx = d->FEx+q, *__restrict fw = d->FEx+q-si, *__restrict fy = d->FEy+q, *__restrict fs = d->FEy+q-sj;
        const double *__restrict dz = p->DZN+marge;
        double *__restrict o = d->omegaF+FIJK;
        const double dx = p->DXN[IP], dy = p->DYN[JP], yd = p->y_dir, et = d->detadt(i,j);

            for(int c=0; c<=K; ++c)
            if(f7[c]>0)
            o[c] = 0.0;

        double w = o[0];

            for(int c=0; c<K; ++c)
            {
            if(fl[c]>0)
            o[c+1] = w - dz[c]*(et + (fx[c] - fw[c])/dx + (fy[c] - fs[c])/dy*yd);
            w = o[c+1];
            }
        }
    }

    // ship lock (lock.txt): the water of the ports leaves its layer through the faces above
    if(d->lock!=nullptr)
    d->lock->omega(p,d);
    
    // VRANS (B 200 1, B 221 1): the sigma faces move with the free surface (z_t = sigma D_t) through the
    // porous structure, which is fixed in space. The water volume a moving face sweeps is n_f sigma D_t,
    // not sigma D_t (Reynolds transport of the fluid fraction, d/dt int_V(t) n dV = int n v_g.N dA):
    //      omega_f = Q_f - n_f sigma_f D_t,   Q_f the Darcy flux through the face from the layer continuity.
    // The loops above give Q_f - sigma_f D_t (storage 1 in every layer); with D_t = -sum(div)/n_s
    // (continuity n_s deta/dt + div Q = 0) the flux through the surface was sum(div)(1/n_s - 1) instead of 0,
    // and every porous layer below a moving surface got a spurious vertical flux (1-n_f) sigma_f D_t
    // (0.5 m/s at the run-down over an armour layer). Face porosity n_f: mean of the two cells, the
    // surface porosity n_s (d->PORS) at the free surface. Open water (n = 1) unchanged.
    // (particles of REEF3D::DEM, E 28: the same, with n_s of the surface cell)
    if((p->B200==1 && p->B221==1) || (p->B200!=1 && PORFLOWNH && p->B221>=1))
    LOOP
    {
        const double nf = (k==p->knoz-1) ? PORSURFNH : 0.5*(d->POR[IJK] + d->POR[IJKp1]);
        
        d->omegaF[FIJKp1] += (1.0 - nf)*p->ZN[KP1]*d->detadt(i,j);
    }
    
      
    GC4LOOP
    if(p->gcb4[n][3]==6 && p->gcb4[n][4]==3)
    {
    i=p->gcb4[n][0];
    j=p->gcb4[n][1];
    k=p->gcb4[n][2];
    
        k+=1;
        d->omegaF[FIJK] =  0.0;
        d->omegaF[FIJKp1] =  0.0;
        if(k+2<p->kmin+p->kmaxF) d->omegaF[FIJKp2] =  0.0;
        if(k+3<p->kmin+p->kmaxF) d->omegaF[FIJKp3] =  0.0;
    }
    
    GC4LOOP
    if(p->gcb4[n][3]==5 && p->gcb4[n][4]==21)
    {
    i=p->gcb4[n][0];
    j=p->gcb4[n][1];
    k=p->gcb4[n][2];
        
        d->omegaF[FIJK] =  0.0;
        d->omegaF[FIJKm1] =  0.0;
        if(k-2>=p->kmin) d->omegaF[FIJKm2] =  0.0;
        if(k-3>=p->kmin) d->omegaF[FIJKm3] =  0.0;
    }
    

    FLOOP
    if(p->wet[IJ]==0)
    d->omegaF[FIJK] = 0.0;
    
    pgc->start7S(p,d->omegaF,17);
    
    // the heights of the cell faces and centres
    SLICELOOP4
    {
    const double wl = WL(i,j), zb = d->bed(i,j);
    k=0;
    double *__restrict zn = p->ZSN + FIJK, *__restrict zp = p->ZSP + IJK;
    const double *__restrict sn = p->ZN + marge, *__restrict sp = p->ZP + marge;

        for(int c=0; c<=p->knoz; ++c)
        zn[c] = sn[c]*wl + zb;

        for(int c=0; c<p->knoz; ++c)
        zp[c] = sp[c]*wl + zb;
    }

    pgc->start7S(p,p->ZSN,1);
    pgc->start5V(p,p->ZSP,1);

    SLICELOOP4
    {
    // (the vertical ghost cells again: start7S and start5V copy the first and last value)
    const double wl = WL(i,j), zb = d->bed(i,j);
    k=0;
    double *zn = p->ZSN + FIJK, *zp = p->ZSP + IJK;

        for(int m=1; m<=3; ++m)
        {
        if(-m>=p->kmin) zn[-m] = p->ZN[marge-m]*wl + zb;
        if(-m>=p->kmin) zp[-m] = p->ZP[marge-m]*wl + zb;
        if(p->knoz+m<p->kmin+p->kmaxF) zn[p->knoz+m] = p->ZN[marge+p->knoz+m]*wl + zb;
        if(p->knoz-1+m<p->kmin+p->kmax) zp[p->knoz-1+m] = p->ZP[marge+p->knoz-1+m]*wl + zb;
        }
    }
}




