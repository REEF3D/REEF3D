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
Authors: Hans Bihs, Alexander Hanke
--------------------------------------------------------------------*/

#include"CPM.h"
#include"part.h"
#include"lexer.h"
#include"fdm.h"
#include"sediment_fdm.h"
#include<algorithm>
#include<vector>
#include"ghostcell.h"

// MP-PIC parcel acceleration
//   dUp/dt = Dp (Uf - Up) - grad(p)/rho_p + g - grad(Ps)/(theta rho_p)
// returns the explicit part F,G,H = Dp Uf - grad(p)/rho_p + g - grad(Ps)/(theta rho_p) (+ solid forcing)
// and the implicit drag coefficient Dpx (=Dpy=Dpz), velocity update: Up = (Up + dt F)/(1 + dt Dp)
void CPM::advec_mppic(lexer *p, fdm *a, part &P, sediment_fdm *s, turbulence *pturb,
                        double *PX, double *PY, double *PZ, double *PU, double *PV, double *PW,
                        double &F, double &G, double &H, double dt)
{
    // fluid pressure gradient
    dPx_val = cip4a(p,dPx,PX[n],PY[n],PZ[n]);
    dPy_val = p->j_dir==1 ? cip4a(p,dPy,PX[n],PY[n],PZ[n]) : 0.0;
    dPz_val = cip4a(p,dPz,PX[n],PY[n],PZ[n]);

    // gravity
    Bx = p->W20;
    By = p->W21;
    Bz = p->W22;

    // Q 74 1: a grain of the bed that was not released into the suspension sees the fluid at rest (below): neither the
    // velocity at the grain nor that of the near-bed closure is needed (almost all parcels)
    const bool bedgrain = p->S10!=2 && p->Q58>0 && p->Q74==1 && P.Hop[n]==0.0 && p->Q50!=1;

    // fluid velocity
    if(bedgrain)
    uf=vf=wf=0.0;
    
    else
    {
    uf = p->ccipol1c(a->u,PX[n],PY[n],PZ[n]);
    vf = p->j_dir==1 ? p->ccipol2c(a->v,PX[n],PY[n],PZ[n]) : 0.0;
    wf = p->ccipol3c(a->w,PX[n],PY[n],PZ[n]);
    }
    
    // S 10 1: the bed is a solid boundary for the fluid
    liftx=lifty=liftz=0.0;
    
    if(p->S10!=2 && !bedgrain)
    {
        shelter = shelter_factor(p,s,PX[n],PY[n],PZ[n],PU[n],PV[n],PW[n]);
        // (parcels added since the ranking, by the suspension or a split: at rest on the bed, not exposed. The whole
        // ranking was dropped for the sub-step when the parcel arrays had grown)
        expo_w = expo.empty() ? -1.0 : (size_t(n)<expo.size() ? expo[n] : 0.0);

        // sub-grid bedload layer (Q 58): the flow moves the bed through the layer only, the exposed
        // grains are fully sheltered (fluid at rest at the grain level, drag against it, no lift)
        if(p->Q58>0)
        shelter = 0.0;
        nearbed_velocity(p,a,PX[n],PY[n],PZ[n],P.D[n]);
        shelter = 1.0;
        expo_w = -1.0;

        // sub-grid bedload layer (Q 58): grains resting on the bed within one cell above the bed
        // level are part of the bed surface, they are moved by the layer only (fluid at rest at the
        // grain level); moving grains (suspension, settling, avalanches) see the resolved flow
        // reduced towards the bed, u delta/h
        // Q 74 1: the grains of the bed that were not released into the suspension (Hop = 0) see no resolved
        // flow anywhere: they are moved by the layer, gravity and the packed bed only. Without it a bed grain
        // more than a cell above the fluid bed (deposited on a crest, lifted by the flow up a lee slope) took
        // the full resolved drag, a second pickup without a closure and not accelerated by Q 65 (pipeline:
        // 0.1-0.8 times the flux of the layer on the lee slope and the only flux beyond the crest of the mound,
        // validations 18 and 21)
        if(p->Q58>0 && p->Q74==1 && P.Hop[n]==0.0)
        {
            uf=vf=wf=0.0;
            liftx=lifty=liftz=0.0;
        }
        
        else if(p->Q58>0)
        {
            double topo = ptopo_p(p,a,int(n),PX[n],PY[n],PZ[n]);

            if(topo>=0.0)
            {
                i = pci(p,n,PX[n]);
                j = pcj(p,n,PY[n]);
                k = pck(p,n,PZ[n]);

                double h = p->DZN[KP];

                if(topo<h)
                {
                    double sp = sqrt(PU[n]*PU[n] + PV[n]*PV[n] + PW[n]*PW[n]);
                    double wgt = sp < 0.1*settling_velocity(p,P.D[n]) ? 0.0 : topo/h;

                    uf *= wgt;
                    vf *= wgt;
                    wf *= wgt;
                    liftx=lifty=liftz=0.0;
                }
            }
        }
    }
    
    // two-way coupling, S 10 2 (porous bed): interstitial velocity u/eps
    if(p->Q50==1 && p->S10==2)
    {
        double eps = MAX(1.0-cip4a(p,Ts,PX[n],PY[n],PZ[n]), 1.0-theta_max);
        eps = MIN(eps,1.0);
        uf/=eps;
        vf/=eps;
        wf/=eps;
    }

    P.Uf[n] = uf;
    P.Vf[n] = vf;
    P.Wf[n] = wf;
    
    // relative velocity
    Urel = uf-PU[n];
    Vrel = vf-PV[n];
    Wrel = wf-PW[n];
    
    Tsval = cip4a(p,Ts,PX[n],PY[n],PZ[n]);
    
    // drag coefficient
    Dpx = drag_model(p,P.D[n],P.RO[n],sqrt(Urel*Urel + Vrel*Vrel + Wrel*Wrel),Tsval);
    Dpy = Dpz = Dpx;

    // explicit forces
    F = Dpx*uf - dPx_val/P.RO[n] + Bx + liftx;
    G = Dpy*vf - dPy_val/P.RO[n] + By + lifty;
    H = Dpz*wf - dPz_val/P.RO[n] + Bz + liftz;
    
    // inter-particle normal stress
    if(p->Q12>0)
    {
    dTx_val = cip4a(p,dTx,PX[n],PY[n],PZ[n]);
    dTy_val = p->j_dir==1 ? cip4a(p,dTy,PX[n],PY[n],PZ[n]) : 0.0;
    dTz_val = cip4a(p,dTz,PX[n],PY[n],PZ[n]);
    
    double Tdiv = P.RO[n]*MAX(Tsval, 0.5*theta_bed);
    
    F -= dTx_val/Tdiv;
    G -= dTy_val/Tdiv;
    H -= dTz_val/Tdiv;
    }
    
    if(p->j_dir==0)
    G=0.0;
    
    P.Test[n] = Tsval;

    // solid forcing
    double fx,fy,fz;
    
    // jammed bed (Q 58, S 10 1): below a mobile surface layer of thickness psi = Q 64 h the bed of the
    // parcels (iso-surface of the solid fraction) is rigid, as are the solid bodies. The surface layer
    // is free (no constraint), the transition to the rigid bed is a smooth Heaviside over -2 psi .. -psi.
    // Slopes then fail by avalanches of the surface layer, held by the Coulomb friction (repose);
    // deep failures need the yield of the column, Q 67.
    // The constraint is applied to the new velocity after drag and friction, u -> (1 - Hs) u
    // (Hjam, in the time schemes): an explicit forcing would leave the velocity dt*F of the
    // other forces in the jammed bed, a creep of mm/s. A partial constraint is a relaxation per
    // sub-step, so it is kept out of the mobile layer.
    // (Without the layer the forcing of the fluid does the same with the fluid's bed, X 41.)
    Hjam = 0.0;
    
    if(p->Q58>0 && p->S10==1)
    {
        i = pci(p,n,PX[n]);
        j = pcj(p,n,PY[n]);
        k = pck(p,n,PZ[n]);
        
        double psi = p->Q64*p->DZN[KP];
        double phi = ptopo_p(p,a,int(n),PX[n],PY[n],PZ[n]);
        
        if(p->solidread>0)
        phi = MIN(phi, p->ccipol4_b(a->solid,PX[n],PY[n],PZ[n]));
        
        double xi = phi + 1.5*psi;
        double hw = 0.5*psi;
        Hjam = xi>=hw ? 0.0 : (xi<=-hw ? 1.0 : 0.5*(1.0 - xi/hw - (1.0/PI)*sin(PI*xi/hw)));
        
        // Q 67: the bed below the surface layer is jammed only within the Mohr-Coulomb yield of its column
        if(p->Q67>0 && Hjam>0.0)
        Hjam *= yield_weight(p,PX[n],PY[n],PZ[n]);
        
        // Q 69: the bed is jammed only where the seepage leaves its contact network loaded,
        // ratio of the overburden with and without the seepage: none below 5 %, full above 30 %
        if(p->Q69>0 && Hjam>0.0)
        {
            double pn = cip4a(p,Pnos,PX[n],PY[n],PZ[n]);
            
            if(pn>1.0e-12)
            {
                double r = cip4a(p,Pov,PX[n],PY[n],PZ[n])/pn;
                Hjam *= MAX(0.0, MIN(1.0, (r-0.05)/0.25));
            }
        }
        
        fx = fy = fz = 0.0;
    }
    else
    {
    fx = p->ccipol1c(a->fbh1,PX[n],PY[n],PZ[n])*(0.0-PU[n])/dt;
    fy = p->ccipol2c(a->fbh2,PX[n],PY[n],PZ[n])*(0.0-PV[n])/dt;
    fz = p->ccipol3c(a->fbh3,PX[n],PY[n],PZ[n])*(0.0-PW[n])/dt;
    }

    F += fx;
    G += fy;
    H += fz;

    // relax
    if(p->Q73>0)
    {
    double r = rf(p,PX[n],PY[n]);
    F *= r;
    G *= r;
    H *= r;
    }

    // error call
    if(F!=F || G!=G || H!=H || PU[n]!=PU[n] || PV[n]!=PV[n] || PW[n]!=PW[n])
    nan_stop(p,int(n),"force on a parcel");
}

/*--------------------------------------------------------------------
fluid velocity at parcels inside the bed for S 10 1, where the bed (topo<0) is a
solid boundary for the fluid and the bed surface lies on the grid scale:

  - surface layer, depth below the bed surface delta < d (the top grain layer): exposed grains,
    fluid velocity sampled 0.5 h above the bed surface along the bed normal and
    scaled to the grain with the logarithmic law of the wall,
        u_g = u_ref ln(30 d/ks)/ln(30 (0.5h)/ks),   ks = S 21 d50, d the parcel diameter
  - deeper: the pore water moves with the grains (local solid velocity)
  - linear transition between d and 2 d (the exposed volume per bed area is theta d,
    independent of the cell size)
--------------------------------------------------------------------*/
void CPM::nearbed_velocity(lexer *p, fdm *a, double xp, double yp, double zp, double dp)
{
    liftx=lifty=liftz=0.0;
    nb_w=nb_fac=0.0;
    
    double topo = ptopo_p(p,a,int(n),xp,yp,zp);
    
    if(topo>=0.0)
    return;
    
    i = pci(p,n,xp);
    j = pcj(p,n,yp);
    k = pck(p,n,zp);
    
    double h = p->DZN[KP];
    double delta = -topo;
    
    // pore water with the grains
    double ug = cip4a(p,Us,xp,yp,zp);
    double vg = p->j_dir==1 ? cip4a(p,Vs,xp,yp,zp) : 0.0;
    double wg = cip4a(p,Ws,xp,yp,zp);
    
    nb_ug=ug; nb_vg=vg; nb_wg=wg;
    
    // exposed layer: the top grain layer, depth below the bed surface delta < d,
    // transition to the pore water velocity between d and 2 d
    double de = MIN(dp, 0.25*h);
    double w = 0.0;
    
    // exposure from the column ranking (exposure_update), else from the depth
    if(expo_w>=0.0)
    w = expo_w;
    
    else if(delta<de)
    w = 1.0;
    
    else if(delta<2.0*de)
    w = (2.0*de-delta)/de;
    
    if(w>0.0)
    {
        // bed normal from the topo level set
        double nx = (ptopo(p,a,xp+0.5*h,yp,zp) - ptopo(p,a,xp-0.5*h,yp,zp));
        double ny = p->j_dir==1 ? (ptopo(p,a,xp,yp+0.5*h,zp) - ptopo(p,a,xp,yp-0.5*h,zp)) : 0.0;
        double nz = (ptopo(p,a,xp,yp,zp+0.5*h) - ptopo(p,a,xp,yp,zp-0.5*h));
        double nm = sqrt(nx*nx + ny*ny + nz*nz);
        
        if(nm>1.0e-10)
        {
            nx/=nm;
            ny/=nm;
            nz/=nm;
        }
        else
        {
            nx=ny=0.0;
            nz=1.0;
        }
        
        double zref = 0.5*h;
        double xr = xp + nx*(delta+zref);
        double yr = yp + ny*(delta+zref);
        double zr = zp + nz*(delta+zref);
        
        double ur = p->ccipol1c(a->u,xr,yr,zr);
        double vr = p->j_dir==1 ? p->ccipol2c(a->v,xr,yr,zr) : 0.0;
        double wr = p->ccipol3c(a->w,xr,yr,zr);
        
        double ks = MAX(mx_nf>0 ? mixture_ks(p,pci(p,-1,xp),p->j_dir==1?pcj(p,-1,yp):0) : p->S21*p->S20, 1.0e-6);
        // velocity at the top of the grain dp in the log layer of the bed roughness ks = S 21 d50:
        // small grains of a mixture lie lower in the roughness and are hidden (WP6)
        double fac = log(MAX(30.0*dp/ks,1.0+1.0e-6))/log(MAX(30.0*zref/ks,1.0+1.0e-6));
        fac = MAX(0.0,MIN(fac,1.0));
        
        uf = w*shelter*fac*ur + (1.0-w)*ug;
        vf = w*shelter*fac*vr + (1.0-w)*vg;
        wf = w*shelter*fac*wr + (1.0-w)*wg;
        
        nb_w=w; nb_fac=fac; nb_xr=xr; nb_yr=yr; nb_zr=zr;
        
        // lift on the exposed grains (Q 54 C_L, Wiberg & Smith 1985):
        //   F_L = 0.5 rho_f C_L A (u_T^2 - u_B^2),  u_T at the grain top, u_B = 0 in the roughness,
        //   per unit mass: 0.75 C_L rho_f/rho_p u_T^2/d, along the bed normal
        if(p->Q54>0.0 && shelter>0.0)
        {
            double ut = fac*ur, vt = fac*vr, wt = fac*wr;
            double un = ut*nx + vt*ny + wt*nz;
            ut -= un*nx;
            vt -= un*ny;
            wt -= un*nz;
            
            double aL = w*0.75*p->Q54*p->W1/p->S22*(ut*ut + vt*vt + wt*wt)/MAX(dp,1.0e-9);
            
            liftx = aL*nx;
            lifty = aL*ny;
            liftz = aL*nz;
        }
    }
    else
    {
        uf = ug;
        vf = vg;
        wf = wg;
    }
}

/*--------------------------------------------------------------------
Bagnold sheltering (Q 57 1, S 10 1)

Bagnold (1956), Owen (1964): the grains in motion carry part of the bed shear stress
and pass it on to the bed in their contacts; the grains at rest only see the rest,

    tau_G = sum over the moving grains of a bed column  mu_s m g' f_m / A
    psi   = max(0, 1 - tau_G/tau_b)

tau_b: bed shear stress of the fluid from the log law at the reference point 0.5 h above
the bed (same velocity as the near-bed closure, ks = S 21 d50), f_m = min(1, |u_p|/(0.1 u*)) the
mobility of a grain. An exposed grain at rest sees the near-bed velocity reduced by psi,
a moving grain the full velocity (it travels in the flow above the bed):

    u_g = w fac u_ref (f_m + (1-f_m) psi) + (1-w) u_s

tau_G is averaged over 1 s and over the neighbouring bed columns (a parcel stands for many
grains). So entrainment stops when the moving grains carry tau_b - tau_c, while they move with the
velocity of the undisturbed near-bed flow: the transport rate follows n u_p with
n ~ (tau_b - tau_c)/(mu_s rho' g d) and u_p ~ u* - u*_c (the structure of MPM type formulas).
--------------------------------------------------------------------*/
void CPM::bagnold_update(lexer *p, fdm *a, ghostcell *pgc, sediment_fdm *s)
{
    if(p->Q57!=1 || p->S10==2)
    return;
    
    const int nj = p->knoy+2;
    tauG.assign((p->knox+2)*nj, 0.0);
    tauB.assign((p->knox+2)*nj, 0.0);
    
    // bed shear stress per column: log law at 0.5 h above the bed level
    for(i=0;i<p->knox;++i)
    for(j=0;j<p->knoy;++j)
    {
        const double ks = MAX(mx_nf>0 ? mixture_ks(p,i,j) : p->S21*p->S20, 1.0e-6);
        k = MAX(0,MIN(p->knoz-1, p->posc_k(s->bedzh(i,j))));
        double h = p->DZN[KP];
        double zr = s->bedzh(i,j) + 0.5*h;
        
        double ur = p->ccipol1c(a->u,p->XP[IP],p->YP[JP],zr);
        double vr = p->j_dir==1 ? p->ccipol2c(a->v,p->XP[IP],p->YP[JP],zr) : 0.0;
        
        double uplus = log(MAX(30.0*0.5*h/ks, 1.0+1.0e-6))/0.4;
        double us = sqrt(ur*ur + vr*vr)/uplus;
        
        tauB[(i+1)*nj + j+1] = p->W1*us*us;
    }
    
    const double vpar = P.ParcelFactor*Vp;
    const double gmag = sqrt(p->W20*p->W20 + p->W21*p->W21 + p->W22*p->W22);
    
    for(n=0;n<P.index;++n)
    if(P.Flag[n]==ACTIVE)
    {
        i = pci(p,n,P.X[n]);
        j = p->j_dir==1 ? pcj(p,n,P.Y[n]) : 0;
        
        if(i<0 || i>=p->knox || j<0 || j>=p->knoy)
        continue;
        
        k = pck(p,n,P.Z[n]);
        double h = p->DZN[KP];
        
        // grains of the bed below the exposed layer do not count
        if(ptopo(p,a,P.X[n],P.Y[n],P.Z[n]) < -2.0*MIN(P.D[n],0.25*h))
        continue;
        
        double ustar = sqrt(tauB[(i+1)*nj + j+1]/p->W1);
        double sp = sqrt(P.U[n]*P.U[n] + P.V[n]*P.V[n] + P.W[n]*P.W[n]);
        double fm = MIN(1.0, sp/MAX(0.1*ustar,1.0e-10));
        
        tauG[(i+1)*nj + j+1] += fm*mu_s*(vpar*P.Wt[n])*(p->S22 - p->W1)*gmag/(p->DXN[IP]*p->DYN[JP]);
    }
    
    // a parcel stands for many grains and a bed column holds less than one moving parcel
    // at Bagnold's limit: tau_G is averaged in time (relaxation time 1 s, once per fluid step)
    // and in space (binomial filter over the neighbouring columns)
    if(bag_count!=p->count)
    {
        double r = bag_count<0 ? 1.0 : MIN(1.0, p->dt/1.0);
        bag_count = p->count;
        
        SLICELOOP4
        tauGf(i,j) += r*(tauG[(i+1)*nj + j+1] - tauGf(i,j));
        
        for(int qn=0;qn<4;++qn)
        {
            pgc->gcsl_start4(p,tauGf,1);
            
            if(perx==1)
            for(j=0;j<p->knoy;++j)
            {
                tauGf(-1,j) = tauGf(p->knox-1,j);
                tauGf(p->knox,j) = tauGf(0,j);
            }
            
            if(pery==1)
            for(i=0;i<p->knox;++i)
            {
                tauGf(i,-1) = tauGf(i,p->knoy-1);
                tauGf(i,p->knoy) = tauGf(i,0);
            }
            
            std::vector<double> tmp((p->knox+2)*nj,0.0);
            
            SLICELOOP4
            {
                double v = 0.5*tauGf(i,j) + 0.25*(tauGf(i-1,j) + tauGf(i+1,j));
                
                if(p->j_dir==1)
                v = 0.5*v + 0.25*(tauGf(i,j-1) + tauGf(i,j+1));
                
                tmp[(i+1)*nj + j+1] = v;
            }
            
            SLICELOOP4
            tauGf(i,j) = tmp[(i+1)*nj + j+1];
        }
        
        pgc->gcsl_start4(p,tauGf,1);
    }
}

double CPM::shelter_factor(lexer *p, sediment_fdm *s, double xp, double yp, double zp, double up, double vp, double wp)
{
    if(p->Q57!=1 || tauG.empty())
    return 1.0;
    
    int ii = pci(p,n,xp);
    int jj = p->j_dir==1 ? pcj(p,n,yp) : 0;
    
    if(ii<0 || ii>=p->knox || jj<0 || jj>=p->knoy)
    return 1.0;
    
    double taub = MAX(tauB[(ii+1)*(p->knoy+2) + jj+1],1.0e-12);
    double psi = MAX(0.0, 1.0 - tauGf(ii,jj)/taub);
    
    double ustar = sqrt(taub/p->W1);
    double sp = sqrt(up*up + vp*vp + wp*wp);
    double fm = MIN(1.0, sp/MAX(0.1*ustar,1.0e-10));
    
    return fm + (1.0-fm)*psi;
}

/*--------------------------------------------------------------------
exposure of the bed parcels (S 10 1)

Only the top grain layer of the bed is exposed to the flow. A parcel position inside a
cell carries no meaning on the grain scale, so the exposed parcels are found by ranking:
in each bed column the topmost parcels inside the bed (topo < 0) up to the volume of one
grain layer

    V_e = theta_0 d A        (A: area of the column)

are exposed, the last one with the remaining fraction. The exposed volume per bed area is
theta_0 d for any cell size and parcel factor.

Graded sediment (S 51): the layer is the surface layer L_a of the mixture (CPM_mixture.cpp),
V_e = theta_0 L_a A, and a parcel of the grain size d is exposed with its share of the layer
times d/L_a. The bed area of a parcel, expo V_parcel/(theta_0 d), is then its volume share of
the surface layer times A: the fractions share the bed area with their volume shares F_q.
--------------------------------------------------------------------*/
void CPM::exposure_update(lexer *p, fdm *a)
{
    if(p->S10==2)
    {
        expo.clear();
        return;
    }
    
    expo.assign(P.index, 0.0);
    
    const int nj = p->knoy+2;
    const size_t nc = size_t(p->knox+2)*nj;
    
    if(mx_nf>0)
    {
        mx_F.assign(nc*mx_nf, 0.0);
        mx_d50.assign(nc, 0.0);
        mx_dm.assign(nc, 0.0);
        mx_d90.assign(nc, 0.0);
        mx_V.assign(nc, 0.0);
    }
    const double vpar = P.ParcelFactor*Vp;
    
    // the bed parcels of each column (flat lists, in the order of the parcels), then sorted from the top
    std::vector<int> &cn = ex_col;
    cn.assign(P.index,-1);
    ex_off.assign(nc+1,0);
    
    for(n=0;n<P.index;++n)
    if(P.Flag[n]>=ACTIVE)
    {
        i = pci(p,n,P.X[n]);
        j = p->j_dir==1 ? pcj(p,n,P.Y[n]) : 0;
        
        if(i<0 || i>=p->knox || j<0 || j>=p->knoy)
        continue;
        
        if(ptopo_p(p,a,int(n),P.X[n],P.Y[n],P.Z[n]) >= 0.0 || P.Hop[n]>0.0)
        continue;
        
        cn[n] = (i+1)*nj + j+1;
        ++ex_off[cn[n]+1];
    }
    
    for(size_t c=0;c<nc;++c)
    ex_off[c+1] += ex_off[c];
    
    ex_list.resize(ex_off[nc]);
    ex_fill.assign(ex_off.begin(), ex_off.end()-1);
    
    for(n=0;n<P.index;++n)
    if(cn[n]>=0)
    ex_list[ex_fill[cn[n]]++] = std::make_pair(P.Z[n],int(n));
    
    for(i=0;i<p->knox;++i)
    for(j=0;j<p->knoy;++j)
    {
        const size_t c = size_t(i+1)*nj + j+1;
        auto b = ex_list.begin() + ex_off[c];
        auto e = ex_list.begin() + ex_off[c+1];
        
        if(b==e)
        continue;
        
        std::sort(b, e, [](const std::pair<double,int> &a1, const std::pair<double,int> &a2){return a1.first!=a2.first ? a1.first>a2.first : a1.second<a2.second;});
        
        // graded sediment (S 51): composition of the surface layer of the column
        if(mx_nf>0)
        mixture_column(p,c,b,e,p->DXN[IP]*p->DYN[JP]);
        
        // graded sediment: the surface layer L_a takes the place of the grain layer, a grain d of it
        // is exposed with d/L_a, so that the exposed parcels of the column cover its bed area
        double Ve = theta_0*(mx_nf>0 ? mx_La : p->S20)*p->DXN[IP]*p->DYN[JP];
        
        for(auto q=b; q!=e && Ve>0.0; ++q)
        {
            int nn = q->second;
            const double vp = vpar*P.Wt[nn];
            double f = MIN(1.0, Ve/vp);
            
            // exposure weight: share of the parcel in the top grain layer
            expo[nn] = mx_nf>0 ? f*MIN(1.0, P.D[nn]/mx_La) : f;
            Ve -= f*vp;
        }
    }
}
