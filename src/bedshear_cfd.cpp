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

#include"bedshear.h"
#include"lexer.h"
#include"fdm.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"sediment_fdm.h"
#include"turbulence.h"
#include"sliceint.h"


bedshear::bedshear(lexer *p, turbulence *ppturb) : norm_vec(p), kappa(0.4), uw_mean(p), vw_mean(p), uw_old(p), vw_old(p), uw_hat(p),
                                                    uw_dt(p), vw_dt(p), ua_old(p), va_old(p), ua_dt(p), va_dt(p)
{
    ta_old=0.0;
    ta_count=0;
    tau=0.0;
    tauc=0.0;
    pturb=ppturb;
    tw_old=0.0;
    tw_dt=0.0;
    tw_count=0;
    tw_fw=0.0;
}

// S 16 9 ------------------------------------------------------------------------------------------
// The log law at the sample height assumes that the boundary layer reaches the sample. Under waves the
// wave boundary layer is only a few mm thick, the sample (1.6 DZN, or the first cell) lies in the
// free stream, and the log law then gives a far too small shear stress. The wave friction stress
//     tau_w = 0.5 rho fw(A/ks) |u_w|^2,   fw = 1.39 (A/z0)^-0.52 <= 0.3, z0 = ks/30   (Soulsby 1997)
// uses the oscillatory part u_w = u - u_mean of the same velocity sample (u_mean: running mean over
// one wave period, the current); A = Uhat T/2pi with the orbital amplitude of the sample
//     Uhat^2 = |u_w|^2 + |du_w/dt|^2/omega^2   (exact for a harmonic motion)
// and T = S 58 (if > 0) or the period of the wave generation. S 16 9 takes max(tau_log, tau_w):
// in a current (no wave period, or u_w -> 0) it is S 16 1. Wave-current interaction is not included.
//
// S 59 mode phi:
// mode 2: wave-current interaction after Soulsby (1997, DATA13). The current part is the log law at the
// sample height with the running mean (the current), tau_c = rho (|u_mean|/u+)^2, the mean stress
//     tau_m = tau_c [1 + 1.2 (tau_w/(tau_c + tau_w))^3.2],   tau_w = 0.5 rho fw Uhat^2,
// acts in the direction of the current, and the instantaneous wave stress 0.5 rho fw |u_w*| u_w* is added as
// a vector: |tau| = |tau_m e_c + tau_w(t)|. The peak is tau_m + tau_w (collinear) as DATA13, the period
// mean is about tau_m, a current alone gives the log law of S 16 1 (horizontal velocity) and waves alone tau_w.
// DATA13 assumes that the sample lies above the wave boundary layer and sees the free-stream orbital velocity.
// When the current boundary layer and the oscillation share the sample (shallow, current-dominated flow), the
// oscillation at the sample is damped and the log law with the total velocity is the better estimate.
// mode 1 (recommended) therefore takes max(tau_log, DATA13): the log law where the boundary layer reaches the
// sample, DATA13 under waves.
// phi: phase lead of the wave stress over the sample velocity in deg (the bed shear stress of a wave
// boundary layer leads the free-stream velocity), u_w* = u_w cos(phi) + (du_w/dt) sin(phi)/omega, the
// harmonic shifted by phi; also used with mode 0.
void bedshear::tau_wave_step(lexer *p)
{
    // time since the previous call: the derivative of the sample needs a new time level
    tw_dt = p->simtime - tw_old;
    
    if(tw_dt>1.0e-12)
    {
    tw_old = p->simtime;
    ++tw_count;
    }
}

double bedshear::tau_wave(lexer *p, double uvel, double vvel, double ks, double density)
{
    double T = p->S58>0.0 ? p->S58 : p->wT;
    
    if(T<=1.0e-10)
    return 0.0;
    
    double omega = 2.0*PI/T;
    
    // current: running mean over one wave period; oscillatory part and its amplitude
    // (kept when called twice at the same time level)
    if(tw_dt>1.0e-12)
    {
        if(tw_count>1)
        {
        double r = MIN(tw_dt/T, 1.0);
        uw_mean(i,j) += r*(uvel - uw_mean(i,j));
        vw_mean(i,j) += r*(vvel - vw_mean(i,j));
        }
        
        double uw = uvel - uw_mean(i,j);
        double vw = vvel - vw_mean(i,j);
        
        double uhat2 = uw*uw + vw*vw;
        
        if(tw_count>1)
        {
        double dudt = (uw - uw_old(i,j))/tw_dt;
        double dvdt = (vw - vw_old(i,j))/tw_dt;
        
        uhat2 += (dudt*dudt + dvdt*dvdt)/(omega*omega);
        
        uw_dt(i,j) = dudt;
        vw_dt(i,j) = dvdt;
        }
        
    uw_hat(i,j) = sqrt(uhat2);
    uw_old(i,j) = uw;
    vw_old(i,j) = vw;
    }
    
    double A = uw_hat(i,j)/omega;
    double z0 = MAX(ks,1.0e-12)/30.0;
    
    double fw = A>1.0e-12 ? MIN(1.39*pow(A/z0,-0.52), 0.3) : 0.3;
    
    tw_fw = fw;
    
    // S 59: phase lead of the wave stress
    if(p->S59_phi!=0.0)
    {
    const double ph = p->S59_phi*(PI/180.0);
    const double ul = uw_old(i,j)*cos(ph) + uw_dt(i,j)*sin(ph)/omega;
    const double vl = vw_old(i,j)*cos(ph) + vw_dt(i,j)*sin(ph)/omega;
    
    return 0.5*density*fw*(ul*ul + vl*vl);
    }
    
    return 0.5*density*fw*(uw_old(i,j)*uw_old(i,j) + vw_old(i,j)*vw_old(i,j));
}

double bedshear::tau_wave_current(lexer *p, double uvel, double vvel, double ks, double density, double zs)
{
    // updates the running mean, the oscillatory part and fw (once per bed column and step)
    tau_wave(p,uvel,vvel,ks,density);
    
    double T = p->S58>0.0 ? p->S58 : p->wT;
    
    // no wave period: log law of the horizontal sample velocity
    if(T<=1.0e-10)
    {
    const double up = uplus(zs,ks);
    return density*(uvel*uvel + vvel*vvel)/(up*up);
    }
    
    const double omega = 2.0*PI/T;
    
    // current: log law with the running mean
    const double ub = uw_mean(i,j);
    const double vb = vw_mean(i,j);
    const double uc = sqrt(ub*ub + vb*vb);
    const double up = uplus(zs,ks);
    const double tau_c = density*uc*uc/(up*up);
    
    // waves: amplitude of the wave stress, and the instantaneous wave stress vector (with the phase lead)
    const double tau_wa = 0.5*density*tw_fw*uw_hat(i,j)*uw_hat(i,j);
    
    double ul = uw_old(i,j);
    double vl = vw_old(i,j);
    
    if(p->S59_phi!=0.0)
    {
    const double ph = p->S59_phi*(PI/180.0);
    ul = uw_old(i,j)*cos(ph) + uw_dt(i,j)*sin(ph)/omega;
    vl = vw_old(i,j)*cos(ph) + vw_dt(i,j)*sin(ph)/omega;
    }
    
    const double ua = sqrt(ul*ul + vl*vl);
    const double twx = 0.5*density*tw_fw*ua*ul;
    const double twy = 0.5*density*tw_fw*ua*vl;
    
    // DATA13 mean stress in the direction of the current
    double tau_m = 0.0;
    
    if(tau_c>0.0)
    tau_m = tau_c*(1.0 + 1.2*pow(tau_wa/(tau_c + tau_wa), 3.2));
    
    const double tx = (uc>1.0e-12 ? tau_m*ub/uc : 0.0) + twx;
    const double ty = (uc>1.0e-12 ? tau_m*vb/uc : 0.0) + twy;
    
    return sqrt(tx*tx + ty*ty);
}

bedshear::~bedshear()
{
}

// local water depth above the bed of column (i,j): the zero of the level set above bedzh (CFD)
double bedshear::waterdepth(lexer *p, fdm *a, sediment_fdm *s)
{
    const int kb = s->bedk(i,j);
    double zfs = s->bedzh(i,j);
    
    if(a->phi(i,j,kb)<0.0)
    return 0.0;
    
    for(int q=kb+1; q<p->knoz; ++q)
    {
        if(a->phi(i,j,q)<0.0)
        {
        const double p0 = a->phi(i,j,q-1);
        const double p1 = a->phi(i,j,q);
        zfs = p->ZP[q-1+marge] + p0/(p0-p1)*(p->ZP[q+marge] - p->ZP[q-1+marge]);
        return MAX(0.0, zfs - s->bedzh(i,j));
        }
    }
    
    return p->ZP[p->knoz-1+marge] - s->bedzh(i,j);
}

/*--------------------------------------------------------------------
k at the height z_k above the wall of the fluid at the bed of column (i,j), for the k term of S 16 10 and 11 (z_k = 3.5 d50)

  The wall law of k-omega (komega_bc) produces k in the first cell from the mean velocity next to the wall.
  Where the flow separates and reattaches (behind a weir, a sill, a step) that velocity is small, and k of the
  first cell stays low, while the turbulence of the shear layer above reaches the bed and moves the grains
  (submerged weir, Zhang et al. 2021: the scour starts where the shear layer reattaches). k a few grain
  diameters above the bed takes in this turbulence; on a flat bed in equilibrium it is close to the k of the
  first cell, so the log law decides as before. Linear between the cell centres of the column, at most half way
  to a solid body or the free surface above.
  Where the centre of the first fluid cell lies higher than z_k (fine sand on coarse cells) the grid does not
  resolve z_k: k of the reference cell of the log law, kr0 (the first centre at least half a cell above the bed
  level). The first fluid cell itself, with its centre less than half a cell above the bed level, has the k of the
  wall law, the one z_k is to avoid (pipeline of Mao 1986, d50 0.36 mm on 5 mm cells: with it the mean bed shear
  stress fell by 20 % and the scour at 10 min from 0.37 to 0.30 D).
--------------------------------------------------------------------*/
static double kin_height(lexer *p, fdm *a, turbulence *pt, int i, int j, double zbed, double zk, int kr0)
{
    if(pt==nullptr)
    return 0.0;
    
    int kb = MAX(0,MIN(p->knoz-1, p->posc_k(zbed)));

    // the wall of the fluid at the bed: the face under its first fluid cell (topo >= 0 at the centre), as the
    // k-omega wall law and column_tau with wall 1; the bed level set inside a cell does not move it
    int kf = kb;

    while(kf>0 && a->topo(i,j,kf-1)>=0.0)
    --kf;

    while(kf+1<p->knoz && a->topo(i,j,kf)<0.0)
    ++kf;

    const double zw = p->ZN[kf+increment::marge];
    int k0 = -1;
    
    // first fluid cell above that wall
    for(int k=kf;k<p->knoz;++k)
    if(a->topo(i,j,k)>=0.0 && a->phi(i,j,k)>=0.0 && !(p->solidread>0 && a->solid(i,j,k)<0.0))
    {
    k0=k;
    break;
    }
    
    if(k0<0)
    return 0.0;
    
    // at least one cell above the wall: the k of the first cell alone is the one that the wall law makes from the
    // velocity next to the bed. With 3.5 d50 below the first cell centre (fine sand on coarse cells) the k term took
    // that k alone: Mao pipeline (CPM, 0.36 mm sand on 5 mm cells), k in the gap under the pipe 8 times lower than
    // in the cell above it, S/D at 30 min 0.32 (with the earlier reference cell of the log law and the earlier CPM
    // 0.41, with this 0.47 in two realisations; Mao 0.44). Where 3.5 d50 is more than a cell (TUM weir: 2.98 mm on
    // 2.5 and 2.78-2.86 mm cells; piano key weir: 23 mm on 12.5 mm) nothing changes
    double zref = zw + MAX(zk, p->DZN[k0+increment::marge]);
    
    // z_k below the first cell centre: not resolved
    if(zref<=p->ZP[k0+increment::marge])
    return MAX(pt->kinval(i,j,kr0),0.0);
    
    // top of the fluid column: solid body or free surface, at most half way
    for(int kk=k0+1; kk<p->knoz; ++kk)
    {
        double ztop = 1.0e20;
        
        if(p->solidread>0 && a->solid(i,j,kk)<0.0)
        ztop = p->ZP[kk+increment::marge] + a->solid(i,j,kk);
        
        if(a->phi(i,j,kk)<0.0)
        ztop = MIN(ztop, p->ZP[kk+increment::marge] + a->phi(i,j,kk));
        
        if(ztop<1.0e19)
        {
        zref = MIN(zref, zw + 0.5*(ztop - zw));
        break;
        }
    }
    
    if(zref<=p->ZP[k0+increment::marge])
    return MAX(pt->kinval(i,j,k0),0.0);
    
    int kr = k0;
    while(kr+1<p->knoz && p->ZP[kr+1+increment::marge]<=zref)
    ++kr;
    
    if(kr+1>=p->knoz)
    return MAX(pt->kinval(i,j,kr),0.0);
    
    double f = (zref - p->ZP[kr+increment::marge])/(p->ZP[kr+1+increment::marge] - p->ZP[kr+increment::marge]);
    
    return MAX((1.0-f)*pt->kinval(i,j,kr) + f*pt->kinval(i,j,kr+1), 0.0);
}

// CFD
void bedshear::taubed(lexer *p, fdm * a, ghostcell *pgc, sediment_fdm *s)
{
	int count;
	double zval,taukin,tauvel,density;
    double tau_eff,tau_i;
    
    if(p->S16==9)
    tau_wave_step(p);
    
    SEDSLICELOOP
    {
    k = s->bedk(i,j);
    
    xip= p->XP[IP];
	yip= p->YP[JP];
    dist = p->DZN[KP];
    tau_eff = 0.0;
		
    density = s->ro(i,j);
    
	
    if(p->S16==1 || p->S16==9)
    {
    dist = p->DZN[KP];
    
    // sample height: 1.6 DZN above the bed; S 69 1: at most half the local water depth (thin swash films:
    // 1.6 DZN lies in the air above them), at least half a cell
    double zs = 1.6*dist;
    
    if(p->S69==1)
    {
    const double h = waterdepth(p,a,s);
    zs = MAX(0.5*dist, MIN(1.6*dist, 0.5*h));
    }
    
    zval = s->bedzh(i,j) + zs;
    

    uvel=p->ccipol1(a->u,xip,yip,zval);
    vvel=p->ccipol2(a->v,xip,yip,zval);
    wvel=p->ccipol3(a->w,xip,yip,zval);

    u_abs = sqrt(uvel*uvel + vvel*vvel  + wvel*wvel);
    
    // S 69 1: only the bed-parallel part of the sample velocity shears the bed
    if(p->S69==1)
    {
    const double sx = (s->bedzh(i+1,j) - s->bedzh(i-1,j))/(p->DXP[IP] + p->DXP[IM1]);
    const double sy = p->j_dir==1 ? (s->bedzh(i,j+1) - s->bedzh(i,j-1))/(p->DYP[JP] + p->DYP[JM1]) : 0.0;
    const double un = (-sx*uvel - sy*vvel + wvel)/sqrt(1.0 + sx*sx + sy*sy);
    
    u_abs = sqrt(MAX(0.0, u_abs*u_abs - un*un));
    
        // dry bed: no shear
        if(waterdepth(p,a,s)<1.0e-4)
        u_abs = 0.0;
    }

    // log law at the height of the velocity sample
    u_plus = uplus(zs,s->ks_eff(i,j));

    tau_eff = density*(u_abs*u_abs)/(u_plus*u_plus);
    
    // tau_wave updates the running mean: called once (MAX is a macro)
    if(p->S16==9 && p->S59<1)
    {
    double tau_w = tau_wave(p,uvel,vvel,s->ks_eff(i,j),density);
    tau_eff = MAX(tau_eff, tau_w);
    }
    
    // S 59 1: max(tau_log, Soulsby DATA13), S 59 2: Soulsby DATA13
    if(p->S16==9 && p->S59>=1)
    {
    double tau_wc = tau_wave_current(p,uvel,vvel,s->ks_eff(i,j),density,zs);
    tau_eff = p->S59==1 ? MAX(tau_eff, tau_wc) : tau_wc;
    }
    }
    
    
    if(p->S16==2)
    {
    dist = 1.1*p->DZN[KP];
    
    zval = s->bedzh(i,j) + dist;
    
        uvel=p->ccipol1(a->u,xip,yip,zval);
        vvel=p->ccipol2(a->v,xip,yip,zval);
        wvel=p->ccipol3(a->w,xip,yip,zval);
        
    u_abs = sqrt(uvel*uvel + vvel*vvel  + wvel*wvel);

    u_plus = uplus(dist,s->ks_eff(i,j));
    
    
    zval = s->bedzh(i,j) + 0.5*p->DZN[KP];

    tau_eff = MAX(density*(u_abs*u_abs)/(u_plus*u_plus), density*pturb->ccipol_a_kinval(p,pgc,xip,yip,zval)*0.3);
    }
    
    if(p->S16==3)
    {
	double v_t,v_d;
		
	xip = p->XP[IP];
	yip = p->YP[JP];

    zval = s->bedzh(i,j) + 0.6*p->DZN[KP];
	

    uvel=p->ccipol1(a->u,xip,yip,zval);
    vvel=p->ccipol2(a->v,xip,yip,zval);
    wvel=p->ccipol3(a->w,xip,yip,zval);
        
    v_d=p->ccipol4(a->visc,xip,yip,zval);
    v_t=p->ccipol4(a->eddyv,xip,yip,zval);

    u_abs = sqrt(uvel*uvel + vvel*vvel);
    
    // velocity gradient between the bed and the sample at 0.6 DZN
    tau_eff = density*(v_d + v_t)*(u_abs/(0.6*p->DZN[KP]));
    }
    
	if(p->S16==4)
    {
    zval = s->bedzh(i,j) + 0.5*p->DZN[KP];
    
    tau_eff = density*pturb->ccipol_a_kinval(p,pgc,xip,yip,zval)*0.3;
    }
	
	if(p->S16==5)
    {
    zval = s->bedzh(i,j) + 0.5*p->DZN[KP];
    
        uvel=p->ccipol1(a->u,xip,yip,zval);
        vvel=p->ccipol2(a->v,xip,yip,zval);
        wvel=p->ccipol3(a->w,xip,yip,zval);

        u_abs = sqrt(uvel*uvel + vvel*vvel);
			   
    u_plus = uplus(0.5*p->DZN[KP],s->ks(i,j));


    tauvel=density*(u_abs*u_abs)/(u_plus*u_plus);
	
	taukin=density*pturb->ccipol_a_kinval(p,pgc,xip,yip,zval)*0.3;
	
	tau_eff = sqrt(fabs(tauvel))*sqrt(fabs(taukin));
    }
    
    if(p->S16==6)
    {
        double Cval,wh;
        count=0;
        uvel=vvel=wh=0.0;
        KLOOP
        PCHECK
        {
            if(a->phi(i,j,k)>=0.0)
            {
            uvel+=0.5*(a->u(i,j,k)+a->u(i-1,j,k));
            vvel+=0.5*(a->v(i,j,k)+a->v(i,j-1,k));
            ++count;
            wh+=p->DZN[KP];
            }
        }

        // dry column: no shear
        tau_eff = 0.0;
        
        if(count>0)
        {
        uvel=uvel/double(count);
        vvel=vvel/double(count);

        Cval=18.0*log10(MAX((12.0*wh)/s->ks(i,j),10.0));

        u_abs = sqrt(uvel*uvel + vvel*vvel);
	
        tau_eff = density*pow(sqrt(9.81)*(u_abs/Cval),2.0);
        }
        
        k = s->bedk(i,j);
    }
    
    if(p->S16==7)
    {
    // horizontal velocity at half the first cell height (zval was not set in this branch)
    zval = s->bedzh(i,j) + 0.5*p->DZN[KP];

    uvel=p->ccipol1(a->u,xip,yip,zval);
    vvel=p->ccipol2(a->v,xip,yip,zval);


    u_abs = sqrt(uvel*uvel + vvel*vvel);

    u_plus = uplus(0.5*p->DZN[KP],s->ks(i,j));

    tau_eff = density*(u_abs*u_abs)/(u_plus*u_plus);
    }
    
    
    if(p->S16==8)
    {
    double ustar,y_plus,visc,ks_plus,tau0;
    double v_d,v_t;
    
    visc=p->W2;
    
    zval = s->bedzh(i,j) + 1.6*p->DZN[KP];
    
        uvel=p->ccipol1(a->u,xip,yip,zval);
        vvel=p->ccipol2(a->v,xip,yip,zval);
        wvel=p->ccipol3(a->w,xip,yip,zval);
        
        v_d=p->ccipol4(a->visc,xip,yip,zval);
        v_t=p->ccipol4(a->eddyv,xip,yip,zval);

        
    // predictor    
    dist = 1.6*p->DZN[KP];
    u_abs = sqrt(uvel*uvel + vvel*vvel);
    u_plus = uplus(dist,s->ks(i,j));
    tau0=tau=density*(u_abs*u_abs)/(u_plus*u_plus);
    ustar=sqrt(tau/density);
    
    visc = v_d;
    
    
        // corrector
        for(int qn=0; qn<5;++qn)
        {
        y_plus = ustar*dist;
        
        ks_plus = visc + 0.246*ustar*s->ks(i,j);
        
        u_plus = (1.0/kappa)*log(MAX(y_plus/ks_plus,1.0)) + 5.0;

        
        tau_eff = MIN(density*(u_abs*u_abs)/pow((u_plus>1.0e-4?u_plus:1.0e20),2.0), tau0*3.5);

        ustar=sqrt(tau_eff/density);
        }
    }
    
    // S 16 10: the bed shear stress of the CPM bedload layer (bedshear::column_tau): log law at the first cell
    // centre at least half a cell above the bed level, or S 63 cells above it, the distance measured from the wall
    // of the fluid at the bed (wall 1, as the CPM bedload layer with Q 79 1), and max(log law, 0.3 rho k) with
    // k at 3.5 d50 above that wall (kin_height: in separated flow the log law gives a fraction of the skin friction,
    // validation 16, and k of the first cell does not see the turbulence of a reattaching shear layer; TUM
    // submerged weir: 3.5 d50 follows the measured scour depth to 3 h); the bed load is then the mean over the
    // distribution of the instantaneous stress (bedload_stochastic)
    // S 16 11: the same with two velocity scales, sqrt(log law * 0.3 rho k), zero where the flow reattaches
    if(p->S16==10 || p->S16==11)
    {
        double tx=0.0, ty=0.0, hc=0.0;
        bool rest=false;
        
        bedshear::column_tau(p,a,pturb,i,j,s->bedzh(i,j),s->ks_eff(i,j),p->S63,p->S16==11?2:1,density,tx,ty,hc,rest,1);

        tau_eff = sqrt(tx*tx + ty*ty);
    }
    
    // tau_i for Ti: grain roughness, log law at the height of the velocity sample
        dist = 1.6*p->DZN[KP];
        
        zval = s->bedzh(i,j) + dist;
        
        uvel=p->ccipol1(a->u,xip,yip,zval);
        vvel=p->ccipol2(a->v,xip,yip,zval);
        wvel=p->ccipol3(a->w,xip,yip,zval);
        
        u_abs = sqrt(uvel*uvel + vvel*vvel  + wvel*wvel);
        
        u_plus = uplus(dist,s->ks(i,j));

        tau_i = density*(u_abs*u_abs)/(u_plus*u_plus);
    
    s->tau_eff(i,j) = tau_eff;
    s->tau_i(i,j) = tau_i;
    s->shearvel_eff(i,j) = sqrt(tau_eff/density);
    s->shields_eff(i,j) = tau_eff/((p->S22-density)*fabs(p->W22)*p->S20);
    }
}

void bedshear::taucritbed(lexer *p, fdm * a, ghostcell *pgc, sediment_fdm *s)
{
	double density = p->W1;
    
    SEDSLICELOOP
    {
    // water density (a->ro(i,j,0) was the density of the lowest grid layer, not of the bed cell)
    density = p->W1;
    
    tauc = s->reduce(i,j) * (p->S30*fabs(p->W22)*(p->S22-density))*p->S20;
  
    s->tau_crit(i,j) = tauc;
    s->shearvel_crit(i,j) = sqrt(tauc/density);
    s->shields_crit(i,j) = p->S30*s->reduce(i,j);
    }
    
    SEDSLICELOOP
    s->MOB(i,j) = s->shields_eff(i,j)/(fabs(s->shields_crit(i,j))>1.0e-10?s->shields_crit(i,j):1.0e10);
}


/*--------------------------------------------------------------------
bed shear stress of a bed column from the flow above the bed level set (S 16 10 and the CPM bedload layer)

  reference cell: the first cell centre at least half a cell above the bed level (distance from the topo
  level set, with a rounding tolerance: a flat bed on a cell face puts the centre exactly half a cell above
  it); a solid body above the bed (a pipeline with a small gap) takes the fluid cell below it if there is one,
  else the column is at rest
  href > 0: the velocity of the log law is taken href cells above the bed, linear between the cell centres of
  the column, at most half way to a solid body or the free surface above (the first cell next to the bed is
  under-resolved in an accelerated flow, e.g. the gap below a pipeline)
  log law:  tau = rho (u / u+)^2,  u+ = ln(30 z_r/k_s)/kappa
  kmode 1:  tau = max(tau, 0.3 rho k) with k at z_k = 3.5 d50 above the wall of the fluid at the bed (kin_height,
            the reference cell where the first fluid cell centre lies higher): in a separated or reattaching flow the
            near-bed turbulence moves the grains while the mean velocity next to the bed is small
            (backward-facing step: the log law gives 0-13 % of the measured skin friction in the
            recirculation, 0.3 rho k its size, validation 16)
  k of the first fluid cell does not see the turbulence of a reattaching shear layer, where the k-omega wall law
  makes k from the mean velocity next to the bed (TUM submerged weir: 3.5 d50 follows the measured scour depth to
  3 h with the Eulerian bed; with k of the first cell the CPM bedload layer saw 0.17 Pa at most behind the weir,
  0.4 tau_c, and did not move); the Eulerian S 16 2 interpolates k half a cell above the bed level, which takes in
  the cell below the bed where the bed cuts through the cells
  wall 1 (CPM bedload layer, Q 79 1): the same reference cell, but its distance is measured from the face under the
            first fluid cell of the direct forcing (topo >= 0 at its centre), the wall of the k-omega wall law of
            the fluid at the bed (komega_bc, gcdf4 cells: wall distance half a cell). The fluid sees the bed as the
            faces of its cells: its velocity profile, and the stress it carries, do not change while the bed level
            set moves inside a cell. The bed shear stress is then that of the fluid: on a fixed or mobile bed in a
            periodic channel within 0.7 % of the momentum balance on cells of 10 to 1.25 mm, where the distance to
            the level set (wall 0) gave 2.6-19 % less, depending on the cell size and on where the bed level lies
            in its cell (validation 26)
--------------------------------------------------------------------*/
bool bedshear::column_tau(lexer *p, fdm *a, turbulence *pt, int i, int j, double zbed, double ks, double href, int kmode,
                          double rho, double &tx, double &ty, double &hcell, bool &rest, int wall, int kref)
{
    double kin_ref = -1.0;      // kref 1: k at the reference height
    int kb = MAX(0,MIN(p->knoz-1, p->posc_k(zbed)));
    double ur=0.0, vr=0.0, zr=0.0;
    bool found=false;
    int k;
    
    rest=false;
    ks = MAX(ks, 1.0e-6);
    
    // wall 1: the wall of the fluid at the bed is the face under its first fluid cell (topo >= 0 at the centre)
    int kf = kb;
    
    while(kf>0 && a->topo(i,j,kf-1)>=0.0)
    --kf;
    
    while(kf+1<p->knoz && a->topo(i,j,kf)<0.0)
    ++kf;
    
    const double zwall = p->ZN[kf+marge];

    for(k=kb;k<p->knoz;++k)
    {
        double h = p->DZN[k+marge];

        // the first cell centre at least half a cell above the bed level set
        if(a->topo(i,j,k) >= 0.5*h*(1.0-1.0e-6))
        {
            bool body = p->solidread>0 && a->solid(i,j,k)<0.0;
            
            if(body && k>kb && a->topo(i,j,k-1)>0.0 && a->solid(i,j,k-1)>0.0)
            {
                --k;
                body = false;
            }
            
            rest = body;
            ur = body ? 0.0 : 0.5*(a->u(i-1,j,k) + a->u(i,j,k));
            vr = (body || p->j_dir==0) ? 0.0 : 0.5*(a->v(i,j-1,k) + a->v(i,j,k));
            zr = wall==1 ? MAX(p->ZP[k+marge] - zwall, 0.5*p->DZN[k+marge]) : a->topo(i,j,k);
            hcell = h;
            found = true;
            break;
        }
    }

    // no fluid cell above the bed in this subdomain (vertical decomposition)
    if(!found)
    {
        tx = ty = 0.0;
        hcell = p->DZN[kb+marge];
        return false;
    }

    if(href>0.0 && !rest)
    {
        int k0 = k;
        double h = hcell;
        double zb = wall==1 ? zwall : p->ZP[k0+marge] - a->topo(i,j,k0);
        double zref = zb + href*h;
        
        // top of the fluid column above the bed: solid body or free surface
        for(int kk=k0+1; kk<p->knoz; ++kk)
        {
            double dtop = 1.0e20;
            
            if(p->solidread>0 && a->solid(i,j,kk)<0.0)
            dtop = p->ZP[kk+marge] + a->solid(i,j,kk) - zb;
            
            if(a->phi(i,j,kk)<0.0)
            dtop = MIN(dtop, p->ZP[kk+marge] + a->phi(i,j,kk) - zb);
            
            if(dtop<1.0e19)
            {
                zref = MIN(zref, zb + 0.5*dtop);
                break;
            }
        }
        
        zref = MAX(zref, zb + zr);
        
        // linear between the cell centres around zref (also between the first two: href between half a cell
        // and one and a half cells, as the first cell of a coarser grid on the CPM grid of the mesh refinement)
        int kr = k0;
        while(kr+1<p->knoz && p->ZP[kr+1+marge]<=zref)
        ++kr;
        
        if((kr>k0 || zref>p->ZP[k0+marge]) && kr+1<p->knoz && !(p->solidread>0 && a->solid(i,j,kr+1)<0.0))
        {
            double f = (zref - p->ZP[kr+marge])/(p->ZP[kr+1+marge] - p->ZP[kr+marge]);
            double u0 = 0.5*(a->u(i-1,j,kr) + a->u(i,j,kr)), u1 = 0.5*(a->u(i-1,j,kr+1) + a->u(i,j,kr+1));
            ur = (1.0-f)*u0 + f*u1;
            
            if(kref==1 && pt!=nullptr)
            kin_ref = (1.0-f)*pt->kinval(i,j,kr) + f*pt->kinval(i,j,kr+1);
            
            if(p->j_dir==1)
            {
                double v0 = 0.5*(a->v(i,j-1,kr) + a->v(i,j,kr)), v1 = 0.5*(a->v(i,j-1,kr+1) + a->v(i,j,kr+1));
                vr = (1.0-f)*v0 + f*v1;
            }
            
            zr = zref - zb;
        }
        else if(kr>k0)
        {
            ur = 0.5*(a->u(i-1,j,kr) + a->u(i,j,kr));
            vr = p->j_dir==1 ? 0.5*(a->v(i,j-1,kr) + a->v(i,j,kr)) : 0.0;
            zr = p->ZP[kr+marge] - zb;
            
            if(kref==1 && pt!=nullptr)
            kin_ref = pt->kinval(i,j,kr);
        }
    }

    double um = sqrt(ur*ur + vr*vr);
    
    // k of the k term: at the reference height (kref 1), else at z_k = 3.5 d50 above the wall of the fluid at
    // the bed (kin_height; the reference cell k where the first fluid cell centre lies higher)
    int km = (pt!=nullptr && !rest) ? kmode : 0;
    double kin = 0.0;

    if(km>0)
    kin = kin_ref>=0.0 ? kin_ref : kin_height(p,a,pt,i,j,zbed,3.5*p->S20,k);

    double tau = tau_logk(um, zr, ks, kin, km, rho);

    tx = um>1.0e-12 ? tau*ur/um : 0.0;
    ty = um>1.0e-12 ? tau*vr/um : 0.0;
    
    return true;
}

// the closure of column_tau, shared by the CFD and the NHFLOW column (S 16 10) and the CPM bedload layer
double bedshear::tau_logk(double um, double zr, double ks, double kin, int kmode, double rho)
{
    // u+ >= 1/kappa, as the wall laws of the fluid (bcmom, komega_bc: z >= ks/30 and ln >= 1)
    double up = MAX(log(MAX(30.0*zr/ks, 1.0+1.0e-6)), 1.0)/0.4;
    double us = um/up;
    double tau = rho*us*us;
    
    if(kmode==1)
    tau = MAX(tau, 0.3*rho*MAX(kin,0.0));
    
    // two velocity scales: u* = sqrt(u*_log * C_mu^1/4 k^1/2) with C_mu^1/2 = 0.3, the same as the log law in
    // equilibrium (0.3 k = u*^2), zero where the mean velocity at the reference point vanishes (separation,
    // reattachment), with the size of the k term in the recirculation; without k (no turbulence model) the log law
    if(kmode==2 && kin>0.0)
    tau = sqrt(tau*0.3*rho*kin);
    
    return tau;
}
