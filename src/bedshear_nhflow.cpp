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
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"sediment_fdm.h"
#include"turbulence.h"
#include"sliceint.h"
#include"nhflow_breaking_profile.h"

// NHFLOW
void bedshear::taubed(lexer *p, fdm_nhf*d, ghostcell *pgc, sediment_fdm *s)
{
    double uabs,cf,manning,tau_i,tau_eff,tau_s;
    double density=p->W1;
    double visc=p->W2;
    double us, usn;
    double U,V,W;
    
    SLICEBASELOOP
    {
    s->tau_eff(i,j) = 0.0;
    s->tau_crit(i,j) = 0.0;
    s->tau_x(i,j) = 0.0;
    s->tau_y(i,j) = 0.0;
    }
    
    
    if(p->S16==9)
    tau_wave_step(p);
    
    if(p->S37==1)
    bed_acceleration(p,d);
    
    // S 28 2 with waves that the flow resolves: B 50 is the roughness of the ripples in weak flow. Strong flow washes them
    // out: ks falls with the mobility psi = U^2/((s - 1) g d50) as the ripple roughness of van Rijn (2007, J. Hydraul. Eng.
    // 133(6), 649-667), 150 d50 below psi = 50, 182.5 d50 - 0.65 psi d50 up to 250, 20 d50 above, here relative to
    // 150 d50 = B 50 (d50 0.2 mm: 3 cm). U^2 = Uw^2 + Uc^2 from running means over 20 wave periods (B 93): Uc the mean
    // velocity of the bottom cell, Uw = sqrt(2) times the standard deviation, the amplitude of the regular wave with the
    // same variance. At least the roughness of the moving bed of S 28 1, at most a tenth of the depth: in the swash and at
    // the dune foot S 28 2 becomes S 28 1. Not with a roughness map (B 58 1) and not with phase-averaged waves (S 110)
    const double trip = 20.0*p->B93_2;
    const bool ripples = (p->S28==2 && p->B58!=1 && p->B90>0 && s->pwave==nullptr && trip>0.0);

    SEDSLICELOOP
    {
        k=0;
        tau_eff = 0.0;   // unsupported S 16 options: no shear instead of an uninitialised value

        // S 28 1: roughness of the moving bed. At high Shields numbers the sand moves as a sheet, and the flow feels the
        // thickness of the sheet, not the grains at rest: ks = 5 theta d50 (Wilson 1989), at least S 21 d50. theta is the one
        // of the log law with this ks (fixed point), so that ks = 5 tau/((rho_s - rho) g). Swash, dune foot, breaches:
        // theta of 4 to 15, ks of 5 to 20 mm. Below theta = S 21/5 the bed keeps the grain roughness. The flow (d->ks) and
        // the sediment take the same ks. Not more than a tenth of the water depth
        double ksi = s->ks(i,j);

        if(p->S28==1 || ripples)
        {
        const double h = d->WL(i,j);
        const double u2 = d->U[IJK]*d->U[IJK] + d->V[IJK]*d->V[IJK];
        const double cs = 5.0*density/((p->S22-density)*fabs(p->W22));
        const double ksg = s->ks(i,j);
        const double ksx = MAX(0.1*h, ksg);
        double ksm = ksg;

            for(int qn=0; qn<8; ++qn)
            {
            const double up = uplus(0.5*p->DZN[KP]*h, ksm);
            ksm = MIN(MAX(cs*u2/(up*up), ksg), ksx);
            }

        ksi = ksm;
        s->ks_eff(i,j) = MAX(s->ks_eff(i,j),ksm);
        d->ks(i,j) = ksm;

            if(ripples && p->wet[IJ]==1)
            {
            s->rtm(i,j) = MIN(s->rtm(i,j) + p->dt, trip);
            const double wr = MIN(p->dt/s->rtm(i,j), 1.0);

            s->rum(i,j) += wr*(d->U[IJK] - s->rum(i,j));
            s->rvm(i,j) += wr*(d->V[IJK] - s->rvm(i,j));
            s->ru2(i,j) += wr*(u2 - s->ru2(i,j));

            const double uc2 = s->rum(i,j)*s->rum(i,j) + s->rvm(i,j)*s->rvm(i,j);
            const double uw2 = 2.0*MAX(s->ru2(i,j)-uc2, 0.0);
            const double psi = (uw2 + uc2)*density/((p->S22-density)*fabs(p->W22)*p->S20);
            const double fr = MAX(MIN((182.5 - 0.65*psi)/150.0, 1.0), 20.0/150.0);

            d->ks(i,j) = MAX(MIN(fr*p->B50, ksx), ksm);

            // steepness of the ripples under waves with the same psi (van Rijn 1993): 0.18 below psi = 10, zero at 250. For
            // the pick-up of the suspended load (bedconc_VR)
            s->rst(i,j) = d->ks(i,j)>ksm ? (psi<10.0 ? 0.18 : 2.0e-7*pow(MAX(250.0-psi,0.0),2.5)) : 0.0;
            }
        }

        // S 28 2 with a flow rougher than the grains (bedforms): the velocity profile belongs to the roughness of the
        // flow, the log laws give the total bed shear stress with it (as the bed friction A 519 1) and the sediment
        // takes the skin friction share of it. The log law of the grain roughness through the same velocity gave a
        // part of the skin friction that depended on the height of the first cell centre
        const double ksk = ripples ? ksi : s->ks(i,j);
        const bool part = (p->S28==2 && d->ks(i,j)>ksk);
        const double ksb = part ? d->ks(i,j) : s->ks_eff(i,j);
        const double mus = part ? skin_share(d->WL(i,j),d->ks(i,j),ksk) : 1.0;

        s->ks_bed(i,j) = ksb;
        s->skin(i,j) = mus;

        // direction of the signed output tau_x, tau_y (output only): the horizontal velocity the S 16 option uses,
        // the first-cell velocity unless an option below sets another one
        double dir_x = d->U[IJK];
        double dir_y = p->j_dir==1 ? d->V[IJK] : 0.0;
        
        // speed of the log laws: |u| of the first cell, S 69 1 only its bed-parallel part (the component
        // normal to the bed, n = (-dzb/dx, -dzb/dy, 1)/|.|, does not shear the bed)
        auto speed = [&](double Uc, double Vc, double Wc)
        {
            const double u2 = Uc*Uc + Vc*Vc + Wc*Wc;
            
            if(p->S69!=1)
            return sqrt(u2);
            
            const double sx = (s->bedzh(i+1,j) - s->bedzh(i-1,j))/(p->DXP[IP] + p->DXP[IM1]);
            const double sy = p->j_dir==1 ? (s->bedzh(i,j+1) - s->bedzh(i,j-1))/(p->DYP[JP] + p->DYP[JM1]) : 0.0;
            const double un = (-sx*Uc - sy*Vc + Wc)/sqrt(1.0 + sx*sx + sy*sy);
            
            return sqrt(MAX(0.0, u2 - un*un));
        };

        // S 70 > 0 (S 16 1): the log law takes the velocity at the fixed height S 70 [m] above the bed, the same
        // height in every column and at every time, in place of the first cell centre: linear in ln z between the
        // cell centres around it (as a log profile), at most half the water depth; at or below the first cell
        // centre the first cell; zc in: the height of the first cell centre, out: the height of the sample
        auto refheight = [&](double &Uc, double &Vc, double &Wc, double &zc)
        {
            const double wl = d->WL(i,j);
            const double zref = MIN(p->S70, 0.5*wl);

            if(p->S70<=0.0 || zref<=zc)
            return;

            int kr = 0;
            while(kr+1<p->knoz && p->ZP[kr+1+marge]*wl<=zref)
            ++kr;

            if(kr+1>=p->knoz)
            return;

            const double z0 = p->ZP[kr+marge]*wl, z1 = p->ZP[kr+1+marge]*wl;
            const double f = log(zref/z0)/log(z1/z0);
            const int kc = k;

            k=kr;
            const double u0 = d->U[IJK], v0 = d->V[IJK], w0 = d->W[IJK];
            k=kr+1;
            const double u1 = d->U[IJK], v1 = d->V[IJK], w1 = d->W[IJK];
            k=kc;

            Uc = (1.0-f)*u0 + f*u1;
            Vc = (1.0-f)*v0 + f*v1;
            Wc = (1.0-f)*w0 + f*w1;
            zc = zref;

            // the signed output follows the sample
            dir_x = Uc;
            dir_y = p->j_dir==1 ? Vc : 0.0;
        };

        if(p->S16==1 && p->B22==1)
        {
        U = d->U[IJK];
        V = d->V[IJK];
        W = d->W[IJK];
        
        // S 37 2: phase-lead near-bed velocity (Nielsen 2006, sediment_phase_lead.cpp)
        if(p->S37==2 && p->geo_curv==0)
        {
        U = s->ub(i,j);
        V = s->vb(i,j);
        W = 0.0;
        }
        
        dist = 0.5*p->DZN[KP]*d->WL(i,j);
        
        // S 70: the velocity at the fixed reference height (not with the phase-lead velocity of S 37 2)
        if(!(p->S37==2 && p->geo_curv==0))
        refheight(U,V,W,dist);
        
        uabs = speed(U,V,W);
        
        u_plus = uplus(dist,s->ks_eff(i,j));

        tau_eff=density*(uabs*uabs)/(u_plus*u_plus);
        
        us = sqrt(tau_eff/density);
        
            for(int qn=0; qn<10; ++qn)
            {
            usn = us;
            
            us = uabs/((1.0/kappa) * log(MAX(dist*(us>1.0e-10?us:1.0e-10)/visc,1.0)) + 5.5);
            
            us += 0.5*(usn - us);
            }
        tau_eff = density * us * us;
        }
        
        if((p->S16==1 && p->B22==2) || p->S16==9)
        {
        U = d->U[IJK];
        V = d->V[IJK];
        W = d->W[IJK];
        
        // S 37 2: phase-lead near-bed velocity (Nielsen 2006, sediment_phase_lead.cpp)
        if(p->S37==2 && p->S16==1 && p->geo_curv==0)
        {
        U = s->ub(i,j);
        V = s->vb(i,j);
        W = 0.0;
        }
        
        dist = 0.5*p->DZN[KP]*d->WL(i,j);
        
        // S 70: the velocity at the fixed reference height, S 16 1 only (not with the phase-lead velocity of S 37 2)
        if(p->S16==1 && !(p->S37==2 && p->geo_curv==0))
        refheight(U,V,W,dist);
        
        uabs = speed(U,V,W);
        
        u_plus = uplus(dist,ksb);

        tau_eff = mus*density*(uabs*uabs)/(u_plus*u_plus);
        
        // tau_wave updates the running mean: called once (MAX is a macro)
        if(p->S16==9 && p->S59<1)
        {
        double tau_w = tau_wave(p,U,V,s->ks_eff(i,j),density);
        tau_eff = MAX(tau_eff, tau_w);
        }
        
        // S 59 1: max(tau_log, Soulsby DATA13), S 59 2: Soulsby DATA13
        if(p->S16==9 && p->S59>=1)
        {
        double tau_wc = tau_wave_current(p,U,V,s->ks_eff(i,j),density,dist);
        tau_eff = p->S59==1 ? MAX(tau_eff, tau_wc) : tau_wc;
        }
        }
        
        
        if(p->S16==2)
        {
        U = d->U[IJK];
        V = d->V[IJK];
        W = d->W[IJK];
        
        // S 37 2: phase-lead near-bed velocity (Nielsen 2006) in the log-law part, as for S 16 1; the 0.3 rho k
        // part keeps the k of the bed cell (with A 543 the turbulence of breaking)
        if(p->S37==2 && p->geo_curv==0)
        {
        U = s->ub(i,j);
        V = s->vb(i,j);
        W = 0.0;
        }
        
        dist = 0.5*p->DZN[KP]*d->WL(i,j);
        
        uabs = speed(U,V,W);
        
        u_plus = uplus(dist,ksb);

        tau_eff = mus*MAX(density*(uabs*uabs)/(u_plus*u_plus), density*(d->KIN!=nullptr ? d->KIN[IJK] : 0.0)*0.3);
        }
        
        // S 16 10: log law at the first cell centre, or S 63 cells or the height S 70 [m] above the bed, horizontal
        // velocity, together with the turbulence of the water column (bedshear::column_tau)
        // S 16 11: sqrt(log law * 0.3 rho k) with k of the first cell
        if(p->S16==10 || p->S16==11)
        {
        double tx=0.0, ty=0.0;
        
        const double href = p->S70>0.0 ? p->S70/MAX(p->DZN[KP]*d->WL(i,j),1.0e-20) : p->S63;

        bedshear::column_tau(p,d,i,j,ksb,href,p->S16==11?2:1,density,tx,ty,s->qmean(i,j),s->qlog(i,j));
        
        tau_eff = mus*sqrt(tx*tx + ty*ty);
        dir_x = tx;
        dir_y = ty;
        }
        
        if(p->S16==3)
        {
        double v_t,v_d;

        U = d->U[IJK];
        V = d->V[IJK];
        W = d->W[IJK];
        
        v_d = d->VISC[IJK];
        v_t = d->EV[IJK];
        
        dist = 0.5*p->DZN[KP]*d->WL(i,j);
        
        uabs = speed(U,V,W);
    
        tau_eff = density*(v_d + v_t)*(uabs/dist);
        }
        
        if(p->S16==4)
        tau_eff = density*(d->KIN!=nullptr ? d->KIN[IJK] : 0.0)*0.3;
        
        if(p->S16==6)
        {
        double wh;
        double cellcount=0.0;
        U=V=wh=0.0;
        KLOOP
        {

            U += d->U[IJK]*p->DZN[KP]*d->WL(i,j);
            V += d->V[IJK]*p->DZN[KP]*d->WL(i,j);
            cellcount += 1.0;
            wh+=p->DZN[KP]*d->WL(i,j);
        }
        
        k=0;
        
        U=wh>1.0e-20?U/wh:0.0;
        V=wh>1.0e-20?V/wh:0.0;
        
        u_abs = sqrt(U*U + V*V);

        manning = pow(s->ks(i,j),1.0/6.0)/(8.1*sqrt(9.81));   // Strickler: 1/n = 8.1 sqrt(g)/ks^(1/6) = 25.4/ks^(1/6)
        cf = pow(manning,2.0)/pow(MAX(d->WL(i,j),1.0e-6),1.0/3.0);

        tau_eff = p->W1*9.81*cf*u_abs*u_abs;
        dir_x = U;
        dir_y = p->j_dir==1 ? V : 0.0;

        }
        
        // tau_i for Ti
        U = d->U[IJK];
        V = d->V[IJK];
        W = d->W[IJK];
        
        dist = 0.5*p->DZN[KP]*d->WL(i,j);
        
        uabs = speed(U,V,W);
        
        u_plus = uplus(dist,part ? ksb : ksi);

        tau_i = mus*density*(uabs*uabs)/(u_plus*u_plus);
        
        // A 543 with S 16 2/10/11: the turbulence that breaking puts into k stirs the bed, the pick-up (van Rijn, from
        // tau_i) takes 0.3 rho k of the bed cell as tau_eff does; without A 543 tau_i stays the skin friction of the
        // log law
        if(p->A543>0.0 && (p->S16==2 || p->S16==10 || p->S16==11) && d->KIN!=nullptr)
        tau_i = MAX(tau_i, mus*density*0.3*d->KIN[IJK]);
        
        
        // blend with shallow water
        if(p->S38==1 && d->WL(i,j)<p->S39*p->A544)
        {
            double fac,wh;
            U=V=wh=0.0;
            KLOOP
            {

            U += d->U[IJK]*p->DZN[KP]*d->WL(i,j);
            V += d->V[IJK]*p->DZN[KP]*d->WL(i,j);
            wh+=p->DZN[KP]*d->WL(i,j);
            }
        
            k=0;
            
            U=wh>1.0e-20?U/wh:0.0;
            V=wh>1.0e-20?V/wh:0.0;

            
            u_abs = sqrt(U*U + V*V);

            manning = pow(s->ks(i,j),1.0/6.0)/(8.1*sqrt(9.81));   // Strickler: 1/n = 8.1 sqrt(g)/ks^(1/6) = 25.4/ks^(1/6)
            cf = pow(manning,2.0)/pow(MAX(d->WL(i,j),1.0e-6),1.0/3.0);

            tau_s = p->W1*9.81*cf*u_abs*u_abs; 
            
            if(d->WL(i,j) < p->S39*p->A544 && d->WL(i,j) >= 0.5*p->S39*p->A544)
            fac = (d->WL(i,j) - 0.5*p->S39*p->A544)/(0.5*p->S39*p->A544);
            
            if(d->WL(i,j) < 0.5*p->S39*p->A544)
            fac = 0.0;
            
            tau_eff = fac*tau_eff + (1.0-fac)*tau_s;
            
            tau_i   = fac*tau_i   + (1.0-fac)*tau_s;

        }
        
        
        // S 37 1: inertia of the grains. The pressure gradient and the added mass of an accelerating flow push a
        // grain with rho cm (pi/6) d^3 du/dt, over its area share d^2/cn a stress rho cm cv cn d50 du/dt in the
        // direction of the acceleration (bed_acceleration: signed, both components). It is added to the shear stress
        // as a vector, |tau e_u + tau_acc|: more stress while the flow accelerates, less while it decelerates
        if(p->S37==1)
        {
            const double cm = 1.5;
            const double cv = PI/6.0;
            const double cn = 1.0/(cm*cm);
            const double ca = p->W1 * cm*cv*cn * p->S20;
            
            const double ub = d->U[IJK];
            const double vb = p->j_dir==1 ? d->V[IJK] : 0.0;
            const double um = sqrt(ub*ub + vb*vb);
            const double ex = um>1.0e-10 ? ub/um : 0.0;
            const double ey = um>1.0e-10 ? vb/um : 0.0;
            
            const double ax = ca*ua_dt(i,j);
            const double ay = ca*va_dt(i,j);
            
            tau_eff = sqrt((tau_eff*ex + ax)*(tau_eff*ex + ax) + (tau_eff*ey + ay)*(tau_eff*ey + ay));
            tau_i   = sqrt((tau_i*ex + ax)*(tau_i*ex + ax) + (tau_i*ey + ay)*(tau_i*ey + ay));
        }


        // S 136: stirring of the bed by the breaking turbulence (A 550), as XBeach (Reniers et al. 2004):
        //   u_eff^2 = u_b^2 + 1.45 k_b,   k_b = S 136 (D_b/rho)^(2/3)
        // D_b/rho = sum over the layers of vb (du/dx^2 + dv/dy^2) dz is the dissipation of the breaking viscosity in the
        // column (its horizontal part, along the layers), (D_b/rho)^(2/3) the turbulent kinetic energy it supports
        // at the surface, S 136 the share that reaches the bed (1/(exp(h/H) - 1), about 0.4 in a saturated surf zone).
        // The turbulence adds 1.45 k_b / u+^2 to the bed shear stress (the friction coefficient of the bed cell).
        if(p->S136>0.0 && p->A550>0)
        {
        const double h = MAX(d->WL(i,j),0.0);
        double db = 0.0;
        
        const int kb=k;
        KLOOP
        if(p->DF[IJK]>0)
        {
        const double vb = nhflow_vb_layer(p,d,i,j,k);
        
            if(vb>0.0)
            {
            const double dudx = (d->U[Ip1JK]-d->U[Im1JK])/(p->DXP[IP]+p->DXP[IM1]);
            const double dvdy = p->j_dir==1 ? (d->V[IJp1K]-d->V[IJm1K])/(p->DYP[JP]+p->DYP[JM1]) : 0.0;
            
            db += vb*(dudx*dudx + dvdy*dvdy)*p->DZN[KP]*h;
            }
        }
        k=kb;
        
            if(db>0.0)
            {
            const double kbed = p->S136*pow(db,2.0/3.0);
            const double up = uplus(0.5*p->DZN[KP]*h, s->ks_eff(i,j));
            const double dtau = density*1.45*kbed/(up*up);
            
            tau_eff += dtau;
            tau_i += dtau;
            }
        }
        
        // S 137: impact of the plunging jet (nhflow_breaking::plunge): k_p at the surface, exp(-h/(S 139 H_b)) at the bed,
        // u_eff^2 = u_b^2 + 1.45 k_b as S 136
        if(p->S137>0.0 && d->plk(i,j)>0.0 && d->plh(i,j)>0.0)
        {
        const double h = MAX(d->WL(i,j),0.0);
        const double kbed = d->plk(i,j)*exp(-h/(MAX(p->S139,1.0e-6)*d->plh(i,j)));
        const double up = uplus(0.5*p->DZN[KP]*h, s->ks_eff(i,j));
        const double dtau = density*1.45*kbed/(up*up);
        
        tau_eff += dtau;
        tau_i += dtau;
        }
        
        // S 133: upper limit of the Shields number (swash and wetting fronts: the friction coefficient of a thin
        // layer is of order 0.1 and the velocities of the front are the least reliable ones)
        if(p->S133>0.0)
        {
        const double tau_max = p->S133*(p->S22-density)*fabs(p->W22)*p->S20;
        
        tau_eff = MIN(tau_eff, tau_max);
        tau_i = MIN(tau_i, tau_max);
        }

    s->tau_eff(i,j) = tau_eff;
    s->tau_i(i,j) = tau_i;

    // signed components of tau_eff for the output (P 125 Bedshear-X/Y): not used by the flow or the sediment
    {
    const double dm = sqrt(dir_x*dir_x + dir_y*dir_y);
    s->tau_x(i,j) = dm>1.0e-12 ? tau_eff*dir_x/dm : 0.0;
    s->tau_y(i,j) = dm>1.0e-12 ? tau_eff*dir_y/dm : 0.0;
    }

    s->shearvel_eff(i,j) = sqrt(tau_eff/density);
    s->shields_eff(i,j) = tau_eff/((p->S22-density)*fabs(p->W22)*p->S20);
    }

    if(p->S28==1 || ripples)
    pgc->gcsl_start4(p,d->ks,50);
}

void bedshear::taucritbed(lexer *p, fdm_nhf* d, ghostcell *pgc, sediment_fdm *s)
{
    double density = p->W1;
    
    SEDSLICELOOP
    {
    tauc = s->reduce(i,j) * (p->S30*fabs(p->W22)*(p->S22-density))*p->S20;
  
    s->tau_crit(i,j) = tauc;
    s->shearvel_crit(i,j) = sqrt(tauc/density);
    s->shields_crit(i,j) = p->S30*s->reduce(i,j);
    }
    
    SEDSLICELOOP
    s->MOB(i,j) = s->shields_eff(i,j)/(fabs(s->shields_crit(i,j))>1.0e-10?s->shields_crit(i,j):1.0e10);
}
/*--------------------------------------------------------------------
S 37 1: acceleration of the bottom-layer velocity between two calls of the bed shear stress (the sediment steps;
both stages of the RK2 sediment S 10 12 see the acceleration of the last flow step), for every momentum solver.
Limited to 0.3 g and zero in dry columns, as the phase-lead velocity S 37 2: wetting and drying make the velocity jump.
--------------------------------------------------------------------*/
void bedshear::bed_acceleration(lexer *p, fdm_nhf *d)
{
    const double dta = p->simtime - ta_old;
    
    // the same time level (second RK stage): the acceleration is kept
    if(dta<=1.0e-12)
    return;
    
    const double amax = 0.3*fabs(p->W22);
    
    k=0;
    SLICELOOP4
    {
    const double ub = d->U[IJK];
    const double vb = p->j_dir==1 ? d->V[IJK] : 0.0;
    
    double ax = 0.0, ay = 0.0;
    
        if(ta_count>0 && p->wet[IJ]==1)
        {
        ax = (ub - ua_old(i,j))/dta;
        ay = (vb - va_old(i,j))/dta;
        
        const double am = sqrt(ax*ax + ay*ay);
        
            if(am>amax)
            {
            ax *= amax/am;
            ay *= amax/am;
            }
        }
    
    ua_dt(i,j) = ax;
    va_dt(i,j) = ay;
    ua_old(i,j) = ub;
    va_old(i,j) = vb;
    }
    
    ta_old = p->simtime;
    ++ta_count;
}

/*--------------------------------------------------------------------
bed shear stress of a bed column on the NHFLOW sigma grid (S 16 10, 11), log law as bedshear::column_tau of CFD:
the first cell centre is half a cell above the bed; href > 0 takes the velocity href cells (of the first cell)
above the bed, at most half the water depth, linear between the cell centres (below the second cell centre
the first cell, as in CFD); horizontal velocity; S 16 11: k of the first cell

S 16 10: mean velocity and turbulence move the grains together, in the form (u + alpha sqrt(k))^2 of the stability
of stones behind structures (Jongeling et al. 2003, Hofland 2005):
    tau = rho ((u*_log + a u*_k)/(1 + a))^2,    u*_k^2 = 0.3 max[k(z) (1 - z/h)]/(1 - zk)^2,   z/h >= zk = 0.15
k (1 - z/h): share of the eddies at the height z that reaches the bed (mixing length of Bakhmetev). The large eddies of a
shear layer that does not touch the bed (behind contractions, steps, piers) count, the k of the bed cell, which is the
log law again, does not. Uniform flow: k = u*^2/0.3 (1 - z/h), u*_k = u*_log, the log law. Where the flow accelerates the
turbulence lags behind and the stress is lower than the log law. Turbulence has no direction: where it is stronger than
the mean flow, the net bed load is the share qm = tau_log/tau_k (bedload_stochastic); ql = tau_log/tau.
a = 1: alpha = 6 of Hofland (2005) on the mean velocity at a height of 0.2 h. In horizontal shear layers the large eddies
have to be resolved (A 561 2, A 562): u is then the instantaneous velocity and k the turbulence of the bed.
Without a turbulence model or with less than three layers: the log law
thin water: z_r at least e k_s/30 (u+ >= 1/kappa, as uplus and the NHFLOW wall drag), no singular shear
stress when the depth approaches zero; the CFD column has z_r >= half a cell
--------------------------------------------------------------------*/
bool bedshear::column_tau(lexer *p, fdm_nhf *d, int i, int j, double ks, double href, int kmode,
                          double rho, double &tx, double &ty, double &qm, double &ql)
{
    double wl = d->WL(i,j);
    int k=0;
    
    tx = ty = 0.0;
    qm = ql = 1.0;
    ks = MAX(ks, 1.0e-6);
    
    if(wl<=1.0e-20)
    return false;
    
    double ur = d->U[IJK];
    double vr = p->j_dir==1 ? d->V[IJK] : 0.0;
    double zr = p->ZP[KP]*wl;
    double kin = d->KIN!=nullptr ? d->KIN[IJK] : 0.0;   // (k = 0 without a turbulence model)
    
    if(href>0.0)
    {
        double zref = href*p->DZN[KP]*wl;
        
        zref = MIN(zref, 0.5*wl);
        zref = MAX(zref, zr);
        
        int kr = 0;
        while(kr+1<p->knoz && p->ZP[kr+1+marge]*wl<=zref)
        ++kr;
        
        if(kr>0 && kr+1<p->knoz)
        {
            double z0 = p->ZP[kr+marge]*wl, z1 = p->ZP[kr+1+marge]*wl;
            double f = (zref - z0)/(z1 - z0);
            
            k=kr;
            double u0 = d->U[IJK], v0 = p->j_dir==1 ? d->V[IJK] : 0.0;
            k=kr+1;
            double u1 = d->U[IJK], v1 = p->j_dir==1 ? d->V[IJK] : 0.0;
            
            ur = (1.0-f)*u0 + f*u1;
            vr = (1.0-f)*v0 + f*v1;
            zr = zref;
        }
        else if(kr>0)
        {
            k=kr;
            ur = d->U[IJK];
            vr = p->j_dir==1 ? d->V[IJK] : 0.0;
            zr = p->ZP[KP]*wl;
        }
    }
    
    zr = MAX(zr, 2.718281828459045*ks/30.0);
    
    double um = sqrt(ur*ur + vr*vr);
    double tau = tau_logk(um, zr, ks, kin, kmode==1?0:kmode, rho);

    if(kmode==1 && d->KIN!=nullptr && p->knoz>2)
    {
    const double a = 1.0, zk = 0.15;
    const double taul = tau;
    double kc = 0.0;

    for(k=0;k<p->knoz;++k)
    if(p->DF[IJK]>0 && p->ZP[KP]>=zk-1.0e-10)
    kc = MAX(kc, d->KIN[IJK]*(1.0 - p->ZP[KP]));

    k=0;

    const double tauk = 0.3*rho*kc/((1.0-zk)*(1.0-zk));
    const double st = (sqrt(taul) + a*sqrt(tauk))/(1.0 + a);

    tau = st*st;
    qm = tauk>taul ? taul/tauk : 1.0;
    ql = tau>taul ? taul/tau : 1.0;
    }
    
    tx = um>1.0e-12 ? tau*ur/um : 0.0;
    ty = um>1.0e-12 ? tau*vr/um : 0.0;
    
    return true;
}
