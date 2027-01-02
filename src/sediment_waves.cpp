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
Architect: Hans Bihs
--------------------------------------------------------------------*/

#include"sediment_waves.h"
#include"sediment_fdm.h"
#include"seastate_sflow.h"
#include"seastate_nhflow.h"
#include"seastate_dispersion.h"
#include"lexer.h"
#include"fdm2D.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include<cmath>
#include<vector>

sediment_waves::sediment_waves(lexer *p) : Hs(p),Tm10(p),Tp(p),Urms(p),Tbot(p),ex(p),ey(p),Dr(p),
                                           Tw(p),Dbr(p),kb(p),Ure(p),Uw(p),Sk(p),As(p),ua(p),
                                           tauc(p),tauw(p),taum(p),taumax(p),fw(p),dtc(p),stamp(-1)
{
    SLICEBASELOOP
    {
    Hs(i,j)=Tm10(i,j)=Tp(i,j)=Urms(i,j)=Tbot(i,j)=ex(i,j)=ey(i,j)=0.0;
    Dr(i,j)=-1.0;
    Tw(i,j)=Dbr(i,j)=kb(i,j)=Ure(i,j)=Uw(i,j)=Sk(i,j)=As(i,j)=ua(i,j)=0.0;
    tauc(i,j)=tauw(i,j)=taum(i,j)=taumax(i,j)=fw(i,j)=0.0;
    dtc(i,j)=0.0;
    }
}

void sediment_waves::start(lexer *p, seastate_coupling *w, ghostcell *pgc, sediment_fdm *s)
{
    if(p->S110==1)
    seastate(p,w);
    
    if(p->S110==2)
    prescribed(p,s);
    
    derived(p,pgc,s);
}

void sediment_waves::seastate(lexer *p, seastate_coupling *w)
{
    // the spectra change only with a wave step
    if(w==nullptr || w->wave_steps()==stamp)
    return;
    
    w->bed_waves(p,Hs,Tm10,Tp,Urms,Tbot,ex,ey,Dr);
    stamp = w->wave_steps();
}

void sediment_waves::prescribed(lexer *p, sediment_fdm *s)
{
    const double pi = 3.14159265358979323846;
    const double sig = (p->S112>0.0) ? 2.0*pi/p->S112 : 0.0;
    const double cx = cos(p->S113*pi/180.0), cy = sin(p->S113*pi/180.0);
    
    SLICELOOP4
    {
    const double h = s->waterlevel(i,j);
    
    Hs(i,j)=Tm10(i,j)=Tp(i,j)=Urms(i,j)=Tbot(i,j)=0.0;
    ex(i,j) = cx;
    ey(i,j) = cy;
    Dr(i,j) = -1.0;
    
        if(h<p->S128 || !(sig>0.0) || !(p->S111>0.0))
        continue;
    
    const double H  = MIN(p->S111, p->S114*h);
    const double kh = seastate_wavenumber(sig,h)*h;
    
    Hs(i,j)   = H;
    Tp(i,j)   = p->S112;
    Tm10(i,j) = 0.9*p->S112;
    Tbot(i,j) = p->S112;
    Urms(i,j) = (kh<25.0) ? sig*H/(4.0*sinh(kh)) : 0.0;
    }
}

void sediment_waves::derived(lexer *p, ghostcell *pgc, sediment_fdm *s)
{
    const double pi = 3.14159265358979323846;
    const double g = fabs(p->W22);
    double B,psi;
    
    SLICELOOP4
    {
    const double h = s->waterlevel(i,j);
    const double Hrms = Hs(i,j)/sqrt(2.0);
    
    Tw(i,j)=Dbr(i,j)=kb(i,j)=Ure(i,j)=Uw(i,j)=Sk(i,j)=As(i,j)=ua(i,j)=0.0;
    
        if(h<p->S128 || !(Hs(i,j)>0.0))
        continue;
    
    Tw(i,j) = (p->S110==1 && Tbot(i,j)>0.0) ? Tbot(i,j) : Tp(i,j);
    
        // breaking dissipation per area and density: roller (SEASTATE surfbeat) or Baldock et al. (1998)
        if(Dr(i,j)>=0.0)
        Dbr(i,j) = Dr(i,j);
        
        if(Dr(i,j)<0.0 && Tp(i,j)>0.0 && Hrms>0.0)
        {
        const double Hb = 0.73*h;
        Dbr(i,j) = 0.25*g/Tp(i,j)*exp(-(Hb/Hrms)*(Hb/Hrms))*(Hb*Hb + Hrms*Hrms);
        }
    
        // skewness and asymmetry (Ruessink et al. 2012)
        if(p->S116==1)
        {
        const double T = (Tm10(i,j)>0.0) ? Tm10(i,j) : Tp(i,j);
        
            if(T>0.0)
            {
            const double kh = seastate_wavenumber(2.0*pi/T,h)*h;
            const double Ur = 0.375*Hs(i,j)*(kh/h)/MAX(kh*kh*kh,1.0e-12);
            
            ruessink(Ur,B,psi);
            
            Sk(i,j) = B*cos(psi);
            As(i,j) = B*sin(psi);
            }
        }
    
        // stirring by breaking (S 118 1): turbulence at the bed
        if(p->S118==1 && Hrms>0.0 && Dbr(i,j)>0.0)
        {
        // mixing length: the thickness of the roller, the root of its area A = 2 R T/c with the dissipation 2 g beta R/c
        // of the roller energy R (Van Thiel de Vries 2009); without a roller the wave height
        double L = Hrms;

            if(Dr(i,j)>=0.0 && p->A749>0.0)
            L = sqrt(Dbr(i,j)*((Tm10(i,j)>0.0) ? Tm10(i,j) : Tp(i,j))/(g*p->A749));

        const double x = MIN(h/MAX(MIN(L,h),1.0e-6),50.0);
        kb(i,j) = pow(Dbr(i,j),2.0/3.0)/(exp(x) - 1.0);
        }

    // the formulas over the wave cycle and the bed shear stress take the turbulence as its mean over the wave;
    // the stirring of Soulsby-van Rijn (S 11 6) the turbulence under the front of the bore, where it reaches the
    // bed: k_b T/T_bore, T_bore the time in which the front passes (Roelvink et al. 2009, Van Thiel de Vries 2009)
    Uw(i,j)  = sqrt(2.0*(Urms(i,j)*Urms(i,j) + 1.45*kb(i,j)));

        if(kb(i,j)>0.0)
        kb(i,j) /= bore_duration(sqrt(Sk(i,j)*Sk(i,j) + As(i,j)*As(i,j)));

    Ure(i,j) = sqrt(Urms(i,j)*Urms(i,j) + 1.45*kb(i,j));

    ua(i,j) = p->S117*(Sk(i,j) - As(i,j))*Urms(i,j);
    }
    
    // 1D (one cell in y): the component of the wave direction along x
    if(p->j_dir==0)
    SLICELOOP4
    ey(i,j) = 0.0;
    
    pgc->gcsl_start4(p,Ure,1);
    pgc->gcsl_start4(p,Uw,1);
    pgc->gcsl_start4(p,ua,1);
    pgc->gcsl_start4(p,ex,1);
    pgc->gcsl_start4(p,ey,1);
}

void sediment_waves::ruessink(double Ur, double &B, double &psi)
{
    const double pi = 3.14159265358979323846;
    
    Ur = MAX(Ur,1.0e-12);
    
    B   = 0.857/(1.0 + exp((-0.471 - log10(Ur))/0.297));
    psi = (-90.0 + 90.0*tanh(0.815/pow(Ur,0.672)))*pi/180.0;
}

// Duration of the bore front as a share of the wave period: height of the wave over its steepest rise,
// T_bore/T = (u_max - u_min)/(T max(du/dt)), for the wave shape of Abreu et al. (2010) with the nonlinearity r of
// Ruessink et al. (2012): 1/pi for a sine, down to 0.14 in the inner surf zone. Not longer than a quarter of the period
double sediment_waves::bore_duration(double B)
{
    const double pi = 3.14159265358979323846;
    const double b = sqrt(2.0)*B/sqrt(9.0 + 2.0*B*B);
    const double r = 2.0*b/(1.0 + b*b);

    // u = f sin(wt)/(1 - r cos(wt)) for the sawtooth: range 2, steepest rise f/(1 - r) at wt = 0
    return MIN(sqrt((1.0 - r)/(1.0 + r))/pi,0.25);
}

void sediment_waves::abreu(double B, double psi, int nph, double *u)
{
    const double pi = 3.14159265358979323846;
    const double b = sqrt(2.0)*B/sqrt(9.0 + 2.0*B*B);
    const double r = 2.0*b/(1.0 + b*b);
    const double phi = -psi - 0.5*pi;
    const double f = sqrt(1.0 - r*r);
    double mean=0.0, var=0.0;
    
    for(int n=0; n<nph; ++n)
    {
    const double wt = 2.0*pi*double(n)/double(nph);
    u[n] = f*(sin(wt) + r*sin(phi)/(1.0 + f))/(1.0 - r*cos(wt + phi));
    mean += u[n];
    }
    
    mean /= double(nph);
    
    for(int n=0; n<nph; ++n)
    {
    u[n] -= mean;
    var += u[n]*u[n];
    }
    
    var /= double(nph);
    
    const double sc = (var>0.0) ? 1.0/sqrt(var) : 0.0;
    
    for(int n=0; n<nph; ++n)
    u[n] *= sc;
}

void sediment_waves::cycle(lexer *p, int ii, int jj, int nph, double *uw)
{
    const double pi = 3.14159265358979323846;
    const double U = Uw(ii,jj)/sqrt(2.0);
    const double B = sqrt(Sk(ii,jj)*Sk(ii,jj) + As(ii,jj)*As(ii,jj));
    
    if(p->S116==1 && B>1.0e-6)
    {
    abreu(B,atan2(As(ii,jj),Sk(ii,jj)),nph,uw);
    
        for(int n=0; n<nph; ++n)
        uw[n] *= U;
    
    return;
    }
    
    for(int n=0; n<nph; ++n)
    uw[n] = sqrt(2.0)*U*sin(2.0*pi*double(n)/double(nph));
}

void sediment_waves::bedshear(lexer *p, ghostcell *pgc, sediment_fdm *s)
{
    const double pi = 3.14159265358979323846;
    const double rho = p->W1;
    double u,v,uabs,cphi,sphi,A,z0;
    
    SEDSLICELOOP
    {
    u = 0.5*(s->P(i,j)+s->P(i-1,j));
    v = 0.5*(s->Q(i,j)+s->Q(i,j-1));
    uabs = sqrt(u*u + v*v);
    
    tauc(i,j) = MAX(s->tau_eff(i,j) + dtc(i,j),0.0);
    tauw(i,j) = fw(i,j) = 0.0;
    taum(i,j) = taumax(i,j) = tauc(i,j);
    
        if(Uw(i,j)>0.0 && Tw(i,j)>0.0)
        {
        A  = Uw(i,j)*Tw(i,j)/(2.0*pi);
        z0 = MAX(s->ks_eff(i,j),1.0e-6)/30.0;
        
        fw(i,j) = MIN(1.39*pow(MAX(A/z0,1.0e-6),-0.52),0.3);
        tauw(i,j) = 0.5*rho*fw(i,j)*Uw(i,j)*Uw(i,j);
        
            if(tauc(i,j)+tauw(i,j)>0.0)
            taum(i,j) = tauc(i,j)*(1.0 + 1.2*pow(tauw(i,j)/(tauc(i,j)+tauw(i,j)),3.2));
        
        cphi = (uabs>1.0e-10) ? (u*ex(i,j) + v*ey(i,j))/uabs : 0.0;
        sphi = sqrt(MAX(1.0 - cphi*cphi,0.0));
        
        taumax(i,j) = sqrt(pow(taum(i,j) + tauw(i,j)*fabs(cphi),2.0) + pow(tauw(i,j)*sphi,2.0));
        }
    
    const double tau = bedstress(p,i,j);
    
    s->tau_eff(i,j) = tau;
    s->tau_i(i,j) = tau;
    s->shearvel_eff(i,j) = sqrt(tau/rho);
    s->shields_eff(i,j) = tau/((p->S22-rho)*fabs(p->W22)*p->S20);
    }
    
    pgc->gcsl_start4(p,s->tau_eff,1);
}

double sediment_waves::bedstress(lexer *p, int ii, int jj)
{
    return (p->S115==2 || p->S11>=6) ? taumax(ii,jj) : taum(ii,jj);
}

double sediment_waves::stirring(lexer *p, sediment_fdm *s, int ii, int jj)
{
    const double tau = bedstress(p,ii,jj);
    const double f = tau>1.0e-12 ? s->tau_i(ii,jj)/tau : 1.0;

    // bedforms (S 28 2): the efficient wave stress as in Delft3D (van Rijn 1993; Lesser et al. 2004),
    //     mu_w tau_w,  tau_w = 1/4 rho fw Uw^2,  mu_w = max(0.063, (1.5 - Hs/h)^2/8),
    // fw with the total roughness ks_bed. Over ripples it is close to the maximum skin friction tau_max (22 flume tests of
    // van Rijn et al. 1993), in the surf zone a fraction of it: tau_max put several times the sand into the water
    if(s->skin(ii,jj)<1.0 && Uw(ii,jj)>0.0 && Tw(ii,jj)>0.0)
    {
    const double h  = MAX(s->waterlevel(ii,jj),1.0e-6);
    const double A  = Uw(ii,jj)*Tw(ii,jj)/(2.0*3.14159265358979323846);
    const double z0 = MAX(s->ks_bed(ii,jj),1.0e-6)/30.0;
    const double fb = MIN(1.39*pow(MAX(A/z0,1.0e-6),-0.52),0.3);
    const double hr = MAX(1.5 - Hs(ii,jj)/h,0.0);
    const double mu = MAX(0.125*hr*hr,0.063);

    return f*(taum(ii,jj) + 0.25*p->W1*mu*fb*Uw(ii,jj)*Uw(ii,jj));
    }

    return f*taumax(ii,jj);
}

void sediment_waves::eulerian(lexer *p, fdm2D *b, ghostcell *pgc, sediment_fdm *s)
{
    if(p->S110!=1 || p->A751!=1 || p->S119!=0 || b->wave==nullptr)
    return;
    
    const double r = b->wave->stokes_ramp(p);

    // The return flow carries the Stokes transport of the waves back: transport/depth. In the last centimetres of water
    // at the shoreline, where the waves are higher than the water is deep, this velocity had no bound and stirred up
    // more sand the finer the grid was (dune erosion Delta Flume T01: 7.3, 9.6, 10.5 m3/m with 1, 0.5, 0.25 m cells).
    // The waves and the return flow take at least the wave height H_rms as depth, hm: the transport goes with 1/c, c the
    // wave speed sqrt(g h), so it is less by sqrt(h/hm), and it spreads over hm (XBeach: a fixed 0.2 m in both)
    seastate(p,b->wave);
    pgc->gcsl_start4(p,Hs,1);

    auto depth = [](double h, double H1, double H2)
    {
    const double hm = MAX(h,MAX(H1,H2)/sqrt(2.0));
    return hm*sqrt(hm/h);
    };
    
    SLICELOOP1
    if(b->wave->wave_active(i,j)==1 && b->wave->wave_active(i+1,j)==1 && b->hx(i,j)>=p->S128)
    s->P(i,j) -= r*0.5*(b->wave->stokes_x()(i,j) + b->wave->stokes_x()(i+1,j))/depth(b->hx(i,j),Hs(i,j),Hs(i+1,j));
    
    if(p->j_dir==1)
    SLICELOOP2
    if(b->wave->wave_active(i,j)==1 && b->wave->wave_active(i,j+1)==1 && b->hy(i,j)>=p->S128)
    s->Q(i,j) -= r*0.5*(b->wave->stokes_y()(i,j) + b->wave->stokes_y()(i,j+1))/depth(b->hy(i,j),Hs(i,j),Hs(i,j+1));
    
    pgc->gcsl_start1(p,s->P,10);
	pgc->gcsl_start2(p,s->Q,11);
}

void sediment_waves::eulerian_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, sediment_fdm *s)
{
    SLICEBASELOOP
    dtc(i,j) = 0.0;
    
    if(p->S110!=1 || p->A751!=1 || p->S119!=0 || d->wave==nullptr)
    return;
    
    seastate_coupling *w = d->wave;
    const double r = w->stokes_ramp(p);
    const double kappa = 0.4;
    
    // the faces of the bottom layer: minus the Stokes drift of the column
    SLICELOOP1
    {
    const double hx = 0.5*(s->waterlevel(i,j) + s->waterlevel(i+1,j));
    
    if(w->wave_active(i,j)==1 && w->wave_active(i+1,j)==1 && hx>=p->S128)
    s->P(i,j) -= r*0.5*(w->stokes_x()(i,j) + w->stokes_x()(i+1,j))/hx;
    }
    
    if(p->j_dir==1)
    SLICELOOP2
    {
    const double hy = 0.5*(s->waterlevel(i,j) + s->waterlevel(i,j+1));
    
    if(w->wave_active(i,j)==1 && w->wave_active(i,j+1)==1 && hy>=p->S128)
    s->Q(i,j) -= r*0.5*(w->stokes_y()(i,j) + w->stokes_y()(i,j+1))/hy;
    }
    
    pgc->gcsl_start1(p,s->P,10);
	pgc->gcsl_start2(p,s->Q,11);
    
    // tau_c of S 16 comes from the (Lagrangian) velocity of the bottom cell: the change of the rough log law
    // for the Eulerian velocity of the cell
    k=0;
    SEDSLICELOOP
    {
    const double h = s->waterlevel(i,j);
    
        if(w->wave_active(i,j)==1 && h>=p->S128)
        {
        const double uL = d->U[IJK], vL = d->V[IJK]*p->y_dir;
        const double uE = uL - r*w->stokes_x()(i,j)/h;
        const double vE = vL - r*w->stokes_y()(i,j)/h*p->y_dir;
        const double zb = 0.5*p->DZN[KP]*h;
        // (S 28 2: the total roughness and the skin friction share, as tau_eff)
        const double ks = MAX(s->skin(i,j)<1.0 ? s->ks_bed(i,j) : s->ks_eff(i,j),1.0e-6);
        const double cf = s->skin(i,j)*pow(kappa/MAX(log(30.0*zb/ks),1.0),2.0);
        
        dtc(i,j) = p->W1*cf*((uE*uE + vE*vE) - (uL*uL + vL*vL));
        }
    }
}

void sediment_waves::depth_mean_nhflow(lexer *p, ghostcell *pgc, sediment_fdm *s)
{
    // u(z) = u*/kappa ln(z/z0): mean over z0..h divided by the value at z_b. The profile of the flow has the total
    // roughness of the bed: ks_bed with the skin friction partition (S 28 2), else ks_eff. With the grain roughness
    // of S 28 2 the current was too small (flume of van Rijn et al. 1993: 0.28 instead of 0.45 m/s)
    pgc->gcsl_start4(p,s->ks_bed,1);
    pgc->gcsl_start4(p,s->skin,1);

    auto kst = [&](int a, int b) { return s->skin(a,b)<1.0 ? s->ks_bed(a,b) : s->ks_eff(a,b); };
    int i,j,k=0;
    
    auto fac = [&](double h, double ks)
    {
    const double z0 = MAX(ks,1.0e-6)/30.0;
    const double zb = 0.5*p->DZN[KP]*h;
    const double lh = log(MAX(h/z0,2.718281828459045));
    
    return (lh - 1.0 + z0/h)/MAX(log(zb/z0),1.0);
    };
    
    SLICELOOP1
    {
    const double hx = 0.5*(s->waterlevel(i,j) + s->waterlevel(i+1,j));
    
    if(hx>=p->S128)
    s->P(i,j) *= fac(hx,0.5*(kst(i,j) + kst(i+1,j)));
    }
    
    SLICELOOP2
    {
    const double hy = 0.5*(s->waterlevel(i,j) + s->waterlevel(i,j+1));
    
    if(hy>=p->S128)
    s->Q(i,j) *= fac(hy,0.5*(kst(i,j) + kst(i,j+1)));
    }
    
    pgc->gcsl_start1(p,s->P,10);
	pgc->gcsl_start2(p,s->Q,11);
}
