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

#include"wave_lib_irregular_2nd_a.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"

wave_lib_irregular_2nd_a::wave_lib_irregular_2nd_a(lexer *p, ghostcell *pgc) : wave_lib_parameters(p,pgc) 
{ 
    if(p->B85!=4 && p->B85!=5 && p->B85!=6 && p->B92!=52)
	{
        irregular_parameters(p);
        parameters(p,pgc);
        
        if(p->B92==32)
        {
        amplitudes_irregular(p);
        phases_irregular(p);
        pgc->bcast_double(ei,p->wN,0);
        }
        
        if(p->B92==42)
        {
        amplitudes_focused(p);
        phases_focused(p);
        }
	}
	
    if(p->B92==52)
    {
    recon_read(p,pgc);
    recon_parameters(p,pgc);
    parameters(p,pgc);
    }
    
	if(p->B85==4 || p->B85==5 || p->B85==6)
	{
	wavepackets_parameters(p);
	parameters(p,pgc);
	}
    
    print_components(p);
    
    if(p->mpirank==0)
    {
    cout<<"Wave_Lib: 2nd-order irregular waves A"<<endl;
    
    cout<<"Hs: "<<p->wHs<<" Tp: "<<p->wTp<<" wp: "<<p->wwp<<" cp: "<<p->wC<<endl;
    if(p->B92>40 && p->B92<50)
    cout<<"Focused Wave   xF: "<< p->B81_1 << " yF: " << p->B81_3 <<" tF: "<<p->B81_2<<endl;
    }
    
    
    // evaluation without the lexer (iowave redesign, step 2): number of components and
    // directions of this wave, as constructed
    Nw = p->wN;
    
    // direction of the components in the tank: their own (B 130, 2D spectra, reconstructed waves) turned by B 105.
    // The positions come in the frame of B 105 (xgen, ygen): the phases take cosbeta, sinbeta, the velocities these
    const double sg = sin((p->B105_1)*(PI/180.0));
    const double cg = cos((p->B105_1)*(PI/180.0));
    cosd.resize(Nw);
    sind.resize(Nw);

    for(int n=0; n<Nw; ++n)
    {
    cosd[n] = cosbeta[n]*cg - sinbeta[n]*sg;
    sind[n] = sinbeta[n]*cg + cosbeta[n]*sg;
    }
    
    B537v = p->B537;
    
    // waves on a background (B 530): not the wave packets (B 85 4, 5, 6)
    bg_ok = p->B92==52 || (p->B85!=4 && p->B85!=5 && p->B85!=6);
    bg_h = wdt;
    bg_Ai0.assign(Ai,Ai+Nw);
    bg_si.assign(wi,wi+Nw);
    bg_af.assign(Nw,1.0);
    
    // focused waves: the phase is k (x-xF) - omega (t-tF), ei follows k
    if(bg_ok && p->B92==42)
    for(int n=0; n<Nw; ++n)
    {
    foc_x.push_back(p->B130>0 ? cosbeta[n]*p->B81_1 + sinbeta[n]*p->B81_3 : p->B81_1);
    foc_e.push_back(ei[n] - ki[n]*foc_x[n]);
    }
}

wave_lib_irregular_2nd_a::~wave_lib_irregular_2nd_a()
{
}

void wave_lib_irregular_2nd_a::parameters(lexer *p, ghostcell *pgc)
{
}

void wave_lib_irregular_2nd_a::wave_prestep(lexer *p, ghostcell *pgc)
{
}

// ---------------------------------------------------------------------
// second-order theory (wave_lib_irregular_2nd_cache.h), built at the first
// evaluation, when amplitudes and phases are set
// ---------------------------------------------------------------------

void wave_lib_irregular_2nd_a::terms()
{
    if(tt.on)
    return;
    
    // the terms depend on the angles between the components only, their velocities are along these directions: tank
    tt.build(Nw,Ai,bg_si.data(),ki,cosd.data(),sind.data(),bg_h,9.81);
    
    // mean set-down and return current (B 537 1): zero mean mass flux, -U h = sum g a^2 k / (2 omega)
    // along the direction of each component: urx, ury in the tank (velocities), wrx, wry in the frame of B 105 (potential)
    tt.eta0 = B537v==1 ? wave_lib_irregular_2nd_terms::setdown(Nw,Ai,ki,bg_h) : 0.0;
    sdm = B537v==1;
    urx = ury = wrx = wry = 0.0;
    
    if(sdm)
    for(int n=0; n<Nw; ++n)
    {
    const double M = 9.81*Ai[n]*Ai[n]*ki[n]/(2.0*bg_si[n]);
    urx -= M*cosd[n]/bg_h;
    ury -= M*sind[n]/bg_h;
    wrx -= M*cosbeta[n]/bg_h;
    wry -= M*sinbeta[n]/bg_h;
    }
    dc.M = Nw;
}

void wave_lib_irregular_2nd_a::direct(lexer *p, double x, double y)
{
    terms();
    dc.phases_at(x,y,p->wavetime,ki,cosbeta,sinbeta,wi,ei);
}

double wave_lib_irregular_2nd_a::wave_eta(lexer *p, double x, double y)
{
    direct(p,x,y);
    return tt.eta(dc);
}

double wave_lib_irregular_2nd_a::wave_fi(lexer *p, double x, double y, double z)
{
    double u,v,w,f;
    direct(p,x,y);
    tt.pair_phases(dc);
    tt.kin(dc,z+(wdt-bg_h),4,u,v,w,f);
    if(sdm)
    f += wrx*x + wry*y;
    return f;
}

double wave_lib_irregular_2nd_a::wave_u(lexer *p, double x, double y, double z)
{
    double u,v,w,f;
    direct(p,x,y);
    tt.pair_phases(dc);
    tt.kin(dc,z+(wdt-bg_h),1,u,v,w,f);
    if(sdm)
    u += urx;
    return u;
}

double wave_lib_irregular_2nd_a::wave_v(lexer *p, double x, double y, double z)
{
    double u,v,w,f;
    direct(p,x,y);
    tt.pair_phases(dc);
    tt.kin(dc,z+(wdt-bg_h),2,u,v,w,f);
    if(sdm)
    v += ury;
    return v;
}

double wave_lib_irregular_2nd_a::wave_w(lexer *p, double x, double y, double z)
{
    double u,v,w,f;
    direct(p,x,y);
    tt.pair_phases(dc);
    tt.kin(dc,z+(wdt-bg_h),1,u,v,w,f);
    return w;
}

// cached-point evaluation
void wave_lib_irregular_2nd_a::wave_cache_points(lexer *p, const std::vector<double> &x, const std::vector<double> &y)
{
    cache_x=x;
    cache_y=y;
    terms();
    cc.points(x,y,Nw,ki,cosbeta,sinbeta);
    
    // points with the same phases (the cells across the crests of a unidirectional sea); the profiles
    // exp(+-K z) of the terms have K <= 2 kmax
    zg.build(x,y,Nw,cosbeta,sinbeta,2.0*tt.kmax,wdt,cache_tag);
}

// cached points: eta and the potential once per group of points with the same phases, u, v, w
// from the tables in z of the group where it asked for enough values (wave_lib_zgroup.h)
double wave_lib_irregular_2nd_a::wave_eta_c(lexer *p, int q)
{
    cc.time(p->wavetime,wi,ei);
    
    return zg.eta(q,cc.t,[&]()
    {
        cc.phases(q);
        return tt.eta(cc);
    });
}

double wave_lib_irregular_2nd_a::wave_fi_c(lexer *p, int q, double z)
{
    cc.time(p->wavetime,wi,ei);
    
    return zg.fi(q,cc.t,z,[&](double zz)
    {
        double u,v,w,f;
        cc.phases_pairs(q,tt);
        tt.kin(cc,zz+(wdt-bg_h),4,u,v,w,f);
        if(sdm)
        f += wrx*cache_x[q] + wry*cache_y[q];
        return f;
    });
}

void wave_lib_irregular_2nd_a::wave_uvw_c(lexer *p, int q, double z, double &u, double &v, double &w)
{
    cc.time(p->wavetime,wi,ei);
    
    const int mode = p->j_dir==1 ? 3 : 1;
    auto ev = [&](double zz, double &uu, double &vv, double &ww)
    {
        double f;
        cc.phases_pairs(q,tt);
        tt.kin(cc,zz+(wdt-bg_h),mode,uu,vv,ww,f);
        if(sdm)
        {
        uu += urx;
        if(mode&2)
        vv += ury;
        }
    };
    
    if(!zg.uvw(q,cc.t,z,mode,ev,u,v,w))
    ev(z,u,v,w);
    
}

double wave_lib_irregular_2nd_a::wave_u_c(lexer *p, int q, double z)
{
    double u,v,w;
    wave_uvw_c(p,q,z,u,v,w);
    return u;
}

double wave_lib_irregular_2nd_a::wave_v_c(lexer *p, int q, double z)
{
    double u,v,w;
    wave_uvw_c(p,q,z,u,v,w);
    return v;
}

double wave_lib_irregular_2nd_a::wave_w_c(lexer *p, int q, double z)
{
    double u,v,w;
    wave_uvw_c(p,q,z,u,v,w);
    return w;
}

// eta at one point for the times tv (iowave::timeseries)
void wave_lib_irregular_2nd_a::wave_eta_series(lexer *p, double x, double y, const std::vector<double> &tv, std::vector<double> &ev)
{
    terms();
    
    std::vector<double> phi(Nw);
    for(int n=0; n<Nw; ++n)
    phi[n] = ki[n]*(cosbeta[n]*x + sinbeta[n]*y) - ei[n];
    
    tt.series(phi.data(),tv,ev);
}

// mean of the wave (B 537 1): set-down and return current, the latter in the tank like u, v
void wave_lib_irregular_2nd_a::wave_mean(lexer *p, double &eta0, double &ux, double &uy)
{
    terms();
    eta0 = tt.eta0;
    ux = urx;
    uy = ury;
}

// B 533: mean mass flux of the components, sum g a^2 k / (2 omega); 0 with B 537 (the return current is in u)
bool wave_lib_irregular_2nd_a::wave_mass_flux(lexer *p, double &Mx, double &My)
{
    Mx = My = 0.0;
    terms();
    
    if(sdm)
    return true;
    
    for(int n=0; n<Nw; ++n)
    {
    const double M = wi[n]>0.0 ? 9.81*Ai[n]*Ai[n]*ki[n]/(2.0*bg_si[n]) : 0.0;
    Mx += M*cosd[n];
    My += M*sind[n];
    }
    
    return true;
}

// ---------------------------------------------------------------------
// waves on a background (iowave B 530, wave_lib.h): first order with k, sigma and h_eff of every component; the
// second-order terms are those of the waves in the frame moving with the current (sigma, k), the phases of the
// pairs follow from the first order. On a uniform current this is the second-order theory; on a sheared current
// (B 513) every component has its own weighted current and the terms are an approximation.
// ---------------------------------------------------------------------

void wave_lib_irregular_2nd_a::wave_comp(int n, double &k, double &omega, double &sigma, double &b, double &af) const
{
    k = ki[n];
    omega = wi[n];
    sigma = bg_si[n];
    b = beta[n];
    af = bg_af[n];
}

void wave_lib_irregular_2nd_a::wave_comp_set(int n, double k, double sigma, double af)
{
    // the terms are built again after a change: not for round-off
    if(fabs(k-ki[n])<=1.0e-13*ki[n] && fabs(sigma-bg_si[n])<=1.0e-13*fabs(bg_si[n]) && af==bg_af[n])
    return;
    
    ki[n] = k;
    bg_si[n] = sigma;
    bg_af[n] = af;
    Ai[n] = bg_Ai0[n]*af;
    
    if(!foc_x.empty())
    ei[n] = k*foc_x[n] + foc_e[n];
    
    bg_dirty = true;
}

void wave_lib_irregular_2nd_a::wave_depth_set(double h)
{
    if(fabs(h-bg_h)<=1.0e-13*bg_h)
    return;
    
    bg_h = h;
    bg_dirty = true;
}

void wave_lib_irregular_2nd_a::wave_comp_update()
{
    if(!bg_dirty)
    return;
    
    bg_dirty = false;
    
    tt.on = false;
    terms();
    
    if(cache_x.empty())
    return;
    
    cc.points(cache_x,cache_y,Nw,ki,cosbeta,sinbeta);
    zg.kz = 2.0*tt.kmax;
    zg.invalidate();
}
