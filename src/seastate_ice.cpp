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

#include"seastate_ice.h"
#include"seastate_f.h"
#include"fdm_seastate.h"
#include"seastate_grid.h"
#include"seastate_source.h"
#include"seastate_store.h"
#include"seastate_dispersion.h"
#include"lexer.h"
#include"ghostcell.h"
#include<cmath>

// ------------------------------------------------------------------------------------------ floes and spectra

ice_waves::ice_waves(lexer *p, seastate_f *pwave, bool host_) : c(p),h(p),D(p),tx(p),ty(p),us(p),vs(p),pw(pwave),host(host_)
{
    for(int n=0; n<p->imax*p->jmax; ++n)
    c.V[n] = h.V[n] = D.V[n] = tx.V[n] = ty.V[n] = us.V[n] = vs.V[n] = 0.0;
}

double ice_waves::rate(double sig, double h, double D)
{
    // as the source term (seastate_source::ice_rate)
    return seastate_source::ice_rate(sig,h,D);
}

void ice_waves::update(lexer *p)
{
    fdm_seastate *e = pw->e;
    const seastate_grid &g = *e->grid;
    const double rg = p->W1*seastate_gravity;

    SLICELOOP4
    {
    tx(i,j) = ty(i,j) = us(i,j) = vs(i,j) = 0.0;

    const float *N = e->N->spec(i,j);
    const float *kc = e->kw->spec(i,j);
    const float *cg = e->cg->spec(i,j);

    if(N==nullptr || kc==nullptr || cg==nullptr || e->wet(i,j)!=1 || c(i,j)<=0.0)
    continue;

        const double d = e->depth(i,j);
        double mx=0.0, my=0.0;

        for(int l=0; l<g.nsig; ++l)
        {
        const double sig = g.sig[l], k = double(kc[l]);

        if(k<=0.0)
        continue;

        double ex=0.0, ey=0.0;
        for(int m=0; m<g.ndir; ++m)
        {
        const double E = sig*double(N[g.bin(l,m)])*g.dsig[l]*g.dtheta*g.wth[m];
        ex += E*g.costh[m];
        ey += E*g.sinth[m];
        }

        const double f = rate(sig,h(i,j),D(i,j))*double(cg[l])*k/sig;
        tx(i,j) += rg*f*ex;
        ty(i,j) += rg*f*ey;

        // Stokes drift at the surface: sig k E cosh(2kd)/sinh^2(kd)
        const double kd = MIN(k*d,30.0);
        const double sh = sinh(MAX(kd,1.0e-6));
        const double s = sig*k*cosh(2.0*kd)/(sh*sh);
        us(i,j) += s*ex;
        vs(i,j) += s*ey;

        mx += seastate_gravity*k/sig*ex;
        my += seastate_gravity*k/sig*ey;
        }

        // radiation stress (A 751 1): the host velocity is the mass transport velocity, it holds M/h
        if(host && p->A751==1 && d>0.0)
        {
        us(i,j) -= mx/d;
        vs(i,j) -= my/d;
        }
    }

    ++steps;
}

bool ice_waves::strain(lexer *p, double x, double y, double hi, double rhoi, double E, double nu, double &eps, double &half,
                       double &nx, double &ny)
{
    fdm_seastate *e = pw->e;

    // the cell of the point, on this rank
    int ii=-1, jj=-1;

    for(i=0; i<p->knox; ++i)
    if(x>=p->XN[IP] && x<p->XN[IP1])
    ii=i;

    if(p->j_dir==0)
    jj=0;

    else
    for(j=0; j<p->knoy; ++j)
    if(y>=p->YN[JP] && y<p->YN[JP1])
    jj=j;

    if(ii<0 || jj<0)
    return false;

    const float *N = e->N->spec(ii,jj);

    if(N==nullptr || e->wet(ii,jj)!=1 || E<=0.0 || hi<=0.0)
    return false;

    const seastate_grid &g = *e->grid;
    const double gr = seastate_gravity;
    const double d = e->depth(ii,jj);
    const double D = E*hi*hi*hi/(12.0*(1.0-nu*nu)*p->W1);
    const double md = rhoi*hi/p->W1;

    // (D k^4 + g - m sig^2) k tanh(kd) = sig^2, D and m per water density
    auto wavenumber = [&](double sig)
    {
        const double s2 = sig*sig;
        double lo=0.0, hi_=MAX(s2/gr,1.0e-6);
        auto F = [&](double k) {return (D*k*k*k*k + gr - md*s2)*k*tanh(k*d) - s2;};

        while(F(hi_)<0.0 && hi_<1.0e6)
        hi_*=2.0;

        for(int q=0; q<60; ++q)
        {
        const double mid = 0.5*(lo+hi_);
        if(F(mid)<0.0)
        lo=mid;
        else
        hi_=mid;
        }
        return 0.5*(lo+hi_);
    };

    double m0=0.0, m2=0.0, dx=0.0, dy=0.0;

    for(int l=0; l<g.nsig; ++l)
    {
        const double sig = g.sig[l];
        double Es=0.0, ex=0.0, ey=0.0;

        for(int m=0; m<g.ndir; ++m)
        {
        const double Eb = sig*double(N[g.bin(l,m)])*g.dsig[l]*g.dtheta*g.wth[m];
        Es += Eb;
        ex += Eb*g.costh[m];
        ey += Eb*g.sinth[m];
        }

        if(Es<=0.0)
        continue;

        const double k = wavenumber(sig);
        const double w = 0.25*hi*hi*k*k*k*k;
        m0 += w*Es;
        m2 += w*sig*sig*Es;
        dx += w*ex;
        dy += w*ey;
    }

    const double dn = sqrt(dx*dx + dy*dy);

    if(m0<=0.0 || dn<=0.0)
    return false;

    eps  = sqrt(2.0*m0);
    half = PI/wavenumber(sqrt(m2/m0));
    nx = dx/dn;
    ny = dy/dn;

    return true;
}

// ------------------------------------------------------------------------------------------ stand-alone wave model

seastate_ice::seastate_ice(lexer *p, ghostcell *pgc, seastate_f *pwave) : fnpf_ice(p,pgc,"SEASTATE",1,p->F60),
                                                                  thickness(p),pw(pwave),etai(p),pk(p)
{
    for(int n=0; n<p->imax*p->jmax; ++n)
    thickness.V[n] = etai.V[n] = pk.V[n] = 0.0;

    planar = 1;

    SLICEBASELOOP
    p->wet[IJ] = (pw->e->wet(i,j)==1) ? 1 : 0;

    pgc->gcsl_start4Vint(p,p->wet,50);

    setup(p,pgc);

    pwaves = new ice_waves(p,pw,false);

    // the wind of the waves: A 731, or the met forcing (every cell)
    wind(p,p->A730,p->A730==2 ? 1.0e-20 : p->A731_u10,p->A731_dir,0,0.0,0.0,0.0,0.0);
}

seastate_ice::~seastate_ice()
{
    delete pwaves;
}

void seastate_ice::surface_velocity(lexer *p, int ii, int jj, double &u, double &v)
{
    u = pw->e->U(ii,jj);
    v = is2D ? 0.0 : pw->e->V(ii,jj);
}

void seastate_ice::air_velocity(lexer *p, int ii, int jj, double &ua, double &va)
{
    ua = Uwx;
    va = Uwy;

    if(p->A730==2 && pw->wind_speed()!=nullptr)
    {
    ua = (*pw->wind_speed())(ii,jj)*cos((*pw->wind_direction())(ii,jj));
    va = (*pw->wind_speed())(ii,jj)*sin((*pw->wind_direction())(ii,jj));
    }
}

double seastate_ice::water_depth(lexer *p, int ii, int jj)
{
    return p->F60 - pw->e->bed(ii,jj);
}

void seastate_ice::fields(lexer *p)
{
    wave_fields(p);

    SLICELOOP4
    thickness(i,j) = pwaves->h(i,j);
}

void seastate_ice::level(lexer *p)
{
    // the surface at rest: the still water level with the depressions of the floes
    for(int n=0; n<p->imax*p->jmax; ++n)
    etai.V[n] = -dtot.V[n];
}

void seastate_ice::ini(lexer *p, ghostcell *pgc)
{
    ini_floes(p,pgc,etai,50);

    level(p);
    fields(p);
}

void seastate_ice::restored(lexer *p)
{
    for(auto &fl : floe)
    kinematics(fl);

    footprint(p);
    fields(p);
}

void seastate_ice::step(lexer *p, ghostcell *pgc, double dtw)
{
    // after the wave step, over its length: the clock of the floes runs from the start to the end of the step
    pwaves->update(p);

    const double t0 = p->simtime, dt0 = p->dt;
    double t = 0.0;

    // fastest water around the floes: the floes approach it within h rho_i/(rho_w C_d u)
    double umax = 0.0;
    SLICELOOP4
    if(cover(i,j)>0.0)
    umax = MAX(umax, sqrt(pow(pw->e->U(i,j)+pwaves->us(i,j),2.0) + pow(pw->e->V(i,j)+pwaves->vs(i,j),2.0)));
    umax = pgc->globalmax(umax);

    while(t < dtw*(1.0-1.0e-12))
    {
        double vmax=umax, wmin=1.0e20, tdrag=1.0e20;

        for(auto &fl : floe)
        if(fl.type==0)
        {
        const double v = sqrt(fl.v[0]*fl.v[0] + fl.v[1]*fl.v[1]) + fabs(fl.w[2])*fl.rbound;
        vmax = MAX(vmax,v);
        wmin = MIN(wmin,is2D ? fl.area/fl.width2D : fl.wmin);
        tdrag = MIN(tdrag, fl.rho*fl.h/(rhow*MAX(Cd,1.0e-6)*MAX(umax+v,1.0e-6)));
        }

        // a quarter of the smallest floe per sub-step; the drag explicit
        double dts = MIN(dtw-t, 0.5*tdrag);
        if(vmax>0.0 && wmin<1.0e19)
        dts = MIN(dts, 0.25*wmin/vmax);

        const int ns = MAX(1,int(ceil((dtw-t)/dts - 1.0e-9)));
        dts = (dtw-t)/double(ns);

        p->dt = dts;
        p->simtime = t0 + t;

        prestep_floes(p);
        level(p);

        SLICELOOP4
        pk(i,j) = 0.0;

        stage_floes(p,pk,etai);

        poststep_floes(p,pgc,etai,50);

        t += dts;
    }

    p->dt = dt0;
    p->simtime = t0;

    // the ice of the next wave step from the floes at its start
    restored(p);
}
