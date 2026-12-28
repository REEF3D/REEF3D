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

#include"nhflow_ice.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"ghostcell.h"
#include"met_forcing.h"
#include<string>

void nhflow_ice::check(lexer *p, ghostcell *pgc)
{
    string why;

    if(p->G1>0)
    why = "mesh refinement (G 1)";

    if(p->geo_curv==1 || p->geo_mb>0)
    why = "curvilinear and multi-block grids (G 50)";

    if(p->X13==2 && p->X10>0)
    why = "the hull as the top of the water columns (X 13 2)";

    if(why.empty())
    return;

    if(p->mpirank==0)
    cout<<"!!! NHFLOW ice (A 380): not available with "<<why<<" !!!"<<endl;
    pgc->final(true);
    exit(1);
}

nhflow_ice::nhflow_ice(lexer *p, fdm_nhf *d, ghostcell *pgc) : fnpf_ice(p,pgc,"NHFLOW",(p->A534==1) ? 1 : ((p->A510==3) ? 3 : 2),p->wd),
                                                    dn(d),zeta(p),pk(p),pd(p),dst(p),tx(p),ty(p)
{
    for(int n=0; n<p->imax*p->jmax; ++n)
    zeta.V[n] = pk.V[n] = pd.V[n] = dst.V[n] = tx.V[n] = ty.V[n] = 0.0;

    tauwx = &tx;
    tauwy = &ty;

    lidmode = (p->A520==0) ? 1 : 0;
    owoff = (p->A534==1) ? 1 : 0;
    pairlim = (nstage==1) ? 1.0 : ((nstage==2) ? 0.5 : 0.6);

    setup(p,pgc);

    // the wind of NHFLOW: A 570, or the atmospheric forcing W 200 (the wind of every cell); the stress of the
    // wind on the water acts on the open water only
    wind(p,p->A570,p->A571_u,p->A571_dir,p->A572,p->A572_xs,p->A572_xe,p->A572_ys,p->A572_ye);

    if(d->met!=nullptr && d->met->wind)
    {
    wind(p,1,MAX(p->W201_u,1.0e-20),p->W201_dir,0,0.0,0.0,0.0,0.0);
    d->met->ice = &cover;
    }
}

nhflow_ice::~nhflow_ice()
{
}

void nhflow_ice::surface_velocity(lexer *p, int ii, int jj, double &us, double &vs)
{
    i=ii;
    j=jj;
    k=p->knoz-1;
    us = dn->U[IJK];
    vs = is2D ? 0.0 : dn->V[IJK];
}

void nhflow_ice::air_velocity(lexer *p, int ii, int jj, double &ua, double &va)
{
    ua = Uwx;
    va = Uwy;

    if(dn->met!=nullptr && dn->met->wind)
    {
    ua = dn->met->U10(ii,jj);
    va = dn->met->V10(ii,jj);
    }
}

double nhflow_ice::coriolis(int ii, int jj)
{
    return (dn->met!=nullptr && dn->met->coriolis) ? dn->met->Fc(ii,jj) : 0.0;
}

void nhflow_ice::ini(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    ini_floes(p,pgc,d->eta,50);

    for(int n=0; n<p->imax*p->jmax; ++n)
    {
    dst.V[n] = dtot.V[n];
    zeta.V[n] = d->eta.V[n] + dst.V[n];
    }

    if(p->A534!=1)
    d->zeta = &zeta;
}

void nhflow_ice::prestep(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    prestep_floes(p);
}

void nhflow_ice::rate(lexer *p, ghostcell *pgc, const double *UH, const double *VH)
{
    // deta/dt = -div(int UH dsigma), central, from the discharge of the stage input
    SLICELOOP4
    {
    etat(i,j) = 0.0;

    if(cover(i,j)>0.0)
    KLOOP
    {
    etat(i,j) -= p->DZN[KP]*(UH[Ip1JK] - UH[Im1JK])/(p->DXP[IP] + p->DXP[IM1]);

    if(!is2D)
    etat(i,j) -= p->DZN[KP]*(VH[IJp1K] - VH[IJm1K])/(p->DYP[JP] + p->DYP[JM1]);
    }
    }
}

void nhflow_ice::stage(lexer *p, fdm_nhf *d, ghostcell *pgc, const double *UH, const double *VH)
{
    // start of an RK stage: d->eta, d->U, UH, VH are the stage input
    rate(p,pgc,UH,VH);

    SLICELOOP4
    pk(i,j) = 0.0;

    // the depression of the floes at the stage input goes with the floes before stage_floes advances them:
    // footprint() is called inside for the stages after the first one, on the floes of the stage input
    stage_floes(p,pk,d->eta);

    SLICELOOP4
    pd(i,j) = -pk(i,j) - g*dtot(i,j);

    pgc->gcsl_start4(p,pd,50);

    for(int n=0; n<p->imax*p->jmax; ++n)
    {
    dst.V[n] = dtot.V[n];
    zeta.V[n] = d->eta.V[n] + dst.V[n];
    }
}

void nhflow_ice::source(lexer *p, fdm_nhf *d, int dir, double *F)
{
    // momentum source of the stage: the flux form of the hydrostatic terms gives -g (zeta + d) grad(zeta), the
    // column has the depth eta + d; and the gradient of p'
    if(dir==1 && is2D)
    return;

    SLICELOOP4
    WETDRY
    {
    double gz,gp;

    if(dir==0)
    {
    const double dx = p->DXP[IP] + p->DXP[IM1];
    gz = (zeta(i+1,j) - zeta(i-1,j))/dx;
    gp = (pd(i+1,j) - pd(i-1,j))/dx;
    }

    else
    {
    const double dy = p->DYP[JP] + p->DYP[JM1];
    gz = (zeta(i,j+1) - zeta(i,j-1))/dy;
    gp = (pd(i,j+1) - pd(i,j-1))/dy;
    }

    if(gz==0.0 && gp==0.0)
    continue;

    const double wl = MAX(zeta(i,j) - dst(i,j) + d->depth(i,j), 0.0);
    const double s = g*dst(i,j)*gz - wl*gp;

    KLOOP
    F[IJK] += s;
    }

    drag(p,d,dir,F);
}

void nhflow_ice::drag(lexer *p, fdm_nhf *d, int dir, double *F)
{
    // drag of the floes on the water: a stress on the top layer
    if(dir==1 && is2D)
    return;

    slice4 &t = dir==0 ? tx : ty;

    k = p->knoz-1;

    SLICELOOP4
    WETDRY
    F[IJK] += t(i,j)/(rhow*p->DZN[KP]);
}

void nhflow_ice::step_SI(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &level)
{
    // semi-implicit step: the floes over the step, p/(rho g) added to the level of the surface pressure
    rate(p,pgc,d->UH,d->VH);

    const double w = planar ? 0.0 : (1.0 - p->A535)*p->dt;

    for(int n=0; n<p->imax*p->jmax; ++n)
    zeta.V[n] = d->eta.V[n];

    SLICELOOP4
    {
    pk(i,j) = 0.0;
    zeta(i,j) += w*etat(i,j);
    }

    if(w>0.0)
    pgc->gcsl_start4(p,zeta,50);

    stage_floes(p,pk,zeta);

    SLICELOOP4
    level(i,j) -= pk(i,j)/g;
}

void nhflow_ice::poststep(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    poststep_floes(p,pgc,d->eta,50);

    // overwash: the volume on the floes left the columns
    if(owflag)
    {
    SLICELOOP4
    d->WL(i,j) = MAX(d->eta(i,j) + d->depth(i,j), p->A544);

    pgc->gcsl_start4(p,d->WL,50);
    }
}

void nhflow_ice::timestep(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    timestep_floes(p,pgc);
}
