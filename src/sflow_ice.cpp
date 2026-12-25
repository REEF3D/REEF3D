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

#include"sflow_ice.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"met_forcing.h"
#include<string>

void sflow_ice::check(lexer *p, ghostcell *pgc)
{
    string why;

    if(p->G1>0)
    why = "mesh refinement (G 1)";

    if(p->geo_curv==1 || p->geo_mb>0)
    why = "curvilinear and multi-block grids (G 50)";

    if(p->X10==3)
    why = "the ship pressure (X 10 3)";

    if(why.empty())
    return;

    if(p->mpirank==0)
    cout<<"!!! SFLOW ice (A 380): not available with "<<why<<" !!!"<<endl;
    pgc->final(true);
    exit(1);
}

sflow_ice::sflow_ice(lexer *p, fdm2D *b, ghostcell *pgc) : fnpf_ice(p,pgc,"SFLOW",(p->A226==1) ? 1 : ((p->A210==3) ? 3 : 2),p->wd),
                                                    bs(b),etas(p),pk(p),pd(p),tx(p),ty(p)
{
    for(int n=0; n<p->imax*p->jmax; ++n)
    etas.V[n] = pk.V[n] = pd.V[n] = tx.V[n] = ty.V[n] = 0.0;

    tauwx = &tx;
    tauwy = &ty;

    lidmode = (p->A220==0) ? 1 : 2;
    owoff = (p->A226==1) ? 1 : 0;
    pairlim = (nstage==2) ? 0.7 : 1.0;

    setup(p,pgc);

    // the atmospheric forcing W 200 (the wind of every cell); its stress acts on the open water only
    wind(p,0,0.0,0.0,0,0.0,0.0,0.0,0.0);

    if(b->met!=nullptr && b->met->wind)
    {
    wind(p,1,MAX(p->W201_u,1.0e-20),p->W201_dir,0,0.0,0.0,0.0,0.0);
    b->met->ice = &cover;
    }
}

sflow_ice::~sflow_ice()
{
}

void sflow_ice::surface_velocity(lexer *p, int ii, int jj, double &us, double &vs)
{
    us = bs->U(ii,jj);
    vs = is2D ? 0.0 : bs->V(ii,jj);
}

void sflow_ice::air_velocity(lexer *p, int ii, int jj, double &ua, double &va)
{
    ua = Uwx;
    va = Uwy;

    if(bs->met!=nullptr && bs->met->wind)
    {
    ua = bs->met->U10(ii,jj);
    va = bs->met->V10(ii,jj);
    }
}

double sflow_ice::coriolis(int ii, int jj)
{
    return (bs->met!=nullptr && bs->met->coriolis) ? bs->met->Fc(ii,jj) : 0.0;
}

void sflow_ice::ini(lexer *p, fdm2D *b, ghostcell *pgc)
{
    ini_floes(p,pgc,b->eta,50);

    if(p->A226!=1)
    {
    b->pbhon = 1;

    for(int n=0; n<p->imax*p->jmax; ++n)
    b->pbh.V[n] = -dtot.V[n];
    }
}

void sflow_ice::prestep(lexer *p, fdm2D *b, ghostcell *pgc)
{
    prestep_floes(p);
}

void sflow_ice::rate(lexer *p, slice &UH, slice &VH)
{
    // deta/dt = -div(UH), central, from the discharge of the stage input
    SLICELOOP4
    {
    etat(i,j) = 0.0;

    if(cover(i,j)>0.0)
    {
    etat(i,j) = -(UH(i+1,j) - UH(i-1,j))/(p->DXP[IP] + p->DXP[IM1]);

    if(!is2D)
    etat(i,j) -= (VH(i,j+1) - VH(i,j-1))/(p->DYP[JP] + p->DYP[JM1]);
    }
    }
}

void sflow_ice::stage(lexer *p, fdm2D *b, ghostcell *pgc, slice &UH, slice &VH)
{
    // start of an RK stage: b->eta, b->U, UH, VH are the stage input
    rate(p,UH,VH);

    SLICELOOP4
    pk(i,j) = 0.0;

    stage_floes(p,pk,b->eta);

    SLICELOOP4
    pd(i,j) = -pk(i,j) - g*dtot(i,j);

    pgc->gcsl_start4(p,pd,50);

    for(int n=0; n<p->imax*p->jmax; ++n)
    b->pbh.V[n] = -dtot.V[n];
}

void sflow_ice::source(lexer *p, fdm2D *b, slice &WL, int dir, slice &F)
{
    // the gradient of p'; the static part is in the hydrostatic flux (b->pbh)
    if(dir==0)
    SLICELOOP4
    WETDRY
    F(i,j) -= WL(i,j)*(pd(i+1,j) - pd(i-1,j))/(p->DXP[IP] + p->DXP[IM1]);

    if(dir==1)
    SLICELOOP4
    WETDRY
    F(i,j) -= WL(i,j)*(pd(i,j+1) - pd(i,j-1))/(p->DYP[JP] + p->DYP[JM1]);

    drag(p,b,dir,F);
}

void sflow_ice::drag(lexer *p, fdm2D *b, int dir, slice &F)
{
    // drag of the floes on the water
    slice4 &t = dir==0 ? tx : ty;

    SLICELOOP4
    WETDRY
    F(i,j) += t(i,j)/rhow;
}

void sflow_ice::step_SI(lexer *p, fdm2D *b, ghostcell *pgc, slice &level)
{
    // semi-implicit step: the floes over the step, p/(rho g) added to the level of the surface pressure
    rate(p,b->UH,b->VH);

    const double w = planar ? 0.0 : (1.0 - p->A227)*p->dt;

    for(int n=0; n<p->imax*p->jmax; ++n)
    etas.V[n] = b->eta.V[n];

    SLICELOOP4
    {
    pk(i,j) = 0.0;
    etas(i,j) += w*etat(i,j);
    }

    if(w>0.0)
    pgc->gcsl_start4(p,etas,50);

    stage_floes(p,pk,etas);

    SLICELOOP4
    level(i,j) -= pk(i,j)/g;
}

void sflow_ice::poststep(lexer *p, fdm2D *b, ghostcell *pgc)
{
    poststep_floes(p,pgc,b->eta,50);

    // overwash: the volume on the floes left the columns
    if(owflag)
    {
    SLICELOOP4
    b->WL(i,j) = MAX(b->eta(i,j) + b->depth(i,j), 0.0);

    pgc->gcsl_start4(p,b->WL,50);
    }
}

void sflow_ice::timestep(lexer *p, fdm2D *b, ghostcell *pgc)
{
    timestep_floes(p,pgc);
}
