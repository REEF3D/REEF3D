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


#include"nhflow_ice.h"
#include"seastate_ice.h"
#include"seastate_nhflow.h"
#include"seastate_remote.h"
#include"seastate_f.h"
#include"seastate_vtp.h"
#include"fdm_seastate.h"
#include"fdm_nhf.h"
#include"nhflow_amr.h"
#include"met_forcing.h"
#include"lexer.h"
#include"ghostcell.h"
#include<cmath>

seastate_nhflow::seastate_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc) : seastate_coupling(p), Ub(p), Vb(p)
{
    layers = true;
}

void seastate_nhflow::ini(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(p->G1>0)
    {
        if(p->mpirank==0)
        cout<<endl<<"SEASTATE input error  --  A 750 1/2 with NHFLOW: mesh refinement (G 1) is not supported"<<endl<<endl;

        pgc->final(true);
    }

    // curvilinear and multi-block grids: the in-process waves would run on the logical box of the NHFLOW grid
    if(p->A750==1 && (p->geo_curv==1 || p->geo_mb>0))
    {
        if(p->mpirank==0)
        cout<<endl<<"SEASTATE input error  --  A 750 1 with NHFLOW on a curvilinear or multi-block grid (G 50): use the remote waves (A 750 2,"
            <<" SEASTATE on its own grid in the same MPI job)"<<endl<<endl;

        pgc->final(true);
    }

    // wave-dependent drag of the met forcing (W 207 7): the sea state of the coupling
    if(p->W207==7 && p->W200>0)
    {
        if(d->met!=nullptr)
        {
        d->met->waves(p,&Hsw,&Tpw,&d->WL);
        pmetw = d->met;
        }

        if(p->mpirank==0)
        cout<<(d->met!=nullptr ? "W 207 7: wave-dependent drag with the sea state of SEASTATE" : "!!! W 207 7: no met forcing on this grid, the drag stays law 5 !!!")<<endl;
    }

    // remote waves (A 750 2): SEASTATE is the other app of the MPI job
    if(p->A750==2)
    {
    seastate_remote::link = this;
    average(p,d);

        // multi-block grid: the set-up exchange after the blocks are built (attach)
        if(p->geo_mb>0)
        {
        pending = true;
        return;
        }

        // curvilinear grid: the host maps at the physical cell centres
        if(p->geo_curv==1)
        {
        std::vector<seastate_host_grid> G;
        host_grids(p,d,G);
        remote_ini_grids(p,pgc,G);
        return;
        }

    remote_ini(p,pgc,d->eta,d->WL,Ub,Vb);
    return;
    }

    ini_wave(p,pgc,"NHFLOW");

    // ice floes (A 380): their ice in the spectra, the momentum of the waves on them
    if(d->ice!=nullptr && p->A770!=1)
    {
    d->ice->attach_waves(p,pwave);
    pwave->ice_attach(d->ice->waves());
    d->ice->wave_fields(p);
    d->ice->waves()->update(p);
    }

    // surfbeat: the x- edge is open, its ghost cells are set here
    if(surfbeat())
    {
    p->open_xm = 1;

    ghostcells(p,d,d->UH,d->VH,d->WH);
    wl_ghostcells(p,d,d->WL);
    }

    average(p,d);
    forces(p,pgc,Ub,Vb);

    if(p->P10>0)
    pwave->printer()->print2D(p,pwave->e,pgc);
}

void seastate_nhflow::attach(lexer *p, fdm_nhf *d, ghostcell *pgc, nhflow_amr *amr)
{
    if(!pending || amr==nullptr)
    return;

    pamr = amr;

    // the wave fields of the blocks: a seastate_nhflow per block (no wave model), with the wave-dependent drag of the
    // met forcing of the block (W 207 7)
    std::vector<std::pair<lexer*,fdm_nhf*>> B;
    pamr->wave_grids(B);

    for(auto &b : B)
    {
    lexer *pp = b.first;
    fdm_nhf *dd = b.second;

        if(dd->wave==nullptr)
        {
        dd->wave = new seastate_nhflow(pp,dd,pgc);

            if(p->W207==7 && p->W200>0 && dd->met!=nullptr)
            {
            dd->met->waves(pp,&dd->wave->Hsw,&dd->wave->Tpw,&dd->WL);
            dd->wave->pmetw = dd->met;
            }
        }
    }

    std::vector<seastate_host_grid> G;
    host_grids(p,d,G);
    remote_ini_grids(p,pgc,G);

    pending = false;
}

void seastate_nhflow::host_grids(lexer *p, fdm_nhf *d, std::vector<seastate_host_grid> &G)
{
    G.clear();

    average(p,d);
    G.push_back({p,&d->eta,&d->WL,&Ub,&Vb,this});

    if(pamr==nullptr)
    return;

    std::vector<std::pair<lexer*,fdm_nhf*>> B;
    pamr->wave_grids(B);

    for(auto &b : B)
    {
    seastate_nhflow *w = b.second->wave;
    w->average(b.first,b.second);
    G.push_back({b.first,&b.second->eta,&b.second->WL,&w->Ub,&w->Vb,w});
    }
}

void seastate_nhflow::average(lexer *p, fdm_nhf *d)
{
    // depth-averaged velocity (sigma layers: sum DZN = 1), ghost cells included
    IMALOOP
    JMALOOP
    {
    double u=0.0, v=0.0;

        for(k=0; k<p->knoz; ++k)
        {
        u += d->U[IJK]*p->DZN[KP];
        v += d->V[IJK]*p->DZN[KP];
        }

    Ub(i,j) = u;
    Vb(i,j) = v*p->y_dir;
    }
}

void seastate_nhflow::start(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    double dt;

    if(remote)
    {
        if(!(p->simtime < tnext - 1.0e-9*p->A706))
        {
            if(hgrids)
            {
            std::vector<seastate_host_grid> G;
            host_grids(p,d,G);
            remote_step_grids(p,pgc,G,false);
            }
            else
            {
            average(p,d);
            remote_step(p,pgc,d->eta,d->WL,Ub,Vb,false);
            }
        }
    return;
    }

    if(!due(p,dt))
    return;

    average(p,d);

    environment(p,d->eta,d->WL,Ub,Vb);

    if(d->ice!=nullptr)
    d->ice->wave_fields(p);

    wave_step(p,pgc,dt);

    forces(p,pgc,Ub,Vb);

    print(p,pgc);
}

void seastate_nhflow::u_source(lexer *p, fdm_nhf *d)
{
    const double r = ramp(p);

    LOOP
    WETDRY
    d->F[IJK] += r*(Fw(i,j) + Tsx(i,j)*(surface_share(p,d,i,j,k) - 1.0));
}

void seastate_nhflow::v_source(lexer *p, fdm_nhf *d)
{
    if(p->j_dir==0)
    return;

    const double r = ramp(p);

    LOOP
    WETDRY
    d->G[IJK] += r*(Gw(i,j) + Tsy(i,j)*(surface_share(p,d,i,j,k) - 1.0));
}

double seastate_nhflow::surface_share(lexer *p, fdm_nhf *d, int ii, int jj, int kk)
{
    const double h = d->WL(ii,jj);
    const double H = Hsw(ii,jj)/sqrt(2.0);

    if(!(H>1.0e-6) || !(h>0.0))
    return 1.0;

    const double L = MIN(0.5*H,h);
    const double zu = MIN((1.0 - p->ZN[kk+1+marge])*h/L,1.0);        // below the surface, in L: the faces of the layer
    const double zl = MIN((1.0 - p->ZN[kk+marge])*h/L,1.0);

    // integral of 2/L (1 - z'/L) dz' = 2x - x^2
    return (zl*(2.0-zl) - zu*(2.0-zu))/p->DZN[kk+marge];
}

double seastate_nhflow::production(lexer *p, fdm_nhf *d, int ii, int jj, int kk)
{
    const double h = d->WL(ii,jj);

    if(!(Dsf(ii,jj)>0.0) || !(h>0.0))
    return 0.0;

    return ramp(p)*Dsf(ii,jj)*surface_share(p,d,ii,jj,kk)/h;
}

void seastate_nhflow::mass_source(lexer *p, fdm_nhf *d, slice &K)
{
    if(p->A751!=2)
    return;

    const double r = ramp(p);

    SLICELOOP4
    WETDRY
    K(i,j) -= r*divM(i,j);
}

void seastate_nhflow::ghostcells(lexer *p, fdm_nhf *d, double *UH, double *VH, double *WH)
{
    if(!surfbeat() || p->origin_i!=0)
    return;

    double etag, ug, vg;

    i = 0;

    for(j=0; j<p->knoy; ++j)
    {
        if(p->flagslice4[IJ]<0 || p->wet[IJ]==0)
        continue;

        double vbar = 0.0;
        for(k=0; k<p->knoz; ++k)
        vbar += d->V[IJK]*p->DZN[KP];

        if(!longwave_bc(p,j,d->WL(i,j),d->eta(i,j),vbar,etag,ug,vg))
        continue;

    const double hg = d->WL(i,j);

        for(k=0; k<p->knoz; ++k)
        {
        const double vk = d->V[IJK], wk = d->W[IJK];

        d->U[Im1JK]=d->U[Im2JK]=d->U[Im3JK]=ug;
        d->V[Im1JK]=d->V[Im2JK]=d->V[Im3JK]=vk;
        d->W[Im1JK]=d->W[Im2JK]=d->W[Im3JK]=wk;
        UH[Im1JK]=UH[Im2JK]=UH[Im3JK]=hg*ug;
        VH[Im1JK]=VH[Im2JK]=VH[Im3JK]=hg*vk;
        WH[Im1JK]=WH[Im2JK]=WH[Im3JK]=hg*wk;
        }
    }
}

void seastate_nhflow::wl_ghostcells(lexer *p, fdm_nhf *d, slice &WL)
{
    if(!surfbeat() || p->origin_i!=0)
    return;

    i = 0;

    for(j=0; j<p->knoy; ++j)
    {
        if(p->flagslice4[IJ]<0)
        continue;

        for(int q=1; q<=3; ++q)
        {
        WL(i-q,j) = WL(i,j);
        d->eta(i-q,j) = WL(i,j) - d->depth(i,j);
        }
    }
}
