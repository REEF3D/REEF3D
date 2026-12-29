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
Architect: Hans Bihs
--------------------------------------------------------------------*/


#include"sflow_ice.h"
#include"seastate_ice.h"
#include"patchBC_codes.h"
#include"seastate_sflow.h"
#include"seastate_remote.h"
#include"seastate_f.h"
#include"seastate_vtp.h"
#include"fdm2D.h"
#include"met_forcing.h"
#include"lexer.h"
#include"ghostcell.h"
#include"sflow_amr.h"
#include<cmath>

seastate_sflow::seastate_sflow(lexer *p, fdm2D *b, ghostcell *pgc) : seastate_coupling(p)
{
}

void seastate_sflow::ini(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // subgrid bathymetry (A 237 1): the waves of a remote grid need to know (seastate_remote_wave::map_host)
    hsub = b->sg!=nullptr;

    // mesh refinement (G 1): the coupling acts on level 0 (the environment from the restricted fields); the patches
    // take the wave force, div(M) and Hs, Tp from their parents (sflow_amr::wave_sync, sflow_amr_wave.cpp)

    // curvilinear and multi-block grids: the remote waves map at the physical cell centres (seastate_coupling_grids.cpp),
    // on a multi-block grid every block with its own fields (attach); the in-process waves would run on the logical box
    if((p->geo_mb>0 || p->geo_curv==1) && p->A750==1)
    {
        if(p->mpirank==0)
        cout<<endl<<"SEASTATE input error  --  A 750 1 with SFLOW on a curvilinear or multi-block grid (G 50): use the remote waves (A 750 2,"
            <<" SEASTATE on its own grid in the same MPI job)"<<endl<<endl;

        pgc->final(true);
    }

    // wave-dependent drag of the met forcing (W 207 7): the sea state of the coupling
    if(p->W207==7 && p->W200>0)
    {
        if(b->met!=nullptr)
        {
        b->met->waves(p,&Hsw,&Tpw,&b->WL);
        pmetw = b->met;
        }

        if(p->mpirank==0)
        cout<<(b->met!=nullptr ? "W 207 7: wave-dependent drag with the sea state of SEASTATE" : "!!! W 207 7: no met forcing on this grid, the drag stays law 5 !!!")<<endl;
    }

    // remote waves (A 750 2): SEASTATE is the other app of the MPI job
    if(p->A750==2)
    {
    seastate_remote::link = this;

        // multi-block grid: the set-up exchange after the blocks are built (attach)
        if(p->geo_mb>0)
        {
        pending = true;
        return;
        }

        if(p->geo_curv==1)
        {
        std::vector<seastate_host_grid> G;
        host_grids(p,b,G);
        remote_ini_grids(p,pgc,G);
        return;
        }

    remote_ini(p,pgc,b->eta,b->WL,b->U,b->V);
    return;
    }

    ini_wave(p,pgc,"SFLOW");

    // ice floes (A 380): their ice in the spectra, the momentum of the waves on them
    if(b->ice!=nullptr && p->A770!=1)
    {
    b->ice->attach_waves(p,pwave);
    pwave->ice_attach(b->ice->waves());
    b->ice->wave_fields(p);
    b->ice->waves()->update(p);
    }

    forces(p,pgc,b->U,b->V);

    if(p->P10>0)
    pwave->printer()->print2D(p,pwave->e,pgc);
}

void seastate_sflow::attach(lexer *p, fdm2D *b, ghostcell *pgc, sflow_amr *amr)
{
    if(!pending || amr==nullptr)
    return;

    pamr = amr;

    // the wave fields of the blocks: a seastate_sflow per block (no wave model), with the wave-dependent drag of the
    // met forcing of the block (W 207 7)
    std::vector<std::pair<lexer*,fdm2D*>> B;
    pamr->wave_grids(B);

    for(auto &g : B)
    {
    lexer *pp = g.first;
    fdm2D *bb = g.second;

        if(bb->wave==nullptr)
        {
        bb->wave = new seastate_sflow(pp,bb,pgc);

            if(p->W207==7 && p->W200>0 && bb->met!=nullptr)
            {
            bb->met->waves(pp,&bb->wave->Hsw,&bb->wave->Tpw,&bb->WL);
            bb->wave->pmetw = bb->met;
            }
        }
    }

    std::vector<seastate_host_grid> G;
    host_grids(p,b,G);
    remote_ini_grids(p,pgc,G);

    pending = false;
}

void seastate_sflow::host_grids(lexer *p, fdm2D *b, std::vector<seastate_host_grid> &G)
{
    G.clear();
    G.push_back({p,&b->eta,&b->WL,&b->U,&b->V,this});

    if(pamr==nullptr)
    return;

    std::vector<std::pair<lexer*,fdm2D*>> B;
    pamr->wave_grids(B);

    for(auto &g : B)
    G.push_back({g.first,&g.second->eta,&g.second->WL,&g.second->U,&g.second->V,g.second->wave});
}

void seastate_sflow::start(lexer *p, fdm2D *b, ghostcell *pgc)
{
    double dt;

    if(remote)
    {
        if(!(p->simtime < tnext - 1.0e-9*p->A706))
        {
            if(hgrids)
            {
            std::vector<seastate_host_grid> G;
            host_grids(p,b,G);
            remote_step_grids(p,pgc,G,false);
            }
            else
            remote_step(p,pgc,b->eta,b->WL,b->U,b->V,false);
        }
    return;
    }

    if(!due(p,dt))
    return;

    environment(p,b->eta,b->WL,b->U,b->V);

    if(b->ice!=nullptr)
    b->ice->wave_fields(p);

    wave_step(p,pgc,dt);

    forces(p,pgc,b->U,b->V);

    print(p,pgc);
}

void seastate_sflow::u_source(lexer *p, fdm2D *b)
{
    const double r = ramp(p);

    if(b->sg==nullptr)
    SLICELOOP4
    WETDRY
    b->F(i,j) += r*Fw(i,j);

    if(p->A751==2 && b->sg==nullptr)
    SLICELOOP4
    WETDRY
    {
    double fx,fy;
    vortex(p,b,i,j,fx,fy);
    b->F(i,j) += r*fx;
    }

    if(p->A770!=1 && p->A748==1)
    SLICELOOP4
    WETDRY
    {
    double fx,fy;
    mixing(p,b,i,j,fx,fy);
    b->F(i,j) += r*fx;
    }
}

void seastate_sflow::v_source(lexer *p, fdm2D *b)
{
    const double r = ramp(p);

    if(b->sg==nullptr)
    SLICELOOP4
    WETDRY
    b->G(i,j) += r*Gw(i,j);

    if(p->A751==2 && b->sg==nullptr)
    SLICELOOP4
    WETDRY
    {
    double fx,fy;
    vortex(p,b,i,j,fx,fy);
    b->G(i,j) += r*fy;
    }

    if(p->A770!=1 && p->A748==1)
    SLICELOOP4
    WETDRY
    {
    double fx,fy;
    mixing(p,b,i,j,fx,fy);
    b->G(i,j) += r*fy;
    }
}

void seastate_sflow::sub_source(lexer *p, fdm2D *b, slice &X, slice &Y)
{
    const double r = ramp(p);

    SLICELOOP4
    {
    X(i,j) = Y(i,j) = 0.0;

        if(p->wet[IJ]!=1)
        continue;

    double fx = 0.0, fy = 0.0;

        // the momentum of the faces is in the advective form (sflow_momentum_SI::sub_velocity), h (du/dt + u grad u) = F + J:
        // the part -u div(M) belongs to the form for hu
        if(p->A751==2)
        {
        vortex(p,b,i,j,fx,fy);
        fx += b->U(i,j)*divM(i,j);
        fy += b->V(i,j)*divM(i,j);
        }

    X(i,j) = r*(Fw(i,j) + fx);
    Y(i,j) = r*(Gw(i,j) + fy)*p->y_dir;
    }
}

void seastate_sflow::mixing(lexer *p, fdm2D *b, int ii, int jj, double &fx, double &fy)
{
    fx = fy = 0.0;

    const int q = (ii-p->imin)*p->jmax + (jj-p->jmin);
    const double u = b->U(ii,jj), v = b->V(ii,jj);

    // the depth of the stage: b->WL is that of the start of the step in every stage, the level that of the stage
    auto depth = [&](int a, int c)
    {return MAX(b->sg!=nullptr ? b->WL(a,c) : b->eta(a,c) + b->depth(a,c),0.0);};

    const double h = depth(ii,jj), nh = Vbr(ii,jj)*h;
    const bool curv = p->geo_curv==1;
    const double A = curv ? p->AREA2D[q] : p->DXN[ii+marge]*p->DYN[jj+marge];

    // the face towards cell (a,c); q0: the index of its length
    auto face = [&](int a, int c, bool x, int q0)
    {
        const int n = (a-p->imin)*p->jmax + (c-p->jmin);

        if(p->flagslice4[n]<=0 || p->wet[n]!=1)
        return;

        const double hn = depth(a,c), hm = MIN(h,hn);
        const double nu = 0.5*(nh + Vbr(a,c)*hn);

        if(!(nu>0.0))
        return;

        // length of the face over the distance of the centres; the area of the cell beyond it
        double g,An;

        if(curv)
        {
        const double l = x ? p->LEN1[q0] : p->LEN2[q0];
        An = p->AREA2D[n];
        g = l*l/(0.5*(A+An));
        }
        else
        if(x)
        {
        An = p->DXN[a+marge]*p->DYN[jj+marge];
        g = p->DYN[jj+marge]/(0.5*(p->DXN[ii+marge]+p->DXN[a+marge]));
        }
        else
        {
        An = p->DXN[ii+marge]*p->DYN[c+marge];
        g = p->DXN[ii+marge]/(0.5*(p->DYN[jj+marge]+p->DYN[c+marge]));
        }

        const double w = hm*MIN(nu*g,0.125*MIN(A,An)/p->dt)/A;
        fx += w*(b->U(a,c) - u);
        fy += w*(b->V(a,c) - v);
    };

    face(ii+1,jj,true,q);
    face(ii-1,jj,true,q-p->jmax);
    face(ii,jj+1,false,q);
    face(ii,jj-1,false,q-1);
}

void seastate_sflow::vortex(lexer *p, fdm2D *b, int ii, int jj, double &fx, double &fy)
{
    const double mx = Mx(ii,jj), my = My(ii,jj), dm = divM(ii,jj);

    fx = fy = 0.0;

    if(mx==0.0 && my==0.0 && dm==0.0)
    return;

    const int q = (ii-p->imin)*p->jmax + (jj-p->jmin);
    const double u = b->U(ii,jj), v = b->V(ii,jj);

    auto face = [&](int a, int c, slice &f, double own)
    {
        const int n = (a-p->imin)*p->jmax + (c-p->jmin);
        return (p->flagslice4[n]>0 && p->wet[n]==1) ? 0.5*(own + f(a,c)) : own;
    };

    const double ve = face(ii+1,jj,b->V,v), vw = face(ii-1,jj,b->V,v);
    const double un = face(ii,jj+1,b->U,u), us = face(ii,jj-1,b->U,u);
    double chi;

    if(p->geo_curv==1)
    {
    const double vn = face(ii,jj+1,b->V,v), vs = face(ii,jj-1,b->V,v);
    const double ue = face(ii+1,jj,b->U,u), uw = face(ii-1,jj,b->U,u);
    const int qw = q - p->jmax, qs = q - 1;

    chi = ((ve*p->SX1[q] - vw*p->SX1[qw] + vn*p->SX2[q] - vs*p->SX2[qs])
         - (ue*p->SY1[q] - uw*p->SY1[qw] + un*p->SY2[q] - us*p->SY2[qs]))/p->AREA2D[q];
    }
    else
    chi = (ve-vw)/p->DXN[ii+marge] - (un-us)/p->DYN[jj+marge];

    fx =  chi*my - u*dm;
    fy = -chi*mx - v*dm;
}

void seastate_sflow::mass_source(lexer *p, fdm2D *b, slice &K)
{
    if(p->A751!=2)
    return;

    const double r = ramp(p);

    SLICELOOP4
    WETDRY
    K(i,j) -= r*divM(i,j);
}

void seastate_sflow::ghostcells(lexer *p, fdm2D *b)
{
    if(!surfbeat() || p->origin_i!=0)
    return;

    double etag, ug, vg;

    GCSL4LOOP
    {
    i = p->gcbsl4[n][0];
    j = p->gcbsl4[n][1];

        if(p->gcbsl4[n][3]!=1 || patch_bc(p->gcbsl4[n][4]) || i!=0)
        continue;

        if(!longwave_bc(p,j,b->WL(i,j),b->eta(i,j),b->V(i,j),etag,ug,vg))
        continue;

        for(int q=1; q<=3; ++q)
        {
        b->eta(i-q,j) = etag;
        b->U(i-q,j) = ug;
        b->V(i-q,j) = vg;
        }
    }
}

void seastate_sflow::flux_bc(lexer *p, fdm2D *b, int ipol, slice &Fx)
{
    if(!surfbeat() || p->origin_i!=0)
    return;

    const double g = fabs(p->W22);

    GCSL4LOOP
    {
    i = p->gcbsl4[n][0];
    j = p->gcbsl4[n][1];

        if(p->gcbsl4[n][3]!=1 || patch_bc(p->gcbsl4[n][4]) || i!=0 || p->wet[IJ]==0)
        continue;

    const double eg = b->eta(i-1,j);
    const double wl = MAX(eg + b->depth(i-1,j), 0.0);
    const double ug = b->U(i-1,j);

        if(ipol==1)
        Fx(i-1,j) = wl*ug*ug + 0.5*g*eg*eg + g*eg*b->dfx(i-1,j);

        if(ipol==2)
        Fx(i-1,j) = wl*b->V(i-1,j)*ug;

        if(ipol==3)
        Fx(i-1,j) = wl*b->W(i-1,j)*ug;

        if(ipol==4)
        Fx(i-1,j) = wl*ug;
    }
}
