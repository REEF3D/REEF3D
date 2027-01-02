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

//  SFLOW on a device: subgrid bathymetry (A 237 1, sflow_subgrid.h) in the semi-implicit step on one Cartesian grid.  The step
//  is one of its own (sflow_momentum_SI with b->sg): the momentum on the faces, one stage for the sources, the volume of the
//  cells from the raster; its kernels are in sflow_device_sub_kernels.h.  The tables of the raster go to the device once.  The
//  eta solve (si_cg), the right-hand side, the discharges of the faces, the edges of the step (sflow_momentum_SI::device_edges)
//  and the hydraulic structures are those of the step without it.
//
//  The other modules see a depth from eta + depth: SIA_SGD holds V(eta) - eta in the place of the still water depth (dpa).

#include"sflow_device.h"
#include"sflow_device_kernels.h"
#include"sflow_device_si_kernels.h"
#include"sflow_subgrid.h"
#include"lexer.h"
#include"fdm2D.h"
#include<algorithm>
#include<chrono>
#include<cmath>
#include<cstring>

namespace
{
    double sub_now()
    {
        return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
    }
}

//  ------------------------------------------------------------------ set-up
long sflow_device::sub_bytes(int a,long w) const
{
    if(sgh==nullptr)
    return 0;

    switch(a)
    {
    case SIA_SGCI: case SIA_SGXI: case SIA_SGYI: return 6L*N*w;
    case SIA_SGCV: return 3L*sgl[0]*w;
    case SIA_SGXV: return 3L*sgl[1]*w;
    case SIA_SGYV: return 3L*sgl[2]*w;
    default: return N*w;
    }
}

//  the tables; an entry the raster has none for (the outer halo) is one level far above the water
void sflow_device::sub_ini(lexer *p,fdm2D*)
{
    const bool two=(P.mode&2)!=0;

    //  a small discharge of a film keeps its direction in single precision too (with 1e-3 of the critical flow of a film, qs of
    //  sflow_momentum_SI::face_depth, draining films lost their steps too early); the solver's round-off is larger there
    if(bits==32)
    P.sgq=1.0e-10;

    for(int d=0;d<3;++d)
    {
        const sflow_subgrid_table &t=sgh->table(d);
        const int I=SIA_SGCI+2*d, V=I+1;
        long o=0;

        for(long q=0;q<N;++q)
        for(int k=0;k<6;++k)
        set(I,6*q+k,k==2 ? 1.0 : (k==3 ? 1.0e10 : 0.0));

        set(V,0,0.0);
        set(V,1,1.0);
        set(V,2,0.0);
        ++o;

        for(int i=-1;i<nx+(d==0 ? 1 : 0);++i)
        for(int j=-1;j<ny+(d==0 ? 1 : 0);++j)
        {
            if((d==1 && j<0) || (d==2 && i<0))
            continue;

            const long q=(long)(i+3)*nj + j+3;
            const int c=sgh->entry(d,i,j), n=t.levels(c);
            const double z=t.base(c) - sgh->datum();

            set(I,6*q,(double)(o/4096));
            set(I,6*q+1,(double)(o%4096));
            set(I,6*q+2,n);
            set(I,6*q+3,z);
            set(I,6*q+4,two ? z - get(I,6*q+3) : 0.0);
            set(I,6*q+5,t.variance(c));

            for(int k=0;k<n;++k,++o)
            {
                double zk, Wk, Sk;
                t.get(c,k,zk,Wk,Sk);
                set(V,3*o,zk);
                set(V,3*o+1,Wk);
                set(V,3*o+2,Sk);
            }
        }
    }
}

//  the state of the host: level and water agree (sflow_f::ini_wl), the faces at rest until the end of the first step's faces
void sflow_device::sub_push(lexer *p,fdm2D *b)
{
    const bool two=(P.mode&2)!=0;

    for(long q=0;q<N;++q)
    {
        const int i=int(q/nj)-3, j=int(q%nj)-3;
        double eta=b->eta.V[q+qo], wl=0.0;

        if(i>=0 && i<nx && j>=0 && j<ny && p->flagslice4[q+qo]>0)
        {
            eta=std::max(eta,sgh->low(i,j));
            wl=sgh->volume(i,j,eta);
        }

        set(SFA_ETA0,q,eta);
        set(SFA_EL0,q,two ? eta - get(SFA_ETA0,q) : 0.0);
        set(SFA_ETA1,q,get(SFA_ETA0,q));
        set(SFA_EL1,q,get(SFA_EL0,q));
        set(SIA_SGW,q,wl);
        set(SIA_SGO,q,0.0);
        set(SIA_SGD,q,(wl - get(SFA_ETA0,q)) - get(SFA_EL0,q));
        set(SIA_SGM,q,std::max(sgh->emax.V[q+qo],-1.0e20));

        for(int a=SIA_SGU;a<=SIA_SGJY;++a)
        set(a,q,0.0);
    }
}

//  ------------------------------------------------------------------- edges
double sflow_device::sub_edge_u(int side,int n) const
{
    const long c=edge_q(side,n);
    return side==1 ? get(SIA_SGU,c-nj) : side==2 ? get(SIA_SGU,c) : side==3 ? get(SIA_SGV,c-1) : get(SIA_SGV,c);
}

double sflow_device::sub_edge_wl(int side,int n) const
{
    const long c=edge_q(side,n);
    return get(SIA_SGW,c) + get(SIA_SGO,c);
}

void sflow_device::sub_pull(fdm2D *b)
{
    for(int i=0;i<nx;++i)
    for(int j=0;j<ny;++j)
    {
        const long q=(long)(i+3)*nj + j+3;
        b->sg->emax.V[q+qo]=get(SIA_SGM,q);
    }
}

//  -------------------------------------------------------------------- step
//  the velocities of the faces from their discharges; E, L the level of t^n, En, Ln that of the end of the step
void sflow_device::sub_ufaces(int E,int L,int En,int Ln)
{
    {const int a[14]={SIA_QX,SIA_HX,SIA_SGKX,SIA_SGJX,SIA_D,E,L,En,Ln,SIA_SGU,SIA_SGUS,SIA_SEX,SIA_SGXI,SIA_SGXV};
     launch(SGK_XUF,a,14,ny,nx+1);}
    {const int a[14]={SIA_QY,SIA_HY,SIA_SGKY,SIA_SGJY,SIA_D,E,L,En,Ln,SIA_SGV,SIA_SGVS,SIA_SEY,SIA_SGYI,SIA_SGYV};
     launch(SGK_YUF,a,14,ny+1,nx);}
    if(sth!=nullptr)
    {const int a[11]={SIA_STF,SIA_QX,SIA_QY,En,Ln,SIA_SGXI,SIA_SGXV,SIA_SGYI,SIA_SGYV,SIA_SGU,SIA_SGV}; launch(SGK_STRUC,a,11,P.nst,1);}
}

void sflow_device::sub_step()
{
    const int E=SFA_ETA0+le, L=SFA_EL0+le, En=SFA_ETA0+1-le, Ln=SFA_EL0+1-le;
    const int W=SFA_WET0+wc, Wn=SFA_WET0+1-wc;
    const long w=bits/8;

    P.dt=lxp->dt;
    P.r=lxp->dt/std::max(lxp->dt_old,1.0e-20);
    P.first=sfirst ? 1 : 0;
    P.nb=snb;
    P.stc=P.fts=P.a=0.0;
    sguse=false;

    //  the device has been waited for (timestep, edges)
    std::memset(base+off[SIA_D],0,(size_t)(N*w));
    std::memset(base+off[SIA_SC],0,(size_t)(20*w));

    if(sth!=nullptr)
    struc_begin();

    //  1. faces at t^n
    {const int a[19]={E,L,SFA_FL,SIA_SGXI,SIA_SGXV,SIA_SGCI,SIA_KS,SIA_SGU,SFA_V,SFA_UH0,SIA_QX,SIA_HX,SIA_ALX,SIA_QXN,SIA_DPX,SIA_SEX,
                      SIA_QXO,SIA_MFX,SIA_QXA};
     launch(SGK_XFACE,a,19,ny,nx+1);}
    {const int a[19]={E,L,SFA_FL,SIA_SGYI,SIA_SGYV,SIA_SGCI,SIA_KS,SIA_SGV,SFA_U,SFA_VH0,SIA_QY,SIA_HY,SIA_ALY,SIA_QYN,SIA_DPY,SIA_SEY,
                      SIA_QYO,SIA_MFY,SIA_QYA};
     launch(SGK_YFACE,a,19,ny+1,nx);}

    if(sth!=nullptr)
    struc_faces();

    if(sfirst)
    sub_ufaces(E,L,E,L);

    //  2. sources of the cells, velocities of the faces after the advection
    //  (A 212 changes the momentum of the cells only, which the faces replace: they have the viscosity themselves)
    {const int a[12]={E,L,W,SFA_UH0,SFA_VH0,SFA_FC,SIA_SGW,SIA_SGO,SIA_SGCI,SIA_SGCV,SFA_UH2,SFA_VH2};
     launch(SGK_SRC,a,12,ny,nx);}
    {const int a[11]={SIA_SGU,SIA_HX,SIA_QX,SIA_QY,SIA_SGW,SIA_SGO,SFA_FL,SIA_DPX,SFA_RDY,SIA_SGUS,tdf ? TUA_NUT : SFA_DEP};
     launch(SGK_XVEL,a,11,ny,nx);}
    {const int a[11]={SIA_SGV,SIA_HY,SIA_QY,SIA_QX,SIA_SGW,SIA_SGO,SFA_FL,SIA_DPY,SFA_RDX,SIA_SGVS,tdf ? TUA_NUT : SFA_DEP};
     launch(SGK_YVEL,a,11,ny,nx);}

    //  3. the eta system
    {const int a[25]={E,L,SIA_SGUS,SFA_UH2,SIA_HX,SIA_ALX,SIA_QX,SFA_DEP,SIA_SGW,W,SFA_FL,SIA_SGXI,SIA_SGCI,SIA_QXE,SIA_AX,SIA_AXS,
                      SIA_SGKX,SIA_SGJX,SFA_RDX,SFA_RDY,SIA_DPX,SIA_SEX,SIA_SGU,SIA_QX,SIA_SGO};
     launch(SGK_XASM,a,25,ny,nx+1);}
    {const int a[25]={E,L,SIA_SGVS,SFA_VH2,SIA_HY,SIA_ALY,SIA_QY,SFA_DEP,SIA_SGW,W,SFA_FL,SIA_SGYI,SIA_SGCI,SIA_QYE,SIA_AY,SIA_AYS,
                      SIA_SGKY,SIA_SGJY,SFA_RDX,SFA_RDY,SIA_DPY,SIA_SEY,SIA_SGV,SIA_QY,SIA_SGO};
     launch(SGK_YASM,a,25,ny+1,nx);}
    {const int a[18]={E,L,SIA_QXE,SIA_QYE,SIA_QXN,SIA_QYN,SIA_AX,SIA_AY,SIA_R1,SIA_RR1,SIA_BD,SFA_RDX,SFA_RDY,SIA_SEX,SIA_SEY,SFA_MET,SFA_FC,SFA_HSR};
     launch(SIK_RHS,a,18,ny,nx);}

    if(sth!=nullptr)
    struc_solve();
    else
    sub_solve();

    //  4. the discharges, the water and the level of the cells, the velocities
    {const int a[9]={E,L,SIA_D,SIA_HX,SIA_QXE,SIA_AX,SIA_QX,SIA_SEX,NHA_QNX}; launch(SIK_XQNEW,a,9,ny,nx+1);}
    {const int a[9]={E,L,SIA_D,SIA_HY,SIA_QYE,SIA_AY,SIA_QY,SIA_SEY,NHA_QNY}; launch(SIK_YQNEW,a,9,ny+1,nx);}
    {const int a[22]={E,L,SIA_QX,SIA_QY,SIA_QXN,SIA_QYN,En,Ln,SFA_EL2,SFA_RDX,SFA_RDY,sth!=nullptr ? SIA_STQ : SFA_FC,SIA_SGO,SIA_SGW,SIA_SGD,
                      SIA_SGM,SIA_SGCI,SIA_SGCV,SFA_FL,W,Wn,SFA_HSR};
     launch(SGK_ETA,a,22,ny,nx);}
    if(sth!=nullptr)
    {const int a[4]={SIA_STF,SIA_STV,SIA_QX,SIA_QY}; launch(SIK_STRUC_Q,a,4,P.nst,1);}

    P.first=0;
    sub_ufaces(E,L,En,Ln);
    {const int a[13]={W,SIA_QX,SIA_QY,SIA_SGJX,SIA_SGJY,SIA_SGU,SIA_SGV,SIA_HX,SIA_HY,SFA_UH0,SFA_VH0,SFA_U,SFA_V};
     launch(SGK_CELL,a,13,ny,nx);}

    le=1-le;
    sfirst=false;
}

//  sflow_subgrid::solve: the volume of the cells linearised at the level of the last iterate; it is convex and piecewise linear,
//  the iterates fall from the second one on to the solution
void sflow_device::sub_solve()
{
    const int E=SFA_ETA0+le, L=SFA_EL0+le;
    //  (the second and later solves of a step, for the discharges of hydraulic structures: the tolerance of the first one)
    double rr0=sguse ? sgr0 : -1.0;

    swd=0;
    sdry=0;
    sisl=0;
    siter=0;
    ssing=false;

    for(int it=0;it<sflow_subgrid::ITMAX;++it)
    {
        si_level(0);
        {const int a[17]={E,L,SIA_R1,SIA_BD,SIA_SGO,SIA_PW,SIA_PW0,SIA_D,SIA_AXS,SIA_AYS,SIA_R,SIA_RR,SFA_RDX,SFA_RDY,SIA_SGCI,SIA_SGCV,SFA_FL};
         launch(SGK_ROWS,a,17,ny,nx);}
        si_levels();

        auto counts=[&]()
        {
            si_level(0);
            {const int a[10]={E,L,SIA_PW,SIA_PW0,SIA_D,SIA_SGCI,SIA_SGCV,SFA_FL,SIA_PART1,SIA_PART2}; launch(SGK_COUNT,a,10,snb,nx);}
            si_sums(SIA_PART1,SIA_ROW1,16);
            si_sums(SIA_PART2,SIA_ROW2,17);
        };

        auto sync=[&]()
        {
            const double t0=sub_now();
            const bool good=be->sync(fail);
            twait+=sub_now()-t0;
            ++nsync;
            return good;
        };

        //  the counts are queued behind the solve, one wait serves both (si_solve)
        bool counted=false, good=true;

        if(nhgs)
        {
            si_cg(rr0,1);
            counts();
            sgood=good=sync();

            const double rr=get(SIA_SC,1), r0=get(SIA_SC,6);
            counted=sgood && std::isfinite(rr) && std::isfinite(r0) && !(rr>stol*stol*r0);
            si_cg(rr0,2);
        }
        else
        si_cg(rr0);

        ++swd;

        if(!counted)
        {
            counts();
            good=sync();
        }

        sdry=(long)(get(SIA_SC,17) + 0.5);

        if(!good || !(get(SIA_SC,16)>0.5))
        break;
    }

    sgr0=rr0;
}
