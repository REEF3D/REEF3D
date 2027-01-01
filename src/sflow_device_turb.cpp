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

#include"sflow_device.h"
#include"sflow_device_si_kernels.h"
#include"sflow_curv.h"
#include"lexer.h"
#include"fdm2D.h"
#include<algorithm>
#include<cmath>

//  Turbulence models of SFLOW on the device (A 260 1 k-epsilon, 2 k-omega, 3 Prandtl, 4 parabolic; the CPU: sflow_turb_ke_IM1,
//  sflow_turb_kw_IM1, sflow_turb_prandtl, sflow_turb_parabolic) and the horizontal diffusion of the momentum with their eddy
//  viscosity (A 212 1 explicit, 2 implicit; sflow_ediff, sflow_idiff), on the Cartesian and the curvilinear grid.  The
//  kernels are in sflow_device_turb_kernels.h.
//
//  The models run as in sflow_f::start: after the last stage, with its velocities and wet flags, before the bed update and
//  the wetting and drying sweep.  Nothing comes back to the host between two outputs but the largest viscosity (the time step
//  with A 212 1, the sweeps of the implicit diffusion) and two numbers for the solves of the next step.
//
//  The implicit rows of k and eps (omega) are solved by red-black Gauss-Seidel.  Off the diagonal they have the transport t
//  into the cell, on it t, the sink and 1/dt: with x = t/(sink + 1/dt) a sweep takes the error down by (x/(1+x))^2, and x of
//  the last step (with a margin) gives the number of sweeps, without a wait.

namespace
{
    //  the rows of a launch of the red-black sweeps
    inline int half(int n) {return (n+1)/2;}
}

long sflow_device::tubytes(int a,long w) const
{
    if(!tdf)
    return 0;

    const bool ke=(tum==1 || tum==2);

    switch(a)
    {
    case TUA_NUT: return N*w;
    case TUA_GR: return 4L*N*w;
    case TUA_CN: return 16*w;
    case TUA_DP: return (long)(ni+nj)*w;
    case TUA_RED: return 4L*nx*nb*w;
    case TUA_RW: return (long)(nx+1)*w;
    case TUA_CO: return ke ? 4L*N*w : w;
    case TUA_SK: case TUA_SE: return (ke && xnh) ? N*w : w;
    case TUA_SN: return xnh ? N*w : w;
    default: return (ke || a==TUA_RK || a==TUA_E) ? N*w : w;
    }
}

void sflow_device::tu_ini(lexer *p,fdm2D *b)
{
    const int mg=increment::marge;

    P.nu=p->W2;
    P.tu=tum;
    P.tud=0;
    P.tup=0;

    if(!si)
    {
        for(int n=0;n<ni;++n) set(SIA_DPX,n,p->DXP[std::min(std::max(n-3,-3),nx+2)+io+mg]);
        for(int n=0;n<nj;++n) set(SIA_DPY,n,p->DYP[std::min(std::max(n-3,-3),ny+2)+mg]);
    }

    for(int n=0;n<ni;++n) set(TUA_DP,n,get(SIA_DPX,n));
    for(int n=0;n<nj;++n) set(TUA_DP,ni+n,get(SIA_DPY,n));

    const double c[16]={p->cmu,1.44,1.92,p->A264,tum==1 ? 1.0 : 2.0,tum==1 ? 1.3 : 2.0,tum==1 ? p->A263 : p->T31,
                        5.0/9.0,3.0/40.0,0.0001*p->W2,0.4*p->A261,p->A262,0.0,0.0,0.0,0.0};
    for(int k=0;k<16;++k) set(TUA_CN,k,c[k]);

    for(long q=0;q<4L*N;++q) set(TUA_GR,q,0.0);

    if(p->geo_curv==1)
    {
        curv_cg(p);

        for(long q=0;q<4L*N;++q) set(XNA_KV,q,0.0);

        for(int i=-2;i<nx+2;++i)
        for(int j=-2;j<ny+2;++j)
        {
            const long q=(long)(i+3)*nj + j+3;
            double kx,ky;
            sflow_curv::kvec(p,1,i+io,j,kx,ky);
            set(XNA_KV,4*q,std::isfinite(kx) ? kx : 0.0);
            set(XNA_KV,4*q+1,std::isfinite(ky) ? ky : 0.0);
            sflow_curv::kvec(p,2,i+io,j,kx,ky);
            set(XNA_KV,4*q+2,std::isfinite(kx) ? kx : 0.0);
            set(XNA_KV,4*q+3,std::isfinite(ky) ? ky : 0.0);
        }

        //  the largest sum of L/(A dn) (1 + n_c^2) over the faces of a cell: the implicit diffusion over the viscosity
        tgeo=0.0;
        for(int i=0;i<nx;++i)
        for(int j=0;j<ny;++j)
        {
            double su=0.0, sv=0.0;
            const double A=sflow_curv::area(p,i+io,j);

            for(int d=0;d<4;++d)
            {
                const int dir=(d<2) ? 1 : 2, fi=i+io-(d==1 ? 1 : 0), fj=j-(d==3 ? 1 : 0);
                double nx1,ny1,len;
                sflow_curv::normal(p,dir,fi,fj,nx1,ny1,len);
                const double g=len/(A*sflow_curv::dnorm(p,dir,fi,fj));
                su+=std::isfinite(g) ? g*(1.0 + nx1*nx1) : 0.0;
                sv+=std::isfinite(g) ? g*(1.0 + ny1*ny1) : 0.0;
            }

            tgeo=std::max(tgeo,std::max(su,sv));
        }
    }

    if(dexp || xdf || idiff)
    for(long q=0;q<N;++q)
    {
        set(SIA_DF0,q,0.0);
        set(SIA_DF1,q,0.0);
        set(SIA_UHD,q,0.0);
        set(SIA_VHD,q,0.0);
    }

    //  no reduction yet (tu_begin)
    set(TUA_RED,2,-1.0);
    set(TUA_RW,0,1.0);
}

void sflow_device::turb_get(long q,double &k,double &e,double &nut) const
{
    const bool ke=(tum==1 || tum==2);
    k=ke ? get(TUA_K,q-qo) : 0.0;
    e=ke ? get(TUA_E,q-qo) : 0.0;
    nut=get(TUA_NUT,q-qo);
}

void sflow_device::turb_set(long q,double k,double e,double nut)
{
    if(tum==1 || tum==2)
    {
        set(TUA_K,q-qo,k);
        set(TUA_E,q-qo,e);
    }
    set(TUA_NUT,q-qo,nut);
}

//  the start of a step, the device idle (before its time step is set): the reductions of the last one
void sflow_device::tu_begin()
{
    if(!tdf)
    return;

    tvm=0.0;
    tdt=P.dt;

    //  the first step: the viscosity of the host's fields
    if(get(TUA_RED,2)<0.0)
    {
        for(long q=0;q<N;++q) tvm=std::max(tvm,get(TUA_NUT,q));
        tvm+=P.nu + P.nub;
        ttr=-1.0;
        trw=1.0;
        return;
    }

    ttr=0.0;
    for(long r=0;r<(long)nx*nb;++r)
    {
        tvm=std::max(tvm,get(TUA_RED,4*r));
        ttr=std::max(ttr,get(TUA_RED,4*r+2));
    }
    tvm+=P.nub;
    trw=get(TUA_RW,0);
}

void sflow_device::tu_grad(int W)
{
    const int a[8]={SFA_U,SFA_V,W,SFA_FL,SIA_DPX,SIA_DPY,P.curv!=0 ? SIA_CG : SIA_DPX,TUA_GR};
    launch(TUK_GRAD,a,8,ny+2,nx+2);
}

//  A 212 1: the components c0..c1 of the stage momenta uhs, vhs with the diffusion of the stage into SIA_UHD, SIA_VHD; A 212 2
//  on the curvilinear grid: the row of the component c0 = c1 (diffusion)
void sflow_device::tu_diffusion(int E,int L,int W,int uhs,int vhs,int c0,int c1,int wv)
{
    const int V=(wv>=0) ? wv : SFA_V, BR=brk>0 ? XNA_BRK : SFA_FL;
    const bool cu=(P.curv!=0);

    //  the gradients of the cells; the algebraic viscosity of the stage (sflow_ediff::algebraic_eddyv)
    if(dexp && cu && c0<3)
    {
        tu_grad(W);

        if(town)
        {
            P.tud=1;
            const int a[17]={E,L,SFA_DEP,W,SFA_FL,SFA_U,SFA_V,SFA_RDX,SFA_RDY,SIA_DPX,SIA_DPY,SFA_KS2,TUA_GR,TUA_CN,TUA_NUT,
                              SFA_EDX,SFA_EDY};
            launch(TUK_ALG,a,17,ny+2,nx+2);
            P.tud=0;
        }
    }

    if(dexp && cu && c0<3)
    {
        const int a[17]={E,L,SFA_DEP,W,SFA_FL,SFA_U,SFA_V,TUA_GR,SFA_MET,SIA_CG,XNA_KV,TUA_NUT,BR,uhs,vhs,SIA_UHD,SIA_VHD};
        launch(TUK_DCURV,a,17,ny,nx);
        return;
    }

    for(int c=c0;c<=c1;++c)
    {
        const int mh=(c==2) ? vhs : uhs, md=(c==2) ? SIA_VHD : SIA_UHD;
        P.dc=c;

        if(dexp && !cu)
        {
            const int a[15]={E,L,SFA_DEP,W,SFA_FL,SFA_U,V,SFA_RDX,SFA_RDY,SIA_DPX,SIA_DPY,TUA_NUT,BR,mh,md};
            launch(TUK_DEXP,a,15,ny,nx);
            continue;
        }

        P.tud=dexp ? 3 : 0;
        const int a[21]={E,L,SFA_DEP,W,SFA_FL,SFA_U,V,TUA_GR,SFA_MET,SIA_CG,XNA_KV,TUA_NUT,BR,
                         SIA_DCE,SIA_DCW,SIA_DCN,SIA_DCS,SIA_DDG,dexp ? md : SIA_DRH,SIA_DF0,mh};
        launch(TUK_DCSET,a,21,ny,nx);
        P.tud=0;
    }

    P.dc=0;
}

//  the red-black sweeps for the rows of k (c 1) or eps, omega (c 2)
void sflow_device::tu_solve(int c)
{
    const int f=(c==1) ? TUA_K : TUA_E;

    for(int k=0;k<tusw;++k)
    for(int col=0;col<2;++col)
    {
        P.col=col;
        const int a[5]={TUA_CO,TUA_DG,TUA_RH,TUA_RW,f};
        launch(TUK_RB,a,5,half(ny),nx);
    }
    P.col=0;
}

//  the turbulence of the step: the level E, L, the wet flags W and the velocities of its end
void sflow_device::tu_step(int E,int L,int W)
{
    if(tum==0 || town)
    return;

    //  the semi-implicit step: the ghost velocities of the open edges for the faces there (the explicit one has them)
    if(si && anyopen)
    {
        P.pass=2;
        {const int a[10]={E,L,SFA_UH0,SFA_VH0,SFA_U,SFA_V,SFA_DEP,SFA_EDX,SFA_MET,SFA_WET0+wc}; launch(SFK_WALLX,a,10);}
        {const int a[10]={E,L,SFA_UH0,SFA_VH0,SFA_U,SFA_V,SFA_DEP,SFA_EDY,SFA_MET,SFA_WET0+wc}; launch(SFK_WALLY,a,10);}
        P.pass=0;
    }

    const bool cu=(P.curv!=0);
    if(cu && tum<=3)
    tu_grad(W);

    if(tum>=3)
    {
        const int a[17]={E,L,SFA_DEP,W,SFA_FL,SFA_U,SFA_V,SFA_RDX,SFA_RDY,SIA_DPX,SIA_DPY,SFA_KS2,TUA_GR,TUA_CN,TUA_NUT,
                              SFA_EDX,SFA_EDY};
        launch(TUK_ALG,a,17,ny+2,nx+2);
        return;
    }

    {const int a[25]={E,L,SFA_DEP,W,SFA_FL,SFA_U,SFA_V,SFA_RDX,SFA_RDY,SIA_DPX,SIA_DPY,SFA_KS2,TUA_GR,TUA_CN,TUA_NUT,
                      TUA_K,TUA_E,TUA_KN,TUA_EN,TUA_PK,TUA_SS,TUA_US,TUA_CF,SFA_EDX,SFA_EDY};
     launch(TUK_SRC,a,25,ny,nx);}

    //  k-eps: the second pass where the sinks are large over the step (rw in the kernel); not queued if they were far
    //  below that in the last step (scaled with the time steps)
    const double dr=std::max(P.dt/std::max(tdt,1.0e-20),1.0);
    const int np=(tum==2 || ttr<0.0 || get(TUA_CN,15)<10.0 || dr>1.5 || dr*trw>0.05) ? 2 : 1;
    const double eps=(bits==64) ? 1.0e-12 : 1.0e-7;

    auto row=[&](int c)
    {
        const int f=(c==1) ? TUA_K : TUA_E, g=(c==1) ? TUA_E : TUA_K, fn=(c==1) ? TUA_KN : TUA_EN;
        P.dc=c;
        const int a[26]={f,g,fn,SFA_U,SFA_V,TUA_NUT,TUA_RK,TUA_PK,TUA_US,TUA_CF,E,L,SFA_DEP,W,SFA_FL,SFA_RDX,SFA_RDY,SFA_MET,
                         cu ? SIA_CG : TUA_DP,TUA_CN,TUA_RW,TUA_CO,TUA_DG,TUA_RH,SFA_EDX,SFA_EDY};
        launch(TUK_ROW,a,26,ny,nx);
        P.dc=0;
    };

    //  the sweeps of a solve
    auto sweeps=[&](double x)
    {
        const double r=x/(1.0 + x);
        tusw=(r>1.0e-6) ? std::min(std::max((int)ceil(log(eps)/(2.0*log(r))),2),400) : 2;
    };

    //  the first steps of a run, and a time step that grew by more than half: the transport of the rows of this step, with a
    //  wait (its count in the constants: a restart from a checkpoint goes on as the run it continues)
    const double ns=get(TUA_CN,15);
    if(ns<10.0)
    set(TUA_CN,15,ns+1.0);
    const bool look=(ttr<0.0 || ns<10.0 || dr>1.5);

    if(!look)
    sweeps(1.2*dr*ttr);

    tupn=np;

    for(int pass=0;pass<np;++pass)
    {
        if(tum==1)
        {
            {const int a[3]={TUA_K,TUA_E,TUA_RK}; launch(TUK_RATE,a,3,ny,nx);}

            if(pass==0)
            {
                {const int a[5]={TUA_RK,W,SFA_FL,TUA_CN,TUA_RW}; launch(TUK_RMAX1,a,5,nx,1);}
                {const int a[1]={TUA_RW}; launch(TUK_RMAX2,a,1,1,1);}
            }

            P.tup=pass;
        }

        const int first=(tum==1) ? 1 : 2;
        row(first);

        if(look && pass==0)
        {
            tu_reduce(W);
            wait();
            double x=0.0;
            for(long r=0;r<(long)nx*nb;++r) x=std::max(x,get(TUA_RED,4*r+2));
            sweeps(1.3*x);
        }

        tu_solve(first);
        row(3-first);
        tu_solve(3-first);
    }

    P.tup=0;

    {const int a[7]={W,SFA_FL,TUA_SS,TUA_CN,TUA_K,TUA_E,TUA_NUT}; launch(TUK_VISC,a,7,ny,nx);}
}

void sflow_device::tu_reduce(int W)
{
    const int a[12]={TUA_NUT,W,SFA_FL,brk>0 ? XNA_BRK : SFA_FL,SFA_RDX,SFA_RDY,SFA_MET,(tum==1 || tum==2) ? TUA_CO : TUA_NUT,TUA_RK,TUA_E,
                     TUA_CN,TUA_RED};
    launch(TUK_RED,a,12,nb,nx);
}

//  after the wait of the time step: the largest viscosity, 0.2/(nu (1/dx^2 + 1/dy^2)) (A 212 1)
double sflow_device::tu_dtv(lexer *p)
{
    double vm=0.0, vl=0.0;

    for(long r=0;r<(long)nx*nb;++r)
    {
        vm=std::max(vm,get(TUA_RED,4*r));
        vl=std::max(vl,get(TUA_RED,4*r+1));
    }

    p->viscmax=vm;
    return 0.2/(vl + 1.0e-20);
}
