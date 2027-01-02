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

#include"sflow_device.h"
#include"sflow_curv.h"
#include"sflow_momentum_SI.h"
#include"sflow_timestep_SI.h"
#include"sflow_device_si_kernels.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"hydro_sflow.h"
#include<algorithm>
#include<chrono>
#include<cmath>
#include<cstdlib>
#include<cstring>

//  SFLOW on a device (N 60): the semi-implicit step A 210 11 (sflow_momentum_SI::step_single, hydrostatic) with
//  the kernels of sflow_device_si_kernels.h.  The eta system is solved on the device for the increment of the
//  level (conjugate gradients, a V(1,1) cycle as preconditioner); the host waits only where it tests the residual.

namespace
{
    double si_now()
    {
        return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
    }
}

void sflow_device::launch(int k,const int *a,int na,int gx,int gy)
{
    sfl_launch L;
    L.k=k;
    L.na=na;
    L.gx=gx;
    L.gy=gy;
    for(int n=0;n<na;++n) L.a[n]=a[n];
    counted_launch(L);
}

//  a kernel of one group of gx work items (sfl_launch::one; the host runs it as one)
void sflow_device::launch_one(int k,const int *a,int na,int gx)
{
    sfl_launch L;
    L.k=k;
    L.na=na;
    L.gx=gx;
    L.gy=1;
    L.one=1;
    for(int n=0;n<na;++n) L.a[n]=a[n];
    counted_launch(L);
}

//  array k of level l of the eta solve: 0, 1 couplings, 2 reaction, 3 diagonal, 4 solution, 5 right-hand side
int sflow_device::si_la(int l,int k) const
{
    static const int l0[6]={SIA_AXS,SIA_AYS,SIA_RR,SIA_DG,SIA_Z,SIA_R};
    return l==0 ? l0[k] : NHA_N + 6*(l-1) + k;
}

void sflow_device::si_level(int l)
{
    P.lx=slx[l];
    P.ly=sly[l];
    P.lg=(l==0) ? 3 : 1;
    P.lj=sly[l] + 2*P.lg;
}

//  ------------------------------------------------------------------ set-up
//  curvilinear grid (sflow_momentum_SI: fdn, sflow_curv::grad5): the normal distances of the faces of the cells and the
//  Jacobian of the gradient of the cells, 7 numbers per cell (SIA_CG; the semi-implicit step and the non-hydrostatic
//  pressure of the explicit step)
void sflow_device::curv_cg(lexer *p)
{
    if(p->geo_curv!=1)
    return;

    const int jm=p->jmax;
    auto xc=[&](long q){return p->XC2D[q+qo];};
    auto yc=[&](long q){return p->YC2D[q+qo];};

    for(int i=-2;i<nx+2;++i)
    for(int j=-2;j<ny+2;++j)
    {
        const long q=(long)(i+3)*nj + j+3;
        const double d1=sflow_curv::dnorm(p,1,i+io,j), d2=sflow_curv::dnorm(p,2,i+io,j);
        const double xe=xc(q+jm) - xc(q-jm), ye=yc(q+jm) - yc(q-jm);
        const double xn=xc(q+1) - xc(q-1), yn=yc(q+1) - yc(q-1);

        set(SIA_CG,7*q,d1>1.0e-12 ? d1 : 1.0e-12);
        set(SIA_CG,7*q+1,d2>1.0e-12 ? d2 : 1.0e-12);
        set(SIA_CG,7*q+2,xe);
        set(SIA_CG,7*q+3,ye);
        set(SIA_CG,7*q+4,xn);
        set(SIA_CG,7*q+5,yn);
        set(SIA_CG,7*q+6,xe*yn - ye*xn);
    }
}

void sflow_device::si_ini(lexer *p,fdm2D *b)
{
    const int mg=increment::marge;

    P.th=p->A227;
    P.a232=p->A232;
    P.adis=sflow_momentum_SI::dissipation_on(p);
    P.dw=(p->A221==2) ? 1 : 0;
    P.nb=snb;

    //  fourth-order operators: uniform spacing of the direction (sflow_momentum_SI::ho_begin)
    double ux=0.0, uy=0.0;
    for(int q=0;q<nx;++q) ux=std::max(ux,fabs(p->DXN[q+io+mg] - p->DXN[io+mg])/p->DXN[io+mg]);
    for(int q=0;q<ny;++q) uy=std::max(uy,fabs(p->DYN[q+mg] - p->DYN[mg])/p->DYN[mg]);
    //  not with the ship pressure (X 10 3), as the CPU
    P.hox=(ux<1.0e-8 && p->X10!=3 && p->geo_curv!=1) ? 1 : 0;
    P.hoy=(uy<1.0e-8 && p->j_dir==1 && p->X10!=3 && p->geo_curv!=1) ? 1 : 0;

    curv_cg(p);
    P.ship=(p->X10==3) ? 1 : 0;
    P.nu=p->W2;

    //  the sheets of REEF3D::HYDRO: no fourth-order operators (sflow_momentum_SI_ho.cpp), A 210 12/13 without the wall sides
    //  and, hydrostatic, without time levels (sflow_momentum_SI: tl12, tlev)
    if(P.sht!=0)
    {
        P.hox=P.hoy=0;
        P.nwl=(p->A210!=1) ? 1 : 0;
        P.tlv=(nh || p->A210==1) ? 1 : 0;
    }

    if(idiff)
    for(long q=0;q<N;++q)
    {
        set(SIA_DF0,q,0.0);
        set(SIA_DF1,q,0.0);
    }

    for(long q=0;q<N;++q) set(SIA_SPS,q,0.0);

    if(shn_on)
    for(long q=0;q<N;++q) set(SIA_SPN,q,0.0);

    for(int n=0;n<ni;++n) set(SIA_DPX,n,p->DXP[n-3+io+mg]);
    for(int n=0;n<nj;++n) set(SIA_DPY,n,p->DYP[n-3+mg]);

    //  every edge a wall until the host sets it
    for(int side=1;side<=4;++side)
    for(int n=0;n<edge_cells(side);++n)
    {
        double e[14]={0.0,0.0,0.0,0.0,0.0,1.0,0.0,0.0,0.0,0.0,0.0,0.0,1.0,0.0};
        si_edge_set(side,n,e);
    }

    for(long q=0;q<N;++q) set(SIA_WLO,q,-1.0);

    //  tolerance of the eta solve: single precision reaches about 1e-5 of the first residual of the increment
    stol=(bits==32) ? 1.0e-5 : 1.0e-12;
    if(const char *e=getenv("REEF3D_SFLOW_DEVICE_SITOL"))
    stol=atof(e);

    //  the predictor: one step (A 210 11) or SSP-RK2/3 (A 210 12/13) with the stage state of fast flow (A 236)
    srk=(p->A210==1) ? 1 : ((p->A210==2) ? 2 : 3);
    P.fast=(srk>1 && p->A236>=1) ? p->A236 : 0;
    P.thg=sflow_momentum_SI::thg_on(p) ? (srk==1 ? 1 : 2) : 0;

    //  sflow_timestep_SI: factor of the advective limit (in fast flow the limit of the stage state), gravity wave
    //  Courant number or the cap in seconds
    P.ff=(p->A235>0.0) ? 2.0*p->N47/p->A235 : ((srk==1) ? 2.5 : 1.0);
    const double lim=sflow_timestep_SI::fast_limit(p);
    P.ffm=lim>0.0 ? 2.0*p->N47/lim : 0.0;
    wavecr=(p->A228<0.0) ? -p->A228 : 10.0;
    dtcap=(p->A228>0.0) ? p->A228 : 0.0;

    //  wetting and drying iteration of the eta system (A 229; si_eta2D::solve_wetdry)
    wdmax=hydro_sflow::wdpass(p);

    //  A 233 1 (sflow_momentum_SI::eta_guess): the hydrostatic eta solve starts from the level extrapolated from the
    //  last two steps.  The solver itself is the device's own with or without it
    sguess=(p->A233==1 && !nh);
    sguse=false;

    le=0;
    sfirst=true;

    nh_ini(p);

    if(sgh!=nullptr)
    sub_ini(p,b);
}

//  the state of the host; a cell with no more than the film is dry, its level at the bed (si_restore)
void sflow_device::si_push(lexer *p,fdm2D *b)
{
    const bool two=(P.mode&2)!=0;

    for(long q=0;q<N;++q)
    {
        const double dd=get(SFA_DEP,q);
        double eta=b->eta.V[q+qo];

        //  (with the sheets of REEF3D::HYDRO the film stays, its wetting criterion, with the depth as the device holds it)
        const double wl=eta + b->depth.V[q+qo];
        if(wl <= p->A244 + 1.0e-6 && (P.sht==0 || sgh==nullptr))
        eta=(P.sht!=0 ? wl : 0.0) - dd;

        set(SFA_ETA0,q,eta);
        set(SFA_EL0,q,two ? eta - get(SFA_ETA0,q) : 0.0);
        set(SFA_ETA1,q,get(SFA_ETA0,q));
        set(SFA_EL1,q,get(SFA_EL0,q));
        set(SIA_KS,2*q,std::max(b->ks.V[q+qo],0.0));
        set(SIA_KS,2*q+1,get(SFA_KS2,2*q+1));     // waves (waves_set)

        if(P.vg>0)
        for(int k=0;k<3;++k)
        set(SIA_KS,P.vg+3*q+k,get(SFA_KS2,P.vg+3*q+k));
    }

    if(nh)
    nh_push(p,b);

    if(sgh!=nullptr)
    sub_push(p,b);

    le=0;
    sfirst=true;
}

//  ------------------------------------------------------------------- edges
void sflow_device::si_edge_get(int side,int n,double &eta,double &wl,double &u,double &v,double &uh,double &vh,int &wet,double &q) const
{
    const long c=edge_q(side,n);
    const int E=SFA_ETA0+le, L=SFA_EL0+le;

    eta=get(E,c) + get(L,c);
    wl=std::max((get(E,c) + get(SFA_DEP,c)) + get(L,c),0.0);
    u=get(SFA_U,c);
    v=get(SFA_V,c);
    uh=get(SFA_UH0,c);
    vh=get(SFA_VH0,c);
    wet=((const unsigned char*)(base+off[SFA_WET0+wc]))[c];
    if(sgh!=nullptr)
    wl=sub_edge_wl(side,n);
    if(wet==0)
    u=v=uh=vh=0.0;
    q=side==1 ? get(SIA_QX,c-nj) : side==2 ? get(SIA_QX,c) : side==3 ? get(SIA_QY,c-1) : get(SIA_QY,c);
}

double sflow_device::si_edge_q(int side,int n) const
{
    const long c=edge_q(side,n);
    return side==1 ? get(SIA_QX,c-nj) : side==2 ? get(SIA_QX,c) : side==3 ? get(SIA_QY,c-1) : get(SIA_QY,c);
}

void sflow_device::si_edge_set(int side,int n,const double *e)
{
    const int a=side<=2 ? SIA_SEX : SIA_SEY;
    const long m=edge_cells(side);
    const long sd=(side-1)%2;

    for(int k=0;k<14;++k)
    set(a,(14*sd + k)*m + n,e[k]);
}

//  ---------------------------------------------------------------- eta solve
void sflow_device::si_half(int l,int col)
{
    si_level(l);
    P.col=col;
    const int a[5]={si_la(l,4),si_la(l,5),si_la(l,0),si_la(l,1),si_la(l,3)};
    launch(SIK_SMOOTH,a,5,sly[l],(slx[l]+1)/2);
}

//  z = M^-1 r: one V(1,1) cycle, red-black before and black-red after the coarse level.  The coarse levels from the first
//  one (not level 0) of at most cmax cells on, up to four of them, in one launch of one group of work items
//  (sil_coarse, the same operations): each launch on the device costs a few microseconds however small its level, and
//  the coarse levels had most of the launches of a step (REEF3D_SFLOW_DEVICE_CFUSE 0: as before)
void sflow_device::si_vcycle()
{
    const int L=(int)slx.size();
    const int nc=4;

    int l0=L;
    if(cfuse)
    for(int l=1;l<L;++l)
    if((long)slx[l]*sly[l]<=cmax)
    {
        l0=std::max(l,L-4);
        break;
    }

    for(int l=0;l<L;++l)
    {
        if(l==l0)
        {
            si_level(l0);
            P.nlv=L-l0;
            int a[20];
            for(int k=0;k<4;++k)
            {
                const int lk=std::min(l0+k,L-1);
                a[5*k]=si_la(lk,4); a[5*k+1]=si_la(lk,5); a[5*k+2]=si_la(lk,0); a[5*k+3]=si_la(lk,1); a[5*k+4]=si_la(lk,3);
            }
            launch_one(SIK_COARSE,a,20,1024);
            P.nlv=0;
            break;
        }

        si_level(l);
        P.col=0;
        //  mb_fuse: sil_smooth0 and the half sweep of colour 1 in one launch (sil_smooth01, the same numbers)
        if(xfuse)
        {const int a[5]={si_la(l,4),si_la(l,5),si_la(l,0),si_la(l,1),si_la(l,3)}; launch(SIK_SMOOTH01,a,5,sly[l],slx[l]);}
        else
        {
        {const int a[3]={si_la(l,4),si_la(l,5),si_la(l,3)}; launch(SIK_SMOOTH0,a,3,sly[l],slx[l]);}
        si_half(l,1);
        }

        if(l==L-1)
        {
            for(int s=1;s<nc;++s){si_half(l,0); si_half(l,1);}
            for(int s=0;s<nc;++s){si_half(l,1); si_half(l,0);}
            break;
        }

        si_level(l+1);
        P.j2=sly[l] + (l==0 ? 6 : 2);
        P.g2=(l==0) ? 3 : 1;
        const int a[6]={si_la(l,4),si_la(l,5),si_la(l,0),si_la(l,1),si_la(l,3),si_la(l+1,5)};
        launch(SIK_RESREST,a,6,sly[l+1],slx[l+1]);
    }

    for(int l=(l0<L ? l0-1 : L-2);l>=0;--l)
    {
        si_level(l);
        P.j2=sly[l+1] + 2;
        P.g2=1;
        {const int a[2]={si_la(l+1,4),si_la(l,4)}; launch(SIK_PROLONG,a,2,sly[l],slx[l]);}
        si_half(l,1);
        si_half(l,0);
    }

    si_level(0);
}

//  the ghost velocities of the solids inside the grid: a work item per copy, or the list in its order in one
void sflow_device::solid_ghosts()
{
    if(gpar)
    {const int a[4]={SIA_GT,SFA_U,SFA_V,SIA_GN}; launch(SIK_SGHOSTP,a,4,ngt,1);}
    else
    {const int a[4]={SIA_GL,SFA_U,SFA_V,SIA_GN}; launch(SIK_SGHOST,a,4,1,1);}
}

void sflow_device::si_sums(int part,int row,int slot)
{
    si_level(0);
    P.slot=slot;

    //  the three launches in one of one group (sil_sums, the same numbers)
    if(cfuse)
    {
        const int a[3]={part,row,SIA_SC};
        launch_one(SIK_SUMS,a,3,1024);
        return;
    }

    {const int a[2]={part,row}; launch(SIK_SUM1,a,2,nx,1);}
    {const int a[1]={row}; launch(SIK_SUM2A,a,1,64,1);}
    {const int a[2]={row,SIA_SC}; launch(SIK_SUM2,a,2,1,1);}
}

//  a0.a1 -> slot, a0.a0 -> 1 (multi-block on the GPU alone, mb_fuse: the two sums in one launch, sil_sums2)
void sflow_device::si_dots(int a0,int a1,int slot)
{
    si_level(0);
    {const int a[4]={a0,a1,SIA_PART1,SIA_PART2}; launch(SIK_DOT2,a,4,snb,nx);}
    if(xfuse && cfuse)
    {
        P.slot=slot;
        const int a[5]={SIA_PART1,SIA_ROW1,SIA_PART2,SIA_ROW2,SIA_SC};
        launch_one(SIK_SUMS2,a,5,1024);
        return;
    }
    si_sums(SIA_PART1,SIA_ROW1,slot);
    si_sums(SIA_PART2,SIA_ROW2,1);
}

//  the rows of the pattern (pass 0: all wet, the increment zero) and the operators of the levels
void sflow_device::si_rows(int pass,double pdry)
{
    const int E=SFA_ETA0+le, L=SFA_EL0+le;

    si_level(0);
    P.pass=pass;
    P.a=pdry;
    {const int a[15]={E,L,SFA_DEP,SIA_R1,SIA_RR1,SIA_BD,SIA_PW,SIA_D,SIA_AXS,SIA_AYS,SIA_R,SIA_RR,SFA_RDX,SFA_RDY,SFA_MET};
     launch(SIK_WDROWS,a,15,ny,nx);}
    P.pass=0;
    P.a=0.0;
    si_levels();
}

//  ... the diagonal and the operators of the levels from the rows
void sflow_device::si_levels()
{
    {const int a[4]={SIA_AXS,SIA_AYS,SIA_RR,SIA_DG}; launch(SIK_DIAG,a,4,ny,nx);}

    for(int l=1;l<(int)slx.size();++l)
    {
        si_level(l);
        P.j2=sly[l-1] + (l==1 ? 6 : 2);
        P.g2=(l==1) ? 3 : 1;
        const int c[7]={si_la(l-1,0),si_la(l-1,1),si_la(l-1,2),si_la(l,0),si_la(l,1),si_la(l,2),si_la(l,3)};
        launch(SIK_COARSEN,c,7,sly[l],slx[l]);
    }

    si_level(0);
}

//  A 233 1: the rows of the first solve of a step that starts from the extrapolated level.  The tolerance of the solve
//  stays relative to the residual of the zero start: its r.r (the right-hand side of the all-wet pattern, on a
//  multi-block grid of the rows of this grid) into sc 19, then the rows with r = r1 - A d (sis_wd_rows, pass 2)
void sflow_device::si_rows_guess(bool mask)
{
    const int E=SFA_ETA0+le, L=SFA_EL0+le;

    si_level(0);

    //  a multi-block grid: the rows of the zero start (pass 0) without the cells that are no rows of this grid; one
    //  grid: the right-hand side as it is
    if(mask)
    {
        P.pass=0;
        P.a=0.0;
        {const int a[15]={E,L,SFA_DEP,SIA_R1,SIA_RR1,SIA_BD,SIA_PW,SIA_D,SIA_AXS,SIA_AYS,SIA_R,SIA_RR,SFA_RDX,SFA_RDY,SFA_MET};
         launch(SIK_WDROWS,a,15,ny,nx);}
        {const int a[2]={SIA_R,SIA_MBM}; launch(SIK_MBMASK,a,2,ny,nx);}
        {const int a[3]={SIA_R,SIA_R,SIA_PART1}; launch(SIK_DOT,a,3,snb,nx);}
    }
    else
    {const int a[3]={SIA_R1,SIA_R1,SIA_PART1}; launch(SIK_DOT,a,3,snb,nx);}
    si_sums(SIA_PART1,SIA_ROW1,19);

    si_rows(2,0.0);
}

//  ... from zero after all: the increment zero, the rows of the first solve as without A 233
void sflow_device::si_guess_off()
{
    if(!sguse)
    return;

    sguse=false;
    const double r=P.r;
    P.r=0.0;
    {const int a[5]={SIA_D,SFA_ETA0+le,SFA_EL0+le,SFA_DEP,SFA_WET0+wc}; launch(SIK_GUESS,a,5,ny,nx);}
    P.r=r;
}

//  Conjugate gradients with one V cycle as preconditioner on the increment SIA_D and its residual SIA_R.  rr0: the
//  squared residual the tolerance is relative to, the first one of the step (< 0: not set yet).  Returns false
//  when the solve broke down (not finite, or far from converged at the last iteration).
bool sflow_device::si_cg(double &rr0,int mode)
{
    int &cur=scgcur, &it=scgit;
    int check=3;
    const int maxit=200;
    double rel=0.0;

    //  mode 1 (the scalars on the device only): the solve queued, no wait; mode 2: the rest of a solve queued with
    //  mode 1, after a wait of the caller (sgood its result)
    if(mode!=2)
    {
        cur=2;
        it=0;

        si_vcycle();
        si_dots(SIA_R,SIA_Z,cur);
        {si_level(0); P.col=1; P.slot=cur; const int a[3]={SIA_SC,SIA_Z,SIA_PP}; launch(SIK_PUPD,a,3,ny,nx);}
    }

    //  the device stops changing x and r once converged (sil_xr with P.ctol): the iterations of the last solve queued at
    //  once, one wait, then two by two as below (REEF3D_SFLOW_DEVICE_NHSYNC 1: a wait at the start and every second one)
    if(nhgs)
    {
        auto iter=[&]()
        {
            si_level(0);
            {const int a[5]={SIA_PP,SIA_AXS,SIA_AYS,SIA_DG,SIA_AP}; launch(SIK_AP,a,5,ny,nx);}
            {const int a[3]={SIA_PP,SIA_AP,SIA_PART1}; launch(SIK_DOT,a,3,snb,nx);}
            si_sums(SIA_PART1,SIA_ROW1,0);
            {si_level(0); P.slot=cur; const int a[5]={SIA_SC,SIA_PP,SIA_AP,SIA_D,SIA_R}; launch(SIK_XR,a,5,ny,nx);}
            si_vcycle();
            si_dots(SIA_R,SIA_Z,5-cur);
            {si_level(0); P.col=0; P.slot=cur; const int a[3]={SIA_SC,SIA_Z,SIA_PP}; launch(SIK_PUPD,a,3,ny,nx);}
            cur=5-cur;
            ++it;
        };

        if(mode!=2)
        {
            P.c=rr0>=0.0 ? rr0 : (sguse ? -2.0 : -1.0);
            {const int a[1]={SIA_SC}; launch(XK_CGINI,a,1,1,1);}
            P.c=0.0;

            //  hydraulic structures (A 238 1): a solve for changed discharges starts within the tolerance, its first
            //  iterations count whatever the residual is (struc_solve)
            for(int k=0;k<smin;++k)
            iter();

            P.ctol=stol*stol;

            for(int k=smin;k<spred;++k)
            iter();

            if(mode==1)
            return true;
        }

        bool good=sgood, wait=(mode!=2);
        double rr=0.0, r0=0.0;

        for(;;)
        {
            if(wait)
            {
                const double t0=si_now();
                good=be->sync(fail);
                twait+=si_now()-t0;
                ++nsync;
            }
            wait=true;

            rr=get(SIA_SC,1);
            r0=get(SIA_SC,6);

            if(!good || !(rr>stol*stol*r0) || it>=maxit || !std::isfinite(rr))
            break;

            iter();
            iter();
        }

        P.ctol=0.0;

        if(rr0<0.0)
        rr0=r0;

        rel=r0>0.0 ? sqrt(rr/r0) : 0.0;
        const int used=int(get(SIA_SC,8)+0.5) + smin;
        smin=0;
        siter+=used;
        spred=std::max(used,1) + nhpad;

        return good && std::isfinite(rel) && !(it>=maxit && rel>1.0e3*stol);
    }

    double t0=si_now();
    bool good=be->sync(fail);
    twait+=si_now()-t0;
    ++nsync;

    const double rr=get(SIA_SC,1);

    if(rr0<0.0)
    rr0=si_rr_zero(rr);

    if(good && rr0>0.0)
    rel=sqrt(rr/rr0);

    check=std::max(check,smin);

    if(good && rr0>0.0 && (smin>0 || !(rel<=stol)))
    while(it<maxit)
    {
        si_level(0);
        {const int a[5]={SIA_PP,SIA_AXS,SIA_AYS,SIA_DG,SIA_AP}; launch(SIK_AP,a,5,ny,nx);}
        {const int a[3]={SIA_PP,SIA_AP,SIA_PART1}; launch(SIK_DOT,a,3,snb,nx);}
        si_sums(SIA_PART1,SIA_ROW1,0);
        {si_level(0); P.slot=cur; const int a[5]={SIA_SC,SIA_PP,SIA_AP,SIA_D,SIA_R}; launch(SIK_XR,a,5,ny,nx);}
        si_vcycle();
        si_dots(SIA_R,SIA_Z,5-cur);
        {si_level(0); P.col=0; P.slot=cur; const int a[3]={SIA_SC,SIA_Z,SIA_PP}; launch(SIK_PUPD,a,3,ny,nx);}
        cur=5-cur;
        ++it;

        if(it>=check || it==maxit)
        {
            t0=si_now();
            good=be->sync(fail);
            twait+=si_now()-t0;
            ++nsync;

            rel=sqrt(get(SIA_SC,1)/rr0);
            if(!good || !(rel>stol))
            break;
            check=it+2;
        }
    }

    smin=0;
    siter+=it;

    return good && std::isfinite(rel) && !(it==maxit && rel>1.0e3*stol);
}

//  Dry islands (si_eta2D::wd_islands), on the host: the dry rows the search on the device left without an exit
//  (SIA_RCH 1) in connected groups.  A group that holds water (the sum of its volume equations, more than a film
//  of 1 mm) and was not made wet before in this step becomes wet again: the iteration then finds the level that
//  holds its volume.  Returns the change of the number of rows whose pattern changed; dry: the number of dry rows.
long sflow_device::si_islands(long &dry)
{
    const int E=SFA_ETA0+le, L=SFA_EL0+le;
    const double film=1.0e-3;
    long change=0;

    if(!sprset)
    {
        spr.assign((size_t)nx*ny,0);
        sprset=true;
    }

    std::vector<long> comp, stack;
    const long dq[4]={nj,-nj,1,-1};

    for(int i=0;i<nx;++i)
    for(int j=0;j<ny;++j)
    {
        const long q0=(long)(i+3)*nj + j+3;

        if(get(SIA_RCH,q0)!=1.0)
        continue;

        comp.clear();
        stack.clear();
        stack.push_back(q0);
        set(SIA_RCH,q0,3.0);

        while(!stack.empty())
        {
            const long q=stack.back();
            stack.pop_back();
            comp.push_back(q);

            const double c[4]={get(SIA_AXS,q),get(SIA_AXS,q-nj),get(SIA_AYS,q),get(SIA_AYS,q-1)};

            for(int d=0;d<4;++d)
            if(c[d]>0.0 && get(SIA_RCH,q+dq[d])==1.0)
            {
                set(SIA_RCH,q+dq[d],3.0);
                stack.push_back(q+dq[d]);
            }
        }

        double vol=0.0, area=0.0;
        bool again=false;

        for(long q : comp)
        {
            const int ci=(int)(q/nj) - 3, cj=(int)(q%nj) - 3;
            const double A=1.0/(get(SFA_RDX,ci+3)*get(SFA_RDY,cj+3));

            vol+=get(SIA_R1,q) + A*((get(E,q) + get(SFA_DEP,q)) + get(L,q));
            area+=A;
            again=again || spr[(size_t)ci*ny + cj]!=0;
        }

        if(vol<=film*area || again)
        continue;

        for(long q : comp)
        {
            const int ci=(int)(q/nj) - 3, cj=(int)(q%nj) - 3;

            change+=(get(SIA_PW0,q)<0.5) ? 1 : -1;
            set(SIA_PW,q,1.0);
            spr[(size_t)ci*ny + cj]=1;
            --dry;
        }

        ++sisl;
    }

    return change;
}

//  -------------------------------------------------------------------- step
//  A 212 2: the Jacobi sweeps of a stage. The coefficients of a cell sum to at most S = nu max(2/(dx_p dx) + ...),
//  (h nu)_f/h_P <= nu; the error falls by S/(S + 1/(alpha dt)) per sweep, to the round-off of the precision
int sflow_device::dsweeps(lexer *p,double alpha)
{
    const int mg=increment::marge;
    double sx=0.0, sy=0.0;

    for(int i=0;i<nx;++i) sx=std::max(sx,(1.0/p->DXP[i+io+mg] + 1.0/p->DXP[i-1+io+mg])/p->DXN[i+io+mg]);
    for(int j=0;j<ny;++j) sy=std::max(sy,(1.0/p->DYP[j+mg] + 1.0/p->DYP[j-1+mg])/p->DYN[j+mg]);

    //  (A 260: the largest viscosity of the cells; curvilinear grid: the largest row sum)
    const double s=(tdf ? tvm : p->W2 + P.nub)*(P.curv!=0 ? tgeo : 2.0*std::max(sx,sy) + std::min(sx,sy));
    const double rho=s/(s + 1.0/(alpha*p->dt));
    const double eps=(bits==64) ? 1.0e-16 : 1.0e-8;

    drho=rho;

    if(!(rho>0.0))
    return 1;

    //  the viscosity of breaking cells (A 246 2: A 250) can be large for the cells of a flume: with the weights of the
    //  Chebyshev iteration (diffusion) the sweeps go with the root of 1 - rho
    if(P.nub>0.0 || tdf)
    return std::min(std::max((int)ceil(log(0.5*eps)/log(rho/(1.0 + sqrt(1.0 - rho*rho)))),2),4000);

    return std::min(std::max((int)ceil(log(eps)/log(rho)),2),400);
}

//  A 212 2 (sflow_idiff::diff_u, diff_v): the stage momenta uhs, vhs with the implicit diffusion of the stage
//  velocities SFA_U, SFA_V into SIA_UHD, SIA_VHD; components c0..c1 (3: diff_w of the explicit step with the
//  non-hydrostatic pressure, the velocity wv, the momentum uhs, into SIA_UHD)
void sflow_device::diffusion(lexer *p,int E,int L,int W,int uhs,int vhs,int c0,int c1,int wv)
{
    //  A 212 1, the gradients of the curvilinear grid (sflow_device_turb.cpp)
    const bool cu=(P.curv!=0);
    if(dexp)
    {
        tu_diffusion(E,L,W,uhs,vhs,c0,c1,wv);
        return;
    }

    if(cu && c0<3)
    tu_grad(W);

    const int n=dsweeps(p,1.0-P.a);
    const int V=(wv>=0) ? wv : SFA_V;

    for(int c=c0;c<=c1;++c)
    {
        P.dc=c;

        if(cu)
        tu_diffusion(E,L,W,uhs,vhs,c,c,wv);

        else
        {const int a[20]={E,L,SFA_DEP,W,SFA_FL,SFA_U,V,SFA_RDX,SFA_RDY,SIA_DPX,SIA_DPY,
                          SIA_DCE,SIA_DCW,SIA_DCN,SIA_DCS,SIA_DDG,SIA_DRH,SIA_DF0,brk>0 ? XNA_BRK : SFA_FL,tdf ? TUA_NUT : SFA_DEP};
         launch(SIK_DSET,a,20,ny,nx);}
        P.dc=c;

        int f0=SIA_DF0, f1=SIA_DF1;
        const double pc=P.c;
        double om=1.0;
        P.c=0.0;

        for(int k=0;k<n;++k)
        {
            const int a[8]={SIA_DCE,SIA_DCW,SIA_DCN,SIA_DCS,SIA_DDG,SIA_DRH,f0,f1};
            if((P.nub>0.0 || tdf) && k>0)
            {
                om=(k==1) ? 1.0/(1.0 - 0.5*drho*drho) : 1.0/(1.0 - 0.25*drho*drho*om);
                P.c=om;
            }
            launch(SIK_DJAC,a,8,ny,nx);
            std::swap(f0,f1);
        }
        P.c=pc;

        {const int a[9]={E,L,SFA_DEP,W,SFA_U,V,c==2 ? vhs : uhs,f0,c==2 ? SIA_VHD : SIA_UHD};
         launch(SIK_DFIN,a,9,ny,nx);}
    }

    P.dc=0;
}

void sflow_device::si_step(lexer *p)
{
    si_step(p,nullptr);
}

void sflow_device::si_step(lexer *p,const std::function<void()> &mid0)
{
    const int E=SFA_ETA0+le, L=SFA_EL0+le, W=SFA_WET0+wc;
    std::function<void()> mid=mid0;

    //  subgrid bathymetry (A 237 1): a step of its own (sflow_device_sub.cpp)
    if(sgh!=nullptr)
    {
        tu_begin();
        lxp=p;
        sub_step();
        hydro_sink(SFA_ETA0+le,SFA_EL0+le);
        hydro_here(false);
        tu_step(SFA_ETA0+le,SFA_EL0+le,SFA_WET0+wc);
        return;
    }

    //  the viscosity of the breaking cells under a ship (A 246 2) is of its position at the end of the step
    //  ... and the friction of the hulls
    if(mid && (P.nub>0.0 || hull_fric))
    {
        mid();
        mid=nullptr;
    }

    si_begin(p);

    //  3. predictor; the host part of the step that only the predictor reads (the ship pressure) while the device runs
    //  the faces (one step) or its first stage (SSP-RK)
    if(srk==1)
    {
        if(mid)
        {
            be->flush();
            mid();
        }

        if(hull_fric)
        si_hull_fric(0);

        si_stage_b(0);
    }
    else
    for(int s=0;s<srk;++s)
    {
        si_stage_a(s);

        if(hull_fric)
        si_hull_fric(s);

        si_stage_b(s);

        if(s==0 && mid)
        {
            be->flush();
            mid();
        }
    }

    si_assemble();

    //  non-hydrostatic pressure (A 220 2/3): the level and the pressure from one coupled system (sflow_device_nh.cpp)
    if(nh)
    {
        nh_assemble(E,L,W);
        nh_solve(E,L);
    }

    else
    if(sth!=nullptr)
    struc_solve();

    else
    si_solve();

    //  X 402 2/3: the position of the hulls on the new level, the system once more from its solution
    if(hstore && hull_solve)
    {
        wait();

        if(hull_solve())
        {
            const int it=siter, sp=spred;
            const bool gs=sguse;
            spred=hpred>0 ? hpred : sp;
            sguse=true;
            if(sth!=nullptr)
            struc_solve();
            else
            si_solve();
            hpred=spred;
            spred=sp;
            sguse=gs;
            siter+=it;
        }
    }

    si_finish();

    //  X 402 3: the cross flow below the hulls
    if(hstore && hull_end)
    {
        wait();
        hull_end();
    }
}

//  The step in its parts, for the blocks of a multi-block grid (sflow_f_device_mb.cpp: the cells around the blocks are
//  filled between them, the eta system is solved over all blocks): si_begin, then per stage s of the predictor
//  si_stage_a, si_stage_b (one step: si_stage_b(0) alone), si_assemble, the solve, si_finish.  1. faces and cells at t^n
void sflow_device::si_begin(lexer *p)
{
    tu_begin();
    lxp=p;
    const int E=SFA_ETA0+le, L=SFA_EL0+le;
    const int W=SFA_WET0+wc;
    const long w=bits/8;

    P.dt=p->dt;
    P.r=p->dt/std::max(p->dt_old,1.0e-20);
    P.first=sfirst ? 1 : 0;
    P.nb=snb;

    //  the device has been waited for (timestep, edges): the increment and the scalars start at zero.  A 233 1: the
    //  increment starts from the one of the last step, scaled with the ratio of the time steps (sis_guess); not in the
    //  first step (also of a run from the host's fields; a restart from a checkpoint has the increment and goes on as
    //  the run it continues) and not when the time step changed by more than a factor of 5
    sguse=sguess && !sfirst && P.r>0.2 && P.r<5.0;
    if(!sguse)
    std::memset(base+off[SIA_D],0,(size_t)(N*w));
    std::memset(base+off[SIA_SC],0,(size_t)(20*w));
    if(sguse)
    {const int a[5]={SIA_D,E,L,SFA_DEP,W}; launch(SIK_GUESS,a,5,ny,nx);}

    //  a cell the sweep after the last step dried has no momentum (sflow_eta::wetdry)
    {const int a[7]={SFA_UH0,SFA_VH0,SFA_U,SFA_V,W,SFA_UH2,SFA_VH2}; launch(SFK_DRY,a,7);}

    //  hydraulic structures (A 238 1): gates, breaches and bridges of the step from the levels of t^n
    if(sth!=nullptr)
    struc_begin();

    //  A 221 2: the cells that keep the dry land next to them as a wall (drywall_cells)
    if(P.dw!=0)
    {const int a[8]={E,L,SFA_DEP,W,SFA_RDX,SFA_RDY,SIA_DWC,SFA_FL}; launch(SIK_CLIFF,a,8,ny,nx);}

    //  1. faces and cells at t^n
    {const int a[21]={E,L,SFA_DEP,W,SFA_V,SFA_UH0,SIA_KS,SIA_QX,SIA_HXO,SIA_QXO,SIA_HX,SIA_ALX,SIA_MFX,SIA_QXA,SIA_QXN,SIA_SEX,SFA_FL,
                      SFA_U,SFA_VH0,SFA_MET,SIA_QXD};
     launch(SIK_XFACE_A,a,21,ny,nx+1);}
    {const int a[21]={E,L,SFA_DEP,W,SFA_U,SFA_VH0,SIA_KS,SIA_QY,SIA_HYO,SIA_QYO,SIA_HY,SIA_ALY,SIA_MFY,SIA_QYA,SIA_QYN,SIA_SEY,SFA_FL,
                      SFA_V,SFA_UH0,SFA_MET,SIA_QYD};
     launch(SIK_YFACE_A,a,21,ny+1,nx);}
    {const int a[22]={E,L,SFA_DEP,W,SFA_U,SFA_V,SFA_UH0,SFA_VH0,SFA_KS2,SIA_WLO,SFA_ETA2,SFA_KL,SIA_HOC,SIA_BCA,SFA_RDX,SFA_RDY,
                      SIA_WLQ,SIA_FWC,SIA_DWC,SFA_FL,SFA_MET,SIA_THG};
     launch(SIK_CELL_A,a,22,ny,nx);}

    //  hydraulic structures (A 238 1): the faces they close, the pier loss of the open bridges
    if(sth!=nullptr)
    struc_faces();

    //  wave breaking (sflow_momentum_SI::nh_levels): the rise of the level over the last step; the pressure stays on in the
    //  breaking cells, the flags are for the viscosity of A 246 2 (else marked at the end of the step, brk_flag there)
    if(brk>0 && P.nub>0.0)
    si_brk();
}

//  ... from the level of the step before, over its time step
void sflow_device::si_brk()
{
    P.a=0.0;
    const double dt=P.dt;
    P.dt=P.dt/std::max(P.r,1.0e-20);
    brk_flag(SFA_ETA0+le,SFA_EL0+le,SFA_ETA0+1-le,SFA_EL0+1-le);
    P.dt=dt;
}

//  3. predictor, SSP-RK2/3 (si_stage_vel, si_stage_rhs): stage s, the stage velocities (later stages: with the
//  acceleration of t^n at the depth of the time level; fast flow on its stage state)
void sflow_device::si_stage_a(int s)
{
    const int E=SFA_ETA0+le, L=SFA_EL0+le, W=SFA_WET0+wc;
    const int us[3]={SFA_UH0,SIA_UHA,SIA_UHB}, vs[3]={SFA_VH0,SIA_VHA,SIA_VHB};
    const int UHs=us[s], VHs=vs[s];

    //  (the sheets of REEF3D::HYDRO: without the acceleration of t^n, sflow_momentum_SI::tl12)
    P.stc=(s==0 || P.sht!=0) ? 0.0 : ((s==1) ? 1.0 : 0.5);
    P.fts=(P.fast==0 || s==0) ? 0.0 : ((s==1) ? 1.0 : 0.5);
    P.a=(srk==2) ? ((s==0) ? 0.0 : 0.5) : ((s==0) ? 0.0 : ((s==1) ? 0.75 : 1.0/3.0));

    if(s==1)
    {
        const int a[21]={E,L,SFA_DEP,W,SIA_BCA,SFA_UH0,SFA_VH0,SFA_KL,SIA_ACU,SIA_ACV,SIA_DPX,SIA_DPY,SIA_SEX,SIA_SEY,
                         NHA_DNX,NHA_DNY,SIA_DWC,SFA_FL,shn(),SIA_CG,sts()};
        launch(SIK_ACCEL,a,21,ny,nx);
    }

    if(s>=1)
    {
        const int a[18]={E,L,SFA_DEP,W,UHs,VHs,SIA_ACU,SIA_ACV,SFA_ETA2,SIA_WLQ,SIA_FWC,SIA_QXO,SIA_QYO,SFA_U,SFA_V,SFA_RDX,SFA_RDY,SFA_MET};
        launch(SIK_SVEL,a,18,ny,nx);
    }
}

//  ... their ghost cells, the fluxes, the stage (one step, srk 1: BCG advection with its source term)
void sflow_device::si_stage_b(int s)
{
    const int E=SFA_ETA0+le, L=SFA_EL0+le, W=SFA_WET0+wc;
    lexer *p=lxp;

    if(srk==1)
    {
        //  one step: BCG advection with its source term
        P.a=0.0;
        {const int a[23]={E,L,SFA_DEP,SIA_BCA,SFA_U,SFA_V,SIA_HX,SIA_HY,SIA_QXA,SIA_QYA,SIA_QXN,SFA_FUX,SFA_FVX,SFA_RDX,SIA_DPX,SIA_DPY,SIA_SEX,SIA_SEY,SFA_FL,shn(),SFA_MET,SIA_CG,sts()};
         launch(SIK_XFLUX,a,23,ny,nx+1);}
        {const int a[23]={E,L,SFA_DEP,SIA_BCA,SFA_U,SFA_V,SIA_HX,SIA_HY,SIA_QXA,SIA_QYA,SIA_QYN,SFA_FUY,SFA_FVY,SFA_RDY,SIA_DPX,SIA_DPY,SIA_SEX,SIA_SEY,SFA_FL,shn(),SFA_MET,SIA_CG,sts()};
         launch(SIK_YFLUX,a,23,ny+1,nx);}
        if(sth!=nullptr)
        {const int a[9]={SIA_STF,SIA_QXA,SIA_QYA,SFA_U,SFA_V,SFA_FUX,SFA_FVX,SFA_FUY,SFA_FVY}; launch(SIK_STRUC_U,a,9,P.nst,1);}
        jump_exchange();
        //  A 212 2: the ghost cells of the velocities first (walls mirrored, open edges as the host set them, solids), as
        //  the stages of the SSP-RK predictors
        if(idiff)
        {
            P.pass=2;
            {const int a[10]={E,L,SFA_UH0,SFA_VH0,SFA_U,SFA_V,SFA_DEP,SFA_EDX,SFA_MET,SFA_WET0+wc}; launch(SFK_WALLX,a,10);}
            {const int a[10]={E,L,SFA_UH0,SFA_VH0,SFA_U,SFA_V,SFA_DEP,SFA_EDY,SFA_MET,SFA_WET0+wc}; launch(SFK_WALLY,a,10);}
            P.pass=0;

            if(ngl>0)
            solid_ghosts();

            diffusion(p,E,L,W,SFA_UH0,SFA_VH0);
        }

        waves_vortex(E,L,W);

        {const int a[22]={SFA_UH0,SFA_VH0,SFA_UH0,SFA_VH0,W,SFA_FUX,SFA_FVX,SFA_FUY,SFA_FVY,SFA_UH1,SFA_VH1,SFA_UH2,SFA_VH2,SFA_RDX,SFA_RDY,SFA_FC,
                          idiff ? SIA_UHD : SFA_UH0,idiff ? SIA_VHD : SFA_VH0,SFA_MET,E,L,SFA_DEP};
         launch(SIK_PRED,a,22,ny,nx);}

        return;
    }

    si_stage_g(s);
    si_stage_f(s);
}

//  ... the exchange of momentum along hydraulic jumps (with the mass flux dissipation A 231), added to the fluxes
void sflow_device::jump_exchange()
{
    if(!(P.adis>0.0) || nh)
    return;

    const int E=SFA_ETA0+le, L=SFA_EL0+le;
    const int a[18]={E,L,SFA_DEP,SFA_FL,SFA_UH0,SFA_VH0,SFA_U,SFA_V,SIA_HX,SIA_HY,SFA_FUX,SFA_FVX,SFA_FUY,SFA_FVY,SIA_DPX,SIA_DPY,SFA_MET,SIA_CG};
    launch(SIK_JUMP,a,18,ny,nx);
}

//  ... SSP-RK: the ghost cells of the stage velocities (walls, open edges, solids)
void sflow_device::si_stage_g(int s)
{
    const int E=SFA_ETA0+le, L=SFA_EL0+le;
    const int us[3]={SFA_UH0,SIA_UHA,SIA_UHB}, vs[3]={SFA_VH0,SIA_VHA,SIA_VHB};
    const int UHs=us[s], VHs=vs[s];

    //  ghost cells of the velocities: walls mirrored, open edges as the host set them (sfl_edge_x)
    P.pass=2;
    {const int a[10]={E,L,UHs,VHs,SFA_U,SFA_V,SFA_DEP,SFA_EDX,SFA_MET,SFA_WET0+wc}; launch(SFK_WALLX,a,10);}
    {const int a[10]={E,L,UHs,VHs,SFA_U,SFA_V,SFA_DEP,SFA_EDY,SFA_MET,SFA_WET0+wc}; launch(SFK_WALLY,a,10);}
    P.pass=0;

    //  and those of the solids inside the grid
    if(ngl>0)
    solid_ghosts();
}

//  ... SSP-RK: the fluxes and the stage
void sflow_device::si_stage_f(int s)
{
    const int E=SFA_ETA0+le, L=SFA_EL0+le, W=SFA_WET0+wc;
    lexer *p=lxp;
    const int us[3]={SFA_UH0,SIA_UHA,SIA_UHB}, vs[3]={SFA_VH0,SIA_VHA,SIA_VHB};
    const int UHs=us[s], VHs=vs[s];
    const int UHo=(s==srk-1) ? SFA_UH1 : us[s+1], VHo=(s==srk-1) ? SFA_VH1 : vs[s+1];

    //  (the sheets of REEF3D::HYDRO with the non-hydrostatic pressure: the discharge at t^{n+1/2}, sflow_momentum_SI::advection)
    const bool qh=(nh && P.sht!=0);

    {const int a[22]={E,L,SFA_U,SFA_V,UHs,SFA_UH0,SIA_FWC,SIA_ALX,SIA_HX,qh ? SIA_QXA : SIA_QXO,SIA_QXN,SFA_FUX,SFA_FVX,SFA_CX,SIA_DPX,SIA_SEX,
                      VHs,SFA_VH0,SFA_MET,SIA_CG,SFA_EDX,SFA_DEP};
     launch(SIK_XFLUXR,a,22,ny,nx+1);}
    {const int a[22]={E,L,SFA_U,SFA_V,VHs,SFA_VH0,SIA_FWC,SIA_ALY,SIA_HY,qh ? SIA_QYA : SIA_QYO,SIA_QYN,SFA_FUY,SFA_FVY,SFA_CY,SIA_DPY,SIA_SEY,
                      UHs,SFA_UH0,SFA_MET,SIA_CG,SFA_EDY,SFA_DEP};
     launch(SIK_YFLUXR,a,22,ny+1,nx);}
    jump_exchange();
    if(idiff)
    diffusion(p,E,L,W,UHs,VHs);

    waves_vortex(E,L,W);

    {const int a[22]={SFA_UH0,SFA_VH0,UHs,VHs,W,SFA_FUX,SFA_FVX,SFA_FUY,SFA_FVY,UHo,VHo,SFA_UH2,SFA_VH2,SFA_RDX,SFA_RDY,SFA_FC,
                      idiff ? SIA_UHD : UHs,idiff ? SIA_VHD : VHs,SFA_MET,E,L,SFA_DEP};
     launch(SIK_PRED,a,22,ny,nx);}
}

//  4.-6. face predictor and the eta system for the increment of the level
void sflow_device::si_assemble()
{
    const int E=SFA_ETA0+le, L=SFA_EL0+le;

    P.stc=P.fts=0.0;

    {const int a[25]={E,L,SFA_EL2,SIA_HOC,SFA_UH1,SIA_HX,SIA_ALX,SFA_FEX,SIA_CX0,SIA_QXE,SIA_AX,SIA_AXS,SFA_RDY,SIA_DPX,SIA_SEX,SIA_SPS,
                      SFA_VH1,SFA_MET,SIA_CG,SIA_QXN,SFA_DEP,SIA_BCA,SFA_RDX,SFA_FL,SIA_THG};
     launch(SIK_XASM,a,25,ny,nx+1);}
    {const int a[25]={E,L,SFA_EL2,SIA_HOC,SFA_VH1,SIA_HY,SIA_ALY,SFA_FEY,SIA_CY0,SIA_QYE,SIA_AY,SIA_AYS,SFA_RDX,SIA_DPY,SIA_SEY,SIA_SPS,
                      SFA_UH1,SFA_MET,SIA_CG,SIA_QYN,SFA_DEP,SIA_BCA,SFA_RDY,SFA_FL,SIA_THG};
     launch(SIK_YASM,a,25,ny+1,nx);}
    {const int a[18]={E,L,SIA_QXE,SIA_QYE,SIA_QXN,SIA_QYN,SIA_AX,SIA_AY,SIA_R1,SIA_RR1,SIA_BD,SFA_RDX,SFA_RDY,SIA_SEX,SIA_SEY,SFA_MET,
                      (P.wvf&2)!=0 ? SIA_WVS : SFA_FC,SFA_HSR};
     launch(SIK_RHS,a,18,ny,nx);}

    //  X 402 2/3: the storage of the rigid hulls
    if(hstore)
    {const int a[6]={SIA_HK,SIA_HS,SIA_R1,SIA_RR1,SFA_RDX,SFA_RDY}; launch(SIK_HULL,a,6,ny,nx);}
}

//  6. the eta system for the increment of the level (hydrostatic)
void sflow_device::si_solve()
{
    if(sgh!=nullptr)
    {
        sub_solve();
        return;
    }

    const int E=SFA_ETA0+le, L=SFA_EL0+le;
    const long w=bits/8;

    double rr0=-1.0, pdry=0.0;

    swd=0;
    sdry=0;
    sisl=0;
    siter=0;
    sprset=false;
    ssing=false;

    for(int it=0;it<wdmax;++it)
    {
        if(it==0 && pdry==0.0 && sguse)
        si_rows_guess(false);
        else
        si_rows((it>0 || pdry>0.0) ? 1 : 0,pdry);

        //  a pattern with dry rows connected only among themselves and no water to speak of is singular: when
        //  the solve breaks down it is repeated from the level of the start of the step with dry rows of a
        //  wet area 1.0e-6 of the cell, which stay for the rest of the step
        //  the new pattern, the numbers of rows that changed and of dry rows; dry rows without an exit
        auto counts=[&]()
        {
            si_level(0);
            {const int a[9]={E,L,SFA_DEP,SIA_D,SIA_AXS,SIA_AYS,SIA_BD,SIA_PW,SIA_PW0}; launch(SIK_WDUPD,a,9,ny,nx);}
            {const int a[5]={SIA_AXS,SIA_AYS,SIA_BD,SIA_PW,SIA_RCH}; launch(SIK_WDSEED,a,5,ny,nx);}
            for(int s=0;s<4;++s)
            {const int a[3]={SIA_AXS,SIA_AYS,SIA_RCH}; launch(SIK_WDREACH,a,3,ny,nx);}

            P.col=0;
            {const int a[5]={SIA_PW,SIA_PW0,SIA_RCH,SIA_PART1,SIA_PART2}; launch(SIK_WDCOUNT,a,5,snb,nx);}
            si_sums(SIA_PART1,SIA_ROW1,16);
            si_sums(SIA_PART2,SIA_ROW2,17);
            P.col=1;
            {const int a[5]={SIA_PW,SIA_PW0,SIA_RCH,SIA_PART1,SIA_PART2}; launch(SIK_WDCOUNT,a,5,snb,nx);}
            si_sums(SIA_PART1,SIA_ROW1,18);
            P.col=0;
        };

        //  the device checks the convergence of the solve itself (si_cg): the counts of the new pattern are queued
        //  behind the solve and one wait serves both.  A solve found unconverged at that wait goes on from where it
        //  stopped, with the pattern of before the counts, and the counts are made again after it
        bool counted=false, good=true, cgok;

        if(nhgs && wdmerge && wdmax>1)
        {
            si_cg(rr0,1);
            counts();

            const double t0=si_now();
            sgood=be->sync(fail);
            twait+=si_now()-t0;
            ++nsync;

            const double rr=get(SIA_SC,1), r0=get(SIA_SC,6);
            counted=sgood && std::isfinite(rr) && std::isfinite(r0) && !(rr>stol*stol*r0);
            good=sgood;

            if(!counted)
            {si_level(0); const int a[2]={SIA_PW,SIA_PW0}; launch(SIK_WDBACK,a,2,ny,nx);}

            cgok=si_cg(rr0,2);

            if(!cgok && counted)
            {
                si_level(0);
                {const int a[2]={SIA_PW,SIA_PW0}; launch(SIK_WDBACK,a,2,ny,nx);}
                counted=false;
            }
        }
        else
        cgok=si_cg(rr0);

        //  a pattern with dry rows connected only among themselves and no water to speak of is singular: when
        //  the solve breaks down it is repeated from the level of the start of the step with dry rows of a
        //  wet area 1.0e-6 of the cell, which stay for the rest of the step
        if(!cgok && pdry==0.0 && fail.empty())
        {
            std::memset(base+off[SIA_D],0,(size_t)(N*w));
            pdry=1.0e-6;
            ssing=true;
            si_rows(1,pdry);
            si_cg(rr0);
        }

        ++swd;

        if(wdmax==1)
        break;

        if(!counted)
        {
            counts();

            const double t0=si_now();
            good=be->sync(fail);
            twait+=si_now()-t0;
            ++nsync;
        }

        long change=(long)(get(SIA_SC,16) + 0.5);
        sdry=(long)(get(SIA_SC,17) + 0.5);
        double left=get(SIA_SC,18);

        //  rows left without an exit: more sweeps until one changes nothing, then they are islands
        while(good && left>0.0)
        {
            for(int s=0;s<8;++s)
            {const int a[3]={SIA_AXS,SIA_AYS,SIA_RCH}; launch(SIK_WDREACH,a,3,ny,nx);}

            P.col=1;
            {const int a[5]={SIA_PW,SIA_PW0,SIA_RCH,SIA_PART1,SIA_PART2}; launch(SIK_WDCOUNT,a,5,snb,nx);}
            si_sums(SIA_PART1,SIA_ROW1,18);
            P.col=0;

            const double t0=si_now();
            good=be->sync(fail);
            twait+=si_now()-t0;
            ++nsync;

            const double now=get(SIA_SC,18);
            if(now==left)
            break;
            left=now;
        }

        if(good && left>0.0)
        change+=si_islands(sdry);

        if(!good || change==0)
        break;
    }
}

//  7.-9. q^{n+1}, the level, the wet cells, the momentum of the cells, the sweep at the end of the step
void sflow_device::si_finish()
{
    si_end();

    //  REEF3D::HYDRO: evaporation, infiltration, abstraction
    hydro_sink(SFA_ETA0+1-le,SFA_EL0+1-le);
    hydro_here(true);

    //  turbulence (A 260)
    tu_step(SFA_ETA0+1-le,SFA_EL0+1-le,SFA_WET0+1-wc);

    bed_here();
    si_sweep();
}

void sflow_device::si_end()
{
    const int E=SFA_ETA0+le, L=SFA_EL0+le, En=SFA_ETA0+1-le, Ln=SFA_EL0+1-le;
    const int W=SFA_WET0+wc, Wn=SFA_WET0+1-wc;

    //  wave breaking: the flags of the step while the level of the step before is there
    if(brk>0 && P.nub==0.0)
    si_brk();

    //  7.-9. q^{n+1}, the level, the wet cells, the momentum of the cells
    {const int a[9]={E,L,SIA_D,SIA_HX,SIA_QXE,SIA_AX,SIA_QX,SIA_SEX,NHA_QNX}; launch(SIK_XQNEW,a,9,ny,nx+1);}
    {const int a[9]={E,L,SIA_D,SIA_HY,SIA_QYE,SIA_AY,SIA_QY,SIA_SEY,NHA_QNY}; launch(SIK_YQNEW,a,9,ny+1,nx);}
    {const int a[16]={E,L,SFA_DEP,SIA_QX,SIA_QY,SIA_QXN,SIA_QYN,En,Ln,SFA_EL2,SFA_RDX,SFA_RDY,SFA_MET,(P.wvf&2)!=0 ? SIA_WVS : SFA_FC,
                      sth!=nullptr ? SIA_STQ : SFA_FC,SFA_HSR};
     launch(SIK_ETA,a,16,ny,nx);}
    if(sth!=nullptr)
    {const int a[4]={SIA_STF,SIA_STV,SIA_QX,SIA_QY}; launch(SIK_STRUC_Q,a,4,P.nst,1);}

    P.nofilm=1;
    {const int a[7]={En,Ln,SFA_DEP,W,SFA_TMP,SFA_FL,SFA_EWT}; launch(SFK_WETDRY_A,a,7);}
    {const int a[8]={En,Ln,SFA_DEP,W,SFA_TMP,Wn,SFA_FL,SFA_EWT}; launch(SFK_WETDRY_B,a,8);}
    P.nofilm=0;

    //  ... the flags of the output, their persistence (A 248) with eta^{n+1} and eta^n
    if(brk>0)
    brk_end(En,Ln,E,L);

    //  curvilinear grid: both components of a cell together (cell_update)
    if(P.curv!=0)
    {
        //  the non-hydrostatic increment of the cell momentum (nh_cell), its own kernel (the Metal limit of 31 buffers)
        if(P.nh!=0)
        {const int a[15]={E,L,SIA_D,SFA_DEP,Wn,SIA_HX,SIA_HY,SIA_SEX,SIA_SEY,SFA_FL,SFA_MET,NHA_QNX,NHA_QNY,NHA_DNX,NHA_DNY};
         launch(NHK_CVEC,a,15,ny,nx);}
        //  (no buffer left: the hydrostatic step has theta of the gravity term in the place of the increment)
        {const int a[30]={E,L,SIA_D,SFA_DEP,En,Ln,Wn,SFA_UH1,SFA_VH1,SFA_UH2,SFA_VH2,SIA_HX,SIA_HY,SIA_MFX,SIA_MFY,SFA_FEX,SFA_FEY,SFA_ETA2,SFA_KL,
                          SFA_UH0,SFA_VH0,SFA_U,SFA_V,SIA_SEX,SIA_SEY,SFA_FL,SFA_MET,SIA_CG,P.nh!=0 ? NHA_DNX : SIA_THG,NHA_DNY};
         launch(SIK_CMOM,a,30,ny,nx);}
    }
    else
    {
        {const int a[26]={E,L,SIA_D,SFA_DEP,En,Ln,Wn,SIA_HOC,SFA_UH1,SFA_UH2,SIA_HX,SIA_MFX,SFA_FEX,SIA_CX0,SFA_ETA2,SFA_KL,SFA_UH0,SFA_U,SIA_DPX,SIA_SEX,
                          NHA_QNX,NHA_DNX,SIA_DWC,SFA_FL,SIA_SPS,SIA_THG};
         launch(SIK_XMOM,a,26,ny,nx);}
        {const int a[26]={E,L,SIA_D,SFA_DEP,En,Ln,Wn,SIA_HOC,SFA_VH1,SFA_VH2,SIA_HY,SIA_MFY,SFA_FEY,SIA_CY0,SFA_ETA2,SFA_KL,SFA_VH0,SFA_V,SIA_DPY,SIA_SEY,
                          NHA_QNY,NHA_DNY,SIA_DWC,SFA_FL,SIA_SPS,SIA_THG};
         launch(SIK_YMOM,a,26,ny,nx);}
    }

    //  non-hydrostatic pressure: W H of t^{n+1} (nh_cell), P of the hydrostatic cells zero
    if(nh)
    {const int a[11]={Wn,NHA_WHP,NHA_CC,NHA_P,SIA_WLQ,NHA_PHI,NHA_WH,En,Ln,SFA_DEP,SFA_FL}; launch(NHK_FIN,a,11,ny,nx);}

    //  the numerical beach (B 99 1/2: relax, once per step); the face discharges follow the change of the momenta
    if(beach)
    {
        P.nbf=sflow_momentum_SI::beach_factor(P.dt,beach_dte);

        //  the relaxation wave generation (B 98 2): the level of its zone before (in the CPU's relax eta_relax both),
        //  the momenta after the clamp of the level; set_gen sets the weights of the beach to 1 without one
        if(gen && (P.gsw&1)!=0)
        {const int a[4]={SIA_GEN,En,Ln,SFA_EL2}; launch(SIK_GENE,a,4,P.ngen,1);}
        {const int a[13]={SIA_NB,En,Ln,SFA_DEP,Wn,SFA_UH0,SFA_VH0,SFA_U,SFA_V,SFA_UH2,SFA_VH2,SFA_FL,SFA_EL2}; launch(SIK_RELAX,a,13,ny,nx);}
        if(gen && (P.gsw&14)!=0)
        {const int a[12]={SIA_GEN,SFA_UH0,SFA_VH0,SFA_U,SFA_V,SFA_UH2,SFA_VH2,nh ? NHA_WH : SFA_UH0,En,Ln,SFA_DEP,Wn};
         launch(SIK_GENM,a,12,P.ngen,1);}
        {const int a[3]={SIA_HX,SFA_UH2,SIA_QX}; launch(SIK_XRELAX,a,3,ny,nx);}
        {const int a[3]={SIA_HY,SFA_VH2,SIA_QY}; launch(SIK_YRELAX,a,3,ny,nx);}
        if(nh)
        {const int a[3]={SIA_NB,NHA_WH,NHA_P}; launch(NHK_RELAX,a,3,ny,nx);}
    }
}

//  the wetting and drying sweep at the end of the step
void sflow_device::si_sweep()
{
    const int En=SFA_ETA0+1-le, Ln=SFA_EL0+1-le;
    const int W=SFA_WET0+wc, Wn=SFA_WET0+1-wc;

    //  the wetting and drying sweep at the end of the step (sflow_f: sflow_eta::depth_update), flags only: the
    //  scheme keeps the water of a cell that dries (si_restore).  The flags of the sweep are in the array of the
    //  start of the step again, the ones before it in the other (pull: the film and the diagnostics of the output).
    //  The momentum of a cell the sweep dried goes at the start of the next step (above). F 50 2/3: the sweep sees the
    //  wet cells of the outflow sides at the level of the outflow (sflow_eta::depth_update), their level is restored
    //  after it
    if(nout>0)
    {const int a[6]={SIA_OL,En,Ln,Wn,SIA_OLV,SFA_DEP}; launch(SFK_OUTLV,a,6,nout,1);}
    P.nofilm=1;
    {const int a[7]={En,Ln,SFA_DEP,Wn,SFA_TMP,SFA_FL,SFA_EWT}; launch(SFK_WETDRY_A,a,7);}
    {const int a[8]={En,Ln,SFA_DEP,Wn,SFA_TMP,W,SFA_FL,SFA_EWT}; launch(SFK_WETDRY_B,a,8);}
    P.nofilm=0;
    if(nout>0)
    {const int a[4]={SIA_OL,En,Ln,SIA_OLV}; launch(SFK_OUTRS,a,4,nout,1);}

    le=1-le;
    sfirst=false;
}

//  --------------------------------------------------------- the time step
//  sflow_timestep_SI: dt = min( 2 N 47/max(flowfac (|u|/dx + |v|/dy)), cap ), the cap A 228 in seconds or the
//  gravity wave Courant number (10; A 228 < 0: -A 228) over the wet cells
//  the launches of the reduction of si_timestep (several devices: all start, then each finishes its time step)
void sflow_device::si_timestep_launch()
{
    if(tslaunched)
    return;
    tslaunched=true;

    //  F 50 2/3: the time step of the CPU sees the wet cells of the outflow sides at the level of the outflow
    //  (sflow_eta::depth_update sets it before sflow_timestep_SI, for the cells wet before its sweep: the flags before
    //  the sweep at the end of the step); the level of these cells is restored after the reduction
    if(nout>0)
    {const int a[6]={SIA_OL,SFA_ETA0+le,SFA_EL0+le,SFA_WET0+1-wc,SIA_OLV,SFA_DEP}; launch(SFK_OUTLV,a,6,nout,1);}

    {
        const int a[15]={SFA_ETA0+le,SFA_EL0+le,dpa(),SFA_U,SFA_V,SFA_WET0+wc,SFA_ETA0+1-le,SFA_EL0+1-le,SIA_D,SIA_AX,SIA_AY,
                         SFA_RDX,SFA_RDY,SIA_RED,SFA_MET};
        launch(SIK_REDUCE,a,15,nb,nx);
    }

    //  the viscosity of A 212 1, the solves of A 260 1/2 in the next step
    if(tdf)
    tu_reduce(SFA_WET0+wc);

    if(nout>0)
    {const int a[4]={SIA_OL,SFA_ETA0+le,SFA_EL0+le,SIA_OLV}; launch(SFK_OUTRS,a,4,nout,1);}
}

bool sflow_device::si_timestep(lexer *p,ghostcell *pgc)
{
    si_timestep_launch();
    tslaunched=false;

    const double t0=si_now();
    const bool good=be->sync(fail);
    twait+=si_now()-t0;
    ++nsync;

    double sg=0.0, cp=0.0, hm=0.0, um=0.0, vm=0.0, bad=0.0, vol=0.0;
    const long nr=(long)nx*nb;
    for(long r=0;r<nr;++r)
    {
        sg=std::max(sg,get(SIA_RED,8*r));
        cp=std::max(cp,get(SIA_RED,8*r+1));
        hm=std::max(hm,get(SIA_RED,8*r+2));
        um=std::max(um,get(SIA_RED,8*r+3));
        vm=std::max(vm,get(SIA_RED,8*r+4));
        bad+=get(SIA_RED,8*r+5);
        vol+=get(SIA_RED,8*r+6);
    }

    //  the volume of the step without the level of the outflow (the reduction above saw it)
    if(nout>0)
    {
        const unsigned char *wb=(const unsigned char*)(base+off[SFA_WET0+1-wc]);
        const double lv=P.lvo + ((P.mode&2)!=0 ? P.lvl : 0.0);

        for(int k=0;k<nout;++k)
        {
            const long q=olq[k];

            if(wb[q]!=1)
            continue;

            const int i=int(q/nj)-3, j=int(q%nj)-3;
            const double d=get(SFA_DEP,q);
            const double h0=(get(SIA_OLV,2*k) + d) + get(SIA_OLV,2*k+1);
            const double h1=lv + d;

            //  a free outfall keeps its level (sfl_outlevel)
            if(h1<=p->A244)
            continue;

            const double ar=P.curv!=0 ? get(SFA_MET,7*q+6) : 1.0/(get(SFA_RDX,i+3)*get(SFA_RDY,j+3));
            vol-=(std::max(h1,0.0) - std::max(h0,0.0))*ar;
        }
    }

    p->dt_old=p->dt;
    p->umax=um;
    p->vmax=vm;
    p->viscmax=0.0;
    svol=vol;

    if(!good || bad>0.0 || !(sg==sg))
    {
        p->umax=p->vmax=NAN;
        return false;
    }

    double cmin=sg>0.0 ? 1.0/sg : 1.0e20;

    //  A 212 1: dt <= 0.2/(nu (1/dx^2 + 1/dy^2)) (sflow_timestep_SI)
    if(dexp)
    cmin=std::min(cmin,tu_dtv(p)/(2.0*p->N47));

    //  X 10 3: the moving pressure travels at most about one cell per step (sflow_timestep_SI)
    if(p->X10==3)
    {
        const double us=fabs(p->ufbi)/p->DXM + p->y_dir*fabs(p->vfbi)/p->DXM;

        if(us>1.0e-20)
        cmin=std::min(cmin,1.0/us);
    }
    //  (no wet cell anywhere: the step of a film of A 244, as sflow_timestep_SI)
    const double cap=dtcap>0.0 ? dtcap : (cp>0.0 ? (nh ? 1.0/(wavecr*cp) : wavecr/cp) : sflow_timestep_SI::wave_cap(p,p->DXM,p->A244));

    p->dt=std::min(p->N47*2.0*cmin,cap);
    p->dt=pgc->timesync(p->dt);

    return true;
}

//  ------------------------------------------------- multi-block grids (sflow_f_device_mb.cpp)
//  the eta system over all blocks: the rows of this grid (1) and the cells around it and the ring (0)
void sflow_device::mb_mask(const std::vector<char> &row)
{
    unsigned char *m=(unsigned char*)(base+off[SIA_MBM]);
    for(long q=0;q<N;++q)
    m[q]=(q<(long)row.size() && row[q]) ? 1 : 0;
}

void sflow_device::mb_si_rows(int pass)
{
    //  A 233 1: the first solve from the extrapolated level (the cells around the grid filled by the host before)
    if(pass==0 && sguse)
    si_rows_guess(true);
    else
    si_rows(pass,0.0);
    si_level(0);
    {const int a[2]={SIA_R,SIA_MBM}; launch(SIK_MBMASK,a,2,ny,nx);}
}

void sflow_device::mb_prec_dot(int slot)
{
    si_vcycle();
    si_level(0);
    //  mb_fuse: z not masked - the V cycle starts from zero (sil_smooth0 sets every cell), r is zero outside the rows (so
    //  are their terms of r.z), the update of p and the copies of the directions take z on rows only
    if(!xfuse)
    {const int a[2]={SIA_Z,SIA_MBM}; launch(SIK_MBMASK,a,2,ny,nx);}
    si_dots(SIA_R,SIA_Z,slot);
}

void sflow_device::mb_pupd(int col,int slot)
{
    si_level(0);
    P.col=col;
    P.slot=slot;
    {const int a[3]={SIA_SC,SIA_Z,SIA_PP}; launch(SIK_PUPD,a,3,ny,nx);}
    P.col=0;
}

void sflow_device::mb_ap_dot()
{
    si_level(0);
    if(xfuse)
    {const int a[6]={SIA_PP,SIA_AXS,SIA_AYS,SIA_DG,SIA_AP,SIA_MBM}; launch(SIK_APM,a,6,ny,nx);}
    else
    {
    {const int a[5]={SIA_PP,SIA_AXS,SIA_AYS,SIA_DG,SIA_AP}; launch(SIK_AP,a,5,ny,nx);}
    {const int a[2]={SIA_AP,SIA_MBM}; launch(SIK_MBMASK,a,2,ny,nx);}
    }
    {const int a[3]={SIA_PP,SIA_AP,SIA_PART1}; launch(SIK_DOT,a,3,snb,nx);}
    si_sums(SIA_PART1,SIA_ROW1,0);
}

void sflow_device::mb_xr(int slot)
{
    si_level(0);
    P.ctol=0.0;
    P.slot=slot;
    {const int a[5]={SIA_SC,SIA_PP,SIA_AP,SIA_D,SIA_R}; launch(SIK_XR,a,5,ny,nx);}
}

//  the pattern of a pass of the wetting and drying iteration (si_solve): the new pattern, the dry rows without an exit,
//  the islands made wet; waits for the device
void sflow_device::mb_pupd_rows(int col,int slot)
{
    si_level(0);
    P.col=col;
    P.slot=slot;
    {const int a[4]={SIA_SC,SIA_Z,SIA_PP,SIA_MBM}; launch(SIK_PUPDM,a,4,ny,nx);}
    P.col=0;
}

namespace
{
template<class R> void mb_fill_pp_r(char *dbase,long dpp,const char *sbase,long spp,long sz,long ssc,
                                    const std::vector<long> &dq,const std::vector<long> &sq,int col,int slot)
{
    R *p=(R*)(dbase+dpp);
    const R *ps=(const R*)(sbase+spp), *zs=(const R*)(sbase+sz), *sc=(const R*)(sbase+ssc);
    const R old=sc[slot];
    const R be=(col==0 && old>R(0)) ? sc[5-slot]/old : R(0);

    for(size_t m=0;m<dq.size();++m)
    p[dq[m]]=zs[sq[m]] + be*ps[sq[m]];
}
}

void sflow_device::mb_fill_pp(const sflow_device &src,const std::vector<long> &dq,const std::vector<long> &sq,int col,int slot)
{
    if(bits==32)
    mb_fill_pp_r<float>(base,off[SIA_PP],src.base,src.off[SIA_PP],src.off[SIA_Z],src.off[SIA_SC],dq,sq,col,slot);
    else
    mb_fill_pp_r<double>(base,off[SIA_PP],src.base,src.off[SIA_PP],src.off[SIA_Z],src.off[SIA_SC],dq,sq,col,slot);
}

void sflow_device::mb_wd_pass()
{
    mb_wd_begin();
    mb_wd_end();
}

void sflow_device::mb_wd_begin()
{
    const int E=SFA_ETA0+le, L=SFA_EL0+le;

    si_level(0);
    {const int a[9]={E,L,SFA_DEP,SIA_D,SIA_AXS,SIA_AYS,SIA_BD,SIA_PW,SIA_PW0}; launch(SIK_WDUPD,a,9,ny,nx);}
    {const int a[5]={SIA_AXS,SIA_AYS,SIA_BD,SIA_PW,SIA_RCH}; launch(SIK_WDSEED,a,5,ny,nx);}
    for(int s=0;s<4;++s)
    {const int a[3]={SIA_AXS,SIA_AYS,SIA_RCH}; launch(SIK_WDREACH,a,3,ny,nx);}

    P.col=0;
    {const int a[5]={SIA_PW,SIA_PW0,SIA_RCH,SIA_PART1,SIA_PART2}; launch(SIK_WDCOUNT,a,5,snb,nx);}
    si_sums(SIA_PART1,SIA_ROW1,16);
    si_sums(SIA_PART2,SIA_ROW2,17);
    P.col=1;
    {const int a[5]={SIA_PW,SIA_PW0,SIA_RCH,SIA_PART1,SIA_PART2}; launch(SIK_WDCOUNT,a,5,snb,nx);}
    si_sums(SIA_PART1,SIA_ROW1,18);
    P.col=0;
}

void sflow_device::mb_wd_end()
{
    bool good=wait();
    sdry=(long)(get(SIA_SC,17) + 0.5);
    double left=get(SIA_SC,18);

    while(good && left>0.0)
    {
        for(int s=0;s<8;++s)
        {const int a[3]={SIA_AXS,SIA_AYS,SIA_RCH}; launch(SIK_WDREACH,a,3,ny,nx);}

        P.col=1;
        {const int a[5]={SIA_PW,SIA_PW0,SIA_RCH,SIA_PART1,SIA_PART2}; launch(SIK_WDCOUNT,a,5,snb,nx);}
        si_sums(SIA_PART1,SIA_ROW1,18);
        P.col=0;

        good=wait();
        const double now=get(SIA_SC,18);
        if(now==left)
        break;
        left=now;
    }

    if(good && left>0.0)
    si_islands(sdry);
}

namespace
{
template<class R> long mb_changed_r(const char *base,long pw,long pw0,const std::vector<long> &rows)
{
    const R *a=(const R*)(base+pw), *b=(const R*)(base+pw0);
    long n=0;
    for(long q : rows)
    n+=((a[q]>R(0.5)) != (b[q]>R(0.5))) ? 1 : 0;
    return n;
}
}

long sflow_device::mb_changed(const std::vector<long> &rows) const
{
    if(bits==32)
    return mb_changed_r<float>(base,off[SIA_PW],off[SIA_PW0],rows);
    return mb_changed_r<double>(base,off[SIA_PW],off[SIA_PW0],rows);
}

//  ------------------------------------------------- multi-block grids with the GPU alone
//  a launch whose arguments n are the arrays arr[n] of the grids dv[n] (one command stream, sflow_device_backend::share)
void sflow_device::xlaunch(int k,int na,const sflow_device *const *dv,const int *arr,int gx,int gy)
{
    sfl_launch L;
    L.k=k;
    L.na=na;
    L.gx=gx;
    L.gy=gy;
    long ao[32];
    sflow_device_backend *own[32];
    for(int n=0;n<na;++n)
    {
        ao[n]=dv[n]->off[arr[n]];
        own[n]=dv[n]==this ? nullptr : dv[n]->be;
        L.a[n]=n;
    }

    const double t0=si_now();
    be->launch_x(P,L,ao,own);
    if(prof)
    {
        std::string e;
        const double g0=be->busy();
        be->sync(e);
        const double g1=be->busy();
        ktime[k]+=(g1>0.0) ? g1-g0 : si_now()-t0;
        ++kcnt[k];
    }
    tlaunch+=si_now()-t0;
    ++nlaunch;
}

void sflow_device::mb_share(sflow_device &lead)
{
    if(&lead!=this)
    be->share(lead.be);
}

void sflow_device::mb_xlist(const std::vector<long> &dq,const std::vector<long> &sq,long at)
{
    for(size_t m=0;m<dq.size();++m)
    {
        set(SIA_XQD,at+(long)m,(double)dq[m]);
        set(SIA_XQS,at+(long)m,(double)sq[m]);
    }
}

void sflow_device::mb_xcopy(const sflow_device &src,const std::vector<int> &a,const std::vector<int> &ab,long at,long n)
{
    if(n<=0)
    return;

    const int lx=P.lx, ly=P.ly, col=P.col;
    P.lx=(int)at;
    P.ly=(int)n;

    for(size_t k0=0;k0<a.size();k0+=6)
    {
        const int m=(int)std::min<size_t>(6,a.size()-k0);
        const sflow_device *dv[14];
        int arr[14];
        dv[0]=this; arr[0]=SIA_XQD;
        dv[1]=this; arr[1]=SIA_XQS;
        for(int r=0;r<6;++r)
        {
            const int k=a[k0+(r<m ? r : 0)];
            dv[2+2*r]=this; arr[2+2*r]=k;
            dv[3+2*r]=&src; arr[3+2*r]=k;
        }
        P.col=m;
        xlaunch(SIK_XCP,14,dv,arr,(int)n,1);
    }

    for(size_t k0=0;k0<ab.size();k0+=2)
    {
        const int m=(int)std::min<size_t>(2,ab.size()-k0);
        const sflow_device *dv[6];
        int arr[6];
        dv[0]=this; arr[0]=SIA_XQD;
        dv[1]=this; arr[1]=SIA_XQS;
        for(int r=0;r<2;++r)
        {
            const int k=ab[k0+(r<m ? r : 0)];
            dv[2+2*r]=this; arr[2+2*r]=k;
            dv[3+2*r]=&src; arr[3+2*r]=k;
        }
        P.col=m;
        xlaunch(SIK_XCPB,6,dv,arr,(int)n,1);
    }

    P.lx=lx; P.ly=ly; P.col=col;
}

void sflow_device::mb_xfill_pp(const sflow_device &src,long at,long n,int col,int slot)
{
    if(n<=0)
    return;

    const int lx=P.lx, ly=P.ly, c0=P.col, s0=P.slot;
    P.lx=(int)at;
    P.ly=(int)n;
    P.col=col;
    P.slot=slot;
    const sflow_device *dv[6]={this,this,this,&src,&src,&src};
    const int arr[6]={SIA_XQD,SIA_XQS,SIA_PP,SIA_PP,SIA_Z,SIA_SC};
    xlaunch(SIK_XFPP,6,dv,arr,(int)n,1);
    P.lx=lx; P.ly=ly; P.col=c0; P.slot=s0;
}

void sflow_device::mb_xsum(const std::vector<sflow_device*> &D,int s0,int s1)
{
    sflow_device &d=*D[0];
    const int lx=d.P.lx, col=d.P.col, slot=d.P.slot;
    const sflow_device *dv[16];
    int arr[16];
    for(int n=0;n<16;++n)
    {
        dv[n]=D[n<(int)D.size() ? n : 0];
        arr[n]=SIA_SC;
    }
    d.P.lx=(int)D.size();
    d.P.slot=s0;
    d.P.col=s1;
    d.xlaunch(SIK_XSUM,16,dv,arr,1,1);
    d.P.lx=lx; d.P.col=col; d.P.slot=slot;
}

void sflow_device::mb_cgini(double r0)
{
    const double c=P.c;
    P.c=r0>=0.0 ? r0 : (sguse ? -2.0 : -1.0);
    {const int a[1]={SIA_SC}; launch(XK_CGINI,a,1,1,1);}
    P.c=c;
}

void sflow_device::mb_xr_tol(int slot,double ctol)
{
    si_level(0);
    P.ctol=ctol;
    P.slot=slot;
    {const int a[5]={SIA_SC,SIA_PP,SIA_AP,SIA_D,SIA_R}; launch(SIK_XR,a,5,ny,nx);}
    P.ctol=0.0;
}

void sflow_device::mb_xcopy_swept(const sflow_device &src,long at,long n)
{
    if(n<=0)
    return;

    const int lx=P.lx, ly=P.ly, col=P.col;
    P.lx=(int)at;
    P.ly=(int)n;
    P.col=1;
    const sflow_device *dv[6]={this,this,this,&src,this,&src};
    const int arr[6]={SIA_XQD,SIA_XQS,SFA_WET0+1-wc,SFA_WET0+src.wc,SFA_WET0+1-wc,SFA_WET0+src.wc};
    xlaunch(SIK_XCPB,6,dv,arr,(int)n,1);
    P.lx=lx; P.ly=ly; P.col=col;
}

void sflow_device::mb_copy_swept(const sflow_device &src,const std::vector<long> &dq,const std::vector<long> &sq)
{
    unsigned char *d=(unsigned char*)(base+off[SFA_WET0+1-wc]);
    const unsigned char *s=(const unsigned char*)(src.base+src.off[SFA_WET0+src.wc]);
    for(size_t m=0;m<dq.size();++m)
    d[dq[m]]=s[sq[m]];
}

void sflow_device::mb_copy_arrays(const sflow_device &src,const std::vector<int> &a,const std::vector<int> &ab,
                                  const std::vector<long> &dq,const std::vector<long> &sq)
{
    const size_t w=bits/8, n=dq.size();

    for(int k : a)
    {
        char *d=base+off[k];
        const char *s=src.base+src.off[k];
        for(size_t m=0;m<n;++m)
        std::memcpy(d+w*dq[m],s+w*sq[m],w);
    }

    for(int k : ab)
    {
        unsigned char *d=(unsigned char*)(base+off[k]);
        const unsigned char *s=(const unsigned char*)(src.base+src.off[k]);
        for(size_t m=0;m<n;++m)
        d[dq[m]]=s[sq[m]];
    }
}
