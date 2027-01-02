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
#include"sflow_device_si_kernels.h"
#include"lexer.h"
#include"fdm2D.h"
#include<chrono>
#include<cmath>
#include<cstdlib>
#include<vector>

//  SFLOW on a device (N 60), semi-implicit step with the non-hydrostatic pressure (A 220 2/3;
//  sflow_momentum_SI_nh.cpp): the level and the pressure from one coupled system.
//
//  The unknowns of a cell are the increment d of the level over the step and P = p/W 1.  The operator is the one of
//  nh_solve; what it does with the level of t^n is in the constants, built from differences of the two numbers of
//  the level, so that single precision is spent on the increment only.  FGMRES(m), right-preconditioned as
//  nh_solve: the level eliminated in the cell, then one multigrid V(1,1) cycle for the 5-point matrix of psi (its
//  coarse rows from the fine ones; the matrix is not symmetric) and red-black sweeps for the one of the A 220 3
//  term.  The scalars of the orthogonalisation stay on the device; the host waits once per iteration for the column
//  of the Hessenberg matrix.  The tolerance is the one of nh_solve, relative to the right-hand side of the system
//  for the level (b + A eta^n).  The wetting and drying iteration (A 229) solves the system of the new wet pattern
//  from the last solution until the pattern stays.
//
//  Measured on its own in validation/10_nh_ship of the Metal GPU work (Apple M3 Max, ship case, 1.85 M cells:
//  43 ms against 257 ms of nh_solve on 12 ranks).

namespace
{
    double nh_now()
    {
        return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
    }
}

void sflow_device::nh_ini(lexer *p)
{
    P.nh=0;
    P.lap=0;

    if(!nh)
    return;

    const double adisp=(p->A220==3) ? std::max(p->A224,1.0) : 1.0;

    P.nh=p->A220;
    P.ncc=(int)N;        // the 18 numbers of a cell of NHA_CC in planes: a kernel reads only the ones it needs
    P.hq=P.sht!=0 ? 0 : 1;   // the depth of the pressure terms of the faces at t^{n+1/2} (A 210 12/13; not with the sheets of HYDRO)
    P.adisp=adisp;
    P.cwn=1.5/adisp;
    P.bdisp=(adisp - 1.0)/3.0;
    P.kw=2.0*3.14159265358979323846/10.0;

    //  sflow_timestep_SI: W H is advected with Adams-Bashforth 2, the advective limit is halved (flowfac); the cap
    //  without A 228 > 0 is N steps per period of a wave of 10 cells (wave_cap; A 228 < 0: N = -A 228)
    P.ff*=2.0;

    //  the stage state of fast flow (A 236) belongs to the hydrostatic step (sflow_momentum_SI::fast_on)
    P.fast=0;
    P.ffm=0.0;
    wavecr=(p->A228<0.0) ? -p->A228 : 20.0;

    //  the tolerance of nh_solve (in double too: a tighter solve than the CPU's moves a wetting front by more than
    //  the tolerance); REEF3D_SFLOW_DEVICE_NHTOL sets another one
    nhtol=1.0e-6;
    if(const char *e=getenv("REEF3D_SFLOW_DEVICE_NHTOL"))
    nhtol=atof(e);
    if(const char *e=getenv("REEF3D_SFLOW_DEVICE_NHLEV"))
    nhl=std::max(1,std::min(atoi(e),nhl));
    if(const char *e=getenv("REEF3D_SFLOW_DEVICE_NHNU"))
    nhnu=std::max(1,atoi(e));
}

//  W H and the pressure of the host (a restart, or zero)
void sflow_device::nh_push(lexer *p,fdm2D *b)
{
    for(long q=0;q<N;++q)
    {
        const double P0=b->press.V[q]/p->W1;

        set(NHA_WH,q,b->WH.V[q]);
        set(NHA_P,q,P0);
        set(NHA_PO,q,P0);
    }
}

//  half a red-black sweep; a[2]: the matrix of the level by colour (nhs_pack)
void sflow_device::nh_half(const int *a,int col)
{
    P.col=col;
    launch(NHK_SMOOTH_P,a,3,(P.ly+1)/2,P.lx);
}

//  a.b of two vectors (d and P parts) -> scalar slot
void sflow_device::nh_dot(int ae,int ap,int be_,int bp,int slot)
{
    si_level(0);
    {const int a[5]={ae,ap,be_,bp,SIA_PART1}; launch(NHK_DOT,a,5,snb,nx);}
    P.slot=slot;

    //  the three launches of the sum in one of one group (sil_sums, the same numbers)
    if(cfuse)
    {
        const int a[3]={SIA_PART1,SIA_ROW1,NHA_SC};
        launch_one(SIK_SUMS,a,3,1024);
        return;
    }

    {const int a[2]={SIA_PART1,SIA_ROW1}; launch(SIK_SUM1,a,2,nx,1);}
    {const int a[1]={SIA_ROW1}; launch(SIK_SUM2A,a,1,64,1);}
    {const int a[2]={SIA_ROW1,NHA_SC}; launch(SIK_SUM2,a,2,1,1);}
}

//  y = A x (nh_solve: apply without the constants)
void sflow_device::nh_apply(int e,int p,int ye,int yp)
{
    const int bd=P.bdisp>0.0 ? 1 : 0;

    if(bd==1)
    {const int a[3]={e,NHA_CC,NHA_LP}; launch(NHK_LAP,a,3,ny,nx);}

    //  the faces of a cell in the pass of its row (nhs_rows_f: nhs_xface, nhs_yface, nhs_rows)
    P.lap=bd;
    {const int a[9]={e,p,NHA_LP,NHA_CX,NHA_CY,NHA_CC,SIA_PW,ye,yp}; launch(NHK_ROWS_F,a,9,ny,nx);}
    P.lap=0;
}

//  x0 = M^-1 b0 for the matrix of psi: one V cycle from zero, red-black before and black-red after the coarse level; the
//  coarse levels from the first one (not level 0) of at most cmax cells on, up to four, in one launch of one group
//  (nhs_coarse, the same operations, as si_vcycle)
void sflow_device::nh_vcycle(int x0,int b0)
{
    int l0=nhl;
    if(cfuse)
    for(int l=1;l<nhl;++l)
    if((long)slx[l]*sly[l]<=cmax)
    {
        l0=std::max(l,nhl-4);
        break;
    }

    for(int l=0;l<nhl;++l)
    {
        if(l==l0)
        {
            si_level(l0);
            P.nlv=nhl-l0;
            P.nnu=nhnu;
            P.nnc=nhnc;
            int a[16];
            for(int k=0;k<4;++k)
            {
                const int lk=std::min(l0+k,nhl-1);
                a[4*k]=nh_c5(lk)+1; a[4*k+1]=nh_c5(lk)+2; a[4*k+2]=nh_p5(lk); a[4*k+3]=nh_c5(lk);
            }
            launch_one(NHK_COARSE,a,16,1024);
            P.nlv=0;
            break;
        }

        si_level(l);
        const int a[3]={l==0 ? x0 : nh_c5(l)+1,l==0 ? b0 : nh_c5(l)+2,nh_p5(l)};
        const int r[3]={a[0],a[1],l==0 ? (int)NHA_M5 : nh_c5(l)};
        const bool last=(l==nhl-1);
        const int n=last ? nhnc : nhnu;

        for(int s=0;s<n;++s){nh_half(a,s==0 ? 2 : 0); nh_half(a,1);}

        if(last)
        {
            //  back: the half sweep of colour 1 again would change nothing
            for(int s=0;s<n;++s){if(s>0) nh_half(a,1); nh_half(a,0);}
            break;
        }

        //  the residuals of the fine cells (those of colour 1 are zero after its half sweep), summed
        si_level(l+1);
        P.j2=sly[l] + (l==0 ? 6 : 2);
        P.g2=(l==0) ? 3 : 1;
        const int rr[4]={r[0],r[1],r[2],nh_c5(l+1)+2};
        launch(NHK_RESREST,rr,4,sly[l+1],slx[l+1]);
    }

    for(int l=(l0<nhl ? l0-1 : nhl-2);l>=0;--l)
    {
        si_level(l);
        P.j2=sly[l+1] + 2;
        P.g2=1;
        const int a[3]={l==0 ? x0 : nh_c5(l)+1,l==0 ? b0 : nh_c5(l)+2,nh_p5(l)};
        {const int r[2]={nh_c5(l+1)+1,a[0]}; launch(NHK_PROLONG,r,2,sly[l],slx[l]);}
        for(int s=0;s<nhnu;++s){nh_half(a,1); nh_half(a,0);}
    }

    si_level(0);
    P.col=0;
}

//  z = M^-1 v (nh_solve: precond)
void sflow_device::nh_precond(int ve,int vp,int ze,int zp)
{
    //  nhs_pre_b, the faces and nhs_pre_r in one pass (nhs_pre_br)
    P.lap=0;
    {const int a[6]={ve,vp,NHA_CC,NHA_CX,NHA_CY,NHA_R}; launch(NHK_PRE_BR,a,6,ny,nx);}

    nh_vcycle(NHA_ZA,NHA_R);
    int z=NHA_ZA;

    //  A 220 3: the matrix I - div(rho grad) is strongly diagonally dominant, a few half sweeps from zero
    if(P.bdisp>0.0 && nhh2>0)
    {
        si_level(0);
        const int a[3]={NHA_ZB,NHA_ZA,nh_p5(nhl)};
        for(int s=0;s<nhh2;++s) nh_half(a,s==0 ? 2 : (s&1));
        P.col=0;
        z=NHA_ZB;
    }

    {const int a[6]={ve,vp,z,NHA_CC,ze,zp}; launch(NHK_PRE_ZB,a,6,ny,nx);}
}

//  waits for the device; false if it failed
bool sflow_device::nh_wait(double *sc,int n,int at)
{
    const double t0=nh_now();
    const bool good=be->sync(fail);
    twait+=nh_now()-t0;
    ++nsync;

    if(good && sc!=nullptr)
    for(int k=0;k<n;++k)
    sc[k]=get(NHA_SC,at+k);

    return good;
}

//  the predictor of W H, the bed acceleration, the cells and faces of the coupled system (nh_predictor, nh_assemble);
//  after the eta system of the step is assembled (sis_xasm, sis_yasm, sis_rhs)
void sflow_device::nh_assemble(int E,int L,int W)
{
    {const int a[22]={E,L,SFA_DEP,W,NHA_WH,NHA_AWO,NHA_WHP,SIA_QXN,SIA_QYN,SFA_UH0,SFA_VH0,NHA_NU,NHA_NV,NHA_UM1,NHA_VM1,
                      NHA_ACT,SFA_RDX,SFA_RDY,SIA_PW,SIA_DWC,SFA_FL,SFA_MET};
     launch(NHK_PRE,a,22,ny,nx);}
    {const int a[26]={E,L,SFA_DEP,SFA_U,SFA_V,NHA_NU,NHA_NV,NHA_UM1,NHA_VM1,NHA_ACT,SFA_ETA2,SIA_WLQ,NHA_WHP,NHA_PHI,NHA_LC0,
                      NHA_CC,NHA_CST,SFA_RDX,SFA_RDY,SIA_DPX,SIA_DPY,W,SFA_FL,SFA_MET,SIA_CG,SIA_SPS};
     launch(NHK_PHI,a,26,ny,nx);}
    {const int a[22]={E,L,SFA_DEP,SIA_HX,SIA_ALX,SIA_AX,SIA_QXE,SFA_ETA2,SIA_WLQ,NHA_PHI,NHA_LC0,NHA_ACT,NHA_CX,NHA_K1X,
                      NHA_K2X,SIA_DPX,SIA_SEX,SIA_HOC,NHA_P,NHA_PO,SFA_MET,SIA_CG};
     launch(NHK_XCOEF,a,22,ny,nx+1);}
    {const int a[22]={E,L,SFA_DEP,SIA_HY,SIA_ALY,SIA_AY,SIA_QYE,SFA_ETA2,SIA_WLQ,NHA_PHI,NHA_LC0,NHA_ACT,NHA_CY,NHA_K1Y,
                      NHA_K2Y,SIA_DPY,SIA_SEY,SIA_HOC,NHA_P,NHA_PO,SFA_MET,SIA_CG};
     launch(NHK_YCOEF,a,22,ny+1,nx);}
}

//  the coupled solve with the wetting and drying iteration; then the non-hydrostatic discharges of the faces
void sflow_device::nh_solve(int E,int L)
{
    const int m=nhm;
    const int maxit=300;
    std::vector<double> H((m+1)*m,0.0), cs(m,0.0), sn(m,0.0), g(m+1,0.0), yk(m,0.0), sc(m+2,0.0);

    nhit=0;
    nhwd=0;
    sdry=0;
    P.pass=0;

    for(int wd=0;wd<wdmax;++wd)
    {
        //  the matrices of the preconditioner (the one of psi has the wet pattern on its diagonal), its coarse rows
        si_level(0);
        {const int a[6]={NHA_CC,NHA_CX,NHA_CY,SIA_PW,NHA_M5,NHA_M2}; launch(NHK_MAT,a,6,ny,nx);}

        for(int l=1;l<nhl;++l)
        {
            si_level(l);
            P.j2=sly[l-1] + (l==1 ? 6 : 2);
            P.g2=(l==1) ? 3 : 1;
            const int a[2]={l==1 ? (int)NHA_M5 : nh_c5(l-1),nh_c5(l)};
            launch(NHK_COARSEN,a,2,sly[l],slx[l]);
        }
        //  the matrices by colour for the smoother (nhs_pack)
        for(int l=0;l<nhl;++l)
        {
            si_level(l);
            const int a[2]={l==0 ? (int)NHA_M5 : nh_c5(l),nh_p5(l)};
            launch(NHK_PACK,a,2,sly[l],slx[l]);
        }
        si_level(0);
        {const int a[2]={NHA_M2,nh_p5(nhl)}; launch(NHK_PACK,a,2,ny,nx);}

        //  right-hand side; the first pass: the start values (d and P extrapolated), later passes go on from the
        //  last solution
        {const int a[17]={E,L,SFA_DEP,SIA_PW,SIA_R1,NHA_K1X,NHA_K1Y,NHA_K2X,NHA_K2Y,NHA_CC,NHA_CST,SFA_EL2,NHA_BE,NHA_BP,
                          SIA_D,NHA_P,NHA_PO};
         launch(NHK_RHS,a,17,ny,nx);}
        P.pass=1;

        //  the norm of the right-hand side of nh_solve (unknown: the level): b + A (eta^n, 0)
        nh_apply(E,NHA_ZERO,NHA_YE,NHA_YP);
        nh_dot(NHA_BE,NHA_BP,NHA_BE,NHA_BP,m+4);
        nh_dot(NHA_BE,NHA_BP,NHA_YE,NHA_YP,m+5);
        nh_dot(NHA_YE,NHA_YP,NHA_YE,NHA_YP,m+6);

        double bn=-1.0, rel=1.0;
        int it=0;

        nhcounted=false;

        if(nhgs)
        nh_gmres(it,rel,bn,maxit,(wdmerge && wdmax>1) ? E : -1,L);

        else
        while(it<maxit)
        {
            nh_apply(SIA_D,NHA_P,NHA_YE,NHA_YP);
            {const int a[6]={NHA_BE,NHA_BP,NHA_YE,NHA_YP,nh_v(0),nh_v(1)}; launch(NHK_RES,a,6,ny,nx);}
            nh_dot(nh_v(0),nh_v(1),nh_v(0),nh_v(1),0);

            if(!nh_wait(sc.data(),1,0))
            return;

            if(bn<0.0)
            {
                double b3[3];
                for(int k=0;k<3;++k) b3[k]=get(NHA_SC,m+4+k);
                bn=std::sqrt(std::max(b3[0] + 2.0*b3[1] + b3[2],0.0));
                bn=std::max(bn,1.0e-30);
            }

            const double beta=std::sqrt(std::max(sc[0],0.0));
            rel=beta/bn;

            if(!(beta>nhtol*bn))
            break;

            P.slot=0;
            {const int a[3]={NHA_SC,nh_v(0),nh_v(1)}; launch(NHK_SCALE,a,3,ny,nx);}
            std::fill(g.begin(),g.end(),0.0);
            g[0]=beta;

            int jj=0;
            for(;jj<m && it<maxit;++jj,++it)
            {
                const int vj=nh_v(2*jj), vn=nh_v(2*(jj+1)), zj=nh_z(2*jj);

                nh_precond(vj,vj+1,zj,zj+1);
                nh_apply(zj,zj+1,vn,vn+1);

                //  modified Gram-Schmidt with the scalars on the device
                for(int l=0;l<=jj;++l)
                {
                    const int vl=nh_v(2*l);
                    nh_dot(vn,vn+1,vl,vl+1,1+l);
                    P.slot=1+l;
                    {const int a[5]={NHA_SC,vl,vl+1,vn,vn+1}; launch(NHK_AXPY,a,5,ny,nx);}
                }

                nh_dot(vn,vn+1,vn,vn+1,2+jj);
                P.slot=2+jj;
                {const int a[3]={NHA_SC,vn,vn+1}; launch(NHK_SCALE,a,3,ny,nx);}

                if(!nh_wait(sc.data(),jj+2,1))
                return;

                for(int l=0;l<=jj;++l) H[l*m+jj]=sc[l];
                H[(jj+1)*m+jj]=std::sqrt(std::max(sc[jj+1],0.0));

                for(int l=0;l<jj;++l)
                {
                    const double t=cs[l]*H[l*m+jj] + sn[l]*H[(l+1)*m+jj];
                    H[(l+1)*m+jj]=-sn[l]*H[l*m+jj] + cs[l]*H[(l+1)*m+jj];
                    H[l*m+jj]=t;
                }

                const double a0=H[jj*m+jj], a1=H[(jj+1)*m+jj], rr=std::sqrt(a0*a0 + a1*a1);
                cs[jj]=rr>0.0 ? a0/rr : 1.0;
                sn[jj]=rr>0.0 ? a1/rr : 0.0;
                H[jj*m+jj]=rr;
                H[(jj+1)*m+jj]=0.0;
                g[jj+1]=-sn[jj]*g[jj];
                g[jj]=cs[jj]*g[jj];
                rel=std::fabs(g[jj+1])/bn;

                if(!(rel>nhtol))
                {
                    ++jj;
                    ++it;
                    break;
                }
            }

            //  x += sum y_l z_l
            for(int l=jj-1;l>=0;--l)
            {
                double s=g[l];
                for(int k=l+1;k<jj;++k) s-=H[l*m+k]*yk[k];
                yk[l]=H[l*m+l]!=0.0 ? s/H[l*m+l] : 0.0;
            }

            for(int l=0;l<jj;++l)
            {
                P.c=yk[l];
                const int a[4]={nh_z(2*l),nh_z(2*l)+1,SIA_D,NHA_P};
                launch(NHK_ADD,a,4,ny,nx);
            }
            P.c=0.0;

            if(jj>0 && !(rel>nhtol))
            break;
        }

        nhit+=it;
        ++nhwd;

        if(wdmax==1)
        break;

        //  the new wet pattern, the rows that changed and the dry rows (queued with the solve by nh_gmres)
        if(!nhcounted)
        {
            nh_counts(E,L);

            if(!nh_wait(nullptr,0,0))
            return;
        }

        const long change=(long)(get(SIA_SC,16) + 0.5);
        sdry=(long)(get(SIA_SC,17) + 0.5);

        if(change==0)
        break;
    }

    P.pass=0;
    siter=nhit;
    swd=nhwd;

    //  the non-hydrostatic part of q^{n+1} (nh_solve: qxN, qyN), with the A 220 3 term of the increment
    si_level(0);
    if(P.bdisp>0.0)
    {const int a[3]={SIA_D,NHA_CC,NHA_LP}; launch(NHK_LAP,a,3,ny,nx);}
    {const int a[6]={NHA_P,NHA_LP,NHA_CX,NHA_K1X,NHA_QNX,SFA_MET}; launch(NHK_XQN,a,6,ny,nx+1);}
    {const int a[6]={NHA_P,NHA_LP,NHA_CY,NHA_K1Y,NHA_QNY,SFA_MET}; launch(NHK_YQN,a,6,ny+1,nx);}
}

//  FGMRES(m) of nh_solve with its scalars on the device (nhs_gini, nhs_givens, nhs_ysolve, nhs_adds): the steps of a
//  cycle are queued as far as the prediction (the steps of the last solve) without a wait, then one wait; if not converged
//  then, one step and one wait at a time as before. The same arithmetic as nh_solve, in the precision of the device.
void sflow_device::nh_step(int jj)
{
    const int vj=nh_v(2*jj), vn=nh_v(2*(jj+1)), zj=nh_z(2*jj);

    nh_precond(vj,vj+1,zj,zj+1);
    nh_apply(zj,zj+1,vn,vn+1);

    for(int l=0;l<=jj;++l)
    {
        const int vl=nh_v(2*l);
        nh_dot(vn,vn+1,vl,vl+1,1+l);
        P.slot=1+l;
        {const int a[5]={NHA_SC,vl,vl+1,vn,vn+1}; launch(NHK_AXPY,a,5,ny,nx);}
    }

    nh_dot(vn,vn+1,vn,vn+1,2+jj);
    P.slot=2+jj;
    {const int a[3]={NHA_SC,vn,vn+1}; launch(NHK_SCALE,a,3,ny,nx);}

    P.slot=jj;
    {const int a[1]={NHA_SC}; launch(NHK_GIVENS,a,1,1,1);}
}

//  the new wet pattern (si_eta2D::wd_update), the numbers of the rows that changed and of the dry rows
void sflow_device::nh_counts(int E,int L)
{
    si_level(0);
    {const int a[9]={E,L,SFA_DEP,SIA_D,SIA_AXS,SIA_AYS,SIA_BD,SIA_PW,SIA_PW0}; launch(SIK_WDUPD,a,9,ny,nx);}
    P.col=0;
    {const int a[5]={SIA_PW,SIA_PW0,SIA_RCH,SIA_PART1,SIA_PART2}; launch(SIK_WDCOUNT,a,5,snb,nx);}
    si_sums(SIA_PART1,SIA_ROW1,16);
    si_sums(SIA_PART2,SIA_ROW2,17);
}

//  E >= 0: the device checks the convergence itself and the update of the solution and the counts of the new wet
//  pattern (nh_counts, with E, L) are queued behind the steps of the cycle, one wait for all (nhcounted).  The
//  update uses the step the device found the solve converged at (nhs_ysolve, P.col 1), the one the host would
//  take.  When the cycle did not converge the solution and the pattern before the update are restored (from
//  NHA_YE, NHA_YP, free until the next cycle) and the cycle goes on as without E
void sflow_device::nh_gmres(int &it,double &rel,double &bn,int maxit,int E,int L)
{
    const int m=nhm, g0=m+16;

    while(it<maxit)
    {
        nh_apply(SIA_D,NHA_P,NHA_YE,NHA_YP);
        {const int a[6]={NHA_BE,NHA_BP,NHA_YE,NHA_YP,nh_v(0),nh_v(1)}; launch(NHK_RES,a,6,ny,nx);}
        nh_dot(nh_v(0),nh_v(1),nh_v(0),nh_v(1),0);

        si_level(0);
        P.col=(bn<0.0) ? 1 : 0;
        P.c=nhtol;
        {const int a[1]={NHA_SC}; launch(NHK_GINI,a,1,1,1);}
        P.col=0;
        P.c=0.0;

        P.slot=0;
        {const int a[3]={NHA_SC,nh_v(0),nh_v(1)}; launch(NHK_SCALE,a,3,ny,nx);}

        const int K=std::max(1,std::min(std::min(nhpred,m),maxit-it));
        int jj=0;

        for(;jj<K;++jj)
        nh_step(jj);

        const bool merge=(E>=0);
        if(merge)
        {
            si_level(0);
            {const int a[2]={SIA_D,NHA_YE}; launch(XK_COPY,a,2,nj,ni);}
            {const int a[2]={NHA_P,NHA_YP}; launch(XK_COPY,a,2,nj,ni);}
            P.slot=K;
            P.col=1;
            {const int a[1]={NHA_SC}; launch(NHK_YSOLVE,a,1,1,1);}
            P.col=0;
            for(int l=0;l<K;++l)
            {
                P.slot=l;
                const int a[5]={NHA_SC,nh_z(2*l),nh_z(2*l)+1,SIA_D,NHA_P};
                launch(NHK_ADDS,a,5,ny,nx);
            }
            nh_counts(E,L);
        }

        double sc[8];
        if(!nh_wait(sc,8,g0))
        return;

        bn=sc[0];
        const double beta=sc[1];
        rel=sc[2];

        if(merge)
        {
            if(sc[3]!=0.0 && beta>nhtol*bn)
            {
                it+=int(sc[4]+0.5);
                nhpred=int(sc[4]+0.5) + nhpad;
                nhcounted=true;
                break;
            }

            si_level(0);
            {const int a[2]={NHA_YE,SIA_D}; launch(XK_COPY,a,2,nj,ni);}
            {const int a[2]={NHA_YP,NHA_P}; launch(XK_COPY,a,2,nj,ni);}
            {const int a[2]={SIA_PW,SIA_PW0}; launch(SIK_WDBACK,a,2,ny,nx);}
            E=-1;
        }

        //  converged at the start of the cycle: no update (as nh_solve)
        if(!(beta>nhtol*bn))
        {
            rel=beta/bn;
            break;
        }

        while(sc[3]==0.0 && jj<m && it+jj<maxit)
        {
            nh_step(jj);
            ++jj;
            if(!nh_wait(sc,8,g0))
            return;
            ++nhmore;
        }

        rel=sc[2];
        const int k=(sc[3]!=0.0) ? int(sc[4]+0.5) : jj;

        P.slot=k;
        {const int a[1]={NHA_SC}; launch(NHK_YSOLVE,a,1,1,1);}
        for(int l=0;l<k;++l)
        {
            P.slot=l;
            const int a[5]={NHA_SC,nh_z(2*l),nh_z(2*l)+1,SIA_D,NHA_P};
            launch(NHK_ADDS,a,5,ny,nx);
        }

        it+=k;
        nhpred=k + nhpad;

        if(sc[3]!=0.0)
        break;
    }
}
