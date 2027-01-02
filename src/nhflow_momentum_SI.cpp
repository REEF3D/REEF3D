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

#include"nhflow_momentum_SI.h"
#include"patchBC_interface.h"
#include"patchBC_codes.h"
#include"patch_obj.h"
#include"gcsl_yskip.h"
#include"nhflow_breaking.h"
#include"nhflow_breaking_profile.h"
#include"nhflow_stratification.h"
#include"seastate_nhflow.h"
#include"si_eta2D.h"
#include"bc_zone.h"
#include"geo_mesh.h"
#include"momentum_sink.h"
#include"lexer.h"
#include"fdm_nhf.h"
#include"slide2D.h"
#include"ghostcell.h"
#include"ioflow.h"
#include<limits>
#include<cstring>
#include"reefckpt.h"
#include"nhflow_reconstruct.h"
#include"nhflow_curv.h"
#include"sflow_curv.h"
#include"nhflow_diffusion.h"
#include"nhflow_fsf.h"
#include"nhflow_turbulence.h"
#include"vrans_nhflow.h"
#include"solver.h"
#include"solver2D.h"
#include"reefmg2D.h"
#include"si_tridiag2D.h"
#ifdef REEF3D_USE_HYPRE
#include"hypre_struct2D.h"
#endif
#include"wind_f.h"
#include"wind_v.h"
#include"met_forcing.h"
#include"nhflow_tracer_SI.h"
#include"nhflow_forcing.h"
#include"nhflow_fsf_body.h"
#include"nhflow_ice.h"
#include"open_edge.h"
#include<cstring>
#include<sys/stat.h>
#include<sys/types.h>

namespace
{
// the layers 0 .. knoz-1 of every column of the box. The layer face arrays (Qx, Qy, Qxn, Qyn, Tx, Ty and the fluxes
// Fx, Fy) are written there only: their vertical ghost entries stay 0, so these copies and sums are the full-array
// ones (in 1D with 2 layers, one fifth of the entries; the y ghost rows remain)
template<class F> inline void layer_loop(lexer *p, F &&fn)
{
    const int K = p->knoz;
    for(int a=0; a<p->imax; ++a)
    for(int c=0; c<p->jmax; ++c)
    {
    const size_t q0 = ((size_t)a*p->jmax + c)*p->kmax - p->kmin;
    for(int m=0; m<K; ++m)
    fn(q0+m);
    }
}

// the same for the private arrays of the step (their layout: lsi, lsj, lso and the columns lr: i from lr[0] to lr[1],
// j from lr[2] to lr[3], nhflow_momentum_SI.h)
template<class F> inline void player_loop(lexer *p, int lsi, int lsj, int lso, const int *lr, F &&fn)
{
    const int K = p->knoz;
    for(int a=lr[0]; a<lr[1]; ++a)
    for(int c=lr[2]; c<lr[3]; ++c)
    {
    const size_t q0 = (size_t)(lso + a*lsi + c*lsj);
    for(int m=0; m<K; ++m)
    fn(q0+m);
    }
}
}

nhflow_momentum_SI::nhflow_momentum_SI(lexer *p, fdm_nhf *d, ghostcell *pgc, sixdof *pp6dof, vrans_nhflow *ppvrans,
                                       nhflow_forcing *ppnhfdf, bool block)
                                    : nhflow_momentum_func(p,d,pgc),
                                      qx(p),qxn(p),qxE(p),Hx(p),alx(p),gmx(p),ax(p),kx(p),gx0(p),cx0(p),
                                      qy(p),qyn(p),qyE(p),Hy(p),aly(p),gmy(p),ay(p),ky(p),gy0(p),cy0(p),
                                      eta0(p),WL0(p),etaI(p),gmc(p),rhsW(p),bdiag(p),tS(p),tE(p),tA(p),hoC(p),hoE(p),
                                      WLk(p),etaB(p),WLb(p),wsrc(p),dfWL(p),dfEta(p),dfC(p),dfB(p),dfS(p),dfCs(p),dfAx(p),dfAy(p),fbfe(p),
                                      shA(p),shL(p),shx(p),shy(p)
{
    check(p);

    layout_ini(p,block);
    const int N = lN;

    double **arr[] = {&Qx,&Qy,&Qxn,&Qyn,&Tx,&Ty,&QAx,&QAy,&Rx,&Ry,&UH0,&VH0,&WH0,&UHa,&VHa,&WHa,&UHb,&VHb,&WHb,&UHp,&VHp,&WHp,
                      &UHD,&VHD,&WHD,&dUH,&dVH};

    for(double **a : arr)
    p->Darray_lazy(*a,N);

    sigma_ini(p,d,pgc,d->eta);

    p6dof = pp6dof;
    pnhfdf = ppnhfdf;
    pmfrc = ppnhfdf;
    pm6dof = pp6dof;
    pvrans = ppvrans;

    // 6DOF bodies with direct forcing (X 10 1, 2, 4; nhflow_momentum_SI_6dof.cpp)
    fbon = pnhfdf!=nullptr && p6dof!=nullptr && pnhfdf->floating_flag==1 && (p->X10==1 || p->X10==2 || p->X10==4);

    // the ship pressure (X 10 3; nhflow_momentum_SI_6dof.cpp)
    shipon = p6dof!=nullptr && p->X10==3;

    // nets (X 320; nhflow_momentum_SI_6dof.cpp)
    netson = p6dof!=nullptr && p->X320>0 && d->Fext!=nullptr;

    if(p->A570==0)
    pwind = new wind_v(p);

    if(p->A570>0)
    pwind = new wind_f(p);

    // atmospheric forcing (W 200) and Coriolis force (W 211)
    if(met_forcing::active(p))
    {
    pmet = new met_forcing(p,pgc);
    d->met = pmet;
    }

    psi = new si_eta2D(p);
    // the wetting and drying iteration of every solve from the pattern of the solve before (si_eta2D::wd_warm)
    psi->wd_warm = getenv("REEF3D_SI_WD_COLD")==nullptr;

    // tracers (A 600), density and its pressure gradient (A 620)
    if(p->A600>0)
    ptrc = new nhflow_tracer_SI(p,d,this);

    if(p->A620>0)
    {
    // full layout (IJK)
    double **ba[] = {&Bx,&By,&BFx,&BFy};
    for(double **a : ba)
    p->Darray_lazy(*a,fN);
    }

    // A 623 with the algebraic eddy viscosity A 547: its stability functions
    if(p->A623>0 && p->A560==0 && (p->A547_c>0.0 || p->A547_nu0>0.0))
    {
    p->Darray_lazy(KV,fN);
    p->Darray_lazy(N2,fN);
    }

    // A 627 + A 623 with a turbulence model: the floor damped by f_m(Ri)
    if(p->A627_c>0.0 && p->A623>0 && p->A560>0)
    p->Darray_lazy(N2,fN);

    // the 2D solver of the eta system: created with the first solve of one grid (new_solver2D); the
    // multi-block grid solves the eta system of all blocks together (nhflow_amr_si.cpp)
    psolv2D = nullptr;
    psi_iter = 0;
    psi_time = 0.0;
    patch = block;

    theta = p->A535;
    g = fabs(p->W22);
    rk = (p->A510==2)?2:3;

    // A 510 11 (inside A510 = 1): one stage, the advection by the BCG scheme with its source term (second order in
    // space and time), the transport and omega at t^{n+1/2}, Crank-Nicolson vertical advection (thv below)
    if(p->A510==1)
    {
    rk = 1;
    onestep = true;
    }

    // A 549 1: semi-Lagrangian advection, one stage (the other explicit terms of t^n)
    if(elm_mode(p)==1)
    {
    rk = 1;
    p->Darray_lazy(ELU,fN);
    p->Darray_lazy(ELV,fN);
    p->Darray_lazy(ELW,fN);
    }
    qini = false;
    wd_iter = 0;
    wd_cells = 0;
    Qin = Qout = vrelax = 0.0;

    if(p->A505==1 && p->B95==0.0)
    rzB95.assign((size_t)p->imax*p->jmax,0.0);
    gcval_eta = (p->F50>=1 && p->F50<=4) ? 50+p->F50 : 50;

    // vertical diffusion in the column operator: as nhflow_idiff (A 512 2, or A 560 > 0)
    visc = !(p->A512==0 && p->A560==0) || (p->A547_c>0.0 && p->A560==0) || (p->A547_nu0>0.0 && p->A560==0);

    // wave breaking (A 550 1, 3, 4, 5): the breaking module of the explicit NHFLOW gives the viscosity vb of the columns
    if((p->A550==1 || p->A550>=3) && !block)
    {
    pbrk = new nhflow_breaking(p,d,pgc);
    pbrk->brk_geo = ppnhfdf;
    visc = true;
    }

    // A 512 2 on one grid: the horizontal diffusion implicit after the predictor (nhflow_momentum_SI_hdiff.cpp)
    hdimp = visc && hdiff_implicit(p) && !block;

    // the non-orthogonal part of the face gradients (below, cvE)
    cvN = false;

    if(p->geo_curv==1)
    cvN = (p->geo_mb==0 && p->G1==0 && !block && !blockform()) ? curv_nonorth(p,pgc) : p->A539>=1;

    // non-hydrostatic pressure (A 520 > 0): the coupled eta-phi system (nhflow_momentum_SI_nh.cpp)
    nh_ini(p);

    // the thin-water depth of this grid (the default of A 546)
    if(!block)
    thin_ini(p,pgc);

    // VRANS (B 200): porous structures (nhflow_momentum_SI_vrans.cpp)
    vr_ini(p);

    // wall friction at every wall face (A 519 2; nhflow_momentum_SI_wall.cpp)
    wf_ini(p);


    wcu.assign(p->knoz,0.0);
    wcd.assign(p->knoz,0.0);
    wcl.assign(p->knoz,0.0);
    wnu.assign(p->knoz,0.0);
    col_grid(p);
    wb.assign(p->knoz,0.0);
    wnx.assign(p->knoz,0.0);
    wny.assign(p->knoz,0.0);
    wr.assign(p->knoz,0.0);
    wx.assign(p->knoz,0.0);
    vau.assign(p->knoz,0.0);
    wv0.assign(p->knoz,0.0);
    wv1.assign(p->knoz,0.0);
    wva.assign(p->knoz,0.0);
    val.assign(p->knoz,0.0);
    vad.assign(p->knoz,0.0);
    // A 510 11, and every predictor with the non-hydrostatic pressure: the vertical advection of the column operator
    // Crank-Nicolson (with omega at t^{n+1/2}, nh_begin)
    // second-order time levels of the nonlinear terms (every predictor, hydrostatic or not) on one grid, Cartesian or
    // curvilinear, on the blocks of a multi-block grid and on refined grids (G 1; nhflow_amr::si_step, the cells around the
    // grids filled; the acceleration of new patches: nhflow_amr::si_regrid_acc): the
    // advecting transport of the step from an estimate pass (step_single), the face depths and omega at t^{n+1/2}
    // (nh_begin), the acceleration of the step in the advected velocities (the BCG source of A 510 11, the stage
    // velocities of SSP-RK), Crank-Nicolson vertical advection in the column operator. A 549 1
    // keeps the other time levels of the step before (first order in time for the nonlinear terms). On a curvilinear grid the acceleration and the free surface terms of the step before are Cartesian
    // vectors of the cells, so they are used as they are; the wall sides of the cell terms as in the Cartesian branch
    // (cell_update, nh_cell_faces_curv). Without them a dam break on a turned grid was 13 % off its Cartesian twin in
    // the sum of eta^2 after 30 steps (1 % with them), a sloshing wave 6e-4 (3e-6)
    tl2 = elm_mode(p)==0 && !blockform();
    // the estimate pass of the advecting transport also without tl2 (the test REEF3D_NHFLOW_SI_BLOCKFORM, not A 549 1):
    // advected with the transport of the step before (one pass) the short waves in a current grew
    // from about theta - 1/2 < Fr (flume, h 0.109 m, U 0.42 m/s, theta 0.55, 0.5 - 4 % per step from flow Courant
    // numbers 0.25 on, curvilinear grid 4 - 29 mm noise; linear analysis of the hydrostatic step: the lag of the
    // transport); with the transport of the estimate, theta Q^{n+1} + (1 - theta) Q^n, stable. The other nonlinear terms
    // keep the time levels of the step before. Each step about 1.3 - 1.9 times the time of one pass
    tp2 = !tl2 && elm_mode(p)==0;

    // The non-orthogonal part of the face gradients on a curvilinear grid (fcorr, nh_curv_phi_corr). One grid: on when
    // the grid is not orthogonal (curv_nonorth, once; an orthogonal or turned grid has none and pays nothing), no key.
    // It is iterated in the step: the part of eta^{n+1} from eta of the estimate pass in the first solve and from the
    // solve before in one further solve of the eta system (curv_corr_update); with A 520 > 0 three coupled solves, the
    // part of eta from the solve before, that of phi extrapolated in the first and from the solve before in the others.
    // - From the estimate pass alone (the former A 539 1) the part of eta^{n+1} was first order in time and damped
    //   (sloshing in a rectangular basin on a grid sheared by 22 / 39 deg, hydrostatic, 44 periods: 29 / 72 % of the
    //   energy at dt T/23; iterated 10 / 12 %, which is the loss of the second-order step on an orthogonal grid).
    // - Two coupled solves with the eta part of the solve before: the lag of the phi part let the wave grow at large
    //   steps once the damping of the eta part was gone (39 deg, dt T/15: + 5.5 % of the energy in 17 periods; - 7 %
    //   with three).
    // - Without the part (the former default A 539 0) a grid sheared by 22 deg gave a wave speed 4.6 % off.
    // Multi-block and refined grids: as before, explicit and only with the former key A 539 1 in the ctrl file (the
    // blocks decide rank by rank otherwise); the key is not documented any more
    cvE = p->geo_curv==1 && cvN && p->geo_mb==0 && p->G1==0 && !block && !blockform() && (tl2 || tp2);
    cvE_n = cvE ? 1 : 0;
    nhco_n = cvE ? 2 : 1;

    // A 510 11 without tl2 (refined grids): Crank-Nicolson vertical advection with
    // omega at t^{n+1/2} (nh_begin), as with tl2
    if(onestep)
    thv = 0.5;

    if(tl2)
    {
    thv = 0.5;
    p->Darray_lazy(accU,N);
    p->Darray_lazy(accV,N);
    p->Darray_lazy(accW,N);
    p->Darray_lazy(FSx,N);
    p->Darray_lazy(FSy,N);
    }

    // A 510 11 with tl2: the vertical-advection part of the acceleration (cell_update, col_va), taken out of the BCG source
    if(tl2 && onestep)
    {
    p->Darray_lazy(vaU,N);
    p->Darray_lazy(vaV,N);
    p->Darray_lazy(vaW,N);
    }

    // the time levels of the step before (nh_begin, nh_levels; in the checkpoints): -1 no level yet (the first
    // step, a restart from a checkpoint without them)
    nHxo.assign((size_t)p->imax*p->jmax,-1.0);
    nHyo.assign((size_t)p->imax*p->jmax,-1.0);
    hMx.assign((size_t)p->imax*p->jmax,0.0);
    hMy.assign((size_t)p->imax*p->jmax,0.0);
    nOmP.assign((size_t)p->imax*p->jmax*p->kmaxF,std::numeric_limits<double>::quiet_NaN());

    bc_method(p);

    if(p->mpirank==0 && !patch)
    {
    cout<<"NHFLOW semi-implicit free surface (A 510 "<<10+p->A510<<"): theta "<<theta;

    if(elm_mode(p)==1)
    cout<<", one stage with the semi-Lagrangian advection (A 549 1)";

    else if(onestep)
    cout<<", one-step predictor (BCG advection)";

    else
    cout<<", SSP-RK"<<rk<<" predictor";

    if(tl2)
    cout<<", second-order time levels";

    if(tp2)
    cout<<", estimate pass for the advecting transport";

    if(cvE)
    cout<<", non-orthogonal grid: that part of the gradients iterated in the step";

    if(p->A537==1)
    cout<<", wetting and drying iteration";

    if(p->A538>0.0)
    cout<<", mass flux dissipation "<<p->A538;

    cout<<", thin-water velocities below "<<thin_depth(p)<<" m (A 546)";

    cout<<endl;

    mkdir("./REEF3D_NHFLOW_Log",0777);
    if(reefckpt_open(silog,"./REEF3D_NHFLOW_Log/REEF3D_NHFLOW_SI.dat",p->I45))   // I 45: continued
    {
        silog<<"# semi-implicit NHFLOW (A 510 11/12/13): volume and open boundary discharges"<<endl;
        silog<<"# count  simtime  dt  volume  Qin  Qout  relax_volume  eta_iterations  wetdry_iterations  dry_cells"<<endl;
    }
    }
}

void nhflow_momentum_SI::layout_ini(lexer *p, bool block)
{
    fim = p->imin;
    fjm = p->jmin;
    fkm = p->kmin;
    fjx = p->jmax;
    fkx = p->kmax;
    fN = (size_t)p->imax*p->jmax*(p->kmax+2);

    // compact on one Cartesian grid (nhflow_momentum_SI.h); REEF3D_SI_LAYOUT=full: the full layout
    const char *e = getenv("REEF3D_SI_LAYOUT");
    const bool want_full = e!=nullptr && strcmp(e,"full")==0;

    lshift = 0;
    lcomp = !want_full && !block && p->geo_curv==0 && p->geo_mb==0 && p->G1==0;

    if(lcomp)
    {
    lmx = 3;
    lmy = p->j_dir==1 ? 3 : 0;
    lnk = p->knoz+1;
    lki = p->knox+2*lmx;
    lkj = p->knoy+2*lmy;
    lsj = lnk;
    lsi = lkj*lnk;
    lso = lmx*lsi + lmy*lsj;
    lN = (size_t)lki*lkj*lnk;
    lrng[0] = -lmx; lrng[1] = lki-lmx; lrng[2] = -lmy; lrng[3] = lkj-lmy;
    return;
    }

    // the full layout (the index of IJK); REEF3D_SI_LSHIFT (test, one Cartesian grid): shifted
    lsi = p->jmax*p->kmax;
    lsj = p->kmax;

    e = getenv("REEF3D_SI_LSHIFT");

    if(e!=nullptr && atoi(e)!=0 && !block && p->geo_curv==0 && p->geo_mb==0 && p->G1==0)
    lshift = 3*lsi + 2*lsj + 5;

    lso = -(p->imin*lsi + p->jmin*lsj + p->kmin) + lshift;
    lN = fN + lshift;
    lrng[0] = p->imin; lrng[1] = p->imin+p->imax; lrng[2] = p->jmin; lrng[3] = p->jmin+p->jmax;

    if(lshift>0 && p->mpirank==0)
    cout<<"NHFLOW semi-implicit: the private arrays shifted by "<<lshift<<" entries (REEF3D_SI_LSHIFT, test)"<<endl;
}

void nhflow_momentum_SI::lgather(lexer*, const double *P, double *F) const
{
    // the cells of the compact layout into the full array F (the other entries of F unchanged)
    for(int a=-lmx; a<lki-lmx; ++a)
    for(int b=-lmy; b<lkj-lmy; ++b)
    {
    const double *s = P + lso + a*lsi + b*lsj;
    double *t = F + (size_t)(a-fim)*fjx*fkx + (size_t)(b-fjm)*fkx - fkm;
    memcpy(t,s,lnk*sizeof(double));
    }
}

void nhflow_momentum_SI::lscatter(lexer*, const double *F, double *P) const
{
    for(int a=-lmx; a<lki-lmx; ++a)
    for(int b=-lmy; b<lkj-lmy; ++b)
    {
    double *t = P + lso + a*lsi + b*lsj;
    const double *s = F + (size_t)(a-fim)*fjx*fkx + (size_t)(b-fjm)*fkx - fkm;
    memcpy(t,s,lnk*sizeof(double));
    }
}

double* nhflow_momentum_SI::lfull(lexer *p, double *P, int s)
{
    if(!lcomp)
    return P + lshift;

    if(lscr[s]==nullptr)
    lscr[s] = (double*)calloc(fN,sizeof(double));

    lgather(p,P,lscr[s]);
    return lscr[s];
}

void nhflow_momentum_SI::lback(lexer *p, double *P, int s)
{
    if(lcomp)
    lscatter(p,lscr[s],P);
}

void nhflow_momentum_SI::lset(lexer *p, double *P, const double *F)
{
    if(!lcomp)
    memcpy(P+lshift,F,fN*sizeof(double));

    else
    lscatter(p,F,P);
}

void nhflow_momentum_SI::lget(lexer *p, const double *P, double *F)
{
    if(!lcomp)
    memcpy(F,P+lshift,fN*sizeof(double));

    else
    lgather(p,P,F);
}

#ifdef SI_LCHECK
int nhflow_momentum_SI::lchk(int a, int b, int c, const char *file, int line) const
{
    // the index range of the layout: compact as layout_ini, full the cells of IJK (and the slack of kmax+2)
    bool ok;

    if(lcomp)
    ok = a>=-lmx && a<lki-lmx && b>=-lmy && b<lkj-lmy && c>=0 && c<lnk;

    else
    ok = a>=fim && b>=fjm && b<fjm+fjx && c>=fkm && c<fkm+fkx;

    if(!ok)
    {
    static int nrep = 0;

    if(nrep<50)
    fprintf(stderr,"SI_LCHECK %s:%d  (%d, %d, %d)  %s\n",file,line,a,b,c,lcomp?"compact":"full");

    ++nrep;
    }

    return lso + a*lsi + b*lsj + c;
}
#endif

nhflow_momentum_SI::~nhflow_momentum_SI()
{
    delete pbrk;

    double *arr[] = {Qx,Qy,Qxn,Qyn,Tx,Ty,QAx,QAy,Rx,Ry,UH0,VH0,WH0,UHa,VHa,WHa,UHb,VHb,WHb,UHp,VHp,WHp,UHD,VHD,WHD,dUH,dVH};

    for(double *a : arr)
    free(a);

    delete psi;
    delete ptrc;
    for(double *a : {Bx,By,BFx,BFy,KV,N2,ELU,ELV,ELW,accU,accV,accW,vaU,vaV,vaW,FSx,FSy,lscr[0],lscr[1],lscr[2],DFx,DFy})
    free(a);

    nh_free();

    if(psolv2D!=nullptr)
    delete psolv2D;
    delete pwind;
    delete pmet;
}

void nhflow_momentum_SI::check(lexer *p)
{
    // the options the semi-implicit path does not have yet
    int stop=0;

    auto msg = [&](const char *s)
    {
        if(p->mpirank==0)
        cout<<"!!! NHFLOW A 510 11/12/13 (semi-implicit): "<<s<<" not available yet !!!"<<endl;
        stop=1;
    };

    // the non-hydrostatic pressure (A 520 > 0): the coupled eta-phi system after Popinet 2020 (nhflow_momentum_SI_nh.cpp),
    // Cartesian, one grid
    // - with the density (A 620): p = g rho0 (eta - z) + p' + q, the baroclinic part p' hydrostatic as without A 520 (the
    //   force of nhflow_momentum_SI_density.cpp in the face predictor and the cell update, both before the coupled
    //   solve); the buoyancy of the vertical momentum is balanced by dp'/dz, so W sees q only. Lab-scale lock exchange
    //   (0.8 x 0.1 m, 400 x 50): fronts at 0.98 of 1/2 sqrt(g'H), Kelvin-Helmholtz billows; on the field-scale lock of
    //   P12b (4 km x 10 m) the fronts of the hydrostatic run
    if(p->A520!=0)
    {
        // (one curvilinear grid, G 50 2: nhflow_momentum_SI_nhcurv.cpp; the level-0 grids of a multi-block grid, G 50 1:
        // nhflow_amr::si_nh_solve)
        // (the refined grids G 1, fixed and adaptive patches: the same system over the leaf columns of all grids)

        if(elm_mode(p)>0)
        msg("the non-hydrostatic pressure (A 520 > 0) with the semi-Lagrangian advection (A 549 1) is");

    }

    // A 630 (the regions of the non-hydrostatic pressure): with A 520 > 0
    if(p->A630>0 && p->A520==0)
    msg("A 630 (the regions of the non-hydrostatic pressure) without A 520 > 0 is");

    for(int n=0; n<p->A630; ++n)
    if(p->A630_l[n]<0.0 || p->A630_x2[n]<p->A630_x1[n] || (p->j_dir==1 && p->A630_y2[n]<p->A630_y1[n]))
    msg("A 630 x1 x2 y1 y2 l with x2 < x1, y2 < y1 or l < 0 is");

    // patch boundary conditions (B 411-422 on B 440-442): one Cartesian grid (bc_setup, patch_ghosts; the wetted area
    // of patchBC_2D with the Cartesian face widths)
    if((p->B440>0 || p->B441>0 || p->B442>0) && (p->geo_curv==1 || p->geo_mb>0 || p->G1>0))
    msg("patch boundary conditions (B 411-422) on curvilinear, multi-block or refined grids are");

    // wave breaking (A 550 1, 3, 4, 5) on one Cartesian grid
    if(p->A550>0 && (p->geo_curv==1 || p->geo_mb>0 || p->G1>0))
    msg("wave breaking (A 550) on curvilinear, multi-block or refined grids is");

    if(p->A550==2 || p->A550>5)
    msg("A 550 other than 0, 1, 3, 4 or 5 is");

    if(p->A507!=0 && p->A507!=1)
    msg("A 507 (eta and phi one after the other) other than 0 or 1 is");

    if(p->A506<=0.0 || p->A506>=1.0)
    msg("A 506 (tolerance of the coupled non-hydrostatic solve) outside 0 < A 506 < 1 is");

    if(p->A510!=1 && p->A510!=2 && p->A510!=3)
    msg("a predictor other than one step, SSP-RK2 or SSP-RK3 (A 510 11, 12, 13) is");

    // A 510 11 on multi-block and refined grids: the BCG advection without its source term (the
    // acceleration of the step before is a quantity of the second-order time levels, tl2, one grid), the face
    // depths and omega at t^{n+1/2} (nh_begin on every grid), Crank-Nicolson vertical advection

    // mesh refinement (G 1): one eta system over the leaf cells of all grids (reefamr_si.cpp), one global time step
    // with the same sigma layers on every level
    if(p->G1>0 && p->G7==1)
    msg("subcycling of the mesh refinement (G 7 1) is");

    if(p->G1>0 && p->G6==1)
    msg("vertical refinement of the mesh refinement (G 6 1) is");

    if(p->G1>0 && p->A600>0)
    msg("tracers (A 600) with mesh refinement (G 1) are");

    if(p->G1>0 && elm_mode(p)>0)
    msg("semi-Lagrangian momentum advection (A 549 1) with mesh refinement (G 1) is");

    // wall friction at every wall face (A 519 2; nhflow_momentum_SI_wall.cpp): one Cartesian grid
    if(p->A519==2 && (p->geo_curv==1 || p->geo_mb>0 || p->G1>0))
    msg("wall friction at every wall face (A 519 2) on curvilinear, multi-block or refined grids is");

    // VRANS (B 200, nhflow_momentum_SI_vrans.cpp): one Cartesian grid, the drag implicit in the column operator
    if(p->B200>0 && (p->geo_curv==1 || p->geo_mb>0 || p->G1>0))
    msg("VRANS (B 200) on curvilinear, multi-block or refined grids is");

    if(p->B200>0 && elm_mode(p)>0)
    msg("VRANS (B 200) with the semi-Lagrangian advection (A 549 1) is");

    if(p->B200>0 && p->X16>0)
    msg("VRANS (B 200) together with a porous floating body (X 16) is");

    // the drag is in the column operator: no explicit drag source (vrans_nhflow_f::u_source, B 204 0)
    if(p->B200>0)
    p->B204 = 1;

    // 6DOF (nhflow_momentum_SI_6dof.cpp): the floating body (X 10 1), the prescribed motion (X 10 2) and the wavemaker
    // (X 10 4) with the direct forcing of the cells (X 15 0-5), the body moved once per step; the ship pressure (X 10 3)
    // as a surface level in the gravity term; one Cartesian grid
    if(p->X10>0 && (p->G1>0 || p->geo_mb>0 || p->geo_curv==1))
    msg("6DOF (X 10) on curvilinear, multi-block or refined grids is");

    // the body treatments of the explicit projection (X 15 6-11): the semi-implicit step has the body in its eta and
    // eta-phi solves (the layer faces of the body carry its discharge, the coupled system holds its velocity in its
    // cells, nhflow_momentum_SI_6dof.cpp) and takes the loads of the hull sides from the water side (as X 15 11)
    // - X 15 6 / 7: the cell forcing of X 15 1 / 3 (sixdof_obj_nhflow::forcing_kernel_nhflow); their reflective body
    //   faces belong to the HLL fluxes of the explicit step, the semi-implicit step has its blocked faces instead
    // - X 15 8 (sharp hull), 10 (cut faces) and 11 (cell and face fractions, the body in the projection): the hull
    //   objects and the fractions act on the links of the explicit projection (nhflow_pjm_corr); here the cell forcing
    //   of X 15 1, the default of the semi-implicit step (the forcing of X 15 4, which the explicit NHFLOW takes for
    //   X 15 11 where it is not available, broke down with the moored cylinder and its net of NHFLOW Aquaculture case 6
    //   at T 0.761 s and A 536 0.005 at 3.2 s, X 15 1 runs through)
    if(p->X10>0 && p->X15>11)
    msg("6DOF with X 15 above 11 is");

    if(p->X10>0 && (p->X15==8 || p->X15==9 || p->X15==10 || p->X15==11))
    {
        if(p->X15==9)
        msg("6DOF with X 15 9 is");

        else
        {
        if(p->mpirank==0)
        cout<<"NHFLOW A 510 11/12/13 with 6DOF X 15 "<<p->X15<<": the body is in the eta"<<(p->A520>0 ? "-phi" : "")
            <<" solve of the semi-implicit step, the cells with the forcing of X 15 1"<<endl;

        p->X15 = 1;
        }
    }

    // (check runs twice: driver_logic_nhflow and the constructor; the notes once)
    static bool noted = false;

    if(p->X10>0 && (p->X15==6 || p->X15==7) && p->mpirank==0 && !noted)
    cout<<"NHFLOW A 510 11/12/13 with 6DOF X 15 "<<p->X15<<": the cell forcing of X 15 "<<(p->X15==6 ? 1 : 3)
        <<", the body faces are blocked in the eta"<<(p->A520>0 ? "-phi" : "")<<" solve of the semi-implicit step"<<endl;

    // the porous floating body (X 16): fluid for the solves, the Darcy-Forchheimer resistance on the predictor
    // (df_predictor), implicit over the step; the porosity n scales the pressure on the hull (the skeleton) only: the
    // storage n deta/dt and the inertia factor of the porous medium (VRANS B 260) are not in the semi-implicit step
    if(p->X16>0 && p->X10!=1 && p->X10!=2)
    msg("the porous body (X 16) other than with X 10 1 or 2 is");

    if(p->X16>0 && p->mpirank==0 && !noted)
    cout<<"NHFLOW A 510 11/12/13 with the porous floating body X 16: the resistance on the predictor, without the "
        <<"porous storage and inertia (VRANS)"<<endl;

    // the water level of the pierced columns (X 13 1, nhflow_fsf_body after eta_update); the hull as the top of the
    // water columns (X 13 2, nhflow_fsf_hull) replaces the body cells by a sigma grid that ends at the keel
    if(p->X13==2)
    msg("the hull as the top of the water columns (X 13 2) is");

    if(p->X13>2)
    msg("X 13 other than 0 or 1 is");

    // nets (X 320): the forces of the net elements on the fluid (momentum_sink::nhflow, Fext) once per step at its
    // start with the velocities of t^n, in every predictor stage and pass (net_step); on a floating body with its
    // loads (X 10 1), fixed nets without a body (X 10 0)

    // the floating body with the non-hydrostatic pressure: the coupled eta-phi system holds the body velocity in its
    // cells, the pressure on the hull contains the added mass; without the stabilised coupling X 197 the explicit
    // coupling of a body lighter than its added mass grows from step to step (X 197 1 if not given). The porous body
    // (X 16) has no body cells in the solve
    if(p->X10==1 && p->A520>0 && p->X197<=0.0 && p->X16==0)
    {
    p->X197 = 1.0;

    if(p->mpirank==0)
    cout<<"NHFLOW A 510 11/12/13 with 6DOF X 10 1 and A 520 > 0: stabilised coupling X 197 1"<<endl;
    }

    // fixed solids with direct forcing (A 580 1, A 581-590): one grid (the forcing of the cells in si_predictor_end and
    // si_end_cells of the one object)
    const bool dfs = p->A580==1 || p->A581>0 || p->A583>0 || p->A584>0 || p->A585>0 || p->A586>0 || p->A587>0
                     || p->A588>0 || p->A589>0 || p->A590>0;

    if(dfs && (p->geo_mb>0 || p->G1>0))
    msg("direct forcing of solids (A 580 1, A 581-590) on multi-block or refined grids is");

    if(p->X330>0)
    msg("membranes (X 330) are");

    noted = true;

    if(p->Z30>0)
    msg("FEM coupling (Z 30) is");

    // SEASTATE coupling (A 750 1): the wave force in the predictor (the same force in every layer, as the explicit
    // NHFLOW), the Stokes mass source (A 751 2) in the eta system; surfbeat (A 770 1) needs the host's step for the
    // wave groups and the long-wave boundary
    // SEASTATE surfbeat (A 770 1): the long-wave boundary at the x- side as a Flather face of the step (bc_setup), one
    // Cartesian grid
    if(p->A750>0 && p->A770==1 && (p->geo_curv==1 || p->geo_mb>0 || p->G1>0))
    msg("SEASTATE surfbeat (A 770 1) on curvilinear, multi-block or refined grids is");


    if(stop==1)
    exit(1);

    if(p->A535<0.5 && p->mpirank==0)
    cout<<"NHFLOW A 535 "<<p->A535<<": theta < 0.5 is unstable for large time steps"<<endl;

    if(p->A512==1 && p->mpirank==0)
    cout<<"NHFLOW A 510 11/12/13: explicit diffusion (A 512 1) limits the time step, use A 512 2 (implicit)"<<endl;

    if(p->A512==2 && !hdiff_implicit(p) && p->mpirank==0)
    cout<<"NHFLOW A 510 11/12/13: the horizontal diffusion stays explicit (A 512 2 implicit on one grid without wave breaking only)"<<endl;
}

void nhflow_momentum_SI::bc_method(lexer *p)
{
    // iowave open edge method per side (B 520 id method prio, B 521 id edge ...): 3 Riemann,
    // 4 Flather, 5 clamped level, 6 clamped discharge; B 521 edge 1 x-, 2 x+, 3 y-, 4 y+
    for(int q=0;q<5;++q)
    method[q]=0;

    const int edge_cs[5] = {0,1,4,3,2};

    for(int q=0;q<p->B521;++q)
    for(int qn=0;qn<p->B520;++qn)
    if(p->B520_id[qn]==p->B521_id[q] && p->B520_method[qn]>=3 && p->B520_method[qn]<=6
       && bc_zone_set::zone_block(p,p->B520_id[qn])==p->amr_block)
    {
        // a zone of a block (B 522): its face after turning the block (geo_mesh::turn_blocks)
        int e = p->B521_edge[q];
        if(p->amr_block>0 && p->gridgeo!=nullptr && e>=1 && e<=4)
        e = p->gridgeo->face_turned(p->amr_block,e-1) + 1;

        if(e<1 || e>4)
        continue;

        const int cs = edge_cs[e];

        if(method[cs]!=0 && method[cs]!=p->B520_method[qn])
        {
            if(p->mpirank==0)
            cout<<"!!! NHFLOW A 510 11/12/13 (semi-implicit): different B 520 methods on one edge (B 521 edge "<<e<<") are not available yet !!!"<<endl;
            exit(1);
        }

        method[cs] = p->B520_method[qn];
    }
}

// ---------------------------------------------------------------------------
// the stage interface (nhflow_amr) is refused in check()
// ---------------------------------------------------------------------------
void nhflow_momentum_SI::step_begin(lexer*,fdm_nhf*,ghostcell*,nhflow_stage_obj&) {}
void nhflow_momentum_SI::phase_F(lexer*,fdm_nhf*,ghostcell*,nhflow_stage_obj&,int) {}
void nhflow_momentum_SI::phase_M(lexer*,fdm_nhf*,ghostcell*,nhflow_stage_obj&,int) {}
void nhflow_momentum_SI::phase_D(lexer*,fdm_nhf*,ghostcell*,nhflow_stage_obj&,int,int) {}
void nhflow_momentum_SI::phase_P1(lexer*,fdm_nhf*,ghostcell*,nhflow_stage_obj&,int) {}
void nhflow_momentum_SI::phase_P2(lexer*,fdm_nhf*,ghostcell*,nhflow_stage_obj&,int) {}
void nhflow_momentum_SI::phase_E(lexer*,fdm_nhf*,ghostcell*,nhflow_stage_obj&,int) {}
slice& nhflow_momentum_SI::stage_WLi(fdm_nhf *d, int s)
{
    return stage_WL(d,s);   // the horizontal diffusion of this scheme has its own form (hdiffusion)
}

slice& nhflow_momentum_SI::stage_WL(fdm_nhf *d, int) { return d->WL; }
double* nhflow_momentum_SI::stage_UH(fdm_nhf *d, int, int m) { return m==0?d->UH:(m==1?d->VH:d->WH); }

// ---------------------------------------------------------------------------
// one time step
// ---------------------------------------------------------------------------
void nhflow_momentum_SI::start(lexer *p, fdm_nhf *d, ghostcell *pgc, ioflow *ppflow, nhflow_signal_speed *pss,
                               nhflow_reconstruct *precon, nhflow_convection *pconvec, nhflow_diffusion *pnhfdiff,
                               nhflow_pressure *ppress, solver *ppoissonsolv, solver *ppsolv, nhflow *pnhf, nhflow_fsf *pfsf,
                               nhflow_turbulence *pnhfturb, vrans_nhflow *ppvrans)
{
    nhflow_stage_obj S = {ppflow,pss,precon,pconvec,pnhfdiff,ppress,ppoissonsolv,ppsolv,pnhf,pfsf,pnhfturb,ppvrans};

    // multi-block grid (G 50 1): the step of all blocks with one composite eta system (nhflow_amr_si.cpp)
    if(prun!=nullptr)
    {
    prun->step(p,d,pgc,this,S);
    return;
    }

    step_single(p,d,pgc,S);
}

// one grid: the parts of the step in sequence (with the multi-block grid and the mesh refinement the stage runner
// fills the cells around the grids between them)
void nhflow_momentum_SI::step_single(lexer *p, fdm_nhf *d, ghostcell *pgc, nhflow_stage_obj &S)
{
    si_restore(p,d,pgc);

    // 6DOF (X 10 1, 2, 4): the body moves once per step, with the loads of t^n, before the walls of the step are set
    // (si_begin: df_columns); the solids and the body cast on the sigma grid of t^n
    if(fbon)
    fb_step(p,d,pgc);

    // the ship pressure (X 10 3): the ship to t^{n+1}, the level of its pressure over the step
    if(shipon)
    ship_step(p,d,pgc);

    // ice floes (A 380): the floes to t^{n+1}, the level of their pressure
    if(d->ice!=nullptr)
    ice_step(p,d,pgc);

    // nets (X 320): the forces of the net elements with the velocities of t^n (on a floating body from fb_step), kept
    // for every predictor stage and pass
    if(netson)
    {
    if(!fbon && !shipon)
    net_step(p,d,pgc);
    }

    // the nets of CORAL (Z 40) and the fish: the mean forces of the last step on the water, once per step as well
    sinkon = momentum_sink::any() && d->Fext!=nullptr;
    if(sinkon)
    sink_step(p,d,pgc);

    if(netson || sinkon)
    net_save(p,d);

    si_begin(p,d,pgc,S);

    // A 505 1: the damping rates and targets of the relaxation zones of the step (t^{n+1})
    rz_targets(p,d,pgc);

    // 6DOF: the faces next to the columns of a body over the whole water depth (a piston or flap wavemaker) carry the
    // discharge of the moving wall (fb_walls_set, after face_depth)
    if(fbon)
    fb_walls_set(p,d,pgc);

    // time levels of the nonlinear terms (face depths and omega at t^{n+1/2}): the non-hydrostatic pressure (A 520 > 0),
    // the one-step predictor (A 510 11) and the second-order time levels (tl2)
    if(nh || onestep || tl2)
    nh_begin(p,d,pgc);

    // fourth-order horizontal operators on a Cartesian grid (uniform spacing: ho_begin) and on a curvilinear grid
    // that is a turned uniform grid of rectangles (ho_turned): the cells of the stencils. Second order stays on other
    // curvilinear grids, at the edges of the refinement levels and with the semi-Lagrangian advection (A 549 1: with the
    // fourth-order operators at Courant 2 the Thacker basin went unstable).
    // (the blocks and the patches: nhflow_amr::si_ho_begin; here also the refined grid before its first patches)
    if(p->geo_mb==0 && elm_mode(p)==0 && !blockform())
    ho_begin(p,d,pgc);

    // tl2: two passes. The first (the estimate) advects with the transport of the step before and solves the
    // hydrostatic eta system (with the non-hydrostatic face terms of the step before); its face discharges give the
    // transport of this step, theta Q^{n+1} + (1-theta) Q^n, to O(dt^2). The second advects with that transport (the
    // momentum moves with the discharges that move the mass) and solves the full system. An extrapolation of the
    // transport to t^{n+1/2} instead was second order as well but let an odd-even mode live in a draining river
    // (nhflow_2d_si_river_kepsilon: the steady level 0.1 m off, never settled). tp2: the same two passes on the
    // multi-block grid (the refined grids: nhflow_amr::si_step)
    const int npass = (tl2 || tp2) ? 2 : 1;

    faces_set = false;

    for(int pass=0; pass<npass; ++pass)
    {
        const bool estimate = (pass<npass-1);
        si_pass = pass;

        if(pass>0)
        si_corrector(p,d,pgc);

        for(int s=0; s<rk; ++s)
        {
        si_stage_vel(p,d,pgc,S,s);
        si_stage_rhs(p,d,pgc,S,s);
        }

        si_predictor_end(p,d,pgc);

        // A 620: the density for the pressure gradient from the predictor of the tracers with the old part of the
        // transport (forward-backward with the step after the momentum); the estimate keeps that of the step before
        if(p->A620>0 && !estimate)
        {
        si_old_closed(p,pgc);
        ptrc->save(d);
        tracer_step(p,d,pgc,1);
        si_density(p,d);
        ptrc->restore(d);
        }

        si_assemble(p,d,pgc);

        // 6DOF: the discharge of the moving wall in the explicit part of the eta system (both time levels)
        if(fbon)
        fb_walls_assemble(p,pgc);

        si_rhs(p,d,pgc);

        // the non-hydrostatic pressure (A 520 > 0): eta^{n+1} and phi^{n+1} from the coupled system
        if(nh && !estimate)
        {
        nh_solve(p,d,pgc);

        // curvilinear grid with A 539 1: the non-orthogonal part of the phi face terms with phi of the solve
        if(nhco && hoT!=1)
        {
        int it0 = nh_iter;
        for(nhco_it=1; nhco_it<=nhco_n; ++nhco_it)
        {
        // the non-orthogonal part of the gradient of eta^{n+1} with eta of the solve before
        if(cvE && !ho && cvE_n>0)
        curv_corr_update(p,d,pgc,false);

        nh_solve(p,d,pgc);
        it0 += nh_iter;
        }
        nhco_it = 0;
        nh_iter = it0;
        }

        psi_iter = nh_iter;
        psi_time = nh_time;
        wd_iter = nh_wdit;
        wd_cells = nh_dry;
        }

        else
        {
        // initial guess eta^n (the second pass: eta of the estimate); Newton iteration on WL = max(eta + d, 0)
        // (Casulli 2009)
        if(psolv2D==nullptr)
        psolv2D = new_solver2D(p,pgc);

        wd_iter = psi->solve_wetdry(p,pgc,psolv2D,ax,ay,rhsW,d->depth,bdiag,etaI,p->A537==1 ? 20 : 1,wd_cells);
        psi_iter = psi->iter;
        psi_time = psi->time;

            // non-orthogonal grid: the non-orthogonal part of the gradient of eta^{n+1} with eta of the solve
            if(cvE && !estimate && !ho)
            for(int it=0; it<cvE_n; ++it)
            {
            curv_corr_update(p,d,pgc,true);
            wd_iter += psi->solve_wetdry(p,pgc,psolv2D,ax,ay,rhsW,d->depth,bdiag,etaI,p->A537==1 ? 20 : 1,wd_cells);
            psi_iter += psi->iter;
            psi_time += psi->time;
            }
        }

        // the estimate: the face discharges of t^{n+1} and with them the transport of the step (Tx, Ty)
        if(estimate)
        {
        face_update(p,d,pgc);
        df_faces(p,d,pgc,false);
        }

        if(estimate && (ho || cvE))
        ho_estimate(p,d,pgc);
    }

    si_end(p,d,pgc,S);

    // tracers (A 600) with the transport of the step
    if(ptrc!=nullptr)
    tracer_step(p,d,pgc);
}

void nhflow_momentum_SI::si_corrector(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // the second pass of tl2 (tp2): the face discharges back to t^n, the transport of the estimate (Tx, Ty) stays

    player_loop(p,lsi,lsj,lso,lrng,[&](size_t q){ Qx[q] = Qxn[q]; Qy[q] = Qyn[q]; });

    // tl2: omega of the column operator from the transport of this step (the estimate pass), as finish() computes it
    // from the transport at the end of the step, instead of omega of the step before extrapolated to t^{n+1/2}
    // (nh_begin; the estimate pass keeps that). The extrapolation was the last first-order term of the propagation of
    // steep waves: Stokes-5 kh 3, H/L 0.066, 4 layers, lost 2.5 % (C 2) / 2.1 % (C 1) / 1.2 % (C 0.5) of its height
    // over 22 L with it, 1.2 / 1.1 / 1.2 % with omega of the step (the rest does not depend on dt)
    if(tl2)
    omega_step(p,d,pgc);

    for(i=p->imin; i<p->imin+p->imax; ++i)
    for(j=p->jmin; j<p->jmin+p->jmax; ++j)
    {
    qx(i,j) = qxn(i,j);
    qy(i,j) = qyn(i,j);
    }

    if(tl2)
    mid_depths(p,d,pgc);
}

// The depths of the gravity term (Hx, Hy) and of the non-hydrostatic pressure (nWLh, nh_levels) of the second pass of tl2:
// the mean of those of t^n and of eta^{n+1} of the estimate. g H_f d(eta)/dn with eta at t^{n+1/2} is then a difference
// of g h^2/2, and a wave train of constant height has no mean force on the water. Extrapolated from t^n and t^{n-1}
// (nh_begin, which the estimate keeps) the depth is out of phase with the wave by (omega dt)^3/4: a mean force of
// g a^2/2 k (omega dt)^3/4 per unit area against the waves, most of it from the short waves of a spectrum
void nhflow_momentum_SI::mid_depths(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    const double hd = p->A545*p->A544;

    // the depth of t^{n+1/2} of the wet and deep cells, of those of the neighbouring ranks as well; -1 elsewhere
    SLICEBASELOOP
    tS(i,j) = -1.0;

    SLICELOOP4
    if(p->wet[IJ]==1 && WL0(i,j)>hd)
    {
    const double h1 = etaI(i,j) + d->depth(i,j);

        if(h1>hd)
        tS(i,j) = 0.5*(WL0(i,j) + h1);
    }

    if(!nWLh.empty())
    SLICELOOP4
    nWLm[IJ] = tS(i,j);

    exchange4(p,pgc,tS);

    // not the faces whose depth a steep bed step limits (mlflux_faces); at a fixed solid the open part of the face (cut_faces)
    SLICELOOP1
    if(Hx(i,j)>0.0 && p->flagslice4[Ip1J]>0 && tS(i,j)>0.0 && tS(i+1,j)>0.0)
    {
    const double hm = 0.5*(tS(i,j) + tS(i+1,j));

        if(hm<step_depth(p,d,1,i,j))
        Hx(i,j) = hm*cutx(i,j);
    }

    if(p->j_dir==1)
    SLICELOOP2
    if(Hy(i,j)>0.0 && p->flagslice4[IJp1]>0 && tS(i,j)>0.0 && tS(i,j+1)>0.0)
    {
    const double hm = 0.5*(tS(i,j) + tS(i,j+1));

        if(hm<step_depth(p,d,2,i,j))
        Hy(i,j) = hm*cuty(i,j);
    }

    exchange1(p,pgc,Hx);
    exchange2(p,pgc,Hy);
}

void nhflow_momentum_SI::omega_step(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // omega from the layer transport of the step (Tx, Ty of the estimate pass) and the change of the water level that
    // transport gives (as eta_update, without the clipping at WL = 0 and without the damping of the relaxation zones,
    // as finish()); deta/dt of the step before kept
    SLICELOOP4
    {
    double s=0.0;

    s = col_div(p,Tx,Ty);

    double w = -p->dt*s;

    if(mass_source)
    w += p->dt*wsrc(i,j);

    // VRANS: the storage n_s
    if(vr)
    w /= d->PORS(i,j);

    if(dfcut)
    w /= cutb(i,j);

    tS(i,j) = d->detadt(i,j);
    d->detadt(i,j) = w/p->dt;
    }

    lget(p,Tx,d->FEx);
    lget(p,Ty,d->FEy);

    omega_update(p,d,pgc,d->WL,d->U,d->V,d->W);
    cut_omega(p,d,pgc);

    // VRANS: omega with the porosity of the volume the moving layer interfaces sweep
    if(vr)
    vr_omega(p,d,pgc);

    SLICELOOP4
    d->detadt(i,j) = tS(i,j);
}

// tracers of one grid (the multi-block grid: nhflow_amr::si_tracer): the substeps with the partition
// halo between them, the log and the gauges
void nhflow_momentum_SI::tracer_step(lexer *p, fdm_nhf *d, ghostcell *pgc, int phase)
{
    const int nt = ptrc->nt;

    double r = ptrc->prepare(p,d,phase);
    r = pgc->globalmax(r);
    const int ns = nhflow_tracer_SI::substeps(p,r);

    // the fluid mask of the halo (static, once)
    if(!trc_mask)
    {
    pgc->gcparaxV(p,ptrc->mask,14);
    pgc->gcparacoxV(p,ptrc->mask,14);
    trc_mask = true;
    }

    for(int s=0; s<ns; ++s)
    {
        for(int n=0; n<nt; ++n)
        {
        pgc->gcparaxV(p,nhflow_tracer_SI::field(d,n),14);
        pgc->gcparacoxV(p,nhflow_tracer_SI::field(d,n),14);
        }

        ptrc->flushed(p,d,s,ns);

        for(int n=0; n<nt; ++n)
        {
        pgc->gcparaxV(p,ptrc->Cx[n],14);
        pgc->gcparacoxV(p,ptrc->Cx[n],14);
        }

        ptrc->substep(p,d,s,ns);
    }

    if(phase==0 && p->A615>0.0)
    ptrc->heat(p,d);

    for(int n=0; n<nt; ++n)
    {
    pgc->gcparaxV(p,nhflow_tracer_SI::field(d,n),14);
    pgc->gcparacoxV(p,nhflow_tracer_SI::field(d,n),14);
    }

    ptrc->ghosts(p,d);

    if(phase==1)
    return;

    nhflow_tracer_SI::stats st;
    nhflow_tracer_SI::stats_zero(st);
    ptrc->sums(p,d,[](int,int){ return true; },st);
    nhflow_tracer_SI::reduce(p,st);
    ptrc->write_log(p,st,ns,r);

    if(p->P51>0)
    {
        static vector<double> gdist;
        static vector<int> gcell;
        static bool found = false;

        if(!found)
        {
        ptrc->gauge_find(p,[](int,int){ return true; },gdist,gcell);
        found = true;
        }

        vector<double> val, dist = gdist;
        ptrc->gauge_values(p,d,gcell,val);
        nhflow_tracer_SI::gauge_combine(p,dist,val);
        nhflow_tracer_SI::gauge_write(p,val);
    }
}

void nhflow_momentum_SI::tracer_ckpt_fields(const std::function<void(const char*, char, double*)> &fd)
{
    if(ptrc!=nullptr)
    ptrc->ckpt_fields(fd);
}

solver2D* nhflow_momentum_SI::new_solver2D(lexer *p, ghostcell *pgc)
{
    // REEFMG on the slice (N 10 1), otherwise hypre
#ifdef REEF3D_USE_HYPRE
    if(p->N10!=1)
    return new hypre_struct2D(p,pgc);
#endif
    // one row of cells on one rank: tridiagonal, direct (si_tridiag2D; Stoker dam break, 800 cells: REEFMG2D was 14 %
    // of the step)
    if(p->j_dir==0 && p->mpi_size==1 && p->geo_curv==0)
    return new si_tridiag2D(p,pgc,[p,pgc]{ return (solver2D*)new reefmg2D(p,pgc); });

    return new reefmg2D(p,pgc);
}

void nhflow_momentum_SI::si_restore(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // the water column of the end of the previous step: the main loop passes WL and eta through
    // ghost cell routines (depth_update) which may reach the fluid behind a thin solid; the
    // semi-implicit step keeps its volume
    if(qini)
    {
        SLICELOOP4
        {
        d->WL(i,j) = WLk(i,j);
        d->eta(i,j) = WLk(i,j) - d->depth(i,j);
        }

    exchange4(p,pgc,d->WL);
    exchange4(p,pgc,d->eta);
    }

}

void nhflow_momentum_SI::si_begin(lexer *p, fdm_nhf *d, ghostcell *pgc, nhflow_stage_obj &S)
{
    pflow = S.pflow;
    pturb = S.pturb;
    psolv = S.psolv;
    nhflow_fsf *pfsf = S.pfsf;

    // the open sides of a coast (B 520 1 along y-, y+): the waves and the mean flow of their ghost cells come in, the
    // rest leaves (Riemann)
    for(int e=3;e<=4;++e)
    if(pflow->open_coast(e))
    method[e==3 ? 3 : 2] = 3;

    // the implicit horizontal diffusion: iterations and time of this step
    hd_iter = 0;
    hd_time = 0.0;

    const int N = p->imax*p->jmax*(p->kmax+2);

    // ghost cells of the open boundaries (ioflow discharge, iowave open edges), as step_begin of
    // the explicit integrators
    pflow->discharge_nhflow(p,d,pgc);
    pflow->inflow_nhflow(p,d,pgc,d->U,d->V,d->W,d->UH,d->VH,d->WH,d->WL);

    // SEASTATE surfbeat (A 770 1): the long-wave ghost cells at the x- side (bc_setup: Flather faces)
    if(d->wave!=nullptr)
    d->wave->ghostcells(p,d,d->UH,d->VH,d->WH);

    // patch boundary conditions: the hydrographs, the inlet velocity of a discharge, the ghost cells of the patch faces
    if(pBC!=nullptr && pBC->obj_count>0)
    {
    pBC->patchBC_discharge_nhflow(p,d,pgc);
    patch_ghosts(p,d,d->U,d->V,d->W,d->UH,d->VH,d->WH);
    }

    // state at t^n (all cells incl. ghost cells)
    lset(p,UH0,d->UH);
    lset(p,WH0,d->WH);

    if(p->j_dir==1)
    lset(p,VH0,d->VH);

    else
    std::fill(VH0,VH0+lN,0.0);

    for(i=p->imin; i<p->imin+p->imax; ++i)
    for(j=p->jmin; j<p->jmin+p->jmax; ++j)
    {
    eta0(i,j) = d->eta(i,j);
    WL0(i,j) = d->WL(i,j);
    }

    SLICELOOP4
    d->eta_n(i,j) = d->eta(i,j);

    exchange4(p,pgc,eta0);
    exchange4(p,pgc,WL0);

    // sigma grid of t^n (metrics of the predictor) and the kinematic boundary values
    sigma_update(p,d,pgc,d->WL);

    // VRANS: the porosity on the sigma grid of t^n, the drag of the cells
    if(vr)
    vr_begin(p,d,pgc);

    // A 519 2: the drag of the wall faces of the cells
    if(wf)
    wf_begin(p,d,pgc);

    // A 547: the algebraic eddy viscosity of t^n (without a turbulence model)
    if(p->A560==0 && (p->A547_c>0.0 || p->A547_nu0>0.0))
    eddy_algebraic(p,d);

    // A 627: the eddy viscosity of the turbulence model (stepped before the momentum) with its thin-water floor
    if(p->A560>0 && p->A627_c>0.0)
    eddy_floor(p,d);

    // tracers: the initial values before the first step
    if(ptrc!=nullptr)
    ptrc->ensure_ini(p,d);
    // (no kinematic_fsf / kinematic_bed: they set the vertical face states Wb, Wt of the HLL fluxes of the explicit
    // step, which the semi-implicit step does not read)

    // fixed solids over the whole water depth (A 580 1, A 581-590): walls of the solve
    df_columns(p,d,pgc);

    // 1. face depths
    face_depth(p,d,pgc);

    // first step: layer face discharges from the cell values, the layer transport of the
    // "previous step" with them
    if(!qini)
    {
        for(size_t q=0;q<lN;++q)
        Qx[q] = Qy[q] = 0.0;

        double nx,ny;

        SLICELOOP1
        {
        qx(i,j) = 0.0;
        fnorm(p,1,i,j,nx,ny);

            if(Hx(i,j)>0.0)
            for(k=0;k<p->knoz;++k)
            {
            Qx[PIJK] = cutx(i,j)*(0.5*(d->UH[IJK] + d->UH[Ip1JK])*nx + 0.5*(d->VH[IJK] + d->VH[Ip1JK])*ny*p->y_dir);
            qx(i,j) += p->DZN[KP]*Qx[PIJK];
            }
        }

        if(p->j_dir==1)
        SLICELOOP2
        {
        qy(i,j) = 0.0;
        fnorm(p,2,i,j,nx,ny);

            if(Hy(i,j)>0.0)
            for(k=0;k<p->knoz;++k)
            {
            Qy[PIJK] = cuty(i,j)*(0.5*(d->UH[IJK] + d->UH[IJp1K])*nx + 0.5*(d->VH[IJK] + d->VH[IJp1K])*ny);
            qy(i,j) += p->DZN[KP]*Qy[PIJK];
            }
        }

    exchange1(p,pgc,qx);
    exchange2(p,pgc,qy);
    pexchF(p,pgc,Qx);
    pexchF(p,pgc,Qy);

    // face depths upwind of the new discharges
    face_depth(p,d,pgc);
    }

    // implicit bed friction (A 519 1)
    friction(p,d);

    // 2. open boundaries (the first step also sets their face discharges)
    bc_setup(p,d,pgc);

    if(!qini)
    player_loop(p,lsi,lsj,lso,lrng,[&](size_t q){ Tx[q] = Qx[q]; Ty[q] = Qy[q]; });

    qini = true;

    // Q^n, q^n
    player_loop(p,lsi,lsj,lso,lrng,[&](size_t q){ Qxn[q] = Qx[q]; Qyn[q] = Qy[q]; });

    for(i=p->imin; i<p->imin+p->imax; ++i)
    for(j=p->jmin; j<p->jmin+p->jmax; ++j)
    {
    qxn(i,j) = qx(i,j);
    qyn(i,j) = qy(i,j);
    }

    // the inflow ghost cells of the stage arrays from those of t^n: the input of stage 1 (UHa, SSP-RK2 and 3) and of
    // stage 2 (UHb, SSP-RK3); the one-step predictor (A 510 11, rk 1) reads neither (stage_arrays), they stay
    // unallocated
    if(rk>=2)
    {
    double *fu = lfull(p,UHa,0), *fv = lfull(p,VHa,1), *fw = lfull(p,WHa,2);
    S.pflow->rkinflow_nhflow(p,d,pgc,d->U,d->V,d->W,fu,fv,fw,WL0);
    if(d->wave!=nullptr)
    d->wave->ghostcells(p,d,fu,fv,fw);
    patch_ghosts(p,d,nullptr,nullptr,nullptr,fu,fv,fw);
    lback(p,UHa,0); lback(p,VHa,1); lback(p,WHa,2);
    }

    if(rk>=3)
    {
    double *fu = lfull(p,UHb,0), *fv = lfull(p,VHb,1), *fw = lfull(p,WHb,2);
    S.pflow->rkinflow_nhflow(p,d,pgc,d->U,d->V,d->W,fu,fv,fw,WL0);
    if(d->wave!=nullptr)
    d->wave->ghostcells(p,d,fu,fv,fw);
    patch_ghosts(p,d,nullptr,nullptr,nullptr,fu,fv,fw);
    lback(p,UHb,0); lback(p,VHb,1); lback(p,WHb,2);
    }

    // the face depths of the gravity term and of the mass flux
    mlflux_faces(p,d,pgc);

    // the open part of the faces at fixed solids
    cut_faces(p,pgc);

    // VRANS: the inertia factor and the drag of the faces
    if(vr)
    vr_faces(p,d,pgc);
}

void nhflow_momentum_SI::si_end(lexer *p, fdm_nhf *d, ghostcell *pgc, nhflow_stage_obj &S)
{
    si_end_faces(p,d,pgc);
    si_end_cells(p,d,pgc,S);
}

void nhflow_momentum_SI::si_end_faces(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // 7. layer face discharges (the coupled non-hydrostatic solve has them: the same inputs)
    if(!faces_set)
    face_update(p,d,pgc);

    // fixed solids (A 580 1, A 581-590): the layer faces of the solid cells closed, their force corrected
    df_faces(p,d,pgc,true);
}

void nhflow_momentum_SI::si_end_cells(lexer *p, fdm_nhf *d, ghostcell *pgc, nhflow_stage_obj &S)
{
    // 8. WL, eta, wetting and drying
    eta_update(p,d,pgc,S.pfsf);

    // 6DOF X 13 1: the level of the columns pierced by the body from the surrounding free surface (nhflow_fsf_body, as
    // after the water level update of an explicit stage; the body is at t^{n+1}, fb_step)
    const bool pierced = fbon && pfsfbody!=nullptr && p->X13==1;

    if(pierced)
    {
    pfsfbody->set_lag();
    pfsfbody->level(p,d,pgc,p6dof,S.pflow,0,d->WL,1.0);
    level_ghosts(p,d,pgc);
    }

    // 9.-10. cell momentum, relaxation zones, velocities, omega
    cell_update(p,d,pgc);

    // X 13 1: the velocities of the columns whose depth the level changed stay (A 549 1: cell_update takes the momentum
    // on the new depth already)
    if(pierced && elm_mode(p)==0)
    pfsfbody->momentum(p,d->UH,d->VH,d->WH);

    // fixed solids (A 580 1, A 581-590): the cells forced again after the implicit part
    df_reforce(p,d,pgc);

    if(pierced)
    pfsfbody->print(p,d,pgc,d->WL);

    relax(p,d,pgc);
    finish(p,d,pgc);

    // wave breaking: the viscosity of the next step from the water level of this one (deta/dt of eta_update)
    if(pbrk!=nullptr)
    {
    pbrk->breaking_zones(p,S.pflow);
    pbrk->breaking(p,d,pgc,d->eta,d->eta_n,d->WL,1.0);
    }

    SLICELOOP4
    WLk(i,j) = d->WL(i,j);

    p->poissoniter = psi_iter;
    p->poissontime = psi_time;

    // the multi-block grid writes the log of all blocks (nhflow_amr::si_step)
    if(patch || prun!=nullptr)
    return;

    log(p,d,pgc);

    if(p->mpirank==0 && (p->count%p->P12==0))
    {
    cout<<"SI eta: iter "<<psi_iter<<"  time "<<setprecision(3)<<psi_time;

    if(p->A537==1)
    cout<<"  wetdry iterations "<<wd_iter<<"  dry cells "<<wd_cells;

    cout<<endl;

    if(hdimp)
    cout<<"SI horizontal diffusion (implicit, "<<hd_sys<<" systems): iter "<<hd_iter<<"  time "<<setprecision(3)<<hd_time<<endl;
    }
}

double nhflow_momentum_SI::step_depth(lexer *p, fdm_nhf *d, int dir, int a, int b)
{
    // the largest depth of the face a+1/2 (dir 1), b+1/2 (dir 2) over a steep bed step, a quay wall or an embankment
    // steeper than 1:2: 1.5 times the water that stands over the higher bed (it meets the mean of the two cells where
    // the water over the step is as deep as the step is high). The mean alone gave the face between 2 cm of water on a
    // quay and a river 9.6 m deep a depth of 4.7 m: its discharge emptied the thin cell more than three times per
    // step, the explicit advection there ran away and the step failed. Flatter beds (beaches, tidal flats, river
    // banks): no limit
    const int a2 = dir==1 ? a+1 : a, b2 = dir==1 ? b : b+1;
    const double dz = fabs(d->depth(a,b) - d->depth(a2,b2));

    if(dz<=0.5*fdn(p,dir,a,b))
    return 1.0e20;

    return 1.5*MAX(MAX(d->eta(a,b),d->eta(a2,b2)) + MIN(d->depth(a,b),d->depth(a2,b2)), 0.0);
}

void nhflow_momentum_SI::face_depth(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // total water depth of the face: still water depth of the face plus eta upwind of the column
    // discharge (Stelling and Duinmeijer 2003), max(eta) where it is zero; a face is open between
    // two fluid cells when this depth exceeds the wetting criterion A 544. Next to a dry cell the
    // still water depth of the face is the smaller one (the higher bed) and eta that of the wet cell:
    // the face opens when the water of the wet cell stands above the bed of the dry cell (flooding);
    // the film of a dry cell does not flow (its eta is its bed level, a lake at rest stays at rest).
    // Between two dry cells the face is closed.
    // A 548: between two wet cells the still water depth of the face is the mean of the two (0, default), the
    // smaller one (the higher bed, Stelling and Duinmeijer 2003) everywhere (1), or only where one of the two
    // cells holds a film thinner than 10 A 544 (2). The mean gives a face over a bed step the depth of the deep
    // side, so that a film on the high side drains and floods by turns (flip-flop of shoreline cells).
    double df,eu,h;

    SLICELOOP1
    {
    Hx(i,j) = 0.0;

        if(p->flagslice4[IJ]>0 && p->flagslice4[Ip1J]>0)
        {
        const int wL = p->wet[IJ], wR = p->wet[Ip1J];

        if(wL==1 && wR==1)
        {
        df = (p->A548==1 || (p->A548==2 && MIN(d->WL(i,j),d->WL(i+1,j))<10.0*p->A544)) ? MIN(d->depth(i,j),d->depth(i+1,j)) : 0.5*(d->depth(i,j) + d->depth(i+1,j));

        if(qini && qx(i,j)>1.0e-12)
        eu = d->eta(i,j);

        else
        if(qini && qx(i,j)<-1.0e-12)
        eu = d->eta(i+1,j);

        else
        eu = MAX(d->eta(i,j),d->eta(i+1,j));

        h = MIN(eu + df, step_depth(p,d,1,i,j));
        }

        else
        if(wL==1 || wR==1)
        h = (wL==1 ? d->eta(i,j) : d->eta(i+1,j)) + MIN(d->depth(i,j),d->depth(i+1,j));

        else
        h = 0.0;

        Hx(i,j) = h>p->A544 ? h : 0.0;
        }
    }

    if(p->j_dir==1)
    SLICELOOP2
    {
    Hy(i,j) = 0.0;

        if(p->flagslice4[IJ]>0 && p->flagslice4[IJp1]>0)
        {
        const int wL = p->wet[IJ], wR = p->wet[IJp1];

        if(wL==1 && wR==1)
        {
        df = (p->A548==1 || (p->A548==2 && MIN(d->WL(i,j),d->WL(i,j+1))<10.0*p->A544)) ? MIN(d->depth(i,j),d->depth(i,j+1)) : 0.5*(d->depth(i,j) + d->depth(i,j+1));

        if(qini && qy(i,j)>1.0e-12)
        eu = d->eta(i,j);

        else
        if(qini && qy(i,j)<-1.0e-12)
        eu = d->eta(i,j+1);

        else
        eu = MAX(d->eta(i,j),d->eta(i,j+1));

        h = MIN(eu + df, step_depth(p,d,2,i,j));
        }

        else
        if(wL==1 || wR==1)
        h = (wL==1 ? d->eta(i,j) : d->eta(i,j+1)) + MIN(d->depth(i,j),d->depth(i,j+1));

        else
        h = 0.0;

        Hy(i,j) = h>p->A544 ? h : 0.0;
        }
    }

    // the faces of a column inside a solid over the whole depth are walls (df_columns)
    if(dfcols)
    {
        SLICELOOP1
        if(df_col(p,i,j) || df_col(p,i+1,j))
        Hx(i,j) = 0.0;

        if(p->j_dir==1)
        SLICELOOP2
        if(df_col(p,i,j) || df_col(p,i,j+1))
        Hy(i,j) = 0.0;
    }

    exchange1(p,pgc,Hx);
    exchange2(p,pgc,Hy);
}

double nhflow_momentum_SI::bed_gamma(lexer *p, double ut, double dn, double ks)
{
    // implicit form of the log-law bed friction of the bottom layer (nhflow_bcmom, A 519 1):
    // d(UH)/dt = -gamma UH,  gamma = |u| / (u+^2 dn),  u+ = 1/kappa max(1, ln(30 z0/ks)),
    // z0 = max(dn/2, ks/30)
    const double kappa=0.4;

    if(ks<=0.0)
    ks=0.0001;

    double z0 = 0.5*dn;

    if(30.0*z0<ks)
    z0=ks/30.0;

    const double uplus = (1.0/kappa)*MAX(1.0,std::log(30.0*(z0/ks)));

    return dn>1.0e-12 ? ut/(uplus*uplus*dn) : 0.0;
}

void nhflow_momentum_SI::friction(lexer *p, fdm_nhf *d)
{
    // bed friction rate gamma of the bottom layer (A 519 1), implicit in the column operator; the
    // velocity of a face: normal from the face discharge, tangential the mean of the two cells
    double un,ut,nx,ny;

    SLICELOOP1
    gmx(i,j) = 0.0;

    SLICELOOP2
    gmy(i,j) = 0.0;

    SLICELOOP4
    gmc(i,j) = 0.0;

    if(p->A519!=1 && p->A519!=2)
    return;

    k=0;
    const double ds0 = p->DZN[KP];

    SLICELOOP1
    if(Hx(i,j)>0.0)
    {
    fnorm(p,1,i,j,nx,ny);
    un = Qx[PIJK]/(Hx(i,j)*cutx(i,j));
    ut = (-ny*0.5*(d->U[IJK] + d->U[Ip1JK]) + nx*0.5*(d->V[IJK] + d->V[Ip1JK]))*p->y_dir;

    gmx(i,j) = bed_gamma(p,sqrt(un*un + ut*ut),ds0*Hx(i,j),0.5*(d->ks(i,j) + d->ks(i+1,j)));
    }

    if(p->j_dir==1)
    SLICELOOP2
    if(Hy(i,j)>0.0)
    {
    fnorm(p,2,i,j,nx,ny);
    un = Qy[PIJK]/(Hy(i,j)*cuty(i,j));
    ut = -ny*0.5*(d->U[IJK] + d->U[IJp1K]) + nx*0.5*(d->V[IJK] + d->V[IJp1K]);

    gmy(i,j) = bed_gamma(p,sqrt(un*un + ut*ut),ds0*Hy(i,j),0.5*(d->ks(i,j) + d->ks(i,j+1)));
    }

    SLICELOOP4
    WETDRY
    if(d->WL(i,j)>p->A544)
    {
    un = d->U[IJK];
    ut = d->V[IJK]*p->y_dir;

    gmc(i,j) = bed_gamma(p,sqrt(un*un + ut*ut),ds0*d->WL(i,j),d->ks(i,j));
    }
}

void nhflow_momentum_SI::eddy_algebraic(lexer *p, fdm_nhf *d)
{
    // A 547 c nu0: nu_t = c kappa (u*_b + u*_s) z' (1 - z'/h) + nu0 at the centre of every layer, z' = sigma h
    // above the bed (the parabolic profiles of the bed and of the surface boundary layer, Davies 1985);
    // u*_b = |u_b|/u+ from the log law of the bottom layer (as bed_gamma: u+ = 1/kappa max(1, ln(30 z0/ks)),
    // z0 = max(dn/2, ks/30)), so that the eddy viscosity belongs to the bed stress of the column operator;
    // u*_s = sqrt(|tau_s|/rho_w) of the met forcing (W 200, wind stress of the step before), 0 without it.
    // All columns incl. the ghost cells (each column from its own state), dry columns nu0.
    // A 623 (P12c): the stratified part damped by the stability functions of Ri (nhflow_stratification.h),
    // nu_t = nu_n f_m(Ri) + nu0, and the tracer diffusivity K = (nu_n f_h(Ri) + nu0)/sigma_t (KV)
    const double kappa = 0.4;
    const int ii=i, jj=j, kk=k;
    const double sigt = p->A605_sig>0.0 ? p->A605_sig : 1.0;

    if(KV!=nullptr)
    nhflow_n2(p,d,N2);

    for(i=p->imin; i<p->imin+p->imax; ++i)
    for(j=p->jmin; j<p->jmin+p->jmax; ++j)
    {
        const double h = d->WL(i,gcsl_yrow(p,j));   // (gcsl_yskip: the y ghost rows from the cell row)
        const double ustar = col_ustar(p,d,h);

        double zs = 0.0;
        for(k=0; k<p->knoz; ++k)
        {
            const double sc = zs + 0.5*p->DZN[KP];
            zs += p->DZN[KP];
            const double nun = p->A547_c*kappa*ustar*sc*(1.0-sc)*MAX(h,0.0);

            if(KV==nullptr)
            d->EV[IJK] = nun + p->A547_nu0;

            else
            {
            const double Ri = nhflow_ri(p,d,N2,i,j,k);
            d->EV[IJK] = nun*nhflow_fm(p,Ri) + p->A547_nu0;
            KV[IJK] = (nun*nhflow_fh(p,Ri) + p->A547_nu0)/sigt;
            }
        }
    }

    i=ii; j=jj; k=kk;
}

double nhflow_momentum_SI::col_ustar(lexer *p, fdm_nhf *d, double h)
{
    // u* = u*_b + u*_s of the column (i,j) (A 547, eddy_algebraic): u*_b = |u_b|/u+ from the log law of the bottom
    // layer, u*_s = sqrt(|tau_s|/rho_w) of the met forcing; 0 in a dry column
    const double kappa = 0.4;
    double ustar = 0.0;

    if(h>p->A544 && p->wet[IJ]==1)
    {
        const int kk=k;
        k=0;
        const double dn = p->DZN[KP]*h;
        const int jr = gcsl_yrow(p,j);    // (gcsl_yskip: the y ghost rows from the cell row)
        double ks = d->ks(i,jr);
        if(ks<=0.0)
        ks = 0.0001;
        double z0 = 0.5*dn;
        if(30.0*z0<ks)
        z0 = ks/30.0;
        const double uplus = (1.0/kappa)*MAX(1.0,std::log(30.0*(z0/ks)));
        const double ub = sqrt(d->U[IJK]*d->U[IJK] + d->V[IJK]*d->V[IJK]*p->y_dir);
        ustar = ub/uplus;
        k=kk;

        if(pmet!=nullptr && pmet->wind)
        ustar += sqrt(sqrt(pmet->Tx(i,jr)*pmet->Tx(i,jr) + pmet->Ty(i,jr)*pmet->Ty(i,jr)));
    }

    return ustar;
}

void nhflow_momentum_SI::eddy_floor(lexer *p, fdm_nhf *d)
{
    // A 627 c h: with a turbulence model (A 560 > 0), nu_t >= w c kappa u* z' (1 - z'/h) at the centre of every layer,
    // the parabolic profile of A 547 (u* = col_ustar), w = 1 for depth <= h, linear to 0 at 2h (h <= 0: w = 1).
    // In thin water (a few decimetres over the intertidal flats) the 2-equation model on a few sigma layers with
    // time steps much longer than its time scale k/eps loses the turbulence of the upper layers (k -> 1e-11,
    // nu_t at its floor 1e-4 nu): they decouple from the bed stress and are accelerated by the surface slope
    // (Tagus, k-epsilon: 7-8 m/s in 0.3-0.9 m of water, against <= 3 m/s with A 547). The floor keeps them
    // coupled; the production of the next turbulence step (nhflow_strain::Pk_update, from d->EV) then rebuilds k.
    // In the equilibrium of an open channel the model's own nu_t is of the order of the profile, so the floor
    // only acts where the model has lost its turbulence. With A 623 the floor is damped by f_m(Ri) as A 547.
    // All columns incl. the ghost cells (each column from its own state), as eddy_algebraic.
    const double kappa = 0.4;
    const int ii=i, jj=j, kk=k;
    const double hf = p->A627_h;

    if(N2!=nullptr)
    nhflow_n2(p,d,N2);

    for(i=p->imin; i<p->imin+p->imax; ++i)
    for(j=p->jmin; j<p->jmin+p->jmax; ++j)
    {
        const double h = d->WL(i,gcsl_yrow(p,j));   // (gcsl_yskip: the y ghost rows from the cell row)
        const double ustar = col_ustar(p,d,h);

        if(ustar<=0.0)
        continue;

        double w = 1.0;
        if(hf>0.0)
        w = MAX(0.0,MIN(1.0,2.0-h/hf));

        if(w<=0.0)
        continue;

        double zs = 0.0;
        for(k=0; k<p->knoz; ++k)
        {
            const double sc = zs + 0.5*p->DZN[KP];
            zs += p->DZN[KP];
            double nuf = w*p->A627_c*kappa*ustar*sc*(1.0-sc)*h;

            if(N2!=nullptr)
            nuf *= nhflow_fm(p,nhflow_ri(p,d,N2,i,j,k));

            if(p->DF[IJK]>0 && d->EV[IJK]<nuf)
            d->EV[IJK] = nuf;
        }
    }

    i=ii; j=jj; k=kk;
}

double nhflow_momentum_SI::thin_depth(lexer *p)
{
    // A 546, the depth below which the velocities are desingularised. Its default of 0.05 m is a value of the field: in a
    // laboratory surf zone the bores run in less water, their velocities came out too small and they lost too little height.
    // With generated waves (B 92) a tenth of their height at most
    const double H = p->B92>0 ? MAX(p->B91_1,p->B93_1) : 0.0;

    if(p->A546!=0.05)
    return p->A546;

    // without generated waves: with the cells of the grid (thin_ini)
    return H>0.0 ? MIN(p->A546,0.1*H) : MIN(p->A546,thin_cell);
}

void nhflow_momentum_SI::thin_ini(lexer *p, ghostcell *pgc)
{
    // the default of A 546 on a fine grid: a twentieth of the cell size, 5 A 544 at least; cells of 1 m and more keep the
    // 0.05 m. Below A 546 the momentum is advected with less than its velocity (48 % at 0.6 A 546), gravity acts in full:
    // a steady sheet of 3 cm behind a dam in the laboratory (dx 5 cm) ran at 4 - 5 m/s with the 0.05 m, its head gives 2.5
    // m/s; the explicit step and A 546 0.005: 2.2 - 2.4 m/s. The mean cell size of all ranks, the depth in steps of 0.1 mm
    // (the same on any number of ranks); the patches and blocks take that of the native grid (nhflow_amr)
    double hx, hy;
    nh_spacing(p,pgc->mpi_comm,hx,hy);
    const double h = p->j_dir==1 ? MIN(hx,hy) : hx;

    thin_cell = MAX(1.0e-4*floor(500.0*h + 0.5),5.0*p->A544);
}

double nhflow_momentum_SI::vb_layer(lexer *p, fdm_nhf *d, int a, int b, int kk)
{
    // the breaking viscosity of layer kk of column (a,b), as nhflow_idiff_v: A 550 1 in the top layer, A 550 3/4 in all
    // layers (A 550 4 with the depth profile of the orbital velocity, nhflow_vbz)
    if(pbrk==nullptr)
    return 0.0;

    if(p->A550>=3)
    return nhflow_vbz(p,d,a,b,p->ZP[kk+marge]);

    return kk==p->knoz-1 ? d->vb(a,b) : 0.0;
}

void nhflow_momentum_SI::vb_col(lexer *p, fdm_nhf *d, int a, int b, double *v)
{
    // vb_layer of all layers of the column (a,b)
    const int K = p->knoz;

    if(pbrk==nullptr || d->vb(a,b)==0.0)
    {
    for(int q=0;q<K;++q)
    v[q] = 0.0;
    return;
    }

    for(int q=0;q<K;++q)
    v[q] = vb_layer(p,d,a,b,q);
}

void nhflow_momentum_SI::col_nu(lexer *p, fdm_nhf *d, int i1, int j1, int i2, int j2, double *nu)
{
    // layer viscosities of the column (i1,j1), or the mean of two columns (a face), for the vertical diffusion:
    // the breaking viscosity with its vertical share A 556 (the horizontal diffusion takes vb_layer in full)
    const int K = p->knoz;

    if(!visc)
    {
    for(int q=0;q<K;++q)
    nu[q] = 0.0;
    return;
    }

    auto col = [&](int a, int b, double *n)
    {
        const int q0 = (a-p->imin)*p->jmax*p->kmax + (b-p->jmin)*p->kmax - p->kmin;
        const double *__restrict v = d->VISC+q0, *__restrict e = d->EV+q0;

        if(pbrk==nullptr || d->vb(a,b)==0.0)
        {
        for(int q=0;q<K;++q)
        n[q] = v[q] + e[q];
        return;
        }

        const double sh = nhflow_vbv(p);
        for(int q=0;q<K;++q)
        n[q] = v[q] + e[q] + sh*vb_layer(p,d,a,b,q);
    };

    col(i1,j1,nu);

    if(i1==i2 && j1==j2)
    return;

    double *n2 = wn2.data();
    col(i2,j2,n2);

    for(int q=0;q<K;++q)
    nu[q] = 0.5*(nu[q] + n2[q]);
}

// the sigma grid of the column operator: the products of the layer distances and thicknesses of the diffusion, the weights
// of layer q at its upper (cgt) and of layer q-1 at its lower interface (cgb) for the central interface values
void nhflow_momentum_SI::col_grid(lexer *p)
{
    const int K = p->knoz;
    const double *zn = p->DZN+marge, *zp = p->DZP+marge;

    cgu.assign(K,1.0); cgl.assign(K,1.0);
    cgt.assign(K,0.5); cgb.assign(K,0.5);
    wn2.assign(K,0.0); wom.assign(K+1,0.0);
    wdg.assign(K,0.0); wcp.assign(K,0.0);

    for(int q=0;q<K;++q)
    {
    cgu[q] = zp[q]*zn[q];
    cgl[q] = zp[q-1]*zn[q];

        if(q<K-1)
        cgt[q] = zn[q+1]/(zn[q] + zn[q+1]);

        if(q>0)
        cgb[q] = zn[q]/(zn[q-1] + zn[q]);
    }
}

void nhflow_momentum_SI::col_coef(lexer *p, fdm_nhf *d, double h, int i1, int j1, int i2, int j2, const double *nu,
                                  double *cu, double *cl, double *cd)
{
    // vertical diffusion of the layer variable (UH per unit sigma), as the vertical rows of nhflow_idiff:
    // dt nu_{k+1/2} sigz^2/(dsigP_k dsig_k), nu at the level the mean of the two layers, no flux at the
    // bed and the surface (the bed shear is gamma);
    // vertical advection (sigma velocity omega of the step before, the mean of the two columns at a
    // face), implicit: the flux omega u at k+1/2 over dsig_k h, zero at the bed and the surface; conservative
    // (the columns of the matrix weighted with dsig sum to one), so omega does not limit the time step.
    // A 510 11: Crank-Nicolson (thv 1/2, the explicit half on the column of t^n, col_adv_rhs) with omega at
    // t^{n+1/2} (nh_begin); implicit Euler with the omega of the step before was first order in time (Stokes-5:
    // about 0.4 % of the wave speed at T/40).
    // The interface value u_{k+1/2}: linear between the two layer centres, blended to the upwind value where the
    // vertical Courant number c = dt |omega|/(dsig h) of the interface exceeds 1/2 (weight of the central value
    // min(1, max(0, 2 - 2c)), upwind from c = 1). The upwind value alone damped waves through omega (of the order of the
    // wave amplitude): a standing wave kh 4, 4 layers, a/h 0.0016 lost 1.1e-3 of its amplitude per period with it,
    // 8.8e-5 with the central value (Basilisk multilayer 7.3e-5); the loss of the upwind value is proportional to the
    // amplitude and to the layer thickness. The lock exchange (nhflow_2d_si_density_lock) runs its fronts at 0.97 instead
    // of 0.94 of 1/2 sqrt(g' H). A 549 1 (velocity form) keeps the upwind value
    const double hh = MAX(h,p->A544);
    const double s2 = 1.0/(hh*hh);
    const int K = p->knoz;
    const double dt = p->dt;

    if((int)cgu.size()!=K)
    col_grid(p);

    // omega at the interfaces, the mean of the two columns; 0 at the bed and the surface
    double *__restrict o = wom.data();
    {
    const double *__restrict o1 = d->omegaF + (i1-p->imin)*p->jmax*p->kmaxF + (j1-p->jmin)*p->kmaxF - p->kmin;
    const double *__restrict o2 = d->omegaF + (i2-p->imin)*p->jmax*p->kmaxF + (j2-p->jmin)*p->kmaxF - p->kmin;
    for(int q=1;q<K;++q)
    o[q] = 0.5*(o1[q] + o2[q]);
    o[0] = o[K] = 0.0;
    }

    double *__restrict u = cu, *__restrict l = cl, *__restrict c = cd;
    double *__restrict vu = vau.data(), *__restrict vl = val.data(), *__restrict vd = vad.data();
    const double *__restrict zn = p->DZN+marge, *__restrict n = nu;
    const double *__restrict gu = cgu.data(), *__restrict gl = cgl.data(), *__restrict gt = cgt.data(), *__restrict gb = cgb.data();

    // A 549 1 (velocity form): the advective part omega du/dsigma alone with upwind interface values, the continuity part
    // is in h^{n+1}
    if(elm_mode(p)==1)
    for(int q=0;q<K;++q)
    {
    const double a = dt/(zn[q]*hh);
    vu[q] = a*MAX(-o[q+1],0.0);
    vl[q] = a*MAX(o[q],0.0);
    vd[q] = 0.0;
    }

    // the interface values between the layer centres, blended to the upwind value where the vertical Courant number of
    // the interface exceeds 1/2: the weights bt, bb of the central value, 1 up to the vertical Courant number 1/2, 0 from 1;
    // the fluxes F_{q+1/2} = ctq x_q + ctp x_{q+1}, F_{q-1/2} = cbm x_{q-1} + cbq x_q
    else
    for(int q=0;q<K;++q)
    {
    const double a = dt/(zn[q]*hh);
    const double ot = o[q+1], ob = o[q];
    const double ct = 2.0 - 2.0*a*fabs(ot), cb = 2.0 - 2.0*a*fabs(ob);
    const double bt = ct>1.0 ? 1.0 : (ct>0.0 ? ct : 0.0), bb = cb>1.0 ? 1.0 : (cb>0.0 ? cb : 0.0);
    const double otp = ot>0.0 ? ot : 0.0, otm = ot<0.0 ? -ot : 0.0, obp = ob>0.0 ? ob : 0.0, obm = ob<0.0 ? -ob : 0.0;
    const double ctq =  (1.0-bt)*otp + bt*ot*gt[q];
    const double ctp = -(1.0-bt)*otm + bt*ot*(1.0-gt[q]);
    const double cbm =  (1.0-bb)*obp + bb*ob*gb[q];
    const double cbq = -(1.0-bb)*obm + bb*ob*(1.0-gb[q]);

    // as the upwind coefficients: row a (F_{q+1/2} - F_{q-1/2}) = (vau + val + vad) x_q - vau x_{q+1} - val x_{q-1}
    const double xu = -a*ctp, xl = a*cbm;
    vu[q] = xu;
    vl[q] = xl;
    vd[q] = a*(ctq - cbq) - xu - xl;
    }

    const double th = thv;

    for(int q=0;q<K-1;++q)
    u[q] = dt*0.5*(n[q]+n[q+1])*s2/gu[q];
    u[K-1] = 0.0;

    for(int q=1;q<K;++q)
    l[q] = dt*0.5*(n[q]+n[q-1])*s2/gl[q];
    l[0] = 0.0;

    for(int q=0;q<K;++q)
    {
    u[q] += th*vu[q];
    l[q] += th*vl[q];
    c[q] = th*vd[q];
    }

    // VRANS: the rows times the inertia factor; the layer drag (VRANS, the walls of A 519 2) on the diagonal
    if(vcD!=nullptr)
    vr_col(p,cu,cl,cd);
}

double nhflow_momentum_SI::col_depth(lexer *p, fdm_nhf *d, int a, int c)
{
    // the depth of the column operator of a cell (col_coef: the vertical advection and diffusion of UH, VH, WH per unit
    // sigma). With the Crank-Nicolson vertical advection of tl2 the depth of t^{n+1/2}: the operator acts on UH^{n+1}
    // (on WL^{n+1}) and on UH^n (on WL^n), so with WL^n the flux omega u of t^{n+1} came with the factor WL^{n+1}/WL^n,
    // first order in dt and growing with the amplitude (the steep periodic wave, Stokes-5, kh 3, H/L 0.066, 4 layers,
    // C 2, lost 1.3 % more of its height over 22 L). The faces have it already (H_f of t^{n+1/2}, nh_begin). With the
    // non-hydrostatic pressure the depth of the layer thicknesses of the phi terms (nWLh, nh_levels: w* of the
    // constraint, nh_prepare, and WH of cell_update must be the same); hydrostatic: the mean of WL^n and WL^{n+1}
    // (cell_update, after eta_update)
    const double h0 = WL0(a,c);

    if(!tl2 || thv>=1.0 || elm_mode(p)==1 || h0<=10.0*p->A544)
    return h0;

    const double h = nh ? nWLh[(a-p->imin)*p->jmax + (c-p->jmin)] : 0.5*(h0 + d->WL(a,c));

    return h>10.0*p->A544 ? h : h0;
}

void nhflow_momentum_SI::col_adv_rhs(lexer *p, const double *x0, double *b)
{
    // the explicit part of the vertical advection (thv < 1): b -= (1 - thv) dt V x0, with the coefficients of the last
    // col_coef
    if(thv>=1.0)
    return;

    const int K = p->knoz;
    const double *__restrict vu = vau.data(), *__restrict vl = val.data(), *__restrict vd = vad.data(), *__restrict x = x0;
    double *__restrict r = b;
    const double w = 1.0-thv;

    for(int q=0;q<K;++q)
    {
    double v = (vu[q] + vl[q] + vd[q])*x[q];
    if(q<K-1) v -= vu[q]*x[q+1];
    if(q>0) v -= vl[q]*x[q-1];
    r[q] -= w*v;
    }
}

void nhflow_momentum_SI::col_va(lexer *p, const double *x1, const double *x0, double h, double *out)
{
    // A 510 11 (tl2): the vertical advection of the step in a cell column, -(thv V x1 + (1 - thv) V x0), with x the layer
    // momentum per unit sigma (x1 of t^{n+1}, x0 of t^n) and the coefficients of the last col_coef; per unit time and
    // depth of t^{n+1} (h), i.e. as an acceleration (finish: acc, of which it is a part, on the same depth)
    const int K = p->knoz;
    const double s = 1.0/(MAX(h,p->A544)*p->dt);
    const double *__restrict vu = vau.data(), *__restrict vl = val.data(), *__restrict vd = vad.data();
    const double *__restrict a = x1, *__restrict c = x0;
    double *__restrict o = out;
    const double w1 = thv, w0 = 1.0-thv;

    for(int q=0;q<K;++q)
    {
    const double vp = vu[q] + vl[q] + vd[q];
    double v1 = vp*a[q], v0 = vp*c[q];
    if(q<K-1) { v1 -= vu[q]*a[q+1]; v0 -= vu[q]*c[q+1]; }
    if(q>0) { v1 -= vl[q]*a[q-1]; v0 -= vl[q]*c[q-1]; }
    o[q] = -(w1*v1 + w0*v0)*s;
    }
}

void nhflow_momentum_SI::col_factor(lexer *p, const double *cu, const double *cl, const double *cd, double dtgam)
{
    // A x = b, A = I - dt L_v + dt V_omega + dt gamma e_0 e_0^T: tridiagonal, upper -cu, lower -cl,
    // diagonal 1 + cu + cl + cd (an M-matrix, column dominant with the weights dsig, with the upwind vertical advection;
    // the central one (col_vadv_central) adds off-diagonals of either sign only where the vertical Courant number is below 1):
    // Thomas algorithm; here its factors, the reciprocal pivots wdg and wcp: every right-hand side of the column with
    // col_subst
    const int K = p->knoz;
    double *__restrict g = wdg.data(), *__restrict c = wcp.data();

    double rd = 1.0/(1.0 + cu[0] + cl[0] + cd[0] + dtgam);
    double cp = -cu[0]*rd;
    g[0] = rd;
    c[0] = cp;

    for(int q=1;q<K;++q)
    {
    rd = 1.0/(1.0 + cu[q] + cl[q] + cd[q] + cl[q]*cp);
    cp = -cu[q]*rd;
    g[q] = rd;
    c[q] = cp;
    }
}

void nhflow_momentum_SI::col_subst(lexer *p, const double *cl, const double *b, double *x)
{
    // x = A^-1 b with the factors of the last col_factor (cl as there)
    const int K = p->knoz;
    const double *__restrict g = wdg.data(), *__restrict c = wcp.data();

    double y = b[0]*g[0];
    x[0] = y;

    for(int q=1;q<K;++q)
    {
    y = (b[q] + cl[q]*y)*g[q];
    x[q] = y;
    }

    for(int q=K-2;q>=0;--q)
    {
    y = x[q] - c[q]*y;
    x[q] = y;
    }
}

void nhflow_momentum_SI::col_solve(lexer *p, const double *cu, const double *cl, const double *cd, double dtgam, const double *b, double *x)
{
    col_factor(p,cu,cl,cd,dtgam);
    col_subst(p,cl,b,x);
}

void nhflow_momentum_SI::bc_setup(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // open boundary faces of the domain edges, from the ghost cells set by ioflow / iowave
    //  discharge (inflow B 60, wave generation B 98 >= 3, clamped discharge edge B 520 6):
    //     the layer discharges of the ghost state, Q_k = u_n,k h_g
    //  water level (outflow with F 50 2/4, clamped level edge B 520 5): Dirichlet eta_b
    //  Riemann edge (B 520 3), active absorption (B 99 >= 3), free outflow: the incoming
    //     invariant of the ghost column R = u_n,g + 2 sqrt(g h_g), linearised column discharge
    //     q_in = h (R - 2c) + (R - 3c)(eta^{n+1} - eta^n), implicit in eta^{n+1}
    //  Flather edge (B 520 4): q_in = h (u_n,g + sqrt(g/h) eta^n) - sqrt(g h) eta^{n+1}
    //  radiating faces distribute q over the layers with the profile of the upwind side
    //  the ghost state is that of the start of the step (one step behind the background)
    const int K = p->knoz;
    double eu,df;

    bcf.clear();

    // WL, eta with the boundary values: water level outflow (ioflow), open edges (iowave); the
    // routines write eta (ioflow also the outflow cells), which is restored
    for(i=p->imin; i<p->imin+p->imax; ++i)
    for(j=p->jmin; j<p->jmin+p->jmax; ++j)
    {
    WLb(i,j) = d->WL(i,j);
    tE(i,j) = d->eta(i,j);
    }

    pflow->fsfinflow_nhflow(p,d,pgc,WLb);

    for(i=p->imin; i<p->imin+p->imax; ++i)
    for(j=p->jmin; j<p->jmin+p->jmax; ++j)
    {
    etaB(i,j) = d->eta(i,j);
    d->eta(i,j) = tE(i,j);
    }

    const int inflow_open  = (p->B98>=3 || p->B60>=1) ? 1 : 0;
    const int outflow_open = (p->B99>=3 || p->B60>=1) ? 1 : 0;
    const bool surfb = d->wave!=nullptr && d->wave->surfbeat();

    GCSL4LOOP
    {
    bc_face f;

    f.i  = i = p->gcbsl4[n][0];
    f.j  = j = p->gcbsl4[n][1];
    f.cs = p->gcbsl4[n][3];
    const int bc = p->gcbsl4[n][4];

        if(p->j_dir==0 && (f.cs==2 || f.cs==3))
        continue;

        if(f.cs==1) {f.fi=i-1; f.fj=j; f.gi=i-1; f.gj=j; f.s= 1.0;}
        if(f.cs==4) {f.fi=i;   f.fj=j; f.gi=i+1; f.gj=j; f.s=-1.0;}
        if(f.cs==3) {f.fi=i; f.fj=j-1; f.gi=i; f.gj=j-1; f.s= 1.0;}
        if(f.cs==2) {f.fi=i; f.fj=j;   f.gi=i; f.gj=j+1; f.s=-1.0;}

        const bool xf = (f.cs==1 || f.cs==4);
        const int dir = xf ? 1 : 2;

        // geometry of the face: normal distance of the centres, length, cell width across it, the unit
        // normal towards +i / +j (curvilinear grid: from the geometry layer)
        f.dxp = fdn(p,dir,f.fi,f.fj);
        f.ds = flen(p,dir,f.fi,f.fj);
        f.dxn = carea(p,i,j)/MAX(f.ds,1.0e-20);
        fnorm(p,dir,f.fi,f.fj,f.nx,f.ny);

        if(p->geo_curv!=1)
        f.dxn = xf ? p->DXN[IP] : p->DYN[JP];

        slice &Hf  = xf ? (slice&)Hx  : (slice&)Hy;
        slice &alf = xf ? (slice&)alx : (slice&)aly;
        slice &gmf = xf ? (slice&)gmx : (slice&)gmy;
        slice &af  = xf ? (slice&)ax  : (slice&)ay;
        slice &kf  = xf ? (slice&)kx  : (slice&)ky;
        slice &qEf = xf ? (slice&)qxE : (slice&)qyE;
        slice &gf  = xf ? (slice&)gx0 : (slice&)gy0;
        slice &qf  = xf ? (slice&)qx  : (slice&)qy;
        double *Qf = xf ? Qx : Qy;

        Hf(f.fi,f.fj) = 0.0;
        alf(f.fi,f.fj) = 1.0;
        gmf(f.fi,f.fj) = 0.0;
        af(f.fi,f.fj) = 0.0;
        kf(f.fi,f.fj) = 0.0;
        qEf(f.fi,f.fj) = 0.0;
        gf(f.fi,f.fj) = 0.0;

        auto Qface = [&](int kk) -> double& { return Qf[PIX(f.fi,f.fj,kk)]; };
        auto cidx = [&](int ii, int jj, int kk) { return (ii-p->imin)*p->jmax*p->kmax + (jj-p->jmin)*p->kmax + kk-p->kmin; };

        // boundary type (open: an edge of B 520; the face of a solid inside the grid that faces the same way is a wall)
        const bool open = open_edge(p,f.cs,bc,i,j);
        f.type = 0;

        if(open && method[f.cs]>0)
        {
        if(method[f.cs]==3) f.type = bc_riemann;
        if(method[f.cs]==4) f.type = bc_flather;
        if(method[f.cs]==5) f.type = bc_level;
        if(method[f.cs]==6) f.type = bc_flux;
        }

        else
        if((bc==1 || bc==6) && inflow_open==1)
        f.type = bc_flux;

        else
        if((bc==2 || bc==7 || bc==8) && outflow_open==1)
        f.type = ((p->F50==2 || p->F50==4) && p->B99<3) ? bc_level : bc_riemann;

        // patch in- and outlets (B 411-422 on B 440-442, as sflow_momentum_SI::bc_setup): the ghost cells hold the
        // patch state (patch_ghosts: the inlet velocity on all layers, zero gradient at the outlets)
        //  inlet (B 411, 414, 415, 421): the layer discharges of the ghost velocity, the depth of the cell
        //  outlet with a water level (B 413, 422): Dirichlet level
        //  outlet without a level: free outflow (Riemann invariant of the zero-gradient ghost column)
        else
        if(patch_bc(bc))
        {
        f.type = patch_inlet(bc) ? bc_flux : (patch_fsf(bc) ? bc_level : bc_riemann);

            const patch_obj *pt = patch_of(f.i,f.j,f.cs);

            if(f.type==bc_flux)
            WLb(f.gi,f.gj) = WL0(f.i,f.j);

            else
            if(f.type==bc_level && pt!=nullptr)
            {
            etaB(f.gi,f.gj) = pt->waterlevel - p->wd;
            WLb(f.gi,f.gj) = MAX(etaB(f.gi,f.gj) + d->depth(f.gi,f.gj), 0.0);
            }

            else
            {
            WLb(f.gi,f.gj) = WL0(f.i,f.j);
            etaB(f.gi,f.gj) = eta0(f.i,f.j);
            }
        }

        // SEASTATE surfbeat (A 770 1): the absorbing-generating long-wave boundary at the x- side (Van Dongeren and
        // Svendsen 1997; seastate_coupling::longwave_bc), u_g = q_b/h - sqrt(g/h) (eta_1 - zeta_b) in the ghost cells
        // (si_begin): with them the Flather face is q_in = q_b + sqrt(g h) zeta_b - sqrt(g h) eta^{n+1}, implicit in
        // eta^{n+1}; the level of the ghost cells is that of the first cell
        if(surfb && f.cs==1 && p->origin_i+i==0 && !patch_bc(bc) && p->wet[IJ]==1 && WL0(i,j)>p->A705)
        {
        f.type = bc_flather;
        WLb(f.gi,f.gj) = WL0(f.i,f.j);
        etaB(f.gi,f.gj) = eta0(f.i,f.j);
        }

        // wall: the face stays closed
        if(f.type==0)
        {
        qf(f.fi,f.fj) = 0.0;

        for(k=0;k<K;++k)
        Qface(k) = 0.0;

        continue;
        }

        // the open side of a coast (B 520 1, edges 3 and 4)
        const bool coast = open && ((f.cs==3 && pflow->open_coast(3)) || (f.cs==2 && pflow->open_coast(4)));

        // interior and ghost state of t^n
        const double hi = WL0(i,j);
        const double etai = eta0(i,j);
        const double hg = WLb(f.gi,f.gj);

        f.Qg.assign(K,0.0);
        f.wo.assign(K,1.0);
        f.ug.assign(K,0.0);
        f.vg.assign(K,0.0);
        f.wg.assign(K,0.0);

        double ung=0.0, uni=0.0;

        for(k=0;k<K;++k)
        {
        const int g0 = cidx(f.gi,f.gj,k);
        const int c0 = cidx(i,j,k);

        f.ug[k] = d->U[g0];
        f.vg[k] = d->V[g0]*p->y_dir;
        // the vertical velocity carried in through a fixed-discharge inflow (bc_flux): zero gradient, w of the boundary
        // column. With the ghost w (0 at an ioflow inflow), the advection of w through the face took the w of the
        // column out at the rate u (w_0 - 0)/dx, which the non-hydrostatic constraint answered with a suction phi:
        // under a surface that slopes down from the inflow, w_0 < 0, phi < 0 held the level up, the slope stayed
        // and with it w_0 (self-sustaining; Szydlowski 2011 bridge piers, dx 1 cm: +0.11 m at the inflow, Hi 0.37
        // against 0.26 m, after the start-up surge reached the inflow; the explicit NHFLOW and dx 2 cm relax)
        f.wg[k] = f.type==bc_flux ? d->W[c0] : d->W[g0];

        ung += p->DZN[KP]*f.s*(d->U[g0]*f.nx + d->V[g0]*f.ny);
        uni += p->DZN[KP]*f.s*(d->U[c0]*f.nx + d->V[c0]*f.ny);
        }

        f.qin = 0.0;
        f.A = 0.0;
        f.B = 0.0;

        // a dry boundary cell: only an inflowing discharge
        if((p->wet[IJ]==0 || hi<=p->A544) && f.type!=bc_flux)
        {
        qf(f.fi,f.fj) = 0.0;

        for(k=0;k<K;++k)
        Qface(k) = 0.0;

        continue;
        }

        // layer profiles of the radiating faces: inflow of the ghost column, outflow of the interior
        auto profile = [&](vector<double> &w, bool ghost, double ubar)
        {
            bool ok = fabs(ubar)>1.0e-6;

            for(k=0;k<K && ok;++k)
            {
            const int c = ghost ? cidx(f.gi,f.gj,k) : cidx(i,j,k);
            w[k] = f.s*(d->U[c]*f.nx + d->V[c]*f.ny)/ubar;

            if(w[k]<0.0 || w[k]>3.0)
            ok = false;
            }

            if(!ok)
            for(k=0;k<K;++k)
            w[k] = 1.0;
        };

        if(f.type==bc_flux)
        {
        const double h = hg>p->A544 ? hg : hi;

            for(k=0;k<K;++k)
            {
            const int g0 = cidx(f.gi,f.gj,k);
            f.Qg[k] = f.s*(d->U[g0]*f.nx + d->V[g0]*f.ny)*h;
            f.qin += p->DZN[KP]*f.Qg[k];
            }

            if(!qini)
            {
            for(k=0;k<K;++k)
            Qface(k) = f.s*f.Qg[k];

            qf(f.fi,f.fj) = f.s*f.qin;
            }
        }

        if(f.type==bc_riemann || f.type==bc_flather)
        {
        profile(f.Qg,true,ung);
        profile(f.wo,false,uni);

            if(f.type==bc_riemann)
            {
            const double ci = sqrt(g*hi);
            const double R = ung + 2.0*sqrt(g*MAX(hg,1.0e-6));

            f.B = MAX(3.0*ci - R, 0.0);
            f.A = hi*(R - 2.0*ci) + f.B*etai;
            }

            // the open side of a coast (iowave_nhflow_lateral.cpp): the ghost column holds the waves of the edge cell, moved
            // on by one cell, and its mean flow. The mean of the two transports and half of the long-wave speed times the
            // difference in level, as the fluxes of the explicit step: without a mean of its own. The invariant of the
            // ghost column with the level inside, h_i (u_g + 2 c_g - 2 c_i), has a mean outflow of about
            // sqrt(g/h) (var(eta) - cov(eta_i,eta_g)) at both sides, which took the undertow with it
            if(f.type==bc_riemann && coast)
            {
            const double cm = 0.5*sqrt(g*0.5*(hi+hg));

            f.B = cm;
            f.A = 0.5*(hi*uni + hg*ung) + cm*(hg - hi + etai);
            }

            if(f.type==bc_flather)
            {
            f.B = sqrt(g*hi);
            f.A = hi*(ung + sqrt(g/hi)*etai);
            }

            if(!qini)
            {
            qf(f.fi,f.fj) = 0.0;

                for(k=0;k<K;++k)
                {
                Qface(k) = hi*(d->U[cidx(i,j,k)]*f.nx + d->V[cidx(i,j,k)]*f.ny);
                qf(f.fi,f.fj) += p->DZN[KP]*Qface(k);
                }
            }
        }

        if(f.type==bc_level)
        {
        const double etab = etaB(f.gi,f.gj);

        df = 0.5*(d->depth(i,j) + d->depth(f.gi,f.gj));

            if(!qini)
            {
            qf(f.fi,f.fj) = 0.0;

                for(k=0;k<K;++k)
                {
                Qface(k) = UH0[PIX(i,j,k)]*f.nx + VH0[PIX(i,j,k)]*f.ny;
                qf(f.fi,f.fj) += p->DZN[KP]*Qface(k);
                }
            }

        // eta upwind of the face discharge (inward: the boundary value)
        const double qin_n = f.s*qf(f.fi,f.fj);

        if(qin_n>1.0e-12)
        eu = etab;

        else
        if(qin_n<-1.0e-12)
        eu = etai;

        else
        eu = MAX(etab,etai);

        const double h = eu + df;

            if(h<=p->A544)
            {
            qf(f.fi,f.fj) = 0.0;

            for(k=0;k<K;++k)
            Qface(k) = 0.0;

            continue;
            }

        Hf(f.fi,f.fj) = h;

            if(p->A519==1 || p->A519==2)
            {
            k=0;
            const double ds0 = p->DZN[KP];
            const double un = Qface(0)/h;
            const int c0 = cidx(i,j,0);
            const double ut = (-f.ny*d->U[c0] + f.nx*d->V[c0])*p->y_dir;

            gmf(f.fi,f.fj) = bed_gamma(p,sqrt(un*un + ut*ut),ds0*h,d->ks(i,j));
            }

        // the boundary value for the face gradients of t^n and t^{n+1} (held over the step)
        etaI(f.gi,f.gj) = etab;

        // face gradient in the face direction: (right - left)/dxp
        gf(f.fi,f.fj) = f.s*(etai - etab)/f.dxp;
        }

    bcf.push_back(f);
    }
}

void nhflow_momentum_SI::stage_arrays(int s, double *&UHs, double *&VHs, double *&WHs, double *&UHo, double *&VHo, double *&WHo, double &a)
{
    // SSP-RK of the explicit terms on the sigma grid of t^n (A 510 2: stages 0, 1; 3: 0, 1, 2), the
    // layer transport and omega of the previous step frozen
    double *in[3][3]  = {{UH0,VH0,WH0},{UHa,VHa,WHa},{UHb,VHb,WHb}};
    double *out[3][3] = {{UHa,VHa,WHa},{UHb,VHb,WHb},{UHp,VHp,WHp}};
    const int so = (s==rk-1) ? 2 : s;

    UHs = in[s][0]; VHs = in[s][1]; WHs = in[s][2];
    UHo = out[so][0]; VHo = out[so][1]; WHo = out[so][2];

    if(rk==2)
    a = s==0 ? 0.0 : 0.5;

    else
    a = s==0 ? 0.0 : (s==1 ? 0.75 : 1.0/3.0);
}

void nhflow_momentum_SI::si_stage_vel(lexer *p, fdm_nhf *d, ghostcell *pgc, nhflow_stage_obj &S, int s)
{
    double *UHs,*VHs,*WHs,*UHo,*VHo,*WHo,a;
    stage_arrays(s,UHs,VHs,WHs,UHo,VHo,WHo,a);

    // ghost cells of the stage input, velocities of the stage on the water depth of t^n; the input of stage 0 (UH0)
    // has them from the first pass in the second one (tl2)
    if(!(s==0 && si_pass>0))
    {
    double *F = lfull(p,UHs,0);
    pgc->start4V(p,F,gcval_uh);
    patch_ghosts(p,d,nullptr,nullptr,nullptr,F,nullptr,nullptr);
    lback(p,UHs,0);

    if(p->j_dir==1)     // one row of cells: V, VH stay 0 (their ghost cells too)
    {
    F = lfull(p,VHs,0);
    pgc->start4V(p,F,gcval_vh);
    patch_ghosts(p,d,nullptr,nullptr,nullptr,nullptr,F,nullptr);
    lback(p,VHs,0);
    }

    F = lfull(p,WHs,0);
    pgc->start4V(p,F,gcval_wh);
    patch_ghosts(p,d,nullptr,nullptr,nullptr,nullptr,nullptr,F);
    lback(p,WHs,0);
    }

    // below the depth A 546 desingularised (Kurganov and Petrova 2007), as sflow_momentum_SI::rk_stage:
    // u = sqrt(2) h (uh)/sqrt(h^4 + max(h^4, h_v^4)); a wetting cell gets the momentum of its deep
    // neighbours with the inflow while its depth is that of t^n
    const double ht = thin_depth(p);
    const double hv4 = ht*ht*ht*ht;

    LOOP
    {
        if(p->wet[IJ]==1 && WL0(i,j)>p->A544)
        {
            if(WL0(i,j)>=ht)
            {
            d->U[IJK] = UHs[PIJK]/WL0(i,j);
            d->V[IJK] = VHs[PIJK]/WL0(i,j)*p->y_dir;
            d->W[IJK] = WHs[PIJK]/WL0(i,j);
            }

            else
            {
            const double h = WL0(i,j);
            const double r = sqrt(2.0)*h/sqrt(h*h*h*h + hv4);
            d->U[IJK] = r*UHs[PIJK];
            d->V[IJK] = r*VHs[PIJK]*p->y_dir;
            d->W[IJK] = r*WHs[PIJK];
            }
        }

        else
        {
        d->U[IJK] = 0.0;
        d->V[IJK] = 0.0;
        d->W[IJK] = 0.0;
        }
    }

    // SSP-RK (tl2): the velocities of a later stage carry the acceleration of the step up to the time of that stage
    // (the stage momenta have none of the implicit terms): RK2 stage 2 and RK3 stage 2 at t^{n+1}, RK3 stage 3 at
    // t^{n+1/2}; the acceleration is that of the implicit part of the step before (finish(): gravity, the
    // non-hydrostatic pressure, the column operator, relaxation), as the source of the BCG face values of A 510 11.
    // Without it the advection of the predictor misses the acceleration of the step and the nonlinear terms are first
    // order in time
    if(tl2 && !onestep && s>0)
    {
        const double ts = ((rk==3 && s==2) ? 0.5 : 1.0)*p->dt;

        LOOP
        if(p->wet[IJ]==1 && WL0(i,j)>p->A544)
        {
        d->U[IJK] += ts*accU[PIJK];
        d->V[IJK] += ts*accV[PIJK]*p->y_dir;
        d->W[IJK] += ts*accW[PIJK];
        }
    }

    pgc->start4V(p,d->U,gcval_u);
    if(p->j_dir==1)     // one row of cells: V, VH stay 0 (their ghost cells too)
    pgc->start4V(p,d->V,gcval_v);
    pgc->start4V(p,d->W,gcval_w);

    patch_ghosts(p,d,d->U,d->V,d->W,nullptr,nullptr,nullptr);
}

void nhflow_momentum_SI::si_stage_rhs(lexer *p, fdm_nhf *d, ghostcell *pgc, nhflow_stage_obj &S, int s)
{
    double *UHs,*VHs,*WHs,*UHo,*VHo,*WHo,a;
    stage_arrays(s,UHs,VHs,WHs,UHo,VHo,WHo,a);
    const double alpha = 1.0-a;

    // nets (X 320): the forces of the step in every stage and pass (irhs, jrhs, krhs take them out of Fext, Gext, Hext)
    if(netson || sinkon)
    net_restore(p,d);

    // sources (as the explicit stage, without the pressure terms and the bed friction)
    pturb->isource(p,d);
    pflow->isource_nhflow(p,d,pgc,pvrans,WL0);
    pwind->wind_forcing_nhf_x(p,d,pgc,d->U,d->V,d->F,WL0,d->eta);
    if(pmet!=nullptr)
    pmet->source_nhflow(p,pgc,d->F,0,WL0,lfull(p,UHs,0),lfull(p,VHs,1));   // read only
    if(d->wave!=nullptr)
    d->wave->u_source(p,d);
    if(d->ice!=nullptr)
    d->ice->drag(p,d,0,d->F);
    irhs(p,d,pgc);

    if(FSx!=nullptr)
    LOOP
    FSx[PIJK] = d->F[IJK];

    pturb->jsource(p,d);
    pflow->jsource_nhflow(p,d,pgc,pvrans,WL0);
    pwind->wind_forcing_nhf_y(p,d,pgc,d->U,d->V,d->G,WL0,d->eta);
    if(pmet!=nullptr)
    pmet->source_nhflow(p,pgc,d->G,1,WL0,lfull(p,UHs,0),lfull(p,VHs,1));   // read only
    if(d->wave!=nullptr)
    d->wave->v_source(p,d);
    if(d->ice!=nullptr)
    d->ice->drag(p,d,1,d->G);
    jrhs(p,d,pgc);

    if(FSy!=nullptr)
    LOOP
    FSy[PIJK] = p->j_dir==1 ? d->G[IJK] : 0.0;

    // the stresses of the turbulence model in the w equation (T 33 1, QCR A 563, EARSM A 559): with the non-hydrostatic
    // pressure only. The hydrostatic step (A 520 0) has no pressure that balances d tau_33/dz: w grew with it to
    // 2 m/s in an open channel (400 s), its strain raised nu_t by a factor of 10 to 30 and mixed the profile to a plug
    if(p->A520>0)
    pturb->ksource(p,d);

    else
    LOOP
    d->H[IJK] = 0.0;

    pflow->ksource_nhflow(p,d,pgc,pvrans,WL0);
    krhs(p,d,pgc);

    // advection with the layer transport and omega of the previous step; A 549 1: the velocities at the feet of the
    // characteristics (semi-Lagrangian, nhflow_momentum_SI_elm.cpp)
    if(elm_mode(p)==0)
    advection(p,d,pgc,S.precon);

    else
    elm_departure(p,d);

    // horizontal diffusion along the sigma layers (explicit; A 512 2 on one grid: implicit after the predictor,
    // si_predictor_end); the vertical diffusion is implicit in the column operator
    if(visc && !hdimp)
    hdiffusion(p,d,pgc);

    LOOP
    {
        if(p->wet[IJ]==1 && elm_mode(p)==1)
        {
        // one stage (a = 0), the velocity form on the depth of t^n: h^n u_d + dt F^n (UH^n + h^n (u_d - u^n) + dt F^n
        // also in the desingularised shallow cells); cell_update takes UH^{n+1} = h^{n+1} u^{n+1}
        const double h = WL0(i,j);
        UHo[PIJK] = UHs[PIJK] + h*(ELU[IJK] - d->U[IJK]) + p->dt*d->F[IJK];
        VHo[PIJK] = p->j_dir==1 ? VHs[PIJK] + h*(ELV[IJK] - d->V[IJK]) + p->dt*d->G[IJK] : 0.0;
        WHo[PIJK] = WHs[PIJK] + h*(ELW[IJK] - d->W[IJK]) + p->dt*d->H[IJK];
        }

        else if(p->wet[IJ]==1)
        {
        UHo[PIJK] = a*UH0[PIJK] + alpha*(UHs[PIJK] + p->dt*d->F[IJK]);
        VHo[PIJK] = p->j_dir==1 ? a*VH0[PIJK] + alpha*(VHs[PIJK] + p->dt*d->G[IJK]) : 0.0;
        WHo[PIJK] = a*WH0[PIJK] + alpha*(WHs[PIJK] + p->dt*d->H[IJK]);
        }

        else
        {
        UHo[PIJK] = 0.0;
        VHo[PIJK] = 0.0;
        WHo[PIJK] = 0.0;
        }
    }

    // Coriolis force (W 211) with one stage (A 510 11, A 549 1): Crank-Nicolson in the predictor, f x (UH^n + UH*)/2
    // in place of f x UH^n of F and G. With a_u, a_v the other explicit increments of the cell, c = f dt/2:
    //     UH* = UH^n + (a_u + c a_v + 2 c (VH^n - c UH^n))/(1 + c^2),  VH* = VH^n + (a_v - c a_u - 2 c (UH^n + c VH^n))/(1 + c^2)
    // (without a_u, a_v a rotation by 2 atan(c)). The forward step grew an inertial oscillation by sqrt(1 + (f dt)^2)
    // per step, also in the second pass of tl2 (both passes take the sources of t^n): f-plane, flat bed, 48 x 48,
    // f dt 0.18, the kinetic energy e-folding in about a day; the seamount at rest of Beckmann and Haidvogel grew
    // its spurious currents with e-folding 5 days (f dt 0.056). With several stages (A 510 12, 13) the Runge-Kutta
    // steps take the force as before, and so does VRANS (vr_predictor: the inertia factor of the cell).
    if(pmet!=nullptr && pmet->coriolis && rk==1 && p->j_dir==1 && !vr)
    LOOP
    if(p->wet[IJ]==1)
    {
        const double fc = pmet->Fc(i,j), c = 0.5*p->dt*fc;
        const double U0 = UHs[PIJK], V0 = VHs[PIJK];
        const double au = UHo[PIJK] - U0 - p->dt*fc*V0;
        const double av = VHo[PIJK] - V0 + p->dt*fc*U0;
        const double r = 1.0/(1.0 + c*c);
        UHo[PIJK] = U0 + (au + c*av + 2.0*c*(V0 - c*U0))*r;
        VHo[PIJK] = V0 + (av - c*au - 2.0*c*(U0 + c*V0))*r;
    }

    // VRANS: the explicit terms times the inertia factor
    if(vr)
    vr_predictor(p,d,UHs,VHs,WHs,UHo,VHo,WHo,a);
}

void nhflow_momentum_SI::advection(lexer *p, fdm_nhf *d, ghostcell *pgc, nhflow_reconstruct *precon)
{
    // conservative horizontal advection of UH, VH, WH with the layer transport T of the previous
    // step, velocities upwind of the flux (reconstructed, A 514); no gravity wave speed in the
    // dissipation: the Courant number of the flow alone limits the time step; the vertical
    // advection (omega) is implicit in the column operator

    // A 510 11: the cells the BCG slopes may use (wet fluid cells; MPI: from the neighbouring ranks, flagslice4 marks
    // only the first ghost column of a rank boundary)
    if(onestep)
    {
        for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
        for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
        {
        const int q = (ii-p->imin)*p->jmax + (jj-p->jmin);
        tA(ii,jj) = (p->flagslice4[q]>0 && p->wet[q]==1) ? 1.0 : 0.0;
        }

        exchange4(p,pgc,tA);

        bcg_begin(p,d);
    }

    if(!onestep)
    {
    precon->reconstruct_3D_x(p, pgc, d, d->U, d->Us, d->Un);
    precon->reconstruct_3D_x(p, pgc, d, d->W, d->Ws, d->Wn);
    }

    if(p->j_dir==1 && !onestep)
    {
    precon->reconstruct_3D_y(p, pgc, d, d->U, d->Ue, d->Uw);
    precon->reconstruct_3D_x(p, pgc, d, d->V, d->Vs, d->Vn);
    precon->reconstruct_3D_y(p, pgc, d, d->V, d->Ve, d->Vw);
    precon->reconstruct_3D_y(p, pgc, d, d->W, d->We, d->Ww);
    }

    // comp 0 U into F, 1 V into G, 2 W into H
    auto component = [&](int comp, double *R, double *Ls, double *Ln, double *Le, double *Lw)
    {
        // (Fz: not used by the semi-implicit step, zero from the start; Fy in 1D: never written)
        if(p->j_dir==1)
        layer_loop(p,[&](size_t q){ d->Fx[q] = 0.0; d->Fy[q] = 0.0; });

        // one cell in y: the fluxes are written in the row j = 0 only (the y ghost rows of Fx stay 0), so only that row
        // is zeroed; all rows were 1 % of a 1D run with 2 layers
        else
        {
        const int K = p->knoz;
        for(int a=0; a<p->imax; ++a)
        {
        const size_t q0 = ((size_t)a*p->jmax + (0-p->jmin))*p->kmax - p->kmin;
        std::fill(d->Fx+q0,d->Fx+q0+K,0.0);
        }
        }

        if(onestep)
        advection_bcg(p,d,pgc,comp==0 ? d->U : (comp==1 ? d->V : d->W),d->Fx,d->Fy);

        else
        {
        SLICELOOP1
        if(Hx(i,j)>0.0)
        for(k=0;k<p->knoz;++k)
        d->Fx[IJK] = Tx[PIJK]>=0.0 ? Tx[PIJK]*Ls[IJK] : Tx[PIJK]*Ln[IJK];

        if(p->j_dir==1)
        SLICELOOP2
        if(Hy(i,j)>0.0)
        for(k=0;k<p->knoz;++k)
        d->Fy[IJK] = Ty[PIJK]>=0.0 ? Ty[PIJK]*Le[IJK] : Ty[PIJK]*Lw[IJK];
        }

        // VRANS: the fluxes over the face porosity squared
        if(vr)
        vr_adv(p,d);

        exchangeF(p,pgc,d->Fx);
        exchangeF(p,pgc,d->Fy);

        // open boundary faces: first-order upwind, inflow with the ghost velocities
        for(const bc_face &f : bcf)
        {
            const bool xf = (f.cs==1 || f.cs==4);
            double *T = xf ? Tx : Ty;
            double *Fb = xf ? d->Fx : d->Fy;

            for(k=0;k<p->knoz;++k)
            {
            i=f.fi;
            j=f.fj;
            const double t = T[PIJK];
            const bool in = f.s*t>0.0;

            i=f.i;
            j=f.j;
            const double uc = comp==0 ? d->U[IJK] : (comp==1 ? d->V[IJK] : d->W[IJK]);
            const double ug = comp==0 ? f.ug[k] : (comp==1 ? f.vg[k] : f.wg[k]);

            i=f.fi;
            j=f.fj;
            Fb[IJK] = t*(in ? ug : uc);
            }
        }

        // mesh refinement: the coarse faces next to a finer patch take the fine fluxes, a patch records its box faces
        if(fhook)
        fhook(p,comp,d->Fx,d->Fy);

        // the vertical advection is implicit in the column operator (col_coef)
        if(p->geo_curv==1)
        LOOP
        WETDRY
        R[IJK] -= layer_div(p,d->Fx,d->Fy);

        if(p->geo_curv==0)
        {
        const int K = p->knoz, si = p->jmax*p->kmax, sj = p->kmax;

            SLICEBASELOOP
            WETDRY
            {
            k=0;
            const int q = IJK;
            const int *__restrict fl = p->flag4 + q;
            const double *__restrict fx = d->Fx + q, *__restrict fw = d->Fx + q - si;
            const double *__restrict fy = d->Fy + q, *__restrict fs = d->Fy + q - sj;
            double *__restrict r = R + q;
            const double dx = p->DXN[IP], dy = p->DYN[JP];

                if(p->j_dir==1)
                for(int c=0; c<K; ++c)
                r[c] -= fl[c]>0 ? (fx[c] - fw[c])/dx + (fy[c] - fs[c])/dy : 0.0;

                else
                for(int c=0; c<K; ++c)
                r[c] -= fl[c]>0 ? (fx[c] - fw[c])/dx : 0.0;
            }
        }
    };

    component(0,d->F,d->Us,d->Un,d->Ue,d->Uw);

    if(p->j_dir==1)
    component(1,d->G,d->Vs,d->Vn,d->Ve,d->Vw);

    component(2,d->H,d->Ws,d->Wn,d->We,d->Ww);

    if(dfcut)
    {
    cut_advection(p,d,d->F,d->U);
    cut_advection(p,d,d->G,d->V);
    cut_advection(p,d,d->H,d->W);
    }
}

// the limited slope of a cell from the values and centre distances on its two sides (dm, dp; infinite at a side that is
// not open: slope 0), theta 1.3
static inline double bcg_slope(double fm, double f0, double fp, double dm, double dp)
{
    const double sl = (f0 - fm)/dm, sr = (fp - f0)/dp, sc = (fp - fm)/(dm + dp);
    const double al = 1.3*fabs(sl), ar = 1.3*fabs(sr), ac = fabs(sc);
    const double m0 = al<ar ? al : ar;
    const double m = m0<ac ? m0 : ac;
    return sl*sr<=0.0 ? 0.0 : (sl>0.0 ? m : -m);
}

// The parts of the face values that are the same for U, V and W, once per pass (advection): the face Courant numbers
// (bcgCx, bcgCy: a (1 - c), a the direction of the transport) and the velocities of the transverse terms of the cells
// (bcgVx: v for the x-faces, bcgVy: u for the y-faces, bcgW: omega; times dt/2). Cells i = 0 .. knox, j = 0 .. knoy
void nhflow_momentum_SI::bcg_begin(lexer *p, fdm_nhf *d)
{
    const double dt = p->dt;
    const int K = p->knoz, nx = p->knox, ny = p->knoy;
    const bool yd = (p->j_dir==1);
    const bool cv = (p->geo_curv==1);
    const int nr = ny+1;
    const size_t n = (size_t)(nx+1)*nr*K;
    const int si = p->jmax*p->kmax, sj = p->kmax;
    const int s0 = -(p->imin*si + p->jmin*sj + p->kmin);
    const int sfi = p->jmax*p->kmaxF, sfj = p->kmaxF;
    const int sf0 = -(p->imin*sfi + p->jmin*sfj + p->kmin);

    for(std::vector<double> *v : {&bcgCx,&bcgCy,&bcgVx,&bcgVy,&bcgW})
    if(v->size()!=n)
    v->assign(n,0.0);

    auto dn = [&](int dir, int a, int b) { const double r = sflow_curv::dnorm(p,dir,a,b); return r>1.0e-12 ? r : 1.0e-12; };
    auto ok = [&](int a, int b) { return tA(a,b)>0.5; };

    // the normal velocity of a face for its Courant number: the depth-weighted mean of the cell velocities (T/H_f
    // with the extrapolated transport and the face depth of the step can be far off at a bore front)
    auto courant = [&](int dir, int a, int b, const double *T, double *C)
    {
        const int a2 = dir==1 ? a+1 : a, b2 = dir==2 ? b+1 : b;
        const double hl = ok(a,b) ? WL0(a,b) : 0.0, hr = ok(a2,b2) ? WL0(a2,b2) : 0.0;
        const double hs = hl + hr;

        // the upwind cell i or i+1 (j, j+1)
        double dx;
        const double dl = cv ? dn(dir,a,b) : (dir==1 ? p->DXN[a+marge] : p->DYN[b+marge]);
        const double dr = cv ? dl : (dir==1 ? p->DXN[a2+marge] : p->DYN[b2+marge]);
        const int ql = s0 + a*si + b*sj, qr = s0 + a2*si + b2*sj;

        double fx = dir==1 ? 1.0 : 0.0, fy = dir==2 ? 1.0 : 0.0, len;
        if(cv)
        nhflow_curv::normal(p,dir,a,b,fx,fy,len);

        const double *u = dir==1 ? d->U : d->V;

        for(int c=0; c<K; ++c)
        {
        const double ul = cv ? d->U[ql+c]*fx + d->V[ql+c]*fy : u[ql+c];
        const double ur = cv ? d->U[qr+c]*fx + d->V[qr+c]*fy : u[qr+c];
        const double uf = hs>0.0 ? (hl*ul + hr*ur)/hs : 0.0;
        dx = T[c]>=0.0 ? dl : dr;
        const double co = fabs(uf)*dt/dx;
        const double cm = co<1.0 ? co : 1.0;
        C[c] = T[c]>=0.0 ? (1.0 - cm) : -(1.0 - cm);
        }
    };

    const double *va = vaU;
    const double hdt = 0.5*dt;

    #define BCGQ(a,b) ((size_t)((a)*nr + (b))*K)

    for(int a=0; a<=nx; ++a)
    for(int b=0; b<(yd ? nr : 1); ++b)
    {
        const size_t q = BCGQ(a,b);
        const bool on = ok(a,b);

        if(a<nx && b<ny && Hx(a,b)>0.0)
        courant(1,a,b,Tx+PIX(a,b,0),&bcgCx[q]);

        if(yd && a<nx && b<ny && Hy(a,b)>0.0)
        courant(2,a,b,Ty+PIX(a,b,0),&bcgCy[q]);

        // the sigma velocity of the cell centre, the mean of its two interfaces
        {
        double *W = &bcgW[q];
        const double h = WL0(a,b);

            if(on && va!=nullptr && h>10.0*p->A544)
            {
            const double *o = d->omegaF + sf0 + a*sfi + b*sfj;
            for(int c=0; c<K; ++c)
            W[c] = -0.5*dt*(0.5*(o[c] + o[c+1]));
            }

            else
            for(int c=0; c<K; ++c)
            W[c] = 0.0;
        }

        if(yd && b<ny)
        {
        double *V = &bcgVx[q];
        const double hs = on ? Hy(a,b-1) + Hy(a,b) : 0.0;

            if(hs>p->A544)
            {
            const double *T0 = Ty+PIX(a,b-1,0), *T1 = Ty+PIX(a,b,0);
            for(int c=0; c<K; ++c)
            V[c] = hdt*((T0[c] + T1[c])/hs);
            }

            else
            for(int c=0; c<K; ++c)
            V[c] = 0.0;
        }

        if(yd && a<nx)
        {
        double *V = &bcgVy[q];
        const double hs = on ? Hx(a-1,b) + Hx(a,b) : 0.0;

            if(hs>p->A544)
            {
            const double *T0 = Tx+PIX(a-1,b,0), *T1 = Tx+PIX(a,b,0);
            for(int c=0; c<K; ++c)
            V[c] = hdt*((T0[c] + T1[c])/hs);
            }

            else
            for(int c=0; c<K; ++c)
            V[c] = 0.0;
        }
    }
    #undef BCGQ
}

void nhflow_momentum_SI::advection_bcg(lexer *p, fdm_nhf *d, ghostcell *pgc, double *f, double *Fx, double *Fy)
{
    // the column loops with the number of layers fixed at compile time for the common ones
    switch(p->knoz)
    {
    case 1: advection_bcg_k<1>(p,d,f,Fx,Fy); return;
    case 2: advection_bcg_k<2>(p,d,f,Fx,Fy); return;
    case 3: advection_bcg_k<3>(p,d,f,Fx,Fy); return;
    case 4: advection_bcg_k<4>(p,d,f,Fx,Fy); return;
    case 5: advection_bcg_k<5>(p,d,f,Fx,Fy); return;
    case 6: advection_bcg_k<6>(p,d,f,Fx,Fy); return;
    case 8: advection_bcg_k<8>(p,d,f,Fx,Fy); return;
    case 10: advection_bcg_k<10>(p,d,f,Fx,Fy); return;
    default: advection_bcg_k<0>(p,d,f,Fx,Fy); return;
    }
}

template<int NK> void nhflow_momentum_SI::advection_bcg_k(lexer *p, fdm_nhf *d, const double *f, double *Fx, double *Fy)
{
    const double dt = p->dt;
    const int K = NK>0 ? NK : p->knoz;
    const int nx = p->knox, ny = p->knoy;
    const bool yd = (p->j_dir==1);

    // curvilinear grid (G 50): U, V Cartesian, T the transport through the face per unit length (normal); the slopes
    // along the index directions per index, the extrapolation half an index step, the face Courant number with the
    // normal velocity over the distance of the two centres along the face normal (dnorm), the transverse slope over
    // the mean centre distance of the two faces along the face (as SFLOW A 210 11)
    const bool cv = (p->geo_curv==1);
    auto dn = [&](int dir, int a, int b) { const double r = sflow_curv::dnorm(p,dir,a,b); return r>1.0e-12 ? r : 1.0e-12; };
    auto ok = [&](int a, int b) { return tA(a,b)>0.5; };

    const int si = p->jmax*p->kmax, sj = p->kmax;
    const int s0 = -(p->imin*si + p->jmin*sj + p->kmin);

    // the source of the face values (the BCG scheme with its source, Bell, Colella & Glaz 1989): S = the acceleration of
    // the implicit part of the step before (finish(): gravity, the non-hydrostatic pressure, the column operator,
    // relaxation). Without it the advected velocity misses the acceleration of the step and the nonlinear terms are
    // first order in time (standing wave, hydrostatic: self-convergence order 1.3 -> 1.94; Stokes-5 propagation: the wave
    // 1.2 % slow at T/40 -> 0.6 % with the time levels of the column operator and of the constraint). dt/2 S goes into the
    // cell values before the limited slopes (the field of t^{n+1/2}, as the stage velocities of SSP-RK, A 510 12), not
    // onto the limited face value of the upwind cell: there the correction of the non-hydrostatic projection of the step
    // before (in S, and in U and W together) reached the faces wherever the limiter cut the slope, and damped short
    // steep waves; the deep-water packet TN of Tian et al. (2010), 1.0 - 2.4 Hz, lost 21 % of its energy over 7 m
    // (explicit NHFLOW 4 %, 2.7 % now)
    const double *acc = f==d->U ? accU : (f==d->V ? accV : accW);

    // the vertical-advection part of that acceleration (cell_update, col_va): left out of the source; the vertical
    // advection enters the face values as the transverse term of the vertical direction instead, at the time of the step
    // (below). In the source it came one step late: a short wave sheared over the depth (5 cells, mid-depth maximum, W in
    // phase with U) behind a 3 mm bed step grew by about 1 % per step in a current at Courant number 0.6
    // (nhflow_1d/2d_si_nh_bump_current_dt; hydrostatic too), and the 2D case diverged
    const double *va = f==d->U ? vaU : (f==d->V ? vaV : vaW);

    // The slopes once per cell (each is used by up to four faces), in slabs of constant i: rows j = -1 .. knoy+1 (one cell
    // in y: j = 0), K values per row. S: the half-step field f + dt/2 S of the slabs i-1 .. i+2; GX, GY: the limited slopes
    // along x and y, GZ: the transverse term of the vertical direction (with va, A 510 11 and tl2), -dt/2 (omega/h)
    // df/dsigma of the cell, the slope limited as the horizontal ones, none at the bed and the surface layer edges; of
    // the slabs i and i+1
    const int j0 = yd ? -1 : 0, nr = yd ? ny+3 : 1;
    const size_t ns = (size_t)nr*K;
    bcgF.resize(10*ns);

    double *S[4], *GX[2], *GY[2], *GZ[2];
    for(int q=0; q<4; ++q)
    S[q] = &bcgF[q*ns];
    for(int q=0; q<2; ++q)
    {
    GX[q] = &bcgF[(4+q)*ns];
    GY[q] = &bcgF[(6+q)*ns];
    GZ[q] = &bcgF[(8+q)*ns];
    }

    #define BCGQ(a,b) ((size_t)((a)*(ny+1) + (b))*K)
    const double inf = HUGE_VAL;
    const double hdt = 0.5*dt;

    auto load = [&](int a, double *s)
    {
        for(int b=j0; b<j0+nr; ++b)
        {
        const double *__restrict ff = f + s0 + a*si + b*sj;
        double *__restrict o = s + (size_t)(b-j0)*K;

            if(acc!=nullptr && ok(a,b))
            {
            const double *__restrict ac = acc + PIX(a,b,0);

                if(va!=nullptr)
                {
                const double *__restrict v = va + PIX(a,b,0);
                for(int c=0; c<K; ++c)
                o[c] = ff[c] + hdt*(ac[c] - v[c]);
                }

                else
                for(int c=0; c<K; ++c)
                o[c] = ff[c] + hdt*ac[c];
            }

            else
            for(int c=0; c<K; ++c)
            o[c] = ff[c];
        }
    };

    // the slopes of the cells of slab a (sm, s, sp: the slabs a-1, a, a+1); a cell that is not wet: 0
    auto slopes = [&](int a, const double *sm, const double *s, const double *sp, double *gx, double *gy, double *gz)
    {
        const double xm = cv ? 1.0 : p->DXP[a-1+marge], xp = cv ? 1.0 : p->DXP[a+marge];

        for(int b=0; b<(yd ? ny+1 : 1); ++b)
        {
            const size_t r = (size_t)(b-j0)*K;
            const double *__restrict f0 = s + r;
            double *__restrict x = gx + r, *__restrict y = gy + r, *__restrict z = gz + r;

            if(!ok(a,b))
            {
            for(int c=0; c<K; ++c)
            x[c] = y[c] = z[c] = 0.0;
            continue;
            }

            {
            const double *__restrict fm = sm + r, *__restrict fp = sp + r;
            const double dm = ok(a-1,b) ? xm : inf, dp = ok(a+1,b) ? xp : inf;
            for(int c=0; c<K; ++c)
            x[c] = bcg_slope(fm[c],f0[c],fp[c],dm,dp);
            }

            if(yd)
            {
            const double *__restrict fm = f0 - K, *__restrict fp = f0 + K;
            const double dm = ok(a,b-1) ? (cv ? 1.0 : p->DYP[b-1+marge]) : inf, dp = ok(a,b+1) ? (cv ? 1.0 : p->DYP[b+marge]) : inf;
            for(int c=0; c<K; ++c)
            y[c] = bcg_slope(fm[c],f0[c],fp[c],dm,dp);
            }

            z[0] = z[K-1] = 0.0;

            // (not in a film: bcgW is 0 there)
            const double h = WL0(a,b);

            if(va!=nullptr && h>10.0*p->A544)
            {
            const double *__restrict W = &bcgW[BCGQ(a,b)];
            const double *__restrict dz = p->DZP + marge;
            for(int c=1; c<K-1; ++c)
            z[c] = W[c]*bcg_slope(f0[c-1],f0[c],f0[c+1],dz[c-1]*h,dz[c]*h);
            }

            else
            for(int c=1; c<K-1; ++c)
            z[c] = 0.0;
        }
    };

    load(-1,S[0]);
    load(0,S[1]);
    load(1,S[2]);
    slopes(0,S[0],S[1],S[2],GX[0],GY[0],GZ[0]);

    const int iu = nx-p->ulast, jv = ny-p->vlast;

    for(int a=0; a<nx; ++a)
    {
        load(MIN(a+2,nx+1),S[3]);

        // (the last slab is a+1 = knox)
        slopes(a+1,S[1],S[2],S[3],GX[1],GY[1],GZ[1]);

        // x-faces (i+1/2)
        if(a<iu)
        for(int b=0; b<ny; ++b)
        if(p->flagslice1[(a-p->imin)*p->jmax + b-p->jmin]>0 && Hx(a,b)>0.0)
        {
            const size_t r = (size_t)(b-j0)*K;
            const double *__restrict T = Tx + PIX(a,b,0);
            const double *__restrict C = &bcgCx[BCGQ(a,b)];
            const double *__restrict V0 = &bcgVx[BCGQ(a,b)], *__restrict V1 = &bcgVx[BCGQ(a+1,b)];
            const double *__restrict f0 = S[1]+r, *__restrict f1 = S[2]+r, *__restrict x0 = GX[0]+r, *__restrict x1 = GX[1]+r;
            const double *__restrict y0 = GY[0]+r, *__restrict y1 = GY[1]+r, *__restrict z0 = GZ[0]+r, *__restrict z1 = GZ[1]+r;
            double *__restrict F = Fx + s0 + a*si + b*sj;
            const double dx0 = cv ? 1.0 : p->DXN[a+marge], dx1 = cv ? 1.0 : p->DXN[a+1+marge];

            if(!yd)
            for(int c=0; c<K; ++c)
            {
            const bool up = T[c]>=0.0;
            F[c] = T[c]*((up ? f0[c] : f1[c]) + C[c]*(up ? x0[c] : x1[c])*0.5*(up ? dx0 : dx1) + (up ? z0[c] : z1[c]));
            }

            else
            {
            const double ds0 = cv ? 0.5*(dn(2,a,b-1) + dn(2,a,b)) : 1.0, ds1 = cv ? 0.5*(dn(2,a+1,b-1) + dn(2,a+1,b)) : 1.0;

                if(!cv)
                for(int c=0; c<K; ++c)
                {
                const bool up = T[c]>=0.0;
                F[c] = T[c]*((up ? f0[c] : f1[c]) + C[c]*(up ? x0[c] : x1[c])*0.5*(up ? dx0 : dx1) + (up ? z0[c] : z1[c])
                             - (up ? V0[c] : V1[c])*(up ? y0[c] : y1[c]));
                }

                else
                for(int c=0; c<K; ++c)
                {
                const bool up = T[c]>=0.0;
                F[c] = T[c]*((up ? f0[c] : f1[c]) + C[c]*(up ? x0[c] : x1[c])*0.5 + (up ? z0[c] : z1[c])
                             - (up ? V0[c] : V1[c])*(up ? y0[c] : y1[c])/(up ? ds0 : ds1));
                }
            }
        }

        // y-faces (j+1/2)
        if(yd)
        for(int b=0; b<jv; ++b)
        if(p->flagslice2[(a-p->imin)*p->jmax + b-p->jmin]>0 && Hy(a,b)>0.0)
        {
            const size_t r = (size_t)(b-j0)*K;
            const double *__restrict T = Ty + PIX(a,b,0);
            const double *__restrict C = &bcgCy[BCGQ(a,b)];
            const double *__restrict U0 = &bcgVy[BCGQ(a,b)], *__restrict U1 = &bcgVy[BCGQ(a,b+1)];
            const double *__restrict f0 = S[1]+r, *__restrict f1 = f0+K, *__restrict y0 = GY[0]+r, *__restrict y1 = y0+K;
            const double *__restrict x0 = GX[0]+r, *__restrict x1 = x0+K, *__restrict z0 = GZ[0]+r, *__restrict z1 = z0+K;
            double *__restrict F = Fy + s0 + a*si + b*sj;
            const double dy0 = cv ? 1.0 : p->DYN[b+marge], dy1 = cv ? 1.0 : p->DYN[b+1+marge];

            if(!cv)
            for(int c=0; c<K; ++c)
            {
            const bool up = T[c]>=0.0;
            F[c] = T[c]*((up ? f0[c] : f1[c]) + C[c]*(up ? y0[c] : y1[c])*0.5*(up ? dy0 : dy1) + (up ? z0[c] : z1[c])
                         - (up ? U0[c] : U1[c])*(up ? x0[c] : x1[c]));
            }

            else
            {
            const double ds0 = 0.5*(dn(1,a-1,b) + dn(1,a,b)), ds1 = 0.5*(dn(1,a-1,b+1) + dn(1,a,b+1));
            for(int c=0; c<K; ++c)
            {
            const bool up = T[c]>=0.0;
            F[c] = T[c]*((up ? f0[c] : f1[c]) + C[c]*(up ? y0[c] : y1[c])*0.5 + (up ? z0[c] : z1[c])
                         - (up ? U0[c] : U1[c])*(up ? x0[c] : x1[c])/(up ? ds0 : ds1));
            }
            }
        }

        // the next slab
        double *s = S[0];
        S[0] = S[1]; S[1] = S[2]; S[2] = S[3]; S[3] = s;
        std::swap(GX[0],GX[1]);
        std::swap(GY[0],GY[1]);
        std::swap(GZ[0],GZ[1]);
    }
    #undef BCGQ
}

void nhflow_momentum_SI::hdiffusion(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // WL div_h( nu_h grad_h u ) per layer, u = U, V, W of the stage, nu_h = VISC + EV (EVH with the
    // HLES split A 561), the mean of the two cells at a face; compact Laplacian (curvilinear grid: the
    // orthogonal part, nhflow_curv::lapcoef); no flux through walls and to dry cells (slip walls, as
    // the domain walls of nhflow_idiff)
    double *EVh = (p->A561>0) ? d->EVH : d->EV;

    auto nu = [&](int q) { return d->VISC[q] + EVh[q]; };

    // wave breaking: with the breaking viscosity, sub-steps (hdiffusion_brk)
    if(pbrk!=nullptr)
    {
    hdiffusion_brk(p,d,pgc);
    return;
    }

    LOOP
    WETDRY
    {
    const double wl = WL0(i,j);
    double fu=0.0, fv=0.0, fw=0.0, c;
    double cE,cW,cN,cS;

        if(p->geo_curv==1)
        nhflow_curv::lapcoef(p,i,j,cE,cW,cN,cS);

        else
        {
        cE = 1.0/(p->DXP[IP]*p->DXN[IP]);
        cW = 1.0/(p->DXP[IM1]*p->DXN[IP]);
        cN = p->j_dir==1 ? 1.0/(p->DYP[JP]*p->DYN[JP]) : 0.0;
        cS = p->j_dir==1 ? 1.0/(p->DYP[JM1]*p->DYN[JP]) : 0.0;
        }

        {
        if(p->flagslice4[Ip1J]>0 && p->wet[Ip1J]==1)
        {
        c = 0.5*(nu(IJK) + nu(Ip1JK))*cE;
        fu += c*(d->U[Ip1JK] - d->U[IJK]);
        fv += c*(d->V[Ip1JK] - d->V[IJK]);
        fw += c*(d->W[Ip1JK] - d->W[IJK]);
        }

        if(p->flagslice4[Im1J]>0 && p->wet[Im1J]==1)
        {
        c = 0.5*(nu(IJK) + nu(Im1JK))*cW;
        fu += c*(d->U[Im1JK] - d->U[IJK]);
        fv += c*(d->V[Im1JK] - d->V[IJK]);
        fw += c*(d->W[Im1JK] - d->W[IJK]);
        }

        if(p->j_dir==1)
        {
            if(p->flagslice4[IJp1]>0 && p->wet[IJp1]==1)
            {
            c = 0.5*(nu(IJK) + nu(IJp1K))*cN;
            fu += c*(d->U[IJp1K] - d->U[IJK]);
            fv += c*(d->V[IJp1K] - d->V[IJK]);
            fw += c*(d->W[IJp1K] - d->W[IJK]);
            }

            if(p->flagslice4[IJm1]>0 && p->wet[IJm1]==1)
            {
            c = 0.5*(nu(IJK) + nu(IJm1K))*cS;
            fu += c*(d->U[IJm1K] - d->U[IJK]);
            fv += c*(d->V[IJm1K] - d->V[IJK]);
            fw += c*(d->W[IJm1K] - d->W[IJK]);
            }
        }

        }

    d->F[IJK] += wl*fu;
    d->G[IJK] += wl*fv*p->y_dir;
    d->H[IJK] += wl*fw;
    }
}

void nhflow_momentum_SI::hdiffusion_brk(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // the horizontal diffusion of hdiffusion with the breaking viscosity of the layers (vb_layer): explicit in n
    // sub-steps of dt/n, n from the largest diffusion number dt sum_f c_f of the grid (at most 0.45 per sub-step); the
    // breaking viscosity of a front (Kennedy: 0.1 m2/s in 0.2 m water) is 10 - 20 times the explicit limit of a
    // semi-implicit dt. The forcing of the step: WL (u^n_sub - u)/dt
    double *EVh = (p->A561>0) ? d->EVH : d->EV;
    const int N = p->imax*p->jmax*(p->kmax+2);

    // tl2 (one grid) with one stage (A 510 11): the second pass diffuses the same velocities (those of t^n, the input of stage
    // 0 is not touched by the first pass) with the same viscosity (the breaking viscosity and the eddy viscosity of
    // the step before) on the same depth and wet cells, so its forcing is that of the first pass, bit for bit
    const bool reuse = (rk==1 && si_pass>0 && hd_count==p->count);

    // the wet columns: fn(q), q the index (IJK) of the cell k = 0
    const int K = p->knoz;
    const int si = p->jmax*p->kmax, sj = p->kmax;
    auto columns = [&](auto &&fn)
    {
        SLICELOOP4
        WETDRY
        {
        k=0;
        fn((size_t)(IJK));
        }
    };

    if(reuse)
    {
        columns([&](size_t q)
        {
        const double *__restrict f = hdF.data()+q, *__restrict g = hdG.data()+q, *__restrict h = hdH.data()+q;
        double *__restrict F = d->F+q, *__restrict G = d->G+q, *__restrict H = d->H+q;
            for(int c=0; c<K; ++c)
            {
            F[c] += f[c];
            G[c] += g[c];
            H[c] += h[c];
            }
        });
    hd_count = -1;
    return;
    }

    hdU.assign(d->U,d->U+N);
    hdV.assign(d->V,d->V+N);
    hdW.assign(d->W,d->W+N);

    // The normal stress: 2 nu du/dx at an x-face for U, 2 nu dv/dy at a y-face for V, nu for the other components, as the
    // explicit step (nhflow_idiff_u, _v) and as the dissipation 2 vb (du/dx^2 + dv/dy^2) that goes into k with A 543
    // (nhflow_strain). With nu alone the breaking viscosity took half as much energy out of a breaker as in the explicit
    // step while k got the full share: Baldock M_E (T40), waves 10-15 % too high and k 50 % too large in the surf zone.
    // Curvilinear grid: nu (the faces are not normal to the components)
    const double nst = p->geo_curv==1 ? 1.0 : 2.0;

    // face coefficients per cell: east, west, north, south (0 where closed or dry)
    // (the coefficients of the wet cells only are read: set in the loop, no zero fill of the whole array)
    hdN.resize((size_t)4*N);

    // the breaking viscosity acts on the momentum h u (Kennedy et al. 2000: d/dx ( vb d(h u)/dx ), as the explicit step,
    // nhflow_idiff_u for UH): vb h du/dx (in hdN) and vb u dh/dx (hdE), with u of the deeper cell and the depth
    // difference of at most the smaller depth (swash). Without the second part the waves of Baldock M_E stayed 5 % too
    // high in the surf zone and carried 20 % too much suspended sand
    hdE.resize((size_t)4*N);
    double smax = 0.0;

    // the coefficients of side m (0 east, 1 west, 2 north, 3 south) at m N + IJK
    std::vector<double> dfn(K,0.0), vbP(K,0.0), vbN(K,0.0);
    const double ns_ = p->j_dir==1 ? 1.0 : 0.0;

    // dt times the larger diffusion number of U and V of the cells of a column
    auto difn = [&](size_t q, double *o)
    {
        const double *__restrict c0 = &hdN[q], *__restrict c1 = &hdN[N+q], *__restrict c2 = &hdN[2*(size_t)N+q], *__restrict c3 = &hdN[3*(size_t)N+q];
        const double *__restrict e0 = &hdE[q], *__restrict e1 = &hdE[N+q], *__restrict e2 = &hdE[2*(size_t)N+q], *__restrict e3 = &hdE[3*(size_t)N+q];
        for(int c=0; c<K; ++c)
        {
        const double x = c0[c] + c1[c] + fabs(e0[c]) + fabs(e1[c]);
        const double y = c2[c] + c3[c] + fabs(e2[c]) + fabs(e3[c]);
        const double a = nst*x + y, b = ns_*(x + nst*y);
        o[c] = p->dt*(a>b ? a : b);
        }
    };

    columns([&](size_t q)
    {
    double cE,cW,cN,cS;

        if(p->geo_curv==1)
        nhflow_curv::lapcoef(p,i,j,cE,cW,cN,cS);

        else
        {
        cE = 1.0/(p->DXP[IP]*p->DXN[IP]);
        cW = 1.0/(p->DXP[IM1]*p->DXN[IP]);
        cN = p->j_dir==1 ? 1.0/(p->DYP[JP]*p->DYN[JP]) : 0.0;
        cS = p->j_dir==1 ? 1.0/(p->DYP[JM1]*p->DYN[JP]) : 0.0;
        }

    // the stress h nu du/dx at a face with the smaller depth of the two cells (flux form: the faces cancel in the
    // sum over the cells, so the diffusion has no net force; h_P du/dt = sum_f h_f nu_f du/dx_f, h_f/h_P <= 1, so
    // the explicit limit is that of nu). The velocity form h_P div(nu grad u) of hdiffusion is not conservative: at a
    // breaking front u and h fall together, and the term -nu du/dx dh/dx is a net force against the waves
    const double hP = MAX(WL0(i,j),p->A544);
    const double *__restrict v0 = d->VISC+q, *__restrict ev0 = EVh+q;
    const double *__restrict vp = vbP.data();
    vb_col(p,d,i,j,vbP.data());

    // the side m towards column (a,b): nu h du/dx (hdN) and vb dh/dx (hdE), positive with the velocity of the neighbour
    // (deeper), negative with that of the cell
    auto side = [&](int m, int a, int b, int off, double ce)
    {
        double *__restrict C = &hdN[m*(size_t)N+q], *__restrict E = &hdE[m*(size_t)N+q];
        const int qn = (a-p->imin)*p->jmax + (b-p->jmin);

        if((m>1 && p->j_dir==0) || p->flagslice4[qn]<=0 || p->wet[qn]!=1)
        {
        for(int c=0; c<K; ++c)
        C[c] = E[c] = 0.0;
        return;
        }

        const double hr = MIN(1.0, MIN(WL0(i,j),WL0(a,b))/hP);
        const double dh = WL0(a,b) - WL0(i,j);
        const double hs = MIN(WL0(i,j),WL0(a,b));
        const double hd = MAX(-hs,MIN(hs,dh));
        const double *__restrict vn = d->VISC+q+off, *__restrict evn = EVh+q+off;

        if(d->vb(i,j)==0.0 && d->vb(a,b)==0.0)
        for(int c=0; c<K; ++c)
        {
        C[c] = 0.5*(v0[c] + ev0[c] + (vn[c] + evn[c]))*ce*hr;
        E[c] = 0.0;
        }

        else
        {
        vb_col(p,d,a,b,vbN.data());
        const double *__restrict w = vbN.data();
            for(int c=0; c<K; ++c)
            {
            C[c] = 0.5*(v0[c] + ev0[c] + vp[c] + (vn[c] + evn[c] + w[c]))*ce*hr;
            E[c] = 0.5*(vp[c] + w[c])*ce*hd/hP;
            }
        }
    };

    side(0,i+1,j, si,cE);
    side(1,i-1,j,-si,cW);
    side(2,i,j+1, sj,cN);
    side(3,i,j-1,-sj,cS);

    difn(q,dfn.data());
        for(int c=0; c<K; ++c)
        smax = MAX(smax,dfn[c]);
    });

    smax = pgc->globalmax(smax);
    const int nsub = MAX(1,(int)ceil(smax/0.45));

    // the stages (only the cells of the loops are written and read: no zero fill)
    hdu_.resize(N); hdv_.resize(N); hdw_.resize(N);
    double *nu_ = hdu_.data(), *nv_ = hdv_.data(), *nw_ = hdw_.data();

    // L u of a column: sum_f c_f (u_nb - u_P) + e_f (u_nb or u_P), fx, fy: the factors of the x- and y-faces (normal stress);
    // xs[m]: the field on both sides of the face m
    auto lapcol = [&](const double *const *xs, size_t q, double fx, double fy, double *out)
    {
        const int off[4] = {si,-si,sj,-sj};
        double *__restrict o = out;

        for(int c=0; c<K; ++c)
        o[c] = 0.0;

        for(int m=0; m<(p->j_dir==1 ? 4 : 2); ++m)
        {
        const double *__restrict C = &hdN[m*(size_t)N+q], *__restrict E = &hdE[m*(size_t)N+q];
        const double *__restrict x = xs[m]+q, *__restrict xn = xs[m]+q+off[m];
        const double f = m<2 ? fx : fy;

            for(int c=0; c<K; ++c)
            {
            const double r = f*(C[c]*(xn[c] - x[c]) + E[c]*(E[c]>0.0 ? xn[c] : x[c]));
            o[c] += C[c]>0.0 ? r : 0.0;
            }
        }
    };
    std::vector<double> lp(3*(size_t)K,0.0);
    double *lu = lp.data(), *lv = lu+K, *lw = lv+K;

    // L of U, V, W of a column with the faces of column-wise fields
    auto lap3 = [&](const double *const *xu, const double *const *xv, const double *const *xw, size_t q)
    {
        lapcol(xu,q,nst,1.0,lu);
        lapcol(xv,q,1.0,nst,lv);
        lapcol(xw,q,1.0,1.0,lw);
    };

    // up to hd_nfe sub-steps: forward Euler in nsub sub-steps of dt/nsub
    const int hd_nfe = 3;
    int nstage = nsub;

    if(nsub<=hd_nfe)
    {
    const double ds = p->dt/double(nsub);

        for(int m=0; m<nsub; ++m)
        {
            if(m>0)
            {
            exchangeC(p,pgc,hdU.data());
            exchangeC(p,pgc,hdV.data());
            exchangeC(p,pgc,hdW.data());
            }

            const double *xu[4], *xv[4], *xw[4];
            for(int l=0; l<4; ++l)
            {
            xu[l] = hdU.data();
            xv[l] = hdV.data();
            xw[l] = hdW.data();
            }

            columns([&](size_t q)
            {
            lap3(xu,xv,xw,q);
                for(int c=0; c<K; ++c)
                {
                nu_[q+c] = hdU[q+c] + ds*lu[c];
                nv_[q+c] = hdV[q+c] + ds*lv[c];
                nw_[q+c] = hdW[q+c] + ds*lw[c];
                }
            });

            columns([&](size_t q)
            {
                for(int c=0; c<K; ++c)
                {
                hdU[q+c] = nu_[q+c];
                hdV[q+c] = nv_[q+c];
                hdW[q+c] = nw_[q+c];
                }
            });
        }
    }

    // more: one step of dt in s stages of the Runge-Kutta-Legendre scheme (RKL1, Meyer, Balsara and Aslam 2014),
    //     Y_1 = Y_0 + mt_1 dt L Y_0,   Y_j = mu_j Y_{j-1} + nu_j Y_{j-2} + mt_j dt L Y_{j-1},
    //     mu_j = (2j-1)/j, nu_j = (1-j)/j, mt_j = mu_j 2/(s^2+s),
    // stable for dt up to (s^2+s)/2 forward-Euler steps: s with (s^2+s)/2 >= nsub, so that the stiffest mode sits
    // where the nsub sub-steps had it (0.9 of the forward-Euler limit). The stage count grows with the square root of
    // the diffusion number: a breaking front that took 149 sub-steps takes 17 stages. First order in dt as the
    // sub-steps, conservative as each stage is the flux form
    else
    {
    const int s = (int)ceil(0.5*(sqrt(1.0 + 8.0*double(nsub)) - 1.0));
    const double w1 = 2.0/double(s*s + s);
    nstage = s;

    // The stages only in a window: the columns with a cell whose diffusion number dt sum_f c_f exceeds the forward
    // Euler limit 0.45 (the breaking front), widened by s columns (a stage reaches one column further). The faces
    // from the window to the columns outside carry the flux of u^n on both sides in every stage, and the columns
    // outside take one forward Euler step of dt with u^n (their diffusion number is below the limit), so the flux
    // of such a face is the same on both sides (conservative). Before, all s stages ran over the whole grid, where
    // the breaking viscosity is zero away from the fronts: 12 % of the breaking Synolakis case with 2 layers
    slice4 wa(p), wb(p);    // zeros

    columns([&](size_t q)
    {
    difn(q,dfn.data());
        for(int c=0; c<K; ++c)
        if(dfn[c]>0.45)
        wa(i,j) = 1.0;
    });

    exchange4(p,pgc,wa);

    for(int m=0; m<s; ++m)
    {
        // with the ghost columns (from the neighbouring ranks)
        std::copy(wa.V, wa.V + size_t(p->imax)*size_t(p->jmax), wb.V);

        SLICELOOP4
        if(wb(i,j)<0.5)
        if(wb(i-1,j)>0.5 || wb(i+1,j)>0.5 || (p->j_dir==1 && (wb(i,j-1)>0.5 || wb(i,j+1)>0.5)))
        wa(i,j) = 1.0;

        exchange4(p,pgc,wa);
    }

    auto inw = [&](int a, int c) { return wa(a,c)>0.5; };

    // the index box of the window on this rank
    int ilo=p->knox, ihi=-1, jlo=p->knoy, jhi=-1;

    ILOOP
    JLOOP
    if(inw(i,j))
    {
    ilo = MIN(ilo,i); ihi = MAX(ihi,i);
    jlo = MIN(jlo,j); jhi = MAX(jhi,j);
    }

    // the columns of the window box (fluid, wet, in the window)
    auto boxloop = [&](auto &&fn)
    {
        for(i=ilo; i<=ihi; ++i)
        for(j=jlo; j<=jhi; ++j)
        if(inw(i,j) && p->wet[IJ]==1 && p->flagslice4[IJ]>0)
        {
        k=0;
        fn((size_t)(IJK));
        }
    };

    hdpu_.assign(hdU.begin(),hdU.end()); hdpv_.assign(hdV.begin(),hdV.end()); hdpw_.assign(hdW.begin(),hdW.end());
    double *pu_ = hdpu_.data(), *pv_ = hdpv_.data(), *pw_ = hdpw_.data();     // Y_{j-2}

        for(int m=1; m<=s; ++m)
        {
            if(m>1)
            {
            exchangeC(p,pgc,hdU.data());
            exchangeC(p,pgc,hdV.data());
            exchangeC(p,pgc,hdW.data());
            }

        const double mu = double(2*m-1)/double(m);
        const double nn = double(1-m)/double(m);
        const double mt = mu*w1*p->dt;

            boxloop([&](size_t q)
            {
            // faces to the columns outside with u^n on both sides
            const bool in[4] = {inw(i+1,j), inw(i-1,j), inw(i,j+1), inw(i,j-1)};
            const double *xu[4], *xv[4], *xw[4];
            for(int l=0; l<4; ++l)
            {
            xu[l] = in[l] ? hdU.data() : d->U;
            xv[l] = in[l] ? hdV.data() : d->V;
            xw[l] = in[l] ? hdW.data() : d->W;
            }

            lap3(xu,xv,xw,q);
                for(int c=0; c<K; ++c)
                {
                nu_[q+c] = mu*hdU[q+c] + nn*pu_[q+c] + mt*lu[c];
                nv_[q+c] = mu*hdV[q+c] + nn*pv_[q+c] + mt*lv[c];
                nw_[q+c] = mu*hdW[q+c] + nn*pw_[q+c] + mt*lw[c];
                }
            });

            boxloop([&](size_t q)
            {
                for(int c=0; c<K; ++c)
                {
                pu_[q+c] = hdU[q+c];
                pv_[q+c] = hdV[q+c];
                pw_[q+c] = hdW[q+c];
                hdU[q+c] = nu_[q+c];
                hdV[q+c] = nv_[q+c];
                hdW[q+c] = nw_[q+c];
                }
            });
        }

    // the columns outside: one forward Euler step of dt with u^n
    const double *xu[4] = {d->U,d->U,d->U,d->U}, *xv[4] = {d->V,d->V,d->V,d->V}, *xw[4] = {d->W,d->W,d->W,d->W};

    columns([&](size_t q)
    {
        if(inw(i,j))
        return;

    lap3(xu,xv,xw,q);
        for(int c=0; c<K; ++c)
        {
        hdU[q+c] = d->U[q+c] + p->dt*lu[c];
        hdV[q+c] = d->V[q+c] + p->dt*lv[c];
        hdW[q+c] = d->W[q+c] + p->dt*lw[c];
        }
    });
    }

    const bool keep = (rk==1 && si_pass==0 && tl2);

    if(keep)
    {
    hdF.resize(N); hdG.resize(N); hdH.resize(N);
    hd_count = p->count;
    }

    columns([&](size_t q)
    {
    const double wl = WL0(i,j), dt = p->dt, yd = p->y_dir;
    const double *__restrict a = hdU.data()+q, *__restrict b = hdV.data()+q, *__restrict e = hdW.data()+q;
    const double *__restrict u = d->U+q, *__restrict v = d->V+q, *__restrict w = d->W+q;
    double *__restrict F = d->F+q, *__restrict G = d->G+q, *__restrict H = d->H+q;

        for(int c=0; c<K; ++c)
        {
        lu[c] = wl*(a[c] - u[c])/dt;
        lv[c] = wl*(b[c] - v[c])/dt*yd;
        lw[c] = wl*(e[c] - w[c])/dt;
        F[c] += lu[c];
        G[c] += lv[c];
        H[c] += lw[c];
        }

        if(keep)
        for(int c=0; c<K; ++c)
        {
        hdF[q+c] = lu[c];
        hdG[q+c] = lv[c];
        hdH[q+c] = lw[c];
        }
    });

    if(p->mpirank==0 && nsub>1 && p->count%p->P12==0)
    cout<<"breaking: horizontal diffusion in "<<nstage<<(nsub<=hd_nfe ? " sub-steps" : " stages")<<" ("<<nsub<<" explicit sub-steps)"<<endl;
}

double nhflow_momentum_SI::dissipation(lexer *p, double q, double h, double dxp)
{
    // optional mass flux dissipation (A 538): K = A538 (|u| + c) dx/2, the Rusanov dissipation
    // of the continuity equation, switched on from Froude number 0.5 to 1; implicit (in the eta
    // system), for hydraulic jumps and transcritical flow
    if(p->A538<=0.0 || h<=p->A544)
    return 0.0;

    const double u = fabs(q)/h;
    const double c = sqrt(g*h);
    const double fr = u/c;
    const double phi = MAX(MIN((fr-0.5)/0.5,1.0),0.0);

    return p->A538*0.5*(u + c)*dxp*phi;
}

void nhflow_momentum_SI::si_predictor_end(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    clearrhs(p,d,pgc);

    // A 512 2: the implicit horizontal diffusion of the predictor
    if(hdimp)
    hdiffusion_implicit(p,d,pgc);

    // the cell predictor to the faces and to the cell update (UHD, VHD)
    LOOP
    {
    UHD[PIJK] = p->wet[IJ]==1 ? UHp[PIJK] : 0.0;
    VHD[PIJK] = (p->wet[IJ]==1 && p->j_dir==1) ? VHp[PIJK] : 0.0;
    }

    // the slide layer (W 150) with the interface drag W 155: the bottom layer of the predictor towards the velocity of the
    // slide, point-implicit as in the explicit NHFLOW (slide2D::drag_nhflow); the faces and the cells take it from UHD
    if(d->slide!=nullptr && p->W155>0.0)
    {
    d->slide->si_drag_reset(p);
    
    k=0;
    const double ds0 = p->DZN[KP];
    
        SLICELOOP4
        if(p->wet[IJ]==1 && d->WL(i,j)>p->A544)
        {
        const double wl = d->WL(i,j);
        const double c = d->slide->si_drag(p,i,j,UHD[PIJK]/wl,p->j_dir==1 ? VHD[PIJK]/wl : 0.0,ds0*wl);
        
            if(c>0.0)
            {
            UHD[PIJK] = (UHD[PIJK] + p->dt*c*d->slide->suc(i,j)*wl)/(1.0 + p->dt*c);
            
            if(p->j_dir==1)
            VHD[PIJK] = (VHD[PIJK] + p->dt*c*d->slide->svc(i,j)*wl)/(1.0 + p->dt*c);
            }
        }
    }

    pexchC(p,pgc,UHD);
    pexchC(p,pgc,VHD);

    // fixed solids (A 580 1, A 581-590): the direct forcing of the cell predictor
    df_predictor(p,d,pgc);
}

void nhflow_momentum_SI::mlflux_faces(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // the face depths of the multilayer flux (Popinet 2020), after face_depth and the open boundaries:
    //  - mass flux of the predictor (hMx, hMy): -1, the mean of the two cell transports (si_assemble); nh_begin sets the
    //    BCG face depth at t^{n+1/2} between wet deep cells. With the upwind depth of face_depth there instead, the
    //    flood on the tidal flat (nhflow_2d_si_tidal_flat_kepsilon, dt up to 130 s) came 1.5 times further off
    //  - gravity term (Hx, Hy; face and cell): the mean depth of the two cells where both are wet and deep (WL above
    //    A 545 A 544). Then g H_f (eta_R - eta_L) is a difference of g h^2/2 over a flat bed and the momentum is
    //    conserved across a bore; with the upwind face depth the bore of the Stoker dam break ran ahead and the plateau
    //    behind it sank, the more the smaller dt. Shoreline faces keep the depth of face_depth (wetting and drying)
    //  - both over a steep bed step: at most step_depth
    const double hd = p->A545*p->A544;

    // a fluid cell of the grid or of a neighbouring rank (not the ghost cell of an open or closed boundary: the faces
    // of bc_setup keep their depth)
    auto deep = [&](int a, int b)
    {
        const int q = (a-p->imin)*p->jmax + b-p->jmin;
        return p->flagslice4[q]>0 && p->wet[q]==1 && d->WL(a,b)>hd;
    };

    SLICELOOP1
    {
    hMx[IJ] = -1.0;

        if(Hx(i,j)>0.0 && deep(i,j) && deep(i+1,j))
        {
        const double hm = 0.5*(d->WL(i,j) + d->WL(i+1,j)), hs = step_depth(p,d,1,i,j);
        Hx(i,j) = MIN(hm,hs);

            // the predictor carries no more than this depth over a steep bed step
            if(hs<hm)
            hMx[IJ] = hs;
        }
    }

    if(p->j_dir==1)
    SLICELOOP2
    {
    hMy[IJ] = -1.0;

        if(Hy(i,j)>0.0 && deep(i,j) && deep(i,j+1))
        {
        const double hm = 0.5*(d->WL(i,j) + d->WL(i,j+1)), hs = step_depth(p,d,2,i,j);
        Hy(i,j) = MIN(hm,hs);

            if(hs<hm)
            hMy[IJ] = hs;
        }
    }

    exchange1(p,pgc,Hx);
    exchange2(p,pgc,Hy);
}

void nhflow_momentum_SI::si_assemble(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    const double dt = p->dt;
    double K,qh;

    // column of the face predictor (the cell predictors, which carry no gravity term of this step, to the face along
    // its normal), explicit part of the column discharge, eta-system coefficients
    // a_f = theta dt (g theta dt alpha_f H_f + K_f)/dxp; face gradient of eta^n with its non-orthogonal part
    // (curvilinear grid, explicit in both parts)
    double nx,ny;

    // the face transport of the predictor (the multilayer flux, Popinet 2020): between wet deep cells the face depth of
    // the mass flux (hm: hMx, hMy of nh_begin) times the mean of the two cell velocities, elsewhere (hm < 0) the mean of
    // the two cell transports; wl, wr the weights of the two cell transports. A dry cell (or a film below A 544) has
    // velocity zero
    auto fweights = [&](double hm, int a, int b, int a2, int b2, double &wl, double &wr)
    {
        const double eps = p->A544;
        const double hl = p->wet[(a-p->imin)*p->jmax + b-p->jmin]==1 ? WL0(a,b) : 0.0;
        const double hr = p->wet[(a2-p->imin)*p->jmax + b2-p->jmin]==1 ? WL0(a2,b2) : 0.0;
        if(hm<0.0)
        {
        wl = wr = 0.5;
        return;
        }

        wl = hl>eps ? 0.5*hm/hl : 0.0;
        wr = hr>eps ? 0.5*hm/hr : 0.0;
    };

    SLICELOOP1
    {
        if(Hx(i,j)>0.0)
        {
        fnorm(p,1,i,j,nx,ny);
        const double dn = fdn(p,1,i,j);
        cx0(i,j) = fcorr(p,d->eta,1,i,j);
        gx0(i,j) = (d->eta(i+1,j) - d->eta(i,j))/dn + cx0(i,j);

        // the non-orthogonal part of the gradient of eta^{n+1}: from eta of the estimate pass
        if(cvE && si_pass>0)
        cx0(i,j) = fcorr(p,hoE,1,i,j);

        if(ho)
        ho_gradient(p,d,1,gx0(i,j),cx0(i,j));

        // column: Q~ = A^-1 (I - dt L_v) Q^, r = A^-1 1
        col_nu(p,d,i,j,i+1,j,wnu.data());
        if(ld)
        ld_face(p,1);
        col_coef(p,d,Hx(i,j)/cutx(i,j),i,j,i+1,j,wnu.data(),wcu.data(),wcl.data(),wcd.data());

        double fl,fr;
        fweights(hMx[IJ],i,j,i+1,j,fl,fr);

        for(k=0;k<p->knoz;++k)
        wb[k] = fl*(UHD[PIJK]*nx + VHD[PIJK]*ny) + fr*(UHD[PIp1JK]*nx + VHD[PIp1JK]*ny);

        if(ho)
        ho_predictor(p,1,UHD,wb.data());

        if(thv<1.0)
        {
        for(k=0;k<p->knoz;++k)
        wx[k] = fl*(UH0[PIJK]*nx + VH0[PIJK]*ny) + fr*(UH0[PIp1JK]*nx + VH0[PIp1JK]*ny);

        if(ho)
        ho_predictor(p,1,UH0,wx.data());

        col_adv_rhs(p,wx.data(),wb.data());
        }

        // the open part of the face at a fixed solid
        if(dfcut && dfAx(i,j)<1.0)
        for(k=0;k<p->knoz;++k)
        wb[k] *= dfAx(i,j);

        // the baroclinic pressure gradient on the face (A 620; explicit, nhflow_momentum_SI_density.cpp)
        if(BFx!=nullptr)
        for(k=0;k<p->knoz;++k)
        wb[k] -= dt*Hx(i,j)*BFx[IJK];

        // fixed solids: the force of the faces in the solid (incremental direct forcing, df_faces)
        if(DFx!=nullptr)
        for(k=0;k<p->knoz;++k)
        wb[k] += dt*DFx[PIJK];

        // A 505 1: the damping of the relaxation zones (rz_targets), sigma dt on the diagonal and sigma dt Q_T on the
        // right-hand side of the column; through the second solve (r) it is in alpha_f of the eta system too
        if(rzimp)
        for(k=0;k<p->knoz;++k)
        {
        const double sf = 0.5*(rzSU[PIJK] + rzSU[PIp1JK]);
        wcd[k] += sf;
        rzFx[PIJK] = 1.0/(1.0 + sf);
        wb[k] += sf*0.5*((rzUH[PIJK] + rzUH[PIp1JK])*nx + (rzVH[PIJK] + rzVH[PIp1JK])*ny);
        }

        col_solve(p,wcu.data(),wcl.data(),wcd.data(),dt*gmx(i,j),wb.data(),wr.data());

        qh = 0.0;
        for(k=0;k<p->knoz;++k)
        {
        QAx[PIJK] = wr[k];
        qh += p->DZN[KP]*wr[k];
        wb[k] = 1.0;
        }

        if(vr)
        vr_ones(p,wb.data());

        // 6DOF: a layer blocked by a body takes the discharge of the body motion in the solve (fb_blocked)
        if(fbon)
        for(k=0;k<p->knoz;++k)
        if(fb_blocked(p,1))
        {
        const double qb = fb_qface(p,1);
        qh += p->DZN[KP]*(qb - QAx[PIJK]);
        QAx[PIJK] = qb;
        }

        col_subst(p,wcl.data(),wb.data(),wr.data());

        double mo = 0.0;
        alx(i,j) = 0.0;
        for(k=0;k<p->knoz;++k)
        {
        Rx[PIJK] = wr[k];

            if(fbon && fb_blocked(p,1))
            Rx[PIJK] = 0.0;

            else
            mo += p->DZN[KP];

        alx(i,j) += p->DZN[KP]*Rx[PIJK];
        }

        qxE(i,j) = qh - dt*g*Hx(i,j)*alx(i,j)*((1.0-theta)*gx0(i,j) + theta*cx0(i,j) + (surfp ? shx(i,j) : 0.0));

        K = dissipation(p,qxn(i,j),Hx(i,j),dn);

        // 6DOF: the dissipation on the open part of the face
        if(fbon)
        K *= mo;

        kx(i,j) = K;

        ax(i,j) = theta*dt*(g*theta*dt*alx(i,j)*Hx(i,j) + K)/dn;
        }

        else
        {
        gx0(i,j) = 0.0;
        cx0(i,j) = 0.0;
        qxE(i,j) = 0.0;
        kx(i,j) = 0.0;
        ax(i,j) = 0.0;
        }
    }

    if(p->j_dir==1)
    SLICELOOP2
    {
        if(Hy(i,j)>0.0)
        {
        fnorm(p,2,i,j,nx,ny);
        const double dn = fdn(p,2,i,j);
        cy0(i,j) = fcorr(p,d->eta,2,i,j);
        gy0(i,j) = (d->eta(i,j+1) - d->eta(i,j))/dn + cy0(i,j);

        if(cvE && si_pass>0)
        cy0(i,j) = fcorr(p,hoE,2,i,j);

        if(ho)
        ho_gradient(p,d,2,gy0(i,j),cy0(i,j));

        col_nu(p,d,i,j,i,j+1,wnu.data());
        if(ld)
        ld_face(p,2);
        col_coef(p,d,Hy(i,j)/cuty(i,j),i,j,i,j+1,wnu.data(),wcu.data(),wcl.data(),wcd.data());

        double fl,fr;
        fweights(hMy[IJ],i,j,i,j+1,fl,fr);

        for(k=0;k<p->knoz;++k)
        wb[k] = fl*(UHD[PIJK]*nx + VHD[PIJK]*ny) + fr*(UHD[PIJp1K]*nx + VHD[PIJp1K]*ny);

        if(ho)
        ho_predictor(p,2,VHD,wb.data());

        if(thv<1.0)
        {
        for(k=0;k<p->knoz;++k)
        wx[k] = fl*(UH0[PIJK]*nx + VH0[PIJK]*ny) + fr*(UH0[PIJp1K]*nx + VH0[PIJp1K]*ny);

        if(ho)
        ho_predictor(p,2,VH0,wx.data());

        col_adv_rhs(p,wx.data(),wb.data());
        }

        if(dfcut && dfAy(i,j)<1.0)
        for(k=0;k<p->knoz;++k)
        wb[k] *= dfAy(i,j);

        if(BFy!=nullptr)
        for(k=0;k<p->knoz;++k)
        wb[k] -= dt*Hy(i,j)*BFy[IJK];

        if(DFy!=nullptr)
        for(k=0;k<p->knoz;++k)
        wb[k] += dt*DFy[PIJK];

        // A 505 1: the damping of the relaxation zones
        if(rzimp)
        for(k=0;k<p->knoz;++k)
        {
        const double sf = 0.5*(rzSV[PIJK] + rzSV[PIJp1K]);
        wcd[k] += sf;
        rzFy[PIJK] = 1.0/(1.0 + sf);
        wb[k] += sf*0.5*((rzUH[PIJK] + rzUH[PIJp1K])*nx + (rzVH[PIJK] + rzVH[PIJp1K])*ny);
        }

        col_solve(p,wcu.data(),wcl.data(),wcd.data(),dt*gmy(i,j),wb.data(),wr.data());

        qh = 0.0;
        for(k=0;k<p->knoz;++k)
        {
        QAy[PIJK] = wr[k];
        qh += p->DZN[KP]*wr[k];
        wb[k] = 1.0;
        }

        if(vr)
        vr_ones(p,wb.data());

        // 6DOF: a layer blocked by a body takes the discharge of the body motion in the solve (fb_blocked)
        if(fbon)
        for(k=0;k<p->knoz;++k)
        if(fb_blocked(p,2))
        {
        const double qb = fb_qface(p,2);
        qh += p->DZN[KP]*(qb - QAy[PIJK]);
        QAy[PIJK] = qb;
        }

        col_subst(p,wcl.data(),wb.data(),wr.data());

        double mo = 0.0;
        aly(i,j) = 0.0;
        for(k=0;k<p->knoz;++k)
        {
        Ry[PIJK] = wr[k];

            if(fbon && fb_blocked(p,2))
            Ry[PIJK] = 0.0;

            else
            mo += p->DZN[KP];

        aly(i,j) += p->DZN[KP]*Ry[PIJK];
        }

        qyE(i,j) = qh - dt*g*Hy(i,j)*aly(i,j)*((1.0-theta)*gy0(i,j) + theta*cy0(i,j) + (surfp ? shy(i,j) : 0.0));

        K = dissipation(p,qyn(i,j),Hy(i,j),dn);

        // 6DOF: the dissipation on the open part of the face
        if(fbon)
        K *= mo;

        ky(i,j) = K;

        ay(i,j) = theta*dt*(g*theta*dt*aly(i,j)*Hy(i,j) + K)/dn;
        }

        else
        {
        gy0(i,j) = 0.0;
        cy0(i,j) = 0.0;
        qyE(i,j) = 0.0;
        ky(i,j) = 0.0;
        ay(i,j) = 0.0;
        }
    }

    exchange1(p,pgc,gx0);
    exchange1(p,pgc,qxE);
    exchange1(p,pgc,ax);
    exchange1(p,pgc,kx);
    exchange1(p,pgc,cx0);
    exchange2(p,pgc,cy0);
    exchange2(p,pgc,gy0);
    exchange2(p,pgc,qyE);
    exchange2(p,pgc,ay);
    exchange2(p,pgc,ky);

    // open boundary faces
    SLICELOOP4
    bdiag(i,j) = 0.0;

    for(const bc_face &f : bcf)
    {
    i=f.i;
    j=f.j;

        const bool xf = (f.cs==1 || f.cs==4);

        slice &Hf  = xf ? (slice&)Hx  : (slice&)Hy;
        slice &alf = xf ? (slice&)alx : (slice&)aly;
        slice &gmf = xf ? (slice&)gmx : (slice&)gmy;
        slice &af  = xf ? (slice&)ax  : (slice&)ay;
        slice &qEf = xf ? (slice&)qxE : (slice&)qyE;
        slice &gf  = xf ? (slice&)gx0 : (slice&)gy0;
        double *QA = xf ? QAx : QAy;
        double *R  = xf ? Rx : Ry;

        if(f.type==bc_level && Hf(f.fi,f.fj)>0.0)
        {
        // column of the boundary face with the interior predictor and viscosity
        col_nu(p,d,i,j,i,j,wnu.data());
        if(ld)
        ld_cell(p,xf ? 0 : 1);
        col_coef(p,d,Hf(f.fi,f.fj),i,j,i,j,wnu.data(),wcu.data(),wcl.data(),wcd.data());

        for(k=0;k<p->knoz;++k)
        wb[k] = UHD[PIJK]*f.nx + VHD[PIJK]*f.ny;

        if(thv<1.0)
        {
        for(k=0;k<p->knoz;++k)
        wx[k] = UH0[PIJK]*f.nx + VH0[PIJK]*f.ny;
        col_adv_rhs(p,wx.data(),wb.data());
        }

        col_solve(p,wcu.data(),wcl.data(),wcd.data(),dt*gmf(f.fi,f.fj),wb.data(),wr.data());

        const int fi=f.fi, fj=f.fj;
        auto fidx = [&](int kk) { return (fi-p->imin)*p->jmax*p->kmax + (fj-p->jmin)*p->kmax + kk-p->kmin; };

        qh = 0.0;
        for(k=0;k<p->knoz;++k)
        {
        QA[PIX(fi,fj,k)] = wr[k];
        qh += p->DZN[KP]*wr[k];
        wb[k] = 1.0;
        }

        if(vr)
        vr_ones(p,wb.data());

        col_subst(p,wcl.data(),wb.data(),wr.data());

        alf(f.fi,f.fj) = 0.0;
        for(k=0;k<p->knoz;++k)
        {
        R[PIX(fi,fj,k)] = wr[k];
        alf(f.fi,f.fj) += p->DZN[KP]*wr[k];
        }

        qEf(f.fi,f.fj) = qh - dt*g*Hf(f.fi,f.fj)*alf(f.fi,f.fj)*(1.0-theta)*gf(f.fi,f.fj);
        af(f.fi,f.fj) = theta*dt*g*theta*dt*alf(f.fi,f.fj)*Hf(f.fi,f.fj)/f.dxp;
        }

        if(f.type==bc_flux)
        qEf(f.fi,f.fj) = f.s*f.qin;

        // radiating: q_in = A - B eta^{n+1}; A in the right-hand side, B on the diagonal
        if(f.type==bc_riemann || f.type==bc_flather)
        {
        qEf(f.fi,f.fj) = f.s*f.A;
        bdiag(i,j) += theta*dt*f.B/f.dxn;
        }
    }

    si_old_closed(p,pgc);

}

// a face closed in this step (dry, H_f = 0) carries no old discharge either: the explicit part
// (1-theta) q^n would drain a cell without coupling in the eta system below zero (si_assemble; with
// A 620 also before the predictor of the tracers)
void nhflow_momentum_SI::si_old_closed(lexer *p, ghostcell *pgc)
{
    SLICELOOP1
    if(Hx(i,j)<=0.0)
    {
    qxn(i,j) = 0.0;

    for(k=0;k<p->knoz;++k)
    Qxn[PIJK] = 0.0;
    }

    if(p->j_dir==1)
    SLICELOOP2
    if(Hy(i,j)<=0.0)
    {
    qyn(i,j) = 0.0;

    for(k=0;k<p->knoz;++k)
    Qyn[PIJK] = 0.0;
    }

    exchange1(p,pgc,qxn);
    exchange2(p,pgc,qyn);
    pexchF(p,pgc,Qxn);
    pexchF(p,pgc,Qyn);

    for(const bc_face &f : bcf)
    if(f.type==bc_level && (f.cs==1 || f.cs==4 ? Hx(f.fi,f.fj) : Hy(f.fi,f.fj))<=0.0)
    {
        const bool xf = (f.cs==1 || f.cs==4);
        double *Qn = xf ? Qxn : Qyn;

        if(xf)
        qxn(f.fi,f.fj) = 0.0;

        else
        qyn(f.fi,f.fj) = 0.0;

        i=f.fi;
        j=f.fj;
        for(k=0;k<p->knoz;++k)
        Qn[PIJK] = 0.0;
    }
}

// A 620: the density from the predictor of the tracers and its pressure gradient, for the face predictor
// (si_assemble) and the cells (cell_update)
void nhflow_momentum_SI::si_density(lexer *p, fdm_nhf *d)
{
    density(p,d);
    baroclinic(p,d);
}

void nhflow_momentum_SI::si_rhs(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    const double dt = p->dt;

    // right-hand side of the water depth: WL^n - dt div( theta q^E + (1-theta) q^n )
    SLICELOOP4
    rhsW(i,j) = WL0(i,j) - dt*(theta*div(p,qxE,qyE) + (1.0-theta)*div(p,qxn,qyn));

    // + dt K: the Stokes mass source of the SEASTATE vortex force (A 751 2), K = -div(M) of the wet cells, held
    // over the step (also in eta_update)
    mass_source = (d->wave!=nullptr && p->A751==2);

    if(mass_source)
    {
        SLICELOOP4
        wsrc(i,j) = 0.0;

    d->wave->mass_source(p,d,wsrc);

        SLICELOOP4
        rhsW(i,j) += dt*wsrc(i,j);
    }

    // A 505 1: the damping of the water level in the relaxation zones, sigma dt (eta_T - eta^{n+1})
    if(rzimp)
    {
        SLICELOOP4
        {
        bdiag(i,j) += rzSL[IJ];
        rhsW(i,j) += rzSL[IJ]*rzEL[IJ];
        }
    }

    // VRANS: the storage n_s
    if(vr)
    vr_rhs(p,d);

    // cut columns: the storage of the open part
    if(!vr)
    psi->stor = dfcut ? &dfCs : nullptr;

    if(dfcut)
    SLICELOOP4
    {
    dfCs(i,j) = cutb(i,j);
    rhsW(i,j) += (dfCs(i,j) - 1.0)*WL0(i,j);
    }

    // initial guess eta^n; the second pass of the hydrostatic step: eta of the estimate (eta_warm)
    if(si_pass==0 || nh || !eta_warm)
    SLICELOOP4
    etaI(i,j) = eta0(i,j);
}

// the layer discharges of a face: Q = QA - G R - K (+ F NQ), returns the column discharge
double nhflow_momentum_SI::face_column(lexer *p, double *Q, const double *QA, const double *R, const double *NQ, const double *F, double G, double KG)
{
    const int K = p->knoz;
    double *__restrict o = Q;
    const double *__restrict a = QA, *__restrict r = R, *__restrict n = NQ, *__restrict f = F;
    const double *__restrict dz = p->DZN+marge;

    if(NQ==nullptr)
    for(int c=0; c<K; ++c)
    o[c] = a[c] - G*r[c] - KG;

    else if(F==nullptr)
    for(int c=0; c<K; ++c)
    o[c] = a[c] - G*r[c] - KG + n[c];

    else
    for(int c=0; c<K; ++c)
    o[c] = a[c] - G*r[c] - KG + f[c]*n[c];

    double s=0.0;
    for(int c=0; c<K; ++c)
    s += dz[c]*o[c];
    return s;
}

void nhflow_momentum_SI::face_update(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // Q_k^{n+1} = r_k ( Q^_k - dt g H_f (theta G^{n+1} + (1-theta) G^n) ) - K_f G^{n+1}
    const double dt = p->dt;
    double G1,G;

    SLICELOOP1
    {
    qx(i,j) = 0.0;

        if(Hx(i,j)>0.0)
        {
        G1 = (etaI(i+1,j) - etaI(i,j))/fdn(p,1,i,j) + cx0(i,j);
        G = dt*g*Hx(i,j)*(theta*G1 + (1.0-theta)*gx0(i,j) + (surfp ? shx(i,j) : 0.0));

            if(!fbon)
            {
            k=0;
            qx(i,j) = face_column(p,Qx+PIJK,QAx+PIJK,Rx+PIJK,nh ? NQx+PIJK : nullptr,nh && rzimp ? &rzFx[PIJK] : nullptr,G,kx(i,j)*G1);
            }

            else
            for(k=0;k<p->knoz;++k)
            {
            Qx[PIJK] = QAx[PIJK] - G*Rx[PIJK] - kx(i,j)*G1;

            // the non-hydrostatic pressure of the face (A 520 > 0, nh_faces)
            if(nh)
            Qx[PIJK] += rzimp ? rzFx[PIJK]*NQx[PIJK] : NQx[PIJK];

            // 6DOF: a layer blocked by a body, the discharge of the body motion (si_assemble)
            if(fbon && fb_blocked(p,1))
            Qx[PIJK] = QAx[PIJK];

            qx(i,j) += p->DZN[KP]*Qx[PIJK];
            }
        }

        else
        for(k=0;k<p->knoz;++k)
        Qx[PIJK] = 0.0;
    }

    if(p->j_dir==1)
    SLICELOOP2
    {
    qy(i,j) = 0.0;

        if(Hy(i,j)>0.0)
        {
        G1 = (etaI(i,j+1) - etaI(i,j))/fdn(p,2,i,j) + cy0(i,j);
        G = dt*g*Hy(i,j)*(theta*G1 + (1.0-theta)*gy0(i,j) + (surfp ? shy(i,j) : 0.0));

            if(!fbon)
            {
            k=0;
            qy(i,j) = face_column(p,Qy+PIJK,QAy+PIJK,Ry+PIJK,nh ? NQy+PIJK : nullptr,nh && rzimp ? &rzFy[PIJK] : nullptr,G,ky(i,j)*G1);
            }

            else
            for(k=0;k<p->knoz;++k)
            {
            Qy[PIJK] = QAy[PIJK] - G*Ry[PIJK] - ky(i,j)*G1;

            if(nh)
            Qy[PIJK] += rzimp ? rzFy[PIJK]*NQy[PIJK] : NQy[PIJK];

            // 6DOF: a layer blocked by a body, the discharge of the body motion (si_assemble)
            if(fbon && fb_blocked(p,2))
            Qy[PIJK] = QAy[PIJK];

            qy(i,j) += p->DZN[KP]*Qy[PIJK];
            }
        }

        else
        for(k=0;k<p->knoz;++k)
        Qy[PIJK] = 0.0;
    }

    // open boundary faces
    for(const bc_face &f : bcf)
    {
        const bool xf = (f.cs==1 || f.cs==4);

        slice &Hf  = xf ? (slice&)Hx  : (slice&)Hy;
        slice &gf  = xf ? (slice&)gx0 : (slice&)gy0;
        slice &qf  = xf ? (slice&)qx  : (slice&)qy;
        double *Qf = xf ? Qx : Qy;
        double *QA = xf ? QAx : QAy;
        double *R  = xf ? Rx : Ry;

        double *lay = wb.data();
        const int K = p->knoz;

        if(f.type==bc_level)
        {
            if(Hf(f.fi,f.fj)>0.0)
            {
            G1 = f.s*(etaI(f.i,f.j) - etaI(f.gi,f.gj))/f.dxp;
            G = dt*g*Hf(f.fi,f.fj)*(theta*G1 + (1.0-theta)*gf(f.fi,f.fj));

            i=f.fi;
            j=f.fj;
            for(k=0;k<K;++k)
            lay[k] = QA[PIJK] - G*R[PIJK];
            }

            else
            for(k=0;k<K;++k)
            lay[k] = 0.0;
        }

        if(f.type==bc_flux)
        for(k=0;k<K;++k)
        lay[k] = f.s*f.Qg[k];

        if(f.type==bc_riemann || f.type==bc_flather)
        {
        const double q = f.s*(f.A - f.B*etaI(f.i,f.j));
        // inflow or outflow: from this q; in the coupled non-hydrostatic solve (nh_fixed) from that of eta^n, so that
        // the system is linear in eta and the direct assembly (nh_dfaces) is its exact matrix
        const bool in = nh_fixed ? f.A - f.B*eta0(f.i,f.j)>0.0 : f.s*q>0.0;

        for(k=0;k<K;++k)
        lay[k] = q*(in ? f.Qg[k] : f.wo[k]);
        }

    i=f.fi;
    j=f.fj;
    qf(i,j) = 0.0;

        for(k=0;k<K;++k)
        {
        Qf[PIJK] = lay[k];
        qf(i,j) += p->DZN[KP]*lay[k];
        }
    }

    // 6DOF: the faces of the moving wall (a body over the whole water depth)
    if(fbon)
    fb_walls_faces(p);

    exchange1(p,pgc,qx);
    exchange2(p,pgc,qy);
    pexchF(p,pgc,Qx);
    pexchF(p,pgc,Qy);

    // layer transport of the step
    {
    const double th = theta;
    double *__restrict tx = Tx, *__restrict ty = Ty;
    const double *__restrict x1 = Qx, *__restrict x0 = Qxn, *__restrict y1 = Qy, *__restrict y0 = Qyn;
    player_loop(p,lsi,lsj,lso,lrng,[&](size_t q)
    {
    tx[q] = th*x1[q] + (1.0-th)*x0[q];
    ty[q] = th*y1[q] + (1.0-th)*y0[q];
    });
    }
}

double nhflow_momentum_SI::layer_div_p(lexer *p, double *fx, double *fy)
{
    // layer_div of private arrays (Tx/Ty, Qx/Qy)
    if(p->geo_curv==1)
    return nhflow_curv::divh(p,PEXT(fx),PEXT(fy),i,j,k);

    double s = (fx[PIJK] - fx[PIm1JK])/p->DXN[IP];

    if(p->j_dir==1)
    s += (fy[PIJK] - fy[PIJm1K])/p->DYN[JP];

    return s;
}

double nhflow_momentum_SI::col_div(lexer *p, double *fx, double *fy)
{
    // sum_k dsig_k layer_div_p of the column (i,j)
    const int K = p->knoz;
    double s=0.0;

    if(p->geo_curv==1)
    {
    for(k=0;k<K;++k)
    s += p->DZN[KP]*layer_div_p(p,fx,fy);
    return s;
    }

    k=0;
    const double *__restrict a = fx+PIJK, *__restrict b = a-lsi, *__restrict dz = p->DZN+marge;
    const double dx = p->DXN[IP];

    if(p->j_dir==1)
    {
    const double *__restrict c = fy+PIJK, *__restrict e = c-lsj;
    const double dy = p->DYN[JP];
    for(int q=0;q<K;++q)
    s += dz[q]*((a[q] - b[q])/dx + (c[q] - e[q])/dy);
    }

    else
    for(int q=0;q<K;++q)
    s += dz[q]*((a[q] - b[q])/dx);

    return s;
}

double nhflow_momentum_SI::layer_div(lexer *p, double *fx, double *fy)
{
    if(p->geo_curv==1)
    return nhflow_curv::divh(p,fx,fy,i,j,k);

    double s = (fx[IJK] - fx[Im1JK])/p->DXN[IP];

    if(p->j_dir==1)
    s += (fy[IJK] - fy[IJm1K])/p->DYN[JP];

    return s;
}

void nhflow_momentum_SI::eta_update(lexer *p, fdm_nhf *d, ghostcell *pgc, nhflow_fsf *pfsf)
{
    starttime=pgc->timer();

    // WL from the divergence of the layer transport: the volume is conserved exactly, independent
    // of the tolerance of the eta solve, and omega (layer continuity with the same transport)
    // vanishes at the surface; with the wetting and drying iteration WL >= 0 up to round-off
    if(rzimp)
    vrelax = 0.0;

    SLICELOOP4
    {
    double s=0.0;

    s = col_div(p,Tx,Ty);

    double w = WL0(i,j) - p->dt*s;

    if(mass_source)
    w += p->dt*wsrc(i,j);

    // A 505 1: the damping of the water level in the relaxation zones, as in the eta rows of the solve
    if(rzimp)
    {
    const double dv = rzSL[IJ]*(rzEL[IJ] - etaI(i,j));
    w += dv;
    rzDV[IJ] = dv;
    vrelax += dv*carea(p,i,j);
    }

    // VRANS: the storage n_s
    if(vr)
    w = WL0(i,j) + (w - WL0(i,j))/d->PORS(i,j);

    if(dfcut)
    w = WL0(i,j) + (w - WL0(i,j))/cutb(i,j);

    d->WL(i,j) = MAX(w, 0.0);
    d->eta(i,j) = d->WL(i,j) - d->depth(i,j);
    d->detadt(i,j) = (d->WL(i,j) - WL0(i,j))/p->dt;
    }

    // discharge over the open boundaries (theta weighted, inward positive)
    Qin = Qout = 0.0;

    for(const bc_face &f : bcf)
    {
        const bool xf = (f.cs==1 || f.cs==4);
        double *T = xf ? Tx : Ty;
        double q=0.0;

        i=f.fi;
        j=f.fj;
        for(k=0;k<p->knoz;++k)
        q += p->DZN[KP]*T[PIJK];

        q *= f.s*f.ds;

        if(q>0.0)
        Qin += q;

        else
        Qout += q;
    }

    Qin = pgc->globalsum(Qin);
    Qout = pgc->globalsum(Qout);

    if(rzimp)
    vrelax = pgc->globalsum(vrelax);

    // ghost cells; the interior values are kept
    SLICELOOP4
    {
    tE(i,j) = d->eta(i,j);
    tS(i,j) = d->WL(i,j);
    }

    pgc->gcsl_start4(p,d->eta,gcval_eta);
    pgc->gcsl_start4(p,d->WL,gcval_eta);
    pgc->gcsl_start4(p,d->detadt,1);

    SLICELOOP4
    {
    d->eta(i,j) = tE(i,j);
    d->WL(i,j) = tS(i,j);
    }

    level_ghosts(p,d,pgc);

    // wetting & drying flags (A 540) on a copy of the water depth: the explicit wetdry lifts dry
    // cells to the film A 544; the semi-implicit step keeps its volume
    for(i=p->imin; i<p->imin+p->imax; ++i)
    for(j=p->jmin; j<p->jmin+p->jmax; ++j)
    {
    WLb(i,j) = d->WL(i,j);
    tE(i,j) = d->eta(i,j);
    }

    pfsf->wetdry(p,d,pgc,d->UH,d->VH,d->WH,WLb);

    // a dry cell that took water through a flooding face of the step (water depth above the film A 544)
    // is wet: the explicit rule (A 540 1: wet when a wet neighbour stands higher) keeps such a cell dry
    // once its level stands above the neighbour's, and the flooding face of the next steps fills it
    // further (a one-way valve at the shoreline under onshore forcing, e.g. wave setup)
    {
    int nw = 0;

    SLICELOOP4
    if(p->wet[IJ]==0 && p->flagslice4[IJ]>0 && d->WL(i,j)>2.0*p->A544
       && (p->wetfix==nullptr || p->wetfix[IJ]<0))
    {
    p->wet[IJ] = 1;
    ++nw;
    }

    if(pgc->globalisum(nw)>0)
    pgc->gcsl_start4Vint(p,p->wet,50);
    }

    for(i=p->imin; i<p->imin+p->imax; ++i)
    for(j=p->jmin; j<p->jmin+p->jmax; ++j)
    d->eta(i,j) = tE(i,j);

    p->fsftime+=pgc->timer()-starttime;
}

void nhflow_momentum_SI::level_ghosts(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // ghost values of the water level and radiating open boundaries (the boundary state of the step)
    for(const bc_face &f : bcf)
    if(f.type!=bc_flux)
    {
        const int di = f.gi-f.i, dj = f.gj-f.j;

        for(int q=1;q<=3;++q)
        {
        d->eta(f.i+q*di,f.j+q*dj) = etaB(f.gi,f.gj);
        d->WL(f.i+q*di,f.j+q*dj) = WLb(f.gi,f.gj);
        }
    }
}

void nhflow_momentum_SI::wall_sides(lexer *p)
{
    // the sides of the cells with an open boundary face (bc_face cs: 1 x-, 4 x+, 3 y-, 2 y+) as bits 1 x-, 2 x+, 4 y-, 8 y+
    wSide.assign((size_t)p->imax*p->jmax,0);

    for(const bc_face &f : bcf)
    {
    const unsigned char bit = f.cs==1 ? 1 : (f.cs==4 ? 2 : (f.cs==3 ? 4 : 8));
    wSide[(f.i-p->imin)*p->jmax + (f.j-p->jmin)] |= bit;
    }
}

double nhflow_momentum_SI::wall(lexer *p, int ii, int jj, int side)
{
    // 1.0 if side (1 x-, 2 x+, 3 y-, 4 y+) of cell (ii,jj) faces a solid (a column inside a direct forcing solid over
    // the whole depth too, df_columns) or the outside of the domain and no open boundary face (wall_sides of the
    // step); a dry neighbour is no wall
    const int ai = side==1 ? ii-1 : (side==2 ? ii+1 : ii);
    const int aj = side==3 ? jj-1 : (side==4 ? jj+1 : jj);
    const unsigned char bit = side==1 ? 1 : (side==2 ? 2 : (side==3 ? 4 : 8));

    if(p->flagslice4[(ai-p->imin)*p->jmax + (aj-p->jmin)]>0 && !df_col(p,ai,aj))
    return 0.0;

    return (wSide[(ii-p->imin)*p->jmax + (jj-p->jmin)] & bit) ? 0.0 : 1.0;
}

void nhflow_momentum_SI::cell_update(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // cell momentum: the gravity term of the cell is the mean of that of its open faces, H_f times the
    // face gradient (theta weighted), the same in every layer; with H_f instead of the depth of the
    // cell, a thin face gives the cell no more momentum than its own discharge gets. A face towards a
    // cell that is dry at the end of the step (eta^{n+1} + d <= A 544: the eta of the Newton iteration
    // is not a water level there, it may lie far below the bed) does not count: its gradient carries
    // the drainage of the last film of that cell, not a pressure gradient of the wet cell
    const double dt = p->dt;
    double we,ww,wsum,gu,gv;

    auto wn = [&](int a, int b) { return etaI(a,b) + d->depth(a,b) > p->A544; };

    // a wall side counts in the mean of the face terms (SFLOW A 210 11, v13): with the full gradient of its one
    // open face a wall cell had twice the acceleration consistent with its faces, and a grid-scale wave whose size
    // depends on dt went out from the walls. The term of the wall face is the one that keeps the normal velocity there
    // at zero: g H d_n eta = the sources normal to the wall (wind, Coriolis, atmospheric pressure, the density gradient;
    // zero in free waves, the mirrored level). With zero also under wind the wall cells of a closed basin got half the
    // gradient that balances the stress and drove a flow into the walls (nhflow_2d_si_wind_setup_a547: the depth-mean
    // velocity of the wall cells 4 times that of the interior). Only with an open face in the direction: a column
    // between two walls (nhflow_2d_si_kato_phillips_*, the horizontally uniform flow of one column) has no gradient
    const bool wz = tl2;

    // the face terms of the mean with the explicit fourth-order part of the gradient of eta^{n+1} (cx0, cy0 of
    // ho_gradient), as the face discharges have it and as gx0, gy0 have it for eta^n. It matters in the cells that keep
    // the second-order mean next to a fourth-order face (the second cell from a wall): without it the cell term was
    // not the mean of the terms of its faces there, and a turned grid, which has it, differed from the Cartesian one
    // (wind set-up: 9 % in the velocity of the wall cells; sloshing 3e-6)
    const bool hoX = ho;

    // the column mean of the sources of the predictor (per unit area, over the step), x and y
    auto wfor = [&](const double *F, const double *B) -> double
    {
        double s=0.0;
        for(k=0;k<p->knoz;++k)
        s += p->DZN[KP]*dt*(F[PIJK] - (B!=nullptr ? WL0(i,j)*B[IJK] : 0.0));
        return s;
    };

    if(wz || nh)
    wall_sides(p);

    // fourth order: the phi face terms two faces away, also those of the neighbouring ranks (nh_cell_faces)
    if(nh && ho)
    {
    pexchC(p,pgc,NQx);
    pexchC(p,pgc,NQy);
    }

    SLICELOOP4
    {
        if(p->wet[IJ]==1)
        {
        we = (Hx(i,j)>0.0 && wn(i+1,j)) ? 1.0 : 0.0;
        ww = (Hx(i-1,j)>0.0 && wn(i-1,j)) ? 1.0 : 0.0;
        const double wx1 = (wz && we+ww>0.0) ? wall(p,i,j,1) + wall(p,i,j,2) : 0.0;
        wsum = MAX(we + ww + wx1,1.0);

        gu = (dt*g*(ww*Hx(i-1,j)/cutx(i-1,j)*(theta*((etaI(i,j) - etaI(i-1,j))/p->DXP[IM1] + (hoX ? cx0(i-1,j) : 0.0)) + (1.0-theta)*gx0(i-1,j)
                            + (surfp ? shx(i-1,j) : 0.0))
                  + we*Hx(i,j)/cutx(i,j)*(theta*((etaI(i+1,j) - etaI(i,j))/p->DXP[IP] + (hoX ? cx0(i,j) : 0.0)) + (1.0-theta)*gx0(i,j)
                                + (surfp ? shx(i,j) : 0.0)))
              + (wx1>0.0 ? wx1*wfor(FSx,Bx) : 0.0))/wsum;
        gv = 0.0;

            if(p->j_dir==1)
            {
            we = (Hy(i,j)>0.0 && wn(i,j+1)) ? 1.0 : 0.0;
            ww = (Hy(i,j-1)>0.0 && wn(i,j-1)) ? 1.0 : 0.0;
            const double wy1 = (wz && we+ww>0.0) ? wall(p,i,j,3) + wall(p,i,j,4) : 0.0;
            wsum = MAX(we + ww + wy1,1.0);

            gv = (dt*g*(ww*Hy(i,j-1)/cuty(i,j-1)*(theta*((etaI(i,j) - etaI(i,j-1))/p->DYP[JM1] + (hoX ? cy0(i,j-1) : 0.0)) + (1.0-theta)*gy0(i,j-1)
                                + (surfp ? shy(i,j-1) : 0.0))
                      + we*Hy(i,j)/cuty(i,j)*(theta*((etaI(i,j+1) - etaI(i,j))/p->DYP[JP] + (hoX ? cy0(i,j) : 0.0)) + (1.0-theta)*gy0(i,j)
                                    + (surfp ? shy(i,j) : 0.0)))
                  + (wy1>0.0 ? wy1*wfor(FSy,By) : 0.0))/wsum;
            }

            // curvilinear grid: per index direction the mean normal and the mean of H_f times the normal
            // gradient of the open faces, the cell vector from the two (on Cartesian nodes the mean above);
            // with open faces in one direction only its component along that normal (no tangential
            // part: two nearly parallel faces of a skewed cell do not fix it)
            if(p->geo_curv==1)
            {
            double nx, ny;
            double ax_=0.0, ay_=0.0, ag=0.0, bx_=0.0, by_=0.0, bg=0.0;
            int na=0, nb=0;

            auto face = [&](int dir, int fi, int fj, double H, double G0, double G1)
            {
                // the other cell of the face
                const int oi = dir==1 ? (fi==i ? i+1 : i-1) : i;
                const int oj = dir==2 ? (fj==j ? j+1 : j-1) : j;

                if(H<=0.0 || !wn(oi,oj))
                return;

                fnorm(p,dir,fi,fj,nx,ny);
                const double G = H*(theta*G1 + (1.0-theta)*G0);

                if(dir==1)
                {
                ax_ += nx; ay_ += ny; ag += G; ++na;
                }

                else
                {
                bx_ += nx; by_ += ny; bg += G; ++nb;
                }
            };

            face(1,i,j,Hx(i,j),gx0(i,j),(etaI(i+1,j) - etaI(i,j))/fdn(p,1,i,j) + cx0(i,j));
            face(1,i-1,j,Hx(i-1,j),gx0(i-1,j),(etaI(i,j) - etaI(i-1,j))/fdn(p,1,i-1,j) + cx0(i-1,j));
            face(2,i,j,Hy(i,j),gy0(i,j),(etaI(i,j+1) - etaI(i,j))/fdn(p,2,i,j) + cy0(i,j));
            face(2,i,j-1,Hy(i,j-1),gy0(i,j-1),(etaI(i,j) - etaI(i,j-1))/fdn(p,2,i,j-1) + cy0(i,j-1));

            double gx=0.0, gy=0.0;

            // unit mean normals, mean gradients
            auto unit = [&](double &x, double &y, double &gg, int n)
            {
                const double l = sqrt(x*x + y*y);
                x = l>0.0 ? x/l : 0.0;
                y = l>0.0 ? y/l : 0.0;
                gg = n>0 ? gg/double(n) : 0.0;
            };

            // second-order time levels: the wall sides of the cell in the mean, as in the Cartesian branch
            int wa=0, wb_=0;

            if(wz)
            curv_wall_sides(p,ax_,ay_,bx_,by_,na,nb,wa,wb_,ag,bg);

            unit(ax_,ay_,ag,na+wa);
            unit(bx_,by_,bg,nb+wb_);

            const double det = ax_*by_ - ay_*bx_;

            if(na>0 && nb>0 && fabs(det)>1.0e-3)
            {
            gx = (ag*by_ - ay_*bg)/det;
            gy = (ax_*bg - ag*bx_)/det;
            }

            else
            if(na>0)
            {
            gx = ag*ax_;
            gy = ag*ay_;
            }

            else
            if(nb>0)
            {
            gx = bg*bx_;
            gy = bg*by_;
            }

            gu = dt*g*gx;
            gv = dt*g*gy;

            }

        // fourth order: the face terms with their explicit part, (-1, 9, 9, -1)/16 of four faces
        if(ho)
        ho_cell_gravity(p,d,gu,gv);

        // a cell that is dry at the end of the step gets no gravity term (its eta is not a level)
        if(!wn(i,j))
        gu = gv = 0.0;

        // column: UH = A^-1 (I - dt L_v) UH* - dt g [H G] r,  r = A^-1 1
        col_nu(p,d,i,j,i,j,wnu.data());
        if(ld)
        ld_cell(p,0);
        col_coef(p,d,col_depth(p,d,i,j),i,j,i,j,wnu.data(),wcu.data(),wcl.data(),wcd.data());

        // A 505 1: the damping of the relaxation zones (rz_targets), as on the faces
        if(rzimp)
        for(k=0;k<p->knoz;++k)
        wcd[k] += rzSU[PIJK];

        for(k=0;k<p->knoz;++k)
        wb[k] = 1.0;

        if(vr)
        vr_ones(p,wb.data());

        col_solve(p,wcu.data(),wcl.data(),wcd.data(),dt*gmc(i,j),wb.data(),wr.data());

        // the non-hydrostatic pressure (A 520 > 0): its face terms in the cell, inside the column solve as the predictor.
        // The implicit part of the vertical advection (and the vertical diffusion, the bed friction) then acts on the
        // velocity of t^{n+1}. Added after the solve, the advected velocity of the implicit half missed the pressure
        // term of the step, dt/2 grad(phi): in phase with omega under a progressive wave, so the layers exchanged
        // horizontal momentum in the mean, in proportion to dt and to the wave amplitude squared. A Stokes wave
        // kh 3, ka 0.21 at T/58 drove a shear current that grew by 3.6 mm/s per second (against the waves near the
        // surface, forward at the bed) and lengthened the wave period along the tank; with the terms in the solve
        // it grows by 0.2 mm/s per second
        const bool nhc = nh && wn(i,j);

        if(nhc)
        nh_cell_faces(p,d,wnx.data(),wny.data());

        // VRANS: in a porous column the face terms as they are (with the drag of the faces)
        if(nhc && vr)
        vr_cell_faces(p,wcu.data(),wcl.data(),wcd.data(),dt*gmc(i,j),wnx.data(),wny.data());

        for(k=0;k<p->knoz;++k)
        wb[k] = UHD[PIJK] - (Bx!=nullptr ? dt*WL0(i,j)*Bx[IJK] : 0.0) + (nhc ? wnx[k] : 0.0);

        // A 505 1: the target; the phi term is damped by the column like every other force (as on the faces, rzFx)
        if(rzimp)
        for(k=0;k<p->knoz;++k)
        wb[k] += rzSU[PIJK]*rzUH[PIJK];

        if(thv<1.0)
        {
        for(k=0;k<p->knoz;++k)
        wx[k] = UH0[PIJK];
        col_adv_rhs(p,wx.data(),wb.data());
        }

        col_subst(p,wcl.data(),wb.data(),wx.data());

            for(k=0;k<p->knoz;++k)
            {
            d->UH[IJK] = wx[k] - gu*wr[k];
            d->VH[IJK] = 0.0;
            }

            // A 510 11: the vertical advection of the step in the acceleration (the BCG source leaves it out)
            if(vaU!=nullptr)
            {
            for(k=0;k<p->knoz;++k)
            {
            wv1[k] = d->UH[IJK];
            wv0[k] = UH0[PIJK];
            vaV[PIJK] = 0.0;
            }

            col_va(p,wv1.data(),wv0.data(),elm_mode(p)==1 ? WL0(i,j) : d->WL(i,j),wva.data());

            for(k=0;k<p->knoz;++k)
            vaU[PIJK] = wva[k];
            }

            if(p->j_dir==1)
            {
            // A 519 2: the walls of v in the column operator, its r
            if(wf)
            wf_vcol(p,wcu.data(),wcl.data(),wcd.data(),dt*gmc(i,j),wr.data());

            for(k=0;k<p->knoz;++k)
            wb[k] = VHD[PIJK] - (By!=nullptr ? dt*WL0(i,j)*By[IJK] : 0.0) + (nhc ? wny[k] : 0.0);

            if(rzimp)
            for(k=0;k<p->knoz;++k)
            wb[k] += rzSU[PIJK]*rzVH[PIJK];

            if(thv<1.0)
            {
            for(k=0;k<p->knoz;++k)
            wx[k] = VH0[PIJK];
            col_adv_rhs(p,wx.data(),wb.data());
            }

            col_subst(p,wcl.data(),wb.data(),wx.data());

            for(k=0;k<p->knoz;++k)
            d->VH[IJK] = wx[k] - gv*wr[k];

                if(vaV!=nullptr)
                {
                for(k=0;k<p->knoz;++k)
                {
                wv1[k] = d->VH[IJK];
                wv0[k] = VH0[PIJK];
                }

                col_va(p,wv1.data(),wv0.data(),elm_mode(p)==1 ? WL0(i,j) : d->WL(i,j),wva.data());

                for(k=0;k<p->knoz;++k)
                vaV[PIJK] = wva[k];
                }
            }

        // WH: the vertical advection alone. The same column as w* of the constraint (nh_prepare: depth, omega and damping
        // are the same), so its solution is used where the step has it; the vertical-advection coefficients of col_va are
        // those of the column of UH, VH
        if(nh && !whsC.empty() && whsC[IJ] && !ld && vcD==nullptr && !fbon && !dfcut && DFx==nullptr)
        for(k=0;k<p->knoz;++k)
        wx[k] = WHS[PIJK];

        else
        {
        for(k=0;k<p->knoz;++k)
        {
        wnu[k] = 0.0;
        wb[k] = WHp[PIJK];
        }

        if(ld)
        ld_cell(p,2);
        col_coef(p,d,col_depth(p,d,i,j),i,j,i,j,wnu.data(),wcu.data(),wcl.data(),wcd.data());

        // A 505 1: the damping of the relaxation zones (the phi term of nh_cell with the same factor)
        if(rzimp)
        for(k=0;k<p->knoz;++k)
        {
        wcd[k] += rzSW[PIJK];
        wb[k] += rzSW[PIJK]*rzWH[PIJK];
        }

        if(thv<1.0)
        {
        for(k=0;k<p->knoz;++k)
        wx[k] = WH0[PIJK];
        col_adv_rhs(p,wx.data(),wb.data());
        }

        col_solve(p,wcu.data(),wcl.data(),wcd.data(),0.0,wb.data(),wx.data());
        }

        for(k=0;k<p->knoz;++k)
        d->WH[IJK] = wx[k];

            if(vaW!=nullptr)
            {
            for(k=0;k<p->knoz;++k)
            wv0[k] = WH0[PIJK];

            col_va(p,wx.data(),wv0.data(),elm_mode(p)==1 ? WL0(i,j) : d->WL(i,j),wva.data());

            for(k=0;k<p->knoz;++k)
            vaW[PIJK] = wva[k];
            }

            // A 549 1: the velocity form of the step on the depth of t^n, the momentum on that of t^{n+1}
            if(elm_mode(p)==1 && WL0(i,j)>p->A544)
            {
            const double r = MAX(d->WL(i,j),0.0)/WL0(i,j);

                for(k=0;k<p->knoz;++k)
                {
                d->UH[IJK] *= r;
                d->VH[IJK] *= r;
                d->WH[IJK] *= r;
                }
            }
        }

        else
        for(k=0;k<p->knoz;++k)
        {
        d->UH[IJK] = 0.0;
        d->VH[IJK] = 0.0;
        d->WH[IJK] = 0.0;

            if(vaU!=nullptr)
            vaU[PIJK] = vaV[PIJK] = vaW[PIJK] = 0.0;
        }
    }

    whsC.clear();

    // the non-hydrostatic pressure (A 520 > 0): the vertical momentum (its face terms are in the column solve above)
    if(nh)
    nh_cell(p,d,pgc);
}

// ---------------------------------------------------------------------------
// direct forcing of fixed solids (A 580 1, A 581-590)
// ---------------------------------------------------------------------------
// As the explicit NHFLOW (nhflow_momentum_RK2/3: forcing before the pressure projection, reforcing after it): the
// forcing of nhflow_forcing (solid_forcing: A 517, the Heaviside A 526 of the level set d->SOLID) on the cell predictor
// (UHp, VHp, WHp, UHD, VHD on the depth of t^n) and on the cells at the end of the step (UH, VH, WH on WL^{n+1}). The
// layer face discharges are not forced: the gravity and non-hydrostatic terms of the implicit part act on the faces in
// the solid, the cells of the solid are forced back once per step. The solids are cast once per step on the sigma grid
// of t^n.
bool nhflow_momentum_SI::df_on() const
{
    return pnhfdf!=nullptr && (pnhfdf->solid_flag==1 || fbon);
}

// DF: -1 in a solid, -2 in a 6DOF body (its cell centre inside, FB < 0), 1 in the fluid
void nhflow_momentum_SI::df_cast(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    const bool sol = pnhfdf->solid_flag==1;

    if(sol)
    pnhfdf->ray_cast(p,d,pgc,d->SOLID);

    LOOP
    p->DF[IJK] = (sol && d->SOLID[IJK]<0.0) ? -1 : 1;

    // the porous floating body (X 16) is fluid for the solves
    if(fbon && p->X16==0)
    LOOP
    if(p->DF[IJK]>0 && d->FB[IJK]<0.0)
    p->DF[IJK] = -2;

    pgc->startintV(p,p->DF,1);

    // cut columns: solid by their open part
    if(dfcut)
    cut_flags(p,pgc);
}

// the forcing of the momentum fu, fv, fw (layout of IJK) with the depth WL: the velocities of the forcing in d->U, V, W;
// d->eta and WL keep their ghost cells (the forcing sets them by its boundary conditions, a copy WL here)
void nhflow_momentum_SI::df_apply(lexer *p, fdm_nhf *d, ghostcell *pgc, double *fu, double *fv, double *fw, slice &WL,
                                  bool fin)
{
    if(dfcut)
    {
    cut_forcing(p,pgc,fu,fv,fw,WL);
    return;
    }

    LOOP
    {
        if(p->wet[IJ]==1 && fabs(WL(i,j))>p->A544)
        {
        d->U[IJK] = fu[IJK]/WL(i,j);
        d->V[IJK] = fv[IJK]/WL(i,j);
        d->W[IJK] = fw[IJK]/WL(i,j);
        }

        else
        d->U[IJK] = d->V[IJK] = d->W[IJK] = 0.0;
    }

    for(i=p->imin; i<p->imin+p->imax; ++i)
    for(j=p->jmin; j<p->jmin+p->jmax; ++j)
    {
    dfEta(i,j) = d->eta(i,j);
    dfWL(i,j) = WL(i,j);
    }

    pnhfdf->reforcing(p,d,pgc,p6dof,0,1.0,fu,fv,fw,dfWL,fin);

    for(i=p->imin; i<p->imin+p->imax; ++i)
    for(j=p->jmin; j<p->jmin+p->jmax; ++j)
    d->eta(i,j) = dfEta(i,j);
}

void nhflow_momentum_SI::df_predictor(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(!df_on())
    return;

    const size_t N = (size_t)p->imax*p->jmax*(p->kmax+2);

    // the solids on the sigma grid of t^n, once per step (the estimate of tl2); DF as nhflow_forcing::forcing (with a
    // 6DOF body: cast with the body at the start of the step, fb_step)
    if(si_pass==0 && !fbon)
    df_cast(p,d,pgc);

    dfU.resize(N);
    dfV.resize(N);
    dfW.resize(N);
    dfSU.assign(d->U,d->U+N);
    dfSV.assign(d->V,d->V+N);
    dfSW.assign(d->W,d->W+N);

    lget(p,UHD,dfU.data());
    lget(p,VHD,dfV.data());
    lget(p,WHp,dfW.data());

    df_apply(p,d,pgc,dfU.data(),dfV.data(),dfW.data(),WL0,false);

    // the porous floating body (X 16): its resistance on the forced predictor (the velocities of df_apply)
    if(fbon && p->X16==1)
    fb_porous(p,d,pgc);

    // the forced predictor: UHp, VHp, WHp (the cell update, the acceleration of tl2) and UHD, VHD (faces, cells)
    LOOP
    {
    UHD[PIJK] = dfU[IJK];
    VHD[PIJK] = p->j_dir==1 ? dfV[IJK] : 0.0;
    WHp[PIJK] = dfW[IJK];

        if(p->wet[IJ]==1)
        {
        UHp[PIJK] = UHD[PIJK];
        VHp[PIJK] = VHD[PIJK];
        }
    }

    pexchC(p,pgc,UHD);
    pexchC(p,pgc,VHD);
    pexchC(p,pgc,WHp);

    // the velocities of t^n stay (the forcing set them from the predictor)
    std::copy(dfSU.begin(),dfSU.end(),d->U);
    std::copy(dfSV.begin(),dfSV.end(),d->V);
    std::copy(dfSW.begin(),dfSW.end(),d->W);
}

// the layer face discharges of t^{n+1} with a solid cell (DF < 0) on either side set to zero, as the continuity fluxes of
// the explicit NHFLOW (d->solid_flux 2: wall states at the faces of the forcing cells); the transport of the step with
// them, so that WL of eta_update (from its divergence) takes no volume through the solid.
// Incremental direct forcing, as an incremental pressure correction: the force F of such a face (DFx, DFy, per unit
// sigma and width, m^2/s^2) enters the face predictor of the next step (si_assemble: Q^ += dt F), so that the eta and
// eta-phi solves see the face held back; the discharge Q the solve still leaves in the face is the correction,
// F -= Q/dt (final: not in the estimate pass of tl2). In a steady flow F balances the pressure gradient of the face and
// the solve leaves no discharge to remove. Faces closed in the solve (Hx 0: full-depth solid columns, df_columns) and
// faces out of the solid carry no force.
void nhflow_momentum_SI::df_faces(lexer *p, fdm_nhf *d, ghostcell *pgc, bool final)
{
    if(!df_on())
    return;

    if(DFx==nullptr)
    {
    p->Darray_lazy(DFx,lN);
    p->Darray_lazy(DFy,lN);
    }

    const double dt = p->dt;

    SLICELOOP1
    {
    qx(i,j) = 0.0;

        for(k=0;k<p->knoz;++k)
        {
            if(p->DF[IJK]<0 || p->DF[Ip1JK]<0)
            {
            // a solid: closed; a 6DOF body: the discharge of its motion (fb_qface)
            const double qb = fbon ? fb_qface(p,1) : 0.0;

                if(final)
                DFx[PIJK] = Hx(i,j)>0.0 ? DFx[PIJK] - (Qx[PIJK] - qb)/dt : 0.0;

            Qx[PIJK] = qb;
            }

            else
            if(final)
            DFx[PIJK] = 0.0;

        qx(i,j) += p->DZN[KP]*Qx[PIJK];
        }
    }

    if(p->j_dir==1)
    SLICELOOP2
    {
    qy(i,j) = 0.0;

        for(k=0;k<p->knoz;++k)
        {
            if(p->DF[IJK]<0 || p->DF[IJp1K]<0)
            {
            const double qb = fbon ? fb_qface(p,2) : 0.0;

                if(final)
                DFy[PIJK] = Hy(i,j)>0.0 ? DFy[PIJK] - (Qy[PIJK] - qb)/dt : 0.0;

            Qy[PIJK] = qb;
            }

            else
            if(final)
            DFy[PIJK] = 0.0;

        qy(i,j) += p->DZN[KP]*Qy[PIJK];
        }
    }

    exchange1(p,pgc,qx);
    exchange2(p,pgc,qy);
    pexchF(p,pgc,Qx);
    pexchF(p,pgc,Qy);

    player_loop(p,lsi,lsj,lso,lrng,[&](size_t q)
    {
    Tx[q] = theta*Qx[q] + (1.0-theta)*Qxn[q];
    Ty[q] = theta*Qy[q] + (1.0-theta)*Qyn[q];
    });
}

// the columns inside a solid over the whole water depth: DF < 0 in every layer (the solids cast on the sigma grid of
// the step before; the first step: forcing_ini). They are walls of the implicit step, as the dry columns of a
// DIVEMesh solid (A 580 0): their faces closed in face_depth (eta system, coupled eta-phi system, layer discharges),
// wall sides in the gravity and phi face terms (wall), hydrostatic (nAct), outside the fourth-order stencils (hoC).
// Faces of solids that cover part of the depth only are closed after the solve (df_faces).
void nhflow_momentum_SI::df_columns(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    dfcols = false;

    if(!df_on())
    return;

    cut_geometry(p,d,pgc);

    int n=0;

    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    dfC(ii,jj) = 0.0;

    SLICELOOP4
    {
    bool all = p->knoz>0;

        for(k=0;k<p->knoz;++k)
        if(p->DF[IJK]>=0)
        all = false;

        if(all)
        {
        dfC(i,j) = 1.0;
        ++n;
        }
    }

    exchange4(p,pgc,dfC);

    dfcols = pgc->globalisum(n)>0;
}

bool nhflow_momentum_SI::df_col(lexer *p, int ii, int jj)
{
    return dfcols && dfC(ii,jj)>0.5;
}

void nhflow_momentum_SI::df_reforce(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(!df_on())
    return;

    // 6DOF: the loads of the bodies at the end of the step (sixdof_nhflow::reforce_nhflow) interpolate the pressure, also
    // in the cells of the neighbouring ranks (the semi-implicit step writes d->P without its halo)
    if(fbon)
    pgc->start7P(p,d->P,540);

    df_apply(p,d,pgc,d->UH,d->VH,d->WH,d->WL,true);
}

// A 505 1: the relaxation zones inside the step. Blended after the coupled solve (relax), a zone acts once per step: at a
// time step several times the explicit one its weight was too weak to hold the wave it generates (empty tank, T 1.4 s,
// H 0.15 m, dx 0.05 m: +6.5 % at dt 0.02 s, +7.5 % at 0.04 s), and made stronger per step (B 95) the blend moved the state
// so far between two solves that the coupled solve failed (dt 0.04 s, Gamma^3 and stronger). Here (case 2 tank, B 95 0.002)
// the wave is within 1.5 % of nominal at dt 0.02 and 0.04 s and up to 0.08 s, as with RK2. The zones are a damping
// term sigma (f_T - f) of the momentum of every face and cell column and of the water level, implicit in the step:
//  - face and cell columns: sigma dt on the diagonal of the column operator, sigma dt f_T on the right-hand side, so the
//    face coefficients of the eta system (alpha_f) and the explicit discharge carry it;
//  - water level: sigma dt on the diagonal of the eta rows (bdiag; the mass row of the coupled eta-phi system and its
//    Jacobian) and sigma dt eta_T on the right-hand side, the same mass term in eta_update. It is a source spread over
//    the layers in proportion to their thickness: omega (finish) from the layer transport without it;
//  - the non-hydrostatic pressure terms damped with the same factor 1/(1 + sigma dt): the face terms in face_update and
//    nh_dfaces, the cell terms inside the column solve, w in nh_residual, its Jacobian and nh_cell. The targets carry the
//    non-hydrostatic pressure of the wave already; undamped, the zone added it once more (+5 % at the end of the zone).
//    Where the zone holds the target (sigma dt > rz_nhcut) the column is hydrostatic (nh_prepare): with phi damped there
//    the solve made phi up to 1 + sigma dt times larger, and single cells next to the wall ran away.
// sigma dt = -ln r with r the zone weight of the step (B 95: r = Gamma^(dt/B95), a rate per time independent of dt; the
// explicit RK2 step relaxes in both stages, so B 95 = half its time step gives its zone strength); the targets at
// t^{n+1}. The targets and weights are read from the relaxation of iowave itself (every zone type, background, current):
// with f = 0 it gives (1 - r) f_T, with f = 1 (1 - r) f_T + r. Not with the low-passed zones (B 98 6, B 99 6), whose
// targets depend on the state, and not on curvilinear, multi-block and refined grids: there the zones stay blended
// after the step.
// The reference step of the zone weights with A 505 1 and B 95 0 (the default): dt_ref = 0.2 dx_min/sqrt(g h_max),
// so a zone relaxes by the same amount per unit time whatever the step, as strongly as in the explicit RK2 step (at N 47 0.5
// about 0.4 dx/sqrt(g h_max), two relaxations per step). With the weights of one step instead (B 95 0 before), a zone got
// weaker the larger the step: the solitary wave of the conical island (H/d 0.181, a 2 m zone) left it at 0.87 H at C 2 and
// 0.95 H at C 1 (first order in dt), and the run-up error was 0.099 d / 0.071 d against 0.044 d of Basilisk ML; the regular
// waves of the aquaculture tank (T 1.4 s, H 0.15 m, 1 m, dx 0.05 m) came out 6.5 % / 7.5 % high at dt 0.02 / 0.04 s. With the
// reference step from the grid: the run-up error 0.048 - 0.052 d at C 2 and C 1, the tank waves within 1.2 % at dt 0.02 and
// 0.04 s. A given B 95 (> 0, or -1: the weight of one step) is kept. The blend after the step (A 505 0) keeps B 95 as given:
// with the weights per unit time it stops at gravity-wave Courant numbers above about 1.5 (the tank in 2D at dt 0.04 s)
void nhflow_momentum_SI::rz_auto(lexer *p, ghostcell *pgc, fdm_nhf *d)
{
    if(rz_auto_done)
    return;

    rz_auto_done = true;

    if(p->B95!=0.0)
    return;

    double dx=1.0e20, h=0.0;

    SLICELOOP4
    {
    dx = MIN(dx,p->DXN[IP]);

    if(p->j_dir==1)
    dx = MIN(dx,p->DYN[JP]);

    h = MAX(h,d->WL(i,j));
    }

    dx = pgc->globalmin(dx);
    h = pgc->globalmax(h);

    if(h<=p->A544 || dx>=1.0e19)
    return;

    p->B95 = 0.2*dx/sqrt(g*h);

    // a restart: the value of the run it goes on (h_max of the restart is another one, so were the zones)
    double b=0.0;

    SLICELOOP4
    if(!rzB95.empty())
    b = MAX(b,rzB95[IJ]);

    b = pgc->globalmax(b);

    if(b>0.0)
    p->B95 = b;

    std::fill(rzB95.begin(),rzB95.end(),p->B95);

    if(p->mpirank==0)
    cout<<"NHFLOW SI relaxation zones in the step (A 505 1): B 95 "<<p->B95<<" s"<<(b>0.0 ? " from the checkpoint" : " from the grid")<<", 0.2 dx/sqrt(g h_max) with dx "
        <<dx<<" m, h_max "<<h<<" m: the zones relax per unit time, as strongly as in the explicit step, whatever the time step"<<endl;
}

void nhflow_momentum_SI::rz_targets(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    rzimp = false;

    if(p->A505!=1 || (p->B98!=2 && p->B99!=1 && p->B99!=2 && p->B90==0) || pflow==nullptr || pflow->relax_lowpass())
    return;

    // one Cartesian grid (the composite steps of curvilinear, multi-block and refined grids keep the blend)
    if(p->geo_curv==1 || p->geo_mb>0 || p->G1>0 || patch)
    return;

    rzimp = true;

    // B 95 0: the zone strength per unit time from the grid (rz_auto)
    rz_auto(p,pgc,d);

    // the targets of t^{n+1}
    if(p->B95!=0.0)
    pflow->wavegen_stage_nhflow(p,d,pgc,p->simtime+p->dt);

    // a beach without a generation zone (B 98 2): its strength per time (rz_auto acts through the generation zone)
    beach_weights(p,d,pgc);

    const int N = p->imax*p->jmax*(p->kmax+2);
    const size_t NC = (size_t)p->imax*p->jmax;

    // the arrays nothing writes (w is not relaxed: rzSW, rzWH; one cell in y: rzSV, rzVH) are zeroed only when they
    // are new; the probe arrays are kept between steps (filled or written where read before use). Zeroing and
    // allocating them every step was 1 % of a 1D run with 2 layers
    const bool fresh = rzSU.size()!=(size_t)lN;

    rzSU.assign(lN,0.0); rzUH.assign(lN,0.0);

    if(fresh || p->j_dir==1)
    {
    rzSV.assign(lN,0.0);
    rzVH.assign(lN,0.0);
    }

    if(fresh)
    {
    rzSW.assign(lN,0.0);
    rzWH.assign(lN,0.0);
    }

    rzSL.assign(NC,0.0); rzEL.assign(NC,0.0);
    rzFx.assign(lN,1.0); rzFy.assign(lN,1.0);
    rzDV.assign(NC,0.0);

    rzA0.resize(N); rzB0.resize(N); rzA1.resize(N); rzB1.resize(N);
    rzP0.resize(lN); rzP1.resize(lN);
    std::vector<double> &a0 = rzA0, &b0 = rzB0, &a1 = rzA1, &b1 = rzB1;
    std::vector<double> &pr0 = rzP0, &pr1 = rzP1;

    auto rate = [](double r)
    {
        if(r>=1.0)
        return 0.0;

        return -std::log(MAX(r,1.0e-300));
    };

    // one field: relaxf(f, fH) on f = 0 and on f = 1, from the transport (fH) the rate and the target
    auto probe = [&](const std::function<void(double*,double*)> &relaxf, std::vector<double> &S, std::vector<double> &T)
    {
        std::fill(a0.begin(),a0.end(),0.0);
        std::fill(b0.begin(),b0.end(),0.0);
        std::fill(a1.begin(),a1.end(),1.0);
        std::fill(b1.begin(),b1.end(),1.0);

        relaxf(a0.data(),b0.data());
        relaxf(a1.data(),b1.data());

        lset(p,pr0.data(),b0.data());
        lset(p,pr1.data(),b1.data());

        LOOP
        {
        const double r = pr1[PIJK] - pr0[PIJK];
        S[PIJK] = rate(r);
        T[PIJK] = r<1.0 ? pr0[PIJK]/(1.0 - r) : 0.0;
        }
    };

    probe([&](double *f, double *fh){ pflow->U_relax(p,pgc,f,fh); },rzSU,rzUH);

    if(p->j_dir==1)
    probe([&](double *f, double *fh){ pflow->V_relax(p,pgc,f,fh); },rzSV,rzVH);

    // w is not relaxed (rzSW, rzWH stay 0): it follows from the relaxed eta and u through the constraint. With w damped
    // towards the target (W_relax, as the explicit blend) the zone made the periodic waves too low, the more the larger the
    // step (Stokes-5 kh 3, H/L 0.066, at 1 L: 0.972 H at C 2, 0.985 at C 1, 0.989 at C 0.5, linear in the amplitude), and
    // the more the stronger the zone; without it 0.993 / 0.992 at C 2 / C 1. The solitary wave of the conical island
    // (H/d 0.181) then gives the run-up 0.046 d at C 2 instead of 0.057 d

    // the water level
    {
    slice4 w0(p), w1(p);

        SLICEBASELOOP
        {
        w0(i,j) = 0.0;
        w1(i,j) = 1.0;
        }

    pflow->WL_relax(p,pgc,w0,d->depth);
    pflow->WL_relax(p,pgc,w1,d->depth);

        SLICELOOP4
        {
        const double r = w1(i,j) - w0(i,j);
        rzSL[IJ] = rate(r);
        rzEL[IJ] = r<1.0 ? w0(i,j)/(1.0 - r) - d->depth(i,j) : 0.0;
        }
    }

    pexchC(p,pgc,rzSU.data());
    pexchC(p,pgc,rzUH.data());
    pexchC(p,pgc,rzSV.data());
    pexchC(p,pgc,rzVH.data());
}

// The numerical beach (B 99 1/2, B 107, B 520 1/2) multiplies the level and the velocities with its weights r once per step
// here, but in every stage of the explicit step. A large step would damp less per time: a wave of 10 s in 0.5 m water came back
// from the beach with 27 % of its height at dt 0.2 s and 50 % at 0.4 s, 0.2 % in the explicit step (validation 72). The weights
// are therefore taken to the power
//   f = 3/2 dt/dte,
// dte the explicit step at the Courant number 0.5, 3/2 the share of the two stages of RK2: r (1 + r)/2 = 1 - 3/2 (1-r) + ..;
// not below 1. As in SFLOW (sflow_momentum_SI::beach_factor); not with B 95 and a generation zone B 98 2, which have their own factor
double nhflow_momentum_SI::beach_dte = 0.0;

double nhflow_momentum_SI::beach_factor(double dt, double dte)
{
    return dte>0.0 ? MAX(1.0,1.5*dt/dte) : 1.0;
}

double nhflow_momentum_SI::beach_dt(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    double s = 0.0;

    for(int ii=0; ii<p->knox; ++ii)
    for(int jj=0; jj<p->knoy; ++jj)
    {
        if(p->flagslice4[(ii-p->imin)*p->jmax + jj-p->jmin]<=0)
        continue;

        const double c = sqrt(fabs(p->W22)*MAX(d->depth(ii,jj),0.0));

        if(p->geo_curv==1)
        s = MAX(s,c*sqrt(2.0*sflow_curv::inv2(p,ii,jj)));

        else
        s = MAX(s,c/p->DXN[ii+marge] + (p->j_dir==1 ? c/p->DYN[jj+marge] : 0.0));
    }

    s = pgc->globalmax(s);

    return s>0.0 ? 0.5/s : 0.0;
}

// ... kept from the first step; the bed moves (S 10): of every step, so that a restart has the same
double nhflow_momentum_SI::beach_step_explicit(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(beach_dte<=0.0 || p->S10>0)
    beach_dte = beach_dt(p,d,pgc);

    return beach_dte;
}

void nhflow_momentum_SI::beach_weights(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(!patch)
    beach_step_explicit(p,d,pgc);

    pflow->beach_step(p,(p->B95!=0.0 && p->B98==2) ? 1.0 : beach_factor(p->dt,beach_dte));
}

void nhflow_momentum_SI::relax(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // relaxation zones (B 98 2, B 99 1/2, B 520 1/2), once per step: WL, then U, V, W with the
    // new water depth; the targets of the end of the step with B 95 (the zone weight acts once
    // per step instead of once per RK stage). A 505 1: the zones were in the step (rz_targets), vrelax from eta_update
    if(rzimp)
    return;

    vrelax = 0.0;

    if(p->B98!=2 && p->B99!=1 && p->B99!=2 && p->B90==0)
    return;

    const int N = p->imax*p->jmax*(p->kmax+2);

    if(p->B95!=0.0)
    pflow->wavegen_stage_nhflow(p,d,pgc,p->simtime+p->dt);

    beach_weights(p,d,pgc);

    // the weight of the zones on the velocities of a column (tE), for the face discharges below
    const bool rf = pflow->relax_weight(p,tE);

    if(rf)
    {
        std::fill(dUH,dUH+lN,0.0);
        std::fill(dVH,dVH+lN,0.0);

        LOOP
        {
        dUH[PIJK] = -tE(i,j)*d->UH[IJK];
        dVH[PIJK] = -tE(i,j)*d->VH[IJK];
        }

        exchange4(p,pgc,tE);
    }

    else
    {
    lset(p,dUH,d->UH);
    lset(p,dVH,d->VH);
    }

    SLICELOOP4
    tS(i,j) = d->WL(i,j);

    pflow->WL_relax(p,pgc,d->WL,d->depth);

    SLICELOOP4
    {
    d->WL(i,j) = MAX(d->WL(i,j),0.0);
    d->eta(i,j) = d->WL(i,j) - d->depth(i,j);
    }

    // U, V, W on the new water depth
    LOOP
    {
        if(p->wet[IJ]==1 && d->WL(i,j)>p->A544)
        {
        d->U[IJK] = d->UH[IJK]/d->WL(i,j);
        d->V[IJK] = d->VH[IJK]/d->WL(i,j);
        d->W[IJK] = d->WH[IJK]/d->WL(i,j);
        }
    }

    pflow->U_relax(p,pgc,d->U,d->UH);
    pflow->V_relax(p,pgc,d->V,d->VH);
    pflow->W_relax(p,pgc,d->W,d->WH);

    SLICELOOP4
    vrelax += (d->WL(i,j) - tS(i,j))*carea(p,i,j);

    // The layer face discharges: relaxed as the cells, with the mean weight r and the mean target part (1-r) T of the two cells
    // (dUH, dVH), Q = r Q + (1-r) T. Before, they followed the change of the cell discharges, Q += mean((r-1) UH + (1-r) T): of a
    // pattern of a few cells the mean of the cells is less than the face has, the face kept the rest, and with theta 0.5
    // it grew: across a flume of four cells, in front of the wave maker, 12 % per step from round-off at a gravity Courant number
    // of 4.4 (validation 74). With filters in the zones (B 98 6, B 99 6, open sides of a coast) as before
    LOOP
    {
    dUH[PIJK] = rf ? d->UH[IJK] + dUH[PIJK] : d->UH[IJK] - dUH[PIJK];
    dVH[PIJK] = (rf ? d->VH[IJK] + dVH[PIJK] : d->VH[IJK] - dVH[PIJK])*p->y_dir;
    }

    pexchC(p,pgc,dUH);
    pexchC(p,pgc,dVH);

    double nx,ny;

    SLICELOOP1
    if(Hx(i,j)>0.0)
    {
    fnorm(p,1,i,j,nx,ny);
    const double rq = rf ? 0.5*(tE(i,j) + tE(i+1,j)) : 1.0;
    const double ct = rf ? cutx(i,j) : 1.0;
    qx(i,j) = 0.0;

        for(k=0;k<p->knoz;++k)
        {
        Qx[PIJK] = rq*Qx[PIJK] + ct*(0.5*(dUH[PIJK] + dUH[PIp1JK])*nx + 0.5*(dVH[PIJK] + dVH[PIp1JK])*ny);
        qx(i,j) += p->DZN[KP]*Qx[PIJK];
        }
    }

    if(p->j_dir==1)
    SLICELOOP2
    if(Hy(i,j)>0.0)
    {
    fnorm(p,2,i,j,nx,ny);
    const double rq = rf ? 0.5*(tE(i,j) + tE(i,j+1)) : 1.0;
    const double ct = rf ? cuty(i,j) : 1.0;
    qy(i,j) = 0.0;

        for(k=0;k<p->knoz;++k)
        {
        Qy[PIJK] = rq*Qy[PIJK] + ct*(0.5*(dUH[PIJK] + dUH[PIJp1K])*nx + 0.5*(dVH[PIJK] + dVH[PIJp1K])*ny);
        qy(i,j) += p->DZN[KP]*Qy[PIJK];
        }
    }

    exchange1(p,pgc,qx);
    exchange2(p,pgc,qy);
    pexchF(p,pgc,Qx);
    pexchF(p,pgc,Qy);

    exchange4(p,pgc,d->WL);
    exchange4(p,pgc,d->eta);

    vrelax = pgc->globalsum(vrelax);
}

void nhflow_momentum_SI::finish(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    const int N = p->imax*p->jmax*(p->kmax+2);

    // tl2: the acceleration of the implicit part of the step, a = (u^{n+1} - u*)/dt with u* = UH*/WL^{n+1}: gravity, the
    // non-hydrostatic pressure, the column operator (bed friction, vertical diffusion and advection) and the relaxation
    // zones; the next step adds it to the advected velocities (stage velocities of SSP-RK, the source of the BCG face
    // values of A 510 11) and to the predictor in the velocity of [u . grad z] of the constraint (nh_prepare). Gravity
    // alone there made a river with bed friction less accurate (gravity and friction nearly balance).
    // u* on the depth of t^{n+1}: the predictor UH* is the conservative advection with the transport of the step, so it
    // carries the change of the layer thickness over the step (the horizontal part; the vertical part is in the column
    // operator). With UH*/WL^n, a held -u dWL/(WL dt), the dilution of the step: the BCG source (a less the vertical
    // advection, col_va) had it as a force, and the velocity of [u . grad z], UH* + dt WL^{n+1} a over WL^{n+1}, was
    // u WL^n/WL^{n+1}, both first order in dt and growing with the amplitude: the steep periodic wave (Stokes-5, kh 3,
    // H/L 0.066, 4 layers, C 2) lost 1.2 % more of its height over 22 L
    if(tl2)
    {
        LOOP
        {
            const double h1 = d->WL(i,j), h0 = WL0(i,j);

            if(p->wet[IJ]==1 && h1>10.0*p->A544 && h0>10.0*p->A544)
            {
            // (A 549 1: the predictor is the velocity form on the depth of t^n, h^n u_d)
            const double hp = elm_mode(p)==1 ? h0 : h1;
            accU[PIJK] = (d->UH[IJK]/h1 - UHp[PIJK]/hp)/p->dt;
            accV[PIJK] = p->j_dir==1 ? (d->VH[IJK]/h1 - VHp[PIJK]/hp)/p->dt : 0.0;
            accW[PIJK] = (d->WH[IJK]/h1 - WHp[PIJK]/hp)/p->dt;
            }

            else
            {
            accU[PIJK] = accV[PIJK] = accW[PIJK] = 0.0;

                if(vaU!=nullptr)
                vaU[PIJK] = vaV[PIJK] = vaW[PIJK] = 0.0;
            }
        }

        pexchC(p,pgc,accU);
        pexchC(p,pgc,accV);
        pexchC(p,pgc,accW);

        if(vaU!=nullptr)
        {
        pexchC(p,pgc,vaU);
        pexchC(p,pgc,vaV);
        pexchC(p,pgc,vaW);
        }
    }

    // velocities (Froude limiter A 531), ghost cells
    velcalc(p,d,pgc,d->UH,d->VH,d->WH,d->WL,1.0);

    pgc->start4V(p,d->UH,gcval_uh);
    if(p->j_dir==1)     // one row of cells: V, VH stay 0 (their ghost cells too)
    pgc->start4V(p,d->VH,gcval_vh);
    pgc->start4V(p,d->WH,gcval_wh);

    patch_ghosts(p,d,d->U,d->V,d->W,d->UH,d->VH,d->WH);

    // the layer transport of the step is the continuity flux: omega, and the advection of the next step
    lget(p,Tx,d->FEx);
    lget(p,Ty,d->FEy);

    // A 505 1: the damping of the water level is a source spread over the layers in proportion to their thickness (the
    // sigma surfaces stretch with it, no flux through them): omega from the layer transport with deta/dt without it.
    // With it, omega at the surface was minus the source and the top layer took the flux (a crest running into the beach
    // reached 0.9 m/s in the top layer, 0.4 m/s with the blend)
    if(rzimp)
    {
        SLICELOOP4
        {
        tS(i,j) = d->detadt(i,j);
        d->detadt(i,j) -= rzDV[IJ]/p->dt;
        }
    }

    omega_update(p,d,pgc,d->WL,d->U,d->V,d->W);
    cut_omega(p,d,pgc);

    if(rzimp)
    {
        SLICELOOP4
        d->detadt(i,j) = tS(i,j);
    }

    // VRANS: omega with the porosity of the volume the moving layer interfaces sweep
    if(vr)
    vr_omega(p,d,pgc);

    // turbulence (A 560 > 0): metrics at the new water level for the k, eps/omega step
    if(p->A560>0)
    sigma_update(p,d,pgc,d->WL);
}

void nhflow_momentum_SI::log(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    double vol=0.0;

    SLICELOOP4
    vol += d->WL(i,j)*carea(p,i,j)*(dfcut ? dfB(i,j) : 1.0);

    vol = pgc->globalsum(vol);

    write_log(p,vol,Qin,Qout,vrelax,psi_iter,wd_iter,wd_cells);
}

void nhflow_momentum_SI::write_log(lexer *p, double vol, double qi, double qo, double vr, int it, int wdit, int dry)
{
    if(p->mpirank==0 && !patch)
    silog<<p->count<<" "<<setprecision(10)<<p->simtime+p->dt<<" "<<p->dt<<" "<<setprecision(16)<<vol<<" "
         <<qi<<" "<<qo<<" "<<vr<<" "<<it<<" "<<wdit<<" "<<dry<<"\n"<<flush;
}

double nhflow_momentum_SI::div(lexer *p, slice &fx, slice &fy)
{
    // divergence of column face discharges (per unit face length, along the face normals)
    if(p->geo_curv==1)
    return (fx(i,j)*flen(p,1,i,j) - fx(i-1,j)*flen(p,1,i-1,j) + fy(i,j)*flen(p,2,i,j) - fy(i,j-1)*flen(p,2,i,j-1))/carea(p,i,j);

    double s = (fx(i,j) - fx(i-1,j))/p->DXN[IP];

    if(p->j_dir==1)
    s += (fy(i,j) - fy(i,j-1))/p->DYN[JP];

    return s;
}

double nhflow_momentum_SI::flen(lexer *p, int dir, int ii, int jj)
{
    // length of face i+1/2 (dir 1) or j+1/2 (dir 2) of cell (ii,jj)
    if(p->geo_curv==1)
    return dir==1 ? p->LEN1[(ii-p->imin)*p->jmax + (jj-p->jmin)] : p->LEN2[(ii-p->imin)*p->jmax + (jj-p->jmin)];

    if(dir==1)
    return p->j_dir==1 ? p->DYN[jj+marge] : 1.0;

    return p->DXN[ii+marge];
}

double nhflow_momentum_SI::fdn(lexer *p, int dir, int ii, int jj)
{
    // distance of the two cell centres of the face along its normal
    if(p->geo_curv==1)
    {
    const double dn = sflow_curv::dnorm(p,dir,ii,jj);
    return dn>1.0e-12 ? dn : 1.0e-12;
    }

    return dir==1 ? p->DXP[ii+marge] : p->DYP[jj+marge];
}

double nhflow_momentum_SI::carea(lexer *p, int ii, int jj)
{
    if(p->geo_curv==1)
    return p->AREA2D[(ii-p->imin)*p->jmax + (jj-p->jmin)];

    return p->DXN[ii+marge]*(p->j_dir==1 ? p->DYN[jj+marge] : 1.0);
}

void nhflow_momentum_SI::fnorm(lexer *p, int dir, int ii, int jj, double &nx, double &ny)
{
    // unit normal of the face towards +i (dir 1) / +j (dir 2)
    if(p->geo_curv==1)
    {
    double len;
    nhflow_curv::normal(p,dir,ii,jj,nx,ny,len);
    return;
    }

    nx = dir==1 ? 1.0 : 0.0;
    ny = dir==1 ? 0.0 : 1.0;
}

void nhflow_momentum_SI::cgrad(lexer *p, slice &f, int ii, int jj, double &fx, double &fy)
{
    // cell gradient of eta from the centres of the neighbours (sflow_curv::grad5), from the wet
    // neighbours only: one-sided at a wall or a dry cell (the eta of a dry cell is its bed level),
    // without the ghost cells behind a wall (their values and centres are not the same on every block
    // of a multi-block grid); no wet neighbour along an index direction: no gradient along it
    auto lij = [&](int a, int b) { return (a-p->imin)*p->jmax + (b-p->jmin); };
    auto in  = [&](int a, int b) { return p->flagslice4[lij(a,b)]>0; };
    auto wt  = [&](int a, int b) { return in(a,b) && p->wet[lij(a,b)]==1; };
    auto xc  = [&](int a, int b) { return p->XC2D[lij(a,b)]; };
    auto yc  = [&](int a, int b) { return p->YC2D[lij(a,b)]; };

    // values: the wet neighbours; geometry of a direction without them: the fluid neighbours
    const int iE = wt(ii+1,jj) ? ii+1 : ii, iW = wt(ii-1,jj) ? ii-1 : ii;
    const int jN = wt(ii,jj+1) ? jj+1 : jj, jS = wt(ii,jj-1) ? jj-1 : jj;
    const int gE = in(ii+1,jj) ? ii+1 : ii, gW = in(ii-1,jj) ? ii-1 : ii;
    const int gN = in(ii,jj+1) ? jj+1 : jj, gS = in(ii,jj-1) ? jj-1 : jj;

    if(gE==gW || gN==gS)
    {
    sflow_curv::grad(p,f,ii,jj,fx,fy);
    return;
    }

    double xe,ye,fe,xn,yn,fn;

    if(iE!=iW)
    {
    xe = xc(iE,jj) - xc(iW,jj);
    ye = yc(iE,jj) - yc(iW,jj);
    fe = f(iE,jj) - f(iW,jj);
    }

    else
    {
    xe = xc(gE,jj) - xc(gW,jj);
    ye = yc(gE,jj) - yc(gW,jj);
    fe = 0.0;
    }

    if(jN!=jS)
    {
    xn = xc(ii,jN) - xc(ii,jS);
    yn = yc(ii,jN) - yc(ii,jS);
    fn = f(ii,jN) - f(ii,jS);
    }

    else
    {
    xn = xc(ii,gN) - xc(ii,gS);
    yn = yc(ii,gN) - yc(ii,gS);
    fn = 0.0;
    }

    const double det = xe*yn - ye*xn;

    if(fabs(det)>0.0)
    {
    fx = (fe*yn - ye*fn)/det;
    fy = (xe*fn - fe*xn)/det;
    }

    else
    fx = fy = 0.0;
}

// non-orthogonal curvilinear grid: the non-orthogonal part of the face gradient of eta^{n+1} (cx0, cy0) from eta of the
// solve just done instead of eta of the estimate pass, the explicit column discharge and (rhs) the right-hand side of
// the eta system with it. One further solve with it (cvE_n) takes the first-order lag out of this part; a second one
// changes nothing (the constructor)
void nhflow_momentum_SI::curv_corr_update(lexer *p, fdm_nhf *d, ghostcell *pgc, bool rhs)
{
    const double dt = p->dt;

    exchange4(p,pgc,etaI);

    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    hoE(ii,jj) = etaI(ii,jj);

    dry_level(p,d,pgc);

    if(rhs)
    SLICELOOP4
    tS(i,j) = div(p,qxE,qyE);

    SLICELOOP1
    if(Hx(i,j)>0.0)
    {
    const double c = fcorr(p,hoE,1,i,j);
    qxE(i,j) -= dt*g*Hx(i,j)*alx(i,j)*theta*(c - cx0(i,j));
    cx0(i,j) = c;
    }

    SLICELOOP2
    if(Hy(i,j)>0.0)
    {
    const double c = fcorr(p,hoE,2,i,j);
    qyE(i,j) -= dt*g*Hy(i,j)*aly(i,j)*theta*(c - cy0(i,j));
    cy0(i,j) = c;
    }

    exchange1(p,pgc,cx0);
    exchange2(p,pgc,cy0);
    exchange1(p,pgc,qxE);
    exchange2(p,pgc,qyE);

    if(rhs)
    SLICELOOP4
    rhsW(i,j) -= dt*theta*(div(p,qxE,qyE) - tS(i,j));
}

// the level hoE of the explicit gradient terms: not below the bed. A column that falls dry in the step (A 537 1) leaves
// the solve with an eta that only balances its faces, up to many metres below the bed (Casulli 2009); its level is the
// bed. The explicit cross gradient of the faces next to it took that eta as it was: dam model on a non-orthogonal grid, dx
// 5 cm, 1e5 m below the bed in a dry column, discharges of 9000 m^2/s in the next solve, the run lost
void nhflow_momentum_SI::dry_level(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(p->A537!=1)
    return;

    int n=0;

    SLICELOOP4
    if(hoE(i,j) + d->depth(i,j)<0.0)
    {
    hoE(i,j) = -d->depth(i,j);
    ++n;
    }

    if(pgc->globalisum(n)>0)
    exchange4(p,pgc,hoE);
}

// one curvilinear grid: true if it is not orthogonal, on all ranks the same. The non-orthogonal vector of a face,
// k = S - d |S|^2/(S.d) (sflow_curv::kvec), against the face length; an orthogonal grid (also a turned or a stretched
// one) has k = 0 up to the rounding of its node coordinates (1e-6 as ho_turned: nodes at 1e6 m, cells of 0.1 m)
bool nhflow_momentum_SI::curv_nonorth(lexer *p, ghostcell *pgc)
{
    double m = 0.0, kx, ky;
    auto in = [&](int a, int b) { return p->flagslice4[(a-p->imin)*p->jmax + (b-p->jmin)]>0; };

    SLICELOOP4
    {
        if(in(i+1,j))
        {
        sflow_curv::kvec(p,1,i,j,kx,ky);
        m = MAX(m,sqrt(kx*kx + ky*ky)/MAX(flen(p,1,i,j),1.0e-20));
        }

        if(p->j_dir==1 && in(i,j+1))
        {
        sflow_curv::kvec(p,2,i,j,kx,ky);
        m = MAX(m,sqrt(kx*kx + ky*ky)/MAX(flen(p,2,i,j),1.0e-20));
        }
    }

    return pgc->globalmax(m)>1.0e-6;
}

double nhflow_momentum_SI::fcorr(lexer *p, slice &f, int dir, int ii, int jj)
{
    // curvilinear grid: the non-orthogonal part of the normal gradient of the face, k.grad(f)/L with
    // k = S - d |S|^2/(S.d) (sflow_curv::kvec) and the mean of the cell gradients; the orthogonal part
    // (f_R - f_L)/dn is implicit in the eta system, this part explicit (deferred correction)
    if(p->geo_curv!=1)
    return 0.0;

    if(!cvN)
    return 0.0;

    double kx,ky,fx1,fy1,fx2,fy2;
    sflow_curv::kvec(p,dir,ii,jj,kx,ky);
    cgrad(p,f,ii,jj,fx1,fy1);

    if(dir==1)
    cgrad(p,f,ii+1,jj,fx2,fy2);

    else
    cgrad(p,f,ii,jj+1,fx2,fy2);

    const double l = flen(p,dir,ii,jj);

    return l>0.0 ? 0.5*(kx*(fx1+fx2) + ky*(fy1+fy2))/l : 0.0;
}

void nhflow_momentum_SI::exchange1(lexer *p, ghostcell *pgc, slice &f)
{
    // MPI only: the first face of a partition belongs to the neighbour, physical
    // boundary faces are set by bc_setup
    if(p->mpi_size>1)
    {
    pgc->gcslparax(p,f,1);
    pgc->gcslparacox(p,f,14);
    }
}

void nhflow_momentum_SI::exchange2(lexer *p, ghostcell *pgc, slice &f)
{
    if(p->mpi_size>1 && p->j_dir==1)
    {
    pgc->gcslparax(p,f,2);
    pgc->gcslparacox(p,f,14);
    }
}

void nhflow_momentum_SI::exchange4(lexer *p, ghostcell *pgc, slice &f)
{
    if(p->mpi_size>1)
    {
    pgc->gcslparax(p,f,4);
    pgc->gcslparacox(p,f,14);
    }
}

void nhflow_momentum_SI::exchangeF(lexer *p, ghostcell *pgc, double *f)
{
    // layer face arrays (x- and y-faces), MPI only
    if(p->mpi_size>1)
    {
    pgc->gcparaxV1(p,f,14);
    pgc->gcparacoxV1(p,f,14);
    }
}

void nhflow_momentum_SI::pexchF(lexer *p, ghostcell *pgc, double *P)
{
    // a private array (nhflow_momentum_SI.h), MPI only
    if(p->mpi_size>1)
    {
    exchangeF(p,pgc,lfull(p,P,0));
    lback(p,P,0);
    }
}

void nhflow_momentum_SI::pexchC(lexer *p, ghostcell *pgc, double *P)
{
    if(p->mpi_size>1)
    {
    exchangeC(p,pgc,lfull(p,P,0));
    lback(p,P,0);
    }
}

void nhflow_momentum_SI::exchangeC(lexer *p, ghostcell *pgc, double *f)
{
    // layer cell arrays, MPI only
    if(p->mpi_size>1)
    pgc->start4V_par(p,f,14);
}

const patch_obj* nhflow_momentum_SI::patch_of(int ii, int jj, int cs) const
{
    // the patch of the face (ii,jj,cs), nullptr if none
    if(pBC==nullptr)
    return nullptr;

    for(int qq=0;qq<pBC->obj_count;++qq)
    for(int m=0;m<pBC->patch[qq]->gcb_count;++m)
    {
    const int *g = pBC->patch[qq]->gcb[m];

        if(g[0]==ii && g[1]==jj && g[3]==cs)
        return pBC->patch[qq];
    }

    return nullptr;
}

void nhflow_momentum_SI::patch_ghosts(lexer *p, fdm_nhf *d, double *U, double *V, double *W, double *UH, double *VH, double *WH)
{
    // the ghost cells (3 per face, all layers) of the patch faces, after the ghost cell routines (which take them for
    // walls): inlets the velocity of the patch (B 411/421 from the discharge over the wetted area, B 414 normal, B 415
    // components, B 416/417 direction; patch_obj::velocity), W 0, the momenta with the water depth of the cell; outlets
    // zero gradient. The arrays in the layout of IJK (nullptr: not set)
    if(pBC==nullptr || pBC->obj_count==0)
    return;

    const int K = p->knoz;
    auto cidx = [&](int ii, int jj, int kk) { return (ii-p->imin)*p->jmax*p->kmax + (jj-p->jmin)*p->kmax + kk-p->kmin; };

    for(int qq=0;qq<pBC->obj_count;++qq)
    {
    const patch_obj *pt = pBC->patch[qq];
    const bool inlet = (pt->kind==PATCH_INLET);
    const double Un = (pt->Q_flag==1) ? pt->Uq : ((pt->Uio_flag==1) ? pt->Uio : 0.0);

        for(int m=0;m<pt->gcb_count;++m)
        {
        const int ii = pt->gcb[m][0], jj = pt->gcb[m][1], cs = pt->gcb[m][3];
        const int di = (cs==1) ? -1 : ((cs==4) ? 1 : 0);
        const int dj = (cs==3) ? -1 : ((cs==2) ? 1 : 0);

            if(p->j_dir==0 && dj!=0)
            continue;

        double u=0.0, v=0.0, w=0.0;

            if(inlet)
            {
            pt->velocity(cs,Un,u,v,w);

                if(pt->Q_flag==1 && p->wet[(ii-p->imin)*p->jmax + (jj-p->jmin)]==0)
                u = v = w = 0.0;

            v *= p->y_dir;
            w = 0.0;
            }

        const double H = d->WL(ii,jj);

            for(int q=1;q<=3;++q)
            for(int kk=0;kk<K;++kk)
            {
            const int g = cidx(ii+q*di,jj+q*dj,kk);
            const int c = cidx(ii,jj,kk);

                if(inlet)
                {
                if(U!=nullptr)  U[g] = u;
                if(V!=nullptr)  V[g] = v;
                if(W!=nullptr)  W[g] = w;
                if(UH!=nullptr) UH[g] = u*H;
                if(VH!=nullptr) VH[g] = v*H;
                if(WH!=nullptr) WH[g] = w*H;
                }

                else
                {
                if(U!=nullptr)  U[g] = U[c];
                if(V!=nullptr)  V[g] = V[c];
                if(W!=nullptr)  W[g] = W[c];
                if(UH!=nullptr) UH[g] = UH[c];
                if(VH!=nullptr) VH[g] = VH[c];
                if(WH!=nullptr) WH[g] = WH[c];
                }
            }
        }
    }
}
