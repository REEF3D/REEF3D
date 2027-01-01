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

#include"sflow_momentum_SI.h"
#include"outflow_level.h"
#include"gcsl_side.h"
#include"reefmg2D.h"
#include"slide2D.h"
#include"sflow_drywall.h"
#include"si_eta2D.h"
#include"bc_zone.h"
#include"geo_mesh.h"
#include"lexer.h"
#include"fdm2D.h"
#include"sflow_ice.h"
#include"met_forcing.h"
#include"seastate_sflow.h"
#include"hydro_sflow.h"
#include"sflow_subgrid.h"
#include"sflow_structures.h"
#include"sflow_vegetation.h"
#include"ghostcell.h"
#include"ioflow.h"
#include"reefckpt.h"
#include"sflow_fsf.h"
#include"sflow_reconstruct.h"
#include"sflow_diffusion.h"
#include"sflow_rheology.h"
#include"sflow_curv.h"
#include"sflow_amr.h"
#include"6DOF.h"
#include"6DOF_sflow.h"
#include"sflow_forcing.h"
#include"patchBC_codes.h"
#include"open_edge.h"
#include<sys/stat.h>
#include<sys/types.h>

// free outfall (F 50 2/3 with the level F 62 at or below the bed of the boundary cell): the discharge per width over
// the brink from a cell of depth h and velocity u towards the edge, and its derivative with the depth. Subcritical:
// critical flow for the specific energy of the cell, q = sqrt(g) (2E/3)^(3/2), E = h + u^2/2g (the brink of a free
// overfall, Henderson 1966), dq/dh = 1.5 q/h; supercritical towards the edge: the discharge of the cell, q = h u
// (no information comes back from the edge), dq/dh = u. Continuous at Froude number 1
static double si_outfall(double g, double h, double u, double hmin, double &dqdh)
{
    dqdh = 0.0;

    if(h<=hmin)
    return 0.0;

    const double ue = MAX(u,0.0);

    if(ue*ue>g*h)
    {
    dqdh = ue;
    return h*ue;
    }

    const double E = h + 0.5*ue*ue/g;
    const double q = sqrt(g)*pow(2.0*E/3.0,1.5);
    dqdh = 1.5*q/h;
    return q;
}

sflow_momentum_SI::sflow_momentum_SI(lexer *p, fdm2D *b, ghostcell *pgc, sflow_HLL *pphll, sflow_signal_speed *ppss,
                                     sflow_reconstruct *pprecon, sflow_diffusion *ppdiff, sflow_pressure *pppress,
                                     solver2D *ppsolv, solver2D *pppoissonsolv, ioflow *ppflow, sflow_fsf *ppfsf,
                                     sflow_forcing *ppsfdf, sixdof *pp6dof, bool block)
                                    : sflow_momentum_func(p,b,pgc,pphll,ppss,pprecon,ppdiff,pppress,ppsolv,pppoissonsolv,ppflow,ppfsf,ppsfdf,pp6dof),
                                      shx(p),shy(p),qx(p),qxn(p),qxE(p),Hx(p),alx(p),ax(p),kx(p),gx0(p),qy(p),qyn(p),qyE(p),Hy(p),
                                      aly(p),ay(p),ky(p),gy0(p),fxU(p),fxV(p),fyU(p),fyV(p),eta0(p),WL0(p),UH0(p),
                                      VH0(p),UHa(p),VHa(p),UHb(p),VHb(p),UHp(p),VHp(p),WHz(p),dUH(p),dVH(p),etaI(p),
                                      alc(p),rhs(p),rhsW(p),bdiag(p),wsrc(p),hsrc(p),tU(p),tV(p),tUH(p),tVH(p),WLk(p),
                                      etaB(p),bcA(p),bcS(p),dwC(p),FSx(p),FSy(p),fwx(p,p->A237==1 && p->A750>0),fwy(p,p->A237==1 && p->A750>0),wshare(p,p->A237==1),
                                      msx(p,p->A237==1 && p->A750>0 && p->A751==2),msy(p,p->A237==1 && p->A750>0 && p->A751==2),dNx(p),dNy(p),mfx(p),mfy(p),acU(p),acV(p),
                                      hoC(p),hoEx(p),hoEo(p),hoDo(p),cx0(p),cy0(p),qxN(p),Hxo(p),qxo(p),qxa(p),qxd(p),nxR(p),nxL(p),
                                      nxB(p),nx0(p),kxEL(p),kxER(p),kxPL(p),kxPR(p),kx1(p),kx2(p),qyN(p),Hyo(p),
                                      qyo(p),qya(p),qyd(p),nyR(p),nyL(p),nyB(p),ny0(p),kyEL(p),kyER(p),kyPL(p),kyPR(p),
                                      ky1(p),ky2(p),phiN(p),WHp(p),Lc0(p),Unm1(p),Vnm1(p),WLh(p),WLo(p),AWo(p),WLq(p),
                                      nPW(p),nEb(p),nEo(p),nPo(p),nU(p),nV(p),nUs(p),nVs(p),nA(p),nsx(p),nsy(p),nE(p),
                                      nP(p),nL(p),nZ(p),nAE(p),nAP(p),nBE(p),nBP(p),nGx(p),nGy(p),sps(p),spn(p),nF1x(p),
                                      nF2x(p),nF1y(p),nF2y(p),nH3(p),nW2(p),nCs(p),nRm(p),nRc(p),nZE(p),nZP(p),rUH(p),
                                      rVH(p),rlc(p),rlx(p),rly(p),etaP(p,p->A233==1),owe(p,sflow_subgrid::on(p)),
                                      hkr(p,p->X10==3),hzd(p,p->X10==3),hdr(p,p->X10==3),he0(p,p->X10==3),
                                      kjx(p,p->A237==1),kjy(p,p->A237==1),
                                      fwc(p),hst(p),qxs(p),qys(p),thg(p)
{
    check(p);

    // A 233 1: the eta system with V(2,2) cycles instead of BiCGStab (REEFMG; another solver keeps its own iteration)
    etaP_ok = false;
    etaP_time = etaP_dt = 0.0;

    if(p->A233==1)
    if(reefmg2D *mg = dynamic_cast<reefmg2D*>(ppoissonsolv))
    mg->set_cycles(2,2);

    psi = new si_eta2D(p);

    theta = p->A227;
    g = fabs(p->W22);
    rk = (p->A210==2)?2:3;
    qini = false;
    wini = false;

    // A 210 11 (inside A210 = 1): one stage, the BCG advection with its source term (second order in time also for the
    // nonlinear terms: the RK stages of A 210 12/13 see neither the gravity nor the non-hydrostatic pressure of the step)
    if(p->A210==1)
    {
    rk = 1;
    onestep = true;
    }

    wd_iter = 0;
    wd_cells = 0;
    Qin = Qout = 0.0;

    bc_method(p);

    nh_ini(p);

    // second order in time for the nonlinear terms (nh_levels), every predictor: the depths of the gravity and A 220 3
    // terms and the advecting discharge at t^{n+1/2}; with the SSP-RK predictors of A 210 12/13 also the acceleration of
    // the step before in the later stages (stage_vel). Not with REEF3D::HYDRO rain and point sources (wetting): there
    // only with the non-hydrostatic pressure (the extrapolated levels give a larger volume residual on rain-fed sheet flow)
    tl12 = !onestep && !hydro_sflow::wetting(p);
    fallb = hydro_sflow::wetting(p);
    tlev = (nh || onestep || tl12);

    // subgrid bathymetry (A 237 1): the momentum lives on the faces (sub_velocity), one stage for the sources
    if(sflow_subgrid::on(p))
    {
    rk = 1;
    onestep = tl12 = tlev = false;
    }

    // A 231: mass flux dissipation of fast flow, by default (-1) with the hydrostatic step: with the non-hydrostatic
    // pressure (A 220 2/3) the front of a breaking wave has its own model (A 246)
    adiss = dissipation_on(p);

    // A 236 1: the stage state of fast flow (A 210 12/13, hydrostatic; sflow_momentum_SI.h)
    fast = fast_on(p) && !sflow_subgrid::on(p);

    patch = block;

    // X 10 3: the ship pressure of the step is that of the time n+theta (ship_level; a refined patch: its
    // sflow_amr_ship); X 10 2: the body moves once per step (sixdof_sflow::start_oneway)
    if(p->X10==2 || p->X10==3)
    p6dof->sflow_midpoint(true);

    if(p->mpirank==0 && !patch)
    {
    if(sflow_subgrid::on(p))
    cout<<"SFLOW semi-implicit free surface with subgrid bathymetry (A 237 1): theta "<<theta<<", momentum on the faces";

    else
    if(onestep)
    cout<<"SFLOW semi-implicit free surface (A 210 11): theta "<<theta<<", one-step predictor (BCG advection)";

    else
    cout<<"SFLOW semi-implicit free surface (A 210 "<<10+rk<<"): theta "<<theta<<", SSP-RK"<<rk<<" predictor";

    if(p->A229==1)
    cout<<", wetting and drying iteration";

    if(adiss>0.0)
    cout<<", mass flux dissipation "<<adiss<<" (A 231)";

    cout<<", thin-water velocities below "<<p->A232<<" m (A 232)";

    if(fast)
    cout<<", stage state of fast flow (A 236 "<<p->A236<<")";

    if(thg_on(p))
    cout<<", theta of the gravity term from the Froude number (A 236 "<<p->A236<<")";

    if(nh)
    cout<<", non-hydrostatic quadratic pressure (A 220 "<<p->A220<<") coupled implicitly, alpha "<<adisp;

    cout<<endl;

    mkdir("./REEF3D_SFLOW_Log",0777);
    if(reefckpt_open(silog,"./REEF3D_SFLOW_Log/REEF3D_SFLOW_SI.dat",p->I45))   // I 45: continued
    {
        silog<<"# semi-implicit SFLOW (A 210 11/12/13): volume and open boundary discharges"<<endl;
        silog<<"# count  simtime  dt  volume  Qin  Qout  relax_volume  eta_iterations  wetdry_iterations  dry_cells"<<endl;
    }
    }
}

sflow_momentum_SI::~sflow_momentum_SI()
{
    delete psi;
}

void sflow_momentum_SI::check(lexer *p)
{
    // the options the semi-implicit path does not have yet
    int stop=0;

    auto msg = [&](const char *s)
    {
        if(p->mpirank==0)
        cout<<"!!! SFLOW A 210 11/12/13 (semi-implicit): "<<s<<" not available yet !!!"<<endl;
        stop=1;
    };

    // A 220 defaults to 2: the quadratic non-hydrostatic pressure (A 220 2/3) is coupled into the eta system, on one
    // Cartesian grid, without the wetting and drying iteration
    if(p->A220!=0 && p->A220!=2 && p->A220!=3)
    msg("Boussinesq and the linear non-hydrostatic pressure (A 220 1, 4) are; set A 220 0, 2 or 3,");

    // curvilinear grid (G 50): one block without mesh refinement (the composite coupled system of sflow_amr_sinh.cpp
    // is Cartesian)
    if(p->A220==2 || p->A220==3)
    {
        if(p->geo_mb>0)
        msg("the non-hydrostatic pressure (A 220 2/3) on multi-block grids is; set A 220 0,");

        else
        if(p->geo_curv==1 && p->G1>0)
        msg("the non-hydrostatic pressure (A 220 2/3) on curvilinear grids with mesh refinement (G 1) is; set A 220 0,");

        if(p->geo_curv==1 && p->j_dir==0)
        msg("the non-hydrostatic pressure (A 220 2/3) on a curvilinear grid with one cell in y is");
    }

    // mesh refinement (G 1) and multi-block grids (G 50 1): one eta system over the leaf cells of all grids
    // (reefamr_si.cpp), one global time step
    if(p->G1>0 && p->G7==1)
    msg("subcycling of the mesh refinement (G 7 1) is");


    // patch boundary conditions (B 411-422 on B 440-442): on level 0 (bc_setup; curvilinear grids: the face normals),
    // the mesh refinement keeps off their faces (reefamr::setup, as off the in- and outflow); multi-block grids not yet
    if((p->B440>0 || p->B441>0 || p->B442>0) && p->geo_mb>0)
    msg("patch boundary conditions (B 411-422) on multi-block grids are");

    // X 10 3: ship waves from the pressure of the moving body (sixdof_sflow, X 400), with the gravity term; X 10 2: the
    // direct forcing of the moving body on the cells after the step (cell_update), one grid, Cartesian
    if(p->X10>0 && p->X10!=2 && p->X10!=3)
    msg("6DOF floating bodies (X 10 1; SFLOW has the moving body X 10 2 and the ship pressure X 10 3) are");

    if(p->X10==2 && (p->G1>0 || p->G50>0 || p->geo_curv==1))
    msg("the direct forcing of a moving body (X 10 2) with mesh refinement, curvilinear and multi-block grids is");

    // X 10 3 with mesh refinement (G 1, Cartesian): the pressure of the step on the patches (sflow_amr::si_step)
    if(p->X10==3 && (p->G50>0 || p->geo_curv==1))
    msg("the ship pressure (X 10 3) on curvilinear and multi-block grids is");

    // SEASTATE coupling (A 750 1): the wave force in the predictor, the Stokes mass source (A 751 2) in the eta
    // system; surfbeat (A 770 1) needs the host's step for the wave groups and the long-wave boundary
    if(p->A750>0 && p->A770==1)
    msg("SEASTATE surfbeat (A 770 1) is");

    // rheology core (W 120): the basal friction (rheo_friction) on Cartesian grids
    if(p->W120>0 && p->geo_curv==1)
    msg("the rheology core (W 120) on curvilinear grids is");

    if(stop==1)
    exit(1);

    if(p->A227<0.5 && p->mpirank==0)
    cout<<"SFLOW A 227 "<<p->A227<<": theta < 0.5 is unstable for large time steps"<<endl;
}

double sflow_momentum_SI::dissipation_on(lexer *p)
{
    // the coefficient of the mass flux dissipation (A 231; -1: 1 with the hydrostatic step, 0 with A 220 2/3)
    if(p->A231>=0.0)
    return p->A231;

    return (p->A220==2 || p->A220==3) ? 0.0 : 1.0;
}

void sflow_momentum_SI::bc_method(lexer *p)
{
    // iowave open edge method per side (B 520 id method prio, B 521 id edge ...): 3 Riemann,
    // 4 Flather, 5 clamped level, 6 clamped discharge; B 521 edge 1 x-, 2 x+, 3 y-, 4 y+
    for(int k=0;k<5;++k)
    method[k]=0;

    const int edge_cs[5] = {0,1,4,3,2};

    for(int k=0;k<p->B521;++k)
    for(int qn=0;qn<p->B520;++qn)
    if(p->B520_id[qn]==p->B521_id[k] && p->B520_method[qn]>=3 && p->B520_method[qn]<=6
       && bc_zone_set::zone_block(p,p->B520_id[qn])==p->amr_block)
    {
        // a zone of a block (B 522): its face after turning the block (geo_mesh::turn_blocks)
        int e = p->B521_edge[k];
        if(p->amr_block>0 && p->gridgeo!=nullptr && e>=1 && e<=4)
        e = p->gridgeo->face_turned(p->amr_block,e-1) + 1;

        if(e<1 || e>4)
        continue;

        const int cs = edge_cs[e];

        if(method[cs]!=0 && method[cs]!=p->B520_method[qn])
        {
            if(p->mpirank==0)
            cout<<"!!! SFLOW A 210 11/12/13 (semi-implicit): different B 520 methods on one edge (B 521 edge "<<e<<") are not available yet !!!"<<endl;
            exit(1);
        }

        method[cs] = p->B520_method[qn];
    }
}

void sflow_momentum_SI::start(lexer *p, fdm2D* b, ghostcell* pgc)
{
    // multi-block grid (G 50 1) and mesh refinement (G 1): the step of all grids with one eta system (sflow_amr::si_step)
    if(prun!=nullptr)
    {
    prun->si_step(p,b,pgc);
    return;
    }

    step_single(p,b,pgc);
}

void sflow_momentum_SI::step_single(lexer *p, fdm2D* b, ghostcell* pgc)
{
    si_restore(p,b,pgc);

    // X 10 3: the body moves to the end of the step, its pressure of the start is kept (sixdof_sflow::sflow_midpoint);
    // that of the time n+theta goes with the gravity term (ship_level, si_assemble, cell_update)
    if(p->X10==3)
    ship_begin(p,b,pgc,true);

    // ice floes (A 380): their pressure as that of the ship
    else if(b->ice!=nullptr)
    ship_level(p,b,pgc);

    si_begin(p,b,pgc);

    // time levels of the nonlinear terms (every predictor)
    if(tlev)
    nh_levels(p,b,pgc);

    // fourth-order horizontal operators on one uniform Cartesian grid (sflow_momentum_SI_ho.cpp)
    ho_begin(p,b,pgc);

    // 3. predictor of the explicit terms
    for(int s=0; s<rk; ++s)
    {
    si_stage_vel(p,b,pgc,s);
    si_stage_rhs(p,b,pgc,s);
    }

    // 4.-7. face predictor, eta system, face discharges
    si_predictor_end(p,b,pgc);
    si_assemble(p,b,pgc);
    si_rhs(p,b,pgc);

    // non-hydrostatic pressure (A 220 2/3): eta and P from one coupled system
    if(nh)
    {
    nh_predictor(p,b,pgc);
    nh_solve(p,b,pgc);
    wd_iter = nh_wd_iter;
    wd_cells = nh_wd_dry;
    }

    // subgrid bathymetry (A 237 1), hydraulic structures (A 238 1): eta_iterate
    else
    if(b->sg!=nullptr || b->struc!=nullptr)
    {
    eta_iterate(p,b,pgc);

        // X 402 2/3: as below, the system without the structures of the first solve
        if(hull)
        {
        p6dof->sflow_hull_plane_new(p,b,pgc,hull_eta(p));
        hull_level(p,b);
        si_assemble(p,b,pgc);
        si_rhs(p,b,pgc);
        eta_iterate(p,b,pgc);
        }

        for(rpass=1; rpass<rheo_passes(p); ++rpass)
        {
        si_assemble(p,b,pgc);
        si_rhs(p,b,pgc);
        eta_iterate(p,b,pgc);
        }

    rpass = 0;
    }

    else
    {
    wd_iter = psi->solve_wetdry(p,pgc,ppoissonsolv,ax,ay,rhsW,b->depth,bdiag,etaI,hydro_sflow::wdpass(p),wd_cells);

        // X 402 2/3: the position of the rigid hull on the new water level, once more
        if(hull)
        {
        p6dof->sflow_hull_plane_new(p,b,pgc,hull_eta(p));
        hull_level(p,b);
        si_rhs(p,b,pgc);
        wd_iter = psi->solve_wetdry(p,pgc,ppoissonsolv,ax,ay,rhsW,b->depth,bdiag,etaI,hydro_sflow::wdpass(p),wd_cells);
        }

        // rheology core (W 120): the friction factors with the driving force of the new level, the eta system again
        // (rheo_friction)
        for(rpass=1; rpass<rheo_passes(p); ++rpass)
        {
        si_assemble(p,b,pgc);
        si_rhs(p,b,pgc);
        wd_iter = psi->solve_wetdry(p,pgc,ppoissonsolv,ax,ay,rhsW,b->depth,bdiag,etaI,hydro_sflow::wdpass(p),wd_cells);
        }

    rpass = 0;
    }

    si_end_faces(p,b,pgc);
    si_end_cells(p,b,pgc);
}

void sflow_momentum_SI::eta_iterate(lexer *p, fdm2D* b, ghostcell* pgc)
{
    // the eta system with subgrid bathymetry (sflow_subgrid::solve) and hydraulic structures: these enter linearised
    // around the levels of the last iterate (sflow_structures::add), the system is solved again until their discharges
    // agree with the new levels
    auto solve = [&]()
    {
        if(b->sg!=nullptr)
        return b->sg->solve(p,pgc,psi,ppoissonsolv,ax,ay,rhsW,bdiag,etaI,wd_cells);

        return psi->solve_wetdry(p,pgc,ppoissonsolv,ax,ay,rhsW,b->depth,bdiag,etaI,hydro_sflow::wdpass(p),wd_cells);
    };

    if(b->struc==nullptr)
    {
    wd_iter = solve();
    return;
    }

    slice4 &bd = tUH, &rw = tVH;    // the diagonal and the right-hand side without the structures

    SLICELOOP4
    {
    bd(i,j) = bdiag(i,j);
    rw(i,j) = rhsW(i,j);
    }

    // the first iterate: the levels of t^n
    exchange4(p,pgc,etaI);
    wd_iter = 0;

    for(int it=1; it<=sflow_structures::ITMAX; ++it)
    {
        if(it>1)
        SLICELOOP4
        {
        bdiag(i,j) = bd(i,j);
        rhsW(i,j) = rw(i,j);
        }

    b->struc->iterations = it-1;
    b->struc->add(p,pgc,etaI,ax,ay,bdiag,rhsW);
    exchange1(p,pgc,ax);
    exchange2(p,pgc,ay);

    wd_iter += solve();
    b->struc->iterations = it;

        if(b->struc->converged(p,pgc,etaI))
        break;
    }
}

void sflow_momentum_SI::ship_begin(lexer *p, fdm2D* b, ghostcell* pgc, bool move)
{
    // X 10 3: the body of level 0 moves to the end of the step (move), the pressure of the step on this grid (a refined
    // patch: from the body at the start and the end of the step, sflow_amr::si_step and sflow_amr_ship)
    if(move)
    {
    // X 402 2/3: the position of the rigid hull from the water at the start of the step
    p6dof->sflow_hull_plane(p,b,pgc);

    psfdf->forcing(p,b,pgc,p6dof,p->count,1.0,b->UH,b->VH,b->WH,b->WL,true);
    }

    ship_level(p,b,pgc);
}

void sflow_momentum_SI::si_restore(lexer *p, fdm2D* b, ghostcell* pgc)
{
    // the water column of the end of the previous step: sflow_eta::depth_update (main loop,
    // after the momentum step) sets eta = WL - depth for a changed bed, fixes eta of the
    // outflow cells (F 50 2/3) and passes eta through gcsl_start4, whose ghost cells reach the
    // fluid behind a solid one or two cells thick (gcsl_neumann, three cells deep); the
    // semi-implicit step keeps its volume and treats the water level as a boundary value
    if(qini || wini)
    {
        SLICELOOP4
        {
        b->WL(i,j) = WLk(i,j);
        b->eta(i,j) = b->sg!=nullptr ? b->sg->level(i,j,WLk(i,j)) : WLk(i,j) - b->depth(i,j);
        }

    exchange4(p,pgc,b->WL);
    exchange4(p,pgc,b->eta);
    }

    // subgrid bathymetry (A 237 1): water and level of the start agree already (sflow_f::ini_wl), dry cells hold none
    else
    if(b->sg!=nullptr)
    {
    }

    // (wini: a patch new at a regrid, sflow_amr::si_water_new)
    // the first step of the grid: sflow_eta::wetdry has given the dry cells
    // the film of the wetting criterion (WL = A 244, eta = A 244 - d). It is no water: a face between a film cell
    // and its neighbour has the depth eta_up + min(d) = A 244 and opens with the round-off of eta (H_f > A 244),
    // so the film of a dry slope drains into the thin shoreline cells, whose velocities UH/WL then reach
    // 0.01-1 m/s in a lake at rest. The semi-implicit step starts from WL = 0 there; the wetting and drying of
    // the eta system keeps WL >= 0 afterwards, and the steps after take WLk, not the film the main loop puts back.
    // Not with REEF3D::HYDRO rain and sources (hydro_sflow::wetting): its volume budget starts from the film and
    // the rain falls on dry land, where the film is the wetting criterion of the runoff
    else
    if(!hydro_sflow::wetting(p))
    {
        SLICELOOP4
        if(b->WL(i,j)<=p->A244+1.0e-6)
        {
        b->WL(i,j) = 0.0;
        b->eta(i,j) = -b->depth(i,j);
        }

    exchange4(p,pgc,b->WL);
    exchange4(p,pgc,b->eta);
    }
}

void sflow_momentum_SI::ckpt_new(lexer *p)
{
    // a checkpoint after a regrid: the patches new at that regrid hold NaN where the values of the step before are not known
    // (sflow_amr::ini_patch_defaults), at least in the cells around them.  They go on as in the run that wrote the checkpoint:
    // q_fresh at the next step (as a grid of the step before, ckpt_restored, the NaN went into the eta system)
    bool nw = false;

    SLICELOOP4
    if(std::isnan(WLo(i,j)))
    nw = true;

    if(!nw)
    return;

    qini = false;
    wini = true;
    nh_first = true;
    nh_x0 = false;
}

// a patch new at a regrid: the face discharges of t^n are those of the patches it replaces (sflow_amr::ini_patch_old), the
// others (NaN) the mean of the cells, as at the first step (si_begin)
void sflow_momentum_SI::q_fresh(lexer *p, fdm2D *b, ghostcell *pgc)
{
    double nx,ny;

    slice1 qk(p);
    slice2 rk(p);

    SLICELOOP1
    qk(i,j) = qx(i,j);

    SLICELOOP2
    rk(i,j) = qy(i,j);

    // (qini false: the upwind side of the higher level)
    face_depth(p,b,pgc);

    SLICELOOP1
    {
        fnorm(p,1,i,j,nx,ny);
        qx(i,j) = !std::isnan(qk(i,j)) ? qk(i,j)
                : (Hx(i,j)>0.0 ? 0.5*(b->UH(i,j) + b->UH(i+1,j))*nx + 0.5*(b->VH(i,j) + b->VH(i+1,j))*ny : 0.0);
    }

    SLICELOOP2
    {
        fnorm(p,2,i,j,nx,ny);
        qy(i,j) = (p->j_dir!=1) ? 0.0 : (!std::isnan(rk(i,j)) ? rk(i,j)
                : (Hy(i,j)>0.0 ? 0.5*(b->UH(i,j) + b->UH(i,j+1))*nx + 0.5*(b->VH(i,j) + b->VH(i,j+1))*ny : 0.0));
    }

    // the time levels (nh_levels) of the faces and cells without a step before: none
    SLICELOOP1
    if(std::isnan(Hxo(i,j)) || std::isnan(qxo(i,j)))
    {
    Hxo(i,j) = qxd(i,j) = 0.0;
    qxo(i,j) = qx(i,j);
    }

    SLICELOOP2
    if(std::isnan(Hyo(i,j)) || std::isnan(qyo(i,j)))
    {
    Hyo(i,j) = qyd(i,j) = 0.0;
    qyo(i,j) = qy(i,j);
    }

    SLICELOOP4
    if(std::isnan(WLo(i,j)))
    WLo(i,j) = -1.0;

    exchange1(p,pgc,qx);
    exchange2(p,pgc,qy);

    qini = true;

    // the non-hydrostatic pressure: the cells the patch has taken from old ones go on (a patch that is kept does, and which
    // patches are kept depends on the ranks), the new ones start with the values of t^n for those of t^{n-1}; no
    // increment, and AWo NaN: W advection with a forward step (nh_predictor)
    if(nh)
    {
        SLICELOOP4
        {
        const bool w = (p->wet[IJ]==1 && b->WL(i,j)>p->A244);

            if(std::isnan(Unm1(i,j)) || std::isnan(Vnm1(i,j)))
            {
            Unm1(i,j) = w ? b->UH(i,j)/b->WL(i,j) : 0.0;
            Vnm1(i,j) = (w && p->j_dir==1) ? b->VH(i,j)/b->WL(i,j) : 0.0;
            }

            if(std::isnan(nEb(i,j)))
            nEb(i,j) = b->eta(i,j);

            if(std::isnan(nEo(i,j)) || std::isnan(nPo(i,j)))
            {
            nEo(i,j) = b->eta(i,j);
            nPo(i,j) = b->press(i,j)/p->W1;
            }

            if(std::isnan(dNx(i,j)) || std::isnan(dNy(i,j)))
            dNx(i,j) = dNy(i,j) = 0.0;
        }

    nh_x0 = true;
    }

    nh_first = false;
}

void sflow_momentum_SI::si_begin(lexer *p, fdm2D* b, ghostcell* pgc)
{
    // ghost cells of the open boundaries (ioflow discharge, iowave open edges), as the
    // explicit integrators. B 98 4: the wave generation (iowave::wavegen2D) also sets eta of the first cell inside;
    // here the wave stays in the ghost cells (the target of the Flather condition) and the cell keeps its level
    std::vector<double> eta_in;

    if(p->B98==4 && p->B90>0)
    for(n=0;n<p->gcslin_count;n++)
    eta_in.push_back(b->eta(p->gcslin[n][0],p->gcslin[n][1]));

    inflow(p,b,pgc,pflow);

    if(p->B98==4 && p->B90>0)
    for(n=0;n<p->gcslin_count;n++)
    b->eta(p->gcslin[n][0],p->gcslin[n][1]) = eta_in[n];

    // state at t^n (one grid of several: all cells of the arrays, the cells around the grid filled)
    if(amrgrid)
    {
        for(i=p->imin; i<p->imin+p->imax; ++i)
        for(j=p->jmin; j<p->jmin+p->jmax; ++j)
        {
        eta0(i,j) = b->eta(i,j);
        WL0(i,j) = b->WL(i,j);
        UH0(i,j) = b->UH(i,j);
        VH0(i,j) = b->VH(i,j)*p->y_dir;
        WHz(i,j) = 0.0;
        }
    }

    else
    {
        SLICELOOP4
        {
        eta0(i,j) = b->eta(i,j);
        WL0(i,j) = b->WL(i,j);
        UH0(i,j) = b->UH(i,j);
        VH0(i,j) = b->VH(i,j)*p->y_dir;
        WHz(i,j) = 0.0;
        }

    // the cells of the neighbouring ranks: the face depth of the multilayer flux (mlflux_faces) and the time levels
    // (nh_levels) take WL0 across the partition. Without it the first face of a partition had the upwind face depth
    // (WL0 of the neighbour 0: not deep) or, with the time levels, the mean with the depth of the step before; with the
    // RK predictors (A 210 12/13) the start-up step left a standing drop of 0.2 m at the partition in uniform flow
    exchange4(p,pgc,eta0);
    exchange4(p,pgc,WL0);
    }

    // hydraulic structures (A 238 1): gates and breaches of the step, the faces they close
    if(b->struc!=nullptr)
    {
    exchange4(p,pgc,b->eta);
    b->struc->begin(p,b,pgc,p->simtime);
    }

    // 1. face depths and implicit bed friction
    face_depth(p,b,pgc);

    // first step: face discharges from the cell values (curvilinear grid: along the face normal)
    if(!qini)
    {
        double nx,ny;

        SLICELOOP1
        {
            if(p->geo_curv==1)
            {
            fnorm(p,1,i,j,nx,ny);
            qx(i,j) = Hx(i,j)>0.0 ? 0.5*(b->UH(i,j) + b->UH(i+1,j))*nx + 0.5*(b->VH(i,j) + b->VH(i+1,j))*ny : 0.0;
            }

            else
            qx(i,j) = Hx(i,j)>0.0 ? 0.5*(b->UH(i,j) + b->UH(i+1,j)) : 0.0;
        }

        if(p->j_dir==1)
        SLICELOOP2
        {
            if(p->geo_curv==1)
            {
            fnorm(p,2,i,j,nx,ny);
            qy(i,j) = Hy(i,j)>0.0 ? 0.5*(b->UH(i,j) + b->UH(i,j+1))*nx + 0.5*(b->VH(i,j) + b->VH(i,j+1))*ny : 0.0;
            }

            else
            qy(i,j) = Hy(i,j)>0.0 ? 0.5*(b->VH(i,j) + b->VH(i,j+1)) : 0.0;
        }

    exchange1(p,pgc,qx);
    exchange2(p,pgc,qy);

    // face depths upwind of the new discharges
    face_depth(p,b,pgc);
    }

    friction(p,b);

    // hydraulic structures: the pier loss of the open bridges
    if(b->struc!=nullptr)
    b->struc->friction(p,b,qx,qy,Hx,Hy,alx,aly,alc);

    // 2. open boundaries (the first step also sets their face discharges)
    bc_setup(p,b,pgc);

    // 3. the face depths of the gravity term (multilayer flux)
    mlflux_faces(p,b,pgc);

    // subgrid bathymetry (A 237 1): the first step
    if(!qini && b->sg!=nullptr)
    sub_faces(p,b,pgc);

    qini = true;

    SLICELOOP1
    qxn(i,j) = qx(i,j);

    SLICELOOP2
    qyn(i,j) = qy(i,j);

    exchange1(p,pgc,qxn);
    exchange2(p,pgc,qyn);

    // boundary faces lie outside SLICELOOP1/2
    for(const bc_face &f : bcf)
    {
        if(f.cs==1 || f.cs==4)
        qxn(f.fi,f.fj) = qx(f.fi,f.fj);

        else
        qyn(f.fi,f.fj) = qy(f.fi,f.fj);
    }

    // an open boundary face closed for the step (dry cell, no depth at the face) carries no old discharge (it would
    // drain the cell without being counted)
    for(const bc_face &f : bco)
    {
        if(f.cs==1 || f.cs==4)
        qxn(f.fi,f.fj) = 0.0;

        else
        qyn(f.fi,f.fj) = 0.0;
    }

    // A 221 2: the cells with dry land as a wall, from the state of t^n
    drywall_cells(p,b,pgc);

    // A 236 1: the cells of fast flow, from the state of t^n
    if(fast)
    fast_begin(p,b,pgc);

    // theta of the gravity term
    fast_theta(p,b,pgc);

    // A 231: the cells at hydraulic jumps, from the state of t^n
    if(adiss>0.0 && p->j_dir==1 && b->sg==nullptr)
    jump_cells(p,b,pgc);
}

void sflow_momentum_SI::jump_cells(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // the cells of this rank and the first cells around it (their neighbours are filled, with the corners)
    if(!fast && !amrgrid)
    {
    exchange4(p,pgc,UH0);
    exchange4(p,pgc,VH0);
    }

    jmp = false;

    for(int a=-1; a<=p->knox; ++a)
    for(int c=-1; c<=p->knoy; ++c)
    {
    shx(a,c) = (a>=0 && a<p->knox) ? jump_cell(p,b,1,a,c) : 0.0;
    shy(a,c) = (c>=0 && c<p->knoy) ? jump_cell(p,b,2,a,c) : 0.0;

        if(shx(a,c)>0.0 || shy(a,c)>0.0)
        jmp = true;
    }
}

double sflow_momentum_SI::jump_cell(lexer *p, fdm2D *b, int dir, int a, int c)
{
    // the weight of a jump along x (dir 1) or y (dir 2) next to the cell (sflow_momentum_SI.h)
    auto ok = [&](int ii, int jj) { return p->flagslice4[(ii-p->imin)*p->jmax + jj-p->jmin]>0 && WL0(ii,jj)>10.0*p->A244; };

    if(!ok(a,c))
    return 0.0;

    const double h = WL0(a,c), u2 = UH0(a,c)*UH0(a,c) + VH0(a,c)*VH0(a,c);
    double w = 0.0;

    for(int s=-1; s<=1; s+=2)
    {
        const int an = dir==1 ? a+s : a, cn = dir==2 ? c+s : c;

        if(!ok(an,cn))
        continue;

        const double hn = WL0(an,cn), dh = hn - h, de = eta0(an,cn) - eta0(a,c), hm = MIN(h,hn);

        // level and depth rise to the same side
        if(dh*de<=0.0 || MIN(fabs(dh),fabs(de))<=0.2*hm)
        continue;

        // fast flow in one of the two cells
        if(MAX(u2/(h*h*h),(UH0(an,cn)*UH0(an,cn) + VH0(an,cn)*VH0(an,cn))/(hn*hn*hn))<=g)
        continue;

        // that slows down from the one to the other, by more than the round-off: two cells with one velocity (the cells of
        // a patch interpolated from one coarse cell) got the exchange or not with the sign of 1e-17, on every number of
        // ranks another one
        double nx,ny;
        fnorm(p,dir,s>0 ? a : an,s>0 ? c : cn,nx,ny);

        if(double(s)*((UH0(an,cn)*nx + VH0(an,cn)*ny)/hn - (UH0(a,c)*nx + VH0(a,c)*ny)/h)>=-1.0e-6*sqrt(g*hm))
        continue;

        w = MAX(w,MIN((MIN(fabs(dh),fabs(de))/hm - 0.2)/0.3,1.0));
    }

    return w;
}

void sflow_momentum_SI::jump_exchange(lexer *p, fdm2D *b)
{
    // the fluxes of U and V along a jump (sflow_momentum_SI.h), added to those of the advection
    auto add = [&](int dir, double w, double H, slice &fu, slice &fv)
    {
        const int i2 = dir==1 ? i+1 : i, j2 = dir==2 ? j+1 : j;

        if(w<=0.0 || H<=p->A244 || WL0(i,j)<=10.0*p->A244 || WL0(i2,j2)<=10.0*p->A244)
        return;

        const double u = 0.5*(sqrt(b->U(i,j)*b->U(i,j) + b->V(i,j)*b->V(i,j)) + sqrt(b->U(i2,j2)*b->U(i2,j2) + b->V(i2,j2)*b->V(i2,j2)));
        const double k = w*MIN(0.5*adiss*(u + sqrt(g*H))*H,0.2*fdn(p,dir,i,j)/p->dt*MIN(WL0(i,j),WL0(i2,j2)));

        fu(i,j) -= k*(b->U(i2,j2) - b->U(i,j));
        fv(i,j) -= k*(b->V(i2,j2) - b->V(i,j));
    };

    SLICELOOP1
    add(1,MAX(shy(i,j),shy(i+1,j)),Hx(i,j),fxU,fxV);

    SLICELOOP2
    add(2,MAX(shx(i,j),shx(i,j+1)),Hy(i,j),fyU,fyV);
}

bool sflow_momentum_SI::fast_on(lexer *p)
{
    // the SSP-RK predictors of the hydrostatic step (A 210 12/13 with A 220 0)
    return p->A236>=1 && p->A226==1 && p->A210!=1 && p->A220!=2 && p->A220!=3 && p->X10==0;
}

double sflow_momentum_SI::fast_weight(lexer *p, double fr, double cg)
{
    // the weight of the stage state of a cell from its Froude number fr: 0 up to 0.5, 1 from 1.0
    const double wf = fr<=0.5 ? 0.0 : (fr>=1.0 ? 1.0 : (fr-0.5)/0.5);

    // A 236 2: also where the step resolves the gravity waves, from the gravity wave Courant number cg of the cell,
    // sqrt(g h) dt/dx: 1 up to 1, 0 from 2 (slow flow at small time steps: there the stages are a predictor as well).
    // Not at any time step: with the stage state in all cells the start of a river with a drop of 1 m to the outflow
    // level blew up within a few steps at a gravity wave Courant number of 10 (sflow_1d_si_backwater, _uniform_rk3)
    if(p->A236==2)
    return MAX(wf, cg<=1.0 ? 1.0 : (cg>=2.0 ? 0.0 : 2.0-cg));

    return wf;
}

void sflow_momentum_SI::fast_begin(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // the weight of the cells from the Froude number at t^n (sflow_momentum_SI.h): wet, deeper than 10 A 244 and the
    // thin-water depth A 232. One grid of several: all cells of the arrays (the state around the grid is filled)
    const double hd = MAX(10.0*p->A244,p->A232);

    auto wgt = [&](int a, int c)
    {
        const int q = (a-p->imin)*p->jmax + c-p->jmin;
        const double h = WL0(a,c);

        if(p->flagslice4[q]<=0 || p->wet[q]!=1 || h<=hd)
        return 0.0;

        // the gravity wave Courant number of the step (A 236 2), with the cell width of sflow_timestep_SI
        double cg = 1.0e20;

        if(p->A236==2)
        {
        const int ai = MIN(MAX(a,0),p->knox-1), ci = MIN(MAX(c,0),p->knoy-1);
        const double dxc = p->geo_curv==1 ? sqrt(2.0/MAX(sflow_curv::inv2(p,ai,ci),1.0e-20))
                         : ((p->j_dir==1) ? MIN(p->DXN[ai+marge],p->DYN[ci+marge]) : p->DXN[ai+marge]);
        cg = sqrt(g*h)*p->dt/dxc;
        }

        return fast_weight(p,sqrt(UH0(a,c)*UH0(a,c) + VH0(a,c)*VH0(a,c))/(h*sqrt(g*h)),cg);
    };

    fts = 0.0;

    if(amrgrid)
    {
        for(int a=p->imin; a<p->imin+p->imax; ++a)
        for(int c=p->jmin; c<p->jmin+p->jmax; ++c)
        fwc(a,c) = wgt(a,c);

    return;
    }

    SLICELOOP4
    fwc(i,j) = wgt(i,j);

    // the cells of the neighbouring ranks: the weights and the momentum of t^n of the faces of a partition
    exchange4(p,pgc,fwc);
    exchange4(p,pgc,UH0);
    exchange4(p,pgc,VH0);
}

void sflow_momentum_SI::fast_theta(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // theta of the gravity term of the cells (sflow_momentum_SI.h)
    const bool on = thg_on(p) && !prheo->si_friction();
    const double hd = MAX(10.0*p->A244,p->A232);

    auto th = [&](int a, int c)
    {
        const int q = (a-p->imin)*p->jmax + c-p->jmin;
        const double h = WL0(a,c);

        if(!on || p->flagslice4[q]<=0 || p->wet[q]!=1 || h<=hd)
        return theta;

        return theta + gravity_theta(p,sqrt(UH0(a,c)*UH0(a,c) + VH0(a,c)*VH0(a,c))/(h*sqrt(g*h)));
    };

    if(amrgrid)
    {
        for(int a=p->imin; a<p->imin+p->imax; ++a)
        for(int c=p->jmin; c<p->jmin+p->jmax; ++c)
        thg(a,c) = th(a,c);

    return;
    }

    SLICELOOP4
    thg(i,j) = th(i,j);

    exchange4(p,pgc,thg);
}

bool sflow_momentum_SI::thg_on(lexer *p)
{
    // the hydrostatic step (A 220 0), on its own grid
    return p->A236>=1 && p->A226==1 && p->A220!=2 && p->A220!=3 && p->X10==0 && !sflow_subgrid::on(p);
}

double sflow_momentum_SI::gravity_theta(lexer *p, double fr)
{
    // what the gravity term gets on top of A 227 at the Froude number fr (sflow_momentum_SI.h)
    const double wf = fast_weight(p,fr,1.0e20);
    double d;

    if(p->A210==1)
    d = 0.6*fr*fr;

    else
    d = fr*(1.0 + 0.5*fr)/(1.0 + fr) - (p->A227 - 0.5)*(2.0 - fr*fr);

    return MIN((1.0-wf)*MAX(d,0.0),MAX(1.0-p->A227,0.0));
}

void sflow_momentum_SI::fast_depth(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // the depth of the fast cells at the time of the stage from the continuity equation with q^n, within 0.5-1.5 H^n,
    // weighted with the depth the stage has otherwise: H^n, with the time levels (tl12) the levels extrapolated from
    // t^{n-1} and t^n (WLq, WLh of nh_levels). With the extrapolated levels in the fast cells the uniform flow at Froude
    // number 2.6 kept an unsteady wave of +-0.3 m and 100 m length before the outflow at a flow Courant number of 0.8
    // (RK3; steady at 0.5)
    SLICELOOP4
    {
    hst(i,j) = WL0(i,j);

        if(fwc(i,j)>0.0)
        {
        const double h0 = (tl12 && WL0(i,j)>=p->A232) ? (fts>0.75 ? WLq(i,j) : WLh(i,j)) : WL0(i,j);
        const double hc = MIN(MAX(WL0(i,j) - fts*p->dt*div(p,qxn,qyn), 0.5*WL0(i,j)), 1.5*WL0(i,j));

        hst(i,j) = MAX(h0 + fwc(i,j)*(hc - h0), p->A232);
        }
    }
}

void sflow_momentum_SI::fast_discharge(lexer *p, fdm2D *b, ghostcell *pgc, slice &UHs, slice &VHs)
{
    // the face discharge of the stage in fast flow (sflow_momentum_SI.h): q^n plus the increment of the stage momentum
    // of the two cells (the weights of the face predictor, si_assemble) plus the acceleration of the gravity term at
    // t^n with the bed friction of the face up to the time of the stage (the compact face gradient of eta^n)
    const double dt = p->dt;
    const bool cv = (p->geo_curv==1);
    const bool hbed = hydro_sflow::wetting(p);
    double nx,ny,wl,wr;

    SLICELOOP1
    {
    qxs(i,j) = qxn(i,j);

    const double wf = (fwc(i,j)>0.0 && fwc(i+1,j)>0.0) ? 0.5*(fwc(i,j) + fwc(i+1,j)) : 0.0;

        if(wf>0.0 && Hx(i,j)>0.0)
        {
        wl = wr = 0.5;

        if(hbed)
        face_weights(p,b,1,i,j,wl,wr);

        double dq = wl*(UHs(i,j) - UH0(i,j)) + wr*(UHs(i+1,j) - UH0(i+1,j));
        double dn = p->DXP[IP];

        if(cv)
        {
        fnorm(p,1,i,j,nx,ny);
        dq = wl*((UHs(i,j) - UH0(i,j))*nx + (VHs(i,j) - VH0(i,j))*ny) + wr*((UHs(i+1,j) - UH0(i+1,j))*nx + (VHs(i+1,j) - VH0(i+1,j))*ny);
        dn = fdn(p,1,i,j);
        }

        const double af = alx(i,j)*(qxn(i,j) - dt*g*Hx(i,j)*(b->eta(i+1,j) - b->eta(i,j))/dn) - qxn(i,j);

        qxs(i,j) = qxn(i,j) + wf*(dq + fts*af);
        }
    }

    if(p->j_dir==1)
    SLICELOOP2
    {
    qys(i,j) = qyn(i,j);

    const double wf = (fwc(i,j)>0.0 && fwc(i,j+1)>0.0) ? 0.5*(fwc(i,j) + fwc(i,j+1)) : 0.0;

        if(wf>0.0 && Hy(i,j)>0.0)
        {
        wl = wr = 0.5;

        if(hbed)
        face_weights(p,b,2,i,j,wl,wr);

        double dq = wl*(VHs(i,j) - VH0(i,j)) + wr*(VHs(i,j+1) - VH0(i,j+1));
        double dn = p->DYP[JP];

        if(cv)
        {
        fnorm(p,2,i,j,nx,ny);
        dq = wl*((UHs(i,j) - UH0(i,j))*nx + (VHs(i,j) - VH0(i,j))*ny) + wr*((UHs(i,j+1) - UH0(i,j+1))*nx + (VHs(i,j+1) - VH0(i,j+1))*ny);
        dn = fdn(p,2,i,j);
        }

        const double af = aly(i,j)*(qyn(i,j) - dt*g*Hy(i,j)*(b->eta(i,j+1) - b->eta(i,j))/dn) - qyn(i,j);

        qys(i,j) = qyn(i,j) + wf*(dq + fts*af);
        }
    }

    exchange1(p,pgc,qxs);
    exchange2(p,pgc,qys);
}

void sflow_momentum_SI::drywall_cells(lexer *p, fdm2D* b, ghostcell* pgc)
{
    // A 221 2 (sflow_drywall.h): a wet cell deeper than its cell size whose dry neighbours are land above its water
    // level keeps the non-hydrostatic pressure (nh_active), and the dry cells next to it are walls (wall(): the means
    // of the face terms of the cell, the source term of the predictor; the Laplacian of eta, the bed acceleration and
    // the slope term of the constraint in sflow_momentum_SI_nh.cpp)
    SLICELOOP4
    dwC(i,j) = (p->wet[IJ]==1 && sflow_drywall::cliff(p,b->eta,b->depth,i,j)) ? 1.0 : 0.0;

    exchange4(p,pgc,dwC);

    // A 220 3 without A 221 2: the cell next to dry land is hydrostatic, and the term g B grad(h^3 lap(eta)) ends at
    // the face to it. With deep water in front of the land the step is not stable there (B (h/dx)^2 of 1.3 and more:
    // the level at a wall of dry land grew from round-off within 15 s; 0.7 and less: stable)
    if(!dw_told && nh && Bdisp>0.0 && !sflow_drywall::on(p))
    {
    dw_told = true;
    int nd=0;

        SLICELOOP4
        if(p->wet[IJ]==1 && (sflow_drywall::dry(p,i-1,j) || sflow_drywall::dry(p,i+1,j)
           || (p->j_dir==1 && (sflow_drywall::dry(p,i,j-1) || sflow_drywall::dry(p,i,j+1)))))
        {
        const double r = (b->eta(i,j) + b->depth(i,j))/p->DXN[IP];

        if(Bdisp*r*r>0.7)
        ++nd;
        }

    // a block or a refined patch: the cells of this rank, told once.  No sum over the ranks: they have different numbers of
    // patches, and the run stopped here for ever (a rank with a patch more waited for the others)
    static bool told = false;

    if(!patch)
    nd = pgc->globalisum(nd);

    if(nd>0 && (patch ? !told : p->mpirank==0))
    cout<<"!!! SFLOW A 210 11/12/13 with A 220 3: "<<nd<<" cells next to dry land are deeper than "<<setprecision(3)<<sqrt(0.7/Bdisp)
        <<" cell sizes; the step is not stable there, set A 221 2 (dry land next to deep water as a wall) or A 220 2 !!!"<<endl;

    if(patch && nd>0)
    told = true;
    }
}

void sflow_momentum_SI::stage_io_si(int s, slice *&UHs, slice *&VHs, slice *&UHo, slice *&VHo)
{
    // SSP-RK of the explicit terms (A 210 2: stages 0, 1; 3: 0, 1, 2), depth H^n and face discharges q^n frozen
    slice *in[3][2]  = {{&UH0,&VH0},{&UHa,&VHa},{&UHb,&VHb}};
    slice *out[3][2] = {{&UHa,&VHa},{&UHb,&VHb},{&UHp,&VHp}};
    const int so = (s==rk-1) ? 2 : s;

    UHs = in[s][0]; VHs = in[s][1];
    UHo = out[so][0]; VHo = out[so][1];
}

void sflow_momentum_SI::si_stage_vel(lexer *p, fdm2D* b, ghostcell* pgc, int s)
{
    slice *UHs,*VHs,*UHo,*VHo;
    stage_io_si(s,UHs,VHs,UHo,VHo);

    // the time of the stage: SSP-RK2 0, 1; SSP-RK3 0, 1, 1/2. Not with REEF3D::HYDRO (rain and point sources, the
    // depth of the higher bed): on the wetting banks of a steep valley with rain the acceleration of the films drove
    // the stages to the N 61 stop (sflow_2d_sed_steep_valley_s67; tl12)
    stc = (!tl12 || s==0) ? 0.0 : (s==1 ? 1.0 : 0.5);

    // A 210 12/13: the acceleration of the gravity term at t^n for the later stages, once per step (stage_accel)
    if((tl12 || fast) && s==1)
    stage_accel(p,b,pgc);

    // A 236 1: the time of the stage for the fast cells, their depth at that time (without the time levels of tl12)
    fts = (!fast || s==0) ? 0.0 : (s==1 ? 1.0 : 0.5);

    if(fts>0.0)
    fast_depth(p,b,pgc);

    stage_vel(p,b,pgc,*UHs,*VHs);
    stc = 0.0;
}

void sflow_momentum_SI::stage_accel(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // A 210 12/13: the acceleration of the gravity term at t^n, H^n S^n (S the source term of the BCG face values of
    // A 210 11, src_cell: -g grad(eta^n) with the ship level and the walls mirrored, plus the non-hydrostatic increment
    // of the step before), for the velocities of the later predictor stages at t^{n+1} (RK2, RK3 stage 2) and
    // t^{n+1/2} (RK3 stage 3) (stage_vel); in wet deep cells (WL^n above 10 A 244, not next to the shoreline), 0 in
    // thin water. The stages advect with q^n (advection).
    // It replaces the acceleration of the implicit part of the step before (gravity, friction, non-hydrostatic
    // pressure, (UH^n - UH*^{n-1})/dt): that lagged acceleration together with the discharge extrapolated to t^{n+1/2}
    // as the advecting discharge of the stages drove a standing oscillation of +-0.1 m in steady uniform river flow
    // with theta 0.55 (short waves of 4-5 cells running downstream, growing towards the outflow; C1 of the SFLOW,
    // TELEMAC-2D, HEC-RAS 2D benchmark). Each change alone halved it. An advecting discharge with the explicit
    // acceleration (the mean of the stage momenta) was unstable at the start of a channel with a 1 m drop to the
    // outflow level (RK3, dt 20 s)
    src_setup(p,pgc,b->struc);

    SLICELOOP4
    {
    const bool dp = p->wet[IJ]==1 && p->deep[IJ]==1 && WL0(i,j)>10.0*p->A244;
    acU(i,j) = dp ? WL0(i,j)*src_cell(p,1,i,j) : 0.0;
    acV(i,j) = (dp && p->j_dir==1) ? WL0(i,j)*src_cell(p,2,i,j) : 0.0;

        // with the bed friction of the cell (A 218 1, implicit: alc = 1/(1 + dt gamma), friction): in a river the
        // gravity term is balanced by the friction, and the gravity term alone accelerates the stage velocities by
        // g S dt per step
        if(dp && p->A218==1)
        {
        acU(i,j) = (alc(i,j)*(UH0(i,j) + p->dt*acU(i,j)) - UH0(i,j))/p->dt;
        acV(i,j) = (alc(i,j)*(VH0(i,j) + p->dt*acV(i,j)) - VH0(i,j))/p->dt;
        }
    }

    exchange4(p,pgc,acU);
    exchange4(p,pgc,acV);
}

void sflow_momentum_SI::si_stage_rhs(lexer *p, fdm2D* b, ghostcell* pgc, int s)
{
    slice *UHs,*VHs,*UHo,*VHo;
    stage_io_si(s,UHs,VHs,UHo,VHo);

    double a;
    if(rk==2)
    a = s==0 ? 0.0 : 0.5;
    else
    a = s==0 ? 0.0 : (s==1 ? 0.75 : 1.0/3.0);

    stage_rhs(p,b,pgc,*UHs,*VHs,*UHo,*VHo,a);
}

void sflow_momentum_SI::si_predictor_end(lexer *p, fdm2D* b, ghostcell* pgc)
{
    // predictor of the cells, to the faces
    exchange4(p,pgc,UHp);
    exchange4(p,pgc,VHp);
}

void sflow_momentum_SI::si_end_faces(lexer *p, fdm2D* b, ghostcell* pgc)
{
    face_update(p,b,pgc);
}

void sflow_momentum_SI::water_column(lexer *p, fdm2D* b)
{
    // REEF3D::HYDRO: evaporation, infiltration and abstraction after the step (hydro_sflow::sinks) are part
    // of the water column the next step starts from
    // (the losses only: with the mesh refinement the fills and the restriction after the step change b->WL of the
    // cells around a grid and of the covered cells, which the next step must not take)
    if(b->hydro!=nullptr)
    SLICELOOP4
    WLk(i,j) -= b->hydro->L(i,j);
}

void sflow_momentum_SI::si_end_cells(lexer *p, fdm2D* b, ghostcell* pgc)
{
    // 8. WL, eta, wetting and drying
    eta_update(p,b,pgc);

    // non-hydrostatic pressure: the breaking cells of the step for the output, their persistence (A 248 1) with eta^{n+1}
    // and eta^n, as the explicit stages (without A 248 the output kept every cell that ever broke)
    if(nh)
    pfsf->breaking_persist(p,b,pgc,b->eta,eta0,1.0);

    // 9.-10. cell momentum, relaxation zones, velocities, ghost cells
    cell_update(p,b,pgc);

    // rheology core (W 120): the pore pressure ratio, advected and relaxed with the momentum of t^{n+1}
    prheo->si_end(p,b,pgc,b->UH,b->VH,b->WL);

    SLICELOOP4
    {
    b->eta_n(i,j) = b->eta(i,j);
    WLk(i,j) = b->sg!=nullptr ? b->WL(i,j) + owe(i,j) : b->WL(i,j);
    }

    pgc->gcsl_start4(p,b->eta_n,gcval_eta);

    p->poissoniter = psi->iter;
    p->poissontime = psi->time;

    // a multi-block grid and the mesh refinement write the log of all grids (sflow_amr::si_step)
    if(patch || prun!=nullptr)
    return;

    log(p,b,pgc);

    if(p->mpirank==0 && (p->count%p->P12==0))
    {
    cout<<"SI eta: iter "<<psi->iter<<"  time "<<setprecision(3)<<psi->time;

    if(p->A229==1)
    cout<<"  wetdry iterations "<<wd_iter<<"  dry cells "<<wd_cells;

    cout<<endl;
    }
}

void sflow_momentum_SI::face_depth(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // total water depth of the face: still water depth of the face plus eta upwind of the
    // face discharge (Stelling and Duinmeijer 2003), max(eta) where it is zero; a face is
    // open between two fluid cells when this depth exceeds the wetting criterion A 244.
    // Next to a dry cell the still water depth of the face is the smaller one (the higher
    // bed): water below the bed of the dry cell does not flow into it.
    // REEF3D::HYDRO rain and point sources (R 10, R 40): the higher bed on every face. Sheet flow on a slope
    // is thinner than the bed step between two cells (1 cm on a slope of 0.02 with 2 m cells against 4 cm),
    // and the mean of the still water depths adds half the step to the face depth: the friction of the face
    // drops and the sheet drains several times too fast.
    double df,eu,h;
    const bool hbed = hydro_sflow::wetting(p);
    
    // mesh refinement: a dry cell next to a patch is a coarse cell, and its bed counts, not that of its child at the face.
    // With the bed of the child, below the water where that of the cell lies above it, the patch filled a dry cell
    // from a lake at rest
    const double *const pd = b->pdep.empty() ? nullptr : b->pdep.data();
    auto dry_bed = [&](int q) { if(pd!=nullptr && p->wet[q]==0 && !std::isnan(pd[q])) df = MIN(df,pd[q]); };

    // the upwind side of a face: from the sign of its discharge, below qs the side with the higher level.  qs is 1e-3 of the
    // critical flow in the film of the wetting criterion (0.1 mm/s in 1 mm).  At the face between a wet and a dry cell the
    // solver leaves 1e-12 to 1e-8 m2/s of any sign: with a limit of 1e-12 the wet cell found the face open or closed by
    // chance, another one with every solver tolerance and number of ranks (bowl with a rough bed: millimetres after 50
    // steps).  (The higher level wherever the discharge comes out of a cell without water, of any size: the
    // non-hydrostatic step became unstable).  Not with REEF3D::HYDRO rain and point sources: the runoff of the films is small
    const double qs = hydro_sflow::wetting(p) ? 1.0e-12 : 1.0e-3*p->A244*sqrt(g*p->A244);

    // REEF3D::HYDRO rain and point sources: the faces of a cell with just the film of A 244 are closed. Where the infiltration
    // takes all the rain the cells end every step at that film, and the sum of the level and the still water depth lies above or
    // below A 244 by the round-off: the film of most cells ran down the slopes with 0.4 m/s, that of the others stood
    const double film = hbed ? p->A244*(1.0 + 1.0e-6) : p->A244;

    // subgrid bathymetry (A 237 1): the flow area of the face from the raster (face_depth_sub)
    if(b->sg!=nullptr)
    {
    face_depth_sub(p,b,pgc);
    return;
    }

    SLICELOOP1
    {
    Hx(i,j) = 0.0;

        if(p->flagslice4[IJ]>0 && p->flagslice4[Ip1J]>0)
        {
        if(p->wet[IJ]==1 && p->wet[Ip1J]==1 && !hbed)
        df = 0.5*(b->depth(i,j) + b->depth(i+1,j));

        else
        {
        df = MIN(b->depth(i,j),b->depth(i+1,j));
        dry_bed(IJ);
        dry_bed(Ip1J);
        }

        int su;
        if(qini && qx(i,j)>qs)
        su = 0;

        else
        if(qini && qx(i,j)<-qs)
        su = 1;

        else
        su = (b->eta(i+1,j)>b->eta(i,j)) ? 1 : 0;

        eu = b->eta(i+su,j);

        h = eu + df;

        Hx(i,j) = h>film ? h : 0.0;

        // a source cell with only the film of the wetting criterion gives no water (dry_source)
        if(!hbed && dry_source(p,b,i+su,j))
        Hx(i,j) = 0.0;
        }
    }

    if(p->j_dir==1)
    SLICELOOP2
    {
    Hy(i,j) = 0.0;

        if(p->flagslice4[IJ]>0 && p->flagslice4[IJp1]>0)
        {
        if(p->wet[IJ]==1 && p->wet[IJp1]==1 && !hbed)
        df = 0.5*(b->depth(i,j) + b->depth(i,j+1));

        else
        {
        df = MIN(b->depth(i,j),b->depth(i,j+1));
        dry_bed(IJ);
        dry_bed(IJp1);
        }

        int su;
        if(qini && qy(i,j)>qs)
        su = 0;

        else
        if(qini && qy(i,j)<-qs)
        su = 1;

        else
        su = (b->eta(i,j+1)>b->eta(i,j)) ? 1 : 0;

        eu = b->eta(i,j+su);

        h = eu + df;

        Hy(i,j) = h>film ? h : 0.0;

        if(!hbed && dry_source(p,b,i,j+su))
        Hy(i,j) = 0.0;
        }
    }

    if(b->struc!=nullptr)
    b->struc->close_faces(p,Hx,Hy);

    exchange1(p,pgc,Hx);
    exchange2(p,pgc,Hy);
}

void sflow_momentum_SI::face_depth_sub(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // subgrid bathymetry (A 237 1): the flow area per length of the face at the mean level of its two cells where both
    // stand above its lowest point (on a flat bed the mean of the two depths, as mlflux_faces), else at the level of the
    // cell the water comes from; open where the deepest point of the face and of that cell have more water than A 244
    sflow_subgrid &sg = *b->sg;

    auto area = [&](int dir, int a, int c, double q)
    {
        const int a2 = dir==1 ? a+1 : a, c2 = dir==2 ? c+1 : c;

        if(p->flagslice4[(a-p->imin)*p->jmax + c-p->jmin]<=0 || p->flagslice4[(a2-p->imin)*p->jmax + c2-p->jmin]<=0)
        return 0.0;

        const double e1 = b->eta(a,c), e2 = b->eta(a2,c2);
        const bool first = (qini && fabs(q)>1.0e-12) ? q>0.0 : e1>=e2;
        const double eu = first ? e1 : e2;
        const double lu = first ? sg.low(a,c) : sg.low(a2,c2);
        const double zf = sg.face_bot(dir,a,c);

        if(eu-zf<=p->A244 || eu-lu<=1.01*p->A244)
        return 0.0;

        return sg.area(dir,a,c,MIN(e1,e2)>zf ? 0.5*(e1+e2) : eu);
    };

    SLICELOOP1
    Hx(i,j) = area(1,i,j,qx(i,j));

    SLICELOOP2
    Hy(i,j) = area(2,i,j,qy(i,j));

    if(b->struc!=nullptr)
    b->struc->close_faces(p,Hx,Hy);

    exchange1(p,pgc,Hx);
    exchange2(p,pgc,Hy);
}

double sflow_momentum_SI::sub_alpha(lexer *p, double n, double A, double C, double u, double grad, double v, double cl, double cv)
{
    // subgrid bathymetry (A 237 1): 1/(1 + dt gamma), gamma = g n^2 |u| (A/C)^2 (friction_sub). The speed in gamma is the
    // one the friction leaves at the end of the step, u (1 + dt k |u|) = u^n - dt g d_n eta^n: with the speed of t^n a
    // thin face at a step of the level started without friction and reached the free fall speed
    const double r = C>0.0 ? A/C : 0.0;
    const double k = p->dt*g*n*n*r*r + p->dt*cv;     // cv [1/m]: the plants (A 239 1)
    const double w = fabs(u - p->dt*g*grad);
    double s = k>1.0e-12 ? 2.0*w/(1.0 + sqrt(1.0 + 4.0*k*w)) : w;

    for(int q=0; q<4; ++q)
    s = 0.5*(s + w/(1.0 + k*sqrt(s*s + v*v)));

    return 1.0/(1.0 + k*sqrt(s*s + v*v) + p->dt*cl/A);
}

void sflow_momentum_SI::friction_sub(lexer *p, fdm2D *b)
{
    // subgrid bathymetry (A 237 1): Manning with one energy slope over the section, gamma = g n^2 |u| (A/C)^2 with
    // C = sum of w h^{5/3} (a plane bed: g n^2 |u|/h^{4/3}, as friction)
    sflow_subgrid &sg = *b->sg;

    // vegetation (A 239 1): what the plants add to the resistance, with the mean depth of the wet part of the face
    auto plants = [&](int dir, int a, int c, double n, double A, double e)
    {
        if(b->veg==nullptr)
        return 0.0;

        const double h = A/MAX(sg.fshare(dir,a,c,e),1.0e-3), cb = g*n*n/pow(h,1.0/3.0);
        return (b->veg->face(a,c,dir==1 ? a+1 : a,dir==1 ? c : c+1,cb,h) - cb)/h;
    };

    // REEF3D::SEASTATE (A 750): the orbital motion of the waves at the bed in the speed (friction)
    seastate_sflow *w = b->wave;
    const double r = w!=nullptr ? w->stokes_ramp(p) : 0.0;
    auto side = [&](int dir, double v)
    {
        if(w==nullptr)
        return v;

        return sqrt(v*v + 0.5*(w->friction_speed2(i,j,r) + w->friction_speed2(dir==1 ? i+1 : i,dir==1 ? j : j+1,r)));
    };

    auto alpha = [&](int dir, double n, double A, double u, double grad, double v, double cl, double e)
    { return sub_alpha(p,n,A,sg.fconvey(dir,i,j,e),u,grad,side(dir,v),cl,plants(dir,i,j,n,A,e)); };

    auto lev = [&](int dir, int a, int c)
    {
        const double e1 = b->eta(a,c), e2 = dir==1 ? b->eta(a+1,c) : b->eta(a,c+1);
        return MIN(e1,e2)>sg.face_bot(dir,a,c) ? 0.5*(e1+e2) : MAX(e1,e2);
    };

    // curvilinear grid: the gradient along the normal, the velocity of the two cells along the face
    if(p->geo_curv==1)
    {
        double nx,ny;

        SLICELOOP1
        if(Hx(i,j)>0.0)
        {
        fnorm(p,1,i,j,nx,ny);
        alx(i,j) = alpha(1,pow(0.5*(b->ks(i,j) + b->ks(i+1,j)),1.0/6.0)/20.0,Hx(i,j),fxU(i,j),(b->eta(i+1,j) - b->eta(i,j))/fdn(p,1,i,j),
                         0.5*((b->V(i,j) + b->V(i+1,j))*nx - (b->U(i,j) + b->U(i+1,j))*ny),0.5*(b->cl(i,j) + b->cl(i+1,j)),lev(1,i,j));
        }

        SLICELOOP2
        if(Hy(i,j)>0.0)
        {
        fnorm(p,2,i,j,nx,ny);
        aly(i,j) = alpha(2,pow(0.5*(b->ks(i,j) + b->ks(i,j+1)),1.0/6.0)/20.0,Hy(i,j),fyU(i,j),(b->eta(i,j+1) - b->eta(i,j))/fdn(p,2,i,j),
                         0.5*((b->V(i,j) + b->V(i,j+1))*nx - (b->U(i,j) + b->U(i,j+1))*ny),0.5*(b->cl(i,j) + b->cl(i,j+1)),lev(2,i,j));
        }

        return;
    }

    SLICELOOP1
    if(Hx(i,j)>0.0)
    alx(i,j) = alpha(1,pow(0.5*(b->ks(i,j) + b->ks(i+1,j)),1.0/6.0)/20.0,Hx(i,j),
                     fxU(i,j),(b->eta(i+1,j) - b->eta(i,j))/p->DXP[IP],0.5*(b->V(i,j) + b->V(i+1,j)),0.5*(b->cl(i,j) + b->cl(i+1,j)),lev(1,i,j));

    SLICELOOP2
    if(Hy(i,j)>0.0)
    aly(i,j) = alpha(2,pow(0.5*(b->ks(i,j) + b->ks(i,j+1)),1.0/6.0)/20.0,Hy(i,j),
                     fyU(i,j),(b->eta(i,j+1) - b->eta(i,j))/p->DYP[JP],0.5*(b->U(i,j) + b->U(i,j+1)),0.5*(b->cl(i,j) + b->cl(i,j+1)),lev(2,i,j));
}

// The source cell of a face (upwind of its discharge, without flow the cell with the higher surface) holds only the
// film of the wetting criterion: the face stays closed. Between two dry cells on a slope the face depth
// max(eta) + min(depth) equals A 244 and opened by round-off, and the film (1 mm with A 244 1e-3) drained downhill
// with the bed slope as surface gradient; with the mesh refinement the films of the prolonged and restricted cells
// differ from A 244 by 1e-3 relative and opened many faces: sheets of a few mm ran down the dry canal banks behind a
// ship, up to 0.2 m above the water, at 0.5 m/s, until an eta solve set every cell dry (NOK canal, A 210 12, G 1 1).
// Water still flows out of a wet cell into a dry one (wetting) and out of a wet cell (drying).
bool sflow_momentum_SI::dry_source(lexer *p, fdm2D *b, int ii, int jj)
{
    return b->eta(ii,jj) + b->depth(ii,jj) <= 1.01*p->A244;
}

void sflow_momentum_SI::mlflux_faces(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // the face depth of the gravity term (multilayer flux, Popinet 2020; as NHFLOW v12), after face_depth, the friction
    // and the open boundaries: the mean depth of the two cells where both are wet and deep (WL above 10 A 244). Then
    // g H_f (eta_R - eta_L) is a difference of g h^2/2 over a flat bed and the momentum is conserved across a bore; with
    // the upwind face depth of face_depth the bore of a dam break runs ahead and the plateau behind it sinks. Shoreline
    // faces keep the depth of face_depth (wetting and drying), and so do the open boundary faces (bc_setup: the ghost
    // cells are not fluid cells). mfx, mfy mark the faces (cell_update)
    // REEF3D::HYDRO rain and point sources (R 10, R 40, R 100 2): the depth of the higher bed (face_depth) stays where the
    // water does not stand over the bed step of the face: the lower of the two levels is not above the higher bed (a
    // sheet on a slope, a channel below its bank). On every face, in deep water too, it made the gravity term of the
    // face differ from that of its two cells (their own depth) by the bed step: in a river with sloping banks and one
    // point source anywhere in the grid a cross wave of 10 s grew to 0.2 m (theta 0.55, A 227)
    // (subgrid bathymetry, A 237 1: Hx, Hy are the areas of the faces already, none is changed here)
    const double hd = 10.0*p->A244;
    const bool hbed = hydro_sflow::wetting(p);
    const bool sub = b->sg!=nullptr;

    // a fluid cell of the grid or of a neighbouring rank
    auto deep = [&](int a, int c)
    {
        const int q = (a-p->imin)*p->jmax + c-p->jmin;
        return p->flagslice4[q]>0 && p->wet[q]==1 && WL0(a,c)>hd;
    };

    auto step = [&](int a, int c, int a2, int c2)
    {
        return sub || (hbed && MIN(eta0(a,c),eta0(a2,c2)) + MIN(b->depth(a,c),b->depth(a2,c2)) <= hd);
    };

    SLICELOOP1
    {
    mfx(i,j) = 0.0;

        if(Hx(i,j)>0.0 && deep(i,j) && deep(i+1,j) && !step(i,j,i+1,j))
        {
        Hx(i,j) = 0.5*(WL0(i,j) + WL0(i+1,j));
        mfx(i,j) = 1.0;
        }
    }

    if(p->j_dir==1)
    SLICELOOP2
    {
    mfy(i,j) = 0.0;

        if(Hy(i,j)>0.0 && deep(i,j) && deep(i,j+1) && !step(i,j,i,j+1))
        {
        Hy(i,j) = 0.5*(WL0(i,j) + WL0(i,j+1));
        mfy(i,j) = 1.0;
        }
    }

    exchange1(p,pgc,Hx);
    exchange1(p,pgc,mfx);
    exchange2(p,pgc,Hy);
    exchange2(p,pgc,mfy);
}

void sflow_momentum_SI::face_weights(lexer *p, fdm2D *b, int dir, int ii, int jj, double &wl, double &wr)
{
    // weights of the two cell predictors in the face predictor of face ii+1/2 (dir 1) or jj+1/2 (dir 2), REEF3D::HYDRO:
    // w = the water of the cell above the higher bed of the face over the water depth of the cell (0..1), at t^n
    // (eta of t^n, its ghost cells exchanged); the cell with the higher bed has w = 1, a deep channel cell below the bed
    // of the bank w = 0, equal beds 1 and 1; the weights are normalised (wl + wr = 1: the steady sheet flow keeps the
    // friction balance), and the mean where neither cell holds water
    const int i2 = dir==1 ? ii+1 : ii;
    const int j2 = dir==1 ? jj : jj+1;
    const double df = MIN(b->depth(ii,jj),b->depth(i2,j2));

    auto w = [&](int i1, int j1)
    {
        const double h = b->eta(i1,j1) + b->depth(i1,j1);

        if(h<=p->A244)
        return 0.0;

        const double hc = b->eta(i1,j1) + df;
        return hc<=0.0 ? 0.0 : (hc>=h ? 1.0 : hc/h);
    };

    wl = w(ii,jj);
    wr = w(i2,j2);

    if(wl+wr>0.0)
    {
    const double s = wl+wr;
    wl /= s;
    wr /= s;
    }

    else
    {
    wl = 0.5;
    wr = 0.5;
    }
}

void sflow_momentum_SI::friction(lexer *p, fdm2D *b)
{
    // implicit Manning friction (A 218 1): d(UH)/dt = -gamma UH,  gamma = c_f |u|/H,
    // c_f = g n^2/H^(1/3), n = ks^(1/6)/20 (as sflow_rough_manning);  alpha = 1/(1 + dt gamma)
    // The depth H of a face between two wet deep cells (WL above 10 A 244, as mlflux_faces) is the mean depth of the
    // two cells. The depth of face_depth, eta upwind plus the mean still water depth of the face, is deeper than the
    // cells by half the bed step between them where the flow runs down a slope (S dx/2): the friction of the face
    // drops, and uniform flow settles below the normal depth by up to 0.7 S dx/(2 h) where the friction dominates the
    // step (dt gamma >> 1: thin flow on floodplains, steep rivers, large time steps). Shoreline faces and
    // REEF3D::HYDRO (the depth of the higher bed) keep the depth of face_depth
    // b->cl [m/s] is the linear drag of internal waves at a sill (HYDRO R 50 2/3): gamma = (c_f |u| + cl)/H
    // REEF3D::SEASTATE (A 750): |u| with the orbital motion of the waves at the bed (seastate_coupling::friction_speed2)
    double manning,cf,u,v,h;
    seastate_sflow *w = b->wave;
    const double r = w!=nullptr ? w->stokes_ramp(p) : 0.0;
    auto uw2 = [&](int a, int c, int e, int f)
    { return w!=nullptr ? 0.5*(w->friction_speed2(a,c,r) + w->friction_speed2(e,f,r)) : 0.0; };
    const double hd = 10.0*p->A244;
    const bool hbed = hydro_sflow::wetting(p);

    auto deep = [&](int a, int c)
    {
        const int q = (a-p->imin)*p->jmax + c-p->jmin;
        return p->flagslice4[q]>0 && p->wet[q]==1 && WL0(a,c)>hd;
    };

    SLICELOOP1
    alx(i,j) = 1.0;

    SLICELOOP2
    aly(i,j) = 1.0;

    SLICELOOP4
    alc(i,j) = 1.0;

    if(p->A218!=1)
    return;

    if(b->sg!=nullptr)
    {
    friction_sub(p,b);
    return;
    }

    SLICELOOP1
    if(Hx(i,j)>0.0)
    {
    h = (!hbed && deep(i,j) && deep(i+1,j)) ? 0.5*(WL0(i,j) + WL0(i+1,j)) : Hx(i,j);
    manning = pow(0.5*(b->ks(i,j) + b->ks(i+1,j)),1.0/6.0)/20.0;
    cf = manning*manning*g/pow(h,1.0/3.0);
    u = qx(i,j)/h;
    v = 0.5*(b->V(i,j) + b->V(i+1,j))*p->y_dir;

    // curvilinear grid: the normal discharge and the tangential part of the mean cell velocity
    if(p->geo_curv==1)
    {
    double nx,ny;
    fnorm(p,1,i,j,nx,ny);
    v = -0.5*(b->U(i,j) + b->U(i+1,j))*ny + 0.5*(b->V(i,j) + b->V(i+1,j))*nx;
    }

    // vegetation (A 239 1): bed and plants as one resistance
    if(b->veg!=nullptr)
    cf = b->veg->face(i,j,i+1,j,cf,h);

    alx(i,j) = 1.0/(1.0 + p->dt*cf*sqrt(u*u + v*v + uw2(i,j,i+1,j))/h + p->dt*0.5*(b->cl(i,j) + b->cl(i+1,j))/h);
    }

    if(p->j_dir==1)
    SLICELOOP2
    if(Hy(i,j)>0.0)
    {
    h = (!hbed && deep(i,j) && deep(i,j+1)) ? 0.5*(WL0(i,j) + WL0(i,j+1)) : Hy(i,j);
    manning = pow(0.5*(b->ks(i,j) + b->ks(i,j+1)),1.0/6.0)/20.0;
    cf = manning*manning*g/pow(h,1.0/3.0);
    u = 0.5*(b->U(i,j) + b->U(i,j+1));
    v = qy(i,j)/h;

    if(p->geo_curv==1)
    {
    double nx,ny;
    fnorm(p,2,i,j,nx,ny);
    u = -0.5*(b->U(i,j) + b->U(i,j+1))*ny + 0.5*(b->V(i,j) + b->V(i,j+1))*nx;
    }

    if(b->veg!=nullptr)
    cf = b->veg->face(i,j,i,j+1,cf,h);

    aly(i,j) = 1.0/(1.0 + p->dt*cf*sqrt(u*u + v*v + uw2(i,j,i,j+1))/h + p->dt*0.5*(b->cl(i,j) + b->cl(i,j+1))/h);
    }

    SLICELOOP4
    WETDRY
    if(b->WL(i,j)>p->A244)
    {
    h = b->WL(i,j);
    manning = pow(b->ks(i,j),1.0/6.0)/20.0;
    cf = manning*manning*g/pow(h,1.0/3.0);
    u = b->U(i,j);
    v = b->V(i,j)*p->y_dir;

    if(b->veg!=nullptr)
    cf = b->veg->cell(i,j,cf,h);

    alc(i,j) = 1.0/(1.0 + p->dt*cf*sqrt(u*u + v*v + uw2(i,j,i,j))/h + p->dt*b->cl(i,j)/h);
    }
}

int sflow_momentum_SI::rheo_passes(lexer *p) const
{
    // rheology core (W 120): the eta system once with the friction of eta^n, W 129 times more with that of the new level
    return prheo->si_friction() ? 1 + MAX(p->W129,0) : 1;
}

void sflow_momentum_SI::rheo_friction(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // rheology core (W 120): the basal friction of the layer (Coulomb, Voellmy, mu(I), Herschel-Bulkley, ... with the
    // yield criterion) as a factor on alpha_f and alpha_c, with the Manning factor of friction(). The factor is that of
    // the backward-Euler friction step of the core, s/Ustar with s + dt tau_b(s)/(rho h) = Ustar (the same step as the
    // explicit integrators, sflow_rheology_core::implicit), for the frictionless estimate of the new momentum: the
    // predictor with the full gravity term,
    //   cells  UH* - dt g H G_c(eta)   (G_c the mean of the open face gradients, as cell_update)
    //   faces  avg(UH*) - dt g H_f grad_f eta along the face, the tangential part the mean of the two cells,
    // Ustar = |.|/H, with eta = eta^n in the first pass (rpass 0) and theta eta^{n+1} + (1 - theta) eta^n of the pass
    // before in the passes after it (W 129 > 0, step_single: the eta system solved again with the factors of the new
    // level, damped).
    // Below the static threshold (the driving force of the step, gravity, the along-slope gravity W 20/W 21 and the
    // sources of the predictor, cannot overcome the static friction) the factor is 0 and the face and the cell stay at
    // rest, also with the implicit gravity term (it carries alpha_f); above it the factor 1/(1 + dt tau_b(s)/(rho h s))
    // is the friction of the speed s at the end of the step. Cartesian grids (check)
    if(!prheo->si_friction())
    return;

    const double dt = p->dt;
    slice &Hg = tlev ? (slice&)WLh : (slice&)WL0;

    // the factors of friction() (Manning) of the step
    if(rpass==0)
    {
        SLICELOOP1
        rlx(i,j) = alx(i,j);

        SLICELOOP2
        rly(i,j) = aly(i,j);

        SLICELOOP4
        rlc(i,j) = alc(i,j);
    }

    // the factor of a pass is the mean of its own and that of the pass before (damped Picard iteration): with the
    // free factor the faces near the yield threshold flipped between rest and motion from pass to pass; with the
    // smaller of the two a face once at rest could not move again in the step, and in a uniform Herschel-Bulkley-Coulomb
    // layer the faces next to the static zones at the walls froze one after the other (case 05 at Courant number 10)
    auto rmin = [&](double al, double al0, double f) { return rpass==0 ? f : 0.5*(f + (al0>0.0 ? al/al0 : 1.0)); };

    const double te = rpass==0 ? 0.0 : theta;
    auto lev = [&](int ii, int jj) { return te*etaI(ii,jj) + (1.0-te)*b->eta(ii,jj); };
    auto gxf = [&](int ii, int jj) { return Hx(ii,jj)>0.0 ? (lev(ii+1,jj) - lev(ii,jj))/p->DXP[ii+marge] : 0.0; };
    auto gyf = [&](int ii, int jj) { return Hy(ii,jj)>0.0 ? (lev(ii,jj+1) - lev(ii,jj))/p->DYP[jj+marge] : 0.0; };

    // cells: the frictionless estimate and its factor
    SLICELOOP4
    {
        rUH(i,j) = 0.0;
        rVH(i,j) = 0.0;

        if(p->wet[IJ]==0)
        continue;

        const double ox = (Hx(i-1,j)>0.0 ? 1.0 : 0.0) + (Hx(i,j)>0.0 ? 1.0 : 0.0);
        rUH(i,j) = UHp(i,j) - dt*g*Hg(i,j)*(gxf(i-1,j) + gxf(i,j))/MAX(ox,1.0);

        if(p->j_dir==1)
        {
        const double oy = (Hy(i,j-1)>0.0 ? 1.0 : 0.0) + (Hy(i,j)>0.0 ? 1.0 : 0.0);
        rVH(i,j) = VHp(i,j) - dt*g*Hg(i,j)*(gyf(i,j-1) + gyf(i,j))/MAX(oy,1.0);
        }

    }

    exchange4(p,pgc,rUH);
    exchange4(p,pgc,rVH);

    // faces: the normal estimate, the tangential part from the cells
    SLICELOOP1
    if(Hx(i,j)>p->A244)
    {
    const double qn = 0.5*(UHp(i,j) + UHp(i+1,j)) - dt*g*Hx(i,j)*gxf(i,j);
    const double qt = 0.5*(rVH(i,j) + rVH(i+1,j));
    const double qa = sqrt(qn*qn + qt*qt);
    const double u0 = qa>0.0 ? (qxn(i,j)*qn + 0.5*(b->VH(i,j) + b->VH(i+1,j))*p->y_dir*qt)/qa : 0.0;
    alx(i,j) = rlx(i,j)*rmin(alx(i,j),rlx(i,j),prheo->si_factor(p,b,i,j,1,Hx(i,j),MAX(u0,0.0)/Hx(i,j),qa/Hx(i,j),dt));
    }

    if(p->j_dir==1)
    SLICELOOP2
    if(Hy(i,j)>p->A244)
    {
    const double qn = 0.5*(VHp(i,j) + VHp(i,j+1)) - dt*g*Hy(i,j)*gyf(i,j);
    const double qt = 0.5*(rUH(i,j) + rUH(i,j+1));
    const double qa = sqrt(qn*qn + qt*qt);
    const double u0 = qa>0.0 ? (qyn(i,j)*qn + 0.5*(b->UH(i,j) + b->UH(i,j+1))*qt)/qa : 0.0;
    aly(i,j) = rly(i,j)*rmin(aly(i,j),rly(i,j),prheo->si_factor(p,b,i,j,2,Hy(i,j),MAX(u0,0.0)/Hy(i,j),qa/Hy(i,j),dt));
    }

    exchange1(p,pgc,alx);
    exchange2(p,pgc,aly);

    // cells (next to a face at rest the cell takes the mean of its face discharges after the step, cell_update)
    SLICELOOP4
    {
        const double h = WL0(i,j);

        if(p->wet[IJ]==0 || h<=p->A244)
        continue;

        const double ua = sqrt(rUH(i,j)*rUH(i,j) + rVH(i,j)*rVH(i,j));
        const double u0 = ua>0.0 ? (UH0(i,j)*rUH(i,j) + VH0(i,j)*rVH(i,j))/ua : 0.0;
        alc(i,j) = rlc(i,j)*rmin(alc(i,j),rlc(i,j),prheo->si_factor(p,b,i,j,0,h,MAX(u0,0.0)/h,ua/h,dt));
    }
}

void sflow_momentum_SI::bc_setup(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // open boundary faces of the domain edges, from the ghost cells set by ioflow / iowave
    //  discharge (inflow B 60, wave generation B 98 >= 3, clamped discharge edge B 520 6):
    //     the inward discharge of the ghost state, q_in = u_n,g h_g
    //  water level (outflow with F 50 2/3, clamped level edge B 520 5): Dirichlet eta_b
    //  Riemann edge (B 520 3), active absorption (B 99 >= 3), free outflow: the incoming
    //     invariant of the ghost state R = u_n,g + 2 sqrt(g h_g), linearised discharge
    //     q_in = h (R - 2c) + (R - 3c)(eta^{n+1} - eta^n), implicit in eta^{n+1}
    //  Flather edge (B 520 4): q_in = h (u_n,g + sqrt(g/h) eta^n) - sqrt(g h) eta^{n+1}
    //  the ghost state is that of the start of the step (one step behind the background)
    const double dt = p->dt;
    double manning,cf,u,h,eu,df;

    bcf.clear();
    bco.clear();
    b->edgewet.clear();

    // eta with the boundary values: water level outflow (ioflow), open edges (iowave)
    if(dev_strips)
    {
        // the device step: the cells along the edges and their ghost cells
        GCSL4LOOP
        {
        const int ci = p->gcbsl4[n][0], cj = p->gcbsl4[n][1], cs = p->gcbsl4[n][3];
        const int di = cs==1 ? -1 : (cs==4 ? 1 : 0), dj = cs==3 ? -1 : (cs==2 ? 1 : 0);
            for(int q=0; q<=3; ++q)
            etaB(ci+q*di,cj+q*dj) = b->eta(ci+q*di,cj+q*dj);
        }
    }
    else
    for(i=p->imin; i<p->imin+p->imax; ++i)
    for(j=p->jmin; j<p->jmin+p->jmax; ++j)
    etaB(i,j) = b->eta(i,j);

    pflow->waterlevel2D(p,b,pgc,etaB);

    const int inflow_open  = (p->B98>=3 || p->B60>=1) ? 1 : 0;
    const int outflow_open = (p->B99>=3 || p->B60>=1) ? 1 : 0;

    // B 77 5 (outflow_level.h): the faces of the outflow radiate, implicit in eta^{n+1}, with the invariant that enters of the
    // given level (etaB) and the discharge W 10. du: the velocity of W 10 at the given level less the mean of the section,
    // so that the profile across the section stays
    bool radout = false;
    double radlev = 0.0, raddu = 0.0;

    if(::outflow_open(p))
    {
    outflow_section S;
    radlev = outflow_level(p,p->F62);

        for(int q=0; q<p->gcslout_count; ++q)
        {
        i = p->gcslout[q][0];
        j = p->gcslout[q][1];
        const gcsl_side sd(p->gcslout[q][3]);

            if(p->wet[IJ]==1 && WL0(i,j)>p->A244)
            {
            const double dl = p->geo_curv==1 ? p->LEN1[IJ] : (sd.xdir() ? p->DYN[JP] : p->DXN[IP]);
            const double un = p->geo_curv==1 ? (b->U(i,j)*p->SX1[IJ] + b->V(i,j)*p->SY1[IJ])/dl : b->U(i,j)*sd.di + b->V(i,j)*sd.dj;
            S.add(dl,b->bed(i,j),WL0(i,j),dl*WL0(i,j)*un);
            }
        }

    S.sum(pgc);
    radout = S.wet(radlev,p->A244);

        if(radout)
        raddu = S.velocity(p,radlev) - S.velocity();
    }

    GCSL4LOOP
    {
    bc_face f;

    f.i  = i = p->gcbsl4[n][0];
    f.j  = j = p->gcbsl4[n][1];
    f.cs = p->gcbsl4[n][3];
    const int bc = p->gcbsl4[n][4];

        if(p->j_dir==0 && (f.cs==2 || f.cs==3))
        continue;

        // face of the entry: reset (a boundary face is not in SLICELOOP1/2)
        if(f.cs==1) {f.fi=i-1; f.fj=j; f.gi=i-1; f.gj=j; f.s= 1.0; f.dxp=p->DXP[IM1]; f.dxn=p->DXN[IP]; f.ds=p->DYN[JP];}
        if(f.cs==4) {f.fi=i;   f.fj=j; f.gi=i+1; f.gj=j; f.s=-1.0; f.dxp=p->DXP[IP];  f.dxn=p->DXN[IP]; f.ds=p->DYN[JP];}
        if(f.cs==3) {f.fi=i; f.fj=j-1; f.gi=i; f.gj=j-1; f.s= 1.0; f.dxp=p->DYP[JM1]; f.dxn=p->DYN[JP]; f.ds=p->DXN[IP];}
        if(f.cs==2) {f.fi=i; f.fj=j;   f.gi=i; f.gj=j+1; f.s=-1.0; f.dxp=p->DYP[JP];  f.dxn=p->DYN[JP]; f.ds=p->DXN[IP];}

        const bool xf = (f.cs==1 || f.cs==4);

        // curvilinear grid: the normal distance of the centres, the face length, the cell width across it, the
        // unit normal towards +i / +j
        double fnx = xf ? 1.0 : 0.0, fny = xf ? 0.0 : 1.0;
        if(p->geo_curv==1)
        {
        const int dir = xf ? 1 : 2;
        f.dxp = fdn(p,dir,f.fi,f.fj);
        f.ds = flen(p,dir,f.fi,f.fj);
        f.dxn = carea(p,i,j)/MAX(f.ds,1.0e-20);
        fnorm(p,dir,f.fi,f.fj,fnx,fny);
        }
        f.nx = fnx;
        f.ny = fny;

        // the velocity normal to the face of a cell
        auto unorm = [&](int a, int c) { return p->geo_curv==1 ? b->U(a,c)*fnx + b->V(a,c)*fny : (xf ? b->U(a,c) : b->V(a,c)); };

        slice &Hf  = xf ? (slice&)Hx  : (slice&)Hy;
        slice &alf = xf ? (slice&)alx : (slice&)aly;
        slice &af  = xf ? (slice&)ax  : (slice&)ay;
        slice &kf  = xf ? (slice&)kx  : (slice&)ky;
        slice &qEf = xf ? (slice&)qxE : (slice&)qyE;
        slice &gf  = xf ? (slice&)gx0 : (slice&)gy0;
        slice &qf  = xf ? (slice&)qx  : (slice&)qy;

        Hf(f.fi,f.fj) = 0.0;
        alf(f.fi,f.fj) = 1.0;
        af(f.fi,f.fj) = 0.0;
        kf(f.fi,f.fj) = 0.0;
        qEf(f.fi,f.fj) = 0.0;
        gf(f.fi,f.fj) = 0.0;

        // boundary type (open: an edge of B 520; the face of a solid inside the grid that faces the same way is a wall)
        const bool open = open_edge(p,f.cs,bc,i,j);
        f.type = 0;
        f.section = false;
        f.out = (bc==2 || bc==7 || bc==8);

        if(open && method[f.cs]>0)
        {
        if(method[f.cs]==3) f.type = bc_riemann;
        if(method[f.cs]==4) f.type = bc_flather;
        if(method[f.cs]==5) f.type = bc_level;
        if(method[f.cs]==6) f.type = bc_flux;
        }

        else
        if((bc==1 || bc==6) && inflow_open==1)
        {
        f.type = (p->B98==4 && p->B90>0) ? bc_flather : bc_flux;
        f.section = (f.type==bc_flux);
        }

        else
        if((bc==2 || bc==7 || bc==8) && outflow_open==1)
        f.type = ((p->F50==2 || p->F50==3) && p->B99<3) ? bc_level : bc_riemann;

        // patch in- and outlets (B 411-422 on B 440-442): the ghost cells hold the patch state, as for the explicit
        // step (patchBC_2D::patchBC_ioflow2D velocities of the inlets, patchBC_waterlevel2D water levels in etaB);
        //  inlet (B 411, 414, 415, 421): discharge of the ghost velocity
        //  outlet with a water level (B 413, 422): Dirichlet level
        //  outlet without a level: free outflow (Riemann invariant of the zero-gradient ghost state)
        else
        if(patch_bc(bc))
        f.type = patch_inlet(bc) ? bc_flux : (patch_fsf(bc) ? bc_level : bc_riemann);

        // free outfall: F 50 2/3 with the level of the outflow (etaB of the ghost cell, waterlevel2D) at or below the
        // bed of the boundary cell (F 62 at the brink). A level there empties the cell and closes the face (a dry boundary
        // cell; without REEF3D::HYDRO no outflow at all), and supercritical flow arriving at it jumps and ponds; the face
        // takes the discharge over the brink instead (si_outfall), linearised in eta^{n+1} as a radiating face
        // (q_in = A - B eta^{n+1}): implicit, as the time step of the SI step is not limited by the gravity waves
        // Not with subgrid bathymetry (A 237 1): the bed of the cell is a mean there, a bank in the cell would turn the
        // outlet of a river into an outfall. Its level face works with the area of the raster
        const bool fall = f.type==bc_level && b->sg==nullptr && !patch_bc(bc) && etaB(f.gi,f.gj) + b->depth(i,j) <= p->A244;

        if(fall)
        f.type = bc_riemann;

        const bool rad = radout && f.type==bc_level && f.out && !patch_bc(bc) && !open;

        if(rad)
        f.type = bc_riemann;

        // B 98 4: generating-absorbing inflow (Flather with the wave of the ghost cell, sflow_momentum_SI::si_begin)
        const bool wgen = !(open && method[f.cs]>0) && (bc==1 || bc==6) && inflow_open==1 && p->B98==4 && p->B90>0;

        // wall: the face stays closed
        if(f.type==0)
        {
        qf(f.fi,f.fj) = 0.0;
        continue;
        }

        // interior and ghost state of t^n
        const double hi = WL0(i,j);
        const double etai = eta0(i,j);
        const double uni = f.s*unorm(i,j);
        const double ung = rad ? uni - raddu : f.s*unorm(f.gi,f.gj);
        const double hg = rad ? radlev - b->bed(i,j) : MAX((patch_bc(bc) ? etaB(f.gi,f.gj) : b->eta(f.gi,f.gj)) + b->depth(f.gi,f.gj), 0.0);

        f.qin = 0.0;
        f.A = 0.0;
        f.B = 0.0;

        // a dry boundary cell: only an inflowing discharge. REEF3D::HYDRO (R 10, R 40): dry by the water column
        // of the step; the outflow cell takes the level of the outflow in sflow_eta::depth_update, and with a level at
        // or below the bed (a free outfall of rain-on-grid) its wet flag is that of the film, not of its water
        // A water level at the edge above the bed of the cell floods it (a river, a surge that rises over dry land)
        // subgrid bathymetry: a dry boundary face of a Riemann or Flather edge is flooded by the level behind it as well
        if(b->sg!=nullptr && (f.type==bc_riemann || f.type==bc_flather) && open && method[f.cs]>0)
        {
        const int dir = xf ? 1 : 2;

            if((p->wet[IJ]==0 || b->sg->area(dir,f.fi,f.fj,etai)<=p->A244*b->sg->fshare(dir,f.fi,f.fj,etai)) && etaB(f.gi,f.gj)-b->sg->face_bot(dir,f.fi,f.fj)>p->A244)
            f.type = bc_level;
        }

        const bool flood = f.type==bc_level && etaB(f.gi,f.gj) - (b->sg!=nullptr ? b->sg->face_bot(xf ? 1 : 2,f.fi,f.fj) : -b->depth(i,j)) > p->A244;

        if(flood)
        b->edgewet.push_back(IJ);

        if((b->sg!=nullptr ? p->wet[IJ]==0 : (hydro_sflow::wetting(p) ? hi<=p->A244 : (p->wet[IJ]==0 || hi<=p->A244))) && f.type!=bc_flux && !flood)
        {
        qf(f.fi,f.fj) = 0.0;
        bco.push_back(f);
        continue;
        }

        if(fall)
        {
        double dq;
        const double qo = si_outfall(g,hi,-uni,p->A244,dq);

        // q_out = qo + dq (eta^{n+1} - eta^n), inward q_in = -q_out
        f.B = dq;
        f.A = -qo + dq*etai;

            if(!qini)
            qf(f.fi,f.fj) = -f.s*qo;
        }

        else
        if(f.type==bc_flux)
        {
        f.qin = ung*(hg>p->A244 ? hg : hi);

        // subgrid bathymetry (A 237 1): the depth the discharge was shared with (ioflow_f::Qin2D)
        if(b->sg!=nullptr)
        f.qin = ung*(open && method[f.cs]>0 ? hi : b->hp(f.gi,f.gj));     // a discharge edge (B 520 6): the volume

            if(!qini)
            qf(f.fi,f.fj) = f.s*f.qin;
        }

        // Riemann and Flather edges: the depth of the cell; subgrid bathymetry (A 237 1): the area of the boundary face per
        // width (hb), the depth of its wet part for the wave speed, the share of the width that is wet (sb)
        double hb = hi, hc = hi, sb = 1.0;

        if(b->sg!=nullptr && (f.type==bc_riemann || f.type==bc_flather))
        {
        const int dir = xf ? 1 : 2;
        hb = b->sg->area(dir,f.fi,f.fj,etai);
        sb = b->sg->fshare(dir,f.fi,f.fj,etai);

            if(hb<=p->A244*sb || sb<=0.0)
            {
            qf(f.fi,f.fj) = 0.0;
            bco.push_back(f);
            continue;
            }

        hc = hb/sb;
        }

        if(f.type==bc_riemann && !fall)
        {
        const double ci = sqrt(g*hc);
        const double R = ung + 2.0*sqrt(g*MAX(b->sg!=nullptr ? hc + b->eta(f.gi,f.gj) - etai : hg,1.0e-6));

        f.B = sb*MAX(3.0*ci - R, 0.0);
        f.A = hb*(R - 2.0*ci) + f.B*etai;

            if(!qini)
            qf(f.fi,f.fj) = f.s*hb*uni;
        }

        if(f.type==bc_flather && wgen)
        {
        // q_in = q_w + c (eta_w - eta^{n+1}): the wave (eta_w, u_w depth averaged) comes in, the reflected wave leaves
        const double etaw = b->eta(f.gi,f.gj);
        f.B = sqrt(g*hi);
        f.A = ung*(hg>p->A244 ? hg : hi) + f.B*etaw;

            if(!qini)
            qf(f.fi,f.fj) = f.s*hi*uni;
        }

        else
        if(f.type==bc_flather)
        {
        f.B = sb*sqrt(g*hc);
        f.A = hb*(ung + sqrt(g/hc)*etai);

            if(!qini)
            qf(f.fi,f.fj) = f.s*hb*uni;
        }

        if(f.type==bc_level)
        {
        const double etab = etaB(f.gi,f.gj);

        df = 0.5*(b->depth(i,j) + b->depth(f.gi,f.gj));

        if(!qini)
        qf(f.fi,f.fj) = p->geo_curv==1 ? UH0(i,j)*fnx + VH0(i,j)*fny : (xf ? UH0(i,j) : VH0(i,j));

        // eta upwind of the face discharge (inward: the boundary value)
        const double qin_n = f.s*qf(f.fi,f.fj);

        if(qin_n>1.0e-12)
        eu = etab;

        else
        if(qin_n<-1.0e-12)
        eu = etai;

        else
        eu = MAX(etab,etai);

        h = eu + df;

        // subgrid bathymetry (A 237 1): the area of the boundary face
        if(b->sg!=nullptr)
        h = b->sg->area(xf ? 1 : 2,f.fi,f.fj,eu);

            if(b->sg!=nullptr ? eu-b->sg->face_bot(xf ? 1 : 2,f.fi,f.fj)<=p->A244 : h<=p->A244)
            {
            qf(f.fi,f.fj) = 0.0;
            bco.push_back(f);
            continue;
            }

        Hf(f.fi,f.fj) = h;

            if(p->A218==1)
            {
            manning = pow(0.5*(b->ks(i,j) + b->ks(f.gi,f.gj)),1.0/6.0)/20.0;
            cf = manning*manning*g/pow(h,1.0/3.0);
            u = qf(f.fi,f.fj)/h;
            const double uw2 = b->wave!=nullptr ? b->wave->friction_speed2(i,j,b->wave->stokes_ramp(p)) : 0.0;     // waves (friction)
            alf(f.fi,f.fj) = 1.0/(1.0 + dt*cf*(uw2>0.0 ? sqrt(u*u + uw2) : fabs(u))/h);

                const double ut = p->geo_curv==1 ? b->V(i,j)*fnx - b->U(i,j)*fny : (xf ? b->V(i,j) : b->U(i,j));

                if(b->sg!=nullptr)
                alf(f.fi,f.fj) = sub_alpha(p,manning,h,b->sg->fconvey(xf ? 1 : 2,f.fi,f.fj,eu),xf ? fxU(f.fi,f.fj) : fyU(f.fi,f.fj),
                                           f.s*(etai - etab)/f.dxp,uw2>0.0 ? sqrt(ut*ut + uw2) : ut,0.0);
            }

        // the boundary value for the face gradients of t^n and t^{n+1} (held over the step)
        etaI(f.gi,f.gj) = etab;

        // face gradient in the face direction: (right - left)/dxp
        gf(f.fi,f.fj) = f.s*(etai - etab)/f.dxp;
        }

    bcf.push_back(f);
    }

    if(b->sg!=nullptr && p->B60>0 && p->B62==1)
    sub_inflow(p,b,pgc);
}

void sflow_momentum_SI::sub_inflow(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // subgrid bathymetry (A 237 1), inflow by conveyance (B 62 1): the discharge of the section shared with the conveyance of
    // its faces at one level, the mean of the section. With the level of each cell (ioflow_f::Qin2D) a cell that stands
    // higher gets more water and rises further: a cross wave of 65 s and 0.8 m grew in a river of 300 m on cells of 20 m,
    // which the subgrid step does not damp
    double Q = 0.0, A = 0.0, E = 0.0, K = 0.0;

    for(const bc_face &f : bcf)
    if(f.section)
    {
        const double a = f.ds*b->sg->area((f.cs==1 || f.cs==4) ? 1 : 2,f.fi,f.fj,eta0(f.i,f.j));
        Q += f.ds*f.qin;
        A += a;
        E += a*eta0(f.i,f.j);
    }

    Q = pgc->globalsum(Q);
    A = pgc->globalsum(A);
    E = pgc->globalsum(E)/MAX(A,1.0e-20);

    if(A<1.0e-12)
    return;

    for(const bc_face &f : bcf)
    if(f.section)
    K += f.ds*b->sg->fconvey((f.cs==1 || f.cs==4) ? 1 : 2,f.fi,f.fj,E);

    K = pgc->globalsum(K);

    if(K<1.0e-12)
    return;

    for(bc_face &f : bcf)
    if(f.section)
    {
        const bool xf = (f.cs==1 || f.cs==4);
        f.qin = Q/K*b->sg->fconvey(xf ? 1 : 2,f.fi,f.fj,E);

        if(!qini)
        (xf ? (slice&)qx : (slice&)qy)(f.fi,f.fj) = f.s*f.qin;
    }
}

void sflow_momentum_SI::stage_vel(lexer *p, fdm2D *b, ghostcell *pgc, slice &UHs, slice &VHs)
{
    // stage velocities on the depth of t^n; below the depth A 232 desingularised (Kurganov and
    // Petrova 2007): u = sqrt(2) h (uh)/sqrt(h^4 + max(h^4, h_v^4)), continuous at h_v, u -> 0 with h.
    // A cell that is just wetting (h of a few mm) receives the momentum of its deep neighbours with
    // the inflow, but its depth is that of t^n: (uh)/h gives hundreds of m/s within the stages, carried
    // into the face predictor of the next faces
    const double hv4 = p->A232*p->A232*p->A232*p->A232;

    // (the sweeps of this function run over the arrays of the slices, in the order of SLICELOOP4)
    const int nj = p->jmax;
    const int *const flag = p->flagslice4, *const wet = p->wet;
    double *const U = b->U.V, *const V = b->V.V, *const W = b->W.V;
    double *const uhs = UHs.V, *const vhs = VHs.V;
    const double *const wl0 = WL0.V, *const wlq = WLq.V, *const wlh = WLh.V, *const au = acU.V, *const av = acV.V;
    const double *const fw = fwc.V, *const hf = hst.V;
    const double a232 = p->A232, a244 = p->A244, dt = p->dt;
    const bool fst = (fts>0.0);    // A 236 1: the fast cells on their stage state
    const bool sub = (b->sg!=nullptr);
    
    for(int ii=0; ii<p->knox; ++ii)
    {
    const int q0 = (ii - p->imin)*nj - p->jmin;
    
        for(int q=q0; q<q0+p->knoy; ++q)
        if(flag[q]>0)
        {
            // subgrid bathymetry (A 237 1): the velocities of t^n from the faces (cell_update_sub)
            if(sub)
            {
            }

            else
            if(wet[q]==1 && wl0[q]>a244)
            {
                // a later stage of A 210 12/13 (stc > 0): the momentum with the acceleration of the gravity term at t^n
                // (stage_accel) up to the time of the stage, on the depth of that time; thin water (the depth of the stage
                // or of t^n below A 232) as before
                // a later stage in fast flow (A 236 1): the momentum with the acceleration of gravity and bed friction at
                // t^n up to the time of the stage, on the depth of that time (fast_depth)
                if(fst && fw[q]>0.0)
                {
                const double wa = stc>0.0 ? 1.0 : fw[q];
                U[q] = (uhs[q] + wa*fts*dt*au[q])/hf[q];
                V[q] = (vhs[q] + wa*fts*dt*av[q])/hf[q]*p->y_dir;
                }

                else
                if(stc>0.0 && wl0[q]>=a232 && (stc>0.75 ? wlq[q] : wlh[q])>=a232)
                {
                const double hs = stc>0.75 ? wlq[q] : wlh[q];
                U[q] = (uhs[q] + stc*dt*au[q])/hs;
                V[q] = (vhs[q] + stc*dt*av[q])/hs*p->y_dir;
                }

                else
                if(wl0[q]>=a232)
                {
                U[q] = uhs[q]/wl0[q];
                V[q] = vhs[q]/wl0[q]*p->y_dir;
                }
                
                else
                {
                const double h = wl0[q];
                const double r = sqrt(2.0)*h/sqrt(h*h*h*h + hv4);
                U[q] = r*uhs[q];
                V[q] = r*vhs[q]*p->y_dir;
                }
            }
            
            else
            {
            U[q] = 0.0;
            V[q] = 0.0;
            }
        
        W[q] = 0.0;
        }
    }

    // MPI and boundary ghost cells of U, V and UH, VH
    // the interior is kept: the ghost cells of a wall reach three cells into a solid
    // (sflow_momentum_func::mirror, ::ghostcells), into the fluid behind a thin solid
    double *const tu = tU.V, *const tv = tV.V, *const tuh = tUH.V, *const tvh = tVH.V;
    
    for(int ii=0; ii<p->knox; ++ii)
    {
    const int q0 = (ii - p->imin)*nj - p->jmin;
    
        for(int q=q0; q<q0+p->knoy; ++q)
        if(flag[q]>0)
        {
        tu[q] = U[q];
        tv[q] = V[q];
        tuh[q] = uhs[q];
        tvh[q] = vhs[q];
        }
    }

    ghostcells(p,b,pgc,UHs,VHs,WHz,b->WL);

    double *const wl = b->WL.V;
    
    for(int ii=0; ii<p->knox; ++ii)
    {
    const int q0 = (ii - p->imin)*nj - p->jmin;
    
        for(int q=q0; q<q0+p->knoy; ++q)
        if(flag[q]>0)
        {
        U[q] = tu[q];
        V[q] = tv[q];
        uhs[q] = tuh[q];
        vhs[q] = tvh[q];
        wl[q] = wl0[q];
        }
    }
}

void sflow_momentum_SI::stage_rhs(lexer *p, fdm2D *b, ghostcell *pgc, slice &UHs, slice &VHs, slice &UHo, slice &VHo, double a)
{
    const double alpha = 1.0-a;

    clearrhs(p,b);

    // A 236 1: the face discharges of the stage in fast flow (q^n elsewhere)
    if(fts>0.0)
    fast_discharge(p,b,pgc,UHs,VHs);

    // advection with the face discharges of t^n (subgrid bathymetry: on the faces, sub_velocity)
    if(b->sg==nullptr)
    advection(p,b,pgc);

    // the sources of the stage (FSx, FSy) for the wall sides of cell_update (SSP-RK: those of the last stage)
    SLICELOOP4
    {
    FSx(i,j) = b->F(i,j);
    FSy(i,j) = b->G(i,j);
    }

    // subgrid bathymetry (A 237 1): the wind acts on the water surface of a cell, not on its dry part; the wave force goes
    // to the faces (sub_wave)
    if(b->sg!=nullptr)
    {
        SLICELOOP4
        wshare(i,j) = b->sg->share(i,j,eta0(i,j));

        if(b->wave!=nullptr)
        b->wave->sub_source(p,b,fwx,fwy);
    }

    // sources and diffusion (as the explicit stage, without gravity and bed friction; the ship pressure X 10 3 with
    // the gravity term, si_assemble and cell_update)
    prheo->u_source(p,b,b->U,b->V,WL0);
    if(b->slide!=nullptr)
    b->slide->u_source(p,b,b->U,b->V,WL0);
    if(pmet!=nullptr)
    pmet->source_sflow(p,pgc,b->F,0,WL0,UHs,VHs,b->sg!=nullptr ? &wshare : nullptr);
    if(b->wave!=nullptr)
    b->wave->u_source(p,b);
    if(b->ice!=nullptr)
    b->ice->drag(p,b,0,b->F);
    // S 98: the dispersion of the main-flow momentum by the spiral flow (sflow_momentum_func::spiral_source)
    if(p->S98>0.0)
    spiral_source(p,b,pgc,WL0,0);
    p6dof->sflow_hull_friction(p,b,0);
    irhs(p,b);

    SLICELOOP4
    FSx(i,j) = b->F(i,j) - FSx(i,j);

	pdiff->diff_u(p,b,pgc,psolv,UHDIFF,UHs,b->U,b->V,WL0,alpha);

    if(p->j_dir==1)
    {
    prheo->v_source(p,b,b->U,b->V,WL0);
    if(b->slide!=nullptr)
    b->slide->v_source(p,b,b->U,b->V,WL0);
    if(pmet!=nullptr)
    pmet->source_sflow(p,pgc,b->G,1,WL0,UHs,VHs,b->sg!=nullptr ? &wshare : nullptr);
    if(b->wave!=nullptr)
    b->wave->v_source(p,b);
    if(b->ice!=nullptr)
    b->ice->drag(p,b,1,b->G);
    if(p->S98>0.0)
    spiral_source(p,b,pgc,WL0,1);
    p6dof->sflow_hull_friction(p,b,1);
    jrhs(p,b);

        SLICELOOP4
        FSy(i,j) = b->G(i,j) - FSy(i,j);
    }

    else
    SLICELOOP4
    FSy(i,j) = 0.0;
    pdiff->diff_v(p,b,pgc,psolv,VHDIFF,VHs,b->U,b->V,WL0,alpha);

    {
    const int nj = p->jmax;
    const int *const flag = p->flagslice4, *const wet = p->wet;
    const double *const uh0 = UH0.V, *const vh0 = VH0.V, *const ud = UHDIFF.V, *const vd = VHDIFF.V;
    const double *const F = b->F.V, *const G = b->G.V;
    double *const uo = UHo.V, *const vo = VHo.V;
    const double dt = p->dt;
    
    for(int ii=0; ii<p->knox; ++ii)
    {
    const int q0 = (ii - p->imin)*nj - p->jmin;
    
        for(int q=q0; q<q0+p->knoy; ++q)
        if(flag[q]>0)
        {
            if(wet[q]==1)
            {
            uo[q] = a*uh0[q] + alpha*(ud[q] + dt*F[q]);
            vo[q] = (a*vh0[q] + alpha*(vd[q] + dt*G[q]))*p->y_dir;
            }
            
            else
            {
            uo[q] = 0.0;
            vo[q] = 0.0;
            }
        }
    }
    }
}

void sflow_momentum_SI::advection(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // conservative advection of UH, VH with the face discharges of t^n (the time levels of nh_levels: extrapolated to
    // t^{n+1/2}), velocities upwind of the face discharge (reconstructed, A 211; A 210 11: the BCG face values); no
    // gravity wave speed in the dissipation: the Courant number of the flow alone limits the time step
    // the SSP-RK predictors of A 210 12/13: q^n in all stages (with the discharge extrapolated to t^{n+1/2}, and the
    // lagged acceleration of the step before in the stage velocities, steady uniform river flow kept a standing
    // oscillation of +-0.1 m with theta 0.55; stage_accel)
    // A 236 1: a later stage with the discharge of the stage in fast flow (fast_discharge; q^n in the other faces)
    const bool qrk = (tl12 && !onestep);
    const bool qfs = (fast && fts>0.0);
    slice &qa = qfs ? (slice&)qxs : ((tlev && !qrk) ? (slice&)qxa : (slice&)qxn);
    slice &qb = qfs ? (slice&)qys : ((tlev && !qrk) ? (slice&)qya : (slice&)qyn);

    if(onestep)
    advection_bcg(p,b,pgc,qa,qb);

    else
    {
        precon->reconstruct_x(p, pgc, b, b->U, b->Us, b->Un);

        if(p->j_dir==1)
        {
        precon->reconstruct_x(p, pgc, b, b->V, b->Vs, b->Vn);
        precon->reconstruct_y(p, pgc, b, b->U, b->Ue, b->Uw);
        precon->reconstruct_y(p, pgc, b, b->V, b->Ve, b->Vw);
        }

        {
        const int nj = p->jmax;
        const bool jd = (p->j_dir==1);
        const int *const flag1 = p->flagslice1, *const flag2 = p->flagslice2;
        const double *const qx = qa.V, *const qy = qb.V;
        const double *const Us = b->Us.V, *const Un = b->Un.V, *const Vs = b->Vs.V, *const Vn = b->Vn.V;
        const double *const Ue = b->Ue.V, *const Uw = b->Uw.V, *const Ve = b->Ve.V, *const Vw = b->Vw.V;
        double *const fxu = fxU.V, *const fxv = fxV.V, *const fyu = fyU.V, *const fyv = fyV.V;
        const int ie = p->knox - p->ulast;
        const int je = p->knoy - p->vlast;
        
        for(int ii=0; ii<p->knox; ++ii)
        {
        const int q0 = (ii - p->imin)*nj - p->jmin;
        
            if(ii<ie)
            for(int q=q0; q<q0+p->knoy; ++q)
            if(flag1[q]>0)
            {
            const double qf = qx[q];
            
            fxu[q] = qf>=0.0 ? qf*Us[q] : qf*Un[q];
            fxv[q] = jd ? (qf>=0.0 ? qf*Vs[q] : qf*Vn[q]) : 0.0;
            }
            
            if(jd)
            for(int q=q0; q<q0+je; ++q)
            if(flag2[q]>0)
            {
            const double qf = qy[q];
            
            fyu[q] = qf>=0.0 ? qf*Ue[q] : qf*Uw[q];
            fyv[q] = qf>=0.0 ? qf*Ve[q] : qf*Vw[q];
            }
        }
        }
    }

    // hydraulic jumps: the exchange of momentum along them
    if(jmp)
    jump_exchange(p,b);

    exchange1(p,pgc,fxU);
    exchange1(p,pgc,fxV);
    exchange2(p,pgc,fyU);
    exchange2(p,pgc,fyV);

    // open boundary faces: first-order upwind, inflow with the ghost velocities
    for(const bc_face &f : bcf)
    {
    i=f.i;
    j=f.j;

        const bool xf = (f.cs==1 || f.cs==4);
        const double q = xf ? qxn(f.fi,f.fj) : qyn(f.fi,f.fj);
        const bool in = f.s*q>0.0;
        const double uu = in ? b->U(f.gi,f.gj) : b->U(i,j);
        const double vv = (in ? b->V(f.gi,f.gj) : b->V(i,j))*p->y_dir;

        if(xf)
        {
        fxU(f.fi,f.fj) = q*uu;
        fxV(f.fi,f.fj) = q*vv;
        }

        else
        {
        fyU(f.fi,f.fj) = q*uu;
        fyV(f.fi,f.fj) = q*vv;
        }
    }

    // mesh refinement: the coarse faces next to a finer patch take the fine fluxes, a patch records its box faces
    if(fhook)
    fhook(p,fxU,fxV,fyU,fyV);

    if(p->geo_curv==1)
    {
        SLICELOOP4
        WETDRY
        {
        b->F(i,j) -= div(p,fxU,fyU);
        b->G(i,j) -= div(p,fxV,fyV);
        }
        return;
    }

    {
    const int nj = p->jmax;
    const bool jd = (p->j_dir==1);
    const int *const flag = p->flagslice4, *const wet = p->wet;
    const double *const fxu = fxU.V, *const fxv = fxV.V, *const fyu = fyU.V, *const fyv = fyV.V;
    double *const F = b->F.V, *const G = b->G.V;
    
    for(int ii=0; ii<p->knox; ++ii)
    {
    const int q0 = (ii - p->imin)*nj - p->jmin;
    const double dxn = p->DXN[ii+marge];
    
        for(int jj=0; jj<p->knoy; ++jj)
        {
        const int q = q0 + jj;
        
        if(flag[q]>0 && wet[q]==1)
        {
        F[q] -= (fxu[q] - fxu[q-nj])/dxn;
        
            if(jd)
            {
            const double dyn = p->DYN[jj+marge];
            
            F[q] -= (fyu[q] - fyu[q-1])/dyn;
            
            G[q] -= (fxv[q] - fxv[q-nj])/dxn
                  + (fyv[q] - fyv[q-1])/dyn;
            }
        }
        }
    }
    }
}

void sflow_momentum_SI::wall_sides(lexer *p)
{
    // A 210 11: the sides of the cells with an open boundary face (iowave, ioflow; also those closed for the step), as
    // bits: 1 x-, 2 x+, 4 y-, 8 y+ (bc_face cs: 1 x-, 4 x+, 3 y-, 2 y+); wall() tells the other sides towards a solid
    // or the outside of the domain
    SLICELOOP4
    bcS(i,j) = 0.0;

    auto mark = [&](const bc_face &f)
    {
        const int bit = f.cs==1 ? 1 : (f.cs==4 ? 2 : (f.cs==3 ? 4 : 8));
        bcS(f.i,f.j) = double(int(bcS(f.i,f.j)) | bit);
    };

    for(const bc_face &f : bcf)
    mark(f);

    for(const bc_face &f : bco)
    mark(f);
}

double sflow_momentum_SI::wall(lexer *p, int ii, int jj, int side)
{
    // 1.0 if the side of cell (ii,jj) (1 x-, 2 x+, 3 y-, 4 y+) faces a solid or the outside of the domain and no open
    // boundary (wall_sides of the step)
    // A 210 11, and A 210 12/13 with the second-order time levels (tl12): the wall sides; 0 otherwise
    if(!(onestep || tl12))
    return 0.0;

    const int ai = side==1 ? ii-1 : (side==2 ? ii+1 : ii);
    const int aj = side==3 ? jj-1 : (side==4 ? jj+1 : jj);
    const int bit = side==1 ? 1 : (side==2 ? 2 : (side==3 ? 4 : 8));

    // A 221 2: dry land next to a deep cell (drywall_cells)
    if(dwC(ii,jj)>0.5 && sflow_drywall::dry(p,ai,aj))
    return 1.0;

    if(p->flagslice4[(ai-p->imin)*p->jmax + (aj-p->jmin)]>=0)
    return 0.0;

    return (int(bcS(ii,jj)) & bit) ? 0.0 : 1.0;
}

void sflow_momentum_SI::src_setup(lexer *p, ghostcell *pgc, sflow_structures *bs)
{
    // the cells the slopes may use: 1 wet fluid cells, 0 others, -1 no fluid cell (the edge of the grid, solids) (MPI: from the neighbouring ranks, flagslice4 marks only the first
    // ghost column of a rank boundary)
    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    {
    const int q = (ii-p->imin)*p->jmax + (jj-p->jmin);
    bcA(ii,jj) = p->flagslice4[q]<=0 ? -1.0 : ((p->wet[q]==1 && WL0(ii,jj)>p->A244) ? 1.0 : 0.0);
    }

    exchange4(p,pgc,bcA);
    pstruc = bs;

    // the open sides of the cells (wall)
    wall_sides(p);

    // eta^n of the source term and the non-hydrostatic increment of the step before in the cells of the neighbouring
    // ranks (si_begin copies the interior)
    exchange4(p,pgc,eta0);

    if(nh)
    {
    exchange4(p,pgc,dNx);
    exchange4(p,pgc,dNy);
    }
}

bool sflow_momentum_SI::src_ok(int a, int c, int sd)
{
    // the neighbour (a,c) of a cell on its side sd (1 x-, 2 x+, 3 y-, 4 y+): not behind a hydraulic structure (A 238 1)
    if(pstruc!=nullptr)
    {
    const int ac = sd==1 ? a+1 : (sd==2 ? a-1 : a), cc = sd==3 ? c+1 : (sd==4 ? c-1 : c);

        if(pstruc->side(ac,cc,sd))
        return false;
    }

    return bcA(a,c)>0.5;
}

bool sflow_momentum_SI::src_ok(int a, int c)
{
    return bcA(a,c)>0.5;
}

double sflow_momentum_SI::src_lev(int a, int c)
{
    // X 10 3: eta^n has the hollow of the ship at t^n, so its pressure of t^n belongs to it. With the pressure of the step
    // (n+theta, sps) the two did not balance at the bow and the stern of a moving ship: 0.05 m over a cell where it moves a
    // cell in a step, an acceleration above g in the velocities of the predictor, a jet of one row of cells below the hull
    return eta0(a,c) + (ship ? spn(a,c) : 0.0) + (hull ? he0(a,c) : 0.0);
}

double sflow_momentum_SI::fall(lexer *p, int a, int c, int an, int cn, int ao, int co)
{
    // REEF3D::HYDRO rain and point sources (R 10, R 40, R 100 2): water that falls over the bed step of a face into the
    // cell (a,c), the level of the cell at or below the bed of the neighbour (an,cn): a roof, a quay or a bank above a
    // pool. The step is a wall for the pool below: the drop times the depth of the whole pool (cell_update) is no force
    // on it. It pushed the pool away from the wall (a plane with rain 4 m above a pool of 1 m: 0.2 - 0.3 m lower at the
    // wall) and made it slosh, up to 0.7 m with small steps. On a slope the level of the neighbour (ao,co) on the other
    // side lies below the bed of the cell and the drop is the slope that drives the sheet: 1; 0 where the other side
    // stands as high as the cell; linear in between. Levels of t^n
    if(!fallb)
    return 1.0;

    auto dep = [&](int ii, int jj) { return WL0(ii,jj) - eta0(ii,jj); };

    const double h = WL0(a,c);

    if(h<=p->A244 || eta0(a,c) + dep(an,cn) > 0.0)
    return 1.0;

    // a closed side holds the water like a wall
    if(p->flagslice4[(ao-p->imin)*p->jmax + co-p->jmin]<=0)
    return 0.0;

    return 1.0 - MIN(MAX((eta0(ao,co) + dep(a,c))/h,0.0),1.0);
}

double sflow_momentum_SI::fall_lev(lexer *p, int a, int c, int an, int cn, int ao, int co)
{
    // the level of the neighbour (an,cn) as the gravity term of the cell (a,c) takes it (fall)
    const double f = fall(p,a,c,an,cn,ao,co);
    const double ln = src_lev(an,cn);

    if(f==1.0)
    return ln;

    const double l0 = src_lev(a,c);
    return l0 + f*(ln - l0);
}

double sflow_momentum_SI::src_nh(lexer *p, int dir, int a, int c)
{
    // the non-hydrostatic part of the source term of the cell for U (dir 1) or V (dir 2)
    if(!nh || WL0(a,c)<=p->A244)
    return 0.0;

    return (dir==1 ? dNx(a,c) : dNy(a,c))/(WL0(a,c)*MAX(p->dt_old,1.0e-20));
}

double sflow_momentum_SI::src_nlev(lexer *p, int a, int c, int sd)
{
    // the level of the neighbour of cell (a,c) on side sd (1 x-, 2 x+, 3 y-, 4 y+) for the gradient: its own if the
    // slopes may use it, mirrored at a wall, extrapolated through the cell from the other side towards a dry cell
    // (one-sided), the level of the cell if neither side is open
    const int an = sd==1 ? a-1 : (sd==2 ? a+1 : a), cn = sd==3 ? c-1 : (sd==4 ? c+1 : c);
    const int ao = sd==1 ? a+1 : (sd==2 ? a-1 : a), co = sd==3 ? c+1 : (sd==4 ? c-1 : c);
    const int so = sd==1 ? 2 : (sd==2 ? 1 : (sd==3 ? 4 : 3));

    if(src_ok(an,cn,sd))
    return fall_lev(p,a,c,an,cn,ao,co);

    if(wall(p,a,c,sd)>0.5)
    return src_lev(a,c);

    if(src_ok(ao,co,so) || wall(p,a,c,so)>0.5)
    return 2.0*src_lev(a,c) - (src_ok(ao,co,so) ? src_lev(ao,co) : src_lev(a,c));

    return src_lev(a,c);
}

double sflow_momentum_SI::src_cell(lexer *p, int dir, int a, int c)
{
    // the source term of the cell for U (dir 1) or V (dir 2) at t^n: S = -g grad(eta^n) (with the ship pressure level
    // of the step, X 10 3; a wall side with the level mirrored, one-sided next to dry cells) plus the non-hydrostatic
    // increment of the cell momentum of the step before over H dt (after src_setup)
    const double s = src_nh(p,dir,a,c);

    if(p->geo_curv==1)
    {
    double gx,gy;
    sflow_curv::grad5(p,a,c,src_nlev(p,a,c,2),src_nlev(p,a,c,1),src_nlev(p,a,c,4),src_nlev(p,a,c,3),gx,gy);
    return s - g*(dir==1 ? gx : gy);
    }

    // a wall side counts with the mirrored level (as cell_update)
    const double w1 = wall(p,a,c,dir==1 ? 1 : 3), w2 = wall(p,a,c,dir==1 ? 2 : 4);

    if(dir==1)
    {
    const bool oe = src_ok(a+1,c,2), ow = src_ok(a-1,c,1), me = oe || w2>0.5, mw = ow || w1>0.5;
    const double le = oe ? fall_lev(p,a,c,a+1,c,a-1,c) : src_lev(a,c), lw = ow ? fall_lev(p,a,c,a-1,c,a+1,c) : src_lev(a,c);
    if(me && mw) return s - g*(le - lw)/(p->DXP[a-1+marge] + p->DXP[a+marge]);
    if(oe) return s - g*(le - src_lev(a,c))/p->DXP[a+marge];
    if(ow) return s - g*(src_lev(a,c) - lw)/p->DXP[a-1+marge];
    return s;
    }

    const bool on = src_ok(a,c+1,4), os = src_ok(a,c-1,3), mn = on || w2>0.5, ms = os || w1>0.5;
    const double ln = on ? fall_lev(p,a,c,a,c+1,a,c-1) : src_lev(a,c), ls = os ? fall_lev(p,a,c,a,c-1,a,c+1) : src_lev(a,c);
    if(mn && ms) return s - g*(ln - ls)/(p->DYP[c-1+marge] + p->DYP[c+marge]);
    if(on) return s - g*(ln - src_lev(a,c))/p->DYP[c+marge];
    if(os) return s - g*(src_lev(a,c) - ls)/p->DYP[c-1+marge];
    return s;
}

void sflow_momentum_SI::advection_bcg(lexer *p, fdm2D *b, ghostcell *pgc, slice &qa, slice &qb)
{
    // A 210 11: the fluxes q_f u_f of U and V with the face values of the BCG scheme (Bell, Colella & Glaz 1989), as
    // NHFLOW A 510 11 and the multilayer advection of Popinet (2020): the upwind cell extrapolated to the face and to
    // t^{n+1/2}, with the source term of the upwind cell,
    //   u_f = u_up + a (1 - c) g dx/2 - dt/2 v_up g_t + dt/2 S_up,    c = |u_f| dt/dx, a = sign(q_f),
    // q_f the discharge of the step at t^{n+1/2} (nh_levels), g the slope of the upwind cell normal to the face, g_t the
    // one along it (2D), both the generalised minmod (theta 1.3), v_up the velocity along the face in the
    // upwind cell (from its two faces). S = -g grad(eta^n) (with the ship pressure level of the step, X 10 3; a wall
    // side with the level mirrored) plus the non-hydrostatic increment of the cell momentum of the step before (dNx,
    // dNy of nh_cell) over H dt: without S the advected velocity misses the acceleration of the step and the nonlinear
    // terms are first order in time (standing wave a/h 0.094, A 210 12: order 1.2 at T/1280). Slopes next to solids,
    // dry cells and open boundaries: 0. Curvilinear grid (G 50): the cell velocities U, V are Cartesian, q_f the
    // normal discharge; the slopes along the index directions (per index), dx the index step 1, c with the centre
    // distance and the normal velocity of the face, g_t over the centre distance along the face, S by the chain rule
    const double dt = p->dt;
    const bool yd = (p->j_dir==1);
    const bool cv = (p->geo_curv==1);

    // the cells the slopes may use, the open sides of the cells, eta^n of the neighbouring ranks (src_setup)
    src_setup(p,pgc,b->struc);

    auto ok = [&](int a, int c) { return src_ok(a,c); };

    // the source term of the cell for U (dir 1) or V (dir 2) (src_cell)
    auto src = [&](int dir, int a, int c) -> double { return src_cell(p,dir,a,c); };

    // the normal velocity of the face for its Courant number: the depth-weighted mean of the cell velocities (as
    // the face velocity of Popinet (2020); curvilinear: their component along the face normal)
    auto uface = [&](int dir, int a, int c)
    {
        const int a2 = dir==1 ? a+1 : a, c2 = dir==2 ? c+1 : c;
        const double hl = ok(a,c) ? WL0(a,c) : 0.0, hr = ok(a2,c2) ? WL0(a2,c2) : 0.0;

        if((hl+hr)<=0.0)
        return 0.0;

        if(cv)
        {
        double nx,ny;
        fnorm(p,dir,a,c,nx,ny);
        return (hl*(b->U(a,c)*nx + b->V(a,c)*ny) + hr*(b->U(a2,c2)*nx + b->V(a2,c2)*ny))/(hl + hr);
        }

        slice &u = dir==1 ? (slice&)b->U : (slice&)b->V;
        return (hl*u(a,c) + hr*u(a2,c2))/(hl + hr);
    };

    // the limited slope of a cell from the values and centre distances on its two sides (one-sided: 0)
    auto slope = [&](double fm, double f0, double fp, double dm, double dp, bool om, bool op)
    {
        if(!om || !op)
        return 0.0;

        const double sl = (f0 - fm)/dm, sr = (fp - f0)/dp, sc = (fp - fm)/(dm + dp);

        if(sl*sr<=0.0)
        return 0.0;

        const double th = 1.3;
        const double m = MIN(MIN(th*fabs(sl),th*fabs(sr)),fabs(sc));
        return sl>0.0 ? m : -m;
    };

    // x-faces (i+1/2)
    SLICELOOP1
    {
    fxU(i,j) = 0.0;
    fxV(i,j) = 0.0;

        // over a structure (A 238 1) the water keeps the velocity of the cell it comes from
        if(b->struc!=nullptr && b->struc->side(i,j,2))
        {
        const int iu = qa(i,j)>=0.0 ? i : i+1;
        fxU(i,j) = qa(i,j)*b->U(iu,j);
        fxV(i,j) = qa(i,j)*b->V(iu,j);
        }

        else
        if(Hx(i,j)>0.0)
        {
        const double t = qa(i,j);
        const int iu = t>=0.0 ? i : i+1;
        double fu = b->U(iu,j);
        double fv = (yd || cv) ? b->V(iu,j) : 0.0;

            if(ok(iu,j))
            {
            const double a = t>=0.0 ? 1.0 : -1.0;
            const double dx = cv ? 1.0 : p->DXN[iu+marge];
            const double c = MIN(fabs(uface(1,i,j))*dt/(cv ? fdn(p,1,i,j) : dx),1.0);
            const double dm = cv ? 1.0 : p->DXP[iu-1+marge], dp = cv ? 1.0 : p->DXP[iu+marge];
            const bool om = ok(iu-1,j), op = ok(iu+1,j);

            fu += a*(1.0 - c)*slope(b->U(iu-1,j),b->U(iu,j),b->U(iu+1,j),dm,dp,om,op)*0.5*dx + 0.5*dt*src(1,iu,j);

                if(yd || cv)
                fv += a*(1.0 - c)*slope(b->V(iu-1,j),b->V(iu,j),b->V(iu+1,j),dm,dp,om,op)*0.5*dx + 0.5*dt*src(2,iu,j);

                // transverse term: the velocity along the face in the upwind cell from its two y-faces
                if(yd)
                {
                const double hs = Hy(iu,j-1) + Hy(iu,j);

                    if(hs>p->A244)
                    {
                    const double v = (qb(iu,j-1) + qb(iu,j))/hs;
                    const double em = cv ? 1.0 : p->DYP[j-1+marge], ep = cv ? 1.0 : p->DYP[j+marge];
                    const double ds = cv ? 0.5*(fdn(p,2,iu,j-1) + fdn(p,2,iu,j)) : 1.0;
                    const bool on = ok(iu,j+1), os = ok(iu,j-1);
                    fu -= 0.5*dt*v*slope(b->U(iu,j-1),b->U(iu,j),b->U(iu,j+1),em,ep,os,on)/ds;
                    fv -= 0.5*dt*v*slope(b->V(iu,j-1),b->V(iu,j),b->V(iu,j+1),em,ep,os,on)/ds;
                    }
                }
            }

        fxU(i,j) = t*fu;
        fxV(i,j) = t*fv;
        }
    }

    // y-faces (j+1/2)
    if(yd)
    SLICELOOP2
    {
    fyU(i,j) = 0.0;
    fyV(i,j) = 0.0;

        if(b->struc!=nullptr && b->struc->side(i,j,4))
        {
        const int ju = qb(i,j)>=0.0 ? j : j+1;
        fyU(i,j) = qb(i,j)*b->U(i,ju);
        fyV(i,j) = qb(i,j)*b->V(i,ju);
        }

        else
        if(Hy(i,j)>0.0)
        {
        const double t = qb(i,j);
        const int ju = t>=0.0 ? j : j+1;
        double fu = b->U(i,ju);
        double fv = b->V(i,ju);

            if(ok(i,ju))
            {
            const double a = t>=0.0 ? 1.0 : -1.0;
            const double dy = cv ? 1.0 : p->DYN[ju+marge];
            const double c = MIN(fabs(uface(2,i,j))*dt/(cv ? fdn(p,2,i,j) : dy),1.0);
            const double dm = cv ? 1.0 : p->DYP[ju-1+marge], dp = cv ? 1.0 : p->DYP[ju+marge];
            const bool om = ok(i,ju-1), op = ok(i,ju+1);

            fu += a*(1.0 - c)*slope(b->U(i,ju-1),b->U(i,ju),b->U(i,ju+1),dm,dp,om,op)*0.5*dy + 0.5*dt*src(1,i,ju);
            fv += a*(1.0 - c)*slope(b->V(i,ju-1),b->V(i,ju),b->V(i,ju+1),dm,dp,om,op)*0.5*dy + 0.5*dt*src(2,i,ju);

            // transverse term: the velocity along the face in the upwind cell from its two x-faces
            const double hs = Hx(i-1,ju) + Hx(i,ju);

                if(hs>p->A244)
                {
                const double u = (qa(i-1,ju) + qa(i,ju))/hs;
                const double em = cv ? 1.0 : p->DXP[i-1+marge], ep = cv ? 1.0 : p->DXP[i+marge];
                const double ds = cv ? 0.5*(fdn(p,1,i-1,ju) + fdn(p,1,i,ju)) : 1.0;
                const bool oe = ok(i+1,ju), ow = ok(i-1,ju);
                fu -= 0.5*dt*u*slope(b->U(i-1,ju),b->U(i,ju),b->U(i+1,ju),em,ep,ow,oe)/ds;
                fv -= 0.5*dt*u*slope(b->V(i-1,ju),b->V(i,ju),b->V(i+1,ju),em,ep,ow,oe)/ds;
                }
            }

        fyU(i,j) = t*fu;
        fyV(i,j) = t*fv;
        }
    }
}

double sflow_momentum_SI::dissipation(lexer *p, fdm2D *b, int dir, int ii, int jj, double q, double h, double dxp, double &jump)
{
    // mass flux dissipation of transcritical and supercritical flow (A 231): K = A231 (|u| + c) dx/2, the Rusanov
    // dissipation of the continuity equation, switched on from Froude number 0.5 to 1, implicit (in the eta system). The
    // gravity term is a central difference: in fast flow it left standing waves of 2 dx upstream of a hydraulic jump, the
    // depth in front of the jump was wrong by 5-7 % and the jump stood 0.7-0.9 m off (steady jump at Froude number 4,
    // validation 08). It acts on the jump between the levels reconstructed in the two cells (limited slopes of eta^n),
    // not on their difference: a smooth surface slope keeps the discharge of the momentum equation. jump: the part of
    // the difference of eta the slopes explain (explicit, with K in q^E).
    // Not in thin water (10 A 244) and at shoreline faces, and from a bed step of half the depth on less, from the full
    // depth on nothing: there the levels of the cells follow the bed
    jump = 0.0;

    if(adiss<=0.0 || h<=p->A244)
    return 0.0;

    const double u = fabs(q)/h;
    const double c = sqrt(g*h);
    const int i2 = dir==1 ? ii+1 : ii, j2 = dir==2 ? jj+1 : jj;
    const double fr = u/c;

    if(fr<=0.5)
    return 0.0;


    auto ok = [&](int a, int e) { return src_ok(a,e) && WL0(a,e)>10.0*p->A244; };

    if(!ok(ii,jj) || !ok(i2,j2))
    return 0.0;

    double sd = fabs(b->depth(ii,jj) - b->depth(i2,j2))/MIN(WL0(ii,jj),WL0(i2,j2));

    // subgrid bathymetry: the step is the one of the ground the water runs over, from the lowest points of the cells to
    // the lowest point of the section between them, against the water above it. A thin sheet over a sill in the raster
    // follows the ground whatever the mean beds of the cells are: with K there it drove its own discharge (K grows with
    // the velocity it causes) up to tens of m/s
    if(b->sg!=nullptr)
    {
        const double zf = b->sg->face_bot(dir,ii,jj), z1 = b->sg->low(ii,jj), z2 = b->sg->low(i2,j2);
        const double h1 = MIN(eta0(ii,jj),eta0(i2,j2)) - zf;

        if(h1<=0.0)
        return 0.0;

        sd = MAX(sd,MAX(zf - MIN(z1,z2),fabs(z1 - z2))/h1);
    }

    const double wd = MAX(MIN(2.0 - 2.0*sd,1.0),0.0);

    if(wd<=0.0)
    return 0.0;

    // half a cell times the limited slope of a cell (generalised minmod, theta 1.3; curvilinear: per index); at the edge
    // of the grid the slope to the inner cell, a smooth surface has no jump behind an inflow either
    const bool cv = (p->geo_curv==1);

    auto half = [&](int a, int e)
    {
        const int am = dir==1 ? a-1 : a, ap = dir==1 ? a+1 : a, em = dir==2 ? e-1 : e, ep = dir==2 ? e+1 : e;

        const bool bm = bcA(am,em)<-0.5, bp = bcA(ap,ep)<-0.5;

        if((!bm && !ok(am,em)) || (!bp && !ok(ap,ep)) || (bm && bp))
        return 0.0;

        const double dm = cv ? 1.0 : (dir==1 ? p->DXP[am+marge] : p->DYP[em+marge]);
        const double dp = cv ? 1.0 : (dir==1 ? p->DXP[a+marge] : p->DYP[e+marge]);
        const double ds = cv ? 1.0 : (dir==1 ? p->DXN[a+marge] : p->DYN[e+marge]);

        if(bm || bp)
        return 0.5*ds*(bm ? (eta0(ap,ep) - eta0(a,e))/dp : (eta0(a,e) - eta0(am,em))/dm);

        const double sl = (eta0(a,e) - eta0(am,em))/dm, sr = (eta0(ap,ep) - eta0(a,e))/dp, sc = (eta0(ap,ep) - eta0(am,em))/(dm + dp);

        if(sl*sr<=0.0)
        return 0.0;

        const double m = MIN(MIN(1.3*fabs(sl),1.3*fabs(sr)),fabs(sc));
        return (sl>0.0 ? 0.5 : -0.5)*m*ds;
    };

    jump = half(ii,jj) + half(i2,j2);

    return adiss*0.5*(u + c)*dxp*MIN((fr-0.5)/0.5,1.0)*wd;
}

void sflow_momentum_SI::si_assemble(lexer *p, fdm2D *b, ghostcell *pgc)
{
    const double dt = p->dt;
    double K,ej;

    // face predictor (momentum interpolation: the mean of the cell predictors, which carry
    // no gravity term of this step), explicit part of the face discharge, eta-system
    // coefficients a_f = theta dt (g theta_g dt alpha_f H_f + K_f)/dxp, theta_g = tf that of the gravity term (fast_theta)
    // REEF3D::HYDRO rain and point sources (R 10, R 40, R 100 2): the face depth is that of the higher bed
    // (face_depth), and the mean is weighted by the water of each cell above that bed (face_weights): a deep
    // channel cell next to a bank whose bed lies above the channel level would give half its momentum to the thin
    // face of the bank and push water up the bank against the gravity of the thin face
    const bool cv = (p->geo_curv==1);
    const bool hbed = hydro_sflow::wetting(p);
    double nx,ny,wl,wr;

    // the explicit part of the fourth-order gradient of eta^{n+1} (ho_gradient), zero where second order
    SLICELOOP1
    cx0(i,j) = 0.0;

    SLICELOOP2
    cy0(i,j) = 0.0;

    // rheology core (W 120): the basal friction of the layer on alpha_f, alpha_c
    rheo_friction(p,b,pgc);

    // the cells the slopes of the dissipation may use (A 231)
    if(adiss>0.0)
    src_setup(p,pgc,b->struc);

    // subgrid bathymetry (A 237 1): the velocities of the faces after the advection
    if(b->sg!=nullptr)
    {
    exchange4(p,pgc,FSx);
    exchange4(p,pgc,FSy);

        if(b->wave!=nullptr)
        {
        exchange4(p,pgc,fwx);
        exchange4(p,pgc,fwy);
        }

    sub_velocity(p,b,pgc);
    }

    SLICELOOP1
    {
    const double tf = 0.5*(thg(i,j) + thg(i+1,j));

        if(Hx(i,j)>0.0 && cv)
        {
        const double dn = fdn(p,1,i,j);
        fnorm(p,1,i,j,nx,ny);
        gx0(i,j) = (b->eta(i+1,j) - b->eta(i,j))/dn;

        // subgrid bathymetry (A 237 1): as the Cartesian grid below, the sources of the cells along the normal
        if(b->sg!=nullptr)
        qxE(i,j) = alx(i,j)*(Hx(i,j)*fxV(i,j) + 0.5*dt*((FSx(i,j) + FSx(i+1,j))*nx + (FSy(i,j) + FSy(i+1,j))*ny) + dt*sub_wave(p,b,1,nx,ny) - dt*g*Hx(i,j)*(1.0-tf)*gx0(i,j));

        else
        if(hbed)
        {
        face_weights(p,b,1,i,j,wl,wr);
        qxE(i,j) = alx(i,j)*(wl*(UHp(i,j)*nx + VHp(i,j)*ny) + wr*(UHp(i+1,j)*nx + VHp(i+1,j)*ny) - dt*g*Hx(i,j)*(1.0-tf)*gx0(i,j));
        }

        else
        qxE(i,j) = alx(i,j)*(0.5*(UHp(i,j) + UHp(i+1,j))*nx + 0.5*(VHp(i,j) + VHp(i+1,j))*ny - dt*g*Hx(i,j)*(1.0-tf)*gx0(i,j));

        K = dissipation(p,b,1,i,j,qxn(i,j),Hx(i,j),dn,ej);
        kx(i,j) = K;

        if(b->sg!=nullptr)
        kjx(i,j) = ej;

        qxE(i,j) += K/dn*ej;

        ax(i,j) = theta*dt*(g*tf*dt*alx(i,j)*Hx(i,j) + K)/dn;
        }

        else
        if(Hx(i,j)>0.0)
        {
        gx0(i,j) = (b->eta(i+1,j) - b->eta(i,j) + (hull ? he0(i+1,j) - he0(i,j) : 0.0))/p->DXP[IP];

        // fourth order (sflow_momentum_SI_ho.cpp): the gradient of eta^n and the explicit part of that of eta^{n+1}
        ho_gradient(p,b,1,gx0(i,j),cx0(i,j));

        // subgrid bathymetry (A 237 1): the velocity of the face after the advection on its area, the sources of the cells
        if(b->sg!=nullptr)
        qxE(i,j) = alx(i,j)*(Hx(i,j)*fxV(i,j) + 0.5*dt*(FSx(i,j) + FSx(i+1,j)) + dt*sub_wave(p,b,1,1.0,0.0) - dt*g*Hx(i,j)*(1.0-tf)*gx0(i,j));

        else
        if(hbed)
        {
        face_weights(p,b,1,i,j,wl,wr);
        qxE(i,j) = alx(i,j)*(wl*UHp(i,j) + wr*UHp(i+1,j) - dt*g*Hx(i,j)*(1.0-tf)*gx0(i,j));
        }

        else
        if(ho_face(p,1,i,j))
        qxE(i,j) = alx(i,j)*(ho_pred(p,1,UHp) - dt*g*Hx(i,j)*((1.0-tf)*gx0(i,j) + tf*cx0(i,j)));

        else
        qxE(i,j) = alx(i,j)*(0.5*(UHp(i,j) + UHp(i+1,j)) - dt*g*Hx(i,j)*(1.0-tf)*gx0(i,j));

        K = dissipation(p,b,1,i,j,qxn(i,j),Hx(i,j),p->DXP[IP],ej);
        kx(i,j) = K;

        if(b->sg!=nullptr)
        kjx(i,j) = ej;

        qxE(i,j) += K/p->DXP[IP]*ej;

        ax(i,j) = theta*dt*(g*tf*dt*alx(i,j)*Hx(i,j) + K)/p->DXP[IP];
        }

        else
        {
        gx0(i,j) = 0.0;
        qxE(i,j) = 0.0;
        kx(i,j) = 0.0;
        ax(i,j) = 0.0;
        }
    }

    if(p->j_dir==1)
    SLICELOOP2
    {
    const double tf = 0.5*(thg(i,j) + thg(i,j+1));

        if(Hy(i,j)>0.0 && cv)
        {
        const double dn = fdn(p,2,i,j);
        fnorm(p,2,i,j,nx,ny);
        gy0(i,j) = (b->eta(i,j+1) - b->eta(i,j))/dn;

        if(b->sg!=nullptr)
        qyE(i,j) = aly(i,j)*(Hy(i,j)*fyV(i,j) + 0.5*dt*((FSx(i,j) + FSx(i,j+1))*nx + (FSy(i,j) + FSy(i,j+1))*ny) + dt*sub_wave(p,b,2,nx,ny) - dt*g*Hy(i,j)*(1.0-tf)*gy0(i,j));

        else
        if(hbed)
        {
        face_weights(p,b,2,i,j,wl,wr);
        qyE(i,j) = aly(i,j)*(wl*(UHp(i,j)*nx + VHp(i,j)*ny) + wr*(UHp(i,j+1)*nx + VHp(i,j+1)*ny) - dt*g*Hy(i,j)*(1.0-tf)*gy0(i,j));
        }

        else
        qyE(i,j) = aly(i,j)*(0.5*(UHp(i,j) + UHp(i,j+1))*nx + 0.5*(VHp(i,j) + VHp(i,j+1))*ny - dt*g*Hy(i,j)*(1.0-tf)*gy0(i,j));

        K = dissipation(p,b,2,i,j,qyn(i,j),Hy(i,j),dn,ej);
        ky(i,j) = K;

        if(b->sg!=nullptr)
        kjy(i,j) = ej;

        qyE(i,j) += K/dn*ej;

        ay(i,j) = theta*dt*(g*tf*dt*aly(i,j)*Hy(i,j) + K)/dn;
        }

        else
        if(Hy(i,j)>0.0)
        {
        gy0(i,j) = (b->eta(i,j+1) - b->eta(i,j) + (hull ? he0(i,j+1) - he0(i,j) : 0.0))/p->DYP[JP];

        ho_gradient(p,b,2,gy0(i,j),cy0(i,j));

        if(b->sg!=nullptr)
        qyE(i,j) = aly(i,j)*(Hy(i,j)*fyV(i,j) + 0.5*dt*(FSy(i,j) + FSy(i,j+1)) + dt*sub_wave(p,b,2,0.0,1.0) - dt*g*Hy(i,j)*(1.0-tf)*gy0(i,j));

        else
        if(hbed)
        {
        face_weights(p,b,2,i,j,wl,wr);
        qyE(i,j) = aly(i,j)*(wl*VHp(i,j) + wr*VHp(i,j+1) - dt*g*Hy(i,j)*(1.0-tf)*gy0(i,j));
        }

        else
        if(ho_face(p,2,i,j))
        qyE(i,j) = aly(i,j)*(ho_pred(p,2,VHp) - dt*g*Hy(i,j)*((1.0-tf)*gy0(i,j) + tf*cy0(i,j)));

        else
        qyE(i,j) = aly(i,j)*(0.5*(VHp(i,j) + VHp(i,j+1)) - dt*g*Hy(i,j)*(1.0-tf)*gy0(i,j));

        K = dissipation(p,b,2,i,j,qyn(i,j),Hy(i,j),p->DYP[JP],ej);
        ky(i,j) = K;

        if(b->sg!=nullptr)
        kjy(i,j) = ej;

        qyE(i,j) += K/p->DYP[JP]*ej;

        ay(i,j) = theta*dt*(g*tf*dt*aly(i,j)*Hy(i,j) + K)/p->DYP[JP];
        }

        else
        {
        gy0(i,j) = 0.0;
        qyE(i,j) = 0.0;
        ky(i,j) = 0.0;
        ay(i,j) = 0.0;
        }
    }

    // X 10 3: the ship pressure as the surface level it holds, -p/(rho g), its compact face gradient with the gravity
    // term (the pressure of the time n+theta)
    if(ship)
    {
        SLICELOOP1
        if(Hx(i,j)>0.0)
        qxE(i,j) -= alx(i,j)*dt*g*Hx(i,j)*(sps(i+1,j) - sps(i,j))/p->DXP[IP];

        if(p->j_dir==1)
        SLICELOOP2
        if(Hy(i,j)>0.0)
        qyE(i,j) -= aly(i,j)*dt*g*Hy(i,j)*(sps(i,j+1) - sps(i,j))/p->DYP[JP];
    }

    exchange1(p,pgc,gx0);
    exchange1(p,pgc,cx0);
    exchange2(p,pgc,cy0);
    exchange1(p,pgc,qxE);
    exchange1(p,pgc,ax);
    exchange1(p,pgc,kx);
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
        slice &af  = xf ? (slice&)ax  : (slice&)ay;
        slice &qEf = xf ? (slice&)qxE : (slice&)qyE;
        slice &gf  = xf ? (slice&)gx0 : (slice&)gy0;
        slice &Up  = xf ? (slice&)UHp : (slice&)VHp;

        if(f.type==bc_level && Hf(f.fi,f.fj)>0.0)
        {
        const double up = b->sg!=nullptr ? Hf(f.fi,f.fj)*sub_edge(p,f)
                        : (p->geo_curv==1 ? UHp(i,j)*f.nx + VHp(i,j)*f.ny : Up(i,j));
        qEf(f.fi,f.fj) = alf(f.fi,f.fj)*(up - dt*g*Hf(f.fi,f.fj)*(1.0-thg(i,j))*gf(f.fi,f.fj));
        af(f.fi,f.fj) = theta*dt*g*thg(i,j)*dt*alf(f.fi,f.fj)*Hf(f.fi,f.fj)/f.dxp;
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

    // X 402 2/3: the storage of the rigid hull (ship_level)
    if(hull)
    SLICELOOP4
    bdiag(i,j) -= hkr(i,j)/(1.0 + hkr(i,j));

    // a face closed in this step (dry, H_f = 0) carries no old discharge either: the explicit
    // part (1-theta) q^n would drain a cell without coupling in the eta system below zero
    SLICELOOP1
    if(Hx(i,j)<=0.0)
    qxn(i,j) = 0.0;
    
    if(p->j_dir==1)
    SLICELOOP2
    if(Hy(i,j)<=0.0)
    qyn(i,j) = 0.0;
    
    exchange1(p,pgc,qxn);
    exchange2(p,pgc,qyn);
    
    for(const bc_face &f : bcf)
    if(f.type==bc_level && (f.cs==1 || f.cs==4 ? Hx(f.fi,f.fj) : Hy(f.fi,f.fj))<=0.0)
    {
        if(f.cs==1 || f.cs==4)
        qxn(f.fi,f.fj) = 0.0;
        
        else
        qyn(f.fi,f.fj) = 0.0;
    }
    
}

void sflow_momentum_SI::si_rhs(lexer *p, fdm2D *b, ghostcell *pgc)
{
    const double dt = p->dt;

    // right-hand side of the water depth: WL^n - dt div( theta q^E + (1-theta) q^n )
    SLICELOOP4
    rhsW(i,j) = WL0(i,j) - dt*(theta*div(p,qxE,qyE) + (1.0-theta)*div(p,qxn,qyn));

    // + dt K: the Stokes mass source of the SEASTATE vortex force (A 751 2), K = -div(M) of the wet cells, held
    // over the step (also in eta_update)
    mass_source = (b->wave!=nullptr && p->A751==2);

    if(mass_source)
    {
        SLICELOOP4
        wsrc(i,j) = 0.0;

        // subgrid bathymetry: from the transport through the faces, no water is made or lost
        if(b->sg!=nullptr)
        {
        sub_stokes(p,b,pgc);

            SLICELOOP4
            wsrc(i,j) = -div(p,msx,msy);
        }

        else
        b->wave->mass_source(p,b,wsrc);

        SLICELOOP4
        rhsW(i,j) += dt*wsrc(i,j);
    }

    // + dt S: REEF3D::HYDRO rain and point sources on wet and dry cells, held over the step (also in eta_update)
    if(b->hydro!=nullptr)
    {
        SLICELOOP4
        hsrc(i,j) = 0.0;

    b->hydro->mass_source(p,b,hsrc);

        SLICELOOP4
        rhsW(i,j) += dt*hsrc(i,j);
    }

    // initial guess eta^n; wet pattern: all wet (the linear system of P1), then the
    // Newton iteration on WL = max(eta + d, 0) (Casulli 2009), converging from above
    SLICELOOP4
    etaI(i,j) = eta0(i,j);

    if(p->A233==1)
    eta_guess(p);

    // X 402 2/3: the right-hand side and the start value of phi (ship_level)
    if(hull)
    SLICELOOP4
    {
    rhsW(i,j) += hkr(i,j)/(1.0 + hkr(i,j))*hzd(i,j);
    etaI(i,j) += hkr(i,j)*(etaI(i,j) + hzd(i,j));
    }
}

// A 233 1: the eta solve starts from the level extrapolated from the last two steps, eta^n + (dt/dt_old)(eta^n - eta^{n-1}),
// in the wet cells deeper than A 232. Only the start value of the linear solve: the solution is the one of the system
// within N 44, the wet pattern starts from all wet as before. Not on the first step of a run, of a restart or of a new
// refinement patch (no level of the step before), and not for a second solve of the same time (the rheology passes,
// the ship iteration): there from eta^n.
void sflow_momentum_SI::eta_guess(lexer *p)
{
    const double told = etaP_time, dtold = etaP_dt;
    const bool use = etaP_ok && dtold>0.0 && fabs(p->simtime - (told + dtold))<=1.0e-9*MAX(dtold,p->dt)
                     && p->dt<5.0*dtold && p->dt>0.2*dtold;

    if(use)
    {
    const double r = p->dt/dtold;

    SLICELOOP4
    if(p->wet[IJ]==1 && WL0(i,j)>p->A232)
    etaI(i,j) = eta0(i,j) + r*(eta0(i,j) - etaP(i,j));
    }

    // the level of this step for the next one (once per time)
    if(!etaP_ok || p->simtime!=told)
    {
    SLICELOOP4
    etaP(i,j) = eta0(i,j);

    etaP_time = p->simtime;
    etaP_dt = p->dt;
    etaP_ok = true;
    }
}

void sflow_momentum_SI::face_update(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // q^{n+1} = q^E - (alpha_f dt g H_f theta + K_f) grad_f eta^{n+1} = q^E - a_f/(theta dt) (eta_r - eta_l)
    const double tdt = theta*p->dt;

    SLICELOOP1
    qx(i,j) = Hx(i,j)>0.0 ? qxE(i,j) - ax(i,j)/tdt*(etaI(i+1,j) - etaI(i,j)) : 0.0;

    if(p->j_dir==1)
    SLICELOOP2
    qy(i,j) = Hy(i,j)>0.0 ? qyE(i,j) - ay(i,j)/tdt*(etaI(i,j+1) - etaI(i,j)) : 0.0;

    // non-hydrostatic part of the face discharges (A 220 2/3, interior faces)
    if(nh)
    {
        SLICELOOP1
        if(Hx(i,j)>0.0)
        qx(i,j) += qxN(i,j);

        if(p->j_dir==1)
        SLICELOOP2
        if(Hy(i,j)>0.0)
        qy(i,j) += qyN(i,j);
    }

    exchange1(p,pgc,qx);
    exchange2(p,pgc,qy);

    // open boundary faces
    for(const bc_face &f : bcf)
    {
    i=f.i;
    j=f.j;

        const bool xf = (f.cs==1 || f.cs==4);

        slice &Hf = xf ? (slice&)Hx  : (slice&)Hy;
        slice &af = xf ? (slice&)ax  : (slice&)ay;
        slice &qEf = xf ? (slice&)qxE : (slice&)qyE;
        slice &qf = xf ? (slice&)qx  : (slice&)qy;

        if(f.type==bc_level)
        qf(f.fi,f.fj) = Hf(f.fi,f.fj)>0.0 ? qEf(f.fi,f.fj) - af(f.fi,f.fj)/tdt*f.s*(etaI(i,j) - etaI(f.gi,f.gj)) : 0.0;

        if(f.type==bc_flux)
        qf(f.fi,f.fj) = f.s*f.qin;

        if(f.type==bc_riemann || f.type==bc_flather)
        qf(f.fi,f.fj) = f.s*(f.A - f.B*etaI(i,j));
    }
}

void sflow_momentum_SI::eta_update(lexer *p, fdm2D *b, ghostcell *pgc)
{
    starttime=pgc->timer();

    // hydraulic structures (A 238 1): their faces are closed in face_update; the discharges as sources of the cells here,
    // on the faces after the step (below) for the advection of the next one
    if(b->struc!=nullptr)
    b->struc->sources(p);

    // WL from the divergence of the face discharges: the volume is conserved exactly,
    // independent of the tolerance of the eta solve; with the wetting and drying iteration
    // WL >= 0 up to round-off
    SLICELOOP4
    {
    double w = WL0(i,j) - p->dt*(theta*div(p,qx,qy) + (1.0-theta)*div(p,qxn,qyn));

    if(mass_source)
    w += p->dt*wsrc(i,j);

    if(b->hydro!=nullptr)
    w += p->dt*hsrc(i,j);

    // hydraulic structures (A 238 1): the discharges of the solve
    if(b->struc!=nullptr)
    w += p->dt*b->struc->source(i,j);

    // subgrid bathymetry (A 237 1): what a drained cell owes within the tolerance of the iteration goes into its next step
    if(b->sg!=nullptr)
    owe(i,j) = MIN(w, 0.0);

    b->WL(i,j) = MAX(w, 0.0);
    b->eta(i,j) = b->sg!=nullptr ? b->sg->level(i,j,b->WL(i,j)) : b->WL(i,j) - b->depth(i,j);
    }
    
    if(b->struc!=nullptr)
    {
    b->struc->faces(p,qx,qy);
    exchange1(p,pgc,qx);
    exchange2(p,pgc,qy);
    b->struc->log(p,pgc,b->eta,qx,qy,p->simtime+p->dt);
    }

    // depth-averaged suspended load (S 120 > 0): the face discharges of this continuity step,
    // theta q + (1-theta) q^n, the mass flux of the suspended load (as FEacc of the explicit scheme)
    if(b->FEacc_x!=nullptr && (p->geo_curv==0 || b->trans!=nullptr))
    {
        for(i=-1; i<p->knox; ++i)
        for(j=0; j<p->knoy; ++j)
        (*b->FEacc_x)(i,j) = theta*qx(i,j) + (1.0-theta)*qxn(i,j);
        
        for(i=0; i<p->knox; ++i)
        for(j=-1; j<p->knoy; ++j)
        (*b->FEacc_y)(i,j) = (p->j_dir==1) ? theta*qy(i,j) + (1.0-theta)*qyn(i,j) : 0.0;
        
    b->FEacc_step = p->count;
    }

    // the discharge gauges (P 167): theta q + (1-theta) q^n
    if(p->P167>0 && !patch)
    SLICELOOP1
    b->FEx(i,j) = theta*qx(i,j) + (1.0-theta)*qxn(i,j);

    // discharge over the open boundaries (theta weighted, inward positive)
    Qin = Qout = 0.0;
    b->qoface = 0.0;
    b->qoset = true;

    for(const bc_face &f : bcf)
    {
        const bool xf = (f.cs==1 || f.cs==4);
        const double q = f.s*(theta*(xf ? qx(f.fi,f.fj) : qy(f.fi,f.fj)) + (1.0-theta)*(xf ? qxn(f.fi,f.fj) : qyn(f.fi,f.fj)))*f.ds;

        if(q>0.0)
        Qin += q;

        else
        Qout += q;

        if(f.out)
        b->qoface -= q;

        // REEF3D::HYDRO coupled (R 100 2): the outflow volume of the boundary cell, returned to the catchment model
        if(q<0.0 && b->hydro!=nullptr && b->hydro->cpl)
        b->hydro->Bq(f.i,f.j) -= q*p->dt;
    }

    // a block or a patch of the mesh refinement: its own sum (sflow_amr::si_log sums the grids over the ranks; a global
    // sum per patch hung the run where the ranks held different numbers of patches)
    if(!patch)
    {
    Qin = pgc->globalsum(Qin);
    Qout = pgc->globalsum(Qout);
    }

    // ghost cells; the interior values are kept: gcsl_start4 extends a cell next to a solid
    // three cells deep (gcsl_neumann), into the fluid behind a solid one or two cells thick
    SLICELOOP4
    {
    tU(i,j) = b->eta(i,j);
    tV(i,j) = b->WL(i,j);
    }

    pgc->gcsl_start4(p,b->eta,gcval_eta);
    pgc->gcsl_start4(p,b->WL,gcval_eta);

    // ghost values of the open water level boundaries
    for(const bc_face &f : bcf)
    if(f.type==bc_level)
    {
        const int di = f.gi-f.i, dj = f.gj-f.j;

        for(int q=1;q<=3;++q)
        b->eta(f.i+q*di,f.j+q*dj) = etaB(f.gi,f.gj);
    }

    // wetting & drying (flags, dry cells without momentum); the interior eta and WL are
    // kept, wetdry passes them through gcsl_start4 as well
    pfsf->wetdry(p,b,pgc,b->WL);

    SLICELOOP4
    {
    b->eta(i,j) = tU(i,j);
    b->WL(i,j) = tV(i,j);
    }

    p->lsmtime+=pgc->timer()-starttime;
}

void sflow_momentum_SI::cell_update(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // cell momentum with the mean of the open face gradients of the cell. A face towards a cell
    // that is dry at the end of the step (eta^{n+1} + d <= A 244) does not count, as in
    // nhflow_momentum_SI: the eta of the Newton iteration is not a water level there, its row of the
    // eta system holds only the coefficient of the thin face (H_f just above A 244), and it can lie
    // metres below the bed; its gradient would give the wet neighbour a spurious jet of tens of m/s
    const double dt = p->dt;
    double we,ww,gn,gn1,wsum;

    // subgrid bathymetry (A 237 1): from the faces
    if(b->sg!=nullptr)
    {
    cell_update_sub(p,b,pgc);
    return;
    }

    auto wn = [&](int a, int c) { return etaI(a,c) + b->depth(a,c) > p->A244; };

    wall_sides(p);

    // the depth of the gravity term (the non-hydrostatic step and A 210 11: extrapolated to t^{n+1/2}, nh_levels)
    slice &Hg = tlev ? (slice&)WLh : (slice&)WL0;

    SLICELOOP4
    {
        if(p->wet[IJ]==1)
        {
        const double tc = thg(i,j);     // theta of the gravity term (fast_theta)

        we = (Hx(i,j)>0.0 && wn(i+1,j)) ? 1.0 : 0.0;
        ww = (Hx(i-1,j)>0.0 && wn(i-1,j)) ? 1.0 : 0.0;
        wsum = MAX(we+ww,1.0);

        // a wall face (A 210 11, and A 210 12/13 with the second-order time levels) counts in
        // the mean with the term that keeps the face discharge zero there: g H d_n eta
        // = the sources of the predictor normal to the wall (wind, Coriolis, atmospheric pressure; FSx, FSy of
        // stage_rhs), zero in free waves (the mirrored level). With zero also under wind a wall cell of a closed basin
        // got half the gradient that balances the stress, and the wind drove a flow into the walls (NHFLOW A 510 11,
        // nhflow_2d_si_wind_setup_a547: the wall cells 4 times the depth-mean velocity of the interior). Only with an
        // open face in the direction (as NHFLOW): a cell between two walls has no gradient
        double fw = 0.0;

        if(we+ww>0.0)
        {
        const double wx = wall(p,i,j,1) + wall(p,i,j,2);
        wsum = MAX(we + ww + wx, 1.0);
        fw = wx*FSx(i,j);
        }

        // a face between two wet deep cells (mfx, mlflux_faces) with its own depth H_f, the mean of the two cells: the
        // mean of g H_f d_x eta of the faces conserves the momentum across a bore (a difference of g h^2/2)
        // (REEF3D::HYDRO: water that falls over a bed step into the cell, fall)
        const double hw = mfx(i-1,j)>0.5 ? Hx(i-1,j)/Hg(i,j) : fall(p,i,j,i-1,j,i+1,j), he = mfx(i,j)>0.5 ? Hx(i,j)/Hg(i,j) : fall(p,i,j,i+1,j,i-1,j);

        gn  = (ww*hw*gx0(i-1,j) + we*he*gx0(i,j))/wsum;
        gn1 = (ww*hw*((etaI(i,j) - etaI(i-1,j))/p->DXP[IM1] + cx0(i-1,j)) + we*he*((etaI(i+1,j) - etaI(i,j))/p->DXP[IP] + cx0(i,j)))/wsum;

        if(ship)
        gn1 += (ww*hw*(sps(i,j) - sps(i-1,j))/p->DXP[IM1] + we*he*(sps(i+1,j) - sps(i,j))/p->DXP[IP])/(wsum*tc);

        b->UH(i,j) = alc(i,j)*(UHp(i,j) - dt*g*Hg(i,j)*(tc*gn1 + (1.0-tc)*gn) - dt*fw/wsum);

        // fourth order (sflow_momentum_SI_ho.cpp): (-1, 9, 9, -1)/16 of H_f times the face gradient of four faces
        if(ho_cell(p,b,1,i,j))
        {
        auto aF = [&](int f) { const double tf = 0.5*(thg(f,j) + thg(f+1,j)); return Hx(f,j)*(tf*((etaI(f+1,j) - etaI(f,j))/p->DXP[f+marge] + cx0(f,j)) + (1.0-tf)*gx0(f,j)); };
        b->UH(i,j) = alc(i,j)*(UHp(i,j) - dt*g*(9.0*(aF(i-1) + aF(i)) - aF(i-2) - aF(i+1))/16.0);
        }

        b->VH(i,j) = 0.0;

            if(p->j_dir==1)
            {
            we = (Hy(i,j)>0.0 && wn(i,j+1)) ? 1.0 : 0.0;
            ww = (Hy(i,j-1)>0.0 && wn(i,j-1)) ? 1.0 : 0.0;
            wsum = MAX(we+ww,1.0);

            fw = 0.0;

            if(we+ww>0.0)
            {
            const double wy = wall(p,i,j,3) + wall(p,i,j,4);
            wsum = MAX(we + ww + wy, 1.0);
            fw = wy*FSy(i,j);
            }

            const double hs = mfy(i,j-1)>0.5 ? Hy(i,j-1)/Hg(i,j) : fall(p,i,j,i,j-1,i,j+1), hn = mfy(i,j)>0.5 ? Hy(i,j)/Hg(i,j) : fall(p,i,j,i,j+1,i,j-1);

            gn  = (ww*hs*gy0(i,j-1) + we*hn*gy0(i,j))/wsum;
            gn1 = (ww*hs*((etaI(i,j) - etaI(i,j-1))/p->DYP[JM1] + cy0(i,j-1)) + we*hn*((etaI(i,j+1) - etaI(i,j))/p->DYP[JP] + cy0(i,j)))/wsum;

            if(ship)
            gn1 += (ww*hs*(sps(i,j) - sps(i,j-1))/p->DYP[JM1] + we*hn*(sps(i,j+1) - sps(i,j))/p->DYP[JP])/(wsum*tc);

            b->VH(i,j) = alc(i,j)*(VHp(i,j) - dt*g*Hg(i,j)*(tc*gn1 + (1.0-tc)*gn) - dt*fw/wsum);

            if(ho_cell(p,b,2,i,j))
            {
            auto aF = [&](int f) { const double tf = 0.5*(thg(i,f) + thg(i,f+1)); return Hy(i,f)*(tf*((etaI(i,f+1) - etaI(i,f))/p->DYP[f+marge] + cy0(i,f)) + (1.0-tf)*gy0(i,f)); };
            b->VH(i,j) = alc(i,j)*(VHp(i,j) - dt*g*(9.0*(aF(j-1) + aF(j)) - aF(j-2) - aF(j+1))/16.0);
            }
            }

            // curvilinear grid: per index direction the mean normal and the mean normal gradient of the open faces,
            // the cell vector from the two (as nhflow_momentum_SI); with open faces in one direction only its component
            // along that normal
            if(p->geo_curv==1)
            {
            double nx,ny;
            double ax_=0.0, ay_=0.0, ag=0.0, bx_=0.0, by_=0.0, bg=0.0;
            int na=0, nb=0;

            // A 210 11: the index directions with an open face (the wall faces carry the sources only there)
            const bool o1 = (Hx(i,j)>0.0 && wn(i+1,j)) || (Hx(i-1,j)>0.0 && wn(i-1,j));
            const bool o2 = (Hy(i,j)>0.0 && wn(i,j+1)) || (Hy(i,j-1)>0.0 && wn(i,j-1));

            auto face = [&](int dir, int fi, int fj, int oi, int oj, double H, double G0, double G1)
            {
                // a wall face counts with its normal and the gradient that keeps the discharge through it
                // zero, g H d_n eta = the sources normal to the face (as the Cartesian grid above; zero in free waves,
                // the mirrored level)
                const int sd = dir==1 ? (fi==i ? 2 : 1) : (fj==j ? 4 : 3);
                const bool wf = (H<=0.0 || !wn(oi,oj)) && wall(p,i,j,sd)>0.5;

                if((H<=0.0 || !wn(oi,oj)) && !wf)
                return;

                fnorm(p,dir,fi,fj,nx,ny);
                const bool wo = wf && (dir==1 ? o1 : o2) && Hg(i,j)>0.0;
                // a face between two wet deep cells with its own depth (mlflux_faces), as the Cartesian grid
                const double mf = dir==1 ? mfx(fi,fj) : mfy(fi,fj);
                const double hr = wf ? 1.0 : (mf>0.5 ? H/Hg(i,j) : fall(p,i,j,oi,oj,2*i-oi,2*j-oj));
                const double G = wf ? (wo ? (FSx(i,j)*nx + FSy(i,j)*ny)/(g*Hg(i,j)) : 0.0) : hr*(tc*G1 + (1.0-tc)*G0);

                if(dir==1)
                {
                ax_ += nx; ay_ += ny; ag += G; ++na;
                }

                else
                {
                bx_ += nx; by_ += ny; bg += G; ++nb;
                }
            };

            face(1,i,j,i+1,j,Hx(i,j),gx0(i,j),(etaI(i+1,j) - etaI(i,j))/fdn(p,1,i,j));
            face(1,i-1,j,i-1,j,Hx(i-1,j),gx0(i-1,j),(etaI(i,j) - etaI(i-1,j))/fdn(p,1,i-1,j));
            face(2,i,j,i,j+1,Hy(i,j),gy0(i,j),(etaI(i,j+1) - etaI(i,j))/fdn(p,2,i,j));
            face(2,i,j-1,i,j-1,Hy(i,j-1),gy0(i,j-1),(etaI(i,j) - etaI(i,j-1))/fdn(p,2,i,j-1));

            auto unit = [&](double &x, double &y, double &gg, int n)
            {
                const double l = sqrt(x*x + y*y);
                x = l>0.0 ? x/l : 0.0;
                y = l>0.0 ? y/l : 0.0;
                gg = n>0 ? gg/double(n) : 0.0;
            };

            unit(ax_,ay_,ag,na);
            unit(bx_,by_,bg,nb);

            double gx=0.0, gy=0.0;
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

            b->UH(i,j) = alc(i,j)*(UHp(i,j) - dt*g*Hg(i,j)*gx);
            b->VH(i,j) = alc(i,j)*(VHp(i,j) - dt*g*Hg(i,j)*gy);
            }
        }

        else
        {
        b->UH(i,j) = 0.0;
        b->VH(i,j) = 0.0;
        }

    b->WH(i,j) = 0.0;
    }

    // non-hydrostatic pressure (A 220 2/3): UH with the mean of the face terms, WH
    if(nh)
    nh_cell(p,b,pgc);

    // rheology core (W 120): a cell next to a face at rest (below the yield threshold, alpha_f = 0) takes the mean of
    // its new face discharges. Its own momentum otherwise lives on between the faces that carry the mass: the face
    // predictor (the mean of the cells) would keep the next face just above the threshold, and an arrested deposit
    // would keep a cell velocity while no mass moves
    if(prheo->si_friction())
    SLICELOOP4
    if(p->wet[IJ]==1)
    {
        bool rest = (Hx(i-1,j)>p->A244 && alx(i-1,j)<=0.0) || (Hx(i,j)>p->A244 && alx(i,j)<=0.0);

        if(p->j_dir==1)
        rest = rest || (Hy(i,j-1)>p->A244 && aly(i,j-1)<=0.0) || (Hy(i,j)>p->A244 && aly(i,j)<=0.0);

        if(rest)
        {
        b->UH(i,j) = 0.5*((Hx(i-1,j)>0.0 ? qx(i-1,j) : 0.0) + (Hx(i,j)>0.0 ? qx(i,j) : 0.0));
        b->VH(i,j) = p->j_dir==1 ? 0.5*((Hy(i,j-1)>0.0 ? qy(i,j-1) : 0.0) + (Hy(i,j)>0.0 ? qy(i,j) : 0.0)) : 0.0;
        }
    }

    // X 10 2: the body moves over the step, the direct forcing sets the momentum of its cells to the body velocity
    // (sflow_forcing with the velocities of the new momentum, as the stages of the explicit step); the face discharges
    // of the next step follow from the cells (si_assemble)
    if(p->X10==2)
    {
        SLICELOOP4
        {
        tU(i,j) = b->U(i,j);
        tV(i,j) = b->V(i,j);
        const bool w = (p->wet[IJ]==1 && b->WL(i,j)>p->A244);
        b->U(i,j) = w ? b->UH(i,j)/b->WL(i,j) : 0.0;
        b->V(i,j) = (w && p->j_dir==1) ? b->VH(i,j)/b->WL(i,j) : 0.0;
        }

    psfdf->forcing(p,b,pgc,p6dof,0,1.0,b->UH,b->VH,b->WH,b->WL,true);

        SLICELOOP4
        {
        b->U(i,j) = tU(i,j);
        b->V(i,j) = tV(i,j);
        }
    }

    // X 402 3 (mesh refinement: after the step of all grids, sflow_amr::ship_cross_SI)
    if(hull && !patch && prun==nullptr)
    hull_cross(p,b,pgc);

    // velocities of the interior (Froude limiter A 531)
    velcalc(p,b,pgc,b->UH,b->VH,b->WH,b->WL,0);

    // relaxation zones (once per step)
    relax(p,b,pgc);

    // ghost cells and face diagnostics; the interior is kept, as in rk_stage
    SLICELOOP4
    {
    tU(i,j) = b->U(i,j);
    tV(i,j) = b->V(i,j);
    tUH(i,j) = b->UH(i,j);
    tVH(i,j) = b->VH(i,j);
    rhs(i,j) = b->WL(i,j);
    }

    velcalc(p,b,pgc,b->UH,b->VH,b->WH,b->WL,2);

    SLICELOOP4
    {
    b->U(i,j) = tU(i,j);
    b->V(i,j) = tV(i,j);
    b->UH(i,j) = tUH(i,j);
    b->VH(i,j) = tVH(i,j);
    b->WL(i,j) = rhs(i,j);
    }

    face_velocities(p,b,pgc,b->WL);
}

void sflow_momentum_SI::sub_velocity(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // subgrid bathymetry (A 237 1): the velocities of the faces after the advection (and the eddy viscosity), fxV, fyV,
    // from those of the step before, fxU, fyU (q/H, cell_update_sub). Momentum balance of the water between the two
    // cell centres of a face without its volume balance (Stelling and Duinmeijer 2003):
    //     u* - u = dt sum_in Q_in/(area V_f) (u_in - u*),
    // Q_in the discharges into the control volume, the mean of the face discharges of t^n, u_in the velocity of the next
    // face upwind, V_f the mean volume of the two cells. u* implicit in the balance of the face: a mean of the velocities
    // around it, bounded for any time step and any volume (a cell the channel only clips has large faces and little water).
    // Through a contraction (a gap in a dike) the momentum balance with the volume of the wide cells gives velocities above
    // the head of the flow: there the energy balance, d(u^2/2)/dx = -g d eta/dx, where the flow slows down momentum
    if(p->geo_curv==1)
    {
    sub_velocity_curv(p,b,pgc);
    return;
    }

    const double dt = p->dt;

    auto id = [&](int a, int c) {return (a-p->imin)*p->jmax + c-p->jmin;};
    auto nu = [&](int a, int c) {return p->flagslice4[id(a,c)]>0 ? b->eddyv(a,c) : 0.0;};

    SLICELOOP1
    {
    fxV(i,j) = 0.0;

        if(Hx(i,j)>0.0)
        {
        const double u = fxU(i,j), v = 1.0/MAX(0.5*(WL0(i,j) + WL0(i+1,j)),1.0e-6);
        const double rx = dt/p->DXP[IP]*v, ry = dt/p->DYN[JP]*v;
        const double e = p->W2 + 0.5*(nu(i,j) + nu(i+1,j));
        const double ex = dt*e/(p->DXP[IP]*p->DXP[IP]), ey = dt*e/(p->DYN[JP]*p->DYN[JP]);
        double a = u, d = 1.0;

        auto in = [&](double q, double un, bool open, double c, double en)
        {
            if(!open)
            return;

        // en > 0: along the flow. Where it speeds up at least the rate of the energy head, (u_in + u)/2 dt/dx
        const double w = (q>0.0 && un*u>=0.0 && fabs(u)>fabs(un) ? MAX(q,0.5*fabs(u+un)*en) : MAX(q,0.0)) + c;
        a += w*un;
        d += w;
        };

        in( rx*0.5*(qxn(i-1,j) + qxn(i,j)),fxU(i-1,j),fabs(qxn(i-1,j))>0.0,ex,dt/p->DXP[IP]);
        in(-rx*0.5*(qxn(i,j) + qxn(i+1,j)),fxU(i+1,j),fabs(qxn(i+1,j))>0.0,ex,dt/p->DXP[IP]);
        in( ry*0.5*(qyn(i,j-1) + qyn(i+1,j-1)),fxU(i,j-1),Hx(i,j-1)>0.0 && p->flagslice4[id(i,j-1)]>0,ey,0.0);
        in(-ry*0.5*(qyn(i,j) + qyn(i+1,j)),fxU(i,j+1),Hx(i,j+1)>0.0 && p->flagslice4[id(i,j+1)]>0,ey,0.0);

        fxV(i,j) = a/d;
        }
    }

    SLICELOOP2
    {
    fyV(i,j) = 0.0;

        if(Hy(i,j)>0.0)
        {
        const double u = fyU(i,j), v = 1.0/MAX(0.5*(WL0(i,j) + WL0(i,j+1)),1.0e-6);
        const double ry = dt/p->DYP[JP]*v, rx = dt/p->DXN[IP]*v;
        const double e = p->W2 + 0.5*(nu(i,j) + nu(i,j+1));
        const double ey = dt*e/(p->DYP[JP]*p->DYP[JP]), ex = dt*e/(p->DXN[IP]*p->DXN[IP]);
        double a = u, d = 1.0;

        auto in = [&](double q, double un, bool open, double c, double en)
        {
            if(!open)
            return;

        // en > 0: along the flow. Where it speeds up at least the rate of the energy head, (u_in + u)/2 dt/dx
        const double w = (q>0.0 && un*u>=0.0 && fabs(u)>fabs(un) ? MAX(q,0.5*fabs(u+un)*en) : MAX(q,0.0)) + c;
        a += w*un;
        d += w;
        };

        in( ry*0.5*(qyn(i,j-1) + qyn(i,j)),fyU(i,j-1),fabs(qyn(i,j-1))>0.0,ey,dt/p->DYP[JP]);
        in(-ry*0.5*(qyn(i,j) + qyn(i,j+1)),fyU(i,j+1),fabs(qyn(i,j+1))>0.0,ey,dt/p->DYP[JP]);
        in( rx*0.5*(qxn(i-1,j) + qxn(i-1,j+1)),fyU(i-1,j),Hy(i-1,j)>0.0 && p->flagslice4[id(i-1,j)]>0,ex,0.0);
        in(-rx*0.5*(qxn(i,j) + qxn(i,j+1)),fyU(i+1,j),Hy(i+1,j)>0.0 && p->flagslice4[id(i+1,j)]>0,ex,0.0);

        fyV(i,j) = a/d;
        }
    }

    exchange1(p,pgc,fxV);
    exchange2(p,pgc,fyV);
}

void sflow_momentum_SI::sub_velocity_curv(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // sub_velocity on a curvilinear grid. The control volume of a face: the halves of its two cells; the discharges into it
    // the means of those of the faces times their lengths. The velocity that comes in is the vector of the face upwind, its
    // normal velocity (fxU, fyU) and along the face the mean of its two cells, taken along the normal of this face: a flow
    // that turns with the grid keeps its momentum
    const double dt = p->dt;

    auto id = [&](int a, int c) {return (a-p->imin)*p->jmax + c-p->jmin;};
    auto fluid = [&](int a, int c) {return p->flagslice4[id(a,c)]>0;};
    auto nu = [&](int a, int c) {return fluid(a,c) ? b->eddyv(a,c) : 0.0;};
    double nx,ny;

    // the velocity of the face (dir,a,c), normal velocity un, along (nx,ny)
    auto along = [&](int dir, int a, int c, double un)
    {
        double mx,my,ut = 0.0;
        int m = 0;
        fnorm(p,dir,a,c,mx,my);

        for(int q=0; q<2; ++q)
        {
        const int a2 = dir==1 ? a+q : a, c2 = dir==2 ? c+q : c;

            if(fluid(a2,c2) && p->wet[id(a2,c2)]==1)
            {
            ut += b->V(a2,c2)*mx - b->U(a2,c2)*my;
            ++m;
            }
        }

        ut /= double(MAX(m,1));
        return un*(mx*nx + my*ny) + ut*(mx*ny - my*nx);
    };

    auto velocity = [&](int dir, slice &H, slice &fU, slice &q, slice &qt)
    {
        const int di = dir==1 ? 1 : 0, dj = 1-di, od = 3-dir;
        const double u = fU(i,j), v = 2.0/MAX(carea(p,i,j)*WL0(i,j) + carea(p,i+di,j+dj)*WL0(i+di,j+dj),1.0e-6*(carea(p,i,j)+carea(p,i+di,j+dj)));
        const double dn = fdn(p,dir,i,j), L = MAX(flen(p,dir,i,j),1.0e-20), r = 0.5*dt*v;
        const double e = p->W2 + 0.5*(nu(i,j) + nu(i+di,j+dj));
        const double en0 = dt/dn, cn = dt*e/(dn*dn), ct = dt*e/(L*L);
        double a = u, d = 1.0;
        fnorm(p,dir,i,j,nx,ny);

        auto in = [&](double Q, int af, int cf, bool open, double c, double en)
        {
            if(!open)
            return;

        const double un = along(dir,af,cf,fU(af,cf));
        const double w = (Q>0.0 && un*u>=0.0 && fabs(u)>fabs(un) ? MAX(Q,0.5*fabs(u+un)*en) : MAX(Q,0.0)) + c;
        a += w*un;
        d += w;
        };

        auto Qn = [&](int a1, int c1) {return q(a1,c1)*flen(p,dir,a1,c1);};
        auto Qt = [&](int a1, int c1) {return qt(a1,c1)*flen(p,od,a1,c1);};

        in( r*(Qn(i-di,j-dj) + Qn(i,j)),i-di,j-dj,fabs(q(i-di,j-dj))>0.0,cn,en0);
        in(-r*(Qn(i,j) + Qn(i+di,j+dj)),i+di,j+dj,fabs(q(i+di,j+dj))>0.0,cn,en0);
        in( r*(Qt(i-dj,j-di) + Qt(i-dj+di,j-di+dj)),i-dj,j-di,H(i-dj,j-di)>0.0 && fluid(i-dj,j-di),ct,0.0);
        in(-r*(Qt(i,j) + Qt(i+di,j+dj)),i+dj,j+di,H(i+dj,j+di)>0.0 && fluid(i+dj,j+di),ct,0.0);

        return a/d;
    };

    SLICELOOP1
    fxV(i,j) = Hx(i,j)>0.0 ? velocity(1,Hx,fxU,qxn,qyn) : 0.0;

    SLICELOOP2
    fyV(i,j) = Hy(i,j)>0.0 ? velocity(2,Hy,fyU,qyn,qxn) : 0.0;

    exchange1(p,pgc,fxV);
    exchange2(p,pgc,fyV);
}

double sflow_momentum_SI::sub_edge(lexer *p, const bc_face &f)
{
    // the velocity of an open boundary face after the advection from the next face inside (sub_velocity), half a cell
    const bool xf = (f.cs==1 || f.cs==4);
    const int fi = f.fi + (f.cs==1 ? 1 : (f.cs==4 ? -1 : 0)), fj = f.fj + (f.cs==3 ? 1 : (f.cs==2 ? -1 : 0));
    const double u = xf ? fxU(f.fi,f.fj) : fyU(f.fi,f.fj), ui = xf ? fxU(fi,fj) : fyU(fi,fj);
    const double q = 0.5*(xf ? qxn(f.fi,f.fj) + qxn(fi,fj) : qyn(f.fi,f.fj) + qyn(fi,fj));
    const double w = MAX(-f.s*q,0.0)*p->dt/(0.5*f.dxn*MAX(WL0(f.i,f.j),1.0e-6));

    return (u + w*ui)/(1.0 + w);
}

double sflow_momentum_SI::sub_wave(lexer *p, fdm2D *b, int dir, double nx, double ny)
{
    // REEF3D::SEASTATE (A 750) with subgrid bathymetry: the wave force along the normal of the face (i,j) per length of the
    // face [m^2/s^2]: the mean of the two cells on the wet share of the face. The share of the face, not of the cells: on
    // a beach the whole momentum of the breaking waves reaches the water that is left in a cell, in a channel between dry
    // banks only the part that comes in over its width
    if(b->wave==nullptr)
    return 0.0;

    const int a = dir==1 ? i+1 : i, c = dir==1 ? j : j+1;
    const double e1 = b->eta(i,j), e2 = b->eta(a,c);
    const double e = MIN(e1,e2)>b->sg->face_bot(dir,i,j) ? 0.5*(e1+e2) : MAX(e1,e2);

    return 0.5*b->sg->fshare(dir,i,j,e)*((fwx(i,j) + fwx(a,c))*nx + (fwy(i,j) + fwy(a,c))*ny);
}

double sflow_momentum_SI::sub_kflux(lexer *p, fdm2D *b, int dir)
{
    // the mass flux of the dissipation (A 231) in the discharge of a face of the step: it moves water between the cells, not
    // the water of the face, and is no momentum. With it in the velocity of the face, K (|u|) drove itself in fast thin flow
    const double K = dir==1 ? kx(i,j) : ky(i,j);

    if(K<=0.0)
    return 0.0;

    const double dn = p->geo_curv==1 ? fdn(p,dir,i,j) : (dir==1 ? p->DXP[IP] : p->DYP[JP]);

    return K/dn*(dir==1 ? kjx(i,j) - etaI(i+1,j) + etaI(i,j) : kjy(i,j) - etaI(i,j+1) + etaI(i,j));
}

void sflow_momentum_SI::sub_stokes(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // vortex force (A 751 2) with subgrid bathymetry: the Stokes transport M of the waves per length of the face, the mean of the
    // two cells on the wet share of the face; none to dry cells and over the edges of the grid. Its divergence is the mass
    // source of the eta system. div(M) of the wave grid, interpolated to other cells (A 750 2), does not sum up to zero
    slice &Mx = b->wave->stokes_x(), &My = b->wave->stokes_y();
    const double r = b->wave->stokes_ramp(p);
    auto wet = [&](int a, int c) {const int q = (a-p->imin)*p->jmax + c-p->jmin; return p->flagslice4[q]>0 && p->wet[q]==1;};

    auto flux = [&](int dir)
    {
        const int a = dir==1 ? i+1 : i, c = dir==1 ? j : j+1;

        if(!wet(i,j) || !wet(a,c))
        return 0.0;

        const double e1 = b->eta(i,j), e2 = b->eta(a,c);
        const double e = MIN(e1,e2)>b->sg->face_bot(dir,i,j) ? 0.5*(e1+e2) : MAX(e1,e2);
        double nx = dir==1 ? 1.0 : 0.0, ny = 1.0-nx;

        if(p->geo_curv==1)
        fnorm(p,dir,i,j,nx,ny);

        return 0.5*r*b->sg->fshare(dir,i,j,e)*((Mx(i,j) + Mx(a,c))*nx + (My(i,j) + My(a,c))*ny);
    };

    for(i=-1; i<=p->knox; ++i)
    for(j=-1; j<=p->knoy; ++j)
    msx(i,j) = msy(i,j) = 0.0;

    SLICELOOP1
    if(Hx(i,j)>0.0)
    msx(i,j) = flux(1);

    SLICELOOP2
    if(Hy(i,j)>0.0)
    msy(i,j) = flux(2);

    exchange1(p,pgc,msx);
    exchange2(p,pgc,msy);
}

void sflow_momentum_SI::sub_faces(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // the velocities of the faces of the end of the step: the discharge over the area it was computed with; open boundary
    // faces; over a structure (A 238 1) the water keeps the velocity it has in the cell it comes from: its discharge over the
    // section below the level of that cell.  (It was b->U of that cell, which cell_update_sub forms with the area discharge
    // over velocity of this face: a small or, as the flow turned, a reversed velocity made that area huge or negative, the
    // cell before a weir reached 1e3 m/s)
    // Films (A 232): the last water of a cell that falls dry can leave through a face of less than a millimetre; its velocity
    // is at most that of the head between the cells (sqrt(2 g d eta)) or the one it had, as nothing else can speed it up
    auto film = [&](double u, double v, int a, int c)
    {
        const double de = MAX(fabs(b->eta(a,c) - b->eta(i,j)),fabs(eta0(a,c) - eta0(i,j)));
        const double um = MAX(fabs(v),sqrt(2.0*g*de));

        return qini ? MAX(-um,MIN(um,u)) : u;
    };

    SLICELOOP1
    {
    kjx(i,j) = Hx(i,j)>0.0 ? sub_kflux(p,b,1) : 0.0;
    fxU(i,j) = Hx(i,j)>0.0 ? (qx(i,j) - kjx(i,j))/Hx(i,j) : 0.0;

        if(Hx(i,j)>0.0 && Hx(i,j)<=p->A232)
        fxU(i,j) = film(fxU(i,j),fxV(i,j),i+1,j);
    }

    SLICELOOP2
    {
    kjy(i,j) = Hy(i,j)>0.0 ? sub_kflux(p,b,2) : 0.0;
    fyU(i,j) = Hy(i,j)>0.0 ? (qy(i,j) - kjy(i,j))/Hy(i,j) : 0.0;

        if(Hy(i,j)>0.0 && Hy(i,j)<=p->A232)
        fyU(i,j) = film(fyU(i,j),fyV(i,j),i,j+1);
    }

    for(const bc_face &f : bcf)
    {
        const bool xf = (f.cs==1 || f.cs==4);
        const double q = xf ? qx(f.fi,f.fj) : qy(f.fi,f.fj);
        double A = b->sg->area(xf ? 1 : 2,f.fi,f.fj,b->eta(f.i,f.j));

        // inflow through a level face: the area below the level of the edge its discharge was computed with, the level inside
        // can be far lower at a shore (the velocity of q over that thin section ran away through the velocity head of the edge)
        if(f.s*q>0.0)
        A = MAX(A,xf ? Hx(f.fi,f.fj) : Hy(f.fi,f.fj));

        (xf ? fxU(f.fi,f.fj) : fyU(f.fi,f.fj)) = A>p->A244 ? q/A : 0.0;
    }

    if(b->struc!=nullptr)
    {
        SLICELOOP1
        if(b->struc->side(i,j,2))
        {
        const double A = b->sg->area(1,i,j,qx(i,j)>=0.0 ? b->eta(i,j) : b->eta(i+1,j));
        fxU(i,j) = A>p->A244 ? qx(i,j)/A : 0.0;
        }

        SLICELOOP2
        if(b->struc->side(i,j,4))
        {
        const double A = b->sg->area(2,i,j,qy(i,j)>=0.0 ? b->eta(i,j) : b->eta(i,j+1));
        fyU(i,j) = A>p->A244 ? qy(i,j)/A : 0.0;
        }
    }

    exchange1(p,pgc,fxU);
    exchange2(p,pgc,fyU);
    exchange1(p,pgc,kjx);
    exchange2(p,pgc,kjy);
}

void sflow_momentum_SI::cell_update_sub(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // subgrid bathymetry (A 237 1): the discharge of a cell is the mean of its faces, its velocity that discharge over the
    // mean of their areas
    sub_faces(p,b,pgc);

    auto mean = [](double q1, double m1, double A1, double q2, double m2, double A2, double &q, double &u)
    {
        q = 0.5*(q1+q2);
        u = A1+A2>0.0 ? (m1+m2)/(A1+A2) : 0.0;
    };

    // curvilinear grid: per index direction the discharge and the area of the two faces along their mean normal, the cell
    // vectors from the two
    const bool cv = p->geo_curv==1;

    // the discharge that moves with the velocity of the face, without the mass flux of the dissipation (sub_kflux)
    auto mx = [&](int a, int c) {return qx(a,c) - kjx(a,c);};
    auto my = [&](int a, int c) {return qy(a,c) - kjy(a,c);};

    auto Ax = [&](int a, int c) {return fabs(fxU(a,c))>1.0e-12 ? mx(a,c)/fxU(a,c) : Hx(a,c);};
    auto Ay = [&](int a, int c) {return fabs(fyU(a,c))>1.0e-12 ? my(a,c)/fyU(a,c) : Hy(a,c);};

    SLICELOOP4
    {
        if(p->wet[IJ]==1 && cv)
        {
            double Q[2], U[2], nx[2], ny[2];

            for(int k=0; k<2; ++k)
            {
            const int a = k==0 ? i-1 : i, c = k==1 ? j-1 : j;
            const double l1 = flen(p,k+1,a,c), l2 = flen(p,k+1,i,j);
            const double q1 = (k==0 ? qx(a,c) : qy(a,c))*l1, q2 = (k==0 ? qx(i,j) : qy(i,j))*l2;
            const double A = (k==0 ? Ax(a,c) : Ay(a,c))*l1 + (k==0 ? Ax(i,j) : Ay(i,j))*l2;
            double x1,y1,x2,y2;
            fnorm(p,k+1,a,c,x1,y1);
            fnorm(p,k+1,i,j,x2,y2);
            const double l = MAX(sqrt((x1+x2)*(x1+x2) + (y1+y2)*(y1+y2)),1.0e-20);
            nx[k] = (x1+x2)/l;
            ny[k] = (y1+y2)/l;
            Q[k] = (q1+q2)/MAX(l1+l2,1.0e-20);
            U[k] = A>0.0 ? ((k==0 ? mx(a,c) : my(a,c))*l1 + (k==0 ? mx(i,j) : my(i,j))*l2)/A : 0.0;
            }

            const double D = nx[0]*ny[1] - ny[0]*nx[1];
            b->UH(i,j) = (Q[0]*ny[1] - Q[1]*ny[0])/D;
            b->VH(i,j) = (nx[0]*Q[1] - nx[1]*Q[0])/D;
            tU(i,j) = (U[0]*ny[1] - U[1]*ny[0])/D;
            tV(i,j) = (nx[0]*U[1] - nx[1]*U[0])/D;
        }

        else
        if(p->wet[IJ]==1)
        {
        mean(qx(i-1,j),mx(i-1,j),Ax(i-1,j),qx(i,j),mx(i,j),Ax(i,j),b->UH(i,j),tU(i,j));
        mean(qy(i,j-1),my(i,j-1),Ay(i,j-1),qy(i,j),my(i,j),Ay(i,j),b->VH(i,j),tV(i,j));
        }

        else
        b->UH(i,j) = b->VH(i,j) = tU(i,j) = tV(i,j) = 0.0;

    b->WH(i,j) = 0.0;
    tUH(i,j) = b->UH(i,j);
    tVH(i,j) = b->VH(i,j);
    rhs(i,j) = b->WL(i,j);
    }

    // ghost cells and face diagnostics; the interior is kept
    velcalc(p,b,pgc,b->UH,b->VH,b->WH,b->WL,2);

    SLICELOOP4
    {
    b->U(i,j) = tU(i,j);
    b->V(i,j) = tV(i,j);
    b->UH(i,j) = tUH(i,j);
    b->VH(i,j) = tVH(i,j);
    b->WL(i,j) = rhs(i,j);
    }

    exchange4(p,pgc,b->U);
    exchange4(p,pgc,b->V);
    face_velocities(p,b,pgc,b->WL);
}

// The numerical beach (B 99 1/2, B 107, B 520 1/2) multiplies the level and the velocities with its weights r once per step
// here, but in every stage of the explicit step. A large step would damp less per time: at a tenth of the steps the waves of
// a ship that starts came back from the end of the canal (validation 71). The weights are therefore taken to the power
//   f = 11/6 dt/dte,
// dte the explicit step at the Courant number 0.5, 11/6 the share of the three stages of RK3 (iowave_stage.cpp); not below 1.
double sflow_momentum_SI::beach_dte = 0.0;

double sflow_momentum_SI::beach_factor(double dt, double dte)
{
    return dte>0.0 ? MAX(1.0,11.0/6.0*dt/dte) : 1.0;
}

double sflow_momentum_SI::beach_dt(lexer *p, fdm2D *b, ghostcell *pgc)
{
    double s = 0.0;

    for(int ii=0; ii<p->knox; ++ii)
    for(int jj=0; jj<p->knoy; ++jj)
    {
        const int q = (ii-p->imin)*p->jmax + jj-p->jmin;

        if(p->flagslice4[q]<=0)
        continue;

        const double c = sqrt(fabs(p->W22)*MAX(b->depth.V[q],0.0));

        if(p->geo_curv==1)
        s = MAX(s,c*sqrt(2.0*sflow_curv::inv2(p,ii,jj)));

        else
        s = MAX(s,c/p->DXN[ii+marge] + (p->j_dir==1 ? c/p->DYN[jj+marge] : 0.0));
    }

    s = pgc->globalmax(s);

    return s>0.0 ? 0.5/s : 0.0;
}

void sflow_momentum_SI::relax(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // relaxation zones (B 98 2, B 99 1/2, B 520 1/2), once per step: eta, then U, V with
    // the new water depth; the targets of the end of the step with B 95
    // (the zone weight acts once per step instead of once per RK stage)
    vrelax = 0.0;

    if(p->B98!=2 && p->B99!=1 && p->B99!=2 && p->B90==0)
    return;

    if(p->B95!=0.0 && p->B98==2)
    pflow->wavegen_2D_stage(p,b,pgc,p->simtime+p->dt);

    if(!patch && beach_dte<=0.0)
    beach_dte = beach_dt(p,b,pgc);

    pflow->beach_step(p,beach_factor(p->dt,beach_dte));

    SLICELOOP4
    {
    tUH(i,j) = b->UH(i,j);
    tVH(i,j) = b->VH(i,j);
    rhs(i,j) = b->WL(i,j);
    }

    pflow->eta_relax(p,pgc,b->eta);

    SLICELOOP4
    {
    b->WL(i,j) = MAX(b->eta(i,j) + b->depth(i,j), 0.0);
    b->eta(i,j) = b->WL(i,j) - b->depth(i,j);
    }

    pflow->um_relax(p,pgc,b->U,b->UH,b->WL);
    pflow->vm_relax(p,pgc,b->V,b->VH,b->WL);

    // non-hydrostatic pressure (A 220 2/3): W and P as the explicit stages
    if(nh)
    {
    pflow->wm_relax(p,pgc,b->W,b->WH,b->WL);
    pflow->pm_relax(p,pgc,b->press);
    }

    SLICELOOP4
    vrelax += (b->WL(i,j) - rhs(i,j))*carea(p,i,j);

    cell_faces(p,b,pgc);

    if(!patch)
    vrelax = pgc->globalsum(vrelax);
}

void sflow_momentum_SI::cell_faces(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // the face discharges follow the change of the cell discharges since tUH, tVH
    SLICELOOP4
    {
    dUH(i,j) = b->UH(i,j) - tUH(i,j);
    dVH(i,j) = (b->VH(i,j) - tVH(i,j))*p->y_dir;
    }

    exchange4(p,pgc,dUH);
    exchange4(p,pgc,dVH);

    if(p->geo_curv==1)
    {
        double nx,ny;

        SLICELOOP1
        if(Hx(i,j)>0.0)
        {
        fnorm(p,1,i,j,nx,ny);
        qx(i,j) += 0.5*(dUH(i,j) + dUH(i+1,j))*nx + 0.5*(dVH(i,j) + dVH(i+1,j))*ny;
        }

        SLICELOOP2
        if(Hy(i,j)>0.0)
        {
        fnorm(p,2,i,j,nx,ny);
        qy(i,j) += 0.5*(dUH(i,j) + dUH(i,j+1))*nx + 0.5*(dVH(i,j) + dVH(i,j+1))*ny;
        }
    }

    else
    {
    SLICELOOP1
    if(Hx(i,j)>0.0)
    qx(i,j) += 0.5*(dUH(i,j) + dUH(i+1,j));

    if(p->j_dir==1)
    SLICELOOP2
    if(Hy(i,j)>0.0)
    qy(i,j) += 0.5*(dVH(i,j) + dVH(i,j+1));
    }

    exchange1(p,pgc,qx);
    exchange2(p,pgc,qy);
}

void sflow_momentum_SI::hull_cross(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // X 402 3: the cross flow below the hull on the discharge of the end of the step (sixdof_sflow::cross_stage), the cells
    // and, for the explicit part of the next step, the faces
    SLICELOOP4
    {
    tUH(i,j) = b->UH(i,j);
    tVH(i,j) = b->VH(i,j);
    }

    if(p6dof->sflow_hull_cross_SI(p,b,pgc,hdr,b->WL,b->UH,b->VH))
    cell_faces(p,b,pgc);
}

void sflow_momentum_SI::hull_cross_grid(lexer *p, fdm2D *b, ghostcell *pgc, sixdof_sflow *ship6)
{
    // one grid of the mesh refinement (sflow_amr::ship_cross_SI)
    SLICELOOP4
    {
    tUH(i,j) = b->UH(i,j);
    tVH(i,j) = b->VH(i,j);
    }

    ship6->cross_apply(p,b,hdr,b->WL,b->UH,b->VH,true);
    cell_faces(p,b,pgc);
}

void sflow_momentum_SI::log(lexer *p, fdm2D *b, ghostcell *pgc)
{
    double vol=0.0;

    SLICELOOP4
    vol += b->WL(i,j)*carea(p,i,j);

    vol = pgc->globalsum(vol);

    if(p->mpirank==0)
    silog<<p->count<<" "<<setprecision(10)<<p->simtime+p->dt<<" "<<p->dt<<" "<<setprecision(16)<<vol<<" "
         <<Qin<<" "<<Qout<<" "<<vrelax<<" "<<psi->iter<<" "<<wd_iter<<" "<<wd_cells<<"\n";
}

double sflow_momentum_SI::div(lexer *p, slice &fx, slice &fy)
{
    // divergence of face discharges (per unit face length, along the face normals)
    if(p->geo_curv==1)
    return (fx(i,j)*flen(p,1,i,j) - fx(i-1,j)*flen(p,1,i-1,j) + fy(i,j)*flen(p,2,i,j) - fy(i,j-1)*flen(p,2,i,j-1))/carea(p,i,j);

    double d = (fx(i,j) - fx(i-1,j))/p->DXN[IP];

    if(p->j_dir==1)
    d += (fy(i,j) - fy(i,j-1))/p->DYN[JP];

    return d;
}

void sflow_momentum_SI::exchange1(lexer *p, ghostcell *pgc, slice &f)
{
    // MPI only: the first face of a partition belongs to the neighbour, physical
    // boundary faces are set by bc_setup
    if(p->mpi_size>1 || p->periodic2==2)
    {
    pgc->gcslparax(p,f,1);
    pgc->gcslparacox(p,f,14);
    }
}

void sflow_momentum_SI::exchange2(lexer *p, ghostcell *pgc, slice &f)
{
    if((p->mpi_size>1 || p->periodic2==2) && p->j_dir==1)
    {
    pgc->gcslparax(p,f,2);
    pgc->gcslparacox(p,f,14);
    }
}

void sflow_momentum_SI::exchange4(lexer *p, ghostcell *pgc, slice &f)
{
    if(p->mpi_size>1 || p->periodic2==2)
    {
    pgc->gcslparax(p,f,4);
    pgc->gcslparacox(p,f,14);
    }
}

double sflow_momentum_SI::flen(lexer *p, int dir, int ii, int jj)
{
    // length of face i+1/2 (dir 1) or j+1/2 (dir 2) of cell (ii,jj)
    if(p->geo_curv==1)
    return dir==1 ? p->LEN1[(ii-p->imin)*p->jmax + (jj-p->jmin)] : p->LEN2[(ii-p->imin)*p->jmax + (jj-p->jmin)];

    if(dir==1)
    return p->j_dir==1 ? p->DYN[jj+marge] : 1.0;

    return p->DXN[ii+marge];
}

double sflow_momentum_SI::fdn(lexer *p, int dir, int ii, int jj)
{
    // distance of the two cell centres of the face along its normal
    if(p->geo_curv==1)
    {
    const double dn = sflow_curv::dnorm(p,dir,ii,jj);
    return dn>1.0e-12 ? dn : 1.0e-12;
    }

    return dir==1 ? p->DXP[ii+marge] : p->DYP[jj+marge];
}

double sflow_momentum_SI::carea(lexer *p, int ii, int jj)
{
    if(p->geo_curv==1)
    return p->AREA2D[(ii-p->imin)*p->jmax + (jj-p->jmin)];

    return p->DXN[ii+marge]*p->DYN[jj+marge];
}

void sflow_momentum_SI::fnorm(lexer *p, int dir, int ii, int jj, double &nx, double &ny)
{
    // unit normal of the face towards +i (dir 1) / +j (dir 2)
    if(p->geo_curv==1)
    {
    double len;
    sflow_curv::normal(p,dir,ii,jj,nx,ny,len);
    return;
    }

    nx = dir==1 ? 1.0 : 0.0;
    ny = dir==1 ? 0.0 : 1.0;
}

void sflow_momentum_SI::hull_level(lexer *p, fdm2D *b)
{
    hull = p->X10==3 && p6dof->sflow_hull_SI(p,b,hkr,hzd,hdr,he0);
}

// eta^{n+1} of the solution phi below a rigid hull
slice& sflow_momentum_SI::hull_eta(lexer *p)
{
    SLICELOOP4
    tU(i,j) = (etaI(i,j) - hkr(i,j)*hzd(i,j))/(1.0 + hkr(i,j));

    return tU;
}

void sflow_momentum_SI::ship_level(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // X 10 3: the ship pressure of the step (sixdof_sflow::sflow_press_step, of the time n+theta) as the
    // surface level it holds, -p/(rho g); the stored pressure is minus the pressure on the water
    ship = p6dof->sflow_press_step(p,sps);
    p6dof->sflow_press_start(p,spn);

    // X 402 2/3: the rigid hull presses back with e = k (eta + zd), theta e^{n+1} + (1-theta) e^n as the water level
    // (6DOF_sflow_rigid.cpp). The eta system takes phi = eta^{n+1} + e^{n+1} in place of eta^{n+1}: only its storage changes,
    // eta = (phi - k zd)/(1 + k) (si_assemble, si_rhs); the gradients of the faces and cells are those of phi, and those of
    // t^n (gx0, gy0) of eta^n + e^n
    hull_level(p,b);

    if(ship)
    for(int ii=p->imin; ii<p->imin+p->imax; ++ii)
    for(int jj=p->jmin; jj<p->jmin+p->jmax; ++jj)
    {
    sps(ii,jj) = -sps(ii,jj)/(p->W1*g);
    spn(ii,jj) = -spn(ii,jj)/(p->W1*g);
    }

    // ice floes (A 380): the floes to the end of the step, the level of their pressure p/(rho g)
    if(b->ice!=nullptr)
    {
    if(!ship)
    for(int n=0; n<p->imax*p->jmax; ++n)
    sps.V[n] = 0.0;

    b->ice->step_SI(p,b,pgc,sps);
    ship = true;

    for(int n=0; n<p->imax*p->jmax; ++n)
    spn.V[n] = sps.V[n];
    }

    exchange4(p,pgc,sps);
    exchange4(p,pgc,spn);
}
