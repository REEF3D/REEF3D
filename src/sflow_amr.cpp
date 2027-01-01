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

#include"sflow_curv.h"
#include"ks_map.h"
#include"reef3d_mpmd.h"
#include"sflow_amr.h"
#include"sflow_turbulence.h"
#include"solver2D.h"
#include"seastate_sflow.h"
#include"hydro_sflow.h"
#include"gcsl_yskip.h"
#include"reefckpt.h"
#include"sflow_boussinesq.h"
#include"lexer.h"
#include"fdm2D.h"
#include"hydro_raster.h"
#include"sflow_subgrid.h"
#include"ghostcell.h"
#include"lagoon_output.h"
#include"slice.h"
#include"sflow_HLL.h"
#include"sflow_signal_speed.h"
#include"sflow_reconstruct_hires.h"
#include"sflow_reconstruct_weno.h"
#include"sflow_diffusion_void.h"
#include"sflow_hydrostatic.h"
#include"sflow_eta.h"
#include"sflow_forcing.h"
#include"sflow_momentum_RK3.h"
#include"sflow_momentum_SI.h"
#include"sflow_pjm_lin.h"
#include"sflow_pjm_quad.h"
#include"sflow_ediff.h"
#include"sflow_idiff.h"
#include"sflow_amr_ship.h"
#include"sflow_amr_linesolve.h"
#include"6DOF_sflow.h"
#include"reefmg_core.h"
#include"reefmg2D.h"
#include"ioflow_void.h"
#include"patchBC_void.h"
#include"ioflow_amr_block.h"
#include"geo_mesh.h"
#include<cmath>
#include<mpi.h>
#include<iomanip>
#include<cstdio>
#include<sys/stat.h>
#include<sys/types.h>

namespace
{
// floor(a/2^l) for negative a as well
inline int fsh(int a, int l) { return (a>=0) ? (a>>l) : -(((-a)-1)>>l)-1; }

inline double mmod(double a, double b)
{
    if(a*b<=0.0)
    return 0.0;
    return fabs(a)<fabs(b)?a:b;
}

// index of cell (i,j) in the lexer 2D arrays (wet, flagslice4)
inline int lij(const lexer *q, int ii, int jj) { return (ii-q->imin)*q->jmax + (jj-q->jmin); }

// bed roughness of a cell: B 50, with B 58 1 the map ./ks-map.dat at the cell centroid (ks_map.h)
double ks_at(lexer *q, int ii, int jj)
{
    if(q->B58!=1)
    return q->B50;

    const double x = q->geo_curv==1 ? q->XC2D[lij(q,ii,jj)] : q->XP[ii+q->marge];
    const double y = q->geo_curv==1 ? q->YC2D[lij(q,ii,jj)] : q->YP[jj+q->marge];
    return ks_map::get(q).at(x,y,q->B50);
}

// switches the MPI exchange of the ghostcell class off while patch kernels run
typedef reefamr_comms_off comms_off;
}

sflow_amr::sflow_amr(lexer *p, fdm2D *b, ghostcell *pgc, patchBC_interface *ppBC, sixdof *pp6dof, ioflow *ppflow,
                     sflow_HLL *pphll, sflow_momentum_RK3 *ppmom) : reefamr(p,pgc), eps(1.0e-6)
{
    b0 = b;
    pBC = ppBC;
    p6dof = pp6dof;
    phll0 = pphll;
    pmom0 = ppmom;

    // G 7 defaults to 0 (one time step for all levels, as in the other models); subcycling only with an explicit G 7 1.
    // G 14 not given (-1): 2, the largest rectangles, merged where their box computes fewer cells (validation 09)
    if(p->G14<0)
    p->G14 = 2;

    reefamr_param q;
    q.name = "SFLOW AMR";
    q.maxlev = p->G1;
    q.regrid = p->G2;
    q.nbuf = MAX(p->G3,0);
    tol_eta = p->G20;
    shore = p->G22;
    // second difference of the surface (G 21), breaking (G 23 1 with A 246 1/2): as fnpf_amr
    tol_curv = MAX(p->G21,0.0);
    flagbreak = (p->G23==1 && p->A246>=1);
    // the shoreline of the fine bed (G 61, with G 60 1 on a Cartesian grid without S 10: fbed_on)
    tol_bed = (p->G61>0.0 && fbed_on(p) && p->geo_mb==0 && p->S10==0) ? p->G61 : 0.0;
    q.tile = MAX(p->G4,4);
    q.tile += q.tile%2;
    q.nest = 3;
    q.keep = MIN(MAX(p->G5,0),250);

    // A 210 12/13 with A 220 2/3: a new patch starts from the coarse solution where it did not overlap an old one; the
    // fine grid answers that state with short waves that the semi-implicit step does not damp (the explicit HLL step
    // does), which is unstable with tiles that come and go every few regrids: tiles kept for at least 20 regrids
    // (open: still unstable with many flagged cells, G 20 0.001 on the Beji & Battjes bar)
    if(p->A226==1 && (p->A220==2 || p->A220==3) && p->G2>0 && q.keep<20)
    {
    q.keep = 20;
    if(p->mpirank==0)
    cout<<"SFLOW AMR with A 210 11/12/13 and A 220 "<<p->A220<<": refined tiles kept for 20 regrids after their last flag (G 5 "<<p->G5<<" raised)"<<endl;
    }
    // the coarse faces next to a finer patch also on the grids that compute them around their box: the
    // wet-dry update of a stage reads the new state of the cells around the box, which otherwise depended
    // on which grid holds the face (another partition, another layout of the patches)
    q.ring = true;

    // cells computed beyond the patch box: the wet-dry step of a stage needs the new state
    // two cells further out, the discharge limiter (B 60, G 54) three
    // (non-hydrostatic without the shallow-water switch A 221: the deep flag needs the
    // wet state three cells further out; the dispersion correction of A 220 3 two more:
    // without them a patch cut at a partition edge sees a 4e-4 relative difference to the serial run)
    // (Boussinesq A 220 4: the dispersive operators reach three cells, the flux M five through the
    // reconstruction; u_a is solved on the leaf cells of all levels together, bous_solve)
    q.ext = (p->B60>=1 || p->G54>0) ? 3 : 2;
    if(p->A220>=1 && p->A220<=3 && p->A221==0)
    q.ext = 4;
    if(p->A220==3 && p->A224>1.0)
    q.ext += 2;
    if(p->A220==4)
    q.ext = 6;

    nh = (p->A220>=1 && p->A220<=3) ? 1 : 0;
    bous = (p->A220==4) ? 1 : 0;
    if(bous==1)
    pmom0->bous_amr = this;
    NV = bous==1 ? 17 : 13;
    film = p->A244;
    IPW = NV-3;
    ISF = NV-2;
    ISC = NV-1;

    // the patch arrays reach EXT + margin fine cells beyond the patch: the coarser level has to
    // cover them
    if(q.ext>4)
    q.nest = MAX(q.nest,(q.ext+p->margin+1)/2);
    nh_it_total = nh_solves = 0;
    nh_it_last = 0;
    sub = 0;
    hstage = 0;
    tint = -1.0;
    nh_rebuild0 = true;

    // moving body (X 10 2: direct forcing, X 10 3: pressure of the ship)
    shipmode = 0;
    ship6 = nullptr;
    if(p->X10==2 || p->X10==3)
    {
        ship6 = dynamic_cast<sixdof_sflow*>(pp6dof);
        if(ship6!=nullptr)
        shipmode = p->X10;

        if(shipmode==3)
        ship6->rigid_press = [this,p,pgc]() -> slice& {return ship_rigid_press(p,pgc);};
    }

    // turbulence k-epsilon / k-omega (A 260 1/2): every patch has its own model (sflow_amr_turb.cpp); Cartesian grids
    // without multi-block
    turb = ((p->A260==1 || p->A260==2) && p->geo_mb==0 && p->geo_curv==0) ? 1 : 0;

    // boxes only: static patches
    if(tol_eta<=0.0 && tol_curv<=0.0 && tol_bed<=0.0 && !flagbreak && shore==0 && (p->G12==0 || shipmode==0))
    q.regrid = 0;

    // refinement boxes (G 10), no refinement in the G 11 boxes and next to in- and outflow
    for(int k=0; k<p->G10; ++k)
    {
        q.rbox.push_back(p->G10_xs[k]); q.rbox.push_back(p->G10_xe[k]);
        q.rbox.push_back(p->G10_ys[k]); q.rbox.push_back(p->G10_ye[k]);
    }
    for(int k=0; k<p->G11; ++k)
    {
        q.fbox.push_back(p->G11_xs[k]); q.fbox.push_back(p->G11_xe[k]);
        q.fbox.push_back(p->G11_ys[k]); q.fbox.push_back(p->G11_ye[k]);
    }
    q.ioband = 4;

    // G 14 1: the largest rectangles of marked tiles as patches (reefamr_regrid.cpp, tile_rects)
    // G 14 1: the largest rectangles of marked tiles as patches (reefamr_regrid.cpp, tile_rects); G 14 2: these merged
    // over unmarked tiles where the box computes fewer cells (cluster_tiles): fewer, larger patches
    q.rects = (p->G14==1 || p->G14==2) ? p->G14 : 0;

    // no refinement in the relaxation zones of the wave generation and the numerical beach (B 98 2,
    // B 99 1/2, B 107, B 108, B 520): the patches run without the in- and outflow (pflow_of), so their
    // cells are not relaxed, and the restriction would replace the relaxed level-0 cells by them
    if(ppflow!=nullptr)
    {
        const size_t n0 = q.fbox.size();
        ppflow->relax_boxes(p,q.fbox);
        nrelax = int((q.fbox.size()-n0)/4);
    }

    // refinement around the moving body (G 12 margin, G 13 wake wedge)
    q.zones = (shipmode>0 && p->G12>0);
    q.zr = p->G12_r;
    q.zL = p->G13_L;
    q.za = p->G13_a;

    // several ranks (G 40 1): the patches are placed for the load of the ranks; parents and old
    // patches on other ranks are reached through the block plans and old_run of the core.  With the
    // moving body (X 10 2/3) the level-0 level set below the patches comes from the ranks that hold it
    // (ship_fs_exchange); the draft and the pressure are evaluated on the patch itself
    q.place = (p->G40>=1 && p->mpi_size>1) ? (p->G40>=3 ? 1 : MIN(p->G40,2)) : 0;     // (G 40 3, the owner placement of CFD: as 1 here)
    q.rebalance = 0.1;

    configure(q);

    printcount_amr = 0;
    printtime_amr = 0.0;
    m0 = 0.0;
    for(int k=0; k<10; ++k)
    tm[k]=0.0;

    prof = (std::getenv("REEF3D_AMR_PROFILE")!=nullptr);
    for(int k=0; k<8; ++k)
    tp[k]=0.0;
    for(int l=0; l<NPL; ++l)
    {
        tlv[l]=0.0;
        for(int k=0; k<6; ++k)
        cu[l][k]=0.0;
    }

    // the in- and outflow of the patches without open faces: no patch boundary conditions either (B 440-442 act on
    // level 0, the refinement keeps off their faces; with the patchBC of level 0 the patches would apply its faces,
    // indices of level 0, to their own fields and call its global sums)
    pBC_void = new patchBC_void(p);
    pflow_void = new ioflow_v(p,pgc,pBC_void);

    phll0->amr = this;
    phll0->amr_id = 0;
}

sflow_amr::~sflow_amr()
{
    free_patches();

    for(auto v : nh0_v)
    delete v;
    told_free(told0);
    delete nhmg0;
    delete nhr0;
    delete sfs0;
    delete shp0;
    delete shz0;
}

// --------------------------------------------------------------------- grids
sflow_amr::gh sflow_amr::grid(int g)
{
    gh r;
    if(g<0)
    {
        r.q = p0; r.b = b0; r.m = pmom0;
        r.oi = O0i; r.oj = O0j;
        return r;
    }
    sflow_amr_patch *c = SP(g);
    r.q = c->pp; r.b = c->b; r.m = c->pmom;
    r.oi = c->I0-EXT; r.oj = c->J0-EY;
    return r;
}

// --------------------------------------------------------------------- setup
void sflow_amr::ini(lexer *p, fdm2D *b, ghostcell *pgc)
{
    if(maxlev<1 && p->geo_mb==0)
    return;

    // scope
    int ok=1;
    if(p->A220<0 || p->A220>4) ok=0;
    if(p->A210==2 && si==0) ok=0;
    // semi-implicit free surface (A 210 12/13): one global time step (sflow_amr_si.cpp); the ship pressure X 10 3 on
    // Cartesian grids, the pressure of the step on the patches (sflow_amr::si_step)
    // A 220 2/3: the coupled eta-P system over the leaf cells (sflow_amr_sinh.cpp), Cartesian, without multi-block
    if(si==1 && ((p->A220!=0 && !((p->A220==2 || p->A220==3) && p->geo_mb==0 && p->geo_curv==0)) || p->G7==1 || (p->X10!=0 && p->X10!=3))) ok=0;
    if(si==1 && p->X10==3 && (p->geo_mb>0 || p->geo_curv==1)) ok=0;
    // the algebraic eddy viscosity of every grid (sflow_ediff); k-epsilon / k-omega with a model on every patch
    // (sflow_amr_turb.cpp), Cartesian without multi-block
    if(p->A260!=0 && p->A260!=3 && p->A260!=4 && turb==0) ok=0;
    // sediment transport (S 10 1): bed load, Exner (S 31 1/2, S 32 1/2), sand slide, no fractions (sflow_amr_sed.cpp)
    if(p->S10!=0 && (p->S10!=1 || p->S51>0 || p->S31==3 || p->S32>=3)) ok=0;
    if(p->X10>3) ok=0;
    if(p->W90!=0) ok=0;
    if(p->A246==4) ok=0;                                           // breaking with crest tracking: one grid (sflow_breaking_kb)
    if(p->j_dir!=1 && (p->geo_mb>0 || p->geo_curv==1)) ok=0;     // 2D grid (one cell in y): Cartesian

    // multi-block grid (G 50 1, DIVEMesh R 20 1): hydrostatic, without subcycling; moving bodies X 10 2/3 (P5c: the
    // body on the blocks 1.. as on the patches, sflow_amr_ship.cpp)
    if(p->geo_mb>0)
    {
        if(p->A220!=0) ok=0;
        if(p->G7==1) ok=0;
        if(p->X10!=0 && p->X10!=2 && p->X10!=3) ok=0;
        if(ok==0)
        {
            if(p->mpirank==0)
            cout<<"!!! SFLOW multi-block grid: only for A 246 0-2, A 220 0, A 210 3 or 11/12/13, A 260 0/3/4, S 10 0/1 (S 51 0, S 31 1/2, S 32 1/2), X 10 0/2/3 (A 210 11/12/13: X 10 0), W 90 0, without G 7 1 !!!"<<endl;
            exit(1);
        }
    }

    if(ok==0)
    {
        if(p->mpirank==0)
        cout<<"SFLOW AMR (G 1): only for A 246 0-2, A 220 0-4, A 210 3 or 11/12/13 (A 210 11/12/13: A 220 0 or 2/3 Cartesian without multi-block, X 10 0 or 3 (Cartesian), without G 7 1), A 260 0-4 (1/2 Cartesian), S 10 0/1 (S 51 0, S 31 1/2, S 32 1/2), X 10 0-3, W 90 0, and with one cell in y Cartesian -- refinement switched off"<<endl;
        maxlev=0;
        return;
    }

    // subcycling (G 7 1, sflow_amr_sub.cpp): hydrostatic, non-hydrostatic (A 220 1-3: level solves
    // and synchronisation projections) and Boussinesq (A 220 4: u_a per level), sflow_amr_subnh.cpp;
    // the moving body (X 10 2/3) on the patches linear in time within the level-0 step
    // (sflow_amr_ship.cpp)
    sub = (p->G7==1) ? 1 : 0;

    // subcycling with waves from a relaxation zone (B 98 2): level 0 takes larger steps than the finest level, and the
    // relaxation of B 95 0 depends on the number of steps.  The step-size consistent relaxation with the reference
    // step of the finest level (B 95 -1) is taken unless a reference step B 95 > 0 is given.  The finest level takes
    // sub_nfine() steps per step of level 0, not always 2^G1 (sub_choose): its step is set as the reference step at
    // the start of every level-0 step (sub_begin)
    if(sub==1 && p->B98==2 && p->B95<=0.0)
    {
        if(p->B95==0.0 && p->mpirank==0)
        cout<<"SFLOW AMR: G 7 1 with a wave relaxation zone (B 98 2): B 95 -1 (step-size consistent relaxation)"<<endl;
        p->B95 = -1.0;
        b95_fine = true;
    }

    // hierarchy: rank boxes, tiles, level-0 flags, no-refinement cells
    setup(p,pgc);

    // fine bed of the refined levels (G 60 1: amr-bed.dat, 2: the geometry of the grid file)
    if(p->G60==1 || p->G60==2)
    fbed_read(p,pgc);

    // G 60 2: the solid flags of the refined levels from the geometry (before the first patches)
    if(p->G60==2)
    fsolid_build(p,pgc);

    // bed and still water depth in the level-0 halo (the fine bed is prolonged from it)
    pgc->gcslparax(p,b->bed,4);
    pgc->gcslparax(p,b->depth,4);

    // shoreline: restricted water surface of the covered level-0 cells
    sfs0 = new slice4(p);
    std::fill(sfs0->V,sfs0->V+(size_t)p->imax*p->jmax,NAN);
    b->shore = sfs0->V;

    // multi-block grid: blocks 1.. as level-0 patches, their initial state, the fill plans
    if(p->geo_mb>0)
    {
        blocks_setup(p,pgc);
        blocks_ini(p,pgc);
        blocks_plans(pgc);
        cache_stage(0);
        fill_level0(pgc,0);

        // S 10: the sediment of the blocks starts from their bed
        if(p->S10==1)
        for(int id : lev[0])
        sed_patch_ini(pgc,*SP(id));
    }

    mkdir("./REEF3D_SFLOW_AMR",0777);

    if(p->mpirank==0)
    {
        if(reefckpt_open(logout,"./REEF3D_SFLOW_AMR/REEF3D_SFLOW_AMR_log.dat",p->I45))   // I 45: continued
        logout<<"# count \t simtime \t dt \t patches \t cells \t mass \t rel. mass change"<<endl;
    }

    // initial hierarchy: every pass can add one level.  The initial state of the fine cells: as the level-0
    // initial state is a water surface (F 60, relaxation zones), a fine cell below the surface of the wet
    // neighbours of its dry parent is wet (dryfill, regrid_state), so a lake at rest starts at rest at a
    // shoreline the coarser grid does not resolve
    ini_pass = true;
    for(int it=0; it<maxlev; ++it)
    regrid(p,pgc,true);
    ini_pass = false;

    if(p->geo_mb>0 && maxlev>=1)
    {
        cache_stage(0);
        fill_level0(pgc,0);
    }

    m0 = mass(p,b,pgc);

    if(p->mpirank==0 && maxlev>=1)
    {
        cout<<"SFLOW AMR: "<<maxlev<<" level(s), "<<patches_total<<" patch(es), "<<cells_total<<" refined cells";
        if(regrid_int>0 && sub==0)
        cout<<", regrid every "<<regrid_int<<" steps";
        if(regrid_int>0 && sub==1)
        cout<<", regrid every "<<MAX(regrid_int>>maxlev,1)<<" level-0 steps";
        if(sub==1)
        cout<<", subcycled (G 7 1: every level at its own step, two per step of the next coarser level or as its CFL number needs)";
        cout<<endl;
        if(shipmode>0)
        cout<<"SFLOW AMR: moving body X 10 "<<shipmode<<" on the patches"<<(p->G12>0?", refinement around the body (G 12)":"")<<endl;
        if(p->G12>0 && shipmode==0)
        cout<<"SFLOW AMR: G 12 needs a moving body (X 10 2/3) -- ignored"<<endl;
        if(nrelax>0)
        cout<<"SFLOW AMR: no refinement in "<<nrelax<<" relaxation zone(s) of the wave generation and the numerical beach"<<endl;
        if(p->G61>0.0 && tol_bed<=0.0)
        cout<<"SFLOW AMR: G 61 needs the fine bed G 60 1 on a Cartesian grid without S 10 -- ignored"<<endl;
        if(tol_eta>0.0 || tol_curv>0.0 || tol_bed>0.0 || shore>0 || flagbreak)
        {
            cout<<"SFLOW AMR: flags:";
            if(tol_eta>0.0)
            cout<<" surface jump > "<<tol_eta<<" m (G 20)";
            if(tol_curv>0.0)
            cout<<" second difference > "<<tol_curv<<" m (G 21)";
            if(shore>0)
            cout<<" shoreline (G 22)";
            if(tol_bed>0.0)
            cout<<" shoreline of the fine bed, "<<tol_bed<<" m (G 61)";
            if(flagbreak)
            cout<<" breaking (G 23)";
            cout<<endl;
        }
        if(p->G23==1 && !flagbreak)
        cout<<"SFLOW AMR: G 23 needs the breaking detection A 246 1/2 -- ignored"<<endl;
    }
}

// --------------------------------------------------------------------- REEFAMR hooks
reefamr_patch* sflow_amr::patch_new()
{
    return new sflow_amr_patch;
}

// wall lists and SFLOW objects of a new patch (comms off); the bed and the state are set later
void sflow_amr::patch_objects(reefamr_patch *q, ghostcell *pgc)
{
    sflow_amr_patch *c = SP(q);
    lexer *p = p0;

    build_bc2D(pgc,*c);

    lexer *pp = c->pp;

    c->b = new fdm2D(pp);

    // S 10: the sediment of the patch (sflow_amr_sed.cpp), its state set by regrid_state
    if(p->S10==1)
    {
    pp->gcin_count = pp->gcout_count = 0;   // no 3D in- and outflow lists on a patch (sediment_f::ini_guard)
    c->sed = new sediment_f(pp,pgc,nullptr,pBC,1);
    }
    c->phll = new sflow_HLL(pp,pgc,pBC);
    c->phll->amr = this;
    c->pss = new sflow_signal_speed(pp);

    if(p->A211<=3)
    c->precon = new sflow_reconstruct_hires(pp,pBC);
    if(p->A211>=4)
    c->precon = new sflow_reconstruct_weno(pp,pBC,1);

    // diffusion: A 212 2 implicit on the patches as well (sflow_idiff with the solver of the patch, the cells around it
    // as Dirichlet values), A 212 1 and the algebraic eddy viscosity (A 260 3/4, computed by each grid in its explicit
    // diffusion) explicit
    if(p->A212==2 && p->A260!=3 && p->A260!=4)
    {
    sflow_idiff *id = new sflow_idiff(pp);
    id->own_solver = turb_solver(pp,pgc);
    c->pdiff = id;
    }
    else
    if(p->A212>=1)
    {
    sflow_ediff *ed = new sflow_ediff(pp);
    ed->own_eddyv = 1;
    c->pdiff = ed;
    }
    else
    c->pdiff = new sflow_diffusion_void(pp);
    if(nh==1)
    {
    if(p->A220==1)
    c->pnh = new sflow_pjm_lin(pp,c->b,pBC);
    else
    c->pnh = new sflow_pjm_quad(pp,c->b,pgc,pBC);
    c->ppress = c->pnh;
    }
    else
    c->ppress = new sflow_hydrostatic(pp,c->b,pBC);
    c->pfsf = new sflow_eta(pp,c->b,pgc,pBC);
    c->psfdf = new sflow_forcing(pp);
    sixdof *p6 = p6dof;
    if(shipmode>0)
    {
    c->pship = new sflow_amr_ship(pp);
    c->pship->ship6 = ship6;
    p6 = c->pship;
    }
    if(bous==1)
    c->psolv = new sflow_amr_linesolve;

    // multi-block: the open faces of a block 1.. (G 54) and its edge zones (B 522; the lists from build_bc2D); the
    // iowave edges of level 0 (open_xm .. open_yp) are not the block's
    const int zin = (c->blk>0 && c->lev==0) ? bzone[0][c->blk] : -1;
    const int zout = (c->blk>0 && c->lev==0) ? bzone[1][c->blk] : -1;
    // relaxation and beach zones (B 522 methods 1, 2)
    const int rin = (c->blk>0 && c->lev==0) ? bzr[0][c->blk] : -1;
    const int rout = (c->blk>0 && c->lev==0) ? bzr[1][c->blk] : -1;
    // the j faces (two open faces that are not opposite, geo_mesh::turn_blocks): edges and beach zones
    const int zjm = (c->blk>0 && c->lev==0) ? bzone[2][c->blk] : -1;
    const int zjp = (c->blk>0 && c->lev==0) ? bzone[3][c->blk] : -1;
    const int rjm = (c->blk>0 && c->lev==0) ? bzr[2][c->blk] : -1;
    const int rjp = (c->blk>0 && c->lev==0) ? bzr[3][c->blk] : -1;
    if(c->blk>0)
    {
        pp->open_xm = (zin>=0) ? 1 : 0;
        pp->open_xp = (zout>=0) ? 1 : 0;
        pp->open_ym = (zjm>=0) ? 1 : 0;
        pp->open_yp = (zjp>=0) ? 1 : 0;
        // the block of DIVEMesh (G 55: of the piece) and the blocks with their turns: the semi-implicit step finds the
        // edge zones of its block with them (sflow_momentum_SI::bc_method, B 522), as nhflow_amr
        if(c->lev==0)
        pp->amr_block = p0->gridgeo->blk[c->blk].orig;
        pp->gridgeo = p0->gridgeo;
    }
    const bool eopen = zin>=0 || zout>=0 || zjm>=0 || zjp>=0;
    // the G 54 faces of a block are open whatever B 60 of the native grid is (as nhflow_amr): with B 60 0 the
    // explicit step (sflow_momentum_func, inflow_flag, outflow_flag) and the semi-implicit step
    // (sflow_momentum_SI::bc_setup) had kept them closed, no discharge in and no water level out
    if(c->blk>0 && c->lev==0 && (bopen[0][c->blk]>=0 || bopen[1][c->blk]>=0) && pp->B60<1)
    pp->B60 = 1;
    if(c->blk>0 && c->lev==0 && (bopen[0][c->blk]>=0 || bopen[1][c->blk]>=0 || eopen || rin>=0 || rout>=0 || rjm>=0 || rjp>=0))
    {
        c->pio = new ioflow_amr_block(pp,pgc,pBC);
        pp->amr_own_io = 1;
        c->pio->open_faces(pp,bopen[0][c->blk],bopen[1][c->blk]);
        c->pio->open_edges(pp,zin>=0 ? &bzones[zin] : nullptr,zout>=0 ? &bzones[zout] : nullptr,bzbg,
                           zjm>=0 ? &bzones[zjm] : nullptr,zjp>=0 ? &bzones[zjp] : nullptr);
        // the zones (the faces closed: walls, as the native grid with B 98 2); the waves of the relaxation zones with
        // the B 92 waves (level 0 has no wave generation on a curvilinear grid, sflow_curv::check)
        c->pio->open_zones(pp,rin>=0 ? &bzones[rin] : nullptr,rout>=0 ? &bzones[rout] : nullptr,bzbg,p0->B92>0,
                           EXT,blk[c->blk].ni,EXT,blk[c->blk].nj,rjm>=0 ? &bzones[rjm] : nullptr,rjp>=0 ? &bzones[rjp] : nullptr);
        if(bopen[0][c->blk]>=0 || bopen[1][c->blk]>=0 || eopen)
        c->phll->open_io();
    }

    c->pmom = new sflow_momentum_RK3(pp,c->b,pgc,c->phll,c->pss,c->precon,c->pdiff,c->ppress,c->psolv,nullptr,pflow_of(c),c->pfsf,c->psfdf,p6);
    c->pmom->nh_defer = (nh==1);
    c->pmom->spiral_lag = false;     // S 98 on a fixed bed: the equilibrium intensity on the patches
    c->pmom->bous_defer = (bous==1);

    // semi-implicit free surface (A 210 12/13): the step of the grid (sflow_amr_si.cpp); the RK3 object of the patch serves
    // the fills and the restriction (its stage arrays of stage 0 in and stage 2 out are the fields of the grid). A
    // refined patch has no open boundaries (no refinement next to them)
    if(si==1)
    {
        if(c->lev>=1)
        pp->open_xm = pp->open_xp = pp->open_ym = pp->open_yp = 0;
        c->psim = new sflow_momentum_SI(pp,c->b,pgc,c->phll,c->pss,c->precon,c->pdiff,c->ppress,c->psolv,nullptr,pflow_of(c),c->pfsf,c->psfdf,p6,true);
        c->psim->amrgrid = true;
        c->psim->spiral_lag = false;
    }

    for(int ip=0; ip<5; ++ip)
    {
        c->rec[ip][0].assign(c->ny,0.0);
        c->rec[ip][1].assign(c->ny,0.0);
        c->rec[ip][2].assign(c->nx,0.0);
        c->rec[ip][3].assign(c->nx,0.0);
    }

    if(sub==1)
    for(int ip=0; ip<5; ++ip)
    {
        c->freg[ip][0].assign(c->ny,0.0);
        c->freg[ip][1].assign(c->ny,0.0);
        c->freg[ip][2].assign(c->nx,0.0);
        c->freg[ip][3].assign(c->nx,0.0);
    }

    c->sfc.assign((size_t)pp->imax*pp->jmax,NAN);
    c->b->shore = c->sfc.data();
    c->pwl.assign((size_t)pp->imax*pp->jmax,NAN);
    c->b->pwl = c->pwl.data();
    c->gsf.assign((size_t)pp->imax*pp->jmax,NAN);

    // A 260 1/2: the turbulence model of the patch
    turb_objects(*c,pgc);
}

ioflow* sflow_amr::pflow_of(sflow_amr_patch *c)
{
    return (c->pio!=nullptr) ? static_cast<ioflow*>(c->pio) : pflow_void;
}

void sflow_amr::patch_delete(reefamr_patch *q)
{
    sflow_amr_patch *c = SP(q);

    for(auto v : c->nv)
    delete v;
    delete c->mg;
    told_free(c->told);

    if(c->sed!=nullptr)
    {
    delete c->sed;
    if(c->pp->DFBED!=nullptr)
    c->pp->del_Iarray(c->pp->DFBED,c->pp->imax*c->pp->jmax);
    }
    delete c->pturb;
    delete c->ptsolv;
    delete c->b->hydro;
    c->b->hydro = nullptr;
    delete c->b->wave;
    c->b->wave = nullptr;
    delete c->pmom;
    delete c->psim;
    delete c->pio;
    delete c->pship;
    delete c->psolv;
    delete c->psfdf;
    delete c->pfsf;
    delete c->ppress;
    delete c->pdiff;
    delete c->precon;
    delete c->pss;
    delete c->phll;
    delete c->b;
}

void sflow_amr::zone_bodies(vector<sixdof_obj*> &obj)
{
    if(ship6!=nullptr)
    for(int nb=0; nb<ship6->objects(); ++nb)
    obj.push_back(ship6->object(nb));
}

double sflow_amr::fill_aux(reefamr_patch *c, int ii, int jj)
{
    return SP(c)->b->depth(ii,jj);
}

double sflow_amr::serve_aux(int l, int I, int J)
{
    return p0->wd - bed_at(l,I,J);
}

void sflow_amr::regrid_ids()
{
    for(int n=0; n<(int)P.size(); ++n)
    SP(n)->phll->amr_id = n+1;
}

// current hierarchy: final state with filled ghost cells
void sflow_amr::regrid_prepare(ghostcell *pgc)
{
    cache_stage(0);

    // multi-block: the cells around the blocks and the ring of level 0 hold the restricted values of
    // their blocks (tags, slopes of the prolongation next to the interfaces)
    if(nblk>0)
    fill_level0(pgc,0);

    for(int l=1; l<=maxlev; ++l)
    fill_level(pgc,l,0);
}

// bed of the new patches: prolonged from level 0, cells of other ranks from their owner
void sflow_amr::regrid_static(ghostcell *pgc)
{
    lexer *p = p0;
    const int me = p->mpirank;

    {
    vector<vector<int>> req(p->mpi_size), srv;
    vector<vector<double*>> dst(p->mpi_size);

    for(auto q : P)
    if(q->fresh)
    {
        sflow_amr_patch *c = SP(q);
        lexer *pp = c->pp;
        const int l = c->lev;
        for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
        for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
        {
            int I = ii-EXT+c->I0, J = jj-EY+c->J0;

            // multi-block: the cell an index around a block stands for
            if(nblk>0)
            {
                int I2,J2;
                if(vcanon(l,I,J,I2,J2))
                {
                    I = I2;
                    J = J2;
                }
            }
            int o = owner(fsh(I,l),fsh(J,l));

            if(o<0 || o==me)
            c->b->bed(ii,jj) = bed_at(l,I,J);

            if(o>=0 && o!=me)
            {
                req[o].push_back(l); req[o].push_back(I); req[o].push_back(J);
                dst[o].push_back(&c->b->bed(ii,jj));
            }
        }
    }

    xsetup(req,srv,3);

    reefamr_xplan X;
    for(int r=0; r<p->mpi_size; ++r)
    {
        if(!srv[r].empty())
        {
            X.speer.push_back(r);
            vector<double> v;
            for(size_t k=0; k<srv[r].size(); k+=3)
            v.push_back(bed_at(srv[r][k],srv[r][k+1],srv[r][k+2]));
            X.sbuf.push_back(v);
        }
        if(!req[r].empty())
        {
            X.rpeer.push_back(r);
            X.rcount.push_back((int)req[r].size()/3);
        }
    }
    xrun(X,1,7001);

    for(size_t k=0; k<X.rpeer.size(); ++k)
    {
        int r = X.rpeer[k];
        for(size_t m=0; m<dst[r].size(); ++m)
        *dst[r][m] = X.rbuf[k][m];
    }

    for(auto q : P)
    if(q->fresh)
    {
        sflow_amr_patch *c = SP(q);
        lexer *pp = c->pp;
        fdm2D *pb = c->b;
        for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
        for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
        {
            pb->bed0(ii,jj) = pb->bed(ii,jj);
            pb->topobed(ii,jj) = pb->bed(ii,jj);
            pb->solidbed(ii,jj) = pb->bed(ii,jj);
            pb->depth(ii,jj) = p->wd - pb->bed(ii,jj);
            pb->ks(ii,jj) = ks_at(pp,ii,jj);
            pb->cl(ii,jj) = 0.0;
        }

        // wall ghost cells as sflow_eta::depth_update sets them at the end of every step (mirrored);
        // bed_at gives them the bed of the nearest level-0 cell instead.  A patch created at a regrid
        // would otherwise run its first step with other ghost depths than a kept patch covering the
        // same cells, and the result would depend on how the level is split into patches and ranks
        {
        comms_off guard(pgc);
        pgc->gcsl_start4(pp,pb->depth,50);
        gcsl_yrows(pp,pb->depth);       // (one cell in y: the y ghost rows, read below)
        }

        // face depth as sflow_reconstruct::reconstruct_WL
        for(int ii=pp->imin; ii<pp->imin+pp->imax-1; ++ii)
        for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
        pb->dfx(ii,jj) = 0.5*(pb->depth(ii+1,jj)+pb->depth(ii,jj));

        for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
        for(int jj=pp->jmin; jj<pp->jmin+pp->jmax-1; ++jj)
        pb->dfy(ii,jj) = 0.5*(pb->depth(ii,jj+1)+pb->depth(ii,jj));
    }
    }
}

// state of the new patches, coarse to fine: the cells an old patch of the same level held (on
// any rank), the other blocks prolonged from their parent (on its rank)
void sflow_amr::regrid_state(ghostcell *pgc, vector<reefamr_patch*> &oldP)
{
    // A 750: the wave fields of the patches again at the next step (wave_sync)
    wave_dirty = true;

    // semi-implicit step: the patches hand on their water, not the film of the wetting criterion (sflow_amr_si.cpp)
    const bool siw = si_water(oldP);

    cache_stage(0);

    for(int l=1; l<=maxlev; ++l)
    {
        // S 10: the bed of the fresh patches from the current bed (it evolved)
        if(p0->S10==1)
        sed_bed_regrid(pgc,l,oldP);

        {
        comms_off guard(pgc);
        for(int n : lev[l])
        if(P[n]->fresh)
        ini_patch_defaults(*SP(n));
        }

        ini_patch_old(l,oldP);

        // shoreline: in the initial hierarchy the children of a dry parent whose bed lies (about) at or above
        // the surface of its wet neighbours are wet below that surface (the initial state is a surface);
        // at a later regrid the children of a dry parent stay dry (its mass is what it is)
        dryfill = ini_pass;
        ini_patch_prolong(l);
        dryfill = false;

        // X 10 3: the first water level of the patches from their own hull
        if(ini_pass)
        ship_ini_level(pgc,l);

        // A 260 1/2: k, epsilon/omega and the eddy viscosity of the fresh patches
        turb_regrid(pgc,l,oldP);

        // HYDRO: the cumulative infiltration and rain of the fresh patches
        hydro_regrid(pgc,l,oldP);

        {
        comms_off guard(pgc);
        for(int n : lev[l])
        if(P[n]->fresh)
        ini_patch_finish(p0,*SP(n));
        }

        fill_level(pgc,l,0);

        // S 10: the sediment of the fresh patches starts from their bed
        for(int n : lev[l])
        if(P[n]->fresh)
        sed_patch_ini(pgc,*SP(n));
    }

    if(siw)
    si_water_new();
}

// X 10 3 without draft ramp (X 207 0): the initial water level of the patches of a level (the initial hierarchy). Level 0
// starts from the equilibrium depression of its ship pressure, eta = pbh (sixdof_sflow::initialize); the patches start
// from that of theirs, as the blocks 1.. do (blocks_ini). The level prolonged from level 0 is that of the hull on the
// level-0 cells: against the pressure of the patch it is out of balance at the outline, and a ship at rest sent out waves
void sflow_amr::ship_ini_level(ghostcell *pgc, int l)
{
    if(shipmode!=3 || p0->X207!=0)
    return;

    // collective: every rank (the placed patches take the level set of level 0)
    ship_patches(true);

    comms_off guard(pgc);

    const bool volume = sixdof_obj::volume_draft(p0);

    for(int n : lev[l])
    if(P[n]->fresh)
    {
        sflow_amr_patch &c = *SP(n);
        lexer *pp = c.pp;
        fdm2D *b = c.b;

        for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
        for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
        if(pp->wet[lij(pp,ii,jj)]==1 && b->WL(ii,jj)>p0->A244)
        {
            i=ii; j=jj;
            const double H = volume ? 1.0 : c.pship->Hsolid(pp,b->fs);
            const double eta = (p0->X402>=1) ? b->pbh(ii,jj) : -H*c.pship->draft(ii,jj);
            const double h = MAX(eta + b->depth(ii,jj),p0->A244);

            // the velocity stays
            const double r = h/b->WL(ii,jj);
            b->UH(ii,jj) *= r;
            b->VH(ii,jj) *= r;
            b->WH(ii,jj) *= r;

            b->WL(ii,jj) = h;
            b->eta(ii,jj) = h - b->depth(ii,jj);
        }
    }
}

// level 0 consistent with the patches
void sflow_amr::regrid_finish(ghostcell *pgc, int old_total)
{
    sh_regrid = true;

    fsrc.g = fdst.g = -99;
    profile_layout();

    restrict_levels(p0,2);

    if(patches_total>0 || old_total>0)
    exchange_level0(p0,b0,pgc,2);

    // non-hydrostatic pressure outside the patch interiors, as after a pressure solve: the rows
    // of the next solve take it in the computed cells beyond the patch (Uest, bed acceleration),
    // where a new patch otherwise has 0 and a kept one the values of the last solve
    if(nh==1 && si==0)
    for(int l=1; l<=maxlev; ++l)
    nh_qfill(l,-1);
}

// fine bed: limited-linear prolongation, level by level from level 0 (children average = parent,
// area weighted on a curvilinear grid);
// solid cells and cells next to solids take the parent value without slopes;
// with G 60 1 the cells inside a tile of amr-bed.dat take the parent plus their deviation from it in the tile
// (sflow_amr_bed.cpp)
double sflow_amr::bed_at(int l, int I, int J)
{
    // multi-block: the cell an index around a block stands for
    if(nblk>0)
    {
        int I2,J2;
        if(vcanon(l,I,J,I2,J2))
        {
            I = I2;
            J = J2;
        }
    }

    if(l==0 && nblk>0)
    {
        // blocks 1..: from their nodes (as blocks_ini), beyond a wall the nearest cell of the block
        const int bn = block_near(I,J);
        if(bn>=1)
        {
            int i,j;
            block_own(0,bn,I,J,i,j);
            return block_bed(bn,MAX(MIN(i,blk[bn].ni-1),0),MAX(MIN(j,blk[bn].nj-1),0));
        }

        // native cells beyond the rank arrays (a block's patch reaches them from another rank)
        const int ii = I-O0i, jj = J-O0j;
        if(I>=0 && I<GNX && J>=0 && J<GNY && (ii<p0->imin || ii>=p0->imin+p0->imax || jj<p0->jmin || jj>=p0->jmin+p0->jmax))
        return native_bed(I,J);
    }

    if(l==0)
    {
        // cells outside the domain take the bed of the nearest domain cell
        I = MAX(MIN(I,GNX-1),0);
        J = MAX(MIN(J,GNY-1),0);
        int ii = MAX(MIN(I-O0i, p0->imin+p0->imax-1), p0->imin);
        int jj = MAX(MIN(J-O0j, p0->jmin+p0->jmax-1), p0->jmin);
        return b0->bed(ii,jj);
    }

    const uint64_t key = (uint64_t(l)<<58) ^ (uint64_t(uint32_t(I+(1<<28)))<<29) ^ uint64_t(uint32_t(J+(1<<28)));
    auto it = bedmemo.find(key);
    if(it!=bedmemo.end())
    return it->second;

    int Ic = fsh(I,1), Jc = fsh(J,sy);
    double bc = bed_at(l-1,Ic,Jc);

    // fine bed (G 60 1): the parent plus the deviation of the cell's sample mean from the mean of its
    // siblings, where the tiles resolve all children of the parent: the children average to the parent
    // (a lake at rest stays at rest), the detail below the parent comes from the tile
    if(!fbed.empty() && flagl(l,I,J)>=0)
    {
        double zs[4], zm=0.0, zself=0.0;
        int n=0;
        bool all=true;

        for(int d=0; d<=sy && all; ++d)
        for(int a=0; a<2; ++a)
        {
            const int Ik = 2*Ic+a, Jk = (sy==0) ? J : 2*Jc+d;

            if(!fbed_mean(l,Ik,Jk,zs[n]))
            {
                all = false;
                break;
            }

            zm += zs[n];

            if(Ik==I && Jk==J)
            zself = zs[n];

            ++n;
        }

        if(all && n>0)
        {
        const double r = bc + zself - zm/double(n);
        bedmemo[key]=r;
        return r;
        }
    }

    if(flagl(l,I,J)<0)
    {
        bedmemo[key]=bc;
        return bc;
    }

    const int lc = l-1;
    auto fl = [&](int a, int d) { return flagl(lc,a,d); };

    double sx=0.0, sy=0.0;
    if(fl(Ic+1,Jc)>0 && fl(Ic-1,Jc)>0)
    sx = mmod(bed_at(lc,Ic+1,Jc)-bc, bc-bed_at(lc,Ic-1,Jc));
    if(fl(Ic,Jc+1)>0 && fl(Ic,Jc-1)>0)
    sy = mmod(bed_at(lc,Ic,Jc+1)-bc, bc-bed_at(lc,Ic,Jc-1));

    double ox = (I-2*Ic==0) ? -0.25 : 0.25;
    double oy = (this->sy==0) ? 0.0 : ((J-2*Jc==0) ? -0.25 : 0.25);     // (2D grid: no offset in y; sy here is the slope)
    double r = bc + sx*ox + sy*oy;

    // curvilinear grid: the area-weighted mean of the children is the parent bed (the restriction
    // of WL is area weighted; with the plain mean a lake at rest got a surface step at the patches)
    if(p0->geo_curv==1 && (sx!=0.0 || sy!=0.0))
    {
        double sa=0.0, so=0.0;
        for(int a=0; a<2; ++a)
        for(int d=0; d<2; ++d)
        {
            const double A = area_at(l,2*Ic+a,2*Jc+d);
            sa += A;
            so += A*(sx*(a==0 ? -0.25 : 0.25) + sy*(d==0 ? -0.25 : 0.25));
        }
        if(sa>0.0)
        r -= so/sa;
    }

    bedmemo[key]=r;
    return r;
}

// curvilinear grid: area of cell (I,J) of level l, its nodes subdividing the level-0 nodes
// bilinearly (as the patch lexers, reefamr::build_lexer)
double sflow_amr::area_at(int l, int I, int J)
{
    const double rl = double(1<<l);
    double x[2][2], y[2][2];

    // multi-block: the nodes of the block that holds the cell
    const int bk = (nblk>0) ? block_at(l,I,J) : 0;
    auto node = [&](int K, int L, double &xx, double &yy)
    {
        double z;
        if(bk>=1)
        block_node_any(bk,K-blk[bk].vi,L-blk[bk].vj,xx,yy,z);
        else
        p0->curv_node(K,L,xx,yy,z);
    };

    for(int a=0; a<2; ++a)
    for(int d=0; d<2; ++d)
    {
        const int NI = I+a, NJ = J+d;
        const int K = fsh(NI,l), L = fsh(NJ,l);
        const double fr = double(NI-(K<<l))/rl, fs = double(NJ-(L<<l))/rl;
        double x00,y00,x10,y10,x01,y01,x11,y11;
        node(K,L,x00,y00); node(K+1,L,x10,y10);
        node(K,L+1,x01,y01); node(K+1,L+1,x11,y11);
        x[a][d] = x00 + (x10-x00)*fr + (x01-x00)*fs + (x11-x10-x01+x00)*fr*fs;
        y[a][d] = y00 + (y10-y00)*fr + (y01-y00)*fs + (y11-y10-y01+y00)*fr*fs;
    }

    return geo2d::area(x[0][0],y[0][0],x[1][0],y[1][0],x[0][1],y[0][1],x[1][1],y[1][1]);
}

// multi-block: bed of cell (i,j) of block b >= 1, the mean of its node levels (as blocks_ini)
double sflow_amr::block_bed(int bk, int i, int j)
{
    if(!swbed.empty())
    return swept_bed(bk,i,j);

    double x,y,z00,z10,z01,z11;
    block_node_any(bk,i,j,x,y,z00);
    block_node_any(bk,i+1,j,x,y,z10);
    block_node_any(bk,i,j+1,x,y,z01);
    block_node_any(bk,i+1,j+1,x,y,z11);
    return MAX(p0->global_zmin,0.25*(z00 + z10 + z01 + z11));
}

// multi-block: bed of a native cell beyond the rank arrays, from the curvilinear nodes
double sflow_amr::native_bed(int I, int J)
{
    if(!swbed.empty())
    return swept_bed(0,I-blk[0].ring[0],J-blk[0].ring[2]);

    double x,y,z00,z10,z01,z11;
    p0->curv_node(I,J,x,y,z00);
    p0->curv_node(I+1,J,x,y,z10);
    p0->curv_node(I,J+1,x,y,z01);
    p0->curv_node(I+1,J+1,x,y,z11);
    return MAX(p0->global_zmin,0.25*(z00 + z10 + z01 + z11));
}

// multi-block: the swept bed (A 209) of cell (i,j) of block bk, beyond the faces from the block that holds the cell,
// beyond a wall the nearest cell of the block (Neumann, as the ghost cells of the sweep)
double sflow_amr::swept_bed(int bk, int i, int j) const
{
    int b2,i2,j2;
    if(!block_resolve(0,bk,i,j,b2,i2,j2))
    {
        b2 = bk;
        i2 = MAX(MIN(i,blk[bk].ni-1),0);
        j2 = MAX(MIN(j,blk[bk].nj-1),0);
    }
    return swbed[b2][size_t(i2)*blk[b2].nj + j2];
}

// multi-block: the sweeps A 209 over the cells of all blocks, through their interfaces, in place of the loop in
// sflow_f::ini over the native grid. With the sweeps on block 0 alone (the blocks 1.. kept the mean of their nodes) the
// bed had a step at the faces of block 0, and the cells around a block another bed than the cells they stand for: with a
// dry bank at the face, water at rest gained volume. f: the native bed (S 10: the erodible bed); every rank computes the
// bed of all blocks (as the nodes, which every rank holds). keep: the bed of the blocks 1.. (blocks_ini) and of the
// cells beyond the rank arrays (bed_at)
void sflow_amr::bed_sweeps(lexer *p, slice &f, bool keep)
{
    blocks_topology(p);

    const int nb = int(blk.size());
    vector<vector<double>> z(nb), zn;

    // block 0: its cells on the ranks and which of them are solid
    const rblock &B0 = blk[0];
    vector<int> fl(size_t(B0.ni)*B0.nj,0);
    z[0].assign(fl.size(),-numeric_limits<double>::max());

    for(int ii=0; ii<p->knox; ++ii)
    for(int jj=0; jj<p->knoy; ++jj)
    {
        const int i0 = ii+p->origin_i-B0.ring[0], j0 = jj+p->origin_j-B0.ring[2];
        if(i0>=0 && i0<B0.ni && j0>=0 && j0<B0.nj)
        {
        z[0][size_t(i0)*B0.nj + j0] = f(ii,jj);
        fl[size_t(i0)*B0.nj + j0] = p->flagslice4[lij(p,ii,jj)]>0 ? 1 : 0;
        }
    }

    MPI_Allreduce(MPI_IN_PLACE,&z[0][0],int(z[0].size()),MPI_DOUBLE,MPI_MAX,reef3d_comm());
    MPI_Allreduce(MPI_IN_PLACE,&fl[0],int(fl.size()),MPI_INT,MPI_MAX,reef3d_comm());

    // the blocks 1..: the mean of their nodes (block_bed without a swept bed)
    vector<vector<double>> kept;
    kept.swap(swbed);
    for(int bk=1; bk<nb; ++bk)
    {
        z[bk].resize(size_t(blk[bk].ni)*blk[bk].nj);
        for(int ii=0; ii<blk[bk].ni; ++ii)
        for(int jj=0; jj<blk[bk].nj; ++jj)
        z[bk][size_t(ii)*blk[bk].nj + jj] = block_bed(bk,ii,jj);
    }

    for(int qn=0; qn<p->A209; ++qn)
    {
        zn = z;
        for(int bk=0; bk<nb; ++bk)
        for(int ii=0; ii<blk[bk].ni; ++ii)
        for(int jj=0; jj<blk[bk].nj; ++jj)
        {
            const size_t q = size_t(ii)*blk[bk].nj + jj;
            const double c = z[bk][q];
            if(bk==0 && fl[q]==0)
            continue;

            // a wall or a solid cell: the cell itself (Neumann)
            auto nb4 = [&](int a, int d)
            {
                int b2,i2,j2;
                if(!block_resolve(0,bk,a,d,b2,i2,j2))
                return c;
                const size_t q2 = size_t(i2)*blk[b2].nj + j2;
                return (b2==0 && fl[q2]==0) ? c : z[b2][q2];
            };
            zn[bk][q] = 0.5*c + 0.125*(nb4(ii-1,jj) + nb4(ii+1,jj) + nb4(ii,jj-1) + nb4(ii,jj+1));
        }
        z.swap(zn);
    }

    // the native grid with its ring
    swbed.swap(z);

    for(int ii=0; ii<p->knox; ++ii)
    for(int jj=0; jj<p->knoy; ++jj)
    if(p->flagslice4[lij(p,ii,jj)]>0)
    f(ii,jj) = native_bed(ii+p->origin_i,jj+p->origin_j);

    if(!keep)
    swbed.swap(kept);
}

// --------------------------------------------------------------------- refinement flags
// cells of level l on this rank that need level l+1 (evaluated on the level-l grids)
void sflow_amr::tag(int l, vector<unsigned char> &M)
{
    const int lf = l+1;

    // shoreline (G 22): the cells on both sides of a change between wet and dry (the wet flag of the
    // solver, A 244), however thin the film at the change, if water deeper than 3 A 244 lies within
    // two cells (films left on a dry slope are not flagged).  Their buffer covers the distance the
    // shoreline can travel until the next regrid, in level-l cells: per step of the finest level at
    // most 2 N 47 of its cells (sflow_amr::timestep; 2: one cell in y), over the steps between two
    // regrids (G 2, under G 7 1 in whole level-0 steps).  At least G 3.
    const double hfilm = 3.0*p0->A244;
    int nshore = nbuf;
    if(shore>0)
    {
        const double cfl = (p0->A220==4) ? MIN(p0->N47,0.25) : p0->N47;
        const int nsteps = (sub==1) ? (MAX(regrid_int>>maxlev,1)<<maxlev) : MAX(regrid_int,1);
        const double cells = 2.0*cfl*double(nsteps)/double(1<<(maxlev-l));
        nshore = MAX(nbuf, int(ceil(cells-1.0e-9)));
    }

    // water deeper than hfilm within two cells of (ii,jj).  G 22 1: and moving there, faster than ushore: a shoreline
    // at rest (still water before a wave arrives, the banks of a lake) needs no fine cells where the refined levels
    // take the bed of level 0 (with the fine bed G 60 1, G 61 flags the shoreline of the fine bed).  The surface jump (G 20) or the second difference (G 21) flag the wave that comes;
    // the shoreline is refined as soon as its water moves.  G 22 2: every shoreline.  ushore: 5 % of the wave speed
    // in hfilm (A 244 1 mm: 8.6 mm/s), far above the velocities of water at rest (round-off)
    const double ushore = 0.05*sqrt(9.81*hfilm);
    // level 0: from the cells around the rank box with their corners (corner_halo0; h0: wet fluid cell, WL, U, V)
    vector<double> h0;
    const int ny0 = NY0+6;
    if(l==0 && shore>0)
    corner_halo0(3,4,7450,h0,[&](int ii, int jj, double *v)
    {
        const int c = lij(p0,ii,jj);
        v[0] = (p0->flagslice4[c]>=0 && p0->wet[c]==1) ? 1.0 : 0.0;
        v[1] = b0->WL(ii,jj);
        v[2] = b0->U(ii,jj);
        v[3] = b0->V(ii,jj);
    });
    auto deep_near = [&](lexer *q, fdm2D *bb, slice &WL, int ii, int jj)
    {
        bool deep = false, moving = (shore!=1);

        if(q==p0)
        {
            auto h = [&](int a, int d) { return &h0[((size_t)(a+3)*ny0+d+3)*4]; };
            for(int a=ii-2; a<=ii+2; ++a)
            for(int d=jj-2*sy; d<=jj+2*sy; ++d)
            if(h(a,d)[0]>0.5 && h(a,d)[1]>hfilm)
            {
                deep = true;
                if(!moving && (fabs(h(a,d)[2])>ushore || fabs(h(a-1,d)[2])>ushore
                            || (sy==1 && (fabs(h(a,d)[3])>ushore || fabs(h(a,d-1)[3])>ushore))))
                moving = true;
                if(moving)
                return true;
            }
            return false;
        }

        for(int a=ii-2; a<=ii+2; ++a)
        for(int d=jj-2*sy; d<=jj+2*sy; ++d)
        if(q->flagslice4[lij(q,a,d)]>=0 && q->wet[lij(q,a,d)]==1 && WL(a,d)>hfilm)
        {
            deep = true;
            if(!moving && (fabs(bb->U(a,d))>ushore || fabs(bb->U(a-1,d))>ushore
                        || (sy==1 && (fabs(bb->V(a,d))>ushore || fabs(bb->V(a,d-1))>ushore))))
            moving = true;
            if(moving)
            return true;
        }
        return false;
    };

    // a wet cell (G 21: the three cells of the second difference)
    auto wetc = [&](lexer *q, int a, int d) { return q->flagslice4[lij(q,a,d)]>=0 && q->wet[lij(q,a,d)]==1; };

    // 0: no flag, 1: surface jump (G 20), second difference (G 21), breaking (G 23), 2: shoreline (G 22)
    auto test = [&](lexer *q, fdm2D *bb, slice &WL, int ii, int jj)
    {
        if(q->flagslice4[lij(q,ii,jj)]<0)
        return 0;

        int wc = q->wet[lij(q,ii,jj)];
        double ec = WL(ii,jj)-bb->depth(ii,jj);
        const int di[4]={1,-1,0,0}, dj[4]={0,0,1,-1};
        int r = 0;

        // breaking (G 23): the flag of the grid in the step (breaking_print: A 248 0 clears breaking at
        // the end of the step, before the regrid of the patches)
        if(flagbreak && wc==1 && (bb->breaking(ii,jj)>0 || bb->breaking_print(ii,jj)>0.0))
        r = 1;

        // second difference of the surface along x or y (G 21), between wet cells
        if(tol_curv>0.0 && wc==1)
        {
            auto es = [&](int a, int d) { return WL(a,d)-bb->depth(a,d); };
            if(wetc(q,ii+1,jj) && wetc(q,ii-1,jj) && fabs(es(ii+1,jj)-2.0*ec+es(ii-1,jj))>tol_curv)
            r = 1;
            if(sy==1 && wetc(q,ii,jj+1) && wetc(q,ii,jj-1) && fabs(es(ii,jj+1)-2.0*ec+es(ii,jj-1))>tol_curv)
            r = 1;
        }

        for(int k=0; k<2+2*sy; ++k)     // (2D grid: the x neighbours)
        {
            int a=ii+di[k], d=jj+dj[k];
            if(q->flagslice4[lij(q,a,d)]<0)
            continue;

            int wn = q->wet[lij(q,a,d)];

            if(shore>0 && wc!=wn && deep_near(q,bb,WL,ii,jj))
            return 2;

            if(tol_eta>0.0 && wc==1 && wn==1)
            if(fabs(ec-(WL(a,d)-bb->depth(a,d)))>tol_eta)
            r = 1;
        }
        return r;
    };

    // G 61 (fine bed, G 60 1): the shoreline of the fine bed inside the cell.  A wet cell with samples more than
    // G 61 above its surface (a dike or an island narrower than the cell: dry on the finer level, wet here with the
    // mean bed), a dry cell with samples more than G 61 below the surface of a wet neighbour (a channel narrower than
    // the cell).  Such a cell holds a shoreline whatever the water does, and the coarse cell carries it with a bed and
    // a wet flag the finer level does not have; flagged from the first regrid on.  Box of cell (I,J) of level l as
    // fbed_mean
    auto bedtest = [&](lexer *q, fdm2D *bb, slice &WL, int ii, int jj, int I, int J)
    {
        if(tol_bed<=0.0 || fbed.empty() || q->flagslice4[lij(q,ii,jj)]<0)
        return 0;

        double zm, zlo, zhi;
        if(!fbed_box(p0,fbed,gnode(0,l,I),gnode(0,l,I+1),gnode(1,l,J),gnode(1,l,J+1),zm,&zlo,&zhi))
        return 0;

        // the bed of the cell: depth = wd - bed (sflow), the surface WL + bed
        if(q->wet[lij(q,ii,jj)]==1 && WL(ii,jj)>hfilm)
        return (zhi > WL(ii,jj) + p0->wd - bb->depth(ii,jj) + tol_bed) ? 1 : 0;

        const int di[4]={1,-1,0,0}, dj[4]={0,0,1,-1};
        for(int k=0; k<2+2*sy; ++k)
        {
            const int a=ii+di[k], d=jj+dj[k];
            if(wetc(q,a,d) && WL(a,d)>hfilm && zlo < WL(a,d) + p0->wd - bb->depth(a,d) - tol_bed)
            return 1;
        }
        return 0;
    };

    auto flag = [&](int r, int I, int J)
    {
        if(r>0)
        tag_cell(lf,I,J,(r==2)?nshore:nbuf,M);
    };

    if(l==0)
    {
        for(int ii=0; ii<NX0; ++ii)
        for(int jj=0; jj<NY0; ++jj)
        if(nblk==0 || nring[lij(p0,ii,jj)]==0)
        flag(MAX(test(p0,b0,b0->WL,ii,jj),bedtest(p0,b0,b0->WL,ii,jj,ii+O0i,jj+O0j)),ii+O0i,jj+O0j);

        // multi-block: the blocks 1.. (level-0 patches)
        for(int n : lev[0])
        {
            sflow_amr_patch *c = SP(n);
            for(int ii=EXT; ii<EXT+c->nx; ++ii)
            for(int jj=EY; jj<EY+c->ny; ++jj)
            flag(MAX(test(c->pp,c->b,c->b->WL,ii,jj),bedtest(c->pp,c->b,c->b->WL,ii,jj,ii-EXT+c->I0,jj-EY+c->J0)),ii-EXT+c->I0,jj-EY+c->J0);
        }
        return;
    }

    for(int n : lev[l])
    {
        sflow_amr_patch *c = SP(n);
        for(int ii=EXT; ii<EXT+c->nx; ++ii)
        for(int jj=EY; jj<EY+c->ny; ++jj)
        flag(MAX(test(c->pp,c->b,c->b->WL,ii,jj),bedtest(c->pp,c->b,c->b->WL,ii,jj,ii-EXT+c->I0,jj-EY+c->J0)),ii-EXT+c->I0,jj-EY+c->J0);
    }
}

// interior of a new patch: old patches of the same level where they existed, otherwise
// prolonged from the new coarser level (exact mass and momentum of fully wet parents)
void sflow_amr::ini_patch_defaults(sflow_amr_patch &c)
{
    lexer *pp = c.pp;
    fdm2D *b = c.b;
    const double wd = film;

    // defaults for all cells (cells outside the interior are filled afterwards)
    for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
    for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
    {
        b->WL(ii,jj) = wd;
        b->UH(ii,jj) = b->VH(ii,jj) = b->WH(ii,jj) = 0.0;
        b->eta(ii,jj) = wd - b->depth(ii,jj);
        b->U(ii,jj) = b->V(ii,jj) = b->W(ii,jj) = 0.0;
        b->press(ii,jj) = 0.0;
        b->UA(ii,jj) = b->VA(ii,jj) = b->MX(ii,jj) = b->MY(ii,jj) = 0.0;
        pp->wet[lij(pp,ii,jj)] = 0;
        pp->deep[lij(pp,ii,jj)] = 0;
        b->breaking(ii,jj) = 0;
    }

    c.blkold.assign((size_t)(c.nx/2)*(c.ny>>sy),0);

    // semi-implicit step: the face discharges of t^n, not known (sflow_momentum_SI::q_fresh)
    if(c.psim!=nullptr && c.lev>=1 && b0->sg==nullptr)
    for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
    for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
    {
        const std::array<slice*,sflow_momentum_SI::NTL> h = c.psim->levels();
        for(slice *s : h)
        (*s)(ii,jj) = NAN;

        // and the state of the non-hydrostatic pressure
        if(c.psim->nh_on())
        for(slice *s : c.psim->nh_state())
        (*s)(ii,jj) = NAN;
    }
}

// a solid block keeps the defaults: all its cells solid (with the level-0 flags, flagl, the four children of a block
// share the flag of their parent; with G 60 2 a block at the edge of a solid holds solid and fluid cells)
bool sflow_amr::block_solid(sflow_amr_patch &c, int bi, int bj)
{
    const int i0 = EXT+2*bi, j0 = EY+ychild(bj);
    for(int a=0;a<2;++a)
    for(int d=0;d<=sy;++d)
    if(c.pp->flagslice4[lij(c.pp,i0+a,j0+d)]>=0)
    return false;
    return true;
}

// G 60 2 (fsolid_build): the solid and fluid flags of cell (I,J) of level l, from the geometry where the level has
// them, otherwise of its level-0 cell
int sflow_amr::flagl(int l, int I, int J)
{
    if(l>=1 && l<(int)fsol.size() && !fsol[l].empty())
    {
        const uint64_t key = (uint64_t(uint32_t(I))<<32) | uint64_t(uint32_t(J));
        auto it = fsol[l].find(key);
        if(it!=fsol[l].end())
        return it->second;
    }
    return flag0(fsh(I,l),fsh(J,ysh(l)));
}

// the cells of the fresh level-l patches that an old patch held (all four cells of a block lie in
// the same old patch: patch boxes are tile aligned)
void sflow_amr::ini_patch_old(int l, vector<reefamr_patch*> &oldP)
{
    const int ntl = (si==1 && b0->sg==nullptr) ? sflow_momentum_SI::NTL : 0;
    const int nlo = (ntl>0) ? 8 : 0;        // (the faces at the low sides)
    const int ntn = (ntl>0 && psim0->nh_on()) ? sflow_momentum_SI::NTN : 0;     // A 220 2/3
    old_run(l,17+ntl+nlo+ntn,7140+l,oldP,
            [&](reefamr_patch *q, int io, int jo, double *v)
            {
                sflow_amr_patch *o = SP(q);
                lexer *qp = o->pp;
                fdm2D *ob = o->b;
                v[0] = ob->WL(io,jo);  v[1] = ob->UH(io,jo);  v[2] = ob->VH(io,jo);
                v[3] = ob->eta(io,jo); v[4] = ob->U(io,jo);   v[5] = ob->V(io,jo);
                v[6] = ob->WH(io,jo);  v[7] = ob->W(io,jo);   v[8] = ob->press(io,jo);
                v[9] = ob->UA(io,jo);  v[10] = ob->VA(io,jo); v[11] = ob->MX(io,jo); v[12] = ob->MY(io,jo);
                v[13] = qp->wet[lij(qp,io,jo)];
                v[14] = qp->deep[lij(qp,io,jo)];
                // shoreline offset of a covered cell, as a patch that is kept holds it (prolongation of
                // the fresh children)
                v[15] = o->sfc[lij(qp,io,jo)];
                // breaking with persistence (A 248 1): the flag carries over to the next step
                v[16] = ob->breaking(io,jo);
                // semi-implicit step: the discharges of the faces at the high sides of the cell and the time levels
                if(ntl>0)
                {
                const std::array<slice*,sflow_momentum_SI::NTL> h = o->psim->levels();
                for(int k=0; k<ntl; ++k)
                v[17+k] = o->psim->qini ? (*h[k])(io,jo) : NAN;
                // and those at its low sides, for the cells at the low edges of the new patch
                for(int k=0; k<nlo; ++k)
                v[17+ntl+k] = o->psim->qini ? ((k%2==0) ? (*h[k])(io-1,jo) : (*h[k])(io,jo-1)) : NAN;
                }
                if(ntn>0)
                {
                const std::array<slice*,sflow_momentum_SI::NTN> h = o->psim->nh_state();
                for(int k=0; k<ntn; ++k)
                v[17+ntl+nlo+k] = o->psim->qini ? (*h[k])(io,jo) : NAN;
                }
            },
            [&](reefamr_patch *q, int id, int ii, int jj, const double *v)
            {
                sflow_amr_patch &c = *SP(q);
                const int bi = (ii-EXT)/2, bj = (jj-EY)>>sy;
                if(block_solid(c,bi,bj))
                return;
                lexer *pp = c.pp;
                fdm2D *b = c.b;
                b->WL(ii,jj) = v[0];  b->UH(ii,jj) = v[1];  b->VH(ii,jj) = v[2];
                b->eta(ii,jj) = v[3]; b->U(ii,jj) = v[4];   b->V(ii,jj) = v[5];
                b->WH(ii,jj) = v[6];  b->W(ii,jj) = v[7];   b->press(ii,jj) = v[8];
                b->UA(ii,jj) = v[9];  b->VA(ii,jj) = v[10]; b->MX(ii,jj) = v[11]; b->MY(ii,jj) = v[12];
                pp->wet[lij(pp,ii,jj)] = (int)v[13];
                pp->deep[lij(pp,ii,jj)] = (int)v[14];
                c.sfc[lij(pp,ii,jj)] = v[15];
                if(p0->A248==1)
                b->breaking(ii,jj) = (int)v[16];
                if(ntl>0)
                {
                const std::array<slice*,sflow_momentum_SI::NTL> h = c.psim->levels();
                for(int k=0; k<ntl; ++k)
                (*h[k])(ii,jj) = v[17+k];
                // the faces on the low edges of the box: a patch that is kept has them, a patch with another box around the
                // same cells took the mean of the cells instead (q_fresh), and which patches keep their box depends on
                // the ranks.  (An edge to another patch: si_fillq)
                for(int k=0; k<nlo; ++k)
                {
                if(k%2==0 && ii==EXT)
                (*h[k])(ii-1,jj) = v[17+ntl+k];
                if(k%2==1 && jj==EY)
                (*h[k])(ii,jj-1) = v[17+ntl+k];
                }
                }
                if(ntn>0)
                {
                const std::array<slice*,sflow_momentum_SI::NTN> h = c.psim->nh_state();
                for(int k=0; k<ntn; ++k)
                (*h[k])(ii,jj) = v[17+ntl+nlo+k];
                }
                c.blkold[(size_t)bi*(c.ny>>sy)+bj] = 1;
            });
}

// the other blocks of the fresh level-l patches: prolonged from the parent (prolong_parts of the
// four children and the parent's values on its rank), finished with the child depths, then the
// mass and momentum of a wet parent restored exactly (at a shoreline: shore_fit) and the water
// level of a dry one kept
void sflow_amr::ini_patch_prolong(int l)
{
    const int nv = 4*NPR+8;

    block_down_if(l,nv,7160+l,
                  [&](reefamr_patch *q) { return q->fresh; },
                  [&](const reefamr_block &B, int key, double *v)
                  {
                      gh G = grid(B.g);
                      const int ic = B.ic, jc = B.jc;
                      for(int a=0;a<2;++a)
                      for(int d=0;d<=sy;++d)
                      prolong_parts(B.g,ic,jc,a==0?-1:1,(sy==0) ? 0 : (d==0?-1:1),&v[(2*a+d)*NPR]);
                      double *w = &v[4*NPR];
                      w[0] = G.q->wet[lij(G.q,ic,jc)];
                      w[1] = (*sWL[B.g+1])(ic,jc);
                      w[2] = (*sUH[B.g+1])(ic,jc);
                      w[3] = (*sVH[B.g+1])(ic,jc);
                      w[4] = (*sWH[B.g+1])(ic,jc);
                      w[5] = G.b->press(ic,jc);
                      w[6] = G.b->breaking(ic,jc);
                      w[7] = G.b->depth(ic,jc);
                  },
                  [&](reefamr_patch *q, int id, int kb, const double *v)
                  {
                      sflow_amr_patch &c = *SP(q);
                      const int nby = c.ny>>sy;
                      const int bi = kb/nby, bj = kb%nby;
                      if(block_solid(c,bi,bj) || c.blkold[kb])
                      return;
                      ini_block(c,bi,bj,v);
                  });
}

void sflow_amr::ini_block(sflow_amr_patch &c, int bi, int bj, const double *pv)
{
    lexer *pp = c.pp;
    fdm2D *b = c.b;
    const double wd = p0->A244;
    const int i0 = EXT+2*bi, j0 = EY+ychild(bj);
    const double *w = &pv[4*NPR];
    double v[NVMAX];

    for(int a=0;a<2;++a)
    for(int d=0;d<=sy;++d)
    {
        int ii = i0+a, jj = j0+d;
        prolong_finish(&pv[(2*a+d)*NPR],b->depth(ii,jj),v);
        b->WL(ii,jj)=v[0]; b->UH(ii,jj)=v[1]; b->VH(ii,jj)=v[2]; b->WH(ii,jj)=v[8];
        b->press(ii,jj) = w[5];
        // breaking with persistence (A 248 1): the children take the flag of the parent
        if(p0->A248==1)
        b->breaking(ii,jj) = (int)w[6];
        if(bous==1)
        {
        b->UA(ii,jj)=v[10]; b->VA(ii,jj)=v[11]; b->MX(ii,jj)=v[12]; b->MY(ii,jj)=v[13];
        }
        pp->wet[lij(pp,ii,jj)]=(int)v[6];
    }

    // (2D grid: the 2x1 children)
    const int nch = 2<<sy;
    int nw = (sy==0) ? pp->wet[lij(pp,i0,j0)] + pp->wet[lij(pp,i0+1,j0)]
                     : pp->wet[lij(pp,i0,j0)] + pp->wet[lij(pp,i0+1,j0)] + pp->wet[lij(pp,i0,j0+1)] + pp->wet[lij(pp,i0+1,j0+1)];

    // shoreline: a wet parent some of whose children fall dry (the parent's surface below their bed): the children
    // take one water surface that holds the parent's volume, the dry ones the film A 244 (shore_fit); the
    // parent's surface alone would give them another volume.  The momentum of the parent goes to the wet children by
    // their depth.  Not in the initial hierarchy: its children start from the surface (a lake at rest)
    if(nw<nch && (int)w[0]==1 && pv[0]==2.0 && !dryfill)
    shore_fit(c,i0,j0,pv);
    else
    // a dry parent above the film (the film a receding shoreline leaves behind: sflow_eta::wetdry dries cells
    // without taking their water) passes its water level on to its children instead of the film A 244.  The
    // patches following a shoreline (G 22) otherwise lost that water at every fresh block (Thacker bowl:
    // 1.6e-3 of the mass in 11 s, which hid as much of the gain of the wet-dry resets)
    // In the initial hierarchy (the initial state is a surface) such a parent is a cell the wet-dry flags hold dry
    // although it is deep (sflow_eta::wetdry: a channel one cell wide, both neighbours across it dry): its children
    // take its surface over their own bed, not its water level (a lake at rest; the water level of a 400 m channel
    // cell over the beds of its 50 m children put the surface metres above and below the lake)
    if((int)w[0]==0 && pv[0]==0.0 && w[1]>film)
    {
        for(int a=0;a<2;++a)
        for(int d=0;d<=sy;++d)
        {
            if(dryfill)
            {
            const double h = w[1] - w[7] + b->depth(i0+a,j0+d);
            b->WL(i0+a,j0+d) = h>wd ? h : film;
            pp->wet[lij(pp,i0+a,j0+d)] = h>wd ? 1 : 0;
            }
            else
            b->WL(i0+a,j0+d) = w[1];
        }
    }
    else
    // a wet parent without water: semi-implicit step, a dry cell (WL 0) that its higher neighbour has just wetted
    // (sflow_eta::wetdry).  Its children hold none (the scaling below divided 0 by 0: NaN in the eta system, which was then
    // not solved until the next regrid)
    if((int)w[0]==1 && !(w[1]>0.0))
    {
        for(int a=0;a<2;++a)
        for(int d=0;d<=sy;++d)
        {
            b->WL(i0+a,j0+d) = 0.0;
            b->UH(i0+a,j0+d) = b->VH(i0+a,j0+d) = b->WH(i0+a,j0+d) = 0.0;
            if(bous==1)
            b->MX(i0+a,j0+d) = b->MY(i0+a,j0+d) = 0.0;
        }
    }
    else
    // curvilinear grid: the volumes of the children (area weighted) sum to the parent's
    if(nw==nch && (int)w[0]==1 && pp->geo_curv==1)
    {
        double ar[2][2], at=0.0;
        for(int a=0;a<2;++a)
        for(int d=0;d<=sy;++d)
        {
        ar[a][d] = pp->AREA2D[lij(pp,i0+a,j0+d)];
        at += ar[a][d];
        }
        double sw=0.0, su=0.0, sv=0.0, sh=0.0;
        for(int a=0;a<2;++a)
        for(int d=0;d<=sy;++d)
        {
        sw += ar[a][d]*b->WL(i0+a,j0+d);
        su += ar[a][d]*b->UH(i0+a,j0+d);
        sv += ar[a][d]*b->VH(i0+a,j0+d);
        sh += ar[a][d]*b->WH(i0+a,j0+d);
        }
        const double du = at*w[2] - su, dv = at*w[3] - sv, dw = at*w[4] - sh;
        const double fw = at*w[1]/sw;

        for(int a=0;a<2;++a)
        for(int d=0;d<=sy;++d)
        {
            b->UH(i0+a,j0+d) += b->WL(i0+a,j0+d)/sw*du;
            b->VH(i0+a,j0+d) += b->WL(i0+a,j0+d)/sw*dv;
            b->WH(i0+a,j0+d) += b->WL(i0+a,j0+d)/sw*dw;
            b->WL(i0+a,j0+d) *= fw;
        }
    }
    else
    if(nw==nch && (int)w[0]==1 && sy==0)
    {
        double sw = b->WL(i0,j0)+b->WL(i0+1,j0);
        double su = b->UH(i0,j0)+b->UH(i0+1,j0);
        double sv = b->VH(i0,j0)+b->VH(i0+1,j0);
        double sh = b->WH(i0,j0)+b->WH(i0+1,j0);
        double du = 2.0*w[2] - su;
        double dv = 2.0*w[3] - sv;
        double dw = 2.0*w[4] - sh;
        double fw = 2.0*w[1]/sw;

        for(int a=0;a<2;++a)
        {
            b->UH(i0+a,j0) += b->WL(i0+a,j0)/sw*du;
            b->VH(i0+a,j0) += b->WL(i0+a,j0)/sw*dv;
            b->WH(i0+a,j0) += b->WL(i0+a,j0)/sw*dw;
            b->WL(i0+a,j0) *= fw;
        }
    }
    else
    if(nw==4 && (int)w[0]==1)
    {
        double sw = b->WL(i0,j0)+b->WL(i0+1,j0)+b->WL(i0,j0+1)+b->WL(i0+1,j0+1);
        double su = b->UH(i0,j0)+b->UH(i0+1,j0)+b->UH(i0,j0+1)+b->UH(i0+1,j0+1);
        double sv = b->VH(i0,j0)+b->VH(i0+1,j0)+b->VH(i0,j0+1)+b->VH(i0+1,j0+1);
        double sh = b->WH(i0,j0)+b->WH(i0+1,j0)+b->WH(i0,j0+1)+b->WH(i0+1,j0+1);
        double du = 4.0*w[2] - su;
        double dv = 4.0*w[3] - sv;
        double dw = 4.0*w[4] - sh;
        double fw = 4.0*w[1]/sw;

        for(int a=0;a<2;++a)
        for(int d=0;d<=sy;++d)
        {
            b->UH(i0+a,j0+d) += b->WL(i0+a,j0+d)/sw*du;
            b->VH(i0+a,j0+d) += b->WL(i0+a,j0+d)/sw*dv;
            b->WH(i0+a,j0+d) += b->WL(i0+a,j0+d)/sw*dw;
            b->WL(i0+a,j0+d) *= fw;
        }
    }

    // G 60 2: the solid children of a block at the edge of a solid hold no water (the fluid ones the parent's)
    for(int a=0;a<2;++a)
    for(int d=0;d<=sy;++d)
    if(pp->flagslice4[lij(pp,i0+a,j0+d)]<0)
    {
        b->WL(i0+a,j0+d) = film;
        b->UH(i0+a,j0+d) = b->VH(i0+a,j0+d) = b->WH(i0+a,j0+d) = 0.0;
        if(bous==1)
        b->UA(i0+a,j0+d) = b->VA(i0+a,j0+d) = b->MX(i0+a,j0+d) = b->MY(i0+a,j0+d) = 0.0;
        pp->wet[lij(pp,i0+a,j0+d)] = 0;
    }

    for(int a=0;a<2;++a)
    for(int d=0;d<=sy;++d)
    {
        int ii = i0+a, jj = j0+d;
        int wt = pp->wet[lij(pp,ii,jj)];
        double wlvl = fabs(b->WL(ii,jj))>wd ? b->WL(ii,jj) : 1.0e20;
        b->eta(ii,jj) = b->WL(ii,jj) - b->depth(ii,jj);
        b->U(ii,jj) = wt==1 ? b->UH(ii,jj)/wlvl : 0.0;
        b->V(ii,jj) = wt==1 ? b->VH(ii,jj)/wlvl*p0->y_dir : 0.0;
        b->W(ii,jj) = wt==1 ? b->WH(ii,jj)/wlvl : 0.0;
        if(bous==1)
        {
        b->U(ii,jj) = wt==1 ? b->MX(ii,jj)/wlvl : 0.0;
        b->V(ii,jj) = wt==1 ? b->MY(ii,jj)/wlvl*p0->y_dir : 0.0;
        }
        pp->deep[lij(pp,ii,jj)] = wt;
    }
}

// shoreline: the children of a wet parent at a shoreline (ini_block) at one water surface s with the parent's
// volume, sum_k A_k max(s + depth_k, A 244) = A WL_parent (A_k: the child areas, A their sum), the children
// with s + depth_k above A 244 wet; velocities as prolonged (also for a child that falls wet only now), the
// momentum of the parent (UH, VH, WH) restored over the wet children by their depth
void sflow_amr::shore_fit(sflow_amr_patch &c, int i0, int j0, const double *pv)
{
    lexer *pp = c.pp;
    fdm2D *b = c.b;
    const double wd = p0->A244;
    const double fl = film;     // on the dry children (semi-implicit step: none)
    const double *w = &pv[4*NPR];
    const int n = 2<<sy;

    int ci[4], cj[4], pk[4];
    double A[4], dep[4], at=0.0;
    for(int k=0; k<n; ++k)
    {
        // (the values of the child (a,d) start at pv[(2a+d) NPR], as packed by ini_patch_prolong; 2D grid: d = 0)
        const int a = (sy==0) ? k : k/2, d = (sy==0) ? 0 : k%2;
        pk[k] = 2*a+d;
        ci[k] = i0+a;
        cj[k] = j0+d;
        A[k] = (pp->geo_curv==1) ? pp->AREA2D[lij(pp,ci[k],cj[k])] : 1.0;
        dep[k] = b->depth(ci[k],cj[k]);
        at += A[k];
    }

    // the surface: f(s) = sum_k A_k max(s + dep_k, fl) increases piecewise linearly; on the segment where the
    // children up to m (by the levels fl - dep_k where they start to take water) are wet,
    // s = (V - fl sum_dry A - sum_wet A dep) / sum_wet A
    const double V = at*w[1];
    int ord[4];
    for(int k=0; k<n; ++k)
    ord[k] = k;
    std::sort(ord,ord+n,[&](int x, int y) { return dep[x]>dep[y]; });

    double s = 0.0;
    for(int m=1; m<=n; ++m)
    {
        double aw=0.0, ad=0.0, ab=0.0;
        for(int q=0; q<n; ++q)
        {
            const int k = ord[q];
            if(q<m)
            {
            aw += A[k];
            ab += A[k]*dep[k];
            }
            else
            ad += A[k];
        }
        s = (V - fl*ad - ab)/aw;
        if(m==n || s <= fl - dep[ord[m]])
        break;
    }

    double h[4], sh=0.0;
    int wt[4], nw=0;
    for(int k=0; k<n; ++k)
    {
        h[k] = MAX(s + dep[k], fl);
        wt[k] = (h[k]>wd+eps) ? 1 : 0;
        nw += wt[k];
        if(wt[k]==1)
        sh += A[k]*h[k];
    }

    // all within the film: the parent's water level on every child
    if(nw==0)
    {
        for(int k=0; k<n; ++k)
        {
            b->WL(ci[k],cj[k]) = w[1];
            b->UH(ci[k],cj[k]) = b->VH(ci[k],cj[k]) = b->WH(ci[k],cj[k]) = 0.0;
            if(bous==1)
            b->MX(ci[k],cj[k]) = b->MY(ci[k],cj[k]) = 0.0;
            pp->wet[lij(pp,ci[k],cj[k])] = 0;
        }
        return;
    }

    double su=0.0, sv=0.0, sw=0.0;
    for(int k=0; k<n; ++k)
    {
        const double *r = &pv[pk[k]*NPR];
        const double hk = (wt[k]==1) ? h[k] : 0.0;
        b->WL(ci[k],cj[k]) = h[k];
        b->UH(ci[k],cj[k]) = hk*r[2];
        b->VH(ci[k],cj[k]) = hk*r[3];
        b->WH(ci[k],cj[k]) = hk*r[4];
        if(bous==1)
        {
        b->MX(ci[k],cj[k]) = hk*r[7];
        b->MY(ci[k],cj[k]) = hk*r[8];
        if(wt[k]==0)
        b->UA(ci[k],cj[k]) = b->VA(ci[k],cj[k]) = 0.0;
        }
        pp->wet[lij(pp,ci[k],cj[k])] = wt[k];
        su += A[k]*b->UH(ci[k],cj[k]);
        sv += A[k]*b->VH(ci[k],cj[k]);
        sw += A[k]*b->WH(ci[k],cj[k]);
    }

    const double du = at*w[2] - su, dv = at*w[3] - sv, dw = at*w[4] - sw;
    for(int k=0; k<n; ++k)
    if(wt[k]==1)
    {
        b->UH(ci[k],cj[k]) += h[k]/sh*du;
        b->VH(ci[k],cj[k]) += h[k]/sh*dv;
        b->WH(ci[k],cj[k]) += h[k]/sh*dw;
    }
}

void sflow_amr::ini_patch_finish(lexer *p, sflow_amr_patch &c)
{
    lexer *pp = c.pp;
    fdm2D *b = c.b;

    for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
    for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
    {
        b->eta_n(ii,jj) = b->eta(ii,jj);
        b->hp(ii,jj) = b->WL(ii,jj);
        pp->wet_n[lij(pp,ii,jj)] = pp->wet[lij(pp,ii,jj)];
    }

    pp->dt = p->dt;
    pp->dt_old = p->dt_old;
    pp->simtime = p->simtime;
    pp->count = p->count;
}

// --------------------------------------------------------------------- multi-block level 0
// blocks 1..: bed from the block nodes (mean of the four node bed levels, as lexer::geometry_bed; swept: A 209),
// state as sflow_f::ini_fsf (F 60, F 72 boxes by the cell centroid), wet flags as level 0
void sflow_amr::blocks_ini(lexer *p, ghostcell *pgc)
{
    // the fine bed of the patches takes level-0 beds beyond the rank arrays from the nodes
    // (native_bed): check that the native bed of block 0 is the mean of the node levels
    if(maxlev>=1)
    {
        int bad=0;
        for(int ii=0; ii<p->knox; ++ii)
        for(int jj=0; jj<p->knoy; ++jj)
        if(nring[lij(p,ii,jj)]==0 && p->flagslice4[lij(p,ii,jj)]>0 && b0->bed(ii,jj)!=native_bed(ii+O0i,jj+O0j))
        ++bad;
        bad = pgc->globalisum(bad);
        if(bad>0 && p->mpirank==0)
        cout<<"SFLOW AMR: multi-block grid, "<<bad<<" level-0 cells with a bed other than the mean of their nodes (bit for bit);"
            <<" the fine bed next to the rank boundaries may differ"<<endl;
    }

    // subgrid bathymetry (A 237 1): the raster for the tables of the blocks (that of level 0: sflow_f_ini)
    hydro_raster subras;
    string suberr;

    if(b0->sg!=nullptr && !lev[0].empty())
    subras.read("subgrid-topo.asc",suberr);

    comms_off guard(pgc);

    for(int id : lev[0])
    {
        sflow_amr_patch *c = SP(id);
        lexer *pp = c->pp;
        fdm2D *pb = c->b;
        c->phll->amr_id = id+1;

        for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
        for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
        {
            const int i = ii-EXT, j = jj-EXT;
            // as lexer::geometry_bed (the same order of the sum)
            double x,y,z00,z10,z01,z11;
            block_node_any(c->blk,i,j,x,y,z00);
            block_node_any(c->blk,i+1,j,x,y,z10);
            block_node_any(c->blk,i,j+1,x,y,z01);
            block_node_any(c->blk,i+1,j+1,x,y,z11);
            const double zb = swbed.empty() ? MAX(0.25*(z00 + z10 + z01 + z11),p->global_zmin) : swept_bed(c->blk,i,j);
            pb->bed(ii,jj) = pb->bed0(ii,jj) = pb->topobed(ii,jj) = pb->solidbed(ii,jj) = zb;
            pb->depth(ii,jj) = p->wd - pb->bed(ii,jj);
            pb->ks(ii,jj) = ks_at(pp,ii,jj);
            pb->cl(ii,jj) = 0.0;
        }

        if(b0->sg!=nullptr)
        pb->sg = new sflow_subgrid(pp,pb,subras,p->wd);

        for(int ii=pp->imin; ii<pp->imin+pp->imax-1; ++ii)
        for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
        pb->dfx(ii,jj) = 0.5*(pb->depth(ii+1,jj)+pb->depth(ii,jj));

        for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
        for(int jj=pp->jmin; jj<pp->jmin+pp->jmax-1; ++jj)
        pb->dfy(ii,jj) = 0.5*(pb->depth(ii,jj+1)+pb->depth(ii,jj));

        ini_patch_defaults(*c);

        for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
        for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
        {
            const int q = lij(pp,ii,jj);
            double eta = 0.0;
            for(int qn=0; qn<p->F72; ++qn)
            if(pp->XC2D[q]>=p->F72_xs[qn] && pp->XC2D[q]<p->F72_xe[qn] && pp->YC2D[q]>=p->F72_ys[qn] && pp->YC2D[q]<p->F72_ye[qn])
            eta = p->F72_h[qn]-p->wd;
            pb->eta(ii,jj) = eta;
            pb->WL(ii,jj) = MAX(eta + pb->depth(ii,jj),0.0);

            if(pb->sg!=nullptr && ii>=-1 && ii<=pp->knox && jj>=-1 && jj<=pp->knoy)
            pb->WL(ii,jj) = pb->sg->volume(ii,jj,eta);
        }

        // X 10 3 (X 207 0): the draft of the ship depresses the water level at t = 0, as on level 0
        // (sixdof_obj_2D::ini_shipwave)
        // (X 402 1: the equilibrium depression of the applied pressure, eta = pbh, as level 0)
        if(shipmode==3 && p->X207==0)
        {
            zone_setup(p0);
            ship_fields(*c,p->X402>=1);
            for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
            for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
            {
                i=ii; j=jj;
                const double H = sixdof_obj::volume_draft(p) ? 1.0 : c->pship->Hsolid(pp,pb->fs);
                pb->eta(ii,jj) = (p->X402>=1) ? pb->pbh(ii,jj) : -H*c->pship->draft(ii,jj);
                pb->WL(ii,jj) = MAX(pb->eta(ii,jj) + pb->depth(ii,jj),0.0);
            }
        }

        for(int ii=0; ii<pp->knox; ++ii)
        for(int jj=0; jj<pp->knoy; ++jj)
        pp->wet[lij(pp,ii,jj)]=1;

        // B 522 relaxation and beach zones: the state at the start as sflow_f::ini
        if(c->pio!=nullptr)
        c->pio->zones_ini2D(pp,pb,pgc);

        c->pfsf->depth_update(pp,pb,pgc,pb->WL);

        ini_patch_finish(p,*c);
    }

    // X 10 3: the cells of the hull on the blocks
    ship_parts(pgc,false);
}

// the cells around the blocks and the ring of level 0, from the stage input of their holders
void sflow_amr::fill_level0(ghostcell *pgc, int s)
{
    fsrc.g = fdst.g = -99;
    fill_run0(NV,7099,
              [&](const reefamr_fill &f, double *v) { eval_fill(f,v); },
              [&](reefamr_patch *c, int n, const reefamr_fill &f, const double *w) { store_fill(SP(c),n,f.di,f.dj,w); },
              [&](const reefamr_fill &f, const double *w) { store_native(f.di,f.dj,w); });

    {
    comms_off guard(pgc);
    for(int n : lev[0])
    apply_bc(pgc,*SP(n),s);
    }

    // the ghost copies of the ring cells on the other ranks
    exchange_level0(p0,b0,pgc,s,true);
}

// SFLOW on a device (sflow_f_device_mb.cpp)
void sflow_amr::device_blocks(vector<dev_block> &v)
{
    v.clear();
    for(int id : lev[0])
    {
        sflow_amr_patch *c = SP(id);
        dev_block d;
        d.id = id;
        d.pp = c->pp;
        d.b = c->b;
        d.pflow = pflow_of(c);
        d.open = (c->pio!=nullptr);
        d.psim = c->psim;
        const int bk = c->blk;
        const bool blk1 = bk>0 && bk<int(bzone[0].size());
        d.tlo = (blk1 && bzone[0][bk]>=0) ? EXT : 0;
        d.thi = (blk1 && bzone[1][bk]>=0) ? EXT : 0;
        if(blk1 && (bopen[0][bk]>=0 || bopen[1][bk]>=0))
        d.why = "the open faces of G 54";
        else
        if(blk1 && (bzr[0][bk]>=0 || bzr[1][bk]>=0 || bzr[2][bk]>=0 || bzr[3][bk]>=0))
        d.why = "relaxation and beach zones on the faces of the blocks (B 522 with B 520 methods 1, 2)";
        else
        if(blk1 && (bzone[2][bk]>=0 || bzone[3][bk]>=0))
        d.why = "edge zones on the j faces of the blocks (B 522)";
        v.push_back(d);
    }
}

// the gauges (sflow_amr::gauges): per gauge the grid (-1 level 0, else the patch, -2 none) and its cell
void sflow_amr::device_gauges(lexer *p, vector<int> &g, vector<int> &gi, vector<int> &gj)
{
    if(p->P51>0 && (gk_gen!=plan_gen || int(gk_g.size())!=p->P51))
    locate_gauges(p);
    g.clear(); gi.clear(); gj.clear();
    for(size_t k=0; k<gk_g.size(); ++k)
    {
        g.push_back(gk_g[k]);
        gi.push_back(gk_i[k]);
        gj.push_back(gk_j[k]);
    }
}

// the cells of the mass of the log (sflow_amr::mass) and their areas, in the order of its sum: level 0 without the ring,
// then the own cells of every block (its id in bid), in lexer indices
void sflow_amr::device_mass_cells(lexer *p, vector<long> &q0, vector<double> &a0, vector<int> &bid, vector<vector<long>> &qb,
                                  vector<vector<double>> &ab)
{
    q0.clear(); a0.clear(); bid.clear(); qb.clear(); ab.clear();
    SLICELOOP4
    if(nblk==0 || nring[IJ]==0)
    {
        q0.push_back(IJ);
        a0.push_back((p->geo_curv==1) ? p->AREA2D[IJ] : p->DXN[IP]*p->DYN[JP]);
    }
    for(int n : lev[0])
    {
        sflow_amr_patch *c = SP(n);
        lexer *pp = c->pp;
        bid.push_back(n);
        qb.push_back(vector<long>());
        ab.push_back(vector<double>());
        for(int ii=EXT; ii<EXT+c->nx; ++ii)
        for(int jj=EY; jj<EY+c->ny; ++jj)
        {
            qb.back().push_back(lij(pp,ii,jj));
            ab.back().push_back(pp->AREA2D[lij(pp,ii,jj)]);
        }
    }
}

void sflow_amr::device_mass(double m)
{
    dmass = m;
    dmass_set = true;
}

void sflow_amr::device_fillmap(vector<double> &m)
{
    m.clear();
    const double wd = p0->A244;
    fill_run0(3,7098,
              [&](const reefamr_fill &f, double *v)
              {
                  if(f.kind==0)
                  {
                      v[0] = f.g;
                      v[1] = f.si;
                      v[2] = f.sj;
                  }
                  else
                  {
                      v[0] = -9.0;
                      v[1] = wd-f.aux;
                      v[2] = 0.0;
                  }
              },
              [&](reefamr_patch *c, int n, const reefamr_fill &f, const double *w)
              {
                  m.push_back(n); m.push_back(f.di); m.push_back(f.dj);
                  m.push_back(w[0]); m.push_back(w[1]); m.push_back(w[2]);
              },
              [&](const reefamr_fill &f, const double *w)
              {
                  m.push_back(-1); m.push_back(f.di); m.push_back(f.dj);
                  m.push_back(w[0]); m.push_back(w[1]); m.push_back(w[2]);
              });
}

void sflow_amr::device_follow(lexer *p)
{
    for(int id : lev[0])
    {
        sflow_amr_patch *c = SP(id);
        c->pp->dt = p->dt;
        c->pp->dt_old = p->dt_old;
        c->pp->simtime = p->simtime;
        c->pp->count = p->count;
        c->pp->amr_follow(*p);
    }
}

// values of a ring cell into level 0 (stage input, as store_fill)
void sflow_amr::store_native(int ii, int jj, const double *w)
{
    lexer *p = p0;
    fdm2D *b = b0;
    (*sWL[0])(ii,jj) = w[0];
    (*sUH[0])(ii,jj) = w[1];
    (*sVH[0])(ii,jj) = w[2];
    b->eta(ii,jj) = w[3];
    b->U(ii,jj) = w[4];
    b->V(ii,jj) = w[5];
    b->hp(ii,jj) = w[0];
    p->wet[lij(p,ii,jj)] = (int)w[6];
    p->deep[lij(p,ii,jj)] = (int)w[7];
    (*sWH[0])(ii,jj) = w[8];
    b->W(ii,jj) = w[9];
    if(bous==1)
    {
    b->UA(ii,jj) = w[10];
    b->VA(ii,jj) = w[11];
    b->MX(ii,jj) = w[12];
    b->MY(ii,jj) = w[13];
    }
}

// --------------------------------------------------------------------- stage data
void sflow_amr::cache_stage(int s)
{
    // the arrays of the stage change: none kept (eval_fill, store_fill)
    fsrc.g = fdst.g = -99;

    sWL.assign(P.size()+1,nullptr);
    sUH.assign(P.size()+1,nullptr);
    sVH.assign(P.size()+1,nullptr);
    sWH.assign(P.size()+1,nullptr);

    slice *WLo,*UHo,*VHo,*WHo;
    pmom0->stage_io(s,b0,sWL[0],sUH[0],sVH[0],WLo,UHo,VHo);
    pmom0->stage_io_w(s,b0,sWH[0],WHo);

    for(size_t n=0; n<P.size(); ++n)
    {
    SP(n)->pmom->stage_io(s,SP(n)->b,sWL[n+1],sUH[n+1],sVH[n+1],WLo,UHo,VHo);
    SP(n)->pmom->stage_io_w(s,SP(n)->b,sWH[n+1],WHo);
    }
}

// shoreline: the restricted water surface of grid g (index id+1 as sWL), NaN where none
double *sflow_amr::sfc_of(int g)
{
    if(g<0)
    return sfs0->V;
    return SP(g)->sfc.data();
}

// G 7 1: the covered cells of the grids of level l at a shoreline after a stage of their own (the restriction
// follows after the steps of the finer level): their surface is the restricted surface of the wet children,
// moved with the water level.  The halo of level 0 holds the offsets and wet flags of the neighbour ranks
// (exchange_level0), so it is shifted alike without an exchange; cells without an offset keep their bits
void sflow_amr::sfc_stage(int l)
{
    auto shift = [&](lexer *q, fdm2D *b, const double *D)
    {
        for(int ii=q->imin; ii<q->imin+q->imax; ++ii)
        for(int jj=q->jmin; jj<q->jmin+q->jmax; ++jj)
        {
            const int k = lij(q,ii,jj);
            if(!std::isnan(D[k]) && q->wet[k]==1)
            b->eta(ii,jj) += D[k];
        }
    };

    if(l==0)
    shift(p0,b0,sfs0->V);

    for(int n : lev[l])
    shift(SP(n)->pp,SP(n)->b,SP(n)->sfc.data());
}

// the grids of level l hold no restricted surface (before their cells are restricted again)
void sflow_amr::sfc_reset(int l)
{
    if(l==0)
    std::fill(sfs0->V,sfs0->V+(size_t)p0->imax*p0->jmax,NAN);

    for(int n : lev[l])
    std::fill(SP(n)->sfc.begin(),SP(n)->sfc.end(),NAN);
}

// well balanced prolongation from grid g (coarse cell ic,jc): the surface eta is interpolated
// with minmod slopes (switched off next to dry or solid cells), the fine depth follows from the
// fine bed; momentum through u.  Thin films (h_c < 3 A 244) copy the parent depth.
// v: WL, UH, VH, eta, U, V, wet, deep, WH, W
// prolongation of the coarse cell (ic,jc) of grid g into its child in quadrant (ox,oy), in two
// parts: prolong_parts on the rank of the parent (interpolated surface and velocities, without
// the child), prolong_finish with the child depth (on the rank of the child: placed patches)
void sflow_amr::prolong(int g, int ic, int jc, int ox, int oy, double depthf, double *v)
{
    double r[NPR];
    prolong_parts(g,ic,jc,ox,oy,r);
    prolong_finish(r,depthf,v);
}

// r[0] 0 dry parent, 1 shallow parent (its values), 2 interpolated, 3 dry parent whose bed lies above
// the surface of its wet neighbours (dryfill), 4 shallow parent with a water surface (dryfill); r[1] surface (2, 3, 4)
// or water level (1), r[2..4] velocities (2) or UH, VH, WH (1, 4), r[5..8] Boussinesq u_a, v_a, M/H,
// r[9] the parent's water level (4), r[10] the water the parent has for the outflow into the patch (1, 2, 4): its
// water level, G 7 1 that of sub_budget
//
// Shoreline: the surface of a covered cell is the restricted surface of its wet children (sfc: its offset), not its
// mean water level plus mean bed, which lies above the water where children are dry.  With dryfill (the
// fresh patches of the initial hierarchy: the initial state is a water surface) the children of a dry or
// shallow parent take the surface of the parent or of its wet neighbours: a lake at rest starts at rest
// where the coarser grid does not resolve the shoreline.  Not for the ghost cells (a wet ghost cell would
// exchange mass with a coarse cell that cannot take it) and not at a later regrid (the children of a dry
// parent stay dry: its mass is what it is)
void sflow_amr::prolong_parts(int g, int ic, int jc, int ox, int oy, double *r)
{
    // the parts that belong to the parent cell (its values, its limited slopes) are the same for its four children:
    // within one fill of a level (pc_on, fill_level) they are kept and a child takes them from there
    pcent local;
    pcent *E = &local;
    if(pc_on)
    {
        E = &pcache[(unsigned(ic)*73856093u ^ unsigned(jc)*19349663u ^ unsigned(g+1)*83492791u) & (PCN-1)];
        if(E->g==g && E->ic==ic && E->jc==jc)
        {
            prolong_child(*E,ox,oy,r);
            return;
        }
        E->g = g; E->ic = ic; E->jc = jc;
    }
    prolong_parent(g,ic,jc,*E);
    prolong_child(*E,ox,oy,r);
}

// the parent part of prolong_parts: E.indep 1: the values r of all its children (dry or shallow parent), 0: the
// values and limited slopes of the parent (E.q: e, u, v, w; E.s: their slopes in x and y; Boussinesq E.c0, E.mx, E.my)
void sflow_amr::prolong_parent(int g, int ic, int jc, pcent &E)
{
    double *r = E.r;
    E.indep = 1;
    gh G = grid(g);
    fdm2D *pb = G.b;
    lexer *q = G.q;
    slice &WLp = *sWL[g+1], &UHp = *sUH[g+1], &VHp = *sVH[g+1], &WHp = *sWH[g+1];
    const double wd = p0->A244;

    for(int m=0; m<NPR; ++m)
    r[m] = 0.0;

    // parent state: the stage input, or with G 7 1 (tint >= 0) linear in time between the start
    // of the parent step (told) and its end (the current state); wet where either was wet and the
    // interpolated water level is above the wet-dry depth
    const bool ti = (tint>=0.0);
    sflow_amr_told *O = ti ? &told(g) : nullptr;
    auto tv = [&](int k, slice &N, int a, int bb) { return (1.0-tint)*(*O->f[k])(a,bb) + tint*N(a,bb); };
    auto wlat = [&](int a, int bb) { return ti ? tv(0,pb->WL,a,bb) : WLp(a,bb); };
    auto uhat = [&](int a, int bb) { return ti ? tv(1,pb->UH,a,bb) : UHp(a,bb); };
    auto vhat = [&](int a, int bb) { return ti ? tv(2,pb->VH,a,bb) : VHp(a,bb); };
    auto what = [&](int a, int bb) { return ti ? tv(3,pb->WH,a,bb) : WHp(a,bb); };
    auto wetat = [&](int a, int bb, double wlc)
    {
        const int k = lij(q,a,bb);
        if(!ti || tint==1.0)
        return q->wet[k];
        if(tint==0.0)
        return O->wet[k];
        return ((O->wet[k]==1 || q->wet[k]==1) && wlc>wd+eps) ? 1 : 0;
    };

    const double *SF = sfc_of(g);

    auto get = [&](int a, int bb, double &e, double &u, double &vv, double &ww, int &wt)
    {
        double wlc = wlat(a,bb);
        const double sf = SF[lij(q,a,bb)];
        e = wlc - pb->depth(a,bb) + (std::isnan(sf) ? 0.0 : sf);
        wt = wetat(a,bb,wlc);
        if(q->flagslice4[lij(q,a,bb)]<0)
        wt = -1;
        double wlvl = fabs(wlc)>wd ? wlc : 1.0e20;
        u = wt==1 ? uhat(a,bb)/wlvl : 0.0;
        vv = wt==1 ? vhat(a,bb)/wlvl : 0.0;
        ww = wt==1 ? what(a,bb)/wlvl : 0.0;
    };

    // Boussinesq: u_a and M/H of the coarse cell (the parent state at the start of the stage; G 7 1:
    // linear in time as above)
    auto getb = [&](int a, int bb, double *w)
    {
        if(ti)
        {
            double wlc = wlat(a,bb);
            double wlvl = fabs(wlc)>wd ? wlc : 1.0e20;
            int wt = wetat(a,bb,wlc)==1 && q->flagslice4[lij(q,a,bb)]>0;
            w[0] = wt ? tv(5,pb->UA,a,bb) : 0.0;
            w[1] = wt ? tv(6,pb->VA,a,bb) : 0.0;
            w[2] = wt ? tv(7,pb->MX,a,bb)/wlvl : 0.0;
            w[3] = wt ? tv(8,pb->MY,a,bb)/wlvl : 0.0;
            return;
        }
        double wlc = WLp(a,bb);
        double wlvl = fabs(wlc)>wd ? wlc : 1.0e20;
        int wt = q->wet[lij(q,a,bb)]==1 && q->flagslice4[lij(q,a,bb)]>0;
        w[0] = wt ? pb->UA(a,bb) : 0.0;
        w[1] = wt ? pb->VA(a,bb) : 0.0;
        w[2] = wt ? pb->MX(a,bb)/wlvl : 0.0;
        w[3] = wt ? pb->MY(a,bb)/wlvl : 0.0;
    };

    // Boussinesq: limited slopes of u_a and M/H
    auto partb = [&](double sx, double sy)
    {
        double c0[4],cE[4],cW[4],cN[4],cS[4];
        getb(ic,jc,c0);
        getb(ic+1,jc,cE); getb(ic-1,jc,cW); getb(ic,jc+1,cN); getb(ic,jc-1,cS);
        for(int k=0; k<4; ++k)
        r[5+k] = c0[k] + sx*mmod(cE[k]-c0[k],c0[k]-cW[k]) + sy*mmod(cN[k]-c0[k],c0[k]-cS[k]);
    };
    // the same terms kept for the children
    auto partb_keep = [&]()
    {
        double cE[4],cW[4],cN[4],cS[4];
        getb(ic,jc,E.c0);
        getb(ic+1,jc,cE); getb(ic-1,jc,cW); getb(ic,jc+1,cN); getb(ic,jc-1,cS);
        for(int k=0; k<4; ++k)
        {
            E.mx[k] = mmod(cE[k]-E.c0[k],E.c0[k]-cW[k]);
            E.my[k] = mmod(cN[k]-E.c0[k],E.c0[k]-cS[k]);
        }
    };

    double e0,u0,v0,w0v; int w0;
    get(ic,jc,e0,u0,v0,w0v,w0);

    // shoreline: the water surface at the parent, from its own (restricted) surface or, dry, from its
    // wet neighbours (the lowest), NaN if there is none
    auto surface = [&]() -> double
    {
        if(w0==-1)
        return NAN;
        if(w0==1 || !std::isnan(SF[lij(q,ic,jc)]))
        return e0;
        double sm = NAN;
        for(int a=-1; a<=1; ++a)
        for(int d=-sy; d<=sy; ++d)
        if(a!=0 || d!=0)
        {
            double en,un,vn,wn; int wtn;
            get(ic+a,jc+d,en,un,vn,wn,wtn);
            if(wtn==1 || (wtn==0 && !std::isnan(SF[lij(q,ic+a,jc+d)])))
            sm = std::isnan(sm) ? en : MIN(sm,en);
        }
        return sm;
    };

    if(w0!=1)
    {
        if(!dryfill)
        return;
        // only where the surface lies below the parent's (mean) bed plus the wet-dry depth: the coarser grid
        // holds it dry because its bed reaches (about) to the water, not because a wet front has yet to reach it
        const double sm = surface();
        if(!std::isnan(sm) && sm + pb->depth(ic,jc) <= wd+eps)
        {
            r[0] = 3.0;
            r[1] = sm;
        }
        return;
    }

    double hc = wlat(ic,jc);

    // G 7 1: the water it has for the steps of the patches (sub_budget)
    double hw = hc;
    if(ti && g+1<(int)sbud.size() && !sbud[g+1].empty() && !std::isnan(sbud[g+1][lij(q,ic,jc)]))
    hw = sbud[g+1][lij(q,ic,jc)];

    if(hc<3.0*wd)
    {
        r[0] = 1.0;
        r[10] = hw;
        r[1] = hc; r[2] = uhat(ic,jc); r[3] = vhat(ic,jc); r[4] = what(ic,jc);
        if(dryfill)
        {
            r[0] = 4.0;
            r[1] = surface();
            r[9] = hc;
        }
        if(bous==1)
        partb(0.0,0.0);
        return;
    }

    double eE,uE,vE,wEv,eW,uW,vW,wWv,eN,uN,vN,wNv,eS,uS,vS,wSv;
    int wE,wW,wN,wS;
    get(ic+1,jc,eE,uE,vE,wEv,wE);
    get(ic-1,jc,eW,uW,vW,wWv,wW);
    get(ic,jc+1,eN,uN,vN,wNv,wN);
    get(ic,jc-1,eS,uS,vS,wSv,wS);

    double sxe=0.0,sye=0.0,sxu=0.0,syu=0.0,sxv=0.0,syv=0.0,sxw=0.0,syw=0.0;
    // (2D grid: the slopes in x only, the cells beyond the strip are no neighbours)
    const bool nbs = (sy==0) ? (wE==1 && wW==1) : (wE==1 && wW==1 && wN==1 && wS==1);
    if(sy==0 && nbs)
    {
        sxe = mmod(eE-e0,e0-eW);
        sxu = mmod(uE-u0,u0-uW);
        sxv = mmod(vE-v0,v0-vW);
        sxw = mmod(wEv-w0v,w0v-wWv);
    }
    else
    if(nbs)
    {
        sxe = mmod(eE-e0,e0-eW); sye = mmod(eN-e0,e0-eS);
        sxu = mmod(uE-u0,u0-uW); syu = mmod(uN-u0,u0-uS);
        sxv = mmod(vE-v0,v0-vW); syv = mmod(vN-v0,v0-vS);
        sxw = mmod(wEv-w0v,w0v-wWv); syw = mmod(wNv-w0v,w0v-wSv);
    }

    E.indep = 0;
    E.hc = hw;
    E.q[0] = e0; E.q[1] = u0; E.q[2] = v0; E.q[3] = w0v;
    E.s[0] = sxe; E.s[1] = sye; E.s[2] = sxu; E.s[3] = syu; E.s[4] = sxv; E.s[5] = syv; E.s[6] = sxw; E.s[7] = syw;
    E.full = nbs;

    if(bous==1)
    partb_keep();
}

// the child (ox, oy) of a parent
void sflow_amr::prolong_child(const pcent &E, int ox, int oy, double *r)
{
    if(E.indep==1)
    {
        for(int m=0; m<NPR; ++m)
        r[m] = E.r[m];
        return;
    }

    for(int m=0; m<NPR; ++m)
    r[m] = 0.0;

    const double fx = 0.25*ox, fy = 0.25*oy;
    r[0] = 2.0;
    r[10] = E.hc;
    r[1] = E.q[0] + E.s[0]*fx + E.s[1]*fy;
    r[2] = E.q[1] + E.s[2]*fx + E.s[3]*fy;
    r[3] = E.q[2] + E.s[4]*fx + E.s[5]*fy;
    r[4] = E.q[3] + E.s[6]*fx + E.s[7]*fy;

    if(bous==1)
    {
        const double bx = E.full ? fx : 0.0, by = E.full ? fy : 0.0;
        for(int k=0; k<4; ++k)
        r[5+k] = E.c0[k] + bx*E.mx[k] + by*E.my[k];
    }
}


void sflow_amr::prolong_finish(const double *r, double depthf, double *v)
{
    const double wd = p0->A244;

    // shoreline: the water surface of the parent (ghost cells, sflow_amr::hll_hook), NaN for a dry one
    v[ISF] = (r[0]==2.0 || r[0]==4.0) ? r[1] : NAN;
    v[IPW] = (r[0]==0.0 || r[0]==3.0) ? NAN : r[10];

    auto dry = [&]()
    {
        v[0]=film; v[1]=v[2]=0.0; v[3]=film-depthf; v[4]=v[5]=0.0; v[6]=0.0; v[7]=0.0; v[8]=v[9]=0.0;
        if(bous==1)
        v[10]=v[11]=v[12]=v[13]=0.0;
    };

    auto fin = [&](double wl, double uh, double vh, double wh)
    {
        double wlvl = fabs(wl)>wd ? wl : 1.0e20;
        v[0]=wl; v[1]=uh; v[2]=vh;
        v[3]=wl-depthf;
        v[4]=uh/wlvl;
        v[5]=vh/wlvl*p0->y_dir;
        v[6]=1.0; v[7]=1.0;
        v[8]=wh; v[9]=wh/wlvl;
    };

    // Boussinesq: u_a and M, U = M/H
    auto finb = [&](double hf)
    {
        for(int k=0; k<4; ++k)
        {
            if(k<2) v[10+k] = r[5+k];
            else    v[10+k] = hf*r[5+k];
        }
        v[4] = v[12]/(fabs(hf)>wd ? hf : 1.0e20);
        v[5] = v[13]/(fabs(hf)>wd ? hf : 1.0e20)*p0->y_dir;
    };

    if(r[0]==0.0)
    {
        dry();
        return;
    }

    if(r[0]==1.0)
    {
        fin(r[1],r[2],r[3],r[4]);
        if(bous==1)
        finb(r[1]);
        return;
    }

    // shoreline (dryfill): wet below the surface, at rest (dry parent) or with the parent's flux per
    // width, at most its velocity (shallow parent)
    if(r[0]==3.0 || r[0]==4.0)
    {
        const double hs = r[1] + depthf;
        if(hs<=wd+eps)
        {
            dry();
            return;
        }
        const double f = (r[0]==4.0) ? MIN(1.0,hs/r[9]) : 0.0;
        fin(hs, f*r[2], f*r[3], f*r[4]);
        if(bous==1)
        {
            if(r[0]==3.0)
            v[10]=v[11]=v[12]=v[13]=0.0;
            else
            finb(hs);
        }
        return;
    }

    double hf = r[1] + depthf;

    if(hf<=wd+eps)
    {
        dry();
        return;
    }

    fin(hf, hf*r[2], hf*r[3], hf*r[4]);

    if(bous==1)
    finb(hf);
}

void sflow_amr::eval_fill(const reefamr_fill &f, double *v)
{
    if(f.kind==1)
    {
        prolong(f.g,f.si,f.sj,f.ox,f.oy,f.aux,v);
        v[ISC] = NAN;
        return;
    }

    if(f.kind==0)
    {
        // the arrays of the source grid, kept from one filled cell to the next (fill_level starts with none)
        fptr &S = fsrc;
        if(S.g!=f.g)
        {
            gh G = grid(f.g);
            S.g = f.g;
            S.imin = G.q->imin; S.jmin = G.q->jmin; S.jmax = G.q->jmax;
            S.WL = sWL[f.g+1]->V; S.UH = sUH[f.g+1]->V; S.VH = sVH[f.g+1]->V; S.WH = sWH[f.g+1]->V;
            S.eta = G.b->eta.V; S.U = G.b->U.V; S.V = G.b->V.V; S.W = G.b->W.V;
            S.UA = G.b->UA.V; S.VA = G.b->VA.V; S.MX = G.b->MX.V; S.MY = G.b->MY.V;
            S.wet = G.q->wet; S.deep = G.q->deep;
            S.sfc = sfc_of(f.g);
        }
        const int q = (f.si-S.imin)*S.jmax + (f.sj-S.jmin);
        v[0] = S.WL[q];
        v[1] = S.UH[q];
        v[2] = S.VH[q];
        v[3] = S.eta[q];
        v[4] = S.U[q];
        v[5] = S.V[q];
        v[6] = S.wet[q];
        v[7] = S.deep[q];
        v[8] = S.WH[q];
        v[9] = S.W[q];
        if(bous==1)
        {
        v[10] = S.UA[q];
        v[11] = S.VA[q];
        v[12] = S.MX[q];
        v[13] = S.MY[q];
        }
        v[ISF] = NAN;
        v[IPW] = NAN;
        // shoreline: the offset of a covered cell (restriction), so that the prolongation from this grid
        // sees the same surface around its box as the grid that holds the cell
        v[ISC] = S.sfc[q];
        return;
    }

    const double wd = p0->A244;
    v[0]=wd; v[1]=v[2]=0.0; v[3]=wd-f.aux; v[4]=v[5]=0.0; v[6]=v[7]=0.0; v[8]=v[9]=0.0;
    if(bous==1)
    v[10]=v[11]=v[12]=v[13]=0.0;
    v[IPW] = NAN;
    v[ISF] = NAN;
    v[ISC] = NAN;
}

// values of a filled cell into patch c (grid id n)
void sflow_amr::store_fill(sflow_amr_patch *c, int n, int ii, int jj, const double *w)
{
    // the arrays of the patch, kept from one filled cell to the next (fill_level starts with none)
    fptr &D = fdst;
    if(D.g!=n)
    {
        lexer *pp = c->pp;
        fdm2D *b = c->b;
        D.g = n;
        D.imin = pp->imin; D.jmin = pp->jmin; D.jmax = pp->jmax;
        D.WL = sWL[n+1]->V; D.UH = sUH[n+1]->V; D.VH = sVH[n+1]->V; D.WH = sWH[n+1]->V;
        D.eta = b->eta.V; D.U = b->U.V; D.V = b->V.V; D.W = b->W.V; D.hp = b->hp.V;
        D.UA = b->UA.V; D.VA = b->VA.V; D.MX = b->MX.V; D.MY = b->MY.V;
        D.wet = pp->wet; D.deep = pp->deep;
        D.gsf = c->gsf.data(); D.sfcw = c->sfc.data(); D.pwl = c->pwl.data();
    }
    const int q = (ii-D.imin)*D.jmax + (jj-D.jmin);
    D.WL[q] = w[0];
    D.UH[q] = w[1];
    D.VH[q] = w[2];
    D.eta[q] = w[3];
    D.U[q] = w[4];
    D.V[q] = w[5];
    D.hp[q] = w[0];
    D.wet[q] = (int)w[6];
    D.deep[q] = (int)w[7];
    D.WH[q] = w[8];
    D.W[q] = w[9];
    if(bous==1)
    {
    D.UA[q] = w[10];
    D.VA[q] = w[11];
    D.MX[q] = w[12];
    D.MY[q] = w[13];
    }
    D.gsf[q] = w[ISF];
    D.sfcw[q] = w[ISC];
    D.pwl[q] = w[IPW];
}

// the fill entries of a patch sorted: the copies (kind 0) as runs along a row of the arrays, the others by index
void sflow_amr::fill_plan(sflow_amr_patch &c)
{
    c.fgen = plan_gen;
    c.fcopy.clear();
    c.fother.clear();
    c.b->pwlq.clear();

    lexer *pp = c.pp;
    for(size_t e=0; e<c.fill.size(); ++e)
    {
        const reefamr_fill &f = c.fill[e];
        if(f.kind!=0)
        {
            c.fother.push_back((int)e);
            if(f.kind!=3 && f.di>=0 && f.di<pp->knox && f.dj>=0 && f.dj<pp->knoy)
            c.b->pwlq.push_back(lij(pp,f.di,f.dj));
            continue;
        }
        gh G = grid(f.g);
        const int sq = lij(G.q,f.si,f.sj), dq = lij(pp,f.di,f.dj);
        if(!c.fcopy.empty())
        {
            sflow_amr_patch::frun &r = c.fcopy.back();
            if(r.g==f.g && sq==r.sq+r.n && dq==r.dq+r.n)
            {
                ++r.n;
                continue;
            }
        }
        c.fcopy.push_back(sflow_amr_patch::frun{f.g,sq,dq,1});
    }
}

// the copies of a patch (the values eval_fill and store_fill pass for kind 0)
void sflow_amr::fill_bulk(sflow_amr_patch &c, int n)
{
    if(c.fcopy.empty())
    return;

    lexer *pp = c.pp;
    fdm2D *b = c.b;
    double *const dWL = sWL[n+1]->V, *const dUH = sUH[n+1]->V, *const dVH = sVH[n+1]->V, *const dWH = sWH[n+1]->V;
    double *const gsf = c.gsf.data(), *const dsf = c.sfc.data();

    for(const sflow_amr_patch::frun &r : c.fcopy)
    {
        gh G = grid(r.g);
        fdm2D *sb = G.b;
        const int m = r.n;
        auto cp = [&](double *d, const double *s) { d += r.dq; s += r.sq; for(int k=0; k<m; ++k) d[k] = s[k]; };
        auto ci = [&](int *d, const int *s) { d += r.dq; s += r.sq; for(int k=0; k<m; ++k) d[k] = s[k]; };

        const double *const sw = sWL[r.g+1]->V;
        cp(dWL,sw);
        cp(dUH,sUH[r.g+1]->V);
        cp(dVH,sVH[r.g+1]->V);
        cp(b->eta.V,sb->eta.V);
        cp(b->U.V,sb->U.V);
        cp(b->V.V,sb->V.V);
        cp(b->hp.V,sw);
        ci(pp->wet,G.q->wet);
        ci(pp->deep,G.q->deep);
        cp(dWH,sWH[r.g+1]->V);
        cp(b->W.V,sb->W.V);
        if(bous==1)
        {
        cp(b->UA.V,sb->UA.V);
        cp(b->VA.V,sb->VA.V);
        cp(b->MX.V,sb->MX.V);
        cp(b->MY.V,sb->MY.V);
        }
        for(int k=0; k<m; ++k)
        gsf[r.dq+k] = NAN;
        cp(dsf,sfc_of(r.g));
    }
}

// cells of the level-l patches outside their interior, then the wall conditions
void sflow_amr::fill_level(ghostcell *pgc, int l, int s)
{
    double t0 = MPI_Wtime();
    // the parent parts of the prolongation are kept during the fill of the level (prolong_parts): the grids they are
    // read from, the coarser level and the state at the start of its step, do not change in it
    for(auto &e : pcache)
    e.g = -2;
    pc_on = true;
    fsrc.g = fdst.g = -99;
    // the copies from the grids of the level array by array (fill_bulk), the other cells one by one
    for(int n : lev[l])
    if(SP(n)->fgen!=plan_gen)
    fill_plan(*SP(n));

    fill_run_sub(l,NV,7100+l,
             [&](const reefamr_fill &f, double *v) { eval_fill(f,v); },
             [&](reefamr_patch *c, int n, const reefamr_fill &f, const double *w) { store_fill(SP(c),n,f.di,f.dj,w); },
             [&](reefamr_patch *c) { return &SP(c)->fother; });
    pc_on = false;

    for(int n : lev[l])
    if(!skipped(n))
    fill_bulk(*SP(n),n);
    tp[1] += MPI_Wtime()-t0;

    comms_off guard(pgc);

    t0 = MPI_Wtime();
    for(int n : lev[l])
    apply_bc(pgc,*SP(n),s);
    tp[2] += MPI_Wtime()-t0;
}

// wall ghost cells of a patch from its (filled) fluid cells, as at the end of a level-0 stage
void sflow_amr::apply_bc(ghostcell *pgc, sflow_amr_patch &c, int s)
{
    lexer *pp = c.pp;
    fdm2D *b = c.b;
    slice *WLi,*UHi,*VHi,*WLo,*UHo,*VHo;
    c.pmom->stage_io(s,b,WLi,UHi,VHi,WLo,UHo,VHo);

    slice *WHi,*WHo;
    c.pmom->stage_io_w(s,b,WHi,WHo);

    int gcval_eta = 50+p0->F50;

    pgc->gcsl_start4(pp,b->eta,gcval_eta);
    pgc->gcsl_start4Vint(pp,pp->wet,50);
    pgc->gcsl_start4Vint(pp,pp->deep,50);
    c.pmom->ghostcells(pp,b,pgc,*UHi,*VHi,*WHi,*WLi);
}

// every patch into the covered cells of its parents (conservative averages of the 2x2 children),
// finest level first; the parent cells may lie on another rank (block plans)
void sflow_amr::restrict_levels(lexer *p, int s)
{
    for(int l=maxlev; l>=1; --l)
    restrict_level(p,l,s);
}

void sflow_amr::restrict_level(lexer *p, int l, int s)
{
    const int nv = (bous==1) ? 8 : 4;

    // shoreline: the surface of the wet children (v[nv]); the parents of other cells hold none
    sfc_reset(l-1);

    reefamr_patch *rq = nullptr;
    slice *rWLo = nullptr, *rUHo = nullptr, *rVHo = nullptr, *rWHo = nullptr;
    int pg = -99;
    gh pG;
    slice *pWLo = nullptr, *pUHo = nullptr, *pVHo = nullptr, *pWHo = nullptr;

    block_up(l,nv+2,7020+l,
             [&](reefamr_patch *q, int id, int k, double *v)
             {
                 sflow_amr_patch &c = *SP(q);
                 fdm2D *b = c.b;
                 // the output arrays of the stage, asked once per patch
                 if(q!=rq)
                 {
                 slice *WLi,*UHi,*VHi,*WHi;
                 c.pmom->stage_io(s,b,WLi,UHi,VHi,rWLo,rUHo,rVHo);
                 c.pmom->stage_io_w(s,b,WHi,rWHo);
                 rq = q;
                 }
                 slice *const WLo = rWLo, *const UHo = rUHo, *const VHo = rVHo, *const WHo = rWHo;

                 const int nby = c.ny>>sy;
                 const int i0 = EXT+2*(k/nby), j0 = EY+ychild(k%nby);

                 // shoreline: the water surface of the wet children (area weighted on a curvilinear grid)
                 // where some children are dry (or have dry children themselves), NaN otherwise.  The
                 // parent's own surface (mean water level + mean bed) lies above it: the bed of the dry
                 // children reaches above the water
                 {
                 lexer *pp = c.pp;
                 double se=0.0, sa=0.0;
                 int nf=0, nw=0, np=0;
                 for(int a=0;a<2;++a)
                 for(int d=0;d<=sy;++d)
                 if(pp->flagslice4[lij(pp,i0+a,j0+d)]>0)
                 {
                 ++nf;
                 // a child covered by a finer patch at a shoreline: the surface of its own wet children
                 const double dc = c.sfc[lij(pp,i0+a,j0+d)];
                 if(!std::isnan(dc))
                 ++np;
                 if((*WLo)(i0+a,j0+d)>p->A244+eps)
                 {
                 ++nw;
                 const double A = (pp->geo_curv==1) ? pp->AREA2D[lij(pp,i0+a,j0+d)] : 1.0;
                 se += A*((*WLo)(i0+a,j0+d) - b->depth(i0+a,j0+d) + (std::isnan(dc) ? 0.0 : dc));
                 sa += A;
                 }
                 }
                 v[nv] = (sa>0.0 && (nw<nf || np>0)) ? se/sa : NAN;

                 // the wet children (the wet flag of the parent)
                 int nwf = 0;
                 for(int a=0;a<2;++a)
                 for(int d=0;d<=sy;++d)
                 if(pp->flagslice4[lij(pp,i0+a,j0+d)]>0 && pp->wet[lij(pp,i0+a,j0+d)]==1)
                 ++nwf;
                 v[nv+1] = nwf;
                 }

                 // curvilinear grid: area weighted (the children of a cell differ in area)
                 if(c.pp->geo_curv==1)
                 {
                 lexer *pp = c.pp;
                 double w[4], ws=0.0;
                 for(int a=0;a<2;++a)
                 for(int d=0;d<=sy;++d)
                 {
                 w[2*a+d] = pp->AREA2D[lij(pp,i0+a,j0+d)];
                 ws += w[2*a+d];
                 }
                 auto avg = [&](slice &f) { return (w[0]*f(i0,j0)+w[1]*f(i0,j0+1)+w[2]*f(i0+1,j0)+w[3]*f(i0+1,j0+1))/ws; };
                 v[0] = avg(*WLo);
                 v[1] = avg(*UHo);
                 v[2] = avg(*VHo);
                 v[3] = avg(*WHo);
                 if(bous==1)
                 {
                 v[4] = avg(b->UA);
                 v[5] = avg(b->VA);
                 v[6] = avg(b->MX);
                 v[7] = avg(b->MY);
                 }
                 return;
                 }

                 // G 60 2: a block at the edge of a solid (flagl): the mean of its fluid cells, as the parent stands for
                 // the water of the block (its solid cells hold none)
                 {
                 lexer *pp = c.pp;
                 int nfl = 0;
                 for(int a=0;a<2;++a)
                 for(int d=0;d<=sy;++d)
                 if(pp->flagslice4[lij(pp,i0+a,j0+d)]>0)
                 ++nfl;
                 if(nfl>0 && nfl<(2<<sy))
                 {
                 auto fmean = [&](slice &f) { double s=0.0; for(int a=0;a<2;++a) for(int d=0;d<=sy;++d) if(pp->flagslice4[lij(pp,i0+a,j0+d)]>0) s += f(i0+a,j0+d); return s/double(nfl); };
                 v[0] = fmean(*WLo);
                 v[1] = fmean(*UHo);
                 v[2] = fmean(*VHo);
                 v[3] = fmean(*WHo);
                 if(bous==1)
                 {
                 v[4] = fmean(b->UA);
                 v[5] = fmean(b->VA);
                 v[6] = fmean(b->MX);
                 v[7] = fmean(b->MY);
                 }
                 return;
                 }
                 }

                 v[0] = (sy==0) ? 0.5*((*WLo)(i0,j0)+(*WLo)(i0+1,j0)) : 0.25*((*WLo)(i0,j0)+(*WLo)(i0+1,j0)+(*WLo)(i0,j0+1)+(*WLo)(i0+1,j0+1));
                 v[1] = (sy==0) ? 0.5*((*UHo)(i0,j0)+(*UHo)(i0+1,j0)) : 0.25*((*UHo)(i0,j0)+(*UHo)(i0+1,j0)+(*UHo)(i0,j0+1)+(*UHo)(i0+1,j0+1));
                 v[2] = (sy==0) ? 0.5*((*VHo)(i0,j0)+(*VHo)(i0+1,j0)) : 0.25*((*VHo)(i0,j0)+(*VHo)(i0+1,j0)+(*VHo)(i0,j0+1)+(*VHo)(i0+1,j0+1));
                 v[3] = (sy==0) ? 0.5*((*WHo)(i0,j0)+(*WHo)(i0+1,j0)) : 0.25*((*WHo)(i0,j0)+(*WHo)(i0+1,j0)+(*WHo)(i0,j0+1)+(*WHo)(i0+1,j0+1));

                 // Boussinesq: u_a and M
                 if(bous==1)
                 {
                 auto avg = [&](slice &f) { return (sy==0) ? 0.5*(f(i0,j0)+f(i0+1,j0)) : 0.25*(f(i0,j0)+f(i0+1,j0)+f(i0,j0+1)+f(i0+1,j0+1)); };
                 v[4] = avg(b->UA);
                 v[5] = avg(b->VA);
                 v[6] = avg(b->MX);
                 v[7] = avg(b->MY);
                 }
             },
             [&](const reefamr_block &B, int key, const double *v)
             {
                 // the parent grid and its output arrays, asked once per grid
                 if(B.g!=pg)
                 {
                 pG = grid(B.g);
                 slice *pWLi,*pUHi,*pVHi,*pWHi;
                 pG.m->stage_io(s,pG.b,pWLi,pUHi,pVHi,pWLo,pUHo,pVHo);
                 pG.m->stage_io_w(s,pG.b,pWHi,pWHo);
                 pg = B.g;
                 }
                 const gh &G = pG;

                 const int ic = B.ic, jc = B.jc;
                 const double wl = v[0], uh = v[1], vh = v[2], wh = v[3];

                 (*pWLo)(ic,jc)=wl; (*pUHo)(ic,jc)=uh; (*pVHo)(ic,jc)=vh; (*pWHo)(ic,jc)=wh;

                 // wet: above the film and with a wet child.  Children that are all dry, holding the film a
                 // receding shoreline leaves behind (above A 244: sflow_eta::wetdry dries without taking the
                 // water), leave the parent dry with their mean water level, as a uniform grid holds that film.
                 // As a wet cell it drained in the next stages, and the resets to A 244 put water back: the
                 // patches following a shoreline (G 22) gained mass at every coarsening of the trailing side
                 // (Thacker bowl: 0.83 % in 11 s against 0.35 % on the uniform finest grid) and left the film
                 // in isolated spots
                 int w = (wl>p->A244+eps && v[nv+1]>0.5) ? 1 : 0;
                 G.q->wet[lij(G.q,ic,jc)] = w;

                 double wlvl = fabs(wl)>p->A244 ? wl : 1.0e20;
                 G.b->eta(ic,jc) = wl - G.b->depth(ic,jc);

                 // shoreline: the surface the uncovered neighbours see (reconstruction, pre-balanced source) is
                 // the surface of the wet children, not the mean water level plus the mean bed; kept as the
                 // offset from the latter (sfc), which the water level carries along (G 7 1: the coarse steps)
                 const double ds = std::isnan(v[nv]) ? NAN : v[nv] - G.b->eta(ic,jc);
                 if(w==1 && !std::isnan(ds))
                 G.b->eta(ic,jc) = v[nv];
                 G.b->U(ic,jc) = w==1 ? uh/wlvl : 0.0;
                 G.b->V(ic,jc) = w==1 ? vh/wlvl : 0.0;
                 G.b->W(ic,jc) = w==1 ? wh/wlvl : 0.0;
                 G.b->hp(ic,jc) = wl;

                 sfc_of(B.g)[lij(G.q,ic,jc)] = ds;

                 // Boussinesq: u_a and M with V, U = M/H
                 if(bous==1)
                 {
                 G.b->UA(ic,jc) = v[4];
                 G.b->VA(ic,jc) = v[5];
                 G.b->MX(ic,jc) = v[6];
                 G.b->MY(ic,jc) = v[7];
                 G.b->U(ic,jc) = w==1 ? G.b->MX(ic,jc)/wlvl : 0.0;
                 G.b->V(ic,jc) = w==1 ? G.b->MY(ic,jc)/wlvl : 0.0;
                 }
             });
}

// level-0 halo after the restriction: the neighbour ranks see the restricted values
void sflow_amr::exchange_level0(lexer *p, fdm2D *b, ghostcell *pgc, int s, bool inputs)
{
    if(p->mpi_size<=1)
    return;

    slice *WLi,*UHi,*VHi,*WLo,*UHo,*VHo;
    pmom0->stage_io(s,b,WLi,UHi,VHi,WLo,UHo,VHo);

    slice *WHi,*WHo;
    pmom0->stage_io_w(s,b,WHi,WHo);

    // (multi-block: the stage input after the ring of level 0 was filled)
    if(inputs)
    {
        WLo=WLi; UHo=UHi; VHo=VHi; WHo=WHi;
    }

    slice *f[13] = {WLo,UHo,VHo,WHo,&b->eta,&b->U,&b->V,&b->W,&b->hp,&b->UA,&b->VA,&b->MX,&b->MY};
    for(int k=0; k<(bous==1?13:9); ++k)
    {
        pgc->gcslparax(p,*f[k],4);
        pgc->gcslparacox(p,*f[k],10);
    }

    pgc->gcslparaxV_int(p,p->wet,4);
    pgc->gcslparacoxV_int(p,p->wet,50);

    // shoreline: the restricted surface of the covered cells in the halo (prolongation next to the partition edge)
    pgc->gcslparax(p,*sfs0,4);
}

// fine face values of the level-l patches on the partition edges, to the rank of the coarse cell
void sflow_amr::exchange_fluxes(int l)
{
    face_run(l,5,7200+l,
             [&](reefamr_patch *q, int side, int r, double *sb)
             {
                 sflow_amr_patch *c = SP(q);
                 for(int ip=0; ip<5; ++ip)
                 sb[ip] = 0.5*(c->rec[ip][side][r]+c->rec[ip][side][r+fr1(side)]);
             },
             [&](reefamr_match &m, const double *v)
             {
                 for(int ip=0; ip<5; ++ip)
                 m.val[ip] = v[ip];
             });

    // the same faces for the grids of other ranks that compute them around their box (q.ring)
    face_run_ring(l,5,7330+l,
             [&](reefamr_patch *q, int side, int r, double *sb)
             {
                 sflow_amr_patch *c = SP(q);
                 for(int ip=0; ip<5; ++ip)
                 sb[ip] = 0.5*(c->rec[ip][side][r]+c->rec[ip][side][r+fr1(side)]);
             },
             [&](reefamr_match &m, const double *v)
             {
                 for(int ip=0; ip<5; ++ip)
                 m.val[ip] = v[ip];
             });
}

// --------------------------------------------------------------------- stages
void sflow_amr::step_begin(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // A 750: the wave force of the patches after a wave step or a regrid (sflow_amr_wave.cpp)
    wave_sync(pgc);

    // G 7 1: level 0 steps alone, the patches follow in step_end
    if(sub==1)
    {
        // B 95 -1: the step of the finest level in this level-0 step as the reference step of the relaxation
        // (without patches 2^G1 steps, as iowave::relax_stage_factor)
        if(b95_fine)
        p->B95 = p->dt/double((maxlev>=1 && patches_total>0) ? sub_nfine() : (1<<p->G1));

        if(maxlev>=1 && patches_total>0)
        {
            // shoreline: the covered cells of level 0 start the step with the restricted surface (depth_update
            // at the end of the last step set it from the mean water level and the mean bed)
            sfc_stage(0);
            sub_begin(p,b,pgc);
        }
        return;
    }

    // shoreline: the covered cells start the step with the restricted surface, as with G 7 1 above (depth_update at the end of
    // the last step set it from the mean water level and the mean bed)
    if(patches_total>0)
    for(int l=0; l<maxlev; ++l)
    sfc_stage(l);

    comms_off guard(pgc);

    for(auto q : P)
    {
        sflow_amr_patch *c = SP(q);
        c->pp->dt = p->dt;
        c->pp->dt_old = p->dt_old;
        c->pp->simtime = p->simtime;
        c->pp->count = p->count;
        c->pp->amr_follow(*p);
        c->pmom->inflow(c->pp,c->b,pgc,pflow_of(c));
    }

    // body on the patches: X 10 3 updates the ship pressure once per step (as level 0),
    // X 10 2 moves the body in every stage
    ship_patches(shipmode==3);

    // the ship at the start of the step, for the loads after a regrid (ship_loads)
    if(shipmode==3 && regrid_int>0 && patches_total>0)
    {
    ship_save(sh_old);
    sh_count = p->count;
    sub_t0 = p->simtime;
    sub_dt0 = p->dt;
    }
}

void sflow_amr::stage_begin(lexer *p, fdm2D *b, ghostcell *pgc, int s)
{
    // X 402 3: with patches the cross flow below the hull after the stage of all grids (stage_end)
    if(shipmode==3)
    ship6->cross_amr = maxlev>=1 && patches_total>0;

    stage_begin_run(p,b,pgc,s);

    // profile: level 0 runs its stage until stage_end
    if(active())
    profile_count();
    t_l0 = MPI_Wtime();
}

void sflow_amr::stage_begin_run(lexer *p, fdm2D *b, ghostcell *pgc, int s)
{
    // multi-block: the blocks and the ring of level 0 filled from the stage input, the patches
    // (finest first) and the blocks run their stages, level 0 follows
    if(nblk>0)
    {
        double t0 = MPI_Wtime();
        cache_stage(s);
        fill_level0(pgc,s);
        if(patches_total>0)
        for(int l=1; l<=maxlev; ++l)
        fill_level(pgc,l,s);

        // X 10 2: the body moves in every stage (on the blocks and the patches)
        if(shipmode==2 && s>0)
        ship_patches(false);
        tm[0] += MPI_Wtime()-t0;

        if(patches_total>0)
        for(int l=maxlev; l>=1; --l)
        {
            t0 = MPI_Wtime();
            {
            comms_off guard(pgc);
            for(int n : lev[l])
            SP(n)->pmom->rk_stage(SP(n)->pp,SP(n)->b,pgc,s);
            }
            tm[1] += MPI_Wtime()-t0;

            t0 = MPI_Wtime();
            exchange_fluxes(l);
            tm[2] += MPI_Wtime()-t0;
        }

        t0 = MPI_Wtime();
        {
        comms_off guard(pgc);
        for(int n : lev[0])
        SP(n)->pmom->rk_stage(SP(n)->pp,SP(n)->b,pgc,s);
        }
        tm[1] += MPI_Wtime()-t0;
        return;
    }

    if(maxlev<1 || patches_total==0)
    return;

    // ship waves with X 402 2: the position of the rigid hull at the stage input, for the patches
    if(shipmode==3)
    ship6->sflow_hull_rigid(p,b,pgc);

    // G 7 1: level 0 alone, its coarse face fluxes go into the flux registers (hll_hook)
    if(sub==1)
    {
        hstage = s;
        return;
    }

    double t0 = MPI_Wtime();
    cache_stage(s);
    tp[3] += MPI_Wtime()-t0;

    for(int l=1; l<=maxlev; ++l)
    fill_level(pgc,l,s);

    if(shipmode==2 && s>0)
    ship_patches(false);
    tm[0] += MPI_Wtime()-t0;

    // finest first: the coarser grids take the recorded fine fluxes
    for(int l=maxlev; l>=1; --l)
    {
        t0 = MPI_Wtime();
        {
        comms_off guard(pgc);
        for(int n : lev[l])
        SP(n)->pmom->rk_stage(SP(n)->pp,SP(n)->b,pgc,s);
        }
        tm[1] += MPI_Wtime()-t0;
        if(l<NPL)
        tlv[l] += MPI_Wtime()-t0;

        t0 = MPI_Wtime();
        exchange_fluxes(l);
        tm[2] += MPI_Wtime()-t0;
    }
}

void sflow_amr::stage_end(lexer *p, fdm2D *b, ghostcell *pgc, int s)
{
    if(active())
    tp[0] += MPI_Wtime()-t_l0;

    // G 7 1: level 0 alone, its covered cells at a shoreline keep the restricted surface
    if(maxlev>=1 && patches_total>0 && sub==1)
    {
        sfc_stage(0);
        return;
    }

    if(maxlev<1 || patches_total==0 || sub==1)
    return;

    double t0 = MPI_Wtime();
    restrict_levels(p,s);

    if(shipmode==3 && ship6->cross())
    ship_cross(p,pgc,s);

    exchange_level0(p,b,pgc,s);
    tm[3] += MPI_Wtime()-t0;
}

void sflow_amr::step_end(lexer *p, fdm2D *b, ghostcell *pgc)
{
    if(!active())
    return;

    // G 7 1: the patches take their steps now (two per step of the parent), refluxing, restriction
    if(sub==1)
    {
        if(patches_total>0)
        sub_end(p,b,pgc);
    }
    else
    // end of the step as for level 0 in sflow_f::mainloop: breaking flags cleared (A 248 0),
    // water depth and wet-dry state updated
    {
    // the cells around the patches from their sources first: the wet-dry update of a cell next to
    // the box reads its neighbours there, which otherwise held the patch's own last stage, so that
    // the result depended on where the boxes lie (another partition, another layout of the patches)
    if(patches_total>0)
    {
        double t0 = MPI_Wtime();
        cache_stage(0);
        for(int l=1; l<=maxlev; ++l)
        fill_level(pgc,l,0);
        tm[0] += MPI_Wtime()-t0;
        tp[4] += MPI_Wtime()-t0;
    }

    comms_off guard(pgc);
    const double te0 = MPI_Wtime();
    for(auto q : P)
    {
        sflow_amr_patch *c = SP(q);
        lexer *pp = c->pp;
        c->pmom->rk_finish(pp,c->b,pgc);

        if(p->A248==0)
        for(int ii=pp->imin; ii<pp->imin+pp->imax; ++ii)
        for(int jj=pp->jmin; jj<pp->jmin+pp->jmax; ++jj)
        c->b->breaking(ii,jj)=0;

        c->pfsf->depth_update(pp,c->b,pgc,c->b->WL);
    }
    tp[5] += MPI_Wtime()-te0;
    }


    // G 7 1: G 2 counts steps of the finest level, as without subcycling.  A level-0 step is sub_nfine() of them
    // (2^G1 with two steps on every level: then every MAX(G2 >> G1, 1) level-0 steps, as before)
    bool due;
    if(sub==1)
    {
        const long need = long(MAX(regrid_int>>maxlev,1))<<maxlev;
        sub_acc += sub_nfine();
        due = (regrid_int>0 && sub_acc>=need);
        if(due)
        sub_acc = 0;
    }
    else
    due = (regrid_int>0 && p->count%regrid_int==0);

    // (replace_due: G 41 0 with a static refinement, the placement once more with the measured model)
    if(maxlev>=1 && (due || replace_due(p)))
    {
    double t0 = MPI_Wtime();
    regrid(p,pgc,false);
    tm[4] += MPI_Wtime()-t0;
    }

    // multi-block: the ring of level 0 again from the blocks, for the time step, the output and the
    // non-staged fields of the next step (the outer ring cells drift from the wall of the native box
    // during the step; the CFL number of level 0 runs over the ring; after a regrid: the restricted
    // values under the new patches)
    if(nblk>0)
    {
    double t0 = MPI_Wtime();
    cache_stage(0);
    fill_level0(pgc,0);
    tm[0] += MPI_Wtime()-t0;
    }

    // the outputs on the finest grid (gauges, probes, free surface) read the end-of-step state of the patches up to
    // the cells around them (fills_current): the face velocities (P, Q) and depths (hx, hy) from it.  The last
    // stage left them from its own input around the boxes, and a fresh patch of the regrid had none (P = Q = 0)
    if(nblk==0 && patches_total>0)
    {
    comms_off guard(pgc);
    const double tf0 = MPI_Wtime();
    for(auto q : P)
    {
        sflow_amr_patch *c = SP(q);
        c->pmom->face_velocities(c->pp,c->b,pgc,c->b->WL);
    }
    tp[6] += MPI_Wtime()-tf0;
    }

    // load statistics of the ranks (G 43)
    load_step(p);
}

// --------------------------------------------------------------------- flux matching
void sflow_amr::hll_hook(lexer *p, fdm2D *b, int ipol, int id)
{
    slice &Fx = (ipol==4) ? b->FEx : b->Fx;
    slice &Fy = (ipol==4) ? b->FEy : b->Fy;

    if(ipol==4)
    {
    b->edgefx.clear();
    b->edgefy.clear();
    }

    // a patch records its boundary faces
    if(id>0)
    {
        sflow_amr_patch &c = *SP(id-1);
        const int il = EXT-1, ih = EXT+c.nx-1;
        const int jl = EY-1, jh = EY+c.ny-1;

        // shoreline: the boundary faces the fine fluxes of which replace the coarse ones (refluxing).
        //  - no mass flux between a dry cell of the patch and a wet cell beyond its boundary, as between two
        //    cells of a grid (sflow_HLL::aij_E zeroes the faces of the wet cells it visits, the ghost cells it
        //    does not)
        //  - a face between a dry cell of the patch and a dry ghost cell of a wet parent (the bed of both
        //    reaches above the surface of the parent) is a wall of the parent, as the face between a wet and
        //    a dry cell on the coarse grid: the pressure of the parent's surface with the face depth, no mass
        //    or momentum flux.  The flux between the two dry cells (their surfaces are bed + film) would
        //    move the water of the parent, which is at rest
        {
            lexer *pp = c.pp;
            const double g = fabs(p0->W22);
            auto drycell = [&](int a, int d) { return pp->wet[lij(pp,a,d)]==0 && pp->flagslice4[lij(pp,a,d)]>0; };
            auto wetcell = [&](int a, int d) { return pp->wet[lij(pp,a,d)]==1 && pp->flagslice4[lij(pp,a,d)]>0; };

            // the face (dir 1: i-face, 2: j-face) at (fi,fj) between the patch cell (a,d) and the ghost cell (a2,d2)
            auto face = [&](int dir, int fi, int fj, int a, int d, int a2, int d2)
            {
                slice &F = (dir==1) ? Fx : Fy;
                const double es = c.gsf[lij(pp,a2,d2)];
                if(ipol==4 && drycell(a,d) && wetcell(a2,d2))
                F(fi,fj) = 0.0;

                if(!(drycell(a,d) && drycell(a2,d2) && !std::isnan(es)))
                return;

                if(ipol==3 || ipol==4)
                {
                    F(fi,fj) = 0.0;
                    return;
                }

                const double df = (dir==1) ? c.b->dfx(fi,fj) : c.b->dfy(fi,fj);
                const double P = 0.5*g*es*es + g*es*df;
                double nx = (dir==1) ? 1.0 : 0.0, ny = (dir==1) ? 0.0 : 1.0, len;
                if(pp->geo_curv==1)
                sflow_curv::normal(pp,dir,fi,fj,nx,ny,len);
                F(fi,fj) = P*((ipol==1) ? nx : ny);
            };

            for(int r=0; r<c.ny; ++r)
            {
                face(1,il,EY+r,il+1,EY+r,il,EY+r);
                face(1,ih,EY+r,ih,EY+r,ih+1,EY+r);
            }
            if(sy==1)
            for(int r=0; r<c.nx; ++r)
            {
                face(2,EXT+r,jl,EXT+r,jl+1,EXT+r,jl);
                face(2,EXT+r,jh,EXT+r,jh,EXT+r,jh+1);
            }
        }

        // G 7 1: the mass flux of a boundary face that is not between two wet cells is taken by neither of them
        // (sflow_eta::update: a dry cell takes no flux): none in the fine register (mass_hook) either.  Two dry
        // cells with different films (the restricted film of a covered cell) have a flux between them
        if(sub==1 && ipol==4)
        {
            lexer *pp = c.pp;
            auto wet2 = [&](int a, int d, int a2, int d2) { return pp->wet[lij(pp,a,d)]==1 && pp->wet[lij(pp,a2,d2)]==1; };

            for(int r=0; r<c.ny; ++r)
            {
                if(!wet2(il,EY+r,il+1,EY+r))
                Fx(il,EY+r) = 0.0;
                if(!wet2(ih,EY+r,ih+1,EY+r))
                Fx(ih,EY+r) = 0.0;
            }
            if(sy==1)
            for(int r=0; r<c.nx; ++r)
            {
                if(!wet2(EXT+r,jl,EXT+r,jl+1))
                Fy(EXT+r,jl) = 0.0;
                if(!wet2(EXT+r,jh,EXT+r,jh+1))
                Fy(EXT+r,jh) = 0.0;
            }
        }

        for(int r=0; r<c.ny; ++r)
        {
            c.rec[ipol][0][r] = Fx(il,EY+r);
            c.rec[ipol][1][r] = Fx(ih,EY+r);
        }
        for(int r=0; r<c.nx; ++r)
        {
            c.rec[ipol][2][r] = Fy(EXT+r,jl);
            c.rec[ipol][3][r] = Fy(EXT+r,jh);
        }

        // (G 7 1: the face depths of the bed, set once per step for all ranks, sub_dfx)
        if(ipol==4 && sub!=1)
        {
            for(int r=0; r<c.ny; ++r)
            {
                c.rec[0][0][r] = b->dfx(il,EY+r);
                c.rec[0][1][r] = b->dfx(ih,EY+r);
            }
            for(int r=0; r<c.nx; ++r)
            {
                c.rec[0][2][r] = b->dfy(EXT+r,jl);
                c.rec[0][3][r] = b->dfy(EXT+r,jh);
            }
        }

        // G 7 1: fine register, the face fluxes of this stage with its weight in the step (the mass flux:
        // mass_hook, after the positivity limiter)
        if(sub==1 && ipol!=4)
        {
            const double wdt = (hstage==2 ? 2.0/3.0 : 1.0/6.0)*p->dt;
            for(int side=0; side<4; ++side)
            for(size_t r=0; r<c.rec[ipol][side].size(); ++r)
            c.freg[ipol][side][r] += wdt*c.rec[ipol][side][r];
        }
    }

    if(id>=(int)match.size())
    return;

    // G 7 1: the coarse faces keep their own flux (the fine one is not there yet, refluxing at the
    // end of the fine steps) and add it to the coarse register; the face depth is the fine one
    // as in the synchronous coupling (well balanced: the same face depth in the flux and in the
    // bed slope term of the coarse cell, the face depths of the bed are static)
    if(sub==1)
    {
        const double wdt = (hstage==2 ? 2.0/3.0 : 1.0/6.0)*p->dt;

        // the mass flux of a coarse face that is not between two wet cells: none, as on the patches above
        auto dryface = [&](const reefamr_match &m)
        {
            const int k1 = lij(p,m.fi,m.fj), k2 = (m.dir==0) ? lij(p,m.fi+1,m.fj) : lij(p,m.fi,m.fj+1);
            if(p->wet[k1]==1 && p->wet[k2]==1)
            return;
            if(m.dir==0)
            Fx(m.fi,m.fj) = 0.0;
            else
            Fy(m.fi,m.fj) = 0.0;
        };

        for(size_t k=0; k<match[id].size(); ++k)
        {
            reefamr_match &m = match[id][k];
            if(ipol==4)
            {
                dryface(m);
                sflow_amr_patch &c = *SP(m.child);
                double df = 0.5*(c.rec[0][m.side][m.r]+c.rec[0][m.side][m.r+fr1(m.side)]);
                if(m.dir==0)
                b->dfx(m.fi,m.fj) = df;
                else
                b->dfy(m.fi,m.fj) = df;
            }
            if(ipol!=4)
            cregL[id][5*k+ipol] += wdt*(m.dir==0 ? Fx(m.fi,m.fj) : Fy(m.fi,m.fj));
        }

        for(size_t k=0; k<rmatch[id].size(); ++k)
        {
            reefamr_match &m = rmatch[id][k];
            if(ipol==4)
            {
                dryface(m);
                if(m.dir==0)
                b->dfx(m.fi,m.fj) = m.val[0];
                else
                b->dfy(m.fi,m.fj) = m.val[0];
            }
            if(ipol!=4)
            cregR[id][5*k+ipol] += wdt*(m.dir==0 ? Fx(m.fi,m.fj) : Fy(m.fi,m.fj));
        }

        // the same faces around the box of this grid (q.ring), level 0: on the rank of the covered cell: the fine face
        // depth and no mass flux as above, no register
        if(ipol==4 && id<(int)xmatch.size())
        {
            for(auto &m : xmatch[id])
            {
                dryface(m);
                sflow_amr_patch &c = *SP(m.child);
                const double df = 0.5*(c.rec[0][m.side][m.r]+c.rec[0][m.side][m.r+fr1(m.side)]);
                if(m.dir==0)
                b->dfx(m.fi,m.fj) = df;
                else
                b->dfy(m.fi,m.fj) = df;
            }
            for(auto &m : xrmatch[id])
            {
                dryface(m);
                if(m.dir==0)
                b->dfx(m.fi,m.fj) = m.val[0];
                else
                b->dfy(m.fi,m.fj) = m.val[0];
            }
        }
        return;
    }

    // the mass flux of the faces next to the patches: as the patches took it (mass_hook), the positivity limiter of this grid
    // leaves it as it is (sflow_eta::positivity_limit)
    if(ipol==4)
    {
        auto edge = [&](const vector<reefamr_match> &M)
        {
            for(const reefamr_match &m : M)
            (m.dir==0 ? b->edgefx : b->edgefy).push_back(lij(p,m.fi,m.fj));
        };
        edge(match[id]);
        edge(rmatch[id]);
        if(id<(int)xmatch.size())
        {
        edge(xmatch[id]);
        edge(xrmatch[id]);
        }
        for(auto *e : {&b->edgefx,&b->edgefy})
        {
        std::sort(e->begin(),e->end());
        e->erase(std::unique(e->begin(),e->end()),e->end());
        }
    }

    // coarse faces next to the patches of this rank: mean of the two fine faces (multi-block: with
    // the sign of the coarse face, the face depth without)
    for(auto &m : match[id])
    {
        sflow_amr_patch &c = *SP(m.child);
        double val = 0.5*(c.rec[ipol][m.side][m.r]+c.rec[ipol][m.side][m.r+fr1(m.side)]);
        if(m.sgn<0)
        val = -val;

        if(m.dir==0)
        Fx(m.fi,m.fj) = val;
        else
        Fy(m.fi,m.fj) = val;

        if(ipol==4)
        {
            double df = 0.5*(c.rec[0][m.side][m.r]+c.rec[0][m.side][m.r+fr1(m.side)]);
            if(m.dir==0)
            b->dfx(m.fi,m.fj) = df;
            else
            b->dfy(m.fi,m.fj) = df;
        }
    }

    // coarse faces next to patches of other ranks
    for(auto &m : rmatch[id])
    {
        const double val = (m.sgn<0) ? -m.val[ipol] : m.val[ipol];
        if(m.dir==0)
        Fx(m.fi,m.fj) = val;
        else
        Fy(m.fi,m.fj) = val;

        if(ipol==4)
        {
            if(m.dir==0)
            b->dfx(m.fi,m.fj) = m.val[0];
            else
            b->dfy(m.fi,m.fj) = m.val[0];
        }
    }

    // the same coarse faces where this grid computes them around its box (q.ring)
    if(id<(int)xmatch.size())
    {
        for(auto &m : xmatch[id])
        {
            sflow_amr_patch &c = *SP(m.child);
            const double val = 0.5*(c.rec[ipol][m.side][m.r]+c.rec[ipol][m.side][m.r+fr1(m.side)]);
            if(m.dir==0)
            Fx(m.fi,m.fj) = val;
            else
            Fy(m.fi,m.fj) = val;

            if(ipol==4)
            {
                const double df = 0.5*(c.rec[0][m.side][m.r]+c.rec[0][m.side][m.r+fr1(m.side)]);
                if(m.dir==0)
                b->dfx(m.fi,m.fj) = df;
                else
                b->dfy(m.fi,m.fj) = df;
            }
        }

        for(auto &m : xrmatch[id])
        {
            if(m.dir==0)
            Fx(m.fi,m.fj) = m.val[ipol];
            else
            Fy(m.fi,m.fj) = m.val[ipol];

            if(ipol==4)
            {
                if(m.dir==0)
                b->dfx(m.fi,m.fj) = m.val[0];
                else
                b->dfy(m.fi,m.fj) = m.val[0];
            }
        }
    }
}

// G 7 1: the mass fluxes of the flux registers, as the cells took them.  hll_hook runs before the update of the
// water level, which changes what a face moves: the positivity limiter (sflow_eta::positivity_limit, A 243) scales
// the fluxes out of a cell that would drain below the film A 244, and a dry cell takes no flux at all.  With the
// fluxes of hll_hook in the registers the refluxing took back or gave water the cells had never exchanged, where
// a patch edge lies at a shoreline (Thacker bowl, shoreline patches G 22 on 2 levels: +7.0e-3 of the mass in 5
// periods, against 1e-6 with one step for all levels, G 7 0)
// G 7 0: the coarser grid takes the fluxes of its faces next to the patches after the limiter of the patches as well.  With
// those before it both sides scaled the same face with a factor of their own: the water a patch gave or took was not
// what the coarse cell got (breach of a dike through a patch edge: +1.3e-3 of the volume of the basin in 90 s)
void sflow_amr::mass_hook(lexer *p, fdm2D *b, int id)
{
    const double wdt = (hstage==2 ? 2.0/3.0 : 1.0/6.0)*p->dt;

    if(id>0)
    {
        sflow_amr_patch &c = *SP(id-1);
        const int il = EXT-1, ih = EXT+c.nx-1;
        const int jl = EY-1, jh = EY+c.ny-1;

        for(int r=0; r<c.ny; ++r)
        {
            c.rec[4][0][r] = b->FEx(il,EY+r);
            c.rec[4][1][r] = b->FEx(ih,EY+r);
        }
        for(int r=0; r<c.nx; ++r)
        {
            c.rec[4][2][r] = b->FEy(EXT+r,jl);
            c.rec[4][3][r] = b->FEy(EXT+r,jh);
        }

        if(sub==1)
        for(int side=0; side<4; ++side)
        for(size_t r=0; r<c.rec[4][side].size(); ++r)
        c.freg[4][side][r] += wdt*c.rec[4][side][r];
    }

    if(sub!=1 || id>=(int)match.size())
    return;

    auto cflux = [&](const reefamr_match &m) { return (m.dir==0) ? b->FEx(m.fi,m.fj) : b->FEy(m.fi,m.fj); };

    for(size_t k=0; k<match[id].size(); ++k)
    cregL[id][5*k+4] += wdt*cflux(match[id][k]);

    for(size_t k=0; k<rmatch[id].size(); ++k)
    cregR[id][5*k+4] += wdt*cflux(rmatch[id][k]);

    // what these faces gave to the cells next to the patches, as a part of the water level of the next stage (SSP RK3), for
    // the positivity limiter of this grid: a thin cell passed it on to its other neighbours, the patches then gave less, and
    // after the refluxing it was below the film, which wetting and drying put back (dike that erodes under a patch, S 10 1:
    // +3.7e-6 of the volume of the basin in 60 s)
    if(hstage==2)
    {
    b->subq.clear();
    b->subi.clear();
    return;
    }

    if((int)subin.size()<=id)
    subin.resize(id+1);
    vector<sflow_amr_subin> &S = subin[id];

    if(hstage==0)
    {
        S.clear();
        b->subq.clear();
        b->subi.clear();

        auto add = [&](const vector<reefamr_match> &M)
        {
            for(const reefamr_match &m : M)
            {
                int ii,jj;
                const double f = sub_face(p,m,ii,jj);
                if(ii>=0 && ii<p->knox && jj>=0 && jj<p->knoy)
                S.push_back({lij(p,ii,jj),m.side,m.dir,lij(p,m.fi,m.fj),f});
            }
        };
        add(match[id]);
        add(rmatch[id]);
        // (the same faces where this grid computes them around its box, q.ring)
        if(id<(int)xmatch.size())
        {
        add(xmatch[id]);
        add(xrmatch[id]);
        }

        std::sort(S.begin(),S.end(),[](const sflow_amr_subin &a, const sflow_amr_subin &c) { return a.q!=c.q ? a.q<c.q : a.side<c.side; });
        for(const sflow_amr_subin &e : S)
        if(b->subq.empty() || b->subq.back()!=e.q)
        b->subq.push_back(e.q);
        b->subi.assign(b->subq.size(),0.0);
    }

    size_t n = 0;
    for(size_t k=0; k<b->subq.size(); ++k)
    {
        double w = b->subi[k];
        for(; n<S.size() && S[n].q==b->subq[k]; ++n)
        w += p->dt*S[n].f*(S[n].dir==0 ? b->FEx.V[S[n].face] : b->FEy.V[S[n].face]);
        b->subi[k] = hstage==1 ? 0.25*w : w;
    }
}

// --------------------------------------------------------------------- time step
void sflow_amr::timestep(lexer *p, fdm2D *b, ghostcell *pgc)
{
    if(!active())
    return;

    // semi-implicit free surface: the advective limit over the cells of the blocks and the patches (sflow_amr_si.cpp)
    if(si==1)
    {
        if(p->count>0)
        si_timestep(p,pgc);
        return;
    }

    // initial time step (sflow_etimestep::ini): linear in DXM, so scale with the finest patch
    if(p->count==0)
    {
        // G 7 1: every level at its own CFL number, the step of level 0 as without patches
        if(sub==1)
        return;

        double r=1.0;
        for(auto c : P)
        r = MIN(r, c->pp->DXM/p->DXM);

        r = pgc->globalmin(r);
        p->dt *= r;
        p->dt_old = p->dt;
        return;
    }

    // same CFL as sflow_etimestep (unsplit 2D: x and y Courant numbers add up), over the wet real patch cells
    const double g = fabs(p->W22);
    double cmin = 1.0e20;
    vector<double> cl(maxlev+1,1.0e20);     // G 7 1: per level

    for(auto q : P)
    {
        sflow_amr_patch *c = SP(q);
        lexer *pp = c->pp;
        fdm2D *pb = c->b;
        for(int ii=EXT; ii<EXT+c->nx; ++ii)
        for(int jj=EY; jj<EY+c->ny; ++jj)
        if(pp->wet[lij(pp,ii,jj)]==1 && pp->flagslice4[lij(pp,ii,jj)]>0)
        {
            double cc = sqrt(g*MAX(pb->WL(ii,jj),p->A244));
            double sigma;

            if(pp->geo_curv==1)
            sigma = sflow_curv::sigma(pp,pb,ii,jj,cc);

            else
            {
            sigma = (fabs(pb->U(ii,jj))+cc)/pp->DXN[ii+marge];

            if(p->j_dir==1)
            sigma += (fabs(pb->V(ii,jj))+cc)/pp->DYN[jj+marge];
            }

            double cv = 1.0/sigma;

            if(p->A219==2)
            cv = MIN(cv, pp->DXN[ii+marge]/(fabs(pb->U(ii,jj))>1.0e-20?fabs(pb->U(ii,jj)):1.0e-20));

            cmin = MIN(cmin, cv);
            cl[c->lev] = MIN(cl[c->lev], cv);
        }
    }

    // explicit dispersion correction of A 220 3, as sflow_etimestep (G 7 1: per level)
    double dtd = 1.0e20;
    vector<double> dl(maxlev+1,1.0e20);
    if(p->A220==3 && p->A224>1.0)
    {
        const double B = (p->A224-1.0)/3.0;
        for(auto q : P)
        {
            sflow_amr_patch *c = SP(q);
            lexer *pp = c->pp;
            fdm2D *pb = c->b;
            for(int ii=EXT; ii<EXT+c->nx; ++ii)
            for(int jj=EY; jj<EY+c->ny; ++jj)
            if(pp->wet[lij(pp,ii,jj)]==1 && pp->flagslice4[lij(pp,ii,jj)]>0)
            {
                double hh = MAX(pb->WL(ii,jj),p->A244);
                double dx = pp->DXN[ii+marge], dy = pp->DYN[jj+marge];
                const double i2 = (pp->geo_curv==1) ? sflow_curv::inv2(pp,ii,jj) : 1.0/(dx*dx) + p->y_dir/(dy*dy);
                const double dv = 1.2/(i2*sqrt(g*B*hh*hh*hh));
                dtd = MIN(dtd, dv);
                dl[c->lev] = MIN(dl[c->lev], dv);
            }
        }
    }

    // explicit horizontal diffusion of the patches (A 212 1; A 212 2 with the algebraic eddy viscosity A 260 3/4), as
    // sflow_etimestep (G 7 1: per level)
    if(p->A212==1 || (p->A212==2 && (p->A260==3 || p->A260==4)))
    {
        for(auto q : P)
        {
            sflow_amr_patch *c = SP(q);
            lexer *pp = c->pp;
            fdm2D *pb = c->b;
            for(int ii=EXT; ii<EXT+c->nx; ++ii)
            for(int jj=EY; jj<EY+c->ny; ++jj)
            if(pp->wet[lij(pp,ii,jj)]==1 && pp->flagslice4[lij(pp,ii,jj)]>0)
            {
                double visc = p->W2 + pb->eddyv(ii,jj);

                if(p->A246==2 && pb->breaking(ii,jj)==1)
                visc += p->A250;

                if(p->A246==4)
                visc += pb->vb(ii,jj);

                double dx = pp->DXN[ii+marge], dy = pp->DYN[jj+marge];
                const double i2 = (pp->geo_curv==1) ? sflow_curv::inv2(pp,ii,jj) : 1.0/(dx*dx) + p->y_dir/(dy*dy);
                const double dv = 0.2/(visc*i2 + 1.0e-20);
                dtd = MIN(dtd, dv);
                dl[c->lev] = MIN(dl[c->lev], dv);
            }
        }
    }

    // Boussinesq (A 220 4): Courant number 0.5 at most, as sflow_etimestep
    const double cfl = (p->A220==4) ? MIN(p->N47,0.25) : p->N47;

    double dtp = MIN(cfl*2.0*cmin, dtd);

    // G 7 1: every level at its own step (sub_choose)
    if(sub==1)
    {
        vector<double> a(maxlev+1,1.0e20);
        for(int l=1; l<=maxlev; ++l)
        a[l] = pgc->globalmin(MIN(cfl*2.0*cl[l], dl[l]));
        sub_choose(p,pgc,a,cfl);
        return;
    }

    dtp = pgc->globalmin(dtp);

    if(p->N48>=1)
    p->dt = MIN(p->dt,dtp);
}

// G 7 1: the step of level 0 and the steps of every level in the step of its parent, from the largest step a[l]
// of each level l >= 1 (its CFL number, dispersion and diffusion limits; the minimum over the ranks) and the step
// p->dt of level 0 alone.
//
// Level l takes msub[l] = 1 ... 4 steps per step of level l-1, n_l = msub[1] ... msub[l] per step of level 0, and
// the step of level 0 is the largest that all levels allow: min(p->dt, n_l a[l]).  Of all these the one with the
// fewest cell updates per time is taken (the cells of level 0 and of the boxes of every level times n_l, over the
// step of level 0).
//
// Two steps on every level (the step of level 0 at most 2^l a[l], as before) stay unless another choice saves at
// least 2 %: that is the case where level 0 or a coarse level limits the step (deep water there, the patches in
// shallow water), and the finer levels then take the steps their own CFL number needs instead of 2^l.
// With a fixed step (N 48 0): two steps on every level.
void sflow_amr::sub_choose(lexer *p, ghostcell *pgc, const vector<double> &a, double cfl)
{
    for(int l=1; l<8; ++l)
    msub[l] = 2;

    if(p->N48<1)
    return;

    double capA = 1.0e20;
    for(int l=1; l<=maxlev; ++l)
    capA = MIN(capA, a[l]*double(1<<l));
    const double dtA = MIN(p->dt,capA);

    if(maxlev>5 || patches_total==0)
    {
        p->dt = dtA;
        return;
    }

    // the cells of the boxes of every level
    vector<double> w(maxlev+1,0.0);
    for(auto c : P)
    if(c->lev>=1 && c->lev<=maxlev)
    w[c->lev] += double(c->nx)*double(c->ny);
    for(int l=1; l<=maxlev; ++l)
    w[l] = pgc->globalsum(w[l]);
    w[0] = double(p->cellnumtot2D);

    double costA = w[0];
    for(int l=1; l<=maxlev; ++l)
    costA += w[l]*double(1<<l);
    costA /= dtA;

    // all choices of 1 ... 4 steps per level
    const int MM = 4;
    int m[8] = {1,1,1,1,1,1,1,1}, best[8] = {1,2,2,2,2,2,2,2};
    double cbest = costA, dtbest = dtA;
    bool other = false;
    for(;;)
    {
        double dt0 = p->dt, cost = w[0];
        int n = 1;
        for(int l=1; l<=maxlev; ++l)
        {
            n *= m[l];
            dt0 = MIN(dt0, double(n)*a[l]);
            cost += w[l]*double(n);
        }
        cost /= dt0;
        if(cost<0.98*costA && cost<cbest)
        {
            cbest = cost;
            dtbest = dt0;
            other = true;
            for(int l=1; l<=maxlev; ++l)
            best[l] = m[l];
        }

        int l=1;
        while(l<=maxlev && m[l]==MM)
        m[l++] = 1;
        if(l>maxlev)
        break;
        ++m[l];
    }

    if(other)
    for(int l=1; l<=maxlev; ++l)
    msub[l] = best[l];

    p->dt = dtbest;
}

// --------------------------------------------------------------------- output
double sflow_amr::mass(lexer *p, fdm2D *b, ghostcell *pgc)
{
    if(si==1)
    return pgc->globalsum(si_mass());

    double m=0.0;
    SLICELOOP4
    if(nblk==0 || nring[IJ]==0)
    m += b->WL(i,j)*((p->geo_curv==1) ? p->AREA2D[IJ] : p->DXN[IP]*p->DYN[JP]);

    // multi-block: the own cells of the blocks 1.. (level 0)
    for(int n : lev[0])
    {
        sflow_amr_patch *c = SP(n);
        lexer *pp = c->pp;
        for(int ii=EXT; ii<EXT+c->nx; ++ii)
        for(int jj=EY; jj<EY+c->ny; ++jj)
        m += c->b->WL(ii,jj)*pp->AREA2D[lij(pp,ii,jj)];
    }

    return pgc->globalsum(m);
}

// profile: the filled cells of every level by their source, after a regrid
void sflow_amr::profile_layout()
{
    fkc.assign(maxlev+1,vector<long>(3,0));
    for(int l=1; l<=maxlev; ++l)
    for(int n : lev[l])
    for(auto &f : P[n]->fill)
    ++fkc[l][f.kind==0 ? 0 : (f.kind==2 ? 2 : 1)];
}

// profile: the cells of a stage (called once per stage of level 0)
void sflow_amr::profile_count()
{
    ++pstages;
    cu[0][0] += double(p0->knox)*double(p0->knoy);

    for(int l=1; l<=maxlev && l<NPL; ++l)
    {
        for(int n : lev[l])
        {
            reefamr_patch *c = P[n];
            cu[l][0] += double(c->nx)*double(c->ny);
            cu[l][1] += double(c->nx+2*EXT)*double(c->ny+2*EY);
            cu[l][2] += double(c->pp->imax)*double(c->pp->jmax);
        }
        if(l<(int)fkc.size())
        for(int k=0; k<3; ++k)
        cu[l][3+k] += double(fkc[l][k]);
    }
}

// profile (REEF3D_AMR_PROFILE=1): the sums over the ranks.  Without subcycling a level takes a stage per stage of
// level 0; with G 7 1 the cells are counted per stage of level 0 only (the levels take 2^l times more)
void sflow_amr::profile_print(lexer *p, ghostcell *pgc)
{
    double g[8+NPL+6*NPL+6+10], l[8+NPL+6*NPL+6+10];
    int n=0;
    for(int k=0; k<8; ++k) l[n++] = tp[k];
    for(int k=0; k<NPL; ++k) l[n++] = tlv[k];
    for(int k=0; k<NPL; ++k)
    for(int m=0; m<6; ++m) l[n++] = cu[k][m];
    for(int k=0; k<6; ++k) l[n++] = rgt[k];
    for(int k=0; k<10; ++k) l[n++] = tm[k];
    for(int k=0; k<n; ++k)
    g[k] = pgc->globalsum(l[k]);
    const double gf = pgc->globalsum(double(rg_fresh));
    const double gk = pgc->globalsum(double(rg_kept));

    if(p->mpirank!=0)
    return;

    const double *gt=g, *gl=g+8, *gc=g+8+NPL, *gr=g+8+NPL+6*NPL, *gm=gr+6;
    cout<<setprecision(6)<<"SFLOW AMR profile: step "<<p->count<<" stages "<<pstages<<" regrids "<<regrids<<" skipped "<<regrids_skipped
        <<" patches new "<<gf<<" kept "<<gk;
    if(sub==1)
    {
        cout<<" steps (G 7 1) L0 "<<sub_steps[0];
        for(int k=1; k<=maxlev && k<8; ++k)
        cout<<" L"<<k<<" "<<sub_steps[k];
    }
    cout<<endl;
    cout<<"SFLOW AMR profile: time [s, sum of the ranks] level-0 stages "<<gt[0]<<" patch stages "<<gm[1];
    for(int k=1; k<=maxlev && k<NPL; ++k)
    cout<<" L"<<k<<" "<<gl[k];
    cout<<" fill "<<gm[0]<<" (cells "<<gt[1]<<" walls "<<gt[2]<<" stage arrays "<<gt[3]<<" of it at the step end "<<gt[4]<<")"
        <<" flux exchange "<<gm[2]<<" restriction "<<gm[3]<<" step end "<<gt[5]<<" face velocities "<<gt[6]
        <<" regrid "<<gm[4]<<" (before "<<gr[0]<<" layout "<<gr[1]<<" static "<<gr[2]<<" plans "<<gr[3]<<" state "<<gr[4]<<" after "<<gr[5]<<")"
        <<" print "<<gt[7]<<endl;
    cout<<setprecision(10)<<"SFLOW AMR profile: cell stages L0 "<<gc[0];
    for(int k=1; k<=maxlev && k<NPL; ++k)
    cout<<" L"<<k<<" box "<<gc[6*k]<<" computed "<<gc[6*k+1]<<" arrays "<<gc[6*k+2]<<" filled: copied "<<gc[6*k+3]<<" prolonged "<<gc[6*k+4]<<" received "<<gc[6*k+5];
    cout<<endl;
}

void sflow_amr::print(lexer *p, fdm2D *b, ghostcell *pgc)
{
    if(!active())
    return;

    const double tpr0 = MPI_Wtime();
    struct ptimer { double &t; double t0; ~ptimer() { t += MPI_Wtime()-t0; } } ptm{tp[7],tpr0};

    dump_grids(p);

    bool doprint=false;

    if((p->count%p->P181==0 && p->P182<0.0 && p->P10>0 && p->P181>0) || (p->count==0 && p->P182<0.0))
    doprint=true;

    if((p->simtime>printtime_amr && p->P182>0.0 && p->P10>0) || (p->count==0 && p->P182>0.0))
    {
        doprint=true;
        printtime_amr += p->P182;
    }

    // the mass: from the devices (N 60: the fields are not on the host in every step), else from the fields
    double m = dmass_set ? dmass : mass(p,b,pgc);
    dmass_set = false;

    if(p->P51>0)
    gauges(p,b,pgc);

    // multi-block: the maxima of the run on the blocks (as sflow_vtp_fsf::start for the native grid, after a step)
    if(p->count>0)
    max_update(p);

    if(p->mpirank==0 && (p->count%p->P12==0 || doprint))
    logout<<p->count<<" \t "<<setprecision(10)<<p->simtime<<" \t "<<p->dt<<" \t "<<patches_total<<" \t "<<cells_total<<" \t "
          <<setprecision(15)<<m<<" \t "<<setprecision(6)<<(m-m0)/(fabs(m0)>1.0e-20?m0:1.0)<<endl;

    if(p->mpirank==0 && doprint)
    cout<<"SFLOW AMR: "<<patches_total<<" patches, "<<cells_total<<" cells; time in patch stages "<<setprecision(4)<<tm[1]<<" s, fill "<<tm[0]<<" s, restriction "<<tm[3]<<" s, regrid "<<tm[4]<<" s";
    if(p->mpirank==0 && doprint && shipmode>0)
    cout<<", body "<<tm[8]<<" s";
    if(p->mpirank==0 && doprint && bous==1)
    cout<<"; u_a "<<tm[9]<<" s, mean iterations "<<(bq_solves>0 ? double(bq_it_total)/bq_solves : 0.0);
    if(p->mpirank==0 && doprint && nh==1)
    cout<<"; pressure "<<tm[5]<<" s (preconditioner "<<tm[6]<<" s, operator "<<tm[7]<<" s), mean iterations "<<(nh_solves>0 ? double(nh_it_total)/nh_solves : 0.0);
    if(p->mpirank==0 && doprint && nh==1 && sub==1)
    {
        cout<<" (level solves "<<(sub_lv_n>0 ? double(sub_lv_it)/sub_lv_n : 0.0)<<", synchronisation "<<(sub_sy_n>0 ? double(sub_sy_it)/sub_sy_n : 0.0)<<"; level-0 part in the level solves:";
        for(int l=1; l<=maxlev && l<8; ++l)
        cout<<" L"<<l<<" "<<(nh_c0[l]==1 ? "on" : "off");
        cout<<")";
    }
    if(p->mpirank==0 && doprint)
    cout<<endl;

    if(prof && (doprint || p->count%100==0))
    profile_print(p,pgc);

    if(!doprint)
    return;

    // P 18: the grids in the LAGOON store; P 18 1: instead of the .vtr (curvilinear: .vts) and .vtm files
    bool stored = false;
    if(p->P18>0)
    stored = print_lagoon(p,b,pgc);

    if(!lagoon_amr_output::files_needed(p,stored))
    {
        ++printcount_amr;
        return;
    }

    write_vtr0(p,b);

    for(int n=0; n<(int)P.size(); ++n)
    write_vtr(p,*SP(n),n);

    // multiblock index: level 0 of every rank + all patches
    int np = (int)P.size();
    vector<int> all(p->mpi_size,0);
    MPI_Allgather(&np,1,MPI_INT,&all[0],1,MPI_INT,reef3d_comm());

    if(p->mpirank==0)
    {
        char name[256];
        snprintf(name,sizeof(name),"./REEF3D_SFLOW_AMR/REEF3D-SFLOW-AMR-%08i.vtm",printcount_amr);
        ofstream out(name);
        out<<"<?xml version=\"1.0\"?>\n<VTKFile type=\"vtkMultiBlockDataSet\" version=\"1.0\">\n<vtkMultiBlockDataSet>\n";
        out<<"<Block index=\"0\" name=\"level 0\">\n";
        for(int r=0; r<p->mpi_size; ++r)
        out<<"<DataSet index=\""<<r<<"\" file=\"REEF3D-SFLOW-AMR-L0-"<<setw(8)<<setfill('0')<<printcount_amr<<"-"<<setw(4)<<r+1<<(p->geo_curv==1?".vts":".vtr")<<"\"/>\n";
        out<<setfill(' ')<<"</Block>\n<Block index=\"1\" name=\"patches\">\n";
        int idx=0;
        for(int r=0; r<p->mpi_size; ++r)
        for(int q=0; q<all[r]; ++q)
        {
        out<<"<DataSet index=\""<<idx<<"\" file=\"REEF3D-SFLOW-AMR-"<<setw(8)<<setfill('0')<<printcount_amr<<"-"<<setw(4)<<r+1<<"-"<<setw(4)<<q+1<<(p->geo_curv==1?".vts":".vtr")<<"\"/>\n";
        out<<setfill(' ');
        ++idx;
        }
        out<<"</Block>\n</vtkMultiBlockDataSet>\n</VTKFile>\n";
        out.close();
    }

    ++printcount_amr;
}

// curvilinear grid: the cell whose quadrilateral holds the point (the ring of a multi-block native grid excluded)
bool sflow_amr::find_cell(lexer *q, int i0, int i1, int j0, int j1, double x, double y, int &ii, int &jj)
{
    auto inquad = [&](int a, int d)
    {
        const int o[5][2] = {{0,0},{1,0},{1,1},{0,1},{0,0}};
        for(int k=0; k<4; ++k)
        {
            const int n0 = q->nij(a+o[k][0],d+o[k][1]), n1 = q->nij(a+o[k+1][0],d+o[k+1][1]);
            const double ex = q->XN2D[n1]-q->XN2D[n0], ey = q->YN2D[n1]-q->YN2D[n0];
            if(ex*(y-q->YN2D[n0]) - ey*(x-q->XN2D[n0]) < 0.0)
            return false;
        }
        return true;
    };

    ii=-1; jj=-1;
    if(q->geo_curv==1 && q->XN2D!=nullptr)
    {
        for(int a=i0; a<=i1; ++a)
        for(int d=j0; d<=j1; ++d)
        {
            if(q==p0 && nblk>0 && nring[lij(q,a,d)]==1)
            continue;
            if(inquad(a,d))
            {
                ii=a; jj=d;
                return true;
            }
        }
        return false;
    }
    for(int a=i0; a<=i1; ++a)
    if(x>=q->XN[a+marge] && x<q->XN[a+1+marge]) { ii=a; break; }
    if(sy==0)
    jj=j0;      // 2D grid: one cell in y
    else
    for(int a=j0; a<=j1; ++a)
    if(y>=q->YN[a+marge] && y<q->YN[a+1+marge]) { jj=a; break; }
    return ii>=0 && jj>=0;
}

// the finest grid of this rank whose cell holds the point: -1 level 0, else the patch, -2 none; its cell
int sflow_amr::locate_point(lexer *p, double x, double y, int &gi, int &gj)
{
    int g=-2, ii, jj;
    double l=-1.0;
    gi=gj=-1;
    if(find_cell(p,0,NX0-1,0,NY0-1,x,y,ii,jj))
    {
        l=0.0;
        g=-1; gi=ii; gj=jj;
    }
    for(int n=0; n<int(P.size()); ++n)
    {
        reefamr_patch *c = P[n];
        if(c->lev>l && find_cell(c->pp,EXT,EXT+c->nx-1,EY,EY+c->ny-1,x,y,ii,jj))
        {
            l=c->lev;
            g=n; gi=ii; gj=jj;
        }
    }
    return g;
}

// the grid and the cell of every gauge (P 51): the finest grid whose cell holds it, kept while the grids stay (the search
// over all cells took ~2 ms per step with ten gauges on the full Oslofjord grid): gk_g -2 none, -1 level 0, else the patch
void sflow_amr::locate_gauges(lexer *p)
{
    const int ng = p->P51;
    gk_g.assign(ng,-2);
    gk_i.assign(ng,-1);
    gk_j.assign(ng,-1);
    for(int k=0; k<ng; ++k)
    gk_g[k] = locate_point(p,p->P51_x[k],p->P51_y[k],gk_i[k],gk_j[k]);
    gk_gen = plan_gen;
}

// surface elevation at the P 51 gauges from the finest grid that holds them (interpolated between
// the cell centres, as the WSF file)
void sflow_amr::gauges(lexer *p, fdm2D *b, ghostcell *pgc)
{
    const int ng = p->P51;
    vector<double> lv(ng,-1.0), val(ng,0.0);

    if(gk_gen!=plan_gen || int(gk_g.size())!=ng)
    locate_gauges(p);

    for(int k=0; k<ng; ++k)
    {
        if(gk_g[k]==-1)
        {
            lv[k]=0.0;
            val[k]=p->ccslipol4(b->eta,p->P51_x[k],p->P51_y[k]);
        }
        else
        if(gk_g[k]>=0)
        {
            reefamr_patch *c = P[gk_g[k]];
            lv[k]=c->lev;
            val[k]=c->pp->ccslipol4(SP(c)->b->eta,p->P51_x[k],p->P51_y[k]);
        }
    }

    vector<double> lmax(ng);
    MPI_Allreduce(&lv[0],&lmax[0],ng,MPI_DOUBLE,MPI_MAX,reef3d_comm());
    for(int k=0; k<ng; ++k)
    if(lv[k]!=lmax[k])
    val[k]=0.0;
    vector<double> vs(ng);
    MPI_Allreduce(&val[0],&vs[0],ng,MPI_DOUBLE,MPI_SUM,reef3d_comm());

    if(p->mpirank==0)
    {
        if(!gaugeout.is_open())
        {
            if(reefckpt_open(gaugeout,"./REEF3D_SFLOW_AMR/REEF3D_SFLOW_AMR_gauges.dat",p->I45))   // I 45: continued
            {
            gaugeout<<"# simtime";
            for(int k=0; k<ng; ++k)
            gaugeout<<" \t eta("<<p->P51_x[k]<<","<<p->P51_y[k]<<")";
            gaugeout<<" \t levels"<<endl;
            }
        }
        gaugeout<<setprecision(10)<<p->simtime;
        for(int k=0; k<ng; ++k)
        gaugeout<<" \t "<<setprecision(10)<<vs[k];
        for(int k=0; k<ng; ++k)
        gaugeout<<" \t "<<int(lmax[k]);
        gaugeout<<endl;
    }
}

// level 0 of this rank, cell centred, same layout as the patches
void sflow_amr::write_vtr0(lexer *p, fdm2D *b)
{
    char name[256];
    // curvilinear grid (G 50): structured grids (.vts) on the physical nodes
    const bool cv = (p->geo_curv==1);
    snprintf(name,sizeof(name),"./REEF3D_SFLOW_AMR/REEF3D-SFLOW-AMR-L0-%08i-%04i.%s",printcount_amr,p->mpirank+1,cv?"vts":"vtr");

    const int nx=p->knox, ny=p->knoy, m=marge;
    ofstream out(name);
    out<<"<?xml version=\"1.0\"?>\n";
    out<<"<VTKFile type=\""<<(cv?"StructuredGrid":"RectilinearGrid")<<"\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
    out<<"<"<<(cv?"StructuredGrid":"RectilinearGrid")<<" WholeExtent=\"0 "<<nx<<" 0 "<<ny<<" 0 0\">\n";
    out<<"<FieldData><DataArray type=\"Float64\" Name=\"TimeValue\" NumberOfTuples=\"1\">"<<p->simtime<<"</DataArray>";
    out<<"<DataArray type=\"Int32\" Name=\"level\" NumberOfTuples=\"1\">0</DataArray></FieldData>\n";
    out<<"<Piece Extent=\"0 "<<nx<<" 0 "<<ny<<" 0 0\">\n<CellData Scalars=\"eta\">\n";

    auto field = [&](const char *nm, slice &f, double shift)
    {
        out<<"<DataArray type=\"Float64\" Name=\""<<nm<<"\" format=\"ascii\">\n";
        for(int jj=0; jj<ny; ++jj)
        {
            for(int ii=0; ii<nx; ++ii)
            out<<setprecision(17)<<f(ii,jj)+shift<<" ";
            out<<"\n";
        }
        out<<"</DataArray>\n";
    };
    field("eta",b->eta,0.0);
    field("elevation",b->eta,p->wd);
    field("WL",b->WL,0.0);
    field("u",b->U,0.0);
    field("v",b->V,0.0);
    field("bed",b->bed,0.0);
    field("press",b->press,0.0);
    field("w",b->W,0.0);

    out<<"<DataArray type=\"Int32\" Name=\"wetdry\" format=\"ascii\">\n";
    for(int jj=0; jj<ny; ++jj)
    {
        for(int ii=0; ii<nx; ++ii)
        out<<p->wet[lij(p,ii,jj)]<<" ";
        out<<"\n";
    }
    if(cv)
    {
    out<<"</DataArray>\n<DataArray type=\"Int32\" Name=\"covered\" format=\"ascii\">\n";
    for(int jj=0; jj<ny; ++jj)
    {
        for(int ii=0; ii<nx; ++ii)
        out<<cover0(ii,jj)<<" ";
        out<<"\n";
    }
    out<<"</DataArray>\n</CellData>\n<Points>\n<DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    for(int jj=0; jj<=ny; ++jj)
    for(int ii=0; ii<=nx; ++ii)
    out<<setprecision(12)<<p->XN2D[p->nij(ii,jj)]<<" "<<p->YN2D[p->nij(ii,jj)]<<" 0\n";
    out<<"</DataArray>\n</Points>\n</Piece>\n</StructuredGrid>\n</VTKFile>\n";
    out.close();
    return;
    }
    out<<"</DataArray>\n</CellData>\n<Coordinates>\n";
    out<<"<DataArray type=\"Float64\" Name=\"x\" format=\"ascii\">";
    for(int ii=0; ii<=nx; ++ii) out<<setprecision(12)<<p->XN[ii+m]<<" ";
    out<<"</DataArray>\n<DataArray type=\"Float64\" Name=\"y\" format=\"ascii\">";
    for(int jj=0; jj<=ny; ++jj) out<<setprecision(12)<<p->YN[jj+m]<<" ";
    out<<"</DataArray>\n<DataArray type=\"Float64\" Name=\"z\" format=\"ascii\">0</DataArray>\n";
    out<<"</Coordinates>\n</Piece>\n</RectilinearGrid>\n</VTKFile>\n";
    out.close();
}

void sflow_amr::write_vtr(lexer *p, sflow_amr_patch &c, int id)
{
    lexer *pp = c.pp;
    fdm2D *pb = c.b;
    char name[256];
    const bool cv = (p->geo_curv==1);
    snprintf(name,sizeof(name),"./REEF3D_SFLOW_AMR/REEF3D-SFLOW-AMR-%08i-%04i-%04i.%s",printcount_amr,p->mpirank+1,id+1,cv?"vts":"vtr");

    ofstream out(name);
    out<<"<?xml version=\"1.0\"?>\n";
    out<<"<VTKFile type=\""<<(cv?"StructuredGrid":"RectilinearGrid")<<"\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
    out<<"<"<<(cv?"StructuredGrid":"RectilinearGrid")<<" WholeExtent=\"0 "<<c.nx<<" 0 "<<c.ny<<" 0 0\">\n";
    out<<"<FieldData><DataArray type=\"Float64\" Name=\"TimeValue\" NumberOfTuples=\"1\">"<<p->simtime<<"</DataArray>";
    out<<"<DataArray type=\"Int32\" Name=\"level\" NumberOfTuples=\"1\">"<<c.lev<<"</DataArray></FieldData>\n";
    out<<"<Piece Extent=\"0 "<<c.nx<<" 0 "<<c.ny<<" 0 0\">\n";
    out<<"<CellData Scalars=\"eta\">\n";

    auto field = [&](const char *nm, slice &f, double shift)
    {
        out<<"<DataArray type=\"Float64\" Name=\""<<nm<<"\" format=\"ascii\">\n";
        for(int jj=EY; jj<EY+c.ny; ++jj)
        {
            for(int ii=EXT; ii<EXT+c.nx; ++ii)
            out<<setprecision(17)<<f(ii,jj)+shift<<" ";
            out<<"\n";
        }
        out<<"</DataArray>\n";
    };
    field("eta",pb->eta,0.0);
    field("elevation",pb->eta,p->wd);
    field("WL",pb->WL,0.0);
    field("u",pb->U,0.0);
    field("v",pb->V,0.0);
    field("bed",pb->bed,0.0);
    field("press",pb->press,0.0);
    field("w",pb->W,0.0);

    out<<"<DataArray type=\"Int32\" Name=\"wetdry\" format=\"ascii\">\n";
    for(int jj=EY; jj<EY+c.ny; ++jj)
    {
        for(int ii=EXT; ii<EXT+c.nx; ++ii)
        out<<pp->wet[lij(pp,ii,jj)]<<" ";
        out<<"\n";
    }
    out<<"</DataArray>\n";

    if(cv)
    {
    out<<"<DataArray type=\"Int32\" Name=\"covered\" format=\"ascii\">\n";
    for(int jj=EY; jj<EY+c.ny; ++jj)
    {
        for(int ii=EXT; ii<EXT+c.nx; ++ii)
        out<<cover(&c,ii,jj)<<" ";
        out<<"\n";
    }
    out<<"</DataArray>\n</CellData>\n<Points>\n<DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    for(int jj=EY; jj<=EY+c.ny; ++jj)
    for(int ii=EXT; ii<=EXT+c.nx; ++ii)
    out<<setprecision(12)<<pp->XN2D[pp->nij(ii,jj)]<<" "<<pp->YN2D[pp->nij(ii,jj)]<<" 0\n";
    out<<"</DataArray>\n</Points>\n</Piece>\n</StructuredGrid>\n</VTKFile>\n";
    out.close();
    return;
    }

    out<<"</CellData>\n<Coordinates>\n";

    const int m = marge;
    out<<"<DataArray type=\"Float64\" Name=\"x\" format=\"ascii\">";
    for(int ii=EXT; ii<=EXT+c.nx; ++ii) out<<setprecision(12)<<pp->XN[ii+m]<<" ";
    out<<"</DataArray>\n<DataArray type=\"Float64\" Name=\"y\" format=\"ascii\">";
    for(int jj=EY; jj<=EY+c.ny; ++jj) out<<setprecision(12)<<pp->YN[jj+m]<<" ";
    out<<"</DataArray>\n<DataArray type=\"Float64\" Name=\"z\" format=\"ascii\">0</DataArray>\n";
    out<<"</Coordinates>\n</Piece>\n</RectilinearGrid>\n</VTKFile>\n";
    out.close();
}

// curvilinear grid: which cells another grid shows (the cell field covered): 1 where a finer patch covers the cell, 2 in
// the ring of block 0 of a multi-block grid (its cells the blocks 1.. have), 0 the leaf cells, as mass() counts them
int sflow_amr::cover0(int ii, int jj)
{
    if(nblk>0 && nring[lij(p0,ii,jj)]==1)
    return 2;
    return (maxlev>=1 && covered(1,2*(ii+O0i),ychild(jj+O0j))) ? 1 : 0;
}

int sflow_amr::cover(reefamr_patch *q, int ii, int jj)
{
    const int I = ii-EXT+q->I0, J = jj-EY+q->J0;
    return (q->lev<maxlev && covered(q->lev+1,2*I,ychild(J))) ? 1 : 0;
}

// P 18: this rank's grids as its .vtr (curvilinear: .vts) files have them (the fields of write_vtr0 and
// write_vtr, wetdry as int32), gathered into the LAGOON store; true when the output is there
bool sflow_amr::print_lagoon(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // curvilinear grid (G 50; with blocks: G 50 1, DIVEMesh R 20 1): the x and y of every node, and which cells another
    // grid shows (covered: cover0, cover)
    const bool cv = (p->geo_curv==1);

    static lagoon_amr_output *writer = nullptr;
    if(writer==nullptr)
    {
        vector<lagoon_amr::field> fields = {{"eta",false}, {"elevation",false}, {"WL",false}, {"u",false}, {"v",false},
                                            {"bed",false}, {"press",false}, {"w",false}, {"wetdry",true}};
        if(cv)
        fields.push_back({"covered",true});
        writer = new lagoon_amr_output("SFLOW",fields);
    }

    const int m = marge;
    vector<lagoon_amr::grid> grids;
    auto take = [&](lexer *q, fdm2D *f, int i0, int j0, int nx, int ny, int level, auto hidden)
    {
        lagoon_amr::grid g;
        g.level = level;
        g.nx = nx;
        g.ny = ny;
        g.curvilinear = cv;
        if(cv)
        {
            for(int jj=j0; jj<=j0+ny; ++jj)
            for(int ii=i0; ii<=i0+nx; ++ii)
            {
                g.x.push_back(q->XN2D[q->nij(ii,jj)]);
                g.y.push_back(q->YN2D[q->nij(ii,jj)]);
            }
        }
        else
        {
            for(int ii=i0; ii<=i0+nx; ++ii) g.x.push_back(q->XN[ii+m]);
            for(int jj=j0; jj<=j0+ny; ++jj) g.y.push_back(q->YN[jj+m]);
        }
        auto field = [&](slice &s, double shift)
        {
            for(int jj=j0; jj<j0+ny; ++jj)
            for(int ii=i0; ii<i0+nx; ++ii)
            g.values.push_back(s(ii,jj)+shift);
        };
        field(f->eta,0.0);
        field(f->eta,p->wd);
        field(f->WL,0.0);
        field(f->U,0.0);
        field(f->V,0.0);
        field(f->bed,0.0);
        field(f->press,0.0);
        field(f->W,0.0);
        for(int jj=j0; jj<j0+ny; ++jj)
        for(int ii=i0; ii<i0+nx; ++ii)
        g.values.push_back(double(q->wet[lij(q,ii,jj)]));
        if(cv)
        for(int jj=j0; jj<j0+ny; ++jj)
        for(int ii=i0; ii<i0+nx; ++ii)
        g.values.push_back(double(hidden(ii,jj)));
        grids.push_back(std::move(g));
    };
    take(p,b,0,0,p->knox,p->knoy,0,[&](int ii, int jj) { return cover0(ii,jj); });
    for(int n=0; n<(int)P.size(); ++n)
    {
        reefamr_patch *q = P[n];
        take(SP(n)->pp,SP(n)->b,EXT,EY,SP(n)->nx,SP(n)->ny,SP(n)->lev,[&](int ii, int jj) { return cover(q,ii,jj); });
    }

    return writer->write(p,pgc,grids,printcount_amr);
}
