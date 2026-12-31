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

#include<cstring>
#include<unordered_map>
#include"cfd_airband_dt.h"
#include"cell_index.h"
#include"cfd_amr.h"
#include"ckpt_registry.h"
#include"pic_f_amr.h"
#include"cfd_amr_column.h"
#include"cfd_amr_carried.h"
#include"cfd_gravitywave_dt.h"
#include"reef3d_mpmd.h"
#include"patchBC_codes.h"
#include"momentum_sink.h"
#include"lexer.h"
#include"fdm.h"
#include"ghostcell.h"
#include"heaviside.h"
#include"interface_width.h"
#include"momentum_rk.h"
#include"coral/reef3d/coral_rodtree_link.h"
#include"pjm_corr.h"
#include"poisson_pcorr.h"
#include"convection.h"
#include"fou.h"
#include"godunov.h"
#include"weno_flux_nug.h"
#include"weno_hj_nug.h"
#include"weno_hj_df_nug.h"
#include"cds2.h"
#include"cds2_alt.h"
#include"cds4.h"
#include"quick.h"
#include"weno3_flux.h"
#include"weno3_hj.h"
#include"hcds6.h"
#include"hires.h"
#include"idiff2_CN.h"
#include"diff_void.h"
#include"ediff2.h"
#include"ediff2_2D.h"
#include"idiff2_FS.h"
#include"idiff2_FS_2D.h"
#include"bicgstab_ijk.h"
#include"bicgstab_ijk_2D.h"
#include"solver_void.h"
#include"kepsilon_void.h"
#include"kepsilon_IM1.h"
#include"komega_IM1.h"
#include"LES_smagorinsky.h"
#include"LES_WALE.h"
#include"rans_io.h"
#include"6DOF_cfd.h"
#include"cfd_amr_6dof.h"
#include"force.h"
#include"convection_void.h"
#include"ifou.h"
#include"iweno_hj_df_nug.h"
#include"idiff2.h"
#include"heat_void.h"
#include"heat_RK3.h"
#include"concentration_RK3.h"
#include"fluid_update_fsf_heat.h"
#include"concentration_void.h"
#include"reini_RK3.h"
#include"patchBC_void.h"
#include"ioflow_void.h"
#include"vrans_v.h"
#include"vrans_f.h"
#include"initialize.h"
#include"reefmg_core.h"
#include"bc_zone.h"
#include"solid_closed.h"
#include<cmath>
#include<iostream>
#include<iomanip>
#include<algorithm>
#include<limits>

namespace
{
// The implicit diffusion of a patch: the cells around the patch are Dirichlet values (the stage
// velocity of the coarser level).  bicgstab_ijk keeps its own vector and exchanges the cells
// around a rank grid with the partition neighbours; a patch has no neighbours, so the couplings
// to those cells are taken into the right-hand side before the solve.  The faces at the high
// patch edges (the last face of a row of the patch, its own unknown) are Dirichlet values too:
// the coarse face velocity (edge, NaN elsewhere); their momentum predictor would carry the
// pressure jump across the edge into the patch.
class amr_dsolver : public solver
{
public:
    amr_dsolver(solver *s, const vector<signed char> *mk, const vector<double> *ed) : in(s), mkind(mk), edge(ed) {}

    void start(lexer *p, fdm *a, ghostcell *pgc, field &f, vec &rhsvec, int var) override
    {
        int *flag = p->flag4;
        int ul=0, vl=0, wl=0;
        if(var==1) { flag = p->flag1; ul = p->ulast; }
        if(var==2) { flag = p->flag2; vl = p->vlast; }
        if(var==3) { flag = p->flag3; wl = p->wlast; }

        const int sI = p->jmax*p->kmax, sJ = p->kmax;
        const vector<signed char> &mk = *mkind;
        matrix_diag &M = a->M;

        auto fold = [&](double &c, int q, int n)
        {
            if(c!=0.0 && mk[q]>=0 && mk[q]!=3)
            {
                rhsvec.V[n] -= c*f.V[q];
                c = 0.0;
            }
        };

        const vector<double> *ed = (var>=1 && var<=3 && !edge[var-1].empty()) ? &edge[var-1] : nullptr;

        int n=0;
        for(int i=0; i<p->knox-ul; ++i)
        for(int j=0; j<p->knoy-vl; ++j)
        for(int k=0; k<p->knoz-wl; ++k)
        {
            const int q = cell_index(p,i,j,k);
            if(flag[q]<=0)
            continue;
            if(ed!=nullptr && !std::isnan((*ed)[q]))
            {
                const double v = (*ed)[q];
                M.p[n] = 1.0;
                M.n[n] = M.s[n] = M.w[n] = M.e[n] = M.t[n] = M.b[n] = 0.0;
                rhsvec.V[n] = v;
                f.V[q] = v;
                ++n;
                continue;
            }
            fold(M.n[n],q+sI,n);
            fold(M.s[n],q-sI,n);
            if(p->j_dir==1)
            {
            fold(M.w[n],q+sJ,n);
            fold(M.e[n],q-sJ,n);
            }
            fold(M.t[n],q+1,n);
            fold(M.b[n],q-1,n);
            ++n;
        }

        in->start(p,a,pgc,f,rhsvec,var);
    }
    void startf(lexer *p, ghostcell *pgc, field &f, vec &r, matrix_diag &M, int var) override { in->startf(p,pgc,f,r,M,var); }
    void startF(lexer *p, ghostcell *pgc, double *f, vec &r, matrix_diag &M, int var) override { in->startF(p,pgc,f,r,M,var); }
    void startV(lexer *p, ghostcell *pgc, double *f, vec &r, matrix_diag &M, int var) override { in->startV(p,pgc,f,r,M,var); }
    void startM(lexer *p, ghostcell *pgc, double *x, double *r, double *M, int var) override { in->startM(p,pgc,x,r,M,var); }

private:
    solver *in;
    const vector<signed char> *mkind;
    const vector<double> *edge;
};

}

cfd_amr_patch::~cfd_amr_patch()
{
}

// --------------------------------------------------------------------- scope
bool cfd_amr::scope(lexer *p, ghostcell *pgc)
{
    if(p->G1<=0 || p->A10!=6)
    return false;

    const char *why = nullptr;

    if(!(p->N40==2 || p->N40==3 || p->N40==5 || p->N40==6))
    why = "N 40 2, 3, 5 or 6 (SSP Runge-Kutta with the level set in the stages, or one step with one or two projections)";
    else if(p->N40==6 && p->G7!=0)
    why = "the one-step scheme with two projections N 40 6 with G 7 0 (subcycling with it is not built yet; N 40 5 subcycles)";
    else if((p->N40==5 || p->N40==6) && (p->H10!=0 || p->C10!=0))
    why = "the one-step schemes N 40 5, 6 without heat or concentration (H 10, C 10)";
    else if(p->F80!=0 || p->F300!=0)
    why = "the level set (F 30) or single phase flow, no VOF (F 80) or multiphase (F 300)";
    else if(!(p->T10==0 || p->T10==1 || p->T10==2 || p->T10==21 || p->T10==22 || p->T10==31 || p->T10==33))
    why = "laminar flow, a RANS model (T 10 1, 2, 21, 22) or LES (T 10 31, 33)";
    else if((p->T10==31 || p->T10==33) && p->T21!=0)
    why = "LES with the filter of the grid (T 21 0)";
    else if(p->W30!=0 || p->W90!=0)
    why = "no compressibility W 30 or rheology W 90 (the air compressibility W 32 works, with G 7 0 and G 7 1)";
    else if(p->H10!=0 && p->C10!=0)
    why = "heat or concentration, not both (H 10, C 10)";
    else if((p->H10!=0 && p->H10!=3) || (p->C10!=0 && p->C10!=3))
    why = "heat and concentration with SSP-RK3, H 10 3, C 10 3 (the refinement transports them in flux form on all grids)";
    else if(p->H10>0 && !(p->H15==0 || p->H15==1 || p->H15==4))
    why = "the heat convection H 15 0, 1 or 4 (a conservative face flux)";
    else if(p->C10>0 && !(p->C15==0 || p->C15==1 || p->C15==4))
    why = "the concentration convection C 15 0, 1 or 4 (a conservative face flux), no S 12";
    else if(p->C10>0 && p->S12>=1)
    why = "the concentration convection C 15 0, 1 or 4 (a conservative face flux), no S 12";
    else if(p->H10>0 && p->H3!=1)
    why = "heat with the material tables, H 3 1";
    else if((p->H10>0 || p->C10>0) && (p->B200!=0 || p->D20>2))
    why = "heat and concentration without porous structures (B 200 0), with the diffusion D 20 0, 1 or 2";
    else if((p->S10!=0 || p->Q10!=0) && cpm_why(p)!=nullptr)
    why = cpm_why(p);
    else if(p->E10>0)
    why = "no DEM particles (E 10; momentum_forcing holds the particle forcing of level 0 in a static member)";
    else if(p->X10>1 || p->Z10!=0 || p->Z30!=0)
    why = "floating bodies X 10 0 or 1, no structures (Z 10, Z 30)";
    else if(p->Z20!=0 && p->G7!=0)
    why = "rod trees (Z 20) with G 7 0 (their forces on the patches are not built for the subcycling G 7 1 yet)";
    else if(p->X320>0 && p->G7!=0)
    why = "nets (X 320) with G 7 0 (their forces on the patches are not built for the subcycling G 7 1 yet)";
    else if(p->B200!=0 && p->B200!=1)
    why = "porous structures B 200 1 (no vegetation B 200 2)";
    else if((p->solidread!=0 || p->toporead!=0) && p->G505!=0)
    why = "solids and topography with direct forcing (G 505 0)";
    else if(p->D30<1 || p->D30>3)
    why = "the pressure projection D 30 1-3";
    else if(!(p->B30>=0 && p->B30<=4))
    why = "the pressure reference B 30 0-4";
    else if(!(p->D10==0 || p->D10==1 || p->D10==2 || p->D10==3 || p->D10==4 || p->D10==5 || p->D10==6 || p->D10==7 || p->D10==8
            || p->D10==60 || (p->D10>=10 && p->D10<=16)))
    why = "convection D 10 0-8, 10-16 or 60";
    else if(p->F30>0 && !((p->F35>=1 && p->F35<=8) || (p->F35>=10 && p->F35<=16)))
    why = "level-set convection F 35 1-8 or 10-16";
    else if(!(p->D20==0 || p->D20==1 || p->D20==2 || (p->D20==3 && p->j_dir==1)))
    why = "diffusion D 20 0, 1, 2 (3 in 3D)";
    else if(p->F30>0 && p->F40!=3)
    why = "the reinitialisation F 40 3";
    else if(p->mz>1 || p->periodic3>0)
    why = "no partition in z (M 10 with the vertical not split) and no periodic boundary in z (periodic in x and y: C 21, C 22)";

    int bad = (why!=nullptr) ? 1 : 0;
    bad = pgc->globalimax(bad);

    if(bad)
    {
        // asked twice with CPM (driver logic_cfd, the sediment of level 0): told once
        static bool told = false;
        if(p->mpirank==0 && !told)
        cout<<"CFD AMR (G 1 "<<p->G1<<"): needs "<<(why ? why : "a supported set-up")<<"; running without mesh refinement"<<endl;
        told = true;
        return false;
    }
    return true;
}

// --------------------------------------------------------------------- nets
//  The nets (X 320 and coral.txt) and the fish of X 340 take the fluid velocity of level 0 (under a patch
//  the restricted one), where their forces on the water are spread to the faces around every point
//  (momentum_sink, into Fext, Gext, Hext, which the momentum of the next stage takes).  The patches get the same forces at their faces:
//  without them the fluid of a patch did not feel the net, and level 0 under it takes the
//  velocities of the patch.  The kernel of a knot: that of the cells of the finest level that
//  reaches well around the knot, with its coarser levels (reefamr3d::kernel_level), on that level
//  and on the finer ones; the coarser levels keep their own kernel, on faces that are covered.
//  The force of a knot is then on the leaf faces once, wherever the net lies in the patches:
//  inside one, across a patch edge, next to one or outside (the kernel of level 0 on all levels).
void cfd_amr::net_forces()
{
    for(int id=0; id<npat; ++id)
    {
        lexer *pp = CP(id)->pp;
        fdm *fa = CP(id)->a;
        const size_t n = size_t(pp->imax)*pp->jmax*pp->kmax;
        const int L = CP(id)->lev;
        int fmax = 1;
        for(int d=0; d<3; ++d)
        fmax = MAX(fmax,ratio(L,d));
        
        const std::function<void(const double*,int*)> width = [&](const double *x, int *f)
        {
            const int lk = CP(id)->shadow ? L : kernel_level(x);
            for(int d=0; d<3; ++d)
            f[d] = (lk>L) ? 1 : ratio(L-lk,d);
        };

        std::fill(fa->Fext.V, fa->Fext.V + n, 0.0);
        std::fill(fa->Gext.V, fa->Gext.V + n, 0.0);
        std::fill(fa->Hext.V, fa->Hext.V + n, 0.0);

        cfd_amr_scope ps(pgc0,fa,a0);
        momentum_sink::cfd_patch(pp,fa,fmax,width);
    }
}

// --------------------------------------------------------------------- rod trees
//  The rod trees (Z 20) live on level 0 (momentum_forcing, coral_rodtree_link::start_cfd): sampled
//  there, loaded, their reaction spread to the faces of level 0, advanced in the final stage.  With
//  the refinement every point takes the velocity of the patch whose leaf cells hold it (the level of
//  kernel_level, as the kernel of the nets), sampled before the momentum of level 0 (the velocity of
//  the patch at the start of the stage; level 0 samples its own after its momentum).  After the
//  momentum of level 0 the reaction it evaluated goes to the faces of the patches (Fext, Gext, Hext)
//  with the kernel of net_forces, so the momentum of the patches in the same stage takes it.
void cfd_amr::rod_sample()
{
    coral_rodtree_link *rc = mom0->rodtrees();
    if(rc==nullptr)
    return;

    rc->amr_sample_begin();

    for(int id=0; id<npat; ++id)
    {
        if(CP(id)->shadow)
        continue;

        lexer *pp = CP(id)->pp;
        const int L = CP(id)->lev;
        double lo[3], hi[3];
        for(int d=0; d<3; ++d)
        {
            lo[d] = node(L,d,CP(id)->lo[d]);
            hi[d] = node(L,d,CP(id)->hi[d]+1);
        }

        const std::function<bool(const double*)> mine = [&](const double *x)
        {
            for(int d=0; d<3; ++d)
            if((d!=1 || pp->j_dir==1) && (x[d]<lo[d] || x[d]>=hi[d]))
            return false;
            return kernel_level(x)==L;
        };

        cfd_amr_scope ps(pgc0,CP(id)->a,a0);
        rc->amr_sample(pp,CP(id)->a,mine);
    }
}

void cfd_amr::rod_forces()
{
    coral_rodtree_link *rc = mom0->rodtrees();
    if(rc==nullptr)
    return;

    for(int id=0; id<npat; ++id)
    {
        lexer *pp = CP(id)->pp;
        fdm *fa = CP(id)->a;
        const int L = CP(id)->lev;

        // net_forces zeroes the external forces of the patches before the momentum of level 0
        if(!momentum_sink::any())
        {
        const size_t n = size_t(pp->imax)*pp->jmax*pp->kmax;
        std::fill(fa->Fext.V, fa->Fext.V + n, 0.0);
        std::fill(fa->Gext.V, fa->Gext.V + n, 0.0);
        std::fill(fa->Hext.V, fa->Hext.V + n, 0.0);
        }

        const std::function<void(const double*,int*)> width = [&](const double *x, int *f)
        {
            const int lk = CP(id)->shadow ? L : kernel_level(x);
            for(int d=0; d<3; ++d)
            f[d] = (lk>L) ? 1 : ratio(L-lk,d);
        };

        cfd_amr_scope ps(pgc0,fa,a0);
        rc->amr_spread(pp,fa,width);
    }
}

cfd_amr_scope::cfd_amr_scope(ghostcell *gg, fdm *a, fdm *a0) : g(gg), back(a0)
{
    oldc = g->set_comms(false);
    oldl = g->set_local(true);
    g->fdm_update(a);
}

cfd_amr_scope::~cfd_amr_scope()
{
    g->fdm_update(back);
    g->set_comms(oldc);
    g->set_local(oldl);
}

// --------------------------------------------------------------------- set-up
cfd_amr::cfd_amr(lexer *p, fdm *a, ghostcell *pgc, momentum *pmom, pressure *ppress, poisson *ppois, ioflow *pflow, vrans *pvrans,
                 fsi *pfsi, initialize *pini, turbulence *pturb, sixdof *p6dof) : reefamr3d(p,pgc), p0(p), a0(a), pois0(ppois), pflow0(pflow), pvrans0(pvrans),
                 pfsi0(pfsi), pini0(pini)
{
    // RANS and solids on the patches
    pturb0 = pturb;
    turb = (p->T10==1 || p->T10==2 || p->T10==21 || p->T10==22) && dynamic_cast<rans_io*>(pturb)!=nullptr ? 1 : 0;
    les = (p->T10==31 || p->T10==33) ? 1 : 0;
    solids = (p->solidread!=0 || p->toporead!=0) ? 1 : 0;
    geom_setup(p);

    // floating bodies: moved on level 0, the hull and its forcing on every grid
    b6 = (p->X10==1) ? dynamic_cast<sixdof_cfd*>(p6dof) : nullptr;
    bodies = (b6!=nullptr && b6->objects()>0) ? 1 : 0;

    // F 69 with subcycling: what the corrections of the levels left (cfd_amr_lvc.cpp; with bodies: lvc_vt)
    lvc_restl.assign(maxlev+1,0.0);
    if(p->F69>0 && p->G7==1 && !bodies)
    lvc_ckid = ckpt_registry::add_raw(p,lvc_restl.data(),(long long)lvc_restl.size(),false);

    // rod trees (Z 20): sampled and forced on the patches as well (rod_sample, rod_forces)
    rods = (p->Z20>0) ? 1 : 0;

    mom0 = dynamic_cast<momentum_rk*>(pmom);
    press0 = dynamic_cast<pjm_corr*>(ppress);

    if(mom0==nullptr || press0==nullptr)
    {
        if(p->mpirank==0)
        cout<<"CFD AMR: needs momentum_rk and pjm_corr"<<endl;
        MPI_Abort(MPI_COMM_WORLD,-3110);
    }

    gcval_phi = 51;
    if(p->F50==2) gcval_phi = 52;
    if(p->F50==3) gcval_phi = 53;
    if(p->F50==4) gcval_phi = 54;

    // heat or concentration: transported by the refinement on all grids (cfd_amr_scalar.cpp)
    scal = (p->H10>0) ? 1 : (p->C10>0 ? 2 : 0);
    if(scal)
    {
        sc_conv = (scal==1) ? p->H15 : p->C15;
        sc_diff = (p->D20==1) ? 1 : (p->D20>=2 ? 2 : 0);
        sc_sig = (scal==1) ? p->sigT : 1.0;
    }

    // the registry of the patch state (cfd_amr_fields.cpp)
    register_fields();

    // subcycling (G 7 1): the stage times
    sub = (p->G7==1) ? 1 : 0;

    // the relaxation zones of the wave generation and the beach on the patches
    relax_setup(p,pgc);

    // the pressure reference (B 30)
    b30 = p->B30;

    // the loads of the bodies on the finest grid at each hull triangle.  G 7 1: the finest level
    // advances the bodies with them.  G 7 0: level 0 advances them, with the loads of the patches
    // (those of its restricted pressure: the drag of a towed box 13 % below that of the uniform grid
    // of the finest cells).  The coupling is stabilised with an artificial added mass
    // (sixdof_obj::cfd_added_mass; X 197 1 by itself, driver_logic_cfd): with the loads of the patches alone the
    // stage-to-stage oscillation of the loads of a light body grew, with G 7 0 in heave (decay,
    // density 500, validation 51), with G 7 1 in pitch (a box 0.25 x 0.12 of density 500 heeled
    // 10 degrees: stopped after 0.11 s; two boxes 4 cm apart in heave: the vertical force changed
    // by 166 N from one finest step to the next after 1 s, validation 54)
    // the fluid-momentum coupling (X 198) fits the body to the predicted velocity of the patches of
    // the finest level, with subcycling (G 7 1, cfd_amr_sub.cpp); without it the levels share the
    // stages and level 0 advances the body before the patches predict: the added-mass stabilisation
    // instead
    if(bodies && p0->X198>0 && sub==0)
    {
        if(p0->mpirank==0)
        cout<<"!!! X 198 (fluid-momentum coupling) with the mesh refinement needs the subcycling (G 7 1): the added mass X 197 instead"<<endl;
        
        p0->X198 = 0;
    }
    
    if(bodies)
    for(int nb=0; nb<b6->objects(); ++nb)
    {
        b6->object(nb)->amr_loads = this;
        // the one-step scheme (N 40 5): the loads of p(n) carry the reaction to the last two steps of
        // the body, an added mass with the acceleration of the last step alone makes the coupling grow (a
        // ship in shallow water, half the displaced fluid); none as on a uniform grid, X 197 as given
        b6->object(nb)->set_cfd_added_mass(p0->X198>0 ? 0.0 : MAX(p0->X197,0.0));
    }
    th_end.assign(maxlev+1,0.0);
    if(mom0->amr_stages()==3)
    {
        tin[0]=0.0; tin[1]=1.0; tin[2]=0.5;
        tout[0]=1.0; tout[1]=0.5; tout[2]=1.0;
    }
    else
    {
        tin[0]=0.0; tin[1]=1.0; tin[2]=1.0;
        tout[0]=1.0; tout[1]=1.0; tout[2]=1.0;
    }

    // G 40: the units placed for the load of the ranks (the level-1 patches with the shadows of
    // level 0; G 40 2: the test of it, small pieces placed anew at every regrid; G 40 3: the
    // level-1 boxes cut at the rank boxes of level 0 and left on their rank, moved only to lower
    // the heaviest rank, reefamr3d::place_units)
    // (periodic boundaries: the shadows take the level-0 cells across a periodic edge from the other
    // end, reefamr3d::wrap0)
    place = (p->G40>=1) ? (p->G40>=3 ? 3 : p->G40) : 0;
    // G 41: the work of a patch cell in the placement (0: measured, from 1 until the first measurement)
    wpatch = (p->G41>0.0) ? p->G41 : 1.0;

    // the refinement zone of the floating bodies (G 12 r, G 13 L a): regrids every G 2 steps, the
    // layout kept while it covers the zone with at most 50 % more tiles (as NHFLOW and FNPF)
    bzone = (bodies && p->G12>0) ? 1 : 0;
    if(bzone)
    lazy = 1.5;

    // the hierarchy: static boxes G 15, adaptive with the flags G 24-26 (and the body zone G 12) of the
    // initial level 0
    adapt = (p->G24>0.0 || p->G25>0 || p->G26>0.0 || bzone || (p->G27>0.0 && p->S10==1 && p->Q10>=1)) ? 1 : 0;
    if(adapt)
    {
        setup_base(p,pgc);
        vector<vector<unsigned char>> seed;
        flags(seed,true);
        setup(p,pgc,&seed);
    }
    else
    setup(p,pgc);

    hierarchy(true);
}

// after the setup or a regrid
void cfd_amr::hierarchy(bool first)
{
    lexer *p = p0;
    ghostcell *pgc = pgc0;

    // the patches have no inflow or outflow (the wave generation stays on level 0)
    int io = 0;
    for(int qi=0; qi<npat; ++qi)
    for(int n=0; n<P[qi]->pp->gcb4_count; ++n)
    {
        const int g = P[qi]->pp->gcb4[n][4];
        if(g==1 || g==2 || g==6 || g==7 || g==8 || patch_bc(g))
        ++io;
    }
    io = pgc->globalimax(io);
    if(io>0)
    {
        if(p->mpirank==0)
        cout<<"CFD AMR: a refined region (G 15, G 24-26) reaches an inflow or outflow boundary or a patch boundary condition (B 440-442); keep the boxes away from them"<<endl;
        MPI_Abort(MPI_COMM_WORLD,-3111);
    }

    int np = (int)GP.size();
    if(p->mpirank==0)
    {
        if(first)
        cout<<"CFD AMR: "<<maxlev<<" refined levels, "<<np<<" patches";
        else
        cout<<"CFD AMR: regrid at step "<<p->count<<": "<<np<<" patches";
        for(int l=1; l<=maxlev; ++l)
        {
            long cells = 0;
            for(int g : glev[l])
            cells += (long)(GP[g].hi[0]-GP[g].lo[0]+1)*(GP[g].hi[1]-GP[g].lo[1]+1)*(GP[g].hi[2]-GP[g].lo[2]+1);
            cout<<"; level "<<l<<": "<<glev[l].size()<<" patches, "<<cells<<" cells";
        }
        cout<<endl;
    }

    // the load of the ranks: level-0 cells and patch cells (G 7 1: a cell of level l takes 2^l steps;
    // without G 40 the patches lie on the rank of the level-0 cells below them); max / mean over the
    // ranks
    if(nranks>1)
    {
        double w[2] = {double(p->knox)*p->knoy*p->knoz, 0.0};
        for(int qi=0; qi<npat; ++qi)
        w[1] += load_w(P[qi]->lev)*double(P[qi]->n[0])*P[qi]->n[1]*P[qi]->n[2];
        double wmax[2], wsum[2];
        const double wt[1] = {w[0]+w[1]};
        double tmax, tsum;
        MPI_Allreduce(w,wmax,2,MPI_DOUBLE,MPI_MAX,reef3d_comm());
        MPI_Allreduce(w,wsum,2,MPI_DOUBLE,MPI_SUM,reef3d_comm());
        MPI_Allreduce(wt,&tmax,1,MPI_DOUBLE,MPI_MAX,reef3d_comm());
        MPI_Allreduce(wt,&tsum,1,MPI_DOUBLE,MPI_SUM,reef3d_comm());
        if(p->mpirank==0)
        {
            const std::streamsize pr = cout.precision();
            cout<<"CFD AMR: load max/mean over "<<nranks<<" ranks: cells "<<setprecision(3)<<tmax/(tsum/nranks)
                <<" (level 0 "<<wmax[0]/(wsum[0]/nranks)<<", patches "<<(wsum[1]>0.0 ? wmax[1]/(wsum[1]/nranks) : 0.0)<<")"<<endl;
            cout.precision(pr);
        }

        load_cuts(p,tmax/(tsum/nranks));
    }

    sync_x_ok = false;

    // kinds of the cells around the patches
    for(int id=0; id<npat; ++id)
    {
        cfd_amr_patch *c = CP(id);
        c->mkind.assign(c->pp->imax*c->pp->jmax*c->pp->kmax,-1);
        for(const r3fill &f : c->fill)
        c->mkind[cell_index(c->pp,f.d[0],f.d[1],f.d[2])] = (signed char)f.kind;
    }

    pr_setup();

    // G 40: the up plans of the shadows (the faces at the edges of the level-1 patches)
    sh_plans();

    // heat, concentration: the work fields and the flux registers
    if(scal)
    sc_alloc();

    // subcycling: the state of the grids that are the coarser level of a patch
    if(sub)
    {
        if(maxlev>=1 && ts0==nullptr)
        ts0 = new cfd_amr_tlev(p,tl_types());
        for(int id=0; id<(int)P.size(); ++id)
        if(P[id]->lev<maxlev && CP(id)->ts==nullptr)
        CP(id)->ts = new cfd_amr_tlev(CP(id)->pp,tl_types());
    }
}

// DIVEMesh does not know the refined boxes: with the patches on the ranks of the level-0 cells below them (G 40 0) its cuts
// left nearly all of them on one of 2 ranks (a breaking wave in a flume: 1.25 times faster than one rank, 1.6 times with
// the cut through the box). Where the load is uneven and the ranks lie one after the other in x, the cuts in x that share
// level 0 and the patches evenly, for control.txt; at the start, as long as the boxes stay where they are
void cfd_amr::load_cuts(lexer *p, double uneven)
{
    if(cuts_done || place || uneven<1.15)
    return;

    cuts_done = true;

    std::vector<double> w(size_t(gn0[0]),0.0);

    for(int i=0; i<p->knox; ++i)
    w[size_t(i+p->origin_i)] += double(p->knoy)*p->knoz;

    for(int q=0; q<npat; ++q)
    {
        const r3patch *c = P[q];
        const int R = ratio(c->lev,0);

        for(int I=c->lo[0]; I<=c->hi[0]; ++I)
        w[size_t(I/R)] += load_w(c->lev)*double(c->n[1])*c->n[2];
    }

    MPI_Allreduce(MPI_IN_PLACE,w.data(),int(w.size()),MPI_DOUBLE,MPI_SUM,reef3d_comm());

    int ny0 = p->knoy==gn0[1] ? 1 : 0, one = 0;
    MPI_Allreduce(&ny0,&one,1,MPI_INT,MPI_MIN,reef3d_comm());

    if(p->mpirank!=0 || one==0 || gn0[0]<4*nranks)
    return;

    double total = 0.0;
    for(double v : w)
    total += v;

    std::vector<int> cut;
    double sum = 0.0, most = 0.0, part = 0.0;

    for(int i=0; i<gn0[0]; ++i)
    {
        // the cut in front of column i where the sum is closest to the share
        if((int)cut.size()<nranks-1 && sum+0.5*w[size_t(i)]>=total*double(cut.size()+1)/double(nranks) && i>0)
        {
        cut.push_back(i);
        most = MAX(most,part);
        part = 0.0;
        }

        sum += w[size_t(i)];
        part += w[size_t(i)];
    }
    most = MAX(most,part);

    if((int)cut.size()!=nranks-1 || most*double(nranks)/total>0.9*uneven)
    return;

    const std::streamsize pr = cout.precision();
    cout<<"CFD AMR: an even load (max/mean "<<setprecision(3)<<most*double(nranks)/total<<") with these lines in control.txt of DIVEMesh:  M 20 4;  M 30 "
        <<nranks<<" 1 1;  M 31";
    for(int c : cut)
    cout<<" "<<c;
    cout<<endl;
    cout.precision(pr);
}

cfd_amr::~cfd_amr()
{
    for(cfd_amr_lmg &M : lmg)
    delete M.mg;
    delete zones0;
    delete ppid0;
    sc_free();
    delete smat;
    if(lvc_ckid!=0)
    ckpt_registry::remove(lvc_ckid);

    if(bodies)
    for(int nb=0; nb<b6->objects(); ++nb)
    b6->object(nb)->amr_loads = nullptr;
}

bool cfd_amr::finest_grid(double x, double y, double z, lexer *&q, fdm *&a) const
{
    turbulence *t = nullptr;
    return finest_grid(x,y,z,q,a,t);
}

bool cfd_amr::finest_grid(double x, double y, double z, lexer *&q, fdm *&a, turbulence *&t) const
{
    const int id = finest_id(x,y,z);
    if(id<0)
    return false;
    const cfd_amr_patch *c = static_cast<const cfd_amr_patch*>(P[id]);
    q = c->pp;
    a = c->a;
    t = c->pturb;
    return true;
}

int cfd_amr::finest_level(double x, double y, double z) const
{
    const int id = finest_id(x,y,z);
    return (id<0) ? 0 : P[id]->lev;
}

int cfd_amr::finest_id(double x, double y, double z) const
{
    // a patch whose interior holds the point and whose cells within two cells of it are its own,
    // copies of a patch of the same level (on this rank or another one) or the boundary: not
    // prolonged from the coarser level (a patch edge to the coarser level).  Without G 40 the
    // patches lie on the rank of the level-0 cells below them, so the point's rank holds them;
    // with G 40 the rank of the finest grid evaluates the point (amr_cfd_mine)
    auto cell = [](const double *N, int n, double v) -> int
    {
        if(v<N[marge] || v>=N[n+marge])
        return -1;
        int lo = 0, hi = n-1;
        while(lo<hi)
        {
            const int m = (lo+hi+1)/2;
            if(N[m+marge]<=v)
            lo = m;
            else
            hi = m-1;
        }
        return lo;
    };

    for(int l=maxlev; l>=1; --l)
    for(int id : lev[l])
    {
        const cfd_amr_patch *c = static_cast<const cfd_amr_patch*>(P[id]);
        lexer *pp = c->pp;
        const int i = cell(pp->XN,pp->knox,x);
        const int j = (pp->j_dir==1) ? cell(pp->YN,pp->knoy,y) : 0;
        const int k = cell(pp->ZN,pp->knoz,z);
        if(i<0 || j<0 || k<0)
        continue;

        const int jw = (pp->j_dir==1) ? 2 : 0;
        bool ok = true;
        for(int ii=i-2; ii<=i+2 && ok; ++ii)
        for(int jj=j-jw; jj<=j+jw && ok; ++jj)
        for(int kk=k-2; kk<=k+2 && ok; ++kk)
        if(c->mkind[cell_index(pp,ii,jj,kk)]==1)
        ok = false;
        if(!ok)
        continue;

        return id;
    }
    return -1;
}

namespace
{
// the cell arrays of a patch lexer (build_lexer, flagini); the lexer has no destructor for them
void free_lexer_cells(lexer *q)
{
    int **ia[] = {&q->flag1,&q->flag2,&q->flag3,&q->flag4,&q->flag5,&q->flagsf1,&q->flagsf2,&q->flagsf3,&q->flagsf4,
                  &q->IO,&q->DF,&q->DF1,&q->DF2,&q->DF3,&q->DFF};
    for(int **a : ia)
    {
        delete [] *a;
        *a = nullptr;
    }
    delete [] q->flag_solid;
    delete [] q->flag_topo;
    q->flag_solid = q->flag_topo = nullptr;
    q->geometry_free();     // the horizontal geometry layer of build_lexer

    // the grid and the slices of build_lexer and gridspacing (the boundary lists are left: their
    // sizes change after build_lexer)
    double **da[] = {&q->XN,&q->YN,&q->ZN,&q->XP,&q->YP,&q->ZP,&q->DXN,&q->DYN,&q->DZN,&q->DXP,&q->DYP,&q->DZP,
                     &q->ZSN,&q->ZSP,&q->solidbed,&q->topobed,&q->geobed,&q->bed,&q->depth,&q->WL,&q->data};
    for(double **a : da)
    {
        delete [] *a;
        *a = nullptr;
    }
    int **sa[] = {&q->wet,&q->wet_n,&q->deep,&q->flagslice1,&q->flagslice2,&q->flagslice4,&q->IOSL};
    for(int **a : sa)
    {
        delete [] *a;
        *a = nullptr;
    }
}
}

// a patch of an old hierarchy (regrid): its objects, fields and the cell arrays of its lexer (the
// boundary lists and slices of the lexer are left)
void cfd_amr::free_patch(cfd_amr_patch *c)
{
    if(pic!=nullptr)
    pic->drop(c);

    delete c->ts;
    for(field4 *f : c->kv)
    delete f;
    c->kv.clear();
    for(field4 *f : c->kc7)
    delete f;
    c->kc7.clear();
    delete c->mg;

    // heat, concentration: the work fields (the WENO tables of the patch lexer)
    if(c->sc!=nullptr)
    {
        sc_release(*c->sc);
        delete c->sc;
        c->sc = nullptr;
    }

    // the objects of patch_objects (the base classes have virtual destructors)
    for(force *f : c->forces)
    delete f;
    c->forces.clear();
    delete c->pmom;
    delete c->ppid;
    delete c->p6dof;
    delete c->ppress;
    delete c->ppois;
    delete c->preini;
    delete c->psolv;
    delete c->psolv_in;
    delete c->ppoissonsolv;
    delete c->pheat;
    delete c->pconc;
    delete c->pturb;
    delete c->pturbdisc;
    delete c->pturbdiff;
    delete c->pBC;
    delete c->pflow;
    delete c->pvrans;
    delete c->pdiff;
    delete c->pconvec;
    delete c->pfsfdisc;

    delete c->a;
    free_lexer_cells(c->pp);
    delete c->pp;
    delete c;
}

r3patch* cfd_amr::patch_new()
{
    return new cfd_amr_patch;
}

// the objects of a CFD step on the patch, as driver::logic_cfd builds them for level 0
void cfd_amr::patch_objects(r3patch *rp)
{
    cfd_amr_patch *c = static_cast<cfd_amr_patch*>(rp);
    lexer *pp = c->pp;

    // the patch takes no volume correction of its own (level 0 does it over the whole domain), and
    // no pressure reference of its own (cfd_amr::reference over all grids; B 30 3, the atmosphere
    // at the top boundary, is a boundary condition and stays)
    pp->F46 = 0;
    pp->B30 = (b30==3) ? 3 : 0;

    // the fields of fdm the patch objects use (the others unallocated: VOF, VRANS without porous
    // structures, the wall distance without a RANS model, output and initialisation fields)
    unsigned lean = FDM_LEAN_FI|FDM_LEAN_TEST|FDM_LEAN_CONC|FDM_LEAN_VOF|FDM_LEAN_NODE;
    if(pp->B200==0)
    lean |= FDM_LEAN_POR;
    if(!turb)
    lean |= FDM_LEAN_WALLD;
    c->a = new fdm(pp,lean);
    cfd_amr_scope ps(pgc0,c->a,a0);
    ghostcell *pgc = pgc0;
    fdm *a = c->a;

    pgc->sizeM_update(pp,a);

    // no solids: direct forcing flags
    for(int n=0; n<pp->imax*pp->jmax*pp->kmax; ++n)
    {
        pp->DF[n] = 1;
        pp->DF1[n] = pp->DF2[n] = pp->DF3[n] = 1;
    }
    pp->gcdf1_count = pp->gcdf2_count = pp->gcdf3_count = pp->gcdf4_count = 0;

    // cells around the patch: fill kind (-1 interior)
    c->mkind.assign(pp->imax*pp->jmax*pp->kmax,-1);

    // convection (the schemes of level 0: the widest stencil, hcds6 and the WENO schemes, reaches 3
    // cells, the margin of the patch)
    if(pp->D10==0)
    c->pconvec = new convection_void(pp);
    if(pp->D10==1)
    c->pconvec = new fou(pp);
    if(pp->D10==2)
    c->pconvec = new cds2(pp);
    if(pp->D10==3)
    c->pconvec = new quick(pp);
    if(pp->D10==6)
    c->pconvec = new cds4(pp);
    if(pp->D10==7)
    c->pconvec = new weno3_flux(pp);
    if(pp->D10==8)
    c->pconvec = new weno3_hj(pp);
    if(pp->D10==60)
    c->pconvec = new hcds6(pp);
    if(pp->D10>=10 && pp->D10<=16)
    c->pconvec = new hires(pp,pp->D10);
    if(pp->D10==4)
    {
        weno_flux_nug *w = new weno_flux_nug(pp);
        w->set_weno_weights(pp->D12,pp->D13);
        c->pconvec = w;
    }
    if(pp->D10==5)
    {
        weno_hj_nug *w = new weno_hj_nug(pp);
        w->set_weno_weights(pp->D12,pp->D13);
        c->pconvec = w;
    }

    // level-set convection
    if(pp->F35==1)
    c->pfsfdisc = new fou(pp);
    if(pp->F35==4)
    {
        weno_flux_nug *w = new weno_flux_nug(pp);
        w->set_weno_weights(pp->F37,pp->F38);
        c->pfsfdisc = w;
    }
    if(pp->F35==5)
    {
        weno_hj_df_nug *w = new weno_hj_df_nug(pp);
        w->set_weno_weights(pp->F37,pp->F38);
        c->pfsfdisc = w;
    }
    if(pp->F35==2)
    c->pfsfdisc = new cds2_alt(pp);
    if(pp->F35==3)
    c->pfsfdisc = new quick(pp);
    if(pp->F35==6)
    c->pfsfdisc = new cds4(pp);
    if(pp->F35==7)
    c->pfsfdisc = new weno3_flux(pp);
    if(pp->F35==8)
    c->pfsfdisc = new weno3_hj(pp);
    if(pp->F35>=10 && pp->F35<=16)
    c->pfsfdisc = new hires(pp,pp->F35);
    if(c->pfsfdisc==nullptr)
    c->pfsfdisc = new fou(pp);

    // the one-step schemes (N 40 5, 6): the Godunov convection of the momentum and the level set on
    // the patches as on level 0 (driver::logic_cfd); with the schemes of D 10 and F 35 the one stage
    // would be a forward Euler step of WENO
    if(pp->N40==5 || pp->N40==6)
    {
        delete c->pconvec;
        c->pconvec = new godunov(pp);
        // N 63 1, 2, 3: the level set with the scheme of F 35, as on level 0
        if(pp->N63==0)
        {
        delete c->pfsfdisc;
        c->pfsfdisc = new godunov(pp);
        }
    }

    // diffusion
    if(pp->D20==0)
    c->pdiff = new diff_void;
    if(pp->D20==1 && pp->j_dir==1)
    c->pdiff = new ediff2(pp);
    if(pp->D20==1 && pp->j_dir==0)
    c->pdiff = new ediff2_2D(pp);
    if(pp->D20==2 && pp->j_dir==1)
    c->pdiff = new idiff2_FS(pp);
    if(pp->D20==2 && pp->j_dir==0)
    c->pdiff = new idiff2_FS_2D(pp);
    if(pp->D20==3 && pp->j_dir==1)
    c->pdiff = new idiff2_CN(pp);

    if(pp->j_dir==0)
    c->psolv_in = new bicgstab_ijk_2D(pp,a,pgc);
    else
    c->psolv_in = new bicgstab_ijk(pp,a,pgc);
    c->psolv = new amr_dsolver(c->psolv_in,&c->mkind,c->edge);
    c->ppoissonsolv = new solver_void(pp,a,pgc);

    // heat, concentration: the objects hold the scalar of the patch (its density and viscosity in
    // momentum_rk, pjm_corr, poisson_pcorr); the refinement transports it (cfd_amr_scalar.cpp)
    heat *hdum = nullptr;
    if(scal==1)
    c->pheat = new heat_RK3(pp,a,pgc,hdum);
    else
    c->pheat = new heat_void(pp,a,pgc);
    if(scal==2)
    c->pconc = new concentration_RK3(pp,a,pgc);
    else
    c->pconc = new concentration_void(pp,a,pgc);

    // turbulence: the model of level 0, its convection (T 12) and diffusion
    if(turb && (pp->T10==1 || pp->T10==21))
    c->pturb = new kepsilon_IM1(pp,a,pgc);
    else if(turb && (pp->T10==2 || pp->T10==22))
    c->pturb = new komega_IM1(pp,a,pgc);
    else if(les && pp->T10==31)
    c->pturb = new LES_smagorinsky(pp,a);
    else if(les && pp->T10==33)
    c->pturb = new LES_WALE(pp,a);
    else
    c->pturb = new kepsilon_void(pp,a,pgc);

    if(pp->T12==1)
    c->pturbdisc = new ifou(pp);
    else if(pp->T12==5 || pp->T12==55)
    c->pturbdisc = new iweno_hj_df_nug(pp);
    else
    c->pturbdisc = new convection_void(pp);

    if(turb && pp->D20>0)
    c->pturbdiff = new idiff2(pp);
    else
    c->pturbdiff = new diff_void;

    c->ppress = new pjm_corr(pp,a,pgc,c->pheat,c->pconc);
    c->ppois = new poisson_pcorr(pp,c->pheat,c->pconc);

    c->preini = new reini_RK3(pp,1);
    c->pBC = new patchBC_void(pp);
    c->pflow = new ioflow_v(pp,pgc,c->pBC);
    // porous structures (B 200 1): the zones of level 0 on the cells of the patch (its resolution)
    if(pp->B200==1)
    c->pvrans = new vrans_f(pp,pgc);
    else
    c->pvrans = new vrans_v(pp,pgc);

    c->pmom = new momentum_rk(pp,a,pgc,c->pconvec,c->pfsfdisc,c->pdiff,c->ppress,c->ppois,c->pturb,c->psolv,c->ppoissonsolv,
                              c->pflow,c->pheat,c->pconc,c->preini,pfsi0);

    if(bodies && !c->shadow)
    c->p6dof = new cfd_amr_6dof(pp,b6);

    if(pp->F81==1 && pp->F41==2)
    {
        c->ppid = new field4(pp);
        std::fill(c->ppid->V,c->ppid->V+(size_t)pp->imax*pp->jmax*pp->kmax,-2.0);
    }

    // the forces on the solids (P 81): the force objects of the patch (cfd_amr_force.cpp)
    if(!c->shadow)
    force_objects(c);
}

// --------------------------------------------------------------------- fills
double cfd_amr::cell_slope(field &f, int g, const int *s, int d, int mode)
{
    if(mode==2 || rr[d]==1)
    return 0.0;

    int a[3] = {s[0],s[1],s[2]}, b[3] = {s[0],s[1],s[2]};
    a[d] -= 1;
    b[d] += 1;
    const double c0 = f(s[0],s[1],s[2]);
    const double dl = c0 - f(a[0],a[1],a[2]);
    const double dr = f(b[0],b[1],b[2]) - c0;

    if(mode==0)
    return 0.5*(dl+dr);

    // MC limiter
    if(dl*dr<=0.0)
    return 0.0;
    const double sg = dl>0.0 ? 1.0 : -1.0;
    return sg*MIN(MIN(2.0*fabs(dl),2.0*fabs(dr)),0.5*fabs(dl+dr));
}

// value of a cell (or the face of the cell in direction type) of level l from the parent cell s of
// grid g, the child at offset o
double cfd_amr::prolong(const fspec &F, int g, const int *s, const int *o)
{
    return prolong_f(F.f(g),F.type,F.mode,g,s,o);
}

double cfd_amr::prolong_f(field &f, int type, int mode, int g, const int *s, const int *o)
{
    if(type==CELL)
    {
        double v = f(s[0],s[1],s[2]);
        for(int d=0; d<3; ++d)
        v += cell_slope(f,g,s,d,mode)*(o[d]==0 ? -0.25 : 0.25);
        return v;
    }

    const int d0 = type;

    // the coarse face value of cell c, linear in the transverse directions
    auto T = [&](const int *cc)
    {
        double v = f(cc[0],cc[1],cc[2]);
        for(int t=0; t<3; ++t)
        if(t!=d0)
        v += cell_slope(f,g,cc,t,mode)*(o[t]==0 ? -0.25 : 0.25);
        return v;
    };

    if(rr[d0]==2 && o[d0]==0)
    {
        int sm[3] = {s[0],s[1],s[2]};
        sm[d0] -= 1;
        return 0.5*(T(sm) + T(s));
    }
    return T(s);
}

void cfd_amr::fill(int l, vector<fspec> &fs, bool siblings_only, int maxdepth)
{
    const int nv = (int)fs.size();

    // G 40: the coarser level of the level-1 patches, their shadows, from level 0
    if(place && l==1 && !siblings_only)
    {
        amr_phase<PR_NPART> sh_(prc,PR_SHADOW);
        sh_fill_down(fs);
    }

    // the fields of the grids, resolved once per fill (the field functions of fs are evaluated for
    // the grids they are asked for, as before, but once each)
    const int ng = (int)P.size()+1;
    vector<field*> src((size_t)nv*ng,nullptr), dst((size_t)nv*ng,nullptr);
    auto S = [&](int m, int g) -> field&
    {
        field *&q = src[(size_t)m*ng+g+1];
        if(q==nullptr)
        q = &fs[m].f(g);
        return *q;
    };
    auto D = [&](int m, int id) -> field&
    {
        field *&q = dst[(size_t)m*ng+id+1];
        if(q==nullptr)
        q = &(fs[m].fd ? fs[m].fd : fs[m].f)(id);
        return *q;
    };

    // the values through the arrays of the fields: the index of the source cell once per item for
    // all fields, the neighbours of the slopes by their strides (prolong_f and cell_slope took the
    // three indices of every cell they read, per field and direction).  The same terms in the same
    // order as prolong_f: the same values
    const int r0 = rr[0], r1 = rr[1], r2 = rr[2];
    auto slope = [](const double *V, long q, long st, int mode, int r) -> double
    {
        if(mode==2 || r==1)
        return 0.0;
        const double c0 = V[q];
        const double dl = c0 - V[q-st];
        const double dr = V[q+st] - c0;
        if(mode==0)
        return 0.5*(dl+dr);
        if(dl*dr<=0.0)
        return 0.0;
        const double sg = dl>0.0 ? 1.0 : -1.0;
        return sg*MIN(MIN(2.0*fabs(dl),2.0*fabs(dr)),0.5*fabs(dl+dr));
    };

    fill_run(l,nv,
             [&](int kind, int g, const int *s, const int *o, double *v)
             {
                 const lexer *q = glex(g);
                 const long qs = cell_index(q,s[0],s[1],s[2]);
                 if(kind==0)
                 {
                     for(int m=0; m<nv; ++m)
                     v[m] = S(m,g).V[qs];
                     return;
                 }
                 const long st[3] = {(long)q->jmax*q->kmax, (long)q->kmax, 1};
                 const int rd[3] = {r0,r1,r2};
                 for(int m=0; m<nv; ++m)
                 {
                     const double *V = S(m,g).V;
                     const int mode = fs[m].mode, d0 = fs[m].type;
                     if(d0==CELL)
                     {
                         double w = V[qs];
                         for(int d=0; d<3; ++d)
                         w += slope(V,qs,st[d],mode,rd[d])*(o[d]==0 ? -0.25 : 0.25);
                         v[m] = w;
                         continue;
                     }
                     // the coarse face value of cell c, linear in the transverse directions
                     auto T = [&](long c)
                     {
                         double w = V[c];
                         for(int t=0; t<3; ++t)
                         if(t!=d0)
                         w += slope(V,c,st[t],mode,rd[t])*(o[t]==0 ? -0.25 : 0.25);
                         return w;
                     };
                     v[m] = (rd[d0]==2 && o[d0]==0) ? 0.5*(T(qs-st[d0]) + T(qs)) : T(qs);
                 }
             },
             [&](r3patch *c, int id, const r3fill &f, const double *v)
             {
                 const long qd = cell_index(c->pp,f.d[0],f.d[1],f.d[2]);
                 for(int m=0; m<nv; ++m)
                 D(m,id).V[qd] = v[m];
             },
             maxdepth,siblings_only);
}

void cfd_amr::fill_all(vector<fspec> &fs, int maxdepth)
{
    for(int l=1; l<=maxlev; ++l)
    fill(l,fs,false,maxdepth);
}

//  The fills of the solver vectors.  The projection fills its vectors some ten times per iteration
//  (the halos of the operator, the corrections, the overlaps); fill walks the fill lists of the
//  patches for each, with the field functions, the three slopes of a prolongation and the cell
//  indices per item, and sends all the cells around the patches of another rank (three deep) where
//  the operator reads the next cell only.  Here per level, siblings_only and maxdepth a plan from
//  those lists: the copies and prolongations as pairs of array indices, the items sent only those of
//  the cells up to maxdepth (the receiving rank tells the serving one which, once).  The values are
//  those of fill (injection: the value of the parent, + 0.0 as the slopes of prolong_f add).  The
//  plans are made anew after new fill lists (plan_gen, every rebuild of the hierarchy); making one
//  is collective, as the fill is.
cfd_amr::cfill_plan& cfd_amr::cfp_get(int l, bool sib, int maxdepth)
{
    if(cfp_gen!=plan_gen)
    {
        cfp.clear();
        cfp_gen = plan_gen;
    }
    for(cfill_plan &C : cfp)
    if(C.l==l && C.sib==sib && C.maxdepth==maxdepth)
    return C;

    cfp.emplace_back();
    cfill_plan &C = cfp.back();
    C.l = l;
    C.sib = sib;
    C.maxdepth = maxdepth;

    vector<int> slot(P.size()+1,-1);
    auto gslot = [&](int g) -> int
    {
        int &s = slot[g+1];
        if(s<0)
        {
            s = (int)C.grids.size();
            C.grids.push_back(g);
        }
        return s;
    };

    r3xplan &X = xp[l];
    vector<char> need(X.nrecv,0);
    vector<int> rslot;                  // the remote entries: the slot of fill
    for(int id : lev[l])
    {
        const r3patch *c = P[id];
        lexer *q = c->pp;
        for(const r3fill &f : c->fill)
        {
            if(f.kind==3 || f.depth>maxdepth || (sib && f.kind==1))
            continue;
            const int d = cell_index(q,f.d[0],f.d[1],f.d[2]);
            if(f.kind==2)
            {
                C.rg.push_back(gslot(id));
                C.rq.push_back(d);
                rslot.push_back(f.slot);
                need[f.slot] = 1;
                continue;
            }
            C.dg.push_back(gslot(id));
            C.dq.push_back(d);
            C.sg.push_back(gslot(f.g));
            C.sq.push_back(cell_index(glex(f.g),f.s[0],f.s[1],f.s[2]));
            C.pz.push_back(f.kind==1 && (f.o[0]!=0 || f.o[1]!=0 || f.o[2]!=0) ? 1 : 0);
        }
    }

    if(nranks>1)
    {
        // the serving rank learns which of its items are needed
        vector<char> sneed(X.nsend+1,0);
        MPI_Alltoallv(need.empty()?nullptr:need.data(),X.rcnt.data(),X.rdsp.data(),MPI_CHAR,
                      sneed.data(),X.scnt.data(),X.sdsp.data(),MPI_CHAR,reef3d_comm());

        C.scnt.assign(nranks,0);
        C.rcnt.assign(nranks,0);
        C.sdsp.assign(nranks,0);
        C.rdsp.assign(nranks,0);
        for(int r=0; r<nranks; ++r)
        {
            for(int m=X.sdsp[r]; m<X.sdsp[r]+X.scnt[r]; ++m)
            if(sneed[m])
            {
                const r3serve &S = X.serve[m];
                C.vg.push_back(gslot(S.g));
                C.vq.push_back(cell_index(glex(S.g),S.s[0],S.s[1],S.s[2]));
                ++C.scnt[r];
            }
            for(int m=X.rdsp[r]; m<X.rdsp[r]+X.rcnt[r]; ++m)
            C.rcnt[r] += need[m];
            if(r>0)
            {
                C.sdsp[r] = C.sdsp[r-1]+C.scnt[r-1];
                C.rdsp[r] = C.rdsp[r-1]+C.rcnt[r-1];
            }
        }
        C.nsend = (int)C.vg.size();
        C.nrecv = C.rdsp[nranks-1]+C.rcnt[nranks-1];

        // the slots of fill (X) -> the items received here (in the order of X per rank)
        vector<int> remap(X.nrecv,-1);
        int n = 0;
        for(int m=0; m<X.nrecv; ++m)
        if(need[m])
        remap[m] = n++;
        for(int &s : rslot)
        s = remap[s];
        C.rs = rslot;
    }

    return C;
}

void cfd_amr::fill_cells(int l, int nv, const std::function<double*(int,int)> &ptr, bool sib, int maxdepth, bool sh1)
{
    // G 40: the coarser level of the level-1 patches, their shadows, from level 0 (as fill)
    if(place && l==1 && !sib)
    {
        amr_phase<PR_NPART> sh_(prc,PR_SHADOW);
        const int ng = (int)P.size()+1;
        vector<double*> tab((size_t)nv*ng,nullptr);
        auto F = [&](int m, int g) -> double*
        {
            double *&t = tab[(size_t)m*ng+g+1];
            if(t==nullptr)
            t = ptr(m,g);
            return t;
        };
        cplan_run(sh1 ? sh_down1 : sh_down,nv,F,F,false);
    }

    cfill_plan &C = cfp_get(l,sib,maxdepth);
    const int ng = (int)C.grids.size();
    cfp_tab.resize((size_t)nv*ng);
    for(int m=0; m<nv; ++m)
    for(int s=0; s<ng; ++s)
    cfp_tab[(size_t)m*ng+s] = ptr(m,C.grids[s]);
    double *const *T = cfp_tab.data();

    if(nranks>1)
    {
        C.sbuf.resize((size_t)C.nsend*nv+1);
        C.rbuf.resize((size_t)C.nrecv*nv+1);
        for(int q=0; q<C.nsend; ++q)
        for(int m=0; m<nv; ++m)
        C.sbuf[(size_t)q*nv+m] = T[(size_t)m*ng+C.vg[q]][C.vq[q]];

        vector<int> sc(nranks), sd(nranks), rc(nranks), rd(nranks);
        for(int r=0; r<nranks; ++r)
        {
            sc[r] = C.scnt[r]*nv; sd[r] = C.sdsp[r]*nv;
            rc[r] = C.rcnt[r]*nv; rd[r] = C.rdsp[r]*nv;
        }
        xchg(C.sbuf.data(),sc.data(),sd.data(),C.rbuf.data(),rc.data(),rd.data());
    }

    const size_t nl = C.dq.size();
    for(int m=0; m<nv; ++m)
    {
        double *const *Tm = T+(size_t)m*ng;
        for(size_t n=0; n<nl; ++n)
        {
            const double v = Tm[C.sg[n]][C.sq[n]];
            Tm[C.dg[n]][C.dq[n]] = C.pz[n] ? v+0.0 : v;
        }
        const size_t nr = C.rq.size();
        for(size_t n=0; n<nr; ++n)
        Tm[C.rg[n]][C.rq[n]] = C.rbuf[(size_t)C.rs[n]*nv+m];
    }
}

// density and viscosity of the cells around patch id from its level set (as fluid_update_fsf, with
// the local interface width)
void cfd_amr::margin_rovisc(int id)
{
    cfd_amr_patch *c = CP(id);
    lexer *pp = c->pp;
    fdm *a = c->a;

    for(const r3fill &f : c->fill)
    {
        if(f.kind==3)
        continue;
        const int i=f.d[0], j=f.d[1], k=f.d[2];
        // the width from the nearest cell whose neighbours are in the field (the outermost ghost
        // layer has no neighbour outside)
        const int m = pp->margin;
        const int iw = std::min(std::max(i,1-m),pp->knox+m-2);
        const int jw = pp->j_dir==1 ? std::min(std::max(j,1-m),pp->knoy+m-2) : j;
        const int kw = std::min(std::max(k,1-m),pp->knoz+m-2);
        const double H = heaviside(a->phi(i,j,k),interface_width(pp,a->phi,iw,jw,kw));
        const double sv = sval(id,i,j,k);
        a->ro(i,j,k) = rmix(pp,H,sv);
        a->visc(i,j,k) = vmix(pp,H,sv);
    }
}

void cfd_amr::bc_state(int id)
{
    cfd_amr_patch *c = CP(id);
    lexer *pp = c->pp;
    fdm *fa = c->a;
    cfd_amr_scope ps(pgc0,fa,a0);

    bc_grid(id,AF_BCSTATE);

    if(turb)
    c->pturb->gcupdate(pp,fa,pgc0);
}

// --------------------------------------------------------------------- restriction
// cells and faces of the grids of level l-1 under the patches of level l: the mean of the children
void cfd_amr::restrict_level(int l, const vector<std::function<field&(int)>> &cells, const vector<std::function<field&(int)>> &faces)
{
    const double wc = 1.0/double(rr[0]*rr[1]*rr[2]);

    for(int id : lev[l])
    {
        cfd_amr_patch *c = CP(id);

        for(const r3patch::pblock &B : c->par)
        {
            int og[3];
            goff(B.g,og);

            // the fields of the patch and of the parent grid, once per block (they were asked for
            // per cell), the children of a cell by their strides: the same sums in the same order
            const size_t nc = cells.size();
            vector<const double*> csrc(nc);
            vector<double*> cdst(nc);
            for(size_t m=0; m<nc; ++m)
            {
                csrc[m] = cells[m](id).V;
                cdst[m] = cells[m](B.g).V;
            }
            field *fsrc[3] = {nullptr,nullptr,nullptr}, *fdst[3] = {nullptr,nullptr,nullptr};
            for(int d0=0; d0<3; ++d0)
            if(rr[d0]==2 && !(faces.size()<3 && d0>=(int)faces.size()))
            {
                fsrc[d0] = &faces[d0](id);
                fdst[d0] = &faces[d0](B.g);
            }
            const lexer *qf = c->pp, *qc = glex(B.g);
            const long sf0 = (long)qf->jmax*qf->kmax, sf1 = qf->kmax;

            int P[3];
            for(P[0]=B.lo[0]; P[0]<=B.hi[0]; ++P[0])
            for(P[1]=B.lo[1]; P[1]<=B.hi[1]; ++P[1])
            for(P[2]=B.lo[2]; P[2]<=B.hi[2]; ++P[2])
            {
                const int pl[3] = {P[0]-og[0], P[1]-og[1], P[2]-og[2]};
                int f0[3];
                for(int d=0; d<3; ++d)
                f0[d] = P[d]*rr[d] - c->lo[d];

                if(nc>0)
                {
                    const long qf0 = cell_index(qf,f0[0],f0[1],f0[2]);
                    const long qp = cell_index(qc,pl[0],pl[1],pl[2]);
                    for(size_t m=0; m<nc; ++m)
                    {
                        const double *src = csrc[m];
                        double s = 0.0;
                        for(int a=0; a<rr[0]; ++a)
                        for(int b=0; b<rr[1]; ++b)
                        for(int e=0; e<rr[2]; ++e)
                        s += src[qf0 + a*sf0 + b*sf1 + e];
                        cdst[m][qp] = wc*s;
                    }
                }

                for(int d0=0; d0<3; ++d0)
                {
                    if(rr[d0]!=2 || (faces.size()<3 && d0>=(int)faces.size()))
                    continue;
                    field &src = *fsrc[d0];
                    field &dst = *fdst[d0];
                    const int nt = (rr[0]*rr[1]*rr[2])/2;

                    // the + face (index P) from the children at the high side, the - face (index
                    // P-1) from the children at the low side (their low face: index f0-1)
                    for(int side=0; side<2; ++side)
                    {
                        double s = 0.0;
                        int ff[3];
                        for(int a=0; a<rr[0]; ++a)
                        for(int b=0; b<rr[1]; ++b)
                        for(int e=0; e<rr[2]; ++e)
                        {
                            const int o[3] = {a,b,e};
                            if(o[d0]!=0)
                            continue;
                            for(int d=0; d<3; ++d)
                            ff[d] = f0[d]+o[d];
                            ff[d0] = (side==0) ? f0[d0]+1 : f0[d0]-1;
                            s += src(ff[0],ff[1],ff[2]);
                        }
                        int dl[3] = {pl[0],pl[1],pl[2]};
                        if(side==1)
                        dl[d0] -= 1;
                        dst(dl[0],dl[1],dl[2]) = s/double(nt);

                        // the - face at the low edge of the parent's grid belongs to the grid of
                        // the cell below it (its + face): the coarse leaf cell there takes its
                        // flux from that grid (the copies between the patches of a level go from
                        // the owner to the cells around the other patch)
                        if(side==1 && dl[d0]<0 && !(place && l==1))
                        {
                            int G[3] = {P[0],P[1],P[2]};
                            G[d0] -= 1;
                            int go = -2, lo[3];
                            if(l-1==0)
                            {
                                go = -1;
                                for(int d=0; d<3; ++d)
                                {
                                    lo[d] = G[d]-org[d];
                                    if(lo[d]<0 || lo[d]>=kn0[d])
                                    go = -2;
                                }
                            }
                            else
                            for(int g : lev[l-1])
                            {
                                r3patch *q = this->P[g];
                                if(G[0]>=q->lo[0] && G[0]<=q->hi[0] && G[1]>=q->lo[1] && G[1]<=q->hi[1] && G[2]>=q->lo[2] && G[2]<=q->hi[2])
                                {
                                    go = g;
                                    for(int d=0; d<3; ++d)
                                    lo[d] = G[d]-q->lo[d];
                                    break;
                                }
                            }
                            if(go>=-1 && go!=B.g)
                            faces[d0](go)(lo[0],lo[1],lo[2]) = s/double(nt);
                        }
                    }
                }
            }
        }
    }

    // G 40: the shadows give the restriction to the ranks that hold the level-0 cells
    if(place && l==1)
    {
        sh_run(pu_cell,cells,false);
        for(int d=0; d<3 && d<(int)faces.size(); ++d)
        if(rr[d]==2)
        {
            vector<std::function<field&(int)>> f(1,faces[d]);
            sh_run(pu_face[d],f,false);
        }
    }
}

// --------------------------------------------------------------------- initialisation
// the patches from the initialised level 0: geometry fields of initialize, then velocities, level
// set, pressure prolonged into the patch and its surrounding cells, density and viscosity
// the turbulence model on the patches of level l (the cells around them filled)
void cfd_amr::turb_step(int l)
{
    for(int id : lev[l])
    {
        cfd_amr_patch *c = CP(id);
        cfd_amr_scope ps(pgc0,c->a,a0);
        c->pturb->start(c->a,c->pp,c->pturbdisc,c->pturbdiff,c->psolv,pgc0,c->pflow,c->pvrans);
        if(patch_relax_turb(id))
        pgc0->start4(c->pp,c->a->eddyv,24);
    }
}

// --------------------------------------------------------------------- state fields
field& cfd_amr::kfield(int g, int m)
{
    rans_io *r = dynamic_cast<rans_io*>(g<0 ? pturb0 : CP(g)->pturb);
    return (m==0) ? r->kin : (m==1 ? r->eps : r->eddyv0);
}

// the fields of patch id before its data: initialize, ioflow, the porous structures; no solids or
// bodies
void cfd_amr::patch_fields_ini(int id)
{
    lexer *p = p0;
    ghostcell *pgc = pgc0;
    cfd_amr_patch *c = CP(id);
    lexer *pp = c->pp;
    cfd_amr_scope ps(pgc,c->a,a0);
    const double psi = pp->psi, psi0 = pp->psi0;
    pini0->start(c->a,pp,pgc);
    c->pflow->ini(pp,c->a,pgc);
    pp->psi = psi;      // (initialize sets it)
    pp->psi0 = psi0;
    if(turb)
    c->pturb->ini(pp,c->a,pgc);
    if(solids)
    {
        pp->solidread = p->solidread;
        pp->toporead = p->toporead;
        pp->topoforcing = p->topoforcing;
    }

    // no porous media, solids or bodies: also in the cells around the patch (initialize sets
    // the interior; PORVAL at the patch edge reads the cell outside)
    const int na = pp->imax*pp->jmax*pp->kmax;
    for(int n=0; n<na; ++n)
    {
        c->a->porosity.V[n] = 1.0;
        c->a->fb.V[n] = 1.0;
        c->a->topo.V[n] = 1.0;
        c->a->solid.V[n] = 1.0e8;
    }

    // porous structures (B 200 1): porosity, d50 and the resistance coefficients of every cell of
    // the patch arrays from the zones at the cell positions (the cells around the patch as well:
    // PORVAL, CPOR and the resistance at the faces of the patch edge read them; they do not change)
    if(pp->B200==1)
    static_cast<vrans_f*>(c->pvrans)->initialize_patch(pp,c->a);

    pp->maxlength = p->maxlength;
    pp->xcoormax = p->xcoormax; pp->xcoormin = p->xcoormin;
    pp->ycoormax = p->ycoormax; pp->ycoormin = p->ycoormin;
    pp->zcoormax = p->zcoormax; pp->zcoormin = p->zcoormin;
    pp->phimean = p->phimean;
    pp->count = p->count;
}

void cfd_amr::ini(lexer *p, fdm *a, ghostcell *pgc)
{
    // the time step of level 0 leaves the printout of umax, vmax, wmax to velmax
    p0->amr_cfd = 1;

    // the solids of level 0 with the exact distance, as the patches take it (cfd_amr_geom.cpp): one surface of
    // a solid on all levels
    if(solids)
    level0_geometry(pgc);

    for(int id=0; id<npat; ++id)
    patch_fields_ini(id);

    // interior of every patch from its parent, level by level (the state of the registry, with the
    // geometry: solid, topo, wall distance)
    vector<fspec> fs = specs(AF_STATE);

    // G 40: the shadows of the level-1 patches (their porosity: level 0 is initialised now)
    if(place)
    {
        sh_fill_down(fs);
        vector<std::function<field&(int)>> por;
        por.push_back([this](int g) -> field& { return gfd(g)->porosity; });
        sh_down_f(por);
    }

    for(int l=1; l<=maxlev; ++l)
    {
        for(int id : lev[l])
        {
            cfd_amr_patch *c = CP(id);
            for(const r3patch::pblock &B : c->par)
            {
                int og[3];
                goff(B.g,og);
                int I[3];
                for(I[0]=c->lo[0]; I[0]<=c->hi[0]; ++I[0])
                for(I[1]=c->lo[1]; I[1]<=c->hi[1]; ++I[1])
                for(I[2]=c->lo[2]; I[2]<=c->hi[2]; ++I[2])
                {
                    int Pg[3], s[3], o[3];
                    bool in = true;
                    for(int d=0; d<3; ++d)
                    {
                        Pg[d] = floor_div(I[d],rr[d]);
                        o[d] = I[d]-Pg[d]*rr[d];
                        s[d] = Pg[d]-og[d];
                        if(Pg[d]<B.lo[d] || Pg[d]>B.hi[d])
                        in = false;
                    }
                    if(!in)
                    continue;
                    for(auto &F : fs)
                    F.f(id)(I[0]-c->lo[0],I[1]-c->lo[1],I[2]-c->lo[2]) = prolong(F,B.g,s,o);
                }
            }
        }

        // the solids and the topography at the resolution of the patches
        for(int id : lev[l])
        patch_geometry(id);

        fill(l,fs);

        // the boundary values: the cells outside the domain are the neighbours of the slopes of
        // the prolongation into the next level
        for(int id : lev[l])
        bc_state(id);
    }

    // density, viscosity; boundary values
    for(int id=0; id<npat; ++id)
    {
        cfd_amr_patch *c = CP(id);
        lexer *pp = c->pp;
        fdm *fa = c->a;
        cfd_amr_scope ps(pgc,fa,a0);

        for(int i=0; i<pp->knox; ++i)
        for(int j=0; j<pp->knoy; ++j)
        for(int k=0; k<pp->knoz; ++k)
        {
            const double H = heaviside(fa->phi(i,j,k),interface_width(pp,fa->phi,i,j,k));
            const double sv = sval(id,i,j,k);
            fa->ro(i,j,k) = rmix(pp,H,sv);
            fa->visc(i,j,k) = vmix(pp,H,sv);
        }
        margin_rovisc(id);

        bc_grid(id,AF_BCINI);

        c->ppress->ini(pp,fa,pgc);

        // solids and topography: the direct forcing fields and flags of the patch (DF: the cells in a solid
        // or the bed, which the implicit diffusion of D 22 1 does not couple to; level 0 sets them in
        // momentum_forcing, the patches force by amr_solid_forcing)
        if(solids)
        {
        pgc->solid_forcing_flag_update(pp,fa);
        pgc->solid_forcing_ini(pp,fa);
        }
        if(bodies)
        c->p6dof->body(pp,fa,pgc);
        if(turb)
        {
            c->pturb->gcupdate(pp,fa,pgc);
            // the old time level of kin, eps (IM1: the time term) from the initial state, as
            // level 0 at the end of driver_ini_cfd
            c->pturb->ktimesave(pp,fa,pgc);
            c->pturb->etimesave(pp,fa,pgc);
        }
    }

    timestep(p,a,pgc);

    // G 7 1: the loads of the bodies for their first stage, on the finest grid
    if(bodies && sub)
    body_loads(0,p->simtime,false);

    // the top and the bottom of a refined region should stay out of the interface band (the
    // patches across the free surface at their sides are fine): hint at the start
    {
        double zb = 1.0e20;
        for(const cfd_amr_cf &F : cf)
        if(F.d==2 && fabs(CP(F.pid)->a->phi.V[F.qf])<1.5*p->psi)
        zb = MIN(zb,CP(F.pid)->pp->ZP[F.fi[2]+marge]);
        zb = pgc->globalmin(zb);
        if(p->mpirank==0 && zb<1.0e19)
        cout<<"CFD AMR: the free surface is close to the top or the bottom of a refined box (z = "<<zb
            <<"); keep them more than the interface thickness ("<<p->psi<<") plus the wave amplitude away from it"<<endl;
    }

    // CPM (S 10 1, Q 10 1): its grid over the boxes G 15, the parcels seeded there, the bed onto the grids
    if(p->S10==1 && p->Q10>=1)
    cpm_setup(p,a,pgc);

    // the output of the patches at the start (printer_CFD has written level 0)
    print(p,pgc,true);
}

// --------------------------------------------------------------------- time step
// the step size of the finest level (all levels step together): the criterion of ietimestep on
// every patch, the minimum with level 0 (N 57: the band criterion of every patch and the stability
// limit of its air beyond the band, as on level 0)
void cfd_amr::timestep(lexer *p, fdm *a, ghostcell *pgc)
{
    double cu = 1.0e10;
    // N 54: the gravity-wave limit of the patches (the acceleration term is without gravity)
    double dtg = 1.0e10;
    // N 57 (with the level set), as cfd_airband_dt.h on level 0: the criterion of every patch with the
    // velocities of its water and of a band of N 57 of its cells into the air; its air beyond the band
    // with the stability limit N 58 / max(|u|/dx + |v|/dy + |w|/dz). dta: the step that air allows on
    // all patches
    const bool airband = (p->N57>0.0 && p->F30>0);
    double dta = 1.0e10;

    // A patch made at the last regrid has not taken a step: its acceleration terms are zero, and its
    // criterion was that of the velocity alone (a step up to twice too large after a regrid with all
    // patches of the finest level new).  It takes the largest terms of the patches that have stepped,
    // and when there are none (all patches new) those of the step before.
    // (New is a patch that has not stepped, not one with terms of zero: with N 54 they are zero without a source, and
    // the terms of the first 10 steps, in which the forcing of bodies and solids counts, stayed for the whole run)
    {
        double acc[4] = {0.0,0.0,0.0,0.0};
        for(int id=0; id<npat; ++id)
        if(CP(id)->stepped)
        {
            acc[3] = 1.0;
            fdm *fa = CP(id)->a;
            acc[0] = MAX(acc[0],fabs(fa->maxF));
            acc[1] = MAX(acc[1],fabs(fa->maxG));
            acc[2] = MAX(acc[2],fabs(fa->maxH));
        }
        MPI_Allreduce(MPI_IN_PLACE,acc,4,MPI_DOUBLE,MPI_MAX,reef3d_comm());
        if(acc[3]>0.0)
        for(int d=0; d<3; ++d)
        ts_acc[d] = acc[d];
    }

    for(int id=0; id<npat; ++id)
    {
        cfd_amr_patch *c = CP(id);
        lexer *pp = c->pp;
        fdm *fa = c->a;
        if(!c->stepped)
        {
            fa->maxF = ts_acc[0];
            fa->maxG = ts_acc[1];
            fa->maxH = ts_acc[2];
        }
        double umax=0.0, vmax=0.0, wmax=0.0;
        double cp = 1.0e10;

        // the velocities of the patch and of the layer of cells around it (filled from the coarser
        // level or a sibling: what can enter the patch within a step)
        const int jl = (pp->j_dir==1) ? 1 : 0;
        for(int i=-1; i<=pp->knox; ++i)
        for(int j=-jl; j<pp->knoy+jl; ++j)
        for(int k=-1; k<=pp->knoz; ++k)
        {
            const int q = cell_index(pp,i,j,k);
            const double au = (pp->flag1[q]>0) ? fabs(fa->u(i,j,k)) : 0.0;
            const double av = (pp->flag2[q]>0) ? fabs(fa->v(i,j,k)) : 0.0;
            const double aw = (pp->flag3[q]>0) ? fabs(fa->w(i,j,k)) : 0.0;
            if(!airband)
            {
            umax = MAX(umax,au);
            vmax = MAX(vmax,av);
            wmax = MAX(wmax,aw);
            }
            else
            {
                // N 57: a face counts when its level set (the mean of its two cells) is above -N 57 dx
                const double ph = fa->phi(i,j,k);
                if(0.5*(ph+fa->phi(i+1,j,k)) > -p->N57*pp->DXP[i+marge])
                umax = MAX(umax,au);
                if(pp->j_dir==1 && 0.5*(ph+fa->phi(i,j+1,k)) > -p->N57*pp->DYP[j+marge])
                vmax = MAX(vmax,av);
                if(0.5*(ph+fa->phi(i,j,k+1)) > -p->N57*pp->DZP[k+marge])
                wmax = MAX(wmax,aw);
            }
        }


        // the bodies (X 10), as on level 0: the water has their speed only once they have touched it
        umax = MAX(umax,p->ufbmax);
        vmax = MAX(vmax,p->vfbmax);
        wmax = MAX(wmax,p->wfbmax);

        const double mF = MAX3(fa->maxF,fa->maxG,fa->maxH);
        double vel = sqrt(umax*umax + vmax*vmax + wmax*wmax);

        // the first step (from rest): the velocity a fall over the height of the domain gives (the
        // flow starts from a pressure jump, which the finer grids feel within the first step)
        if(p->count==0)
        vel = MAX(vel,sqrt(2.0*sqrt(p->W20*p->W20+p->W21*p->W21+p->W22*p->W22)*(p->zcoormax-p->zcoormin)));

        double dxg = 1.0e10, rate = 0.0;
        for(int i=0; i<pp->knox; ++i)
        for(int j=0; j<pp->knoy; ++j)
        for(int k=0; k<pp->knoz; ++k)
        {
            if(pp->flag4[cell_index(pp,i,j,k)]<=0)
            continue;
            const double dx = MIN3(pp->DXN[i+marge],pp->DYN[j+marge],pp->DZN[k+marge]);

            // N 57: a cell of the air beyond the band, with the velocities of its faces
            if(airband)
            {
                const double dl = MIN3(pp->DXN[i+marge],(pp->j_dir==1) ? pp->DYN[j+marge] : 1.0e10,pp->DZN[k+marge]);
                if(fa->phi(i,j,k) <= -p->N57*dl)
                {
                    const double uc = MAX(fabs(fa->u(i,j,k)),fabs(fa->u(i-1,j,k)));
                    const double vc = (pp->j_dir==1) ? MAX(fabs(fa->v(i,j,k)),fabs(fa->v(i,j-1,k))) : 0.0;
                    const double wc = MAX(fabs(fa->w(i,j,k)),fabs(fa->w(i,j,k-1)));
                    // N 65 1: the reach of the semi-Lagrangian departure point per direction (cfd_airband_dt.h)
                    if(p->N65>0)
                    rate = MAX(rate,MAX3(uc/pp->DXN[i+marge],((pp->j_dir==1) ? vc/pp->DYN[j+marge] : 0.0),wc/pp->DZN[k+marge]));
                    else
                    rate = MAX(rate,uc/pp->DXN[i+marge] + ((pp->j_dir==1) ? vc/pp->DYN[j+marge] : 0.0) + wc/pp->DZN[k+marge]);
                }
            }
            dxg = MIN(dxg,(pp->j_dir==1) ? dx : MIN(pp->DXN[i+marge],pp->DZN[k+marge]));
            if(p->N50==2)
            {
                cp = MIN(cp,2.0/(umax/pp->DXN[i+marge] + sqrt(4.0*fabs(fa->maxF)/pp->DXN[i+marge])));
                cp = MIN(cp,2.0/(wmax/pp->DZN[k+marge] + sqrt(4.0*fabs(fa->maxH)/pp->DZN[k+marge])));
                if(pp->j_dir==1)
                cp = MIN(cp,2.0/(vmax/pp->DYN[j+marge] + sqrt(4.0*fabs(fa->maxG)/pp->DYN[j+marge])));
            }
            else
            cp = MIN(cp,2.0/(vel/dx + sqrt(4.0*fabs(mF)/dx)));
        }

        // subcycling: the patch takes 2^l steps per step of level 0
        if(sub)
        cp *= double(1<<c->lev);
        cu = MIN(cu,cp);

        if(airband)
        {
        if(rate>1.0e-20)
        dta = MIN(dta,((p->N65>0) ? cfd_sl_reach : p->N58)/rate*(sub ? double(1<<c->lev) : 1.0));
        }

        if(p->N54>0.0)
        dtg = MIN(dtg,cfd_gravitywave_dt(p->N54,p->W20,p->W21,p->W22,dxg)*(sub ? double(1<<c->lev) : 1.0));

        fa->maxF = fa->maxG = fa->maxH = 0.0;
        c->stepped = true;
    }

    double g = -cu;
    MPI_Allreduce(MPI_IN_PLACE,&g,1,MPI_DOUBLE,MPI_MAX,reef3d_comm());
    cu = -g;
    if(p->N54>0.0)
    MPI_Allreduce(MPI_IN_PLACE,&dtg,1,MPI_DOUBLE,MPI_MIN,reef3d_comm());
    if(airband)
    {
    MPI_Allreduce(MPI_IN_PLACE,&dta,1,MPI_DOUBLE,MPI_MIN,reef3d_comm());
    }

    p->dt = MIN(p->dt,p->N47*cu);
    p->dt = MIN(p->dt,dtg);
    p->dt = MIN(p->dt,dta);

    for(auto q : P)
    {
        q->pp->dt = p->dt;
        q->pp->dt_old = p->dt_old;
    }

    velmax(p);
}

// the largest |u|, |v|, |w| of the step over the finest grid everywhere: the faces of the cells of
// level 0 and of the patches that no finer patch covers (the leaf cells), over all ranks.  Printed
// every P 12 steps in place of the level-0 values of the time step (etimestep, ietimestep,
// fixtimestep); umax, vmax, wmax of lexer (the maxlog, the stop at N 61) take them as well
void cfd_amr::velmax(lexer *p)
{
    double vm[3] = {0.0,0.0,0.0};

    auto grid = [&](lexer *q, fdm *f, int lv, const int *o)
    {
        int I[3];
        for(int i=0; i<q->knox; ++i)
        for(int j=0; j<q->knoy; ++j)
        for(int k=0; k<q->knoz; ++k)
        {
            I[0] = i+o[0]; I[1] = j+o[1]; I[2] = k+o[2];
            if(covered(lv,I))
            continue;

            int n = cell_index(q,i,j,k);
            if(q->flag1[n]>0)
            vm[0] = MAX(vm[0],fabs(f->u(i,j,k)));
            n = cell_index(q,i-1,j,k);
            if(q->flag1[n]>0)
            vm[0] = MAX(vm[0],fabs(f->u(i-1,j,k)));

            if(q->j_dir==1)
            {
            n = cell_index(q,i,j,k);
            if(q->flag2[n]>0)
            vm[1] = MAX(vm[1],fabs(f->v(i,j,k)));
            n = cell_index(q,i,j-1,k);
            if(q->flag2[n]>0)
            vm[1] = MAX(vm[1],fabs(f->v(i,j-1,k)));
            }

            n = cell_index(q,i,j,k);
            if(q->flag3[n]>0)
            vm[2] = MAX(vm[2],fabs(f->w(i,j,k)));
            n = cell_index(q,i,j,k-1);
            if(q->flag3[n]>0)
            vm[2] = MAX(vm[2],fabs(f->w(i,j,k-1)));
        }
    };

    grid(p0,a0,0,org);
    for(int id=0; id<npat; ++id)
    {
        cfd_amr_patch *c = CP(id);
        grid(c->pp,c->a,c->lev,c->lo);
    }

    MPI_Allreduce(MPI_IN_PLACE,vm,3,MPI_DOUBLE,MPI_MAX,reef3d_comm());

    if(p->mpirank==0 && (p->count%p->P12==0))
    {
    cout<<"umax: "<<setprecision(3)<<vm[0]<<endl;
    cout<<"vmax: "<<setprecision(3)<<vm[1]<<endl;
    cout<<"wmax: "<<setprecision(3)<<vm[2]<<endl;
    }

    p->umax = MAX(p->umax,vm[0]);
    p->vmax = MAX(p->vmax,vm[1]);
    p->wmax = MAX(p->wmax,vm[2]);
}

// --------------------------------------------------------------------- the step
// the stage input of the patches, level by level: velocities, level set, pressure, eddy viscosity
// in the cells around the patches; density and viscosity there from the level set
void cfd_amr::fill_stage_in(int l, int s)
{
    vector<fspec> fs;
    fs.push_back({0,1,[this,s](int g) -> field& { return gmom(g)->amr_vel(gfd(g),0,s); }});
    fs.push_back({1,1,[this,s](int g) -> field& { return gmom(g)->amr_vel(gfd(g),1,s); }});
    fs.push_back({2,1,[this,s](int g) -> field& { return gmom(g)->amr_vel(gfd(g),2,s); }});
    for(const fspec &F : specs(AF_STAGEIN))
    fs.push_back(F);

    // the level-set field of the stage input: in the first stage momentum_rk copies phi into it
    // (the patch interior), the cells around the patch get the phi of the coarser level
    if(s==0)
    fs.push_back({CELL,0,[this](int g) -> field& { return gfd(g)->phi; },
                         [this](int g) -> field& { return gmom(g)->amr_phi_in(0); }});
    else
    fs.push_back({CELL,0,[this,s](int g) -> field& { return gmom(g)->amr_phi_in(s); }});

    fill(l,fs);

    for(int id : lev[l])
    margin_rovisc(id);
}

// the level set of the stage output around the patches of level l (the coarser level has finished
// its reinitialisation of the stage)
void cfd_amr::fill_phi_out(int l, int s)
{
    vector<fspec> fs;
    fs.push_back({CELL,0,[this,s](int g) -> field& { return gmom(g)->amr_phi_out(s); }});
    fill(l,fs);
}

// the Dirichlet values of the implicit diffusion around the patches of level l: the stage velocity
// of the coarser level (after its momentum, before the projection); next to a patch of the same
// level, whose momentum of the stage is not done yet, its stage input
void cfd_amr::fill_velout(int l, int s)
{
    vector<fspec> fs;
    for(int c=0; c<3; ++c)
    fs.push_back({c,1,[this,s,c,l](int g) -> field& { return (g>=0 && P[g]->lev==l) ? gmom(g)->amr_vel(gfd(g),c,s) : gmom(g)->amr_velout(gfd(g),c,s); },
                      [this,s,c](int g) -> field& { return gmom(g)->amr_velout(gfd(g),c,s); }});
    fill(l,fs);
}

// the projected stage velocity around the patches of all levels
void cfd_amr::fill_vel_after(int s)
{
    vector<fspec> fs;
    fs.push_back({0,1,[this,s](int g) -> field& { return gmom(g)->amr_velout(gfd(g),0,s); }});
    fs.push_back({1,1,[this,s](int g) -> field& { return gmom(g)->amr_velout(gfd(g),1,s); }});
    fs.push_back({2,1,[this,s](int g) -> field& { return gmom(g)->amr_velout(gfd(g),2,s); }});
    fill_all(fs);
}

// the Dirichlet values of the implicit diffusion at the high patch edges of level l: the coarse
// face velocity, linear in the transverse directions (G 7 0: the stage velocity of the coarser
// level after its momentum; G 7 1: the coarser level at the output time of the stage)
void cfd_amr::edge_faces(int l, int s)
{
    for(int id : lev[l])
    {
        cfd_amr_patch *c = CP(id);
        const size_t na = (size_t)c->pp->imax*c->pp->jmax*c->pp->kmax;
        for(int d=0; d<3; ++d)
        c->edge[d].assign(na,std::numeric_limits<double>::quiet_NaN());
    }

    for(cfd_amr_cf &F : cf)
    {
        cfd_amr_patch *c = CP(F.pid);
        if(c->lev!=l || F.dir<0)
        continue;
        field &fc = sub ? tsf(F.gface,F.d) : gmom(F.gface)->amr_velout(gfd(F.gface),F.d,s);
        double v = fc(F.cf[0],F.cf[1],F.cf[2]);
        for(int t=0; t<3; ++t)
        if(t!=F.d)
        v += cell_slope(fc,F.gface,F.cf,t,1)*(F.o[t]==0 ? -0.25 : 0.25);
        c->edge[F.d][cell_index(c->pp,F.ff[0],F.ff[1],F.ff[2])] = v;
    }
}

// restriction of the projected stage velocity (finest level first; the faces around the patches
// of a level are filled again before that level is restricted)
void cfd_amr::restrict_vel(int s)
{
    vector<std::function<field&(int)>> none;
    vector<std::function<field&(int)>> faces;
    for(int c=0; c<3; ++c)
    faces.push_back([this,s,c](int g) -> field& { return gmom(g)->amr_velout(gfd(g),c,s); });

    vector<fspec> fs;
    for(int c=0; c<3; ++c)
    fs.push_back({c,1,[this,s,c](int g) -> field& { return gmom(g)->amr_velout(gfd(g),c,s); }});

    // after the restriction onto a level of patches, their copies of each other again; the faces
    // at their edges to the coarser level (in the cells around them) keep the projected values
    for(int l=maxlev; l>=1; --l)
    {
        restrict_level(l,none,faces);
        if(l>=2)
        fill(l-1,fs,true);
    }

    pgc0->start1(p0,mom0->amr_velout(a0,0,s),10);
    pgc0->start2(p0,mom0->amr_velout(a0,1,s),11);
    pgc0->start3(p0,mom0->amr_velout(a0,2,s),12);
}

// solids or a bed of the direct forcing: cells with a pressure that is not that of the fluid
bool cfd_amr::press_walls() const
{
    return p0->G505==0 && (p0->solidread>0 || p0->topoforcing>0);
}

// the pressure of the cells under the patches of level l that a solid or the bed cuts, without the
// columns of G 29 (subcycling G 7 1): from the children in the fluid, each taken to the height of the
// coarse centre with the weight of its fluid
void cfd_amr::restrict_press_walls(int l)
{
    if(!press_walls())
    return;

    for(int id : lev[l])
    {
        cfd_amr_patch *c = CP(id);
        lexer *pp = c->pp;
        fdm *af = c->a;

        int P[3];
        for(const r3patch::pblock &B : c->par)
        {
            int og[3];
            goff(B.g,og);
            lexer *q = glex(B.g);
            fdm *ac = gfd(B.g);

            for(P[0]=B.lo[0]; P[0]<=B.hi[0]; ++P[0])
            for(P[1]=B.lo[1]; P[1]<=B.hi[1]; ++P[1])
            for(P[2]=B.lo[2]; P[2]<=B.hi[2]; ++P[2])
            {
                const int i = P[0]-og[0], j = P[1]-og[1], k = P[2]-og[2];
                if(q->flag4[cell_index(q,i,j,k)]<=0)
                continue;

                double pw = 0.0;
                int n = 0, nw = 0;
                for(int a=0; a<rr[0]; ++a)
                for(int b=0; b<rr[1]; ++b)
                for(int e=0; e<rr[2]; ++e)
                {
                    const int fi = P[0]*rr[0]+a-c->lo[0], fj = P[1]*rr[1]+b-c->lo[1], fk = P[2]*rr[2]+e-c->lo[2];
                    ++n;
                    if(pp->flag4[cell_index(pp,fi,fj,fk)]<=0 || solid_closed_inside(p0,af,fi,fj,fk))
                    continue;
                    pw += af->press(fi,fj,fk) - af->ro(fi,fj,fk)*(p0->W20*(pp->XP[fi+marge]-q->XP[i+marge])
                                                                + p0->W21*(pp->YP[fj+marge]-q->YP[j+marge])
                                                                + p0->W22*(pp->ZP[fk+marge]-q->ZP[k+marge]));
                    ++nw;
                }
                if(nw>0 && nw<n)
                ac->press(i,j,k) = pw/double(nw);
            }
        }
    }
}

// G 29: the pressure of the cells under the patches of level l, just restricted (the mean of the
// children), relative to the discrete hydrostatic pressure of each grid:
//
//     p_C = h_C + mean over the children f of (p_f - h_f)
//
// h of a grid: the sum of g rho dz down a column from the plane on top of the patch, with the face
// densities of the grid's own w equation (as pr_hydro: the cell below the plane with half its
// height, then the faces).  Every level smears the free surface over F 45 of its own cells, so in
// the interface band the restricted fine pressure (the fine hydrostatic pressure) is not the
// hydrostatic pressure of the coarse grid: up to several Pa at a coarse cell next to the surface.
// The coarse faces from an uncovered cell to a covered one then carried a pressure gradient at rest
// (4e-3 m/s per step in still water across a patch edge), which reached the patch edges through the
// transverse slopes of the coarse face velocity in pr_predict and the fills around the patches.
// At rest p_f - h_f is the same for all children, and p_C is the hydrostatic pressure of the coarse
// grid.  The coarse column runs through the parent blocks of the patch (several grids possible);
// a column with a cell without flag (a solid) keeps the mean below it.  Gravity along z only.
//
// Next to a solid or the bed of the direct forcing the mean runs over the children in the fluid.  The
// pressure inside a solid is not that of the fluid (the forcing holds its faces, D 32 closes them), and
// a coarse cell cut by the surface took part of it: -720 Pa in the cell above a block on the bed in still
// water (D 32 2; D 32 1 -21 Pa), a gradient of 72 m/s2 on the coarse face to the cell next to the patch.
// pr_predict takes the gradient of that face out again, but the viscous step of the stage has acted on it
// in between: the share nu dt/dx2 of it stayed, a steady force of 5e-3 m/s2 on the water at the
// corner of the patch edge and the solid, and still water turned there, faster all the time.
void cfd_amr::restrict_press_hydro(int l)
{
    if(p0->G29!=1 || rr[2]!=2)
    {
        restrict_press_walls(l);
        return;
    }

    const double g = fabs(p0->W22);
    const bool walls = press_walls();
    auto rho = [](const lexer *q, double ph, double e) { const double H = heaviside(ph,e); return q->W1*H + q->W3*(1.0-H); };

    for(int id : lev[l])
    {
        cfd_amr_patch *c = CP(id);
        lexer *pp = c->pp;
        fdm *af = c->a;

        // the parent block of a coarse cell (global index of the coarser level)
        auto block = [&](const int *P) -> const r3patch::pblock*
        {
            for(const r3patch::pblock &B : c->par)
            if(P[0]>=B.lo[0] && P[0]<=B.hi[0] && P[1]>=B.lo[1] && P[1]<=B.hi[1] && P[2]>=B.lo[2] && P[2]<=B.hi[2])
            return &B;
            return nullptr;
        };

        int Plo[3], Phi[3];
        for(int d=0; d<3; ++d)
        {
            Plo[d] = floor_div(c->lo[d],rr[d]);
            Phi[d] = floor_div(c->hi[d],rr[d]);
        }
        const int nch = rr[0]*rr[1];
        vector<double> hf(nch), phf(nch), wf(nch);

        // G 17 (pr_hydro): the faces on top of the patch, by their fine cell
        std::unordered_map<long long,const cfd_amr_cf*> topf;
        if(p0->G17==1)
        for(const cfd_amr_cf &F : cf)
        if(F.pid==id && F.d==2 && F.dir>0)
        topf[(long long)F.fi[0]*1048576 + F.fi[1]] = &F;

        // water in free fall: what the two columns differ by only as far as the pressure carries the fluid
        // (cfd_amr_carried.h), as pr_hydro
        cfd_amr_carried_field S;
        pr_carried(id,-1,S);

        int P[3];
        for(P[0]=Plo[0]; P[0]<=Phi[0]; ++P[0])
        for(P[1]=Plo[1]; P[1]<=Phi[1]; ++P[1])
        {
            double hc = 0.0, phc = 0.0, wc = 0.0, dzc = 0.0;
            bool ok = true;
            double off = 0.0, dold = 0.0;       // (free fall: what is left out down to the row)
            for(P[2]=Phi[2]; P[2]>=Plo[2] && ok; --P[2])
            {
                const r3patch::pblock *B = block(P);
                if(B==nullptr)
                {
                    ok = false;
                    break;
                }
                int og[3];
                goff(B->g,og);
                lexer *q = glex(B->g);
                fdm *ac = gfd(B->g);
                const int i = P[0]-og[0], j = P[1]-og[1], k = P[2]-og[2];
                if(q->flag4[cell_index(q,i,j,k)]<=0)
                {
                    ok = false;
                    break;
                }

                // the coarse column down to this cell
                const double ph = ac->phi(i,j,k);
                const double w = interface_width(q,ac->phi,i,j,k);
                const double dz = q->DZN[k+marge];
                if(P[2]==Phi[2])
                {
                    hc = g*rho(q,ph,w)*0.5*dz;
                    // G 17: the coarse column from the coarse cell above the plane, as pr_hydro (the
                    // density of the faces of the patch edge of the last projection)
                    if(p0->G17==1)
                    {
                        const double hold = hc;
                        double A = 0.0, Af = 0.0;
                        int na = 0, nf = 0;
                        const cfd_amr_cf *F0 = nullptr;
                        const double hplane = MIN(S.at(P[0],P[1],P[2]),S.at(P[0],P[1],P[2]+1));
                        for(int a=0; a<rr[0]; ++a)
                        for(int b=0; b<rr[1]; ++b)
                        {
                            const int fi = P[0]*rr[0]+a-c->lo[0], fj = P[1]*rr[1]+b-c->lo[1], fk = pp->knoz-1;
                            if(pp->flag4[cell_index(pp,fi,fj,fk)]>0)
                            {
                                Af += g*rho(pp,af->phi(fi,fj,fk),interface_width(pp,af->phi,fi,fj,fk))*0.5*pp->DZN[fk+marge];
                                ++nf;
                            }
                            auto it = topf.find((long long)fi*1048576 + fj);
                            if(it==topf.end())
                            continue;
                            F0 = it->second;
                            // (water that falls through the plane: as pr_hydro)
                            A += g*rho(pp,af->phi(fi,fj,fk),interface_width(pp,af->phi,fi,fj,fk))*0.5*pp->DZN[fk+marge] - pr_between(pp,af->phi,fi,fj,fk,F0->dist)
                               + hplane*pr_above(F0->gc,F0->ci,interface_width(pp,af->phi,fi,fj,fk),gfd(F0->gc)->phi);
                            ++na;
                        }
                        // the plane inside the interface band of the coarser grid, or under another
                        // patch of the level: one reference for both grids, as pr_hydro
                        double T, wgt = 0.0;
                        bool same;
                        const bool nat = (na==nch && F0!=nullptr);
                        const bool abs1 = (p0->G9==1 && rr[0]==2 && nf==nch && cfd_amr_column_shift(q,ac->phi,i,j,k+1,g,T,same,wgt) && !(same && nat));
                        if(abs1 && (wgt>=1.0 || !nat))
                        {
                            const double habs = Af/double(nf) - T + g*rho(q,0.5*(ph+ac->phi(i,j,k+1)),interface_width_face(q,ac->phi,i,j,k,0,0,1))*q->DZP[k+marge];
                            hc = hold + hplane*wgt*(habs-hold);
                            if(fabs(hc-hold)<=1.0e-12*(fabs(hold)+1.0e-30))
                            hc = hold;
                        }
                        else if(nat)
                        {
                            lexer *qa = glex(F0->gc);
                            fdm *aa = gfd(F0->gc);
                            const int *ci = F0->ci;
                            hc = A/double(na) + g*rho(qa,0.5*(aa->phi(ci[0],ci[1],ci[2]-1)+aa->phi(ci[0],ci[1],ci[2])),interface_width_face(qa,aa->phi,ci[0],ci[1],ci[2]-1,0,0,1))*qa->DZP[ci[2]-1+marge];
                            if(abs1)
                            hc += hplane*wgt*(Af/double(nf) - T + g*rho(q,0.5*(ph+ac->phi(i,j,k+1)),interface_width_face(q,ac->phi,i,j,k,0,0,1))*q->DZP[k+marge] - hc);
                            if(fabs(hc-hold)<=1.0e-12*(fabs(hold)+1.0e-30))
                            hc = hold;
                        }
                    }
                }
                else
                hc += g*rho(q,0.5*(ph+phc),0.5*(w+wc))*0.5*(dz+dzc);
                phc = ph;
                wc = w;
                dzc = dz;

                // the fine columns of the children down to the two cells of this coarse cell
                double hm = 0.0;
                int n = 0;
                double pw = 0.0, pa = 0.0;      // p_f - h_f: the children in the fluid, all children
                int nw = 0;
                for(int a=0; a<rr[0] && ok; ++a)
                for(int b=0; b<rr[1] && ok; ++b)
                {
                    const int fi = P[0]*rr[0]+a-c->lo[0], fj = P[1]*rr[1]+b-c->lo[1];
                    const int m = a*rr[1]+b;
                    for(int e=rr[2]-1; e>=0; --e)
                    {
                        const int fk = P[2]*rr[2]+e-c->lo[2];
                        if(pp->flag4[cell_index(pp,fi,fj,fk)]<=0)
                        {
                            ok = false;
                            break;
                        }
                        const double phk = af->phi(fi,fj,fk);
                        const double wk = interface_width(pp,af->phi,fi,fj,fk);
                        if(P[2]==Phi[2] && e==rr[2]-1)
                        hf[m] = g*rho(pp,phk,wk)*0.5*pp->DZN[fk+marge];
                        else
                        hf[m] += g*rho(pp,0.5*(phk+phf[m]),0.5*(wk+wf[m]))*pp->DZP[fk+marge];
                        phf[m] = phk;
                        wf[m] = wk;
                        hm += hf[m];
                        ++n;

                        if(walls)
                        {
                            const double pd = af->press(fi,fj,fk) - hf[m];
                            pa += pd;
                            if(!solid_closed_inside(p0,af,fi,fj,fk))
                            {
                                pw += pd;
                                ++nw;
                            }
                        }
                    }
                }
                if(!ok)
                break;

                const double diff = hc - hm/double(n);
                if(S.any)
                {
                    const double s = (P[2]==Phi[2]) ? MIN(S.at(P[0],P[1],P[2]),S.at(P[0],P[1],P[2]+1)) : S.at(P[0],P[1],P[2]);
                    off += (1.0-s)*(diff-dold);
                    dold = diff;
                }
                ac->press(i,j,k) += diff;
                // some of the children in a solid or the bed: from those in the fluid (the mean of all
                // children, just taken, replaced)
                if(nw>0 && nw<n)
                ac->press(i,j,k) += pw/double(nw) - pa/double(n);
                if(S.any)
                ac->press(i,j,k) -= off;
            }
        }
    }
}

// restriction of the level set, pressure, density, viscosity at the end of the stage
void cfd_amr::restrict_scalars(int s)
{
    vector<std::function<field&(int)>> cells = rcells(AF_RSTAGE), none;
    cells.push_back([this,s](int g) -> field& { return gmom(g)->amr_phi_out(s); });

    for(int l=maxlev; l>=1; --l)
    {
        restrict_level(l,cells,none);
        restrict_press_hydro(l);

        // G 40: the pressure of G 29 from the shadows to the ranks that hold the level-0 cells.
        // restrict_level has given the plain mean before; without this the cells of level 0 under a
        // patch on another rank kept it, as with G 29 0 (still water, a patch edge through the free
        // surface: 3.6e-2 m/s after 0.5 s with G 28 0, 1.3e-3 m/s with G 28 3)
        if(place && l==1 && ((p0->G29==1 && rr[2]==2) || press_walls()))
        {
            vector<std::function<field&(int)>> pr;
            pr.push_back([this](int g) -> field& { return gfd(g)->press; });
            sh_run(pu_cell,pr,false);
        }
    }

    if(turb)
    pturb0->gcupdate(p0,a0,pgc0);

    bc_grid(-1,AF_BCSTAGE);
    pgc0->start4(p0,mom0->amr_phi_out(s),gcval_phi);
}

// the pressure around the patches of all levels at the end of the step.  The composite projection
// corrects the pressure of the leaf cells; the cells around the patches keep that of the start of
// the last stage (fill_stage_in) until the next stage fills them.  The outputs interpolate there
// next to a patch edge (the probes, the pieces of the solid surface of P 81 at the edge of a
// patch; with G 40 every cut of the units), so they read the projected pressure.  The next stage
// fills these cells again before it reads them.
void cfd_amr::fill_press_out()
{
    vector<fspec> fs;
    for(const cfd_amr_field &e : reg)
    // the names are pointers: compare the strings (== compared the addresses of the literals)
    if(std::strcmp(e.name,"press")==0)
    {
        const cfd_amr_field *pe = &e;
        fs.push_back({e.type,e.prolong,[this,pe](int g) -> field& { return rf(*pe,g); }});
    }
    fill_all(fs);
}

void cfd_amr::step(lexer *p, fdm *a, ghostcell *pgc, vrans *pvrans, sixdof *p6dof)
{
    // the pressure reference (B 30 1, 2, 4) once at the end of the step over all grids; level 0
    // has none of its own during the step (it would shift level 0 alone against the patches)
    const bool ref = (b30==1 || b30==2 || b30==4);
    if(ref)
    p->B30 = 0;

    if(sub && sub_hold>0)
    step_small(p,a,pgc,pvrans,p6dof);
    else if(sub)
    {
        step_sub(p,a,pgc,pvrans,p6dof);
        sub_check(p);
    }
    else
    step_comp(p,a,pgc,pvrans,p6dof);

    if(ref)
    {
        p->B30 = b30;
        reference(p,pgc);
    }

    fill_press_out();

    // load statistics of the ranks (G 43), the load map (G 45, 46)
    load_step(p);
    lmap_step(p);
}

// the counts of this rank for amr_load: level-0 cells, those not solid, the patch cells (G 7 1:
// times their steps per level-0 step, as in measure_load), the work of the placement model (level 0
// plus wpatch times the patch cells) and the patch time of the loops over the patches (their work
// without the fills, and their V-cycles)
void cfd_amr::load_step(lexer *p)
{
    if(p->G43<=0)
    return;

    if(!lstat.ready())
    lstat.configure("CFD AMR");

    lstat.step(p,[&]()
    {
        amr_load_counts c;
        c.n0 = double(p0->knox)*p0->knoy*p0->knoz;

        long act=0;
        for(int i=0; i<p0->knox; ++i)
        for(int j=0; j<p0->knoy; ++j)
        for(int k=0; k<p0->knoz; ++k)
        if(p0->flag4[cell_index(p0,i,j,k)]>0)
        ++act;
        c.n0a = double(act);

        for(int qi=0; qi<npat; ++qi)
        {
            c.np += ((p0->G7==1) ? double(1<<P[qi]->lev) : 1.0)*double(P[qi]->n[0])*P[qi]->n[1]*P[qi]->n[2];
            ++c.npatch;
        }
        c.wpred = c.n0 + wpatch*c.np;
        c.tpatch = wtp + tp[0];
        // the parts of the projections (time, then the MPI time of each)
        for(int k=0; k<PR_NPART; ++k)
        {
            c.clk.push_back(prc.t[k]);
            c.clk_names.push_back(string("projection ")+pr_part_name(k));
        }
        for(int k=0; k<PR_NPART; ++k)
        {
            c.clk.push_back(prc.m[k]);
            c.clk_names.push_back(string("projection ")+pr_part_name(k)+" MPI");
        }
        return c;
    });
}

// G 7 0: all levels with the step of the finest one
void cfd_amr::step_comp(lexer *p, fdm *a, ghostcell *pgc, vrans *pvrans, sixdof *p6dof)
{
    const double t0 = MPI_Wtime();

    // composite volume of the level set at the start of the step (F 46 2, 3)
    // (not with PIC: the particles keep the water)
    if((p->F46==2 || p->F46==3) && pic==nullptr)
    {
        double V, dV;
        volume(V,dV);
        vol_step = V;
        if(!vol_ini)
        {
            vol_net = V;
            vol_ini = true;
        }
    }

    // F 69: H(phi) of every grid at the start of the step (the local volume correction)
    lvc_begin(p);

    for(auto q : P)
    {
        lexer *pp = q->pp;
        pp->dt = p->dt;
        pp->dt_old = p->dt_old;
        pp->simtime = p->simtime;
        pp->count = p->count;
        pp->amr_follow(*p);
    }

    // the turbulence model on the patches (level 0: the driver), the cells around them from the
    // coarser level
    if(turb)
    for(int l=1; l<=maxlev; ++l)
    {
        vector<fspec> fs = specs(AF_TURBIN);
        fill(l,fs);
        turb_step(l);
    }

    // LES: with the velocities around the patches of the start of the step
    if(les)
    for(int l=1; l<=maxlev; ++l)
    turb_step(l);

    // heat, concentration on all grids (before momentum, with the velocities of the start of the
    // step, as the driver's step on level 0)
    if(scal)
    sc_step_comp();

    mom0->amr_step_begin(p,a,pgc);
    for(int id=0; id<npat; ++id)
    {
        cfd_amr_scope ps(pgc,CP(id)->a,a0);
        CP(id)->pmom->amr_step_begin(CP(id)->pp,CP(id)->a,pgc);
    }

    const int stages = mom0->amr_stages();

    // N 40 6: the one step with two projections (momentum_rk::step_twoproj)
    const bool tp = mom0->amr_twoproj();

    // level set: transport and reinitialisation, level by level (its time closed by the barrier
    // before the momentum, or here when it comes last)
    double ta_ls = -1.0;
    auto ls_block = [&](int s, bool close)
    {
        lbar();
        double ta = MPI_Wtime();

        // PIC (F 81 1): the particles and their surface to the time of the stage, phi of all grids from them
        if(pic!=nullptr)
        {
            if(s>0)
            pic->stage(s);

            for(int l=1; l<=maxlev; ++l)
            fill_stage_in(l,s);

            tm[0] += MPI_Wtime()-ta;
            return;
        }

        // N 63 2, 3 (the one-step schemes): the SSP-RK stages of the level set on all grids in step,
        // the cells around the patches of every stage from the coarser level at the same stage
        const bool lsrk = (stages==1 && mom0->ls_rk_n()>1);
        if(lsrk)
        {
            // (N 40 5: the stage input around the patches is that of the start of the step, filled
            // before the momentum; nothing has written it since)
            if(tp)
            for(int l=1; l<=maxlev; ++l)
            fill_stage_in(l,s);

            mom0->ls_rk_begin(p,a);
            for(int id=0; id<npat; ++id)
            {
                cfd_amr_scope ps(pgc,CP(id)->a,a0);
                CP(id)->pmom->ls_rk_begin(CP(id)->pp,CP(id)->a);
            }

            vector<fspec> fk;
            fk.push_back({CELL,0,[this](int g) -> field& { return gmom(g)->amr_phi_in(0); }});

            for(int k=0; k<mom0->ls_rk_n(); ++k)
            {
                // N 40 6: the ghost cells of the input as momentum_rk::levelset_transport
                if(k>0 || mom0->amr_twoproj())
                {
                    mom0->ls_rk_ghost(p,pgc);
                    for(int id=0; id<npat; ++id)
                    {
                        cfd_amr_scope ps(pgc,CP(id)->a,a0);
                        CP(id)->pmom->ls_rk_ghost(CP(id)->pp,pgc);
                    }
                    if(k>0)
                    for(int l=1; l<=maxlev; ++l)
                    fill(l,fk);
                }

                // the velocity of the step: N 40 5 the projected u(n+1), N 40 6 u(n+1/2)
                mom0->ls_rk_stage(p,a,k,mom0->ls_vel(a,0),mom0->ls_vel(a,1),mom0->ls_vel(a,2));

                cfd_amr_wclock wc(wtp);
                for(int id=0; id<npat; ++id)
                {
                    cfd_amr_scope ps(pgc,CP(id)->a,a0);
                    fdm *fa = CP(id)->a;
                    momentum_rk *m = CP(id)->pmom;
                    m->ls_rk_stage(CP(id)->pp,fa,k,m->ls_vel(fa,0),m->ls_vel(fa,1),m->ls_vel(fa,2));
                }
            }
        }
        else
        mom0->amr_ls_transport(p,a,pgc,s);

        mom0->amr_ls_finish(p,a,pgc,s,false,-1);
        t0l[0] += MPI_Wtime()-ta;

        for(int l=1; l<=maxlev; ++l)
        {
            if(!lsrk)
            {
            fill_stage_in(l,s);

            cfd_amr_wclock wc(wtp);
            for(int id : lev[l])
            {
                cfd_amr_scope ps(pgc,CP(id)->a,a0);
                CP(id)->pmom->amr_ls_transport(CP(id)->pp,CP(id)->a,pgc,s);
            }
            }

            fill_phi_out(l,s);

            // reinitialisation one iteration at a time, the cells around the patches filled in
            // between (patches of the same level next to each other)
            const int iters = mom0->amr_reini_iters(p,s);
            for(int it=0; it<iters; ++it)
            {
                if(it>0)
                fill_phi_out(l,s);

                cfd_amr_wclock wc(wtp);
                for(int id : lev[l])
                {
                    cfd_amr_scope ps(pgc,CP(id)->a,a0);
                    if(it==0)
                    {
                    // F 69: H(phi) before the relaxation of the patch (the cells it changes are left out)
                    if(p->F69>0 && s==stages-1)
                    CP(id)->pmom->lvc_pre_relax(CP(id)->pp,CP(id)->pmom->amr_phi_out(s));
                    patch_relax_phi(id,CP(id)->pmom->amr_phi_out(s));
                    CP(id)->pmom->amr_ls_finish(CP(id)->pp,CP(id)->a,pgc,s,false,1);
                    }
                    else
                    CP(id)->pmom->amr_ls_reini(CP(id)->pp,CP(id)->a,pgc,s,1);
                }
            }
        }

        if(close)
        {
        lbar();
        tm[0] += MPI_Wtime()-ta;
        }
        else
        ta_ls = ta;
    };

    // momentum and the composite projection (N 40 6: s 0 the half step, s 1 the full step)
    auto mom_block = [&](int s)
    {
        lbar();
        double tb = MPI_Wtime();
        if(ta_ls>=0.0)
        {
        tm[0] += tb-ta_ls;
        ta_ls = -1.0;
        }

        // the forces of the nets on the patches: those of their last stage, which level 0 holds for
        // this stage (before its forcing takes the nets to this stage)
        if(momentum_sink::any())
        net_forces();

        // the rod trees: the velocity of the patches at their points, for level 0
        if(rods)
        rod_sample();

        if(tp)
        mom0->amr_twoproj_momentum(p,a,pgc,pvrans,p6dof,s==0,1);
        else
        mom0->amr_momentum(p,a,pgc,pvrans,p6dof,s,1);
        t0l[1] += MPI_Wtime()-tb;

        // the rod trees: the reaction of this stage (level 0) on the faces of the patches
        if(rods)
        rod_forces();

        for(int l=1; l<=maxlev; ++l)
        {
            fill_velout(l,s);
            edge_faces(l,s);

            cfd_amr_wclock wc(wtp);
            for(int id : lev[l])
            {
                cfd_amr_scope ps(pgc,CP(id)->a,a0);
                if(tp)
                CP(id)->pmom->amr_twoproj_momentum(CP(id)->pp,CP(id)->a,pgc,CP(id)->pvrans,(sixdof*)CP(id)->p6dof,s==0,patch_forcing());
                else
                CP(id)->pmom->amr_momentum(CP(id)->pp,CP(id)->a,pgc,CP(id)->pvrans,(sixdof*)CP(id)->p6dof,s,patch_forcing());
            }
        }

        double tc = MPI_Wtime();
        tm[1] += tc-tb;

        pr_project(p,pgc,s);

        body_added_mass(p,pgc);

        lbar();
        tm[2] += MPI_Wtime()-tc;
    };

    // end of the stage
    auto end_block = [&](int s)
    {
        double td = MPI_Wtime();
        mom0->amr_stage_end(p,a,pgc,s);
        t0l[2] += MPI_Wtime()-td;
        {
        cfd_amr_wclock wc(wtp);
        for(int id=0; id<npat; ++id)
        {
            cfd_amr_scope ps(pgc,CP(id)->a,a0);
            CP(id)->pmom->amr_stage_end(CP(id)->pp,CP(id)->a,pgc,s);
        }
        }

        restrict_scalars(s);

        tm[3] += MPI_Wtime()-td;
    };

    // the one-step scheme (N 40 5): the momentum with u(n) and the projection first, then the level
    // set with the projected u(n+1) (momentum_rk::step_ssp); the stage input (u(n), the level set)
    // around the patches before the momentum
    if(tp)
    {
        // N 40 6: the one step with two projections (momentum_rk::step_twoproj) on all grids.
        // 1. the half step from u(n), phi(n), p(n) (the stage input around the patches), the
        // composite projection with dt/2: u(n+1/2) in urk2, p(n+1/2)
        for(int l=1; l<=maxlev; ++l)
        fill_stage_in(l,0);

        mom_block(0);

        // 2. the level set from n to n+1 with u(n+1/2) (around the patches from the composite
        // projection), level by level, restricted
        ls_block(0,true);

        {
        double td = MPI_Wtime();
        restrict_scalars(0);

        // the level set of the middle of the step, its density and viscosity on all grids; around
        // the patches, level by level: the level set, the pressure p(n+1/2), u(n) and the density
        // and viscosity from the coarser level (the momentum of the full step reads them there)
        mom0->amr_twoproj_mid(p,a,pgc);
        {
        cfd_amr_wclock wc(wtp);
        for(int id=0; id<npat; ++id)
        {
            cfd_amr_scope ps(pgc,CP(id)->a,a0);
            CP(id)->pmom->amr_twoproj_mid(CP(id)->pp,CP(id)->a,pgc);
        }
        }

        for(int l=1; l<=maxlev; ++l)
        fill_stage_in(l,1);
        tm[3] += MPI_Wtime()-td;
        }

        // 3. the full step from u(n) with the advecting velocity u(n+1/2), the composite projection
        // with dt: u(n+1), p(n+1)
        mom_block(1);

        // 4. the level set phi(n+1), density and viscosity of n+1
        end_block(0);
    }
    else
    if(stages==1)
    {
        for(int l=1; l<=maxlev; ++l)
        fill_stage_in(l,0);

        if(pic!=nullptr)
        {
            // PIC: the velocities over the mean of the last and this time step (momentum_rk::step_ssp); the
            // particles move and give the level set after the step (pic_f_amr::start)
            const double dtpos = p->dt, dtv = mom0->pic_dt_velocity(p,dtpos);
            auto setdt = [&](double dt) { p->dt = dt; for(auto q : P) q->pp->dt = dt; };

            setdt(dtv);
            mom_block(0);
            pic::dtvelocity = dtv;
            setdt(dtpos);
        }
        else
        {
        mom_block(0);
        ls_block(0,true);
        }
        end_block(0);
    }
    else
    for(int s=0; s<stages; ++s)
    {
        ls_block(s,false);
        mom_block(s);
        end_block(s);
    }

    // PIC: the particles to the end of the step; the rest of their step and the regrid follow after it
    // (pic_f_amr::start)
    if(pic!=nullptr && stages==3)
    {
        const double ta = MPI_Wtime();
        pic->stage(3);
        tm[0] += MPI_Wtime()-ta;
    }

    // REEF3D_AMR_VOLEDGE=1: the volume through the patch edges as the two levels see it (a diagnostic)
    volume_edge(p);

    // the local volume correction over the leaf cells of all grids (F 69; step_small: at its end)
    if(!in_group)
    lvc_correct(p,pgc);

    // the volume correction over the leaf cells of all grids (F 46 2, 3)
    if(pic==nullptr)
    volume_correct(p,pgc);

    if(turb)
    for(int id=0; id<npat; ++id)
    {
        cfd_amr_scope ps(pgc,CP(id)->a,a0);
        CP(id)->pturb->ktimesave(CP(id)->pp,CP(id)->a,pgc);
        CP(id)->pturb->etimesave(CP(id)->pp,CP(id)->a,pgc);
    }

    // adaptive refinement: regrid every G 2 steps (step_small: after its last step)
    if(pic==nullptr && !in_group)
    {
    if(adapt && p->G2>0 && p->count%p->G2==0)
    regrid(p,pgc);
    replace_static(p,pgc);
    }

    tm[7] += MPI_Wtime()-t0;
}

bool cfd_amr::pic_regrid(lexer *p, ghostcell *pgc)
{
    if(!(adapt && p->G2>0 && p->count%p->G2==0))
    return false;

    const long n = nregrid;
    regrid(p,pgc);

    return nregrid!=n;
}
