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

#include "sflow_momentum_func.h"
#include "6DOF.h"
#include "fdm2D.h"
#include "gcsl_side.h"
#include "gcsl_yskip.h"
#include "ghostcell.h"
#include "hydro_sflow.h"
#include "ioflow.h"
#include "lexer.h"
#include "met_forcing.h"
#include "patchBC_codes.h"
#include "seastate_sflow.h"
#include "sediment_curv.h"
#include "sflow_HLL.h"
#include "sflow_amr.h"
#include "sflow_boussinesq.h"
#include "sflow_curv.h"
#include "sflow_diffusion.h"
#include "sflow_forcing.h"
#include "sflow_fsf.h"
#include "sflow_pressure.h"
#include "sflow_reconstruct.h"
#include "sflow_rheology_core.h"
#include "sflow_rheology_f.h"
#include "sflow_rheology_v.h"
#include "sflow_rough_manning.h"
#include "sflow_rough_void.h"
#include "sflow_signal_speed.h"
#include "slide2D.h"
#include "solver2D.h"

#define WLVL (fabs(WL(i, j)) > p->A244 ? WL(i, j) : 1.0e20)

sflow_momentum_func::sflow_momentum_func(lexer *p, fdm2D *b, ghostcell *pgc, sflow_HLL *pphll, sflow_signal_speed *ppss,
                                         sflow_reconstruct *pprecon, sflow_diffusion *ppdiff, sflow_pressure *pppress,
                                         solver2D *ppsolv, solver2D *pppoissonsolv, ioflow *ppflow, sflow_fsf *ppfsf,
                                         sflow_forcing *ppsfdf, sixdof *pp6dof)
    : UHDIFF(p), VHDIFF(p), WHDIFF(p), Un(p), Vn(p), etaS(p), zeta(p), fric(p)
{
    phll = pphll;
    pss = ppss;
    precon = pprecon;
    pdiff = ppdiff;
    ppress = pppress;
    psolv = ppsolv;
    ppoissonsolv = pppoissonsolv;
    pflow = ppflow;
    pfsf = ppfsf;
    psfdf = ppsfdf;
    p6dof = pp6dof;

    prough = nullptr;
    prheo = nullptr;

    if(p->A218 == 0)
        prough = new sflow_rough_void(p);

    if(p->A218 == 1)
        prough = new sflow_rough_manning(p);

    // rheology core (W 120), else the legacy Bingham source (W 90 1); with the slide layer (W 150) the basal law
    // acts on the slide (slide2D), not on the water
    if(p->W120 > 0 && p->W150 == 0)
    {
        prheo = new sflow_rheology_core(p);

        if(p->W90 > 0 && p->mpirank == 0)
            cout << "SFLOW: W 120 " << p->W120 << " replaces W 90 " << p->W90 << endl;
    }

    else if(p->W90 == 1 && p->W150 == 0)
        prheo = new sflow_rheology_f(p);

    else
    {
        prheo = new sflow_rheology_v(p);

        if(p->W90 > 1 && p->mpirank == 0)
            cout << "SFLOW: W 90 " << p->W90 << " not supported, rheology switched off" << endl;
    }

    nhp = (p->A220 >= 1 && p->A220 <= 3) ? 1 : 0;
    bous = (p->A220 == 4) ? 1 : 0;

    // well-balanced pressure patch (X 10 3, X 402 1)
    wbpatch = (p->X10 == 3 && p->X402 == 1) ? 1 : 0;

    if(bous == 1)
    {
        pbous = new sflow_boussinesq(p, b, pgc);
        pbous->velbc = [this](lexer *q, fdm2D *bb, ghostcell *gc)
        { vel_bc(q, bb, gc, bb->UA, bb->VA, bb->W); };
    }

    gcval_u = 10;
    gcval_v = 11;
    gcval_w = 12;

    // conserved variables: MPI exchange only, physical ghost cells are set in ghostcells()
    gcval_uh = 10;
    gcval_vh = 10;
    gcval_wh = 10;

    gcval_eta = 50 + p->F50;  // free surface boundary condition F 50 1-4: ghost-cell labels 51-54

    inflow_flag = 0;
    outflow_flag = 0;

    if(p->B98 >= 3 || p->B60 >= 1)
        inflow_flag = 1;

    if(p->B99 >= 3)
        outflow_flag = 1;

    if(p->B60 >= 1)
        outflow_flag = 2;

    // atmospheric forcing (W 200) and Coriolis force (W 211)
    if(met_forcing::active(p))
    {
        pmet = new met_forcing(p, pgc);
        b->met = pmet;
    }
}

sflow_momentum_func::~sflow_momentum_func()
{
    delete prough;
    delete prheo;
    delete pmet;
}

void sflow_momentum_func::ini(lexer *p, fdm2D *b, ghostcell *pgc)
{
    prheo->ini(p, b, pgc);

    // conserved variables from the initial velocities and water depth
    SLICELOOP4
    {
        if(p->wet[IJ] == 1)
        {
            b->UH(i, j) = b->U(i, j) * b->WL(i, j);
            b->VH(i, j) = b->V(i, j) * b->WL(i, j) * p->y_dir;
            b->WH(i, j) = b->W(i, j) * b->WL(i, j);
        }

        if(p->wet[IJ] == 0)
        {
            b->UH(i, j) = 0.0;
            b->VH(i, j) = 0.0;
            b->WH(i, j) = 0.0;
        }
    }

    inflow(p, b, pgc, pflow);

    // Boussinesq: initial velocities taken as u_a, V from u_a
    if(bous == 1)
    {
        SLICELOOP4
        {
            b->UA(i, j) = b->U(i, j);
            b->VA(i, j) = b->V(i, j);
        }

        vel_bc(p, b, pgc, b->UA, b->VA, b->W);
        pbous->mask_update(p, b, pgc, b->WL);
        pbous->forward(p, b, pgc, b->UH, b->VH, b->WL, 1);
    }

    velcalc(p, b, pgc, b->UH, b->VH, b->WH, b->WL, 2);
}

// SFLOW on a device (A 270): the cells hold the state of the device; the ghost cells of the momenta and the
// velocities, and the staggered diagnostics of the output
void sflow_momentum_func::device_fields(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // semi-implicit step: the velocities of the cells as the device left them (the numerical beach relaxes them after
    // the momenta, sflow_momentum_SI::relax), the face diagnostics from them (sflow_momentum_SI::cell_update)
    // (curvilinear grid: velcalc scales the momenta on their magnitude, not exactly: the interior kept as well)
    if(p->A226 == 1 || p->geo_curv == 1)
    {
        slice4 tU(p), tV(p), tUH(p), tVH(p), tWL(p);

        SLICELOOP4
        {
            tU(i, j) = b->U(i, j);
            tV(i, j) = b->V(i, j);
            tUH(i, j) = b->UH(i, j);
            tVH(i, j) = b->VH(i, j);
            tWL(i, j) = b->WL(i, j);
        }

        velcalc(p, b, pgc, b->UH, b->VH, b->WH, b->WL, 2);

        SLICELOOP4
        {
            b->U(i, j) = tU(i, j);
            b->V(i, j) = tV(i, j);
            b->UH(i, j) = tUH(i, j);
            b->VH(i, j) = tVH(i, j);
            b->WL(i, j) = tWL(i, j);
        }

        face_velocities(p, b, pgc, b->WL);
        return;
    }

    velcalc(p, b, pgc, b->UH, b->VH, b->WH, b->WL, 2);
}

void sflow_momentum_func::inflow(lexer *p, fdm2D *b, ghostcell *pgc, ioflow *pflow)
{
    // ghost cell velocities at in- and outflow boundaries (cell centred)
    pflow->discharge2D(p, b, pgc);
    pflow->inflow2D(p, b, pgc, b->U, b->V, b->bed, b->eta);

    // Dirichlet wave generation also provides w
    if(p->B98 >= 3)
        for(n = 0; n < p->gcslin_count; n++)
        {
            i = p->gcslin[n][0];
            j = p->gcslin[n][1];
            const gcsl_side sd(p->gcslin[n][3]);

            for(q = 1; q <= 3; ++q)
                b->W(sd.gi(i, q), sd.gj(j, q)) = b->ws(sd.gi(i, q), sd.gj(j, q));
        }

    if(p->B60 >= 1 && p->B98 < 3)
        for(n = 0; n < p->gcslin_count; n++)
        {
            i = p->gcslin[n][0];
            j = p->gcslin[n][1];
            const gcsl_side sd(p->gcslin[n][3]);

            for(q = 1; q <= 3; ++q)
                b->W(sd.gi(i, q), sd.gj(j, q)) = 0.0;
        }

    // Boussinesq: reference level velocity at the inflow
    if(bous == 1 && inflow_flag == 1)
        for(n = 0; n < p->gcslin_count; n++)
        {
            i = p->gcslin[n][0];
            j = p->gcslin[n][1];
            const gcsl_side sd(p->gcslin[n][3]);

            for(q = 1; q <= 3; ++q)
            {
                b->UA(sd.gi(i, q), sd.gj(j, q)) = b->U(sd.gi(i, q), sd.gj(j, q));
                b->VA(sd.gi(i, q), sd.gj(j, q)) = b->V(sd.gi(i, q), sd.gj(j, q));
            }
        }

    // Boussinesq: active wave absorption, ghost cells from ioflow
    if(bous == 1 && outflow_flag == 1)
        for(n = 0; n < p->gcslout_count; n++)
        {
            i = p->gcslout[n][0];
            j = p->gcslout[n][1];
            const gcsl_side sd(p->gcslout[n][3]);

            for(q = 1; q <= 3; ++q)
            {
                b->UA(sd.gi(i, q), sd.gj(j, q)) = b->U(sd.gi(i, q), sd.gj(j, q));
                b->VA(sd.gi(i, q), sd.gj(j, q)) = b->V(sd.gi(i, q), sd.gj(j, q));
            }
        }

    ghostcells(p, b, pgc, b->UH, b->VH, b->WH, b->WL);

    // Boussinesq: dispersion switch for this time step
    if(bous == 1 && p->count > 0)
        pbous->mask_update(p, b, pgc, b->WL);
}

void sflow_momentum_func::stage(lexer *p, fdm2D *b, ghostcell *pgc,
                                slice &WLs, slice &UHs, slice &VHs, slice &WHs,
                                slice &WLo, slice &UHo, slice &VHo, slice &WHo, double a, int iter, bool finalize)
{
    const double alpha = 1.0 - a;

    // stage state; Un,Vn: velocity the RK update starts from, a*u_n + (1-a)*u_s
    // (used for Du/Dt in the quadratic pressure)
    {
        const int *const flag = p->flagslice4;
        const double *const wl = b->WL.V, *const uh = b->UH.V, *const vh = b->VH.V, *const u = b->U.V, *const v = b->V.V;
        const double *const eta = b->eta.V;
        double *const un = Un.V, *const vn = Vn.V, *const es = etaS.V;
        const double a244 = p->A244;

        for(int ii = 0; ii < p->knox; ++ii)
        {
            const int q0 = (ii - p->imin) * p->jmax - p->jmin;

            for(int q = q0; q < q0 + p->knoy; ++q)
                if(flag[q] > 0)
                {
                    const double wln = wl[q] > a244 ? wl[q] : 1.0e20;
                    un[q] = a * uh[q] / wln + alpha * u[q];
                    vn[q] = a * vh[q] / wln + alpha * v[q];
                    es[q] = eta[q];
                }
        }
    }

    reconstruct(p, b, pgc, WLs, UHs, VHs, WHs);

    // FSF flux
    starttime = pgc->timer();
    phll->start(p, b, 4);
    p->fsftime += pgc->timer() - starttime;

    clearrhs(p, b);

    // U
    starttime = pgc->timer();
    phll->start(p, b, 1);
    ppress->upgrad(p, b, b->eta);
    prheo->u_source(p, b, b->U, b->V, WLs);
    if(b->slide != nullptr)
        b->slide->u_source(p, b, b->U, b->V, WLs);
    p6dof->isource2D(p, b, pgc);
    if(b->wave != nullptr)
        b->wave->u_source(p, b);
    if(pmet != nullptr)
        pmet->source_sflow(p, pgc, b->F, 0, WLs, UHs, VHs);
    if(p->S98 > 0.0)
        spiral_source(p, b, pgc, WLs, 0);
    irhs(p, b);
    pdiff->diff_u(p, b, pgc, psolv, UHDIFF, UHs, b->U, b->V, WLs, alpha);
    p->utime += pgc->timer() - starttime;

    // V
    starttime = pgc->timer();
    if(p->j_dir == 1)
    {
        phll->start(p, b, 2);
        ppress->vpgrad(p, b, b->eta);
        prheo->v_source(p, b, b->U, b->V, WLs);
        if(b->slide != nullptr)
            b->slide->v_source(p, b, b->U, b->V, WLs);
        p6dof->jsource2D(p, b, pgc);
        if(b->wave != nullptr)
            b->wave->v_source(p, b);
        if(pmet != nullptr)
            pmet->source_sflow(p, pgc, b->G, 1, WLs, UHs, VHs);
        if(p->S98 > 0.0)
            spiral_source(p, b, pgc, WLs, 1);
        jrhs(p, b);
    }
    pdiff->diff_v(p, b, pgc, psolv, VHDIFF, VHs, b->U, b->V, WLs, alpha);
    p->vtime += pgc->timer() - starttime;

    // Boussinesq dispersive terms
    if(bous == 1)
        pbous->source(p, b, pgc, WLs);

    // W
    if(nhp == 1)
    {
        if(p->A214 == 1)
            phll->start(p, b, 3);
        ppress->wpgrad(p, b, b->eta);
        krhs(p, b);
        pdiff->diff_w(p, b, pgc, psolv, WHDIFF, WHs, b->U, b->V, b->W, WLs, alpha);
    }

    // update FSF: WL, eta, wetdry
    pfsf->update(p, b, pgc, pflow, WLo, b->WL, WLs, a);

    // mesh refinement: the mass fluxes of the patch edges as the cells took them, after the positivity limiter
    // of the update (A 243)
    if(phll->amr != nullptr)
        phll->amr->mass_hook(p, b, phll->amr_id);
    pfsf->breaking(p, b, pgc, b->eta, etaS, alpha);

    // update momentum; the bed friction (A 218 1) implicit in the Euler step of the stage: fric = 1/(1 + dt gamma)
    // from the stage state (1 without friction)
    if(p->A218 == 1)
        prough->factor(p, b, fric, b->U, b->V, WLs);

    {
        const int *const flag = p->flagslice4;
        const double *const uh = b->UH.V, *const vh = b->VH.V, *const wh = b->WH.V;
        const double *const F = b->F.V, *const G = b->G.V, *const H = b->H.V;
        const double *const ud = UHDIFF.V, *const vd = VHDIFF.V, *const wd = WHDIFF.V, *const fr = fric.V;
        double *const uo = UHo.V, *const vo = VHo.V, *const wo = WHo.V;
        const double dt = p->dt;
        const bool rough = (p->A218 == 1);

        for(int ii = 0; ii < p->knox; ++ii)
        {
            const int q0 = (ii - p->imin) * p->jmax - p->jmin;

            for(int q = q0; q < q0 + p->knoy; ++q)
                if(flag[q] > 0)
                {
                    if(rough)
                    {
                        uo[q] = a * uh[q] + alpha * fr[q] * (ud[q] + dt * F[q]);
                        vo[q] = (a * vh[q] + alpha * fr[q] * (vd[q] + dt * G[q])) * p->y_dir;
                    }

                    else
                    {
                        uo[q] = a * uh[q] + alpha * (ud[q] + dt * F[q]);
                        vo[q] = (a * vh[q] + alpha * (vd[q] + dt * G[q])) * p->y_dir;
                    }

                    if(nhp == 1)
                        wo[q] = a * wh[q] + alpha * (wd[q] + dt * H[q]);

                    else
                        wo[q] = 0.0;
                }
        }
    }

    // rheology core: implicit basal friction on the stage momenta
    prheo->implicit(p, b, pgc, UHo, VHo, WLo, alpha, finalize);

    // Boussinesq on a refined patch: u_a is solved by sflow_amr on all levels together
    // (sflow_amr::bous_solve), the stage continues in bous_resume
    if(bous_defer && bous == 1)
    {
        nhUH = &UHo;
        nhVH = &VHo;
        nhWH = &WHo;
        nhWL = &WLo;
        nh_alpha = alpha;
        df_iter = iter;
        df_finalize = finalize;
        bous_prepare(p, b, pgc, UHo, VHo, WLo);
        return;
    }

    // level 0 with refined patches: u_a on the leaf cells of all levels together; the patch
    // stages, stopped in bous_prepare, continue in sflow_amr::bous_solve
    if(bous == 1 && bous_amr != nullptr && bous_amr->bous_patches())
    {
        bous_prepare(p, b, pgc, UHo, VHo, WLo);
        bous_amr->bous_solve(pgc);

        bous_solved = true;
        velcalc(p, b, pgc, UHo, VHo, WHo, WLo, 1);
        bous_solved = false;
    }
    else
        velcalc(p, b, pgc, UHo, VHo, WHo, WLo, 1);

    stage_rest(p, b, pgc, UHo, VHo, WHo, WLo, alpha, iter, finalize);
}

void sflow_momentum_func::stage_rest(lexer *p, fdm2D *b, ghostcell *pgc, slice &UHo, slice &VHo, slice &WHo, slice &WLo, double alpha, int iter, bool finalize)
{
    // direct forcing
    psfdf->forcing(p, b, pgc, p6dof, iter, alpha, UHo, VHo, WHo, WLo, finalize);

    // non-hydrostatic pressure (mesh refinement: solved later on all grids together)
    if(nh_defer && nhp == 1)
    {
        nhUH = &UHo;
        nhVH = &VHo;
        nhWH = &WHo;
        nhWL = &WLo;
        nhUn = &Un;
        nhVn = &Vn;
        nh_alpha = alpha;
        return;
    }

    ppress->start(p, b, pgc, ppoissonsolv, pflow, UHo, VHo, WHo, WLo, Un, Vn, alpha);

    stage_finish(p, b, pgc, UHo, VHo, WHo, WLo);
}

// Boussinesq: V of dry cells cleared, rows of the u_a line systems
void sflow_momentum_func::bous_prepare(lexer *p, fdm2D *b, ghostcell *pgc, slice &UH, slice &VH, slice &WL)
{
    SLICELOOP4
    if(p->wet[IJ] == 0)
    {
        UH(i, j) = 0.0;
        VH(i, j) = 0.0;
    }

    pbous->invert_prepare(p, b, pgc, UH, VH, WL);
}

void sflow_momentum_func::bous_resume(lexer *p, fdm2D *b, ghostcell *pgc)
{
    bous_solved = true;
    velcalc(p, b, pgc, *nhUH, *nhVH, *nhWH, *nhWL, 1);
    bous_solved = false;

    stage_rest(p, b, pgc, *nhUH, *nhVH, *nhWH, *nhWL, nh_alpha, df_iter, df_finalize);
}

void sflow_momentum_func::stage_finish(lexer *p, fdm2D *b, ghostcell *pgc, slice &UHo, slice &VHo, slice &WHo, slice &WLo)
{
    velcalc(p, b, pgc, UHo, VHo, WHo, WLo, 0);

    // relaxation zones
    if(bous == 0)
    {
        pflow->um_relax(p, pgc, b->U, UHo, WLo);
        pflow->vm_relax(p, pgc, b->V, VHo, WLo);
        pflow->wm_relax(p, pgc, b->W, WHo, WLo);
        pflow->pm_relax(p, pgc, b->press);
    }

    // Boussinesq: relax u_a (targets at z_a), then V from u_a where it changed
    if(bous == 1)
    {
        pbous->save(p, b);
        pflow->um_relax(p, pgc, b->UA, UHo, WLo);
        pflow->vm_relax(p, pgc, b->VA, VHo, WLo);
        vel_bc(p, b, pgc, b->UA, b->VA, b->W);
        pbous->forward(p, b, pgc, UHo, VHo, WLo, 0);
    }

    velcalc(p, b, pgc, UHo, VHo, WHo, WLo, 2);
}

void sflow_momentum_func::reconstruct(lexer *p, fdm2D *b, ghostcell *pgc, slice &WL, slice &UH, slice &VH, slice &WH)
{
    starttime = pgc->timer();

    // the wet and dry cells of the stage for the reconstruction
    precon->prepare(p);

    // eta and face water depth
    if(wbpatch == 0)
    {
        precon->reconstruct_x(p, pgc, b, b->eta, b->ETAs, b->ETAn);
        precon->reconstruct_y(p, pgc, b, b->eta, b->ETAe, b->ETAw);
    }

    // X 402 1: reconstruct the pressure-head surface zeta = eta - pbh, which is flat under a
    // hull at rest, and recover eta at the faces with the face pressure head (arithmetic mean,
    // the same as in sflow_flux_build_f and the hydrostatic source); then the HLL dissipation
    // (Dn - Ds = zeta_n - zeta_s) and the hydrostatic flux vanish for the equilibrium depression
    if(wbpatch == 1)
    {
        for(i = p->imin; i < p->imin + p->imax; ++i)
            for(j = p->jmin; j < p->jmin + p->jmax; ++j)
                zeta(i, j) = b->eta(i, j) - b->pbh(i, j);

        precon->reconstruct_x(p, pgc, b, zeta, b->ETAs, b->ETAn);
        precon->reconstruct_y(p, pgc, b, zeta, b->ETAe, b->ETAw);

        double ps;

        SLICELOOP1
        {
            ps = 0.5 * (b->pbh(i, j) + b->pbh(i + 1, j));
            b->ETAs(i, j) += ps;
            b->ETAn(i, j) += ps;
        }

        if(p->j_dir == 1)
            SLICELOOP2
            {
                ps = 0.5 * (b->pbh(i, j) + b->pbh(i, j + 1));
                b->ETAe(i, j) += ps;
                b->ETAw(i, j) += ps;
            }
    }

    precon->reconstruct_WL(p, pgc, b);

    // velocities: only the normal components enter the signal speeds and fluxes
    precon->reconstruct_x(p, pgc, b, b->U, b->Us, b->Un);
    precon->reconstruct_y(p, pgc, b, b->V, b->Ve, b->Vw);

    // curvilinear grid: both components on both faces, then the normal velocity of the faces
    if(p->geo_curv == 1)
    {
        precon->reconstruct_x(p, pgc, b, b->V, b->Vs, b->Vn);
        precon->reconstruct_y(p, pgc, b, b->U, b->Ue, b->Uw);
        sflow_curv::normal_velocities(p, b);
    }

    // HLLC (A 225 2): the tangential velocities of the faces (sflow_HLL::HLLC_x/HLLC_y)
    if(p->A225 == 2 && p->geo_curv != 1)
    {
        if(p->j_dir == 1)
        {
            precon->reconstruct_x(p, pgc, b, b->V, b->Vs, b->Vn);
            precon->reconstruct_y(p, pgc, b, b->U, b->Ue, b->Uw);
        }

        if(nhp == 1 && p->A214 == 1)
        {
            precon->reconstruct_x(p, pgc, b, b->W, b->Ws, b->Wn);

            if(p->j_dir == 1)
                precon->reconstruct_y(p, pgc, b, b->W, b->We, b->Ww);
        }
    }

    // conserved variables (Boussinesq: volume flux M instead of V)
    slice &UHf = (bous == 1) ? b->MX : UH;
    slice &VHf = (bous == 1) ? b->MY : VH;

    precon->reconstruct_x(p, pgc, b, UHf, b->UHs, b->UHn);
    precon->reconstruct_y(p, pgc, b, UHf, b->UHe, b->UHw);

    if(p->j_dir == 1)
    {
        precon->reconstruct_x(p, pgc, b, VHf, b->VHs, b->VHn);
        precon->reconstruct_y(p, pgc, b, VHf, b->VHe, b->VHw);
    }

    // Boussinesq: the conserved variable V for the HLL dissipation term (FUNWAVE-TVD)
    if(bous == 1)
    {
        precon->reconstruct_x(p, pgc, b, UH, b->QUs, b->QUn);
        precon->reconstruct_y(p, pgc, b, UH, b->QUe, b->QUw);

        if(p->j_dir == 1)
        {
            precon->reconstruct_x(p, pgc, b, VH, b->QVs, b->QVn);
            precon->reconstruct_y(p, pgc, b, VH, b->QVe, b->QVw);
        }
    }

    if(nhp == 1 && p->A214 == 1)
    {
        precon->reconstruct_x(p, pgc, b, WH, b->WHs, b->WHn);
        precon->reconstruct_y(p, pgc, b, WH, b->WHe, b->WHw);
    }

    // wetdry
    pfsf->wetdry_fluxes(p, b, pgc, WL);

    // signal speeds
    pss->signal_speed_update(p, pgc, b, b->Us, b->Un, b->Ve, b->Vw, b->Ds, b->Dn, b->De, b->Dw);

    p->recontime += pgc->timer() - starttime;
}

void sflow_momentum_func::velcalc(lexer *p, fdm2D *b, ghostcell *pgc, slice &UH, slice &VH, slice &WH, slice &WL, int mode)
{
    // mode 0: interior cells, 1: + ghost cells, 2: + ghost cells + staggered diagnostics
    // Froude number limiter: A 531 in every wet cell; with in- and outflow (B 60) 0.1 A 531 in the thin water (below
    // A 232) next to a dry cell, the wetting and drying edge of a river. In deep water next to a dry cell (a steep
    // bank, a wall of dry cells, a narrow channel) the flow is not limited there: with A 531 3 it stayed at Fr 0.3,
    // and a river steeper than that lost the discharge of its bank cells (a channel two cells wide at Fr 0.77 ran at
    // 1.9 times the normal depth). REEF3D::HYDRO rain and point sources (R 10, R 40): at every depth as before (sheet
    // flow down steep dry banks)
    const double g = fabs(p->W22);
    const bool hwet = hydro_sflow::wetting(p);
    double lim, fac;

    // Boussinesq: UH,VH hold V; u_a from V (after the momentum update), then M and U=M/H
    if(bous == 1)
    {
        if(mode == 1 || (mode == 0 && p->X10 > 0))
        {
            if(!bous_solved)
            {
                bous_prepare(p, b, pgc, UH, VH, WL);
                pbous->invert_solve(p, b, psolv, pgc);
            }

            vel_bc(p, b, pgc, b->UA, b->VA, b->W);
        }

        pbous->flux(p, b, pgc, WL);

        SLICELOOP4
        {
            if(p->wet[IJ] == 1)
            {
                lim = p->A531 * WL(i, j) * sqrt(g * WL(i, j));

                if(p->B60 >= 1 && (WL(i, j) < p->A232 || hwet))
                    if(p->wet[Ip1J] == 0 || p->wet[Im1J] == 0 || p->wet[IJp1] == 0 || p->wet[IJm1] == 0)
                        lim *= 0.1;

                // limit M and scale V and u_a consistently (V is the prognostic variable)
                if(fabs(b->MX(i, j)) > lim)
                {
                    fac = lim / fabs(b->MX(i, j));
                    b->MX(i, j) *= fac;
                    b->UA(i, j) *= fac;
                    UH(i, j) *= fac;
                }

                if(fabs(b->MY(i, j)) > lim)
                {
                    fac = lim / fabs(b->MY(i, j));
                    b->MY(i, j) *= fac;
                    b->VA(i, j) *= fac;
                    VH(i, j) *= fac;
                }

                b->U(i, j) = b->MX(i, j) / WLVL;
                b->V(i, j) = b->MY(i, j) / WLVL * p->y_dir;
                b->W(i, j) = 0.0;
                WH(i, j) = 0.0;
            }

            if(p->wet[IJ] == 0)
            {
                UH(i, j) = 0.0;
                VH(i, j) = 0.0;
                WH(i, j) = 0.0;
                b->MX(i, j) = 0.0;
                b->MY(i, j) = 0.0;
                b->UA(i, j) = 0.0;
                b->VA(i, j) = 0.0;
                b->U(i, j) = 0.0;
                b->V(i, j) = 0.0;
                b->W(i, j) = 0.0;
            }
        }

        if(mode >= 1)
            ghostcells(p, b, pgc, UH, VH, WH, WL);

        if(mode >= 2)
            face_velocities(p, b, pgc, WL);

        return;
    }

    // Cartesian grid: the limiter per component, over the arrays of the slices
    if(p->geo_curv != 1)
    {
        const int nj = p->jmax;
        const int *const flag = p->flagslice4, *const wet = p->wet;
        const double *const wl = WL.V;
        double *const uh = UH.V, *const vh = VH.V, *const wh = WH.V;
        double *const U = b->U.V, *const V = b->V.V, *const W = b->W.V;
        const double a531 = p->A531, a232 = p->A232, a244 = p->A244;
        const bool edge = (p->B60 >= 1);

        for(int ii = 0; ii < p->knox; ++ii)
        {
            const int q0 = (ii - p->imin) * nj - p->jmin;

            for(int q = q0; q < q0 + p->knoy; ++q)
                if(flag[q] > 0)
                {
                    const double h = wl[q];
                    const int w = wet[q];

                    if(w == 1)
                    {
                        lim = a531 * h * sqrt(g * h);

                        uh[q] = MAX(MIN(uh[q], lim), -lim);
                        vh[q] = MAX(MIN(vh[q], lim), -lim);
                        wh[q] = MAX(MIN(wh[q], lim), -lim);
                    }

                    if(edge && (h < a232 || hwet))
                        if(wet[q + nj] == 0 || wet[q - nj] == 0 || wet[q + 1] == 0 || wet[q - 1] == 0)
                        {
                            lim = 0.1 * a531 * h * sqrt(g * h);

                            uh[q] = MAX(MIN(uh[q], lim), -lim);
                            vh[q] = MAX(MIN(vh[q], lim), -lim);
                            wh[q] = MAX(MIN(wh[q], lim), -lim);
                        }

                    // velocities
                    if(w == 1)
                    {
                        const double hv = fabs(h) > a244 ? h : 1.0e20;

                        U[q] = uh[q] / hv;
                        V[q] = vh[q] / hv * p->y_dir;
                        W[q] = wh[q] / hv;
                    }

                    if(w == 0)
                    {
                        uh[q] = 0.0;
                        vh[q] = 0.0;
                        wh[q] = 0.0;

                        U[q] = 0.0;
                        V[q] = 0.0;
                        W[q] = 0.0;
                    }
                }
        }
    }

    else
        SLICELOOP4
        {
            // Froude number limiter
            // curvilinear grid: on the magnitude of the horizontal discharge (independent of the
            // orientation of the grid), Cartesian grid: per component
            if(p->geo_curv == 1)
            {
                if(p->wet[IJ] == 1)
                {
                    lim = p->A531 * WL(i, j) * sqrt(g * WL(i, j));

                    if(p->B60 >= 1 && (WL(i, j) < p->A232 || hwet))
                        if(p->wet[Ip1J] == 0 || p->wet[Im1J] == 0 || p->wet[IJp1] == 0 || p->wet[IJm1] == 0)
                            lim *= 0.1;

                    fac = sqrt(UH(i, j) * UH(i, j) + VH(i, j) * VH(i, j));

                    if(fac > lim)
                    {
                        fac = lim / fac;
                        UH(i, j) *= fac;
                        VH(i, j) *= fac;
                    }

                    WH(i, j) = MAX(MIN(WH(i, j), lim), -lim);
                }
            }

            else
            {
                if(p->wet[IJ] == 1)
                {
                    lim = p->A531 * WL(i, j) * sqrt(g * WL(i, j));

                    UH(i, j) = MAX(MIN(UH(i, j), lim), -lim);
                    VH(i, j) = MAX(MIN(VH(i, j), lim), -lim);
                    WH(i, j) = MAX(MIN(WH(i, j), lim), -lim);
                }

                if(p->B60 >= 1 && (WL(i, j) < p->A232 || hwet))
                    if(p->wet[Ip1J] == 0 || p->wet[Im1J] == 0 || p->wet[IJp1] == 0 || p->wet[IJm1] == 0)
                    {
                        lim = 0.1 * p->A531 * WL(i, j) * sqrt(g * WL(i, j));

                        UH(i, j) = MAX(MIN(UH(i, j), lim), -lim);
                        VH(i, j) = MAX(MIN(VH(i, j), lim), -lim);
                        WH(i, j) = MAX(MIN(WH(i, j), lim), -lim);
                    }
            }

            // velocities
            if(p->wet[IJ] == 1)
            {
                b->U(i, j) = UH(i, j) / WLVL;
                b->V(i, j) = VH(i, j) / WLVL * p->y_dir;
                b->W(i, j) = WH(i, j) / WLVL;
            }

            if(p->wet[IJ] == 0)
            {
                UH(i, j) = 0.0;
                VH(i, j) = 0.0;
                WH(i, j) = 0.0;

                b->U(i, j) = 0.0;
                b->V(i, j) = 0.0;
                b->W(i, j) = 0.0;
            }
        }

    if(mode >= 1)
        ghostcells(p, b, pgc, UH, VH, WH, WL);

    if(mode >= 2)
        face_velocities(p, b, pgc, WL);
}

void sflow_momentum_func::mpi4(lexer *p, ghostcell *pgc, slice &f)
{
    // MPI exchange only, physical ghost cells are set in ghostcells()
    if(p->mpi_size > 1)
    {
        pgc->gcslparax(p, f, 4);
        pgc->gcslparacox(p, f, gcval_u);
    }
}

void sflow_momentum_func::ghost_velocities(lexer *p, fdm2D *b, ghostcell *pgc)
{
    vel_bc(p, b, pgc, b->U, b->V, b->W);
}

void sflow_momentum_func::vel_bc(lexer *p, fdm2D *b, ghostcell *pgc, slice &u, slice &v, slice &w)
{
    int cs, bc;

    // MPI
    mpi4(p, pgc, u);

    if(p->j_dir == 1)
        mpi4(p, pgc, v);

    if(nhp == 1)
        mpi4(p, pgc, w);

    // physical boundaries: velocities
    const bool ysk = gcsl_yskip(p);  // (one cell in y: the y sides skipped, gcsl_yskip.h)
    GCSL4LOOP
    {
        i = p->gcbsl4[n][0];
        j = p->gcbsl4[n][1];
        cs = p->gcbsl4[n][3];
        bc = p->gcbsl4[n][4];
        gd = ghost_depth(p, n);
        if(ysk && (cs == 2 || cs == 3))
            continue;

        // iowave Riemann / Flather / clamped edges (B 520 methods 3-6): ghost cells set by ioflow
        if((cs == 1 && p->open_xm == 1) || (cs == 4 && p->open_xp == 1) || (cs == 3 && p->open_ym == 1) || (cs == 2 && p->open_yp == 1))
            continue;

        // patch inlets: velocities set by patchBC (w zero gradient), patch outlets: zero gradient
        if(patch_inlet(bc))
        {
            neumann(p, w, cs);
            continue;
        }

        if(patch_outlet(bc))
        {
            neumann(p, u, cs);
            neumann(p, v, cs);
            neumann(p, w, cs);
            continue;
        }

        // in- and outflow sides: on a Cartesian grid any side (ioflow, gcsl_side), on a curvilinear grid the i sides
        const bool ioside_in = (cs == 1 || p->geo_curv == 0);
        const bool ioside_out = (cs == 4 || p->geo_curv == 0);

        // inflow side
        if(ioside_in && (bc == 1 || bc == 6))
        {
            if(inflow_flag == 0)
            {
                // relaxation zone: zero gradient, otherwise closed
                if(p->B98 == 2)
                {
                    neumann(p, u, cs);
                    neumann(p, v, cs);
                    neumann(p, w, cs);
                }

                else
                {
                    wall_bc(p, u, v, w, cs);
                }
            }
            continue;
        }

        // outflow side
        if(ioside_out && (bc == 2 || bc == 7 || bc == 8))
        {
            // active wave absorption (outflow_flag==1): ghost cells are set by ioflow

            if(outflow_flag == 2)
            {
                neumann(p, u, cs);
                neumann(p, v, cs);
                neumann(p, w, cs);
                outflow_clip(p, u, v, cs);
            }

            if(outflow_flag == 0)
            {
                wall_bc(p, u, v, w, cs);
            }
            continue;
        }

        // walls, free slip
        wall_bc(p, u, v, w, cs);
    }
}

void sflow_momentum_func::wall_bc(lexer *p, slice &u, slice &v, slice &w, int cs)
{
    // free slip: the normal velocity is reversed (curvilinear grid: normal of the wall face)
    if(p->geo_curv == 1)
    {
        sflow_curv::wall_mirror(p, u, v, i, j, cs, gd);
        mirror(p, w, cs, 1.0);
        return;
    }

    if(cs == 1 || cs == 4)
    {
        mirror(p, u, cs, -1.0);
        mirror(p, v, cs, 1.0);
        mirror(p, w, cs, 1.0);
    }

    if(cs == 2 || cs == 3)
    {
        mirror(p, u, cs, 1.0);
        mirror(p, v, cs, -1.0);
        mirror(p, w, cs, 1.0);
    }
}

void sflow_momentum_func::ghostcells(lexer *p, fdm2D *b, ghostcell *pgc, slice &UH, slice &VH, slice &WH, slice &WL)
{
    int cs;
    double wlg;

    // MPI
    mpi4(p, pgc, UH);

    if(p->j_dir == 1)
        mpi4(p, pgc, VH);

    if(nhp == 1)
        mpi4(p, pgc, WH);

    // velocities
    vel_bc(p, b, pgc, b->U, b->V, b->W);

    // REEF3D::SEASTATE surfbeat: long-wave boundary (A 770 1)
    if(b->wave != nullptr)
        b->wave->ghostcells(p, b);

    // Boussinesq: reference level velocity and volume flux
    if(bous == 1)
    {
        vel_bc(p, b, pgc, b->UA, b->VA, b->W);

        mpi4(p, pgc, b->MX);

        if(p->j_dir == 1)
            mpi4(p, pgc, b->MY);
    }

    // physical boundaries: conserved variables from the ghost velocities and water depth
    // (flat indices: the cells of all slices of the grid share one layout)
    const int sx = p->jmax;
    double *eta = b->eta.V, *dep = b->depth.V, *U = b->U.V, *V = b->V.V, *W = b->W.V;
    double *wl = WL.V, *uh = UH.V, *vh = VH.V, *wh = WH.V;
    double *mx = b->MX.V, *my = b->MY.V;
    const bool ysk = gcsl_yskip(p);  // (one cell in y: the y sides skipped, gcsl_yskip.h)
    GCSL4LOOP
    {
        i = p->gcbsl4[n][0];
        j = p->gcbsl4[n][1];
        cs = p->gcbsl4[n][3];
        gd = ghost_depth(p, n);
        if(ysk && (cs == 2 || cs == 3))
            continue;

        const int d = (cs == 1) ? -sx : (cs == 4) ? sx
                                    : (cs == 2)   ? 1
                                                  : -1;
        const long c0 = (long)(i - p->imin) * sx + (j - p->jmin);

        for(q = 1; q <= gd; ++q)
        {
            const long c = c0 + (long)q * d;

            wlg = MAX(eta[c] + dep[c], 0.0);

            wl[c] = wlg;
            uh[c] = U[c] * wlg;
            vh[c] = V[c] * wlg;
            wh[c] = W[c] * wlg;

            if(bous == 1)
            {
                mx[c] = U[c] * wlg;
                my[c] = V[c] * wlg;
            }
        }
    }
}

// ghost cells written behind boundary entry n: three, or the solid depth when a solid inside the
// domain is only one or two cells thick (the fluid cells behind it are not overwritten)
int sflow_momentum_func::ghost_depth(lexer *p, int n)
{
    const int d = p->gcbsl4[n][2];

    return (d > 0 && d < 3) ? d : 3;
}

void sflow_momentum_func::mirror(lexer *p, slice &f, int cs, double sgn)
{
    // symmetric (sgn=1) or antisymmetric (sgn=-1) extension across the boundary face
    // (ghost q+1 from the cell q inside; d: the step outwards)
    const int d = (cs == 1) ? -p->jmax : (cs == 4) ? p->jmax
                                     : (cs == 2)   ? 1
                                                   : -1;
    double *c = &f(i, j);
    for(q = 0; q < gd; ++q)
        c[(q + 1) * d] = sgn * c[-q * d];
}

// outflow with a water level (B 60 1, F 62; the open face G 54 b 2 of a block): the ghost velocities are zero-gradient
// while the flow leaves; where it would enter, their normal component is zero (a wall for the backflow). An eddy or a
// separation that reaches the outlet otherwise draws water and momentum in through it without bound
void sflow_momentum_func::outflow_clip(lexer *p, slice &u, slice &v, int cs)
{
    // the outward normal of the side (curvilinear grid: of the face)
    const gcsl_side sd(cs);
    double nx = sd.xdir() ? 1.0 : 0.0, ny = sd.xdir() ? 0.0 : 1.0, len;
    if(p->geo_curv == 1)
        sflow_curv::normal(p, sd.xdir() ? 1 : 2, sd.fi(i), sd.fj(j), nx, ny, len);

    nx *= -sd.inward();
    ny *= -sd.inward();

    for(q = 1; q <= gd; ++q)
    {
        const int a = sd.gi(i, q), c = sd.gj(j, q);
        const double un = u(a, c) * nx + v(a, c) * ny;
        if(un < 0.0)
        {
            u(a, c) -= un * nx;
            v(a, c) -= un * ny;
        }
    }
}

void sflow_momentum_func::neumann(lexer *p, slice &f, int cs)
{
    const int d = (cs == 1) ? -p->jmax : (cs == 4) ? p->jmax
                                     : (cs == 2)   ? 1
                                                   : -1;
    double *c = &f(i, j);
    for(q = 0; q < gd; ++q)
        c[(q + 1) * d] = c[0];
}

void sflow_momentum_func::face_velocities(lexer *p, fdm2D *b, ghostcell *pgc, slice &WL)
{
    // staggered diagnostics for the sediment, turbulence, printing and ioflow modules
    {
        const int nj = p->jmax;
        const int *const wet = p->wet, *const flag1 = p->flagslice1, *const flag2 = p->flagslice2, *const flag4 = p->flagslice4;
        const double *const U = b->U.V, *const V = b->V.V, *const W = b->W.V, *const wl = WL.V;
        double *const P = b->P.V, *const Q = b->Q.V, *const hx = b->hx.V, *const hy = b->hy.V, *const ws = b->ws.V;
        const int ie = p->knox - p->ulast;
        const int je = p->knoy - p->vlast;

        for(int ii = 0; ii < p->knox; ++ii)
        {
            const int q0 = (ii - p->imin) * nj - p->jmin;

            if(ii < ie)
                for(int q = q0; q < q0 + p->knoy; ++q)
                    if(flag1[q] > 0)
                    {
                        P[q] = (wet[q] == 1 && wet[q + nj] == 1) ? 0.5 * (U[q] + U[q + nj]) : 0.0;
                        hx[q] = MAX(0.5 * (wl[q] + wl[q + nj]), 0.0);
                    }

            for(int q = q0; q < q0 + je; ++q)
                if(flag2[q] > 0)
                {
                    Q[q] = (wet[q] == 1 && wet[q + 1] == 1) ? 0.5 * (V[q] + V[q + 1]) : 0.0;
                    hy[q] = MAX(0.5 * (wl[q] + wl[q + 1]), 0.0);
                }

            for(int q = q0; q < q0 + p->knoy; ++q)
                if(flag4[q] > 0)
                    ws[q] = W[q];
        }
    }

    pgc->gcsl_start1(p, b->P, gcval_u);

    // in- and outflow faces (discharge diagnostics Qin2D, Qout2D) on the side of the boundary cell:
    // x-faces P on x-/x+ (sides 1, 4), y-faces Q on y-/y+ (sides 3, 2); before the ghost cells of Q (the ghost faces
    // of the y edges of a multi-block grid follow them) and again after them (the boundary face itself)
    auto io_faces = [&]()
    {
        for(n = 0; n < p->gcslin_count; n++)
        {
            i = p->gcslin[n][0];
            j = p->gcslin[n][1];

            const gcsl_side sd(p->gcslin[n][3]);

            if(sd.xdir())
                b->P(sd.fi(i), j) = b->U(sd.gi(i), j);

            else
                b->Q(i, sd.fj(j)) = b->V(i, sd.gj(j));
        }

        for(n = 0; n < p->gcslout_count; n++)
        {
            i = p->gcslout[n][0];
            j = p->gcslout[n][1];

            const gcsl_side sd(p->gcslout[n][3]);

            if(sd.xdir())
                b->P(sd.fi(i), j) = (p->wet[IJ] == 1) ? 0.5 * (b->U(i, j) + b->U(sd.gi(i), j)) : 0.0;

            else
                b->Q(i, sd.fj(j)) = (p->wet[IJ] == 1) ? 0.5 * (b->V(i, j) + b->V(i, sd.gj(j))) : 0.0;
        }
    };

    io_faces();

    pgc->gcsl_start2(p, b->Q, gcval_v);

    io_faces();

    // patch in- and outlets (B 440): the normal velocity of the boundary face from the cell and its ghost cell
    // (the ghost cells of the inlets set by patchBC, of the outlets zero gradient); the wall treatment of
    // gcsl_start1/2 would leave 0 there: a spurious shear in the production of k-eps / k-omega and no inflow
    // in the convection of the turbulence and the sediment
    GCSL4LOOP
    if(patch_bc(p->gcbsl4[n][4]))
    {
        i = p->gcbsl4[n][0];
        j = p->gcbsl4[n][1];
        int cs = p->gcbsl4[n][3];

        if(cs == 1)
            b->P(i - 1, j) = (p->wet[IJ] == 1) ? 0.5 * (b->U(i, j) + b->U(i - 1, j)) : 0.0;

        if(cs == 4)
            b->P(i, j) = (p->wet[IJ] == 1) ? 0.5 * (b->U(i, j) + b->U(i + 1, j)) : 0.0;

        if(cs == 3)
            b->Q(i, j - 1) = (p->wet[IJ] == 1) ? 0.5 * (b->V(i, j) + b->V(i, j - 1)) : 0.0;

        if(cs == 2)
            b->Q(i, j) = (p->wet[IJ] == 1) ? 0.5 * (b->V(i, j) + b->V(i, j + 1)) : 0.0;
    }

    pgc->gcsl_start4(p, b->ws, gcval_w);
    pgc->gcsl_start1(p, b->hx, gcval_eta);
    pgc->gcsl_start2(p, b->hy, gcval_eta);
}

void sflow_momentum_func::irhs(lexer *p, fdm2D *b)
{
    SLICELOOP4
    {
        b->F(i, j) += b->Fext(i, j);
        b->Fext(i, j) = 0.0;
    }
}

void sflow_momentum_func::jrhs(lexer *p, fdm2D *b)
{
    SLICELOOP4
    {
        b->G(i, j) += b->Gext(i, j);
        b->Gext(i, j) = 0.0;
    }
}

void sflow_momentum_func::krhs(lexer *p, fdm2D *b)
{
    SLICELOOP4
    {
        b->H(i, j) += b->Hext(i, j);
        b->Hext(i, j) = 0.0;
    }
}

void sflow_momentum_func::clearrhs(lexer *p, fdm2D *b)
{
    SLICELOOP4
    {
        b->F(i, j) = 0.0;
        b->G(i, j) = 0.0;
        b->H(i, j) = 0.0;
    }
}

// S 98: the dispersion of the main-flow momentum by the spiral flow of the bends (the secondary flow of Delft3D-FLOW,
// Kalkwijk & Booij 1986): the spiral flow carries the faster water near the surface outwards and the slower water
// near the bed inwards, a flux of streamwise momentum towards the outer bank.  In streamline coordinates (s along the
// depth-averaged velocity, n to the left) the depth-integrated dispersion M_sn = M_ns = -beta h |U| I, M_ss = M_nn = 0,
// with the intensity I of the spiral flow (positive in bends to the left; sediment S 95: the equilibrium h |U| K_c, or
// the lagged one of S 95 2; fixed bed, S 10 0 or S 95 0: the equilibrium h |U| K_c of spiral_intensity) and beta = S98 (5 a - 15.6 a^2 + 37.5 a^3), a = sqrt(g)/(kappa C) <= 0.5, C from the
// Manning roughness of the bed (A 218 1).  Cartesian: M_xx = 2 beta h I u v/|U|, M_yy = -M_xx, M_xy = -beta h I
// (u^2 - v^2)/|U|; the source of the momentum h u_i is -div M_i (finite volumes over the cell faces, closed at walls
// and dry cells).  comp 0: F (x), 1: G (y)
void sflow_momentum_func::spiral_source(lexer *p, fdm2D *b, ghostcell *pgc, slice &WL, int comp)
{
    // fixed bed: the intensity from the velocities of the stage (the x-component computes it, the y-component uses it)
    if(comp == 0 && !(p->S10 > 0 && p->S95 > 0))
        spiral_intensity(p, b, pgc, WL);

    const double g = fabs(p->W22), kappa = 0.4;
    auto qq = [&](int a, int c)
    { return (a - p->imin) * p->jmax + (c - p->jmin); };
    auto open = [&](int a, int c)
    { const int q = qq(a,c); return p->flagslice4[q]>0 && p->wet[q]==1; };

    // the dispersion tensor of the cells and their first ghost layer (xx, xy, yy), once per stage: the x-component
    // computes it, the y-component uses it
    if(comp == 0)
    {
        const size_t nq = (size_t)p->imax * p->jmax;
        if(spm.size() != 3 * nq)
            spm.assign(3 * nq, 0.0);

        for(int a = -1; a < p->knox + 1; ++a)
            for(int c = -1; c < p->knoy + 1; ++c)
            {
                const int q = qq(a, c);
                double mxx = 0.0, mxy = 0.0, myy = 0.0;
                const double u = b->U(a, c), v = b->V(a, c), h = WL(a, c);
                const double U = sqrt(u * u + v * v);

                if(U >= 1.0e-6 && h >= 1.0e-6)
                {
                    const double n = pow(b->ks(a, c), 1.0 / 6.0) / 20.0;
                    const double C = pow(h, 1.0 / 6.0) / MAX(n, 1.0e-10);
                    const double al = MIN(sqrt(g) / (kappa * C), 0.5);
                    const double beta = p->S98 * (5.0 * al - 15.6 * al * al + 37.5 * al * al * al);
                    const double I = b->spiral(a, c);
                    mxx = 2.0 * beta * h * I * u * v / U;
                    myy = -mxx;
                    mxy = -beta * h * I * (u * u - v * v) / U;
                }

                spm[3 * q] = mxx;
                spm[3 * q + 1] = mxy;
                spm[3 * q + 2] = myy;
            }
    }

    // the flux of momentum component comp through the face between (a,c) and its +dir neighbour, per unit length
    auto fflux = [&](int dir, int a, int c, double nx, double ny) -> double
    {
        const int a2 = a + (dir == 1 ? 1 : 0), c2 = c + (dir == 2 ? 1 : 0);
        if(!open(a, c) || !open(a2, c2))
            return 0.0;
        const int q1 = qq(a, c), q2 = qq(a2, c2);
        const double mxx = 0.5 * (spm[3 * q1] + spm[3 * q2]), mxy = 0.5 * (spm[3 * q1 + 1] + spm[3 * q2 + 1]), myy = 0.5 * (spm[3 * q1 + 2] + spm[3 * q2 + 2]);
        return (comp == 0) ? mxx * nx + mxy * ny : mxy * nx + myy * ny;
    };

    double nx, ny;

    SLICELOOP4
    WETDRY
    {
        double div;

        if(p->geo_curv == 1)
        {
            double fe, fw, fn, fs, le, lw, ln, ls;
            sflow_curv::normal(p, 1, i, j, nx, ny, le);
            fe = fflux(1, i, j, nx, ny);
            sflow_curv::normal(p, 1, i - 1, j, nx, ny, lw);
            fw = fflux(1, i - 1, j, nx, ny);
            sflow_curv::normal(p, 2, i, j, nx, ny, ln);
            fn = fflux(2, i, j, nx, ny);
            sflow_curv::normal(p, 2, i, j - 1, nx, ny, ls);
            fs = fflux(2, i, j - 1, nx, ny);
            div = (fe * le - fw * lw + (fn * ln - fs * ls) * p->y_dir) / p->AREA2D[IJ];
        }
        else
        {
            div = (fflux(1, i, j, 1.0, 0.0) - fflux(1, i - 1, j, 1.0, 0.0)) / p->DXN[IP] + (fflux(2, i, j, 0.0, 1.0) - fflux(2, i, j - 1, 0.0, 1.0)) / p->DYN[JP] * p->y_dir;
        }

        if(comp == 0)
            b->F(i, j) -= div;
        else
            b->G(i, j) -= div;
    }
}

// S 98 without the sediment module (S 10 0 or S 95 0, fixed bed): the intensity of the spiral flow with adaptation, as
// S 95 2 of the sediment (sediment_exner_lag.cpp; Kalkwijk & Booij 1986, the form of Delft3D):
//     I + L_a s.grad(I) = I_e,   I_e = h |U| K_c,   L_a = S97 (m - 1) h / (2 kappa^2),   m = kappa C/sqrt(g)
// K_c = u x (u.grad u)/|u|^3 the signed curvature of the streamlines of the depth-averaged velocity (positive turning
// left), C = h^(1/6)/n of the Manning roughness, at most 100.  First-order upwind along s = u/|u|, Gauss-Seidel with
// alternating sweep directions from the intensity of the last stage, the ghost cells exchanged after every sweep, to
// convergence (at most S 49 sweeps).  The equilibrium I_e alone (curvature from the velocity gradients, its divergence
// in the momentum: third derivatives of the velocity) gives grid-scale wiggles; the relaxation along the flow is the
// smoothing of the bend.  Refined patches (spiral_lag 0): I = I_e in the cells and their first ghost layer.
void sflow_momentum_func::spiral_intensity(lexer *p, fdm2D *b, ghostcell *pgc, slice &WL)
{
    const double g = fabs(p->W22), kappa = 0.4;
    auto qq = [&](int a, int d)
    { return (a - p->imin) * p->jmax + (d - p->jmin); };
    auto fluid = [&](int a, int d)
    { const int q=qq(a,d); return p->flagslice4[q]>0 && p->wet[q]==1; };

    auto cgrad = [&](slice &f, int a, int d, double &gx, double &gy)
    {
        const double fc = f(a, d);
        const double fE = fluid(a + 1, d) ? f(a + 1, d) : fc, fW = fluid(a - 1, d) ? f(a - 1, d) : fc;
        const double fN = fluid(a, d + 1) ? f(a, d + 1) : fc, fS = fluid(a, d - 1) ? f(a, d - 1) : fc;

        if(p->geo_curv == 1)
            sflow_curv::grad5(p, a, d, fE, fW, fN, fS, gx, gy);

        else
        {
            gx = (fE - fW) / (p->DXP[a + marge] + p->DXP[a - 1 + marge]);
            gy = (p->j_dir == 1) ? (fN - fS) / (p->DYP[d + marge] + p->DYP[d - 1 + marge]) : 0.0;
        }
    };

    const size_t nq = (size_t)p->imax * p->jmax;
    if(spie.size() != nq)
        spie.assign(nq, 0.0);

    // the equilibrium intensity in the cells and their first ghost layer
    for(int a = -1; a < p->knox + 1; ++a)
        for(int d = -1; d < p->knoy + 1; ++d)
        {
            const int q = qq(a, d);
            spie[q] = 0.0;

            if(!fluid(a, d) || p->j_dir == 0)
                continue;

            const double u = b->U(a, d), v = b->V(a, d);
            const double U = sqrt(u * u + v * v);
            const double h = MAX(WL(a, d), 0.0);

            if(U < 1.0e-4)
                continue;

            double ux, uy, vx, vy;
            cgrad(b->U, a, d, ux, uy);
            cgrad(b->V, a, d, vx, vy);

            const double curv = (u * u * vx + u * v * vy - u * v * ux - v * v * uy) / (U * U * U);

            spie[q] = h * U * curv;
        }

    if(!spiral_lag || p->S97 <= 0.0)
    {
        for(int a = -1; a < p->knox + 1; ++a)
            for(int d = -1; d < p->knoy + 1; ++d)
                b->spiral(a, d) = spie[qq(a, d)];
        return;
    }

    // the upwind coefficients L_a s per index direction (curvilinear: the contravariant components of s)
    if(spcx.size() != nq)
    {
        spcx.assign(nq, 0.0);
        spcy.assign(nq, 0.0);
    }

    double imax_e = 0.0;

    SLICELOOP4
    {
        const int q = qq(i, j);
        spcx[q] = spcy[q] = 0.0;

        if(!fluid(i, j))
        {
            b->spiral(i, j) = 0.0;
            continue;
        }

        imax_e = MAX(imax_e, fabs(spie[q]));

        const double u = b->U(i, j), v = b->V(i, j);
        const double U = sqrt(u * u + v * v);
        const double h = MAX(WL(i, j), 0.0);

        if(U < 1.0e-4)
            continue;

        const double n = pow(b->ks(i, j), 1.0 / 6.0) / 20.0;
        const double C = MIN(pow(MAX(h, 1.0e-6), 1.0 / 6.0) / MAX(n, 1.0e-10), 100.0);
        const double m = kappa * C / sqrt(g);
        const double La = MAX(0.0, p->S97 * (m - 1.0) * h / (2.0 * kappa * kappa));
        const double sx = u / U, sy = v / U;

        if(p->geo_curv == 1)
        {
            spcx[q] = La * sediment_curv::contra(p, 1, i, j, sx, sy);
            spcy[q] = La * sediment_curv::contra(p, 2, i, j, sx, sy);
        }

        else
        {
            spcx[q] = (sx > 0.0) ? La * sx / p->DXP[IM1] : La * sx / p->DXP[IP];
            spcy[q] = (p->j_dir == 1) ? ((sy > 0.0) ? La * sy / p->DYP[JM1] : La * sy / p->DYP[JP]) : 0.0;
        }
    }

    imax_e = pgc->globalmax(imax_e);
    const double tol = 1.0e-6 * MAX(imax_e, 1.0e-12);
    const int itmax = MAX(p->S49, 1);
    int it = 0;

    for(it = 0; it < itmax; ++it)
    {
        double dmax = 0.0;
        const bool fwd = (it % 2 == 0);

        for(int ii = 0; ii < p->knox; ++ii)
            for(int jj = 0; jj < p->knoy; ++jj)
            {
                i = fwd ? ii : p->knox - 1 - ii;
                j = fwd ? jj : p->knoy - 1 - jj;
                const int q = qq(i, j);

                if(!fluid(i, j))
                    continue;

                const double cx = spcx[q], cy = spcy[q];
                double num = spie[q], den = 1.0;

                // the upwind neighbour: a wet fluid cell (or of the next rank); else the cell's own value
                if(cx > 0.0 && fluid(i - 1, j))
                {
                    num += cx * b->spiral(i - 1, j);
                    den += cx;
                }
                if(cx < 0.0 && fluid(i + 1, j))
                {
                    num -= cx * b->spiral(i + 1, j);
                    den -= cx;
                }
                if(cy > 0.0 && fluid(i, j - 1))
                {
                    num += cy * b->spiral(i, j - 1);
                    den += cy;
                }
                if(cy < 0.0 && fluid(i, j + 1))
                {
                    num -= cy * b->spiral(i, j + 1);
                    den -= cy;
                }

                const double fnew = num / den;
                dmax = MAX(dmax, fabs(fnew - b->spiral(i, j)));
                b->spiral(i, j) = fnew;
            }

        pgc->gcsl_start4(p, b->spiral, 1);

        dmax = pgc->globalmax(dmax);
        if(dmax <= tol)
            break;
    }

    if(p->mpirank == 0 && p->count % p->P12 == 0 && p->S10 == 0)
        cout << "spiral flow (S 98, fixed bed)  I_e max: " << setprecision(4) << imax_e << "  sweeps: " << it + 1 << endl;
}
