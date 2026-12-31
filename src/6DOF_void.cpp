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
--------------------------------------------------------------------*/

#include "6DOF_void.h"
#include "fdm.h"
#include "fish_forcing.h"
#include "ghostcell.h"
#include "lexer.h"
#include "net_interface.h"
#include <sys/stat.h>

#include "mooring_Catenary.h"
#include "mooring_Spring.h"
#include "mooring_barQuasiStatic.h"
#include "mooring_dynamic.h"
#include "mooring_void.h"

sixdof_void::sixdof_void(lexer *p, ghostcell *pgc)
{

    pnetinter = new net_interface(p, pgc);

    pfish = (p->X340 > 0) ? new fish_forcing(p, pgc) : nullptr;

    printtime = 0.0;

    alpha[0] = 8.0 / 15.0;
    alpha[1] = 2.0 / 15.0;
    alpha[2] = 2.0 / 6.0;

    gamma[0] = 8.0 / 15.0;
    gamma[1] = 5.0 / 12.0;
    gamma[2] = 3.0 / 4.0;

    zeta[0] = 0.0;
    zeta[1] = -17.0 / 60.0;
    zeta[2] = -5.0 / 12.0;

    if(((p->N40 == 3 || p->N40 == 13 || p->N40 == 23 || p->N40 == 33) && p->A10 == 6) || (p->A510 == 3 && p->A10 == 5) || (p->A210 == 3 && p->A10 == 2))
    {
        alpha[0] = 1.0;
        alpha[1] = 0.25;
        alpha[2] = 2.0 / 3.0;

        gamma[0] = 0.0;
        gamma[1] = 0.0;
        gamma[2] = 0.0;

        zeta[0] = 0.0;
        zeta[1] = 0.0;
        zeta[2] = 0.0;
    }

    if(((p->N40 == 2 || p->N40 == 12 || p->N40 == 22) && p->A10 == 6) || (p->A510 == 2 && p->A10 == 5) || (p->A210 == 2 && p->A10 == 2))
    {
        alpha[0] = 1.0;
        alpha[1] = 0.5;

        gamma[0] = 0.0;
        gamma[1] = 0.0;
        gamma[2] = 0.0;

        zeta[0] = 0.0;
        zeta[1] = 0.0;
        zeta[2] = 0.0;
    }

    // CFD N 40 6 (one step, two projections): stage 0 the half step, stage 1 the full step
    if(p->N40 == 6 && p->A10 == 6)
    {
        alpha[0] = 0.5;
        alpha[1] = 1.0;
        alpha[2] = 1.0;

        gamma[0] = 0.0;
        gamma[1] = 0.0;
        gamma[2] = 0.0;

        zeta[0] = 0.0;
        zeta[1] = 0.0;
        zeta[2] = 0.0;
    }

    // CFD N 40 5 (one step, one projection): one stage over the step
    if(p->N40 == 5 && p->A10 == 6)
    {
        alpha[0] = 1.0;
        alpha[1] = 1.0;
        alpha[2] = 1.0;

        gamma[0] = 0.0;
        gamma[1] = 0.0;
        gamma[2] = 0.0;

        zeta[0] = 0.0;
        zeta[1] = 0.0;
        zeta[2] = 0.0;
    }
}

sixdof_void::~sixdof_void()
{
}

void sixdof_void::ini(lexer *p, ghostcell *pgc)
{
}

void sixdof_void::amr_net_forces(lexer *p, fdm *a, int fmax, const std::function<void(const double *, int *)> &width)
{
    pnetinter->dlm_cfd_amr(p, a, fmax, width);
}

void sixdof_void::start_cfd(lexer *p, fdm *a, ghostcell *pgc, int iter, field &uvel, field &vvel, field &wvel, field &fx, field &fy, field &fz, bool finalize)
{
    // Mooring
    if(p->X310 > 0)
        for(int i = 0; i < p->mooring_count; i++)
            pmooring[i]->start(p, pgc);

    // Net
    if(p->X320 > 0)
        pnetinter->netForces_cfd(p, a, pgc, 1.0, quatRotMat, Xne, Yne, Zne, Kne, Mne, Nne, finalize);

    // the forces of a school of fish on the water (X 340)
    if(pfish != nullptr)
        pfish->spread_cfd(p, a, pgc);

    // print counter
    if((((p->count % p->P20 == 0) && p->P30 < 0.0) || (p->simtime > printtime && p->P30 > 0.0) || p->count == 0) && finalize == true)
    {
        printtime += p->P30;

        ++p->printcount_sixdof;
    }
}

void sixdof_void::start_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, int iter,
                               double *U, double *V, double *W, double *FX, double *FY, double *FZ, slice &WL, slice &fe, bool finalize)
{
    // Mooring
    if(p->X310 > 0)
        for(int i = 0; i < p->mooring_count; i++)
            pmooring[i]->start(p, pgc);

    // Net (fixed nets, no floating body)
    if(p->X320 > 0)
        pnetinter->netForces_nhflow(p, d, pgc, 1.0, quatRotMat, Xne, Yne, Zne, Kne, Mne, Nne, finalize);

    // print counter
    if((((p->count % p->P20 == 0) && p->P30 < 0.0) || (p->simtime > printtime && p->P30 > 0.0) || p->count == 0) && finalize == true)
    {
        printtime += p->P30;

        ++p->printcount_sixdof;
    }
}

void sixdof_void::membrane_forcing_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, double alpha,
                                          double *UH, double *VH, double *WH, slice &WL)
{
    pnetinter->membrane_forcing_nhflow(p, d, pgc, alpha, UH, VH, WH, WL);
}

void sixdof_void::membrane_reaction_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, double alpha, slice &WL, bool finalize)
{
    pnetinter->membrane_reaction_nhflow(p, d, pgc, alpha, WL, finalize);
}

void sixdof_void::start_sflow(lexer *p, fdm2D *b, ghostcell *pgc, int iter, slice &fsglobal, slice &P, slice &Q, slice &w, slice &fx, slice &fy, slice &fz, bool finalize)
{
}

void sixdof_void::isource(lexer *p, fdm *a, ghostcell *pgc)
{
}

void sixdof_void::jsource(lexer *p, fdm *a, ghostcell *pgc)
{
}

void sixdof_void::ksource(lexer *p, fdm *a, ghostcell *pgc)
{
}

void sixdof_void::isource(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL)
{
}

void sixdof_void::jsource(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL)
{
}

void sixdof_void::ksource(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL)
{
}

void sixdof_void::isource2D(lexer *p, fdm2D *b, ghostcell *pgc)
{
}

void sixdof_void::jsource2D(lexer *p, fdm2D *b, ghostcell *pgc)
{
}

bool sixdof_void::membrane_iterated()
{
    return pnetinter->membrane_iterated();
}

void sixdof_void::membrane_reforce_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, double alpha, double *UH, double *VH, double *WH, slice &WL)
{
    pnetinter->membrane_reforce_nhflow(p, d, pgc, alpha, UH, VH, WH, WL);
}

bool sixdof_void::membrane_couple_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, int iter, double alpha, slice &WL, int it)
{
    return pnetinter->membrane_couple_nhflow(p, d, pgc, iter, alpha, WL, it);
}

// checkpoints (P 48, I 45): without a floating body (X 10 0) the fixed nets (X 320) and mooring lines
// (X 310) of sixdof_void; their state is the same on all ranks
void sixdof_void::ckpt_state(lexer *p, std::vector<double> &v)
{
    v.push_back(1.0);  // version
    v.push_back(printtime);
    auto part = [&](const std::vector<double> &s)
    {
        v.push_back(double(s.size()));
        v.insert(v.end(), s.begin(), s.end());
    };
    v.push_back(double(pmooring.size()));
    for(mooring *m : pmooring)
    {
        std::vector<double> s;
        m->ckpt_state(s);
        part(s);
    }
    std::vector<double> s;
    pnetinter->ckpt_state(s);
    part(s);
}

bool sixdof_void::ckpt_restore(lexer *p, ghostcell *pgc, const std::vector<double> &v)
{
    size_t k = 0;
    auto get = [&](double &x)
    { if(k>=v.size()) return false; x = v[k++]; return true; };
    auto part = [&](std::vector<double> &s)
    {
        double n = 0.0;
        if(!get(n) || k + size_t(n) > v.size())
            return false;
        s.assign(v.begin() + k, v.begin() + k + size_t(n));
        k += size_t(n);
        return true;
    };
    double version = 0.0, nm = 0.0;
    if(!get(version) || int(version) != 1 || !get(printtime) || !get(nm) || size_t(nm) != pmooring.size())
        return false;
    for(mooring *m : pmooring)
    {
        std::vector<double> s;
        if(!part(s))
            return false;
        size_t j = 0;
        m->ckpt_restore(s, j);
    }
    std::vector<double> s;
    if(!part(s) || !pnetinter->ckpt_restore(s))
        return false;
    return k == v.size();
}
