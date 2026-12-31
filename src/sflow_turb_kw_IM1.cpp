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

#include "sflow_turb_kw_IM1.h"
#include "fdm2D.h"
#include "ghostcell.h"
#include "lexer.h"
#include "sflow_idiff.h"
#include "sflow_ifou.h"
#include "solver2D.h"

#define HP (fabs(b->hp(i, j)) > (p->A244) ? b->hp(i, j) : 1.0e20)

sflow_turb_kw_IM1::sflow_turb_kw_IM1(lexer *p) : sflow_turb_io(p), kn(p), wn(p), Pk(p), S(p), Vw(p), Qw(p), ustar(p), cf(p),
                                                 kw_alpha(5.0 / 9.0), kw_beta(3.0 / 40.0), kw_sigma_k(2.0), kw_sigma_w(2.0)
{
    gcval_kin = 20;
    gcval_eps = 30;

    pconvec = new sflow_ifou(p);
    pdiff = new sflow_idiff(p);
}

sflow_turb_kw_IM1::~sflow_turb_kw_IM1()
{
}

void sflow_turb_kw_IM1::start(lexer *p, fdm2D *b, ghostcell *pgc, sflow_diffusion *pdiffmom, solver2D *psolv, ioflow *pflow)
{
    Pk_update(p, b, pgc);
    ustar_update(p, b, pgc);
    fresh_cells(p, b);

    // omega before k: the sink of k, cmu omega k, with the omega of the new time level. Two passes per step: the
    // second with the sink of omega linearised around the omega of the first (two Newton steps where the sources
    // dominate, the time steps of the semi-implicit momentum)
    for(int pass = 0; pass < 2; ++pass)
    {
        // omega
        starttime = pgc->timer();
        clearrhs(p, b);
        if(p->geo_curv == 1)
        {
            curv_convection(p, b);
            curv_diffusion(p, b, kw_sigma_w);
        }

        else
        {
            pconvec->start(p, b, eps, 4, b->P, b->Q);
            pdiff->diff_scalar(p, b, pgc, psolv, eps, kw_sigma_w, 1.0);
        }
        omega_source(p, b);
        timesource(p, b, wn);
        wall_bc(p, b, eps);
        psolv->start(p, pgc, eps, b->M, b->xvec, b->rhsvec, 4);
        pgc->gcsl_start4(p, eps, gcval_eps);
        p->epstime = pgc->timer() - starttime;
        p->epsiter = p->solveriter;
        if(p->mpirank == 0 && pass == 1 && (p->count % p->P12 == 0))
            cout << "omega_iter: " << p->epsiter << "  omega_time: " << setprecision(3) << p->epstime << endl;

        // kin
        starttime = pgc->timer();
        clearrhs(p, b);
        if(p->geo_curv == 1)
        {
            curv_convection(p, b);
            curv_diffusion(p, b, kw_sigma_k);
        }

        else
        {
            pconvec->start(p, b, kin, 4, b->P, b->Q);
            pdiff->diff_scalar(p, b, pgc, psolv, kin, kw_sigma_k, 1.0);
        }
        kin_source(p, b);
        timesource(p, b, kn);
        wall_bc(p, b, kin);
        psolv->start(p, pgc, kin, b->M, b->xvec, b->rhsvec, 4);
        pgc->gcsl_start4(p, kin, gcval_kin);
        p->kintime = pgc->timer() - starttime;
        p->kiniter = p->solveriter;
        if(p->mpirank == 0 && pass == 1 && (p->count % p->P12 == 0))
            cout << "kin_iter: " << p->kiniter << "  kin_time: " << setprecision(3) << p->kintime << endl;
    }

    eddyvisc(p, b, pgc);

    SLICELOOP4
    b->kin(i, j) = kin(i, j);

    pgc->gcsl_start4(p, b->kin, gcval_kin);
}

void sflow_turb_kw_IM1::ktimesave(lexer *p, fdm2D *b, ghostcell *pgc)
{
    SLICELOOP4
    kn(i, j) = kin(i, j);
}

void sflow_turb_kw_IM1::etimesave(lexer *p, fdm2D *b, ghostcell *pgc)
{
    SLICELOOP4
    wn(i, j) = eps(i, j);
}

void sflow_turb_kw_IM1::eddyvisc(lexer *p, fdm2D *b, ghostcell *pgc)
{
    SLICELOOP4
    b->eddyv(i, j) = MAX(MIN(MAX(kin(i, j) / ((eps(i, j)) > (1.0e-20) ? (eps(i, j)) : (1.0e20)), 0.0), fabs(p->T31 * kin(i, j)) / (S(i, j) > 1.0e-20 ? S(i, j) : 1.0e-20)),
                         0.0001 * p->W2);

    SLICELOOP4
    if(p->wet[IJ] == 0)
    {
        kin(i, j) = 0.0;
        eps(i, j) = 0.0;
        b->eddyv(i, j) = 0.0;
    }

    pgc->gcsl_start4(p, b->eddyv, 24);
}

void sflow_turb_kw_IM1::kin_source(lexer *p, fdm2D *b)
{
    count = 0;
    SLICELOOP4
    {
        b->M.p[count] += p->cmu * MAX(eps(i, j), 0.0);

        b->rhsvec.V[count] += Pk(i, j)

                              + (1.0 / sqrt(fabs(cf(i, j)) > 1.0e-20 ? cf(i, j) : 1.0e20)) * ustar(i, j) * ustar(i, j) * ustar(i, j) / HP;

        ++count;
    }
}

void sflow_turb_kw_IM1::omega_source(lexer *p, fdm2D *b)
{
    count = 0;
    SLICELOOP4
    {
        // the sink beta omega^2 linearised around the last omega (Newton): 2 beta omega_old omega - beta omega_old^2.
        // With beta omega_old omega the large time steps of the semi-implicit momentum give omega = omega_eq^2/omega_old,
        // which swings around the equilibrium wherever the flow changes within a step
        const double wo = MAX(eps(i, j), 0.0);

        b->M.p[count] += 2.0 * kw_beta * wo;

        b->rhsvec.V[count] += kw_beta * wo * wo

                              + kw_alpha * (MAX(eps(i, j), 0.0) / (kin(i, j) > (1.0e-10) ? (fabs(kin(i, j))) : (1.0e20))) * Pk(i, j)

                              // depth-averaged bed source P_wv = beta*omega_eq^2 = ceg^2*beta/(cmu*sqrt(cf)) * u*^2/h^2,
                              // from the Rastogi-Rodi equilibrium (ceg = A264, as in sflow_turb_ke_IM1) with omega = eps/(cmu k)
                              + (p->A264 * p->A264 * kw_beta / (p->cmu * sqrt(fabs(cf(i, j)) > 1.0e-20 ? cf(i, j) : 1.0e20))) * (ustar(i, j) * ustar(i, j) / (HP * HP));

        //+ (ceg*ce2/pow((fabs(cf(i,j))>1.0e-20?cf(i,j):1.0e20),0.75))*pow(p->cmu,0.5)*pow(ustar(i,j),4.0)/(HP*HP);
        ++count;
    }
}

void sflow_turb_kw_IM1::Pk_update(lexer *p, fdm2D *b, ghostcell *pgc)
{
    double dudx, dvdy, dudy, dvdx;
    double uc, up, um, vc, vp, vm;

    // curvilinear grid (G 50): the cell-centred gradients of U and V (sflow_turb_io::curv_velgrad)
    if(p->geo_curv == 1)
    {
        SLICELOOP4
        {
            curv_velgrad(p, b, i, j, dudx, dudy, dvdx, dvdy);

            Pk(i, j) = b->eddyv(i, j) * (2.0 * pow(dudx, 2.0) + 2.0 * pow(dvdy, 2.0) + pow(dudy + dvdx, 2.0));

            S(i, j) = sqrt(2.0 * pow(dudx, 2.0) + 2.0 * pow(dvdy, 2.0) + pow(dudy + dvdx, 2.0));

            Qw(i, j) = sqrt(MAX(0.5 * (dudy - dvdx) * (dvdx - dudy), 0.0));
        }

        return;
    }

    SLICELOOP4
    {
        dudx = dvdy = dudy = dvdx = 0.0;

        dudx = (b->P(i, j) - b->P(i - 1, j)) / (p->DXM);
        dvdy = (b->Q(i, j) - b->Q(i, j - 1)) / (p->DXM);
        // cross derivatives: walls (free-slip in SFLOW momentum), open boundaries and dry neighbours
        // are treated as zero-gradient (mirror) instead of no-slip; no y-derivatives in 1D (as sflow_turb_ke_IM1)
        uc = 0.5 * (b->P(i, j) + b->P(i - 1, j));
        up = (p->flagslice4[IJp1] < 0 || p->wet[IJp1] == 0) ? uc : 0.5 * (b->P(i, j + 1) + b->P(i - 1, j + 1));
        um = (p->flagslice4[IJm1] < 0 || p->wet[IJm1] == 0) ? uc : 0.5 * (b->P(i, j - 1) + b->P(i - 1, j - 1));
        dudy = (up - um) / (2.0 * p->DXM) * p->y_dir;

        vc = 0.5 * (b->Q(i, j) + b->Q(i, j - 1));
        vp = (p->flagslice4[Ip1J] < 0 || p->wet[Ip1J] == 0) ? vc : 0.5 * (b->Q(i + 1, j) + b->Q(i + 1, j - 1));
        vm = (p->flagslice4[Im1J] < 0 || p->wet[Im1J] == 0) ? vc : 0.5 * (b->Q(i - 1, j) + b->Q(i - 1, j - 1));
        dvdx = (vp - vm) / (2.0 * p->DXM) * p->y_dir;

        dvdy *= p->y_dir;

        Pk(i, j) = b->eddyv(i, j) * (2.0 * pow(dudx, 2.0) + 2.0 * pow(dvdy, 2.0) + pow(dudy + dvdx, 2.0));

        S(i, j) = sqrt(2.0 * pow(dudx, 2.0) + 2.0 * pow(dvdy, 2.0) + pow(dudy + dvdx, 2.0));

        Qw(i, j) = sqrt(MAX(0.5 * (dudy - dvdx) * (dvdx - dudy), 0.0));
    }
}

void sflow_turb_kw_IM1::ustar_update(lexer *p, fdm2D *b, ghostcell *pgc)
{
    double uvel, vvel, manning;

    SLICELOOP4
    {
        uvel = b->U(i, j);  // cell-centred velocity, as sflow_rough_manning (face averages are halved next to dry cells)
        vvel = b->V(i, j);

        manning = pow(b->ks(i, j), 1.0 / 6.0) / 20.0;  // same as sflow_rough_manning

        cf(i, j) = pow(manning, 2.0) * fabs(p->W22) / pow(HP, 1.0 / 3.0);

        ustar(i, j) = sqrt(cf(i, j) * (uvel * uvel + vvel * vvel));
    }
}

// Cells without turbulence from the last step (fallen wet, or the start of the run) take the local equilibrium of
// the bed sources: k = u*^2/(ceg sqrt(cmu) cf^(1/4)), omega = ceg u*/(h sqrt(cmu) cf^(1/4)) (ceg = A 264, as
// sflow_turb_ke_IM1::fresh_cells). From k = omega = 0 the sinks are zero in the first step and k = dt P_kv.
void sflow_turb_kw_IM1::fresh_cells(lexer *p, fdm2D *b)
{
    SLICELOOP4
    if(p->wet[IJ] == 1 && kn(i, j) <= 0.0 && wn(i, j) <= 0.0 && ustar(i, j) > 0.0 && cf(i, j) > 1.0e-20)
    {
        const double c4 = p->A264 * sqrt(p->cmu) * sqrt(sqrt(cf(i, j)));

        kin(i, j) = kn(i, j) = ustar(i, j) * ustar(i, j) / c4;
        eps(i, j) = wn(i, j) = p->A264 * p->A264 * ustar(i, j) / (HP * c4);
    }
}

void sflow_turb_kw_IM1::clearrhs(lexer *p, fdm2D *b)
{
    count = 0;
    SLICELOOP4
    {
        b->rhsvec.V[count] = 0.0;
        b->L(i, j) = 0.0;
        ++count;
    }
}

