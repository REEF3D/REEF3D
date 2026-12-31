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

#include "fdm_nhf.h"
#include "fnpf_cds2.h"
#include "fnpf_cds4.h"
#include "gcsl_yskip.h"
#include "ghostcell.h"
#include "lexer.h"
#include "nhflow_curv.h"
#include "nhflow_fsf_hull.h"
#include "nhflow_sigma.h"
#include "sflow_curv.h"
#include <algorithm>

#define WLVL (fabs(WL(i, j)) > p->A544 ? WL(i, j) : p->A544)

void nhflow_sigma::sigma_update(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL)
{
    // a mesh refinement patch (sgext > 0): eta and depth of the cells beyond the computed range as well (filled from the
    // neighbour patch or the parent at the start of the stage); the filter takes them, as on a single grid
    const int sge = MIN(sgext, p->margin);

    if(sge > 0)
    {
        for(i = -sge; i < p->knox + sge; ++i)
            for(j = (p->knoy > 1 ? -sge : 0); j < (p->knoy > 1 ? p->knoy + sge : p->knoy); ++j)
                ef(i, j) = d->eta(i, j);
    }
    else
        SLICELOOP4
    ef(i, j) = d->eta(i, j);

    pgc->gcsl_start4(p, ef, 1);

    filter_sg(p, pgc, ef, sge);

    pgc->gcsl_start4(p, ef, 1);

    if(sge > 0)
    {
        for(i = -sge; i < p->knox + sge; ++i)
            for(j = (p->knoy > 1 ? -sge : 0); j < (p->knoy > 1 ? p->knoy + sge : p->knoy); ++j)
                df(i, j) = d->depth(i, j);
    }
    else
        SLICELOOP4
    df(i, j) = d->depth(i, j);

    pgc->gcsl_start4(p, df, 1);

    // the depth changes only with the bed (morphology, moving bodies): the filtered depth of the last call when the
    // slice with its ghost cells and the bed forcing cells are the same on every rank (the same values: the filter is
    // a function of them); before: filtered every step (Stoker dam break: the filter was 12 % of the step)
    {
        const size_t ns = (size_t)p->imax * p->jmax;
        int same = (dprev.size() == ns && dprev_bed == p->gcsldfbed4_count) ? 1 : 0;

        // (one cell in y, gcsl_yskip: the y ghost rows are not kept, the cell row and its x ghost cells compared)
        const bool ysk = gcsl_yskip(p);

        if(same == 1)
            for(size_t q = 0; q < ns; ++q)
            {
                const int jq = int(q % size_t(p->jmax)) + p->jmin;

                if(ysk && (jq < 0 || jq >= p->knoy))
                    continue;

                if(dprev[q] != df.V[q])
                {
                    same = 0;
                    break;
                }
            }

        same = pgc->globalimin(same);

        if(same == 1)
            std::copy(dfilt.begin(), dfilt.end(), df.V);

        else
        {
            dprev.assign(df.V, df.V + ns);
            dprev_bed = p->gcsldfbed4_count;

            filter_sg(p, pgc, df, sge);

            pgc->gcsl_start4(p, df, 1);

            dfilt.assign(df.V, df.V + ns);
        }
    }

    // curvilinear grid (G 50): gradients by the chain rule with the cell centres, the second
    // derivatives only enter as Laplacians (Exx + Eyy, Bxx + Byy): the compact Laplacian in Exx, Bxx
    if(p->geo_curv == 1)
        SLICELOOP4
        {
            double fx, fy;

            // A 524 1 central, 2 limited (nhflow_gradient::sx), 3 limited on ef
            if(p->A524 == 1)
                sflow_curv::grad(p, d->eta, i, j, fx, fy);

            if(p->A524 == 2)
                nhflow_curv::grad_lim(p, d->eta, i, j, fx, fy);

            if(p->A524 == 3)
                nhflow_curv::grad_lim(p, ef, i, j, fx, fy);

            d->Ex(i, j) = fx;
            d->Ey(i, j) = fy;
            d->Exx(i, j) = nhflow_curv::lap(p, ef, i, j);
            d->Eyy(i, j) = 0.0;

            if(p->A524 == 1)
                sflow_curv::grad(p, d->depth, i, j, fx, fy);
            else
                nhflow_curv::grad_lim(p, d->depth, i, j, fx, fy);
            d->Bx(i, j) = fx;
            d->By(i, j) = fy;
            d->Bxx(i, j) = nhflow_curv::lap(p, df, i, j);
            d->Byy(i, j) = 0.0;
        }

    // calculate: Ex,Ey,Exx,Eyy
    // 3D
    if(p->j_dir == 1 && p->geo_curv == 0)
        SLICELOOP4
        {
            if(p->A524 <= 2)
            {
                d->Ex(i, j) = sx(d->eta);
                d->Ey(i, j) = sy(d->eta);
            }

            if(p->A524 == 3)
            {
                d->Ex(i, j) = sx(ef);
                d->Ey(i, j) = sy(ef);
            }

            d->Exx(i, j) = sxx(ef);
            d->Eyy(i, j) = syy(ef);
        }

    // 2D
    if(p->j_dir == 0)
        SLICELOOP4
        {
            if(p->A524 <= 2)
                d->Ex(i, j) = sx(d->eta);

            if(p->A524 == 3)
                d->Ex(i, j) = sx(ef);

            d->Exx(i, j) = sxx(ef);
        }

    // X 13 2: one-sided slopes at the edge of the hull footprint
    if(d->hull != nullptr)
        d->hull->slope(p, d);

    SLICELOOP4
    if(p->wet[IJ] == 0)
    {
        d->Ex(i, j) = 0.0;
        d->Ey(i, j) = 0.0;
    }

    // one cell in y (j_dir 0, Cartesian, no hull): Ey, By and so sigy stay 0, their ghost cells too (only written here)
    const bool ydir = p->j_dir == 1 || p->geo_curv == 1 || d->hull != nullptr;

    pgc->gcsl_start4(p, d->Ex, 1);
    if(ydir)
        pgc->gcsl_start4(p, d->Ey, 1);

    // calculate: Bx,By,Bxx,Byy
    // 3D
    if(p->j_dir == 1 && p->geo_curv == 0)
        SLICELOOP4
        {
            d->Bx(i, j) = sx(d->depth);
            d->By(i, j) = sy(d->depth);

            d->Bxx(i, j) = sxx(df);
            d->Byy(i, j) = syy(df);
        }

    // 2D
    if(p->j_dir == 0)
        SLICELOOP4
        {
            d->Bx(i, j) = sx(d->depth);
            d->Bxx(i, j) = sxx(df);
        }

    SLICELOOP4
    if(p->wet[IJ] == 0)
    {
        d->Bx(i, j) = 0.0;
        d->By(i, j) = 0.0;
    }

    pgc->gcsl_start4(p, d->Bx, 1);
    if(ydir)
        pgc->gcsl_start4(p, d->By, 1);

    // -----------------------------------------------------

    // sigx, sigy, sigz, sigt, sigxx in one column sweep.
    // the column constants (WLVL, B/E slopes and curvatures) once per (i,j)
    SLICELOOP4
    {
        if(p->wet[IJ] == 0)
            p->sigz[IJ] = 0.0;

        if(p->wet[IJ] == 1)
            p->sigz[IJ] = 1.0 / WLVL;

        p->WL[IJ] = WL(i, j);
    }

    for(i = 0; i < p->knox; ++i)
        for(j = 0; j < p->knoy; ++j)
        {
            const int wet = p->wet[IJ];
            const double wl = WLVL;
            const double bxw = d->Bx(i, j) / wl;
            const double exw = d->Ex(i, j) / wl;
            const double byw = d->By(i, j) / wl;
            const double eyw = d->Ey(i, j) / wl;
            const double dedt = d->detadt(i, j);

            const double axx = d->Bxx(i, j) - pow(d->Bx(i, j), 2.0) / wl;
            const double bxx = d->Exx(i, j) - pow(d->Ex(i, j), 2.0) / wl;
            const double cxx = d->Bx(i, j) + d->Ex(i, j);
            const double dxx = d->Bx(i, j) * d->Ex(i, j);
            const double ayy = d->Byy(i, j) - pow(d->By(i, j), 2.0) / wl;
            const double byy = d->Eyy(i, j) - pow(d->Ey(i, j), 2.0) / wl;
            const double cyy = d->By(i, j) + d->Ey(i, j);
            const double dyy = d->By(i, j) * d->Ey(i, j);
            const double wl2 = pow(wl, 2.0);

            for(k = 0; k < p->knoz + 1; ++k)
                if(p->flag7[FIJK] > 0)
                {
                    const double sig = p->sig[FIJK];

                    // sigx, sigy
                    if(wet == 0)
                    {
                        p->sigx[FIJK] = 0.0;
                        p->sigy[FIJK] = 0.0;
                    }

                    if(wet == 1)
                    {
                        p->sigx[FIJK] = (1.0 - sig) * bxw - sig * exw;
                        p->sigy[FIJK] = (1.0 - sig) * byw - sig * eyw;
                    }

                    // sigt
                    p->sigt[FIJK] = -(sig / wl) * dedt;

                    // sigxx
                    p->sigxx[FIJK] = 0.0;

                    if(wet == 1 && d->SOLID[IJK] > 0 && d->SOLID[IJKm1] > 0)
                    {
                        const double sigxv = p->sigx[FIJK];
                        const double sigyv = p->sigy[FIJK];

                        p->sigxx[FIJK] = ((1.0 - sig) / wl) * axx  // xx

                                         - (sig / wl) * bxx

                                         - (sigxv / wl) * cxx

                                         - ((1.0 - 2.0 * sig) / wl2) * dxx

                                         + ((1.0 - sig) / wl) * ayy  // yy

                                         - (sig / wl) * byy

                                         - (sigyv / wl) * cyy

                                         - ((1.0 - 2.0 * sig) / wl2) * dyy;
                    }
                }
        }

    // sig BC
    SLICELOOP4
    {
        k = 0;
        if(p->nb5 == -2)
        {
            p->sigx[FIJKm1] = p->sigx[FIJK];
            if(k - 2 >= p->kmin)
                p->sigx[FIJKm2] = p->sigx[FIJK];
            if(k - 3 >= p->kmin)
                p->sigx[FIJKm3] = p->sigx[FIJK];
        }

        k = p->knoz;
        if(p->nb6 == -2)
        {
            p->sigx[FIJKp1] = p->sigx[FIJK];
            if(k + 2 < p->kmin + p->kmaxF)
                p->sigx[FIJKp2] = p->sigx[FIJK];
            if(k + 3 < p->kmin + p->kmaxF)
                p->sigx[FIJKp3] = p->sigx[FIJK];
        }
    }

    if(ydir)
        SLICELOOP4
        {
            k = 0;
            if(p->nb5 == -2)
            {
                p->sigy[FIJKm1] = p->sigy[FIJK];
                if(k - 2 >= p->kmin)
                    p->sigy[FIJKm2] = p->sigy[FIJK];
                if(k - 3 >= p->kmin)
                    p->sigy[FIJKm3] = p->sigy[FIJK];
            }

            k = p->knoz;
            if(p->nb6 == -2)
            {
                p->sigy[FIJKp1] = p->sigy[FIJK];
                if(k + 2 < p->kmin + p->kmaxF)
                    p->sigy[FIJKp2] = p->sigy[FIJK];
                if(k + 3 < p->kmin + p->kmaxF)
                    p->sigy[FIJKp3] = p->sigy[FIJK];
            }
        }

    SLICELOOP4
    {
        k = 0;
        if(p->nb5 == -2)
        {
            p->sigxx[FIJKm1] = p->sigxx[FIJK];
            if(k - 2 >= p->kmin)
                p->sigxx[FIJKm2] = p->sigxx[FIJK];
            if(k - 3 >= p->kmin)
                p->sigxx[FIJKm3] = p->sigxx[FIJK];
        }

        k = p->knoz;
        if(p->nb6 == -2)
        {
            p->sigxx[FIJKp1] = p->sigxx[FIJK];
            if(k + 2 < p->kmin + p->kmaxF)
                p->sigxx[FIJKp2] = p->sigxx[FIJK];
            if(k + 3 < p->kmin + p->kmaxF)
                p->sigxx[FIJKp3] = p->sigxx[FIJK];
        }
    }

    FLOOP
    p->ZSN[FIJK] = p->ZN[KP] * WL(i, j) + d->bed(i, j);

    LOOP
        p->ZSP[IJK] = p->ZP[KP] * WL(i, j) + d->bed(i, j);

    pgc->start7S(p, p->sigx, 1);
    if(ydir)
        pgc->start7S(p, p->sigy, 1);
    pgc->start7S(p, p->sigxx, 1);
    pgc->start7S(p, p->sigt, 1);
    pgc->start7S(p, p->ZSN, 1);
    pgc->start5V(p, p->ZSP, 1);
    pgc->gcslparaxijk(p, p->sigz, 1);

    SLICELOOP4
    {
        k = 0;

        p->ZSN[FIJKm1] = p->ZN[KM1] * WL(i, j) + d->bed(i, j);
        if(k - 2 >= p->kmin)
            p->ZSN[FIJKm2] = p->ZN[KM2] * WL(i, j) + d->bed(i, j);
        if(k - 3 >= p->kmin)
            p->ZSN[FIJKm3] = p->ZN[KM3] * WL(i, j) + d->bed(i, j);

        k = p->knoz;

        p->ZSN[FIJKp1] = p->ZN[KP1] * WL(i, j) + d->bed(i, j);
        if(k + 2 < p->kmin + p->kmaxF)
            p->ZSN[FIJKp2] = p->ZN[KP2] * WL(i, j) + d->bed(i, j);
        if(k + 3 < p->kmin + p->kmaxF)
            p->ZSN[FIJKp3] = p->ZN[KP3] * WL(i, j) + d->bed(i, j);
    }

    SLICELOOP4
    {
        k = 0;

        p->ZSP[IJKm1] = p->ZP[KM1] * WL(i, j) + d->bed(i, j);
        if(k - 2 >= p->kmin)
            p->ZSP[IJKm2] = p->ZP[KM2] * WL(i, j) + d->bed(i, j);
        if(k - 3 >= p->kmin)
            p->ZSP[IJKm3] = p->ZP[KM3] * WL(i, j) + d->bed(i, j);

        k = p->knoz - 1;

        p->ZSP[IJKp1] = p->ZP[KP1] * WL(i, j) + d->bed(i, j);
        if(k + 2 < p->kmin + p->kmax)
            p->ZSP[IJKp2] = p->ZP[KP2] * WL(i, j) + d->bed(i, j);
        if(k + 3 < p->kmin + p->kmax)
            p->ZSP[IJKp3] = p->ZP[KP3] * WL(i, j) + d->bed(i, j);
    }
}

