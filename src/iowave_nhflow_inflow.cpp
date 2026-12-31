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
#include "ghostcell.h"
#include "iowave.h"
#include "lexer.h"

void iowave::inflow_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, double *U, double *V, double *W, double *UH, double *VH, double *WH, slice &WL)
{
    if(p->B98 == 0)
        nhflow_inflow_plain(p, d, pgc, U, V, W, UH, VH, WH);

    if(p->B98 == 3)
        nhflow_dirichlet_wavegen(p, d, pgc, U, V, W, UH, VH, WH, WL);

    if(p->B98 == 4)
        nhflow_active_wavegen(p, d, pgc, U, V, W, UH, VH, WH, WL);

    // Dirichlet / active generation by a wave theory: non-hydrostatic pressure of the target
    // waves at the inflow (Poisson boundary value, nhflow_poisson)
    if((p->B98 == 3 || p->B98 == 4) && (p->B92 < 20 || p->B92 > 29))
        for(n = 0; n < p->gcslin_count; n++)
        {
            i = p->gcslin[n][0];
            j = p->gcslin[n][1];
            xg = xgen(p);
            yg = ygen(p);
            nhflow_edge_pressure(p, d, pgc, xg, yg);
        }

    if(p->B99 == 3 || p->B99 == 4 || p->B99 == 5)
        nhflow_active_beach(p, d, pgc, U, V, W, UH, VH, WH);

    // B 99 9: absorbing piston paddle at x+
    if(p->B99 == 9)
        nhflow_paddle_beach(p, d, pgc, U, V, W, UH, VH, WH);

    // Riemann / Flather edges (B 520 method 3, 4)
    nhflow_open_edges(p, d, pgc, U, V, W, UH, VH, WH, WL);
}

void iowave::rkinflow_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, double *U, double *V, double *W, double *UH, double *VH, double *WH, slice &WL)
{
    for(n = 0; n < p->gcin_count; n++)
    {
        i = p->gcin[n][0];
        j = p->gcin[n][1];
        k = p->gcin[n][2];

        // B 98 9: the mirrored ghost cells of the paddle one by one
        if(p->paddle_xm == 1)
        {
            const int c[3] = {Im1JK, Im2JK, Im3JK};
            for(int q = 0; q < 3; ++q)
            {
                U[c[q]] = d->U[c[q]];
                V[c[q]] = d->V[c[q]];
                W[c[q]] = d->W[c[q]];
                UH[c[q]] = d->UH[c[q]];
                VH[c[q]] = d->VH[c[q]];
                WH[c[q]] = d->WH[c[q]];
            }
            continue;
        }

        U[Im3JK] = U[Im2JK] = U[Im1JK] = d->U[Im1JK];
        V[Im3JK] = V[Im2JK] = V[Im1JK] = d->V[Im1JK];
        W[Im3JK] = W[Im2JK] = W[Im1JK] = d->W[Im1JK];

        UH[Im3JK] = UH[Im2JK] = UH[Im1JK] = d->UH[Im1JK];
        VH[Im3JK] = VH[Im2JK] = VH[Im1JK] = d->VH[Im1JK];
        WH[Im3JK] = WH[Im2JK] = WH[Im1JK] = d->WH[Im1JK];
    }

    if(p->B99 == 3 || p->B99 == 4 || p->B99 == 5)
        nhflow_active_beach(p, d, pgc, U, V, W, UH, VH, WH);

    if(p->B99 == 9)
        nhflow_paddle_beach(p, d, pgc, U, V, W, UH, VH, WH);

    nhflow_open_edges_rk(p, d, U, V, W, UH, VH, WH);
}

void iowave::rkinflow_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, double *F, double *G)
{
    for(n = 0; n < p->gcin_count; n++)
    {
        i = p->gcin[n][0];
        j = p->gcin[n][1];
        k = p->gcin[n][2];

        F[Im3JK] = F[Im2JK] = F[Im1JK] = G[Im1JK];
    }
}

void iowave::nhflow_inflow_plain(lexer *p, fdm_nhf *d, ghostcell *pgc, double *U, double *V, double *W, double *UH, double *VH, double *WH)
{
    for(n = 0; n < p->gcin_count; n++)
    {
        i = p->gcin[n][0];
        j = p->gcin[n][1];
        k = p->gcin[n][2];

        U[Im1JK] = p->Ui;
        U[Im2JK] = p->Ui;
        U[Im3JK] = p->Ui;

        V[Im1JK] = 0.0;
        V[Im2JK] = 0.0;
        V[Im3JK] = 0.0;

        W[Im1JK] = 0.0;
        W[Im2JK] = 0.0;
        W[Im3JK] = 0.0;

        UH[Im1JK] = (d->eta(i, j) + d->depth(i, j)) * p->Ui;
        UH[Im2JK] = (d->eta(i, j) + d->depth(i, j)) * p->Ui;
        UH[Im3JK] = (d->eta(i, j) + d->depth(i, j)) * p->Ui;

        VH[Im1JK] = 0.0;
        VH[Im2JK] = 0.0;
        VH[Im3JK] = 0.0;

        WH[Im1JK] = 0.0;
        WH[Im2JK] = 0.0;
        WH[Im3JK] = 0.0;

        // curvilinear grid (G 50): along the normal of the inflow face
        if(p->geo_curv == 1)
        {
            const int qf = (i - 1 - p->imin) * p->jmax + (j - p->jmin);
            const double len = p->LEN1[qf];
            const double nx = len > 0.0 ? p->SX1[qf] / len : 1.0, ny = len > 0.0 ? p->SY1[qf] / len : 0.0;
            const int c[3] = {Im1JK, Im2JK, Im3JK};

            for(int q = 0; q < 3; ++q)
            {
                V[c[q]] = U[c[q]] * ny;
                U[c[q]] = U[c[q]] * nx;
                VH[c[q]] = UH[c[q]] * ny;
                UH[c[q]] = UH[c[q]] * nx;
            }
        }
    }
}

void iowave::fsfinflow_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc, slice &WL)
{
    if(p->B98 >= 3)
        for(n = 0; n < p->gcslin_count; n++)
        {
            i = p->gcslin[n][0];
            j = p->gcslin[n][1];

            // B 98 9: the paddle is a wall, the level mirrored
            if(p->paddle_xm == 1)
            {
                WL(i - 1, j) = WL(i, j);
                WL(i - 2, j) = WL(i + 1, j);
                WL(i - 3, j) = WL(i + 2, j);
                continue;
            }

            WL(i - 1, j) = eta(i, j) + d->depth(i, j);
            WL(i - 2, j) = eta(i, j) + d->depth(i, j);
            WL(i - 3, j) = eta(i, j) + d->depth(i, j);
        }

    // Riemann / Flather edges (B 520 method 3, 4)
    nhflow_open_edges_wl(p, d, WL);
}

void iowave::fsfinflow_flux_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    // A515=4, Dirichlet wavemaker (B98=3):
    // impose the prescribed mass flux exactly at the inflow face, so the
    // free-surface and omega updates see UH_bc instead of the reconstructed
    // HLL flux (whose dissipation term S_L*S_R*(D_R-D_L) and one-sided
    // reconstruction add or remove mass at the boundary)
    if(p->B98 != 3 || p->A515 != 4)
        return;

    count = 0;
    for(n = 0; n < p->gcin_count; ++n)
    {
        i = p->gcin[n][0];
        j = p->gcin[n][1];
        k = p->gcin[n][2];

        if(p->wet[IJ] == 1 && p->geo_curv == 1)
        {
            // curvilinear grid (G 50): the flux along the normal of the inflow face
            const int qf = (i - 1 - p->imin) * p->jmax + (j - p->jmin);
            const double len = p->LEN1[qf];
            d->FEx[Im1JK] = len > 0.0 ? (UHval[count] * p->SX1[qf] + VHval[count] * p->SY1[qf]) / len * ramp(p) : 0.0;
        }
        else if(p->wet[IJ] == 1)
            d->FEx[Im1JK] = UHval[count] * ramp(p);

        ++count;
    }
}
