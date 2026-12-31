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
#include "lexer.h"
#include "sediment_f.h"
#include "sediment_fdm.h"
#include "slice4.h"
#include <sys/stat.h>

/*--------------------------------------------------------------------
S 150 (NHFLOW): seepage through a permeable beach (swash zone).

Groundwater: Boussinesq (Dupuit) water table H(x,y) above an impermeable base z_A (S 154, default the lowest
initial bed level), drainable porosity n = S 24, hydraulic conductivity K (S 151, default Hazen 0.01 (d50[mm])^2),
    n dH/dt = - div q + e,     q = - K (H - z_A) grad phi,
phi the groundwater head: H where the water table is below the bed or the column is dry, z_b + h where the
water table has reached the bed under water (connected, within max(10 d50, 2 mm)). e the exchange with the
flow, positive into the bed:
    - wet and connected: the bed is a head boundary of the aquifer (H = z_b), e = div q, the water that the
      horizontal Darcy flow takes away (brings) seeps in (out) through the bed;
    - wet, H < z_b (unsaturated beach under the swash): infiltration of Green-Ampt type,
          e = K (z_b + h - H)/max(z_b - H, max(10 d50, 2 mm)),
      the water table rises until it reaches the bed;
    - |e| <= S 155 K (largest vertical hydraulic gradient at the bed, default 1: the Dupuit divergence of the
      short head variations of bores and the swash front, a few cells long and far shorter than the depth of the
      aquifer, is K D/dx too large, about 1000 K with 1 cm cells; under connected columns the aquifer keeps the
      unlimited exchange), e not more than lifts the water table to the bed and not more than the water above
      A 544;
    - dry: no exchange, H capped at the bed (seepage face, the excess drains out unseen).
The water table starts at the still water level, capped at the bed. The vertical seepage velocity at the bed is
w = -e (positive upward, exfiltration), filtered 1-2-1 from column to column (the noise of the non-hydrostatic
pressure under breaking waves makes the exchange alternate between +K and -K).

Bed shear: modified Shields parameter of Nielsen (1997), Nielsen et al. (2001), Butt et al. (2001),
    theta' = theta (1 - alpha w/u*) (s - 1)/(s - 1 - beta w/K),     alpha = S 152 (16), beta = S 153 (0.4);
infiltration (w < 0) thins the boundary layer (larger stress) and adds the seepage force to the weight of the
grains (more stable), exfiltration the opposite. The first factor is limited to [0, 2], the weight to at least
0.25 (s - 1). tau_eff, tau_i, shearvel_eff and shields_eff carry the factor, the critical values are kept.

S 150 1: the exchange is also a sink/source of the flow, h -= e dt (UH, VH, WH scaled with h, the velocity
kept); S 150 2: the bed shear only.

Diagnostics: REEF3D_NHFLOW_Sediment/Seepage/seepage-<rank>.dat every 0.25 s: t x y z_b h H w.
Cartesian grids without mesh refinement only (called from sediment_algorithm_nhflow before taucritbed).
--------------------------------------------------------------------*/

void sediment_f::seepage_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(p->S150 <= 0)
        return;

    const double rho = p->W1;
    const double sm1 = (p->S22 - rho) / rho;
    const double d50 = p->S20;
    const double K = p->S151 > 0.0 ? p->S151 : 0.01 * pow(d50 * 1000.0, 2.0);
    const double n = MAX(0.05, p->S24);
    const double hmin = MAX(p->A544, 1.0e-4);
    const double hwet = 2.0 * hmin;
    const double dgf = MAX(10.0 * d50, 0.002);
    const double imax = MAX(0.0, p->S155);

    // first call: water table at the still water level, capped at the bed
    if(gw_H == nullptr)
    {
        gw_H = new slice4(p);
        gw_w = new slice4(p);
        gw_phi = new slice4(p);
        gw_D = new slice4(p);
        gw_Hn = new slice4(p);

        double zmin = 1.0e20;

        SLICELOOP4
        zmin = MIN(zmin, s->bedzh(i, j));

        zmin = pgc->globalmin(zmin);
        gw_zA = p->S154 > -1.0e9 ? p->S154 : zmin;

        SLICELOOP4
        {
            (*gw_H)(i, j) = MAX(gw_zA, MIN(p->wd, s->bedzh(i, j)));
            (*gw_w)(i, j) = 0.0;
        }

        pgc->gcsl_start4(p, *gw_H, 1);

        gw_t0 = p->simtime;
        gw_tprint = -1.0e20;

        if(p->mpirank == 0)
            cout << "S 150: seepage, K = " << K << " m/s, n = " << n << ", z_A = " << gw_zA << " m, alpha = " << p->S152 << ", beta = " << p->S153
                 << (p->S150 == 1 ? ", with the mass exchange" : ", bed shear only") << endl;
    }

    const double dt = p->simtime - gw_t0;
    gw_t0 = p->simtime;

    slice4 &H = *gw_H;
    slice4 &w = *gw_w;
    slice4 &phi = *gw_phi;
    slice4 &D = *gw_D;
    slice4 &Hnew = *gw_Hn;

    if(dt > 1.0e-12)
    {
        // explicit sub-steps of the groundwater diffusion: dt_s <= 0.2 n dx^2/(K D)
        double dmin = 1.0e20, Dmax = 1.0e-6;

        SLICELOOP4
        {
            dmin = MIN(dmin, p->DXN[IP]);
            if(p->j_dir == 1)
                dmin = MIN(dmin, p->DYN[JP]);
            Dmax = MAX(Dmax, H(i, j) - gw_zA);
        }

        dmin = pgc->globalmin(dmin);
        Dmax = pgc->globalmax(Dmax);

        const int nsub = MAX(1, int(ceil(dt / (0.2 * n * dmin * dmin / (K * Dmax)))));
        const double dts = dt / double(nsub);

        SLICELOOP4
        w(i, j) = 0.0;

        for(int qn = 0; qn < nsub; ++qn)
        {
            SLICELOOP4
            {
                const double zb = s->bedzh(i, j);
                const double h = s->waterlevel(i, j);
                const bool connected = h > hwet && H(i, j) >= zb - dgf;

                phi(i, j) = connected ? zb + h : H(i, j);
                D(i, j) = MAX(0.0, H(i, j) - gw_zA);
            }

            pgc->gcsl_start4(p, phi, 1);
            pgc->gcsl_start4(p, D, 1);

            SLICELOOP4
            {
                const double zb = s->bedzh(i, j);
                const double h = s->waterlevel(i, j);

                // Darcy fluxes through the faces; no flux to columns outside the domain or solid columns
                auto qface = [&](int ii, int jj, int nIJ, double dist)
                {
                    if(p->flagslice4[nIJ] <= 0 || ii + p->origin_i < 0 || ii + p->origin_i >= p->gknox || jj + p->origin_j < 0 || jj + p->origin_j >= p->gknoy)
                        return 0.0;

                    const double Df = 0.5 * (D(i, j) + D(ii, jj));
                    return -K * Df * (phi(ii, jj) - phi(i, j)) / dist;
                };

                double div = (qface(i + 1, j, Ip1J, p->DXP[IP]) + qface(i - 1, j, Im1J, p->DXP[IM1])) / p->DXN[IP];

                if(p->j_dir == 1)
                    div += (qface(i, j + 1, IJp1, p->DYP[JP]) + qface(i, j - 1, IJm1, p->DYP[JM1])) / p->DYN[JP];

                // div: net outflow of the column [m/s]; e: exchange, positive into the bed
                double e = 0.0;
                double Hn;

                if(h > hwet && H(i, j) >= zb - dgf)
                {
                    // connected (the water table at the bed, within max(10 d50, 2 mm)): the bed is a head boundary of
                    // the aquifer, the water that the Darcy flow takes away or brings seeps in or out; the seepage
                    // velocity at the bed is limited to S 155 K (the Dupuit divergence of short head variations, bores
                    // and the swash front over a few cells, is K D/dx too large)
                    e = MAX(-imax * K, MIN(imax * K, div));
                    e = MIN(e, MAX(0.0, (h - hmin) / dts));
                    Hn = zb;
                }

                else if(h > hwet)
                {
                    // unsaturated beach under the swash: infiltration of Green-Ampt type, at most S 155 K, not more
                    // than lifts the water table to the bed and not more than the water above A 544
                    e = K * (zb + h - H(i, j)) / MAX(zb - H(i, j), dgf);
                    e = MIN(e, n * (zb - H(i, j)) / dts + div);
                    e = MAX(-imax * K, MIN(imax * K, e));
                    e = MIN(e, MAX(0.0, (h - hmin) / dts));
                    Hn = MIN(zb, H(i, j) + dts * (e - div) / n);
                }

                else
                {
                    // dry: seepage face, the water table capped at the bed
                    Hn = MIN(zb, H(i, j) - dts * div / n);
                }

                Hnew(i, j) = MAX(gw_zA, Hn);
                w(i, j) += -e * dts / dt;
            }

            SLICELOOP4
            H(i, j) = Hnew(i, j);

            pgc->gcsl_start4(p, H, 1);
        }
    }

    // 1-2-1 filter of w along x (and y), conservative: the Dupuit divergence of the noise of the head under the
    // breaking waves (non-hydrostatic pressure, cell to cell) alternates between +K and -K from column to column
    if(dt > 1.0e-12)
    {
        pgc->gcsl_start4(p, w, 1);

        SLICELOOP4
        {
            const double wc = w(i, j);
            double wf = 2.0 * wc, sw = 2.0;

            auto add = [&](int ii, int jj, int nIJ)
            {
                if(p->flagslice4[nIJ] > 0 && ii + p->origin_i >= 0 && ii + p->origin_i < p->gknox && jj + p->origin_j >= 0 && jj + p->origin_j < p->gknoy)
                {
                    wf += w(ii, jj);
                    sw += 1.0;
                }
            };

            add(i - 1, j, Im1J);
            add(i + 1, j, Ip1J);

            if(p->j_dir == 1)
            {
                add(i, j - 1, IJm1);
                add(i, j + 1, IJp1);
                wf += 2.0 * wc;
                sw += 2.0;
            }

            phi(i, j) = wf / sw;
        }

        SLICELOOP4
        w(i, j) = phi(i, j);
    }

    // modified Shields parameter (Nielsen 1997)
    SEDSLICELOOP
    {
        const double us = MAX(s->shearvel_eff(i, j), 1.0e-6);
        const double f1 = MAX(0.0, MIN(2.0, 1.0 - p->S152 * w(i, j) / us));
        const double wt = MAX(0.25 * sm1, sm1 - p->S153 * w(i, j) / K);
        const double f = f1 * sm1 / wt;

        s->tau_eff(i, j) *= f;
        s->tau_i(i, j) *= f;
        s->shields_eff(i, j) *= f;
        s->shearvel_eff(i, j) *= sqrt(f);
    }

    // mass exchange with the flow: h -= e dt, the velocity kept
    if(p->S150 == 1 && dt > 1.0e-12)
    {
        SLICELOOP4
        if(s->waterlevel(i, j) > hwet && fabs(w(i, j)) > 0.0)
        {
            const double h0 = d->WL(i, j);
            const double h1 = MAX(hmin, h0 + w(i, j) * dt);
            const double r = h0 > 1.0e-12 ? h1 / h0 : 1.0;

            d->WL(i, j) = h1;
            d->eta(i, j) += h1 - h0;

            for(k = 0; k < p->knoz; ++k)
            {
                d->UH[IJK] *= r;
                d->VH[IJK] *= r;
                d->WH[IJK] *= r;
            }
        }

        pgc->gcsl_start4(p, d->WL, 50);
        pgc->gcsl_start4(p, d->eta, 50);
        pgc->start4V(p, d->UH, 14);
        pgc->start4V(p, d->VH, 15);
        pgc->start4V(p, d->WH, 16);
    }

    // diagnostics
    if(p->simtime >= gw_tprint + 0.25 - 1.0e-9)
    {
        gw_tprint = p->simtime;

        mkdir("./REEF3D_NHFLOW_Sediment", 0777);
        mkdir("./REEF3D_NHFLOW_Sediment/Seepage", 0777);

        char name[256];
        snprintf(name, sizeof(name), "./REEF3D_NHFLOW_Sediment/Seepage/seepage-%05d.dat", p->mpirank);

        ofstream out(name, gw_first ? ios::out : ios::app);
        gw_first = 0;

        SLICELOOP4
        out << setprecision(6) << p->simtime << " " << p->XP[IP] << " " << p->YP[JP] << " " << s->bedzh(i, j) << " " << s->waterlevel(i, j)
            << " " << H(i, j) << " " << w(i, j) << "\n";
    }
}
