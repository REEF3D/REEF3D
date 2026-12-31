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
S 156 (NHFLOW): transient pore pressure in the bed, the upward pressure gradient of the rundown
(Sumer et al. 2011: up to about 30 % of the submerged weight of the sand at the surface of the bed).

In every bed column the excess pore water head u(z,t) follows the consolidation (storage) equation
    du/dt = c_v d2u/dz2,
c_v = S 156 [m2/s] where the initial bed is above the still water level (the beach, air in the pores after the
first wetting: slow) and S 158 (default 1 m2/s) more than S 159 (default 0.05 m) below it (saturated: fast),
log-linear in between,
with u = z_b + h at the surface of the bed (hydrostatic head of the flow, z_b at dry columns) and no flux at
the depth S 157 below it; u starts in equilibrium with the surface. c_v = K/(rho g m) with the compressibility
m of the pore water and the skeleton, small where the sand holds air (the swash zone above the still water level).
When the surface head drops faster than the pore pressure can follow (rundown), the pore head below is higher:
an upward pressure gradient i = du/dz at the surface, as a fraction of the submerged weight of the grains
    f = i/((s - 1)(1 - n)),     n = S 24,
which lifts part of the weight: the Shields parameter
    theta' = theta/(1 - f),     -1 <= f <= 0.8,
in tau_eff, tau_i, shearvel_eff and shields_eff (the critical values kept); a rising surface head (uprush,
the arrival of a bore) gives f < 0, a heavier, more stable bed.
Implicit (backward Euler) in time, 100 cells over S 157, the gradient at the surface second order.

Diagnostics: REEF3D_NHFLOW_Sediment/Seepage/porepressure-<rank>.dat every 0.25 s: t x y z_b h f f_max f_min
(f_max, f_min since the start).
--------------------------------------------------------------------*/

void sediment_f::porepressure_nhflow(lexer *p, fdm_nhf *d, ghostcell *pgc)
{
    if(p->S156 <= 0.0)
        return;

    const int nz = 100;
    const double L = p->S157 > 0.0 ? p->S157 : 0.2;
    const double dz = L / double(nz);
    const double rho = p->W1;
    const double sm1 = (p->S22 - rho) / rho;
    const double wsub = sm1 * (1.0 - MIN(0.9, MAX(0.0, p->S24)));
    const double hwet = 2.0 * MAX(p->A544, 1.0e-4);
    const int ncol = p->imax * p->jmax;

    auto head = [&](int ii, int jj)
    {
        const double h = s->waterlevel(ii, jj);
        return s->bedzh(ii, jj) + (h > hwet ? h : 0.0);
    };

    // first call: the pore head in equilibrium with the surface
    if(pp_u.size() == 0)
    {
        pp_u.assign(size_t(ncol) * nz, 0.0);
        pp_cv.assign(size_t(ncol), p->S158);
        pp_f = new slice4(p);
        pp_fmax = new slice4(p);
        pp_fmin = new slice4(p);

        SLICELOOP4
        {
            const double hs = head(i, j);

            // c_v: S 156 above the still water level, S 158 from S 159 below it, log-linear in between
            const double cva = MAX(p->S156, 1.0e-12);
            const double cvb = MAX(p->S158, 1.0e-12);
            const double xi = p->S159 > 0.0 ? MAX(0.0, MIN(1.0, (p->wd - s->bedzh(i, j)) / p->S159)) : (s->bedzh(i, j) > p->wd ? 0.0 : 1.0);

            pp_cv[IJ] = exp((1.0 - xi) * log(cva) + xi * log(cvb));

            for(int q = 0; q < nz; ++q)
                pp_u[size_t(IJ) * nz + q] = hs;

            (*pp_f)(i, j) = (*pp_fmax)(i, j) = (*pp_fmin)(i, j) = 0.0;
        }

        pp_t0 = p->simtime;
        pp_tprint = -1.0e20;
        pp_first = 1;

        if(p->mpirank == 0)
            cout << "S 156: transient pore pressure, c_v = " << p->S156 << " m2/s above, " << p->S158 << " m2/s below the still water level, depth " << L << " m" << endl;
    }

    const double dt = p->simtime - pp_t0;
    pp_t0 = p->simtime;

    slice4 &f = *pp_f;

    if(dt > 1.0e-12)
    {
        vector<double> a(nz), b(nz), c(nz), rhs(nz);

        SLICELOOP4
        {
            double *u = &pp_u[size_t(IJ) * nz];
            const double r = pp_cv[IJ] * dt / (dz * dz);

            // u[0]: surface (Dirichlet), u[1..nz-1] unknowns, no flux at the bottom
            u[0] = head(i, j);

            for(int q = 1; q < nz; ++q)
            {
                a[q] = -r;
                b[q] = 1.0 + 2.0 * r;
                c[q] = -r;
                rhs[q] = u[q];
            }

            rhs[1] += r * u[0];
            a[1] = 0.0;
            b[nz - 1] = 1.0 + r;
            c[nz - 1] = 0.0;

            // Thomas algorithm
            for(int q = 2; q < nz; ++q)
            {
                const double m = a[q] / b[q - 1];
                b[q] -= m * c[q - 1];
                rhs[q] -= m * rhs[q - 1];
            }

            u[nz - 1] = rhs[nz - 1] / b[nz - 1];

            for(int q = nz - 2; q >= 1; --q)
                u[q] = (rhs[q] - c[q] * u[q + 1]) / b[q];

            // upward gradient at the surface, as a fraction of the submerged weight
            const double grad = (-3.0 * u[0] + 4.0 * u[1] - u[2]) / (2.0 * dz);

            f(i, j) = MAX(-1.0, MIN(0.8, grad / wsub));

            if(s->waterlevel(i, j) > hwet)
            {
                (*pp_fmax)(i, j) = MAX((*pp_fmax)(i, j), f(i, j));
                (*pp_fmin)(i, j) = MIN((*pp_fmin)(i, j), f(i, j));
            }
        }
    }

    // Shields parameter with the lifted weight
    SEDSLICELOOP
    {
        const double F = 1.0 / (1.0 - f(i, j));

        s->tau_eff(i, j) *= F;
        s->tau_i(i, j) *= F;
        s->shields_eff(i, j) *= F;
        s->shearvel_eff(i, j) *= sqrt(F);
    }

    // diagnostics
    if(p->simtime >= pp_tprint + 0.25 - 1.0e-9)
    {
        pp_tprint = p->simtime;

        mkdir("./REEF3D_NHFLOW_Sediment", 0777);
        mkdir("./REEF3D_NHFLOW_Sediment/Seepage", 0777);

        char name[256];
        snprintf(name, sizeof(name), "./REEF3D_NHFLOW_Sediment/Seepage/porepressure-%05d.dat", p->mpirank);

        ofstream out(name, pp_first ? ios::out : ios::app);
        pp_first = 0;

        SLICELOOP4
        out << setprecision(6) << p->simtime << " " << p->XP[IP] << " " << p->YP[JP] << " " << s->bedzh(i, j) << " " << s->waterlevel(i, j)
            << " " << f(i, j) << " " << (*pp_fmax)(i, j) << " " << (*pp_fmin)(i, j) << "\n";
    }
}
