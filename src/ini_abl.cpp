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

#include "fdm.h"
#include "ghostcell.h"
#include "initialize.h"
#include "lexer.h"
#include <cmath>
#include <cstdint>
#include <iostream>

/*--------------------------------------------------------------------
I 16 ustar z0 amp zp: initial state for the LES of an atmospheric boundary layer.

u = (ustar/kappa) ln(z/z0) in x, z the height of the velocity point above the bottom of the domain
(global_zmin), 0 below z0; v = w = 0. Below the height zp, random perturbations uniform in
[-amp, amp] are added to u, v and w, to start the turbulence in a periodic domain.

The random numbers come from a hash of the global cell index and the component (splitmix64), so the
initial field does not depend on the number of MPI ranks or the decomposition. The first projection
makes the field divergence-free.
--------------------------------------------------------------------*/

namespace {
// uniform in [-1, 1] from the global index (gi, gj, gk) and the component c
double abl_noise(int gi, int gj, int gk, int c)
{
    uint64_t x = (uint64_t(uint32_t(gi)) << 42) ^ (uint64_t(uint32_t(gj)) << 21) ^ uint64_t(uint32_t(gk)) ^ (uint64_t(c + 1) << 60);
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    x = x ^ (x >> 31);
    return 2.0 * (double(x >> 11) * (1.0 / 9007199254740992.0)) - 1.0;
}

double abl_log(double ustar, double z0, double z)
{
    if(z <= z0)
        return 0.0;

    return (ustar / 0.4) * log(z / z0);
}
}  // namespace

void initialize::abl_ini(lexer *p, fdm *a, ghostcell *pgc)
{
    const double ustar = p->I16_1;
    const double z0 = p->I16_2 > 0.0 ? p->I16_2 : 0.1;
    const double amp = p->I16_3;
    const double zp = p->I16_4;
    const double zb = p->global_zmin;

    if(p->mpirank == 0)
        cout << "I 16: log profile u* " << ustar << " m/s, z0 " << z0 << " m, perturbations " << amp << " m/s below " << zp << " m above z = " << zb << endl;

    ULOOP
    {
        const double z = p->ZP[KP] - zb;
        a->u(i, j, k) = abl_log(ustar, z0, z);

        if(z < zp)
            a->u(i, j, k) += amp * abl_noise(i + p->origin_i, j + p->origin_j, k + p->origin_k, 0);
    }

    VLOOP
    {
        const double z = p->ZP[KP] - zb;
        a->v(i, j, k) = 0.0;

        if(z < zp)
            a->v(i, j, k) = amp * abl_noise(i + p->origin_i, j + p->origin_j, k + p->origin_k, 1);
    }

    WLOOP
    {
        const double z = p->ZN[KP1] - zb;
        a->w(i, j, k) = 0.0;

        if(z < zp)
            a->w(i, j, k) = amp * abl_noise(i + p->origin_i, j + p->origin_j, k + p->origin_k, 2);
    }

    pgc->start1(p, a->u, 10);
    pgc->start2(p, a->v, 11);
    pgc->start3(p, a->w, 12);
}
