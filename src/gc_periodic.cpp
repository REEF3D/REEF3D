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

#include "field.h"
#include "ghostcell.h"
#include "lexer.h"

void ghostcell::gc_periodic(lexer *p, field &f, int gcv, int cs)
{
    double val1, val2, val3;

    // the rows run over the ghost cells of the other two directions as well (after the wall ghost cells of start1-4):
    // a corner ghost cell (periodic in y, k = -1 under the bed) kept a value of the interior, and the cross terms of the
    // 3D momentum diffusion (w(i,j+1,k-1) in the v equation at the periodic face) read it: a spurious v of 3e-3 m/s in a
    // y-uniform viscous column (Validation/rheology 07) and 1.7e-2 m/s with water
    // every row: the check of the cell flag (PCHECK) read the cell of the index left from before the
    // loop (i in the x rows, j in the y rows, k in the z rows), not one of the row; with the mesh
    // refinement that index was often one of a patch, beyond level 0, and a level-0 row could be
    // skipped (its ghost cells kept zero: the pressure of the composite solve across the edge)
    if(cs == 1)
        for(j = -3; j < p->knoy + 3; ++j)
            for(k = -3; k < p->knoz + 3; ++k)
            {
                // 4 to 1 coupling
                i = p->knox - 1;

                val1 = f(i, j, k);
                val2 = f(i - 1, j, k);
                val3 = f(i - 2, j, k);

                i = 0;

                f(i - 1, j, k) = val1;
                f(i - 2, j, k) = val2;
                f(i - 3, j, k) = val3;

                // 1 to 4 coupling
                i = 0;

                val1 = f(i, j, k);
                val2 = f(i + 1, j, k);
                val3 = f(i + 2, j, k);

                i = p->knox - 1;

                f(i + 1, j, k) = val1;
                f(i + 2, j, k) = val2;
                f(i + 3, j, k) = val3;
            }

    if(cs == 2)
        for(i = -3; i < p->knox + 3; ++i)
            for(k = -3; k < p->knoz + 3; ++k)
            {
                // 2 to 3 coupling
                j = p->knoy - 1;

                val1 = f(i, j, k);
                val2 = f(i, j - 1, k);
                val3 = f(i, j - 2, k);

                j = 0;

                f(i, j - 1, k) = val1;
                f(i, j - 2, k) = val2;
                f(i, j - 3, k) = val3;

                // 3 to 2 coupling
                j = 0;

                val1 = f(i, j, k);
                val2 = f(i, j + 1, k);
                val3 = f(i, j + 2, k);

                j = p->knoy - 1;

                f(i, j + 1, k) = val1;
                f(i, j + 2, k) = val2;
                f(i, j + 3, k) = val3;
            }

    if(cs == 3)
        for(i = -3; i < p->knox + 3; ++i)
            for(j = -3; j < p->knoy + 3; ++j)
            {
                // 6 to 5 coupling
                k = p->knoz - 1;

                val1 = f(i, j, k);
                val2 = f(i, j, k - 1);
                val3 = f(i, j, k - 2);

                k = 0;

                f(i, j, k - 1) = val1;
                f(i, j, k - 2) = val2;
                f(i, j, k - 3) = val3;

                // 5 to 6 coupling
                k = 0;

                val1 = f(i, j, k);
                val2 = f(i, j, k + 1);
                val3 = f(i, j, k + 2);

                k = p->knoz - 1;

                f(i, j, k + 1) = val1;
                f(i, j, k + 2) = val2;
                f(i, j, k + 3) = val3;
            }
}

// serial periodic directions (periodic = 1): copy the first ghost layer of an ijk array
// (iterates of the ijk solvers), as gc_periodic does for fields
void ghostcell::gc_periodic_ijk(lexer *p, double *f)
{
    if(p->periodic1 == 1)
        for(j = 0; j < p->knoy; ++j)
            for(k = 0; k < p->knoz; ++k)
            {
                i = -1;
                int g = IJK;
                i = p->knox - 1;
                f[g] = f[IJK];

                i = p->knox;
                g = IJK;
                i = 0;
                f[g] = f[IJK];
            }

    if(p->periodic2 == 1)
        for(i = 0; i < p->knox; ++i)
            for(k = 0; k < p->knoz; ++k)
            {
                j = -1;
                int g = IJK;
                j = p->knoy - 1;
                f[g] = f[IJK];

                j = p->knoy;
                g = IJK;
                j = 0;
                f[g] = f[IJK];
            }

    if(p->periodic3 == 1)
        for(i = 0; i < p->knox; ++i)
            for(j = 0; j < p->knoy; ++j)
            {
                k = -1;
                int g = IJK;
                k = p->knoz - 1;
                f[g] = f[IJK];

                k = p->knoz;
                g = IJK;
                k = 0;
                f[g] = f[IJK];
            }
}

// the periodic copy of the serial periodic directions with the ghost cells of the other directions (corners)
void ghostcell::gc_periodic_corners(lexer *p, field &f, int gcv)
{
    if(p->periodic1 == 1)
        gc_periodic(p, f, gcv, 1);

    if(p->periodic2 == 1)
        gc_periodic(p, f, gcv, 2);

    if(p->periodic3 == 1)
        gc_periodic(p, f, gcv, 3);
}
