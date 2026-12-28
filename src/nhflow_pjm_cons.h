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

#ifndef NHFLOW_PJM_CONS_H_
#define NHFLOW_PJM_CONS_H_

#include"lexer.h"
#include"fdm_nhf.h"
#include"slice.h"

// The horizontal force of the non-hydrostatic pressure on the layers, in conservative form.
//
//   h (dp/dx + sigx dp/dsig)  =  d(h p)/dx + d(h sigx p)/dsig,   as dh/dx + d(h sigx)/dsig = 0
//
// The left side (pressure gradients) is what the projection uses. On the grid the bracket on the right is not zero:
// sigx has the limited slopes of the water level and of the bed (A 524 2) at the level of the stage input, h is the
// level of the stage output. The pressure then puts a net force on the water, although no wall or bed takes it: at the
// front of an oblique bore a force along the coast that the radiation stress does not have, of the order of the
// bed shear stress of a longshore current. The term p (dh/dx + d(h sigx)/dsig)/h closes the balance: summed over the
// column and along the direction only the pressure on the bed and at the ends is left.
// Cartesian grid; returns the term to be added to dp/dx + sigx dp/dsig.
namespace nhflow_pjm_cons
{
inline double x(const lexer *p, slice &WL, const double *P, int i, int j, int k)
{
    const int marge = increment::marge;

    return 0.5*(P[FIJK]+P[FIJKp1])*((WL(i+1,j)-WL(i-1,j))/((p->DXP[IP]+p->DXP[IM1])*MAX(WL(i,j),p->A544))
                                   + (p->sigx[FIJKp1]-p->sigx[FIJK])/p->DZN[KP]);
}

inline double y(const lexer *p, slice &WL, const double *P, int i, int j, int k)
{
    const int marge = increment::marge;

    return 0.5*(P[FIJK]+P[FIJKp1])*((WL(i,j+1)-WL(i,j-1))/((p->DYP[JP]+p->DYP[JM1])*MAX(WL(i,j),p->A544))
                                   + (p->sigy[FIJKp1]-p->sigy[FIJK])/p->DZN[KP]);
}
}

#endif
