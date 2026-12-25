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


#include"fnpf_rk.h"
#include"lexer.h"
#include"fdm_fnpf.h"
#include"ghostcell.h"
#include"slice4.h"
#include<cmath>

// Shells on the water (REEF3D::CORAL fluid_sheet): the water under them follows the shell also within a facet.
// The pressure of a facet is constant over it, so the cells of one facet could form short free waves of their own, which a
// shell does not allow: in steep waves they grew at its edge to the height of the waves, the slope from cell to cell went
// above 1 and the height under a facet rose with its pressure. A pressure on deta/dt (ek) takes them out: over three
// covered columns the second difference D of deta/dt, p = rho C dx/dt D^T w D (deta/dt)/16. It is symmetric, only takes
// energy, has no force and no moment on the shell, and goes with (k dx)^4: 2 dx waves decay within about two steps, waves of
// 20 cells lose less than 1 % of their amplitude over their own length.
void fnpf_rk::lid_short(lexer *p, fdm_fnpf *c, ghostcell *pgc, slice &ek, slice &fk)
{
    slice4 v(p), q(p);
    slice4 &w = *c->lidw;

    SLICELOOP4
    v(i,j) = ek(i,j);
    pgc->gcsl_start4(p,v,1);

    const double C = (p->j_dir ? 0.125 : 0.25)/p->dt/16.0;

    // x
    SLICELOOP4
    q(i,j) = w(i-1,j)*w(i,j)*w(i+1,j)*(v(i+1,j) - 2.0*v(i,j) + v(i-1,j));
    pgc->gcsl_start4(p,q,1);

    SLICELOOP4
    if(w(i,j)>0.0 && p->wet[IJ]==1)
    fk(i,j) -= C*p->DXN[IP]*(q(i+1,j) - 2.0*q(i,j) + q(i-1,j));

    // y
    if(p->j_dir)
    {
        SLICELOOP4
        q(i,j) = w(i,j-1)*w(i,j)*w(i,j+1)*(v(i,j+1) - 2.0*v(i,j) + v(i,j-1));
        pgc->gcsl_start4(p,q,1);

        SLICELOOP4
        if(w(i,j)>0.0 && p->wet[IJ]==1)
        fk(i,j) -= C*p->DYN[JP]*(q(i,j+1) - 2.0*q(i,j) + q(i,j-1));
    }
}
