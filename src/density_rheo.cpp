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

#include "density_rheo.h"
#include "fdm.h"
#include "heaviside.h"
#include "interface_width.h"
#include "lexer.h"
#include "rheology_cfd_3phase.h"

density_rheo::density_rheo(lexer *p)
{
}

density_rheo::~density_rheo()
{
}

double density_rheo::roface(lexer *p, fdm *a, int aa, int bb, int cc)
{
    phival = 0.5 * (a->phi(i, j, k) + a->phi(i + aa, j + bb, k + cc));

    H = heaviside_face(p, a->phi, phival, i, j, k, aa, bb, cc);

    roval = p->W1 * H + p->W3 * (1.0 - H);

    // three-phase slide model (W 140): the mixture with the slide fraction of the face
    if(rheology_cfd_3phase::self != nullptr)
        roval = rheology_cfd_3phase::self->rho_face(p, aa, bb, cc, H);

    return roval;
}

