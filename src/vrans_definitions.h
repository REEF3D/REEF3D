/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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

// NHFLOW VRANS conventions
// - U,V,W (and UH,VH,WH) are Darcy (filtered) velocities, pressure and eta are intrinsic.
// - Added mass follows van Gent (1995): (1 + c) du/dt = RHS,  c = gamma (1-n)/n^2  (gamma = B 260),
//   i.e. every momentum tendency, including the non-hydrostatic pressure correction, is scaled
//   by CPORNH = 1/(1+c). With B 265 1: CPORNH = n/(1+c_A), c_A = gamma (1-n)/n (see below).
//   NOTE: REEF3D::CFD uses CPOR = 1/(1+c_A), c_A = gamma (1-n)/n (B 266 1, looping.h), the
//   Darcy-velocity form of Jensen et al. (2014); B 266 0 gives the old constant 1/(1+gamma).
// - Continuity: n_s deta/dt + div(Q) = 0 with n_s the porosity of the surface cell.

#define PORVALNH  d->POR[IJK]

// storage coefficient of the continuity n_s deta/dt + div(Q) = 0 (use with k = p->knoz-1):
// VRANS (B 200 1): the porosity at the free surface z = eta (vrans_nhflow_f::update -> d->PORS),
// otherwise the porosity of the surface cell (porous floating bodies, DEM)
#define PORSURFNH  (p->B200==1 ? d->PORS(i,j) : d->POR[IJK])

// a porosity that the flow of NHFLOW passes: VRANS structures (B 200 1), or the particles of REEF3D::DEM (E 28, explicit steps), for
// the wave speeds and the time step (B 206) and the sigma grid that moves through the pores (B 221)
#define PORFLOWNH  (p->B200==1 || (p->E10==1 && p->E28>0 && p->A534!=1))

#define PORVALNH1  (0.5*(d->POR[IJK] + d->POR[Ip1JK]))
#define PORVALNH2  (0.5*(d->POR[IJK] + d->POR[IJp1K]))
#define PORVALNH3  (0.5*(d->POR[IJK] + d->POR[IJKp1]))

// inertia (added mass) factor for porosity n, B 265 0: 1/(1 + C(1-n)/n^2) (van Gent 1995 as above);
// B 265 1: n/(1 + c_A), c_A = C(1-n)/n (VARANS for the superficial velocity, e.g. Liu et al. 1999;
// consistent with the free-surface storage n_s deta/dt: long waves in a porous layer without resistance
// travel at sqrt(g h/(1+c_A)), with B 265 0 they are faster than in open water)
// the porosity is that of the particles of REEF3D::DEM alone: the factor is n. The added mass of the particles reaches the flow as
// the reaction of their force (dem_f::feedback_nhflow); with c_A it counted twice, and in the thin water between stones on a
// slope it drove jets of 4 to 6 m/s that moved the stones
#define PORDEMNH  (p->B200!=1 && p->E10==1 && p->E28>0)

#define CPORNHval(n)  (PORDEMNH ? (n) : p->B265==1 ? (n)*(n)/((n) + p->B260*(1.0-(n))) : 1.0/(1.0 + (p->B260*(1.0-(n))/((n)*(n)))))

#define CPORNH  CPORNHval(PORVALNH)

#define CPORNH1  CPORNHval(PORVALNH1)

#define CPORNH2  CPORNHval(PORVALNH2)

/*
#define PORVALNH  1.0

#define PORVALNH1  1.0
#define PORVALNH2  1.0
#define PORVALNH3  1.0

#define CPORNHval(n)  1.0

#define CPORNH  1.0

#define CPORNH1  1.0

#define CPORNH2  1.0
*/
