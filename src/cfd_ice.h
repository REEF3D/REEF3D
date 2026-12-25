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

#ifndef CFD_ICE_H_
#define CFD_ICE_H_

#include"fnpf_ice.h"
#include"sliceint4.h"

class fdm;
class field;

using namespace std;

// REEF3D::CFD rigid ice floes (A 380): the floe core of fnpf_ice on the free surface of the level set.
//
// The lid pressure p(x,y) of the floes acts on the water surface: the pressure of the water jumps by p across the
// interface under a floe. With H the water fraction, p H is taken out of the pressure of the projection,
// P = P_total - p H, and what remains of the jump is a horizontal body force on the water of the column,
//
//     rho Du/Dt = -grad P + rho g - H grad p
//
// as the surface pressure of the depth-integrated models (nhflow_ice). No force is concentrated at the interface.
// a->press (also in the output) is P: the pressure of the water under a floe is a->press + p.
//
// The free surface z_s(x,y) is the highest crossing phi = 0 of a column from water to air, its rate
// dz_s/dt = w - u dz_s/dx - v dz_s/dy with the velocities below the surface. The floes move with the stages of the
// momentum scheme in the order of the free surface: SSP-RK stage: the level set, then the floes with the same
// velocities, the loads on the new surface, their velocities with the momentum; one-step scheme (N 40 5): loads and
// velocities with the momentum, the positions with the new velocities, as the level set after the projection.
//
// The drag of the floes (A 383, A 417) acts on the cell below the surface. The water over a floe is part of the
// resolved free surface: no overwash model (A 414).

class cfd_ice : public fnpf_ice
{
public:
    cfd_ice(lexer*, fdm*, ghostcell*);
    virtual ~cfd_ice();

    void ini(lexer*, fdm*, ghostcell*);
    void prestep(lexer*, fdm*, ghostcell*);
    void stage(lexer*, fdm*, ghostcell*, int, int, double, double, field&, field&, field&);
    void source(lexer*, fdm*, int);
    void poststep(lexer*, fdm*, ghostcell*);
    void timestep(lexer*, fdm*, ghostcell*);

    static void check(lexer*, ghostcell*);

protected:
    void surface_velocity(lexer*, int, int, double&, double&) override;

private:
    void surface(lexer*, fdm*, ghostcell*, field&, field&, field&);

    slice4 zs;          // free surface above the still water level
    slice4 us,vs;       // velocity of the water below the surface, cell centres
    sliceint4 ks;       // cell below the surface, -1: no water
    slice4 pk;          // -p/rho [m2/s2]
    slice4 tx,ty;
};

#endif
