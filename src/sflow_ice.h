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

#ifndef SFLOW_ICE_H_
#define SFLOW_ICE_H_

#include"fnpf_ice.h"

class fdm2D;

using namespace std;

// REEF3D::SFLOW rigid ice floes (A 380): the floe core of fnpf_ice on the free surface of SFLOW, as nhflow_ice.
//
// The lid pressure p of the floes is a surface pressure of the depth-averaged momentum,
//
//     d(UH)/dt = ... - (WL/rho) dp/dx,      p = rho g dtot + p',      dtot = sum_f phi_f draft_f
//
// Explicit schemes (A 210 2, 3): the weight of the floes goes into the well-balanced hydrostatic flux as the
// pressure head of a ship (b->pbh = -dtot, X 402 1): zeta = eta + dtot is flat where floes rest in still water.
// The rest p' (lid spring, damping, lift off) is a central pressure gradient, outside of the HLL jump.
// Semi-implicit scheme (A 210 11-13): p/(rho g) in the level of the ship pressure, the floes once per step with
// the surface moved on by (1 - theta) dt deta/dt (nhflow_ice.h).
//
// The drag of the floes acts on the water column. The surface velocity is the depth average.

class sflow_ice : public fnpf_ice
{
public:
    sflow_ice(lexer*, fdm2D*, ghostcell*);
    virtual ~sflow_ice();

    void ini(lexer*, fdm2D*, ghostcell*);
    void prestep(lexer*, fdm2D*, ghostcell*);
    void stage(lexer*, fdm2D*, ghostcell*, slice&, slice&);
    void source(lexer*, fdm2D*, slice&, int, slice&);
    void drag(lexer*, fdm2D*, int, slice&);
    void step_SI(lexer*, fdm2D*, ghostcell*, slice&);
    void poststep(lexer*, fdm2D*, ghostcell*);
    void timestep(lexer*, fdm2D*, ghostcell*);

    static void check(lexer*, ghostcell*);

protected:
    void surface_velocity(lexer*, int, int, double&, double&) override;
    void air_velocity(lexer*, int, int, double&, double&) override;
    double coriolis(int, int) override;

private:
    void rate(lexer*, slice&, slice&);

    fdm2D *bs;
    slice4 etas;        // surface of the lid in the semi-implicit step
    slice4 pk;          // -p/rho [m2/s2]
    slice4 pd;          // p'/rho = p/rho - g dtot
    slice4 tx,ty;
};

#endif
