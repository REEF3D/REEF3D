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

#ifndef NHFLOW_ICE_H_
#define NHFLOW_ICE_H_

#include"fnpf_ice.h"

class fdm_nhf;

using namespace std;

// REEF3D::NHFLOW rigid ice floes (A 380): the floe core of fnpf_ice on the free surface of NHFLOW.
//
// The lid pressure p of the floes acts on the top of the water columns. The non-hydrostatic pressure keeps
// P = 0 there, so p enters the momentum of a column as a surface pressure, constant over the depth:
//
//     d(UH)/dt = ... - (WL/rho) dp/dx,      p = rho g dtot + p',      dtot = sum_f phi_f draft_f
//
// Explicit schemes (A 510 2, 3). The weight of the floes at their equilibrium draft, rho g dtot, goes with the
// gravity term: d->zeta = eta + dtot is the level of the hydrostatic terms (as under a hull, X 13 2). It is flat
// where floes rest in still water, so the depressions under the floes are an exact steady state of the scheme:
// no flow, no smoothing of the depressions by the HLL jump term. The rest p' (lid spring, damping, lift off) is a
// central pressure gradient; it is kept out of the HLL jump, whose damping would grow with the lid stiffness.
// The floes advance with the RK stages of the free surface: loads at the stage input, the same SSP combination.
//
// Semi-implicit scheme (A 510 11-13). One step: p/(rho g) joins the level of the ship pressure (X 10 3) in the
// compact face gradients next to eta. The surface under the lid spring is that of t^n moved on by
// (1 - theta) dt deta/dt, and the floes move with their new velocity: the lid, explicit in an implicit scheme,
// is then neutrally stable (determinant 1) below the lid time step limit (A 403). Planar floes (A 381 0) have no
// lid limit: the time step of the semi-implicit scheme stays.
//
// The rate deta/dt of the lid damping is -div of the depth-integrated discharge at the stage input. The drag of
// the floes (skin A 383, edges A 417) acts on the water of the top layer.

class nhflow_ice : public fnpf_ice
{
public:
    nhflow_ice(lexer*, fdm_nhf*, ghostcell*);
    virtual ~nhflow_ice();

    void ini(lexer*, fdm_nhf*, ghostcell*);
    void prestep(lexer*, fdm_nhf*, ghostcell*);
    void stage(lexer*, fdm_nhf*, ghostcell*, const double*, const double*);
    void source(lexer*, fdm_nhf*, int, double*);
    void drag(lexer*, fdm_nhf*, int, double*);
    void step_SI(lexer*, fdm_nhf*, ghostcell*, slice&);
    void poststep(lexer*, fdm_nhf*, ghostcell*);
    void timestep(lexer*, fdm_nhf*, ghostcell*);

    static void check(lexer*, ghostcell*);

protected:
    void surface_velocity(lexer*, int, int, double&, double&) override;
    void air_velocity(lexer*, int, int, double&, double&) override;
    double coriolis(int, int) override;

private:
    void rate(lexer*, ghostcell*, const double*, const double*);

    fdm_nhf *dn;
    slice4 zeta;        // level of the hydrostatic terms, eta + dtot
    slice4 pk;          // -p/rho [m2/s2]
    slice4 pd;          // p'/rho = p/rho - g dtot
    slice4 dst;         // dtot of the stage input
    slice4 tx,ty;
};

#endif
