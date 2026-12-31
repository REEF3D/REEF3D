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

#ifndef SFLOW_PRESSURE_NH_H_
#define SFLOW_PRESSURE_NH_H_

#include"sflow_pressure.h"
#include"sflow_drywall.h"
#include"fdm2D.h"

class sflow_amr;

using namespace std;

// non-hydrostatic pressure (A 220 1-3) split into its steps, so that the mesh refinement
// (sflow_amr) can solve one pressure on level 0 and the patches together:
//   assemble: rows and right-hand side of the grid (sflow_pjm_quad: the bed acceleration first)
//   correct:  velocity correction with the solved pressure
// the level-0 instance hands the solve to sflow_amr::nh_solve when patches exist

class sflow_pressure_nh : public sflow_pressure
{
public:
    sflow_amr *amr = nullptr;

    virtual void assemble(lexer*, fdm2D*, ghostcell*, slice &UH, slice &VH, slice &WL, slice &Un, slice &Vn, double alpha)=0;
    virtual void correct(lexer*, fdm2D*, slice &UH, slice &VH, slice &WH, slice &WL, double alpha)=0;
    int is_active(lexer*, fdm2D*, int, int);
    int is_nhcell(lexer*, fdm2D*, int, int);
    virtual int gcval() const=0;
    // coefficients of the bed pressure in the u, v correction and of the w correction (G 7 1:
    // the synchronisation projection of sflow_amr)
    virtual void coef(double &cbq, double &cwq) const=0;

protected:
    // shared by sflow_pjm_lin and sflow_pjm_quad (sflow_pressure_nh.cpp)
    int active(lexer*, fdm2D*);                     // cell (i,j) solves for the pressure: wet, deep, not breaking
    int nhcell(lexer*, fdm2D*);                     // the same without the breaking flag: a breaking cell has no pressure of its
                                                    // own, but takes the gradient of the pressure of its neighbours
    void poisson(lexer*, fdm2D*, slice&, double);   // pressure matrix; cbed: bed coefficient (lin cb, quad cw)

    // A 221 2 (sflow_drywall.h): the value of the neighbour of cell (i,j) in x (a = -1, 1) or y, mirrored across a wall
    // of dry land (s = 1 even, s = -1 odd: the velocity normal to the wall); hqx, hqy: h q of the neighbour
    double nbx(lexer *p, slice &f, int a, double s=1.0) { return sflow_drywall::wall(p,i+a,j) ? s*f(i,j) : f(i+a,j); }
    double nby(lexer *p, slice &f, int a, double s=1.0) { return sflow_drywall::wall(p,i,j+a) ? s*f(i,j) : f(i,j+a); }
    double hqx(lexer *p, fdm2D *b, slice &WL, int a) { return sflow_drywall::wall(p,i+a,j) ? WL(i,j)*b->press(i,j) : WL(i+a,j)*b->press(i+a,j); }
    double hqy(lexer *p, fdm2D *b, slice &WL, int a) { return sflow_drywall::wall(p,i,j+a) ? WL(i,j)*b->press(i,j) : WL(i,j+a)*b->press(i,j+a); }
    
    // a cell next to a step of the bed steeper than nh_steep per cell (a quay under water, a steep shore, the end of a
    // bank) is hydrostatic. The bed terms of the pressure hold for mild slopes; with the face as a wall alone the
    // collocated projection still grew at the start of a bank of the ship basin (a non-hydrostatic cell between a step of
    // 0.17 m and a wet cell of 5 mm at dx 0.0375 m; without either rule NaN after 12 steps). Up to 1:1: with 2 per cell,
    // and with A 220 1 without a limit, still water next to a quay 14 m high (8 m deep, dx 2.5 m) got into motion by
    // itself, several m/s after 40 s, at any time step. The semi-implicit step has its own rule (sflow_momentum_SI::nh_steep)
    static constexpr double nh_steep = 1.0;
};

#endif
