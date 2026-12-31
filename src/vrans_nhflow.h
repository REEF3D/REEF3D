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

#ifndef VRANS_NHFLOW_H_
#define VRANS_NHFLOW_H_

#include "increment.h"
#include "vrans.h"

class lexer;
class fdm_nhf;
class ghostcell;
class slice;

using namespace std;

class vrans_nhflow
{
public:
    virtual ~vrans_nhflow() {}

    virtual void initialize(lexer *, fdm_nhf *, ghostcell *) = 0;
    virtual void update(lexer *, fdm_nhf *, ghostcell *, double, int) = 0;

    virtual void u_source(lexer *, fdm_nhf *, slice &) = 0;
    virtual void v_source(lexer *, fdm_nhf *, slice &) = 0;
    virtual void w_source(lexer *, fdm_nhf *, slice &) = 0;

    // point-implicit Darcy-Forchheimer drag of the static structures, applied after the stage update:
    // UH /= 1 + fac dt CPORNH (A + B |U|), comp 0,1,2 = UH,VH,WH, fac = RK stage weight
    virtual void implicit_drag(lexer *, fdm_nhf *, double *, double, int) = 0;

    // Darcy-Forchheimer coefficients A [1/s] and B [1/m] of the static structures in cell (i,j,k), zero outside
    // (the semi-implicit NHFLOW has the drag in its column operator, nhflow_momentum_SI_vrans.cpp)
    virtual void si_coeff(lexer *, fdm_nhf *, int, int, int, double &, double &) = 0;

    // porous-media turbulence closure (Nakayama & Kuwahara 1999), B 295 1
    // arguments: KIN, EPS (epsilon or omega); omega_source also gets beta of the k-omega model
    virtual void ke_source(lexer *, fdm_nhf *, double *, double *) = 0;
    virtual void kw_source(lexer *, fdm_nhf *, double *, double *) = 0;
    virtual void eps_source(lexer *, fdm_nhf *, double *, double *) = 0;
    virtual void omega_source(lexer *, fdm_nhf *, double *, double *, double) = 0;

    virtual void eddyv_func(lexer *, fdm_nhf *) = 0;

    virtual void force_calc(lexer *, fdm_nhf *, ghostcell *, double, int) = 0;
};

#endif
