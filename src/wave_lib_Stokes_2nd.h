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

#ifndef WAVE_LIB_STOKES_2ND_H_
#define WAVE_LIB_STOKES_2ND_H_

#include "increment.h"
#include "wave_lib_parameters.h"
#include "wave_lib_precalc.h"

using namespace std;

class wave_lib_Stokes_2nd final : public wave_lib_precalc, public wave_lib_parameters, public increment
{
public:
    int wave_lexer_fields() const override { return 0; }
    wave_lib_Stokes_2nd(lexer *, ghostcell *);
    virtual ~wave_lib_Stokes_2nd();

    double wave_horzvel(lexer *, double, double, double);

    double wave_u(lexer *, double, double, double) override final;
    double wave_v(lexer *, double, double, double) override final;
    double wave_w(lexer *, double, double, double) override final;
    double wave_eta(lexer *, double, double) override final;
    double wave_fi(lexer *, double, double, double) override final;

    void parameters(lexer *, ghostcell *) override final;
    bool wave_harmonics(wave_harm &) const override final;
    void wave_prestep(lexer *, ghostcell *) override final;
    bool wave_mass_flux(lexer *, double &, double &) override final;  // B 533

private:
    double singamma, cosgamma;
};

#endif
