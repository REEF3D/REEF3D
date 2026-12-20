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


#ifndef FNPF_FSFBC_TERMS_H_
#define FNPF_FSFBC_TERMS_H_

// The nonlinear free-surface conditions of FNPF (A 314 2), one column:
//   deta/dt  = - Fx Ex - Fy Ey + Fz (1 + Exs^2 + Eys^2)
//   dFi/dt   = - Fx^2/2 - Fy^2/2 + Fz^2 (1 + Exs^2 + Eys^2)/2 - g eta
// Ex,Ey: the eta slope upwinded by the surface velocity (transport term);
// Exs,Eys: the symmetric eta slope (mean of both biases) of the slope-squared terms. These have no
// transport direction: with an upwind slope |grad eta|^2 takes the steep flank of every crest and
// Fz |grad eta|^2 lifts it further (OC5 heave plate, 2026-12-19). Unit test: Regression/unit/fnpf_fsfbc_slope_test.cpp

inline double fnpf_kfsfbc_term(double Fx, double Fy, double Fz, double Ex, double Ey, double Exs, double Eys)
{
    return - Fx*Ex - Fy*Ey + Fz*(1.0 + Exs*Exs + Eys*Eys);
}

inline double fnpf_dfsfbc_term(double Fx, double Fy, double Fz, double Exs, double Eys, double g, double eta)
{
    return - 0.5*Fx*Fx - 0.5*Fy*Fy + 0.5*Fz*Fz*(1.0 + Exs*Exs + Eys*Eys) - g*eta;
}

#endif
