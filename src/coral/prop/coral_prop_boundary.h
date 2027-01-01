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
Author: Ahmet Soydan
--------------------------------------------------------------------*/
// REEF3D::CORAL: the boundary layer along a section of a blade, from the velocity that the panel method computes on it. Integral methods in two
// dimensions, one side at a time, from the stagnation point on, as if steady:
//
//   laminar    Thwaites, th^2 = 0.45 nu/U^6 int U^5 ds, with the fits for H and the friction from T. Cebeci and P. Bradshaw, Momentum Transfer in
//              Boundary Layers, 1977
//   turbulent  from the point where Michel's criterion is met, U th/nu > 1.174 (1 + 22400/Rs) Rs^0.46 with Rs = U s/nu, or where the laminar layer
//              would separate (th^2 U'/nu < -0.09), or from a given point (trip) on, with H = 1.4 at first:
//              Head's entrainment, d(U th H1)/ds = 0.0306 U (H1 - 3)^-0.6169, the momentum equation, the friction of Ludwieg and Tillmann,
//              Cf = 0.246 10^(-0.678 H) (U th/nu)^-0.268; H1 = (delta - delta1)/th
//   separated  where H reaches 2.4: the last values before it are given
//
// Not in it: the flow along the span and the rotation, a bubble with laminar separation, the turbulence of the water ahead (it makes the
// layer turbulent earlier), roughness, what the layer does to the flow outside. Compared with XFOIL and with measurements: README.md.
// It serves the sound of the trailing edges (coral/acoustic/) and, with 'performance', the friction of the blades (coral_prop_viscous.cpp).

#ifndef CORAL_PROP_BOUNDARY_H_
#define CORAL_PROP_BOUNDARY_H_

#include<vector>

namespace coral
{
    struct prop_layer
    {
        double U = 0.0, slope = 0.0;                            // outside the layer [m/s], dU/ds [1/s]
        double theta = 0.0, delta1 = 0.0, delta = 0.0;          // thickness of momentum loss, of displacement, whole [m]
        double H = 0.0, cf = 0.0;                               // delta1/theta; friction/(rho U^2/2)
        double start = -1.0;                                    // of the turbulence, along the wall [m]; -1: laminar as far as it was followed
        bool separated = false;                                 // before the end: the values are those there
        bool turbulent() const {return start >= 0.0;}
        // Clauser's parameter of the pressure gradient, theta/tau dp/ds (> 0: the pressure rises)
        double gradient() const {return cf > 0.0 ? -2.0*theta*slope/(cf*U) : 0.0;}
    };

    // the layer at s = end; s [m]: along the wall from the stagnation point (s[0] = 0) in increasing order, U: velocities along the wall there,
    // nu > 0; trip: s from which on it is turbulent (< 0: none)
    prop_layer boundary_layer(const std::vector<double> &s, const std::vector<double> &U, double nu, double end, double trip=-1.0);
}

#endif
