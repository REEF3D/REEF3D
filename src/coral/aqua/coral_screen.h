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
--------------------------------------------------------------------*/
// REEF3D::CORAL: the force of the flow on a panel of net (screen model): drag along and lift across the relative
// velocity u, from the solidity, the Reynolds number of the twine and the angle theta between u and the panel normal,
//   F = 1/2 rho A U^2 (cd e_u + cl e_l).
//
// Two laws for the coefficients:
//
// towed (the default of the nets of coral.txt): fitted to measurements on netting of full size,
//   cd = Sn (C90 cos theta + (C0 - 0.71 cos theta) sin^2 theta),   cl = 0.55 Sn^1.2 C90 sin theta cos theta
//   C90 = 1.391 Sn^-0.0933 (Re/1000)^-0.133,   C0 = 0.172 Sn^-0.407 Re^-0.031,   Re = d U/nu (held between 100 and 5500)
// C90, 0.71 and the lift: the towing tests of Fore et al. (2020), Sn 0.15 to 0.32, 0.25 to 2 m/s: the drag face-on within 9 %
// (rms 3 %), at 22 to 67 deg within 15 %, the lift within 25 %. C0, the drag of a net along the flow (about 0.045 of its
// area): Tang, Xu and Hu (2018, PLoS ONE 13(2), e0192206). Not used for the fit: nets of Sn 0.45, 0.61 and 0.70 face-on are
// met within 3 to 10 % (validation 95)
//
// kristiansen (X 320, and 'drag kristiansen'): the law of Kristiansen and Faltinsen (2012, J. Fluids Struct. 34, 218-235). It has no
// drag along the net, is 25 % low for sparse nets at 0.5 m/s, 20 % high at Sn 0.32 and 60 % and more above Sn 0.45 (heavy
// marine growth):
//   cd = cd0 ((1 - a3 - a5) cos theta + a3 cos 3 theta + a5 cos 5 theta),   a3 = 0.01387, a5 = 0.01361
//   cl = cl45 (b2 sin 2 theta + b4 sin 4 theta + b6 sin 6 theta)
//   cd0 = Cc(Re) Sn (2 - Sn)/(2 (1 - Sn)^2),  Re = d U/(nu (1 - Sn)),  Cc the drag of a circular cylinder,
//   cl45 = (cd0/2 - ct45)/sqrt 2,  ct45 = (pi/4) 4 cn45/(8 + cn45),  cn45 = cd0/2
// lift series: kristiansen (b 1.2291, 0.1116, 0: the published fit) or high (b 1.45, 0.05369, 0.000367: the set of
// REEF3D's former nets, 20 - 30 % more lift).
//
// The lift is written with cl/sin theta, a polynomial of c = cos theta, so F is smooth in u and in the area vector (no
// branch at theta = 0, no orientation of the normal needed): the implicit time integration takes its tangent.
//
// induction: the velocity given is that at the panel in a fluid that feels the net (CFD, NHFLOW: the reaction is in the
// momentum equation); the undisturbed velocity of the coefficients follows from the momentum theory,
// U = u (sqrt(1 + cd) + 1)/2. Without it u is the undisturbed velocity (waves and current without a fluid grid).
//
// Sheared or folded panels: the twine stays the same on a smaller area, Sn = Sn0 A0/A, held below Sn_max.
// The coefficient of a screen face-on is held at that of a solid plate (cd_max).

#ifndef CORAL_SCREEN_H_
#define CORAL_SCREEN_H_

#include"coral/core/coral_types.h"

namespace coral
{
    enum class screen_lift {kristiansen, high};
    enum class screen_law {kristiansen, towed};

    struct screen_props
    {
        double Sn = 0.2;             // solidity of the undeformed net
        double d = 0.0025;           // twine diameter of the Reynolds number [m]
        screen_law law = screen_law::kristiansen;
        screen_lift lift = screen_lift::kristiansen;       // of the law kristiansen
        double Cd_scale = 1.0;       // factor on both coefficients (e.g. a knotted net)
        double Sn_max = 0.9;         // the solidity of a sheared panel is held below this
        double cd_max = 2.0;         // the drag coefficient of a panel is held below this (smoothly)
    };

    // drag coefficient of a circular cylinder: 1.45 + 8.55 Re^-0.9 (at most 7) below Re = 32, Goldstein's curve above
    // (its polynomial in log10 Re), constant from Re = 1e4 on
    double cylinder_drag(double Re);

    // solidity of a knotless square mesh of twine d and bar length l, and the twine diameter of a solidity
    double square_mesh_solidity(double d, double l);
    double square_mesh_twine(double Sn, double l);

    // drag coefficient face-on, and drag coefficient and cl/sin(theta) at c = cos(theta), for the undisturbed velocity U
    double screen_cd0(const screen_props&, double Sn, double U, double nu);
    void screen_coefficients(const screen_props&, double Sn, double U, double nu, double c, double &cd, double &cl_s);

    // the force on a panel of area vector a (its normal times its area), rest area A0, in the velocity u relative to it;
    // cd0 (optional): the drag coefficient of the panel face-on to this flow, for its wake
    Vec3 screen_force(const screen_props&, double rho, double nu, const Vec3 &a, double A0, const Vec3 &u, bool induction,
                      double *cd0=nullptr);

    // the same with its derivatives dF/du and dF/da (with induction: central differences of the smooth force)
    Vec3 screen_force(const screen_props&, double rho, double nu, const Vec3 &a, double A0, const Vec3 &u, bool induction,
                      Mat3 &dFdu, Mat3 &dFda);

    // velocity behind a net over the velocity before it (Loland 1991): 1 - 0.46 cd0. The coefficient face-on also for an
    // inclined panel: its drag cd A comes from the stream tube of the cross-section A cos theta, and cd/cos theta is about cd0
    double wake_factor(double cd);
}

#endif
