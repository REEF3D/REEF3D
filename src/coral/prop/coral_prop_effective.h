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
// REEF3D::CORAL: what a propeller makes of the sheared flow behind a ship (nominal wake -> effective wake), without friction.
//
// The boundary layer brings vorticity w = - du/dr to the propeller. The water that the propeller draws in keeps w/r on its way (steady flow, symmetric about the
// shaft, no swirl yet ahead of the disc): w/r = f(psi), psi = int u r dr the stream function. The stream contracts, so at a radius r there is water that came from farther
// out, from the faster part of the layer. The effective flow u_e is what remains when the propeller's own velocity u_a is taken from the whole one:
//        du_e/dr = r f(psi),   psi(r) = int (u_e + u_a) r dr,   f(psi) = (du_n/dr)/r in the nominal flow,   u_e = u_n far out
// (T. T. Huang, N. C. Groves, Effective wake: theory and experiment, 13th Symposium on Naval Hydrodynamics, Tokyo 1980). No constants.
// Here for the means over the circles: a wake that differs much from angle to angle is contracted as its mean. Friction between nominal and effective flow is left out.

#ifndef CORAL_PROP_EFFECTIVE_H_
#define CORAL_PROP_EFFECTIVE_H_

#include<functional>
#include<vector>

namespace coral
{
    class prop_effective
    {
    public:
        // un, ua: nominal and induced velocity along the shaft at a radius; from the hub (radius a) to b, where the nominal flow has no shear any more
        prop_effective(const std::function<double(double)> &un, const std::function<double(double)> &ua, double a, double b, int n=2000);
        double added(double r) const;                           // u_e - u_n
        double change() const {return change_;}                 // of the last repetition, over the largest velocity

    private:
        double a_, h_, change_ = 0.0;
        std::vector<double> d_;
    };
}

#endif
