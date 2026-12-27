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
// REEF3D::CORAL: the flow behind a ship in the plane of its propeller (nominal wake, measured or from a flow solver), as factors of
// the speed of the water along the shaft far ahead.
//
// File, # comment:  r/R  theta [deg]  ux  ur  ut   on a complete grid of radii and angles, in any order. theta from the top, clockwise
// seen from downstream; ux downstream, ur outwards, ut towards growing theta. All angles once: 0 or 360, not both.
// Between the angles: periodic cubic splines (kinks in the angle would sound); between the radii linear, beyond them constant.
// The field does not depend on x; it need not be free of divergence, which the blades' pressures do not ask for.

#ifndef CORAL_PROP_INFLOW_H_
#define CORAL_PROP_INFLOW_H_

#include"coral/core/coral_types.h"
#include<string>
#include<vector>

namespace coral
{
    class prop_inflow
    {
    public:
        bool read(const std::string &file, std::string &msg);
        // rows of r (over R), angles [rad] and u(ir*nt + it) as (ux, ur, ut)
        bool set(const std::vector<double> &r, const std::vector<double> &t, const std::vector<Vec3> &u, std::string &msg);
        // (ux, uy, uz) in the frame of the propeller at the point p, R: its radius
        Vec3 at(const Vec3 &p, double R) const;
        // over the disc between the radii a and b (over R), of ux
        double mean(double a, double b) const;

    private:
        Vec3 ring(int ir, double t) const;
        std::vector<double> r_, t_;                     // t_ has the first angle + 2 pi at the end
        std::vector<Vec3> u_, m_;                       // values, second derivatives; per radius t_.size()
    };
}

#endif
