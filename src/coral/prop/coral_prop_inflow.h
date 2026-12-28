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
// Between the angles: periodic cubic splines (kinks in the angle would sound); between the radii cubics with the slopes of parabolas
// through three of them, beyond the last one constant, inside the first one to the mean velocity of its ring on the shaft.
//
// The values are those in the plane of the propeller, x = 0. Kept the same for all x they would make water: ur and ut have the divergence
//   d(r, theta) = dur/dr + ur/r + 1/r dut/dtheta
// and the blades, which displace that water, would sound like a volume that pulsates at the blade rate, louder far away than their
// loads. So the field goes on along the shaft as continuity asks for:
//   ux(x) = ux(0) - g(x) d,   (ur, ut)(x) = g'(x) (ur, ut)(0),   g = L tanh(x/L)
// It is free of divergence everywhere, all values given are kept, and near the propeller dux/dx = -d. L (2 radii) only bounds it far
// away. free_of_divergence(false): the same for all x. The direction in which the shaft is approached counts there for ux.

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
        void free_of_divergence(bool b, double L=2.0) {free_ = b; L_ = L;}
        // (ux, uy, uz) in the frame of the propeller at the point p, R: its radius
        Vec3 at(const Vec3 &p, double R) const;
        // of the values in the plane x = 0, times R
        double divergence(const Vec3 &p, double R) const;
        // over the disc between the radii a and b (over R), of ux
        double mean(double a, double b) const;

    private:
        // u (ux, ur, ut) at x = 0, r over R; its derivatives with r and theta
        void plane(double r, double t, Vec3 &u, Vec3 &ur, Vec3 &ut) const;
        void ring(int ir, double t, Vec3 &u, Vec3 &ut) const;

        bool free_ = true;
        double L_ = 2.0;
        std::vector<double> r_, t_;                     // t_ has the first angle + 2 pi at the end
        std::vector<Vec3> u_, m_;                       // values, second derivatives; per radius t_.size()
        Vec3 axis_ = Vec3::Zero();                      // (ux, uy, uz) at r = 0
    };
}

#endif
