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
// REEF3D::CORAL: the edge of a round stream (the slipstream of a propeller) across which a lifting surface stands, in linear theory.
//
// Inside the water runs with U, outside with V. At the edge the pressure and the direction of the flow are the same on both sides: with the potential p of what
// the surface adds, U p and p_n/U go on. With s = U p both conditions are those of a medium with two conductivities 1/U^2 and 1/V^2: s goes on, s_n/U^2 goes on.
// A horseshoe vortex of the circulation G in water of the speed Uj is one of the strength Uj G in s; the edge answers with sources m on it:
//        m/2 + q M m = -q s_n(horseshoe),    q = (U^2 - V^2)/(U^2 + V^2),   M m: velocity of the other sources across the edge
// and the velocity at a point where the water runs with Ui is grad s/Ui. So the influence of horseshoe j on element i is Uj/Ui times that of the horseshoe in
// water without an edge and of its sources.
// Limits (coral_slipstream_test): a stream much wider than the surface: none; one much thinner than the chord: the surface has the lift of the water outside, although
// U is larger; a small wing in the middle of a stream in water at rest: the turning 0.125 S/C CL of a free jet (Glauert, Prandtl), S its area, C that of the stream.
// Strip by strip (2D images of the bound vortex) the lift of a rudder would be 24 % too large at U/V 1.7: the edge acts on the trailing vortices above all.

#ifndef CORAL_STREAM_EDGE_H_
#define CORAL_STREAM_EDGE_H_

#include"coral/core/coral_types.h"
#include<vector>

namespace coral
{
    class stream_edge
    {
    public:
        struct shape
        {
            Vec3 start = Vec3::Zero(), axis = Vec3::UnitX();    // of the stream; it runs along the axis
            double radius = 1.0, length = 10.0;
            double at = 0.0, scale = 1.0;                       // distance from the start and length of the surface along the axis: finer there
            double mirror = 0.0, plane = 0.0;                   // sign of the images in a plane z = plane (0: none): 1 a wall, -1 a free surface; no edge beyond it
            double side = 1.0;                                  // the stream is above (1) or below (-1) the plane
        };
        stream_edge() = default;
        stream_edge(const shape&, double q, int around=24, int along=24);

        struct horseshoe {Vec3 a, b, ua, ub;};                  // as horseshoe_velocity (coral_lifting.h), no cores
        // velocities at the points of the sources that answer to horseshoes of the strength 1 in s: [i*n + j], point i, horseshoe j of n
        std::vector<Vec3> answer(const std::vector<horseshoe>&, const std::vector<Vec3> &points) const;
        int panels() const {return (int)pan_.size();}

    private:
        struct panel {Vec3 c[4], x, n;};
        Vec3 with_image(const Vec3 &p, const panel&) const;
        shape s_;
        double q_ = 0.0;
        std::vector<panel> pan_;
        Eigen::PartialPivLU<MatX> lu_;
    };
}

#endif
