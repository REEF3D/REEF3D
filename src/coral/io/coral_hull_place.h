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
// REEF3D::CORAL: a hull (panel/coral_panel_hull_potential.h) in the axes of the propeller behind it (prop/coral_prop_load.h), where both are now. For hull_propeller and hull_pressure.

#ifndef CORAL_HULL_PLACE_H_
#define CORAL_HULL_PLACE_H_

#include"coral/panel/coral_panel_hull_potential.h"
#include"coral/prop/coral_prop_load.h"
#include<string>
#include<vector>

namespace coral
{
    struct hull_place
    {
        Mat3 A = Mat3::Identity();                              // axes of the propeller, global (a reflection for a left-handed one); its centre
        Vec3 o = Vec3::Zero();
        std::vector<Vec3> X, Y;                                 // centroids and their mirror images in z = 0, in the axes of the propeller
        std::vector<double> in;                                 // part of a panel that is in the hub (the end of the boss between the roots of the blades): no water on it
    };
    // throws if the hull reaches into the disc of the propeller, or the propeller out of the water (z = 0; not for a hull without a water plane)
    hull_place place(const hull_potential&, const prop_load&, const std::string &who);

    inline Vec3 below(const Vec3 &x) {return Vec3(x.x(), x.y(), -x.z());}
}

#endif
