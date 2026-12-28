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
// REEF3D::CORAL: the transverse sections of a ship's underwater hull along its length, for the long-wave loads on a
// moored ship (coral_hull_flow.h) and the flow of a passing one (coral_passing_ship.h): n strips of the length dx, at the
// centre of each the breadth of the waterline b, the area S and the depth of its centroid z (< 0); x forward from
// amidships.

#ifndef CORAL_SHIP_SECTIONS_H_
#define CORAL_SHIP_SECTIONS_H_

#include<vector>

namespace coral
{
    struct ship_sections
    {
        std::vector<double> x, b, S, z;
        double dx = 0.0;
        double draft = 0.0;

        int size() const {return (int)x.size();}
        double length() const {return dx*size();}
        double beam() const;
        double volume() const;
        double waterplane() const;

        // a hull from its main dimensions and block coefficient: box-shaped sections, full amidships, S falling
        // parabolically to zero over the ends, S/(B T) = 1 - s^2, each of the length 3/2 L (1 - Cb) (Cb >= 2/3; finer
        // hulls: 1 - s^p over half the length, p = Cb/(1 - Cb))
        static ship_sections simple(double L, double B, double T, double Cb, int n);
    };
}

#endif
