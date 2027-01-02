/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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


#ifndef CAR_SKIN_H_
#define CAR_SKIN_H_

#include"car_body.h"
#include<vector>
#include<array>

/*
The outer surface of a car for the output: a plain body of its type with windows, lights and wheels, no make. Lofted from
cross sections along the car, in the measures of car_body. The doors open and the side windows go down; seats inside. The forces do not use this surface.
*/

class car_skin
{
public:
    typedef car_body::vec vec;
    enum parts {PAINT, GLASS, TRIM, TYRE, RIM, LAMP, TAIL, UNDER, SEAT};

    explicit car_skin(const car_body&);

    struct point {vec x; int part; int wheel; int door;};      // wheel: -1 or 0 to 3, about its axle; door: -1 or 0 to 3, which turns about its front edge
    std::vector<point> pt;
    std::vector<std::array<int,3>> tri;

    void pose(const car_body&, float *x, float *u) const;

private:
    void shell(const car_body&);
    void wheels(const car_body&);
    void inner(const car_body&);
    void patch(const std::vector<vec>&, int nu, int nv, int part, int wheel, bool flip);
};

#endif
