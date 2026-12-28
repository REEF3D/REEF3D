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

#ifndef HUMAN_MAP_H_
#define HUMAN_MAP_H_

//  The place seen from above (Z 50): on a horizontal grid over the whole domain, the same on every rank, the ground
//  (the bed, or the top of a solid: a building), the water level and the mean velocity of the water.  The contacts of
//  the bodies with the ground and with walls, and what the brains see, come from here.

#include"human_body.h"
#include<vector>

class human_map
{
public:
    int nx = 0, ny = 0;
    double x0 = 0.0, y0 = 0.0, dx = 1.0, dy = 1.0;
    bool open[4] = {false,false,false,false};       // x-, x+, y-, y+: the water (and a person) can leave there
    bool slab = false;                              // 2D: one cell in y, no borders there

    std::vector<double> zg, zs, u, v;               // ground, water level, velocity
    std::vector<char> wet, solid;

    void size(int nx_, int ny_)
    {
        nx = nx_; ny = ny_;
        const size_t n = size_t(nx)*size_t(ny);
        zg.assign(n,0.0); zs.assign(n,0.0); u.assign(n,0.0); v.assign(n,0.0);
        wet.assign(n,0); solid.assign(n,0);
    }
    int ci(double x) const {int i = int(std::floor((x-x0)/dx)); return i<0 ? 0 : (i>=nx ? nx-1 : i);}
    int cj(double y) const {int j = int(std::floor((y-y0)/dy)); return j<0 ? 0 : (j>=ny ? ny-1 : j);}
    size_t id(int i, int j) const {return size_t(j)*size_t(nx)+size_t(i);}
    size_t at(double x, double y) const {return id(ci(x),cj(y));}
    bool inside(double x, double y) const {return x>=x0 && x<x0+nx*dx && (slab || (y>=y0 && y<y0+ny*dy));}
    // beyond a border that is closed
    bool closed(double x, double y) const {return (!open[0] && x<x0) || (!open[1] && x>=x0+nx*dx) || (!slab && ((!open[2] && y<y0) || (!open[3] && y>=y0+ny*dy)));}
    double depth(size_t c) const {return wet[c] ? std::max(0.0,zs[c]-zg[c]) : 0.0;}

    // the height of the ground: bilinear, but not across a step (a wall, a kerb higher than hstep)
    double ground(double x, double y) const;
    // the ground and the walls near the point x of a body
    void contact(const human_body::vec &x, human_body::ground &g) const;

    static constexpr double hstep = 0.30;
};

#endif
