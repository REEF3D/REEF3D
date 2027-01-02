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

#ifndef WALL_SPEED_H_
#define WALL_SPEED_H_

#include"field.h"
#include<math.h>

// The wall law (B 10) at a velocity point of component c (0 u, 1 v, 2 w) and a wall face with the side cs (1 to 6): the
// stress goes with the speed along the wall, tau = rho |U| u / u+^2, |U| from the two components along the wall.
// Each component on its own (|u| u) gave a flow at 45 degrees to the grid 0.71 of the friction, and turned the flow
// towards the diagonal.

// the other component along the wall
inline int wall_other(int c, int cs)
{
    const int n = (cs==1 || cs==4) ? 0 : ((cs==2 || cs==3) ? 1 : 2);

    return 3-c-n;
}

// component d at the velocity point (i,j,k) of component c: the mean of the four points around it
inline double wall_mean(field &f, int c, int d, int i, int j, int k)
{
    const int ci=(c==0), cj=(c==1), ck=(c==2);
    const int di=(d==0), dj=(d==1), dk=(d==2);

    return 0.25*(f(i,j,k) + f(i-di,j-dj,k-dk) + f(i+ci,j+cj,k+ck) + f(i+ci-di,j+cj-dj,k+ck-dk));
}

// |U| u from the two components along the wall (ut 0 in 2D: |u| u)
inline double wall_square(double ur, double ut)
{
    return ut==0.0 ? fabs(ur)*ur : sqrt(ur*ur + ut*ut)*ur;
}

#endif
