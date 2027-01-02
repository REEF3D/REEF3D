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

#ifndef FNPF_FX_MEAN_H_
#define FNPF_FX_MEAN_H_

#include"slice.h"
#include<algorithm>
#include<cmath>

// A 318 3: Fx, Fy at the free surface as the mean of the WENO5 gradients from both sides, Ex, Ey stay upwinded WENO5.
//
// The upwinded Ex enters the free-surface conditions, where its error takes energy out of steep waves, and the sigma terms of the
// Laplace equation, where it puts energy in; the two nearly cancel. The error of an upwinded Fx has no such partner, the
// Laplace equation differentiates Fifsf centrally: long-crested steep seas without breaking gain energy. The mean has no upwind error.
//
// For long-crested steep seas (wave flume) without a breaking model. In short-crested seas the standard scheme (A 318 0) does
// not gain energy and keeps it better than the mean.
//
// At a strong bore in shallow water (run-down on a beach) the mean has too little damping. There Fx goes back to the upwind
// side: from a jump of the water level between two cells of 1 times the smaller water depth on, fully from 2 times. In deep
// water and at breakers with several cells over the front this does not act.

// largest jump of eta between two cells over the smaller depth of the two, over the six faces i-3 .. i+2 of the stencil
inline double fnpf_front_x(slice &eta, slice &WL, int i, int j)
{
    double r=0.0;

    for(int q=i-3; q<i+3; ++q)
    r = std::max(r,std::fabs(eta(q+1,j)-eta(q,j))/std::max(std::min(WL(q+1,j),WL(q,j)),1.0e-6));

    return r;
}

inline double fnpf_front_y(slice &eta, slice &WL, int i, int j)
{
    double r=0.0;

    for(int q=j-3; q<j+3; ++q)
    r = std::max(r,std::fabs(eta(i,q+1)-eta(i,q))/std::max(std::min(WL(i,q+1),WL(i,q)),1.0e-6));

    return r;
}

// up: the upwinded gradient, fm, fp: from the left and from the right, front: fnpf_front_x, _y
inline double fnpf_fx_mean(double up, double fm, double fp, double front)
{
    const double s = std::min(1.0,std::max(0.0,front-1.0));

    return (1.0-s)*0.5*(fm+fp) + s*up;
}

#endif
