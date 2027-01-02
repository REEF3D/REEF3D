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

#ifndef OUTFLOW_PRESSURE_H_
#define OUTFLOW_PRESSURE_H_

#include<algorithm>
#include<cmath>
#include"lexer.h"
#include"fdm.h"
#include"heaviside.h"
#include"increment.h"
#include"interface_width.h"

// pressure in the outflow ghost cells of the boundary cell (i,j,k), B 77
// (one definition for the ghost cells of ioflow_f / iowave / ioflow_v and the Poisson rows)
//
//  0  zero gradient: the cell value
//  1  controlled outflow, pressure condition: hydrostatic from the outflow water level
//     (F 60 / F 62) for F 50 = 2, 3; the cell value for F 50 = 1, 4 and with a relaxation
//     beach (B 99 = 1, 2), where the beach sets the free surface and the velocities
//  2  controlled outflow, free surface condition (F 62, F 64 ramp, ioflow_waterlevel): the cell
//     value; the level set alone holds the level (a hydrostatic value from the ramped level drove
//     air jets and blew up the drawdown start of the ogee weir case)
//
// p->fsfout: F 60 / F 62 (ini_phi), during the run F 62 with the ramp F 64 (ioflow::fsfoutflow).
// In the Poisson row of an outflow face (poisson_pcorr) the Dirichlet value of the correction is
// outflow_pressure() - cell pressure: the boundary face velocity is not part of the momentum step,
// so the ghost pressure alone has no effect.
// 3  controlled outflow, as 1 with the density of the smoothed interface integrated over the column:
//    p = g [rho_a (F62 - z) + (rho_w - rho_a) I(F62 - z)], I(phi) the integral of the Heaviside
//    function (I = phi in the water beyond the band, 0 in the air beyond it).  B 77 1 takes
//    (F62 - z) rho(cell) g, the density of the cell times the depth: in the interface band that is
//    not the pressure of the column (an air cell just above the surface got a negative pressure,
//    the column above it a positive one, some 20 Pa): a still tank with an outflow at its own level
//    drew the air in at 0.5 m/s and the water at 0.1 m/s.  Deep in the water and in the air both
//    are the same.
// 4  controlled outflow in the water only: the pressure of 3 in the water below the interface band of
//    the outflow level, the pressure of the cell in the band and the air, p = H p_3 + (1-H) p with H the
//    Heaviside of F62 - z - e (half width e: 1 from 2 e below the outflow level down, 0 from the level
//    up).  With 1 and 3 the pressure the boundary sets in the band and the air is off the pressure the
//    discrete projection builds through the smoothed interface inside by a fraction of a pascal to a
//    few pascals; nothing at the boundary stops the light fluid there, the air left at the top and the
//    band was pulled in under it: a circulation at the boundary that grew without bound.  Still tank
//    1.0 x 0.52 m, 0.38 m water, outflow at its own level, 2D, 20 mm, N 40 5: the largest velocity
//    after 20 s 1.58 m/s with 3 (4.8 m/s at 46 s), 0.03-0.06 m/s with 4 (0.17 m/s at 52 s); the
//    weight H(F62 - z) instead (the band half prescribed) 0.08 m/s at 20 s, 0.84 m/s at 60 s.  The
//    upper boundary of the lock of validation 27 (an outflow boundary used as the upstream reservoir):
//    0.08, 0.26, 0.44 m/s in the band at 10, 15, 18.8 s with 3 (the air out at the top, the band in),
//    6-9 m/s of air with 1.  The water below the band keeps the hydrostatic pressure of the outflow
//    level: the boundary still feeds or drains the domain as a reservoir.
//  5  controlled outflow open for long waves (outflow_level.h, ioflow::fsfoutflow_open): the pressure of 3 with a level that
//    gives way for the waves. With 4 the surface at the outflow stands lower than the level asked for in a fast flow
//    (1.236 m for 1.25 m at 1.3 m/s, cells of 0.1 m; 1.250 m with 3), which 5 would double
// With the particles (F 81 1, 2), no discharge (B 60) and no waves (B 90) the end is a reservoir (pic_f_waves.cpp, outflow_reservoir)
//    and 1, 3, 4 give u^2/2 less where the water comes in: what it costs to bring it from rest to that speed.  F 81 1 has no air:
//    4 is 3 there, the pressure is given up to the surface.  Without the two and the limit of the speed (pic_f::reservoir_speed)
//    a tank of 2 m filling from 0.30 m to 0.38 m, 2D, 40 mm, had 3 m/s in at the surface and 1.5 m/s out at the bottom after 2.5 s,
//    the shear at the boundary fed itself, and the water stood up to 0.85 m deep; with them 0.50 m at most, then around
//    0.38 m, as with the level set (validation PICFSF/67)
// 10  free stream: zero pressure in the liquid, the cell value in the gas, (1-H) p
inline bool outflow_reservoir(lexer *p)
{
    return (p->F81==1 || p->F81==2) && p->B60==0 && p->B90==0 && p->periodic1==0 && p->F62>-1.0e19 && (p->F50==2 || p->F50==3)
        && (p->B77==1 || p->B77==3 || p->B77==4);
}

inline double outflow_pressure(lexer *p, fdm *a, int i, int j, int k)
{
    const int marge = increment::marge;
    const bool reservoir = outflow_reservoir(p);
    const double uin = reservoir ? std::min(a->u(i,j,k),0.0) : 0.0;
    const double head = 0.5*p->W1*uin*uin;

    if((p->B77==3 || p->B77==4 || p->B77==5) && (p->F50==2 || p->F50==3) && !(p->B90>0 && (p->B99==1 || p->B99==2)))
    {
        const double z = (p->G502==1) ? p->ZSP[IJK] : p->ZP[KP];
        const double e = interface_width(p,a->phi,i,j,k);
        const double phi = p->fsfout - z;

        double I = 0.0;
        if(phi>=e)
        I = phi;
        else if(phi>-e)
        I = 0.5*(phi + e) + (phi*phi - e*e)/(4.0*e) - (e/(2.0*PI*PI))*(cos(PI*phi/e) + 1.0);

        const double p3 = fabs(p->W22)*(p->W3*phi + (p->W1 - p->W3)*I) - head;

        if(p->B77==3 || p->B77==5 || (reservoir && p->F81==1))
        return p3;

        // B 77 4: the water below the band, the pressure of the cell above it
        const double H = heaviside(phi-e,e);

        return H*p3 + (1.0-H)*a->press(i,j,k);
    }

    if(p->B77==1 && (p->F50==2 || p->F50==3) && !(p->B90>0 && (p->B99==1 || p->B99==2)))
    {
    double z = (p->G502==1) ? p->ZSP[IJK] : p->ZP[KP];

    return (p->fsfout - z)*a->ro(i,j,k)*fabs(p->W22) - head;
    }

    if(p->B77==10)
    {
    double eps = 0.6*(1.0/3.0)*(p->DXN[IP] + p->DYN[JP] + p->DZN[KP]);

    return (1.0-heaviside(a->phi(i,j,k),eps))*a->press(i,j,k);
    }

    return a->press(i,j,k);
}

#endif
