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

#ifndef HUMAN_GAIT_H_
#define HUMAN_GAIT_H_

//  How people walk (Z 50): the joint angles of the leg over a gait cycle, from the landing of the foot (0) to its next landing (1),
//  the time of a step and the time on the ground, against the speed over the root of g times the length of the leg.
//  Means of 83 children and adolescents (4 to 17 years) at five speeds (0.17 to 0.69), Schwartz, Rozumalski, Trost (2008),
//  Journal of Biomechanics 41, 1639-1650, electronic addendum, used for adults over the same dimensionless speed; as Fourier
//  series fitted to them, the coefficients quadratic in the speed (rms error 1 degree).
//  Trunk, arms, turning and tilting of the pelvis: 48 cycles of 14 adults at 0.3 to 0.6, from the motion capture database of Carnegie
//  Mellon University (mocap.cs.cmu.edu, created with funding from NSF EIA-0196217), each person with the same weight, the left side as
//  the right one half a cycle later; the coefficients linear in the speed.
//  From the angles and the lengths of the body: the place and the pitch of the foot against the hip, the height of the hip.

#include"human_body.h"

class human_gait
{
public:
    void set(const human_body*, double speed);     // speed [m/s]

    double T = 0.544, off = 0.59;                   // the time of a step [s], the foot leaves the ground [cycles]
    double vh = 0.43;                               // speed/sqrt(g leg)

    double hip(double ph) const {return series(ch,5,ph);}
    double knee(double ph) const {return series(ck,8,ph);}
    double ankle(double ph) const {return series(ca,8,ph);}
    double yaw(double ph) const {return series(cy,3,ph);}      // of the pelvis: this side ahead
    double list(double ph) const {return series(cl,3,ph);}     // of the pelvis: this side up
    // of the trunk, against the way: this side ahead, this side up; the upper arm against the trunk: ahead, away from it, turned outwards;
    // the elbow (the phase: since the foot of the same side has landed)
    double chest(double ph) const {return series(cc,3,ph+lag);}
    double lean(double ph) const {return series(cb,3,ph+lag);}
    double shoulder(double ph) const {return series(cs,2,ph+lag);}
    double away(double ph) const {return series(cw,2,ph+lag);}
    double twist(double ph) const {return series(ct,2,ph+lag);}
    double elbow(double ph) const {return series(ce,3,ph+lag);}

    // the foot against the hip, ahead and up: the middle of the sole, its pitch (toes down: +), the lowest point of the sole
    struct foot {double x, z, pitch, low;};
    foot at(double ph) const;
    double height(double ph) const;                 // the hip over the ground: on the leg that stands, over to the next one as it lands

private:
    static constexpr double lag = 0.03;             // the capture was cut where the foot is farthest ahead: so long before it lands
    static double series(const double *c, int m, double ph);
    double ch[11], ck[17], ca[17], cy[7], cl[7], cc[7], cb[7], cs[5], cw[5], ct[5], ce[7];
    double L1 = 0.43, L2 = 0.43, ah = 0.07, xm = 0.05, ls = 0.1;
};

#endif
