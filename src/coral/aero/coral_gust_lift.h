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
// REEF3D::CORAL: lift of thin sections in water that comes with a velocity across the chord which changes along it and in time: the wake of a propeller that
// passes a rudder. Incompressible, small angles, the vortices behind the section go away with the speed U.
//
// w(x,t): velocity of the water across the chord, without the section. With x = - c/2 cos(a), a = 0 at the leading edge (von Karman, Sears 1938):
//        L/rho = U int phi(s - s') dG0 + dI/dt,    G0 = c int w (1 - cos a) da,   I = c^2/2 int w sin^2 a da     (0 to pi)
// G0 the circulation if the water stood still in time, I the impulse of the water that the section moves, s = 2 U t/c. phi: Wagner's function, 1 - sum A exp(-b s)
// with three terms fitted to Theodorsen's function: 0.5 % off at any frequency, the two terms of Jones 2.3 %. Nothing is said about how w moves along the chord: a wave carried along with U gives
// Sears' function, a velocity that is the same along the chord Theodorsen's lift of a plate that moves up and down.
// Left out: the thickness. A thick nose takes the short waves less: with waves shorter than some three thicknesses this lift is an upper bound.

#ifndef CORAL_GUST_LIFT_H_
#define CORAL_GUST_LIFT_H_

#include<deque>
#include<vector>

namespace coral
{
    class gust_lift
    {
    public:
        gust_lift() = default;
        gust_lift(int sections, int points);                    // along the chord: 3 or more per radian of omega c/(2 U), at least 8
        // place of the point i, over the chord from the leading edge
        double at(int i) const;
        int points() const {return np_;}
        // after dt (the same every time) with w[section*points + i] [m/s], U [m/s] and chord [m] of each: lift per span over rho, along w [m^3/s^2]
        const std::vector<double> &step(const std::vector<double> &w, const std::vector<double> &U, const std::vector<double> &c, double dt);
        const std::vector<double> &lift() const {return L_;}
        void reset();
        void save_state(std::vector<double>&) const;
        bool load_state(const std::vector<double>&, size_t &k);

    private:
        int ns_ = 0, np_ = 0;
        std::vector<double> G_, lag_, L_;                       // lag_: three per section
        std::deque<std::vector<double>> I_;                     // the last ones, the newest first
    };
}

#endif
