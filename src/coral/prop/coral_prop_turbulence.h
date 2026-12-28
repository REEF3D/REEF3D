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
// REEF3D::CORAL: the flow behind a ship in the plane of its propeller (nominal wake, measured or from a flow solver), as factors of
// REEF3D::CORAL: turbulence in the water that comes to a propeller, made, not computed: a sum of waves with random phases that stands still in the water
// ("frozen") and is carried through the propeller,
//   u(x) = sum_m a_m cos(k_m.x + p_m),    a_m.k_m = 0
// Each wave is free of divergence, so the blades that cut it are no sources (coral_prop_inflow.h). The k_m cover the directions evenly
// (a low-discrepancy sequence) and the wave numbers at equal intervals of log k; |a_m|^2 = 4 E(k_m) dk_m with von Karman's spectrum for
// homogeneous isotropic turbulence, w: rms of one component, L: integral length along a line,
//   E(k) = C w^2/ke (k/ke)^4/(1 + (k/ke)^2)^(17/6),    ke = 0.7468/L,    int E dk = 3/2 w^2
// - the one behind coral/acoustic/coral_acoustic_broadband.h, whose theory it can be compared with. The seed changes the phases and the start of
// the sequence: another piece of the same turbulence. The energy of the waves is that of the spectrum exactly, not only on average.
//
// The waves end at the shortest one that panels and steps can carry; the part that is missing is known (resolved()). Those longer than 34 L are
// left out as well, 7e-5 of w^2. Not in it: turbulence that is stronger here than there, or stretched by the hull and by the suction of the
// propeller, or that changes while it passes. w and L are the user's.
//
// Cost: 1.5 ns per wave and point on one thread of an Apple M4 Pro.

#ifndef CORAL_PROP_TURBULENCE_H_
#define CORAL_PROP_TURBULENCE_H_

#include"coral/core/coral_types.h"
#include<vector>

namespace coral
{
    class prop_turbulence
    {
    public:
        // rms velocity of a component [m/s], integral length and shortest wave [m]
        prop_turbulence(double w, double length, double shortest, int waves=600, int seed=1);
        Vec3 at(const Vec3 &x) const;

        double velocity() const {return w_;}
        double length() const {return L_;}
        double shortest() const {return shortest_;}
        int waves() const {return n_;}
        double resolved() const {return share_;}                // part of w^2 in the waves
        static double energy(double k, double w, double length);        // E(k) [m^3/s^2]
        Vec3 wave_number(int m) const {return 2.0*M_PI*Vec3(c_[0][m], c_[1][m], c_[2][m]);}
        Vec3 amplitude(int m) const {return Vec3(c_[4][m], c_[5][m], c_[6][m]);}

    private:
        double w_, L_, shortest_, share_ = 0.0;
        int n_;
        std::vector<double> c_[7];                              // k/(2 pi), phase/(2 pi), a
    };
}

#endif
