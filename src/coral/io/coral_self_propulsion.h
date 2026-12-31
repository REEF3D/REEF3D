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
// REEF3D::CORAL: the revolutions at which a propeller moves its ship: T (1 - t) = R - F, R the resistance of the ship without propeller, F a towing force (a model that is
// towed a little because its friction is larger than that of the ship); or those at which it has a given thrust.
//
// The resistance is the user's: the wave resistance of coral_panel_resistance.h is too low (panel/README.md), and it has no friction. The propeller, and with a line
// hull_propeller the hull with its thrust deduction and the effective wake, are run in time at constant revolutions, on a straight course at the speed that the ship has in the
// input, as in the experiment: not with revolutions that change on the way, for the wake behind the blades and all its matrices belong to one advance. Each run starts anew; the next
// revolutions by the secant through the last two in the logarithms of thrust and revolutions, until the forces agree to the tolerance.
//
// With what is found: the advance coefficient J at which this propeller has the same KT in open water without a cavity, same panels (thrust identity), so the effective wake fraction
// w = 1 - J n D/U, and the efficiencies: open water, relative rotative KQ(open water)/KQ, hull (1 - t)/(1 - w), all three.
// How good it is: io/README.md.

#ifndef CORAL_SELF_PROPULSION_H_
#define CORAL_SELF_PROPULSION_H_

#include"coral/io/coral_hull_propeller.h"
#include"coral/prop/coral_prop_load.h"
#include<string>
#include<vector>

namespace coral
{
    class model;

    struct self_propulsion_settings
    {
        double resistance = 0.0, tow = 0.0;     // [N]
        double thrust = 0.0;                    // > 0: this thrust [N] instead
        double deduction = -1.0;                // >= 0: this t in the balance, not the computed one
        int turns = 7;                          // revolutions of each run; the last one counts
        double tolerance = 1.0e-3;              // of the thrust
        int most = 10;                          // runs
    };

    struct self_propulsion_run {double n = 0.0, T = 0.0, Q = 0.0, t = 0.0, interaction = 0.0, contraction = 0.0, change = 0.0;};

    struct self_propulsion_result
    {
        std::vector<self_propulsion_run> runs;  // the last one is the result
        double speed = 0.0, needed = 0.0;       // of the water along the shaft; T (1 - t) that is needed
        double KT = 0.0, KQ = 0.0, J = 0.0, w = 0.0, open = 0.0, rotative = 0.0, hull = 0.0, power = 0.0;       // open water at J
    };

    // one run at n revolutions per second; h: may be null
    self_propulsion_run captive_run(const model&, const prop_load&, const hull_propeller *h, double n, int turns);
    // throws if it does not come to an end
    self_propulsion_result self_propulsion(const model&, const prop_load&, const hull_propeller *h, const self_propulsion_settings&);
    void write_self_propulsion(const std::string &file, const std::string &name, const self_propulsion_result&, const self_propulsion_settings&);
}

#endif
