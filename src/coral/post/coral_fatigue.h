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
// REEF3D::CORAL: cycle counting and fatigue of a load history (tensions of twines, ropes, chains; section forces).
//
// rainflow       the cycles of a series (core/coral_cycles.h: cycle_counter); what is left at the ends counts as half
//                cycles
// damage         sum of n/N over the cycles (Miner) with a fatigue curve (sn_curve, core/coral_cycles.h)
// equivalent     the range of n_eq equal cycles with the same damage as the counted ones (slope m)

#ifndef CORAL_FATIGUE_H_
#define CORAL_FATIGUE_H_

#include"coral/core/coral_cycles.h"
#include<string>
#include<utility>
#include<vector>

namespace coral
{
    std::vector<load_cycle> rainflow(const std::vector<double> &x);

    double fatigue_damage(const std::vector<load_cycle>&, const sn_curve&);
    double equivalent_range(const std::vector<load_cycle>&, double m, double n_eq);

    // the damage of cables over several sea states: tables of cable_fatigue (io/coral_cable_fatigue.h) with the share of the
    // time of each; per line and component the point (node, place around the cross-section) with the shortest life
    struct cable_life
    {
        std::string line, component;
        double life = 0.0, s = 0.0, theta = 0.0;    // [years], arc length [m], [deg]
        std::vector<double> share;                  // of the damage there, per table
    };
    std::vector<cable_life> sum_cable_damage(const std::vector<std::pair<std::string, double>> &tables);
}

#endif
