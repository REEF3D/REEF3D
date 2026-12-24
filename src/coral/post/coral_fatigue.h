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
// rainflow       the cycles of a series after ASTM E1049-85, 5.4.4 (rainflow counting, three points); what is left at the
//                ends counts as half cycles
// sn_curve       N(R) = a R^-m for the range R of a load divided by ref (the breaking load of a rope: R is then a share of
//                it; the area of a chain: a stress), with a second slope m2 above N_knee where given
// damage         sum of n/N over the cycles (Miner)
// equivalent     the range of n_eq equal cycles with the same damage as the counted ones (slope m)
//
// Named curves (DNV-OS-E301, tension-tension): stud, studless (chain, stress in MPa on both legs), six_strand, spiral
// (steel wire, MPa on the metallic area), polyester (range over breaking strength).

#ifndef CORAL_FATIGUE_H_
#define CORAL_FATIGUE_H_

#include<string>
#include<vector>

namespace coral
{
    struct load_cycle {double range = 0.0, mean = 0.0, count = 0.0;};

    std::vector<load_cycle> rainflow(const std::vector<double> &x);

    struct sn_curve
    {
        double a = 1.0, m = 3.0;
        double m2 = 0.0, N_knee = 0.0;
        double ref = 1.0;
        double cycles(double range) const;                      // to failure
        // ref: d [m] (chain: nominal diameter; steel rope: diameter with the metallic fill 0.6 or 0.8), MBL [N] (polyester)
        static sn_curve named(const std::string &name, double size);
    };

    double fatigue_damage(const std::vector<load_cycle>&, const sn_curve&);
    double equivalent_range(const std::vector<load_cycle>&, double m, double n_eq);
}

#endif
