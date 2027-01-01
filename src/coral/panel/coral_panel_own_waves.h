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
// The waves that a ship makes herself around a place behind her (hydro/coral_hull_waves.h) from the Rankine seakeeping solution: own_wave_points gives the points of the water
// that rankine_options::probes has to hold, own_waves the table from the results there.

#ifndef CORAL_PANEL_OWN_WAVES_H_
#define CORAL_PANEL_OWN_WAVES_H_

#include"coral/hydro/coral_hull_waves.h"
#include"coral/panel/coral_panel_rankine.h"

namespace coral
{
    // on rings within the radius R about the centre c in three planes across the ship, and their mirror images about y = 0; without those inside the hull or closer to it than half
    // the size of the panels there. Throws if the radius reaches the surface or too few points are left
    std::vector<Vec3> own_wave_points(const panel_mesh &hull, const Vec3 &c, double R);
    // the diffracted wave at the probes x for the mirrored heading (2 pi - beta): x with its mirror images
    void mirror_probes(const std::vector<Vec3> &x, Eigen::MatrixXcd &probe);
    // results[j][i] of the heading beta[j] (ascending, any order of the frequencies, the same for all headings), s the solver with the options o that made them, at the speed U. Motions
    // that were not solved (waves from ahead: sway, roll, yaw) make no waves in the table
    hull_wave_table own_waves(const rankine_seakeeping &s, const rankine_options &o, const std::vector<std::vector<seakeeping_result>> &results, const std::vector<double> &beta, double U,
                              const Vec3 &c, double R);
}

#endif
