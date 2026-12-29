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
// REEF3D::CORAL panel solver: the steady wave resistance of a ship with the nonlinear free-surface conditions (after the
// raised-panel iterative Dawson method of Raven 1996, "A solution method for the nonlinear ship wave resistance problem").
//
// The ship advances at U along +x, in her frame the water comes with -U e_x; V = -U e_x + grad phi, phi of Rankine sources on the wetted
// hull and on panels above the water surface (no images about z = 0), with their images about y = 0. On the wave surface z = zeta:
//   V_x zeta_x + V_y zeta_y - V_z = 0,    zeta = (U^2 - |V|^2)/(2 g).
// Iteration from the still water plane and the double-body flow: with the surface H and the velocity V0 of the last solution the next one is
//   (V0 . grad_h) [(U^2 + |V0|^2 - 2 V0 . V)/(2 g)] + (V - V0) . grad H - V_z = 0     at the points of the surface H,
//   V . n = 0                                                                        on the hull below H,
// a linear system for the sources; then zeta from Bernoulli's equation (at most relax of the change), the points moved to it, the hull cut
// anew at the wave along its side, the source panels put at the height raise dx above the surface. The derivatives along the surface: upwind 4-point
// differences along the grid lines (no waves ahead of the ship), three points across them. When it has converged both conditions hold where
// the water is: the residuals are taken there, |V . (zeta_x, zeta_y, -1)|/U and |zeta(V) - H| 2 g/U^2, the largest of all points.
//
// The hull is a mesh with its freeboard, high enough for the wave at the bow. Resistance, vertical force and trim moment: the pressure
//   p = rho/2 (U^2 - |V|^2) - rho g z     over the hull up to the wave, less the double-body flow's drag on the hull cut at z = 0 (zero in
// exact arithmetic: the error of the panels). running_trim: the hull sinks and trims with the iteration until weight and forces balance.
//
// The source panels lie a quarter of dx further downstream than the points of the surface: without that shift the raised panels with this
// difference let waves grow from the after end of the grid, and the iteration diverges (Raven shifts them for the same reason).
//
// Transom sterns (after Raven): the panels at the after end of the mesh that face aft are a transom. If its lower edge lies less than
// 0.3 U^2/(2 g) above the still water at the centre the flow is taken to leave it there and the transom to stay dry (its panels are left out):
// between the centre plane and the rows beside the ship lie more rows of panels, over the half breadth where the wave along the side
// reaches the edge; the differences along them begin at the edge, where the surface has the height of the edge (no pressure). This half
// breadth is found with the wave. The first steps are then smaller, and the wave along the side is the mean of two steps: the waterline
// moves far along a flat counter. A transom deep in the water at low speed is not dry in reality; the method does not see that.
//
// Shallow water and tanks (depth, tank_width): each source has its image below the bed z = -h, and those in the walls y = +-W/2 (their row:
// the near ones as panels, the next as points, the rest as a line). The double-body flow of the start lies between the bed and the still water: rows
// of images 2 h apart, away from the source the mean over the depth, whose sum over the walls is a hyperbolic cotangent. Behind the grid comes
// a beach, where the condition of the surface goes over into a rigid lid, and behind that a sheet of sources across the water, of the strength
// that no net flow of the disturbance goes through a section ahead of the ship. Without it the jump of the potential that a ship leaves in a canal
// drives a flow round the open ends of the grid: a wrong level ahead and waves from there, 15 % less sinkage. Without tank_width the walls stand at
// fs_width, to be put far away. No steady flow exists near the depth Froude number 1 (in a canal from its limiting speed on, which is lower):
// waves then run ahead of the ship, and what the iteration gives close to it is no longer what a tank shows (a warning from 0.95 of
// that speed on).
//
// A steep bow wave that would break has no steady solution: the iteration then stops at the limit of its steps and says so. If it
// diverges it starts again: with the source panels closer to the surface if it does so in the first steps, else with half of relax, twice at most.

#ifndef CORAL_PANEL_NONLINEAR_H_
#define CORAL_PANEL_NONLINEAR_H_

#include"coral/panel/coral_panel_resistance.h"

namespace coral
{
    class nonlinear_waves
    {
    public:
        // m: the hull with its freeboard at rest; W, xg, zg: weight [N] and centre of gravity for running_trim
        nonlinear_waves(const panel_mesh &m, const resistance_options &o, double L, double W, double xg, double zg);
        // the resistance at U into the nl_ fields of r
        void solve(double U, resistance_result &r);

        // of the last solve: the surface (half, y >= 0) and the wave along the hull (x, z)
        std::vector<Vec3> surface;
        std::vector<std::pair<double, double>> profile;

    private:
        struct edge {Vec3 a, b;};
        // the iteration with the share relax of each change of the surface, the source panels raise dx above it
        void iterate(double U, double relax, double raise, resistance_result &r);
        // the lowest point of the hull (raised, turned) over (x, y), 1e300 beside it
        double bottom(double s, double th, double x, double y) const;
        // height of the transom's edge at y (raised, turned)
        double edge_height(double s, double th, double y) const;
        // the wetted half hull (y > 0) raised by s and turned by th (bow down) below z = f(x); the cut edges
        void cut(double s, double th, const std::function<double(double)> &f, std::vector<panel> &h, std::vector<edge> &e) const;

        const resistance_options &o_;
        std::vector<panel> half_;                // the hull with its freeboard, y > 0, without a transom
        std::vector<panel> back_;                // the transom's panels, y > 0
        std::vector<std::pair<double, double>> edge_;    // its lower edge at rest: y, z
        double xt_ = 0.0;                        // its x
        bool dry_ = false;                       // the water leaves this edge
        double L_, W_, xg_, zg_, ext_ = 0.0, top_ = -1.0e300;
    };
}

#endif
