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
// REEF3D::CORAL: static equilibrium of the model at time t: the loads balance with the constraint
// forces, velocities and accelerations zero:
//   f(q, 0, 0, t) - G(q)^T lambda = 0,   g(q) = 0
// Newton on the configuration (increments dx global, dtheta body frame per body: x += dx,
// R = R exp(dtheta)) with the coloured finite-difference Jacobian (coral_fdjac.h). Full Newton steps
// first; if they diverge, Newton again from the start configuration with steps damped by the natural
// monotonicity test (Deuflhard): a step is accepted when the simplified Newton increment shrinks.
// If both fail, pseudo-transient continuation (implicit steps with the masses as damping, growing as the residual falls) down
// to where Newton converges: ropes and nets whose start shape carries nothing (load::changing_stiffness), contacts just
// touching and slings at their unstretched length, degrees of freedom that nothing holds.
// Converged when the increments are below the tolerance. Strongly nonlinear problems (large rotations)
// are solved in load steps by the caller (change the load, solve again). The loads are in their static mode
// (load::static_mode): dynamic mooring lines are in the equilibrium of their nodes at every trial configuration.
// A turning rotor (static_settings::keep_rates, coral_case::static_settings_for): its drivetrain holds the rotor
// (a stiff brake between the generator side and the nacelle, no generator torque), so that the rotor's azimuth is
// not free; without its aerodynamic loads (the structure settled under gravity and buoyancy, OpenFAST's start) or with
// them at the initial speed (keep_rates_during: the mean thrust); the rotor's speed is given back afterwards.

#ifndef CORAL_STATIC_H_
#define CORAL_STATIC_H_

#include"coral/core/coral_types.h"
#include<vector>

namespace coral
{
    class model;

    struct static_settings
    {
        int max_iter = 60;
        double tol = 1.0e-9;        // increments of positions and rotations <= tol (1 + max |x|)
        double fd_eps = 1.0e-7;
        int dense_max = 400;        // dense LU up to this many unknowns, sparse LU above
        int max_relax = 2000;       // steps of the pseudo-transient continuation
        double tol_relax = 1.0e-3;  // it ends when every residual force over its mass is below this [m/s^2]
        // bodies whose rates (velocity, angular velocity) are given back after the solve: a turning rotor's hub,
        // generator, pitch bodies and blade nodes keep their initial speed; with keep_rates_during they keep them
        // throughout, so that the loads see the rotor turning (its mean aerodynamic loads)
        std::vector<int> keep_rates;
        bool keep_rates_during = false;
        // the bodies stay where they are, only the other degrees of freedom (the cloth of sails) find their equilibrium, moving
        // along with the bodies (load::carry_along)
        bool hold_bodies = false;
    };

    struct static_result
    {
        bool converged = false;
        int iterations = 0;
        double residual = 0.0;      // max |r| of the force rows at the end
    };

    static_result static_solve(model&, double t, const static_settings& = static_settings());
}

#endif
