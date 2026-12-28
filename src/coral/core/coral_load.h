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
// REEF3D::CORAL: interface of all loads on the multibody system (gravity, springs, hydrodynamics,
// mooring, power take-offs, aerodynamics, ...).
//
// eval() adds the generalized forces of the load for the current state of the model (positions,
// velocities and accelerations of the bodies). The time integrator calls it several times per step
// with trial states (Newton iterations), so eval() must not change the load.
// commit() is called once per converged step with the converged state; loads with a history
// (radiation memory, internal states, line dynamics) update it there.
// kinematics_points(): the points where the load asks a sampled wave source (the resolved fluid of REEF3D)
// for the kinematics, so that the coupling can sample the fluid there once per fluid step.
// save_state()/load_state(): the history of the load for a restart (coral_state.h).
// tubes(): the members of the load as closed circular tubes at the current state (the shape of the structure for
// the output, coral_shape.h), nothing for loads without members.
// coupling() tells the Jacobian which bodies the load couples: global (any body may act on any other;
// the default), local (only the bodies listed by coupled_bodies() and the generalized coordinates
// listed by coupled_coordinates()), diagonal (each body only on itself, e.g. gravity). Local and
// diagonal loads let the integrators perturb several bodies at once.
// has_tangent()/tangent(): a load with an analytic tangent adds cK dF/dq + cC dF/dnu + cM dF/dnu'
// itself (q: configuration increments as the integrators take them: x += dx global, R = R exp(dtheta)
// body frame, coordinates += dq; nu: velocities, nu': accelerations); it is then left out of the
// finite-difference Jacobian and of the colouring.

#ifndef CORAL_LOAD_H_
#define CORAL_LOAD_H_

#include"coral/core/coral_types.h"
#include<Eigen/Sparse>
#include<string>
#include<vector>

namespace coral
{
    class model;

    enum class coupling_kind {global, local, diagonal};
    using triplet = Eigen::Triplet<double>;

    // a member as a closed circular tube from a to b (global), diameter Da at a and Db at b; estimated: the diameter is
    // not given in the input (a beam section without D: from its stiffness, see coral_beam.h); body: the body it
    // moves with (-1: the ground, or a beam element between two bodies); ref: a direction across the axis that turns
    // with the body (the points of the tube then move with it), zero: chosen from the axis alone
    struct tube_shape
    {
        Vec3 a = Vec3::Zero(), b = Vec3::Zero();
        double Da = 0.0, Db = 0.0;
        bool estimated = false;
        int body = -1;
        Vec3 ref = Vec3::Zero();
    };

    class load
    {
    public:
        virtual ~load() = default;

        virtual std::string name() const = 0;

        // called once before the first step (state of the model at t0)
        virtual void initialize(const model&, double /*t0*/) {}

        // add the generalized forces (size model::ndof()) of the current state at time t
        virtual void eval(const model&, double t, VecX &f) const = 0;

        // converged step from t-dt to t
        virtual void commit(const model&, double /*t*/, double /*dt*/) {}

        // static mode (model::static_begin, static_end; the static equilibrium and the stiffness of the linear
        // analysis): while it is on, eval() gives the load of the configuration at rest. A load with a state of its
        // own that follows the bodies (dynamic mooring lines) puts that state into its own equilibrium for every
        // configuration it is evaluated at, instead of keeping it (a frozen line is a stiff spring)
        virtual void static_mode(const model&, double /*t*/, bool /*on*/) {}
        // after a static solution: what the load holds fixed during it (the wakes between nets) at the new configuration;
        // true if that has changed, then the solution is repeated
        virtual bool static_refresh(const model&, double) {return false;}
        // nodes that belong to a moving body (the cloth of a sail) get its velocity where they are
        virtual void carry_along(model&) const {}
        virtual int static_repeats() const {return 8;}       // at most so often

        // bodies whose state changes the forces of the load on each other
        virtual coupling_kind coupling() const {return coupling_kind::global;}
        virtual void coupled_bodies(std::vector<int>&) const {}
        virtual void coupled_coordinates(std::vector<int>&) const {}

        // analytic tangent (rows and columns: generalized degrees of freedom of the model)
        virtual bool has_tangent() const {return false;}
        virtual void tangent(const model&, double /*t*/, double /*cK*/, double /*cC*/, double /*cM*/,
                             std::vector<triplet>&) const {}

        // the stiffness changes much from step to step (ropes and twines that go slack and taut): the time integrator then
        // starts every step with a new Jacobian instead of the one of the last step
        virtual bool changing_stiffness() const {return false;}
        // 0: one after the other; > 0: eval() and tangent() of different loads may run at the same time (they change nothing but
        // what belongs to the load itself): 1 short ones, several per thread (beams), 2 long ones (nets)
        virtual int threading() const {return 0;}
        // with a load of changing stiffness: Newton's method starts with the line search on the increment (fabric, whose
        // wrinkling is not convex in a time step, says false: the search is its last attempt)
        virtual bool search_first() const {return true;}

        // thin shells: the solvers try a damped Newton after a full one that failed. newton_mode(true) before the Newton
        // iterations of a step or of the static equilibrium, false after them: tangent() may then depend on the state of
        // its last call (a better search direction; the forces and so the solution do not change), else it is exact
        virtual bool damped_newton() const {return false;}
        virtual void newton_mode(bool /*on*/) const {}

        // points at which the load takes the wave kinematics from source (a wave_kinematics, see
        // hydro/coral_waves.h), at their current positions, in the order of the indices of its requests;
        // nothing if the load does not use that source
        virtual void kinematics_points(const model&, const void* /*source*/, std::vector<Vec3>&) const {}

        // potential energy of conservative loads (energy checks), 0 otherwise
        virtual double potential(const model&) const {return 0.0;}

        // output channels: names once, values per output
        virtual void channel_names(std::vector<std::string>&) const {}
        virtual void channel_values(const model&, double /*t*/, std::vector<double>&) const {}
        // the state the load carries from step to step (restart of REEF3D from a checkpoint; loads
        // without a history have none): appended to the vector, taken back from position k
        virtual void save_state(std::vector<double>&) const {}
        virtual bool load_state(const std::vector<double>&, size_t &k) {(void)k; return true;}

        // the members of the load as tubes at the current state, appended
        virtual void tubes(const model&, std::vector<tube_shape>&) const {}
    };
}

#endif
