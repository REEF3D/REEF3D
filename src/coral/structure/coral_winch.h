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
// REEF3D::CORAL: a wire on a winch between two points (body a: the winch or the crane tip, body b: the hook, the load, the
// other ship; -1 ground): the hoisting wire of a crane, a tugger line, a constant-tension mooring winch.
//
//   T = max(0, (L - L_u)/(L_u/EA + 1/k_a) + c (dL/dt - dL_u/dt)),    L the distance of the points, L_u the unstretched wire out,
//   k_a the stiffness in series at a (crane boom and sheaves; default rigid): the stiffness follows the wire out.
//
//   L_u(t) = L_0 - (hoisted by the schedule) + s(t)
//     schedule: hoisting speeds from t0 until t1 (> 0 shortens the wire, < 0 lowers) with linear ramps inside of the interval,
//       several of them, and a table of the length hoisted against time; exact at every time
//     s: what the winch's controllers pay out:
//       constant tension from t_a until t_b: the winch pays out and hauls in so that T = T_set, as long as that takes no more than
//         the speed v_max; beyond it the wire stretches or slackens at that speed. Solved within the step (no lag)
//       heave compensation from t_a until t_b:  ds/dt = eta (v_a - v_r)_z through a first-order lag tau, set at the end of each step
//         for the next one, at most v_max: the vertical velocity of the tip is paid out, so the load stays where it is (r: ground), or moves with a point of the body r (landing on or
//         lifting off a moving deck). A real compensator: the velocity delayed by `delay`, faded in and out over `ramp` (inside of
//         the interval), a cylinder of the stroke `stroke` (+-stroke/2 of wire, then it stands at its end) that is led back
//         to its middle with the time constant `centre`:  dx/dt = eta g(t) v(t - delay) - x/centre,  |x| <= stroke/2
//   The wire's own weight w and mass m per length (wire_weight, wire_mass; an even wire that hangs, tension T_b at the load):
//     T_b = (L - L_u - w L_u^2/(2 EA))/(L_u/EA + 1/k_a),  T_a = T_b + w L_u  at the tip, and the inertia of a linear
//     element, m L_u/3 at each end and m L_u/6 between them: the natural period of DNV-RP-N103, 2 pi ((M + A + m L/3)/k)^(1/2)
//   The wire is gone for good at break_time (a quick release) or when T reaches break_tension at the end of a step.

#ifndef CORAL_WINCH_H_
#define CORAL_WINCH_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_types.h"
#include<deque>
#include<limits>
#include<utility>
#include<vector>

namespace coral
{
    struct winch_settings
    {
        static constexpr double never = std::numeric_limits<double>::infinity();
        double EA = 0.0;                    // [N]
        double k_a = 0.0;                   // <= 0: rigid [N/m]
        double c = 0.0;                     // [N s/m]
        double L0 = -1.0;                   // < 0: from T0
        double T0 = 0.0;                    // tension in the configuration of the set-up
        struct run {double v = 0.0, t0 = 0.0, t1 = never, ramp = 0.0;};
        std::vector<run> hoist;
        std::vector<double> t_table, h_table;       // length hoisted against time, linear, held outside
        double T_set = -1.0, ct_from = -never, ct_until = never, v_max = never;    // constant tension (T_set >= 0)
        double ahc = 0.0, ahc_from = -never, ahc_until = never, ahc_tau = 0.0;                   // compensation (eta > 0)
        double ahc_ramp = 0.0, ahc_delay = 0.0, ahc_stroke = never, ahc_centre = never;
        double wire_mass = 0.0, wire_weight = 0.0;                  // per length of the wire out [kg/m], [N/m]
        int ref = -1;                       // the body whose motion the load follows, at the global point p_ref (set-up)
        Vec3 p_ref = Vec3::Zero();
        double T_break = 0.0, t_break = never;
    };

    class winch : public load
    {
    public:
        winch(const model&, int a, const Vec3 &pa, int b, const Vec3 &pb, const winch_settings&, const std::string &name="winch");

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {b.push_back(a_); b.push_back(b_);}
        void initialize(const model&, double t0) override;
        void eval(const model&, double t, VecX &f) const override;
        void commit(const model&, double t, double dt) override;
        // static equilibrium: a constant-tension winch holds its tension at any length
        void static_mode(const model&, double t, bool on) override;
        double potential(const model&) const override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;
        void save_state(std::vector<double>&) const override;
        bool load_state(const std::vector<double>&, size_t &k) override;

        double hoisted(double t) const;                 // by the schedule
        double hoist_speed(double t) const;
        double wire_out(const model&, double t) const;  // L_u
        double tension(const model&, double t) const;
        bool broken() const {return broken_;}
        double compensated() const {return xc_;}        // wire paid out by the compensator
        // a hoisting speed set while the model runs (> 0 shortens the wire), on top of the schedule
        void set_live_speed(double v) {live_ = v;}

    private:
        double stiffness(double Lu) const;
        bool constant_tension(double t) const;
        // the wire out at t for the distance L of the ends, its rate by the controllers, the tension without the damper
        void wire(double L, double t, double &Lu, double &rate, double &T) const;
        void set_rate(const model&, double t, double dt);
        bool compensator() const;           // a compensation with a ramp, a delay, a stroke or a centring
        bool hangs() const {return w_.wire_mass > 0.0 || w_.wire_weight > 0.0;}

        std::string name_;
        int a_, b_;
        Vec3 sa_, sb_, sr_;
        winch_settings w_;
        double s_ = 0.0, rate_ = 0.0, t_ = 0.0, vf_ = 0.0;      // s and its rate at the last step's end t_; filtered velocity
        double xc_ = 0.0, rc_ = 0.0;                            // the compensator's wire and its rate (stroke, centre)
        std::deque<std::pair<double,double>> past_;             // time and filtered velocity (delay)
        double live_ = 0.0;
        bool filter_on_ = false;
        bool static_ = false;
        bool broken_ = false;
    };
}

#endif
