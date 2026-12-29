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
// REEF3D::CORAL: a flywheel on board: a balanced wheel that a motor turns about an axis fixed to the body, e.g. the
// exciter of roll tests with a ship model (the wheel speeds up and slows down, the hull takes the reaction), or a spinning
// wheel whose gyroscopic moment stabilises the hull. With the wheel's inertia J about its axis e (fixed to the body), its
// speed W relative to the body and the angular velocity w of the body, the wheel adds the angular momentum J W e to that
// of the body, whose mass and inertia include the wheel at rest on board. The body therefore gets the moment
//   M = -d(J W e)/dt = -J W' e - w x (J W e)
// the reaction of the motor and the gyroscopic moment. The wheel is prescribed by
//   its speed W(t):         a sine or a table t rpm (C1 cubic Hermite curve, held at its end values: no step in the torque)
//   the motor torque T(t):  a sine or a table t T [N m] (linear, zero outside); the wheel's angular momentum about its axis
//                           h = J (W + w.e) then grows with h' = T, whatever the body does (the wheel is a body of
//                           revolution), so h = h0 + int T dt, J W = h - J w.e and J W' = T - J w'.e: no state to integrate
// Both give the motion of the two bodies wheel and hull in a revolute joint, without a body, a joint or a stiff drive for the
// wheel. No friction in the bearings, no unbalance (a wheel out of balance is a body with a joint).

#ifndef CORAL_FLYWHEEL_H_
#define CORAL_FLYWHEEL_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_types.h"
#include<string>
#include<vector>

namespace coral
{
    class model;

    struct flywheel_settings
    {
        Vec3 axis = Vec3(1.0, 0.0, 0.0);     // body frame, unit vector
        double J = 0.0;                      // inertia about the axis [kg m^2]
        bool torque = false;                 // the motor torque prescribed instead of the speed
        double amp = 0.0, period = 1.0, phase = 0.0;    // sine of the speed [rad/s] or the torque [N m], phase in degrees
        std::vector<double> t, y;            // table of the speed [rad/s] or the torque [N m] (empty: the sine)
        double W0 = 0.0;                     // speed: added to the sine or table; torque: at t = 0, body at rest [rad/s]
        double ramp = 0.0;                   // speed only: cosine ramp of the sine or table, not of W0 [s]
        bool periodic = false;
    };

    class flywheel : public load
    {
    public:
        flywheel(int b, const flywheel_settings&, const std::string &name="flywheel");

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::diagonal;}
        void eval(const model&, double t, VecX &f) const override;
        void static_mode(const model&, double, bool on) override {static_ = on;}     // no moment in the static equilibrium
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;

        // the wheel's speed relative to the body and its rate [rad/s, rad/s^2]
        void speed(const model&, double t, double &W, double &Wd) const;
        double motor_torque(const model&, double t) const;      // on the wheel about its axis
        Vec3 moment(const model&, double t) const;              // on the body, body frame

        const flywheel_settings settings;

    private:
        void torque_at(double t, double &T, double &H) const;   // torque and its integral from the first point (sine: 0)

        std::string name_;
        int b_;
        bool static_ = false;
        Vec3 e_;
        std::vector<double> H_;     // integral of the torque up to the points of the table
        double H0_ = 0.0;           // ... at t = 0
    };
}

#endif
