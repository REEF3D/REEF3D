/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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
// REEF3D::CORAL: the calm-water loads of a hull that travels: resistance, cross-flow drag and the Munk moment, for a
// ship or a sailing boat without a resolved fluid (or the viscous part beside one).
//
// In the horizontal axes of the body (x forward, y to port, heading psi; heel and trim do not turn them), with the
// velocity relative to the water at a section x: u, v(x) = v + r x (r the yaw rate):
//   resistance  X = -R(|u|) sign(u) from a table U R (linear in between, R ~ U^2 beyond its ends), at the point P
//   cross-flow  dY/dx = -1/2 rho Cd T |v(x)| v(x) over the hull from x0 to x1 (draught T), at the depth of T/2 below P
//   side force  Y = -1/2 rho pi T^2 |u| v at the section xs: the hull as a wing of very small aspect ratio (Jones 1946: the
//               lift slope pi/2 AR of a slender wing, with the hull mirrored at the water surface), T its draught without
//               the keel; it acts near the bow and holds its own yaw moment, so that Munk's is left out with it. For
//               hulls whose sails need more side force than keel and rudder give (square riggers, wind-assisted ships)
//   Munk        N = -dm u v,  dm = A22 - A11: the destabilising yaw moment of a slender body at an angle of leeway;
//               leave it out where a resolved fluid or a database at speed has it
//   in waves    u and v(x) are relative to the orbital motion of the undisturbed waves at half the draught, u its mean over the
//               hull: long waves carry the hull with them, and against still water she would pay for that motion in the steep
//               resistance curve, the cross-flow drag and Munk's moment. Short waves average out over her length
//   wind drag   of the hull, the superstructure, masts and rigging: 1/2 rho_a |W| (CdAx W_x, CdAy W_y) at a point fixed to
//               the body, W the horizontal wind relative to it, CdAx and CdAy the drag areas ahead and abeam

#ifndef CORAL_HULL_CALM_H_
#define CORAL_HULL_CALM_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_types.h"
#include<functional>
#include<string>
#include<vector>

namespace coral
{
    struct hull_calm_settings
    {
        Vec3 point = Vec3::Zero();               // of the resistance, global at the set-up
        std::vector<double> U, R;                // [m/s], [N], U increasing from 0 or above
        double Cd = 0.0, draught = 0.0, x0 = 0.0, x1 = 0.0;      // cross-flow; x0, x1 from the point, along the body
        double dm = 0.0;                         // A22 - A11 [kg]
        double side_T = 0.0, side_x = 0.0;       // draught and section (from the point) of the slender-wing side force
        double CdAx = 0.0, CdAy = 0.0;           // wind drag areas [m^2]
        Vec3 wind_point = Vec3::Zero();          // where the wind drag acts, global at the set-up
        std::function<Vec3(const Vec3&, double)> wind;           // the wind at a point and time
        double rho_air = 1.225;
        double rho = 1025.0;
        Vec3 current = Vec3::Zero();
        std::function<Vec3(const Vec3&, double)> water;          // orbital velocity of the waves at a point and time
        std::vector<double> ct;                  // the current in time (mean over the draught), linear, constant beyond the ends
        std::vector<Vec3> cu;
    };

    class hull_calm : public load
    {
    public:
        hull_calm(const model&, int body, const hull_calm_settings&, const std::string &name="hull");

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {b.push_back(b_);}
        void eval(const model&, double t, VecX &f) const override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;

        double resistance(double u) const;       // R(|u|) sign(u)
        // the state and the loads of the water in the horizontal axes, N about the point; Ys: the slender-wing part of Y
        struct result {double u, v, r, X, Y, N, Ys;};
        result loads(const model&, double t=0.0) const;
        // X, Y, N about the point at the steady velocity u, v through still water (a current past a ship that is held)
        Vec3 steady(double u, double v) const;
        Vec3 point() const {return s_;}          // in the body
        Vec3 current(double t) const;
        Vec3 wind_force(const model&, double t) const;       // global, horizontal

    private:
        std::string name_;
        int b_;
        Vec3 s_, sw_;
        hull_calm_settings set_;

        // the orbital motion along the hull at one time: 20 sections times all waves, kept over the iterations of a time step,
        // while the hull moves by less than a centimetre
        struct wave_line {bool on = false; double t = 0.0, x = 0.0, y = 0.0, psi = 0.0, um = 0.0, vm = 0.0, vs = 0.0, vw[20] = {};};
        mutable wave_line line_;
    };
}

#endif
