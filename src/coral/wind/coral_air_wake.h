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
// REEF3D::CORAL: the air wake of a ship (or any body), computed beforehand and carried along by it.
//
// A resolved flow of the wind around the ship (REEF3D::CFD, single-phase, LES: the hangar's wake over a flight deck) gives the
// difference du(x, t) between the flow with the ship and the undisturbed wind, on a uniform grid in the ship's directions,
// divided by the wind speed U_f of that flow. In CORAL the wind at a point p is then
//   u(p, t) = u_wind(p, t) + U R du(R^T (p - x), tau),   tau = (t + start) U/U_f, periodic
// with x, R the body's place and rotation: the wake goes with the ship, the undisturbed wind does not. Trilinear in space,
// linear in time; it fades to zero over the outer 'taper' metres of the grid, and is zero beyond it.
// Limits: one direction of the wind relative to the ship per file; the ship's motion is not in the flow (unless it was computed
// with it); what is in the wake (a rotor) does not act back on it.
//
// File: a text line 'CORAL_AIR_WAKE 1', a line 'nx ny nz nt', a line 'x0 y0 z0 dx dy dz dt U_f' (first node from the point
// 'at' of the keyword; seconds and m/s of the flow computed), then 3 nx ny nz nt little-endian float32: du, dv, dw forward, to port
// and up over U_f, x running fastest, then y, z and time. The last time level is followed by the first.

#ifndef CORAL_AIR_WAKE_H_
#define CORAL_AIR_WAKE_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_types.h"
#include<string>
#include<vector>

namespace coral
{
    class air_wake : public load
    {
    public:
        int nx = 0, ny = 0, nz = 0, nt = 0;
        double x0 = 0.0, y0 = 0.0, z0 = 0.0, dx = 1.0, dy = 1.0, dz = 1.0, dt = 1.0, U_f = 1.0;
        std::vector<float> data;                // [it][iz][iy][ix][3], over U_f

        air_wake(const std::string &name="wake") : name_(name) {}
        bool read(const std::string &file, std::string &msg);
        bool write(const std::string &file, std::string &msg) const;
        // the body that carries it; at: the grid's zero point, along, up: its x and z directions, global at the set-up; U: the wind speed
        void place(const model&, int body, const Vec3 &at, const Vec3 &along, const Vec3 &up, double U, double start, double taper);

        // the wake's part of the wind at p, global
        Vec3 velocity(const model&, const Vec3 &p, double t) const;
        // over U_f, in the grid's directions
        Vec3 local(const Vec3 &q, double tau) const;
        double period() const {return nt*dt;}
        double speed() const {return U_;}

        // (in the list of the loads by its name; it exerts none itself)
        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void eval(const model&, double, VecX&) const override {}

    private:
        std::string name_;
        int body_ = -1;
        Vec3 at_ = Vec3::Zero();                // in the body frame
        Mat3 Q_ = Mat3::Identity();             // the grid's directions in the body frame
        double U_ = 0.0, start_ = 0.0, taper_ = 0.0;
    };
}

#endif
