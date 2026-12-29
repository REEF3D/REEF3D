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
// REEF3D::CORAL: constant point force F (global) at a point of a body and a constant moment M (global),
// optionally switched on linearly over a ramp time (static pushover, prescribed loads, tests); and a force and moment
// in time from a table 't Fx Fy Fz [Mx My Mz]' (global, linear in time, zero outside it), added to them: loads
// recorded elsewhere, e.g. another code's wave excitation, replayed on the body.
// body_frame: F and M (constant and table) are given in the axes of the body and turn with it: loads made on board (a
// moving mass that excites the roll of a ship model, a thruster, a load cell fixed to the hull). The body's axes are those
// of its inertia: the global ones turned by rpy of the body line.
// periodic: the table repeats with t_last - t_first.

#ifndef CORAL_FORCE_H_
#define CORAL_FORCE_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_types.h"
#include<string>
#include<vector>

namespace coral
{
    class model;

    class point_force : public load
    {
    public:
        // p: global point on body b at creation
        point_force(const model&, int b, const Vec3 &p, const Vec3 &F, const Vec3 &M, double ramp=0.0, const std::string &name="force");

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {b.push_back(b_);}
        void eval(const model&, double t, VecX &f) const override;

        Vec3 F, M;
        bool body_frame = false;    // F, M and the table in the body's axes
        bool periodic = false;      // the table repeats
        double until = 1.0e300;     // released (zero) from this time on: free decay from the loaded equilibrium

        // the table of F and M in time (columns t Fx Fy Fz and optionally Mx My Mz), times the scale
        void set_table(const std::vector<double> &t, const std::vector<Vec3> &F_t, const std::vector<Vec3> &M_t, double scale=1.0);
        // F and M of the table at t (zero outside it unless periodic)
        void table_at(double t, Vec3 &Ft, Vec3 &Mt) const;

    private:
        std::string name_;
        int b_;
        Vec3 s_;
        double ramp_;
        std::vector<double> tt_;
        std::vector<Vec3> Ft_, Mt_;
    };
}

#endif
