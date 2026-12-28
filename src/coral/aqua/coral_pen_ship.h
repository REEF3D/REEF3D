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
// REEF3D::CORAL: a ship alongside a pen: the floating pipes of a collar against the plane side of a hull (a well boat, a service
// boat, a barge). The pipes are flexible: they flatten against the side and roll along it.
//
// Every beam element of the pipes carries n points; a point of a pipe of radius r at p against the plane through q with the
// normal m towards the pen (both fixed to the ship):
//   compression  d = r - (p - q).m,  force N = k l d (1 - c v_n) >= 0 along m (parabolic below 0.1 r, so without a kink), l the
//   length of pipe of the point, v_n the velocity of the pipe away from the side
//   friction     -mu N v_t/sqrt(v_t^2 + v_e^2) with the sliding velocity v_t
// Only within the rectangle of the side (length along the ship, height about q), if it is given. The ship takes the opposite
// force at the same point. Analytic tangent.

#ifndef CORAL_PEN_SHIP_H_
#define CORAL_PEN_SHIP_H_

#include"coral/core/coral_load.h"
#include<string>
#include<utility>
#include<vector>

namespace coral
{
    struct pen_ship_props
    {
        double k = 5.0e4;            // per length of pipe [N/m^2]
        double c = 0.5;              // [s/m]
        double mu = 0.3;
        double v_eps = 0.02;         // [m/s]
        double length = 0.0, height = 0.0;       // of the side (0: unlimited)
        int n = 2;                   // points per element
    };

    class pen_ship : public load
    {
    public:
        struct element {int a = -1, b = -1; double D = 0.5;};               // bodies of the ends (their positions: the axis)
        // side: a point of it and its normal towards the pen, global, at the creation
        pen_ship(const model&, const std::vector<element>&, int ship, const Vec3 &side, const Vec3 &normal, const pen_ship_props&,
                 const std::string &name);

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int>&) const override;
        bool has_tangent() const override {return true;}
        bool changing_stiffness() const override {return true;}
        void eval(const model&, double t, VecX &f) const override;
        void tangent(const model&, double t, double cK, double cC, double cM, std::vector<triplet>&) const override;
        void channel_names(std::vector<std::string>&) const override;
        void channel_values(const model&, double t, std::vector<double>&) const override;

        // the force of the pen on the ship, the length of pipe that touches it, the deepest compression
        Vec3 total(const model&, double *length=nullptr, double *deepest=nullptr) const;

    private:
        struct point {const element *e; double s; Vec3 p, F; Mat3 K, C; double l, d;};
        template<class Sink> void touching(const model&, bool derivatives, Sink) const;

        std::string name_;
        std::vector<element> e_;
        std::vector<double> l_;      // lengths of the elements at the start
        int ship_;
        Vec3 q_, m_, u_, w_;         // in the frame of the ship: a point of the side, its normal, along and up
        pen_ship_props p_;
    };
}

#endif
