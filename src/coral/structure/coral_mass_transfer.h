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
// REEF3D::CORAL: mass moved from a point of one body to a point of another in time: cargo pumped from ship to ship, ballast
// water from the sea or a tank (the load transfer of a float-over), a module's weight taken off. Either end may be the ground
// (the sea, a shore tank: the mass comes from or goes to outside of the model).
//
//   m(t) has left a and arrived at b as point masses fixed at p_a and p_b:
//     on a:  F = -m (g - a_pa),    on b:  F = m (g - a_pb)       (a_p the acceleration of the point)
//   so weight, inertia and the shift of the centres of gravity follow. The bodies' own mass is that of the start. Left out: the
//   momentum of the mass on its way, dm/dt (v_b - v_a) (100 t/h at 1 m/s: 28 N), and free surfaces in the tanks (their loss of
//   stability: linear6 on the body, or in its hydrostatics).
//
// The hydrodynamic database of a ship stays that of its draught at the start: the sinkage follows from the hydrostatic
// restoring (exact for wall sides), A, B and the excitation do not change.

#ifndef CORAL_MASS_TRANSFER_H_
#define CORAL_MASS_TRANSFER_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_types.h"

namespace coral
{
    class mass_transfer : public load
    {
    public:
        // the mass that has moved against time, linear between the points, held outside of them
        mass_transfer(const model&, int a, const Vec3 &pa, int b, const Vec3 &pb, const std::vector<double> &t,
                      const std::vector<double> &mass, const std::string &name="transfer");

        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::local;}
        void coupled_bodies(std::vector<int> &b) const override {b.push_back(a_); b.push_back(b_);}
        void eval(const model&, double t, VecX &f) const override;
        void channel_names(std::vector<std::string> &c) const override {c.push_back(name_ + "_mass");}
        void channel_values(const model&, double t, std::vector<double> &v) const override {v.push_back(mass(t));}

        double mass(double t) const;

    private:
        std::string name_;
        int a_, b_;
        Vec3 sa_, sb_;
        std::vector<double> t_, m_;
    };
}

#endif
