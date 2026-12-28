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
// REEF3D::CORAL: ballast water taken in or given off by a body between two times (a submersible cage, a semi-submersible
// farm): the mass grows linearly from 0 to m at a point of the body, with its weight and its inertia there.

#ifndef CORAL_BALLAST_H_
#define CORAL_BALLAST_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_model.h"
#include<string>
#include<vector>

namespace coral
{
    class ballast_tank : public load
    {
    public:
        ballast_tank(const model &m, int body, const Vec3 &p, double mass, double t0, double t1, const std::string &name)
            : name_(name), b_(body), s_(m.body(body).to_body(p)), m_(mass), t0_(t0), t1_(t1) {}
        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::diagonal;}
        double mass(double t) const {return t >= t1_ ? m_ : t <= t0_ ? 0.0 : m_*(t - t0_)/(t1_ - t0_);}
        void eval(const model &m, double t, VecX &f) const override
        {
            const rigid_body &b = m.body(b_);
            m.add_force(f, b_, b.point(s_), mass(t)*(m.gravity - b.point_acceleration(s_)));
        }
        void channel_names(std::vector<std::string> &c) const override {c.push_back(name_ + "_mass");}
        void channel_values(const model&, double t, std::vector<double> &v) const override {v.push_back(mass(t));}

    private:
        std::string name_;
        int b_;
        Vec3 s_;
        double m_, t0_, t1_;
    };
}

#endif
