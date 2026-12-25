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
// REEF3D::CORAL: values that may be set while a model runs, each with a name: the inputs of an exported FMU
// (app/coral_fmu.cpp) and the unknowns that are estimated from measurements (io/coral_live.h). They are declared with the
// keyword input (io/coral_input_farm.h); what they change belongs to the load that set() hands the value to.

#ifndef CORAL_INPUTS_H_
#define CORAL_INPUTS_H_

#include"coral/core/coral_load.h"
#include"coral/core/coral_model.h"
#include<functional>
#include<memory>
#include<string>
#include<utility>
#include<vector>

namespace coral
{
    struct live_input
    {
        std::string name, unit, what;
        double value = 0.0;
        std::function<void(double)> apply;
        void set(double v) {value = v; apply(v);}
    };

    // a force along a fixed direction at a point of a body
    class live_force : public load
    {
    public:
        live_force(const model &m, int body, const Vec3 &p, const Vec3 &dir, const std::string &name)
            : name_(name), b_(body), s_(m.body(body).to_body(p)), d_(dir) {}
        std::string name() const override {return name_;}
        coupling_kind coupling() const override {return coupling_kind::diagonal;}
        void set(double F) {F_ = F;}
        void eval(const model &m, double, VecX &f) const override {m.add_force(f, b_, m.body(b_).point(s_), F_*d_);}

    private:
        std::string name_;
        int b_;
        Vec3 s_, d_;
        double F_ = 0.0;
    };
}

#endif
