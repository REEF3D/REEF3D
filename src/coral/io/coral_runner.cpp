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
#include"coral/io/coral_runner.h"
#include"coral/core/coral_state.h"
#include"coral/core/coral_static.h"
#include"coral/io/coral_output.h"
#include<cmath>
#include<ostream>
#include<stdexcept>

namespace coral
{

namespace
{
    // a stream without a buffer: what is written to it is gone
    std::ostream &silent()
    {
        static std::ostream s(nullptr);
        return s;
    }
}

case_runner::case_runner(const std::string &file, std::ostream *msg)
{
    c.msg_out = msg ? msg : &silent();
    c.m.msg = c.msg_out;
    c.read(file);
    t_ = c.run.t_start;
    column_names(c.m, names_);
}

void case_runner::start()
{
    if(c.run.static_ini)
    {
        const static_result r = static_solve(c.m, t_, c.static_settings_for());
        if(!r.converged) (*c.msg_out)<<"CORAL: static equilibrium not converged, max |residual| "<<r.residual<<std::endl;
    }
    ti_ = std::make_unique<timeint>(c.run.ti);
    ti_->initialize(c.m, t_);
}

void case_runner::advance(double t1)
{
    if(!ti_) start();
    const double H = t1 - t_;
    if(!(H > 1.0e-12*std::max(1.0, std::fabs(t1)))) return;
    const long n = std::max(1L, std::lround(std::ceil(H/c.run.dt - 1.0e-6)));
    const double h = H/(double)n, t0 = t_;
    for(long i=0; i<n; ++i)
    {
        const double t = t0 + (double)i*h;
        bool ok = ti_->step(c.m, t, h);
        for(int level=1; level<=6 && !ok; ++level)
        {
            const int k = 1<<level;
            ok = true;
            for(int s=0; s<k && ok; ++s) ok = ti_->step(c.m, t + s*h/k, h/k);
        }
        if(!ok) throw std::runtime_error("the time step at t = " + std::to_string(t) + " s failed");
        t_ = t + h;
    }
    t_ = t1;
}

void case_runner::values(std::vector<double> &v) const
{
    v.clear();
    column_values(c.m, t_, v);
}

std::vector<int> case_runner::selected() const
{
    std::vector<int> s;
    for(size_t i=0; i<names_.size(); ++i)
        if(c.run.out_only.empty() ? names_[i].find(':') == std::string::npos : column_selected(names_[i], c.run.out_only)) s.push_back((int)i);
    return s;
}

int case_runner::input(const std::string &name) const
{
    for(size_t i=0; i<c.inputs.size(); ++i) if(c.inputs[i].name == name) return (int)i;
    return -1;
}

void case_runner::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.d(t_);
    for(const live_input &q : c.inputs) o.d(q.value);
    o.b(ti_ != nullptr);
    if(ti_) ti_->save_state(v);
    c.m.save_state(v);
}

bool case_runner::load_state(const std::vector<double> &v)
{
    state_in in{v};
    in.d(t_);
    for(live_input &q : c.inputs) {double x = q.value; in.d(x); q.set(x);}
    bool run = false;
    in.b(run);
    if(!in.ok) return false;
    size_t k = in.k;
    ti_.reset();
    if(run)
    {
        ti_ = std::make_unique<timeint>(c.run.ti);
        if(!ti_->load_state(c.m, v, k)) return false;
    }
    return c.m.load_state(v, k);
}

}
