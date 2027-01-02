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

#include"coral/core/coral_force.h"
#include"coral/core/coral_model.h"
#include<algorithm>
#include<cmath>

namespace coral
{

point_force::point_force(const model &m, int b, const Vec3 &p, const Vec3 &F_, const Vec3 &M_, double ramp, const std::string &name)
    : F(F_), M(M_), name_(name), b_(b), s_(b >= 0 ? m.body(b).to_body(p) : p), ramp_(ramp)
{
}

void point_force::eval(const model &m, double t, VecX &f) const
{
    if(b_ < 0 || t >= until)
        return;
    const double r = ramp_ > 0.0 ? std::min(1.0, std::max(0.0, t/ramp_)) : 1.0;
    Vec3 Ft = Vec3::Zero(), Mt = Vec3::Zero();
    table_at(t, Ft, Mt);
    Ft = r*(F + Ft);
    Mt = r*(M + Mt);
    if(body_frame)
    {
        Ft = m.body(b_).R*Ft;
        Mt = m.body(b_).R*Mt;
    }
    m.add_force(f, b_, m.body(b_).point(s_), Ft);
    m.add_moment(f, b_, Mt);
}

void point_force::set_table(const std::vector<double> &t, const std::vector<Vec3> &F_t, const std::vector<Vec3> &M_t, double scale)
{
    tt_ = t;
    Ft_.resize(t.size());
    Mt_.resize(t.size());
    for(size_t i=0; i<t.size(); ++i)
    {
        Ft_[i] = scale*F_t[i];
        Mt_[i] = i < M_t.size() ? Vec3(scale*M_t[i]) : Vec3::Zero();
    }
}

void point_force::table_at(double t, Vec3 &Ft, Vec3 &Mt) const
{
    Ft.setZero();
    Mt.setZero();
    if(tt_.size() < 2)
        return;
    if(periodic)
    {
        const double P = tt_.back() - tt_.front();
        t = t - P*std::floor((t - tt_.front())/P);
    }
    if(t < tt_.front() || t > tt_.back())
        return;
    const size_t j = std::min((size_t)(std::upper_bound(tt_.begin(), tt_.end(), t) - tt_.begin()), tt_.size() - 1);
    const size_t i = j - 1;
    const double dt = tt_[j] - tt_[i], w = dt > 0.0 ? (t - tt_[i])/dt : 0.0;
    Ft = (1.0 - w)*Ft_[i] + w*Ft_[j];
    Mt = (1.0 - w)*Mt_[i] + w*Mt_[j];
}

}
