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

#include"coral/structure/coral_mass_transfer.h"
#include"coral/core/coral_model.h"
#include<algorithm>
#include<stdexcept>

namespace coral
{

mass_transfer::mass_transfer(const model &m, int a, const Vec3 &pa, int b, const Vec3 &pb, const std::vector<double> &t,
                             const std::vector<double> &mass, const std::string &name)
    : name_(name), a_(a), b_(b), t_(t), m_(mass)
{
    if(a_ < 0 && b_ < 0)
        throw std::runtime_error("coral::mass_transfer " + name_ + ": at least one end on a body");
    if(t_.empty() || t_.size() != m_.size())
        throw std::runtime_error("coral::mass_transfer " + name_ + ": a table of time and mass");
    for(size_t i=0; i<t_.size(); ++i)
        if((i > 0 && !(t_[i] > t_[i-1])) || (a_ >= 0 && m_[i] > m.body(a_).mass))
            throw std::runtime_error("coral::mass_transfer " + name_ + ": the times must increase, and no more than the mass of the body "
                                     "can leave it");
    sa_ = m.body(a_).to_body(pa);
    sb_ = m.body(b_).to_body(pb);
}

double mass_transfer::mass(double t) const
{
    if(t <= t_.front()) return m_.front();
    if(t >= t_.back()) return m_.back();
    const size_t i = std::upper_bound(t_.begin(), t_.end(), t) - t_.begin();
    return m_[i-1] + (m_[i] - m_[i-1])*(t - t_[i-1])/(t_[i] - t_[i-1]);
}

void mass_transfer::eval(const model &m, double t, VecX &f) const
{
    const double q = mass(t);
    if(q == 0.0)
        return;
    if(a_ >= 0)
        m.add_force(f, a_, m.body(a_).point(sa_), -q*(m.gravity - m.body(a_).point_acceleration(sa_)));
    if(b_ >= 0)
        m.add_force(f, b_, m.body(b_).point(sb_), q*(m.gravity - m.body(b_).point_acceleration(sb_)));
}

}
