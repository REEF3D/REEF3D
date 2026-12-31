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
#include "coral/structure/coral_modal.h"
#include "coral/core/coral_model.h"
#include <stdexcept>

namespace coral {

modal_structure::modal_structure(model &m, const VecX &mass, const VecX &omega, const VecX &zeta, const std::string &name)
    : name_(name), n_((int)mass.size()), m_(mass)
{
    if(n_ < 1 || omega.size() != n_ || zeta.size() != n_)
        throw std::runtime_error("coral::modal_structure: mass, frequency and damping ratio of each mode");
    for(int k = 0; k < n_; ++k)
        if(!(m_(k) > 0.0) || !(omega(k) >= 0.0) || zeta(k) < 0.0)
            throw std::runtime_error("coral::modal_structure: modal mass > 0, frequency >= 0, damping ratio >= 0");
    k_ = m_.cwiseProduct(omega.cwiseProduct(omega));
    c_ = 2.0 * zeta.cwiseProduct(m_.cwiseProduct(omega));
    c0_ = m.add_coordinates(n_, name);
}

void modal_structure::eval(const model &m, double, VecX &f) const
{
    for(int k = 0; k < n_; ++k)
        f(m.coord_dof(c0_ + k)) -= m_(k) * m.ca(c0_ + k) + c_(k) * m.cv(c0_ + k) + k_(k) * m.cq(c0_ + k);
}

void modal_structure::tangent(const model &m, double, double cK, double cC, double cM, std::vector<triplet> &T) const
{
    for(int k = 0; k < n_; ++k)
    {
        const int r = m.coord_dof(c0_ + k);
        T.emplace_back(r, r, -(cK * k_(k) + cC * c_(k) + cM * m_(k)));
    }
}

double modal_structure::potential(const model &m) const
{
    double e = 0.0;
    for(int k = 0; k < n_; ++k)
        e += 0.5 * k_(k) * m.cq(c0_ + k) * m.cq(c0_ + k);
    return e;
}

void modal_structure::sensor(const std::string &sensor_name, const VecX &factor)
{
    if(factor.size() != n_)
        throw std::runtime_error("coral::modal_structure: a sensor needs one factor per mode");
    sname_.push_back(sensor_name);
    sfac_.push_back(factor);
}

void modal_structure::channel_names(std::vector<std::string> &c) const
{
    for(int k = 0; k < n_; ++k)
        c.push_back(name_ + "_q" + std::to_string(k + 1));
    for(const std::string &s : sname_)
        c.push_back(name_ + "_" + s);
}

void modal_structure::channel_values(const model &m, double, std::vector<double> &v) const
{
    for(int k = 0; k < n_; ++k)
        v.push_back(m.cq(c0_ + k));
    for(const VecX &s : sfac_)
        v.push_back(s.dot(m.cq.segment(c0_, n_)));
}

}  // namespace coral
