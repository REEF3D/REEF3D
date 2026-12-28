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

#include"coral/aqua/coral_biofouling.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

biofouling biofouling::table(std::vector<row> rows)
{
    if(rows.size() < 2) throw std::runtime_error("biofouling: at least two rows (day, increase of the solidity, mass per area)");
    for(size_t k=1; k<rows.size(); ++k)
        if(!(rows[k].day > rows[k-1].day) || rows[k].dSn < rows[k-1].dSn || rows[k].mass < rows[k-1].mass)
            throw std::runtime_error("biofouling: the days increase, the growth does not fall (washing is given apart)");
    biofouling b;
    b.rows_ = std::move(rows);
    return b;
}

biofouling biofouling::logistic(double dSn, double mass, double d50, double tau)
{
    if(dSn < 0.0 || mass < 0.0 || !(tau > 0.0)) throw std::runtime_error("biofouling: dSn and mass >= 0, tau > 0");
    biofouling b;
    b.dSn_ = dSn;
    b.mass_ = mass;
    b.d50_ = d50;
    b.tau_ = tau;
    return b;
}

void biofouling::add_washing(double day, double keep)
{
    if(keep < 0.0 || keep > 1.0) throw std::runtime_error("biofouling: washing leaves a share between 0 and 1");
    wash_.push_back({day, keep});
    std::sort(wash_.begin(), wash_.end());
}

std::pair<double,double> biofouling::curve(double age) const
{
    if(rows_.empty())
    {
        auto L = [&](double d) {return 1.0/(1.0 + std::exp(-(d - d50_)/tau_));};
        const double G = age <= 0.0 ? 0.0 : (L(age) - L(0.0))/(1.0 - L(0.0));
        return {G*dSn_, G*mass_};
    }
    if(age <= rows_.front().day) return {rows_.front().dSn, rows_.front().mass};
    if(age >= rows_.back().day) return {rows_.back().dSn, rows_.back().mass};
    size_t k = 1;
    while(rows_[k].day < age) ++k;
    const row &a = rows_[k-1], &b = rows_[k];
    const double s = (age - a.day)/(b.day - a.day);
    return {a.dSn + s*(b.dSn - a.dSn), a.mass + s*(b.mass - a.mass)};
}

std::pair<double,double> biofouling::growth(double day) const
{
    // the age on the curve: washing takes it back to where the curve has the share that is left
    double age = 0.0, last = 0.0;
    const double end = rows_.empty() ? d50_ + 40.0*tau_ : rows_.back().day;
    for(const auto &w : wash_)
    {
        if(w.first > day) break;
        age = std::min(age + w.first - last, end);
        last = w.first;
        const double target = w.second*curve(age).first;
        double a = rows_.empty() ? 0.0 : std::min(0.0, rows_.front().day), b = age;
        for(int it=0; it<60; ++it)
        {
            const double c = 0.5*(a + b);
            (curve(c).first < target ? a : b) = c;
        }
        age = w.second >= 1.0 ? age : 0.5*(a + b);
    }
    return curve(age + day - last);
}

biofouling::state biofouling::at(double t, double z, double Sn0) const
{
    const auto g = growth(day(t));
    const double f = z0_ > 0.0 ? std::exp(std::min(z, 0.0)/z0_) : 1.0;
    state s;
    s.Sn = std::min(Sn0 + f*g.first, 0.95);
    s.mass = f*g.second;
    return s;
}

}
