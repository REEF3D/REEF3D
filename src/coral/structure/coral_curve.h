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
// REEF3D::CORAL: a force-displacement curve given by a table (fender reaction against compression, rope tension against
// strain): linear between the points, through (0,0), the last slope beyond the table, 0 for x <= 0; or the power law
// k x^p. With the work int_0^x f dx (energy absorbed by a fender) in closed form.

#ifndef CORAL_CURVE_H_
#define CORAL_CURVE_H_

#include<algorithm>
#include<cmath>
#include<stdexcept>
#include<vector>

namespace coral
{
    class force_curve
    {
    public:
        force_curve() = default;
        // k x^p
        explicit force_curve(double k, double p=1.0) : k_(k), p_(p)
        {
            if(!(k >= 0.0) || !(p >= 1.0))
                throw std::runtime_error("force curve: k >= 0 and exponent >= 1");
        }
        // table: x increasing from >= 0, f not decreasing from >= 0
        force_curve(const std::vector<double> &x, const std::vector<double> &f)
        {
            if(x.size() != f.size() || x.empty())
                throw std::runtime_error("force curve: a table of two columns");
            if(x[0] > 0.0) {x_.push_back(0.0); f_.push_back(0.0);}
            for(size_t i=0; i<x.size(); ++i)
            {
                if(x[i] < 0.0 || f[i] < 0.0 || (x[i] == 0.0 && f[i] != 0.0))
                    throw std::runtime_error("force curve: the table starts at (0, 0) or beyond, no negative values");
                if(!x_.empty() && (!(x[i] > x_.back()) || f[i] < f_.back()))
                    throw std::runtime_error("force curve: the first column must increase, the second not decrease");
                x_.push_back(x[i]); f_.push_back(f[i]);
            }
            if(x_.size() < 2)
                throw std::runtime_error("force curve: at least one point beyond (0, 0)");
            W_.assign(x_.size(), 0.0);
            for(size_t i=1; i<x_.size(); ++i)
                W_[i] = W_[i-1] + 0.5*(f_[i] + f_[i-1])*(x_[i] - x_[i-1]);
        }

        double operator()(double x) const
        {
            if(x <= 0.0) return 0.0;
            if(x_.empty()) return p_ == 1.0 ? k_*x : k_*std::pow(x, p_);
            const size_t i = interval(x);
            return f_[i-1] + slope(i)*(x - x_[i-1]);
        }
        double work(double x) const
        {
            if(x <= 0.0) return 0.0;
            if(x_.empty()) return k_*std::pow(x, p_ + 1.0)/(p_ + 1.0);
            const size_t i = interval(x);
            const double d = x - x_[i-1];
            return W_[i-1] + f_[i-1]*d + 0.5*slope(i)*d*d;
        }
        // a representative stiffness: of the table its secant at the last point, of the power law k
        double stiffness() const {return x_.empty() ? k_ : f_.back()/x_.back();}

    private:
        size_t interval(double x) const
        {
            const size_t i = std::upper_bound(x_.begin(), x_.end(), x) - x_.begin();
            return std::min(std::max<size_t>(i, 1), x_.size() - 1);
        }
        double slope(size_t i) const {return (f_[i] - f_[i-1])/(x_[i] - x_[i-1]);}

        double k_ = 0.0, p_ = 1.0;
        std::vector<double> x_, f_, W_;
    };
}

#endif
