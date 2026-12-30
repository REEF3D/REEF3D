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
Author: Ahmet Soydan
--------------------------------------------------------------------*/
#include"coral/prop/coral_prop_effective.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

prop_effective::prop_effective(const std::function<double(double)> &un, const std::function<double(double)> &ua, double a, double b, int n) : a_(a), h_((b - a)/n)
{
    if(!(b > a) || a < 0.0 || n < 2) throw std::runtime_error("effective wake: radii");
    std::vector<double> u(n + 1), v(n + 1), s(n + 1), e, p(n + 1);
    for(int i = 0; i <= n; ++i) {const double r = a + i*h_; u[i] = un(r); v[i] = ua(r);}
    // psi of a flow: exact for a velocity linear between the points
    auto stream = [&](const std::vector<double> &q, const std::vector<double> *more, std::vector<double> &psi)
    {
        psi[0] = 0.0;
        for(int i = 0; i < n; ++i)
        {
            const double r = a + i*h_, x = q[i] + (more ? (*more)[i] : 0.0), y = q[i+1] + (more ? (*more)[i+1] : 0.0);
            psi[i+1] = psi[i] + h_*(r*(x + y)/2.0 + h_*(x + 2.0*y)/6.0);
        }
    };
    stream(u, nullptr, s);
    for(int i = 0; i < n; ++i) if(!(s[i+1] > s[i])) throw std::runtime_error("effective wake: the nominal flow comes to rest or turns back");
    // f per step of the nominal flow
    std::vector<double> f(n);
    for(int i = 0; i < n; ++i) f[i] = (u[i+1] - u[i])/((a + (i + 0.5)*h_)*h_);
    double top = 1e-30;
    for(double x : u) top = std::max(top, std::fabs(x));
    e = u;
    for(int it = 0; it < 200; ++it)
    {
        stream(e, &v, p);
        for(int i = 0; i < n; ++i) if(!(p[i+1] > p[i])) throw std::runtime_error("effective wake: the flow with the propeller comes to rest or turns back");
        // u_e(r) = u_n(b) - int_r^b r f(psi(r)) dr; f is constant between the points of s: the integral over dr by the parts of [r_i, r_i+1] in each of them
        std::vector<double> q(n + 1);
        q[n] = u[n];
        change_ = 0.0;
        int k = n - 1;                                          // s[k] <= psi
        for(int i = n - 1; i >= 0; --i)
        {
            const double r0 = a + i*h_, dp = p[i+1] - p[i];
            double sum = 0.0, hi = p[i+1];
            while(hi > p[i])
            {
                while(k > 0 && s[k] >= hi) --k;
                const double lo = std::max(p[i], k > 0 ? s[k] : p[i]);
                const double r = r0 + ((lo + hi)/2.0 - p[i])/dp*h_;
                const double up = std::max(lo, std::min(hi, s[n]));     // beyond s[n]: water that has no shear
                sum += r*f[k]*(up - lo)/dp*h_;
                hi = lo;
            }
            q[i] = q[i+1] - sum;
        }
        for(int i = 0; i <= n; ++i) {change_ = std::max(change_, std::fabs(q[i] - e[i])/top); e[i] = 0.5*(e[i] + q[i]);}
        if(change_ < 1e-10) break;
    }
    d_.resize(n + 1);
    for(int i = 0; i <= n; ++i) d_[i] = e[i] - u[i];
}

double prop_effective::added(double r) const
{
    const int n = (int)d_.size() - 1;
    const double x = std::clamp((r - a_)/h_, 0.0, (double)n);
    const int i = std::min(n - 1, (int)x);
    return d_[i] + (x - i)*(d_[i+1] - d_[i]);
}

}
