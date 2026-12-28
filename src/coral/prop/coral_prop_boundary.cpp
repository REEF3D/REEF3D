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
// REEF3D::CORAL: the boundary layer along a section of a blade (equations in the header).
#include"coral/prop/coral_prop_boundary.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

namespace
{
    // Head's H1 and H: the fits of Cebeci and Bradshaw
    double entrainment_shape(double H) {return H <= 1.6 ? 3.3 + 0.8234*std::pow(H - 1.1, -1.287) : 3.3 + 1.5501*std::pow(H - 0.6778, -3.064);}
    double shape(double H1) {return H1 >= 5.3 ? 1.1 + std::pow((H1 - 3.3)/0.8234, -1.0/1.287) : 0.6778 + std::pow((H1 - 3.3)/1.5501, -1.0/3.064);}
    double friction(double H, double Rt) {return 0.246*std::pow(10.0, -0.678*H)*std::pow(Rt, -0.268);}

    // the velocity along the wall: linear between the points, its slope linear between their middles
    class outside
    {
    public:
        outside(const std::vector<double> &s, const std::vector<double> &U) : s_(s), U_(U) {}
        void at(double x, double &u, double &du)
        {
            const size_t n = s_.size();
            while(i_ + 1 < n && s_[i_] < x) ++i_;
            while(i_ > 1 && s_[i_ - 1] > x) --i_;
            const double a = slope(i_), m = middle(i_);
            du = a;
            if(x > m && i_ + 1 < n) du += (slope(i_ + 1) - a)*(x - m)/(middle(i_ + 1) - m);
            else if(x < m && i_ > 1) du += (slope(i_ - 1) - a)*(m - x)/(m - middle(i_ - 1));
            u = std::max(1e-9, U_[i_ - 1] + a*(x - s_[i_ - 1]));
        }
    private:
        double slope(size_t i) const {return (U_[i] - U_[i - 1])/(s_[i] - s_[i - 1]);}
        double middle(size_t i) const {return 0.5*(s_[i] + s_[i - 1]);}
        const std::vector<double> &s_, &U_;
        size_t i_ = 1;
    };
}

prop_layer boundary_layer(const std::vector<double> &s, const std::vector<double> &U, double nu, double end, double trip)
{
    if(s.size() < 2 || s.size() != U.size() || !(nu > 0.0) || !(end > 0.0)) throw std::runtime_error("boundary layer: two points or more, viscosity and length > 0");
    for(size_t i = 1; i < s.size(); ++i) if(!(s[i] > s[i - 1])) throw std::runtime_error("boundary layer: the points must follow each other along the wall");
    const int n = 1000;
    const double h = end/n;
    outside flow(s, U);
    prop_layer a;
    double sum = 0.0, H1 = 0.0, u = 0.0, du = 0.0;
    for(int k = 0; k < n; ++k)
    {
        const double x = k*h;
        if(!a.turbulent())
        {
            flow.at(x + 0.5*h, u, du);
            sum += h*std::pow(u, 5);
            flow.at(x + h, u, du);
            a.theta = std::sqrt(0.45*nu*sum/std::pow(u, 6));
            const double q = a.theta*a.theta*du/nu, la = std::max(-0.09, std::min(0.25, q)), Rt = u*a.theta/nu, Rs = u*(x + h)/nu;
            a.H = la >= 0.0 ? 2.61 - 3.75*la + 5.24*la*la : 2.088 + 0.0731/(la + 0.14);
            a.cf = 2.0*(la >= 0.0 ? 0.22 + 1.57*la - 1.8*la*la : 0.22 + 1.402*la + 0.018*la/(la + 0.107))/Rt;
            // a turbulent layer needs a thickness
            if((trip >= 0.0 && x + h >= trip && Rt > 100.0) || Rt > 1.174*(1.0 + 22400.0/Rs)*std::pow(Rs, 0.46) || q < -0.09)
            {
                a.start = x + h;
                a.H = 1.4;
                H1 = entrainment_shape(a.H);
                a.cf = friction(a.H, Rt);
            }
        }
        else
        {
            auto rate = [&](double x, double t, double h1, double &dt, double &dh)
            {
                double u, du;
                flow.at(x, u, du);
                const double H = shape(h1);
                dt = 0.5*friction(H, u*t/nu) - (H + 2.0)*t*du/u;
                dh = (0.0306*std::pow(h1 - 3.0, -0.6169) - h1*(dt + t*du/u))/t;
            };
            double t1, h1, t2, h2;
            rate(x, a.theta, H1, t1, h1);
            const double mid = H1 + 0.5*h*h1;
            bool on = mid > 3.35;
            if(on)
            {
                rate(x + 0.5*h, a.theta + 0.5*h*t1, mid, t2, h2);
                on = H1 + h*h2 > 3.35 && shape(H1 + h*h2) < 2.4 && a.theta + h*t2 > 0.0;
            }
            if(!on)
            {
                a.separated = true;
                flow.at(x, u, du);
                break;
            }
            a.theta += h*t2;
            H1 += h*h2;
            a.H = shape(H1);
            flow.at(x + h, u, du);
            a.cf = friction(a.H, u*a.theta/nu);
        }
    }
    a.U = u;
    a.slope = du;
    a.delta1 = a.H*a.theta;
    a.delta = a.turbulent() ? a.theta*(H1 + a.H) : 7.5*a.theta;
    return a;
}

}
