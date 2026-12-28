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

#include"coral/prop/coral_prop_inflow.h"
#include<Eigen/LU>
#include<algorithm>
#include<cmath>
#include<fstream>
#include<map>
#include<sstream>

namespace coral
{

bool prop_inflow::read(const std::string &file, std::string &msg)
{
    std::ifstream f(file);
    if(!f) {msg = "cannot read the wake file " + file; return false;}
    std::map<double, std::map<double, Vec3>> q;
    std::string line;
    for(int n = 1; std::getline(f, line); ++n)
    {
        std::istringstream s(line.substr(0, line.find('#')));
        double r, t, x, y, z;
        if(!(s >> r)) continue;
        std::string rest;
        if(!(s >> t >> x >> y >> z) || (s >> rest)) {msg = file + ", line " + std::to_string(n) + ": r/R theta ux ur ut"; return false;}
        t = std::fmod(t, 360.0);
        if(t < 0.0) t += 360.0;
        if(!q[r].emplace(t, Vec3(x, y, z)).second) {msg = file + ", line " + std::to_string(n) + ": this point was given before (angles 0 and 360 are the same)"; return false;}
    }
    if(q.empty()) {msg = file + ": no values"; return false;}
    std::vector<double> r, t;
    std::vector<Vec3> u;
    for(const auto &a : q.begin()->second) t.push_back(a.first*M_PI/180.0);
    for(const auto &a : q)
    {
        r.push_back(a.first);
        if(a.second.size() != t.size()) {msg = file + ": every radius needs the same angles"; return false;}
        size_t i = 0;
        for(const auto &b : a.second)
        {
            if(std::fabs(b.first*M_PI/180.0 - t[i++]) > 1e-9) {msg = file + ": every radius needs the same angles"; return false;}
            u.push_back(b.second);
        }
    }
    if(!set(r, t, u, msg)) {msg = file + ": " + msg; return false;}
    return true;
}

bool prop_inflow::set(const std::vector<double> &r, const std::vector<double> &t, const std::vector<Vec3> &u, std::string &msg)
{
    const int nr = (int)r.size(), n = (int)t.size();
    if(nr < 1 || n < 4 || u.size() != (size_t)nr*n) {msg = "at least 1 radius and 4 angles"; return false;}
    for(int i = 0; i < nr; ++i) if(!(r[i] > (i ? r[i - 1] : 0.0))) {msg = "radii > 0"; return false;}
    for(int i = 0; i < n; ++i)
    {
        const double h = (i + 1 < n ? t[i + 1] : t[0] + 2.0*M_PI) - t[i];
        if(!(h > 0.0) || h > 0.5*M_PI + 1e-9) {msg = "angles at most 90 degrees apart"; return false;}
    }
    for(const Vec3 &q : u) if(!q.allFinite()) {msg = "a value is not a number"; return false;}
    r_ = r;
    t_ = t;
    t_.push_back(t[0] + 2.0*M_PI);
    // periodic splines: second derivatives
    MatX A = MatX::Zero(n, n);
    auto h = [&](int i) {const int k = (i + n)%n; return t_[k + 1] - t_[k];};
    for(int i = 0; i < n; ++i)
    {
        A(i, (i + n - 1)%n) += h(i - 1)/6.0;
        A(i, i) += (h(i - 1) + h(i))/3.0;
        A(i, (i + 1)%n) += h(i)/6.0;
    }
    const Eigen::PartialPivLU<MatX> lu(A);
    u_.clear();
    m_.clear();
    for(int k = 0; k < nr; ++k)
    {
        auto v = [&](int i) {return u[(size_t)k*n + (i + n)%n];};
        MatX b(n, 3);
        for(int i = 0; i < n; ++i) b.row(i) = ((v(i + 1) - v(i))/h(i) - (v(i) - v(i - 1))/h(i - 1)).transpose();
        const MatX x = lu.solve(b);
        for(int i = 0; i <= n; ++i) {u_.push_back(v(i)); m_.push_back(x.row(i%n).transpose());}
    }
    axis_.setZero();
    for(int k = 0; k < 360; ++k)
    {
        const double a = 2.0*M_PI*k/360.0;
        Vec3 q, d;
        ring(0, a, q, d);
        axis_ += Vec3(q(0), q(1)*std::sin(a) + q(2)*std::cos(a), q(1)*std::cos(a) - q(2)*std::sin(a))/360.0;
    }
    return true;
}

void prop_inflow::ring(int k, double t, Vec3 &u, Vec3 &ut) const
{
    const int n = (int)t_.size();
    t = std::fmod(t - t_[0], 2.0*M_PI);
    if(t < 0.0) t += 2.0*M_PI;
    t += t_[0];
    const int i = std::min(n - 2, std::max(0, (int)(std::upper_bound(t_.begin(), t_.end(), t) - t_.begin()) - 1));
    const double h = t_[i + 1] - t_[i], b = (t - t_[i])/h, a = 1.0 - b;
    const size_t q = (size_t)k*n + i;
    u = a*u_[q] + b*u_[q + 1] + h*h/6.0*((a*a*a - a)*m_[q] + (b*b*b - b)*m_[q + 1]);
    ut = (u_[q + 1] - u_[q])/h + h/6.0*((1.0 - 3.0*a*a)*m_[q] + (3.0*b*b - 1.0)*m_[q + 1]);
}

void prop_inflow::plane(double r, double t, Vec3 &u, Vec3 &ur, Vec3 &ut) const
{
    // the nodes: the shaft (0), then the radii
    const int n = (int)r_.size();
    const double s = std::sin(t), c = std::cos(t);
    auto node = [&](int k, Vec3 &v, Vec3 &w)
    {
        if(k) {ring(k - 1, t, v, w); return;}
        v = Vec3(axis_(0), axis_(1)*s + axis_(2)*c, axis_(1)*c - axis_(2)*s);
        w = Vec3(0.0, v(2), -v(1));
    };
    auto rad = [&](int k) {return k ? r_[k - 1] : 0.0;};
    if(r >= r_[n - 1]) {node(n, u, ut); ur.setZero(); return;}
    const int i = (int)(std::upper_bound(r_.begin(), r_.end(), r) - r_.begin());        // between the nodes i and i + 1
    // the weights of up to four nodes: the cubic with the slopes at its ends from parabolas, one-sided at the shaft and at the last radius
    const int a = std::max(0, i - 1), m = std::min(n, i + 2) - a + 1;
    double w[4] = {}, d[4] = {};
    const double h = rad(i + 1) - rad(i), b = (r - rad(i))/h;
    auto put = [&](int k, double val, double der) {w[k - a] += val; d[k - a] += der;};
    put(i, 1.0 - b*b*(3.0 - 2.0*b), -6.0*b*(1.0 - b)/h);
    put(i + 1, b*b*(3.0 - 2.0*b), 6.0*b*(1.0 - b)/h);
    auto slope = [&](int k, double val, double der)
    {
        const int f = std::max(0, std::min(k - 1, n - 2));
        if(n < 2) {put(0, -val/h, -der/h); put(1, val/h, der/h); return;}
        for(int p = f; p < f + 3; ++p)
        {
            const int q = f + (p - f + 1)%3, g = f + (p - f + 2)%3;
            const double x = ((rad(k) - rad(q)) + (rad(k) - rad(g)))/((rad(p) - rad(q))*(rad(p) - rad(g)));
            put(p, val*x, der*x);
        }
    };
    slope(i, h*b*(1.0 - b)*(1.0 - b), (1.0 - b)*(1.0 - 3.0*b));
    slope(i + 1, -h*b*b*(1.0 - b), b*(3.0*b - 2.0));
    u.setZero(); ur.setZero(); ut.setZero();
    for(int k = 0; k < m; ++k)
    {
        Vec3 v, x;
        node(a + k, v, x);
        u += w[k]*v;
        ur += d[k]*v;
        ut += w[k]*x;
    }
}

Vec3 prop_inflow::at(const Vec3 &p, double R) const
{
    const double s = std::hypot(p(1), p(2)), st = s > 0.0 ? p(1)/s : 0.0, ct = s > 0.0 ? p(2)/s : 1.0;
    // on the shaft the divergence is a limit
    const double r = free_ ? std::max(s/R, 1.0e-4*r_[0]) : s/R;
    Vec3 u, ur, ut;
    plane(r, std::atan2(p(1), p(2)), u, ur, ut);
    if(free_)
    {
        const double g = std::tanh(p(0)/(R*L_));
        u(0) -= L_*g*(ur(1) + (u(1) + ut(2))/r);
        u(1) *= 1.0 - g*g;
        u(2) *= 1.0 - g*g;
    }
    return Vec3(u(0), u(1)*st + u(2)*ct, u(1)*ct - u(2)*st);
}

double prop_inflow::divergence(const Vec3 &p, double R) const
{
    const double r = std::max(std::hypot(p(1), p(2))/R, 1.0e-4*r_[0]);
    Vec3 u, ur, ut;
    plane(r, std::atan2(p(1), p(2)), u, ur, ut);
    return ur(1) + (u(1) + ut(2))/r;
}

double prop_inflow::mean(double a, double b) const
{
    double f = 0.0, w = 0.0;
    for(int i = 0; i < 40; ++i)
    {
        const double r = a + (b - a)*(i + 0.5)/40.0;
        for(int k = 0; k < 180; ++k) {const double t = 2.0*M_PI*k/180.0; f += r*at(Vec3(0.0, r*std::sin(t), r*std::cos(t)), 1.0)(0); w += r;}
    }
    return f/w;
}

}
