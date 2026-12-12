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
#include"coral/panel/coral_panel_modes.h"
#include<algorithm>
#include<cmath>
#include<fstream>
#include<numeric>
#include<sstream>
#include<stdexcept>

namespace coral
{

void flex_mode::sort()
{
    std::vector<int> idx(a.size());
    std::iota(idx.begin(), idx.end(), 0);
    std::stable_sort(idx.begin(), idx.end(), [this](int i, int j){return a[i](0) < a[j](0);});
    std::vector<Vec3> a2, u2, t2;
    for(int i : idx) {a2.push_back(a[i]); u2.push_back(u[i]); t2.push_back(th[i]);}
    a = a2; u = u2; th = t2;
    for(size_t i=1; i<a.size(); ++i)
        if(!(a[i](0) > a[i-1](0)))
            throw std::runtime_error("coral::flex_mode: two stations at the same x (the beam must lie along x)");
}

namespace
{
    // d/dx_b of t x x: the columns t x e_b
    Mat3 skew(const Vec3 &t)
    {
        Mat3 S;
        S << 0.0, -t(2), t(1), t(2), 0.0, -t(0), -t(1), t(0), 0.0;
        return S;
    }
}

void flex_mode::displacement(const Vec3 &p, Vec3 &up, Mat3 &G) const
{
    const int n = (int)a.size();
    G.setZero();
    if(n == 0) {up.setZero(); return;}
    // beyond the ends: the end section, rigid
    if(n == 1 || p(0) <= a.front()(0)) {up = u.front() + th.front().cross(p - a.front()); G = skew(th.front()); return;}
    if(p(0) >= a.back()(0)) {up = u.back() + th.back().cross(p - a.back()); G = skew(th.back()); return;}
    int k = (int)(std::upper_bound(a.begin(), a.end(), p(0), [](double x, const Vec3 &s){return x < s(0);}) - a.begin()) - 1;
    k = std::max(0, std::min(k, n - 2));
    const double h = a[k+1](0) - a[k](0), f = (p(0) - a[k](0))/h;
    const Vec3 ax = (1.0 - f)*a[k] + f*a[k+1], us = (1.0 - f)*u[k] + f*u[k+1], ts = (1.0 - f)*th[k] + f*th[k+1];
    Vec3 r = p - ax;
    r(0) = 0.0;
    up = us + ts.cross(r);
    // across the section the rotation; along x the section's translation and rotation change and the axis moves
    Vec3 da = (a[k+1] - a[k])/h;
    da(0) = 0.0;
    G = skew(ts);
    G.col(0) = (u[k+1] - u[k])/h + ((th[k+1] - th[k])/h).cross(r) - ts.cross(da);
}

double flex_mode::curvature(double x) const
{
    const int n = (int)a.size();
    if(n < 2 || x <= a.front()(0) || x >= a.back()(0)) return 0.0;
    int k = (int)(std::upper_bound(a.begin(), a.end(), x, [](double xx, const Vec3 &s){return xx < s(0);}) - a.begin()) - 1;
    k = std::max(0, std::min(k, n - 2));
    // the slope of theta_y from the two intervals about the nearer station (central), one interval at the ends
    const int j = (x - a[k](0) > a[k+1](0) - x) ? k + 1 : k;
    const int j0 = std::max(j - 1, 0), j1 = std::min(j + 1, n - 1);
    return (th[j1](1) - th[j0](1))/(a[j1](0) - a[j0](0));
}

flex_mode flex_mode::read(const std::string &file, int q, const std::string &prefix)
{
    std::ifstream in(file);
    if(!in) throw std::runtime_error("coral::flex_mode: cannot open " + file);
    flex_mode m;
    m.name = "mode" + std::to_string(q);
    std::string line;
    int cur = 0;
    bool found = false;
    while(std::getline(in, line))
    {
        std::istringstream ss(line);
        std::string t;
        if(!(ss >> t)) continue;
        if(t == "#")
        {
            std::string w;
            if(ss >> w && w == "mode")
            {
                ss >> cur;
                if(cur == q)
                {
                    found = true;
                    std::string k;
                    ss >> m.frequency >> k;                    // "<f> Hz [modal_mass <m>]"
                    if(ss >> k && k == "modal_mass") ss >> m.mass;
                }
            }
            continue;
        }
        if(cur != q) continue;
        if(!prefix.empty() && t.compare(0, prefix.size(), prefix) != 0) continue;
        Vec3 x, uu, tt;
        if(!(ss >> x(0) >> x(1) >> x(2) >> uu(0) >> uu(1) >> uu(2) >> tt(0) >> tt(1) >> tt(2)))
            throw std::runtime_error("coral::flex_mode: " + file + ": a line of mode " + std::to_string(q) + " is not 'body x y z ux uy uz rx ry rz'");
        m.a.push_back(x); m.u.push_back(uu); m.th.push_back(tt);
    }
    if(!found) throw std::runtime_error("coral::flex_mode: " + file + " has no mode " + std::to_string(q));
    if(m.a.size() < 2)
        throw std::runtime_error("coral::flex_mode: " + file + ": mode " + std::to_string(q) + " has fewer than two stations"
                                 + (prefix.empty() ? "" : " named " + prefix + "..."));
    m.sort();
    return m;
}

double flex_mode::free_free_beta(int n)
{
    // cos(b) cosh(b) = 1: Newton from (n + 1/2) pi
    double b = (n + 0.5)*M_PI;
    for(int it=0; it<20; ++it)
    {
        const double f = std::cos(b) - 1.0/std::cosh(b), df = -std::sin(b) + std::sinh(b)/(std::cosh(b)*std::cosh(b));
        b -= f/df;
    }
    return b;
}

flex_mode flex_mode::bending(int n, double x0, double x1, double za, int ns)
{
    if(n < 1 || !(x1 > x0) || ns < 2) throw std::runtime_error("coral::flex_mode: bending <n >= 1> <x0> <x1 > x0>");
    flex_mode m;
    m.name = "bending" + std::to_string(n);
    const double b = free_free_beta(n), L = x1 - x0;
    const double sg = (std::cosh(b) - std::cos(b))/(std::sinh(b) - std::sin(b));
    for(int i=0; i<ns; ++i)
    {
        const double s = (double)i/(ns - 1), e = b*s;
        // cosh e + cos e - sg (sinh e + sin e) in a form without the cancellation of the large terms at large e
        // (sg = 1 - d: cosh e - sg sinh e = exp(-e) + d sinh e)
        const double em = std::exp(-e), d = 1.0 - sg;
        const double w = em + d*0.5*(std::exp(e) - em) + std::cos(e) - sg*std::sin(e);
        const double dw = b*(-em + d*0.5*(std::exp(e) + em) - std::sin(e) - sg*std::cos(e));
        m.a.push_back(Vec3(x0 + s*L, 0.0, za));
        m.u.push_back(Vec3(0.0, 0.0, 0.5*w));
        m.th.push_back(Vec3(0.0, -0.5*dw/L, 0.0));       // theta_y = -dw/dx
    }
    return m;
}

flex_mode flex_mode::rigid(int dof, const Vec3 &ref, double x0, double x1, int ns)
{
    flex_mode m;
    m.name = "rigid" + std::to_string(dof + 1);
    for(int i=0; i<ns; ++i)
    {
        const Vec3 p(x0 + (x1 - x0)*i/(ns - 1), ref(1), ref(2));
        Vec3 t = Vec3::Zero(), uu = Vec3::Zero();
        if(dof < 3) uu(dof) = 1.0;
        else {t(dof - 3) = 1.0; uu = t.cross(p - ref);}
        m.a.push_back(p); m.u.push_back(uu); m.th.push_back(t);
    }
    return m;
}

}
