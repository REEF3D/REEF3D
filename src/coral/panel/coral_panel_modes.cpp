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
#include "coral/panel/coral_panel_modes.h"
#include "coral/panel/coral_panel_mesh.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <numeric>
#include <sstream>
#include <stdexcept>

namespace coral {

void flex_mode::sort()
{
    std::vector<int> idx(a.size());
    std::iota(idx.begin(), idx.end(), 0);
    std::stable_sort(idx.begin(), idx.end(), [this](int i, int j)
                     { return a[i](0) < a[j](0); });
    std::vector<Vec3> a2, u2, t2;
    for(int i : idx)
    {
        a2.push_back(a[i]);
        u2.push_back(u[i]);
        t2.push_back(th[i]);
    }
    a = a2;
    u = u2;
    th = t2;
    for(size_t i = 1; i < a.size(); ++i)
        if(!(a[i](0) > a[i - 1](0)))
            throw std::runtime_error("coral::flex_mode: two stations at the same x (the beam must lie along x)");
}

namespace {
// d/dx_b of t x x: the columns t x e_b
Mat3 skew(const Vec3 &t)
{
    Mat3 S;
    S << 0.0, -t(2), t(1), t(2), 0.0, -t(0), -t(1), t(0), 0.0;
    return S;
}
}  // namespace

void flex_mode::displacement(const Vec3 &p, Vec3 &up, Mat3 &G) const
{
    const int n = (int)a.size();
    G.setZero();
    if(n == 0)
    {
        up.setZero();
        return;
    }
    // beyond the ends: the end section, rigid
    if(n == 1 || p(0) <= a.front()(0))
    {
        up = u.front() + th.front().cross(p - a.front());
        G = skew(th.front());
        return;
    }
    if(p(0) >= a.back()(0))
    {
        up = u.back() + th.back().cross(p - a.back());
        G = skew(th.back());
        return;
    }
    int k = (int)(std::upper_bound(a.begin(), a.end(), p(0), [](double x, const Vec3 &s)
                                   { return x < s(0); }) -
                  a.begin()) -
            1;
    k = std::max(0, std::min(k, n - 2));
    const double h = a[k + 1](0) - a[k](0), f = (p(0) - a[k](0)) / h;
    const Vec3 ax = (1.0 - f) * a[k] + f * a[k + 1], us = (1.0 - f) * u[k] + f * u[k + 1], ts = (1.0 - f) * th[k] + f * th[k + 1];
    Vec3 r = p - ax;
    r(0) = 0.0;
    up = us + ts.cross(r);
    // across the section the rotation; along x the section's translation and rotation change and the axis moves
    Vec3 da = (a[k + 1] - a[k]) / h;
    da(0) = 0.0;
    G = skew(ts);
    G.col(0) = (u[k + 1] - u[k]) / h + ((th[k + 1] - th[k]) / h).cross(r) - ts.cross(da);
}

void flex_mode::section(double x, Vec3 &ax, Vec3 &ts) const
{
    const int n = (int)a.size();
    if(n == 0)
    {
        ax.setZero();
        ts.setZero();
        return;
    }
    if(n == 1 || x <= a.front()(0))
    {
        ax = a.front();
        ts = th.front();
        ax(0) = x;
        return;
    }
    if(x >= a.back()(0))
    {
        ax = a.back();
        ts = th.back();
        ax(0) = x;
        return;
    }
    int k = (int)(std::upper_bound(a.begin(), a.end(), x, [](double xx, const Vec3 &s)
                                   { return xx < s(0); }) -
                  a.begin()) -
            1;
    k = std::max(0, std::min(k, n - 2));
    const double f = (x - a[k](0)) / (a[k + 1](0) - a[k](0));
    ax = (1.0 - f) * a[k] + f * a[k + 1];
    ts = (1.0 - f) * th[k] + f * th[k + 1];
}

double flex_mode::curvature(double x) const
{
    const int n = (int)a.size();
    if(n < 2 || x <= a.front()(0) || x >= a.back()(0))
        return 0.0;
    int k = (int)(std::upper_bound(a.begin(), a.end(), x, [](double xx, const Vec3 &s)
                                   { return xx < s(0); }) -
                  a.begin()) -
            1;
    k = std::max(0, std::min(k, n - 2));
    // the slope of theta_y from the two intervals about the nearer station (central), one interval at the ends
    const int j = (x - a[k](0) > a[k + 1](0) - x) ? k + 1 : k;
    const int j0 = std::max(j - 1, 0), j1 = std::min(j + 1, n - 1);
    return (th[j1](1) - th[j0](1)) / (a[j1](0) - a[j0](0));
}

flex_mode flex_mode::read(const std::string &file, int q, const std::string &prefix)
{
    std::ifstream in(file);
    if(!in)
        throw std::runtime_error("coral::flex_mode: cannot open " + file);
    flex_mode m;
    m.name = "mode" + std::to_string(q);
    std::string line;
    int cur = 0;
    bool found = false;
    while(std::getline(in, line))
    {
        std::istringstream ss(line);
        std::string t;
        if(!(ss >> t))
            continue;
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
                    ss >> m.frequency >> k;  // "<f> Hz [modal_mass <m>]"
                    if(ss >> k && k == "modal_mass")
                        ss >> m.mass;
                }
            }
            continue;
        }
        if(cur != q)
            continue;
        if(!prefix.empty() && t.compare(0, prefix.size(), prefix) != 0)
            continue;
        Vec3 x, uu, tt;
        if(!(ss >> x(0) >> x(1) >> x(2) >> uu(0) >> uu(1) >> uu(2) >> tt(0) >> tt(1) >> tt(2)))
            throw std::runtime_error("coral::flex_mode: " + file + ": a line of mode " + std::to_string(q) + " is not 'body x y z ux uy uz rx ry rz'");
        m.a.push_back(x);
        m.u.push_back(uu);
        m.th.push_back(tt);
    }
    if(!found)
        throw std::runtime_error("coral::flex_mode: " + file + " has no mode " + std::to_string(q));
    if(m.a.size() < 2)
        throw std::runtime_error("coral::flex_mode: " + file + ": mode " + std::to_string(q) + " has fewer than two stations" + (prefix.empty() ? "" : " named " + prefix + "..."));
    m.sort();
    return m;
}

double flex_mode::free_free_beta(int n)
{
    // cos(b) cosh(b) = 1: Newton from (n + 1/2) pi
    double b = (n + 0.5) * M_PI;
    for(int it = 0; it < 20; ++it)
    {
        const double f = std::cos(b) - 1.0 / std::cosh(b), df = -std::sin(b) + std::sinh(b) / (std::cosh(b) * std::cosh(b));
        b -= f / df;
    }
    return b;
}

flex_mode flex_mode::bending(int n, double x0, double x1, double za, int ns)
{
    if(n < 1 || !(x1 > x0) || ns < 2)
        throw std::runtime_error("coral::flex_mode: bending <n >= 1> <x0> <x1 > x0>");
    flex_mode m;
    m.name = "bending" + std::to_string(n);
    const double b = free_free_beta(n), L = x1 - x0;
    const double sg = (std::cosh(b) - std::cos(b)) / (std::sinh(b) - std::sin(b));
    for(int i = 0; i < ns; ++i)
    {
        const double s = (double)i / (ns - 1), e = b * s;
        // cosh e + cos e - sg (sinh e + sin e) in a form without the cancellation of the large terms at large e
        // (sg = 1 - d: cosh e - sg sinh e = exp(-e) + d sinh e)
        const double em = std::exp(-e), d = 1.0 - sg;
        const double w = em + d * 0.5 * (std::exp(e) - em) + std::cos(e) - sg * std::sin(e);
        const double dw = b * (-em + d * 0.5 * (std::exp(e) + em) - std::sin(e) - sg * std::cos(e));
        m.a.push_back(Vec3(x0 + s * L, 0.0, za));
        m.u.push_back(Vec3(0.0, 0.0, 0.5 * w));
        m.th.push_back(Vec3(0.0, -0.5 * dw / L, 0.0));  // theta_y = -dw/dx
    }
    return m;
}

flex_mode flex_mode::rigid(int dof, const Vec3 &ref, double x0, double x1, int ns)
{
    flex_mode m;
    m.name = "rigid" + std::to_string(dof + 1);
    for(int i = 0; i < ns; ++i)
    {
        const Vec3 p(x0 + (x1 - x0) * i / (ns - 1), ref(1), ref(2));
        Vec3 t = Vec3::Zero(), uu = Vec3::Zero();
        if(dof < 3)
            uu(dof) = 1.0;
        else
        {
            t(dof - 3) = 1.0;
            uu = t.cross(p - ref);
        }
        m.a.push_back(p);
        m.u.push_back(uu);
        m.th.push_back(t);
    }
    return m;
}

int flex_mode::parity() const
{
    double sy = 0.0, an = 0.0, off = 0.0, len = 0.0;
    for(size_t i = 0; i < a.size(); ++i)
    {
        sy += u[i](0) * u[i](0) + u[i](2) * u[i](2);
        an += u[i](1) * u[i](1);
        off = std::max(off, std::fabs(a[i](1)));
    }
    if(a.size() > 1)
        len = std::fabs(a.back()(0) - a.front()(0));
    // the rotations as the deflection they give over the length
    for(size_t i = 0; i < a.size(); ++i)
    {
        sy += len * len * th[i](1) * th[i](1);
        an += len * len * (th[i](0) * th[i](0) + th[i](2) * th[i](2));
    }
    if(off > 1.0e-6 * std::max(len, 1.0))
        throw std::runtime_error("coral::flex_mode: " + name + ": the beam axis must lie in the plane y = 0");
    if(an <= 1.0e-12 * sy)
        return 1;
    if(sy <= 1.0e-12 * an)
        return -1;
    throw std::runtime_error("coral::flex_mode: " + name + ": neither symmetric nor antisymmetric about y = 0");
}

MatX flex_restoring(const panel_mesh &m, int b, const Vec3 &ref, const std::vector<const flex_mode *> &modes, double rho_g)
{
    const int k = 6 + (int)modes.size();
    MatX C = MatX::Zero(k, k);
    if(k == 6)
        return C;
    for(const panel &p : m.p)
    {
        if(p.lid || p.body != b)
            continue;
        for(int t = 1; t + 1 < p.nv; ++t)
        {
            const Vec3 &A = p.v[0], &B = p.v[t], &Cc = p.v[t + 1];
            const double ar = 0.5 * (B - A).cross(Cc - A).norm();
            for(const Vec3 &x : {Vec3(0.5 * (A + B)), Vec3(0.5 * (B + Cc)), Vec3(0.5 * (Cc + A))})
            {
                std::vector<Vec3> u(k, Vec3::Zero());
                std::vector<Mat3> G(k, Mat3::Zero());
                for(int a = 0; a < k; ++a)
                {
                    if(a < 3)
                        u[a](a) = 1.0;
                    else if(a < 6)
                    {
                        Vec3 e = Vec3::Zero();
                        e(a - 3) = 1.0;
                        u[a] = e.cross(x - ref);
                        for(int c = 0; c < 3; ++c)
                            G[a].col(c) = e.cross(Vec3::Unit(c));
                    }
                    else
                        modes[a - 6]->displacement(x, u[a], G[a]);
                }
                for(int a = 0; a < k; ++a)      // i: the force
                    for(int c = 0; c < k; ++c)  // j: the displacement
                    {
                        if(a < 6 && c < 6)
                            continue;
                        double v = u[c](2) * u[a].dot(p.n) + x(2) * (G[c].trace() * u[a].dot(p.n) - p.n.dot(G[c] * u[a]));
                        if(a >= 3 && a < 6)
                            v += x(2) * Vec3::Unit(a - 3).cross(u[c]).dot(p.n);
                        if(c >= 3 && c < 6 && a >= 6)
                            v += x(2) * Vec3::Unit(c - 3).cross(u[a]).dot(p.n);
                        C(a, c) -= rho_g * ar / 3.0 * v;
                    }
            }
        }
    }
    return C;
}

MatX flex_geometric(const panel_mesh &m, int b, const std::vector<const flex_mode *> &modes, double rho_g, double g, double mass,
                    double zg)
{
    const int k = (int)modes.size();
    MatX C = MatX::Zero(k, k);
    if(k == 0)
        return C;
    double x0 = 1.0e300, x1 = -1.0e300;
    for(const panel &p : m.p)
        if(!p.lid && p.body == b)
            for(int v = 0; v < p.nv; ++v)
            {
                x0 = std::min(x0, p.v[v](0));
                x1 = std::max(x1, p.v[v](0));
            }
    if(!(x1 > x0))
        return C;
    // the shortening int_x0^x (theta_yi theta_yj + theta_zi theta_zj) dx' on a grid along the hull
    const int ng = 2000;
    const double dx = (x1 - x0) / ng;
    std::vector<std::vector<double>> S(k * k, std::vector<double>(ng + 1, 0.0));
    std::vector<std::vector<Vec3>> ag(k, std::vector<Vec3>(ng + 1)), tg(k, std::vector<Vec3>(ng + 1));
    for(int i = 0; i < k; ++i)
        for(int q = 0; q <= ng; ++q)
            modes[i]->section(x0 + q * dx, ag[i][q], tg[i][q]);
    for(int i = 0; i < k; ++i)
        for(int j = 0; j < k; ++j)
            for(int q = 1; q <= ng; ++q)
            {
                auto f = [&](int s)
                { return tg[i][s](1) * tg[j][s](1) + tg[i][s](2) * tg[j][s](2); };
                S[i * k + j][q] = S[i * k + j][q - 1] + 0.5 * dx * (f(q - 1) + f(q));
            }
    // D_ij at the point p
    auto D = [&](int i, int j, const Vec3 &p)
    {
        Vec3 ai, ti, aj, tj;
        modes[i]->section(p(0), ai, ti);
        modes[j]->section(p(0), aj, tj);
        Vec3 ri = p - ai, rj = p - aj;
        ri(0) = 0.0;
        rj(0) = 0.0;
        Vec3 d = 0.5 * (ti.cross(tj.cross(rj)) + tj.cross(ti.cross(ri)));
        const double s = std::max(0.0, std::min((p(0) - x0) / dx, (double)ng));
        const int q = std::min((int)s, ng - 1);
        d(0) -= S[i * k + j][q] + (s - q) * (S[i * k + j][q + 1] - S[i * k + j][q]);
        return d;
    };
    for(const panel &p : m.p)
    {
        if(p.lid || p.body != b)
            continue;
        for(int t = 1; t + 1 < p.nv; ++t)
        {
            const Vec3 &A = p.v[0], &B = p.v[t], &Cc = p.v[t + 1];
            const double ar = 0.5 * (B - A).cross(Cc - A).norm();
            for(const Vec3 &x : {Vec3(0.5 * (A + B)), Vec3(0.5 * (B + Cc)), Vec3(0.5 * (Cc + A))})
                for(int i = 0; i < k; ++i)
                    for(int j = i; j < k; ++j)
                        C(i, j) -= rho_g * ar / 3.0 * x(2) * p.n.dot(D(i, j, x));
        }
    }
    // the weight, uniform along the hull
    const double mp = mass / (x1 - x0);
    for(int i = 0; i < k; ++i)
        for(int j = i; j < k; ++j)
        {
            for(int q = 0; q <= ng; ++q)
                C(i, j) += g * mp * dx * (q == 0 || q == ng ? 0.5 : 1.0) * D(i, j, Vec3(x0 + q * dx, 0.0, zg))(2);
            C(j, i) = C(i, j);
        }
    return C;
}

}  // namespace coral
