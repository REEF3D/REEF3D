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

#include"coral/aero/coral_sheet_wind.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_rotation.h"
#include<algorithm>
#include<cmath>
#include<map>
#include<stdexcept>

namespace coral
{

sheet_wind::sheet_wind(const model &m, const shell &sh, std::shared_ptr<const wind_inflow> wind, const settings &s, const std::string &name)
    : name_(name), sh_(sh), wind_(std::move(wind)), s_(s)
{
    for(const auto *c : {&s_.Cp, &s_.Cp_lee})
        for(size_t i=1; i<c->size(); ++i)
            if((*c)[i].first <= (*c)[i-1].first)
                throw std::runtime_error("coral::sheet_wind " + name + ": the distances of Cp must increase");
    for(int i=0; i<sh.nnode(); ++i)
        if(sh.node(i).body >= 0)
            body_.push_back(sh.node(i).body);
    std::sort(body_.begin(), body_.end());
    body_.erase(std::unique(body_.begin(), body_.end()), body_.end());
    // the outline: sides of one cell only; its inner side is that of the middle of the sheet (convex)
    Vec3 mid = Vec3::Zero();
    for(int i=0; i<sh.nnode(); ++i) mid += sh.position(m, i)/double(sh.nnode());
    std::map<std::pair<int, int>, int> n;
    for(int c=0; c<sh.ncell(); ++c)
    {
        const auto &q = sh.cell(c);
        for(size_t k=0; k<q.size(); ++k)
            ++n[std::minmax(q[k], q[(k+1)%q.size()])];
    }
    for(int c=0; c<sh.ncell(); ++c)
    {
        const auto &q = sh.cell(c);
        for(size_t k=0; k<q.size(); ++k)
        {
            const int a = q[k], b = q[(k+1)%q.size()];
            if(n[std::minmax(a, b)]!=1)
                continue;
            const Vec3 d = sh.position(m, b) - sh.position(m, a), u = mid - sh.position(m, a);
            edge_.push_back({a, b, d(0)*u(1) - d(1)*u(0) > 0.0 ? 1.0 : -1.0});
        }
    }
}

void sheet_wind::points(const model &m, double t, state &s) const
{
    const int n = sh_.nnode();
    s.x.resize(n);
    s.v.resize(n);
    s.mid.setZero();
    for(int i=0; i<n; ++i)
    {
        s.x[i] = sh_.position(m, i);
        s.v[i] = sh_.velocity(m, i);
        s.mid += s.x[i]/double(n);
    }
    s.w = wind(s.mid, t);
    s.w(2) = 0.0;
    s.L = s.w.norm();
}

double sheet_wind::table(const std::vector<std::pair<double, double>> &c, double d)
{
    if(d <= c.front().first) return c.front().second;
    if(d >= c.back().first) return c.back().second;
    size_t j = 1;
    while(c[j].first < d) ++j;
    const auto &a = c[j-1], &b = c[j];
    return a.second + (d - a.first)/(b.first - a.first)*(b.second - a.second);
}

// Cp at c for the wind direction e: back along the wind to the edge it comes over, on to the one it leaves by
double sheet_wind::coefficient(const state &s, const Vec3 &c, const Vec3 &e) const
{
    return behind_edge(s, c, e, s_.Cp) + behind_edge(s, c, -e, s_.Cp_lee);
}

double sheet_wind::behind_edge(const state &s, const Vec3 &c, const Vec3 &e, const std::vector<std::pair<double, double>> &tab) const
{
    if(tab.empty()) return 0.0;
    double far = -1.0, cp = 0.0;
    for(const edge &g : edge_)
    {
        const Vec3 &a = s.x[g.a], d = s.x[g.b] - a;
        const double D = d(0)*e(1) - d(1)*e(0);             // > 0: the wind crosses a -> b to the left
        if(D*g.side <= 0.0)
            continue;
        // c - r e = a + u d
        const double hx = c(0) - a(0), hy = c(1) - a(1), u = (hx*e(1) - hy*e(0))/D, r = -(d(1)*hx - d(0)*hy)/D;
        if(u < -1.0e-9 || u > 1.0 + 1.0e-9 || r < far)
            continue;
        const double cs = std::fabs(D)/std::hypot(d(0), d(1));
        far = r;
        cp = cs*cs*table(tab, std::max(0.0, r)*cs);
    }
    return cp;
}

void sheet_wind::shares(const state &s, const std::vector<int> &q, const Vec3 &e, double cp[4]) const
{
    const int nv = (int)q.size(), n = 4;
    for(int k=0; k<4; ++k) cp[k] = 0.0;
    if(s_.Cp.empty() && s_.Cp_lee.empty()) return;
    const auto point = [&](const double N[4])
    {
        Vec3 p = Vec3::Zero();
        for(int k=0; k<nv; ++k) p += N[k]*s.x[q[k]];
        const double c = coefficient(s, p, e)/(n*n);
        for(int k=0; k<nv; ++k) cp[k] += N[k]*c;
    };
    for(int i=0; i<n; ++i)
        for(int j=0; j<n; ++j)
        {
            double a = (i + 0.5)/n, b = (j + 0.5)/n;
            if(nv==4)
            {
                const double N[4] = {(1-a)*(1-b), a*(1-b), a*b, (1-a)*b};
                point(N);
                continue;
            }
            // the centroids of the n^2 triangles: the upright ones below the diagonal, the others on their head
            if(i + j < n) {a = (i + 1.0/3.0)/n; b = (j + 1.0/3.0)/n;}
            else {a = (n - i - 1.0/3.0)/n; b = (n - j - 1.0/3.0)/n;}
            const double N[4] = {1 - a - b, a, b, 0.0};
            point(N);
        }
}

std::vector<double> sheet_wind::pressure_coefficients(const model &m, double t) const
{
    state s;
    points(m, t, s);
    std::vector<double> cp(sh_.ncell(), 0.0);
    if(s.L <= 0.0) return cp;
    for(int c=0; c<sh_.ncell(); ++c)
    {
        double w[4];
        shares(s, sh_.cell(c), s.w/s.L, w);
        cp[c] = w[0] + w[1] + w[2] + w[3];
    }
    return cp;
}

namespace
{
    Vec3 area(const std::vector<int> &q, const std::vector<Vec3> &x, double &sg)
    {
        const Vec3 a = q.size()==3 ? 0.5*(x[q[1]] - x[q[0]]).cross(x[q[2]] - x[q[0]]).eval() : 0.5*(x[q[2]] - x[q[0]]).cross(x[q[3]] - x[q[1]]).eval();
        sg = a(2) < 0.0 ? -1.0 : 1.0;
        return sg*a;
    }
}

void sheet_wind::eval(const model &m, double t, VecX &f) const
{
    state s;
    points(m, t, s);
    const Vec3 e = s.L > 0.0 ? Vec3(s.w/s.L) : Vec3(Vec3::UnitX());
    for(int c=0; c<sh_.ncell(); ++c)
    {
        const auto &q = sh_.cell(c);
        const double n = (double)q.size();
        Vec3 p = Vec3::Zero(), v = Vec3::Zero();
        for(int k : q) {p += s.x[k]/n; v += s.v[k]/n;}
        double sg;
        const Vec3 A = area(q, s.x, sg);
        Vec3 w = wind(p, t) - v;
        w(2) = 0.0;
        const double r = 0.5*s_.rho*w.norm();
        const Vec3 F = r*s_.Cf*A(2)*w/n;
        double cp[4];
        shares(s, q, e, cp);
        for(size_t k=0; k<q.size(); ++k)
            m.add_force(f, sh_.node(q[k]).body, s.x[q[k]], F - r*w.norm()*cp[k]*A);
    }
    if(s_.CdD_wind > 0.0 || s_.CdD_lee > 0.0)
        for(const edge &g : edge_)
        {
            const Vec3 d = s.x[g.b] - s.x[g.a], o(g.side*d(1), -g.side*d(0), 0.0);      // outwards, as long as the edge
            const double l = o.norm();
            if(l <= 0.0) continue;
            const double wn = (wind(0.5*(s.x[g.a] + s.x[g.b]), t) - 0.5*(s.v[g.a] + s.v[g.b])).dot(o)/l;
            const Vec3 F = 0.25*s_.rho*(wn < 0.0 ? s_.CdD_wind : s_.CdD_lee)*std::fabs(wn)*wn*o;
            m.add_force(f, sh_.node(g.a).body, s.x[g.a], F);
            m.add_force(f, sh_.node(g.b).body, s.x[g.b], F);
        }
}

void sheet_wind::tangent(const model &m, double t, double cK, double cC, double, std::vector<triplet> &T) const
{
    state s;
    points(m, t, s);
    const Vec3 e = s.L > 0.0 ? Vec3(s.w/s.L) : Vec3(Vec3::UnitX());
    // force on i by the displacement or velocity of j; the lever of a node on a rigid body is left out
    const auto put = [&](int i, int d, int j, int k, double v)
    {
        const int a = sh_.node(i).body, b = sh_.node(j).body;
        if(a >= 0 && b >= 0 && v != 0.0) T.emplace_back(6*a + d, 6*b + k, v);
    };
    for(int c=0; c<sh_.ncell(); ++c)
    {
        const auto &q = sh_.cell(c);
        const int nv = (int)q.size();
        Vec3 p = Vec3::Zero(), v = Vec3::Zero();
        for(int k : q) {p += s.x[k]/double(nv); v += s.v[k]/double(nv);}
        double sg;
        const Vec3 A = area(q, s.x, sg);
        Vec3 w = wind(p, t) - v;
        w(2) = 0.0;
        const double W = w.norm();
        if(W <= 0.0) continue;
        double cp[4];
        shares(s, q, e, cp);
        if(cC != 0.0 && s_.Cf > 0.0)
            for(int i=0; i<2; ++i)
                for(int k=0; k<2; ++k)
                {
                    const double D = -cC*0.5*s_.rho*s_.Cf*A(2)*((i==k ? W : 0.0) + w(i)*w(k)/W)/(nv*nv);
                    for(int a : q)
                        for(int b : q) put(a, i, b, k, D);
                }
        if(cK != 0.0)
            for(int k=0; k<nv; ++k)
            {
                const Vec3 g = nv==3 ? Vec3(0.5*(s.x[q[(k+2)%3]] - s.x[q[(k+1)%3]])) : Vec3(0.5*(s.x[q[(k+3)%4]] - s.x[q[(k+1)%4]]));
                const Mat3 D = -0.5*cK*sg*s_.rho*W*W*skew(g);
                for(int a=0; a<nv; ++a)
                    for(int i=0; i<3; ++i)
                        for(int j=0; j<3; ++j) put(q[a], i, q[k], j, cp[a]*D(i, j));
            }
    }
    if(cC != 0.0)
        for(const edge &g : edge_)
        {
            const Vec3 d = s.x[g.b] - s.x[g.a], o(g.side*d(1), -g.side*d(0), 0.0);
            const double l = o.norm();
            if(l <= 0.0) continue;
            const double wn = (wind(0.5*(s.x[g.a] + s.x[g.b]), t) - 0.5*(s.v[g.a] + s.v[g.b])).dot(o)/l;
            const double D = -cC*0.25*s_.rho*(wn < 0.0 ? s_.CdD_wind : s_.CdD_lee)*std::fabs(wn)/l;
            const int n[2] = {g.a, g.b};
            for(int a : n)
                for(int b : n)
                    for(int i=0; i<2; ++i)
                        for(int k=0; k<2; ++k) put(a, i, b, k, D*o(i)*o(k));
        }
}

sheet_wind::parts sheet_wind::total(const model &m, double t) const
{
    parts r;
    state s;
    points(m, t, s);
    const Vec3 e = s.L > 0.0 ? Vec3(s.w/s.L) : Vec3(Vec3::UnitX());
    for(int c=0; c<sh_.ncell(); ++c)
    {
        const auto &q = sh_.cell(c);
        const double n = (double)q.size();
        Vec3 p = Vec3::Zero(), v = Vec3::Zero();
        for(int k : q) {p += s.x[k]/n; v += s.v[k]/n;}
        double sg;
        const Vec3 A = area(q, s.x, sg);
        Vec3 w = wind(p, t) - v;
        w(2) = 0.0;
        const double h = 0.5*s_.rho*w.norm();
        r.friction += h*s_.Cf*A(2)*w;
        double cp[4];
        shares(s, q, e, cp);
        r.pressure -= h*w.norm()*(cp[0] + cp[1] + cp[2] + cp[3])*A;
    }
    for(const edge &g : edge_)
    {
        const Vec3 d = s.x[g.b] - s.x[g.a], o(g.side*d(1), -g.side*d(0), 0.0);
        const double l = o.norm();
        if(l <= 0.0) continue;
        const double wn = (wind(0.5*(s.x[g.a] + s.x[g.b]), t) - 0.5*(s.v[g.a] + s.v[g.b])).dot(o)/l;
        r.edge += 0.5*s_.rho*(wn < 0.0 ? s_.CdD_wind : s_.CdD_lee)*std::fabs(wn)*wn*o;
    }
    return r;
}

void sheet_wind::channel_names(std::vector<std::string> &c) const
{
    for(const char *x : {"Fx", "Fy", "Fz", "friction", "edge", "U"})
        c.push_back(name_ + "_" + x);
}

void sheet_wind::channel_values(const model &m, double t, std::vector<double> &v) const
{
    const parts r = total(m, t);
    const Vec3 F = r.friction + r.pressure + r.edge;
    state s;
    points(m, t, s);
    const Vec3 e = s.L > 0.0 ? Vec3(s.w/s.L) : Vec3(Vec3::UnitX());
    for(int i=0; i<3; ++i) v.push_back(F(i));
    v.push_back(r.friction.dot(e));
    v.push_back(r.edge.dot(e));
    v.push_back(s.L);
}

}
