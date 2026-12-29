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

#include"coral/panel/coral_panel_nonlinear.h"
#include"coral/panel/coral_panel_green.h"
#include"coral/panel/coral_panel_hmatrix.h"
#include<algorithm>
#include<chrono>
#include<cmath>
#include<cstdio>
#include<stdexcept>

namespace coral
{

namespace
{
    using Vec2 = Eigen::Vector2d;
    const double f4 = -1.0/(4.0*M_PI);

    // the water around the hull: its depth and the width of the tank (0: deep, open)
    struct basin {double h = 0.0, W = 0.0;};

    // the velocity at x of a unit source on q and on its image about y = 0 (zimage: and about z = 0) in deep, open water
    Vec3 velocity(const panel &q, const Vec3 &x, bool self, bool zimage=false)
    {
        double s;
        Vec3 g, t;
        rankine_panel(q, x, self, s, g);
        t = g;
        rankine_panel(q, Vec3(x(0), -x(1), x(2)), false, s, g);
        t += Vec3(g(0), -g(1), g(2));
        if(zimage)
        {
            rankine_panel(q, Vec3(x(0), x(1), -x(2)), false, s, g);
            t += Vec3(g(0), g(1), -g(2));
            rankine_panel(q, Vec3(x(0), -x(1), -x(2)), false, s, g);
            t += Vec3(g(0), -g(1), -g(2));
        }
        return f4*t;
    }

    // grad of area/r summed over a row of sources with the distance p along one axis: numbers 0, +-1 as panels, up to +-nr as points at the
    // centre, those beyond as a line of sources from the middle between the last and the next one on. d = x - centre of the panel
    Vec3 row(const panel &q, const Vec3 &x, bool self, int axis, double p)
    {
        const int nr = 4;
        double s;
        Vec3 t, g;
        rankine_panel(q, x, self, s, t);
        for(int m : {-1, 1})
        {
            Vec3 y = x;
            y(axis) += m*p;
            rankine_panel(q, y, false, s, g);
            t += g;
        }
        const Vec3 d = x - q.c;
        double r2 = 0.0;
        for(int k=0; k<3; ++k) if(k != axis) r2 += d(k)*d(k);
        for(int m=2; m<=nr; ++m)
            for(int sg : {-1, 1})
            {
                const double a = d(axis) + sg*m*p, r = std::sqrt(r2 + a*a), c = q.area/(r*r*r);
                for(int k=0; k<3; ++k) t(k) -= c*(k == axis ? a : d(k));
            }
        const double e = (nr + 0.5)*p, up = e + d(axis), lo = e - d(axis), ru = std::sqrt(r2 + up*up), rl = std::sqrt(r2 + lo*lo);
        // int ds/(r2 + s^2)^(3/2) from up on = 1/(ru (ru + up)), likewise on the other side
        const double c = q.area/p*(1.0/(ru*(ru + up)) + 1.0/(rl*(rl + lo)));
        for(int k=0; k<3; ++k) t(k) -= k == axis ? q.area/p*(1.0/ru - 1.0/rl) : c*d(k);
        return t;
    }

    // the same over the images of the double body between the bed and the still water, 2 h apart, and between the walls of the tank: the flow
    // of sources over the whole depth (the mean over z), and near a source the difference of the row of panels to it, which falls off
    // as exp(-pi rho/h)
    Vec3 lattice(const panel &q, const Vec3 &x, bool self, const basin &w)
    {
        const Vec3 d = x - q.c;
        const double near = std::max(3.0*w.h, 6.0*q.size);
        Vec3 t = Vec3::Zero();
        auto close = [&](double dy, const Vec3 &y, bool me)
        {
            const double rho2 = d(0)*d(0) + dy*dy;
            if(rho2 > near*near) return false;
            t += row(q, y, me, 2, 2.0*w.h);
            return true;
        };
        auto mean = [&](double dy) {const double c = -q.area/(w.h*(d(0)*d(0) + dy*dy)); return Vec3(c*d(0), c*dy, 0.0);};
        if(!(w.W > 0.0))
        {
            if(!close(d(1), x, self)) t = mean(d(1));
            return t;
        }
        // sum of 1/(zeta + i m W) = pi/W coth(pi zeta/W); the wall images close by leave the sum
        const int m0 = -(int)std::lround(d(1)/w.W), mm = (int)std::ceil(near/w.W);
        std::vector<int> out;
        for(int m=m0-mm; m<=m0+mm; ++m)
            if(close(d(1) + m*w.W, Vec3(x(0), x(1) + m*w.W, x(2)), self && m==0)) out.push_back(m);
        const double a = 2.0*M_PI/w.W, X = a*d(0), Y = a*d(1);
        // coth(z/2) = (sinh X - i sin Y)/(cosh X - cos Y)
        if(out.empty())
        {
            const double c = -0.5*a*q.area/w.h;
            if(std::fabs(X) > 40.0) t += Vec3(X > 0.0 ? c : -c, 0.0, 0.0);
            else
            {
                const double n = std::cosh(X) - std::cos(Y);
                t += Vec3(c*std::sinh(X)/n, c*std::sin(Y)/n, 0.0);
            }
            return t;
        }
        // with sources taken out: the others one by one, the far ones as a line
        const int nr = 40;
        for(int m=m0-nr; m<=m0+nr; ++m)
            if(std::find(out.begin(), out.end(), m) == out.end()) t += mean(d(1) + m*w.W);
        const double e = (nr + 0.5)*w.W, y0 = d(1) + m0*w.W, c = -q.area/(w.h*w.W), dx = d(0);
        if(dx != 0.0) t(0) += c*(M_PI*(dx > 0.0 ? 1.0 : -1.0) - std::atan((e + y0)/dx) - std::atan((e - y0)/dx));
        t(1) += 0.5*c*std::log((dx*dx + (e - y0)*(e - y0))/(dx*dx + (e + y0)*(e + y0)));
        return t;
    }

    // the velocity of a unit source with its images about y = 0, the bed z = -h and the walls y = +-W/2; lid: and about z = 0
    Vec3 velocity(const panel &q, const Vec3 &x, bool self, bool lid, const basin &w)
    {
        if(!(w.h > 0.0) && !(w.W > 0.0)) return velocity(q, x, self, lid);
        double s;
        Vec3 g, t = Vec3::Zero();
        for(int iy=0; iy<2; ++iy)
            for(int iz=0; iz<2; ++iz)
            {
                if(iz==1 && !lid && !(w.h > 0.0)) break;
                const double sy = iy==0 ? 1.0 : -1.0, sz = iz==0 ? 1.0 : -1.0;
                const Vec3 y(x(0), sy*x(1), iz==0 ? x(2) : lid ? -x(2) : -2.0*w.h - x(2));
                const bool me = self && iy==0 && iz==0;
                if(lid && w.h > 0.0) g = lattice(q, y, me, w);
                else if(w.W > 0.0) g = row(q, y, me, 1, w.W);
                else rankine_panel(q, y, me, s, g);
                t += Vec3(g(0), sy*g(1), sz*g(2));
            }
        return f4*t;
    }

    // weights of the derivative at t[0] from the values at t[0 .. n-1]
    void weights(const double *t, int n, double *w)
    {
        for(int m=0; m<n; ++m)
        {
            double a = 1.0, d = 1.0;
            if(m == 0)
            {
                w[0] = 0.0;
                for(int l=1; l<n; ++l) w[0] += 1.0/(t[0] - t[l]);
                continue;
            }
            for(int l=0; l<n; ++l)
            {
                if(l != m && l != 0) a *= t[0] - t[l];
                if(l != m) d *= t[m] - t[l];
            }
            w[m] = a/d;
        }
    }

    struct diverged : std::runtime_error {using std::runtime_error::runtime_error;};

    double interpolate(const std::vector<std::pair<double, double>> &p, double x)      // x increasing, constant beyond the ends
    {
        if(p.empty()) return 0.0;
        if(x <= p.front().first) return p.front().second;
        if(x >= p.back().first) return p.back().second;
        const size_t k = std::upper_bound(p.begin(), p.end(), std::make_pair(x, 1.0e300)) - p.begin();
        const double f = (x - p[k-1].first)/std::max(p[k].first - p[k-1].first, 1.0e-300);
        return p[k-1].second + f*(p[k].second - p[k-1].second);
    }
}

nonlinear_waves::nonlinear_waves(const panel_mesh &m, const resistance_options &o, double L, double W, double xg, double zg)
    : o_(o), L_(L), W_(W), xg_(xg), zg_(zg)
{
    for(const panel &q : m.p)
        for(int k=0; k<q.nv; ++k) ext_ = std::max(ext_, q.v[k].norm());
    int neg = 0;
    for(const panel &q : m.p)
    {
        if(q.lid) continue;
        if(q.c(1) > 1.0e-7*ext_) half_.push_back(q);
        else if(q.c(1) < -1.0e-7*ext_) ++neg;
        for(int k=0; k<q.nv; ++k) top_ = std::max(top_, q.v[k](2));
    }
    if(half_.empty() || neg != (int)half_.size()) throw std::runtime_error("resistance (nonlinear): the hull must be symmetric about y = 0 (both sides meshed)");
    if(!(top_ > 1.0e-3*ext_)) throw std::runtime_error("resistance (nonlinear): the hull above the still water level is needed too (its freeboard)");
    // a transom: panels that face aft at the after end of the hull (the corners of twisted panels lie a little off, hence the tolerance)
    double xa = 1.0e300;
    for(const panel &q : half_) for(int k=0; k<q.nv; ++k) xa = std::min(xa, q.v[k](0));
    std::vector<panel> h;
    for(const panel &q : half_)
    {
        bool t = q.n(0) < -0.95;
        for(int k=0; k<q.nv; ++k) t = t && q.v[k](0) < xa + 2.0e-3*ext_;
        (t ? back_ : h).push_back(q);
    }
    if(back_.empty() || h.empty()) {back_.clear(); return;}
    // its edge: the sides that only one of its panels has, without those in the centre plane and those at the deck
    const double tol = 1.0e-5*ext_;
    auto same = [&](const Vec3 &a, const Vec3 &b) {return (a - b).squaredNorm() < tol*tol;};
    double area = 0.0;
    for(size_t n=0; n<back_.size(); ++n)
    {
        const panel &q = back_[n];
        area += q.area;
        xt_ += q.area*q.c(0);
        for(int k=0; k<q.nv; ++k)
        {
            const Vec3 &a = q.v[k], &b = q.v[(k+1)%q.nv];
            if(a(1) < tol && b(1) < tol) continue;
            if(q.c(2) < 0.5*(a(2) + b(2)) && std::fabs(a(2) - b(2)) < 0.2*std::fabs(a(1) - b(1))) continue;
            bool two = false;
            for(size_t m=0; m<back_.size() && !two; ++m)
                for(int l=0; m!=n && l<back_[m].nv; ++l)
                {
                    const Vec3 &c = back_[m].v[l], &d = back_[m].v[(l+1)%back_[m].nv];
                    two = two || (same(a, c) && same(b, d)) || (same(a, d) && same(b, c));
                }
            if(two) continue;
            edge_.push_back({a(1), a(2)});
            edge_.push_back({b(1), b(2)});
        }
    }
    xt_ /= area;
    std::sort(edge_.begin(), edge_.end());
    std::vector<std::pair<double, double>> e;
    for(const auto &p : edge_)
        if(e.empty() || p.first > e.back().first + tol) e.push_back(p);
    edge_ = e;
    if(edge_.size() < 2) {back_.clear(); edge_.clear(); return;}
    half_ = h;
}

double nonlinear_waves::edge_height(double s, double th, double y) const
{
    return interpolate(edge_, y)*std::cos(th) - xt_*std::sin(th) + s;
}

double nonlinear_waves::bottom(double s, double th, double x, double y) const
{
    const double cs = std::cos(th), sn = std::sin(th);
    double z = 1.0e300;
    for(const panel &q : half_)
    {
        if(!(q.n(2) < -1.0e-3)) continue;
        // (x, y) within the panel seen from below; the panel as a plane through its centre
        double lo = 1.0e300, hi = -1.0e300, yl = 1.0e300, yh = -1.0e300;
        Vec3 v[4];
        for(int k=0; k<q.nv; ++k)
        {
            v[k] = Vec3(q.v[k](0)*cs + q.v[k](2)*sn, q.v[k](1), -q.v[k](0)*sn + q.v[k](2)*cs + s);
            lo = std::min(lo, v[k](0)); hi = std::max(hi, v[k](0)); yl = std::min(yl, v[k](1)); yh = std::max(yh, v[k](1));
        }
        const double e = 1.0e-9*ext_;
        if(x < lo - e || x > hi + e || y < yl - e || y > yh + e) continue;
        bool pos = true, neg = true;
        for(int k=0; k<q.nv; ++k)
        {
            const Vec3 &a = v[k], &b = v[(k+1)%q.nv];
            const double c = (b(0) - a(0))*(y - a(1)) - (b(1) - a(1))*(x - a(0));
            pos = pos && c >= -e*ext_; neg = neg && c <= e*ext_;
        }
        if(!pos && !neg) continue;
        const Vec3 c(q.c(0)*cs + q.c(2)*sn, q.c(1), -q.c(0)*sn + q.c(2)*cs + s), n(q.n(0)*cs + q.n(2)*sn, q.n(1), -q.n(0)*sn + q.n(2)*cs);
        z = std::min(z, c(2) - (n(0)*(x - c(0)) + n(1)*(y - c(1)))/n(2));
    }
    return z;
}

void nonlinear_waves::cut(double s, double th, const std::function<double(double)> &f, std::vector<panel> &h, std::vector<edge> &e) const
{
    panel_mesh m;
    e.clear();
    const double snap = 2.0e-5*ext_, cs = std::cos(th), sn = std::sin(th);
    for(size_t m0=0; m0<half_.size() + (dry_ ? 0 : back_.size()); ++m0)
    {
        const panel &q = m0 < half_.size() ? half_[m0] : back_[m0 - half_.size()];
        Vec3 v[4];
        double d[4];                             // height over the surface
        bool wet = false, dry = false;
        for(int i=0; i<q.nv; ++i)
        {
            const Vec3 &x = q.v[i];
            v[i] = Vec3(x(0)*cs + x(2)*sn, x(1), -x(0)*sn + x(2)*cs + s);
            d[i] = v[i](2) - f(v[i](0));
            if(std::fabs(d[i]) < snap) d[i] = 0.0;
            wet = wet || d[i] < 0.0;
            dry = dry || d[i] > 0.0;
        }
        if(!wet) continue;
        std::vector<Vec3> out;
        std::vector<Vec3> on;                    // points on the surface
        for(int i=0; i<q.nv; ++i)
        {
            const int j = (i + 1)%q.nv;
            if(d[i] <= 0.0) out.push_back(v[i]);
            if(d[i] == 0.0) on.push_back(v[i]);
            if((d[i] < 0.0 && d[j] > 0.0) || (d[i] > 0.0 && d[j] < 0.0))
            {
                out.push_back(v[i] + d[i]/(d[i] - d[j])*(v[j] - v[i]));
                on.push_back(out.back());
            }
        }
        const size_t n0 = m.p.size();
        if(!dry || out.size() <= 4) m.add(out, 0);
        else
        {
            m.add({out[0], out[1], out[2], out[3]}, 0);
            for(size_t i=3; i+1<out.size(); ++i) m.add({out[0], out[i], out[i+1]}, 0);
        }
        if(on.size() >= 2 && m.p.size() > n0) e.push_back({on[0], on[1]});
    }
    // what the cut leaves in the centre plane carries no force
    h.clear();
    for(const panel &q : m.p) if(q.c(1) > 1.0e-7*ext_) h.push_back(q);
}

void nonlinear_waves::solve(double U, resistance_result &r)
{
    // Over a long grid, with many waves behind the bow, source panels 0.8 dx above the surface let the waves grow aft; closer to it they do
    // not, but the waves on a coarse grid are then less accurate. So 0.8, and 0.45 for more than 8 waves.
    // An iteration that diverges starts again: with the panels closer to the surface if it does so at once, else with half of the change of
    // the surface per step
    const double low = 0.45, waves = (1.0 + o_.fs_down)*L_*o_.g/(2.0*M_PI*U*U);
    double relax = o_.nl_relax, raise = o_.fs_raise > 0.0 ? o_.fs_raise : waves > 8.0 ? low : 0.8;
    int halved = 0;
    for(;;)
    {
        try
        {
            iterate(U, relax, raise, r);
            return;
        }
        catch(const diverged &e)
        {
            if(r.nl_iterations < 3 && raise > low) raise = low;
            else if(++halved <= 2) relax *= 0.5;
            else throw std::runtime_error(std::string(e.what()) + ", also with smaller steps");
            if(o_.verbose) std::printf("%s: again with nl_relax %.3g, fs_raise %.3g\n", e.what(), relax, raise);
        }
    }
}

void nonlinear_waves::iterate(double U, double relax, double raise, resistance_result &r)
{
    r.nl_iterations = 0;
    const auto t0 = std::chrono::steady_clock::now();
    const double g = o_.g, rho = o_.rho;
    std::vector<panel> hull;
    std::vector<edge> we;
    dry_ = false;                                // the double-body flow is that of the closed hull
    cut(0.0, 0.0, [](double) {return 0.0;}, hull, we);
    if(we.empty()) throw std::runtime_error("resistance (nonlinear): the hull has no waterline");
    // the waterline as x, half breadth
    auto line = [&](const std::vector<edge> &e)
    {
        std::vector<std::pair<double, double>> p;
        for(const edge &q : e) for(const Vec3 *v : {&q.a, &q.b}) p.push_back({(*v)(0), std::fabs((*v)(1))});
        std::sort(p.begin(), p.end());
        std::vector<std::pair<double, double>> w;
        for(const auto &q : p)
        {
            if(!w.empty() && q.first - w.back().first < 1.0e-5*ext_) {w.back().second = std::max(w.back().second, q.second); continue;}
            w.push_back(q);
        }
        return w;
    };
    std::vector<std::pair<double, double>> wl = line(we);
    const basin water{o_.depth, o_.tank > 0.0 ? o_.tank : o_.depth > 0.0 ? 2.0*o_.fs_width*L_ : 0.0};     // open shallow water: walls far away
    // the hull at a place over the bed and between the walls
    auto keel = [&]()
    {
        double z = 0.0;
        for(const panel &h : hull) for(int k=0; k<h.nv; ++k) z = std::min(z, h.v[k](2));
        return z;
    };
    if(water.h > 0.0 && !(keel() > -water.h)) throw std::runtime_error("resistance (nonlinear): the hull at rest reaches the bed");
    if(water.W > 0.0)
        for(const auto &p : wl) if(!(p.second < 0.45*water.W)) throw std::runtime_error("resistance (nonlinear): the hull does not fit between the walls (tank_width)");
    // the double-body flow of the hull at rest: its drag (the error of the panels) and the start of the iteration
    const int nr = (int)hull.size();
    VecX sdb;
    double Rdb = 0.0;
    {
        MatX A(nr, nr), X(nr, nr), Y(nr, nr), Z(nr, nr);
        VecX b(nr);
#pragma omp parallel for schedule(dynamic, 8)
        for(int i=0; i<nr; ++i)
            for(int j=0; j<nr; ++j)
            {
                const Vec3 v = velocity(hull[j], hull[i].c, i==j, true, water);
                X(i, j) = v(0); Y(i, j) = v(1); Z(i, j) = v(2);
                A(i, j) = hull[i].n.dot(v);
            }
        for(int i=0; i<nr; ++i) b(i) = U*hull[i].n(0);
        sdb = A.partialPivLu().solve(b);
        const VecX vx = X*sdb, vy = Y*sdb, vz = Z*sdb;
        // (not with a transom below the still water: its wake is no error of the panels)
        if(back_.empty() || edge_.front().second >= 0.0)
            for(int i=0; i<nr; ++i) Rdb += 2.0*0.5*rho*(U*U - Vec3(vx(i) - U, vy(i), vz(i)).squaredNorm())*hull[i].n(0)*hull[i].area;
    }
    // and that of the still water's pressure, zero if the mesh is closed
    for(const panel &h : hull) Rdb -= 2.0*rho*g*h.c(2)*h.n(0)*h.area;
    const std::vector<panel> rest = hull;
    if(water.h > 0.0)
    {
        // the limiting speed of the canal (Schijf 1949): 1 - m = 3/2 F^(2/3) - F^2/2, m the largest section of the ship over that of the water
        std::vector<std::pair<double, double>> a;
        for(const panel &h : rest) a.push_back({-h.c(0), 2.0*h.n(0)*h.area});
        std::sort(a.begin(), a.end());
        double sum = 0.0, big = 0.0;
        for(const auto &p : a) {sum += p.second; big = std::max(big, sum);}
        const double m = std::min(big/(water.W*water.h), 1.0), F = U/std::sqrt(g*water.h);
        double lo = 0.0, hi = 1.0;
        for(int k=0; k<60; ++k)
        {
            const double x = 0.5*(lo + hi);
            (1.5*std::cbrt(x*x) - 0.5*x*x < 1.0 - m ? lo : hi) = x;
        }
        if(o_.verbose || F > 0.95*lo)
            std::printf("resistance (nonlinear): depth Froude number %.3f, from %.3f on no steady flow in this canal (section %.3g of the water's)%s\n", F, lo, m,
                        F > 0.95*lo ? ": WARNING, close to it or beyond, take the result with care, the trim above all" : "");
    }
    // the water leaves the edge of the transom if that is not far above the still water: up to 0.3 of the stagnation height
    const double lam0 = 2.0*M_PI*U*U/g, hs = 0.5*U*U/g;
    dry_ = !back_.empty() && edge_.front().second < 0.3*hs;
    // the least half breadth that is wet there, and the height of the water at its start
    const double bt = dry_ ? 0.1*edge_.back().first : 0.0, zs = dry_ ? std::max(0.0, edge_height(0.0, 0.0, 3.0*bt)) : 0.0;
    auto start = [&](double x) {return zs*std::exp(-std::pow((x - xt_)/(0.2*lam0), 2));};
    // the water along the side of the hull reaches the transom
    auto wet = [&](double s, double th, const std::function<double(double)> &f)
    {
        cut(s, th, [&](double x)
            {
                double z = f(x);
                if(dry_ && x < xt_ + 0.25*lam0)
                {
                    const double b = x < xt_ + 1.0e-3*ext_ ? edge_height(s, th, bt) : bottom(s, th, x, bt);
                    if(b < 1.0e299) z = std::max(z, b);
                }
                return z;
            }, hull, we);
    };
    if(dry_)
    {
        wet(0.0, 0.0, start);
        wl = line(we);
    }
    // the grid: x as in Dawson's method, fixed; y from the side of the hull at the wave
    const double xb0 = wl.back().first, xs0 = dry_ ? xt_ : wl.front().first;
    double dx = std::min(lam0/o_.fs_per_wave, o_.fs_dx_max*L_);
    double x0 = xb0 + o_.fs_up*L_, x1 = xs0 - o_.fs_down*L_;
    int nx = std::max(8, (int)std::ceil((x0 - x1)/dx));
    dx = (x0 - x1)/nx;
    // behind a transom nt rows more between the centre plane and the main rows, from the column it on, which begins at the transom
    int it0 = nx, nt = 0;
    if(dry_)
    {
        it0 = (int)std::lround((x0 - xt_)/dx);
        x0 = xt_ + it0*dx;
        x1 = x0 - nx*dx;
        double b = edge_.back().first;
        for(int k=0; k<=100; ++k) if(edge_height(0.0, 0.0, 0.01*k*edge_.back().first) > 0.2*hs) {b = 0.01*k*edge_.back().first; break;}
        nt = std::clamp((int)std::ceil(b/dx), 1, 16);
    }
    // over a bed: a beach behind the grid, columns that grow aft; there the condition of the surface goes over into that of a rigid lid
    std::vector<double> xn(nx + 1), lid;         // the columns' ends; the share of the lid at each column
    for(int i=0; i<=nx; ++i) xn[i] = x0 - i*dx;
    lid.assign(nx, 0.0);
    if(water.h > 0.0)
    {
        const double wave = std::min(lam0, 0.5*L_), len = wave + 4.0*water.h, end = xn.back();
        for(double d=1.15*dx; end - xn.back() < len; d=std::min(1.15*d, 1.5*water.h)) xn.push_back(xn.back() - d);
        for(size_t i=nx; i+1<xn.size(); ++i) lid.push_back(std::min(1.0, (end - 0.5*(xn[i] + xn[i+1]))/wave));
        if(it0 == nx) it0 = (int)lid.size();
        nx = (int)lid.size();
    }
    const int ns = nx - it0;                     // columns of these rows
    const double Wd = water.W > 0.0 ? 0.5*water.W : o_.fs_width*L_, q = std::max(o_.fs_growth, 1.0);
    const int ny = std::max(3, q > 1.0 + 1e-12 ? (int)std::ceil(std::log(1.0 + (q - 1.0)*Wd/dx)/std::log(q)) : (int)std::ceil(Wd/dx));
    std::vector<double> eta(ny + 1);
    for(int j=0; j<=ny; ++j) eta[j] = q > 1.0 + 1e-12 ? (std::pow(q, j) - 1.0)/(std::pow(q, ny) - 1.0) : (double)j/ny;
    const int nM = nx*ny, nF = nM + nt*ns;
    auto id = [&](int i, int j) {return j*nx + i;};
    auto it_ = [&](int i, int j) {return nM + j*ns + i - it0;};       // of the rows behind the transom
    std::vector<double> H(nF, 0.0);
    std::vector<Vec3> V0(nF), C(nF);
    std::vector<panel> src(nF);
    auto side = [&](double x)
    {
        if(dry_ && x <= wl.front().first + 1.0e-6*ext_) return wl.front().second;
        return x <= wl.front().first || x >= wl.back().first ? 0.0 : interpolate(wl, x);
    };
    double hs_ = 0.0, ht_ = 0.0;                 // rise and rotation of the hull at the grid
    // the wave along the side of the hull, from the first two rows
    std::vector<std::pair<double, double>> wave, wave0;
    auto along = [&]()
    {
        wave.clear();
        for(int i=nx-1; i>=0; --i)
        {
            const Vec3 &a = C[id(i,0)], &b = C[id(i,1)];
            const double y = side(a(0));
            wave.push_back({a(0), H[id(i,0)] + (y - a(1))*(H[id(i,1)] - H[id(i,0)])/(b(1) - a(1))});
        }
    };
    auto grid = [&]()
    {
        // points of the surface, source panels above it
        std::vector<Vec3> nd((nx + 1)*(ny + 1));
        for(int j=0; j<=ny; ++j)
            for(int i=0; i<=nx; ++i)
            {
                const double x = xn[i], y = side(x);
                double z = 0.0;
                int n = 0;
                for(int a=std::max(0, i-1); a<=std::min(nx-1, i); ++a)
                {
                    for(int b=std::max(0, j-1); b<=std::min(ny-1, j); ++b) {z += H[id(a,b)]; ++n;}
                    if(nt > 0 && j==0 && i > it0 && a >= it0) {z += H[it_(a,nt-1)]; ++n;}
                }
                nd[j*(nx+1) + i] = Vec3(x, y + (Wd - y)*eta[j], z/n + raise*dx);
            }
        panel_mesh pm;
        for(int j=0; j<ny; ++j)
            for(int i=0; i<nx; ++i)
            {
                const Vec3 &a = nd[j*(nx+1)+i], &b = nd[j*(nx+1)+i+1], &c = nd[(j+1)*(nx+1)+i+1], &d = nd[(j+1)*(nx+1)+i];
                const size_t n0 = pm.p.size();
                const Vec3 sh(lid[i] > 0.0 ? 0.25*(xn[i+1] - xn[i]) : -0.25*dx, 0.0, 0.0);
                pm.add({a + sh, b + sh, c + sh, d + sh}, 0);
                if(pm.p.size() != n0 + 1) throw std::runtime_error("resistance (nonlinear): degenerate free-surface panel");
                C[id(i,j)] = 0.25*(a + b + c + d);
                C[id(i,j)](2) = H[id(i,j)];
            }
        if(nt > 0)
        {
            const double B = wl.front().second, hr = raise*std::min(dx, 1.5*B/nt);     // narrow rows: sources closer to the surface
            std::vector<Vec3> nb((ns + 1)*(nt + 1));
            for(int j=0; j<=nt; ++j)
                for(int i=0; i<=ns; ++i)
                {
                    const double y = B*j/nt;
                    if(j==nt && i > 0) {nb[j*(ns+1) + i] = nd[it0 + i]; continue;}
                    double z = 0.0;
                    int n = 0;
                    if(i==0) {z = edge_height(hs_, ht_, y); n = 1;}
                    else
                        for(int a=std::max(0, i-1); a<=std::min(ns-1, i); ++a)
                            for(int b=std::max(0, j-1); b<=std::min(nt-1, j); ++b) {z += H[it_(it0+a,b)]; ++n;}
                    nb[j*(ns+1) + i] = Vec3(lid[it0 + std::max(i-1, 0)] > 0.0 ? xn[it0 + i] : xt_ - i*dx, y, z/n + hr);
                }
            for(int j=0; j<nt; ++j)
                for(int i=0; i<ns; ++i)
                {
                    const Vec3 &a = nb[j*(ns+1)+i], &b = nb[j*(ns+1)+i+1], &c = nb[(j+1)*(ns+1)+i+1], &d = nb[(j+1)*(ns+1)+i];
                    const size_t n0 = pm.p.size();
                    const Vec3 sh(lid[it0+i] > 0.0 ? 0.25*(xn[it0+i+1] - xn[it0+i]) : -0.25*dx, 0.0, 0.0);
                    pm.add({a + sh, b + sh, c + sh, d + sh}, 0);
                    if(pm.p.size() != n0 + 1) throw diverged("resistance (nonlinear): degenerate free-surface panel behind the transom");
                    const int k = it_(it0+i, j);
                    C[k] = 0.25*(a + b + c + d);
                    C[k](2) = H[k];
                }
        }
        src = pm.p;
    };
    if(dry_)
    {
        for(int i=nx-1; i>=0; --i) wave0.push_back({0.5*(xn[i] + xn[i+1]), start(0.5*(xn[i] + xn[i+1]))});
        for(int j=0; j<ny; ++j)
            for(int i=0; i<nx; ++i) H[id(i,j)] = start(0.5*(xn[i] + xn[i+1]))*std::exp(-std::pow(Wd*eta[j]/(0.2*lam0), 2));
        for(int j=0; j<nt; ++j)
            for(int i=it0; i<nx; ++i)
            {
                const double z = edge_height(0.0, 0.0, wl.front().second*(j + 0.5)/nt);
                H[it_(i,j)] = z*std::exp(-std::pow((xn[it0] - 0.5*(xn[i] + xn[i+1]))/(0.2*lam0), 2));
            }
    }
    grid();
    // over a bed the ship leaves a jump of the potential between the water ahead and behind, and beyond the grid the water has no surface:
    // round its ends a flow would run back through the canal, change the level ahead and let waves start there. A sheet of sources across the
    // water behind the grid, of one strength, stops it: no net flow of the disturbance through a section near the front of the grid
    std::vector<panel> gate;
    std::vector<Vec3> sec;                       // points of that section, their shares of its area
    std::vector<double> secw;
    if(water.h > 0.0)
    {
        const int nz = std::clamp((int)std::ceil(water.h/(1.5*dx)), 4, 12);
        panel_mesh pm;
        for(int j=0; j<ny; ++j)
            for(int k=0; k<nz; ++k)
            {
                const double ya = Wd*eta[j], yb = Wd*eta[j+1], za = -water.h*(1.0 - (double)k/nz), zb = -water.h*(1.0 - (k + 1.0)/nz), xg = xn[nx] - water.h;
                pm.add({Vec3(xg, ya, za), Vec3(xg, ya, zb), Vec3(xg, yb, zb), Vec3(xg, yb, za)}, 0);
                sec.push_back(Vec3(x0 - 2.0*dx, 0.5*(ya + yb), 0.5*(za + zb)));
                secw.push_back((yb - ya)*(zb - za)/(Wd*water.h));
            }
        gate = pm.p;
    }
    const int nG = gate.empty() ? 0 : 1;
    std::vector<double> fs(nF);                  // share of the surface's condition at its points
    for(int k=0; k<nF; ++k) fs[k] = 1.0 - (k < nM ? lid[k%nx] : lid[it0 + (k - nM)%ns]);
#pragma omp parallel for schedule(static)
    for(int k=0; k<nF; ++k)
    {
        V0[k] = Vec3(-U, 0.0, 0.0);
        if(!dry_ || (k < nM && k%nx < it0))         // uniform behind a transom: the double body's flow would stop there
            for(int j=0; j<nr; ++j) V0[k] += sdb(j)*velocity(rest[j], C[k], false, true, water);
        V0[k](2) = 0.0;
    }
    double s = 0.0, th = 0.0;                    // rise and bow-down rotation
    Eigen::PartialPivLU<MatX> lu;
    int lu_n = 0;
    r.nl_converged = false;
    for(int it=1; it<=std::max(o_.nl_iter, 1); ++it)
    {
        const int nH = (int)hull.size(), nS = nH + nF, N = nS + nG;
        // the velocity of the unit sources at the hull and at the surface
        MatX GX(N, N), GY(N, N), GZ(N, N);
#pragma omp parallel for schedule(dynamic, 8)
        for(int i=0; i<nS; ++i)
        {
            const Vec3 &x = i < nH ? hull[i].c : C[i-nH];
            for(int j=0; j<nS; ++j)
            {
                const Vec3 v = j < nH ? velocity(hull[j], x, i==j, false, water) : velocity(src[j-nH], x, false, false, water);
                GX(i, j) = v(0); GY(i, j) = v(1); GZ(i, j) = v(2);
            }
            if(nG > 0)
            {
                Vec3 v = Vec3::Zero();
                for(const panel &q : gate) v += velocity(q, x, false, false, water);
                GX(i, nS) = v(0); GY(i, nS) = v(1); GZ(i, nS) = v(2);
            }
        }
        if(nG > 0)
        {
            // the mean flow along x through the section
            GX.row(nS).setZero(); GY.row(nS).setZero(); GZ.row(nS).setZero();
#pragma omp parallel for schedule(dynamic, 8)
            for(int j=0; j<N; ++j)
                for(size_t m=0; m<sec.size(); ++m)
                    if(j < nS) GX(nS, j) += secw[m]*velocity(j < nH ? hull[j] : src[j-nH], sec[m], false, false, water)(0);
                    else for(const panel &q : gate) GX(nS, j) += secw[m]*velocity(q, sec[m], false, false, water)(0);
        }
        MatX A(N, N);
        VecX b(N);
#pragma omp parallel for schedule(static)
        for(int i=0; i<nH; ++i)
        {
            const Vec3 &n = hull[i].n;
            A.row(i) = n(0)*GX.row(i) + n(1)*GY.row(i) + n(2)*GZ.row(i);
            b(i) = U*n(0);
        }
        for(int i=nS; i<N; ++i) {A.row(i) = GX.row(i); b(i) = 0.0;}
        // the derivatives along the surface: V0 . grad F = sum of cd F, grad F = sum of cx F, cy F over the points kd
        struct stencil {int n = 0; int k[8]; double d[8], x[8], y[8]; double z = 0.0, dz = 0.0, xz = 0.0;};    // z: height of the transom's edge
        std::vector<stencil> st(nF);
        for(int j=0; j<ny; ++j)
            for(int i=0; i<nx; ++i)
            {
                const int k = id(i, j);
                stencil &S = st[k];
                auto put = [&](int m, double cd, double cx, double cy) {S.k[S.n] = m; S.d[S.n] = cd; S.x[S.n] = cx; S.y[S.n] = cy; ++S.n;};
                // along the line, against the stream: the surface is flat ahead of the grid
                double t[4], w[4], tj[3], wj[3];
                t[0] = 0.0;
                Vec2 es;
                {
                    const Vec3 a = C[k] - C[id(std::max(i-1, 0), j)], c = C[id(std::min(i+1, nx-1), j)] - C[k];
                    es = Vec2((a + c)(0), (a + c)(1)).normalized();
                }
                for(int m=1; m<4; ++m)
                {
                    const int p = i - m;
                    const double dl = p >= 0 ? Vec2((C[id(p+1,j)] - C[id(p,j)]).head<2>()).norm() : dx;
                    t[m] = t[m-1] - dl;
                }
                weights(t, 4, w);
                const int J[3] = {j, j==0 ? 1 : j-1, j==0 ? 2 : (j==ny-1 ? j-2 : j+1)};
                int K[3] = {id(i,J[0]), id(i,J[1]), id(i,J[2])};
                if(nt > 0 && j==0 && i >= it0) K[1] = it_(i,nt-1), K[2] = id(i,1);
                for(int m=0; m<3; ++m) tj[m] = C[K[m]](1);
                weights(tj, 3, wj);
                const double al = V0[k](0)/es(0), be = V0[k](1) - al*es(1);
                for(int m=0; m<4; ++m)
                    if(i - m >= 0) put(id(i-m, j), al*w[m], w[m]/es(0), 0.0);
                for(int m=0; m<3; ++m) put(K[m], be*wj[m], -es(1)/es(0)*wj[m], wj[m]);
            }
        // behind the transom: the differences along the rows end at its edge, where the surface has the height of the edge (no pressure)
        for(int j=0; j<nt; ++j)
            for(int i=it0; i<nx; ++i)
            {
                const int k = it_(i, j);
                stencil &S = st[k];
                auto put = [&](int m, double cd, double cx, double cy) {S.k[S.n] = m; S.d[S.n] = cd; S.x[S.n] = cx; S.y[S.n] = cy; ++S.n;};
                double t[4] = {0.0, 0.0, 0.0, 0.0}, w[4], tj[3], wj[3];
                const int up = std::min(3, i - it0 + 1);
                for(int m=1; m<=up; ++m) t[m] = (i - m >= it0 ? C[it_(i-m,j)](0) : xt_) - C[k](0);
                weights(t, up + 1, w);
                const double al = V0[k](0), be = V0[k](1);
                for(int m=0; m<=up; ++m)
                    if(i - m >= it0) put(it_(i-m,j), al*w[m], w[m], 0.0);
                    else
                    {
                        S.z = edge_height(hs_, ht_, C[k](1));
                        S.dz = al*w[m];
                        S.xz = w[m];
                    }
                const int K[3] = {k, j==0 ? k : it_(i,j-1), j==nt-1 ? id(i,0) : it_(i,j+1)};
                for(int m=0; m<3; ++m) tj[m] = C[K[m]](1);
                if(j==0) tj[1] = -tj[0];             // the point beyond the centre plane
                weights(tj, 3, wj);
                for(int m=0; m<3; ++m) put(K[m], be*wj[m], 0.0, wj[m]);
            }
        std::vector<Vec2> dH(nF, Vec2::Zero());
        for(int k=0; k<nF; ++k)
        {
            for(int m=0; m<st[k].n; ++m) dH[k] += H[st[k].k[m]]*Vec2(st[k].x[m], st[k].y[m]);
            dH[k](0) += st[k].z*st[k].xz;
        }
        // V0 . V of the sources at the points of the surface
        MatX T(nF, N);
#pragma omp parallel for schedule(static)
        for(int k=0; k<nF; ++k)
            T.row(k) = V0[k](0)*GX.row(nH+k) + V0[k](1)*GY.row(nH+k) + V0[k](2)*GZ.row(nH+k);
#pragma omp parallel for schedule(static)
        for(int k=0; k<nF; ++k)
        {
            if(!(fs[k] > 0.0)) {A.row(nH+k) = -GZ.row(nH+k); b(nH+k) = 0.0; continue;}
            A.row(nH+k) = dH[k](0)*GX.row(nH+k) + dH[k](1)*GY.row(nH+k) - GZ.row(nH+k);
            double c = (U + V0[k](0))*dH[k](0) + V0[k](1)*dH[k](1) - st[k].dz*st[k].z;
            for(int m=0; m<st[k].n; ++m)
            {
                const int p = st[k].k[m];
                A.row(nH+k) -= (st[k].d[m]/g)*T.row(p);
                c -= st[k].d[m]*(U*U + V0[p].squaredNorm() + 2.0*U*V0[p](0))/(2.0*g);
            }
            b(nH+k) = c;
            if(fs[k] < 1.0)
            {
                A.row(nH+k) = fs[k]*A.row(nH+k) - (1.0 - fs[k])*GZ.row(nH+k);
                b(nH+k) *= fs[k];
            }
        }
        // the first solution by the LU of the matrix, the next ones by GMRES with that LU as long as it is a good one
        VecX sg;
        bool solved = false;
        if(lu_n == N)
        {
            const cplx_operator Aop = [&](const Eigen::VectorXcd &x, Eigen::VectorXcd &y) {const VecX xr = x.real(); y = (A*xr).cast<cplx>();};
            const cplx_operator Pop = [&](const Eigen::VectorXcd &x, Eigen::VectorXcd &y) {const VecX xr = x.real(); y = lu.solve(xr).eval().cast<cplx>();};
            Eigen::VectorXcd x;
            const gmres_result gr = gmres(Aop, Pop, b.cast<cplx>(), x, 1.0e-9, 40, 40);
            solved = gr.converged;
            if(solved) sg = x.real();
        }
        if(!solved)
        {
            lu.compute(A);
            lu_n = N;
            sg = lu.solve(b);
        }
        if(!sg.allFinite()) throw diverged("resistance (nonlinear): the linear system has no solution");
        VecX vx = GX*sg, vy = GY*sg, vz = GZ*sg;
        vx.array() -= U;
        // the residuals on the surface where this solution was made
        double ek = 0.0, ed = 0.0, dz = 0.0;
        std::vector<double> Hn(nF);
        for(int k=0; k<nF; ++k)
        {
            const Vec3 v(vx(nH+k), vy(nH+k), vz(nH+k));
            Hn[k] = (U*U - v.squaredNorm())/(2.0*g);
            if(fs[k] < 1.0) {Hn[k] *= fs[k]; V0[k] = v; continue;}
            ek = std::max(ek, std::fabs(v(0)*dH[k](0) + v(1)*dH[k](1) - v(2))/U);
            ed = std::max(ed, std::fabs(Hn[k] - H[k])*2.0*g/(U*U));
            dz = std::max(dz, std::fabs(Hn[k]));
            V0[k] = v;
        }
        // no water rises higher than the stagnation height: four times of it is no wave any more
        if(!(dz < 2.0*U*U/g))
            throw diverged("resistance (nonlinear): U " + std::to_string(U) + " m/s: the iteration diverges (step " + std::to_string(it) + ")");
        // the loads on the hull up to this surface
        double R = 0.0, Fz = 0.0, My = 0.0, Aw = 0.0, Sx = 0.0, Ixx = 0.0, S = 0.0;
        for(int i=0; i<nH; ++i)
        {
            const panel &h = hull[i];
            const double p = 0.5*rho*(U*U - vx(i)*vx(i) - vy(i)*vy(i) - vz(i)*vz(i)) - rho*g*h.c(2), a = 2.0*h.area;
            R += p*h.n(0)*a;
            Fz -= p*h.n(2)*a;
            My -= p*(h.c(2)*h.n(0) - h.c(0)*h.n(2))*a;
            Aw -= h.n(2)*a; Sx -= h.c(0)*h.n(2)*a; Ixx -= h.c(0)*h.c(0)*h.n(2)*a;
            S += a;
        }
        r.nl_R = R - Rdb;
        r.nl_S = S;
        r.nl_iterations = it;
        r.nl_kin = ek;
        r.nl_dyn = ed;
        r.nl_hull = nH;
        r.nl_fs = nF;
        // sinkage and trim: with running_trim those of the iteration, else the estimate at the fixed position
        const double fz = Fz - W_, my = My + W_*(xg_*std::cos(th) + zg_*std::sin(th)), det = Aw*Ixx - Sx*Sx;
        const double ds = det > 0.0 ? (Ixx*fz + Sx*my)/(rho*g*det) : 0.0, dt = det > 0.0 ? (Sx*fz + Aw*my)/(rho*g*det) : 0.0;
        r.nl_sinkage = s + (o_.running_trim ? 0.0 : ds);
        r.nl_trim = -(th + (o_.running_trim ? 0.0 : dt))*180.0/M_PI;
        const bool moved = o_.running_trim && (std::fabs(ds) > o_.trim_tol*L_ || std::fabs(dt)*0.5 > o_.trim_tol);
        if(o_.verbose)
            std::printf("resistance (nonlinear): %2d: residuals kinematic %.2e, dynamic %.2e; highest %.4g m, Cw %.4e%s%s\n", it, ek, ed, dz,
                        r.cw(r.nl_R, rho), solved ? "" : " (LU)", o_.running_trim ? (", sinkage " + std::to_string(s) + " m, trim " + std::to_string(-th*180.0/M_PI) + " deg").c_str() : "");
        r.nl_converged = ek < o_.nl_tol && ed < 2.0*o_.nl_tol && !moved;
        if(r.nl_converged || it == std::max(o_.nl_iter, 1)) break;
        // the next surface, the hull moved and cut at it
        // with a transom the first steps are smaller, as long as the waterline still moves far along the flat counter
        const double step = dry_ ? relax*std::clamp(0.1/std::max(ek, ed), 0.25, 1.0) : relax;
        for(int k=0; k<nF; ++k) H[k] += step*(Hn[k] - H[k]);
        if(o_.running_trim && it > 2) {s += 0.8*ds; th += 0.8*dt;}
        along();
        for(const auto &p : wave)
            if(p.first > wl.front().first && p.first < wl.back().first && p.second > top_ + s)
                throw diverged("resistance (nonlinear): the wave along the side (" + std::to_string(p.second) + " m) is higher than the freeboard of the mesh ("
                                         + std::to_string(top_ + s) + " m)");
        // the flat counter ahead of a transom turns small changes of the wave into large ones of its waterline: the mean of two steps
        if(dry_)
        {
            const auto w1 = wave;
            for(size_t k=0; k<wave.size() && k<wave0.size(); ++k) wave[k].second = 0.5*(w1[k].second + wave0[k].second);
            wave0 = wave;
        }
        wet(s, th, [&](double x) {return interpolate(wave, x);});
        hs_ = s; ht_ = th;
        if(we.empty() || hull.empty()) throw diverged("resistance (nonlinear): the hull has left the water (step " + std::to_string(it) + ")");
        if(water.h > 0.0 && !(keel() > -water.h))
            throw diverged("resistance (nonlinear): U " + std::to_string(U) + " m/s: the hull touches the bed (step " + std::to_string(it) + ", sinkage " + std::to_string(s) + " m, trim "
                                     + std::to_string(-th*180.0/M_PI) + " deg)");
        wl = line(we);
        grid();
    }
    along();
    if(dry_)
    {
        const double e0 = edge_height(hs_, ht_, 0.0), ze = interpolate(wave, xt_);
        r.nl_transom = ze > e0 ? wl.front().second : 0.0;
        if(o_.verbose)
            std::printf("resistance (nonlinear): transom at x %.4g m, its edge %.4g m %s the still water at the centre: %s\n", xt_, std::fabs(e0), e0 < 0.0 ? "below" : "above",
                        ze > e0 ? ("the water leaves it over a half breadth of " + std::to_string(wl.front().second) + " m").c_str()
                                : "the water does not reach it, take the result with care");
    }
    profile.clear();
    for(const auto &p : wave) if(p.first >= wl.front().first && p.first <= wl.back().first) profile.push_back(p);
    surface.clear();
    for(int k=0; k<nF; ++k) if(!(fs[k] < 1.0)) surface.push_back(C[k]);
    if(o_.verbose)
        std::printf("resistance (nonlinear): U %.4g m/s, Fr %.3f, %d hull + %d free-surface panels (half; %d x %d, dx %.3g m), %d iterations, %.1f s%s\n",
                    U, r.Fr, r.nl_hull, nF, nx, ny, dx, r.nl_iterations, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(),
                    r.nl_converged ? "" : ": NOT converged");
}

}
