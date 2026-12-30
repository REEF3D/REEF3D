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
#include"coral/aero/coral_lifting.h"
#include"coral/core/coral_model.h"
#include<Eigen/Dense>
#include<algorithm>
#include<cmath>
#include<fstream>
#include<iostream>
#include<numeric>
#include<sstream>
#include<stdexcept>

namespace coral
{

namespace
{
    const double deg = M_PI/180.0;

    double interp(const std::vector<double> &x, const std::vector<double> &y, double a)
    {
        const int n = (int)x.size();
        if(n==0) return 0.0;
        if(a <= x.front() || n==1) return y.front();
        if(a >= x.back()) return y.back();
        const int k = (int)(std::upper_bound(x.begin(), x.end(), a) - x.begin()) - 1;
        return y[k] + (a - x[k])/(x[k+1] - x[k])*(y[k+1] - y[k]);
    }

    // rotation of v about the unit vector e by the angle a
    Vec3 turn(const Vec3 &v, const Vec3 &e, double a)
    {
        return v*std::cos(a) + e.cross(v)*std::sin(a) + e*e.dot(v)*(1.0 - std::cos(a));
    }

    // 4 pi times the velocity of a leg of unit circulation from a to infinity along the unit vector u
    Vec3 leg(const Vec3 &p, const Vec3 &a, const Vec3 &u, double core2)
    {
        const Vec3 r = p - a;
        const double R = r.norm(), x = u.dot(r);
        const Vec3 c = u.cross(r);
        const double h2 = c.squaredNorm();
        // R (R - x) = R h^2/(R + x): without cancellation downstream; the core smooth in x across the start of the leg
        const double d = x > 0.0 ? R*(h2 + core2)/(R + x) : R*(R - x) + (R > 0.0 ? core2*(R - 2.0*x)/(R - x) : core2);
        return d > 1.0e-14 ? Vec3(c/d) : Vec3(Vec3::Zero());
    }

    // the velocity at p of an endless straight vortex of unit circulation along a to b
    Vec3 bound_2d(const Vec3 &p, const Vec3 &a, const Vec3 &b)
    {
        const Vec3 l = b - a;
        const double L = l.norm();
        if(L <= 0.0) return Vec3::Zero();
        const Vec3 c = (l/L).cross(p - a);
        const double h2 = c.squaredNorm();
        return h2 > 1.0e-18*L*L ? Vec3(c/(2.0*M_PI*h2)) : Vec3(Vec3::Zero());
    }

    // 1 up to a0 deg of incidence, 0 from a1 on
    double fade(double a, double a0, double a1)
    {
        const double x = std::fabs(wrap_angle(a))/deg;
        return x <= a0 ? 1.0 : (x >= a1 ? 0.0 : 0.5*(1.0 + std::cos(M_PI*(x - a0)/(a1 - a0))));
    }
    // the part of the section's circulation that the vortices carry (none in deep stall and in reversed flow)
    double lifting_part(double a) {return fade(a, 30.0, 55.0);}

    // the speed the section sees, over that of the undisturbed flow: as it is up to 1.5, never above 2. The circulation
    // grows with the speed and the speed with the circulation: without a bound a short element can feed itself
    double bounded(double x) {return x <= 1.5 ? x : 1.5 + 0.5*std::tanh((x - 1.5)/0.5);}
    double bounded_slope(double x)
    {
        if(x <= 1.5) return 1.0;
        const double y = std::tanh((x - 1.5)/0.5);
        return 1.0 - y*y;
    }

    double heading(const rigid_body &b) {return std::atan2(b.R(1,0), b.R(0,0));}
}

// ---- sections

bool lifting_section::read_rotor(const std::string &file, lifting_section &s, std::string &msg)
{
    std::ifstream in(file);
    if(!in) {msg = "cannot open '" + file + "'"; return false;}
    s.rotor = true;
    s.k.clear(); s.kl.clear(); s.kd.clear(); s.kp.clear();
    std::string raw;
    int ln = 0;
    while(std::getline(in, raw))
    {
        ++ln;
        for(const char c : {'!', '#'})
        {
            const size_t h = raw.find(c);
            if(h != std::string::npos) raw = raw.substr(0, h);
        }
        std::istringstream ws(raw);
        std::vector<double> v;
        std::string w;
        while(ws >> w)
        {
            try {size_t n; v.push_back(std::stod(w, &n)); if(n != w.size()) throw 0;}
            catch(...) {msg = file + ", line " + std::to_string(ln) + ": '" + w + "' is not a number"; return false;}
        }
        if(v.empty()) continue;
        if(v.size() < 3 || (!s.k.empty() && v[0] <= s.k.back()))
        {
            msg = file + ", line " + std::to_string(ln) + ": rows k cl cd [cp], k increasing";
            return false;
        }
        s.k.push_back(v[0]); s.kl.push_back(v[1]); s.kd.push_back(v[2]); s.kp.push_back(v.size() > 3 ? v[3] : 0.0);
    }
    if(s.k.size() < 2) {msg = file + ": needs at least two rows k cl cd [cp]"; return false;}
    return true;
}

airfoil_coef lifting_section::coef(double x, double re) const
{
    if(rotor)
        return airfoil_coef{interp(k, kl, x), interp(k, kd, x), interp(k, kp, x)};
    if(belly != 0.0)
    {
        airfoil_coef c = af.coefficients(belly*x, re);
        c.cl *= belly;
        c.cm *= belly;
        return c;
    }
    if(!flip)
        return af.coefficients(x, re);
    airfoil_coef c = af.coefficients(std::fabs(x), re);
    // the camber goes over to the other side within +-2 deg
    const double f = std::clamp(x/(2.0*deg), -1.0, 1.0);
    c.cl *= f;
    c.cm *= f;
    return c;
}

lifting_section lifting_section::frictionless()
{
    lifting_section s;
    s.name = "frictionless";
    s.thin = s.flip = true;
    for(int k=0; k<=8; ++k)
    {
        const double m = 0.05*k;
        polar_table p;
        for(int a=-180; a<=180; a+=2)
        {
            p.alpha.push_back(a*deg);
            p.cl.push_back(2.0*M_PI*std::sin(a*deg + 2.0*m));
            p.cd.push_back(0.0);
        }
        airfoil f;
        f.tables.push_back(p);
        s.family.push_back({m, f});
    }
    s.af = s.family.front().second;
    return s;
}

lifting_section lifting_section::with_camber(double m) const
{
    lifting_section o = *this;
    o.family.clear();
    if(family.empty()) return o;
    size_t i = 0;
    while(i+2 < family.size() && m > family[i+1].first) ++i;
    if(family.size()==1 || m <= family.front().first) {o.af = family.front().second; return o;}
    if(m >= family.back().first) {o.af = family.back().second; return o;}
    const double w = (m - family[i].first)/(family[i+1].first - family[i].first);
    const airfoil &a = family[i].second, &b = family[i+1].second;
    const polar_table &p = a.tables.front(), &q = b.tables.front();
    polar_table r;
    r.re = p.re;
    r.alpha = p.alpha;
    r.alpha.insert(r.alpha.end(), q.alpha.begin(), q.alpha.end());
    std::sort(r.alpha.begin(), r.alpha.end());
    r.alpha.erase(std::unique(r.alpha.begin(), r.alpha.end(), [](double x, double y) {return y - x < 1.0e-9;}), r.alpha.end());
    const bool cm = p.cm.size()==p.alpha.size() && q.cm.size()==q.alpha.size();
    for(double x : r.alpha)
    {
        const airfoil_coef c = a.table_coefficients(0, x), d = b.table_coefficients(0, x);
        r.cl.push_back((1.0 - w)*c.cl + w*d.cl);
        r.cd.push_back((1.0 - w)*c.cd + w*d.cd);
        if(cm) r.cm.push_back((1.0 - w)*c.cm + w*d.cm);
    }
    o.af = airfoil();
    o.af.name = a.name;
    o.af.tables.push_back(r);
    return o;
}

double lifting_section::complete()
{
    double end = 0.0;
    for(polar_table &p : af.tables)
    {
        const size_t n = p.alpha.size();
        if(n < 2) continue;
        const bool cm = p.cm.size()==n;
        // the plate: the normal force 2 sin a, its centre from the quarter chord at 0 to the middle at 90 deg
        auto plate = [&](double a, double *c)
        {
            const double cn = 2.0*std::sin(a);
            c[0] = cn*std::cos(a);
            c[1] = cn*std::sin(a);
            c[2] = -0.25*std::fabs(a)/(0.5*M_PI)*cn;
        };
        for(int side=1; side>=-1; side-=2)
        {
            const size_t i = side > 0 ? n - 1 : 0;
            const double a1 = side > 0 ? p.alpha.back() : p.alpha.front();
            if(side*a1 >= M_PI - 1.0e-6) continue;
            end = end > 0.0 ? std::min(end, std::fabs(a1)) : std::fabs(a1);
            double c1[3];
            plate(a1, c1);
            const size_t i1 = side > 0 ? i : 0;
            const double d0 = p.cl[i1] - c1[0], d1 = p.cd[i1] - c1[1], d2 = cm ? p.cm[i1] - c1[2] : 0.0;
            for(int q=1; ; ++q)
            {
                double a = a1 + side*q*2.0*deg;
                const bool last = side*a >= M_PI - 0.5*deg;
                if(last) a = side*M_PI;
                double c[3];
                plate(a, c);
                const double w = std::exp(-std::fabs(a - a1)/(10.0*deg));
                const double x0 = c[0] + w*d0, x1 = std::max(c[1] + w*d1, 0.0), x2 = c[2] + w*d2;
                if(side > 0) {p.alpha.push_back(a); p.cl.push_back(x0); p.cd.push_back(x1); if(cm) p.cm.push_back(x2);}
                else
                {
                    p.alpha.insert(p.alpha.begin(), a);
                    p.cl.insert(p.cl.begin(), x0);
                    p.cd.insert(p.cd.begin(), x1);
                    if(cm) p.cm.insert(p.cm.begin(), x2);
                }
                if(last) break;
            }
        }
    }
    return end;
}

void lifting_section::find_stall()
{
    a_min = -M_PI; a_max = M_PI;
    if(rotor || af.tables.empty()) return;
    double cp = -1.0e30, cm = 1.0e30;
    const double re = af.tables.back().re;
    for(double a=0.0; a<=35.0*deg; a+=0.1*deg)
    {
        const double p = coef(a, re).cl, n = coef(-a, re).cl;
        if(p > cp + 1.0e-9) {cp = p; a_max = a;}
        if(n < cm - 1.0e-9) {cm = n; a_min = -a;}
    }
}

double lifting_surface::mean_chord() const
{
    double A = 0.0;
    for(size_t i=0; i+1<eta.size(); ++i)
        A += 0.5*(chord[i] + chord[i+1])*(eta[i+1] - eta[i]);
    return A;
}

// ---- vortices

Vec3 horseshoe_velocity(const Vec3 &p, const Vec3 &a, const Vec3 &b, const Vec3 &ua, const Vec3 &ub, double core, double core_bound,
                        double wa, double wb)
{
    const double c2 = core*core, b2 = core_bound*core_bound;
    Vec3 v = wb*leg(p, b, ub, c2) - wa*leg(p, a, ua, c2);
    const Vec3 r1 = p - a, r2 = p - b;
    const double R1 = r1.norm(), R2 = r2.norm(), L2 = (b - a).squaredNorm();
    const Vec3 c = r1.cross(r2);
    // (R1 + R2)/(R1 R2 (R1 R2 + r1.r2)) c = (R1 + R2)(R1 R2 - r1.r2)/(R1 R2 |c|^2) c, |c| = L h
    const double h2L2 = c.squaredNorm() + b2*L2;
    // on the line of the bound part its velocity is zero, not the round-off of c/|c|^2 (the points of the own surface)
    if(R1 > 0.0 && R2 > 0.0 && c.squaredNorm() > 1.0e-18*L2*(R1 + R2)*(R1 + R2))
        v += c*((R1 + R2)*(R1*R2 - r1.dot(r2))/(R1*R2*h2L2));
    return v/(4.0*M_PI);
}

Vec3 vortex_leg_velocity(const Vec3 &p, const Vec3 &a, const Vec3 &u)
{
    return leg(p, a, u, 0.0)/(4.0*M_PI);
}

Vec3 vortex_segment_velocity(const Vec3 &p, const Vec3 &a, const Vec3 &b)
{
    const Vec3 r1 = p - a, r2 = p - b, c = r1.cross(r2);
    const double R1 = r1.norm(), R2 = r2.norm(), h2 = c.squaredNorm();
    if(!(R1 > 0.0 && R2 > 0.0 && h2 > 1.0e-18*(b - a).squaredNorm()*(R1 + R2)*(R1 + R2))) return Vec3::Zero();
    return c*((R1 + R2)*(R1*R2 - r1.dot(r2))/(4.0*M_PI*R1*R2*h2));
}

// (in a flow along the span the legs of an element would lie on its neighbours)
Vec3 lifting_leg(const Vec3 &u, const Vec3 &s, bool level, const Vec3 &x)
{
    const double c = std::cos(30.0*deg);
    if(std::fabs(u.dot(s)) <= c) return u;
    Vec3 e = s;
    if(level) e.z() = 0.0;
    const double L = e.norm(), a = c/L;                 // L >= |u.s| > c
    e /= L;
    Vec3 n = u - u.dot(e)*e;
    if(n.norm() < 1.0e-9)
    {
        n = level ? Vec3(-e.y(), e.x(), 0.0) : Vec3(x - x.dot(e)*e);
        if(n.dot(x) < 0.0) n = -n;
    }
    return (u.dot(e) < 0.0 ? -a : a)*e + std::sqrt(std::max(0.0, 1.0 - a*a))*n.normalized();
}

// ---- the system

lifting_system::lifting_system(std::shared_ptr<const wind_inflow> f, double rho, image_plane pl, double zp, const std::string &name)
    : flow_(std::move(f)), rho_(rho), plane_(pl), zp_(zp), name_(name)
{
}

// the geometry of a surface from its data
void lifting_system::build(const model &m, surf &s) const
{
    lifting_surface &d = s.d;
    sail_cloth fine;
    if(!d.shape.empty())
    {
        // a soft sail: its planform from the shape, in planes across the quarter-chord line
        if(d.section.rotor || d.section.whole) throw std::runtime_error("a shape is for a sail with a polar of its sections");
        if(d.panels < 2) throw std::runtime_error("panels must be at least 2");
        sail_axis(d.shape, d.pivot, d.root, d.tip);
        const int K = 80;
        d.eta.clear(); d.chord.clear(); d.twist.clear();
        for(int k=0; k<=K; ++k) d.eta.push_back(double(k)/K);
        fine = make_cloth(d.shape, d.root, d.tip, d.eta, d.panels, (bool)s.flex);
        const Vec3 e0 = (d.tip - d.root).normalized(), e = e0.z() < -1.0e-9 ? Vec3(-e0) : e0;
        Vec3 x = m.body(d.body).R.col(0);
        x = (x - x.dot(e)*e).normalized();
        double last = 0.0;
        for(int k=0; k<=K; ++k)
        {
            Vec3 c = fine.chord[k*(d.panels+1)] - fine.chord[k*(d.panels+1) + d.panels];      // forward
            c -= c.dot(e)*e;
            const double L = c.norm();
            if(L > 1.0e-6*(d.tip - d.root).norm()) last = std::atan2(e.cross(x).dot(c), x.dot(c));
            d.chord.push_back(L);
            d.twist.push_back(last);
        }
    }
    const Vec3 L = d.tip - d.root;
    const double len = L.norm();
    if(!(len > 0.0)) throw std::runtime_error("the root and the tip are the same point");
    if(d.n < 1) throw std::runtime_error("elements must be at least 1");
    if(d.eta.size() < 2 || d.eta.size() != d.chord.size() || d.eta.size() != d.twist.size())
        throw std::runtime_error("the planform needs a chord and a twist at two stations or more");
    if(d.eta.front() != 0.0 || std::fabs(d.eta.back() - 1.0) > 1.0e-9)
        throw std::runtime_error("the planform's stations must run from 0 to 1");
    for(size_t i=0; i+1<d.eta.size(); ++i)
        if(d.eta[i+1] <= d.eta[i]) throw std::runtime_error("the planform's stations must increase");
    if(!(d.pivot >= 0.0 && d.pivot <= 1.0)) throw std::runtime_error("the pivot is a fraction of the chord, 0 to 1");
    for(double c : d.chord)
        if(c < 0.0) throw std::runtime_error("chords must not be negative");
    if(!(d.mean_chord() > 0.0)) throw std::runtime_error("the surface has no area");
    if(d.section.rotor ? d.section.k.empty() : d.section.af.tables.empty())
        throw std::runtime_error("the section has no coefficients");

    const rigid_body &b = m.body(d.body);
    s.node.clear(); s.mid.clear(); s.c.clear(); s.cn.clear(); s.tw.clear(); s.twn.clear(); s.w.clear(); s.sec.clear();
    s.area = s.tw0 = 0.0;
    const Vec3 e = L/len;
    s.sgn = e.z() < -1.0e-9 ? -1.0 : 1.0;
    s.s = b.R.transpose()*(s.sgn*e);
    Vec3 x = Vec3::UnitX() - s.s.x()*s.s;       // the body's forward direction, normal to the span
    if(x.norm() < 1.0e-3) throw std::runtime_error("the span is parallel to the body's x axis");
    s.x0 = x.normalized();
    const Vec3 r = b.to_body(d.root), l = b.R.transpose()*L;
    auto eta = [&](double q) {return 0.5*(1.0 - std::cos(M_PI*q/d.n));};
    s.centre = Vec3::Zero();
    for(int k=0; k<=d.n; ++k)
    {
        s.node.push_back(r + eta(k)*l);
        s.cn.push_back(interp(d.eta, d.chord, eta(k)));
        s.twn.push_back(interp(d.eta, d.twist, eta(k)));
    }
    for(int k=0; k<d.n; ++k)
    {
        const double q = eta(k + 0.5), w = (eta(k + 1) - eta(k))*len, c = interp(d.eta, d.chord, q);
        s.mid.push_back(r + q*l);
        s.c.push_back(c);
        s.tw.push_back(interp(d.eta, d.twist, q));
        s.w.push_back(w);
        s.area += c*w;
        s.centre += c*w*s.mid.back();
    }
    s.centre /= s.area;
    if(!d.shape.empty())
    {
        std::vector<double> en, em;
        for(int k=0; k<=d.n; ++k) en.push_back(eta(k));
        for(int k=0; k<d.n; ++k) em.push_back(eta(k + 0.5));
        s.cloth = make_cloth(d.shape, d.root, d.tip, en, d.panels, (bool)s.flex);
        for(int k=0; k<=d.n; ++k)
            for(int j=0; j<=d.panels; ++j)
            {
                Vec3 &p = s.cloth.chord[k*(d.panels+1) + j], &h = s.cloth.camber[k*(d.panels+1) + j];
                p = b.to_body(p) - s.node[k];
                h = b.R.transpose()*h;
            }
        // its mean angle and the side it is made for
        for(int k=0; k<d.n; ++k) s.tw0 += s.c[k]*s.w[k]/s.area*s.tw[k];
        double h = 0.0;
        for(size_t k=0; k<s.cloth.eta.size(); ++k) h += s.cloth.depth[k];
        s.made = h >= 0.0 ? 1.0 : -1.0;
        s.cloth.depth.clear();
        for(double q : em) s.cloth.depth.push_back(interp(d.eta, fine.depth, q));
        if(!d.section.family.empty())
            for(double h : s.cloth.depth)
            {
                s.sec.push_back(d.section.with_camber(std::fabs(h)));
                if(s.flex) {s.sec.back().flip = false; s.sec.back().belly = h >= 0.0 ? 1.0 : -1.0;}
                s.sec.back().find_stall();
            }
    }
    s.d.section.find_stall();
}

void lifting_system::add(const model &m, const lifting_surface &d)
{
    surf s;
    s.d = d;
    s.i0 = n_;
    build(m, s);
    n_ += d.n;
    sf_.push_back(std::move(s));
    started_ = false;
    const lifting_control &c = d.control;
    u_.push_back(c.kind==lifting_control::fixed ? c.value : (c.kind==lifting_control::table && !c.v.empty() ? c.v.front() : 0.0));
    integ_.push_back(0.0);
    gam_ = VecX::Zero(n_);
    drop_.assign(n_, 0.0);
    wake_.assign(n_, 1.0);
    inc_.assign(n_, 0.0);
    lag_.assign(n_, 0.0);
    def_.assign(n_, Vec3::Zero());
}

bool lifting_system::any_flexible() const
{
    for(const surf &s : sf_) if(s.flex) return true;
    return false;
}

void lifting_system::follow(const model &m)
{
    for(surf &s : sf_)
    {
        if(!s.flex) continue;
        sail_sections x, v;
        s.flex->rows(m, x, v);
        s.d.shape = x;
        try {build(m, s);}
        catch(const std::runtime_error &e)
        {throw std::runtime_error("sail " + s.d.name + ": its cloth has folded over (" + e.what() + "); is the sail held, its body too?");}
        s.last = x;
        // the velocity of the cloth relative to the body, along the chord by the points' place between luff and leech
        const rigid_body &b = m.body(s.d.body);
        const int nc = s.d.panels, n = s.d.n;
        std::vector<double> u, eta;
        for(int j=0; j<=nc; ++j) u.push_back(double(j)/nc);
        for(int k=0; k<=n; ++k) eta.push_back(0.5*(1.0 - std::cos(M_PI*k/n)));
        const std::vector<double> e = sail_stations(x);
        std::vector<std::vector<Vec3>> w(x.size(), std::vector<Vec3>(nc+1));
        for(size_t i=0; i<x.size(); ++i)
        {
            const size_t N = x[i].size();
            const Vec3 c = x[i].back() - x[i].front();
            std::vector<double> q;
            for(size_t j=0; j<N; ++j) q.push_back(c.norm() > 0.0 ? (x[i][j] - x[i].front()).dot(c)/c.squaredNorm() : double(j)/(N-1));
            for(int d=0; d<3; ++d)
            {
                std::vector<double> y;
                for(size_t j=0; j<N; ++j) y.push_back((v[i][j] - b.point_velocity(b.to_body(x[i][j])))(d));
                for(int j=0; j<=nc; ++j) w[i][j](d) = interp(q, y, u[j]);
            }
        }
        s.vel.assign((n+1)*(nc+1), Vec3::Zero());
        for(int j=0; j<=nc; ++j)
            for(int d=0; d<3; ++d)
            {
                std::vector<double> y;
                for(size_t i=0; i<x.size(); ++i) y.push_back(w[i][j](d));
                const std::vector<double> r = span_spline(e, y, eta);
                for(int k=0; k<=n; ++k) s.vel[k*(nc+1) + j](d) = r[k];
            }
        s.vq.assign(n, Vec3::Zero());
        const double q = 0.75*nc;
        const int j = std::min((int)q, nc-1);
        for(int k=0; k<n; ++k)
            for(int i=0; i<2; ++i)
                s.vq[k] += 0.5*((1.0 - q + j)*s.vel[(k+i)*(nc+1) + j] + (q - j)*s.vel[(k+i)*(nc+1) + j+1]);
    }
}

void lifting_system::blow(const model &m, double t, const result &r, bool steady)
{
    bool friction = true;
    for(const surf &s : sf_) friction = friction && !s.d.section.thin;
    std::vector<sail_sheet> o;
    pressures(m, t, r, o, friction);
    for(const sail_sheet &q : o)
        if(sf_[q.surface].flex) sf_[q.surface].flex->set_air(m, t, rho_, q, r.s[q.surface].U, steady);
}

bool lifting_system::static_refresh(const model &m, double)
{
    // the cloth has moved from the shape whose pressure it is under
    double d = 0.0;
    for(const surf &s : sf_)
    {
        if(!s.flex) continue;
        sail_sections x, v;
        s.flex->rows(m, x, v);
        for(size_t i=0; i<x.size(); ++i)
            for(size_t j=0; j<x[i].size(); ++j) d = std::max(d, (x[i][j] - s.last[i][j]).norm()/s.d.mean_chord());
    }
    return d > 1.0e-5;
}

void lifting_system::coupled_bodies(std::vector<int> &b) const
{
    if(std::all_of(sf_.begin(), sf_.end(), [](const surf &s) {return (bool)s.flex;})) return;
    for(const surf &s : sf_)
        if(s.d.body >= 0 && std::find(b.begin(), b.end(), s.d.body)==b.end())
            b.push_back(s.d.body);
}

Vec3 lifting_system::chord_dir(const surf &s, const Mat3 &R, double a) const
{
    return R*turn(s.x0, s.s, a);
}

// the quarter-chord point (body frame) of the axis point p at the angle a: the section turns about its pivot
Vec3 lifting_system::quarter(const surf &s, const Vec3 &p, double c, double a) const
{
    return s.d.pivot==0.25 || s.d.section.rotor ? p : Vec3(p + (s.d.pivot - 0.25)*c*turn(s.x0, s.s, a));
}

// the control's value after dt (dt < 0: at once, without the rate)
double lifting_system::target(const model &m, const surf &s, int i, double t, double dt) const
{
    const lifting_control &c = s.d.control;
    if(c.kind==lifting_control::table)
        return interp(c.t, c.v, t);
    if(c.kind==lifting_control::fixed)
        return c.value;
    const rigid_body &b = m.body(s.d.body);
    double u = 0.0;
    if(c.kind==lifting_control::helm)
    {
        const double e = wrap_angle(heading(b) - c.value);
        u = c.Kp*e + c.Kd*b.omega_global().z() + c.Ki*integ_[i];
    }
    else
    {
        // the undisturbed flow at the area centre, normal to the span
        const Vec3 sp = b.R*s.s;
        Vec3 V = flow_->velocity(b.point(s.centre), t) - b.point_velocity(s.centre);
        V -= V.dot(sp)*sp;
        const double U = V.norm();
        if(U < 1.0e-6)
            return u_[i];
        const double drive = sp.cross(V).dot(b.R*s.x0) >= 0.0 ? 1.0 : -1.0;
        if(c.kind==lifting_control::spin)
            u = -drive*c.value*U/(0.5*s.d.mean_chord());
        else
        {
            const Vec3 xc = -(b.R*s.x0), yc = sp.cross(xc);
            u = wrap_angle(std::atan2(V.dot(yc), V.dot(xc)) - drive*c.value - s.side*s.tw0);      // (a sail by its shape: its mean chord)
        }
    }
    if(c.limit > 0.0)
        u = std::clamp(u, -c.limit, c.limit);
    if(c.rate > 0.0 && dt >= 0.0)
    {
        const bool angle = c.kind==lifting_control::incidence && c.limit <= 0.0;
        const double d = angle ? wrap_angle(u - u_[i]) : u - u_[i];
        u = u_[i] + std::clamp(d, -c.rate*dt, c.rate*dt);
        if(angle) u = wrap_angle(u);
    }
    return u;
}

// a soft sail by its shape that changes sides with the tack: on the other one it is the mirror image, with twist and sheet angle,
// from an apparent wind on that side by more than da on
void lifting_system::tack(const model &m, surf &s, int i, double t, double da)
{
    if(s.d.shape.empty() || !s.d.section.flip || s.flex) return;
    const rigid_body &b = m.body(s.d.body);
    const Vec3 V = flow_->velocity(b.point(s.centre), t) - b.point_velocity(s.centre);
    const double q = -V.dot(b.R*s.s.cross(s.x0))*s.made*s.side;      // > 0: towards its lee side
    if(q >= -std::sin(da)*V.norm()) return;
    // a trimmed sail keeps its angle and is then turned at its rate; a fixed one swings over at once
    if(s.d.control.kind==lifting_control::incidence) u_[i] = wrap_angle(u_[i] + 2.0*s.side*s.tw0);
    s.side = -s.side;
}

void lifting_system::solve(const model &m, double t, result &r, bool wakes) const
{
    const int N = n_, S = (int)sf_.size();
    r.s.assign(S, surface_result());
    r.F.assign(N, Vec3::Zero());
    r.M.assign(N, Vec3::Zero());
    r.P.assign(N, Vec3::Zero());
    r.alpha.assign(N, 0.0);
    r.drop.assign(N, 0.0);
    r.wake.assign(N, 1.0);
    r.inc.assign(N, 0.0);
    r.lag.assign(N, 0.0);
    r.slow.assign(N, Vec3::Zero());
    r.delay.assign(N, 0.0);
    r.circ.assign(N, 0.0);
    r.speed.assign(N, 0.0);
    r.cm.assign(N, 0.0);
    r.cut.assign(N, 1.0);
    r.has_cm.assign(N, 0);
    r.v.assign(N, result::vortex{Vec3::Zero(), Vec3::Zero(), Vec3::UnitX(), Vec3::UnitX(), 0.0, 0.0, 1.0, 1.0});
    r.gamma = VecX::Zero(N);
    r.plane.assign(S, zp_);
    r.iterations = 0;
    r.residual = 0.0;
    r.converged = true;

    // geometry and undisturbed flow
    struct elem {Vec3 P, Q, a, b, ua, ub, s, xc, yc, V0, V0Q; double c, L, f, omega, rc, rb, ro, wa, wb; int is; bool rotor, whole; const lifting_section *sec; double nu;};
    std::vector<elem> E(N);
    double Vmax = 0.0;
    const bool waves = flow_->kinematics_source();
    // the plane of each surface: in waves it goes up and down with the water at the surface's middle element
    std::vector<double> zp(S, zp_);
    if(waves && plane_ != image_plane::none)
        for(int k=0; k<S; ++k)
        {
            const surf &s = sf_[k];
            const int j = s.d.n/2;
            const double z = flow_->surface_at(this, s.i0 + j, m.body(s.d.body).point(s.mid[j]), t);
            if(std::isfinite(z)) zp[k] += z;
        }
    r.plane = zp;
    double side = 0.0;      // the side of the plane the surfaces are on: that of the largest part of their area; foils in waves: below
    if(plane_ != image_plane::none && !waves)
        for(const surf &s : sf_)
            side += s.area*((m.body(s.d.body).point(s.centre).z() >= zp_) ? 1.0 : -1.0);
    side = (side >= 0.0 && !waves) ? 1.0 : -1.0;
    auto below = [&](const Vec3 &p, int k) {return side*(p.z() - zp[k]);};    // > 0: in the medium
    std::vector<double> u(S), AR(S);
    const bool lagged = started_ && t >= tc_;
    std::vector<Vec3> Fa(N, Vec3::Zero()), Ma(N, Vec3::Zero());
    auto e_rotor = [](const surf &s) {return s.d.section.rotor;};
    for(int k=0; k<S; ++k)
    {
        const surf &s = sf_[k];
        const rigid_body &b = m.body(s.d.body);
        u[k] = control_at(k, t);
        const Vec3 sp = b.R*s.s;
        AR[k] = std::pow(std::accumulate(s.w.begin(), s.w.end(), 0.0), 2)/s.area;
        auto rel = [&](const Vec3 &pb) -> Vec3 {return flow_->velocity(b.point(pb), t) - b.point_velocity(pb);};
        // the waves' orbital velocity (foils) at the elements, at the nodes the mean of the neighbours
        std::vector<Vec3> uw(s.d.n, Vec3::Zero()), duw(s.d.n, Vec3::Zero());
        const double ang = s.d.section.rotor ? 0.0 : u[k];
        Vec3 um = Vec3::Zero();
        if(waves)
            for(int j=0; j<s.d.n; ++j)
            {
                const Vec3 p = b.point(quarter(s, s.mid[j], s.c[j], ang + s.side*s.tw[j]));
                uw[j] = flow_->velocity_at(this, s.i0 + j, p, t, duw[j]) - flow_->velocity(p, t);
                um += s.c[j]*s.w[j]/s.area*uw[j];
            }
        std::vector<Vec3> nd(s.node.size()), ul(s.node.size());
        for(size_t j=0; j<nd.size(); ++j)
        {
            const Vec3 q4 = quarter(s, s.node[j], s.cn[j], ang + s.side*s.twn[j]);
            nd[j] = b.point(q4);
            Vec3 d = rel(q4);
            if(waves) d += 0.5*(uw[j > 0 ? j-1 : 0] + uw[std::min((int)j, s.d.n-1)]);
            if(plane_ != image_plane::none) d.z() = 0.0;
            const double q = d.norm();
            const Vec3 aft = -(b.R*s.x0);
            ul[j] = lifting_leg(q > 1.0e-9 ? Vec3(d/q) : aft, sp, plane_ != image_plane::none && q > 1.0e-9, aft);
        }
        for(int j=0; j<s.d.n; ++j)
        {
            elem &e = E[s.i0 + j];
            e.is = k;
            e.sec = s.sec.empty() ? &s.d.section : &s.sec[j];
            e.rotor = s.d.section.rotor;
            e.whole = s.d.section.whole;
            e.nu = s.d.nu;
            e.P = b.point(quarter(s, s.mid[j], s.c[j], ang + s.side*s.tw[j]));
            e.s = sp;
            e.c = s.c[j];
            e.L = s.w[j];
            e.rb = 0.1*s.d.mean_chord();
            e.rc = std::max(e.rb, *std::max_element(s.w.begin(), s.w.end()));
            // at others the tip vortices of a rotor have its radius as core: with the length of the elements a rotor in line
            // behind another one felt them the more the finer the elements
            if(e.rotor) e.rc = e.whole ? 0.5*e.c : std::max(0.5*e.c, e.rc);
            e.ro = e.rotor ? 0.25*e.c : 0.0;          // a rotor sheds a wake as thick as itself
            e.omega = e.rotor ? u[k] : 0.0;
            e.xc = -chord_dir(s, b.R, e.rotor ? 0.0 : u[k] + s.side*s.tw[j]);
            e.yc = sp.cross(e.xc);
            // the filament runs from the upper to the lower node (vorticity against s: lift along s x V)
            const int hi = s.sgn > 0.0 ? j + 1 : j, lo = s.sgn > 0.0 ? j : j + 1;
            e.a = nd[hi]; e.b = nd[lo]; e.ua = ul[hi]; e.ub = ul[lo];
            if(s.d.pivot != 0.25 && !e.rotor)
            {
                // with a chord or a twist that varies along the axis the quarter-chord line is curved: its point goes onto
                // the straight bound vortex of the element, next to which it would feel a velocity without bound
                const Vec3 ab = e.b - e.a;
                e.P = e.a + std::clamp((e.P - e.a).dot(ab)/std::max(ab.squaredNorm(), 1.0e-18), 0.0, 1.0)*ab;
            }
            e.Q = e.rotor ? e.P : Vec3(e.P + 0.5*e.c*e.xc);
            e.f = e.wa = e.wb = 1.0;
            if(plane_ != image_plane::none)
            {
                // an element that crosses the plane is cut there: a node beyond it would put its leg's image on the
                // points of the neighbours
                const double h1 = below(e.a, k), h2 = below(e.b, k);
                const double f = (h1 >= 0.0 && h2 >= 0.0) ? 1.0 : (h1 <= 0.0 && h2 <= 0.0) ? 0.0 : std::max(h1, h2)/std::fabs(h1 - h2);
                if(f < 0.03) e.f = 0.0;
                else if(f < 1.0)
                {
                    if(h1 < 0.0) e.a = e.b + f*(e.a - e.b);
                    else e.b = e.a + f*(e.b - e.a);
                    e.L *= f;
                    e.P = 0.5*(e.a + e.b);
                    e.Q = e.rotor ? e.P : Vec3(e.P + 0.5*e.c*e.xc);
                }
            }
            e.V0 = rel(b.to_body(e.P)) + uw[j] + def_[s.i0 + j];      // def_: in the wakes of the others
            if(!s.vq.empty()) e.V0 -= s.vq[j];
            // at the three-quarter chord point: with the body's rotation about the span (the lift of a surface in a turn)
            e.V0Q = e.V0 - b.omega_global().cross(e.Q - e.P);
            if(!s.jet.empty()) {e.V0 += s.jet.p[j]; e.V0Q += s.jet.q[j];}
            Vmax = std::max(Vmax, e.V0.norm());
        }
        if(plane_ != image_plane::none)
        {
            // the end of the surface at the plane: its gap closes over 0.15 chord (the leg of that end fades out, at the
            // plane it and its image cancel), not within the last millimetres as in the inviscid lifting line
            int top = -1;
            double h = 1.0e30;
            for(int j=0; j<s.d.n; ++j)
            {
                const elem &e = E[s.i0 + j];
                const double q = std::min(below(e.a, k), below(e.b, k));
                if(e.f > 0.0 && q < h) {h = q; top = s.i0 + j;}
            }
            if(top >= 0)
            {
                elem &e = E[top];
                const double x = std::clamp(h/(0.15*std::max(e.c, 1.0e-9)), 0.0, 1.0), w = x*x*(3.0 - 2.0*x);
                const double ha = below(e.a, k), hb = below(e.b, k);
                if(ha != hb) (ha < hb ? e.wa : e.wb) = w;
                if(plane_==image_plane::wall) AR[k] *= 2.0 - w;
            }
        }
        r.s[k].U = rel(s.centre) + um;
        if(s.d.unsteady && !static_ && !e_rotor(s) && !s.flex)       // (cloth: the air's mass is on its nodes)
        {
            // the added mass of the section, that of a plate across its chord, less its loss at the ends: the flow's
            // acceleration relative to the mid-chord point there, and the turning of the chord at three quarters
            const double Kt = AR[k]/std::sqrt(1.0 + AR[k]*AR[k]);
            const Vec3 om = b.omega_global();
            for(int j=0; j<s.d.n; ++j)
            {
                const elem &e = E[s.i0 + j];
                const double ma = 0.25*M_PI*rho_*Kt*e.c*e.c*e.L*e.f;
                const Vec3 mid = e.P + 0.25*e.c*e.xc;
                const Vec3 F1 = ma*(duw[j] - b.point_acceleration(b.to_body(mid))).dot(e.yc)*e.yc;
                const Vec3 F2 = ma*e.V0.dot(-om.dot(e.s)*e.xc)*e.yc;
                Fa[s.i0 + j] = F1 + F2;
                Ma[s.i0 + j] = (mid - e.P).cross(F1) + (e.Q - e.P).cross(F2);
            }
        }
    }
    for(int i=0; i<N; ++i)
    {
        const elem &e = E[i];
        r.cut[i] = e.f;
        r.v[i] = result::vortex{e.a, e.b, e.ua, e.ub, e.rc, e.rb, e.wa, e.wb};
    }
    auto add_unsteady = [&]()
    {
        for(int i=0; i<N; ++i)
        {
            const elem &e = E[i];
            surface_result &sr = r.s[e.is];
            r.P[i] = e.P;
            r.F[i] += Fa[i];
            r.M[i] += Ma[i];
            sr.F += Fa[i];
            sr.M += Ma[i] + (e.P - m.body(sf_[e.is].d.body).x).cross(Fa[i]);
        }
    };
    if(Vmax < 1.0e-6)
    {
        add_unsteady();
        return;
    }
    // the lag of the circulation behind a change of the flow: the incidence of the undisturbed flow follows with Jones'
    // functions of finite wings, 1 - A exp(-B 2 V t/c) (AR 3: 0.283, 0.540; AR 6: 0.361, 0.381; linear in 1/AR)
    if(lagged)
        for(int i=0; i<N; ++i)
        {
            elem &e = E[i];
            if(e.rotor || !sf_[e.is].d.unsteady) continue;
            const Vec3 V = e.V0Q - e.V0Q.dot(e.s)*e.s;
            const double a = std::atan2(V.dot(e.yc), V.dot(e.xc)), ar = std::max(AR[e.is], 1.0);
            const double A = std::max(0.0, 0.439 - 0.468/ar), B = 0.222 + 0.954/ar;
            const double x = B*2.0*V.norm()*(t - tc_)/std::max(e.c, 1.0e-9), ex = std::exp(-x);
            const double d = std::clamp(ex*lag_[i] + (x > 1.0e-6 ? (1.0 - ex)/x : 1.0)*wrap_angle(a - inc_[i]), -0.5, 0.5);
            r.inc[i] = a;
            r.lag[i] = d;
            e.V0Q = turn(e.V0Q, e.s, -A*lifting_part(a)*d);
        }
    else
        for(int i=0; i<N; ++i)
            r.inc[i] = std::atan2(E[i].V0Q.dot(E[i].yc), E[i].V0Q.dot(E[i].xc));

    // the core of a surface's own legs: none in attached flow (the points sit halfway between them); in deep stall, where
    // the vortices fade out, 0.05 chord by the part of the area with an incidence of the undisturbed flow above 30 - 55 deg
    for(const surf &s : sf_)
    {
        if(s.d.section.rotor) continue;
        double q = 0.0;
        for(int i=s.i0; i<s.i0+s.d.n; ++i)
            q += s.c[i-s.i0]*s.w[i-s.i0]*(1.0 - lifting_part(std::atan2(E[i].V0.dot(E[i].yc), E[i].V0.dot(E[i].xc))));
        for(int i=s.i0; i<s.i0+s.d.n; ++i) E[i].ro = 0.05*s.d.mean_chord()*q/s.area;
    }

    // influence: A at the quarter-chord points (all horseshoes), C where alpha is taken (half a chord behind the
    // quarter-chord line: Weissinger, Pistolesi; a rotor's own: its axis), without the own surface for coefficients of
    // the whole surface
    std::vector<Vec3> A(N*N, Vec3::Zero()), C(N*N, Vec3::Zero());
    const double im = plane_==image_plane::none ? 0.0 : (plane_==image_plane::wall ? 1.0 : -1.0);
    auto w = [&](const Vec3 &p, const elem &e, double core, double cb, double ci) -> Vec3
    {
        Vec3 v = horseshoe_velocity(p, e.a, e.b, e.ua, e.ub, core, cb, e.wa, e.wb);
        if(im != 0.0)
        {
            // (a heeled surface meets its image at an angle: the image's bound part with its core for the own surface too)
            const Vec3 q = horseshoe_velocity(Vec3(p.x(), p.y(), 2.0*zp[e.is] - p.z()), e.a, e.b, e.ua, e.ub, core, ci, e.wa, e.wb);
            v += im*Vec3(q.x(), q.y(), -q.z());
        }
        return v;
    };
    for(int i=0; i<N; ++i)
        for(int j=0; j<N; ++j)
        {
            if(E[j].f <= 0.0) continue;
            const bool own = E[i].is==E[j].is;
            if(own && E[i].whole) continue;
            A[i*N+j] = w(E[i].P, E[j], own ? E[j].ro : E[j].rc, own ? 0.0 : E[j].rb, E[j].rb);
            if(!own) C[i*N+j] = w(E[i].Q, E[j], E[j].rc, E[j].rb, E[j].rb);
            else if(E[i].rotor) C[i*N+j] = A[i*N+j];
            else
            {
                // half a chord behind the line along the own wake, between the element's two legs also with sweep: beside
                // them, or on the turned chord, short elements would lose their hold. The section's own bound vortex as
                // an endless line is in its polar already
                const Vec3 u = 0.5*(E[i].ua + E[i].ub);
                const Vec3 p = E[i].P + 0.5*E[i].c/std::max((u - u.dot(E[i].s)*E[i].s).norm(), 0.5)*u;
                C[i*N+j] = w(p, E[j], E[j].ro, 0.0, 0.0);
                if(!sf_[E[i].is].jet.edge_q.empty())
                {
                    const surf &sf = sf_[E[i].is];
                    const slipstream_effect &e = sf.jet;
                    const int k = i - sf.i0, l = j - sf.i0;
                    const double f = e.speed[l]/e.speed[k];
                    A[i*N+j] = f*(A[i*N+j] + e.edge_p[k*sf.d.n + l]);
                    C[i*N+j] = f*(C[i*N+j] + e.edge_q[k*sf.d.n + l]);
                }
                if(i==j) C[i*N+j] -= bound_2d(p, E[i].a, E[i].b);
            }
        }

    std::vector<double> dGdV(N), dGda(N), dGdb(N), Vn(N), Va_n(N);     // Vn: the bounded speed, Va_n: before the bound
    std::vector<Vec3> eV(N), eL(N);
    auto flow = [&](const VecX &g, const std::vector<Vec3> &B, int i) -> Vec3
    {
        Vec3 v = &B==&C ? E[i].V0Q : E[i].V0;
        for(int j=0; j<N; ++j) v += g(j)*B[i*N+j];
        return v - v.dot(E[i].s)*E[i].s;
    };
    // behind stall: weights of the angles of attack along the own surface, a Gaussian of one chord
    std::vector<double> W(N*N, 0.0), Wa;       // Wa: d (mean angle i)/d (angle j)
    for(const surf &sf : sf_)
        for(int i=0; i<sf.d.n; ++i)
        {
            const double sg = std::max(sf.c[i], 1.0e-6*sf.area);
            double sum = 0.0;
            for(int j=0; j<sf.d.n; ++j)
            {
                const double x = (sf.mid[i] - sf.mid[j]).norm()/sg;
                sum += W[(sf.i0+i)*N + sf.i0+j] = sf.w[j]*std::exp(-0.5*x*x);
            }
            for(int j=0; j<sf.d.n; ++j)
                W[(sf.i0+i)*N + sf.i0+j] = sf.d.section.whole ? (i==j ? 1.0 : 0.0) : W[(sf.i0+i)*N + sf.i0+j]/sum;
        }
    Wa = W;
    // R = Gamma - Gamma_section; cl = cl_att(alpha) - (cl_att - cl)(alpha_mean), cl_att: cl held at its largest value
    // behind stall; from 35 to 60 deg over to cl(alpha_mean). attached (the start): cl_att alone with the wake of the
    // undisturbed flow: monotone, one solution
    const double da = 0.02*deg;
    std::vector<double> am(N, 0.0);
    // of the undisturbed flow: the wake of the attached start and the speed; Ub: that of the bound on the speed
    std::vector<double> wake0(N, 1.0), U0(N, 0.0), Ub(N, 0.0);
    for(int i=0; i<N; ++i)
    {
        const Vec3 V = E[i].V0 - E[i].V0.dot(E[i].s)*E[i].s;
        U0[i] = V.norm();
        Ub[i] = std::hypot(U0[i], 0.05*Vmax);
        if(!E[i].rotor) wake0[i] = lifting_part(std::atan2(V.dot(E[i].yc), V.dot(E[i].xc)));
    }
    std::vector<double> Gs(N, 0.0);          // the section's circulation; g: that of the vortices, faded out in deep stall
    // linear (a first start): the attached flow with the speed of the undisturbed flow and the angle of attack linear in the induced
    // velocities: monotone in the circulation, where the full angle at a narrow element next to a free edge swings through
    // the whole circle from one step of the iteration to the next
    bool linear = false;
    auto residual = [&](const VecX &g, VecX &R, bool attached)
    {
        for(int i=0; i<N; ++i)
        {
            const elem &e = E[i];
            // the speed at the quarter-chord line, the angle of attack half a chord behind it (its velocities induced by
            // the own legs are twice as large: with the speed from there too, a short element could hold itself)
            const Vec3 Va = flow(g, A, i), V = flow(g, C, i);
            const double qa = std::max(Va.norm(), 1.0e-9), qc = std::max(V.norm(), 1.0e-9);
            const double q = Ub[i]*bounded(qa/Ub[i]);
            Vn[i] = q;
            Va_n[i] = qa;
            eV[i] = Va*(bounded_slope(qa/Ub[i])/qa);
            eL[i] = e.s.cross(V)/(qc*qc);        // d alpha = eL.dV
            double al = 0.0;
            if(linear)
            {
                const Vec3 V0 = E[i].V0Q - E[i].V0Q.dot(e.s)*e.s;
                Vn[i] = Ub[i];
                eV[i].setZero();
                eL[i] = e.s.cross(V0)/std::max(V0.squaredNorm(), Ub[i]*Ub[i]);
                al = std::atan2(V0.dot(e.yc), V0.dot(e.xc)) + eL[i].dot(V - V0);
            }
            const double h = 0.5*e.c*e.f;
            dGdb[i] = 0.0;
            if(e.rotor)
            {
                const double k = std::fabs(e.omega)*0.5*e.c/Vn[i], sg = e.omega > 0.0 ? -1.0 : 1.0, dk = 1.0e-4;
                const double cl = e.sec->coef(k, 0.0).cl, clk = (e.sec->coef(k + dk, 0.0).cl - e.sec->coef(k - dk, 0.0).cl)/(2.0*dk);
                Gs[i] = sg*h*Vn[i]*cl;
                dGdV[i] = sg*h*(cl - k*clk);
                dGda[i] = 0.0;
                r.alpha[i] = k;
            }
            else
            {
                const double a = linear ? al : std::atan2(V.dot(e.yc), V.dot(e.xc)), re = Vn[i]*e.c/e.nu;
                // cl held at its largest value behind stall (flat: exactly zero slope there, not half of it at the edge)
                auto held = [&](double x) {return e.sec->coef(e.whole ? x : std::clamp(x, e.sec->a_min, e.sec->a_max), re).cl;};
                const bool flat = !e.whole && (a < e.sec->a_min || a > e.sec->a_max);
                const double cl = held(a), cla = flat ? 0.0 : (held(a + da) - held(a - da))/(2.0*da);
                Gs[i] = h*Vn[i]*cl;
                dGdV[i] = h*cl;
                dGda[i] = h*Vn[i]*cla;
                r.alpha[i] = a;
            }
        }
        for(int i=0; i<N; ++i)
        {
            const elem &e = E[i];
            if(!e.rotor)
            {
                const double own = r.alpha[i];
                double a = own;
                if(!e.whole)
                {
                    // the mean of the directions, not of the angles: in reversed flow these jump between +-180 deg
                    const surf &sf = sf_[e.is];
                    double cs = 0.0, sn = 0.0;
                    for(int j=sf.i0; j<sf.i0+sf.d.n; ++j)
                    {
                        const double x = r.alpha[j] - own;
                        cs += W[i*N+j]*std::cos(x);
                        sn += W[i*N+j]*std::sin(x);
                    }
                    const double q2 = std::max(cs*cs + sn*sn, 1.0e-4);
                    a += std::atan2(sn, cs);
                    for(int j=sf.i0; j<sf.i0+sf.d.n; ++j)
                    {
                        const double x = r.alpha[j] - own;
                        Wa[i*N+j] = W[i*N+j]*(cs*std::cos(x) + sn*std::sin(x))/q2;
                    }
                }
                am[i] = a;
                // the lag of the separation from the last converged step (Oye): exact for a constant input over the step
                const double ph = lagged ? 1.0 - std::exp(-(t - tc_)*2.0*Vn[i]/(6.0*std::max(e.c, 1.0e-9))) : 1.0;
                if(!attached && !e.whole)
                {
                    const double hv = 0.5*e.c*e.f*Vn[i], re = Vn[i]*e.c/e.nu;
                    auto cl = [&](double x) {return e.sec->coef(x, re).cl;};
                    // the loss of lift behind stall, and the part b of the attached lift less this loss (from 60 deg on the
                    // polar at the mean angle alone)
                    auto drop = [&](double x) {return fade(x, 60.0, 90.0)*(cl(std::clamp(x, e.sec->a_min, e.sec->a_max)) - cl(x));};
                    const double b = fade(a, 35.0, 60.0), d = lagged ? drop_[i] + ph*(drop(a) - drop_[i]) : drop(a);
                    r.drop[i] = d;
                    if(d != 0.0 || a < e.sec->a_min + da || a > e.sec->a_max - da)
                    {
                        // the polar's part with the undisturbed speed: with its own the circulation would feed itself
                        const double H = hv > 0.0 ? Gs[i]/hv : 0.0, P = b < 1.0 ? cl(a) : 0.0, h0 = 0.5*e.c*e.f*U0[i];
                        const double db = (fade(a + da, 35.0, 60.0) - fade(a - da, 35.0, 60.0))/(2.0*da);
                        Gs[i] = hv*b*(H - d) + h0*(1.0 - b)*P;
                        dGdV[i] = 0.5*e.c*e.f*b*(H - d);
                        dGda[i] *= b;
                        dGdb[i] = hv*(db*(H - d) - b*ph*(drop(a + da) - drop(a - da))/(2.0*da))
                                + h0*(b < 1.0 ? (1.0 - b)*(cl(a + da) - cl(a - da))/(2.0*da) - db*P : 0.0);
                    }
                }
                // deep stall: no bound circulation, no lifting wake
                const double w = attached ? wake0[i] : (lagged ? wake_[i] + ph*(lifting_part(a) - wake_[i]) : lifting_part(a));
                r.wake[i] = w;
                if(w < 1.0)
                {
                    const double dw = attached ? 0.0 : ph*(lifting_part(a + da) - lifting_part(a - da))/(2.0*da);
                    dGdV[i] *= w;
                    dGda[i] *= w;
                    dGdb[i] = w*dGdb[i] + dw*Gs[i];
                    R(i) = g(i) - w*Gs[i];
                    continue;
                }
            }
            R(i) = g(i) - Gs[i];
        }
    };
    double cmax = 0.0;
    for(const elem &e : E) cmax = std::max(cmax, e.c);
    const double floor = 1.0e-3*Vmax*cmax, tol = 1.0e-11;
    auto size = [&](const VecX &R, const VecX &g) {return R.cwiseAbs().maxCoeff()/std::max(g.cwiseAbs().maxCoeff(), floor);};
    MatX J(N, N);
    MatX D(N, N);       // d (angle j)/d Gamma_k
    auto jacobian = [&](double shift)
    {
        for(int i=0; i<N; ++i)
            for(int k=0; k<N; ++k)
            {
                D(i, k) = eL[i].dot(C[i*N+k]);
                J(i, k) = -dGdV[i]*eV[i].dot(A[i*N+k]) - dGda[i]*D(i, k);
            }
        for(int i=0; i<N; ++i)
        {
            J(i, i) += 1.0 + shift;
            if(dGdb[i] == 0.0) continue;
            const surf &sf = sf_[E[i].is];
            J.row(i).noalias() -= dGdb[i]*Eigen::Map<const Eigen::RowVectorXd>(&Wa[i*N + sf.i0], sf.d.n)*D.middleRows(sf.i0, sf.d.n);
        }
    };
    // Newton's method; with a first pseudo time step dtau the implicit relaxation dGamma/dtau = -R from the start, the
    // step growing as the residual falls (towards the stable solution next to the start)
    auto iterate = [&](VecX &G, bool attached, double dtau, int nmax) -> double
    {
        VecX R(N), R1(N), G1;
        residual(G, R, attached);
        double err = size(R, G);
        const bool relax = dtau > 0.0;
        VecX best = G;
        double eb = err;
        for(int it=0; it<nmax && err > tol; ++it)
        {
            jacobian(relax ? 1.0/dtau : 0.0);
            const VecX dG = J.partialPivLu().solve(R);
            if(!dG.allFinite()) break;
            double a = 1.0, e1 = err;
            const double n0 = R.norm();
            for(int k=0; k<(relax ? 1 : 8); ++k, a*=0.5)
            {
                G1 = G - a*dG;
                residual(G1, R1, attached);
                e1 = size(R1, G1);
                if(R1.norm() < n0 || e1 <= tol) break;
            }
            ++r.iterations;
            if(err < 1.0e-9 && e1 > 0.5*err) break;        // round-off
            if(relax) dtau = std::clamp(dtau*std::clamp(n0/std::max(R1.norm(), 1.0e-300), 0.3, 1.5), 0.05, 1.0e12);
            G = G1; R = R1; err = e1;
            if(err < eb) {eb = err; best = G;}
        }
        G = best;
        return eb;
    };
    // the start: the last converged step, or first the attached flow (from it the flow stalls where it must)
    VecX G = VecX::Zero(N);
    double err = 1.0;
    auto run = [&](bool fresh) -> double
    {
        G = fresh ? VecX(VecX::Zero(N)) : gam_;
        if(fresh && iterate(G, true, 0.0, 30) > 1.0e-6)
        {
            G.setZero();
            linear = true;
            iterate(G, true, 0.0, 400);
            linear = false;
            const VecX G1 = G;
            if(iterate(G, true, 0.0, 60) > 1.0e-6)
            {
                G = G1;
                iterate(G, true, 0.2, 200);
            }
        }
        const VecX G0 = G;
        err = iterate(G, false, 0.0, 8);
        const double big = (G - G0).cwiseAbs().maxCoeff(), ref = std::max(G0.cwiseAbs().maxCoeff(), 0.05*Vmax*cmax);
        if(err > 1.0e-9 || big > 0.2*ref)
        {
            G = G0;
            err = iterate(G, false, 0.2, 400);
        }
        return err;
    };
    if(run(!started_) > 1.0e-4 && started_)
    {
        const VecX G1 = G;
        const double e1 = err;
        if(run(true) > e1) {G = G1; err = e1;}
    }
    {
        VecX R(N);
        residual(G, R, false);
    }
    r.gamma = G;
    r.residual = err;
    r.converged = err < 1.0e-3;

    // forces
    for(int i=0; i<N; ++i)
    {
        const elem &e = E[i];
        const rigid_body &b = m.body(sf_[e.is].d.body);
        const Vec3 V = flow(G, A, i)*(Vn[i]/Va_n[i]);
        const double q = Vn[i], x = r.alpha[i];
        const airfoil_coef cf = e.sec->coef(r.drop[i] != 0.0 || r.wake[i] < 1.0 ? am[i] : x, Vn[i]*e.c/e.nu);
        const double l = e.L*e.f;
        r.circ[i] = e.f > 0.0 ? Gs[i]/e.f : 0.0;
        r.speed[i] = q;
        r.cm[i] = cf.cm;
        r.has_cm[i] = !e.rotor && !e.sec->af.tables.empty() && !e.sec->af.tables.front().cm.empty();
        r.P[i] = e.P;
        r.F[i] = rho_*(e.f > 0.0 ? Gs[i]/e.f : 0.0)*l*e.s.cross(V) + 0.5*rho_*e.c*l*cf.cd*q*V;
        if(const surf &s = sf_[e.is]; !s.jet.empty()) r.F[i] += s.jet.F[i - s.i0];
        surface_result &sr = r.s[e.is];
        if(e.rotor)
        {
            const double P = 0.5*rho_*e.c*l*cf.cm*Vn[i]*Vn[i]*Vn[i];
            sr.P += P;
            if(std::fabs(e.omega) > 1.0e-6) r.M[i] = -P/e.omega*e.s;      // the friction on the rotor, taken by its motor
        }
        else
            r.M[i] = -0.5*rho_*Vn[i]*Vn[i]*e.c*e.c*l*cf.cm*e.s;
        sr.F += r.F[i];
        sr.M += r.M[i] + (e.P - b.x).cross(r.F[i]);
    }
    add_unsteady();
    for(int k=0; k<S; ++k)
    {
        surface_result &sr = r.s[k];
        const elem &e = E[sf_[k].i0];
        const Vec3 Un = sr.U - sr.U.dot(e.s)*e.s;
        const double U = Un.norm();
        if(U < 1.0e-6) continue;
        const double q = 0.5*rho_*U*U*sf_[k].area;
        sr.CD = sr.F.dot(Un)/(U*q);
        sr.CL = sr.F.dot(e.s.cross(Un))/(U*q);
        const Vec3 xc = -chord_dir(sf_[k], m.body(sf_[k].d.body).R, e.rotor ? 0.0 : u[k] + sf_[k].side*sf_[k].tw0);
        sr.alpha = std::atan2(Un.dot(e.s.cross(xc)), Un.dot(xc));
    }
    if(!wakes) return;

    // the viscous wakes: what each element takes off the flow at the elements of the other surfaces (see the header)
    if(S < 2) return;
    const double spi = std::sqrt(M_PI), grow = 0.30*0.30/(2.0*std::log(2.0));
    static const double gx[5] = {0.0469100770, 0.2307653449, 0.5, 0.7692346551, 0.9530899230};
    static const double gw[5] = {0.1184634425, 0.2393143352, 0.2844444444, 0.2393143352, 0.1184634425};
    std::vector<double> ws(N, 0.0);
    for(int j=0; j<N; ++j)
    {
        const elem &e = E[j];
        const Vec3 vd = e.V0 - e.V0.dot(e.s)*e.s;
        const double Us = vd.norm();
        Vec3 us = e.ua + e.ub;
        Vec3 sz = e.s - e.s.dot(us)/us.squaredNorm()*us;
        if(e.f <= 0.0 || Us < 1.0e-6 || sz.norm() < 1.0e-6) continue;
        us.normalize();
        sz.normalize();
        const Vec3 n = sz.cross(us);
        // the momentum thickness: from the drag of the element less its induced drag (coefficients of the whole: that of an
        // elliptic wing over 0.83, with which a rotor leaves no wake from a spin ratio of 2 on, as measured)
        const airfoil_coef cf = e.sec->coef(r.drop[j] != 0.0 || r.wake[j] < 1.0 ? am[j] : r.alpha[j], Vn[j]*e.c/e.nu);
        const double cd = e.whole ? cf.cd - cf.cl*cf.cl/(0.83*M_PI*AR[e.is]) : cf.cd;
        const double theta = 0.5*e.c*std::max(cd, 0.0)*Vn[j]*Vn[j]/(Us*Us);
        if(theta < 1.0e-6*e.c) continue;
        const double h = e.rotor ? e.c : e.c*std::max(0.1, std::fabs(e.yc.dot(vd))/Us);      // its width across the flow
        const double s0 = std::max(0.25*h, 2.0*theta/spi);
        const Vec3 p0 = e.rotor ? Vec3(e.P + 0.5*e.c*us) : Vec3(e.P + (0.25 + 0.5*r.wake[j])*e.c*e.xc);
        const double za = (e.a - p0).dot(sz), zb = (e.b - p0).dot(sz), z1 = std::min(za, zb), z2 = std::max(za, zb);
        for(int k=0; k<S; ++k)
        {
            if(k==e.is) continue;
            const surf &sf = sf_[k];
            double xm = 0.0, ym = 1.0e30;
            for(int i=sf.i0; i<sf.i0+sf.d.n; ++i)
            {
                const Vec3 q = E[i].P - p0;
                xm = std::max(xm, q.dot(us));
                ym = std::min(ym, std::fabs(q.dot(n)));
            }
            if(xm <= 0.0 || ym > 4.0*std::sqrt(s0*s0 + grow*theta*xm) + xm) continue;
            // its centre line moves sideways with the velocities of all horseshoes
            const double xc = std::max((m.body(sf.d.body).point(sf.centre) - p0).dot(us), 0.0);
            Vec3 dev = Vec3::Zero();
            for(int q=0; q<5; ++q)
            {
                const Vec3 p = p0 + gx[q]*xc*us;
                Vec3 v = Vec3::Zero();
                for(int l=0; l<N; ++l)
                    if(E[l].f > 0.0) v += G(l)*w(p, E[l], E[l].rc, E[l].rb, E[l].rb);
                dev += gw[q]*xc/Us*(v - v.dot(us)*us);
            }
            for(int i=sf.i0; i<sf.i0+sf.d.n; ++i)
            {
                const Vec3 q0 = E[i].P - p0;
                const double x = q0.dot(us);
                if(x <= 0.0) continue;
                const double sg = std::sqrt(s0*s0 + grow*theta*x), y = (q0 - dev).dot(n);
                // the largest deficit from the momentum, int a (1 - a) dy = theta; its mean over the width of the element
                double a = 0.5*(std::sqrt(2.0) - std::sqrt(std::max(2.0 - 4.0*theta/(sg*spi), 0.0)));
                if(x < h) a *= x*x*(3.0*h - 2.0*x)/(h*h*h);
                const double c = 1.0/(std::sqrt(2.0)*sg);
                const double b = 0.5*E[i].c*(E[i].rotor ? 1.0 : std::max(0.1, std::fabs(E[i].xc.dot(n))));
                a *= 0.5*spi*(std::erf(c*(y + b)) - std::erf(c*(y - b)))/(2.0*c*b);
                auto part = [&](double z) {return 0.5*(std::erf(c*(z2 - z)) - std::erf(c*(z1 - z)));};
                double g = part((q0 - dev).dot(sz));
                if(plane_ != image_plane::none)
                    g += part((Vec3(E[i].P.x(), E[i].P.y(), 2.0*zp[E[j].is] - E[i].P.z()) - p0 - dev).dot(sz));
                const double v = a*g*Us;
                r.slow[i] -= v*us;
                r.delay[i] += v*x/Us;
                ws[i] += v;
            }
        }
    }
    for(int i=0; i<N; ++i)
        if(ws[i] > 0.0) r.delay[i] /= ws[i];
}

void lifting_system::eval(const model &m, double t, VecX &f) const
{
    if(std::all_of(sf_.begin(), sf_.end(), [](const surf &s) {return (bool)s.flex;})) return;
    result r;
    solve(m, t, r);
    for(const surf &s : sf_)
    {
        if(s.d.body < 0 || s.flex) continue;                // (the loads of a sail of cloth go through the cloth)
        for(int j=0; j<s.d.n; ++j)
        {
            m.add_force(f, s.d.body, r.P[s.i0+j], r.F[s.i0+j]);
            m.add_moment(f, s.d.body, r.M[s.i0+j]);
        }
    }
}

void lifting_system::initialize(const model &m, double t0)
{
    started_ = false;
    follow(m);
    for(size_t i=0; i<sf_.size(); ++i)
    {
        tack(m, sf_[i], (int)i, t0, 0.0);
        u_[i] = target(m, sf_[i], (int)i, t0, -1.0);
    }
    // the wakes of the others: steady, from the loads that they leave
    result r;
    std::fill(def_.begin(), def_.end(), Vec3::Zero());
    for(int it=0; it<20; ++it)
    {
        solve(m, t0, r, true);
        double d = 0.0, v = 0.0;
        for(int i=0; i<n_; ++i) d = std::max(d, (r.slow[i] - def_[i]).norm());
        for(const surface_result &q : r.s) v = std::max(v, q.U.norm());
        if(d <= 1.0e-6*v) break;
        def_ = r.slow;
    }
    gam_ = r.gamma;
    drop_ = r.drop;
    wake_ = r.wake;
    inc_ = r.inc;
    lag_ = r.lag;
    tc_ = t0;
    started_ = true;
    if(any_flexible()) blow(m, t0, r, static_);
}

void lifting_system::static_mode(const model &m, double t, bool on)
{
    static_ = on;
    if(on) initialize(m, t);
}

void lifting_system::commit(const model &m, double t, double dt)
{
    follow(m);
    result r;
    solve(m, t, r, true);
    // the wakes of the others follow with the time of their way
    for(int i=0; i<n_; ++i)
        def_[i] += (r.delay[i] > 0.0 ? 1.0 - std::exp(-std::max(dt, 0.0)/r.delay[i]) : 1.0)*(r.slow[i] - def_[i]);
    gam_ = r.gamma;
    drop_ = r.drop;
    wake_ = r.wake;
    inc_ = r.inc;
    lag_ = r.lag;
    tc_ = t;
    if(!r.converged && nfail_++ == 0 && m.msg)
        (*m.msg) << "CORAL: " << name_ << ": the lifting line did not converge at t " << t << " s (residual " << r.residual
                 << "), reported once" << std::endl;
    for(size_t i=0; i<sf_.size(); ++i)
    {
        const lifting_control &c = sf_[i].d.control;
        if(c.kind==lifting_control::helm && c.Ki != 0.0)
        {
            const double in = integ_[i];
            integ_[i] += wrap_angle(heading(m.body(sf_[i].d.body)) - c.value)*dt;
            // no wind-up while the rudder is at its limit
            if(c.limit > 0.0 && std::fabs(c.Ki*integ_[i]) > c.limit) integ_[i] = in;
        }
        tack(m, sf_[i], (int)i, t, 5.0*deg);
        u_[i] = target(m, sf_[i], (int)i, t, dt);
    }
    if(any_flexible()) blow(m, t, r, false);
}

void lifting_system::kinematics_points(const model &m, const void *source, std::vector<Vec3> &pts) const
{
    if(!source || flow_->kinematics_source() != source)
        return;
    for(size_t k=0; k<sf_.size(); ++k)
    {
        const surf &s = sf_[k];
        for(int j=0; j<s.d.n; ++j)
            pts.push_back(m.body(s.d.body).point(quarter(s, s.mid[j], s.c[j], (s.d.section.rotor ? 0.0 : u_[k]) + s.side*s.tw[j])));
    }
}

void lifting_system::channel_names(std::vector<std::string> &c) const
{
    for(const surf &s : sf_)
    {
        for(const char *x : {"Fx", "Fy", "Fz", "Mx", "My", "Mz", "drive", "side", "CL", "CD", "U", "beta", "alpha"})
            c.push_back(s.d.name + "_" + x);
        c.push_back(s.d.name + (s.d.section.rotor ? "_rpm" : "_angle"));
        if(s.d.section.rotor) c.push_back(s.d.name + "_P");
    }
}

void lifting_system::channel_values(const model &m, double t, std::vector<double> &v) const
{
    result r;
    solve(m, t, r);
    for(size_t i=0; i<sf_.size(); ++i)
    {
        const surf &s = sf_[i];
        const surface_result &q = r.s[i];
        const rigid_body &b = m.body(s.d.body);
        for(int d=0; d<3; ++d) v.push_back(q.F(d));
        for(int d=0; d<3; ++d) v.push_back(q.M(d));
        // the horizontal axes of the body: forward and to port; beta: where the flow comes from, 0 from ahead,
        // positive from port (the apparent wind angle)
        const double psi = heading(b);
        const Vec3 ex(std::cos(psi), std::sin(psi), 0.0), ey(-std::sin(psi), std::cos(psi), 0.0);
        v.push_back(q.F.dot(ex));
        v.push_back(q.F.dot(ey));
        v.push_back(q.CL);
        v.push_back(q.CD);
        v.push_back(std::hypot(q.U.x(), q.U.y()));
        v.push_back(std::atan2(-q.U.dot(ey), -q.U.dot(ex))/deg);
        const double u = control_at((int)i, t);
        v.push_back(s.d.section.rotor ? r.alpha[s.i0 + s.d.n/2] : q.alpha/deg);     // rotor: the spin ratio at mid-span
        v.push_back(s.d.section.rotor ? u*30.0/M_PI : u/deg);
        if(s.d.section.rotor) v.push_back(q.P);
    }
}

double lifting_system::control_at(int i, double t) const
{
    const lifting_control &c = sf_[i].d.control;
    return c.kind==lifting_control::table ? interp(c.t, c.v, t) : u_[i];
}

void lifting_system::save_state(std::vector<double> &s) const
{
    s.insert(s.end(), u_.begin(), u_.end());
    s.insert(s.end(), integ_.begin(), integ_.end());
    for(int i=0; i<n_; ++i) s.push_back(gam_(i));
    s.insert(s.end(), drop_.begin(), drop_.end());
    s.insert(s.end(), wake_.begin(), wake_.end());
    s.insert(s.end(), inc_.begin(), inc_.end());
    s.insert(s.end(), lag_.begin(), lag_.end());
    for(const Vec3 &d : def_) s.insert(s.end(), d.data(), d.data() + 3);
    for(const surf &q : sf_)
        if(!q.d.shape.empty()) s.push_back(q.side);
    for(const surf &q : sf_)
        if(q.flex) q.flex->save_state(s);
    s.push_back(tc_);
}

bool lifting_system::load_state(const std::vector<double> &s, size_t &k)
{
    size_t ns = 0;
    for(const surf &q : sf_) ns += !q.d.shape.empty();
    if(k + 2*sf_.size() + 8*n_ + ns + 1 > s.size()) return false;
    for(double &x : u_) x = s[k++];
    for(double &x : integ_) x = s[k++];
    for(int i=0; i<n_; ++i) gam_(i) = s[k++];
    for(double &x : drop_) x = s[k++];
    for(double &x : wake_) x = s[k++];
    for(double &x : inc_) x = s[k++];
    for(double &x : lag_) x = s[k++];
    for(Vec3 &d : def_)
        for(int c=0; c<3; ++c) d(c) = s[k++];
    for(surf &q : sf_)
        if(!q.d.shape.empty()) q.side = s[k++];
    for(surf &q : sf_)
        if(q.flex && !q.flex->load_state(s, k)) return false;
    if(k >= s.size()) return false;
    tc_ = s[k++];
    started_ = true;
    return true;
}

lifting_system::planform lifting_system::shape(const model &m, int i) const
{
    const surf &s = sf_[i];
    const rigid_body &b = m.body(s.d.body);
    planform p;
    p.body = s.d.body;
    p.rotor = s.d.section.rotor;
    for(size_t j=0; j<s.node.size(); ++j)
    {
        const double a = p.rotor ? 0.0 : u_[i] + s.side*s.twn[j];
        p.node.push_back(b.point(quarter(s, s.node[j], s.cn[j], a)));
        p.chord.push_back(chord_dir(s, b.R, a));
        p.c.push_back(s.cn[j]);
    }
    for(size_t j=0; j<s.mid.size(); ++j)
    {
        const double a = p.rotor ? 0.0 : u_[i] + s.side*s.tw[j];
        p.mid.push_back(b.point(quarter(s, s.mid[j], s.c[j], a)));
        p.mid_chord.push_back(chord_dir(s, b.R, a));
        p.mid_c.push_back(s.c[j]);
    }
    return p;
}

void lifting_system::tubes(const model &m, std::vector<tube_shape> &t) const
{
    // the rotors as cylinders
    for(const surf &s : sf_)
        if(s.d.section.rotor)
        {
            const rigid_body &b = m.body(s.d.body);
            tube_shape q;
            q.a = b.point(s.node.front());
            q.b = b.point(s.node.back());
            q.Da = s.cn.front();
            q.Db = s.cn.back();
            q.body = s.d.body;
            q.ref = b.R*s.x0;
            t.push_back(q);
        }
}

}
