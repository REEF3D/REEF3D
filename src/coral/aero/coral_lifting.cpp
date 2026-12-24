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
    if(!flip)
        return af.coefficients(x, re);
    airfoil_coef c = af.coefficients(std::fabs(x), re);
    // the camber goes over to the other side within +-2 deg
    const double f = std::clamp(x/(2.0*deg), -1.0, 1.0);
    c.cl *= f;
    c.cm *= f;
    return c;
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

// ---- the system

lifting_system::lifting_system(std::shared_ptr<const wind_inflow> f, double rho, image_plane pl, double zp, const std::string &name)
    : flow_(std::move(f)), rho_(rho), plane_(pl), zp_(zp), name_(name)
{
}

void lifting_system::add(const model &m, const lifting_surface &d)
{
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
    for(double c : d.chord)
        if(c < 0.0) throw std::runtime_error("chords must not be negative");
    if(!(d.mean_chord() > 0.0)) throw std::runtime_error("the surface has no area");
    if(d.section.rotor ? d.section.k.empty() : d.section.af.tables.empty())
        throw std::runtime_error("the section has no coefficients");

    const rigid_body &b = m.body(d.body);
    surf s;
    s.d = d;
    s.i0 = n_;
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
    n_ += d.n;
    s.d.section.find_stall();
    sf_.push_back(std::move(s));
    started_ = false;
    const lifting_control &c = d.control;
    u_.push_back(c.kind==lifting_control::fixed ? c.value : (c.kind==lifting_control::table && !c.v.empty() ? c.v.front() : 0.0));
    integ_.push_back(0.0);
    gam_ = VecX::Zero(n_);
    drop_.assign(n_, 0.0);
    wake_.assign(n_, 1.0);
}

void lifting_system::coupled_bodies(std::vector<int> &b) const
{
    for(const surf &s : sf_)
        if(s.d.body >= 0 && std::find(b.begin(), b.end(), s.d.body)==b.end())
            b.push_back(s.d.body);
}

Vec3 lifting_system::chord_dir(const surf &s, const Mat3 &R, double a) const
{
    return R*turn(s.x0, s.s, a);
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
            u = wrap_angle(std::atan2(V.dot(yc), V.dot(xc)) - drive*c.value);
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

void lifting_system::solve(const model &m, double t, result &r) const
{
    const int N = n_, S = (int)sf_.size();
    r.s.assign(S, surface_result());
    r.F.assign(N, Vec3::Zero());
    r.M.assign(N, Vec3::Zero());
    r.P.assign(N, Vec3::Zero());
    r.alpha.assign(N, 0.0);
    r.drop.assign(N, 0.0);
    r.wake.assign(N, 1.0);
    r.gamma = VecX::Zero(N);
    r.iterations = 0;
    r.residual = 0.0;
    r.converged = true;

    // geometry and undisturbed flow
    struct elem {Vec3 P, Q, a, b, ua, ub, s, xc, yc, V0; double c, L, f, omega, rc, rb, wa, wb; int is; bool rotor, whole; const lifting_section *sec; double nu;};
    std::vector<elem> E(N);
    double side = 0.0;      // the side of the plane the surfaces are on: that of the largest part of their area
    if(plane_ != image_plane::none)
        for(const surf &s : sf_)
            side += s.area*((m.body(s.d.body).point(s.centre).z() >= zp_) ? 1.0 : -1.0);
    side = side >= 0.0 ? 1.0 : -1.0;
    auto below = [&](const Vec3 &p) {return side*(p.z() - zp_);};    // > 0: in the medium
    double Vmax = 0.0;
    std::vector<double> u(S);
    for(int k=0; k<S; ++k)
    {
        const surf &s = sf_[k];
        const rigid_body &b = m.body(s.d.body);
        const lifting_control &ct = s.d.control;
        u[k] = ct.kind==lifting_control::table ? interp(ct.t, ct.v, t) : u_[k];
        const Vec3 sp = b.R*s.s;
        auto rel = [&](const Vec3 &pb) -> Vec3 {return flow_->velocity(b.point(pb), t) - b.point_velocity(pb);};
        std::vector<Vec3> nd(s.node.size()), ul(s.node.size());
        for(size_t j=0; j<nd.size(); ++j)
        {
            nd[j] = b.point(s.node[j]);
            Vec3 d = rel(s.node[j]);
            if(plane_ != image_plane::none) d.z() = 0.0;
            const double q = d.norm();
            ul[j] = q > 1.0e-9 ? Vec3(d/q) : Vec3(-(b.R*s.x0));
        }
        for(int j=0; j<s.d.n; ++j)
        {
            elem &e = E[s.i0 + j];
            e.is = k;
            e.sec = &s.d.section;
            e.rotor = s.d.section.rotor;
            e.whole = s.d.section.whole;
            e.nu = s.d.nu;
            e.P = b.point(s.mid[j]);
            e.s = sp;
            e.c = s.c[j];
            e.L = s.w[j];
            e.rb = 0.1*s.d.mean_chord();
            e.rc = std::max(e.rb, *std::max_element(s.w.begin(), s.w.end()));
            e.omega = e.rotor ? u[k] : 0.0;
            e.xc = -chord_dir(s, b.R, e.rotor ? 0.0 : u[k] + s.tw[j]);
            e.yc = sp.cross(e.xc);
            // the filament runs from the upper to the lower node (vorticity against s: lift along s x V)
            const int hi = s.sgn > 0.0 ? j + 1 : j, lo = s.sgn > 0.0 ? j : j + 1;
            e.a = nd[hi]; e.b = nd[lo]; e.ua = ul[hi]; e.ub = ul[lo];
            e.Q = e.rotor ? e.P : Vec3(e.P + 0.5*e.c*e.xc);
            e.f = e.wa = e.wb = 1.0;
            if(plane_ != image_plane::none)
            {
                // an element that crosses the plane is cut there: a node beyond it would put its leg's image on the
                // points of the neighbours
                const double h1 = below(e.a), h2 = below(e.b);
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
            e.V0 = rel(b.to_body(e.P));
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
                const double q = std::min(below(e.a), below(e.b));
                if(e.f > 0.0 && q < h) {h = q; top = s.i0 + j;}
            }
            if(top >= 0)
            {
                elem &e = E[top];
                const double x = std::clamp(h/(0.15*std::max(e.c, 1.0e-9)), 0.0, 1.0), w = x*x*(3.0 - 2.0*x);
                const double ha = below(e.a), hb = below(e.b);
                if(ha != hb) (ha < hb ? e.wa : e.wb) = w;
            }
        }
        r.s[k].U = rel(s.centre);
    }
    if(Vmax < 1.0e-6)
        return;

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
            const Vec3 q = horseshoe_velocity(Vec3(p.x(), p.y(), 2.0*zp_ - p.z()), e.a, e.b, e.ua, e.ub, core, ci, e.wa, e.wb);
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
            A[i*N+j] = w(E[i].P, E[j], own ? 0.0 : E[j].rc, own ? 0.0 : E[j].rb, E[j].rb);
            if(!own) C[i*N+j] = w(E[i].Q, E[j], E[j].rc, E[j].rb, E[j].rb);
            else if(E[i].rotor) C[i*N+j] = A[i*N+j];
            else
            {
                // half a chord behind the line along the own wake, between the element's two legs also with sweep: beside
                // them, or on the turned chord, short elements would lose their hold. The section's own bound vortex as
                // an endless line is in its polar already
                const Vec3 u = 0.5*(E[i].ua + E[i].ub);
                const Vec3 p = E[i].P + 0.5*E[i].c/std::max((u - u.dot(E[i].s)*E[i].s).norm(), 0.5)*u;
                C[i*N+j] = w(p, E[j], 0.0, 0.0, 0.0);
                if(i==j) C[i*N+j] -= bound_2d(p, E[i].a, E[i].b);
            }
        }

    std::vector<double> dGdV(N), dGda(N), dGdb(N), Vn(N);
    std::vector<Vec3> eV(N), eL(N);
    auto flow = [&](const VecX &g, const std::vector<Vec3> &B, int i) -> Vec3
    {
        Vec3 v = E[i].V0;
        for(int j=0; j<N; ++j) v += g(j)*B[i*N+j];
        return v - v.dot(E[i].s)*E[i].s;
    };
    // behind stall: weights of the angles of attack along the own surface, a Gaussian of one chord
    std::vector<double> W(N*N, 0.0);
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
    // R = Gamma - Gamma_section; cl = cl_att(alpha) - (cl_att - cl)(alpha_mean), cl_att: cl held at its largest value
    // behind stall; from 35 to 60 deg over to cl(alpha_mean). attached (the start): cl_att alone with the wake of the
    // undisturbed flow: monotone, one solution
    const double da = 0.02*deg;
    const bool lagged = started_ && t >= tc_;
    std::vector<double> am(N, 0.0);
    // of the undisturbed flow: the wake of the attached start and the speed
    std::vector<double> wake0(N, 1.0), U0(N, 0.0);
    for(int i=0; i<N; ++i)
    {
        const Vec3 V = E[i].V0 - E[i].V0.dot(E[i].s)*E[i].s;
        U0[i] = V.norm();
        if(!E[i].rotor) wake0[i] = lifting_part(std::atan2(V.dot(E[i].yc), V.dot(E[i].xc)));
    }
    std::vector<double> Gs(N, 0.0);          // the section's circulation; g: that of the vortices, faded out in deep stall
    auto residual = [&](const VecX &g, VecX &R, bool attached)
    {
        for(int i=0; i<N; ++i)
        {
            const elem &e = E[i];
            // the speed at the quarter-chord line, the angle of attack half a chord behind it (its velocities induced by
            // the own legs are twice as large: with the speed from there too, a short element could hold itself)
            const Vec3 Va = flow(g, A, i), V = flow(g, C, i);
            const double q = std::max(Va.norm(), 1.0e-9), qc = std::max(V.norm(), 1.0e-9);
            Vn[i] = q;
            eV[i] = Va/q;
            eL[i] = e.s.cross(V)/(qc*qc);        // d alpha = eL.dV
            const double h = 0.5*e.c*e.f;
            dGdb[i] = 0.0;
            if(e.rotor)
            {
                const double k = std::fabs(e.omega)*0.5*e.c/q, sg = e.omega > 0.0 ? -1.0 : 1.0, dk = 1.0e-4;
                const double cl = e.sec->coef(k, 0.0).cl, clk = (e.sec->coef(k + dk, 0.0).cl - e.sec->coef(k - dk, 0.0).cl)/(2.0*dk);
                Gs[i] = sg*h*q*cl;
                dGdV[i] = sg*h*(cl - k*clk);
                dGda[i] = 0.0;
                r.alpha[i] = k;
            }
            else
            {
                const double a = std::atan2(V.dot(e.yc), V.dot(e.xc)), re = q*e.c/e.nu;
                // cl held at its largest value behind stall (flat: exactly zero slope there, not half of it at the edge)
                auto held = [&](double x) {return e.sec->coef(e.whole ? x : std::clamp(x, e.sec->a_min, e.sec->a_max), re).cl;};
                const bool flat = !e.whole && (a < e.sec->a_min || a > e.sec->a_max);
                const double cl = held(a), cla = flat ? 0.0 : (held(a + da) - held(a - da))/(2.0*da);
                Gs[i] = h*q*cl;
                dGdV[i] = h*cl;
                dGda[i] = h*q*cla;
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
                    for(int j=0; j<N; ++j)
                        if(W[i*N+j] != 0.0) a += W[i*N+j]*wrap_angle(r.alpha[j] - own);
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
    auto jacobian = [&](double shift)
    {
        for(int i=0; i<N; ++i)
        {
            for(int k=0; k<N; ++k) J(i, k) = -dGdV[i]*eV[i].dot(A[i*N+k]) - dGda[i]*eL[i].dot(C[i*N+k]);
            J(i, i) += 1.0 + shift;
            if(dGdb[i] != 0.0)
                for(int j=0; j<N; ++j)
                {
                    const double q = dGdb[i]*W[i*N+j];
                    if(q == 0.0) continue;
                    for(int k=0; k<N; ++k) J(i, k) -= q*eL[j].dot(C[j*N+k]);
                }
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
    auto run = [&](bool fresh)
    {
        G = fresh ? VecX(VecX::Zero(N)) : gam_;
        if(fresh && iterate(G, true, 0.0, 30) > 1.0e-6)
        {
            G.setZero();
            iterate(G, true, 0.2, 200);
        }
        const VecX G0 = G;
        err = iterate(G, false, 0.0, 8);
        const double big = (G - G0).cwiseAbs().maxCoeff(), ref = std::max(G0.cwiseAbs().maxCoeff(), 0.05*Vmax*cmax);
        if(err > 1.0e-9 || big > 0.2*ref)
        {
            G = G0;
            err = iterate(G, false, 0.2, 400);
        }
        VecX R(N);
        residual(G, R, false);
        // false solutions: a short element that holds itself across the flow by the velocity its own legs induce
        for(int i=0; i<N; ++i)
            if(Vn[i] > 3.0*U0[i] + 1.0e-3*Vmax) return false;
        return true;
    };
    if(!run(!started_) && started_ && !run(true)) err = std::max(err, 1.0);
    r.gamma = G;
    r.residual = err;
    r.converged = err < 1.0e-3;

    // forces
    for(int i=0; i<N; ++i)
    {
        const elem &e = E[i];
        const rigid_body &b = m.body(sf_[e.is].d.body);
        const Vec3 V = flow(G, A, i);
        const double q = V.norm(), x = r.alpha[i];
        const airfoil_coef cf = e.sec->coef(r.drop[i] != 0.0 || r.wake[i] < 1.0 ? am[i] : x, Vn[i]*e.c/e.nu);
        const double l = e.L*e.f;
        r.P[i] = e.P;
        r.F[i] = rho_*(e.f > 0.0 ? Gs[i]/e.f : 0.0)*l*e.s.cross(V) + 0.5*rho_*e.c*l*cf.cd*q*V;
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
        const Vec3 xc = -chord_dir(sf_[k], m.body(sf_[k].d.body).R, e.rotor ? 0.0 : u[k]);
        sr.alpha = std::atan2(Un.dot(e.s.cross(xc)), Un.dot(xc));
    }
}

void lifting_system::eval(const model &m, double t, VecX &f) const
{
    result r;
    solve(m, t, r);
    for(const surf &s : sf_)
    {
        if(s.d.body < 0) continue;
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
    for(size_t i=0; i<sf_.size(); ++i)
        u_[i] = target(m, sf_[i], (int)i, t0, -1.0);
    result r;
    solve(m, t0, r);
    gam_ = r.gamma;
    drop_ = r.drop;
    wake_ = r.wake;
    tc_ = t0;
    started_ = true;
}

void lifting_system::static_mode(const model &m, double t, bool on)
{
    if(on) initialize(m, t);
}

void lifting_system::commit(const model &m, double t, double dt)
{
    result r;
    solve(m, t, r);
    gam_ = r.gamma;
    drop_ = r.drop;
    wake_ = r.wake;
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
        u_[i] = target(m, sf_[i], (int)i, t, dt);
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
        const lifting_control &c = s.d.control;
        const double u = c.kind==lifting_control::table ? interp(c.t, c.v, t) : u_[i];
        v.push_back(s.d.section.rotor ? r.alpha[s.i0 + s.d.n/2] : q.alpha/deg);     // rotor: the spin ratio at mid-span
        v.push_back(s.d.section.rotor ? u*30.0/M_PI : u/deg);
        if(s.d.section.rotor) v.push_back(q.P);
    }
}

void lifting_system::save_state(std::vector<double> &s) const
{
    s.insert(s.end(), u_.begin(), u_.end());
    s.insert(s.end(), integ_.begin(), integ_.end());
    for(int i=0; i<n_; ++i) s.push_back(gam_(i));
    s.insert(s.end(), drop_.begin(), drop_.end());
    s.insert(s.end(), wake_.begin(), wake_.end());
    s.push_back(tc_);
}

bool lifting_system::load_state(const std::vector<double> &s, size_t &k)
{
    if(k + 2*sf_.size() + 3*n_ + 1 > s.size()) return false;
    for(double &x : u_) x = s[k++];
    for(double &x : integ_) x = s[k++];
    for(int i=0; i<n_; ++i) gam_(i) = s[k++];
    for(double &x : drop_) x = s[k++];
    for(double &x : wake_) x = s[k++];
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
        const double eta = 0.5*(1.0 - std::cos(M_PI*(double)j/s.d.n));
        p.node.push_back(b.point(s.node[j]));
        p.chord.push_back(chord_dir(s, b.R, p.rotor ? 0.0 : u_[i] + interp(s.d.eta, s.d.twist, eta)));
        p.c.push_back(s.cn[j]);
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
