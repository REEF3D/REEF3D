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
#include"coral/io/coral_slipstream.h"
#include"coral/aero/coral_stream_edge.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_parallel.h"
#include"coral/core/coral_state.h"
#include"coral/io/coral_hull_propeller.h"
#include"coral/prop/coral_prop_effective.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

namespace
{
    // thickness over the chord of a NACA four-digit section of the thickness 1, closed at the trailing edge
    double naca(double x) {return 10.0*(0.2969*std::sqrt(x) + x*(-0.1260 + x*(-0.3516 + x*(0.2843 - 0.1036*x))));}

    double between(const std::vector<double> &x, const std::vector<double> &y, double a)
    {
        if(x.empty()) return 0.0;
        if(a <= x.front()) return y.front();
        for(size_t i = 1; i < x.size(); ++i) if(a <= x[i]) return y[i-1] + (a - x[i-1])/(x[i] - x[i-1])*(y[i] - y[i-1]);
        return y.back();
    }

    // the mirror image in z = 0
    Vec3 below(const Vec3 &x) {return Vec3(x.x(), x.y(), -x.z());}

    // of the unit interval
    const double gx[5] = {0.0469100770, 0.2307653449, 0.5, 0.7692346551, 0.9530899230}, gw[5] = {0.1184634425, 0.2393143352, 0.2844444444, 0.2393143352, 0.1184634425};
}

slipstream::slipstream(lifting_system &foils, int surface, prop_load &prop, double rho, const slipstream_settings &s, const hull_propeller *hull)
    : foils_(foils), k_(surface), prop_(prop), rho_(rho), R_(prop.flow().geometry().tip_radius()), s_(s), h_(hull)
{
    const lifting_surface &d = foils_.surface(k_);
    if(d.section.rotor || !d.shape.empty()) throw std::runtime_error("slipstream: a foil with a polar is needed");
    if(s_.thickness < 0.0 || s_.thickness > 0.5) throw std::runtime_error("slipstream: thickness over the chord, 0 to 0.5");
    if(!(s_.core >= 0.0)) throw std::runtime_error("slipstream: core over the radius of the propeller, 0 or more");
    if(h_ && &h_->prop() != &prop_) throw std::runtime_error("slipstream: the hull is that of another propeller");
    n_ = d.n;
    if(s_.rate) gust_ = gust_lift(n_, s_.rate);
    for(int i = 0; i < k_; ++i) i0_ += foils_.surface(i).n;
    // looks at the propeller: over one blade passage, 8 of them or more; over a revolution where a passage is no whole number of steps
    const int st = prop_.settings().flow.steps, Z = prop_.flow().geometry().blades, m = st%Z ? st : st/Z;
    for(int e = 1; e <= m/8; ++e) if(m%e == 0) every_ = e;
    count_ = m/every_;
    prop_.after.push_back([this] {step();});
    if(s_.one_way) return;
    prop_.outside = [this, more = prop_.outside](const Vec3 &x) -> Vec3
    {
        const double q = std::min(1.0, (double)steps_/prop_.settings().flow.steps);
        Vec3 v = q*q*q*(10.0 + q*(6.0*q - 15.0))*from_foil(x);
        if(more) v += more(x);
        return v;
    };
}

void slipstream::place(const model &m)
{
    const lifting_system::planform p = foils_.shape(m, k_);
    X_.resize(n_*lines); x_ = X_; along_.resize(n_); c_.resize(n_); w_.resize(n_);
    for(int j = 0; j < n_; ++j)
    {
        along_[j] = -p.mid_chord[j].normalized();
        c_[j] = p.mid_c[j];
        w_[j] = (p.node[j+1] - p.node[j]).norm();
        for(int l = 0; l < lines; ++l)
        {
            x_[j*lines + l] = p.mid[j] + (0.25*l - 0.25)*c_[j]*along_[j];
            X_[j*lines + l] = prop_.inside(x_[j*lines + l]);
        }
    }
    node_.resize(n_ + 1);
    for(int j = 0; j <= n_; ++j) node_[j] = prop_.inside(p.node[j] - 0.25*p.c[j]*p.chord[j].normalized());
}

double slipstream::radius(double x) const {return x <= 0.0 || rx_.empty() ? 1.0 : between(rx_, rc_, x);}
double slipstream::speed(double x) const {return prop_.through() + between(rx_, ru_, x);}

Vec3 slipstream::stream(const Vec3 &X, double turned) const
{
    const double k = 1.0/radius(X.x()), r = std::hypot(X.y(), X.z());
    Vec3 v = prop_.flow().velocity(Vec3(X.x(), k*X.y(), k*X.z()), s_.core*R_, turned, !h_);      // behind a ship its end is part of the hull
    if(r > 0.0)
    {
        const Vec3 around(0.0, X.z()/r, -X.y()/r);
        v += (k - 1.0)*v.dot(around)*around;
    }
    return v;
}

void slipstream::contract()
{
    rx_.clear(); rc_.clear(); ru_.clear();
    // means over the circle: as many points as give all places between two blades too (13 has no common divisor with the number of blades)
    const int na = 13, ns = 16, nd = 6;
    double x1 = 0.0;
    for(const Vec3 &X : X_) x1 = std::max(x1, X.x());
    if(!(x1 > 0.0)) return;
    auto at = [&](double x, double r, int a) {const double th = 2.0*M_PI*(a + 0.25)/na; return Vec3(x, r*std::sin(th), r*std::cos(th));};
    // the distances grow with the square: at the disc the velocity outwards is large
    std::vector<double> side(ns*na), disc(nd*5*na);
    parallel_for((int)(side.size() + disc.size()), [&](int i)
    {
        if(i < ns*na)
        {
            const double q = (i/na + 0.5)/ns;
            const Vec3 X = at(q*q*x1, R_, i%na), v = prop_.flow().velocity(X, s_.core*R_, 0.0, !h_);
            side[i] = (v.y()*X.y() + v.z()*X.z())/R_;
        }
        else
        {
            const int j = i - ns*na, k = j/na;
            disc[j] = prop_.flow().velocity(at((k/5 + 1.0)/nd*x1, R_*std::sqrt(gx[k%5]), j%na), s_.core*R_, 0.0, !h_).x();
        }
    });
    std::vector<double> xs(1, 0.0), out(1, 0.0);
    for(int k = 0; k < ns; ++k)
    {
        double u = 0.0;
        for(int a = 0; a < na; ++a) u += side[k*na + a]/na;
        xs.push_back(std::pow((k + 1.0)/ns, 2)*x1);
        out.push_back(out.back() + u*(xs[k+1] - xs[k]));
    }
    // (at the propeller itself: half of what is far behind, about that at the first place)
    rx_.push_back(0.0); rc_.push_back(1.0); ru_.push_back(0.0);
    for(int k = 0; k < nd; ++k)
    {
        double u = 0.0;
        for(int j = 0; j < 5; ++j) for(int a = 0; a < na; ++a) u += gw[j]/na*disc[(k*5 + j)*na + a];
        const double x = (k + 1.0)/nd*x1, q = 1.0 + 2.0*between(xs, out, x)/(R_*std::max(prop_.through() + u, 1.0e-9));
        rx_.push_back(x);
        rc_.push_back(s_.contraction ? std::sqrt(std::clamp(q, 0.25, 1.5)) : 1.0);
        ru_.push_back(u);
    }
    ru_[0] = ru_[1];
}

std::vector<Vec3> slipstream::look(double turned) const
{
    std::vector<Vec3> v(X_.size());
    parallel_for((int)v.size(), [&](int i) {v[i] = stream(X_[i], turned);});
    return v;
}

void slipstream::step()
{
    ++steps_;
    if(s_.rate) rate();
    if(steps_%every_) return;
    past_.push_back(look(0.0));
    while((int)past_.size() > count_) past_.pop_front();
}

Mat3 slipstream::turn() const
{
    Mat3 T;
    for(int k = 0; k < 3; ++k) T.col(k) = prop_.turned(Vec3::Unit(k));
    return T;
}

Vec3 slipstream::wake(const Vec3 &X) const
{
    // a left-handed propeller is computed as its mirror image
    const double y = prop_.flow().geometry().right ? 1.0 : -1.0;
    const Vec3 q = prop_.settings().wake->at(Vec3(X.x(), y*X.y(), X.z()), R_);
    return Vec3(q.x() - 1.0, y*q.y(), q.z());
}

void slipstream::water()
{
    const int n = (int)X_.size(), Z = prop_.flow().geometry().blades, looks = 4, na = 13;
    const double V = prop_.advance();
    const hull_potential &H = h_->hull();
    const Mat3 A = h_->axes();
    const Vec3 o = h_->centre();
    // of the hull as it answers to the propeller, and of the propeller's image; the boss belongs to the hull, as in coral_hull_propeller
    auto near = [&](const Vec3 &X) -> Vec3
    {
        const Vec3 x = o + A*X;
        Vec3 v = A.transpose()*H.velocity(h_->answer(), x);
        if(H.mirror()) for(int j = 0; j < looks; ++j)
            v += A.transpose()*below(A*prop_.flow().velocity(A.transpose()*(below(x) - o), s_.core*R_, 2.0*M_PI*j/(Z*looks), false))/looks;
        return v;
    };
    near_.resize(n);
    parallel_for(n, [&](int i) {near_[i] = near(X_[i]);});
    wake_.assign(n, Vec3::Zero());
    if(!prop_.settings().wake) return;

    // means over circles in the middle of the foil: of the wake as it would go on without a propeller, of the propeller's velocities and the hull's answer
    double xm = 0.0;
    for(int j = 0; j < n_; ++j) xm += X_[j*lines + 2].x()/n_;
    std::vector<double> r{0.0}, un, ro, own;
    while(r.back() < 3.5) r.push_back(r.back() + 0.05);
    for(double x = 0.2; x < 3.05; x *= 1.15) ro.push_back(x);
    un.assign(r.size(), 0.0);
    auto circle = [&](double q, int a, int m) {const double t = 2.0*M_PI*(a + 0.25)/m; return Vec3(xm, q*R_*std::sin(t), q*R_*std::cos(t));};
    for(size_t k = 0; k < r.size(); ++k) for(int a = 0; a < 72; ++a) un[k] += V*(1.0 + wake(circle(r[k], a, 72)).x())/72.0;
    std::vector<double> q(ro.size()*na);
    parallel_for((int)q.size(), [&](int i) {const Vec3 X = circle(ro[i/na], i%na, na); q[i] = stream(X).x() + near(X).x();});
    own.assign(ro.size(), 0.0);
    for(size_t i = 0; i < q.size(); ++i) own[i/na] += q[i]/na;
    const prop_effective e([&](double x) {return between(r, un, x/R_);}, [&](double x) {return between(ro, own, x/R_);}, prop_.flow().geometry().root_radius(), 3.0*R_, 600);
    for(int i = 0; i < n; ++i)
    {
        // the water came from the radius r0: inside of the stream it was as much farther out as the stream is narrower, outside the same area is missing
        const Vec3 &X = X_[i];
        const double c = radius(X.x()), x = std::hypot(X.y(), X.z())/R_, x0 = x < c ? x/c : std::sqrt(x*x + 1.0 - c*c), k = x > 1e-9 ? x0/x : 1.0;
        wake_[i] = V*wake(Vec3(X.x(), k*X.y(), k*X.z()));
        wake_[i].x() += between(r, un, x) - between(r, un, x0) + e.added(x*R_);
    }
}

void slipstream::answer()
{
    const hull_potential &H = h_->hull();
    const int n = H.size();
    const Mat3 A = h_->axes(), T = turn();
    const Vec3 o = h_->centre();
    std::vector<Vec3> v(n);
    parallel_for(n, [&](int i) {v[i] = A*(T.transpose()*from_foil(prop_.there(A.transpose()*(H.at(i).c - o))));});
    const VecX s = H.sources(v);
    parallel_for((int)X_.size(), [&](int i) {back_[i] = A.transpose()*H.velocity(s, o + A*X_[i]);});
    const hull_potential::load a = H.force(h_->sources() + s, v, rho_), b = H.force(s, h_->around(), rho_);
    const Vec3 F = a.F + b.F;
    Fh_ = A.transpose()*F;
    Mh_ = A.transpose()*(a.M + b.M - o.cross(F));
}

void slipstream::rate()
{
    const int np = s_.rate, Z = prop_.flow().geometry().blades, st = prop_.settings().flow.steps;
    std::vector<Vec3> n(n_);
    for(int j = 0; j < n_; ++j) n[j] = (X_[j*lines + lines - 1] - X_[j*lines]).cross(node_[j+1] - node_[j]).normalized();
    std::vector<double> w(n_*np);
    parallel_for(n_*np, [&](int i)
    {
        const int j = i/np;
        const Vec3 &a = X_[j*lines], &b = X_[j*lines + lines - 1];
        w[i] = stream(a + gust_.at(i%np)*(b - a)).dot(n[j]);
    });
    lift_.push_back(gust_.step(w, along_u_, c_, prop_.dt()));
    while((int)lift_.size() > (st%Z ? st : st/Z)) lift_.pop_front();
    std::vector<prop_volume> p(n_);
    Vec3 sum = Vec3::Zero();
    for(int j = 0; j < n_; ++j)
    {
        double mean = 0.0;
        for(const auto &x : lift_) mean += x[j]/lift_.size();
        const Vec3 F = rho_*w_[j]*(lift_.back()[j] - mean)*n[j];
        sum += F;
        p[j] = {prop_.there(X_[j*lines + 1]), 0.0, 0.0, -prop_.turned(F)};
    }
    rate_ = prop_.flow().geometry().right ? sum.y() : -sum.y();
    if(listener) listener(prop_.time(), p);
}

void slipstream::initialize(const model &m, double t0)
{
    steps_ = turns_ = 0;
    v_.clear(); g_.clear(); src_.clear();
    jet_ = slipstream_effect();
    foils_.set_slipstream(k_, jet_);
    place(m);
    for(const Vec3 &X : X_)
        if(!(X.x() > 0.0)) throw std::runtime_error(name() + ": the propeller " + prop_.name() + " must be ahead of the foil");
    contract();
    // the propeller starts from its steady solution: the blade passage before it is known
    past_.clear();
    for(int i = 1; i <= count_; ++i) past_.push_back(look(-2.0*M_PI*(count_ - i)*every_/prop_.settings().flow.steps));
    wake_.assign(X_.size(), Vec3::Zero());
    near_ = back_ = wake_;
    Fh_ = Mh_ = Vec3::Zero();
    if(h_) water();
    pass_on(m, t0, true);
    foils_.initialize(m, t0);
    pass_on(m, t0, false);
    if(h_ && s_.answer) for(int i = 0; i < 4; ++i) {answer(); pass_on(m, t0, i == 1);}
    if(s_.rate) {gust_.reset(); lift_.clear(); rate_ = 0.0;}
}

// what the edge of the stream does to the velocities that the elements induce on each other
void slipstream::edge(const model &m, double t)
{
    jet_.edge_p.clear(); jet_.edge_q.clear();
    jet_.speed.assign(n_, 1.0);
    foils_.set_slipstream(k_, jet_);
    double x = 0.0, x4 = 0.0, c = 0.0;
    for(int j = 0; j < n_; ++j) {x += X_[j*lines + 2].x()/n_; x4 += X_[j*lines + 1].x()/n_; c += c_[j]/n_;}
    const double Rc = R_*radius(x), U = speed(x), V = std::max(prop_.through(), 0.02*U);
    // behind a ship too: the jump at the edge is what the propeller adds, the shear of the wake is spread over all of the water
    if(!s_.width || !(U > 0.0)) return;
    bool in = false;
    for(int j = 0; j < n_; ++j)
    {
        int k = 0;
        for(int i = 0; i < 16; ++i) {const Vec3 X = node_[j] + (i + 0.5)/16.0*(node_[j+1] - node_[j]); k += std::hypot(X.y(), X.z()) < Rc;}
        jet_.speed[j] = 1.0 + (U/V - 1.0)*k/16.0;
        in = in || k;
    }
    if(!in) return;
    lifting_system::result r;
    foils_.solve(m, t, r);
    stream_edge::shape s;
    s.start = prop_.there(Vec3::Zero());
    s.axis = prop_.turned(Vec3::UnitX());
    s.radius = Rc;
    s.at = x4;
    s.scale = c;
    s.length = x4 + std::max(12.0*c, 6.0*R_);
    s.mirror = foils_.mirror();
    s.plane = r.plane[k_];
    s.side = r.P[i0_ + n_/2].z() >= s.plane ? 1.0 : -1.0;
    std::vector<stream_edge::horseshoe> h;
    std::vector<Vec3> p;
    for(int j = 0; j < n_; ++j) {const auto &a = r.v[i0_ + j]; h.push_back({a.a, a.b, a.ua, a.ub}); p.push_back(r.P[i0_ + j]);}
    for(int j = 0; j < n_; ++j) p.push_back(p[j] + 0.25*c_[j]*(h[j].ua + h[j].ub));     // half a chord behind, as the angle of attack is taken
    const std::vector<Vec3> v = stream_edge(s, (U*U - V*V)/(U*U + V*V)).answer(h, p);
    jet_.edge_p.assign(v.begin(), v.begin() + n_*n_);
    jet_.edge_q.assign(v.begin() + n_*n_, v.end());
}

void slipstream::pass_on(const model &m, double t, bool renew)
{
    // the mean over the last looks, global
    std::vector<Vec3> u(X_.size(), Vec3::Zero());
    for(const auto &p : past_) for(size_t i = 0; i < u.size(); ++i) u[i] += p[i];
    for(Vec3 &x : u) x = prop_.turned(x)/(double)past_.size();
    // what the ship adds: of a potential flow (g), and all of it (e)
    std::vector<Vec3> g(u.size(), Vec3::Zero()), e = g;
    if(h_) for(size_t i = 0; i < u.size(); ++i) {g[i] = prop_.turned(near_[i] + back_[i]); e[i] = g[i] + prop_.turned(wake_[i]);}
    const Vec3 down = prop_.turned(Vec3::UnitX());
    jet_.p.resize(n_); jet_.q.resize(n_);
    jet_.F.assign(n_, Vec3::Zero());
    double S = 0.0;
    u_ = 0.0;
    for(int j = 0; j < n_; ++j)
    {
        jet_.p[j] = u[j*lines + 1];
        jet_.q[j] = u[j*lines + 3];
        if(h_) {jet_.p[j] += e[j*lines + 1]; jet_.q[j] += e[j*lines + 3];}
        u_ += c_[j]*w_[j]*u[j*lines + 1].dot(down);
        S += c_[j]*w_[j];
    }
    u_ /= S;
    if(renew) edge(m, t);
    foils_.set_slipstream(k_, jet_);
    lifting_system::result r;
    foils_.solve(m, t, r);
    v_.assign(r.v.begin() + i0_, r.v.begin() + i0_ + n_);
    g_.assign(r.gamma.data() + i0_, r.gamma.data() + i0_ + n_);
    plane_ = r.plane[k_];
    along_u_.resize(n_);
    for(int j = 0; j < n_; ++j) along_u_[j] = (r.s[k_].U + u[j*lines + 2] + e[j*lines + 2]).dot(along_[j]);
    // the sources of the thickness and the force on them
    src_.clear();
    drag_ = 0.0;
    if(!(s_.thickness > 0.0)) return;
    const int nc = 12;
    for(int j = 0; j < n_; ++j)
    {
        const Vec3 *q = &u[j*lines], *qg = &g[j*lines], *qe = &e[j*lines];
        auto on = [](const Vec3 *q, double x) -> Vec3 {const int l = std::min(lines - 2, (int)(x*(lines - 1))); const double y = x*(lines - 1) - l; return (1.0 - y)*q[l] + y*q[l+1];};
        const double len = w_[j]*r.cut[i0_ + j];
        double x0 = 0.0, f0 = 0.0;
        for(int i = 1; i <= nc; ++i)
        {
            const double x = 0.5*(1.0 - std::cos(M_PI*i/nc)), xm = 0.5*(x + x0);
            const double f = i==nc ? 0.0 : (h_ ? Vec3(r.s[k_].U + on(q, x) + on(qe, x)) : Vec3(r.s[k_].U + on(q, x))).dot(along_[j])*c_[j]*s_.thickness*naca(x);
            const source a{x_[j*lines] + xm*c_[j]*along_[j], (f - f0)*len};
            src_.push_back(a);
            const Vec3 F = h_ ? Vec3(-rho_*a.m*(on(q, xm) + on(qg, xm))) : Vec3(-rho_*a.m*on(q, xm));
            jet_.F[j] += F;
            drag_ += F.dot(down);
            x0 = x;
            f0 = f;
        }
    }
    foils_.set_slipstream(k_, jet_);
}

Vec3 slipstream::from_foil(const Vec3 &x) const
{
    auto part = [&](const Vec3 &p) -> Vec3
    {
        Vec3 v = Vec3::Zero();
        for(size_t j = 0; j < v_.size(); ++j)
        {
            const auto &a = v_[j];
            v += g_[j]*horseshoe_velocity(p, a.a, a.b, a.ua, a.ub, a.rc, a.rb, a.wa, a.wb);
        }
        for(const source &s : src_)
        {
            const Vec3 d = p - s.x;
            const double r = std::max(d.norm(), 1.0e-9);
            v += s.m/(4.0*M_PI*r*r*r)*d;
        }
        return v;
    };
    Vec3 v = part(x);
    if(const double im = foils_.mirror(); im != 0.0)
    {
        const Vec3 q = part(Vec3(x.x(), x.y(), 2.0*plane_ - x.z()));
        v += im*Vec3(q.x(), q.y(), -q.z());
    }
    return v;
}

void slipstream::commit(const model &m, double t, double)
{
    place(m);
    const long n = steps_/prop_.settings().flow.steps;
    const bool renew = n > turns_;
    if(renew) {turns_ = n; contract();}
    if(renew && h_)
    {
        water();
        if(s_.answer) answer();
    }
    pass_on(m, t, renew);
}

void slipstream::eval(const model &m, double, VecX &f) const
{
    const int b = prop_.settings().body;
    if(!h_ || b < 0) return;
    m.add_force(f, b, prop_.there(Vec3::Zero()), prop_.turned(Fh_));
    m.add_moment(f, b, prop_.turned(Mh_));
}

void slipstream::channel_names(std::vector<std::string> &n) const
{
    for(const char *q : {"_slip_u", "_slip_radius", "_slip_drag", "_slip_back"}) n.push_back(foils_.surface(k_).name + q);
    if(h_) for(const char *q : {"_hull_side", "_hull_along", "_hull_yaw", "_water"}) n.push_back(foils_.surface(k_).name + q);
    if(s_.rate) n.push_back(foils_.surface(k_).name + "_rate");
}

void slipstream::channel_values(const model&, double, std::vector<double> &v) const
{
    double x = 0.0, back = 0.0;
    for(int j = 0; j < n_; ++j) x += X_[j*lines + 2].x()/n_;
    for(int a = 0; a < 12; ++a) back += from_foil(prop_.there(0.7*R_*Vec3(0.0, std::sin(M_PI*a/6.0), std::cos(M_PI*a/6.0)))).dot(prop_.turned(Vec3::UnitX()))/12.0;
    for(double q : {u_, radius(x), drag_, back}) v.push_back(q);
    if(h_)
    {
        double u = 0.0, S = 0.0;
        for(int j = 0; j < n_; ++j) {const int i = j*lines + 1; u += c_[j]*w_[j]*(wake_[i] + near_[i] + back_[i]).x(); S += c_[j]*w_[j];}
        for(double q : {prop_.flow().geometry().right ? Fh_.y() : -Fh_.y(), Fh_.x(), Mh_.z(), prop_.advance() + u/S}) v.push_back(q);
    }
    if(s_.rate) v.push_back(rate_);
}

void slipstream::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.i(steps_); o.i(turns_); o.d(plane_); o.d(u_); o.d(drag_);
    o.vd(rx_); o.vd(rc_); o.vd(ru_); o.vd(g_); o.vd(jet_.speed);
    for(const Vec3 &x : X_) o.m(x);
    for(const auto *a : {&jet_.p, &jet_.q, &jet_.F, &jet_.edge_p, &jet_.edge_q}) o.list(*a, [&](const Vec3 &x) {o.m(x);});
    o.list(past_, [&](const std::vector<Vec3> &p) {for(const Vec3 &x : p) o.m(x);});
    o.list(v_, [&](const lifting_system::result::vortex &a) {o.m(a.a); o.m(a.b); o.m(a.ua); o.m(a.ub); for(double q : {a.rc, a.rb, a.wa, a.wb}) o.d(q);});
    o.list(src_, [&](const source &a) {o.m(a.x); o.d(a.m);});
    if(h_)
    {
        for(const auto *a : {&wake_, &near_, &back_}) for(const Vec3 &x : *a) o.m(x);
        o.m(Fh_); o.m(Mh_);
    }
    if(!s_.rate) return;
    gust_.save_state(v);
    o.vd(along_u_); o.d(rate_);
    for(const Vec3 &x : node_) o.m(x);
    o.vd(c_); o.vd(w_);
    o.list(lift_, [&](const std::vector<double> &x) {o.vd(x);});
}

bool slipstream::load_state(const std::vector<double> &v, size_t &k)
{
    state_in o{v, k};
    o.i(steps_); o.i(turns_); o.d(plane_); o.d(u_); o.d(drag_);
    o.vd(rx_); o.vd(rc_); o.vd(ru_); o.vd(g_); o.vd(jet_.speed);
    X_.assign(n_*lines, Vec3::Zero());
    for(Vec3 &x : X_) o.m(x);
    auto number = [&](size_t most) {double q = 0.0; o.d(q); if(!(q >= 0.0 && q <= (double)most)) o.ok = false; return o.ok ? (size_t)q : 0;};
    for(auto *a : {&jet_.p, &jet_.q, &jet_.F, &jet_.edge_p, &jet_.edge_q}) {a->assign(number((size_t)n_*n_), Vec3::Zero()); for(Vec3 &x : *a) o.m(x);}
    past_.assign(number(count_), std::vector<Vec3>(X_.size(), Vec3::Zero()));
    for(auto &p : past_) for(Vec3 &x : p) o.m(x);
    v_.assign(number(n_), lifting_system::result::vortex{});
    for(auto &a : v_) {o.m(a.a); o.m(a.b); o.m(a.ua); o.m(a.ub); for(double *q : {&a.rc, &a.rb, &a.wa, &a.wb}) o.d(*q);}
    src_.assign(number(100*n_), source{});
    for(source &a : src_) {o.m(a.x); o.d(a.m);}
    if(h_)
    {
        for(auto *a : {&wake_, &near_, &back_}) {a->assign(n_*lines, Vec3::Zero()); for(Vec3 &x : *a) o.m(x);}
        o.m(Fh_); o.m(Mh_);
    }
    if(s_.rate)
    {
        if(!gust_.load_state(v, o.k)) return false;
        o.vd(along_u_); o.d(rate_);
        node_.assign(n_ + 1, Vec3::Zero());
        for(Vec3 &x : node_) o.m(x);
        o.vd(c_); o.vd(w_);
        lift_.assign(number((size_t)prop_.settings().flow.steps), {});
        for(auto &x : lift_) {o.vd(x); if((int)x.size() != n_) o.ok = false;}
        if((int)along_u_.size() != n_ || (int)c_.size() != n_ || (int)w_.size() != n_) return false;
    }
    k = o.k;
    const size_t n = n_, e = jet_.edge_p.size();
    if(!o.ok || jet_.p.size() != n || jet_.q.size() != n || jet_.F.size() != n || jet_.speed.size() != n || jet_.edge_q.size() != e || (e && e != n*n)
       || g_.size() != v_.size() || past_.empty()) return false;
    foils_.set_slipstream(k_, jet_);
    return true;
}

}
