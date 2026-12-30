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
#include"coral/io/coral_hull_propeller.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_parallel.h"
#include"coral/core/coral_state.h"
#include"coral/prop/coral_prop_effective.h"
#include<algorithm>
#include<cmath>
#include<cstdio>
#include<stdexcept>

namespace coral
{

namespace
{
    // radii over R at which the propeller's own velocity in the disc is taken; angles; distance of the two planes
    const double rings[] = {0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 1.0, 1.05, 1.1, 1.2, 1.35, 1.5, 1.75, 2.0, 2.5, 3.0};
    const int nring = 20, nturn = 13;
    const double apart = 0.25;

    // of a rise from 0 to 1 without a jump in its first two derivatives
    double rise(double q) {q = std::clamp(q, 0.0, 1.0); return q*q*q*(10.0 + q*(6.0*q - 15.0));}

    Vec3 below(const Vec3 &x) {return Vec3(x.x(), x.y(), -x.z());}

    double between(const double *x, const double *y, int n, double a)
    {
        if(a <= x[0]) return y[0];
        for(int i = 1; i < n; ++i) if(a <= x[i]) return y[i-1] + (a - x[i-1])/(x[i] - x[i-1])*(y[i] - y[i-1]);
        return y[n-1];
    }
}

hull_propeller::hull_propeller(const panel_mesh &hull, prop_load &prop, double rho, const hull_propeller_settings &s)
    : prop_(prop), rho_(rho), R_(prop.flow().geometry().tip_radius()), s_(s), hull_(hull)
{
    if(prop_.settings().thrust_deduction != 0.0) throw std::runtime_error("the propeller has a thrust_deduction already: this computes it");
    if(s_.looks < 1) throw std::runtime_error("looks: 1 or more");
    if(!(s_.core >= 0.0)) throw std::runtime_error("core over the radius of the propeller, 0 or more");
    const int st = prop_.settings().flow.steps, Z = prop_.flow().geometry().blades;
    s_.looks = std::min(s_.looks, std::max(1, st/Z));
    for(int j = s_.looks - 1; j >= 0; --j) when_.push_back(st - (int)std::lround((double)j*st/(Z*s_.looks)));
    const int n = hull_.size();
    X_.assign(n, Vec3::Zero()); Y_ = sum_ = X_;
    sumd_.assign(nr*na, Vec3::Zero()); old_ = new_ = sumd_;
    ua_.assign(nring, 0.0);
    prop_.after.push_back([this] {step();});
    prop_.outside = [this, more = prop_.outside](const Vec3 &x) -> Vec3
    {
        Vec3 v = more ? more(x) : Vec3::Zero();
        if(!any_) return v;
        const Vec3 X = prop_.inside(x);
        const int n = prop_.settings().flow.steps;
        const double w = rise((double)(steps_%n)/n);
        // at the end of a revolution the new field is the old one: solve() is called there
        return v + prop_.turned((1.0 - w)*a_.at(X, R_) + w*b_.at(X, R_));
    };
}

Vec3 hull_propeller::point(int i, double R)
{
    const double r = (0.2 + 0.1*(i/na))*R, t = 2.0*M_PI*(i%na)/na;
    return Vec3(0.0, r*std::sin(t), r*std::cos(t));
}

// (ux, ur, ut) at that point
Vec3 hull_propeller::polar(int i, const Vec3 &v)
{
    const double t = 2.0*M_PI*(i%na)/na, s = std::sin(t), c = std::cos(t);
    return Vec3(v.x(), v.y()*s + v.z()*c, v.y()*c - v.z()*s);
}

// over the disc, 0.2 to 1 R
double hull_propeller::mean(const std::vector<Vec3> &u) const
{
    double a = 0.0, b = 0.0;
    for(int k = 0; k <= 8; ++k)
    {
        const double r = 0.2 + 0.1*k, w = r*(k == 0 || k == 8 ? 0.5 : 1.0);
        for(int j = 0; j < na; ++j) a += w*u[k*na + j].x()/na;
        b += w;
    }
    return a/b;
}

std::vector<Vec3> hull_propeller::plane(const VecX &s) const
{
    std::vector<Vec3> u(nr*na);
    parallel_for(nr*na, [&](int i) {u[i] = polar(i, A_.transpose()*hull_.velocity(s, o_ + A_*point(i, R_)));});
    return u;
}

void hull_propeller::start_table()
{
    std::vector<double> r, t;
    for(int k = 0; k < nr; ++k) r.push_back(0.2 + 0.1*k);
    for(int j = 0; j < na; ++j) t.push_back(2.0*M_PI*j/na);
    std::string msg;
    for(auto *f : {&a_, &b_})
    {
        if(!f->set(r, t, f == &a_ ? old_ : new_, msg)) throw std::runtime_error(name() + ": " + msg);
        f->free_of_divergence(true);
    }
    any_ = true;
}

void hull_propeller::write(const std::string &file, const std::string &what, const std::vector<Vec3> &u) const
{
    std::FILE *f = std::fopen(file.c_str(), "w");
    if(!f) throw std::runtime_error(name() + ": cannot write " + file);
    std::fprintf(f, "# REEF3D::CORAL %s: %s\n# r/R  theta [deg] from the top, clockwise seen from behind  ux ur ut over the speed of the water far ahead (coral_prop_inflow.h)\n", name().c_str(), what.c_str());
    const bool right = prop_.flow().geometry().right;           // a left-handed propeller is computed as its mirror image
    for(int k = 0; k < nr; ++k)
        for(int j = 0; j < na; ++j)
        {
            const Vec3 &q = u[k*na + (right ? j : (na - j)%na)];
            std::fprintf(f, "%.1f %5.1f %10.6f %10.6f %10.6f\n", 0.2 + 0.1*k, 360.0*j/na, q.x(), q.y(), right ? q.z() : -q.z());
        }
    std::fclose(f);
}

void hull_propeller::initialize(const model&, double)
{
    steps_ = 0;
    seen_ = nT_ = 0;
    any_ = false;
    sumT_ = change_ = wi_ = wc_ = 0.0;
    o_ = prop_.there(Vec3::Zero());
    for(int k = 0; k < 3; ++k) A_.col(k) = prop_.turned(Vec3::Unit(k));
    if(!(o_.z() + R_ < 0.0)) throw std::runtime_error(name() + ": the propeller is not below the water, z = 0");
    const int n = hull_.size();
    in_.assign(n, 0.0);
    const double ahead = prop_.flow().geometry().blade_grid(8, 4).at(8, 0).x();    // leading edge of the root
    int in = 0;
    for(int i = 0; i < n; ++i)
    {
        X_[i] = A_.transpose()*(hull_.at(i).c - o_);
        Y_[i] = A_.transpose()*(below(hull_.at(i).c) - o_);
        // in the water that the blades sweep, or through their plane; the end of the boss may lie inside the hub
        const panel &q = hull_.at(i);
        double lo = 1e30, hi = -1e30, ra = 1e30, rb = 0.0;
        for(int k = 0; k < q.nv; ++k)
        {
            const Vec3 Q = A_.transpose()*(q.v[k] - o_);
            const double r = std::hypot(Q.y(), Q.z());
            lo = std::min(lo, Q.x()); hi = std::max(hi, Q.x()); ra = std::min(ra, r); rb = std::max(rb, r);
        }
        const double hub = 1.5*prop_.flow().geometry().root_radius();
        in += lo < 0.05*R_ && hi > -0.05*R_ && ra < R_ && rb > hub;
        if(hi > ahead && std::hypot(X_[i].y(), X_[i].z()) < hub) in_[i] = lo >= ahead ? 1.0 : (hi - ahead)/(hi - lo);
    }
    if(in) throw std::runtime_error(name() + ": the hull reaches into the disc of the propeller (" + std::to_string(in) + " panels)");
    su_ = hull_.sources(std::vector<Vec3>(n, A_.col(0)));
    vu_ = hull_.on_hull(su_);
    if(!s_.save_wake.empty())
    {
        std::vector<Vec3> u = plane(su_);
        for(Vec3 &q : u) q.x() += 1.0;
        write(s_.save_wake, "potential flow about the hull in the plane of the propeller, without boundary layer and waves", u);
    }
    for(auto *a : {&sum_, &sumd_, &old_, &new_}) std::fill(a->begin(), a->end(), Vec3::Zero());
    std::fill(ua_.begin(), ua_.end(), 0.0);
    // the propeller starts from its steady solution: a blade passage of it
    const int Z = prop_.flow().geometry().blades;
    for(int j = 0; j < s_.looks; ++j) look(2.0*M_PI*j/(Z*s_.looks));
    sumT_ = -prop_.flow().blades().F(0);
    nT_ = 1;
    solve();
}

void hull_propeller::look(double turned)
{
    const int n = hull_.size(), nd = nr*na, nu = 2*nring*nturn;
    std::vector<double> u(nu);
    parallel_for(n + nd + nu, [&](int i)
    {
        auto v = [&](const Vec3 &X) {return prop_.flow().velocity(X, s_.core*R_, turned, false);};
        if(i < n)
        {
            // far away the single blades are not felt (they fall with the power 5 and more of R/r): one look of a revolution will do
            if(far(i) && seen_ + 1 < s_.looks) return;
            const Vec3 a = v(X_[i]);
            sum_[i] += hull_.mirror() ? Vec3(A_*a + below(A_*v(Y_[i]))) : Vec3(A_*a);
        }
        else if(i < n + nd) sumd_[i - n] += below(A_*v(A_.transpose()*(below(o_ + A_*point(i - n, R_)) - o_)));
        else
        {
            const int k = i - n - nd, ring = k/(2*nturn);
            const double t = 2.0*M_PI*(k%nturn + 0.25)/nturn, r = rings[ring]*R_;
            u[k] = v(Vec3((k/nturn)%2 ? apart*R_ : -apart*R_, r*std::sin(t), r*std::cos(t))).x();
        }
    });
    for(int k = 0; k < nu; ++k) ua_[k/(2*nturn)] += u[k]/(2*nturn);
    ++seen_;
}

void hull_propeller::step()
{
    const int n = prop_.settings().flow.steps;
    ++steps_;
    sumT_ -= prop_.flow().blades().F(0);
    ++nT_;
    const int k = (int)((steps_ - 1)%n) + 1;
    if(std::find(when_.begin(), when_.end(), k) != when_.end()) look(0.0);
    if(k == n) solve();
}

void hull_propeller::solve()
{
    const int n = hull_.size();
    const double U = prop_.advance();
    const Vec3 Us = U*A_.col(0);
    std::vector<Vec3> v(n);
    for(int i = 0; i < n; ++i) v[i] = sum_[i]/(far(i) ? 1 : seen_);
    const VecX sp = hull_.sources(v);
    const hull_potential::load a = hull_.force(U*su_ + sp, v, rho_), b = hull_.force(sp, std::vector<Vec3>(n, Us), rho_);
    std::vector<Vec3> V0(n), V = hull_.on_hull(sp);
    for(int i = 0; i < n; ++i) {V0[i] = Us + U*vu_[i]; V[i] += V0[i] + v[i];}
    const hull_potential::load c = hull_.pressures(V, rho_, &in_), d = hull_.pressures(V0, rho_, &in_);     // the change on the end in the hub
    const Vec3 E = c.F - d.F, F = a.F + b.F - E, M = a.M + b.M - (c.M - d.M) - o_.cross(F);
    F_ = A_.transpose()*F;
    M_ = A_.transpose()*M;
    drag_ = F_.x();
    dragp_ = (hull_.pressures(V, rho_).F - hull_.pressures(V0, rho_).F - E).dot(A_.col(0));
    thrust_ = sumT_/nT_;

    // the disc
    std::vector<Vec3> u = plane(sp);
    for(int i = 0; i < nr*na; ++i) if(hull_.mirror()) u[i] += polar(i, A_.transpose()*sumd_[i])/seen_;
    const double wi = mean(u)/U;
    std::vector<double> circle(nr, 0.0), rr(nr), own(nring);
    for(int i = 0; i < nr*na; ++i) circle[i/na] += u[i].x()/na;
    for(int k = 0; k < nr; ++k) rr[k] = 0.2 + 0.1*k;
    for(int k = 0; k < nring; ++k) own[k] = ua_[k]/seen_;
    if(!s_.interaction) std::fill(u.begin(), u.end(), Vec3::Zero());
    double wc = 0.0;
    const prop_inflow *wake = prop_.settings().wake.get();
    std::vector<Vec3> w(nr*na, Vec3::UnitX());                  // nominal
    if(wake)
    {
        const double sy = prop_.flow().geometry().right ? 1.0 : -1.0;
        auto at = [&](const Vec3 &X) {const Vec3 q = wake->at(Vec3(X.x(), sy*X.y(), X.z()), R_); return Vec3(q.x(), sy*q.y(), q.z());};
        for(int i = 0; i < nr*na; ++i) w[i] = polar(i, at(point(i, R_)));
        const prop_effective e([&](double r)
        {
            double s = 0.0;
            for(int j = 0; j < 72; ++j) s += at(Vec3(0.0, r*std::sin(M_PI*j/36.0), r*std::cos(M_PI*j/36.0))).x()/72.0;
            return U*s;
        }, [&](double r) {return between(rings, own.data(), nring, r/R_) + (s_.interaction ? between(rr.data(), circle.data(), nr, r/R_) : 0.0);},
        prop_.flow().geometry().root_radius(), 3.0*R_, 600);
        std::vector<Vec3> c(nr*na);
        for(int i = 0; i < nr*na; ++i) c[i] = Vec3(e.added(rr[i/na]*R_), 0.0, 0.0);
        wc = mean(c)/U;
        if(s_.contraction) for(int i = 0; i < nr*na; ++i) u[i] += c[i];
    }
    change_ = std::fabs(wi - wi_) + std::fabs(wc - wc_);
    wi_ = wi;
    wc_ = wc;
    old_ = new_;
    new_ = u;
    start_table();
    if(!s_.save_effective.empty())
    {
        for(int i = 0; i < nr*na; ++i) w[i] += new_[i]/U;
        write(s_.save_effective, "effective wake, nominal one with what the hull and the contraction add", w);
    }
    std::fill(sum_.begin(), sum_.end(), Vec3::Zero());
    std::fill(sumd_.begin(), sumd_.end(), Vec3::Zero());
    std::fill(ua_.begin(), ua_.end(), 0.0);
    sumT_ = 0.0;
    seen_ = nT_ = 0;
}

void hull_propeller::eval(const model &m, double, VecX &f) const
{
    const int b = prop_.settings().body;
    if(b < 0 || !any_) return;
    m.add_force(f, b, prop_.there(Vec3::Zero()), prop_.turned(F_));
    m.add_moment(f, b, prop_.turned(M_));
}

void hull_propeller::channel_names(std::vector<std::string> &n) const
{
    for(const char *q : {"_hull_force", "_hull_force_p", "_t", "_wake_interaction", "_wake_contraction", "_wake_change"}) n.push_back(prop_.name() + q);
}

void hull_propeller::channel_values(const model&, double, std::vector<double> &v) const
{
    for(double q : {drag_, dragp_, deduction(), wi_, wc_, change_}) v.push_back(q);
}

void hull_propeller::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.i(steps_); o.i(seen_); o.i(nT_); o.d(sumT_);
    for(double q : {drag_, dragp_, thrust_, wi_, wc_, change_}) o.d(q);
    o.m(F_); o.m(M_); o.m(o_); o.m(A_);
    o.vd(ua_);
    for(const auto *a : {&sum_, &sumd_, &old_, &new_}) for(const Vec3 &x : *a) o.m(x);
}

bool hull_propeller::load_state(const std::vector<double> &v, size_t &k)
{
    state_in o{v, k};
    o.i(steps_); o.i(seen_); o.i(nT_); o.d(sumT_);
    for(double *q : {&drag_, &dragp_, &thrust_, &wi_, &wc_, &change_}) o.d(*q);
    Vec3 at = Vec3::Zero();
    Mat3 A = Mat3::Identity();
    o.m(F_); o.m(M_); o.m(at); o.m(A);
    o.vd(ua_);
    for(auto *a : {&sum_, &sumd_, &old_, &new_}) for(Vec3 &x : *a) o.m(x);
    k = o.k;
    // the hull is where the first run had it, not where the ship is now
    if(!o.ok || (int)ua_.size() != nring) return false;
    o_ = at;
    A_ = A;
    const int n = hull_.size();
    for(int i = 0; i < n; ++i) {X_[i] = A_.transpose()*(hull_.at(i).c - o_); Y_[i] = A_.transpose()*(below(hull_.at(i).c) - o_);}
    su_ = hull_.sources(std::vector<Vec3>(n, A_.col(0)));
    vu_ = hull_.on_hull(su_);
    start_table();
    return true;
}

}
