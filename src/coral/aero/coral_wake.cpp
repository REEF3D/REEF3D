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
#include "coral/aero/coral_wake.h"
#include "coral/aero/coral_rotor_aero.h"
#include "coral/core/coral_model.h"
#include <algorithm>
#include <cmath>

namespace coral {

double wake_sigma(double Ct, double k, double x_D)
{
    const double s = std::sqrt(1.0 - std::clamp(Ct, 0.0, 0.96));
    return k * std::max(x_D, 0.0) + 0.2 * std::sqrt(0.5 * (1.0 + s) / s);
}

double wake_centre_deficit(double Ct, double k, double x_D)
{
    Ct = std::clamp(Ct, 0.0, 0.96);
    const double sg = wake_sigma(Ct, k, x_D), cmax = 1.0 - std::sqrt(1.0 - Ct), q = 1.0 - Ct / (8.0 * sg * sg);
    return q > 0.0 ? std::min(1.0 - std::sqrt(q), cmax) : cmax;
}

double wake_deficit(double Ct, double k, double D, double x, double r)
{
    if(x <= 0.0 || Ct <= 0.0 || D <= 0.0)
        return 0.0;
    const double sg = wake_sigma(Ct, k, x / D) * D, e = r * r / (2.0 * sg * sg);
    return e > 40.0 ? 0.0 : wake_centre_deficit(Ct, k, x / D) * std::exp(-e);
}

double wake_added_ti(double Ct, double I0, double x_D)
{
    Ct = std::clamp(Ct, 0.0, 0.96);
    const double a = 0.5 * (1.0 - std::sqrt(1.0 - Ct));
    if(a <= 0.0 || I0 <= 0.0)
        return 0.0;
    return 0.73 * std::pow(a, 0.8325) * std::pow(I0, 0.0325) * std::pow(std::max(x_D, 2.0), -0.32);
}

namespace {
struct rotor_source : wake_source
{
    const rotor_aero *a;
    explicit rotor_source(const rotor_aero *r) : a(r) {}
    void state(const model &m, double t, Vec3 &hub, double &R, double &T, double &rho) const override
    {
        std::vector<station_load> L;
        a->station_loads(m, t, L);
        hub = a->hub_centre(m);
        R = a->settings().R_tip;
        T = a->values(m, t, L).T;
        rho = a->settings().rho;
    }
};
// the part of a disc of radius R covered by a circle of radius Rw whose centre is d from the disc's
double overlap(double R, double Rw, double d)
{
    if(d >= R + Rw)
        return 0.0;
    if(d <= std::fabs(Rw - R))
        return Rw >= R ? 1.0 : Rw * Rw / (R * R);
    const double a = R * R * std::acos((d * d + R * R - Rw * Rw) / (2.0 * d * R)) + Rw * Rw * std::acos((d * d + Rw * Rw - R * R) / (2.0 * d * Rw)) - 0.5 * std::sqrt((-d + R + Rw) * (d + R - Rw) * (d - R + Rw) * (d + R + Rw));
    return a / (M_PI * R * R);
}
// unit vectors across d: to the left looking downwind (horizontal) and up
void across(const Vec3 &d, Vec3 &l, Vec3 &u)
{
    l = Vec3::UnitZ().cross(d);
    if(l.norm() < 1.0e-9)
        l = Vec3::UnitY();
    l.normalize();
    u = d.cross(l);
}
}  // namespace

wake_field::wake_field(std::shared_ptr<const wind_inflow> ambient, const wake_settings &s) : amb_(std::move(ambient)), set_(s) {}

int wake_field::add_rotor(const rotor_aero *a, const std::string &name)
{
    return add_source(std::make_unique<rotor_source>(a), name);
}

int wake_field::add_source(std::unique_ptr<wake_source> s, const std::string &name)
{
    src_.push_back(std::move(s));
    name_.push_back(name);
    rec_.emplace_back();
    pl_.emplace_back();
    return (int)src_.size() - 1;
}

std::shared_ptr<wind_inflow> wake_field::inflow(int self) const
{
    return std::make_shared<wake_inflow>(shared_from_this(), self);
}

// the state of rotor j at t: hub, mean wind direction, disc-averaged inflow (with the wakes of the others), Ct,
// the turbulence intensity with what upstream rotors add, the growth rate
wake_field::record wake_field::sample(const model &m, int j, double t) const
{
    record r;
    double R, T, rho;
    src_[j]->state(m, t, r.c, R, T, rho);
    r.t = t;
    r.D = 2.0 * R;
    r.d = amb_->mean_direction(r.c, t);
    Vec3 l, u;
    across(r.d, l, u);
    double U = (amb_->velocity(r.c, t) - deficit(j, r.c, t)).dot(r.d);
    for(int q = 0; q < 8; ++q)
    {
        const double a = 0.25 * M_PI * q;
        const Vec3 p = r.c + 0.7 * R * (std::cos(a) * l + std::sin(a) * u);
        U += (amb_->velocity(p, t) - deficit(j, p, t)).dot(r.d);
    }
    r.U = std::max(U / 9.0, 0.0);
    r.Ct = r.U > 1.0e-6 ? std::clamp(T / (0.5 * rho * M_PI * R * R * r.U * r.U), 0.0, 0.96) : 0.0;
    double Ip = 0.0;
    if(set_.added_ti && started_)
        for(int i = 0; i < size(); ++i)
        {
            if(i == j || rec_[i].empty())
                continue;
            const record &o = rec_[i].back();
            const Vec3 q = r.c - o.c;
            const double x = q.dot(o.d);
            if(x <= 0.0 || x > set_.length * o.D)
                continue;
            // weighted with the part of the disc inside the wake (radius 2 sigma)
            const double rr = (q - x * o.d).norm();
            Ip = std::max(Ip, wake_added_ti(o.Ct, set_.TI, x / o.D) * overlap(R, 2.0 * wake_sigma(o.Ct, o.k, x / o.D) * o.D, rr));
        }
    r.I = std::sqrt(set_.TI * set_.TI + Ip * Ip);
    r.k = set_.k >= 0.0 ? set_.k : 0.3837 * r.I + 0.003678;
    return r;
}

void wake_field::initialize(const model &m, double t0)
{
    for(auto &r : rec_)
        r.clear();
    for(auto &p : pl_)
        p.clear();
    started_ = false;
    // the rotors from upstream to downstream need the wakes of the others: a few sweeps
    for(int j = 0; j < size(); ++j)
        rec_[j].push_back(sample(m, j, t0));
    started_ = true;
    // developed wakes with meandering: the planes on the axis, a step of the convection apart
    auto planes = [&]()
    {
        if(!(set_.meander && set_.developed))
            return;
        for(int j = 0; j < size(); ++j)
        {
            const record &r = rec_[j][0];
            const double dx = std::max(set_.advection * r.U * set_.dt, 1.0e-3 * r.D);
            const int n = (int)std::floor(set_.length * r.D / dx);
            pl_[j].clear();
            for(int i = n; i >= 1; --i)
                pl_[j].push_back(plane{r.c + i * dx * r.d, r.d, Vec3::Zero(), r.Ct, r.U, set_.k_m >= 0.0 ? set_.k_m : r.k, r.D, i * dx});
        }
    };
    planes();
    for(int it = 0; it < 4; ++it)
    {
        for(int j = 0; j < size(); ++j)
            rec_[j][0] = sample(m, j, t0);
        planes();
    }
    t_rec_ = t0;
}

// the fluctuations of the ambient wind across the mean direction that move a plane: averaged over the cross-section
// of the wake and, along the wind, over filter wake diameters (the eddies smaller than that do not carry the wake)
Vec3 wake_field::transverse(const plane &p, double t) const
{
    Vec3 l, u;
    across(p.d, l, u);
    const double Rw = 2.0 * wake_sigma(p.Ct, p.k, p.x / p.D) * p.D, L = set_.filter * 2.0 * Rw;
    Vec3 v = Vec3::Zero();
    for(int a = -2; a <= 2; ++a)
    {
        const Vec3 c = p.c + 0.25 * a * L * p.d;
        v += amb_->velocity(c, t);
        for(int q = 0; q < 4; ++q)
        {
            const double b = 0.5 * M_PI * q;
            v += amb_->velocity(c + 0.7 * Rw * (std::cos(b) * l + std::sin(b) * u), t);
        }
    }
    v /= 25.0;
    return v - v.dot(p.d) * p.d;
}

void wake_field::commit(const model &m, double t, double dt)
{
    if(!started_)
        initialize(m, t - dt);
    if(t < t_rec_ + set_.dt - 1.0e-9)
        return;
    // the planes move over the time since the last record (their step: the interval of the records)
    const double h = t - t_rec_;
    t_rec_ = t;
    if(set_.meander)
        for(int j = 0; j < size(); ++j)
        {
            auto &P = pl_[j];
            for(plane &p : P)
            {
                const double Uc = set_.advection * p.U, Dw = 4.0 * wake_sigma(p.Ct, p.k, p.x / p.D) * p.D;
                const double al = 1.0 - std::exp(-2.0 * M_PI * Uc / (set_.filter * Dw) * h);
                p.vf += al * (transverse(p, t) - p.vf);
                p.c += (Uc * p.d + p.vf) * h;
                p.x += Uc * h;
            }
            size_t n0 = 0;
            while(n0 < P.size() && P[n0].x > set_.length * P[n0].D)
                ++n0;
            if(n0 > 0)
                P.erase(P.begin(), P.begin() + n0);
        }
    for(int j = 0; j < size(); ++j)
    {
        const record r = sample(m, j, t);
        auto &R = rec_[j];
        R.push_back(r);
        // records older than the longest travel time are not needed (the first one stands for the past)
        const double keep = set_.length * r.D / std::max(set_.advection * r.U, 0.1) + 10.0 * set_.dt;
        size_t n0 = 0;
        while(n0 + 2 < R.size() && R[n0 + 1].t < t - keep)
            ++n0;
        if(n0 > 0)
            R.erase(R.begin(), R.begin() + n0);
        if(set_.meander)
            pl_[j].push_back(plane{r.c, r.d, Vec3::Zero(), r.Ct, r.U, set_.k_m >= 0.0 ? set_.k_m : r.k, r.D, 0.0});
    }
}

wake_field::record wake_field::at(int j, double te) const
{
    const auto &R = rec_[j];
    if(te <= R.front().t)
        return R.front();
    if(te >= R.back().t)
        return R.back();
    size_t i = R.size() - 1;
    while(i > 0 && R[i - 1].t > te)
        --i;
    const record &a = R[i - 1], &b = R[i];
    const double w = (te - a.t) / (b.t - a.t);
    record r = a;
    r.t = te;
    r.c = a.c + w * (b.c - a.c);
    r.d = (a.d + w * (b.d - a.d)).normalized();
    r.Ct = a.Ct + w * (b.Ct - a.Ct);
    r.U = a.U + w * (b.U - a.U);
    r.k = a.k + w * (b.k - a.k);
    r.I = a.I + w * (b.I - a.I);
    return r;
}

// the deficit [m/s] of the wake of rotor j at p along d, from the state of the rotor when that part of the wake left it
double wake_field::steady(int j, const Vec3 &p, double t, Vec3 &d) const
{
    const auto &R = rec_[j];
    if(R.empty())
        return 0.0;
    record r = R.back();
    double x = (p - r.c).dot(r.d);
    if(x <= 0.0 || x > set_.length * r.D)
        return 0.0;
    for(int it = 0; it < 2; ++it)
    {
        const double te = t - x / std::max(set_.advection * r.U, 0.1);
        if(!set_.developed && te < R.front().t)
            return 0.0;
        r = at(j, te);
        x = (p - r.c).dot(r.d);
        if(x <= 0.0)
            return 0.0;
    }
    d = r.d;
    const Vec3 q = p - r.c;
    return r.U * wake_deficit(r.Ct, r.k, r.D, x, (q - x * r.d).norm());
}

double wake_field::meandering(int j, const Vec3 &p, Vec3 &d) const
{
    const auto &P = pl_[j];
    if(rec_[j].empty())
        return 0.0;
    const record &r = rec_[j].back();
    // from the rotor downstream: the rotor itself, then the planes from the newest to the oldest
    plane a{r.c, r.d, Vec3::Zero(), r.Ct, r.U, set_.k_m >= 0.0 ? set_.k_m : r.k, r.D, 0.0};
    double sa = (p - a.c).dot(a.d);
    if(sa <= 0.0)
        return 0.0;
    for(size_t i = P.size(); i-- > 0;)
    {
        const plane &b = P[i];
        const double sb = (p - b.c).dot(b.d);
        if(sb <= 0.0)
        {
            const double w = sa / (sa - sb);
            const Vec3 c = a.c + w * (b.c - a.c);
            const double x = a.x + w * (b.x - a.x), Ct = a.Ct + w * (b.Ct - a.Ct), U = a.U + w * (b.U - a.U), k = a.k + w * (b.k - a.k);
            d = a.d;
            const Vec3 q = p - c;
            return U * wake_deficit(Ct, k, a.D, x, (q - q.dot(d) * d).norm());
        }
        a = b;
        sa = sb;
    }
    return 0.0;
}

Vec3 wake_field::deficit(int self, const Vec3 &p, double t) const
{
    Vec3 s = Vec3::Zero();
    double q2 = 0.0;
    for(int j = 0; j < size(); ++j)
    {
        if(j == self)
            continue;
        Vec3 d = Vec3::UnitX();
        const double du = set_.meander ? meandering(j, p, d) : steady(j, p, t, d);
        if(du <= 0.0)
            continue;
        s += du * d;
        q2 += du * du;
    }
    if(set_.rss && q2 > 0.0)
        s *= std::sqrt(q2) / s.norm();
    return s;
}

bool wake_field::centre(int j, double x, Vec3 &c) const
{
    const auto &P = pl_[j];
    if(rec_[j].empty() || P.empty())
        return false;
    Vec3 ca = rec_[j].back().c;
    double xa = 0.0;
    for(size_t i = P.size(); i-- > 0;)
    {
        if(P[i].x >= x)
        {
            const double w = (x - xa) / std::max(P[i].x - xa, 1.0e-12);
            c = ca + w * (P[i].c - ca);
            return true;
        }
        ca = P[i].c;
        xa = P[i].x;
    }
    return false;
}

void wake_field::save_state(std::vector<double> &s) const
{
    s.push_back(started_ ? 1.0 : 0.0);
    s.push_back(t_rec_);
    for(int j = 0; j < size(); ++j)
    {
        s.push_back((double)rec_[j].size());
        for(const record &r : rec_[j])
        {
            s.push_back(r.t);
            for(int i = 0; i < 3; ++i)
                s.push_back(r.c(i));
            for(int i = 0; i < 3; ++i)
                s.push_back(r.d(i));
            s.push_back(r.Ct);
            s.push_back(r.U);
            s.push_back(r.I);
            s.push_back(r.k);
            s.push_back(r.D);
        }
        s.push_back((double)pl_[j].size());
        for(const plane &p : pl_[j])
        {
            for(int i = 0; i < 3; ++i)
                s.push_back(p.c(i));
            for(int i = 0; i < 3; ++i)
                s.push_back(p.d(i));
            for(int i = 0; i < 3; ++i)
                s.push_back(p.vf(i));
            s.push_back(p.Ct);
            s.push_back(p.U);
            s.push_back(p.k);
            s.push_back(p.D);
            s.push_back(p.x);
        }
    }
}

bool wake_field::load_state(const std::vector<double> &s, size_t &k)
{
    if(k + 2 > s.size())
        return false;
    started_ = s[k++] > 0.5;
    t_rec_ = s[k++];
    for(int j = 0; j < size(); ++j)
    {
        if(k >= s.size())
            return false;
        const size_t n = (size_t)s[k++];
        if(k + 12 * n > s.size())
            return false;
        rec_[j].assign(n, record());
        for(record &r : rec_[j])
        {
            r.t = s[k++];
            for(int i = 0; i < 3; ++i)
                r.c(i) = s[k++];
            for(int i = 0; i < 3; ++i)
                r.d(i) = s[k++];
            r.Ct = s[k++];
            r.U = s[k++];
            r.I = s[k++];
            r.k = s[k++];
            r.D = s[k++];
        }
        if(k >= s.size())
            return false;
        const size_t np = (size_t)s[k++];
        if(k + 14 * np > s.size())
            return false;
        pl_[j].assign(np, plane());
        for(plane &p : pl_[j])
        {
            for(int i = 0; i < 3; ++i)
                p.c(i) = s[k++];
            for(int i = 0; i < 3; ++i)
                p.d(i) = s[k++];
            for(int i = 0; i < 3; ++i)
                p.vf(i) = s[k++];
            p.Ct = s[k++];
            p.U = s[k++];
            p.k = s[k++];
            p.D = s[k++];
            p.x = s[k++];
        }
    }
    return true;
}

void wake_load::channel_names(std::vector<std::string> &c) const
{
    for(int j = 0; j < f_->size(); ++j)
    {
        for(const char *x : {"U", "dU", "Ct", "TI"})
            c.push_back(name_ + "_" + f_->rotor_name(j) + "_" + x);
        if(f_->settings().meander)
            for(const char *x : {"y", "z"})
                c.push_back(name_ + "_" + f_->rotor_name(j) + "_" + x);
    }
}

void wake_load::channel_values(const model &, double t, std::vector<double> &v) const
{
    for(int j = 0; j < f_->size(); ++j)
    {
        const wake_field::record &r = f_->last(j);
        v.push_back(r.U);
        v.push_back(f_->deficit(j, r.c, t).dot(r.d));
        v.push_back(r.Ct);
        v.push_back(r.I);
        if(f_->settings().meander)
        {
            Vec3 c, l, u;
            across(r.d, l, u);
            if(f_->centre(j, 5.0 * r.D, c))
            {
                const Vec3 q = c - r.c;
                v.push_back(q.dot(l));
                v.push_back(q.dot(u));
            }
            else
            {
                v.push_back(0.0);
                v.push_back(0.0);
            }
        }
    }
}

}  // namespace coral
