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

#include"coral/acoustic/coral_acoustic_kernel.h"
#include"coral/core/coral_parallel.h"
#include<algorithm>
#include<atomic>
#include<cmath>
#include<limits>
#include<stdexcept>
#include<utility>

namespace coral
{

fwh_strength strength(fwh_surface kind, const fwh_panel &q, const Vec3 &U, double c0, double rho0)
{
    if(kind == fwh_surface::volume) return {0.0, q.p*q.dS*q.n};
    const double vn = (q.v - U).dot(q.n);
    const bool body = kind != fwh_surface::transpiration;
    double Un = body ? vn : 0.0;
    Vec3 F = body ? Vec3(q.p*q.n) : Vec3::Zero();
    if(kind != fwh_surface::impermeable)
    {
        const double rho = rho0 + q.p/(c0*c0);
        const Vec3 u = q.u - U;
        const double w = u.dot(q.n) - vn;
        Un += rho/rho0*w;
        F += rho*w*u;
    }
    return {rho0*Un*q.dS, F*q.dS};
}

fwh_kernel::fwh_kernel(double c0, double rho0, double dto) : c0_(c0), rho0_(rho0), dto_(dto)
{
    if(!(c0 > 0.0) || !(rho0 > 0.0) || !(dto > 0.0))
        throw std::runtime_error("fwh_kernel: sound speed, density and time step must be > 0");
}

int fwh_kernel::add_surface(fwh_surface kind, int panels)
{
    if(nstep_ > 0) throw std::runtime_error("fwh_kernel: a surface after the first step");
    if(panels < 0) throw std::runtime_error("fwh_kernel: number of panels < 0");
    kind_.push_back(kind);
    first_.push_back(np_);
    np_ += panels;
    return (int)kind_.size() - 1;
}

int fwh_kernel::add_observer(const Vec3 &x, const Vec3 &v)
{
    obs_.emplace_back();
    add_image((int)obs_.size() - 1, x, v, 1.0);
    return (int)obs_.size() - 1;
}

void fwh_kernel::add_image(int o, const Vec3 &x, const Vec3 &v, double weight)
{
    if(nstep_ > 0) throw std::runtime_error("fwh_kernel: an observer after the first step");
    point q;
    q.x = x;
    q.v = v;
    q.w = weight;
    obs_.at(o).push_back((int)pt_.size());
    pt_.push_back(std::move(q));
}

void fwh_kernel::add_mirror(int o, double z, double weight)
{
    const point &q = pt_[obs_.at(o).at(0)];
    const Vec3 x(q.x(0), q.x(1), 2.0*z - q.x(2)), v(q.v(0), q.v(1), -q.v(2));
    add_image(o, x, v, weight);
}

void fwh_kernel::set_medium_velocity(const Vec3 &U)
{
    if(nstep_ > 0) throw std::runtime_error("fwh_kernel: the medium velocity after the first step");
    U_ = U;
}

void fwh_kernel::step(double tau, const std::vector<fwh_panel> &panels)
{
    if((int)panels.size() != np_) throw std::runtime_error("fwh_kernel: wrong number of panels");
    if(nstep_ > 0 && !(tau > tau_[nlev - 1])) throw std::runtime_error("fwh_kernel: the source time does not increase");

    if(nstep_ == 0)
    {
        k0_ = (long)std::floor(tau/dto_);
        tref_ = tau;
        for(auto &l : lev_) l.assign((size_t)nval*np_, 0.0);
        for(point &q : pt_)
        {
            // to the frame of the water, which coincides with that of the input at tref
            q.x += q.v*tref_;
            q.v -= U_;
            if(!(q.v.norm() < c0_)) throw std::runtime_error("fwh_kernel: an observer moves faster than sound");
            q.smp.assign((size_t)3*nsmp*np_, 0.0);
            q.sig.assign(2*kind_.size(), {});
        }
    }

    for(int l = 0; l + 1 < nlev; ++l)
    {
        std::swap(lev_[l], lev_[l + 1]);
        tau_[l] = tau_[l + 1];
    }
    tau_[nlev - 1] = tau;

    std::vector<double> &L = lev_[nlev - 1];
    for(size_t s = 0; s < kind_.size(); ++s)
    {
        const int e = s + 1 < kind_.size() ? first_[s + 1] : np_;
        for(int i = first_[s]; i < e; ++i)
        {
            const fwh_panel &q = panels[i];
            const Vec3 y = q.y - U_*(tau - tref_), v = q.v - U_;
            double *a = &L[(size_t)nval*i];
            if(kind_[s] == fwh_surface::volume)
            {
                for(int c = 0; c < 3; ++c) {a[c] = y(c); a[3 + c] = q.p*q.dS*q.n(c); a[7 + c] = 0.0;}
                a[6] = rho0_*q.Vt;
                a[7] = rho0_*q.V;
                continue;
            }
            if(kind_[s] == fwh_surface::quadrupole)
            {
                for(int c = 0; c < 3; ++c) a[c] = y(c);
                for(int c = 0; c < 6; ++c) a[3 + c] = q.T[c]*q.V;
                a[9] = 0.0;
                continue;
            }
            const fwh_strength g = strength(kind_[s], q, U_, c0_, rho0_);
            for(int c = 0; c < 3; ++c) {a[c] = y(c); a[3 + c] = v(c); a[7 + c] = g.F(c);}
            a[6] = g.q;
        }
    }
    ++nstep_;
    if(nstep_ < nlev || np_ == 0)
        return;

    // time derivatives of v, rho0 Un dS and L dS at the middle source time: the polynomial through the five
    double d[nlev];
    const int m = nlev/2;
    for(int j = 0; j < nlev; ++j)
    {
        d[j] = 0.0;
        if(j == m)
        {
            for(int k = 0; k < nlev; ++k)
                if(k != m) d[j] += 1.0/(tau_[m] - tau_[k]);
            continue;
        }
        double w = 1.0/(tau_[j] - tau_[m]);
        for(int k = 0; k < nlev; ++k)
            if(k != j && k != m) w *= (tau_[m] - tau_[k])/(tau_[j] - tau_[k]);
        d[j] = w;
    }
    // of the second and third, for the volumes: from the coefficients of the polynomials that are 1 at one of the times
    for(int j = 0; j < nlev; ++j)
    {
        double c[nlev] = {1.0};
        int n = 0;
        for(int k = 0; k < nlev; ++k)
        {
            if(k == j) continue;
            const double x = tau_[k] - tau_[m], f = 1.0/(tau_[j] - tau_[k]);
            ++n;
            for(int i = n; i > 0; --i) c[i] = f*(c[i - 1] - (i < n ? x*c[i] : 0.0));
            c[0] *= -f*x;
        }
        d_[1][j] = d[j];
        d_[2][j] = 2.0*c[2];
        d_[3][j] = 6.0*c[3];
    }
    std::vector<double> dot((size_t)7*np_);
    for(int i = 0; i < np_; ++i)
        for(int c = 0; c < 7; ++c)
        {
            // differences to the middle value: a constant has no derivative, to the last digit
            const size_t q = (size_t)nval*i + 3 + c;
            const double b = lev_[m][q];
            double s = 0.0;
            for(int j = 0; j < nlev; ++j) s += d[j]*(lev_[j][q] - b);
            dot[(size_t)7*i + c] = s;
        }

    // every point has signals of its own: the threads do not meet
    std::atomic<bool> fast(false);
    parallel_for((int)pt_.size(), [&](int k)
    {
        arrive(pt_[k], dot);
        if(pt_[k].end == -1.0e300) fast = true;
        else if(nstep_ >= nlev + nsmp - 1) spread(pt_[k]);
    });
    if(fast) throw std::runtime_error("fwh_kernel: a panel moves towards an observer faster than sound");
}

// the sound of the middle source time at a point
void fwh_kernel::arrive(point &q, const std::vector<double> &dot) const
{
    const int slot = (int)((nstep_ - nlev)%nsmp);
    const double tau = tau_[nlev/2], fac = q.w/(4.0*M_PI), ic = 1.0/c0_, v2 = q.v.squaredNorm(), den = 1.0/(c0_*c0_ - v2);
    const double X[3] = {q.x(0) + q.v(0)*(tau - tref_), q.x(1) + q.v(1)*(tau - tref_), q.x(2) + q.v(2)*(tau - tref_)};
    const double *a = lev_[nlev/2].data(), *b = dot.data();
    double *s = q.smp.data() + 3*slot;
    bool ok = true;
    size_t f = 0;
    for(int i = 0; i < np_; ++i, a += nval, b += 7, s += 3*nsmp)
    {
        while(f + 1 < kind_.size() && i >= first_[f + 1]) ++f;
        double R[3] = {X[0] - a[0], X[1] - a[1], X[2] - a[2]};
        // |R + v T| = c0 T: where the sound meets the moving observer
        const double Rv = R[0]*q.v(0) + R[1]*q.v(1) + R[2]*q.v(2), R2 = R[0]*R[0] + R[1]*R[1] + R[2]*R[2];
        const double T = v2 > 0.0 ? (Rv + std::sqrt(Rv*Rv + (c0_*c0_ - v2)*R2))*den : std::sqrt(R2)*ic;
        for(int c = 0; c < 3; ++c) R[c] += q.v(c)*T;
        const double r = c0_*T, ir = 1.0/r;
        if(kind_[f] == fwh_surface::volume || kind_[f] == fwh_surface::quadrupole)
        {
            const double Y[3] = {a[0] + R[0], a[1] + R[1], a[2] + R[2]};
            s[0] = tau + T;
            if(kind_[f] == fwh_surface::volume) volume(i, Y, r, b, s + 1);
            else quadrupole(i, Y, r, s + 1);
            ok = ok && std::isfinite(s[1]);
            s[1] *= fac;
            s[2] *= fac;
            continue;
        }
        for(int c = 0; c < 3; ++c) R[c] *= ir;

        const double Mr = (a[3]*R[0] + a[4]*R[1] + a[5]*R[2])*ic, M2 = (a[3]*a[3] + a[4]*a[4] + a[5]*a[5])*ic*ic;
        ok = ok && Mr < 1.0;
        const double D = 1.0/(1.0 - Mr), fD = fac*ir*D*D;
        const double K = ((b[0]*R[0] + b[1]*R[1] + b[2]*R[2])*ic*r + c0_*(Mr - M2))*ir*D;
        const double Lr = a[7]*R[0] + a[8]*R[1] + a[9]*R[2], LM = (a[7]*a[3] + a[8]*a[4] + a[9]*a[5])*ic;
        const double Lrd = b[4]*R[0] + b[5]*R[1] + b[6]*R[2];
        s[0] = tau + T;
        s[1] = fD*(b[3] + a[6]*K);
        s[2] = fD*(Lrd*ic + (Lr - LM)*ir + Lr*K*ic);
    }
    if(!ok) q.end = -1.0e300;
}

// d^2/dt^2 [rho0 V/(r D)] and d/dt [Fr/(c0 r D)] + Fr/(r^2 D), D = dt/dtau = 1 + r'/c0 = 1 - Mr, at a place X that does not move, where the
// sound of the middle source time is
void fwh_kernel::volume(int i, const double *X, double r, const double *dot, double *part) const
{
    double q[4] = {r, 0.0, 0.0, 0.0}, v[3] = {};        // r and its derivatives over tau; velocity
    for(int j = 0; j < nlev; ++j)
    {
        if(j == nlev/2) continue;
        const double *y = &lev_[j][(size_t)nval*i], x0 = X[0] - y[0], x1 = X[1] - y[1], x2 = X[2] - y[2];
        const double e = std::sqrt(x0*x0 + x1*x1 + x2*x2) - r;
        for(int k = 1; k < 4; ++k) q[k] += d_[k][j]*e;
        for(int c = 0; c < 3; ++c) v[c] += d_[1][j]*(y[c] - lev_[nlev/2][(size_t)nval*i + c]);
    }
    const double *a = &lev_[nlev/2][(size_t)nval*i], ic = 1.0/c0_, Vt = a[6], V = a[7];
    const double D = 1.0 + q[1]*ic, D1 = q[2]*ic, D2 = q[3]*ic;
    if(!(D > 0.0)) {part[0] = part[1] = std::numeric_limits<double>::quiet_NaN(); return;}
    // f = 1/(r D) and its derivatives, those of V f
    const double n1 = q[1]*D + r*D1, n2 = q[2]*D + 2.0*q[1]*D1 + r*D2, f = 1.0/(r*D), f1 = -n1*f*f, f2 = (2.0*n1*n1*f - n2)*f*f;
    const double g1 = Vt*f + V*f1, g2 = dot[3]*f + 2.0*Vt*f1 + V*f2;
    part[0] = (g2 - g1*D1/D)/(D*D);
    // the force along r, which turns as the source moves
    double Fr = 0.0, Ft = 0.0, Fv = 0.0;
    for(int c = 0; c < 3; ++c) {const double e = (X[c] - a[c])/r; Fr += a[3 + c]*e; Ft += dot[c]*e; Fv += a[3 + c]*v[c];}
    Ft -= (Fv + Fr*q[1])/r;
    part[1] = (Ft*f + Fr*f1)*ic/D + Fr*f/r;
}

// 1/c0^2 d^2/dt^2 [A/(r D)], and 1/c0 d/dt [B/(r^2 D)] + B/(r^3 D), at X as above; A = Qrr, B = 3 Qrr - Qii
void fwh_kernel::quadrupole(int i, const double *X, double r, double *part) const
{
    // r, A, B at the middle time and their derivatives over tau
    double q[4] = {r, 0.0, 0.0, 0.0}, A[3] = {}, B[2] = {};
    for(int l = 0; l < nlev; ++l)
    {
        const int j = (l + nlev/2)%nlev;                        // the middle first: the others as differences from it
        const double *a = &lev_[j][(size_t)nval*i], x0 = X[0] - a[0], x1 = X[1] - a[1], x2 = X[2] - a[2], R2 = x0*x0 + x1*x1 + x2*x2;
        const double Qr = (a[3]*x0*x0 + a[4]*x1*x1 + a[5]*x2*x2 + 2.0*(a[6]*x1*x2 + a[7]*x2*x0 + a[8]*x0*x1))/R2, Qb = 3.0*Qr - (a[3] + a[4] + a[5]);
        if(l == 0) {A[0] = Qr; B[0] = Qb; continue;}
        const double e = std::sqrt(R2) - r;
        for(int k = 1; k < 4; ++k) q[k] += d_[k][j]*e;
        for(int k = 1; k < 3; ++k) A[k] += d_[k][j]*(Qr - A[0]);
        B[1] += d_[1][j]*(Qb - B[0]);
    }
    const double ic = 1.0/c0_, D = 1.0 + q[1]*ic, D1 = q[2]*ic, D2 = q[3]*ic;
    if(!(D > 0.0)) {part[0] = part[1] = std::numeric_limits<double>::quiet_NaN(); return;}
    // f = 1/(r D), h = f/r
    const double n1 = q[1]*D + r*D1, n2 = q[2]*D + 2.0*q[1]*D1 + r*D2, f = 1.0/(r*D), f1 = -n1*f*f, f2 = (2.0*n1*n1*f - n2)*f*f;
    const double g1 = A[1]*f + A[0]*f1, g2 = A[2]*f + 2.0*A[1]*f1 + A[0]*f2, h = f/r, h1 = (f1 - h*q[1])/r;
    part[0] = (g2 - g1*D1/D)/(D*D)*ic*ic;
    part[1] = (B[1]*h + B[0]*h1)*ic/D + B[0]*h/r;
}

// the signal between the second and the third of the last four arrivals of every panel
void fwh_kernel::spread(point &q) const
{
    const int s0 = (int)((nstep_ - nlev + 1)%nsmp);        // the slot of the oldest
    const int o[nsmp] = {3*s0, 3*((s0 + 1)%nsmp), 3*((s0 + 2)%nsmp), 3*((s0 + 3)%nsmp)};
    const bool first = nstep_ == nlev + nsmp - 1;
    double lo = -1.0e300, hi = 1.0e300, last = -1.0e300;
    for(int i = 0; i < np_; ++i)
    {
        const double *s = &q.smp[(size_t)3*nsmp*i];
        lo = std::max(lo, s[o[1]]);
        hi = std::min(hi, s[o[2]]);
        last = std::max(last, s[o[2]]);
    }
    if(first) q.begin = lo;
    q.end = hi;
    const size_t len = (size_t)std::max(0L, (long)std::floor(last/dto_) - k0_ + 1);
    for(auto &g : q.sig)
        if(g.size() < len) g.resize(len, 0.0);

    for(size_t f = 0; f < kind_.size(); ++f)
    {
        const int e = f + 1 < kind_.size() ? first_[f + 1] : np_;
        double *g0 = q.sig[2*f].data(), *g1 = q.sig[2*f + 1].data();
        for(int i = first_[f]; i < e; ++i)
        {
            const double *s = &q.smp[(size_t)3*nsmp*i];
            const double *a = s + o[0], *b = s + o[1], *c = s + o[2], *d = s + o[3];
            const long k1 = (long)std::floor(c[0]/dto_);
            long k = (long)std::floor(b[0]/dto_) + 1;       // b < t <= c: every observer time once
            if(k > k1) continue;
            const double ab = a[0] - b[0], cb = c[0] - b[0], db = d[0] - b[0];
            const double wa = 1.0/(ab*(ab - cb)*(ab - db)), wb = -1.0/(ab*cb*db), wc = 1.0/(cb*(cb - ab)*(cb - db)), wd = 1.0/(db*(db - ab)*(db - cb));
            for(; k <= k1; ++k)
            {
                const double x = (double)k*dto_ - b[0], xa = x - ab, xc = x - cb, xd = x - db;
                const double fa = wa*x*xc*xd, fb = wb*xa*xc*xd, fc = wc*x*xa*xd, fd = wd*x*xa*xc;
                g0[k - k0_] += fa*a[1] + fb*b[1] + fc*c[1] + fd*d[1];
                g1[k - k0_] += fa*a[2] + fb*b[2] + fc*c[2] + fd*d[2];
            }
        }
    }
}

std::vector<double> fwh_kernel::signal(int o, int surface, int part) const
{
    if(surface < 0 || surface >= surfaces() || part < 0 || part > 1) throw std::runtime_error("fwh_kernel: no such surface or part");
    std::vector<double> r;
    for(int k : obs_.at(o))
    {
        if(pt_[k].sig.empty()) continue;
        const std::vector<double> &g = pt_[k].sig[2*surface + part];
        if(g.size() > r.size()) r.resize(g.size(), 0.0);
        for(size_t m = 0; m < g.size(); ++m) r[m] += g[m];
    }
    return r;
}

std::vector<double> fwh_kernel::signal(int o) const
{
    std::vector<double> r;
    for(int s = 0; s < surfaces(); ++s)
        for(int part = 0; part < 2; ++part)
        {
            const std::vector<double> g = signal(o, s, part);
            if(g.size() > r.size()) r.resize(g.size(), 0.0);
            for(size_t m = 0; m < g.size(); ++m) r[m] += g[m];
        }
    return r;
}

bool fwh_kernel::complete_range(int o, double &begin, double &end) const
{
    begin = -1.0e300;
    end = 1.0e300;
    if(np_ > 0 && nstep_ < nlev + nsmp - 1) return false;
    for(int k : obs_.at(o))
    {
        begin = std::max(begin, pt_[k].begin);
        end = std::min(end, pt_[k].end);
    }
    return end > begin;
}

std::vector<double> fwh_kernel::complete_signal(int o, double &t0) const
{
    double b, e;
    t0 = 0.0;
    if(np_ == 0 || !complete_range(o, b, e)) return {};
    const long i0 = (long)std::floor(b/dto_) + 1 - k0_, i1 = (long)std::floor(e/dto_) - k0_;
    const std::vector<double> g = signal(o);
    t0 = (double)(k0_ + i0)*dto_;
    if(i1 < i0) return {};
    return std::vector<double>(g.begin() + i0, g.begin() + i1 + 1);
}

}
