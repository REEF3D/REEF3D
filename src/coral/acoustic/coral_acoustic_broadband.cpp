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
// REEF3D::CORAL: broadband sound of blades from models of what happens on a section (equations in the header).
#include"coral/acoustic/coral_acoustic_broadband.h"
#include"coral/acoustic/coral_acoustic_spectrum.h"
#include"coral/core/coral_parallel.h"
#include<algorithm>
#include<array>
#include<cmath>
#include<cstdio>
#include<fstream>
#include<sstream>
#include<stdexcept>

namespace coral
{

using cplx = std::complex<double>;
static const cplx I(0.0, 1.0);

namespace
{
    double sinc(double x) {return std::fabs(x) < 1e-4 ? 1.0 - x*x/6.0 : std::sin(x)/x;}

    // cubic Hermite interpolation over u = sqrt(x) up to x = 36: errors below 1e-9
    struct fresnel_table
    {
        static constexpr int n = 1500;
        static constexpr double h = 6.0/n;
        std::array<cplx, n + 1> f;
        static cplx slope(double u) {return 2.0/std::sqrt(2.0*M_PI)*std::exp(-I*u*u);}
        fresnel_table()
        {
            // Gauss-Legendre with 3 points per interval
            const double g = std::sqrt(0.6);
            f[0] = 0.0;
            for(int k = 0; k < n; ++k)
            {
                const double m = (k + 0.5)*h;
                f[k + 1] = f[k] + h/18.0*(5.0*slope(m - 0.5*h*g) + 8.0*slope(m) + 5.0*slope(m + 0.5*h*g));
            }
        }
        cplx at(double u) const
        {
            const int k = std::min(n - 1, (int)(u/h));
            const double q = u/h - k, p = 1.0 - q;
            return p*p*(1.0 + 2.0*q)*f[k] + q*q*(3.0 - 2.0*q)*f[k + 1] + h*q*p*(p*slope(k*h) - q*slope((k + 1)*h));
        }
    };
}

cplx sound_fresnel(double x)
{
    static const fresnel_table table;
    if(x <= 0.0) return 0.0;
    if(x < 36.0) return table.at(std::sqrt(x));
    // the rest to infinity by parts
    cplx s = 0.0, t = 1.0;
    for(int n = 0; n < 8; ++n) {s += t; t *= -(0.5 + n)/(I*x);}
    return cplx(0.5, -0.5) - std::exp(-I*x)/std::sqrt(2.0*M_PI*x)/I*s;
}

bool turbulence_noise::read(const std::string &file, std::string &msg)
{
    std::ifstream f(file);
    if(!f) {msg = "cannot read the file of the turbulence " + file; return false;}
    std::vector<row> t;
    std::string line;
    for(int n = 1; std::getline(f, line); ++n)
    {
        std::istringstream s(line.substr(0, line.find('#')));
        row q;
        std::string rest;
        if(!(s >> rest)) continue;
        s.clear();
        s.str(line.substr(0, line.find('#')));
        const std::string at = file + ", line " + std::to_string(n) + ": ";
        if(!(s >> q.q[0] >> q.q[1] >> q.q[2]) || (s >> rest)) {msg = at + "r/R, velocity [m/s], length [m]"; return false;}
        if(!(q.q[1] >= 0.0) || !(q.q[2] > 0.0)) {msg = at + "velocity >= 0, length > 0"; return false;}
        if(!t.empty() && !(q.q[0] > t.back().q[0])) {msg = at + "the radii must increase"; return false;}
        t.push_back(q);
    }
    if(t.empty()) {msg = file + ": no values"; return false;}
    table_ = t;
    return true;
}

double turbulence_noise::at(double place, int c) const
{
    if(table_.empty()) return 0.0;
    if(place <= table_.front().q[0]) return table_.front().q[c];
    for(size_t i = 1; i < table_.size(); ++i)
        if(const row &a = table_[i - 1], &b = table_[i]; place < b.q[0]) return a.q[c] + (b.q[c] - a.q[c])*(place - a.q[0])/(b.q[0] - a.q[0]);
    return table_.back().q[c];
}

cplx turbulence_noise::lift(double K, double M, double X, plate kind)
{
    const double be2 = 1.0 - M*M, mu = M*K/be2;
    // the limits at the edges are finite, but 0/0
    X = std::max(-0.999, std::min(0.999, X));
    if(kind == compact || (kind == automatic && mu < 0.4))
    {
        // the lift is at a quarter of the chord
        const double k = K/be2;
        return std::sqrt(1.0/(2.0*M_PI*k + 1.0/(1.0 + 2.4*k))/be2)*std::exp(-0.5*I*mu*(M - X));
    }
    const double t1 = mu*(1.0 - X), t3 = mu*(1.0 + X);
    const cplx back = std::exp(-2.0*I*t1);
    const cplx l1 = std::sqrt(2.0/((1.0 + M)*K*t1))/M_PI*sound_fresnel(2.0*t1);
    const cplx l2 = (I*(1.0 - back) + (1.0 - I)*(sound_fresnel(4.0*mu) - std::sqrt(2.0/(1.0 + X))*back*sound_fresnel(2.0*t3)))
                    /(M_PI*t1*std::sqrt(2.0*M_PI*(1.0 + M)*K));
    return l1 + l2;
}

cplx turbulence_noise::force(const sound_strip &q, double f, double X, double Y, const sound_medium &m) const
{
    const double U = q.W.norm(), b = 0.5*q.chord, w = 2.0*M_PI*f, u = velocity(q.place), ke = 0.7468/length(q.place);
    if(!(U > 0.0) || !(f > 0.0)) return 0.0;
    const double kx = w/U, ky = span_scale*w*Y/m.c0, k2 = (kx*kx + ky*ky)/(ke*ke);
    const double Phi = span_scale*4.0/(9.0*M_PI)*u*u/(ke*ke)*k2/std::pow(1.0 + k2, 7.0/3.0);
    return 4.0*M_PI*M_PI*m.rho*b*std::sqrt(2.0*U*q.span*Phi)*lift(w*b/U, U/m.c0, X);
}

std::string turbulence_noise::note(const sound_strip &q, double rate, double along, double) const
{
    char s[500];
    const double U = q.W.norm(), cut = rate*length(q.place)/along;
    std::snprintf(s, sizeof(s), "modelled: Amiet's theory, turbulence %.4g m/s, length %.4g m at %.2f R as given; against sound measured in air: sections 2.3 dB rms, a propeller 2.9 dB rms "
                  "(mean -1.9), none in water; too loud (2 to 6 dB) where f thickness/U > 0.5: above %.4g Hz; an eddy is cut by %.2f blades%s",
                  velocity(q.place), length(q.place), q.place, q.thickness > 0.0 ? 0.5*U/q.thickness : 0.0, cut,
                  cut > 1.0 ? ": humps at the harmonics of the blade rate are not in it, only their mean" : "");
    return s;
}

trailing_noise::trailing_noise(double trip) : trip_(trip)
{
    if(!(trip < 1.0)) throw std::runtime_error("trailing edge: the layers must become turbulent ahead of it, trip < 1");
}

double trailing_noise::wall_pressure(const sound_layer &a, double f)
{
    if(!(a.U > 0.0) || !(a.shear > 0.0) || !(f > 0.0)) return 0.0;
    const double D = a.delta/a.delta1, beta = std::max(0.0, std::min(21.0, a.gradient)), q = 2.0*M_PI*f*a.delta1/a.U;
    const double A = 3.7 + 1.5*beta, B = std::min(3.0, 19.0/std::sqrt(a.scales)) + 7.0, F = 4.76*std::pow(1.4/D, 0.75)*(0.375*A - 1.0), P = 0.8*std::pow(beta + 0.5, 0.75);
    // powers up to 35: by their logarithms
    const double top = std::log(2.82*D*D*(4.2*P/D + 1.0)*q*q) + A*std::log(6.13*std::pow(D, -0.75) + F);
    const double x = A*std::log(4.76*std::pow(q, 0.75) + F), y = B*std::log(8.8*std::pow(a.scales, -0.57)*q), m = std::max(x, y);
    return 2.0*M_PI*a.shear*a.shear*a.delta1/a.U*std::exp(top - m)/(std::exp(x - m) + std::exp(y - m));
}

cplx trailing_noise::lift(double K, double M, double X, double Y)
{
    const double be2 = 1.0 - M*M, mu = M*K/be2, kx = K/0.8, ka = mu*std::sqrt(std::max(0.0, 1.0 - be2*Y*Y));
    const double A = kx + mu*(M - X), B = kx + ka + M*mu, D = std::max(1e-12, ka + mu*X);
    const cplx c = 1.0 + I;
    return I/A*(c*std::sqrt(B/D)*sound_fresnel(2.0*D) + std::exp(2.0*I*A)*(1.0 - c*sound_fresnel(2.0*B)));
}

cplx trailing_noise::force(const sound_strip &q, double f, double X, double Y, const sound_medium &m) const
{
    const double U = q.W.norm(), b = 0.5*q.chord, w = 2.0*M_PI*f;
    if(!(U > 0.0) || !(f > 0.0)) return 0.0;
    const double G = wall_pressure(q.layer[0], f) + wall_pressure(q.layer[1], f);
    if(!(G > 0.0)) return 0.0;
    const double M = U/m.c0, K = w*b/U, kx = w/(0.8*U), r = w*Y/m.c0/kx, l = 0.62/(0.62*0.62 + r*r)/kx;
    // the phase about the leading edge
    return b*std::sqrt(2.0*q.span*l*G)*lift(K, M, X, Y)*std::exp(-2.0*I*M*K/(1.0 - M*M)*(M - X));
}

std::string trailing_noise::note(const sound_strip &q, double, double, double) const
{
    char s[1100];
    auto side = [](const sound_layer &a)
    {
        char t[160];
        if(!(a.U > 0.0)) return std::string("no turbulent layer");
        std::snprintf(t, sizeof(t), "layer %.3g m, displacement %.3g m, wall stress %.3g Pa, gradient %.2g", a.delta, a.delta1, a.shear, a.gradient);
        return std::string(t);
    };
    std::snprintf(s, sizeof(s), "modelled: Amiet's theory with an EMPIRICAL spectrum of the wall pressure (Rozenberg et al.); against sound measured in air: a section in two tunnels 2.7 dB rms (mean +0.6) and "
                  "3.0 dB rms (mean -1.9), none in water; not confirmed for a propeller: one in air, 0.3 m, Reynolds number 1e5, was 8 to 19 dB louder than this (1 to 4 kHz); about 2 dB too loud where the chord is "
                  "less than an eighth of the wave length; at %.2f R: face %s; back %s",
                  q.place, side(q.layer[0]).c_str(), side(q.layer[1]).c_str());
    return s;
}

cavitation_noise::cavitation_noise(int Z, double D, double n, formula kind, double from) : kind_(kind), q_(Z*std::pow(D, 4)*n*n*n)
{
    if(Z < 1 || !(D > 0.0) || !(n > 0.0) || !(from >= 0.0)) throw std::runtime_error("cavitation: blades, diameter and revolutions > 0, frequency >= 0");
    if(from == 0.0) from = kind == thruster ? 10000.0 : 50.0*n;
    // whole third octaves, or the lowest one would be too low
    from_ = sound_third_octaves(from, 1.1*from).front().f0;
}

double cavitation_noise::level(double f, double a) const
{
    return kind_ == thruster ? 133.0 + 10.0*std::log10(q_*a/f) : 163.0 + 10.0*std::log10(q_*a/(f*f));
}

double cavitation_noise::source(const sound_strip &q, double f) const
{
    return q.swept > 0.0 && f > from_*(1.0 - 1e-9) ? 1.0e-6*std::pow(10.0, 0.05*level(f, q.swept)) : 0.0;
}

std::string cavitation_noise::note(const sound_strip&, double, double, double a) const
{
    char s[700];
    std::snprintf(s, sizeof(s), "EMPIRICAL: Brown's formula %s, a = %.3g of the disc swept with a sheet cavity; %s; none is given below %.4g Hz (vortex from the tip): there the total is without cavitation; "
                  "it is a level through measurements: the collapse of the bubbles is not computed",
                  kind_ == thruster ? "for thrusters, 133 + 10 log(Z D^4 n^3/f a), above 10 kHz" : "163 + 10 log(Z D^4 n^3/f^2 a), below 10 kHz", a,
                  kind_ == thruster ? "an upper limit: 5.6 dB above ducted thrusters of six ships at 10 kHz, 23.5 dB above models of an open propeller in six facilities (above 10 kHz)"
                                    : "against models of an open propeller in six facilities, 1 to 25 kHz as scaled to a ship: 12.7 dB too loud with computed sheets, standard deviation 8.0 dB, 8 to 10 dB with the "
                                      "sheets that were seen; ducted thrusters of six ships: 4.4 dB louder at 10 kHz than it can give; it hardly changes with the cavitation number", from_);
    return s;
}

vortex_noise::vortex_noise(int Z, double D, double n, double rho, double nu, double pressure, double inception)
    : Z_(Z), D_(D), n_(n), rho_(rho), nu_(nu), s_(pressure/(0.5*rho*n*n*D*D)), begin_(inception)
{
    if(Z < 1 || !(D > 0.0) || !(n > 0.0) || !(rho > 0.0)) throw std::runtime_error("tip_vortex: blades, diameter, revolutions and density > 0");
    if(!(pressure > 0.0)) throw std::runtime_error("tip_vortex: the static pressure must be above that of vapour");
    if(!(inception >= 0.0)) throw std::runtime_error("tip_vortex: inception: a cavitation number > 0");
    if(inception == 0.0 && !(nu > 0.0)) throw std::runtime_error("tip_vortex: the core of the vortex needs the viscosity, or give 'inception'");
}

double vortex_noise::deficit(double u)
{
    const double z = 1.2564312086, s = z*u*u;
    if(s == 0.0) return z*M_LN2;
    // E1(s) - E1(2s), Simpson
    const int n = 32;
    double q = 0.0;
    for(int i = 0; i <= n; ++i) q += (i == 0 || i == n ? 1.0 : i%2 ? 4.0 : 2.0)*std::exp(-s*std::exp2((double)i/n));
    const double e = -std::expm1(-s);
    return 0.5*z*(e*e/s + 2.0*q*M_LN2/(3.0*n));
}

double vortex_noise::shape(double x)
{
    const double y = (x - 1.0)/0.664, q = std::fabs(y) < 1.0 ? sinc(M_PI*y) : 0.0, x2 = x*x;
    return 0.8*q*q + 0.6*x2*x2/(1.0 + 2.0*x2*x2*x2);
}

vortex_noise::cavity vortex_noise::of(const sound_vortex &q, double times) const
{
    cavity a;
    const double G = std::fabs(q.circulation);
    if(!(G > 0.0)) return a;
    const double g = G/(2.0*M_PI*n_*D_), K0 = deficit(0.0);
    if(begin_ > 0.0) a.core = g*std::sqrt(2.0*K0/begin_);
    else
    {
        // P4119: chord 0.2775 D at 0.95 R; Reynolds number 7.3e5 at 0.7 R with the chord 0.4622 D, J 0.833
        const double ref = 7.3e5*0.2775/0.4622*std::hypot(0.833, 0.95*M_PI)/std::hypot(0.833, 0.7*M_PI), Re = q.chord*q.U/nu_;
        if(!(Re > 10.0)) throw std::runtime_error("tip_vortex: the Reynolds number at 0.95 R is too small for the core of the vortex");
        a.core = 1.7*0.003/0.2775*q.chord*std::pow(std::log10(Re)/std::log10(ref), -2.58);
    }
    a.core /= std::sqrt(times);
    const double k = 0.5*s_*a.core*a.core/(g*g);
    a.inception = s_*K0/k;
    if(!(k < K0)) return a;
    double lo = 0.0, hi = std::sqrt(0.5/k);                     // of the vortex without a core
    for(int i = 0; i < 60; ++i) {const double u = 0.5*(lo + hi); (deficit(u) > k ? lo : hi) = u;}
    a.radius = a.core*0.5*(lo + hi);
    const double x = a.radius/D_;
    a.f = B*n_*std::sqrt(s_)/x;
    a.level = A + 20.0*std::log10(rho_*n_*D_*D_*D_*x*x) + 10.0*std::log10(n_*Z_*s_);
    return a;
}

double vortex_noise::source(const sound_strip &q, double f) const
{
    const cavity a = of(q.vortex);
    return a.radius > 0.0 ? 1.0e-6*std::pow(10.0, 0.05*a.level)*std::sqrt(shape(f/a.f)/Z_) : 0.0;
}

std::string vortex_noise::note(const sound_strip &q, double, double, double) const
{
    const cavity a = of(q.vortex), lo = of(q.vortex, 0.9), hi = of(q.vortex, 1.1);
    char s[1200], h[300], m[60];
    std::snprintf(m, sizeof(m), lo.radius > 0.0 ? "%+.1f dB" : "none", lo.level - a.level);
    if(a.radius > 0.0) std::snprintf(h, sizeof(h), "radius of the cavity %.3g %% of R, hump at %.4g Hz; if it begins at a sigma_n 10 %% lower or higher: %s or %+.1f dB", 200.0*a.radius/D_, a.f, m, hi.level - a.level);
    else std::snprintf(h, sizeof(h), "no cavity in it, no sound");
    std::snprintf(s, sizeof(s), "EMPIRICAL: hump of the cavity in the vortex from the tip after Bosschers; circulation at 0.95 R %.4g n D^2 (without sheets), core %.3g %% of R %s: it begins at sigma_n %.3g, here %.3g: %s; "
                  "level and frequency are fitted to four conditions of one model propeller (Princess Royal, five tunnels, 5 dB and 0.4 octaves rms). Test behind wake screens in one of these tunnels: level 1 dB too low, 4 dB rms, "
                  "but its growth from sigma_n 3.7 to 1.9 7 to 9 dB too small and the frequency up to an octave off: NOT confirmed; no other propeller was tested",
                  q.vortex.circulation/(n_*D_*D_), 200.0*a.core/D_, begin_ > 0.0 ? "from the given inception" : "of other propellers (1.4 to 1.5 instead of 1.7 times Jessup's would fit this one)", a.inception, s_, h);
    return s;
}

namespace
{
    // the way of the sound from a strip to an observer
    struct path
    {
        double r, D, X, Y, along;       // along: direction to the observer along the span
        double far, near;               // p/F = i w' far + near
    };
    path way(const sound_strip &q, double t, const Vec3 &x, const Vec3 &v, const sound_medium &m)
    {
        // relative to the water; the observer goes on while the sound is on its way
        const Vec3 Mo = (v - m.U)/m.c0, Ms = (q.v - m.U)/m.c0, d = x + v*t - q.y, n = q.e.cross(q.s);
        const double a = 1.0 - Mo.squaredNorm(), b = d.dot(Mo);
        path p;
        p.r = (b + std::sqrt(b*b + a*d.squaredNorm()))/a;
        const Vec3 e = d/p.r + Mo;
        const double Mr = Ms.dot(e), s = 1.0 - Mr, nr = n.dot(e);
        p.D = (1.0 - Mo.dot(e))/s;
        p.X = (q.e.dot(e) + q.W.norm()/m.c0)/s;
        p.along = q.s.dot(e);
        p.Y = p.along/s;
        p.far = nr/(4.0*M_PI*m.c0*p.r*s*s);
        p.near = (nr*(1.0 - Ms.squaredNorm()) - n.dot(Ms)*s)/(4.0*M_PI*p.r*p.r*s*s*s);
        return p;
    }
}

std::vector<double> strip_sound(const section_noise &model, const sound_medium &m, const std::vector<sound_strips> &all, const Vec3 &x, const Vec3 &v,
                                double t0, double t1, const std::vector<double> &edges)
{
    const int nc = (int)edges.size() - 1, nt = (int)all.size();
    if(nc < 1 || !(edges[0] > 0.0)) throw std::runtime_error("broadband sound: frequencies > 0 in increasing order");
    for(int i = 0; i < nc; ++i) if(!(edges[i + 1] > edges[i])) throw std::runtime_error("broadband sound: frequencies > 0 in increasing order");
    if(!((v - m.U).norm() < m.c0)) throw std::runtime_error("broadband sound: the observer is faster than the sound");
    for(const sound_strips &a : all) for(const sound_strip &q : a.s) if(!((q.v - m.U).norm() < m.c0)) throw std::runtime_error("broadband sound: a strip is faster than the sound");
    const Vec3 xm(x(0), x(1), 2.0*m.mirror - x(2)), vm(v(0), v(1), -v(2));
    // of the direct path, of the image, of both together: each path has its own time at the observer
    std::vector<std::vector<Vec3>> part(nt);
    std::vector<Vec3> weight(nt, Vec3::Zero());
    parallel_for(nt, [&](int i)
    {
        const std::vector<sound_strip> &s = all[i].s;
        std::vector<path> a, b;
        double arrive = 0.0;
        Vec3 w = Vec3::Zero();
        for(const sound_strip &q : s)
        {
            a.push_back(way(q, all[i].t, x, v, m));
            if(m.weight != 0.0) b.push_back(way(q, all[i].t, xm, vm, m));
            arrive += (all[i].t + a.back().r/m.c0)/s.size();
            w(0) += 1.0/a.back().D/s.size();
            if(m.weight != 0.0) w(1) += 1.0/b.back().D/s.size();
        }
        if(s.empty() || !(arrive > t0) || arrive > t1) return;
        weight[i] = w;
        part[i].assign(nc, Vec3::Zero());
        for(int k = 0; k < nc; ++k)
        {
            const double f = std::sqrt(edges[k]*edges[k + 1]), df = edges[k + 1] - edges[k];
            for(size_t j = 0; j < s.size(); ++j)
            {
                const double q = model.source(s[j], f);
                auto pressure = [&](const path &p)
                {
                    // of a source that is the same in all directions the mean over the time of the observer is that of its level over r^2
                    if(q > 0.0) return cplx(q/(p.r*std::sqrt(p.D)));
                    const double fs = f/p.D;
                    return model.force(s[j], fs, p.X, p.Y, m)*(2.0*M_PI*fs*p.far*I + p.near)/p.D;
                };
                const cplx p = pressure(a[j]);
                part[i][k](0) += std::norm(p);
                if(m.weight == 0.0) continue;
                const cplx g = m.weight*pressure(b[j]);
                const double dr = b[j].r - a[j].r, ws = M_PI*f*(1.0/a[j].D + 1.0/b[j].D);
                part[i][k](1) += std::norm(g);
                part[i][k](2) += 2.0*(p*std::conj(g)*std::exp(I*ws*dr/m.c0)).real()*sinc(M_PI*df*dr/m.c0)*sinc(0.5*ws/m.c0*(b[j].along - a[j].along)*s[j].span);
            }
        }
    });
    std::vector<Vec3> sum(nc, Vec3::Zero());
    Vec3 w = Vec3::Zero();
    for(int i = 0; i < nt; ++i)
    {
        w += weight[i];
        for(size_t k = 0; k < part[i].size(); ++k) sum[k] += part[i][k];
    }
    if(!(w(0) > 0.0)) return {};
    if(m.weight == 0.0) w(1) = w(0);
    std::vector<double> S(nc);
    // on the surface the paths cancel up to rounding
    for(int k = 0; k < nc; ++k) S[k] = std::max(0.0, sum[k](0)/w(0) + sum[k](1)/w(1) + sum[k](2)/std::sqrt(w(0)*w(1)));
    return S;
}

}
