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

#include"coral/hydro/coral_waves.h"
#include<algorithm>
#include<bit>
#include<cmath>
#include<cstdint>
#include<random>
#include<stdexcept>
#include<vector>

namespace coral
{

wave_field::wave_field(double depth, double g) : depth_(depth), g_(g) {}

double wave_field::wavenumber(double w, double d, double g)
{
    const double k0 = w*w/g;
    if(d <= 0.0 || k0*d > 20.0)
        return k0;
    // Newton on f(k) = g k tanh(k d) - w^2, from the Eckart/Fenton start value
    double k = k0/std::sqrt(std::tanh(k0*d));
    for(int i=0; i<50; ++i)
    {
        const double th = std::tanh(k*d);
        const double f = g*k*th - w*w;
        const double df = g*th + g*k*d*(1.0 - th*th);
        const double dk = f/df;
        k -= dk;
        if(std::fabs(dk) < 1.0e-15*k)
            break;
    }
    return k;
}

double wave_field::group_velocity(double k, double d, double g)
{
    if(d <= 0.0 || k*d > 20.0) return 0.5*std::sqrt(g/k);
    const double kd = k*d;
    return 0.5*std::sqrt(g*std::tanh(kd)/k)*(1.0 + 2.0*kd/std::sinh(2.0*kd));
}

double wave_field::own_frequency(double we, double Uc, double d, double g)
{
    if(Uc == 0.0) return we;
    const double c = -Uc/g, disc = 1.0 + 4.0*c*we;
    if(d <= 0.0)
    {
        // c w0^2 + w0 - we = 0, the root continuous at c = 0
        if(disc < 0.0) return std::nan("");
        return 2.0*we/(1.0 + std::sqrt(disc));
    }
    // w(k) - k Uc = we in k, between a root's bounds; w(k) = (g k tanh kd)^(1/2) is never above the deep water's
    auto w = [&](double k) {return std::sqrt(g*k*std::tanh(k*d));};
    double lo, hi;
    if(Uc < 0.0)
    {
        const double wd = 2.0*we/(1.0 + std::sqrt(disc));
        lo = wd*wd/g;                      // deep: w larger, k smaller
        hi = we/(-Uc);                     // w = 0
    }
    else
    {
        if(disc < 0.0 || Uc*Uc >= g*d) return std::nan("");
        // up to the wave whose group velocity is Uc (deep: k = g/(4 Uc^2); at any depth less than 1.21 times the deep one's at k)
        double a = 0.0, b = g/(Uc*Uc);
        for(int i = 0; i < 200 && b - a > 1.0e-15*b; ++i) {const double m = 0.5*(a + b); (group_velocity(m, d, g) > Uc ? a : b) = m;}
        hi = 0.5*(a + b);
        if(w(hi) - hi*Uc < we) return std::nan("");
        lo = 0.0;
    }
    for(int i = 0; i < 200 && hi - lo > 1.0e-16*hi; ++i)
    {
        const double m = 0.5*(lo + hi);
        if(m <= lo || m >= hi) break;
        (w(m) - m*Uc < we ? lo : hi) = m;
    }
    return w(0.5*(lo + hi));
}

void wave_field::add_component(double a, double w, double beta, double phase)
{
    wave_component c;
    c.a = a;
    c.w = w;
    c.k = wavenumber(w, depth_, g_);
    c.beta = beta;
    c.phase = phase;
    comp_.push_back(c);
    s_.kx.push_back(c.k*std::cos(beta));
    s_.ky.push_back(c.k*std::sin(beta));
    s_.cb.push_back(std::cos(beta));
    s_.sb.push_back(std::sin(beta));
    s_.aw.push_back(a*w);
    s_.aww.push_back(a*w*w);
    s_.ga.push_back(g_*a);
    s_.a.push_back(a);
    s_.w.push_back(w);
    s_.ph.push_back(phase);
    s_.k.push_back(c.k);
    s_.q.push_back(depth_ <= 0.0 || c.k*depth_ > 20.0 ? 0.0 : std::exp(-2.0*c.k*depth_));
    const double b = a*std::sqrt(return_coefficient(w, c.k, depth_, g_));
    s_.b.push_back(b);
    bx_ += b*b*std::cos(beta);
    by_ += b*b*std::sin(beta);
    set_return_flow(return_);
}

void wave_field::scale(const std::function<double(const wave_component&)> &factor)
{
    const std::vector<wave_component> c = std::move(comp_);
    comp_.clear();
    s_ = {};
    bx_ = by_ = 0.0;
    for(const wave_component &q : c) add_component(factor(q)*q.a, q.w, q.beta, q.phase);
}

void wave_field::set_return_flow(bool on)
{
    return_ = on;
    groups_ = on && depth_ > 0.0 && comp_.size() > 1;
}

// Under a group of high waves the water flows back below them, against the waves: they carry the volume M = g k a^2/(2 w)
// per width in their crests, and the surface under the group lies lower, eta = -S/(gd - cg^2) with the radiation stress
// S = g a^2/2 (2n - 1/2), so that the flux of the long wave that is bound to the group leaves (Longuet-Higgins & Stewart 1962)
//   d U = cg eta - M = -d q a^2
// for groups that are long against the depth, uniform over it. This is q. In shallow water (k d < 0.3) the group is nearly a
// free long wave and the balance has no steady answer: gd - cg^2 is held at a tenth of gd.
double wave_field::return_coefficient(double w, double k, double d, double g)
{
    if(d <= 0.0 || w <= 0.0) return 0.0;
    const double x = std::min(2.0*k*d, 300.0), n = 0.5*(1.0 + x/std::sinh(x)), cg = n*w/k;
    const double eta = -0.5*g*(2.0*n - 0.5)/std::max(g*d - cg*cg, 0.1*g*d);
    return (0.5*g*k/w - cg*eta)/d;
}

// P: sum of a sqrt(q) exp(i theta), Q the same times the directions; |P|^2 is q a^2 of the envelope. Its mean over time is
// left out: in the open sea there is none, and what a flume has is part of the current measured in it.
Vec3 wave_field::return_flow(double pc, double ps, double xc, double xs, double yc, double ys) const
{
    return Vec3(bx_ - pc*xc - ps*xs, by_ - pc*yc - ps*ys, 0.0);
}

void wave_field::add_regular(double H, double T, double beta, double phase)
{
    add_component(0.5*H, 2.0*M_PI/T, beta, phase);
}

double wave_field::spectrum(wave_spectrum type, double w, double Hs, double Tp, double gamma)
{
    if(w <= 0.0)
        return 0.0;
    const double wp = 2.0*M_PI/Tp;
    auto shape = [&](double ww)
    {
        const double r = wp/ww;
        double s = std::pow(ww, -5.0)*std::exp(-1.25*r*r*r*r);
        if(type==wave_spectrum::jonswap && gamma != 1.0)
        {
            const double sig = ww <= wp ? 0.07 : 0.09;
            const double e = (ww - wp)/(sig*wp);
            s *= std::pow(gamma, std::exp(-0.5*e*e));
        }
        return s;
    };
    // normalization to m0 = Hs^2/16 (Simpson over 0.1 wp .. 20 wp; the tail beyond is below 1e-6)
    const int n = 4000;
    const double a = 0.1*wp, b = 20.0*wp, h = (b - a)/n;
    double m0 = shape(a) + shape(b);
    for(int i=1; i<n; ++i)
        m0 += (i%2 ? 4.0 : 2.0)*shape(a + i*h);
    m0 *= h/3.0;
    return Hs*Hs/16.0*shape(w)/m0;
}

void wave_field::add_spectrum(wave_spectrum type, double Hs, double Tp, double gamma, double beta,
                              double wmin, double wmax, int n, unsigned seed, double spread)
{
    if(n < 1 || wmax <= wmin)
        throw std::runtime_error("coral::wave_field: spectrum needs n >= 1 and wmax > wmin");
    if(spread < 0.0)
        throw std::runtime_error("coral::wave_field: spread must be >= 0");
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    // the spreading: the cumulative distribution of cos^s over [-pi/2, pi/2] (Simpson, 2000 intervals), inverted
    // linearly; the directions from a stream of their own
    const int nt = 2000;
    std::vector<double> th(nt + 1), cdf(nt + 1, 0.0);
    std::mt19937 gd(seed ^ 0x9e3779b9u);
    if(spread > 0.0)
    {
        auto f = [spread](double t) {return std::pow(std::max(0.0, std::cos(t)), spread);};
        for(int i=0; i<=nt; ++i) th[i] = -0.5*M_PI + M_PI*i/nt;
        for(int i=1; i<=nt; ++i)
            cdf[i] = cdf[i-1] + (th[i] - th[i-1])/6.0*(f(th[i-1]) + 4.0*f(0.5*(th[i-1] + th[i])) + f(th[i]));
        for(int i=1; i<=nt; ++i) cdf[i] /= cdf[nt];
    }
    const double dw = (wmax - wmin)/n;
    for(int i=0; i<n; ++i)
    {
        const double w = wmin + (i + 0.25 + 0.5*uni(gen))*dw;
        const double a = std::sqrt(2.0*spectrum(type, w, Hs, Tp, gamma)*dw);
        double dir = beta;
        if(spread > 0.0)
        {
            const double u = uni(gd);
            const int j = std::max(1, (int)(std::lower_bound(cdf.begin(), cdf.end(), u) - cdf.begin()));
            const double r = cdf[j] > cdf[j-1] ? (u - cdf[j-1])/(cdf[j] - cdf[j-1]) : 0.5;
            dir = beta + th[j-1] + r*(th[j] - th[j-1]);
        }
        add_component(a, w, dir, 2.0*M_PI*uni(gen));
    }
}

double wave_field::ramp(double t) const
{
    if(t_ramp_ <= 0.0 || t >= t_ramp_)
        return 1.0;
    if(t <= 0.0)
        return 0.0;
    return 0.5*(1.0 - std::cos(M_PI*t/t_ramp_));
}

double wave_field::elevation(double x, double y, double t) const
{
    double eta = 0.0;
    for(const auto &c : comp_)
        eta += c.a*std::cos(c.w*t - c.k*(x*std::cos(c.beta) + y*std::sin(c.beta)) + c.phase);
    return ramp(t)*eta;
}

void wave_field::kinematics(const Vec3 &p, double t, Vec3 &u, Vec3 &du, double &p_rho) const
{
    u.setZero();
    du.setZero();
    p_rho = 0.0;
    const double z = std::min(p(2), 0.0);
    const double d = depth_;
    double g[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    for(size_t i=0; i<comp_.size(); ++i)
    {
        const wave_component &c = comp_[i];
        const double cb = std::cos(c.beta), sb = std::sin(c.beta);
        const double th = c.w*t - c.k*(p(0)*cb + p(1)*sb) + c.phase;
        double fh, fv, fp;    // depth functions of the horizontal and vertical velocity, of the pressure
        if(d <= 0.0 || c.k*d > 20.0)
        {
            fh = fv = fp = std::exp(c.k*z);
        }
        else
        {
            const double kz = c.k*(z + d);
            fh = std::cosh(kz)/std::sinh(c.k*d);
            fv = std::sinh(kz)/std::sinh(c.k*d);
            fp = std::cosh(kz)/std::cosh(c.k*d);
        }
        const double cs = std::cos(th), sn = std::sin(th);
        const double uh = c.a*c.w*fh*cs, duh = -c.a*c.w*c.w*fh*sn;
        u(0) += uh*cb;
        u(1) += uh*sb;
        u(2) += -c.a*c.w*fv*sn;
        du(0) += duh*cb;
        du(1) += duh*sb;
        du(2) += -c.a*c.w*c.w*fv*cs;
        p_rho += g_*c.a*fp*cs;
        const double bc = s_.b[i]*cs, bs = s_.b[i]*sn;
        g[0] += bc; g[1] += bs; g[2] += bc*cb; g[3] += bs*cb; g[4] += bc*sb; g[5] += bs*sb;
    }
    const double r = ramp(t);
    u *= r;
    if(groups_) u += r*r*return_flow(g[0], g[1], g[2], g[3], g[4], g[5]);
    du *= r;
    p_rho *= r;
}

// the sums over the components, written so that the compiler vectorizes them: sine, cosine and exponential as polynomials
// (relative error below 1e-14)
void wave_field::sample(const void*, int, const Vec3 *p, int n, double t, Vec3 *u, Vec3 *du, double *p_rho, double *eta) const
{
    constexpr double big = 6755399441055744.0;                       // 1.5 * 2^52: x + big - big rounds x
    constexpr double i2pi = 0.15915494309189535, p1 = 6.283185307179586, p2 = 2.4492935982947064e-16;
    constexpr double il2 = 1.4426950408889634, l1 = 0.6931471805599453, l2 = 2.3190468138462996e-17;
    const int m = (int)comp_.size();
    const double r = ramp(t);
    std::vector<double> th0(m);
    for(int j=0; j<m; ++j) th0[j] = s_.w[j]*t + s_.ph[j];
    for(int i=0; i<n; ++i)
    {
        const double x = p[i](0), y = p[i](1), z = std::min(p[i](2), 0.0);
        const double *__restrict kx = s_.kx.data(), *__restrict ky = s_.ky.data(), *__restrict aw = s_.aw.data(), *__restrict aww = s_.aww.data();
        const double *__restrict ga = s_.ga.data(), *__restrict am = s_.a.data(), *__restrict kk = s_.k.data(), *__restrict qq = s_.q.data();
        const double *__restrict cb = s_.cb.data(), *__restrict sb = s_.sb.data(), *__restrict t0 = th0.data(), *__restrict bb = s_.b.data();
        constexpr int nb = 32;
        double S[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        double G[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        for(int j0=0; j0<m; j0+=nb)
        {
            const int k = std::min(nb, m - j0);
            double sn[nb], cs[nb], e[nb];
            for(int j=0; j<k; ++j)
            {
                const double a = t0[j0+j] - kx[j0+j]*x - ky[j0+j]*y;
                const double f = (a*i2pi + big) - big;
                const double h = 0.25*((a - f*p1) - f*p2), g = h*h;              // a quarter of the angle, |h| <= pi/4
                double s = h*(1.0 + g*(-1.0/6 + g*(1.0/120 + g*(-1.0/5040 + g*(1.0/362880 + g*(-1.0/39916800 + g*(1.0/6227020800.0
                           - g/1307674368000.0)))))));
                double c = 1.0 + g*(-0.5 + g*(1.0/24 + g*(-1.0/720 + g*(1.0/40320 + g*(-1.0/3628800 + g*(1.0/479001600.0
                           - g/87178291200.0))))));
                for(int q=0; q<2; ++q)
                {
                    const double s2 = 2.0*s*c;
                    c = 1.0 - 2.0*s*s;
                    s = s2;
                }
                sn[j] = s;
                cs[j] = c;
            }
            for(int j=0; j<k; ++j)
            {
                const double a = std::max(kk[j0+j]*z, -690.0), b = a*il2 + big, f = b - big;
                const double h = (a - f*l1) - f*l2;                              // |h| <= ln(2)/2
                const double v = 1.0 + h*(1.0 + h*(0.5 + h*(1.0/6 + h*(1.0/24 + h*(1.0/120 + h*(1.0/720 + h*(1.0/5040 + h*(1.0/40320
                               + h*(1.0/362880 + h*(1.0/3628800 + h*(1.0/39916800 + h/479001600.0)))))))))));
                e[j] = v*std::bit_cast<double>((std::bit_cast<std::uint64_t>(b) + 1023u) << 52);
            }
            double q0 = 0.0, q1 = 0.0, q2 = 0.0, q3 = 0.0, q4 = 0.0, q5 = 0.0, q6 = 0.0, q7 = 0.0;
            double A[8][nb];
            for(int j=0; j<k; ++j)
            {
                const double q = qq[j0+j], b = q/e[j], d = 1.0/(1.0 - q), fh = (e[j] + b)*d, fv = (e[j] - b)*d, fp = (e[j] + b)/(1.0 + q);
                const double uh = aw[j0+j]*fh*cs[j], ah = -aww[j0+j]*fh*sn[j];
                A[0][j] = uh*cb[j0+j];
                A[1][j] = uh*sb[j0+j];
                A[2][j] = -aw[j0+j]*fv*sn[j];
                A[3][j] = ah*cb[j0+j];
                A[4][j] = ah*sb[j0+j];
                A[5][j] = -aww[j0+j]*fv*cs[j];
                A[6][j] = ga[j0+j]*fp*cs[j];
                A[7][j] = am[j0+j]*cs[j];
            }
            for(int j=0; j<k; ++j)
            {
                q0 += A[0][j]; q1 += A[1][j]; q2 += A[2][j]; q3 += A[3][j];
                q4 += A[4][j]; q5 += A[5][j]; q6 += A[6][j]; q7 += A[7][j];
            }
            if(groups_)
            {
                double g0 = 0.0, g1 = 0.0, g2 = 0.0, g3 = 0.0, g4 = 0.0, g5 = 0.0;
                for(int j=0; j<k; ++j)
                {
                    const double bc = bb[j0+j]*cs[j], bs = bb[j0+j]*sn[j];
                    g0 += bc; g1 += bs; g2 += bc*cb[j0+j]; g3 += bs*cb[j0+j]; g4 += bc*sb[j0+j]; g5 += bs*sb[j0+j];
                }
                G[0] += g0; G[1] += g1; G[2] += g2; G[3] += g3; G[4] += g4; G[5] += g5;
            }
            S[0] += q0; S[1] += q1; S[2] += q2; S[3] += q3; S[4] += q4; S[5] += q5; S[6] += q6; S[7] += q7;
        }
        u[i] = r*Vec3(S[0], S[1], S[2]);
        if(groups_) u[i] += r*r*return_flow(G[0], G[1], G[2], G[3], G[4], G[5]);
        du[i] = r*Vec3(S[3], S[4], S[5]);
        p_rho[i] = r*S[6];
        eta[i] = r*S[7];
    }
}

void wave_field::gradients(const Vec3 &p, double t, Mat3 &G, Vec3 &slope) const
{
    G.setZero();
    slope.setZero();
    const double z = std::min(p(2), 0.0);
    const double d = depth_;
    for(const auto &c : comp_)
    {
        const double cb = std::cos(c.beta), sb = std::sin(c.beta);
        const double th = c.w*t - c.k*(p(0)*cb + p(1)*sb) + c.phase;
        double fh, fv;        // depth functions of the horizontal and vertical velocity; d fh/dz = k fv, d fv/dz = k fh
        if(d <= 0.0 || c.k*d > 20.0)
            fh = fv = std::exp(c.k*z);
        else
        {
            const double kz = c.k*(z + d);
            fh = std::cosh(kz)/std::sinh(c.k*d);
            fv = std::sinh(kz)/std::sinh(c.k*d);
        }
        const double cs = std::cos(th), sn = std::sin(th);
        const double awk = c.a*c.w*c.k;
        // u_h = a w fh cos(th) along (cb, sb), w = -a w fv sin(th), d th/dx = -k cb, d th/dy = -k sb
        const double dh = awk*fh*sn;          // d u_h / d (horizontal distance along the direction)
        const double e[2] = {cb, sb};
        for(int i=0; i<2; ++i)
        {
            for(int j=0; j<2; ++j)
                G(i,j) += dh*e[i]*e[j];
            G(i,2) += awk*fv*cs*e[i];           // d u_h/dz
            G(2,i) += awk*fv*cs*e[i];           // d w/dx_i (irrotational)
        }
        G(2,2) += -awk*fh*sn;                   // d w/dz = -(du/dx + dv/dy)
        slope(0) += c.a*c.k*cb*sn;
        slope(1) += c.a*c.k*sb*sn;
    }
    const double r = ramp(t);
    G *= r;
    slope *= r;
}

double wave_field::hs() const
{
    double m0 = 0.0;
    for(const auto &c : comp_)
        m0 += 0.5*c.a*c.a;
    return 4.0*std::sqrt(m0);
}

}
