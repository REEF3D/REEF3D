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

#include "coral/hydro/coral_roll_damping.h"
#include "coral/core/coral_model.h"
#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <stdexcept>

namespace coral {

namespace {
double bilge_radius(const ikeda_section &s)
{
    if(s.R >= 0.0)
        return s.R;
    const double H0 = 0.5 * s.B / s.d;
    const double R = 2.0 * s.d * std::sqrt(std::max(0.0, H0 * (s.sigma - 1.0) / (M_PI - 4.0)));
    return std::min(R, std::min(s.d, 0.5 * s.B));
}
}  // namespace

double ikeda_eddy_cr(const ikeda_section &s, double OG, double *out)
{
    const double d = s.d, H0 = 0.5 * s.B / d, sg = std::min(s.sigma, 1.0), og = OG / d;
    // a section whose keel is not well below the roll axis (a stern counter above the centre of gravity): the formula
    // has no meaning there (H0' and sigma' are taken from the axis down), no eddy damping
    if(og >= 0.9)
    {
        if(out)
            for(int i = 0; i < 7; ++i)
                out[i] = 0.0;
        return 0.0;
    }
    const double R = bilge_radius(s);
    // Lewis form of the section seen from the roll axis
    const double H0p = H0 / (1.0 - og), sgp = (sg - og) / (1.0 - og);
    const double q = (H0p - 1.0) / (H0p + 1.0);
    const double a = 3.0 + 4.0 * sgp / M_PI + (1.0 - 4.0 * sgp / M_PI) * q * q;
    const double a3 = (-a + 3.0 + std::sqrt(std::max(0.0, 9.0 - 2.0 * a))) / a;
    const double a1 = (1.0 + a3) * q;
    const double M = 0.5 * s.B / (1.0 + a1 + a3);
    auto rmax = [&](double psi)
    {
        const double u = (1.0 + a1) * std::sin(psi) - a3 * std::sin(3.0 * psi), v = (1.0 - a1) * std::cos(psi) + a3 * std::cos(3.0 * psi);
        return M * std::sqrt(u * u + v * v);
    };
    double psi = 0.0;
    if(a3 != 0.0 && std::fabs(a1 * (1.0 + a3) / (4.0 * a3)) <= 1.0)
    {
        const double psi2 = 0.5 * std::acos(a1 * (1.0 + a3) / (4.0 * a3));
        if(rmax(psi2) > rmax(0.0))
            psi = psi2;
    }
    const double rm = rmax(psi);
    const double H = std::max(1.0e-12, 1.0 + a1 * a1 + 9.0 * a3 * a3 + 2.0 * a1 * (1.0 - 3.0 * a3) * std::cos(2.0 * psi) - 6.0 * a3 * std::cos(4.0 * psi));
    const double A0 = -2.0 * a3 * std::cos(5.0 * psi) + a1 * (1.0 - a3) * std::cos(3.0 * psi) + ((6.0 - 3.0 * a1) * a3 * a3 + (a1 * a1 - 3.0 * a1) * a3 + a1 * a1) * std::cos(psi);
    const double B0 = -2.0 * a3 * std::sin(5.0 * psi) + a1 * (1.0 - a3) * std::sin(3.0 * psi) + ((6.0 + 3.0 * a1) * a3 * a3 + (3.0 * a1 + a1 * a1) * a3 + a1 * a1) * std::sin(psi);
    const double f1 = 0.5 * (1.0 + std::tanh(20.0 * (sg - 0.7)));
    const double sp = std::sin(M_PI * sg);
    const double f2 = 0.5 * (1.0 - std::cos(M_PI * sg)) - 1.5 * (1.0 - std::exp(-5.0 * (1.0 - sg))) * sp * sp;
    const double f3 = 1.0 + 4.0 * std::exp(-1.65e5 * (1.0 - sg) * (1.0 - sg));
    const double gamma = std::sqrt(M_PI) * f3 * (rm + 2.0 * M / H * std::sqrt(A0 * A0 + B0 * B0)) / (2.0 * d * (1.0 - og) * std::sqrt(std::max(1.0e-12, H0p * sgp)));
    const double Cp = 0.5 * (0.87 * std::exp(-gamma) - 4.0 * std::exp(-0.187 * gamma) + 3.0);
    const double rd = f1 * R / d;
    const double CR = std::max(0.0, ((1.0 - rd) * (1.0 - og - rd) + f2 * (H0 - rd) * (H0 - rd)) * Cp * (rm / d) * (rm / d));
    if(out)
    {
        out[0] = a1;
        out[1] = a3;
        out[2] = psi;
        out[3] = rm / d;
        out[4] = gamma;
        out[5] = Cp;
        out[6] = R / d;
    }
    return CR;
}

double ikeda_lift_slope(double L, double B, double d, double Cm)
{
    const double kappa = Cm <= 0.92 ? 0.0 : (Cm <= 0.97 ? 0.1 : 0.3);
    return 2.0 * M_PI * d / L + kappa * (4.1 * B / L - 0.045);
}

ikeda_components ikeda_damping(const ikeda_hull &h, double rho, double phi, double w, double U)
{
    ikeda_components c;
    if(phi <= 0.0 || w <= 0.0)
        throw std::runtime_error("ikeda: the roll amplitude and frequency must be positive");
    // friction
    const double rf = ((0.887 + 0.145 * h.Cb) * (1.7 * h.d + h.Cb * h.B) - 2.0 * h.OG) / M_PI;
    const double Sf = h.L * (1.7 * h.d + h.Cb * h.B);
    const double Re = 3.22 / (2.0 * M_PI) * rf * rf * phi * phi * w / h.nu;  // 3.22 r_f^2 phi_a^2/(T nu)
    c.friction = 4.0 / (3.0 * M_PI) * rho * Sf * rf * rf * std::fabs(rf) * phi * w * 1.328 / std::sqrt(Re) * (1.0 + 4.1 * U / (w * h.L));
    // lift
    const double l0 = 0.3 * h.d, lR = 0.5 * h.d;
    c.lift = 0.5 * rho * U * h.L * h.d * ikeda_lift_slope(h.L, h.B, h.d, h.Cm) * l0 * lR * (1.0 - 1.4 * h.OG / lR + 0.7 * h.OG * h.OG / (l0 * lR));
    // eddy and bilge keels: the sections integrated along x (trapezoid)
    const int n = int(h.sec.size());
    std::vector<double> e(n, 0.0), bn(n, 0.0), bh(n, 0.0);
    for(int i = 0; i < n; ++i)
    {
        const ikeda_section &s = h.sec[i];
        if(s.B <= 1.0e-6 * h.B || s.d <= 1.0e-6 * h.d)
            continue;  // the ends
        const double d = s.d, H0 = 0.5 * s.B / d, sg = std::min(s.sigma, 1.0);
        e[i] = 4.0 / (3.0 * M_PI) * rho * d * d * d * d * w * phi * ikeda_eddy_cr(s, h.OG);
        if(h.bk_b <= 0.0 || s.x < h.bk_x0 || s.x > h.bk_x1)
            continue;
        const double R = bilge_radius(s), b = h.bk_b;
        const double m1 = R / d, m2 = h.OG / d, m3 = 1.0 - m1 - m2, m4 = H0 - m1;
        const double l = d * std::sqrt((H0 - 0.2929 * m1) * (H0 - 0.2929 * m1) + (1.0 - m2 - 0.2929 * m1) * (1.0 - m2 - 0.2929 * m1));
        const double f = 1.0 + 0.3 * std::exp(-160.0 * (1.0 - sg));
        const double CD = 22.5 * b / (M_PI * l * phi * f) + 2.4;
        bn[i] = 8.0 / (3.0 * M_PI) * rho * l * l * l * w * phi * b * f * f * CD;
        const double S0 = 0.3 * M_PI * l * phi * f + 1.95 * b;
        const double den = (H0 - 0.215 * m1) * (1.0 - 0.215 * m1);
        const double m5 = (0.414 * H0 + 0.0651 * m1 * m1 - (0.382 * H0 + 0.0106) * m1) / den;
        const double m6 = (0.414 * H0 + 0.0651 * m1 * m1 - (0.382 + 0.0106 * H0) * m1) / den;
        const bool past = S0 > 0.25 * M_PI * R;
        const double m7 = past ? S0 / d - 0.25 * M_PI * m1 : 0.0;
        const double m8 = past ? m7 + 0.414 * m1 : m7 + 1.414 * m1 * (1.0 - std::cos(S0 / R));
        const double A0 = (m3 + m4) * m8 - m7 * m7;
        const double B0 = m4 * m4 * m4 / (3.0 * (H0 - 0.215 * m1)) + (1.0 - m1) * (1.0 - m1) * (2.0 * m3 - m2) / (6.0 * (1.0 - 0.215 * m1)) + m1 * (m3 * m5 + m4 * m6);
        bh[i] = 4.0 / (3.0 * M_PI) * rho * l * l * f * f * w * phi * d * d * (A0 * (CD - 1.2) + B0 * 1.2);
    }
    for(int i = 0; i + 1 < n; ++i)
    {
        const double dx = std::fabs(h.sec[i + 1].x - h.sec[i].x);
        c.eddy += 0.5 * dx * (e[i] + e[i + 1]);
        // the bilge keel over the part of the interval it covers
        const double xa = std::max(std::min(h.sec[i].x, h.sec[i + 1].x), h.bk_x0), xb = std::min(std::max(h.sec[i].x, h.sec[i + 1].x), h.bk_x1);
        if(h.bk_b > 0.0 && xb > xa)
        {
            const double a = bn[i] > 0.0 ? (bn[i + 1] > 0.0 ? 0.5 * (bn[i] + bn[i + 1]) : bn[i]) : bn[i + 1];
            const double g = bn[i] > 0.0 ? (bn[i + 1] > 0.0 ? 0.5 * (bh[i] + bh[i + 1]) : bh[i]) : bh[i + 1];
            c.bk_normal += (xb - xa) * a;
            c.bk_hull += (xb - xa) * g;
        }
    }
    if(U > 0.0)
    {
        const double K = 0.04 * w * h.L / U;
        c.eddy *= K * K / (1.0 + K * K);
    }
    return c;
}

ikeda_components ikeda_simple(double L, double B, double d, double Cb, double Cm, double OG, double bk_b, double bk_len,
                              double nu, double rho, double g, double phi, double w, bool *in_range)
{
    ikeda_components c;
    const double x1 = B / d, x2 = Cb, x3 = Cm, og = OG / d, wh = w * std::sqrt(0.5 * B / g);
    const double nd = rho * L * B * d * Cb * B * B / std::sqrt(0.5 * B / g);  // B44 = B44^ rho V B^2 / sqrt(B/2g)
    if(in_range)
        *in_range = Cb >= 0.5 && Cb <= 0.85 && x1 >= 2.5 && x1 <= 4.5 && og >= -1.5 && og <= 0.2 && Cm >= 0.9 && Cm <= 0.99 && wh <= 1.0 && (bk_b <= 0.0 || (bk_b / B >= 0.01 && bk_b / B <= 0.06 && bk_len / L >= 0.05 && bk_len / L <= 0.4));
    auto P = [](double x, std::initializer_list<double> k)
    {double v = 0.0; for(double q : k) v = v*x + q; return v; };
    // friction (with 1.75 d in the surface, as the paper)
    const double rf = ((0.887 + 0.145 * Cb) * (1.7 * d + Cb * B) - 2.0 * OG) / M_PI, Sf = L * (1.75 * d + Cb * B);
    c.friction = 4.0 / (3.0 * M_PI) * rho * Sf * rf * rf * std::fabs(rf) * phi * w * 1.328 / std::sqrt(3.22 / (2.0 * M_PI) * rf * rf * phi * phi * w / nu);
    // wave
    {
        const double x4 = 1.0 - og;
        const double A11 = P(x2, {P(x1, {-0.002222, 0.040871, -0.286866, 0.599424}), P(x1, {0.010185, -0.161176, 0.904989, -1.641389}),
                                  P(x1, {-0.015422, 0.220371, -1.084987, 1.834167})});
        const double A12 = P(x2, {P(x1, {-0.0628667, 0.4989259, 0.52735, -10.7918672, 16.616327}), P(x1, {0.1140667, -0.8108963, -2.2186833, 25.1269741, -37.7729778}),
                                  P(x1, {-0.0589333, 0.2639704, 3.1949667, -21.8126569, 31.4113508}), P(x1, {0.0107667, 0.0018704, -1.2494083, 6.9427931, -10.2018992})});
        const double A13 = P(x2, {P(x1, {0.192207, -2.787462, 12.507855, -14.764856}), P(x1, {-0.350563, 5.222348, -23.974852, 29.007851}),
                                  P(x1, {0.237096, -3.535062, 16.368376, -20.539908}), P(x1, {-0.067119, 0.966362, -4.407535, 5.894703})});
        const double AA11 = P(x2, {P(x1, {17.945, -166.294, 489.799, -493.142}), P(x1, {-25.507, 236.275, -698.683, 701.494}), P(x1, {9.077, -84.332, 249.983, -250.787})});
        const double AA12 = P(x2, {P(x1, {-16.872, 156.399, -460.689, 463.848}), P(x1, {24.015, -222.507, 658.027, -660.665}), P(x1, {-8.56, 79.549, -235.827, 236.579})});
        const double A1 = P(x4, {A11, A12, A13}) * ((AA11 * x3 + AA12) * (1.0 - x4) + 1.0);
        const double A2 = P(x4, {-1.402, 7.189, -10.993, 9.45});
        const double AA311 = P(x2, {-17.102, 41.495, -33.234, 8.8007}) * x4 + P(x2, {36.566, -89.203, 71.8, -18.108});
        const double AA31 = P(x1, {-0.3767, 3.39, -10.356, 11.588}) * AA311, AA32 = P(x1, {-0.0727, 0.7, -1.2818});
        const double x6 = x4 - AA32;
        const double AA3 = AA31 * (P(x6, {-1.05584, 12.688, -63.70534, 172.84571, -274.05701, 257.68705, -141.40915, 44.13177, -7.1654, 0.0}) - 0.0495 * x1 * x1 + 0.4518 * x1 - 0.61655);
        const double A3 = P(x4, {P(x2, {-7686.0287, 30131.5678, -49048.9664, 42480.7709, -20665.147, 5355.2035, -577.8827}),
                                 P(x2, {61639.9103, -241201.0598, 392579.5937, -340629.4699, 166348.6917, -43358.7938, 4714.7918}),
                                 P(x2, {-130677.4903, 507996.2604, -826728.7127, 722677.104, -358360.7392, 95501.4948, -10682.8619}),
                                 P(x2, {-110034.6584, 446051.22, -724186.4643, 599411.9264, -264294.7189, 58039.7328, -4774.6414}),
                                 P(x2, {709672.0656, -2803850.2395, 4553780.5017, -3888378.9905, 1839829.259, -457313.6939, 46600.823}),
                                 P(x2, {-822735.9289, 3238899.7308, -5256636.5472, 4500543.147, -2143487.3508, 538548.1194, -55751.1528}),
                                 P(x2, {299122.8727, -1175773.1606, 1907356.1357, -1634256.8172, 780020.9393, -196679.7143, 20467.0904})}) +
                          AA3;
        const double lw = std::log(wh) - A3;
        c.wave = nd * A1 / wh * std::exp(-A2 * lw * lw / 1.44);
    }
    // eddy
    {
        const double AE = (-0.0182 * x2 + 0.0155) * (x1 - 1.8) * (x1 - 1.8) * (x1 - 1.8) + P(x2, {-79.414, 215.695, -215.883, 93.894, -14.848});
        const double B1 = (-0.2 * x1 + 1.6) * (3.98 * x2 - 5.1525) * og * ((0.9717 * x2 * x2 - 1.55 * x2 + 0.723) * og + (0.04567 * x2 + 0.9408));
        const double B2 = (0.25 * og + 0.95) * og + P(x2, {-219.2, 443.7, -283.3, 59.6});
        const double B3 = (46.5 - 15.0 * x1) * x2 + 11.2 * x1 - 28.6;
        c.eddy = nd * 4.0 * wh * phi / (3.0 * M_PI * x2 * x1 * x1 * x1) * AE * std::exp(B1 + B2 * std::pow(x3, B3));
    }
    // bilge keels
    if(bk_b > 0.0 && bk_len > 0.0)
    {
        const double x6 = phi * 180.0 / M_PI, x7 = bk_b / B, x8 = bk_len / L;
        const double f1 = (-0.3651 * x2 + 0.3907) * (x1 - 2.83) * (x1 - 2.83) - 2.21 * x2 + 2.632;
        const double f2 = 0.00255 * x6 * x6 + 0.122 * x6 + 0.4794;
        const double f3 = (-0.8913 * x7 * x7 - 0.0733 * x7) * x8 * x8 + (5.2857 * x7 * x7 - 0.01185 * x7 + 0.00189) * x8;
        const double B1 = (5.0 * x7 + 0.3 * x1 - 0.2 * x8 + 0.00125 * x6 * x6 - 0.0425 * x6 - 1.86) * og;
        const double B2 = -15.0 * x7 + 1.2 * x2 - 0.1 * x1 - 0.0657 * og * og + 0.0586 * og + 1.6164;
        c.bk_normal = nd * f1 * f2 * f3 * std::exp(B1 + B2 * std::pow(x3, 2.5 * og + 15.75)) * wh;
    }
    return c;
}

void ikeda_fit(const ikeda_hull &h, double rho, double phi, double w, double U, double &B1, double &B2)
{
    const double Ba = ikeda_damping(h, rho, phi, w, U).total(), Bb = ikeda_damping(h, rho, 0.5 * phi, w, U).total();
    B2 = (Ba - Bb) / (8.0 / (3.0 * M_PI) * w * 0.5 * phi);
    B1 = Ba - 8.0 / (3.0 * M_PI) * w * phi * B2;
}

void ikeda_strips(const ikeda_hull &h, double rho, double phi, double w, double U, int n, std::vector<double> &x,
                  std::vector<double> &B1, std::vector<double> &B2)
{
    if(n < 1 || h.sec.size() < 2)
        throw std::runtime_error("coral::ikeda_strips: one or more strips, two or more sections");
    const double x0 = h.sec.front().x, x1 = h.sec.back().x, dx = (x1 - x0) / n;
    // the section at x (linear between the sections; the bilge radius from the forms unless both are given)
    auto at = [&](double xs)
    {
        size_t k = 0;
        while(k + 2 < h.sec.size() && h.sec[k + 1].x < xs)
            ++k;
        const ikeda_section &a = h.sec[k], &b = h.sec[k + 1];
        const double f = b.x > a.x ? std::min(1.0, std::max(0.0, (xs - a.x) / (b.x - a.x))) : 0.0;
        ikeda_section q;
        q.x = xs;
        q.B = a.B + f * (b.B - a.B);
        q.d = a.d + f * (b.d - a.d);
        q.sigma = a.sigma + f * (b.sigma - a.sigma);
        q.R = a.R >= 0.0 && b.R >= 0.0 ? a.R + f * (b.R - a.R) : -1.0;
        return q;
    };
    x.assign(n, 0.0);
    B1.assign(n, 0.0);
    B2.assign(n, 0.0);
    double s1 = 0.0, s2 = 0.0;
    for(int k = 0; k < n; ++k)
    {
        const double a = x0 + k * dx, b = a + dx;
        ikeda_hull q = h;
        q.L = h.L * dx / (x1 - x0);
        q.sec.clear();
        q.sec.push_back(at(a));
        for(const ikeda_section &e : h.sec)
            if(e.x > a + 1e-12 * dx && e.x < b - 1e-12 * dx)
                q.sec.push_back(e);
        q.sec.push_back(at(b));
        q.bk_x0 = std::max(h.bk_x0, a);
        q.bk_x1 = std::min(h.bk_x1, b);
        if(q.bk_x1 <= q.bk_x0)
            q.bk_b = 0.0;
        x[k] = 0.5 * (a + b);
        ikeda_fit(q, rho, phi, w, U, B1[k], B2[k]);
        B1[k] = std::max(B1[k], 0.0);
        B2[k] = std::max(B2[k], 0.0);
        s1 += B1[k];
        s2 += B2[k];
    }
    double t1, t2;
    ikeda_fit(h, rho, phi, w, U, t1, t2);
    for(int k = 0; k < n; ++k)
    {
        B1[k] = s1 > 0.0 ? B1[k] * t1 / s1 : t1 / n;
        B2[k] = s2 > 0.0 ? B2[k] * t2 / s2 : t2 / n;
    }
}

roll_damping::roll_damping(const model &, int body, double B1, double B2, const std::string &name)
    : name_(name), b_(body), B1_(B1), B2_(B2)
{
}

void roll_damping::set_strips(const model &m, const std::vector<double> &B1, const std::vector<double> &B2,
                              const std::vector<std::vector<double>> &thx, int coord0)
{
    if(B1.empty() || B1.size() != B2.size())
        throw std::runtime_error("coral::roll_damping: B1 and B2 of each strip");
    for(const auto &t : thx)
        if(t.size() != B1.size())
            throw std::runtime_error("coral::roll_damping: a mode's rotation at each strip");
    if(!thx.empty() && (coord0 < 0 || coord0 + (int)thx.size() > m.ncoord()))
        throw std::runtime_error("coral::roll_damping: the modes' coordinates are not in the model");
    B1s_ = B1;
    B2s_ = B2;
    thx_ = thx;
    c0_ = coord0;
    B1_ = B2_ = 0.0;
    for(size_t s = 0; s < B1.size(); ++s)
    {
        B1_ += B1[s];
        B2_ += B2[s];
    }
}

std::vector<double> roll_damping::strip_moments(const model &m) const
{
    const double p = m.body(b_).w(0);  // the roll velocity: omega along the body's x axis
    if(B1s_.empty())
        return {-(B1_ + B2_ * std::fabs(p)) * p};
    std::vector<double> M(B1s_.size());
    for(size_t s = 0; s < B1s_.size(); ++s)
    {
        double ps = p;
        for(size_t q = 0; q < thx_.size(); ++q)
            ps += m.cv(c0_ + (int)q) * thx_[q][s];
        M[s] = -(B1s_[s] + B2s_[s] * std::fabs(ps)) * ps;
    }
    return M;
}

double roll_damping::moment(const model &m) const
{
    double M = 0.0;
    for(double v : strip_moments(m))
        M += v;
    return M;
}

VecX roll_damping::mode_force(const model &m) const
{
    VecX Q = VecX::Zero(thx_.size());
    const std::vector<double> M = strip_moments(m);
    for(size_t q = 0; q < thx_.size(); ++q)
        for(size_t s = 0; s < M.size(); ++s)
            Q(q) += M[s] * thx_[q][s];
    return Q;
}

void roll_damping::eval(const model &m, double, VecX &f) const
{
    const rigid_body &b = m.body(b_);
    m.add_moment(f, b_, moment(m) * b.R.col(0));
    if(!thx_.empty())
    {
        const VecX Q = mode_force(m);
        for(size_t q = 0; q < thx_.size(); ++q)
            f(m.coord_dof(c0_ + (int)q)) += Q(q);
    }
}

void roll_damping::channel_names(std::vector<std::string> &c) const
{
    c.push_back(name_ + "_M");
    c.push_back(name_ + "_P");
    for(size_t q = 0; q < thx_.size(); ++q)
        c.push_back(name_ + "_Q" + std::to_string(q + 1));
}

void roll_damping::channel_values(const model &m, double, std::vector<double> &v) const
{
    const double M = moment(m);
    v.push_back(M);
    // the power: of the strips at their own velocities
    double P = M * m.body(b_).w(0);
    const VecX Q = mode_force(m);
    for(size_t q = 0; q < thx_.size(); ++q)
        P += Q(q) * m.cv(c0_ + (int)q);
    v.push_back(P);
    for(size_t q = 0; q < thx_.size(); ++q)
        v.push_back(Q(q));
}

}  // namespace coral
