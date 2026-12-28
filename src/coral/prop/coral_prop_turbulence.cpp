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
#include"coral/prop/coral_prop_turbulence.h"
#include<algorithm>
#include<cmath>
#include<random>
#include<stdexcept>

namespace coral
{

double prop_turbulence::energy(double k, double w, double L)
{
    const double ke = 0.7468/L, x = k/ke;
    static const double C = 3.0*std::tgamma(17.0/6.0)/(std::tgamma(2.5)*std::tgamma(1.0/3.0));
    return C*w*w/ke*std::pow(x, 4)/std::pow(1.0 + x*x, 17.0/6.0);
}

prop_turbulence::prop_turbulence(double w, double length, double shortest, int waves, int seed) : w_(w), L_(length), shortest_(shortest), n_(waves)
{
    if(!(w >= 0.0) || !(length > 0.0) || !(shortest > 0.0)) throw std::runtime_error("turbulence: velocity >= 0, length > 0 and a shortest wave > 0");
    if(waves < 100) throw std::runtime_error("turbulence: at least 100 waves");
    const double k0 = 0.25*0.7468/length, k1 = 2.0*M_PI/shortest;
    if(!(k1 > 4.0*k0)) throw std::runtime_error("turbulence: its length is too small for the panels and steps, no wave is left");
    for(auto &q : c_) q.resize(n_);
    // the same on every machine: the engine is standard, its distributions are not
    std::mt19937_64 engine((unsigned long long)seed);
    auto random = [&] {return (double)(engine() >> 11)*0x1.0p-53;};
    // R. Roberts' sequence in three dimensions: powers of the root of x^4 = x + 1
    const double g = 1.2207440846057596;
    double s[3];
    for(double &q : s) q = random();
    const double h = std::log(k1/k0)/n_;
    double sum = 0.0;
    for(int m = 0; m < n_; ++m)
    {
        double q[3], a = 1.0;
        for(int i = 0; i < 3; ++i) {a /= g; q[i] = s[i] + (m + 1)*a; q[i] -= std::floor(q[i]);}
        // the energy of the interval by three Gauss points, the wave in its middle
        const double k = k0*std::exp((m + 0.5)*h);
        double E = 0.0;
        for(int i = -1; i <= 1; ++i) {const double p = k*std::exp(0.5*h*i*std::sqrt(0.6)); E += (i ? 5.0 : 8.0)/18.0*p*energy(p, w, length)*h;}
        sum += E;
        const double z = 1.0 - 2.0*q[0], r = std::sqrt(std::max(0.0, 1.0 - z*z)), f = 2.0*M_PI*q[1], b = 2.0*M_PI*q[2], A = std::sqrt(4.0*E);
        const Vec3 e(z, r*std::cos(f), r*std::sin(f)), u(-r, z*std::cos(f), z*std::sin(f)), v(0.0, -std::sin(f), std::cos(f));
        const Vec3 d = A*(std::cos(b)*u + std::sin(b)*v);
        for(int i = 0; i < 3; ++i) {c_[i][m] = k/(2.0*M_PI)*e(i); c_[4 + i][m] = d(i);}
        c_[3][m] = random();
    }
    share_ = w > 0.0 ? sum/(1.5*w*w) : 0.0;
}

Vec3 prop_turbulence::at(const Vec3 &x) const
{
    // cos(2 pi q) by a polynomial over -1/2 to 1/2, error 1.4e-7: the field stays free of divergence whatever the function is
    constexpr int block = 64;
    const double X = x(0), Y = x(1), Z = x(2);
    double sx = 0.0, sy = 0.0, sz = 0.0, c[block];
    for(int b = 0; b < n_; b += block)
    {
        const int e = std::min(block, n_ - b);
        const double *kx = &c_[0][b], *ky = &c_[1][b], *kz = &c_[2][b], *p = &c_[3][b], *ax = &c_[4][b], *ay = &c_[5][b], *az = &c_[6][b];
        for(int i = 0; i < e; ++i)
        {
            double q = kx[i]*X + ky[i]*Y + kz[i]*Z + p[i];
            q -= std::floor(q + 0.5);
            const double s = q*q;
            c[i] = 1.0 + s*(-19.739208802178716 + s*(64.939394022668 + s*(-85.456817206693 + s*(60.244641371870
                   + s*(-26.426256783374 + s*(7.9035363713184 + s*(-1.7143907110886 + s*0.28200596845579)))))));
        }
        for(int i = 0; i < e; ++i) sx += ax[i]*c[i];
        for(int i = 0; i < e; ++i) sy += ay[i]*c[i];
        for(int i = 0; i < e; ++i) sz += az[i]*c[i];
    }
    return Vec3(sx, sy, sz);
}

}
