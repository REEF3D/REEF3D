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
#include"coral/aero/coral_gust_lift.h"
#include"coral/core/coral_state.h"
#include<cmath>
#include<stdexcept>

namespace coral
{

namespace
{
    // Wagner's function 1 - sum A exp(-b s), s the way in half chords: C = 1 - sum A ik/(ik + b) by least squares of the relative error against Theodorsen's function,
    // k 0.005 to 100, sum A = 1/2 (C at endless k); largest error 0.46 %
    const int terms = 3;
    const double A[terms] = {0.06160, 0.28004, 0.15836}, b[terms] = {0.01899, 0.13374, 0.51339};
}

gust_lift::gust_lift(int sections, int points) : ns_(sections), np_(points)
{
    if(ns_ < 1 || np_ < 8) throw std::runtime_error("gust_lift: one section and 8 points along the chord or more");
    reset();
}

void gust_lift::reset()
{
    G_.assign(ns_, 0.0);
    L_ = G_;
    lag_.assign(terms*ns_, 0.0);
    I_.clear();
}

// the integrals over the angle by the middles of equal parts: exact for polynomials in cos a up to the degree 2 points - 1
double gust_lift::at(int i) const {return 0.5*(1.0 - std::cos(M_PI*(i + 0.5)/np_));}

const std::vector<double> &gust_lift::step(const std::vector<double> &w, const std::vector<double> &U, const std::vector<double> &c, double dt)
{
    if((int)w.size() != ns_*np_ || (int)U.size() != ns_ || (int)c.size() != ns_ || !(dt > 0.0)) throw std::runtime_error("gust_lift: sizes");
    std::vector<double> I(ns_);
    const bool first = I_.empty();
    for(int j = 0; j < ns_; ++j)
    {
        double g = 0.0, q = 0.0;
        for(int i = 0; i < np_; ++i)
        {
            const double x = std::cos(M_PI*(i + 0.5)/np_), v = w[j*np_ + i]*M_PI/np_;
            g += v*(1.0 - x);
            q += v*(1.0 - x*x);
        }
        g *= c[j];
        I[j] = 0.5*c[j]*c[j]*q;
        // the water before the start: steady
        const double d = first ? 0.0 : g - G_[j], s = 2.0*std::fabs(U[j])*dt/c[j];
        double late = 0.0;
        for(int k = 0; k < terms; ++k)
        {
            double &x = lag_[j*terms + k];
            const double y = b[k]*s, e = std::exp(-y);
            x = x*e + A[k]*d*(y > 1.0e-8 ? (1.0 - e)/y : 1.0);
            late += x;
        }
        G_[j] = g;
        L_[j] = U[j]*(g - late);
    }
    I_.push_front(I);
    if(I_.size() > 5) I_.pop_back();
    // the rate of I at the newest time, of the highest order that the times known give
    static const double rate[5][5] = {{0, 0, 0, 0, 0}, {1, -1, 0, 0, 0}, {1.5, -2, 0.5, 0, 0}, {11.0/6.0, -3, 1.5, -1.0/3.0, 0}, {25.0/12.0, -4, 3, -4.0/3.0, 0.25}};
    const int m = (int)I_.size() - 1;
    for(int k = 0; k <= m; ++k) for(int j = 0; j < ns_; ++j) L_[j] += rate[m][k]*I_[k][j]/dt;
    return L_;
}

void gust_lift::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.vd(G_); o.vd(lag_); o.vd(L_);
    o.i((long)I_.size());
    for(const auto &x : I_) o.vd(x);
}

bool gust_lift::load_state(const std::vector<double> &v, size_t &k)
{
    state_in o{v, k};
    long m = 0;
    o.vd(G_); o.vd(lag_); o.vd(L_);
    o.i(m);
    if(!o.ok || m < 0 || m > 5) return false;
    I_.assign((size_t)m, {});
    for(auto &x : I_) o.vd(x);
    k = o.k;
    bool ok = o.ok && (int)G_.size() == ns_ && (int)L_.size() == ns_ && (int)lag_.size() == terms*ns_;
    for(const auto &x : I_) ok = ok && (int)x.size() == ns_;
    return ok;
}

}
