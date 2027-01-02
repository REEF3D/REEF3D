/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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
// REEF3D::CORAL: single armour wires that slide in a cable that bends, see coral_armour_wires.h.

#include"coral/mooring/coral_armour_wires.h"
#include"coral/core/coral_parallel.h"
#include"coral/core/coral_state.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

void armour_wires::open(const std::vector<armour_layer> &layers, double mu, double p, double kT, const std::vector<double> &s)
{
    layer_ = layers;
    mu_ = mu;
    p_ = p;
    kT_ = kT;
    any_ = false;
    bad_ = 0;
    if(layers.empty() || s.size() < 2 || !(s.back() > s.front()))
        throw std::runtime_error("armour wires: no layer or no length");
    double turn = 1.0e30;
    for(const armour_layer &l : layer_)
    {
        if(l.n < 1 || !(l.d > 0.0) || !(l.r > l.d) || !(std::fabs(l.lay) > 0.01) || !(std::fabs(l.lay) < 1.2))
            throw std::runtime_error("armour wires: a layer needs wires, their diameter, a larger radius and a lay angle of 1 to 68 deg");
        turn = std::min(turn, 2.0*M_PI*l.r/std::tan(std::fabs(l.lay)));
    }
    const double L = s.back() - s.front();
    n_ = std::max(8, (int)std::ceil(L*per_turn/turn)) + 1;
    dx_ = L/(n_ - 1);
    s0_ = s.front();
    at_.resize(n_ - 1);
    wt_.resize(n_ - 1);
    for(int i=0; i<n_-1; ++i)
    {
        const double x = place(i);
        const int j = std::clamp((int)(std::upper_bound(s.begin(), s.end(), x) - s.begin()) - 1, 0, (int)s.size() - 2);
        at_[i] = j;
        wt_[i] = s[j+1] > s[j] ? std::clamp((x - s[j])/(s[j+1] - s[j]), 0.0, 1.0) : 0.0;
    }
    for(auto *v : {&ku_, &kw_, &T_, &ku0_, &kw0_})
        v->assign(n_ - 1, 0.0);
    w_.assign(layer_.size()*per_layer, wire());
    for(int k=0; k<wires(); ++k)
    {
        const armour_layer &l = layer(k);
        wire &w = w_[k];
        const double ca = std::cos(l.lay);
        w.A = 0.25*M_PI*l.d*l.d;
        w.EA = E*w.A;
        w.ds = dx_/ca;
        w.kt = 4.0*w.EA/(w.ds*w.ds);           // decay length: half an element
        w.rc = l.r*ca*ca;
        w.cs.resize(n_ - 1);
        w.sn.resize(n_ - 1);
        for(int i=0; i<n_-1; ++i)
        {
            w.cs[i] = std::cos(angle(k, i));
            w.sn[i] = std::sin(angle(k, i));
        }
        for(auto *v : {&w.F, &w.e})
            v->assign(n_ - 1, 0.0);
        for(auto *v : {&w.u, &w.z, &w.q, &w.a, &w.b, &w.c, &w.d, &w.g, &w.p})
            v->assign(n_, 0.0);
    }
}

double armour_wires::angle(int w, int i) const
{
    const armour_layer &l = layer(w);
    return 2.0*M_PI*(w%per_layer)/per_layer + (place(i) - s0_)*std::tan(l.lay)/l.r;
}

double armour_wires::line_load(int k, double T) const
{
    const armour_layer &l = layer_[k];
    const double s = std::sin(l.lay);
    return std::max(kT_*T, 0.0)*0.25*M_PI*l.d*l.d*s*s/l.r;
}

double armour_wires::even_bend_stress(int k, double T) const
{
    const armour_layer &l = layer_[k];
    double P = 0.0;
    for(int j=0; j<k; ++j) P += line_load(j, T)*layer_[j].n/l.n;
    const double q = mu_*(line_load(k, T) + 2.0*P + p_*4.0*M_PI*l.r/l.n);
    return q*M_PI*l.r/(2.0*std::sin(std::fabs(l.lay)))/(0.25*M_PI*l.d*l.d);
}

void armour_wires::step(const std::vector<double> &cu, const std::vector<double> &cw, const std::vector<double> &T,
                        const std::function<void(int w)> &done)
{
    const int ne = n_ - 1, nl = (int)layer_.size();
    for(int i=0; i<ne; ++i)
    {
        const int j = at_[i];
        const double b = wt_[i], a = 1.0 - b;
        ku_[i] = a*cu[j] + b*cu[j+1];
        kw_[i] = a*cw[j] + b*cw[j+1];
        T_[i] = a*T[j] + b*T[j+1];
    }
    const bool first = !any_;
    if(first)
    {
        ku0_ = ku_;
        kw0_ = kw_;
        any_ = true;
    }
    // friction of each layer without the friction forces of its own wires
    std::vector<std::vector<double>> q0(nl, std::vector<double>(ne));
    for(int i=0; i<ne; ++i)
    {
        double all = 0.0;                          // the load of the layers outside, all wires
        for(int k=0; k<nl; ++k)
        {
            q0[k][i] = mu_*(2.0*all/layer_[k].n + p_*4.0*M_PI*layer_[k].r/layer_[k].n);
            all += line_load(k, T_[i])*layer_[k].n;
        }
    }
    parallel_for(wires(), [&](int k)
    {
        wire &w = w_[k];
        const armour_layer &l = layer(k);
        const std::vector<double> &q = q0[k/per_layer];
        if(!first)
        {
            const double f = mu_*std::sin(l.lay)*std::sin(l.lay)/l.r;
            // at the elements, then half of both sides to the nodes
            for(int i=0; i<ne; ++i) w.g[i] = q[i] + f*std::max(kT_*T_[i]*w.A + w.F[i], 0.0);
            w.q[0] = w.g[0];
            w.q[ne] = w.g[ne-1];
            for(int i=1; i<ne; ++i) w.q[i] = 0.5*(w.g[i-1] + w.g[i]);
            for(int i=0; i<ne; ++i) w.e[i] = -w.rc*(w.cs[i]*(ku_[i] - ku0_[i]) + w.sn[i]*(kw_[i] - kw0_[i]));
            solve(w);
        }
        if(done) done(k);
    });
    bad_ = 0;
    for(const wire &w : w_) bad_ += w.bad;
}

void armour_wires::solve(wire &w) const
{
    const int N = n_;
    const double k = w.EA/w.ds, ktl = w.kt*w.ds, tol = 1.0e-4*w.ds**std::max_element(w.q.begin(), w.q.end()) + 1.0e-11*w.EA;      // a force
    std::vector<double> &u = w.u, &z = w.z, &F = w.F, &g = w.g, &p = w.p;
    const std::vector<double> &q = w.q, &e = w.e;
    double *const a = w.a.data(), *const b = w.b.data(), *const d = w.d.data();
    auto fric = [&](int i, double v) {const double t = ktl*(v - z[i]), m = q[i]*w.ds; return t > m ? m : (t < -m ? -m : t);};
    // the ends are held: u_0 = u_N-1 = 0
    int it = 0;
    for(; it<300; ++it)
    {
        double m = 0.0;
        for(int i=0; i<N-1; ++i) F[i] = w.EA*e[i] + k*(u[i+1] - u[i]);
        g[0] = g[N-1] = 0.0;
        for(int i=1; i<N-1; ++i)
        {
            g[i] = fric(i, u[i]) + F[i-1] - F[i];
            m = std::max(m, std::fabs(g[i]));
        }
        if(m < tol) break;
        // (k tridiagonal + friction) p = -g
        b[0] = 1.0; d[0] = 0.0; a[0] = 0.0;
        for(int i=1; i<N-1; ++i)
        {
            const double t = ktl*std::fabs(u[i] - z[i]) < q[i]*w.ds ? ktl : 1.0e-7*ktl;
            const double f = i > 1 ? k/b[i-1] : 0.0;       // the row of the held end has no coupling
            b[i] = 2.0*k + t - f*k;
            d[i] = -g[i] + f*d[i-1];
        }
        p[0] = p[N-1] = 0.0;
        for(int i=N-2; i>0; --i) p[i] = (d[i] + k*p[i+1])/b[i];
        // the slope of the energy along p between two nodes that stay; cut the step where it turns. First the whole wire, else
        // piece by piece, each between nodes with little of it: a tight place must not hold up the rest of the cable
        auto take = [&](int i0, int i1, bool all)
        {
            double s0 = 0.0, s1 = 0.0;
            for(int i=i0; i<i1; ++i) {const double dp = p[i+1] - p[i]; s0 += F[i]*dp; s1 += k*dp*dp;}
            auto slope = [&](double al) {double s = s0 + s1*al; for(int i=i0+1; i<i1; ++i) s += fric(i, u[i] + al*p[i])*p[i]; return s;};
            const double y0 = slope(0.0), lim = 0.1*std::fabs(y0);
            double al = 1.0;
            if(y0 >= 0.0) return false;
            const double y1 = slope(1.0);
            if(y1 > lim)
            {
                if(all) return false;
                // false position (Illinois)
                double xl = 0.0, yl = y0, xr = 1.0, yr = y1;
                for(int j=0; j<30; ++j)
                {
                    al = (xl*yr - xr*yl)/(yr - yl);
                    const double y = slope(al);
                    if(std::fabs(y) < lim) break;
                    if(y > 0.0) {xr = al; yr = y; yl *= 0.5;}
                    else {xl = al; yl = y; yr *= 0.5;}
                }
            }
            for(int i=i0+1; i<i1; ++i) u[i] += al*p[i];
            return true;
        };
        if(!take(0, N-1, true))
        {
            int i0 = 0;
            double top = 0.0;
            for(int i=1; i<N; ++i)
            {
                top = std::max(top, std::fabs(p[i]));
                if(i < N-1 && (i < i0 + 5 || std::fabs(p[i]) > 0.1*top)) continue;
                p[i] = 0.0;
                take(i0, i, false);
                i0 = i;
                top = 0.0;
            }
        }
    }
    if(it == 300)
    {
        ++w.bad;
        for(int i=0; i<N-1; ++i) F[i] = w.EA*e[i] + k*(u[i+1] - u[i]);
    }
    for(int i=0; i<N; ++i)
    {
        const double x = u[i] - z[i], m = q[i]/w.kt;
        if(x > m) z[i] = u[i] - m;
        else if(x < -m) z[i] = u[i] + m;
    }
}

void armour_wires::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.i((long)n_);
    o.i((long)w_.size());
    o.i(any_ ? 1L : 0L);
    for(const auto *x : {&ku0_, &kw0_})
        for(double y : *x) o.d(y);
    for(const wire &w : w_)
        for(const auto *x : {&w.u, &w.z, &w.F})
            for(double y : *x) o.d(y);
}

bool armour_wires::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    size_t n = 0, nw = 0, any = 0;
    in.i(n); in.i(nw); in.i(any);
    if(!in.ok || n != (size_t)n_ || nw != w_.size())
        return false;
    any_ = any > 0;
    for(auto *x : {&ku0_, &kw0_})
        for(double &y : *x) in.d(y);
    for(wire &w : w_)
        for(auto *x : {&w.u, &w.z, &w.F})
            for(double &y : *x) in.d(y);
    k = in.k;
    return in.ok;
}

}
