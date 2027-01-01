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

#include"coral/prop/coral_prop_section.h"
#include<Eigen/LU>
#include<algorithm>
#include<array>
#include<cmath>
#include<cstdio>
#include<stdexcept>

namespace coral
{
namespace
{
    // a number with its derivatives by what an interval between two stations depends on: c, theta, delta1, U, x of both ends, and the place of the transition
    constexpr int K = 11;
    struct num
    {
        double v;
        std::array<double, K> d;
        num(double a=0.0) : v(a) {d.fill(0.0);}
        num(double a, int k) : v(a) {d.fill(0.0); d[k] = 1.0;}
        num with(double value, double slope) const {num r; r.v = value; for(int k = 0; k < K; ++k) r.d[k] = slope*d[k]; return r;}
    };
    num operator+(const num &a, const num &b) {num r; r.v = a.v + b.v; for(int k = 0; k < K; ++k) r.d[k] = a.d[k] + b.d[k]; return r;}
    num operator-(const num &a, const num &b) {num r; r.v = a.v - b.v; for(int k = 0; k < K; ++k) r.d[k] = a.d[k] - b.d[k]; return r;}
    num operator*(const num &a, const num &b) {num r; r.v = a.v*b.v; for(int k = 0; k < K; ++k) r.d[k] = a.d[k]*b.v + a.v*b.d[k]; return r;}
    num operator/(const num &a, const num &b) {num r; r.v = a.v/b.v; for(int k = 0; k < K; ++k) r.d[k] = (a.d[k] - r.v*b.d[k])/b.v; return r;}
    num log(const num &a) {return a.with(std::log(a.v), 1.0/a.v);}
    num exp(const num &a) {const double e = std::exp(a.v); return a.with(e, e);}
    num sqrt(const num &a) {const double e = std::sqrt(a.v); return a.with(e, 0.5/e);}
    num tanh(const num &a) {const double e = std::tanh(a.v); return a.with(e, 1.0 - e*e);}
    num pow(const num &a, double p) {const double e = std::pow(a.v, p - 1.0); return a.with(a.v*e, p*e);}
    num abs(const num &a) {return a.v < 0.0 ? num(0.0) - a : a;}
    num sq(const num &a) {return a*a;}
    num least(const num &a, const num &b) {return a.v < b.v ? a : b;}
    num most(const num &a, const num &b) {return a.v > b.v ? a : b;}

    // constants of XFOIL 6.97
    const double GA = 6.70, GB = 0.75, GC = 18.0, lag = 5.6, wake_length = 0.9, CT = 0.5/(GA*GA*GB);

    // energy over momentum thickness, friction/(1/2 rho U^2) and 2 dissipation/(rho U^3 Hs) of a laminar layer; H = delta1/theta, R = U theta/nu
    num energy_laminar(const num &H)
    {
        const num a = H - 4.35;
        if(H.v < 4.35) return 0.0111*sq(a)/(H + 1.0) - 0.0278*sq(a)*a/(H + 1.0) + 1.528 - 0.0002*sq(a*H);
        return 0.015*sq(a)/H + 1.528;
    }
    num friction_laminar(const num &H, const num &R)
    {
        if(H.v < 5.5) return (0.0727*pow(5.5 - H, 3.0)/(H + 1.0) - 0.07)/R;
        return (0.015*sq(1.0 - 1.0/(H - 4.5)) - 0.07)/R;
    }
    num loss_laminar(const num &H, const num &R)
    {
        if(H.v < 4.0) return (0.00205*pow(4.0 - H, 5.5) + 0.207)/R;
        const num b = sq(H - 4.0);
        return (-0.0016*b/(1.0 + 0.02*b) + 0.207)/R;
    }
    num energy_turbulent(const num &H, const num &R)
    {
        const num Ho = R.v > 400.0 ? 3.0 + 400.0/R : num(4.0), r = most(R, 200.0);
        if(H.v < Ho.v)
        {
            const num h = (Ho - H)/(Ho - 1.0);
            return (0.5 - 4.0/r)*sq(h)*1.5/(H + 0.5) + 1.5 + 4.0/r;
        }
        const num g = log(r), a = H - Ho, b = a + 4.0/g;
        return sq(a)*(0.007*g/sq(b) + 0.015/H) + 1.5 + 4.0/r;
    }
    num friction_turbulent(const num &H, const num &R)
    {
        const num g = most(log(R), 3.0), e = most(-1.33*H, -20.0);
        return 0.3*exp(e)*exp((-1.74 - 0.31*H)*log(g/2.3026)) + 1.1e-4*(tanh(4.0 - H/0.875) - 1.0);
    }

    enum kind {laminar, turbulent, wake};
    struct end
    {
        num c, t, d, U, x;                                      // shear or n, theta, delta1, speed, way
        num H, Hk, R, Hs, Us, Cq, Cf, Di, De;                   // Us: speed of the slip, Cq: shear in equilibrium, De: whole thickness
    };
    void relations(end &p, kind k, double Re)
    {
        p.H = p.d/p.t;
        p.Hk = most(p.H, k == wake ? 1.00005 : 1.05);
        p.R = Re*p.U*p.t;
        p.De = least((3.15 + 1.72/(p.Hk - 1.0))*p.t + p.d, 12.0*p.t);
        if(k == laminar)
        {
            p.Hs = energy_laminar(p.Hk);
            p.Cf = friction_laminar(p.Hk, p.R);
            p.Di = loss_laminar(p.Hk, p.R);
            return;
        }
        p.Hs = energy_turbulent(p.Hk, p.R);
        p.Us = 0.5*p.Hs*(1.0 - (p.Hk - 1.0)/(GB*p.H));
        if(k == turbulent && p.Us.v > 0.95) p.Us = 0.98;
        if(k == wake && p.Us.v > 0.99995) p.Us = 0.99995;
        const num h = k == turbulent ? most(p.Hk - 1.0 - GC/p.R, 0.01) : p.Hk - 1.0, over = 2.0/p.Hs;
        p.Cq = sqrt(CT*p.Hs*(p.Hk - 1.0)*sq(h)/((1.0 - p.Us)*p.H*sq(p.Hk)));
        p.Cf = p.Di = 0.0;
        if(k == turbulent)
        {
            const num f = friction_turbulent(p.Hk, p.R), low = 2.1/log(p.R);
            p.Cf = most(f, friction_laminar(p.Hk, p.R));
            p.Di = 0.5*f*p.Us*over*(0.5 + 0.5*tanh((p.Hk - 1.0)/low));
        }
        p.Di = p.Di + (sq(p.c)*(0.995 - p.Us) + 0.15*sq(0.995 - p.Us)/p.R)*over;
        if(k == turbulent) p.Di = most(p.Di, loss_laminar(p.Hk, p.R));
        else p.Di = 2.0*most(p.Di, 2.2*sq(1.0 - 1.0/p.Hk)/p.Hk/(energy_laminar(p.Hk)*p.R));
    }

    // dn/dx of the strongest waves
    num waves_growth(const end &p)
    {
        const num h = 1.0/(p.Hk - 1.0), crit = 2.492*pow(h, 0.43) + 0.7*(tanh(14.0*h - 9.24) + 1.0), lR = log(p.R)/std::log(10.0);
        if(lR.v < crit.v - 0.08) return 0.0;
        const num r = (lR - crit + 0.08)/0.16, ramp = r.v >= 1.0 ? num(1.0) : 3.0*sq(r) - 2.0*sq(r)*r;
        return (-0.05 + 2.7*h - 5.5*sq(h) + 3.0*sq(h)*h)*(0.028*(p.Hk - 1.0) - 0.0345*exp(num(0.0) - sq(3.87*h - 2.52)))/p.t*ramp;
    }
    num waves_growth(const end &a, const end &b, double crit)
    {
        const num s = 0.5*(sq(waves_growth(a)) + sq(waves_growth(b)));
        return (s.v > 0.0 ? sqrt(s) : num(0.0)) + 0.002*exp(num(0.0) - least(20.0*(crit - 0.5*(a.c + b.c)), 20.0))/(a.t + b.t);
    }

    // equations of an interval: [0] n or the lag of the shear, [1] momentum, [2] energy; first: the flow from a stagnation point, where a is b
    void equations(const end &a, const end &b, kind k, double crit, bool first, num r[3])
    {
        const num lx = first ? num(1.0) : log(b.x/a.x), lU = first ? num(1.0) : log(b.U/a.U), lt = first ? num(0.0) : log(b.t/a.t), lH = first ? num(0.0) : log(b.Hs/a.Hs);
        const num l = log(abs((b.Hk - 1.0)/(a.Hk - 1.0))), w = 1.0 - 0.5*exp(num(0.0) - least(sq(l), 15.0)*(k == wake ? 1.0 : 5.0)/sq(b.Hk));
        auto at = [&](const num &p, const num &q) {return (1.0 - w)*p + w*q;};                  // upwind where H changes fast
        if(first) r[0] = b.c;
        else if(k == laminar) r[0] = b.c - a.c - waves_growth(a, b, crit)*(b.x - a.x);
        else
        {
            const num H = at(a.Hk, b.Hk), R = 0.5*(a.R + b.R), D = 0.5*(a.De + b.De), dx = b.x - a.x;
            const double L = k == wake ? wake_length : 1.0;
            const num h = k == turbulent ? most(H - 1.0 - GC/R, 0.01) : H - 1.0;
            const num even = (0.5*at(a.Cf, b.Cf) - sq(h/(GA*L*H)))/(GB*0.5*(a.d + b.d));         // dU/dx/U of a layer in equilibrium
            r[0] = lag*1.333/(1.0 + 0.5*(a.Us + b.Us))*(at(a.Cq, b.Cq) - L*at(a.c, b.c))*dx - 2.0*D*log(b.c/a.c) + 2.0*D*(even*dx - lU);
        }
        num mid = 0.0;
        const num Hm = 0.5*(a.Hk + b.Hk), Rm = 0.5*(a.R + b.R), H = 0.5*(a.H + b.H);
        if(k == laminar) mid = friction_laminar(Hm, Rm);
        if(k == turbulent) mid = most(friction_turbulent(Hm, Rm), friction_laminar(Hm, Rm));
        r[1] = lt + (H + 2.0)*lU - 0.5*lx*(0.5*mid*(a.x + b.x)/(a.t + b.t) + 0.25*(a.Cf*a.x/a.t + b.Cf*b.x/b.t));
        r[2] = lH + (1.0 - H)*lU + lx*(0.5*at(a.Cf*a.x/a.t, b.Cf*b.x/b.t) - at(a.Di*a.x/a.t, b.Di*b.x/b.t));
    }

    struct place {double c, t, d, U, x;};
    end make(const place &p, int k) {end e; e.c = num(p.c, k); e.t = num(p.t, k + 1); e.d = num(p.d, k + 2); e.U = num(p.U, k + 3); e.x = num(p.x, k + 4); return e;}
    enum step_kind {begin, smooth, change, rough, behind};      // the first station; laminar; transition inside; turbulent; wake
    // trip: forced transition at this x. Returns where the transition is
    double interval(const place &p, const place &q, step_kind s, double Re, double crit, double trip, num r[3])
    {
        end a = make(s == begin ? q : p, s == begin ? 5 : 0), b = make(q, 5);
        if(s != change)
        {
            const kind k = s == behind ? wake : s == rough ? turbulent : laminar;
            relations(a, k, Re);
            relations(b, k, Re);
            equations(a, b, k, crit, s == begin, r);
            return 0.0;
        }
        relations(a, laminar, Re);
        end m;
        auto between = [&](const num &x)
        {
            const num w = (x - a.x)/(b.x - a.x);
            m.x = x;
            m.t = a.t + w*(b.t - a.t);
            m.d = a.d + w*(b.d - a.d);
            m.U = a.U + w*(b.U - a.U);
            m.c = crit;
            relations(m, laminar, Re);
        };
        const double dx = q.x - p.x, lo = p.x + 1e-6*dx, hi = q.x - 1e-6*dx;
        auto missing = [&](const num &x) {between(x); return crit - a.c - waves_growth(a, m, crit)*(x - a.x);};
        double u = lo, o = hi, x = hi;
        bool free = missing(num(hi)).v < 0.0;
        if(free && p.c < crit)
        {
            for(int i = 0; i < 60 && o - u > 1e-13*dx; ++i) {x = 0.5*(u + o); (missing(num(x)).v > 0.0 ? u : o) = x;}
        }
        else if(free) x = lo;
        if(trip < x) {x = std::max(lo, trip); free = false;}
        num X;
        if(free && x > lo)
        {
            const num g = missing(num(x, 10));
            X.v = x;
            for(int k = 0; k < 10; ++k) X.d[k] = -g.d[k]/g.d[10];
        }
        else {const double w = (x - p.x)/dx; X = a.x + w*(b.x - a.x);}                          // stays on the wall
        between(X);
        num r1[3], r2[3];
        equations(a, m, laminar, crit, false, r1);
        relations(m, turbulent, Re);
        m.c = least(1.8*exp(-3.3/(m.Hk - 1.0))*m.Cq, 0.25);
        relations(m, turbulent, Re);
        relations(b, turbulent, Re);
        equations(m, b, turbulent, crit, false, r2);
        r[0] = r2[0];
        r[1] = r1[1] + r2[1];
        r[2] = r1[2] + r2[2];
        return x;
    }

    // a straight piece from A to B with strengths that change linearly, at P: shares of the strengths at A and B. e1 along it, e2 to its left
    struct piece
    {
        double L, X, h, ex, ey;
        piece(double ax, double ay, double bx, double by, double px, double py)
        {
            L = std::hypot(bx - ax, by - ay);
            ex = (bx - ax)/L;
            ey = (by - ay)/L;
            X = (px - ax)*ex + (py - ay)*ey;
            h = -(px - ax)*ey + (py - ay)*ex;
        }
        static double ln(double r2) {return 0.5*std::log(std::max(r2, 1e-28));}
        // stream function of vortices, clockwise (int ln r)
        void vortex(double &f, double &g) const
        {
            const double b = X - L, H = std::fabs(h);
            auto G = [&](double a) {return a*ln(a*a + h*h) - a + (H > 0.0 ? H*std::atan(a/H) : 0.0);};
            auto M = [&](double a) {const double r = a*a + h*h; return 0.5*r*ln(r) - 0.25*r;};
            const double I = G(X) - G(b);
            g = (X*I - M(X) + M(b))/L;
            f = I - g;
        }
        // of sources (int angle). The line where the angle jumps goes away from the body: to the right of the piece, or along it (downstream: a wake)
        void source(bool downstream, double &f, double &g) const
        {
            const double b = X - L, c = downstream ? -h : h, sign = downstream ? 1.0 : -1.0;
            auto w = [&](double a) {return downstream ? std::atan2(-h, -a) : std::atan2(a, h);};
            auto F = [&](double a) {return a*w(a) - c*ln(a*a + h*h);};
            auto M = [&](double a) {return 0.5*(a*a + h*h)*w(a) - 0.5*c*a;};
            double J = M(X) - M(b);
            if(!downstream && h < 0.0 && X > 0.0 && b < 0.0) J -= M_PI*h*h;
            const double I = F(X) - F(b);
            g = sign*(X*I - J)/L;
            f = sign*I - g;
        }
        // their velocities along (tx, ty)
        void velocity(double tx, double ty, double &vf, double &vg, double &sf, double &sg) const
        {
            const double b = X - L, T = std::atan2(h*L, X*b + h*h), l = ln(X*X + h*h) - ln(b*b + h*h), t1 = tx*ex + ty*ey, t2 = -tx*ey + ty*ex;
            const double p = (X*T - h*l)/L, q = (X*l - L + h*T)/L;
            vg = t1*p - t2*q;
            vf = t1*T - t2*l - vg;
            sg = t1*q + t2*p;
            sf = t1*l + t2*T - sg;
        }
    };
}

void section_nodes(const std::vector<double> &px, const std::vector<double> &py, int n, std::vector<double> &x, std::vector<double> &y)
{
    const int m = (int)px.size();
    if(m < 7 || py.size() != px.size() || n < 20) throw std::invalid_argument("section: too few points");
    // the trailing edge is brought to one point, in proportion to the way from the nose
    int nose = 0;
    const double ex = 0.5*(px[0] + px[m - 1]), ey = 0.5*(py[0] + py[m - 1]);
    for(int i = 0; i < m; ++i) if(std::hypot(px[i] - ex, py[i] - ey) > std::hypot(px[nose] - ex, py[nose] - ey)) nose = i;
    std::vector<double> X(px), Y(py), s(m, 0.0);
    for(int i = 0; i < m; ++i)
    {
        const double w = 1.0 - std::hypot(px[i] - ex, py[i] - ey)/std::hypot(px[nose] - ex, py[nose] - ey), side = i < nose ? 1.0 : -1.0;
        X[i] -= side*std::max(0.0, w)*0.5*(px[0] - px[m - 1]);
        Y[i] -= side*std::max(0.0, w)*0.5*(py[0] - py[m - 1]);
    }
    X[0] = X[m - 1] = ex;
    Y[0] = Y[m - 1] = ey;
    for(int i = 1; i < m; ++i) s[i] = s[i - 1] + std::hypot(X[i] - X[i - 1], Y[i] - Y[i - 1]);
    // cubic splines over the way, without curvature at the trailing edge
    auto spline = [&](const std::vector<double> &f)
    {
        std::vector<double> c(m, 0.0), u(m, 0.0);
        for(int i = 1; i < m - 1; ++i)
        {
            const double g = (s[i] - s[i - 1])/(s[i + 1] - s[i - 1]), p = g*c[i - 1] + 2.0;
            c[i] = (g - 1.0)/p;
            u[i] = (6.0*((f[i + 1] - f[i])/(s[i + 1] - s[i]) - (f[i] - f[i - 1])/(s[i] - s[i - 1]))/(s[i + 1] - s[i - 1]) - g*u[i - 1])/p;
        }
        c[m - 1] = 0.0;
        for(int i = m - 2; i >= 0; --i) c[i] = c[i]*c[i + 1] + u[i];
        return c;
    };
    const std::vector<double> cx = spline(X), cy = spline(Y);
    auto at = [&](const std::vector<double> &f, const std::vector<double> &c, double q)
    {
        int i = (int)(std::upper_bound(s.begin(), s.end(), q) - s.begin()) - 1;
        i = std::max(0, std::min(m - 2, i));
        const double h = s[i + 1] - s[i], b = (q - s[i])/h, a = 1.0 - b;
        return a*f[i] + b*f[i + 1] + ((a*a*a - a)*c[i] + (b*b*b - b)*c[i + 1])*h*h/6.0;
    };
    // the nose: farthest from the trailing edge
    double lo = s[std::max(0, nose - 1)], hi = s[std::min(m - 1, nose + 1)];
    auto far = [&](double q) {return std::hypot(at(X, cx, q) - ex, at(Y, cy, q) - ey);};
    for(int i = 0; i < 80; ++i) {const double a = lo + (hi - lo)/3.0, b = hi - (hi - lo)/3.0; (far(a) < far(b) ? lo : hi) = far(a) < far(b) ? a : b;}
    const double sn = 0.5*(lo + hi);
    const int half = n/2;
    x.resize(2*half + 1);
    y.resize(2*half + 1);
    for(int i = 0; i <= 2*half; ++i)
    {
        const double w = 0.5*(1.0 - std::cos(M_PI*(i <= half ? i : i - half)/half)), q = i <= half ? sn*w : sn + (s[m - 1] - sn)*w;
        x[i] = at(X, cx, q);
        y[i] = at(Y, cy, q);
    }
    x[0] = x[2*half] = ex;
    y[0] = y[2*half] = ey;
}

prop_section_flow::prop_section_flow(const std::vector<double> &x, const std::vector<double> &y) : n_((int)x.size()), x_(x), y_(y)
{
    if(n_ < 21 || y.size() != x.size()) throw std::invalid_argument("section: too few nodes");
    double area = 0.0;
    s_.assign(n_, 0.0);
    for(int i = 1; i < n_; ++i)
    {
        s_[i] = s_[i - 1] + std::hypot(x_[i] - x_[i - 1], y_[i] - y_[i - 1]);
        if(!(s_[i] > s_[i - 1])) throw std::invalid_argument("section: two nodes are one");
        area += 0.5*(x_[i - 1]*y_[i] - x_[i]*y_[i - 1]);
    }
    if(std::hypot(x_[0] - x_[n_ - 1], y_[0] - y_[n_ - 1]) > 1e-9 || !(area > 0.0)) throw std::invalid_argument("section: closed, from the trailing edge over the back to the nose and along the face");
    const int w = n_/12 + 10;
    nw_ = w;
    influence();
}

// gamma at the nodes from psi the same at all of them
void prop_section_flow::influence()
{
    const int n = n_;
    MatX A = MatX::Zero(n + 1, n + 1);
    for(int i = 0; i < n - 1; ++i)
    {
        for(int j = 0; j < n - 1; ++j)
        {
            double f, g;
            piece(x_[j], y_[j], x_[j + 1], y_[j + 1], x_[i], y_[i]).vortex(f, g);
            A(i, j) += f/(2.0*M_PI);
            A(i, j + 1) += g/(2.0*M_PI);
        }
        A(i, n) = -1.0;
    }
    // both nodes of the trailing edge are one point and give one equation. The other: no velocity just inside of it, along the line between the two sides
    double ax = x_[1] - x_[0], ay = y_[1] - y_[0], bx = x_[n - 2] - x_[0], by = y_[n - 2] - y_[0];
    const double la = std::hypot(ax, ay), lb = std::hypot(bx, by);
    bx_ = ax/la + bx/lb;
    by_ = ay/la + by/lb;
    const double l = std::hypot(bx_, by_);
    bx_ /= l;
    by_ /= l;
    px_ = x_[0] + 0.1*std::min(la, lb)*bx_;
    py_ = y_[0] + 0.1*std::min(la, lb)*by_;
    for(int j = 0; j < n - 1; ++j)
    {
        double vf, vg, sf, sg;
        piece(x_[j], y_[j], x_[j + 1], y_[j + 1], px_, py_).velocity(bx_, by_, vf, vg, sf, sg);
        A(n - 1, j) += vf/(2.0*M_PI);
        A(n - 1, j + 1) += vg/(2.0*M_PI);
    }
    A(n, 0) = A(n, n - 1) = 1.0;
    inverse_ = A.partialPivLu().inverse();
    MatX b = MatX::Zero(n + 1, 2);
    for(int i = 0; i < n - 1; ++i) {b(i, 0) = -y_[i]; b(i, 1) = x_[i];}
    b(n - 1, 0) = -bx_;
    b(n - 1, 1) = -by_;
    gamma_ = (inverse_*b).topRows(n);
}

// strengths of the sources at the ends and in the middle of the pieces, from the mass defects at the nodes: linear between them, so that the velocity stays finite
template<class F> static void sources(const std::vector<double> &s, int j, F add)
{
    // the piece j .. j+1 in two halves; add(half, end, node, share)
    const int n = (int)s.size();
    auto middle = [&](int i, double w, int half, int e) {const double d = w/(s[i + 1] - s[i]); add(half, e, i, -d); add(half, e, i + 1, d);};
    auto node = [&](int i, int half, int e)
    {
        if(i == 0) middle(0, 1.0, half, e);
        else if(i == n - 1) middle(n - 2, 1.0, half, e);
        else {const double a = s[i] - s[i - 1], b = s[i + 1] - s[i]; middle(i - 1, b/(a + b), half, e); middle(i, a/(a + b), half, e);}
    };
    node(j, 0, 0);
    middle(j, 1.0, 0, 1);
    middle(j, 1.0, 1, 0);
    node(j + 1, 1, 1);
}

// the wake along the flow without layers; then D
void prop_section_flow::wake(double angle)
{
    const int n = n_, nw = nw_, all = n + nw;
    const double c = std::cos(angle), s = std::sin(angle);
    const VecX g = gamma_*Eigen::Vector2d(c, s);
    wx_.assign(nw, 0.0);
    wy_.assign(nw, 0.0);
    ws_.assign(nw, 0.0);
    std::vector<double> tx(nw), ty(nw);
    auto velocity = [&](double px, double py, double &u, double &v)
    {
        u = c;
        v = s;
        for(int j = 0; j < n - 1; ++j)
        {
            const piece p(x_[j], y_[j], x_[j + 1], y_[j + 1], px, py);
            double vf, vg, sf, sg;
            p.velocity(1.0, 0.0, vf, vg, sf, sg);
            u += (vf*g[j] + vg*g[j + 1])/(2.0*M_PI);
            p.velocity(0.0, 1.0, vf, vg, sf, sg);
            v += (vf*g[j] + vg*g[j + 1])/(2.0*M_PI);
        }
        const double l = std::hypot(u, v);
        u /= l;
        v /= l;
    };
    // one chord long; the steps grow from that at the trailing edge
    const double first = std::min(s_[1], s_[n - 1] - s_[n - 2]);
    double lo = 1.0 + 1e-9, hi = 4.0;
    for(int i = 0; i < 100; ++i) {const double q = 0.5*(lo + hi); (first*(std::pow(q, nw - 1) - 1.0)/(q - 1.0) < 1.0 ? lo : hi) = q;}
    wx_[0] = x_[0];
    wy_[0] = y_[0];
    tx[0] = -bx_;
    ty[0] = -by_;
    double d = first;
    for(int k = 1; k < nw; ++k, d *= lo)
    {
        double u = tx[k - 1], v = ty[k - 1], u2, v2;
        velocity(wx_[k - 1] + 0.5*d*u, wy_[k - 1] + 0.5*d*v, u2, v2);
        wx_[k] = wx_[k - 1] + d*u2;
        wy_[k] = wy_[k - 1] + d*v2;
        ws_[k] = ws_[k - 1] + d;
        velocity(wx_[k], wy_[k], tx[k], ty[k]);
    }
    // stream function of the sources at the nodes (and the velocity at the trailing edge), per mass defect; on the surface with its sign: gamma delta1
    MatX B = MatX::Zero(n + 1, all), C = MatX::Zero(nw, n), E = MatX::Zero(nw, all);
    for(int part = 0; part < 2; ++part)
    {
        const std::vector<double> &sx = part ? wx_ : x_, &sy = part ? wy_ : y_, &ss = part ? ws_ : s_;
        const int m = (int)ss.size(), first_col = part ? n : 0;
        const double sign = (part ? 1.0 : -1.0)/(2.0*M_PI);     // the way goes against the flow where gamma > 0
        for(int j = 0; j < m - 1; ++j)
        {
            const double mx = 0.5*(sx[j] + sx[j + 1]), my = 0.5*(sy[j] + sy[j + 1]);
            auto halves = [&](double px, double py, int h) {return h ? piece(mx, my, sx[j + 1], sy[j + 1], px, py) : piece(sx[j], sy[j], mx, my, px, py);};
            auto put = [&](MatX &M, int row, const double q[2][2]) {sources(ss, j, [&](int h, int e, int node, double w) {M(row, first_col + node) += sign*w*q[h][e];});};
            for(int i = 0; i < n; ++i)
            {
                double q[2][2], a, b;
                for(int h = 0; h < 2; ++h)
                    if(i < n - 1) halves(x_[i], y_[i], h).source(part == 1, q[h][0], q[h][1]);
                    else halves(px_, py_, h).velocity(bx_, by_, a, b, q[h][0], q[h][1]);
                put(B, i, q);
            }
            for(int k = 1; k < nw; ++k)
            {
                double q[2][2], a, b;
                for(int h = 0; h < 2; ++h) halves(wx_[k], wy_[k], h).velocity(tx[k], ty[k], a, b, q[h][0], q[h][1]);
                put(E, k, q);
                if(part == 0)
                {
                    piece(x_[j], y_[j], x_[j + 1], y_[j + 1], wx_[k], wy_[k]).velocity(tx[k], ty[k], a, b, q[0][0], q[0][1]);
                    C(k, j) += a/(2.0*M_PI);
                    C(k, j + 1) += b/(2.0*M_PI);
                }
            }
        }
    }
    D_.resize(all, all);
    D_.topRows(n) = -(inverse_*B).topRows(n);
    D_.bottomRows(nw) = C*D_.topRows(n) + E;
    D_.row(n) = -D_.row(n - 1);
    Ui_.resize(all);
    Ui_.head(n) = g;
    Ui_.tail(nw) = C*g;
    for(int k = 1; k < nw; ++k) Ui_[n + k] += c*tx[k] + s*ty[k];
    Ui_[n] = -g[n - 1];
}

bool prop_section_flow::stagnation()
{
    const int old = stag_;
    int best = -1;
    for(int i = 1; i < n_ - 2; ++i) if(U_[i] > 0.0 && U_[i + 1] <= 0.0 && (best < 0 || std::abs(i - old) < std::abs(best - old))) best = i;
    if(best < 0) return false;
    stag_ = best;
    const double a = U_[best], b = U_[best + 1];
    sst_ = s_[best] + (s_[best + 1] - s_[best])*a/(a - b);
    sst_ = std::min(std::max(sst_, s_[best] + 1e-7), s_[best + 1] - 1e-7);
    // within a tenth of the panel; away again beyond two tenths, or the equations would change from step to step
    for(int k = 0; k < 2; ++k) on_[k] = std::fabs(sst_ - s_[best + k]) < (on_[k] && best == old ? 0.2 : 0.1)*(s_[best + 1] - s_[best]);
    // no flow back anywhere outside of the layers
    for(int i = 0; i < n_; ++i) if(i <= best ? U_[i] < 1e-6 : U_[i] > -1e-6) U_[i] = i <= best ? 1e-6 : -1e-6;
    for(int i = n_; i < n_ + nw_; ++i) U_[i] = std::max(U_[i], 1e-3);
    return true;
}

double prop_section_flow::way(int i) const {return i <= stag_ ? sst_ - s_[i] : i < n_ ? s_[i] - sst_ : s_[n_ - 1] - sst_ + ws_[i - n_];}

double prop_section_flow::trip_way(int side) const
{
    // place of the wire over the way; at the latest at the trailing edge
    const int to = side ? n_ - 1 : 0, d = side ? 1 : -1;
    const double end = way(to)*(1.0 - 1e-9);
    if(trip_[side] >= 1.0) return end;
    int nose = 0;
    for(int i = 0; i < n_; ++i) if(x_[i] < x_[nose]) nose = i;
    for(int i = nose; i != to; i += d)
        if(x_[i + d] >= trip_[side])
        {
            const double w = std::max(0.0, (trip_[side] - x_[i])/(x_[i + d] - x_[i])), s = s_[i] + w*(s_[i + d] - s_[i]);
            return std::min(end, std::max(1e-9, side ? s - sst_ : sst_ - s));
        }
    return end;
}

// station after station, every one solved by itself. start: the speed outside is given, and where the layer would separate, its shape in place of it. Else the layer stays as near as it can to the
// present one: along the line of shape and speed on which its equations hold, by the one of both that changes less there. Between two steps of the whole system: then only the speeds are open
bool prop_section_flow::march(bool start)
{
    const int n = n_, all = n + nw_;
    num r[3];
    for(int side = 0; side < 3; ++side)
    {
        const int from = side == 2 ? n : side ? stag_ + 1 : stag_, to = side == 2 ? all - 1 : side ? n - 1 : 0, d = side ? 1 : -1;
        bool rough_now = side == 2;
        if(side < 2) first_[side] = to;
        place a{};
        for(int i = from; i != to + d; i += d)
        {
            const double Uo = std::fabs(U_[i]), x = way(i), wire = side < 2 ? trip_way(side) : 1e30;
            place b = a;
            b.x = x;
            b.U = Uo;
            step_kind k = side == 2 ? behind : rough_now ? rough : smooth;
            if(side == 2 && i == from)
            {
                b.t = t_[0] + t_[n - 1];
                b.d = d_[0] + d_[n - 1];
                b.c = (c_[0]*t_[0] + c_[n - 1]*t_[n - 1])/b.t;
                t_[i] = b.t; d_[i] = b.d; c_[i] = b.c;
                a = b;
                continue;
            }
            if(side < 2 && near_stagnation(i))
            {
                k = begin;
                b.c = 0.0;
                b.t = std::sqrt(0.45*x/(6.0*Uo*Re_));
                b.d = 2.2*b.t;
            }
            const bool given = start || k == begin;
            if(!given) {b.t = t_[i]; b.d = d_[i]; if(rough_now || side == 2) b.c = c_[i];}
            const place first = b;
            // with a bubble a station has a laminar solution and one with the transition before it: the present layer decides which
            bool asked = false;
            if(k == smooth && !given)
            {
                b.c = a.c;
                for(int q = 0; q < 8; ++q) {interval(a, b, smooth, Re_, waves_, wire, r); b.c = std::min(2.0*waves_, b.c - r[0].v/r[0].d[5]);}
                asked = b.c >= waves_;
                b = first;
                if(asked)
                {
                    k = change;
                    b.c = c_[i] > 1e-4 && c_[i] <= 0.25 ? c_[i] : 0.03;
                }
            }
            double at = 0.0, last = 1.0e9;
            for(int again = 0; again < 3; ++again)
            {
                bool direct = true, done = false;
                double want = 0.0, sens = 0.0;
                const double Ho = first.d/first.t;
                last = 1.0e9;
                for(int it = 0; it < 40 && !done; ++it)
                {
                    const double xt = at = interval(a, b, k, Re_, waves_, wire, r);
                    Eigen::Matrix4d J;
                    Eigen::Vector4d f;
                    for(int q = 0; q < 3; ++q) {f[q] = -r[q].v; for(int p = 0; p < 4; ++p) J(q, p) = r[q].d[5 + p];}
                    J.row(3) << 0.0, 0.0, 0.0, 1.0;
                    f[3] = Uo - b.U;
                    if(!given)
                    {
                        J.row(3) << 0.0, -b.d/(b.t*b.t), 1.0/b.t, 0.0;
                        if(it < 15)
                        {
                            const double now = 1000.0*J.partialPivLu().solve(Eigen::Vector4d(0.0, 0.0, 0.0, 1.0))[3]*Ho/Uo;
                            sens = it < 5 ? now : 0.5*(sens + now);
                        }
                        J.row(3) *= Ho;
                        J(3, 3) = sens/Uo;
                        f[3] = Ho*(Ho - b.d/b.t) - sens*(b.U/Uo - 1.0);
                    }
                    else if(!direct)
                    {
                        J.row(3) << 0.0, -b.d/(b.t*b.t), 1.0/b.t, 0.0;
                        f[3] = want - b.d/b.t;
                    }
                    const Eigen::Vector4d z = J.partialPivLu().solve(f);
                    if(!z.allFinite()) return false;
                    const bool still = k == smooth || k == begin;
                    const double big = std::max({std::fabs(z[1]/b.t), std::fabs(z[2]/b.d), std::fabs(z[3]/b.U), still ? std::fabs(z[0])/10.0 : std::fabs(z[0]/std::max(b.c, 1e-3))});
                    const double w = big > 0.3 ? 0.3/big : 1.0, limit = still ? 3.8 : 2.5;
                    if(start && direct && k != begin && (b.d + w*z[2])/(b.t + w*z[1]) > limit)
                    {
                        direct = false;
                        const double h = a.d/a.t, dx = b.x - a.x;
                        if(k == smooth) want = h + 0.03*dx/a.t;
                        else if(k == change) want = h + (0.03*(xt - a.x) - 0.15*(b.x - xt))/a.t;
                        else if(k == rough) want = h - 0.15*dx/a.t;
                        else
                        {
                            want = h;
                            const double q = 0.03*dx/a.t;
                            for(int p = 0; p < 5; ++p) want -= (want + q*std::pow(want - 1.0, 3.0) - h)/(1.0 + 3.0*q*(want - 1.0)*(want - 1.0));
                        }
                        want = std::max(want, k == behind ? 1.01 : limit);
                        continue;
                    }
                    b.c += w*z[0];
                    b.t += w*z[1];
                    b.d += w*z[2];
                    b.U += w*z[3];
                    if(!still) b.c = std::min(0.25, std::max(1e-5, b.c));
                    b.d = std::max(b.d, (k == behind ? 1.00005 : 1.02)*b.t);
                    done = big < 1e-9;
                    last = big;
                }
                if(asked && again == 0 && at > b.x - 1e-5*(b.x - a.x) && i != to && wire > b.x)
                {
                    k = smooth;                                 // not reached after all
                    b = first;
                    b.c = a.c;
                    continue;
                }
                if(k == smooth && (b.c >= waves_ || wire <= b.x || i == to))
                {
                    k = change;
                    b = first;
                    b.c = !start && c_[i] > 1e-4 && c_[i] <= 0.25 ? c_[i] : 0.03;
                    continue;
                }
                break;
            }
            // no end, or in the attached flow where the layer is a separated one: the present layer stays
            if(!given && k != change && (!(last < 1e-3) || b.d < (k == behind ? 1.0001 : 1.05)*b.t)) b = place{k == smooth ? b.c : c_[i], t_[i], d_[i], Uo, x};
            if(!(b.t > 0.0) || !(b.U > 0.0)) return false;
            if(k == change) {rough_now = true; first_[side] = i;}
            c_[i] = b.c; t_[i] = b.t; d_[i] = b.d;
            U_[i] = i <= stag_ || i >= n ? b.U : -b.U;
            a = b;
        }
    }
    return true;
}

// the first station of a side; also the second, if the first is on the stagnation point: the same equations then, whichever side has that node
bool prop_section_flow::near_stagnation(int i) const
{
    if(i == stag_ || i == stag_ + 1) return true;
    if(i == stag_ - 1) return on_[0];
    if(i == stag_ + 2) return on_[1];
    return false;
}

double prop_section_flow::lift(const VecX &g) const
{
    double cl = 0.0;
    for(int i = 0; i < n_ - 1; ++i)
        cl += (1.0 - 0.5*(g[i]*g[i] + g[i + 1]*g[i + 1]))*((x_[i + 1] - x_[i])*std::cos(angle_) + (y_[i + 1] - y_[i])*std::sin(angle_));
    return cl;
}

double prop_section_flow::potential(double angle)
{
    angle_ = angle;
    return lift(gamma_*Eigen::Vector2d(std::cos(angle), std::sin(angle)));
}

double prop_section_flow::potential_moment(double angle)
{
    const VecX g = gamma_*Eigen::Vector2d(std::cos(angle), std::sin(angle));
    double m = 0.0;
    for(int i = 0; i < n_ - 1; ++i) m += 0.5*(s_[i + 1] - s_[i])*(g[i]*(1.0 - x_[i]) + g[i + 1]*(1.0 - x_[i + 1]));
    return m;
}

double prop_section_flow::potential_angle(double cl)
{
    double a = 0.0, b = 0.1, fa = potential(a) - cl, fb = potential(b) - cl;
    for(int i = 0; i < 30 && std::fabs(fb) > 1e-12 && fb != fa; ++i) {const double q = b - fb*(b - a)/(fb - fa); a = b; fa = fb; b = q; fb = potential(b) - cl;}
    return b;
}

section_flow prop_section_flow::solve(double angle, double Re, double waves, double trip_back, double trip_face)
{
    angle_ = angle;
    Re_ = Re;
    waves_ = waves;
    trip_[0] = trip_back;
    trip_[1] = trip_face;
    auto at = [&](double q, bool warm) {angle_ = q; wake(q); return newton(warm);};
    section_flow o;
    const bool warm = ready_;
    if(warm) o = at(angle, true);
    if(!o.found) o = at(angle, false);
    // from an angle beside it, half the way at a time
    for(double beside : {0.01, -0.01, 0.03, -0.03})
    {
        if(o.found) break;
        if(!at(angle + beside, false).found) continue;
        o = at(angle + 0.5*beside, true);
        if(o.found) o = at(angle, true);
    }
    angle_ = angle;
    return o;
}

section_flow prop_section_flow::newton(bool warm)
{
    section_flow o;
    const int n = n_, all = n + nw_;
    ready_ = false;
    o.angle = angle_;
    o.cl_potential = lift(Ui_);
    if(!warm)
    {
        U_ = Ui_;
        t_ = d_ = c_ = VecX::Zero(all);
        stag_ = n/2;
        on_[0] = on_[1] = false;
        first_[0] = first_[1] = -1;
        if(!stagnation() || !march(true)) return o;
    }
    VecX sign(all);
    MatX J(3*all, 3*all);
    VecX f(3*all);
    double change_last = 0.0;
    bool inside = false;                                        // the transition of both sides in its interval
    for(int it = 0; it < most; ++it)
    {
        // near the end without the march: the two would hand small differences to and fro
        if(!stagnation() || (!(it >= 12 && change_last < 0.05 && inside) && !march(false))) return o;
        inside = true;
        for(int i = 0; i < all; ++i) sign[i] = i > stag_ && i < n ? -1.0 : 1.0;
        const VecX e = Ui_ + D_*U_.cwiseProduct(d_) - U_;
        // shift of the stagnation point with the speeds at its two sides
        const double a = U_[stag_], b = U_[stag_ + 1], D = s_[stag_ + 1] - s_[stag_], sa = -D*b/((a - b)*(a - b)), sb = D*a/((a - b)*(a - b));
        const Eigen::RowVectorXd shift = sa*D_.row(stag_) + sb*D_.row(stag_ + 1);
        const double shift0 = sa*e[stag_] + sb*e[stag_ + 1];
        J.setZero();
        // equations of station i: part of its unknowns c, theta and m = U delta1 (with the sign of gamma)
        auto add = [&](int row, int i, const double g[5], double &rhs)
        {
            J(row, 3*i) += g[0];
            J(row, 3*i + 1) += g[1];
            const double v = sign[i]*std::fabs(U_[i]);
            J(row, 3*i + 2) += g[2]/v;
            const double u = sign[i]*g[3] - g[2]*d_[i]/v, x = i <= stag_ ? g[4] : -g[4];
            for(int j = 0; j < all; ++j) J(row, 3*j + 2) += u*D_(i, j) + x*shift[j];
            rhs -= u*e[i] + x*shift0;
        };
        for(int i = 0; i < all; ++i)
        {
            auto at = [&](int k) {return place{c_[k], t_[k], d_[k], std::fabs(U_[k]), way(k)};};
            if(i == n)
            {
                // both layers meet
                const double t = t_[0] + t_[n - 1], c = (c_[0]*t_[0] + c_[n - 1]*t_[n - 1])/t;
                const double own[3][5] = {{1, 0, 0, 0, 0}, {0, 1, 0, 0, 0}, {0, 0, 1, 0, 0}};
                f[3*i] = c - c_[i];
                f[3*i + 1] = t - t_[i];
                f[3*i + 2] = d_[0] + d_[n - 1] - d_[i];
                for(int q = 0; q < 3; ++q) add(3*i + q, i, own[q], f[3*i + q]);
                for(int k : {0, n - 1})
                {
                    const double g[3][5] = {{-t_[k]/t, -(c_[k] - c)/t, 0, 0, 0}, {0, -1, 0, 0, 0}, {0, 0, -1, 0, 0}};
                    for(int q = 0; q < 3; ++q) add(3*i + q, k, g[q], f[3*i + q]);
                }
                continue;
            }
            const int side = i > n ? 2 : i > stag_ ? 1 : 0, before = side ? i - 1 : i + 1;
            const bool first = i < n && near_stagnation(i);
            step_kind k = side == 2 ? behind : first ? begin : i == first_[side] ? change : (side ? i > first_[1] : i < first_[0]) ? rough : smooth;
            num r[3];
            const double xt = interval(first ? at(i) : at(before), at(i), k, Re_, waves_, side < 2 ? trip_way(side) : 1e30, r);
            if(k == change)
            {
                const double w = (xt - way(before))/(way(i) - way(before));
                tran_[side] = x_[before] + w*(x_[i] - x_[before]);
                if((w < 1e-5 || w > 1.0 - 1e-5) && i != 0 && i != n - 1) inside = false;
            }
            for(int q = 0; q < 3; ++q)
            {
                f[3*i + q] = -r[q].v;
                if(!first) add(3*i + q, before, &r[q].d[0], f[3*i + q]);
                add(3*i + q, i, &r[q].d[5], f[3*i + q]);
            }
        }
        const VecX z = J.partialPivLu().solve(f);
        if(!z.allFinite()) return o;
        VecX dm(all), dt(all), dc(all), dd(all);
        for(int i = 0; i < all; ++i) {dc[i] = z[3*i]; dt[i] = z[3*i + 1]; dm[i] = z[3*i + 2];}
        const VecX dU = e + D_*dm;
        // a node on the stagnation point has neither speed nor way: what changes there is rounding, and it neither holds the others back nor counts
        auto still_water = [&](int i) {return (i == stag_ && on_[0]) || (i == stag_ + 1 && on_[1]);};
        double step = 1.0, sum = 0.0;
        for(int i = 0; i < all; ++i)
        {
            dd[i] = (dm[i] - d_[i]*dU[i])/U_[i];
            const bool still = i < n && (i <= stag_ ? i > first_[0] : i < first_[1]);
            const double q[4] = {still ? dc[i]/10.0 : dc[i]/std::max(c_[i], 0.01), dt[i]/t_[i], dd[i]/d_[i], dU[i]/0.25};
            for(int k = 0; k < 4 && !still_water(i); ++k)
            {
                sum += q[k]*q[k];
                if(step*q[k] > 1.5) step = 1.5/q[k];
                if(step*q[k] < -0.5) step = -0.5/q[k];
            }
        }
        const double change_now = std::sqrt(sum/(4.0*all));
        for(int i = 0; i < all; ++i)
        {
            const bool still = i < n && (i <= stag_ ? i > first_[0] : i < first_[1]);
            auto part = [&](double v, double was) {return was + std::min(1.5*was, std::max(-0.5*was, step*v));};
            c_[i] += step*dc[i];
            t_[i] = part(dt[i], t_[i]);
            d_[i] = part(dd[i], d_[i]);
            U_[i] += step*dU[i];
            if(!still) c_[i] = std::min(0.25, std::max(1e-5, c_[i]));
            d_[i] = std::max(d_[i], (i < n ? 1.02 : 1.00005)*t_[i]);
        }
        o.steps = it + 1;
        if(print) std::printf("  step %2d change %.2e part %.2f cl %.5f cd %.6f transition back %.4f face %.4f stagnation %d\n", it, change_now, step, lift(U_), 2.0*t_[all - 1]*std::pow(U_[all - 1], 0.5*(5.0 + d_[all - 1]/t_[all - 1])), tran_[0], tran_[1], stag_);
        if(change_now < 1e-7 || (change_now < 1e-5 && change_last < 1e-4 && it > 20)) {o.found = true; break;}
        change_last = change_now;
    }
    if(!stagnation()) {o.found = false; return o;}
    ready_ = o.found;
    o.cl = lift(U_);
    o.cd = 2.0*t_[all - 1]*std::pow(U_[all - 1], 0.5*(5.0 + d_[all - 1]/t_[all - 1]));
    o.turbulent[0] = tran_[1];
    o.turbulent[1] = tran_[0];
    // friction along the inflow
    for(int i = 0; i < n - 1; ++i)
    {
        double w = 0.0;
        for(int k : {i, i + 1})
        {
            end p = make(place{c_[k], t_[k], d_[k], std::fabs(U_[k]), way(k)}, 0);
            const bool still = k <= stag_ ? k > first_[0] : k < first_[1];
            relations(p, still ? laminar : turbulent, Re_);
            w += 0.5*p.Cf.v*U_[k]*U_[k]*(k <= stag_ ? -1.0 : 1.0);
            if(k == 0 || k == n - 1) o.separated[k == 0] = p.Cf.v < 0.0;
        }
        o.cd_friction += w*((x_[i + 1] - x_[i])*std::cos(angle_) + (y_[i + 1] - y_[i])*std::sin(angle_));
    }
    return o;
}

std::vector<double> prop_section_flow::speed() const
{
    std::vector<double> u(n_);
    for(int i = 0; i < n_; ++i) u[i] = std::fabs(U_[i]);
    return u;
}

std::vector<double> prop_section_flow::displacement() const {return std::vector<double>(d_.data(), d_.data() + n_);}
}
