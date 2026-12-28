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

#include"coral/control/coral_thrusters.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

static double wrap(double a)
{
    a = std::fmod(a + M_PI, 2.0*M_PI);
    return a < 0.0 ? a + M_PI : a - M_PI;
}

// ---------------------------------------------------------------- allocation

thrust_allocation::thrust_allocation(const std::vector<thruster> &th, const std::vector<Vec2> &arm, double Lr, double smooth)
    : Lr_(Lr), sm_(smooth)
{
    F0_ = 0.0;
    for(const thruster &q : th) F0_ += q.Tmax;
    if(!(F0_ > 0.0) || !(Lr_ > 0.0)) throw std::runtime_error("coral::thrust_allocation: no thrust, or no length for the moments");
    for(size_t i=0; i<th.size(); ++i)
    {
        const thruster &q = th[i];
        const double T1 = q.Tmax/F0_, T0 = (q.Tmin >= 0.0 ? q.Tmin : (q.kind==thruster::tunnel ? 1.0 : 0.6)*q.Tmax)/F0_;
        std::vector<piece> c;
        if(q.kind==thruster::azimuth)
        {
            // the allowed arcs between the forbidden ones, in halves of at most 180 deg
            if(q.forbidden.empty()) c.push_back({0, 0.0, 0.0, 0.0, T1});
            else
            {
                std::vector<std::pair<double, double>> f;
                for(auto s : q.forbidden)
                {
                    double a = wrap(s.first), l = std::fmod(s.second - s.first, 2.0*M_PI);
                    if(l < 0.0) l += 2.0*M_PI;
                    f.push_back({a, a + l});
                }
                std::sort(f.begin(), f.end());
                const double a0 = f[0].first;
                double e = f[0].second;
                for(size_t k=1; k<=f.size(); ++k)
                {
                    const double b = k < f.size() ? f[k].first : a0 + 2.0*M_PI;
                    if(b > e + 1.0e-9)
                    {
                        const int n = b - e > M_PI + 1.0e-9 ? 2 : 1;
                        for(int j=0; j<n; ++j) c.push_back({1, e + (b - e)*(j + 0.5)/n, 0.5*(b - e)/n, 0.0, T1});
                    }
                    if(k < f.size()) e = std::max(e, f[k].second);
                }
                if(c.empty()) throw std::runtime_error("coral::thrust_allocation: thruster " + q.name + ": every direction is forbidden");
            }
        }
        else if(q.kind==thruster::propeller && q.rudder > 0.0)
        {
            c.push_back({1, q.axis, std::min(q.rudder, 0.5*M_PI), 0.0, T1});
            if(T0 > 0.0) c.push_back({2, q.axis, 0.0, T0, 0.0});
        }
        else c.push_back({2, q.axis, 0.0, T0, T1});
        C_.push_back(c);
        Eigen::Matrix<double,3,2> B;
        B << 1.0, 0.0, 0.0, 1.0, -arm[i](1)/Lr_, arm[i](0)/Lr_;
        B_.push_back(B);
        w_.push_back(q.Tmax > 0.0 ? 1.0/(T1*T1) : 1.0);
    }
}

// the point of the piece nearest to u and the derivative P of it with u
Vec2 thrust_allocation::project(const piece &c, const Vec2 &u, Eigen::Matrix2d &P)
{
    const double n = u.norm();
    auto disc = [&]() -> Vec2
    {
        if(n <= c.R1) {P.setIdentity(); return u;}
        const Vec2 e = u/n;
        P = (c.R1/n)*(Eigen::Matrix2d::Identity() - e*e.transpose());
        return c.R1*e;
    };
    auto line = [&](double a, double l0, double l1) -> Vec2
    {
        const Vec2 e(std::cos(a), std::sin(a));
        const double s = u.dot(e);
        if(s > l0 && s < l1) P = e*e.transpose();
        else P.setZero();
        return std::clamp(s, l0, l1)*e;
    };
    if(c.type==0) return disc();
    if(c.type==2) return line(c.c, -c.R0, c.R1);
    const double d = n > 0.0 ? wrap(std::atan2(u(1), u(0)) - c.c) : 0.0;
    if(std::fabs(d) <= c.h) return disc();
    return line(d > 0.0 ? c.c + c.h : c.c - c.h, 0.0, c.R1);
}

double thrust_allocation::solve_pieces(const Vec3 &tau, const std::vector<Vec2> &T0, const std::vector<int> &use, const std::vector<bool> &on,
                                       std::vector<Vec2> &T, Vec3 &s, bool smooth) const
{
    const size_t n = C_.size();
    const Vec3 qi(1.0e-6, 1.0e-6, 0.2e-6);       // Q^-1
    Vec3 l = Vec3::Zero();
    T.assign(n, Vec2::Zero());
    std::vector<Vec2> Tn(n);
    // the residual, its derivative (- J) and the dual function
    auto eval = [&](const Vec3 &x, std::vector<Vec2> &Q, Vec3 &r, Mat3 &J)
    {
        r = tau - qi.cwiseProduct(x);
        J = qi.asDiagonal();
        double g = x.dot(tau) - 0.5*x.dot(qi.cwiseProduct(x));
        for(size_t i=0; i<n; ++i)
        {
            Q[i].setZero();
            if(!on[i]) continue;
            const double v = smooth ? sm_*w_[i] : 0.0, a = w_[i] + v;
            const Vec2 b = B_[i].transpose()*x + v*T0[i];
            Eigen::Matrix2d P;
            Q[i] = project(C_[i][use[i]], b/a, P);
            r -= B_[i]*Q[i];
            J += B_[i]*P*B_[i].transpose()/a;
            g -= b.dot(Q[i]) - 0.5*a*Q[i].squaredNorm() - 0.5*v*T0[i].squaredNorm();
        }
        return g;
    };
    Vec3 r, rn;
    Mat3 J, Jn;
    double g = eval(l, T, r, J);
    for(int it=0; it<200 && r.norm() > 1.0e-12; ++it)
    {
        const Vec3 d = J.ldlt().solve(r);
        const double sl = r.dot(d);
        double f = 1.0, gn = g;
        bool ok = false;
        for(int k=0; k<60; ++k, f *= 0.5)
        {
            gn = eval(l + f*d, Tn, rn, Jn);
            if(gn >= g + 1.0e-4*f*sl - 1.0e-14*(1.0 + std::fabs(g)) && (gn > g || rn.norm() < r.norm())) {ok = true; break;}
        }
        if(!ok) break;
        l += f*d;
        T.swap(Tn);
        r = rn; J = Jn; g = gn;
    }
    s = tau;
    for(size_t i=0; i<n; ++i) s -= B_[i]*T[i];
    double c = 0.5*(s(0)*s(0)/qi(0) + s(1)*s(1)/qi(1) + s(2)*s(2)/qi(2));
    for(size_t i=0; i<n; ++i)
        if(on[i]) c += 0.5*w_[i]*(T[i].squaredNorm() + (smooth ? sm_*(T[i] - T0[i]).squaredNorm() : 0.0));
    return c;
}

Vec3 thrust_allocation::solve_(const Vec3 &tau_, std::vector<Vec2> &T, const std::vector<bool> &on, bool smooth) const
{
    const size_t n = C_.size();
    const Vec3 tau(tau_(0)/F0_, tau_(1)/F0_, tau_(2)/(F0_*Lr_));
    std::vector<Vec2> T0 = T, Tb, Tk;
    T0.resize(n, Vec2::Zero());
    for(Vec2 &t : T0) t /= F0_;
    std::vector<int> use(n, 0), best;
    double cb = 1.0e300;
    Vec3 s, sb = tau;
    auto attempt = [&]()
    {
        const double c = solve_pieces(tau, T0, use, on, Tk, s, smooth);
        if(c < cb*(1.0 - 1.0e-12)) {cb = c; best = use; Tb = Tk; sb = s; return true;}
        return false;
    };
    double nc = 1.0;
    for(size_t i=0; i<n; ++i) nc *= on[i] ? (double)C_[i].size() : 1.0;
    if(nc <= 4096.0)
    {
        for(;;)
        {
            attempt();
            size_t i = 0;
            for(; i<n; ++i)
            {
                if(on[i] && ++use[i] < (int)C_[i].size()) break;
                use[i] = 0;
            }
            if(i==n) break;
        }
    }
    else
    {
        // from the pieces of the last forces, one thruster after the other
        for(size_t i=0; i<n; ++i)
        {
            double db = 1.0e300;
            for(int k=0; k<(int)C_[i].size(); ++k)
            {
                Eigen::Matrix2d P;
                const double d = (project(C_[i][k], T0[i], P) - T0[i]).norm();
                if(d < db) {db = d; use[i] = k;}
            }
        }
        attempt();
        for(bool more = true; more; )
        {
            more = false;
            for(size_t i=0; i<n; ++i)
                for(int k=0; k<(int)C_[i].size() && on[i]; ++k)
                {
                    use = best;
                    use[i] = k;
                    more = attempt() || more;
                }
        }
    }
    T = Tb;
    for(Vec2 &t : T) t *= F0_;
    return Vec3(sb(0)*F0_, sb(1)*F0_, sb(2)*F0_*Lr_);
}

Vec3 thrust_allocation::solve(const Vec3 &tau, std::vector<Vec2> &T, const std::vector<bool> &on) const
{
    return solve_(tau, T, on, sm_ > 0.0);
}

double thrust_allocation::reach(const Vec3 &d, const std::vector<bool> &on, double fmax) const
{
    auto held = [&](double f)
    {
        std::vector<Vec2> T;
        const Vec3 s = solve_(f*d, T, on, false);
        return std::hypot(s(0), s(1)) < 1.0e-3*F0_ && std::fabs(s(2)) < 1.0e-3*F0_*Lr_;
    };
    if(held(fmax)) return fmax;
    double a = 0.0, b = fmax;
    for(int k=0; k<50 && b - a > 1.0e-6*fmax; ++k) (held(0.5*(a + b)) ? a : b) = 0.5*(a + b);
    return a;
}

// ---------------------------------------------------------------- the thruster behind its command

void thruster_state::set(const thruster &q, const Vec2 &cmd)
{
    const double n = cmd.norm();
    if(q.kind==thruster::azimuth || (q.kind==thruster::propeller && q.rudder > 0.0 && cmd.dot(Vec2(std::cos(q.axis), std::sin(q.axis))) > 0.0))
    {
        T = n;
        if(n > 0.0) a = std::atan2(cmd(1), cmd(0));
    }
    else
    {
        T = cmd.dot(Vec2(std::cos(q.axis), std::sin(q.axis)));
        a = q.axis;
    }
}

void thruster_state::advance(const thruster &q, const Vec2 &cmd, double dt)
{
    thruster_state c = *this;
    c.set(q, cmd);
    double Tc = c.T;
    if(q.kind != thruster::tunnel)
    {
        // the direction (azimuth or rudder) at its rate; without thrust it stays
        const double e = wrap(c.a - a), da = std::clamp(e, -q.turn*dt, q.turn*dt);
        a = wrap(a + da);
        if(q.kind==thruster::azimuth) Tc *= std::max(0.0, std::cos(e - da));
    }
    const double g = q.lag > 0.0 ? 1.0 - std::exp(-dt/q.lag) : 1.0, r = q.t_full > 0.0 ? q.Tmax*dt/q.t_full : 1.0e300;
    T += std::clamp(g*(Tc - T), -r, r);
}

double thruster_state::ventilation(double hR)
{
    if(hR >= 1.3) return 1.0;
    return std::max(0.0, 1.0 - 0.675*std::pow(1.0 - 0.769*hR, 1.258));
}

}
