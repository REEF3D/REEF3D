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
#include"coral/aero/coral_hull_wind.h"
#include"coral/core/coral_model.h"
#include<algorithm>
#include<cmath>

namespace coral
{

bool hull_wind_type(const std::string &type, hull_wind_settings &s)
{
    struct row {const char *name; double CDt, bow, stern, delta, kappa;};
    static const row rows[] = {
        {"car_carrier",         0.95, 0.55, 0.60, 0.80, 1.2},
        {"cargo_loaded",        0.85, 0.65, 0.55, 0.40, 1.7},
        {"container_loaded",    0.90, 0.55, 0.55, 0.40, 1.4},
        {"ferry",               0.90, 0.45, 0.50, 0.80, 1.1},
        {"gas_tanker",          0.70, 0.60, 0.65, 0.50, 1.1},
        {"supply_vessel",       0.90, 0.55, 0.80, 0.55, 1.2},
        {"tanker_loaded",       0.70, 0.90, 0.55, 0.40, 3.1},
        {"tanker_ballast",      0.70, 0.75, 0.55, 0.40, 2.2}};
    for(const row &r : rows)
        if(type==r.name)
        {
            s.CDt = r.CDt; s.CDl_bow = r.bow; s.CDl_stern = r.stern; s.delta = r.delta; s.kappa = r.kappa;
            return true;
        }
    return false;
}

hull_wind::hull_wind(const model &m, int body, std::shared_ptr<const wind_inflow> w, const hull_wind_settings &s, const std::string &name)
    : name_(name), b_(body), wind_(std::move(w)), set_(s)
{
    s_ = m.body(body).to_body(s.point);
    if(set_.sH <= 0.0)
        set_.sH = 0.5*set_.AL/set_.L;

    double A = 0.0;
    for(const hull_wind_settings::strip &q : set_.strips)
    {
        p_.push_back({0.5*(q.x0 + q.x1), q.h, (q.x1 - q.x0)*q.h, q.H, q.d});
        A += p_.back().A;
    }
    for(piece &q : p_)
    {
        q.A *= set_.AL/A;
        A1_ += q.A*q.x;
        A2_ += q.A*q.x*q.x;
    }
    // over the height: (1 + m) zeta^m, centre (1 + m)/(2 + m) = kappa/2
    const double c = std::max(0.5, std::min(0.95, 0.5*set_.kappa)), m1 = c/(1.0 - c);     // 1 + m
    for(int k=0; k<layers; ++k)
    {
        const double a = double(k)/layers, b = double(k + 1)/layers;
        g_[k] = std::pow(b, m1) - std::pow(a, m1);
        zl_[k] = m1/(m1 + 1.0)*(std::pow(b, m1 + 1.0) - std::pow(a, m1 + 1.0))/g_[k];
    }
    zc_ = m1/(m1 + 1.0);
}

double hull_wind::shelter(double z, double H, double x, double gaps, double z0)
{
    const double n = 0.14, K = 0.32/std::log(H/z0), l = std::pow(K*x/H, 1.0/(n + 2.0));
    // the largest deficit eta^(1-n) exp(-0.67 eta^1.5): below it its value
    const double eta = std::max(z/(H*l), std::pow((1.0 - n)/1.005, 2.0/3.0));
    const double s = 1.0 - 9.75*(1.0 - gaps)*H/x*eta*std::exp(-0.67*std::pow(eta, 1.5))*std::pow(eta*l, -n);
    return std::max(0.0, std::min(1.0, s));
}

void hull_wind::coefficients(double e, double &cx, double &cy, double &cn) const
{
    const hull_wind_settings &s = set_;
    if(!s.eps.empty())
    {
        const int n = (int)s.eps.size();
        int k = (int)(std::upper_bound(s.eps.begin(), s.eps.end(), e) - s.eps.begin()) - 1;
        k = std::max(0, std::min(n - 2, k));
        const double w = std::max(0.0, std::min(1.0, (e - s.eps[k])/(s.eps[k+1] - s.eps[k])));
        cx = (1.0 - w)*s.CX[k] + w*s.CX[k+1];
        cy = (1.0 - w)*s.CY[k] + w*s.CY[k+1];
        cn = (1.0 - w)*s.CN[k] + w*s.CN[k+1];
        return;
    }
    const double cl = e <= 0.5*M_PI ? s.CDl_bow : s.CDl_stern, s2 = std::sin(2.0*e);
    const double D = 1.0 - 0.5*s.delta*(1.0 - cl*s.AF/(s.AL*s.CDt))*s2*s2;
    cx = -cl*std::cos(e)/D;
    cy = s.CDt*std::sin(e)/D;
    cn = cy*(s.sL/s.L - 0.18*(e - 0.5*M_PI));
}

hull_wind::result hull_wind::strip_loads(const model &m, double t) const
{
    const hull_wind_settings &S = set_;
    const rigid_body &b = m.body(b_);
    const double psi = std::atan2(b.R(1,0), b.R(0,0)), c = std::cos(psi), s = std::sin(psi);
    const Vec3 up(0.0, 0.0, S.z), P0 = b.point(s_);
    const Vec3 W0 = wind_->velocity(P0 + up, t);
    const double U0 = std::hypot(W0.x(), W0.y());
    // the wind of the strip in the axes of the ship, u0 v0, and the velocity of the ship there, uv vv
    auto wind = [&](double x, double &u0, double &v0, double &uv, double &vv)
    {
        const Vec3 q = s_ + Vec3(x, 0.0, 0.0), P = b.point(q), v = b.point_velocity(q);
        const double tau = S.front > 0.0 && U0 > 0.0 ? ((P.x() - P0.x())*W0.x() + (P.y() - P0.y())*W0.y())/(U0*S.front) : 0.0;
        const Vec3 W = wind_->velocity(P + up, t - tau);
        u0 = c*W.x() + s*W.y(); v0 = -s*W.x() + c*W.y();
        uv = c*v.x() + s*v.y(); vv = -s*v.x() + c*v.y();
    };
    result r{0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double u0, v0, uv, vv, cx, cy, cn;
    wind(0.0, u0, v0, uv, vv);
    r.V = std::hypot(u0 - uv, v0 - vv);
    r.eps = r.V > 0.0 ? std::atan2(-(v0 - vv), -(u0 - uv)) : 0.0;

    // along the ship: the wind at the end where it arrives
    double xe = p_.front().x;
    for(const piece &q : p_)
        if((u0 < 0.0) == (q.x > xe)) xe = q.x;
    wind(xe, u0, v0, uv, vv);
    const double Ve = std::hypot(u0 - uv, v0 - vv);
    if(Ve > 0.0)
    {
        coefficients(std::fabs(std::atan2(-(v0 - vv), -(u0 - uv))), cx, cy, cn);
        r.X = 0.5*S.rho*Ve*Ve*S.AF*cx;
    }

    const double det = S.AL*A2_ - A1_*A1_;
    for(const piece &q : p_)
    {
        wind(q.x, u0, v0, uv, vv);
        const double V0 = std::hypot(u0, v0);
        const bool lee = S.lee != 0 && q.H > 0.0 && V0 > 0.0 && v0*S.lee < 0.0;      // the wind crosses the obstacle first
        const double x = lee ? q.d/std::max(0.1, std::fabs(v0)/V0) : 0.0;
        for(int k=0; k<layers; ++k)
        {
            const double f0 = lee ? shelter(zl_[k]*q.h - S.zq, q.H, x, S.gaps, S.z0) : 1.0;
            const double u = f0*u0 - uv, v = f0*v0 - vv, V2 = u*u + v*v;
            if(V2 <= 0.0) continue;
            coefficients(std::fabs(std::atan2(-v, -u)), cx, cy, cn);
            // f = a + bx with sum f A = CY A_L and sum f A x = CN A_L L
            const double g = S.AL*(cy*A2_ - cn*S.L*A1_)/det + S.AL*(cn*S.L*S.AL - cy*A1_)/det*q.x;
            const double dY = (v > 0.0 ? 0.5 : -0.5)*S.rho*V2*q.A*g_[k]*g;
            r.Y += dY;
            r.N += q.x*dY;
            r.K -= (S.kappa*S.sH + (zl_[k] - zc_)*q.h)*dY;
        }
    }
    return r;
}

hull_wind::result hull_wind::loads(const model &m, double t) const
{
    if(!p_.empty()) return strip_loads(m, t);
    const rigid_body &b = m.body(b_);
    const double psi = std::atan2(b.R(1,0), b.R(0,0)), c = std::cos(psi), s = std::sin(psi);
    const Vec3 P = b.point(s_) + Vec3(0.0, 0.0, set_.z);
    const Vec3 W = wind_->velocity(P, t) - b.point_velocity(s_);
    const double u = c*W.x() + s*W.y(), v = -s*W.x() + c*W.y();
    result r;
    r.V = std::hypot(u, v);
    r.eps = r.V > 0.0 ? std::atan2(-v, -u) : 0.0;           // the wind comes from (-u, -v)
    double cx, cy, cn;
    coefficients(std::fabs(r.eps), cx, cy, cn);
    const double q = 0.5*set_.rho*r.V*r.V;
    r.X = q*set_.AF*cx;
    const double lee = r.eps > 0.0 ? -1.0 : 1.0;             // from port: to starboard (-y)
    r.Y = lee*q*set_.AL*cy;
    r.N = lee*q*set_.AL*set_.L*cn;
    r.K = -set_.kappa*set_.sH*r.Y;
    return r;
}

hull_wind::result hull_wind::steady(double V, double eps) const
{
    double cx, cy, cn;
    coefficients(std::fabs(eps), cx, cy, cn);
    const double q = 0.5*set_.rho*V*V, lee = eps > 0.0 ? -1.0 : 1.0;
    result r{V, eps, q*set_.AF*cx, lee*q*set_.AL*cy, lee*q*set_.AL*set_.L*cn, 0.0};
    r.K = -set_.kappa*set_.sH*r.Y;
    return r;
}

void hull_wind::eval(const model &m, double t, VecX &f) const
{
    const rigid_body &b = m.body(b_);
    const double psi = std::atan2(b.R(1,0), b.R(0,0)), c = std::cos(psi), s = std::sin(psi);
    const result r = loads(m, t);
    const Vec3 P = b.point(s_);
    m.add_force(f, b_, P + Vec3(0.0, 0.0, set_.sH), Vec3(c*r.X, s*r.X, 0.0));
    if(!p_.empty())
    {
        m.add_force(f, b_, P, Vec3(-s*r.Y, c*r.Y, 0.0));
        m.add_moment(f, b_, Vec3(c*r.K, s*r.K, r.N));
        return;
    }
    m.add_force(f, b_, P + Vec3(0.0, 0.0, set_.kappa*set_.sH), Vec3(-s*r.Y, c*r.Y, 0.0));
    m.add_moment(f, b_, Vec3(0.0, 0.0, r.N));
}

void hull_wind::channel_names(std::vector<std::string> &c) const
{
    for(const char *x : {"V", "angle", "X", "Y", "N"})
        c.push_back(name_ + "_" + x);
}

void hull_wind::channel_values(const model &m, double t, std::vector<double> &v) const
{
    const result r = loads(m, t);
    for(double x : {r.V, r.eps*180.0/M_PI, r.X, r.Y, r.N})
        v.push_back(x);
}

}
