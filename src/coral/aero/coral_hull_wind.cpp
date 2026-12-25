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
}

void hull_wind::coefficients(double e, double &cx, double &cy, double &xc) const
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
        const double cn = (1.0 - w)*s.CN[k] + w*s.CN[k+1];
        xc = std::fabs(cy) > 1.0e-6 ? s.L*cn/cy : 0.0;
        return;
    }
    const double cl = e <= 0.5*M_PI ? s.CDl_bow : s.CDl_stern, s2 = std::sin(2.0*e);
    const double D = 1.0 - 0.5*s.delta*(1.0 - cl*s.AF/(s.AL*s.CDt))*s2*s2;
    cx = -cl*std::cos(e)/D;
    cy = s.CDt*std::sin(e)/D;
    xc = s.sL - 0.18*s.L*(e - 0.5*M_PI);
}

hull_wind::result hull_wind::loads(const model &m, double t) const
{
    const rigid_body &b = m.body(b_);
    const double psi = std::atan2(b.R(1,0), b.R(0,0)), c = std::cos(psi), s = std::sin(psi);
    const Vec3 P = b.point(s_) + Vec3(0.0, 0.0, set_.z);
    const Vec3 W = wind_->velocity(P, t) - b.point_velocity(s_);
    const double u = c*W.x() + s*W.y(), v = -s*W.x() + c*W.y();
    result r;
    r.V = std::hypot(u, v);
    r.eps = r.V > 0.0 ? std::atan2(-v, -u) : 0.0;           // the wind comes from (-u, -v)
    double cx, cy, xc;
    coefficients(std::fabs(r.eps), cx, cy, xc);
    const double q = 0.5*set_.rho*r.V*r.V;
    r.X = q*set_.AF*cx;
    r.Y = (r.eps > 0.0 ? -1.0 : 1.0)*q*set_.AL*cy;          // from port: to starboard (-y)
    r.N = xc*r.Y;
    return r;
}

void hull_wind::eval(const model &m, double t, VecX &f) const
{
    const rigid_body &b = m.body(b_);
    const double psi = std::atan2(b.R(1,0), b.R(0,0)), c = std::cos(psi), s = std::sin(psi);
    const result r = loads(m, t);
    const Vec3 P = b.point(s_);
    m.add_force(f, b_, P + Vec3(0.0, 0.0, set_.sH), Vec3(c*r.X, s*r.X, 0.0));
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
