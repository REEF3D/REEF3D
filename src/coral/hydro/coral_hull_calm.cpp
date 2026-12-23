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
#include"coral/hydro/coral_hull_calm.h"
#include"coral/core/coral_model.h"
#include<algorithm>
#include<cmath>

namespace coral
{

hull_calm::hull_calm(const model &m, int body, const hull_calm_settings &s, const std::string &name) : name_(name), b_(body), set_(s)
{
    s_ = m.body(body).to_body(s.point);
}

double hull_calm::resistance(double u) const
{
    const std::vector<double> &U = set_.U, &R = set_.R;
    if(U.empty()) return 0.0;
    const double a = std::fabs(u), sg = u < 0.0 ? -1.0 : 1.0;
    if(a <= U.front()) return sg*(U.front() > 0.0 ? R.front()*a*a/(U.front()*U.front()) : R.front());
    if(a >= U.back()) return sg*R.back()*a*a/(U.back()*U.back());
    const int k = (int)(std::upper_bound(U.begin(), U.end(), a) - U.begin()) - 1;
    return sg*(R[k] + (a - U[k])/(U[k+1] - U[k])*(R[k+1] - R[k]));
}

hull_calm::result hull_calm::loads(const model &m) const
{
    const rigid_body &b = m.body(b_);
    const double psi = std::atan2(b.R(1,0), b.R(0,0)), c = std::cos(psi), s = std::sin(psi);
    const Vec3 V = b.point_velocity(s_) - set_.current;
    result q;
    q.u = c*V.x() + s*V.y();
    q.v = -s*V.x() + c*V.y();
    q.r = b.omega_global().z();
    q.X = -resistance(q.u);
    q.Y = q.N = 0.0;
    if(set_.Cd > 0.0 && set_.x1 > set_.x0)
    {
        const int n = 20;
        const double dx = (set_.x1 - set_.x0)/n, K = 0.5*set_.rho*set_.Cd*set_.draught*dx;
        for(int i=0; i<n; ++i)
        {
            const double x = set_.x0 + (i + 0.5)*dx, vx = q.v + q.r*x, dY = -K*std::fabs(vx)*vx;
            q.Y += dY;
            q.N += x*dY;
        }
    }
    q.N -= set_.dm*q.u*q.v;
    return q;
}

void hull_calm::eval(const model &m, double, VecX &f) const
{
    const rigid_body &b = m.body(b_);
    const double psi = std::atan2(b.R(1,0), b.R(0,0)), c = std::cos(psi), s = std::sin(psi);
    const result q = loads(m);
    const Vec3 P = b.point(s_);
    m.add_force(f, b_, P, Vec3(c*q.X, s*q.X, 0.0));
    m.add_force(f, b_, P - Vec3(0.0, 0.0, 0.5*set_.draught), Vec3(-s*q.Y, c*q.Y, 0.0));
    m.add_moment(f, b_, Vec3(0.0, 0.0, q.N));
}

void hull_calm::channel_names(std::vector<std::string> &c) const
{
    for(const char *x : {"u", "v", "leeway", "X", "Y", "N"})
        c.push_back(name_ + "_" + x);
}

void hull_calm::channel_values(const model &m, double, std::vector<double> &v) const
{
    const result q = loads(m);
    // leeway: positive when the hull drifts to port
    for(double x : {q.u, q.v, std::atan2(q.v, q.u)*180.0/M_PI, q.X, q.Y, q.N})
        v.push_back(x);
}

}
