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
#include"coral/hydro/coral_hull_calm.h"
#include"coral/core/coral_model.h"
#include<algorithm>
#include<cmath>

namespace coral
{

hull_calm::hull_calm(const model &m, int body, const hull_calm_settings &s, const std::string &name) : name_(name), b_(body), set_(s)
{
    s_ = m.body(body).to_body(s.point);
    sw_ = m.body(body).to_body(s.wind_point);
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

Vec3 hull_calm::current(double t) const
{
    const std::vector<double> &T = set_.ct;
    if(T.empty()) return set_.current;
    if(t <= T.front()) return set_.cu.front();
    if(t >= T.back()) return set_.cu.back();
    const int k = (int)(std::upper_bound(T.begin(), T.end(), t) - T.begin()) - 1;
    return set_.cu[k] + (t - T[k])/(T[k+1] - T[k])*(set_.cu[k+1] - set_.cu[k]);
}

hull_calm::result hull_calm::loads(const model &m, double t) const
{
    const rigid_body &b = m.body(b_);
    const double psi = std::atan2(b.R(1,0), b.R(0,0)), c = std::cos(psi), s = std::sin(psi);
    const Vec3 V = b.point_velocity(s_) - current(t);
    result q;
    q.u = c*V.x() + s*V.y();
    q.v = -s*V.x() + c*V.y();
    q.r = b.omega_global().z();
    // the orbital motion of the waves across the hull at the sections, below the still water level
    const int n = 20;
    wave_line &w = line_;
    if(set_.water)
    {
        const bool line = set_.x1 > set_.x0;
        const Vec3 P = b.point(s_);
        const double l = std::max(std::fabs(set_.x0), std::fabs(set_.x1));
        if(!w.on || t != w.t || std::hypot(P.x() - w.x, P.y() - w.y) + l*std::fabs(psi - w.psi) > 0.01)
        {
            const double z = -0.5*std::max(set_.draught, set_.side_T);
            const auto at = [&](double x, double &uw, double &vo)
            {
                const Vec3 W = set_.water(Vec3(P.x() + c*x, P.y() + s*x, z), t);
                uw = c*W.x() + s*W.y();
                vo = -s*W.x() + c*W.y();
            };
            w = wave_line();
            w.on = true; w.t = t; w.x = P.x(); w.y = P.y(); w.psi = psi;
            double uw;
            for(int i=0; i<(line ? n : 1); ++i)
            {
                at(line ? set_.x0 + (i + 0.5)*(set_.x1 - set_.x0)/n : 0.0, uw, w.vw[i]);
                w.um += uw; w.vm += w.vw[i];
            }
            if(line) {w.um /= n; w.vm /= n;}
            if(set_.side_T > 0.0) at(set_.side_x, uw, w.vs);
            for(double &v : w.vw) v -= w.vm;     // from the mean, as q.v is relative to it
            w.vs -= w.vm;
        }
        q.u -= w.um;
        q.v -= w.vm;
    }
    q.X = -resistance(q.u);
    q.Y = q.N = 0.0;
    if(set_.Cd > 0.0 && set_.x1 > set_.x0)
    {
        const double dx = (set_.x1 - set_.x0)/n, K = 0.5*set_.rho*set_.Cd*set_.draught*dx;
        for(int i=0; i<n; ++i)
        {
            const double x = set_.x0 + (i + 0.5)*dx, vx = q.v + q.r*x - w.vw[i], dY = -K*std::fabs(vx)*vx;
            q.Y += dY;
            q.N += x*dY;
        }
    }
    q.N -= set_.dm*q.u*q.v;
    q.Ys = -0.5*set_.rho*M_PI*set_.side_T*set_.side_T*std::fabs(q.u)*(q.v + q.r*set_.side_x - w.vs);
    q.Y += q.Ys;
    q.N += set_.side_x*q.Ys;
    return q;
}

Vec3 hull_calm::steady(double u, double v) const
{
    // the drag of a section does not change along the hull
    const double l = set_.x1 - set_.x0, Yc = -0.5*set_.rho*set_.Cd*set_.draught*std::max(l, 0.0)*std::fabs(v)*v;
    const double Ys = -0.5*set_.rho*M_PI*set_.side_T*set_.side_T*std::fabs(u)*v;
    return Vec3(-resistance(u), Yc + Ys, 0.5*(set_.x0 + set_.x1)*Yc + set_.side_x*Ys - set_.dm*u*v);
}

Vec3 hull_calm::wind_force(const model &m, double t) const
{
    if(!set_.wind || (set_.CdAx <= 0.0 && set_.CdAy <= 0.0)) return Vec3::Zero();
    const rigid_body &b = m.body(b_);
    const double psi = std::atan2(b.R(1,0), b.R(0,0)), c = std::cos(psi), s = std::sin(psi);
    const Vec3 W = set_.wind(b.point(sw_), t) - b.point_velocity(sw_);
    const double wx = c*W.x() + s*W.y(), wy = -s*W.x() + c*W.y(), K = 0.5*set_.rho_air*std::hypot(wx, wy);
    const double X = K*set_.CdAx*wx, Y = K*set_.CdAy*wy;
    return Vec3(c*X - s*Y, s*X + c*Y, 0.0);
}

void hull_calm::eval(const model &m, double t, VecX &f) const
{
    const rigid_body &b = m.body(b_);
    const double psi = std::atan2(b.R(1,0), b.R(0,0)), c = std::cos(psi), s = std::sin(psi);
    const result q = loads(m, t);
    const Vec3 P = b.point(s_);
    m.add_force(f, b_, P, Vec3(c*q.X, s*q.X, 0.0));
    // the cross-flow drag and the side force at half their draughts
    const double Yc = q.Y - q.Ys;
    m.add_force(f, b_, P - Vec3(0.0, 0.0, 0.5*set_.draught), Vec3(-s*Yc, c*Yc, 0.0));
    m.add_force(f, b_, P - Vec3(0.0, 0.0, 0.5*set_.side_T), Vec3(-s*q.Ys, c*q.Ys, 0.0));
    const Vec3 W = wind_force(m, t);
    if(W != Vec3::Zero()) m.add_force(f, b_, b.point(sw_), W);
    m.add_moment(f, b_, Vec3(0.0, 0.0, q.N));
}

void hull_calm::channel_names(std::vector<std::string> &c) const
{
    for(const char *x : {"u", "v", "leeway", "X", "Y", "N"})
        c.push_back(name_ + "_" + x);
    if(set_.wind)
        for(const char *x : {"wind_drive", "wind_side"})
            c.push_back(name_ + "_" + x);
}

void hull_calm::channel_values(const model &m, double t, std::vector<double> &v) const
{
    const result q = loads(m, t);
    // leeway: positive when the hull drifts to port
    for(double x : {q.u, q.v, std::atan2(q.v, q.u)*180.0/M_PI, q.X, q.Y, q.N})
        v.push_back(x);
    if(set_.wind)
    {
        const rigid_body &b = m.body(b_);
        const double psi = std::atan2(b.R(1,0), b.R(0,0)), c = std::cos(psi), s = std::sin(psi);
        const Vec3 W = wind_force(m, t);
        v.push_back(c*W.x() + s*W.y());
        v.push_back(-s*W.x() + c*W.y());
    }
}

}
