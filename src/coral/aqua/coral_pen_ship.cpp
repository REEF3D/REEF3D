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
#include"coral/aqua/coral_pen_ship.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_rotation.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

pen_ship::pen_ship(const model &m, const std::vector<element> &e, int ship, const Vec3 &side, const Vec3 &normal, const pen_ship_props &p,
                   const std::string &name)
    : name_(name), e_(e), ship_(ship), p_(p)
{
    if(e_.empty() || ship < 0 || !(normal.norm() > 0.0) || !(p.k > 0.0) || p.n < 1)
        throw std::runtime_error("pen and ship " + name + ": pipes, a ship, the normal of its side and k > 0 are needed");
    for(const element &q : e_) l_.push_back((m.body(q.b).x - m.body(q.a).x).norm());
    const Vec3 n = normal.normalized();
    const Mat3 Rt = m.body(ship).R.transpose();
    const Vec3 al = Vec3::UnitZ().cross(n);
    if(al.norm() < 1.0e-6) throw std::runtime_error("pen and ship " + name + ": the side must not be horizontal");
    q_ = m.body(ship).to_body(side);
    m_ = Rt*n;
    u_ = Rt*al.normalized();
    w_ = m_.cross(u_);
}

void pen_ship::coupled_bodies(std::vector<int> &b) const
{
    for(const element &q : e_) {b.push_back(q.a); b.push_back(q.b);}
    b.push_back(ship_);
    std::sort(b.begin(), b.end());
    b.erase(std::unique(b.begin(), b.end()), b.end());
}

template<class Sink>
void pen_ship::touching(const model &m, bool derivatives, Sink sink) const
{
    const rigid_body &S = m.body(ship_);
    const Vec3 q = S.point(q_), n = S.R*m_, al = S.R*u_, up = S.R*w_;
    for(size_t i=0; i<e_.size(); ++i)
    {
        const element &e = e_[i];
        const rigid_body &a = m.body(e.a), &b = m.body(e.b);
        const double r = 0.5*e.D;
        if(r - (a.x - q).dot(n) <= 0.0 && r - (b.x - q).dot(n) <= 0.0) continue;
        for(int j=0; j<p_.n; ++j)
        {
            point t;
            t.e = &e;
            t.s = (j + 0.5)/p_.n;
            t.l = l_[i]/p_.n;
            t.p = (1.0 - t.s)*a.x + t.s*b.x;
            const Vec3 d = t.p - q;
            t.d = r - d.dot(n);
            if(t.d <= 0.0) continue;
            if(p_.length > 0.0 && std::fabs(d.dot(al)) > 0.5*p_.length) continue;
            if(p_.height > 0.0 && std::fabs(d.dot(up)) > 0.5*p_.height) continue;
            const Vec3 v = (1.0 - t.s)*a.v + t.s*b.v - S.point_velocity(S.to_body(t.p));
            const double h = 0.1*r, k = p_.k*t.l;
            const double N0 = t.d < h ? 0.5*k*t.d*t.d/h : k*(t.d - 0.5*h), dN = t.d < h ? k*t.d/h : k;
            const double vn = v.dot(n), damp = std::max(0.0, 1.0 - p_.c*vn), N = N0*damp;
            const Vec3 vt = v - vn*n;
            const double ve = std::sqrt(vt.squaredNorm() + p_.v_eps*p_.v_eps);
            const Vec3 dir = n - (p_.mu/ve)*vt;
            t.F = N*dir;
            if(derivatives)
            {
                const Mat3 P = Mat3::Identity() - n*n.transpose();
                t.K = -dN*damp*dir*n.transpose();
                t.C = -p_.mu*N*(P/ve - vt*vt.transpose()/(ve*ve*ve));
                if(damp > 0.0) t.C -= N0*p_.c*dir*n.transpose();
            }
            sink(t);
        }
    }
}

void pen_ship::eval(const model &m, double, VecX &f) const
{
    touching(m, false, [&](const point &t)
    {
        m.add_force(f, t.e->a, m.body(t.e->a).x, (1.0 - t.s)*t.F);
        m.add_force(f, t.e->b, m.body(t.e->b).x, t.s*t.F);
        m.add_force(f, ship_, t.p, -t.F);
    });
}

void pen_ship::tangent(const model &m, double, double cK, double cC, double, std::vector<triplet> &T) const
{
    const rigid_body &S = m.body(ship_);
    touching(m, true, [&](const point &t)
    {
        // the relative position and velocity of the point: weights of the centres of a, b and the ship; the ship turns about its
        // centre with the arm r (dp = dX - R [s] dtheta), the side's normal and the friction with it; the moment on the ship also
        // changes with the arm of the force
        const Mat3 A = cK*t.K + cC*t.C, B = -S.R*skew(S.to_body(t.p));
        const int b[3] = {t.e->a, t.e->b, ship_};
        const double w[3] = {1.0 - t.s, t.s, -1.0};
        auto put = [&](int r, int c, const Mat3 &X)
        {
            for(int j=0; j<3; ++j) for(int i=0; i<3; ++i) T.emplace_back(r + i, c + j, X(i, j));
        };
        for(int i=0; i<3; ++i)
            for(int j=0; j<3; ++j)
            {
                const Mat3 X = w[i]*w[j]*A;
                put(6*b[i], 6*b[j], X);
                if(j==2) put(6*b[i], 6*b[j] + 3, X*B);
                if(i==2) put(6*b[i] + 3, 6*b[j], B.transpose()*X + cK*w[j]*S.R.transpose()*skew(t.F));
                if(i==2 && j==2) put(6*b[i] + 3, 6*b[j] + 3, B.transpose()*X*B);
            }
    });
}

Vec3 pen_ship::total(const model &m, double *length, double *deepest) const
{
    Vec3 F = Vec3::Zero();
    double l = 0.0, d = 0.0;
    touching(m, false, [&](const point &t) {F -= t.F; l += t.l; d = std::max(d, t.d);});
    if(length) *length = l;
    if(deepest) *deepest = d;
    return F;
}

void pen_ship::channel_names(std::vector<std::string> &c) const
{
    for(const char *s : {"_Fx", "_Fy", "_Fz", "_length", "_compression"}) c.push_back(name_ + s);
}

void pen_ship::channel_values(const model &m, double, std::vector<double> &v) const
{
    double l, d;
    const Vec3 F = total(m, &l, &d);
    for(int i=0; i<3; ++i) v.push_back(F(i));
    v.push_back(l);
    v.push_back(d);
}

}
