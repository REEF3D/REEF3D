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

#include"coral/hydro/coral_fk_load.h"
#include"coral/core/coral_model.h"
#include<cmath>

namespace coral
{

fk_load::fk_load(const model &m, int body, const std::vector<std::array<Vec3,3>> &tri, std::shared_ptr<const wave_kinematics> w,
                 const fk_settings &s, const std::string &name)
    : name_(name), b_(body), mean_(tri), w_(w), s_(s)
{
    const rigid_body &b = m.body(body);
    x0_ = b.x;
    tri_.reserve(tri.size());
    for(const auto &q : tri)
        tri_.push_back({b.to_body(q[0]), b.to_body(q[1]), b.to_body(q[2])});
}

Vec6 fk_load::integrate(const std::vector<std::array<Vec3,3>> &tri, const Mat3 *R, const Vec3 &x, const Vec3 &x0, double t,
                        bool linear, double *wet) const
{
    Vec6 F = Vec6::Zero();
    double area = 0.0;
    const bool waves = w_ && s_.dynamic;
    const double xs = s_.speed*t;
    // one wet triangle: vertices p, their elevations e
    auto add = [&](const Vec3 *p, const double *e)
    {
        const Vec3 nA = 0.5*(p[1] - p[0]).cross(p[2] - p[0]);        // into the fluid, times the area
        if(wet) area += nA.norm();
        for(int i=0; i<3; ++i)
        {
            const Vec3 q = 0.5*(p[i] + p[(i+1)%3]);
            const double eta = 0.5*(e[i] + e[(i+1)%3]);
            double pr = (s_.hydrostatic && !linear) ? -s_.g*q(2) : 0.0;
            if(waves)
            {
                double zs = std::min(q(2), 0.0);
                if(!linear && s_.wheeler)
                    zs = s_.depth > 0.0 ? (q(2) - eta)*s_.depth/(s_.depth + eta) : q(2) - eta;
                Vec3 u, du;
                double pd;
                w_->kinematics(Vec3(q(0) + xs, q(1), std::min(zs, 0.0)), t, u, du, pd);
                pr += pd;
            }
            const Vec3 f = -s_.rho*pr/3.0*nA;
            F.head<3>() += f;
            F.tail<3>() += (q - x0).cross(f);
        }
    };
    for(const auto &tr : tri)
    {
        Vec3 p[3];
        double e[3], f[3];
        int nw = 0;
        for(int i=0; i<3; ++i)
        {
            p[i] = R ? Vec3(x + (*R)*tr[i]) : tr[i];
            e[i] = (waves && !linear) ? w_->elevation(p[i](0) + xs, p[i](1), t) : 0.0;
            f[i] = p[i](2) - e[i];
            if(f[i] < 0.0) ++nw;
        }
        if(nw == 0) continue;
        if(nw == 3) {add(p, e); continue;}
        // cut at f = 0: the wet part is a triangle (one vertex wet) or a quadrilateral (two)
        Vec3 c[4];
        double ec[4];
        int nc = 0;
        for(int i=0; i<3; ++i)
        {
            const int j = (i+1)%3;
            if(f[i] < 0.0) {c[nc] = p[i]; ec[nc++] = e[i];}
            if((f[i] < 0.0) != (f[j] < 0.0))
            {
                const double a = f[i]/(f[i] - f[j]);
                c[nc] = p[i] + a*(p[j] - p[i]); ec[nc++] = e[i] + a*(e[j] - e[i]);
            }
        }
        add(c, ec);
        if(nc == 4)
        {
            const Vec3 c2[3] = {c[0], c[2], c[3]};
            const double e2[3] = {ec[0], ec[2], ec[3]};
            add(c2, e2);
        }
    }
    if(wet) *wet = area;
    return F;
}

Vec6 fk_load::force(const model &m, double t, double *wet) const
{
    const rigid_body &b = m.body(b_);
    return integrate(tri_, &b.R, b.x, b.x, t, false, wet);
}

Vec6 fk_load::linear_fk(double t) const
{
    return integrate(mean_, nullptr, x0_, x0_, t, true, nullptr);
}

Vec6 fk_load::total(const model &m, double t) const
{
    Vec6 F = force(m, t);
    if(s_.linear_fk) F -= linear_fk(t);
    return F;
}

void fk_load::eval(const model &m, double t, VecX &f) const
{
    const Vec6 F = total(m, t);
    m.add_force(f, b_, m.body(b_).x, F.head<3>());
    m.add_moment(f, b_, F.tail<3>());
}

void fk_load::channel_names(std::vector<std::string> &c) const
{
    for(const char *x : {"Fx", "Fy", "Fz", "Mx", "My", "Mz", "wet"})
        c.push_back(name_ + "_" + x);
}

void fk_load::channel_values(const model &m, double t, std::vector<double> &v) const
{
    double wet = 0.0;
    Vec6 F = force(m, t, &wet);
    if(s_.linear_fk) F -= linear_fk(t);
    for(int i=0; i<6; ++i)
        v.push_back(F(i));
    v.push_back(wet);
}

}
