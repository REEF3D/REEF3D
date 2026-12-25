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
#include"coral/hydro/coral_skirt_loss.h"
#include"coral/core/coral_model.h"
#include<cmath>
#include<stdexcept>

namespace coral
{

skirt_loss::skirt_loss(const model &m, int body, const Vec3 &p1, const Vec3 &p2, double breadth, double Q3, double Q5, int strips,
                       double band, std::shared_ptr<const wave_kinematics> waves, const std::string &name)
    : name_(name), b_(body), B_(breadth), Q3_(Q3), Q5_(Q5), waves_(std::move(waves))
{
    const Vec3 d = p2 - p1;
    if(!(d.head<2>().norm() > 0.0)) throw std::runtime_error("skirt_loss: p1 and p2 lie above each other");
    if(!(breadth > 0.0) || Q3 < 0.0 || Q5 < 0.0 || strips < 1) throw std::runtime_error("skirt_loss: breadth > 0, Q >= 0 and strips >= 1 are needed");
    const rigid_body &b = m.body(b_);
    for(int i=0; i<strips; ++i)
        s_.push_back(b.to_body(p1 + (i + 0.5)/strips*d));
    e_ = b.R.transpose()*d.normalized();
    L_ = d.norm()/strips;
    w_ = band > 0.0 ? band : 0.5*B_;
    a_ = 0.5*(B_ + w_);
}

skirt_loss::state skirt_loss::strip(const model &m, int s, double t) const
{
    const rigid_body &b = m.body(b_);
    state q;
    q.p = b.point(s_[s]);
    q.e = b.R*e_;
    q.e(2) = 0.0;
    q.e.normalize();
    q.n = Vec3::UnitZ().cross(q.e);
    double w[2] = {0.0, 0.0};
    if(waves_)
        for(int k=0; k<2; ++k)
        {
            Vec3 u, du;
            double pr;
            const Vec3 x = q.p + (k ? a_ : -a_)*q.n + Vec3(0.0, 0.0, 100.0);
            waves_->kinematics_at(this, 2*s + k, x, t, u, du, pr);
            w[k] = u(2);
        }
    q.wm = 0.5*(w[0] + w[1]);
    q.rw = 0.5*(w[1] - w[0])/a_;
    q.r3 = b.point_velocity(s_[s])(2) - q.wm;
    q.r5 = b.omega_global().dot(q.e) - q.rw;
    q.F = -Q3_*L_*std::fabs(q.r3)*q.r3;
    q.M = -Q5_*L_*std::fabs(q.r5)*q.r5;
    return q;
}

void skirt_loss::eval(const model &m, double t, VecX &f) const
{
    for(int s=0; s<(int)s_.size(); ++s)
    {
        const state q = strip(m, s, t);
        m.add_force(f, b_, q.p, Vec3(0.0, 0.0, q.F));
        m.add_moment(f, b_, q.M*q.e);
    }
}

// far above the water: a resolved fluid gives the values at its surface there
void skirt_loss::kinematics_points(const model &m, const void *source, std::vector<Vec3> &pts) const
{
    if(waves_.get() != source)
        return;
    const rigid_body &b = m.body(b_);
    Vec3 e = b.R*e_;
    e(2) = 0.0;
    e.normalize();
    const Vec3 n = Vec3::UnitZ().cross(e);
    for(const Vec3 &s : s_)
        for(int k=0; k<2; ++k)
            pts.push_back(b.point(s) + (k ? a_ : -a_)*n + Vec3(0.0, 0.0, 100.0));
}

void skirt_loss::surface(const model &m, double t, std::vector<surface_band> &v) const
{
    for(int s=0; s<(int)s_.size(); ++s)
    {
        const state q = strip(m, s, t);
        for(int k=0; k<2; ++k)
        {
            const double R = 0.5*(-q.F + (k ? -1.0 : 1.0)*q.M/a_);      // upwards on the water
            v.push_back({q.p + (k ? a_ : -a_)*q.n, q.e, q.n, L_, w_, -R/(w_*L_)});
        }
    }
}

void skirt_loss::channel_names(std::vector<std::string> &c) const
{
    for(const char *x : {"Fz", "M", "P_body", "P_loss"})
        c.push_back(name_ + "_" + x);
}

void skirt_loss::channel_values(const model &m, double t, std::vector<double> &v) const
{
    double F = 0.0, M = 0.0, Pb = 0.0, P = 0.0;
    for(int s=0; s<(int)s_.size(); ++s)
    {
        const state q = strip(m, s, t);
        F += q.F;
        M += q.M;
        P += q.F*q.r3 + q.M*q.r5;
        Pb += q.F*(q.r3 + q.wm) + q.M*(q.r5 + q.rw);
    }
    for(double x : {F, M, Pb, P}) v.push_back(x);
}

}
