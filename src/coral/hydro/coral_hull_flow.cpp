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

#include"coral/hydro/coral_hull_flow.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_state.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

hull_flow::hull_flow(const model &m, int body, const ship_sections &h, const Vec3 &origin, double heading,
                     std::shared_ptr<const wave_kinematics> kin, const hull_flow_settings &s, const std::string &name)
    : name_(name), b_(body), h_(h), o_(origin), kin_(std::move(kin)), s_(s)
{
    if(!kin_)
        throw std::runtime_error("coral::hull_flow " + name_ + ": needs the resolved fluid, passing ships or waves");
    if(h_.size() < 3)
        throw std::runtime_error("coral::hull_flow " + name_ + ": at least 3 stations");
    if(s_.c11 < 0.0 || s_.c22 < 0.0 || s_.Cd < 0.0 || s_.Cf < 0.0)
        throw std::runtime_error("coral::hull_flow " + name_ + ": the coefficients must not be negative");
    const double c = std::cos(heading), sn = std::sin(heading);
    A_ << c, -sn, 0.0,
          sn, c, 0.0,
          0.0, 0.0, 1.0;
    so_ = m.body(body).to_body(o_);
    // the ship's disturbance like the section: c22 rho S for the force, c66 rho S for the moment
    for(int i=0; i<h_.size(); ++i)
    {
        a22_.push_back(s_.c22*s_.rho*h_.S[i]);
        a66_.push_back((s_.c66 >= 0.0 ? s_.c66 : s_.c22)*s_.rho*h_.S[i]);
    }
    for(int i=0; i<h_.size(); ++i)
        p_.push_back(o_ + A_*Vec3(h_.x[i], 0.0, -0.5*h_.draft));
}

const std::vector<hull_flow::sample> &hull_flow::water(double t) const
{
    // the same for all iterations of a step (the sampled fluid gets its next level after the commit)
    if(t == tc_)
        return w_;
    w_.resize(p_.size());
    for(size_t i=0; i<p_.size(); ++i)
    {
        Vec3 u, du;
        double pr;
        kin_->kinematics_at(this, (int)i, p_[i], t, u, du, pr);
        w_[i].eta = kin_->elevation_at(this, (int)i, p_[i], t);
        w_[i].u = A_.transpose()*u;
        w_[i].du = A_.transpose()*du;
    }
    const int n = h_.size();
    for(int i=0; i<n; ++i)
    {
        const int a = i > 0 ? i-1 : 0, b = i+1 < n ? i+1 : n-1;
        w_[i].ay = w_[i].du(1) + w_[i].u(0)*(w_[b].u(1) - w_[a].u(1))/(h_.x[b] - h_.x[a]);
        w_[i].ad = ainf_*w_[i].ay;
    }
    if(!K_.empty())
    {
        // the memory over the past steps and the present one (trapezoidal rule)
        std::vector<double> wt;
        const int m = (int)th_.size();
        double last = 0.0;
        for(int j=0; j<m; ++j)
        {
            const double lo = j > 0 ? th_[j] - th_[j-1] : 0.0, up = j+1 < m ? th_[j+1] - th_[j] : std::max(0.0, t - th_[j]);
            wt.push_back(0.5*(lo + up)*kernel(t - th_[j]));
            if(j+1 == m) last = 0.5*up*kernel(0.0);
        }
        for(int j=0; j<m; ++j)
            if(wt[j] != 0.0)
                for(int i=0; i<n; ++i)
                    w_[i].ad += wt[j]*vh_[j][i];
        for(int i=0; i<n; ++i)
            w_[i].ad += last*w_[i].u(1);
    }
    tc_ = t;
    return w_;
}

double hull_flow::kernel(double tau) const
{
    const double x = tau/dtK_;
    const int k = (int)x;
    if(k + 1 >= (int)K_.size())
        return 0.0;
    return K_[k] + (x - k)*(K_[k+1] - K_[k]);
}

void hull_flow::set_memory(double ainf, const std::vector<double> &K, double dt)
{
    if(K.size() < 2 || !(dt > 0.0))
        throw std::runtime_error("coral::hull_flow " + name_ + ": the memory needs samples of K");
    ainf_ = ainf;
    K_ = K;
    dtK_ = dt;
    tc_ = -1.0e300;
}

void hull_flow::set_quay(const quay_weights &q)
{
    q_ = q;
    double S0 = 0.0, S2 = 0.0;
    for(int i=0; i<h_.size(); ++i)
    {
        S0 += h_.S[i]*h_.dx;
        S2 += h_.S[i]*h_.x[i]*h_.x[i]*h_.dx;
    }
    // the added mass of the database (its frequency, its panels) in place of the rigid surface's
    const double c[3] = {s_.c11*S0/q.A[0], s_.c22*S0/q.A[1], (s_.c66 >= 0.0 ? s_.c66 : s_.c22)*S2/q.A[2]};
    for(int k=0; k<3; ++k)
        for(int i=0; i<h_.size(); ++i)
        {
            q_.u[k][i] *= s_.rho*c[k];
            q_.v[k][i] *= s_.rho*c[k];
        }
    // the roll
    for(int i=0; i<h_.size(); ++i)
        a22_[i] = q_.v[1][i]/h_.dx;
}

void hull_flow::initialize(const model&, double t0)
{
    // the water at rest before the start
    th_.assign(1, t0);
    vh_.assign(1, std::vector<double>(p_.size(), 0.0));
    tc_ = -1.0e300;
}

void hull_flow::commit(const model&, double t, double)
{
    if(!K_.empty())
    {
        const std::vector<sample> &w = water(t);
        std::vector<double> v(w.size());
        for(size_t i=0; i<w.size(); ++i) v[i] = w[i].u(1);
        th_.push_back(t);
        vh_.push_back(v);
        while(th_.size() > 2 && t - th_[1] > dtK_*double(K_.size()))
        {
            th_.pop_front();
            vh_.pop_front();
        }
    }
    tc_ = -1.0e300;
}

void hull_flow::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.vd(std::vector<double>(th_.begin(), th_.end()));
    for(const auto &x : vh_) o.vd(x);
}

bool hull_flow::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    std::vector<double> t;
    in.vd(t);
    th_.assign(t.begin(), t.end());
    vh_.assign(t.size(), {});
    for(auto &x : vh_) in.vd(x);
    k = in.k;
    tc_ = -1.0e300;
    return in.ok;
}

Vec6 hull_flow::wave_load(double t) const
{
    const std::vector<sample> &w = water(t);
    const int n = h_.size();
    const double dx = h_.dx, rg = s_.rho*s_.g;
    Vec6 F = Vec6::Zero();
    auto add = [&](const Vec3 &r, const Vec3 &f)
    {
        F.head<3>() += f;
        F.tail<3>() += r.cross(f);
    };
    for(int i=0; i<n; ++i)
    {
        const double S = h_.S[i], x = h_.x[i], z = h_.z[i], ay = w[i].ay;
        // the pressure on the change of section over the strip; half the end sections close the hull at the ends
        const double Sa = i > 0 ? 0.5*(h_.S[i-1] + S) : 0.0, Sb = i+1 < n ? 0.5*(S + h_.S[i+1]) : 0.0;
        const bool quay = !q_.u[0].empty();
        add(Vec3(x, 0.0, z), Vec3(rg*w[i].eta*(Sb - Sa) + (quay ? 0.0 : s_.rho*s_.c11*S*dx*w[i].du(0)), s_.rho*S*dx*ay, 0.0));
        if(quay)
        {
            F(0) += q_.u[0][i]*w[i].du(0) + q_.v[0][i]*w[i].ad;
            F(1) += q_.u[1][i]*w[i].du(0) + q_.v[1][i]*w[i].ad;
            F(5) += q_.u[2][i]*w[i].du(0) + q_.v[2][i]*w[i].ad;
        }
        else
        {
            F(1) += a22_[i]*dx*w[i].ad;
            F(5) += x*a66_[i]*dx*w[i].ad;
        }
        F(3) -= (s_.z22 > 0.0 ? z : s_.z22)*a22_[i]*dx*ay;                     // roll without the memory of the sway
        add(Vec3(x, 0.0, 0.0), Vec3(0.0, 0.0, rg*w[i].eta*h_.b[i]*dx));
        F(3) -= s_.rho*std::pow(h_.b[i], 3)/12.0*dx*ay;
    }
    return F;
}

Vec6 hull_flow::viscous_load(const model &m, double t) const
{
    Vec6 F = Vec6::Zero();
    if(s_.Cd == 0.0 && s_.Cf == 0.0)
        return F;
    const std::vector<sample> &w = water(t);
    const rigid_body &B = m.body(b_);
    for(int i=0; i<h_.size(); ++i)
    {
        const Vec3 r(h_.x[i], 0.0, -0.5*h_.draft);
        const Vec3 v = w[i].u - A_.transpose()*B.point_velocity(so_ + B.R0.transpose()*(A_*r));
        const Vec3 f(0.5*s_.rho*s_.Cf*(h_.b[i] + 2.0*h_.draft)*h_.dx*std::fabs(v(0))*v(0),
                     0.5*s_.rho*s_.Cd*h_.draft*h_.dx*std::fabs(v(1))*v(1), 0.0);
        F.head<3>() += f;
        F.tail<3>() += r.cross(f);
    }
    return F;
}

void hull_flow::eval(const model &m, double t, VecX &f) const
{
    const Vec6 F = wave_load(t) + viscous_load(m, t);
    m.add_force(f, b_, m.body(b_).point(so_), A_*F.head<3>());
    m.add_moment(f, b_, A_*F.tail<3>());
}

void hull_flow::kinematics_points(const model&, const void *source, std::vector<Vec3> &pts) const
{
    if(source == kin_.get())
        pts.insert(pts.end(), p_.begin(), p_.end());
}

void hull_flow::channel_names(std::vector<std::string> &c) const
{
    for(const char *x : {"Fx", "Fy", "Fz", "Mx", "My", "Mz", "eta"})
        c.push_back(name_ + "_" + x);
}

void hull_flow::channel_values(const model &m, double t, std::vector<double> &v) const
{
    // the total load in the ship's axes at rest about amidships at the water line, and the elevation amidships
    const Vec6 F = wave_load(t) + viscous_load(m, t);
    for(int i=0; i<6; ++i)
        v.push_back(F(i));
    const std::vector<sample> &w = water(t);
    const size_t n = w.size();
    v.push_back(n%2 ? w[n/2].eta : 0.5*(w[n/2 - 1].eta + w[n/2].eta));
}

}
