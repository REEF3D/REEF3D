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

#include "coral/hydro/coral_fk_load.h"
#include "coral/core/coral_model.h"
#include <cmath>
#include <stdexcept>
#include <string>

namespace coral {

fk_load::fk_load(const model &m, int body, const std::vector<std::array<Vec3, 3>> &tri, std::shared_ptr<const wave_kinematics> w,
                 const fk_settings &s, const std::string &name)
    : name_(name), b_(body), mean_(tri), w_(w), s_(s)
{
    const rigid_body &b = m.body(body);
    x0_ = b.x;
    tri_.reserve(tri.size());
    for(const auto &q : tri)
        tri_.push_back({b.to_body(q[0]), b.to_body(q[1]), b.to_body(q[2])});
}

void fk_load::set_modes(const model &m, const std::vector<std::vector<std::array<Vec3, 3>>> &modes, int coord0)
{
    nm_ = (int)modes.size();
    c0_ = coord0;
    if(nm_ == 0)
        return;
    if(c0_ < 0 || c0_ + nm_ > m.ncoord())
        throw std::runtime_error("coral::fk_load: the modes need generalized coordinates of the model (a modal structure)");
    for(const auto &u : modes)
        if(u.size() != mean_.size())
            throw std::runtime_error("coral::fk_load: a mode's displacements do not match the triangles");
    R0_ = m.body(b_).R;
    mu_.resize(mean_.size());
    for(size_t k = 0; k < mean_.size(); ++k)
        for(int v = 0; v < 3; ++v)
        {
            mu_[k][v].resize(3, nm_);
            for(int q = 0; q < nm_; ++q)
                mu_[k][v].col(q) = R0_.transpose() * modes[q][k][v];
        }
    // still water on the hull at rest
    Q0_ = VecX::Zero(nm_);
    const bool dyn = s_.dynamic;
    s_.dynamic = false;
    const VecX zero = VecX::Zero(nm_);
    if(s_.hydrostatic)
        Q0_ = integrate(tri_, &R0_, x0_, x0_, 0.0, false, nullptr, &zero).tail(nm_);
    s_.dynamic = dyn;
}

VecX fk_load::integrate(const std::vector<std::array<Vec3, 3>> &tri, const Mat3 *R, const Vec3 &x, const Vec3 &x0, double t,
                        bool linear, double *wet, const VecX *qm) const
{
    typedef Eigen::Matrix<double, 3, Eigen::Dynamic> Mat3N;
    VecX F = VecX::Zero(6 + nm_);
    double area = 0.0;
    const bool waves = w_ && s_.dynamic;
    const double xs = s_.speed * t;
    // one wet triangle: vertices p, their elevations e (and the modes' displacements w there, global axes)
    auto add = [&](const Vec3 *p, const double *e, const Mat3N *w)
    {
        const Vec3 nA = 0.5 * (p[1] - p[0]).cross(p[2] - p[0]);  // into the fluid, times the area
        if(wet)
            area += nA.norm();
        for(int i = 0; i < 3; ++i)
        {
            const Vec3 q = 0.5 * (p[i] + p[(i + 1) % 3]);
            const double eta = 0.5 * (e[i] + e[(i + 1) % 3]);
            double pr = (s_.hydrostatic && !linear) ? -s_.g * q(2) : 0.0;
            if(waves)
            {
                double zs = std::min(q(2), 0.0);
                if(!linear && s_.wheeler)
                    zs = s_.depth > 0.0 ? (q(2) - eta) * s_.depth / (s_.depth + eta) : q(2) - eta;
                Vec3 u, du;
                double pd;
                w_->kinematics(Vec3(q(0) + xs, q(1), std::min(zs, 0.0)), t, u, du, pd);
                pr += pd;
            }
            const Vec3 f = -s_.rho * pr / 3.0 * nA;
            F.head<3>() += f;
            F.segment<3>(3) += (q - x0).cross(f);
            if(nm_ > 0)
                F.tail(nm_) += 0.5 * (w[i] + w[(i + 1) % 3]).transpose() * f;
        }
    };
    const Mat3 Rm = R ? *R : R0_;
    for(size_t k = 0; k < tri.size(); ++k)
    {
        const auto &tr = tri[k];
        Vec3 p[3];
        Mat3N w[3];
        double e[3], f[3];
        int nw = 0;
        for(int i = 0; i < 3; ++i)
        {
            if(nm_ > 0)
                w[i] = Rm * mu_[k][i];
            p[i] = R ? Vec3(x + (*R) * tr[i]) : tr[i];
            if(nm_ > 0 && qm)
                p[i] += w[i] * (*qm);
            e[i] = (waves && !linear) ? w_->elevation(p[i](0) + xs, p[i](1), t) : 0.0;
            f[i] = p[i](2) - e[i];
            if(f[i] < 0.0)
                ++nw;
        }
        if(nw == 0)
            continue;
        if(nw == 3)
        {
            add(p, e, w);
            continue;
        }
        // cut at f = 0: the wet part is a triangle (one vertex wet) or a quadrilateral (two)
        Vec3 c[4];
        Mat3N wc[4];
        double ec[4];
        int nc = 0;
        for(int i = 0; i < 3; ++i)
        {
            const int j = (i + 1) % 3;
            if(f[i] < 0.0)
            {
                c[nc] = p[i];
                wc[nc] = w[i];
                ec[nc++] = e[i];
            }
            if((f[i] < 0.0) != (f[j] < 0.0))
            {
                const double a = f[i] / (f[i] - f[j]);
                c[nc] = p[i] + a * (p[j] - p[i]);
                if(nm_ > 0)
                    wc[nc] = w[i] + a * (w[j] - w[i]);
                ec[nc++] = e[i] + a * (e[j] - e[i]);
            }
        }
        add(c, ec, wc);
        if(nc == 4)
        {
            const Vec3 c2[3] = {c[0], c[2], c[3]};
            const Mat3N w2[3] = {wc[0], wc[2], wc[3]};
            const double e2[3] = {ec[0], ec[2], ec[3]};
            add(c2, e2, w2);
        }
    }
    if(wet)
        *wet = area;
    return F;
}

void fk_load::set_mode_stiffness(const MatX &K)
{
    if(K.rows() != nm_ || K.cols() != nm_)
        throw std::runtime_error("coral::fk_load: the modes' stiffness is not nmode x nmode");
    Kg_ = K;
}

VecX fk_load::all(const model &m, double t, double *wet) const
{
    const rigid_body &b = m.body(b_);
    VecX q;
    if(nm_ > 0)
    {
        q.resize(nm_);
        for(int k = 0; k < nm_; ++k)
            q(k) = m.cq(c0_ + k);
    }
    VecX F = integrate(tri_, &b.R, b.x, b.x, t, false, wet, nm_ > 0 ? &q : nullptr);
    if(nm_ > 0)
        F.tail(nm_) -= Q0_;
    if(nm_ > 0 && Kg_.rows() == nm_)
        F.tail(nm_) -= Kg_ * q;
    if(s_.linear_fk)
        F -= integrate(mean_, nullptr, x0_, x0_, t, true, nullptr);
    return F;
}

Vec6 fk_load::force(const model &m, double t, double *wet) const
{
    const rigid_body &b = m.body(b_);
    VecX q;
    if(nm_ > 0)
    {
        q.resize(nm_);
        for(int k = 0; k < nm_; ++k)
            q(k) = m.cq(c0_ + k);
    }
    return integrate(tri_, &b.R, b.x, b.x, t, false, wet, nm_ > 0 ? &q : nullptr).head<6>();
}

Vec6 fk_load::linear_fk(double t) const
{
    return integrate(mean_, nullptr, x0_, x0_, t, true, nullptr).head<6>();
}

Vec6 fk_load::total(const model &m, double t) const
{
    return all(m, t).head<6>();
}

VecX fk_load::mode_force(const model &m, double t) const
{
    return all(m, t).tail(nm_);
}

void fk_load::eval(const model &m, double t, VecX &f) const
{
    const VecX F = all(m, t);
    m.add_force(f, b_, m.body(b_).x, F.head<3>());
    m.add_moment(f, b_, F.segment<3>(3));
    for(int q = 0; q < nm_; ++q)
        f(m.coord_dof(c0_ + q)) += F(6 + q);
}

void fk_load::channel_names(std::vector<std::string> &c) const
{
    for(const char *x : {"Fx", "Fy", "Fz", "Mx", "My", "Mz", "wet"})
        c.push_back(name_ + "_" + x);
    for(int q = 0; q < nm_; ++q)
        c.push_back(name_ + "_Q" + std::to_string(q + 1));
}

void fk_load::channel_values(const model &m, double t, std::vector<double> &v) const
{
    double wet = 0.0;
    const VecX F = all(m, t, &wet);
    for(int i = 0; i < 6; ++i)
        v.push_back(F(i));
    v.push_back(wet);
    for(int q = 0; q < nm_; ++q)
        v.push_back(F(6 + q));
}

}  // namespace coral
