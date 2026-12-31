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
#include "coral/hydro/coral_hull_slam.h"
#include "coral/core/coral_model.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace coral {

void slam_section::breadth(double h, double &cc, double &dc) const
{
    cc = 0.0;
    dc = 0.0;
    if(z.empty() || h <= 0.0)
        return;
    if(h >= z.back())
    {
        cc = c.back();
        return;
    }
    const size_t i = std::upper_bound(z.begin(), z.end(), h) - z.begin();  // z[i-1] <= h < z[i]
    dc = (c[i] - c[i - 1]) / (z[i] - z[i - 1]);
    cc = c[i - 1] + dc * (h - z[i - 1]);
}

hull_slam::hull_slam(const model &m, int body, const std::vector<slam_section> &sec, std::shared_ptr<const wave_kinematics> w,
                     const hull_slam_settings &s, const std::string &name)
    : name_(name), b_(body), sec_(sec), w_(w), set_(s)
{
    const rigid_body &b = m.body(body);
    for(const slam_section &q : sec_)
    {
        if(q.z.size() != q.c.size() || q.z.size() < 2)
            throw std::runtime_error("coral::hull_slam: a section needs two or more heights");
        s_.push_back(b.to_body(Vec3(q.x, q.y, q.zk)));
    }
    if(!(set_.pileup > 0.0) || !(set_.dt > 0.0))
        throw std::runtime_error("coral::hull_slam: pileup and dt must be positive");
}

std::vector<slam_section> hull_slam::sections(const std::vector<std::array<Vec3, 3>> &tri, int nx, int nz)
{
    if(nx < 1 || nz < 2 || tri.empty())
        throw std::runtime_error("coral::hull_slam: sections need triangles, nx >= 1, nz >= 2");
    double x0 = 1.0e300, x1 = -1.0e300;
    for(const auto &t : tri)
        for(const Vec3 &v : t)
        {
            x0 = std::min(x0, v(0));
            x1 = std::max(x1, v(0));
        }
    std::vector<slam_section> out;
    const double dx = (x1 - x0) / nx;
    for(int k = 0; k < nx; ++k)
    {
        slam_section q;
        q.x = x0 + (k + 0.5) * dx;
        q.dx = dx;
        // the cut of the triangles with the plane x = q.x: segments in (y, z)
        std::vector<std::array<double, 4>> seg;
        double zmin = 1.0e300, zmax = -1.0e300;
        for(const auto &t : tri)
        {
            double py[2], pz[2];
            int n = 0;
            for(int i = 0; i < 3 && n < 2; ++i)
            {
                const Vec3 &a = t[i], &b = t[(i + 1) % 3];
                if((a(0) - q.x) * (b(0) - q.x) > 0.0 || a(0) == b(0))
                    continue;
                const double f = (q.x - a(0)) / (b(0) - a(0));
                py[n] = a(1) + f * (b(1) - a(1));
                pz[n] = a(2) + f * (b(2) - a(2));
                ++n;
            }
            if(n < 2)
                continue;
            seg.push_back({py[0], pz[0], py[1], pz[1]});
            zmin = std::min({zmin, pz[0], pz[1]});
            zmax = std::max({zmax, pz[0], pz[1]});
        }
        if(seg.empty() || !(zmax > zmin))
            continue;
        q.zk = zmin;
        double cmax = 0.0;
        for(int j = 0; j <= nz; ++j)
        {
            const double zz = zmin + (zmax - zmin) * j / nz;
            for(const auto &s : seg)
            {
                const double lo = std::min(s[1], s[3]), hi = std::max(s[1], s[3]);
                if(zz < lo - 1.0e-12 || zz > hi + 1.0e-12)
                    continue;
                // a level segment at the keel is the flat of the bottom: its breadth; elsewhere the point at this height
                if(hi - lo < 1.0e-12)
                    cmax = std::max({cmax, std::fabs(s[0]), std::fabs(s[2])});
                else
                    cmax = std::max(cmax, std::fabs(s[0] + (zz - s[1]) / (s[3] - s[1]) * (s[2] - s[0])));
            }
            q.z.push_back(zz - zmin);
            q.c.push_back(cmax);  // the widest so far
        }
        out.push_back(q);
    }
    return out;
}

void hull_slam::set_modes(const model &m, const std::vector<std::vector<double>> &uz, int coord0)
{
    nm_ = (int)uz.size();
    c0_ = coord0;
    if(nm_ == 0)
        return;
    if(c0_ < 0 || c0_ + nm_ > m.ncoord())
        throw std::runtime_error("coral::hull_slam: the modes need generalized coordinates of the model (a modal structure)");
    for(const auto &u : uz)
        if(u.size() != sec_.size())
            throw std::runtime_error("coral::hull_slam: a mode's displacements do not match the sections");
    uz_ = uz;
}

std::vector<double> hull_slam::line_force(const model &m, double t, std::vector<double> *hh, std::vector<double> *VV) const
{
    const rigid_body &b = m.body(b_);
    const size_t n = sec_.size();
    std::vector<double> f(n, 0.0);
    if(hh)
        hh->assign(n, 0.0);
    if(VV)
        VV->assign(n, 0.0);
    const double U = set_.speed, d = set_.dt;
    for(size_t k = 0; k < n; ++k)
    {
        const Vec3 p = b.point(s_[k]);
        double zk = p(2), wk = b.point_velocity(s_[k])(2);
        for(int q = 0; q < nm_; ++q)
        {
            zk += m.cq(c0_ + q) * uz_[q][k];
            wk += m.cv(c0_ + q) * uz_[q][k];
        }
        double eta = 0.0, deta = 0.0;
        if(w_)
        {
            const double xw = p(0) + U * t;
            eta = w_->elevation(xw, p(1), t);
            deta = (w_->elevation(xw + U * d, p(1), t + d) - w_->elevation(xw - U * d, p(1), t - d)) / (2.0 * d);
        }
        const double h = eta - zk, V = deta - wk;
        if(hh)
            (*hh)[k] = h;
        if(VV)
            (*VV)[k] = V;
        if(!(V > 0.0) || !(h > 0.0))
            continue;
        double c, dc;
        sec_[k].breadth(set_.pileup * h, c, dc);
        f[k] = set_.rho * 3.141592653589793 * c * dc * set_.pileup * V * V;
    }
    return f;
}

void hull_slam::eval(const model &m, double t, VecX &f) const
{
    const rigid_body &b = m.body(b_);
    const std::vector<double> q = line_force(m, t);
    for(size_t k = 0; k < q.size(); ++k)
    {
        if(q[k] == 0.0)
            continue;
        const double F = q[k] * sec_[k].dx;
        m.add_force(f, b_, b.point(s_[k]), Vec3(0.0, 0.0, F));
        for(int j = 0; j < nm_; ++j)
            f(m.coord_dof(c0_ + j)) += F * uz_[j][k];
    }
}

void hull_slam::channel_names(std::vector<std::string> &c) const
{
    for(const char *x : {"Fz", "My", "fmax", "n"})
        c.push_back(name_ + "_" + x);
    for(int q = 0; q < nm_; ++q)
        c.push_back(name_ + "_Q" + std::to_string(q + 1));
}

void hull_slam::channel_values(const model &m, double t, std::vector<double> &v) const
{
    const rigid_body &b = m.body(b_);
    const std::vector<double> q = line_force(m, t);
    double Fz = 0.0, My = 0.0, fmax = 0.0;
    int n = 0;
    VecX Q = VecX::Zero(nm_);
    for(size_t k = 0; k < q.size(); ++k)
    {
        if(q[k] == 0.0)
            continue;
        const double F = q[k] * sec_[k].dx;
        Fz += F;
        My += -(b.point(s_[k])(0) - b.x(0)) * F;  // about the centre of gravity, (r x F)_y
        fmax = std::max(fmax, q[k]);
        ++n;
        for(int j = 0; j < nm_; ++j)
            Q(j) += F * uz_[j][k];
    }
    v.push_back(Fz);
    v.push_back(My);
    v.push_back(fmax);
    v.push_back((double)n);
    for(int j = 0; j < nm_; ++j)
        v.push_back(Q(j));
}

}  // namespace coral
