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
#include"coral/hydro/coral_hull_slam.h"
#include"coral/core/coral_model.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

void slam_section::breadth(double h, double &cc, double &dc) const
{
    cc = 0.0; dc = 0.0;
    if(z.empty() || h <= 0.0) return;
    if(h >= z.back()) {cc = c.back(); return;}
    const size_t i = std::upper_bound(z.begin(), z.end(), h) - z.begin();      // z[i-1] <= h < z[i]
    dc = (c[i] - c[i-1])/(z[i] - z[i-1]);
    cc = c[i-1] + dc*(h - z[i-1]);
}

double slam_section::added_mass(double h) const
{
    if(z.empty() || h <= 0.0) return 0.0;
    const double T = std::min(h, z.back());
    double b, d, S = 0.0;
    breadth(T, b, d);
    if(!(b > 0.0)) return 0.0;
    // the area below the height T, both sides
    for(size_t i=1; i<z.size() && z[i-1]<T; ++i)
    {
        const double f = std::min(1.0, (T - z[i-1])/(z[i] - z[i-1]));
        S += f*(z[i] - z[i-1])*(2.0*c[i-1] + f*(c[i] - c[i-1]));
    }
    // the Lewis form of breadth to draught H = b/T and area coefficient sg (kept in the range of the conventional forms)
    const double H = b/T, g = std::min(H, 1.0/H), r = (H - 1.0)/(H + 1.0);
    const double sg = std::min(std::max(S/(2.0*b*T), 3.0*M_PI/32.0*(2.0 - g)), M_PI/32.0*(10.0 + H + 1.0/H));
    const double c1 = 3.0 + 4.0*sg/M_PI + (1.0 - 4.0*sg/M_PI)*r*r;
    const double a3 = (3.0 - c1 + std::sqrt(std::max(0.0, 9.0 - 2.0*c1)))/c1, a1 = r*(a3 + 1.0), M = 1.0 + a1 + a3;
    return 0.5*M_PI*b*b*((1.0 + a1)*(1.0 + a1) + 3.0*a3*a3)/(M*M);
}

hull_slam::hull_slam(const model &m, int body, const std::vector<slam_section> &sec, std::shared_ptr<const wave_kinematics> w,
                     const hull_slam_settings &s, const std::string &name)
    : name_(name), b_(body), sec_(sec), w_(w), set_(s)
{
    const rigid_body &b = m.body(body);
    double draught = 0.0;
    for(const slam_section &q : sec_)
    {
        if(q.z.size() != q.c.size() || q.z.size() < 2) throw std::runtime_error("coral::hull_slam: a section needs two or more heights");
        s_.push_back(b.to_body(Vec3(q.x, q.y, q.zk)));
        std::vector<double> a;
        for(double z : q.z) a.push_back(q.added_mass(z));
        ma_.push_back(a);
        m0_.push_back(mass(ma_.size() - 1, -q.zk));
        double c, dc;
        q.breadth(-q.zk, c, dc);
        cr_.push_back(c);
        draught = std::max(draught, -q.zk);
    }
    if(!(set_.pileup > 0.0) || !(set_.dt > 0.0)) throw std::runtime_error("coral::hull_slam: pileup and dt must be positive");
    // the second difference over 5 % of sqrt(T/g): short against a slam, and long against the steps of an elevation
    // that is interpolated
    d2_ = std::max(set_.dt, 0.05*std::sqrt(draught/9.81));
}

double hull_slam::mass(size_t k, double h) const
{
    const std::vector<double> &z = sec_[k].z, &a = ma_[k];
    if(h <= 0.0) return 0.0;
    if(h >= z.back()) return a.back();
    const size_t i = std::upper_bound(z.begin(), z.end(), h) - z.begin();
    return a[i-1] + (a[i] - a[i-1])*(h - z[i-1])/(z[i] - z[i-1]);
}

void hull_slam::exchange(const std::vector<double> &c, std::vector<double> &f) const
{
    const size_t n = f.size();
    if(n < 2) return;                                        // one section: two-dimensional
    std::vector<double> b(n), r(n);
    for(size_t i=0; i<n;)
    {
        if(!(c[i] > 0.0)) {++i; continue;}                   // dry: as it is
        // the wetted sections i .. j-1 next to each other
        size_t j = i + 1;
        while(j < n && c[j] > 0.0 && std::fabs(sec_[j].y - sec_[j-1].y) < 1.0e-6
              && std::fabs(sec_[j].x - sec_[j-1].x) < 0.75*(sec_[j].dx + sec_[j-1].dx)) ++j;
        // between two sections l^2 dq/dx, out of the end sections G q/l l^2
        auto end = [&](size_t k) {const double l = xl_*c[k]; return 1.0/(0.5*sec_[k].dx/(l*l) + 1.0/(xg_*l));};
        double left = end(i);
        for(size_t k=i; k<j; ++k)
        {
            double right;
            if(k + 1 < j)
            {
                const double l0 = xl_*c[k], l1 = xl_*c[k+1];
                right = 0.5*(l0*l0 + l1*l1)/std::fabs(sec_[k+1].x - sec_[k].x);
            }
            else right = end(k);
            const double dx = sec_[k].dx, d = 1.0 + (left + right)/dx, lo = k > i ? -left/dx : 0.0;
            const double p = k > i ? d - lo*b[k-1] : d;
            b[k] = k + 1 < j ? -right/dx/p : 0.0;
            r[k] = (f[k] - (k > i ? lo*r[k-1] : 0.0))/p;
            left = right;
        }
        for(size_t k=j; k-->i;) f[k] = r[k] - (k + 1 < j ? b[k]*f[k+1] : 0.0);
        i = j;
    }
}

std::vector<slam_section> hull_slam::sections(const std::vector<std::array<Vec3,3>> &tri, int nx, int nz)
{
    if(nx < 1 || nz < 2 || tri.empty()) throw std::runtime_error("coral::hull_slam: sections need triangles, nx >= 1, nz >= 2");
    double x0 = 1.0e300, x1 = -1.0e300;
    for(const auto &t : tri) for(const Vec3 &v : t) {x0 = std::min(x0, v(0)); x1 = std::max(x1, v(0));}
    std::vector<slam_section> out;
    const double dx = (x1 - x0)/nx;
    for(int k=0; k<nx; ++k)
    {
        slam_section q;
        q.x = x0 + (k + 0.5)*dx;
        q.dx = dx;
        // the cut of the triangles with the plane x = q.x: segments in (y, z)
        std::vector<std::array<double,4>> seg;
        double zmin = 1.0e300, zmax = -1.0e300;
        for(const auto &t : tri)
        {
            double py[2], pz[2];
            int n = 0;
            for(int i=0; i<3 && n<2; ++i)
            {
                const Vec3 &a = t[i], &b = t[(i+1)%3];
                if((a(0) - q.x)*(b(0) - q.x) > 0.0 || a(0) == b(0)) continue;
                const double f = (q.x - a(0))/(b(0) - a(0));
                py[n] = a(1) + f*(b(1) - a(1)); pz[n] = a(2) + f*(b(2) - a(2)); ++n;
            }
            if(n < 2) continue;
            seg.push_back({py[0], pz[0], py[1], pz[1]});
            zmin = std::min({zmin, pz[0], pz[1]}); zmax = std::max({zmax, pz[0], pz[1]});
        }
        if(seg.empty() || !(zmax > zmin)) continue;
        q.zk = zmin;
        double cmax = 0.0;
        for(int j=0; j<=nz; ++j)
        {
            const double zz = zmin + (zmax - zmin)*j/nz;
            for(const auto &s : seg)
            {
                const double lo = std::min(s[1], s[3]), hi = std::max(s[1], s[3]);
                if(zz < lo - 1.0e-12 || zz > hi + 1.0e-12) continue;
                // a level segment at the keel is the flat of the bottom: its breadth; elsewhere the point at this height
                if(hi - lo < 1.0e-12) cmax = std::max({cmax, std::fabs(s[0]), std::fabs(s[2])});
                else cmax = std::max(cmax, std::fabs(s[0] + (zz - s[1])/(s[3] - s[1])*(s[2] - s[0])));
            }
            q.z.push_back(zz - zmin);
            q.c.push_back(cmax);           // the widest so far
        }
        out.push_back(q);
    }
    return out;
}

void hull_slam::set_modes(const model &m, const std::vector<std::vector<double>> &uz, int coord0)
{
    nm_ = (int)uz.size();
    c0_ = coord0;
    if(nm_ == 0) return;
    if(c0_ < 0 || c0_ + nm_ > m.ncoord())
        throw std::runtime_error("coral::hull_slam: the modes need generalized coordinates of the model (a modal structure)");
    for(const auto &u : uz)
        if(u.size() != sec_.size()) throw std::runtime_error("coral::hull_slam: a mode's displacements do not match the sections");
    uz_ = uz;
}

std::vector<double> hull_slam::line_force(const model &m, double t, std::vector<double> *hh, std::vector<double> *VV,
                                          std::vector<double> *AA) const
{
    const rigid_body &b = m.body(b_);
    const size_t n = sec_.size();
    std::vector<double> f(n, 0.0), g(n, 0.0), c(n, 0.0);     // the sections': of the water they are in, of the database, half breadth
    if(hh) hh->assign(n, 0.0);
    if(VV) VV->assign(n, 0.0);
    if(AA) AA->assign(n, 0.0);
    const double U = set_.speed, d = set_.dt;
    for(size_t k=0; k<n; ++k)
    {
        const Vec3 p = b.point(s_[k]);
        double zk = p(2), wk = b.point_velocity(s_[k])(2);
        for(int q=0; q<nm_; ++q) {zk += m.cq(c0_ + q)*uz_[q][k]; wk += m.cv(c0_ + q)*uz_[q][k];}
        double eta = 0.0, deta = 0.0;
        if(w_)
        {
            const double xw = p(0) + U*t;
            eta = w_->elevation(xw, p(1), t);
            deta = (w_->elevation(xw + U*d, p(1), t + d) - w_->elevation(xw - U*d, p(1), t - d))/(2.0*d);
        }
        const double h = eta - zk, V = deta - wk;
        if(hh) (*hh)[k] = h;
        if(VV) (*VV)[k] = V;
        double fv = 0.0;
        if(V > 0.0 && h > 0.0)
        {
            double cp, dc;
            sec_[k].breadth(set_.pileup*h, cp, dc);
            fv = set_.rho*3.141592653589793*cp*dc*set_.pileup*V*V;
        }
        // the rate of V: the wave's, following the ship, less the section's acceleration
        double dV = -b.point_acceleration(s_[k])(2);
        for(int q=0; q<nm_; ++q) dV -= m.ca(c0_ + q)*uz_[q][k];
        if(w_)
        {
            const double xw = p(0) + U*t;
            dV += (w_->elevation(xw + U*d2_, p(1), t + d2_) - 2.0*eta + w_->elevation(xw - U*d2_, p(1), t - d2_))/(d2_*d2_);
        }
        if(AA) (*AA)[k] = dV;
        // the added mass over that at the draught, which the database holds; above the draught (and in the air) all of
        // the database's that is not there is taken off, below it the pull that sections in CFD show
        const double r = (h < -sec_[k].zk ? 1.0 : pull_)*set_.rho*dV;
        f[k] = fv + r*mass(k, h);
        g[k] = r*m0_[k];
        double dc;
        sec_[k].breadth(h, c[k], dc);
    }
    if(set_.exchange) {exchange(c, f); exchange(cr_, g);}
    for(size_t k=0; k<n; ++k) f[k] -= g[k];
    return f;
}

void hull_slam::eval(const model &m, double t, VecX &f) const
{
    const rigid_body &b = m.body(b_);
    const std::vector<double> q = line_force(m, t);
    for(size_t k=0; k<q.size(); ++k)
    {
        if(q[k] == 0.0) continue;
        const double F = q[k]*sec_[k].dx;
        m.add_force(f, b_, b.point(s_[k]), Vec3(0.0, 0.0, F));
        for(int j=0; j<nm_; ++j) f(m.coord_dof(c0_ + j)) += F*uz_[j][k];
    }
}

void hull_slam::channel_names(std::vector<std::string> &c) const
{
    for(const char *x : {"Fz", "My", "fmax", "n"})
        c.push_back(name_ + "_" + x);
    for(int q=0; q<nm_; ++q) c.push_back(name_ + "_Q" + std::to_string(q + 1));
}

void hull_slam::channel_values(const model &m, double t, std::vector<double> &v) const
{
    const rigid_body &b = m.body(b_);
    const std::vector<double> q = line_force(m, t);
    double Fz = 0.0, My = 0.0, fmax = 0.0;
    int n = 0;
    VecX Q = VecX::Zero(nm_);
    for(size_t k=0; k<q.size(); ++k)
    {
        if(q[k] == 0.0) continue;
        const double F = q[k]*sec_[k].dx;
        Fz += F;
        My += -(b.point(s_[k])(0) - b.x(0))*F;      // about the centre of gravity, (r x F)_y
        fmax = std::max(fmax, q[k]);
        if(q[k] > 0.0) ++n;
        for(int j=0; j<nm_; ++j) Q(j) += F*uz_[j][k];
    }
    v.push_back(Fz); v.push_back(My); v.push_back(fmax); v.push_back((double)n);
    for(int j=0; j<nm_; ++j) v.push_back(Q(j));
}

}
