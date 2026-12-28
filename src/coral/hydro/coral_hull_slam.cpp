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
        contact(q);
        cr_.push_back(c);
        beam_ = std::max(beam_, c);
        draught = std::max(draught, -q.zk);
    }
    if(set_.pileup < 0.0 || !(set_.dt > 0.0)) throw std::runtime_error("coral::hull_slam: pileup must not be negative, dt must be positive");
    // the second difference over 5 % of sqrt(T/g): short against a slam, and long against the steps of an elevation
    // that is interpolated
    d2_ = std::max(set_.dt, 0.05*std::sqrt(draught/9.81));
}

void hull_slam::contact(const slam_section &q)
{
    // for the water at the height z on the section, piled up beside it: the submergence h in the undisturbed water,
    // h = 2/pi int_0^pi/2 b(c sin a) da, b(y) the height of the section's bottom at the half breadth y (Wagner's condition)
    const size_t n = q.z.size();
    const int na = 200;
    std::vector<double> h(n, 0.0), kf(n, 1.0), S(n, 0.0);
    // the similarity solution of wedges (Zhao & Faltinsen 1993), over Wagner's: deadrise [deg], F/(rho V^3 t)
    static const double zf[8][2] = {{4.0, 1503.638}, {7.5, 399.816}, {10.0, 213.980}, {15.0, 85.522}, {20.0, 42.485}, {25.0, 23.657},
                                    {30.0, 14.139}, {40.0, 5.477}};
    auto bottom = [&](double y)
    {
        if(y <= q.c.front()) return 0.0;
        const size_t i = std::lower_bound(q.c.begin(), q.c.end(), y) - q.c.begin();     // c[i-1] < y <= c[i]
        return i < n ? q.z[i-1] + (y - q.c[i-1])/(q.c[i] - q.c[i-1])*(q.z[i] - q.z[i-1]) : q.z.back();
    };
    for(size_t i=1; i<n; ++i)
    {
        S[i] = S[i-1] + (q.c[i] + q.c[i-1])*(q.z[i] - q.z[i-1]);
        double mean = 0.0;
        for(int k=0; k<na; ++k) mean += bottom(q.c[i]*std::sin((k + 0.5)*0.5*M_PI/na))/na;
        const double rise = std::max(0.0, bottom(q.c[i]) - mean);
        h[i] = std::max(h[i-1] + 1.0e-9*q.z.back(), q.z[i] - rise);
        // the wedge that has the same pile-up at this breadth
        const double beta = std::atan2(rise, q.c[i]*(1.0 - 2.0/M_PI))*180.0/M_PI;
        double b0 = 0.0, k0 = 1.0, b1 = 90.0, k1 = 0.0;
        for(const auto &w : zf)
        {
            const double tb = std::tan(w[0]*M_PI/180.0), k = w[1]*tb*tb*4.0/(M_PI*M_PI*M_PI);
            if(w[0] <= beta) {b0 = w[0]; k0 = k;}
            else {b1 = w[0]; k1 = k; break;}
        }
        kf[i] = q.c[i] > 0.0 ? k0 + (k1 - k0)*(beta - b0)/(b1 - b0) : 0.0;
    }
    kf[0] = kf[1];
    hc_.push_back(h); kf_.push_back(kf); S_.push_back(S);
}

double hull_slam::table(const std::vector<double> &x, const std::vector<double> &y, double a)
{
    if(a <= x.front()) return y.front();
    if(a >= x.back()) return y.back();
    const size_t i = std::upper_bound(x.begin(), x.end(), a) - x.begin();
    return y[i-1] + (y[i] - y[i-1])*(a - x[i-1])/(x[i] - x[i-1]);
}

double hull_slam::mass(size_t k, double h) const
{
    return h > 0.0 ? table(sec_[k].z, ma_[k], h) : 0.0;
}

double hull_slam::mean_draught(size_t k, double h) const
{
    // the area in the water over its breadth
    double c, dc;
    h = std::min(h, sec_[k].z.back());
    sec_[k].breadth(h, c, dc);
    return c > 0.0 ? table(sec_[k].z, S_[k], h)/(2.0*c) : 0.0;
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
        while(j < n && c[j] > 0.0 && next(j-1)) ++j;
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

bool hull_slam::next(size_t k) const
{
    return k + 1 < sec_.size() && std::fabs(sec_[k+1].y - sec_[k].y) < 1.0e-6
           && std::fabs(sec_[k+1].x - sec_[k].x) < 0.75*(sec_[k+1].dx + sec_[k].dx);
}

void hull_slam::slope(const std::vector<double> &h, std::vector<double> &s) const
{
    // of the hull against the water, towards the next section: the submergence of its base line, the keels taken off
    const size_t n = sec_.size();
    s.assign(n, 0.0);
    for(size_t k=0; k<n; ++k)
    {
        const size_t a = k > 0 && next(k-1) ? k - 1 : k, b = next(k) ? k + 1 : k;
        if(a != b) s[k] = (h[b] + sec_[b].zk - h[a] - sec_[a].zk)/std::fabs(sec_[b].x - sec_[a].x);
    }
}

void hull_slam::rise(const std::vector<double> &h, const std::vector<double> &V, std::vector<double> &z) const
{
    const int n = (int)sec_.size();
    z.assign(n, 0.0);
    if(!(beam_ > 0.0)) return;
    std::vector<double> s, c(n, 0.0);
    slope(h, s);
    double dc;
    for(int k=0; k<n; ++k) sec_[k].breadth(h[k], c[k], dc);
    for(int i=0; i<n;)
    {
        if(!(h[i] > 0.0)) {++i; continue;}
        int j = i;
        while(next(j) && h[j+1] > 0.0) ++j;                  // the wetted sections i .. j
        for(int o : {-1, 1})                                 // its two fronts, o: outwards
        {
            const int e = o < 0 ? i : j;
            const double S = -o*s[e];                        // the hull comes down on the water ahead: deeper behind the front
            if(!(S > 1.0e-3)) continue;
            // the front, a outwards of the end section: where the bottom meets the water at rest, off the end of the hull as if it went on
            double a = h[e]/S, Vf = V[e];
            if(o < 0 ? e > 0 && next(e-1) : next(e))
            {
                const double q = h[e]/(h[e] - h[e+o]);
                a = q*std::fabs(sec_[e+o].x - sec_[e].x);
                Vf += q*(V[e+o] - V[e]);
            }
            if(!(Vf > 0.0)) continue;
            // the mean breadth over half the beam of the hull behind it
            double B = 0.0;
            for(int k=e; k>=i && k<=j; k-=o)
            {
                const double u = a + std::fabs(sec_[k].x - sec_[e].x), d = 0.5*sec_[k].dx;
                B += 2.0*c[k]*std::max(0.0, std::min(u + d, beam_) - std::max(u - d, 0.0))/beam_;
            }
            if(!(B > 0.0)) continue;
            const double r0 = wr_*B*S, r = r0*(1.0 - std::exp(-Vf*Vf/(2.0*9.81*r0)));      // no higher than its speed carries it
            // all of it ahead of the front, less and less over the breadth behind it
            z[e] += r*std::exp(-a/B);
            for(int k=e-o; k>=i && k<=j; k-=o) z[k] += r*std::exp(-(a + std::fabs(sec_[k].x - sec_[e].x))/B);
            for(int k=e; o < 0 ? k > 0 && next(k-1) : next(k);) {k += o; z[k] += r;}
        }
        i = j + 1;
    }
}

void hull_slam::level(const std::vector<double> &h, const std::vector<double> &V, std::vector<double> &z) const
{
    const size_t n = sec_.size();
    std::vector<double> ah(n, 0.0);
    if(set_.exchange) rise(h, V, ah);
    z = h;
    for(size_t k=0; k<n; ++k)
    {
        double r = h[k] > 0.0 ? std::max(0.0, table(hc_[k], sec_[k].z, h[k]) - h[k]) : 0.0;
        if(r > 0.0) r = V[k] > 0.0 ? r*(1.0 - std::exp(-V[k]*V[k]/(2.0*9.81*r))) : 0.0;
        z[k] += std::max(r, ah[k]);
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
    std::vector<double> h(n, 0.0), V(n, 0.0), dV(n, 0.0), ur(n, 0.0), dw(n, 0.0);
    const double U = set_.speed, d = set_.dt;
    const Vec3 ax = b.R.col(0);
    for(size_t k=0; k<n; ++k)
    {
        const Vec3 p = b.point(s_[k]);
        double zk = p(2), wk = b.point_velocity(s_[k])(2);
        for(int q=0; q<nm_; ++q) {zk += m.cq(c0_ + q)*uz_[q][k]; wk += m.cv(c0_ + q)*uz_[q][k];}
        // the rate of V: the wave's, following the ship, less the section's acceleration
        dV[k] = -b.point_acceleration(s_[k])(2);
        for(int q=0; q<nm_; ++q) dV[k] -= m.ca(c0_ + q)*uz_[q][k];
        double eta = 0.0, deta = 0.0;
        if(w_)
        {
            const double xw = p(0) + U*t;
            eta = w_->elevation(xw, p(1), t);
            deta = (w_->elevation(xw + U*d, p(1), t + d) - w_->elevation(xw - U*d, p(1), t - d))/(2.0*d);
            dV[k] += (w_->elevation(xw + U*d2_, p(1), t + d2_) - 2.0*eta + w_->elevation(xw - U*d2_, p(1), t - d2_))/(d2_*d2_);
            // the water's velocity at the surface, and its acceleration at the mean draught of the section as it is in
            // the water (the depth below the surface) over that at rest
            Vec3 u, du, u0, du0;
            double pr;
            w_->kinematics(Vec3(xw, p(1), -mean_draught(k, eta - zk)), t, u, du, pr);
            w_->kinematics(Vec3(xw, p(1), -mean_draught(k, -sec_[k].zk)), t, u0, du0, pr);
            dw[k] = du(2) - du0(2);
            w_->kinematics(Vec3(xw, p(1), 0.0), t, u, du, pr);
            ur[k] = u.dot(ax);
        }
        ur[k] -= (Vec3(U, 0.0, 0.0) + b.point_velocity(s_[k])).dot(ax);      // along the hull, against it
        h[k] = eta - zk;
        V[k] = deta - wk;
    }
    // V on the slab of water that runs along the hull, D/Dt = d/dt + ur d/dx: the trim of the hull against the water
    std::vector<double> s;
    slope(h, s);
    for(size_t k=0; k<n; ++k) V[k] += ur[k]*(sec_[next(k) ? k + 1 : k].x >= sec_[k > 0 && next(k-1) ? k - 1 : k].x ? s[k] : -s[k]);
    if(hh) *hh = h;
    if(VV) *VV = V;
    if(AA) *AA = dV;
    std::vector<double> z(n), z0, z1;
    if(!(set_.pileup > 0.0))
    {
        // the height of the water on the sections and, by its rate, the force
        std::vector<double> a(n);
        level(h, V, z);
        for(size_t k=0; k<n; ++k) a[k] = h[k] - d2_*V[k];
        level(a, V, z0);
        for(size_t k=0; k<n; ++k) a[k] = h[k] + d2_*V[k];
        level(a, V, z1);
    }
    for(size_t k=0; k<n; ++k)
    {
        double dc;
        if(set_.pileup > 0.0)
        {
            if(V[k] > 0.0 && h[k] > 0.0)
            {
                double cp;
                sec_[k].breadth(set_.pileup*h[k], cp, dc);
                f[k] = set_.rho*M_PI*cp*dc*set_.pileup*V[k]*V[k];
            }
            z[k] = h[k];
        }
        else if(z[k] > 0.0)
        {
            // a section stands for the hull over dx, on which the water goes from z - e to z + e
            const std::vector<double> &zs = sec_[k].z;
            const double e = std::max(0.5*std::fabs(s[k])*sec_[k].dx, 1.0e-6*zs.back());
            const double c1 = table(zs, sec_[k].c, z[k] + e), c0 = table(zs, sec_[k].c, z[k] - e);
            if(V[k] > 0.0) f[k] = set_.rho*table(zs, kf_[k], z[k])*0.5*M_PI*(c1*c1 - c0*c0)/(2.0*e)*V[k]*std::max(0.0, z1[k] - z0[k])/(2.0*d2_);
            // and the weight of the water that is piled up beside it
            f[k] += set_.rho*9.81*(table(zs, S_[k], z[k]) - table(zs, S_[k], std::min(h[k], z[k])));
        }
        // the added mass over that at the draught, which the database holds; above the draught (and in the air) all of
        // the database's that is not there is taken off, below it the pull that sections in CFD show
        const double r = (h[k] < -sec_[k].zk ? 1.0 : pull_)*set_.rho*dV[k];
        f[k] += r*mass(k, h[k]);
        g[k] = r*m0_[k] - set_.rho*m0_[k]*dw[k];             // and the waves' acceleration where the section is
        sec_[k].breadth(z[k], c[k], dc);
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
        m.add_force(f, b_, b.point(s_[k]), F*b.R.col(2));          // across the hull, turning with it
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
        Fz += F*b.R(2,2);
        My += (b.point(s_[k]) - b.x).cross(F*b.R.col(2))(1);     // about the centre of gravity
        fmax = std::max(fmax, q[k]);
        if(q[k] > 0.0) ++n;
        for(int j=0; j<nm_; ++j) Q(j) += F*uz_[j][k];
    }
    v.push_back(Fz); v.push_back(My); v.push_back(fmax); v.push_back((double)n);
    for(int j=0; j<nm_; ++j) v.push_back(Q(j));
}

}
