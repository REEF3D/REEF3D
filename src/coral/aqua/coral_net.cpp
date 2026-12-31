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

#include"coral/aqua/coral_net.h"
#include"coral/aqua/coral_net_blocks.h"
#include"coral/aqua/coral_net_shield.h"
#include"coral/aqua/coral_biofouling.h"
#include"coral/core/coral_model.h"
#include<algorithm>
#include<cmath>

namespace coral
{

// ---- state

Vec3 net_system::position(const model &m, int i) const
{
    const node_t &n = node_[i];
    if(n.body >= 0) return m.body(n.body).point(n.s);
    if(n.body == -1 || n.c < 0) return n.x0;
    return n.x0 + m.cq.segment<3>(n.c);
}

std::vector<int> net_system::part_panels(int k) const
{
    std::vector<int> v;
    for(int i=part_[k].p0; i<part_[k].p1; ++i) v.push_back(i);
    return v;
}

Vec3 net_system::velocity(const model &m, int i) const
{
    const node_t &n = node_[i];
    if(n.body >= 0) return m.body(n.body).point_velocity(n.s);
    if(n.body == -1 || n.c < 0) return n.v0;
    return m.cv.segment<3>(n.c);
}

void net_system::state(const model &m) const
{
    const size_t n = node_.size();
    x_.resize(n);
    v_.resize(n);
    a_.resize(n);
    for(size_t i=0; i<n; ++i)
    {
        const node_t &q = node_[i];
        x_[i] = position(m, (int)i);
        v_[i] = velocity(m, (int)i);
        if(q.body >= 0) a_[i] = m.body(q.body).point_acceleration(q.s);
        else if(q.c >= 0) a_[i] = m.ca.segment<3>(q.c);
        else a_[i].setZero();
    }
}

// ---- water

double net_system::wet(double eta, double z, double h) const
{
    const double s = std::clamp(0.5 + 0.5*(eta - z)/h, 0.0, 1.0);
    return s*s*(3.0 - 2.0*s);
}

Vec3 net_system::current_at(double z, double t) const
{
    Vec3 u = current_;
    if(!cz_.empty())
    {
        if(z <= cz_.front()) u += cu_.front();
        else if(z >= cz_.back()) u += cu_.back();
        else
        {
            const size_t k = std::upper_bound(cz_.begin(), cz_.end(), z) - cz_.begin();
            const double s = (z - cz_[k-1])/(cz_[k] - cz_[k-1]);
            u += (1.0 - s)*cu_[k-1] + s*cu_[k];
        }
    }
    if(ramp_ > 0.0 && t < ramp_)
        u *= 0.5*(1.0 - std::cos(M_PI*std::max(t, 0.0)/ramp_));
    if(live_) u += *live_;
    return u;
}

void net_system::panel_points(int k, const std::vector<Vec3> &x, std::vector<Vec3> &p) const
{
    // ns^2 points of equal shares: the centres of the cells of a quad in its bilinear coordinates, of the equal
    // triangles of a triangle
    const panel_t &q = panel_[k];
    if(q.np==4)
    {
        for(int j=0; j<ns_; ++j)
            for(int i=0; i<ns_; ++i)
            {
                const double a = (i + 0.5)/ns_, b = (j + 0.5)/ns_;
                p.push_back((1.0-a)*(1.0-b)*x[q.n[0]] + a*(1.0-b)*x[q.n[1]] + a*b*x[q.n[2]] + (1.0-a)*b*x[q.n[3]]);
            }
        return;
    }
    const Vec3 &x0 = x[q.n[0]], d1 = x[q.n[1]] - x0, d2 = x[q.n[2]] - x0;
    for(int j=0; j<ns_; ++j)
        for(int i=0; i<ns_-j; ++i)
        {
            p.push_back(x0 + ((i + 1.0/3.0)*d1 + (j + 1.0/3.0)*d2)/ns_);
            if(i < ns_-j-1)
                p.push_back(x0 + ((i + 2.0/3.0)*d1 + (j + 2.0/3.0)*d2)/ns_);
        }
}

void net_system::kinematics_points(const model&, const void *source, std::vector<Vec3> &pts) const
{
    if(!waves_ || waves_.get() != source)
        return;
    for(int k=0; k<(int)panel_.size(); ++k) panel_points(k, xc_, pts);
    for(int b : rope_) pts.push_back(0.5*(xc_[bar_[b].a] + xc_[bar_[b].b]));
    for(const cloth_t &c : cloth_) pts.push_back((xc_[c.n[0]] + xc_[c.n[1]] + xc_[c.n[2]])/3.0);
    for(int i : own_) pts.push_back(xc_[i]);
}

const net_system::water_t &net_system::water(double t) const
{
    water_t &w = w_;
    if(w.gen==gen_ && w.t==t)
        return w;
    w.gen = gen_;
    w.t = t;
    // all points at once, in the order of kinematics_points
    std::vector<Vec3> all;
    for(int k=0; k<(int)panel_.size(); ++k) panel_points(k, xc_, all);
    for(int b : rope_) all.push_back(0.5*(xc_[bar_[b].a] + xc_[bar_[b].b]));
    for(const cloth_t &c : cloth_) all.push_back((xc_[c.n[0]] + xc_[c.n[1]] + xc_[c.n[2]])/3.0);
    for(int i : own_) all.push_back(xc_[i]);
    std::vector<Vec3> wu(all.size(), Vec3::Zero()), wa(all.size(), Vec3::Zero());
    std::vector<double> wp(all.size(), 0.0), we(all.size(), 0.0);
    if(waves_) waves_->sample(this, 0, all.data(), (int)all.size(), t, wu.data(), wa.data(), wp.data(), we.data());
    int q = 0;                         // the next point
    double pr = 0.0;                   // dynamic pressure over rho at the point last asked for
    auto at = [&](Vec3 &u, Vec3 &a, double &eta)
    {
        u = wu[q];
        a = wa[q];
        eta = we[q];
        pr = wp[q++];
    };
    const size_t np = panel_.size();
    w.up.resize(np); w.ap.resize(np); w.ep.resize(np);
    std::vector<Vec3> pts;
    for(size_t k=0; k<np; ++k)
    {
        pts.clear();
        panel_points((int)k, xc_, pts);
        Vec3 us = Vec3::Zero(), as = Vec3::Zero(), uu, aa, cs = Vec3::Zero();
        double es = 0.0, e;
        for(const Vec3 &p : pts)
        {
            at(uu, aa, e);
            us += uu;
            as += aa;
            es += e;
            cs += current_at(p(2), t);
        }
        const double f = 1.0/pts.size();
        // the wake of the panels upstream acts on the current
        w.up[k] = f*(us + (k < sh_.size() ? sh_[k] : 1.0)*(k < bl_.size() ? bl_[k] : 1.0)*cs);
        w.ap[k] = f*as;
        w.ep[k] = f*es;
    }
    w.ur.resize(rope_.size()); w.ar.resize(rope_.size()); w.er.resize(rope_.size());
    for(size_t k=0; k<rope_.size(); ++k)
    {
        const Vec3 p = 0.5*(xc_[bar_[rope_[k]].a] + xc_[bar_[rope_[k]].b]);
        at(w.ur[k], w.ar[k], w.er[k]);
        w.ur[k] += current_at(p(2), t);
    }
    w.uc.resize(cloth_.size()); w.ac.resize(cloth_.size()); w.ec.resize(cloth_.size());
    w.pc.resize(cloth_.size());
    for(size_t k=0; k<cloth_.size(); ++k)
    {
        const Vec3 p = (xc_[cloth_[k].n[0]] + xc_[cloth_[k].n[1]] + xc_[cloth_[k].n[2]])/3.0;
        at(w.uc[k], w.ac[k], w.ec[k]);
        // outside pressure: the dynamic pressure of the waves on the hydrostatic one below z = 0; a source without one: the
        // hydrostatic pressure under the free surface
        w.pc[k] = pr != 0.0 ? pr/g_ : w.ec[k];
        w.uc[k] += current_at(p(2), t);
    }
    w.un.resize(own_.size()); w.an.resize(own_.size()); w.en.resize(own_.size());
    for(size_t k=0; k<own_.size(); ++k)
    {
        at(w.un[k], w.an[k], w.en[k]);
        w.un[k] += current_at(xc_[own_[k]](2), t);
    }
    if(wind_)
    {
        w.wp.resize(np);
        for(size_t k=0; k<np; ++k)
        {
            Vec3 c = Vec3::Zero();
            for(int i=0; i<panel_[k].np; ++i) c += xc_[panel_[k].n[i]]/panel_[k].np;
            c(2) = std::max(c(2) - w.ep[k], 0.05);         // the height over the water
            w.wp[k] = wind_->velocity(c, t);
        }
        w.wr.resize(rope_.size());
        for(size_t k=0; k<rope_.size(); ++k)
        {
            Vec3 c = 0.5*(xc_[bar_[rope_[k]].a] + xc_[bar_[rope_[k]].b]);
            c(2) = std::max(c(2) - w.er[k], 0.05);
            w.wr[k] = wind_->velocity(c, t);
        }
    }
    // the free surface and the fluid's acceleration at the nodes: the mean of the panels, ropes and cloths beside them
    w.eta.assign(node_.size(), 0.0);
    w.acc.assign(node_.size(), Vec3::Zero());
    for(size_t i=0; i<node_.size(); ++i)
    {
        if(near_[i].empty()) continue;
        for(const auto &r : near_[i])
        {
            const int j = r.second;
            switch(r.first)
            {
                case 0: w.eta[i] += w.ep[j]; w.acc[i] += w.ap[j]; break;
                case 1: w.eta[i] += w.er[j]; w.acc[i] += w.ar[j]; break;
                case 2: w.eta[i] += w.ec[j]; w.acc[i] += w.ac[j]; break;
                default: w.eta[i] += w.en[j]; w.acc[i] += w.an[j]; break;
            }
        }
        w.eta[i] /= (double)near_[i].size();
        w.acc[i] /= (double)near_[i].size();
    }
    w.bed.assign(node_.size(), -1.0e30);
    if(bed_)
        for(size_t i=0; i<node_.size(); ++i) w.bed[i] = bed_->z(xc_[i](0), xc_[i](1));
    if(fluid_bed_ && waves_)
    {
        // the bed of the resolved fluid at the own nodes (weights, the bottom of the pen)
        const int q0 = q - (int)own_.size();
        for(size_t k=0; k<own_.size(); ++k)
        {
            const double z = waves_->bed_at(this, q0 + (int)k, xc_[own_[k]]);
            if(std::isfinite(z)) w.bed[own_[k]] = z;
        }
    }
    return w;
}

// ---- forces

double net_system::tension(const bar_t &b, double q, double *dT) const
{
    if(dT) *dT = 0.0;
    if(b.broken)
        return 0.0;
    double s = q, ds = 1.0;
    if(!b.compression)
    {
        constexpr double band = 1.0e-4;
        if(q <= 0.0) return 0.0;
        if(q < band)
        {
            s = 0.5*q*q/band;
            ds = q/band;
        }
        else
            s = q - 0.5*band;
    }
    // a line that softens (k2 < 0) holds the largest force of its parabola beyond it
    if(b.k2 < 0.0 && s > -0.5/b.k2) return -0.25*b.EA/b.k2;
    if(dT) *dT = b.EA*ds*(1.0 + 2.0*b.k2*s);
    return b.EA*s*(1.0 + b.k2*s);
}

void net_system::bar_forces(net_blocks *K, net_blocks *C) const
{
    for(const bar_t &b : bar_)
    {
        if(b.EA <= 0.0 || b.broken) continue;
        const Vec3 d = x_[b.b] - x_[b.a], w = v_[b.b] - v_[b.a];
        const double L = d.norm();
        if(L < 1.0e-12) continue;
        const Vec3 n = d/L;
        const double q = (L - b.L0)/b.L0 + b.beta*n.dot(w)/b.L0;
        double dT;
        const double T = tension(b, q, (K || C) ? &dT : nullptr);
        F_[b.a] += T*n;
        F_[b.b] -= T*n;
        if(!K && !C) continue;
        if(dT == 0.0 && T == 0.0)
        {
            // the entries of a slack bar stay in the pattern of the matrix (its symbolic analysis is kept)
            if(K) K->add_pair(b.a, b.b, Mat3::Zero());
            if(C) C->add_pair(b.a, b.b, Mat3::Zero());
            continue;
        }
        const Mat3 P = (Mat3::Identity() - n*n.transpose())/L;
        if(K)
        {
            const Vec3 dq = n/b.L0 + (b.beta/b.L0)*(P*w);
            K->add_pair(b.a, b.b, dT*n*dq.transpose() + T*P);
        }
        if(C) C->add_pair(b.a, b.b, (dT*b.beta/b.L0)*(n*n.transpose()));
    }
}

void net_system::bend_forces(net_blocks *K) const
{
    // -dE/dd1 and -dE/dd2 of E = k (1 - t1.t2) for the segments d1 = b - a, d2 = c - b with the directions t1, t2
    auto force = [](double k, const Vec3 &d1, const Vec3 &d2, Vec3 &g1, Vec3 &g2)
    {
        const double L1 = d1.norm(), L2 = d2.norm();
        const Vec3 t1 = d1/L1, t2 = d2/L2;
        const double c = t1.dot(t2);
        g1 = k/L1*(t2 - c*t1);
        g2 = k/L2*(t1 - c*t2);
    };
    for(const bend_t &q : bend_)
    {
        const Vec3 d1 = x_[q.b] - x_[q.a], d2 = x_[q.c] - x_[q.b];
        if(d1.norm() < 1.0e-12 || d2.norm() < 1.0e-12) continue;
        Vec3 g1, g2;
        force(q.k, d1, d2, g1, g2);
        F_[q.a] -= g1;
        F_[q.b] += g1 - g2;
        F_[q.c] += g2;
        if(!K) continue;
        Mat3 G[2][2];                  // dg_i/dd_j
        const double h = 1.0e-6*(d1.norm() + d2.norm());
        for(int j=0; j<2; ++j)
            for(int e=0; e<3; ++e)
            {
                const Vec3 u = h*Vec3::Unit(e);
                Vec3 p1, p2, m1, m2;
                force(q.k, j==0 ? Vec3(d1 + u) : d1, j==1 ? Vec3(d2 + u) : d2, p1, p2);
                force(q.k, j==0 ? Vec3(d1 - u) : d1, j==1 ? Vec3(d2 - u) : d2, m1, m2);
                G[0][j].col(e) = (p1 - m1)/(2.0*h);
                G[1][j].col(e) = (p2 - m2)/(2.0*h);
            }
        const int n[3] = {q.a, q.b, q.c};
        const double w[3][2] = {{-1.0, 0.0}, {1.0, -1.0}, {0.0, 1.0}};       // F_n = sum w g_i; dd_j = sum w dx_n
        for(int r=0; r<3; ++r)
            for(int s=0; s<3; ++s)
            {
                Mat3 B = Mat3::Zero();
                for(int i=0; i<2; ++i) for(int j=0; j<2; ++j) B += w[r][i]*w[s][j]*G[i][j];
                K->add(n[r], n[s], B);
            }
    }
}

// the screen of a panel with its present solidity and twine
screen_props net_system::panel_screen(int k) const
{
    screen_props s = nprop_[panel_[k].prop].screen;
    s.Sn = Sn_[k];
    s.d = df_[k];
    s.Cd_scale *= part_[panel_[k].part].drag;
    return s;
}

// the undisturbed current with the force of the velocity u past a panel, for coefficients that are measured against the
// undisturbed current: the mean flow is slowed down by the net, which these coefficients hold, the orbital motion and the
// net's own motion in waves are not (block_current)
Vec3 net_system::towed_velocity(int k, const Vec3 &u) const
{
    if(k >= (int)gain_.size() || gain_[k] == 0.0) return u;
    const double *q = &mean_[5*k];
    return u + gain_[k]*(u - Vec3(q[1], q[2], q[3])/q[4]);
}

void net_system::panel_forces(const water_t &w, net_blocks *K, net_blocks *C, bool react) const
{
    cd_.resize(panel_.size());
    for(size_t k=0; k<panel_.size(); ++k)
    {
        const panel_t &p = panel_[k];
        if(cover_[k])
        {
            cd_[k] = 2.0;              // behind fabric: the wake factor of the panels downstream falls to 0.08
            continue;
        }
        const int n[4] = {p.n[0], p.n[1], p.n[2], p.np==4 ? p.n[3] : p.n[0]};
        const double wq = 1.0/p.np, wt[4] = {wq, wq, wq, p.np==4 ? wq : 0.0};
        const Vec3 d02 = x_[n[2]] - x_[n[0]], d13 = x_[n[3]] - x_[n[1]];
        const Vec3 a = 0.5*d02.cross(d13);
        Vec3 u = w.up[k];
        double zc = 0.0, z0 = 1.0e300, z1 = -1.0e300;
        for(int i=0; i<p.np; ++i)
        {
            u -= wq*v_[n[i]];
            const double z = x_[n[i]](2);
            zc += wq*z;
            z0 = std::min(z0, z);
            z1 = std::max(z1, z);
        }
        const double f = wet(w.ep[k], zc, std::max(0.5*(z1 - z0), 1.0e-3 + 0.05*std::sqrt(p.A0)));
        const screen_props s = panel_screen((int)k);
        const bool air = wind_ && f < 1.0;
        if(f <= 0.0 && !air && !K && !C)
        {
            cd_[k] = 0.0;
            continue;
        }
        Mat3 Fu = Mat3::Zero(), Fa = Mat3::Zero();
        const Vec3 ut = towed_velocity((int)k, u);
        Vec3 F = f*((K || C) ? screen_force(s, rho_, nu, a, p.A0, ut, two_way_, Fu, Fa)
                             : screen_force(s, rho_, nu, a, p.A0, ut, two_way_, &cd_[k]));
        if(k < gain_.size()) Fu *= 1.0 + gain_[k];
        if(f <= 0.0 && !K && !C) cd_[k] = 0.0;
        if(react) react_[k] += F;
        if(K || C) {Fu *= f; Fa *= f;}
        if(air)
        {
            // the part above the water in the wind (kinematic viscosity of air 1.48e-5 m^2/s)
            const Vec3 ua = u - w.up[k] + w.wp[k];
            Mat3 Gu, Ga;
            const Vec3 A = (1.0 - f)*((K || C) ? screen_force(s, rho_a_, 1.48e-5, a, p.A0, ua, false, Gu, Ga)
                                               : screen_force(s, rho_a_, 1.48e-5, a, p.A0, ua, false));
            F += A;
            Fw_ += A;
            if(K || C) {Fu += (1.0 - f)*Gu; Fa += (1.0 - f)*Ga;}
        }
        for(int i=0; i<p.np; ++i) F_[n[i]] += wq*F;
        if(K)
        {
            const Mat3 A13 = 0.5*Fa*skew(d13), A02 = 0.5*Fa*skew(d02);
            for(int i=0; i<p.np; ++i)
            {
                K->add(n[i], n[0], wq*A13);
                K->add(n[i], n[2], -wq*A13);
                K->add(n[i], n[3], wq*A02);
                K->add(n[i], n[1], -wq*A02);
            }
        }
        if(C)
            for(int i=0; i<p.np; ++i)
                for(int j=0; j<p.np; ++j)
                    C->add(n[i], n[j], -wt[i]*wt[j]*Fu);
    }
}

void net_system::rope_forces(const water_t &w, net_blocks *K, net_blocks *C, bool react) const
{
    for(size_t r=0; r<rope_.size(); ++r)
    {
        const bar_t &b = bar_[rope_[r]];
        const Vec3 d = x_[b.b] - x_[b.a];
        const Vec3 vb = 0.5*(v_[b.a] + v_[b.b]);
        const Vec3 u = w.ur[r] - vb;
        const double z = 0.5*(x_[b.a](2) + x_[b.b](2));
        const double f = wet(w.er[r], z, std::max(0.5*std::fabs(d(2)), 0.5*b.D + 1.0e-3));
        // the part above the water in the wind
        if(wind_ && f < 1.0 && d.norm() > 1.0e-12)
        {
            const Vec3 e = d.normalized(), ua = w.wr[r] - vb, un = ua - ua.dot(e)*e;
            const double k = 0.5*rho_a_*b.D*d.norm()*(1.0 - f)*b.Cdn, n = un.norm();
            const Vec3 A = (k*n)*un;
            Fw_ += A;
            for(int i : {b.a, b.b}) F_[i] += 0.5*A;
            if(C && n > 1.0e-12)
            {
                const Mat3 G = -0.25*k*(n*(Mat3::Identity() - e*e.transpose()) + un*un.transpose()/n);
                for(int i : {b.a, b.b}) {C->add(i, b.a, G); C->add(i, b.b, G);}
            }
        }
        // the drag on the length d in the relative velocity u: normal and tangential
        auto drag = [&](const Vec3 &uu, const Vec3 &dd)
        {
            const double L = dd.norm();
            if(L < 1.0e-12) return Vec3(Vec3::Zero());
            const Vec3 e = dd/L, ut = uu.dot(e)*e, un = uu - ut;
            return Vec3(0.5*rho_*b.D*L*f*(b.Cdn*un.norm()*un + M_PI*b.Cdt*ut.norm()*ut));
        };
        const Vec3 F = drag(u, d);
        F_[b.a] += 0.5*F;
        F_[b.b] += 0.5*F;
        if(react) react_[panel_.size() + r] += F;
        if(!K && !C) continue;
        Mat3 Fu = Mat3::Zero(), Fd = Mat3::Zero();
        const double L = d.norm();
        if(L > 1.0e-12)
        {
            const Vec3 e = d/L, un = u - u.dot(e)*e;
            const double s = u.dot(e), n = un.norm(), q = 0.5*rho_*b.D*L*f, ct = M_PI*b.Cdt;
            const Mat3 P = Mat3::Identity() - e*e.transpose();
            Mat3 N = n*Mat3::Identity();
            if(n > 1.0e-12) N += un*un.transpose()/n;
            Fu = q*(b.Cdn*N*P + 2.0*ct*std::fabs(s)*e*e.transpose());
            Fd = F*e.transpose()/L
               + (q/L)*(ct*(2.0*std::fabs(s)*e*u.transpose() + s*std::fabs(s)*Mat3::Identity())
                        - b.Cdn*N*(e*u.transpose() + s*Mat3::Identity()))*P;
        }
        for(int i : {b.a, b.b})
        {
            if(K) {K->add(i, b.b, 0.5*Fd); K->add(i, b.a, -0.5*Fd);}
            if(C) {C->add(i, b.a, -0.25*Fu); C->add(i, b.b, -0.25*Fu);}
        }
    }
}

void net_system::node_forces(const water_t &w, net_blocks *K, net_blocks *C, net_blocks *M, bool inertia, bool react) const
{
    for(size_t i=0; i<node_.size(); ++i)
    {
        const node_t &n = node_[i];
        if(n.m <= 0.0 && n.V <= 0.0) continue;
        const double f = wet(w.eta[i], x_[i](2), n.h);
        F_[i](2) += g_*(rho_*n.V*f - n.m);
        F_[i] += rho_*(n.V + n.VCa)*f*w.acc[i];
        const double ma = n.m + rho_*n.VCa*f;
        if(inertia) F_[i] -= ma*a_[i];
        if(K && n.V > 0.0)
        {
            const double s = std::clamp(0.5 + 0.5*(w.eta[i] - x_[i](2))/n.h, 0.0, 1.0);
            Mat3 B = Mat3::Zero();
            B(2,2) = -g_*rho_*n.V*6.0*s*(1.0 - s)*0.5/n.h;
            K->add((int)i, (int)i, B);
        }
        if(M) M->add((int)i, (int)i, -ma*Mat3::Identity());
    }
    for(size_t k=0; k<own_.size(); ++k)
    {
        const int i = own_[k];
        const node_t &n = node_[i];
        if(n.CdA <= 0.0) continue;
        const double f = 0.5*rho_*n.CdA*wet(w.en[k], x_[i](2), n.h);
        const Vec3 u = w.un[k] - v_[i];
        const double um = u.norm();
        F_[i] += f*um*u;
        if(react) react_[panel_.size() + rope_.size() + cloth_.size() + k] += f*um*u;
        if(C) C->add(i, i, um > 1.0e-12 ? Mat3(-f*(um*Mat3::Identity() + u*u.transpose()/um)) : Mat3(Mat3::Zero()));
    }
}

void net_system::assemble(double t, net_blocks *K, net_blocks *C, net_blocks *M, bool inertia, bool react) const
{
    const water_t &w = water(t);
    F_.assign(node_.size(), Vec3::Zero());
    Fw_.setZero();
    if(react) react_.assign(panel_.size() + rope_.size() + cloth_.size() + own_.size(), Vec3::Zero());
    if(!(M && !K && !C))
    {
        bar_forces(K, C);
        if(!bend_.empty()) bend_forces(K);
        panel_forces(w, K, C, react);
        rope_forces(w, K, C, react);
        if(!cloth_.empty()) cloth_forces(w, K, C, react);
        contact_forces(w, K, C);
    }
    node_forces(w, K, C, M, inertia, react);
    if(!walls_.empty()) wall_forces(C, M, inertia);
    if(!(M && !K && !C)) crowd_forces(w, K);
}

void net_system::spread(const model &m, VecX &f) const
{
    for(size_t i=0; i<node_.size(); ++i)
    {
        const node_t &n = node_[i];
        if(n.c >= 0) f.segment<3>(m.coord_dof(n.c)) += F_[i];
        else if(n.body >= 0) m.add_force(f, n.body, x_[i], F_[i]);
    }
}

void net_system::eval(const model &m, double t, VecX &f) const
{
    all_forces(m, t);
    if(!bags_.empty())
        for(int c=0; c<m.ncoord(); ++c) f(m.coord_dof(c)) += fcoord_[c];
    spread(m, f);
}

void net_system::tangent(const model &m, double t, double cK, double cC, double cM, std::vector<triplet> &T) const
{
    state(m);
    for(auto &b : blocks_) if(!b) b = std::make_shared<net_blocks>();
    net_blocks &K = *blocks_[0], &C = *blocks_[1], &M = *blocks_[2];
    const bool k = cK != 0.0, c = cC != 0.0, a = cM != 0.0;
    const bool cloth = !bags_.empty() || !cloth_.empty();      // (their tangents depend on the iterations before)
    if(cloth || !(tt_ == t && gt_ == gen_ && xt_ == x_ && vt_ == v_ && at_ == a_))
    {
        K.begin();
        C.begin();
        M.begin();
        net_blocks *q[3] = {k || !cloth ? &K : nullptr, c || !cloth ? &C : nullptr, a || !cloth ? &M : nullptr};
        assemble(t, q[0], q[1], q[2], true);
        if(!bags_.empty())
        {
            fcoord_.assign(m.ncoord(), 0.0);
            bag_forces(water(t), m, q[0], q[1], q[2]);
        }
        tt_ = t;
        gt_ = gen_;
        xt_ = x_;
        vt_ = v_;
        at_ = a_;
        Ft_ = F_;
    }
    else
        F_ = Ft_;
    // a node on a body: x = X + R s, dx = dX - R [s] dtheta (body frame); a force F there: F, s x R^T F
    std::vector<Mat3> B(node_.size());
    for(size_t i=0; i<node_.size(); ++i)
        if(node_[i].body >= 0) B[i] = -m.body(node_[i].body).R*skew(node_[i].s);
    auto put = [&](int r, int s, const Mat3 &A)
    {
        for(int q=0; q<3; ++q)
            for(int p=0; p<3; ++p)
                T.emplace_back(r + p, s + q, A(p, q));
    };
    auto vec = [&](const Vec3 &v, int r, int s, bool row)
    {
        for(int p=0; p<3; ++p) row ? T.emplace_back(r, s + p, v(p)) : T.emplace_back(r + p, s, v(p));
    };
    auto map = [&](const net_blocks &S, double f)
    {
        for(const auto &b : S.node)
        {
            const node_t &ni = node_[b.i], &nj = node_[b.j];
            if((ni.c < 0 && ni.body < 0) || (nj.c < 0 && nj.body < 0)) continue;
            const Mat3 A = f*b.B;
            const int r = ni.c >= 0 ? m.coord_dof(ni.c) : 6*ni.body, s = nj.c >= 0 ? m.coord_dof(nj.c) : 6*nj.body;
            put(r, s, A);
            if(nj.c < 0) put(r, s + 3, A*B[b.j]);
            if(ni.c < 0)
            {
                const Mat3 L = B[b.i].transpose()*A;
                put(r + 3, s, L);
                if(nj.c < 0) put(r + 3, s + 3, L*B[b.j]);
            }
        }
        for(const auto &b : S.node_coord)
        {
            const node_t &n = node_[b.i];
            if(n.c < 0 && n.body < 0) continue;
            const int r = n.c >= 0 ? m.coord_dof(n.c) : 6*n.body;
            vec(f*b.b, r, m.coord_dof(b.c), false);
            if(n.c < 0) vec(f*(B[b.i].transpose()*b.b), r + 3, m.coord_dof(b.c), false);
        }
        for(const auto &b : S.coord_node)
        {
            const node_t &n = node_[b.j];
            if(n.c < 0 && n.body < 0) continue;
            const int s = n.c >= 0 ? m.coord_dof(n.c) : 6*n.body;
            vec(f*b.b, m.coord_dof(b.c), s, true);
            if(n.c < 0) vec(f*(B[b.j].transpose()*b.b), m.coord_dof(b.c), s + 3, true);
        }
        for(const auto &b : S.coord) T.emplace_back(m.coord_dof(b.c), m.coord_dof(b.d), f*b.b);
    };
    if(k)
    {
        map(K, cK);
        // the moment s x R^T F of the present force turns with the body
        for(size_t i=0; i<node_.size(); ++i)
            if(node_[i].body >= 0)
                put(6*node_[i].body + 3, 6*node_[i].body + 3,
                    cK*skew(node_[i].s)*skew(m.body(node_[i].body).R.transpose()*F_[i]));
    }
    if(c) map(C, cC);
    if(a) map(M, cM);
}

double net_system::potential(const model &m) const
{
    state(m);
    double e = 0.0;
    for(const bar_t &b : bar_)
    {
        const double q = ((x_[b.b] - x_[b.a]).norm() - b.L0)/b.L0;
        const double s = b.compression ? q : std::max(q, 0.0);
        if(!b.broken) e += b.EA*b.L0*s*s*(0.5 + b.k2*s/3.0);
    }
    for(size_t i=0; i<node_.size(); ++i)
        e += g_*(node_[i].m - rho_*node_[i].V)*x_[i](2);
    return e;
}

// ---- the end of a step

void net_system::commit(const model &m, double t, double dt)
{
    state(m);
    if(shield_ && waves_ && !two_way_) block_current(t, dt);
    xc_ = x_;
    ++gen_;
    // the pairs of nodes are collected anew in every step (contacts come and go), so that a restarted run finds the same ones
    for(auto &b : blocks_) b.reset();
    if(!touch_.empty() || Fc_max_ > 0.0) contact_results(dt);
    find_contacts();
    haul(t, dt);
    crowd_pressure(dt);
    if(two_way_)
    {
        // the momentum given to the water in this step, at the converged state
        assemble(t, nullptr, nullptr, nullptr, false, true);
        if(imp_.size() != react_.size()) imp_.assign(react_.size(), Vec3::Zero());
        for(size_t k=0; k<react_.size(); ++k) imp_[k] -= dt*react_[k];
        imp_t_ += dt;
    }
    if(!bags_.empty())
        for(bag_t &b : bags_)
        {
            const double h = b.z0 + m.cq(b.c);
            const double out = b.last_eta;      // the free surface outside
            if(t > b.t0 && t - dt < b.t1) b.Vw += b.Q*(std::min(t, b.t1) - std::max(t - dt, b.t0));
            b.Vw -= b.leak*(h - out)*dt;
            // over the rim where it lies below the water inside or outside, as over a sharp-crested weir (coefficient 0.6),
            // at most what brings the levels together in the step
            const std::vector<int> &r = b.rim;
            double Q = 0.0, zr = 1.0e300;
            for(size_t i=0; i<r.size(); ++i)
            {
                const Vec3 &p = xc_[r[i]], &q = xc_[r[(i+1)%r.size()]];
                const double z = 0.5*(p(2) + q(2));
                zr = std::min(zr, z);
                Q += 0.4*std::sqrt(2.0*g_)*std::hypot(q(0) - p(0), q(1) - p(1))
                   *(std::pow(std::max(h - z, 0.0), 1.5) - std::pow(std::max(out - z, 0.0), 1.5));
            }
            const double most = b.Aw*(Q > 0.0 ? h - std::max(zr, out) : std::max(zr, h) - out);
            b.Vw -= std::copysign(std::min(std::fabs(Q)*dt, std::max(most, 0.0)), Q);
            // pumped dry: the last thousandth stays, below it the level has no meaning
            if(b.Vw < 1.0e-3*b.V0)
            {
                b.Vw = 1.0e-3*b.V0;
                if(!b.empty && message) message(part_[b.part].name + ": empty at t = " + std::to_string(t) + " s, nothing more is pumped or leaks out");
                b.empty = true;
            }
            double A = 0.0;
            bag_volume(b.part, xc_, h, &A);
            if(A > 0.0) b.Aw = A;
            b.last_eta = 0.0;
            for(int c=part_[b.part].c0; c<part_[b.part].c1; ++c) b.last_eta += water(t).ec[c]/(part_[b.part].c1 - part_[b.part].c0);
        }
    // failure at a given time: the last bar of the rope
    for(part_t &q : part_)
        if(t >= q.t_fail - 1.0e-9 && q.b1 > q.b0 && !bar_[q.b1-1].broken)
        {
            bar_[q.b1-1].broken = true;
            if(message) message(q.name + ": lets go at t = " + std::to_string(t) + " s");
        }
    // failure: a rope or a twine that has reached its breaking load carries nothing from now on
    for(bar_t &b : bar_)
    {
        if(b.broken || b.T_break <= 0.0) continue;
        const double L = (xc_[b.b] - xc_[b.a]).norm();
        const double T = tension(b, (L - b.L0)/b.L0, nullptr)/b.n;
        if(T >= b.T_break)
        {
            b.broken = true;
            if(message) message(part_[b.part].name + ": " + (b.n != 1.0 ? "twines" : "a segment") + " broken at " + std::to_string(T)
                                + " N, t = " + std::to_string(t) + " s");
        }
    }
    for(part_t &q : part_)
    {
        if(q.torn || q.c1 == q.c0 || !(cprop_[cloth_[q.c0].prop].T_break > 0.0)) continue;
        double N = 0.0;
        for(int k=q.c0; k<q.c1; ++k)
        {
            double N1, N2;
            cloth_strain(cloth_[k], N1, N2);
            N = std::max(N, std::max(N1, N2));
        }
        if(N < cprop_[cloth_[q.c0].prop].T_break) continue;
        q.torn = true;
        if(message) message(q.name + ": the fabric reaches its strength, " + std::to_string(N) + " N/m at t = " + std::to_string(t) + " s (it keeps its load)");
    }
    update_fouling(t);
    if(shield_ && !two_way_) shield_->update(*this, t);
}

void net_system::set_two_way(bool on, double spacing)
{
    two_way_ = on;
    if(on)
    {
        double Lmax = 0.0;
        for(const panel_t &p : panel_)
            for(int i=0; i<p.np; ++i)
                Lmax = std::max(Lmax, (xc_[p.n[(i+1)%p.np]] - xc_[p.n[i]]).norm());
        ns_ = spacing > 0.0 ? std::clamp((int)std::ceil(Lmax/spacing - 1.0e-6), 1, 32) : 1;
        std::fill(sh_.begin(), sh_.end(), 1.0);
    }
    else
        ns_ = 1;
    ++gen_;
}

void net_system::take_reaction(const model&, std::vector<Vec3> &x, std::vector<Vec3> &F)
{
    if(!two_way_ || imp_t_ <= 0.0)
        return;
    std::vector<Vec3> p;
    auto put = [&](const Vec3 &f)
    {
        for(const Vec3 &q : p) {x.push_back(q); F.push_back(f/((double)p.size()*imp_t_));}
    };
    for(size_t k=0; k<panel_.size(); ++k)
    {
        p.clear();
        panel_points((int)k, xc_, p);
        put(imp_[k]);
    }
    size_t j = panel_.size();
    for(int b : rope_) {p.assign(1, 0.5*(xc_[bar_[b].a] + xc_[bar_[b].b])); put(imp_[j++]);}
    for(const cloth_t &c : cloth_) {p.assign(1, (xc_[c.n[0]] + xc_[c.n[1]] + xc_[c.n[2]])/3.0); put(imp_[j++]);}
    for(int i : own_) {p.assign(1, xc_[i]); put(imp_[j++]);}
    std::fill(imp_.begin(), imp_.end(), Vec3::Zero());
    imp_t_ = 0.0;
}

}
