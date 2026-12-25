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
// Contact of nets, ropes and tubes. The partners are found at the end of each step (find_contacts) and kept through the
// next one, so the forces of a step are smooth functions of the state: a node of a net against the nearest point of a
// tube (collar pipe, sinker tube, chain as a tube), a point of a rope with a contact radius against the nearest panel of
// a net, on the side it was on at the start. Normal force from the penetration (rounded at its onset), with the damping
// in proportion to it, regularized Coulomb friction. Nodes on the seabed: the same law, the stiffness per area.

#include"coral/aqua/coral_net.h"
#include"coral/aqua/coral_net_blocks.h"
#include<algorithm>
#include<cmath>

namespace coral
{

namespace
{
    // normal force of the penetration p > 0: k p beyond the rounding length p0, a parabola before
    double normal_force(double k, double p, double p0, double &dF)
    {
        if(p <= 0.0) {dF = 0.0; return 0.0;}
        if(p < p0) {dF = k*p/p0; return 0.5*k*p*p/p0;}
        dF = k;
        return k*(p - 0.5*p0);
    }

    // weights of the point of a panel nearest to p (bilinear or barycentric, inside the panel)
    void foot(const Vec3 &p, const Vec3 *x, int np, double *w)
    {
        if(np==3)
        {
            const Vec3 d1 = x[1] - x[0], d2 = x[2] - x[0], r = p - x[0];
            const double a = d1.dot(d1), b = d1.dot(d2), c = d2.dot(d2), e = d1.dot(r), f = d2.dot(r);
            const double D = std::max(a*c - b*b, 1.0e-30);
            double s = std::clamp((c*e - b*f)/D, 0.0, 1.0), t = std::clamp((a*f - b*e)/D, 0.0, 1.0);
            if(s + t > 1.0) {const double q = s + t; s /= q; t /= q;}
            w[0] = 1.0 - s - t; w[1] = s; w[2] = t; w[3] = 0.0;
            return;
        }
        double s = 0.5, t = 0.5;
        for(int it=0; it<8; ++it)
        {
            const Vec3 r = (1-s)*(1-t)*x[0] + s*(1-t)*x[1] + s*t*x[2] + (1-s)*t*x[3] - p;
            const Vec3 ds = (1-t)*(x[1] - x[0]) + t*(x[2] - x[3]), dt = (1-s)*(x[3] - x[0]) + s*(x[2] - x[1]);
            const double a = ds.dot(ds), b = ds.dot(dt), c = dt.dot(dt), e = -ds.dot(r), f = -dt.dot(r);
            const double D = a*c - b*b;
            if(std::fabs(D) < 1.0e-30) break;
            const double s1 = std::clamp(s + (c*e - b*f)/D, 0.0, 1.0), t1 = std::clamp(t + (a*f - b*e)/D, 0.0, 1.0);
            const double ch = std::fabs(s1 - s) + std::fabs(t1 - t);
            s = s1;
            t = t1;
            if(ch < 1.0e-9) break;
        }
        w[0] = (1-s)*(1-t); w[1] = s*(1-t); w[2] = s*t; w[3] = (1-s)*t;
    }
}

void net_system::find_contacts()
{
    touch_.clear();
    if(tubes_.empty() && !contact_ropes_)
        return;
    if(!tubes_.empty())
    {
        std::vector<char> net(node_.size(), 0);
        for(const panel_t &p : panel_) for(int i=0; i<p.np; ++i) net[p.n[i]] = 1;
        for(int i=0; i<(int)node_.size(); ++i)
        {
            if(!net[i] || node_[i].body != -2) continue;
            double best = 1.0e300;
            touch_t q{};
            for(int j=0; j<(int)tubes_.size(); ++j)
            {
                const tube_t &u = tubes_[j];
                if(u.a==i || u.b==i) continue;
                const Vec3 d = xc_[u.b] - xc_[u.a];
                const double L2 = std::max(d.squaredNorm(), 1.0e-30);
                const double s = std::clamp((xc_[i] - xc_[u.a]).dot(d)/L2, 0.0, 1.0);
                const double r = (xc_[i] - xc_[u.a] - s*d).norm() - u.r;
                if(r < best && r < u.r + 0.1*std::sqrt(L2))
                {
                    best = r;
                    q.type = 1; q.i = i; q.j = j; q.s = s; q.r = u.r;
                }
            }
            if(best < 1.0e300) touch_.push_back(q);
        }
    }
    if(contact_ropes_ && !panel_.empty())
    {
        std::vector<Vec3> c(panel_.size());
        for(size_t k=0; k<panel_.size(); ++k)
        {
            c[k].setZero();
            for(int i=0; i<panel_[k].np; ++i) c[k] += xc_[panel_[k].n[i]]/panel_[k].np;
        }
        const bool first = side_.empty();
        if(first) side_.assign(2*bar_.size(), 0);
        for(int b=0; b<(int)bar_.size(); ++b)
        {
            if(bar_[b].r <= 0.0 || bar_[b].broken) continue;
            for(int h=0; h<2; ++h)
            {
                const double s = 0.25 + 0.5*h;
                const Vec3 p = (1.0 - s)*xc_[bar_[b].a] + s*xc_[bar_[b].b];
                // the four nearest middles, then the nearest point on them
                int kn[4] = {-1, -1, -1, -1};
                double dn[4] = {1.0e300, 1.0e300, 1.0e300, 1.0e300};
                for(int k=0; k<(int)panel_.size(); ++k)
                {
                    double d = (c[k] - p).squaredNorm();
                    int kk = k;
                    for(int q=0; q<4; ++q)
                        if(d < dn[q]) {std::swap(d, dn[q]); std::swap(kk, kn[q]);}
                }
                double best = 1.0e300;
                touch_t t{};
                for(int q=0; q<4; ++q)
                {
                    if(kn[q] < 0) continue;
                    const panel_t &g = panel_[kn[q]];
                    Vec3 x[4], y = Vec3::Zero();
                    for(int i=0; i<g.np; ++i) x[i] = xc_[g.n[i]];
                    double w[4];
                    foot(p, x, g.np, w);
                    for(int i=0; i<g.np; ++i) y += w[i]*x[i];
                    const double d = (p - y).norm();
                    if(d < best)
                    {
                        best = d;
                        t.type = 2; t.i = b; t.j = kn[q]; t.s = s; t.r = bar_[b].r;
                        std::copy(w, w + 4, t.w);
                        t.n = g.np==4 ? Vec3((x[2] - x[0]).cross(x[3] - x[1])) : Vec3((x[1] - x[0]).cross(x[2] - x[0]));
                        t.n.normalize();
                        if(first) side_[2*b + h] = (p - y).dot(t.n) >= 0.0 ? 1 : -1;
                    }
                }
                if(best > 1.0e299) continue;
                t.n *= side_[2*b + h];
                // near enough to touch in the next step
                const panel_t &g = panel_[t.j];
                Vec3 y = Vec3::Zero();
                for(int i=0; i<g.np; ++i) y += t.w[i]*xc_[g.n[i]];
                if((p - y).dot(t.n) < 2.0*t.r + 0.1*std::sqrt(g.A0) && best < std::sqrt(g.A0) + t.r)
                    touch_.push_back(t);
            }
        }
    }
}

// the force on the active side of a contact (its negative on the other); its derivatives with the position r (against a
// tube: with the part of r across its axis e) and the velocity w of the active point relative to the other
Vec3 net_system::touch_force(const touch_t &q, const Vec3 &r, const Vec3 &w, const Vec3 &e, double *Fn, double *vt, Mat3 *Kr, Mat3 *Cr) const
{
    Vec3 n = q.n;
    double gap, d = 0.0;
    if(q.type==1)
    {
        const Vec3 p = r - r.dot(e)*e;
        d = p.norm();
        if(d < 1.0e-9*q.r) d = 1.0e-9*q.r;
        n = p/d;
        gap = q.r - d;
    }
    else
        gap = q.r - r.dot(n);
    if(Fn) *Fn = 0.0;
    if(vt) *vt = 0.0;
    if(Kr) Kr->setZero();
    if(Cr) Cr->setZero();
    double dN;
    const double N0 = normal_force(contact_.k, gap, 0.1*q.r, dN);
    if(N0 <= 0.0)
        return Vec3::Zero();
    const double al = contact_.c, vn = w.dot(n);
    const double dmp = std::max(0.0, 1.0 - al*vn), N = N0*dmp;
    const Vec3 vtv = w - vn*n;
    const double vq = std::sqrt(vtv.squaredNorm() + contact_.v_eps*contact_.v_eps);
    const Vec3 F = N*n - contact_.mu*N*vtv/vq;
    if(Fn) *Fn = N;
    if(vt) *vt = vtv.norm();
    const Vec3 dir = n - contact_.mu*vtv/vq;
    if(Kr)
    {
        *Kr = -dN*dmp*dir*n.transpose();
        if(q.type==1)
        {
            // the normal turns with p = r - (r.e) e: dn = (1 - n n^T)/d dp, the split of the velocity with it
            const Mat3 P = (Mat3::Identity() - n*n.transpose())/d;
            const Mat3 Q = Mat3::Identity()/vq - vtv*vtv.transpose()/(vq*vq*vq);
            Mat3 D = N*Mat3::Identity() + contact_.mu*N*Q*(vn*Mat3::Identity() + n*w.transpose());
            if(dmp > 0.0) D -= N0*al*dir*w.transpose();
            *Kr += D*P;
        }
    }
    if(Cr)
    {
        const Mat3 P = Mat3::Identity() - n*n.transpose();
        *Cr = -contact_.mu*N*(P/vq - vtv*vtv.transpose()/(vq*vq*vq));
        if(dmp > 0.0) *Cr -= N0*al*dir*n.transpose();
    }
    return F;
}

// nodes and weights of the relative position of a contact: active side positive, the other negative
int net_system::touch_nodes(const touch_t &q, int *n, double *g) const
{
    if(q.type==1)
    {
        const tube_t &u = tubes_[q.j];
        n[0] = q.i; g[0] = 1.0;
        n[1] = u.a; g[1] = -(1.0 - q.s);
        n[2] = u.b; g[2] = -q.s;
        return 3;
    }
    const bar_t &b = bar_[q.i];
    const panel_t &p = panel_[q.j];
    n[0] = b.a; g[0] = 1.0 - q.s;
    n[1] = b.b; g[1] = q.s;
    for(int i=0; i<p.np; ++i) {n[2+i] = p.n[i]; g[2+i] = -q.w[i];}
    return 2 + p.np;
}

void net_system::contact_forces(const water_t &w, net_blocks *K, net_blocks *C) const
{
    for(const touch_t &q : touch_)
    {
        int n[6];
        double g[6];
        const int m = touch_nodes(q, n, g);
        Vec3 r = Vec3::Zero(), v = Vec3::Zero(), e = Vec3::Zero();
        for(int i=0; i<m; ++i) {r += g[i]*x_[n[i]]; v += g[i]*v_[n[i]];}
        if(q.type==1) e = (x_[n[2]] - x_[n[1]]).normalized();
        Mat3 Kr, Cr;
        const Vec3 F = touch_force(q, r, v, e, nullptr, nullptr, K ? &Kr : nullptr, C ? &Cr : nullptr);
        for(int i=0; i<m; ++i) F_[n[i]] += g[i]*F;
        if(K && q.type==1)
        {
            // p = r - (r.e) e: with r by 1 - e e^T, with the axis, which turns with the ends of the tube, by -((r.e) + e r^T) de
            const Mat3 E = Mat3::Identity() - e*e.transpose();
            const double L = std::max((x_[n[2]] - x_[n[1]]).norm(), 1.0e-12);
            const Mat3 B = Kr*(r.dot(e)*Mat3::Identity() + e*r.transpose())*E/L;
            for(int i=0; i<m; ++i)
            {
                K->add(n[i], n[2], -g[i]*B);
                K->add(n[i], n[1], g[i]*B);
            }
            Kr = Kr*E;
        }
        for(int i=0; i<m; ++i)
            for(int j=0; j<m; ++j)
            {
                if(K) K->add(n[i], n[j], g[i]*g[j]*Kr);
                if(C) C->add(n[i], n[j], g[i]*g[j]*Cr);
            }
    }
    if(!bed_ && !fluid_bed_)
        return;
    for(size_t i=0; i<node_.size(); ++i)
    {
        const node_t &q = node_[i];
        if(q.body != -2 || w.bed[i] < -1.0e29) continue;
        const double k = bed_k_*std::max(q.A, 1.0e-2), p = w.bed[i] - x_[i](2);
        double dN;
        const double N0 = normal_force(k, p, 0.01, dN);
        const double al = contact_.c, dmp = std::max(0.0, 1.0 - al*v_[i](2)), N = N0*dmp;
        const Vec3 vt(v_[i](0), v_[i](1), 0.0);
        const double vq = std::sqrt(vt.squaredNorm() + contact_.v_eps*contact_.v_eps);
        const Vec3 dir = Vec3::UnitZ() - contact_.mu*vt/vq;
        F_[i] += N*dir;
        if(K)
        {
            Mat3 B = Mat3::Zero();
            B.col(2) = -dN*dmp*dir;
            K->add((int)i, (int)i, B);
        }
        if(C)
        {
            Mat3 B = Mat3::Zero();
            B.col(2) = dmp > 0.0 ? Vec3(-al*N0*dir) : Vec3(Vec3::Zero());
            B.block<2,2>(0,0) -= contact_.mu*N*(Eigen::Matrix2d::Identity()/vq - vt.head<2>()*vt.head<2>().transpose()/(vq*vq*vq));
            C->add((int)i, (int)i, B);
        }
    }
}

// the largest normal force and the work of the friction over the step dt at the state x_, v_
void net_system::contact_results(double dt)
{
    Fc_max_ = 0.0;
    for(const touch_t &q : touch_)
    {
        int n[6];
        double g[6];
        const int m = touch_nodes(q, n, g);
        Vec3 r = Vec3::Zero(), v = Vec3::Zero(), e = Vec3::Zero();
        for(int i=0; i<m; ++i) {r += g[i]*x_[n[i]]; v += g[i]*v_[n[i]];}
        if(q.type==1) e = (x_[n[2]] - x_[n[1]]).normalized();
        double N, vt;
        touch_force(q, r, v, e, &N, &vt, nullptr, nullptr);
        Fc_max_ = std::max(Fc_max_, N);
        const int part = q.type==2 ? panel_[q.j].part : near_[q.i].empty() || near_[q.i][0].first != 0 ? 0 : panel_[near_[q.i][0].second].part;
        wear_[part] += contact_.mu*N*vt*vt/std::sqrt(vt*vt + contact_.v_eps*contact_.v_eps)*dt;
    }
}

}
