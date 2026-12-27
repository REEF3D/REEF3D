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
// REEF3D::CORAL: contact of the dynamic lines with movable bodies (coral_obstacles.h). In its own file for the compiler's
// inlining in the sub-step loop, see coral_mooring_friction.cpp.
//
// Every segment has a few contact points along its axis, each with an equal share of its length. At the start of the step (t0)
// the bodies near a point give a plane each: gap g0, normal n, velocity vb. Over the step the gap is
// g = g0 + n.(x - x0 - vb (t - t0)); the forces are those of the seabed: penalty kb d l and damping cb d l along n, stick-slip
// friction by a shear spring to an anchor that moves with the body, limited by mu (mu_axial along the line). They go to
// the two nodes of the segment by the lever rule, their impulse, reversed, to the body.

#include"coral/mooring/coral_mooring.h"
#include<algorithm>
#include<cmath>

namespace coral
{

void mooring_system::obstacles_find(const state &s, double t, const obst_t *o) const
{
    ob_.clear();
    const size_t nl = lines_.size();
    on_.assign(nl + points_.size() + 1, 0);
    std::vector<obstacle_contact> c;
    for(size_t k=0; k<lines_.size(); ++k)
    {
        const line_t &L = lines_[k];
        on_[k] = ob_.size();
        // points at most half a diameter apart (2 to 8 per segment)
        const int m = std::clamp((int)std::ceil(L.l/(0.5*L.p.d)), 2, 8);
        const double margin = std::max(0.4*L.p.d, 0.02);
        for(int j=0; j<L.N; ++j)
            for(int q=0; q<m; ++q)
            {
                const double w = (q + 0.5)/m;
                const Vec3 x = (1.0 - w)*s.r[L.off+j] + w*s.r[L.off+j+1];
                c.clear();
                obst_->find(x, 0.5*L.p.d, margin, c);
                for(const obstacle_contact &b : c)
                {
                    obst_plane p;
                    p.key = {(int)k, j, q, b.id};
                    p.w = w;
                    p.l = L.l/m;
                    p.x0 = x;
                    p.n = b.n;
                    p.xb = b.xb;
                    p.v = b.v;
                    p.g0 = b.gap;
                    ob_.push_back(p);
                }
            }
    }
    // the free points (anchors, clump weights, buoys): spheres of their contact radius, on the seabed a disc pi r^2
    for(size_t j=0; j<points_.size(); ++j)
    {
        const point_t &P = points_[j];
        on_[nl+j] = ob_.size();
        const double rc = contact_radius(P.p);
        if(!(rc > 0.0)) continue;
        const Vec3 &x = s.r[P.idx];
        c.clear();
        obst_->find(x, rc, std::max(0.4*rc, 0.02), c);
        for(const obstacle_contact &b : c)
        {
            obst_plane p;
            p.key = {(int)(nl + j), 0, 0, b.id};
            p.x0 = x;
            p.n = b.n;
            p.xb = b.xb;
            p.v = b.v;
            p.g0 = b.gap;
            ob_.push_back(p);
        }
    }
    on_[nl + points_.size()] = ob_.size();
    ot_ = t;
    // the shear springs of the last step, turned into the new tangent planes
    if(o)
        for(obst_plane &p : ob_)
        {
            const auto it = o->spring.find(p.key);
            if(it == o->spring.end())
                continue;
            const double d = it->second.d.norm();
            Vec3 a = it->second.d - it->second.d.dot(p.n)*p.n;
            const double an = a.norm();
            p.c = an > 0.0 ? Vec3((d/an)*a) : Vec3(Vec3::Zero());
            p.slip = it->second.slip;
            p.on = true;
        }
}

// forces of the bodies on line L into L.O (its nodes), the gap over the diameter at the nodes into L.Og
void mooring_system::obstacle_forces(const line_t &L, const state &s, double t, bool upd) const
{
    const mooring_props &p = L.p;
    L.O.assign(L.N + 1, Vec3::Zero());
    L.Og.assign(L.N + 1, 1.0e30);
    L.On.assign(L.N + 1, Vec3::UnitZ());
    const size_t k = &L - lines_.data();
    const double tau = t - ot_;
    const double mua = p.mu_axial >= 0.0 ? p.mu_axial : p.mu, mu = p.mu;
    const double ks = p.ks >= 0.0 ? p.ks : p.kb, cs = p.cs >= 0.0 ? p.cs : p.cb;
    for(size_t i=on_[k]; i<on_[k+1]; ++i)
    {
        obst_plane &c = ob_[i];
        const int a = L.off + c.key[1], b = a + 1;
        const Vec3 y = (1.0 - c.w)*s.r[a] + c.w*s.r[b] - c.x0 - tau*c.v;
        const double g = c.g0 + c.n.dot(y);
        for(int e=0; e<2; ++e)
        {
            const int m = c.key[1] + e;
            if(g/p.d < L.Og[m] && std::fabs(e - c.w) <= 0.5)
            {
                L.Og[m] = g/p.d;
                L.On[m] = c.n;
            }
        }
        const double A = p.d*c.l;
        const Vec3 v = (1.0 - c.w)*s.v[a] + c.w*s.v[b] - c.v;
        const double vn = v.dot(c.n);
        const double Fn = g < 0.0 ? std::max(0.0, (-p.kb*g - p.cb*vn)*A) : 0.0;
        if(!(Fn > 0.0))
        {
            if(upd && g >= 0.0)
                c.on = false;
            continue;
        }
        Vec3 F = Fn*c.n;
        if(sc_ && p.v_eps <= 0.0 && (mu > 0.0 || mua > 0.0))
        {
            const Vec3 yt = y - y.dot(c.n)*c.n, vt = v - vn*c.n;
            if(!c.on)
            {
                // first touch: the anchor is where the point is now
                if(upd)
                {
                    c.on = true;
                    c.slip = 0;
                    c.c = -yt;
                }
            }
            const Vec3 d = c.on ? Vec3(yt + c.c) : Vec3(Vec3::Zero());
            Vec3 Ft = -A*(ks*d + cs*vt);
            Vec3 q = s.r[b] - s.r[a];
            q -= q.dot(c.n)*c.n;
            const double qn = q.norm();
            Vec3 fa = qn > 0.0 ? Vec3((Ft.dot(q)/(qn*qn))*q) : Vec3(Vec3::Zero()), fc = Ft - fa;
            if(!(mua > 0.0)) fa.setZero();
            if(!(mu > 0.0)) fc.setZero();
            Ft = fa + fc;
            const double w = std::sqrt((mua > 0.0 ? fa.squaredNorm()/(mua*mua) : 0.0) + (mu > 0.0 ? fc.squaredNorm()/(mu*mu) : 0.0));
            const bool slide = w > (c.slip ? 1.0 : p.mu_static)*Fn;
            if(slide)
                Ft *= Fn/w;
            if(upd)
            {
                if(slide && ks*A > 0.0)
                {
                    const Vec3 c1 = -Ft/(ks*A) - yt;
                    const double ds = (c1 - c.c).norm();
                    c.c = c1;
                    for(int e=0; e<2; ++e)
                    {
                        const double we = e ? c.w : 1.0 - c.w;
                        sc_->work[a+e] += we*Fn*ds;
                        sc_->path[a+e] += we*ds*c.l/L.l;
                    }
                }
                c.slip = slide;
            }
            F += Ft;
        }
        L.O[c.key[1]] += (1.0 - c.w)*F;
        L.O[c.key[1]+1] += c.w*F;
        if(upd)
        {
            c.P += oh_*F;
            c.Fmax = std::max(c.Fmax, Fn);
        }
    }
}

double mooring_system::contact_radius(const mooring_point_props &p)
{
    return p.radius >= 0.0 ? p.radius : std::cbrt(0.75*p.volume/M_PI);
}

// force of the bodies on the free point j; g: the gap over the radius
Vec3 mooring_system::obstacle_point_force(size_t j, const state &s, double t, bool upd) const
{
    const point_t &P = points_[j];
    const mooring_point_props &p = P.p;
    const double rc = contact_radius(p), A = M_PI*rc*rc, tau = t - ot_;
    const double ks = p.ks >= 0.0 ? p.ks : p.kb, cs = p.cs >= 0.0 ? p.cs : p.cb;
    Vec3 sum = Vec3::Zero();
    for(size_t i=on_[lines_.size()+j]; i<on_[lines_.size()+j+1]; ++i)
    {
        obst_plane &c = ob_[i];
        const Vec3 y = s.r[P.idx] - c.x0 - tau*c.v, v = s.v[P.idx] - c.v;
        const double g = c.g0 + c.n.dot(y), vn = v.dot(c.n);
        const double Fn = g < 0.0 ? std::max(0.0, (-p.kb*g - p.cb*vn)*A) : 0.0;
        if(!(Fn > 0.0))
        {
            if(upd && g >= 0.0) c.on = false;
            continue;
        }
        Vec3 F = Fn*c.n;
        if(p.mu > 0.0)
        {
            const Vec3 yt = y - y.dot(c.n)*c.n, vt = v - vn*c.n;
            if(p.v_eps > 0.0 || !sc_)
            {
                const double w = vt.norm();
                if(p.v_eps > 0.0 && w > 0.0) F -= (p.mu*Fn*std::tanh(w/p.v_eps)/w)*vt;
            }
            else
            {
                if(!c.on && upd)
                {
                    c.on = true;
                    c.slip = 0;
                    c.c = -yt;
                }
                const Vec3 d = c.on ? Vec3(yt + c.c) : Vec3(Vec3::Zero());
                Vec3 Ft = -A*(ks*d + cs*vt);
                const double w = Ft.norm()/p.mu;
                const bool slide = w > (c.slip ? 1.0 : p.mu_static)*Fn;
                if(slide) Ft *= Fn/w;
                if(upd)
                {
                    if(slide && ks*A > 0.0) c.c = -Ft/(ks*A) - yt;
                    c.slip = slide;
                }
                F += Ft;
            }
        }
        sum += F;
        if(upd)
        {
            c.P += oh_*F;
            c.Fmax = std::max(c.Fmax, Fn);
        }
    }
    return sum;
}

// the springs and the impulses at the end of the step
void mooring_system::obstacles_keep(const state &s, double t, obst_t &o) const
{
    o.spring.clear();
    o.push.clear();
    o.Fmax = 0.0;
    for(const obst_plane &c : ob_)
    {
        if(c.P.squaredNorm() > 0.0)
        {
            auto change = [&](const auto &p, double b, double l) {return (std::max(p.cb, p.cs) + std::max(p.kb, p.ks)*(t - ot_))*b*l;};
            const size_t nl = lines_.size(), k = c.key[0];
            const double r = k < nl ? 0.0 : contact_radius(points_[k-nl].p);
            o.push.push_back({c.key[3], -c.P, c.xb, k < nl ? change(lines_[k].p, lines_[k].p.d, c.l) : change(points_[k-nl].p, M_PI*r, r)});
        }
        o.Fmax = std::max(o.Fmax, c.Fmax);
        if(!c.on)
            continue;
        Vec3 x;
        if(c.key[0] < (int)lines_.size())
        {
            const line_t &L = lines_[c.key[0]];
            const int a = L.off + c.key[1];
            x = (1.0 - c.w)*s.r[a] + c.w*s.r[a+1];
        }
        else x = s.r[points_[c.key[0] - (int)lines_.size()].idx];
        const Vec3 y = x - c.x0 - (t - ot_)*c.v;
        obst_spring q;
        q.d = y - y.dot(c.n)*c.n + c.c;
        q.slip = c.slip;
        o.spring[c.key] = q;
    }
}

}
