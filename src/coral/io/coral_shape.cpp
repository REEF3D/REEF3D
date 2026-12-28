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

#include"coral/io/coral_shape.h"
#include"coral/core/coral_model.h"
#include"coral/io/coral_input.h"
#include"coral/structure/coral_shell.h"
#include"coral/structure/coral_beam.h"
#include"coral/aero/coral_rotor_aero.h"
#include"coral/aero/coral_lifting.h"
#include<algorithm>
#include<cmath>
#include<map>
#include<set>

namespace coral
{

namespace
{
    // a closed tube from a to b with the diameters Da, Db: two rings of n points, the side and the two end caps
    void add_tube(shape_mesh &o, const tube_shape &s, int part, int n)
    {
        const Vec3 d = s.b - s.a;
        const double L = d.norm();
        if(L <= 0.0 || (s.Da <= 0.0 && s.Db <= 0.0))
            return;
        const Vec3 ax = d/L;
        // u, v, ax right-handed: the triangles below face outward; u from the tube's reference (turning with its body)
        Vec3 ref = s.ref;
        if(ref.norm() <= 0.0 || std::fabs(ax.dot(ref))/ref.norm() > 0.99)
            ref = std::fabs(ax.z()) < 0.9 ? Vec3::UnitZ() : Vec3::UnitX();
        const Vec3 u = ref.cross(ax).normalized(), v = ax.cross(u);
        const int i0 = (int)o.points.size();
        for(int end=0; end<2; ++end)
        {
            const Vec3 &c = end==0 ? s.a : s.b;
            const double r = 0.5*(end==0 ? s.Da : s.Db);
            for(int k=0; k<n; ++k)
            {
                const double phi = 2.0*M_PI*k/n;
                o.points.push_back(c + r*(std::cos(phi)*u + std::sin(phi)*v));
                o.body.push_back(s.body);
            }
        }
        const int ca = (int)o.points.size(), cb = ca + 1;
        o.points.push_back(s.a);
        o.points.push_back(s.b);
        o.body.push_back(s.body);
        o.body.push_back(s.body);
        for(int k=0; k<n; ++k)
        {
            const int k1 = (k + 1)%n;
            const int a0 = i0 + k, a1 = i0 + k1, b0 = i0 + n + k, b1 = i0 + n + k1;
            o.tri.push_back({a0, a1, b1});
            o.tri.push_back({a0, b1, b0});
            o.tri.push_back({ca, a1, a0});
            o.tri.push_back({cb, b0, b1});
            for(int q=0; q<4; ++q)
                o.part.push_back(part);
        }
    }

    // consecutive tubes of one load that continue each other (a strip after a strip of the same member) as one
    void join(std::vector<tube_shape> &t)
    {
        std::vector<tube_shape> out;
        for(const tube_shape &s : t)
        {
            if(!out.empty())
            {
                tube_shape &p = out.back();
                const Vec3 dp = p.b - p.a, ds = s.b - s.a;
                const double lp = dp.norm(), ls = ds.norm();
                if(lp > 0.0 && ls > 0.0 && p.body==s.body && p.estimated==s.estimated
                   && p.Da==p.Db && s.Da==s.Db && p.Db==s.Da
                   && (p.b - s.a).norm() <= 1.0e-6*std::max(1.0, lp + ls)
                   && dp.dot(ds)/(lp*ls) > 1.0 - 1.0e-10)
                {
                    p.b = s.b;
                    continue;
                }
            }
            out.push_back(s);
        }
        t.swap(out);
    }
}

void structure_shape(const model &m, double t, shape_mesh &o, int sides)
{
    o.clear();
    sides = std::max(3, sides);
    // the rotors first: their towers give the beams without a diameter theirs, their blades' bodies tell the beam
    // elements of flexible blades
    std::vector<rotor_shape> rotors;
    std::set<int> blade_bodies, hubs;
    for(const auto &l : m.load_list)
        if(const auto *ra = dynamic_cast<const rotor_aero*>(l.get()))
        {
            rotors.emplace_back();
            ra->shape(m, t, rotors.back());
            for(int b : rotors.back().body)
                if(b != ra->hub_body())
                    blade_bodies.insert(b);
            hubs.insert(ra->hub_body());
        }
    auto tower_diameter = [&](const Vec3 &p, double &D) -> bool
    {
        for(const rotor_shape &r : rotors)
        {
            if(!r.tower)
                continue;
            const Vec3 L = r.tower_top - r.tower_base;
            const double len = L.norm();
            if(len <= 0.0)
                continue;
            const double z = (p - r.tower_base).dot(L)/(len*len);
            const Vec3 q = r.tower_base + z*L;
            if(z < -0.02 || z > 1.02 || (p - q).norm() > std::max(r.D_base, r.D_top))
                continue;
            const double zc = std::min(1.0, std::max(0.0, z));
            D = r.D_base + zc*(r.D_top - r.D_base);
            return D > 0.0;
        }
        return false;
    };

    // the members of the loads
    // the shells: their cells as they are
    for(const auto &l : m.load_list)
        if(const auto *sh = dynamic_cast<const shell*>(l.get()))
        {
            const int i0 = (int)o.points.size();
            for(int i=0; i<sh->nnode(); ++i)
            {
                o.points.push_back(sh->position(m, i));
                o.body.push_back(sh->node(i).body);
            }
            for(int c=0; c<sh->ncell(); ++c)
            {
                const std::vector<int> &v = sh->cell(c);
                for(size_t k=2; k<v.size(); ++k)
                {
                    o.tri.push_back({i0 + v[0], i0 + v[k-1], i0 + v[k]});
                    o.part.push_back(shape_mesh::hull);
                }
            }
        }
    std::vector<tube_shape> tubes;
    for(const auto &l : m.load_list)
    {
        tubes.clear();
        l->tubes(m, tubes);
        if(tubes.empty())
            continue;
        const auto *be = dynamic_cast<const beam_element*>(l.get());
        if(be)
        {
            const int a = be->body_a(), b = be->body_b();
            const bool ia = blade_bodies.count(a) || hubs.count(a), ib = blade_bodies.count(b) || hubs.count(b);
            if(ia && ib && !(hubs.count(a) && hubs.count(b)))
                continue;   // a beam element of a flexible blade
            for(tube_shape &s : tubes)
            {
                double Da, Db;
                if(s.estimated && tower_diameter(s.a, Da) && tower_diameter(s.b, Db))
                {
                    s.Da = Da;
                    s.Db = Db;
                    s.estimated = false;
                }
            }
        }
        join(tubes);
        for(const tube_shape &s : tubes)
            add_tube(o, s, be ? shape_mesh::beam : shape_mesh::hull, sides);
    }

    // sails and foils as their planform (rotor sails are tubes)
    for(const auto &l : m.load_list)
        if(const auto *ls = dynamic_cast<const lifting_system*>(l.get()))
            for(int i=0; i<ls->size(); ++i)
            {
                const lifting_system::planform p = ls->shape(m, i);
                if(p.rotor)
                    continue;
                const int i0 = (int)o.points.size();
                const std::vector<Vec3> cl = ls->cloth(m, i, ls->control_at(i, ls->time()));
                if(!cl.empty())
                {
                    // a soft sail by its shape
                    const int M = (int)(cl.size()/p.node.size());
                    for(const Vec3 &x : cl)
                    {
                        o.points.push_back(x);
                        o.body.push_back(p.body);
                    }
                    for(int k=0; k+1<(int)p.node.size(); ++k)
                        for(int j=0; j+1<M; ++j)
                        {
                            const int a = i0 + k*M + j;
                            o.tri.push_back({a, a + 1, a + M + 1});
                            o.tri.push_back({a, a + M + 1, a + M});
                            o.part.push_back(shape_mesh::blade);
                            o.part.push_back(shape_mesh::blade);
                        }
                    continue;
                }
                for(size_t k=0; k<p.node.size(); ++k)
                {
                    o.points.push_back(p.node[k] + 0.25*p.c[k]*p.chord[k]);
                    o.points.push_back(p.node[k] - 0.75*p.c[k]*p.chord[k]);
                    o.body.push_back(p.body);
                    o.body.push_back(p.body);
                }
                for(int k=0; k+1<(int)p.node.size(); ++k)
                {
                    const int a = i0 + 2*k;
                    o.tri.push_back({a, a + 1, a + 3});
                    o.tri.push_back({a, a + 3, a + 2});
                    o.part.push_back(shape_mesh::blade);
                    o.part.push_back(shape_mesh::blade);
                }
            }

    // the rotors: blades, hub, nacelle
    for(const rotor_shape &r : rotors)
    {
        std::map<int, std::vector<int>> blades;
        for(size_t i=0; i<r.P.size(); ++i)
            blades[r.blade[i]].push_back((int)i);
        for(auto &bl : blades)
        {
            std::vector<int> &st = bl.second;
            std::sort(st.begin(), st.end(), [&](int i, int j) {return (r.P[i] - r.H).norm() < (r.P[j] - r.H).norm();});
            const int i0 = (int)o.points.size();
            for(int i : st)
            {
                o.points.push_back(r.P[i] + 0.25*r.c[i]*r.chord[i]);    // leading edge
                o.points.push_back(r.P[i] - 0.75*r.c[i]*r.chord[i]);    // trailing edge
                o.body.push_back(r.body[i]);
                o.body.push_back(r.body[i]);
            }
            for(int k=0; k+1<(int)st.size(); ++k)
            {
                const int le0 = i0 + 2*k, te0 = le0 + 1, le1 = le0 + 2, te1 = le0 + 3;
                o.tri.push_back({le0, te0, te1});
                o.tri.push_back({le0, te1, le1});
                o.part.push_back(shape_mesh::blade);
                o.part.push_back(shape_mesh::blade);
            }
        }
        if(r.R_hub <= 0.0)
            continue;
        const double Dh = 2.0*r.R_hub;
        add_tube(o, tube_shape{r.H - 0.6*r.R_hub*r.e, r.H + 0.6*r.R_hub*r.e, Dh, Dh, false, r.hub}, shape_mesh::hub, sides);
        // the nacelle behind the hub, as far behind the tower axis as the hub is before it (without a tower: 3 hub radii)
        const double back = r.tower ? 2.0*(r.tower_top - r.H).dot(r.e) : 3.0*r.R_hub;
        const Vec3 Na = r.H + 0.6*r.R_hub*r.e, Nb = r.H + std::max(back, 1.2*r.R_hub)*r.e;
        add_tube(o, tube_shape{Na, Nb, 0.9*Dh, 0.9*Dh, false, -1}, shape_mesh::hub, sides);
        if(r.tower && r.D_top > 0.0)
        {
            // the post from the tower top up (or down) to the shaft
            const Vec3 q = r.H + (r.tower_top - r.H).dot(r.e)*r.e;
            if((q - r.tower_top).norm() > 1.0e-6)
                add_tube(o, tube_shape{r.tower_top, q, r.D_top, r.D_top, false, -1}, shape_mesh::hub, sides);
        }
    }
}

// ---- the bodies with a shape, rigid

body_motion_output::body_motion_output(const coral_case &c, writer w, double t0) : c_(c), w_(std::move(w)), t_(t0)
{
    for(const auto &bs : c_.body_shapes)
    {
        const rigid_body &b = c_.m.body(bs.body);
        R0_.push_back(b.R);
        std::vector<double> x0(3*bs.vertices.size());
        for(size_t i=0; i<bs.vertices.size(); ++i)
        {
            const Vec3 v = b.R*bs.vertices[i];
            for(int d=0; d<3; ++d) x0[3*i+d] = v(d);
        }
        x0_.push_back(std::move(x0));
    }
    now(cg_, q_);
    on_ = !c_.body_shapes.empty();
}

void body_motion_output::now(std::vector<Vec3> &c, std::vector<Eigen::Quaterniond> &q) const
{
    const size_t n = c_.body_shapes.size();
    c.resize(n);
    q.resize(n);
    for(size_t k=0; k<n; ++k)
    {
        const rigid_body &b = c_.m.body(c_.body_shapes[k].body);
        c[k] = b.x + c_.fluid_origin;
        q[k] = Eigen::Quaterniond(Mat3(b.R*R0_[k].transpose())).normalized();
    }
}

void body_motion_output::output(double t, long long step, double t_now)
{
    if(!on_)
        return;
    queue_.push_back({t, step});
    after_step(t_now);
}

void body_motion_output::after_step(double t)
{
    if(!on_)
        return;
    std::vector<Vec3> c;
    std::vector<Eigen::Quaterniond> q;
    now(c, q);
    const double lag = c_.run.out_shift;
    while(on_ && !queue_.empty() && t >= queue_.front().first + lag - 1.0e-9*std::max(1.0, std::fabs(t)))
    {
        const double target = queue_.front().first + lag;
        const double f = t > t_ && target > t_ ? std::min(1.0, (target - t_)/(t - t_)) : 1.0;
        for(size_t k=0; k<c.size() && on_; ++k)
        {
            const Vec3 ck = (1.0 - f)*cg_[k] + f*c[k];
            Eigen::Quaterniond qa = q_[k];
            if(qa.dot(q[k]) < 0.0) qa.coeffs() = -qa.coeffs();
            const Mat3 R = qa.slerp(f, q[k]).toRotationMatrix();
            const std::vector<double> &x0 = x0_[k];
            std::vector<double> x(x0.size());
            for(size_t i=0; i<x0.size(); i+=3)
            {
                const Vec3 v = R*Vec3(x0[i], x0[i+1], x0[i+2]) + ck;
                x[i] = v(0); x[i+1] = v(1); x[i+2] = v(2);
            }
            double Rr[9], cc[3] = {ck(0), ck(1), ck(2)};
            for(int r=0; r<3; ++r) for(int cl=0; cl<3; ++cl) Rr[3*r+cl] = R(r, cl);
            on_ = w_(c_.body_shapes[k].body, int(x0.size()/3), x0.data(), x.data(), Rr, cc, queue_.front().first, queue_.front().second);
        }
        queue_.pop_front();
    }
    t_ = t;
    cg_ = c;
    q_ = q;
}

}
