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

#include"coral/structure/coral_contact.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_state.h"
#include<algorithm>
#include<cmath>
#include<iostream>
#include<stdexcept>

namespace coral
{

contact_load::contact_load(const model &m, int a, const Vec3 &pa, int b, const contact_surface &s, const contact_law &c,
                           const std::string &name)
    : name_(name), a_(a), b_(b), s_(s), c_(c)
{
    if(a_ == b_)
        throw std::runtime_error("coral::contact_load " + name_ + ": the two sides must be different bodies");
    if(!(s_.n.norm() > 0.0))
        throw std::runtime_error("coral::contact_load " + name_ + ": the normal (axis) must not be zero");
    if(c_.r < 0.0 || c_.mu < 0.0 || c_.chi < 0.0)
        throw std::runtime_error("coral::contact_load " + name_ + ": radius, mu and chi must not be negative");
    if(s_.kind == contact_surface::cone && (!(s_.height > 0.0) || s_.angle < 0.0 || !(s_.angle < 0.5*M_PI) || !(s_.R_seat > 0.0)
                                            || s_.R_seat + s_.height*std::tan(s_.angle) < c_.r))
        throw std::runtime_error("coral::contact_load " + name_ + ": cone: height > 0, seat radius > 0, 0 <= angle < 90 deg, and a "
                                 "mouth wider than the pin");
    const rigid_body &B = m.body(b_);
    sa_ = m.body(a_).to_body(pa);
    s_.p = B.to_body(s_.p);
    s_.n = (B.R.transpose()*s_.n).normalized();
    if(s_.kind == contact_surface::plane && (s_.length > 0.0 || s_.width > 0.0))
    {
        s_.along = B.R.transpose()*s_.along;
        s_.along -= s_.along.dot(s_.n)*s_.n;
        if(!(s_.along.norm() > 1.0e-9))
            throw std::runtime_error("coral::contact_load " + name_ + ": size needs a direction 'along' in the plane");
        s_.along.normalize();
    }
}

void contact_load::initialize(const model &m, double)
{
    // the masses may come from the fluid solver after the set-up
    const double k = std::max(c_.f.stiffness(), c_.f_seat.stiffness());
    if(c_.kt < 0.0) c_.kt = k;
    if(c_.ct < 0.0)
    {
        const double ma = a_ < 0 ? 0.0 : m.body(a_).mass, mb = b_ < 0 ? 0.0 : m.body(b_).mass;
        const double mr = (ma > 0.0 && mb > 0.0) ? ma*mb/(ma + mb) : std::max(ma, mb);
        c_.ct = 2.0*0.2*std::sqrt(c_.kt*mr);
    }
}

// gap, normal (global, on a) and the contact point on the surface
void contact_load::geometry(const model &m, int facet, facet_state &q) const
{
    const rigid_body &B = m.body(b_);
    const Vec3 pa = m.body(a_).point(sa_);
    const Vec3 d = B.to_body(pa) - s_.p;            // in the frame of b
    const double z = d.dot(s_.n);
    Vec3 n = s_.n;
    double dist = z;                                // of p_a from the surface
    q.there = true;
    if(s_.kind == contact_surface::plane)
    {
        if(s_.length > 0.0) q.there = q.there && std::fabs(d.dot(s_.along)) <= 0.5*s_.length;
        if(s_.width > 0.0) q.there = q.there && std::fabs(d.dot(s_.n.cross(s_.along))) <= 0.5*s_.width;
    }
    else
    {
        const Vec3 er = d - z*s_.n;
        const double rho = er.norm();
        const double ca = std::cos(s_.angle), sa = std::sin(s_.angle);
        const double Rw = s_.R_seat + z*std::tan(s_.angle);
        if(facet == 0)
        {
            dist = (Rw - rho)*ca;
            const Vec3 e = rho > 1.0e-12 ? Vec3(er/rho) : Vec3::Zero();     // on the axis: no direction, no contact there
            n = -ca*e + sa*s_.n;
            // the contact point below the mouth, the pin's centre inside of the wall (a point: up to a quarter of the seat)
            q.there = z - c_.r*sa <= s_.height && z > -0.25*s_.R_seat
                      && dist > -(c_.r > 0.0 ? 0.0 : 0.25*s_.R_seat) && rho > 1.0e-12;
        }
        else
            q.there = rho <= std::max(Rw, s_.R_seat) && z > -s_.R_seat;
    }
    q.g = dist - c_.r;
    q.n = B.R*n;
    q.pc = pa - dist*q.n;
}

void contact_load::forces(const model &m, int facet, facet_state &q) const
{
    geometry(m, facet, q);
    q.N = 0.0;
    q.Ft.setZero();
    if(!q.there)
        return;
    const rigid_body &A = m.body(a_), &B = m.body(b_);
    const Vec3 vr = A.point_velocity(A.to_body(q.pc)) - B.point_velocity(B.to_body(q.pc));
    if(q.g < 0.0)
        q.N = std::max(0.0, curve(facet)(-q.g)*(1.0 - c_.chi*vr.dot(q.n)));
    if(c_.mu <= 0.0 || (!static_ && q.N <= 0.0))
        return;
    const Vec3 vt = vr - vr.dot(q.n)*q.n;
    Vec3 F = -c_.ct*vt;
    const anchor &h = h_[facet];
    if(h.on)
    {
        const Vec3 d = A.point(h.sa) - B.point(h.sb);
        F -= c_.kt*(d - d.dot(q.n)*q.n);
    }
    if(static_)
    {
        if(h.on) q.Ft = F;
        return;
    }
    const double lim = c_.mu*q.N, Fn = F.norm();
    q.Ft = Fn > lim ? Vec3(F*(lim/Fn)) : F;
}

void contact_load::eval(const model &m, double, VecX &f) const
{
    for(int k=0; k<nfacet(); ++k)
    {
        facet_state q;
        forces(m, k, q);
        const Vec3 F = q.N*q.n + q.Ft;
        if(F.isZero(0.0))
            continue;
        m.add_force(f, a_, q.pc, F);
        m.add_force(f, b_, q.pc, -F);
    }
}

// the points tied: a's at the contact point, b's so that their distance along the surface is d
void contact_load::set_anchor(const model &m, int facet, const facet_state &q, const Vec3 &d)
{
    anchor &h = h_[facet];
    h.on = true;
    h.sa = m.body(a_).to_body(q.pc);
    h.sb = m.body(b_).to_body(q.pc - d);
}

void contact_load::commit(const model &m, double t, double)
{
    for(int k=0; k<nfacet(); ++k)
    {
        facet_state q;
        forces(m, k, q);
        if(s_.kind == contact_surface::plane && closed_[k] && !q.there && q.g < 0.0 && !told_)
        {
            told_ = true;
            (*m.msg) << "CORAL: contact " << name_ << " left its rectangle (size) while compressed, at t = " << t << " s" << std::endl;
        }
        closed_[k] = q.N > 0.0;
        if(c_.mu <= 0.0)
            continue;
        if(q.N <= 0.0)
        {
            h_[k].on = false;
            continue;
        }
        if(!h_[k].on)
            set_anchor(m, k, q, Vec3::Zero());
        else if(q.Ft.norm() >= c_.mu*q.N*(1.0 - 1.0e-12) && c_.kt > 0.0)
            set_anchor(m, k, q, -q.Ft/c_.kt);           // slides: the spring carries the limit from here on
    }
}

void contact_load::static_mode(const model &m, double, bool on)
{
    if(on)
        initialize(m, 0.0);
    for(int k=0; k<nfacet(); ++k)
    {
        facet_state q;
        geometry(m, k, q);
        if(on)
        {
            if(c_.mu > 0.0 && q.there && q.g < 1.0e-3 && !h_[k].on)
                set_anchor(m, k, q, Vec3::Zero());
        }
        else if(q.g >= 0.0 || c_.mu <= 0.0)
            h_[k].on = false;
    }
    static_ = on;
}

double contact_load::potential(const model &m) const
{
    double W = 0.0;
    for(int k=0; k<nfacet(); ++k)
    {
        facet_state q;
        geometry(m, k, q);
        if(!q.there || q.g >= 0.0)
            continue;
        W += curve(k).work(-q.g);
        if(c_.mu > 0.0 && h_[k].on)
        {
            const Vec3 d = m.body(a_).point(h_[k].sa) - m.body(b_).point(h_[k].sb);
            W += 0.5*c_.kt*(d - d.dot(q.n)*q.n).squaredNorm();
        }
    }
    return W;
}

double contact_load::gap(const model &m, int facet) const
{
    facet_state q;
    geometry(m, facet, q);
    return q.g;
}

double contact_load::normal_force(const model &m, int facet) const
{
    facet_state q;
    forces(m, facet, q);
    return q.N;
}

Vec3 contact_load::friction_force(const model &m, int facet) const
{
    facet_state q;
    forces(m, facet, q);
    return q.Ft;
}

void contact_load::channel_names(std::vector<std::string> &c) const
{
    c.push_back(name_ + "_gap");
    c.push_back(name_ + "_N");
    c.push_back(name_ + "_Ft");
    if(s_.kind == contact_surface::cone)
    {
        c.push_back(name_ + "_seat_gap");
        c.push_back(name_ + "_seat_N");
        c.push_back(name_ + "_offset");
        c.push_back(name_ + "_in");
    }
    else
        c.push_back(name_ + "_E");
}

void contact_load::channel_values(const model &m, double, std::vector<double> &v) const
{
    facet_state q;
    forces(m, 0, q);
    v.push_back(q.g);
    v.push_back(q.N);
    if(s_.kind == contact_surface::cone)
    {
        facet_state t;
        forces(m, 1, t);
        v.push_back((q.Ft + t.Ft).norm());
        v.push_back(t.g);
        v.push_back(t.N);
        const Vec3 d = m.body(b_).to_body(m.body(a_).point(sa_)) - s_.p;
        const double z = d.dot(s_.n), rho = (d - z*s_.n).norm();
        v.push_back(rho);
        v.push_back(z <= s_.height && rho < s_.R_seat + z*std::tan(s_.angle) ? 1.0 : 0.0);
    }
    else
    {
        v.push_back(q.Ft.norm());
        v.push_back(q.there ? c_.f.work(-q.g) : 0.0);
    }
}

void contact_load::save_state(std::vector<double> &v) const
{
    state_out o{v};
    for(int k=0; k<nfacet(); ++k)
    {
        o.b(h_[k].on);
        for(int i=0; i<3; ++i) {o.d(h_[k].sa(i)); o.d(h_[k].sb(i));}
    }
    o.d(c_.kt);
    o.d(c_.ct);
}

bool contact_load::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    for(int j=0; j<nfacet(); ++j)
    {
        in.b(h_[j].on);
        for(int i=0; i<3; ++i) {in.d(h_[j].sa(i)); in.d(h_[j].sb(i));}
    }
    in.d(c_.kt);
    in.d(c_.ct);
    k = in.k;
    return in.ok;
}

}
