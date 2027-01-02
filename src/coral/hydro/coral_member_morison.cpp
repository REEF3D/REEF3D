/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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

#include"coral/hydro/coral_member_morison.h"
#include"coral/core/coral_model.h"
#include<algorithm>
#include<cmath>

namespace coral
{

member_morison::member_morison(std::shared_ptr<const point_set> pts, const std::vector<std::pair<int,int>> &elements,
                               const member_morison_coef &c, std::shared_ptr<const wave_kinematics> waves, double rho, double g,
                               const Vec3 &current, const std::string &name)
    : name_(name), pts_(std::move(pts)), elem_(elements), c_(c), waves_(std::move(waves)), rho_(rho), g_(g), current_(current)
{
    if(c_.Cm < 0.0)
        c_.Cm = 1.0 + c_.Ca;
    c_.n = std::max(1, c_.n);
    pts_->point_coupling(bodies_, coords_);
    for(const auto &e : elem_) {pidx_.push_back(e.first); pidx_.push_back(e.second);}
    std::sort(bodies_.begin(), bodies_.end());
    bodies_.erase(std::unique(bodies_.begin(), bodies_.end()), bodies_.end());
    bodies_.erase(std::remove(bodies_.begin(), bodies_.end(), -1), bodies_.end());
    std::sort(coords_.begin(), coords_.end());
    coords_.erase(std::unique(coords_.begin(), coords_.end()), coords_.end());
}

void member_morison::init_waterline(const std::vector<Vec3> &P) const
{
    if(wl_init_)
        return;
    wl_init_ = true;
    if(!surface_point())
        return;
    for(size_t ie=0; ie<elem_.size(); ++ie)
    {
        const double za = P[2*ie](2), zb = P[2*ie+1](2);
        if((za <= 0.0 && zb > 0.0) || (zb <= 0.0 && za > 0.0))
            wl_.push_back((int)ie);
    }
}

void member_morison::stencil_gradient(int i6, const Vec3 &pc, double t, const Vec3 &uc, Mat3 &G, Vec3 &slope) const
{
    G.setZero();
    slope.setZero();
    const double h = step();
    for(int q=0; q<3; ++q)
    {
        if(q==1 && c_.plane)
            continue;
        Vec3 up, um, du;
        double pr;
        const Vec3 pp = pc + h*Vec3::Unit(q), pm = pc - h*Vec3::Unit(q);
        waves_->kinematics_at(this, i6 + 2*q, pp, t, up, du, pr);
        waves_->kinematics_at(this, i6 + 2*q + 1, pm, t, um, du, pr);
        const double ep = waves_->elevation_at(this, i6 + 2*q, pp, t), em = waves_->elevation_at(this, i6 + 2*q + 1, pm, t);
        const double bp = waves_->bed_at(this, i6 + 2*q, pp), bm = waves_->bed_at(this, i6 + 2*q + 1, pm);
        const bool wp = pp(2) < ep && !(pp(2) < bp), wm = pm(2) < em && !(pm(2) < bm);
        if(wp && wm) G.col(q) = (up - um)/(2.0*h);
        else if(wp) G.col(q) = (up - uc)/h;
        else if(wm) G.col(q) = (uc - um)/h;
        if(q < 2)
            slope(q) = (ep - em)/(2.0*h);
    }
}

void member_morison::init_ends(const std::vector<Vec3> &P) const
{
    if(ends_init_)
        return;
    ends_init_ = true;
    ends_.clear();
    const int ne = (int)elem_.size();
    for(int ie=0; ie<ne; ++ie)
        for(int k=0; k<2; ++k)
        {
            const int pi = k==0 ? elem_[ie].first : elem_[ie].second;
            const Vec3 &p = P[2*ie + k];
            const double tol = 1.0e-9*std::max(1.0, (P[2*ie+1] - P[2*ie]).norm());
            bool shared = false;
            for(int je=0; je<ne && !shared; ++je)
                for(int q=0; q<2 && !shared; ++q)
                    if(je != ie && ((q==0 ? elem_[je].first : elem_[je].second)==pi || (P[2*je + q] - p).norm() <= tol))
                        shared = true;
            if(shared)
                continue;
            // a face only where the end is in the water at the set-up: not at the seabed (a pile in the soil), not at
            // the still water level (a member whose loads stop there, its structure going on above). The set-up
            // position decides, so that an end at z = 0 stays out when the structure settles a few millimetres
            const double zb = c_.seabed, band = 1.0e-3*std::max(c_.D, 1.0);
            if((zb==zb && p(2) <= zb + band) || p(2) >= -band)
                continue;
            ends_.emplace_back(ie, k);
        }
}

// sink(point a, point b, weight b, point, force)
template<class Sink>
void member_morison::strips(const model &m, double t, Sink sink, bool points) const
{
    const double A = 0.25*M_PI*c_.D*c_.D;
    std::vector<Vec3> P, V, Ac;
    pts_->point_states(m, pidx_, P, V, Ac);
    init_waterline(P);
    init_ends(P);
    const int ns = (int)elem_.size()*c_.n;
    const bool st = stencil();
    for(size_t ie=0; ie<elem_.size(); ++ie)
    {
        const auto &el = elem_[ie];
        const Vec3 &pa = P[2*ie], &va = V[2*ie], &aa = Ac[2*ie], &pb = P[2*ie+1], &vb = V[2*ie+1], &ab = Ac[2*ie+1];
        const Vec3 d = pb - pa;
        const double Le = d.norm();
        if(Le <= 0.0)
            continue;
        const Vec3 e = d/Le;
        auto normal = [&](const Vec3 &v) {return Vec3(v - v.dot(e)*e);};
        for(int i=0; i<c_.n; ++i)
        {
            // the strip from s0 to s1; at the free surface only its wet part (elevation at the strip centre),
            // so that the load changes continuously as the surface moves along the member
            double s0 = (double)i/c_.n, s1 = (i + 1.0)/c_.n;
            const Vec3 pm = (1.0 - 0.5*(s0 + s1))*pa + 0.5*(s0 + s1)*pb;
            const int ik = (int)ie*c_.n + i;       // index of the strip for a sampled wave source
            const double eta = waves_ && !c_.wet_to_swl ? waves_->elevation_at(this, ik, pm, t) : 0.0;
            const double z0 = pa(2) + s0*d(2), z1 = pa(2) + s1*d(2);
            if(z0 > eta && z1 > eta)
                continue;
            if(z0 > eta || z1 > eta)
            {
                const double sw = s0 + (eta - z0)/(z1 - z0)*(s1 - s0);   // where the surface cuts the strip
                if(z0 > eta) s0 = sw; else s1 = sw;
            }
            // in the soil: no load below the seabed
            const double zb = c_.seabed;
            if(zb==zb)
            {
                const double za = pa(2) + s0*d(2), zc = pa(2) + s1*d(2);
                if(za < zb && zc < zb)
                    continue;
                if(za < zb || zc < zb)
                {
                    const double sb = s0 + (zb - za)/(zc - za)*(s1 - s0);
                    if(za < zb) s0 = sb; else s1 = sb;
                }
            }
            const double s = 0.5*(s0 + s1), L = Le*(s1 - s0);
            if(L <= 0.0)
                continue;
            const Vec3 p = (1.0 - s)*pa + s*pb;
            const Vec3 us = (1.0 - s)*va + s*vb, as = (1.0 - s)*aa + s*ab;
            Vec3 uw = Vec3::Zero(), aw = Vec3::Zero();
            double pr = 0.0;
            if(waves_)
                waves_->kinematics_at(this, ik, p, t, uw, aw, pr);
            Vec3 fx = Vec3::Zero();
            if(higher() && waves_)
            {
                Mat3 G;
                Vec3 sl;
                if(st) stencil_gradient(ns + 6*ik, pm, t, uw, G, sl);
                else waves_->gradients(p, t, G, sl);
                const Vec3 uf = uw + current_;
                aw += G*uf;                                            // the particle acceleration
                if(c_.model != slender_model::lagrangian)
                    fx = rho_*A*c_.Ca*e.dot(G*e)*normal(uf);           // axial divergence
            }
            const Vec3 ur = normal(uw + current_ - us);
            Vec3 f = L*(rho_*A*c_.Cm*normal(aw) - rho_*A*c_.Ca*normal(as) + 0.5*rho_*c_.Cd*c_.D*ur.norm()*ur + fx);
            if(c_.buoyancy)
            {
                // Archimedes: rho g A per length upwards; wall_pressure: the pressure on the wall only, its component
                // normal to the axis (the end faces below), so that the axial force is the wall's
                if(c_.wall_pressure)
                    f += rho_*g_*A*L*Vec3(Vec3::UnitZ() - e(2)*e);
                else
                    f(2) += rho_*g_*A*L;
            }
            sink(el.first, el.second, s, p, f);
        }
        // wall_pressure: the faces at the member's ends, where they are in the water (below the still water level, above
        // the seabed): the hydrostatic pressure p = -rho g z and Cp_end times the waves' dynamic pressure (HydroDyn's
        // AxCp), p A pushing into the member; at a node where two members meet they cancel
        if(c_.buoyancy && c_.wall_pressure && ie < c_.inner_water.size() && c_.inner_water[ie] > 0.0)
        {
            // the inner water's weight (half on each node, as its mass) carried by the pressure under it
            const double w = 0.5*c_.inner_water[ie]*g_;
            sink(el.first, el.second, 0.0, pa, Vec3(0.0, 0.0, w));
            sink(el.first, el.second, 1.0, pb, Vec3(0.0, 0.0, w));
        }
        const bool wallp = c_.buoyancy && c_.wall_pressure;
        if(wallp || (c_.end_pressure && c_.Cp_end != 0.0 && waves_))
            for(const auto &en : ends_)
            {
                if(en.first != (int)ie)
                    continue;
                const int k = en.second;
                const Vec3 &pf = k==0 ? pa : pb;
                double pr = wallp ? -rho_*g_*pf(2) : 0.0;
                if(c_.Cp_end != 0.0 && waves_)
                {
                    Vec3 uf, af;
                    double prho = 0.0;
                    waves_->kinematics(pf, t, uf, af, prho);
                    pr += c_.Cp_end*rho_*prho;
                }
                const double Aend = wallp ? A - 0.25*M_PI*c_.Din*c_.Din : A;    // flooded, open to the sea: the annulus
                sink(el.first, el.second, (double)k, pf, Vec3((k==0 ? 1.0 : -1.0)*pr*Aend*e));
            }
    }
    if(!points || !surface_point() || !waves_)
        return;
    // the point force at the free surface (rainey) or the still water level (kf) of each member crossing z = 0
    const int w0 = ns + (st ? 6*ns : 0);
    for(size_t iw=0; iw<wl_.size(); ++iw)
    {
        const int ie = wl_[iw];
        const auto &el = elem_[ie];
        const Vec3 &pa = P[2*ie], &pb = P[2*ie+1];
        const Vec3 d = pb - pa;
        const double Le = d.norm();
        if(Le <= 0.0 || std::fabs(d(2)) < 1.0e-9*Le)
            continue;
        const Vec3 e = d/Le;
        auto normal = [&](const Vec3 &v) {return Vec3(v - v.dot(e)*e);};
        const double sw0 = -pa(2)/d(2);
        if(sw0 < 0.0 || sw0 > 1.0)
            continue;
        const Vec3 p0 = pa + sw0*d;
        const int iwc = w0 + 7*(int)iw;
        Vec3 u0, du0, slope;
        double pr, eta;
        Mat3 G;
        if(st)
        {
            // sampled: z = 0 in a crest, the surface in a trough; the first-order Taylor step to the other level
            Vec3 us, dus;
            waves_->kinematics_at(this, iwc, p0, t, us, dus, pr);
            eta = waves_->elevation_at(this, iwc, p0, t);
            stencil_gradient(iwc + 1, p0, t, us, G, slope);
            u0 = eta < 0.0 ? Vec3(us - eta*G.col(2)) : us;
            du0 = dus;
            const Vec3 ue = eta < 0.0 ? us : Vec3(us + eta*G.col(2));
            if(c_.model == slender_model::rainey)
            {
                const double se = std::clamp((eta - pa(2))/d(2), 0.0, 1.0);
                const Vec3 un = normal(ue + current_);
                sink(el.first, el.second, se, pa + se*d, Vec3(-0.5*rho_*A*c_.Ca*un.squaredNorm()*normal(slope)));
                continue;
            }
        }
        else
        {
            // a wave source with gradients (linear waves): z = 0 kinematics, at z = eta in a trough
            waves_->kinematics(p0, t, u0, du0, pr);
            waves_->gradients(p0, t, G, slope);
            eta = waves_->elevation(p0(0), p0(1), t);
            if(c_.model == slender_model::rainey)
            {
                Vec3 ue = u0, due;
                if(eta < 0.0)
                {
                    Vec3 pe = p0;
                    pe(2) = eta;
                    waves_->kinematics(pe, t, ue, due, pr);
                }
                const double se = std::clamp((eta - pa(2))/d(2), 0.0, 1.0);
                const Vec3 un = normal(ue + current_);
                sink(el.first, el.second, se, pa + se*d, Vec3(-0.5*rho_*A*c_.Ca*un.squaredNorm()*normal(slope)));
                continue;
            }
        }
        // kf: F_psi = rho A Ca (4/g) |u_n|^2 (du/dt)_n at z = 0
        const Vec3 un = normal(u0 + current_);
        sink(el.first, el.second, sw0, p0, Vec3(rho_*A*c_.Ca*4.0/g_*un.squaredNorm()*normal(du0)));
    }
}

void member_morison::eval(const model &m, double t, VecX &f) const
{
    strips(m, t, [&](int a, int b, double s, const Vec3&, const Vec3 &F)
    {
        pts_->add_point_force(m, a, (1.0 - s)*F, f);
        pts_->add_point_force(m, b, s*F, f);
    });
}

void member_morison::kinematics_points(const model &m, const void *source, std::vector<Vec3> &pts) const
{
    // the centres of the whole strips; with a stencil six neighbours each; the waterline points (and their stencil)
    if(waves_.get() != source)
        return;
    std::vector<Vec3> P, V, Ac;
    pts_->point_states(m, pidx_, P, V, Ac);
    init_waterline(P);
    const bool st = stencil();
    const double h = step();
    auto six = [&](const Vec3 &c)
    {
        for(int q=0; q<3; ++q)
        {
            pts.push_back(c + h*Vec3::Unit(q));
            pts.push_back(c - h*Vec3::Unit(q));
        }
    };
    std::vector<Vec3> centres;
    for(size_t ie=0; ie<elem_.size(); ++ie)
        for(int i=0; i<c_.n; ++i)
        {
            const double s = (i + 0.5)/c_.n;
            centres.push_back((1.0 - s)*P[2*ie] + s*P[2*ie+1]);
        }
    pts.insert(pts.end(), centres.begin(), centres.end());
    if(st)
        for(const Vec3 &c : centres)
            six(c);
    if(surface_point())
        for(int ie : wl_)
        {
            const Vec3 &pa = P[2*ie], &pb = P[2*ie+1];
            const double sw0 = std::clamp(-pa(2)/(pb(2) - pa(2)), 0.0, 1.0);
            const Vec3 p0 = pa + sw0*(pb - pa);
            pts.push_back(p0);
            if(st) six(p0);
            else for(int j=0; j<6; ++j) pts.push_back(p0);
        }
}

void member_morison::total(const model &m, double t, Vec3 &F, Vec3 &M) const
{
    F.setZero();
    M.setZero();
    strips(m, t, [&](int, int, double, const Vec3 &p, const Vec3 &f) {F += f; M += p.cross(f);});
}

Vec3 member_morison::point_force(const model &m, double t) const
{
    Vec3 Ft = Vec3::Zero(), Fs = Vec3::Zero();
    strips(m, t, [&](int, int, double, const Vec3&, const Vec3 &f) {Ft += f;});
    strips(m, t, [&](int, int, double, const Vec3&, const Vec3 &f) {Fs += f;}, false);
    return Ft - Fs;
}

void member_morison::channel_names(std::vector<std::string> &c) const
{
    for(const char *d : {"Fx", "Fy", "Fz", "Mx", "My", "Mz"})
        c.push_back(name_ + "_" + d);
    if(surface_point())
        for(const char *d : {"Fpx", "Fpy", "Fpz"})
            c.push_back(name_ + "_" + d);
}

void member_morison::channel_values(const model &m, double t, std::vector<double> &v) const
{
    Vec3 F, M;
    total(m, t, F, M);
    for(int i=0; i<3; ++i) v.push_back(F(i));
    for(int i=0; i<3; ++i) v.push_back(M(i));
    if(surface_point())
    {
        const Vec3 Fp = point_force(m, t);
        for(int i=0; i<3; ++i) v.push_back(Fp(i));
    }
}

}
