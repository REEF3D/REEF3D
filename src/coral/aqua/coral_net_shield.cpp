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

#include"coral/aqua/coral_net_shield.h"
#include"coral/aqua/coral_net.h"
#include<algorithm>
#include<cmath>
#include<cstdint>
#include<unordered_map>

namespace coral
{

void net_shield::add(net_system *s)
{
    if(std::find(nets_.begin(), nets_.end(), s) == nets_.end()) nets_.push_back(s);
}

void net_shield::remove(net_system *s)
{
    nets_.erase(std::remove(nets_.begin(), nets_.end(), s), nets_.end());
}

namespace
{
    // The wake of a net fades over this many widths of the net behind it. Four pens of 50 m in a row, 100 m apart, resolved with
    // NHFLOW (CORAL validation 114): 8 widths fit the loads in a current, 4 those of the second and third pen in waves with current.
    // Taken is the shorter one: those runs have no turbulence in the inflow, and the loads in the lee err to the safe side.
    constexpr double fade = 4.0;
    using Vec2 = Eigen::Vector2d;
    double cross(const Vec2 &a, const Vec2 &b) {return a(0)*b(1) - a(1)*b(0);}
    bool inside(const Vec2 &p, const Vec2 &a, const Vec2 &b, const Vec2 &c)
    {
        const double d1 = cross(b - a, p - a), d2 = cross(c - b, p - b), d3 = cross(a - c, p - c);
        return (d1 >= 0.0 && d2 >= 0.0 && d3 >= 0.0) || (d1 <= 0.0 && d2 <= 0.0 && d3 <= 0.0);
    }
}

void net_shield::update(net_system &s, double t) const
{
    std::fill(s.sh_.begin(), s.sh_.end(), 1.0);
    s.shc_.assign(s.waves_ ? s.panel_.size() : 0, 1.0);
    for(net_system *n : nets_) if(n != &s) n->first_cd(t);
    // the direction of the current: that of the mean over the panels of s
    Vec3 e = Vec3::Zero();
    for(const auto &p : s.panel_) e += s.current_at(s.xc_[p.n[0]](2), t);
    if(e.norm() < 1.0e-9*std::max<size_t>(1, s.panel_.size()))
    {
        // before the current has started: that of its full strength
        e.setZero();
        const double r = s.ramp_;
        s.ramp_ = 0.0;
        for(const auto &p : s.panel_) e += s.current_at(s.xc_[p.n[0]](2), t);
        s.ramp_ = r;
        if(e.norm() < 1.0e-9*std::max<size_t>(1, s.panel_.size()))
            return;
    }
    e.normalize();
    const Vec3 e1 = (std::fabs(e(2)) < 0.9 ? Vec3(Vec3::UnitZ()) : Vec3(Vec3::UnitX())).cross(e).normalized(), e2 = e.cross(e1);
    auto flat = [&](const Vec3 &x) {return Vec2(x.dot(e1), x.dot(e2));};

    // all panels in the plane across the current, sorted into cells of the size of the largest
    // end, L: where its net ends along the current, and the length over which the wake fades behind that
    struct shade {Vec2 q[4]; int np; double s, size, cd, cdc, end, L; const net_system *own; int k;};
    std::vector<shade> all;
    double cell = 1.0e-6;
    for(const net_system *n : nets_)
        for(const auto &part : n->part_)
        {
            const int first = (int)all.size();
            double lo = 1.0e300, hi = -lo, end = hi;
            for(int k=part.p0; k<part.p1; ++k)
            {
                const auto &p = n->panel_[k];
                shade h;
                h.np = p.np;
                Vec3 c = Vec3::Zero();
                for(int i=0; i<p.np; ++i)
                {
                    h.q[i] = flat(n->xc_[p.n[i]]);
                    c += n->xc_[p.n[i]]/p.np;
                    lo = std::min(lo, h.q[i](0));
                    hi = std::max(hi, h.q[i](0));
                    end = std::max(end, n->xc_[p.n[i]].dot(e));
                }
                h.s = c.dot(e);
                h.size = std::sqrt(p.A0);
                h.cd = n->panel_cd(k);
                h.cdc = n->calm_cd(k);
                h.own = n;
                h.k = k;
                for(int i=0; i<p.np; ++i)
                    for(int d=0; d<2; ++d) cell = std::max(cell, std::fabs(h.q[i](d) - h.q[(i+1)%p.np](d)));
                all.push_back(h);
            }
            for(int j=first; j<(int)all.size(); ++j)
            {
                all[j].end = end;
                all[j].L = recovery_ > 0.0 ? recovery_ : fade*(hi - lo);
            }
        }
    auto key = [&](long i, long j) {return ((std::int64_t)i << 32) ^ (std::int64_t)(std::uint32_t)j;};
    std::unordered_map<std::int64_t, std::vector<int>> grid;
    for(int k=0; k<(int)all.size(); ++k)
    {
        Vec2 lo = all[k].q[0], hi = lo;
        for(int i=1; i<all[k].np; ++i) {lo = lo.cwiseMin(all[k].q[i]); hi = hi.cwiseMax(all[k].q[i]);}
        for(long i=(long)std::floor(lo(0)/cell); i<=(long)std::floor(hi(0)/cell); ++i)
            for(long j=(long)std::floor(lo(1)/cell); j<=(long)std::floor(hi(1)/cell); ++j)
                grid[key(i, j)].push_back(k);
    }
    // at 3 x 3 points of the panel: a panel at the edge of a wake is in it with a part of its area
    for(int k=0; k<(int)s.panel_.size(); ++k)
    {
        const auto &p = s.panel_[k];
        const Vec3 &x0 = s.xc_[p.n[0]], &x1 = s.xc_[p.n[1]], &x2 = s.xc_[p.n[2]], &x3 = s.xc_[p.n[p.np==4 ? 3 : 2]];
        double sum = 0.0, sumc = 0.0;
        for(int a=0; a<3; ++a)
            for(int b=0; b<3; ++b)
            {
                const double u = (a + 0.5)/3.0, v = (b + 0.5)/3.0;
                const Vec3 c = (1.0 - u)*((1.0 - v)*x0 + v*x3) + u*((1.0 - v)*x1 + v*x2);
                const Vec2 q = flat(c);
                const double sc = c.dot(e);
                double r = 1.0, rc = 1.0;
                const auto g = grid.find(key((long)std::floor(q(0)/cell), (long)std::floor(q(1)/cell)));
                if(g != grid.end())
                    for(int j : g->second)
                    {
                        const shade &h = all[j];
                        const double ds = sc - h.s;
                        if((h.own == &s && h.k == k) || ds < 0.1*h.size) continue;
                        if(!inside(q, h.q[0], h.q[1], h.q[2]) && !(h.np==4 && inside(q, h.q[0], h.q[2], h.q[3]))) continue;
                        const double f = wake_factor(h.cd), fc = wake_factor(h.cdc), y = sc > h.end ? std::exp(-(sc - h.end)/std::max(h.L, 1.0e-9)) : 1.0;
                        r *= y < 1.0 ? 1.0 - (1.0 - f)*y : f;
                        rc *= 1.0 - (1.0 - fc)*y;
                    }
                sum += r/9.0;
                sumc += rc/9.0;
            }
        s.sh_[k] = sum;
        if(s.waves_) s.shc_[k] = sumc;
    }
}

// ---- the current that waves keep from a net

// Waves raise the mean drag of a net in a current, F = mean of |U + u|(U + u) > U^2, and the momentum for it comes from the
// mean flow alone: the orbital motion only carries the same water to and fro. The current through the net and in its wake
// falls by more than without waves (current blockage: Taylor, Santo & Choo 2013, Ocean Engineering 57):
//   momentum of the mean flow   2 rho Us (U - Us) = F / A
// With the coefficient cd0 = 4 a (1 - a), measured against the undisturbed current, a net in calm water lets Us = (1 - a) U
// through. In waves the deficit U - Us = a U grows by the factor R = (F/Fc) / b, F the mean force over the waves, Fc that of the
// current alone, b = Us/((1 - a) U) the share of the current that is left, b = (1 - a R)/(1 - a), at least such that U/2 goes
// through (the most a stream tube can give); the wake is that of the coefficient cd0 R, at most 2.
// R is one number for a net: the forces are summed over its panels, Fc with the wakes of calm water. A pen of 50 m resolved
// with NHFLOW (CORAL validation 101: three sea states) shows the deficit grow by less than this balance of plane slices,
// as the flow gives way under and beside the net: 'share' of R - 1 brings the mean loads of all three within 3 %.
// F is averaged with the time in which the current passes half the net.
// The orbital motion is not slowed down by the net (its amplitude is small against the net), so that with these coefficients it
// counts 1/(1 - a) times (gain_, towed_velocity).
void net_system::block_current(double t, double dt)
{
    const size_t np = panel_.size();
    if(np == 0 || w_.up.size() != np) return;
    const bool first = mean_.size() != 5*np;
    if(first) {mean_.assign(5*np, 0.0); bl_.assign(np, 1.0); cdw_.assign(np, 0.0); gain_.assign(np, 0.0); cdc_ = cd_;}
    std::vector<double> cd0(np, 0.0);
    for(const part_t &r : part_)
    {
        if(r.p1 <= r.p0) continue;
        // the size of the net: the largest extent of its panels
        Vec3 lo = Vec3::Constant(1.0e300), hi = -lo;
        for(int k=r.p0; k<r.p1; ++k)
            for(int i=0; i<panel_[k].np; ++i) {lo = lo.cwiseMin(x_[panel_[k].n[i]]); hi = hi.cwiseMax(x_[panel_[k].n[i]]);}
        const double D = (hi - lo).maxCoeff();
        double Fm = 0.0, Fc = 0.0, Fb = 0.0;
        for(int k=r.p0; k<r.p1; ++k)
        {
            const panel_t &p = panel_[k];
            if(cover_[k]) continue;
            const int n[4] = {p.n[0], p.n[1], p.n[2], p.np==4 ? p.n[3] : p.n[0]};
            const Vec3 a = 0.5*(x_[n[2]] - x_[n[0]]).cross(x_[n[3]] - x_[n[1]]);
            Vec3 u = w_.up[k];
            double zc = 0.0, z0 = 1.0e300, z1 = -1.0e300;
            for(int i=0; i<p.np; ++i)
            {
                u -= v_[n[i]]/p.np;
                const double z = x_[n[i]](2);
                zc += z/p.np;
                z0 = std::min(z0, z);
                z1 = std::max(z1, z);
            }
            const double f = wet(w_.ep[k], zc, std::max(0.5*(z1 - z0), 1.0e-3 + 0.05*std::sqrt(p.A0)));
            const screen_props s = panel_screen(k);
            const Vec3 U = current_at(zc, t);
            const double Uc = U.norm(), Ui = Uc*(k < (int)shc_.size() ? shc_[k] : 1.0);
            const Vec3 e = Uc > 0.0 ? Vec3(U/Uc) : Vec3(Vec3::Zero());
            // means: the force along the current, the velocity past the panel, the share under water
            double *q = &mean_[5*k];
            const double F = f > 0.0 ? f*screen_force(s, rho_, nu, a, p.A0, towed_velocity(k, u), false).dot(e) : 0.0;
            const double c = first ? 1.0 : dt/(dt + std::min(0.5*D/std::max(Uc, 1.0e-9), 20.0*std::sqrt(D/std::max(g_, 1.0e-9))));
            q[0] += c*(F - q[0]);
            for(int i=0; i<3; ++i) q[1+i] += c*(f*u(i) - q[1+i]);
            q[4] += c*(f - q[4]);
            // the force of the current alone and the coefficient; without a current the coefficient of the orbital motion
            const double fc = Ui < 1.0e-6 || q[4] < 1.0e-3 ? 0.0
                            : q[4]*screen_force(s, rho_, nu, a, p.A0, Ui*e, false, &cd0[k]).dot(e);
            if(fc <= 0.0) {cd0[k] = cd_[k]; continue;}
            Fm += q[0];
            Fc += fc;
            Fb += fc*bl_[k];
        }
        constexpr double share = 0.4;
        const double R = Fc > 0.0 ? 1.0 + share*std::max(0.0, Fm/std::max(Fb, 0.1*Fc) - 1.0) : 1.0;
        for(int k=r.p0; k<r.p1; ++k)
        {
            if(cover_[k]) {cdw_[k] = cdc_[k] = cd_[k]; continue;}
            const double a0 = 0.5*(1.0 - std::sqrt(1.0 - std::min(cd0[k], 0.96)));
            gain_[k] = mean_[5*k+4] > 1.0e-3 ? a0/(1.0 - a0) : 0.0;
            bl_[k] = std::max((1.0 - a0*R)/(1.0 - a0), std::min(1.0, 0.5/(1.0 - a0)));
            cdw_[k] = std::min(2.0, cd0[k]*R);
            cdc_[k] = cd0[k];
        }
    }
}

double pen_factor(const net_system &net, int part, const std::function<Vec3(double)> &current)
{
    const auto &P = net.panels();
    const std::vector<Vec3> &x = net.converged();
    double a = 0.0, s = 0.0;
    for(int j : net.part_panels(part))
    {
        const auto &n = P[j].n;
        const Vec3 c = 0.25*(x[n[0]] + x[n[1]] + x[n[2]] + x[P[j].np==4 ? n[3] : n[2]]);
        if(c(2) > 0.0 || P[j].where != 0) continue;
        const Vec3 u = current(c(2));
        const double U = u.norm();
        if(U < 1.0e-9) return 1.0;
        const Vec3 A = 0.5*(x[n[2]] - x[n[0]]).cross(x[P[j].np==4 ? n[3] : n[0]] - x[n[1]]);
        const double f = -A.dot(u)/U;
        if(f <= 0.0) continue;
        a += f;
        s += f*std::max(0.0, 1.0 - 0.46*net.panel_cd(j));
    }
    return a > 0.0 ? s/a : 1.0;
}

}
