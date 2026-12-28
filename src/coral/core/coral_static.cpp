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

#include"coral/core/coral_static.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_rotation.h"
#include"coral/core/coral_fdjac.h"
#include"coral/core/coral_linsolve.h"
#include<algorithm>
#include<cmath>
#include<vector>

namespace coral
{

namespace
{
    using config = model::config;
    config save(const model &m) {return m.save_config();}
    void set(model &m, const config &c, const VecX &dq, double s) {m.set_config(c, dq, s);}

    // residual for the configuration in the model and the scaled multipliers mu
    void residual(model &m, double t, double scale, const VecX &mu, VecX &r, VecX &f, VecX &g, MatX &G, bool hold, bool fd_only=false)
    {
        const int n = m.ndof(), nc = m.ncon();
        m.forces(t, f, fd_only);
        m.constraints(g, G);
        r.resize(n + nc);
        r.head(n) = -f;
        if(nc)
        {
            r.head(n) += scale*G.transpose()*mu;
            r.tail(nc) = scale*g;
        }
        if(hold)
        {
            r.head(6*m.nbody()).setZero();
            r.tail(nc).setZero();
        }
    }
    // the bodies stay where they are: their rows and those of the constraints out of the system
    void hold_bodies(const model &m, std::vector<triplet> &T)
    {
        const int nb = 6*m.nbody(), n = m.ndof(), N = n + m.ncon();
        auto held = [&](int i) {return i < nb || i >= n;};
        T.erase(std::remove_if(T.begin(), T.end(), [&](const triplet &q) {return held(q.row()) || held(q.col());}), T.end());
        for(int i=0; i<N; ++i) if(held(i)) T.emplace_back(i, i, 1.0);
    }
}

// one Newton solve from the configuration in the model; damped: Deuflhard's natural monotonicity
// test on every step, else full Newton steps (stopped when the corrections blow up)
static bool newton(model &m, double t, const static_settings &s, bool damped, double scale, VecX &mu, static_result &res)
{
    const int n = m.ndof(), nc = m.ncon(), N = n + nc;
    VecX r, f, g;
    MatX G;
    std::vector<triplet> T;
    linear_solver lu;
    lu.dense_max = s.dense_max;
    lu.blocks = nc == 0 && m.changing_stiffness();
    config c = save(m);
    const bool tang = m.has_tangents();
    const VecX zero = VecX::Zero(n);
    residual(m, t, scale, mu, r, f, g, G, s.hold_bodies);
    double d0 = -1.0, dprev = 0.0;
    // thin shells: free on the water, nothing but round-off decides their place on it, and the round-off of the membrane
    // forces keeps the corrections from falling to tol; accepted when they stop falling below 1e-6 of the size
    bool shells = false;
    for(const auto &l : m.load_list)
        shells = shells || l->damped_newton();
    struct newton_scope
    {
        const model &m;
        explicit newton_scope(const model &q) : m(q) {for(const auto &l : m.load_list) l->newton_mode(true);}
        ~newton_scope() {for(const auto &l : m.load_list) l->newton_mode(false);}
    } scope(m);
    for(int it=0; it<s.max_iter; ++it)
    {
        // Jacobian: analytic tangents of the loads that have one, the configuration columns of the rest
        // by central differences, multiplier columns exact
        T.clear();
        VecX dq = zero;
        const int nb = m.nbody();
        fd_jacobian(m, T, r,
            [&](int col, double e) {dq(col) = e;},
            [&](VecX &rr) {set(m, c, dq, 1.0); VecX ff, gg; MatX GG; residual(m, t, scale, mu, rr, ff, gg, GG, s.hold_bodies, tang);},
            [&](int col) {return s.fd_eps*(col < 6*nb ? ((col%6) < 3 ? std::max(1.0, std::fabs(c.x[col/6](col%6))) : 1.0)
                                                      : std::max(1.0, std::fabs(c.cq(col - 6*nb))));},
            true, tang);
        set(m, c, zero, 1.0);
        residual(m, t, scale, mu, r, f, g, G, s.hold_bodies);
        if(tang)
            m.tangents(t, -1.0, 0.0, 0.0, T);
        for(int j=0; j<nc; ++j)
            for(int i=0; i<n; ++i)
                if(G(j, i) != 0.0)
                    T.emplace_back(i, n + j, scale*G(j, i));
        if(s.hold_bodies) hold_bodies(m, T);
        lu.compute(N, T);
        const VecX d = -lu.solve(r);
        if(!d.allFinite())
            return false;
        const double dn = d.norm();
        if(d0 < 0.0) d0 = dn;
        if(!damped && dn > 1.0e3*std::max(d0, 1.0e-12))
            return false;
        double a = 1.0;
        if(damped)
        {
            bool ok = false;
            for(int k=0; k<30 && !ok; ++k)
            {
                set(m, c, d.head(n), a);
                VecX r1;
                residual(m, t, scale, VecX(mu + a*d.tail(nc)), r1, f, g, G, s.hold_bodies);
                const VecX db = lu.solve(r1);
                ok = db.allFinite() && db.norm() <= (1.0 - 0.25*a)*dn;
                if(!ok) a *= 0.5;
            }
            if(!ok)
                return false;
        }
        set(m, c, d.head(n), a);
        mu += a*d.tail(nc);
        for(auto &b : m.bodies) b.R = orthonormalize(b.R);
        c = save(m);
        residual(m, t, scale, mu, r, f, g, G, s.hold_bodies);
        ++res.iterations;
        double xmax = 0.0;
        for(const auto &b : m.bodies) xmax = std::max(xmax, b.x.cwiseAbs().maxCoeff());
        const double di = a*m.increment_norm(d.head(n));
        if(di <= s.tol*(1.0 + xmax))
            return true;
        if(shells && it >= 3 && di > 0.5*dprev && di <= 1.0e-6*(1.0 + xmax))
            return true;
        dprev = di;
    }
    return false;
}

// pseudo-transient continuation, for models that both Newton iterations cannot start: steps (K + sigma D) dq = F with D the
// masses of the degrees of freedom, sigma falling with the residual. It creeps downhill where the stiffness is singular or
// jumps (hanging nets, ropes and chains whose start shape carries nothing, contacts just touching, slings at their
// unstretched length), then Newton's method takes over; what no load holds (the yaw of a hook on its wire), where Newton's
// matrix is singular, is settled when the residual has fallen by 1e-8
static bool relax(model &m, double t, const static_settings &s, double scale, VecX &mu, static_result &res)
{
    const int n = m.ndof(), nc = m.ncon(), nb = m.nbody(), N = n + nc;
    VecX D = VecX::Zero(n);
    for(int i=0; i<nb; ++i)
        for(int k=0; k<3; ++k)
        {
            D(6*i + k) = m.body(i).mass;
            D(6*i + 3 + k) = m.body(i).inertia(k, k);
        }
    for(const auto &q : m.point_masses)
        for(int k=0; k<3; ++k)
        {
            D(6*q.body + k) += q.mass;
            D(6*q.body + 3 + k) += q.J(k, k) + q.mass*(q.s.squaredNorm() - q.s(k)*q.s(k));
        }
    std::vector<triplet> Tm;
    m.tangents(t, 0.0, 0.0, -1.0, Tm);
    for(const auto &q : Tm) if(q.row()==q.col()) D(q.row()) += std::max(0.0, q.value());
    for(int i=0; i<n; ++i) if(!(D(i) > 0.0)) D(i) = 1.0;
    // a residual in the units of an acceleration: comparable for light and heavy parts
    auto norm = [&](const VecX &r)
    {
        double a = 0.0;
        for(int i=0; i<n; ++i) a = std::max(a, std::fabs(r(i))/D(i));
        if(nc) a = std::max(a, r.tail(nc).cwiseAbs().maxCoeff()/scale);
        return a;
    };
    const bool tang = m.has_tangents(), slack = m.changing_stiffness();
    const VecX zero = VecX::Zero(n);
    VecX r, f, g;
    MatX G;
    std::vector<triplet> T;
    linear_solver lu;
    lu.dense_max = s.dense_max;
    lu.blocks = nc == 0 && slack;
    residual(m, t, scale, mu, r, f, g, G, s.hold_bodies);
    double e = norm(r), sigma = 100.0;
    const double e0 = std::max(e, 1.0e-30);
    int next = 20, still = 0;
    for(int it=0; it<s.max_relax; ++it)
    {
        config c = save(m);
        T.clear();
        VecX dq = zero;
        fd_jacobian(m, T, r,
            [&](int col, double h) {dq(col) = h;},
            [&](VecX &rr) {set(m, c, dq, 1.0); VecX ff, gg; MatX GG; residual(m, t, scale, mu, rr, ff, gg, GG, s.hold_bodies, tang);},
            [&](int col) {return s.fd_eps*(col < 6*nb ? ((col%6) < 3 ? std::max(1.0, std::fabs(c.x[col/6](col%6))) : 1.0)
                                                      : std::max(1.0, std::fabs(c.cq(col - 6*nb))));},
            true, tang);
        set(m, c, zero, 1.0);
        residual(m, t, scale, mu, r, f, g, G, s.hold_bodies);
        if(tang)
            m.tangents(t, -1.0, 0.0, 0.0, T);
        for(int j=0; j<nc; ++j)
            for(int i=0; i<n; ++i)
                if(G(j, i) != 0.0)
                    T.emplace_back(i, n + j, scale*G(j, i));
        if(s.hold_bodies) hold_bodies(m, T);
        const size_t nt = T.size();
        double en = 0.0;
        VecX r1;
        bool ok = false, first = true;
        for(int k=0; k<12 && !ok; ++k)
        {
            T.resize(nt);
            for(int i=0; i<n; ++i) T.emplace_back(i, i, sigma*D(i));
            lu.compute(N, T);
            const VecX d = -lu.solve(r);
            if(d.allFinite() && m.increment_norm(d.head(n)) < 1.0e3)
            {
                set(m, c, d.head(n), 1.0);
                const VecX mu1 = mu + d.tail(nc);
                residual(m, t, scale, mu1, r1, f, g, G, s.hold_bodies);
                en = norm(r1);
                if(std::isfinite(en) && en < 20.0*e)
                {
                    mu = mu1;
                    ok = true;
                    break;
                }
            }
            set(m, c, zero, 1.0);
            sigma *= 8.0;
            first = false;
        }
        if(!ok)
            return false;
        for(auto &b : m.bodies) b.R = orthonormalize(b.R);
        ++res.iterations;
        // (a step taken back leaves sigma high, and a residual that then hardly changes would keep it there: halved after ten
        // steps in a row that went through at once with nearly the same residual)
        const double ratio = en/std::max(e, 1.0e-300);
        still = first && ratio > 0.9 && ratio < 1.1 ? still + 1 : 0;
        sigma = std::clamp(sigma*(still > 10 ? 0.5 : std::clamp(ratio, 0.3, 2.0)), 1.0e-9, 1.0e8);
        r = r1;
        e = en;
        // a net or fabric without stiffness of its own (not taut) creeps on: at rest when nothing would move faster than
        // s.tol_relax
        if(e < (slack ? s.tol_relax : 1.0e-8*e0))
            return true;
        // Newton from here once the residual has come down, else every now and then
        if(it >= next || e < 1.0e-6*e0)
        {
            next = it + 40;
            const config here = save(m);
            VecX mu1 = mu;
            if(newton(m, t, s, false, scale, mu1, res))
            {
                mu = mu1;
                return true;
            }
            set(m, here, zero, 1.0);
            residual(m, t, scale, mu, r, f, g, G, s.hold_bodies);
        }
    }
    return false;
}

static static_result solve(model &m, double t, const static_settings &s)
{
    static_result res;
    const int n = m.ndof(), nc = m.ncon();
    if(n + nc == 0)
    {
        res.converged = true;
        return res;
    }
    // the rates of a turning rotor, given back after the solve (and kept throughout with keep_rates_during)
    std::vector<std::pair<Vec3,Vec3>> kept;
    for(int b : s.keep_rates)
        kept.emplace_back(m.bodies[b].v, m.bodies[b].w);
    auto give_back = [&]()
    {
        for(size_t k=0; k<s.keep_rates.size(); ++k)
        {
            rigid_body &b = m.bodies[s.keep_rates[k]];
            b.v = kept[k].first; b.w = kept[k].second;
            b.vd.setZero(); b.wd.setZero();
        }
    };
    m.zero_rates();
    if(s.keep_rates_during)
        give_back();
    if(s.hold_bodies)
        for(const auto &l : m.load_list) l->carry_along(m);
    // loads with a state of their own (dynamic mooring lines) follow the trial configurations in their equilibrium
    m.static_begin(t);
    double msum = 0.0;
    for(const auto &b : m.bodies) msum += b.mass;
    const double scale = std::max(1.0, m.nbody() ? msum/m.nbody() : 1.0);
    const config c0 = save(m);
    VecX mu = VecX::Zero(nc);
    // full Newton first (fast for structures: large axial forces after a first step do not matter),
    // the damped variant from the start configuration if it fails
    res.converged = newton(m, t, s, false, scale, mu, res);
    if(!res.converged)
    {
        set(m, c0, VecX::Zero(n), 1.0);
        mu.setZero();
        res.converged = newton(m, t, s, true, scale, mu, res);
    }
    if(!res.converged)
    {
        const config c1 = save(m);
        const VecX mu1 = mu;
        set(m, c0, VecX::Zero(n), 1.0);
        mu.setZero();
        res.converged = relax(m, t, s, scale, mu, res);
        if(!res.converged)
        {
            set(m, c1, VecX::Zero(n), 1.0);
            mu = mu1;
        }
    }
    VecX r, f, g;
    MatX G;
    residual(m, t, scale, mu, r, f, g, G, s.hold_bodies);
    res.residual = n ? r.head(n).cwiseAbs().maxCoeff() : 0.0;
    m.static_end(t);
    give_back();
    if(s.hold_bodies)
        for(const auto &l : m.load_list) l->carry_along(m);
    return res;
}

static_result static_solve(model &m, double t, const static_settings &s)
{
    static_result r = solve(m, t, s);
    int most = 0;
    for(const auto &l : m.load_list) most = std::max(most, l->static_repeats());
    for(int k=0; k<most && r.converged; ++k)
    {
        bool again = false;
        for(const auto &l : m.load_list) again = l->static_refresh(m, t) || again;
        if(!again) break;
        const int n = r.iterations;
        r = solve(m, t, s);
        r.iterations += n;
    }
    return r;
}

}
