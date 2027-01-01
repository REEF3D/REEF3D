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

#include"coral/core/coral_timeint.h"
#include"coral/core/coral_state.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_rotation.h"
#include"coral/core/coral_fdjac.h"
#include"coral/core/coral_linsolve.h"
#include<algorithm>
#include<cmath>
#include<cstdio>
#include<limits>

namespace coral
{

timeint::timeint(const timeint_settings &s) : set_(s)
{
    const double r = std::max(0.0, std::min(1.0, s.rho_inf));
    am_ = (2.0*r - 1.0)/(r + 1.0);
    af_ = r/(r + 1.0);
    gam_ = 0.5 + af_ - am_;
    beta_ = 0.25*(gam_ + 0.5)*(gam_ + 0.5);
    lu_.dense_max = s.dense_max;
}

void timeint::store(const model &m)
{
    const int nb = m.nbody(), nq = m.ncoord();
    xn_.resize(nb);
    Rn_.resize(nb);
    nun_.resize(6*nb + nq);
    for(int i=0; i<nb; ++i)
    {
        const rigid_body &b = m.bodies[i];
        xn_[i] = b.x;
        Rn_[i] = b.R;
        nun_.segment<3>(6*i) = b.v;
        nun_.segment<3>(6*i+3) = b.w;
    }
    cqn_ = m.cq;
    if(nq)
        nun_.tail(nq) = m.cv;
}

void timeint::restore(model &m) const
{
    for(int i=0; i<m.nbody(); ++i)
    {
        rigid_body &b = m.bodies[i];
        b.x = xn_[i];
        b.R = Rn_[i];
        b.v = nun_.segment<3>(6*i);
        b.w = nun_.segment<3>(6*i+3);
        b.vd = dnun_.segment<3>(6*i);
        b.wd = dnun_.segment<3>(6*i+3);
    }
    const int nq = m.ncoord();
    if(nq)
    {
        m.cq = cqn_;
        m.cv = nun_.tail(nq);
        m.ca = dnun_.tail(nq);
    }
}

// state at t_{n+1} from the trial dnu_{n+1}
void timeint::trial(model &m, const VecX &dnu, double h) const
{
    const VecX a1 = ((1.0 - af_)*dnu + af_*dnun_ - am_*an_)/(1.0 - am_);
    const VecX nu1 = nun_ + h*((1.0 - gam_)*an_ + gam_*a1);
    const VecX dq = h*nun_ + h*h*((0.5 - beta_)*an_ + beta_*a1);
    for(int i=0; i<m.nbody(); ++i)
    {
        rigid_body &b = m.bodies[i];
        b.x = xn_[i] + dq.segment<3>(6*i);
        b.R = Rn_[i]*exp_so3(dq.segment<3>(6*i+3));
        b.v = nu1.segment<3>(6*i);
        b.w = nu1.segment<3>(6*i+3);
        b.vd = dnu.segment<3>(6*i);
        b.wd = dnu.segment<3>(6*i+3);
    }
    const int nq = m.ncoord();
    if(nq)
    {
        m.cq = cqn_ + dq.tail(nq);
        m.cv = nu1.tail(nq);
        m.ca = dnu.tail(nq);
    }
}

void timeint::residual(model &m, double t1, double h, const VecX &u, VecX &r, bool fd_only)
{
    const int n = m.ndof(), nc = (int)u.size() - n;
    trial(m, u.head(n), h);
    m.forces(t1, f_, fd_only);
    m.inertia_forces(in_);
    m.constraints(g_, G_);
    r.resize(n + nc);
    r.head(n) = in_ - f_;
    if(nc)
    {
        r.head(n) += scale_*G_.transpose()*u.tail(nc);
        r.tail(nc) = scale_*g_/(beta_*h*h);
    }
}

// t0: positions and velocities given, G dnu = -c (c = dG/dt nu)
void timeint::residual_initial(model &m, double t0, const VecX &c, const VecX &u, VecX &r, bool fd_only)
{
    const int n = m.ndof(), nc = (int)u.size() - n;
    for(int i=0; i<m.nbody(); ++i)
    {
        m.bodies[i].vd = u.segment<3>(6*i);
        m.bodies[i].wd = u.segment<3>(6*i+3);
    }
    if(m.ncoord())
        m.ca = u.segment(6*m.nbody(), m.ncoord());
    m.forces(t0, f_, fd_only);
    m.inertia_forces(in_);
    m.constraints(g_, G_);
    r.resize(n + nc);
    r.head(n) = in_ - f_;
    if(nc)
    {
        r.head(n) += scale_*G_.transpose()*u.tail(nc);
        r.tail(nc) = scale_*(G_*u.head(n) + c);
    }
}

void timeint::build_jacobian(model &m, double t1, double h, const VecX &u, const VecX &r, bool initial, const VecX &c)
{
    const int n = m.ndof(), N = (int)u.size(), nc = N - n, nb = m.nbody();
    const bool tang = m.has_tangents();
    // nets and ropes in the model (load::changing_stiffness): their analytic tangents are new in every Jacobian, the
    // finite differences of the other loads (each many evaluations, e.g. of dynamic mooring lines) are kept while
    // Newton's method converges with them
    const bool keep = !initial && tang && m.changing_stiffness();
    T_.clear();
    VecX up = u, rp, r0;
    auto res = [&](const VecX &uu, VecX &rr)
    {
        if(initial) residual_initial(m, t1, c, uu, rr, tang);
        else residual(m, t1, h, uu, rr, tang);
    };
    // finite differences of the loads without an analytic tangent (and of inertia and constraints)
    const bool kept = keep && fd_ok_ && fd_h_ == h;
    if(kept)
        T_ = Tfd_;
    else
    {
        if(tang)
            res(u, r0);
        // a perturbed acceleration moves a body by beta h^2 times it: below steps of 1 ms that would be lost in the round-off of
        // its position (singular Jacobian with joints), so the perturbation grows
        const double small = !initial && h > 0.0 && h < 1.0e-3 ? 1.0e-6/(h*h) : 1.0;
        fd_jacobian(m, T_, tang ? r0 : r,
            [&](int col, double e) {up(col) = u(col) + e;},
            [&](VecX &rr) {res(up, rr);},
            [&](int col) {return set_.fd_eps*small*std::max(1.0, std::fabs(u(col)));},
            false, tang);
        if(keep)
        {
            Tfd_ = T_;
            fd_ok_ = true;
            fd_h_ = h;
        }
    }
    // restore the work arrays of the unperturbed state (all loads), unless nothing has been perturbed
    VecX rr;
    if(initial)
        residual_initial(m, t1, c, u, rr);
    else if(!kept)
        residual(m, t1, h, u, rr);
    // analytic tangents: d/d dnu of -F = -(cq dF/dq + cv dF/dnu + ca dF/dnu'), with dq/d dnu = beta h^2 c,
    // dnu/d dnu = gamma h c (c = (1 - alpha_f)/(1 - alpha_m)) and the loads see dnu itself as the
    // acceleration (ca = 1); rotation columns through the tangent operator of the trial increment
    // (R = R_n exp(dq): R exp(T(dq) d(dq)))
    if(tang)
    {
        const double cf = initial ? 0.0 : (1.0 - af_)/(1.0 - am_);
        const double cK = initial ? 0.0 : -beta_*h*h*cf, cC = initial ? 0.0 : -gam_*h*cf, cM = -1.0;
        // velocity and acceleration parts directly
        m.tangents(t1, 0.0, cC, cM, T_);
        // configuration part: rotation columns through the tangent operator of the trial increment
        if(cK != 0.0)
        {
            const VecX a1 = ((1.0 - af_)*u.head(n) + af_*dnun_ - am_*an_)/(1.0 - am_);
            const VecX dq = h*nun_ + h*h*((0.5 - beta_)*an_ + beta_*a1);
            std::vector<Mat3> Tr(nb);
            for(int i=0; i<nb; ++i)
                Tr[i] = tangent_so3(dq.segment<3>(6*i+3));
            std::vector<triplet> &K = K_;
            K.clear();
            m.tangents(t1, cK, 0.0, 0.0, K);
            for(const auto &t : K)
            {
                const int col = t.col();
                if(col < 6*nb && col%6 >= 3)
                {
                    const int i = col/6, k = col%6 - 3;
                    for(int j=0; j<3; ++j)
                        if(Tr[i](k, j) != 0.0 || lu_.blocks)       // (the block solver keeps its analysis)
                            T_.emplace_back(t.row(), 6*i+3+j, t.value()*Tr[i](k, j));
                }
                else
                    T_.push_back(t);
            }
        }
    }
    // lambda columns are exact
    if(nc)
        for(int j=0; j<nc; ++j)
            for(int i=0; i<n; ++i)
                if(G_(j, i) != 0.0)
                    T_.emplace_back(i, n + j, scale_*G_(j, i));
    lu_.compute(N, T_);
    jac_ok_ = true;
    jac_h_ = h;
    ++stats.jacobians;
}

void timeint::initialize(model &m, double t0)
{
    m.initialize(t0);
    const int n = m.ndof(), nc = m.ncon();

    double msum = 0.0;
    for(const auto &b : m.bodies)
        msum += b.mass;
    scale_ = std::max(1.0, m.nbody() ? msum/m.nbody() : 1.0);

    store(m);
    dnun_.setZero(n);
    an_.setZero(n);
    lam_.setZero(nc);
    if(n + nc == 0) return;      // only loads (rigid nets): nothing to solve

    // c = d/ds [G(q o exp(s nu)) nu] at s = 0, by central differences
    VecX c = VecX::Zero(nc);
    if(nc)
    {
        const double vmax = nun_.cwiseAbs().maxCoeff();
        if(vmax > 0.0)
        {
            const double ds = 1.0e-5/vmax;
            VecX gp, gm;
            MatX Gp, Gm;
            for(int sgn=-1; sgn<=1; sgn+=2)
            {
                for(int i=0; i<m.nbody(); ++i)
                {
                    rigid_body &b = m.bodies[i];
                    b.x = xn_[i] + sgn*ds*b.v;
                    b.R = Rn_[i]*exp_so3(sgn*ds*b.w);
                }
                if(sgn<0) m.constraints(gm, Gm);
                else      m.constraints(gp, Gp);
            }
            for(int i=0; i<m.nbody(); ++i)
            {
                m.bodies[i].x = xn_[i];
                m.bodies[i].R = Rn_[i];
            }
            c = (Gp - Gm)*nun_/(2.0*ds);
        }
    }

    VecX u = VecX::Zero(n + nc), r, du;
    for(int it=0; it<set_.max_iter; ++it)
    {
        residual_initial(m, t0, c, u, r);
        build_jacobian(m, t0, 0.0, u, r, true, c);
        du = -lu_.solve(r);
        u += du;
        if(du.head(n).cwiseAbs().maxCoeff() <= set_.tol*(1.0 + u.head(n).cwiseAbs().maxCoeff()))
            break;
    }
    residual_initial(m, t0, c, u, r);
    dnun_ = u.head(n);
    an_ = dnun_;
    lam_ = scale_*u.tail(nc);
    if(m.ncoord())
        m.ca = dnun_.tail(m.ncoord());
    jac_ok_ = false;
    fd_ok_ = false;
    if(nc)
        stats.max_constraint = std::max(stats.max_constraint, g_.cwiseAbs().maxCoeff());
}

// Newton has converged when the increment of dnu changes positions and velocities by less than
// tol (relative to 1 + the largest position and velocity): the accelerations themselves carry the
// round-off of the positions amplified by 1/(beta h^2) through the constraints
bool timeint::converged(const model &m, double ddnu, double h) const
{
    const double c = (1.0 - af_)/(1.0 - am_);
    double xmax = 0.0, vmax = 0.0;
    for(const auto &b : m.bodies)
    {
        xmax = std::max(xmax, b.x.cwiseAbs().maxCoeff());
        vmax = std::max(vmax, std::max(b.v.cwiseAbs().maxCoeff(), b.w.cwiseAbs().maxCoeff()));
    }
    return beta_*h*h*c*ddnu <= set_.tol*(1.0 + xmax) && gam_*h*c*ddnu <= set_.tol*(1.0 + vmax);
}

bool timeint::stagnated(const model &m, double ddnu, double h) const
{
    const double c = (1.0 - af_)/(1.0 - am_);
    double xmax = 0.0;
    for(const auto &b : m.bodies)
        xmax = std::max(xmax, b.x.cwiseAbs().maxCoeff());
    return beta_*h*h*c*ddnu <= 1.0e-9*(1.0 + xmax);
}

// 1/mass of the degrees of freedom: the weights of the residual in the line search
void timeint::weights(const model &m, double t)
{
    const int n = m.ndof(), nc = m.ncon(), nb = m.nbody();
    wr_.setZero(n + nc);
    for(int i=0; i<nb; ++i)
        for(int k=0; k<3; ++k)
        {
            wr_(6*i + k) = m.body(i).mass;
            wr_(6*i + 3 + k) = m.body(i).inertia(k, k);
        }
    std::vector<triplet> T;
    m.tangents(t, 0.0, 0.0, -1.0, T);
    for(const auto &q : T) if(q.row()==q.col()) wr_(q.row()) += std::max(0.0, q.value());
    for(int i=0; i<n; ++i) wr_(i) = wr_(i) > 0.0 ? 1.0/wr_(i) : 1.0;
    for(int i=0; i<nc; ++i) wr_(n + i) = 1.0/scale_;
}

bool timeint::step(model &m, double t, double h)
{
    if(!solve(m, t, h))
        return false;
    accept(m, t, h);
    return true;
}

bool timeint::advance(model &m, double t, double h)
{
    if(step(m, t, h))
        return true;
    // in 64ths of h: i done, k the sub-step
    const int n = 64;
    for(int i=0, k=n/2; i<n;)
    {
        if(step(m, t + i*h/n, k*h/n))
            i += k;
        else if((k /= 2)==0)
            return false;
    }
    return true;
}

void timeint::retry(model &m)
{
    restore(m);
    warm_ = true;
}

void timeint::jump(model &m, const VecX &da)
{
    if(da.size() != dnun_.size()) return;
    dnun_ += da;
    an_ += da;
    restore(m);
}

void timeint::accept(model &m, double t, double h)
{
    const int n = m.ndof(), nc = m.ncon();
    const VecX dnu1 = u_.head(n);
    an_ = ((1.0 - af_)*dnu1 + af_*dnun_ - am_*an_)/(1.0 - am_);
    dnun_ = dnu1;
    lam_ = scale_*u_.tail(nc);
    for(auto &b : m.bodies)
        b.R = orthonormalize(b.R);
    store(m);
    m.commit(t + h, h);
    ++stats.steps;
    if(nc)
    {
        m.constraints(g_, G_);
        stats.max_constraint = std::max(stats.max_constraint, g_.cwiseAbs().maxCoeff());
    }
}

bool timeint::solve(model &m, double t, double h)
{
    const int n = m.ndof(), nc = m.ncon();
    const double t1 = t + h;
    const VecX c;
    VecX u(n + nc), r, du;
    if(n + nc == 0)
    {
        u_.resize(0);
        return true;
    }

    const bool changing = m.changing_stiffness();
    // nets and ropes: few neighbours per node, the sparse factorization is the faster one much earlier
    lu_.dense_max = changing ? std::min(set_.dense_max, 60) : set_.dense_max;
    lu_.blocks = changing && nc == 0;
    fail_.clear();

    // attempt 0: modified Newton (Jacobian kept while it converges fast), attempt 1: full Newton, attempt 2 (models that
    // ask for it, load::damped_newton: thin shells, whose membrane is far stiffer than their bending): full Newton with
    // the steps shortened by Deuflhard's natural monotonicity test, as the static equilibrium
    bool damp = false;
    for(const auto &l : m.load_list)
        damp = damp || l->damped_newton();
    // the Jacobian belongs to its step size; the many unknowns of shells in step with a fluid whose step changes a little
    // every time: kept within 5 % (Newton then converges with a factor of the same size, or it is built anew)
    // nets and ropes: anew in every step, but not when a coupling repeats the step with other loads (retry)
    if((damp ? std::fabs(h - jac_h_) > 0.05*h : jac_h_!=h) || (changing && !(warm_ && u_.size()==n + nc)))
        jac_ok_ = false;
    struct newton_scope
    {
        const model &m;
        explicit newton_scope(const model &q) : m(q) {for(const auto &l : m.load_list) l->newton_mode(true);}
        ~newton_scope() {for(const auto &l : m.load_list) l->newton_mode(false);}
    } scope(m);
    // nets, ropes and fabric in their attempt 2: full Newton with a line search along the increment du to du.r = 0. The
    // residual is the gradient of a convex energy (they only pull), so that this finds its way between slack and taut
    // where halving the step for a smaller residual runs in a circle
    bool search = changing && !damp && !warm_;
    for(const auto &l : m.load_list)
        search = search && l->search_first();
    for(int round=0; round<(damp || changing ? 3 : 2); ++round)
    {
        // nets and ropes: attempt 2 first, it needs half the iterations, then the others
        const int attempt = search ? (round + 2)%3 : round;
        const bool full = set_.full_newton || attempt>=1;
        if(round > 0)
        {
            if(set_.full_newton && attempt==1) continue;
            restore(m);
            jac_ok_ = false;
            fd_ok_ = false;
            ++stats.retries;
            for(const auto &l : m.load_list) l->newton_mode(true);      // forgets the iterates of the failed attempt
        }
        if(round==0 && warm_ && u_.size()==n + nc)
            u = u_;
        else
        {
            // start: the accelerations of the last step; thin shells: those that keep the smoother a of the scheme, as the
            // accelerations of a light sheet can alternate from step to step; twines and ropes: their light nodes shake with
            // accelerations that would carry them far off as a first guess, the velocity of the last step instead
            // (a_{n+1} = -(1 - gamma)/gamma a_n)
            u.head(n) = dnun_;
            if(damp) u.head(n) = (an_ - af_*dnun_)/(1.0 - af_);
            if(changing) u.head(n) = ((1.0 - am_)*(-(1.0 - gam_)/gam_)*an_ + am_*an_ - af_*dnun_)/(1.0 - af_);
            if(nc) u.tail(nc) = lam_/scale_;
        }
        warm_ = false;

        bool conv = false;
        double dprev = 0.0, rprev = 0.0, r0 = 0.0;
        VecX back;                 // u before the last increment (line search)
        VecX best;                 // the iterate with the smallest increment dbest (attempt 2 of nets and fabric)
        double dbest = 1.0e300;
        // for the message of a failed step: the increments, the reason and the degree of freedom
        std::vector<double> hist;
        const char *why = nullptr;
        int bad = -1;
        bool known = false;        // r is that of u already (the last one of the line search)
        const int nit = (changing || attempt==2 ? 2 : 1)*set_.max_iter;
        for(int it=0; it<nit; ++it)
        {
            if(!known) residual(m, t1, h, u, r);
            known = false;
            if(!r.allFinite())
            {
                why = "non-finite residual";
                for(int i=0; i<r.size() && bad<0; ++i)
                    if(!std::isfinite(r(i)))
                        bad = i;
                break;
            }
            // twines and ropes that go slack and taut in turn: Newton's method runs in a cycle; the increment is halved
            // until the residual (weighted with the masses) falls
            if(changing && !(attempt==2 && !damp))
            {
                if(it == 0) weights(m, t1);
                double rn = r.cwiseAbs2().dot(wr_);
                for(int k=0; k<6 && it>0 && !(rn < rprev) && rn > 1.0e-20*r0; ++k)
                {
                    du *= 0.5;
                    u = back + du;
                    residual(m, t1, h, u, r);
                    rn = r.allFinite() ? r.cwiseAbs2().dot(wr_) : std::numeric_limits<double>::infinity();
                }
                if(it == 0) r0 = rn;
                rprev = rn;
                back = u;
            }
            if(!jac_ok_ || full)
                build_jacobian(m, t1, h, u, r, false, c);
            du = -lu_.solve(r);
            if(!du.allFinite())
            {
                why = "non-finite increment (singular Jacobian)";
                break;
            }
            if(attempt==2 && !damp)
            {
                const double g0 = du.dot(r);
                VecX r1;
                double a0 = 0.0, a1 = 1.0, ga = g0, a = 1.0;
                for(int k=0; k<12; ++k)
                {
                    residual(m, t1, h, u + a*du, r1);
                    const double g = r1.allFinite() ? du.dot(r1) : -g0*1.0e300;
                    if(std::fabs(g) <= 0.3*std::fabs(g0) || (k == 0 && g*g0 > 0.0))
                    {
                        known = r1.allFinite();
                        break;
                    }
                    if(g*g0 > 0.0) {a0 = a; ga = g;}
                    else a1 = a;
                    // between the secant and the middle
                    const double as = g*g0 > 0.0 ? 0.5*(a0 + a1) : a0 + (a1 - a0)*std::clamp(ga/(ga - g), 0.1, 0.5);
                    a = as;
                }
                const double dn = m.increment_norm(du.head(n));
                u += a*du;
                if(known) r = r1;
                ++stats.iterations;
                hist.push_back(dn);
                // (full Newton: the next increment would be far smaller than this one)
                if(converged(m, dn, h) || (it > 0 && a == 1.0 && stagnated(m, 0.03*dn, h)))
                {
                    conv = true;
                    break;
                }
                if(dn < dbest)
                {
                    dbest = dn;
                    best = u;
                }
                continue;
            }
            if(attempt==2)
            {
                // the simplified correction at the shortened step must be smaller than the correction itself
                const double d0 = m.increment_norm(du.head(n));
                double a = 1.0;
                VecX r1;
                for(int k=0; k<12; ++k, a*=0.5)
                {
                    residual(m, t1, h, u + a*du, r1);
                    if(r1.allFinite() && m.increment_norm(VecX(lu_.solve(r1)).head(n)) <= (1.0 - 0.25*a)*d0)
                        break;
                }
                du *= a;
            }
            const double dn = m.increment_norm(du.head(n));
            u += du;
            ++stats.iterations;
            hist.push_back(dn);
            if(converged(m, dn, h))
            {
                conv = true;
                break;
            }
            // stagnation at the round-off level of the loads (e.g. finite-difference element forces):
            // the increments no longer fall but change the positions by less than 1e-9 of their size (with nets: that is enough)
            if((it >= 3 && dn > 0.5*dprev && stagnated(m, dn, h)) || (changing && it > 0 && stagnated(m, dn, h)))
            {
                conv = true;
                break;
            }
            // twines and ropes between slack and taut: an attempt that runs away is given up at once
            if(changing && !full && it > 0 && dn > 1.0e3*hist[0])
            {
                why = "diverging";
                break;
            }
            // slow convergence with an old Jacobian: rebuild it in the next iteration
            // (thin shells: judged over two iterations, whose increments fall by turns, as a new factorization is dear)
            if(damp ? (it>0 && dn > dprev) || (it>1 && dn > 0.1*hist[it-2]) : it>0 && dn > 0.25*dprev)
            {
                jac_ok_ = false;
                if(it%4 == 3) fd_ok_ = false;
            }
            dprev = dn;
        }
        // panels at the border of taut and wrinkled fabric can keep Newton in a small circle: its best iterate, when the
        // positions change by less than 1e-7 of their size
        if(!conv && dbest < 1.0e300 && stagnated(m, 0.01*dbest, h))
        {
            u = best;
            conv = true;
        }
        if(!conv)
        {
            // the thresholds of converged() and stagnated() on the increment of dnu, at the last trial state
            const double cf = (1.0 - af_)/(1.0 - am_);
            double xmax = 0.0, vmax = 0.0;
            for(const auto &b : m.bodies)
            {
                xmax = std::max(xmax, b.x.cwiseAbs().maxCoeff());
                vmax = std::max(vmax, std::max(b.v.cwiseAbs().maxCoeff(), b.w.cwiseAbs().maxCoeff()));
            }
            const double dconv = std::min(set_.tol*(1.0 + xmax)/(beta_*h*h*cf), set_.tol*(1.0 + vmax)/(gam_*h*cf));
            const double dstag = 1.0e-9*(1.0 + xmax)/(beta_*h*h*cf);
            char b[256];
            std::snprintf(b, sizeof(b), "    attempt %d (%s Newton): %d iterations, ", round+1, attempt==2 ? (damp ? "damped" : "searching") : full ? "full" : "modified",
                          (int)hist.size());
            fail_ += b;
            if(why)
            {
                fail_ += why;
                if(bad >= 0)
                    fail_ += " at " + (bad < n ? m.dof_name(bad) : "constraint " + std::to_string(bad - n));
            }
            else
                fail_ += "no convergence";
            fail_ += "\n      max |increment of dnu|:";
            const size_t i0 = hist.size() > 8 ? hist.size() - 8 : 0;
            if(i0) fail_ += " ...";
            for(size_t i=i0; i<hist.size(); ++i)
            {
                std::snprintf(b, sizeof(b), " %.3g", hist[i]);
                fail_ += b;
            }
            if(hist.empty()) fail_ += " -";
            std::snprintf(b, sizeof(b), "\n      converged below %.3g, stagnation accepted below %.3g (from the 4th iteration)\n",
                          dconv, dstag);
            fail_ += b;
            continue;
        }

        trial(m, u.head(n), h);
        u_ = u;
        fail_.clear();
        return true;
    }
    restore(m);
    jac_ok_ = false;
    fd_ok_ = false;
    ++stats.failures;
    return false;
}

VecX timeint::reactions(const model &m) const
{
    VecX g;
    MatX G;
    m.constraints(g, G);
    if(lam_.size()==0)
        return VecX::Zero(m.ndof());
    return -G.transpose()*lam_;
}

void timeint::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.d(scale_);
    o.list(xn_, [&](const Vec3 &x){o.m(x);});
    o.list(Rn_, [&](const Mat3 &x){o.m(x);});
    o.m(cqn_);
    o.m(nun_);
    o.m(dnun_);
    o.m(an_);
    o.m(lam_);
    o.b(jac_ok_);
    o.d(jac_h_);
    o.b(fd_ok_);
    o.d(fd_h_);
    o.list(Tfd_, [&](const Eigen::Triplet<double> &t){o.i(t.row()); o.i(t.col()); o.d(t.value());});
    o.list(T_, [&](const Eigen::Triplet<double> &t){o.i(t.row()); o.i(t.col()); o.d(t.value());});
    for(long x : {stats.steps, stats.iterations, stats.jacobians, stats.retries, stats.failures})
        o.i(x);
    o.d(stats.max_constraint);
}

bool timeint::load_state(const model &m, const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    in.d(scale_);
    in.list(xn_, [&](Vec3 &x){in.m(x);});
    in.list(Rn_, [&](Mat3 &x){in.m(x);});
    in.m(cqn_);
    in.m(nun_);
    in.m(dnun_);
    in.m(an_);
    in.m(lam_);
    in.b(jac_ok_);
    in.d(jac_h_);
    in.b(fd_ok_);
    in.d(fd_h_);
    in.list(Tfd_, [&](Eigen::Triplet<double> &t){const double r = in.next(), c = in.next(), x = in.next(); t = Eigen::Triplet<double>(int(r), int(c), x);});
    in.list(T_, [&](Eigen::Triplet<double> &t){const double r = in.next(), c = in.next(), x = in.next(); t = Eigen::Triplet<double>(int(r), int(c), x);});
    in.i(stats.steps); in.i(stats.iterations); in.i(stats.jacobians); in.i(stats.retries); in.i(stats.failures);
    in.d(stats.max_constraint);
    k = in.k;
    if(!in.ok)
        return false;
    // the factorization of the Jacobian in use (the same matrix gives the same factors)
    if(jac_ok_)
        jac_ok_ = lu_.compute(m.ndof() + m.ncon(), T_);
    return true;
}

}
