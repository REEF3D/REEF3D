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

// REEF3D::CORAL: static equilibrium of a mooring system (mooring_system::equilibrium), in its own file: next
// to the time integration in coral_mooring.cpp it changed the compiler's inlining of the sub-step loop
// (5 times slower).

#include"coral/mooring/coral_mooring.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_linsolve.h"
#include<algorithm>
#include<cmath>
#include<limits>
#include<ostream>
#include<set>

namespace coral
{

// round-off of the accelerations of line L: 1000 machine epsilons of the coordinates (their largest
// magnitude) times the axial stiffness per node mass, EA / (l m l)
double mooring_system::roundoff(const line_t &L) const
{
    double X = 1.0;
    for(int i=0; i<=L.N; ++i)
        X = std::max(X, r_[L.off+i].cwiseAbs().maxCoeff());
    const double m = std::max(L.p.mass*L.l, 1.0e-300);
    return 1.0e3*std::numeric_limits<double>::epsilon()*X*L.p.EA_max()/(L.l*m);
}

bool mooring_system::equilibrium(const model &m, double t)
{
    return equilibrium_at(m, t, false);
}

bool mooring_system::equilibrium_at(const model &m, double t, bool start_ends)
{
    for(attach_t &a : att_)
    {
        a.r = start_ends ? a.r0 : m.body(a.body).point(a.s);
        a.v.setZero();
        r_[a.idx] = a.r;
        if(!a.ds.isZero())
            lines_[a.line].cd[a.end] = a.d = m.body(a.body).R*a.ds;
    }
    for(auto &x : v_) x.setZero();
    state s0{r_, v_};
    point_ends(s0);
    r_ = s0.r;
    ++gen_;
    // the water at rest at t (the surface of the nodes' start positions), the current acts
    if(waves_)
    {
        kinematics(0, t);
        kmode_ = 3;
    }
    else
        kmode_ = 0;
    // lines on their own (block-tridiagonal Newton); if that fails (stiff lines whose catenary start has
    // slack segments) or with points, the whole system (compression stage, dynamic relaxation)
    bool flat = true;
    for(const line_t &L : lines_)
        flat = flat && !obst_ && !touch_ && !L.surf && !L.fbed && !(L.p.EI > 0.0);
    calm_ = obst_ != nullptr;
    auto solve = [&]()
    {
        bool q = points_.empty() && flat && equilibrium_lines(m, t);
        if(q)
            return true;
        // lines that press on each other: with a soft contact first, which then gets as stiff as it is
        if(touch_)
            for(double f : {1.0e-3, 1.0e-2, 0.1})
            {
                cfac_ = f;
                equilibrium_system(m, t);
            }
        cfac_ = 1.0;
        return equilibrium_system(m, t);
    };
    update_wakes();
    bool ok = solve();
    // the wakes of the lines move with them: again until they fit the shape
    if(wake_)
    {
        double U = 1.0e-3;
        for(const line_t &L : lines_)
            for(int i=0; i<=L.N; ++i) U = std::max(U, current_at(r_[L.off+i](2)).norm());
        double ch = 1.0e300;
        int it = 0;
        for(; it<200 && ok && ch > 1.0e-7*U; ++it)
        {
            ch = update_wakes(it < 5 ? 1.0 : it < 50 ? 0.5 : 0.2);
            if(ch > 1.0e-7*U) ok = solve();
        }
        if(ok && ch > 1.0e-7*U && msg_)
            (*msg_)<<"CORAL: warning: mooring system "<<name_<<": the wakes between the lines do not settle in the static solution (the last change "
                   <<ch<<" m/s): the run starts from there"<<std::endl;
    }
    if(!ok && (touch_ || wake_) && msg_)
        (*msg_)<<"CORAL: warning: mooring system "<<name_<<": no static solution of the lines with their contacts: the run starts from the shape found"<<std::endl;
    calm_ = false;
    for(auto &x : v_) x.setZero();
    // frictionless equilibrium (friction is indeterminate at rest): the nodes stick where they lie from the start
    st_ = stick_t();
    ar_ = armour_t();
    oc_ = obst_t();
    ++gen_;
    cvalid_ = false;
    return ok;
}

// each line on its own between its fixed ends: block-tridiagonal Jacobian
bool mooring_system::equilibrium_lines(const model &m, double t)
{
    bool all = true;
    for(const line_t &Ln : lines_)
    {
        const int N = Ln.N, o = Ln.off;
        const mooring_props &pr_ = Ln.p;
        const double l_ = Ln.l, zbed_ = Ln.zbed;
        state s{r_, v_}, st = s;
        std::vector<Vec3> a, ap;
        auto resid = [&](const state &x, std::vector<Vec3> &out)
        {
            out.resize(r_.size());
            line_accel(Ln, x, t, out, 0.0);
            double n = 0.0;
            for(int i=1; i<N; ++i)
            {
                if(!out[o+i].allFinite() || !x.r[o+i].allFinite())
                    return 1.0e300;
                n += out[o+i].squaredNorm();
            }
            return n;
        };
        auto rmax = [&](const std::vector<Vec3> &out)
        {
            double n = 0.0;
            for(int i=1; i<N; ++i)
            {
                if(!out[o+i].allFinite())
                    return 1.0e300;
                n = std::max(n, out[o+i].norm());
            }
            return n;
        };
        // nodes on the seabed start at the depth the penalty lets them sink (contact active: Newton sees its
        // stiffness instead of the kink at the seabed)
        if(pr_.kb > 0.0 && zbed_ > -1.0e29)
        {
            const double wsub = (pr_.mass - pr_.rho*0.25*M_PI*pr_.d*pr_.d)*m.gravity.norm();
            const double dz = std::max(wsub, 0.0)/(pr_.kb*pr_.d);
            for(int i=1; i<N; ++i)
                if(s.r[o+i](2) <= zbed_ + 1.0e-9*std::max(1.0, std::fabs(zbed_)))
                    s.r[o+i](2) = zbed_ - dz;
        }
        const double tol = 1.0e-9*std::max(1.0, m.gravity.norm());
        const double eps = 1.0e-7*std::max(l_, 1.0e-3);
        std::vector<Mat3> L(N + 1, Mat3::Zero()), D(N + 1, Mat3::Zero()), U(N + 1, Mat3::Zero()), Dp(N + 1, Mat3::Zero());
        std::vector<Vec3> b(N + 1), dx(N + 1);
        double r = resid(s, a), lam = -1.0;
        bool ok = rmax(a) <= tol;
        for(int it=0; it<200 && !ok; ++it)
        {
            // Jacobian d a_i / d x_j (j = i-1, i, i+1): nodes of one colour (i mod 3) perturbed together
            for(int c=0; c<3; ++c)
                for(int d=0; d<3; ++d)
                {
                    st = s;
                    for(int j=1; j<N; ++j)
                        if(j%3==c) st.r[o+j](d) += eps;
                    resid(st, ap);
                    for(int i=1; i<N; ++i)
                    {
                        const Vec3 col = (ap[o+i] - a[o+i])/eps;
                        if((i-1)%3==c && i-1 >= 1) L[i].col(d) = col;
                        if(i%3==c) D[i].col(d) = col;
                        if((i+1)%3==c && i+1 <= N-1) U[i].col(d) = col;
                    }
                }
            // scale of the Jacobian: its largest diagonal entry, at least the axial stiffness per node mass
            double dmax = pr_.mass > 0.0 ? pr_.EA_max()/(l_*pr_.mass*l_) : 1.0;
            for(int i=1; i<N; ++i)
                dmax = std::max(dmax, D[i].cwiseAbs().maxCoeff());
            if(lam < 0.0)
                lam = 1.0e-10*dmax;
            // damped Newton (Levenberg-Marquardt type): (J - lam I) dx = -a, block-tridiagonal (Thomas); J = da/dx is
            // negative (semi-)definite, a large lam moves the nodes along their forces; the step must lower |a|
            bool moved = false;
            for(int k=0; k<30 && !moved; ++k)
            {
                for(int i=1; i<N; ++i)
                {
                    Mat3 Di = D[i] - lam*Mat3::Identity();
                    Vec3 bi = -a[o+i];
                    if(i > 1)
                    {
                        const Mat3 W = L[i]*Dp[i-1].inverse();
                        Di -= W*U[i-1];
                        bi -= W*b[i-1];
                    }
                    Dp[i] = Di;
                    b[i] = bi;
                }
                for(int i=N-1; i>=1; --i)
                    dx[i] = Dp[i].inverse()*(b[i] - (i < N-1 ? Vec3(U[i]*dx[i+1]) : Vec3::Zero()));
                st = s;
                for(int i=1; i<N; ++i)
                    st.r[o+i] += dx[i];
                const double rn = resid(st, ap);
                if(rn < r)
                {
                    s = st;
                    a = ap;
                    r = rn;
                    lam = std::max(0.1*lam, 1.0e-14*dmax);
                    moved = true;
                }
                else
                    lam = std::max(10.0*lam, 1.0e-10*dmax);
            }
            if(!moved)
                break;
            ok = rmax(a) <= tol;
        }
        // stiff lines: the accelerations cannot fall below their round-off (the axial stiffness per node mass
        // times the rounding of the coordinates); there the stagnated Newton iteration has converged
        ok = ok || rmax(a) <= roundoff(Ln);
        // not converged (e.g. a straight line without tension, no transverse stiffness): keep the start shape
        if(ok)
            for(int i=1; i<N; ++i)
                r_[o+i] = s.r[o+i];
        all = all && ok;
    }
    return all;
}

// the points where the catenaries of their lines (and their own weight, buoyancy and seabed contact) are in
// balance (Newton with backtracking on the point positions, finite-difference Jacobian), the nodes of all
// lines then on the catenaries between their ends: the start of the Newton iteration of the whole system. Runs of
// three and more short sections (buoyancy modules with bare cable between them) count as one section of their mean
// weight here, and their junctions follow on its catenary: the shortest section limits the step below, with every
// module on its own the points would stop far from the balance
bool mooring_system::point_statics(const model &m)
{
    const int np = (int)points_.size();
    const double gm = m.gravity.norm();
    std::vector<Vec3> P(np);
    for(int j=0; j<np; ++j)
        P[j] = r_[points_[j].idx];
    // lines and points of the balance: the sections, a run of short ones joined; own[j]: point j is on one of them
    struct run_t {line_t L; std::vector<int> k;};
    std::vector<run_t> runs;
    std::vector<char> own(np, 0), in_run(lines_.size(), 0);
    auto junction = [&](int j)                     // the point that only joins the end b of one line to the end a of the next
    {
        const point_t &Q = points_[j];
        return Q.ends.size()==2 && Q.p.mass==0.0 && Q.p.volume==0.0 && !(Q.p.radius > 0.0) && Q.ends[0].second != Q.ends[1].second
               && Q.ends[0].first != Q.ends[1].first;
    };
    auto next = [&](int k, int e) -> int           // the line behind end e of line k, or -1
    {
        const int j = lines_[k].pt[e];
        if(j < 0 || !junction(j)) return -1;
        const auto &E = points_[j].ends;
        return E[0].first==k ? E[1].first : E[0].first;
    };
    for(int k=0; k<(int)lines_.size(); ++k)
    {
        // from the end a of a line of sections
        if(next(k, 0) >= 0) continue;
        std::vector<int> c;
        double Lc = 0.0;
        for(int q=k; q >= 0; q = next(q, 1)) {c.push_back(q); Lc += lines_[q].p.L;}
        for(size_t i=0; i<c.size();)
        {
            size_t j = i;
            while(j < c.size() && lines_[c[j]].p.L < 0.05*Lc) ++j;
            if(j - i >= 3)
            {
                run_t R;
                R.L = lines_[c[i]];
                mooring_props &p = R.L.p;
                double len = 0.0, m1 = 0.0, d2 = 0.0, fl = 0.0;
                int N = 0;
                for(size_t q=i; q<j; ++q)
                {
                    const line_t &S = lines_[c[q]];
                    len += S.p.L;
                    m1 += S.p.mass*S.p.L;
                    d2 += S.p.d*S.p.d*S.p.L;
                    fl += S.p.L/S.p.EA_secant();
                    N += S.N;
                    R.k.push_back(c[q]);
                    in_run[c[q]] = 1;
                    if(q+1 < j) own[lines_[c[q]].pt[1]] = 1;
                }
                p.L = len;
                p.mass = m1/len;
                p.d = std::sqrt(d2/len);
                p.EA = len/fl;
                p.EA_strain.clear();
                p.EA_tension.clear();
                R.L.N = N;
                R.L.l = len/N;
                R.L.pt[1] = lines_[c[j-1]].pt[1];
                R.L.att[1] = lines_[c[j-1]].att[1];
                runs.push_back(R);
            }
            i = std::max(j, i+1);
        }
    }
    std::vector<const line_t*> bl;
    for(size_t k=0; k<lines_.size(); ++k)
        if(!in_run[k]) bl.push_back(&lines_[k]);
    for(const run_t &R : runs) bl.push_back(&R.L);
    std::vector<int> act;
    for(int j=0; j<np; ++j)
        if(!own[j]) act.push_back(j);
    const int na = (int)act.size();
    auto end_pos = [&](const line_t &L, int e, const std::vector<Vec3> &Q) -> Vec3
    {
        return L.pt[e] >= 0 ? Q[L.pt[e]] : att_[L.att[e]].r;
    };
    auto resid = [&](const std::vector<Vec3> &Q, VecX &R)
    {
        R.setZero(3*np);
        for(const line_t *l : bl)
        {
            const line_t &L = *l;
            if(L.pt[0] < 0 && L.pt[1] < 0)
                continue;
            Vec3 Fa, Fb;
            line_catenary(L, end_pos(L, 0, Q), end_pos(L, 1, Q), gm, Fa, Fb, nullptr);
            if(L.pt[0] >= 0) R.segment<3>(3*L.pt[0]) += Fa;
            if(L.pt[1] >= 0) R.segment<3>(3*L.pt[1]) += Fb;
        }
        for(int j : act)
        {
            const point_t &Pt = points_[j];
            const mooring_point_props &p = Pt.p;
            const double rho = lines_[Pt.ends.empty() ? 0 : Pt.ends[0].first].p.rho;
            double eta;
            Vec3 u, du;
            water(Pt.idx, Q[j], 0.0, eta, u, du);
            const double rv = std::cbrt(0.75*p.volume/M_PI), hz = std::max(2.0*rv, 0.1);
            const double fs = std::clamp((eta - Q[j](2))/hz + 0.5, 0.0, 1.0);
            Vec3 F = (p.mass - fs*rho*p.volume)*m.gravity;
            const double rc = p.radius >= 0.0 ? p.radius : rv;
            double zb = Pt.zbed;
            Vec3 nb = Vec3::UnitZ();
            if(rc > 0.0 && (Pt.surf || Pt.fbed))
                seabed_at(Pt.idx, Q[j], Pt.surf, Pt.fbed, zb, nb);
            if(rc > 0.0 && Q[j](2) - rc/nb(2) < zb)
                F += p.kb*((zb - Q[j](2))*nb(2) + rc)*M_PI*rc*rc*nb;
            // the seabed contact of the end nodes of its lines (their half-segments), as in the dynamics: it
            // holds a point without a sphere of its own (a junction on the seabed) at the line's depth
            for(const auto &e : Pt.ends)
            {
                const line_t &L = lines_[e.first];
                if(!(L.p.kb > 0.0) || !(L.zbed > -1.0e29))
                    continue;
                double zl = L.zbed;
                Vec3 nl = Vec3::UnitZ();
                if(L.surf || L.fbed)
                    seabed_at(L.off + (e.second==0 ? 0 : L.N), Q[j], L.surf, L.fbed, zl, nl);
                const double pen = (zl - Q[j](2))*nl(2);
                if(pen > 0.0)
                    F += L.p.kb*pen*L.p.d*0.5*L.l*nl;
            }
            R.segment<3>(3*j) += F;
        }
    };
    VecX R, Rp;
    resid(P, R);
    double scale = 1.0;
    for(const line_t &L : lines_)
        scale = std::max(scale, std::fabs((L.p.mass - L.p.rho*0.25*M_PI*L.p.d*L.p.d)*gm*L.p.L));
    for(const point_t &Pt : points_)
        scale = std::max(scale, std::fabs(Pt.p.mass*gm));
    bool ok = R.norm() < 1.0e-8*scale;
    for(int it=0; it<100 && !ok; ++it)
    {
        MatX J(3*na, 3*na);
        VecX b(3*na);
        const double eps = 1.0e-6;
        for(int i=0; i<na; ++i)
            b.segment<3>(3*i) = -R.segment<3>(3*act[i]);
        for(int c=0; c<3*na; ++c)
        {
            std::vector<Vec3> Q = P;
            Q[act[c/3]](c%3) += eps;
            resid(Q, Rp);
            for(int i=0; i<na; ++i)
                J.block<3,1>(3*i, c) = (Rp - R).segment<3>(3*act[i])/eps;
        }
        VecX dx = J.fullPivLu().solve(b);
        if(!dx.allFinite())
            break;
        // backtracking: at most 10 % of the shortest line per step, the residual must fall
        double lmin = 1.0e300;
        for(const line_t *L : bl) lmin = std::min(lmin, L->p.L);
        double f = std::min(1.0, 0.1*lmin/std::max(dx.lpNorm<Eigen::Infinity>(), 1.0e-300));
        bool moved = false;
        for(int k=0; k<30; ++k, f *= 0.5)
        {
            std::vector<Vec3> Q = P;
            for(int i=0; i<na; ++i)
                Q[act[i]] += f*dx.segment<3>(3*i);
            resid(Q, Rp);
            if(Rp.allFinite() && Rp.norm() < R.norm())
            {
                P = Q;
                R = Rp;
                moved = true;
                break;
            }
        }
        if(!moved)
            break;
        ok = R.norm() < 1.0e-8*scale;
    }
    // the points there, the nodes of all lines on the catenaries between their ends
    std::vector<Vec3> rl;
    Vec3 Fa, Fb;
    for(const run_t &R : runs)
    {
        // the junctions inside a run at their arc length on its catenary
        line_catenary(R.L, end_pos(R.L, 0, P), end_pos(R.L, 1, P), gm, Fa, Fb, &rl);
        double sj = 0.0;
        for(size_t q=0; q+1<R.k.size(); ++q)
        {
            sj += lines_[R.k[q]].p.L;
            const double x = sj/R.L.l;
            const int i = std::clamp((int)x, 0, R.L.N - 1);
            P[lines_[R.k[q]].pt[1]] = rl[i] + (x - i)*(rl[i+1] - rl[i]);
        }
    }
    for(int j=0; j<np; ++j)
        r_[points_[j].idx] = P[j];
    for(const line_t &L : lines_)
    {
        line_catenary(L, end_pos(L, 0, P), end_pos(L, 1, P), gm, Fa, Fb, &rl);
        for(int i=0; i<=L.N; ++i)
            r_[L.off+i] = rl[i];
    }
    return ok;
}

// lines and points together: sparse Jacobian of the free nodes by coloured finite differences
bool mooring_system::equilibrium_system(const model &m, double t)
{
    // start: the points on the catenaries of their lines (not with bending: the start shapes stay)
    bool bend = false;
    for(const line_t &L : lines_)
        bend = bend || L.p.EI > 0.0;
    if(!bend)
        point_statics(m);
    const int nf = (int)free_.size();
    std::vector<int> pos(r_.size(), -1);           // node -> unknown
    for(int k=0; k<nf; ++k)
        pos[free_[k]] = k;
    // rows(j): the unknowns whose acceleration depends on unknown j
    std::vector<std::set<int>> rows(nf);
    auto link = [&](int i, int j) {if(pos[i] >= 0 && pos[j] >= 0) {rows[pos[i]].insert(pos[j]); rows[pos[j]].insert(pos[i]);}};
    std::vector<int> node_of(r_.size());           // the node itself, or the point a line end sits on
    for(size_t i=0; i<r_.size(); ++i)
        node_of[i] = (int)i;
    for(const line_t &L : lines_)
        for(int e=0; e<2; ++e)
            if(L.pt[e] >= 0)
                node_of[L.off + (e==0 ? 0 : L.N)] = points_[L.pt[e]].idx;
    for(int k=0; k<nf; ++k)
        rows[k].insert(k);
    for(const line_t &L : lines_)
        for(int i=0; i<L.N; ++i)
        {
            // neighbours along the line (the ends on points stand for the points); the end forces depend on
            // the two nodes of the end segment and act on the point
            const int a = node_of[L.off + i], b = node_of[L.off + i + 1];
            link(a, b);
            // bending: the turning angle at a node joins its two neighbours
            if(L.p.EI > 0.0 && i+2 <= L.N)
                link(a, node_of[L.off + i + 2]);
        }
    // bending through the joints of the sections: the turning angle at the point joins the nodes next to it
    for(const bend_joint &J : joints_)
    {
        const line_t &A = lines_[J.k[0]], &B = lines_[J.k[1]];
        link(A.off + (J.e[0]==0 ? 1 : A.N-1), B.off + (J.e[1]==0 ? 1 : B.N-1));
    }
    // seabed contact: start at the penalty depth (see equilibrium_lines)
    for(const line_t &L : lines_)
    {
        const mooring_props &p = L.p;
        if(p.kb > 0.0 && L.zbed > -1.0e29)
        {
            const double wsub = (p.mass - p.rho*0.25*M_PI*p.d*p.d)*m.gravity.norm();
            const double dz = std::max(wsub, 0.0)/(p.kb*p.d);
            for(int i=1; i<L.N; ++i)
            {
                double zb = L.zbed;
                Vec3 nb;
                if(L.surf || L.fbed) seabed_at(L.off+i, r_[L.off+i], L.surf, L.fbed, zb, nb);
                if(r_[L.off+i](2) <= zb + 1.0e-9*std::max(1.0, std::fabs(zb)))
                    r_[L.off+i](2) = zb - dz;
            }
        }
    }
    // on the bodies under the lines (rocks): the nodes inside or below them start on top
    auto onto = [&](std::vector<Vec3> &r)
    {
        if(!obst_)
            return;
        for(const line_t &L : lines_)
            for(int i=(L.pt[0] >= 0 ? 0 : 1); i<(L.pt[1] >= 0 ? L.N+1 : L.N); ++i)
            {
                Vec3 &x = r[L.off+i];
                x(2) = std::max(x(2), obst_->top(x(0), x(1), 0.5*L.p.d));
            }
        for(const point_t &P : points_)
            if(!P.ends.empty())
            {
                const line_t &L = lines_[P.ends[0].first];
                double &z = r[P.idx](2);
                z = r[L.off + (P.ends[0].second==0 ? 0 : L.N)](2);
                const double rc = contact_radius(P.p);
                if(rc > 0.0)
                {
                    z = std::max(z, obst_->top(r[P.idx](0), r[P.idx](1), rc));
                    for(const auto &e : P.ends) r[lines_[e.first].off + (e.second==0 ? 0 : lines_[e.first].N)](2) = z;
                }
            }
    };
    onto(r_);
    // colours: unknowns of one colour have disjoint rows
    std::vector<int> color;
    int ncol = 0;
    auto colours = [&]()
    {
    color.assign(nf, -1);
    ncol = 0;
    std::vector<std::set<int>> used;
    for(int j=0; j<nf; ++j)
    {
        int c = 0;
        for(; c<ncol; ++c)
        {
            bool clash = false;
            for(int i : rows[j])
                if(used[c].count(i)) {clash = true; break;}
            if(!clash) break;
        }
        if(c==ncol) {used.emplace_back(); ++ncol;}
        color[j] = c;
        used[c].insert(rows[j].begin(), rows[j].end());
    }
    };
    colours();
    state s{r_, v_}, st = s;
    std::vector<Vec3> a, ap;
    auto resid = [&](state &x, std::vector<Vec3> &out)
    {
        point_ends(x);
        accel(x, t, out, 0.0);
        double n = 0.0;
        for(int i : free_)
        {
            if(!out[i].allFinite() || !x.r[i].allFinite())
                return 1.0e300;
            n += out[i].squaredNorm();
        }
        return n;
    };
    auto rmax = [&](const std::vector<Vec3> &out)
    {
        double n = 0.0;
        for(int i : free_)
        {
            if(!out[i].allFinite())
                return 1.0e300;
            n = std::max(n, out[i].norm());
        }
        return n;
    };
    double lmin = 1.0e300;
    double dcap = 1.0e300;
    for(const line_t &L : lines_)
    {
        lmin = std::min(lmin, L.l);
        dcap = std::min(dcap, L.p.d);
    }
    const double tol = 1.0e-9*std::max(1.0, m.gravity.norm());
    const double eps = 1.0e-7*std::max(lmin, 1.0e-3);
    std::vector<Eigen::Triplet<double>> J, Jl;
    linear_solver ls;
    // the Jacobian d a_i / d x_j (J) at the state s with the accelerations a, by coloured finite differences; returns the
    // scale of its diagonal
    auto jacobian = [&]() -> double
    {
        // lines that touch: the nodes of both segments depend on each other
        if(touch_)
        {
            contacts_find(s, 0.0);
            bool more = false;
            for(const contact_pair &q : cp_)
                for(int e=0; e<2; ++e)
                    for(int f=0; f<2; ++f)
                    {
                        const int i = node_of[lines_[q.k1].off + q.j1 + e], j = node_of[lines_[q.k2].off + q.j2 + f];
                        if(pos[i] >= 0 && pos[j] >= 0 && !rows[pos[i]].count(pos[j]))
                        {
                            link(i, j);
                            more = true;
                        }
                    }
            if(more) colours();
        }
        J.clear();
        double dmax = 1.0;
        for(const line_t &L : lines_)
            if(L.p.mass > 0.0) dmax = std::max(dmax, L.p.EA_max()/(L.l*L.p.mass*L.l));
        for(int c=0; c<ncol; ++c)
            for(int d=0; d<3; ++d)
            {
                st = s;
                for(int j=0; j<nf; ++j)
                    if(color[j]==c) st.r[free_[j]](d) += eps;
                resid(st, ap);
                for(int j=0; j<nf; ++j)
                {
                    if(color[j] != c) continue;
                    for(int i : rows[j])
                    {
                        const Vec3 col = (ap[free_[i]] - a[free_[i]])/eps;
                        for(int q=0; q<3; ++q)
                            if(col(q) != 0.0)
                            {
                                J.emplace_back(3*i+q, 3*j+d, col(q));
                                if(i==j && q==d) dmax = std::max(dmax, std::fabs(col(q)));
                            }
                    }
                }
            }
        return dmax;
    };
    // pseudo-transient continuation: (J - lam I) dx = -a, implicit steps of the overdamped motion, lam falling with the
    // residual (which may rise on the way: a cable that unrolls onto its seabed, buoyancy sections that turn over) and with
    // every step that does not raise it (a cable that a current across it carries metres to the side under an even load),
    // no node moving more than a quarter of the shortest segment per step
    auto continuation = [&](int nmax) -> bool
    {
        double tro = tol;
        for(const line_t &L : lines_)
            tro = std::max(tro, roundoff(L));
        double r = resid(s, a), lam = -1.0;
        for(int it=0; it<nmax; ++it)
        {
            if(rmax(a) <= tro)
                return true;
            jacobian();
            if(lam < 0.0)
                lam = 4.0*rmax(a)/lmin;
            VecX rhs(3*nf), dx;
            for(int i=0; i<nf; ++i)
                rhs.segment<3>(3*i) = -a[free_[i]];
            bool moved = false;
            for(int k=0; k<40 && !moved; ++k)
            {
                Jl = J;
                for(int q=0; q<3*nf; ++q)
                    Jl.emplace_back(q, q, -lam);
                dx.resize(0);
                if(ls.compute(3*nf, Jl))
                    dx = ls.solve(rhs);
                if(dx.size()==3*nf && dx.allFinite() && dx.lpNorm<Eigen::Infinity>() <= 0.25*lmin)
                {
                    st = s;
                    for(int i=0; i<nf; ++i)
                        st.r[free_[i]] += dx.segment<3>(3*i);
                    const double rn = resid(st, ap);
                    if(rn < 1.0e299)
                    {
                        s = st;
                        a = ap;
                        lam *= std::clamp((rn <= 1.02*r ? 0.7 : 1.0)*std::sqrt(rn/r), 0.25, 1.5);
                        r = rn;
                        moved = true;
                        continue;
                    }
                }
                lam *= 3.0;
            }
            if(!moved)
                return false;
        }
        return rmax(a) <= tro;
    };
    // lines with contacts or wakes are solved many times: there the round-off of the segments is good enough
    double tolc = tol;
    if(touch_ || wake_)
        for(const line_t &L : lines_) tolc = std::max(tolc, roundoff(L));
    auto newton = [&](bool watchdog) -> bool
    {
    bool ok = false;
    // two stages: slack segments resist compression with 1 % of EA (the start shapes have chords shorter
    // than the segments: without it the points float on slack segments, the Jacobian is singular), then
    // the line law itself from there
    for(int stage=0; stage<2; ++stage)
    {
    creg_ = stage==0 ? 0.01 : 0.0;
    double r = resid(s, a), lam = -1.0;
    ok = rmax(a) <= tolc;
    // watchdog (if asked): up to 5 full Newton steps in a row may raise the residual (stiff axial springs that
    // the linearized step stretches, e.g. a bending beam starting straight); the best state is kept
    state sbest = s;
    std::vector<Vec3> abest = a;
    double rbest = r;
    int nonmono = 0;
    for(int it=0; it<300 && !ok; ++it)
    {
        const double dmax = jacobian();
        if(lam < 0.0)
            lam = 1.0e-10*dmax;
        bool moved = false;
        for(int k=0; k<30 && !moved; ++k)
        {
            Jl = J;
            for(int q=0; q<3*nf; ++q)
                Jl.emplace_back(q, q, -lam);
            VecX rhs(3*nf);
            for(int i=0; i<nf; ++i)
                rhs.segment<3>(3*i) = -a[free_[i]];
            VecX dx;
            if(ls.compute(3*nf, Jl))
                dx = ls.solve(rhs);
            // on movable bodies no node goes farther per step than a quarter of the diameter (not through a rock)
            if(obst_ && dx.size()==3*nf && dx.allFinite())
                dx *= std::min(1.0, 0.25*dcap/std::max(dx.lpNorm<Eigen::Infinity>(), 1.0e-30));
            if(dx.size()==3*nf && dx.allFinite())
            {
                st = s;
                for(int i=0; i<nf; ++i)
                    st.r[free_[i]] += dx.segment<3>(3*i);
                const double rn = resid(st, ap);
                const bool watch = watchdog && k==0 && rn >= r && rn < 1.0e12*rbest && nonmono < 5;
                if(rn < r || watch)
                {
                    s = st;
                    a = ap;
                    r = rn;
                    lam = std::max(0.1*lam, 1.0e-14*dmax);
                    moved = true;
                    nonmono = watch ? nonmono + 1 : 0;
                    if(r < rbest)
                    {
                        sbest = s;
                        abest = a;
                        rbest = r;
                        nonmono = 0;
                    }
                    continue;
                }
            }
            lam = std::max(10.0*lam, 1.0e-10*dmax);
        }
        if(!moved)
            break;
        ok = rmax(a) <= tolc;
    }
    if(r > rbest)
    {
        s = sbest;
        a = abest;
        r = rbest;
    }
    }
    creg_ = 0.0;
    double tro = 0.0;
    for(const line_t &L : lines_)
        tro = std::max(tro, roundoff(L));
    ok = ok || rmax(a) <= tro;
    return ok;
    };
    // dynamic relaxation with kinetic damping (the velocities are set to zero whenever the kinetic energy
    // of the free nodes falls), the body ends held, in the water at rest, for at most T_relax; then Newton
    // from there (a short one first: the catenary start shapes have slightly slack segments)
    std::vector<end_motion> em;
    for(const attach_t &at : att_)
    {
        em.push_back(end_motion{at.r, Vec3::Zero(), at.r, Vec3::Zero()});
        em.back().d0 = em.back().d1 = at.d;
    }
    std::vector<double> mw(r_.size(), 0.0);
    for(const line_t &L : lines_)
        for(int i=1; i<L.N; ++i)
            mw[L.off+i] = L.p.mass*L.l;
    for(const point_t &P : points_)
    {
        mw[P.idx] = P.p.mass;
        for(const auto &e : P.ends)
            mw[P.idx] += 0.5*lines_[e.first].p.mass*lines_[e.first].l;
    }
    auto relax = [&](double T_relax)
    {
        double ke0 = 0.0, tt = t;
        const double chunk = std::max(20.0*dt_, 0.01);
        const int n = (int)std::ceil(T_relax/chunk);
        for(int c=0; c<n; ++c)
        {
            const state s0 = s;
            integrate(s, em, tt, tt + chunk, 0.0, true);
            tt += chunk;
            double ke = 0.0;
            for(int i : free_)
                ke += mw[i]*s.v[i].squaredNorm();
            if(!std::isfinite(ke))
            {
                s = s0;
                break;
            }
            if(ke < ke0)
                for(int i : free_)
                    s.v[i].setZero();
            ke0 = ke;
            if(c%50==49)
            {
                state q{s.r, std::vector<Vec3>(s.v.size(), Vec3::Zero())};
                resid(q, a);
                if(rmax(a) < 1.0e-3*std::max(1.0, m.gravity.norm()))
                    break;
            }
        }
        for(auto &x : s.v) x.setZero();
    };
    // Newton without the watchdog first (it can throw a nearly converged system far off, e.g. a bridle node
    // on two taut legs), then with it from the best state; with bending the other way round
    auto newton2 = [&]() {return newton(bend) || newton(!bend);};
    bool ok = false;
    // a cable of several sections (weight, buoyancy modules): its start shape, the catenary of the mean weight, is far
    // off; first as a chain from the catenaries of the sections, then with the bending raised in steps
    // (once: a static solution that moves the bodies starts from the shape it has)
    if(cable_started_)
        ok = newton(false) || newton(true);
    if(!ok && !joints_.empty())
    {
        const state s0 = s;
        point_statics(m);
        onto(r_);
        s.r = r_;
        ok = true;
        for(double b : {0.0, 0.01, 0.1, 1.0})
        {
            if(obst_ && b < 1.0) continue;       // on rocks: from their top with its bending
            bfac_ = b;
            if(obst_) relax(5.0);
            ok = (!obst_ && continuation(1000)) || newton(true);
            if(!ok) break;
        }
        bfac_ = 1.0;
        cable_started_ = ok;
        if(!ok)
            s = s0;
    }
    // on rocks the line first sinks into its place
    if(obst_ && !ok)
        relax(5.0);
    ok = ok || newton2();
    for(double T_relax : {2.0, 30.0})
    {
        if(ok || cfac_ < 1.0)              // (soft contacts: only the way to the stiff ones)
            break;
        relax(T_relax);
        ok = newton2();
    }
    // not converged (neutral directions, e.g. a line lying slack on a seabed without friction): the relaxed
    // shape, closer to the equilibrium than the start
    if(!ok && !joints_.empty() && msg_)
        (*msg_)<<"CORAL: warning: mooring system "<<name_<<": the static start of the cable did not converge, the run starts from its relaxed shape"<<std::endl;
    point_ends(s);
    r_ = s.r;
    return ok;
}

}
