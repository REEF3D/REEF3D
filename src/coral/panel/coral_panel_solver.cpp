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

#include"coral/panel/coral_panel_solver.h"
#include"coral/panel/coral_panel_green.h"
#include<algorithm>
#include<chrono>
#include<cmath>
#include<iostream>
#include<map>
#include<memory>
#include<stdexcept>

namespace coral
{
namespace
{
    constexpr double pi = 3.14159265358979323846;
    // a x b for complex vectors (Eigen's cross conjugates its result for complex scalars)
    Eigen::Vector3cd ccross(const Eigen::Vector3cd &a, const Eigen::Vector3cd &b)
    {
        return Eigen::Vector3cd(a(1)*b(2) - a(2)*b(1), a(2)*b(0) - a(0)*b(2), a(0)*b(1) - a(1)*b(0));
    }
}

panel_solver::panel_solver(const panel_mesh &mesh, const panel_options &opt) : m(mesh), o(opt)
{
    N = m.size();
    nb = m.nbody();
    if(N < 1)
        throw std::runtime_error("coral::panel_solver: no panels");
    fd = o.depth > 0.0;
    if(fd)
        for(const panel &q : m.p)
            for(int k = 0; k < q.nv; ++k)
                if(q.v[k](2) < -o.depth*(1.0 + 1e-9))
                    throw std::runtime_error("coral::panel_solver: the mesh reaches below the sea bed (depth " + std::to_string(o.depth) + ")");
    if(o.w.empty())
        throw std::runtime_error("coral::panel_solver: no frequencies");
    for(double w : o.w)
        if(!(w > 0.0))
            throw std::runtime_error("coral::panel_solver: frequencies must be > 0");
    if(o.beta.empty())
        o.beta.push_back(0.0);
    o.name.resize(nb);
    for(int b = 0; b < nb; ++b)
        if(o.name[b].empty())
            o.name[b] = "body_" + std::to_string(b + 1);
    o.ref.resize(nb, Vec3::Zero());
    if(o.drift > 0 && nb > 1 && o.drift_method == 0)
        o.drift_method = 1;
    if(o.drift == 2 && ((int)o.mass.size() != nb || (int)o.cog.size() != nb || (int)o.inertia.size() != nb))
        throw std::runtime_error("coral::panel_solver: drift of free bodies needs mass, cog and inertia of each body");
    if((o.c_ext.size() && (o.c_ext.rows() != 6*nb || o.c_ext.cols() != 6*nb)) || (o.b_ext.size() && (o.b_ext.rows() != 6*nb || o.b_ext.cols() != 6*nb)))
        throw std::runtime_error("coral::panel_solver: c_ext and b_ext must be 6 nbody x 6 nbody");

    // symmetry about y = 0: every panel has its mirror image (same body kind, area), none in the plane
    rows.clear();
    mir.assign(N, -1);
    sym = false;
    if(o.symmetry)
    {
        double ext = 1.0;
        for(const panel &q : m.p) ext = std::max(ext, q.c.cwiseAbs().maxCoeff());
        const double tol = 1e-7*ext, cell = 1e-3*ext;
        // panels binned by x; the mirror image searched in the neighbouring bins
        std::map<long long, std::vector<int>> bins;
        for(int i = 0; i < N; ++i) bins[(long long)std::floor(m.p[i].c(0)/cell)].push_back(i);
        bool ok = true;
        for(int i = 0; i < N && ok; ++i)
        {
            const panel &q = m.p[i];
            if(std::fabs(q.c(1)) < 1e3*tol) {ok = false; break;}
            const Vec3 t(q.c(0), -q.c(1), q.c(2));
            const long long b0 = (long long)std::floor(q.c(0)/cell);
            int found = -1;
            for(long long b = b0 - 1; b <= b0 + 1 && found < 0; ++b)
            {
                auto it = bins.find(b);
                if(it == bins.end()) continue;
                for(int j : it->second)
                    if((m.p[j].c - t).norm() < 10.0*tol) {found = j; break;}
            }
            if(found < 0) {ok = false; break;}
            const panel &r = m.p[found];
            if(r.lid != q.lid || std::fabs(r.area - q.area) > 1e-6*q.area || std::fabs(r.n(1) + q.n(1)) > 1e-6
               || std::fabs(r.n(0) - q.n(0)) > 1e-6 || std::fabs(r.n(2) - q.n(2)) > 1e-6) {ok = false; break;}
            mir[i] = found;
        }
        if(ok)
        {
            sym = true;
            for(int i = 0; i < N; ++i) if(m.p[i].c(1) > 0.0) rows.push_back(i);
        }
    }
    if(!sym)
        for(int i = 0; i < N; ++i) rows.push_back(i);

    nj = Eigen::MatrixXd::Zero(N, 6*nb);
    for(int i = 0; i < N; ++i)
    {
        const panel &p = m.p[i];
        const int b = p.body;
        if(p.lid) continue;
        nj.block<1,3>(i, 6*b) = p.n.transpose();
        nj.block<1,3>(i, 6*b + 3) = (p.c - o.ref[b]).cross(p.n).transpose();
    }
}

// D sigma = rhs, phi = S sigma; with the symmetry about y = 0 the rows are the panels with y > 0, the columns all
// panels: the symmetric and antisymmetric parts are solved separately on the half
template<class Mat> void panel_solver::solve_system(const Mat &S, const Mat &D, const Mat &rhs, Mat &sigma, Mat &phi) const
{
    using Sc = typename Mat::Scalar;
    if(!sym)
    {
        Eigen::PartialPivLU<Mat> lu(D);
        sigma = lu.solve(rhs);
        phi = S*sigma;
        return;
    }
    const int M = (int)rows.size(), nc = (int)rhs.cols();
    Mat Ds(M, M), Da(M, M), Ss(M, M), Sa(M, M), rs(M, nc), ra(M, nc);
    for(int a = 0; a < M; ++a)
    {
        for(int b = 0; b < M; ++b)
        {
            const int j = rows[b], jm = mir[j];
            Ds(a, b) = D(a, j) + D(a, jm);
            Da(a, b) = D(a, j) - D(a, jm);
            Ss(a, b) = S(a, j) + S(a, jm);
            Sa(a, b) = S(a, j) - S(a, jm);
        }
        const int i = rows[a], im = mir[i];
        rs.row(a) = Sc(0.5)*(rhs.row(i) + rhs.row(im));
        ra.row(a) = Sc(0.5)*(rhs.row(i) - rhs.row(im));
    }
    const Mat ss = Eigen::PartialPivLU<Mat>(Ds).solve(rs), sa = Eigen::PartialPivLU<Mat>(Da).solve(ra);
    const Mat ps = Ss*ss, pa = Sa*sa;
    sigma.resize(N, nc);
    phi.resize(N, nc);
    for(int a = 0; a < M; ++a)
    {
        const int i = rows[a], im = mir[i];
        sigma.row(i) = ss.row(a) + sa.row(a);
        sigma.row(im) = ss.row(a) - sa.row(a);
        phi.row(i) = ps.row(a) + pa.row(a);
        phi.row(im) = ps.row(a) - pa.row(a);
    }
}

void panel_solver::rankine()
{
    const int nrow = (int)rows.size();
    Sr.resize(nrow, N); Si.resize(nrow, N); Dr.resize(nrow, N); Di.resize(nrow, N);
    if(fd) {Sb.resize(nrow, N); Db.resize(nrow, N);}
    const double h = o.depth;
#pragma omp parallel for schedule(dynamic, 8)
    for(int a = 0; a < nrow; ++a)
    {
        const int i = rows[a];
        const Vec3 &x = m.p[i].c, &ni = m.p[i].n;
        const Vec3 xm(x(0), x(1), -x(2)), xb(x(0), x(1), -2.0*h - x(2));
        for(int j = 0; j < N; ++j)
        {
            double s; Vec3 g;
            rankine_panel(m.p[j], x, i == j, s, g);
            Sr(a, j) = s;
            Dr(a, j) = ni.dot(g);
            // lid: the condition taken on the side opposite to n (below the lid, inside the body)
            if(i == j && m.p[i].lid)
                Dr(a, j) = -Dr(a, j);
            // 1/r1: the field point mirrored; d/dz changes sign
            rankine_panel(m.p[j], xm, false, s, g);
            Si(a, j) = s;
            Di(a, j) = ni(0)*g(0) + ni(1)*g(1) - ni(2)*g(2);
            // 1/r2: mirrored about the sea bed
            if(fd)
            {
                rankine_panel(m.p[j], xb, false, s, g);
                Sb(a, j) = s;
                Db(a, j) = ni(0)*g(0) + ni(1)*g(1) - ni(2)*g(2);
            }
        }
    }
}

void panel_solver::hydrostatics(hydro_db &db) const
{
    const double rg = o.rho*o.g;
    for(int b = 0; b < nb; ++b)
    {
        const panel_hydrostatics h = m.hydrostatics(b);
        const Vec3 &r = o.ref[b];
        db.body[b].name = o.name[b];
        db.body[b].ref = r;
        db.body[b].volume = h.volume;
        db.body[b].cob = h.cob;
        // waterplane moments about the reference point
        const double A = h.awp;
        const double sx = h.sx - r(0)*A, sy = h.sy - r(1)*A;
        const double sxx = h.sxx - 2.0*r(0)*h.sx + r(0)*r(0)*A;
        const double syy = h.syy - 2.0*r(1)*h.sy + r(1)*r(1)*A;
        const double sxy = h.sxy - r(0)*h.sy - r(1)*h.sx + r(0)*r(1)*A;
        const double V = h.volume;
        auto C = db.C.block<6,6>(6*b, 6*b);
        C.setZero();
        C(2,2) = rg*A;
        C(2,3) = C(3,2) = rg*sy;
        C(2,4) = C(4,2) = -rg*sx;
        C(3,3) = rg*(syy + V*(h.cob(2) - r(2)));
        C(4,4) = rg*(sxx + V*(h.cob(2) - r(2)));
        C(3,4) = C(4,3) = -rg*sxy;
        C(3,5) = -rg*V*(h.cob(0) - r(0));
        C(4,5) = -rg*V*(h.cob(1) - r(1));
    }
}

void panel_solver::solve_frequency(double omega, hydro_db &db, int k)
{
    const double K = omega*omega/o.g;
    const int nr = 6*nb, nh = (int)o.beta.size();
    Eigen::MatrixXcd S, D;
    const double c4 = -1.0/(4.0*pi);
    std::unique_ptr<fd_green> fg;
    if(fd)
    {
        fg = std::make_unique<fd_green>(K, o.depth);
        // the control surface: many field points, at distances up to its radius plus the extent of the mesh
        double ext = 0.0, x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300;
        for(const panel &q : m.p) {x0 = std::min(x0, q.c(0)); x1 = std::max(x1, q.c(0)); y0 = std::min(y0, q.c(1)); y1 = std::max(y1, q.c(1));}
        if(N > 0) ext = std::hypot(x1 - x0, y1 - y0);
        if(o.drift_method >= 3) fg->tabulate((1.0 + 0.5*o.drift_control)*ext + 1e-6*o.depth);
        else if(N > 300) fg->tabulate();
    }
    const double kw = fd ? fg->k0 : K;      // wave number
    const int nrow = (int)rows.size();
    S.resize(nrow, N); D.resize(nrow, N);
    auto green = [&](const Vec3 &x, const Vec3 &xi, cplx &G, Eigen::Vector3cd &gG, Eigen::Vector3cd &gGt)
    {
        if(fd)
            fg->eval(x, xi, G, gG, &gGt);
        else
        {
            wave_inf(K, x, xi, G, gG);
            gGt << -gG(0), -gG(1), gG(2);
        }
    };
    auto rs = [&](int a, int j) {return Sr(a, j) + Si(a, j) + (fd ? Sb(a, j) : 0.0);};
    auto rd = [&](int a, int j) {return Dr(a, j) + Di(a, j) + (fd ? Db(a, j) : 0.0);};
    if(!sym)
    {
        // the wave part from the centroids, symmetric in the two points (G(x_j, xi_i) = G(x_i, xi_j), its gradient with
        // respect to x_j is the gradient with respect to the second point)
#pragma omp parallel for schedule(dynamic, 4)
        for(int i = 0; i < N; ++i)
        {
            const panel &pi_ = m.p[i];
            for(int j = i; j < N; ++j)
            {
                const panel &pj = m.p[j];
                cplx G; Eigen::Vector3cd gG, gGt;
                green(pi_.c, pj.c, G, gG, gGt);
                S(i, j) = c4*(rs(i, j) + pj.area*G);
                D(i, j) = c4*(rd(i, j) + pj.area*pi_.n.cast<cplx>().dot(gG));
                if(j != i)
                {
                    S(j, i) = c4*(rs(j, i) + pi_.area*G);
                    D(j, i) = c4*(rd(j, i) + pi_.area*pj.n.cast<cplx>().dot(gGt));
                }
            }
        }
    }
    else
    {
        // half of the panels (y > 0, rows); for rows a <= b (panels i, j) G(x_i, xi_j) and G(x_i, xi_j') give the entries
        // (i, j), (i, j'), (j, i) and (j, i'): G(x_j, xi_i') = G(x_i, xi_j'), its gradient with respect to x_j the mirrored
        // gradient with respect to xi_j'
        const int M = nrow;
#pragma omp parallel for schedule(dynamic, 4)
        for(int a = 0; a < M; ++a)
        {
            const int i = rows[a], im = mir[i];
            const panel &pi_ = m.p[i];
            for(int b = a; b < M; ++b)
            {
                const int j = rows[b], jm = mir[j];
                const panel &pj = m.p[j], &pjm = m.p[jm];
                cplx G1, G2; Eigen::Vector3cd g1, g1t, g2, g2t;
                green(pi_.c, pj.c, G1, g1, g1t);
                green(pi_.c, pjm.c, G2, g2, g2t);
                S(a, j) = c4*(rs(a, j) + pj.area*G1);
                D(a, j) = c4*(rd(a, j) + pj.area*pi_.n.cast<cplx>().dot(g1));
                S(a, jm) = c4*(rs(a, jm) + pjm.area*G2);
                D(a, jm) = c4*(rd(a, jm) + pjm.area*pi_.n.cast<cplx>().dot(g2));
                if(b != a)
                {
                    const Eigen::Vector3cd g2m(g2t(0), -g2t(1), g2t(2));
                    S(b, i) = c4*(rs(b, i) + pi_.area*G1);
                    D(b, i) = c4*(rd(b, i) + pi_.area*pj.n.cast<cplx>().dot(g1t));
                    S(b, im) = c4*(rs(b, im) + pi_.area*G2);
                    D(b, im) = c4*(rd(b, im) + pi_.area*pj.n.cast<cplx>().dot(g2m));
                }
            }
        }
    }

    // right-hand sides: radiation n_j, diffraction -dphi_I/dn
    Eigen::MatrixXcd rhs(N, nr + nh), phiI(N, nh);
    rhs.leftCols(nr) = nj.cast<cplx>();
    const cplx I(0.0, 1.0);
    for(int h = 0; h < nh; ++h)
    {
        const double cb = std::cos(o.beta[h]), sb = std::sin(o.beta[h]);
        for(int i = 0; i < N; ++i)
        {
            const Vec3 &c = m.p[i].c, &n = m.p[i].n;
            if(m.p[i].lid)
            {
                phiI(i, h) = 0.0;
                rhs(i, nr + h) = 0.0;
                continue;
            }
            // phi_I = -i g/w cosh k(z + h)/cosh kh exp(i k (x cos beta + y sin beta)), infinite depth exp(kz)
            double fz = std::exp(kw*c(2)), tz = 1.0;
            if(fd)
            {
                const double e1 = std::exp(-2.0*kw*(c(2) + o.depth)), e2 = std::exp(-2.0*kw*o.depth);
                fz *= (1.0 + e1)/(1.0 + e2);
                tz = (1.0 - e1)/(1.0 + e1);    // tanh k(z + h)
            }
            const cplx p = -I*o.g/omega*fz*std::exp(I*kw*(c(0)*cb + c(1)*sb));
            phiI(i, h) = p;
            rhs(i, nr + h) = -p*(I*kw*cb*n(0) + I*kw*sb*n(1) + kw*tz*n(2));
        }
    }

    Eigen::MatrixXcd sigma, phi;
    solve_system(S, D, rhs, sigma, phi);

    // integrals int phi n_i dS
    Eigen::MatrixXd nA = nj;
    for(int i = 0; i < N; ++i)
        nA.row(i) *= m.p[i].area;
    const Eigen::MatrixXcd Fr = nA.transpose().cast<cplx>()*phi.leftCols(nr);
    db.A[k] = -o.rho*Fr.real();
    db.B[k] = -o.rho*omega*Fr.imag();
    for(int h = 0; h < nh; ++h)
    {
        const Eigen::VectorXcd Fx = -I*omega*o.rho*(nA.transpose().cast<cplx>()*(phiI.col(h) + phi.col(nr + h)));
        db.X[k][h] = Fx.conjugate();    // exp(i w t)
    }
    sigma_rad = sigma.leftCols(nr);
    sigma_dif = sigma.rightCols(nh);
    phi_rad = phi.leftCols(nr);
    phi_dif = phi.rightCols(nh);
    if(o.drift > 0)
        drift(omega, kw, fg.get(), sigma, phi, phiI, db, k);
}

void panel_solver::drift(double omega, double kw, const fd_green *fg, const Eigen::MatrixXcd &sigma,
                         const Eigen::MatrixXcd &phi, const Eigen::MatrixXcd &phiI, hydro_db &db, int k)
{
    const int nr = 6*nb, nh = (int)o.beta.size(), nd = 6*nb;
    const double K = omega*omega/o.g, h = o.depth;
    const cplx I(0.0, 1.0);
    const double c4 = -1.0/(4.0*pi);

    // motions (exp(-i w t)): [C + C_g + c_ext - w^2 (M + A) - i w (B + b_ext)] xi = X
    rao = Eigen::MatrixXcd::Zero(nd, nh);
    MatX Mm = MatX::Zero(nd, nd), Cg = MatX::Zero(nd, nd);
    if(o.drift == 2)
    {
        for(int b = 0; b < nb; ++b)
        {
            const double mb = o.mass[b];
            const Vec3 r = o.cog[b] - o.ref[b];
            Mat3 rx; rx << 0, -r(2), r(1), r(2), 0, -r(0), -r(1), r(0), 0;
            Mm.block<3,3>(6*b, 6*b) = mb*Mat3::Identity();
            Mm.block<3,3>(6*b, 6*b + 3) = -mb*rx;
            Mm.block<3,3>(6*b + 3, 6*b) = mb*rx;
            Mm.block<3,3>(6*b + 3, 6*b + 3) = o.inertia[b] - mb*rx*rx;
            // weight about the reference point (WAMIT's convention)
            Cg(6*b + 3, 6*b + 3) = Cg(6*b + 4, 6*b + 4) = -mb*o.g*r(2);
            Cg(6*b + 3, 6*b + 5) = mb*o.g*r(0);
            Cg(6*b + 4, 6*b + 5) = mb*o.g*r(1);
        }
        Eigen::MatrixXcd Z = (db.C + Cg - omega*omega*(Mm + db.A[k])).cast<cplx>() - I*omega*db.B[k].cast<cplx>();
        if(o.c_ext.size()) Z += o.c_ext.cast<cplx>();
        if(o.b_ext.size()) Z -= I*omega*o.b_ext.cast<cplx>();
        Eigen::PartialPivLU<Eigen::MatrixXcd> lu(Z);
        for(int j = 0; j < nh; ++j)
            rao.col(j) = lu.solve(Eigen::VectorXcd(db.X[k][j].conjugate()));
    }
    // the disturbance: diffraction + radiation with the body velocities -i w xi
    const Eigen::MatrixXcd st = sigma.rightCols(nh) + sigma.leftCols(nr)*(-I*omega*rao);
    const Eigen::MatrixXcd ps = phi.rightCols(nh) + phi.leftCols(nr)*(-I*omega*rao);

    // the propagating mode: C0f and the depth function f(zeta)
    double C0f = K, Cgr = 0.5*o.g/omega;
    const double kk = kw;
    if(fd)
    {
        const double e2 = std::exp(-2.0*kk*h);
        const double dk2 = kk*kk*4.0*e2/((1.0 + e2)*(1.0 + e2));
        C0f = kk*kk/(dk2*h + K);
        Cgr = 0.5*omega/kk*(1.0 + 4.0*kk*h*e2/(1.0 - e2*e2));      // 2kh/sinh 2kh
    }
    auto fz = [&](double z)
    {
        if(!fd) return std::exp(kk*z);
        return std::exp(kk*z)*(1.0 + std::exp(-2.0*kk*(z + h)))/(1.0 + std::exp(-2.0*kk*h));
    };
    const double cph = omega/kk;

    drift_far = Eigen::MatrixXd::Zero(2, nh);
    drift_near = Eigen::MatrixXd::Zero(2*nb, nh);
    energy_balance.assign(nh, 0.0);
    if(o.drift_method == 0 || o.drift_method == 2 || o.drift_method == 4)
    {
        const int nt = 360;
        const cplx pref = omega*C0f/(2.0*o.g)*std::sqrt(2.0/(pi*kk))*std::exp(-I*0.25*pi);
        Eigen::VectorXd ct(nt), stt(nt);
        for(int t = 0; t < nt; ++t) {ct(t) = std::cos(2.0*pi*t/nt); stt(t) = std::sin(2.0*pi*t/nt);}
        for(int j = 0; j < nh; ++j)
        {
            auto kochin = [&](double c, double s_)
            {
                cplx H = 0.0;
                for(int i = 0; i < N; ++i)
                {
                    const panel &q = m.p[i];
                    H += st(i, j)*q.area*fz(q.c(2))*std::exp(-I*kk*(q.c(0)*c + q.c(1)*s_));
                }
                return pref*H;
            };
            double sx = 0.0, sy = 0.0, s2 = 0.0;
            for(int t = 0; t < nt; ++t)
            {
                const double a2 = std::norm(kochin(ct(t), stt(t)));
                sx += a2*ct(t); sy += a2*stt(t); s2 += a2;
            }
            const double dth = 2.0*pi/nt;
            sx *= dth; sy *= dth; s2 *= dth;
            const double cb = std::cos(o.beta[j]), sb = std::sin(o.beta[j]);
            const double cross = 2.0*std::sqrt(2.0*pi/kk)*(kochin(cb, sb)*std::exp(I*0.25*pi)).real();
            const double fac = 0.5*o.rho*o.g*Cgr/cph;
            // without external damping no energy is absorbed: the interaction term equals minus the scattered energy
            // exactly; using that is more accurate where the drift is a small difference of the two (long waves)
            const double cr = o.b_ext.size() ? cross : -s2;
            drift_far(0, j) = -fac*(cr*cb + sx);
            drift_far(1, j) = -fac*(cr*sb + sy);
            energy_balance[j] = s2 > 0.0 ? (cross + s2)/s2 : 0.0;
        }
    }
    if(o.drift_method == 1 || o.drift_method == 2 || o.drift_method == 4 || (o.drift_method == 0 && nb > 1) || o.qtf)
    {
        // velocities of the disturbance at the body centroids (fluid side)
        std::vector<int> bp;
        for(int i = 0; i < N; ++i) if(!m.p[i].lid) bp.push_back(i);
        const int nbp = (int)bp.size();
        std::vector<Eigen::Vector3cd> gv((size_t)nbp*nh, Eigen::Vector3cd::Zero());
#pragma omp parallel for schedule(dynamic, 4)
        for(int a = 0; a < nbp; ++a)
        {
            const int i = bp[a];
            const Vec3 &x = m.p[i].c;
            const Vec3 xm(x(0), x(1), -x(2)), xb(x(0), x(1), -2.0*h - x(2));
            for(int j = 0; j < N; ++j)
            {
                const panel &q = m.p[j];
                double sv; Vec3 g1, g2, g3 = Vec3::Zero();
                rankine_panel(q, x, i == j, sv, g1);
                rankine_panel(q, xm, false, sv, g2);
                g2(2) = -g2(2);
                if(fd) {rankine_panel(q, xb, false, sv, g3); g3(2) = -g3(2);}
                cplx G; Eigen::Vector3cd gW;
                if(fd) fg->eval(x, q.c, G, gW);
                else wave_inf(K, x, q.c, G, gW);
                const Eigen::Vector3cd gt = (g1 + g2 + g3).cast<cplx>() + q.area*gW;
                for(int hh = 0; hh < nh; ++hh)
                    gv[(size_t)a*nh + hh] += c4*st(j, hh)*gt;
            }
        }
        // waterline edges: the disturbance potential at their midpoints (evaluated there, not taken from the centroid)
        struct wl_edge {int panel; Vec3 mid; double dl;};
        std::vector<wl_edge> wl;
        for(int i : bp)
        {
            const panel &q = m.p[i];
            const double tol = 1e-6*(1.0 + q.size);
            for(int e = 0; e < q.nv; ++e)
            {
                const Vec3 &va = q.v[e], &vb = q.v[(e + 1) % q.nv];
                if(std::fabs(va(2)) > tol || std::fabs(vb(2)) > tol || (vb - va).norm() < tol) continue;
                if(std::hypot(q.n(0), q.n(1)) < 1e-9) continue;
                wl.push_back({i, 0.5*(va + vb) + 1e-3*q.size*q.n - Vec3(0.0, 0.0, 1e-3*q.size), (vb - va).norm()});
            }
        }
        const int nw = (int)wl.size();
        Eigen::MatrixXcd pwl = Eigen::MatrixXcd::Zero(nw, nh);
#pragma omp parallel for schedule(dynamic, 4)
        for(int a = 0; a < nw; ++a)
        {
            const Vec3 &x = wl[a].mid;
            const Vec3 xm(x(0), x(1), -x(2)), xb(x(0), x(1), -2.0*h - x(2));
            for(int j = 0; j < N; ++j)
            {
                const panel &q = m.p[j];
                double s1, s2, s3 = 0.0; Vec3 g;
                rankine_panel(q, x, false, s1, g);
                rankine_panel(q, xm, false, s2, g);
                if(fd) rankine_panel(q, xb, false, s3, g);
                cplx G; Eigen::Vector3cd gW;
                if(fd) fg->eval(x, q.c, G, gW);
                else wave_inf(K, x, q.c, G, gW);
                const cplx gt = s1 + s2 + s3 + q.area*G;
                for(int hh = 0; hh < nh; ++hh)
                    pwl(a, hh) += c4*st(j, hh)*gt;
            }
        }
        const bool keep = o.qtf;
        if(keep)
        {
            if(q_bp.empty())
            {
                q_bp = bp;
                for(const auto &e : wl) {q_wlp.push_back(e.panel); q_dl.push_back(e.dl);}
            }
            q_v.emplace_back((size_t)nbp*nh);
            q_X.emplace_back((size_t)nbp*nh);
            q_z.push_back(Eigen::MatrixXcd::Zero(nw, nh));
            q_al.push_back(Eigen::MatrixXcd::Zero(3*nb, nh));
            q_F.push_back(Eigen::MatrixXcd::Zero(3*nb, nh));
        }
        for(int j = 0; j < nh; ++j)
        {
            const double cb = std::cos(o.beta[j]), sb = std::sin(o.beta[j]);
            for(int a = 0; a < nbp; ++a)
            {
                const int i = bp[a];
                const panel &q = m.p[i];
                const int b = q.body;
                const Vec3 r = q.c - o.ref[b];
                const Eigen::Vector3cd xt = rao.block<3,1>(6*b, j), al = rao.block<3,1>(6*b + 3, j);
                // total potential and velocity
                double tz = 1.0;
                if(fd)
                {
                    const double e1 = std::exp(-2.0*kk*(q.c(2) + h));
                    tz = (1.0 - e1)/(1.0 + e1);
                }
                const Eigen::Vector3cd gI(I*kk*cb*phiI(i, j), I*kk*sb*phiI(i, j), kk*tz*phiI(i, j));
                const Eigen::Vector3cd gt = gI + gv[(size_t)a*nh + j];
                const Eigen::Vector3cd X = xt + ccross(al, r.cast<cplx>());
                if(keep) {q_v.back()[(size_t)a*nh + j] = gt; q_X.back()[(size_t)a*nh + j] = X;}
                const double v2 = gt.squaredNorm();
                const cplx xd = X.dot(-I*omega*gt);        // X . conj(-i w grad phi) (dot conjugates the first)
                const double sc = 0.25*o.rho*v2 + 0.5*o.rho*std::conj(xd).real();
                drift_near(2*b, j) += sc*q.n(0)*q.area;
                drift_near(2*b + 1, j) += sc*q.n(1)*q.area;
            }
            for(int a = 0; a < nw; ++a)
            {
                const panel &q = m.p[wl[a].panel];
                const int b = q.body;
                const Vec3 &x = wl[a].mid;
                const Eigen::Vector3cd xt = rao.block<3,1>(6*b, j), al = rao.block<3,1>(6*b + 3, j);
                double fzv = std::exp(kk*x(2));
                if(fd) fzv *= (1.0 + std::exp(-2.0*kk*(x(2) + h)))/(1.0 + std::exp(-2.0*kk*h));
                const cplx pI = -I*o.g/omega*fzv*std::exp(I*kk*(x(0)*cb + x(1)*sb));
                const Vec3 mid = x - o.ref[b];
                const cplx X3 = xt(2) + (al(0)*mid(1) - al(1)*mid(0));
                const cplx zr = I*omega/o.g*(pI + pwl(a, j)) - X3;
                if(keep) q_z.back()(a, j) = zr;
                const double nh2 = std::hypot(q.n(0), q.n(1));
                drift_near(2*b, j) -= 0.25*o.rho*o.g*std::norm(zr)*q.n(0)/nh2*wl[a].dl;
                drift_near(2*b + 1, j) -= 0.25*o.rho*o.g*std::norm(zr)*q.n(1)/nh2*wl[a].dl;
            }
            // rotation of the first-order force: 1/2 Re(alpha x conj(F1)), F1 = -w^2 M xi + c_ext xi - i w b_ext xi
            if(o.drift == 2)
            {
                Eigen::VectorXcd F1 = -omega*omega*(Mm.cast<cplx>()*rao.col(j));
                if(o.c_ext.size()) F1 += o.c_ext.cast<cplx>()*rao.col(j);
                if(o.b_ext.size()) F1 -= I*omega*(o.b_ext.cast<cplx>()*rao.col(j));
                for(int b = 0; b < nb; ++b)
                {
                    const Eigen::Vector3cd al = rao.block<3,1>(6*b + 3, j), f = F1.segment<3>(6*b);
                    if(keep) {q_al.back().block<3,1>(3*b, j) = al; q_F.back().block<3,1>(3*b, j) = f;}
                    const Eigen::Vector3cd t = ccross(al, f.conjugate());
                    drift_near(2*b, j) += 0.5*t(0).real();
                    drift_near(2*b + 1, j) += 0.5*t(1).real();
                }
            }
        }
    }
    // control surface (Ferreira & Lee 1994; momentum balance of the fluid between the body and a fixed surface S_C):
    // per body a vertical cylinder of radius R about the body, closed by a disk below it (or by the sea bed),
    //   F = int_SC [1/4 rho |grad phi|^2 n - 1/2 rho Re(grad phi conj(dphi/dn))] dS - 1/4 rho g oint |zeta|^2 n dl,
    // the yaw moment about the reference point likewise with r x n and r x grad phi; phi the total first-order potential
    // (incident, diffraction, radiation with the motions), n out of the volume about the body
    drift_ctrl = Eigen::MatrixXd::Zero(3*nb, nh);
    if(o.drift_method >= 3)
    {
        static const double gx[4] = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526};
        static const double gw[4] = {0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538};
        auto gauss = [&](double a, double b, double dmax, std::vector<double> &x, std::vector<double> &wq)
        {
            const int ns = std::max(1, (int)std::ceil((b - a)/dmax));
            const double hs = (b - a)/ns;
            for(int s = 0; s < ns; ++s)
                for(int q = 0; q < 4; ++q)
                {
                    x.push_back(a + hs*(s + 0.5*(gx[q] + 1.0)));
                    wq.push_back(0.5*hs*gw[q]);
                }
        };
        const double lam = 2.0*pi/kk;
        for(int b = 0; b < nb; ++b)
        {
            // the body's extent
            double x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300, zmin = 0.0;
            for(const panel &q : m.p)
                if(q.body == b && !q.lid)
                    for(int e = 0; e < q.nv; ++e)
                    {
                        x0 = std::min(x0, q.v[e](0)); x1 = std::max(x1, q.v[e](0));
                        y0 = std::min(y0, q.v[e](1)); y1 = std::max(y1, q.v[e](1));
                        zmin = std::min(zmin, q.v[e](2));
                    }
            const double cx = 0.5*(x0 + x1), cy = 0.5*(y0 + y1);
            double rmax = 0.0;
            for(const panel &q : m.p)
                if(q.body == b && !q.lid)
                    for(int e = 0; e < q.nv; ++e)
                        rmax = std::max(rmax, std::hypot(q.v[e](0) - cx, q.v[e](1) - cy));
            const double R = o.drift_control*rmax, mg = R - rmax;
            double zb = zmin - mg;
            const bool bed = fd && zb <= -h;
            if(bed) zb = -h;
            for(const panel &q : m.p)
                if(q.body != b)
                    for(int e = 0; e < q.nv; ++e)
                        if(std::hypot(q.v[e](0) - cx, q.v[e](1) - cy) < R && q.v[e](2) > zb)
                            throw std::runtime_error("coral::panel_solver: the control surface of body " + std::to_string(b + 1)
                                + " (radius " + std::to_string(R) + " m) reaches body " + std::to_string(q.body + 1)
                                + "; a smaller drift_control factor, or drift_method near");
            // the points: wall (theta, z), disk (theta, r), waterline (theta); weights include the surface element
            const double ds = std::min(0.5*mg, lam/8.0);
            const int nt = std::max(32, 4*(int)std::ceil(2.0*pi*R/ds/4.0));
            const bool deep = kk*(-zb) > 3.0;
            const int ntd = deep ? std::max(32, 4*(int)std::ceil(2.0*pi*R/(0.5*mg)/4.0)) : nt;
            std::vector<double> zq, wz, rq, wr;
            gauss(zb, 0.0, std::min(mg, 2.0/kk), zq, wz);
            if(!bed) gauss(0.0, R, deep ? mg : std::min(mg, 2.0*ds), rq, wr);
            struct cpt {Vec3 x, n; double w; int kind;};     // kind 0 wall or disk, 1 waterline
            std::vector<cpt> pts;
            for(int t = 0; t < nt; ++t)
            {
                const double th = 2.0*pi*(t + 0.5)/nt, ct_ = std::cos(th), st_ = std::sin(th);
                const Vec3 nn(ct_, st_, 0.0);
                for(size_t a = 0; a < zq.size(); ++a)
                    pts.push_back({Vec3(cx + R*ct_, cy + R*st_, zq[a]), nn, 2.0*pi/nt*R*wz[a], 0});
                pts.push_back({Vec3(cx + R*ct_, cy + R*st_, 0.0), nn, 2.0*pi/nt*R, 1});
            }
            // the disk in rings, the number of points on each in proportion to its radius
            for(size_t a = 0; a < rq.size(); ++a)
            {
                const int nr_ = std::max(8, (int)std::ceil(ntd*rq[a]/R));
                for(int t = 0; t < nr_; ++t)
                {
                    const double th = 2.0*pi*(t + 0.5)/nr_;
                    pts.push_back({Vec3(cx + rq[a]*std::cos(th), cy + rq[a]*std::sin(th), zb), Vec3(0.0, 0.0, -1.0),
                                   2.0*pi/nr_*rq[a]*wr[a], 0});
                }
            }
            const int np_ = (int)pts.size();
            std::vector<cplx> pv((size_t)np_*nh);
            std::vector<Eigen::Vector3cd> gvv((size_t)np_*nh);
#pragma omp parallel for schedule(dynamic, 8)
            for(int a = 0; a < np_; ++a)
            {
                const Vec3 &x = pts[a].x;
                const Vec3 xm(x(0), x(1), -x(2)), xb(x(0), x(1), -2.0*h - x(2));
                std::vector<cplx> p0(nh, 0.0);
                std::vector<Eigen::Vector3cd> g0(nh, Eigen::Vector3cd::Zero());
                for(int j = 0; j < N; ++j)
                {
                    const panel &q = m.p[j];
                    double s1, s2, s3 = 0.0; Vec3 g1, g2, g3 = Vec3::Zero();
                    rankine_panel(q, x, false, s1, g1);
                    rankine_panel(q, xm, false, s2, g2);
                    g2(2) = -g2(2);
                    if(fd) {rankine_panel(q, xb, false, s3, g3); g3(2) = -g3(2);}
                    cplx G; Eigen::Vector3cd gW;
                    if(fd) fg->eval(x, q.c, G, gW);
                    else wave_inf(K, x, q.c, G, gW);
                    const cplx pt = s1 + s2 + s3 + q.area*G;
                    const Eigen::Vector3cd gt = (g1 + g2 + g3).cast<cplx>() + q.area*gW;
                    for(int hh = 0; hh < nh; ++hh)
                    {
                        p0[hh] += c4*st(j, hh)*pt;
                        g0[hh] += c4*st(j, hh)*gt;
                    }
                }
                for(int hh = 0; hh < nh; ++hh)
                {
                    const double cb = std::cos(o.beta[hh]), sb = std::sin(o.beta[hh]);
                    double tz = 1.0;
                    if(fd)
                    {
                        const double e1 = std::exp(-2.0*kk*(x(2) + h));
                        tz = (1.0 - e1)/(1.0 + e1);
                    }
                    const cplx pI = -I*o.g/omega*fz(x(2))*std::exp(I*kk*(x(0)*cb + x(1)*sb));
                    pv[(size_t)a*nh + hh] = p0[hh] + pI;
                    gvv[(size_t)a*nh + hh] = g0[hh] + Eigen::Vector3cd(I*kk*cb*pI, I*kk*sb*pI, kk*tz*pI);
                }
            }
            const Vec3 &rf = o.ref[b];
            for(int a = 0; a < np_; ++a)
            {
                const cpt &c = pts[a];
                const double rxn = (c.x(0) - rf(0))*c.n(1) - (c.x(1) - rf(1))*c.n(0);
                for(int hh = 0; hh < nh; ++hh)
                {
                    if(c.kind == 1)
                    {
                        const double z2 = std::norm(I*omega/o.g*pv[(size_t)a*nh + hh]);
                        drift_ctrl(3*b, hh) -= 0.25*o.rho*o.g*z2*c.n(0)*c.w;
                        drift_ctrl(3*b + 1, hh) -= 0.25*o.rho*o.g*z2*c.n(1)*c.w;
                        drift_ctrl(3*b + 2, hh) -= 0.25*o.rho*o.g*z2*rxn*c.w;
                        continue;
                    }
                    const Eigen::Vector3cd &v = gvv[(size_t)a*nh + hh];
                    const cplx vn = v(0)*c.n(0) + v(1)*c.n(1) + v(2)*c.n(2);
                    const double sc = 0.25*o.rho*v.squaredNorm();
                    const cplx rv = (c.x(0) - rf(0))*v(1) - (c.x(1) - rf(1))*v(0);
                    drift_ctrl(3*b, hh) += c.w*(sc*c.n(0) - 0.5*o.rho*(v(0)*std::conj(vn)).real());
                    drift_ctrl(3*b + 1, hh) += c.w*(sc*c.n(1) - 0.5*o.rho*(v(1)*std::conj(vn)).real());
                    drift_ctrl(3*b + 2, hh) += c.w*(sc*rxn - 0.5*o.rho*(rv*std::conj(vn)).real());
                }
            }
        }
    }
    if(o.verbose && o.drift_method >= 2)
        for(int j = 0; j < nh; ++j)
            for(int b = 0; b < nb; ++b)
            {
                std::cout << "CORAL panel: drift w " << omega << " heading " << j + 1 << " body " << b + 1 << ":";
                if(o.drift_method != 3)
                    std::cout << " far " << (nb == 1 ? drift_far(0, j) : 0.0) << " " << (nb == 1 ? drift_far(1, j) : 0.0)
                              << ", near " << drift_near(2*b, j) << " " << drift_near(2*b + 1, j);
                if(o.drift_method >= 3)
                    std::cout << (o.drift_method == 4 ? "," : "") << " control " << drift_ctrl(3*b, j) << " "
                              << drift_ctrl(3*b + 1, j) << " " << drift_ctrl(3*b + 2, j);
                std::cout << std::endl;
            }
    // stored: the control surface if computed, else the far field for one body, else the near field
    for(int j = 0; j < nh; ++j)
    {
        db.D[k][j].setZero();
        if(o.drift_method >= 3)
            for(int b = 0; b < nb; ++b)
            {
                db.D[k][j](6*b) = drift_ctrl(3*b, j);
                db.D[k][j](6*b + 1) = drift_ctrl(3*b + 1, j);
                db.D[k][j](6*b + 5) = drift_ctrl(3*b + 2, j);
            }
        else if(o.drift_method != 1 && nb == 1)
        {
            db.D[k][j](0) = drift_far(0, j);
            db.D[k][j](1) = drift_far(1, j);
        }
        else
            for(int b = 0; b < nb; ++b)
            {
                db.D[k][j](6*b) = drift_near(2*b, j);
                db.D[k][j](6*b + 1) = drift_near(2*b + 1, j);
            }
    }
}

void panel_solver::solve_ainf(hydro_db &db)
{
    const int nr = 6*nb;
    const double c4 = -1.0/(4.0*pi);
    Eigen::MatrixXd S = c4*(Sr - Si), D = c4*(Dr - Di);
    if(fd)
    {
        // w -> infinity in depth h: phi = 0 at z = 0, dphi/dz = 0 at z = -h; images at zeta + 4hn (+), -zeta + 4hn (-),
        // -zeta - 2h + 4hn (+), zeta + 2h + 4hn (-); the three nearest exactly over the panels, the rest from the centroids,
        // |n| <= 40 (the groups of four cancel to 1/n^3)
        const double h = o.depth;
        S += c4*Sb;
        D += c4*Db;
#pragma omp parallel for schedule(dynamic, 8)
        for(int a = 0; a < (int)rows.size(); ++a)
        {
            const int i = rows[a];
            const Vec3 &x = m.p[i].c, &ni = m.p[i].n;
            for(int j = 0; j < N; ++j)
            {
                const double zt = m.p[j].c(2);
                const double dx = x(0) - m.p[j].c(0), dy = x(1) - m.p[j].c(1), R2 = dx*dx + dy*dy;
                double v = 0.0; Vec3 g = Vec3::Zero();
                for(int n = -40; n <= 40; ++n)
                {
                    const double zc[4] = {zt + 4*h*n, -zt + 4*h*n, -zt - 2*h + 4*h*n, zt + 2*h + 4*h*n};
                    const double sg[4] = {1.0, -1.0, 1.0, -1.0};
                    for(int t = 0; t < 4; ++t)
                    {
                        if(n == 0 && t < 3) continue;
                        const double dz = x(2) - zc[t], r = std::sqrt(R2 + dz*dz), r3 = r*r*r;
                        v += sg[t]/r;
                        g -= sg[t]*Vec3(dx, dy, dz)/r3;
                    }
                }
                S(a, j) += c4*m.p[j].area*v;
                D(a, j) += c4*m.p[j].area*ni.dot(g);
            }
        }
    }
    Eigen::MatrixXd sigma, phi;
    solve_system(S, D, nj, sigma, phi);
    Eigen::MatrixXd nA = nj;
    for(int i = 0; i < N; ++i)
        nA.row(i) *= m.p[i].area;
    db.Ainf = -o.rho*(nA.transpose()*phi);
    db.has_ainf = true;
    (void)nr;
}

hydro_db panel_solver::solve()
{
    using clk = std::chrono::steady_clock;
    const auto t0 = clk::now();
    auto secs = [&t0](){return std::chrono::duration<double>(clk::now() - t0).count();};

    hydro_db db;
    std::vector<double> w = o.w;
    std::sort(w.begin(), w.end());
    db.resize(nb, (int)w.size(), (int)o.beta.size());
    db.rho = o.rho;
    db.g = o.g;
    db.depth = o.depth;
    db.w = w;
    db.beta = o.beta;
    hydrostatics(db);
    db.has_drift = o.drift > 0;
    if(o.verbose)
        std::cout << "CORAL panel: " << N << " panels, " << nb << " bodies, " << w.size() << " frequencies, "
                  << o.beta.size() << " headings" << std::endl;
    if(o.verbose && sym)
        std::cout << "CORAL panel: symmetric about y = 0, " << rows.size() << " panels solved" << std::endl;
    rankine();
    if(o.verbose)
        std::cout << "CORAL panel: Rankine influence " << secs() << " s" << std::endl;
    if(o.ainf)
        solve_ainf(db);
    for(int k = 0; k < (int)w.size(); ++k)
    {
        solve_frequency(w[k], db, k);
        if(o.verbose)
            std::cout << "CORAL panel: w " << w[k] << " rad/s (" << k + 1 << "/" << w.size() << ") " << secs() << " s"
                      << std::endl;
    }
    if(o.qtf)
        build_qtf(db);
    db.check();
    return db;
}

void panel_solver::build_qtf(hydro_db &db) const
{
    const int n = (int)q_v.size(), nh = (int)o.beta.size(), nbp = (int)q_bp.size(), nw = (int)q_wlp.size();
    if(n != db.nfreq())
        return;
    db.resize_qtf();
    db.has_qtf = true;
    const cplx I(0.0, 1.0);
#pragma omp parallel for schedule(dynamic, 1)
    for(int k = 0; k < n; ++k)
        for(int l = 0; l <= k; ++l)
            for(int j = 0; j < nh; ++j)
            {
                const double wk = db.w[k], wl_ = db.w[l];
                Eigen::VectorXcd T = Eigen::VectorXcd::Zero(6*nb);
                for(int a = 0; a < nbp; ++a)
                {
                    const panel &q = m.p[q_bp[a]];
                    const Eigen::Vector3cd &vk = q_v[k][(size_t)a*nh + j], &vl = q_v[l][(size_t)a*nh + j];
                    const Eigen::Vector3cd &Xk = q_X[k][(size_t)a*nh + j], &Xl = q_X[l][(size_t)a*nh + j];
                    // Eigen's dot conjugates its first argument
                    const cplx s = 0.25*o.rho*(vl.dot(vk) + (-I*wl_*vl).dot(Xk) + Xl.dot(-I*wk*vk));
                    T(6*q.body) += s*q.n(0)*q.area;
                    T(6*q.body + 1) += s*q.n(1)*q.area;
                }
                for(int a = 0; a < nw; ++a)
                {
                    const panel &q = m.p[q_wlp[a]];
                    const double nh2 = std::hypot(q.n(0), q.n(1));
                    const cplx s = -0.25*o.rho*o.g*q_z[k](a, j)*std::conj(q_z[l](a, j))*q_dl[a]/nh2;
                    T(6*q.body) += s*q.n(0);
                    T(6*q.body + 1) += s*q.n(1);
                }
                if(o.drift == 2)
                    for(int b = 0; b < nb; ++b)
                    {
                        const Eigen::Vector3cd ak = q_al[k].block<3,1>(3*b, j), al = q_al[l].block<3,1>(3*b, j);
                        const Eigen::Vector3cd Fk = q_F[k].block<3,1>(3*b, j), Fl = q_F[l].block<3,1>(3*b, j);
                        const Eigen::Vector3cd t = 0.25*(ccross(ak, Fl.conjugate()) + ccross(al.conjugate(), Fk));
                        T(6*b) += t(0);
                        T(6*b + 1) += t(1);
                    }
                // exp(i w t), as the database
                db.qtf_at(k, l, j) = T.conjugate();
                db.qtf_at(l, k, j) = T;
            }
}

}
