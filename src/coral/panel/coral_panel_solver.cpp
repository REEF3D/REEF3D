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
#include<memory>
#include<stdexcept>

namespace coral
{
namespace
{
    constexpr double pi = 3.14159265358979323846;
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

void panel_solver::rankine()
{
    Sr.resize(N, N); Si.resize(N, N); Dr.resize(N, N); Di.resize(N, N);
    if(fd) {Sb.resize(N, N); Db.resize(N, N);}
    const double h = o.depth;
#pragma omp parallel for schedule(dynamic, 8)
    for(int i = 0; i < N; ++i)
    {
        const Vec3 &x = m.p[i].c, &ni = m.p[i].n;
        const Vec3 xm(x(0), x(1), -x(2)), xb(x(0), x(1), -2.0*h - x(2));
        for(int j = 0; j < N; ++j)
        {
            double s; Vec3 g;
            rankine_panel(m.p[j], x, i == j, s, g);
            Sr(i, j) = s;
            Dr(i, j) = ni.dot(g);
            // lid: the condition taken on the side opposite to n (below the lid, inside the body)
            if(i == j && m.p[i].lid)
                Dr(i, j) = -Dr(i, j);
            // 1/r1: the field point mirrored; d/dz changes sign
            rankine_panel(m.p[j], xm, false, s, g);
            Si(i, j) = s;
            Di(i, j) = ni(0)*g(0) + ni(1)*g(1) - ni(2)*g(2);
            // 1/r2: mirrored about the sea bed
            if(fd)
            {
                rankine_panel(m.p[j], xb, false, s, g);
                Sb(i, j) = s;
                Db(i, j) = ni(0)*g(0) + ni(1)*g(1) - ni(2)*g(2);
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
    Eigen::MatrixXcd S(N, N), D(N, N);
    const double c4 = -1.0/(4.0*pi);
    std::unique_ptr<fd_green> fg;
    if(fd) fg = std::make_unique<fd_green>(K, o.depth);
    const double kw = fd ? fg->k0 : K;      // wave number
    // the wave part from the centroids, symmetric in the two points (the horizontal gradient antisymmetric)
#pragma omp parallel for schedule(dynamic, 4)
    for(int i = 0; i < N; ++i)
    {
        const panel &pi_ = m.p[i];
        for(int j = i; j < N; ++j)
        {
            const panel &pj = m.p[j];
            cplx G; Eigen::Vector3cd gG, gGt;
            if(fd)
                fg->eval(pi_.c, pj.c, G, gG, &gGt);
            else
            {
                wave_inf(K, pi_.c, pj.c, G, gG);
                gGt << -gG(0), -gG(1), gG(2);
            }
            // at x_i from panel j, and at x_j from panel i (G symmetric; its gradient with respect to x_j is gGt)
            const cplx dij = pi_.n(0)*gG(0) + pi_.n(1)*gG(1) + pi_.n(2)*gG(2);
            const double sb_ij = fd ? Sb(i, j) : 0.0, db_ij = fd ? Db(i, j) : 0.0;
            S(i, j) = c4*(Sr(i, j) + Si(i, j) + sb_ij + pj.area*G);
            D(i, j) = c4*(Dr(i, j) + Di(i, j) + db_ij + pj.area*dij);
            if(j != i)
            {
                const cplx dji = pj.n(0)*gGt(0) + pj.n(1)*gGt(1) + pj.n(2)*gGt(2);
                const double sb_ji = fd ? Sb(j, i) : 0.0, db_ji = fd ? Db(j, i) : 0.0;
                S(j, i) = c4*(Sr(j, i) + Si(j, i) + sb_ji + pi_.area*G);
                D(j, i) = c4*(Dr(j, i) + Di(j, i) + db_ji + pi_.area*dji);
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

    Eigen::PartialPivLU<Eigen::MatrixXcd> lu(D);
    const Eigen::MatrixXcd sigma = lu.solve(rhs);
    const Eigen::MatrixXcd phi = S*sigma;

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
        for(int i = 0; i < N; ++i)
        {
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
                S(i, j) += c4*m.p[j].area*v;
                D(i, j) += c4*m.p[j].area*ni.dot(g);
            }
        }
    }
    Eigen::PartialPivLU<Eigen::MatrixXd> lu(D);
    const Eigen::MatrixXd phi = S*lu.solve(nj);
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
    if(o.verbose)
        std::cout << "CORAL panel: " << N << " panels, " << nb << " bodies, " << w.size() << " frequencies, "
                  << o.beta.size() << " headings" << std::endl;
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
    db.check();
    return db;
}

}
