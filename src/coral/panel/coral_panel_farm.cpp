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

// Hydrodynamic interaction of identical bodies (Kagemoto & Yue 1986; propagating partial waves): the isolated body is
// solved once per frequency; the bodies interact through cylindrical partial waves.
//
// Partial waves about a body's centre c (r, theta horizontal polar coordinates about c, V(z) = cosh k(z + h)/cosh kh,
// e^{kz} deep):
//   incident (regular)  V(z) J_m(k r) e^{i m theta},   scattered (outgoing)  V(z) H_m(k r) e^{i m theta},   |m| <= M,
//   M = k rho_max + 10 (rho_max the body's horizontal radius about c).
// The isolated body (bodies' panels translated copies of body 1's, references translated with them):
// - the diffraction of each incident partial wave and the radiation of each mode (unit normal velocity) by the panel
//   method; the outgoing coefficients of a source distribution by Graf's addition theorem (as the far free-surface points
//   of the second-order potential, coral_panel_second.cpp): A_n = sum_j c4 sigma_j S_j 2 pi i C V(zeta_j) J_n(k rho_j)
//   e^{-i n alpha_j};
// - so the diffraction transfer matrix B (outgoing coefficients per incident partial wave), the radiation
//   characteristics R (per mode), the forces int (phi_I + phi_S) n_j dS of each incident partial wave (G) and of each
//   radiation mode (F0).
// Interaction: the waves incident on body b are the ambient wave (Jacobi-Anger: -i g/w e^{i k.c_b} i^m e^{-i m beta})
// and the outgoing waves of the other bodies translated (Graf: H_n(k r_c) e^{i n theta_c} = sum_m H_{n-m}(k L)
// e^{i (n-m) alpha} J_m(k r_b) e^{i m theta_b}, (L, alpha) the polar coordinates of c_b - c_c):
//   a_b = a0_b + sum_{c != b} T_bc (B a_c + R u_c),
// solved for the bodies fixed (a0 the ambient wave) and for each mode of each body moving with unit velocity (a0 = 0).
// The forces on body b are G a_b (+ F0 for its own motion): the added mass, damping and excitation of all bodies,
// coupled. The near-field drift and QTF use the first-order fields on each body's panels and waterline from the
// isolated responses weighted with the body's incident partial waves and velocities.
// Left out: the evanescent modes between the bodies (they decay like exp(-pi L/h) and, in deep water, like 1/(K L)^3:
// for spacings of several body sizes), and so the bodies' interaction at infinite frequency (A_inf block-diagonal, the
// isolated body's). The far-field and control-surface drift are not available (near field).

#include "coral/panel/coral_panel_green.h"
#include "coral/panel/coral_panel_solver.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <vector>

namespace coral {
namespace {
constexpr double pi = 3.14159265358979323846;
using cplx = std::complex<double>;
Eigen::Vector3cd ccross3(const Eigen::Vector3cd &a, const Eigen::Vector3cd &b)
{
    return Eigen::Vector3cd(a(1) * b(2) - a(2) * b(1), a(2) * b(0) - a(0) * b(2), a(0) * b(1) - a(1) * b(0));
}
// J_m and H_m^(1) of any sign of m from the orders 0 .. |m|
double jn(const std::vector<double> &J, int m)
{
    const int am = std::abs(m);
    return (m < 0 && am % 2) ? -J[am] : J[am];
}
cplx hn(const std::vector<double> &J, const std::vector<double> &Y, int m)
{
    const int am = std::abs(m);
    const cplx v(J[am], Y[am]);
    return (m < 0 && am % 2) ? -v : v;
}
}  // namespace

void panel_solver::solve_interaction(hydro_db &db)
{
    using clk = std::chrono::steady_clock;
    const auto t0 = clk::now();
    auto secs = [&t0]()
    { return std::chrono::duration<double>(clk::now() - t0).count(); };
    const int nh = (int)o.beta.size(), nf = (int)db.w.size(), nd = 6 * nb;
    const double h = o.depth, c4 = -1.0 / (4.0 * pi);
    const cplx I(0.0, 1.0);
    if(o.qtf_potential)
        throw std::runtime_error("coral::panel_solver: interaction: the second-order potential (qtf_potential) is not available");

    // the bodies: body panel j of body b (lids left out: their grids may differ) is body panel j of body 1 translated by d_b
    std::vector<std::vector<int>> pb(nb), ph(nb);
    for(int i = 0; i < N; ++i)
    {
        pb[m.p[i].body].push_back(i);
        if(!m.p[i].lid)
            ph[m.p[i].body].push_back(i);
    }
    std::vector<Vec3> d(nb, Vec3::Zero());
    double ext = 1.0;
    for(const panel &q : m.p)
        ext = std::max(ext, q.c.cwiseAbs().maxCoeff());
    for(int b = 1; b < nb; ++b)
    {
        if(ph[b].size() != ph[0].size())
            throw std::runtime_error("coral::panel_solver: interaction: body " + std::to_string(b + 1) + " has another number of panels than body 1");
        d[b] = m.p[ph[b][0]].c - m.p[ph[0][0]].c;
        for(size_t j = 0; j < ph[0].size(); ++j)
        {
            const panel &p0 = m.p[ph[0][j]], &p1 = m.p[ph[b][j]];
            if((p1.c - p0.c - d[b]).norm() > 1e-6 * ext || (p1.n - p0.n).norm() > 1e-6 || std::fabs(p1.area - p0.area) > 1e-6 * p0.area)
                throw std::runtime_error("coral::panel_solver: interaction: body " + std::to_string(b + 1) + " is not a translated copy of body 1 (the same mesh, not rotated): body panel " + std::to_string(j + 1) + " differs by " + std::to_string((p1.c - p0.c - d[b]).norm()) + " m in its centroid, " + std::to_string((p1.n - p0.n).norm()) + " in its normal");
        }
        if(std::fabs(d[b](2)) > 1e-6 * ext)
            throw std::runtime_error("coral::panel_solver: interaction: the bodies must be at the same height");
        if((o.ref[b] - o.ref[0] - d[b]).norm() > 1e-6 * ext)
            throw std::runtime_error("coral::panel_solver: interaction: the reference point of body " + std::to_string(b + 1) + " must be body 1's translated with the body");
    }

    // the isolated body
    panel_mesh im;
    for(int j : pb[0])
    {
        panel q = m.p[j];
        q.body = 0;
        im.p.push_back(q);
    }
    panel_options oi = o;
    oi.name = {o.name[0]};
    oi.ref = {o.ref[0]};
    oi.drift = 0;
    oi.qtf = false;
    oi.qtf_potential = false;
    oi.qtf_sum = 0.0;
    oi.verbose = false;
    oi.interaction = false;
    oi.mass.clear();
    oi.cog.clear();
    oi.inertia.clear();
    oi.c_ext.resize(0, 0);
    oi.b_ext.resize(0, 0);
    panel_solver iso(im, oi);
    const int N0 = iso.N;
    iso.rankine();
    if(o.ainf)
    {
        hydro_db t;
        t.resize(1, 1, 1);
        iso.solve_ainf(t);
        db.Ainf = MatX::Zero(nd, nd);
        for(int b = 0; b < nb; ++b)
            db.Ainf.block<6, 6>(6 * b, 6 * b) = t.Ainf;
        db.has_ainf = true;
    }
    // the centre of the partial waves: the middle of the body's horizontal extent; its radius about it
    double x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300;
    for(const panel &q : im.p)
    {
        x0 = std::min(x0, q.c(0));
        x1 = std::max(x1, q.c(0));
        y0 = std::min(y0, q.c(1));
        y1 = std::max(y1, q.c(1));
    }
    const Vec3 c0(0.5 * (x0 + x1), 0.5 * (y0 + y1), 0.0);
    double rho_max = 0.0;
    for(const panel &q : im.p)
        rho_max = std::max(rho_max, std::hypot(q.c(0) - c0(0), q.c(1) - c0(1)));
    std::vector<Vec3> cb(nb);
    for(int b = 0; b < nb; ++b)
        cb[b] = c0 + d[b];
    for(int b = 0; b < nb; ++b)
        for(int c = 0; c < b; ++c)
            if(std::hypot(cb[b](0) - cb[c](0), cb[b](1) - cb[c](1)) < 2.0 * rho_max)
                throw std::runtime_error("coral::panel_solver: interaction: bodies " + std::to_string(c + 1) + " and " + std::to_string(b + 1) + " are closer than twice their radius (their circles overlap)");

    // the body panels and waterline edges of body 1 (as in drift), and of all bodies for the near field
    std::vector<int> bp0;
    for(int i = 0; i < N0; ++i)
        if(!im.p[i].lid)
            bp0.push_back(i);
    const int nbp0 = (int)bp0.size();
    struct wl_edge
    {
        int panel;
        Vec3 mid;
        double dl;
    };
    std::vector<wl_edge> wl0;
    for(int i : bp0)
    {
        const panel &q = im.p[i];
        const double tol = 1e-6 * (1.0 + q.size);
        for(int e = 0; e < q.nv; ++e)
        {
            const Vec3 &va = q.v[e], &vb = q.v[(e + 1) % q.nv];
            if(std::fabs(va(2)) > tol || std::fabs(vb(2)) > tol || (vb - va).norm() < tol)
                continue;
            if(std::hypot(q.n(0), q.n(1)) < 1e-9)
                continue;
            wl0.push_back({i, 0.5 * (va + vb) + 1e-3 * q.size * q.n - Vec3(0.0, 0.0, 1e-3 * q.size), (vb - va).norm()});
        }
    }
    const int nw0 = (int)wl0.size();
    if(o.drift > 0)
    {
        // iso body panel bp0[t] is body panel t of each body (ph[b][t])
        std::vector<int> pos(N0, -1);
        for(int t = 0; t < nbp0; ++t)
            pos[bp0[t]] = t;
        std::vector<int> bp, wlp;
        std::vector<Vec3> wmid;
        std::vector<double> dl;
        for(int b = 0; b < nb; ++b)
            for(int t = 0; t < nbp0; ++t)
                bp.push_back(ph[b][t]);
        for(int b = 0; b < nb; ++b)
            for(const auto &e : wl0)
            {
                wlp.push_back(ph[b][pos[e.panel]]);
                wmid.push_back(e.mid + d[b]);
                dl.push_back(e.dl);
            }
        near_geometry(bp, wlp, wmid, dl);
    }
    // mass and stiffness of the free bodies (as drift)
    MatX Mm = MatX::Zero(nd, nd), Cg = MatX::Zero(nd, nd);
    if(o.drift == 2)
        for(int b = 0; b < nb; ++b)
        {
            const double mb = o.mass[b];
            const Vec3 r = o.cog[b] - o.ref[b];
            Mat3 rx;
            rx << 0, -r(2), r(1), r(2), 0, -r(0), -r(1), r(0), 0;
            Mm.block<3, 3>(6 * b, 6 * b) = mb * Mat3::Identity();
            Mm.block<3, 3>(6 * b, 6 * b + 3) = -mb * rx;
            Mm.block<3, 3>(6 * b + 3, 6 * b) = mb * rx;
            Mm.block<3, 3>(6 * b + 3, 6 * b + 3) = o.inertia[b] - mb * rx * rx;
            Cg(6 * b + 3, 6 * b + 3) = Cg(6 * b + 4, 6 * b + 4) = -mb * o.g * r(2);
            Cg(6 * b + 3, 6 * b + 5) = mb * o.g * r(0);
            Cg(6 * b + 4, 6 * b + 5) = mb * o.g * r(1);
        }
    if(o.verbose)
        std::cout << "CORAL panel: interaction of " << nb << " bodies (" << N0 << " panels each), partial waves about ("
                  << c0(0) << ", " << c0(1) << ") of body 1, radius " << rho_max << " m" << std::endl;

    // the isolated body at one frequency, partial waves |m| <= M: the forces of the radiation modes (F0) and of the
    // incident partial waves (G), the outgoing coefficients of both (Rr, Bd), and for the drift the scattered fields of
    // every column: velocity at the body panels (gv), potential at the waterline points (pw)
    struct iso_fd
    {
        double w = 0.0;
        int M = 0;
        Eigen::MatrixXcd F0, G, Rr, Bd, pw;
        std::vector<Eigen::MatrixXcd> gv;
    };
    auto wavenumber = [&](double omega)
    {
        const double K = omega * omega / o.g;
        return fd ? fd_green(K, h).k0 : K;
    };
    auto Vf = [&](double kw, double z)
    {
        if(!fd)
            return std::exp(kw * z);
        return std::exp(kw * z) * (1.0 + std::exp(-2.0 * kw * (z + h))) / (1.0 + std::exp(-2.0 * kw * h));
    };
    // the partial waves |m| <= M and their gradient at a point (relative to c0): column M + m
    auto partial = [&](double kw, int M, const Vec3 &x, Eigen::VectorXcd &p, Eigen::MatrixXcd &g)
    {
        const int nm = 2 * M + 1;
        const double dx = x(0) - c0(0), dy = x(1) - c0(1), r = std::max(std::hypot(dx, dy), 1e-9 * (1.0 + rho_max));
        const double th = std::atan2(dy, dx), ct = std::cos(th), st = std::sin(th), kr = kw * r;
        const double z = std::min(0.0, x(2)), v = Vf(kw, z);
        double vz = kw * v;  // dV/dz
        if(fd)
        {
            const double e1 = std::exp(-2.0 * kw * (z + h));
            vz = kw * (1.0 - e1) / (1.0 + e1) * v;
        }
        p.resize(nm);
        g.resize(3, nm);
        std::vector<double> Jv(M + 2);
        bessel_jn(M + 1, kr, Jv.data());
        for(int mm = -M; mm <= M; ++mm)
        {
            const cplx e = std::exp(I * (double)mm * th);
            const double J = jn(Jv, mm), Jd = 0.5 * (jn(Jv, mm - 1) - jn(Jv, mm + 1));
            const cplx dr = v * kw * Jd * e, dt = v * I * (double)mm / r * J * e;
            p(M + mm) = v * J * e;
            g(0, M + mm) = ct * dr - st * dt;
            g(1, M + mm) = st * dr + ct * dt;
            g(2, M + mm) = vz * J * e;
        }
    };
    auto solve_iso = [&](double omega, int M)
    {
        iso_fd r;
        r.w = omega;
        r.M = M;
        const double K = omega * omega / o.g;
        std::unique_ptr<fd_green> fg;
        if(fd)
        {
            fg = std::make_unique<fd_green>(K, h);
            if(N0 > 300)
                fg->tabulate();
        }
        const double kw = fd ? fg->k0 : K;
        const double C = fd ? kw * kw / ((kw * kw - K * K) * h + K) : K;
        const int nm = 2 * M + 1, nc = 6 + nm;
        // radiation (unit normal velocity) and the diffraction of the incident partial waves
        Eigen::MatrixXcd S, D;
        iso.influence(omega, fg.get(), S, D);
        Eigen::MatrixXcd rhs = Eigen::MatrixXcd::Zero(N0, nc), phiP = Eigen::MatrixXcd::Zero(N0, nm);
        rhs.leftCols(6) = iso.nj.cast<cplx>();
        for(int i = 0; i < N0; ++i)
        {
            if(im.p[i].lid)
                continue;
            Eigen::VectorXcd p;
            Eigen::MatrixXcd g;
            partial(kw, M, im.p[i].c, p, g);
            phiP.row(i) = p.transpose();
            const Eigen::Vector3cd n = im.p[i].n.cast<cplx>();
            rhs.block(i, 6, 1, nm) = -(n.transpose() * g);
        }
        Eigen::MatrixXcd sigma, phi;
        iso.solve_system(S, D, rhs, sigma, phi);
        Eigen::MatrixXd nA = iso.nj;
        for(int i = 0; i < N0; ++i)
            nA.row(i) *= im.p[i].area;
        r.F0 = nA.transpose().cast<cplx>() * phi.leftCols(6);            // int phi_R n
        r.G = nA.transpose().cast<cplx>() * (phiP + phi.rightCols(nm));  // int (phi_I + phi_S) n
        // the outgoing coefficients of each column's sources
        Eigen::MatrixXcd Aout = Eigen::MatrixXcd::Zero(nm, nc);
        std::vector<double> Jr(M + 1);
        for(int j = 0; j < N0; ++j)
        {
            const panel &q = im.p[j];
            const double dx = q.c(0) - c0(0), dy = q.c(1) - c0(1), rho = std::hypot(dx, dy), al = std::atan2(dy, dx);
            const cplx w = c4 * q.area * 2.0 * pi * I * C * Vf(kw, std::min(0.0, q.c(2)));
            bessel_jn(M, kw * rho, Jr.data());
            for(int mm = -M; mm <= M; ++mm)
                Aout.row(M + mm) += (w * jn(Jr, mm) * std::exp(-I * (double)mm * al)) * sigma.row(j);
        }
        r.Rr = Aout.leftCols(6);
        r.Bd = Aout.rightCols(nm);
        if(o.drift <= 0)
            return r;
        // the scattered fields: velocity at the body panels (fluid side), potential at the waterline points
        r.gv.assign(nbp0, Eigen::MatrixXcd::Zero(3, nc));
#pragma omp parallel for schedule(dynamic, 4)
        for(int aa = 0; aa < nbp0; ++aa)
        {
            const int i = bp0[aa];
            const Vec3 &x = im.p[i].c;
            const Vec3 xm(x(0), x(1), -x(2)), xb(x(0), x(1), -2.0 * h - x(2));
            for(int j = 0; j < N0; ++j)
            {
                const panel &q = im.p[j];
                double sv;
                Vec3 g1, g2, g3 = Vec3::Zero();
                rankine_panel(q, x, i == j, sv, g1);
                rankine_panel(q, xm, false, sv, g2);
                g2(2) = -g2(2);
                if(fd)
                {
                    rankine_panel(q, xb, false, sv, g3);
                    g3(2) = -g3(2);
                }
                cplx Gv;
                Eigen::Vector3cd gW;
                if(fd)
                    fg->eval(x, q.c, Gv, gW);
                else
                    wave_inf(K, x, q.c, Gv, gW);
                const Eigen::Vector3cd gt = c4 * ((g1 + g2 + g3).cast<cplx>() + q.area * gW);
                r.gv[aa] += gt * sigma.row(j);
            }
        }
        r.pw = Eigen::MatrixXcd::Zero(nw0, nc);
#pragma omp parallel for schedule(dynamic, 4)
        for(int aa = 0; aa < nw0; ++aa)
        {
            const Vec3 &x = wl0[aa].mid;
            const Vec3 xm(x(0), x(1), -x(2)), xb(x(0), x(1), -2.0 * h - x(2));
            for(int j = 0; j < N0; ++j)
            {
                const panel &q = im.p[j];
                double s1, s2, s3 = 0.0;
                Vec3 g;
                rankine_panel(q, x, false, s1, g);
                rankine_panel(q, xm, false, s2, g);
                if(fd)
                    rankine_panel(q, xb, false, s3, g);
                cplx Gv;
                Eigen::Vector3cd gW;
                if(fd)
                    fg->eval(x, q.c, Gv, gW);
                else
                    wave_inf(K, x, q.c, Gv, gW);
                r.pw.row(aa) += (c4 * (s1 + s2 + s3 + q.area * Gv)) * sigma.row(j);
            }
        }
        return r;
    };
    // interaction_dw > 0: the isolated body on its own grid (step interaction_dw over the frequencies, partial waves
    // |m| <= M of the highest frequency), interpolated to each frequency by cubic Lagrange polynomials through the four
    // nearest grid points with that frequency's partial waves |m| <= k rho_max + 10; the interaction (which turns quickly
    // with the frequency, k L) at every frequency
    std::vector<iso_fd> ig;
    if(o.interaction_dw > 0.0 && nf > 0)
    {
        const double wa = *std::min_element(db.w.begin(), db.w.end()), wb = *std::max_element(db.w.begin(), db.w.end());
        const int ni = std::max(4, (int)std::ceil((wb - wa) / o.interaction_dw - 1e-9) + 1);
        const int Mg = (int)std::ceil(wavenumber(wb) * rho_max) + 10;
        for(int i = 0; i < ni; ++i)
        {
            const double wi = wa + (wb - wa) * i / (ni - 1);
            ig.push_back(solve_iso(wi, Mg));
            if(o.verbose)
                std::cout << "CORAL panel: interaction, the isolated body at w " << wi << " rad/s (" << i + 1 << "/" << ni
                          << "), " << 2 * Mg + 1 << " partial waves, " << secs() << " s" << std::endl;
        }
    }
    auto interp_iso = [&](double omega)
    {
        const int ni = (int)ig.size();
        const double wa = ig.front().w, dw = (ig.back().w - wa) / (ni - 1);
        int i0 = (int)std::floor((omega - wa) / dw) - 1;
        i0 = std::max(0, std::min(ni - 4, i0));
        double l[4];
        for(int a = 0; a < 4; ++a)
        {
            l[a] = 1.0;
            for(int b = 0; b < 4; ++b)
                if(b != a)
                    l[a] *= (omega - ig[i0 + b].w) / (ig[i0 + a].w - ig[i0 + b].w);
        }
        // the partial waves of this frequency, |m| <= M (as without interaction_dw): the grid's |m| <= Mg are kept, the
        // higher orders left out (at low frequency H_m(k L) of high order grows beyond any use and would spoil the system)
        const int Mg = ig[0].M, M = std::min(Mg, (int)std::ceil(wavenumber(omega) * rho_max) + 10), nm = 2 * M + 1, o0 = Mg - M;
        iso_fd r;
        r.w = omega;
        r.M = M;
        auto mix = [&](auto get)
        {auto v = (l[0]*get(ig[i0])).eval(); for(int a = 1; a < 4; ++a) v += l[a]*get(ig[i0 + a]); return v; };
        // the columns of the radiation modes and of the partial waves |m| <= M
        auto cols = [&](const Eigen::MatrixXcd &x)
        {Eigen::MatrixXcd y(x.rows(), 6 + nm); y << x.leftCols(6), x.middleCols(6 + o0, nm); return y; };
        r.F0 = mix([](const iso_fd &q) -> const Eigen::MatrixXcd &
                   { return q.F0; });
        r.G = mix([&](const iso_fd &q)
                  { return Eigen::MatrixXcd(q.G.middleCols(o0, nm)); });
        r.Rr = mix([&](const iso_fd &q)
                   { return Eigen::MatrixXcd(q.Rr.middleRows(o0, nm)); });
        r.Bd = mix([&](const iso_fd &q)
                   { return Eigen::MatrixXcd(q.Bd.block(o0, o0, nm, nm)); });
        if(o.drift > 0)
        {
            r.pw = mix([&](const iso_fd &q)
                       { return cols(q.pw); });
            r.gv.resize(nbp0);
            for(int aa = 0; aa < nbp0; ++aa)
                r.gv[aa] = mix([&, aa](const iso_fd &q)
                               { return cols(q.gv[aa]); });
        }
        return r;
    };

    // qtf with qtf_band (no sum frequency): the QTF made frequency by frequency, keeping the first-order fields of the
    // frequencies within the band only (a fine frequency grid with many headings would not fit otherwise)
    const bool stream = o.qtf && o.qtf_band > 0.0 && o.qtf_sum <= 0.0 && o.drift > 0;
    std::vector<int> qk;  // the frequency of each kept q_
    if(stream)
    {
        int band = 0;
        for(int k = 0; k < nf; ++k)
            for(int l = 0; l < k; ++l)
                if(qtf_freqs(db.w[k], db.w[l]))
                    band = std::max(band, k - l);
        db.clear_qtf(band);
        for(int j1 = 0; j1 < nh; ++j1)
            for(int j2 = 0; j2 < nh; ++j2)
                if(qtf_heads(j1, j2))
                    (void)db.qtf_at(0, 0, j1, j2);
        db.has_qtf = true;
        qtf_done_ = true;
    }

    for(int k = 0; k < nf; ++k)
    {
        const double omega = db.w[k];
        const double kw = wavenumber(omega);
        const iso_fd is = ig.empty() ? solve_iso(omega, (int)std::ceil(kw * rho_max) + 10) : interp_iso(omega);
        const int M = is.M, nm = 2 * M + 1, nc = 6 + nm;
        const Eigen::MatrixXcd &F0 = is.F0, &G = is.G, &Rr = is.Rr, &Bd = is.Bd;
        // the interaction: (I - T Bd) a = a0 + T R u, a stacked per body (nb nm)
        const int na = nb * nm;
        Eigen::MatrixXcd T = Eigen::MatrixXcd::Zero(na, na);
        for(int b = 0; b < nb; ++b)
            for(int c = 0; c < nb; ++c)
            {
                if(b == c)
                    continue;
                const double ex = cb[b](0) - cb[c](0), ey = cb[b](1) - cb[c](1), L = std::hypot(ex, ey), al = std::atan2(ey, ex);
                std::vector<double> JL(2 * M + 1), YL(2 * M + 1);
                bessel_jn(2 * M, kw * L, JL.data());
                bessel_yn(2 * M, kw * L, YL.data());
                for(int mm = -M; mm <= M; ++mm)
                    for(int n = -M; n <= M; ++n)
                        T(b * nm + M + mm, c * nm + M + n) = hn(JL, YL, n - mm) * std::exp(I * (double)(n - mm) * al);
            }
        Eigen::MatrixXcd TB(na, na);
        for(int c = 0; c < nb; ++c)
            TB.middleCols(c * nm, nm) = T.middleCols(c * nm, nm) * Bd;
        const Eigen::MatrixXcd Asys = Eigen::MatrixXcd::Identity(na, na) - TB;
        Eigen::MatrixXcd rA = Eigen::MatrixXcd::Zero(na, nh + nd);
        for(int j = 0; j < nh; ++j)
        {
            const double cbt = std::cos(o.beta[j]), sbt = std::sin(o.beta[j]);
            for(int b = 0; b < nb; ++b)
            {
                const cplx e = -I * o.g / omega * std::exp(I * kw * (cb[b](0) * cbt + cb[b](1) * sbt));
                for(int mm = -M; mm <= M; ++mm)
                    rA(b * nm + M + mm, j) = e * std::pow(I, mm) * std::exp(-I * (double)mm * o.beta[j]);
            }
        }
        for(int c = 0; c < nb; ++c)
            rA.middleCols(nh + 6 * c, 6) = T.middleCols(c * nm, nm) * Rr;
        const Eigen::MatrixXcd a = Eigen::PartialPivLU<Eigen::MatrixXcd>(Asys).solve(rA);
        // forces: on body b, G a_b, and F0 for its own motion
        for(int b = 0; b < nb; ++b)
        {
            const Eigen::MatrixXcd Fb = G * a.middleRows(b * nm, nm);  // 6 x (nh + nd)
            Eigen::MatrixXcd Fr = Fb.rightCols(nd);
            Fr.middleCols(6 * b, 6) += F0;
            db.A[k].middleRows(6 * b, 6) = -o.rho * Fr.real();
            db.B[k].middleRows(6 * b, 6) = -o.rho * omega * Fr.imag();
            for(int j = 0; j < nh; ++j)
                db.X[k][j].segment<6>(6 * b) = (-I * omega * o.rho * Fb.col(j)).conjugate();  // exp(i w t)
        }
        if(o.drift > 0)
        {
            // motions
            rao = Eigen::MatrixXcd::Zero(nd, nh);
            if(o.drift == 2)
            {
                Eigen::MatrixXcd Z = (db.C + Cg - omega * omega * (Mm + db.A[k])).cast<cplx>() - I * omega * db.B[k].cast<cplx>();
                if(o.c_ext.size())
                    Z += o.c_ext.cast<cplx>();
                if(o.b_ext.size())
                    Z -= I * omega * o.b_ext.cast<cplx>();
                Eigen::PartialPivLU<Eigen::MatrixXcd> lu(Z);
                for(int j = 0; j < nh; ++j)
                    rao.col(j) = lu.solve(Eigen::VectorXcd(db.X[k][j].conjugate()));
            }
            const Eigen::MatrixXcd U = -I * omega * rao;                         // velocities
            const Eigen::MatrixXcd atot = a.leftCols(nh) + a.rightCols(nd) * U;  // incident partial waves per body
            const std::vector<Eigen::MatrixXcd> &gv = is.gv;
            const Eigen::MatrixXcd &pw = is.pw;
            // the incident partial waves there
            std::vector<Eigen::MatrixXcd> gI(nbp0);
            Eigen::MatrixXcd pI(nw0, nm);
            for(int aa = 0; aa < nbp0; ++aa)
            {
                Eigen::VectorXcd p;
                partial(kw, M, im.p[bp0[aa]].c, p, gI[aa]);
            }
            for(int aa = 0; aa < nw0; ++aa)
            {
                Eigen::VectorXcd p;
                Eigen::MatrixXcd g;
                partial(kw, M, wl0[aa].mid, p, g);
                pI.row(aa) = p.transpose();
            }
            // the first-order quantities of all bodies (as drift)
            near_data cur;
            cur.w = omega;
            cur.v.resize((size_t)nb * nbp0 * nh);
            cur.X.resize((size_t)nb * nbp0 * nh);
            cur.z = Eigen::MatrixXcd::Zero(nb * nw0, nh);
            cur.xi = cur.al = cur.F1p = cur.M1p = Eigen::MatrixXcd::Zero(3 * nb, nh);
            Eigen::MatrixXcd G1 = Eigen::MatrixXcd::Zero(nd, nh);
            if(o.drift == 2)
            {
                G1 = -omega * omega * (Mm.cast<cplx>() * rao);
                if(o.c_ext.size())
                    G1 += o.c_ext.cast<cplx>() * rao;
                if(o.b_ext.size())
                    G1 -= I * omega * (o.b_ext.cast<cplx>() * rao);
            }
            drift_far = Eigen::MatrixXd::Zero(2, nh);
            drift_near = Eigen::MatrixXd::Zero(nd, nh);
            drift_ctrl = Eigen::MatrixXd::Zero(3 * nb, nh);
            energy_balance.assign(nh, 0.0);
            for(int j = 0; j < nh; ++j)
            {
                for(int b = 0; b < nb; ++b)
                {
                    Eigen::VectorXcd cv(nc);  // the isolated columns' weights
                    cv.head(6) = U.block(6 * b, j, 6, 1);
                    cv.tail(nm) = atot.block(b * nm, j, nm, 1);
                    const Eigen::Vector3cd xt = rao.block<3, 1>(6 * b, j), al = rao.block<3, 1>(6 * b + 3, j);
                    for(int aa = 0; aa < nbp0; ++aa)
                    {
                        const size_t ia = (size_t)(b * nbp0 + aa) * nh + j;
                        const Vec3 r = im.p[bp0[aa]].c - o.ref[0];  // the same relative to body b's reference
                        cur.v[ia] = gv[aa] * cv + gI[aa] * cv.tail(nm);
                        cur.X[ia] = xt + ccross3(al, r.cast<cplx>());
                    }
                    for(int aa = 0; aa < nw0; ++aa)
                    {
                        const Vec3 mid = wl0[aa].mid - o.ref[0];
                        const cplx X3 = xt(2) + (al(0) * mid(1) - al(1) * mid(0));
                        const cplx ph = (pw.row(aa) * cv)(0) + (pI.row(aa) * cv.tail(nm))(0);
                        cur.z(b * nw0 + aa, j) = I * omega / o.g * ph - X3;
                    }
                    const Eigen::Vector3cd xi = xt;
                    cur.xi.block<3, 1>(3 * b, j) = xi;
                    cur.al.block<3, 1>(3 * b, j) = al;
                    if(o.drift != 2)
                        continue;
                    const Eigen::Vector3cd Wb = qWb[b].cast<cplx>(), M0 = qM0[b].cast<cplx>();
                    const Vec3 rg = o.cog[b] - o.ref[b];
                    const Eigen::Vector3cd W(0.0, 0.0, -o.mass[b] * o.g);
                    const Eigen::Vector3cd Fl = G1.block<3, 1>(6 * b, j), Ml = G1.block<3, 1>(6 * b + 3, j);
                    const Eigen::Vector3cd Mw = ccross3(xi + ccross3(al, rg.cast<cplx>()), W);
                    cur.F1p.block<3, 1>(3 * b, j) = Fl - ccross3(al, Wb);
                    cur.M1p.block<3, 1>(3 * b, j) = Ml - Mw - ccross3(al, M0) - ccross3(xi, Wb);
                }
                const Eigen::VectorXcd Tn = near_pair(cur, cur, j, j);
                drift_near.col(j) = Tn.real();
                db.D[k][j] = drift_near.col(j);
                if(o.verbose)
                    for(int b = 0; b < nb; ++b)
                        std::cout << "CORAL panel: drift w " << omega << " heading " << j + 1 << " body " << b + 1 << ": near "
                                  << drift_near(6 * b, j) << " " << drift_near(6 * b + 1, j) << " " << drift_near(6 * b + 2, j) << " "
                                  << drift_near(6 * b + 3, j) << " " << drift_near(6 * b + 4, j) << " " << drift_near(6 * b + 5, j)
                                  << std::endl;
            }
            if(o.qtf)
                q_.push_back(std::move(cur));
            if(stream)
            {
                qk.push_back(k);
                // the pairs (k, l) with the kept frequencies l <= k within the band, then drop those out of reach
                std::vector<std::array<int, 3>> jobs;
                const int last = (int)q_.size() - 1;
                for(int t = 0; t <= last; ++t)
                {
                    if(qk[t] != k && !qtf_freqs(db.w[k], db.w[qk[t]]))
                        continue;
                    for(int j1 = 0; j1 < nh; ++j1)
                        for(int j2 = 0; j2 < nh; ++j2)
                            if(qtf_heads(j1, j2))
                                jobs.push_back({t, j1, j2});
                }
#pragma omp parallel for schedule(dynamic, 4)
                for(int q = 0; q < (int)jobs.size(); ++q)
                {
                    const int t = jobs[q][0], j1 = jobs[q][1], j2 = jobs[q][2], l = qk[t];
                    Eigen::VectorXcd Tq = near_pair(q_[last], q_[t], j1, j2);
                    if(l == k && j1 == j2)
                        Tq = Tq.real().cast<cplx>();           // the mean drift (real up to rounding)
                    db.qtf_at(k, l, j1, j2) = Tq.conjugate();  // exp(i w t), as the database
                    if(l != k)
                        db.qtf_at(l, k, j2, j1) = Tq;  // (l = k: each heading pair its own job)
                }
                while(!q_.empty() && qk.front() != k && !qtf_freqs(db.w[k + 1 < nf ? k + 1 : k], db.w[qk.front()]))
                {
                    q_.erase(q_.begin());
                    qk.erase(qk.begin());
                }
            }
        }
        if(o.verbose)
            std::cout << "CORAL panel: interaction, w " << omega << " rad/s (" << k + 1 << "/" << nf << "), " << nm
                      << " partial waves, " << secs() << " s" << std::endl;
    }
}

}  // namespace coral
