/*--------------------------------------------------------------------
REEF3D::CORAL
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

// The second-order potential's part of the difference-frequency QTF by the indirect method (Molin 1979; Lee and
// Newman): for the pair of waves a (w_a, beta_a) and b (w_b, beta_b), W = w_a - w_b > 0, exp(-i W t) inside,
//   phi2 = phi2_I + phi2_S;  g dphi2/dz - W^2 phi2 = Q on z = 0;  dphi2/dn = B on the body (n into the fluid);
//   F_j = -i W rho int phi2 n_j dS = -i W rho [int phi2_I n_j dS + int psi_j (B - dphi2_I/dn) dS - 1/g int_SF psi_j Q_S dS]
// with psi_j the radiation potentials at W (Green's theorem between phi2_S and psi_j), T = F/2 (the pair's QTF).
//   Q = i W (grad phi_a . conj grad phi_b) + 1/(2g) [(-i w_a phi_a) conj(phi_b,zz g - w_b^2 phi_b,z) + c.c. with a, b]
//     = i W (gh_a . conj gh_b + nu_a nu_b phi_a conj phi_b) + i/2 [w_a phi_a conj(nu_b^2 phi_b + lap_h phi_b)
//       - w_b conj(phi_b) (nu_a^2 phi_a + lap_h phi_a)]                (phi_z = nu phi, phi_zz = -lap_h phi at z = 0)
// The horizontal Laplacians are integrated by parts over the free surface between the waterlines and a radius R_F, with
// a window w(r) (1 inside R_F/2, cos^2 to 0 at R_F) that sums the slowly converging oscillatory integral:
//   int w psi Q = int w {psi [i W/2 gh_a . conj gh_b + c0 phi_a conj phi_b] + i/2 gh_psi . (w_b conj phi_b gh_a
//                 - w_a phi_a conj gh_b)} + i/2 psi (-w_a phi_a grad w . conj gh_b + w_b conj phi_b grad w . gh_a)
//                 + i/2 oint_waterline psi [w_a phi_a d_nu conj phi_b - w_b conj phi_b d_nu phi_a] dl,
//   c0 = i W nu_a nu_b + i/2 (w_a nu_b^2 - w_b nu_a^2), nu the outward normal of the free surface (into the body).
// Q_S = Q - Q_II: the product of the two incident waves gives the second-order incident potential, analytic:
//   phi2_I = Q_II/(g kappa tanh(kappa h) - W^2) cosh kappa (z + h)/cosh kappa h exp(i (k_a - k_b) . x), kappa = |k_a - k_b|.
// The sum frequency S = w_a + w_b is the same with the second wave replaced by its conjugate (conj phi_b, -w_b, from the
// opposite heading): products P_a conj Q_b become P_a Q_b; T+ = F/2 for k >= l, symmetric. Its free-surface integral
// oscillates with the beat k(S) - k_a - k_b, which is short for high S: R_F is at least three beat lengths of the
// highest sum frequency s_max, 2 pi/(k(s_max) - 2 k(s_max/2)) (at most 25 times the bodies' radius).
// Body condition (Ogilvie 1983), each product of two first-order quantities P Q as 1/2 (P_a conj Q_b + conj P_b Q_a):
//   B = (H r)_t . n + (alpha x n) . (X_t - grad phi) - n . (X . grad) grad phi,
// the last from d/dn grad phi (incident analytic, disturbance by one-sided differences at two points off the panel).

#include "coral/panel/coral_panel_green.h"
#include "coral/panel/coral_panel_solver.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <map>
#include <memory>

namespace coral {
namespace {
using cplx = std::complex<double>;
const double pi = 3.14159265358979323846;
Eigen::Vector3cd cross3(const Eigen::Vector3cd &a, const Eigen::Vector3cd &b)
{
    return Eigen::Vector3cd(a(1) * b(2) - a(2) * b(1), a(2) * b(0) - a(0) * b(2), a(0) * b(1) - a(1) * b(0));
}
double wavenumber(double w, double g, double h)
{
    const double K = w * w / g;
    if(h <= 0.0)
        return K;
    double k = std::max(K, std::sqrt(K / h));
    for(int it = 0; it < 100; ++it)
    {
        const double t = std::tanh(k * h), f = k * t - K, df = t + k * h * (1.0 - t * t);
        const double dk = f / df;
        k -= dk;
        if(std::fabs(dk) < 1e-15 * k)
            break;
    }
    return k;
}
}  // namespace

// potential and gradient (out[0], out[1..3]) of the source strengths src (N x ncol) at points.
// Points on z = 0 far from the bodies (r >= r_far about fs_c) take
// - the propagating wave by Graf's addition theorem about fs_c (exact for r > rho of every panel centroid):
//     G_w = 2 pi i C cosh k(z + h) cosh k(zeta + h)/cosh^2 kh H0(k |x - xi|),  C = k^2/((k^2 - K^2) h + K) (K, e^{K(z+zeta)}
//     deep),  H0(k |x - xi|) = sum_m H_m(k r) J_m(k rho) exp(i m (theta - alpha)),
//   so phi_w = sum_m B_m H_m(k r) exp(i m theta) with the panels' coefficients B_m (phi_z = K phi on z = 0);
// - the rest, G - G_w (Rankine parts and the local, non-oscillating field), from clusters of panels (cells of rho_max/32,
//   each its total source strength at its centroid), interpolated in R from a table per cluster (steps rho_max/64). This
//   rest decays like 1/R^3 but not with the depth of the sources (unlike G_w, by e^{k zeta}), so it can dominate the
//   field of deep sources at high frequency.
// r_far = 2.25 rho_max; qtf_fs_direct: every point directly.
// The points evaluated directly use the mesh's symmetry: of a point and its mirror images about y = 0 (and x = 0) only
// one is evaluated, for the sources and their mirror images (the field at T x of the sources is that at x of the sources
// mirrored by T, the gradient mirrored).
void panel_solver::field(double K, const fd_green *fg, const Eigen::MatrixXcd &src, const std::vector<Vec3> &pts,
                         std::vector<Eigen::MatrixXcd> &out) const
{
    const int np_ = (int)pts.size(), nc = (int)src.cols();
    const double h = o.depth, c4 = -1.0 / (4.0 * pi);
    out.assign(4, Eigen::MatrixXcd::Zero(np_, nc));
    // the far field: its coefficients, and which points use it
    const cplx I(0.0, 1.0);
    double rho_max = 0.0;
    for(int j = 0; j < N; ++j)
        rho_max = std::max(rho_max, std::hypot(m.p[j].c(0) - fs_c(0), m.p[j].c(1) - fs_c(1)));
    double r_far = 1e300;
    const double s_cl = rho_max / 32.0;  // cluster size for the local field
    if(o.qtf_fs_far && K > 0.0 && rho_max > 0.0)
        r_far = 2.25 * rho_max;
    std::vector<char> far(np_, 0);
    int nfar = 0;
    for(int a = 0; a < np_; ++a)
        if(std::fabs(pts[a](2)) < 1e-9 && std::hypot(pts[a](0) - fs_c(0), pts[a](1) - fs_c(1)) >= r_far)
        {
            far[a] = 1;
            ++nfar;
        }
    int M = 0;
    double k = K, C = K;
    Eigen::MatrixXcd Bm;     // (2M + 1) x nc, row M + m
    std::vector<Vec3> cl_c;  // clusters: centroids, areas, source totals (int sigma dS)
    std::vector<double> cl_a;
    Eigen::MatrixXcd cl_s;
    struct cl_table
    {
        double R0 = 0.0, dR = 1.0;
        int n = 0;
        std::vector<cplx> v;
    };
    std::vector<cl_table> cl_t;
    if(nfar > 0)
    {
        k = fd ? wavenumber(std::sqrt(K * o.g), o.g, h) : K;
        C = fd ? k * k / ((k * k - K * K) * h + K) : K;
        M = (int)std::ceil(k * rho_max) + 50;
        Bm = Eigen::MatrixXcd::Zero(2 * M + 1, nc);
        // clusters for the local field: cells of s_cl, the source total at the area-weighted centroid
        std::map<std::array<long long, 3>, int> cid;
        std::vector<int> pc(N);
        for(int j = 0; j < N; ++j)
        {
            const Vec3 &c = m.p[j].c;
            const std::array<long long, 3> key{(long long)std::floor(c(0) / s_cl), (long long)std::floor(c(1) / s_cl), (long long)std::floor(c(2) / s_cl)};
            auto it = cid.find(key);
            if(it == cid.end())
            {
                it = cid.emplace(key, (int)cl_c.size()).first;
                cl_c.push_back(Vec3::Zero());
                cl_a.push_back(0.0);
            }
            pc[j] = it->second;
            cl_c[it->second] += m.p[j].area * c;
            cl_a[it->second] += m.p[j].area;
        }
        for(size_t c = 0; c < cl_c.size(); ++c)
            cl_c[c] /= cl_a[c];
        cl_s = Eigen::MatrixXcd::Zero((int)cl_c.size(), nc);
        for(int j = 0; j < N; ++j)
            cl_s.row(pc[j]) += m.p[j].area * src.row(j);
        // per cluster a table in R (z = 0) of G - G_w, its R- and z-derivative; R from the nearest to the farthest far point
        double rmax = r_far;
        for(int a = 0; a < np_; ++a)
            if(far[a])
                rmax = std::max(rmax, std::hypot(pts[a](0) - fs_c(0), pts[a](1) - fs_c(1)));
        cl_t.resize(cl_c.size());
        for(size_t c = 0; c < cl_c.size(); ++c)
        {
            const Vec3 &xi = cl_c[c];
            const double rc = std::hypot(xi(0) - fs_c(0), xi(1) - fs_c(1));
            auto &tb = cl_t[c];
            tb.R0 = std::max(r_far - rc, 1e-3 * rho_max);
            tb.dR = rho_max / 64.0;
            tb.n = std::max(2, (int)std::ceil((rmax + rc - tb.R0) / tb.dR) + 2);
            tb.v.resize(3 * tb.n);
            const double zt = std::min(0.0, xi(2));
            const double vt = fd ? std::cosh(k * (zt + h)) / std::cosh(k * h) : std::exp(k * zt);
            const cplx A = 2.0 * pi * I * C * vt;
            for(int i = 0; i < tb.n; ++i)
            {
                const double R = tb.R0 + i * tb.dR;
                const Vec3 x(xi(0) + R, xi(1), 0.0), xm = x, xb(x(0), x(1), -2.0 * h);
                cplx G;
                Eigen::Vector3cd gW;
                if(fd)
                    fg->eval(x, xi, G, gW);
                else
                    wave_inf(K, x, xi, G, gW);
                cplx Gl = G, gR = gW(0), gZ = gW(2);
                for(int im = 0; im < (fd ? 3 : 2); ++im)
                {
                    // 1/r, 1/r1 (image about z = 0), 1/r2 (about the sea bed)
                    const double dz = im == 0 ? x(2) - xi(2) : im == 1 ? -x(2) - xi(2)
                                                                       : -2.0 * h - x(2) - xi(2);
                    const double rr = std::sqrt(R * R + dz * dz);
                    Gl += 1.0 / rr;
                    gR += -R / (rr * rr * rr);
                    gZ += (im == 0 ? -dz : dz) / (rr * rr * rr);
                }
                const cplx H0(bessel_j0(k * R), bessel_y0(k * R)), H1(bessel_j1(k * R), bessel_y1(k * R));
                const double vzz = fd ? k * std::tanh(k * h) : k;
                Gl -= A * H0;
                gR -= A * (-k * H1);
                gZ -= A * vzz * H0;
                tb.v[3 * i] = Gl;
                tb.v[3 * i + 1] = gR;
                tb.v[3 * i + 2] = gZ;
                (void)xm;
                (void)xb;
            }
        }
        std::vector<double> Jv(M + 1);
        for(int j = 0; j < N; ++j)
        {
            const panel &q = m.p[j];
            const double dx = q.c(0) - fs_c(0), dy = q.c(1) - fs_c(1), rho = std::hypot(dx, dy), al = std::atan2(dy, dx);
            const double zt = std::min(0.0, q.c(2));
            const double vert = fd ? std::cosh(k * (zt + h)) / std::cosh(k * h) : std::exp(k * zt);
            const cplx w = c4 * 2.0 * pi * I * C * vert * q.area;
            bessel_jn(M, k * rho, Jv.data());
            for(int mm = -M; mm <= M; ++mm)
            {
                const int am = std::abs(mm);
                const double Jm = (am % 2 && mm < 0 ? -1.0 : 1.0) * Jv[am];
                if(std::fabs(Jm) < 1e-300)
                    continue;
                Bm.row(M + mm) += (w * Jm * std::exp(-I * (double)mm * al)) * src.row(j);
            }
        }
    }
    // symmetry: the transforms (y -> -y, x -> -x, both), the panels' images, and the points' images
    std::vector<std::array<double, 2>> T{{1.0, 1.0}};
    std::vector<const std::vector<int> *> Tm{nullptr};
    std::vector<int> mxy;
    if(sym)
    {
        T.push_back({1.0, -1.0});
        Tm.push_back(&mir);
    }
    if(symx)
    {
        mxy.resize(N);
        for(int j = 0; j < N; ++j)
            mxy[j] = mir[mirx[j]];
        T.push_back({-1.0, 1.0});
        Tm.push_back(&mirx);
        T.push_back({-1.0, -1.0});
        Tm.push_back(&mxy);
    }
    const int nT = (int)T.size();
    Eigen::MatrixXcd srcA(N, nc * nT);
    for(int t = 0; t < nT; ++t)
        for(int j = 0; j < N; ++j)
            srcA.block(j, t * nc, 1, nc) = src.row(t ? (*Tm[t])[j] : j);
    // tasks: a representative point and its images (transform, point); points without all images alone
    std::vector<std::vector<std::array<int, 2>>> tasks;
    {
        double sc = 1.0;
        for(const Vec3 &x : pts)
            sc = std::max({sc, std::fabs(x(0)), std::fabs(x(1)), std::fabs(x(2))});
        const double tol = 1e-7 * sc;
        auto key = [tol](double x, double y, double z)
        { return std::array<long long, 3>{std::llround(x / tol), std::llround(y / tol), std::llround(z / tol)}; };
        std::map<std::array<long long, 3>, int> idx;
        if(nT > 1)
            for(int a = 0; a < np_; ++a)
                if(!far[a])
                    idx[key(pts[a](0), pts[a](1), pts[a](2))] = a;
        std::vector<char> done(np_, 0);
        for(int a = 0; a < np_; ++a)
        {
            if(far[a] || done[a])
                continue;
            std::vector<std::array<int, 2>> im{{0, a}};
            bool all = true;
            for(int t = 1; t < nT && all; ++t)
            {
                const auto it = idx.find(key(T[t][0] * pts[a](0), T[t][1] * pts[a](1), pts[a](2)));
                if(it == idx.end() || done[it->second])
                    all = false;
                else
                    im.push_back({t, it->second});
            }
            if(!all)
                im.resize(1);
            // a point on a symmetry plane is its own image: once
            std::vector<std::array<int, 2>> u;
            for(const auto &e : im)
            {
                bool seen = false;
                for(const auto &f : u)
                    if(f[1] == e[1])
                        seen = true;
                if(!seen)
                    u.push_back(e);
            }
            for(const auto &e : u)
                done[e[1]] = 1;
            tasks.push_back(u);
        }
    }
#pragma omp parallel for schedule(dynamic, 16)
    for(int a = 0; a < np_; ++a)
    {
        if(!far[a])
            continue;
        const Vec3 &x = pts[a];
        {
            // H_m(k r), m = 0..M+1, by upward recurrence (stable: Y_m dominates where it grows)
            const double dx = x(0) - fs_c(0), dy = x(1) - fs_c(1), r = std::hypot(dx, dy), th = std::atan2(dy, dx);
            const double kr = k * r, ct = std::cos(th), st = std::sin(th);
            std::vector<cplx> H(M + 2);
            H[0] = cplx(bessel_j0(kr), bessel_y0(kr));
            H[1] = cplx(bessel_j1(kr), bessel_y1(kr));
            for(int mm = 1; mm <= M; ++mm)
                H[mm + 1] = 2.0 * mm / kr * H[mm] - H[mm - 1];
            Eigen::VectorXcd p = Eigen::VectorXcd::Zero(nc), pr = Eigen::VectorXcd::Zero(nc), pt = Eigen::VectorXcd::Zero(nc);
            for(int mm = -M; mm <= M; ++mm)
            {
                const int am = std::abs(mm);
                const double sg = (am % 2 && mm < 0) ? -1.0 : 1.0;  // H_{-m} = (-1)^m H_m
                const cplx Hm = sg * H[am];
                // H_m' = (H_{m-1} - H_{m+1})/2, with H_{-1} = -H_1
                const cplx Hm1 = am == 0 ? -H[1] : H[am - 1], Hp1 = H[am + 1];
                const cplx dHm = sg * 0.5 * (Hm1 - Hp1);
                const cplx e = std::exp(I * (double)mm * th);
                p += (Hm * e) * Bm.row(M + mm).transpose();
                pr += (k * dHm * e) * Bm.row(M + mm).transpose();
                pt += (I * (double)mm / r * Hm * e) * Bm.row(M + mm).transpose();
            }
            Eigen::VectorXcd gx = ct * pr - st * pt, gy = st * pr + ct * pt, gz = K * p;
            // the local field from the clusters: G - G_w of each centroid, interpolated in R from its table
            for(size_t c = 0; c < cl_c.size(); ++c)
            {
                const double ex = x(0) - cl_c[c](0), ey = x(1) - cl_c[c](1), R = std::hypot(ex, ey);
                const auto &tb = cl_t[c];
                const double u = std::min(std::max((R - tb.R0) / tb.dR, 0.0), (double)(tb.n - 1) - 1e-9);
                const int i0 = std::min((int)u, tb.n - 2);
                const double f = u - i0;
                const cplx Gl = (1.0 - f) * tb.v[3 * i0] + f * tb.v[3 * i0 + 3];
                const cplx gR = (1.0 - f) * tb.v[3 * i0 + 1] + f * tb.v[3 * i0 + 4];
                const cplx gZ = (1.0 - f) * tb.v[3 * i0 + 2] + f * tb.v[3 * i0 + 5];
                p += (c4 * Gl) * cl_s.row(c).transpose();
                gx += (c4 * gR * ex / R) * cl_s.row(c).transpose();
                gy += (c4 * gR * ey / R) * cl_s.row(c).transpose();
                gz += (c4 * gZ) * cl_s.row(c).transpose();
            }
            out[0].row(a) = p.transpose();
            out[1].row(a) = gx.transpose();
            out[2].row(a) = gy.transpose();
            out[3].row(a) = gz.transpose();
        }
    }
    const int ntask = (int)tasks.size();
#pragma omp parallel for schedule(dynamic, 16)
    for(int ti = 0; ti < ntask; ++ti)
    {
        const auto &task = tasks[ti];
        const int ncA = nc * (int)task.size();
        const Vec3 &x = pts[task[0][1]];
        const Vec3 xm(x(0), x(1), -x(2)), xb(x(0), x(1), -2.0 * h - x(2));
        Eigen::VectorXcd p = Eigen::VectorXcd::Zero(ncA);
        Eigen::MatrixXcd g = Eigen::MatrixXcd::Zero(3, ncA);
        Eigen::RowVectorXcd row(ncA);
        for(int j = 0; j < N; ++j)
        {
            const panel &q = m.p[j];
            double s1, s2, s3 = 0.0;
            Vec3 g1, g2, g3 = Vec3::Zero();
            rankine_panel(q, x, false, s1, g1);
            rankine_panel(q, xm, false, s2, g2);
            g2(2) = -g2(2);
            if(fd)
            {
                rankine_panel(q, xb, false, s3, g3);
                g3(2) = -g3(2);
            }
            cplx G;
            Eigen::Vector3cd gW;
            if(fd)
                fg->eval(x, q.c, G, gW);
            else
                wave_inf(K, x, q.c, G, gW);
            const cplx pt = c4 * (s1 + s2 + s3 + q.area * G);
            const Eigen::Vector3cd gt = c4 * ((g1 + g2 + g3).cast<cplx>() + q.area * gW);
            for(size_t e = 0; e < task.size(); ++e)
                row.segment(e * nc, nc) = srcA.block(j, task[e][0] * nc, 1, nc);
            p += pt * row.transpose();
            g += gt * row;
        }
        for(size_t e = 0; e < task.size(); ++e)
        {
            const int t = task[e][0], b = task[e][1];
            out[0].row(b) = p.segment(e * nc, nc).transpose();
            out[1].row(b) = T[t][0] * g.block(0, e * nc, 1, nc);
            out[2].row(b) = T[t][1] * g.block(1, e * nc, 1, nc);
            out[3].row(b) = g.block(2, e * nc, 1, nc);
        }
    }
}

// the free-surface points: rings about the centre of the bodies out to R_F, cells inside a waterline left out, cells
// cut by a waterline by their part outside (4 x 4 sub-cells)
void panel_solver::fs_setup()
{
    std::vector<std::array<double, 4>> seg;
    double x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300;
    for(const panel &q : m.p)
    {
        if(q.lid)
            continue;
        const double tol = 1e-6 * (1.0 + q.size);
        for(int k = 0; k < q.nv; ++k)
        {
            const Vec3 &a = q.v[k], &c = q.v[(k + 1) % q.nv];
            x0 = std::min({x0, a(0)});
            x1 = std::max({x1, a(0)});
            y0 = std::min({y0, a(1)});
            y1 = std::max({y1, a(1)});
            if(std::fabs(a(2)) < tol && std::fabs(c(2)) < tol && (c - a).norm() > tol)
                seg.push_back({a(0), a(1), c(0), c(1)});
        }
    }
    fs_c = Vec3(0.5 * (x0 + x1), 0.5 * (y0 + y1), 0.0);
    double rb = 0.0;
    for(const panel &q : m.p)
        for(int k = 0; k < q.nv; ++k)
            rb = std::max(rb, std::hypot(q.v[k](0) - fs_c(0), q.v[k](1) - fs_c(1)));
    auto inside = [&seg](double x, double y)
    {
        bool in = false;
        for(const auto &s : seg)
            if((s[1] > y) != (s[3] > y) && x < s[0] + (y - s[1]) * (s[2] - s[0]) / (s[3] - s[1]))
                in = !in;
        return in;
    };
    const double wmax = *std::max_element(o.w.begin(), o.w.end());
    const double lam = 2.0 * pi / wavenumber(std::max(wmax, o.qtf_sum), o.g, o.depth);
    const double ds = o.qtf_fs_ds > 0.0 ? o.qtf_fs_ds : lam / 6.0;
    double RF = o.qtf_fs_radius * rb;
    if(o.qtf_sum > 0.0)
    {
        const double kb = wavenumber(o.qtf_sum, o.g, o.depth) - 2.0 * wavenumber(0.5 * o.qtf_sum, o.g, o.depth);
        if(kb > 0.0)
            RF = std::max(RF, std::min(3.0 * 2.0 * pi / kb, 25.0 * rb));
    }
    const double R1 = 0.5 * RF;
    const int nr = std::max(4, (int)std::ceil(RF / ds));
    const double dr = RF / nr;
    fs_x.clear();
    fs_a.clear();
    fs_w.clear();
    fs_dw.clear();
    for(int i = 0; i < nr; ++i)
    {
        const double r = (i + 0.5) * dr;
        const int nt = std::max(8, (int)std::ceil(2.0 * pi * r / ds));
        const double dt = 2.0 * pi / nt;
        double w = 1.0, dw = 0.0;
        if(r > R1)
        {
            const double u = 0.5 * pi * (r - R1) / (RF - R1);
            w = std::cos(u) * std::cos(u);
            dw = -0.5 * pi / (RF - R1) * 2.0 * std::sin(u) * std::cos(u);
        }
        for(int t = 0; t < nt; ++t)
        {
            const double th = (t + 0.5) * dt;
            // sub-cells: the part outside the waterlines
            double ax = 0.0, sx = 0.0, sy = 0.0;
            for(int a = 0; a < 4; ++a)
                for(int b = 0; b < 4; ++b)
                {
                    const double rr = r + ((a + 0.5) / 4.0 - 0.5) * dr, tt = th + ((b + 0.5) / 4.0 - 0.5) * dt;
                    const double x = fs_c(0) + rr * std::cos(tt), y = fs_c(1) + rr * std::sin(tt);
                    if(r - 0.5 * dr < rb + dr && inside(x, y))
                        continue;
                    const double da = rr * dr * dt / 16.0;
                    ax += da;
                    sx += da * x;
                    sy += da * y;
                }
            if(ax <= 1e-6 * r * dr * dt)
                continue;
            fs_x.push_back(Vec3(sx / ax, sy / ax, 0.0));
            fs_a.push_back(ax);
            fs_w.push_back(w);
            fs_dw.push_back(dw);
        }
    }
    if(o.verbose)
        std::cout << "CORAL panel: second-order potential: " << fs_x.size() << " free-surface points out to " << RF << " m (cells "
                  << ds << " m)" << std::endl;
}

// at one frequency: the disturbance on the free-surface and waterline points, d/dn grad phi on the body panels
void panel_solver::second_store(near_data &cur, double omega, double kw, const fd_green *fg, const Eigen::MatrixXcd &st) const
{
    const int nh = (int)o.beta.size(), nbp = (int)q_bp.size();
    const double K = omega * omega / o.g, h = o.depth;
    const cplx I(0.0, 1.0);
    cur.st = st;
    std::vector<Eigen::MatrixXcd> f;
    field(K, fg, st, fs_x, f);
    cur.fp = f[0];
    cur.fx = f[1];
    cur.fy = f[2];
    field(K, fg, st, q_wmid, f);
    cur.wp = f[0];
    cur.wx = f[1];
    cur.wy = f[2];
    // d/dn grad phi: incident analytic; the disturbance by one-sided differences at 0, d, 2 d off the panel
    std::vector<Vec3> p1(nbp), p2(nbp);
    std::vector<double> dl(nbp);
    for(int a = 0; a < nbp; ++a)
    {
        const panel &q = m.p[q_bp[a]];
        dl[a] = 0.5 * q.size;
        p1[a] = q.c + dl[a] * q.n;
        p2[a] = q.c + 2.0 * dl[a] * q.n;
    }
    std::vector<Eigen::MatrixXcd> f1, f2;
    field(K, fg, st, p1, f1);
    field(K, fg, st, p2, f2);
    cur.wn.assign((size_t)nbp * nh, Eigen::Vector3cd::Zero());
    for(int j = 0; j < nh; ++j)
    {
        const double cb = std::cos(o.beta[j]), sb = std::sin(o.beta[j]);
        for(int a = 0; a < nbp; ++a)
        {
            const panel &q = m.p[q_bp[a]];
            const Vec3 &c = q.c;
            double fz = std::exp(kw * c(2)), tz = 1.0;
            if(fd)
            {
                fz *= (1.0 + std::exp(-2.0 * kw * (c(2) + h))) / (1.0 + std::exp(-2.0 * kw * h));
                const double e1 = std::exp(-2.0 * kw * (c(2) + h));
                tz = (1.0 - e1) / (1.0 + e1);
            }
            const cplx pI = -I * o.g / omega * fz * std::exp(I * kw * (c(0) * cb + c(1) * sb));
            const Eigen::Vector3cd gI(I * kw * cb * pI, I * kw * sb * pI, kw * tz * pI);
            // the incident Hessian times n
            const Eigen::Vector3cd kh(I * kw * cb, I * kw * sb, kw * tz);
            Eigen::Matrix3cd HI;
            HI << kh(0) * kh(0), kh(0) * kh(1), kh(0) * kh(2), kh(1) * kh(0), kh(1) * kh(1), kh(1) * kh(2), kh(2) * kh(0), kh(2) * kh(1), kw * kw;
            HI *= pI;
            const Eigen::Vector3cd g0 = cur.v[(size_t)a * nh + j] - gI;
            const Eigen::Vector3cd g1(f1[1](a, j), f1[2](a, j), f1[3](a, j)), g2(f2[1](a, j), f2[2](a, j), f2[3](a, j));
            cur.wn[(size_t)a * nh + j] = HI * q.n.cast<cplx>() + (-3.0 * g0 + 4.0 * g1 - g2) / (2.0 * dl[a]);
        }
    }
}

void panel_solver::second_order(hydro_db &db, bool sum)
{
    const int n = (int)q_.size(), nh = (int)o.beta.size(), nbp = (int)q_bp.size(), nw = (int)q_wlp.size();
    const int nF = (int)fs_x.size(), nr = 6 * nb;
    if(n != db.nfreq() || n < 2)
        return;
    const double h = o.depth, g = o.g, rho = o.rho;
    const cplx I(0.0, 1.0);
    // the pairs: difference frequencies within qtf_dw, or sum frequencies up to qtf_sum (k >= l). The sum frequency is
    // the difference with the second wave conjugated: conj(phi_b) at -w_b from the opposite heading
    auto use = [&](int k, int l)
    {
        if(sum)
            return k >= l && q_[k].w + q_[l].w <= o.qtf_sum + 1e-9;
        const double d = q_[k].w - q_[l].w;
        return d > 1e-9 && d <= o.qtf_dw + 1e-9 && qtf_freqs(q_[k].w, q_[l].w);
    };
    std::vector<near_data> qc;
    if(sum)
        for(const near_data &d : q_)
        {
            near_data c;
            c.w = -d.w;
            c.v.resize(d.v.size());
            c.X.resize(d.X.size());
            c.wn.resize(d.wn.size());
            for(size_t i = 0; i < d.v.size(); ++i)
            {
                c.v[i] = d.v[i].conjugate();
                c.X[i] = d.X[i].conjugate();
            }
            for(size_t i = 0; i < d.wn.size(); ++i)
                c.wn[i] = d.wn[i].conjugate();
            c.al = d.al.conjugate();
            c.xi = d.xi.conjugate();
            c.fp = d.fp.conjugate();
            c.fx = d.fx.conjugate();
            c.fy = d.fy.conjugate();
            c.wp = d.wp.conjugate();
            c.wx = d.wx.conjugate();
            c.wy = d.wy.conjugate();
            qc.push_back(std::move(c));
        }
    std::vector<double> W;
    for(int k = 0; k < n; ++k)
        for(int l = 0; l < n; ++l)
        {
            if(!use(k, l))
                continue;
            const double d = sum ? q_[k].w + q_[l].w : q_[k].w - q_[l].w;
            bool have = false;
            for(double x : W)
                if(std::fabs(x - d) < 1e-9 * (1.0 + d))
                    have = true;
            if(!have)
                W.push_back(d);
        }
    std::sort(W.begin(), W.end());
    // the radiation potentials at each W: on the body panels, the free-surface and the waterline points
    struct rad
    {
        double W;
        Eigen::MatrixXcd pb, fp, fx, fy, wp, wx, wy;
    };
    std::vector<rad> R(W.size());
    double ext = 0.0;
    for(const Vec3 &x : fs_x)
        ext = std::max(ext, std::hypot(x(0) - fs_c(0), x(1) - fs_c(1)));
    for(const panel &q : m.p)
        ext = std::max(ext, std::hypot(q.c(0) - fs_c(0), q.c(1) - fs_c(1)));
    for(size_t m_ = 0; m_ < W.size(); ++m_)
    {
        const double Om = W[m_], K = Om * Om / g;
        std::unique_ptr<fd_green> fg;
        if(fd)
        {
            fg = std::make_unique<fd_green>(K, h);
            fg->tabulate(2.0 * ext + 1e-6 * h);
        }
        Eigen::MatrixXcd S, D, sigma, phi;
        influence(Om, fg.get(), S, D);
        const Eigen::MatrixXcd rhs = nj.cast<cplx>();
        solve_system(S, D, rhs, sigma, phi);
        R[m_].W = Om;
        R[m_].pb.resize(nbp, nr);
        for(int a = 0; a < nbp; ++a)
            R[m_].pb.row(a) = phi.row(q_bp[a]);
        std::vector<Eigen::MatrixXcd> f;
        field(K, fg.get(), sigma, fs_x, f);
        R[m_].fp = f[0];
        R[m_].fx = f[1];
        R[m_].fy = f[2];
        field(K, fg.get(), sigma, q_wmid, f);
        R[m_].wp = f[0];
        R[m_].wx = f[1];
        R[m_].wy = f[2];
        if(o.verbose)
            std::cout << "CORAL panel: second-order potential: radiation at " << (sum ? "w1 + w2 " : "w1 - w2 ") << Om << " rad/s"
                      << std::endl;
    }
    // incident potential and its horizontal gradient at z = 0 (unit amplitude)
    auto inc = [&](double w, double k, double beta, const Vec3 &x, cplx &p, cplx &gx, cplx &gy)
    {
        p = -I * g / w * std::exp(I * k * (x(0) * std::cos(beta) + x(1) * std::sin(beta)));
        gx = I * k * std::cos(beta) * p;
        gy = I * k * std::sin(beta) * p;
    };
    std::vector<double> kq(n);
    for(int k = 0; k < n; ++k)
        kq[k] = wavenumber(q_[k].w, g, h);
    int npairs = 0;
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : npairs)
    for(int ka = 0; ka < n; ++ka)
        for(int lb = 0; lb < n; ++lb)
        {
            if(!use(ka, lb))
                continue;
            const double wa = q_[ka].w, wb = sum ? -q_[lb].w : q_[lb].w, Om = wa - wb;
            int mi = 0;
            for(size_t m_ = 0; m_ < R.size(); ++m_)
                if(std::fabs(R[m_].W - Om) < std::fabs(R[mi].W - Om))
                    mi = (int)m_;
            const rad &P = R[mi];
            const near_data &A = q_[ka], &B = sum ? qc[lb] : q_[lb];
            const double ka_ = kq[ka], kb_ = kq[lb], nua = wa * wa / g, nub = wb * wb / g;
            const cplx c0 = I * Om * nua * nub + 0.5 * I * (wa * nub * nub - wb * nua * nua);
            for(int ja = 0; ja < nh; ++ja)
                for(int jb = 0; jb < nh; ++jb)
                {
                    if(!qtf_heads(ja, jb))
                        continue;
                    const double ba = o.beta[ja], bb = o.beta[jb] + (sum ? pi : 0.0);
                    // second-order incident potential
                    const double kax = ka_ * std::cos(ba), kay = ka_ * std::sin(ba), kbx = kb_ * std::cos(bb), kby = kb_ * std::sin(bb);
                    const double dkx = kax - kbx, dky = kay - kby, kap = std::hypot(dkx, dky);
                    const cplx qII = g * g / (wa * wb) * (I * Om * (kax * kbx + kay * kby + nua * nub) + 0.5 * I * (wa * (nub * nub - kb_ * kb_) - wb * (nua * nua - ka_ * ka_)));
                    const double tk = (h > 0.0) ? std::tanh(kap * h) : 1.0;
                    const double den = g * kap * tk - Om * Om;
                    const cplx A2 = std::fabs(den) > 1e-12 ? qII / den : cplx(0.0);
                    Eigen::VectorXcd F = Eigen::VectorXcd::Zero(nr);
                    // body: phi2_I (Froude-Krylov), psi (B - dphi2_I/dn)
                    for(int a = 0; a < nbp; ++a)
                    {
                        const panel &q = m.p[q_bp[a]];
                        const int b = q.body;
                        const Vec3 &c = q.c;
                        double Z = std::exp(kap * c(2)), Zz = kap * Z;
                        if(h > 0.0)
                        {
                            Z = std::cosh(kap * (c(2) + h)) / std::cosh(kap * h);
                            Zz = kap * std::sinh(kap * (c(2) + h)) / std::cosh(kap * h);
                        }
                        const cplx e = std::exp(I * (dkx * c(0) + dky * c(1)));
                        const cplx p2 = A2 * Z * e;
                        const Eigen::Vector3cd g2(I * dkx * p2, I * dky * p2, A2 * Zz * e);
                        const Eigen::Vector3cd nc = q.n.cast<cplx>();
                        const cplx dn2 = (g2.array() * nc.array()).sum();  // n . grad phi2_I
                        // the body condition of the pair
                        cplx Bn = 0.0;
                        if(o.drift == 2)
                        {
                            const Eigen::Vector3cd Xa = A.X[(size_t)a * nh + ja], Xb = B.X[(size_t)a * nh + jb];
                            const Eigen::Vector3cd va = A.v[(size_t)a * nh + ja], vb = B.v[(size_t)a * nh + jb];
                            const Eigen::Vector3cd aa = A.al.block<3, 1>(3 * b, ja), ab = B.al.block<3, 1>(3 * b, jb);
                            const Eigen::Vector3cd Ua = -I * wa * Xa - va, Ub = -I * wb * Xb - vb;
                            const Eigen::Vector3cd an = cross3(aa, nc), bn = cross3(ab, nc);
                            Bn += 0.5 * ((an.array() * Ub.conjugate().array()).sum() + (bn.conjugate().array() * Ua.array()).sum());
                            const Eigen::Vector3cd wa_ = A.wn[(size_t)a * nh + ja], wb_ = B.wn[(size_t)a * nh + jb];
                            Bn -= 0.5 * ((Xa.array() * wb_.conjugate().array()).sum() + (Xb.conjugate().array() * wa_.array()).sum());
                            // d/dt (H r) . n with H of the pair (1/2 (p_a conj q_b + conj p_b q_a))
                            auto C = [&](int u, int v)
                            { return 0.5 * (aa(u) * std::conj(ab(v)) + std::conj(ab(u)) * aa(v)); };
                            Eigen::Matrix3cd H = Eigen::Matrix3cd::Zero();
                            H(0, 0) = -0.5 * (C(1, 1) + C(2, 2));
                            H(1, 1) = -0.5 * (C(0, 0) + C(2, 2));
                            H(2, 2) = -0.5 * (C(0, 0) + C(1, 1));
                            H(1, 0) = C(0, 1);
                            H(2, 0) = C(0, 2);
                            H(2, 1) = C(1, 2);
                            const Eigen::Vector3cd Hr = H * (c - o.ref[b]).cast<cplx>();
                            Bn += -I * Om * (Hr(0) * q.n(0) + Hr(1) * q.n(1) + Hr(2) * q.n(2));
                        }
                        const cplx s = (Bn - dn2) * q.area;
                        for(int jj = 0; jj < nr; ++jj)
                            F(jj) += p2 * nj(q_bp[a], jj) * q.area + P.pb(a, jj) * s;
                    }
                    // free surface: the window-summed integral of psi Q_S
                    Eigen::VectorXcd IF = Eigen::VectorXcd::Zero(nr);
                    auto integrand = [&](cplx pa, cplx gxa, cplx gya, cplx pb, cplx gxb, cplx gyb, double w, double dw,
                                         const Vec3 &x, int pt, cplx &cpsi, cplx &cgx, cplx &cgy)
                    {
                        // coefficients of psi and grad psi
                        const cplx cb_ = std::conj(pb), cgxb = std::conj(gxb), cgyb = std::conj(gyb);
                        const double rr = std::hypot(x(0) - fs_c(0), x(1) - fs_c(1));
                        const double ex = rr > 0.0 ? (x(0) - fs_c(0)) / rr : 0.0, ey = rr > 0.0 ? (x(1) - fs_c(1)) / rr : 0.0;
                        cpsi = w * (0.5 * I * Om * (gxa * cgxb + gya * cgyb) + c0 * pa * cb_) + 0.5 * I * dw * (-wa * pa * (ex * cgxb + ey * cgyb) + wb * cb_ * (ex * gxa + ey * gya));
                        cgx = 0.5 * I * w * (wb * cb_ * gxa - wa * pa * cgxb);
                        cgy = 0.5 * I * w * (wb * cb_ * gya - wa * pa * cgyb);
                        (void)pt;
                    };
                    for(int a = 0; a < nF; ++a)
                    {
                        const Vec3 &x = fs_x[a];
                        cplx pIa, gxIa, gyIa, pIb, gxIb, gyIb;
                        inc(wa, ka_, ba, x, pIa, gxIa, gyIa);
                        inc(wb, kb_, bb, x, pIb, gxIb, gyIb);
                        cplx c1, x1, y1, c2, x2, y2;
                        integrand(pIa + A.fp(a, ja), gxIa + A.fx(a, ja), gyIa + A.fy(a, ja), pIb + B.fp(a, jb), gxIb + B.fx(a, jb),
                                  gyIb + B.fy(a, jb), fs_w[a], fs_dw[a], x, a, c1, x1, y1);
                        integrand(pIa, gxIa, gyIa, pIb, gxIb, gyIb, fs_w[a], fs_dw[a], x, a, c2, x2, y2);
                        const cplx cp = (c1 - c2) * fs_a[a], cx = (x1 - x2) * fs_a[a], cy = (y1 - y2) * fs_a[a];
                        for(int jj = 0; jj < nr; ++jj)
                            IF(jj) += P.fp(a, jj) * cp + P.fx(a, jj) * cx + P.fy(a, jj) * cy;
                    }
                    // waterline: i/2 oint psi [w_a phi_a d_nu conj phi_b - w_b conj phi_b d_nu phi_a] dl, nu = -n_h/|n_h|
                    for(int a = 0; a < nw; ++a)
                    {
                        const panel &q = m.p[q_wlp[a]];
                        const double nhl = std::hypot(q.n(0), q.n(1));
                        const double nx = -q.n(0) / nhl, ny = -q.n(1) / nhl;
                        const Vec3 &x = q_wmid[a];
                        const int b = q.body;
                        cplx pIa, gxIa, gyIa, pIb, gxIb, gyIb;
                        inc(wa, ka_, ba, x, pIa, gxIa, gyIa);
                        inc(wb, kb_, bb, x, pIb, gxIb, gyIb);
                        auto line = [&](cplx pa, cplx dna, cplx pb, cplx dnb)
                        {
                            return 0.5 * I * (wa * pa * std::conj(dnb) - wb * std::conj(pb) * dna);
                        };
                        // the total: d_nu phi from the body condition, grad phi . n = V . n (V = -i w X, X = xi + alpha x r)
                        // with phi_z = w^2/g phi at z = 0, rather than the source field's gradient on the waterline itself
                        const Eigen::Vector3cd rr = (x - o.ref[b]).cast<cplx>(), nc = q.n.cast<cplx>();
                        auto dn_total = [&](const near_data &D, int j, double w, cplx p)
                        {
                            const Eigen::Vector3cd X = D.xi.block<3, 1>(3 * b, j) + cross3(D.al.block<3, 1>(3 * b, j), rr);
                            const cplx Vn = -I * w * (X(0) * nc(0) + X(1) * nc(1) + X(2) * nc(2));
                            return -(Vn - q.n(2) * w * w / g * p) / nhl;
                        };
                        const cplx pa = pIa + A.wp(a, ja), pb = pIb + B.wp(a, jb);
                        const cplx L = (line(pa, dn_total(A, ja, wa, pa), pb, dn_total(B, jb, wb, pb)) - line(pIa, nx * gxIa + ny * gyIa, pIb, nx * gxIb + ny * gyIb)) * q_dl[a];
                        for(int jj = 0; jj < nr; ++jj)
                            IF(jj) += P.wp(a, jj) * L;
                    }
                    F -= IF / g;
                    F *= -I * Om * rho;
                    // the pair's QTF (exp(-i w t)): F/2; stored conjugated, as the quadratic part
                    const Eigen::VectorXcd T = 0.5 * F;
                    if(sum)
                    {
                        // symmetric: T+(l, k, jb, ja) = T+(k, l, ja, jb)
                        db.qtfs_at(ka, lb, ja, jb) += T.conjugate();
                        if(ka != lb)
                            db.qtfs_at(lb, ka, jb, ja) += T.conjugate();
                    }
                    else
                    {
                        db.qtf_at(ka, lb, ja, jb) += T.conjugate();
                        db.qtf_at(lb, ka, jb, ja) += T;
                    }
                }
            ++npairs;
        }
    if(o.verbose)
        std::cout << "CORAL panel: second-order potential: " << npairs << " frequency pairs, " << W.size()
                  << (sum ? " sum" : " difference") << " frequencies" << std::endl;
}

}  // namespace coral
