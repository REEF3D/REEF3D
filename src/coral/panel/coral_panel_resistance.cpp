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

#include"coral/panel/coral_panel_resistance.h"
#include"coral/panel/coral_panel_green.h"
#include"coral/panel/coral_panel_images.h"
#include"coral/panel/coral_panel_hmatrix.h"
#include"coral/panel/coral_panel_nonlinear.h"
#include<Eigen/Sparse>
#include<algorithm>
#include<array>
#include<chrono>
#include<cmath>
#include<complex>
#include<cstdio>
#include<cstdlib>
#include<fstream>
#include<memory>
#include<stdexcept>

namespace coral
{
namespace
{
    using cplx = std::complex<double>;
    using Vec3c = Eigen::Vector3cd;

    cplx dotc(const Vec3c &a, const Vec3 &x) {return a(0)*x(0) + a(1)*x(1) + a(2)*x(2);}

    // (exp(z) - 1)/z
    cplx phi1(cplx z)
    {
        if(std::abs(z) < 1.0e-3) return 1.0 + z*(0.5 + z*(1.0/6.0 + z/24.0));
        return (std::exp(z) - 1.0)/z;
    }

    // int exp(a . x) dS over the triangle (p0, p1, p2) by the 7-point rule of degree 5 (Dunavant) on m x m sub-triangles
    cplx tri_gauss(const Vec3 &p0, const Vec3 &p1, const Vec3 &p2, const Vec3c &a, int m)
    {
        static const double w[7] = {0.225, 0.1323941527885062, 0.1323941527885062, 0.1323941527885062,
                                    0.1259391805448271, 0.1259391805448271, 0.1259391805448271};
        static const double b[7][3] = {{1.0/3, 1.0/3, 1.0/3},
            {0.0597158717897698, 0.4701420641051151, 0.4701420641051151}, {0.4701420641051151, 0.0597158717897698, 0.4701420641051151},
            {0.4701420641051151, 0.4701420641051151, 0.0597158717897698},
            {0.7974269853530873, 0.1012865073234563, 0.1012865073234563}, {0.1012865073234563, 0.7974269853530873, 0.1012865073234563},
            {0.1012865073234563, 0.1012865073234563, 0.7974269853530873}};
        const double A = 0.5*(p1 - p0).cross(p2 - p0).norm()/(m*m);
        const Vec3 e1 = (p1 - p0)/m, e2 = (p2 - p0)/m;
        cplx s = 0.0;
        for(int i=0; i<m; ++i)
            for(int j=0; i+j<m; ++j)
            {
                // the upright sub-triangle and (but in the last row) the inverted one
                for(int up=0; up<2; ++up)
                {
                    if(up == 1 && i + j + 1 >= m) continue;
                    Vec3 q0, q1, q2;
                    if(up == 0) {q0 = p0 + i*e1 + j*e2; q1 = q0 + e1; q2 = q0 + e2;}
                    else {q0 = p0 + (i + 1)*e1 + (j + 1)*e2; q1 = q0 - e1; q2 = q0 - e2;}
                    for(int k=0; k<7; ++k)
                        s += w[k]*std::exp(dotc(a, Vec3(b[k][0]*q0 + b[k][1]*q1 + b[k][2]*q2)));
                }
            }
        return A*s;
    }

    // int exp(a . x) dS over a flat panel
    cplx panel_exp(const panel &q, const Vec3c &a)
    {
        const double an = std::sqrt(std::norm(a(0)) + std::norm(a(1)) + std::norm(a(2)));
        const cplx a_n = dotc(a, q.n);
        const Vec3c at = a - a_n*q.n.cast<cplx>();
        const cplx att = at(0)*at(0) + at(1)*at(1) + at(2)*at(2);
        if(an*q.size < 0.5 || std::abs(att) < 1.0e-6*an*an)
        {
            const int m = std::max(1, (int)std::ceil(an*q.size/0.5));
            cplx s = 0.0;
            for(int i=1; i+1<q.nv; ++i)
                s += tri_gauss(q.v[0], q.v[i], q.v[i+1], a, m);
            return s;
        }
        // in the plane: exp(a . x) = div_t(a_t exp(a . x))/(a_t . a_t); the edges counter-clockwise about n, nu = d x n/|d|
        cplx s = 0.0;
        for(int k=0; k<q.nv; ++k)
        {
            const Vec3 &v0 = q.v[k], &v1 = q.v[(k + 1)%q.nv];
            const Vec3 d = v1 - v0;
            const double len = d.norm();
            if(len <= 0.0) continue;
            const Vec3 nu = d.cross(q.n)/len;
            // exp(a . v0)(exp(a . d) - 1)/(a . d) without overflow (Re a . d may be large where Re a . v1 is not)
            const cplx ad = dotc(a, d);
            const cplx e = std::abs(ad) < 1.0e-3 ? std::exp(dotc(a, v0))*phi1(ad) : (std::exp(dotc(a, v1)) - std::exp(dotc(a, v0)))/ad;
            s += dotc(a, nu)*e*len;
        }
        return s/att;
    }

    // the gradient of int dS/r of panel q at x with its images about y = 0, about z = 0 (zimage), in the sea bed and in the walls
    Vec3 grad_images(const resistance_options &o, const panel &q, const Vec3 &x, bool self, bool zimage)
    {
        double s;
        return panel_images(q, x, self, 1, zimage ? 1 : 0, s, o.depth, o.tank);
    }

    // weights of the derivative at t[0] from the values at t[0 .. n-1] (Lagrange polynomial)
    void fd_weights(const double *t, int n, double *w)
    {
        for(int m=0; m<n; ++m)
        {
            if(m == 0)
            {
                double s = 0.0;
                for(int l=1; l<n; ++l) s += 1.0/(t[0] - t[l]);
                w[0] = s;
                continue;
            }
            double num = 1.0, den = 1.0;
            for(int l=0; l<n; ++l)
            {
                if(l != m && l != 0) num *= t[0] - t[l];
                if(l != m) den *= t[m] - t[l];
            }
            w[m] = num/den;
        }
    }

    double extent(const panel_mesh &m)
    {
        double e = 0.0;
        for(const panel &q : m.p)
            for(int k=0; k<q.nv; ++k) e = std::max(e, q.v[k].cwiseAbs().maxCoeff());
        return e;
    }

    hmatrix_options hm_options(const resistance_options &o)
    {
        hmatrix_options ho;
        ho.eps = o.aca_eps;
        ho.eta = o.aca_eta;
        ho.leaf = o.aca_leaf;
        ho.mirror_y = true;
        return ho;
    }

    // A x = b by GMRES with the sparse LU of Mn (the near field of A) as the right preconditioner. The system is real, and
    // so are then the Krylov vectors of the complex GMRES: A and the preconditioner act on the real parts only
    Eigen::VectorXd gmres_real(const std::function<Eigen::VectorXd(const Eigen::VectorXd&)> &A, const Eigen::SparseMatrix<double> &Mn,
                               const Eigen::VectorXd &b, const resistance_options &o, const char *what, int &its)
    {
        Eigen::SparseLU<Eigen::SparseMatrix<double>, Eigen::COLAMDOrdering<int>> lu;
        lu.analyzePattern(Mn);
        lu.factorize(Mn);
        if(lu.info() != Eigen::Success)
            throw std::runtime_error(std::string("resistance (Dawson): the near-field preconditioner is singular (") + what + ")");
        const cplx_operator Aop = [&](const Eigen::VectorXcd &x, Eigen::VectorXcd &y) {y = A(x.real()).cast<cplx>();};
        const cplx_operator Pop = [&](const Eigen::VectorXcd &x, Eigen::VectorXcd &y)
        {
            const Eigen::VectorXd xr = x.real();
            const Eigen::VectorXd yr = lu.solve(xr);
            y = yr.cast<cplx>();
        };
        Eigen::VectorXcd x;
        const gmres_result r = gmres(Aop, Pop, b.cast<cplx>(), x, o.gmres_tol, o.gmres_restart, o.gmres_maxit);
        if(!r.converged)
            throw std::runtime_error(std::string("resistance (Dawson): GMRES did not converge (") + what + ", residual "
                                     + std::to_string(r.residual) + " after " + std::to_string(r.iterations) + " iterations)");
        its = r.iterations;
        return x.real();
    }
}

double hull_waterline::half_breadth(double xq) const
{
    if(x.empty() || xq <= xs || xq >= xb) return 0.0;
    const auto it = std::upper_bound(x.begin(), x.end(), xq);
    if(it == x.begin()) return y.front();
    if(it == x.end()) return y.back();
    const size_t i = it - x.begin();
    const double f = (xq - x[i-1])/std::max(x[i] - x[i-1], 1.0e-300);
    return y[i-1] + f*(y[i] - y[i-1]);
}

std::complex<double> panel_exp_integral(const panel &q, const Eigen::Vector3cd &a)
{
    return panel_exp(q, a);
}

hull_waterline waterline(const panel_mesh &m)
{
    hull_waterline w;
    const double tol = 1.0e-6*std::max(extent(m), 1.0e-12);
    std::vector<std::pair<double, double>> pts;
    for(const panel &q : m.p)
    {
        if(q.lid) continue;
        w.S += q.area;
        for(int k=0; k<q.nv; ++k)
        {
            const Vec3 &a = q.v[k], &b = q.v[(k + 1)%q.nv];
            // a waterline edge: both ends at z = 0 (to a thousandth of the panel; warped panels are made planar)
            if(waterline_edge(q, k, std::max(tol, 1.0e-3*q.size)))
                for(const Vec3 *v : {&a, &b})
                    if((*v)(1) >= -tol) pts.push_back({(*v)(0), std::fabs((*v)(1))});
        }
    }
    if(pts.empty()) throw std::runtime_error("resistance: the hull has no waterline (panel edges at z = 0)");
    std::sort(pts.begin(), pts.end());
    for(const auto &p : pts)
    {
        if(!w.x.empty() && p.first - w.x.back() < 1.0e3*tol) {w.y.back() = std::max(w.y.back(), p.second); continue;}
        w.x.push_back(p.first);
        w.y.push_back(p.second);
    }
    w.xs = w.x.front();
    w.xb = w.x.back();
    return w;
}

// the same over a sea bed (Sretenskii): k = k1 cosh^2 t, m from the dispersion relation
static double michell_depth(const panel_mesh &m, double U, double Lx, const resistance_options &o)
{
    const double k0 = o.g/(U*U), h = o.depth;
    if(!(k0*h > 1.0)) throw std::runtime_error("resistance: depth: the speed must be below (g depth)^(1/2) = " + std::to_string(std::sqrt(o.g*h)) + " m/s");
    // the transverse wave k1 = k0 tanh k1 h (from above: the function is convex there)
    double k1 = k0;
    for(int it=0; it<200; ++it)
    {
        const double T = std::tanh(k1*h), d = (k1 - k0*T)/(1.0 - k0*h*(1.0 - T*T));
        k1 -= d;
        if(std::fabs(d) < 1.0e-14*k0) break;
    }
    // up to the factor -1/2: sum n_x int cosh k(z + h)/cosh k h exp(i m x) dS
    auto P2 = [&](double k)
    {
        const double mx = std::sqrt(k0*k*std::tanh(k*h)), e = std::exp(-2.0*k*h);
        const Vec3c a(cplx(0.0, mx), 0.0, k), b(cplx(0.0, mx), 0.0, -k);
        cplx s = 0.0;
        for(const panel &q : m.p)
        {
            if(q.lid || q.n(0) == 0.0) continue;
            s += q.n(0)*panel_exp(q, a);
            // exp(-k z - 2 k h) = exp(-k (z + 2 h)): the factor taken in while the exponent is still small
            if(2.0*k*h < 60.0) s += q.n(0)*e*panel_exp(q, b);
        }
        return std::norm(0.5*s/(1.0 + e));
    };
    static const double gx[8] = {-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
                                  0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
    static const double gw[8] = {0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
                                 0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
    const double tmax = std::acosh(std::max(o.lambda_max*std::sqrt(k0/k1), 1.0 + 1.0e-9));
    // as in deep water: pieces of at most 0.1 in t and a quarter of the period in the wave number along x
    const double dl = std::min(0.5, 0.25*2.0*M_PI/(std::sqrt(k0*k1)*Lx));
    double sum = 0.0;
    for(double ta = 0.0; ta < tmax; )
    {
        const double dt = std::min({0.1, dl/std::sinh(std::min(ta + 0.1, tmax)), tmax - ta});
        for(int i=0; i<8; ++i)
        {
            const double t = ta + 0.5*dt*(gx[i] + 1.0), ch = std::cosh(t), k = k1*ch*ch;
            sum += 0.5*dt*gw[i]*P2(k)*k/std::sqrt(k*(k - k0*std::tanh(k*h)))*2.0*k1*ch*std::sinh(t);
        }
        ta += dt;
    }
    return 2.0*o.rho*o.g/M_PI*sum;
}

double michell_resistance(const panel_mesh &m, double U, const resistance_options &o)
{
    const double k0 = o.g/(U*U);
    double xmin = 1e300, xmax = -1e300;
    for(const panel &q : m.p)
        for(int k=0; k<q.nv; ++k)
        {
            xmin = std::min(xmin, q.v[k](0));
            xmax = std::max(xmax, q.v[k](0));
        }
    const double Lx = std::max(xmax - xmin, 1.0e-12);
    if(o.tank > 0.0) throw std::runtime_error("resistance (Michell): not between the walls of a tank");
    if(o.depth > 0.0) return michell_depth(m, U, Lx, o);
    // P(l) up to the factor -1/2: sum n_x int exp(a . x) dS
    auto P = [&](double l)
    {
        const Vec3c a(cplx(0.0, k0*l), 0.0, k0*l*l);
        cplx s = 0.0;
        for(const panel &q : m.p)
            if(!q.lid && q.n(0) != 0.0) s += q.n(0)*panel_exp(q, a);
        return s;
    };
    static const double gx[8] = {-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
                                  0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
    static const double gw[8] = {0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
                                 0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
    const double tmax = std::acosh(std::max(o.lambda_max, 1.0 + 1.0e-9));
    // pieces in t = acosh l: at most 0.1, and at most a quarter of the period 2 pi/(k0 Lx) in l
    const double dl = std::min(0.5, 0.25*2.0*M_PI/(k0*Lx));
    double sum = 0.0;
    for(double ta = 0.0; ta < tmax; )
    {
        const double dt = std::min({0.1, dl/std::sinh(std::min(ta + 0.1, tmax)), tmax - ta});
        double seg = 0.0;
        for(int k=0; k<8; ++k)
        {
            const double t = ta + 0.5*dt*(gx[k] + 1.0), l = std::cosh(t);
            seg += gw[k]*std::norm(0.5*P(l))*l*l;     // l^2/(l^2 - 1)^(1/2) dl = cosh^2 t dt
        }
        sum += 0.5*dt*seg;
        ta += dt;
    }
    return 4.0*o.rho*o.g*o.g/(M_PI*U*U)*sum;
}

dawson_solver::dawson_solver(const panel_mesh &m, const resistance_options &opt) : o(opt)
{
    wl = waterline(m);
    const double tol = 1.0e-6*std::max(extent(m), 1.0e-12);
    int nneg = 0;
    for(const panel &q : m.p)
    {
        if(q.lid) continue;
        const double e = std::max(1.0e-9*q.size, tol);
        if(q.c(1) > e) hull.push_back(q);
        else if(q.c(1) < -e) ++nneg;
        else throw std::runtime_error("resistance (Dawson): a hull panel lies on y = 0; split the mesh there");
    }
    nH = (int)hull.size();
    if(nH == 0 || nneg != nH)
        throw std::runtime_error("resistance (Dawson): the hull must be symmetric about y = 0 (both sides meshed)");
    if(o.depth > 0.0 || o.tank > 0.0)
    {
        double zb = 0.0, yb = 0.0, sb = 0.0;
        for(const panel &q : hull) for(int k=0; k<q.nv; ++k) {zb = std::min(zb, q.v[k](2)); yb = std::max(yb, q.v[k](1));}
        for(const panel &q : hull) if(q.c(2) < 0.9*zb) sb = std::max(sb, q.size);
        if(o.depth > 0.0 && !(zb > -o.depth))
            throw std::runtime_error("resistance (Dawson): the hull touches the sea bed (depth " + std::to_string(o.depth) + " m, draught " + std::to_string(-zb) + " m)");
        if(o.tank > 0.0 && !(yb < 0.5*o.tank)) throw std::runtime_error("resistance (Dawson): the hull is wider than the tank");
        if(o.verbose && o.depth > 0.0 && sb > 2.0*(o.depth + zb))
            std::printf("resistance (Dawson): note: panels of the hull's bottom (%.3g m) are larger than twice the water under the keel "
                        "(%.3g m): a finer hull mesh\n", sb, o.depth + zb);
    }
    const double f = -1.0/(4.0*M_PI);
    db_v.resize(nH);
    if(o.solver == 1)
    {
        // iterative: the velocity at the hull centroids of the hull's unit sources as a hierarchical matrix (x, y, z), the
        // double-body flow by GMRES
        const auto t0 = std::chrono::steady_clock::now();
        std::vector<Vec3> c(nH);
        std::vector<double> sz(nH);
        for(int i=0; i<nH; ++i) {c[i] = hull[i].c; sz[i] = hull[i].size;}
        hh = std::make_shared<hmatrix>(c, c, sz, 3, [&](int i, int j, double *k)
        {
            const Vec3 g = f*grad_images(o, hull[j], hull[i].c, i == j, true);
            k[0] = g(0); k[1] = g(1); k[2] = g(2);
        }, hm_options(o));
        std::vector<Eigen::Triplet<double>> mt;
        hh->near_field([&](int i, int j, const double *k) {mt.push_back({i, j, hull[i].n(0)*k[0] + hull[i].n(1)*k[1] + hull[i].n(2)*k[2]});});
        Eigen::SparseMatrix<double> Mn(nH, nH);
        Mn.setFromTriplets(mt.begin(), mt.end());
        Eigen::VectorXd b(nH);
        for(int i=0; i<nH; ++i) b(i) = hull[i].n(0);
        int its = 0;
        sdb = gmres_real([&](const Eigen::VectorXd &x)
        {
            std::vector<Eigen::MatrixXd> v;
            hh->apply(std::vector<int>{0, 1, 2}, x, v);
            Eigen::VectorXd y(nH);
            for(int i=0; i<nH; ++i) y(i) = hull[i].n(0)*v[0](i) + hull[i].n(1)*v[1](i) + hull[i].n(2)*v[2](i);
            return y;
        }, Mn, b, o, "double body", its);
        std::vector<Eigen::MatrixXd> v;
        hh->apply(std::vector<int>{0, 1, 2}, sdb, v);
        for(int i=0; i<nH; ++i) db_v[i] = Vec3(-1.0 + v[0](i), v[1](i), v[2](i));
        if(o.verbose)
            std::printf("resistance (Dawson): double body, %d hull panels (half): H-matrix stored %.3f of dense, max rank %d, "
                        "preconditioner %ld near entries, GMRES %d iterations, %.1f s\n", nH, hh->ratio(), hh->max_rank(),
                        (long)Mn.nonZeros(), its, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    }
    else
    {
    Hx.resize(nH, nH); Hy.resize(nH, nH); Hz.resize(nH, nH);
#pragma omp parallel for schedule(dynamic, 8)
    for(int i=0; i<nH; ++i)
        for(int j=0; j<nH; ++j)
        {
            const Vec3 g = f*grad_images(o, hull[j], hull[i].c, i == j, true);
            Hx(i, j) = g(0); Hy(i, j) = g(1); Hz(i, j) = g(2);
        }
    // the double-body flow per U = 1: dphi_db/dn = n_x
    Eigen::MatrixXd A(nH, nH);
    Eigen::VectorXd b(nH);
    for(int i=0; i<nH; ++i)
    {
        const Vec3 &n = hull[i].n;
        A.row(i) = n(0)*Hx.row(i) + n(1)*Hy.row(i) + n(2)*Hz.row(i);
        b(i) = n(0);
    }
    sdb = A.partialPivLu().solve(b);
    for(int i=0; i<nH; ++i)
        db_v[i] = Vec3(-1.0 + Hx.row(i).dot(sdb), Hy.row(i).dot(sdb), Hz.row(i).dot(sdb));
    }
    // waterline edges of the half hull
    for(int i=0; i<nH; ++i)
    {
        const panel &q = hull[i];
        for(int k=0; k<q.nv; ++k)
        {
            const Vec3 &a = q.v[k], &c = q.v[(k + 1)%q.nv];
            if(waterline_edge(q, k, std::max(tol, 1.0e-3*q.size)))
            {
                wl_p.push_back(i);
                wl_mid.push_back(0.5*(a + c));
                wl_len.push_back((c - a).norm());
            }
        }
    }
}

Vec3 dawson_solver::db_at(const Vec3 &x) const
{
    const double f = -1.0/(4.0*M_PI);
    Vec3 v(-1.0, 0.0, 0.0);
    for(int j=0; j<nH; ++j) v += f*sdb(j)*grad_images(o, hull[j], x, false, true);
    return v;
}

Vec3 dawson_solver::nl_at(const Vec3 &x, int self) const
{
    const double f = -1.0/(4.0*M_PI);
    Vec3 v(-nl_U, 0.0, 0.0);
    const int nh = (int)nl_hull.size();
    for(int j=0; j<nh; ++j) v += f*nl_sig(j)*grad_images(o, nl_hull[j], x, j == self, false);
    for(size_t j=0; j<nl_src.size(); ++j) v += f*nl_sig(nh + j)*grad_images(o, nl_src[j], x, false, false);
    return v;
}

Vec3 dawson_solver::wave_velocity(const Vec3 &x) const
{
    if(nl) return nl_at(x) - nl_U*db_at(x);
    if(sol_w.size() != nH + (int)fsp.size()) throw std::runtime_error("resistance (Dawson): the steady wave before a solution");
    const double f = -1.0/(4.0*M_PI);
    Vec3 v = Vec3::Zero();
    for(int j=0; j<nH; ++j) v += f*sol_w(j)*grad_images(o, hull[j], x, false, true);
    for(size_t j=0; j<fsp.size(); ++j) v += f*sol_w(nH + j)*grad_images(o, fsp[j], x, false, false);
    return v;
}

int dry_transom(std::vector<panel> &h, std::vector<int> *mask)
{
    double x0 = 1.0e300, ext = 0.0;
    for(const panel &q : h) for(int m = 0; m < q.nv; ++m) {x0 = std::min(x0, q.v[m](0)); ext = std::max(ext, q.v[m].cwiseAbs().maxCoeff());}
    const double tol = 1.0e-5*ext;
    std::vector<panel> out;
    std::vector<int> mo;
    int nd = 0;
    for(size_t i = 0; i < h.size(); ++i)
    {
        const panel &q = h[i];
        bool face = q.n(0) < -0.9;
        for(int m = 0; m < q.nv && face; ++m) face = q.v[m](0) - x0 <= tol;
        if(face) {++nd; continue;}
        out.push_back(q);
        if(mask) mo.push_back((*mask)[i]);
    }
    h.swap(out);
    if(mask) mask->swap(mo);
    return nd;
}

void dawson_solver::set_freeboard(const panel_mesh &mf)
{
    full.clear();
    const double tol = 1.0e-6*std::max(extent(mf), 1.0e-12);
    int nneg = 0;
    for(const panel &q : mf.p)
    {
        if(q.lid) continue;
        const double e = std::max(1.0e-9*q.size, tol);
        if(q.c(1) > e) full.push_back(q);
        else if(q.c(1) < -e) ++nneg;
        else throw std::runtime_error("resistance (nonlinear): a panel of the hull with its freeboard lies on y = 0; split the mesh there");
    }
    if(full.empty() || nneg != (int)full.size())
        throw std::runtime_error("resistance (nonlinear): the hull with its freeboard must be symmetric about y = 0 (both sides meshed)");
    double zt = 0.0;
    for(const panel &q : full) for(int k = 0; k < q.nv; ++k) zt = std::max(zt, q.v[k](2));
    if(!(zt > 0.0)) throw std::runtime_error("resistance (nonlinear): the hull with its freeboard has none above z = 0");
}

Vec3 dawson_solver::wave_on(const panel &q) const
{
    const Vec3 v = wave_velocity(q.c + 1.0e-3*q.size*q.n);
    return v - v.dot(q.n)*q.n;
}

std::vector<panel> hull_band(const std::vector<panel> &h, const std::function<double(double)> &delta, double zb,
                             std::vector<std::pair<double, double>> *dyw)
{
    if(!(zb > 0.0)) throw std::runtime_error("steady surface: the band's depth must be positive");
    // the vertices in the band, sorted in x; per vertex the area-weighted mean normal of the panels meeting there
    struct vtx {double x; int i, k;};
    std::vector<vtx> vs;
    for(int i = 0; i < (int)h.size(); ++i)
        for(int k = 0; k < h[i].nv; ++k)
            if(h[i].v[k](2) > -zb) vs.push_back({h[i].v[k](0), i, k});
    std::sort(vs.begin(), vs.end(), [](const vtx &a, const vtx &b) {return a.x < b.x;});
    // a smooth map of the band, per station x: dz = delta(x) (1 + z/zb), dy = s(x) dz min(1, 2 |y|/y_wl(x)), with y_wl the
    // waterline's half breadth and s the waterline's flare there (the vertical projected on the hull's plane, t = e_z -
    // n_z n: dy/dz = -n_z n_y/(1 - n_z^2), from the mean normal of the panels at the waterline vertex; on a transom or a
    // stem nearly 0, on a nearly flat hull (|n_z| > 0.7) 0). One flare per station keeps the section's vertices together
    // (with a flare per vertex the small panels of a stem or a stern folded); towards the centre plane the shift fades.
    struct sta {double x, y, s;};
    std::vector<sta> st;
    for(size_t a = 0; a < vs.size(); ++a)
    {
        const panel &q = h[vs[a].i];
        const Vec3 &x = q.v[vs[a].k];
        if(std::fabs(x(2)) > q.warp + 1.0e-6*(1.0 + q.size)) continue;
        const double tol = 1.0e-3*q.size + 2.0*q.warp + 1.0e-12;
        Vec3 nm = Vec3::Zero();
        for(size_t b = a; b-- > 0 && x(0) - vs[b].x <= tol;)
            if((h[vs[b].i].v[vs[b].k] - x).norm() <= tol) nm += h[vs[b].i].area*h[vs[b].i].n;
        for(size_t b = a; b < vs.size() && vs[b].x - x(0) <= tol; ++b)
            if((h[vs[b].i].v[vs[b].k] - x).norm() <= tol) nm += h[vs[b].i].area*h[vs[b].i].n;
        const double nn = nm.norm();
        if(nn > 0.0) nm /= nn;
        double sl = std::fabs(nm(1)) > 0.0 && std::fabs(nm(2)) < 0.7 ? -nm(2)*std::fabs(nm(1))/(1.0 - nm(2)*nm(2)) : 0.0;
        st.push_back({x(0), std::fabs(x(1)), std::min(3.0, std::max(-3.0, sl))});
    }
    // one entry per station: the outermost waterline vertex
    std::sort(st.begin(), st.end(), [](const sta &a, const sta &b) {return a.x < b.x || (a.x == b.x && a.y > b.y);});
    {
        std::vector<sta> u;
        for(const sta &e : st)
        {
            if(!u.empty() && std::fabs(e.x - u.back().x) <= 1.0e-9*(1.0 + std::fabs(e.x))) {if(e.y > u.back().y) u.back() = e; continue;}
            u.push_back(e);
        }
        st.swap(u);
    }
    auto at = [&st](double x, double &y, double &s)
    {
        if(st.empty()) {y = 0.0; s = 0.0; return;}
        if(x <= st.front().x) {y = st.front().y; s = st.front().s; return;}
        if(x >= st.back().x) {y = st.back().y; s = st.back().s; return;}
        const auto it = std::lower_bound(st.begin(), st.end(), x, [](const sta &e, double v) {return e.x < v;});
        const sta &p = *(it - 1), &q = *it;
        const double w = (x - p.x)/(q.x - p.x);
        y = (1.0 - w)*p.y + w*q.y; s = (1.0 - w)*p.s + w*q.s;
    };
    std::vector<panel> out = h;
    if(dyw) dyw->clear();
    std::vector<int> moved(h.size(), 0);
    for(size_t a = 0; a < vs.size(); ++a)
    {
        const panel &q = h[vs[a].i];
        const Vec3 &x = q.v[vs[a].k];
        double yw, sl;
        at(x(0), yw, sl);
        // beyond the waterline's ends (a bulb ahead of the stem, below a transom) nothing is wetted up to the wave: the move
        // fades to 0 over 2 % of the waterline's length
        double tp = 1.0;
        if(!st.empty())
        {
            const double x0 = st.front().x, x1 = st.back().x, w = 0.02*(x1 - x0);
            if(x(0) > x1) tp = std::max(0.0, 1.0 - (x(0) - x1)/w);
            if(x(0) < x0) tp = std::max(0.0, 1.0 - (x0 - x(0))/w);
        }
        const double dz = tp*delta(x(0))*(1.0 + x(2)/zb);
        const double fy = yw > 0.0 ? std::min(1.0, 2.0*std::fabs(x(1))/yw) : 0.0;
        const double dy = (x(1) >= 0.0 ? 1.0 : -1.0)*sl*dz*fy;
        out[vs[a].i].v[vs[a].k] = x + Vec3(0.0, dy, dz);
        if(dz != 0.0 || dy != 0.0) moved[vs[a].i] = 1;
        if(dyw && std::fabs(x(2)) <= q.warp + 1.0e-9*(1.0 + q.size)) dyw->push_back({x(0), x(1) >= 0.0 ? dy : -dy});
    }
    // the panels again from their vertices (plane, centroid, normal, area)
    for(int i = 0; i < (int)h.size(); ++i)
    {
        if(!moved[i]) continue;
        std::vector<Vec3> v(out[i].v, out[i].v + h[i].nv);
        panel_mesh pm;
        pm.cut_warped = false;
        pm.add(v, h[i].body, h[i].lid, h[i].warp);
        if(pm.p.size() != 1 || pm.p[0].n.dot(h[i].n) < 0.5)
        {
            if(getenv("CORAL_NL_DEBUG"))
                for(int k = 0; k < h[i].nv; ++k)
                    std::printf("  band: panel %d vertex %d (%.4f %.4f %.4f) -> (%.4f %.4f %.4f)\n", i, k, h[i].v[k](0), h[i].v[k](1),
                                h[i].v[k](2), out[i].v[k](0), out[i].v[k](1), out[i].v[k](2));
            throw std::runtime_error("steady surface: a hull panel degenerates in the band (a deeper ss_band)");
        }
        pm.p[0].damp = h[i].damp;
        out[i] = pm.p[0];
    }
    if(dyw) std::sort(dyw->begin(), dyw->end());
    return out;
}

std::vector<panel> hull_cut(const std::vector<panel> &h, const std::function<double(double)> &zeta, double snap,
                            std::vector<int> *wl_mask, std::vector<Vec3> *wl_pts)
{
    // the side of the surface z = zeta(x) per vertex (f = z - zeta(x)); a vertex within snap of it moved onto it (no
    // slivers: a vertex is shared by its panels, the same decision for each)
    auto side = [&](Vec3 &x, bool &on) -> double
    {
        const double f = x(2) - zeta(x(0));
        on = std::fabs(f) <= snap;
        if(on) {x(2) = zeta(x(0)); return 0.0;}
        return f;
    };
    // the edge's crossing: the point of a -> b on the surface (secant steps in the bracket; the ends in a fixed order,
    // so that both panels of the edge find the same point)
    auto cross = [&](Vec3 a, Vec3 b) -> Vec3
    {
        if(a(0) > b(0) || (a(0) == b(0) && (a(1) > b(1) || (a(1) == b(1) && a(2) > b(2))))) std::swap(a, b);
        double t0 = 0.0, t1 = 1.0, f0 = a(2) - zeta(a(0)), f1 = b(2) - zeta(b(0));
        Vec3 p = a;
        for(int s = 0; s < 30; ++s)
        {
            const double t = t0 + f0/(f0 - f1)*(t1 - t0);
            p = a + t*(b - a);
            const double fp = p(2) - zeta(p(0));
            if(std::fabs(fp) <= 1.0e-9*(1.0 + (b - a).norm())) break;
            if((fp < 0.0) == (f0 < 0.0)) {t0 = t; f0 = fp;} else {t1 = t; f1 = fp;}
        }
        p(2) = zeta(p(0));
        return p;
    };
    std::vector<panel> out;
    if(wl_mask) wl_mask->clear();
    if(wl_pts) wl_pts->clear();
    for(const panel &q : h)
    {
        Vec3 v[4];
        double f[4];
        bool on[4], wet = false;
        for(int i = 0; i < q.nv; ++i)
        {
            v[i] = q.v[i];
            f[i] = side(v[i], on[i]);
            if(f[i] < 0.0) wet = true;
        }
        if(!wet) continue;          // above the surface, or on it
        std::vector<Vec3> p;
        std::vector<char> pon;
        for(int i = 0; i < q.nv; ++i)
        {
            const int j = (i + 1)%q.nv;
            if(f[i] <= 0.0) {p.push_back(v[i]); pon.push_back(on[i]);}
            if((f[i] < 0.0 && f[j] > 0.0) || (f[i] > 0.0 && f[j] < 0.0)) {p.push_back(cross(v[i], v[j])); pon.push_back(1);}
        }
        // the polygon (3 to 5 vertices) as panels: a pentagon as a quadrilateral and a triangle; the edges on the surface
        // (both ends on it, an edge of the polygon) are the waterline's
        std::vector<std::vector<int>> parts;
        if(p.size() <= 4) parts.push_back({0, 1, 2, (int)p.size() == 4 ? 3 : -1});
        else {parts.push_back({0, 1, 2, 3}); for(size_t i = 3; i + 1 < p.size(); ++i) parts.push_back({0, (int)i, (int)i + 1, -1});}
        const int np = (int)p.size();
        for(const auto &pt : parts)
        {
            std::vector<Vec3> w;
            std::vector<int> id;
            for(int k : pt) if(k >= 0) {w.push_back(p[k]); id.push_back(k);}
            panel_mesh pm;
            pm.cut_warped = false;
            pm.add(w, q.body, q.lid, q.warp);
            if(pm.p.size() != 1) continue;               // degenerate (a vertex on the surface, a sliver)
            pm.p[0].damp = q.damp;
            int mask = 0;
            const panel &r = pm.p[0];
            // the output's vertices against the polygon's (add drops repeated ones and moves them onto the plane)
            auto idx = [&](const Vec3 &x)
            {
                int b = 0;
                double d = 1.0e300;
                for(size_t k = 0; k < id.size(); ++k) {const double e = (p[id[k]] - x).norm(); if(e < d) {d = e; b = id[k];}}
                return b;
            };
            for(int k = 0; k < r.nv; ++k)
            {
                const int a = idx(r.v[k]), b = idx(r.v[(k + 1)%r.nv]);
                if(pon[a] && pon[b] && ((a + 1)%np == b || (b + 1)%np == a))
                {
                    mask |= 1 << k;
                    if(wl_pts) {wl_pts->push_back(r.v[k]); wl_pts->push_back(r.v[(k + 1)%r.nv]);}
                }
            }
            out.push_back(r);
            if(wl_mask) wl_mask->push_back(mask);
        }
    }
    return out;
}

void dawson_solver::wave_field()
{
    const int nF = (int)fsp.size();
    if(sol_w.size() != nH + nF) throw std::runtime_error("resistance (Dawson): the steady wave before a solution");
    const double f = -1.0/(4.0*M_PI);
    fs_wv.assign(nF, Vec3::Zero());
    fs_wv3.assign(nF, Vec3::Zero());
#pragma omp parallel for schedule(dynamic, 16)
    for(int k=0; k<nF; ++k)
    {
        const Vec3 &c = fsp[k].c;
        Vec3 v = Vec3::Zero();
        for(int j=0; j<nH; ++j) v += f*sol_w(j)*grad_images(o, hull[j], c, false, true);
        for(int j=0; j<nF; ++j) v += f*sol_w(nH + j)*grad_images(o, fsp[j], c, j == k, false);
        fs_wv3[k] = v;
        v(2) = 0.0;
        fs_wv[k] = v;
    }
}

double dawson_solver::nl_shift(double x) const
{
    if(nl_dy.empty()) return 0.0;
    const double x0 = nl_dy.front().first, x1 = nl_dy.back().first;
    if(x <= x0) return nl_transom ? (x < x0 ? 0.0 : nl_dy.front().second) : nl_dy.front().second*std::max(0.0, 1.0 - (x0 - x)/gdx);
    if(x >= x1) return nl_dy.back().second*std::max(0.0, 1.0 - (x - x1)/gdx);
    const auto it = std::lower_bound(nl_dy.begin(), nl_dy.end(), std::make_pair(x, -1.0e300));
    const auto a = std::prev(it);
    const double t = it->first > a->first ? (x - a->first)/(it->first - a->first) : 0.0;
    return (1.0 - t)*a->second + t*it->second;
}

bool dawson_solver::grid_cell(double x, double y, int &i0, int &j0, double &a, double &b, double &s, double &sg) const
{
    const double ya = std::fabs(y);
    sg = y < 0.0 ? -1.0 : 1.0;
    // the column: centroid i at x0 - (i + 1/2) dx
    const double fi = (gx0 - x)/gdx - 0.5;
    if(fi < -0.5) return false;                           // upstream of the grid
    const double yw = wl.half_breadth(x) + nl_shift(x), et = (ya - yw)/std::max(gW - yw, 1e-12);
    // the row: centroid j at the mean of eta[j], eta[j+1]
    double fj = gy - 1.0;
    for(int j=0; j+1<gy; ++j)
    {
        const double ea = 0.5*(geta[j] + geta[j+1]), eb = 0.5*(geta[j+1] + geta[j+2]);
        if(et < eb) {fj = j + (et - ea)/(eb - ea); break;}
    }
    const double ci = std::min(std::max(fi, 0.0), gx - 1.0), cj = std::min(std::max(fj, 0.0), gy - 1.0);
    i0 = std::min((int)ci, gx - 2); j0 = std::min((int)cj, gy - 2);
    a = ci - i0; b = cj - j0;
    // faded over the last tenth of the length (downstream) and of the width, zero beyond
    auto ramp = [](double t) {t = std::min(1.0, std::max(0.0, t)); return t*t*(3.0 - 2.0*t);};
    s = ramp((gx - 0.5 - fi)/(0.1*gx))*ramp((1.0 - et)/0.1);
    return true;
}

Vec3 dawson_solver::fs_wave_velocity(double x, double y) const
{
    if((int)fs_wv.size() != gx*gy || gx < 2 || gy < 2) throw std::runtime_error("resistance (Dawson): wave_field before fs_wave_velocity");
    int i0, j0;
    double a, b, s, sg;
    if(!grid_cell(x, y, i0, j0, a, b, s, sg)) return Vec3::Zero();
    auto at = [&](int i, int j) {return fs_wv[j*gx + i];};
    Vec3 v = (1.0 - a)*(1.0 - b)*at(i0, j0) + a*(1.0 - b)*at(i0 + 1, j0) + (1.0 - a)*b*at(i0, j0 + 1) + a*b*at(i0 + 1, j0 + 1);
    v *= s;
    v(1) *= sg;
    return v;
}

void dawson_solver::surface_field()
{
    if(nl) return;                  // solve_nonlinear set them
    if((int)fs_wv3.size() != gx*gy || gx < 3 || gy < 3) throw std::runtime_error("resistance (Dawson): wave_field before surface_field");
    sf.assign(gx*gy, Eigen::Matrix<double, 13, 1>::Zero());
#pragma omp parallel for schedule(static)
    for(int k=0; k<gx*gy; ++k)
    {
        const int i = k%gx, j = k/gx;
        const int ia = std::min(std::max(i - 1, 0), gx - 3), ja = std::min(std::max(j - 1, 0), gy - 3);
        // f = f0 + fx dx + fy dy + fxx dx^2/2 + fxy dx dy + fyy dy^2/2 over the 3 x 3 centroids, per component of V
        Eigen::Matrix<double, 9, 6> A;
        Eigen::Matrix<double, 9, 3> R;
        int r = 0;
        for(int jj=ja; jj<ja+3; ++jj)
            for(int ii=ia; ii<ia+3; ++ii, ++r)
            {
                const int m = jj*gx + ii;
                const double dx = fsp[m].c(0) - fsp[k].c(0), dy = fsp[m].c(1) - fsp[k].c(1);
                A.row(r) << 1.0, dx, dy, 0.5*dx*dx, dx*dy, 0.5*dy*dy;
                R.row(r) = fs_wv3[m].transpose();
            }
        const Eigen::Matrix<double, 6, 3> C = A.colPivHouseholderQr().solve(R);
        // C(d, c): the d-th coefficient (1 x, 2 y, 3 xx, 4 xy, 5 yy) of component c
        Eigen::Matrix<double, 13, 1> &q = sf[k];
        q(0) = fs_zeta[k];
        const double hxx = C(1, 0), hyy = C(2, 1);
        q(1) = hxx; q(2) = hyy; q(3) = -hxx - hyy;
        q(4) = 0.5*(C(2, 0) + C(1, 1));
        q(5) = C(1, 2); q(6) = C(2, 2);
        const double txx = C(3, 2), tyy = C(5, 2);
        q(7) = txx; q(8) = tyy; q(9) = -txx - tyy;
        q(10) = C(4, 2);
        q(11) = -(C(3, 0) + C(4, 1));
        q(12) = -(C(4, 0) + C(5, 1));
    }
}

void dawson_solver::surface_at(double x, double y, double &zeta, Vec3 &V, double H[6], double T[6]) const
{
    if((int)sf.size() != gx*gy) throw std::runtime_error("resistance (Dawson): surface_field before surface_at");
    int i0, j0;
    double a, b, s, sg;
    zeta = 0.0;
    V.setZero();
    for(int d=0; d<6; ++d) H[d] = T[d] = 0.0;
    if(!grid_cell(x, y, i0, j0, a, b, s, sg)) return;
    const int k[4] = {j0*gx + i0, j0*gx + i0 + 1, (j0 + 1)*gx + i0, (j0 + 1)*gx + i0 + 1};
    const double w[4] = {(1.0 - a)*(1.0 - b), a*(1.0 - b), (1.0 - a)*b, a*b};
    Eigen::Matrix<double, 13, 1> q = Eigen::Matrix<double, 13, 1>::Zero();
    for(int m=0; m<4; ++m) {q += w[m]*sf[k[m]]; V += w[m]*fs_wv3[k[m]];}
    q *= s;
    V *= s;
    zeta = q(0);
    for(int d=0; d<6; ++d) {H[d] = q(1 + d); T[d] = q(7 + d);}
    // odd in y: V_y, the xy and yz entries
    V(1) *= sg;
    H[3] *= sg; H[5] *= sg; T[3] *= sg; T[5] *= sg;
}

void dawson_solver::solve_nonlinear(double U, resistance_result &r)
{
    const auto t0 = std::chrono::steady_clock::now();
    auto secs = [&t0]() {return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();};
    const int nF = (int)fsp.size(), N = nH + nF;
    if(sol_w.size() != N || gx*gy != nF) throw std::runtime_error("resistance (nonlinear): after Dawson's solution");
    if(o.raven <= 0) return;
    const double g = o.g, f = -1.0/(4.0*M_PI), lam0 = 2.0*M_PI*U*U/g;
    const int np = std::min(8, std::max(2, o.fs_points));
    double tdr = 0.0;
    for(const panel &q : hull) for(int k=0; k<q.nv; ++k) tdr = std::max(tdr, -q.v[k](2));
    // the raise of each free-surface source, the step of the differences
    std::vector<double> dr(nF), hd(nF), edge(nF);
    // the raise scales with the panel's longest side (the sources' spacing along x, also on panels thin across y; with
    // sqrt(area) the field between the sources of narrow panels near the hull ripples, d/dz |W|^2 with it)
    for(int k=0; k<nF; ++k)
    {
        double sm = 0.0;
        for(int m=0; m<fsp[k].nv; ++m) sm = std::max(sm, (fsp[k].v[(m + 1)%fsp[k].nv] - fsp[k].v[m]).norm());
        dr[k] = sm*o.raven_raise;
        hd[k] = 0.05*dr[k];
    }
    // after the first step the elevation is held at that step's near the grid's downstream and outer edges (faded over the
    // last 15 % of the length and of the lines): there the truncated grid lets the steps grow (Wigley Fn 0.3: from the
    // outer downstream corner, 2 L behind the stern, the iteration diverged)
    {
        auto ramp = [](double t) {t = std::min(1.0, std::max(0.0, t)); return t*t*(3.0 - 2.0*t);};
        for(int k=0; k<nF; ++k)
        {
            const int i = k%gx, j = k/gx;
            edge[k] = ramp((gx - 1.0 - i)/(0.15*gx))*ramp((gy - 1.0 - j)/(0.15*gy));
        }
    }
    // the field of the last step (the double body before the first)
    bool have = false;
    auto field = [&](const Vec3 &x) -> Vec3 {return have ? nl_at(x) : Vec3(U*db_at(x));};
    // the velocity, its derivatives H_ij = Phi_ij and T_ij = Phi_ijz at x by central differences (step h)
    auto derivs = [&](const std::function<Vec3(const Vec3 &)> &V, const Vec3 &c, double h, Vec3 &v0, Mat3 &H, Mat3 &T)
    {
        const Vec3 e[3] = {Vec3(h, 0.0, 0.0), Vec3(0.0, h, 0.0), Vec3(0.0, 0.0, h)};
        Mat3 Hp, Hm;
        v0 = V(c);
        for(int i=0; i<3; ++i)
        {
            H.row(i) = ((V(c + e[i]) - V(c - e[i]))/(2.0*h)).transpose();
            if(i < 2)
            {
                Hp.row(i) = ((V(c + e[2] + e[i]) - V(c + e[2] - e[i]))/(2.0*h)).transpose();
                Hm.row(i) = ((V(c - e[2] + e[i]) - V(c - e[2] - e[i]))/(2.0*h)).transpose();
            }
            else
            {
                Hp.row(i) = ((V(c + 2.0*e[2]) - v0)/(2.0*h)).transpose();
                Hm.row(i) = ((v0 - V(c - 2.0*e[2]))/(2.0*h)).transpose();
            }
        }
        H = 0.5*(H + H.transpose()).eval();
        T = (Hp - Hm)/(2.0*h);
        T = 0.5*(T + T.transpose()).eval();
    };
    // the elevation at the collocation points; the hull's waterline from the first line of the grid
    std::vector<double> zeta(nF, 0.0);
    double xtr = 0.0;            // a transom (the last step's): its edge's x, the grid's column boundary moved there (columns
    int btr = -1;                // i >= btr aft of it)
    auto zwl = [&](double x)
    {
        // the first line's centroids, x falling with i (a transom: not those behind it, the wave beside the hull)
        const double fi = (gx0 - x)/gdx - 0.5;
        const double ci = std::min(std::max(fi, 0.0), btr > 0 ? btr - 1.0 : gx - 1.0);
        const int i0 = std::min((int)ci, gx - 2);
        const double a = ci - i0;
        return (1.0 - a)*zeta[i0] + a*zeta[i0 + 1];
    };
    std::vector<Vec3> X(nF);
    std::vector<panel> hc = hull;
    std::function<Vec3(double)> aft_at;
    const std::vector<panel> fs0 = fsp;           // the grid at rest (hull_cut: fsp follows the waterline)
    nl_dy.clear();
    nl_transom = false;
    // hull_cut: a vertex within 2 % of the waterline panels' median size of the wave is put on it (a wider snap flips the
    // geometry between steps: Wigley Fn 0.408 with 10 % stalled at a change of 1e-3 m)
    double snap = 0.0;
    if(!full.empty())
    {
        std::vector<double> sz;
        for(const panel &q : hull) for(int k=0; k<q.nv; ++k) if(std::fabs(q.v[k](2)) <= q.warp + 1.0e-9*(1.0 + q.size)) {sz.push_back(q.size); break;}
        if(sz.empty()) throw std::runtime_error("resistance (nonlinear): the hull has no waterline");
        std::nth_element(sz.begin(), sz.begin() + sz.size()/2, sz.end());
        snap = 0.02*sz[sz.size()/2];
    }
    double eta_max = 0.0, R = 0.0, Fz = 0.0, zmax = 0.0;
    int it = 0;
    bool conv = false;
    for(it = 1; it <= o.raven; ++it)
    {
        // the geometry of this step
        // the band: the troughs squeeze it (1 + delta/zb > 0), the crests stretch it
        zmax = 0.0;
        double ztr = 0.0;
        for(double x = wl.xs; x <= wl.xb; x += 1.0e-3*(wl.xb - wl.xs)) {zmax = std::max(zmax, std::fabs(zwl(x))); ztr = std::max(ztr, -zwl(x));}
        std::vector<std::pair<double, double>> dyw;
        if(!full.empty())
        {
            // the hull with its freeboard cut at the wave
            std::vector<Vec3> wp;
            std::vector<int> hm;
            hc = hull_cut(full, zwl, snap, &hm, &wp);
            dry_transom(hc, &hm);
            // the open edges of the cut hull (shared by no other panel, not on the wave): a transom's
            std::vector<int> open(hc.size(), 0);
            {
                struct ed {double xm; int i, m;};
                std::vector<ed> es;
                for(int i=0; i<(int)hc.size(); ++i) for(int m=0; m<hc[i].nv; ++m) es.push_back({0.5*(hc[i].v[m](0) + hc[i].v[(m + 1)%hc[i].nv](0)), i, m});
                std::sort(es.begin(), es.end(), [](const ed &a, const ed &b) {return a.xm < b.xm;});
                for(size_t e=0; e<es.size(); ++e)
                {
                    const panel &q = hc[es[e].i];
                    if((hm[es[e].i] >> es[e].m) & 1) continue;
                    const Vec3 &a = q.v[es[e].m], &b = q.v[(es[e].m + 1)%q.nv];
                    const double tl = 0.05*(b - a).norm() + 1.0e-12;
                    bool shared = false;
                    for(size_t f = e; f-- > 0 && es[e].xm - es[f].xm <= tl && !shared;)
                    {
                        const panel &r = hc[es[f].i];
                        const Vec3 &c = r.v[es[f].m], &d = r.v[(es[f].m + 1)%r.nv];
                        shared = ((a - d).norm() <= tl && (b - c).norm() <= tl) || ((a - c).norm() <= tl && (b - d).norm() <= tl);
                    }
                    for(size_t f = e + 1; f < es.size() && es[f].xm - es[e].xm <= tl && !shared; ++f)
                    {
                        const panel &r = hc[es[f].i];
                        const Vec3 &c = r.v[es[f].m], &d = r.v[(es[f].m + 1)%r.nv];
                        shared = ((a - d).norm() <= tl && (b - c).norm() <= tl) || ((a - c).norm() <= tl && (b - d).norm() <= tl);
                    }
                    if(!shared) open[es[e].i] |= 1 << es[e].m;
                }
            }
            // the hull's aft-most point in the plane y (of the aft-most points the lowest: a transom's bottom edge); below
            // the wave there the hull ends open (a dry transom), else the waterline closes there
            const double tx = 2.0e-4*(wl.xb - wl.xs);      // (a warped panel's vertices moved onto its plane: 1e-4 m on KCS)
            // (pa(1) set to 1 when the point lies on an open edge, a transom's, else 0)
            aft_at = [&hc, tx, open](double y)
            {
                Vec3 pa(1.0e300, 0.0, 0.0);
                for(int i=0; i<(int)hc.size(); ++i)
                {
                    const panel &q = hc[i];
                    for(int m=0; m<q.nv; ++m)
                    {
                        const Vec3 &u = q.v[m], &v = q.v[(m + 1)%q.nv];
                        if((u(1) - y)*(v(1) - y) > 0.0 || u(1) == v(1)) continue;
                        Vec3 c = u + (y - u(1))/(v(1) - u(1))*(v - u);
                        c(1) = (open[i] >> m) & 1;
                        if(c(0) < pa(0) - tx || (c(0) <= pa(0) + tx && c(2) < pa(2))) pa = c;
                    }
                }
                return pa;
            };
            {
                const Vec3 pa = aft_at(1.0e-3*(wl.xb - wl.xs));
                nl_transom = pa(0) < 1.0e299 && pa(1) > 0.5 && pa(2) < zwl(pa(0)) - 1.0e-3*tdr;     // (zwl: the last step's transom)
                btr = nl_transom ? (int)std::lround((gx0 - pa(0))/gdx) : -1;
                if(nl_transom) xtr = pa(0);
                if(getenv("CORAL_NL_DEBUG")) std::printf("  step %d: the hull's aft end at the centre plane (%.4f %.4f %.4f), the wave there %.4f (btr %d)\n", it, pa(0), pa(1), pa(2), pa(0) < 1e299 ? zwl(pa(0)) : 0.0, btr);
            }
            for(const Vec3 &x : wp) dyw.push_back({x(0), std::fabs(x(1)) - wl.half_breadth(x(0))});
            std::sort(dyw.begin(), dyw.end());
            // one shift per x (the outermost), then the grid's lines moved out with it: y + dy(x) (1 - eta), eta = (y -
            // y_w)/(W - y_w) on the grid at rest (with a flat counter above the still water level the wave at the stern
            // wets it far out: KCS, 5 cm up 0.37 m out; the grid at rest then lies under the hull)
            nl_dy.clear();
            for(const auto &e : dyw)
            {
                if(!nl_dy.empty() && e.first - nl_dy.back().first <= 1.0e-9*(1.0 + std::fabs(e.first))) {nl_dy.back().second = std::max(nl_dy.back().second, e.second); continue;}
                nl_dy.push_back(e);
            }
            // (a transom: the column boundary nearest its edge moved onto it; the panels aft of it not shifted, those ahead
            // with the shift at the edge at most: the lines jump at the transom, the free surface behind it starting at
            // the centre plane)
            const double xb = gx0 - btr*gdx;
            for(int k=0; k<nF; ++k)
            {
                std::vector<Vec3> v;
                const bool aft = nl_transom && k%gx >= btr;
                for(int m=0; m<fs0[k].nv; ++m)
                {
                    Vec3 x = fs0[k].v[m];
                    const double yw = wl.half_breadth(x(0)), et = (std::fabs(x(1)) - yw)/std::max(gW - yw, 1.0e-12);
                    if(nl_transom && std::fabs(x(0) - xb) <= 1.0e-6*gdx) x(0) = xtr;
                    const double sh = aft ? 0.0 : nl_shift(nl_transom ? std::max(x(0), xtr) : x(0));
                    x(1) += (x(1) >= 0.0 ? 1.0 : -1.0)*sh*std::max(0.0, 1.0 - et);
                    v.push_back(x);
                }
                panel_mesh pm;
                pm.cut_warped = false;
                pm.add(v, fs0[k].body, fs0[k].lid, fs0[k].warp);
                if(pm.p.size() != 1 || pm.p[0].n.dot(fs0[k].n) < 0.5)
                    throw std::runtime_error("resistance (nonlinear): a free-surface panel folds where the grid follows the cut waterline");
                pm.p[0].damp = fs0[k].damp;
                fsp[k] = pm.p[0];
            }
        }
        else
        {
            const double zb = std::min(std::max(4.0*ztr, 0.25*tdr), 0.6*tdr);     // (not down to the keel)
            if(!(2.0*ztr < zb)) throw std::runtime_error("resistance (nonlinear): the trough at the hull is too deep for the band");
            if(zmax > 0.0) hc = hull_band(hull, zwl, zb, &dyw);
        }
        const int nh = (int)hc.size(), Nc = nh + nF;
        // the transom (hull_cut): the wetted hull's aft end x_t, open (a dry transom); its edge there z_t(y) up to y_t.
        // The points of the first column aft of x_t with |y| < y_t leave the edge: their elevation z_t, their row
        // Bernoulli's (|grad Phi|^2 = U^2 - 2 g z_t); the lines through them start there (the ghost points upstream with
        // their P: the stream leaving the transom, not the flow along the hull beside it)
        std::vector<int> tcol(gy, -1);
        std::vector<char> isT(nF, 0);
        std::vector<double> zT(nF, 0.0);
        int nT = 0;
        if(!full.empty())
        {
            // per line: the transom's lines are those behind the transom's plane on the hull with its freeboard (fixed by the
            // geometry, not by the wave: with the lines chosen by the wetted edge a line went in and out with the wave
            // beside the transom, KCS a two-step cycle of 2 - 7e-3 m); its point's elevation z_t = min(the edge's z, the
            // wave beside the transom): where the edge is dry the surface goes on level from beside the hull, the same z
            // where the edge's wetting starts
            double xt = xtr;
            if(nl_transom && btr >= 0 && btr < gx - 2)
            {
                const double tx = 2.0e-4*(wl.xb - wl.xs), zb = zwl(xtr);
                double xf = 1.0e300;
                for(const panel &q : full) for(int m=0; m<q.nv; ++m) xf = std::min(xf, q.v[m](0));
                for(int j=0; j<gy; ++j)
                {
                    const int k = j*gx + btr;
                    const double y = std::fabs(fsp[k].c(1));
                    Vec3 pa(1.0e300, 0.0, 0.0);
                    for(const panel &q : full)
                        for(int m=0; m<q.nv; ++m)
                        {
                            const Vec3 &u = q.v[m], &v = q.v[(m + 1)%q.nv];
                            if((u(1) - y)*(v(1) - y) > 0.0 || u(1) == v(1)) continue;
                            const Vec3 c = u + (y - u(1))/(v(1) - u(1))*(v - u);
                            if(c(0) < pa(0) - tx || (c(0) <= pa(0) + tx && c(2) < pa(2))) pa = c;
                        }
                    if(pa(0) > xf + tx) break;                    // beside the transom's plane
                    isT[k] = 1; zT[k] = std::min(pa(2), zb); zeta[k] = zT[k]; tcol[j] = btr; ++nT;
                }
            }
            if(getenv("CORAL_NL_DEBUG") && nT > 0)
            {
                std::printf("  step %d: transom, the hull's end at x %.4f, %d points:", it, xt, nT);
                for(int j=0; j<gy; ++j) if(tcol[j] >= 0) std::printf(" (x %.3f y %.3f) z_t %.4f;", fsp[j*gx + tcol[j]].c(0), fsp[j*gx + tcol[j]].c(1), zT[j*gx + tcol[j]]);
                std::printf("\n");
            }
        }
        if(getenv("CORAL_NL_DEBUG") && !dyw.empty())
        {
            // the first line's points against the moved waterline (y - half breadth - dy)
            double gmin = 1e9; int imin = 0;
            for(int i=0; i<gx; ++i)
            {
                const double x = fsp[i].c(0);
                if(x < wl.xs || x > wl.xb) continue;
                auto itr = std::lower_bound(dyw.begin(), dyw.end(), std::make_pair(x, -1e30));
                double dy = 0.0;
                if(itr == dyw.begin()) dy = itr->second; else if(itr == dyw.end()) dy = dyw.back().second;
                else {auto i0 = itr - 1; dy = i0->second + (x - i0->first)/(itr->first - i0->first + 1e-30)*(itr->second - i0->second);}
                const double gap = fsp[i].c(1) - wl.half_breadth(x) - dy;
                if(gap < gmin) {gmin = gap; imin = i;}
            }
            std::printf("  step %d: first line to the moved waterline: least gap %.4f m at i %d x %.3f (zeta %.4f)\n", it, gmin, imin,
                        fsp[imin].c(0), zeta[imin]);
        }
        std::vector<panel> src(nF);
        for(int k=0; k<nF; ++k)
        {
            X[k] = Vec3(fsp[k].c(0), fsp[k].c(1), zeta[k]);
            src[k] = fsp[k];
            const double dz = zeta[k] + dr[k] - fsp[k].c(2);
            for(int m=0; m<4; ++m) src[k].v[m](2) += dz;
            src[k].c(2) += dz;
        }
        // the last flow at the collocation points: W, P = |W|, G = (W . grad) W (its vertical part d/dz |W|^2/2), Phi_zz,
        // the dynamic residual
        std::vector<Vec3> W(nF), G(nF);
        std::vector<double> P(nF), a(nF), Rd(nF), gs(nF), hzz(nF), S(nF, 0.0), Zl(nF, 0.0);
#pragma omp parallel for schedule(dynamic, 16)
        for(int k=0; k<nF; ++k)
        {
            Vec3 v0;
            Mat3 H, T;
            derivs(field, X[k], hd[k], v0, H, T);
            W[k] = v0;
            P[k] = v0.norm();
            G[k] = H*v0;
            hzz[k] = H(2, 2);
            gs[k] = g + G[k](2);
            Rd[k] = g*zeta[k] + 0.5*(P[k]*P[k] - U*U);
        }
        // the grid lines: the weights of d/dl (upwind; ghost points upstream with the first point's P, held fixed),
        // S = sum_m w_m P^2_(k - m) (N = P S/2 + g Phi_z along the line) and its z-derivative's sum of w G_z
        std::vector<std::array<double, 8>> wts(nF);
#pragma omp parallel for schedule(static)
        for(int j=0; j<gy; ++j)
        {
            std::vector<double> sl(gx, 0.0);
            for(int i=1; i<gx; ++i) sl[i] = sl[i-1] + (X[j*gx + i] - X[j*gx + i - 1]).norm();
            for(int i=0; i<gx; ++i)
            {
                // the line's start: its first point, or the transom's (ghost points upstream of it with its P)
                const int i0 = tcol[j] >= 0 && i >= tcol[j] ? tcol[j] : 0;
                const double ds0 = sl[i0 + 1] - sl[i0];
                double t[8], w[8];
                for(int m=0; m<np; ++m) t[m] = i - m >= i0 ? sl[i - m] : sl[i0] + (i - m - i0)*ds0;
                fd_weights(t, np, w);
                const int k = j*gx + i;
                for(int m=0; m<np; ++m)
                {
                    wts[k][m] = w[m];
                    const int km = i - m >= i0 ? k - m : j*gx + i0;
                    S[k] += w[m]*P[km]*P[km];
                    if(i - m >= i0) Zl[k] += w[m]*G[k - m](2);
                }
            }
        }
        double gmin = g;
        for(int k=0; k<nF; ++k)
        {
            // the transfer coefficient a = -(dN/dz)/g*, N the discrete condition along the line
            const double dN = G[k](2)*S[k]/(2.0*P[k]) + P[k]*Zl[k] + g*hzz[k];
            a[k] = -dN/gs[k];
            gmin = std::min(gmin, gs[k]);
        }
        if(!(gmin > 0.1*g))
        {
            if(getenv("CORAL_NL_DEBUG"))
                for(int k=0; k<nF; ++k)
                    if(!(gs[k] > 0.1*g))
                        std::printf("  g* %.3g g at i %d j %d (%.4f %.4f %.4f), |W| %.4g, step %d\n", gs[k]/g, k%gx, k/gx, X[k](0), X[k](1), X[k](2),
                                    P[k], it);
            if(getenv("CORAL_NL_DEBUG"))
            {
                int km = 0;
                for(int k=0; k<nF; ++k) if(gs[k] < gs[km]) km = k;
                const int i0 = km%gx, j0 = km/gx;
                for(int j = std::max(0, j0 - 2); j <= std::min(gy - 1, j0 + 2); ++j)
                {
                    std::printf("  j %2d zeta:", j);
                    for(int i = std::max(0, i0 - 5); i <= std::min(gx - 1, i0 + 5); ++i) std::printf(" %7.4f", zeta[j*gx + i]);
                    std::printf("   g*/g:");
                    for(int i = std::max(0, i0 - 5); i <= std::min(gx - 1, i0 + 5); ++i) std::printf(" %5.2f", gs[j*gx + i]/g);
                    std::printf("\n");
                }
            }
            throw std::runtime_error("resistance (nonlinear): g + d/dz |grad Phi|^2/2 near zero (breaking)");
        }
        // the system: hull rows n . grad Phi = 0; free-surface rows the Newton step of the discrete condition N = P S/2 +
        // g Phi_z with the surface moved by the dynamic condition:
        //   P_k sum_m w_m (W . grad Phi)_(k - m) + (S_k/(2 P_k) + a_k) W_k . grad Phi_k + g Phi_z,k = P_k sum_m w_m P^2_(k - m)
        //   + a_k (P_k^2 - R_d,k)  (the sums over the real points; the stream's part -U e_x to the right)
        Eigen::MatrixXd A(Nc, Nc), Tm(nF, Nc);
        Eigen::VectorXd b(Nc);
#pragma omp parallel for schedule(dynamic, 8)
        for(int i=0; i<nh; ++i)
        {
            const Vec3 &n = hc[i].n;
            for(int j=0; j<Nc; ++j) A(i, j) = f*n.dot(grad_images(o, j < nh ? hc[j] : src[j - nh], hc[i].c, i == j, false));
            b(i) = U*n(0);
        }
#pragma omp parallel for schedule(dynamic, 8)
        for(int k=0; k<nF; ++k)
        {
            const Vec3 c = (S[k]/(2.0*P[k]) + a[k])*W[k];
            for(int j=0; j<Nc; ++j)
            {
                const Vec3 v = f*grad_images(o, j < nh ? hc[j] : src[j - nh], X[k], false, false);
                Tm(k, j) = W[k].dot(v);
                A(nh + k, j) = c.dot(v) + g*v(2);
            }
            b(nh + k) = a[k]*(P[k]*P[k] - Rd[k]) + U*c(0);
        }
#pragma omp parallel for schedule(static)
        for(int j=0; j<gy; ++j)
            for(int i=0; i<gx; ++i)
            {
                const int k = j*gx + i;
                const int i0 = tcol[j] >= 0 && i >= tcol[j] ? tcol[j] : 0;
                double real = 0.0, ux = 0.0;
                for(int m=0; m<np && i - m >= i0; ++m)
                {
                    const double w = wts[k][m];
                    A.row(nh + k) += (P[k]*w)*Tm.row(k - m);
                    real += w*P[k - m]*P[k - m];
                    ux += w*W[k - m](0);
                }
                b(nh + k) += P[k]*real + U*P[k]*ux;
            }
        // the transom's points: W . grad Phi = (U^2 - 2 g z_t + P^2)/2 (the stream's part -U W_x to the right)
        for(int k=0; k<nF; ++k)
            if(isT[k])
            {
                A.row(nh + k) = Tm.row(k);
                b(nh + k) = 0.5*(U*U - 2.0*g*zT[k] + P[k]*P[k]) + U*W[k](0);
            }
        Tm.resize(0, 0);
        const double ta = secs();
        const Eigen::VectorXd sig = A.partialPivLu().solve(b);
        A.resize(0, 0);
        const double ts = secs();
        // the new flow; the change of the elevation from the dynamic condition at the points
        std::vector<Vec3> Wold = W;
        nl_hull = hc; nl_src = src; nl_sig = sig; nl_U = U;
        have = true;
        eta_max = 0.0;
        double rd_max = 0.0;
#pragma omp parallel for schedule(dynamic, 16) reduction(max:eta_max) reduction(max:rd_max)
        for(int k=0; k<nF; ++k)
        {
            const Vec3 vn = nl_at(X[k]);
            if(isT[k]) continue;                      // (the transom's: z_t)
            double eta = -(Rd[k] + Wold[k].dot(vn - Wold[k]))/gs[k];
            eta *= (it == 1 ? 1.0 : o.raven_relax*edge[k]);
            // (after the first step: the points stay below the last step's sources, which the next step's field is of)
            if(it > 1) eta = std::min(0.75*dr[k], std::max(-0.75*dr[k], eta));
            zeta[k] += eta;
            if(edge[k] > 0.999) eta_max = std::max(eta_max, std::fabs(eta));     // (inside the edge zone)
            if(edge[k] > 0.999) rd_max = std::max(rd_max, std::fabs(Rd[k])/g);
        }
        // the resistance and vertical force by the pressure on the cut hull (both sides)
        R = 0.0; Fz = 0.0;
        for(int i=0; i<nh; ++i)
        {
            const Vec3 v = nl_at(hc[i].c, i);
            const double p = 0.5*o.rho*(U*U - v.squaredNorm()) - o.rho*g*hc[i].c(2);
            R += 2.0*p*hc[i].n(0)*hc[i].area;
            Fz -= 2.0*(0.5*o.rho*(U*U - v.squaredNorm()))*hc[i].n(2)*hc[i].area;
        }
        if(o.verbose && getenv("CORAL_NL_DEBUG"))
        {
            int ke = 0, kr = 0;
            for(int k=0; k<nF; ++k)
            {
                if(edge[k] > 0.999 && std::fabs(Rd[k]) > std::fabs(Rd[kr])) kr = k;
            }
            double em = -1.0;
            for(int k=0; k<nF; ++k) {const double e = std::fabs(-(Rd[k] + Wold[k].dot(nl_at(X[k]) - Wold[k]))/gs[k]); if(e > em) {em = e; ke = k;}}
            std::printf("  max eta at i %d j %d x %.3f y %.3f z %.4f (raise %.3f); max Rd at i %d j %d x %.3f y %.3f\n", ke%gx, ke/gx,
                        X[ke](0), X[ke](1), X[ke](2), dr[ke], kr%gx, kr/gx, X[kr](0), X[kr](1));
        }
        if(o.verbose)
            std::printf("resistance (nonlinear): step %d: wave at the hull up to %.4g m, |R_d|/g up to %.3g m (inside the edge zone), change "
                        "of the elevation (there) %.3g m (%.2e of 2 pi U^2/g), R %.5g N, Fz %.5g N; assembly %.1f s, solve %.1f s\n",
                        it, zmax, rd_max, eta_max, eta_max/lam0, R, Fz, ta, ts - ta);
        if(eta_max < o.raven_tol*lam0) {conv = true; break;}
    }
    r.raven_steps = std::min(it, o.raven);
    r.raven_eta = eta_max;
    r.raven_converged = conv;
    r.raven_R = R;
    r.raven_fz = Fz;
    r.raven_zwl = zmax;
    // the fields for the seakeeping: the nonlinear flow less the double body at the final surface
    nl = true;
    fs_zeta = zeta;
    fs_wv.assign(nF, Vec3::Zero());
    fs_wv3.assign(nF, Vec3::Zero());
    sf.assign(nF, Eigen::Matrix<double, 13, 1>::Zero());
    auto wave = [&](const Vec3 &x) {return Vec3(nl_at(x) - U*db_at(x));};
#pragma omp parallel for schedule(dynamic, 16)
    for(int k=0; k<nF; ++k)
    {
        const Vec3 x(fsp[k].c(0), fsp[k].c(1), zeta[k]);
        Vec3 v0;
        Mat3 H, T;
        derivs(wave, x, hd[k], v0, H, T);
        fs_wv3[k] = v0;
        fs_wv[k] = Vec3(v0(0), v0(1), 0.0);
        Eigen::Matrix<double, 13, 1> &q = sf[k];
        q(0) = zeta[k];
        q(1) = H(0, 0); q(2) = H(1, 1); q(3) = H(2, 2); q(4) = H(0, 1); q(5) = H(0, 2); q(6) = H(1, 2);
        q(7) = T(0, 0); q(8) = T(1, 1); q(9) = T(2, 2); q(10) = T(0, 1); q(11) = T(0, 2); q(12) = T(1, 2);
    }
    // the steady wave on the hull: the last flow less the double body's at the same point (on a panel the band moved, the
    // double body's just off the moved panel, both tangential: at rest the double body's db_v belongs to another point,
    // at the stem 4 cm lower, where the flow differs by up to half the speed)
#pragma omp parallel for schedule(dynamic, 8)
    for(int i=0; i<nH; ++i)
    {
        if(!full.empty()) {hull_wave[i] = wave_on(hull[i]); continue;}     // (cut: on the panels at rest, just off them)
        if((nl_hull[i].c - hull[i].c).norm() <= 1.0e-12*(1.0 + hull[i].size)) {hull_wave[i] = nl_at(nl_hull[i].c, i) - U*db_v[i]; continue;}
        const Vec3 &n = nl_hull[i].n;
        Vec3 v = nl_at(nl_hull[i].c, i) - U*db_at(nl_hull[i].c + 1.0e-3*nl_hull[i].size*n);
        hull_wave[i] = v - v.dot(n)*n;
    }
    if(getenv("CORAL_NL_DEBUG") && full.empty())
    {
        int im = 0;
        for(int i=0; i<nH; ++i) if(hull_wave[i].norm() > hull_wave[im].norm()) im = i;
        std::printf("  hull wave: largest %.3g U at panel %d (%.4f %.4f %.4f), at rest (%.4f %.4f %.4f), n (%.3f %.3f %.3f)\n",
                    hull_wave[im].norm()/U, im, nl_hull[im].c(0), nl_hull[im].c(1), nl_hull[im].c(2), hull[im].c(0), hull[im].c(1),
                    hull[im].c(2), nl_hull[im].n(0), nl_hull[im].n(1), nl_hull[im].n(2));
        int n10 = 0;
        for(int i=0; i<nH; ++i) n10 += hull_wave[i].norm() > 0.2*U;
        std::printf("  hull wave: %d panels above 0.2 U\n", n10);
    }
    if(o.verbose)
        std::printf("resistance (nonlinear): %s after %d steps (change %.2e of 2 pi U^2/g), %.1f s\n", conv ? "converged" : "NOT converged",
                    r.raven_steps, eta_max/lam0, secs());
}

void dawson_solver::solve(double U, resistance_result &r)
{
    const auto t0 = std::chrono::steady_clock::now();
    const double g = o.g, L = r.L;
    if(o.depth > 0.0 && !(U*U < g*o.depth))
        throw std::runtime_error("resistance (Dawson): depth: the speed must be below (g depth)^(1/2) = " + std::to_string(std::sqrt(g*o.depth)) + " m/s");
    const double lam0 = 2.0*M_PI*U*U/g;                      // (over a bed the transverse wave is longer)
    const int np = std::min(8, std::max(2, o.fs_points));   // points of the upwind difference along the grid lines
    double dx = std::min(lam0/o.fs_per_wave, o.fs_dx_max*L);
    const double x0 = wl.xb + o.fs_up*L, x1 = wl.xs - o.fs_down*L;
    const int nx = std::max(4, (int)std::ceil((x0 - x1)/dx));
    dx = (x0 - x1)/nx;
    const double W = o.tank > 0.0 ? 0.5*o.tank : o.fs_width*L;
    const double q = std::max(o.fs_growth, 1.0);
    const int ny = q > 1.0 + 1e-12 ? std::max(2, (int)std::ceil(std::log(1.0 + (q - 1.0)*W/dx)/std::log(q)))
                                   : std::max(2, (int)std::ceil(W/dx));
    std::vector<double> eta(ny + 1);
    for(int j=0; j<=ny; ++j)
        eta[j] = q > 1.0 + 1e-12 ? (std::pow(q, j) - 1.0)/(std::pow(q, ny) - 1.0) : (double)j/ny;
    // the free-surface panels, k = j nx + i, i = 0 at the upstream end (largest x); normal -e_z (into the fluid)
    std::vector<panel> fs;
    {
        panel_mesh pm;
        pm.cut_warped = false;
        auto node = [&](int i, int j)
        {
            const double x = x0 - i*dx, yw = wl.half_breadth(x);
            return Vec3(x, yw + (W - yw)*eta[j], 0.0);
        };
        for(int j=0; j<ny; ++j)
            for(int i=0; i<nx; ++i)
            {
                std::vector<Vec3> v = {node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)};
                const size_t before = pm.p.size();
                pm.add(v, 0);
                if(pm.p.size() != before + 1) throw std::runtime_error("resistance (Dawson): degenerate free-surface panel");
                if(pm.p.back().n(2) > 0.0)
                {
                    pm.p.pop_back();
                    std::reverse(v.begin(), v.end());
                    pm.add(v, 0);
                }
            }
        fs = pm.p;
    }
    const int nF = (int)fs.size(), N = nH + nF;
    r.n_hull = nH;
    r.n_fs = nF;
    const double f = -1.0/(4.0*M_PI);
    // of both solvers: the double-body speed at the free-surface points, the solution, phi_l = t . grad phi there and the
    // velocity of the solution's sources at the hull centroids
    std::vector<double> Pl(nF);
    Eigen::VectorXd sol, tlv(nF);
    Eigen::MatrixXd vh(nH, 3);
    double tas = 0.0, tsol = 0.0;
    if(o.solver == 1)
    {
        // iterative: the velocity of the unit sources as hierarchical matrices: of the free-surface sources at the hull
        // (the hull's own: hh), and of all sources (hull, then free surface) at the free-surface points
        std::vector<Vec3> cH(nH), cF(nF), cA(N);
        std::vector<double> zF(nF), zA(N);
        for(int i=0; i<nH; ++i) {cH[i] = hull[i].c; cA[i] = hull[i].c; zA[i] = hull[i].size;}
        for(int k=0; k<nF; ++k) {cF[k] = fs[k].c; zF[k] = fs[k].size; cA[nH + k] = fs[k].c; zA[nH + k] = fs[k].size;}
        const hmatrix HHF(cH, cF, zF, 3, [&](int i, int j, double *k)
        {
            const Vec3 v = f*grad_images(o, fs[j], hull[i].c, false, false);
            k[0] = v(0); k[1] = v(1); k[2] = v(2);
        }, hm_options(o));
        const hmatrix HF(cF, cA, zA, 3, [&](int i, int j, double *k)
        {
            const Vec3 v = j < nH ? Vec3(f*grad_images(o, hull[j], fs[i].c, false, true)) : Vec3(f*grad_images(o, fs[j - nH], fs[i].c, j - nH == i, false));
            k[0] = v(0); k[1] = v(1); k[2] = v(2);
        }, hm_options(o));
        const std::vector<int> c01 = {0, 1}, c012 = {0, 1, 2};
        std::vector<Eigen::MatrixXd> w;
        Eigen::VectorXd tx(nF), ty(nF);
        {
            Eigen::VectorXd s0 = Eigen::VectorXd::Zero(N);
            s0.head(nH) = sdb;
            HF.apply(c01, s0, w);
            for(int k=0; k<nF; ++k)
            {
                const double vx = U*(-1.0 + w[0](k)), vy = U*w[1](k);
                const double vl = std::sqrt(vx*vx + vy*vy);
                if(vl < 1.0e-6*U) throw std::runtime_error("resistance (Dawson): stagnation point on the free-surface grid");
                Pl[k] = vl;
                tx(k) = vx/vl; ty(k) = vy/vl;
            }
        }
        // the rows of the free surface: g phi_z + B T with T = t . grad of the unknowns and the sparse B of the upwind
        // difference d/dl (Phi_l^2 .), as the dense assembly below
        std::vector<Eigen::Triplet<double>> bt;
        Eigen::VectorXd b = Eigen::VectorXd::Zero(N);
        for(int j=0; j<ny; ++j)
        {
            std::vector<double> s(nx, 0.0);
            for(int i=1; i<nx; ++i) s[i] = s[i-1] + (fs[j*nx + i].c - fs[j*nx + i - 1].c).norm();
            const double ds0 = s[1] - s[0];
            for(int i=0; i<nx; ++i)
            {
                double t[8], wt[8];
                for(int m=0; m<np; ++m) t[m] = i - m >= 0 ? s[i - m] : (i - m)*ds0;
                fd_weights(t, np, wt);
                const int k = j*nx + i;
                double rhs = 0.0;
                for(int m=0; m<np; ++m)
                {
                    const int km = i - m >= 0 ? k - m : j*nx;
                    rhs += wt[m]*std::pow(Pl[km], 3);
                    if(i - m >= 0) bt.push_back({k, k - m, wt[m]*Pl[k - m]*Pl[k - m]});
                }
                b(nH + k) = -rhs/3.0;
            }
        }
        Eigen::SparseMatrix<double> Bfs(nF, nF);
        Bfs.setFromTriplets(bt.begin(), bt.end());
        // the near field (the dense blocks) of the same operator for the preconditioner
        std::vector<Eigen::Triplet<double>> mt, tt;
        hh->near_field([&](int i, int j, const double *k) {mt.push_back({i, j, hull[i].n(0)*k[0] + hull[i].n(1)*k[1] + hull[i].n(2)*k[2]});});
        HHF.near_field([&](int i, int j, const double *k) {mt.push_back({i, nH + j, hull[i].n(0)*k[0] + hull[i].n(1)*k[1] + hull[i].n(2)*k[2]});});
        HF.near_field([&](int i, int j, const double *k) {mt.push_back({nH + i, j, g*k[2]}); tt.push_back({i, j, tx(i)*k[0] + ty(i)*k[1]});});
        Eigen::SparseMatrix<double> TL(nF, N), Mn(N, N);
        TL.setFromTriplets(tt.begin(), tt.end());
        tt.clear();
        const Eigen::SparseMatrix<double> BT = Bfs*TL;
        for(int c=0; c<BT.outerSize(); ++c)
            for(Eigen::SparseMatrix<double>::InnerIterator itr(BT, c); itr; ++itr)
                mt.push_back({nH + (int)itr.row(), (int)itr.col(), itr.value()});
        Mn.setFromTriplets(mt.begin(), mt.end());
        mt.clear();
        tas = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        int its = 0;
        sol = gmres_real([&](const Eigen::VectorXd &x)
        {
            std::vector<Eigen::MatrixXd> a, c, e;
            hh->apply(c012, Eigen::VectorXd(x.head(nH)), a);
            HHF.apply(c012, Eigen::VectorXd(x.tail(nF)), c);
            HF.apply(c012, x, e);
            Eigen::VectorXd y(N);
            for(int i=0; i<nH; ++i)
                y(i) = hull[i].n(0)*(a[0](i) + c[0](i)) + hull[i].n(1)*(a[1](i) + c[1](i)) + hull[i].n(2)*(a[2](i) + c[2](i));
            const Eigen::VectorXd tl = tx.cwiseProduct(e[0].col(0)) + ty.cwiseProduct(e[1].col(0));
            y.tail(nF) = g*e[2].col(0) + Bfs*tl;
            return y;
        }, Mn, b, o, "free surface", its);
        tsol = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() - tas;
        HF.apply(c01, sol, w);
        tlv = tx.cwiseProduct(w[0].col(0)) + ty.cwiseProduct(w[1].col(0));
        std::vector<Eigen::MatrixXd> a, c;
        hh->apply(c012, Eigen::VectorXd(sol.head(nH)), a);
        HHF.apply(c012, Eigen::VectorXd(sol.tail(nF)), c);
        for(int d=0; d<3; ++d) vh.col(d) = a[d].col(0) + c[d].col(0);
        if(o.verbose)
            std::printf("resistance (Dawson): H-matrix stored %.3f (hull rows) %.3f (free surface) of dense, max rank %d; "
                        "preconditioner %ld near entries, GMRES %d iterations\n", HHF.ratio(), HF.ratio(),
                        std::max(HHF.max_rank(), HF.max_rank()), (long)Mn.nonZeros(), its);
    }
    else
    {
    Eigen::MatrixXd A = Eigen::MatrixXd::Zero(N, N);
    Eigen::VectorXd b = Eigen::VectorXd::Zero(N);
    // hull rows: dphi/dn = 0; the velocity of the free-surface sources at the hull kept for the pressure
    Eigen::MatrixXd HFx(nH, nF), HFy(nH, nF), HFz(nH, nF);
#pragma omp parallel for schedule(dynamic, 8)
    for(int i=0; i<nH; ++i)
    {
        const Vec3 &n = hull[i].n;
        A.row(i).head(nH) = n(0)*Hx.row(i) + n(1)*Hy.row(i) + n(2)*Hz.row(i);
        for(int j=0; j<nF; ++j)
        {
            const Vec3 v = f*grad_images(o, fs[j], hull[i].c, false, false);
            HFx(i, j) = v(0); HFy(i, j) = v(1); HFz(i, j) = v(2);
            A(i, nH + j) = n.dot(v);
        }
    }
    // free-surface points: the double-body velocity Phi_l, its direction t, the row t . grad of the unknowns (T), and g phi_z
    Eigen::MatrixXd T(nF, N);
#pragma omp parallel for schedule(dynamic, 4)
    for(int k=0; k<nF; ++k)
    {
        const Vec3 &c = fs[k].c;
        Eigen::VectorXd rx(N), ry(N), rz(N);
        for(int j=0; j<nH; ++j)
        {
            const Vec3 v = f*grad_images(o, hull[j], c, false, true);
            rx(j) = v(0); ry(j) = v(1); rz(j) = v(2);
        }
        for(int j=0; j<nF; ++j)
        {
            const Vec3 v = f*grad_images(o, fs[j], c, j == k, false);
            rx(nH + j) = v(0); ry(nH + j) = v(1); rz(nH + j) = v(2);
        }
        const double vx = U*(-1.0 + rx.head(nH).dot(sdb)), vy = U*ry.head(nH).dot(sdb);
        const double vl = std::sqrt(vx*vx + vy*vy);
        if(vl < 1.0e-6*U) throw std::runtime_error("resistance (Dawson): stagnation point on the free-surface grid");
        Pl[k] = vl;
        T.row(k) = (vx/vl)*rx.transpose() + (vy/vl)*ry.transpose();
        A.row(nH + k) = g*rz.transpose();
    }
    // d/dl (Phi_l^2 phi_l) along each grid line by the upwind 4-point difference; no perturbation upstream of the grid
#pragma omp parallel for schedule(static)
    for(int j=0; j<ny; ++j)
    {
        std::vector<double> s(nx, 0.0);
        for(int i=1; i<nx; ++i) s[i] = s[i-1] + (fs[j*nx + i].c - fs[j*nx + i - 1].c).norm();
        const double ds0 = s[1] - s[0];
        for(int i=0; i<nx; ++i)
        {
            double t[8], w[8];
            for(int m=0; m<np; ++m) t[m] = i - m >= 0 ? s[i - m] : (i - m)*ds0;
            fd_weights(t, np, w);
            const int k = j*nx + i;
            double rhs = 0.0;
            for(int m=0; m<np; ++m)
            {
                const int km = i - m >= 0 ? k - m : j*nx;
                rhs += w[m]*std::pow(Pl[km], 3);
                if(i - m >= 0) A.row(nH + k) += (w[m]*Pl[k - m]*Pl[k - m])*T.row(k - m);
            }
            b(nH + k) = -rhs/3.0;
        }
    }
    tas = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    sol = A.partialPivLu().solve(b);
    tsol = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() - tas;
    tlv = T*sol;
    vh.col(0) = Hx*sol.head(nH) + HFx*sol.tail(nF);
    vh.col(1) = Hy*sol.head(nH) + HFy*sol.tail(nF);
    vh.col(2) = Hz*sol.head(nH) + HFz*sol.tail(nF);
    }
    // kept for the steady wave as a base flow (wave_velocity, wave_field)
    fsp = fs;
    sol_w = sol;
    gx = nx; gy = ny; gx0 = x0; gdx = dx; gW = W; geta = eta;
    fs_wv.clear();
    fs_wv3.clear();
    sf.clear();
    hull_wave.resize(nH);
    for(int i=0; i<nH; ++i) hull_wave[i] = Vec3(vh(i, 0), vh(i, 1), vh(i, 2));
    // the elevation on the free-surface grid
    fs_c.resize(nF);
    fs_zeta.resize(nF);
    for(int k=0; k<nF; ++k)
    {
        const double pl = tlv(k);
        fs_c[k] = fs[k].c;
        fs_zeta[k] = (U*U - Pl[k]*Pl[k] - 2.0*Pl[k]*pl)/(2.0*g);
    }
    // hull pressure (both sides: twice the half)
    double Rp = 0.0, Rdb = 0.0, Fz = 0.0, Rlin = 0.0, Fzt = 0.0, My = 0.0, Aw = 0.0, Sx = 0.0, Ixx = 0.0;
    hull_v.resize(nH);
    for(int i=0; i<nH; ++i)
    {
        const Vec3 vdb = U*db_v[i];
        const Vec3 v = vdb + Vec3(vh(i, 0), vh(i, 1), vh(i, 2));
        hull_v[i] = v;
        const double p = 0.5*o.rho*(U*U - v.squaredNorm()), pdb = 0.5*o.rho*(U*U - vdb.squaredNorm());
        const panel &h = hull[i];
        Rp += 2.0*p*h.n(0)*h.area;
        Rlin += 2.0*(-o.rho*vdb.dot(v - vdb))*h.n(0)*h.area;     // p - p_db linearised: -rho grad Phi . grad phi
        Rdb += 2.0*pdb*h.n(0)*h.area;
        Fz -= 2.0*(p - pdb)*h.n(2)*h.area;
        // the whole dynamic force -p n dS and its moment about y; the waterplane from the hull's n_z (area, first and
        // second moment in x)
        Fzt -= 2.0*p*h.n(2)*h.area;
        My -= 2.0*p*(h.c(2)*h.n(0) - h.c(0)*h.n(2))*h.area;
        Aw -= 2.0*h.n(2)*h.area;
        Sx -= 2.0*h.c(0)*h.n(2)*h.area;
        Ixx -= 2.0*h.c(0)*h.c(0)*h.n(2)*h.area;
    }
    // the waterline term: zeta along the first row of the grid (j = 0), interpolated in x
    double Rwl = 0.0;
    for(size_t e=0; e<wl_p.size(); ++e)
    {
        const double xm = wl_mid[e](0);
        // the row's centroids run from large to small x
        int i = 0;
        while(i + 1 < nx && fs[i + 1].c(0) > xm) ++i;
        double z;
        if(i + 1 >= nx || fs[i].c(0) <= xm) z = fs_zeta[i];
        else
        {
            const double fa = (fs[i].c(0) - xm)/(fs[i].c(0) - fs[i + 1].c(0));
            z = (1.0 - fa)*fs_zeta[i] + fa*fs_zeta[i + 1];
        }
        const Vec3 &n = hull[wl_p[e]].n;
        const double nh = std::hypot(n(0), n(1));
        if(nh > 0.0) Rwl += 2.0*0.5*o.rho*g*z*z*(n(0)/nh)*wl_len[e];
    }
    r.dawson_p = Rp - Rdb;
    r.dawson_db = Rdb;
    r.dawson_plin = Rlin;
    r.dawson_wl = Rwl;
    r.dawson_fz = Fz;
    // sinkage s (the origin's rise) and trim theta (about y, > 0 bow down) from rho g [Aw, -Sx; -Sx, Ixx] (s, theta)
    // = (Fz, My): the dynamic pressure of the hull at its fixed position against the change of buoyancy (the hull's
    // own change of the flow with s and theta, and the small rho g V (z_B - z_G) theta, left out)
    r.dawson_fzt = Fzt;
    r.dawson_my = My;
    {
        const double det = Aw*Ixx - Sx*Sx;
        if(det > 0.0)
        {
            r.sinkage = (Ixx*Fzt + Sx*My)/(o.rho*g*det);
            r.trim = -(Sx*Fzt + Aw*My)/(o.rho*g*det)*180.0/M_PI;
        }
    }
    if(o.verbose)
        std::printf("resistance (Dawson): U %.4g m/s, %d hull + %d free-surface panels (half; %d x %d, dx %.3g m), "
                    "assembly %.1f s, solve %.1f s; sinkage %.4g m, trim %.4g deg (bow up +)\n", U, nH, nF, nx, ny, dx, tas, tsol,
                    r.sinkage, r.trim);
}

void dawson_solver::write_hull(const std::string &file, double U) const
{
    if((int)hull_v.size() != nH) throw std::runtime_error("resistance: the hull pressure before a solution");
    std::vector<panel> q = hull;
    for(int i=0; i<nH; ++i) q.push_back(mirrored_y(hull[i]));
    panel_field cp{"cp", 1, {}}, cd{"cp_double_body", 1, {}}, cw{"cp_wave", 1, {}}, ve{"velocity", 3, {}};
    for(int s=1; s>=-1; s-=2)
        for(int i=0; i<nH; ++i)
        {
            const Vec3 &v = hull_v[i];
            const double a = 1.0 - v.squaredNorm()/(U*U), b = 1.0 - db_v[i].squaredNorm();
            cp.v.push_back(a); cd.v.push_back(b); cw.v.push_back(a - b);
            ve.v.insert(ve.v.end(), {v(0), s*v(1), v(2)});
        }
    char t[200];
    std::snprintf(t, sizeof(t), "REEF3D::CORAL Dawson hull pressure, U %.6g m/s, cp = p/(rho/2 U^2) of the dynamic pressure", U);
    write_panel_fields(file, t, q, {cp, cd, cw, ve});
}

std::vector<resistance_result> ship_resistance(const panel_mesh &m, const resistance_options &o)
{
    // running_trim: m with its freeboard; at rest the part below z = 0
    const bool run = o.running_trim && o.dawson;
    if(run || o.nonlinear)
    {
        double zmax = -1e300;
        for(const panel &q : m.p) for(int k=0; k<q.nv; ++k) zmax = std::max(zmax, q.v[k](2));
        if(!(zmax > 1.0e-6*extent(m)))
            throw std::runtime_error(std::string("resistance: ") + (o.nonlinear ? "the nonlinear method" : "running_trim") + " needs the hull above the still water level too (its freeboard)");
    }
    // raven: m with its freeboard (cut at the wave, dawson_solver::set_freeboard) or without (the band, hull_band)
    double zmax = -1e300;
    for(const panel &q : m.p) for(int k=0; k<q.nv; ++k) zmax = std::max(zmax, q.v[k](2));
    const bool fb = !run && o.dawson && o.raven > 0 && zmax > 1.0e-6*extent(m);
    const bool above = run || fb || o.nonlinear;
    const panel_mesh rest = above ? m.below_water() : panel_mesh();
    const panel_mesh &m0 = above ? rest : m;
    if(!(m0.hydrostatics(0).volume > 0.0))
        throw std::runtime_error("resistance: the panels enclose no volume below z = 0 (their normals must point into the water)");
    const hull_waterline w = waterline(m0);
    const double L = o.L > 0.0 ? o.L : w.xb - w.xs;
    std::unique_ptr<dawson_solver> ds;
    if(o.dawson && !run) ds = std::make_unique<dawson_solver>(m0, o);
    if(fb) ds->set_freeboard(m);
    const panel_hydrostatics h0 = run || o.nonlinear ? m0.hydrostatics(0) : panel_hydrostatics();
    const double W = o.g*(o.mass > 0.0 ? o.mass : o.rho*h0.volume);
    const double xg = o.has_cog ? o.cog(0) : h0.cob(0), zg = o.has_cog ? o.cog(2) : 0.0;
    std::unique_ptr<nonlinear_waves> nl;
    if(o.nonlinear) nl = std::make_unique<nonlinear_waves>(m, o, L, W, xg, zg);
    std::vector<resistance_result> res;
    for(size_t i=0; i<o.U.size(); ++i)
    {
        resistance_result r;
        r.U = o.U[i];
        r.L = L;
        r.S = w.S;
        r.Fr = r.U/std::sqrt(o.g*L);
        if(o.michell) r.michell = michell_resistance(m0, r.U, o);
        if(run)
        {
            // s the rise of the origin, th the rotation about y (bow down): one Dawson solution per position
            double s = 0.0, th = 0.0;
            for(int it=0; it<std::max(o.trim_iter, 1); ++it)
            {
                panel_mesh cur = m.below_water(s, th);
                {
                    // what the cut leaves of a panel in the centre plane (a stem, a skeg edge) carries no force
                    const double e = 1.0e-6*std::max(extent(cur), 1.0e-12);
                    cur.p.erase(std::remove_if(cur.p.begin(), cur.p.end(), [&](const panel &q)
                                {return !q.lid && std::fabs(q.c(1)) <= std::max(1.0e-9*q.size, e);}), cur.p.end());
                }
                ds = std::make_unique<dawson_solver>(cur, o);
                ds->solve(r.U, r);
                const panel_hydrostatics h = cur.hydrostatics(0);
                const double B = o.rho*o.g*h.volume, det = h.awp*h.sxx - h.sx*h.sx;
                if(!(det > 0.0)) throw std::runtime_error("resistance: running_trim, the hull has no waterplane");
                r.res_fz = r.dawson_fzt + B - W;
                r.res_my = r.dawson_my - B*h.cob(0) + W*(xg*std::cos(th) + zg*std::sin(th));
                const double dsk = (h.sxx*r.res_fz + h.sx*r.res_my)/(o.rho*o.g*det);
                const double dth = (h.sx*r.res_fz + h.awp*r.res_my)/(o.rho*o.g*det);
                r.iterations = it + 1;
                r.S_run = 0.0;
                for(const panel &q : cur.p) if(!q.lid) r.S_run += q.area;
                if(it == 0)
                {
                    r.sinkage_fixed = dsk;
                    r.trim_fixed = -dth*180.0/M_PI;
                    r.dawson_p_fixed = r.dawson_p;
                    r.dawson_wl_fixed = r.dawson_wl;
                }
                if(o.verbose)
                    std::printf("resistance: running trim, step %d: sinkage %.5g m, trim %.5g deg, Cw %.4e, left %.3g N, %.3g N m\n",
                                it + 1, s, -th*180.0/M_PI, r.cw(r.dawson_p, o.rho), r.res_fz, r.res_my);
                r.converged = std::fabs(dsk) < o.trim_tol*L && std::fabs(dth)*0.5*L < o.trim_tol*L;
                if(r.converged) break;
                if(it + 1 < std::max(o.trim_iter, 1)) {s += dsk; th += dth;}
            }
            r.sinkage = s;
            r.trim = -th*180.0/M_PI;
            if(!r.converged && o.verbose)
                std::printf("resistance: WARNING: running trim not converged in %d solutions at Fr %.3f\n", r.iterations, r.Fr);
        }
        else if(ds)
        {
            ds->solve(r.U, r);
            if(o.raven > 0) ds->solve_nonlinear(r.U, r);
            r.sinkage_fixed = r.sinkage;
            r.trim_fixed = r.trim;
            r.dawson_p_fixed = r.dawson_p;
            r.dawson_wl_fixed = r.dawson_wl;
            r.S_run = r.S;
        }
        if(nl)
        {
            nl->solve(r.U, r);
            if(!o.fs_out.empty())
            {
                char b[24];
                std::snprintf(b, sizeof(b), "_nl_%02d.dat", (int)i);
                std::ofstream out(o.fs_out + b);
                out<<"# nonlinear free surface (half, y >= 0), U = "<<r.U<<" m/s, Fr = "<<r.Fr<<"\n# x y zeta [m]\n";
                for(const Vec3 &c : nl->surface) out<<c(0)<<" "<<c(1)<<" "<<c(2)<<"\n";
                std::snprintf(b, sizeof(b), "_side_%02d.dat", (int)i);
                std::ofstream side(o.fs_out + b);
                side<<"# wave along the side of the hull, U = "<<r.U<<" m/s, Fr = "<<r.Fr<<"\n# x zeta [m]\n";
                for(const auto &q : nl->profile) side<<q.first<<" "<<q.second<<"\n";
            }
        }
        if(ds && !o.fs_out.empty())
        {
            char b[16];
            std::snprintf(b, sizeof(b), "_%02d.dat", (int)i);
            std::ofstream out(o.fs_out + b);
            out<<"# Dawson free surface (half, y >= 0), U = "<<r.U<<" m/s, Fr = "<<r.Fr<<"\n# x y zeta [m]\n";
            for(size_t k=0; k<ds->fs_c.size(); ++k)
                out<<ds->fs_c[k](0)<<" "<<ds->fs_c[k](1)<<" "<<ds->fs_zeta[k]<<"\n";
        }
        if(ds && !o.hp_out.empty())
        {
            char b[16];
            std::snprintf(b, sizeof(b), "_%02d.vtk", (int)i);
            ds->write_hull(o.hp_out + b, r.U);
        }
        if(o.verbose && o.raven > 0)
            std::printf("resistance: Fr %.3f  nonlinear: Cw %.4e (pressure on the hull up to the wave), %d steps, %s\n", r.Fr,
                        r.cw(r.raven_R, o.rho), r.raven_steps, r.raven_converged ? "converged" : "NOT converged");
        if(o.verbose)
            std::printf("resistance: Fr %.3f  Cw Michell %.4e  Dawson %.4e (+ waterline term %.4e)\n", r.Fr,
                        o.michell ? r.cw(r.michell, o.rho) : 0.0, o.dawson ? r.cw(r.dawson_p, o.rho) : 0.0,
                        o.dawson ? r.cw(r.dawson_wl, o.rho) : 0.0);
        if(o.verbose && nl) std::printf("resistance: Fr %.3f  Cw nonlinear %.4e%s\n", r.Fr, r.cw(r.nl_R, o.rho), r.nl_converged ? "" : " (NOT converged)");
        res.push_back(r);
    }
    return res;
}

void write_resistance(const std::string &file, const std::vector<resistance_result> &r, const resistance_options &o)
{
    std::ofstream out(file);
    if(!out) throw std::runtime_error("resistance: cannot write " + file);
    if(!r.empty())
    {
        out<<"# CORAL wave resistance, L = "<<r[0].L<<" m, wetted surface S = "<<r[0].S<<" m^2, rho = "<<o.rho
           <<" kg/m^3; Cw = R/(rho/2 U^2 S)";
        if(o.depth > 0.0) out<<"; depth "<<o.depth<<" m";
        if(o.tank > 0.0) out<<"; tank "<<o.tank<<" m wide";
        out<<"\n";
    }
    out<<"# U [m/s], Fr, R_Michell [N], Cw_Michell, R_Dawson [N] (hull pressure up to z = 0, the double-body part "
         "subtracted), Cw_Dawson, R_waterline [N] (rho g/2 oint zeta^2 n_x dl, not in R_Dawson), Cw_waterline, "
         "R_Dawson linearised pressure [N], R_double_body [N] (numerical), Fz_wave [N], Fz [N] (the whole dynamic pressure, > 0 up), "
         "My [N m] (about y through the origin, > 0 bow down), sinkage [m] (< 0 sinks), trim [deg] (> 0 bow up): linear "
         "hydrostatics at the fixed position, or (running_trim) those of the balance with columns 5 - 13 at that position; "
         "solutions of the running trim (0: fixed position), converged (1 / 0), sinkage [m] and trim [deg] estimated at the "
         "fixed position, R_Dawson [N] and R_waterline [N] at the fixed position, wetted surface at the running position [m^2]"
        <<(o.raven > 0 ? "; nonlinear: steps, converged (1 / 0), the last change of the elevation [m], R [N] (pressure, "
                         "hydrostatic and dynamic, on the hull up to the wave), Cw, Fz [N] (dynamic), the largest |zeta| at "
                         "the hull [m]" : "");
    if(o.nonlinear)
        out<<"; nonlinear method: R [N], Cw, sinkage [m], trim [deg], wetted surface up to the wave [m^2], iterations, converged (1 / 0), "
             "residuals (kinematic over U, dynamic over the stagnation pressure)";
    out<<"\n";
    for(const resistance_result &q : r)
    {
        char b[512];
        std::snprintf(b, sizeof(b), "%.6g %.6g %.8e %.8e %.8e %.8e %.8e %.8e %.8e %.8e %.8e %.8e %.8e %.8e %.8e %d %d %.8e %.8e %.8e %.8e %.8e",
                      q.U, q.Fr, q.michell,
                      q.cw(q.michell, o.rho), q.dawson_p, q.cw(q.dawson_p, o.rho), q.dawson_wl, q.cw(q.dawson_wl, o.rho),
                      q.dawson_plin, q.dawson_db, q.dawson_fz, q.dawson_fzt, q.dawson_my, q.sinkage, q.trim,
                      o.running_trim ? q.iterations : 0, q.converged ? 1 : 0, q.sinkage_fixed, q.trim_fixed, q.dawson_p_fixed,
                      q.dawson_wl_fixed, q.S_run);
        out<<b;
        if(o.raven > 0)
        {
            std::snprintf(b, sizeof(b), " %d %d %.8e %.8e %.8e %.8e %.8e", q.raven_steps, q.raven_converged ? 1 : 0, q.raven_eta, q.raven_R,
                          q.cw(q.raven_R, o.rho), q.raven_fz, q.raven_zwl);
            out<<b;
        }
        if(o.nonlinear)
        {
            std::snprintf(b, sizeof(b), " %.8e %.8e %.8e %.8e %.8e %d %d %.3e %.3e", q.nl_R, q.cw(q.nl_R, o.rho), q.nl_sinkage, q.nl_trim, q.nl_S,
                          q.nl_iterations, q.nl_converged ? 1 : 0, q.nl_kin, q.nl_dyn);
            out<<b;
        }
        out<<"\n";
    }
}
}
