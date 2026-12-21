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
#include"coral/panel/coral_panel_hmatrix.h"
#include<Eigen/Sparse>
#include<algorithm>
#include<chrono>
#include<cmath>
#include<complex>
#include<cstdio>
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

    // the gradient of int dS/r of panel q at x with its image about y = 0 (and about z = 0 with zimage): the image's field
    // at x is the panel's at the mirrored point with the mirrored component of the gradient turned
    Vec3 grad_images(const panel &q, const Vec3 &x, bool self, bool zimage)
    {
        double s;
        Vec3 g, tot;
        rankine_panel(q, x, self, s, g);
        tot = g;
        rankine_panel(q, Vec3(x(0), -x(1), x(2)), false, s, g);
        tot += Vec3(g(0), -g(1), g(2));
        if(zimage)
        {
            rankine_panel(q, Vec3(x(0), x(1), -x(2)), false, s, g);
            tot += Vec3(g(0), g(1), -g(2));
            rankine_panel(q, Vec3(x(0), -x(1), -x(2)), false, s, g);
            tot += Vec3(g(0), -g(1), -g(2));
        }
        return tot;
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
            const Vec3 g = f*grad_images(hull[j], hull[i].c, i == j, true);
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
            const Vec3 g = f*grad_images(hull[j], hull[i].c, i == j, true);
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

Vec3 dawson_solver::wave_velocity(const Vec3 &x) const
{
    if(sol_w.size() != nH + (int)fsp.size()) throw std::runtime_error("resistance (Dawson): the steady wave before a solution");
    const double f = -1.0/(4.0*M_PI);
    Vec3 v = Vec3::Zero();
    for(int j=0; j<nH; ++j) v += f*sol_w(j)*grad_images(hull[j], x, false, true);
    for(size_t j=0; j<fsp.size(); ++j) v += f*sol_w(nH + j)*grad_images(fsp[j], x, false, false);
    return v;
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
        for(int j=0; j<nH; ++j) v += f*sol_w(j)*grad_images(hull[j], c, false, true);
        for(int j=0; j<nF; ++j) v += f*sol_w(nH + j)*grad_images(fsp[j], c, j == k, false);
        fs_wv3[k] = v;
        v(2) = 0.0;
        fs_wv[k] = v;
    }
}

bool dawson_solver::grid_cell(double x, double y, int &i0, int &j0, double &a, double &b, double &s, double &sg) const
{
    const double ya = std::fabs(y);
    sg = y < 0.0 ? -1.0 : 1.0;
    // the column: centroid i at x0 - (i + 1/2) dx
    const double fi = (gx0 - x)/gdx - 0.5;
    if(fi < -0.5) return false;                           // upstream of the grid
    const double yw = wl.half_breadth(x), et = (ya - yw)/std::max(gW - yw, 1e-12);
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

void dawson_solver::solve(double U, resistance_result &r)
{
    const auto t0 = std::chrono::steady_clock::now();
    const double g = o.g, L = r.L;
    const double lam0 = 2.0*M_PI*U*U/g;
    const int np = std::min(8, std::max(2, o.fs_points));   // points of the upwind difference along the grid lines
    double dx = std::min(lam0/o.fs_per_wave, o.fs_dx_max*L);
    const double x0 = wl.xb + o.fs_up*L, x1 = wl.xs - o.fs_down*L;
    const int nx = std::max(4, (int)std::ceil((x0 - x1)/dx));
    dx = (x0 - x1)/nx;
    const double W = o.fs_width*L;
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
            const Vec3 v = f*grad_images(fs[j], hull[i].c, false, false);
            k[0] = v(0); k[1] = v(1); k[2] = v(2);
        }, hm_options(o));
        const hmatrix HF(cF, cA, zA, 3, [&](int i, int j, double *k)
        {
            const Vec3 v = j < nH ? Vec3(f*grad_images(hull[j], fs[i].c, false, true)) : Vec3(f*grad_images(fs[j - nH], fs[i].c, j - nH == i, false));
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
            const Vec3 v = f*grad_images(fs[j], hull[i].c, false, false);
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
            const Vec3 v = f*grad_images(hull[j], c, false, true);
            rx(j) = v(0); ry(j) = v(1); rz(j) = v(2);
        }
        for(int j=0; j<nF; ++j)
        {
            const Vec3 v = f*grad_images(fs[j], c, j == k, false);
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
    if(run)
    {
        double zmax = -1e300;
        for(const panel &q : m.p) for(int k=0; k<q.nv; ++k) zmax = std::max(zmax, q.v[k](2));
        if(!(zmax > 1.0e-6*extent(m)))
            throw std::runtime_error("resistance: running_trim needs the hull above the still water level too (its freeboard)");
    }
    const panel_mesh rest = run ? m.below_water() : panel_mesh();
    const panel_mesh &m0 = run ? rest : m;
    const hull_waterline w = waterline(m0);
    const double L = o.L > 0.0 ? o.L : w.xb - w.xs;
    std::unique_ptr<dawson_solver> ds;
    if(o.dawson && !run) ds = std::make_unique<dawson_solver>(m0, o);
    const panel_hydrostatics h0 = run ? m0.hydrostatics(0) : panel_hydrostatics();
    const double W = o.g*(o.mass > 0.0 ? o.mass : o.rho*h0.volume);
    const double xg = o.has_cog ? o.cog(0) : h0.cob(0), zg = o.has_cog ? o.cog(2) : 0.0;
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
            r.sinkage_fixed = r.sinkage;
            r.trim_fixed = r.trim;
            r.dawson_p_fixed = r.dawson_p;
            r.dawson_wl_fixed = r.dawson_wl;
            r.S_run = r.S;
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
        if(o.verbose)
            std::printf("resistance: Fr %.3f  Cw Michell %.4e  Dawson %.4e (+ waterline term %.4e)\n", r.Fr,
                        o.michell ? r.cw(r.michell, o.rho) : 0.0, o.dawson ? r.cw(r.dawson_p, o.rho) : 0.0,
                        o.dawson ? r.cw(r.dawson_wl, o.rho) : 0.0);
        res.push_back(r);
    }
    return res;
}

void write_resistance(const std::string &file, const std::vector<resistance_result> &r, const resistance_options &o)
{
    std::ofstream out(file);
    if(!out) throw std::runtime_error("resistance: cannot write " + file);
    if(!r.empty())
        out<<"# CORAL wave resistance, L = "<<r[0].L<<" m, wetted surface S = "<<r[0].S<<" m^2, rho = "<<o.rho
           <<" kg/m^3; Cw = R/(rho/2 U^2 S)\n";
    out<<"# U [m/s], Fr, R_Michell [N], Cw_Michell, R_Dawson [N] (hull pressure up to z = 0, the double-body part "
         "subtracted), Cw_Dawson, R_waterline [N] (rho g/2 oint zeta^2 n_x dl, not in R_Dawson), Cw_waterline, "
         "R_Dawson linearised pressure [N], R_double_body [N] (numerical), Fz_wave [N], Fz [N] (the whole dynamic pressure, > 0 up), "
         "My [N m] (about y through the origin, > 0 bow down), sinkage [m] (< 0 sinks), trim [deg] (> 0 bow up): linear "
         "hydrostatics at the fixed position, or (running_trim) those of the balance with columns 5 - 13 at that position; "
         "solutions of the running trim (0: fixed position), converged (1 / 0), sinkage [m] and trim [deg] estimated at the "
         "fixed position, R_Dawson [N] and R_waterline [N] at the fixed position, wetted surface at the running position [m^2]\n";
    for(const resistance_result &q : r)
    {
        char b[512];
        std::snprintf(b, sizeof(b), "%.6g %.6g %.8e %.8e %.8e %.8e %.8e %.8e %.8e %.8e %.8e %.8e %.8e %.8e %.8e %d %d %.8e %.8e %.8e %.8e %.8e\n",
                      q.U, q.Fr, q.michell,
                      q.cw(q.michell, o.rho), q.dawson_p, q.cw(q.dawson_p, o.rho), q.dawson_wl, q.cw(q.dawson_wl, o.rho),
                      q.dawson_plin, q.dawson_db, q.dawson_fz, q.dawson_fzt, q.dawson_my, q.sinkage, q.trim,
                      o.running_trim ? q.iterations : 0, q.converged ? 1 : 0, q.sinkage_fixed, q.trim_fixed, q.dawson_p_fixed,
                      q.dawson_wl_fixed, q.S_run);
        out<<b;
    }
}
}
