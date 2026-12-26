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
// REEF3D::CORAL panel solver: Green functions.
//
// Rankine part: the potential S = int_A dS/r of a flat panel with unit source density and its gradient at a point P,
// exact (Newman 1986, Hess and Smith):
//   S = sum_k p_k L_k - z Omega,    grad S = -sum_k nu_k L_k - Omega n,
//   L_k = ln((r_a + r_b + d_k)/(r_a + r_b - d_k)) the line integral of 1/r along edge k, nu_k its outward normal in the
//   plane, p_k = nu_k.(a_k - P), z = (P - c).n, Omega the signed solid angle (+2 pi just outside on the side of n), from
//   the triangles of the panel (van Oosterom and Strackee); beyond 6 panel sizes the point source A/r.
//
// Free-surface part, infinite depth (Wehausen and Laitone), time factor exp(-i w t), K = w^2/g, field point x, source
// xi, X = K R (R the horizontal distance), Y = -K (z + zeta) >= 0:
//   G = 1/r + 1/r1 + 2 K L(X, Y) + 2 pi i K exp(-Y) J0(X)    (outgoing: 2 pi i K exp(-Y) H0^(1)(X) far away)
//   L = PV int_0^inf exp(-t Y) J0(t X)/(t - 1) dt
//     = -pi/2 exp(-Y) (H0(X) + Y0(X)) - int_0^Y exp(s - Y) (X^2 + s^2)^(-1/2) ds    (Newman 1985; checked to 1e-12)
//   dL/dY = -L - 1/rho, rho = (X^2 + Y^2)^(1/2)
//   dL/dX = -pi/2 exp(-Y) (2/pi - H1(X) - Y1(X)) + X int_0^Y exp(s - Y) (X^2 + s^2)^(-3/2) ds
// The integrals near s = 0 in s = X sinh u, the log and 1/X singularities of Y0, Y1 combined with their counterparts
// analytically; s from 1 on in pieces of length 4 with 16-point Gauss-Legendre (exp(s - Y) < e^-40 left out); H0, H1
// by their integrals (X <= 30) or the asymptotic series of H - Y (X > 30); J and Y Bessel functions by their series
// (x <= 12) or the Hankel asymptotic series (relative accuracy about 1e-12).
// The limits: K -> 0, G = 1/r + 1/r1; K -> infinity, G = 1/r - 1/r1.
//
// Finite depth h (John 1950; Wehausen and Laitone; k0 tanh k0 h = K, k_n tan k_n h = -K):
//   G = 1/r + 1/r2 + 2 PV int_0^inf (k + K) exp(-k h) cosh k(z + h) cosh k(zeta + h)/(k sinh kh - K cosh kh) J0(kR) dk
//       + 2 pi i C0 cosh k0(z + h) cosh k0(zeta + h) J0(k0 R),     C0 = (k0^2 - K^2)/((k0^2 - K^2) h + K)
//   r2 the distance to the image about the sea bed. With the four exponentials of the cosh products,
//   S = exp(k s) + exp(k (d - 2h)) + exp(-k (d + 2h)) + exp(-k (s + 4h)),  s = z + zeta, d = z - zeta, and
//   rho = (k + K)/(k - K), the integrand is rho S + Rem, Rem = (k + K)^2 exp(-2kh) S/((k - K) E), E = k - K - (k + K) exp(-2kh):
//   rho exp(-k A) gives 1/(R^2 + A^2)^(1/2) + 2 K L(K R, K A) in closed form (the free-surface image, A = -s, and three
//   images A = 2h - d, 2h + d, 4h + s), and Rem decays like exp(-2kh): Gauss-Legendre on [0, 2 max(k0, K) + 20/h] with
//   its two poles (K, k0) subtracted and integrated analytically (K h > 20: on [0, 20/h] without the poles). For R > h/2, John's eigenfunction series instead,
//   2 pi C0 cosh cosh (i J0 - Y0)(k0 R) + 4 sum_n (k_n^2 + K^2)/((k_n^2 + K^2) h - K) cos k_n(z + h) cos k_n(zeta + h) K0(k_n R).
// The wave part of fd_green is G - 1/r - 1/r1 - 1/r2 (the Rankine parts integrated over the panels). The remainder is a
// sum of three functions of two variables each, (R, s) for exp(k s) and exp(-k (s + 4h)), (R, d) for the two others:
// tabulate() puts them on grids (spacing h/60, at most 0.08/k; cubic interpolation) for the many evaluations of a solve.

#ifndef CORAL_PANEL_GREEN_H_
#define CORAL_PANEL_GREEN_H_

#include"coral/core/coral_types.h"
#include"coral/panel/coral_panel_mesh.h"
#include<complex>
#include<vector>

namespace coral
{
    using cplx = std::complex<double>;

    // S = int 1/r dS over panel q at P, and its gradient with respect to P; self: P is the panel's centroid, the
    // normal derivative taken just outside on the side of n (Omega = 2 pi)
    void rankine_panel(const panel &q, const Vec3 &P, bool self, double &S, Vec3 &gS);

    // a unit source between the plane z = 0 and the sea bed z = -h: its images lie at zeta + 2 m h and -zeta + 2 m h. For one of
    // these two rows, u the height of the field point above its image m = 0 (|u| <= h or little more), R >= 0 the horizontal
    // distance: the sum over |m| >= 2 of 1/r_m, r_m^2 = R^2 + (u - 2 m h)^2, and its derivatives with respect to R and u.
    //   alternating false: all of one sign (dphi/dz = 0 on both planes: the double-body flow over a bed; the walls of a tank). The
    //                      sum diverges by a constant: S is that of 1/r_m less that of 1/(2 |m| h) over |m| >= 1
    //   alternating true:  the signs (-1)^m (phi = 0 on z = 0: large frequencies)
    // R <= 1.5 h: m = +-2, +-3 and the rest in solid harmonics of order 2, 4, 6; beyond by Poisson's sum,
    // (1/h) [-ln(R/(4 h)) - gamma + 2 sum K0(n pi R/h) cos(n pi u/h)] and (2/h) sum over odd n of K0(n pi R/(2h)) cos(n pi u/(2h)), less the
    // three nearest images. Within 3e-6 of the direct sums (in units of h)
    void bed_images(double R, double u, double h, bool alternating, double &S, double &SR, double &Su);

    // L(X, Y) of the infinite-depth free-surface Green function and its derivatives (X >= 0, Y >= 0, not both 0):
    // from tables (X <= 60, Y < 30: spacing 0.05 for rho = (X^2 + Y^2)^(1/2) >= 1.5, 0.005 for 0.15 <= rho < 1.5; cubic
    // interpolation, built at the first call),
    // Gauss-Laguerre for Y >= 30 (exp(-Y) terms dropped), otherwise directly; fs_inf_direct always directly
    void fs_inf(double X, double Y, double &L, double &LX, double &LY);
    void fs_inf_direct(double X, double Y, double &L, double &LX, double &LY);

    // the wave part 2 K L + 2 pi i K exp(-Y) J0(X) at x for a unit source at xi, and its gradient with respect to x
    void wave_inf(double K, const Vec3 &x, const Vec3 &xi, cplx &G, Eigen::Vector3cd &gG);

    // finite depth h at K = w^2/g: the wave part G - 1/r - 1/r1 - 1/r2 and its gradient with respect to x
    class fd_green
    {
    public:
        fd_green(double K, double h);
        // gGt (optional): the gradient with respect to xi
        void eval(const Vec3 &x, const Vec3 &xi, cplx &G, Eigen::Vector3cd &gG, Eigen::Vector3cd *gGt=nullptr) const;
        double k0 = 0.0;
        // for tests: force the branch (0 automatic, 1 integral, 2 John's series)
        int branch = 0;
        // the remainder integrals on grids in (R, z + zeta) and (R, z - zeta) (for many evaluations at one frequency),
        // R up to max(h/2, min(rmax, 4 h)); beyond, John's series
        void tabulate(double rmax = 0.0);
    private:
        double K, h, C0f;                  // C0f = k0^2/((k0^2 - K^2) h + K)
        std::vector<double> kn, an;        // evanescent wave numbers and coefficients
        std::vector<double> kq, wq, cq;    // quadrature nodes, weights, (k + K)^2 exp(-2kh)/((k - K) E)
        double B, rK, r0, lK, l0;          // end, residues of cq at K and k0, ln((B - p)/p)
        bool deep = false;
        void remainder(double R, double u, int kind, double out[3]) const;
        struct table2
        {
            double dx = 1.0, dy = 1.0, y0 = 0.0;
            int nx = 0, ny = 0;
            std::vector<double> v;      // 3 values per node
            void eval(double x, double y, double out[3]) const;
        };
        table2 tables[3];
        bool tab = false;
        double rtab = 0.0;                 // the tables' range in R
    };

    // Bessel and Struve functions (also used by the tests)
    double bessel_j0(double x);
    double bessel_j1(double x);
    void bessel_j01(double x, double &j0, double &j1);    // x >= 0
    double bessel_y0(double x);
    double bessel_y1(double x);
    // J_0 .. J_nmax(x) and Y_0 .. Y_nmax(x) of integer order, x >= 0 (Y: x > 0). Our own because Apple's libc++ has no
    // std::cyl_bessel_j / std::cyl_neumann. J: from J_0, J_1 forward while the order is below x, Miller's backward
    // recurrence above (normalised to the forward value); Y: forward from Y_0, Y_1.
    void bessel_jn(int nmax, double x, double *J);
    void bessel_yn(int nmax, double x, double *Y);
    double struve_h0(double x);
    double struve_h1(double x);
    double bessel_k0(double x);
    double bessel_k1(double x);
}

#endif
