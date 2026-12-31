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
// REEF3D::CORAL panel solver (src/coral/panel): special functions, Green functions, panel integrals, meshes, the
// radiation and diffraction solution against Capytaine 3.0 on the same mesh, irregular frequencies with the lid,
// finite depth, the hydro keyword; warped panels at the waterline; mean drift forces (far and near field against the exact solution of a bottom-mounted
// cylinder, the energy balance of a free body), the drift coefficients in the database and in the time domain; the
// steady wave resistance (Michell against a separate evaluation of the Wigley hull, Dawson's double-body flow and wave
// pattern, the resistance keyword).

#include"coral/panel/coral_panel_green.h"
#include"coral/panel/coral_panel_images.h"
#include"coral/panel/coral_panel_mesh.h"
#include"coral/panel/coral_panel_solver.h"
#include"coral/panel/coral_panel_modes.h"
#include"coral/panel/coral_panel_resistance.h"
#include<map>
#include<sstream>
#include"coral/panel/coral_panel_rankine.h"
#include"coral/panel/coral_panel_hmatrix.h"
#include"coral/io/coral_input.h"
#include"coral/hydro/coral_hydro_load.h"
#include"coral/hydro/coral_waves.h"
#include"coral/hydro/coral_roll_damping.h"
#include<cmath>
#include<complex>
#include<algorithm>
#include<cstdio>
#include<fstream>
#include<functional>
#include<iostream>
#include<string>
#include<vector>
#include<unistd.h>

using namespace coral;

static int nfail = 0;
static void check(bool ok, const std::string &what)
{
    std::cout<<(ok ? "  PASS  " : "  FAIL  ")<<what<<std::endl;
    if(!ok) ++nfail;
}
static std::string fmt(const char *f, double a, double b=0.0, double c=0.0, double d=0.0)
{
    char s[320];
    std::snprintf(s, sizeof(s), f, a, b, c, d);
    return s;
}
static double rel(double a, double b) {return std::fabs(a - b)/std::max(1.0, std::fabs(b));}

// Bessel, Struve, modified Bessel against mpmath (20 digits)
static void test_special()
{
    struct ref {double x, j0, y0, y1, h0, h1, k0, k1;};
    const ref r[3] = {
        {0.5, 0.93846980724081290, -0.44451873350670656, -1.4714723926702431, 0.30955591458375472, 0.052173744242341070,
         2.4270690247020166, 9.8538447808706056},
        {7.3, 0.28821694763501440, 0.062773886374037598, -0.28459437186807211, 0.14854668865417282, 0.36342392464508984,
         0.22522731683997458, 0.29388513420850063},
        {25.0, 0.096266783275958116, -0.12724943226800614, -0.098829964783237410, -0.10182482016001510, 0.53880362132692948,
         0.0036910983340425943, 0.0040446134454521642}};
    double e = 0.0;
    for(const ref &q : r)
    {
        e = std::max({e, rel(bessel_j0(q.x), q.j0), rel(bessel_y0(q.x), q.y0), rel(bessel_y1(q.x), q.y1),
                      rel(struve_h0(q.x), q.h0), rel(struve_h1(q.x), q.h1),
                      rel(bessel_k0(q.x/5.0), q.k0), rel(bessel_k1(q.x/5.0), q.k1)});
    }
    check(e < 2e-12, fmt("J0, Y0, Y1, H0, H1, K0, K1 at 0.5, 7.3, 25 (K at x/5) against mpmath: largest error %.1e", e));
    // L(X, Y) of the infinite-depth Green function and dL/dX
    struct lref {double X, Y, L, LX;};
    const lref l[3] = {{0.02, 0.3, 0.22275757088666296, -0.14627338179642207},
                       {2.5, 1.7, -0.64989578233559723, 0.20645539673408324},
                       {40.0, 6.0, -0.025780253542769703, 0.00056498354939094733}};
    double el = 0.0;
    for(const lref &q : l)
    {
        double L, LX, LY;
        fs_inf_direct(q.X, q.Y, L, LX, LY);
        el = std::max({el, rel(L, q.L), rel(LX, q.LX), rel(LY, -q.L - 1.0/std::hypot(q.X, q.Y))});
    }
    check(el < 2e-12, fmt("L, dL/dX, dL/dY of the free-surface Green function against mpmath: largest error %.1e", el));
    // the tables (and Gauss-Laguerre for Y >= 30) against the direct evaluation
    double et = 0.0;
    for(int i = 0; i < 4000; ++i)
    {
        const double X = 70.0*std::pow((i % 97)/96.0, 2.0), Y = 40.0*std::pow((i % 61)/60.0, 2.0) + 0.001*(i % 7);
        if(std::hypot(X, Y) < 0.01) continue;
        double a, b, c, d, e, f;
        fs_inf(X, Y, a, b, c);
        fs_inf_direct(X, Y, d, e, f);
        et = std::max({et, rel(a, d), rel(b, e), rel(c, f)});
    }
    check(et < 2e-6, fmt("L from the tables against the direct evaluation (X 0 .. 70, Y 0 .. 40): %.1e", et));
    // the outgoing wave: 2 K L + 2 pi i K exp(-Y) J0 -> 2 pi i K exp(-Y) H0^(1)(X) far away
    cplx G; Eigen::Vector3cd gG;
    const double K = 0.5;
    wave_inf(K, Vec3(400.0, 0.0, -1.0), Vec3(0.0, 0.0, -1.0), G, gG);
    const double X = K*400.0, eY = std::exp(-K*2.0);
    const cplx H(bessel_j0(X), bessel_y0(X));
    // and the non-wave rest of 2 K L: -2/R (pi/2 (H0 - Y0) -> 1/X, the s-integral -> (1 - e^-Y)/X)
    const cplx far = 2.0*M_PI*K*eY*cplx(0.0, 1.0)*H - 2.0/400.0;
    check(std::abs(G - far) < 1e-4*std::abs(far), fmt("the wave part far away is the outgoing 2 pi i K e^-Y H0(1)(KR) - 2/R: %.1e", std::abs(G - far)/std::abs(far)));
}

// the Bessel functions of integer order (0115; Apple's libc++ has no std::cyl_bessel_j): against mpmath, the Wronskian
static void test_bessel_n()
{
    struct ref {int n; double x, j, y;};
    const ref r[6] = {{3, 0.5, 0.0025637299945872441, -42.059494304723883},
                      {40, 7.3, 2.7440929135097692e-26, -2.9495238908966152e+23},
                      {5, 25.0, -0.066007995398422993, -0.14705799311372266},
                      {120, 100.0, 1.1476221795664936e-5, -418.56823639227737},
                      {60, 300.0, -0.04084340882273173, -0.02230776680334423},
                      {300, 250.0, 2.6464484999761609e-11, -72541998.243101341}};
    double e = 0.0;
    for(const ref &q : r)
    {
        std::vector<double> J(q.n + 1), Y(q.n + 1);
        bessel_jn(q.n, q.x, J.data());
        bessel_yn(q.n, q.x, Y.data());
        e = std::max({e, rel(J[q.n], q.j), rel(Y[q.n], q.y)});
    }
    // J_(n+1) Y_n - J_n Y_(n+1) = 2/(pi x)
    double ew = 0.0;
    for(double x : {0.3, 4.0, 37.0, 180.0})
    {
        const int N = 150;
        std::vector<double> J(N + 1), Y(N + 1);
        bessel_jn(N, x, J.data());
        bessel_yn(N, x, Y.data());
        for(int n = 0; n < N; ++n)
        {
            if(!std::isfinite(Y[n + 1]) || std::fabs(Y[n + 1]) > 1e250) break;
            ew = std::max(ew, std::fabs((J[n + 1]*Y[n] - J[n]*Y[n + 1])*M_PI*x/2.0 - 1.0));
        }
    }
    check(e < 1e-11 && ew < 1e-11, fmt("J_n, Y_n of integer order (n 3 .. 300, x 0.5 .. 300) against mpmath: %.1e; Wronskian (n < 150): %.1e", e, ew));
}

// the Rankine panel integral against a subdivided midpoint sum, the solid angle, the self panel
static void test_rankine()
{
    panel_mesh m;
    m.add({Vec3(0, 0, -1), Vec3(1.2, 0.1, -1), Vec3(1.0, 0.9, -1), Vec3(-0.1, 0.8, -1)}, 0);
    const panel &q = m.p[0];
    auto brute = [&q](const Vec3 &P, double &S, Vec3 &g)
    {
        const int n = 600;
        S = 0.0; g.setZero();
        for(int t = 1; t + 1 < q.nv; ++t)
        {
            const Vec3 a = q.v[0], b = q.v[t], c = q.v[t+1];
            const double A = 0.5*(b - a).cross(c - a).norm()/(double(n)*n);
            for(int i = 0; i < n; ++i)
                for(int j = 0; j < n - i; ++j)
                    for(int up = 0; up < (j < n - i - 1 ? 2 : 1); ++up)
                    {
                        const double u = up ? (i + 2.0/3.0)/n : (i + 1.0/3.0)/n, v = up ? (j + 2.0/3.0)/n : (j + 1.0/3.0)/n;
                        const Vec3 x = a + u*(b - a) + v*(c - a);
                        const Vec3 d = P - x;
                        const double r = d.norm();
                        S += A/r;
                        g -= A*d/(r*r*r);
                    }
        }
    };
    double e = 0.0;
    for(const Vec3 &P : {Vec3(0.4, 0.3, -0.6), Vec3(2.0, -1.0, -1.5), Vec3(0.5, 0.5, -0.95), Vec3(9.0, 3.0, 0.0)})
    {
        double S, Sb; Vec3 g, gb;
        rankine_panel(q, P, false, S, g);
        brute(P, Sb, gb);
        e = std::max(e, std::max(std::fabs(S - Sb)/Sb, (g - gb).norm()/gb.norm()));
    }
    check(e < 5e-3, fmt("int dS/r and its gradient of a quadrilateral against a sum over 0.7 million points (near, far, 0.05 above): %.1e", e));
    double S; Vec3 g;
    rankine_panel(q, q.c, true, S, g);
    check(std::fabs(g.dot(q.n) + 2.0*M_PI) < 1e-12, "self panel: the normal derivative is -2 pi (just outside)");
    rankine_panel(q, q.c + 1e-7*q.n, false, S, g);
    check(std::fabs(g.dot(q.n) + 2.0*M_PI) < 1e-5, "the solid angle just above the centroid is 2 pi");
}

// finite depth: the two evaluations agree, the boundary conditions hold
static void test_finite_depth()
{
    const double h = 10.0, w = 1.2, K = w*w/9.81;
    fd_green g(K, h);
    double e = 0.0;
    for(double R : {5.5, 8.0})
        for(double z : {-0.3, -6.0})
        {
            cplx G1, G2; Eigen::Vector3cd g1, g2;
            g.branch = 1; g.eval(Vec3(R, 0.0, z), Vec3(0.0, 0.0, -4.0), G1, g1);
            g.branch = 2; g.eval(Vec3(R, 0.0, z), Vec3(0.0, 0.0, -4.0), G2, g2);
            e = std::max(e, std::abs(G1 - G2) + (g1 - g2).norm());
        }
    g.branch = 0;
    check(e < 2e-7, fmt("finite depth: the wave-number integral and John's series agree (R = 0.55h, 0.8h): %.1e", e));
    // tabulated remainder against the direct integral
    fd_green gt(K, h);
    gt.tabulate();
    double ft = 0.0;
    for(int i = 0; i < 300; ++i)
    {
        const Vec3 x(0.017*h*(i % 29), 0.003*h*(i % 7), -h*((i % 13) + 0.5)/13.0), xi(0.0, 0.0, -h*((i % 11) + 0.3)/11.0);
        cplx G1, G2; Eigen::Vector3cd g1, g2, t1, t2;
        g.eval(x, xi, G1, g1, &t1);
        gt.eval(x, xi, G2, g2, &t2);
        ft = std::max(ft, std::abs(G1 - G2) + (g1 - g2).norm() + (t1 - t2).norm());
    }
    check(ft < 1e-8, fmt("finite depth: tabulated remainder against the integral: %.1e", ft));
    // tables up to R = h (the control surface) against John's series at 0.6 - 1.0 h
    fd_green gl(K, h);
    gl.tabulate(h);
    double fl = 0.0;
    for(int i = 0; i < 100; ++i)
    {
        const Vec3 x(h*(0.6 + 0.004*i), 0.0, -h*((i % 13) + 0.5)/13.0), xi(0.0, 0.0, -h*((i % 11) + 0.3)/11.0);
        cplx G1, G2; Eigen::Vector3cd g1, g2;
        g.branch = 2; g.eval(x, xi, G1, g1); g.branch = 0;
        gl.eval(x, xi, G2, g2);
        fl = std::max(fl, std::abs(G1 - G2) + (g1 - g2).norm());
    }
    check(fl < 1e-7, fmt("finite depth: tables up to R = h against John's series (R 0.6 - 1.0 h): %.1e", fl));
    check(std::fabs(g.k0*std::tanh(g.k0*h) - K) < 1e-14, "k0 tanh k0 h = K");
    // full G = wave part + 1/r + 1/r1 + 1/r2: the free-surface and bed conditions
    auto full = [&](const Vec3 &x, const Vec3 &xi, Eigen::Vector3cd &gr)
    {
        cplx G; g.eval(x, xi, G, gr);
        const double R2 = std::pow(x(0) - xi(0), 2) + std::pow(x(1) - xi(1), 2);
        const double d = x(2) - xi(2), s = x(2) + xi(2), b = s + 2.0*h;
        const double r = std::sqrt(R2 + d*d), r1 = std::sqrt(R2 + s*s), r2 = std::sqrt(R2 + b*b);
        gr(2) += -d/(r*r*r) - s/(r1*r1*r1) - b/(r2*r2*r2);
        return G + 1.0/r + 1.0/r1 + 1.0/r2;
    };
    Eigen::Vector3cd gs, gb;
    const Vec3 xi(0.3, 0.0, -4.0);
    const cplx Gs = full(Vec3(3.0, 1.0, 0.0), xi, gs);
    full(Vec3(3.0, 1.0, -h), xi, gb);
    check(std::abs(K*Gs - gs(2)) < 1e-8*std::abs(K*Gs) + 1e-9, fmt("free surface: K G - dG/dz = 0 (%.1e)", std::abs(K*Gs - gs(2))));
    check(std::abs(gb(2)) < 1e-9, fmt("sea bed: dG/dz = 0 (%.1e)", std::abs(gb(2))));
}

static void test_mesh()
{
    const panel_mesh b = panel_mesh::box(4.0, 2.0, 1.5, 8, 4, 3);
    const panel_hydrostatics h = b.hydrostatics(0);
    check(std::fabs(h.volume - 12.0) < 1e-12 && std::fabs(h.cob(2) + 0.75) < 1e-12 && std::fabs(h.awp - 8.0) < 1e-12
          && std::fabs(h.sxx - 2.0*64.0/12.0) < 1e-12 && std::fabs(h.syy - 4.0*8.0/12.0) < 1e-12 && b.size() == 8*4 + 2*(8*3) + 2*(4*3),
          "box 4 x 2 x 1.5: volume, centre of buoyancy, waterplane area and moments exact, 104 panels");
    // GDF with a symmetry plane, the same box from one half
    const std::string f = "coral_panel_test_box.gdf";
    {
        std::ofstream o(f);
        o<<"half box\n1.0 9.81\n0 1\n2\n";
        // the bottom (half, y >= 0) and the side y = 1, counter-clockwise seen from the fluid
        o<<"-2 0 -1.5  -2 1 -1.5  2 1 -1.5  2 0 -1.5\n";
        o<<"-2 1 -1.5  -2 1 0  2 1 0  2 1 -1.5\n";
    }
    const panel_mesh g = panel_mesh::read_gdf(f);
    std::remove(f.c_str());
    const panel_hydrostatics hg = g.hydrostatics(0);
    check(g.size() == 4 && std::fabs(g.p[0].n(2) + 1.0) < 1e-12 && std::fabs(g.p[1].n(1) - 1.0) < 1e-12 && std::fabs(g.p[3].n(1) + 1.0) < 1e-12,
          "GDF: ISY mirrors the panels (normals out of the body)");
    check(std::fabs(hg.awp - 8.0) < 1e-12 && std::fabs(hg.volume - 12.0) < 1e-12, "GDF half box (ends open): waterplane 8 and volume 12 from bottom and sides");
    // lid
    panel_mesh c = panel_mesh::cylinder(1.0, 1.0, 32, 8, 6, true);
    const int nl = c.add_lid();
    double al = 0.0;
    for(const panel &q : c.p) if(q.lid) al += q.area;
    check(nl > 50 && al > 0.85*M_PI && al < M_PI && c.hydrostatics(0).awp == panel_mesh::cylinder(1.0, 1.0, 32, 8, 6, true).hydrostatics(0).awp,
          fmt("lid of a cylinder: %.0f panels, %.3f of the waterplane, hydrostatics without the lid", nl, al/M_PI));
}

// the floating hemisphere (R 1, 24 x 8 panels) against Capytaine 3.0 on the same mesh
static void test_hemisphere()
{
    const panel_mesh m = panel_mesh::sphere(1.0, 0.0, 24, 8);
    panel_options o; o.rho = 1000.0; o.g = 9.81; o.verbose = false;
    o.w = {1.0, 2.0};
    o.beta = {0.0};
    panel_solver s(m, o);
    const hydro_db db = s.solve();
    // Capytaine: A11, B11, A33, B33, X1, X3 (conjugated to exp(i w t))
    const double cap[2][6] = {{1156.24335, 2.55721, 1837.46582, 389.31538, 0.0, 0.0}, {1368.25621, 259.53881, 1367.43089, 1433.04132, 0.0, 0.0}};
    const cplx X1c(370.4546, 10821.6159), X3c(17832.5026, 2951.6831), X3a(26643.9327, 390.3937);
    double e = 0.0;
    for(int k = 0; k < 2; ++k)
    {
        e = std::max({e, std::fabs(db.A[k](0,0) - cap[k][0])/cap[k][0], std::fabs(db.A[k](2,2) - cap[k][2])/cap[k][2],
                      std::fabs(db.B[k](2,2) - cap[k][3])/cap[k][3]});
    }
    e = std::max(e, std::fabs(db.B[1](0,0) - cap[1][1])/cap[1][1]);
    const double ex = std::max({std::abs(db.X[1][0](0) - X1c)/std::abs(X1c), std::abs(db.X[1][0](2) - X3c)/std::abs(X3c),
                                std::abs(db.X[0][0](2) - X3a)/std::abs(X3a)});
    check(e < 1e-3, fmt("hemisphere A11, B11, A33, B33 at w 1 and 2 rad/s against Capytaine: largest difference %.1e", e));
    check(ex < 1e-3, fmt("excitation X1, X3 (amplitude and phase) against Capytaine: %.1e", ex));
    check(std::fabs(db.A[1](0,4) - db.A[1](4,0)) < 2e-4*std::fabs(db.A[1](0,4)) && std::fabs(db.B[1](0,4) - db.B[1](4,0)) < 3e-3*std::fabs(db.B[1](0,4)),
          fmt("A and B symmetric (surge-pitch) within the discretisation: A15 %.4f, A51 %.4f", db.A[1](0,4), db.A[1](4,0)));
    const double V = db.body[0].volume, C33 = db.C(2,2);
    check(std::fabs(C33 - 1000.0*9.81*m.hydrostatics(0).awp) < 1e-9*C33 && std::fabs(db.body[0].cob(2) + 3.0/8.0) < 0.01 && std::fabs(V - 2.0*M_PI/3.0) < 0.03*V,
          fmt("hydrostatics: C33 = rho g Awp, cob -3/8 R (%.4f), volume %.4f (polyhedron)", db.body[0].cob(2), V));
    check(db.has_ainf && db.Ainf(2,2) > 0.0 && db.Ainf(0,0) > 0.0, "A_inf");
    // the same without using the symmetry about y = 0 (heading 30 deg, finite depth too)
    panel_options o2 = o; o2.beta = {M_PI/6.0}; o2.depth = 4.0; o2.w = {1.5};
    panel_solver sa(m, o2);
    const hydro_db da = sa.solve();
    o2.symmetry = false;
    panel_solver sb(m, o2);
    const hydro_db dbb = sb.solve();
    const double es = std::max({(da.A[0] - dbb.A[0]).norm()/dbb.A[0].norm(), (da.B[0] - dbb.B[0]).norm()/dbb.B[0].norm(),
                                (da.X[0][0] - dbb.X[0][0]).norm()/dbb.X[0][0].norm(), (da.Ainf - dbb.Ainf).norm()/dbb.Ainf.norm()});
    check(es < 1e-10, fmt("symmetry about y = 0: the half solve equals the full one (A, B, X at 30 deg, A_inf; h 4 m): %.1e", es));
}

// irregular frequencies: a cylinder R 1, draft 1 (first at about 4.88 rad/s); with the lid B33 is smooth and positive
static void test_lid()
{
    panel_mesh m = panel_mesh::cylinder(1.0, 1.0, 32, 8, 6, true);
    panel_options o; o.rho = 1000.0; o.g = 9.81; o.verbose = false; o.ainf = false;
    o.w = {4.5, 4.75, 5.0, 5.25};
    panel_solver s0(m, o);
    const hydro_db d0 = s0.solve();
    m.add_lid();
    panel_solver s1(m, o);
    const hydro_db d1 = s1.solve();
    // second difference of B33 over the four frequencies
    auto curv = [](const hydro_db &d){return std::fabs(d.B[0](2,2) - 2.0*d.B[1](2,2) + d.B[2](2,2)) + std::fabs(d.B[1](2,2) - 2.0*d.B[2](2,2) + d.B[3](2,2));};
    check(curv(d1) < 0.3*curv(d0), fmt("lid: B33 near the irregular frequency smooth (second differences %.1f, without the lid %.1f)", curv(d1), curv(d0)));
    check(std::fabs(d1.A[0](0,0) - d0.A[0](0,0)) < 0.02*d0.A[0](0,0), "lid: A11 at 4.5 rad/s unchanged within 2 %");
    // w -> infinity (phi = 0 on z = 0): the lid has nothing to do there, A_inf is that without it. A counter 0.02 deep over the
    // lid 0.013 below the surface, as at the stern of a ship; the dense and the iterative solution, deep and shallow water
    panel_mesh h = panel_mesh::cylinder(1.0, 0.02, 48, 1, 8, true), hl = h;
    hl.add_lid();
    double e = 0.0;
    for(int k = 0; k < 4; ++k)
    {
        panel_options q; q.rho = 1000.0; q.g = 9.81; q.verbose = false; q.w = {3.0}; q.aca_leaf = 16;
        q.solver = k % 2; q.depth = k < 2 ? -1.0 : 1.5;
        panel_solver a(h, q), b(hl, q);
        const MatX A = a.solve().Ainf, B = b.solve().Ainf;
        e = std::max(e, (A - B).norm()/A.norm());
    }
    check(e < 1.0e-7, fmt("lid: A_inf is that without it (thin counter; dense and iterative, deep and 1.5 m): %.1e", e));
}

// finite depth: a cylinder R 1, draft 1 in h 3 against the eigenfunction solution (Yeung 1981: A33 2633.5, B33 399.2 at
// 0.5 rad/s); at large depth the deep-water result
static void test_finite_depth_solver()
{
    const panel_mesh m = panel_mesh::cylinder(1.0, 1.0, 16, 4, 3, true);
    panel_options o; o.rho = 1000.0; o.g = 9.81; o.verbose = false; o.ainf = false;
    o.w = {0.5, 2.0};
    o.depth = 3.0;
    panel_solver s(m, o);
    const hydro_db d = s.solve();
    check(std::fabs(d.A[0](2,2) - 2633.5)/2633.5 < 0.05 && std::fabs(d.B[0](2,2) - 399.2)/399.2 < 0.1,
          fmt("h 3, 16 sides: A33 %.1f, B33 %.1f against 2633.5, 399.2 (Yeung; polygon of 16 sides)", d.A[0](2,2), d.B[0](2,2)));
    o.depth = 200.0;
    panel_solver s2(m, o);
    const hydro_db d2 = s2.solve();
    o.depth = -1.0;
    panel_solver s3(m, o);
    const hydro_db d3 = s3.solve();
    const double e = std::max(std::fabs(d2.A[1](2,2) - d3.A[1](2,2))/d3.A[1](2,2), std::fabs(d2.B[1](2,2) - d3.B[1](2,2))/d3.B[1](2,2));
    check(e < 1e-4, fmt("h 200 at 2 rad/s equals infinite depth: %.1e", e));
}

// the hydro keyword: a sphere floating at its centre, the database saved and read back
static void test_keyword()
{
    const std::string db = "coral_panel_test.db";
    coral_case c;
    c.read_string("gravity 0 0 -9.81\nrho 1000\ntime dt 0.01 end 0.1\n"
                  "body buoy mass 2146.8 inertia 500 500 500 cog 0 0 0\n"
                  "hydro bem panel sphere 1.0 16 6 bodies buoy frequencies 0.5 3.0 6 headings 0 90 lid save " + db + "\n");
    hydro_db d;
    d.read(db);
    std::remove(db.c_str());
    check(d.nbody() == 1 && d.nfreq() == 6 && d.nheading() == 2 && std::fabs(d.w[5] - 3.0) < 1e-12 && std::fabs(d.beta[1] - M_PI/2) < 1e-6,
          "hydro ... panel sphere: one body, 6 frequencies 0.5 .. 3, headings 0 and 90 deg");
    check(d.body[0].name == "buoy" && d.body[0].volume > 1.9 && std::abs(d.X[2][1](1)) > 0.0 && std::abs(d.X[2][1](0)) < 1e-2*std::abs(d.X[2][1](1)),
          "body name and volume from the mesh; heading 90 deg excites sway, not surge");
    auto err = [](const std::string &l, const char *msg)
    {
        try {coral_case e; e.read_string("body b mass 1 inertia 1 1 1\n" + l + "\n");}
        catch(const std::exception &x) {return std::string(x.what()).find(msg) != std::string::npos;}
        return false;
    };
    check(err("hydro h panel sphere 1 8 4 bodies b", "'frequencies") && err("hydro h panel sphere 1 8 4 panel sphere 1 8 4 bodies b frequencies 1 2 2", "more 'panel'")
          && err("hydro h panel sphere 1 8 4 heel 5 bodies b frequencies 1 2 2", "heel: one body") && err("hydro h panel sphere 1 8 4 bodies b frequencies 1 2 2 slow_drift mean", "has no drift") && err("hydro h panel sphere 1 8 4 bodies b frequencies 1 2 2 drift loose", "drift fixed|free"),
          "errors: no frequencies, more meshes than bodies, slow_drift without drift forces, drift mode");
    // drift free with the model's mass properties, and slow_drift newman
    coral_case c2;
    c2.read_string("gravity 0 0 -9.81\nrho 1000\ntime dt 0.01 end 0.1\nwaves regular H 1 T 4\n"
                   "body buoy mass 2000 inertia 600 600 600 cog 0 0 -0.4\n"
                   "hydro bem panel cylinder 1 1 16 4 3 bodies buoy frequencies 1 3 3 lid drift free slow_drift newman save " + db + "\n");
    hydro_db d2;
    d2.read(db);
    std::remove(db.c_str());
    check(d2.has_drift && d2.D[2][0](0) > 0.0, "hydro ... drift free slow_drift newman: drift forces in the database");
    // drift_mass: the motions from these mass properties instead of the body's (the same drift as above)
    coral_case c3;
    c3.read_string("gravity 0 0 -9.81\nrho 1000\ntime dt 0.01 end 0.1\nwaves regular H 1 T 4\n"
                   "body buoy mass 50 inertia 10 10 10 cog 0 0 -0.4\n"
                   "hydro bem panel cylinder 1 1 16 4 3 bodies buoy frequencies 1 3 3 lid drift free drift_mass 1 2000 0 0 -0.4 600 600 600 save " + db + "\n");
    hydro_db d3;
    d3.read(db);
    std::remove(db.c_str());
    double em = 0.0;
    for(int k = 0; k < 3; ++k) em = std::max(em, std::fabs(d3.D[k][0](0) - d2.D[k][0](0))/d2.D[2][0](0));
    check(d3.has_drift && em < 1e-9, fmt("drift_mass: the drift of the system's mass properties, not the body's (%.1e)", em));
}


// a warped panel at the waterline is cut into two triangles: the waterline stays closed for the lid and the waterline integral
static void test_warped_waterline()
{
    panel_mesh w;
    const Vec3 p[8] = {{-2, -1, 0}, {2, -1.2, 0}, {2, 1.2, 0}, {-2, 1, 0}, {-2, -0.6, -1}, {2, -0.2, -1}, {2, 0.2, -1}, {-2, 0.6, -1}};
    for(int i=0; i<4; ++i) w.add({p[i], p[4 + i], p[4 + (i + 1)%4], p[(i + 1)%4]}, 0);
    int edges = 0;
    for(const panel &k : w.p)
        for(int i=0; i<k.nv; ++i)
            if(std::fabs(k.v[i](2)) < 1.0e-9 && std::fabs(k.v[(i + 1)%k.nv](2)) < 1.0e-9) ++edges;
    check(edges == 4 && w.p.size() == 6 && w.add_lid() > 0, fmt("warped panels at the waterline: %.0f edges at z = 0, %.0f panels", (double)edges, (double)w.p.size()));
}

// mean drift on a bottom-mounted cylinder R 1 in h 3 m (diffraction, MacCamy-Fuchs): exact by pressure integration
// (validation 41, mf_drift.py) 47.749, 389.088, 3153.56 N/m^2 at 0.5, 1, 2 rad/s
static void test_drift_fixed()
{
    panel_mesh m = panel_mesh::cylinder(1.0, 3.0, 24, 9, 1, false);
    m.add_lid();
    panel_options o; o.rho = 1000.0; o.g = 9.81; o.verbose = false; o.ainf = false; o.depth = 3.0;
    o.drift = 1; o.drift_method = 2; o.beta = {0.0, 0.6};
    const double ex[3] = {47.749, 389.088, 3153.56}, w[3] = {0.5, 1.0, 2.0};
    double ef = 0.0, en = 0.0, eb = 0.0, ed = 0.0;
    hydro_db last;
    double far0 = 0.0, far1 = 0.0, near2 = 0.0;
    for(int k = 0; k < 3; ++k)
    {
        o.w = {w[k]};
        panel_solver s(m, o);
        last = s.solve();
        far0 = s.drift_far(0,0); far1 = s.drift_far(1,0); near2 = s.drift_near(2,0);
        ef = std::max(ef, std::fabs(s.drift_far(0,0) - ex[k])/ex[k]);
        en = std::max(en, std::fabs(s.drift_near(0,0) - ex[k])/ex[k]);
        eb = std::max(eb, std::fabs(s.energy_balance[0]));
        // heading 0.6 rad: the same force along the heading (axisymmetric)
        ed = std::max(ed, std::hypot(s.drift_far(0,1) - s.drift_far(0,0)*std::cos(0.6), s.drift_far(1,1) - s.drift_far(0,0)*std::sin(0.6))/s.drift_far(0,0));
    }
    check(ef < 0.08 && en < 0.08, fmt("drift, bottom-mounted cylinder in finite depth, 24 sides: far field %.3f, near field %.3f from the exact solution", ef, en));
    check(eb < 2e-2, fmt("far field: the interaction term balances the scattered energy (%.1e)", eb));
    check(ed < 1e-3, fmt("drift along the heading for an axisymmetric body (%.1e)", ed));
    // stored (since coral 99): surge and sway from the far field, heave, roll and pitch from the near field
    check(last.has_drift && last.D[0][0](0) == far0 && last.D[0][0](1) == far1 && last.D[0][0](2) == near2,
          fmt("the far field stored in surge and sway, the near field in heave (surge %.1f, heave %.1f)", last.D[0][0](0), last.D[0][0](2)));
    // round trip through the file
    const std::string f = "coral_panel_test_drift.db";
    last.write(f);
    hydro_db r;
    r.read(f);
    std::remove(f.c_str());
    check(r.has_drift && std::fabs(r.D[0][1](1) - last.D[0][1](1)) < 1e-9*std::fabs(last.D[0][1](1)) && std::fabs(r.drift(2.0, 0.3)(0) - 0.5*(last.D[0][0](0) + last.D[0][1](0))) < 1e-9*last.D[0][0](0),
          "drift in the database file, interpolated between headings");
}

// a free truncated cylinder: the motions change the drift, the far-field energy still balances
static void test_drift_free()
{
    panel_mesh m = panel_mesh::cylinder(1.0, 1.0, 24, 6, 4, true);
    m.add_lid();
    panel_options o; o.rho = 1000.0; o.g = 9.81; o.verbose = false; o.ainf = false;
    o.beta = {0.0}; o.w = {3.0};
    o.drift = 1;
    panel_solver s1(m, o);
    s1.solve();
    o.drift = 2;
    o.mass = {1000.0*m.hydrostatics(0).volume}; o.cog = {Vec3(0.0, 0.0, -0.7)}; o.inertia = {Mat3::Identity()*800.0};
    panel_solver s2(m, o);
    s2.solve();
    check(std::fabs(s2.energy_balance[0]) < 2e-2 && std::abs(s2.rao(2,0)) > 0.5 && std::fabs(s2.drift_far(0,0) - s1.drift_far(0,0)) > 0.1*s1.drift_far(0,0),
          fmt("free body: energy balance %.1e with motions, drift %.1f against %.1f fixed", s2.energy_balance[0], s2.drift_far(0,0), s1.drift_far(0,0)));
    // near field of a free body (smooth, hemisphere), and the rotation of a sphere about its centre: no change of the flow
    panel_mesh h = panel_mesh::sphere(1.0, 0.0, 24, 8);
    h.add_lid();
    panel_options oh; oh.rho = 1000.0; oh.g = 9.81; oh.verbose = false; oh.ainf = false; oh.beta = {0.0}; oh.w = {3.5};
    oh.drift = 2; oh.drift_method = 2;
    oh.mass = {1000.0*h.hydrostatics(0).volume}; oh.cog = {Vec3(0.0, 0.0, -0.6)}; oh.inertia = {Mat3::Identity()*0.4*oh.mass[0]};
    panel_solver s4(h, oh);
    s4.solve();
    const double en = std::fabs(s4.drift_near(0,0) - s4.drift_far(0,0))/s4.drift_far(0,0);
    check(en < 0.08 && std::abs(s4.rao(4,0)) > 0.3, fmt("free hemisphere (surge, heave, pitch free): near field within %.3f of the far field", en));
}

// drift of a body rotating about the centre of a submerged sphere: the flow is that of the fixed sphere; with a mass
// distribution that makes the sphere pitch strongly, both methods keep the fixed sphere's drift (this caught Eigen's
// cross product, which conjugates complex results)
static void test_drift_rotation()
{
    const panel_mesh m = panel_mesh::sphere(1.0, -1.5, 24, 12);
    panel_options o; o.rho = 1000.0; o.g = 9.81; o.verbose = false; o.ainf = false; o.beta = {0.0}; o.w = {2.5};
    o.ref = {Vec3(0.0, 0.0, -1.5)};
    o.drift = 1; o.drift_method = 2;
    panel_solver s0(m, o);
    s0.solve();
    // free in pitch and surge only, centre of gravity below the centre
    o.drift = 2;
    const double V = m.hydrostatics(0).volume;
    o.mass = {1000.0*V}; o.cog = {Vec3(0.0, 0.0, -1.8)}; o.inertia = {Mat3::Identity()*20.0};
    o.c_ext = MatX::Zero(6, 6);
    for(int i : {1, 2, 3, 5}) o.c_ext(i, i) = 1e9;
    panel_solver s1(m, o);
    s1.solve();
    const double ref = std::fabs(s0.drift_far(0,0)) + 1.0;
    check(std::abs(s1.rao(4,0)) > 0.05 && std::fabs(s1.drift_near(0,0) - s1.drift_far(0,0)) < 0.1*std::max(std::fabs(s1.drift_far(0,0)), ref),
          fmt("submerged sphere in surge and pitch: near %.2f, far %.2f N/m^2", s1.drift_near(0,0), s1.drift_far(0,0)));
    // the pressure on a sphere passes through its centre: about the mean centre the moment is x_c x F, its mean
    // 1/2 Re(xi x conj F1) with F1 the first-order fluid force (Newton: M x_g'' + the restraints c_ext xi)
    const std::complex<double> I(0.0, 1.0);
    const Eigen::Vector3cd xi = s1.rao.block<3,1>(0, 0), al = s1.rao.block<3,1>(3, 0);
    const Eigen::Vector3cd rg(0.0, 0.0, -0.3);
    const Eigen::Vector3cd xg = xi + Eigen::Vector3cd(al(1)*rg(2) - al(2)*rg(1), al(2)*rg(0) - al(0)*rg(2), al(0)*rg(1) - al(1)*rg(0));
    Eigen::Vector3cd F1 = -2.5*2.5*o.mass[0]*xg;
    for(int i = 0; i < 3; ++i) F1(i) += o.c_ext(i, i)*xi(i);
    const Eigen::Vector3cd Fc = F1.conjugate();
    const Eigen::Vector3d Me = 0.5*Eigen::Vector3cd(xi(1)*Fc(2) - xi(2)*Fc(1), xi(2)*Fc(0) - xi(0)*Fc(2), xi(0)*Fc(1) - xi(1)*Fc(0)).real();
    const Eigen::Vector3d Mn = s1.drift_near.block<3,1>(3, 0);
    check(std::fabs(Me(1)) > 1.0 && (Mn - Me).norm() < 0.03*std::fabs(Me(1)),
          fmt("submerged sphere: near-field moment about the centre %.2f against 1/2 Re(xi x conj F1) %.2f N m/m^2", Mn(1), Me(1)));
}

// the drift in the time domain: mean of the components, Newman's approximation
static void test_drift_time()
{
    auto db = std::make_shared<hydro_db>();
    db->resize(1, 2, 1);
    db->w = {0.5, 1.5};
    db->beta = {0.0};
    db->body[0].volume = 1.0;
    db->has_drift = true;
    db->D[0][0](0) = 100.0; db->D[1][0](0) = 300.0;
    db->D[0][0](1) = -50.0; db->D[1][0](1) = -50.0;
    model m;
    rigid_body b; b.mass = 1000.0; b.inertia = Vec3(1, 1, 1).asDiagonal();
    m.add_body(b);
    auto waves = std::make_shared<wave_field>(-1.0, 9.81);
    waves->add_component(0.5, 1.0, 0.0, 0.3);
    waves->add_component(0.4, 1.2, 0.0, 1.1);
    hydro_settings st; st.radiation = false; st.excitation = false;
    st.drift = 1;
    hydro_load hm(m, db, std::vector<int>{0}, waves, st);
    st.drift = 2;
    hydro_load hn(m, db, std::vector<int>{0}, waves, st);
    const double D1 = 200.0, D2 = 240.0;
    const double mean = 0.25*D1 + 0.16*D2;
    double s = 0.0, sy = 0.0;
    const int n = 20000;
    const double T = 2.0*M_PI/0.2*10.0;
    for(int i = 0; i < n; ++i) {const VecX F = hn.drift_force(T*i/n); s += F(0); sy += F(1);}
    s /= n; sy /= n;
    const VecX Fm = hm.drift_force(3.0);
    const double t = 7.3;
    const double sp = 0.5*std::sqrt(D1)*std::cos(t + 0.3) + 0.4*std::sqrt(D2)*std::cos(1.2*t + 1.1);
    check(std::fabs(Fm(0) - mean) < 1e-9*mean && std::fabs(Fm(1) + 50.0*0.41) < 1e-9, "mean drift: sum a^2 D(w) (negative D in sway)");
    check(std::fabs(hn.drift_force(t)(0) - 2.0*sp*sp) < 1e-9*mean && std::fabs(s - mean) < 1e-3*mean && std::fabs(sy + 50.0*0.41) < 1e-3*20.5,
          "Newman: 2 (sum a |D|^1/2 cos)^2, its mean the mean drift (also for D < 0)");
}

// the difference-frequency QTF: from the panel solver its diagonal is the near-field mean drift and it is Hermitian;
// the database file keeps it; in the time domain the sum over the pairs of components, qtf_mean with the diagonal
// shifted to D; the wave drift damping by Aranha's formula
static void test_qtf()
{
    panel_mesh m = panel_mesh::cylinder(1.0, 1.0, 24, 6, 4, true);
    m.add_lid();
    panel_options o; o.rho = 1000.0; o.g = 9.81; o.verbose = false; o.ainf = false; o.beta = {0.0}; o.w = {2.0, 2.5, 3.0};
    o.drift = 2; o.drift_method = 1; o.qtf = true;
    o.mass = {1000.0*m.hydrostatics(0).volume}; o.cog = {Vec3(0.0, 0.0, -0.7)}; o.inertia = {Mat3::Identity()*800.0};
    panel_solver s(m, o);
    const hydro_db d = s.solve();
    double ed = 0.0, eh = 0.0, off = 0.0;
    for(int k = 0; k < 3; ++k)
    {
        ed = std::max(ed, std::abs(d.qtf_at(k, k, 0)(0) - d.D[k][0](0))/std::fabs(d.D[2][0](0)));
        for(int l = 0; l < 3; ++l)
        {
            eh = std::max(eh, (d.qtf_at(k, l, 0) - d.qtf_at(l, k, 0).conjugate()).norm());
            if(k != l) off = std::max(off, std::abs(d.qtf_at(k, l, 0)(0)));
        }
    }
    const std::string f = "coral_panel_test_qtf.db";
    d.write(f);
    hydro_db r; r.read(f); std::remove(f.c_str());
    double er = 0.0;
    for(int k = 0; k < 3; ++k) for(int l = 0; l < 3; ++l) er = std::max(er, (r.qtf_at(k, l, 0) - d.qtf_at(k, l, 0)).norm());
    check(d.has_qtf && r.has_qtf && ed < 1e-12 && eh < 1e-12 && off > 0.0 && er < 1e-9*std::fabs(d.D[2][0](0)),
          fmt("QTF: diagonal = near-field mean drift (%.1e), Hermitian, kept in the database file (%.1e)", ed, er));
    // time domain, two components on the frequencies of the QTF
    auto db = std::make_shared<hydro_db>();
    db->resize(1, 2, 1);
    db->w = {1.0, 1.2}; db->beta = {0.0}; db->body[0].volume = 1.0;
    db->has_drift = true; db->D[0][0](0) = 100.0; db->D[1][0](0) = 160.0;
    db->resize_qtf(); db->has_qtf = true;
    const std::complex<double> c(40.0, -30.0);
    db->qtf_at(0, 0, 0)(0) = 90.0; db->qtf_at(1, 1, 0)(0) = 150.0; db->qtf_at(1, 0, 0)(0) = c; db->qtf_at(0, 1, 0)(0) = std::conj(c);
    model mm;
    rigid_body b; b.mass = 1000.0; b.inertia = Vec3(1, 1, 1).asDiagonal();
    mm.add_body(b);
    auto waves = std::make_shared<wave_field>(-1.0, 9.81);
    waves->add_component(0.5, 1.0, 0.0, 0.3);
    waves->add_component(0.4, 1.2, 0.0, 1.1);
    hydro_settings st; st.radiation = false; st.excitation = false; st.drift = 3;
    hydro_load hq(mm, db, std::vector<int>{0}, waves, st);
    st.drift = 4;
    hydro_load hm(mm, db, std::vector<int>{0}, waves, st);
    const double t = 7.3;
    const std::complex<double> A1 = 0.5*std::exp(std::complex<double>(0.0, 0.3)), A2 = 0.4*std::exp(std::complex<double>(0.0, 1.1));
    const std::complex<double> e = std::exp(std::complex<double>(0.0, (1.2 - 1.0)*t));
    const double Fq = 0.25*90.0 + 0.16*150.0 + 2.0*(A2*std::conj(A1)*c*e).real();
    const double Fm = 0.25*100.0 + 0.16*160.0 + 2.0*(A2*std::conj(A1)*(c + 10.0)*e).real();
    check(std::fabs(hq.drift_force(t)(0) - Fq) < 1e-9*Fq && std::fabs(hm.drift_force(t)(0) - Fm) < 1e-9*Fm,
          "slow_drift qtf: sum over the pairs A_k conj(A_l) T exp(i (w_k - w_l) t); qtf_mean: the diagonal shifted to D");
    // wave drift damping, deep water, D = 100 w^2 on a grid: B_xx = a^2 (2 D/cg + k dD/dw) = a^2 600 w^3/g
    auto dd = std::make_shared<hydro_db>();
    dd->resize(1, 5, 1);
    dd->w = {0.6, 0.8, 1.0, 1.2, 1.4}; dd->beta = {0.0}; dd->body[0].volume = 1.0; dd->has_drift = true;
    for(int k = 0; k < 5; ++k) dd->D[k][0](0) = 100.0*dd->w[k]*dd->w[k];
    auto w1 = std::make_shared<wave_field>(-1.0, 9.81);
    w1->add_component(0.5, 1.0, 0.0, 0.0);
    hydro_settings sd; sd.radiation = false; sd.excitation = false; sd.drift_damping = true;
    hydro_load hd(mm, dd, std::vector<int>{0}, w1, sd);
    const double Bx = 0.25*600.0/9.81;
    check(std::fabs(hd.drift_damping_matrix()(0, 0) - Bx) < 1e-9*Bx && hd.drift_damping_matrix().cwiseAbs().sum() - std::fabs(hd.drift_damping_matrix()(0, 0)) < 1e-12,
          fmt("drift damping (Aranha, deep water): B_xx = a^2 (2 D/cg + k dD/dw) = %.3f", hd.drift_damping_matrix()(0, 0)));
}

// control surface: the momentum balance through a cylinder about each body. It does not depend on the radius, agrees
// with the far field for one body, and for two bodies their sum is the far field of the pair; the yaw moment of an
// axisymmetric body about its axis is zero (r x n has no z part on its surface)
static void test_drift_control()
{
    panel_mesh m = panel_mesh::cylinder(1.0, 1.0, 24, 6, 4, true);
    m.add_lid();
    panel_options o; o.rho = 1000.0; o.g = 9.81; o.verbose = false; o.ainf = false; o.beta = {0.0}; o.w = {3.0};
    o.drift = 2; o.drift_method = 4;
    o.mass = {1000.0*m.hydrostatics(0).volume}; o.cog = {Vec3(0.0, 0.0, -0.7)}; o.inertia = {Mat3::Identity()*800.0};
    panel_solver s1(m, o);
    s1.solve();
    o.drift_control = 2.0;
    panel_solver s2(m, o);
    s2.solve();
    const double er = std::fabs(s2.drift_ctrl(0,0) - s1.drift_ctrl(0,0))/s1.drift_ctrl(0,0);
    const double ef = std::fabs(s1.drift_ctrl(0,0) - s1.drift_far(0,0))/s1.drift_far(0,0);
    check(er < 2e-3 && ef < 0.03, fmt("control surface, free cylinder: radius 1.2 against 2.0 %.1e, against the far field %.1e", er, ef));
    // two fixed hemispheres side by side, heading 30 deg, finite depth
    const panel_mesh h = panel_mesh::sphere(1.0, 0.0, 24, 8);
    panel_mesh m2;
    m2.append(h, 0, 1.0, 0.0, Vec3(0.0, 1.6, 0.0));
    m2.append(h, 1, 1.0, 0.0, Vec3(0.5, -1.6, 0.0));
    m2.add_lid();
    panel_options o2; o2.rho = 1000.0; o2.g = 9.81; o2.verbose = false; o2.ainf = false; o2.depth = 6.0;
    o2.beta = {M_PI/6}; o2.w = {2.5}; o2.ref = {Vec3(0.0, 1.6, 0.0), Vec3(0.5, -1.6, 0.0)};
    o2.drift = 1; o2.drift_method = 4;
    panel_solver s3(m2, o2);
    s3.solve();
    const double fx = s3.drift_ctrl(0,0) + s3.drift_ctrl(3,0), fy = s3.drift_ctrl(1,0) + s3.drift_ctrl(4,0);
    const double fn = std::hypot(s3.drift_far(0,0), s3.drift_far(1,0));
    const double e2 = std::hypot(fx - s3.drift_far(0,0), fy - s3.drift_far(1,0))/fn;
    const double ey = std::max(std::fabs(s3.drift_ctrl(2,0)), std::fabs(s3.drift_ctrl(5,0)))/fn;
    check(e2 < 0.03 && std::fabs(s3.drift_ctrl(1,0) - s3.drift_ctrl(4,0)) > 0.05*fn && ey < 0.02,
          fmt("two hemispheres: the sum of the control surfaces against the far field of the pair %.1e; yaw about their axes %.1e of the force", e2, ey));
}

// two barges side by side, 0.6 m apart (each longer than its distance from the other: the fitted control surface): the sum over the
// bodies is the far field's, without and with a damping lid in the gap; outlines that overlap in the plan are refused
static void test_drift_side_by_side()
{
    const panel_mesh a = panel_mesh::box(10.0, 2.0, 0.8, 16, 4, 3), b = panel_mesh::box(7.0, 1.6, 0.6, 12, 4, 3);
    panel_options o; o.rho = 1000.0; o.g = 9.81; o.verbose = false; o.ainf = false; o.depth = 5.0; o.beta = {M_PI/2, 5.0*M_PI/6}; o.w = {2.8};
    o.ref = {Vec3::Zero(), Vec3(0.5, 2.4, 0.0)}; o.drift = 1; o.drift_method = 4;
    o.b_ext = MatX::Zero(12, 12);       // the far field's interaction term itself, not the energy balance
    double e[2] = {0.0, 0.0}, near = 0.0, sway[2] = {0.0, 0.0};
    for(int c = 0; c < 2; ++c)
    {
        panel_mesh m;
        m.append(a, 0);
        m.append(b, 1, 1.0, 0.0, Vec3(0.5, 2.4, 0.0));
        if(c == 1) m.add_gap_lid(-3.0, 4.0, 1.0, 1.6, 0.05, 28, 4);
        panel_solver s(m, o);
        s.solve();
        for(int j = 0; j < 2; ++j)
        {
            const double fx = s.drift_ctrl(0,j) + s.drift_ctrl(3,j), fy = s.drift_ctrl(1,j) + s.drift_ctrl(4,j);
            const double fn = std::hypot(s.drift_far(0,j), s.drift_far(1,j));
            e[c] = std::max(e[c], std::hypot(fx - s.drift_far(0,j), fy - s.drift_far(1,j))/fn);
            if(c == 0) near = std::max(near, std::hypot(s.drift_near(0,j) + s.drift_near(6,j) - s.drift_far(0,j), s.drift_near(1,j) + s.drift_near(7,j) - s.drift_far(1,j))/fn);
        }
        sway[c] = s.drift_ctrl(4,0);
    }
    const double lid = std::fabs(sway[1] - sway[0])/std::fabs(sway[0]);
    check(e[0] < 6e-3 && e[1] < 6e-3 && near > 0.1 && lid > 0.2,
          fmt("two barges side by side: the sum of the fitted control surfaces against the far field %.1e, with a damping lid %.1e", e[0], e[1])
          + fmt(" (pressure integration %.1e; the lid changes the sway of the second by %.2f)", near, lid));
    panel_mesh m;
    m.append(a, 0);
    m.append(b, 1, 1.0, 0.3, Vec3(0.5, 2.2, 0.0));
    bool refused = false;
    try {o.b_ext = MatX(); panel_solver s(m, o); s.solve();}
    catch(const std::exception &x) {refused = std::string(x.what()).find("overlap in the plan") != std::string::npos;}
    check(refused, "control surface: outlines that overlap in the plan refused");
}

// symmetry about x = 0 and y = 0 (quarter solve, four parities) against the full solve; the QTF for pairs of headings
// (Hermitian over the pair, the database file keeps it); the second-order potential's part (Hermitian, zero on the
// diagonal, no sway, roll or yaw for an axisymmetric body in head waves)
static void test_symmetry_qtf2()
{
    panel_mesh m = panel_mesh::cylinder(1.0, 1.0, 32, 8, 6, true);
    m.add_lid();
    double es = 0.0;
    for(double depth : {-1.0, 6.0})
    {
        hydro_db d[2];
        for(int c = 0; c < 2; ++c)
        {
            panel_options o; o.rho = 1000.0; o.g = 9.81; o.verbose = false; o.depth = depth; o.beta = {0.0, 0.5}; o.w = {1.0, 2.5};
            o.ref = {Vec3(0.3, 0.1, 0.0)}; o.symmetry = c > 0; o.symmetry_x = c > 0;
            panel_solver s(m, o);
            d[c] = s.solve();
        }
        for(int k = 0; k < 2; ++k)
        {
            es = std::max(es, (d[1].A[k] - d[0].A[k]).norm()/d[0].A[k].norm() + (d[1].B[k] - d[0].B[k]).norm()/d[0].B[k].norm());
            for(int j = 0; j < 2; ++j) es = std::max(es, (d[1].X[k][j] - d[0].X[k][j]).norm()/d[0].X[k][j].norm());
        }
        es = std::max(es, (d[1].Ainf - d[0].Ainf).norm()/d[0].Ainf.norm());
    }
    check(es < 1e-10, fmt("symmetry about x = 0 and y = 0: the quarter solve equals the full one (A, B, X, A_inf; infinite and finite depth): %.1e", es));
    // QTF for pairs of headings
    panel_mesh hm = panel_mesh::sphere(1.0, 0.0, 24, 8);
    hm.add_lid();
    panel_options o; o.rho = 1000.0; o.g = 9.81; o.verbose = false; o.ainf = false; o.beta = {0.0, M_PI/6}; o.w = {2.0, 2.5};
    o.drift = 2; o.drift_method = 1; o.qtf = true;
    o.mass = {1000.0*hm.hydrostatics(0).volume}; o.cog = {Vec3(0.0, 0.0, -0.3)}; o.inertia = {Mat3::Identity()*0.2*o.mass[0]};
    panel_solver s2(hm, o);
    const hydro_db d2 = s2.solve();
    double eh = 0.0, off = 0.0;
    for(int k = 0; k < 2; ++k) for(int l = 0; l < 2; ++l) for(int a = 0; a < 2; ++a) for(int b = 0; b < 2; ++b)
    {
        eh = std::max(eh, (d2.qtf_at(k, l, a, b) - d2.qtf_at(l, k, b, a).conjugate()).norm());
        if(a != b) off = std::max(off, d2.qtf_at(k, l, a, b).norm());
    }
    const std::string f = "coral_panel_test_qtf2.db";
    d2.write(f);
    hydro_db r; r.read(f); std::remove(f.c_str());
    double er = 0.0;
    for(int k = 0; k < 2; ++k) for(int l = 0; l < 2; ++l) for(int a = 0; a < 2; ++a) for(int b = 0; b < 2; ++b)
        er = std::max(er, (r.qtf_at(k, l, a, b) - d2.qtf_at(k, l, a, b)).norm());
    check(eh < 1e-9*off && off > 0.0 && er < 1e-9*off, fmt("QTF for pairs of headings: Hermitian over the pair, kept in the database file (%.1e)", er/off));
    // the second-order potential's part
    panel_options o3; o3.rho = 1000.0; o3.g = 9.81; o3.verbose = false; o3.ainf = false; o3.beta = {0.0}; o3.w = {1.6, 1.8, 2.0};
    o3.drift = 1; o3.drift_method = 1; o3.qtf = true; o3.qtf_fs_radius = 6.0;
    panel_solver s3(m, o3);
    const hydro_db d3 = s3.solve();
    o3.qtf_potential = true;
    panel_solver s4(m, o3);
    const hydro_db d4 = s4.solve();
    double ed = 0.0, ep = 0.0, ea = 0.0;
    for(int k = 0; k < 3; ++k)
        for(int l = 0; l < 3; ++l)
        {
            const VecXc t = d4.qtf_at(k, l, 0) - d3.qtf_at(k, l, 0);
            if(k == l) ed = std::max(ed, t.norm());
            else ep = std::max(ep, std::abs(t(0)) + std::abs(t(2)) + std::abs(t(4)));
            ea = std::max(ea, std::abs(t(1)) + std::abs(t(3)) + std::abs(t(5)));
            ea = std::max(ea, (d4.qtf_at(k, l, 0) - d4.qtf_at(l, k, 0).conjugate()).norm());
        }
    check(ep > 0.0 && ed < 1e-12*ep && ea < 1e-6*ep,
          fmt("second-order potential: zero on the diagonal, Hermitian, no sway, roll, yaw (%.1e of %.3g)", ea/ep, ep));
}

// the sum-frequency QTF: symmetric, kept in the database file, with the second-order potential no sway, roll or yaw for
// an axisymmetric body in head waves; in the time domain Re sum A_k A_l T+ exp(i (w_k + w_l) t); a current adds the
// wave drift damping's force B U (Aranha: the mean drift in the current)
static void test_sum_current()
{
    panel_mesh m = panel_mesh::cylinder(1.0, 1.0, 32, 8, 6, true);
    m.add_lid();
    panel_options o; o.rho = 1000.0; o.g = 9.81; o.verbose = false; o.ainf = false; o.beta = {0.0}; o.w = {1.6, 1.8, 2.0};
    o.drift = 1; o.drift_method = 1; o.qtf = true; o.qtf_potential = true; o.qtf_sum = 4.0; o.qtf_fs_radius = 6.0;
    panel_solver s(m, o);
    const hydro_db d = s.solve();
    double es = 0.0, sy = 0.0, mx = 0.0;
    for(int k = 0; k < 3; ++k)
        for(int l = 0; l < 3; ++l)
        {
            const VecXc &t = d.qtfs_at(k, l, 0, 0);
            es = std::max(es, (t - d.qtfs_at(l, k, 0, 0)).norm());
            sy = std::max(sy, std::abs(t(1)) + std::abs(t(3)) + std::abs(t(5)));
            mx = std::max(mx, std::abs(t(0)) + std::abs(t(2)));
        }
    const std::string f = "coral_panel_test_qtfs.db";
    d.write(f);
    hydro_db r; r.read(f); std::remove(f.c_str());
    double er = 0.0;
    for(int k = 0; k < 3; ++k) for(int l = 0; l < 3; ++l) er = std::max(er, (r.qtfs_at(k, l, 0, 0) - d.qtfs_at(k, l, 0, 0)).norm());
    check(d.has_qtf_sum && mx > 0.0 && es < 1e-12*mx && sy < 1e-6*mx && er < 1e-9*mx,
          fmt("sum-frequency QTF: symmetric, no sway, roll, yaw (%.1e), kept in the database file (%.1e)", sy/mx, er/mx));
    // time domain: two components on the frequencies of the database
    auto db = std::make_shared<hydro_db>();
    db->resize(1, 2, 1);
    db->w = {1.0, 1.2}; db->beta = {0.0}; db->body[0].volume = 1.0;
    db->has_drift = true; db->D[0][0](0) = 100.0; db->D[1][0](0) = 160.0;
    db->resize_qtf_sum(); db->has_qtf_sum = true;
    const std::complex<double> c(40.0, -30.0), c11(25.0, 5.0), c22(-10.0, 20.0);
    db->qtfs_at(0, 0, 0, 0)(0) = c11; db->qtfs_at(1, 1, 0, 0)(0) = c22; db->qtfs_at(1, 0, 0, 0)(0) = c; db->qtfs_at(0, 1, 0, 0)(0) = c;
    model mm;
    rigid_body b; b.mass = 1000.0; b.inertia = Vec3(1, 1, 1).asDiagonal();
    mm.add_body(b);
    auto waves = std::make_shared<wave_field>(-1.0, 9.81);
    waves->add_component(0.5, 1.0, 0.0, 0.3);
    waves->add_component(0.4, 1.2, 0.0, 1.1);
    hydro_settings st; st.radiation = false; st.excitation = false; st.sum_frequency = true;
    hydro_load hs(mm, db, std::vector<int>{0}, waves, st);
    const double t = 7.3;
    const std::complex<double> u1 = 0.5*std::exp(std::complex<double>(0.0, 1.0*t + 0.3)), u2 = 0.4*std::exp(std::complex<double>(0.0, 1.2*t + 1.1));
    const double Fs = (u1*u1*c11 + u2*u2*c22 + 2.0*u1*u2*c).real();
    check(std::fabs(hs.sum_frequency_force(t)(0) - Fs) < 1e-9*std::fabs(Fs),
          "sum_frequency: Re sum A_k A_l T+ exp(i (w_k + w_l) t)");
    // current: the damping force on the relative velocity, -B (0 - U) = B U at rest
    auto dd = std::make_shared<hydro_db>();
    dd->resize(1, 5, 1);
    dd->w = {0.6, 0.8, 1.0, 1.2, 1.4}; dd->beta = {0.0}; dd->body[0].volume = 1.0; dd->has_drift = true;
    for(int k = 0; k < 5; ++k) dd->D[k][0](0) = 100.0*dd->w[k]*dd->w[k];
    auto w1 = std::make_shared<wave_field>(-1.0, 9.81);
    w1->add_component(0.5, 1.0, 0.0, 0.0);
    hydro_settings sc; sc.radiation = false; sc.excitation = false; sc.drift_damping = true; sc.current = Vec3(-0.5, 0.0, 0.0);
    hydro_load hc(mm, dd, std::vector<int>{0}, w1, sc);
    const double Fc = hc.drift_damping_force(mm, 100.0)(0), B = 0.25*600.0/9.81;
    check(std::fabs(Fc - B*(-0.5)) < 1e-9*B, fmt("current against the waves (-0.5 m/s): drift change B U = %.3f N (Aranha: the mean drift in the current)", Fc));
}

// the free-surface fields of the second-order potential: the far points by the propagating wave's multipole expansion
// against the direct evaluation, and the mesh's symmetry against the full evaluation (exact)
static void test_fs_far()
{
    panel_mesh m = panel_mesh::cylinder(1.0, 1.0, 16, 4, 3, true);
    m.add_lid();
    for(double h : {0.0, 5.0})
    {
        panel_options o; o.rho = 1000.0; o.g = 9.81; o.verbose = false; o.ainf = false; o.beta = {0.0}; o.w = {1.6, 2.0};
        o.depth = h; o.drift = 1; o.drift_method = 1; o.qtf = true; o.qtf_potential = true; o.qtf_dw = 0.5; o.qtf_sum = 4.0;
        o.qtf_fs_radius = 12.0;
        auto run = [&](bool far, bool symm)
        {
            panel_options q = o; q.qtf_fs_far = far; q.symmetry = symm;
            panel_solver s(m, q);
            return s.solve();
        };
        const hydro_db a = run(true, true), b = run(false, true), c = run(false, false);
        double ef = 0.0, es = 0.0, mx = 0.0;
        for(int k = 0; k < 2; ++k)
            for(int l = 0; l < 2; ++l)
            {
                for(int j : {0, 2, 4})
                {
                    mx = std::max(mx, std::abs(b.qtfs_at(k, l, 0, 0)(j)));
                    ef = std::max(ef, std::abs(a.qtfs_at(k, l, 0, 0)(j) - b.qtfs_at(k, l, 0, 0)(j)));
                    es = std::max({es, std::abs(c.qtfs_at(k, l, 0, 0)(j) - b.qtfs_at(k, l, 0, 0)(j)),
                                   std::abs(c.qtf_at(k, l, 0)(j) - b.qtf_at(k, l, 0)(j))});
                }
            }
        check(mx > 0.0 && ef < 2e-3*mx && es < 1e-9*mx,
              fmt(h > 0.0 ? "second-order free surface, depth 5 m: far field against direct %.1e, symmetry against the full mesh %.1e"
                          : "second-order free surface, deep water: far field against direct %.1e, symmetry against the full mesh %.1e",
                  ef/mx, es/mx));
    }
}

// the QTF stored per heading pair: a database with many headings keeps only the pairs written (WAMIT: .12d for one
// heading with the 36 headings of .3)
static void test_qtf_storage()
{
    hydro_db d;
    d.resize(1, 40, 36);
    for(int k = 0; k < 40; ++k) d.w[k] = 0.2 + 0.05*k;
    for(int j = 0; j < 36; ++j) d.beta[j] = j*10.0*M_PI/180.0;
    d.clear_qtf(); d.has_qtf = true;
    VecXc v = VecXc::Zero(6); v(0) = std::complex<double>(3.0, -1.0);
    d.qtf_at(5, 3, 0, 0) = v; d.qtf_at(3, 5, 0, 0) = v.conjugate();
    const hydro_db &c = d;
    const bool zero_elsewhere = c.qtf_at(5, 3, 1, 1).norm() == 0.0 && c.qtf_at(5, 3, 0, 1).norm() == 0.0;
    const std::string f = "coral_panel_test_qtf_storage.db";
    d.write(f);
    hydro_db r; r.read(f); std::remove(f.c_str());
    const double e = (r.qtf(d.w[5], d.w[3], 0.0) - v).norm();
    check(d.Q.blk.size() == 1 && zero_elsewhere && r.Q.blk.size() == 1 && e < 1e-12,
          fmt("QTF per heading pair: 1 of %.0f pairs stored, zero for the others, kept in the database file (%.1e)", 36.0*36.0, e));
}

// interaction of identical bodies (partial waves) against the direct solution of all bodies: two truncated cylinders,
// free, 8 radii apart, depth 5 m
static void test_interaction()
{
    const double L = 8.0;
    panel_mesh one = panel_mesh::cylinder(1.0, 1.0, 16, 4, 2, true);
    panel_mesh m; m.append(one, 0); m.append(one, 1, 1.0, 0.0, Vec3(L, 0.3*L, 0.0));
    m.add_lid();
    panel_options o; o.rho = 1000.0; o.g = 9.81; o.verbose = false; o.ainf = false; o.depth = 5.0;
    o.w = {1.5, 2.2}; o.beta = {0.0, 0.5};
    o.ref = {Vec3(0, 0, 0), Vec3(L, 0.3*L, 0)};
    const double ms = 1000.0*M_PI, Ix = ms*(3.0 + 1.0)/12.0, Iz = 0.5*ms;
    o.mass = {ms, ms}; o.cog = {Vec3(0, 0, -0.6), Vec3(L, 0.3*L, -0.6)};
    o.inertia = {Vec3(Ix, Ix, Iz).asDiagonal(), Vec3(Ix, Ix, Iz).asDiagonal()};
    o.drift = 2; o.drift_method = 1; o.qtf = true;
    hydro_db a, b;
    {panel_solver s(m, o); a = s.solve();}
    o.interaction = true;
    {panel_solver s(m, o); b = s.solve();}
    double eA = 0.0, eB = 0.0, eX = 0.0, eD = 0.0, eQ = 0.0, nQ = 0.0;
    for(int k = 0; k < 2; ++k)
    {
        eA = std::max(eA, (a.A[k] - b.A[k]).norm()/a.A[k].norm());
        eB = std::max(eB, (a.B[k] - b.B[k]).norm()/a.B[k].norm());
        for(int j = 0; j < 2; ++j)
        {
            eX = std::max(eX, (a.X[k][j] - b.X[k][j]).norm()/a.X[k][j].norm());
            eD = std::max(eD, (a.D[k][j] - b.D[k][j]).norm()/a.D[k][j].norm());
            for(int l = 0; l < 2; ++l) {eQ += (a.qtf_at(k, l, j) - b.qtf_at(k, l, j)).squaredNorm(); nQ += a.qtf_at(k, l, j).squaredNorm();}
        }
    }
    eQ = std::sqrt(eQ/nQ);
    check(eA < 5e-3 && eB < 5e-3 && eX < 5e-3 && eD < 2e-2 && eQ < 2e-2,
          fmt("interaction (partial waves) against the direct solution, two cylinders: A %.1e, B %.1e, X %.1e, drift %.1e, QTF", eA, eB, eX, eD)
          + fmt(" %.1e", eQ));
}

// WAMIT .12d: the diagonal of the difference-frequency QTF read as the mean drift, interpolated onto the frequencies of .1
// the same without lids and 20 apart in 5 m of water, where the evanescent modes left out have decayed (e^-12): the method
// is then exact up to round-off, also at 3 rad/s near the cylinders' pitch resonance, where the free drift is a small
// difference of large terms (with lids the bodies' lid grids differ, by 1e-3 in X, which moves the drift there by 6 %)
static void test_interaction_exact()
{
    const double L = 20.0;
    panel_mesh one = panel_mesh::cylinder(1.0, 1.0, 16, 4, 2, true);
    panel_mesh m; m.append(one, 0); m.append(one, 1, 1.0, 0.0, Vec3(L, 0.3*L, 0.0));
    panel_options o; o.rho = 1000.0; o.g = 9.81; o.verbose = false; o.ainf = false; o.depth = 5.0;
    o.w = {3.0}; o.beta = {0.0};
    o.ref = {Vec3(0, 0, 0), Vec3(L, 0.3*L, 0)};
    const double ms = 1000.0*M_PI, Ix = ms*(3.0 + 1.0)/12.0, Iz = 0.5*ms;
    o.mass = {ms, ms}; o.cog = {Vec3(0, 0, -0.6), Vec3(L, 0.3*L, -0.6)};
    o.inertia = {Vec3(Ix, Ix, Iz).asDiagonal(), Vec3(Ix, Ix, Iz).asDiagonal()};
    o.drift = 2; o.drift_method = 1;
    hydro_db a, b;
    {panel_solver s(m, o); a = s.solve();}
    o.interaction = true;
    {panel_solver s(m, o); b = s.solve();}
    const double eA = (a.A[0] - b.A[0]).norm()/a.A[0].norm(), eB = (a.B[0] - b.B[0]).norm()/a.B[0].norm();
    const double eX = (a.X[0][0] - b.X[0][0]).norm()/a.X[0][0].norm(), eD = (a.D[0][0] - b.D[0][0]).norm()/a.D[0][0].norm();
    check(eA < 1e-5 && eB < 1e-5 && eX < 1e-5 && eD < 1e-4,
          fmt("interaction without lids, 20 apart, at the pitch resonance: A %.1e, B %.1e, X %.1e, drift %.1e from the direct solution",
              eA, eB, eX, eD));
}

// qtf_band and qtf_heading_band: the pairs kept equal those of the full QTF, the others are zero and not stored; the
// second-order potential's part and the sum frequency likewise
static void test_qtf_band()
{
    panel_mesh m = panel_mesh::cylinder(1.0, 1.0, 12, 3, 2, true);
    panel_options o; o.rho = 1000.0; o.g = 9.81; o.verbose = false; o.ainf = false; o.depth = 5.0;
    o.w = {1.2, 1.5, 1.8, 2.1}; o.beta = {0.0, 40*M_PI/180, 100*M_PI/180};
    const double ms = 1000.0*M_PI, Ix = ms*(3.0 + 1.0)/12.0, Iz = 0.5*ms;
    o.mass = {ms}; o.cog = {Vec3(0, 0, -0.6)}; o.inertia = {Vec3(Ix, Ix, Iz).asDiagonal()};
    o.drift = 2; o.drift_method = 1; o.qtf = true; o.qtf_potential = true; o.qtf_dw = 0.65; o.qtf_sum = 2.8;
    o.qtf_fs_radius = 3.0;
    hydro_db a, b;
    {panel_solver s(m, o); a = s.solve();}
    o.qtf_band = 0.35; o.qtf_heading_band = 65*M_PI/180;
    {panel_solver s(m, o); b = s.solve();}
    double ek = 0.0, nk = 0.0, eo = 0.0, es = 0.0;
    int kept = 0;
    for(int k = 0; k < 4; ++k) for(int l = 0; l < 4; ++l) for(int j1 = 0; j1 < 3; ++j1) for(int j2 = 0; j2 < 3; ++j2)
    {
        const bool hk = std::fabs(o.beta[j1] - o.beta[j2]) <= o.qtf_heading_band + 1e-9;
        const bool fk = k == l || std::fabs(o.w[k] - o.w[l]) <= o.qtf_band + 1e-9;
        const hydro_db &ca = a, &cb = b;
        if(hk && fk) {ek = std::max(ek, (ca.qtf_at(k, l, j1, j2) - cb.qtf_at(k, l, j1, j2)).norm()); nk = std::max(nk, ca.qtf_at(k, l, j1, j2).norm()); ++kept;}
        else eo = std::max(eo, cb.qtf_at(k, l, j1, j2).norm());
        if(k >= l && o.w[k] + o.w[l] <= o.qtf_sum + 1e-9)
            es = std::max(es, hk ? (ca.qtfs_at(k, l, j1, j2) - cb.qtfs_at(k, l, j1, j2)).norm()/ca.qtfs_at(k, l, j1, j2).norm()
                                 : cb.qtfs_at(k, l, j1, j2).norm());
    }
    const std::string fa = "coral_panel_test_band_a.db", fb = "coral_panel_test_band_b.db";
    a.write(fa); b.write(fb);
    hydro_db r; r.read(fb);
    std::ifstream sa(fa, std::ios::ate), sb(fb, std::ios::ate);
    const double ratio = double(sb.tellg())/double(sa.tellg());
    std::remove(fa.c_str()); std::remove(fb.c_str());
    double er = 0.0;
    for(int k = 0; k < 4; ++k) for(int l = 0; l < 4; ++l) for(int j1 = 0; j1 < 3; ++j1) for(int j2 = 0; j2 < 3; ++j2)
    {
        const hydro_db &cb = b, &cr = r;
        er = std::max(er, (cb.qtf_at(k, l, j1, j2) - cr.qtf_at(k, l, j1, j2)).norm()/nk);
    }
    check(ek/nk < 1e-12 && eo == 0.0 && es < 1e-12 && b.Q.blk.size() == 7 && er < 1e-6 && ratio < 0.8,
          fmt("qtf_band 0.35, qtf_heading_band 65 deg (%.0f of 144 pairs, 7 of 9 heading pairs): the kept pairs as the full QTF", double(kept))
          + fmt(" (%.1e, with the second-order potential; sum frequency %.1e), the others zero, the file %.2f of the full one", ek/nk, es, ratio));
}

// interaction_dw (the isolated body every 0.1 rad/s, interpolated) and the QTF within qtf_band made frequency by
// frequency into a banded store: two free cylinders 20 apart without lids, 21 frequencies 1 - 2 rad/s, two headings
static void test_interaction_dw()
{
    const double L = 20.0;
    panel_mesh one = panel_mesh::cylinder(1.0, 1.0, 16, 4, 2, true);
    panel_mesh m; m.append(one, 0); m.append(one, 1, 1.0, 0.0, Vec3(L, 0.3*L, 0.0));
    panel_options o; o.rho = 1000.0; o.g = 9.81; o.verbose = false; o.ainf = false; o.depth = 5.0;
    for(int k = 0; k <= 20; ++k) o.w.push_back(1.0 + 0.05*k);
    o.beta = {0.0, 0.4};
    o.ref = {Vec3(0, 0, 0), Vec3(L, 0.3*L, 0)};
    const double ms = 1000.0*M_PI, Ix = ms*(3.0 + 1.0)/12.0, Iz = 0.5*ms;
    o.mass = {ms, ms}; o.cog = {Vec3(0, 0, -0.6), Vec3(L, 0.3*L, -0.6)};
    o.inertia = {Vec3(Ix, Ix, Iz).asDiagonal(), Vec3(Ix, Ix, Iz).asDiagonal()};
    o.drift = 2; o.drift_method = 1; o.qtf = true; o.interaction = true;
    hydro_db a, b, c;
    {panel_solver s(m, o); a = s.solve();}                       // every frequency, the full QTF
    o.qtf_band = 0.11;
    {panel_solver s(m, o); b = s.solve();}                       // the QTF within the band, frequency by frequency
    o.interaction_dw = 0.1;
    {panel_solver s(m, o); c = s.solve();}                       // and the isolated body every 0.1 rad/s
    const hydro_db &ca = a, &cb = b, &cc = c;
    double eb = 0.0, eo = 0.0, nq = 0.0, eA = 0.0, eB = 0.0, eX = 0.0, eD = 0.0, eQ = 0.0, nA = 0.0, nB = 0.0, nX = 0.0, nD = 0.0;
    for(int k = 0; k <= 20; ++k)
    {
        eA = std::max(eA, (a.A[k] - c.A[k]).norm()); nA = std::max(nA, a.A[k].norm());
        eB = std::max(eB, (a.B[k] - c.B[k]).norm()); nB = std::max(nB, a.B[k].norm());
        for(int j = 0; j < 2; ++j)
        {
            eX = std::max(eX, (a.X[k][j] - c.X[k][j]).norm()); nX = std::max(nX, a.X[k][j].norm());
            eD = std::max(eD, (a.D[k][j] - c.D[k][j]).norm()); nD = std::max(nD, a.D[k][j].norm());
        }
        for(int l = 0; l <= 20; ++l)
            for(int j1 = 0; j1 < 2; ++j1)
                for(int j2 = 0; j2 < 2; ++j2)
                {
                    const VecXc &qa = ca.qtf_at(k, l, j1, j2);
                    if(std::abs(k - l) <= 2)
                    {
                        nq = std::max(nq, qa.norm());
                        eb = std::max(eb, (qa - cb.qtf_at(k, l, j1, j2)).norm());
                        eQ = std::max(eQ, (qa - cc.qtf_at(k, l, j1, j2)).norm());
                    }
                    else eo = std::max(eo, cb.qtf_at(k, l, j1, j2).norm());
                }
    }
    // the banded database through its file
    const std::string f = "coral_panel_test_banded.db";
    b.write(f);
    hydro_db r; r.read(f); std::remove(f.c_str());
    double er = 0.0;
    for(int k = 0; k <= 20; ++k) for(int l = std::max(0, k - 2); l <= std::min(20, k + 2); ++l)
        er = std::max(er, (cb.qtf_at(k, l, 1, 0) - static_cast<const hydro_db &>(r).qtf_at(k, l, 1, 0)).norm()/nq);
    check(b.Q.band == 2 && b.Q.len() == 21*5 && eb/nq < 1e-12 && eo == 0.0 && r.Q.band == 2 && er < 1e-9,
          fmt("QTF within qtf_band 0.11 made frequency by frequency: band of 2 frequency steps stored (%.0f entries per heading pair),", double(b.Q.len()))
          + fmt(" equal to the full QTF (%.1e), zero outside, through the database file (%.1e)", eb/nq, er));
    check(eA/nA < 2e-3 && eB/nB < 2e-3 && eX/nX < 2e-3 && eD/nD < 5e-3 && eQ/nq < 5e-3,
          fmt("interaction_dw 0.1: the isolated body interpolated, against every frequency: A %.1e, B %.1e, X %.1e, drift", eA/nA, eB/nB, eX/nX)
          + fmt(" %.1e, QTF %.1e (of their largest values)", eD/nD, eQ/nq));
}

// hydro_db::placed: a box's database turned by 30 deg and moved to (40, 25), against the panel solution of the box
// mesh turned and moved likewise: A, B, C, X, the drift and the QTF; and the excitation between headings across 360 deg
static void test_db_placed()
{
    panel_options o; o.rho = 1025.0; o.g = 9.81; o.verbose = false; o.ainf = false; o.depth = 10.0;
    o.w = {0.8, 1.2, 1.6};
    for(int j = 0; j < 12; ++j) o.beta.push_back(j*30.0*M_PI/180.0);
    o.drift = 1; o.drift_method = 1; o.qtf = true;
    const panel_mesh one = panel_mesh::box(4.0, 2.0, 1.0, 8, 4, 2);
    const Vec3 at(40.0, 25.0, 0.0);
    const double psi = 30.0*M_PI/180.0;
    hydro_db a, b;
    {panel_mesh m; m.append(one, 0); o.ref = {Vec3::Zero()}; panel_solver s(m, o); a = s.solve();}
    {panel_mesh m; m.append(one, 0, 1.0, psi, at); o.ref = {at}; panel_solver s(m, o); b = s.solve();}
    const hydro_db c = a.placed(at, psi);
    double eA = 0.0, eB = 0.0, eX = 0.0, eD = 0.0, eQ = 0.0, nQ = 0.0;
    int jb = 0;                                   // c's heading equal to b's heading 0
    for(int i = 0; i < c.nheading(); ++i) if(std::fabs(std::remainder(c.beta[i] - b.beta[0], 2.0*M_PI)) < 1e-9) jb = i;
    for(int k = 0; k < 3; ++k)
    {
        eA = std::max(eA, (c.A[k] - b.A[k]).norm()/b.A[k].norm());
        eB = std::max(eB, (c.B[k] - b.B[k]).norm()/b.B[k].norm());
        for(int j = 0; j < 12; ++j)
        {
            const int i = (jb + j) % 12;              // the same global heading
            eX = std::max(eX, (c.X[k][i] - b.X[k][j]).norm()/b.X[k][j].norm());
            eD = std::max(eD, (c.D[k][i] - b.D[k][j]).norm()/b.D[k][j].norm());
            for(int l = 0; l < 3; ++l)
            {
                eQ = std::max(eQ, (c.qtf_at(k, l, i, (i + 1) % 12) - b.qtf_at(k, l, j, (j + 1) % 12)).norm());
                nQ = std::max(nQ, b.qtf_at(k, l, j, (j + 1) % 12).norm());
            }
        }
    }
    const double eC = (c.C - b.C).norm()/b.C.norm();
    // between the headings, also across 360 deg (b: 330 and 0 deg; c's headings run from -180)
    double eI = 0.0;
    for(double hd : {-12.0, 75.0, 344.0, 359.0})
        eI = std::max(eI, (c.excitation(1.0, hd*M_PI/180.0) - b.excitation(1.0, hd*M_PI/180.0)).norm()/b.excitation(1.0, hd*M_PI/180.0).norm());
    // the turned mesh is solved without its symmetry and the Green function's branches change with the distances:
    // agreement to the panel solver's accuracy, not to round-off
    check(eA < 2e-4 && eB < 2e-4 && eC < 1e-9 && eX < 2e-4 && eD < 2e-4 && eQ/nQ < 2e-4 && eI < 2e-4 && (c.body[0].ref - at).norm() < 1e-12,
          fmt("a database turned by 30 deg and moved (placed) against the turned and moved mesh: A %.1e, B %.1e, C %.1e", eA, eB, eC)
          + fmt(", X %.1e, drift %.1e, QTF %.1e", eX, eD, eQ/nQ) + fmt(", X between headings (across 360 deg) %.1e", eI));
}

static void test_wamit_12d()
{
    const std::string r = "coral_panel_test_w";
    {
        std::ofstream f1(r + ".1"), f3(r + ".3"), fh(r + ".hst"), fq(r + ".12d");
        const double per[3] = {2.0*M_PI/0.5, 2.0*M_PI/1.0, 2.0*M_PI/1.5};
        for(double P : per)
        {
            for(int i = 1; i <= 6; ++i) f1 << P << " " << i << " " << i << " 1.0 0.1\n";
            for(int i = 1; i <= 6; ++i) f3 << P << " 0.0 " << i << " 1.0 0.0 1.0 0.0\n";
        }
        for(int i = 1; i <= 6; ++i) fh << i << " " << i << " 1.0\n";
        // QTF diagonal at 0.4, 0.8, 1.2, 1.6 rad/s (surge 2 w, sway -w) and one off-diagonal line that must be skipped
        for(double w : {0.4, 0.8, 1.2, 1.6})
        {
            const double P = 2.0*M_PI/w;
            fq << P << " " << P << " 0.0 0.0 1 " << 2.0*w << " 0.0 " << 2.0*w << " 0.0\n";
            fq << P << " " << P << " 0.0 0.0 2 " << w << " 180.0 " << -w << " 0.0\n";
        }
        fq << 2.0*M_PI/0.8 << " " << 2.0*M_PI/1.2 << " 0.0 0.0 1 99.0 0.0 99.0 0.0\n";
    }
    hydro_db d;
    d.read_wamit(r, 1, 1.0, 1000.0, 9.81);
    for(const char *e : {".1", ".3", ".hst", ".12d"}) std::remove((r + e).c_str());
    double e = 0.0;
    for(int k = 0; k < 3; ++k) e = std::max({e, std::fabs(d.D[k][0](0)/(1000.0*9.81*2.0*d.w[k]) - 1.0), std::fabs(d.D[k][0](1)/(1000.0*9.81*d.w[k]) + 1.0)});
    check(d.has_drift && d.nfreq() == 3 && e < 1e-5, fmt("WAMIT .12d: the QTF diagonal as the mean drift, interpolated (%.1e)", e));
}

// steady wave resistance (coral_panel_resistance): Michell's integral on the Wigley mesh against the separable integral
// of the analytic hull (f_x = -4 B x/L^2 (1 - z^2/T^2), Gauss-Legendre in x and z, a separate Python evaluation:
// R/(rho/2 U^2) = 3.186599e-4 at Fr 0.3, 6.721241e-4 at Fr 0.5); the double-body flow about a hemisphere (its image a
// sphere: 3/2 U at the equator); Dawson for the Wigley hull: no waves ahead, the transverse wave length, sinkage force
// down, the resistance close to Michell's above the last hump; the keyword
// forward speed in waves (panel_solver::seakeeping): at zero speed Maruo's integral is the far-field drift and the
// excitation the zero-speed one; with speed the coefficients carry the speed terms of Salvesen-Tuck-Faltinsen exactly
static void test_seakeeping()
{
    const double L = 3.0, g = 9.81, rho = 1000.0;
    panel_mesh pm;
    pm.append(panel_mesh::wigley(L, 0.3, 0.1875, 30, 6, 0.2), 0, 1.0, 0.0, Vec3::Zero());
    const double w = std::sqrt(g*2.0*M_PI/(1.25*L));
    panel_options po;
    po.rho = rho; po.g = g; po.w = {w}; po.beta = {M_PI}; po.drift = 1; po.drift_method = 0; po.verbose = false;
    const hydro_db db = panel_solver(pm, po).solve();
    seakeeping_options so;
    so.w0 = {w}; so.inertia = Mat3::Identity(); so.free = {2, 4};
    panel_solver ps(pm, po);
    const seakeeping_result r0 = ps.seakeeping(so)[0];
    check(std::fabs(r0.raw_fixed + db.D[0][0](0)) < 2e-3*std::fabs(db.D[0][0](0)),
          fmt("seakeeping at zero speed: Maruo %.6g = minus the far-field drift %.6g", r0.raw_fixed, -db.D[0][0](0)));
    check(std::fabs(std::abs(r0.X(2)) - std::abs(db.X[0][0](2))) < 1e-6*std::abs(db.X[0][0](2))
          && std::fabs(std::abs(r0.X(4)) - std::abs(db.X[0][0](4))) < 1e-6*std::abs(db.X[0][0](4)),
          "seakeeping at zero speed: the heave force and pitch moment of the zero-speed solver");
    check(std::fabs(r0.A(2,2) - db.A[0](2,2)) < 1e-6*db.A[0](2,2) && std::fabs(r0.B(4,4) - db.B[0](4,4)) < 1e-6*db.B[0](4,4),
          "seakeeping at zero speed: A33, B55 of the zero-speed solver");
    // the speed terms at the same encounter frequency: the zero-speed problem at we
    const double U = 0.3*std::sqrt(g*L);
    seakeeping_options s1 = so;
    s1.U = U;
    const seakeeping_result r1 = ps.seakeeping(s1)[0];
    seakeeping_options s0 = so;
    s0.w0 = {r1.we};
    const seakeeping_result z = ps.seakeeping(s0)[0];
    const double we = r1.we;
    double e = 0.0;
    e = std::max(e, std::fabs(r1.A(2,4) - (z.A(2,4) - U/(we*we)*z.B(2,2)))/z.A(2,2));
    e = std::max(e, std::fabs(r1.B(2,4) - (z.B(2,4) + U*z.A(2,2)))/(we*z.A(2,2)));
    e = std::max(e, std::fabs(r1.A(4,2) - (z.A(4,2) + U/(we*we)*z.B(2,2)))/z.A(2,2));
    e = std::max(e, std::fabs(r1.B(4,2) - (z.B(4,2) - U*z.A(2,2)))/(we*z.A(2,2)));
    e = std::max(e, std::fabs(r1.A(4,4) - (z.A(4,4) + U*U/(we*we)*z.A(2,2)))/z.A(4,4));
    e = std::max(e, std::fabs(r1.B(4,4) - (z.B(4,4) + U*U/(we*we)*z.B(2,2)))/z.B(4,4));
    e = std::max(e, std::fabs(r1.A(2,2) - z.A(2,2))/z.A(2,2));
    check(e < 1e-6, fmt("seakeeping: the speed terms of Salvesen-Tuck-Faltinsen (A35, B35, A53, B53, A55, B55): %.1e", e));
    check(std::fabs(r1.we - (w + w*w/g*U)) < 1e-12*w, "seakeeping: encounter frequency in head waves w0 + k0 U");
    // Maruo's integral converged in the range of m; the added resistance positive near the pitch resonance
    seakeeping_options s2 = s1;
    s2.m_range = 2.0*s1.m_range;
    const seakeeping_result r2 = ps.seakeeping(s2)[0];
    check(r1.raw > 0.0 && std::fabs(r2.raw - r1.raw) < 0.05*r1.raw,
          fmt("seakeeping: Maruo at Fn 0.3 converged in the range of m (%.4g, %.4g at twice the range)", r1.raw, r2.raw));
}

// viscous roll damping in the motions at forward speed (seakeeping_options::roll_b44, solve_motions): Wigley hull at Fn 0.2
// in bow-quartering waves (heading 135 deg), heave, roll and pitch free, the encounter-frequency method: B44 = 0 is the
// undamped solve; the damping enters as -i we B44 on the roll row (the roll of B44 = b2 from those of 0 and b1 by
// Sherman-Morrison: xi4(b) = xi4(0)/(1 - i we b g)); at the roll peak it lowers the roll; Ikeda's coefficient at the
// amplitude of the computed roll (equivalent linearization) is the one used; in head waves nothing changes
static void test_seakeeping_roll_damping()
{
    const double L = 3.0, g = 9.81, rho = 1000.0;
    panel_mesh pm;
    pm.append(panel_mesh::wigley(L, 0.3, 0.1875, 30, 6, 0.2), 0, 1.0, 0.0, Vec3::Zero());
    panel_options po;
    po.rho = rho; po.g = g; po.w = {3.0}; po.beta = {M_PI}; po.verbose = false;
    panel_solver ps(pm, po);
    const double V = pm.hydrostatics(0).volume, mass = rho*V;
    seakeeping_options so;
    so.U = 0.2*std::sqrt(g*L); so.beta = 135.0*M_PI/180.0; so.free = {2, 3, 4};
    so.cog = Vec3(0.0, 0.0, -0.06);
    so.inertia = mass*Vec3(0.4*0.4*0.3*0.3, 0.25*0.25*L*L, 0.25*0.25*L*L).asDiagonal();
    for(int i = 0; i < 16; ++i) so.w0.push_back(2.0 + 0.4*i);
    const std::vector<seakeeping_result> r0 = ps.seakeeping(so);
    int ip = 0;
    for(int i = 0; i < (int)r0.size(); ++i) if(std::abs(r0[i].xi(3)) > std::abs(r0[ip].xi(3))) ip = i;
    auto with = [&](std::function<double(double, double, double)> f, double amp, double wa)
    {
        seakeeping_options s = so;
        s.w0 = {so.w0[ip]}; s.roll_b44 = f; s.roll_amp = amp; s.roll_wave_amp = wa;
        return ps.seakeeping(s)[0];
    };
    const seakeeping_result &z = r0[ip];
    const seakeeping_result a0 = with([](double, double, double) {return 0.0;}, 1.0, 0.0);
    check((a0.xi - z.xi).norm() < 1e-12*z.xi.norm() && a0.b44_visc == 0.0, "roll damping: B44 = 0 the undamped solve");
    const double we = z.we, Bc = std::abs(z.X(3))/(we*std::abs(z.xi(3)));     // the damping that holds the peak
    const seakeeping_result a1 = with([Bc](double, double, double) {return Bc;}, 1.0, 0.0);
    const seakeeping_result a2 = with([Bc](double, double, double) {return 3.0*Bc;}, 1.0, 0.0);
    const std::complex<double> I(0.0, 1.0), gg = (1.0 - z.xi(3)/a1.xi(3))/(I*we*Bc), x2 = z.xi(3)/(1.0 - I*we*3.0*Bc*gg);
    check(std::abs(a2.xi(3) - x2) < 1e-9*std::abs(z.xi(3)) && a1.b44_visc == Bc,
          fmt("roll damping: -i we B44 on the roll row (Sherman-Morrison, %.1e)", std::abs(a2.xi(3) - x2)/std::abs(z.xi(3))));
    check(std::abs(a1.xi(3)) < std::abs(z.xi(3)) && std::abs(a2.xi(3)) < std::abs(a1.xi(3)),
          fmt("roll damping: at the roll peak (we %.3g) |xi4| %.4g -> %.4g -> %.4g [rad/m]", we, std::abs(z.xi(3)), std::abs(a1.xi(3)), std::abs(a2.xi(3))));
    // Ikeda's method on the hull's sections, the amplitude that of the roll in waves of 2 and 4 cm
    const ikeda_hull h = [&]{ikeda_hull q = ikeda_from_sections(pm.sections(0, 30)); q.OG = 0.06; return q;}();
    auto ik = [h, rho](double phi, double w, double U) {return ikeda_damping(h, rho, phi, w, U).total();};
    const seakeeping_result i2 = with(ik, 0.0, 0.02), i4 = with(ik, 0.0, 0.04);
    const double p2 = std::abs(i2.xi(3))*0.02, p4 = std::abs(i4.xi(3))*0.04;
    const double e2 = std::fabs(i2.b44_visc - ik(p2, we, so.U))/i2.b44_visc, e4 = std::fabs(i4.b44_visc - ik(p4, we, so.U))/i4.b44_visc;
    char msg[400];
    std::snprintf(msg, sizeof(msg), "roll damping (Ikeda): B44 at the computed roll, %.1e / %.1e; wave 2 / 4 cm: roll %.3g / %.3g deg, "
                  "B44 %.4g / %.4g N m s, |xi4| %.4g / %.4g (undamped %.4g) [rad/m]", e2, e4, p2*180.0/M_PI, p4*180.0/M_PI,
                  i2.b44_visc, i4.b44_visc, std::abs(i2.xi(3)), std::abs(i4.xi(3)), std::abs(z.xi(3)));
    check(e2 < 1e-6 && e4 < 1e-6 && i4.b44_visc > i2.b44_visc && std::abs(i4.xi(3)) < std::abs(i2.xi(3)) && std::abs(i2.xi(3)) < std::abs(z.xi(3)), msg);
    seakeeping_options sh = so;
    sh.beta = M_PI; sh.w0 = {so.w0[ip]};
    const seakeeping_result h0 = ps.seakeeping(sh)[0];
    sh.roll_b44 = ik; sh.roll_wave_amp = 0.04;
    const seakeeping_result h1 = ps.seakeeping(sh)[0];
    check((h1.xi - h0.xi).norm() < 1e-12*h0.xi.norm() && std::abs(h1.xi(3)) < 1e-9*std::abs(h1.xi(2)),
          "roll damping: in head waves the motions unchanged (no roll)");
}

// the reference point of the modes (panel_options::ref, rankine_options::ref; seakeeping ... ref): all six modes free, the
// motions about another point are those about the origin moved there (rotations the same, xi_t(r1) = xi_t(r0) + theta x
// (r1 - r0)), A, B and X transform with T = [I [d]x; 0 I] (xi0 = T xi1, F1 = T^T F0), the added resistance stays; both methods
// (Rankine: on the centre plane, the modes split by parity about y = 0; off it refused)
static void check_reference_point(const char *who, const seakeeping_result &a, const seakeeping_result &b, const Vec3 &d)
{
    using cm = Eigen::Matrix<std::complex<double>, 6, 6>;
    Mat3 dx; dx << 0, -d(2), d(1), d(2), 0, -d(0), -d(1), d(0), 0;
    Eigen::Matrix<double, 6, 6> T = Eigen::Matrix<double, 6, 6>::Identity();
    T.block<3,3>(0, 3) = dx;
    const Eigen::VectorXcd th = a.xi.segment<3>(3);
    Eigen::Vector3cd t1 = a.xi.head<3>();
    t1 += Eigen::Vector3cd(th(1)*d(2) - th(2)*d(1), th(2)*d(0) - th(0)*d(2), th(0)*d(1) - th(1)*d(0));
    const double ex = std::max((b.xi.head<3>() - t1).norm(), (b.xi.tail<3>() - th).norm())/a.xi.norm();
    const Eigen::Matrix<double, 6, 6> A1 = T.transpose()*a.A.topLeftCorner(6, 6)*T, B1 = T.transpose()*a.B.topLeftCorner(6, 6)*T;
    const double eA = (b.A.topLeftCorner(6, 6) - A1).norm()/A1.norm(), eB = (b.B.topLeftCorner(6, 6) - B1).norm()/B1.norm();
    const double eX = (b.X.head<6>() - cm(T.transpose().cast<std::complex<double>>())*a.X.head<6>()).norm()/a.X.norm();
    const double er = std::max(std::fabs(b.raw - a.raw)/std::fabs(a.raw), a.raw_near != 0.0 ? std::fabs(b.raw_near - a.raw_near)/std::fabs(a.raw_near) : 0.0);
    char msg[400];
    std::snprintf(msg, sizeof(msg), "%s: reference point (%.3g %.3g %.3g): motions %.1e, A %.1e, B %.1e, X %.1e, Raw %.1e (%.4g N/m2); "
                  "|xi2| %.4g -> %.4g [m/m]", who, d(0), d(1), d(2), ex, eA, eB, eX, er, a.raw, std::abs(a.xi(1)), std::abs(b.xi(1)));
    check(ex < 1e-8 && eA < 1e-8 && eB < 1e-8 && eX < 1e-8 && er < 1e-6 && (b.xi.head<3>() - a.xi.head<3>()).norm() > 1e-3*a.xi.norm(), msg);
}

static void test_seakeeping_reference_point()
{
    const double L = 3.0, g = 9.81, rho = 1000.0;
    panel_mesh pm;
    pm.append(panel_mesh::wigley(L, 0.3, 0.1875, 30, 6, 0.2), 0, 1.0, 0.0, Vec3::Zero());
    const double V = pm.hydrostatics(0).volume, mass = rho*V;
    const Vec3 r1(0.4, 0.05, -0.06);
    seakeeping_options so;
    so.U = 0.2*std::sqrt(g*L); so.beta = 135.0*M_PI/180.0; so.free = {0, 1, 2, 3, 4, 5};
    so.cog = Vec3(0.0, 0.0, -0.06);
    so.inertia = mass*Vec3(0.4*0.4*0.3*0.3, 0.25*0.25*L*L, 0.25*0.25*L*L).asDiagonal();
    so.w0 = {std::sqrt(g*2.0*M_PI/(1.2*L))};
    so.m_range = 5.0;
    seakeeping_result e[2], k[2];
    for(int i = 0; i < 2; ++i)
    {
        panel_options po;
        po.rho = rho; po.g = g; po.w = {3.0}; po.beta = {M_PI}; po.verbose = false;
        po.ref = {i ? r1 : Vec3::Zero()};
        e[i] = panel_solver(pm, po).seakeeping(so)[0];
        rankine_options ro;
        ro.rho = rho; ro.g = g; ro.fs_per_wave = 8; ro.verbose = false;
        ro.ref = i ? Vec3(r1(0), 0.0, r1(2)) : Vec3::Zero();
        k[i] = rankine_seakeeping(pm, ro).solve(so)[0];
    }
    check_reference_point("seakeeping (encounter)", e[0], e[1], r1);
    check_reference_point("seakeeping (Rankine)", k[0], k[1], Vec3(r1(0), 0.0, r1(2)));
    rankine_options ro;
    ro.rho = rho; ro.g = g; ro.verbose = false; ro.ref = r1;
    bool thrown = false;
    try {rankine_seakeeping(pm, ro);} catch(const std::exception &) {thrown = true;}
    check(thrown, "seakeeping (Rankine): a reference point off the centre plane refused");
}

// forward speed by the Rankine panel method (rankine_seakeeping): Wigley III (Journee 1992) at Fn 0.3 in head waves of
// lambda/L 1.5, heave and pitch free: the motions of the experiment; Maruo's integral converged in m; tau < 1/4 refused;
// the m-terms on a hemisphere
static void test_rankine_seakeeping()
{
    const double L = 3.0, g = 9.81, rho = 999.1;
    panel_mesh pm;
    pm.append(panel_mesh::wigley(L, 0.3, 0.1875, 30, 6, 0.2), 0, 1.0, 0.0, Vec3::Zero());
    rankine_options ro;
    ro.rho = rho; ro.g = g; ro.fs_per_wave = 8; ro.verbose = false;
    rankine_seakeeping rs(pm, ro);
    seakeeping_options so;
    so.U = 0.3*std::sqrt(g*L);
    so.cog = Vec3(0.0, 0.0, -0.0175);
    so.inertia = (rho*pm.hydrostatics(0).volume*0.75*0.75)*Mat3::Identity();
    so.free = {2, 4};
    so.w0 = {std::sqrt(g*2.0*M_PI/(1.5*L))};
    so.m_range = 5.0;
    const seakeeping_result r = rs.solve(so)[0];
    const double za = std::abs(r.xi(2)), th = std::abs(r.xi(4))*L/(2.0*M_PI);
    check(std::fabs(za - 1.04) < 0.1 && std::fabs(th - 1.21) < 0.12,
          fmt("Rankine seakeeping, Wigley III Fn 0.3 lambda/L 1.5: heave %.3f (exp. 1.01 - 1.05), pitch %.3f (exp. 1.19 - 1.23)", za, th));
    so.m_range = 10.0;
    const seakeeping_result r2 = rs.solve(so)[0];
    check(r.raw > 0.0 && r.raw_fixed > 0.0 && std::fabs(r2.raw - r.raw) < 0.05*r.raw,
          fmt("Rankine seakeeping: Maruo converged in m (%.4g, %.4g at twice the range), fixed %.4g > 0", r.raw, r2.raw, r.raw_fixed));
    // the near field's waterline strip at speed: wl_min_nh above 1 leaves every edge out (a stern counter's edges, |n_h| small,
    // by the default 0.5), the other parts unchanged
    rankine_options rw = ro;
    rw.wl_min_nh = 1.01;
    const seakeeping_result rn = rankine_seakeeping(pm, rw).solve(so)[0];
    const double dn = std::fabs(rn.raw_near - (r.raw_near - r.raw_near_parts(0)));
    check(rn.raw_near_parts(0) == 0.0 && r.raw_near_parts(0) != 0.0 && dn < 1e-6*std::fabs(r.raw_near),
          fmt("Rankine near field: the waterline strip %.4g of %.4g, none with wl_min_nh > 1 (the rest within %.1e)",
              r.raw_near_parts(0), r.raw_near, dn));
    // restoring_add: a restoring of heave and pitch given from outside goes into C as it is; A, B and the wave forces
    // stay, the motions follow
    {
        rankine_options rc = ro;
        rc.near_field = false;
        const seakeeping_result c0 = rankine_seakeeping(pm, rc).solve(so)[0];
        rc.restoring_add = Eigen::Vector4d(300.0, -40.0, 25.0, 150.0);
        const seakeeping_result c1 = rankine_seakeeping(pm, rc).solve(so)[0];
        MatX dC = c1.C - c0.C;
        const double d33 = dC(2,2), d35 = dC(2,4), d53 = dC(4,2), d55 = dC(4,4);
        dC(2,2) = dC(2,4) = dC(4,2) = dC(4,4) = 0.0;
        char bfa[300];
        std::snprintf(bfa, sizeof bfa, "restoring_add: C33, C35, C53, C55 changed by %.4g %.4g %.4g %.4g, nothing else; heave %.4f -> %.4f",
                      d33, d35, d53, d55, std::abs(c0.xi(2)), std::abs(c1.xi(2)));
        check(std::fabs(d33 - 300.0) < 1e-9 && std::fabs(d35 + 40.0) < 1e-9 && std::fabs(d53 - 25.0) < 1e-9 && std::fabs(d55 - 150.0) < 1e-9
              && dC.norm() == 0.0 && (c1.A - c0.A).norm() == 0.0 && (c1.B - c0.B).norm() == 0.0 && (c1.X - c0.X).norm() == 0.0
              && std::abs(c1.xi(2) - c0.xi(2)) > 1e-6*std::abs(c0.xi(2)),
              bfa);
    }
    // near_fade: the motions, A, B and X of the flow without fades (r above); the added resistance that of the faded flow
    // (fade_potential) given these motions; it differs from the faded flow's own and from the unfaded one's
    {
        rankine_options rn2 = ro;
        rn2.near_fade = {{-1.40, -1.155}, {1.40, 1.155}};
        const seakeeping_result n2 = rankine_seakeeping(pm, rn2).solve(so)[0];
        rankine_options rf = ro;
        rf.fade = rn2.near_fade; rf.fade_potential = true;
        const seakeeping_result fo = rankine_seakeeping(pm, rf).solve(so)[0];
        rf.motions.push_back({so.w0[0], so.beta, r.xi});
        const seakeeping_result fg = rankine_seakeeping(pm, rf).solve(so)[0];
        char bfn[300];
        std::snprintf(bfn, sizeof bfn, "near_fade: motions of the unfaded flow (heave %.4f, faded %.4f), Raw near %.4g = faded with them %.4g (own %.4g, unfaded %.4g)",
                      std::abs(n2.xi(2)), std::abs(fo.xi(2)), n2.raw_near, fg.raw_near, fo.raw_near, r.raw_near);
        check((n2.xi - r.xi).norm() == 0.0 && (n2.A - r.A).norm() == 0.0 && (n2.B - r.B).norm() == 0.0 && (n2.X - r.X).norm() == 0.0
              && n2.raw_near == fg.raw_near && n2.raw == fg.raw && (fg.xi - r.xi).norm() == 0.0
              && std::fabs(n2.raw_near - fo.raw_near) > 1e-4*std::fabs(fo.raw_near)
              && std::fabs(n2.raw_near - r.raw_near) > 1e-4*std::fabs(r.raw_near) && !n2.wl.empty(),
              bfn);
    }
    // the gradient of W . grad phi on the hull from the two values off the hull (the default since coral 191) against the
    // one with the on-panel value (gp_on_panel): on a regular hull the near field's motion term agrees within 2 %, the
    // other parts and the motions are the same
    {
        rankine_options rp = ro;
        rp.gp_on_panel = true;
        const seakeeping_result gpo = rankine_seakeeping(pm, rp).solve(so)[0];
        const double m0 = r.raw_near_parts(2), m1 = gpo.raw_near_parts(2);
        check((gpo.xi - r.xi).norm() == 0.0 && gpo.raw_near_parts(1) == r.raw_near_parts(1) && gpo.raw_near_parts(3) == r.raw_near_parts(3)
              && m0 != m1 && std::fabs(m0 - m1) < 0.02*std::fabs(m0),
              fmt("near field, gradient off the hull: the motion's term %.5g, with the on-panel value %.5g (%.2f %%)", m0, m1, 100.0*(m1/m0 - 1.0)));
    }
    // wl_max_kz: the square of the unsteady velocity left out on the panels of an overhang (|n_h| < wl_min_nh, facing
    // down) within k0 |z| < wl_max_kz of the free surface. With wl_min_nh > 1 every panel of the Wigley hull is one
    // (n_z < 0 everywhere): a large wl_max_kz leaves the whole term out, a small one a part, 0 none; the other parts stay
    {
        rankine_options rk = rw;
        rk.wl_max_kz = 1.0e9;
        const seakeeping_result ra = rankine_seakeeping(pm, rk).solve(so)[0];
        rk.wl_max_kz = 0.5*so.w0[0]*so.w0[0]/g*0.1875;      // the upper half of the draught
        const seakeeping_result rp = rankine_seakeeping(pm, rk).solve(so)[0];
        const double v0 = rn.raw_near_parts(1), vp = rp.raw_near_parts(1);
        const double dr = std::fabs((ra.raw_near - ra.raw_near_parts(1)) - (rn.raw_near - v0));
        check(ra.raw_near_parts(1) == 0.0 && v0 != 0.0 && vp != v0 && vp != 0.0 && dr < 1e-6*std::fabs(rn.raw_near)
              && std::abs(ra.xi(2) - rn.xi(2)) == 0.0,
              fmt("Rankine near field, wl_max_kz: the velocity's square %.4g, %.4g with the upper half of the draught left out, none left with all "
                  "panels out (the rest within %.1e)", v0, vp, dr));
    }
    bool thrown = false;
    rankine_options ru = ro;
    ru.radiation = 1;
    seakeeping_options sl = so;
    sl.U = 0.1;
    sl.w0 = {1.0};
    try {rankine_seakeeping(pm, ru).solve(sl);} catch(const std::exception &) {thrown = true;}
    check(thrown, "Rankine seakeeping: the upwind radiation condition refuses tau < 1/4 (waves ahead of the ship)");
    // damping zones: at zero speed the zero-speed solution (exact Green function; no lid: far below the first irregular
    // frequency, and the default lid of this slender waterline costs a few per cent. Before coral 208 add_lid found too
    // few waterline edges of these warped panels and added none)
    seakeeping_options s0 = so;
    s0.U = 0.0;
    s0.w0 = {std::sqrt(g*2.0*M_PI/(1.5*L))};
    const seakeeping_result z = rs.solve(s0)[0];
    panel_options po;
    po.rho = rho; po.g = g; po.w = s0.w0; po.beta = {M_PI}; po.verbose = false;
    const seakeeping_result e = panel_solver(pm, po).seakeeping(s0)[0];
    double d = 0.0;
    d = std::max(d, std::fabs(z.A(2,2) - e.A(2,2))/e.A(2,2));
    d = std::max(d, std::fabs(z.B(2,2) - e.B(2,2))/e.B(2,2));
    d = std::max(d, std::fabs(z.A(4,4) - e.A(4,4))/e.A(4,4));
    d = std::max(d, std::fabs(z.B(4,4) - e.B(4,4))/e.B(4,4));
    d = std::max(d, std::fabs(std::abs(z.X(2)) - std::abs(e.X(2)))/std::abs(e.X(2)));
    d = std::max(d, std::fabs(std::abs(z.X(4)) - std::abs(e.X(4)))/std::abs(e.X(4)));
    check(d < 0.08 && std::fabs(z.raw_fixed - e.raw_fixed) < 0.1*e.raw_fixed,
          fmt("Rankine seakeeping with damping zones at zero speed: A33, B33, A55, B55, X3, X5 of the exact Green function within %.3f, "
              "Raw fixed %.4g vs %.4g", d, z.raw_fixed, e.raw_fixed));
    // the limit of large frequency: at zero speed A_inf of the panel solver, no B_inf, C_speed; at speed B_inf35 = -B_inf53
    // (exact with Tuck's theorem, by reciprocity; the direct pressure approaches it slowly with the mesh: 15 % here, 8 % on
    // 120 x 24 panels)
    const auto i0 = rs.infinite_frequency(0.0);
    panel_options pa;
    pa.rho = rho; pa.g = g; pa.w = {2.0}; pa.beta = {M_PI}; pa.verbose = false;
    const hydro_db da = panel_solver(pm, pa).solve();
    const double ea = std::max(std::fabs(i0.A(2,2)/da.Ainf(2,2) - 1.0), std::fabs(i0.A(4,4)/da.Ainf(4,4) - 1.0));
    const auto iu = rs.infinite_frequency(so.U);
    rankine_options rt = ro;
    rt.direct_pressure = false;
    const auto it = rankine_seakeeping(pm, rt).infinite_frequency(so.U);
    check(ea < 0.02 && i0.B.norm() < 1e-9*i0.A.norm() && i0.C.norm() < 1e-9*i0.A.norm()
          && std::fabs(it.B(2,4) + it.B(4,2)) < 0.05*std::fabs(it.B(2,4)) && it.B(2,4) > 0.0
          && std::fabs(iu.B(2,4) + iu.B(4,2)) < 0.2*std::fabs(iu.B(2,4)) && std::fabs(iu.B(2,4)/it.B(2,4) - 1.0) < 0.2,
          fmt("Rankine infinite frequency: A33, A55 of the panel solver's A_inf within %.4f at zero speed; B_inf35, B_inf53 %.4g %.4g "
              "(direct pressure), B_inf35 %.4g (Tuck's theorem)", ea, iu.B(2,4), iu.B(4,2), it.B(2,4)));
    // the m-terms from surface derivatives: a hemisphere pitching about its centre does not move its surface (n5 = 0) and,
    // in the double-body flow, m5 = 0 as well, so B_inf35 = B_inf53 = C_inf55 = 0 (the one-sided difference off the hull
    // gives |B_inf35| = 0.33 U A_inf33/R on any mesh); Tuck's theorem and the direct pressure agree (C_inf33)
    {
        panel_mesh hs;
        hs.append(panel_mesh::sphere(1.0, 0.0, 32, 12), 0);
        rankine_options rh;
        rh.verbose = false;
        const auto hd = rankine_seakeeping(hs, rh).infinite_frequency(1.0);
        rh.direct_pressure = false;
        const auto ht = rankine_seakeeping(hs, rh).infinite_frequency(1.0);
        const double a33 = hd.A(2,2);
        const double es = std::max({std::fabs(hd.B(2,4)), std::fabs(hd.B(4,2)), std::fabs(ht.B(2,4)), std::fabs(ht.B(4,2)),
                                    std::fabs(hd.C(4,4)), std::fabs(ht.C(4,4))})/a33;
        const double ec = std::fabs(hd.C(2,2)/ht.C(2,2) - 1.0);
        check(es < 0.01 && ec < 0.08, fmt("Rankine m-terms, hemisphere at speed: B_inf35, B_inf53, C_inf55 %.1e of U A_inf33/R; C_inf33 "
                                          "direct and by Tuck's theorem within %.3f", es, ec));
    }
    // the momentum the base flow carries through the hull (hull_flux): with the uniform stream and with the faded
    // double-body flow W . n is not zero and the pressure integral alone leaves B_inf33, B_inf55 and unequal cross terms
    // on a hull without fore-aft symmetry (a Wigley hull, its beam 0.5 to 1.5 times from stern to bow); with the flux
    // B_inf35 = -B_inf53 (Timman and Newman) and no B_inf55
    {
        const double Lw = 2.0;
        const panel_mesh w = panel_mesh::wigley(Lw, 0.3, 0.125, 30, 6);
        panel_mesh pa;
        for(const panel &q : w.p)
        {
            std::vector<Vec3> v;
            for(int k = 0; k < q.nv; ++k) {Vec3 x = q.v[k]; x(1) *= 1.0 + x(0)/Lw; v.push_back(x);}
            pa.add(v, 0);
        }
        double s0[2], s1[2], d0[2], d1[2], b35 = 0.0;
        for(int db = 0; db < 2; ++db)
        {
            rankine_options rf;
            rf.verbose = false;
            rf.double_body = db == 1;
            if(db) {rf.fade_potential = true; rf.fade.push_back({-0.9, -0.7}); rf.fade.push_back({0.9, 0.7});}
            const auto a0 = rankine_seakeeping(pa, rf).infinite_frequency(1.0);
            rf.hull_flux = true;
            const auto a1 = rankine_seakeeping(pa, rf).infinite_frequency(1.0);
            s0[db] = std::fabs(a0.B(2,4) + a0.B(4,2))/std::fabs(a1.B(2,4)); s1[db] = std::fabs(a1.B(2,4) + a1.B(4,2))/std::fabs(a1.B(2,4));
            d0[db] = std::fabs(a0.B(4,4)); d1[db] = std::fabs(a1.B(4,4));
            b35 = a1.B(2,4);
        }
        rankine_options rn;
        rn.verbose = false;
        const auto n0 = rankine_seakeeping(pa, rn).infinite_frequency(1.0);
        rn.hull_flux = true;
        const auto n1 = rankine_seakeeping(pa, rn).infinite_frequency(1.0);
        char bf[400];
        std::snprintf(bf, sizeof bf, "hull flux, hull without fore-aft symmetry: |B_inf35 + B_inf53|/B_inf35 %.3f -> %.3f (uniform stream), "
                      "%.3f -> %.3f (faded); |B_inf55| %.3f -> %.3f, %.3f -> %.3f; double body without fades changed by %.1e",
                      s0[0], s1[0], s0[1], s1[1], d0[0], d1[0], d0[1], d1[1], (n1.B - n0.B).norm()/n0.B.norm());
        check(s1[0] < 0.1 && s1[1] < 0.1 && s0[0] > 0.4 && d1[0] < 0.2*d0[0] && d1[1] < 0.2*d0[1] && b35 > 0.0
              && (n1.B - n0.B).norm() < 0.02*n0.B.norm(), bf);
    }
    // the steady pressure's restoring (steady_restoring): a hemisphere turned about its centre is the same body in the same
    // flow, so the pitch gives no force (the gradient's part, the turning of the normals and the waterline strip cancel);
    // the heave term against the quadrature of the analytic flow about the sphere, Phi = -U x (1 + R^3/(2 r^3)); none with
    // the uniform stream
    {
        panel_mesh hs;
        hs.append(panel_mesh::sphere(1.0, 0.0, 48, 16), 0);
        rankine_options rh;
        rh.verbose = false;
        const double U = 1.0;
        const MatX Cs = rankine_seakeeping(hs, rh).steady_restoring(U);
        rh.double_body = false;
        const MatX Cu = rankine_seakeeping(hs, rh).steady_restoring(U);
        auto q = [&](const Vec3 &x)
        {
            const double r = x.norm(), r3 = r*r*r;
            const Vec3 W = Vec3(-U, 0.0, 0.0) - 0.5*U*(Vec3(1.0, 0.0, 0.0)/r3 - 3.0*x(0)*x/(r3*r*r));
            return 0.5*(W.squaredNorm() - U*U);
        };
        double c33 = 0.0;
        const int na = 400, nb = 200;
        for(int ia = 0; ia < na; ++ia)
            for(int ib = 0; ib < nb; ++ib)
            {
                const double th = 2.0*M_PI*(ia + 0.5)/na, be = 0.5*M_PI*(ib + 0.5)/nb;      // be: the depth angle
                const Vec3 n(std::cos(be)*std::cos(th), std::cos(be)*std::sin(th), -std::sin(be));
                const double h = 1.0e-5;
                const double dqz = (q(n + Vec3(0.0, 0.0, h)) - q(n - Vec3(0.0, 0.0, h)))/(2.0*h);
                c33 += -rh.rho*dqz*n(2)*std::cos(be)*(2.0*M_PI/na)*(0.5*M_PI/nb);
            }
        const double sc = rh.rho*U*U;
        const double e5 = std::max(std::fabs(Cs(0,4)), std::fabs(Cs(2,4)))/sc, e3 = std::fabs(Cs(2,2)/c33 - 1.0);
        check(e5 < 0.05 && e3 < 0.05 && std::fabs(c33) > 0.1*sc && Cu.norm() == 0.0,
              fmt("steady restoring, hemisphere: pitch about the centre gives %.1e of rho U^2 R^2; C33 %.4g against %.4g N/m (analytic flow)",
                  e5, Cs(2,2), c33));
    }
    // the time-domain database: written and read back with the speed terms
    seakeeping_options sd = so;
    sd.w0 = {std::sqrt(g*2.0*M_PI/(1.5*L)), std::sqrt(g*2.0*M_PI/(1.0*L))};
    const std::vector<seakeeping_result> rsd = rs.solve(sd);
    const hydro_db db = rs.database(rsd, sd);
    db.write("coral_panel_test_speed.db");
    hydro_db rd;
    rd.read("coral_panel_test_speed.db");
    std::remove("coral_panel_test_speed.db");
    check(rd.has_speed() && std::fabs(rd.speed - so.U) < 1e-12 && (rd.Binf - db.Binf).norm() < 1e-9*db.Binf.norm()
          && (rd.Cspeed - db.Cspeed).norm() < 1e-9*db.Cspeed.norm() && rd.w[0] < rd.w[1] && rd.D[0][0](0) < 0.0,
          fmt("Rankine database: speed %.4g, B_inf, C_speed, encounter frequencies %.4g %.4g, the added resistance as drift %.4g read back",
              rd.speed, rd.w[0], rd.w[1], rd.D[0][0](0)));
    // the added resistance given per result (the near field; `drift near|uniform`), sorted with the encounter frequencies
    const hydro_db dbn = rs.database(rsd, sd, {rsd[0].raw_near, rsd[1].raw_near});
    const int lo = rsd[0].we < rsd[1].we ? 0 : 1;
    bool short_refused = false;
    try {rs.database(rsd, sd, {rsd[0].raw_near});} catch(const std::exception &) {short_refused = true;}
    check(dbn.D[0][0](0) == -rsd[lo].raw_near && dbn.D[1][0](0) == -rsd[1 - lo].raw_near && db.D[0][0](0) == -rsd[lo].raw
          && rsd[0].raw_near != rsd[0].raw && short_refused,
          fmt("Rankine database: the near field as drift (%.4g, far %.4g); one value short refused", dbn.D[0][0](0), db.D[0][0](0)));
}

// hierarchical matrices (coral_panel_hmatrix): the 1/r kernel and its gradient between two plates of points, with the image
// about y = 0, against the dense product; GMRES on a small non-symmetric complex system; the Rankine method with the
// iterative solver against the dense LU (head and oblique waves, upwind and damping zones)
static void test_rankine_iterative()
{
    // two plates: z = 0 (60 x 20) and z = -0.3 (40 x 10), y > 0
    std::vector<Vec3> x;
    std::vector<double> r;
    for(int j = 0; j < 20; ++j) for(int i = 0; i < 60; ++i) {x.push_back(Vec3(0.05*i, 0.05*(j + 0.5), 0.0)); r.push_back(0.035);}
    for(int j = 0; j < 10; ++j) for(int i = 0; i < 40; ++i) {x.push_back(Vec3(0.75*0.05*i + 0.5, 0.07*(j + 0.5), -0.3)); r.push_back(0.04);}
    const int n = (int)x.size();
    auto ker = [&](int i, int j, double *k)
    {
        k[0] = k[1] = 0.0;
        for(int m = 0; m < 2; ++m)
        {
            const Vec3 s = m == 0 ? x[j] : Vec3(x[j](0), -x[j](1), x[j](2));
            const Vec3 d = x[i] - s;
            const double dd = std::max(d.norm(), 0.5*r[j]);
            k[0] += 1.0/dd;
            k[1] += -d(2)/(dd*dd*dd);
        }
    };
    hmatrix_options ho;
    ho.eps = 1e-7; ho.leaf = 16; ho.mirror_y = true;
    const hmatrix H(x, x, r, 2, ker, ho);
    Eigen::MatrixXd X = Eigen::MatrixXd::Random(n, 2), D0(n, n), D1(n, n);
    for(int i = 0; i < n; ++i)
        for(int j = 0; j < n; ++j) {double k[2]; ker(i, j, k); D0(i, j) = k[0]; D1(i, j) = k[1];}
    std::vector<Eigen::MatrixXd> Y;
    H.apply({0, 1}, X, Y);
    const double e0 = (Y[0] - D0*X).norm()/(D0*X).norm(), e1 = (Y[1] - D1*X).norm()/(D1*X).norm();
    check(e0 < 1e-6 && e1 < 1e-5 && H.ratio() < 0.6 && std::fabs(H.entry(0, 7, 1203) - D0(7, 1203)) < 1e-6*D0.cwiseAbs().maxCoeff(),
          fmt("hmatrix: 1/r and its z-derivative with the image about y = 0, %.0f points: product within %.1e and %.1e, stored %.3f of dense",
              n, e0, e1, H.ratio()));
    // GMRES: A = I + 0.5 random/sqrt(m) (complex), restarted and right-preconditioned by the diagonal
    const int m = 120;
    Eigen::MatrixXcd A = Eigen::MatrixXcd::Identity(m, m) + 0.5/std::sqrt((double)m)*Eigen::MatrixXcd::Random(m, m);
    const Eigen::VectorXcd b = Eigen::VectorXcd::Random(m);
    Eigen::VectorXcd xs;
    const Eigen::VectorXcd dg = A.diagonal();
    const gmres_result gr = gmres([&](const Eigen::VectorXcd &v, Eigen::VectorXcd &w) {w = A*v;},
                                  [&](const Eigen::VectorXcd &v, Eigen::VectorXcd &w) {w = v.cwiseQuotient(dg);}, b, xs, 1e-10, 15, 500);
    const double eg = (A*xs - b).norm()/b.norm();
    check(gr.converged && eg < 1e-9, fmt("gmres: restarted (15), converged in %.0f iterations, residual %.1e", gr.iterations, eg));
    // transport along a line, x_i - 0.95 x_(i - 1) = b_i: a short restart loses what crossed the line (the free surface of the Rankine
    // solver on wide grids; rankine_options::gmres_restart)
    int its[2];
    double ex = 0.0;
    for(int c = 0; c < 2; ++c)
    {
        Eigen::VectorXcd bt = Eigen::VectorXcd::Zero(m), xt;
        bt(0) = 1.0;
        const gmres_result gt = gmres([&](const Eigen::VectorXcd &v, Eigen::VectorXcd &q) {q = v; q.tail(m - 1) -= 0.95*v.head(m - 1);}, {}, bt, xt, 1e-10, c ? 300 : 20, 3000);
        its[c] = gt.iterations;
        for(int i = 0; i < m; ++i) ex = std::max(ex, std::abs(xt(i) - std::pow(0.95, i)));
    }
    check(its[1] <= m && its[0] > 2*its[1] && ex < 1e-7, fmt("gmres: transport over 120 points, %.0f steps restarted after 20, %.0f after 300, both within %.0e", its[0], its[1], ex));

    // Rankine: Wigley III at Fn 0.3, dense LU and iterative
    const double L = 3.0, g = 9.81, rho = 999.1;
    panel_mesh pm;
    pm.append(panel_mesh::wigley(L, 0.3, 0.1875, 30, 6, 0.2), 0, 1.0, 0.0, Vec3::Zero());
    rankine_options ro;
    ro.rho = rho; ro.g = g; ro.fs_per_wave = 8; ro.verbose = false;
    seakeeping_options so;
    so.U = 0.3*std::sqrt(g*L);
    so.cog = Vec3(0.0, 0.0, -0.0175);
    so.inertia = (rho*pm.hydrostatics(0).volume*0.75*0.75)*Mat3::Identity();
    so.free = {2, 4};
    so.w0 = {std::sqrt(g*2.0*M_PI/(1.5*L))};
    auto relm = [](const Eigen::MatrixXcd &a, const Eigen::MatrixXcd &b) {return (a - b).norm()/std::max(b.norm(), 1e-300);};
    for(int cs = 0; cs < 3; ++cs)
    {
        rankine_options rd = ro;
        seakeeping_options sc = so;
        if(cs == 1) {sc.beta = 150.0*M_PI/180.0; sc.free = {1, 2, 3, 4, 5};}       // oblique: both parities
        if(cs == 2) rd.radiation = 2;                                             // damping zones
        rankine_options ri = rd;
        ri.solver = 1;
        ri.aca_leaf = 16;
        const seakeeping_result a = rankine_seakeeping(pm, rd).solve(sc)[0], b = rankine_seakeeping(pm, ri).solve(sc)[0];
        const double eA = relm(b.A.cast<std::complex<double>>(), a.A.cast<std::complex<double>>()), eB = relm(b.B.cast<std::complex<double>>(), a.B.cast<std::complex<double>>());
        const double eX = relm(b.X, a.X), ex = relm(b.xi, a.xi);
        const double er = std::fabs(b.raw - a.raw)/std::fabs(a.raw), en = std::fabs(b.raw_near - a.raw_near)/std::fabs(a.raw_near);
        const char *name = cs == 0 ? "head waves" : (cs == 1 ? "150 deg, five modes" : "damping zones");
        char msg[320];
        std::snprintf(msg, sizeof(msg), "Rankine iterative (H-matrix, GMRES) = dense LU, %s: A, B within %.1e, %.1e; X, xi %.1e, %.1e; "
                      "raw far %.1e near %.1e", name, eA, eB, eX, ex, er, en);
        check(std::max({eA, eB, eX, ex}) < 1e-5 && er < 1e-4 && en < 1e-4, msg);
        if(cs != 0) continue;
        // the preconditioner on blocks (precond_block; multiplicative Schwarz along x): the same solution
        for(const double ov : {4.0, 40.0})
        {
            rankine_options rb = ri;
            rb.precond_block = 1000; rb.precond_overlap = ov;
            rb.verbose = getenv("CORAL_TEST_VERBOSE") != nullptr;
            const seakeeping_result c = rankine_seakeeping(pm, rb).solve(sc)[0];
            const double fA = relm(c.A.cast<std::complex<double>>(), a.A.cast<std::complex<double>>()), fB = relm(c.B.cast<std::complex<double>>(), a.B.cast<std::complex<double>>());
            const double fX = relm(c.X, a.X), fx = relm(c.xi, a.xi), fr = std::fabs(c.raw - a.raw)/std::fabs(a.raw);
            check(std::max({fA, fB, fX, fx}) < 1e-5 && fr < 1e-4,
                  fmt("Rankine iterative, the preconditioner on blocks of 1000 unknowns, overlap %.0f dx = dense LU: A, B within %.1e, %.1e; "
                      "xi %.1e, raw far %.1e", ov, std::max(fA, fB), std::max(fX, fx), fr));
        }
    }
    // several headings at one encounter frequency solved together (one system, a diffraction column per heading) = each
    // alone: 120, 150 and 180 deg (oblique: both parities), the wave frequency of each from w_e; dense and iterative
    {
        const double we = 3.2;
        const std::vector<double> bh = {120.0*M_PI/180.0, 150.0*M_PI/180.0, M_PI};
        std::vector<std::vector<double>> w0;
        for(double b : bh)
        {
            const double c = -so.U*std::cos(b)/g;
            w0.push_back({2.0*we/(1.0 + std::sqrt(1.0 + 4.0*c*we))});
        }
        double e = 0.0;
        for(int sv = 0; sv < 2; ++sv)
        {
            rankine_options rd = ro;
            rd.solver = sv;
            rd.aca_leaf = 16;
            seakeeping_options sc = so;
            sc.free = {1, 2, 3, 4, 5};
            rankine_seakeeping rs(pm, rd);
            const auto all = rs.solve_headings(sc, bh, w0);
            for(size_t j = 0; j < bh.size(); ++j)
            {
                seakeeping_options s1 = sc;
                s1.beta = bh[j];
                s1.w0 = w0[j];
                const seakeeping_result a = rs.solve(s1)[0], &b = all[j][0];
                // head waves alone: the antisymmetric modes not solved (their A zero), together they are: the symmetric block
                MatX Aa = a.A, Ab = b.A;
                if(std::fabs(std::sin(bh[j])) < 1e-9)
                    for(int r1 = 0; r1 < 6; ++r1) for(int c1 = 0; c1 < 6; ++c1) if(r1 % 2 || c1 % 2) Aa(r1, c1) = Ab(r1, c1) = 0.0;
                e = std::max({e, relm(Ab.cast<std::complex<double>>(), Aa.cast<std::complex<double>>()), relm(b.X, a.X), relm(b.xi, a.xi),
                              std::fabs(b.raw - a.raw)/std::fabs(a.raw), std::fabs(b.raw_near - a.raw_near)/std::fabs(a.raw_near),
                              std::fabs(b.we - we)/we});
            }
        }
        check(e < 1e-8, fmt("Rankine: three headings at one encounter frequency solved together = each alone, dense and iterative (%.1e)", e));
    }
}

static void test_resistance()
{
    const double L = 1.0, B = 0.1, T = 0.0625, g = 9.81, rho = 1000.0;
    const panel_mesh w = panel_mesh::wigley(L, B, T, 80, 16);
    resistance_options o;
    o.rho = rho; o.g = g; o.verbose = false;
    const double ref[2][2] = {{0.3, 3.186599e-4}, {0.5, 6.721241e-4}};
    double e = 0.0;
    for(const auto &r : ref)
    {
        const double U = r[0]*std::sqrt(g*L);
        e = std::max(e, std::fabs(michell_resistance(w, U, o)/(0.5*rho*U*U) - r[1])/r[1]);
    }
    check(e < 5e-3, fmt("Michell, Wigley hull 80 x 16 panels against the analytic hull (Fr 0.3, 0.5): %.1e", e));
    const hull_waterline wl = waterline(w);
    check(std::fabs(wl.xb - wl.xs - L) < 1e-5 && std::fabs(wl.half_breadth(0.0) - 0.5*B) < 1e-5,
          "waterline of the Wigley mesh: length L, half breadth B/2 amidships");
    // hemisphere: the double-body flow is the sphere's, |v| = 3/2 U sin(angle from the x axis)
    {
        const panel_mesh hs = panel_mesh::sphere(1.0, 0.0, 48, 24);
        resistance_options oh = o;
        dawson_solver d(hs, oh);
        double em = 0.0;
        // compare at the panel centroids (unit radius projection)
        panel_mesh half;
        for(const panel &q : hs.p) if(q.c(1) > 0.0) half.p.push_back(q);
        for(size_t i=0; i<half.p.size() && i<d.db_v.size(); ++i)
        {
            const Vec3 r = half.p[i].c.normalized();
            const double ex = 1.5*std::sqrt(std::max(0.0, 1.0 - r(0)*r(0)));
            em = std::max(em, std::fabs(d.db_v[i].norm() - ex));
        }
        check(em < 2e-2, fmt("double-body flow about a hemisphere (48 x 24): |v|/U against 3/2 sin: %.1e", em));
    }
    // Dawson at Fr 0.3, a coarse hull
    {
        resistance_options od = o;
        const panel_mesh wc = panel_mesh::wigley(L, B, T, 40, 8);   // the default free-surface grid (24 per wave)
        dawson_solver d(wc, od);
        resistance_result r;
        r.L = L; r.S = waterline(wc).S; r.U = 0.3*std::sqrt(g*L);
        d.solve(r.U, r);
        double up = 0.0, mx = 0.0;
        for(size_t k=0; k<d.fs_c.size(); ++k)
        {
            mx = std::max(mx, std::fabs(d.fs_zeta[k]));
            if(d.fs_c[k](0) > 0.5*L + 0.1*L) up = std::max(up, std::fabs(d.fs_zeta[k]));
        }
        check(up < 0.05*mx, fmt("Dawson, Wigley Fr 0.3: the elevation ahead of the bow (> 0.1 L) is %.3f of the largest", up/mx));
        // the transverse waves behind the stern: the wave number of the largest Fourier amplitude of the elevation along
        // the grid row next to the centre plane
        double ymin = 1e300;
        for(const Vec3 &c : d.fs_c) if(c(0) < -0.6*L) ymin = std::min(ymin, c(1));
        std::vector<std::pair<double, double>> cl;
        for(size_t k=0; k<d.fs_c.size(); ++k)
            if(d.fs_c[k](0) < -0.6*L && std::fabs(d.fs_c[k](1) - ymin) < 1e-9) cl.push_back({d.fs_c[k](0), d.fs_zeta[k]});
        const double k0 = g/(r.U*r.U);
        double kbest = 0.0, abest = 0.0;
        for(double kk = 0.5*k0; kk <= 1.5*k0; kk += 0.005*k0)
        {
            std::complex<double> a = 0.0;
            for(const auto &c : cl) a += c.second*std::exp(std::complex<double>(0.0, kk*c.first));
            if(std::abs(a) > abest) {abest = std::abs(a); kbest = kk;}
        }
        check(std::fabs(kbest/k0 - 1.0) < 0.1, fmt("Dawson: transverse waves behind the stern at %.3f g/U^2", kbest/k0));
        const double cw = r.cw(r.dawson_p, rho), cm = r.cw(michell_resistance(wc, r.U, o), rho);
        check(r.dawson_fz < 0.0 && cw > 0.6*cm && cw < 1.1*cm && std::fabs(r.dawson_db) < 1e-10*std::fabs(r.dawson_p),
              fmt("Dawson, Wigley Fr 0.3: Cw %.3e (Michell %.3e), sinkage force down, no double-body drag (fore-aft symmetric)", cw, cm));
        // fs_points 3: the three-point upwind difference gives the same waves and resistance without the short waves
        // the four-point one leaves far behind the stern (the roughness of the last third of the centre row)
        {
            resistance_options o3 = od;
            o3.fs_points = 3;
            dawson_solver d3(wc, o3);
            resistance_result r3;
            r3.L = L; r3.S = r.S; r3.U = r.U;
            d3.solve(r3.U, r3);
            std::vector<std::pair<double, double>> c3;
            for(size_t k=0; k<d3.fs_c.size(); ++k)
                if(d3.fs_c[k](0) < -0.6*L && std::fabs(d3.fs_c[k](1) - ymin) < 1e-9) c3.push_back({d3.fs_c[k](0), d3.fs_zeta[k]});
            double k3 = 0.0, a3 = 0.0;
            for(double kk = 0.5*k0; kk <= 1.5*k0; kk += 0.005*k0)
            {
                std::complex<double> a = 0.0;
                for(const auto &c : c3) a += c.second*std::exp(std::complex<double>(0.0, kk*c.first));
                if(std::abs(a) > a3) {a3 = std::abs(a); k3 = kk;}
            }
            const double cw3 = r3.cw(r3.dawson_p, rho);
            check(c3.size() == cl.size() && std::fabs(k3/k0 - 1.0) < 0.1 && std::fabs(cw3/cw - 1.0) < 0.1,
                  fmt("Dawson, fs_points 3: transverse waves at %.3f g/U^2, Cw %.3f of the four-point one", k3/k0, cw3/cw));
            coral_case c;
            bool bad = false;
            try
            {
                c.read_string("rho 1000\ngravity 0 0 -9.81\ntime dt 1 end 0\n"
                              "resistance w panel wigley 1 0.1 0.0625 40 8 froude 0.3 method dawson fs_points 9\n", ".");
            }
            catch(const std::exception &) {bad = true;}
            check(bad, "resistance keyword: fs_points outside 2 - 8 fails");
        }
    }
    // the keyword writes the table
    {
        coral_case c;
        bool ok = true;
        try
        {
            c.read_string("rho 1000\ngravity 0 0 -9.81\ntime dt 1 end 0\n"
                          "resistance w panel wigley 1 0.1 0.0625 40 8 froude 0.5 method michell save coral_resistance_test.dat\n", ".");
        }
        catch(const std::exception &ex) {ok = false; std::cout<<ex.what()<<std::endl;}
        std::ifstream f("coral_resistance_test.dat");
        std::string l;
        int n = 0;
        double U = 0.0, Fr = 0.0;
        while(std::getline(f, l)) if(!l.empty() && l[0] != '#') {std::sscanf(l.c_str(), "%lf %lf", &U, &Fr); ++n;}
        std::remove("coral_resistance_test.dat");
        check(ok && n == 1 && std::fabs(Fr - 0.5) < 1e-12 && std::fabs(U/(0.5*std::sqrt(9.81)) - 1.0) < 1e-5,
              "resistance keyword: one row per speed, U from the Froude number and the waterline length");
    }
    // running_trim: a Wigley hull with wall sides above the water (freeboard 0.3 T), both sides
    {
        const int nx = 40, nz = 8, nf = 3;
        panel_mesh full;
        auto hy = [&](double x, double z) {const double xi = 2.0*x/L; return 0.5*B*(1.0 - xi*xi)*(z < 0.0 ? 1.0 - z*z/(T*T) : 1.0);};
        for(int i=0; i<nx; ++i)
            for(int k=0; k<nz+nf; ++k)
            {
                const double x0 = -0.5*L + L*i/nx, x1 = -0.5*L + L*(i + 1)/nx;
                auto zk = [&](int q) {return q <= nz ? -T + T*q/nz : 0.3*T*(q - nz)/nf;};
                const double z0 = zk(k), z1 = zk(k + 1);
                const Vec3 a(x0, hy(x0, z0), z0), b(x1, hy(x1, z0), z0), c(x1, hy(x1, z1), z1), d(x0, hy(x0, z1), z1);
                auto mir = [](const Vec3 &v) {return Vec3(v(0), -v(1), v(2));};
                full.add({a, d, c, b}, 0);
                full.add({mir(a), mir(b), mir(c), mir(d)}, 0);
            }
        // the cut: at rest the part below z = 0 with outward normals; sunk by d the volume grows by Aw d (wall sides),
        // pitched by a small angle by Sx theta
        const panel_mesh rest = full.below_water();
        const panel_hydrostatics h0 = rest.hydrostatics(0);
        bool out = true;
        for(const panel &q : rest.p) if(q.n(1)*q.c(1) < 0.0 || q.c(2) > 0.0) out = false;
        int wl = 0;                                         // waterline edges: one per cell along the hull and side
        for(const panel &q : rest.p)
            for(int i=0; i<q.nv; ++i)
                if(std::fabs(q.v[i](2)) < 1.0e-9 && std::fabs(q.v[(i + 1)%q.nv](2)) < 1.0e-9) ++wl;
        const double dz = 0.1*T, th = 0.01;
        const panel_hydrostatics h1 = full.below_water(-dz).hydrostatics(0), h2 = full.below_water(0.0, th).hydrostatics(0),
                                 h3 = full.below_water(0.0, -th).hydrostatics(0);
        check(out && wl == 2*nx && rest.size() >= 2*nx*nz && rest.size() <= 2*nx*(nz + 1) && std::fabs(h0.volume/(4.0/9.0*L*B*T) - 1.0) < 2e-2
              && std::fabs((h1.volume - h0.volume)/(h0.awp*dz) - 1.0) < 1e-9 && std::fabs(h1.awp/h0.awp - 1.0) < 1e-12,
              fmt("below_water: the hull at rest (V %.5f of the Wigley hull's), sunk by 0.1 T: dV/(Aw dz) - 1 = %.1e",
                  h0.volume/(4.0/9.0*L*B*T), (h1.volume - h0.volume)/(h0.awp*dz) - 1.0));
        // fore-aft symmetric: the same volume bow down and bow up, the centre of buoyancy moves by (Ixx/V + z_B) theta
        check(std::fabs(h2.volume/h3.volume - 1.0) < 1e-9 && std::fabs(h2.cob(0) + h3.cob(0)) < 1e-9
              && std::fabs(h2.cob(0)*h2.volume/((h0.sxx + h0.volume*h0.cob(2))*th) - 1.0) < 5e-3,
              fmt("below_water: pitched by 0.01 rad, V x_B/((Ixx + V z_B) theta) = %.4f, the same volume bow up and bow down (%.1e)",
                  h2.cob(0)*h2.volume/((h0.sxx + h0.volume*h0.cob(2))*th), h2.volume/h3.volume - 1.0));
        // the balance at Fr 0.3: converged, weight = buoyancy + dynamic lift at the position returned, the first
        // solution's estimate close to it, a heavier ship deeper by dm/(rho Aw)
        resistance_options ot = o;
        ot.michell = false; ot.running_trim = true;
        ot.U = {0.3*std::sqrt(g*L)};
        const resistance_result r = ship_resistance(full, ot)[0];
        const panel_hydrostatics hr = full.below_water(r.sinkage, -r.trim*M_PI/180.0).hydrostatics(0);
        const double bal = (r.dawson_fzt + rho*g*(hr.volume - h0.volume))/std::fabs(r.dawson_fzt);
        const double mom = (r.dawson_my - rho*g*(hr.volume*hr.cob(0) - h0.volume*h0.cob(0)))/(std::fabs(r.dawson_fzt)*L);
        char bf[256];
        std::snprintf(bf, sizeof(bf), "running trim, Wigley Fr 0.3: %d solutions, sinkage %.3e L (first estimate %.3e), trim %.4f deg (%.4f), "
                      "the balance left %.1e, %.1e", r.iterations, r.sinkage/L, r.sinkage_fixed/L, r.trim, r.trim_fixed, bal, mom);
        check(r.converged && r.iterations >= 2 && r.iterations <= 6 && r.sinkage < 0.0 && std::fabs(bal) < 2e-2 && std::fabs(mom) < 2e-2
              && std::fabs(r.sinkage/r.sinkage_fixed - 1.0) < 0.2 && r.dawson_p > 0.0 && r.dawson_p_fixed > 0.0, bf);
        resistance_options om = ot;
        om.mass = 1.02*rho*h0.volume;
        const resistance_result rm = ship_resistance(full, om)[0];
        check(rm.converged && std::fabs((rm.sinkage - r.sinkage)/(-0.02*h0.volume/h0.awp) - 1.0) < 0.05,
              fmt("running trim: 2 %% more mass, the hull %.4f of dm/(rho Aw) deeper", (rm.sinkage - r.sinkage)/(-0.02*h0.volume/h0.awp)));
        // a hull without freeboard is refused; the keyword
        bool refused = false;
        try {ship_resistance(rest, ot);}
        catch(const std::exception&) {refused = true;}
        {
            std::ofstream f("coral_running_trim_test.gdf");
            f<<"test hull with freeboard\n1.0 9.81\n0 0\n"<<full.size()<<"\n";
            f.precision(12);
            for(const panel &q : full.p) for(int k=0; k<4; ++k) f<<q.v[k](0)<<" "<<q.v[k](1)<<" "<<q.v[k](2)<<"\n";
        }
        coral_case c;
        bool ok = true;
        try
        {
            c.read_string("rho 1000\ngravity 0 0 -9.81\ntime dt 1 end 0\n"
                          "resistance w panel coral_running_trim_test.gdf froude 0.3 method dawson running_trim iterations 8 tolerance 1e-5 "
                          "save coral_running_trim_test.dat\n", ".");
        }
        catch(const std::exception &ex) {ok = false; std::cout<<ex.what()<<std::endl;}
        std::ifstream f("coral_running_trim_test.dat");
        std::string l;
        double v[22] = {0.0};
        int n = 0;
        while(std::getline(f, l))
            if(!l.empty() && l[0] != '#')
            {
                std::istringstream is(l);
                while(n < 22 && is>>v[n]) ++n;
            }
        std::remove("coral_running_trim_test.gdf");
        std::remove("coral_running_trim_test.dat");
        check(refused && ok && n == 22 && (int)v[15] == r.iterations && v[16] == 1.0 && std::fabs(v[13]/r.sinkage - 1.0) < 1e-4
              && std::fabs(v[14]/r.trim - 1.0) < 1e-3 && std::fabs(v[17]/r.sinkage_fixed - 1.0) < 1e-4,
              "running trim: a hull without freeboard refused; the keyword writes the balance, the solutions and the fixed-position estimate");
    }
}

// solver iterative of the zero-speed solver and of Dawson's method (hierarchical matrices, GMRES; coral_panel_hmatrix): the
// same results as the dense LU. Clusters of 16 panels, so that the small meshes have low-rank blocks
static void test_solver_iterative()
{
    auto dif = [](const hydro_db &a, const hydro_db &b, bool drift)
    {
        double e = 0.0;
        for(size_t k = 0; k < a.A.size(); ++k)
        {
            e = std::max({e, (a.A[k] - b.A[k]).norm()/b.A[k].norm(), (a.B[k] - b.B[k]).norm()/b.B[k].norm()});
            for(size_t h = 0; h < a.X[k].size(); ++h)
            {
                e = std::max(e, (a.X[k][h] - b.X[k][h]).norm()/b.X[k][h].norm());
                if(drift) e = std::max(e, (a.D[k][h] - b.D[k][h]).norm()/b.D[k][h].norm());
            }
        }
        return std::max(e, (a.Ainf - b.Ainf).norm()/b.Ainf.norm());
    };
    // a hemisphere with the symmetry about y = 0 and the mean drift; without the symmetry in finite depth; a cylinder
    // with a lid
    double e[3];
    for(int cs = 0; cs < 3; ++cs)
    {
        panel_mesh m = cs == 2 ? panel_mesh::cylinder(1.0, 1.0, 24, 8, 4) : panel_mesh::sphere(1.0, 0.0, 32, 10);
        if(cs == 2) m.add_lid();
        panel_options o; o.rho = 1000.0; o.g = 9.81; o.verbose = false;
        o.w = {1.0, 3.0}; o.beta = {M_PI/6.0};
        if(cs == 0) {o.drift = 1; o.drift_method = 2;}
        if(cs == 1) {o.depth = 4.0; o.symmetry = false;}
        const hydro_db d0 = panel_solver(m, o).solve();
        o.solver = 1; o.aca_leaf = 16;
        const hydro_db d1 = panel_solver(m, o).solve();
        e[cs] = dif(d1, d0, cs == 0);
    }
    check(e[0] < 1e-6 && e[1] < 1e-6 && e[2] < 1e-6,
          fmt("panel solver iterative = dense LU (A, B, X, A_inf): hemisphere, half, with the drift %.1e; finite depth, no symmetry %.1e; "
              "cylinder with a lid %.1e", e[0], e[1], e[2]));
    // what the iterative solver does not do is refused; the keyword
    {
        const panel_mesh m = panel_mesh::sphere(1.0, 0.0, 8, 4);
        panel_options o; o.verbose = false; o.w = {1.0}; o.beta = {0.0}; o.solver = 1; o.interaction = true;
        bool r1 = false, r2 = false;
        try {panel_solver s(m, o);} catch(const std::exception &) {r1 = true;}
        o.interaction = false;
        try {panel_solver s(m, o); seakeeping_options so; so.U = 1.0; so.w0 = {2.0}; s.seakeeping(so);} catch(const std::exception &) {r2 = true;}
        hydro_db d[2];
        for(int i = 0; i < 2; ++i)
        {
            coral_case c;
            c.read_string(std::string("gravity 0 0 -9.81\nrho 1000\ntime dt 0.01 end 0.1\nbody buoy mass 2146.8 inertia 500 500 500 cog 0 0 0\n"
                          "hydro bem panel sphere 1.0 24 8 bodies buoy frequencies 1.0 3.0 2 headings 0 90 ")
                          + (i ? "solver iterative aca_leaf 16 " : "") + "save coral_panel_iter_test.db\n");
            d[i].read("coral_panel_iter_test.db");
            std::remove("coral_panel_iter_test.db");
        }
        const double ek = dif(d[1], d[0], false);
        check(r1 && r2 && ek < 1e-6, fmt("solver iterative: refused with interaction and for seakeeping(); the hydro keyword's database within %.1e", ek));
    }
    // Dawson: the double-body flow and the free surface
    {
        const panel_mesh m = panel_mesh::wigley(1.0, 0.1, 0.0625, 30, 6);
        resistance_options o; o.rho = 1000.0; o.michell = false; o.verbose = false; o.fs_per_wave = 16.0;
        o.U = {0.3*std::sqrt(9.81)};
        const resistance_result a = ship_resistance(m, o)[0];
        o.solver = 1; o.aca_leaf = 16;
        const resistance_result b = ship_resistance(m, o)[0];
        const double ed = std::max({std::fabs(b.dawson_p/a.dawson_p - 1.0), std::fabs(b.dawson_wl/a.dawson_wl - 1.0), std::fabs(b.dawson_plin/a.dawson_plin - 1.0),
                                    std::fabs(b.dawson_fzt/a.dawson_fzt - 1.0), std::fabs(b.dawson_my/a.dawson_my - 1.0),
                                    std::fabs(b.sinkage/a.sinkage - 1.0), std::fabs(b.trim/a.trim - 1.0)});
        // the keyword
        double R[2] = {0.0, 0.0};
        bool ok = true;
        for(int i = 0; i < 2; ++i)
        {
            coral_case c;
            try
            {
                c.read_string(std::string("rho 1000\ngravity 0 0 -9.81\ntime dt 1 end 0\n"
                              "resistance w panel wigley 1 0.1 0.0625 30 6 froude 0.3 method dawson fs_per_wave 16 ")
                              + (i ? "solver iterative aca_leaf 16 " : "") + "save coral_dawson_iter_test.dat\n", ".");
            }
            catch(const std::exception &ex) {ok = false; std::cout<<ex.what()<<std::endl;}
            std::ifstream f("coral_dawson_iter_test.dat");
            std::string l;
            while(std::getline(f, l))
                if(!l.empty() && l[0] != '#')
                {
                    std::istringstream is(l);
                    double v;
                    for(int cc = 0; cc < 5 && (is >> v); ++cc) if(cc == 4) R[i] = v;
                }
            std::remove("coral_dawson_iter_test.dat");
        }
        check(ed < 1e-6 && ok && R[0] != 0.0 && std::fabs(R[1]/R[0] - 1.0) < 1e-5,        // the table has six digits
              fmt("Dawson iterative = dense LU, Wigley Fr 0.3 (%.0f + %.0f panels): resistance, waterline term, vertical force, trim "
                  "moment, sinkage, trim within %.1e; the keyword's table within %.1e", (double)a.n_hull, (double)a.n_fs, ed,
                  R[0] != 0.0 ? std::fabs(R[1]/R[0] - 1.0) : 1.0));
    }
}

// uniform_fade of the Rankine method: the double-body flow faded to the uniform stream along x. With the step behind the
// stern it is the double body, ahead of the bow the uniform stream (neumann_kelvin), to round-off; across the stern
// quarter something between; the keyword
static void test_rankine_fade()
{
    const double L = 3.0, g = 9.81, rho = 999.1;
    panel_mesh pm;
    pm.append(panel_mesh::wigley(L, 0.3, 0.1875, 30, 6, 0.2), 0, 1.0, 0.0, Vec3::Zero());
    rankine_options ro;
    ro.rho = rho; ro.g = g; ro.fs_per_wave = 8; ro.verbose = false; ro.solver = 1;
    seakeeping_options so;
    so.U = 0.3*std::sqrt(g*L);
    so.cog = Vec3(0.0, 0.0, -0.0175);
    so.inertia = (rho*pm.hydrostatics(0).volume*0.75*0.75)*Mat3::Identity();
    so.free = {2, 4};
    so.w0 = {std::sqrt(g*2.0*M_PI/(1.5*L))};
    auto run = [&](int kind)
    {
        rankine_options r = ro;
        if(kind == 1) r.double_body = false;
        if(kind == 2) r.fade = {{-3.0*L, -2.0*L}, {3.0*L, 2.0*L}};            // the steps beyond both ends: s = 1
        if(kind == 3) r.fade = {{2.0*L, 3.0*L}};        // ahead of the bow: s = 0
        if(kind == 4 || kind == 7) r.fade = {{-0.5*L, -0.25*L}};     // the stern quarter
        if(kind == 5) r.fade = {{-3.0*L, -2.0*L}, {3.0*L, 2.0*L}};
        if(kind == 6) r.fade = {{2.0*L, 3.0*L}};
        r.fade_potential = kind >= 5;
        return rankine_seakeeping(pm, r).solve(so)[0];
    };
    const seakeeping_result db = run(0), nk = run(1), f1 = run(2), f0 = run(3), fq = run(4);
    auto dif = [](const seakeeping_result &a, const seakeeping_result &b)
    {
        return std::max({(a.A - b.A).norm()/b.A.norm(), (a.B - b.B).norm()/b.B.norm(), (a.X - b.X).norm()/b.X.norm(),
                         (a.xi - b.xi).norm()/b.xi.norm(), std::fabs(a.raw_near - b.raw_near)/std::fabs(b.raw_near)});
    };
    const double e1 = dif(f1, db), e0 = dif(f0, nk), dq = dif(fq, db), dn = dif(fq, nk), dd = dif(nk, db);
    char msg[320];
    std::snprintf(msg, sizeof(msg), "Rankine uniform_fade (A, B, X, xi, near-field R_aw): behind the stern = double body %.1e, ahead of "
                  "the bow = uniform stream %.1e; over the stern quarter %.3f from the double body, %.3f from the uniform stream "
                  "(these two %.3f apart)", e1, e0, dq, dn, dd);
    check(e1 < 1e-12 && e0 < 1e-9 && dq > 1e-4 && dq < dd && dn < dd, msg);
    // fade_potential: the fade in the hull condition of the steady flow (W a potential flow). The same limits; over the
    // stern quarter W . n = -(1 - s) n_x on the hull, and the result close to the faded one
    {
        const seakeeping_result p1 = run(5), p0 = run(6), pq = run(7);
        rankine_options r = ro;
        r.fade = {{-0.5*L, -0.25*L}}; r.fade_potential = true;
        std::vector<double> x, nx, wn;
        rankine_seakeeping(pm, r).base_flow_normal(x, nx, wn);
        double en = 0.0, wmax = 0.0;
        for(size_t i = 0; i < x.size(); ++i)
        {
            const double tt = std::min(1.0, std::max(0.0, (x[i] + 0.5*L)/(0.25*L))), s = tt*tt*(3.0 - 2.0*tt);
            en = std::max(en, std::fabs(wn[i] + (1.0 - s)*nx[i])); wmax = std::max(wmax, std::fabs(wn[i]));
        }
        const double g1 = dif(p1, db), g0 = dif(p0, nk), gq = dif(pq, fq);
        std::snprintf(msg, sizeof(msg), "Rankine fade_potential: behind the stern = double body %.1e, ahead of the bow = uniform stream "
                      "%.1e; stern quarter: W.n + (1 - s) n_x %.1e (largest W.n %.3f), %.4f from uniform_fade alone", g1, g0, en, wmax, gq);
        check(g1 < 1e-12 && g0 < 1e-6 && en < 1e-10 && wmax > 0.01 && gq > 1e-6 && gq < 0.5*dq, msg);
    }
    // the keyword
    {
        double t[2] = {0.0, 0.0};
        bool ok = true;
        for(int i = 0; i < 2; ++i)
        {
            coral_case c;
            try
            {
                c.read_string(std::string("rho 999.1\ngravity 0 0 -9.81\ntime dt 1 end 0\n"
                              "seakeeping w panel wigley 3 0.3 0.1875 30 6 froude 0.3 heading 180 wavelengths 1.5 1.5 1 "
                              "cog 0 0 -0.0175 gyration 0.3 0.75 0.75 free 3 5 method rankine fs_per_wave 8 solver iterative ") + (i ? "uniform_fade -1.5 -0.75 " : "")
                              + "save coral_rankine_fade_test.dat\n", ".");
            }
            catch(const std::exception &ex) {ok = false; std::cout<<ex.what()<<std::endl;}
            std::ifstream f("coral_rankine_fade_test.dat");
            std::string l;
            while(std::getline(f, l))
                if(!l.empty() && l[0] != '#')
                {
                    std::istringstream is(l);
                    double v;
                    for(int cc = 0; cc < 9 && (is >> v); ++cc) if(cc == 8) t[i] = v;
                }
            std::remove("coral_rankine_fade_test.dat");
        }
        bool bad = false;
        try {coral_case c; c.read_string("rho 1000\ngravity 0 0 -9.81\ntime dt 1 end 0\nseakeeping w panel wigley 3 0.3 0.1875 30 6 froude 0.3 "
                                         "wavelengths 1.5 1.5 1 method rankine uniform_fade 1 1 save coral_rankine_fade_test.dat\n", ".");}
        catch(const std::exception &) {bad = true;}
        check(ok && bad && t[0] > 0.0 && t[1] > 0.0 && std::fabs(t[1]/t[0] - 1.0) > 1e-4,
              fmt("uniform_fade keyword: the pitch changes (%.4f against %.4f rad/m), equal x refused", t[1], t[0]));
    }
    // 'equations <file>': the wave forces with their phases and M, C, A, B of heave and pitch; the motions solved again
    // from the file are the run's
    {
        bool ok = true;
        try
        {
            coral_case c;
            c.read_string("rho 999.1\ngravity 0 0 -9.81\ntime dt 1 end 0\n"
                          "seakeeping w panel wigley 3 0.3 0.1875 30 6 froude 0.3 heading 180 wavelengths 1.5 1.5 1 "
                          "cog 0.05 0 -0.0175 gyration 0.3 0.75 0.75 free 3 5 method rankine fs_per_wave 8 solver iterative "
                          "equations coral_rankine_eq_test.dat save coral_rankine_eq_test_s.dat\n", ".");
        }
        catch(const std::exception &ex) {ok = false; std::cout<<ex.what()<<std::endl;}
        std::vector<double> v;
        {
            std::ifstream f("coral_rankine_eq_test.dat");
            std::string l;
            while(std::getline(f, l))
                if(!l.empty() && l[0] != '#') {std::istringstream is(l); double x; while(is >> x) v.push_back(x);}
        }
        std::remove("coral_rankine_eq_test.dat"); std::remove("coral_rankine_eq_test_s.dat");
        double err = 1.0, x3 = 0.0, m35 = 0.0;
        if(v.size() == 44)
        {
            typedef std::complex<double> cplx;
            const cplx I(0.0, 1.0);
            const double we = v[3];
            const cplx X3(v[8], v[9]), X5(v[12], v[13]), z3(v[20], v[21]), z5(v[24], v[25]);
            cplx Z[4];
            for(int q = 0; q < 4; ++q) Z[q] = v[29 + 4*q] - we*we*(v[28 + 4*q] + v[30 + 4*q]) - I*we*v[31 + 4*q];
            const cplx det = Z[0]*Z[3] - Z[1]*Z[2];
            const cplx s3 = (X3*Z[3] - Z[1]*X5)/det, s5 = (Z[0]*X5 - Z[2]*X3)/det;
            err = std::max(std::abs(s3 - z3)/std::abs(z3), std::abs(s5 - z5)/std::abs(z5));
            x3 = std::abs(z3); m35 = v[32];
        }
        bool bad = false;
        try {coral_case c; c.read_string("rho 1000\ngravity 0 0 -9.81\ntime dt 1 end 0\nseakeeping w panel wigley 3 0.3 0.1875 30 6 froude 0.3 "
                                         "wavelengths 1.5 1.5 1 equations coral_rankine_eq_test.dat save coral_rankine_eq_test_s.dat\n", ".");}
        catch(const std::exception &) {bad = true;}
        std::remove("coral_rankine_eq_test.dat"); std::remove("coral_rankine_eq_test_s.dat");
        check(ok && bad && err < 1e-7 && x3 > 0.1 && m35 < -1.0,
              fmt("equations keyword: heave and pitch solved again from the file within %.1e (heave %.4f, M35 %.3f kg m), refused without rankine", err, x3, m35));
    }
}

// transverse sections cut from a mesh (for Ikeda's roll damping): a box exactly, the Wigley hull against its formula
static void test_sections()
{
    std::cout<<"sections of a mesh"<<std::endl;
    const panel_mesh bx = panel_mesh::box(4.0, 1.2, 0.5, 8, 4, 3);
    double eb = 0.0;
    for(const auto &q : bx.sections(0, 5))
        eb = std::max(eb, std::max(std::fabs(q[1] - 1.2), std::max(std::fabs(q[2] - 0.5), std::fabs(q[3] - 0.6))));
    const double L = 3.0, B = 0.3, T = 0.1875;
    const panel_mesh wg = panel_mesh::wigley(L, B, T, 60, 12);
    const auto sc = wg.sections(0, 20);
    double ew = 0.0, vol = 0.0;
    for(const auto &q : sc)
    {
        const double xi = 2.0*q[0]/L, A = 2.0/3.0*B*T*(1.0 - xi*xi);
        ew = std::max(ew, std::max(std::fabs(q[3] - A)/(B*T), std::max(std::fabs(q[1] - B*(1.0 - xi*xi))/B, std::fabs(q[2] - T)/T)));
        vol += q[3]*L/20.0;
    }
    const double V = wg.hydrostatics(0).volume;
    check(eb < 1.0e-12 && sc.size() == 20 && ew < 0.01 && std::fabs(vol/V - 1.0) < 0.01,
          fmt("box: breadth, draught, area exact (%.0e); Wigley 60 x 12, 20 stations: within %.2f %% of B T, the sum of the areas %.2f %% from the volume", eb, 100.0*ew, 100.0*(vol/V - 1.0)));
}

// the stiffness of the still-water loads on generalized modes (flex_geometric): with it a rigid rotation given as a
// shape has the rigid mode's restoring rho g (S + V z_b) - m g z_g (flex_restoring alone: rho g (S - 2 V z_b)); a box in
// bending against -rho g B T (3 T/2 + zg) int w_i' w_j' dx
static void test_flex_geometric()
{
    const double rho = 1025.0, g = 9.81, rg = rho*g;
    // pitch and roll as shapes about the origin: a box and a Wigley hull
    double er = 0.0, c55 = 0.0, c55p = 0.0;
    for(int hull = 0; hull < 2; ++hull)
    {
        panel_mesh pm;
        if(hull == 0) pm.append(panel_mesh::box(8.0, 1.0, 0.5, 80, 10, 5), 0);
        else pm.append(panel_mesh::wigley(3.0, 0.3, 0.1875, 60, 12, 0.2), 0, 1.0, 0.0, Vec3::Zero());
        const panel_hydrostatics hs = pm.hydrostatics(0);
        const double x0 = hull == 0 ? -4.0 : -1.5, mass = 0.9*rho*hs.volume, zg = 0.07;
        const flex_mode pitch = flex_mode::rigid(4, Vec3::Zero(), x0, -x0), roll = flex_mode::rigid(3, Vec3::Zero(), x0, -x0);
        const MatX Cp = flex_restoring(pm, 0, Vec3::Zero(), {&pitch, &roll}, rg);
        const MatX Cg = flex_geometric(pm, 0, {&pitch, &roll}, rg, g, mass, zg);
        const double r5 = rg*(hs.sxx + hs.volume*hs.cob(2)) - mass*g*zg, r4 = rg*(hs.syy + hs.volume*hs.cob(2)) - mass*g*zg;
        er = std::max({er, std::fabs((Cp(6,6) + Cg(0,0))/r5 - 1.0), std::fabs(Cp(7,7) + Cg(1,1) - r4)/r5, std::fabs(Cg(0,1))/r5});
        if(hull == 0) {c55 = r5; c55p = Cp(6,6);}
    }
    check(er < 2e-3, fmt("flex_geometric, pitch and roll given as shapes (box, Wigley): the rigid modes' rho g (S + V z_b) - m g z_g within %.1e "
                         "(box: C55 %.1f; the pressure's first-order part alone %.1f)", er, c55, c55p));
    // bending of a box
    {
        const double L = 8.0, B = 1.0, T = 0.5, zg = 0.1, mass = rho*L*B*T;
        panel_mesh pm;
        pm.append(panel_mesh::box(L, B, T, 160, 10, 5), 0);
        const flex_mode m1 = flex_mode::bending(1, -0.5*L, 0.5*L, 0.2), m2 = flex_mode::bending(2, -0.5*L, 0.5*L, 0.2);
        const MatX Cg = flex_geometric(pm, 0, {&m1, &m2}, rg, g, mass, zg);
        auto iw = [&](const flex_mode &a, const flex_mode &b)
        {
            double s = 0.0;
            for(size_t i = 0; i + 1 < a.a.size(); ++i) s += 0.5*(a.th[i](1)*b.th[i](1) + a.th[i+1](1)*b.th[i+1](1))*(a.a[i+1](0) - a.a[i](0));
            return s;
        };
        const double f = -rg*B*T*(1.5*T + zg), r11 = f*iw(m1, m1), r22 = f*iw(m2, m2);
        check(std::fabs(Cg(0,0)/r11 - 1.0) < 2e-3 && std::fabs(Cg(1,1)/r22 - 1.0) < 2e-3 && std::fabs(Cg(0,1)) < 2e-3*std::fabs(r11) && Cg(0,1) == Cg(1,0),
              fmt("flex_geometric, box in bending: %.2f, %.2f N/m against -rho g B T (3 T/2 + zg) int w'^2: %.2f, %.2f", Cg(0,0), Cg(1,1), r11, r22));
        // in the database with the weight given (panel_options::mode_mass, the keyword mode_weight)
        panel_mesh ps;
        ps.append(panel_mesh::box(L, B, T, 16, 2, 2), 0);
        panel_options po;
        po.rho = rho; po.g = g; po.w = {1.0}; po.beta = {0.0}; po.verbose = false;
        po.modes = {m1, m2};
        const hydro_db d0 = panel_solver(ps, po).solve();
        po.mode_mass = mass; po.mode_zg = zg;
        const hydro_db d1 = panel_solver(ps, po).solve();
        const MatX Gs = flex_geometric(ps, 0, {&m1, &m2}, rg, g, mass, zg);
        coral_case c;
        c.read_string("rho 1025\ngravity 0 0 -9.81\ntime dt 0.1 end 0.1\nbody b mass 4100 inertia 1 1 1 cog 0 0 0\nmodal hull beam 4100 1e6 8 modes 1\n"
                      "hydro h panel box 8 1 0.5 16 2 2 frequencies 1 2 2 mode 1 bending 1 -4 4 axis 0.2 mode_weight 4100 0.1 bodies b modal hull save "
                      "coral_panel_test_geo.db\n", ".");
        hydro_db dk;
        dk.read("coral_panel_test_geo.db");
        std::remove("coral_panel_test_geo.db");
        check((d1.C - d0.C).bottomRightCorner(2, 2).isApprox(Gs, 1e-12) && (d1.C - d0.C).topRows(6).norm() < 1e-9*d0.C.norm()
              && std::fabs(dk.C(6,6)/d1.C(6,6) - 1.0) < 1e-5,
              fmt("the database with the weight of the flexible body: C77 %.1f (without %.1f), the keyword mode_weight the same", d1.C(6,6), d0.C(6,6)));
    }
}

// generalized modes at forward speed (rankine_seakeeping): rigid sway, heave and pitch given as shapes repeat the rigid
// modes (the m-terms n . [(W . grad) u - (u . grad) W], the forces, the motions, both added resistances: the near field
// with the modes' displacement and their turning of the normal); a bending mode: the limit of large frequency, the database
// frequency_threads: the frequencies solved at once (solve, solve_headings) give the results of one after the other
static void test_rankine_threads()
{
    const double g = 9.81, rho = 1000.0, L = 3.0;
    panel_mesh pm;
    pm.append(panel_mesh::wigley(L, 0.3, 0.1875, 30, 6, 0.2), 0, 1.0, 0.0, Vec3::Zero());
    rankine_options ro;
    ro.rho = rho; ro.g = g; ro.fs_per_wave = 8; ro.verbose = false; ro.solver = 1;
    ro.near_field = true;
    seakeeping_options so;
    so.U = 0.3*std::sqrt(g*L);
    so.cog = Vec3(0.0, 0.0, -0.0175);
    so.inertia = (rho*pm.hydrostatics(0).volume*0.75*0.75)*Mat3::Identity();
    so.free = {2, 4};
    so.beta = M_PI;
    for(double lam : {1.0, 1.25, 1.5, 2.0}) so.w0.push_back(std::sqrt(g*2.0*M_PI/(lam*L)));
    rankine_options r3 = ro;
    r3.frequency_threads = 3;
    const std::vector<seakeeping_result> a = rankine_seakeeping(pm, ro).solve(so), b = rankine_seakeeping(pm, r3).solve(so);
    double e = 0.0;
    bool order = a.size() == b.size();
    for(size_t i = 0; order && i < a.size(); ++i)
    {
        if(a[i].w0 != b[i].w0 || a[i].w0 != so.w0[i]) order = false;
        e = std::max(e, (a[i].xi - b[i].xi).norm()/a[i].xi.norm());
        e = std::max(e, std::fabs(a[i].raw - b[i].raw)/std::fabs(a[i].raw));
        e = std::max(e, std::fabs(a[i].raw_near - b[i].raw_near)/std::fabs(a[i].raw_near));
        e = std::max(e, (a[i].A - b[i].A).norm()/a[i].A.norm());
    }
    check(order && e < 1e-12, fmt("Rankine, frequency_threads 3 = 1 (4 frequencies): motions, A, far and near field within %.1e", e));
    // the relative elevation at the waterline (seakeeping_result::wl): its weighted square is the waterline part of the
    // near field; the incident wave's alone plus the vertical motion has the amplitude 1; the disturbance (diffracted and
    // radiated waves) as measured
    double ew = 0.0, ei = 0.0, dmin = 1e9, dmax = 0.0;
    size_t nwl = 1;
    for(const seakeeping_result &r : a)
    {
        double F = 0.0, d2 = 0.0, len = 0.0;
        for(const auto &w : r.wl)
        {
            F += 0.25*rho*g*std::norm(w.zeta)*w.weight;
            const std::complex<double> dz = r.xi(2) + r.xi(3)*w.x(1) - r.xi(4)*w.x(0);
            ei = std::max(ei, std::fabs(std::abs(w.zeta_inc + dz) - 1.0));
            d2 += std::norm(w.zeta - w.zeta_inc)*w.len; len += w.len;
        }
        ew = std::max(ew, std::fabs(F - r.raw_near_parts(0))/std::fabs(r.raw_near_parts(0)));
        dmin = std::min(dmin, std::sqrt(d2/len)); dmax = std::max(dmax, std::sqrt(d2/len));
        nwl = std::min(nwl, r.wl.size());
    }
    check(nwl > 0 && ew < 1e-12 && ei < 1e-12,
          fmt("Rankine, waterline elevation: its square gives the waterline part of the near field within %.1e, the incident one's amplitude 1 within %.1e", ew, ei));
    std::printf("  info: Wigley, Fn 0.3, lambda/L 1 - 2: rms of the diffracted and radiated waves at the waterline %.3f - %.3f of the wave amplitude\n", dmin, dmax);
    check(dmin > 0.05 && dmax < 1.5, "Rankine, waterline elevation: the disturbance between 0.05 and 1.5 wave amplitudes");
    // hull_lift (seakeeping_options::lift, lift_x): the 2 x 2 heave-pitch equation with the terms of solve_lift in
    // validation/13_kcs/task7_iihr/diag/twodof.py. Z0 from two solutions (none; b1 at x1), then a third predicted
    {
        seakeeping_options s1 = so;
        s1.w0 = {so.w0[1]};
        const seakeeping_result r0 = rankine_seakeeping(pm, ro).solve(s1)[0];
        auto lift = [&](double b, double xp)
        {
            const std::complex<double> I(0.0, 1.0);
            Eigen::Matrix2cd D;
            D << -I*r0.we*b, b*(I*r0.we*xp + s1.U), I*r0.we*xp*b, -xp*b*(I*r0.we*xp + s1.U);
            return D;
        };
        auto run = [&](double b, double xp)
        {
            seakeeping_options s = s1;
            s.lift = b; s.lift_x = xp;
            const seakeeping_result r = rankine_seakeeping(pm, ro).solve(s)[0];
            return Eigen::Vector2cd(r.xi(2), r.xi(4));
        };
        const Eigen::Vector2cd X(r0.X(2), r0.X(4)), x0(r0.xi(2), r0.xi(4));
        const double b1 = 0.3*r0.B(2, 2), b2 = 0.5*r0.B(2, 2);
        const Eigen::Vector2cd x1 = run(b1, 0.4), x2 = run(b2, -0.6);
        Eigen::Matrix2cd R, S;
        R << X, X - lift(b1, 0.4)*x1;
        S << x0, x1;
        const Eigen::Matrix2cd Z0 = R*S.inverse();
        const Eigen::Vector2cd p2 = (Z0 + lift(b2, -0.6)).fullPivLu().solve(X);
        const double el = (p2 - x2).norm()/x2.norm();
        check(el < 1e-6 && std::abs(std::abs(x2(0))/std::abs(x0(0)) - 1.0) > 0.01,
              fmt("Rankine, hull_lift: heave and pitch as the 2 x 2 equation with the lift terms within %.1e; heave %.4f -> %.4f with b = B33/2 at x_p -0.2 L", el, std::abs(x0(0)), std::abs(x2(0))));
    }
    // two headings together at the same encounter frequencies
    const std::vector<double> beta = {M_PI, 5.0*M_PI/6.0};
    std::vector<std::vector<double>> w0(2);
    for(double we : {4.0, 5.0, 6.0})
        for(int j = 0; j < 2; ++j)
        {
            // we = w0 - w0^2 U cos(beta)/g
            const double c = -so.U*std::cos(beta[j])/g;
            w0[j].push_back((-1.0 + std::sqrt(1.0 + 4.0*c*we))/(2.0*c));
        }
    const auto ha = rankine_seakeeping(pm, ro).solve_headings(so, beta, w0), hb = rankine_seakeeping(pm, r3).solve_headings(so, beta, w0);
    double eh = 0.0;
    for(size_t j = 0; j < ha.size(); ++j)
        for(size_t i = 0; i < ha[j].size(); ++i)
        {
            eh = std::max(eh, (ha[j][i].xi - hb[j][i].xi).norm()/ha[j][i].xi.norm());
            eh = std::max(eh, (ha[j][i].X - hb[j][i].X).norm()/ha[j][i].X.norm());
        }
    check(hb.size() == 2 && hb[0].size() == 3 && eh < 1e-12,
          fmt("Rankine, frequency_threads 3 = 1, two headings at three encounter frequencies: motions and X within %.1e", eh));
    // an error in one frequency comes out of the parallel loop as the exception it is
    seakeeping_options bad = so;
    bad.w0.push_back(-1.0);
    bool thrown = false;
    try {rankine_seakeeping(pm, r3).solve(bad);}
    catch(const std::exception &) {thrown = true;}
    check(thrown, "Rankine, frequency_threads 3: the error of one frequency is thrown");
}

static void test_rankine_flex()
{
    const double L = 3.0, g = 9.81, rho = 999.1;
    panel_mesh pm;
    pm.append(panel_mesh::wigley(L, 0.3, 0.1875, 30, 6, 0.2), 0, 1.0, 0.0, Vec3::Zero());
    const panel_hydrostatics hs = pm.hydrostatics(0);
    const double mass = rho*hs.volume, Iyy = mass*0.75*0.75;
    rankine_options ro;
    ro.rho = rho; ro.g = g; ro.fs_per_wave = 8; ro.verbose = false;
    seakeeping_options so;
    so.U = 0.3*std::sqrt(g*L);
    so.inertia = Iyy*Mat3::Identity();
    so.beta = 150.0*M_PI/180.0;
    so.free = {1, 2, 4};
    so.w0 = {std::sqrt(g*2.0*M_PI/(1.5*L))};
    so.m_range = 5.0;
    const seakeeping_result a = rankine_seakeeping(pm, ro).solve(so)[0];
    rankine_options rf = ro;
    rf.modes = {flex_mode::rigid(2, Vec3::Zero(), -0.5*L, 0.5*L), flex_mode::rigid(4, Vec3::Zero(), -0.5*L, 0.5*L),
                flex_mode::rigid(1, Vec3::Zero(), -0.5*L, 0.5*L), flex_mode::bending(1, -0.5*L, 0.5*L)};
    const MatX Cf = flex_restoring(pm, 0, Vec3::Zero(), {&rf.modes[0], &rf.modes[1], &rf.modes[2], &rf.modes[3]}, rho*g);
    seakeeping_options sf = so;
    sf.free = {8, 6, 7};
    sf.mode_mass = {mass, Iyy, mass, 0.25*mass};
    // the restoring of the shapes made the rigid modes' (a rotation as a linear field has another: coral_panel_modes.h)
    sf.mode_stiffness = {rho*g*hs.awp - Cf(6,6), rho*g*(hs.sxx + hs.volume*hs.cob(2)) - Cf(7,7), -Cf(8,8), 0.0};
    rankine_seakeeping rsf(pm, rf);
    const seakeeping_result b = rsf.solve(sf)[0];
    const int ia[3] = {1, 2, 4}, ib[3] = {8, 6, 7};
    double dT = 0.0, dX = 0.0, dxi = 0.0, sc = 0.0;
    for(int i = 0; i < 3; ++i)
    {
        for(int j = 0; j < 3; ++j)
        {
            sc = std::max(sc, std::fabs(a.A(ia[i], ia[j])) + std::fabs(a.B(ia[i], ia[j])));
            // shape with shape, rigid with shape, shape with rigid
            for(int k = 0; k < 3; ++k)
            {
                const int r = k == 1 ? ia[i] : ib[i], c = k == 2 ? ia[j] : ib[j];
                dT = std::max(dT, std::fabs(b.A(r, c) - a.A(ia[i], ia[j])) + std::fabs(b.B(r, c) - a.B(ia[i], ia[j])));
            }
        }
        dX = std::max(dX, std::abs(b.X(ib[i]) - a.X(ia[i]))/std::abs(a.X(ia[i])));
        dxi = std::max(dxi, std::abs(b.xi(ib[i]) - a.xi(ia[i]))/std::abs(a.xi(ia[i])));
    }
    check(rsf.n_dof() == 10 && dT < 1e-9*sc && dX < 1e-9 && dxi < 1e-6,
          fmt("Rankine, sway, heave and pitch as shapes at Fn 0.3, 150 deg: A, B %.1e, X %.1e, motions %.1e of the rigid modes'",
              dT/sc, dX, dxi));
    rankine_options rn = ro, rnf = rf;
    rn.double_body = false; rnf.double_body = false;
    const seakeeping_result an = rankine_seakeeping(pm, rn).solve(so)[0], bn = rankine_seakeeping(pm, rnf).solve(sf)[0];
    // with the uniform stream the same to rounding; about the double-body flow the rigid rotation's term takes the
    // first-order force with the Froude-Krylov part about the uniform stream (X), the shapes' the local pressure with the
    // incident wave about the double-body flow: the two differ there
    check(std::fabs(b.raw/a.raw - 1.0) < 1e-6 && std::fabs(bn.raw_near/an.raw_near - 1.0) < 1e-6
          && std::fabs(bn.raw_near_parts(3)/an.raw_near_parts(3) - 1.0) < 1e-6 && std::fabs(b.raw_near/a.raw_near - 1.0) < 0.1,
          fmt("Rankine, the shapes' added resistance: far field %.4g (rigid %.4g); near field, uniform stream %.5g (%.5g)", b.raw, a.raw,
              bn.raw_near, an.raw_near)
          + fmt(", its turning of the normal %.5g (%.5g); double-body flow %.4g (%.4g)", bn.raw_near_parts(3), an.raw_near_parts(3),
                b.raw_near, a.raw_near));
    // the bending mode: its damping from the forced motion positive, the added mass close to the limit's; the limit of
    // large frequency: A symmetric, B_inf antisymmetric with Tuck's theorem (reciprocity) for heave and bending
    const auto iu = rsf.infinite_frequency(so.U);
    rankine_options rt = rf;
    rt.direct_pressure = false;
    const auto it = rankine_seakeeping(pm, rt).infinite_frequency(so.U);
    const double as = std::fabs(iu.A(2,9) - iu.A(9,2))/std::sqrt(iu.A(2,2)*iu.A(9,9));
    const double bt = std::fabs(it.B(4,9) + it.B(9,4))/std::max(std::fabs(it.B(4,9)), 1e-300);
    const double bh = std::fabs(it.B(6,7) - it.B(2,4))/std::fabs(it.B(2,4));
    check(b.B(9,9) > 0.0 && b.A(9,9) > 0.0 && iu.A(9,9) > 0.0 && as < 1e-3 && bt < 0.05 && bh < 1e-9 && std::fabs(it.B(9,9)) < 0.05*std::fabs(it.B(4,9)),
          fmt("Rankine, two-node bending mode: A, B at we %.4g, %.4g; A_inf %.4g, heave-bending asymmetry %.1e", b.A(9,9), b.B(9,9),
              iu.A(9,9), as)
          + fmt("; B_inf (Tuck) pitch-bending %.4g, %.4g; direct %.4g, %.4g", it.B(4,9), it.B(9,4), iu.B(4,9), iu.B(9,4)));
    // zero speed (damping zones): the bending mode's added mass, damping and excitation against the panel solver with the
    // exact Green function (the rigid modes: within 0.08 on this mesh, test_rankine_seakeeping)
    {
        rankine_options rz = ro;
        rz.modes = {flex_mode::bending(1, -0.5*L, 0.5*L)};
        seakeeping_options s0 = so;
        s0.U = 0.0; s0.beta = M_PI; s0.free = {2, 4};
        const seakeeping_result z = rankine_seakeeping(pm, rz).solve(s0)[0];
        panel_mesh pl = pm;
        pl.add_lid();
        panel_options po;
        po.rho = rho; po.g = g; po.w = s0.w0; po.beta = {M_PI}; po.verbose = false;
        po.modes = rz.modes;
        const hydro_db e = panel_solver(pl, po).solve();
        const double da = z.A(6,6)/e.A[0](6,6) - 1.0, dbb = z.B(6,6)/e.B[0](6,6) - 1.0, dx = std::abs(z.X(6))/std::abs(e.X[0][0](6)) - 1.0;
        const double dc = z.A(2,6)/e.A[0](2,6) - 1.0;
        check(std::fabs(da) < 0.08 && std::fabs(dbb) < 0.08 && std::fabs(dx) < 0.08 && std::fabs(dc) < 0.08,
              fmt("Rankine at zero speed, bending mode against the exact Green function: A77 %+.3f, B77 %+.3f, |X7| %+.3f, A37 %+.3f", da, dbb,
                  dx, dc));
    }
    // a mode neither symmetric nor antisymmetric is refused; the database with the modes written and read
    rankine_options rb = ro;
    rb.modes = {flex_mode::rigid(2, Vec3::Zero(), -0.5*L, 0.5*L)};
    for(Vec3 &u : rb.modes[0].u) u(1) = 0.5;
    bool refused = false;
    try {rankine_seakeeping x(pm, rb);} catch(const std::exception &) {refused = true;}
    seakeeping_options sh = sf;
    sh.beta = M_PI;
    const hydro_db db = rsf.database(rsf.solve(sh), sh);
    db.write("coral_panel_test_speed_flex.db");
    hydro_db rd;
    rd.read("coral_panel_test_speed_flex.db");
    std::remove("coral_panel_test_speed_flex.db");
    check(refused && rd.nmode() == 4 && rd.ndof() == 10 && rd.has_speed() && rd.has_drift && std::fabs(rd.C(9,9)/Cf(9,9) - 1.0) < 1e-5
          && std::fabs(rd.C(6,6)/(rho*g*hs.awp) - 1.0) < 1e-2 && rd.Binf.rows() == 10 && rd.D[0][0](0) < 0.0,
          fmt("Rankine database with 4 modes: C of the bending mode %.4g, of the heave shape %.4g (rho g Awp %.4g), added resistance %.4g",
              rd.C(9,9), rd.C(6,6), rho*g*hs.awp, -rd.D[0][0](0)));
}

// generalized (flexible) modes: rigid heave and pitch given as shapes repeat the rigid modes, the hydrostatic restoring of
// a bending mode of a box against its closed form, the damping against the excitation (Haskind), the database's file
static void test_flex_modes()
{
    std::cout<<"generalized (flexible) modes"<<std::endl;
    const double L = 8.0, B = 1.0, T = 0.5, rho = 1000.0, g = 9.81;
    const panel_mesh m = panel_mesh::box(L, B, T, 32, 4, 3);
    // 1. heave and pitch about the reference point as modes 7 and 8
    {
        panel_options o; o.rho = rho; o.g = g; o.verbose = false;
        o.w = {1.5, 3.0};
        o.beta = {0.0, M_PI/3.0};
        o.ref = {Vec3(0.3, 0.0, -0.1)};
        o.modes = {flex_mode::rigid(2, o.ref[0], -0.5*L, 0.5*L), flex_mode::rigid(4, o.ref[0], -0.5*L, 0.5*L)};
        const hydro_db db = panel_solver(m, o).solve();
        const int id[2] = {2, 4};
        auto col = [&](int j) {return j < 6 ? j : id[j - 6];};
        auto diff = [&](const MatX &M)
        {
            double e = 0.0;
            for(int a = 0; a < 8; ++a)
                for(int b = 0; b < 8; ++b)
                    e = std::max(e, std::fabs(M(a, b) - M(col(a), col(b))));
            return e/M.cwiseAbs().maxCoeff();
        };
        double eA = diff(db.Ainf), eX = 0.0;
        for(int k = 0; k < 2; ++k)
        {
            eA = std::max({eA, diff(db.A[k]), diff(db.B[k])});
            for(int h = 0; h < 2; ++h)
                for(int a = 0; a < 2; ++a)
                    eX = std::max(eX, std::abs(db.X[k][h](6 + a) - db.X[k][h](id[a]))/db.X[k][h].cwiseAbs().maxCoeff());
        }
        check(db.ndof() == 8 && db.nmode() == 2 && eA < 1e-10 && eX < 1e-10,
              fmt("heave and pitch as generalized modes: A, B, A_inf rows and columns %.1e, excitation %.1e of the rigid ones", eA, eX));
        // heave as a shape repeats the rigid heave in C; pitch as a shape is the field e_y x r moving with the material,
        // not a rotation: rho g (S_xx - 2 V z_b) about the reference point instead of rho g (S_xx + V (z_b - z_ref))
        double eC = 0.0;
        for(int j = 0; j < 6; ++j)
            eC = std::max({eC, std::fabs(db.C(6, j) - db.C(2, j)), std::fabs(db.C(j, 6) - db.C(j, 2))});
        eC = std::max(eC, std::fabs(db.C(6, 6) - db.C(2, 2)))/db.C(2, 2);
        const double c88 = rho*g*(B*L*L*L/12.0 + B*L*0.3*0.3 + L*B*T*T);
        check(eC < 1e-10 && std::fabs(db.C(7, 7)/c88 - 1.0) < 1e-10 && std::fabs(db.C(7, 0)) + std::fabs(db.C(7, 1)) + std::fabs(db.C(6, 0)) < 1e-10*db.C(2, 2),
              fmt("hydrostatic restoring: heave as a shape %.1e of the rigid heave, the field e_y x r %.1f against %.1f, none from surge", eC, db.C(7, 7), c88));
    }
    // 2. the two-node bending mode of a uniform free-free beam on the box
    {
        check(std::fabs(flex_mode::free_free_beta(1) - 4.730040744862704) < 1e-12 && std::fabs(flex_mode::free_free_beta(3) - 10.995607838001671) < 1e-12,
              "free-free beam: beta_1 = 4.7300, beta_3 = 10.9956");
        const flex_mode fm = flex_mode::bending(1, -0.5*L, 0.5*L);
        // int w^2, int w, int w'^2 over the stations (trapezoid), w' = -theta_y
        double w2 = 0.0, w1 = 0.0, d2 = 0.0;
        const int ns = (int)fm.a.size();
        for(int i = 0; i + 1 < ns; ++i)
        {
            const double h = fm.a[i+1](0) - fm.a[i](0);
            w2 += 0.5*h*(fm.u[i](2)*fm.u[i](2) + fm.u[i+1](2)*fm.u[i+1](2));
            w1 += 0.5*h*(fm.u[i](2) + fm.u[i+1](2));
            d2 += 0.5*h*(fm.th[i](1)*fm.th[i](1) + fm.th[i+1](1)*fm.th[i+1](1));
        }
        check(std::fabs(w2/(0.25*L) - 1.0) < 5e-4 && std::fabs(w1) < 1e-4*L && std::fabs(fm.u[0](2) - 1.0) < 1e-12 && std::fabs(fm.u[ns-1](2) - 1.0) < 1e-12,
              fmt("its shape: int w^2 = L/4 (%.6f), int w = 0 (%.1e), the ends at 1", w2/(0.25*L), w1/L));
        panel_options o; o.rho = rho; o.g = g; o.verbose = false;
        o.w = {2.0};
        for(int h = 0; h < 36; ++h) o.beta.push_back(h*M_PI/18.0);
        o.modes = {fm};
        const hydro_db db = panel_solver(m, o).solve();
        // the axis at z = 0; the bottom: rho g B [int (w^2 + 2 T^2 w'^2) - T^2 [w w']], nothing from the end faces
        const double ww = fm.u[ns-1](2)*(-fm.th[ns-1](1)) - fm.u[0](2)*(-fm.th[0](1));
        const double c77 = rho*g*B*(w2 + 2.0*T*T*d2 - T*T*ww);
        // symmetric with the rigid modes too (pitch and the three-node mode: the shape turns with the body)
        panel_options o3 = o;
        o3.beta = {0.0};
        o3.modes = {fm, flex_mode::bending(2, -0.5*L, 0.5*L)};
        const hydro_db d3 = panel_solver(m, o3).solve();
        const double asym = (d3.C - d3.C.transpose()).cwiseAbs().maxCoeff()/d3.C(6, 6);
        check(asym < 2e-3 && std::fabs(d3.C(4, 7)) > 0.1*d3.C(6, 6), fmt("C symmetric with two bending modes: %.1e of C77 (pitch and the three-node mode: C58/C77 = %.3f)", asym, d3.C(4, 7)/d3.C(6, 6)));
        check(std::fabs(db.C(6, 6)/c77 - 1.0) < 2e-3 && std::fabs(db.C(6, 0)) < 1e-9*c77 && std::fabs(db.C(6, 2) - db.C(2, 6)) < 2e-3*std::fabs(db.C(2, 6)), fmt("bending mode on a box: C77 %.1f against %.1f N/m (rho g B int w^2 = %.1f)", db.C(6, 6), c77, rho*g*B*w2));
        // Haskind: B_jj = w^3/(4 pi rho g^3) int |X_j|^2 dbeta (deep water)
        double i7 = 0.0, i3 = 0.0;
        for(int h = 0; h < 36; ++h) {i7 += std::norm(db.X[0][h](6))*M_PI/18.0; i3 += std::norm(db.X[0][h](2))*M_PI/18.0;}
        const double f = std::pow(o.w[0], 3)/(4.0*M_PI*rho*g*g*g);
        check(std::fabs(f*i7/db.B[0](6, 6) - 1.0) < 0.02 && std::fabs(f*i3/db.B[0](2, 2) - 1.0) < 0.02,
              fmt("damping from the excitation (Haskind) at w = 2: bending %.4f, heave %.4f of B", f*i7/db.B[0](6, 6), f*i3/db.B[0](2, 2)));
        const double sy = std::fabs(db.A[0](2, 6) - db.A[0](6, 2))/std::sqrt(db.A[0](2, 2)*db.A[0](6, 6));
        const double sb = std::fabs(db.B[0](2, 6) - db.B[0](6, 2))/std::sqrt(db.B[0](2, 2)*db.B[0](6, 6));
        check(sy < 5e-3 && sb < 2e-2, fmt("heave-bending coupling symmetric: A %.1e, B %.1e (A37/sqrt(A33 A77) = %.3f)", sy, sb, db.A[0](2, 6)/std::sqrt(db.A[0](2, 2)*db.A[0](6, 6))));
        // the file
        db.write("/tmp/coral_panel_test_flex.db");
        hydro_db r;
        r.read("/tmp/coral_panel_test_flex.db");
        check(r.nmode() == 1 && r.ndof() == 7 && r.mode[0].name == "bending1" && r.mode[0].body == 0 && (r.C - db.C).norm() < 1e-9*db.C.norm()
              && (r.A[0] - db.A[0]).norm() < 1e-12*db.A[0].norm() && std::abs(r.X[0][5](6) - db.X[0][5](6)) < 1e-9*std::abs(db.X[0][5](6))
              && std::abs(r.excitation(2.0, 0.3)(6) - db.excitation(2.0, 0.3)(6)) < 1e-9*std::abs(db.X[0][5](6)),
              "the database with a generalized mode written and read");
        // refused with the drift
        o.drift = 1;
        bool thrown = false;
        try {panel_solver ps(m, o);} catch(const std::exception&) {thrown = true;}
        check(thrown, "generalized modes with drift are refused");
    }
    // 3. a mode of mode_shapes.dat: the stations of one member, sorted, with frequency and modal mass
    {
        std::ofstream f("/tmp/coral_panel_test_shapes.dat");
        f<<"# header\n# mode 1 0 Hz modal_mass 10\nh:0 0 0 0 0 0 1 0 0 0\nh:1 1 0 0 0 0 1 0 0 0\n\n\n"
           "# mode 2 2.5 Hz modal_mass 123.5\nh:1 1 0 0.5 0 0 -0.5 0 0.3 0\nother 9 9 9 1 1 1 1 1 1\nh:0 0 0 0.5 0 0 1 0 -0.2 0\nh:2 2 0 0.5 0 0 1 0 0.4 0\n";
        f.close();
        const flex_mode q = flex_mode::read("/tmp/coral_panel_test_shapes.dat", 2, "h:");
        Vec3 u; Mat3 Gq;
        q.displacement(Vec3(0.5, 0.2, -0.5), u, Gq);
        const double dv = Gq.trace();
        // at x = 0.5: u_z = 0.25, theta_y = 0.05, r_z = -1: u_x = theta_y r_z = -0.05; div = theta_y' r_z = 0.5 (-1)
        check(q.a.size() == 3 && q.frequency == 2.5 && q.mass == 123.5 && q.a[0](0) == 0.0 && std::fabs(u(2) - 0.25) < 1e-14
              && std::fabs(u(0) + 0.05) < 1e-14 && std::fabs(dv + 0.5) < 1e-14 && std::fabs(q.curvature(1.0) - 0.3) < 1e-14,
              fmt("a mode of mode_shapes.dat: displacement (%.3f, %.3f) and divergence %.2f at a point, curvature %.2f", u(0), u(2), dv, q.curvature(1.0)));
    }
}

// the pressure on the hull panels (resistance ... hull_pressure, seakeeping ... hull_pressure): the files' values integrated
// over the panels give the solvers' own forces
struct vtk_panels {std::vector<panel> p; std::map<std::string, std::vector<double>> f;};
static vtk_panels read_panel_vtk(const std::string &file)
{
    vtk_panels r;
    std::ifstream in(file);
    std::string w;
    std::vector<Vec3> x;
    std::string line;
    for(int i=0; i<4; ++i) std::getline(in, line);
    size_t n = 0, m = 0;
    while(in>>w)
    {
        if(w=="POINTS") {in>>n>>w; x.resize(n); for(Vec3 &v : x) in>>v(0)>>v(1)>>v(2);}
        else if(w=="POLYGONS")
        {
            in>>m>>n;
            for(size_t i=0; i<m; ++i)
            {
                int nv; in>>nv;
                Vec3 v[4];
                for(int k=0; k<nv; ++k) {size_t j; in>>j; v[k] = x[j];}
                panel q;
                q.nv = nv;
                // area, normal and centroid from the file's vertices alone
                const Vec3 c = v[0];
                Vec3 s = Vec3::Zero(), cs = Vec3::Zero();
                for(int k=1; k+1<nv; ++k) s += 0.5*(v[k] - c).cross(v[k + 1] - c);
                q.area = s.norm(); q.n = s/q.area;
                for(int k=1; k+1<nv; ++k) cs += 0.5*(v[k] - c).cross(v[k + 1] - c).dot(q.n)*(c + v[k] + v[k + 1])/3.0;
                q.c = cs/q.area;
                r.p.push_back(q);
            }
        }
        else if(w=="SCALARS")
        {
            std::string name, a;
            in>>name>>a>>a>>a>>a;
            std::vector<double> &v = r.f[name];
            v.resize(m);
            for(double &d : v) in>>d;
        }
        else if(w=="VECTORS")
        {
            std::string name, a;
            in>>name>>a;
            std::vector<double> &v = r.f[name];
            v.resize(3*m);
            for(double &d : v) in>>d;
        }
    }
    return r;
}

static void test_hull_pressure()
{
    const double g = 9.81, rho = 1000.0;
    // Dawson: R, Fz and My from cp; the mirrored half; cp against the velocity
    {
        const double L = 1.0;
        const panel_mesh w = panel_mesh::wigley(L, 0.1, 0.0625, 40, 8);
        resistance_options o;
        o.rho = rho; o.g = g; o.verbose = false; o.michell = false;
        o.U = {0.25*std::sqrt(g*L), 0.3*std::sqrt(g*L)};
        o.hp_out = "/tmp/coral_panel_test_hp";
        const std::vector<resistance_result> r = ship_resistance(w, o);
        for(int k=0; k<2; ++k)
        {
            const double q = 0.5*rho*o.U[k]*o.U[k];
            vtk_panels h = read_panel_vtk("/tmp/coral_panel_test_hp_0" + std::to_string(k) + ".vtk");
            double R = 0.0, Rdb = 0.0, Fz = 0.0, My = 0.0, S = 0.0, ev = 0.0, Fy = 0.0, vn = 0.0;
            for(size_t i=0; i<h.p.size(); ++i)
            {
                const panel &a = h.p[i];
                const double p = q*h.f["cp"][i];
                const Vec3 v(h.f["velocity"][3*i], h.f["velocity"][3*i+1], h.f["velocity"][3*i+2]);
                R += p*a.n(0)*a.area; Rdb += q*h.f["cp_double_body"][i]*a.n(0)*a.area;
                Fz -= p*a.n(2)*a.area; Fy -= p*a.n(1)*a.area; S += a.area;
                My -= p*(a.c(2)*a.n(0) - a.c(0)*a.n(2))*a.area;
                ev = std::max(ev, std::fabs(p - 0.5*rho*(o.U[k]*o.U[k] - v.squaredNorm()))/q);
                ev = std::max(ev, std::fabs(h.f["cp"][i] - h.f["cp_double_body"][i] - h.f["cp_wave"][i]));
                vn = std::max(vn, std::fabs(v.dot(a.n))/o.U[k]);
            }
            const double e = std::max({std::fabs(R - Rdb - r[k].dawson_p)/std::fabs(r[k].dawson_p), std::fabs(Fz - r[k].dawson_fzt)/std::fabs(r[k].dawson_fzt),
                                       std::fabs(My - r[k].dawson_my)/std::fabs(r[k].dawson_my), std::fabs(S - r[k].S)/r[k].S});
            check((int)h.p.size() == 2*r[k].n_hull && e < 1e-6 && ev < 1e-6 && std::fabs(Fy) < 1e-9*std::fabs(Fz) && vn < 1e-6,
                  fmt("Dawson hull pressure file, Fr %.2f: R, Fz, My, S from it within %.1e of the solver's, v . n %.1e U", r[k].Fr, e, vn));
        }
    }
    // Rankine: - int p n dS of the dynamic pressure is X + T xi, and that of the panel's rise -C33 times the heave. Exact about
    // the uniform stream; about the double-body flow W the solver's X takes the incident wave's pressure with the uniform
    // stream, i rho w0 phi_I, the local pressure (here and in the near field) with W: the difference is
    // rho int (W + U e_x) . grad phi_I n dS. Head waves and oblique ones (the two halves differ); nothing without the option
    {
        const double L = 3.0;
        panel_mesh pm;
        pm.append(panel_mesh::wigley(L, 0.3, 0.1875, 30, 6, 0.2), 0, 1.0, 0.0, Vec3::Zero());
        rankine_options ro;
        ro.rho = rho; ro.g = g; ro.fs_per_wave = 8; ro.verbose = false;
        seakeeping_options so;
        so.U = 0.3*std::sqrt(g*L);
        so.cog = Vec3(0.0, 0.0, -0.0175);
        so.inertia = (rho*pm.hydrostatics(0).volume*0.75*0.75)*Mat3::Identity();
        so.w0 = {std::sqrt(g*2.0*M_PI/(1.5*L))};
        so.m_range = 5.0;
        resistance_options dop;
        dop.rho = rho; dop.g = g; dop.verbose = false;
        const dawson_solver dbf(pm, dop);       // the double-body flow on the half y > 0, its panels in the mesh's order
        std::vector<panel> half;
        for(const panel &q : pm.p) if(q.c(1) > 0.0) half.push_back(q);
        for(const bool db : {false, true})
        for(const double beta : {M_PI, 0.75*M_PI})
        {
            ro.double_body = db;
            so.beta = beta;
            so.free = beta == M_PI ? std::vector<int>{2, 4} : std::vector<int>{2, 3, 4};
            ro.hull_pressure = false;
            const seakeeping_result r0 = rankine_seakeeping(pm, ro).solve(so)[0];
            ro.hull_pressure = true;
            const seakeeping_result r = rankine_seakeeping(pm, ro).solve(so)[0];
            write_hull_pressure("/tmp/coral_panel_test_hp.vtk", r, rho, g);
            vtk_panels h = read_panel_vtk("/tmp/coral_panel_test_hp.vtk");
            const std::complex<double> I(0.0, 1.0);
            Eigen::VectorXcd Fd = Eigen::VectorXcd::Zero(6), Fh = Fd;
            double ea = 0.0;
            for(size_t i=0; i<h.p.size(); ++i)
            {
                const panel &a = h.p[i];
                const std::complex<double> d(h.f["p_dyn_re"][i], h.f["p_dyn_im"][i]), t(h.f["p_re"][i], h.f["p_im"][i]);
                Eigen::VectorXd n(6);
                n<<a.n, a.c.cross(a.n);
                Fd -= rho*g*a.area*d*n; Fh -= rho*g*a.area*(t - d)*n;
                ea = std::max(ea, std::abs(std::polar(h.f["p_abs"][i], h.f["p_phase"][i]*M_PI/180.0) - t)/std::max(1.0, std::abs(t)));
            }
            const Eigen::VectorXcd Fs = r.X + (r.we*r.we*r.A.cast<std::complex<double>>() + I*r.we*r.B.cast<std::complex<double>>())*r.xi;
            Eigen::VectorXcd dX = Eigen::VectorXcd::Zero(6);
            if(db)
                for(size_t i=0; i<half.size(); ++i)
                    for(int s=1; s>=-1; s-=2)
                    {
                        const Vec3 c(half[i].c(0), s*half[i].c(1), half[i].c(2)), n(half[i].n(0), s*half[i].n(1), half[i].n(2));
                        const Vec3 w = so.U*(Vec3(dbf.db_v[i](0), s*dbf.db_v[i](1), dbf.db_v[i](2)) + Vec3(1.0, 0.0, 0.0));
                        const std::complex<double> f = -I*g/r.w0*std::exp(r.k0*c(2))*std::exp(I*r.k0*(c(0)*std::cos(beta) + c(1)*std::sin(beta)));
                        const std::complex<double> wg = f*r.k0*(I*(w(0)*std::cos(beta) + w(1)*std::sin(beta)) + w(2));
                        Eigen::VectorXd N(6);
                        N<<n, c.cross(n);
                        dX += rho*half[i].area*wg*N;
                    }
            double e = 0.0;
            for(const int d : {0, 1, 2, 3, 4, 5})
                if(beta != M_PI || d%2 == 0) e = std::max(e, std::abs(Fd(d) - Fs(d) - dX(d))/std::abs(r.X(d)));
            const std::complex<double> c33 = -rho*g*pm.hydrostatics(0).awp*r.xi(2);
            const double eh = std::abs(Fh(2) - c33)/std::abs(c33);
            check(r0.hull_p.empty() && r0.raw_near == r.raw_near && h.p.size() == pm.p.size() && e < 1e-5 && eh < 1e-5 && ea < 1e-5,
                  fmt(db ? "Rankine hull pressure file, double body, heading %.0f deg: the forces from it within %.1e of X + T xi and the incident wave's part with W + U (%.3f of X3), the rise's %.1e"
                         : "Rankine hull pressure file, uniform stream, heading %.0f deg: the forces from it within %.1e of X + T xi (%.0f), the rise's within %.1e of C33 z",
                      beta*180.0/M_PI, e, std::abs(dX(2))/std::abs(r.X(2)), eh));
        }
        // near_fade: the pressure of the second solve, all panels once
        ro.near_fade = {{1.4, 1.0}};
        so.beta = M_PI; so.free = {2, 4};
        const seakeeping_result f = rankine_seakeeping(pm, ro).solve(so)[0];
        check(f.hull_p.size() == pm.p.size(), "Rankine hull pressure with near_fade: each panel once");
        bool thrown = false;
        try {write_hull_pressure("/tmp/coral_panel_test_hp.vtk", seakeeping_result(), rho, g);}
        catch(const std::exception &) {thrown = true;}
        check(thrown, "hull pressure of a result without it is refused");
    }
}

// two identical ships abreast at the same speed (rankine_options::pair): Wigley III, the mesh ship A at y = +d, ship B the
// mirror image by the solver's images. Far apart: the single ship; oblique waves: the heading mirrored swaps the ships;
// at zero speed: the two-body panel solver, with the coupling between the ships
// the added resistance from the momentum through a control surface (rankine_options::control)
static void test_rankine_ships()
{
    // ships (coral 202): the solution without the symmetry about y = 0
    const double L = 3.0, g = 9.81, rho = 1000.0;
    const panel_mesh w = panel_mesh::wigley(L, 0.3, 0.1875, 30, 6, 0.2), w2 = panel_mesh::wigley(L, 0.2, 0.15, 30, 6, 0.2);
    auto ship = [&](const panel_mesh &h, double d) {panel_mesh m; m.append(h, 0, 1.0, 0.0, Vec3(0.0, d, 0.0)); return m;};
    const panel_mesh one = ship(w, 0.0), one2 = ship(w2, 0.0);
    rankine_options ro;
    ro.rho = rho; ro.g = g; ro.fs_per_wave = 8; ro.verbose = false;
    seakeeping_options so;
    so.U = 0.3*std::sqrt(g*L);
    so.cog = Vec3(0.0, 0.0, -0.0175);
    so.inertia = (rho*one.hydrostatics(0).volume*0.75*0.75)*Mat3::Identity();
    so.free = {2, 4};
    so.w0 = {std::sqrt(g*2.0*M_PI/(1.5*L))};
    so.m_range = 5.0;
    const Mat3 in2 = (rho*one2.hydrostatics(0).volume*0.75*0.75)*Mat3::Identity();
    auto rel = [](const seakeeping_result &a, const seakeeping_result &b)
    {
        return std::max({(a.A - b.A).norm()/a.A.norm(), (a.B - b.B).norm()/a.B.norm(), (a.X - b.X).norm()/a.X.norm(), (a.xi - b.xi).norm()/a.xi.norm()});
    };
    // two ships: hull h1 at y = +d, h2 at y = -d
    auto ships = [&](const panel_mesh &h1, const Mat3 &i1, const panel_mesh &h2, const Mat3 &i2, double d, double beta)
    {
        panel_mesh two;
        two.append(h1, 0, 1.0, 0.0, Vec3(0.0, d, 0.0));
        two.append(h2, 1, 1.0, 0.0, Vec3(0.0, -d, 0.0));
        rankine_options r2 = ro;
        r2.ships.push_back({Vec3(0.0, d, 0.0), Vec3(0.0, d, so.cog(2)), 0.0, i1});
        r2.ships.push_back({Vec3(0.0, -d, 0.0), Vec3(0.0, -d, so.cog(2)), 0.0, i2});
        seakeeping_options s2 = so;
        s2.beta = beta;
        rankine_seakeeping y(two, r2);
        return y.solve(s2)[0];
    };
    const double b150 = 150.0*M_PI/180.0, b210 = 210.0*M_PI/180.0;
    // one ship, heading 150 deg: the half with its images against the whole
    {
        seakeeping_options s1 = so;
        s1.beta = b150;
        rankine_seakeeping rs(one, ro);
        const seakeeping_result a = rs.solve(s1)[0];
        rankine_options rw = ro;
        rw.ships.push_back({Vec3::Zero(), so.cog, 0.0, so.inertia});
        rankine_seakeeping rsw(one, rw);
        const seakeeping_result b = rsw.solve(s1)[0];
        const double e = rel(a, b), er = std::fabs(b.raw/a.raw - 1.0), en = std::fabs(b.raw_near/a.raw_near - 1.0);
        check(rsw.n_hull() == 2*rs.n_hull() && rsw.n_fs() == 2*rs.n_fs() && e < 1e-10 && er < 1e-8 && en < 1e-8,
              fmt("Rankine ships, one ship without the symmetry, heading 150 deg: A, B, X, xi of the half with images within %.1e, Raw %.1e, Raw_near %.1e",
                  e, er, en));
    }
    // two identical ships 0.6 m apart: pair
    {
        rankine_options rp = ro;
        rp.pair = 0.3; rp.ref = Vec3(0.0, 0.3, 0.0);
        seakeeping_options sp = so;
        sp.cog(1) += 0.3; sp.beta = b150;
        rankine_seakeeping x(ship(w, 0.3), rp);
        const seakeeping_result a = x.solve(sp)[0], b = ships(w, so.inertia, w, so.inertia, 0.3, b150);
        const double e = rel(a, b), er = std::fabs(b.raw/a.raw - 1.0);
        const double en = std::max(std::fabs(b.raw_near/a.raw_near - 1.0), std::fabs(b.raw_near_b/a.raw_near_b - 1.0));
        check(b.A.rows() == 12 && e < 1e-4 && er < 1e-4 && en < 1e-3,
              fmt("  two identical ships 0.6 m apart, heading 150 deg: the 12 x 12 A, B, X, xi of pair within %.1e, Raw %.1e, Raw_near of each %.1e",
                  e, er, en));
    }
    // two different ships (breadth 0.3 and 0.2 m, draught 0.1875 and 0.15 m), centre planes 2 L apart, head waves: each as alone
    {
        rankine_seakeeping rs(one, ro), rs2(one2, ro);
        seakeeping_options s2 = so;
        s2.inertia = in2;
        const seakeeping_result a = rs.solve(so)[0], b = rs2.solve(s2)[0], c = ships(w, so.inertia, w2, in2, 3.0, M_PI);
        const double e3 = std::abs(c.xi(2)/a.xi(2) - 1.0), e5 = std::abs(c.xi(4)/a.xi(4) - 1.0);
        const double f3 = std::abs(c.xi(8)/b.xi(2) - 1.0), f5 = std::abs(c.xi(10)/b.xi(4) - 1.0);
        check(e3 < 0.02 && e5 < 0.02 && f3 < 0.02 && f5 < 0.02 && std::abs(a.xi(4)/b.xi(4) - 1.0) > 0.03,
              fmt("  two different ships 2 L apart, head waves: heave and pitch of each alone within %.1e, %.1e (first), %.1e, %.1e (second)", e3, e5, f3, f5));
        char t[240];
        std::snprintf(t, sizeof(t), "    added resistance: near field %.1f (alone %.1f) and %.1f (alone %.1f), far field of both %.1f (the two alone %.1f)",
                      c.raw_near, a.raw_near, c.raw_near_b, b.raw_near, c.raw, a.raw + b.raw);
        check(std::fabs(c.raw_near/a.raw_near - 1.0) < 0.03 && std::fabs(c.raw_near_b/b.raw_near - 1.0) < 0.03 && std::fabs(c.raw/(a.raw + b.raw) - 1.0) < 0.03, t);
    }
    // the different ships 0.6 m apart at heading 150 deg, and with their places swapped at 210 deg: the mirror image
    {
        const seakeeping_result a = ships(w, so.inertia, w2, in2, 0.3, b150), b = ships(w2, in2, w, so.inertia, 0.3, b210);
        double em = 0.0;
        for(int d = 0; d < 6; ++d)
        {
            const double s = d%2 ? -1.0 : 1.0;
            em = std::max({em, std::abs(a.xi(d) - s*b.xi(6 + d)), std::abs(a.xi(6 + d) - s*b.xi(d))});
        }
        em /= a.xi.norm();
        const double en = std::max(std::fabs(a.raw_near/b.raw_near_b - 1.0), std::fabs(a.raw_near_b/b.raw_near - 1.0));
        char t[240];
        std::snprintf(t, sizeof(t), "  0.6 m apart, heading 150 deg, and swapped at 210 deg: the motions mirrored within %.1e, Raw_near %.1e, Raw %.1e; heave %.3f and %.3f",
                      em, en, std::fabs(a.raw/b.raw - 1.0), std::abs(a.xi(2)), std::abs(a.xi(8)));
        check(em < 1e-5 && en < 1e-3 && std::fabs(a.raw/b.raw - 1.0) < 1e-4 && std::abs(std::abs(a.xi(2)) - std::abs(a.xi(8))) > 0.01, t);
    }
}

static void test_rankine_near_roll()
{
    // the near field with roll and yaw free near the roll resonance (coral 227): before, -rho g V mean(xi4 xi6) was left in
    // the rotation of the first-order force. At U = 0 against the far field; one ship, two ships, and pair
    const double L = 3.0, g = 9.81, rho = 1000.0;
    const panel_mesh w = panel_mesh::wigley(L, 0.3, 0.1875, 20, 4, 0.2);
    auto ship = [&](const panel_mesh &h, double d) {panel_mesh m; m.append(h, 0, 1.0, 0.0, Vec3(0.0, d, 0.0)); return m;};
    rankine_options ro;
    ro.rho = rho; ro.g = g; ro.fs_per_wave = 6; ro.beach_width = 0.6; ro.verbose = false;
    seakeeping_options so;
    const double V = ship(w, 0.0).hydrostatics(0).volume;
    so.cog = Vec3(0.0, 0.0, -0.08);
    so.inertia = rho*V*Vec3(0.15*0.15, 0.5625, 0.5625).asDiagonal().toDenseMatrix();
    so.free = {0, 1, 2, 3, 4, 5};
    so.w0 = {std::sqrt(g*2.0*M_PI/L)};
    so.beta = 150.0*M_PI/180.0;
    so.m_range = 5.0;
    const auto t46 = [&](const seakeeping_result &r) {return 0.5*rho*g*V*std::real(r.xi(3)*std::conj(r.xi(5)));};
    char t[300];
    rankine_seakeeping x(ship(w, 0.0), ro);
    const seakeeping_result a = x.solve(so)[0];
    std::snprintf(t, sizeof(t), "Rankine near field with roll and yaw free, U 0, heading 150 deg: roll %.1f rad/m, near %.1f against far %.1f (held %.1f, %.1f); rho g V mean(xi4 xi6) %.0f",
                  std::abs(a.xi(3)), a.raw_near, a.raw, a.raw_near_fixed, a.raw_fixed, t46(a));
    check(std::abs(a.xi(3)) > 5.0 && std::fabs(t46(a)) > 2.0*a.raw && std::fabs(a.raw_near/a.raw - 1.0) < 0.3, t);
    // the same without the symmetry about y = 0 (ships), and two of them 0.6 m apart (pair): both near fields against the far
    rankine_options rw = ro, rp = ro;
    rw.ships.push_back({Vec3::Zero(), so.cog, 0.0, so.inertia});
    rankine_seakeeping z(ship(w, 0.0), rw);
    const seakeeping_result c = z.solve(so)[0];
    rp.pair = 0.3; rp.ref = Vec3(0.0, 0.3, 0.0);
    seakeeping_options sp = so;
    sp.cog(1) += 0.3;
    rankine_seakeeping y(ship(w, 0.3), rp);
    const seakeeping_result b = y.solve(sp)[0];
    std::snprintf(t, sizeof(t), "  as ships: near %.1f; pair, two of them 0.6 m apart: near %.1f + %.1f, far of both %.1f", c.raw_near, b.raw_near, b.raw_near_b, b.raw);
    check(std::fabs(c.raw_near/a.raw_near - 1.0) < 1e-6 && std::fabs((b.raw_near + b.raw_near_b)/b.raw - 1.0) < 0.35, t);
}

static void test_rankine_near_body()
{
    // near_body: the near field in the ship's axes against raw_near on the mean hull and the far field; all modes free, heading 150 deg.
    // At U = 0 the two are the same integral; at speed they leave out different second-order terms (README.md), hence the 15 %
    const double L = 3.0, g = 9.81, rho = 1000.0;
    // the beam 0.6 to 1.4 of the Wigley hull's from stern to bow: with fore-and-aft symmetry most terms cancel along x
    panel_mesh w;
    w.cut_warped = false;
    for(const panel &q : panel_mesh::wigley(L, 0.3, 0.1875, 24, 5, 0.2).p)
    {
        std::vector<Vec3> v;
        for(int k = 0; k < q.nv; ++k) v.push_back(Vec3(q.v[k](0), q.v[k](1)*(1.0 + 0.8*q.v[k](0)/L), q.v[k](2)));
        w.add(v, 0);
    }
    rankine_options ro;
    ro.rho = rho; ro.g = g; ro.fs_per_wave = 8; ro.fs_phizz = true; ro.verbose = false;
    seakeeping_options so;
    so.cog = Vec3(0.0, 0.0, -0.08);
    so.inertia = rho*w.hydrostatics(0).volume*Vec3(0.12*0.12, 0.5625, 0.5625).asDiagonal().toDenseMatrix();
    so.free = {0, 1, 2, 3, 4, 5};
    so.beta = 150.0*M_PI/180.0;
    so.w0 = {std::sqrt(g*2.0*M_PI/(1.25*L))};
    so.m_range = 5.0;
    char t[300];
    for(const double Fn : {0.0, 0.25})
    {
        so.U = Fn*std::sqrt(g*L);
        rankine_options r1 = ro, r2 = ro;
        r1.beach_width = r2.beach_width = 0.6;
        r2.near_body = true;
        rankine_seakeeping x(w, r1), y(w, r2);
        const seakeeping_result a = x.solve(so)[0], b = y.solve(so)[0];
        std::snprintf(t, sizeof(t), "Rankine near field in the ship's axes, Fn %.2f, heading 150 deg: free %.1f (mean hull %.1f, far %.1f), held %.1f (%.1f, %.1f); roll %.1f rad/m",
                      Fn, b.raw_near, a.raw_near, a.raw, b.raw_near_fixed, a.raw_near_fixed, a.raw_fixed, std::abs(a.xi(3)));
        check((a.xi - b.xi).norm() == 0.0 && a.raw == b.raw && std::fabs(b.raw_near - a.raw_near) < (Fn > 0.0 ? 0.15*a.raw_near : 0.02*a.raw_near_fixed)
              && std::fabs(b.raw_near_fixed/a.raw_near_fixed - 1.0) < 0.05 && std::fabs(b.raw_near_parts.sum() - b.raw_near) < 1e-9*a.raw_near_fixed, t);
    }
    // refused where the flow is not tangent to the hull and for two ships
    int refused = 0;
    for(int k = 0; k < 4; ++k)
    {
        rankine_options r = ro;
        r.near_body = true;
        panel_mesh m = w;
        if(k == 0) r.double_body = false;
        if(k == 1) r.fade.push_back({1.5, 1.0});
        if(k == 2) r.near_fade.push_back({1.5, 1.0});
        if(k == 3) {r.pair = 0.3; r.ref = Vec3(0.0, 0.3, 0.0); m = panel_mesh(); m.append(w, 0, 1.0, 0.0, Vec3(0.0, 0.3, 0.0));}
        try {rankine_seakeeping x(m, r);}
        catch(const std::exception &e) {refused += std::string(e.what()).find("near_body") != std::string::npos;}
    }
    check(refused == 4, "  near_body refused with the uniform stream, a fade, near_fade and a pair");
}

// finite depth of the forward-speed (Rankine) solver: the images between z = 0 and the bed, the waves of a ship's encounter
// frequency, the far-field integral's deep limit
static void test_rankine_depth_waves()
{
    const double g = 9.81, h = 0.7;
    double e[2] = {0.0, 0.0};
    for(int alt = 0; alt < 2; ++alt)
        for(double X : {0.0, 0.4, 1.0, 1.49, 1.51, 2.5, 6.0})
            for(double v : {-1.0, -0.35, 0.0, 0.8})
            {
                const double R = X*h, u = v*h;
                double S = 0.0, SR = 0.0, Su = 0.0, s, sr, su;
                const int M = 20000;
                for(int m = M; m >= 2; --m)
                    for(int sg = -1; sg <= 1; sg += 2)
                    {
                        const double d = u - 2.0*sg*m*h, r2 = R*R + d*d, r = std::sqrt(r2), q = (alt && m % 2 ? -1.0 : 1.0)*(alt && m == M ? 0.5 : 1.0);
                        S += q/r; SR -= q*R/(r2*r); Su -= q*d/(r2*r);
                    }
                bed_images(R, u, h, alt == 1, s, sr, su);
                e[alt] = std::max({e[alt], std::fabs(sr - SR)*h*h, std::fabs(su - Su)*h*h, alt ? std::fabs(s - S)*h : 0.0});
            }
    check(e[0] < 5e-6 && e[1] < 5e-6, fmt("the images of a source between z = 0 and the bed against direct sums: %.1e (dphi/dz = 0 on z = 0), %.1e (phi = 0 there)", e[0], e[1]));

    // the roots, the largest encounter frequency of the waves ahead, the wave's own frequency
    double er = 0.0, eo = 0.0, ed = 0.0;
    bool lows = true;
    for(double d : {0.25, 0.4, 1.0})
        for(double U : {0.3, 0.8, 1.4})
            for(double we : {0.8, 2.0, 5.0})
            {
                const encounter_waves w(U, we, g, d);
                for(double m : {w.k1, w.k2, w.low ? w.k3 : w.k2, w.low ? w.k4 : w.k2})
                    er = std::max(er, std::fabs((we + m*U)*(we + m*U)/(g*std::fabs(m)*std::tanh(std::fabs(m)*d)) - 1.0));
                lows = lows && w.low == (we < w.we_c) && w.we_c <= 0.25*g/U*(1.0 + 1e-12);
                for(double c : {-U, -0.5*U, 0.5*U, U})
                {
                    const double w0 = wave_field::own_frequency(we, c, d, g);
                    if(!std::isnan(w0)) eo = std::max(eo, std::fabs(w0 - wave_field::wavenumber(w0, d, g)*c - we)/we);
                    else lows = lows && c > 0.0;
                }
            }
    for(double c : {-1.0, 0.4})
        ed = std::max(ed, std::fabs(wave_field::own_frequency(4.0, c, 50.0, g)/wave_field::own_frequency(4.0, c, -1.0, g) - 1.0));
    check(er < 1e-12 && eo < 1e-12 && ed < 1e-12 && lows,
          fmt("waves at the encounter frequency, depths 0.25 - 1 m: the roots satisfy g k tanh kh = (we + m U)^2 (%.0e), own_frequency (%.0e; 50 m: deep, %.0e)", er, eo, ed));
    const encounter_waves c(1.6, 0.8, g, 0.25);
    check(!c.low && c.we_c == 0.0 && std::isnan(wave_field::own_frequency(0.8, 1.6, 0.25, g)), "  no waves ahead above U = (g h)^(1/2)");

    // Maruo's integral of a smooth |H|^2
    auto f = [](double m, double k, double, double *v) {v[0] = std::exp(-0.3*k)*(1.0 + m*m)/(1.0 + k*k);};
    double el = 0.0;
    for(double U : {0.0, 0.5, 1.1})
        for(double we : {3.0, 5.0})
        {
            const double a = maruo_integral(U, we, 1.0, -1.0, g, 1000.0, 3.0, 30.0, 8, 1, f)[0], b = maruo_integral(U, we, 1.0, -1.0, g, 1000.0, 3.0, 30.0, 8, 1, f, 0.0, 60.0)[0];
            el = std::max(el, std::fabs(b/a - 1.0));
        }
    check(el < 1e-6, fmt("the far-field integral in 60 m depth = deep water: %.1e", el));
}

// the zero-speed solver with its finite-depth Green function against the Rankine solver at U = 0
static void test_rankine_depth_zero_speed()
{
    const double L = 3.0, g = 9.81, rho = 1000.0, h = 0.25;
    panel_mesh m;
    m.append(panel_mesh::wigley(L, 0.3, 0.1875, 20, 4, 0.2), 0, 1.0, 0.0, Vec3::Zero());
    const double k = 2.0*M_PI/(1.0*L), w0 = std::sqrt(g*k*std::tanh(k*h));
    rankine_options ro;
    ro.rho = rho; ro.g = g; ro.depth = h; ro.beach_width = 1.0; ro.verbose = false; ro.fs_growth = 1.08;
    seakeeping_options so;
    so.cog = Vec3(0.0, 0.0, -0.04);
    so.inertia = rho*m.hydrostatics(0).volume*Vec3(0.01, 0.5625, 0.5625).asDiagonal().toDenseMatrix();
    so.free = {2, 4};
    so.w0 = {w0};
    rankine_seakeeping rs(m, ro);
    const seakeeping_result r = rs.solve(so)[0];
    panel_options po;
    po.rho = rho; po.g = g; po.depth = h; po.w = {w0}; po.beta = {M_PI}; po.verbose = false; po.drift = 1;
    panel_solver ps(m, po);
    const hydro_db d = ps.solve();
    const auto rel = [](double a, double b) {return a/b - 1.0;};
    char t[400];
    std::snprintf(t, sizeof(t), "Rankine in 0.25 m depth (draught 0.1875 m), U 0, lambda/L 1, against the Green function: A33 %.1f / %.1f, B33 %.1f / %.1f, "
                  "B55 %.1f / %.1f, |X1| %.1f / %.1f, |X3| %.0f / %.0f, |X5| %.0f / %.0f", r.A(2,2), d.A[0](2,2), r.B(2,2), d.B[0](2,2), r.B(4,4), d.B[0](4,4),
                  std::abs(r.X(0)), std::abs(d.X[0][0](0)), std::abs(r.X(2)), std::abs(d.X[0][0](2)), std::abs(r.X(4)), std::abs(d.X[0][0](4)));
    check(std::fabs(rel(r.A(2,2), d.A[0](2,2))) < 0.12 && std::fabs(rel(r.B(2,2), d.B[0](2,2))) < 0.02 && std::fabs(rel(r.B(4,4), d.B[0](4,4))) < 0.06
          && std::fabs(rel(std::abs(r.X(0)), std::abs(d.X[0][0](0)))) < 0.02 && std::fabs(rel(std::abs(r.X(2)), std::abs(d.X[0][0](2)))) < 0.03
          && std::fabs(rel(std::abs(r.X(4)), std::abs(d.X[0][0](4)))) < 0.02, t);
    std::snprintf(t, sizeof(t), "  held, the added resistance: far %.1f, near %.1f, the Green function's far %.1f", r.raw_fixed, r.raw_near_fixed, -d.D[0][0](0));
    check(std::fabs(rel(r.raw_fixed, -d.D[0][0](0))) < 0.1 && std::fabs(rel(r.raw_near_fixed, -d.D[0][0](0))) < 0.12, t);
    const auto inf = rs.infinite_frequency(0.0);
    double ei = 0.0;
    for(int q : {0, 2, 4}) ei = std::max(ei, std::fabs(rel(inf.A(q, q), d.Ainf(q, q))));
    check(ei < 2e-3, fmt("  the limit of large frequency: surge, heave and pitch within %.1e", ei));
}

// what a damping zone returns of a side wave (damping_zone_return): against the Riccati equation of the reflection coefficient; the
// narrow zones' error in the damping of heave and pitch at U = 0, and the warning
static void test_rankine_damping_zones()
{
    const double g = 9.81;
    typedef std::complex<double> cplx;
    // (R at the point y: phi' = i k (1 - R)/(1 + R) phi, k the local wave number; dR/dy = -2 i k R + k'/(2 k) (1 - R^2), from the end inwards)
    double e = 0.0, r[3][2];
    const double w = 3.0;
    for(int c = 0; c < 6; ++c)
    {
        const double h = c%2 ? 0.05 : -1.0, s = 1.0, b = (c < 2 ? 0.25 : c < 4 ? 0.5 : 1.0)*2.0*M_PI/wave_field::wavenumber(w, h, g);
        auto kn = [&](double y)
        {
            const cplx ws = w*cplx(1.0, s*y*y/(b*b));
            cplx k = h > 0.0 ? ws/std::sqrt(g*h) : ws*ws/g;
            if(h > 0.0) for(int i = 0; i < 50; ++i) {const cplx t = std::tanh(k*h); k -= (g*k*t - ws*ws)/(g*t + g*k*h*(1.0 - t*t));}
            return k;
        };
        double sq = 0.0;
        for(double end : {1.0, -1.0})
        {
            cplx R = end;
            const int n = 4000;
            const double dy = b/n;
            auto f = [&](double y, cplx q)
            {
                const cplx k = kn(y), dk = (kn(y + 1e-5*b) - kn(y - 1e-5*b))/(2e-5*b);
                return -2.0*cplx(0.0, 1.0)*k*q + dk/(2.0*k)*(1.0 - q*q);
            };
            for(int i = 0; i < n; ++i)
            {
                const double y = b - i*dy;
                const cplx a1 = f(y, R), a2 = f(y - 0.5*dy, R - 0.5*dy*a1), a3 = f(y - 0.5*dy, R - 0.5*dy*a2), a4 = f(y - dy, R - dy*a3);
                R -= dy/6.0*(a1 + 2.0*a2 + 2.0*a3 + a4);
            }
            sq += 0.5*std::norm(R);
        }
        r[c/2][c%2] = damping_zone_return(w, h, g, b, s);
        e = std::max(e, std::fabs(r[c/2][c%2] - std::sqrt(sq)));
    }
    char t[400];
    std::snprintf(t, sizeof(t), "a side wave back from a damping zone of 0.25, 0.5, 1 wave length: deep water %.3f, %.3f, %.3f, shallow %.3f, %.3f, %.3f; within %.0e of the Riccati equation",
                  r[0][0], r[1][0], r[2][0], r[0][1], r[1][1], r[2][1], e);
    check(e < 2e-4, t);
    check(std::fabs(damping_zone_return(w, -1.0, g, 2.0, 0.0) - 1.0) < 1e-12 && std::fabs(damping_zone_return(5.0, 0.0, g, 2.0*M_PI*g/25.0) - r[2][0]) < 1e-12
          && std::fabs(damping_zone_return(w, 50.0, g, 2.0*M_PI*g/9.0) - r[2][0]) < 1e-10, "  no damping: all of it; deep water: by the width in wave lengths alone");

    // Wigley hull, U = 0, lambda/L 1 in 0.25 m depth
    const double L = 3.0, h = 0.25;
    panel_mesh m;
    m.append(panel_mesh::wigley(L, 0.3, 0.1875, 20, 4, 0.2), 0, 1.0, 0.0, Vec3::Zero());
    const double k = 2.0*M_PI/L;
    seakeeping_options so;
    so.cog = Vec3(0.0, 0.0, -0.04);
    so.inertia = 1000.0*m.hydrostatics(0).volume*Vec3(0.01, 0.5625, 0.5625).asDiagonal().toDenseMatrix();
    so.free = {2, 4};
    so.w0 = {std::sqrt(g*k*std::tanh(k*h))};
    double B[4][2];
    bool said[4];
    const double bs[4] = {0.25, 0.5, 1.0, 1.5};
    for(int i = 0; i < 4; ++i)
    {
        rankine_options ro;
        ro.g = g; ro.depth = h; ro.beach_width = bs[i]; ro.fs_growth = 1.08; ro.fs_per_wave = 8; ro.near_field = false; ro.verbose = true;
        // what it prints, in a file
        std::cout<<std::flush;
        std::fflush(stdout);
        std::FILE *q = std::tmpfile();
        const int keep = dup(1);
        dup2(fileno(q), 1);
        const seakeeping_result res = rankine_seakeeping(m, ro).solve(so)[0];
        std::fflush(stdout);
        dup2(keep, 1); close(keep);
        std::rewind(q);
        std::string text;
        char buf[512];
        while(std::fgets(buf, sizeof(buf), q)) text += buf;
        std::fclose(q);
        said[i] = text.find("warning: damping zones") != std::string::npos;
        B[i][0] = res.B(2,2); B[i][1] = res.B(4,4);
    }
    auto off = [&](int i, int c) {return std::fabs(B[i][c]/B[3][c] - 1.0);};
    std::snprintf(t, sizeof(t), "  Wigley hull, U 0, 0.25 m depth, zones 0.25, 0.5, 1 against 1.5 longest waves: B33 off by %.3f, %.3f, %.3f, B55 by %.3f, %.3f, %.3f; warned: %s, %s, %s",
                  off(0, 0), off(1, 0), off(2, 0), off(0, 1), off(1, 1), off(2, 1), said[0] ? "yes" : "no", said[1] ? "yes" : "no", said[2] ? "yes" : "no");
    check(said[0] && said[1] && !said[2] && !said[3] && std::max(off(0, 0), off(0, 1)) > 0.05 && std::max(off(2, 0), off(2, 1)) < 0.01, t);
}

static void test_rankine_depth_speed()
{
    const double L = 3.0, g = 9.81, rho = 1000.0, U = 1.085, h = 0.25;
    panel_mesh m;
    m.append(panel_mesh::wigley(L, 0.3, 0.1875, 20, 4, 0.2), 0, 1.0, 0.0, Vec3::Zero());
    seakeeping_options so;
    so.cog = Vec3(0.0, 0.0, -0.04);
    so.inertia = rho*m.hydrostatics(0).volume*Vec3(0.01, 0.5625, 0.5625).asDiagonal().toDenseMatrix();
    so.free = {2, 4};
    so.U = U;
    const double k = 2.0*M_PI/(1.25*L);
    auto w0 = [&](double d) {return std::sqrt(g*k*(d > 0.0 ? std::tanh(k*d) : 1.0));};
    auto opt = [&](double d)
    {
        rankine_options ro;
        ro.rho = rho; ro.g = g; ro.depth = d; ro.fs_per_wave = 6; ro.verbose = false; ro.fs_growth = 1.1;
        return ro;
    };
    char t[400];
    // the steady flow: no flow through the bed and z = 0, faster under the keel than in deep water
    rankine_seakeeping sh(m, opt(h)), dp(m, opt(-1.0));
    double wz = 0.0;
    for(double x : {-1.2, 0.3, 1.45, 2.4})
        for(double y : {0.02, 0.4, 1.7})
            for(double z : {0.0, -h}) if(z < 0.0 || y > 0.3) wz = std::max(wz, std::fabs(sh.steady_velocity(Vec3(x, y, z))(2)));
    const double vk = -sh.steady_velocity(Vec3(0.0, 0.0, -0.22))(0), vd = -dp.steady_velocity(Vec3(0.0, 0.0, -0.22))(0);
    std::snprintf(t, sizeof(t), "steady flow over the bed: w at most %.1e U on the bed and z = 0; under the keel amidships %.3f U (deep water %.3f)", wz, vk, vd);
    check(wz < 1e-5 && vk > vd + 0.02, t);
    // deep water is the limit
    so.w0 = {w0(-1.0)};
    const seakeeping_result a = dp.solve(so)[0];
    so.w0 = {w0(6.0)};
    rankine_seakeeping d6(m, opt(6.0));
    const seakeeping_result b = d6.solve(so)[0];
    std::snprintf(t, sizeof(t), "Rankine at speed in 6 m depth and in deep water: B33 %.1f / %.1f, pitch %.4f / %.4f, far %.0f / %.0f, near %.0f / %.0f", b.B(2,2), a.B(2,2),
                  std::abs(b.xi(4)), std::abs(a.xi(4)), b.raw, a.raw, b.raw_near, a.raw_near);
    check(std::fabs(b.B(2,2)/a.B(2,2) - 1.0) < 0.01 && std::abs(b.xi(4) - a.xi(4)) < 0.01*std::abs(a.xi(4)) && std::fabs(b.raw/a.raw - 1.0) < 0.02 && std::fabs(b.raw_near/a.raw_near - 1.0) < 0.02, t);
    // shallow: the upwind condition on the grid widened for the depth against damping zones; three ways to the added resistance
    so.w0 = {w0(h)};
    rankine_options oc = opt(h), oz = opt(h);
    oc.control = 0.2; oz.radiation = 2;
    rankine_seakeeping up(m, oc), dz(m, oz);
    const seakeeping_result u = up.solve(so)[0], z = dz.solve(so)[0];
    std::snprintf(t, sizeof(t), "Rankine at 1.085 m/s in 0.25 m depth: upwind / damping zones A33 %.1f / %.1f, B33 %.1f / %.1f, B55 %.1f / %.1f, pitch %.4f / %.4f (deep %.4f)", u.A(2,2),
                  z.A(2,2), u.B(2,2), z.B(2,2), u.B(4,4), z.B(4,4), std::abs(u.xi(4)), std::abs(z.xi(4)), std::abs(a.xi(4)));
    check(std::fabs(u.B(2,2)/z.B(2,2) - 1.0) < 0.02 && std::fabs(u.A(2,2)/z.A(2,2) - 1.0) < 0.06 && std::fabs(u.B(4,4)/z.B(4,4) - 1.0) < 0.05
          && std::fabs(std::abs(u.xi(4))/std::abs(z.xi(4)) - 1.0) < 0.02, t);
    std::snprintf(t, sizeof(t), "  added resistance: far %.0f, near %.0f, control surface %.0f; held %.0f, %.0f, %.0f", u.raw, u.raw_near, u.raw_ctrl, u.raw_fixed, u.raw_near_fixed, u.raw_ctrl_fixed);
    check(std::fabs(u.raw_near/u.raw_ctrl - 1.0) < 0.15 && std::fabs(u.raw/u.raw_near - 1.0) < 0.3, t);
}

static void test_rankine_depth_forms()
{
    // the other forms of the solver over a bed: H-matrix, ships without symmetry, the pair; the database; what is refused
    const double L = 3.0, g = 9.81, rho = 1000.0, h = 0.3;
    const panel_mesh w = panel_mesh::wigley(L, 0.3, 0.1875, 12, 3, 0.2);
    auto ship = [&](double d) {panel_mesh m; m.append(w, 0, 1.0, 0.0, Vec3(0.0, d, 0.0)); return m;};
    rankine_options ro;
    ro.rho = rho; ro.g = g; ro.depth = h; ro.fs_per_wave = 5; ro.fs_dx_max = 0.09; ro.verbose = false; ro.fs_growth = 1.2; ro.fs_wave = 0.2; ro.near_field = true;
    seakeeping_options so;
    so.cog = Vec3(0.0, 0.0, -0.04);
    so.inertia = rho*ship(0.0).hydrostatics(0).volume*Vec3(0.01, 0.5625, 0.5625).asDiagonal().toDenseMatrix();
    so.free = {2, 3, 4};
    so.U = 0.9;
    so.beta = 150.0*M_PI/180.0;
    const double k = 2.0*M_PI/(1.2*L);
    so.w0 = {std::sqrt(g*k*std::tanh(k*h))};
    char t[300];
    const auto dif = [](const seakeeping_result &a, const seakeeping_result &b)
    {
        return std::max({(a.xi - b.xi).cwiseAbs().maxCoeff()/b.xi.cwiseAbs().maxCoeff(), (a.B - b.B).cwiseAbs().maxCoeff()/b.B.cwiseAbs().maxCoeff(), std::fabs(a.raw/b.raw - 1.0), std::fabs(a.raw_near/b.raw_near - 1.0)});
    };
    rankine_seakeeping x(ship(0.0), ro);
    const seakeeping_result a = x.solve(so)[0];
    rankine_options ri = ro, rw = ro, rp = ro;
    ri.solver = 1; ri.gmres_tol = 1e-9; ri.aca_eps = 1e-7;
    rankine_seakeeping y(ship(0.0), ri);
    const double e1 = dif(y.solve(so)[0], a);
    rw.ships.push_back({Vec3::Zero(), so.cog, 0.0, so.inertia});
    rankine_seakeeping z(ship(0.0), rw);
    const double e2 = dif(z.solve(so)[0], a);
    std::snprintf(t, sizeof(t), "Rankine over a bed, 150 deg: H-matrix and GMRES = dense LU (%.1e), without the symmetry about y = 0 the same (%.1e)", e1, e2);
    check(e1 < 1e-4 && e2 < 2e-3, t);              // (deep water: 4e-4, the mirrored warped panels)
    rp.pair = 0.35; rp.ref = Vec3(0.0, 0.35, 0.0);
    seakeeping_options sp = so;
    sp.cog(1) += 0.35;
    rankine_seakeeping p(ship(0.35), rp);
    const seakeeping_result c = p.solve(sp)[0];
    rw.ships.clear();
    panel_mesh two = ship(0.35);
    two.append(w, 1, 1.0, 0.0, Vec3(0.0, -0.35, 0.0));
    rw.ships.push_back({Vec3(0.0, 0.35, 0.0), Vec3(0.0, 0.35, -0.04), 0.0, so.inertia});
    rw.ships.push_back({Vec3(0.0, -0.35, 0.0), Vec3(0.0, -0.35, -0.04), 0.0, so.inertia});
    rankine_seakeeping q(two, rw);
    const seakeeping_result d = q.solve(so)[0];
    const double e3 = std::max((c.xi - d.xi).cwiseAbs().maxCoeff()/d.xi.cwiseAbs().maxCoeff(), std::fabs(c.raw/d.raw - 1.0));
    std::snprintf(t, sizeof(t), "  two ships 0.7 m apart, pair and ships: %.1e", e3);
    check(e3 < 2e-3, t);
    // the database: its depth, the wave of an encounter frequency at it
    const hydro_db db = x.database({a}, so);
    const double wo = db.omega0(a.we, so.beta), wd = wave_field::own_frequency(a.we, so.U*std::cos(so.beta), -1.0, g);
    std::snprintf(t, sizeof(t), "  the database: depth %.2f m, w0 %.4f of we %.4f (solved at %.4f; deep water %.4f)", db.depth, wo, a.we, so.w0[0], wd);
    check(db.depth == h && std::fabs(wo/so.w0[0] - 1.0) < 1e-12 && std::fabs(wd/wo - 1.0) > 0.1, t);
    int refused = 0;
    auto expect = [&](const std::function<void()> &f, const char *word) {try {f();} catch(const std::exception &e) {if(std::string(e.what()).find(word) != std::string::npos) ++refused;}};
    expect([&]() {rankine_options r = ro; r.depth = 0.18; rankine_seakeeping s(ship(0.0), r);}, "sea bed");
    expect([&]() {seakeeping_options s = so; s.U = 1.75; x.solve(s);}, "below (g depth)");
    check(refused == 2, "  refused: a hull reaching the bed, a speed above (g h)^(1/2)");
    // the keyword: the wave frequency of a wavelength at the depth, the depth in the table and in the database
    const std::string head = "rho 1000\ngravity 0 0 -9.81\ntime dt 1 end 0\nseakeeping w panel wigley 3 0.3 0.1875 12 3 a2 0.2 speeds 0.9 wavelengths 1.2 1.2 1 cog 0 0 -0.04 "
                             "gyration 0.3 0.75 0.75 free 3 5 fs_per_wave 5 fs_dx_max 0.09 fs_growth 1.2 fs_wave 0.2 quiet save coral_rankine_depth_test.dat ";
    std::string msg;
    try {coral_case kc; kc.read_string(head + "method rankine depth 0.3 database coral_rankine_depth_test.db\n", ".");} catch(const std::exception &ex) {msg = ex.what();}
    double v[4] = {0.0, 0.0, 0.0, 0.0}, dbd = 0.0;
    bool said = false;
    {
        std::ifstream f("coral_rankine_depth_test.dat");
        std::string l;
        while(std::getline(f, l))
            if(!l.empty() && l[0] == '#') said = said || l.find("depth 0.3 m") != std::string::npos;
            else {std::istringstream is(l); is>>v[0]>>v[1]>>v[2]>>v[3];}
        std::ifstream b("coral_rankine_depth_test.db");
        while(b>>l) if(l == "depth") {b>>dbd; break;}
    }
    std::remove("coral_rankine_depth_test.dat");
    std::remove("coral_rankine_depth_test.db");
    expect([&]() {coral_case kc; kc.read_string(head + "method encounter depth 0.3\n", ".");}, "method rankine");
    expect([&]() {coral_case kc; kc.read_string(head + "method rankine depth 0\n", ".");}, "positive");
    std::snprintf(t, sizeof(t), "  keyword depth 0.3: w0 %.4f (%.4f), we %.4f, the table says so (%d), the database %.2f m; refused with method encounter and as 0%s%s", v[2], so.w0[0], v[3],
                  (int)said, dbd, msg.empty() ? "" : ": ", msg.c_str());
    check(msg.empty() && said && dbd == 0.3 && std::fabs(v[2]/so.w0[0] - 1.0) < 1e-3 && std::fabs(v[3] - (v[2] + 0.9*wave_field::wavenumber(v[2], 0.3, g)) ) < 1e-3 && refused == 4, t);
}

static void test_ships_roll_damping()
{
    // viscous roll damping of two ships (roll_b44, roll_b44_b, solve_motions): each at the amplitude of its own roll, the
    // two solved for together. First on a matrix of heave and roll of two ships coupled with each other
    const std::complex<double> I(0.0, 1.0);
    const std::vector<int> fr = {2, 3, 8, 9};
    const double we = 1.3, a = 0.5;
    Eigen::MatrixXcd Z(4, 4);
    Z << 5.0 - 1.0*I, 0.2, 0.3 + 0.1*I, 0.1*I, 0.2, 0.3 - 0.05*I, 0.1*I, 0.08 + 0.06*I,
         0.3 + 0.1*I, 0.1*I, 4.0 - 0.8*I, 0.1, 0.1*I, 0.08 + 0.06*I, 0.1, -0.2 - 0.03*I;
    Eigen::VectorXcd b(4), s0, s1, s2, sw;
    b << 1.0, 0.4*I, 0.8, 0.5 + 0.2*I;
    auto f1 = [](double phi, double, double) {return 0.05 + 0.3*phi;};
    auto f2 = [](double phi, double, double) {return 0.02 + 0.5*phi;};
    seakeeping_options so;
    double B2 = -1.0;
    const double n0 = solve_motions(so, fr, Z, b, we, s0, &B2);
    check(n0 == 0.0 && B2 == 0.0 && (Z*s0 - b).norm() < 1e-12, "two ships' roll damping: none given, the undamped solve");
    so.roll_b44 = f1; so.roll_b44_b = f2; so.roll_wave_amp = a;
    const double B1 = solve_motions(so, fr, Z, b, we, s1, &B2);
    Eigen::MatrixXcd Zb = Z;
    Zb(1, 1) -= I*we*B1; Zb(3, 3) -= I*we*B2;
    const double e1 = std::fabs(B1 - f1(std::abs(s1(1))*a, we, 0.0))/B1, e2 = std::fabs(B2 - f2(std::abs(s1(3))*a, we, 0.0))/B2;
    char t[360];
    std::snprintf(t, sizeof(t), "two ships' roll damping: each at its own amplitude within %.1e, %.1e, the equation within %.1e; roll %.3f -> %.3f and %.3f -> %.3f",
                  e1, e2, (Zb*s1 - b).norm(), std::abs(s0(1)), std::abs(s1(1)), std::abs(s0(3)), std::abs(s1(3)));
    check(e1 < 1e-8 && e2 < 1e-8 && (Zb*s1 - b).norm() < 1e-12 && std::abs(s1(1)) < std::abs(s0(1)) && std::abs(s1(3)) < std::abs(s0(3)), t);
    // the ships' numbers exchanged
    Eigen::MatrixXcd Q = Eigen::MatrixXcd::Zero(4, 4);
    Q(0, 2) = Q(1, 3) = Q(2, 0) = Q(3, 1) = 1.0;
    so.roll_b44 = f2; so.roll_b44_b = f1;
    double C2 = 0.0;
    const double C1 = solve_motions(so, fr, Q*Z*Q, Q*b, we, sw, &C2);
    check(std::fabs(C1/B2 - 1.0) < 1e-8 && std::fabs(C2/B1 - 1.0) < 1e-8 && (Q*sw - s1).norm() < 1e-8,
          fmt("  the ships' numbers exchanged: the same dampings (%.1e, %.1e) and motions (%.1e)", std::fabs(C1/B2 - 1.0), std::fabs(C2/B1 - 1.0), (Q*sw - s1).norm()));
    // two different ships 0.6 m apart in the Rankine method, heading 150 deg, heave, roll and pitch free: the motions fulfil
    // the equation with each ship's damping on its own roll
    const double L = 3.0, g = 9.81, rho = 1000.0, d = 0.3;
    const panel_mesh w = panel_mesh::wigley(L, 0.3, 0.1875, 20, 4, 0.2), w2 = panel_mesh::wigley(L, 0.2, 0.15, 20, 4, 0.2);
    panel_mesh two;
    two.append(w, 0, 1.0, 0.0, Vec3(0.0, d, 0.0));
    two.append(w2, 1, 1.0, 0.0, Vec3(0.0, -d, 0.0));
    rankine_options ro;
    ro.rho = rho; ro.g = g; ro.fs_per_wave = 6; ro.verbose = false; ro.near_field = false;
    auto in = [&](int k, double kx) {return Mat3((rho*two.hydrostatics(k).volume*Vec3(kx*kx, 0.5625, 0.5625)).asDiagonal());};
    ro.ships.push_back({Vec3(0.0, d, 0.0), Vec3(0.0, d, -0.06), 0.0, in(0, 0.12)});
    ro.ships.push_back({Vec3(0.0, -d, 0.0), Vec3(0.0, -d, -0.06), 0.0, in(1, 0.08)});
    seakeeping_options sr;
    sr.U = 0.3*std::sqrt(g*L); sr.beta = 150.0*M_PI/180.0; sr.free = {2, 3, 4}; sr.m_range = 5.0;
    sr.cog = Vec3(0.0, 0.0, -0.06);
    sr.w0 = {std::sqrt(g*2.0*M_PI/(1.5*L))};
    rankine_seakeeping rs(two, ro);
    const seakeeping_result u = rs.solve(sr)[0];
    sr.roll_b44 = [](double, double, double) {return 4.0;};
    sr.roll_b44_b = [](double, double, double) {return 1.5;};
    sr.roll_amp = 1.0;
    const seakeeping_result r = rs.solve(sr)[0];
    double er = 0.0, xn = 0.0;
    for(int q : {2, 3, 4, 8, 9, 10})
    {
        std::complex<double> v = -r.X(q);
        for(int c : {2, 3, 4, 8, 9, 10}) v += (r.C(q, c) - r.we*r.we*(r.M(q, c) + r.A(q, c)) - I*r.we*r.B(q, c))*r.xi(c);
        if(q == 3) v -= I*r.we*4.0*r.xi(3);
        if(q == 9) v -= I*r.we*1.5*r.xi(9);
        er = std::max(er, std::abs(v)/std::abs(r.X(q)));
        xn = std::max(xn, std::abs(r.X(q)));
    }
    std::snprintf(t, sizeof(t), "  Rankine, two ships, heading 150 deg: the motions' equation with B44 4 and 1.5 N m s within %.1e; roll %.3f -> %.3f, %.3f -> %.3f rad/m",
                  er, std::abs(u.xi(3)), std::abs(r.xi(3)), std::abs(u.xi(9)), std::abs(r.xi(9)));
    check(xn > 0.0 && er < 1e-9 && r.b44_visc == 4.0 && r.b44_visc_b == 1.5 && u.b44_visc_b == 0.0
          && std::abs(r.xi(3) - u.xi(3)) > 1e-4 && std::abs(r.xi(9) - u.xi(9)) > 1e-4, t);
}

static void test_rankine_ships_offset()
{
    // ships of different length, one aft of the other (coral 203)
    const double L = 3.0, g = 9.81, rho = 1000.0, zc = -0.0175, xs = -0.4;
    const panel_mesh w = panel_mesh::wigley(L, 0.3, 0.1875, 30, 6, 0.2), ws = panel_mesh::wigley(2.0, 0.2, 0.125, 20, 6, 0.2);
    rankine_options ro;
    ro.rho = rho; ro.g = g; ro.fs_per_wave = 8; ro.verbose = false;
    seakeeping_options so;
    so.U = 0.3*std::sqrt(g*L);
    so.free = {2, 4};
    so.w0 = {std::sqrt(g*2.0*M_PI/(1.5*L))};
    so.m_range = 5.0;
    auto inert = [&](const panel_mesh &h, double k) {panel_mesh m; m.append(h, 0); return Mat3((rho*m.hydrostatics(0).volume*k*k)*Mat3::Identity());};
    const Mat3 i1 = inert(w, 0.75), i2 = inert(ws, 0.5);
    // hull h1 at (xa, +d), h2 at (xb, -d)
    auto mesh2 = [&](const panel_mesh &h1, double xa, const panel_mesh &h2, double xb, double d)
    {
        panel_mesh two;
        two.append(h1, 0, 1.0, 0.0, Vec3(xa, d, 0.0));
        two.append(h2, 1, 1.0, 0.0, Vec3(xb, -d, 0.0));
        return two;
    };
    auto opt2 = [&](const Mat3 &ia, double xa, const Mat3 &ib, double xb, double d)
    {
        rankine_options r2 = ro;
        r2.ships.push_back({Vec3(xa, d, 0.0), Vec3(xa, d, zc), 0.0, ia});
        r2.ships.push_back({Vec3(xb, -d, 0.0), Vec3(xb, -d, zc), 0.0, ib});
        return r2;
    };
    auto ships = [&](const panel_mesh &h1, const Mat3 &ia, double xa, const panel_mesh &h2, const Mat3 &ib, double xb, double d, double beta)
    {
        seakeeping_options s2 = so;
        s2.beta = beta;
        const panel_mesh two = mesh2(h1, xa, h2, xb, d);
        rankine_seakeeping y(two, opt2(ia, xa, ib, xb, d));
        return y.solve(s2)[0];
    };
    auto alone = [&](const panel_mesh &h, const Mat3 &in, double x)
    {
        panel_mesh m; m.append(h, 0, 1.0, 0.0, Vec3(x, 0.0, 0.0));
        rankine_options r1 = ro;
        r1.ref = Vec3(x, 0.0, 0.0);
        seakeeping_options s1 = so;
        s1.cog = Vec3(x, 0.0, zc); s1.inertia = in; s1.beta = M_PI;
        rankine_seakeeping y(m, r1);
        return y.solve(s1)[0];
    };
    // a ship of 3 m and one of 2 m, 0.4 m aft of it, centre planes 2 L apart, head waves: each as alone (complex: the
    // phase of the wave at each ship's reference point)
    {
        const seakeeping_result a = alone(w, i1, 0.0), b = alone(ws, i2, xs), c = ships(w, i1, 0.0, ws, i2, xs, 3.0, M_PI);
        const double e3 = std::abs(c.xi(2)/a.xi(2) - 1.0), e5 = std::abs(c.xi(4)/a.xi(4) - 1.0);
        const double f3 = std::abs(c.xi(8)/b.xi(2) - 1.0), f5 = std::abs(c.xi(10)/b.xi(4) - 1.0);
        check(e3 < 0.02 && e5 < 0.02 && f3 < 0.02 && f5 < 0.02,
              fmt("Rankine ships of 3 m and 2 m, the short one 0.4 m aft, 2 L apart, head waves: heave and pitch of each alone within %.1e, %.1e (long), %.1e, %.1e (short)",
                  e3, e5, f3, f5));
        char t[240];
        std::snprintf(t, sizeof(t), "    added resistance: near field %.1f (alone %.1f) and %.1f (alone %.1f), far field of both %.1f (the two alone %.1f)",
                      c.raw_near, a.raw_near, c.raw_near_b, b.raw_near, c.raw, a.raw + b.raw);
        // (against the long ship's: the short one's is small, lambda 2.25 of its length)
        check(std::fabs(c.raw_near - a.raw_near) < 0.03*a.raw_near && std::fabs(c.raw_near_b - b.raw_near) < 0.03*a.raw_near
              && std::fabs(c.raw/(a.raw + b.raw) - 1.0) < 0.03, t);
    }
    // the two 0.6 m apart, heading 150 deg, and with their places swapped at 210 deg: the mirror image
    {
        const seakeeping_result a = ships(w, i1, 0.0, ws, i2, xs, 0.3, 150.0*M_PI/180.0), b = ships(ws, i2, xs, w, i1, 0.0, 0.3, 210.0*M_PI/180.0);
        double em = 0.0;
        for(int d = 0; d < 6; ++d)
        {
            const double s = d%2 ? -1.0 : 1.0;
            em = std::max({em, std::abs(a.xi(d) - s*b.xi(6 + d)), std::abs(a.xi(6 + d) - s*b.xi(d))});
        }
        em /= a.xi.norm();
        const double en = std::max(std::fabs(a.raw_near/b.raw_near_b - 1.0), std::fabs(a.raw_near_b/b.raw_near - 1.0));
        char t[300];
        std::snprintf(t, sizeof(t), "  0.6 m apart, heading 150 deg, and swapped at 210 deg: the motions mirrored within %.1e, Raw_near %.1e, Raw %.1e; "
                      "heave %.3f and %.3f, pitch %.3f and %.3f", em, en, std::fabs(a.raw/b.raw - 1.0), std::abs(a.xi(2)), std::abs(a.xi(8)),
                      std::abs(a.xi(4)), std::abs(a.xi(10)));
        check(em < 1e-5 && en < 1e-3 && std::fabs(a.raw/b.raw - 1.0) < 1e-4, t);
    }
    // at zero speed (damping zones), heading 150 deg, lambda = L: the two bodies of the zero-speed solver (exact Green
    // function), with the coupling between the ships (3-9: heave force on the long ship by the heave of the short).
    // No lids: the wave is far below the first irregular frequency, and the default lid (one cell per waterline edge,
    // 64 panels in these slender waterlines) moves the solution by 4 % (B39 151.07 against 147.20 without; lids of
    // 384 / 1476 / 5828 panels: 148.64 / 148.11 / 147.71). Before coral 208 add_lid found 8 of the 100 waterline edges
    // of these warped panels and added no lid at all.
    {
        seakeeping_options s0 = so;
        s0.U = 0.0; s0.beta = 150.0*M_PI/180.0;
        s0.w0 = {std::sqrt(g*2.0*M_PI/L)};
        const panel_mesh two = mesh2(w, 0.0, ws, xs, 0.3);
        rankine_options r0 = opt2(i1, 0.0, i2, xs, 0.3);
        rankine_seakeeping y(two, r0);
        const seakeeping_result z = y.solve(s0)[0];
        panel_options po;
        po.rho = rho; po.g = g; po.w = s0.w0; po.beta = {s0.beta}; po.verbose = false; po.ainf = false;
        po.ref = {Vec3(0.0, 0.3, 0.0), Vec3(xs, -0.3, 0.0)};
        const hydro_db db = panel_solver(two, po).solve();
        double ea = 0.0, eb = 0.0, ex = 0.0;
        const int pr[][2] = {{2, 2}, {8, 8}, {4, 4}, {10, 10}};
        for(auto &q : pr)
        {
            ea = std::max(ea, std::fabs(z.A(q[0], q[1])/db.A[0](q[0], q[1]) - 1.0));
            eb = std::max(eb, std::fabs(z.B(q[0], q[1])/db.B[0](q[0], q[1]) - 1.0));
        }
        for(int k : {2, 4, 8, 10}) ex = std::max(ex, std::fabs(std::abs(z.X(k))/std::abs(db.X[0][0](k)) - 1.0));
        check(ea < 0.05 && eb < 0.10 && ex < 0.05,
              fmt("  at zero speed, 0.6 m apart, heading 150 deg: A33, A55 of both ships of the exact Green function within %.3f, B33, B55 %.3f, X3, X5 %.3f (%.0f free-surface panels)",
                  ea, eb, ex, (double)y.n_fs()));
        const double c1 = std::fabs(z.B(2,8)/db.B[0](2,8) - 1.0), c2 = std::fabs(z.B(8,2)/db.B[0](8,2) - 1.0), c3 = std::fabs(z.B(4,10)/db.B[0](4,10) - 1.0);
        check(c1 < 0.08 && c2 < 0.08 && c3 < 0.08 && std::fabs(z.A(2,8) - db.A[0](2,8)) < 0.02*db.A[0](2,2),
              fmt("    between the ships: B39 %.2f (exact %.2f), B93 and B5,11 within %.3f, %.3f", z.B(2,8), db.B[0](2,8), c2, c3));
    }
}

static void test_rankine_m_panel()
{
    // m_panel (coral 204): Maruo's integral ends where the waves get shorter than the hull's waterline panels
    const double L = 3.0, g = 9.81, rho = 1000.0;
    panel_mesh pm;
    pm.append(panel_mesh::wigley(L, 0.3, 0.1875, 30, 6, 0.2), 0);
    rankine_options ro;
    ro.rho = rho; ro.g = g; ro.fs_per_wave = 8; ro.verbose = false;
    seakeeping_options so;
    so.U = 0.3*std::sqrt(g*L);
    so.cog = Vec3(0.0, 0.0, -0.0175);
    so.inertia = (rho*pm.hydrostatics(0).volume*0.75*0.75)*Mat3::Identity();
    so.free = {2, 4};
    so.w0 = {std::sqrt(g*2.0*M_PI/(1.5*L))};
    rankine_seakeeping rs(pm, ro);
    auto raw = [&](double range, double mp)
    {
        seakeeping_options s = so;
        s.m_range = range; s.m_panel = mp;
        return rs.solve(s)[0];
    };
    const seakeeping_result a5 = raw(5.0, 0.0), a40 = raw(40.0, 0.0), b10 = raw(10.0, 1.0), b40 = raw(40.0, 1.0);
    char t[300];
    std::snprintf(t, sizeof(t), "Rankine far field, m_panel 1 (Wigley 30 x 6, Fn 0.3): Raw %.1f at m_range 10 and %.1f at 40 (without: %.1f at 5, %.1f at 40), "
                  "held fixed %.1f and %.1f (%.1f, %.1f); near field %.1f", b10.raw, b40.raw, a5.raw, a40.raw, b10.raw_fixed, b40.raw_fixed,
                  a5.raw_fixed, a40.raw_fixed, b10.raw_near);
    check(std::fabs(b40.raw/b10.raw - 1.0) < 1e-3 && std::fabs(b40.raw_fixed/b10.raw_fixed - 1.0) < 1e-3 && a40.raw > 1.5*a5.raw
          && std::fabs(b10.raw/a5.raw - 1.0) < 0.05 && std::abs(b10.xi(2) - a5.xi(2)) == 0.0, t);
}

static void test_rankine_fs_points()
{
    // fs_points: the upwind difference with 3 points (default) damps every wave along the grid lines, Dawson's 4 points let
    // waves longer than 4.77 panels grow downstream. Wigley held fixed at Fn 0.2: far and near field over the grid
    const double L = 2.0, g = 9.81, rho = 1000.0;
    panel_mesh pm;
    pm.append(panel_mesh::wigley(L, 0.3, 0.125, 40, 6, 0.2), 0);
    seakeeping_options so;
    so.U = 0.2*std::sqrt(g*L);
    so.cog = Vec3(0.0, 0.0, -0.04);
    so.inertia = (rho*pm.hydrostatics(0).volume*0.5*0.5)*Mat3::Identity();
    so.free = {2, 4};
    so.w0 = {std::sqrt(g*2.0*M_PI/(1.1*L))};
    auto run = [&](int points, int per_wave)
    {
        rankine_options ro;
        ro.rho = rho; ro.g = g; ro.verbose = false; ro.solver = 1; ro.fs_per_wave = per_wave; ro.fs_width = 0.25; ro.fs_wave = 0.0;
        ro.fs_growth = 1.2;
        if(points > 0) ro.fs_points = points;
        return rankine_seakeeping(pm, ro).solve(so)[0];
    };
    const seakeeping_result d = run(0, 10), a3 = run(3, 10), b3 = run(3, 16), a4 = run(4, 10), b4 = run(4, 16);
    char t[400];
    std::snprintf(t, sizeof(t), "Rankine, fs_points (Wigley 40 x 6 held, Fn 0.2), far / near on 10 and 16 per wave: 3 points %.1f / %.1f and "
                  "%.1f / %.1f, 4 points %.1f / %.1f and %.1f / %.1f", a3.raw_fixed, a3.raw_near_fixed, b3.raw_fixed, b3.raw_near_fixed,
                  a4.raw_fixed, a4.raw_near_fixed, b4.raw_fixed, b4.raw_near_fixed);
    const double e3 = std::fabs(b3.raw_fixed/a3.raw_fixed - 1.0), e4 = std::fabs(b4.raw_fixed/a4.raw_fixed - 1.0);
    bool thrown = false;
    try {run(5, 10);} catch(const std::exception &) {thrown = true;}
    check(std::fabs(d.raw_fixed/a3.raw_fixed - 1.0) < 1e-9 && e3 < 0.1 && std::fabs(b3.raw_near_fixed/a3.raw_near_fixed - 1.0) < 0.05 && e4 > 3.0*e3 && thrown, t);
}

static void test_rankine_kochin_strip()
{
    // kochin_strip (coral 211): the free-surface panels next to waterline panels with |n_h| < wl_min_nh taken directly in
    // the Kochin function, the line integral on their outer edges. Wigley III, Fn 0.3, uniform stream: the top panels'
    // |n_h| is 0.991 amidships and 1 at the ends, so wl_min_nh 0.995 gives a strip along the middle half, 1.5 all along
    const double L = 3.0, g = 9.81, rho = 1000.0;
    panel_mesh pm;
    pm.append(panel_mesh::wigley(L, 0.3, 0.1875, 30, 6, 0.2), 0);
    seakeeping_options so;
    so.U = 0.3*std::sqrt(g*L);
    so.cog = Vec3(0.0, 0.0, -0.0175);
    so.inertia = (rho*pm.hydrostatics(0).volume*0.75*0.75)*Mat3::Identity();
    so.free = {2, 4};
    so.w0 = {std::sqrt(g*2.0*M_PI/(1.5*L))};
    auto raw = [&](int per_wave, double nh, bool strip)
    {
        rankine_options ro;
        ro.rho = rho; ro.g = g; ro.fs_per_wave = per_wave; ro.verbose = false; ro.double_body = false;
        ro.wl_min_nh = nh; ro.kochin_strip = strip;
        rankine_seakeeping rs(pm, ro);
        return rs.solve(so)[0];
    };
    const seakeeping_result w8 = raw(8, 0.7, false), d8 = raw(8, 0.7, true), m8 = raw(8, 0.995, true), a8 = raw(8, 1.5, true);
    const seakeeping_result w16 = raw(16, 0.7, false), m16 = raw(16, 0.995, true), a16 = raw(16, 1.5, true);
    char t[400];
    std::snprintf(t, sizeof(t), "Rankine far field, kochin_strip (Wigley 30 x 6, Fn 0.3): no flat panels: Raw %.1f as the waterline's %.1f; "
                  "strip amidships %.1f, all along %.1f on 8 per wave; on 16: %.1f, %.1f against %.1f", d8.raw, w8.raw, m8.raw, a8.raw,
                  m16.raw, a16.raw, w16.raw);
    const double em8 = std::fabs(m8.raw/w8.raw - 1.0), em16 = std::fabs(m16.raw/w16.raw - 1.0);
    const double ea8 = std::fabs(a8.raw/w8.raw - 1.0), ea16 = std::fabs(a16.raw/w16.raw - 1.0);
    check(d8.raw == w8.raw && d8.raw_fixed == w8.raw_fixed && em8 > 1e-4 && em8 < 0.07 && em16 < 0.03 && ea16 < 0.5*ea8 && ea16 < 0.3
          && std::fabs(a16.raw_fixed/w16.raw_fixed - 1.0) < 0.15 && std::abs(a8.xi(2) - w8.xi(2)) == 0.0, t);
}

static void test_rankine_kochin_strip_all()
{
    // kochin_strip all (coral 218): the strip along the whole waterline. Wigley III as above, double-body flow: the far
    // field is that of the strip with wl_min_nh 1.5, to which it comes without touching the near field (wl_min_nh 1.5
    // leaves the near field's waterline strip out); without kochin_strip it does nothing
    const double L = 3.0, g = 9.81, rho = 1000.0;
    panel_mesh pm;
    pm.append(panel_mesh::wigley(L, 0.3, 0.1875, 30, 6, 0.2), 0);
    seakeeping_options so;
    so.U = 0.3*std::sqrt(g*L);
    so.cog = Vec3(0.0, 0.0, -0.0175);
    so.inertia = (rho*pm.hydrostatics(0).volume*0.75*0.75)*Mat3::Identity();
    so.free = {2, 4};
    so.w0 = {std::sqrt(g*2.0*M_PI/(1.5*L))};
    auto run = [&](bool strip, bool all, double nh)
    {
        rankine_options ro;
        ro.rho = rho; ro.g = g; ro.fs_per_wave = 10; ro.verbose = false;
        ro.kochin_strip = strip; ro.kochin_strip_all = all; ro.wl_min_nh = nh;
        rankine_seakeeping rs(pm, ro);
        return rs.solve(so)[0];
    };
    const seakeeping_result l = run(false, false, 0.7), n = run(false, true, 0.7), a = run(true, true, 0.7), b = run(true, false, 1.5);
    auto same = [](double x, double y) {return std::fabs(x - y) < 1.0e-9*std::fabs(y);};
    char t[400];
    std::snprintf(t, sizeof(t), "Rankine far field, kochin_strip all (Wigley 30 x 6, Fn 0.3, double body): Raw %.2f as with wl_min_nh 1.5 (%.2f), "
                  "without kochin_strip %.2f (%.2f); near field %.2f as without (%.2f), with wl_min_nh 1.5 %.2f", a.raw, b.raw, n.raw, l.raw,
                  a.raw_near, l.raw_near, b.raw_near);
    check(same(a.raw, b.raw) && same(a.raw_fixed, b.raw_fixed) && same(n.raw, l.raw) && std::fabs(a.raw/l.raw - 1.0) > 0.01
          && same(a.raw_near, l.raw_near) && !same(b.raw_near, l.raw_near) && std::abs(a.xi(2) - l.xi(2)) < 1.0e-9, t);
}

static void test_waterline_warped()
{
    // waterline edges of warped panels (coral 208): a side whose flare changes along the length, so that its panels are
    // warped and their waterline vertices leave z = 0 when the panels are made planar (cut_warped off: one panel per cell;
    // on: the cells at the waterline are two triangles, whose edges stay at z = 0)
    const double L = 3.0, B = 0.3, T = 0.2;
    const int nx = 30, nz = 6;
    auto pt = [&](int i, int j)
    {
        const double x = -0.5*L + L*i/nx, z = -T*j/nz, s = 2.0*x/L;
        return Vec3(x, 0.5*B*(1.0 - 0.9*s*s)*(1.0 - z*z/(T*T)) - z*(0.5 + 0.3*std::sin(4.0*x)), z);
    };
    panel_mesh m, mc;
    m.cut_warped = false;
    for(int i = 0; i < nx; ++i)
        for(int j = 0; j < nz; ++j)
            for(panel_mesh *a : {&m, &mc}) a->add({pt(i, j), pt(i + 1, j), pt(i + 1, j + 1), pt(i, j + 1)}, 0);
    int n1 = 0, n0 = 0, nc = 0;
    double zc = 0.0;
    for(const panel &q : mc.p)
        for(int k = 0; k < q.nv; ++k)
            if(waterline_edge(q, k, 1.0e-3*q.size)) {++nc; zc = std::max(zc, std::max(std::fabs(q.v[k](2)), std::fabs(q.v[(k + 1)%q.nv](2))));}
    check(m.size() == nx*nz && mc.size() == nx*(nz + 1) && nc == nx && zc < 1.0e-12,
          fmt("warped panels: %.0f whole; cut at the waterline %.0f, %.0f edges, off z = 0 by %.1e", (double)m.size(), (double)mc.size(), (double)nc, zc));
    double dy = 0.0, zmax = 0.0, wmax = 0.0, len = 0.0;
    for(const panel &q : m.p)
        for(int k = 0; k < q.nv; ++k)
        {
            const Vec3 &a = q.v[k], &c = q.v[(k + 1)%q.nv];
            const double tz = 1.0e-3*q.size;
            if(std::fabs(a(2)) < tz && std::fabs(c(2)) < tz) ++n0;          // the test without the warp
            if(waterline_edge(q, k, tz))
            {
                ++n1;
                dy += c(1) - a(1);
                len += std::hypot(c(0) - a(0), c(1) - a(1));
                zmax = std::max(zmax, std::max(std::fabs(a(2)), std::fabs(c(2)))/q.size);
                wmax = std::max(wmax, q.warp/q.size);
            }
        }
    // the same panels scaled, turned and moved keep their warp (the planar vertices shift y a little: sum dy)
    panel_mesh m2;
    m2.append(m, 0, 2.0, 0.3, Vec3(1.0, 2.0, 0.0));
    int n2 = 0;
    for(const panel &q : m2.p)
        for(int k = 0; k < q.nv; ++k) if(waterline_edge(q, k, 1.0e-3*q.size)) ++n2;
    const hull_waterline w = waterline(m);
    char t[300];
    std::snprintf(t, sizeof(t), "waterline edges of warped panels: %d of %d found (%d without the warp; vertices off z = 0 by up to %.2g of the "
                  "panel, warp %.2g), sum dy %.1e, length %.4f; scaled and turned %d; %d waterline points", n1, nx, n0, zmax, wmax, dy, len, n2,
                  (int)w.x.size());
    check(n1 == nx && n0 < nx/2 && zmax > 1.0e-3 && zmax <= wmax && std::fabs(dy) < 5e-3 && n2 == nx && std::abs((int)w.x.size() - nx) <= 1
          && std::fabs(w.xb - 0.5*L) < 1e-3 && std::fabs(w.xs + 0.5*L) < 1e-3, t);
}

static void test_rankine_control()
{
    const double L = 3.0, g = 9.81, rho = 1000.0;
    const panel_mesh w = panel_mesh::wigley(L, 0.3, 0.1875, 30, 6, 0.2);
    auto ship = [&](double d) {panel_mesh m; m.append(w, 0, 1.0, 0.0, Vec3(0.0, d, 0.0)); return m;};
    rankine_options ro;
    ro.rho = rho; ro.g = g; ro.fs_per_wave = 8; ro.verbose = false;
    seakeeping_options so;
    so.cog = Vec3(0.0, 0.0, -0.0175);
    so.inertia = (rho*ship(0.0).hydrostatics(0).volume*0.75*0.75)*Mat3::Identity();
    so.free = {2, 4};
    so.w0 = {std::sqrt(g*2.0*M_PI/(1.5*L))};
    so.m_range = 5.0;
    auto run = [&](double d, double U, double c)
    {
        rankine_options rp = ro;
        rp.control = c;
        if(d > 0.0) {rp.pair = d; rp.ref = Vec3(0.0, d, 0.0);}
        seakeeping_options sp = so;
        sp.cog(1) += d; sp.U = U;
        rankine_seakeeping x(ship(d), rp);
        return x.solve(sp)[0];
    };
    // zero speed, one ship held in head waves: the same from surfaces 0.1 L and 0.2 L away; against the far field
    const seakeeping_result a = run(0.0, 0.0, 0.1), b = run(0.0, 0.0, 0.2);
    check(std::fabs(a.raw_ctrl_fixed - b.raw_ctrl_fixed) < 0.03*std::fabs(a.raw_ctrl_fixed) && std::fabs(a.raw_ctrl_fixed - a.raw_fixed) < 0.3*a.raw_fixed
          && a.raw_ctrl_fixed > 0.0,
          fmt("Rankine control surface, zero speed, held: %.1f at 0.1 L, %.1f at 0.2 L (far field %.1f, near field %.1f)", a.raw_ctrl_fixed,
              b.raw_ctrl_fixed, a.raw_fixed, a.raw_near_fixed));
    // the pair at zero speed: both ships alike, and nothing from the water between them (no body in that box)
    const seakeeping_result p = run(0.6, 0.0, 0.1);
    check(std::fabs(p.raw_ctrl_fixed - p.raw_ctrl_fixed_b) < 1e-9*std::fabs(p.raw_ctrl_fixed) && std::fabs(p.raw_ctrl_fixed_gap) < 0.05*std::fabs(p.raw_ctrl_fixed)
          && std::fabs(p.raw_ctrl_gap) < 0.05*std::fabs(p.raw_ctrl_fixed),
          fmt("  pair 1.2 m apart, zero speed: ship A %.1f, ship B %.1f, the water between them %.2f (held), %.2f (free)", p.raw_ctrl_fixed,
              p.raw_ctrl_fixed_b, p.raw_ctrl_fixed_gap, p.raw_ctrl_gap));
    // Fn 0.3, free: the three ways (the control surface below the other two: the free surface's difference scheme
    // does not keep the momentum, panel/README.md)
    const seakeeping_result u = run(0.0, 0.3*std::sqrt(g*L), 0.1);
    check(u.raw_ctrl > 0.6*u.raw_near && u.raw_ctrl < 1.1*u.raw_near,
          fmt("  Fn 0.3, free: control surface %.1f, near field %.1f, far field %.1f", u.raw_ctrl, u.raw_near, u.raw));
    // refused: a surface beyond the grid
    bool rx = false;
    try {run(0.0, 0.3*std::sqrt(g*L), 0.5);} catch(const std::exception &) {rx = true;}
    check(rx, "  refused: a control surface beyond the free-surface grid");
}

// the free-surface grid widened to the longest wave (rankine_options::fs_wave)
static void test_rankine_fs_wave()
{
    const double L = 3.0, g = 9.81, rho = 1000.0;
    const panel_mesh w = panel_mesh::wigley(L, 0.3, 0.1875, 30, 6, 0.2);
    seakeeping_options so;
    so.U = 0.3*std::sqrt(g*L);
    so.cog = Vec3(0.0, 0.0, -0.0175);
    so.inertia = (rho*w.hydrostatics(0).volume*0.75*0.75)*Mat3::Identity();
    so.free = {2, 4};
    so.m_range = 5.0;
    int nfs = 0;
    auto run = [&](double lam, double fw, double width)
    {
        rankine_options ro;
        ro.rho = rho; ro.g = g; ro.fs_per_wave = 8; ro.verbose = false; ro.near_field = false;
        ro.fs_wave = fw; ro.fs_width = width;
        seakeeping_options sp = so;
        sp.w0 = {std::sqrt(g*2.0*M_PI/(lam*L))};
        rankine_seakeeping x(w, ro);
        const seakeeping_result r = x.solve(sp)[0];
        nfs = x.n_fs();
        return r;
    };
    // lambda/L 2.5 (the longest wave 2.6 L): the default grid as one 3 L wide; without fs_wave it is off
    const seakeeping_result a = run(2.5, 0.4, 0.6), b = run(2.5, 0.4, 3.0), c = run(2.5, 0.0, 0.6);
    check(std::fabs(a.B(2,2) - b.B(2,2)) < 0.03*b.B(2,2) && std::fabs(a.A(2,2) - b.A(2,2)) < 0.03*b.A(2,2)
          && std::fabs(c.B(2,2) - b.B(2,2)) > 0.05*b.B(2,2),
          fmt("Rankine fs_wave, Fn 0.3, lambda/L 2.5: B33 %.1f (default), %.1f (3 L wide), %.1f (fs_wave 0); A33 %.1f", a.B(2,2), b.B(2,2), c.B(2,2),
              a.A(2,2)));
    // lambda/L 1.5: the longest wave is shorter than 1.5 L, the grid as before
    run(1.5, 0.4, 0.6);
    const int n1 = nfs;
    run(1.5, 0.0, 0.6);
    check(n1 == nfs, fmt("  lambda/L 1.5: the grid unchanged (%.0f free-surface panels)", (double)n1));
}

static void test_rankine_pair()
{
    const double L = 3.0, g = 9.81, rho = 1000.0;
    const panel_mesh w = panel_mesh::wigley(L, 0.3, 0.1875, 30, 6, 0.2);
    auto ship = [&](double d) {panel_mesh m; m.append(w, 0, 1.0, 0.0, Vec3(0.0, d, 0.0)); return m;};
    const panel_mesh one = ship(0.0);
    rankine_options ro;
    ro.rho = rho; ro.g = g; ro.fs_per_wave = 8; ro.verbose = false;
    seakeeping_options so;
    so.U = 0.3*std::sqrt(g*L);
    so.cog = Vec3(0.0, 0.0, -0.0175);
    so.inertia = (rho*one.hydrostatics(0).volume*0.75*0.75)*Mat3::Identity();
    so.free = {2, 4};
    so.w0 = {std::sqrt(g*2.0*M_PI/(1.5*L))};
    so.m_range = 5.0;
    rankine_seakeeping rs(one, ro);
    const seakeeping_result r1 = rs.solve(so)[0];
    auto pair = [&](double d, double beta, double U)
    {
        const panel_mesh m = ship(d);
        rankine_options rp = ro;
        rp.pair = d; rp.ref = Vec3(0.0, d, 0.0);
        seakeeping_options sp = so;
        sp.cog(1) += d; sp.beta = beta; sp.U = U;
        rankine_seakeeping x(m, rp);
        return x.solve(sp)[0];
    };
    // far apart (centre planes 2 L apart): the single ship
    const seakeeping_result rf = pair(3.0, M_PI, so.U);
    const double e3 = std::abs(rf.xi(2) - r1.xi(2))/std::abs(r1.xi(2)), e5 = std::abs(rf.xi(4) - r1.xi(4))/std::abs(r1.xi(4));
    const double eb = (rf.xi.head<6>() - rf.xi.tail<6>()).norm()/rf.xi.norm();
    check(rf.A.rows() == 12 && e3 < 0.02 && e5 < 0.02 && eb < 1e-12,
          fmt("Rankine pair, 2 L apart, Fn 0.3 head waves: heave and pitch of the single ship within %.2e, %.2e; ship B as A %.1e", e3, e5, eb));
    check(std::fabs(rf.raw_near - r1.raw_near) < 0.03*std::fabs(r1.raw_near) && std::fabs(rf.raw_near_b - rf.raw_near) < 1e-9*std::fabs(rf.raw_near)
          && std::fabs(rf.raw - 2.0*r1.raw) < 0.03*2.0*r1.raw,
          fmt("  added resistance: near field per ship %.1f (single %.1f), far field of the pair %.1f (twice the single %.1f)",
              rf.raw_near, r1.raw_near, rf.raw, 2.0*r1.raw));
    // close (centre planes 0.6 m apart), heading 150 and 210 deg: the ships swap, sway, roll and yaw mirrored
    const seakeeping_result ra = pair(0.3, 150.0*M_PI/180.0, so.U), rb = pair(0.3, 210.0*M_PI/180.0, so.U);
    double em = 0.0, df = 0.0;
    for(int d = 0; d < 6; ++d)
    {
        const double s = d%2 ? -1.0 : 1.0;
        em = std::max({em, std::abs(ra.xi(d) - s*rb.xi(6 + d)), std::abs(ra.xi(6 + d) - s*rb.xi(d))});
        df = std::max(df, std::abs(ra.xi(d) - s*ra.xi(6 + d)));
    }
    check(em < 1e-9*ra.xi.norm() && df > 0.02*ra.xi.norm() && std::fabs(ra.raw_near - rb.raw_near_b) < 1e-6*std::fabs(ra.raw_near),
          fmt("  0.6 m apart, heading 150 and 210 deg: the ships swap within %.1e; the two ships differ (heave %.3f and %.3f)", em,
              std::abs(ra.xi(2)), std::abs(ra.xi(8))));
    // zero speed: the two-body panel solver (damping zones against the exact radiation condition)
    const seakeeping_result rz = pair(0.3, 0.5*M_PI, 0.0);
    panel_mesh two;
    two.append(w, 0, 1.0, 0.0, Vec3(0.0, 0.3, 0.0));
    two.append(w, 1, 1.0, 0.0, Vec3(0.0, -0.3, 0.0));
    panel_options po;
    po.rho = rho; po.g = g; po.w = so.w0; po.beta = {0.5*M_PI}; po.verbose = false;
    po.ref = {Vec3(0.0, 0.3, 0.0), Vec3(0.0, -0.3, 0.0)};
    panel_solver ps(two, po);
    const hydro_db db = ps.solve();
    const double a33 = rz.A(2,2)/db.A[0](2,2) - 1.0, a39 = rz.A(2,8)/db.A[0](2,8) - 1.0, b33 = rz.B(2,2)/db.B[0](2,2) - 1.0,
                 b39 = rz.B(2,8)/db.B[0](2,8) - 1.0;
    const double x3 = std::abs(rz.X(2))/std::abs(db.X[0][0](2)) - 1.0, x9 = std::abs(rz.X(8))/std::abs(db.X[0][0](8)) - 1.0;
    char buf[400];
    std::snprintf(buf, sizeof buf, "  zero speed against the two-body panel solver: A33 %+.3f, B33 %+.3f, between the ships A39 %+.3f, "
                  "B39 %+.3f, |X3| ship A %+.3f, ship B %+.3f", a33, b33, a39, b39, x3, x9);
    check(std::max({std::fabs(a33), std::fabs(a39), std::fabs(b33), std::fabs(b39), std::fabs(x3), std::fabs(x9)}) < 0.1, buf);
    // refused: ship A across y = 0, generalized modes
    bool r1x = false, r2x = false;
    {
        rankine_options rp = ro; rp.pair = 0.1;
        const panel_mesh m = ship(0.1);
        try {rankine_seakeeping x(m, rp);} catch(const std::exception &) {r1x = true;}
        rp.pair = 0.3; rp.solver = 1;
        const panel_mesh m2 = ship(0.3);
        try {rankine_seakeeping x(m2, rp);} catch(const std::exception &) {r2x = true;}
    }
    check(r1x && r2x, "  refused: a ship across y = 0, solver iterative");
}

// damping patch of the free surface (panel_mesh::add_damping, panel_options::fs_damping) in the gap between two fixed
// boxes side by side in beam waves, and the elevation at points (panel_options::probes): with eps = 0 the patch changes
// nothing; the symmetric solve as the full one; the gap's resonance is lowered, 1/peak linearly in eps (a damped
// oscillator: the damping ratio grows by eps/2)
static void test_fs_damping()
{
    std::cout<<"damping patch of the free surface between two boxes"<<std::endl;
    const panel_mesh bx = panel_mesh::box(1.0, 0.3, 0.1, 16, 6, 3);
    auto mesh = [&bx](bool patch)
    {
        panel_mesh m;
        m.append(bx, 0, 1.0, 0.0, Vec3(0.0, 0.2, 0.0));
        m.append(bx, 1, 1.0, 0.0, Vec3(0.0, -0.2, 0.0));
        if(patch) m.add_damping(-0.5, 0.5, -0.05, 0.05, 0.05);
        return m;
    };
    const panel_mesh m0 = mesh(false), m1 = mesh(true);
    int nd = 0;
    for(const panel &q : m1.p) nd += q.damp ? 1 : 0;
    check(nd == 40 && m1.size() == m0.size() + 40, fmt("patch 1.0 x 0.1 m in cells of 0.05: %.0f panels", nd));
    panel_options o; o.rho = 1000.0; o.g = 9.81; o.verbose = false; o.ainf = false; o.beta = {M_PI/2};
    o.ref = {Vec3(0.0, 0.2, 0.0), Vec3(0.0, -0.2, 0.0)}; o.probes = {Vec3(0.0, 0.0, 0.0), Vec3(0.3, 0.0, 0.0)};
    const int nw = 33;
    for(int i = 0; i < nw; ++i) o.w.push_back(5.0 + 0.125*i);
    // the peak of the elevation at the gap's centre over the frequencies (parabola through the three highest values)
    auto peak = [&](const panel_mesh &m, double eps, bool symm, hydro_db &db, double &wp, std::vector<double> &e)
    {
        panel_options q = o; q.fs_damping = eps; q.symmetry = symm;
        panel_solver s(m, q);
        db = s.solve();
        e.clear();
        for(int k = 0; k < nw; ++k) e.push_back(std::abs(s.probe_eta[k](0, 12)));
        int k = (int)(std::max_element(e.begin() + 1, e.end() - 1) - e.begin());
        const double a = e[k-1], b = e[k], c = e[k+1], d = 0.5*(a - c)/(a - 2.0*b + c);
        wp = o.w[k] + 0.125*d;
        return b - 0.25*(a - c)*d;
    };
    hydro_db d0, d1, d2, d3;
    std::vector<double> e0, e1, e2, e3;
    double w0, w1, w2, w3;
    const double p0 = peak(m0, 0.0, true, d0, w0, e0), p1 = peak(m1, 0.0, true, d1, w1, e1);
    double dz = 0.0;
    for(int k = 0; k < nw; ++k)
        dz = std::max({dz, std::fabs(e1[k] - e0[k])/p0, (d1.A[k] - d0.A[k]).norm()/d0.A[k].norm(), (d1.B[k] - d0.B[k]).norm()/d0.A[k].norm()});
    check(dz < 1e-9, fmt("eps = 0: elevation, A and B as without the patch %.1e (peak %.2f at w %.2f)", dz, p0, w0));
    const double q1 = peak(m1, 0.02, true, d1, w1, e1), q2 = peak(m1, 0.04, true, d2, w2, e2), q3 = peak(m1, 0.06, true, d3, w3, e3);
    const double lin = (1.0/q3 - 1.0/q2)/(1.0/q2 - 1.0/q1);
    check(q1 < 0.8*p0 && q2 < q1 && q3 < q2 && std::fabs(lin - 1.0) < 0.1,
          fmt("peak with eps 0.02, 0.04, 0.06: %.3f, %.3f, %.3f; steps of 1/peak in the ratio %.3f", q1, q2, q3, lin));
    std::vector<double> ef;
    hydro_db df;
    double wf;
    const double qf = peak(m1, 0.04, false, df, wf, ef);
    double ds = std::fabs(qf - q2)/q2;
    for(int k = 0; k < nw; ++k) ds = std::max({ds, std::fabs(ef[k] - e2[k])/q2, (df.A[k] - d2.A[k]).norm()/d2.A[k].norm()});
    check(ds < 1e-8, fmt("eps 0.04: the solve with the symmetry about x = 0 and y = 0 against the full one %.1e", ds));
    // far from a small body the elevation is the incident wave (the scattered wave goes with the waterplane area:
    // 1.1e-3 for R 0.05, 3.0e-4 for R 0.025)
    panel_options os; os.rho = 1000.0; os.g = 9.81; os.verbose = false; os.ainf = false; os.beta = {M_PI/6}; os.w = {3.0};
    os.probes = {Vec3(4.0, 3.0, 0.0)};
    const panel_mesh sp = panel_mesh::sphere(0.025, 0.0, 12, 4);
    panel_solver ss(sp, os);
    ss.solve();
    const double K = 9.0/9.81;
    const std::complex<double> ei = std::exp(std::complex<double>(0.0, -K*(4.0*std::cos(M_PI/6) + 3.0*std::sin(M_PI/6))));
    check(std::abs(ss.probe_eta[0](0, 6) - ei) < 5e-4, fmt("elevation far from a small sphere against the incident wave %.1e", std::abs(ss.probe_eta[0](0, 6) - ei)));
}

// the mean drift with a damped patch in the lee of one body (held, free, finite depth): the far field counts what the patch
// absorbs (incident = scattered + absorbed) and gives the momentum the control surface about the body and the patch gives;
// with eps = 0 the far field without a patch
static void test_fs_damping_drift()
{
    std::cout<<"mean drift with a damped patch of the free surface"<<std::endl;
    panel_mesh m0 = panel_mesh::cylinder(1.0, 1.0, 24, 6, 4, true);
    m0.add_lid();
    panel_mesh m1 = m0;
    const int nd = m1.add_damping(1.3, 2.8, -1.0, 1.0, 0.25);
    panel_options o; o.rho = 1000.0; o.g = 9.81; o.verbose = false; o.ainf = false; o.beta = {0.0, 0.6};
    o.mass = {1000.0*m0.hydrostatics(0).volume}; o.cog = {Vec3(0.0, 0.0, -0.7)}; o.inertia = {Mat3::Identity()*800.0};
    o.drift_method = 4; o.drift_control = 3.4;
    double eb = 0.0, ec = 0.0, less = 1e300;
    for(int c = 0; c < 3; ++c)
    {
        o.drift = c == 1 ? 2 : 1;
        o.depth = c == 2 ? 3.0 : -1.0;
        o.w = {c == 1 ? 3.0 : 2.0};        // free at 2 rad/s it follows the wave and scatters nearly nothing (energy per scattered energy)
        o.fs_damping = 0.0;
        panel_solver a(m0, o), b(m1, o);
        a.solve();
        b.solve();
        const double f0 = a.drift_far(0,0);
        if(c == 0)
            check(nd == 48 && (b.drift_far - a.drift_far).cwiseAbs().maxCoeff() < 1e-9*f0,
                  fmt("eps = 0: the far field without the patch (%.1e; %.1f N/m^2)", (b.drift_far - a.drift_far).cwiseAbs().maxCoeff()/f0, f0));
        o.fs_damping = 0.1;
        panel_solver s(m1, o);
        s.solve();
        for(int j = 0; j < 2; ++j)
        {
            eb = std::max(eb, std::fabs(s.energy_balance[j]));
            ec = std::max(ec, std::hypot(s.drift_far(0,j) - s.drift_ctrl(0,j), s.drift_far(1,j) - s.drift_ctrl(1,j))/s.drift_far(0,0));
        }
        less = std::min(less, s.drift_far(0,0)/f0);
    }
    check(eb < 0.03, fmt("eps 0.1: incident = scattered + absorbed by the patch within %.1e of the scattered energy", eb));
    check(ec < 1e-3 && less > 1.05,
          fmt("eps 0.1: far field against the control surface about body and patch %.1e; at least %.2f of the undamped drift", ec, less));
    // a control surface through the patch: refused with damping (the body's force and a part of the patch's), not without
    o.drift = 1; o.depth = -1.0; o.w = {2.0}; o.beta = {0.0};
    auto refused = [&o](const panel_mesh &m, double eps, double R)
    {
        panel_options q = o; q.fs_damping = eps; q.drift_control = R;
        panel_solver s(m, q);
        try {s.solve();}
        catch(const std::exception &e) {return std::string(e.what()).find("cuts the damped patch") != std::string::npos ? 1 : -1;}
        return 0;
    };
    panel_mesh mb = m0;
    mb.add_damping(1.3, 1.8, -0.2, 0.3, 0.5);          // one cell, its nearest point (1.3 m) between two corners (1.315 and 1.334 m)
    const int in = refused(m1, 0.1, 3.4), out = refused(m1, 0.1, 1.2), cut = refused(m1, 0.1, 2.0), cut0 = refused(m1, 0.0, 2.0);
    const int bulge = refused(mb, 0.1, 1.31), clear = refused(mb, 0.1, 1.29);
    check(cut == 1 && bulge == 1 && in == 0 && out == 0 && clear == 0 && cut0 == 0,
          "control surface through the damped patch refused (also between the corners of a cell); outside of it, about it or with eps = 0 not");
    // two bodies: the patch (kept with the panels of body 1) cut by the cylinder of body 2, and outside of both
    panel_mesh m2;
    const panel_mesh cy = panel_mesh::cylinder(1.0, 1.0, 16, 4, 3, true);
    m2.append(cy, 0, 1.0, 0.0, Vec3(-4.0, 0.0, 0.0));
    m2.append(cy, 1, 1.0, 0.0, Vec3(4.0, 0.0, 0.0));
    o.ref = {Vec3(-4.0, 0.0, 0.0), Vec3(4.0, 0.0, 0.0)};
    o.drift_method = 3;
    m2.add_damping(1.5, 2.5, -0.5, 0.5, 0.25);
    const int c2 = refused(m2, 0.1, 2.0), n2 = refused(m2, 0.1, 1.2), z2 = refused(m2, 0.0, 2.0);
    check(c2 == 1 && n2 == 0 && z2 == 0, "two bodies: refused if the cylinder of body 2 cuts the patch");
    // the input: two boxes side by side with the gap damped take the near field without drift_method, with drift_control the
    // control surface (refused: it would be fitted between the boxes, where the patch is); eps 0 leaves the default, the control surface
    auto input = [](const std::string &gap, const std::string &words, hydro_db &d)
    {
        const std::string db = "coral_panel_test_gap.db", bx = " panel box 1.0 0.3 0.1 8 3 2 at 0 ";
        coral_case c;
        try
        {
            c.read_string("gravity 0 0 -9.81\nrho 1000\ntime dt 0.01 end 0.1\nbody a mass 30 inertia 1 1 1\nbody b mass 30 inertia 1 1 1\n"
                          "hydro h" + bx + gap + " 0" + bx + "-" + gap + " 0 bodies a b ref 1 0 " + gap + " 0 ref 2 0 -" + gap
                          + " 0 frequencies 5 6 2 headings 90 drift fixed " + words + " save " + db + "\n");
        }
        catch(const std::exception &e) {return std::string(e.what());}
        d.read(db);
        std::remove(db.c_str());
        return std::string();
    };
    auto same = [](const hydro_db &a, const hydro_db &b) {return (a.D[1][0] - b.D[1][0]).norm() < 1e-9*a.D[1][0].norm();};
    const std::string patch = " -0.5 0.5 -0.05 0.05 0.05";
    hydro_db da, dn, dc, d0, d0c;
    const std::string ea = input("0.2", "fs_damping 0.05" + patch, da), en = input("0.2", "drift_method near fs_damping 0.05" + patch, dn);
    const std::string er = input("0.2", "drift_control 1.2 fs_damping 0.05" + patch, dc);
    const std::string e0 = input("0.8", "fs_damping 0" + patch, d0), e0c = input("0.8", "drift_method control fs_damping 0" + patch, d0c);
    check(ea.empty() && en.empty() && same(da, dn) && er.find("fitted between bodies does not go with fs_damping") != std::string::npos,
          fmt("input: two boxes with a damped gap: the near field by itself (sway of box a %.2f N/m^2)", ea.empty() ? da.D[1][0](1) : 0.0) + ea + en);
    check(e0.empty() && e0c.empty() && same(d0, d0c), "input: eps 0 leaves the control surface " + e0 + e0c);
}

// The steady wave of Dawson's method in the Rankine base flow (rankine_options::steady_wave), Wigley III: Dawson's wave
// velocity is tangent to the hull and the same from the sources and at the centroids; on the free surface the
// interpolation returns the centroid values, nothing upstream and a continuous field; in the seakeeping it changes the
// motions little at Fn 0.1 (the steady wave ~ Fn^2 smaller) and more at Fn 0.3; another speed refused
static void test_rankine_steady_wave()
{
    const double L = 3.0, g = 9.81, rho = 999.1;
    panel_mesh pm;
    pm.append(panel_mesh::wigley(L, 0.3, 0.1875, 30, 6, 0.2), 0, 1.0, 0.0, Vec3::Zero());
    // Dawson's field
    {
        resistance_options od;
        od.rho = rho; od.g = g; od.michell = false; od.verbose = false; od.fs_per_wave = 12; od.fs_points = 3;
        dawson_solver d(pm, od);
        resistance_result r;
        r.L = L; r.S = waterline(pm).S; r.U = 0.3*std::sqrt(g*L);
        d.solve(r.U, r);
        d.wave_field();
        std::vector<panel> half;
        for(const panel &q : pm.p) if(q.c(1) > 0.0) half.push_back(q);
        double vn = 0.0, vm = 0.0, de = 0.0;
        for(size_t i = 0; i < half.size(); ++i)
        {
            vn = std::max(vn, std::fabs(d.hull_wave[i].dot(half[i].n)));
            vm = std::max(vm, d.hull_wave[i].norm());
        }
        // off the hull at a hundredth of the panel size against the centroid value (panels away from the ends)
        double dm = 0.0;
        for(size_t i = 0; i < half.size(); ++i)
        {
            if(std::fabs(half[i].c(0)) > 0.35*L) continue;
            const Vec3 v = d.wave_velocity(half[i].c + 0.01*half[i].size*half[i].n);
            de = std::max(de, (v - d.hull_wave[i]).norm());
            dm = std::max(dm, d.hull_wave[i].norm());
        }
        check(vm > 0.02*r.U && vn < 0.05*vm, fmt("steady wave, Wigley Fn 0.3: |grad phi_w| up to %.3f U on the hull, its normal part %.3f of that",
                                                    vm/r.U, vn/vm));
        check(de < 0.1*dm, fmt("steady wave: grad phi_w just off the hull against the centroid value, %.3f of the largest", de/dm));
        // the free surface: at the centroids the field itself, zero upstream, continuous between
        double ec = 0.0, ev = 0.0, jump = 0.0;
        for(size_t k = 0; k < d.fs_c.size(); ++k)
        {
            const Vec3 &c = d.fs_c[k];
            if(c(0) < -1.2*L || c(1) > 0.4*L) continue;               // inside the faded margins
            const Vec3 a = d.fs_wave_velocity(c(0), c(1)), b = d.wave_velocity(Vec3(c(0), c(1), -1e-4*L));
            ec = std::max(ec, (Vec3(b(0), b(1), 0.0) - a).norm());
            ev = std::max(ev, a.norm());
            // across the cell boundaries next to the centroid (half a column ahead): from both sides
            const double xb = c(0) + 0.5*(d.fs_c[1](0) - d.fs_c[0](0));
            jump = std::max(jump, (d.fs_wave_velocity(xb + 1e-7*L, c(1)) - d.fs_wave_velocity(xb - 1e-7*L, c(1))).norm());
        }
        const Vec3 up = d.fs_wave_velocity(0.5*L + 0.8*L, 0.1*L), ym = d.fs_wave_velocity(0.0, -0.2*L), yp = d.fs_wave_velocity(0.0, 0.2*L);
        check(ec < 0.1*ev && jump < 1e-4*ev, fmt("steady wave on z = 0: interpolated against the sources just below, %.3f; across a cell boundary it changes by %.1e "
                                                 "(of the largest, %.3f U)", ec/ev, jump/ev, ev/r.U));
        check(up.norm() == 0.0 && std::fabs(ym(0) - yp(0)) < 1e-12 && std::fabs(ym(1) + yp(1)) < 1e-12,
              "steady wave on z = 0: zero upstream of the grid, symmetric about y = 0");
    }
    // the seakeeping: Wigley III head waves lambda/L 1.5, heave and pitch free
    auto motions = [&](double Fn, bool sw, double &za, double &th)
    {
        rankine_options ro;
        ro.rho = rho; ro.g = g; ro.fs_per_wave = 8; ro.verbose = false;
        seakeeping_options so;
        so.U = Fn*std::sqrt(g*L);
        if(sw) {ro.steady_wave = so.U; ro.sw_fs_per_wave = 12;}
        so.cog = Vec3(0.0, 0.0, -0.0175);
        so.inertia = (rho*pm.hydrostatics(0).volume*0.75*0.75)*Mat3::Identity();
        so.free = {2, 4};
        so.w0 = {std::sqrt(g*2.0*M_PI/(1.5*L))};
        const seakeeping_result r = rankine_seakeeping(pm, ro).solve(so)[0];
        za = std::abs(r.xi(2)); th = std::abs(r.xi(4))*L/(2.0*M_PI);
    };
    double z0, t0, z1, t1, z2, t2, z3, t3;
    motions(0.3, false, z0, t0);
    motions(0.3, true, z1, t1);
    motions(0.15, false, z2, t2);
    motions(0.15, true, z3, t3);
    const double d3 = std::max(std::fabs(z1/z0 - 1.0), std::fabs(t1/t0 - 1.0)), d15 = std::max(std::fabs(z3/z2 - 1.0), std::fabs(t3/t2 - 1.0));
    check(d15 < 0.5*d3 && d3 > 1e-3, fmt("steady wave in the seakeeping, Wigley III lambda/L 1.5: heave/pitch change by %.4f at Fn 0.3, %.4f at Fn 0.15 "
                                         "(heave %.3f -> %.3f at Fn 0.3)", d3, d15, z0, z1));
    {
        rankine_options ro;
        ro.rho = rho; ro.g = g; ro.fs_per_wave = 8; ro.verbose = false; ro.steady_wave = 0.3*std::sqrt(g*L);
        seakeeping_options so;
        so.U = 0.25*std::sqrt(g*L); so.free = {2, 4}; so.w0 = {std::sqrt(g*2.0*M_PI/(1.5*L))};
        so.inertia = (rho*pm.hydrostatics(0).volume*0.75*0.75)*Mat3::Identity();
        bool thrown = false;
        try {rankine_seakeeping(pm, ro).solve(so);} catch(const std::exception &) {thrown = true;}
        check(thrown, "steady wave: a solve at another speed refused");
    }
}

// fs_dawson: the term (W . grad W) . grad phi in the Rankine free-surface condition (Dawson's operator); the dense and the
// iterative solver must agree with it, it must change the motions about the double body and nothing about the uniform stream
static void test_rankine_fs_dawson()
{
    const double L = 3.0, g = 9.81, rho = 999.1;
    panel_mesh pm;
    pm.append(panel_mesh::wigley(L, 0.3, 0.1875, 30, 6, 0.2), 0, 1.0, 0.0, Vec3::Zero());
    auto motions = [&](bool fd, int solver, bool db, double lam, double &za, double &th)
    {
        rankine_options ro;
        ro.rho = rho; ro.g = g; ro.fs_per_wave = 8; ro.verbose = false; ro.fs_dawson = fd; ro.solver = solver; ro.double_body = db;
        seakeeping_options so;
        so.U = 0.3*std::sqrt(g*L);
        so.cog = Vec3(0.0, 0.0, -0.0175);
        so.inertia = (rho*pm.hydrostatics(0).volume*0.75*0.75)*Mat3::Identity();
        so.free = {2, 4};
        so.w0 = {std::sqrt(g*2.0*M_PI/(lam*L))};
        const seakeeping_result r = rankine_seakeeping(pm, ro).solve(so)[0];
        za = std::abs(r.xi(2)); th = std::abs(r.xi(4))*L/(2.0*M_PI);
    };
    double z0, t0, z1, t1, z2, t2, z3, t3, z4, t4, z5, t5;
    motions(false, 0, true, 1.5, z0, t0);
    motions(true, 0, true, 1.5, z1, t1);
    motions(true, 1, true, 1.5, z2, t2);
    motions(false, 0, false, 1.5, z3, t3);
    motions(true, 0, false, 1.5, z4, t4);
    const double dch = std::max(std::fabs(z1/z0 - 1.0), std::fabs(t1/t0 - 1.0));
    const double dsv = std::max(std::fabs(z2/z1 - 1.0), std::fabs(t2/t1 - 1.0));
    check(dch > 1e-3, fmt("fs_dawson, Wigley III Fn 0.3 lambda/L 1.5: heave %.4f -> %.4f, pitch %.4f -> %.4f (measured heave 1.03)",
                          z0, z1, t0, t1));
    check(dsv < 2e-3, fmt("fs_dawson: dense and iterative solver agree within %.1e", dsv));
    check(z4 == z3 && t4 == t3, "fs_dawson: about the uniform stream (no double body) nothing changes");
    motions(false, 0, true, 1.0, z5, t5);
    motions(true, 0, true, 1.0, z2, t2);
    check(std::fabs(z2/0.97 - 1.0) < 0.15 && std::fabs(z1/1.03 - 1.0) < 0.15,
          fmt("fs_dawson: heave %.3f at lambda/L 1.0 (without %.3f, measured 0.97), %.3f at 1.5 (measured 1.03)", z2, z5, z1));
}

// fs_phizz: the term -Phi_zz (-i w + W . grad) phi in the Rankine free-surface condition (the kinematic condition's Taylor
// term); the dense and the iterative solver must agree with it, it must change the motions about the double body and
// nothing about the uniform stream (Phi_zz = 0). The default since coral 224; the keyword no_fs_phizz switches it off
static void test_rankine_fs_phizz()
{
    const double L = 3.0, g = 9.81, rho = 999.1;
    panel_mesh pm;
    pm.append(panel_mesh::wigley(L, 0.3, 0.1875, 30, 6, 0.2), 0, 1.0, 0.0, Vec3::Zero());
    auto motions = [&](bool fz, bool fd, int solver, bool db, double lam, double &za, double &th, double &ra)
    {
        rankine_options ro;
        ro.rho = rho; ro.g = g; ro.fs_per_wave = 8; ro.verbose = false; ro.fs_phizz = fz; ro.fs_dawson = fd;
        ro.solver = solver; ro.double_body = db;
        seakeeping_options so;
        so.U = 0.3*std::sqrt(g*L);
        so.cog = Vec3(0.0, 0.0, -0.0175);
        so.inertia = (rho*pm.hydrostatics(0).volume*0.75*0.75)*Mat3::Identity();
        so.free = {2, 4};
        so.w0 = {std::sqrt(g*2.0*M_PI/(lam*L))};
        const seakeeping_result r = rankine_seakeeping(pm, ro).solve(so)[0];
        za = std::abs(r.xi(2)); th = std::abs(r.xi(4))*L/(2.0*M_PI); ra = r.raw;
    };
    double z0, t0, r0, z1, t1, r1, z2, t2, r2, z3, t3, r3, z4, t4, r4, z5, t5, r5, z6, t6, r6;
    motions(false, false, 0, true, 1.5, z0, t0, r0);
    motions(true, false, 0, true, 1.5, z1, t1, r1);
    motions(true, false, 1, true, 1.5, z2, t2, r2);
    motions(false, false, 0, false, 1.5, z3, t3, r3);
    motions(true, false, 0, false, 1.5, z4, t4, r4);
    motions(true, true, 0, true, 1.5, z5, t5, r5);
    motions(true, true, 1, true, 1.5, z6, t6, r6);
    const double dch = std::max(std::fabs(z1/z0 - 1.0), std::fabs(t1/t0 - 1.0));
    const double dsv = std::max({std::fabs(z2/z1 - 1.0), std::fabs(t2/t1 - 1.0), std::fabs(r2/r1 - 1.0),
                                 std::fabs(z6/z5 - 1.0), std::fabs(t6/t5 - 1.0), std::fabs(r6/r5 - 1.0)});
    check(dch > 1e-3, fmt("fs_phizz, Wigley III Fn 0.3 lambda/L 1.5: heave %.4f -> %.4f, pitch %.4f -> %.4f (measured heave 1.03)",
                          z0, z1, t0, t1));
    check(dch > 1e-3, fmt("fs_phizz: Raw %.4g -> %.4g; with fs_dawson heave %.4f, pitch %.4f", r0, r1, z5, t5));
    check(dsv < 2e-3, fmt("fs_phizz: dense and iterative solver agree within %.1e (motions and Raw)", dsv));
    check(z4 == z3 && t4 == t3 && r4 == r3, "fs_phizz: about the uniform stream (no double body) nothing changes");
    // the keyword: nothing = fs_phizz, no_fs_phizz = without it
    auto heave = [&](const std::string &opt)
    {
        const std::string f = "coral_panel_test_phizz.dat";
        coral_case c;
        c.read_string("rho 999.1\ngravity 0 0 -9.81\ntime dt 1 end 0\nseakeeping w3 panel wigley 3.0 0.3 0.1875 20 4 a2 0.2 froude 0.3 heading 180 "
                      "wavelengths 1.5 1.5 1 cog 0 0 -0.0175 gyration 0.75 0.75 0.75 free 3 5 method rankine " + opt + " fs_per_wave 6 save " + f + "\n");
        std::ifstream i(f); std::string l; double v = 0.0;
        while(std::getline(i, l)) if(!l.empty() && l[0] != '#') {std::istringstream s(l); for(int k = 0; k < 7; ++k) s >> v;}
        std::remove(f.c_str());
        return v;
    };
    const double h0 = heave(""), h1 = heave("fs_phizz"), h2 = heave("no_fs_phizz");
    auto err = [&](const std::string &opt) {try {heave(opt);} catch(const std::exception &x) {return std::string(x.what()).find("not both") != std::string::npos;} return false;};
    check(rankine_options().fs_phizz && h0 > 0.0 && h0 == h1 && std::fabs(h2/h0 - 1.0) > 1e-3 && err("fs_phizz no_fs_phizz"),
          fmt("fs_phizz is the default: heave %.4f, with the keyword %.4f, no_fs_phizz %.4f; both together fail", h0, h1, h2));
}

// fs_stream_weights (the differences of fs_cross) on a grid about a blunt waterline, the stream uniform and so through the hull at
// both ends, as a base flow faded to the uniform stream (the RIOS bulk carrier, fnpf-coral validation/34_fs_defaults): along the
// stream where all its upstream points are on the water, else along the grid line; and a wave of two rows must not grow where the
// stream crosses the rows between two columns
static void test_fs_stream_weights()
{
    const double dx = 0.05;
    const int nx = 64, ny = 6;
    std::vector<Vec3> c;
    for(int j = 0; j < ny; ++j)
        for(int i = 0; i < nx; ++i)
        {
            const double x = 1.6 - (i + 0.5)*dx, b = std::fabs(x) < 1.0 ? 0.3*(1.0 - std::pow(x, 4)) : 0.0;
            c.push_back(Vec3(x, b + dx*(j + 0.5)*(1.0 + 0.05*j), 0.0));
        }
    // on entry the weights along the grid line, three points upwind
    std::vector<fs_weights> w0(c.size());
    for(int k = 0; k < nx*ny; ++k)
        if(k%nx > 1) {const double h = (c[k] - c[k - 1]).norm(); w0[k] = {{k, 1.5/h}, {k - 1, -2.0/h}, {k - 2, 0.5/h}};}
    std::vector<fs_weights> w = w0;
    // the uniform stream: it enters the grid through its outer edge ahead of the bow and through the hull at the stern
    const int kept = fs_stream_weights(c, nx, std::vector<Vec3>(c.size(), Vec3(-1.0, 0.0, 0.0)), 3, w);
    int in = 0, wrong = 0;
    double lin = 0.0;
    for(int k = 0; k < nx*ny; ++k)
    {
        if(k%nx < 2) continue;
        bool water = true;
        for(int m = 1; m < 3; ++m)
        {
            auto y = [&](int j) {return c[j*nx + k%nx - m](1);};
            water = water && c[k](1) >= 1.5*y(0) - 0.5*y(1) && c[k](1) <= 1.5*y(ny - 1) - 0.5*y(ny - 2);
        }
        if(!water) ++in;
        if((w[k] == w0[k]) == water) ++wrong;
        double d = 0.0;
        for(const auto &e : w[k]) d += e.second*(2.0*c[e.first](0) - 3.0*c[e.first](1) + 1.0);
        if(water) lin = std::max(lin, std::fabs(d + 2.0));
    }
    check(kept == in && wrong == 0 && in >= 8 && lin < 1e-10,
          fmt("fs_stream_weights: the grid line at the %.0f points whose upstream points are inside the hull or outside the grid, the stream "
              "at all others; a linear field exact within %.1e there", in, lin));
    // upwind, three points: the stream crosses 0.2 - 0.8 rows per column; a wave of two rows marched over 25 columns, the middle rows
    const int mx = 28, my = 81;
    std::vector<Vec3> q;
    for(int j = 0; j < my; ++j) for(int i = 0; i < mx; ++i) q.push_back(Vec3(-dx*i, dx*j, 0.0));
    double gain = 0.0;
    for(double s : {0.2, 0.3, 0.4, 0.5, 0.6, 0.8})
    {
        std::vector<fs_weights> u(q.size());
        fs_stream_weights(q, mx, std::vector<Vec3>(q.size(), Vec3(-1.0, s, 0.0)), 3, u);
        std::vector<double> f(q.size(), 0.0);
        for(int j = 0; j < my; ++j) for(int i = 0; i < 2; ++i) f[j*mx + i] = j%2 ? 1.0 : -1.0;
        for(int i = 2; i < mx; ++i)
            for(int j = 0; j < my; ++j)
            {
                double r = 0.0, wk = 0.0;
                for(const auto &e : u[j*mx + i]) (e.first == j*mx + i ? wk : r) += e.first == j*mx + i ? e.second : e.second*f[e.first];
                if(wk > 0.0) f[j*mx + i] = -r/wk;
            }
        // (rows the values at the two edges do not reach)
        gain = std::max(gain, std::fabs(f[40*mx + 27]));
    }
    check(gain < 2.0, fmt("fs_stream_weights, upwind: a wave of two rows after 25 columns %.2f of its start (530 with the rows nearest "
                          "to each point)", gain));
}

// fs_cross (rankine_options::fs_cross): W . grad of the free-surface condition along the stream, not along the grid line. A
// blunt modified Wigley hull (Kashiwagi 2020: L 2.5, B 0.5, d 0.175 m), Fn 0.2, lambda/L 1.1, with fs_phizz: the condition
// then conserves energy, on which Maruo's formula rests, and the far field of the free ship comes to the near field (measured
// R/(rho g A^2 B^2/L) 8.7 - 9.7); dense and iterative agree; the slender Wigley III hardly changes; not with two ships. With the
// damping zones as with the upwind radiation condition: until coral 224 the central difference there let waves of two to three
// panels grow along the stream (far field 12.3 - 15 instead of 9 here, sigma 412 instead of 6 on the RIOS bulk carrier)
static void test_rankine_fs_cross()
{
    const double g = 9.81, rho = 1000.0;
    auto blunt = [](int nx, int nz)
    {
        const double L = 2.5, B = 0.5, d = 0.175;
        auto P = [&](int i, int j)
        {
            const double x = -1.0 + 2.0*i/nx, z = -1.0*j/nz, c = 1.0 - x*x;
            const double e = i == 0 || i == nx || j == nz ? 0.0 : (1.0 - z*z)*c*(1.0 + 0.6*x*x + std::pow(x, 4)) + z*z*(1.0 - std::pow(z, 8))*std::pow(c, 4);
            return Vec3(0.5*L*x, 0.5*B*e, d*z);
        };
        panel_mesh h;
        h.cut_warped = false;
        for(int i = 0; i < nx; ++i)
            for(int j = 0; j < nz; ++j)
            {
                const Vec3 a = P(i, j), b = P(i + 1, j), c = P(i + 1, j + 1), e = P(i, j + 1);
                auto m = [](const Vec3 &v) {return Vec3(v(0), -v(1), v(2));};
                h.add({a, b, c, e}, 0);
                h.add({m(e), m(c), m(b), m(a)}, 0);
            }
        return h;
    };
    auto run = [&](const panel_mesh &pm, double L, double Fn, double lam, double kyy, double zg, bool cross, int solver, bool zones = false)
    {
        rankine_options ro;
        ro.rho = rho; ro.g = g; ro.fs_per_wave = 10; ro.verbose = false; ro.fs_phizz = true; ro.fs_cross = cross; ro.solver = solver;
        if(zones) {ro.radiation = 2; ro.beach_width = 0.25;}
        seakeeping_options so;
        so.U = Fn*std::sqrt(g*L);
        so.cog = Vec3(0.0, 0.0, zg);
        so.inertia = (rho*pm.hydrostatics(0).volume*kyy*kyy)*Mat3::Identity();
        so.free = {2, 4};
        so.m_panel = 1.0;
        so.w0 = {std::sqrt(g*2.0*M_PI/(lam*L))};
        return rankine_seakeeping(pm, ro).solve(so)[0];
    };
    const panel_mesh pm = blunt(48, 8);
    const double n = rho*g*0.5*0.5/2.5;
    const seakeeping_result a = run(pm, 2.5, 0.2, 1.1, 0.59, -0.03, false, 1), b = run(pm, 2.5, 0.2, 1.1, 0.59, -0.03, true, 1),
                            c = run(pm, 2.5, 0.2, 1.1, 0.59, -0.03, true, 0);
    check(std::fabs(b.raw/b.raw_near - 1.0) < 0.12 && a.raw/a.raw_near < 0.75,
          fmt("fs_cross, blunt hull, free: far / near %.2f / %.2f along the grid line, %.2f / %.2f along the stream (measured 8.7 - 9.7)",
              a.raw/n, a.raw_near/n, b.raw/n, b.raw_near/n));
    check(b.raw_fixed/b.raw_near_fixed > 1.3*a.raw_fixed/a.raw_near_fixed,
          fmt("fs_cross, blunt hull, held: far / near %.2f / %.2f -> %.2f / %.2f", a.raw_fixed/n, a.raw_near_fixed/n, b.raw_fixed/n, b.raw_near_fixed/n));
    const double ds = std::max({std::fabs(b.raw/c.raw - 1.0), std::fabs(b.raw_near/c.raw_near - 1.0), std::abs(b.xi(2) - c.xi(2))/std::abs(c.xi(2)),
                                std::abs(b.xi(4) - c.xi(4))/std::abs(c.xi(4))});
    check(ds < 3e-3, fmt("fs_cross: dense and iterative solver agree within %.1e (motions, far and near field)", ds));
    const seakeeping_result z = run(pm, 2.5, 0.2, 1.1, 0.59, -0.03, true, 1, true);
    check(std::max({std::fabs(z.raw/b.raw - 1.0), std::fabs(z.raw_near/b.raw_near - 1.0), std::fabs(z.raw_fixed/b.raw_fixed - 1.0),
                    std::fabs(z.raw_near_fixed/b.raw_near_fixed - 1.0)}) < 0.1,
          fmt("fs_cross with the damping zones, blunt hull: free, far / near %.2f / %.2f, held %.2f / %.2f", z.raw/n, z.raw_near/n, z.raw_fixed/n,
              z.raw_near_fixed/n));
    panel_mesh w;
    w.append(panel_mesh::wigley(3.0, 0.3, 0.1875, 30, 6, 0.2), 0, 1.0, 0.0, Vec3::Zero());
    const seakeeping_result e = run(w, 3.0, 0.3, 1.5, 0.75, -0.0175, false, 1), f = run(w, 3.0, 0.3, 1.5, 0.75, -0.0175, true, 1);
    check(std::fabs(std::abs(f.xi(2))/std::abs(e.xi(2)) - 1.0) < 0.02 && std::fabs(std::abs(f.xi(4))/std::abs(e.xi(4)) - 1.0) < 0.02,
          fmt("fs_cross, Wigley III: heave %.4f -> %.4f, pitch %.4f -> %.4f", std::abs(e.xi(2)), std::abs(f.xi(2)), std::abs(e.xi(4)), std::abs(f.xi(4))));
    bool thrown = false;
    try
    {
        rankine_options ro;
        ro.fs_cross = true; ro.pair = 1.0;
        rankine_seakeeping q(w, ro);
    }
    catch(const std::exception &) {thrown = true;}
    check(thrown, "fs_cross: refused with pair");
}

// steady_surface (rankine_options::steady_surface): the hull's band on a flared side (planar, y = b + s z: the moved
// vertices stay on the plane, the waterline at delta(x), the waterline's shift s delta); the condition about the double
// body's surface z = 0 (without steady_wave) against fs_dawson + fs_phizz (the same terms, other differences); Wigley III
// with Dawson's steady wave: dense and iterative agree, the motions near those on z = 0
static void test_rankine_steady_surface()
{
    {
        const double b = 0.2, sl = 0.3, zb = 0.1;
        std::vector<panel> side;
        panel_mesh pm;
        for(int i = 0; i < 10; ++i)
            for(int k = 0; k < 5; ++k)
            {
                const double xa = 0.1*i, xb = 0.1*(i + 1), za = -0.03*k, zc = -0.03*(k + 1);
                pm.add({Vec3(xa, b + sl*za, za), Vec3(xb, b + sl*za, za), Vec3(xb, b + sl*zc, zc), Vec3(xa, b + sl*zc, zc)}, 0);   // n_y > 0
            }
        auto delta = [](double x) {return 0.02*std::cos(3.0*x);};
        std::vector<std::pair<double, double>> dyw;
        const std::vector<panel> h = hull_band(pm.p, delta, zb, &dyw);
        double eplane = 0.0, ewl = 0.0, eshift = 0.0, emoved = 0.0;
        for(size_t i = 0; i < h.size(); ++i)
            for(int k = 0; k < h[i].nv; ++k)
            {
                const Vec3 &v = h[i].v[k], &v0 = pm.p[i].v[k];
                eplane = std::max(eplane, std::fabs(v(1) - (b + sl*v(2))));
                if(std::fabs(v0(2)) < 1e-12) ewl = std::max(ewl, std::fabs(v(2) - delta(v(0))));
                const double dz = v0(2) > -zb ? delta(v0(0))*(1.0 + v0(2)/zb) : 0.0;
                emoved = std::max(emoved, std::fabs(v(2) - v0(2) - dz) + std::fabs(v(0) - v0(0)));
            }
        for(const auto &d : dyw) eshift = std::max(eshift, std::fabs(d.second - sl*delta(d.first)));
        check(eplane < 1e-12 && ewl < 1e-12 && emoved < 1e-12 && eshift < 1e-12 && dyw.size() == 20,
              fmt("hull_band: flared side, the moved vertices on its plane (%.1e), the waterline at delta (%.1e), dz (%.1e), the "
                  "waterline's shift (%.1e)", eplane, ewl, emoved, eshift));
    }
    const double L = 3.0, g = 9.81, rho = 999.1;
    panel_mesh pm;
    pm.append(panel_mesh::wigley(L, 0.3, 0.1875, 30, 6, 0.2), 0, 1.0, 0.0, Vec3::Zero());
    const double U = 0.3*std::sqrt(g*L);
    auto motions = [&](bool sw, bool ss, int solver, double &za, double &th, double &rn)
    {
        rankine_options ro;
        ro.rho = rho; ro.g = g; ro.fs_per_wave = 8; ro.verbose = false; ro.solver = solver;
        ro.steady_wave = sw ? U : 0.0; ro.steady_surface = ss; ro.fs_dawson = !ss; ro.fs_phizz = !ss;
        seakeeping_options so;
        so.U = U;
        so.cog = Vec3(0.0, 0.0, -0.0175);
        so.inertia = (rho*pm.hydrostatics(0).volume*0.75*0.75)*Mat3::Identity();
        so.free = {2, 4};
        so.w0 = {std::sqrt(g*2.0*M_PI/(1.5*L))};
        const seakeeping_result r = rankine_seakeeping(pm, ro).solve(so)[0];
        za = std::abs(r.xi(2)); th = std::abs(r.xi(4))*L/(2.0*M_PI); rn = r.raw_near;
    };
    double z0, t0, r0, z1, t1, r1, z2, t2, r2, z3, t3, r3, z4, t4, r4;
    motions(false, false, 0, z0, t0, r0);
    motions(false, true, 0, z1, t1, r1);
    motions(true, false, 0, z2, t2, r2);
    motions(true, true, 0, z3, t3, r3);
    motions(true, true, 1, z4, t4, r4);
    const double d0 = std::max(std::fabs(z1/z0 - 1.0), std::fabs(t1/t0 - 1.0));
    check(d0 < 3e-3, fmt("steady_surface on z = 0 (no steady wave) against fs_dawson + fs_phizz: heave %.4f / %.4f, pitch %.4f / %.4f",
                         z1, z0, t1, t0));
    const double dsv = std::max({std::fabs(z4/z3 - 1.0), std::fabs(t4/t3 - 1.0), std::fabs(r4/r3 - 1.0)});
    check(dsv < 2e-3, fmt("steady_surface: dense and iterative solver agree within %.1e", dsv));
    check(std::fabs(z3/z2 - 1.0) < 0.05 && std::fabs(t3/t2 - 1.0) < 0.05,
          fmt("steady_surface, Wigley III Fn 0.3 lambda/L 1.5: heave %.4f (on z = 0 %.4f), pitch %.4f (%.4f)", z3, z2, t3, t2));
}

// the Wigley hull with wall-sided freeboard rows up to z = F (nf rows), below z = 0 as panel_mesh::wigley
static panel_mesh wigley_freeboard(double L, double B, double T, int nx, int nz, double a2, double F, int nf)
{
    panel_mesh m = panel_mesh::wigley(L, B, T, nx, nz, a2);
    auto y0 = [&](double x) {const double q = 4.0*x*x/(L*L); return 0.5*B*(1.0 - q)*(1.0 + a2*q);};
    for(int sg : {-1, 1})
        for(int i = 0; i < nx; ++i)
            for(int k = 0; k < nf; ++k)
            {
                const double xa = -0.5*L + L*i/nx, xb = -0.5*L + L*(i + 1)/nx, za = F*k/nf, zb = F*(k + 1)/nf;
                std::vector<Vec3> v = {Vec3(xa, sg*y0(xa), za), Vec3(xb, sg*y0(xb), za), Vec3(xb, sg*y0(xb), zb), Vec3(xa, sg*y0(xa), zb)};
                panel_mesh t;
                t.add(v, 0);
                if(t.p.empty()) continue;
                if(t.p[0].n(1)*sg < 0.0) {std::reverse(v.begin(), v.end()); t.p.clear(); t.add(v, 0);}
                m.p.push_back(t.p[0]);
            }
    return m;
}

static void test_hull_cut()
{
    // a flared side y = b + sl z, rows of 0.03 m from z = -0.15 to +0.06, cut at zeta(x) between the rows: the vertices on
    // the side and not above zeta, the area that of the side up to the chords between the cut points, one waterline
    // edge per column with its ends on zeta; zeta within snap of a row: that row's vertices put on it, no slivers
    {
        const double b = 0.2, sl = 0.3;
        panel_mesh pm;
        for(int i = 0; i < 10; ++i)
            for(int k = -2; k < 5; ++k)
            {
                const double xa = 0.1*i, xb = 0.1*(i + 1), za = -0.03*k, zc = -0.03*(k + 1);
                pm.add({Vec3(xa, b + sl*za, za), Vec3(xb, b + sl*za, za), Vec3(xb, b + sl*zc, zc), Vec3(xa, b + sl*zc, zc)}, 0);
            }
        auto zeta = [](double x) {return 0.01 + 0.005*std::cos(3.0*x);};
        std::vector<int> mask;
        std::vector<Vec3> wp;
        const std::vector<panel> h = hull_cut(pm.p, zeta, 1.0e-4, &mask, &wp);
        double eplane = 0.0, eabove = 0.0, ewl = 0.0, A = 0.0, A0 = 0.0;
        int nwl = 0;
        for(size_t i = 0; i < h.size(); ++i)
        {
            A += h[i].area;
            for(int k = 0; k < h[i].nv; ++k)
            {
                const Vec3 &v = h[i].v[k];
                eplane = std::max(eplane, std::fabs(v(1) - (b + sl*v(2))));
                eabove = std::max(eabove, v(2) - zeta(v(0)));
                if((mask[i] >> k) & 1)
                {
                    ++nwl;
                    const Vec3 &c = h[i].v[(k + 1)%h[i].nv];
                    ewl = std::max({ewl, std::fabs(v(2) - zeta(v(0))), std::fabs(c(2) - zeta(c(0)))});
                }
            }
        }
        for(int i = 0; i < 10; ++i) A0 += 0.1*(0.15 + 0.5*(zeta(0.1*i) + zeta(0.1*(i + 1))))*std::sqrt(1.0 + sl*sl);
        check(eplane < 1e-12 && eabove < 1e-12 && ewl < 1e-12 && std::fabs(A/A0 - 1.0) < 1e-12 && nwl == 10 && wp.size() == 20 &&
              h.size() == 60 && mask.size() == h.size(),
              fmt("hull_cut: flared side, on its plane, none above zeta, the waterline on zeta (largest error %.1e), %.0f waterline "
                  "edges, the area %.10f / %.10f", std::max({eplane, eabove, ewl}), nwl, A, A0));
        auto zs = [](double x) {return 0.03 + 0.5e-4*std::cos(3.0*x);};
        const std::vector<panel> hs = hull_cut(pm.p, zs, 1.0e-4, &mask, &wp);
        double amin = 1e300, ez = 0.0;
        for(const panel &q : hs) {amin = std::min(amin, q.area); for(int k = 0; k < q.nv; ++k) ez = std::max(ez, q.v[k](2) - zs(q.v[k](0)));}
        check(hs.size() == 60 && amin > 0.5*0.1*0.03 && ez < 1e-4,      // (the panels' planes through the vertices on zeta)
              fmt("hull_cut: zeta within snap of a row: %.0f panels, the smallest %.2e m^2 (no slivers)", (double)hs.size(), amin));
    }
    // dry_transom: a box's aft face (x = 0, facing -x) taken out with its masks, the bottom and the sides kept (also the
    // sides' panels at x = 0 .. 0.1, whose vertices are not all in the aft plane)
    {
        panel_mesh pm;
        pm.add({Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.1, 0.0), Vec3(0.0, 0.1, -0.1), Vec3(0.0, 0.0, -0.1)}, 0);      // aft face, n -x
        pm.add({Vec3(0.0, 0.1, 0.0), Vec3(0.0, 0.2, 0.0), Vec3(0.0, 0.2, -0.1), Vec3(0.0, 0.1, -0.1)}, 0);
        pm.add({Vec3(0.0, 0.2, -0.1), Vec3(0.1, 0.2, -0.1), Vec3(0.1, 0.2, 0.0), Vec3(0.0, 0.2, 0.0)}, 0);      // side
        pm.add({Vec3(0.0, 0.0, -0.1), Vec3(0.1, 0.0, -0.1), Vec3(0.1, 0.2, -0.1), Vec3(0.0, 0.2, -0.1)}, 0);    // bottom, n -z
        std::vector<panel> h = pm.p;
        std::vector<int> mask = {1, 2, 3, 4};
        const double nx0 = h[0].n(0);
        const int nd = dry_transom(h, &mask);
        check(nx0 < -0.99 && nd == 2 && h.size() == 2 && mask.size() == 2 && mask[0] == 3 && mask[1] == 4 && std::fabs(h[0].n(1)) > 0.99,
              fmt("dry_transom: the aft face's %.0f panels taken out (n_x %.2f), %.0f left with their masks", nd, nx0, (double)h.size()));
    }
    // the nonlinear steady flow of the Wigley hull with its freeboard cut at the wave against the band (Fn 0.3, 80 x 16):
    // within 3 % in Cw; Dawson's linear solution the same (below z = 0 the same panels)
    const double L = 3.0, g = 9.81, rho = 999.1;
    {
        resistance_options o;
        o.rho = rho; o.g = g; o.L = L; o.U = {0.3*std::sqrt(g*L)}; o.michell = false; o.raven = 15; o.raven_raise = 1.5;
        o.fs_points = 3; o.verbose = false;
        const auto rb = ship_resistance(panel_mesh::wigley(L, 0.3, 0.1875, 80, 16, 0.0), o);
        const auto rc = ship_resistance(wigley_freeboard(L, 0.3, 0.1875, 80, 16, 0.0, 0.1, 6), o);
        const double cb = rb[0].cw(rb[0].raven_R, rho), cc = rc[0].cw(rc[0].raven_R, rho);
        check(rb[0].raven_converged && rc[0].raven_converged && std::fabs(cc/cb - 1.0) < 0.03 &&
              std::fabs(rc[0].dawson_p/rb[0].dawson_p - 1.0) < 1e-6,
              fmt("nonlinear steady flow, Wigley Fn 0.3: the hull with its freeboard cut at the wave Cw %.4e (%.0f steps), the band %.4e "
                  "(%.0f steps)", cc, rc[0].raven_steps, cb, rb[0].raven_steps));
    }
    // steady_surface on Wigley III (Fn 0.3, lambda/L 1.5, the mesh of test_rankine_steady_surface): ss_freeboard against the
    // band, heave and pitch within 2 %
    {
        const panel_mesh pm = panel_mesh::wigley(L, 0.3, 0.1875, 30, 6, 0.2);
        const double U = 0.3*std::sqrt(g*L);
        auto motions = [&](bool cut, double &za, double &th)
        {
            rankine_options ro;
            ro.rho = rho; ro.g = g; ro.fs_per_wave = 8; ro.verbose = false;
            ro.steady_wave = U; ro.steady_surface = true;
            if(cut) ro.ss_freeboard = wigley_freeboard(L, 0.3, 0.1875, 30, 6, 0.2, 0.06, 3);
            seakeeping_options so;
            so.U = U;
            so.cog = Vec3(0.0, 0.0, -0.0175);
            so.inertia = (rho*pm.hydrostatics(0).volume*0.75*0.75)*Mat3::Identity();
            so.free = {2, 4};
            so.w0 = {std::sqrt(g*2.0*M_PI/(1.5*L))};
            const seakeeping_result r = rankine_seakeeping(pm, ro).solve(so)[0];
            za = std::abs(r.xi(2)); th = std::abs(r.xi(4))*L/(2.0*M_PI);
        };
        double zb, tb, zc, tc;
        motions(false, zb, tb);
        motions(true, zc, tc);
        check(std::fabs(zc/zb - 1.0) < 0.02 && std::fabs(tc/tb - 1.0) < 0.02,
              fmt("steady_surface, Wigley III: the hull with its freeboard cut at zeta_s heave %.4f, pitch %.4f; the band %.4f, %.4f",
                  zc, tc, zb, tb));
    }
}

static void test_panel_images()
{
    // a source panel between the bed z = -h, z = 0 and the walls y = +-W/2: no flow through any of them, the gradient that of s,
    // the flux along the duct, the limits
    char t[300];
    double ew = 0.0, eb = 0.0, ez = 0.0, eg = 0.0;
    for(double h : {0.0, 0.3, 1.0, 6.0})
        for(double W : {2.0, 7.0})
            for(int c = 0; c < 5; ++c)
            {
                const int pz = c < 2 ? 0 : (c < 4 ? 1 : -1), py = c == 1 || c == 3 ? -1 : 1;
                if(pz == 1 && py == -1 && h > 0.0) continue;
                const double H = h > 0.0 ? h : 1.0, zq = pz == 0 ? 0.0 : -0.4*std::min(H, 0.5), dz = pz ? 0.02 : 0.0;
                panel_mesh pm;
                pm.add({Vec3(0.1, 0.3, zq), Vec3(0.16, 0.3, zq), Vec3(0.16, 0.35, zq - dz), Vec3(0.1, 0.35, zq - dz)}, 0);
                const panel &q = pm.p[0];
                double s, a, b;
                for(int n = 0; n < 24; ++n)
                {
                    const double x = 3.0*std::sin(1.7*n), y = 0.5*W*std::fabs(std::sin(0.9*n + 0.2)), z = -H*std::fabs(std::cos(2.3*n));
                    const double u = q.area/std::max(0.05, (Vec3(x, y, z) - q.c).squaredNorm()) + 2.0*q.area/(H*W);
                    ew = std::max(ew, std::fabs(panel_images(q, Vec3(x, 0.5*W, z), false, py, pz, s, h, W)(1))/u);
                    if(h > 0.0) eb = std::max(eb, std::fabs(panel_images(q, Vec3(x, y, -h), false, py, pz, s, h, W)(2))/u);
                    if(pz)
                    {
                        const double w = panel_images(q, Vec3(x, y, 0.0), false, py, pz, s, h, W)(2);
                        ez = std::max(ez, std::fabs(pz > 0 ? w : s)/u);
                    }
                    if(h > 0.0 && pz > 0) continue;
                    const Vec3 X(x, y, z), g = panel_images(q, X, false, py, pz, s, h, W);
                    for(int d = 0; d < 3; ++d)
                    {
                        Vec3 e = Vec3::Zero();
                        e(d) = 1e-4;
                        panel_images(q, X + e, false, py, pz, a, h, W);
                        panel_images(q, X - e, false, py, pz, b, h, W);
                        eg = std::max(eg, std::fabs((a - b)/2e-4 - g(d))/u);
                    }
                }
            }
    std::snprintf(t, sizeof(t), "images of a source panel in walls, bed and z = 0: flow through them %.1e, %.1e, %.1e of the source's; the gradient is that of s within %.1e", ew, eb, ez, eg);
    check(ew < 1e-10 && eb < 1e-10 && ez < 1e-10 && eg < 1e-3, t);
    panel_mesh pm;
    pm.add({Vec3(0.0, 0.3, -0.1), Vec3(0.05, 0.3, -0.1), Vec3(0.05, 0.35, -0.12), Vec3(0.0, 0.35, -0.12)}, 0);
    const panel &q = pm.p[0];
    const double h = 0.5, W = 2.0;
    const int n = 30;
    double f = 0.0, s, e1 = 0.0, e2 = 0.0;
    for(int x = 0; x < 2; ++x)
        for(int a = 0; a < n; ++a)
            for(int b = 0; b < n; ++b)
                f += (x ? 1.0 : -1.0)*panel_images(q, Vec3(x ? 0.9 : -0.7, W*((a + 0.5)/n - 0.5), -h*(b + 0.5)/n), false, 1, 1, s, h, W)(0)*W*h/n/n;
    for(double x : {0.3, 1.0, 2.0})
        for(int pz : {1, -1})
        {
            const Vec3 X(x, 0.4, -0.2), a = panel_images(q, X, false, 1, pz, s, h, 400.0), b = panel_images(q, X, false, 1, pz, s, h);
            const Vec3 c = panel_images(q, X, false, 1, pz, s, 0.0, 400.0), d = panel_images(q, X, false, 1, pz, s);
            e1 = std::max(e1, (a - b).norm()/b.norm());
            e2 = std::max(e2, (c - d).norm()/d.norm());
        }
    std::snprintf(t, sizeof(t), "  flux out of a length of the duct %.6f (panel, image in y = 0 and both in z = 0: -8 pi A = %.6f); walls 400 m apart against none: %.1e over the bed, %.1e deep",
                  f, -8.0*M_PI*q.area, e1, e2);
    check(std::fabs(f/(-8.0*M_PI*q.area) - 1.0) < 1e-5 && e1 < 1e-3 && e2 < 1e-3, t);
}

static void test_resistance_depth()
{
    // Dawson and Michell over a bed and between walls: the deep limit, Tuck's shallow-water sinkage, dense = iterative
    const double L = 3.0, g = 9.81, rho = 1000.0, B = 0.3, D = 0.1;
    panel_mesh m;
    m.append(panel_mesh::wigley(L, B, D, 30, 5), 0, 1.0, 0.0, Vec3::Zero());
    resistance_options o;
    o.rho = rho; o.g = g; o.verbose = false; o.fs_per_wave = 8; o.fs_points = 3; o.fs_growth = 1.1;
    auto run = [&](double U, double h, double W, int solver, bool michell = false)
    {
        resistance_options r = o;
        r.U = {U}; r.depth = h; r.tank = W; r.solver = solver; r.michell = michell;
        return ship_resistance(m, r)[0];
    };
    char t[400];
    const resistance_result d = run(1.4, 0.0, 0.0, 0, true), d1 = run(1.4, 100.0, 0.0, 0, true), d2 = run(1.4, 0.0, 200.0, 0);
    const double e1 = std::max({std::fabs(d1.dawson_p/d.dawson_p - 1.0), std::fabs(d1.sinkage/d.sinkage - 1.0), std::fabs(d1.michell/d.michell - 1.0)});
    std::snprintf(t, sizeof(t), "resistance: 100 m deep = deep water within %.1e (Dawson, sinkage, Michell / Sretenskii)", e1);
    check(e1 < 1e-4, t);
    // between walls the grid reaches them: the open water's of the same width
    resistance_options ow = o;
    ow.U = {1.4}; ow.michell = false; ow.solver = 0; ow.fs_width = 100.0/L;
    const resistance_result dw = ship_resistance(m, ow)[0];
    const double e2 = std::max(std::fabs(d2.dawson_p/dw.dawson_p - 1.0), std::fabs(d2.sinkage/dw.sinkage - 1.0));
    std::snprintf(t, sizeof(t), "  walls 200 m apart against open water on the same grid: %.1e", e2);
    check(e2 < 2e-2, t);
    // Tuck (1966): slender ship in shallow water, phi_x = U/(2 pi h beta) PV int S'(xi)/(x - xi) dxi, sinkage from the pressure on the
    // waterplane; S = S0 (1 - s^2), b = B (1 - s^2), s = 2 x/L: phi_x = -2 U S0/(pi h beta L) (2 + s ln((1 - s)/(1 + s)))
    const double U = 0.8, h = 0.15, S0 = 2.0/3.0*B*D, beta = std::sqrt(1.0 - U*U/(g*h));
    double num = 0.0, den = 0.0;
    const int n = 4000;
    for(int i = 0; i < n; ++i)
    {
        const double s = -1.0 + 2.0*(i + 0.5)/n, b = 1.0 - s*s;
        num += b*2.0*U*S0/(M_PI*h*beta*L)*(2.0 + s*std::log((1.0 - s)/(1.0 + s)));
        den += b;
    }
    const double tuck = U/g*num/den, sk = -run(U, h, 0.0, 0).sinkage, dk = -run(U, 0.0, 0.0, 0).sinkage;
    std::snprintf(t, sizeof(t), "  Wigley hull, draught 0.1 m, 0.8 m/s in 0.15 m of water: sinkage %.2f mm, Tuck's slender-ship theory %.2f mm (deep water %.2f mm)", 1e3*sk, 1e3*tuck, 1e3*dk);
    check(std::fabs(sk/tuck - 1.0) < 0.12 && dk < 0.5*sk, t);
    const resistance_result a = run(1.0, 0.2, 3.0, 0), b = run(1.0, 0.2, 3.0, 1), c = run(1.0, 0.2, 0.0, 0);
    const double e3 = std::max(std::fabs(b.dawson_p/a.dawson_p - 1.0), std::fabs(b.sinkage/a.sinkage - 1.0));
    std::snprintf(t, sizeof(t), "  0.2 m deep, 1 m/s: H-matrix and GMRES = dense LU within %.1e in a tank 3 m wide; sinkage %.2f mm there, %.2f mm without walls", e3, -1e3*a.sinkage, -1e3*c.sinkage);
    check(e3 < 1e-3 && -a.sinkage > -1.05*c.sinkage, t);
    int refused = 0;
    auto expect = [&](const std::function<void()> &f, const char *word) {try {f();} catch(const std::exception &e) {if(std::string(e.what()).find(word) != std::string::npos) ++refused;}};
    expect([&]() {run(1.0, 0.09, 0.0, 0);}, "sea bed");
    expect([&]() {run(1.0, 0.0, 0.29, 0);}, "wider than the tank");
    expect([&]() {run(1.45, 0.2, 0.0, 0);}, "below (g depth)");
    expect([&]() {run(1.0, 0.0, 3.0, 0, true);}, "walls of a tank");
    check(refused == 4, fmt("  refused: hull on the bed, wider than the tank, a speed above (g h)^(1/2), Michell in a tank (%.0f of 4)", refused));
    // the steady wave as a base flow over the bed: no flow through hull and bed; the seakeeping with it
    {
        resistance_options r = o;
        r.michell = false; r.depth = 0.3;
        dawson_solver w(m, r);
        resistance_result x;
        x.L = L; x.S = waterline(m).S; x.U = 1.0;
        w.solve(x.U, x);
        w.wave_field();
        double vn = 0.0, vm = 0.0, vb = 0.0;
        size_t i = 0;
        for(const panel &q : m.p)
            if(q.c(1) > 0.0)
            {
                vn = std::max(vn, std::fabs(w.hull_wave[i].dot(q.n)));
                vm = std::max(vm, w.hull_wave[i].norm());
                ++i;
            }
        for(double y : {0.0, 0.2, 0.9}) for(double z : {-1.0, 0.4, 1.6}) vb = std::max(vb, std::fabs(w.wave_velocity(Vec3(z, y, -0.3))(2)));
        std::snprintf(t, sizeof(t), "  the steady wave in 0.3 m, 1 m/s: velocity on the hull up to %.3f m/s, through the hull %.1e, through the bed %.1e", vm, vn, vb);
        check(vn < 1e-8 && vb < 1e-8 && vm > 1e-3, t);
    }
    seakeeping_options so;
    so.cog = Vec3(0.0, 0.0, 0.0);
    so.inertia = rho*m.hydrostatics(0).volume*Vec3(0.01, 0.5625, 0.5625).asDiagonal().toDenseMatrix();
    so.free = {2, 4};
    so.U = 1.2;
    auto sea = [&](double depth, bool surface)
    {
        rankine_options r;
        r.rho = rho; r.g = g; r.depth = depth; r.verbose = false; r.fs_per_wave = 5; r.fs_growth = 1.2; r.fs_dx_max = 0.06;
        r.steady_wave = so.U; r.sw_fs_per_wave = 8; r.steady_surface = surface;
        const double k = 2.0*M_PI/(1.2*L);
        so.w0 = {std::sqrt(g*k*(depth > 0.0 ? std::tanh(k*depth) : 1.0))};
        rankine_seakeeping s(m, r);
        return s.solve(so)[0];
    };
    const seakeeping_result p = sea(-1.0, false), p1 = sea(50.0, false), p2 = sea(0.3, false), p3 = sea(-1.0, true), p4 = sea(50.0, true);
    const double e4 = (p1.xi - p.xi).norm()/p.xi.norm(), e5 = (p4.xi - p3.xi).norm()/p3.xi.norm();
    std::snprintf(t, sizeof(t), "  seakeeping about it (steady_wave): 50 m = deep water within %.1e, with steady_surface %.1e; pitch in 0.3 m %.4f, deep %.4f", e4, e5, std::abs(p2.xi(4)), std::abs(p.xi(4)));
    check(e4 < 1e-3 && e5 < 1e-3 && std::isfinite(std::abs(p2.xi(4))) && std::abs(p2.xi(4)) < std::abs(p.xi(4)), t);
}

static void test_rankine_tank()
{
    // a tank narrower than the wave: only the plane wave goes along it, so the energy a motion radiates is that of the force
    // the head and the following wave exert (Haskind): B_jj = (|X_j(0)|^2 + |X_j(pi)|^2)/(4 rho g c_g W)
    // (48 x 8 and 80 x 12 panels, free surface 0.0125 L: surge 5, 5 %, heave 3.5, 2.3 %, pitch 0.5, 0.2 % apart)
    const double L = 3.0, g = 9.81, rho = 1000.0, h = 0.4, W = 2.0;
    panel_mesh m;
    m.append(panel_mesh::wigley(L, 0.3, 0.1875, 24, 5, 0.2), 0, 1.0, 0.0, Vec3::Zero());
    const double k = 2.0*M_PI/(1.1*L), w0 = std::sqrt(g*k*std::tanh(k*h)), cg = 0.5*w0/k*(1.0 + 2.0*k*h/std::sinh(2.0*k*h));
    rankine_options ro;
    ro.rho = rho; ro.g = g; ro.depth = h; ro.tank = W; ro.verbose = false; ro.fs_up = ro.fs_down = 0.3; ro.fs_dx_max = 0.025;
    seakeeping_options so;
    so.cog = Vec3(0.0, 0.0, -0.04);
    so.inertia = rho*m.hydrostatics(0).volume*Vec3(0.01, 0.5625, 0.5625).asDiagonal().toDenseMatrix();
    so.free = {2, 4};
    so.w0 = {w0};
    char t[400];
    rankine_seakeeping rs(m, ro);
    const seakeeping_result a = rs.solve(so)[0];
    so.beta = 0.0;
    const seakeeping_result b = rs.solve(so)[0];
    so.beta = M_PI;
    const double f = 1.0/(4.0*rho*g*cg*W);
    const double b1 = f*(std::norm(a.X(0)) + std::norm(b.X(0))), b3 = f*(std::norm(a.X(2)) + std::norm(b.X(2))), b5 = f*(std::norm(a.X(4)) + std::norm(b.X(4)));
    std::snprintf(t, sizeof(t), "tank 2 m wide, 0.4 m deep, wave 3.3 m, U 0: B11 %.1f, B33 %.1f, B55 %.1f; from the exciting forces of the two plane waves %.1f, %.1f, %.1f",
                  a.B(0,0), a.B(2,2), a.B(4,4), b1, b3, b5);
    check(std::fabs(a.B(0,0)/b1 - 1.0) < 0.09 && std::fabs(a.B(2,2)/b3 - 1.0) < 0.06 && std::fabs(a.B(4,4)/b5 - 1.0) < 0.03 && std::isnan(a.raw) && std::isnan(a.raw_fixed), t);
    // near the cut-off of the third transverse mode in a wider tank (its wave along the tank 1.7 times the plane wave's): the motions
    // do not depend on the undamped length before the damping zones
    {
        const double W3 = 6.0*M_PI/(0.81*k);
        double v[2][2];
        for(int e = 0; e < 2; ++e)
        {
            rankine_options r = ro;
            r.tank = W3; r.fs_up = r.fs_down = e ? 0.9 : 0.3; r.fs_dx_max = 0.06; r.fs_per_wave = 10;
            rankine_seakeeping s(m, r);
            const seakeeping_result x = s.solve(so)[0];
            v[e][0] = std::abs(x.xi(2)); v[e][1] = std::abs(x.xi(4));
        }
        std::snprintf(t, sizeof(t), "  %.1f m wide, near a cut-off: heave %.4f, %.4f, pitch %.4f, %.4f with 0.3 and 0.9 lengths before the damping zones", W3, v[0][0], v[1][0], v[0][1], v[1][1]);
        check(std::fabs(v[0][0]/v[1][0] - 1.0) < 0.02 && std::fabs(v[0][1]/v[1][1] - 1.0) < 0.01, t);
    }
    // the drift force of the held hull: the reflected and transmitted waves' (Longuet-Higgins): R = rho g a^2/2 (1 + 2kh/sinh 2kh)/2 W (1 + |R|^2 - |T|^2);
    // with 1 = |R|^2 + |T|^2 it lies between 0 and the total reflection
    const double rmax = rho*g*0.5*(1.0 + 2.0*k*h/std::sinh(2.0*k*h))*W;
    std::snprintf(t, sizeof(t), "  the near field's added resistance of the held hull %.0f N/m2 (total reflection %.0f)", a.raw_near_fixed, rmax);
    check(a.raw_near_fixed > 0.0 && a.raw_near_fixed < rmax, t);
    // at speed: walls 24 m apart against open water on a wide grid
    so.U = 1.1; so.w0 = {w0};
    auto at = [&](double tank, double width)
    {
        rankine_options r = ro;
        r.tank = tank; r.fs_width = width; r.fs_growth = 1.1; r.fs_per_wave = 5; r.fs_dx_max = 0.05; r.fs_up = 0.3; r.fs_down = 0.8;
        rankine_seakeeping s(m, r);
        return s.solve(so)[0];
    };
    const seakeeping_result c = at(24.0, 0.6), d = at(0.0, 4.0), e = at(2.0, 0.6);
    const double e1 = (c.xi - d.xi).norm()/d.xi.norm(), e2 = (e.xi - d.xi).norm()/d.xi.norm();
    std::snprintf(t, sizeof(t), "  at 1.1 m/s walls 24 m apart against open water (grid to 12 m): motions %.1e, near field %.0f / %.0f; walls 2 m apart: motions %.1e", e1, c.raw_near, d.raw_near, e2);
    check(e1 < 0.01 && std::fabs(c.raw_near/d.raw_near - 1.0) < 0.02 && e2 > 3.0*e1, t);
    int refused = 0;
    auto expect = [&](const std::function<void()> &q, const char *word) {try {q();} catch(const std::exception &ex) {if(std::string(ex.what()).find(word) != std::string::npos) ++refused;}};
    expect([&]() {seakeeping_options s = so; s.beta = 2.5; rs.solve(s);}, "head or following");
    expect([&]() {rankine_options r = ro; r.tank = 0.29; rankine_seakeeping s(m, r);}, "wider than the tank");
    expect([&]() {rankine_options r = ro; r.control = 0.3; rankine_seakeeping s(m, r);}, "control surface");
    const std::string head = "rho 1000\ngravity 0 0 -9.81\ntime dt 1 end 0\nseakeeping w panel wigley 3 0.3 0.1875 12 3 a2 0.2 speeds 0.9 wavelengths 1.2 1.2 1 cog 0 0 -0.04 "
                             "gyration 0.3 0.75 0.75 free 3 5 fs_per_wave 5 fs_dx_max 0.09 quiet save coral_rankine_tank_test.dat ";
    expect([&]() {coral_case kc; kc.read_string(head + "method encounter tank 3\n", ".");}, "method rankine");
    expect([&]() {coral_case kc; kc.read_string(head + "method rankine tank 3 fs_width 1\n", ".");}, "no fs_width");
    std::string msg, l;
    try {coral_case kc; kc.read_string(head + "method rankine tank 3\n", ".");} catch(const std::exception &ex) {msg = ex.what();}
    bool said = false;
    {
        std::ifstream fi("coral_rankine_tank_test.dat");
        while(std::getline(fi, l)) said = said || (l[0] == '#' && l.find("tank 3 m") != std::string::npos);
    }
    std::remove("coral_rankine_tank_test.dat");
    std::snprintf(t, sizeof(t), "  keyword tank 3: the table says so (%d); refused: oblique waves, a hull wider than the tank, the control surface, method encounter, fs_width (%d of 5)%s", (int)said, refused, msg.c_str());
    check(said && msg.empty() && refused == 5, t);
}

int main()
{
    test_special();
    test_bessel_n();
    test_rankine();
    test_finite_depth();
    test_mesh();
    test_hemisphere();
    test_lid();
    test_finite_depth_solver();
    test_keyword();
    test_warped_waterline();
    test_drift_fixed();
    test_drift_free();
    test_drift_rotation();
    test_drift_time();
    test_wamit_12d();
    test_drift_control();
    test_fs_damping();
    test_fs_damping_drift();
    test_rankine_pair();
    test_rankine_ships();
    test_rankine_ships_offset();
    test_rankine_near_roll();
    test_rankine_near_body();
    test_rankine_depth_waves();
    test_rankine_depth_zero_speed();
    test_rankine_damping_zones();
    test_rankine_depth_speed();
    test_rankine_depth_forms();
    test_panel_images();
    test_resistance_depth();
    test_rankine_tank();
    test_ships_roll_damping();
    test_rankine_m_panel();
    test_rankine_fs_points();
    test_waterline_warped();
    test_rankine_kochin_strip();
    test_rankine_kochin_strip_all();
    test_rankine_control();
    test_rankine_fs_wave();
    test_drift_side_by_side();
    test_qtf();
    test_symmetry_qtf2();
    test_sum_current();
    test_fs_far();
    test_qtf_storage();
    test_interaction();
    test_interaction_exact();
    test_qtf_band();
    test_interaction_dw();
    test_db_placed();
    test_resistance();
    test_hull_pressure();
    test_seakeeping();
    test_seakeeping_roll_damping();
    test_seakeeping_reference_point();
    test_rankine_seakeeping();
    test_rankine_iterative();
    test_solver_iterative();
    test_rankine_fade();
    test_rankine_threads();
    test_sections();
    test_flex_modes();
    test_flex_geometric();
    test_rankine_flex();
    test_rankine_steady_wave();
    test_rankine_fs_dawson();
    test_rankine_fs_phizz();
    test_fs_stream_weights();
    test_rankine_fs_cross();
    test_rankine_steady_surface();
    test_hull_cut();
    std::cout<<(nfail ? "FAILED: " : "all passed")<<(nfail ? std::to_string(nfail) : "")<<std::endl;
    return nfail ? 1 : 0;
}
