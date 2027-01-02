// REEF3D::CORAL unit test of propellers (coral/prop) and their sound through the input (coral/io/coral_input_prop, coral_sound):
// panel integrals against quadrature; the pressure on a Karman-Trefftz airfoil and the lift of a square wing (lifting-surface
// theory); in time a sudden start (Wagner's function) and a sinusoidal gust (Sears' function); the geometry and the grids of the
// INSEAN E779A propeller (coral_prop_e779a.txt), its thrust and torque against the open-water experiment; in time: uniform
// inflow stays steady, in a wake only harmonics of the blade number; Bernoulli's pressure in the field against Ffowcs Williams
// and Hawkings; wake files, continuity; a permeable surface: its values against direct ones, its sound against Bernoulli's pressure,
// the net source of the blades; as a load on a ship: the same as in a tunnel, left- and right-handed, reaction, restart; the input
// and its errors, the files of the sound, threads. A given cavity: its volume and sources, its sound against Bernoulli's pressure, as
// volumes and on a permeable surface, the forces against a thicker blade, as a load, its file and errors. A computed cavity: a section
// against the linear theory of partial cavities, its volume, pressure and forces; on the propeller in a wake field, its sound against
// Bernoulli's pressure; none on a smooth blade where the layer is laminar; as a load: gravity, left-handed, restart, errors. Broadband sound: the strips of the blades, the same in a tunnel, on a
// ship, turning, left-handed, below a free surface, in a long run; its files and their sums with the tones, errors of the input. The part of the
// disc that a given or a computed cavity sweeps, the sound of sheet cavitation from it against the formula by hand. The vortex from the tips: its
// circulation, its hump by hand, the total with the sheet, errors. Synthetic turbulence: the
// field against von Karman's spectrum, short gusts against Sears' function, a gust on the blades; as a load: against the same by hand, on a
// ship, left-handed, restart, twin screws; the sound between the tones, the files and their total with the strips, errors. Boundary layers: a flat
// plate, a stagnation point, separation (Howarth), a section against XFOIL and measured layers; on the propeller in steady flow, in time, under a
// cavity, with a trip; the sound of the trailing edges in the files, by hand, errors.
// Author: Ahmet Soydan
#include"coral/acoustic/coral_acoustic_broadband.h"
#include"coral/acoustic/coral_acoustic_kernel.h"
#include"coral/acoustic/coral_acoustic_spectrum.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_parallel.h"
#include"coral/io/coral_coupling.h"
#include"coral/io/coral_input.h"
#include"coral/io/coral_runner.h"
#include"coral/prop/coral_prop_bem.h"
#include"coral/prop/coral_prop_boundary.h"
#include"coral/prop/coral_prop_cavity.h"
#include"coral/prop/coral_prop_flow.h"
#include"coral/prop/coral_prop_geometry.h"
#include"coral/prop/coral_prop_inflow.h"
#include"coral/prop/coral_prop_load.h"
#include"coral/prop/coral_prop_permeable.h"
#include"coral/prop/coral_prop_turbulence.h"
#include"coral/prop/coral_prop_vapour.h"
#include<algorithm>
#include<array>
#include<cmath>
#include<complex>
#include<cstdio>
#include<fstream>
#include<functional>
#include<iostream>
#include<map>
#include<math.h>
#include<memory>
#include<set>
#include<sstream>
#include<stdexcept>
#include<string>
#include<utility>
#include<vector>

using namespace coral;
using cd = std::complex<double>;

static int nfail = 0;
static void check(bool ok, const std::string &what)
{
    std::cout<<(ok ? "  PASS  " : "  FAIL  ")<<what<<std::endl;
    if(!ok) ++nfail;
}
static std::string fmt(const char *f, double a, double b=0.0, double c=0.0, double d=0.0, double e=0.0)
{
    char s[300];
    std::snprintf(s, sizeof(s), f, a, b, c, d, e);
    return s;
}
static bool throws(const std::function<void()> &f, const std::string &word="")
{
    try {f();} catch(const std::exception &e) {return word.empty() || std::string(e.what()).find(word) != std::string::npos;}
    return false;
}
static const double deg = M_PI/180.0;
static Mat3 turn(double t) {Mat3 R; R<<1.0, 0.0, 0.0, 0.0, std::cos(t), std::sin(t), 0.0, -std::sin(t), std::cos(t); return R;}

static prop_geometry e779a()
{
    prop_geometry g;
    std::string msg;
    if(!g.read("coral_prop_e779a.txt", msg)) throw std::runtime_error(msg);
    return g;
}

// ---- the integrals of a panel

// dipoles over the four triangles, sources over the flat panel, by quadrature with many points: errors, that of the gradients
static Vec3 panel_errors(double twist)
{
    const Vec3 q[4] = {Vec3(0.0, 0.0, 0.0), Vec3(1.0, 0.1, twist), Vec3(1.2, 0.8, 0.0), Vec3(-0.1, 0.7, twist)}, mid(0.55, 0.42, 0.06);
    prop_panel p;
    p.set(q[0], q[1], q[2], q[3], &mid);
    double es = 0.0, ed = 0.0, eg = 0.0;
    for(const Vec3 &P : {Vec3(0.4, 0.3, 0.6), Vec3(-0.8, 1.1, -0.5), Vec3(2.5, 0.4, 0.3), Vec3(6.0, -20.0, 11.0)})
    {
        double s, d, sq = 0.0, dq = 0.0;
        p.potential(P, s, d);
        const int n = 200;
        for(int k = 0; k < 4; ++k)
        {
            const Vec3 a = q[k], b = q[(k + 1)%4], A = 0.5*(a - mid).cross(b - mid);
            const Vec3 af = a - p.n*p.n.dot(a - p.m), bf = b - p.n*p.n.dot(b - p.m), cf = mid - p.n*p.n.dot(mid - p.m);
            const double Sf = 0.5*(af - cf).cross(bf - cf).dot(p.n);
            for(int i = 0; i < n; ++i)
                for(int j = 0; j < 2*(n - i) - 1; ++j)
                {
                    // centres of n^2 equal triangles
                    const double u = (i + (j%2 ? 2.0/3.0 : 1.0/3.0))/n, v = (j/2 + (j%2 ? 2.0/3.0 : 1.0/3.0))/n;
                    const Vec3 x = P - (mid + u*(a - mid) + v*(b - mid)), y = P - (cf + u*(af - cf) + v*(bf - cf));
                    dq += A.dot(x)/std::pow(x.norm(), 3)/(n*n);
                    sq += Sf/y.norm()/(n*n);
                }
        }
        es = std::max(es, std::fabs(s/sq - 1.0));
        ed = std::max(ed, std::fabs(d - dq)/std::max(std::fabs(dq), 1e-3));
        Vec3 gs, gd;
        p.gradient(P, gs, gd);
        // the velocity of the dipoles is that of the vortex ring at the edge: the same for the flat and the bent panel
        Vec3 ns, nd;
        for(int i = 0; i < 3; ++i)
        {
            const double h = 1e-5;
            double s1, d1, s2, d2;
            p.potential(P + h*Vec3::Unit(i), s1, d1);
            p.potential(P - h*Vec3::Unit(i), s2, d2);
            ns(i) = (s1 - s2)/(2*h);
            nd(i) = (d1 - d2)/(2*h);
        }
        if(P.norm() < 5.0) eg = std::max({eg, (gs - ns).norm()/ns.norm(), (gd - nd).norm()/nd.norm()});
    }
    return {es, ed, eg};
}

static void test_panel()
{
    std::cout<<"panel integrals"<<std::endl;
    // corners in a plane, the panel's point 0.06 above it; then a twisted panel
    const Vec3 a = panel_errors(0.0), b = panel_errors(0.1);
    check(a(0) < 1e-4 && a(1) < 1e-4 && a(2) < 1e-6, fmt("point above the flat panel: source %.1e, dipole %.1e, gradients %.1e", a(0), a(1), a(2)));
    check(b(0) < 0.01 && b(1) < 1e-4, fmt("twisted by 0.1: source %.1e, dipole %.1e", b(0), b(1)));
    // at its own point: from outside, the solid angle 2 pi
    const Vec3 q[4] = {Vec3(0.0, 0.0, 0.0), Vec3(1.0, 0.1, 0.0), Vec3(1.2, 0.8, 0.0), Vec3(-0.1, 0.7, 0.0)}, mid(0.55, 0.42, 1e-4);
    prop_panel p;
    p.set(q[0], q[1], q[2], q[3], &mid);
    double s0, s1, d;
    p.potential(p.c, s0, d, true);
    p.potential(p.c + 1e-9*p.n, s1, d);
    check(std::fabs(s0/s1 - 1.0) < 1e-6, fmt("source at its own point %.8f, just above it %.8f", s0, s1));
    // the core: nothing changes 4 of its radii from the edge, at the edge the velocity goes to 0
    prop_panel v;
    v.set(Vec3(0.0, 0.0, 0.0), Vec3(1.0, 0.0, 0.0), Vec3(1.0, 1.0, 0.0), Vec3(0.0, 1.0, 0.0));
    Vec3 gs, g0, g1, g2;
    v.gradient(Vec3(0.5, -0.4, 0.0), gs, g0);
    v.gradient(Vec3(0.5, -0.4, 0.0), gs, g1, 0.1);
    v.gradient(Vec3(0.5, -1e-4, 0.0), gs, g2, 0.1);
    check((g1 - g0).norm() < 1e-6*g0.norm() && g2.norm() < 0.02*2.0/0.1 + 2.0*8.0, fmt("core of the edges: %.1e of the velocity 4 radii away, at the edge %.2f (without core %.0f)", (g1 - g0).norm()/g0.norm(), g2.norm(), 2.0/1e-4));
}

// ---- two-dimensional sections as a long wing of three strips

struct wing
{
    prop_bem b;
    int nc = 0;
    double span = 0.0;
    // z of the section over x = (1 - cos t)/2, t from -pi (lower trailing edge) to pi
    void make(int n, double L, const std::function<Vec3(double)> &section, const std::vector<double> &rows, bool unsteady)
    {
        nc = n;
        span = L;
        prop_grid g(2*nc, 3);
        g.m.resize(g.panels());
        for(int j = 0; j <= 3; ++j)
            for(int i = 0; i <= 2*nc; ++i)
            {
                g.at(i, j) = section(-M_PI + M_PI*i/nc) + Vec3(0.0, (j - 1.5)*L, 0.0);
                if(j < 3 && i < 2*nc) g.m[i*3 + j] = section(-M_PI + M_PI*(i + 0.5)/nc) + Vec3(0.0, (j - 1)*L, 0.0);
            }
        b.set_body(g, {}, 1, unsteady);
        prop_wake w;
        const int nr = (int)rows.size() - 1;
        w.near = prop_grid(nr, 3);
        w.far = prop_grid(3, 3);
        for(int j = 0; j <= 3; ++j)
        {
            for(int i = 0; i <= nr; ++i) w.near.at(i, j) = g.at(0, j) + Vec3(rows[i], 0.0, 0.0);
            for(int i = 0; i <= 3; ++i) w.far.at(i, j) = w.near.at(nr, j) + Vec3(i ? 100.0*std::pow(4.0, i) : 0.0, 0.0, 0.0);
        }
        b.set_wake(w, unsteady);
    }
    Vec3 force() const
    {
        Vec3 F = Vec3::Zero();
        for(int i = 0; i < 2*nc; ++i) F -= b.pressure(3*i + 1, 0)*b.panel()[3*i + 1].a/span;
        return F;
    }
};

// Karman-Trefftz airfoil, trailing edge 10 degrees, thick and cambered: exact velocities
static void test_airfoil()
{
    std::cout<<"steady wings"<<std::endl;
    const cd mu(-0.08, 0.05);
    const double R = std::abs(cd(1.0, 0.0) - mu), be = std::asin(mu.imag()/R), al = 5.0*deg, n = 2.0 - 10.0/180.0;
    auto Z = [&](cd s) {const cd a = std::pow(1.0 + 1.0/s, n), b = std::pow(1.0 - 1.0/s, n); return n*(a + b)/(a - b);};
    auto dZ = [&](cd s) {const cd a = std::pow(1.0 + 1.0/s, n), b = std::pow(1.0 - 1.0/s, n); return 4.0*n*n/(s*s - 1.0)*a*b/((a - b)*(a - b));};
    auto speed = [&](double th)
    {
        const cd s = mu + std::polar(R, th);
        const double G = 4.0*M_PI*R*std::sin(al + be);
        return std::abs((std::polar(1.0, -al) - std::polar(1.0, al)*R*R/((s - mu)*(s - mu)) + cd(0.0, G/(2.0*M_PI))/(s - mu))/dZ(s));
    };
    double xle = 1e9, tle = 0.0;
    for(int i = 1; i < 20000; ++i) {const double t = 2.0*M_PI*i/20000, x = Z(mu + std::polar(R, t)).real(); if(x < xle) {xle = x; tle = t;}}
    const double c = n - xle;
    auto theta = [&](double x, bool up)
    {
        double a = up ? -be + 1e-9 : tle, d = up ? tle : 2.0*M_PI - be - 1e-9;
        for(int k = 0; k < 80; ++k) {const double m = 0.5*(a + d), xm = Z(mu + std::polar(R, m)).real(); if(up ? xm > x : xm < x) a = m; else d = m;}
        return 0.5*(a + d);
    };
    const double exact = 8.0*M_PI*R/c*std::sin(al + be);
    double e[2], ep = 0.0;
    for(int k = 0; k < 2; ++k)
    {
        const int nc = k ? 40 : 20;
        wing w;
        w.make(nc, 1000.0, [&](double t)
        {
            if(std::fabs(t) > M_PI - 1e-9) return Vec3(n, 0.0, 0.0);
            const cd z = Z(mu + std::polar(R, std::fabs(t) < 1e-9 ? tle : theta(xle + 0.5*c*(1.0 - std::cos(t)), t > 0.0)));
            return Vec3(z.real(), 0.0, z.imag());
        }, {0.0, 1.0, 10.0, 100.0}, false);
        const double res = w.b.steady(std::vector<Vec3>(w.b.panels(), Vec3(std::cos(al), 0.0, std::sin(al))));
        const Vec3 F = w.force();
        e[k] = (F(2)*std::cos(al) - F(0)*std::sin(al))/(0.5*c)/exact - 1.0;
        if(k == 0) continue;
        for(int i = 0; i < 2*nc; ++i)
        {
            const double q = speed(theta(w.b.panel()[3*i + 1].c(0), i >= nc));
            ep += std::fabs(2.0*w.b.pressure(3*i + 1, 0) - 1.0 + q*q)/(2*nc);
        }
        check(res < 1e-10, fmt("equal pressures at the trailing edge: %.1e in %.0f Newton steps", res, w.b.newton_steps()));
    }
    check(std::fabs(e[1]) < 0.006 && std::fabs(e[1]) < 0.5*std::fabs(e[0]), fmt("Karman-Trefftz airfoil: lift %+.2f %%, with 20 panels per side %+.2f %%", 100*e[1], 100*e[0]));
    check(ep < 0.02, fmt("its pressure coefficient, mean error %.4f", ep));

    // square wing, 1 % thick: lift slope 1.4602 of lifting-surface theory
    double cl[2], cg[2];
    for(int k = 0; k < 2; ++k)
    {
        const int nc = 24, ns = k ? 18 : 10;
        auto y = [&](double j) {return -std::cos(M_PI*j/ns);};
        auto point = [&](double t, int j)
        {
            const double x = 0.5*(1.0 - std::cos(t)), h = j == 0 || j == ns || std::fabs(t) > M_PI - 1e-9 ? 0.0 : 0.1*(0.2969*std::sqrt(x) - 0.126*x - 0.3516*x*x + 0.2843*x*x*x - 0.1036*x*x*x*x);
            return Vec3(2.0*x - 1.0, y(j), t < 0.0 ? -h : h);
        };
        prop_grid g(2*nc, ns);
        g.m.assign(g.panels(), Vec3::Zero());
        for(int i = 0; i <= 2*nc; ++i)
            for(int j = 0; j <= ns; ++j)
            {
                g.at(i, j) = point(-M_PI + M_PI*i/nc, j);
                if(i == 2*nc) continue;
                const Vec3 p = point(-M_PI + M_PI*(i + 0.5)/nc, j);
                auto w = [&](int m) {return (y(m + 0.5) - y(m))/(y(m + 1) - y(m));};
                if(j < ns) g.m[i*ns + j] += (1.0 - w(j))*p;
                if(j > 0) g.m[i*ns + j - 1] += w(j - 1)*p;
            }
        prop_bem b;
        b.set_body(g, {}, 1, false);
        prop_wake w;
        w.near = prop_grid(30, ns);
        for(int i = 0; i <= 30; ++i) for(int j = 0; j <= ns; ++j) w.near.at(i, j) = g.at(0, j) + Vec3(0.1*i*(1.0 + 0.05*i*i), 0.0, 0.0);
        b.set_wake(w, false);
        const double a = 2.0*deg;
        b.steady(std::vector<Vec3>(b.panels(), Vec3(std::cos(a), 0.0, std::sin(a))));
        double L = 0.0;
        for(int i = 0; i < b.panels(); ++i) L -= b.pressure(i, 0)*b.panel()[i].a(2);
        cg[k] = 0.0;
        for(int j = 0; j < ns; ++j) cg[k] += b.jump()(j, 0)*(y(j + 1) - y(j))/2.0/a;
        cl[k] = L/2.0/a;
    }
    check(std::fabs(cg[1]/1.4602 - 1.0) < 0.012, fmt("square wing, lift slope by the circulation %.4f, with 10 strips %.4f (1.4602)", cg[1], cg[0]));
    check(std::fabs(cl[1]/cg[1] - 1.0) < 0.11, fmt("by the pressures %.4f", cl[1]));
}

// ---- in time

static Vec3 naca(double t, double tc)
{
    const double x = 0.5*(1.0 - std::cos(t)), h = std::fabs(t) > M_PI - 1e-9 ? 0.0 : 5.0*tc*(0.2969*std::sqrt(x) - 0.126*x - 0.3516*x*x + 0.2843*x*x*x - 0.1036*x*x*x*x);
    return Vec3(x, 0.0, t < 0.0 ? -h : h);
}

static cd theodorsen(double k) {const cd H0(::j0(k), -::y0(k)), H1(::j1(k), -::y1(k)); return H1/(H1 + cd(0.0, 1.0)*H0);}

// 2/pi int F(k) sin(ks)/k dk, F the real part of Theodorsen's function
static double wagner(double s)
{
    double q = 0.0;
    const int n = 30000;
    for(int i = 0; i < n; ++i)
    {
        const double u = (i + 0.5)/n, k = 60.0*u*u*u;
        q += (theodorsen(k).real() - 0.5)*std::sin(k*s)/k*180.0*u*u/n;
    }
    return 0.5 + 2.0/M_PI*q;
}

static void test_time()
{
    std::cout<<"wings in time"<<std::endl;
    const int nc = 20;
    auto rows = [](int n, double d) {std::vector<double> r; for(int i = 0; i <= n; ++i) r.push_back(i*d); return r;};
    {
        const double d = 0.05, a = 2.0*deg;
        wing w;
        w.make(nc, 400.0, [](double t) {return naca(t, 0.01);}, rows(125, d), true);
        const std::vector<std::vector<Vec3>> V(1, std::vector<Vec3>(w.b.panels(), Vec3(std::cos(a), 0.0, std::sin(a))));
        w.b.steady(V[0]);
        const double L0 = w.force()(2);
        w.b.start(d, 1, true);
        double e = 0.0, l2 = 0.0;
        for(int i = 1; i <= 120; ++i)
        {
            w.b.step(V);
            if(i%10) continue;
            const double L = w.force()(2)/L0;
            e = std::max(e, std::fabs(L - wagner(2.0*i*d)));
            if(i == 20) l2 = L;
        }
        check(e < 0.01, fmt("sudden start: lift over the steady one after 1 chord %.4f (Wagner %.4f), largest difference %.4f", l2, wagner(2.0), e));
    }
    double es = 0.0;
    std::string s;
    for(double k : {0.2, 1.0})
    {
        const double om = 2.0*k, T = 2.0*M_PI/om, w0 = 0.01;
        const int m = (int)std::lround(T/0.08);
        const double d = T/m;
        wing w;
        w.make(nc, 400.0, [](double t) {return naca(t, 0.01);}, rows(std::max(2*m, 80), d), true);
        const int N = w.b.panels();
        w.b.steady(std::vector<Vec3>(N, Vec3::UnitX()));
        w.b.start(d, m, true);
        const int cyc = std::max(3, (int)std::ceil(16.0/T));
        cd S = 0.0;
        for(int i = 1; i <= cyc*m; ++i)
        {
            std::vector<Vec3> V(N);
            for(int q = 0; q < N; ++q) V[q] = Vec3(1.0, 0.0, w0*std::cos(om*(i*d - w.b.panel()[q].c(0) + 0.5)));
            w.b.step({V});
            if(i > (cyc - 1)*m) S += 2.0/m*2.0*w.force()(2)*std::polar(1.0, -om*i*d)/(2.0*M_PI*w0);
        }
        const cd J(::j0(k), -::j1(k)), E = J*theodorsen(k) + cd(0.0, ::j1(k));
        es = std::max(es, std::abs(S - E));
        s += fmt(" k %.1f: %.3f %.0f deg (%.3f %.0f)", k, std::abs(S), std::arg(S)/deg, std::abs(E), std::arg(E)/deg);
    }
    check(es < 0.045, "sinusoidal gust, lift over 2 pi w0 (Sears):" + s);
}

// ---- equal pressure at the trailing edge itself (set_edge, kutta_edge)

static void test_trailing_edge()
{
    std::cout<<"equal pressure at the trailing edge itself"<<std::endl;
    // Karman-Trefftz sections: centre of the circle, angle of the edge, of the flow. Error of the circulation with 20 panels per side, and with 40
    bool ok = true;
    std::string s;
    double off = 0.0, worst = 0.0;
    int steps = 0;
    std::string law;
    for(const std::vector<double> &q : std::vector<std::vector<double>>{{-0.08, 0.05, 10.0, 5.0}, {-0.08, 0.05, 25.0, 5.0}, {-0.05, 0.1, 10.0, 0.0}})
    {
        const cd mu(q[0], q[1]);
        const double R = std::abs(cd(1.0, 0.0) - mu), be = std::asin(mu.imag()/R), al = q[3]*deg, n = 2.0 - q[2]/180.0, exact = 4.0*M_PI*R*std::sin(al + be);
        auto Z = [&](cd p) {const cd a = std::pow(1.0 + 1.0/p, n), b = std::pow(1.0 - 1.0/p, n); return n*(a + b)/(a - b);};
        double xle = 1e9, tle = 0.0;
        for(int i = 1; i < 20000; ++i) {const double t = 2.0*M_PI*i/20000, x = Z(mu + std::polar(R, t)).real(); if(x < xle) {xle = x; tle = t;}}
        auto circle = [&](double t)                             // the angle on the circle
        {
            const double x = xle + 0.5*(n - xle)*(1.0 - std::cos(t));
            double a = t > 0.0 ? -be + 1e-9 : tle, d = t > 0.0 ? tle : 2.0*M_PI - be - 1e-9;
            for(int k = 0; k < 80; ++k) {const double m = 0.5*(a + d), xm = Z(mu + std::polar(R, m)).real(); if(t > 0.0 ? xm > x : xm < x) a = m; else d = m;}
            return 0.5*(a + d);
        };
        auto section = [&](double t)
        {
            if(std::fabs(t) > M_PI - 1e-9) return Vec3(n, 0.0, 0.0);
            const cd z = Z(mu + std::polar(R, std::fabs(t) < 1e-9 ? tle : circle(t)));
            return Vec3(z.real(), 0.0, z.imag());
        };
        double e[2][2];
        for(int k = 0; k < 2; ++k)
        {
            wing w;
            w.make(k ? 40 : 20, 1000.0, section, {0.0, 1.0, 10.0, 100.0}, false);
            const std::vector<Vec3> V(w.b.panels(), Vec3(std::cos(al), 0.0, std::sin(al)));
            double res = w.b.steady(V);
            const double G = w.b.jump()(1, 0);
            steps = std::max(steps, w.b.newton_steps());
            w.b.set_edge(true);
            res = std::max(res, w.b.steady(V));
            steps = std::max(steps, w.b.newton_steps());
            ok = ok && res < 1e-10;
            e[k][0] = G/exact - 1.0;
            e[k][1] = w.b.jump()(1, 0)/exact - 1.0;
            w.b.set_edge(false);
            w.b.steady(V);
            off = std::max(off, std::fabs(w.b.jump()(1, 0)/G - 1.0));
        }
        // the weight of the panels before: the exact potential at the distances of the three panels next to the edge, its slope by quadratics as in prop_bem, with 320 panels.
        // Both sides at the mean distance: where they differ, the flow along a wedge has a difference of pressure of its own
        double dp[2] = {0.0, 0.0}, l[4] = {0.0};
        const int fine = 320;
        for(int k = 1; k < 4; ++k)
            for(int side = 0; side < 2; ++side) l[k] += 0.5*(section((side ? 1.0 : -1.0)*(M_PI - M_PI*(k - 0.5)/fine)) - Vec3(n, 0.0, 0.0)).norm();
        for(int side = 0; side < 2; ++side)
        {
            double phi[4];
            for(int k = 1; k < 4; ++k)
            {
                double a = 0.0, d = 0.5;
                auto on = [&](double q) {return side ? -be + q : 2.0*M_PI - be - q;};
                for(int m = 0; m < 80; ++m) {const double q = 0.5*(a + d); if(std::abs(Z(mu + std::polar(R, on(q))) - n) < l[k]) a = q; else d = q;}
                phi[k] = 2.0*R*std::cos(on(a) - al) - 2.0*R*std::sin(al + be)*on(a);
            }
            for(int k = 0; k < 2; ++k)
            {
                const double s1 = l[1], s2 = l[2], s3 = l[3], x = l[k + 1];
                const double v = phi[1]*(2.0*x - s2 - s3)/((s1 - s2)*(s1 - s3)) + phi[2]*(2.0*x - s1 - s3)/((s2 - s1)*(s2 - s3)) + phi[3]*(2.0*x - s1 - s2)/((s3 - s1)*(s3 - s2));
                dp[k] += (side ? -0.5 : 0.5)*v*v;
            }
        }
        wing w;
        w.make(fine, 100.0, section, {0.0, 1.0, 10.0, 100.0}, false);
        worst = std::max(worst, std::fabs(w.b.edge_law(1)/(dp[0]/dp[1]) - 1.0));
        law += fmt(" %.4f (%.4f)", w.b.edge_law(1), dp[0]/dp[1]);
        ok = ok && std::fabs(e[0][1]) < 0.7*std::fabs(e[0][0]) && std::fabs(e[1][1]) < 0.0065;
        s += fmt(" %+.2f (%+.2f), 40: %+.2f (%+.2f);", 100*e[0][1], 100*e[0][0], 100*e[1][1], 100*e[1][0]);
    }
    check(ok, "sections with known circulation, error [%] with 20 panels (at the centres of the last panels):" + s);
    check(steps < 7, fmt("at most %.0f Newton steps", steps));
    check(worst < 0.03, "weight of the panels before the last ones (in the exact flow):" + law);
    check(off < 1e-10, fmt("switched off again: the same as before, %.1e", off));

    // in time: a gust on a thin wing, its circulation (that of the pressures has an error of the nose, too): 2 pi b w0 (J0 - i J1) 2 i exp(-ik)/(pi k (H1 + i H0)), b half the chord,
    // H of the second kind: quasi-steady circulation and what the wake leaves of it (von Karman and Sears 1938)
    double es[2];
    for(int o = 0; o < 2; ++o)
    {
        const double k = 1.0, om = 2.0*k, T = 2.0*M_PI/om, w0 = 0.01;
        const int m = 80, cyc = 6;
        const double d = T/m;
        std::vector<double> rows;
        for(int i = 0; i <= 2*m; ++i) rows.push_back(i*d);
        wing w;
        w.make(12, 400.0, [](double t) {return naca(t, 0.01);}, rows, true);
        w.b.set_edge(o);
        const int N = w.b.panels();
        w.b.steady(std::vector<Vec3>(N, Vec3::UnitX()));
        w.b.start(d, m, true);
        cd S = 0.0;
        for(int i = 1; i <= cyc*m; ++i)
        {
            std::vector<Vec3> V(N);
            for(int q = 0; q < N; ++q) V[q] = Vec3(1.0, 0.0, w0*std::cos(om*(i*d - w.b.panel()[q].c(0) + 0.5)));
            w.b.step({V});
            if(i > (cyc - 1)*m) S += 2.0/m*w.b.jump()(1, 0)*std::polar(1.0, -om*i*d)/(M_PI*w0);
        }
        const cd H0(::j0(k), -::y0(k)), H1(::j1(k), -::y1(k)), i1(0.0, 1.0);
        es[o] = std::abs(S/(cd(::j0(k), -::j1(k))*2.0*i1*std::polar(1.0, -k)/(M_PI*k*(H1 + i1*H0))) - 1.0);
    }
    check(es[1] < es[0] && es[1] < 0.01, fmt("sinusoidal gust, 12 panels per side: circulation off by %.4f (%.4f) of the exact one", es[1], es[0]));

    // a propeller: with few panels nearer to the result with many
    const prop_geometry g = e779a();
    double kt[3];
    for(int o = 0; o < 3; ++o)
    {
        prop_settings q;
        q.nc = o == 2 ? 56 : 28; q.ns = 8; q.nh = 5;
        q.kutta_edge = o;
        propeller p(g, q);
        p.steady(0.88*11.79*g.D, 11.79);
        kt[o] = p.KT();
    }
    check(std::fabs(kt[1]/kt[2] - 1.0) < 0.7*std::fabs(kt[0]/kt[2] - 1.0), fmt("E779A at J 0.88: KT with 28 panels along the chord %.4f (%.4f), with 56 %.4f", kt[1], kt[0], kt[2]));
    prop_settings q;
    q.kutta_edge = true;
    q.vapour.emplace();
    std::ostringstream msg;
    auto read = [&](const std::string &t) {coral_case c; c.check_only = true; c.msg_out = &msg; c.m.msg = &msg; c.read_string(t, ".");};
    const std::string line = "propeller P body ground file coral_prop_e779a.txt hub 0 0 0 rps 10 speed 2 kutta_edge";
    check(throws([&] {propeller p(g, q, true);}, "kutta_edge") && throws([&] {read(line + " cavitation 50000\n");}, "kutta_edge") && !throws([&] {read(line + "\n");}), "with a cavity that follows from the pressure: an error");
    double v[2][3];
    std::string head;
    for(int o = 0; o < 2; ++o)
    {
        coral_case c;
        c.msg_out = &msg;
        c.m.msg = &msg;
        c.read_string(std::string("rho 1000\npropeller_open_water E file coral_prop_e779a.txt rps 11.79 nu 1.1099e-6 J 0.6 0.6 1 panels 12 8 5 save coral_prop_test_ow.dat") + (o ? " kutta_edge\n" : "\n"), ".");
        std::ifstream f("coral_prop_test_ow.dat");
        std::getline(f, head);
        ok = o ? head.find("kutta_edge") != std::string::npos : head.find("kutta_edge") == std::string::npos;
        std::string l;
        std::getline(f, l);
        f >> v[o][0] >> v[o][1] >> v[o][2];
        if(!ok) break;
    }
    std::remove("coral_prop_test_ow.dat");
    check(ok && v[1][1] != v[0][1] && std::fabs(v[1][1]/v[0][1] - 1.0) < 0.05, fmt("the word in the input: KT %.4f, without it %.4f", v[1][1], v[0][1]));
}

// ---- E779A

static double e779a_KT(double J) {return 0.53304 + J*(-0.19001 + J*(-0.76203 + J*(1.00701 + J*(-0.63301 + J*0.14061))));}
static double e779a_KQ(double J) {return 0.087171 + J*(-0.036009 + J*(-0.101168 + J*(0.156295 + J*(-0.113664 + J*0.028527))));}

static void test_geometry()
{
    std::cout<<"geometry"<<std::endl;
    const prop_geometry g = e779a();
    double e = 0.0;
    for(const prop_section &s : g.sec)
        for(size_t i = 0; i < g.xi.size(); ++i)
        {
            if(g.xi[i] > g.sharp) continue;
            const double t = std::acos(1.0 - 2.0*g.xi[i]);
            e = std::max({e, std::fabs(g.offset(s.r, t) - s.back[i]), std::fabs(g.offset(s.r, -t) - s.face[i])});
        }
    // at the leading edge back and face are one point
    check(e < 1e-9, fmt("offsets of the table met: %.1e m", e));
    check(std::fabs(g.section(0.35*g.D).pitch/g.D - 1.1) < 0.02 && std::fabs(g.area_ratio() - 0.66) < 0.02, fmt("P/D at 0.7 R %.3f, expanded area ratio %.3f", g.section(0.35*g.D).pitch/g.D, g.area_ratio()));
    // blade and hub closed: the areas add up to nothing along the shaft, and with all blades across it
    const prop_grid b = g.blade_grid(16, 10), h = g.hub_grid(b, 6, g.D);
    Vec3 A = Vec3::Zero();
    double V = 0.0, S = 0.0;
    for(const prop_grid *q : {&b, &h})
        for(int i = 0; i < q->ni; ++i)
            for(int j = 0; j < q->nj; ++j)
            {
                prop_panel p;
                p.set(q->at(i, j), q->at(i + 1, j), q->at(i + 1, j + 1), q->at(i, j + 1));
                for(int k = 0; k < g.blades; ++k) A += turn(2.0*M_PI*k/g.blades)*p.a;
                V += p.a.dot(p.c)*g.blades/3.0;
                S += p.S;
            }
    check(A.norm() < 1e-12*S && V > 0.0, fmt("surface closed (areas %.1e of the surface), volume %.3e m^3", A.norm()/S, V));

    auto bad = [&](const std::string &a, const std::string &b2, const std::string &word)
    {
        std::ifstream f("coral_prop_e779a.txt");
        std::stringstream s;
        s << f.rdbuf();
        std::string t = s.str();
        const size_t i = t.find(a);
        if(i == std::string::npos) return false;
        t.replace(i, a.size(), b2);
        {std::ofstream o("coral_prop_test_bad.txt"); o << t;}
        prop_geometry q;
        std::string msg;
        const bool ok = !q.read("coral_prop_test_bad.txt", msg) && msg.find(word) != std::string::npos;
        std::remove("coral_prop_test_bad.txt");
        return ok;
    };
    check(bad("blades 4", "blades x", "") && bad("rotation right", "rotatoin right", "rotatoin") && bad("stations 0 0.00625", "stations 0 0.5", "stations")
          && bad("diameter 0.22727\n", "", "diameter"), "errors in the file are found");
}

static void test_open_water()
{
    std::cout<<"E779A in uniform inflow"<<std::endl;
    const prop_geometry g = e779a();
    const double n = 11.79;
    prop_settings s;
    s.nc = 20; s.ns = 10; s.nh = 6; s.nu = 1.1099e-6;
    propeller p(g, s);
    double et = 0.0, eq = 0.0;
    std::string o;
    for(double J : {0.6, 0.8, 0.95})
    {
        p.steady(J*n*g.D, n);
        et = std::max(et, std::fabs(p.KT() - e779a_KT(J)));
        eq = std::max(eq, std::fabs(p.KQ() - e779a_KQ(J)));
        o += fmt(" J %.2f %.3f (%.3f) %.4f (%.4f)", J, p.KT(), e779a_KT(J), p.KQ(), e779a_KQ(J));
    }
    check(et < 0.018 && eq < 0.003, "KT and KQ (experiment):" + o);
    // the pitch of the wake: that of the inflow without alignment
    p.steady(0.4*n*g.D, n);
    const double k4 = p.KT(), pw = p.wake_pitch(s.ns/2);
    s.align = 0;
    propeller r(g, s);
    r.steady(0.4*n*g.D, n);
    check(std::fabs(r.wake_pitch(s.ns/2)/0.4 - 1.0) < 1e-9 && pw > 0.55 && r.KT() < 0.85*k4, fmt("J 0.4: pitch of the wake over D %.3f, KT %.3f; not aligned %.3f, %.3f", pw, k4, r.wake_pitch(s.ns/2), r.KT()));
    s.align = prop_settings().align;
    // a high load behind which the innermost strips of the wake follow the hub: with whole steps the alignment leaps there until a wake cuts a blade
    {
        std::ifstream f("coral_prop_e779a.txt");
        std::ofstream o("coral_prop_test_high.txt");
        for(std::string l; std::getline(f, l);)
        {
            std::istringstream q(l);
            std::string w, x, rest;
            double pitch;
            q >> w;
            if(w == "hub") l = "hub -0.6 0 -0.5 0.09 -0.4 0.12 -0.3 0.132 0.4 0.132 1 0.132 1.2 0.09 1.3 0";
            else if(w == "section") {q >> x >> pitch; std::getline(q, rest); l = "section " + x + fmt(" %.6g", 1.5*pitch) + rest;}
            o << l << "\n";
        }
        o.close();
        prop_geometry h;
        std::string msg;
        const bool ok = h.read("coral_prop_test_high.txt", msg);
        std::remove("coral_prop_test_high.txt");
        prop_settings t = s;
        t.nc = 20; t.ns = 12;
        // from the first guess, and from the wake of another load
        propeller a(h, t), b(h, t);
        a.steady(0.3*n*h.D, n);
        const int m = a.alignments();
        b.steady(0.6*n*h.D, n);
        b.steady(0.3*n*h.D, n);
        check(ok && m > t.align && std::fabs(a.KT()/b.KT() - 1.0) < 0.01 && a.KT() > 0.57 && a.KT() < 0.59, fmt("pitch x 1.5, J 0.3: KT %.4f after %.0f repetitions, from another wake %.4f", a.KT(), (double)m, b.KT()));
    }

    // in time in the same inflow nothing may change; sound at a point at rest: Bernoulli against FW-H
    s.steps = 60; s.revs = 2.0; s.far = 3.0;
    propeller u(g, s, true);
    const double Va = 0.88*n*g.D;
    u.start([&](const Vec3&) {return Vec3(Va, 0.0, 0.0);}, n);
    const double k0 = u.KT(), q0 = u.KQ();
    double e = 0.0;
    for(int i = 0; i < 20; ++i) {u.step(); e = std::max({e, std::fabs(u.KT() - k0), std::fabs(u.KQ() - q0)});}
    check(e < 1e-11, fmt("in time in uniform inflow KT and KQ stay: %.1e", e));

    p.steady(Va, n);
    const std::vector<prop_surface> S = p.surface();
    const std::vector<Vec3> X = {Vec3(0.0, 0.0, 1.0*g.D), Vec3(-0.5*g.D, 0.0, 0.75*g.D), Vec3(0.0, 0.0, 2.5*g.D)};
    const int N = 240;
    const double dt = 1.0/(n*N), om = 2.0*M_PI*n;
    fwh_kernel k(1.0e5, s.rho, dt);
    k.add_surface(fwh_surface::impermeable, (int)S.size());
    for(const Vec3 &x : X) k.add_observer(x);
    k.set_medium_velocity(Vec3(Va, 0.0, 0.0));
    std::vector<fwh_panel> q(S.size());
    for(int i = 0; i < N/2 + 20; ++i)
    {
        const Mat3 R = turn(om*i*dt);
        for(size_t j = 0; j < S.size(); ++j) {q[j].y = R*S[j].y; q[j].v = R*S[j].v; q[j].n = R*S[j].n; q[j].dS = S[j].dS; q[j].p = S[j].p;}
        k.step(i*dt, q);
    }
    double el = 0.0;
    o.clear();
    for(size_t x = 0; x < X.size(); ++x)
    {
        cd B = 0.0;
        const int m = 16;
        for(int i = 0; i < m; ++i)
        {
            const Mat3 R = turn(2.0*M_PI/g.blades*i/m);
            const Vec3 G = R*p.flow().gradient(R.transpose()*X[x]);
            B += -2.0/m*s.rho*(-om*Vec3(0.0, X[x](2), -X[x](1)).dot(G) + Va*G(0) + 0.5*G.squaredNorm())*std::polar(1.0, -2.0*M_PI*i/m);
        }
        double t0;
        const std::vector<double> c = k.complete_signal((int)x, t0);
        const sound_tone t = sound_tones(c, t0, dt, n*g.blades, 1)[1];
        const double l = 20.0*std::log10(t.amplitude()/std::abs(B));
        el = std::max({el, std::fabs(l), std::abs(cd(t.a, -t.b) - B)/std::abs(B)*8.0});
        o += fmt(" %.3f Pa %+.2f dB", std::abs(B), l);
    }
    check(el < 0.4, "blade-rate pressure at three points, Bernoulli's and the difference of FW-H:" + o);
}

// ---- a wake field

static void write_wake(const std::string &file, bool mirror=false)
{
    std::ofstream o(file);
    o.precision(12);
    o << "# r/R theta ux ur ut\n";
    for(double r : {0.2, 0.6, 1.0, 1.2})
        for(int k = 0; k < 24; ++k)
        {
            const double a = (mirror ? -1.0 : 1.0)*15.0*k*deg, d = std::remainder(a, 2.0*M_PI);
            o << r << " " << 15*k << " " << 1.0 - 0.3*std::exp(-d*d/0.4)*std::min(1.0, r/0.7) - 0.05*std::sin(a) << " " << 0.03*std::cos(a) << " " << (mirror ? -1.0 : 1.0)*0.06*std::sin(a) << "\n";
        }
}

static void test_inflow()
{
    std::cout<<"wake field"<<std::endl;
    write_wake("coral_prop_test_wake.txt");
    prop_inflow w;
    std::string msg;
    const bool ok = w.read("coral_prop_test_wake.txt", msg);
    auto u = [&](double r, double t) {return w.at(Vec3(0.0, r*std::sin(t), r*std::cos(t)), 1.0);};
    const Vec3 a = u(0.6, 30.0*deg);
    const double dd = std::remainder(30.0*deg, 2.0*M_PI);
    const double x6 = 1.0 - 0.3*std::exp(-dd*dd/0.4)*0.6/0.7 - 0.05*0.5;
    const double ur = 0.03*std::cos(30.0*deg), ut = 0.03;
    check(ok && std::fabs(a(0) - x6) < 1e-10 && std::fabs(a(1) - (0.5*ur + std::cos(30.0*deg)*ut)) < 1e-10 && std::fabs(a(2) - (std::cos(30.0*deg)*ur - 0.5*ut)) < 1e-10,
          "values of the file, their directions");
    const double h = 1e-5;
    double k1 = 0.0;
    for(double t : {0.0, 15.0*deg, 180.0*deg})
        k1 = std::max(k1, ((u(1.0, t + h) - 2.0*u(1.0, t) + u(1.0, t - h))/h - (u(1.0, t + 3*h) - 2.0*u(1.0, t + 2*h) + u(1.0, t + h))/h).norm());
    check(k1 < 1e-3 && (u(1.0, 0.0) - u(1.0, 2.0*M_PI)).norm() < 1e-12 && (u(1.0, -1e-9) - u(1.0, 1e-9)).norm() < 1e-7, "smooth in the angle, also over 0 degrees");
    // a parabola in r, met between the radii too; continuity by differences, also at the shaft and beyond the last radius
    {
        prop_inflow q;
        std::vector<double> t;
        std::vector<Vec3> x;
        const std::vector<double> rr = {0.2, 0.5, 0.9, 1.1};
        for(int k = 0; k < 24; ++k) t.push_back(15.0*k*deg);
        for(double r : rr) for(double c : t) x.emplace_back(0.7 + 0.2*r*r*std::cos(2.0*c) + 0.1*r*std::cos(c), 0.02*std::cos(c) - 0.1*r, -0.02*std::sin(c));
        q.set(rr, t, x, msg);
        double e = 0.0;
        for(double r : {0.05, 0.3, 0.6, 1.0}) for(double c : {0.4, 2.0})
            e = std::max(e, (q.at(Vec3(0.0, r*std::sin(c), r*std::cos(c)), 1.0) - Vec3(0.7 + 0.2*r*r*std::cos(2.0*c) + 0.1*r*std::cos(c), -0.1*r*std::sin(c), 0.02 - 0.1*r*std::cos(c))).norm());
        check(e < 1e-4, fmt("between the radii: %.1e", e));
        auto div = [&](const prop_inflow &f)
        {
            double m = 0.0;
            const double d = 1e-5;
            for(double px : {-2.0, -0.4, 0.0, 0.3}) for(double r : {0.02, 0.07, 0.33, 0.8, 1.5}) for(double c : {0.3, 1.9, 4.4})
            {
                const Vec3 p(px, r*std::sin(c), r*std::cos(c));
                double s = 0.0;
                for(int i = 0; i < 3; ++i) s += (f.at(p + d*Vec3::Unit(i), 1.0)(i) - f.at(p - d*Vec3::Unit(i), 1.0)(i))/(2.0*d);
                m = std::max(m, std::fabs(s));
            }
            return m;
        };
        prop_inflow f = w;
        f.free_of_divergence(false);
        const double d1 = std::max(div(w), div(q)), d0 = div(f);
        double far = 0.0, same = 0.0;
        for(double c : {0.3, 1.9, 4.4})
        {
            const Vec3 p(0.0, 0.7*std::sin(c), 0.7*std::cos(c));
            same = std::max(same, (w.at(p, 1.0) - f.at(p, 1.0)).norm());
            far = std::max(far, std::fabs(w.at(p + Vec3(-50.0, 0.0, 0.0), 1.0)(0) - f.at(p, 1.0)(0) - 2.0*w.divergence(p, 1.0)));
        }
        check(d1 < 1e-4 && d0 > 0.1 && same < 1e-14 && far < 1e-12, fmt("divergence %.1e, of the same field for all x %.2f; in the plane %.1e", d1, d0, same));
    }
    auto bad = [&](const std::string &t)
    {
        {std::ofstream o("coral_prop_test_bad.txt"); o << t;}
        prop_inflow q;
        const bool r = !q.read("coral_prop_test_bad.txt", msg);
        std::remove("coral_prop_test_bad.txt");
        return r;
    };
    const std::string g4 = "0.5 0 1 0 0\n0.5 90 1 0 0\n0.5 180 1 0 0\n0.5 270 1 0 0\n";
    check(!bad(g4) && bad(g4 + "0.5 360 1 0 0\n") && bad(g4 + "0.7 0 1 0 0\n") && bad("0.5 0 1 0\n") && bad("") && bad("0.5 0 1 0 0\n0.5 120 1 0 0\n0.5 200 1 0 0\n0.5 280 1 0 0\n"),
          "errors in the file are found");
}

// ---- a permeable surface

static void test_permeable()
{
    std::cout<<"a permeable surface"<<std::endl;
    const prop_geometry g = e779a();
    const double n = 11.79, R = 0.5*g.D, om = 2.0*M_PI*n, V0 = 0.6*n*g.D;
    prop_settings s;
    s.nc = 14; s.ns = 8; s.nh = 6; s.nu = 0.0; s.steps = 60; s.revs = 2.0; s.far = 6.0;
    prop_permeable_settings f;
    f.spacing = 0.14; f.core = 0.1;
    // uniform inflow: Bernoulli's pressure outside is that of the blades and of all quadrupoles
    {
        propeller p(g, s, true);
        p.start([&](const Vec3&) {return Vec3(V0, 0.0, 0.0);}, n);
        prop_permeable S(p, f);
        S.start(p);
        const std::vector<Vec3> X = {Vec3(0.0, 0.0, 2.0*R), Vec3(0.0, 3.0*R, 0.0), Vec3(-1.0*R, 0.0, 2.0*R), Vec3(0.0, 0.0, 5.0*R)};
        fwh_kernel k1(1.0e5, s.rho, p.dt()), k4(1.0e5, s.rho, p.dt());
        k1.add_surface(fwh_surface::impermeable, (int)p.surface().size());
        k4.add_surface(fwh_surface::permeable, S.panels());
        for(fwh_kernel *k : {&k1, &k4}) {for(const Vec3 &x : X) k->add_observer(x); k->set_medium_velocity(Vec3(V0, 0.0, 0.0));}
        auto put = [&](fwh_kernel &k, const std::vector<prop_surface> &x)
        {
            std::vector<fwh_panel> q(x.size());
            for(size_t i = 0; i < x.size(); ++i) {q[i].y = x[i].y; q[i].v = x[i].v; q[i].n = x[i].n; q[i].dS = x[i].dS; q[i].p = x[i].p; q[i].u = x[i].u;}
            k.step(p.time(), q);
        };
        std::vector<std::vector<double>> B(X.size());
        double eu = 0.0, mu = 0.0, ep = 0.0, mp = 0.0, flux = 0.0, all = 0.0;
        const int N = 38;
        for(int i = 0; i < N; ++i)
        {
            p.step();
            put(k1, p.surface());
            if(S.step(p)) put(k4, S.surface(p));
            for(size_t o = 0; o < X.size(); ++o)
            {
                const Vec3 u = p.velocity(X[o]);
                B[o].push_back(-s.rho*((Vec3(V0, 0.0, 0.0) - om*Vec3(0.0, X[o](2), -X[o](1))).dot(u) + 0.5*u.squaredNorm()));
            }
            if(i != 6) continue;
            const std::vector<prop_surface> &x = S.surface(p);
            for(size_t j = 0; j < x.size(); ++j)
            {
                flux += x[j].u.dot(x[j].n)*x[j].dS;
                all += std::fabs((x[j].u(0) - V0)*x[j].n(0) + x[j].u(1)*x[j].n(1) + x[j].u(2)*x[j].n(2))*x[j].dS;
                // the side ahead of the wake: there the core does nothing
                if(x[j].n(0) != 0.0 || x[j].y(0) > -0.3*R || j%7) continue;
                const Vec3 u = p.velocity(x[j].y);
                const double b = -s.rho*((Vec3(V0, 0.0, 0.0) - om*Vec3(0.0, x[j].y(2), -x[j].y(1))).dot(u) + 0.5*u.squaredNorm());
                eu = std::max(eu, (x[j].u - Vec3(V0, 0.0, 0.0) - u).norm()); mu = std::max(mu, u.norm());
                ep = std::max(ep, std::fabs(x[j].p - b)); mp = std::max(mp, std::fabs(b));
            }
        }
        check(eu < 1e-5*mu && ep < 1e-5*mp && std::fabs(flux) < 0.02*all, fmt("velocity and pressure against the panels directly: %.1e %.1e; net flux %.1e", eu/mu, ep/mp, flux/all));
        // Gauss' theorem with the position: three times the mean of the volumes that end at the caps
        const double Rt = g.tip_radius();
        double vol = 0.0, x0 = 1e9, x1 = -1e9;
        for(const prop_surface &x : S.surface(p)) {vol += x.y.dot(x.n)*x.dS; x0 = std::min(x0, x.y(0)); x1 = std::max(x1, x.y(0));}
        const double mean = M_PI*std::pow(f.radius*Rt, 2)*(0.5*(f.to*Rt + x1) - x0);
        check(x1 > 1.01*f.to*Rt && std::fabs(vol/(3.0*mean) - 1.0) < 1e-12, fmt("volume inside, mean over the caps at x/R 1 to %.2f: error %.1e", x1/Rt, vol/(3.0*mean) - 1.0));
        double e1 = 0.0, e4 = 0.0;
        const int m = s.steps/g.blades;
        for(size_t o = 0; o < X.size(); ++o)
        {
            auto tone = [&](const std::vector<double> &x, double t0)
            {
                cd a = 0.0;
                for(size_t i = x.size() - m; i < x.size(); ++i) a += 2.0/m*x[i]*std::polar(1.0, -om*g.blades*(t0 + (double)i*p.dt()));
                return a;
            };
            double t1, t4;
            const std::vector<double> x1 = k1.complete_signal((int)o, t1), x4 = k4.complete_signal((int)o, t4);
            const cd b = tone(B[o], p.dt());
            e1 = std::max(e1, std::abs(tone(x1, t1) - b)/std::abs(b));
            e4 = std::max(e4, std::abs(tone(x4, t4) - b)/std::abs(b));
        }
        check(e4 < 0.012 && e1 > 3.0*e4, fmt("its sound against Bernoulli's pressure at four points: %.4f; that of the blades alone %.4f", e4, e1));
        auto wrong = [&](double radius, double from, double to, int points, const std::string &word)
        {
            prop_permeable_settings q = f;
            q.radius = radius; q.from = from; q.to = to; q.points = points;
            return throws([&] {prop_permeable x(p, q);}, word);
        };
        check(wrong(1.05, -2.5, 1.0, 0, "inside") && wrong(1.4, -1.0, 1.0, 0, "inside") && wrong(1.4, -2.5, 0.5, 0, "inside") && wrong(1.4, -2.5, 1.0, 16, "points") && wrong(1.4, -2.5, 1.0, 30, "points"),
              "a surface through the propeller, points that do not fit the steps: errors");
    }
    // in a wake with flow towards the shaft in its peak: dphi/dt against differences at points that do not turn; the net source of the blades
    std::vector<double> t, rr = {0.2, 0.4, 0.6, 0.8, 1.0, 1.2};
    std::vector<Vec3> x;
    for(int k = 0; k < 36; ++k) t.push_back(10.0*k*deg);
    for(double r : rr) for(double c : t) {const double q = std::exp(-std::pow(2.0*std::sin(0.5*c)/0.6, 2))*std::min(1.0, r/0.5); x.emplace_back(0.95 - 0.3*q, -0.1*q, -0.08*std::sin(c)*q);}
    double net[2] = {0.0, 0.0};
    for(int free = 0; free < 2; ++free)
    {
        prop_inflow w;
        std::string msg;
        w.set(rr, t, x, msg);
        w.free_of_divergence(free == 1);
        propeller p(g, s, true);
        p.start([&](const Vec3 &X) {return Vec3(V0*w.at(X, R));}, n);
        cd a = 0.0;
        std::vector<Vec3> Y;
        std::vector<double> q[3];
        prop_permeable S(p, f);
        S.start(p);
        for(const prop_surface &y : S.surface(p)) if(Y.size() < 40 && y.n(0) == 0.0 && y.y(0) < -0.2*R && y.y(0) > -0.5*R) Y.push_back(y.y);
        double e = 0.0, m = 0.0, ev = 0.0, mv = 0.0;
        for(int i = 0; i < 30; ++i)
        {
            p.step();
            if(i >= 15) a += 2.0/15*p.flow().flux()*std::polar(1.0, -om*g.blades*p.time());
            const bool on = S.step(p);
            if(!free || i < 27) continue;
            q[i - 27].resize(Y.size());
            parallel_for((int)Y.size(), [&](int j) {q[i - 27][j] = p.potential(Y[j]);});
            if(i < 29 || !on) continue;
            size_t j = 0;
            for(const prop_surface &y : S.surface(p))
            {
                if(j == Y.size() || (y.y - Y[j]).norm() > 0.0) continue;
                const Vec3 u = p.velocity(y.y), W = V0*w.at(y.y, R);
                const double b = -s.rho*(W.dot(u) + 0.5*u.squaredNorm() + (1.5*q[2][j] - 2.0*q[1][j] + 0.5*q[0][j])/p.dt());
                e = std::max(e, std::fabs(y.p - b));
                m = std::max(m, std::fabs(b));
                ev = std::max(ev, (y.u - W - u).norm());
                mv = std::max(mv, u.norm());
                ++j;
            }
            check(j == Y.size() && e < 0.05*m && ev < 1e-5*mv, fmt("in the wake field, pressure at %.0f points against differences in time: %.3f, velocity %.1e", (double)j, e/m, ev/mv));
        }
        net[free] = std::abs(a)/(V0*M_PI*R*R);
    }
    check(net[0] > 1e-4 && net[1] < 0.02*net[0], fmt("net source of the blades at the blade rate over the flow through the disc: %.1e, with the same field for all x %.1e", net[1], net[0]));
    // steps shorter than the panels at the trailing edge: one part in the first row of the wake, for every strip
    double k[2];
    for(int i = 0; i < 2; ++i)
    {
        prop_settings c = s;
        c.nc = 10; c.ns = 6; c.nh = 4; c.revs = 1.0; c.far = 1.0; c.steps = i ? 480 : 60;
        propeller p(g, c, true);
        p.start([&](const Vec3&) {return Vec3(V0, 0.0, 0.0);}, n);
        p.step();
        k[i] = p.KT();
    }
    check(std::fabs(k[1]/k[0] - 1.0) < 0.01, fmt("60 and 480 steps per revolution with 10 panels along the chord: KT %.4f %.4f", k[0], k[1]));
}

// ---- as a load, through the input

static const double rps = 11.79, Va = 0.88*11.79*0.22727;
static std::string case_text(const std::string &body, double end, const std::string &more="", const std::string &wake="coral_prop_test_wake.txt", const std::string &geo="coral_prop_e779a.txt", double H2y=-1.0)
{
    std::ostringstream o;
    o.precision(15);
    o << "gravity 0 0 0\nrho 1000\ntime dt " << 1.0/(rps*20) << " end " << end << "\n" << more;
    const bool ship = body != "ground";
    if(ship) o << "body ship mass 1e9 inertia 1e9 1e9 1e9 velocity " << Va << " 0 0\n";
    o << "propeller P body " << body << " file " << geo << " hub 0 0 0 rps " << rps << " nu 1.1099e-6 steps 60 panels 12 8 5 wake_length 2 3 wake_field " << wake;
    if(!ship) o << " speed " << Va;
    o << "\nacoustics c0 1500\nacoustic_permeable S propeller P spacing 0.3 core 0.3 caps 2 points 20\nacoustic_observer H1 0 0 1" << (ship ? " moving ship" : "") << "\nacoustic_observer H2 0 " << H2y << " -3" << (ship ? " moving ship" : "") << "\n";
    return o.str();
}

struct result {std::vector<std::vector<double>> v; std::vector<double> s1, s2, s3, s4; double t0 = 0.0, t1 = 0.0, t3 = 0.0;};
static result run(const std::string &text, double end)
{
    std::ostringstream msg;
    coral_case c;
    c.msg_out = &msg;
    c.m.msg = &msg;
    c.read_string(text, ".");
    timeint ti(c.run.ti);
    ti.initialize(c.m, 0.0);
    result r;
    const int n = (int)std::lround(end/c.run.dt);
    for(int i = 0; i < n; ++i)
    {
        if(!ti.advance(c.m, i*c.run.dt, c.run.dt)) throw std::runtime_error("step failed");
        r.v.emplace_back();
        for(const auto &l : c.m.load_list)
            if(dynamic_cast<const prop_load*>(l.get())) l->channel_values(c.m, (i + 1)*c.run.dt, r.v.back());
    }
    c.sound->signal(0, -1, -1, r.t1, r.s1);
    c.sound->signal(1, -1, -1, r.t0, r.s2);
    c.sound->permeable_signal(1, 0, r.t3, r.s3, r.s4);
    return r;
}
static double differ(const std::vector<double> &a, const std::vector<double> &b)
{
    double e = 0.0, m = 0.0;
    if(a.size() != b.size() || a.empty()) return 1e9;
    for(size_t i = 0; i < a.size(); ++i) {e = std::max(e, std::fabs(a[i] - b[i])); m = std::max(m, std::fabs(a[i]));}
    return e/m;
}

static void test_load()
{
    std::cout<<"as a load: E779A in the wake field"<<std::endl;
    const double end = 3.0/rps;
    const result g = run(case_text("ground", end), end), s = run(case_text("ship", end), end);
    std::vector<double> a, b, c, side;
    for(size_t i = 0; i < g.v.size(); ++i) {a.push_back(g.v[i][0]); b.push_back(s.v[i][0]); side.push_back(g.v[i][5]);}
    // the last revolution: 20 values
    std::vector<double> h(13, 0.0);
    double mean = 0.0;
    for(int k = 1; k <= 9; ++k)
    {
        cd q = 0.0;
        for(int i = 0; i < 20; ++i) q += 2.0/20*a[a.size() - 20 + i]*std::polar(1.0, -2.0*M_PI*k*i/20.0);
        h[k] = std::abs(q);
    }
    for(int i = 0; i < 20; ++i) mean += a[a.size() - 20 + i]/20;
    const double other = std::max({h[1], h[2], h[3], h[5], h[6], h[7]});
    check(h[4] > 0.01*mean && other < 2e-3*h[4], fmt("thrust %.2f N, at the blade rate %.3f N, other harmonics %.1e N", mean, h[4], other));
    check(differ(a, b) < 1e-6 && differ(g.s1, s.s1) < 1e-5 && differ(g.s2, s.s2) < 1e-5 && differ(g.s3, s.s3) < 1e-4,
          fmt("on a ship in water at rest as in a tunnel: thrust %.1e, sound %.1e %.1e, of the permeable surface %.1e", differ(a, b), differ(g.s1, s.s1), differ(g.s2, s.s2), differ(g.s3, s.s3)));

    // three steps of the propeller in one of the run: the body gets their mean
    {
        std::string t = case_text("ground", 0.25/rps);
        const size_t i = t.find("time dt "), j = t.find(" end ");
        std::ostringstream q;
        q.precision(15);
        q << "time dt " << 1.0/(rps*60);
        const result f = run(t.substr(0, i) + q.str() + t.substr(j), 0.25/rps);
        double em = 0.0, el = 0.0;
        for(int k = 0; k < 5; ++k)
        {
            em = std::max(em, std::fabs((f.v[3*k][0] + f.v[3*k + 1][0] + f.v[3*k + 2][0])/3.0 - g.v[k][0]));
            el = std::max(el, std::fabs(f.v[3*k + 2][0] - g.v[k][0]));
        }
        check(em < 1e-9*mean && el > 1e-3*mean, fmt("mean force of three steps of the propeller: %.1e N (the last one alone %.1e N)", em, el));
    }

    // a part of the run repeated from a saved state, as in a coupled run: the sound does not get it twice
    {
        std::ostringstream msg;
        coral_case c1;
        c1.msg_out = &msg; c1.m.msg = &msg;
        c1.read_string(case_text("ground", end), ".");
        timeint ti(c1.run.ti);
        ti.initialize(c1.m, 0.0);
        const double dt = c1.run.dt;
        std::vector<double> st, p;
        for(int i = 0; i < 20; ++i)
        {
            if(i == 8) {ti.save_state(st); c1.m.save_state(st);}
            ti.advance(c1.m, i*dt, dt);
        }
        size_t k = 0;
        bool ok = ti.load_state(c1.m, st, k) && c1.m.load_state(st, k);
        for(int i = 8; i < (int)g.v.size(); ++i) ok = ti.advance(c1.m, i*dt, dt) && ok;
        double t0;
        c1.sound->signal(0, -1, -1, t0, p);
        std::vector<double> p3, p4;
        double t3;
        c1.sound->permeable_signal(1, 0, t3, p3, p4);
        check(ok && t0 == g.t1 && differ(g.s1, p) < 1e-12 && t3 == g.t3 && differ(g.s3, p3) < 1e-6, fmt("steps done twice: sound %.1e, of the permeable surface %.1e", differ(g.s1, p), differ(g.s3, p3)));
    }

    // left-handed in the mirrored wake
    {
        std::ifstream f("coral_prop_e779a.txt");
        std::stringstream t;
        t << f.rdbuf();
        std::string x = t.str();
        x.replace(x.find("rotation right"), 14, "rotation left");
        std::ofstream("coral_prop_test_left.txt") << x;
        write_wake("coral_prop_test_wake2.txt", true);
    }
    const result l = run(case_text("ground", end, "", "coral_prop_test_wake2.txt", "coral_prop_test_left.txt", 1.0), end);
    double e = 0.0;
    for(size_t i = 0; i < l.v.size(); ++i) {e = std::max(e, std::fabs(l.v[i][5] + side[i])/mean); c.push_back(l.v[i][0]);}
    check(differ(a, c) < 1e-9 && e < 1e-9 && differ(g.s2, l.s2) < 1e-9 && differ(g.s3, l.s3) < 1e-4,
          fmt("left-handed: the mirror image, thrust %.1e, side force %.1e, sound %.1e, of the permeable surface %.1e", differ(a, c), e, differ(g.s2, l.s2), differ(g.s3, l.s3)));
    std::remove("coral_prop_test_wake2.txt");

    // threads
    const int nt = threads();
    set_threads(1);
    const result o = run(case_text("ground", 0.5/rps), 0.5/rps);
    set_threads(nt);
    std::vector<double> d;
    for(size_t i = 0; i < o.v.size(); ++i) d.push_back(o.v[i][0]);
    check(differ(std::vector<double>(a.begin(), a.begin() + (long)d.size()), d) == 0.0, "one thread: the same to the last digit");

    // the ship feels the thrust (light ship), thrust deduction; restart in the middle
    std::string t = case_text("ship", end);
    t.replace(t.find("mass 1e9 inertia 1e9"), 20, "mass 100 inertia 1000");
    t.replace(t.find("rps "), 4, "thrust_deduction 0.2 rps ");
    std::ostringstream msg;
    auto make = [&](coral_case &q) {q.msg_out = &msg; q.m.msg = &msg; q.read_string(t, ".");};
    coral_case p, r;
    make(p);
    make(r);
    timeint ti(p.run.ti), tr(r.run.ti);
    ti.initialize(p.m, 0.0);
    tr.initialize(r.m, 0.0);
    const double dt = p.run.dt;
    std::vector<double> vp, vr, st;
    for(const auto &q : p.m.load_list) if(dynamic_cast<const prop_load*>(q.get())) q->channel_values(p.m, 0.0, vp);
    double I = 0.8*vp[0]*dt, H = vp[1]*dt;      // of the first step
    // pressures on the permeable surface right after the restart: from the strengths of the last three steps
    auto around = [](const model &m)
    {
        std::vector<double> x;
        for(const auto &q : m.load_list) if(const prop_load *l = dynamic_cast<const prop_load*>(q.get())) {prop_permeable c = *l->permeable(0); for(const prop_surface &y : c.surface(l->flow())) x.push_back(y.p);}
        return x;
    };
    std::vector<double> op, orr;
    for(int i = 0; i < 30; ++i)
    {
        if(i == 15) {ti.save_state(st); p.m.save_state(st); op = around(p.m);}
        ti.advance(p.m, i*dt, dt);
        vp.clear();
        for(const auto &q : p.m.load_list) if(dynamic_cast<const prop_load*>(q.get())) q->channel_values(p.m, (i + 1)*dt, vp);
        // the force of a step is that of the one before
        if(i < 29) {I += 0.8*vp[0]*dt; H += vp[1]*dt;}
    }
    size_t k = 0;
    const bool ok = tr.load_state(r.m, st, k) && r.m.load_state(st, k);
    if(ok) orr = around(r.m);
    for(int i = 15; i < 30; ++i) tr.advance(r.m, i*dt, dt);
    for(const auto &q : r.m.load_list) if(dynamic_cast<const prop_load*>(q.get())) q->channel_values(r.m, 30*dt, vr);
    // the permeable surface goes on from the saved strengths: the same sound later on
    std::vector<double> sp, sr, dummy;
    double tp, ts, es3 = 1e9, ms3 = 0.0;
    if(p.sound->permeable_signal(1, 0, tp, sp, dummy) && r.sound->permeable_signal(1, 0, ts, sr, dummy))
    {
        const long off = std::lround((ts - tp)*rps*60);
        es3 = 0.0;
        for(size_t i = 6; i < sr.size(); ++i) {es3 = std::max(es3, std::fabs(sr[i] - sp[i + (size_t)off])); ms3 = std::max(ms3, std::fabs(sp[i + (size_t)off]));}
        es3 /= ms3;
    }
    const double dv = 100.0*(p.m.body(0).v(0) - Va);
    check(std::fabs(dv/I - 1.0) < 0.01, fmt("a ship of 100 kg: momentum %.4f N s, 0.8 x thrust x time %.4f", dv, I));
    // right-handed, clockwise seen from behind: the water turns the ship the other way, about -x
    const double wx = 1000.0*p.m.body(0).w(0);
    check(std::fabs(wx/H + 1.0) < 0.01, fmt("its angular momentum about the shaft %.4f N m s, -torque x time %.4f", wx, -H));
    {
        std::string u = t;
        u.replace(u.find("coral_prop_e779a.txt"), 20, "coral_prop_test_left.txt");
        coral_case q;
        q.msg_out = &msg; q.m.msg = &msg;
        q.read_string(u, ".");
        timeint tq(q.run.ti);
        tq.initialize(q.m, 0.0);
        for(int i = 0; i < 10; ++i) tq.advance(q.m, i*dt, dt);
        check(q.m.body(0).w(0) > 0.0 && q.m.body(0).v(0) > Va, "left-handed: the other way round, the same way ahead");
    }
    std::remove("coral_prop_test_left.txt");
    check(ok && differ(vp, vr) < 1e-12 && (p.m.body(0).v - r.m.body(0).v).norm() < 1e-13 && es3 < 1e-5 && !op.empty() && differ(op, orr) < 1e-12, fmt("restart: channels %.1e, pressures on the permeable surface %.1e, its sound %.1e", differ(vp, vr), differ(op, orr), es3));
}

static void test_input()
{
    std::cout<<"input"<<std::endl;
    std::ostringstream msg;
    auto read = [&](const std::string &t, bool check_only=true) {coral_case c; c.check_only = check_only; c.msg_out = &msg; c.m.msg = &msg; c.read_string(t, ".");};
    const std::string p = "propeller P body ground file coral_prop_e779a.txt hub 0 0 0 rps 10 speed 2";
    check(!throws([&] {read(p + "\n");}), "a propeller line is read");
    check(throws([&] {read(p + " stepz 60\n");}, "stepz") && throws([&] {read("propeller P body ship file coral_prop_e779a.txt hub 0 0 0 rps 10\n");}, "ship")
          && throws([&] {read("propeller P body ground file none.txt hub 0 0 0 rps 10\n");}, "none.txt") && throws([&] {read("propeller P body ground file coral_prop_e779a.txt hub 0 0 0\n");}, "rps")
          && throws([&] {read("acoustic_observer H 0 0 1\n");}, "acoustics") && throws([&] {read("acoustics c0 -1\n");}, "c0")
          && throws([&] {read("acoustics\nacoustic_observer H 0 0 1\nacoustic_observer H 0 0 2\n");}, "H") && throws([&] {read(p + "\n" + p + "\n", false);}, "twice") && throws([&] {read(p + " panels 2 2 2\n", false);}, "panels")
          && throws([&] {read("acoustics surfce\n");}, "surfce") && throws([&] {read(p + " wake_field coral_prop_test_wake.txt wake_continuity -1\n");}, "wake_continuity")
          && throws([&] {read(p + "\nacoustic_permeable S propeller P\n");}, "acoustics") && throws([&] {read("acoustics\n" + p + "\nacoustic_permeable S propeller Q\n", false);}, "'Q'")
          && throws([&] {read("acoustics\n" + p + "\nacoustic_permeable S propeller P radus 1.5\n");}, "radus") && throws([&] {read("acoustics\n" + p + "\nacoustic_permeable S\n");}, "propeller")
          && throws([&] {read("acoustics\n" + p + "\nacoustic_permeable S propeller P\nacoustic_permeable S propeller P\n", false);}, "there already"),
          "errors with their line");
    msg.str("");
    read("acoustics\n" + p + "\n");
    check(msg.str().find("WARNING") != std::string::npos, "sound without an observer: a message");
    {
        coral_case c;
        c.msg_out = &msg;
        c.read_string("propeller P body ground file coral_prop_e779a.txt hub 0 0 0 rps 10 panels 8 6 4\n", ".");
        check(throws([&] {c.m.initialize(0.0);}, "ahead"), "no water along the shaft: an error at the start");
    }
    read("rho 1000\npropeller_open_water E file coral_prop_e779a.txt rps 11.79 nu 1.1099e-6 J 0.6 0.8 2 panels 12 8 5 save coral_prop_test_ow.dat\n", false);
    std::ifstream f("coral_prop_test_ow.dat");
    std::string l;
    std::getline(f, l);
    std::getline(f, l);
    double J = 0.0, kt = 0.0, kq = 0.0, eta = 0.0;
    f >> J >> kt >> kq >> eta;
    check(J == 0.6 && std::fabs(kt - e779a_KT(0.6)) < 0.03 && std::fabs(eta - 0.6/(2.0*M_PI)*kt/kq) < 1e-3, fmt("propeller_open_water: KT %.4f KQ %.5f eta %.3f at J 0.6", kt, kq, eta));
    f.close();
    std::remove("coral_prop_test_ow.dat");

    // files of the sound; the free surface: at a point on it no sound
    coral_case c;
    c.msg_out = &msg;
    c.m.msg = &msg;
    const double end = 3.6/rps;
    std::string t = case_text("ground", end);
    t.replace(t.find("hub 0 0 0"), 9, "hub 0 0 -2");
    t.replace(t.find("c0 1500"), 7, "c0 1500 surface");
    t.replace(t.find("H1 0 0 1"), 8, "H1 1 2 0");
    t += "acoustic_observer In 0 0.05 -2\n";
    c.read_string(t, ".");
    timeint ti(c.run.ti);
    ti.initialize(c.m, 0.0);
    for(int i = 0; i < (int)std::lround(end/c.run.dt); ++i) ti.advance(c.m, i*c.run.dt, c.run.dt);
    msg.str("");
    c.sound->write(".", end, &msg);
    std::ifstream s("sound_tones.dat");
    double a1 = -1.0, a2 = -1.0, f1 = 0.0, lev = 0.0, tq = 0.0, lq = 0.0, pt = 0.0, pl = 0.0, ps = 0.0;
    while(std::getline(s, l))
    {
        std::istringstream q(l);
        std::string o, name;
        int h;
        double fr, th, x1, lo, x2, su, x3, le;
        if(l[0] == '#' || !(q >> o >> name >> h >> fr >> th >> x1 >> lo >> x2 >> su >> x3 >> le) || h != 1) continue;
        if(o == "H1") a1 = lo + th;
        else if(o == "H2") {a2 = su; f1 = fr; lev = le; tq = th; lq = lo; pt = x1; pl = x2; ps = x3;}
    }
    s.close();
    const cd sum = std::polar(tq, pt*deg) + std::polar(lq, pl*deg);
    check(a2 > 0.0 && a1 >= 0.0 && a1 < 1e-9*a2 && std::fabs(f1 - 4*rps) < 1e-3, fmt("sound_tones.dat: %.4f Hz, %.3e Pa, on the free surface %.1e Pa", f1, a2, a1));
    check(std::abs(sum - std::polar(a2, ps*deg)) < 1e-3*a2 && std::fabs(lev - 20.0*std::log10(a2/std::sqrt(2.0)/1e-6)) < 0.01, fmt("the parts added as pressures, level %.2f dB", lev));
    std::ifstream s2("sound_H2.dat");
    check((bool)std::getline(s2, l) && l.find("P_thickness") != std::string::npos && l.find("P_loading") != std::string::npos && msg.str().find("dB") != std::string::npos, "sound_<observer>.dat, message");
    s2.close();
    // the file of the permeable surface: the blades beside it as in sound_tones.dat; the observer inside is left out
    std::ifstream s3("sound_permeable.dat");
    double p4 = 0.0, b4 = 0.0, l4 = 0.0, d4 = 0.0, share = 0.0, ph4 = 0.0, pb4 = 0.0, pd4 = 0.0;
    bool in = false;
    while(std::getline(s3, l))
    {
        std::istringstream q(l);
        std::string o, name, prop;
        int h;
        double fr, ph, lp, amp, ph1, lb;
        double ad, pd, sh;
        if(l[0] == '#' || !(q >> o >> name >> prop >> h >> fr >> amp >> ph >> lp >> tq >> ph1 >> lb >> ad >> pd >> sh)) continue;
        in = in || o == "In";
        if(o == "H2" && h == 1 && name == "S" && prop == "P") {p4 = amp; b4 = tq; l4 = lp; d4 = ad; share = sh; ph4 = ph; pb4 = ph1; pd4 = pd;}
    }
    s3.close();
    std::ifstream s4("sound_H2_S.dat"), s5("sound_In_S.dat");
    check(!in && !s5.is_open() && s4.is_open() && msg.str().find("In is inside the surface S") != std::string::npos && std::fabs(b4/a2 - 1.0) < 0.02 && std::fabs(p4/b4 - 1.0) < 0.5
          && std::fabs(l4 - 20.0*std::log10(p4/std::sqrt(2.0)/1e-6)) < 0.01, fmt("sound_permeable.dat: %.3e Pa, blades %.3e Pa; an observer inside is left out", p4, b4));
    check(d4 > 0.0 && std::abs(std::polar(p4, ph4*deg) - std::polar(b4, pb4*deg) - std::polar(d4, pd4*deg)) < 1e-3*b4 && std::fabs(share - 100.0*d4/b4) < 0.01,
          fmt("the difference of the two as pressures, %.1f %% of the blades", share));
    s4.close();
    for(const char *q : {"sound_tones.dat", "sound_H1.dat", "sound_H2.dat", "sound_In.dat", "sound_H1_S.dat", "sound_H2_S.dat", "sound_permeable.dat"}) std::remove(q);
    {
        coral_case d;
        d.msg_out = &msg;
        d.m.msg = &msg;
        t.replace(t.find("hub 0 0 -2"), 10, "hub 0 0 -0.14");
        d.read_string(t, ".");
        timeint td(d.run.ti);
        td.initialize(d.m, 0.0);
        check(throws([&] {for(int i = 0; i < 2; ++i) td.advance(d.m, i*d.run.dt, d.run.dt);}, "above the free surface"), "a permeable surface through the free surface: an error");
    }
    std::remove("coral_prop_test_wake.txt");
}

// rows of the first harmonic: amplitude of the sum
static double tone_of(const std::string &file, const std::string &observer, const std::string &propeller)
{
    std::ifstream s(file);
    std::string l;
    while(std::getline(s, l))
    {
        std::istringstream q(l);
        std::string o, name;
        double h, f, a, b, c, d, e;
        if(q >> o >> name >> h >> f >> a >> b >> c >> d >> e && o == observer && name == propeller && h == 1.0) return e;
    }
    return -1.0;
}

static void test_coupled()
{
    std::cout<<"twin screws; in a coupled run"<<std::endl;
    write_wake("coral_prop_test_wake.txt");
    write_wake("coral_prop_test_wake2.txt", true);
    {
        std::ifstream f("coral_prop_e779a.txt");
        std::stringstream t;
        t << f.rdbuf();
        std::string x = t.str();
        x.replace(x.find("rotation right"), 14, "rotation left");
        std::ofstream("coral_prop_test_left.txt") << x;
    }
    std::ostringstream o;
    o.precision(15);
    o << "gravity 0 0 0\nrho 1000\ntime dt " << 1.0/(rps*20) << " end 1\nbody ship mass 1e9 inertia 1e9 1e9 1e9 velocity " << Va << " 0 0\nacoustics from 0.05\n"
      << "acoustic_observer H 0 0 -2 moving ship\n";
    const std::string set = " rps 11.79 nu 1.1099e-6 steps 60 panels 12 8 5 wake_length 2 3 wake_field ";
    o << "propeller R body ship file coral_prop_e779a.txt hub 0 -0.3 0" << set << "coral_prop_test_wake.txt\n"
      << "propeller L body ship file coral_prop_test_left.txt hub 0 0.3 0" << set << "coral_prop_test_wake2.txt\n";
    std::ostringstream msg;
    auto make = [&](coral_case &c) {c.msg_out = &msg; c.m.msg = &msg; c.read_string(o.str(), ".");};
    auto thrust = [](coral_case &c, double t)
    {
        std::vector<double> v;
        for(const auto &l : c.m.load_list) if(dynamic_cast<const prop_load*>(l.get())) l->channel_values(c.m, t, v);
        return v;
    };
    const double dt = 1.0/(rps*20);
    std::vector<double> state, a, b;
    {
        coral_case c;
        make(c);
        coupling k(c, msg, true);
        k.ini(0.0, ".");
        for(int i = 0; i < 50; ++i)
        {
            if(i == 25) {k.save_state(state); k.flush();}
            k.advance(i*dt, (i + 1)*dt);
        }
        a = thrust(c, 50*dt);
    }
    const double R = tone_of("sound_tones.dat", "H", "R"), L = tone_of("sound_tones.dat", "H", "L"), all = tone_of("sound_tones.dat", "H", "all");
    check(R > 0.0 && std::fabs(L/R - 1.0) < 1e-6 && std::fabs(all/R - 2.0) < 1e-5, fmt("mirrored propellers, observer between them: %.4e, %.4e, together %.4e Pa (+6.02 dB)", R, L, all));
    {
        coral_case c;
        make(c);
        coupling k(c, msg, true);
        k.set_restart();
        k.ini(25*dt, ".");
        const bool ok = k.load_state(state);
        for(int i = 25; i < 50; ++i) k.advance(i*dt, (i + 1)*dt);
        b = thrust(c, 50*dt);
        check(ok && differ(a, b) < 1e-12, fmt("restart of the coupled run: channels %.1e", differ(a, b)));
    }
    char l[80];
    std::snprintf(l, sizeof(l), "sound_tones_t%.6g.dat", 25*dt);
    const double again = tone_of(l, "H", "all");
    check(std::fabs(tone_of("sound_tones.dat", "H", "all") - all) == 0.0 && std::fabs(again/all - 1.0) < 5e-3, fmt("its sound in files of its own, %.4e Pa; those of the first run stay", again));
    std::remove(l);
    std::snprintf(l, sizeof(l), "sound_H_t%.6g.dat", 25*dt);
    std::remove(l);
    for(const char *q : {"sound_tones.dat", "sound_H.dat", "coral_prop_test_wake.txt", "coral_prop_test_wake2.txt", "coral_prop_test_left.txt", "coral_results.dat"}) std::remove(q);
}

// ---- broadband sound of the blades, through the input

// arcs of observers, and another sampling of the signals
static void test_directivity()
{
    std::cout<<"directivity and sampling"<<std::endl;
    write_wake("coral_prop_test_wake.txt");
    const double end = 3.6/rps;
    std::ostringstream msg;
    auto text = [&](const std::string &acoustics, const std::string &lines, bool two=false)
    {
        std::string t = case_text("ship", end);
        t.replace(t.find("hub 0 0 0"), 9, "hub 0 0 -2");
        t = t.substr(0, t.find("acoustics"));
        if(two)
        {
            std::string q = t.substr(t.find("propeller P"));
            q.replace(0, 11, "propeller Q");
            q.replace(q.find("hub 0 0 -2"), 10, "hub 0 1 -2");
            t += q;
        }
        return t + "acoustics c0 1500" + acoustics + "\n" + lines;
    };
    struct sounds {std::vector<std::vector<double>> arc; std::vector<std::string> of; std::vector<double> level[4], phase; double all[3] = {0.0, 0.0, 0.0}, dt; std::string text; bool file;};
    auto run = [&](const std::string &t)
    {
        msg.str("");
        coral_case c;
        c.msg_out = &msg;
        c.m.msg = &msg;
        c.read_string(t, ".");
        timeint ti(c.run.ti);
        ti.initialize(c.m, 0.0);
        for(int i = 0; i < (int)std::lround(end/c.run.dt); ++i) ti.advance(c.m, i*c.run.dt, c.run.dt);
        c.sound->write(".", end, &msg);
        sounds r;
        r.dt = c.sound->dt();
        r.text = msg.str();
        std::string l;
        {
            std::ifstream f("sound_directivity.dat");
            r.file = f.is_open();
            while(std::getline(f, l))
            {
                if(l[0] == '#') continue;
                std::istringstream q(l);
                std::string a, b;
                std::vector<double> v;
                q >> a >> b;
                for(std::string x; q >> x;) v.push_back(std::strtod(x.c_str(), nullptr));
                r.of.push_back(a + " " + b);
                r.arc.push_back(v);
            }
        }
        std::ifstream f("sound_tones.dat");
        while(std::getline(f, l))
        {
            std::istringstream q(l);
            std::string o, name;
            double h, fr, th, a, lo, b, su, x, le;
            if(l[0] == '#' || !(q >> o >> name >> h >> fr >> th >> a >> lo >> b >> su >> x >> le)) continue;
            if(o == "A0") {r.all[0] += 0.5*su*su; r.all[1] += 0.5*th*th; r.all[2] += 0.5*lo*lo;}
            if(h != 1.0) continue;
            r.level[0].push_back(le);
            r.level[1].push_back(20.0*std::log10(th/std::sqrt(2.0)/1e-6));
            r.level[2].push_back(20.0*std::log10(lo/std::sqrt(2.0)/1e-6));
            r.phase.push_back(x*deg);
        }
        for(const char *q : {"sound_directivity.dat", "sound_tones.dat", "sound_A0.dat", "sound_A1.dat", "sound_A2.dat", "sound_B1.dat"}) std::remove(q);
        r.level[3].push_back(std::ifstream("sound_A/0.dat").is_open());
        return r;
    };
    // the points of the arcs as observers of their own: xz from downstream upwards, yz from the side upwards, xy from downstream to the side
    const std::string o = "acoustic_observer A0 3 0 -5 moving ship\nacoustic_observer A1 0 0 -2 moving ship\nacoustic_observer A2 -3 0 -5 moving ship\nacoustic_observer B1 0 3 -5 moving ship\n";
    const std::string a = "acoustic_arc A 0 0 -5 radius 3 plane xz n 4 moving ship\nacoustic_arc B 0 0 -5 radius 3 plane xy n 4 moving ship\nacoustic_arc C 0 0 -5 radius 3 plane yz n 4 moving ship\nacoustic_arc D 0 0 -5 radius 7 plane xz moving ship\n";
    const sounds r = run(text(" surface", o + a));
    double e = 1e9;
    int above = 0, d = 0;
    if(r.level[0].size() == 4 && r.arc.size() > 12)
    {
        e = 0.0;
        // rows of A, B, C and the observers at the same places
        const int same[7][2] = {{0, 0}, {1, 1}, {2, 2}, {4, 0}, {5, 3}, {8, 3}, {9, 1}};
        for(const auto &q : same) for(int i = 0; i < 3; ++i) e = std::max(e, std::fabs(r.arc[(size_t)q[0]][(size_t)i + 1] - r.level[i][(size_t)q[1]]));
        for(int i = 0; i < 12; ++i) e = std::max(e, std::fabs(r.arc[(size_t)i][0] - 90.0*(i%4)));
        for(size_t i = 0; i < r.of.size(); ++i)
            if(r.of[i] == "D P") {++d; above += -5.0 + 7.0*std::sin(r.arc[i][0]*deg) > 0.0;}
    }
    check(e < 2e-3, fmt("arcs in three planes against observers at the same places: %.4f dB", e));
    check(d > 20 && d < 36 && above == 0, fmt("an arc through the free surface: %.0f of 36 points, none above it", d));
    check(r.file && !r.level[3][0] && r.text.find("arc A: tones of P from") != std::string::npos, "sound_directivity.dat, no signals of its points, a message");
    // with three harmonics: the sum and the parts over all of them
    {
        std::string t = text("", "acoustic_observer A0 3 0 -5 moving ship\nacoustic_arc A 0 0 -5 radius 3 plane xz n 1 moving ship\n");
        t.replace(t.find("steps 60"), 8, "steps 120");
        const sounds u = run(t);
        double x = 1e9;
        if(u.arc.size() == 1 && u.arc[0].size() == 7)
        {
            x = 0.0;
            for(int i = 0; i < 3; ++i) x = std::max(x, std::fabs(u.arc[0][(size_t)i + 1] - 10.0*std::log10(u.all[i]/1e-12)));
        }
        check(x < 2e-3, fmt("three harmonics: sum, thickness and loading over all of them, %.4f dB", x));
    }
    // two propellers: their sum has the phases
    {
        const sounds t = run(text("", "acoustic_observer A0 3 0 -5 moving ship\nacoustic_arc A 0 0 -5 radius 3 plane xz n 2 moving ship\n", true));
        double x = 1e9;
        if(t.level[0].size() == 3 && t.of.size() == 6 && t.of[4] == "A all")
        {
            const auto amp = [&](int i) {return std::sqrt(2.0)*1e-6*std::pow(10.0, t.level[0][(size_t)i]/20.0);};
            const cd s = std::polar(amp(0), t.phase[0]) + std::polar(amp(1), t.phase[1]);
            x = std::max(std::fabs(t.arc[4][1] - t.level[0][2]), std::fabs(20.0*std::log10(std::abs(s)/amp(2))));
        }
        check(x < 0.01, fmt("two propellers: the sum of their pressures, %.4f dB", x));
    }
    // sampling: the step of the signals; the tones stay
    {
        const std::string one = "acoustic_observer A0 3 0 -5\n";
        const double f = 4.0*rps;
        const sounds p = run(text("", one)), q = run(text(fmt(" sampling %.10g", 37.0*f), one)), u = run(text(fmt(" sampling %.10g", 8.0*f), one));
        check(std::fabs(p.dt*60*rps - 1.0) < 1e-9 && std::fabs(q.dt*37.0*f - 1.0) < 1e-9 && std::fabs(u.dt*8.0*f - 1.0) < 1e-9 && !p.file, fmt("steps of the signals %.5f, %.5f, %.5f s", p.dt, q.dt, u.dt));
        const double x = p.level[0].size() == 1 && q.level[0].size() == 1 && u.level[0].size() == 1 ? std::max(std::fabs(q.level[0][0] - p.level[0][0]), std::fabs(u.level[0][0] - p.level[0][0])) : 1e9;
        check(x < 0.1, fmt("the first harmonic with 37 and 8 values per period: %.3f dB", x));
    }
    auto error = [&](const std::string &t, const std::string &word)
    {
        coral_case c;
        c.msg_out = &msg;
        c.m.msg = &msg;
        return throws([&] {c.read_string(t, ".");}, word);
    };
    const std::string arc = "acoustic_arc A 0 0 -5 radius 3 plane xz";
    check(error(text(fmt(" sampling %.10g", 7.9*4.0*rps), "acoustic_observer H 0 0 -5\n"), "8 values per period") && error(text(" sampling -1", ""), "sampling") && error(text("", arc + "\n" + arc + "\n"), "the arc 'A' is there already")
          && error(text("", "acoustic_arc A 0 0 -5 radius 0 plane xz\n"), "radius") && error(text("", "acoustic_arc A 0 0 -5 radius 3 plane zx\n"), "plane") && error(text("", arc + " n 0\n"), "point")
          && error(text(" surface", "acoustic_arc A 0 0 5 radius 3 plane xz\n"), "above the free surface") && error(text("", arc + " nn 4\n"), "nn") && error(arc + "\n", "acoustics"), "errors of the input name what is wrong");
    std::remove("coral_prop_test_wake.txt");
}

static void test_broadband()
{
    std::cout<<"broadband sound"<<std::endl;
    write_wake("coral_prop_test_wake.txt");
    std::string msg;
    prop_geometry g;
    g.read("coral_prop_e779a.txt", msg);
    prop_settings s;
    s.nc = 10; s.ns = 12; s.nh = 5; s.align = 0; s.revs = 1.0; s.far = 1.0;
    propeller p(g, s);
    const double n = 25.0, V0 = 4.0;
    p.steady(V0, n);
    const std::vector<prop_strip> a = p.strips();
    double area = 0.0, e = 0.0, ahead = 1.0, edge = 0.0;
    for(size_t i = 0; i < a.size(); ++i)
    {
        const prop_strip &q = a[i];
        area += q.chord*q.span;
        const double w = 2.0*M_PI*n*q.r, ph = std::atan(g.section(q.r).pitch/(2.0*M_PI*q.r));
        // right-handed: the blade goes towards +th, the water over it comes from there
        e = std::max({e, std::fabs(q.e.dot(q.s)), std::fabs(q.e.norm() - 1.0), std::fabs(q.s.norm() - 1.0), std::fabs(q.s(0)), std::fabs(q.v.norm()/w - 1.0), std::fabs(q.v(0))/w,
                      std::fabs(Vec3(1.0, 0.0, 0.0).cross(q.v).dot(q.s)/w - 1.0), (q.W + q.v - Vec3(V0, 0.0, 0.0)).norm()/w, std::fabs(q.e(0) - std::sin(ph)), std::fabs(q.r - std::hypot(q.y(1), q.y(2)))/q.r});
        ahead = std::min(ahead, q.W.normalized().dot(q.e));
        // the leading edge is the front of the surface, but for the thickness there and the round tip
        double d = 1e9, front = 1e9;
        for(const prop_surface &x : p.surface(false))
        {
            d = std::min(d, (x.y - q.y).norm());
            if((x.y - q.y).norm() < 0.3*q.chord && std::fabs(std::hypot(x.y(1), x.y(2)) - q.r) < 0.5*q.span) front = std::min(front, (x.y - q.y).dot(q.e));
        }
        if(q.r < 0.95*g.tip_radius()) edge = std::max({edge, d/q.chord, std::fabs(front)/q.chord});
    }
    area /= M_PI/4.0*g.D*g.D;
    check(a.size() == 48 && std::fabs(area/g.area_ratio() - 1.0) < 0.01, fmt("strips of the blades: area over the disc %.4f, expanded blade area %.4f", area, g.area_ratio()));
    check(e < 1e-12 && ahead > 0.9 && edge < 0.06, fmt("their axes and velocities: %.1e; water along the chord within %.1f deg; leading edge %.3f chords from the nearest panel", e, std::acos(ahead)*180.0/M_PI, edge));

    // a run: the propeller P as in the cases above, 24 and all 60 angles, in a tunnel, on a ship, left-handed
    struct sound_run {std::vector<double> S; std::string log; double t0, t1;};
    std::vector<double> edges;
    for(int i = 0; i <= 20; ++i) edges.push_back(47.0*std::pow(200.0, i/20.0));
    auto text = [&](const std::string &body, const std::string &line, const std::string &geo="coral_prop_e779a.txt", double y=-1.0, double end=1.0, int steps=60)
    {
        std::ostringstream o;
        o.precision(15);
        o << "gravity 0 0 0\nrho 1000\ntime dt " << 1.0/(rps*20) << " end " << end << "\n";
        const bool ship = body != "ground";
        if(ship) o << "body ship mass 1e9 inertia 1e9 1e9 1e9 velocity " << Va << " 0 0\n";
        o << "propeller P body " << body << " file " << geo << " hub 0 0 0 rps " << rps << " nu 1.1099e-6 steps " << steps << " panels 5 6 4 wake_length 1 1 wake_field coral_prop_test_wake.txt";
        if(!ship) o << " speed " << Va;
        o << "\nacoustics c0 1500 from 0.09\n" << line << "\nacoustic_observer H 1 " << y << " -3" << (ship ? " moving ship" : "") << "\n";
        return o.str();
    };
    auto advance = [](coral_case &c, const std::string &t, int steps, std::ostringstream &out)
    {
        c.msg_out = &out;
        c.m.msg = &out;
        c.read_string(t, ".");
        timeint ti(c.run.ti);
        ti.initialize(c.m, 0.0);
        for(int i = 0; i < steps; ++i) if(!ti.advance(c.m, i*c.run.dt, c.run.dt)) throw std::runtime_error("step failed");
    };
    const std::string line = "acoustic_broadband P turbulence 0.1 0.02";
    auto density = [&](const std::string &t, bool every)
    {
        std::ostringstream out;
        coral_case c;
        advance(c, t, 60, out);
        double t0;
        std::vector<double> x;
        c.sound->signal(0, -1, -1, t0, x);
        const double t1 = t0 + (x.size() - 1.0)*c.sound->dt();
        if(!every) return c.sound->broadband(0, 0, 0, t1 - 1.0/rps, t1, edges);
        // all angles, from the flow itself
        std::vector<sound_strips> all;
        const prop_load *l = nullptr;
        for(const auto &q : c.m.load_list) if(auto *w = dynamic_cast<const prop_load*>(q.get())) l = w;
        for(int k = 0; k < 60; ++k)
        {
            sound_strips a;
            for(const prop_strip &q : l->strips())
            {
                sound_strip b;
                const double th = 2.0*M_PI*k/60;
                Mat3 R;
                R << 1.0, 0.0, 0.0, 0.0, std::cos(th), std::sin(th), 0.0, -std::sin(th), std::cos(th);
                b.y = R*q.y; b.v = R*q.v; b.W = R*q.W; b.e = R*q.e; b.s = R*q.s;
                b.chord = q.chord; b.span = q.span; b.thickness = q.thickness; b.place = q.r/g.tip_radius();
                a.s.push_back(b);
            }
            all.push_back(a);
        }
        sound_medium m;
        m.rho = 1000.0;
        m.U = l->water();
        return strip_sound(turbulence_noise(0.1, 0.02), m, all, Vec3(1.0, -1.0, -3.0), Vec3::Zero(), -1.0, 9.0, edges);
    };
    auto apart = [](const std::vector<double> &x, const std::vector<double> &y)
    {
        double d = x.empty() || x.size() != y.size() ? 1e9 : 0.0;
        for(size_t i = 0; i < x.size() && i < y.size(); ++i) d = std::max(d, std::fabs(10.0*std::log10(x[i]/y[i])));
        return d;
    };
    {
        std::ifstream f("coral_prop_e779a.txt");
        std::stringstream t;
        t << f.rdbuf();
        std::string x = t.str();
        x.replace(x.find("rotation right"), 14, "rotation left");
        std::ofstream("coral_prop_test_left.txt") << x;
        write_wake("coral_prop_test_wake2.txt", true);
    }
    const std::vector<double> S = density(text("ground", line), false), ship = density(text("ship", line), false);
    std::string lt = text("ground", line, "coral_prop_test_left.txt", 1.0);
    lt.replace(lt.find("test_wake.txt"), 13, "test_wake2.txt");
    const std::vector<double> left = density(lt, false);
    check(S.size() == 20 && apart(S, ship) < 1e-6 && apart(S, left) < 1e-9, fmt("on a ship as in a tunnel: %.1e dB; left-handed, the mirror image: %.1e dB", apart(S, ship), apart(S, left)));
    std::string open = text("ground", line);
    open.erase(open.find(" wake_field coral_prop_test_wake.txt"), 36);
    check(apart(density(open, false), density(open, true)) < 0.02, fmt("the angles that are kept against 240 of a blade: %.3f dB", apart(density(open, false), density(open, true))));

    // on a ship that turns, 10 m behind its centre: the mean velocity of the blades is that of the shaft. Below a free surface: as by hand; the
    // place of a strip is its radius
    {
        std::string t = text("ship", line);
        t.replace(t.find("\npropeller"), 1, " omega 0 0 0.5\n");
        t.replace(t.find("hub 0 0 0"), 9, "hub -10 0 0");
        std::ostringstream out;
        coral_case c, d;
        advance(c, t, 60, out);
        const sound_strips &k = c.sound->strips(0).back();
        Vec3 v = Vec3::Zero(), y = Vec3::Zero();
        for(const sound_strip &q : k.s) {v += q.v/k.s.size(); y += q.y/k.s.size();}
        const Vec3 of = Vec3(Va, 0.0, 0.0) + Vec3(0.0, 0.0, 0.5).cross(y - Vec3(Va*k.t, 0.0, 0.0));
        const double turns = (v - of).norm()/5.0;

        std::string u = text("ground", line);
        u.replace(u.find("hub 0 0 0"), 9, "hub 0 0 -1");
        u.replace(u.find("c0 1500"), 7, "c0 1500 surface");
        advance(d, u, 60, out);
        double place = 0.0;
        for(const sound_strips &a : d.sound->strips(0)) for(const sound_strip &q : a.s) place = std::max(place, std::fabs(q.place - std::hypot(q.y(1), q.y(2) + 1.0)/g.tip_radius()));
        sound_medium m;
        m.c0 = 1500.0;
        m.rho = 1000.0;
        m.U = Vec3(-Va, 0.0, 0.0);
        const double t1 = 60.0/(20.0*rps);
        const std::vector<double> without = strip_sound(turbulence_noise(0.1, 0.02), m, d.sound->strips(0), Vec3(1.0, -1.0, -3.0), Vec3::Zero(), t1 - 1.0/rps, t1, edges);
        m.weight = -1.0;
        const std::vector<double> with = strip_sound(turbulence_noise(0.1, 0.02), m, d.sound->strips(0), Vec3(1.0, -1.0, -3.0), Vec3::Zero(), t1 - 1.0/rps, t1, edges);
        const double same = apart(d.sound->broadband(0, 0, 0, t1 - 1.0/rps, t1, edges), with), other = apart(without, with);
        check(turns < 0.01 && same < 1e-9 && other > 0.5 && place < 1e-12, fmt("on a ship that turns: the shaft's velocity to %.1e; below a free surface as by hand: %.1e dB (without it up to %.1f dB apart); places %.0e", turns, same, other, place));
    }

    // a long run keeps fewer of them, at the same angles
    {
        std::ostringstream out;
        coral_case c;
        advance(c, text("ground", line, "coral_prop_e779a.txt", -1.0, 9.0, 24), 20*17, out);
        const std::vector<sound_strips> &k = c.sound->strips(0);
        const double T = 1.0/rps;
        bool even = k.size() > 40 && k.size() < 200;
        for(size_t i = 2; i < k.size(); ++i) even = even && std::fabs(k[i].t - k[i - 1].t - (k[1].t - k[0].t)) < 1e-9;
        std::set<int> angles;
        for(const sound_strips &a : k) angles.insert((int)std::lround(std::fmod(a.t/T*4.0, 1.0)*6.0)%6);
        double t0;
        std::vector<double> x;
        c.sound->signal(0, -1, -1, t0, x);
        const double t1 = t0 + (x.size() - 1.0)*c.sound->dt();
        const double d = apart(c.sound->broadband(0, 0, 0, t1 - 14.0*T, t1, edges), S);
        check(even && angles.size() == 6 && d < 0.1, fmt("17 revolutions: %.0f times are kept, every %.0f th step, at %.0f angles between two blades; %.3f dB from a short run", k.size(), (k[1].t - k[0].t)/T*24.0, angles.size(), d));
    }

    // the files: twin screws, one with broadband sound; the sums
    {
        std::string t = text("ship", line);
        const size_t i = t.find("propeller P"), j = t.find('\n', i);
        std::string second = t.substr(i, j - i);
        second.replace(second.find("propeller P"), 11, "propeller Q");
        second.replace(second.find("hub 0 0 0"), 9, "hub 0 1 0");
        t.insert(j + 1, second + "\n");
        std::ofstream("coral_prop_test_turbulence.txt") << "0.2 0.1 0.02\n1.0 0.1 0.02\n";
        t += "acoustic_broadband Q turbulence file coral_prop_test_turbulence.txt to 5000\nacoustic_observer K 0 0 -900\n";
        t.replace(t.find("0.1 0.02"), 8, "0.1 0.02 to 9000");
        std::ostringstream out;
        coral_case c;
        advance(c, t, 60, out);
        c.sound->write(".", 60.0/(20*rps), &out);
        double worst = 0.0, sums = 0.0, tones = 0.0, both = 0.0;
        std::map<std::string, std::vector<std::array<double, 4>>> rows;             // broadband, tones, total, centre
        std::ifstream f("sound_broadband.dat");
        std::string l;
        bool head = false;
        while(std::getline(f, l))
        {
            if(l[0] == '#') {head = head || (l.find("P, turbulence: modelled") != std::string::npos && l.find("thickness/U") != std::string::npos); continue;}
            std::istringstream q(l);
            std::string o, name, l1, l2, l3;
            double fc, f0, f1, b, to, all;
            q >> o >> name >> fc >> f0 >> f1 >> b >> l1 >> to >> l2 >> all >> l3;
            worst = std::max(worst, std::fabs(b + to - all)/all);
            if(to > 0.0) worst = std::max(worst, std::fabs(std::stod(l2) - 10.0*std::log10(to/1e-12))/100.0);
            else if(l2 != "-inf") worst = 1.0;
            rows[o + name].push_back({b, to, all, fc});
        }
        const auto &P = rows["HP"], &Q = rows["HQ"], &A = rows["Hall"];
        for(size_t k = 0; k < A.size() && P.size() == A.size() && Q.size() == A.size(); ++k) {sums = std::max(sums, std::fabs((P[k][0] + Q[k][0])/A[k][0] - 1.0)); tones += A[k][1]; both += P[k][1];}
        const double all1 = tone_of("sound_tones.dat", "H", "all"), p1 = tone_of("sound_tones.dat", "H", "P");
        check(head && A.size() == 24 && P.size() == 24 && std::fabs(P[0][3] - 50.1187) < 1e-3 && worst < 2e-5 && sums < 2e-6 && std::fabs(tones/(0.5*all1*all1) - 1.0) < 1e-5 && std::fabs(both/(0.5*p1*p1) - 1.0) < 1e-5,
              fmt("sound_broadband.dat, %.0f third octaves: broadband + tones = total to %.1e, two propellers %.1e; the tones of sound_tones.dat, of both with their phases, %.1e", A.size(), worst, sums, std::fabs(tones/(0.5*all1*all1) - 1.0)));
        std::ifstream f2("sound_broadband_density.dat");
        double ms = 0.0;
        int rowsd = 0;
        while(std::getline(f2, l)) if(l.rfind("H P ", 0) == 0) {std::istringstream q(l); std::string o, name; double fr, d; q >> o >> name >> fr >> d; ms += d*fr*(std::pow(10.0, 0.0125) - std::pow(10.0, -0.0125)); ++rowsd;}
        double m1 = 0.0;
        for(const auto &k : P) m1 += k[0];
        check(rowsd == 96 && std::fabs(ms/m1 - 1.0) < 1e-4 && rows["KP"].size() == 24 && std::fabs(rows["KP"][9][0]/rows["KQ"][9][0] - 1.0) < 0.01 && out.str().find("H: broadband") != std::string::npos,
              fmt("sound_broadband_density.dat: its integral %.1e apart; 900 m away both propellers the same", std::fabs(ms/m1 - 1.0)));
        for(const char *q : {"sound_tones.dat", "sound_H.dat", "sound_K.dat", "sound_broadband.dat", "sound_broadband_density.dat", "coral_prop_test_turbulence.txt"}) std::remove(q);
        // without the keyword no such files
        std::ostringstream out2;
        coral_case d;
        advance(d, text("ground", ""), 60, out2);
        d.sound->write(".", 60.0/(20*rps), &out2);
        check(!std::ifstream("sound_broadband.dat") && std::ifstream("sound_tones.dat"), "without the keyword the files are as before");
        for(const char *q : {"sound_tones.dat", "sound_H.dat"}) std::remove(q);
    }

    // input
    std::ostringstream out;
    auto read = [&](const std::string &l, const std::string &word)
    {
        coral_case c;
        c.msg_out = &out;
        c.m.msg = &out;
        try {c.read_string(text("ground", l), ".");}
        catch(const std::exception &x) {return std::string(x.what()).find(word) != std::string::npos;}
        return false;
    };
    check(read("acoustic_broadband X turbulence 0.1 0.02", "'X'") && read("acoustic_broadband P", "turbulence") && read("acoustic_broadband P turbulence 0.1", "missing") && read("acoustic_broadband P turbulence 0.1 0", "length")
          && read("acoustic_broadband P turbulence file no_such", "no_such") && read(line + " too 3", "too") && read(line + " to 20", "blade rate") && read(line + "\n" + line, "there already"),
          "errors of the input name what is wrong");
    for(const char *q : {"coral_prop_test_wake.txt", "coral_prop_test_wake2.txt", "coral_prop_test_left.txt"}) std::remove(q);
}

// ---- a given cavity

static const char *const cavity_file = "coral_prop_test_cavity.txt";
// made up: grows and collapses around the top, volume over D^3 at most V
static double cavity_volume_at(double a) {return std::fabs(a) < 75.0*deg ? std::exp(-0.5*std::pow(a/(20.0*deg), 2)) : 0.0;}
static void write_cavity(double V, int step=10)
{
    std::ofstream o(cavity_file);
    o.precision(12);
    auto row = [&](const char *key, double f, bool root) {o << key; for(int a = -80; a <= 80; a += step) {const double v = cavity_volume_at(a*deg); o << " " << f*(root ? std::sqrt(v) : v);} o << "\n";};
    o << "# made up\nangles";
    for(int a = -80; a <= 80; a += step) o << " " << a;
    o << "\n";
    for(double r : {0.6, 0.7, 0.9, 1.0}) {o << "section " << r << "\n"; row("  length", r < 0.65 ? 0.0 : r < 0.8 ? 0.2 : 0.4, true);}
    row("volume", V, false);
}

static void test_cavity()
{
    std::cout<<"a given cavity"<<std::endl;
    const prop_geometry g = e779a();
    const double n = 11.79, R = 0.5*g.D, om = 2.0*M_PI*n, V0 = 0.6*n*g.D, D3 = std::pow(g.D, 3);
    prop_settings s;
    s.nc = 14; s.ns = 8; s.nh = 6; s.nu = 0.0; s.steps = 60; s.revs = 2.0; s.far = 6.0;
    std::string msg;
    // the file and the volume: its values at the angles of the data, its rate, the sum of the sources in any flow
    {
        write_cavity(1e-4);
        prop_cavity c;
        const bool ok = c.read(cavity_file, msg);
        propeller p(g, s);
        prop_sheet S(c, g, g.blade_grid(s.nc, s.ns), p.flow().panel(), 2);
        double ev = 0.0, er = 0.0, eq = 0.0, el = 0.0, gap = 0.0, low = 0.0, mr = 0.0;
        for(int a = -80; a <= 80; a += 10) {S.set(1, a*deg, om); ev = std::max(ev, std::fabs(S.volume(1)/(1e-4*D3) - cavity_volume_at(a*deg)));}
        double eb = 0.0;
        for(int a = -65; a <= 65; a += 10) {S.set(1, a*deg, om); eb = std::max(eb, std::fabs(S.volume(1)/(1e-4*D3) - cavity_volume_at(a*deg)));}
        std::vector<Vec3> v((size_t)S.panels());
        std::vector<double> q((size_t)S.panels());
        for(int i = 0; i < 97; ++i)
        {
            const double a = (-180.0 + 360.0*i/97)*deg, h = 1e-4;
            S.set(0, a + h, om); const double up = S.volume(0);
            S.set(0, a - h, om); const double dn = S.volume(0);
            S.set(0, a, om);
            mr = std::max(mr, std::fabs(S.rate(0)));
            er = std::max(er, std::fabs(S.rate(0) - om*(up - dn)/(2.0*h)));
            low = std::min(low, S.volume(0));
            if(std::fabs(a) > 81.0*deg) gap = std::max(gap, std::fabs(S.volume(0)) + std::fabs(S.rate(0)));
            for(size_t j = 0; j < v.size(); ++j) v[j] = 5.0*Vec3(std::sin(1.0*j), std::cos(3.0*j), std::sin(2.0*j + i));
            S.sources(0, v.data(), q.data());
            double sum = 0.0, big = 0.0, lump = 0.0;
            for(size_t j = 0; j < q.size(); ++j) {const double x = q[j]*p.flow().panel()[(size_t)S.first() + j].S; sum += x; big += std::fabs(x);}
            for(int j = 0; j < S.strips(); ++j) lump += S.lump(0, j).V;
            eq = std::max(eq, std::fabs(sum - S.rate(0))/std::max(big, 1e-30));
            el = std::max(el, std::fabs(lump - S.volume(0))/(1e-4*D3));
        }
        check(ok && ev < 1e-12 && er < 1e-6*mr && gap == 0.0 && low >= 0.0 && std::fabs(c.largest_step() - 10.0*deg) < 1e-12, fmt("volume at the angles of the file: error %.1e, its rate %.1e; none between the last angle and the first", ev, er/mr));
        check(eb < 2e-3, fmt("volume half way between them %.1e of the largest one", eb));
        check(eq < 1e-13 && el < 1e-12, fmt("sum of the sources in any flow = rate of the volume: %.1e; of the strips %.1e", eq, el));
        // thickness without a volume: 2/3 of the largest one times the length, over the span
        prop_cavity t = c;
        t.volume.clear();
        for(prop_cavity::section &x : t.sec) {x.from = 0.1; x.thickness.assign(x.length.size(), 0.0); for(size_t i = 0; i < x.length.size(); ++i) x.thickness[i] = 0.01*x.length[i];}
        const bool ok2 = t.prepare(msg);
        const prop_grid b = g.blade_grid(40, 40);
        propeller p2(g, [&] {prop_settings z = s; z.nc = 40; z.ns = 40; return z;}());
        prop_sheet T(t, g, b, p2.flow().panel(), 1);
        T.set(0, 5.0*deg, om);
        double vol = 0.0;
        for(int i = 0; i < 400; ++i)
        {
            const double r = 0.6 + 0.4*(i + 0.5)/400;
            const prop_cavity::shape h = t.at(r, 5.0*deg);
            vol += 2.0/3.0*h.H*g.D*h.l*g.section(r*g.tip_radius()).chord*0.4/400*g.tip_radius();
        }
        check(ok2 && std::fabs(T.volume(0)/vol - 1.0) < 0.02, fmt("volume from thickness and length: %.4e, over the span 2/3 H l c %.4e", T.volume(0)/D3, vol/D3));
    }
    // uniform inflow: Bernoulli's pressure is that of the blades with the cavity as sources; as volumes and forces; on a permeable surface
    {
        auto c = std::make_shared<prop_cavity>();
        check(c->read(cavity_file, msg), "the file is read");
        prop_settings z = s;
        z.cavity = c;
        propeller p(g, z, true);
        p.start([&](const Vec3&) {return Vec3(V0, 0.0, 0.0);}, n);
        prop_permeable_settings f;
        f.spacing = 0.14; f.core = 0.1;
        prop_permeable S(p, f);
        S.start(p);
        const std::vector<Vec3> X = {Vec3(0.0, 0.0, 2.0*R), Vec3(0.0, 3.0*R, 0.0), Vec3(-1.0*R, 0.0, 2.0*R), Vec3(0.0, 0.0, 5.0*R), Vec3(-5.0*R, 0.0, 0.0)};
        const std::vector<int> cp = p.cavity_panels();
        const int np = (int)p.surface().size(), nl = (int)p.cavities().size(), m = s.steps/g.blades, N = 86;
        fwh_kernel k(1.0e5, s.rho, p.dt()), k4(1.0e5, s.rho, p.dt());
        k.add_surface(fwh_surface::impermeable, np);
        k.add_surface(fwh_surface::transpiration, (int)cp.size());
        k.add_surface(fwh_surface::volume, nl);
        k4.add_surface(fwh_surface::permeable, S.panels());
        for(fwh_kernel *q : {&k, &k4}) {for(const Vec3 &x : X) q->add_observer(x); q->set_medium_velocity(Vec3(V0, 0.0, 0.0));}
        auto put = [](const prop_surface &x) {fwh_panel q; q.y = x.y; q.v = x.v; q.n = x.n; q.dS = x.dS; q.p = x.p; q.u = x.u; return q;};
        std::vector<std::vector<double>> ph(X.size()), ad(X.size());
        std::vector<double> net, rate, vol, dvol;
        int most = 0;
        for(int i = 0; i < N; ++i)
        {
            p.step();
            most = std::max(most, p.flow().repeats());
            // the blade that is at the top half way through its growth
            vol.push_back(p.cavity_volume(2));
            dvol.push_back(p.cavity_rate(2));
            const std::vector<prop_surface> x = p.surface();
            std::vector<fwh_panel> q;
            for(const prop_surface &y : x) q.push_back(put(y));
            for(int j : cp) q.push_back(put(x[(size_t)j]));
            for(const prop_volume &v : p.cavities()) {fwh_panel y; y.y = v.y; y.V = v.V; y.Vt = v.Vt; y.p = v.F.norm(); if(y.p > 0.0) y.n = v.F/y.p; y.dS = 1.0; q.push_back(y);}
            k.step(p.time(), q);
            if(S.step(p)) {q.clear(); for(const prop_surface &y : S.surface(p)) q.push_back(put(y)); k4.step(p.time(), q);}
            if(i >= N - m)
            {
                net.push_back(0.0);
                rate.push_back(0.0);
                for(const prop_surface &y : S.surface(p)) net.back() += y.u.dot(y.n)*y.dS;
                for(int b = 0; b < g.blades; ++b) rate.back() += p.cavity_rate(b);
            }
            if(i >= N - m - 4) for(size_t o = 0; o < X.size(); ++o) {const Vec3 u = p.velocity(X[o]); ph[o].push_back(p.potential(X[o])); ad[o].push_back(V0*u(0) + 0.5*u.squaredNorm());}
        }
        auto tone = [&](const std::vector<double> &x, double t0)
        {
            cd a = 0.0;
            for(size_t i = x.size() - m; i < x.size(); ++i) a += 2.0/m*x[i]*std::polar(1.0, -om*g.blades*(t0 + (double)i*p.dt()));
            return a;
        };
        double e1 = 1e9, e2 = 0.0, e3 = 0.0, e30 = 0.0, e4 = 0.0, en = 0.0, mn = 0.0;
        for(size_t o = 0; o < X.size(); ++o)
        {
            std::vector<double> B;
            for(size_t i = 2; i + 2 < ph[o].size(); ++i) B.push_back(-s.rho*((ph[o][i - 2] - 8.0*ph[o][i - 1] + 8.0*ph[o][i + 1] - ph[o][i + 2])/(12.0*p.dt()) + ad[o][i]));
            const cd b = tone(B, p.time() - (double)(ph[o].size() - 3)*p.dt());
            double from, to, t4;
            k.complete_range((int)o, from, to);
            const long i0 = (long)std::floor(from/k.dt()) + 1, i1 = (long)std::floor(to/k.dt() + 1e-9);
            auto part = [&](int surface, int q) {const std::vector<double> x = k.signal((int)o, surface, q); return tone(std::vector<double>(x.begin() + (i0 - k.first_index()), x.begin() + (i1 - k.first_index() + 1)), i0*k.dt());};
            const cd blades = part(0, 0) + part(0, 1), cav = part(1, 0) + part(1, 1), vol = part(2, 0), force = part(2, 1), a2 = blades + cav;
            const std::vector<double> x4 = k4.complete_signal((int)o, t4);
            e1 = std::min(e1, std::abs(blades - b)/std::abs(b));
            e2 = std::max(e2, std::abs(a2 - b)/std::abs(b));
            e3 = std::max(e3, std::abs(vol + force - cav)/std::abs(a2));
            e30 = std::max(e30, std::abs(vol - cav)/std::abs(a2));
            e4 = std::max(e4, std::abs(tone(x4, t4) - b)/std::abs(b));
        }
        // the surface lets a little of the steady flow through
        const double c0 = [&] {double q = 0.0; for(int i = 0; i < m; ++i) q += (net[i] - rate[i])/m; return q;}();
        for(int i = 0; i < m; ++i) {en = std::max(en, std::fabs(net[i] - rate[i] - c0)); mn = std::max(mn, std::fabs(rate[i]));}
        // what the sources on the blades miss is that of the quadrupoles around them, and 14 x 8 panels
        check(e4 < 0.01 && e2 < 0.06 && e1 > 0.1, fmt("its sound against Bernoulli's pressure at five points: %.4f; on a permeable surface %.4f; without the part of the cavity %.2f or more", e2, e4, e1));
        check(e3 < 0.015 && e30 > 3.0*e3, fmt("as volumes with their forces against its sources: %.4f of the sum; without the forces %.4f", e3, e30));
        double eg = 0.0, mg = 0.0;
        for(int i = 2; i < s.steps; ++i)
        {
            eg = std::max(eg, std::fabs((vol[i - 2] - 8.0*vol[i - 1] + 8.0*vol[i + 1] - vol[i + 2])/(12.0*p.dt()) - dvol[i]));
            mg = std::max(mg, std::fabs(dvol[i]));
        }
        check(eg < 0.01*mg && std::fabs(vol[29]/(1e-4*D3) - 0.5) < 0.01, fmt("it grows over the first revolution, rate against the volumes %.1e", eg/mg));
        check(en < 0.02*mn, fmt("net flux through that surface against the rate of the volumes %.1e", en/mn));
        check(most > 1 && most < 8 && std::fabs(p.flow().flux()) < 1e-12, fmt("repetitions of a step at most %.0f; the blades alone let nothing through: %.0e m^3/s", most, p.flow().flux()));
    }
    // up to the trailing edge: still no difference of pressure there, with the sources on its panels
    {
        auto c = std::make_shared<prop_cavity>();
        for(int i = 0; i < 12; ++i) c->angle.push_back(30.0*i*deg);
        for(double r : {0.4, 1.0}) {prop_cavity::section x; x.r = r; x.length.assign(12, 1.0); x.thickness.assign(12, 0.004); c->sec.push_back(x);}
        if(!c->prepare(msg)) throw std::runtime_error(msg);
        prop_settings z = s;
        z.cavity = c;
        propeller p(g, z, true);
        p.start([&](const Vec3&) {return Vec3(V0, 0.0, 0.0);}, n);
        for(int i = 0; i < 40; ++i) p.step();
        double d = 0.0, q2 = 0.0;
        const int up = (2*s.nc - 1)*s.ns;
        for(int j = 0; j < s.ns - 2; ++j) {d = std::max(d, std::fabs(p.flow().pressure(up + j, 0) - p.flow().pressure(j, 0))); q2 = std::max(q2, 0.5*std::pow(p.flow().source(up + j, 0), 2));}
        check(d < 1e-6*q2, fmt("a cavity up to the trailing edge: difference of the pressures there %.1e of 1/2 q^2", d/q2));
    }
    // a cavity that does not change against a blade with a thicker back: thrust and torque
    {
        const double H = 0.002, from = 0.1, len = 0.5, Vj = 0.88*n*g.D;
        auto thick = [&](double h)
        {
            prop_geometry q = g;
            const int m = 64;
            q.xi.clear();
            for(int i = 0; i <= m; ++i) q.xi.push_back(i == m ? 1.0 : i == 0 ? 0.0 : 0.5*(1.0 - std::cos(M_PI*i/m)));
            for(prop_section &x : q.sec)
            {
                x.back.clear();
                x.face.clear();
                const double f = std::min(1.0, std::max(0.0, (x.r/g.tip_radius() - 0.5)/0.2));
                for(int i = 0; i <= m; ++i)
                {
                    const double t = M_PI*i/m, w = (q.xi[i] - from)/len;
                    x.back.push_back(g.offset(x.r, t) + (w > 0.0 && w < 1.0 ? 4.0*h*g.D*f*w*(1.0 - w) : 0.0));
                    x.face.push_back(g.offset(x.r, -t));
                }
            }
            if(!q.prepare(msg)) throw std::runtime_error(msg);
            return q;
        };
        auto c = std::make_shared<prop_cavity>();
        for(int i = 0; i < 12; ++i) c->angle.push_back(30.0*i*deg);
        for(double r : {0.5, 0.7, 1.0}) {prop_cavity::section x; x.r = r; x.from = from; x.length.assign(12, len); x.thickness.assign(12, r < 0.6 ? 0.0 : H); c->sec.push_back(x);}
        if(!c->prepare(msg)) throw std::runtime_error(msg);
        prop_settings z = s;
        z.nc = 24; z.ns = 10; z.steps = 40;
        auto run = [&](const prop_geometry &q, bool cavity)
        {
            prop_settings y = z;
            if(cavity) y.cavity = c;
            propeller p(q, y, true);
            p.start([&](const Vec3&) {return Vec3(Vj, 0.0, 0.0);}, n);
            for(int i = 0; i < (cavity ? 120 : 1); ++i) p.step();
            return std::pair<double, double>(p.KT(), p.KQ());
        };
        const auto a = run(thick(0.0), false), b = run(thick(H), false), d = run(thick(0.0), true);
        const double kt = (d.first - a.first)/(b.first - a.first), kq = (d.second - a.second)/(b.second - a.second);
        check(std::fabs(kt - 1.0) < 0.15 && std::fabs(kq - 1.0) < 0.15, fmt("change of KT %.6f and KQ %.7f over that of a blade thicker by the same shape: %.3f %.3f", d.first - a.first, d.second - a.second, kt, kq));
    }
    // files with an error
    auto bad = [&](const std::string &t, const std::string &word)
    {
        std::ofstream(cavity_file) << t;
        prop_cavity c;
        const bool found = !c.read(cavity_file, msg) && msg.find(word) != std::string::npos;
        if(!found) std::cout<<"        "<<word<<": "<<msg<<std::endl;
        return found;
    };
    const std::string a = "angles -30 -10 10 30\n", l = "section 0.7\nlength 0 0.2 0.2 0\n", v = "volume 0 1e-5 1e-5 0\n";
    {
        std::ofstream(cavity_file) << a << l << v;
        prop_cavity c;
        check(c.read(cavity_file, msg) && bad(a + "sektion 0.7\n", "line 2: 'sektion'") && bad(a + l + "thickness 0 x 1 0\n", "line 4: not a number") && bad(a + l + "volume 0 1 0\n", "one value per angle")
              && bad(a + "length 0 1 1 0\n", "before the first section") && bad(a + a, "a second line 'angles'") && bad("angles -10 0 10\nsection 0.7\nlength 0 1 0\n", "at least 4 angles")
              && bad("angles 0 20 10 30\n" + l + v, "must increase") && bad("angles 0 90 180 360\n" + l + v, "less than a revolution") && bad(a, "no section") && bad(a + l, "'thickness' in every section")
              && bad(a + l + "section 0.6\nlength 0 0 0 0\n" + v, "radii") && bad(a + l + "from 0.9\n" + v, "from + length <= 1") && bad(a + "section 0.7\nlength 0 -0.1 0.2 0\n" + v, "not be negative")
              && bad(a + l + "volume 1e-5 1e-5 1e-5 0\n", "volume: not negative") && bad(a + "section 0.7\nlength 0.1 0.2 0.2 0\n" + v, "begin and end with 0") && bad(a + "section\n" + v, "values are missing")
              && bad(a + "section 0.7\n" + v, "one length per angle") && !c.read("none.txt", msg) && msg.find("none.txt") != std::string::npos, "files of a cavity with errors: a message");
    }
    std::remove(cavity_file);
}

// through the input: tunnel and ship, left-handed, threads, restart, the files of the sound
static void test_cavity_load()
{
    std::cout<<"a given cavity as a load"<<std::endl;
    write_wake("coral_prop_test_wake.txt");
    write_wake("coral_prop_test_wake2.txt", true);
    write_cavity(1e-4);
    {
        std::ifstream f("coral_prop_e779a.txt");
        std::stringstream t;
        t << f.rdbuf();
        std::string x = t.str();
        x.replace(x.find("rotation right"), 14, "rotation left");
        std::ofstream("coral_prop_test_left.txt") << x;
    }
    const std::string with = std::string(" cavity ") + cavity_file, w1 = "coral_prop_test_wake.txt" + with, w2 = "coral_prop_test_wake2.txt" + with;
    const double end = 3.0/rps, D3 = std::pow(e779a().D, 3);
    const result g = run(case_text("ground", end, "", w1), end), s = run(case_text("ship", end, "", w1), end), l = run(case_text("ground", end, "", w2, "coral_prop_test_left.txt", 1.0), end);
    const int nt = threads();
    set_threads(1);
    const result o = run(case_text("ground", 0.5/rps, "", w1), 0.5/rps);
    set_threads(nt);
    auto channel = [](const result &r, size_t j) {std::vector<double> x; for(const auto &v : r.v) x.push_back(v[v.size() - 1 - j]); return x;};
    const std::vector<double> V = channel(g, 2), Vt = channel(g, 1), T = [&] {std::vector<double> x; for(const auto &v : g.v) x.push_back(v[0]); return x;}();
    auto thrust = [](const result &r) {std::vector<double> x; for(const auto &v : r.v) x.push_back(v[0]); return x;};
    // four blades, 90 degrees apart: the last value is at three revolutions
    double want = 0.0, ev = 0.0;
    for(size_t i = V.size() - 20; i < V.size(); ++i)
    {
        want = 0.0;
        // steps of 18 degrees are not those of the file: only at the top all are
        if((i + 1)%5) continue;
        for(int b = -1; b < 3; ++b) want += cavity_volume_at(90.0*b*deg);
        ev = std::max(ev, std::fabs(V[i]/(1e-4*D3) - want));
    }
    check(ev < 1e-9 && V.size() == Vt.size() && *std::max_element(Vt.begin(), Vt.end()) > 0.0, fmt("channels: volume on all blades with one at the top %.6f of the largest one, error %.1e", V.back()/(1e-4*D3), ev));
    check(differ(T, thrust(s)) < 1e-6 && differ(g.s2, s.s2) < 1e-5 && differ(g.s3, s.s3) < 1e-4 && differ(V, channel(s, 2)) < 1e-9,
          fmt("on a ship in water at rest as in a tunnel: thrust %.1e, sound %.1e, of the permeable surface %.1e", differ(T, thrust(s)), differ(g.s2, s.s2), differ(g.s3, s.s3)));
    check(differ(T, thrust(l)) < 1e-9 && differ(g.s2, l.s2) < 1e-9 && differ(V, channel(l, 2)) < 1e-9, fmt("left-handed: the mirror image, thrust %.1e, sound %.1e", differ(T, thrust(l)), differ(g.s2, l.s2)));
    check(differ(std::vector<double>(T.begin(), T.begin() + (long)o.v.size()), thrust(o)) == 0.0, "one thread: the same to the last digit");

    // the sound: its parts, restart, files
    std::ostringstream msg;
    const double dt = 1.0/(rps*20), long_end = 3.6/rps;
    const int n = (int)std::lround(long_end/dt);
    std::vector<double> st;
    std::vector<std::vector<double>> steps;
    size_t k = 0;
    {
        coral_case p, r;
        for(coral_case *q : {&p, &r}) {q->msg_out = &msg; q->m.msg = &msg; q->read_string(case_text("ground", long_end, "", w1), ".");}
        auto now = [](const coral_case &q, double t)
        {
            std::vector<double> x;
            for(const auto &a : q.m.load_list)
                if(const prop_load *b = dynamic_cast<const prop_load*>(a.get()))
                {
                    b->channel_values(q.m, t, x);
                    double sum = 0.0;
                    for(int i = 0; i < 4; ++i) sum += b->flow().cavity_rate(i);
                    x.push_back(sum - x[x.size() - 2]);
                }
            return x;
        };
        timeint tp(p.run.ti), tr(r.run.ti);
        tp.initialize(p.m, 0.0);
        tr.initialize(r.m, 0.0);
        for(int i = 0; i < n; ++i) {if(i == 13) {tp.save_state(st); p.m.save_state(st);} tp.advance(p.m, i*dt, dt); steps.push_back(now(p, (i + 1)*dt));}
        const bool ok = tr.load_state(r.m, st, k) && r.m.load_state(st, k);
        double er = 0.0, ed = 0.0;
        for(int i = 13; i < n; ++i)
        {
            tr.advance(r.m, i*dt, dt);
            const std::vector<double> x = now(r, (i + 1)*dt);
            for(size_t j = 0; j < x.size() && x.size() == steps[(size_t)i].size(); ++j) er = std::max(er, std::fabs(x[j] - steps[(size_t)i][j])/(1.0 + std::fabs(x[j])));
            ed = std::max(ed, std::fabs(x.back()));
        }
        check(ok && !steps[13].empty() && er < 1e-12 && ed < 1e-15, fmt("restart while the cavity still grows: channels from the first step on %.1e; the rate is that of all blades", er));
        std::vector<double> x[4], sum, all, per, blades;
        double t0[4], ts, t3;
        bool got = p.sound->signal(1, -1, -1, ts, sum);
        for(int q = 0; q < 4; ++q) got = p.sound->signal(1, 0, q, t0[q], x[q]) && got;
        double e = 0.0, big = 0.0, ec = 0.0, mc = 0.0;
        for(size_t i = 0; got && i < sum.size(); ++i)
        {
            e = std::max(e, std::fabs(sum[i] - x[0][i] - x[1][i] - x[2][i]));
            big = std::max(big, std::fabs(sum[i]));
            if(i < 20) continue;
            ec = std::max(ec, std::fabs(x[2][i] - x[3][i]));
            mc = std::max(mc, std::fabs(x[2][i]));
        }
        check(got && e < 1e-12*big && mc > 0.5*big, fmt("sum of the sound: thickness, loading and cavity, not the volumes: %.1e", e/big));
        // at 1 m beside, where the force is a part of it
        std::vector<double> y[2];
        double en = 0.0, mn = 0.0, ty;
        for(int q = 0; q < 2; ++q) got = p.sound->signal(0, 0, 2 + q, ty, y[q]) && got;
        for(size_t i = 20; got && i < y[0].size(); ++i) {en = std::max(en, std::fabs(y[0][i] - y[1][i])); mn = std::max(mn, std::fabs(y[0][i]));}
        check(got && ec < 0.003*mc && en < 0.01*mn, fmt("the volumes beside it, at 3 m: %.4f, at 1 m %.4f", ec/mc, en/mn));
        // the blades beside the permeable surface have it too
        got = p.sound->permeable_signal(1, 0, t3, per, blades);
        const long off = std::lround((t3 - ts)*rps*60);
        double eb = 0.0;
        for(size_t i = 0; got && i < blades.size() && i + (size_t)off < sum.size(); ++i) eb = std::max(eb, std::fabs(blades[i] - sum[i + (size_t)off]));
        check(got && eb < 1e-12*big, fmt("the blades beside a permeable surface: with it, %.1e", eb/big));
        msg.str("");
        p.sound->write(".", long_end, &msg);
    }
    std::ifstream f("sound_tones.dat");
    std::string t;
    double es = 1e9, ec = 1e9;
    int rows = 0;
    while(std::getline(f, t))
    {
        std::istringstream q(t);
        std::string a, b;
        int h;
        double fr, x[11];
        if(t[0] == '#' || !(q >> a >> b >> h >> fr)) continue;
        int m = 0;
        while(m < 11 && q >> x[m]) ++m;
        if(a != "H2" || m != 11) continue;
        ++rows;
        auto z = [&](int i) {return std::polar(x[i], x[i + 1]*deg);};
        if(h == 1) {es = std::abs(z(0) + z(2) + z(7) - z(4))/x[4]; ec = std::abs(z(9) - z(7))/x[7];}
    }
    f.close();
    check(rows == 1 && es < 1e-3 && ec < 0.02 && msg.str().find("with the cavity as volumes") != std::string::npos && msg.str().find("WARNING") == std::string::npos,
          fmt("sound_tones.dat: %.0f harmonic, sum of the parts %.1e, as volumes %.1e", rows, es, ec));
    std::ifstream f2("sound_H2.dat");
    double most = 0.0, off = 0.0;
    int lines = 0;
    while(std::getline(f2, t))
    {
        std::istringstream q(t);
        double x[6];
        int m = 0;
        while(m < 6 && q >> x[m]) ++m;
        if(t[0] == '#' || m != 6) continue;
        ++lines;
        most = std::max(most, std::fabs(x[5]));
        off = std::max(off, std::fabs(x[1] + x[2] + x[3] - x[5]));
    }
    f2.close();
    check(lines > 50 && off < 1e-6*most, fmt("sound_H2.dat: the sum without the volumes, %.1e", off/most));
    // too few angles for the blade rate; a file that is not there; unsteady sound without a cavity has no more columns
    write_cavity(1e-4, 20);
    {
        coral_case p;
        p.msg_out = &msg; p.m.msg = &msg;
        p.read_string(case_text("ground", long_end, "", w1), ".");
        timeint tp(p.run.ti);
        tp.initialize(p.m, 0.0);
        tp.advance(p.m, 0.0, dt);
        msg.str("");
        p.sound->write(".", dt, &msg);
        check(msg.str().find("WARNING P: the file of the cavity has 4.5 angles") != std::string::npos, "angles 20 degrees apart: a warning");
    }
    auto read = [&](const std::string &x) {coral_case c; c.check_only = true; c.msg_out = &msg; c.m.msg = &msg; c.read_string(x, ".");};
    check(throws([&] {read(case_text("ground", end, "", "coral_prop_test_wake.txt cavity none.txt"));}, "none.txt"), "a cavity file that is not there: an error");
    for(const char *q : {"sound_tones.dat", "sound_H1.dat", "sound_H2.dat", "sound_H1_S.dat", "sound_H2_S.dat", "sound_permeable.dat", "coral_prop_test_wake.txt", "coral_prop_test_wake2.txt", "coral_prop_test_left.txt", cavity_file}) std::remove(q);
}

// ---- a cavity where the pressure falls to that of vapour

// linear theory of a flat plate with a partial cavity of length l (Acosta): sigma/(2 alpha)
static double acosta(double l) {return (2.0 - l + 2.0*std::sqrt(1.0 - l))/std::sqrt(l*(1.0 - l));}

struct cavity_section
{
    wing w;
    std::unique_ptr<prop_vapour> q;
    Vec3 U;
    double top = 0.0, balance = 0.0;                            // largest volume, error of its balance
    double edge = 0.0, linear = 0.0;                            // at the trailing edge: difference of the pressures while the cavity is short;
                                                                // jump of phi against that in the wake at the end
    int bad = 0;
    // surface: p = pv on the surface of the cavity, not on the section below it. both: also cavities on the face
    cavity_section(int nc, double t, double alpha, double sigma, double d, int n, bool surface=false, bool both=false)
    {
        std::vector<double> rows;
        for(int i = 0; i <= n + 10; ++i) rows.push_back(i*d);
        w.make(nc, 400.0, [&](double x) {return naca(x, t);}, rows, true);
        U = Vec3(std::cos(alpha), 0.0, std::sin(alpha));
        const std::vector<std::vector<Vec3>> V(1, std::vector<Vec3>(w.b.panels(), U));
        w.b.steady(V[0]);
        double low = 0.0, last = 0.0;
        for(int i = both ? 0 : nc; i < 2*nc; ++i) low = std::min(low, w.b.pressure(3*i + 1, 0));
        w.b.start(d, 1);
        q = std::make_unique<prop_vapour>(w.b, both);
        q->surface = surface;
        for(int i = 1; i <= n; ++i)
        {
            const double x = std::min(1.0, i*d/3.0), g = x*x*x*(10.0 + x*(6.0*x - 15.0));
            q->limit.setConstant((1.0 - g)*1.05*low - g*0.5*sigma);
            w.b.step(V, MatX(), *q);
            bad += !q->converged();
            const double v = q->volume(0);
            top = std::max(top, v);
            balance = std::max(balance, std::fabs(v - last - d*(q->rate(0) - q->open(0))));
            last = v;
            if(length() < 0.5) edge = std::max(edge, std::fabs(w.b.pressure(1, 0) - w.b.pressure(6*nc - 2, 0)));
        }
        linear = std::fabs(w.b.phi()(6*nc - 2, 0) - w.b.phi()(1, 0) - w.b.jump()(1, 0));
    }
    double length() const {return q->area(0)/(3.0*w.span);}     // over the chord
    double circulation() const {return 2.0*w.b.jump()(1, 0);}   // lift coefficients
    // of the middle strip: pressures, and with the momentum of the sources (steady)
    std::pair<Vec3, Vec3> force() const
    {
        Vec3 P = 2.0*w.force(), M = Vec3::Zero();
        for(int c = 1; c < q->cells(); c += 3) M += 2.0*q->source(c, 0)*q->size(c)/w.span*w.b.velocity(q->panel(c), 0);
        return {P, P - M};
    }
};

static void test_vapour()
{
    std::cout<<"a computed cavity"<<std::endl;
    // a flat plate, nearly: length and lift
    {
        double l[2], c[2];
        int bad = 0;
        const double a = 0.3*deg;
        for(int i = 0; i < 2; ++i)
        {
            const cavity_section x(i ? 80 : 40, 0.0003, a, 16.0*a, 0.1, 100);
            l[i] = x.length();
            c[i] = x.circulation()/a;
            bad += x.bad;
        }
        double e = 0.0, f = 0.7;                                // the length of the theory
        for(int i = 0; i < 60; ++i) (acosta(0.5*(e + f)) > 8.0 ? e : f) = 0.5*(e + f);
        const double want = M_PI*(1.0 + 1.0/std::sqrt(1.0 - e));
        check(bad == 0 && std::fabs(l[1]/e - 1.0) < 0.1 && std::fabs(l[1]/e - 1.0) < 0.5*std::fabs(l[0]/e - 1.0),
              fmt("plate, sigma/(2 alpha) 8: length %.4f, with 40 panels %.4f (linear theory %.4f)", l[1], l[0], e));
        check(std::fabs(c[1]/want - 1.0) < 0.035 && std::fabs(c[1]/want - 1.0) < std::fabs(c[0]/want - 1.0), fmt("lift slope %.3f, with 40 panels %.3f (linear theory %.3f, without a cavity %.3f)", c[1], c[0], want, 2.0*M_PI));
    }
    // a thick section with a closed cavity: pressure on it, balance of the volume, forces
    {
        const double a = 4.0*deg;
        const cavity_section x(48, 0.04, a, 1.2, 0.1, 100);
        const auto f = x.force();
        const Vec3 L(-x.U(2), 0.0, x.U(0));
        double e = 0.0, h = 1e9, ahead = 0.0;
        int n = 0;
        for(int c = 1; c < x.q->cells(); c += 3)
        {
            const double t = x.q->volume(c, 0);
            if(x.q->covered(c, 0) > 0.0) h = std::min(h, t);
            // edges with a covered cell on both sides, not the first and the last; the pressure of the panel method without its q^2
            auto p = [&](int i) {const double q = x.q->source(i, 0); return x.w.b.pressure(x.q->panel(i), 0) + 0.5*q*q - x.q->limit(i, 0);};
            if(c > 6 && x.q->covered(std::min(c + 9, x.q->cells() - 2), 0) == 1.0 && x.q->covered(c - 6, 0) == 1.0) {e += std::pow(0.5*(p(c) + p(c - 3)), 2); ++n;}
            if(x.q->covered(c, 0) == 0.0) ahead = std::min(ahead, p(c));
        }
        e = n ? std::sqrt(e/n) : 1e9;
        check(x.bad == 0 && n > 8 && e < 0.03*0.6 && ahead > -0.03 && h > 0.0, fmt("cavity of length %.3f: p - pv over sigma q %.4f at %.0f edges, elsewhere not below %.3f", x.length(), e/0.6, n, ahead/0.6));
        check(x.edge < 1e-5, fmt("equal pressures at the trailing edge while it grows: %.1e", x.edge));
        check(x.balance < 1e-7*x.top && x.q->open(0) == 0.0, fmt("change of the volume = sum of the sources, error %.1e of the volume", x.balance/x.top));
        const double c = x.circulation(), cp = f.first.dot(L), cm = f.second.dot(L), d = f.second.dot(x.U), dp = f.first.dot(x.U);
        check(std::fabs(cm/c - 1.0) < 0.03 && cp > 1.1*c && std::fabs(d) < 0.001 && dp > 0.015,
              fmt("lift %.4f by the circulation, %.4f with the momentum of the sources, %.4f by the pressures; drag %.5f, by the pressures %.4f (exact: 0)", c, cm, cp, d, dp));
    }
    // p = pv on the surface of the cavity. A solver of its own, that moves the surface until it stands still, has 0.3014 and 0.00727 of the chord
    // at this sigma (acoustics/validation/05b_surface_and_face)
    {
        const cavity_section x(80, 0.04, 4.0*deg, 1.1077, 0.1, 100, true), y(80, 0.04, 4.0*deg, 1.1077, 0.1, 100);
        const double l = 0.3014, V = 0.007271, v = x.q->volume(0)/(3.0*x.w.span);
        check(x.bad + y.bad == 0 && std::fabs(x.length()/l - 1.0) < 0.06 && y.length() > 1.25*l && std::fabs(v/V - 1.0) < 0.12,
              fmt("p = pv on the surface of the cavity: length %.4f, volume %.5f (the surface moved: 0.3014, 0.00727); on the section below it: length %.4f", x.length(), v, y.length()));
        check(x.balance < 1e-7*x.top, fmt("change of the volume = sum of the sources, error %.1e of the volume", x.balance/x.top));
    }
    // on the face at minus the angle as on the back
    for(int k = 0; k < 2; ++k)
    {
        const cavity_section x(40, 0.04, 4.0*deg, 1.4, 0.1, 60, k == 0, true), y(40, 0.04, -4.0*deg, 1.4, 0.1, 60, k == 0, true);
        double e = 0.0, m = 0.0, other = 0.0;
        for(int c = 0; c < x.q->cells(); ++c)
        {
            const bool face = c%6 >= 3;
            const int o = face ? c - 3 : c + 3;
            e = std::max(e, std::fabs(x.q->volume(c, 0) - y.q->volume(o, 0)));
            m = std::max(m, x.q->volume(c, 0));
            if(face) other = std::max({other, x.q->volume(c, 0), y.q->volume(o, 0)});
        }
        check(x.bad + y.bad == 0 && m > 0.0 && e < 1e-9*m && other == 0.0, fmt("on the face at -4 degrees as on the back at 4 degrees: %.1e of the volume of a cell", e/m));
    }
    // longer than the section: what leaves it at the trailing edge
    {
        cavity_section x(28, 0.04, 4.0*deg, 0.5, 0.1, 100);
        check(x.bad == 0 && x.q->open(0) > 0.0 && x.balance < 1e-7*x.top, fmt("open at the trailing edge: rate %.2f, leaves it %.2f, balance %.1e of the volume", x.q->rate(0), x.q->open(0), x.balance/x.top));
        check(x.linear < 1e-6, fmt("then the linear condition there: jump in the wake against that on the body %.1e", x.linear));
        // the pressure rises, the cavity is gone in one step: in this step still the linear condition, for the blow of the collapse equal pressures
        // may have no solution (a blade in a wake, the strip beside the cavity: KT 0.10 for 0.16 and no step after it right); then equal pressures
        const double before = x.length();
        x.q->limit.setConstant(-100.0);
        const std::vector<std::vector<Vec3>> V(1, std::vector<Vec3>(x.w.b.panels(), x.U));
        double linear[2], edge[2];
        for(int i = 0; i < 2; ++i)
        {
            x.w.b.step(V, MatX(), *x.q);
            linear[i] = std::fabs(x.w.b.phi()(6*28 - 2, 0) - x.w.b.phi()(1, 0) - x.w.b.jump()(1, 0));
            edge[i] = std::fabs(x.w.b.pressure(1, 0) - x.w.b.pressure(6*28 - 2, 0));
        }
        check(before > 0.9 && x.length() == 0.0 && x.q->converged() && linear[0] < 1e-6 && linear[1] > 1e-4 && edge[1] < 1e-5,
              fmt("it collapses in one step: the linear condition still, %.1e, difference of the pressures %.2f; a step later %.1e, %.1e", linear[0], edge[0], linear[1], edge[1]));
    }

    const prop_geometry g = e779a();
    const double n = 11.79, V0 = 0.88*n*g.D, R = 0.5*g.D, D3 = std::pow(g.D, 3), om = 2.0*M_PI*n;
    prop_settings s;
    s.nc = 16; s.ns = 9; s.nh = 5; s.steps = 60; s.revs = 1.5; s.far = 2.0;
    prop_settings::vapour_settings v;
    v.gravity.setZero();
    // uniform inflow: the same on all blades; its sound
    {
        v.pressure = 0.5*s.rho*1.4*n*n*g.D*g.D;
        s.vapour = v;
        propeller p(g, s, true);
        p.start([&](const Vec3&) {return Vec3(V0, 0.0, 0.0);}, n);
        const std::vector<Vec3> X = {Vec3(0.0, 0.0, 2.0*R), Vec3(0.0, 3.0*R, 0.0), Vec3(-1.0*R, 0.0, 2.0*R), Vec3(0.0, 0.0, 5.0*R)};
        const std::vector<int> cp = p.cavity_panels();
        const int m = s.steps/g.blades, N = 180;
        fwh_kernel k(1.0e5, s.rho, p.dt());
        k.add_surface(fwh_surface::impermeable, (int)p.surface().size());
        k.add_surface(fwh_surface::transpiration, (int)cp.size());
        for(const Vec3 &x : X) k.add_observer(x);
        k.set_medium_velocity(Vec3(V0, 0.0, 0.0));
        std::vector<std::vector<double>> ph(X.size()), ad(X.size());
        int bad = 0;
        double first = 0.0;
        for(int i = 0; i < N; ++i)
        {
            p.step();
            bad += !p.vapour()->converged();
            if(i == 1) first = p.cavity_volume(0);
            const std::vector<prop_surface> x = p.surface();
            std::vector<fwh_panel> q;
            auto put = [&](const prop_surface &y) {q.emplace_back(); q.back().y = y.y; q.back().v = y.v; q.back().n = y.n; q.back().dS = y.dS; q.back().p = y.p; q.back().u = y.u;};
            for(const prop_surface &y : x) put(y);
            for(int j : cp) put(x[(size_t)j]);
            k.step(p.time(), q);
            if(i >= N - m - 5) for(size_t o = 0; o < X.size(); ++o) {const Vec3 u = p.velocity(X[o]); ph[o].push_back(p.potential(X[o])); ad[o].push_back(V0*u(0) + 0.5*u.squaredNorm());}
        }
        // over the last period, without the drift of a flow that still settles
        auto tone = [&](const std::vector<double> &x, double t0)
        {
            cd a = 0.0;
            const double slope = (x.back() - x[x.size() - 1 - m])/m;
            for(size_t i = x.size() - m; i < x.size(); ++i) a += 2.0/m*(x[i] - slope*(double)i)*std::polar(1.0, -om*g.blades*(t0 + (double)i*p.dt()));
            return a;
        };
        double e2 = 0.0, e1 = 1e9, eb = 0.0;
        for(size_t o = 0; o < X.size(); ++o)
        {
            std::vector<double> B;
            for(size_t i = 2; i + 2 < ph[o].size(); ++i) B.push_back(-s.rho*((ph[o][i - 2] - 8.0*ph[o][i - 1] + 8.0*ph[o][i + 1] - ph[o][i + 2])/(12.0*p.dt()) + ad[o][i]));
            const cd b = tone(B, p.time() - (double)(ph[o].size() - 3)*p.dt());
            double from, to;
            k.complete_range((int)o, from, to);
            const long i0 = (long)std::floor(from/k.dt()) + 1, i1 = (long)std::floor(to/k.dt() + 1e-9);
            cd a[2];
            for(int q = 0; q < 4; ++q)
            {
                const std::vector<double> x = k.signal((int)o, q/2, q%2);
                a[q/2] += tone(std::vector<double>(x.begin() + (i0 - k.first_index()), x.begin() + (i1 - k.first_index() + 1)), i0*k.dt());
            }
            e1 = std::min(e1, std::abs(a[0] - b)/std::abs(b));
            e2 = std::max(e2, std::abs(a[0] + a[1] - b)/std::abs(b));
        }
        for(int b = 1; b < g.blades; ++b) eb = std::max(eb, std::fabs(p.cavity_volume(b)/p.cavity_volume(0) - 1.0));
        // phi on the blades against the potential of all panels just outside of them: all influences are in it
        double ef = 0.0, mf = 0.0;
        for(int i = 0; i < 2*s.nc*s.ns; ++i)
        {
            const prop_panel &y = p.flow().panel()[(size_t)i];
            const int r = i/s.ns;
            if(r < 2 || r > 2*s.nc - 3 || std::abs(r - s.nc) < 4 || i%s.ns == s.ns - 1) continue;           // edges
            ef = std::max(ef, std::fabs(p.flow().potential(y.c + 0.01*std::sqrt(y.S)*y.n) - p.flow().phi()(i, 0)));
            mf = std::max(mf, std::fabs(p.flow().phi()(i, 0)));
        }
        check(ef < 0.0025*mf, fmt("phi on the blades against the potential of all panels just outside of them: %.4f", ef/mf));
        prop_settings dry = s;
        dry.vapour.reset();
        propeller d(g, dry);
        d.steady(V0, n);
        Vec3 F = Vec3::Zero();
        for(int b = 0; b < g.blades; ++b) F += p.cavity_force(b);
        const double q0 = s.rho*n*n*std::pow(g.D, 4), kd = d.KT(), k1 = -p.blades().F(0)/q0, k2 = k1 - F(0)/q0;
        check(std::fabs(k1/kd - 1.0) < 0.02 && k2 > 1.03*kd, fmt("KT without a cavity %.4f, with it %.4f, by the pressures alone %.4f", kd, k1, k2));
        check(bad == 0 && first == 0.0 && p.cavity_volume(0) > 1e-5*D3 && eb < 1e-6, fmt("propeller in uniform inflow, sigma_n 1.4: volume over D^3 %.2e, none at the start, blades differ by %.0e", p.cavity_volume(0)/D3, eb));
        check(e2 < 0.06 && e1 > 2.0*e2, fmt("its sound against Bernoulli's pressure at four points: %.4f; without the part of the cavity %.3f or more", e2, e1));
        // what the sources of a strip give more than leaves it goes to the next ones: with the flow across, and none of it is lost
        double side = 0.0, all = 0.0, flow = 0.0;
        for(int j = 0; j < p.vapour()->strips(); ++j) {const double x = p.vapour()->lump(0, j).Vt - p.vapour()->open(0, j); side = std::max(side, std::fabs(x)); all += x; flow += p.vapour()->open(0, j);}
        check(side > 0.05*flow && std::fabs(all) < 0.1*side, fmt("flow from strip to strip %.2f of what leaves the blade, their sum %.1e", side/flow, all/flow));
        int covered = 0;
        for(int c = 0; c < p.vapour()->cells(); ++c) if(p.vapour()->covered(c, 0) > 0.0) covered = std::max(covered, c%s.ns + 1);
        check(p.vapour()->tip == 1 && covered == s.ns - 1, "none on the last strip at the tip");
    }
    // with gravity: larger at the top
    {
        v.gravity = Vec3(0.0, 0.0, -9.81);
        v.pressure = 0.5*s.rho*1.4*n*n*g.D*g.D;
        s.vapour = v;
        propeller p(g, s, true);
        p.start([&](const Vec3&) {return Vec3(V0, 0.0, 0.0);}, n);
        double a[2] = {0.0, 0.0};
        for(int i = 0; i < 120; ++i)
        {
            p.step();
            for(int b = 0; i >= 60 && b < g.blades; ++b) {const double c = std::cos(p.angle(b)); if(std::fabs(c) > 0.99) a[c < 0.0] += p.cavity_volume(b);}
        }
        check(a[0] > 1.2*a[1], fmt("with gravity: volume at the top %.2f of that at the bottom", a[0]/a[1]));
        v.gravity.setZero();
    }
    // oblique inflow, short steps. A pressure without cavities: the wetted flow, step by step (the circulations need more than one of Newton's
    // steps; their error grew from step to step); with cavities: none by the blow of the start (without care at step 1), every step solved
    {
        prop_settings t;
        t.nc = 12; t.ns = 8; t.nh = 5; t.steps = 240; t.revs = 1.0; t.far = 2.0; t.rho = 998.0;
        const double J = 0.71, a = 12.0*M_PI/180.0, V = J*n*g.D;
        auto oblique = [&](const Vec3&) {return Vec3(V*std::cos(a), 0.0, V*std::sin(a));};
        propeller w(g, t, true);
        prop_settings::vapour_settings x;
        x.pressure = 0.5*t.rho*30.0*n*n*g.D*g.D;
        t.vapour = x;
        propeller c(g, t, true);
        x.pressure = 0.5*t.rho*0.8*n*n*g.D*g.D;
        t.vapour = x;
        t.steps = 120;
        propeller d(g, t, true);
        w.start(oblique, n);
        c.start(oblique, n);
        d.start([&](const Vec3&) {return Vec3(n*g.D*std::cos(20.0*M_PI/180.0), 0.0, n*g.D*std::sin(20.0*M_PI/180.0));}, n);
        double e = 0.0, early = 0.0, late = 0.0;
        int bad_ = 0;
        for(int i = 1; i <= 120; ++i)
        {
            d.step();
            if(i <= 90)
            {
                w.step();
                c.step();
                e = std::max(e, std::fabs(c.KT()/w.KT() - 1.0));
            }
            bad_ += !d.vapour()->converged();
            double q = 0.0;
            for(int b = 0; b < g.blades; ++b) q += d.cavity_volume(b);
            (i <= 6 ? early : late) = std::max(i <= 6 ? early : late, q);
        }
        check(e < 1e-6, fmt("oblique inflow, 240 steps per revolution, no cavity: KT differs from the wetted one by %.1e at most", e));
        check(bad_ == 0 && early == 0.0 && late > 0.0, fmt("with cavities: every step solved, volume over D^3 in the first twentieth of a revolution %.0e, then up to %.1e", early/D3, late/D3));
    }
    // ends of cavities whose solution is at the edge of a cell: Newton's method went to and fro over it there. The same with the condition on the
    // surface: a step without a solution keeps that of a condition between the blade and the surface, and counts as not converged
    for(int z = 0; z < 4; ++z)
    {
        const int q = z%2;
        prop_settings t;
        t.nc = q ? 16 : 24; t.ns = q ? 9 : 12; t.nh = 6; t.steps = q ? 48 : 60; t.revs = 2.0; t.rho = 998.0; t.nu = 1.01e-6;
        const double J = q ? 0.88 : 0.77, sn = q ? 0.82 : 1.783, m = 36.0;
        prop_settings::vapour_settings w;
        w.pressure = 0.5*t.rho*sn*m*m*g.D*g.D;
        w.surface = w.face = z > 1;
        t.vapour = w;
        propeller p(g, t, true);
        p.start([&](const Vec3&) {return Vec3(J*m*g.D, 0.0, 0.0);}, m);
        int bad_ = 0, most = 0;
        double left = 0.0;
        for(int i = 0; i < (q ? 45 : 106); ++i) {p.step(); bad_ += !p.vapour()->converged(); most = std::max(most, p.vapour()->newton_steps()); left = std::max(left, p.vapour()->residual());}
        if(z < 2) check(bad_ == 0 && most < 150, fmt("J %.2f, sigma_n %.2f: every step solved, at most %.0f iterations", J, sn, most));
        else check(bad_ <= 1 && left < 1e-6, fmt("on the surface: %.0f steps kept a condition nearer to the blade, at most %.0f iterations, largest error left %.0e", bad_, most, left));
    }
    // lightly loaded: the cavities are on the face; a strip has them on one side, and none leaves the blade steeper than 45 degrees. On the PPTC
    // the first cell of the last strip was a jet, 13 times steeper, and its momentum a thrust (KT 0.29 from 0.16)
    for(int z = 0; z < 2; ++z)
    {
        prop_geometry h = g;
        std::string msg;
        if(z) check(h.read("coral_prop_pptc.txt", msg), "the PPTC");
        prop_settings t;
        t.nc = z ? 28 : 16; t.ns = z ? 12 : 9; t.nh = 6; t.steps = 40; t.revs = 2.0; t.rho = 998.0; t.nu = 1e-6;
        const double m = 25.0, J = z ? 1.448 : 1.18, R1 = 0.5*h.D;
        prop_settings::vapour_settings x;
        x.gravity.setZero();
        x.pressure = 0.5*t.rho*(z ? 2.0 : 1.2)*m*m*h.D*h.D;
        t.vapour = x;
        propeller p(h, t, true);
        p.start([&](const Vec3&) {return Vec3(J*m*h.D, 0.0, 0.0);}, m);
        const double k0 = p.KT();
        double steep = 0.0, k = 0.0, area[2] = {0.0, 0.0};
        int bad_ = 0, both = 0;
        for(int i = 0; i < 42; ++i)
        {
            p.step();
            const prop_vapour &q = *p.vapour();
            const int nl = q.strips();
            bad_ += !q.converged();
            k = std::max(k, std::fabs(p.KT() - k0));
            for(int j = 0; j < nl; ++j)
                for(int c = j; c < q.cells(); c += nl) if(q.covered(c, 0) > 0.0) {steep = std::max(steep, q.source(c, 0)/q.velocity(c, 0).norm()); break;}
            for(int j = 0; j < t.ns; ++j)
            {
                bool on[2] = {false, false};
                for(int c = 0; c < q.cells(); ++c) if(c%t.ns == j && q.covered(c, 0) > 0.0) on[c%nl >= t.ns] = true;
                both += on[0] && on[1];
            }
            if(i == 41) for(int c = 0; c < q.cells(); ++c) area[c%nl >= t.ns] += q.size(c)*q.covered(c, 0)/R1/R1;
        }
        check(bad_ == 0 && both == 0 && area[1] > 0.05 && area[1] > 5.0*area[0] && steep < 1.1, fmt((std::string(z ? "PPTC" : "E779A") + ", J %.2f: every step solved, area on the face over R^2 %.4f, on the back %.4f, steepest %.2f").c_str(), J, area[1], area[0], steep));
        check(k < 0.012, fmt("its thrust: KT %.4f without a cavity, at most %.4f from it", k0, k));
    }
    // in a wake field: grows and goes with every blade in turn, no negative thickness, forces and lumps
    {
        write_wake("coral_prop_test_wake.txt");
        prop_inflow w;
        std::string msg;
        check(w.read("coral_prop_test_wake.txt", msg), "a wake field");
        v.pressure = 0.5*s.rho*1.0*n*n*g.D*g.D;
        s.vapour = v;
        propeller p(g, s, true);
        p.start([&](const Vec3 &X) {return Vec3(V0*w.at(X, R));}, n);
        const int q = s.steps/g.blades, N = 135;
        int bad = 0, two = 0;
        double low = 0.0, high = 0.0, el = 0.0, ml = 0.0, ep = 0.0, open = 0.0, ec = 0.0, mc = 0.0, eb = 0.0;
        std::vector<Vec3> mom(3*g.blades, Vec3::Zero());        // in the cavities of a blade, the last three steps
        std::vector<std::vector<double>> V(N);
        for(int i = 0; i < N; ++i)
        {
            p.step();
            const prop_vapour &x = *p.vapour();
            const int nl = x.strips();
            bad += !x.converged();
            for(int b = 0; b < g.blades; ++b)
            {
                V[(size_t)i].push_back(p.cavity_volume(b));
                open = std::max(open, x.open(b));
                for(int c = 0; c < x.cells(); ++c)
                {
                    const double h = x.volume(c, b)/x.size(c);
                    low = std::min(low, h);
                    high = std::max(high, h);
                }
                for(int j = 0; j < nl; ++j)
                {
                    int parts = 0;
                    for(int c = j; c < x.cells(); c += nl) parts += x.covered(c, b) > 0.0 && (c < nl || x.covered(c - nl, b) == 0.0);
                    two += parts > 1;
                }
            }
            double vol = 0.0, rate = 0.0;
            for(const prop_volume &y : p.cavities()) {vol += y.V; rate += y.Vt;}
            for(int b = 0; b < g.blades; ++b) {vol -= p.cavity_volume(b); rate -= p.cavity_rate(b);}
            el = std::max(el, std::max(std::fabs(vol), std::fabs(rate)*p.dt()));
            ml = std::max(ml, p.cavity_volume(0));
            // forces: pressures on the blade minus the momentum that the sources and what leaves the cavities take, plus that of the cavities
            const std::vector<prop_surface> y = p.surface();
            for(int b = 0; b < g.blades; ++b)
            {
                const int all = p.flow().panels();
                Vec3 out = Vec3::Zero(), now = Vec3::Zero(), P = Vec3::Zero();
                for(int j = 0; j < 2*s.nc*s.ns; ++j) P -= y[(size_t)(b*all + j)].p*(turn(p.angle(b))*p.flow().panel()[(size_t)j].a);
                for(int c = 0; c < x.cells(); ++c)
                {
                    const prop_surface &z = y[(size_t)(b*all + x.panel(c))];
                    const Vec3 &u = z.u;
                    out += s.rho*x.source(c, b)*x.size(c)*u;
                    now += s.rho*x.volume(c, b)*u;
                    if(c >= x.cells() - nl) out -= s.rho*x.open(b, c%nl)*(z.v + turn(p.angle(b))*x.velocity(c, b));
                }
                const Vec3 want = out - (1.5*now - 2.0*mom[3*b] + 0.5*mom[3*b + 1])/p.dt();
                mom[3*b + 1] = mom[3*b];
                mom[3*b] = now;
                ec = std::max(ec, (p.cavity_force(b) - want).norm());
                mc = std::max(mc, want.norm());
                const prop_load_sum q = p.blade(b);
                eb = std::max(eb, (q.F - q.Ff - P + want).norm());
            }
            // a quarter of a revolution later the next blade is there
            if(i >= N - 10) for(int b = 0; b < g.blades; ++b) ep = std::max(ep, std::fabs(V[(size_t)i][b] - V[(size_t)(i - q)][(b + 1)%g.blades]));
        }
        double most = 0.0, least = 1e9;
        for(int i = N - s.steps; i < N; ++i) {most = std::max(most, V[(size_t)i][0]); least = std::min(least, V[(size_t)i][0]);}
        check(bad == 0 && most > 1e-5*D3 && least < 0.2*most, fmt("in a wake field: volume of a blade over D^3 from %.1e to %.1e, every step solved", least/D3, most/D3));
        check(ec < 1e-9*mc && eb < 1e-9*mc, fmt("forces of the cavities and of the blades from pressures and momentum: %.1e %.1e of %.1f N", ec/mc, eb/mc, mc));
        check(ep < 0.03*most, fmt("every blade the same a quarter of a revolution later: %.1e of the largest volume", ep/most));
        check(low > -0.01*high && two > 10 && open > 0.0, fmt("lowest thickness %.1e of the largest; cavities in two parts on %.0f strips", low/high, two));
        check(el < 1e-14 + 1e-12*ml, "volumes and rates of the strips add up to those of the blades");
        std::remove("coral_prop_test_wake.txt");
    }
    // smooth blades: none where the layer is laminar and attached, although the pressure is below that of vapour (coral_prop_vapour.h). The strips
    // and the begin from the layers of a propeller without cavities; with next to no viscosity nearly as with rough ones
    {
        prop_settings t;
        t.nc = 32; t.ns = 8; t.nh = 5; t.steps = 40; t.revs = 1.0; t.far = 2.0; t.rho = 998.0; t.nu = 1.01e-6;
        const double J = 0.71, m = 36.0;
        const auto inflow = [&](const Vec3&) {return Vec3(J*m*g.D, 0.0, 0.0);};
        propeller w(g, t, true);
        w.start(inflow, m);
        const std::vector<prop_strip> S = w.strips(true);
        prop_settings::vapour_settings x;
        x.gravity.setZero();
        x.pressure = 0.5*t.rho*1.764*m*m*g.D*g.D;
        const double nu[3] = {t.nu, t.nu, 1e-12};
        std::vector<int> begin[3];
        double area[3], KT[3];
        int bad_ = 0;
        for(int i = 0; i < 3; ++i)
        {
            x.smooth = i > 0;
            t.nu = nu[i];
            t.vapour = x;
            propeller c(g, t, true);
            c.start(inflow, m);
            for(int k = 0; k < 48; ++k) {c.step(); bad_ += !c.vapour()->converged();}
            const prop_vapour &q = *c.vapour();
            begin[i].assign(t.ns, -1);
            for(int j = 0; j < t.ns; ++j) for(int e = q.rows() - 1; e >= 0; --e) if(q.covered(e*q.strips() + j, 0) > 0.0) begin[i][j] = e;
            area[i] = q.area(0);
            KT[i] = c.KT();
        }
        int wrong = 0, held = 0, there = 0, near = 0;
        for(int j = 0; j < t.ns; ++j)
        {
            const prop_layer &a = S[(size_t)(j*g.blades)].layer[1];
            if(begin[0][j] < 0) {wrong += begin[1][j] >= 0; continue;}
            near += std::abs(begin[2][j] - begin[0][j]) <= 1;
            ++there;
            if(begin[1][j] < 0) {++held; continue;}
            // the way along the chord to the first cell with a cavity; the layer begins ahead of the nose
            const double at = 0.5*(1.0 - std::cos(M_PI*begin[1][j]/t.nc))*S[(size_t)(j*g.blades)].chord;
            wrong += !a.turbulent() || at < a.start - 0.03*S[(size_t)(j*g.blades)].chord;
        }
        check(bad_ == 0 && wrong == 0 && held >= 2 && there > held && area[1] < 0.6*area[0], fmt("smooth blades: a cavity on %.0f strips, on %.0f with rough ones; area %.2f of theirs", there - held, there, area[1]/area[0]));
        // the layer turns behind the lowest pressure even then: the smallest cavity, four cells long, does not find its two edges any more
        check(near >= there - 1 && std::fabs(area[2]/area[0] - 1.0) < 0.1 && std::fabs(KT[2]/KT[0] - 1.0) < 0.02, fmt("with next to no viscosity nearly as rough ones: %.0f of %.0f strips begin there, area %.3f, KT %.4f of theirs", near, there, area[2]/area[0], KT[2]/KT[0]));
        t.nu = 0.0;
        check(throws([&] {propeller p(g, t, true);}, "viscosity"), "smooth without a viscosity: an error");
    }
    // what cannot be
    prop_settings z = s;
    z.cavity = std::make_shared<prop_cavity>();
    check(throws([&] {propeller p(g, z, true);}, "given") && throws([&] {propeller p(g, s, false);}, "in time"), "with a given cavity too, or steady: errors");
}

// through the input: gravity, directions, left-handed, a ship, threads, restart, sound
static void test_vapour_load()
{
    std::cout<<"a computed cavity as a load"<<std::endl;
    write_wake("coral_prop_test_wake.txt");
    write_wake("coral_prop_test_wake2.txt", true);
    {
        std::ifstream f("coral_prop_e779a.txt");
        std::stringstream t;
        t << f.rdbuf();
        std::string x = t.str();
        x.replace(x.find("rotation right"), 14, "rotation left");
        std::ofstream("coral_prop_test_left.txt") << x;
    }
    const double D = e779a().D, end = 1.6/rps;
    const std::string c = " cavitation " + std::to_string(0.5*1000.0*0.9*rps*rps*D*D), w1 = "coral_prop_test_wake.txt" + c, w2 = "coral_prop_test_wake2.txt" + c, G = "gravity 0 0 -9.81\n";
    auto channel = [](const result &r, size_t j) {std::vector<double> x; for(const auto &v : r.v) x.push_back(v[j]); return x;};
    const result a = run(case_text("ground", end, G, w1), end), b1 = run(case_text("ground", end, "gravity 0 -9.81 0\n", w1), end), b = run(case_text("ground", end, "gravity -9.81 0 0\n", w1 + " downstream 0 1 0"), end), l = run(case_text("ground", end, G, w2, "coral_prop_test_left.txt", 1.0), end),
                 o = run(case_text("ground", end, "", w1), end), s = run(case_text("ship", end, "", w1), end);
    const int nt = threads();
    set_threads(1);
    const result one = run(case_text("ground", 0.8/rps, G, w1), 0.8/rps);
    set_threads(nt);
    // thrust ... flux are 0 to 8; volume, rate, area, steps not solved, swept part of the disc
    const std::vector<double> V = channel(a, 9), A = channel(a, 11);
    const double top = *std::max_element(V.begin(), V.end()), area = *std::max_element(A.begin(), A.end());
    check(a.v[0].size() == 14 && top > 1e-5*D*D*D && area > 0.001*D*D && a.v.back()[12] == 0.0, fmt("channels: volume over D^3 up to %.1e, area over D^2 %.3f, all steps solved", top/(D*D*D), area/(D*D)));
    double dg = 0.0;
    {const std::vector<double> x = channel(o, 9); dg = differ(V, x);}
    check(differ(channel(b1, 9), channel(b, 9)) < 1e-9 && differ(channel(b1, 0), channel(b, 0)) < 1e-9 && differ(V, channel(b, 9)) > 0.01 && dg > 0.01,
          fmt("shaft and gravity turned: the same, %.1e; without gravity not, %.2f", differ(channel(b1, 9), channel(b, 9)), dg));
    check(differ(V, channel(l, 9)) < 1e-6 && differ(channel(a, 0), channel(l, 0)) < 1e-6 && differ(a.s2, l.s2) < 1e-6, fmt("left-handed: the mirror image, volume %.1e, sound %.1e", differ(V, channel(l, 9)), differ(a.s2, l.s2)));
    check(differ(channel(o, 9), channel(s, 9)) < 1e-4 && differ(channel(o, 0), channel(s, 0)) < 1e-4, fmt("on a ship in water at rest as in a tunnel: volume %.1e", differ(channel(o, 9), channel(s, 9))));
    check(differ(std::vector<double>(V.begin(), V.begin() + (long)one.v.size()), channel(one, 9)) == 0.0, "one thread: the same to the last digit");
    // restart with cavities on the blades, while the pressure still falls and later; on smooth ones
    for(int at : {16, 22, 23})
    {
        const std::string wx = at == 23 ? w1 + " smooth" : w1;
        std::ostringstream msg;
        coral_case p, r;
        for(coral_case *q : {&p, &r}) {q->msg_out = &msg; q->m.msg = &msg; q->read_string(case_text("ground", end, G, wx), ".");}
        timeint tp(p.run.ti), tr(r.run.ti);
        tp.initialize(p.m, 0.0);
        tr.initialize(r.m, 0.0);
        const double dt = p.run.dt;
        std::vector<double> st, x, y;
        size_t k = 0;
        double v0 = 0.0;
        for(int i = 0; i < 32; ++i)
        {
            if(i == at) {tp.save_state(st); p.m.save_state(st); v0 = a.v[(size_t)at - 1][9];}
            tp.advance(p.m, i*dt, dt);
        }
        const bool ok = tr.load_state(r.m, st, k) && r.m.load_state(st, k) && k == st.size();
        for(int i = at; i < 32; ++i) tr.advance(r.m, i*dt, dt);
        for(const auto &q : p.m.load_list) if(dynamic_cast<const prop_load*>(q.get())) q->channel_values(p.m, 32*dt, x);
        for(const auto &q : r.m.load_list) if(dynamic_cast<const prop_load*>(q.get())) q->channel_values(r.m, 32*dt, y);
        check(ok && v0 > 0.01*top && differ(x, y) < 1e-12, fmt("restart after %.1f revolutions with cavities on the blades: channels %.1e", at/20.0, differ(x, y)));
        if(at == 16) continue;
        // the sound: a part of its own, in the sum, no limit by the angles of a file
        std::vector<double> q[4], sum;
        double t0;
        bool got = p.sound->signal(1, -1, -1, t0, sum);
        for(int i = 0; i < 4; ++i) got = p.sound->signal(1, 0, i, t0, q[i]) && got;
        double e = 0.0, big = 0.0, ev = 0.0, mc = 0.0;
        for(size_t i = 0; got && i < sum.size(); ++i)
        {
            e = std::max(e, std::fabs(sum[i] - q[0][i] - q[1][i] - q[2][i]));
            big = std::max(big, std::fabs(sum[i]));
            if(i < 10) continue;
            ev = std::max(ev, std::fabs(q[2][i] - q[3][i]));
            mc = std::max(mc, std::fabs(q[2][i]));
        }
        check(got && e < 1e-12*big && mc > 0.3*big && ev < 0.05*mc, fmt("sound: the cavity %.2f of the largest sum, as volumes %.3f off", mc/big, ev/mc));
        msg.str("");
        p.sound->write(".", 32*dt, &msg);
        check(msg.str().find("WARNING") == std::string::npos, "no warning about the angles of a file");
    }
    std::ostringstream msg;
    auto read = [&](const std::string &x) {coral_case q; q.check_only = true; q.msg_out = &msg; q.m.msg = &msg; q.read_string(x, ".");};
    write_cavity(1e-4);
    std::string inviscid = case_text("ground", end, "", w1 + " smooth");
    inviscid.replace(inviscid.find(" nu 1.1099e-6"), 13, " nu 0");
    check(throws([&] {read(case_text("ground", end, "", w1 + " cavity " + cavity_file));}, "not both") && throws([&] {read(case_text("ground", end, "", "coral_prop_test_wake.txt cavitation -5"));}, "positive")
          && throws([&] {read(case_text("ground", end, "", "coral_prop_test_wake.txt smooth"));}, "belongs") && throws([&] {read(inviscid);}, "viscosity"),
          "a given cavity too, a negative pressure, smooth without a cavity or without a viscosity: errors");
    for(const char *q : {"sound_tones.dat", "sound_H1.dat", "sound_H2.dat", "sound_H1_S.dat", "sound_H2_S.dat", "sound_permeable.dat", "coral_prop_test_wake.txt", "coral_prop_test_wake2.txt", "coral_prop_test_left.txt", cavity_file}) std::remove(q);
}

// the part of the disc that the blades sweep with a sheet cavity, and the empirical level that goes with it
static void test_swept()
{
    std::cout<<"the swept part of the disc, sound of sheet cavitation"<<std::endl;
    // a ring and a sector of a given cavity: from 0.6 R (nothing at that section itself) to the tip, 80 degrees to both sides of the top
    write_cavity(1e-4);
    prop_cavity c;
    std::string msg;
    c.read(cavity_file, msg);
    double e = 0.0;
    for(double a : {-79.0, -3.0, 0.0, 41.0, 79.5, 719.0}) for(double r : {0.3, 0.6, 0.65, 0.85, 1.0}) e = std::max(e, std::fabs(c.ring(0.2, r, a*deg) + c.ring(r, 1.0, a*deg) - 0.64) + std::fabs(c.ring(0.2, r, a*deg) - std::max(0.0, r*r - 0.36)));
    for(double a : {-80.5, 81.0, 180.0, 279.0}) e = std::max(e, c.ring(0.2, 1.0, a*deg));
    // as many angles as one likes: 160 of 360 degrees
    double mean = 0.0;
    for(int i = 0; i < 36000; ++i) mean += c.ring(0.2, 1.0, (i + 0.5)*0.01*deg)/36000;
    check(e < 1e-15 && std::fabs(mean - 0.64*160.0/360.0) < 1e-12, fmt("a given cavity from 0.6 R on within 80 degrees of the top: %.1e; over a revolution %.6f of the disc, by hand %.6f", e, mean, 0.64*160.0/360.0));
    // sections without a cavity between others and at the tip; the last section short of the tip
    {
        std::ofstream o("coral_prop_test_cavity2.txt");
        o << "angles 0 90 180 270\nsection 0.4\nlength 0.1 0.1 0.1 0.1\nthickness 0.01 0.01 0.01 0.01\nsection 0.5\nlength 0 0 0 0\nthickness 0 0 0 0\nsection 0.6\nlength 0 0 0 0\nthickness 0 0 0 0\n"
             "section 0.8\nlength 0.2 0.2 0.2 0.2\nthickness 0.01 0.01 0.01 0.01\n";
    }
    prop_cavity c2;
    const bool ok = c2.read("coral_prop_test_cavity2.txt", msg);
    check(ok && std::fabs(c2.ring(0.2, 1.0, 1.0) - (0.25 - 0.16 + 1.0 - 0.36)) < 1e-15 && std::fabs(c2.ring(0.45, 0.55, 1.0) - (0.25 - 0.45*0.45)) < 1e-15 && std::fabs(c2.ring(0.9, 1.0, 1.0) - 0.19) < 1e-15, "between two sections without a cavity there is none, beyond the last one as there");
    std::remove("coral_prop_test_cavity2.txt");

    // on the blades: the same ring, by the strips, whatever their number; the mean over a revolution by counting the angles
    const prop_geometry g = e779a();
    prop_settings s;
    s.nc = 8; s.ns = 7; s.nh = 4; s.align = 0; s.revs = 1.0; s.far = 1.0; s.steps = 40; s.rho = 1000.0;
    auto flow = [](const Vec3 &X) {return Vec3(3.0 - 1.5*std::exp(-2.0*std::pow(std::atan2(X(1), X(2)), 2)), 0.0, 0.0);};
    s.cavity = std::make_shared<prop_cavity>(c);
    propeller p(g, s, true);
    p.start(flow, 25.0);
    double part = 0.0, by = 0.0, apart = 0.0, sum = 0.0;
    for(int i = 0; i < 40; ++i)
    {
        p.step();
        for(int k = 0; k < 4; ++k) by += std::fabs(std::remainder(p.angle(k)/deg, 360.0)) < 80.0 ? 0.64/(4*40) : 0.0;
        double a = 0.0;
        for(const prop_strip &q : p.strips()) a += q.swept;
        for(int k = 0; k < 4; ++k) for(int j = 0; j < s.ns; ++j) sum = std::max(sum, p.swept(k, j));
        apart = std::max(apart, std::fabs(a - p.swept()));
        part += p.swept()/40;
    }
    s.cavity.reset();
    propeller none(g, s, true);
    none.start(flow, 25.0);
    none.step();
    check(std::fabs(part - by) < 1e-12 && apart < 1e-14 && sum < 0.64 && none.swept() == 0.0 && none.strips()[5].swept == 0.0, fmt("on the blades: over a revolution %.6f, by counting %.6f; its strips together %.0e", part, by, apart));

    // a computed cavity: the rings of the strips with a covered cell; the strips at the tip, that never have one, as the one beside them
    const double D = g.D;
    s.ns = 10;
    prop_settings::vapour_settings v;
    v.pressure = 0.5*1000.0*1.6*25.0*25.0*D*D;
    v.reach = 0.93;
    s.vapour = v;
    propeller q(g, s, true);
    q.start(flow, 25.0);
    double wrong = 0.0, least = 1.0, top = 0.0, all = 0.0;
    int split = 0, tips = 0;
    for(int i = 0; i < 80; ++i)
    {
        q.step();
        const prop_vapour &w = *q.vapour();
        double a = 0.0;
        for(int k = 0; k < 4; ++k)
        {
            std::vector<bool> on(s.ns, false);
            for(int n = 0; n < w.cells(); ++n) if(w.covered(n, k) > 0.0) on[n%s.ns] = true;
            for(int j = s.ns - w.tip; j < s.ns; ++j) {wrong += on[j]; on[j] = on[s.ns - 1 - w.tip]; tips += on[j];}
            for(int j = 0; j < s.ns; ++j)
            {
                // radii from the strips of the sound: middle and span
                const prop_strip x = q.strips()[(size_t)j*4 + k];
                const double r0 = (x.r - 0.5*x.span)/g.tip_radius(), r1 = (x.r + 0.5*x.span)/g.tip_radius(), want = on[j] ? r1*r1 - r0*r0 : 0.0;
                wrong = std::max({wrong, std::fabs(q.swept(k, j) - want), std::fabs(x.swept - want/4.0)});
                a += want/4.0;
                split += j > 0 && on[j] != on[j - 1];
            }
        }
        wrong = std::max(wrong, std::fabs(a - q.swept()));
        if(i < 40) continue;
        all += q.swept()/40;
        least = std::min(least, q.swept());
        top = std::max(top, q.swept());
    }
    check(q.vapour()->tip == 2 && wrong < 1e-13 && split > 20 && tips > 20 && all > 0.02 && all < 0.8 && top > least, fmt("a computed cavity: the rings of the strips with a covered cell, %.0e; %.3f of the disc, between %.3f and %.3f, "
          "two strips at the tip as the one beside them", wrong, all, least, top));

    // a run: the level by hand from the strips; far away that of the formula for the part of the channel
    write_wake("coral_prop_test_wake.txt");
    write_wake("coral_prop_test_wake2.txt", true);
    {
        std::ifstream f("coral_prop_e779a.txt");
        std::stringstream t;
        t << f.rdbuf();
        std::string x = t.str();
        x.replace(x.find("rotation right"), 14, "rotation left");
        std::ofstream("coral_prop_test_left.txt") << x;
    }
    auto text = [&](const std::string &body, const std::string &cavity, const std::string &lines, double end=1.0, int steps=60, const std::string &geo="coral_prop_e779a.txt", const std::string &wake="coral_prop_test_wake.txt", int per=20)
    {
        std::ostringstream o;
        o.precision(15);
        o << "gravity 0 0 0\nrho 1000\ntime dt " << 1.0/(rps*per) << " end " << end << "\n";
        const bool ship = body != "ground";
        if(ship) o << "body ship mass 1e9 inertia 1e9 1e9 1e9 velocity " << Va << " 0 0\n";
        o << "propeller P body " << body << " file " << geo << " hub 0 0 0 rps " << rps << " nu 1.1099e-6 steps " << steps << " panels 6 6 4 wake_length 1 1 wake_field " << wake << cavity;
        if(!ship) o << " speed " << Va;
        o << "\nacoustics c0 1500 from 0.09\n" << lines << "\nacoustic_observer H 20 0 -30" << (ship ? " moving ship" : "") << "\n";
        return o.str();
    };
    struct heard {std::vector<double> S; double part, kept, times; std::string log;};
    std::vector<double> edges;
    for(int i = 0; i <= 10; ++i) edges.push_back(2000.0*std::pow(5.0, i/10.0));
    auto hear = [&](const std::string &t, int steps, bool files=false, int per=20)
    {
        std::ostringstream out;
        coral_case r;
        r.msg_out = &out;
        r.m.msg = &out;
        r.read_string(t, ".");
        timeint ti(r.run.ti);
        ti.initialize(r.m, 0.0);
        heard h;
        h.part = 0.0;
        for(int i = 0; i < steps; ++i)
        {
            if(!ti.advance(r.m, i*r.run.dt, r.run.dt)) throw std::runtime_error("step failed");
            std::vector<double> v;
            for(const auto &l : r.m.load_list) if(dynamic_cast<const prop_load*>(l.get())) {l->channel_values(r.m, (i + 1)*r.run.dt, v); break;}
            if(i >= steps - per) h.part += v.back()/per;
        }
        std::vector<std::string> names;
        r.m.load_list.back()->channel_names(names);
        if(names.back() != "P_cavity_swept") h.part = -1.0;
        double t0;
        std::vector<double> x;
        r.sound->signal(0, -1, -1, t0, x);
        const double t1 = t0 + (x.size() - 1.0)*r.sound->dt();
        h.S = r.sound->broadband(0, 0, 0, t1 - 1.0/rps, t1, edges);
        h.kept = r.sound->swept(0);
        h.times = (double)r.sound->strips(0).size();
        if(files) r.sound->write(".", steps*r.run.dt, &out);
        h.log = out.str();
        return h;
    };
    auto dB = [](const std::vector<double> &a, const std::vector<double> &b) {double d = a.empty() || a.size() != b.size() ? 1e9 : 0.0; for(size_t i = 0; i < a.size() && i < b.size(); ++i) d = std::max(d, std::fabs(10.0*std::log10(a[i]/b[i]))); return d;};
    const std::string given = std::string(" cavity ") + cavity_file, line = "acoustic_broadband P cavitation";
    // far from the propeller against its size: 1300 = 20^2 + 30^2; steps of 6 degrees, four blades 90 degrees apart
    auto level = [&](double a, bool thruster)
    {
        std::vector<double> S;
        for(size_t i = 0; i + 1 < edges.size(); ++i)
        {
            const double f = std::sqrt(edges[i]*edges[i + 1]), q = 4.0*std::pow(D, 4)*std::pow(rps, 3)*a;
            S.push_back(1e-12*std::pow(10.0, thruster ? 13.3 : 16.3)*q/(thruster ? f : f*f)/1300.0);
        }
        return S;
    };
    const heard a = hear(text("ground", given, line), 60), b = hear(text("ground", given, line + " thruster from 1500"), 60), sh = hear(text("ship", given, line), 60);
    double count = 0.0;
    for(int i = 0; i < 60; ++i) count += std::fabs(std::remainder(6.0*i, 360.0)) < 80.0 ? 0.64/60 : 0.0;
    check(std::fabs(a.kept - count) < 1e-12 && dB(a.S, level(count, false)) < 0.02 && dB(b.S, level(count, true)) < 0.02 && dB(a.S, sh.S) < 0.02 && std::fabs(sh.kept - count) < 1e-9,
          fmt("a run with a given cavity: %.4f of the disc; %.4f dB from the formula by hand, that for thrusters %.4f dB; on a ship %.4f dB", a.kept, dB(a.S, level(count, false)), dB(b.S, level(count, true)), dB(a.S, sh.S)));
    const std::string vapour = " cavitation " + std::to_string(0.5*1000.0*0.9*rps*rps*D*D);
    // the last of five revolutions
    auto last = [](std::string t, double revs=4.0) {return t.replace(t.find("from 0.09"), 9, "from " + std::to_string(revs/rps + 1e-5));};
    const heard d = hear(last(text("ground", vapour, line, 1.0, 24, "coral_prop_e779a.txt", "coral_prop_test_wake.txt", 24)), 120, false, 24);
    const heard l = hear(last(text("ground", vapour, line, 1.0, 24, "coral_prop_test_left.txt", "coral_prop_test_wake2.txt", 24)), 120, false, 24);
    check(d.part > 0.01 && std::fabs(d.kept - d.part) < 1e-12 && dB(d.S, level(d.part, false)) < 0.03 && std::fabs(l.kept - d.kept) < 1e-12,
          fmt("a computed one: %.4f of the disc, by the channel %.4f; %.4f dB from the formula; left-handed %.0e", d.kept, d.part, dB(d.S, level(d.part, false)), l.kept - d.kept));
    // while the cavity still changes: only the time of the tones
    const heard two = hear(last(text("ground", vapour, line, 1.0, 24, "coral_prop_e779a.txt", "coral_prop_test_wake.txt", 24), 1.0), 48, false, 24);
    check(two.times > 30.0 && std::fabs(two.kept - two.part) < 1e-12 && std::fabs(two.part - d.part) > 1e-3, fmt("the second revolution: %.4f, by the channel %.4f; %.0f times are kept", two.kept, two.part, two.times));
    // all steps are kept, for the cavity begins and ends at an angle; a long run keeps fewer
    const heard lg = hear(text("ground", given, line, 9.0, 24), 20*25);
    double c24 = 0.0;
    for(int i = 0; i < 24; ++i) c24 += std::fabs(std::remainder(15.0*i, 360.0)) < 80.0 ? 0.64/24 : 0.0;
    const heard fine = hear(text("ground", given, line, 1.0, 120), 40);
    double c120 = 0.0;
    for(int i = 0; i < 120; ++i) c120 += std::fabs(std::remainder(3.0*i, 360.0)) < 80.0 ? 0.64/120 : 0.0;
    check(lg.times < 400.0 && std::fabs(lg.kept/c24 - 1.0) < 0.05 && std::fabs(fine.kept - c120) < 1e-12, fmt("the angles that are kept, 120 steps: %.4f of the disc, all steps %.4f; %.0f times of 25 revolutions with 24 steps: %.4f, all steps %.4f",
          fine.kept, c120, lg.times, lg.kept, c24));

    // the files: with turbulence, in columns of their own; the sum; nothing below the lowest frequency
    {
        const heard w = hear(text("ground", given, "acoustic_broadband P turbulence 0.1 0.02 to 5000\n" + line + " from 400 to 9000"), 60, true);
        std::ifstream f("sound_broadband.dat");
        std::string t;
        double worst = 0.0;
        int head = 0, below = 0, above = 0;
        while(std::getline(f, t))
        {
            if(t[0] == '#') {head += t.find("P, cavitation: EMPIRICAL") != std::string::npos && t.find("a = 0.288 of") != std::string::npos && t.find("below 354.8 Hz") != std::string::npos; head += t.find("turbulence[Pa^2] level[dB] cavitation[Pa^2] level[dB] tones") != std::string::npos; continue;}
            std::istringstream i(t);
            std::string o, name, l1, l2, l3, l4;
            double fc, f0, f1, tu, ca, to, tot;
            i >> o >> name >> fc >> f0 >> f1 >> tu >> l1 >> ca >> l2 >> to >> l3 >> tot >> l4;
            worst = std::max(worst, std::fabs((tu + ca + to)/tot - 1.0));
            if(fc < 350.0) below += ca == 0.0 && l2 == "-inf";
            else {++above; worst = std::max(worst, std::fabs(ca/(1e4*4.0*std::pow(D, 4)*std::pow(rps, 3)*0.288*std::pow(10.0, 0.3)*(1.0/f0 - 1.0/f1)/1300.0) - 1.0)*1e-3);}
        }
        check(head == 2 && below == 9 && above == 15 && worst < 1e-5 && w.log.find("cavitation empirical") != std::string::npos, fmt("sound_broadband.dat: turbulence + cavitation + tones = total, the bands by hand, %.1e; %.0f bands below the lowest frequency without it, %.0f with", worst, below, above));
        for(const char *n : {"sound_tones.dat", "sound_H.dat", "sound_broadband.dat", "sound_broadband_density.dat"}) std::remove(n);
    }

    // input
    std::ostringstream out;
    auto read = [&](const std::string &cavity, const std::string &x, const std::string &word)
    {
        coral_case r;
        r.msg_out = &out;
        r.m.msg = &out;
        try {r.read_string(text("ground", cavity, x), ".");}
        catch(const std::exception &y) {return std::string(y.what()).find(word) != std::string::npos;}
        return false;
    };
    check(read("", line, "no cavity") && read(given, line + " turbulence 0.1 0.02", "one mechanism") && read(given, line + " from 0", "from") && read(given, line + " from 3000 to 2000", "lowest") && read(given, line + " thruster to 5000", "lowest")
          && read(given, line + "\n" + line + " thruster", "there already") && read(given, line + " thrusters", "thrusters") && read(given, "acoustic_broadband Q cavitation", "'Q'"), "errors of the input name what is wrong");
    {
        coral_case r;
        r.check_only = true;
        r.msg_out = &out;
        r.m.msg = &out;
        r.read_string(text("ground", given, line + " thruster from 5000 to 15000"), ".");
    }
    for(const char *n : {"coral_prop_test_wake.txt", "coral_prop_test_wake2.txt", "coral_prop_test_left.txt", cavity_file}) std::remove(n);
}

// ---- turbulence in the inflow

// the vortex from the tips in a run: its circulation, the hump by hand, the total with the sheet
static void test_tip_vortex()
{
    std::cout<<"sound of the vortex from the tips"<<std::endl;
    write_wake("coral_prop_test_wake.txt");
    std::string msg;
    prop_geometry g;
    g.read("coral_prop_e779a.txt", msg);
    const double D = g.D, tip = 0.95*0.5*D;
    // steady: at the middle of a strip that of its panels, straight between two of them; the circulation bound to the blades makes the thrust
    prop_settings s;
    s.nc = 10; s.ns = 12; s.nh = 5; s.align = 0; s.revs = 1.0; s.far = 1.0;
    propeller q(g, s);
    q.steady(0.71*rps*D, rps);
    const std::vector<prop_strip> a = q.strips();
    const MatX &jump = q.flow().jump();
    double e = 0.0, T = 0.0;
    for(int j = 0; j < s.ns; ++j)
    {
        const prop_strip &x = a[j*g.blades];
        e = std::max(e, std::fabs(q.circulation(x.r) - jump(j, 0)));
        if(j + 1 < s.ns) e = std::max(e, std::fabs(q.circulation(0.5*(x.r + a[(j + 1)*g.blades].r)) - 0.5*(jump(j, 0) + jump(j + 1, 0))));
        T += g.blades*jump(j, 0)*2.0*M_PI*rps*x.r*x.span/(rps*rps*std::pow(D, 4));
    }
    check(e < 1e-12 && T > 1.0*q.KT() && T < 1.35*q.KT(), fmt("circulation of the strips %.0e; thrust of vortices with it without the velocity they make: %.2f of that of the panels", e, T/q.KT()));

    // of a run with sheets: the circulation of the flow without them, the same as in a run that has none; the first one does not see it; restart
    {
        prop_settings::vapour_settings v;
        v.pressure = 0.5*1000.0*0.9*rps*rps*D*D;
        v.gravity.setZero();
        prop_settings u;
        u.nc = 8; u.ns = 6; u.nh = 4; u.steps = 24; u.revs = 1.0; u.far = 1.0; u.rho = 1000.0;
        prop_settings c = u;
        c.vapour = v;
        std::string m;
        prop_inflow wf;
        if(!wf.read("coral_prop_test_wake.txt", m)) throw std::runtime_error(m);
        auto in = [&](const Vec3 &X) {return Vec3(wf.at(X, 0.5*D)*Va);};
        propeller dry(g, u, true), a(g, c, true), b(g, c, true), r(g, c, true);
        a.keep_wetted();
        r.keep_wetted();
        dry.start(in, rps);
        a.start(in, rps);
        b.start(in, rps);
        double same = 0.0, other = 0.0, first = 0.0, again = 0.0;
        std::vector<double> state;
        for(int i = 0; i < 40; ++i)
        {
            for(propeller *x : {&dry, &a, &b}) x->step();
            if(i >= 30) r.step();
            for(int k = 0; k < 4; ++k)
            {
                const double w = a.circulation(tip, k, true);
                same = std::max(same, std::fabs(w - dry.circulation(tip, k)));
                other = std::max(other, std::fabs(w/a.circulation(tip, k) - 1.0));
                first = std::max({first, std::fabs(a.circulation(tip, k) - b.circulation(tip, k)), (a.blade(k).F - b.blade(k).F).norm(), std::fabs(a.cavity_volume(k) - b.cavity_volume(k))});
                if(i >= 30) again = std::max({again, std::fabs(r.circulation(tip, k, true) - w), std::fabs(r.circulation(tip, k) - a.circulation(tip, k))});
            }
            if(i == 29)
            {
                state_out o{state};
                a.save(o);
                state_in q{state};
                if(!r.load(q, in)) throw std::runtime_error("restart");
            }
        }
        check(same == 0.0 && other > 0.02 && first == 0.0 && again == 0.0 && dry.circulation(tip, 1, true) == dry.circulation(tip, 1) && throws([&] {b.circulation(tip, 0, true);}),
              fmt("a run with sheets: circulation without them %.0e from that of a run that has none, up to %.0f %% from its own; its forces and sheets %.0e, after a restart %.0e", same, 100.0*other, first, again));
    }

    auto text = [&](const std::string &cavity, const std::string &lines, const std::string &wake=" wake_field coral_prop_test_wake.txt")
    {
        std::ostringstream o;
        o.precision(15);
        o << "gravity 0 0 0\nrho 1000\ntime dt " << 1.0/(rps*24) << " end 1\npropeller P body ground file coral_prop_e779a.txt hub 0 0 0 rps " << rps << " nu 1.1099e-6 steps 24 panels 6 6 4 wake_length 1 1" << wake << cavity
          << " speed " << Va << "\nacoustics c0 1500 from " << 1.0/rps + 1e-5 << "\n" << lines << "\nacoustic_observer H 20 0 -30\n";
        return o.str();
    };
    using row = std::map<std::string, double>;
    struct heard {std::vector<row> rows; sound_vortex v; double largest, mean, own, apart, sheets; bool last; std::string head, log;};
    auto hear = [&](const std::string &t)
    {
        std::ostringstream out;
        coral_case r;
        r.msg_out = &out;
        r.m.msg = &out;
        r.read_string(t, ".");
        timeint ti(r.run.ti);
        ti.initialize(r.m, 0.0);
        heard h;
        h.largest = h.mean = 0.0;
        const prop_load *l = nullptr;
        for(const auto &x : r.m.load_list) if(auto *w = dynamic_cast<const prop_load*>(x.get())) l = w;
        for(int i = 0; i < 48; ++i)
        {
            if(!ti.advance(r.m, i*r.run.dt, r.run.dt)) throw std::runtime_error("step failed");
            if(i >= 24) for(int k = 0; k < 4; ++k) {const double c = std::fabs(l->flow().circulation(tip, k)); h.largest = std::max(h.largest, c); h.mean += c/96.0;}
        }
        h.v = r.sound->vortex(0);
        // at the last time: on the last strip of every blade its own circulation
        const sound_strips &z = r.sound->strips(0).back();
        h.own = std::fabs(z.t - 48*r.run.dt);
        h.apart = h.sheets = 0.0;
        h.last = z.s.size() == 24;
        for(int i = 0; i < 24 && h.last; ++i)
        {
            const sound_strip &x = z.s[i];
            h.last = (x.vortex.chord > 0.0) == (i > 19) && x.place <= z.s[20].place;
            if(i < 20) continue;
            h.own = std::max(h.own, std::fabs(x.vortex.circulation - l->flow().circulation(tip, i - 20, true)));
            h.sheets = std::max(h.sheets, std::fabs(x.vortex.circulation/l->flow().circulation(tip, i - 20) - 1.0));
            h.apart = std::max(h.apart, std::fabs(x.vortex.circulation/z.s[20].vortex.circulation - 1.0));
        }
        r.sound->write(".", 48*r.run.dt, &out);
        h.log = out.str();
        std::ifstream f("sound_broadband.dat");
        std::string x;
        std::vector<std::string> names;
        while(std::getline(f, x))
        {
            std::istringstream i(x);
            std::string w;
            if(x[0] == '#')
            {
                h.head += x + "\n";
                if(x.rfind("# observer", 0) == 0) {names.clear(); i >> w; while(i >> w) names.push_back(w.substr(0, w.find('[')));}
                continue;
            }
            row q;
            for(size_t c = 0; i >> w; ++c) if(c > 1 && names[c] != "level") q[names[c]] = std::stod(w);
            h.rows.push_back(q);
        }
        for(const char *n : {"sound_tones.dat", "sound_H.dat", "sound_broadband.dat", "sound_broadband_density.dat"}) std::remove(n);
        return h;
    };
    const double Pa = 0.5*1000.0*1.6*rps*rps*D*D;
    const std::string line = "acoustic_broadband P tip_vortex", given = " pressure " + std::to_string(Pa), sheet = "acoustic_broadband P cavitation from 60", vapour = " cavitation " + std::to_string(Pa);
    // by hand in a wake: all blades with the strongest vortex of the revolution, four cells in a third octave; the observer at 1300^0.5 m
    const heard h = hear(text("", line + given + " inception 4 to 9000"));
    const vortex_noise w(4, D, rps, 1000.0, 1.1099e-6, Pa, 4.0);
    sound_vortex v;
    v.circulation = h.largest;
    v.chord = g.section(tip).chord;
    v.U = h.v.U;
    const vortex_noise::cavity c = w.of(v);
    double worst = 0.0;
    for(const row &r : h.rows)
    {
        const double f0 = r.at("from"), f1 = r.at("to");
        double S = 0.0;
        for(int i = 0; i < 4; ++i) {const double a = f0*std::pow(f1/f0, i/4.0), b = f0*std::pow(f1/f0, (i + 1)/4.0); S += (b - a)*vortex_noise::shape(std::sqrt(a*b)/c.f);}
        worst = std::max(worst, std::fabs(10.0*std::log10(r.at("tip_vortex")/(1e-12*std::pow(10.0, 0.1*c.level)*S/1300.0))));
        worst = std::max(worst, std::fabs((r.at("tip_vortex") + r.at("tones"))/r.at("total") - 1.0));
    }
    const double U = rps*D*std::hypot(Va/(rps*D), 0.95*M_PI);
    check(h.rows.size() > 12 && c.radius > 0.0 && worst < 0.03 && std::fabs(h.v.circulation/h.largest - 1.0) < 1e-12 && h.largest > 1.1*h.mean && std::fabs(h.v.U/U - 1.0) < 0.01 && h.v.chord == v.chord
          && h.last && h.own < 1e-12 && h.apart > 0.01 && h.log.find("empirical") != std::string::npos,
          fmt("a run in a wake: the bands by hand %.4f dB; the largest circulation, %.2f times the mean; velocity at the tip %.3f of that by hand", worst, h.largest/h.mean, h.v.U/U));

    // with a sheet: the larger one in every cell, in both orders of the lines
    // a small sheet at the tip, for this formula is far above the vortex of so slow a propeller
    std::ofstream(cavity_file) << "angles -60 -30 0 30 60\nsection 0.99\n  length 0 0 0 0 0\nsection 1.0\n  length 0 0.2 0.3 0.2 0\nvolume 0 1e-9 2e-9 1e-9 0\n";
    const std::string small = std::string(" cavity ") + cavity_file, half = " pressure " + std::to_string(0.9375*Pa) + " inception 15";
    const heard x = hear(text(small, line + half + " to 9000\n" + sheet)), y = hear(text(small, sheet + " to 9000\n" + line + half)), z = hear(text(vapour, line + " inception 4"));
    double both = 0.0, order = 0.0;
    int above = 0, under = 0, mixed = 0;
    for(size_t i = 0; i < x.rows.size() && x.rows.size() == y.rows.size(); ++i)
    {
        const double p = x.rows[i].at("tip_vortex"), r = x.rows[i].at("cavitation"), t = x.rows[i].at("total") - x.rows[i].at("tones");
        above += p > r;
        under += r > 0.0 && p < r;
        mixed += t > 1.001*std::max(p, r);
        both = std::max({both, std::max(p, r)/t - 1.0, t/(p + r) - 1.0});
        if(p > 4.0*r || r > 4.0*p) both = std::max(both, std::fabs(t/std::max(p, r) - 1.0));
        order = std::max(order, std::fabs(x.rows[i].at("total")/y.rows[i].at("total") - 1.0));
    }
    const double part = std::stod(x.head.substr(x.head.find(", a = ") + 6));
    check(above > 2 && under > 3 && part > 0.0 && mixed <= 2 && both < 1e-5 && order < 1e-6 && x.rows.size() == y.rows.size() && x.head.find("only the larger one") != std::string::npos && h.head.find("only the larger one") == std::string::npos
          && z.head.find("here 1.6:") != std::string::npos && x.head.find("here 1.5:") != std::string::npos,
          fmt("with a sheet on %.4f of the disc: the vortex is above it in %.0f bands, below it in %.0f; the total is the larger one, %.0e; the other order of the lines %.0e", part, above, under, both, order));
    check(z.last && z.own < 1e-12 && z.sheets > 0.01 && h.sheets == 0.0 && z.head.find("(without sheets)") != std::string::npos, fmt("with computed sheets the sound gets the circulation without them, %.0e; that with them is up to %.0f %% away", z.own, 100.0*z.sheets));

    // without a measured inception: by the Reynolds number; no cavity at a high pressure
    const heard n = hear(text("", line + given + "0", "")), o = hear(text("", line + given, ""));
    double zero = 0.0;
    for(const row &r : n.rows) zero += r.at("tip_vortex");
    check(zero == 0.0 && n.head.find("no cavity in it, no sound") != std::string::npos && o.head.find("of other propellers") != std::string::npos && h.head.find("from the given inception") != std::string::npos,
          "at ten times the pressure no cavity, no sound; the files say where the core is from");

    std::ostringstream out;
    auto read = [&](const std::string &cavity, const std::string &x, const std::string &word)
    {
        coral_case r;
        r.msg_out = &out;
        r.m.msg = &out;
        try {r.read_string(text(cavity, x), ".");}
        catch(const std::exception &y) {return std::string(y.what()).find(word) != std::string::npos;}
        return false;
    };
    std::string still = text("", line + given);
    still.replace(still.find("nu 1.1099e-6"), 12, "nu 0");
    auto error = [&](const std::string &t, const std::string &word)
    {
        coral_case r;
        r.msg_out = &out;
        r.m.msg = &out;
        try {r.read_string(t, ".");}
        catch(const std::exception &y) {return std::string(y.what()).find(word) != std::string::npos;}
        return false;
    };
    check(read("", line, "'pressure <Pa>' is required") && read(vapour, line + given, "has it already") && read("", line + " pressure 0", "pressure") && read("", line + given + " inception 0", "inception") && read("", line + given + "\n" + line + given, "there already")
          && read("", line + given + " cavitation", "one mechanism") && read("", line + given + " trailing_edge", "one mechanism") && read("", line + given + " begin 3", "begin") && read("", "acoustic_broadband Q tip_vortex" + given, "'Q'")
          && error(still, "viscosity"), "errors of the input name what is wrong");
    std::remove("coral_prop_test_wake.txt");
    std::remove(cavity_file);
}

static void test_turbulence()
{
    std::cout<<"synthetic turbulence"<<std::endl;
    // the field alone: length 0.1, waves down to 0.01
    {
        const double w = 2.0, L = 0.1, ke = 0.7468/L;
        const prop_turbulence a(w, L, 0.01), b(w, L, 0.01, 600, 2), c(w, L, 0.01, 600, 2);
        double all = 0.0, across = 0.0, f = 0.0, sum = 0.0;
        Mat3 R = Mat3::Zero();
        for(double x = std::log(1e-4*ke); x < std::log(1e7*ke); x += 1e-3) {const double k = std::exp(x), e = 1e-3*k*prop_turbulence::energy(k, w, L)/(1.5*w*w); all += e; if(k < 2.0*M_PI/0.01) sum += e;}
        for(int m = 0; m < a.waves(); ++m)
        {
            const Vec3 k = a.wave_number(m), u = a.amplitude(m);
            across = std::max(across, std::fabs(k.dot(u))/(k.norm()*u.norm()));
            R += 0.5/(w*w)*u*u.transpose();
            f += 0.5/(w*w)*u(0)*u(0)*std::cos(0.05*k(0));
        }
        // of von Karman's spectrum: f = 2^(2/3)/Gamma(1/3) (ke r)^(1/3) K_1/3(ke r)
        const double y = 0.05*ke;
        double K = 0.0;
        for(double x = 5e-4; x < 12.0; x += 1e-3) K += 1e-3*std::exp(-y*std::cosh(x))*std::cosh(x/3.0);
        const double exact = std::pow(2.0, 2.0/3.0)/std::tgamma(1.0/3.0)*std::cbrt(y)*K;
        const double even = std::max({std::fabs(R(0, 0)/a.resolved() - 1.0), std::fabs(R(1, 1)/a.resolved() - 1.0), std::fabs(R(2, 2)/a.resolved() - 1.0), std::fabs(R(0, 1)), std::fabs(R(0, 2)), std::fabs(R(1, 2))});
        check(std::fabs(all - 1.0) < 1e-3 && std::fabs(a.resolved() - sum) < 1e-3 && even < 0.02 && std::fabs(f - exact) < 0.05,
              fmt("the waves have %.4f of w^2, the spectrum %.4f; the same in all directions to %.3f; correlation half a length apart %.3f (von Karman %.3f)", a.resolved(), sum, even, f, exact));
        double same = 0.0, other = 0.0, turned = 0.0, div = 0.0, m2 = 0.0;
        const int n = 4000;
        for(int i = 0; i < n; ++i)
        {
            const Vec3 x(0.37*i, 0.11*i, -0.23*i), u = a.at(x);
            m2 += u.squaredNorm()/(3.0*n*w*w);
            same = std::max(same, (b.at(x) - c.at(x)).norm());
            other = std::max(other, (u - b.at(x)).norm());
            turned = std::max(turned, (u - a.at(-x)).norm());
            if(i%400) continue;
            Mat3 G;
            for(int k = 0; k < 3; ++k) G.col(k) = (a.at(x + 1e-5*Vec3::Unit(k)) - a.at(x - 1e-5*Vec3::Unit(k)))/2e-5;
            div = std::max(div, std::fabs(G.trace())/G.norm());
        }
        check(across < 1e-12 && div < 1e-4 && std::fabs(m2/a.resolved() - 1.0) < 0.05 && same == 0.0 && other > w && turned > w,
              fmt("no divergence: %.1e of the gradient; mean square at %.0f points %.3f of w^2; the same seed the same, another one other water", div, n, m2));
        check(throws([] {prop_turbulence(-1.0, 0.1, 0.01);}) && throws([] {prop_turbulence(1.0, 0.0, 0.01);}) && throws([] {prop_turbulence(1.0, 0.1, 0.0);}) && throws([] {prop_turbulence(1.0, 0.1, 0.01, 50);}) && throws([] {prop_turbulence(1.0, 0.01, 1.0);}),
              "velocity, length, shortest wave and number out of range: errors");
    }

    // short gusts on a wing: a quarter of the chord long
    {
        std::string t;
        double worst = 0.0;
        for(double k : {3.0, 12.0})
        {
            const double om = 2.0*k, T = 2.0*M_PI/om, w0 = 0.01;
            const int m = 40, cyc = (int)std::ceil(8.0/T);
            const double d = T/m;
            std::vector<double> rows;
            for(int i = 0; i <= (int)std::ceil(2.0/d); ++i) rows.push_back(i*d);
            wing w;
            w.make(28, 400.0, [](double x) {return naca(x, 0.02);}, rows, true);
            const int N = w.b.panels();
            w.b.steady(std::vector<Vec3>(N, Vec3::UnitX()));
            w.b.start(d, m, true);
            cd S = 0.0;
            for(int i = 1; i <= cyc*m; ++i)
            {
                std::vector<Vec3> V(N);
                for(int q = 0; q < N; ++q) V[q] = Vec3(1.0, 0.0, w0*std::cos(om*(i*d - w.b.panel()[q].c(0) + 0.5)));
                w.b.step({V});
                if(i > (cyc - 1)*m) S += 2.0/m*2.0*w.force()(2)*std::polar(1.0, -om*i*d)/(2.0*M_PI*w0);
            }
            const cd J(::j0(k), -::j1(k)), E = J*theodorsen(k) + cd(0.0, ::j1(k));
            const double e = 20.0*std::log10(std::abs(S)/std::abs(E));
            worst = std::max(worst, std::fabs(e));
            t += fmt(" k %.0f: %.4f (%.4f, %+.2f dB)", k, std::abs(S), std::abs(E), e);
        }
        check(worst < 1.0, "short gusts, lift over 2 pi w0 (Sears):" + t);
    }

    // a gust on the blades: nothing new flows through the closed surface, twice the gust twice the change, water that is only faster as such
    {
        const prop_geometry g = e779a();
        prop_settings s;
        s.nc = 10; s.ns = 6; s.nh = 4; s.revs = 1.0; s.far = 2.0; s.steps = 60; s.nu = 0.0;
        const double n = 25.0, V0 = 0.71*n*g.D;
        const prop_turbulence tu(0.02*V0, 0.1*g.D, 0.05*g.D);
        double f[4] = {}, net = 0.0, change = 0.0;
        std::vector<double> T[4];
        for(int i = 0; i < 4; ++i)
        {
            propeller p(g, s, true);
            p.start([&](const Vec3&) {return Vec3(V0, 0.0, 0.0);}, n);
            if(i) p.set_gust([&](const Vec3 &X) {return i < 3 ? Vec3((double)i*tu.at(X - Vec3(V0*p.time(), 0.0, 0.0))) : Vec3(0.02*V0, 0.0, 0.0);});
            for(int k = 0; k < 90; ++k)
            {
                p.step();
                T[i].push_back(-p.blades().F(0));
                if(!i) f[0] = std::max(f[0], std::fabs(p.flow().flux()));
                else if(i == 1) net = std::max(net, std::fabs(p.flow().flux() - f[0]));
            }
        }
        double e = 0.0;
        for(size_t k = 0; k < 90; ++k) {change = std::max(change, std::fabs(T[1][k] - T[0][k])); e = std::max(e, std::fabs(T[2][k] - 2.0*T[1][k] + T[0][k]));}
        propeller q(g, s, true);
        q.start([&](const Vec3&) {return Vec3(1.02*V0, 0.0, 0.0);}, n);
        const double slope = -q.blades().F(0) - T[0].back(), got = T[3].back() - T[0].back();
        // every blade where it is, in its own axes: a shear and a flow across, once as a gust, once as the inflow
        auto part = [&](const Vec3 &X) {return Vec3(0.05*V0*Vec3(X(2)/g.tip_radius(), 0.0, 0.5));};
        double eb = 0.0, mb = 0.0;
        propeller a(g, s, true), b(g, s, true);
        a.start([&](const Vec3&) {return Vec3(V0, 0.0, 0.0);}, n);
        a.set_gust(part);
        b.start([&](const Vec3 &X) {return Vec3(Vec3(V0, 0.0, 0.0) + part(X));}, n);
        for(int k = 0; k < 90; ++k)
        {
            a.step();
            b.step();
            if(k < 60) continue;
            for(int i = 0; i < 2; ++i) {eb = std::max(eb, std::fabs(a.blade(i).F(0) - b.blade(i).F(0))); mb = std::max(mb, std::fabs(b.blade(i).F(0) + 0.25*T[0].back()));}
        }
        check(mb > 0.01*T[0].back() && eb < 0.1*mb, fmt("a shear and a flow across as a gust and as the inflow: thrust of a blade changes by up to %.2f N, %.2f N apart", mb, eb));
        check(change > 0.01*T[0].back() && e < 0.05*change, fmt("turbulence of 2 %% of the speed: thrust %.2f N, change up to %.2f N; twice of it: twice the change to %.1e", T[0].back(), change, e/change));
        check(std::fabs(got/slope - 1.0) < 0.1, fmt("a gust that is the same everywhere: thrust %+.3f N, an inflow with it %+.3f N", got, slope));
        check(net < 1e-3*0.02*V0*M_PI*g.tip_radius()*g.tip_radius(), fmt("what flows through the blades and the hub changes by %.1e of the gust through the disc", net/(0.02*V0*M_PI*g.tip_radius()*g.tip_radius())));
    }

    // as a load: 120 steps, tunnel, ship, left-handed
    write_wake("coral_prop_test_wake.txt");
    write_wake("coral_prop_test_wake2.txt", true);
    {
        std::ifstream f("coral_prop_e779a.txt");
        std::stringstream t;
        t << f.rdbuf();
        std::string x = t.str();
        x.replace(x.find("rotation right"), 14, "rotation left");
        std::ofstream("coral_prop_test_left.txt") << x;
    }
    const double w = 0.1, L = 0.02;
    auto text = [&](const std::string &body, const std::string &more, const std::string &lines="", const std::string &wake="coral_prop_test_wake.txt", const std::string &geo="coral_prop_e779a.txt", double y=-1.0)
    {
        std::ostringstream o;
        o.precision(15);
        o << "gravity 0 0 0\nrho 1000\ntime dt " << 1.0/(rps*40) << " end 1\n";
        const bool ship = body != "ground";
        if(ship) o << "body ship mass 1e9 inertia 1e9 1e9 1e9 velocity " << Va << " 0 0\n";
        o << "propeller P body " << body << " file " << geo << " hub 0 0 0 rps " << rps << " nu 1.1099e-6 steps 120 panels 8 6 4 wake_length 1 1 wake_field " << wake;
        if(!ship) o << " speed " << Va;
        o << more << "\nacoustics c0 1500 from 0.17\n" << lines << "acoustic_observer H 1 " << y << " -3" << (ship ? " moving ship" : "") << "\n";
        return o.str();
    };
    auto load_of = [](const coral_case &c, int k=0) {for(const auto &q : c.m.load_list) if(auto *l = dynamic_cast<const prop_load*>(q.get()); l && k-- == 0) return l; return (const prop_load*)nullptr;};
    struct turned {std::vector<double> T, Y, p; double t0 = 0.0;};
    // a from step on, from a saved state if there is one
    auto go = [&](coral_case &c, const std::string &t, int steps, std::ostream &out, std::vector<double> *state=nullptr, int at=0, bool from=false)
    {
        c.msg_out = &out;
        c.m.msg = &out;
        c.read_string(t, ".");
        timeint ti(c.run.ti);
        ti.initialize(c.m, 0.0);
        if(size_t k = 0; from && !(ti.load_state(c.m, *state, k) && c.m.load_state(*state, k))) throw std::runtime_error("state");
        turned r;
        for(int i = from ? at : 0; i < steps; ++i)
        {
            if(state && !from && i == at) {ti.save_state(*state); c.m.save_state(*state);}
            if(!ti.advance(c.m, i*c.run.dt, c.run.dt)) throw std::runtime_error("step failed");
            std::vector<double> v;
            load_of(c)->channel_values(c.m, (i + 1)*c.run.dt, v);
            r.T.push_back(v[0]);
            r.Y.push_back(v[5]);
        }
        if(c.sound) c.sound->signal(0, -1, -1, r.t0, r.p);
        return r;
    };
    const std::string tu = " turbulence 0.1 0.02";
    std::ostringstream out;
    std::vector<double> state;
    coral_case c0, c1, c2, c3, c4, c5;
    const turned calm = go(c0, text("ground", ""), 60, out), a = go(c1, text("ground", tu), 60, out), ship = go(c2, text("ship", tu), 60, out);
    double shake = 0.0, side = 0.0, off = 0.0;
    for(size_t k = 0; k < a.T.size(); ++k) shake = std::max(shake, std::fabs(a.T[k] - calm.T[k]));
    check(shake > 0.01*calm.T.back() && differ(a.T, ship.T) < 1e-6 && differ(a.p, ship.p) < 1e-5, fmt("as a load: thrust %.2f N, shaken by up to %.2f N; on a ship as in a tunnel: thrust %.1e, sound %.1e", calm.T.back(), shake, differ(a.T, ship.T), differ(a.p, ship.p)));
    // by hand: the ramp of the first revolution, the drift with the mean speed of the wake field, the shortest wave
    {
        const prop_load &l = *load_of(c1);
        const prop_geometry &g = l.flow().geometry();
        prop_inflow wake;
        std::string msg;
        wake.read("coral_prop_test_wake.txt", msg);
        wake.free_of_divergence(true, 2.0);
        const double R = g.tip_radius(), mean = Va*wake.mean(g.root_radius()/R, 1.0), U = std::hypot(mean, 1.4*M_PI*rps*R);
        const double top = std::min({12.0*rps, U/(M_PI*(R - g.root_radius())/6.0), U/(1.5*M_PI*g.section(0.7*R).chord/8.0)});
        const prop_turbulence q(w, L, 0.5*U/top);
        prop_settings s = l.settings().flow;
        propeller p(g, s, true);
        p.start([&](const Vec3 &X) {return Vec3(Va*wake.at(X, R));}, rps);
        p.set_gust([&](const Vec3 &X) {const double x = std::min(1.0, p.time()*rps); return Vec3(x*x*x*(10.0 + x*(6.0*x - 15.0))*q.at(X - Vec3(mean*p.time(), 0.0, 0.0)));});
        double e = 0.0;
        for(int k = 0; k < 60; ++k)
        {
            double T = 0.0;
            for(int i = 0; i < 3; ++i) {p.step(); T -= p.blades().F(0)/3.0;}
            e = std::max(e, std::fabs(T - a.T[k])/shake);
        }
        check(e < 1e-6 && std::fabs(l.turbulence_top()/top - 1.0) < 1e-12 && std::fabs(l.turbulence()->shortest()/q.shortest() - 1.0) < 1e-12, fmt("the same by hand: %.1e of the shaking; resolved up to %.1f Hz, %.1f blade rates, waves longer than %.1f mm", e, top, top/(4.0*rps), 1e3*q.shortest()));
    }
    // the mirror image; a restart
    {
        const turned left = go(c3, text("ground", tu, "", "coral_prop_test_wake2.txt", "coral_prop_test_left.txt", 1.0), 60, out);
        for(size_t k = 0; k < a.Y.size(); ++k) {side = std::max(side, std::fabs(a.Y[k] + left.Y[k])); off = std::max(off, std::fabs(a.Y[k]));}
        check(differ(a.T, left.T) < 1e-9 && side < 1e-9*off && differ(a.p, left.p) < 1e-9, fmt("left-handed: the mirror image, thrust %.1e, side force %.1e, sound %.1e", differ(a.T, left.T), side/off, differ(a.p, left.p)));
        // a ship of 100 kg: the speed changes; the steps set the shortest wave, not the panels
        std::string light = text("ship", tu);
        light.replace(light.find("mass 1e9"), 8, "mass 100");
        light.replace(light.find("steps 120"), 9, "steps 60");
        coral_case c6;
        const turned full = go(c6, light, 60, out, &state, 30), again = go(c4, light, 60, out, &state, 30, true);
        const double d = differ(std::vector<double>(full.T.begin() + 30, full.T.end()), again.T), faster = c6.m.body(0).v(0)/Va - 1.0;
        std::vector<double> less(state.begin(), state.begin() + 40);
        check(d < 1e-12 && faster > 0.005 && load_of(c6)->turbulence_top() == 6.0*rps && load_of(c4)->turbulence()->shortest() == load_of(c6)->turbulence()->shortest()
              && throws([&] {coral_case q; go(q, light, 60, out, &less, 30, true);}, "state"), fmt("restart in the first revolution, a ship that gets faster by %.1f %%: thrust %.1e", 100.0*faster, d));
        const int nt = threads();
        set_threads(1);
        const turned one = go(c5, text("ground", tu), 10, out);
        set_threads(nt);
        check(differ(std::vector<double>(a.T.begin(), a.T.begin() + 10), one.T) == 0.0, "one thread: the same to the last digit");
    }

    // twin screws: other eddies for each, unless the seed is given; the files
    {
        auto twin = [&](const std::string &p, const std::string &q, const std::string &lines)
        {
            std::string t = text("ground", p, lines);
            const size_t i = t.find("propeller P"), j = t.find('\n', i);
            std::string second = t.substr(i, j - i);
            second.replace(second.find("propeller P"), 11, "propeller Q");
            second.replace(second.find("hub 0 0 0"), 9, "hub 0 2 0");
            if(const size_t k = second.find(" turbulence"); k != std::string::npos) second.erase(k);
            t.insert(j + 1, second + q + "\n");
            return t;
        };
        auto thrusts = [&](const std::string &t)
        {
            coral_case c;
            go(c, t, 12, out);
            std::vector<double> x, y;
            load_of(c, 0)->channel_values(c.m, 0.0, x);
            load_of(c, 1)->channel_values(c.m, 0.0, y);
            return std::array<double, 2>{x[0], y[0]};
        };
        const auto u = thrusts(twin(tu, tu, "")), v = thrusts(twin(tu, tu + " turbulence_seed 1", ""));
        check(std::fabs(u[0] - u[1]) > 1e-3*u[0] && std::fabs(v[0] - v[1]) < 1e-9*v[0] && u[0] == v[0], fmt("twin screws: %.3f and %.3f N, with the same seed %.3f and %.3f N", u[0], u[1], v[0], v[1]));

        // P with panels and strips, Q with strips alone
        coral_case c;
        std::ostringstream log;
        go(c, twin(tu, "", "acoustic_broadband P turbulence 0.1 0.02 to 1000\nacoustic_broadband Q turbulence 0.1 0.02\n"), 280, log);
        c.sound->write(".", 7.0/rps, &log);
        // the density by hand: the signal of P without its first harmonics
        double t0;
        std::vector<double> x;
        c.sound->signal(0, 0, -1, t0, x);
        const double dt = c.sound->dt(), top = load_of(c)->turbulence_top();
        const sound_density S = c.sound->between_tones(0, 0);
        const long n = std::lround(1.0/(rps*dt)), len = (long)((x.size() - std::ceil((0.17 - t0)/dt))/n + 1e-9)*n;
        std::vector<double> y(x.end() - len, x.end());
        const auto to = sound_tones(y, 0.0, dt, 4.0*rps, 4);
        for(long k = 0; k < len; ++k) for(int h = 0; h <= 4; ++h) y[k] -= to[h].a*std::cos(2.0*M_PI*to[h].f*k*dt) + to[h].b*std::sin(2.0*M_PI*to[h].f*k*dt);
        const sound_density H = sound_power_density(y, dt, (int)(4*n));
        double low = 0.0, dl = 0.0;
        for(int k = 1; k*S.df < top; ++k) {low += H.S[k]; dl += std::fabs(H.S[k] - S.S[k]);}
        check(len >= 4*n && S.S.size() == H.S.size() && dl < 1e-3*low && c.sound->between_tones(0, 1).S.empty(), fmt("the sound between the tones over %.0f revolutions, as by hand to %.1e; none for a propeller in calm water", (double)len/n, dl/low));
        // the files: columns turbulence_panels, turbulence, tones, total
        struct row {double f0, f1, p, s, t, all;};
        std::map<std::string, std::vector<row>> rows;
        std::ifstream f("sound_broadband.dat"), h("sound_broadband_density.dat");
        std::string l, head;
        while(std::getline(f, l))
        {
            if(l[0] == '#') {head += l + "\n"; continue;}
            std::istringstream q(l);
            std::string o, name, d;
            double fc;
            row r;
            q >> o >> name >> fc >> r.f0 >> r.f1 >> r.p >> d >> r.s >> d >> r.t >> d >> r.all;
            rows[name].push_back(r);
        }
        // of the total as far as the panels go: their cells, a quarter of a third octave
        double wrong = 0.0, sums = 0.0, part = 0.0, end = 0.0;
        int below = 0, above = 0, mixed = 0;
        for(const row &r : rows["P"])
        {
            const double q = r.all - r.t;
            if(r.f1 <= top) {++below; wrong = std::max(wrong, std::fabs(q/r.p - 1.0)); part = std::max(part, std::fabs(sound_mean_square(S, r.f0, r.f1)/r.p - 1.0));}
            else if(r.f0 >= top) {++above; wrong = std::max({wrong, std::fabs(q/r.s - 1.0), r.p});}
            else {++mixed; end = q - r.p; if(!(end > 0.0) || !(end < r.s)) wrong = 1.0;}
        }
        for(size_t k = 0; k < rows["all"].size() && k < rows["Q"].size(); ++k)
        {
            const row &A = rows["all"][k], &P = rows["P"][k], &Q = rows["Q"][k];
            sums = std::max({sums, std::fabs((P.all - P.t + Q.all - Q.t)/(A.all - A.t) - 1.0), std::fabs((P.s + Q.s)/A.s - 1.0), std::fabs((Q.all - Q.t)/Q.s - 1.0), Q.p});
        }
        check(below >= 2 && above >= 5 && mixed <= 1 && wrong < 1e-3 && part < 1e-3 && sums < 1e-3 && rows["all"].size() == rows["P"].size(),
              fmt("sound_broadband.dat: the total takes the panels in %.0f third octaves, the strips in %.0f above, never both (%.1e); with the second propeller %.1e", below, above, wrong, sums));
        bool dens = false;
        while(std::getline(h, l)) dens = dens || l.find("f[Hz] turbulence_panels[Pa^2/Hz]") != std::string::npos;
        check(dens && head.find("P, turbulence_panels: modelled inflow") != std::string::npos && head.find("'turbulence' above") != std::string::npos && head.find("Q, turbulence_panels") == std::string::npos && head.find("seed 1") != std::string::npos,
              "the heads of the files say what is computed, what is modelled and where the one ends");
        for(const char *q : {"sound_tones.dat", "sound_H.dat", "sound_broadband.dat", "sound_broadband_density.dat"}) std::remove(q);
        // with a cavity: its empirical level counts where the panels do, too
        {
            write_cavity(1e-4);
            coral_case k;
            go(k, text("ground", tu + " cavity " + cavity_file, "acoustic_broadband P cavitation from 60 to 1000\n"), 240, log);
            k.sound->write(".", 6.0/rps, &log);
            std::ifstream z("sound_broadband.dat");
            double e = 0.0;
            int n = 0;
            while(std::getline(z, l))
            {
                if(l[0] == '#') continue;
                std::istringstream q(l);
                std::string o, d;
                double fc, f0, f1, p, b, t, all;
                q >> o >> d >> fc >> f0 >> f1 >> p >> d >> b >> d >> t >> d >> all;
                e = std::max(e, std::fabs(p + b + t - all)/all);
                n += f1 < top && p > 0.0 && b > 0.0;
            }
            check(n >= 2 && e < 2e-6, fmt("with sheet cavitation, %.0f third octaves with both: panels + cavitation + tones = total to %.1e", n, e));
        }
        for(const char *q : {"sound_tones.dat", "sound_H.dat", "sound_broadband.dat", "sound_broadband_density.dat", cavity_file}) std::remove(q);
        // too short; steps too long for the blade rate
        std::ostringstream m1, m2;
        coral_case d, e;
        go(d, text("ground", tu), 200, m1);
        d.sound->write(".", 5.0/rps, &m1);
        const bool file = (bool)std::ifstream("sound_broadband.dat");
        for(const char *q : {"sound_tones.dat", "sound_H.dat", "sound_broadband.dat", "sound_broadband_density.dat"}) std::remove(q);
        std::string t = text("ground", tu);
        t.replace(t.find("steps 120"), 9, "steps 40");
        go(e, t, 120, m2);
        e.sound->write(".", 3.0/rps, &m2);
        check(file && m1.str().find("less than 4 revolutions") != std::string::npos && m2.str().find("more steps or panels") != std::string::npos && !std::ifstream("sound_broadband.dat"), "a run that is too short, steps that are too long: said, no numbers");
        for(const char *q : {"sound_tones.dat", "sound_H.dat"}) std::remove(q);
    }
    auto read = [&](const std::string &more, const std::string &word)
    {
        coral_case c;
        c.msg_out = &out;
        c.m.msg = &out;
        try {c.read_string(text("ground", more), ".");}
        catch(const std::exception &x) {return std::string(x.what()).find(word) != std::string::npos;}
        return false;
    };
    check(read(" turbulence 0.1", "missing") && read(" turbulence -0.1 0.02", "velocity") && read(" turbulence 0.1 0", "length") && read(tu + " turbulence_waves 50", "turbulence_waves") && read(tu + " turbulence_sed 2", "turbulence_sed")
          && read(" turbulence_seed 2", "turbulence_seed"), "errors of the input name what is wrong");
    for(const char *q : {"coral_prop_test_wake.txt", "coral_prop_test_wake2.txt", "coral_prop_test_left.txt"}) std::remove(q);
}

static void test_layer()
{
    std::cout<<"boundary layers and the sound of trailing edges"<<std::endl;
    const double nu = 1.0e-6;
    auto even = [](double end, int n) {std::vector<double> s; for(int i = 0; i <= n; ++i) s.push_back(end*i/n); return s;};
    // laminar: a flat plate (Blasius: 0.664, 0.664, 2.59), a stagnation point (Hiemenz: theta^2 U'/nu = 0.0855; Thwaites' method gives 0.075), U = 1 - s
    // separates at 0.120 (Howarth)
    {
        const std::vector<double> s = even(1.0, 20);
        const prop_layer a = boundary_layer(s, std::vector<double>(21, 0.5), nu, 0.6);
        const double Rx = 0.5*0.6/nu, th = a.theta*std::sqrt(Rx)/0.6, cf = a.cf*std::sqrt(Rx);
        std::vector<double> u, v;
        for(double x : s) {u.push_back(2.0*x); v.push_back(1.0 - x);}
        const prop_layer b = boundary_layer(s, u, nu, 0.5), c = boundary_layer(s, v, 0.01, 0.5);
        check(!a.turbulent() && std::fabs(th/0.664 - 1.0) < 0.02 && std::fabs(cf/0.664 - 1.0) < 0.02 && std::fabs(a.H/2.59 - 1.0) < 0.02 && std::fabs(a.gradient()) < 1e-12 && std::fabs(b.theta*b.theta*2.0/nu - 0.075) < 1e-3
              && std::fabs(c.start - 0.1199) < 0.005, fmt("laminar: plate theta %.3f, friction %.3f, H %.2f; stagnation point %.4f; U = 1 - s separates at %.3f", th, cf, a.H, b.theta*b.theta*2.0/nu, c.start));
    }
    // turbulent, a flat plate: natural and with a trip; the friction against the logarithmic law 2/(ln(Rt)/0.384 + 4.127)^2, the balance of the momentum
    {
        const std::vector<double> s = even(3.0, 30), u(31, 10.0);
        const prop_layer a = boundary_layer(s, u, nu, 3.0), b = boundary_layer(s, u, nu, 3.0, 0.05), c = boundary_layer(s, u, nu, 1.5, 0.05);
        double e = 0.0, sum = 0.0, in = 0.0;
        for(const prop_layer &q : {b, c}) e = std::max(e, std::fabs(q.cf*0.5*std::pow(std::log(10.0*q.theta/nu)/0.384 + 4.127, 2) - 1.0));
        // and with the velocity defect of such layers, H = 1/(1 - 7.1 (Cf/2)^0.5)
        const double shape = std::fabs(b.H*(1.0 - 7.1*std::sqrt(0.5*b.cf)) - 1.0);
        const int n = 40;
        for(int i = 0; i < n; ++i)
        {
            const prop_layer q = boundary_layer(s, u, nu, 1.5 + 1.5*(i + 0.5)/n, 0.05);
            sum += 0.5*q.cf*1.5/n;
            in += 0.0306*std::pow((q.delta - q.delta1)/q.theta - 3.0, -0.6169)*1.5/n;         // Head: the water that comes into the layer
        }
        in = std::fabs(in/(b.delta - b.delta1 - c.delta + c.delta1) - 1.0);
        // Michel's criterion with the laminar layer above: 0.671 Rx^0.5 = 1.174 (1 + 22400/Rx) Rx^0.46
        const double Rx = 10.0*a.start/nu;
        double R0 = 1e6, R1 = 1e7;
        for(int i = 0; i < 60; ++i) {const double R = std::sqrt(R0*R1); (std::sqrt(0.45*R) > 1.174*(1.0 + 22400.0/R)*std::pow(R, 0.46) ? R1 : R0) = R;}
        check(a.turbulent() && std::fabs(Rx/R0 - 1.0) < 0.03 && std::fabs(b.start - 0.05) < 0.004 && b.theta > a.theta && e < 0.065 && std::fabs(sum/(b.theta - c.theta) - 1.0) < 0.002 && shape < 0.03 && in < 0.002 && std::fabs((b.delta - b.delta1)/b.theta - 3.3 - 0.8234*std::pow(b.H - 1.1, -1.287)) < 1e-9 && b.delta > 7.0*b.delta1,
              fmt("turbulent plate: by itself from Rx %.2e on; friction within %.1f %%, H within %.1f %% of the laws of the wall and the wake, balance of momentum %.1e, of the water that comes in %.1e", Rx, 100*e, 100*shape, std::fabs(sum/(b.theta - c.theta) - 1.0), in));
        // and a pressure that rises until it separates: the values are those before it
        std::vector<double> v;
        for(double x : s) v.push_back(10.0 - 2.5*x);
        const prop_layer d = boundary_layer(s, v, nu, 2.9, 0.05), f = boundary_layer(s, v, nu, 0.8, 0.05);
        check(d.separated && d.H > 2.2 && d.H <= 2.4 && d.U > 3.0 && !f.separated && f.H > b.H && f.gradient() > 0.3 && std::fabs(f.slope + 2.5) < 1e-9 && std::fabs(f.U - 8.0) < 1e-9 && std::fabs(f.gradient() - 5.0*f.theta/(f.cf*8.0)) < 1e-12,
              fmt("rising pressure: H %.2f, parameter %.1f; separated where the water is at %.2f of its first speed", f.H, f.gradient(), d.U/10.0));
        check(throws([&] {boundary_layer(s, u, 0.0, 1.0);}, "viscosity") && throws([&] {boundary_layer({0.0, 1.0, 1.0}, {1.0, 1.0, 1.0}, nu, 1.0);}, "follow") && throws([&] {boundary_layer(s, {1.0}, nu, 1.0);}, "points"),
              "errors of what it is given");
    }
    // NACA 0012 without angle of attack in air, from the panels: 0.61 m at 69.5 m/s against XFOIL 6.9 (Y. Rozenberg et al., AIAA J. 50, 2012, table 2);
    // 0.30 m, tripped, against the measured thicknesses behind the edge (T. F. Brooks, D. S. Pope, M. A. Marcolini, NASA RP-1218, 1989)
    {
        const int nc = 28;
        wing w;
        w.make(nc, 400.0, [](double t)
        {
            const double x = 0.5*(1.0 - std::cos(t)), y = 0.6*(0.2969*std::sqrt(x) - 0.1260*x - 0.3516*x*x + 0.2843*x*x*x - 0.1036*x*x*x*x);
            return Vec3(x, 0.0, std::fabs(t) > M_PI - 1e-9 ? 0.0 : t < 0.0 ? -y : y);
        }, {0.0, 1.0, 10.0, 100.0}, false);
        w.b.steady(std::vector<Vec3>(w.b.panels(), Vec3::UnitX()));
        std::vector<double> x = {0.0}, s = {0.0}, u = {0.0};
        Vec3 at = Vec3::Zero();
        for(int i = nc; i < 2*nc; ++i)
        {
            const Vec3 c = w.b.panel()[3*i + 1].c;
            s.push_back(s.back() + std::hypot(c(0) - at(0), c(2) - at(2)));
            x.push_back(c(0));
            u.push_back(w.b.velocity(3*i + 1, 0).norm());
            at = c;
        }
        auto layer = [&](double c, double U, double xc, double trip)
        {
            std::vector<double> a = s, b = u;
            for(double &q : a) q *= c;
            for(double &q : b) q *= U;
            size_t k = 1;
            while(x[k] < xc) ++k;
            return boundary_layer(a, b, 1.5e-5, c*(s[k - 1] + (s[k] - s[k - 1])*(xc - x[k - 1])/(x[k] - x[k - 1])), trip);
        };
        const prop_layer a = layer(0.6096, 69.5, 1.0 - 0.018/0.6096, -1.0), b = layer(0.6096, 69.5, 1.0 - 0.077/0.6096, -1.0), c = layer(0.3048, 71.3, 0.97, 0.02);
        auto off = [](const prop_layer &q, double U, double d1, double th, double tau) {return std::max({5.0*std::fabs(q.U/U - 1.0), std::fabs(q.delta1/d1 - 1.0), std::fabs(q.theta/th - 1.0), std::fabs(0.6*q.cf*q.U*q.U/tau - 1.0)});};
        const double e1 = off(a, 64.6, 2.36e-3, 1.57e-3, 5.43), e2 = off(b, 69.3, 1.62e-3, 1.12e-3, 8.52);
        check(e1 < 0.15 && e2 < 0.18 && std::fabs(a.gradient()/3.51 - 1.0) < 0.3 && std::fabs(b.gradient()/0.60 - 1.0) < 0.1 && c.delta1 > 0.55*2.68e-3 && c.delta1 < 2.68e-3,
              fmt("a section against XFOIL: thicknesses and friction within %.0f and %.0f %%, gradient %.2f (3.51); tripped %.2f mm, measured behind the edge 2.68 mm", 100*e1, 100*e2, a.gradient(), 1e3*c.delta1));
    }

    // on the propeller: all blades alike, also in time; both sides; the angle of attack; without them as before; the scale; a trip
    const prop_geometry g = e779a();
    prop_settings s;
    s.nc = 14; s.ns = 8; s.nh = 5; s.align = 0; s.revs = 1.0; s.far = 1.0; s.steps = 40; s.nu = 1.0e-6;
    const double n = 25.0;
    auto mean = [&](const propeller &p, double trip, int side, const std::function<double(const prop_layer&, const prop_strip&)> &f)
    {
        double a = 0.0, b = 0.0;
        for(const prop_strip &q : p.strips(true, trip)) if(q.r > 0.5*g.tip_radius() && q.r < 0.9*g.tip_radius()) {a += f(q.layer[side], q); ++b;}
        return a/b;
    };
    auto speed = [](const prop_layer &l, const prop_strip &q) {return l.U/q.W.norm();};
    auto thick = [](const prop_layer &l, const prop_strip &q) {return l.delta1/q.chord;};
    auto start = [](const prop_layer &l, const prop_strip &q) {return l.start/q.chord;};
    {
        propeller p(g, s), u(g, s, true), high(g, s);
        p.steady(0.8*n*g.D, n);
        high.steady(0.5*n*g.D, n);
        u.start([&](const Vec3&) {return Vec3(0.8*n*g.D, 0.0, 0.0);}, n);
        for(int i = 0; i < 3; ++i) u.step();
        const std::vector<prop_strip> a = p.strips(true), b = u.strips(true), c = p.strips();
        double blades = 0.0, time = 0.0;
        bool none = true, on = true;
        for(size_t i = 0; i < a.size(); ++i) for(int k : {0, 1})
        {
            blades = std::max(blades, std::fabs(a[i].layer[k].theta/a[i - i%4].layer[k].theta - 1.0));
            if(a[i].r < 0.95*g.tip_radius()) time = std::max(time, std::fabs(b[i].layer[k].U/a[i].layer[k].U - 1.0));
            none = none && c[i].layer[k].U == 0.0 && !c[i].layer[k].turbulent();
            on = on && a[i].layer[k].turbulent();
        }
        check(a.size() == 32 && blades < 1e-12 && time < 0.02 && none && on, fmt("on the propeller: all blades alike %.1e, in time as steady within %.1f %%", blades, 100*time));
        // more load: the back faster ahead and slower behind, a thicker layer on it that is turbulent earlier; the face the other way
        const double f0 = mean(p, -1, 0, thick), f1 = mean(high, -1, 0, thick), b0 = mean(p, -1, 1, thick), b1 = mean(high, -1, 1, thick);
        check(b1 > 1.1*b0 && f1 < f0 && b0 > f0 && mean(high, -1, 1, start) < mean(p, -1, 1, start) && mean(p, -1, 0, speed) > 0.85 && mean(p, -1, 1, speed) < 1.05,
              fmt("displacement thickness over the chord, face and back: %.5f %.5f, with more load %.5f %.5f; speed over the back's edge %.3f of the inflow", f0, b0, f1, b1, mean(p, -1, 1, speed)));
        // by hand from the panels: the back of a strip
        const int j = 4, m = 2*s.nc;
        auto at = [&](int i) {return p.flow().panel()[std::max(0, std::min(m - 1, i))*s.ns + j].c;};
        auto speed_at = [&](int i) {return p.flow().velocity(i*s.ns + j, 0).dot((at(i + 1) - at(i - 1)).normalized());};
        std::vector<double> z = {0.0}, q = {0.0}, xc = {0.0};
        for(int i = 1; i < m; ++i)
        {
            const double v0 = speed_at(i - 1), v1 = speed_at(i), d = (at(i) - at(i - 1)).norm();
            const bool first = z.size() == 1 && v0 < 0.0 && v1 >= 0.0;
            if(!first && z.size() == 1) continue;
            z.push_back(first ? d*v1/(v1 - v0) : z.back() + d);
            q.push_back(v1);
            xc.push_back(0.5*(1.0 - std::cos(M_PI*(i + 0.5 - s.nc)/s.nc)));
        }
        size_t k = xc.size() - 1;
        while(xc[k - 1] > 0.97) --k;
        const prop_layer h = boundary_layer(z, q, s.nu, z[k - 1] + (z[k] - z[k - 1])*(0.97 - xc[k - 1])/(xc[k] - xc[k - 1])), &l = a[j*4].layer[1];
        check(std::fabs(h.U/l.U - 1.0) < 1e-9 && std::fabs(h.delta1/l.delta1 - 1.0) < 1e-9 && std::fabs(h.start/l.start - 1.0) < 1e-9, fmt("the back of a strip by hand: speed %.1e, thickness %.1e, begin of the turbulence %.1e apart", std::fabs(h.U/l.U - 1.0), std::fabs(h.delta1/l.delta1 - 1.0), std::fabs(h.start/l.start - 1.0)));
        const double trip = mean(p, 0.1, 0, start), by = mean(p, -1, 0, start), t0 = mean(p, 0.1, 0, thick);
        s.nu = 1.0e-8;
        propeller big(g, s);
        big.steady(0.8*n*g.D, n);
        check(trip > 0.09 && trip < 0.14 && by > 0.3 && t0 > f0 && mean(big, -1, 1, thick) < 0.7*b0, fmt("the face is turbulent from %.2f of the chord on, tripped at 0.1 from %.3f; at 100 times the Reynolds number the layer is %.2f as thick", by, trip, mean(big, -1, 1, thick)/b0));
        s.nu = 0.0;
        propeller dry(g, s);
        dry.steady(0.8*n*g.D, n);
        check(throws([&] {dry.strips(true);}, "viscosity") && !throws([&] {dry.strips();}), "without a viscosity there are no layers");
        s.nu = 1.0e-6;
    }
    // no layer on the back under a sheet cavity
    {
        write_cavity(1e-4);
        prop_cavity c;
        std::string msg;
        c.read(cavity_file, msg);
        s.cavity = std::make_shared<prop_cavity>(c);
        propeller p(g, s, true);
        p.start([&](const Vec3&) {return Vec3(0.8*n*g.D, 0.0, 0.0);}, n);
        for(int i = 0; i < 3; ++i) p.step();
        int wet = 0, under = 0, wrong = 0;
        for(const prop_strip &q : p.strips(true))
        {
            (q.swept > 0.0 ? under : wet) += 1;
            wrong += (q.layer[1].U > 0.0) == (q.swept > 0.0) || !(q.layer[0].U > 0.0);
        }
        check(under > 3 && wet > 10 && wrong == 0, fmt("under a given cavity (%.0f of %.0f strips) no layer on the back", under, under + wet));
        s.cavity.reset();
        s.vapour = prop_settings::vapour_settings{0.5*s.rho*1.6*n*n*g.D*g.D, Vec3::Zero(), 0.98};
        propeller v(g, s, true);
        v.start([&](const Vec3 &X) {return Vec3((0.95 - 0.5*std::exp(-2.0*std::pow(std::atan2(X(1), X(2)), 2)))*n*g.D, 0.0, 0.0);}, n);
        for(int i = 0; i < 44; ++i) v.step();
        under = wrong = 0;
        for(const prop_strip &q : v.strips(true)) {under += q.swept > 0.0; wrong += (q.layer[1].U > 0.0) == (q.swept > 0.0);}
        check(under > 3 && under < 32 && wrong == 0, fmt("under a computed one (%.0f of 32 strips) neither", under));
        std::remove(cavity_file);
    }

    // through the input: the column of the file, its note, by hand from the strips; with turbulence the total has both; the trip
    write_wake("coral_prop_test_wake.txt");
    auto text = [&](const std::string &line, const std::string &more="")
    {
        std::ostringstream o;
        o.precision(15);
        o << "gravity 0 0 0\nrho 1000\ntime dt " << 1.0/(rps*20) << " end 1\npropeller P body ground file coral_prop_e779a.txt hub 0 0 0 rps " << rps << " steps 60 panels 10 7 4 wake_length 1 1 wake_field coral_prop_test_wake.txt speed "
          << Va << (more.empty() ? " nu 1.1e-6" : more) << "\nacoustics c0 1500 from 0.09\n" << line << "\nacoustic_observer H 1 -1 -3\n";
        return o.str();
    };
    struct table {std::vector<std::vector<double>> v; std::string head;};
    auto run = [&](const std::string &line, coral_case &c, int steps=60)
    {
        std::ostringstream out;
        c.msg_out = &out;
        c.m.msg = &out;
        c.read_string(text(line), ".");
        timeint ti(c.run.ti);
        ti.initialize(c.m, 0.0);
        for(int i = 0; i < steps; ++i) if(!ti.advance(c.m, i*c.run.dt, c.run.dt)) throw std::runtime_error("step failed");
        c.sound->write(".", steps/(20*rps), &out);
        table a;
        std::ifstream f("sound_broadband.dat");
        std::string l, w;
        while(std::getline(f, l))
        {
            if(l[0] == '#') {a.head += l + "\n"; continue;}
            std::istringstream q(l);
            q >> w >> w;
            a.v.emplace_back();
            while(q >> w) a.v.back().push_back(std::stod(w));
        }
        for(const char *q : {"sound_tones.dat", "sound_H.dat", "sound_broadband.dat", "sound_broadband_density.dat"}) std::remove(q);
        return a;
    };
    {
        const std::string turb = "acoustic_broadband P turbulence 0.1 0.02", edge = "acoustic_broadband P trailing_edge";
        coral_case c1, c2, c3;
        const table a = run(edge + " to 9000", c1), b = run(turb + " to 9000\n" + edge + " to 9000", c2), t = run(edge + " trip 0.05 to 9000", c3);
        double sum = 0.0, same = 0.0, trip = 0.0;
        for(size_t k = 0; k < a.v.size() && k < b.v.size(); ++k)
        {
            // fc f0 f1, then mean square and level of each, of the tones, of all
            sum = std::max(sum, std::fabs((b.v[k][3] + b.v[k][5] + b.v[k][7])/b.v[k][9] - 1.0));
            same = std::max(same, std::fabs(b.v[k][5]/a.v[k][3] - 1.0));
            trip = std::max(trip, std::fabs(10.0*std::log10(t.v[k][3]/a.v[k][3])));
        }
        const bool head = a.head.find("trailing_edge[Pa^2]") != std::string::npos && a.head.find("turbulence[Pa^2]") == std::string::npos && b.head.find("turbulence[Pa^2] level[dB] trailing_edge[Pa^2]") != std::string::npos
                          && a.head.find("EMPIRICAL spectrum of the wall pressure") != std::string::npos && a.head.find("turbulent layers on ") != std::string::npos;
        check(a.v.size() == 24 && b.v.size() == 24 && head && sum < 3e-6 && same < 1e-6 && trip > 0.05 && trip < 10.0, fmt("sound_broadband.dat: turbulence + trailing edges + tones = total to %.1e, the same alone %.1e; a trip changes it by up to %.1f dB", sum, same, trip));

        // the layers of the last strips in the units of the sound: every second step is kept, one more step of the run is three of the propeller
        coral_case c4;
        run(edge, c4, 61);
        const std::vector<sound_strip> &k = c4.sound->strips(0).back().s;
        const prop_load *l = nullptr;
        for(const auto &q : c4.m.load_list) if(auto *w = dynamic_cast<const prop_load*>(q.get())) l = w;
        const std::vector<prop_strip> p = l->strips(true);
        double e = 0.0;
        int laminar = 0;
        bool last = std::fabs(c4.sound->strips(0).back().t - l->time()) < 1e-9;
        for(size_t i = 0; last && i < k.size(); ++i) for(int j : {0, 1})
        {
            const sound_layer &x = k[i].layer[j];
            const prop_layer &y = p[i].layer[j];
            if(!y.turbulent()) {++laminar; e = std::max(e, x.U); continue;}
            const double tau = 500.0*y.cf*y.U*y.U;
            e = std::max({e, std::fabs(x.U/y.U - 1.0), std::fabs(x.delta/y.delta - 1.0), std::fabs(x.delta1/y.delta1 - 1.0), std::fabs(x.shear/tau - 1.0), std::fabs(x.gradient - y.gradient()), std::fabs(x.scales/(y.delta*tau/(1000.0*y.U*1.1e-6)) - 1.0),
                          (double)(x.separated != y.separated)});
        }
        check(last && e < 1e-12 && k.size() == 28 && laminar < 28, fmt("the layers that the sound gets: %.1e; %.0f of 56 are laminar", e, laminar));
    }
    std::ostringstream out;
    auto read = [&](const std::string &l, const std::string &word, const std::string &more="")
    {
        coral_case c;
        c.msg_out = &out;
        c.m.msg = &out;
        try {c.read_string(text(l, more), ".");}
        catch(const std::exception &x) {return std::string(x.what()).find(word) != std::string::npos;}
        return false;
    };
    const std::string line = "acoustic_broadband P trailing_edge";
    check(read(line + " turbulence 0.1 0.02", "one mechanism") && read(line + " cavitation", "one mechanism") && read(line + " trip 1", "0 to 0.9") && read(line + " trip -0.1", "0 to 0.9") && read(line + " trop 0.1", "trop") && read(line + " to 20", "blade rate")
          && read(line + "\n" + line, "there already") && read(line, "viscosity", " nu 0"), "errors of the input name what is wrong");
    std::remove("coral_prop_test_wake.txt");
}

int main()
{
    if(threads() < 2) set_threads(4);
    test_panel();
    test_airfoil();
    test_time();
    test_trailing_edge();
    test_geometry();
    test_open_water();
    test_inflow();
    test_permeable();
    test_load();
    test_input();
    test_coupled();
    test_directivity();
    test_broadband();
    test_cavity();
    test_cavity_load();
    test_vapour();
    test_vapour_load();
    test_swept();
    test_tip_vortex();
    test_turbulence();
    test_layer();
    std::cout<<(nfail ? std::to_string(nfail) + " failed" : "all passed")<<std::endl;
    return nfail ? 1 : 0;
}
