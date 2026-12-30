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
Author: Ahmet Soydan
--------------------------------------------------------------------*/
// REEF3D::CORAL unit test of a propeller behind its ship (coral/io/coral_hull_propeller, coral/panel/coral_panel_hull_potential, coral/prop/coral_prop_effective).
// The flow about a hull: a sphere in a stream and beside a source against the exact solution, forces from the sources and from the pressures, the water plane against a
// second sphere, errors of the mesh. The contraction of a sheared wake against the exact solution for a constant w/r, conservation of w/r. Both together, a spheroid
// ahead of E779A: force and velocities against a second computation in this test with other means, the thrust deduction against the momentum theory (Dickmann), a boss that ends in the hub,
// the force on the ship, repetition, options, wake files, left-handed, another heading, restart, errors of the input.
// Author: Ahmet Soydan
#include"coral/core/coral_model.h"
#include"coral/core/coral_parallel.h"
#include"coral/io/coral_hull_propeller.h"
#include"coral/io/coral_input.h"
#include"coral/panel/coral_panel_green.h"
#include"coral/panel/coral_panel_hull_potential.h"
#include"coral/prop/coral_prop_effective.h"
#include"coral/prop/coral_prop_flow.h"
#include"coral/prop/coral_prop_inflow.h"
#include"coral/prop/coral_prop_load.h"
#include<algorithm>
#include<cmath>
#include<cstdio>
#include<fstream>
#include<functional>
#include<iostream>
#include<memory>
#include<sstream>
#include<stdexcept>
#include<string>
#include<vector>

using namespace coral;

static int nfail = 0;
static void check(bool ok, const std::string &what)
{
    std::cout<<(ok ? "  PASS  " : "  FAIL  ")<<what<<std::endl;
    if(!ok) ++nfail;
}
static std::string fmt(const char *f, double a, double b=0.0, double c=0.0, double d=0.0, double e=0.0)
{
    char s[400];
    std::snprintf(s, sizeof(s), f, a, b, c, d, e);
    return s;
}
static bool throws(const std::function<void()> &f, const std::string &word="")
{
    try {f();} catch(const std::exception &e) {return word.empty() || std::string(e.what()).find(word) != std::string::npos;}
    return false;
}

static Vec3 of_source(const Vec3 &x, const Vec3 &s, double m) {const Vec3 d = x - s; const double r = d.norm(); return m/(4.0*M_PI*r*r*r)*d;}

static void test_hull()
{
    std::cout<<"the flow about a hull"<<std::endl;
    const double R = 1.0, rho = 1000.0, U = 2.0;
    double e[3], w[3];
    for(int k = 0; k < 3; ++k)
    {
        const int n = 12*(1 << k);
        const hull_potential h(panel_mesh::sphere(R, -5.0, 2*n, n), false);
        const Vec3 c(0, 0, -5.0);
        std::vector<Vec3> v(h.size(), Vec3(U, 0, 0));
        const VecX s = h.sources(v);
        const Vec3 x = c + Vec3(1.3, 0.9, 0.4), d = x - c;
        const double r = d.norm();
        // dipole of a sphere in a stream
        const Vec3 exact = 0.5*U*R*R*R*(Vec3(1, 0, 0) - 3.0*d.x()/(r*r)*d)/(r*r*r);
        e[k] = (h.velocity(s, x) - exact).norm()/exact.norm();
        // the largest speed on the surface: 1.5 U
        const std::vector<Vec3> on = h.on_hull(s);
        double top = 0.0;
        for(int i = 0; i < h.size(); ++i) top = std::max(top, (on[i] + v[i]).norm());
        w[k] = std::fabs(top/(1.5*U) - 1.0);
    }
    // flat panels: first order in their size, nothing left when it goes to 0 (12, 24, 48 panels from pole to pole)
    const double left = e[0]/3.0 - 2.0*e[1] + 8.0*e[2]/3.0;
    check(e[2] < 0.02 && e[2] < 0.65*e[1] && left < 0.003, fmt("a sphere in a stream, velocity beside it: error %.2f, %.2f, %.2f %%, for panels of no size %.2f %%", 100.0*e[0], 100.0*e[1], 100.0*e[2], 100.0*left));
    check(w[2] < 0.01, fmt("largest speed on it 1.5 U: error %.2f, %.2f, %.2f %%", 100.0*w[0], 100.0*w[1], 100.0*w[2]));
    {
        const double b = 1.8, m = 3.0, exact = rho*m*m/(4.0*M_PI)*R*R*R/(b*std::pow(b*b - R*R, 2));
        const Vec3 at(b, 0, -5.0);
        hull_potential::load f, p;
        double ef[2], ep[2];
        for(int k = 0; k < 2; ++k)
        {
            const int n = 24*(k + 1);
            const hull_potential h(panel_mesh::sphere(R, -5.0, 2*n, n), false);
            std::vector<Vec3> v(h.size());
            for(int i = 0; i < h.size(); ++i) v[i] = of_source(h.at(i).c, at, m);
            const VecX s = h.sources(v);
            f = h.force(s, v, rho);
            std::vector<Vec3> V = h.on_hull(s);
            for(int i = 0; i < h.size(); ++i) V[i] += v[i];
            p = h.pressures(V, rho);
            ef[k] = f.F.x()/exact - 1.0;
            ep[k] = p.F.x()/exact - 1.0;
        }
        check(std::fabs(ef[1]) < 0.02 && std::fabs(ep[1]) < 0.03 && std::fabs(2.0*ef[1] - ef[0]) < 0.01 && std::fabs(2.0*ep[1] - ep[0]) < 0.01 && std::hypot(f.F.y(), f.F.z()) < 1e-6*exact,
              fmt("a source beside a sphere draws on it, exact %.3f N: error %.2f and %.2f %%, from the pressures %.2f and %.2f %%", exact, 100.0*ef[0], 100.0*ef[1], 100.0*ep[0], 100.0*ep[1]));
        const hull_potential h(panel_mesh::sphere(R, -5.0, 24, 12), false);
        std::vector<Vec3> v(h.size());
        for(int i = 0; i < h.size(); ++i) v[i] = of_source(h.at(i).c, at, m);
        const double none = h.force(h.sources(v), std::vector<Vec3>(h.size(), Vec3(U, 0.3*U, 0.1*U)), rho).F.norm();
        check(none < 1e-9*exact, fmt("a closed hull has no net source, so a uniform stream does not push on it: %.1e N", none));
        check((f.M - Vec3(0, 0, -5.0).cross(f.F)).norm() < 1e-3*exact && (p.M - Vec3(0, 0, -5.0).cross(p.F)).norm() < 1e-3*exact, "its moment is that of a force through the centre");
    }
    {
        // the water plane: a sphere and its twin above
        panel_mesh two = panel_mesh::sphere(R, -1.3, 32, 16);
        const int n = two.size();
        two.append(two, 0, 1.0, 0.0, Vec3(0, 0, 2.6));
        const hull_potential a(panel_mesh::sphere(R, -1.3, 32, 16)), b(two, false);
        std::vector<Vec3> va(n), vb(2*n);
        const Vec3 at(1.5, 0.4, -1.0), up(1.5, 0.4, 1.0);
        for(int i = 0; i < 2*n; ++i) vb[i] = of_source(b.at(i).c, at, 2.0) + of_source(b.at(i).c, up, 2.0) + Vec3(1.0, 0.3, 0.0);
        for(int i = 0; i < n; ++i) va[i] = vb[i];
        const VecX sa = a.sources(va), sb = b.sources(vb);
        Vec3 F = Vec3::Zero();
        for(int i = 0; i < n; ++i) F -= rho*sb(i)*b.at(i).area*vb[i];
        double worst = 0.0;
        for(int i = 0; i < n; ++i) worst = std::max(worst, std::fabs(sa(i) - sb(i))/sb.cwiseAbs().maxCoeff());
        const Vec3 x(0.3, 0.2, -0.05);
        const Vec3 u = a.velocity(sa, Vec3(0.3, 0.2, 0.0));
        check(worst < 1e-3 && (a.force(sa, va, rho).F - F).norm() < 2e-3*F.norm() && (a.velocity(sa, x) - b.velocity(sb, x)).norm() < 1e-3 && std::fabs(u.z()) < 1e-12,
              fmt("the water plane as a mirror: as a sphere with its twin above (%.1e), nothing through it", worst));
    }
    // half a sphere at the water: with the mirror a whole one
    {
        const hull_potential h(panel_mesh::sphere(R, 0.0, 48, 12));
        const VecX s = h.sources(std::vector<Vec3>(h.size(), Vec3(U, 0, 0)));
        const Vec3 v = h.velocity(s, Vec3(2.0, 0, 0));
        check(std::fabs(v.x()/(-U/8.0) - 1.0) < 0.04 && std::fabs(s.dot(VecX::Ones(h.size()))) < 1e-9*h.size(), fmt("a sphere half in the water: %.4f m/s behind it, exact %.4f", v.x(), -U/8.0));
    }
    panel_mesh open = panel_mesh::sphere(R, -3.0, 16, 8);
    open.p.resize(open.p.size() - 20);
    panel_mesh high = panel_mesh::sphere(R, -3.0, 16, 8), up;
    up.append(high, 0, 1.0, 0.0, Vec3(0, 0, 3.0));
    check(throws([&] {hull_potential h(open);}, "closed") && throws([&] {hull_potential h(up);}, "above the water") && throws([&] {hull_potential h{panel_mesh()};}, "no panels"), "a hull with a hole, above the water or without panels is refused");
}

static void test_effective()
{
    std::cout<<"nominal to effective wake"<<std::endl;
    // u_n = Ub - k (S - r^2)/2 inside r^2 < S, Ub outside: w/r = -k everywhere in the shear. The edge goes to r^2 = s:
    //   (Ub + ua) s/2 - k s^2/8 = Ub S/2 - k S^2/8,  u_e = Ub - k (s - r^2)/2
    const double Ub = 2.0, S = 1.21, k = 2.0, ua = 0.6;
    auto un = [&](double r) {return r*r < S ? Ub - 0.5*k*(S - r*r) : Ub;};
    const double p = Ub*S/2.0 - k*S*S/8.0, B = 0.5*(Ub + ua), s = (B - std::sqrt(B*B - 0.5*k*p))/(0.25*k);
    double worst[2];
    for(int j = 0; j < 2; ++j)
    {
        const prop_effective e(un, [&](double) {return ua;}, 0.0, 3.0, 600*(j + 1));
        worst[j] = 0.0;
        for(double r = 0.0; r < 2.5; r += 0.05)
        {
            const double exact = r*r < s ? Ub - 0.5*k*(s - r*r) : Ub;
            worst[j] = std::max(worst[j], std::fabs(un(r) + e.added(r) - exact));
        }
        if(j) check(e.change() < 1e-9, fmt("it converges (%.1e)", e.change()));
    }
    const prop_effective e(un, [&](double) {return ua;}, 0.0, 3.0);
    check(worst[1] < 3e-3 && e.added(0.5) > 0.1, fmt("constant w/r: %.4f m/s more in the shear, largest error %.1e and %.1e", e.added(0.5), worst[0], worst[1]));
    const prop_effective z(un, [](double) {return 0.0;}, 0.2, 3.0), c([](double) {return 1.7;}, [&](double r) {return r < 1.0 ? ua : 0.0;}, 0.2, 3.0);
    double a = 0.0, b = 0.0;
    for(double r = 0.2; r < 3.0; r += 0.1) {a = std::max(a, std::fabs(z.added(r))); b = std::max(b, std::fabs(c.added(r)));}
    check(a < 1e-9 && b < 1e-12, fmt("nothing without a propeller (%.1e), nothing without shear (%.1e)", a, b));
    // another layer and a disc from a hub on: w/r is the same on the same stream surface
    auto un2 = [](double r) {return 2.0*std::pow(std::min(1.0, r/1.6), 0.4);};
    auto ua2 = [](double r) {return r < 1.0 ? 0.5*std::sqrt(1.0 - 0.8*r*r) : -0.02/(r*r);};
    const prop_effective q(un2, ua2, 0.2, 3.0);
    const int n = 20000;
    const double h = 2.8/n;
    std::vector<double> P1(n + 1, 0.0), P2(n + 1, 0.0), f1(n + 1, 0.0), f2(n + 1, 0.0);
    for(int i = 1; i <= n; ++i)
    {
        const double r = 0.2 + (i - 0.5)*h;
        P1[i] = P1[i-1] + h*r*un2(r);
        P2[i] = P2[i-1] + h*r*(un2(r) + q.added(r) + ua2(r));
        f1[i] = (un2(r + 0.5*h) - un2(r - 0.5*h))/(h*r);
        f2[i] = (un2(r + 0.5*h) + q.added(r + 0.5*h) - un2(r - 0.5*h) - q.added(r - 0.5*h))/(h*r);
    }
    double off = 0.0;
    for(double psi = 0.1; psi < 1.2; psi += 0.05)
    {
        auto at = [&](const std::vector<double> &P, const std::vector<double> &f) {const int i = (int)(std::lower_bound(P.begin(), P.end(), psi) - P.begin()); double m = 0.0; for(int j = -100; j < 100; ++j) m += f[i + j]/200.0; return m;};
        off = std::max(off, std::fabs(at(P2, f2)/at(P1, f1) - 1.0));
    }
    check(off < 0.02, fmt("another layer: w/r stays on its stream surface to %.2f %%", 100.0*off));
    // shear up to the edge b: what the propeller draws in from beyond it has none
    auto un3 = [](double r) {return 0.6 + 0.2*r;};
    const prop_effective y(un3, [](double r) {return r < 1.0 ? 0.5 : 0.0;}, 0.2, 3.0);
    check(std::fabs(un3(2.97) + y.added(2.97) - un3(3.0)) < 1e-9 && un3(2.5) + y.added(2.5) < un3(3.0) - 0.05, fmt("water from beyond the edge: %.6f m/s, at the edge %.6f", un3(2.97) + y.added(2.97), un3(3.0)));
    check(throws([&] {prop_effective x([](double r) {return r - 1.0;}, [](double) {return 0.0;}, 0.2, 3.0);}, "rest") && throws([&] {prop_effective x(un, un, 1.0, 0.5);}, "radii"), "water at rest or wrong radii: an error");
}

static const double Va = 1.0, rps = 11.0;                   // E779A at J 0.4
static const char *ship = "coral_hull_propeller.gdf", *layer = "coral_hull_propeller_wake.txt";
static const double hx = 0.95, hz = -0.25, hl = 0.80, hr = 0.14;    // spheroid ahead of the propeller

static panel_mesh spheroid(int n, int m)
{
    // sphere() around z, turned to x
    const panel_mesh b = panel_mesh::sphere(1.0, -2.0, n, m);
    std::ofstream f(ship);
    f.precision(12);
    f << "a spheroid\n1.0 9.81\n0 0\n" << b.p.size() << "\n";
    for(const panel &q : b.p)
        for(int k = 0; k < 4; ++k)
        {
            const Vec3 &x = q.v[std::min(k, q.nv - 1)];
            f << hx + hl*(x.z() + 2.0) << " " << hr*x.x() << " " << hz + hr*x.y() << "\n";
        }
    f.close();
    return panel_mesh::read(ship);
}

struct options
{
    double turns = 1.0, heading = 0.0;
    std::string more, geo = "coral_prop_e779a.txt", at, wf = layer;
    bool wake = true, link = true, moving = false;
    int steps = 32;
};
static std::string text(const options &o)
{
    std::ostringstream s;
    s.precision(15);
    const double c = std::cos(o.heading), d = std::sin(o.heading);
    s << "gravity 0 0 0\nrho 1000\ntime dt " << 1.0/(rps*o.steps) << " end " << o.turns/rps << "\n";
    if(o.moving) s << "body ship mass 1e9 inertia 1e9 1e9 1e9 cog 0.5 0 0 velocity " << Va*c << " " << Va*d << " 0\n";
    s << "propeller P body " << (o.moving ? "ship" : "ground") << " file " << o.geo << " hub 0 0 " << hz << " rps " << rps << " nu 1.1e-6 speed " << (o.moving ? 0.0 : Va) << " steps " << o.steps
      << " panels 12 8 5 downstream " << -c << " " << -d << " 0" << (o.wake ? " wake_field " + o.wf : "") << "\n";
    if(o.link) s << "hull_propeller P hull " << ship << " " << o.at << " " << o.more << "\n";
    return s.str();
}
struct sim
{
    coral_case c;
    std::ostringstream msg;
    std::unique_ptr<timeint> ti;
    int k = 0;
    sim(const options &o)
    {
        c.msg_out = &msg;
        c.m.msg = &msg;
        c.read_string(text(o), ".");
        ti = std::make_unique<timeint>(c.run.ti);
        ti->initialize(c.m, 0.0);
    }
    void steps(int n) {for(int i = 0; i < n; ++i, ++k) ti->advance(c.m, k*c.run.dt, c.run.dt);}
    double value(const std::string &name)
    {
        for(const auto &l : c.m.load_list)
        {
            std::vector<std::string> n;
            std::vector<double> v;
            l->channel_names(n);
            l->channel_values(c.m, k*c.run.dt, v);
            for(size_t i = 0; i < n.size(); ++i) if(n[i] == name) return v[i];
        }
        throw std::runtime_error("no channel " + name);
    }
    template<class T> T &get() {for(const auto &l : c.m.load_list) if(auto *q = dynamic_cast<T*>(l.get())) return *q; throw std::runtime_error("not there");}
};
static double ux(double r, double t) {return 1.0 - 0.45*std::exp(-1.2*r*r)*(1.0 + 0.3*std::cos(t));}
static void files()
{
    spheroid(16, 20);
    std::ofstream f(layer);
    for(int i = 0; i < 12; ++i) for(int j = 0; j < 24; ++j) f << 0.2*(i + 1) << " " << 15*j << " " << ux(0.2*(i + 1), 2.0*M_PI*j/24) << " 0 0\n";
}

static void test_exchange()
{
    std::cout<<"hull and propeller"<<std::endl;
    options o;
    sim a(o);
    prop_load &p = a.get<prop_load>();
    hull_propeller &h = a.get<hull_propeller>();
    const double R = p.flow().geometry().tip_radius(), T = -p.flow().blades().F(0);
    // the same once more: 16 positions of the blades, own matrix with the image as panels of its own, the force from it
    const panel_mesh m = panel_mesh::read(ship);
    const int n = m.size();
    auto image = [](const Vec3 &x) {return Vec3(x.x(), x.y(), -x.z());};
    auto prop = [&](const Vec3 &x)
    {
        Vec3 v = Vec3::Zero();
        for(int j = 0; j < 16; ++j) for(int s = 0; s < 2; ++s)
        {
            const Vec3 u = p.turned(p.flow().velocity(p.inside(s ? image(x) : x), 0.1*R, 2.0*M_PI*j/(4.0*16.0), false));
            v += (s ? image(u) : u)/16.0;
        }
        return v;
    };
    auto unit = [&](int j, const Vec3 &x, bool self)
    {
        double s;
        Vec3 g, q;
        rankine_panel(m.p[j], x, self, s, g);
        rankine_panel(m.p[j], image(x), false, s, q);
        return Vec3(-(g + image(q))/(4.0*M_PI));
    };
    MatX A(n, n);
    std::vector<Vec3> v(n);
    parallel_for(n, [&](int i) {v[i] = prop(m.p[i].c); for(int j = 0; j < n; ++j) A(i, j) = m.p[i].n.dot(unit(j, m.p[i].c, i == j));});
    MatX b(n, 2);
    const Vec3 U(-Va, 0, 0);
    for(int i = 0; i < n; ++i) {b(i, 0) = -m.p[i].n.dot(U); b(i, 1) = -m.p[i].n.dot(v[i]);}
    const MatX s = A.partialPivLu().solve(b);
    Vec3 F = Vec3::Zero();
    for(int i = 0; i < n; ++i) F -= 1000.0*m.p[i].area*(s(i, 0) + s(i, 1))*v[i];     // the sources of a closed hull in the uniform stream U: no force (d'Alembert)
    check(std::fabs(a.value("P_hull_force")/(-F.x()) - 1.0) < 2e-3 && F.x() < 0.0, fmt("the propeller draws on the hull: %.4f N, computed again with 16 positions of the blades %.4f", a.value("P_hull_force"), -F.x()));
    check(std::fabs(a.value("P_t") - a.value("P_hull_force")/T) < 1e-12, fmt("thrust deduction %.4f of the thrust %.2f N", a.value("P_t"), T));
    check(std::fabs(a.value("P_hull_force_p")/a.value("P_hull_force") - 1.0) < 0.12, fmt("from the pressures %.4f N, with 320 panels", a.value("P_hull_force_p")));
    // potential wake and interaction in the disc
    double wp = 0.0, wi = 0.0, W = 0.0;
    for(int i = 0; i < 16; ++i) for(int j = 0; j < 24; ++j)
    {
        const double r = (0.2 + 0.8*(i + 0.5)/16.0)*R, t = 2.0*M_PI*j/24.0;
        const Vec3 x = p.there(Vec3(0.0, r*std::sin(t), r*std::cos(t)));
        Vec3 f = Vec3::Zero(), g = Vec3::Zero();
        for(int l = 0; l < n; ++l) {const Vec3 q = unit(l, x, false); f += s(l, 0)*q; g += s(l, 1)*q;}
        g += image(p.turned(p.flow().velocity(p.inside(image(x)), 0.1*R, 0.3, false)));
        wp += r*f.x()/Va; wi -= r*g.x()/Va; W += r;
    }
    wp /= W; wi /= W;
    check(std::fabs(a.value("P_wake_interaction") - wi) < 0.02*std::fabs(wi) + 1e-5 && wi < 0.0, fmt("the hull slows the water that the propeller draws: %.5f U in the disc, here %.5f", a.value("P_wake_interaction"), wi));
    // momentum theory (Dickmann): ahead of it a propeller is a disc of sinks as strong as the velocity u(r) that it leaves far behind, so by reciprocity the hull's
    // sources feel F = rho U int w_p u dA, w_p the hull's potential wake in the disc. First order in the size of the hull; the second order: s_p in v_p
    options q = o;
    q.wake = false;
    q.more = "no_interaction";
    sim c(q);
    prop_load &pc = c.get<prop_load>();
    double F1 = 0.0;
    for(int i = 0; i < 24; ++i) for(int j = 0; j < 24; ++j)
    {
        const double r = (i + 0.5)/20.0*R, t = 2.0*M_PI*j/24.0;
        const Vec3 x = pc.there(Vec3(0.0, r*std::sin(t), r*std::cos(t)));
        double w = 0.0;
        for(int l = 0; l < n; ++l) w += s(l, 0)*unit(l, x, false).x()/Va;
        F1 += 1000.0*Va*w*pc.flow().velocity(Vec3(5.0*R, r*std::sin(t), r*std::cos(t)), 0.1*R, 0.2, false).x()*2.0*M_PI*r*R/(20.0*24.0);     // in the middle of its wake
    }
    std::vector<Vec3> vc(n);
    parallel_for(n, [&](int i) {vc[i] = Vec3::Zero(); for(int j = 0; j < 4; ++j) for(int e = 0; e < 2; ++e) {const Vec3 x = m.p[i].c, u = pc.turned(pc.flow().velocity(pc.inside(e ? image(x) : x), 0.1*R, 2.0*M_PI*j/16.0, false)); vc[i] += (e ? image(u) : u)/4.0;}});
    VecX bc(n);
    for(int i = 0; i < n; ++i) bc(i) = -m.p[i].n.dot(vc[i]);
    const VecX sc = A.partialPivLu().solve(bc);
    double F2 = 0.0;
    for(int i = 0; i < n; ++i) F2 += 1000.0*m.p[i].area*sc(i)*vc[i].x();
    check(std::fabs((F1 + F2)/c.value("P_hull_force") - 1.0) < 0.07 && F2 < 0.3*F1, fmt("momentum theory: %.3f N from the hull's wake (mean %.4f U) in the disc and %.3f of second order; here %.3f", F1, wp, F2, c.value("P_hull_force")));
    check(c.value("P_wake_contraction") == 0.0 && a.value("P_wake_contraction") > 0.005, fmt("no contraction without a wake field; with one %.4f U", a.value("P_wake_contraction")));
    // the contraction against prop_effective with the means taken here
    auto own = [&](double r) {double u = 0.0; for(int j = 0; j < 52; ++j) for(double x : {-0.25*R, 0.25*R}) u += p.flow().velocity(Vec3(x, r*std::sin(2.0*M_PI*j/52), r*std::cos(2.0*M_PI*j/52)), 0.1*R, 0.0, false).x()/104.0; return u;};
    std::vector<double> tab;
    for(int i = 0; i <= 60; ++i) tab.push_back(own(0.05*std::max(i, 1)*R));
    auto nominal = [&](double r) {double u = 0.0; for(int j = 0; j < 36; ++j) u += ux(std::clamp(r/R, 0.2, 2.4), 2.0*M_PI*j/36)/36.0; return Va*u;};
    const prop_effective e(nominal, [&](double r) {const double x = std::min(59.999, r/R/0.05); const int i = (int)x; return tab[i] + (x - i)*(tab[i+1] - tab[i]) + wi*Va;}, p.flow().geometry().root_radius(), 3.0*R);
    double wc = 0.0;
    for(int i = 0; i < 40; ++i) {const double r = 0.2 + 0.8*(i + 0.5)/40.0; wc += r*e.added(r*R)/(0.48*Va)*0.8/40.0;}
    {
        options g;
        g.more = "no_interaction";
        sim d(g);
        const prop_effective e0(nominal, [&](double r) {const double x = std::min(59.999, r/R/0.05); const int i = (int)x; return tab[i] + (x - i)*(tab[i+1] - tab[i]);}, p.flow().geometry().root_radius(), 3.0*R);
        double w0 = 0.0;
        for(int i = 0; i < 40; ++i) {const double r = 0.2 + 0.8*(i + 0.5)/40.0; w0 += r*e0.added(r*R)/(0.48*Va)*0.8/40.0;}
        const double x = a.value("P_wake_contraction") - d.value("P_wake_contraction");
        check(std::fabs(x/(wc - w0) - 1.0) < 0.25, fmt("the hull's reaction in the contraction: %.5f U, computed again %.5f", x, wc - w0));
    }
    check(std::fabs(a.value("P_wake_contraction")/wc - 1.0) < 0.03, fmt("contraction %.4f U, computed again %.4f", a.value("P_wake_contraction"), wc));

    // at a point the water gets what the tables have, after the first revolution; it comes in without a jump
    check(p.outside(p.there(Vec3(0.0, 0.05, 0.03))).norm() == 0.0, "nothing at the start");
    const double k0 = p.flow().KT();
    a.steps(1);
    check(std::fabs(p.flow().KT()/k0 - 1.0) < 0.02, fmt("no jump at the first step: KT %.4f and %.4f", k0, p.flow().KT()));
    a.steps(30);
    const double w31 = -p.outside(p.there(Vec3(0.0, 0.0, 0.7*R))).x();
    a.steps(1);
    const double w32 = -p.outside(p.there(Vec3(0.0, 0.0, 0.7*R))).x();
    check(std::fabs(w32/w31 - 1.0) < 0.002, fmt("nor at the end of the revolution: %.6f and %.6f m/s at 0.7 R", w31, w32));
    double sum = 0.0;
    for(int j = 0; j < 24; ++j) for(int i = 0; i <= 8; ++i) {const double r = 0.2 + 0.1*i; sum -= (i == 0 || i == 8 ? 0.5 : 1.0)*r*p.outside(p.there(R*r*Vec3(0.0, std::sin(M_PI*j/12.0), std::cos(M_PI*j/12.0)))).x()/24.0;}
    sum /= 4.8*Va;
    options f = o;
    sim first(f);
    const double expect = first.value("P_wake_interaction") + first.value("P_wake_contraction");
    check(std::fabs(sum/expect - 1.0) < 1e-3, fmt("the propeller gets both: %.5f U, sum of the channels %.5f", sum, expect));
    double last = a.value("P_wake_change");
    bool less = true;
    for(int i = 0; i < 3; ++i) {a.steps(32); less = less && a.value("P_wake_change") < last; last = a.value("P_wake_change");}
    check(less && last < 1e-3, fmt("it settles: change %.1e of U after four revolutions", last));
    check(h.hull().size() == n && std::fabs(h.deduction() - a.value("P_t")) < 1e-15, "the mesh is that of the file");
}

// a hull whose boss ends between the roots of the blades: the part in the hub is not in the water
static void boss(bool across)                               // across: a ring of panels half in, half out
{
    options o;
    o.wake = false;
    o.moving = true;
    o.more = "no_interaction looks 16";
    double le, R;
    {
        options q;
        q.wake = q.link = false;
        sim s(q);
        const prop_geometry &g = s.get<prop_load>().flow().geometry();
        le = -g.blade_grid(8, 4).at(8, 0).x();
        R = g.tip_radius();
    }
    // radii from the end, inside the hub, on: rings up to 'hidden' stand between the roots, the first behind them begins at their leading edges
    const std::vector<std::pair<double, double>> p0 = {{0.3*le, 0.0}, {0.3*le, 0.09*R}, {0.3*le, across ? 0.15*R : 0.17*R}, {across ? 0.5*le : 0.6*le, across ? 0.16*R : 0.19*R}, {across ? 0.8*le : le, across ? 0.17*R : 0.2*R}, {across ? 1.6*le : 1.4*le, across ? 0.21*R : 0.2*R}, {1.9*le, 0.215*R}, {0.6*R, 0.25*R}, {0.8*R, 0.36*R}, {1.05*R, 0.52*R},
                                                       {1.4*R, 0.72*R}, {1.9*R, 0.92*R}, {2.6*R, 1.08*R}, {3.6*R, 1.15*R}, {5.0*R, 1.1*R}, {6.5*R, 0.9*R}, {7.7*R, 0.55*R}, {8.3*R, 0.25*R}, {8.5*R, 0.0}};
    std::vector<std::pair<double, double>> pr;                  // with a ring between any two
    for(size_t i = 0; i < p0.size(); ++i) {if(i) pr.push_back({0.5*(p0[i-1].first + p0[i].first), 0.5*(p0[i-1].second + p0[i].second)}); pr.push_back(p0[i]);}
    const int na = 20, nr = (int)pr.size() - 1, hidden = 8;
    {
        std::ofstream f(ship);
        f.precision(12);
        const panel_mesh b = panel_mesh::sphere(1.0, -2.0, 10, 8);          // and a ball beside the disc: behind the leading edges too, but in the water
        f << "a hull with a boss\n1.0 9.81\n0 0\n" << na*nr + b.size() << "\n";
        for(int i = 0; i < nr; ++i)
            for(int j = 0; j < na; ++j)
                for(int k = 0; k < 4; ++k)
                {
                    const auto &q = pr[i + (k > 1)];
                    const double a = 2.0*M_PI*(j + (k == 1 || k == 2))/na;
                    f << q.first << " " << q.second*std::cos(a) << " " << hz + q.second*std::sin(a) << "\n";
                }
        for(const panel &q : b.p) for(int k = 0; k < 4; ++k) {const Vec3 x = 0.3*R*(q.v[std::min(k, q.nv - 1)] + Vec3(0, 0, 2.0)) + Vec3(0.0, 0.5*R, hz + 1.55*R); f << x.x() << " " << x.y() << " " << x.z() << "\n";}
    }
    sim a(o);
    prop_load &p = a.get<prop_load>();
    const panel_mesh m = panel_mesh::read(ship);
    const int n = m.size();
    check(n == na*nr + 80 && m.p[16*na].n.y() > 0.0, fmt("%.0f panels, normals into the water", n));
    auto image = [](const Vec3 &x) {return Vec3(x.x(), x.y(), -x.z());};
    auto unit = [&](int j, const Vec3 &x, bool self)
    {
        double s;
        Vec3 g, q;
        rankine_panel(m.p[j], x, self, s, g);
        rankine_panel(m.p[j], image(x), false, s, q);
        return Vec3(-(g + image(q))/(4.0*M_PI));
    };
    std::vector<Vec3> v(n, Vec3::Zero());
    MatX A(n, n), b(n, 2);
    const Vec3 U(-Va, 0, 0);
    parallel_for(n, [&](int i)
    {
        const Vec3 &x = m.p[i].c;
        for(int j = 0; j < 16; ++j) v[i] += (p.turned(p.flow().velocity(p.inside(x), 0.1*R, 2.0*M_PI*j/64.0, false)) + image(p.turned(p.flow().velocity(p.inside(image(x)), 0.1*R, 2.0*M_PI*j/64.0, false))))/16.0;
        for(int j = 0; j < n; ++j) A(i, j) = m.p[i].n.dot(unit(j, x, i == j));
        b(i, 0) = -m.p[i].n.dot(U);
        b(i, 1) = -m.p[i].n.dot(v[i]);
    });
    MatX s = A.partialPivLu().solve(b);
    for(int c = 0; c < 2; ++c)                                  // a closed hull has no net source
    {
        double q = 0.0, S = 0.0;
        for(int i = 0; i < n; ++i) {q += m.p[i].area*s(i, c); S += m.p[i].area;}
        s.col(c).array() -= q/S;
    }
    std::vector<double> dp(n);
    parallel_for(n, [&](int i) {Vec3 V0 = U, V = v[i]; for(int j = 0; j < n; ++j) {const Vec3 q = unit(j, m.p[i].c, i == j); V0 += s(j, 0)*q; V += s(j, 1)*q;} dp[i] = -500.0*((V0 + V).squaredNorm() - V0.squaredNorm());});
    double all = 0.0, end = 0.0, pressures = 0.0;               // against the ship
    Vec3 Fo = Vec3::Zero(), Mo = Vec3::Zero();                  // on it, about its centre
    const Vec3 cog(0.5, 0, 0);
    for(int i = 0; i < n; ++i)
    {
        const double e = dp[i]*m.p[i].n.x()*m.p[i].area;        // p pushes against the normal
        all += 1000.0*m.p[i].area*(s(i, 0) + s(i, 1))*v[i].x();
        const double in = i < hidden*na ? 1.0 : across && i < (hidden + 1)*na ? 0.5 : 0.0;
        end += in*e;
        const Vec3 d = -1000.0*m.p[i].area*((s(i, 0) + s(i, 1))*v[i] + s(i, 1)*U) + in*dp[i]*m.p[i].area*m.p[i].n;
        Fo += d;
        Mo += (m.p[i].c - cog).cross(d);
        pressures += (1.0 - in)*e;
    }
    const double F = a.value("P_hull_force");
    check(std::fabs(end) > 0.02*std::fabs(all), fmt("force on the hull %.4f N, of it on the end in the hub %.4f", all, end));
    VecX f = VecX::Zero(a.c.m.ndof());
    a.get<hull_propeller>().eval(a.c.m, 0.0, f);
    check((f.head(3) - Fo).norm() < 1e-3*Fo.norm() && (f.segment(3, 3) - Mo).norm() < 1e-3*Mo.norm(), fmt("on the ship: %.4f N, %.4f Nm, computed again %.4f and %.4f", f.head(3).norm(), f.segment(3, 3).norm(), Fo.norm(), Mo.norm()));
    check(std::fabs(F/(all - end) - 1.0) < 1e-3, fmt("without the end %.4f N, here %.4f", all - end, F));
    check(std::fabs(a.value("P_hull_force_p")/pressures - 1.0) < 1e-3 && std::fabs(pressures/F - 1.0) < 0.12, fmt("from the pressures %.4f N, here %.4f", pressures, a.value("P_hull_force_p")));
    // momentum theory as in test_exchange, with the sources in the water only. This stern is blunt and near: with finer panels (3 times the rings, 40 around) the
    // sources give 8.71 N, the pressures 8.12, momentum theory 7.61
    double F1 = 0.0, F2 = 0.0;
    for(int i = 0; i < 24; ++i) for(int j = 0; j < 24; ++j)
    {
        const double r = (i + 0.5)/20.0*R, t = 2.0*M_PI*j/24.0;
        const Vec3 x = p.there(Vec3(0.0, r*std::sin(t), r*std::cos(t)));
        double w = 0.0;
        for(int l = (hidden + across)*na; l < n; ++l) w += s(l, 0)*unit(l, x, false).x();
        F1 += 1000.0*w*p.flow().velocity(Vec3(5.0*R, r*std::sin(t), r*std::cos(t)), 0.1*R, 0.2, false).x()*2.0*M_PI*r*R/(20.0*24.0);
    }
    for(int i = (hidden + across)*na; i < n; ++i) F2 += 1000.0*m.p[i].area*s(i, 1)*v[i].x();
    check(std::fabs((F1 + F2)/F - 1.0) < 0.15, fmt("momentum theory %.3f N and %.3f of second order; here %.3f", F1, F2, F));
    files();
}

static void test_boss()
{
    std::cout<<"the end of the boss in the hub"<<std::endl;
    boss(false);
    std::cout<<"with a ring of panels half in it"<<std::endl;
    boss(true);
}

static void test_options()
{
    std::cout<<"options and files"<<std::endl;
    options o, i = o, c = o, b = o, no = o, s = o;
    o.turns = i.turns = c.turns = b.turns = no.turns = 2.0;
    i.more = "no_interaction"; c.more = "no_contraction"; b.more = "no_interaction no_contraction"; no.link = false;
    std::vector<double> kt;
    for(const options &q : {o, i, c, b, no}) {sim x(q); x.steps(48); kt.push_back(x.value("P_KT"));}
    check(kt[1] < kt[0] && kt[0] < kt[2] && kt[3] == kt[4], fmt("KT %.4f; without the interaction %.4f, without the contraction %.4f, without both %.4f as without the line %.4f", kt[0], kt[1], kt[2], kt[3], kt[4]));
    s.more = "save_wake coral_hp_w.txt save_effective coral_hp_e.txt";
    sim x(s);
    prop_load &p = x.get<prop_load>();
    const double R = p.flow().geometry().tip_radius();
    const hull_potential &h = x.get<hull_propeller>().hull();
    const VecX u = h.sources(std::vector<Vec3>(h.size(), Vec3(-1, 0, 0)));
    std::string msg;
    prop_inflow w, e;
    bool ok = w.read("coral_hp_w.txt", msg) && e.read("coral_hp_e.txt", msg);
    double worst = 0.0;
    for(int k = 0; k < 24 && ok; ++k)
    {
        const double r = 0.3*(1 + k%4), t = 2.0*M_PI*(k + 0.0)/24.0;
        const Vec3 X(0.0, r*R*std::sin(t), r*R*std::cos(t));
        // the shaft points to -x: y of the propeller is -y
        const Vec3 q = p.turned(w.at(X, R)) - (Vec3(-1, 0, 0) + h.velocity(u, p.there(X)));
        worst = std::max(worst, q.norm());
    }
    check(ok && worst < 2e-5, fmt("save_wake: read again, it is the velocity of the hull's flow (%.1e)", worst));
    double m = 0.0, W = 0.0;
    for(int j = 0; j <= 8; ++j) for(int k = 0; k < 24; ++k) {const double r = 0.2 + 0.1*j, f = r*(j == 0 || j == 8 ? 0.5 : 1.0); m += f*(e.at(Vec3(0.0, r*std::sin(M_PI*k/12), r*std::cos(M_PI*k/12)), 1.0).x() - ux(r, M_PI*k/12)); W += f;}
    check(std::fabs(m/W - x.value("P_wake_interaction") - x.value("P_wake_contraction")) < 2e-3, fmt("save_effective: %.4f U more than the nominal wake, channels %.4f", m/W, x.value("P_wake_interaction") + x.value("P_wake_contraction")));
    std::remove("coral_hp_w.txt");
    std::remove("coral_hp_e.txt");
    // moved and scaled
    options g = o;
    const double t0 = x.value("P_t");
    {
        std::ifstream f(ship);
        std::ofstream n("coral_hp_ship.gdf");
        std::string l;
        for(int k = 0; k < 4 && std::getline(f, l); ++k) n << l << "\n";
        n.precision(14);
        double q, y, z;
        while(f >> q >> y >> z) n << 2.0*(q - 0.3) << " " << 2.0*y << " " << 2.0*(z + 0.1) << "\n";
    }
    std::string t = text(g);
    t.replace(t.find(ship), std::string(ship).size(), "coral_hp_ship.gdf at 0.3 0 -0.1 scale 0.5");
    {
        coral_case z;
        std::ostringstream out;
        z.msg_out = &out; z.m.msg = &out;
        z.read_string(t, ".");
        timeint ti(z.run.ti);
        ti.initialize(z.m, 0.0);
        double d = 0.0;
        for(const auto &l : z.m.load_list) if(auto *q = dynamic_cast<hull_propeller*>(l.get())) d = q->deduction();
        check(std::fabs(d/t0 - 1.0) < 1e-6, fmt("at and scale: t %.6f and %.6f", d, t0));
    }
    std::remove("coral_hp_ship.gdf");
}

static void test_sides()
{
    std::cout<<"sides, headings, the ship"<<std::endl;
    options o;
    {
        std::ifstream f("coral_prop_e779a.txt");
        std::stringstream t;
        t << f.rdbuf();
        std::string x = t.str();
        x.replace(x.find("rotation right"), 14, "rotation left");
        std::ofstream("coral_hp_left.txt") << x;
    }
    options l = o, s = o;
    l.geo = "coral_hp_left.txt";
    l.more = "save_wake coral_hp_l.txt save_effective coral_hp_le.txt";
    for(int e = 0; e < 2; ++e)
    {
        std::ofstream f(e ? "coral_hp_wl.txt" : "coral_hp_wr.txt");
        for(int i = 0; i < 12; ++i) for(int j = 0; j < 24; ++j) {const double r = 0.2*(i + 1), q = 2.0*M_PI*j/24; f << r << " " << 15*j << " " << ux(r, q) + (e ? -0.1 : 0.1)*std::exp(-r*r)*std::sin(q) << " 0 0\n";}
    }
    o.wf = "coral_hp_wr.txt";
    l.wf = "coral_hp_wl.txt";
    // the hull off the middle: a side force that goes to the other side in the mirror
    o.at = "at 0 0.05 0";
    l.at = "at 0 -0.05 0";
    o.more = "save_wake coral_hp_r.txt save_effective coral_hp_re.txt";
    sim a(o), b(l);
    a.steps(40);
    b.steps(40);
    double worst = 0.0;
    for(const char *q : {"P_hull_force", "P_hull_force_p", "P_t", "P_wake_interaction", "P_wake_contraction", "P_KT"}) worst = std::max(worst, std::fabs(a.value(q)/b.value(q) - 1.0));
    check(worst < 1e-7, fmt("a left-handed one with the hull on the other side: the same (%.1e)", worst));
    double off = 0.0, side = 1.0;
    bool ok = true;
    for(const std::string e : {"", "e"})
    {
        prop_inflow wa, wb;
        std::string msg;
        ok = ok && wa.read("coral_hp_r" + e + ".txt", msg) && wb.read("coral_hp_l" + e + ".txt", msg);
        double most = 0.0;
        for(int k = 0; k < 12 && ok; ++k)
        {
            const Vec3 x(0.0, 0.7*std::sin(0.5*k), 0.7*std::cos(0.5*k)), u = wa.at(x, 1.0), v = wb.at(Vec3(0.0, -x.y(), x.z()), 1.0);
            off = std::max(off, (u - Vec3(v.x(), -v.y(), v.z())).norm());
            most = std::max(most, std::fabs(u.x() - wa.at(Vec3(0.0, -x.y(), x.z()), 1.0).x()));
        }
        side = std::min(side, most);
    }
    check(ok && off < 3e-6 && side > 1e-3, fmt("their wake files, the hull's and the effective one, are mirror images (%.1e)", off));
    for(const char *f : {"coral_hp_left.txt", "coral_hp_l.txt", "coral_hp_r.txt", "coral_hp_le.txt", "coral_hp_re.txt", "coral_hp_wl.txt"}) std::remove(f);
    // a ship that moves in water at rest, and the force on it
    s.at = o.at;
    s.wf = o.wf;
    s.moving = true;
    sim c(s);
    c.steps(40);
    worst = 0.0;
    for(const char *q : {"P_hull_force", "P_t", "P_wake_interaction", "P_wake_contraction", "P_KT"}) worst = std::max(worst, std::fabs(a.value(q)/c.value(q) - 1.0));
    check(worst < 1e-5, fmt("a ship under way instead of a stream: the same (%.1e)", worst));
    const hull_propeller &h = c.get<hull_propeller>();
    VecX f = VecX::Zero(c.c.m.ndof()), z = VecX::Zero(a.c.m.ndof());
    h.eval(c.c.m, 0.0, f);
    a.get<hull_propeller>().eval(a.c.m, 0.0, z);
    check(std::fabs(f(0) + c.value("P_hull_force")) < 1e-9*std::fabs(f(0)) && std::fabs(f(1)) > 1e-4 && (z.size() == 0 || z.norm() == 0.0), fmt("the force is on the ship: %.4f N along, %.4f N to the side of the propeller", f(0), f(1)));
    // moment about the ship's centre: the hull's force acts on the hull. The force on a hull to port (+y) of the shaft draws it to starboard
    check(f(1) < 0.0, "the hull is drawn towards the shaft");
    std::remove("coral_hp_wr.txt");
    // turned about z with everything
    options t;
    t.heading = 0.5*M_PI;
    {
        std::ifstream g(ship);
        std::ofstream n("coral_hp_turned.gdf");
        std::string l1;
        for(int k = 0; k < 4 && std::getline(g, l1); ++k) n << l1 << "\n";
        n.precision(14);
        double x, y, q;
        while(g >> x >> y >> q) n << -(y + 0.05) << " " << x << " " << q << "\n";
    }
    std::string u = text(t);
    u.replace(u.find(ship), std::string(ship).size(), "coral_hp_turned.gdf");
    coral_case d;
    std::ostringstream out;
    d.msg_out = &out; d.m.msg = &out;
    d.read_string(u, ".");
    timeint ti(d.run.ti);
    ti.initialize(d.m, 0.0);
    options r;
    r.at = o.at;
    sim e(r);
    double td = 0.0;
    for(const auto &q : d.m.load_list) if(auto *w = dynamic_cast<hull_propeller*>(q.get())) td = w->deduction();
    check(std::fabs(td/e.value("P_t") - 1.0) < 1e-6, fmt("everything turned by 90 deg: t %.6f and %.6f", td, e.value("P_t")));
    std::remove("coral_hp_turned.gdf");
}

static void test_state()
{
    std::cout<<"restart"<<std::endl;
    options o;
    o.moving = true;
    sim a(o);
    a.steps(29);                                            // between two looks
    std::vector<double> v;
    a.ti->save_state(v);
    a.c.m.save_state(v);
    sim b(o);
    size_t k = 0;
    check(b.ti->load_state(b.c.m, v, k) && b.c.m.load_state(v, k) && k == v.size(), "a state is read, all of it");
    b.k = a.k;
    a.steps(20);
    b.steps(20);
    double worst = 0.0;
    for(const char *n : {"P_hull_force", "P_hull_force_p", "P_t", "P_wake_interaction", "P_wake_contraction", "P_wake_change", "P_KT", "P_KQ"}) worst = std::max(worst, std::fabs(a.value(n)/b.value(n) - 1.0));
    check(worst < 1e-12, fmt("20 steps after a restart: as without it (%.1e)", worst));
    v.resize(v.size() - 20);
    sim c(o);
    k = 0;
    check(!(c.ti->load_state(c.c.m, v, k) && c.c.m.load_state(v, k)), "a short state is refused");
}

static void test_input()
{
    std::cout<<"input"<<std::endl;
    std::ostringstream msg;
    auto read = [&](const std::string &t, bool only) {coral_case c; c.check_only = only; c.msg_out = &msg; c.m.msg = &msg; c.read_string(t, ".");};
    options o;
    o.link = false;
    const std::string t = text(o), l = std::string("hull_propeller P hull ") + ship;
    check(!throws([&] {read(t + l + " at 0 0 0 scale 1 core 0.05 looks 2 no_interaction no_contraction save_wake a save_effective b\n", true);}) && !throws([&] {read(t + l + "\n", false);}), "the line is read");
    check(throws([&] {read(t + l + " lookz 3\n", true);}, "lookz") && throws([&] {read(t + "hull_propeller P\n", true);}, "hull") && throws([&] {read(t + "hull_propeller Q hull " + ship + "\n", false);}, "Q")
          && throws([&] {read(l + "\n" + t, false);}, "P") && throws([&] {read(t + l + " looks 0\n", false);}, "looks") && throws([&] {read(t + l + " core -1\n", false);}, "core")
          && throws([&] {read(t + l + " scale 0\n", false);}, "scale") && throws([&] {read(t + l + "\n" + l + "\n", false);}, "already") && throws([&] {read(t + "hull_propeller P hull not_there.gdf\n", false);}, "not_there"), "errors with their line");
    std::string d = t;
    d.replace(d.find(" nu 1.1e-6"), 10, " nu 1.1e-6 thrust_deduction 0.1");
    check(throws([&] {read(d + l + "\n", false);}, "thrust_deduction"), "a thrust_deduction given too: an error");
    options f;
    f.at = "at -0.2 0 0";
    check(throws([&] {sim s(f);}, "into the disc"), "a hull in the disc of the propeller: an error at the start");
}

int main(int argc, char **argv)
{
    if(threads() < 2) set_threads(4);
    files();
    const std::vector<std::pair<std::string, void(*)()>> all = {{"hull", test_hull}, {"effective", test_effective}, {"exchange", test_exchange}, {"boss", test_boss}, {"options", test_options}, {"sides", test_sides},
                                                                {"state", test_state}, {"input", test_input}};
    // names of parts, or all of them
    for(const auto &t : all)
    {
        bool run = argc < 2;
        for(int i = 1; i < argc; ++i) run = run || t.first == argv[i];
        try {if(run) t.second();} catch(const std::exception &e) {check(false, t.first + ": " + e.what());}
    }
    std::remove(ship);
    std::remove(layer);
    std::cout<<(nfail ? std::to_string(nfail) + " failed" : "all passed")<<std::endl;
    return nfail ? 1 : 0;
}
