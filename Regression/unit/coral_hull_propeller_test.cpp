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
// REEF3D::CORAL unit test of a propeller behind its ship (coral/io/coral_hull_propeller, coral/panel/coral_panel_hull_potential and _hull_dipoles, coral/prop/coral_prop_effective).
// The flow about a hull: a sphere in a stream and beside a source against the exact solution, forces from the sources and from the pressures, the water plane against a
// second sphere, errors of the mesh. The contraction of a sheared wake against the exact solution for a constant w/r, conservation of w/r. Both together, a spheroid
// ahead of E779A: force and velocities against a second computation in this test with other means, the thrust deduction against the momentum theory (Dickmann), a boss that ends in the hub,
// the force on the ship, repetition, options, wake files, left-handed, another heading, restart, errors of the input.
// Pressures on the hull (coral/io/coral_hull_pressure): the potential 0 on the water plane against sources with a twin of the other sign and against exact solutions for half a sphere and a plate on the water, the pressures
// against a second computation with other means and, for the propeller alone, against the sound of its blades (FW-H), a plate (factor 2), ship under way, left-handed, restart, file.
// Revolutions from the balance of the forces (coral/io/coral_self_propulsion): against an ordinary run, from other starts, given thrust, given deduction, identity, with a cavity.
// Author: Ahmet Soydan
#include"coral/core/coral_model.h"
#include"coral/core/coral_parallel.h"
#include"coral/io/coral_hull_pressure.h"
#include"coral/io/coral_hull_propeller.h"
#include"coral/io/coral_input.h"
#include"coral/io/coral_self_propulsion.h"
#include"coral/panel/coral_panel_green.h"
#include"coral/panel/coral_panel_hull_dipoles.h"
#include"coral/panel/coral_panel_hull_potential.h"
#include"coral/prop/coral_prop_effective.h"
#include"coral/prop/coral_prop_flow.h"
#include"coral/prop/coral_prop_inflow.h"
#include"coral/prop/coral_prop_load.h"
#include<algorithm>
#include<cmath>
#include<complex>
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

static int nfail = 0, argc_ = 0;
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
    double turns = 1.0, heading = 0.0, drift = 0.0;             // m/s to the side, of a ship under way
    std::string more, geo = "coral_prop_e779a.txt", at, wf = layer, first, last, words;     // lines before the propeller and at the end, words on its line
    bool wake = true, link = true, moving = false;
    int steps = 32;
};
static std::string text(const options &o)
{
    std::ostringstream s;
    s.precision(15);
    const double c = std::cos(o.heading), d = std::sin(o.heading);
    s << "gravity 0 0 0\nrho 1000\ntime dt " << 1.0/(rps*o.steps) << " end " << o.turns/rps << "\n";
    s << o.first;
    if(o.moving) s << "body ship mass 1e9 inertia 1e9 1e9 1e9 cog 0.5 0 0 velocity " << Va*c - o.drift*d << " " << Va*d + o.drift*c << " 0\n";
    s << "propeller P body " << (o.moving ? "ship" : "ground") << " file " << o.geo << " hub 0 0 " << hz << " rps " << rps << " nu 1.1e-6 speed " << (o.moving ? 0.0 : Va) << " steps " << o.steps
      << " panels 12 8 5 downstream " << -c << " " << -d << " 0" << (o.wake ? " wake_field " + o.wf : "") << o.words << "\n";
    if(o.link) s << "hull_propeller P hull " << ship << " " << o.at << " " << o.more << "\n";
    s << o.last;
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
    const std::string P = std::string("hull_pressure P hull ") + ship, S = "self_propulsion P resistance 20 ";
    auto rudder = [](const std::string &a) {return "lift_plane water none\nlift_section naca polar coral_hp_flat.txt\nfoil R body ground section naca root -1 0 -0.7 tip -1 0 -0.4 chord 0.1 elements 4 angle 0 current -1 0 0 no_waves\n" + a;};
    {
        std::ofstream q("coral_hp_flat.txt");
        for(int i = -18; i <= 18; ++i) q << 10*i << " " << std::sin(M_PI*i/9.0) << " 0.01 0\n";
    }
    check(!throws([&] {read(t + P + " at 0 0 0 scale 1 turns 3 harmonics 2 reach 7 deep save a\nself_propulsion P resistance 9 tow 1 thrust_deduction 0.1 turns 3 tolerance 0.01 runs 5 threads 2 save b\n", true);})
          && throws([&] {read(t + P + " reech 3\n", true);}, "reech") && throws([&] {read(t + "hull_pressure P\n", true);}, "hull") && throws([&] {read(t + P + "\n", false);}, "40") && throws([&] {read(t + P + " harmonics 0\n", false);}, "harmonics")
          && throws([&] {read(t + P + " scale 0\n", false);}, "scale") && throws([&] {read(t + "hull_pressure Q hull " + ship + "\n", false);}, "Q"), "hull_pressure: read, errors with their line, too few steps");
    check(throws([&] {read(t + "self_propulsion P\n", true);}, "resistance") && throws([&] {read(t + S + "thrust 3\n", true);}, "resistance") && throws([&] {read(t + "self_propulsion P thrust 3 tow 1\n", true);}, "tow")
          && throws([&] {read(t + S + "tow 30\n", false);}, "nothing to do") && throws([&] {read(t + "acoustics\nacoustic_observer o 0 0 -9\n" + S + "\n", false);}, "acoustics") && throws([&] {read(t + S + "thrust_deduction -1\n", false);}, "deduction")
          && throws([&] {read(t + S + "turns 1\n", false);}, "turns") && throws([&] {read(rudder(t) + "slipstream R P\n" + S + "\n", false);}, "slipstream") && throws([&] {read(t + "self_propulsion P resistance 1000 turns 2 runs 2 threads 3\n", false);}, "not found in 2 runs") && throws([&] {read(S + "\n" + t, false);}, "P")
          && threads() == 4, "self_propulsion: errors with their line, an end after so many runs");
    options f;
    f.at = "at -0.2 0 0";
    check(throws([&] {sim s(f);}, "into the disc"), "a hull in the disc of the propeller: an error at the start");
}

using cd = std::complex<double>;
static Vec3 up_down(const Vec3 &x) {return Vec3(x.x(), x.y(), -x.z());}

// velocity of dipoles 1 on a panel: the vortices along its edges, with the angles at their ends
static Vec3 ring(const panel &q, const Vec3 &x)
{
    Vec3 v = Vec3::Zero();
    for(int k = 0; k < q.nv; ++k)
    {
        const Vec3 a = x - q.v[k], b = x - q.v[(k + 1)%q.nv], t = (a - b).normalized(), d = a - a.dot(t)*t;
        if((a - b).norm() > 0.0) v -= (a.dot(t)/a.norm() - b.dot(t)/b.norm())/(4.0*M_PI*d.squaredNorm())*t.cross(d);
    }
    return v;
}
// root mean square over the area: of a - b, and of b
static double rms(const hull_dipoles &h, const std::function<double(int)> &a, const std::function<double(int)> &b)
{
    double e = 0.0, q = 0.0;
    for(int i = 0; i < h.size(); ++i) {e += std::pow(a(i) - b(i), 2)*h.at(i).area; q += std::pow(b(i), 2)*h.at(i).area;}
    return std::sqrt(e/q);
}
static double rms(const hull_dipoles &h, const std::vector<Vec3> &a, const std::vector<Vec3> &b, double within=1e9)
{
    double e = 0.0, q = 0.0;
    for(int i = 0; i < h.size(); ++i) if(h.at(i).c.norm() < within) {e += (a[i] - b[i]).squaredNorm()*h.at(i).area; q += b[i].squaredNorm()*h.at(i).area;}
    return std::sqrt(e/q);
}
static void test_plane()
{
    std::cout<<"potential 0 on the water plane"<<std::endl;
    const double R = 0.5;
    const Vec3 at(0.9, 0.2, -0.6);
    auto outer = [&](const Vec3 &x) {return Vec3(of_source(x, at, 1.0) - of_source(x, up_down(at), 1.0));};
    // a closed body below the water, and the same with a twin above whose sources have the other sign, in water without end
    double e[2][2];
    for(int k = 0; k < 2; ++k)
    {
        const panel_mesh m = panel_mesh::sphere(R, -0.8, k ? 48 : 24, k ? 24 : 12);
        panel_mesh two = m;
        for(const panel &q : m.p)
        {
            std::vector<Vec3> v;
            for(int l = q.nv - 1; l >= 0; --l) v.push_back(up_down(q.v[l]));
            two.add(v, 0);
        }
        const hull_dipoles a(m);
        const hull_potential b(two, false);
        std::vector<Vec3> va, vb, u;
        for(int i = 0; i < a.size(); ++i) va.push_back(outer(a.at(i).c));
        for(int i = 0; i < b.size(); ++i) vb.push_back(outer(b.at(i).c));
        const VecX sb = b.sources(vb);
        const auto f = a.answer(va);
        for(int i = 0; i < a.size(); ++i) u.push_back(b.velocity(sb, a.at(i).c, i));
        e[k][0] = rms(a, [&](int i) {return f.phi(i);}, [&](int i) {return b.potential(sb, a.at(i).c, i);});
        e[k][1] = rms(a, f.v, u);
        if(k) continue;
        // no water through the panels; the potential on them is the one from outside
        const VecX s = a.dipoles(va);
        double wall = -1e9, low = 1e9, skin = 0.0, plane = 0.0, big = 0.0, mean = 0.0, S = 0.0;
        for(int i = 0; i < a.size(); ++i) {mean += s(i)*a.at(i).area; S += a.at(i).area; big = std::max(big, va[i].norm());}
        for(int i = 0; i < a.size(); i += 7)
        {
            const panel &q = a.at(i);
            const double h = 1e-3*q.size;
            const double p0 = a.potential(s, q.c + h*q.n), p1 = a.potential(s, q.c + 2.0*h*q.n);
            Vec3 v = va[i];
            for(int j = 0; j < a.size(); ++j) v += s(j)*(ring(a.at(j), q.c) - up_down(ring(a.at(j), up_down(q.c))));
            wall = std::max(wall, q.n.dot(v)); low = std::min(low, q.n.dot(v));
            skin = std::max(skin, std::fabs(2.0*p0 - p1 - f.phi(i)));
            plane = std::max(plane, std::fabs(a.potential(s, Vec3(q.c.x(), q.c.y(), 0.0))));
        }
        // what the flat panels let through is the same everywhere
        check(wall - low < 1e-12*big && std::fabs(wall) < 2e-3*big && skin < 1e-5 && plane < 1e-15,
              fmt("a ball below the water: %.1e m/s through its panels, the same through all (%.1e), beside %.2f outside; the potential on them is that beside them (%.1e), on the water plane %.1e", wall, wall - low, big, skin, plane));
        check(std::fabs(mean/S) < 0.02*s.cwiseAbs().maxCoeff(), fmt("closed below the water: mean of the dipoles %.1e of the largest one", mean/S/s.cwiseAbs().maxCoeff()));
        // one panel from far away: a dipole and its image
        VecX one = VecX::Zero(a.size());
        one(5) = 1.0;
        const Vec3 x(7.0, 3.0, -4.0);
        const panel &q = a.at(5);
        auto dip = [&](const Vec3 &x) {const Vec3 d = x - q.c; return q.area*q.n.dot(d)/(4.0*M_PI*std::pow(d.norm(), 3));};
        const double far = a.potential(one, x)/(dip(x) - dip(up_down(x)));
        check(std::fabs(far - 1.0) < 1e-3, fmt("one panel from far away over a dipole with its image: %.6f", far));
    }
    check(e[1][0] < 0.04 && e[1][0] < 0.7*e[0][0] && e[1][1] < 0.04 && e[1][1] < 0.6*e[0][1], fmt("a ball beside a source, against sources with a twin of the other sign above: potential %.4f, velocity %.4f; with panels of twice the size %.4f, %.4f", e[1][0], e[1][1], e[0][0], e[0][1]));
    // half a sphere: in water that goes up, phi = W z (1 + R^3/(2 r^3)), and beside a source: sum n/(n + 1) R^(2n+1)/(r r0)^(n+1) P_n. Water goes through the plane
    auto beside = [&](const Vec3 &x, const Vec3 &y)
    {
        const double r = x.norm()*y.norm()/(R*R), c = x.dot(y)/(x.norm()*y.norm());
        double P0 = 1.0, P1 = c, o = 0.0;
        for(int n = 1; n < 200; ++n)
        {
            if(n > 1) {const double P = ((2*n - 1)*c*P1 - (n - 1)*P0)/n; P0 = P1; P1 = P;}
            o += n/(n + 1.0)*P1/std::pow(r, n + 1.0);
        }
        return o/(4.0*M_PI*R);
    };
    const Vec3 y(0.65, 0.1, -0.3);
    double g[2][6];
    for(int k = 0; k < 2; ++k)
    {
        const int n = k ? 32 : 16;
        panel_mesh m = panel_mesh::sphere(R, 0.0, 2*n, n/2);
        // every fifth panel in five strips: the middle ones have no corner in common with the panels above and below them
        {
            const panel_mesh whole = m;
            m.p.clear();
            for(size_t i = 0; i < whole.p.size(); ++i)
            {
                const panel &q = whole.p[i];
                if(q.nv < 4 || i%5) {m.p.push_back(q); continue;}
                auto cut = [&](int a, int b, int l) {return Vec3(q.v[a] + (q.v[b] - q.v[a])*l/5.0);};
                for(int l = 0; l < 5; ++l) m.add({cut(0, 1, l), cut(0, 1, l + 1), cut(3, 2, l + 1), cut(3, 2, l)}, 0);
            }
        }
        const hull_dipoles h(m);
        const int N = h.size();
        std::vector<Vec3> v(N), w(N);
        auto f = h.answer(std::vector<Vec3>(N, Vec3::UnitZ()));
        double F = 0.0, exact = 0.0;
        for(int i = 0; i < N; ++i)
        {
            const Vec3 r = h.at(i).c.normalized();
            w[i] = 0.5*(Vec3::UnitZ() - 3.0*r.z()*r);
            F += f.phi(i)*h.at(i).area*h.at(i).n.z(); exact += 0.5*h.at(i).c.z()*h.at(i).area*h.at(i).n.z();
        }
        g[k][0] = rms(h, [&](int i) {return f.phi(i);}, [&](int i) {return 0.5*h.at(i).c.z();});
        g[k][1] = rms(h, f.v, w);
        g[k][4] = std::fabs(F/exact - 1.0);
        double top = 0.0;
        for(int i = 0; i < N; ++i) for(int l = 0; l < h.at(i).nv; ++l) if(h.at(i).v[l].z() > -1e-9) top = std::max(top, (f.v[i] - w[i]).norm());
        g[k][5] = top;
        for(int i = 0; i < N; ++i)
        {
            const Vec3 c = R*h.at(i).c.normalized();
            v[i] = of_source(h.at(i).c, y, -1.0) - of_source(h.at(i).c, up_down(y), -1.0);          // potential 1/(4 pi r)
            for(int l = 0; l < 3; ++l) {const Vec3 d = 1e-5*Vec3::Unit(l); w[i](l) = (beside(c + d, y) - beside(c + d, up_down(y)) - beside(c - d, y) + beside(c - d, up_down(y)))/2e-5;}
        }
        f = h.answer(v);
        g[k][2] = rms(h, [&](int i) {return f.phi(i);}, [&](int i) {const Vec3 c = R*h.at(i).c.normalized(); return beside(c, y) - beside(c, up_down(y));});
        g[k][3] = rms(h, f.v, w);
    }
    check(g[1][0] < 0.005 && g[1][4] < 0.004 && g[1][1] < 0.02 && g[1][1] < 0.5*g[0][1] && g[1][5] < 0.005, fmt("at the water line the velocity is at most %.4f of the stream's off; ", g[1][5]) + fmt("half a sphere in the water plane, water that goes up: potential %.4f off the exact one, force %.4f, velocity %.4f; with panels of twice the size %.4f, %.4f", g[1][0], g[1][4], g[1][1], g[0][0], g[0][1]));
    check(g[1][2] < 0.02 && g[1][2] < 0.6*g[0][2] && g[1][3] < 0.1 && g[1][3] < 0.7*g[0][3], fmt("the same beside a source: potential %.4f off the exact one, velocity %.4f; with panels of twice the size %.4f, %.4f", g[1][2], g[1][3], g[0][2], g[0][3]));
    // a plate on the water, 1e-4 of its radius deep, like a counter: phi = -2/pi sqrt(R^2 - r^2) for water that goes up with 1 m/s (a plate moved in water without end). There sources with an
    // image of the other sign have no velocity along the plate
    double p[2][4];
    for(int k = 0; k < 2; ++k)
    {
        const int n = k ? 16 : 8;
        const hull_dipoles h(panel_mesh::cylinder(1.0, 1e-4, 4*n, 1, n));
        const auto f = h.answer(std::vector<Vec3>(h.size(), Vec3::UnitZ()));
        auto on = [&](int i) {return std::max(0.0, 1.0 - h.at(i).c.head(2).squaredNorm());};
        std::vector<Vec3> w(h.size());
        double F = 0.0;
        for(int i = 0; i < h.size(); ++i) {const Vec3 &c = h.at(i).c; w[i] = Vec3(0, 0, -1); if(on(i) > 0.0) w[i] += 2.0/M_PI/std::sqrt(on(i))*Vec3(c.x(), c.y(), 0.0); F += f.phi(i)*h.at(i).area*h.at(i).n.z();}
        p[k][0] = rms(h, [&](int i) {return f.phi(i);}, [&](int i) {return -2.0/M_PI*std::sqrt(on(i));});
        p[k][1] = rms(h, f.v, w, 0.8);
        p[k][3] = rms(h, f.v, w, 0.985);
        p[k][2] = std::fabs(F/(4.0/3.0) - 1.0);
    }
    check(throws([&] {hull_potential x(panel_mesh::sphere(R, 0.0, 16, 4), false);}, "closed"), "half a sphere is no closed body without the water plane");
    check(p[1][0] < 0.06 && p[1][0] < 0.7*p[0][0] && p[1][1] < 0.04 && p[1][1] < 0.7*p[0][1] && p[1][3] < 0.06 && p[1][2] < 0.05 && p[1][2] < 0.7*p[0][2],
          fmt("a plate on the water: potential %.4f, velocity %.4f (with the panels at the rim %.4f), force %.4f off the exact ones; with panels of twice the size", p[1][0], p[1][1], p[1][3], p[1][2]) + fmt(" %.4f, %.4f, %.4f", p[0][0], p[0][1], p[0][2]));
}

// pressures: the propeller of the other tests, 80 steps (two harmonics), the last quarter of the first revolution
static options pulse(const std::string &words="") {options o; o.link = false; o.steps = 80; o.last = std::string("hull_pressure P hull ") + ship + " turns 1 " + words + "\n"; return o;}
static void test_pressure()
{
    std::cout<<"pressures on the hull"<<std::endl;
    options o = pulse("save coral_hp_pp");
    o.moving = true;                                            // a ship that drifts
    o.drift = 0.3;
    sim a(o);
    const prop_load &p = a.get<prop_load>();
    const hull_pressure &h = a.get<hull_pressure>();
    const hull_place where = place(h.hull(), p, "test");
    a.steps(60);
    const int n = h.hull().size();
    bool early = h.done();
    // once more: the water at own times, own matrices, the time derivative of the sines through them
    const double w = 2.0*M_PI*rps*4.0, R = p.flow().geometry().tip_radius();
    double grad = 0.0, fast = 0.0;
    MatX f = MatX::Zero(4*n, 20), g = f;
    // panels on the hub of the propeller, or nearer to it than its panels are long: seen from there, and no water through it
    std::vector<Vec3> eye = where.X;
    int on = 0;
    {
        const prop_geometry &q = p.flow().geometry();
        const double w = 3.0*M_PI*q.root_radius()/(4.0*p.settings().flow.nh);
        for(Vec3 &x : eye)
        {
            const double r = std::hypot(x.y(), x.z()), rh = q.hub_radius(x.x());
            if(!(rh > 0.0) || r >= rh + w) continue;
            ++on;
            x = Vec3(x.x(), x.y()/r*(rh + w), x.z()/r*(rh + w));
        }
    }
    const int each = 9;                                         // the propeller alone at some panels only
    for(int k = 0; k < 20; ++k)
    {
        a.steps(1);
        const MatX W = p.flow().faded_wake();                   // what it is good for: "slipstream"
        parallel_for(n, [&](int i)
        {
            Vec3 v = p.flow().velocity(eye[i], 0.0, 0.0, true, &W);
            if(eye[i] != where.X[i]) {const double t = std::atan2(eye[i].z(), eye[i].y()), q = v.y()*std::cos(t) + v.z()*std::sin(t); v -= q*Vec3(0.0, std::cos(t), std::sin(t));}
            v = where.A*v;
            const Vec3 u = v - up_down(where.A*p.flow().velocity(where.Y[i], 0.0, 0.0, true, &W));
            g(4*i, k) = p.flow().potential(eye[i], &W);
            f(4*i, k) = g(4*i, k) - p.flow().potential(where.Y[i], &W);
            for(int j = 0; j < 3; ++j) {f(4*i + 1 + j, k) = u(j); g(4*i + 1 + j, k) = v(j);}
        });
        if(k) continue;
        for(int i = 0; i < n; i += each)
            for(int j = 0; j < 3; ++j)
            {
                const Vec3 d = 1e-3*R*Vec3::Unit(j);
                if(where.X[i].norm() < 1.5*R) continue;         // not across the end of the hub
                grad = std::max(grad, std::fabs((p.flow().potential(where.X[i] + d, &W) - p.flow().potential(where.X[i] - d, &W))/(2e-3*R) - p.flow().velocity(where.X[i], 0.0, 0.0, true, &W)(j)));
                fast = std::max(fast, p.flow().velocity(where.X[i]).norm());
            }
    }
    MatX A(n, n), B(n, n), D(n, n);
    double area = 0.0;
    for(int j = 0; j < n; ++j) area += h.hull().at(j).area;
    parallel_for(n, [&](int i)
    {
        for(int j = 0; j < n; ++j)
        {
            double s;
            Vec3 u, v;
            const Vec3 &x = h.hull().at(i).c;
            rankine_panel(h.hull().at(j), x, i == j, s, u);
            rankine_panel(h.hull().at(j), up_down(x), false, s, v);
            A(i, j) = h.hull().at(i).n.dot(ring(h.hull().at(j), x) - up_down(ring(h.hull().at(j), up_down(x)))) + h.hull().at(j).area/std::pow(area, 1.5);        // a closed body: the mean 0
            D(i, j) = -h.hull().at(j).n.dot(u - v)/(4.0*M_PI);
            B(i, j) = h.hull().at(i).n.dot(u + up_down(v));
        }
    });
    auto at = [&](const VecX &s, int i)
    {
        Vec3 u = Vec3::Zero();
        for(int j = 0; j < n; ++j)
        {
            double q;
            Vec3 c, d;
            rankine_panel(h.hull().at(j), h.hull().at(i).c, i == j, q, c);
            rankine_panel(h.hull().at(j), up_down(h.hull().at(i).c), false, q, d);
            u += s(j)*(c + up_down(d));
        }
        return u;
    };
    // along the hull: from the same fit, checked with exact velocities in "plane"
    panel_mesh same;
    for(int i = 0; i < n; ++i) same.p.push_back(h.hull().at(i));
    const hull_dipoles fit(same);
    VecX b(n);
    const Vec3 U(-Va, -o.drift, 0);
    for(int i = 0; i < n; ++i) b(i) = -h.hull().at(i).n.dot(U);
    const VecX sU = B.partialPivLu().solve(b);
    const auto lu = A.partialPivLu();
    double worst = 0.0, alone = 0.0, big = 0.0;
    for(int q = 1; q <= 2; ++q)
    {
        std::vector<Eigen::Vector4cd> c(n, Eigen::Vector4cd::Zero()), one = c;
        for(int k = 0; k < 20; ++k)
        {
            const cd z = 0.1*std::exp(cd(0.0, -q*w*(61 + k)/(80.0*rps)));
            for(int i = 0; i < n; ++i) for(int j = 0; j < 4; ++j) {c[i](j) += z*f(4*i + j, k); one[i](j) += z*g(4*i + j, k);}
        }
        VecX x(n), y(n);
        std::vector<Vec3> re(n), im(n);
        for(int i = 0; i < n; ++i)
        {
            if(where.in[i] > 0.0) c[i].setZero();
            const Eigen::Vector3cd v = c[i].tail(3);
            re[i] = v.real(); im[i] = v.imag();
            x(i) = -h.hull().at(i).n.dot(re[i]); y(i) = -h.hull().at(i).n.dot(im[i]);
        }
        const VecX fr = D*lu.solve(x), fi = D*lu.solve(y);
        const auto ur = fit.answer(re), ui = fit.answer(im);
        for(int i = 0; i < n; ++i) big = std::max(big, q == 1 ? std::abs(h.pressure(1, i)) : 0.0);
        for(int i = 0; i < n; i += each)
        {
            const Vec3 V = U + at(sU, i);
            const Eigen::Vector3cd v = c[i].tail(3) + ur.v[i].cast<cd>() + cd(0, 1)*ui.v[i].cast<cd>(), v1 = one[i].tail(3);
            const cd P = -1000.0*(cd(0.0, q*w)*(c[i](0) + fr(i) + cd(0, 1)*fi(i)) + V.cast<cd>().dot(v));
            const cd P1 = -1000.0*(cd(0.0, q*w)*one[i](0) + U.cast<cd>().dot(v1));
            if(where.in[i] == 0.0) {worst = std::max(worst, std::abs(P - h.pressure(q, i))); alone = std::max(alone, std::abs(P1 - h.free(q, i)));}
            else worst = std::max(worst, std::abs(h.pressure(q, i)));
        }
    }
    check(!early && h.done() && h.harmonics() == 2 && worst < 1e-6*big && alone < 1e-6*big && on > 0, fmt("against a second computation: %.1e of the largest amplitude %.2f Pa, the propeller alone %.1e", worst/big, big, alone/big) + fmt("; %.0f panels on the hub", (double)on));
    check(grad < 1e-3*fast, fmt("the velocity of the propeller is the gradient of its potential: %.1e of %.4f m/s", grad/fast, fast));
    {
        // smaller steps: a look at every second one, the same field (still in the first revolution, so not the same to the last digit)
        options fine = o;
        fine.steps = 192;
        fine.last = std::string("hull_pressure P hull ") + ship + " turns 1 harmonics 1\n";
        sim c(fine);
        c.steps(192);
        const hull_pressure &q = c.get<hull_pressure>();
        double far = 0.0, all = 0.0;
        for(int i = 0; i < n; ++i) {far = std::max(far, std::abs(q.free(1, i) - h.free(1, i))); all = std::max(all, std::abs(h.free(1, i)));}
        check(q.harmonics() == 1 && far > 0.0 && far < 0.1*all, fmt("192 steps, a look at every second one: the propeller alone the same within %.3f", far/all));
    }
    double part = 0.0;
    Eigen::Vector3cd F = Eigen::Vector3cd::Zero();
    int hub = 0;
    for(int i = 0; i < n; ++i) {F -= h.pressure(1, i)*h.hull().at(i).area*h.hull().at(i).n.cast<cd>(); hub += where.in[i] > 0.0;}
    part = (F - h.force(1)).norm()/F.norm();
    // the file, and the message
    std::ifstream in("coral_hp_pp.dat");
    std::string l, head;
    int rows = 0;
    double off = 0.0;
    while(std::getline(in, l))
    {
        if(l[0] == '#') {head += l; continue;}
        std::istringstream s(l);
        double x[13];
        for(double &q : x) s >> q;
        if(s) {off = std::max(off, std::abs(std::polar(x[7], x[8]*M_PI/180.0) - h.pressure(1, rows))/big + (h.hull().at(rows).c - Vec3(x[0], x[1], x[2])).norm() + std::fabs(x[12] - std::abs(h.free(2, rows)))/big); ++rows;}
    }
    std::ifstream vtk("coral_hp_pp.vtk");
    // the largest one, and the largest one farther from the shaft than the tips, in the head for both harmonics
    bool both = true;
    int apart = 0;
    for(int j = 1; j <= 2; ++j)
    {
        double all = 0.0, out = 0.0;
        for(int i = 0; i < n; ++i)
        {
            const double p = std::abs(h.pressure(j, i));
            all = std::max(all, p);
            if(std::hypot(where.X[i].y(), where.X[i].z()) > a.get<prop_load>().flow().geometry().tip_radius()) out = std::max(out, p);
        }
        const size_t i = head.find("harmonic " + std::to_string(j)), e = std::min(head.find("harmonic " + std::to_string(j + 1)), head.size());
        const std::string part = head.substr(i, e - i), words = "outside the radius of the propeller ";
        const size_t q = part.find(words);
        both = both && std::fabs(std::stod(part.substr(part.find("amplitude ") + 10))/all - 1.0) < 1e-5 && (q == std::string::npos) == (out == all);
        if(q != std::string::npos) {++apart; both = both && std::fabs(std::stod(part.substr(q + words.size()))/out - 1.0) < 1e-5;}
    }
    check(both && apart, fmt("head: the largest amplitude, and outside the radius of the propeller where that is another one (%.0f of 2 harmonics)", (double)apart));
    check(part < 1e-14 && rows == n && off < 1e-3 && head.find("harmonic 2, 88 Hz") != std::string::npos && a.msg.str().find("largest amplitude") != std::string::npos && vtk.good(), fmt("force, file (%.0f panels, %.1e), message", rows, off));
    for(const char *x : {"coral_hp_pp.dat", "coral_hp_pp.vtk"}) std::remove(x);
}

// far from the propeller, at the blade rate: only the changing force of the blades is left, p = F.r/(4 pi r^3), exact with their pressures. The end of the computed slipstream must not show,
// nor its start; the same for slipstreams of another length
static void test_slipstream()
{
    std::cout<<"far from the propeller: the end of the slipstream"<<std::endl;
    const double R = 0.1136;
    std::vector<Vec3> at;
    for(double d : {6.0, 12.0, 30.0}) for(const Vec3 &e : {Vec3(1, 0, 0), Vec3(0, 0, -1), Vec3(0.6, 0.64, -0.48)}) at.push_back(Vec3(0, 0, hz) + d*R*e);
    {
        // small cubes there
        std::ofstream f("coral_hp_far.gdf");
        f.precision(12);
        f << "cubes\n1.0 9.81\n0 0\n" << 6*at.size() << "\n";
        const double a = 0.02*R;
        for(const Vec3 &x : at)
            for(int k = 0; k < 6; ++k)
            {
                const Vec3 n = (k%2 ? a : -a)*Vec3::Unit(k/2), u = a*Vec3::Unit((k/2 + 1)%3), v = (k%2 ? a : -a)*Vec3::Unit((k/2 + 2)%3);
                for(const Vec3 &y : {Vec3(x + n - u - v), Vec3(x + n + u - v), Vec3(x + n + u + v), Vec3(x + n - u + v)}) f << y.x() << " " << y.y() << " " << y.z() << "\n";
            }
    }
    {
        // a wake that shakes the thrust of four blades and the force across the shaft
        std::ofstream f("coral_hp_far.txt");
        for(int i = 0; i < 12; ++i) for(int j = 0; j < 24; ++j) {const double t = 2.0*M_PI*j/24; f << 0.2*(i + 1) << " " << 15*j << " " << 0.9 + 0.08*std::cos(4.0*t) + 0.05*std::cos(3.0*t) << " 0 0\n";}
    }
    struct result {std::vector<cd> p, exact, df, dp; cd F; std::string msg, head;};
    auto run = [&](const std::string &wake, const std::string &words, int turns)
    {
        options o;
        o.link = false; o.steps = 80; o.turns = turns; o.words = " wake_length " + wake; o.wf = "coral_hp_far.txt";
        o.last = "hull_pressure P hull coral_hp_far.gdf deep harmonics 1 save coral_hp_x " + words + "\n";
        sim a(o);
        prop_load &p = a.get<prop_load>();
        result r;
        r.p.assign(at.size(), 0.0);
        r.exact = r.p;
        r.F = 0.0;
        const double w = 2.0*M_PI*p.blade_rate();
        p.listener = [&](double t, const std::vector<prop_surface> &s)
        {
            if(std::lround(t*rps*80.0) <= turns*80 - 20) return;
            const cd e = 0.1*std::exp(cd(0.0, -w*t));
            for(const prop_surface &q : s)
            {
                const Vec3 f = q.p*q.dS*q.n;
                r.F += f.x()*e;
                for(size_t i = 0; i < at.size(); ++i) {const Vec3 d = at[i] - q.y; r.exact[i] += f.dot(d)/(4.0*M_PI*std::pow(d.norm(), 3))*e;}
            }
        };
        a.steps(turns*80);
        const hull_pressure &h = a.get<hull_pressure>();
        for(size_t i = 0; i < at.size(); ++i) for(int j = 0; j < 6; ++j) r.p[i] += h.free(1, (int)i*6 + j)/6.0;
        // across each cube: of the propeller alone, and with the answer of the cube, which comes from the velocity
        for(size_t i = 0; i < at.size(); ++i)
            for(int j = 0; j < 6; j += 2)
            {
                r.df.push_back(h.free(1, (int)i*6 + j + 1) - h.free(1, (int)i*6 + j));
                r.dp.push_back(h.pressure(1, (int)i*6 + j + 1) - h.pressure(1, (int)i*6 + j));
            }
        r.msg = a.msg.str();
        std::ifstream in("coral_hp_x.dat");
        std::string l;
        while(std::getline(in, l) && l[0] == '#') r.head += l + "\n";
        return r;
    };
    auto off = [&](const result &a, const std::vector<cd> &b) {double e = 0.0; for(size_t i = 0; i < at.size(); ++i) e = std::max(e, std::abs(a.p[i] - b[i])/std::abs(a.exact[i])); return e;};
    const result a = run("2 4", "", 3), b = run("3 3", "", 4), c = run("2 4", "turns 2", 2);
if(argc_ > 1) for(size_t i = 0; i < at.size(); ++i) std::printf("    %.0f R: exact %.3e Pa (%.0f), 2 4: %.4f, 3 3: %.4f, too early: %.4f off\n", (at[i] - Vec3(0, 0, hz)).norm()/R, std::abs(a.exact[i]), std::arg(a.exact[i])*57.3, std::abs(a.p[i] - a.exact[i])/std::abs(a.exact[i]), std::abs(b.p[i] - b.exact[i])/std::abs(b.exact[i]), std::abs(c.p[i] - c.exact[i])/std::abs(c.exact[i]));
    check(std::abs(a.F) > 0.01, fmt("the changing thrust: %.4f N; 6 to 30 radii away in three directions the pressure is that of the forces on the blades within %.3f and %.3f (slipstreams of 2 and 3 turns)", std::abs(a.F), off(a, a.exact), off(b, b.exact)));
    check(off(a, a.exact) < 0.15 && off(b, b.exact) < 0.15, "within 0.15");
    // the answer of a small cube is a fixed part of that difference, in every direction and everywhere, if potential and velocity are of one slipstream
    cd m = 0.0;
    double mm = 0.0, ec = 0.0;
    for(size_t i = 0; i < a.df.size(); ++i) {const double w = std::pow((at[i/3] - Vec3(0, 0, hz)).norm(), 6); m += w*a.dp[i]*std::conj(a.df[i]); mm += w*std::norm(a.df[i]);}
    m /= mm;
    for(size_t i = 0; i < at.size(); ++i)
    {
        double g = 0.0, e = 0.0;
        for(int j = 0; j < 3; ++j) {g += std::norm(a.df[3*i + j]); e += std::norm(a.dp[3*i + j] - m*a.df[3*i + j]);}
        ec = std::max(ec, std::sqrt(e/g)/std::abs(m));
if(argc_ > 1) std::printf("    cube %zu: %.4f\n", i, std::sqrt(e/g)/std::abs(m));
    }
    check(ec < 0.05, fmt("a small cube makes %.3f of the difference across it, everywhere within %.3f: velocity and potential are of one slipstream", m.real(), ec));
    check(off(a, b.p) < 0.05, fmt("slipstreams of 2 and 3 turns give the same within %.3f", off(a, b.p)));
    const std::string w = "fill the slipstream", v = "slipstream was not full yet";
    check(off(c, c.exact) > 2.0 && c.msg.find(w) != std::string::npos && c.head.find(v) != std::string::npos && a.msg.find(w) == std::string::npos && a.head.find(v) == std::string::npos,
          fmt("before it is full: %.1f times the right pressure off, and it says so", off(c, c.exact)));
    for(const char *x : {"coral_hp_far.gdf", "coral_hp_far.txt", "coral_hp_x.dat", "coral_hp_x.vtk"}) std::remove(x);
}

// a thin box (a thick one would speed the stream up), its lower side L x L, panels h, at z
static void box(const char *file, double L, double h, double z)
{
    std::ofstream f(file);
    f.precision(12);
    const int n = (int)std::lround(L/h) | 1;
    std::vector<std::string> q;
    auto put = [&](const Vec3 &a, const Vec3 &u, const Vec3 &v, int nu, int nv)     // normal u x v
    {
        for(int i = 0; i < nu; ++i) for(int j = 0; j < nv; ++j)
        {
            std::ostringstream s;
            s.precision(12);
            for(const Vec3 &x : {Vec3(a + u*i/nu + v*j/nv), Vec3(a + u*(i + 1)/nu + v*j/nv), Vec3(a + u*(i + 1)/nu + v*(j + 1)/nv), Vec3(a + u*i/nu + v*(j + 1)/nv)}) s << x.x() << " " << x.y() << " " << x.z() << "\n";
            q.push_back(s.str());
        }
    };
    const double a = 0.5*L, d = 0.02*L;
    const Vec3 X(L, 0, 0), Y(0, L, 0), Z(0, 0, d);
    put(Vec3(-a, -a, z), Y, X, n, n);
    put(Vec3(-a, -a, z + d), X, Y, 8, 8);
    put(Vec3(-a, -a, z), X, Z, 8, 1);
    put(Vec3(-a, a, z), Z, X, 1, 8);
    put(Vec3(-a, -a, z), Z, Y, 1, 8);
    put(Vec3(a, -a, z), Y, Z, 8, 1);
    f << "box\n1.0 9.81\n0 0\n" << q.size() << "\n";
    for(const auto &x : q) f << x;
}
static void test_plate()
{
    std::cout<<"a plate, a ship under way, sides, restart"<<std::endl;
    auto run = [&](options o, bool plate, const std::string &words) -> std::unique_ptr<sim>
    {
        o.steps = 40; o.link = o.wake = false;
        o.last = std::string("hull_pressure P hull ") + (plate ? "coral_hp_box.gdf at 0 0 -0.1 deep" : ship) + " turns 1 save coral_hp_x " + words + "\n";
        auto s = std::make_unique<sim>(o);
        return s;
    };
    {
        double e[2];
        cd f = 0.0;
        bool wet = false;
        for(int k = 0; k < 2; ++k)
        {
            box("coral_hp_box.gdf", 1.6, k ? 0.03 : 0.045, 0.0);
            auto a = run(options(), true, "");
            a->steps(40);
            const hull_pressure &h = a->get<hull_pressure>();
            int m = 0;
            for(int i = 0; i < h.hull().size(); ++i) if(h.hull().at(i).c.head(2).norm() < 1e-9 && h.hull().at(i).n.z() < 0.0) m = i;
            f = h.pressure(1, m)/h.free(1, m);
            wet = wet || h.hull().mirror();
            e[k] = std::abs(f/2.0 - 1.0);
        }
        check(!wet && e[1] < 0.06 && e[1] < 0.6*e[0], fmt("'deep': no water plane; in the middle of a large plate: %.4f times the pressure without it (exact 2), %.4f off with the phase; with panels of 1.5 times the size %.4f", std::abs(f), e[1], e[0]));
    }
    // the propeller alone against the sound through a surface around it (FW-H, coral/acoustic, coral_prop_permeable.h), without delay. The sound of the blades alone is without the
    // quadrupoles of the water around them: 7 % off here
    {
        options o;
        const Vec3 x[3] = {Vec3(0.18, 0.0, -0.1), Vec3(0.12, 0.09, -0.1), Vec3(0.06, -0.06, -0.1)};
        std::ostringstream s;
        s.precision(12);
        s << "acoustics c0 1e5 from " << 1.4/rps << "\n";
        for(int i = 0; i < 3; ++i) s << "acoustic_observer o" << i << " " << x[i].x() << " " << x[i].y() << " " << x[i].z() << "\n";
        o.steps = 40; o.link = o.wake = false; o.turns = 3.0;
        o.last = "hull_pressure P hull coral_hp_box.gdf at 0 0 -0.1 deep turns 3 reach 3 save coral_hp_x\n" + s.str();
        o.last += "acoustic_permeable C propeller P radius 1.15 to 1.5 spacing 0.1\n";
        sim c(o);
        c.steps(120);
        c.c.sound->write(".", 3.0/rps);
        const hull_pressure &h = c.get<hull_pressure>();
        double beyond = 0.0, near = 1e9;
        for(int i = 0; i < h.hull().size(); ++i) {const double d = (h.hull().at(i).c - Vec3(0, 0, hz)).norm()/c.get<prop_load>().flow().geometry().tip_radius(); if(d > 3.0) beyond = std::max(beyond, std::abs(h.free(1, i))); else near = std::min(near, std::abs(h.free(1, i)));}
        check(beyond == 0.0 && near > 0.0, "reach 3: beyond it nothing of the propeller");
        std::ifstream tones("sound_permeable.dat");
        double far = 0.0, big = 0.0, blades = 1.0;
        int seen = 0;
        std::string l;
        while(std::getline(tones, l))
        {
            std::istringstream r(l);
            std::string who, surface, prop;
            double y[8];                                        // harmonic f  permeable phase level  blades phase level
            r >> who >> surface >> prop;
            for(double &q : y) r >> q;
            if(!r || y[0] != 1.0 || who[0] != 'o') continue;
            const Vec3 &at = x[who[1] - '0'];
            // between the panels around it
            cd Q = 0.0;
            double W = 0.0;
            for(int i = 0; i < h.hull().size(); ++i)
            {
                const Vec3 d = h.hull().at(i).c - at;
                const double q = std::max(0.0, 1.0 - std::fabs(d.x())/0.0302)*std::max(0.0, 1.0 - std::fabs(d.y())/0.0302);
                if(std::fabs(d.z()) < 1e-9 && q > 0.0) {Q += q*h.free(1, i); W += q;}
            }
            Q /= W;
            const cd P = std::polar(y[2], y[3]*M_PI/180.0), B = std::polar(y[5], y[6]*M_PI/180.0);
            ++seen;
            far = std::max(far, std::abs(P - Q)/std::abs(P));
            big = std::max(big, std::abs(P));
            blades = std::min(blades, std::abs(B - Q)/std::abs(P));
if(argc_ > 1) std::printf("    %s: %.4f Pa %.1f deg, permeable %.4f %.1f, blades %.4f %.1f\n", who.c_str(), std::abs(Q), std::arg(Q)*57.2958, y[2], y[3], y[5], y[6]);
        }
        check(seen == 3 && far < 0.03 && blades > 2.0*far, fmt("the propeller alone: as the sound through a surface around it (FW-H) at three points, up to %.1f Pa, largest difference %.4f; of that of the blades alone %.4f or more", big, far, blades));
        for(const char *q : {"sound_o0.dat", "sound_o1.dat", "sound_o2.dat", "sound_o0_C.dat", "sound_o1_C.dat", "sound_o2_C.dat", "sound_tones.dat", "sound_permeable.dat"}) std::remove(q);
    }
    // not symmetric: the hull to the side
    options r, l, v;
    {
        std::ifstream f("coral_prop_e779a.txt");
        std::stringstream t;
        t << f.rdbuf();
        std::string x = t.str();
        x.replace(x.find("rotation right"), 14, "rotation left");
        std::ofstream("coral_hp_left.txt") << x;
    }
    l.geo = "coral_hp_left.txt";
    v.moving = true;
    auto a = run(r, false, "at 0 0.05 0"), b = run(l, false, "at 0 -0.05 0"), c = run(v, false, "at 0 0.05 0"), e = run(v, false, "at 0 0.05 0");
    for(auto *s : {&a, &b, &c}) (*s)->steps(40);
    e->steps(35);
    std::vector<double> state;
    e->ti->save_state(state);
    e->c.m.save_state(state);
    auto d = run(v, false, "at 0 0.05 0");
    size_t k = 0;
    const bool ok = d->ti->load_state(d->c.m, state, k) && d->c.m.load_state(state, k) && k == state.size();
    d->k = e->k;
    d->steps(5);
    const hull_pressure &pa = a->get<hull_pressure>(), &pb = b->get<hull_pressure>(), &pc = c->get<hull_pressure>(), &pd = d->get<hull_pressure>();
    double big = 0.0, left = 0.0, way = 0.0, again = 0.0, odd = 0.0;
    std::vector<int> twin(pa.hull().size(), -1);
    for(int i = 0; i < pa.hull().size(); ++i)
        for(int j = 0; j < pb.hull().size(); ++j)
        {
            const Vec3 x = pa.hull().at(i).c, y = pb.hull().at(j).c;
            if((x - Vec3(y.x(), -y.y(), y.z())).norm() < 1e-6) twin[i] = j;
        }
    bool all = true;
    for(int i = 0; i < pa.hull().size(); ++i)
    {
        big = std::max(big, std::abs(pa.pressure(1, i)));
        all = all && twin[i] >= 0;
        if(twin[i] >= 0) {left = std::max(left, std::abs(pa.pressure(1, i) - pb.pressure(1, twin[i]))); odd = std::max(odd, std::abs(pa.pressure(1, i) - pb.pressure(1, i)));}
        way = std::max(way, std::abs(pa.pressure(1, i) - pc.pressure(1, i)));
        again = std::max(again, std::abs(pc.pressure(1, i) - pd.pressure(1, i)));
    }
    check(all && left < 1e-6*big && odd > 0.01*big, fmt("a left-handed one with the hull on the other side: the mirror image (%.1e)", left/big));
    check(way < 1e-5*big, fmt("a ship under way instead of a stream: the same (%.1e)", way/big));
    check(ok && pd.done() && again < 1e-11*big, fmt("restart in the middle of the passage: the same (%.1e)", again/big));
    for(const char *x : {"coral_hp_box.gdf", "coral_hp_left.txt", "coral_hp_x.dat", "coral_hp_x.vtk"}) std::remove(x);
}

static void test_balance()
{
    std::cout<<"revolutions from the balance of the forces"<<std::endl;
    auto text_of = [](const options &o, double n) {std::string t = text(o); const std::string a = " rps " + std::to_string(11), b = " rps "; const size_t i = t.find(b); std::ostringstream s; s.precision(15); s << b << n; return t.replace(i, a.size(), s.str());};
    auto numbers = [](const char *f, int row) {std::ifstream in(f); std::string l; std::vector<std::vector<double>> v; while(std::getline(in, l)) {if(l[0] == '#') l[0] = ' '; std::istringstream s(l); std::vector<double> x; double q; while(s >> q) x.push_back(q); if(x.size() >= 8) v.push_back(x);} return row < 0 ? v.at(v.size() + row) : v.at(row);};
    struct found {double n = 0.0, KT = 0.0, KQ = 0.0, t = 0.0;};
    auto search = [&](const options &o, double start) -> found
    {
        coral_case c;
        std::ostringstream out;
        c.msg_out = &out; c.m.msg = &out;
        c.read_string(text_of(o, start), ".");
        found r;
        for(const auto &l : c.m.load_list) if(auto *q = dynamic_cast<prop_load*>(l.get())) r.n = q->settings().n;
        const auto v = numbers("coral_hp_sp.txt", -1);
        r.KT = v.at(3); r.KQ = v.at(4); r.t = v.at(5);
        return r;
    };
    options o;
    o.last = "self_propulsion P resistance 24 tow 4 turns 2 tolerance 2e-4 threads 4 save coral_hp_sp.txt\n";
    const found a = search(o, 11.0);
    const auto v = numbers("coral_hp_sp.txt", -1), first = numbers("coral_hp_sp.txt", 0);
    // an ordinary run at these revolutions: the last of two turns
    options q;
    q.turns = 2.0;
    const double rho = 1000.0;
    coral_case c;
    std::ostringstream out;
    c.msg_out = &out; c.m.msg = &out;
    std::string t = text_of(q, a.n);
    std::ostringstream dt;
    dt.precision(15);
    dt << "time dt " << 1.0/(a.n*32.0) << " end";
    const size_t i = t.find("time dt"), j = t.find(" end");
    t.replace(i, j + 4 - i, dt.str());
    c.read_string(t, ".");
    timeint ti(c.run.ti);
    ti.initialize(c.m, 0.0);
    const prop_load *p = nullptr;
    const hull_propeller *h = nullptr;
    for(const auto &l : c.m.load_list) {if(auto *x = dynamic_cast<prop_load*>(l.get())) p = x; if(auto *x = dynamic_cast<hull_propeller*>(l.get())) h = x;}
    double T = 0.0, Q = 0.0;
    for(int k = 0; k < 64; ++k) {ti.advance(c.m, k*c.run.dt, c.run.dt); if(k >= 32) {T -= p->flow().blades().F(0)/32.0; Q += p->flow().blades().M(0)/32.0;}}
    const double D = p->flow().geometry().D;
    check(std::fabs(T*(1.0 - h->deduction())/20.0 - 1.0) < 3e-4 && std::fabs(v[1]/T - 1.0) < 1e-5 && std::fabs(v[2]/Q - 1.0) < 1e-5 && std::fabs(first[0] - 11.0) < 1e-9 && std::fabs(first[1]/T - 1.0) > 0.02 && std::fabs(a.t - h->deduction()) < 2e-5,
          fmt("%.4f 1/s; an ordinary run there: T %.4f N, t %.4f, T (1 - t) %.4f N of 20", a.n, T, h->deduction(), T*(1.0 - h->deduction())));
    // open water at J: a computation of its own
    propeller w(p->flow().geometry(), p->settings().flow);
    w.steady(v[7]*a.n*D, a.n);
    if(argc_ > 1) std::printf("    KT %.6f %.6f %.6f KQ %.7f %.7f %.7f w %.6f\n", w.KT(), a.KT, T/(rho*a.n*a.n*std::pow(D, 4)), w.KQ(), a.KQ, Q/(rho*a.n*a.n*std::pow(D, 5)), 1.0 - v[7]*a.n*D/Va);
    const double KT = T/(rho*a.n*a.n*std::pow(D, 4)), KQ = Q/(rho*a.n*a.n*std::pow(D, 5)), J = v[7];
    check(std::fabs(w.KT() - KT) < 3e-5 && std::fabs(a.KT/KT - 1.0) < 1e-4 && std::fabs(a.KQ/KQ - 1.0) < 1e-4 && std::fabs(v[6] - (1.0 - J*a.n*D/Va)) < 2e-5 && std::fabs(v[8] - J*w.KT()/(2.0*M_PI*w.KQ())) < 2e-4
          && std::fabs(v[9] - w.KQ()/KQ) < 2e-4 && std::fabs(v[10] - (1.0 - a.t)/(1.0 - v[6])) < 2e-4 && std::fabs(v[11] - v[8]*v[9]*v[10]) < 3e-4 && std::fabs(v[12]/(2.0*M_PI*a.n*Q) - 1.0) < 1e-4
          && std::fabs(v[11] - 20.0*Va/v[12]) < 1e-3,
          fmt("open water with the same KT: J %.4f, w %.4f, efficiencies %.4f %.4f %.4f", J, v[6], v[8], v[9], v[10]) + fmt("; together %.4f, useful over delivered power %.4f", v[11], 20.0*Va/v[12]));
    // another start and a ship under way, a given thrust, no hull, a given t
    options m = o, f = o, s = o, g = o;
    m.moving = true;
    const double way = search(m, 14.0).n;
    check(std::fabs(way/a.n - 1.0) < 2e-4, fmt("a ship under way, started at 14 1/s: %.4f", way));
    f.last = "self_propulsion P thrust 25 turns 2 tolerance 2e-4 threads 4 save coral_hp_sp.txt\n";
    search(f, 6.0);
    const auto vf = numbers("coral_hp_sp.txt", -1);
    s.link = g.link = false;
    s.words = g.words = " thrust_deduction 0.2";
    search(s, 6.0);
    const auto vs = numbers("coral_hp_sp.txt", -1);
    g.last = "self_propulsion P resistance 24 tow 4 thrust_deduction 0.3 turns 2 tolerance 2e-4 threads 4 save coral_hp_sp.txt\n";
    search(g, 6.0);
    const auto vg = numbers("coral_hp_sp.txt", -1);
    check(std::fabs(vg[1]*0.7/20.0 - 1.0) < 2e-4 && vg[5] == 0.3 && std::fabs(vf[1]/25.0 - 1.0) < 2e-4 && vf[5] > 0.0 && std::fabs(vs[1]*0.8/20.0 - 1.0) < 2e-4 && vs[5] == 0.2,
          fmt("given thrust 25 N: %.4f N; without a hull, t 0.2 of the propeller's line: %.4f N, t 0.3 of this line: %.4f N", vf[1], vs[1], vg[1]));
    // a cavity is in the runs, not in the open water
    options y = s, z = s;
    y.words += " cavitation 1e7";
    search(y, 6.0);
    const auto vy = numbers("coral_hp_sp.txt", -1);
    check(std::fabs(vy[0]/vs[0] - 1.0) < 1e-3 && std::fabs(vy[7]/vs[7] - 1.0) < 1e-3, fmt("under a pressure without a cavity: %.4f 1/s and J %.4f, without that word %.4f and %.4f", vy[0], vy[7], vs[0], vs[7]));
    std::remove("coral_hp_sp.txt");
}

int main(int argc, char **argv)
{
    argc_ = argc;
    if(threads() < 2) set_threads(4);
    files();
    const std::vector<std::pair<std::string, void(*)()>> all = {{"hull", test_hull}, {"effective", test_effective}, {"exchange", test_exchange}, {"boss", test_boss}, {"options", test_options}, {"sides", test_sides},
                                                                {"state", test_state}, {"input", test_input}, {"plane", test_plane}, {"pressure", test_pressure}, {"slipstream", test_slipstream}, {"plate", test_plate}, {"balance", test_balance}};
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
