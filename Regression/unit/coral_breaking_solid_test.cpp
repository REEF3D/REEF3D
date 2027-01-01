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

// Unit test of a solid that breaks as a part of a CORAL model (src/coral/solid/coral_breaking_solid): a bar as a spring between two
// bodies (period, amplitude, momentum), turning, weight, a blow in free space against the same bodies as finite elements alone, tensile
// strength and crack energy of concrete, a column that breaks in free space (momentum), errors in the input.
// Exit status 0 if all tests pass.

#include"coral/core/coral_constraint.h"
#include"coral/core/coral_gravity.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_rotation.h"
#include"coral/core/coral_timeint.h"
#include"coral/solid/coral_breaking_solid.h"
#include"coral/solid/coral_fem_solid.h"
#include<cmath>
#include<cstdio>
#include<iostream>
#include<memory>
#include<sstream>
#include<string>
#include<vector>

using namespace coral;

static int nfail = 0;
static void check(bool ok, const std::string &what)
{
    std::cout<<(ok ? "  PASS  " : "  FAIL  ")<<what<<std::endl;
    if(!ok) ++nfail;
}
static std::string fmt(const char *f, double a, double b=0.0, double c=0.0, double d=0.0)
{
    char s[300];
    std::snprintf(s, sizeof(s), f, a, b, c, d);
    return s;
}
static const double big = 1.0e30;

static int body(model &m, const std::string &name, double mass, const Vec3 &x, double I, const Vec3 &v=Vec3::Zero(), const Vec3 &w=Vec3::Zero())
{
    rigid_body b;
    b.name = name; b.mass = mass; b.inertia = I*Mat3::Identity(); b.x = x; b.v = v; b.w = w;
    return m.add_body(b);
}
static solid_interface tie(int b, const Vec3 &lo, const Vec3 &hi)
{
    solid_interface s;
    s.body = b; s.lo = lo; s.hi = hi;
    return s;
}
static breaking_solid *add(model &m, const std::string &text, const std::vector<solid_interface> &si, breaking_solid_settings st=breaking_solid_settings())
{
    auto p = std::make_unique<breaking_solid>(m, "part", [text](fem_solid &f) {std::istringstream s(text); f.read(s);}, si, st);
    breaking_solid *q = p.get();
    m.add_load(std::move(p));
    return q;
}
// momentum and angular momentum about the origin of the bodies and the solid
static void momentum(const model &m, const breaking_solid &b, Vec3 &P, Vec3 &L)
{
    P.setZero();
    L.setZero();
    for(const rigid_body &q : m.bodies)
    {
        P += q.mass*q.v;
        L += q.mass*q.x.cross(q.v) + q.angular_momentum();
    }
    const fem_solid &f = b.solid();
    for(int i=0; i<f.nnode(); ++i)
    {
        const int k = f.holder_of_node(i);
        Vec3 v = f.vel(i);
        if(k >= 0)
        {
            const rigid_body &q = m.bodies[k];
            v = q.v + q.omega_global().cross(f.pos(i) - q.x);
        }
        P += f.mass(i)*v;
        L += f.mass(i)*f.pos(i).cross(v);
    }
}

static const char *bar = "material elastic 2000 1e9 0\nlattice 0.1 0.1 0.1 -1 -0.1 -0.1\nelement full\ndamping off\nbox -1 1 -0.1 0.1 -0.1 0.1\n";

static void test_spring()
{
    std::cout<<"a bar as a spring between two bodies"<<std::endl;
    const double M = 1000.0, k = 1.0e9*0.04/2.0, mb = 160.0;
    // both ends move, a third of each half of the bar with them
    const double T = 2.0*M_PI/std::sqrt(2.0*k/(M + mb/6.0));
    for(const double h : {T/400.0, T/60.0, T/20.0})
    {
        model m;
        const int a = body(m, "a", M, Vec3(-1, 0, 0), 100.0, Vec3(-0.5, 0, 0)), b = body(m, "b", M, Vec3(1, 0, 0), 100.0, Vec3(0.5, 0, 0));
        breaking_solid *s = add(m, bar, {tie(a, Vec3(-1, -big, -big), Vec3(-1, big, big)), tie(b, Vec3(1, -big, -big), Vec3(1, big, big))});
        s->integrator(1.0);
        timeint_settings ts;
        ts.rho_inf = 1.0;
        timeint ti(ts);
        ti.initialize(m, 0.0);
        double t = 0.0, dp = 0.0, first = 0.0, last = 0.0, t0 = -1.0, t1 = 0.0;
        int n = 0;
        const int steps = (int)std::lround(12.3*T/h);
        bool ok = true;
        for(int i=0; i<steps && ok; ++i)
        {
            ok = ti.step(m, t, h);
            t += h;
            const double d = m.bodies[b].x(0) - m.bodies[a].x(0) - 2.0;
            if(t < 2.0*T) first = std::max(first, std::fabs(d));
            if(t > 10.0*T) last = std::max(last, std::fabs(d));
            if(d < 0.0 && dp >= 0.0 && i > 0)                    // downward crossings
            {
                const double tc = t - h*d/(d - dp);
                if(t0 < 0.0) t0 = tc;
                else {++n; t1 = tc;}
            }
            dp = d;
        }
        const double Tn = (t1 - t0)/std::max(1, n);
        check(ok && std::fabs(Tn/T - 1.0) < (h > T/30.0 ? 0.02 : 0.005), fmt("step T/%.0f: period %.5f s, theory %.5f s", T/h, Tn, T));
        check(last < 1.005*first && last > (h > T/30.0 ? 0.78 : 0.95)*first, fmt("step T/%.0f: amplitude %.5f m, ten periods later %.5f m", T/h, first, last));
        Vec3 P, L;
        momentum(m, *s, P, L);
        check(P.norm() < 1.0e-3*M*0.5, fmt("step T/%.0f: momentum %.2e of that of one body; %.2f runs of the solid per step", T/h, P.norm()/(M*0.5), (double)s->runs()/steps));
    }
}

static void test_turning()
{
    std::cout<<"the bar with its bodies turns and flies"<<std::endl;
    model m;
    const Vec3 V(1.0, 2.0, -0.5), W(0.4, 1.0, 2.0);
    const auto at = [&](const Vec3 &x) {return Vec3(V + W.cross(x));};
    const Vec3 xa(-1, 0, 0), xb(1, 0, 0);
    const int a = body(m, "a", 1000.0, xa, 100.0, at(xa), W), b = body(m, "b", 500.0, xb, 50.0, at(xb), W);
    breaking_solid *s = add(m, bar, {tie(a, Vec3(-1, -big, -big), Vec3(-1, big, big)), tie(b, Vec3(1, -big, -big), Vec3(1, big, big))});
    timeint ti;
    ti.initialize(m, 0.0);
    Vec3 P0, L0, P, L;
    momentum(m, *s, P0, L0);
    const double h = 1.0e-3;
    bool ok = true;
    double turned = 0.0;
    for(int i=0; i<1500 && ok; ++i)
    {
        ok = ti.step(m, i*h, h);
        turned += h*m.bodies[a].w.norm();
    }
    momentum(m, *s, P, L);
    check(ok && (P - P0).norm() < 1.0e-3*P0.norm(), fmt("turned by %.0f deg, momentum changed by %.1e", turned*180.0/M_PI, (P - P0).norm()/P0.norm()));
    check((L - L0).norm() < 2.0e-3*L0.norm(), fmt("angular momentum changed by %.1e", (L - L0).norm()/L0.norm()));
    const double d = (m.bodies[b].x - m.bodies[a].x).norm();
    check(std::fabs(d - 2.0) < 2.0e-3, fmt("distance of the bodies %.5f m", d));
}

static void test_weight()
{
    std::cout<<"weight of a bar on the ground and a body"<<std::endl;
    model m;
    m.gravity = Vec3(0, 0, -9.81);
    m.add_load(std::make_unique<gravity_load>());
    const int b = body(m, "b", 50.0, Vec3(1, 0, 0), 10.0);
    breaking_solid_settings st;
    st.g = m.gravity;
    std::string t = bar;
    t.replace(t.find("damping off"), 11, "damping 20%");
    breaking_solid *s = add(m, t, {tie(-1, Vec3(-1, -big, -big), Vec3(-1, big, big)), tie(b, Vec3(1, -big, -big), Vec3(1, big, big))}, st);
    timeint ti;
    ti.initialize(m, 0.0);
    const double h = 2.0e-3;
    double Fz = 0.0, My = 0.0, w = 0.0;
    int n = 0;
    for(int i=0; i<1000; ++i)
    {
        ti.step(m, i*h, h);
        if(i < 500) continue;
        std::vector<double> v;
        s->channel_values(m, 0.0, v);
        Fz += v[2]; My += v[4]; w += m.bodies[b].x(2);
        ++n;
    }
    Fz /= n; My /= n; w /= n;
    const double W = 160.0*9.81, B = 50.0*9.81;
    check(std::fabs(-Fz/(W + B) - 1.0) < 2.0e-3, fmt("force on the ground %.1f N, weight %.1f N", -Fz, W + B));
    // about the ground's reference point, the origin
    check(std::fabs(My/B - 1.0) < 2.0e-2, fmt("moment on the ground %.1f Nm, %.1f Nm", My, B));
    const double I = 0.2*std::pow(0.2, 3)/12.0, EI = 1.0e9*I, wt = -(W/2.0*16.0/8.0 + B*8.0/3.0)/EI;
    check(std::fabs(w/wt - 1.0) < 0.12, fmt("deflection %.4f m, beam %.4f m (two elements over the height are too stiff)", w, wt));
}

// a column on a foundation, struck by a block, all of it free in space
static std::string blow_mesh(const std::string &column)
{
    return "lattice 0.25 0.25 0.25 -1 -1 -0.5\nelement full\ndamping off\n" + column + " \nbox -0.5 0.5 -0.5 0.5 0 4\n"
           "material 7 elastic 20000 1e11 0.2\nbox -1 1 -1 1 -0.5 0 7\nbox -1.75 -0.75 -0.5 0.5 2 3 7\n";
}

static void test_blow()
{
    std::cout<<"a blow against a column on a foundation, free in space: bodies of the model against finite elements alone"<<std::endl;
    const std::string text = blow_mesh("material 1 elastic 2500 1e10 0.2");
    const double u0 = 3.0, tend = 0.06;
    // finite elements alone: the block starts with its speed
    fem_solid f;
    {
        std::istringstream s(text);
        f.read(s);
        f.set_gravity(Vec3::Zero());
        f.build();
    }
    const auto block = [&](int i) {return f.ref_pos(i)(0) < -0.7 && f.ref_pos(i)(2) > 0.1;};
    const auto foot = [&](int i) {return f.ref_pos(i)(2) < 0.01;};
    for(int i=0; i<f.nnode(); ++i)
        if(block(i)) f.set_vel(i, Vec3(u0, 0, 0));
    const auto mean = [&](const auto &in, bool vel) {Vec3 a = Vec3::Zero(); double q = 0.0; for(int i=0; i<f.nnode(); ++i) if(in(i)) {a += f.mass(i)*(vel ? f.vel(i) : Vec3(f.pos(i) - f.ref_pos(i))); q += f.mass(i);} return Vec3(a/q);};
    f.advance(tend);
    const Vec3 vs = mean(block, true), xs = mean(block, false), vf = mean(foot, true), xf = mean(foot, false);

    for(const double h : {2.0e-4, 1.0e-3})
    {
        model m;
        // the inertia is that of the tied nodes
        const int foundation = body(m, "foundation", 1.0, Vec3(0, 0, -0.25), 1.0), ship = body(m, "ship", 1.0, Vec3(-1.25, 0, 2.5), 1.0, Vec3(u0, 0, 0));
        breaking_solid *s = add(m, text, {tie(foundation, Vec3(-big, -big, -big), Vec3(big, big, 0.0)), tie(ship, Vec3(-big, -big, 1.0), Vec3(-0.7, big, big))});
        timeint ti;
        ti.initialize(m, 0.0);
        Vec3 P0, L0, P, L;
        momentum(m, *s, P0, L0);
        const int n = (int)std::lround(tend/h);
        bool ok = true;
        for(int i=0; i<n && ok; ++i) ok = ti.step(m, i*h, h);
        momentum(m, *s, P, L);
        // the long step: differences of 1e-15 m at the start already give 1e-3 to 8e-3
        check(ok && (P - P0).norm() < (h > 5.0e-4 ? 1.0e-2 : 3.0e-3)*P0.norm(), fmt("step %.1e s: momentum changed by %.1e, angular momentum by %.1e", h, (P - P0).norm()/P0.norm(), (L - L0).norm()/L0.norm()));
        const double v1 = m.bodies[ship].v(0), v2 = m.bodies[foundation].v(0);
        check(std::fabs(v1 - vs(0)) < 0.02*u0, fmt("speed of the block %.4f m/s, finite elements alone %.4f m/s", v1, vs(0)));
        check(std::fabs(v2 - vf(0)) < 0.02*u0, fmt("speed of the foundation %.4f m/s, finite elements alone %.4f m/s", v2, vf(0)));
        check(std::fabs(m.bodies[ship].x(0) + 1.25 - xs(0)) < 0.02*u0*tend && std::fabs(m.bodies[foundation].x(0) - xf(0)) < 0.02*u0*tend,
              fmt("way of the block %.5f m (%.5f m), of the foundation %.5f m (%.5f m)", m.bodies[ship].x(0) + 1.25, xs(0), m.bodies[foundation].x(0), xf(0)));
    }
}

static void test_tension()
{
    std::cout<<"plain concrete pulled apart"<<std::endl;
    fem_solid::material c;
    fem_solid::preset("concrete", "C30", c);
    model m;
    // a heavy body draws at a constant speed
    const int b = body(m, "b", 1.0e9, Vec3(0.5, 0, 0), 1.0e9, Vec3(0.02, 0, 0));
    // the middle layer a little weaker: one crack
    const std::string t = "lattice 0.1 0.1 0.1 -0.5 -0.1 -0.1\nelement full\ndamping 5%\nmaterial 1 concrete C30\nbox -0.5 0.5 -0.1 0.1 -0.1 0.1\n"
                          "material 2 concrete C30 ft " + std::to_string(0.98*c.ft) + "\nbox -0.1 0.0 -0.1 0.1 -0.1 0.1\n";
    breaking_solid *s = add(m, t, {tie(-1, Vec3(-0.5, -big, -big), Vec3(-0.5, big, big)), tie(b, Vec3(0.5, -big, -big), Vec3(0.5, big, big))});
    timeint ti;
    ti.initialize(m, 0.0);
    const double h = 1.0e-4;
    double peak = 0.0, end = 0.0;
    for(int i=0; i<700; ++i)
    {
        ti.step(m, i*h, h);
        std::vector<double> v;
        s->channel_values(m, 0.0, v);
        peak = std::max(peak, v[0]);
        end = v[0];
    }
    const double A = 0.04;
    check(std::fabs(peak/(0.98*c.ft*A) - 1.0) < 0.05, fmt("largest force %.1f kN, ft A %.1f kN", peak/1e3, 0.98*c.ft*A/1e3));
    check(std::fabs(end) < 0.02*peak && s->solid().n_eroded() > 0, fmt("force at the end %.2f kN, %.0f elements failed", end/1e3, s->solid().n_eroded()));
    const double W = s->solid().dissipated_energy()/(c.Gf*A);           // the elements fail before the end of the softening
    check(W > 0.75 && W < 1.05, fmt("energy of the crack %.2f J, Gf A %.2f J", s->solid().dissipated_energy(), c.Gf*A));
}

static void test_break()
{
    std::cout<<"a column of plain concrete breaks in free space"<<std::endl;
    model m;
    const int foundation = body(m, "foundation", 1.0, Vec3(0, 0, -0.25), 1.0), ship = body(m, "ship", 1.0, Vec3(-1.25, 0, 2.5), 1.0, Vec3(6, 0, 0));
    std::string text = blow_mesh("material 1 concrete C30");
    text.replace(text.find("element full"), 12, "element adaptive");
    breaking_solid *s = add(m, text, {tie(foundation, Vec3(-big, -big, -big), Vec3(big, big, 0.0)), tie(ship, Vec3(-big, -big, 1.0), Vec3(-0.7, big, big))});
    timeint ti;
    ti.initialize(m, 0.0);
    Vec3 P0, L0, P, L;
    momentum(m, *s, P0, L0);
    const double h = 5.0e-4;
    bool ok = true;
    for(int i=0; i<400 && ok; ++i) ok = ti.step(m, i*h, h);
    momentum(m, *s, P, L);
    check(ok && s->solid().n_eroded() > 0, fmt("%.0f elements failed, %.0f parts broke off", s->solid().n_eroded(), s->solid().n_rigid()));
    check((P - P0).norm() < 3.0e-3*P0.norm(), fmt("momentum changed by %.1e", (P - P0).norm()/P0.norm()));
}

static void test_short_steps()
{
    std::cout<<"steps far below the time a wave needs through the solid, a light body, a joint"<<std::endl;
    double z = 0.0;
    for(const double h : {4.0e-4, 1.0e-5})
    {
        model m;
        m.gravity = Vec3(0, 0, -9.81);
        m.add_load(std::make_unique<gravity_load>());
        // the left end hangs on a pin, a light plate is tied to the right end, which falls
        const int a = body(m, "pin", 5.0, Vec3(-1, 0, 0), 0.1), b = body(m, "plate", 0.5, Vec3(1, 0, 0), 0.1);
        m.add_constraint(std::make_unique<joint>(m, joint_type::revolute, -1, a, Vec3(-1, 0, 0), Vec3(0, 1, 0), "pin"));
        breaking_solid_settings st;
        st.g = m.gravity;
        breaking_solid *s = add(m, bar, {tie(a, Vec3(-1, -big, -big), Vec3(-1, big, big)), tie(b, Vec3(1, -big, -big), Vec3(1, big, big))}, st);
        timeint ti;
        ti.initialize(m, 0.0);
        const int n = (int)std::lround(0.02/h);
        bool ok = true;
        for(int i=0; i<n && ok; ++i) ok = ti.step(m, i*h, h);
        const double zb = m.bodies[b].x(2);
        if(z != 0.0) check(std::fabs(zb/z - 1.0) < 0.03, fmt("the free end after 20 ms %.3f mm, with the long steps %.3f mm", zb*1e3, z*1e3));
        z = zb;
        check(ok && ti.stats.jacobians < 40 && (m.bodies[a].x - Vec3(-1, 0, 0)).norm() < 1.0e-9,
              fmt("%.0f steps of %.0e s, %.0f Jacobians, %.2f runs of the solid per step", n, h, (double)ti.stats.jacobians, (double)s->runs()/n));
    }
}

static void test_errors()
{
    std::cout<<"errors in the input"<<std::endl;
    const auto refused = [&](const std::string &text, const std::vector<solid_interface> &si, const std::string &what)
    {
        model m;
        body(m, "a", 1000.0, Vec3(-1, 0, 0), 100.0);
        try {add(m, text, si);}
        catch(const std::exception &e) {check(std::string(e.what()).find(what) != std::string::npos, std::string("refused: ") + e.what()); return;}
        check(false, "not refused: " + what);
    };
    const solid_interface a = tie(0, Vec3(-1, -big, -big), Vec3(-1, big, big));
    refused(std::string(bar) + "fix 1 1 -1 1 -1 1\n", {a}, "interface ground");
    refused(std::string(bar) + "box 2 3 -0.1 0.1 -0.1 0.1\n", {a}, "not connected to an interface");
    refused(bar, {tie(0, Vec3(-3, -big, -big), Vec3(-2, big, big))}, "0 nodes");
}

int main()
{
    test_spring();
    test_turning();
    test_weight();
    test_blow();
    test_tension();
    test_break();
    test_short_steps();
    test_errors();
    std::cout<<(nfail ? std::to_string(nfail) + " tests FAILED" : std::string("all tests passed"))<<std::endl;
    return nfail ? 1 : 0;
}
