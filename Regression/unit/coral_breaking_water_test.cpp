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


// Unit test of the water on a solid that breaks (src/coral/solid/coral_breaking_water): the pressure on an intact block in waves
// against solid_water, parts that are loose (acceleration, terminal speed, draft), a box that floods through a hole
// (Torricelli) and the forces on its support, a floating box with a flooded end compartment (sinkage and trim against the lost-
// buoyancy method), with the finite elements stopped after the failure; a collision that goes on from a checkpoint, bit by bit.
// Exit status 0 if all tests pass.

#include"coral/core/coral_gravity.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_rotation.h"
#include"coral/core/coral_static.h"
#include"coral/core/coral_timeint.h"
#include"coral/hydro/coral_waves.h"
#include"coral/io/coral_checkpoint.h"
#include"coral/io/coral_output.h"
#include"coral/solid/coral_breaking_solid.h"
#include"coral/solid/coral_fem_solid.h"
#include"coral/solid/coral_solid_mesh.h"
#include"coral/solid/coral_solid_water.h"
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
static const double big = 1.0e30, rhow = 1025.0, g = 9.81;

static int body(model &m, const std::string &name, double mass, const Vec3 &x, double I)
{
    rigid_body b;
    b.name = name; b.mass = mass; b.inertia = I*Mat3::Identity(); b.x = x;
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
    m.gravity = Vec3(0, 0, -g);
    st.g = m.gravity;
    auto p = std::make_unique<breaking_solid>(m, "part", [text](fem_solid &f) {std::istringstream s(text); f.read(s);}, si, st);
    breaking_solid *q = p.get();
    m.add_load(std::move(p));
    return q;
}
// damping of a body against the ground
class damper : public load
{
public:
    damper(int b, double c, double cr) : b_(b), c_(c), cr_(cr) {}
    std::string name() const override {return "damper";}
    coupling_kind coupling() const override {return coupling_kind::local;}
    void coupled_bodies(std::vector<int> &b) const override {b.push_back(b_);}
    void eval(const model &m, double, VecX &f) const override
    {
        const rigid_body &b = m.body(b_);
        m.add_force(f, b_, b.x, -c_*b.v - Vec3(1.0e3*b.x(0), 1.0e3*b.x(1), 0));
        m.add_moment(f, b_, -cr_*b.omega_global());
    }
    int b_;
    double c_, cr_;
};

static void test_pressure()
{
    std::cout<<"the pressure on a block in waves"<<std::endl;
    // 3 x 2 x 4 m through the surface, held at its top
    const std::string text = "material elastic 2400 3e10 0.2\nlattice 0.5 0.5 0.5 -1.5 -1 -3\ndamping off\nbox -1.5 1.5 -1 1 -3 1\n";
    const auto w = std::make_shared<wave_field>(-1.0, g);
    w->add_regular(1.2, 5.0, 0.3, 0.7);
    model m;
    body(m, "other", 1.0, Vec3(50, 0, 0), 1.0);
    breaking_solid *s = add(m, text, {tie(-1, Vec3(-big, -big, 1), Vec3(big, big, 1))});
    breaking_water_settings bw;
    s->set_water(w, bw);
    check(std::fabs(s->water()->wettable_area() - 46.0) < 1.0e-9, fmt("area %.3f m2 without the interface (46)", s->water()->wettable_area()));
    timeint ti{timeint_settings()};
    m.initialize(0.0);
    ti.initialize(m, 0.0);
    const double h = 0.002;
    solid_water_settings st;
    st.rho = bw.rho; st.g = g; st.strips = 0;
    solid_water ref("ref", const_cast<solid_part&>(s->elastic()), w, st);
    double dmax = 0.0, Fm = 0.0;
    for(int i=0; i<60; ++i)
    {
        ti.step(m, i*h, h);
        Vec3 F, M;
        double A;
        ref.force(m, (i + 0.5)*h, Vec3::Zero(), F, M, A);
        dmax = std::max(dmax, (F - s->water()->sea_force()).norm());
        Fm = F.norm();
    }
    check(dmax < 1.0e-4*Fm, fmt("force against solid_water: difference %.2e of %.1f kN", dmax/Fm, Fm/1e3));
    std::vector<double> v;
    s->channel_values(m, 60*h, v);
    const double Fz = -24.0*2400.0*g + s->water()->sea_force()(2);
    check(std::fabs(v[2] - Fz) < 0.03*std::fabs(Fz), fmt("force on the support %.1f kN, weight and water %.1f kN", v[2]/1e3, Fz/1e3));
}

static void test_loose()
{
    std::cout<<"loose blocks"<<std::endl;
    for(const double rho : {500.0, 2500.0})
    {
        std::ostringstream o;
        o<<"material 1 elastic 2400 3e9 0.2\nmaterial 2 rigid "<<rho<<"\nlattice 0.5 0.5 0.5 -1 -1 -12\ndamping off\n"
         <<"box 5 6 -0.5 0.5 -12 -11 1\nbox -0.5 0.5 -0.5 0.5 -10 -9 2\n";
        model m;
        body(m, "other", 1.0, Vec3(50, 0, 0), 1.0);
        breaking_solid *s = add(m, o.str(), {tie(-1, Vec3(5, -big, -12), Vec3(6, big, -12))});
        breaking_water_settings bw;
        s->set_water(nullptr, bw);
        timeint ti{timeint_settings()};
        m.initialize(0.0);
        ti.initialize(m, 0.0);
        const double M = rho, W = (rhow - rho)*g, Ma = M + 0.5*rhow, vt = std::sqrt(2.0*std::fabs(W)/rhow), a = W/Ma;
        double t = 0.0, h = 0.002, v1 = 0.0, v3 = 0.0;
        while(t < (rho < 1000.0 ? 24.0 : 2.0))
        {
            ti.step(m, t, h);
            t += h;
            if(std::fabs(t - 0.1) < 0.5*h) v1 = s->solid().rigid(0).V(2);
            if(std::fabs(t - 2.0) < 0.5*h) v3 = s->solid().rigid(0).V(2);
        }
        // v = vt tanh(a t/vt)
        const double e1 = vt*std::tanh(a*0.1/vt), e3 = vt*std::tanh(a*2.0/vt);
        check(std::fabs(v1/e1 - 1.0) < 0.01, fmt("%.0f kg/m3: speed after 0.1 s %.4f m/s, with the added mass %.4f m/s", rho, v1, e1));
        check(std::fabs(v3/e3 - 1.0) < 0.01, fmt("%.0f kg/m3: speed after 2 s %.4f m/s, drag and added mass %.4f m/s", rho, v3, e3));
        if(rho < 1000.0)
        {
            const double z = s->solid().rigid(0).c(2);
            check(std::fabs(z - (0.5 - rho/rhow)) < 0.05, fmt("it floats: centre at z = %.3f m, Archimedes %.3f m", z, 0.5 - rho/rhow));
        }
    }
}

static void test_debris()
{
    std::cout<<"debris of a block that fails at once"<<std::endl;
    // two rows of elements without strength under a lid, 10 m below the surface, pulled by their own weight; a node weighs rho V
    for(const double rho : {400.0, 2400.0})
    {
        std::ostringstream o;
        o<<"material 1 elastic 2400 1e9 0.2\nmaterial 2 concrete C30 rho "<<rho<<" E 1e8 ft 10 Gf 1e-4 fc 1e5\nlattice 0.5 0.5 0.5 -1 -1 -11\ndamping off\n"
         <<"box -1 1 -1 1 -10 -9.5 1\nbox -0.5 0.5 -0.5 0.5 -11 -10 2\n";
        model m;
        body(m, "other", 1.0, Vec3(50, 0, 0), 1.0);
        breaking_solid *s = add(m, o.str(), {tie(-1, Vec3(-big, -big, -9.5), Vec3(big, big, -9.5))});
        breaking_water_settings bw;
        s->set_water(nullptr, bw);
        timeint ti{timeint_settings()};
        m.initialize(0.0);
        ti.initialize(m, 0.0);
        double t = 0.0;
        while(t < 3.0) {ti.step(m, t, 0.002); t += 0.002;}
        const fem_solid &f = s->solid();
        int n = 0;
        double v = 0.0, vt = 0.0, lo = 0.0;
        for(int i : f.debris())
        {
            const double V = f.node_volume(i);
            if(f.mass(i) <= 0.0 || V <= 0.0) continue;
            ++n;
            v += f.vel(i)(2);
            vt += std::sqrt(2.0*(f.mass(i)/V/rhow - 1.0 > 0.0 ? f.mass(i)/V/rhow - 1.0 : 0.0)*g*std::cbrt(V));
            lo = std::min(lo, f.pos(i)(2));
        }
        if(rho < 1000.0) check(n > 10 && lo > -11.0, fmt("%.0f kg/m3: %.0f grains, they do not sink", rho, n));
        else check(n > 10 && std::fabs(v/vt + 1.0) < 0.03, fmt("%.0f kg/m3: %.0f grains sink with %.3f m/s, mean of their terminal speeds %.3f m/s", rho, n, -v/n, vt/n));
    }
}

static void test_flood()
{
    std::cout<<"a box floods through a hole"<<std::endl;
    // 3 x 3 x 3 m with walls of 0.25 m, its top at z = -1 m held at a lid; a weak patch of 0.5 x 0.5 m
    const std::string text = "material 1 elastic 2400 1e9 0.2\nmaterial 2 concrete C30 rho 2400 E 1e9 ft 10 Gf 1e-3 fc 1e6\nlattice 0.25 0.25 0.25 -1.5 -1.5 -4\n"
                             "box -1.5 1.5 -1.5 1.5 -4 -1 1\nremove -1.25 1.25 -1.25 1.25 -3.75 -1.25\nremove 1.25 1.5 -0.25 0.25 -3 -2.5\nbox 1.25 1.5 -0.25 0.25 -3 -2.5 2\n";
    model m;
    body(m, "other", 1.0, Vec3(50, 0, 0), 1.0);
    breaking_solid_settings st;
    st.freeze_quiet = 0.1;
    breaking_solid *s = add(m, text, {tie(-1, Vec3(-big, -big, -1), Vec3(big, big, -1))}, st);
    breaking_water_settings bw;
    s->set_water(nullptr, bw);
    const auto &cp = s->water()->compartments();
    check(cp.size()==1 && std::fabs(cp[0].volume - 15.625) < 1.0e-9, fmt("one dry compartment of %.3f m3 (15.625)", cp.empty() ? 0.0 : cp[0].volume));
    timeint ti{timeint_settings()};
    m.initialize(0.0);
    ti.initialize(m, 0.0);
    double t = 0.0, t0 = -1.0, tl = -1.0, zl = -1.0e300, tf = 0.0;
    const double C = 0.6, A = 0.25, zh = -2.75;
    double Vx = 0.0, err = 0.0;                             // Torricelli from the first hole on
    while(t < 30.0)
    {
        const double h = s->frozen() ? 0.01 : 0.001;
        const double hole = s->water()->hole_area(0);
        ti.step(m, t, h);
        if(hole > 0.999*A)
        {
            if(t0 < 0.0) {t0 = t; Vx = cp[0].water;}
            const int n = 10;
            for(int i=0; i<n; ++i)
                for(const double z : {zh - 0.125, zh + 0.125})
                {
                    const double l = -3.75 + Vx/6.25, d = -z - std::max(0.0, l - z);
                    Vx = std::min(15.625, Vx + 0.5*C*A*std::sqrt(2.0*g*std::max(d, 0.0))*h/n);
                }
            err = std::max(err, std::fabs(Vx - cp[0].water));
        }
        t += h;
        if(cp[0].water > 0.0 && tl < 0.0 && cp[0].level > -3.0) {tl = t; zl = cp[0].level;}
        if(cp[0].water < 15.6) tf = t;
    }
    (void)zl;
    check(s->frozen() && t0 > 0.0 && t0 < 0.5, fmt("the patch fails, hole of %.3f m2 (0.25)", s->water()->hole_area(0)));
    check(std::fabs((tl - t0)/(4.6875/(C*A*std::sqrt(2.0*g*(-zh)))) - 1.0) < 0.03, fmt("water at the hole after %.2f s, Torricelli %.2f s", tl - t0, 4.6875/(C*A*std::sqrt(2.0*g*(-zh)))));
    check(err < 0.15, fmt("the water inside follows the orifice law: largest difference %.3f m3; full after %.1f s", err, tf));
    check(std::fabs(cp[0].level) < 0.01, fmt("full: the pressure inside is that of the sea, as if the water stood at z = %.4f m", cp[0].level));
    // the failed elements leave their mass at the nodes, which hang on the wall
    std::vector<double> v;
    s->channel_values(m, t, v);
    const double Vs = 27.0 - 15.625, F = -Vs*2400.0*g + bw.rho*g*(36.0 - 15.625);
    check(std::fabs(v[2] - F) < 0.01*std::fabs(F), fmt("flooded: force on the lid %.1f kN, weight and water %.1f kN", v[2]/1e3, F/1e3));
}

static void test_throat()
{
    std::cout<<"a hole that is narrow inside the wall"<<std::endl;
    // 2.5 m, wall of two elements; the weak patches of the outer and the inner layer (0.5 x 0.5 m) meet in one element face
    const std::string text = "material 1 elastic 2400 1e9 0.2\nmaterial 2 concrete C30 rho 2400 E 1e9 ft 10 Gf 1e-3 fc 1e6\nlattice 0.25 0.25 0.25 -1.25 -1.25 -4\n"
                             "box -1.25 1.25 -1.25 1.25 -4 -1.5 1\nremove -0.75 0.75 -0.75 0.75 -3.5 -2\n"
                             "remove 1 1.25 -0.5 0 -3 -2.5\nbox 1 1.25 -0.5 0 -3 -2.5 2\nremove 0.75 1 -0.25 0.25 -2.75 -2.25\nbox 0.75 1 -0.25 0.25 -2.75 -2.25 2\n";
    model m;
    body(m, "other", 1.0, Vec3(50, 0, 0), 1.0);
    breaking_solid *s = add(m, text, {tie(-1, Vec3(-big, -big, -1.5), Vec3(big, big, -1.5))});
    s->set_water(nullptr, breaking_water_settings());
    timeint ti{timeint_settings()};
    m.initialize(0.0);
    ti.initialize(m, 0.0);
    for(int i=0; i<400 && s->solid().n_eroded() < 8; ++i) ti.step(m, i*0.001, 0.001);
    check(s->solid().n_eroded()==8 && std::fabs(s->water()->hole_area(0) - 0.0625) < 1.0e-9, fmt("%.0f elements fail, hole of %.4f m2 (0.0625)", (double)s->solid().n_eroded(), s->water()->hole_area(0)));
}

static void test_list()
{
    std::cout<<"a floating box with a flooded end"<<std::endl;
    // 8 x 4 x 3 m, walls 0.25 m, bulkhead at x = 2 m, the end compartment opens at z = -1.5 .. -1 m
    const std::string text = "material 1 elastic 700 5e8 0.2\nmaterial 2 concrete C30 rho 700 E 5e8 ft 10 Gf 1e-3 fc 1e6\nlattice 0.25 0.25 0.25 -4 -2 -2\n"
                             "box -4 4 -2 2 -2 1 1\nremove -3.75 2 -1.75 1.75 -1.75 0.75\nremove 2.25 3.75 -1.75 1.75 -1.75 0.75\n"
                             "remove 3.75 4 -0.25 0.25 -1.5 -1\nbox 3.75 4 -0.25 0.25 -1.5 -1 2\n";
    const double Vc = 1.5*3.5*2.5, Vi = 5.75*3.5*2.5, Vs = 96.0 - Vc - Vi, Md = 12000.0;
    model m;
    const int b = body(m, "ballast", Md, Vec3(0, 0, -1.5), 2.0e4);
    breaking_solid_settings st;
    st.freeze_quiet = 0.05;
    st.thaw = {{80.0, 80.2}};                               // in its final position the finite elements once more
    breaking_solid *s = add(m, text, {tie(b, Vec3(-1, -1, -1.75), Vec3(1, 1, -1.75))}, st);
    breaking_water_settings bw;
    s->set_water(nullptr, bw);
    m.add_load(std::make_unique<gravity_load>());
    m.add_load(std::make_unique<damper>(b, 3.0e4, 2.0e5));
    check(s->water()->compartments().size()==2, fmt("%.0f dry compartments", (double)s->water()->compartments().size()));
    const double W = Md + Vs*700.0;
    m.bodies[b].x(2) += 2.0 - W/(bw.rho*32.0);              // about afloat
    timeint ti{timeint_settings()};
    m.initialize(0.0);
    ti.initialize(m, 0.0);
    double t = 0.0, before = 0.0, after = 0.0;
    int failed = 0, n1 = 0, n2 = 0;
    while(t < 90.0)
    {
        const double h = s->frozen() ? 0.02 : 0.002;
        if(!ti.step(m, t, h)) {check(false, fmt("step at t = %.3f s", t)); return;}
        t += h;
        // the force on the ballast before, while the finite elements run again
        if((t > 70.0 && t < 79.9) || !(s->frozen() || t < 50.0))
        {
            std::vector<double> v;
            s->channel_values(m, t, v);
            if(s->frozen()) {before += v[2]; ++n1; failed = s->solid().n_eroded();}
            else {after += v[2]; ++n2;}
        }
    }
    // sinkage and trim with the end compartment open to the sea: weight and buoyancy in line (points, the axes of the box)
    double zk = -1.5, th = 0.0;
    const int nx = 160, nz = 120;
    const auto balance = [&](double z, double a, double &Fz, double &My)
    {
        // keel middle (x = 0, its z) at z, trim a: a point X of the box at z + sin(a) .. (x forward down for a > 0)
        const double c = std::cos(a), sn = std::sin(a), dv = 8.0/nx*3.0/nz;
        Fz = -W;
        My = 0.0;
        for(int i=0; i<nx; ++i)
            for(int k=0; k<nz; ++k)
            {
                const double x = -4.0 + (i + 0.5)*8.0/nx, y = (k + 0.5)*3.0/nz;
                const double zz = z - sn*x + c*y, xx = c*x + sn*y;
                const double wet = std::max(0.0, std::min(1.0, 0.5 - zz/(3.0/nz)));
                const bool open = x > 2.25 && x < 3.75 && y > 0.25 && y < 2.75;
                const double dF = bw.rho*wet*dv*(4.0 - (open ? 3.5 : 0.0));
                Fz += dF;
                My -= dF*xx;
            }
        // weights: ballast at (0, 0.5), walls
        const double xs = -(Vc*3.0 + Vi*(-0.875))/Vs, ys = 1.5;
        My += Md*(sn*0.5) + Vs*700.0*(c*xs + sn*ys);
    };
    for(int it=0; it<30; ++it)
    {
        double F0, M0, F1, M1, F2, M2;
        balance(zk, th, F0, M0);
        balance(zk + 1e-3, th, F1, M1);
        balance(zk, th + 1e-3, F2, M2);
        Eigen::Matrix2d J;
        J<<(F1 - F0)/1e-3, (F2 - F0)/1e-3, (M1 - M0)/1e-3, (M2 - M0)/1e-3;
        const Eigen::Vector2d d = J.fullPivLu().solve(Eigen::Vector2d(F0, M0));
        zk -= d(0);
        th -= d(1);
    }
    const rigid_body &q = m.body(b);
    const double zq = (q.x + q.R*Vec3(0, 0, -0.5))(2), tq = log_so3(q.R)(1);
    const auto &cp = s->water()->compartments();
    check(s->frozen(), "the finite elements have stopped");
    before /= n1;
    after /= std::max(n2, 1);
    check(n2 > 50 && std::fabs(after/before - 1.0) < 2.0e-3 && s->solid().n_eroded()==failed, fmt("once more for 0.2 s in this position: force %.2f kN, before %.2f kN, %.0f more elements failed", after/1e3, before/1e3, s->solid().n_eroded() - failed));
    check(cp[0].water + cp[1].water > 5.0 && std::min(cp[0].water, cp[1].water)==0.0, fmt("water in one compartment: %.2f m3 of %.2f m3", std::max(cp[0].water, cp[1].water), Vc));
    check(std::fabs(tq/th - 1.0) < 0.03, fmt("trim %.3f deg, lost buoyancy %.3f deg", tq*180.0/M_PI, th*180.0/M_PI));
    check(std::fabs(zq - zk) < 0.02, fmt("keel at z = %.4f m, lost buoyancy %.4f m", zq, zk));
}

static void test_restart()
{
    std::cout<<"a collision from a checkpoint"<<std::endl;
    // a hollow column of weak concrete on the ground, through the surface, struck by a block on a body; waves
    const std::string text = "material 1 concrete C30 ft 2e5 Gf 5 rate\nrebar B500B z 0.5%\nmaterial 2 steel S355\nlattice 0.25 0.25 0.25 -2 -1 -2\ndamping 2%\n"
                             "box -1 1 -1 1 -2 1 1\nremove -0.75 0.75 -0.75 0.75 -1.75 0.75\nbox -1.75 -1.25 -0.5 0.5 -1 0 2\n";
    const auto make = [&](model &m) -> breaking_solid*
    {
        const auto w = std::make_shared<wave_field>(-1.0, g);
        w->add_regular(0.6, 3.0, 0.3, 0.7);
        const int b = body(m, "ship", 2.0e4, Vec3(-3, 0, -0.5), 1.0e4);
        m.bodies[b].v = Vec3(5, 0, 0);
        breaking_solid_settings st;
        st.freeze = 0.1;
        st.thaw = {{0.12, 0.13}};
        breaking_solid *s = add(m, text, {tie(-1, Vec3(-1, -big, -2), Vec3(big, big, -2)), tie(b, Vec3(-big, -big, -big), Vec3(-1.25, big, big))}, st);
        s->set_water(w, breaking_water_settings());
        return s;
    };
    const double h = 0.001;
    const int stop[3] = {60, 110, 126}, end = 140;          // in the collision, finite elements at rest, running again
    const std::string file = "breaking_water_test.chk";
    model m;
    breaking_solid *s = make(m);
    timeint ti{timeint_settings()};
    m.initialize(0.0);
    ti.initialize(m, 0.0);
    std::vector<std::vector<double>> ref(end + 1);
    int k = 0, failed = 0, loose = 0;
    for(int i=0; i<end; ++i)
    {
        ti.step(m, i*h, h);
        column_values(m, (i + 1)*h, ref[i+1]);
        if(i+1==stop[0]) {failed = s->solid().n_eroded(); loose = s->solid().n_rigid() + (int)s->solid().debris().size();}
        if(k < 3 && i+1==stop[k]) {write_checkpoint(file + std::to_string(k), m, ti, (i + 1)*h, {1.0*k}); ++k;}
    }
    check(failed > 5 && loose > 0, fmt("%.0f elements have failed, %.0f pieces of debris and fragments at the first checkpoint, %.1f m3 of water inside at the end", failed, loose, s->water()->compartments()[0].water));
    for(k=0; k<3; ++k)
    {
        model n;
        breaking_solid *q = make(n);
        timeint tn{timeint_settings()};
        n.restarting = true;
        n.initialize(0.0);
        tn.initialize(n, 0.0);
        std::vector<double> ex;
        const double t = read_checkpoint(file + std::to_string(k), n, tn, ex);
        n.restarting = false;
        const bool frozen = q->frozen();
        double d = 0.0;
        for(int i=stop[k]; i<end; ++i)
        {
            tn.step(n, i*h, h);
            std::vector<double> v;
            column_values(n, (i + 1)*h, v);
            for(size_t j=0; j<v.size(); ++j) d = std::max(d, std::fabs(v[j] - ref[i+1][j])/std::max(1.0e-300, std::max(std::fabs(v[j]), std::fabs(ref[i+1][j]))));
        }
        check(std::fabs(t - stop[k]*h) < 1.0e-12 && ex.size()==1 && frozen==(k==1) && d==0.0, fmt("from t = %.3f s on: largest relative difference of all results %.1e", t, d));
        std::remove((file + std::to_string(k)).c_str());
    }
}

int main()
{
    test_pressure();
    test_loose();
    test_debris();
    test_flood();
    test_throat();
    test_list();
    test_restart();
    std::cout<<(nfail==0 ? "coral_breaking_water_test passed" : "coral_breaking_water_test FAILED")<<std::endl;
    return nfail==0 ? 0 : 1;
}
