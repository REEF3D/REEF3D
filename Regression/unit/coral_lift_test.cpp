// REEF3D::CORAL unit test of crane lifts through the surface and down to the seabed: `lifted` (coral_lifted_object: added
// mass, slamming, buoyancy, a chamber with vents: trapped air, impact on the lid, water plug, drainage) and the winch's wire
// and compensator (coral_winch: own mass and weight, ramp, delay, stroke, centring).
// Checks against closed forms and against the potential flow with phi = 0 on the surface (values below, a panel code of
// constant sources with a negative image, 600 to 900 panels).
// Build and run: coral_tests.sh
// Architect: Hans Bihs
#include"coral/io/coral_input.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_static.h"
#include"coral/core/coral_timeint.h"
#include"coral/hydro/coral_lifted_object.h"
#include"coral/structure/coral_winch.h"
#include<algorithm>
#include<cmath>
#include<cstdio>
#include<fstream>
#include<functional>
#include<iostream>
#include<sstream>
#include<string>

using namespace coral;

static int nfail = 0;
static void check(bool ok, const std::string &what)
{
    std::cout<<(ok ? "  PASS  " : "  FAIL  ")<<what<<std::endl;
    if(!ok) ++nfail;
}
static std::string fmt(const char *f, double a, double b=0.0, double c=0.0, double d=0.0)
{
    char s[256];
    std::snprintf(s, sizeof(s), f, a, b, c, d);
    return s;
}
static std::ostringstream quiet;
static void read(coral_case &c, const std::string &text)
{
    c.msg_out = &quiet;
    c.m.msg = &quiet;
    c.read_string(text);
}
template<class T> static T &part(coral_case &c, const std::string &name)
{
    for(auto &l : c.m.load_list)
        if(l->name() == name)
            if(T *p = dynamic_cast<T*>(l.get())) return *p;
    throw std::runtime_error("no load " + name);
}
static bool run(coral_case &c, timeint &ti, double t0, double t1, const std::function<void(double)> &f = [](double){})
{
    const long n = std::lround((t1 - t0)/c.run.dt);
    for(long i=0; i<n; ++i)
    {
        if(!ti.step(c.m, t0 + i*c.run.dt, c.run.dt)) return false;
        f(t0 + (i+1)*c.run.dt);
    }
    return true;
}
static std::string throws(const std::string &text)
{
    coral_case c;
    try {read(c, text);}
    catch(const std::exception &e) {return e.what();}
    return "";
}
static double value(coral_case &c, const std::string &load, const std::string &ch, double t)
{
    std::vector<std::string> n;
    std::vector<double> v;
    auto &l = part<coral::load>(c, load);
    l.channel_names(n);
    l.channel_values(c.m, t, v);
    for(size_t i=0; i<n.size(); ++i) if(n[i] == load + "_" + ch) return v[i];
    throw std::runtime_error("no channel " + ch);
}
// a body on a vertical guide that moves by q(t) (table, q = 0 at the start)
static std::string guided(const std::string &file, double mass)
{
    char t[256];
    std::snprintf(t, sizeof(t), "body o mass %g inertia 1e6 1e6 1e6 cog 0 0 0\njoint g prismatic ground o point 0 0 0 axis 0 0 1\n"
                  "drive d joint g file %s k 1e10 c 1e8\n", mass, file.c_str());
    return t;
}

static void test_added_mass()
{
    std::cout<<"added mass against the submergence"<<std::endl;
    struct ref {double Lx, Ly, H; std::vector<std::pair<double,double>> A;};
    const std::vector<ref> R = {
        {1, 1, 0.2, {{0.02, 0.2576}, {0.1, 0.2812}, {0.2, 0.2987}, {0.35, 0.4258}, {0.5, 0.4918}, {1, 0.5521}, {3, 0.5643}}},
        {1, 1, 0.5, {{0.1, 0.2812}, {0.5, 0.3222}, {0.75, 0.4989}, {1, 0.5641}, {1.4, 0.5945}, {3, 0.6078}}},
        {1, 1, 1.0, {{0.1, 0.2812}, {0.5, 0.3222}, {1, 0.3382}, {1.2, 0.4918}, {1.7, 0.6120}, {3, 0.6416}}},
        {2, 1, 0.5, {{0.1, 0.7253}, {0.5, 0.8471}, {0.75, 1.2391}, {1, 1.4188}, {3, 1.5834}}}};
    double worst = 0.0;
    for(const ref &r : R)
    {
        coral_case c;
        char t[256];
        std::snprintf(t, sizeof(t), "rho 1\nbody o mass 1 inertia 1 1 1 cog 0 0 0\nlifted l body o at 0 0 0 box %g %g %g Cs 1e6\n", r.Lx, r.Ly, r.H);
        read(c, t);
        for(const auto &a : r.A) worst = std::max(worst, std::fabs(part<lifted_object>(c, "l").added_mass(a.first)/a.second - 1.0));
    }
    {
        // the slope is that of the added mass
        coral_case c;
        read(c, "body o mass 1 inertia 1 1 1 cog 0 0 0\nlifted l body o at 0 0 0 box 8 6 3\nlifted a body o at 0 0 0 cylinder 6 height 8 volume 7 chamber open vent 0.5\n");
        double e = 0.0, m = 0.0;
        for(const char *n : {"l", "a"})
            for(double h=0.05; h<12.0; h+=0.173)
            {
                const auto &l = part<lifted_object>(c, n);
                e = std::max(e, std::fabs(l.added_mass_slope(h) - (l.added_mass(h + 1e-5) - l.added_mass(h - 1e-5))/2e-5));
                m = std::max(m, l.added_mass_slope(h));
            }
        check(e < 1e-6*m, "its slope against the submergence is exact");
    }
    check(worst < 0.11, fmt("boxes, bottom 0.02 to 3 m deep, against the potential flow: within %.1f %%", 100.0*worst));
    check(std::fabs(lifted_object::perforation_factor(0.05) - 1.0) < 1e-12 && std::fabs(lifted_object::perforation_factor(0.2) - 0.7 - 0.3*std::cos(M_PI*15.0/34.0)) < 1e-12
          && std::fabs(lifted_object::perforation_factor(0.34) - std::exp(-24.0/28.0)) < 1e-12, "perforation: the factors of DNV-RP-N103");

    // free vibration deep in the water
    coral_case c;
    read(c, "time dt 0.01 end 40\nbody o mass 200e3 inertia 1e6 1e6 1e6 cog 0 0 -47.5\njoint g prismatic ground o point 0 0 -47.5 axis 0 0 1\n"
            "winch w a ground 0 0 20 b o 0 0 -45 EA 6.5e8 L0 64.9\nlifted l body o at 0 0 -50 box 8 8 5 volume 25 Cd_z 0 Cd_pierce 0\n");
    timeint ti;
    ti.initialize(c.m, 0.0);
    const double A = part<lifted_object>(c, "l").added_mass(50.0), k = 6.5e8/64.9, Te = 2.0*M_PI*std::sqrt((200e3 + A)/k);
    double tl = -1.0, tf = -1.0, vp = 0.0;
    int nc = 0;
    const bool ok = run(c, ti, 0.0, 40.0, [&](double t)
    {
        const double v = c.m.body(0).v(2);
        if(vp < 0.0 && v >= 0.0) {const double tc = t - c.run.dt*v/(v - vp); if(tf < 0.0) tf = tc; else ++nc; tl = tc;}
        vp = v;
    });
    check(ok && std::fabs((tl - tf)/nc/Te - 1.0) < 2e-3, fmt("natural period on the wire %.4f s, 2 pi ((M + A)/k)^1/2 = %.4f s (A %.4g kg)", (tl - tf)/nc, Te, A));
    double sum = 0.0;
    c.run.dt = 0.01;
    timeint t2;
    coral_case s;
    read(s, "time dt 0.02 end 10\nbody o mass 200e3 inertia 1e6 1e6 1e6 cog 0 0 -47.5\nwinch w a ground 0 0 20 b o 0 0 -45 EA 6.5e8 T0 1e6\n"
            "lifted l body o at 0 0 -50 box 8 8 5 volume 25\nstatic\n");
    static_solve(s.m, 0.0);
    sum = part<winch>(s, "w").tension(s.m, 0.0);
    check(std::fabs(sum/((200e3 - 25*1025.0)*9.81) - 1.0) < 1e-6, fmt("at rest the wire holds the weight in water, %.6g N", sum));
}

static void test_entry()
{
    std::cout<<"entry at a constant velocity and the impact of a falling box"<<std::endl;
    {std::ofstream f("lift_z.dat"); f<<"0 0\n1 0\n2 -0.5\n20 -9.5\n";}
    coral_case c;
    read(c, "time dt 0.001 end 5\ngravity 0 0 -1e-9\n" + guided("lift_z.dat", 1e5) + "lifted l body o at 0 0 1 box 8 8 5 volume 0 Cd_pierce 0 Cd_z 0\n");
    timeint ti;
    ti.initialize(c.m, 0.0);
    double I = 0.0, pk = 0.0;
    bool ok = run(c, ti, 0.0, 5.0, [&](double t)
    {
        const double F = value(c, "l", "slam", t);
        I += F*c.run.dt;
        pk = std::max(pk, F);
    });
    const auto &l = part<lifted_object>(c, "l");
    const double v = 0.5, h = 1.0, Av = l.added_mass(h)*v;
    check(ok && std::fabs(value(c, "l", "h", 5.0) - h) < 1e-3 && std::fabs(I/Av - 1.0) < 5e-3, fmt("impulse of the slamming %.5g N s, momentum of the added mass %.5g N s", I, Av));
    check(std::fabs(pk/(0.5*1025*5.0*64*v*v) - 1.0) < 0.08, fmt("largest slamming force %.4g N, 1/2 rho Cs Ap v^2 = %.4g N", pk, 0.5*1025*5.0*64*v*v));

    // M v0 = (M + A) v1 for a stiff impact
    coral_case d;
    read(d, "time dt 0.0001 end 1\ngravity 0 0 -1e-9\nbody o mass 5e4 inertia 1e6 1e6 1e6 cog 0 0 0.01 velocity 0 0 -1\n"
            "lifted l body o at 0 0 0.01 box 8 8 5 volume 0 Cd_pierce 0 Cd_z 0 Cs 200\n");
    timeint t2;
    t2.initialize(d.m, 0.0);
    ok = run(d, t2, 0.0, 0.3);
    const double A = part<lifted_object>(d, "l").added_mass(-d.m.body(0).x(2)), v1 = -5e4/(5e4 + A);
    check(ok && std::fabs(d.m.body(0).v(2)/v1 - 1.0) < 5e-3, fmt("a box of 50 t at 1 m/s leaves the impact with %.4f m/s, momentum: %.4f m/s", -d.m.body(0).v(2), -v1));

    // a wave far below the surface: (rho V + A) dw/dt on a body held still
    {std::ofstream f("lift_z.dat"); f<<"0 0\n1 0\n";}
    coral_case w;
    read(w, "time dt 0.05 end 8\nwaves regular H 2 T 8\nbody o mass 1e5 inertia 1e6 1e6 1e6 cog 0 0 0\njoint g fixed ground o point 0 0 0\n"
            "lifted l body o at 0 0 -20 box 2 2 1 Cd_z 0 Cd_pierce 0\n");
    timeint t3;
    t3.initialize(w.m, 0.0);
    double fm = 0.0;
    run(w, t3, 0.0, 8.0, [&](double t) {fm = std::max(fm, value(w, "l", "Fz", t) - value(w, "l", "buoyancy", t));});
    const double om = 2.0*M_PI/8.0, a = om*om*std::exp(-om*om/9.81*19.5);
    const double Fw = (1025*4 + part<lifted_object>(w, "l").added_mass(20.0))*a;
    check(std::fabs(fm/Fw - 1.0) < 0.01, fmt("in a wave: force %.5g N, (rho V + A) dw/dt = %.5g N", fm, Fw));
}

static void test_chamber()
{
    std::cout<<"suction anchor: air, plug, impact on the lid, drainage"<<std::endl;
    const double rho = 1025, g = 9.81, D = 6, H = 8, Ac = 0.25*M_PI*D*D, patm = 101325;
    // vents closed, the anchor floats on its air
    {
        coral_case c;
        read(c, "time dt 0.02 end 200\nbody o mass 60e3 inertia 1e6 1e6 1e6 cog 0 0 4.05\njoint g prismatic ground o point 0 0 0 axis 0 0 1\n"
                "lifted a body o at 0 0 0.05 cylinder 6 height 8 volume 7.6 chamber open Cd_pierce 40\n");
        timeint ti;
        ti.initialize(c.m, 0.0);
        const bool ok = run(c, ti, 0.0, 200.0);
        const double h = value(c, "a", "h", 200.0), p = value(c, "a", "pressure", 200.0), s = value(c, "a", "level", 200.0);
        const double pe = (60e3 - rho*7.6*h/H)*g/Ac, se = H - H*patm/(patm + pe);
        check(ok && std::fabs(p/pe - 1.0) < 2e-3 && std::fabs(s/se - 1.0) < 1e-2 && std::fabs(h - s - p/(rho*g)) < 1e-2,
              fmt("closed vents: floats %.3f m deep on %.0f Pa (weight: %.0f Pa), water inside %.3f m", h, p, pe, s));
    }
    // vents open, constant speed: the air leaves with the speed of the anchor
    {
        {std::ofstream f("lift_z.dat"); f<<"0 0\n1 0\n2 -0.25\n30 -7.25\n";}
        coral_case c;
        read(c, "time dt 0.02 end 20\n" + guided("lift_z.dat", 1e5) + "lifted a body o at 0 0 1 cylinder 6 height 8 volume 7.6 chamber open vent 0.28\n");
        timeint ti;
        ti.initialize(c.m, 0.0);
        const bool ok = run(c, ti, 0.0, 20.0);
        const double p = value(c, "a", "pressure", 20.0), pe = 0.5*1.225*std::pow(0.25*Ac/(0.62*0.28), 2);
        check(ok && std::fabs(p/pe - 1.0) < 0.02, fmt("open vents (1 %%), 0.25 m/s: %.1f Pa under the lid, orifice %.1f Pa", p, pe));
    }
    // full: the plug moves with the anchor
    {
        coral_case c;
        read(c, "time dt 0.01 end 40\nbody o mass 60e3 inertia 1e6 1e6 1e6 cog 0 0 -26\njoint g prismatic ground o point 0 0 -26 axis 0 0 1\n"
                "winch w a ground 0 0 20 b o 0 0 -22 EA 4e8 L0 41.9\nlifted a body o at 0 0 -30 cylinder 6 height 8 volume 7.6 chamber open vent 0.0028 Cd_z 0 Cd_pierce 0\n");
        timeint ti;
        ti.initialize(c.m, 0.0);
        double tl = -1.0, tf = -1.0, vp = 0.0;
        int nc = 0;
        const bool ok = run(c, ti, 0.0, 40.0, [&](double t)
        {
            const double v = c.m.body(0).v(2);
            if(vp < 0.0 && v >= 0.0) {const double tc = t - c.run.dt*v/(v - vp); if(tf < 0.0) tf = tc; else ++nc; tl = tc;}
            vp = v;
        });
        const double plug = rho*Ac*(H*(1.0 - 0.02*patm/(patm + rho*g*22.0)) + 0.61*0.5*D), out = part<lifted_object>(c, "a").added_mass(30.0);
        const double Te = 2.0*M_PI*std::sqrt((60e3 + plug + out)/(4e8/41.9));
        check(ok && std::fabs((tl - tf)/nc/Te - 1.0) < 0.02, fmt("full: natural period %.3f s, with the plug and the water on the lid %.3f s (%.4g + %.4g kg)", (tl - tf)/nc, Te, plug, out));
    }
    // at rest 3000 m down on its wire: stays there
    {
        coral_case c;
        read(c, "time dt 0.02 end 20\nbody o mass 95e3 inertia 1e6 1e6 1e6 cog 0 0 -3004\njoint g prismatic ground o point 0 0 0 axis 0 0 1\n"
                "winch w a ground 0 0 0 b o 0 0 -3000 EA 9e8 T0 810285 wire_mass 60 wire_weight 512\nlifted a body o at 0 0 -3008 cylinder 6 height 8 volume 12.1 chamber open vent 0.85\n");
        timeint ti;
        ti.initialize(c.m, 0.0);
        double zm = 0.0;
        const bool ok = run(c, ti, 0.0, 20.0, [&](double) {zm = std::max(zm, std::fabs(c.m.body(0).x(2) + 3004.0));});
        check(ok && zm < 0.03, fmt("at rest 3000 m down on its wire it stays within %.4f m", zm));
    }
    // the water column hits the lid: its momentum goes into the anchor
    {
        {std::ofstream f("lift_z.dat"); f<<"0 0\n1 0\n2 -0.5\n30 -14.5\n";}
        auto hit = [&](double dt, double &pk)
        {
            coral_case c;
            char t[64];
            std::snprintf(t, sizeof(t), "time dt %g end 20\n", dt);
            read(c, t + guided("lift_z.dat", 1e6) + "lifted a body o at 0 0 -5 cylinder 6 height 8 volume 7.6 chamber open vent 0.5 Cd_z 0 Cd_pierce 0\n");
            timeint ti;
            ti.initialize(c.m, 0.0);
            // the first impact: from the jump of the force until it is gone
            double I = 0.0;
            bool on = false, over = false;
            pk = 0.0;
            run(c, ti, 0.0, 9.0, [&](double x)
            {
                const double F = value(c, "a", "lid", x);
                if(!on && x > 5.0 && F > 1e5) on = true;
                if(on && F <= 0.0) over = true;
                if(on && !over) I += F*dt;
                pk = std::max(pk, F);
            });
            return I;
        };
        double p1, p2;
        const double I1 = hit(0.01, p1), I2 = hit(0.0025, p2);
        const double M = rho*Ac*(H*0.98 + 0.61*0.5*D)*0.5;
        check(I1 > M && I1 < 2.0*M && std::fabs(I2/I1 - 1.0) < 0.08, fmt("the column stops at 0.5 m/s: impulse on the lid %.4g N s (dt/4: %.4g), momentum %.4g (once: it stops, twice: it bounces off the air)", I1, I2, M));
        check(std::fabs(p2/p1 - 1.0) < 0.1, fmt("the impact: %.4g N, dt/4: %.4g N", p1, p2));
    }
    // lifted out of the water with holes in the floor: Torricelli
    {
        {std::ofstream f("lift_z.dat"); f<<"0 0\n1 0\n";}
        coral_case c;
        read(c, "time dt 0.05 end 200\nbody o mass 1e5 inertia 1e6 1e6 1e6 cog 0 0 0\njoint g fixed ground o point 0 0 0\n"
                "waves component a 4 w 1e-6 phase 0\nlifted b body o at 0 0 -1 box 5 5 3 volume 3 chamber holes 0.2 vent 0.5\n");
        // the sea at +4 m: full; then taken away
        timeint ti;
        ti.initialize(c.m, 0.0);
        const double s0 = part<lifted_object>(c, "b").chamber().s;
        coral_case d;
        read(d, "time dt 0.05 end 200\nbody o mass 1e5 inertia 1e6 1e6 1e6 cog 0 0 0\njoint g fixed ground o point 0 0 0\n"
                "lifted b body o at 0 0 1 box 5 5 3 volume 3 chamber holes 0.2 vent 0.5\n");
        timeint t2;
        t2.initialize(d.m, 0.0);
        std::vector<double> st;
        part<lifted_object>(c, "b").save_state(st);
        size_t k = 0;
        st[4] = 0.0;
        part<lifted_object>(d, "b").load_state(st, k);
        double te = -1.0, F0 = 0.0;
        run(d, t2, 0.0, 200.0, [&](double t)
        {
            if(F0 == 0.0) F0 = value(d, "b", "lid", t);
            if(te < 0.0 && part<lifted_object>(d, "b").chamber().s < 0.05*s0) te = t;
        });
        const double Te = 25.0/(0.62*0.2)*std::sqrt(2.0*s0/g)*(1.0 - std::sqrt(0.05));
        check(std::fabs(te/Te - 1.0) < 0.05, fmt("drains to 5 %% in %.1f s, Torricelli %.1f s", te, Te));
        check(std::fabs(-F0/(rho*g*s0*25.0) - 1.0) < 0.05, fmt("first it carries the water inside, %.4g N of %.4g N", -F0, rho*g*s0*25.0));
    }
}

static void test_wire()
{
    std::cout<<"a long wire and the compensator"<<std::endl;
    // 1000 m of wire, 30 kg/m, 100 t in the water
    const double EA = 5e8, L = 1000, m = 30, w = 256, W = 1e6;
    coral_case s;
    read(s, "body o mass 1.019367992e5 inertia 1e5 1e5 1e5 cog 0 0 -1000\njoint g prismatic ground o point 0 0 0 axis 0 0 1\n"
            "winch w a ground 0 0 0 b o 0 0 -1000 EA 5e8 L0 1000 wire_mass 30 wire_weight 256\nstatic\n");
    static_solve(s.m, 0.0);
    const double e = -1000.0 - s.m.body(0).x(2), ee = L*(W + 0.5*w*L)/EA;
    check(std::fabs(e/ee - 1.0) < 1e-5 && std::fabs(value(s, "w", "tension_tip", 0.0)/(W + w*L) - 1.0) < 1e-5,
          fmt("1000 m of wire stretch by %.4f m, L (W + w L/2)/EA = %.4f m; tension at the tip %.5g N", e, ee, value(s, "w", "tension_tip", 0.0)));
    coral_case c;
    read(c, "time dt 0.02 end 60\nbody o mass 1.019367992e5 inertia 1e5 1e5 1e5 cog 0 0 -1002\njoint g prismatic ground o point 0 0 0 axis 0 0 1\n"
            "winch w a ground 0 0 0 b o 0 0 -1002 EA 5e8 L0 1000 wire_mass 30 wire_weight 256\n");
    timeint ti;
    ti.initialize(c.m, 0.0);
    double tl = -1.0, tf = -1.0, vp = 0.0;
    int nc = 0;
    run(c, ti, 0.0, 60.0, [&](double t)
    {
        const double v = c.m.body(0).v(2);
        if(vp < 0.0 && v >= 0.0) {const double tc = t - c.run.dt*v/(v - vp); if(tf < 0.0) tf = tc; else ++nc; tl = tc;}
        vp = v;
    });
    const double Te = 2.0*M_PI*std::sqrt((W/9.81 + m*L/3.0)*L/EA);
    // the wave equation of the wire with a mass at its end: b tan b = m L/M
    double lo = 1e-6, hi = 0.5*M_PI - 1e-9;
    for(int i=0; i<100; ++i) {const double b = 0.5*(lo + hi); (b*std::tan(b) < m*L/(W/9.81) ? lo : hi) = b;}
    const double Tx = 2.0*M_PI*L/(lo*std::sqrt(EA/m));
    check(std::fabs((tl - tf)/nc/Te - 1.0) < 2e-3 && std::fabs(Te/Tx - 1.0) < 5e-3,
          fmt("natural period %.4f s; DNV-RP-N103 with a third of the wire %.4f s, wave equation %.4f s", (tl - tf)/nc, Te, Tx));

    // the compensator: the tip goes up and down 1 m in 8 s
    {
        std::ofstream f("lift_z.dat");
        for(int i=0; i<=4000; ++i) f<<0.05*i<<" "<<std::sin(2.0*M_PI*0.05*i/8.0)<<"\n";
    }
    auto residual = [&](const std::string &opt, double t0, double t1, double *stroke, double *late)
    {
        coral_case k;
        read(k, "time dt 0.01 end 200\nbody tip mass 1e5 inertia 1e5 1e5 1e5 cog 0 0 20\nbody o mass 1e4 inertia 1e4 1e4 1e4 cog 0 0 0\n"
                "joint a prismatic ground tip point 0 0 20 axis 0 0 1\njoint b prismatic ground o point 0 0 0 axis 0 0 1\n"
                "drive d joint a file lift_z.dat k 1e9 c 1e7\nwinch w a tip 0 0 20 b o 0 0 0 EA 5e7 T0 98100 c 4e4 compensate 1 " + opt + "\n");
        timeint q;
        q.initialize(k.m, 0.0);
        double zmin = 1e9, zmax = -1e9, sm = 0.0, amax = 0.0;
        run(k, q, 0.0, t1, [&](double t)
        {
            if(t > t0) {zmin = std::min(zmin, k.m.body(1).x(2)); zmax = std::max(zmax, k.m.body(1).x(2));}
            sm = std::max(sm, std::fabs(part<winch>(k, "w").compensated()));
            if(late && t > *late) amax = std::max(amax, std::fabs(k.m.body(1).vd(2)));
        });
        if(stroke) *stroke = sm;
        if(late) *late = amax;
        return 0.5*(zmax - zmin);
    };
    const double om = 2.0*M_PI/8.0;
    const double r0 = residual("centre 1e9", 40, 80, nullptr, nullptr), r1 = residual("delay 0.3", 40, 80, nullptr, nullptr);
    check(r0 < 0.01 && std::fabs(r1/(2.0*std::sin(0.5*om*0.3)) - 1.0) < 0.04, fmt("load moves %.4f m of 1 m; with a delay of 0.3 s %.4f m, 2 sin(w d/2) = %.4f m", r0, r1, 2.0*std::sin(0.5*om*0.3)));
    double st = 0.0;
    const double r2 = residual("stroke 1.2", 40, 80, &st, nullptr);
    check(st <= 0.6 + 1e-9 && r2 > 0.3 && r2 < 0.6, fmt("a stroke of 1.2 m: the cylinder takes %.4f m each way, the load moves %.3f m", st, r2));
    const double r3 = residual("centre 30", 120, 160, nullptr, nullptr), e3 = 1.0/std::sqrt(1.0 + om*om*900.0);
    check(std::fabs(r3/e3 - 1.0) < 0.12, fmt("led back in 30 s: %.4f m, 1/(1 + w^2 T^2)^1/2 = %.4f m", r3, e3));
    // switched off at the largest velocity of the tip: a step in the load's velocity, or a ramp
    double a1 = 39.0, a2 = 39.0;
    residual("until 40", 100, 60, nullptr, &a1);
    residual("until 40 ramp 8", 100, 60, nullptr, &a2);
    check(a2 < 0.35*a1 && a2 < 1.6*om*om, fmt("switched off in one step: the load's acceleration %.2f m/s2, with a ramp of 8 s %.2f m/s2 (tip %.2f)", a1, a2, om*om));
}

static void test_state()
{
    std::cout<<"restart, errors"<<std::endl;
    const std::string in = "time dt 0.02 end 60\nwaves jonswap Hs 2 Tp 8 n 40\nbody o mass 60e3 inertia 5e5 5e5 2e5 cog 0 0 7\n"
        "winch w a ground 0 0 40 b o 0 0 11 EA 2e8 T0 5.886e5 c 2e4 hoist -0.3 from 1 until 50 ramp 2 compensate 0.9 from 5 until 55 ramp 3 delay 0.2 stroke 4 centre 40 wire_mass 20\n"
        "lifted a body o at 0 0 3 cylinder 6 height 8 volume 7.6 chamber open vent 0.8\n";
    coral_case c, d;
    read(c, in);
    read(d, in);
    timeint a, b;
    a.initialize(c.m, 0.0);
    double slack = 1e30;
    const bool ok = run(c, a, 0.0, 60.0, [&](double) {slack = std::min(slack, part<winch>(c, "w").tension(c.m, 0.0));});
    b.initialize(d.m, 0.0);
    run(d, b, 0.0, 60.0);
    check(ok && (c.m.body(0).x - d.m.body(0).x).norm() == 0.0, fmt("an anchor lowered through waves of Hs 2 m: bottom at %.2f m, smallest tension %.3g N", c.m.body(0).x(2) - 4.0, slack));
    std::vector<double> v, u;
    for(auto &l : c.m.load_list) l->save_state(v);
    size_t k = 0;
    bool same = true;
    for(auto &l : d.m.load_list) same = l->load_state(v, k) && same;
    for(auto &l : d.m.load_list) l->save_state(u);
    check(same && k == v.size() && u == v, "the states come back as they were written");

    const std::string o = "body o mass 1e4 inertia 1 1 1\n";
    check(throws(o + "lifted a body o at 0 0 0 box 2 2 1 volume 5\n").find("volume") != std::string::npos
          && throws(o + "lifted a body o at 0 0 0 box 2 2 1 vent 0.1\n").find("chamber") != std::string::npos
          && throws(o + "lifted a body o at 0 0 0 box 2 2 1 perforation 0.7\n").find("perforation") != std::string::npos
          && throws(o + "lifted a body ground at 0 0 0 box 2 2 1\n").find("ground") != std::string::npos
          && throws(o + "winch w a ground 0 0 9 b o 0 0 1 EA 1e6 compensate 1 from 0 until 5 ramp 4\n").find("ramp") != std::string::npos,
          "wrong input is refused");
}

int main()
{
    std::cout<<"coral_lift_test"<<std::endl;
    test_added_mass();
    test_entry();
    test_chamber();
    test_wire();
    test_state();
    std::remove("lift_z.dat");
    std::cout<<(nfail ? "FAILED: " + std::to_string(nfail) : std::string("all passed"))<<std::endl;
    return nfail ? 1 : 0;
}
