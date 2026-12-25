// REEF3D::CORAL unit test of the parts for operations with several bodies side by side (ship-to-ship transfer, float-over,
// crane lifts): contact (coral_contact: fenders, deck supports, mating cones, friction with stick and slip), the winch
// (coral_winch: hoisting, constant tension, heave compensation), ropes with a load-extension table and a release time
// (coral_spring), mass moved between bodies (coral_mass_transfer), and the damping lid on the free surface in the gap between two
// hulls (coral_panel_solver).
// Checks against closed forms: energy of a berthing against a fender's table, a block on a slope, the wedge of a cone, the
// tension of a hoisted load, the sinkage and the inertia of moved mass, the energy balance of the damping lid.
// Build and run: coral_tests.sh
// Architect: Hans Bihs
#include"coral/io/coral_input.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_static.h"
#include"coral/core/coral_timeint.h"
#include"coral/panel/coral_panel_solver.h"
#include"coral/structure/coral_contact.h"
#include"coral/structure/coral_mass_transfer.h"
#include"coral/structure/coral_spring.h"
#include"coral/structure/coral_winch.h"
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
// steps of the case's dt until t1; after each step f(t); false when a step fails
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

static void test_fender()
{
    std::cout<<"fender: berthing against a reaction table"<<std::endl;
    // a pneumatic fender's curve: progressive
    std::ofstream("mb_fender.dat")<<"# compression [m] reaction [N]\n0 0\n0.4 1.5e5\n0.8 4.2e5\n1.2 9.0e5\n1.6 1.8e6\n2.0 3.4e6\n";
    const force_curve R({0, 0.4, 0.8, 1.2, 1.6, 2.0}, {0, 1.5e5, 4.2e5, 9.0e5, 1.8e6, 3.4e6});
    const double M = 2.0e7, v = 0.3;
    auto berth = [&](const std::string &more, double &dmax, double &Nmax, double &vout, double &Emax)
    {
        coral_case c;
        read(c, "gravity off\ntime dt 0.01 end 40 rho_inf 1\nbody ship mass 2e7 inertia 1e9 1e10 1e10 cog 0 10 0 velocity 0 -0.3 0\n"
                "contact f a ship 0 5 0 b ground plane 0 0 0 normal 0 1 0 radius 3.3 curve mb_fender.dat" + more + "\n");
        timeint ti(c.run.ti);
        ti.initialize(c.m, 0.0);
        const contact_load &f = part<contact_load>(c, "f");
        dmax = Nmax = Emax = 0.0;
        const bool ok = run(c, ti, 0.0, 40.0, [&](double)
        {
            dmax = std::max(dmax, -f.gap(c.m));
            Nmax = std::max(Nmax, f.normal_force(c.m));
            Emax = std::max(Emax, f.potential(c.m));
        });
        vout = c.m.body(0).v(1);
        return ok;
    };
    double d, N, vo, E;
    bool ok = berth("", d, N, vo, E);
    // 1/2 M v^2 = int R dd
    double lo = 0.0, hi = 5.0;
    for(int i=0; i<100; ++i) {const double x = 0.5*(lo + hi); (R.work(x) < 0.5*M*v*v ? lo : hi) = x;}
    check(ok && std::fabs(d/lo - 1.0) < 1e-3 && std::fabs(N/R(lo) - 1.0) < 2e-3 && std::fabs(E/(0.5*M*v*v) - 1.0) < 1e-3,
          fmt("a ship of 20 000 t at 0.3 m/s: compression %.4f m, reaction %.4g N (energy balance %.4f m, %.4g N)", d, N, lo, R(lo)));
    check(std::fabs(vo/v - 1.0) < 1e-3, fmt("without damping it leaves at %.5f m/s", vo));
    const double E0 = E;
    ok = berth(" chi 1.0", d, N, vo, E);
    check(ok && vo > 0.0 && vo < 0.9*v && d < lo && E < E0, fmt("chi 1 s/m: compression %.4f m, it leaves at %.4f m/s", d, vo));

    // outside of the rectangle of a hull side there is nothing; both bodies take the same force at the same point
    coral_case c;
    read(c, "gravity off\nbody a mass 1e6 inertia 1e7 1e7 1e7 cog 3 1 0 rpy 5 0 10\nbody b mass 2e6 inertia 1e7 1e7 1e7 cog 0 -4 1 rpy 0 3 0\n"
            "contact in a a 1 0.5 0.3 b b plane 0 0 0 normal 0 1 0 size 10 4 along 1 0 0 radius 1 k 1e6 exponent 1.5 mu 0.3\n"
            "contact out a a 6 0.5 0.3 b b plane 0 0 0 normal 0 1 0 size 10 4 along 1 0 0 radius 1 k 1e6\n");
    c.m.initialize(0.0);
    c.m.bodies[0].v = Vec3(0.2, -0.1, 0.3);
    VecX f;
    c.m.forces(0.0, f);
    check(part<contact_load>(c, "out").normal_force(c.m) == 0.0
          && std::fabs(part<contact_load>(c, "in").normal_force(c.m)/(1e6*std::pow(0.5, 1.5)) - 1.0) < 1e-12,
          "k d^p inside of the rectangle, no force beside it");
    const Vec3 F = f.segment<3>(0) + f.segment<3>(6);
    Vec3 M0 = Vec3::Zero();
    for(int i=0; i<2; ++i)
        M0 += c.m.body(i).R*f.segment<3>(6*i + 3) + c.m.body(i).x.cross(f.segment<3>(6*i));
    check(F.norm() < 1e-9*f.norm() && M0.norm() < 1e-9*f.norm(), fmt("force and moment of the pair in balance (%.1e, %.1e of the force)", F.norm()/f.norm(), M0.norm()/f.norm()));
}

static void test_friction()
{
    std::cout<<"friction: a block on a slope of 10 deg"<<std::endl;
    const double th = 10.0*M_PI/180.0, g = 9.81;
    auto slope = [&](double mu, double tend, double &s, double &v)
    {
        char t[1024];
        std::snprintf(t, sizeof(t),
            "time dt 0.01 end 60\nbody box mass 1e5 inertia 2e5 2e5 2e5 cog 0 0 1\n"
            "gravity %.16g 0 %.16g\n", g*std::sin(th), -g*std::cos(th));     // the slope along x, its normal z
        std::string x = t;
        const char *cx[4] = {"-1 -1", "1 -1", "1 1", "-1 1"};
        for(int k=0; k<4; ++k)
        {
            std::snprintf(t, sizeof(t), "contact p%d a box %s 0 b ground plane 0 0 0 normal 0 0 1 k 5e7 chi 1 mu %g\n", k, cx[k], mu);
            x += t;
        }
        coral_case c;
        read(c, x + "static\n");
        const static_result r = static_solve(c.m, 0.0);
        const double x0 = c.m.body(0).x(0);
        double N = 0.0;
        for(int k=0; k<4; ++k) N += part<contact_load>(c, "p" + std::to_string(k)).normal_force(c.m);
        timeint ti(c.run.ti);
        ti.initialize(c.m, 0.0);
        const bool ok = r.converged && std::fabs(N/(1e5*g*std::cos(th)) - 1.0) < 1e-6 && run(c, ti, 0.0, tend);
        s = c.m.body(0).x(0) - x0;
        v = c.m.body(0).v(0);
        return ok;
    };
    double s, v;
    bool ok = slope(0.2, 60.0, s, v);
    double s1, v1;
    ok = ok && slope(0.2, 30.0, s1, v1);
    check(ok && std::fabs(s) < 1e-4 && std::fabs(s - s1) < 1e-9, fmt("mu 0.2 > tan 10: it settles by %.1e m (the uphill supports slip) and stays (%.1e m from 30 to 60 s)", s, s - s1));
    ok = slope(0.1, 5.0, s, v);
    const double a = g*(std::sin(th) - 0.1*std::cos(th));
    check(ok && std::fabs(v/(a*5.0) - 1.0) < 5e-3 && std::fabs(s/(0.5*a*25.0) - 1.0) < 5e-3,
          fmt("mu 0.1: it slides, %.4f m and %.4f m/s after 5 s (%.4f, %.4f)", s, v, 0.5*a*25.0, a*5.0));
}

static void test_cone()
{
    std::cout<<"mating cone"<<std::endl;
    const std::string cone = " b ground cone 0 0 0 seat_radius 0.4 angle 30 height 1.2 radius 0.3 k 1e8 seat_k 4e8 ";
    // penetration of 5 mm into the wall: the force along its normal
    const double al = M_PI/6.0, z = 0.8, d = 0.005, rho = 0.4 + z*std::tan(al) - (0.3 - d)/std::cos(al);
    char t[512];
    std::snprintf(t, sizeof(t), "gravity off\nbody deck mass 1e6 inertia 1e7 1e7 1e7 cog 0 0 10\ncontact c a deck 0 %.17g %.17g", rho, z);
    coral_case c;
    read(c, t + cone + "\n");
    c.m.initialize(0.0);
    VecX f;
    c.m.forces(0.0, f);
    check(std::fabs(f(1) + 1e8*d*std::cos(al)) < 1e-3 && std::fabs(f(2) - 1e8*d*std::sin(al)) < 1e-3 && std::fabs(f(0)) < 1e-9,
          fmt("5 mm into the wall: %.6g N inwards, %.6g N up", -f(1), f(2)));
    c.m.bodies[0].x(1) += 2.0;
    c.m.forces(0.0, f);
    check(f.norm() == 0.0, "a pin beside the receptor: no force");

    // a deck of 100 t lowered on a wire 0.25 m off centre: the cone guides it to the seat
    coral_case e;
    read(e, "time dt 0.005 end 60\nbody pin mass 1e5 inertia 1e5 1e5 1e5 cog 0.25 0 2.2\n"
            "winch w a ground 0.25 0 42.2 b pin 0.25 0 2.2 EA 1e8 c 2e5 T0 981000 hoist -0.1 from 1 until 26 ramp 1\n"
            "contact c a pin 0.25 0 2.2" + cone + "chi 2 mu 0.1\ndrag dr body pin Q 2e4 2e4 0 1e5 1e5 1e5\n");
    timeint ti(e.run.ti);
    ti.initialize(e.m, 0.0);
    double Nw = 0.0;
    const contact_load &k = part<contact_load>(e, "c");
    const bool ok = run(e, ti, 0.0, 60.0, [&](double){Nw = std::max(Nw, k.normal_force(e.m, 0));});
    std::vector<double> ch;
    k.channel_values(e.m, 60.0, ch);
    check(ok && Nw > 0.0 && std::fabs(k.normal_force(e.m, 1)/981000.0 - 1.0) < 0.02 && part<winch>(e, "w").tension(e.m, 60.0) == 0.0 && ch[6] == 1.0
          && e.m.body(0).x(0) < 0.4 + 0.3*std::tan(al) - 0.3/std::cos(al) + 1e-3,
          fmt("lowered 0.25 m off centre: %.4g N on the wall, then on the seat (%.6g N), %.4f m off centre", Nw, k.normal_force(e.m, 1), e.m.body(0).x(0)));
}

static void test_winch()
{
    std::cout<<"winch"<<std::endl;
    const double g = 9.81, W = 5e4*g;
    {
        coral_case c;
        read(c, "time dt 0.01 end 40\nbody load mass 5e4 inertia 1e5 1e5 1e5 cog 0 0 0\nstatic\n"
                "winch w a ground 0 0 50 b load 0 0 1 EA 2e8 k_a 5e7 c 1e5 T0 490500 hoist 0.5 from 5 until 25 ramp 5 hoist -0.2 from 30 until 35\n");
        winch &w = part<winch>(c, "w");
        const double z0 = c.m.body(0).x(2);
        check(std::fabs(w.tension(c.m, 0.0)/W - 1.0) < 1e-12 && std::fabs(w.hoisted(25.0) - 7.5) < 1e-14 && std::fabs(w.hoisted(12.5) - 2.5) < 1e-14
              && std::fabs(w.hoisted(100.0) - 6.5) < 1e-14, "tension at the start, length hoisted by ramps and constant speed");
        timeint ti(c.run.ti);
        ti.initialize(c.m, 0.0);
        double Ta = 0.0;
        int n = 0;
        const bool ok = run(c, ti, 0.0, 25.0, [&](double t){if(t > 7.0 && t < 9.9) {Ta += w.tension(c.m, t); ++n;}});
        check(ok && std::fabs(Ta/n/(5e4*(g + 0.1)) - 1.0) < 1e-3, fmt("speeding up at 0.1 m/s^2: tension %.6g N (m (g + a) %.6g)", Ta/n, 5e4*(g + 0.1)));
        // the wire is stiffer by the length hoisted: less stretch
        const double L0 = w.wire_out(c.m, 0.0), st = W*(L0/2e8 + 1/5e7) - W*((L0 - 7.5)/2e8 + 1/5e7);
        run(c, ti, 25.0, 30.0);
        check(std::fabs(c.m.body(0).x(2) - z0 - 7.5 - st) < 2e-3, fmt("hoisted by %.4f m (7.5 and %.4f of the stretch)", c.m.body(0).x(2) - z0, st));
    }
    // the tip heaves +-1 m, T 8 s: the load with and without compensation, a tugger at constant tension
    const std::string ship = "time dt 0.02 end 80\nbody ship mass 1e7 inertia 1e9 1e9 1e9 cog 0 0 0\nbody load mass 5e4 inertia 1e5 1e5 1e5 cog 0 0 -30\n"
                             "joint j prismatic ground ship point 0 0 0 axis 0 0 1\ndrive d joint j sine 1.0 8 ramp 8 k 1e11 c 1e9\nforce up body ship F 0 0 98590500\n";
    auto swing = [&](const std::string &w, double &amp, double &Tmin, double &Tmax)
    {
        coral_case c;
        read(c, ship + w);
        timeint ti(c.run.ti);
        ti.initialize(c.m, 0.0);
        double lo = 1e9, hi = -1e9;
        Tmin = 1e30; Tmax = 0.0;
        winch &q = part<winch>(c, "w");
        const bool ok = run(c, ti, 0.0, 80.0, [&](double t)
        {
            if(t < 40.0) return;
            lo = std::min(lo, c.m.body(1).x(2)); hi = std::max(hi, c.m.body(1).x(2));
            Tmin = std::min(Tmin, q.tension(c.m, t)); Tmax = std::max(Tmax, q.tension(c.m, t));
        });
        amp = 0.5*(hi - lo);
        return ok;
    };
    double a0, a1, a2, T0, T1;
    const std::string wire = "winch w a ship 0 0 10 b load 0 0 -30 EA 2e8 c 1e5 T0 490500 ";
    const bool ok = swing(wire + "\n", a0, T0, T1) && swing(wire + "compensate 1\n", a1, T0, T1) && swing(wire + "compensate 0.95\n", a2, T0, T1);
    check(ok && std::fabs(a0 - 1.0) < 0.03 && a1 < 0.012 && std::fabs(a2 - 0.05) < 0.01,
          fmt("heave of the load for a tip of 1 m: %.4f, compensated %.4f (ideal), %.4f (95 %%)", a0, a1, a2));
    {
        // constant tension between two points that part and close by 1 m at up to 0.785 m/s
        double amp, S0, S1;
        const std::string line = "winch w a ship 0 0 10 b ground 0 0 -30 EA 2e8 T0 2e5 tension 2e5", hold = "\nforce hold body load F 0 0 490500\n";
        const bool okc = swing(line + hold, amp, T0, T1) && swing(line + " v_max 0.4" + hold, amp, S0, S1);
        // the static equilibrium with a tugger: a load of 50 t on a wire of 40 m pulled aside by 50 kN
        coral_case c;
        read(c, "time dt 0.01 end 5\nbody load mass 5e4 inertia 1e5 1e5 1e5 cog 0 0 0\nwinch w a ground 0 0 40 b load 0 0 0 EA 1e9 T0 490500\n"
                "winch t a ground 1000 0 0 b load 0 0 0 EA 1e8 T0 2e4 tension 5e4 v_max 0.3\n");
        const static_result r = static_solve(c.m, 0.0);
        timeint ti(c.run.ti);
        ti.initialize(c.m, 0.0);
        const double x = c.m.body(0).x(0);
        const bool oks = r.converged && run(c, ti, 0.0, 5.0) && std::fabs(x/(40.0*std::sin(std::atan(5e4/490500.0))) - 1.0) < 1e-3 && std::fabs(c.m.body(0).x(0) - x) < 1e-6;
        check(oks, fmt("static equilibrium with a tugger of 50 kN: %.4f m aside, still there after 5 s", x));
        check(okc && std::fabs(T0 - 2e5) < 1e-3 && std::fabs(T1 - 2e5) < 1e-3 && S0 == 0.0 && S1 > 1e6,
              fmt("constant tension %.6g .. %.6g N; a winch of 0.4 m/s cannot follow: %.4g .. %.4g N", T0, T1, S0, S1));
    }
    {
        // slack, broken, released
        coral_case c;
        read(c, "time dt 0.01 end 10\nbody load mass 5e4 inertia 1e5 1e5 1e5 cog 0 0 0\nwinch w a ground 0 0 50 b load 0 0 0 EA 2e8 T0 490500 break_time 2\n"
                "winch s a ground 0 0 50 b load 0 0 0 EA 2e8 L0 60\n");
        timeint ti(c.run.ti);
        ti.initialize(c.m, 0.0);
        run(c, ti, 0.0, 2.0);
        const double z2 = c.m.body(0).x(2);
        run(c, ti, 2.0, 3.0);
        check(part<winch>(c, "w").broken() && std::fabs(z2) < 1e-6 && std::fabs(c.m.body(0).x(2) + 0.5*g) < 0.06 && part<winch>(c, "s").tension(c.m, 3.0) == 0.0,
              fmt("released at 2 s: %.3f m fallen after 1 s, the slack wire without tension", -c.m.body(0).x(2)));
    }
}

static void test_rope()
{
    std::cout<<"rope with a load-extension table"<<std::endl;
    std::ofstream("mb_rope.dat")<<"# strain tension [N]\n0.05 1e5\n0.10 4e5\n0.20 1.4e6\n";
    coral_case c;
    read(c, "gravity off\ntime dt 0.01 end 5\nbody b mass 1e6 inertia 1e7 1e7 1e7 cog 11.5 0 0\n"
            "spring r a ground 0 0 0 b b 11.5 0 0 EA_curve mb_rope.dat L0 10 break_time 1\nspring s a ground 0 0 0 b b 11.5 0 0 EA_curve mb_rope.dat L0 12\n");
    const spring_damper &r = part<spring_damper>(c, "r");
    c.m.initialize(0.0);
    check(std::fabs(r.tension(c.m, 0.0) - 9e5) < 1e-6 && part<spring_damper>(c, "s").tension(c.m, 0.0) == 0.0, "15 % strain: 900 kN; slack below L0");
    // potential energy against the work of the table: 2.5e3 + 1.25e4 + 0.05*(4e5 + 9e5)/2, times L0
    check(std::fabs(r.potential(c.m)/(10.0*(0.05*1e5/2 + 0.05*5e5/2 + 0.05*1.3e6/2)) - 1.0) < 1e-12, fmt("its energy %.6g J", r.potential(c.m)));
    timeint ti(c.run.ti);
    ti.initialize(c.m, 0.0);
    run(c, ti, 0.0, 2.0);
    check(r.broken() && r.tension(c.m, 2.0) == 0.0 && std::fabs(r.time_broken() - 1.0) < 1e-9, "released at 1 s");
}

static void test_transfer()
{
    std::cout<<"mass transfer"<<std::endl;
    // two boxes on linear restoring, 1000 t from the centre of a to 3 m off the centre of b
    coral_case c;
    read(c, "time dt 0.05 end 400\nbody a mass 1e7 inertia 1e9 1e9 1e9 cog 0 0 0\nbody b mass 2e7 inertia 1e9 1e9 1e9 cog 0 40 0\n"
            "force wa body a F 0 0 9.81e7\nforce wb body b F 0 0 1.962e8\n"
            "linear6 ka body a point 0 0 0 k 1e6 1e6 1e7 1e9 1e9 1e9 c 1e6 1e6 1e7 1e9 1e9 1e9\nlinear6 kb body b point 0 40 0 k 1e6 1e6 2e7 1e9 1e9 1e9 c 1e6 1e6 2e7 1e9 1e9 1e9\n"
            "transfer t from a 0 0 0 to b 0 43 0 mass 1e6 start 10 duration 200\n");
    timeint ti(c.run.ti);
    ti.initialize(c.m, 0.0);
    const bool ok = run(c, ti, 0.0, 400.0);
    const double ra = c.m.body(0).x(2), rb = c.m.body(1).x(2), roll = std::atan2(c.m.body(1).R(2,1), c.m.body(1).R(2,2));
    check(ok && std::fabs(ra - 0.981) < 1e-4 && std::fabs(rb + 0.4905) < 1e-4 && std::fabs(roll*1e9/(-1e6*9.81*(3.0*std::cos(roll))) - 1.0) < 1e-3,
          fmt("a rises %.4f m (0.981), b sinks %.4f m (0.4905) and heels %.4f deg", ra, -rb, roll*180/M_PI));
    // the inertia went with it: accelerations under a force, without gravity
    coral_case e;
    read(e, "gravity off\nbody a mass 1e7 inertia 1e9 1e9 1e9 cog 0 0 0\nbody b mass 2e7 inertia 1e9 1e9 1e9 cog 0 40 0\n"
            "force fa body a F 1e6 0 0\nforce fb body b F 1e6 0 0\ntransfer t from a 0 0 0 to b 0 40 0 mass 2e6 start -2 duration 1\n");
    timeint te(e.run.ti);
    te.initialize(e.m, 0.0);
    check(std::fabs(e.m.body(0).vd(0)*8.0 - 1.0) < 1e-9 && std::fabs(e.m.body(1).vd(0)*22.0 - 1.0) < 1e-9, "accelerations of 8 000 t and 22 000 t under 1 MN");
}

static void test_static_start()
{
    std::cout<<"static equilibrium from supports just touching and slings just slack"<<std::endl;
    // a floating barge on linear restoring, a module of 600 t on it, a hook block on its wire with four slings to the module, a tugger:
    // Newton cannot start (the stiffness of supports and slings jumps at the start, nothing holds the hook's yaw)
    std::string x = "time dt 0.01 end 1\nbody barge mass 8.7e6 inertia 8e8 6e9 6e9 cog 0 0 0\nbody module mass 6e5 inertia 1e7 1.2e7 1.2e7 cog 0 0 8\n"
        "body hook mass 2e4 inertia 2e4 2e4 2e4 cog 0 0 30\nforce up body barge F 0 0 9.1233e7\n"
        "linear6 h body barge point 0 0 0 k 1.5e5 1.5e5 2.2e7 1.2e9 1e10 2e8\nwinch hoist a ground 0 0 75 b hook 0 0 31 EA 2e9 k_a 4e7 T0 1.9e5\n"
        "winch tug a ground 0 -20 20 b module 0 -4 10 EA 5e7 T0 5e4 tension 5e4 v_max 1\n";
    char t[512];
    const double c[4][2] = {{-5, -4}, {5, -4}, {5, 4}, {-5, 4}};
    for(int k=0; k<4; ++k)
    {
        std::snprintf(t, sizeof(t), "contact s%d a module %g %g 3 b barge plane %g %g 3 normal 0 0 1 k 2e8 chi 2 mu 0.3 kt 1e8\n"
                      "spring l%d a hook 0 0 29 b module %g %g 13 k 3e7 c 2e5 tension_only\n", k, c[k][0], c[k][1], c[k][0], c[k][1], k, c[k][0], c[k][1]);
        x += t;
    }
    coral_case q;
    read(q, x);
    const static_result r = static_solve(q.m, 0.0);
    double N = 0.0, S = 0.0;
    for(int k=0; k<4; ++k) {N += part<contact_load>(q, "s" + std::to_string(k)).normal_force(q.m); S += part<spring_damper>(q, "l" + std::to_string(k)).tension(q.m);}
    // the vertical balance of module and hook together: supports + hoist + tugger = weight
    const Vec3 u = (Vec3(0, -20, 20) - q.m.body(1).point(Vec3(0, -4, 2))).normalized();
    const double up = part<winch>(q, "hoist").tension(q.m, 0.0) + 5e4*u(2);
    timeint ti(q.run.ti);
    ti.initialize(q.m, 0.0);
    const Vec3 x0 = q.m.body(1).x;
    const bool ok = r.converged && std::fabs((N + up)/(6.2e5*9.81) - 1.0) < 1e-5 && run(q, ti, 0.0, 1.0) && (q.m.body(1).x - x0).norm() < 1e-5;
    check(ok, fmt("%.0f iterations; on the supports %.6g N, slings %.3g N; at rest after 1 s", r.iterations, N, S));
}

static void test_restart()
{
    std::cout<<"restart"<<std::endl;
    const std::string x = "time dt 0.01 end 8\nbody barge mass 1e7 inertia 1e9 1e9 1e9 cog 0 0 0\nbody deck mass 1e6 inertia 1e7 1e7 1e7 cog 0 0 5\n"
        "force w body barge F 0 0 107910000\nlinear6 k body barge point 0 0 0 k 1e6 1e6 2e7 1e9 1e9 1e9 c 1e6 1e6 2e7 1e9 1e9 1e9\n"
        "force push body barge F 3e6 0 0\n"
        "contact p1 a deck -3 -3 4 b barge plane 0 0 4 normal 0 0 1 k 1e8 chi 1 mu 0.02\ncontact p2 a deck 3 -3 4 b barge plane 0 0 4 normal 0 0 1 k 1e8 chi 1 mu 0.02\n"
        "contact p3 a deck 3 3 4 b barge plane 0 0 4 normal 0 0 1 k 1e8 chi 1 mu 0.02\ncontact p4 a deck -3 3 4 b barge plane 0 0 4 normal 0 0 1 k 1e8 chi 1 mu 0.02\n"
        "winch w a ground 0 0 60 b deck 0 0 6 EA 1e9 T0 1e5 hoist 0.02 from 1 until 7 compensate 0.9 tau 0.2 to barge 0 0 4\n"
        "winch t a ground 60 0 5 b deck 3 0 5 EA 1e8 T0 1e4 tension 2e4 v_max 0.5\n";
    coral_case a, b;
    read(a, x); read(b, x);
    timeint ta(a.run.ti), tb(b.run.ti);
    ta.initialize(a.m, 0.0); tb.initialize(b.m, 0.0);
    bool ok = run(a, ta, 0.0, 4.0);
    std::vector<double> s;
    a.m.save_state(s);
    ta.save_state(s);
    size_t k = 0;
    ok = ok && b.m.load_state(s, k) && tb.load_state(b.m, s, k) && k == s.size();
    ok = ok && run(a, ta, 4.0, 8.0) && run(b, tb, 4.0, 8.0);
    std::vector<double> sa, sb;
    a.m.save_state(sa); b.m.save_state(sb);
    check(ok && sa == sb, "sliding contacts and winches continue bit for bit");
}

static void test_gap()
{
    std::cout<<"damping lid in the gap of two barges"<<std::endl;
    auto solve = [&](double eps, bool sym, double depth, panel_solver **out, hydro_db &db)
    {
        static panel_mesh pm;
        pm = panel_mesh();
        pm.append(panel_mesh::box(40, 10, 3, 14, 4, 3), 0, 1.0, 0.0, Vec3(0, -6.0, 0));
        pm.append(panel_mesh::box(40, 10, 3, 14, 4, 3), 1, 1.0, 0.0, Vec3(0, 6.0, 0));
        int n = 0;
        if(eps >= 0.0) n = pm.add_gap_lid(-20, 20, -1, 1, eps, 14, 4);
        panel_options po;
        po.w = {0.8, 1.2, 1.4, 1.6};
        po.beta = {0.5*M_PI, 0.75*M_PI};
        po.ref = {Vec3(0, -6, 0), Vec3(0, 6, 0)};
        po.verbose = false;
        po.symmetry = sym;
        po.depth = depth;
        po.drift = 1; po.drift_method = 2;
        *out = new panel_solver(pm, po);
        db = (*out)->solve();
        return n;
    };
    panel_solver *p0, *p1, *p2, *p3, *pf, *pg;
    hydro_db d0, d1, d2, d3, df, dg;
    solve(-1.0, true, -1.0, &p0, d0);
    const int n = solve(0.0, true, -1.0, &p1, d1);
    solve(0.1, true, -1.0, &p2, d2);
    solve(0.1, false, -1.0, &p3, d3);
    solve(0.1, true, 12.0, &pf, df);
    solve(0.0, true, 12.0, &pg, dg);
    double e0 = 0.0, es = 0.0, ea = 0.0, ef = 0.0;
    for(size_t k=0; k<d0.w.size(); ++k)
    {
        const double A = d0.A[k].cwiseAbs().maxCoeff();
        e0 = std::max(e0, (d1.A[k] - d0.A[k]).cwiseAbs().maxCoeff()/A);
        es = std::max(es, (d3.A[k] - d2.A[k]).cwiseAbs().maxCoeff()/A);
        ea = std::max(ea, (d2.A[k] - d2.A[k].transpose()).cwiseAbs().topLeftCorner(3,3).maxCoeff()/d2.A[k].topLeftCorner(3,3).cwiseAbs().maxCoeff());
        ef = std::max(ef, (d0.A[k] - d0.A[k].transpose()).cwiseAbs().topLeftCorner(3,3).maxCoeff()/d0.A[k].topLeftCorner(3,3).cwiseAbs().maxCoeff());
    }
    check(n == 56 && e0 < 1e-12 && (d2.Ainf - d0.Ainf).cwiseAbs().maxCoeff() < 1e-12*d0.Ainf.cwiseAbs().maxCoeff(),
          fmt("epsilon 0: the coefficients without a lid (%.1e); A_inf the same with damping", e0));
    check(es < 5e-5, fmt("the same with and without the use of the symmetry (%.1e, the tables of the Green function)", es));
    check(ea < 1.5*ef + 1e-3, fmt("added mass symmetric with damping as without (%.1e, %.1e)", ea, ef));
    // the largest elevation over the frequencies
    auto peak = [](const panel_solver &p) {double m = 0.0; for(const auto &e : p.gap_eta) m = std::max(m, e.mean[0]); return m;};
    check(peak(*p2) < 0.6*peak(*p1) && p1->gap_eta.size() == 8, fmt("mean elevation at the resonance %.2f without, %.2f with epsilon 0.1", peak(*p1), peak(*p2)));
    // energy: incident = scattered + absorbed by the lid (the last frequency), in infinite and finite depth
    auto eb = [](const panel_solver &p) {double m = 0.0; for(double e : p.energy_balance) m = std::max(m, std::fabs(e)); return m;};
    check(eb(*p1) < 0.03 && eb(*p2) < 0.03 && eb(*pg) < 0.03 && eb(*pf) < 0.03,
          fmt("energy balance: %.4f, with the lid's losses %.4f; depth 12 m: %.4f, %.4f (of the scattered energy)", eb(*p1), eb(*p2), eb(*pg), eb(*pf)));
    for(panel_solver *p : {p0, p1, p2, p3, pf, pg}) delete p;
}

static void test_input()
{
    std::cout<<"input"<<std::endl;
    const std::string b = "body b mass 1 inertia 1 1 1\n";
    check(throws(b + "contact c a b 0 0 0 b ground k 1\n").find("plane") != std::string::npos
          && throws(b + "contact c a b 0 0 0 b b plane 0 0 0 normal 0 0 1 k 1\n").find("different bodies") != std::string::npos
          && throws(b + "contact c a b 0 0 0 b ground plane 0 0 0 normal 0 0 1\n").find("'k' is required") != std::string::npos
          && throws(b + "winch w a ground 0 0 1 b b 0 0 0 EA 1 hoist 1 from 3 until 2\n").find("until after from") != std::string::npos
          && throws(b + "transfer t from b 0 0 0 to ground mass 2 duration 1\n").find("no more than the mass") != std::string::npos
          && throws(b + "transfer t from ground to ground mass 2 duration 1\n").find("at least one end") != std::string::npos
          && throws(b + "spring s a ground 0 0 1 b b 0 0 0 k 1 EA_curve x\n").find("takes the place") != std::string::npos,
          "wrong lines are refused with the reason");
    check(throws(b + "contact c a b 0 0 0 b ground plane 0 0 0 normal 0 0 1\n").find("CORAL input", 5) == std::string::npos, "the line number once");
}

int main()
{
    std::cout<<"REEF3D::CORAL multi-body operations"<<std::endl;
    test_fender();
    test_friction();
    test_cone();
    test_winch();
    test_rope();
    test_transfer();
    test_static_start();
    test_restart();
    test_gap();
    test_input();
    std::cout<<(nfail==0 ? "all passed" : "FAILED")<<std::endl;
    return nfail==0 ? 0 : 1;
}
