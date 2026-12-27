// Standalone tests of the movable rocks of REEF3D::CORAL (src/coral/rock: the core of REEF3D::DEM) and their contact with the
// dynamic lines (src/coral/mooring/coral_mooring_obstacles.cpp): no MPI, no REEF3D.
// Build and run: coral_tests.sh, or
//         g++ -O2 -std=c++20 -I../../ThirdParty/eigen-5.0.0 -DEIGEN_MPL2_ONLY -I../../src coral_rock_test.cpp
//         <the objects of src/coral without reef3d/ and app/, dem_core, dem_core_detect, dem_shape> -o coral_rock_test
//
// Tests: a loose cable on a fixed box as on the flat seabed (depth, when a current moves it, how fast, the path), its weight
// on the rock below it and on the floor under the rock, a rock that the cable pushes over the floor (threshold and momentum),
// a cable on a moving rock (friction carries it along), a rock falling to its terminal velocity, a single rock in a current
// (what it sees, when it slides), a rock dropped on a cable (impulse), the height on which a tube lies, frozen rocks, restart
// bit for bit and its file of positions, pebbles that are light against the cable, rocks dropped at the same place, the samples of a
// resolved fluid, the water surface, clump weights and anchors on rocks, the stones that REEF3D::DEM moves in the resolved fluid
// (given by hand), threads, the floor, the keywords.
// Architect: Hans Bihs
#include"coral/core/coral_model.h"
#include"coral/core/coral_timeint.h"
#include"coral/core/coral_parallel.h"
#include"coral/core/coral_state.h"
#include"coral/hydro/coral_sampled_kinematics.h"
#include"coral/io/coral_input.h"
#include"coral/mooring/coral_mooring.h"
#include"coral/rock/coral_rock_bed.h"
#include"coral/rock/coral_fluid_rocks.h"
#include<algorithm>
#include<cmath>
#include<cstdio>
#include<filesystem>
#include<fstream>
#include<functional>
#include<iostream>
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
    char s[256];
    std::snprintf(s, sizeof(s), f, a, b, c, d);
    return s;
}

static std::string dir;
static std::string file(const std::string &name, const std::string &text)
{
    std::ofstream(dir + "/" + name)<<text;
    return dir + "/" + name;
}
template<class T> static T *load_of(coral_case &c)
{
    for(const auto &l : c.m.load_list)
        if(T *p = dynamic_cast<T*>(l.get())) return p;
    return nullptr;
}

static const double g = 9.80665, rho = 1025.0;
static const std::string head = "gravity 0 0 -9.80665\nrho 1025\ntime dt 0.005 end 1\nwaves depth 50\npoint e 0 0 -50\npoint f 10 0 -50\n";
// a cable of 10 m, d 0.2 m, 40 kg/m, without ends that hold it
static std::string cable(const std::string &more)
{
    return "mooring q dynamic a e b f no_seabed L 10 nseg 20 d 0.2 mass 40 EA 1e6 BA -0.5 EI 1e4 Cdn 1.2 Cdt 0 kb 1e5 cb 1e4 " + more + " outputs s\n";
}
static const double w = (40.0 - rho*0.25*M_PI*0.04)*g;       // in water [N/m]

static void test_bed()
{
    std::cout<<"a loose cable on a fixed rock with a flat top"<<std::endl;
    // the same numbers as on the flat seabed (coral_cable_test: a cable beside a monopile)
    file("slab.txt", "material 1 2650 0.6 0\nshape 1 box 14 6 1\nfixed 1 1 5 0 -50.6\n");
    const double mu = 0.6, Cd = 1.2, Cl = 0.9, q = 0.5*rho*0.2;
    const double Uc = std::sqrt(mu*w/(q*(Cd + mu*Cl))), Fn = w - q*Cl*Uc*Uc;
    double y[3], path = 0.0, work = 0.0, z = 0.0;
    const double F[3] = {0.97, 1.03, 1.3};
    for(int k=0; k<3; ++k)
    {
        coral_case c;
        c.read_string(head + "rocks r file " + dir + "/slab.txt\n" + cable("mu 0.6 near_bed 0.9 " + fmt("current 0 %.10g 0", F[k]*Uc)), ".");
        timeint ti(c.run.ti);
        ti.initialize(c.m, 0.0);
        const mooring_system *s = load_of<mooring_system>(c);
        double y0 = 0.0;
        for(int i=0; i<2000; ++i)
        {
            if(i==1000) {y0 = s->line_nodes(0)[10](1); path = s->slid(0, 10); work = s->slid_work(0, 10);}
            ti.step(c.m, 0.005*i, 0.005);
        }
        y[k] = (s->line_nodes(0)[10](1) - y0)/5.0;
        z = s->line_nodes(0)[10](2);
        path = s->slid(0, 10) - path;
        work = s->slid_work(0, 10) - work;
    }
    // the axis lies a radius above the top (-50.1), less the depth of the penalty under Fn
    const double dz = Fn/(1.0e5*0.2);
    check(std::fabs(z - (-50.0 - dz)) < 2.0e-4, fmt("it lies on the top: axis at %.5f m (%.5f)", z, -50.0 - dz));
    check(std::fabs(y[0]) < 1.0e-6 && y[1] > 0.5*0.03*Uc, fmt("it stays at %.2f and slides at %.2f of the current of the closed form (%.3f m/s)", F[0], F[1], Uc));
    check(std::fabs(y[2]/(0.3*Uc) - 1.0) < 0.01 && std::fabs(path/(5.0*y[2]) - 1.0) < 2.0e-3 && std::fabs(work/(Fn*path) - 1.0) < 0.01,
          fmt("at 1.3 times it slides at %.4f m/s (%.4f), the path counted %.3f m, the contact force %.1f N/m", y[2], 0.3*Uc, path, work/path) + fmt(" (%.1f)", Fn));
}

static void test_weight()
{
    std::cout<<"a cable over a free rock on the floor"<<std::endl;
    // the rock carries the cable (its ends hang free over it), the floor both: from the impulses of the DEM contacts
    file("one.txt", "material 1 2650 0.6 0\nwall_material 0.6 0\nshape 1 box 6 3 0.6\nwall 0 0 1 0 0 -50.7\nparticle 1 1 5 0 -50.4\n");
    coral_case c;
    c.read_string(head + "rocks r file " + dir + "/one.txt\n" + cable("mu 0.6"), ".");
    timeint ti(c.run.ti);
    ti.initialize(c.m, 0.0);
    const rock_bed *r = load_of<rock_bed>(c);
    const mooring_system *s = load_of<mooring_system>(c);
    for(int i=0; i<4000; ++i) ti.step(c.m, 0.005*i, 0.005);
    double N = 0.0;
    for(const dem_contact &k : r->dem().contacts) if(k.b < 0) N += k.P(0)/0.005;
    const double W = (2650.0 - rho)*6.0*3.0*0.6*g + 10.0*w;
    const Vec3 x = r->dem().bodies[0].x;
    check(std::fabs(N/W - 1.0) < 2.0e-3 && (x - Vec3(5.0, 0.0, -50.4)).norm() < 2.0e-3,
          fmt("the floor carries %.0f N (rock and cable in water: %.0f N), the rock lies still; the cable alone %.0f N", N, W, 10.0*w) + fmt(", lowest node %.2f m", s->line_nodes(0)[0](2)));
}

static void test_push()
{
    std::cout<<"a cable pushes a rock over the floor"<<std::endl;
    // smooth floor for the cable: it lies on a fixed slab without friction, in a current along y, against a box; the
    // box slides when the drag on the cable exceeds its friction on the slab
    const double mu = 0.5, V = 8.0*0.5*0.5, Wb = (2650.0 - rho)*V*g;
    const double Uc = std::sqrt(mu*Wb/(0.5*rho*0.2*1.2*10.0));
    double y[2], v = 0.0;
    for(int k=0; k<2; ++k)
    {
        file("push.txt", "material 1 2650 0.5 0\nshape 1 box 14 12 1\nshape 2 box 8 0.5 0.5\nfixed 1 1 5 4 -50.6\nparticle 2 1 5 0.36 -49.85\n");
        coral_case c;
        // the water does not act on the box (Cd, Cl 0)
        std::string q = cable(fmt("mu 0 current 0 %.10g 0", (k ? 1.1 : 0.9)*Uc));
        q.replace(q.find("kb 1e5 cb 1e4"), 13, "kb 1e6 cb 3e4");
        c.read_string(head + "rocks r file " + dir + "/push.txt Cd 0 Cl 0 Ca 0\n" + q, ".");
        timeint ti(c.run.ti);
        ti.initialize(c.m, 0.0);
        const rock_bed *r = load_of<rock_bed>(c);
        double y1 = 0.0;
        for(int i=0; i<1200; ++i) {if(i==200) y1 = r->dem().bodies[1].x(1); ti.step(c.m, 0.005*i, 0.005);}
        y[k] = r->dem().bodies[1].x(1) - y1;
        v = r->dem().bodies[1].v(1);
    }
    check(std::fabs(y[0]) < 1.0e-3 && y[1] > 0.02, fmt("it stays at 0.9 (%.5f m) and slides at 1.1 (%.3f m, %.3f m/s) of the current of the closed form (%.2f m/s)", y[0], y[1], v, Uc));
}

static void test_carried()
{
    std::cout<<"a cable on a rock that slides"<<std::endl;
    // a slab sliding without friction, 1 m/s along y; the cable on it is accelerated by friction until both move together.
    // Without water the momentum of both along y stays
    file("sled.txt", "material 1 2650 0 0\nwall_material 0 0\nshape 1 box 12 8 1\nwall 0 0 1 0 0 -51.1\nparticle 1 1 5 0 -50.6 0 0 0 0 1 0\n");
    coral_case c;
    c.read_string("gravity 0 0 -9.80665\nrho 1e-6\ntime dt 0.002 end 1\nwaves depth 50\npoint e 0 0 -50\npoint f 10 0 -50\nrocks r file " + dir + "/sled.txt dt 0.002\n"
                  + cable("mu 0.4"), ".");
    timeint ti(c.run.ti);
    ti.initialize(c.m, 0.0);
    const rock_bed *r = load_of<rock_bed>(c);
    const mooring_system *s = load_of<mooring_system>(c);
    const double M = 2650.0*96.0, mc = 400.0;
    auto vc = [&](double t0, double &yv) {(void)t0; double p = 0.0; const auto x = s->line_nodes(0); for(size_t i=0; i<x.size(); ++i) p += x[i](1); yv = p/x.size();};
    double y0, y1, y2, y3;
    vc(0, y0);
    int i = 0;
    for(; i<100; ++i) ti.step(c.m, 0.002*i, 0.002);
    vc(0, y1);
    const double v02 = r->dem().bodies[0].v(1);
    for(; i<1500; ++i) ti.step(c.m, 0.002*i, 0.002);
    vc(0, y2);
    for(; i<1600; ++i) ti.step(c.m, 0.002*i, 0.002);
    vc(0, y3);
    const double ve = r->dem().bodies[0].v(1), vcab = (y3 - y2)/0.2, V = M/(M + mc);
    check(std::fabs((y1 - y0)/(0.5*0.4*g*0.04) - 1.0) < 0.03, fmt("friction moves it %.4f m in 0.2 s (mu g t^2/2 = %.4f)", y1 - y0, 0.5*0.4*g*0.04));
    check(std::fabs(ve/V - 1.0) < 1.0e-5 && std::fabs(vcab/V - 1.0) < 2.0e-3 && std::fabs((1.0 - v02)*M/(mc*0.4*g*0.2) - 1.0) < 0.03,
          fmt("then both move at %.5f and %.5f m/s (momentum: %.5f); the rock lost what the cable gained", ve, vcab, V));
}

static void test_water()
{
    std::cout<<"water on the rocks"<<std::endl;
    // terminal velocity of a sphere: 4/3 (s - 1) g d / Cd
    const double d = 0.35, vt = std::sqrt(4.0/3.0*(2650.0/rho - 1.0)*g*d/1.0);
    file("fall.txt", "material 1 2650 0.6 0\nshape 1 sphere 0.175\nparticle 1 1 0 0 -10\n");
    {
        coral_case c;
        c.read_string("gravity 0 0 -9.80665\nrho 1025\ntime dt 0.005 end 1\nwaves depth 50\nrocks r file " + dir + "/fall.txt\n", ".");
        timeint ti(c.run.ti);
        ti.initialize(c.m, 0.0);
        for(int i=0; i<800; ++i) ti.step(c.m, 0.005*i, 0.005);
        const double v = -load_of<rock_bed>(c)->dem().bodies[0].v(2);
        check(std::fabs(v/vt - 1.0) < 1.0e-3, fmt("a rock sinks at %.4f m/s (%.4f)", v, vt));
    }
    // a flat box alone on the floor in a current: the water sees all of it; it slides when drag > mu (W - lift)
    file("cur.txt", "material 1 2650 0.5 0\nwall_material 0.5 0\nshape 1 box 1 1 0.4\nwall 0 0 1 0 0 -50\nparticle 1 1 0 0 -49.8\n");
    const double V = 0.4, deq = std::cbrt(6.0*V/M_PI), A = 0.25*M_PI*deq*deq, W = (2650.0 - rho)*V*g;
    double x[2], e = 0.0, p = 0.0;
    for(int k=0; k<2; ++k)
    {
        double Uc = 1.0;
        for(int pass=0; pass<2; ++pass)
        {
            coral_case c;
            c.read_string("gravity 0 0 -9.80665\nrho 1025\ntime dt 0.005 end 1\nwaves depth 50\nrocks r file " + dir + "/cur.txt Cd 0.9 Cl 0.4 " + fmt("current %.10g 0 0\n", (pass ? (k ? 1.05 : 0.95) : 1.0)*Uc), ".");
            timeint ti(c.run.ti);
            ti.initialize(c.m, 0.0);
            const rock_bed *r = load_of<rock_bed>(c);
            for(int i=0; i<(pass ? 1000 : 1); ++i) ti.step(c.m, 0.005*i, 0.005);
            e = r->seen(0);
            p = r->stands_out(0);
            if(pass) x[k] = r->dem().bodies[0].x(0);
            Uc = std::sqrt(0.5*W/(0.5*rho*A*e*(0.9*p + 0.5*0.4)));
        }
    }
    check(e == 1.0 && std::fabs(x[0]) < 1.0e-3 && x[1] > 0.05, fmt("a box in a current stays at 0.95 (%.5f m) and slides at 1.05 (%.2f m) of the closed form (e %.2f, p %.2f)", x[0], x[1], e, p));
    // a rock under another one is not seen
    file("two.txt", "material 1 2650 0.6 0\nwall_material 0.6 0\nshape 1 box 1 1 0.4\nshape 2 box 1.4 1.4 0.4\nwall 0 0 1 0 0 -50\nparticle 1 1 0 0 -49.8\nparticle 2 1 0 0 -49.4\n");
    coral_case c;
    c.read_string("gravity 0 0 -9.80665\nrho 1025\ntime dt 0.005 end 1\nwaves depth 50\nrocks r file " + dir + "/two.txt current 1 0 0\n", ".");
    timeint ti(c.run.ti);
    ti.initialize(c.m, 0.0);
    ti.step(c.m, 0.0, 0.005);
    const rock_bed *r = load_of<rock_bed>(c);
    check(r->seen(0)==0.0 && r->seen(1)==1.0, "a rock under another one feels no current");
}

static void test_drop()
{
    std::cout<<"a rock dropped on a cable"<<std::endl;
    // the cable hangs taut between two fixed ends; a sphere falls on its middle and comes to rest in the sag that carries it. While they touch, the
    // rock's momentum changes by its weight and the impulses of the cable
    file("drop.txt", "material 1 2650 0.6 0\nshape 1 sphere 0.25\nrelease 0.5\nparticle 1 1 5 0 -48.9\n");
    coral_case c;
    c.read_string("gravity 0 0 -9.80665\nrho 1025\ntime dt 0.002 end 1\nwaves depth 50\nrocks r file " + dir + "/drop.txt dt 0.002\n"
                  "mooring q dynamic a ground 0 0 -49.5 b ground 10 0 -49.5 no_seabed L 9.99 nseg 40 d 0.2 mass 40 EA 1e6 BA -0.5 EI 1e4 kb 1e6 cb 3e4 mu 0.5\n", ".");
    timeint ti(c.run.ti);
    ti.initialize(c.m, 0.0);
    rock_bed *r = load_of<rock_bed>(c);
    std::vector<std::string> n;
    r->channel_names(n);
    const int kf = int(std::find(n.begin(), n.end(), "r_Fline") - n.begin());
    const double W = (2650.0 - rho)*4.0/3.0*M_PI*std::pow(0.25, 3)*g;
    double Fmax = 0.0, F = 0.0, z05 = 0.0;
    for(int i=0; i<1000; ++i)
    {
        ti.step(c.m, 0.002*i, 0.002);
        std::vector<double> v;
        r->channel_values(c.m, 0.0, v);
        F = v[kf];
        Fmax = std::max(Fmax, F);
        if(i==200) z05 = r->dem().bodies[0].x(2);
    }
    check(z05 == -48.9 && Fmax > 3.0*W, fmt("it waits until its release, then hits the cable with %.0f N (%.1f times its weight in water)", Fmax, Fmax/W));
}

static void test_top()
{
    std::cout<<"the height on which a tube lies"<<std::endl;
    file("ball.txt", "material 1 2650 0.6 0\nshape 1 sphere 0.5\nfixed 1 1 0 0 0\nfixed 1 1 3 0 0.2\n");
    const rock_bed r("r", dir + "/ball.txt", rock_props(), Vec3(0, 0, -g));
    const double a = r.top(0.0, 0.0, 0.1), b = r.top(0.3, 0.0, 0.1), c = r.top(3.0, 0.2, 0.1);
    check(std::fabs(a - 0.6) < 2.0e-4 && std::fabs(b - std::sqrt(0.36 - 0.09)) < 3.0e-4 && std::fabs(c - 0.2 - std::sqrt(0.36 - 0.04)) < 3.0e-4 && r.top(1.5, 0.0, 0.1) < -1.0e29,
          fmt("on spheres: %.4f, %.4f, %.4f m; none between them", a, b, c));
    std::vector<obstacle_contact> k;
    r.find(Vec3(0.0, 0.42, 0.56), 0.1, 0.12, k);
    check(k.size()==1 && std::fabs(k[0].gap - 0.1) < 1.0e-9 && (k[0].n - Vec3(0.0, 0.6, 0.8)).norm() < 1.0e-9, "the gap and the normal beside a sphere");
}

static void test_restart()
{
    std::cout<<"restart and frozen rocks"<<std::endl;
    file("heap.txt", "material 1 2650 0.6 0.1\nwall_material 0.6 0.1\nshape 1 ellipsoid 0.2 0.17 0.14\nshape 2 box 0.3 0.25 0.2\nwall 0 0 1 0 0 -50.6\nwall 1 0 0 2 0 0\nwall -1 0 0 8 0 0\n"
         "wall 0 1 0 0 -1 0\nwall 0 -1 0 0 1 0\nblock 1 1 12 4 1 2.4 -0.75 -50.4 0.47 0.5 0.4 1 3\nrelease 1\nblock 2 1 4 1 1 4 0 -49 0.6 0.5 0.4 1 4\n");
    const std::string t = head + "rocks r file " + dir + "/heap.txt current 0.5 0.8 0\n" + cable("mu 0.4 near_bed 0.9 viv coupled current 0.2 0.8 0");
    coral_case A, B, C;
    A.read_string(t, ".");
    B.read_string(t, ".");
    timeint ta(A.run.ti), tb(B.run.ti);
    ta.initialize(A.m, 0.0);
    tb.initialize(B.m, 0.0);
    auto all = [](coral_case &c) {std::vector<double> v; for(const auto &l : c.m.load_list) l->save_state(v); return v;};
    for(int i=0; i<300; ++i) ta.step(A.m, 0.005*i, 0.005);
    std::vector<double> v = all(A);
    size_t k = 0;
    bool ok = true;
    for(const auto &l : B.m.load_list) ok = l->load_state(v, k) && ok;
    ok = ok && k==v.size();
    for(int i=300; i<400; ++i) {ta.step(A.m, 0.005*i, 0.005); tb.step(B.m, 0.005*i, 0.005);}
    const std::vector<double> a = all(A), b = all(B);
    double e = a.size()==b.size() ? 0.0 : 1.0;
    for(size_t i=0; i<std::min(a.size(), b.size()); ++i) if(a[i]==a[i] || b[i]==b[i]) e = std::max(e, std::fabs(a[i] - b[i]));
    check(ok && e == 0.0, fmt("52 rocks and a cable: a restart goes on bit for bit (largest difference %.1e)", e));
    file("held.txt", "material 1 2650 0.6 0.1\nshape 1 ellipsoid 0.2 0.17 0.14\nblock 1 1 12 4 1 2.4 -0.75 -50.4 0.47 0.5 0.4 1 3\n");
    C.read_string(head + "rocks r file " + dir + "/held.txt frozen current 0.5 0.8 0\n" + cable("mu 0.4"), ".");
    timeint tc(C.run.ti);
    tc.initialize(C.m, 0.0);
    const Vec3 x = load_of<rock_bed>(C)->dem().bodies[5].x;
    for(int i=0; i<100; ++i) tc.step(C.m, 0.005*i, 0.005);
    check(load_of<rock_bed>(C)->dem().bodies[5].x == x, "frozen rocks stay where they are");
}

static void test_light()
{
    std::cout<<"a cable on pebbles that are light against it"<<std::endl;
    // pebbles of 10 cm (1.4 kg) under a cable of 105 kg/m with a step of 10 ms: before, they were shaken to 500 m/s
    file("pebbles.txt", "material 1 2650 0.6 0.1\nwall_material 0.6 0.1\nshape 1 sphere 0.05\nwall 0 0 1 0 0 -10\nwall 0 1 0 0 -0.6 0\nwall 0 -1 0 0 0.6 0\nwall 1 0 0 0 0 0\nwall -1 0 0 4 0 0\n"
         "block 1 1 37 10 2 0.06 -0.54 -9.945 0.105 0.105 0.1\n");
    coral_case c;
    c.read_string("gravity 0 0 -9.80665\nrho 1025\ntime dt 0.01 end 1\nwaves depth 10\npoint e 0 0 -9.6\npoint f 4 0 -9.6\nrocks r file " + dir + "/pebbles.txt\n"
                  "mooring q dynamic a e b f no_seabed L 4.02 nseg 16 d 0.3 mass 105 EA 1e7 BA -0.3 EI 3e4 Cdn 1.2 Cdt 0.02 kb 1e6 cb 3e4 mu 0.35\n", ".");
    timeint ti(c.run.ti);
    ti.initialize(c.m, 0.0);
    const rock_bed *r = load_of<rock_bed>(c);
    double vm = 0.0;
    for(int i=0; i<300; ++i)
    {
        ti.step(c.m, 0.01*i, 0.01);
        vm = std::max(vm, r->dem().max_velocity());
    }
    const double z = load_of<mooring_system>(c)->line_nodes(0)[8](2);
    check(vm < 3.0 && z > -9.9 && z < -9.6, fmt("no pebble faster than %.1f m/s in 3 s, the cable stays on them (axis at %.2f m)", vm, z));
}

static void test_release()
{
    std::cout<<"rocks dropped at the same place"<<std::endl;
    file("same.txt", "material 1 2650 0.6 0.1\nwall_material 0.6 0.1\nshape 1 box 0.4 0.4 0.4\nwall 0 0 1 0 0 -50\nrelease 0.1\nparticle 1 1 0 0 -48\nparticle 1 1 0.1 0 -48\nparticle 1 1 0 0.1 -48.1\n");
    coral_case c;
    c.read_string("gravity 0 0 -9.80665\nrho 1025\ntime dt 0.005 end 1\nwaves depth 50\nrocks r file " + dir + "/same.txt\n", ".");
    timeint ti(c.run.ti);
    ti.initialize(c.m, 0.0);
    const rock_bed *r = load_of<rock_bed>(c);
    double t[3] = {0, 0, 0}, pen = 0.0;
    for(int i=0; i<800; ++i)
    {
        ti.step(c.m, 0.005*i, 0.005);
        for(int k=0; k<3; ++k) if(t[k]==0.0 && r->dem().bodies[k].active) t[k] = 0.005*(i + 1);
        pen = std::max(pen, r->dem().maxpen);
    }
    check(t[0] > 0.0 && t[1] > t[0] + 0.1 && t[2] > t[1] + 0.1 && pen < 0.006, fmt("the next one waits until the place is free: %.2f, %.2f, %.2f s; overlap up to %.1f mm", t[0], t[1], t[2], 1e3*pen));
}

static void test_fluid()
{
    std::cout<<"rocks in a resolved fluid and in the water surface"<<std::endl;
    file("fl.txt", "material 1 2650 0.6 0\nwall_material 0.6 0\nshape 1 sphere 0.2\nwall 0 0 1 0 0 -2\nfixed 1 1 3 0 -1.8\nparticle 1 1 0 0 -1.8\nparticle 1 1 1 0 0\nparticle 1 1 2 0 0.5\n");
    model m;
    m.gravity = Vec3(0, 0, -g);
    auto w = std::make_shared<sampled_kinematics>();
    auto u = std::make_unique<rock_bed>("r", dir + "/fl.txt", rock_props(), Vec3(0, 0, -g));
    rock_bed *r = u.get();
    r->set_water(w);
    m.add_load(std::move(u));
    std::vector<Vec3> pts;
    w->collect(m, pts, 0.0);
    // (the point of a rock of the bed is its top, known from the first look at the bed)
    r->initialize(m, 0.0);
    for(int k=0; k<3; ++k)
    {
        w->collect(m, pts, 0.01*k);
        w->add_sample(0.01*k, {Vec3(1.5 + 0.02*k, 0, 0), Vec3(9, 0, 0), Vec3(9, 0, 0)}, {0.0, 0.0, 0.0}, {1, 1, 1});
    }
    const size_t n = pts.size();
    const Vec3 p = pts.empty() ? Vec3(Vec3::Zero()) : pts[0];
    r->initialize(m, 0.02);
    r->commit(m, 0.02, 0.005);
    check(n == 3 && (p - Vec3(0, 0, -1.6)).norm() < 5.0e-3 && std::fabs(r->water(1)(0) - 1.54) < 1.0e-9,
          fmt("the fluid is sampled at the top of every rock that can move (%.0f), a rock feels its velocity (%.2f m/s)", double(n), r->water(1)(0)));
    check(r->submerged(1)==1.0 && std::fabs(r->submerged(2) - 0.5) < 1.0e-12 && r->submerged(3)==0.0, "a rock in the surface is half in the water, one above it not at all");
    const double v = r->dem().bodies[3].v(2);
    check(std::fabs(v + g*0.005) < 1.0e-9, fmt("in the air it falls with g (%.4f m/s after 5 ms)", v));
}

static void test_output()
{
    std::cout<<"the file of the positions"<<std::endl;
    const std::string b = "rocks r file " + dir + "/heap.txt current 0.5 0.8 0 output " + dir;
    auto text = [&](const std::string &f) {return "gravity 0 0 -9.80665\nrho 1025\ntime dt 0.005 end 1\nwaves depth 50.6\n" + b + "/" + f + " 0.02\n";};
    auto bytes = [&](const std::string &f) {std::ifstream i(dir + "/" + f, std::ios::binary); return std::string(std::istreambuf_iterator<char>(i), {});};
    coral_case A, B, C;
    A.read_string(text("a.bin"), ".");
    B.read_string(text("b.bin"), ".");
    C.read_string(text("b.bin"), ".");
    timeint ta(A.run.ti), tb(B.run.ti), tc(C.run.ti);
    ta.initialize(A.m, 0.0);
    tb.initialize(B.m, 0.0);
    tc.initialize(C.m, 0.0);
    std::vector<double> v;
    for(int i=0; i<200; ++i)
    {
        ta.step(A.m, 0.005*i, 0.005);
        // the run that stops at 130, its checkpoint is from 100
        if(i < 130) tb.step(B.m, 0.005*i, 0.005);
        if(i == 99) load_of<rock_bed>(B)->save_state(v);
    }
    size_t k = 0;
    const bool ok = load_of<rock_bed>(C)->load_state(v, k);
    for(int i=100; i<200; ++i) tc.step(C.m, 0.005*i, 0.005);
    const std::string a = bytes("a.bin"), c = bytes("b.bin");
    check(ok && a == c && a.size() == 51*(8 + 28*52), fmt("a restart goes on in the file as if the run had not stopped (%.0f outputs of 52 rocks)", a.size()/(8.0 + 28*52)));
}

static void test_threads()
{
    std::cout<<"several threads"<<std::endl;
    file("pile.txt", "material 1 2650 0.6 0.1\nwall_material 0.6 0.1\nshape 1 box 0.3 0.25 0.2\nwall 0 0 1 0 0 -50\nwall 1 0 0 0 0 0\nwall -1 0 0 2.6 0 0\nwall 0 1 0 0 0 0\nwall 0 -1 0 0 2.6 0\n"
         "block 1 1 6 6 6 0.25 0.25 -49.8 0.42 0.42 0.4 1 3\n");
    std::vector<double> v[2];
    int nc = 0;
    for(int k=0; k<2; ++k)
    {
        set_threads(k ? 3 : 1);
        coral_case c;
        c.read_string("gravity 0 0 -9.80665\nrho 1025\ntime dt 0.005 end 1\nwaves depth 50\nrocks r file " + dir + "/pile.txt current 1 0 0\n", ".");
        timeint ti(c.run.ti);
        ti.initialize(c.m, 0.0);
        for(int i=0; i<200; ++i) ti.step(c.m, 0.005*i, 0.005);
        load_of<rock_bed>(c)->save_state(v[k]);
        nc = load_of<rock_bed>(c)->dem().ncontacts;
    }
    set_threads(1);
    bool same = v[0].size() == v[1].size();
    for(size_t i=0; same && i<v[0].size(); ++i) same = v[0][i] == v[1][i];
    check(same && nc > 500, fmt("216 rocks with %.0f contacts: the same bits with 1 and 3 threads", nc));
}

static void test_points()
{
    std::cout<<"clump weights and anchors on rocks"<<std::endl;
    // the point on its own but for a slack light line; the clump: 200 kg, 0.03 m3
    const std::string line = " no_seabed L 12 nseg 6 d 0.02 mass 0.4 EA 1e5 BA -0.5 kb 1e6 cb 1e4 mu 0.5 no_static outputs s\n";
    const double W = (200.0 - 0.03*rho)*g;
    auto run = [&](const std::string &rocks, const std::string &point, int n, const std::function<void(coral_case&, int)> &f)
    {
        coral_case c;
        c.read_string("gravity 0 0 -9.80665\nrho 1025\ntime dt 0.005 end 1\nwaves depth 50\n" + rocks + point + "mooring q dynamic a k b ground 0 0 -40" + line, ".");
        timeint ti(c.run.ti);
        ti.initialize(c.m, 0.0);
        for(int i=0; i<n; ++i) {ti.step(c.m, 0.005*i, 0.005); f(c, i);}
    };
    // on a slab: the sphere of the contact radius on its top, less the depth of the penalty
    const std::string slab = "rocks r file " + file("ps.txt", "material 1 2650 0.6 0\nshape 1 box 14 6 1\nfixed 1 1 5 0 -49.5\n") + "\n";
    double z = 0.0, x = 0.0;
    run(slab, "point k 2 0 -48.0 mass 200 volume 0.03 radius 0.2 kb 1e6 cb 3e4 mu 0.5 no_seabed\n", 2000, [&](coral_case &c, int i)
    {
        if(i==1999) {const Vec3 q = load_of<mooring_system>(c)->point_position(0); z = q(2); x = q(0);}
    });
    const double dz = W/(1.0e6*M_PI*0.04);
    check(std::fabs(z - (-48.8 - dz)) < 3.0e-3 && std::fabs(x - 2.0) < 0.1, fmt("a clump weight dropped on a slab rests on it, at %.4f m (%.4f)", z, -48.8 - dz));
    // on a free rock: the floor carries both
    double N = 0.0, Wr = 0.0;
    const std::string one = "rocks r file " + file("po.txt", "material 1 2650 0.6 0\nwall_material 0.6 0\nshape 1 box 1 1 0.5\nwall 0 0 1 0 0 -50\nparticle 1 1 2 0 -49.75\n") + " Cd 0 Cl 0 Ca 0\n";
    run(one, "point k 2 0 -48.9 mass 200 volume 0.03 radius 0.2 kb 1e6 cb 3e4 mu 0.5 no_seabed\n", 2400, [&](coral_case &c, int i)
    {
        const rock_bed *r = load_of<rock_bed>(c);
        if(i>=2200) for(const dem_contact &k : r->dem().contacts) if(k.b < 0) N += k.P(0)/0.005/200.0;
        Wr = (2650.0 - rho)*0.5*g;
    });
    check(std::fabs((N - Wr)/W - 1.0) < 0.03, fmt("on a free rock: the floor carries %.0f N, the rock alone %.0f N, the clump weight %.0f N", N, Wr, W));
    // the same dropped beside the rock and pulled against it by its line: the rock moves away
    double x0 = 0.0, x1 = 0.0, gap = 1.0e30;
    {
        coral_case c;
        file("pp.txt", "material 1 2650 0.3 0\nwall_material 0.3 0\nshape 1 box 0.4 0.8 0.5\nwall 0 0 1 0 0 -50\nparticle 1 1 3 0 -49.75\n");
        c.read_string("gravity 0 0 -9.80665\nrho 1025\ntime dt 0.005 end 1\nwaves depth 50\nrocks r file " + dir + "/pp.txt Cd 0 Cl 0 Ca 0\n"
                      "point k 2 0 -49.8 mass 200 volume 0.03 radius 0.2 kb 1e6 cb 3e4 mu 0.1 seabed -50\n"
                      "mooring q dynamic a k b ground 12 0 -49.8 no_seabed L 9 nseg 6 d 0.02 mass 0.4 EA 2e4 BA -0.5 kb 1e6 cb 1e4 no_static outputs s\n", ".");
        timeint ti(c.run.ti);
        ti.initialize(c.m, 0.0);
        const rock_bed *r = load_of<rock_bed>(c);
        const mooring_system *s = load_of<mooring_system>(c);
        x0 = r->dem().bodies[0].x(0);
        for(int i=0; i<800; ++i)
        {
            ti.step(c.m, 0.005*i, 0.005);
            const dem_body &B = r->dem().bodies[0];
            const Vec3 d = B.R.transpose()*(s->point_position(0) - B.x);
            gap = std::min(gap, std::max({std::fabs(d(0)) - 0.2, std::fabs(d(1)) - 0.4, std::fabs(d(2)) - 0.25}) - 0.2);
        }
        x1 = r->dem().bodies[0].x(0);
    }
    check(x1 - x0 > 0.2 && gap > -0.06, fmt("an anchor dragged by its line pushes a rock over the floor (%.2f m), at most %.4f m into it", x1 - x0, -gap));
}

// the stones of REEF3D::DEM as the lines see them, given here by hand (the link does it with REEF3D::CFD and NHFLOW)
static void test_stones()
{
    std::cout<<"the stones of the fluid (rocks <name> fluid)"<<std::endl;
    std::vector<dem_shape> shapes(1);
    shapes[0].build_box(6.0, 3.0, 0.6);
    auto stone = [](const Vec3 &x, const Vec3 &v, bool fixed)
    {
        dem_body B;
        B.id = 7; B.shape = 0; B.x = x; B.v = v; B.fixed = fixed;
        return std::vector<dem_body>{B};
    };
    coral_case c;
    c.read_string(head + "rocks r fluid\n" + cable("mu 0.6"), ".");
    fluid_rocks *r = load_of<fluid_rocks>(c);
    const mooring_system *s = load_of<mooring_system>(c);
    bool refused = false;
    try {coral_case q; q.read_string(head + "rocks r fluid\n" + cable("mu 0.6"), "."); timeint t(q.run.ti); t.initialize(q.m, 0.0);}
    catch(const std::exception&) {refused = true;}
    check(refused && r != nullptr, "without REEF3D's stones it is refused");
    r->set_shapes(&shapes);
    r->set_bodies(stone(Vec3(5, 0, -50.4), Vec3::Zero(), false), 0.0);
    timeint ti(c.run.ti);
    ti.initialize(c.m, 0.0);
    std::vector<fluid_rocks::line_force> f;
    Vec3 F = Vec3::Zero(), T = Vec3::Zero();
    int id = -1;
    // fluid steps of 0.02 s, four of CORAL each; the stone does not move
    for(int i=0; i<1000; ++i)
    {
        r->set_bodies(stone(Vec3(5, 0, -50.4), Vec3::Zero(), false), 0.02*i);
        for(int k=0; k<4; ++k) ti.step(c.m, 0.02*i + 0.005*k, 0.005);
        r->loads(f);
        if(i >= 900 && f.size()==1) {F += f[0].F/100.0; T += f[0].T/100.0; id = f[0].id;}
    }
    check(id==7 && std::fabs(-F(2)/(10.0*w) - 1.0) < 2.0e-3 && std::fabs(T(1)) < 0.02*10.0*w && std::fabs(F(0)) < 0.01*10.0*w,
          fmt("the cable over one stone: the DEM gets %.1f N on it, the cable weighs %.1f N", -F(2), 10.0*w));
    // carried by a moving stone: the friction takes the cable along; between two fluid steps the stone goes on
    double y0 = s->line_nodes(0)[10](1), y = 0.0;
    std::vector<double> state;
    std::vector<Vec3> at;
    for(int pass=0; pass<2; ++pass)
    {
        size_t k0 = 0;
        if(pass) {if(!c.m.load_list.empty()) {fluid_rocks *q = r; if(!q->load_state(state, k0) || k0 != state.size()) k0 = 0;}}
        if(!pass)
            for(int i=0; i<400; ++i)
            {
                r->set_bodies(stone(Vec3(5, 0.1*0.02*i, -50.4), Vec3(0, 0.1, 0), false), 20.0 + 0.02*i);
                for(int k=0; k<4; ++k)
                {
                    ti.step(c.m, 20.0 + 0.02*i + 0.005*k, 0.005);
                    if(i==399 && k==1) {r->save_state(state); at.push_back(Vec3(r->top(5.0, 0.0, 0.1), 0, 0)); }
                }
            }
        else
            check(k0 == state.size() && std::fabs(r->top(5.0, 0.0, 0.1) - at[0](0)) < 1.0e-14, "saved in the middle of a fluid step and read again");
    }
    y = s->line_nodes(0)[10](1) - y0;
    check(std::fabs(y/0.8 - 1.0) < 0.02, fmt("on a stone that moves at 0.1 m/s the cable goes along: %.3f m in 8 s", y));
}

static void test_input()
{
    std::cout<<"keywords"<<std::endl;
    auto err = [](const std::string &t) -> std::string
    {
        try {coral_case c; c.read_string("time dt 0.05 end 1\n" + t, ".");}
        catch(const std::exception &e) {return e.what();}
        return "";
    };
    const std::string f = file("ok.txt", "material 1 2650 0.6 0\nwall 0 0 1 0 0 -1\nshape 1 sphere 0.2\nparticle 1 1 0 0 0\n");
    check(err("rocks r file " + f + "\n").empty() && !err("rocks r file " + f + "\nrocks s file " + f + "\n").empty() && !err("rocks r file " + dir + "/none.txt\n").empty()
          && !err("rocks r file " + f + " Cd -1\n").empty(), "two rock beds, a file that is not there, a negative drag refused");
    check(err("rocks r file " + file("bad.txt", "material 1 2650 0.6 0\nshape 1 sphere 0.2\nparticle 1 1 0 x 0\n") + "\n").find("line 3") != std::string::npos
          && !err("rocks r file " + file("bad2.txt", "material 1 2650 0.6 0\nshape 1 sphere 0.2\nparticle 2 1 0 0 0\n") + "\n").empty(), "an error in the file with its line, an unknown shape refused");
    // the floor
    const std::string n = file("nofloor.txt", "material 1 2650 0.6 0\nwall_material 0.6 0\nshape 1 box 0.4 0.4 0.2\nparticle 1 1 2 0 -9\n"), l = "rocks r file " + n + "\n";
    const std::string d = file("late.txt", "material 1 2650 0.6 0\nshape 1 box 0.4 0.4 0.2\nrelease 1\nparticle 1 1 2 0 -9\n");
    check(!err(l).empty() && err("waves depth 10\n" + l).empty() && err("bathymetry plane -10 0.1 0\n" + l).empty(), "rocks without a floor refused; with the depth of the waves or a plane as seabed they have one");
    check(!err("waves depth 10\nrocks r file " + d + " frozen\n").empty(), "frozen rocks cannot be dropped");
    coral_case c;
    c.read_string("gravity 0 0 -9.80665\nrho 1025\ntime dt 0.005 end 1\nwaves depth 10\nbathymetry plane -10 0.1 0\n" + l, ".");
    timeint ti(c.run.ti);
    ti.initialize(c.m, 0.0);
    for(int i=0; i<600; ++i) ti.step(c.m, 0.005*i, 0.005);
    const dem_body &b = load_of<rock_bed>(c)->dem().bodies[0];
    const double h = (b.x(2) + 10.0 - 0.1*b.x(0))/std::sqrt(1.01);
    check(std::fabs(h - 0.1) < 1.0e-4 && b.v.norm() < 1.0e-4, fmt("a box comes to rest on the slope, %.4f m over it", h));
}

int main()
{
    dir = (std::filesystem::temp_directory_path()/("coral_rock_test_" + std::to_string((long)std::hash<std::string>()(std::filesystem::current_path().string())))).string();
    std::filesystem::create_directories(dir);
    test_top();
    test_bed();
    test_weight();
    test_push();
    test_carried();
    test_water();
    test_drop();
    test_restart();
    test_output();
    test_light();
    test_release();
    test_fluid();
    test_points();
    test_stones();
    test_threads();
    test_input();
    std::filesystem::remove_all(dir);
    std::cout<<(nfail ? std::to_string(nfail) + " failed" : std::string("all passed"))<<std::endl;
    return nfail ? 1 : 0;
}
