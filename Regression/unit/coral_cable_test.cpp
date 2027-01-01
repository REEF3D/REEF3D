// Standalone tests of the cables among REEF3D::CORAL's dynamic mooring lines (src/coral/mooring): no MPI, no REEF3D.
// Build and run: coral_tests.sh, or
//         g++ -O2 -std=c++20 -I../../ThirdParty/eigen-5.0.0 -DEIGEN_MPL2_ONLY -I../../src coral_cable_test.cpp
//         <the objects of src/coral without reef3d/ and app/> -o coral_cable_test
//
// Tests: bending through the junction of two sections (a cantilever of two sections as one of a single line, equal and
// unequal segments, a step in EI against beam theory; without the joint a hinge), a bend stiffener (tip deflection of a
// cantilever against the integral of beam theory), the curvature, a lazy-wave power cable with buoyancy modules (static
// start: the run begins at rest; the moment is continuous at the junctions), the keywords (bend_stiffener_b, MBR,
// outputs c and v, viv coupled), the shedding phases kept in runs of the time integrator, the coupled cross-flow and
// in-line vibration (lock-in, the in-line vibration at twice the frequency, the mean drag, a cable that its floater carries
// along, restart), fatigue from tension and
// curvature (a cantilever in a current that turns: the damage of N equal cycles in closed form, the place around the
// cross-section, tension alone, restart, the table and the sum over sea states, the keywords), single armour wires that slide
// in the cable (closed forms: an even bend, a short one, a wire that sticks or has no friction, the pressure of the layers; in
// the fatigue, restart, the keywords), stick and slip of the armour (a bending bench: the
// closed form of a layer of helical wires, loops and their energy, restart, sections, a bench that turns, bending that goes
// around, the limit over the tension, its stress in the fatigue, the keywords), a tether on the junction of a cable's sections
// (a beam over a middle support with a bend stiffener on both sides of it against beam theory, the same as lines that meet
// in a point, the keywords), a cable beside a monopile (the flow around the pile against potential theory, the drag on a line
// beside it, a loose cable on the bed: when a current moves it, how fast, the path and the contact force counted, restart).
// Architect: Hans Bihs
#include"coral/core/coral_model.h"
#include"coral/core/coral_timeint.h"
#include"coral/io/coral_input.h"
#include"coral/core/coral_state.h"
#include"coral/io/coral_cable_fatigue.h"
#include"coral/io/coral_output.h"
#include"coral/mooring/coral_mooring.h"
#include"coral/post/coral_fatigue.h"
#include<algorithm>
#include<cmath>
#include<cstdio>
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
static std::string fmt(const char *f, double a, double b=0.0, double c=0.0, double d=0.0)
{
    char s[256];
    std::snprintf(s, sizeof(s), f, a, b, c, d);
    return s;
}

static mooring_props beam(double L, double EI)
{
    mooring_props q;
    q.L = L; q.d = 0.05; q.mass = 10.0; q.EA = 1.0e9; q.rho = 0.0; q.Cdn = q.Cdt = 0.0; q.EI = EI;
    return q;
}

// a 10 m cantilever in air, 10 kg/m, of two sections (L1, n1, EI1; the rest, n2, EI2): tip deflection, curvatures
struct cantilever {bool ok; double tip; std::vector<double> c1, c2;};
static cantilever two_sections(double L1, int n1, int n2, double EI1, double EI2, bool joint)
{
    model m;
    mooring_system s(m);
    const int tip = s.add_point("tip", Vec3(10.0, 0.0, 0.0), mooring_point_props());
    const int mid = s.add_point("mid", Vec3(L1, 0.0, 0.0), mooring_point_props());
    mooring_end a, b, c;
    b.point = mid;
    c.point = tip;
    s.add_line(m, "one", a, b, beam(L1, EI1), n1);
    s.add_line(m, "two", b, c, beam(10.0 - L1, EI2), n2);
    s.set_clamp(0, 0, m, Vec3::UnitX());
    if(joint)
        s.set_bend_joint(0, 1, 1, 0);
    const bool ok = s.equilibrium(m, 0.0);
    return cantilever{ok, -s.point_position(tip)(2), s.line_curvature(0), s.line_curvature(1)};
}

static void test_joint()
{
    std::cout<<"bending through the junction of two sections"<<std::endl;
    const double EI = 1.0e6, w = 10.0*9.81, dex = w*1.0e4/(8.0*EI);
    double one;
    {
        model m;
        mooring_system s(m);
        const int tip = s.add_point("tip", Vec3(10.0, 0.0, 0.0), mooring_point_props());
        mooring_end a, b;
        b.point = tip;
        s.add_line(m, "one", a, b, beam(10.0, EI), 20);
        s.set_clamp(0, 0, m, Vec3::UnitX());
        s.equilibrium(m, 0.0);
        one = -s.point_position(tip)(2);
    }
    const cantilever A = two_sections(5.0, 10, 10, EI, EI, true), B = two_sections(3.0, 12, 14, EI, EI, true);
    check(A.ok && std::fabs(A.tip - one) < 1.0e-7*one, fmt("two sections as one line: tip %.8f m, %.8f m", A.tip, one));
    check(B.ok && std::fabs(B.tip - dex) < 0.004*dex, fmt("unequal segments: tip %.6f m, w L^4/(8 EI) %.6f m", B.tip, dex));
    // EI2 = EI/4 beyond 5 m: tip = int w x^3 / (2 EI) dx, x from the tip
    const cantilever C = two_sections(5.0, 40, 10, EI, 0.25*EI, true);
    const double ds = w/8.0*(625.0/(0.25*EI) + (1.0e4 - 625.0)/EI);
    check(C.ok && std::fabs(C.tip - ds) < 0.004*ds, fmt("a step in EI: tip %.6f m, beam theory %.6f m", C.tip, ds));
    check(std::fabs(4.0*C.c1.back() - C.c2.front()) < 1.0e-9 && std::fabs(C.c1.back() - w*12.5/EI) < 0.002*w*12.5/EI
          && std::fabs(C.c1.front() - w*50.0/EI) < 0.001*w*50.0/EI,
          fmt("curvatures: clamp %.5e 1/m (%.5e), junction %.5e and %.5e 1/m", C.c1.front(), w*50.0/EI, C.c1.back(), C.c2.front()));
    const cantilever H = two_sections(5.0, 10, 10, EI, EI, false);
    check(H.tip > 1.0, fmt("without the joint a hinge: the outer section hangs down (tip %.2f m)", H.tip));
}

static void test_stiffener()
{
    std::cout<<"bend stiffener"<<std::endl;
    // the cantilever of EI 2e5 with a cone of 3 m, D 0.30 to 0.08 m, E 5e9 Pa: tip = int M(s) (L - s) / EI(s) ds
    const double L = 10.0, EI = 2.0e5, w = 10.0*9.81;
    bend_stiffener b;
    b.L = 3.0; b.D0 = 0.30; b.D1 = 0.08; b.E = 5.0e9;
    double dex = 0.0;
    const int n = 20000;
    for(int i=0; i<n; ++i)
    {
        const double s = (i + 0.5)*L/n, D = b.D0 + (b.D1 - b.D0)*s/b.L;
        const double e = s < b.L ? EI + b.E*M_PI/64.0*(std::pow(D, 4) - std::pow(0.05, 4)) : EI;
        dex += 0.5*w*std::pow(L - s, 3)/e*L/n;
    }
    double d[2];
    for(int k=0; k<2; ++k)
    {
        model m;
        mooring_system s(m);
        const int tip = s.add_point("tip", Vec3(L, 0.0, 0.0), mooring_point_props());
        mooring_end a, c;
        c.point = tip;
        s.add_line(m, "one", a, c, beam(L, EI), 40);
        bool refused = false;
        try {s.set_bend_stiffener(0, 0, b);}
        catch(const std::exception&) {refused = true;}
        if(k==0)
            check(refused, "a bend stiffener at a pinned end is refused");
        s.set_clamp(0, 0, m, Vec3::UnitX());
        if(k==1)
            s.set_bend_stiffener(0, 0, b);
        const bool ok = s.equilibrium(m, 0.0);
        d[k] = ok ? -s.point_position(tip)(2) : -1.0;
    }
    check(std::fabs(d[1] - dex) < 0.01*dex && d[0] > 1.5*d[1],
          fmt("tip of the cantilever %.5f m, beam theory %.5f m (without the stiffener %.3f m)", d[1], dex, d[0]));
}

// a lazy-wave power cable (d 0.2 m, 60 kg/m, EI 20 kN m^2) of a floater in 200 m of water in a current
static const char *lazy_wave =
    "time dt 0.02 end 1\n"
    "rho 1025\n"
    "body plat mass 1.0e7 cog 0 0 -10\n"
    "joint fix fixed ground plat point 0 0 -10\n"
    "line_type cable d 0.20 mass 60 EA 5.0e7 EI 2.0e4 MBR 3.0 BA -0.2 Cdn 1.2 Cdt 0.02 Can 1.0\n"
    "line_type buoys d 0.36 mass 85 EA 5.0e7 EI 2.0e4 MBR 3.0 BA -0.2 Cdn 1.2 Cdt 0.1 Can 1.0\n"
    "mooring umb dynamic a ground 230 0 -200 b plat 30 0 -14 section cable 130 26 section buoys 70 28 section cable 126 42 "
    "section cable 14 28 clamp_b 0.2 0 -1 bend_stiffener_b 5 0.7 0.24 8.0e7 current 0.5 0 0 outputs pc\n";

static void test_lazy_wave()
{
    std::cout<<"lazy-wave power cable"<<std::endl;
    coral_case c;
    c.read_string(lazy_wave, ".");
    const mooring_system *s = nullptr;
    for(const auto &l : c.m.load_list)
        if(const auto *q = dynamic_cast<const mooring_system*>(l.get()))
            s = q;
    check(s && s->nlines()==4 && s->npoints()==3, "four sections, three junctions");
    if(!s)
        return;
    timeint ti(c.run.ti);
    ti.initialize(c.m, 0.0);
    const std::vector<Vec3> x0 = s->line_nodes(1);
    const double T0 = s->line_tension(3, 27);
    for(int i=0; i<50; ++i)
        ti.step(c.m, 0.02*i, 0.02);
    double dx = 0.0;
    const std::vector<Vec3> x1 = s->line_nodes(1);
    for(size_t i=0; i<x0.size(); ++i)
        dx = std::max(dx, (x1[i] - x0[i]).norm());
    check(dx < 1.0e-4, fmt("the static start holds: the buoyancy section moves %.1e m in 1 s", dx));
    // the wave: the sag above the seabed, the hog of the buoyancy modules above it
    double hog = -1.0e9, sag = 1.0e9;
    for(const Vec3 &x : x1) hog = std::max(hog, x(2));
    for(const Vec3 &x : s->line_nodes(2)) sag = std::min(sag, x(2));
    check(hog > sag + 1.0 && sag > -195.0, fmt("lazy wave: hog at %.1f m, sag at %.1f m, top tension %.1f kN", hog, sag, T0/1.0e3));
    const std::vector<double> c0 = s->line_curvature(0), c1 = s->line_curvature(1), c2 = s->line_curvature(2);
    check(c0.back() > 0.0 && std::fabs(c0.back() - c1.front()) < 1.0e-12 && std::fabs(c1.back() - c2.front()) < 1.0e-12,
          fmt("the bending goes on through the junctions: curvature %.4f, %.4f | %.4f, %.4f 1/m", c0[c0.size()-2], c0.back(), c1.front(), c1[1]));
    std::vector<std::string> ch;
    std::vector<double> v;
    s->channel_names(ch);
    s->channel_values(c.m, 1.0, v);
    const size_t im = std::find(ch.begin(), ch.end(), "umb.2_MBR") - ch.begin(), ic = std::find(ch.begin(), ch.end(), "umb.2_cmax") - ch.begin();
    check(ch.size()==v.size() && ic < v.size() && im < v.size() && v[im]==3.0*v[ic] && v[ic]==*std::max_element(c1.begin(), c1.end()),
          fmt("channels: largest curvature %.4f 1/m, times MBR %.3f", v[ic], v[im]));
}

// the same cable with its buoyancy as 35 modules of 1 m every 2 m (72 sections): the static start finds the shape of the smooth
// buoyancy section (each module on its own limited the steps of the solver: part of the cable stayed on the seabed)
static void test_modules()
{
    std::cout<<"lazy-wave power cable with separate buoyancy modules"<<std::endl;
    std::string t = lazy_wave, sec;
    const std::string smooth = "section buoys 70 28 ", type = "line_type buoys d 0.36 mass 85";
    // per module of 1 m and 1 m of bare cable the volume and the mass of 2 m of the smooth section
    t.replace(t.find(type), type.size(), fmt("line_type buoys d %.6f mass 110", std::sqrt(2.0*0.36*0.36 - 0.2*0.2)));
    for(int i=0; i<35; ++i) sec += "section buoys 1 2 section cable 1 2 ";
    t.replace(t.find(smooth), smooth.size(), sec);
    coral_case c, d;
    c.read_string(t, ".");
    d.read_string(lazy_wave, ".");
    std::ostringstream msg;
    const mooring_system *s = nullptr, *q = nullptr;
    for(const auto &l : c.m.load_list) if(auto *p = dynamic_cast<mooring_system*>(l.get())) {s = p; p->set_messages(&msg);}
    for(const auto &l : d.m.load_list) if(const auto *p = dynamic_cast<const mooring_system*>(l.get())) q = p;
    timeint tc(c.run.ti), td(d.run.ti);
    tc.initialize(c.m, 0.0);
    td.initialize(d.m, 0.0);
    const Vec3 a = s->line_nodes(0).back() - q->line_nodes(0).back(), b = s->line_nodes(s->nlines()-2).front() - q->line_nodes(2).front();
    const double hs = s->line_nodes(1 + 34).front()(2), hq = q->line_nodes(1).at(14)(2);
    check(s->nlines()==73 && msg.str().empty() && a.norm() < 2.5 && b.norm() < 2.5 && std::fabs(hs - hq) < 1.5,
          fmt("73 sections: the ends of the buoyancy %.2f and %.2f m, its middle %.2f m from those of the smooth section, no warning", a.norm(), b.norm(), std::fabs(hs - hq)));
}

static void test_input()
{
    std::cout<<"input"<<std::endl;
    auto err = [](const std::string &line) -> std::string
    {
        try
        {
            coral_case c;
            c.read_string("time dt 0.05 end 1\nbody b mass 1e6 inertia 1e6 1e6 1e6 cog 0 0 0\n" + line + "\n", ".");
        }
        catch(const std::exception &e) {return e.what();}
        return "";
    };
    const std::string l = "mooring q dynamic a ground 50 0 -40 b b 0 0 0 L 70 d 0.1 mass 20 EA 1e7 ";
    check(err(l + "EI 1e3 clamp_b 0 0 -1 bend_stiffener_b 2 0.3 0.12 1e8 MBR 2 outputs ptcv viv coupled Cl_il 0.5").empty(),
          "bend_stiffener_b, MBR, outputs ptcv, viv coupled Cl_il");
    check(err(l + "EI 1e3 bend_stiffener_b 2 0.3 0.12 1e8").find("clamped") != std::string::npos, "bend stiffener at an end without clamp_b refused");
    check(err(l + "clamp_b bend_stiffener_b 2 0.3 0.12 1e8").find("EI") != std::string::npos, "bend stiffener without EI refused");
    {
        coral_case c;
        c.read_string(std::string(lazy_wave) + "\nmooring two dynamic a ground 260 50 -200 b plat 30 50 -14 section cable 200 20 section buoys 150 15 viv coupled MBR 5\n");
        bool ok = false;
        for(const auto &q : c.m.load_list)
            if(auto *s = dynamic_cast<mooring_system*>(q.get()))
                if(s->line_name(0) == "two.1")
                    ok = s->nlines()==2 && s->line_props(0).viv_coupled && s->line_props(1).viv_coupled && s->line_props(0).MBR == 5.0
                         && s->line_props(0).d != s->line_props(1).d;
        check(ok, "properties on a line of sections (viv coupled, MBR) go over those of the types in all its sections");
    }
    check(!err(l + "viv oscillator").empty() && !err(l + "Cl 0.7 Cl_il 0.5").empty() && !err(l + "outputs x").empty(), "unknown viv, Cl_il without it, unknown output refused");
}

// a taut string of 10 m (tension 10 kN, 10 kg/m, d 0.05 m, first frequency 1.44 Hz in water) across a current of 0.4 m/s
// along y. how 0: commit() alone; 1: the loads evaluated before, as the time integrator does; 2: 1 and a restart at 10 s
struct vib {double A, B, f, fx, ym; Vec3 r;};
static vib string_run(bool coupled, double Cl, int how, double U=0.4)
{
    auto build = [&](model &m, std::unique_ptr<mooring_system> &s)
    {
        m.gravity = Vec3::Zero();
        rigid_body bd;
        bd.mass = 1.0;
        bd.inertia = Mat3::Identity();
        const int ib = m.add_body(bd);
        m.bodies[ib].x = Vec3(10.0, 0.0, -20.0);
        s = std::make_unique<mooring_system>(m, nullptr, Vec3(0.0, U, 0.0));
        mooring_props q;
        q.d = 0.05; q.mass = 10.0; q.EA = 1.0e7; q.Cdn = 1.2; q.Cdt = 0.0; q.Can = 1.0;
        if(coupled)
            q.set_viv_coupled();
        else
            q.Cl = Cl;
        q.L = 10.0/(1.0 + 1.0e4/q.EA);
        mooring_end a, b;
        a.p = Vec3(0.0, 0.0, -20.0);
        b.body = ib; b.p = Vec3(10.0, 0.0, -20.0);
        s->add_line(m, "string", a, b, q, 10);
        s->initialize(m, 0.0);
    };
    auto m = std::make_unique<model>();
    std::unique_ptr<mooring_system> s;
    build(*m, s);
    const double h = 0.01;
    const int n = 4000, n0 = 2000;
    std::vector<double> z, y;
    for(int i=1; i<=n; ++i)
    {
        if(how)
        {
            VecX f = VecX::Zero(m->ndof());
            s->eval(*m, i*h, f);
        }
        s->commit(*m, i*h, h);
        if(i==1000 && how==2)
        {
            std::vector<double> st;
            s->save_state(st);
            auto m2 = std::make_unique<model>();
            std::unique_ptr<mooring_system> s2;
            build(*m2, s2);
            size_t k = 0;
            s2->load_state(st, k);
            m = std::move(m2);
            s = std::move(s2);
        }
        z.push_back(s->line_nodes(0)[5](2) + 20.0);
        y.push_back(s->line_nodes(0)[5](1));
    }
    auto stat = [&](const std::vector<double> &x, double &mean, double &A, double &f)
    {
        mean = A = f = 0.0;
        for(int i=n0; i<n; ++i) mean += x[i]/(n - n0);
        for(int i=n0; i<n; ++i) A += (x[i] - mean)*(x[i] - mean)/(n - n0);
        A = std::sqrt(2.0*A)/0.05;
        double pb = -1.0;
        for(double g=0.5; g<6.0; g+=0.002)
        {
            double c = 0.0, sn = 0.0;
            for(int i=n0; i<n; ++i) {c += (x[i] - mean)*std::cos(2.0*M_PI*g*i*h); sn += (x[i] - mean)*std::sin(2.0*M_PI*g*i*h);}
            if(c*c + sn*sn > pb) {pb = c*c + sn*sn; f = g;}
        }
    };
    vib v;
    double zm;
    stat(z, zm, v.A, v.f);
    stat(y, v.ym, v.B, v.fx);
    v.ym /= 0.05;
    v.r = s->line_nodes(0)[3];
    return v;
}

static void test_phases()
{
    std::cout<<"the shedding phases in runs of the time integrator"<<std::endl;
    const vib a = string_run(false, 0.7, 0), b = string_run(false, 0.7, 1);
    check(a.A > 0.3 && a.r==b.r, fmt("cross-flow model: the loads evaluated before each step or not, the same vibration (%.3f D, %.3f D)", a.A, b.A));
}

static void test_coupled()
{
    std::cout<<"coupled cross-flow and in-line vibration"<<std::endl;
    const vib a = string_run(true, 0.0, 1), r = string_run(true, 0.0, 2), n = string_run(false, 0.0, 1), o = string_run(true, 0.0, 1, 0.9);
    check(a.A > 0.6 && a.A < 1.0 && std::fabs(a.f - 1.44) < 0.1*1.44, fmt("lock-in: %.2f D across the flow at %.3f Hz (string 1.44 Hz)", a.A, a.f));
    check(a.B > 0.02 && a.B < 0.35 && std::fabs(a.fx - 2.0*a.f) < 0.01, fmt("in line: %.2f D at %.3f Hz, twice the cross-flow frequency", a.B, a.fx));
    // the added mass of the vibration from its frequency: VIVANA's curve has about 2 there (0.5 D), 1 at rest
    const double ma = 1000.0*0.25*M_PI*0.05*0.05, Ca = ((10.0 + ma)*std::pow(1.44/a.f, 2.0) - 10.0)/ma;
    check(Ca > 1.3 && Ca < 2.2, fmt("added mass coefficient of the vibrating string %.2f", Ca));
    // the mean deflection against that of the string at rest: 1 + 1.043 (2 Yrms/d)^0.65 = 2.3 at 0.97 D, over the length
    // with the sine of the mode 2.1
    check(a.ym/n.ym > 1.7 && a.ym/n.ym < 2.4, fmt("mean drag: deflection %.3f D, %.2f times that without vibration", a.ym, a.ym/n.ym));
    check(o.A < 0.25*a.A, fmt("beyond the synchronization (U 0.9 m/s): %.3f D", o.A));
    // a taut cable carried to and fro across a very weak current by its floater (0.2 m, 8 s): not a vibration, though its
    // velocity over the slow shedding is that of one of many diameters
    {
        coral_case c;
        c.read_string("rho 1000\nwaves depth 50\ntime dt 0.02 end 24\nbody car mass 1e4 cog 0 0 -5 inertia 1e4 1e4 1e4\n"
                      "joint j prismatic ground car point 0 0 -5 axis 0 1 0\ndrive dy joint j sine 0.2 8 ramp 4 k 1e9 c 1e7\n"
                      "line_type cable d 0.1 mass 15 EA 1e7 EI 1e3 BA -0.5 Cdn 1.2 Can 1.0\n"
                      "mooring up dynamic a car 0 0 -30 b car 0 0 -5 type cable L 24.99 nseg 20 current 0.03 0 0 no_seabed viv coupled outputs v\n");
        timeint ti(c.run.ti);
        ti.initialize(c.m, 0.0);
        std::vector<std::string> ch;
        std::vector<double> x;
        const mooring_system *s = nullptr;
        for(const auto &l : c.m.load_list)
            if(auto *q = dynamic_cast<const mooring_system*>(l.get())) s = q;
        s->channel_names(ch);
        const size_t iy = std::find(ch.begin(), ch.end(), "up_ay") - ch.begin(), ix = std::find(ch.begin(), ch.end(), "up_ax") - ch.begin();
        double ay = 0.0, ax = 0.0;
        bool ok = iy < ch.size() && ix < ch.size();
        for(int i=0; i<1200 && ok; ++i)
        {
            ok = ti.step(c.m, 0.02*i, 0.02);
            x.clear();
            s->channel_values(c.m, 0.02*(i+1), x);
            if(i > 800) {ay = std::max(ay, x[iy]); ax = std::max(ax, x[ix]);}
        }
        check(ok && ay < 0.1 && ax <= 1.2, fmt("carried across a weak current by its floater: %.2f d across it, %.2f d along it at most", ay, ax));
    }
    check(r.r==a.r && r.A==a.A && r.B==a.B, fmt("restart at 10 s: the run continues bit for bit (node 3 at z %.6f m)", a.r(2)));
}

// a 10 m cantilever hanging from a fixed end in the current U: the static shapes, one after the other
struct hanging
{
    model m;
    mooring_system *s;
    static constexpr double EI = 1.0e6, U = 1.0, d = 0.1;
    hanging()
    {
        auto l = std::make_unique<mooring_system>(m);
        s = l.get();
        mooring_props q;
        q.L = 10.0; q.d = d; q.rho = 1000.0; q.mass = 1.5*q.rho*0.25*M_PI*d*d; q.EA = 1.0e8; q.Cdn = 1.0; q.Cdt = 0.0; q.EI = EI;
        mooring_end a, b;
        a.p = Vec3(0.0, 0.0, -10.0);
        b.point = s->add_point("tip", Vec3(0.0, 0.0, -20.0), mooring_point_props());
        s->add_line(m, "umb", a, b, q, 20);
        s->set_clamp(0, 0, m, -Vec3::UnitZ());
        m.add_load(std::move(l));
    }
    bool current(const Vec3 &u) {s->set_current_profile({-20.0, 0.0}, {u, u}); return s->equilibrium(m, 0.0);}
};

static void test_fatigue()
{
    std::cout<<"fatigue from tension and curvature"<<std::endl;
    cable_component cu;
    cu.lines = "umb"; cu.name = "conductor"; cu.kT = 2.0e2; cu.kC = 3.6e8;
    cu.sn.a = std::pow(10.0, 19.785); cu.sn.m = 6.238; cu.sn.ref = 1.0e6; cu.n = 16;
    const double U = hanging::U, k0 = 0.5*1000.0*hanging::d*U*U*50.0/hanging::EI;       // the curvature at the foot, w L^2/(2 EI)
    const std::string f1 = "coral_cable_fatigue_1.dat", f2 = "coral_cable_fatigue_2.dat";
    const int N = 20;
    double Dx;
    {
        // the current back and forth along x: N equal cycles
        hanging c;
        cable_fatigue f, g;
        f.open(f1, c.m, {cu}, 0.0, 600.0, 0.0);
        g.open(f1, c.m, {cu}, 0.0, 600.0, 0.0);
        bool ok = true;
        for(int i=0; i<=2*N; ++i)
        {
            ok = c.current(Vec3(i%2 ? -U : U, 0.0, 0.0)) && ok;
            f.sample(c.m, i);
            if(i < N) g.sample(c.m, i);
            if(i == N)
            {
                // from here on restarted from a checkpoint
                std::vector<double> v;
                cable_fatigue h;
                g.save_state(v);
                h.open(f1, c.m, {cu}, 0.0, 600.0, 0.0);
                size_t k = 0;
                ok = h.load_state(v, k) && k == v.size() && ok;
                g = h;
            }
            if(i >= N) g.sample(c.m, i);
        }
        const auto r = f.results(), q = g.results();
        const double R = 2.0*3.6e2*k0, D = N*std::pow(R, 6.238)/cu.sn.a;
        Dx = r[0].damage;
        check(ok && r.size() == 21 && std::fabs(r[0].damage/D - 1.0) < 0.04 && r[0].node == 0,
              fmt("a cantilever in a current back and forth: damage %.4e, closed form %.4e (%.0f cycles of %.1f MPa)", r[0].damage, D, N, R));
        check(std::fabs(r[0].theta - 90.0) < 1.0e-9 || std::fabs(r[0].theta - 270.0) < 1.0e-9, fmt("at the sides in the plane of the bending (theta %.0f deg)", r[0].theta));
        check(r[0].rate[0] < 1.0e-9*r[0].rate[4] && std::fabs(r[0].rate[4]/r[0].rate[12] - 1.0) < 1.0e-6
              && std::fabs(r[0].rate[2]/r[0].rate[4]/std::pow(std::sqrt(0.5), 6.238) - 1.0) < 1.0e-6, "the damage around the cross-section: (cos)^m of the bending");
        check(r[20].damage == 0.0 && r[10].damage < r[5].damage && r[5].damage < r[0].damage && std::fabs(r[10].s - 5.0) < 1.0e-12, "less towards the free end, none there");
        bool same = q.size() == r.size();
        for(size_t i=0; same && i<r.size(); ++i) same = q[i].damage == r[i].damage && q[i].sig_std == r[i].sig_std && q[i].T_mean == r[i].T_mean;
        check(same, "restart in the middle: the same damage bit for bit");
        f.write();
    }
    {
        // the current from x to y and back: the largest range at 45 deg, sqrt(2) times the curvature
        hanging c;
        cable_fatigue f;
        f.open(f2, c.m, {cu}, 0.0, 600.0, 0.0);
        c.current(Vec3(U, 0.0, 0.0));
        const std::vector<double> k = c.s->line_curvature(0);
        std::vector<Vec3> dir, tan;
        c.s->line_curvature(0, &dir, &tan);
        check(dir[0].dot(Vec3::UnitX()) > 0.99 && dir[10].dot(Vec3::UnitX()) > 0.99 && tan[0](2) < -0.99, "the curvature points to the side it bends to");
        for(int i=0; i<=2*N; ++i)
        {
            c.current(i%2 ? Vec3(0.0, U, 0.0) : Vec3(U, 0.0, 0.0));
            f.sample(c.m, i);
        }
        const auto r = f.results();
        const double D = N*std::pow(std::sqrt(2.0)*3.6e2*k[0], 6.238)/cu.sn.a;
        check(std::fabs(r[0].damage/D - 1.0) < 0.03, fmt("a current that turns by 90 deg: damage %.4e, closed form %.4e (theta %.0f deg)", r[0].damage, D, r[0].theta));
        // side x: tension where the cable is stretched, opposite to the side it bends to: w = t x u = x at theta 90
        check(r[0].sig_max > 0.0 && std::fmod(r[0].theta + 45.0, 90.0) < 1.0e-9, "between the two planes");
        f.write();
        const auto a = sum_cable_damage({{f1, 0.25}, {f2, 0.75}});
        double Dm = 0.0;
        const auto x = sum_cable_damage({{f1, 1.0}});
        const double year = 365.25*86400.0, T = 2.0*N;
        for(int j=0; j<16; ++j)
        {
            const double th = 2.0*M_PI*j/16.0;
            Dm = std::max(Dm, 0.25*Dx*std::pow(std::fabs(std::sin(th)), 6.238) + 0.75*r[0].rate[j]*T/year);
        }
        check(a.size() == 1 && std::fabs(a[0].life*Dm*year/T - 1.0) < 1.0e-4 && std::fabs(a[0].share[0] + a[0].share[1] - 1.0) < 1.0e-12
              && std::fabs(x[0].life*Dx*year/T - 1.0) < 1.0e-4, fmt("two sea states: life %.4g years, shares of the damage %.3f, %.3f", a[0].life, a[0].share[0], a[0].share[1]));
        std::remove(f1.c_str());
        std::remove(f2.c_str());
    }
    {
        // tension alone on a cable of four sections, under one name, the arc length and the nodes counted through
        coral_case c;
        c.read_string(std::string(lazy_wave) + "\ncable_fatigue umb armour kT 489 kC 0 log_a 14.917 m 4 m2 5 N_knee 1e6 points 8\n");
        mooring_system *s = nullptr;
        for(const auto &l : c.m.load_list)
            if(auto *q = dynamic_cast<mooring_system*>(l.get())) s = q;
        cable_fatigue f;
        f.open("none", c.m, c.run.fatigue, 0.0, 600.0, 0.0);
        s->initialize(c.m, 0.0);
        f.sample(c.m, 0.0);
        const auto r = f.results();
        double L = 0.0;
        int n = 0;
        for(int k=0; k<s->nlines(); ++k) {L += s->line_length(k); n += s->line_nseg(k) + 1;}
        check((int)r.size() == n && r.back().line == "umb" && std::fabs(r.back().s - L) < 1.0e-9 && r.back().node == n - 1
              && std::fabs(r.back().sig_mean/(489.0*s->line_tension(s->nlines()-1, s->line_nseg(s->nlines()-1)-1)) - 1.0) < 1.0e-12,
              fmt("four sections as one cable: %.0f m, top stress %.1f MPa from the tension", L, r.back().sig_mean/1.0e6));
        auto err = [](const std::string &l)
        {
            try {coral_case q; q.read_string(std::string(lazy_wave) + "\n" + l + "\n");}
            catch(const std::exception &e) {return std::string(e.what());}
            return std::string();
        };
        check(err("cable_fatigue umb cu kT 232 kC 3.6e8 log_a 19.785 m 6.238\ncable_fatigue_output file a.dat from 10 every 100").empty()
              && err("cable_fatigue umb.* cu kT 232 kC 3.6e8 log_a 19.785 m 6.238").empty(), "keywords cable_fatigue, cable_fatigue_output");
        check(err("cable_fatigue other cu kT 232 kC 3.6e8 log_a 19.785 m 6.238").find("no dynamic line") != std::string::npos
              && !err("cable_fatigue umb cu kT 232 kC 3.6e8 m 6.238").empty() && !err("cable_fatigue umb cu kT 232 kC 3.6e8 log_a 14 m 4 m2 5").empty(),
              "an unknown line, no log_a, m2 without N_knee refused");
    }
}

// single armour wires that slide in the cable (mooring/coral_armour_wires.h, cable_fatigue ... layer ... mu)
static void test_wires()
{
    std::cout<<"armour wires that slide"<<std::endl;
    const double deg = M_PI/180.0, E = armour_wires::E, A = 0.25*M_PI*0.0042*0.0042;
    const armour_layer out{74, 0.0042, 0.052, 10.0*deg}, in{68, 0.0042, 0.0475, -10.0*deg};
    const double turn = 2.0*M_PI*out.r/std::tan(out.lay), ca = std::cos(out.lay), sa = std::sin(out.lay);
    const std::vector<double> zero{0.0, 0.0};
    // a pressure alone and hardly any friction coefficient: a limit q that does not depend on the force of the wire
    const double mu0 = 1.0e-5, p0 = 1.0e4/mu0, q0 = 1.0e4*4.0*M_PI*out.r/out.n;
    {
        armour_wires w;
        w.open({out}, mu0, p0, 0.0, {0.0, 6.0*turn});
        for(int k=0; k<=50; ++k) w.step({0.2*k/50, 0.2*k/50}, zero, zero);
        double top = 0.0;
        for(int i=w.elements()/4; i<3*w.elements()/4; ++i) top = std::max(top, std::fabs(w.friction_stress(0, i)));
        top += q0*0.5*(w.place(1) - w.place(0))/ca/A;            // from the middle of an element to the peak at its end
        const double c = w.even_bend_stress(0, 0.0);
        check(std::fabs(top/c - 1.0) < 0.01 && std::fabs(c/(q0*M_PI*out.r/(2.0*sa)/A) - 1.0) < 1.0e-12 && w.not_converged() == 0,
              fmt("an even bend, the wire slides: %.3f MPa, closed form (a quarter of a turn) %.3f", top/1.0e6, c/1.0e6));
    }
    {
        armour_wires w;
        w.open({out}, mu0, 1.0e5*p0, 0.0, {0.0, 6.0*turn});
        w.step(zero, zero, zero);
        w.step({0.01, 0.01}, zero, zero);
        double top = 0.0;
        for(int j=0; j<w.wires(); ++j)
            for(int i=w.elements()/3; i<2*w.elements()/3; ++i) top = std::max(top, std::fabs(w.friction_stress(j, i)));
        check(std::fabs(top/(E*out.r*ca*ca*0.01) - 1.0) < 0.04, fmt("the wire sticks: %.1f MPa, a plane section %.1f", top/1.0e6, E*out.r*ca*ca*0.01/1.0e6));
    }
    {
        // a bend over a short length in a long cable pulls the wire in from both sides: sqrt(dL q E A)
        const double L = 24.0*turn, m = 12.0*turn, h = turn/armour_wires::per_turn;
        const std::vector<double> s{0.0, m - h, m - h, m + h, m + h, L};
        armour_wires w;
        w.open({out}, mu0, p0, 0.0, s);
        const std::vector<double> z6(6, 0.0);
        double f = 0.0;
        w.step(z6, z6, z6);
        for(int k=1; k<=40; ++k) w.step({0.0, 0.0, 0.05*k/40, 0.05*k/40, 0.0, 0.0}, z6, z6);
        for(int i=0; i<w.elements(); ++i) f = std::max(f, std::fabs(w.friction_stress(0, i)*A));
        double dL = 0.0;
        for(int i=0; i<w.elements(); ++i) dL += std::fabs(w.bend(0, i))*out.r*ca*ca*(w.place(1) - w.place(0))/ca;
        const double c = std::sqrt(dL*q0*E*A);
        check(std::fabs(f/c - 1.0) < 0.04, fmt("a short bend in a long cable: %.0f N, closed form %.0f", f, c));
    }
    {
        // a long cable, bent strongly to and fro with bends of many lengths: every step finds its solution
        const int n = 361;
        std::vector<double> s(n), cu(n), cw(n);
        for(int i=0; i<n; ++i) s[i] = i;
        armour_wires w;
        w.open({out, in}, 0.24, 0.0, 489.0, s);
        for(int k=0; k<=20; ++k)
        {
            for(int i=0; i<n; ++i)
            {
                cu[i] = 0.15*std::sin(0.37*i + 0.11*k)*std::cos(0.05*i) + 0.05*std::sin(1.3*i - 0.3*k);
                cw[i] = 0.10*std::cos(0.21*i - 0.13*k);
            }
            w.step(cu, cw, std::vector<double>(n, 7.0e3 + 4.0e3*std::sin(0.2*k)));
        }
        check(w.not_converged() == 0, fmt("a long cable bent strongly along %.0f m: solved at every step (%.0f elements)", s.back(), (double)w.elements()));
    }
    {
        // without friction a wire that is held at both ends takes the mean strain along it
        armour_wires w;
        w.open({out}, 0.0, 0.0, 489.0, {0.0, 1.25*turn});
        w.step(zero, zero, {2.0e4, 2.0e4});
        w.step({0.02, 0.02}, zero, {2.0e4, 2.0e4});
        const double c = E*out.r*ca*ca*0.02/(2.5*M_PI);
        check(std::fabs(std::fabs(w.friction_stress(0, 10))/c - 1.0) < 0.01, fmt("no friction, held at both ends: %.2f MPa, closed form %.2f", std::fabs(w.friction_stress(0, 10))/1.0e6, c/1.0e6));
    }
    {
        // the pressure of two layers from the tension
        armour_wires w;
        const double T = 1.5e4, F = 489.0*T*A, po = F*sa*sa/out.r, pi = F*sa*sa/in.r;
        w.open({out, in}, 0.24, 0.0, 489.0, {0.0, 10.0});
        check(std::fabs(w.even_bend_stress(0, T)/(0.24*po*M_PI*out.r/(2.0*sa)/A) - 1.0) < 1.0e-12
              && std::fabs(w.even_bend_stress(1, T)/(0.24*(pi + 2.0*po*out.n/in.n)*M_PI*in.r/(2.0*sa)/A) - 1.0) < 1.0e-12 && w.even_bend_stress(0, -T) == 0.0,
              fmt("the friction of two layers from the tension: %.2f and %.2f MPa in an even bend", w.even_bend_stress(0, T)/1.0e6, w.even_bend_stress(1, T)/1.0e6));
    }
    cable_component wi;
    wi.lines = "umb"; wi.name = "armour"; wi.kT = 489.0; wi.layers = {out, in};
    wi.sn.a = std::pow(10.0, 14.917); wi.sn.m = 4.0; wi.sn.ref = 1.0e6;
    const double U = hanging::U;
    {
        // in the fatigue: the cantilever back and forth, without friction and with the bending of the wire itself made large
        hanging c;
        cable_fatigue f, g;
        cable_component a = wi, b = wi;
        a.kC = 1.0e11;
        b.name = "friction"; b.mu = 0.3; b.pressure = 2.0e4;
        const std::string f1 = "coral_cable_fatigue_w1.dat", f2 = "coral_cable_fatigue_w2.dat";
        f.open(f1, c.m, {a, b}, 4.0, 600.0, 0.0);
        g.open(f2, c.m, {a, b}, 4.0, 600.0, 0.0);
        bool ok = true;
        const int N = 12;
        double k0 = 0.0;
        for(int i=0; i<=2*N; ++i)
        {
            ok = c.current(Vec3(i%2 ? -U : U, 0.0, 0.0)) && ok;
            k0 = c.s->line_curvature(0)[0];
            f.sample(c.m, i);
            g.sample(c.m, i);
            if(i == 2 || i == N)
            {
                // restarted from a checkpoint, before the counting begins and in it
                std::vector<double> v;
                cable_fatigue h;
                g.save_state(v);
                h.open(f2, c.m, {a, b}, 4.0, 600.0, 0.0);
                size_t k = 0;
                ok = h.load_state(v, k) && k == v.size() && ok;
                g = std::move(h);
            }
        }
        const auto r = f.results(), q = g.results();
        ok = ok && r.size() == 42 && r[0].component == "armour" && r[21].component == "friction" && r[0].wires && r[0].rate.size() == 32;
        const double n = (2*N - 4)/2, R = 2.0*a.kC*k0/1.0e6, D = n*std::pow(R, 4.0)/wi.sn.a;
        check(ok && r[0].damage/D > 0.9 && r[0].damage/D < 1.05, fmt("a cantilever back and forth, no friction: damage %.3e, the wire's own bending alone %.3e", r[0].damage, D));
        const double Dw = n*std::pow(E*0.0042*k0/1.0e6, 4.0)/wi.sn.a;
        check(ok && r[21].damage > 5.0*Dw, fmt("with friction %.0f times the damage of the wire's own bending", r[21].damage/Dw));
        bool same = q.size() == r.size();
        for(size_t i=0; same && i<r.size(); ++i) same = q[i].damage == r[i].damage && q[i].sig_std == r[i].sig_std && q[i].rate == r[i].rate;
        check(same, "restart before and in the counting: the same bit for bit");
        f.write();
        const auto x = sum_cable_damage({{f1, 0.5}, {f1, 0.5}});
        int m = 21;
        for(int i=21; i<42 && ok; ++i) if(r[i].damage > r[m].damage) m = i;
        check(ok && x.size() == 2 && std::fabs(x[0].life/r[0].life - 1.0) < 1.0e-4 && std::fabs(x[0].theta - r[0].theta) < 0.01
              && std::fabs(x[1].life/r[m].life - 1.0) < 1.0e-4 && std::fabs(x[1].theta - r[m].theta) < 0.01 && x[1].s == r[m].s,
              "the table and the sum over sea states");
        std::remove(f1.c_str());
        std::remove(f2.c_str());
    }
    {
        auto err = [](const std::string &l)
        {
            try {coral_case q; q.read_string(std::string(lazy_wave) + "\ncable_fatigue umb armour " + l + " log_a 14.917 m 4 m2 5 N_knee 1e6\n");}
            catch(const std::exception &e) {return std::string(e.what());}
            return std::string();
        };
        const std::string l = "layer 74 0.0042 0.052 10 layer 68 0.0042 0.0475 -10 ";
        check(err(l + "mu 0.24 kT 489").empty() && err(l + "mu 0.24 pressure 2e4 kT 489 kC 4.3e8").empty(), "keywords layer, mu, pressure");
        check(!err(l + "kT 489").empty() && !err("mu 0.24 kT 489 kC 5e8").empty() && !err("layer 74 0.0042 0.052 mu 0.24 kT 489").empty() && !err("layer 74 0.0042 0.052 0 mu 0.24 kT 489").empty()
              && !err(l + "mu 0.24 kT 489 kM 2.5e4").empty(), "layers without mu, mu without layers, no lay angle, kM refused");
    }
}

// a specimen of cable (1 m, ten segments, or two sections of half of it) in a bending bench: its ends clamped to two bodies that
// are led along the arc of the curvature k (a vector across the cable) while the whole bench turns with Q
struct bench
{
    model m;
    std::unique_ptr<mooring_system> s;
    int foot, head;
    double t = 0.0;
    static constexpr double L = 1.0, EI = 4.0e4, K = 3.0e6, Mf = 1.0e4;
    static mooring_props props(double len, double M_T=0.0)
    {
        mooring_props q;
        q.L = len; q.d = 0.15; q.mass = 60.0; q.EA = 2.0e7; q.BA = -0.5; q.rho = 0.0; q.Cdn = q.Cdt = 0.0; q.kb = q.cb = 0.0;
        q.EI = EI; q.EI_stick = EI + K; q.M_slip = M_T > 0.0 ? 0.0 : Mf; q.M_slip_T = M_T;
        return q;
    }
    explicit bench(bool sections=false, const std::string &name="umb")
    {
        m.gravity = Vec3::Zero();
        rigid_body b;
        b.mass = 1.0e4; b.inertia = 1.0e4*Mat3::Identity();
        b.name = "foot"; foot = m.add_body(b);
        b.name = "head"; b.x = Vec3(L, 0.0, 0.0); head = m.add_body(b);
        s = std::make_unique<mooring_system>(m, nullptr, Vec3::Zero(), name);
        mooring_end a, c;
        a.body = foot;
        c.body = head; c.p = Vec3(L, 0.0, 0.0);
        if(!sections)
            s->add_line(m, name, a, c, props(L), 10);
        else
        {
            mooring_end p;
            p.point = s->add_point("p", Vec3(0.5*L, 0.0, 0.0), mooring_point_props());
            s->add_line(m, name + ".1", a, p, props(0.5*L), 5);
            s->add_line(m, name + ".2", p, c, props(0.5*L), 5);
            s->set_bend_joint(0, 1, 1, 0);
        }
        s->set_clamp(0, 0, m, Vec3::UnitX());
        s->set_clamp(s->nlines()-1, 1, m, -Vec3::UnitX());
        s->initialize(m, 0.0);
    }
    template<class F> void pose(double tt, F path)          // path(t, k, Q)
    {
        Vec3 k;
        Mat3 Q;
        path(tt, k, Q);
        const double kn = k.norm(), l = 0.1*L;
        const Vec3 n = kn > 0.0 ? Vec3(k/kn) : Vec3::UnitY();
        double x = 0.0, y = 0.0;
        for(int j=0; j<10; ++j) {x += l*std::cos(kn*l*(j + 0.5)); y += l*std::sin(kn*l*(j + 0.5));}
        rigid_body &A = m.bodies[foot], &B = m.bodies[head];
        A.x = Vec3::Zero();
        A.R = Q;
        B.x = Q*(x*Vec3::UnitX() + y*n);
        B.R = Q*Eigen::AngleAxisd(kn*L, Vec3::UnitX().cross(n)).toRotationMatrix();
    }
    template<class F> void go(double t1, double dt, F path, const std::function<void()> &each=nullptr)
    {
        while(t < t1 - 0.5*dt)
        {
            const double h = 1.0e-5;
            pose(t + dt - h, path);
            const Vec3 a0 = m.body(foot).x, b0 = m.body(head).x;
            pose(t + dt + h, path);
            const Vec3 va = (m.body(foot).x - a0)/(2.0*h), vb = (m.body(head).x - b0)/(2.0*h);
            pose(t + dt, path);
            m.bodies[foot].v = va;
            m.bodies[head].v = vb;
            t += dt;
            s->commit(m, t, dt);
            if(each) each();
        }
    }
    Vec3 mid() const {return s->line_friction_moment(0)[5];}
};

static void test_armour()
{
    std::cout<<"stick and slip of the armour"<<std::endl;
    const double K = bench::K, Mf = bench::Mf, ccr = 0.25*M_PI*Mf/K;
    // the closed form of a layer of helical wires: the moment over its limit at s times the curvature of the first slip
    auto layer = [](double s)
    {
        if(s <= 1.0) return 0.25*M_PI*s;
        const double V = std::acos(1.0/s), S = std::sin(V), C = std::cos(V);
        return S + s*(0.5*(0.5*M_PI - V + S*C) - S*C);
    };
    auto ease = [](double f) {f = std::clamp(f, 0.0, 1.0); return f*f*(3.0 - 2.0*f);};
    const double ka = 0.03, dt = 2.0e-3;
    // 0 -> ka in 1 s, then to and fro between ka and -ka, 2 s each way
    auto fro = [&](double t, Vec3 &k, Mat3 &Q)
    {
        double c;
        if(t <= 1.0) c = ka*ease(t);
        else {const double q = 0.5*(t - 1.0); const int n = (int)std::floor(q); const double f = 1.0 - 2.0*ease(q - n); c = n%2 ? -ka*f : ka*f;}
        k = Vec3(0.0, c, 0.0);
        Q.setIdentity();
    };
    std::vector<double> state;
    double tsave = 0.0, err = 0.0, E = 0.0, c0 = 0.0, m0 = 0.0, mlast = 0.0;
    std::vector<double> at5;
    {
        bench b;
        b.go(1.0, dt, fro, [&]()
        {
            const double c = b.s->line_curvature(0)[5];
            err = std::max(err, std::fabs(b.mid()(1)/Mf - layer(c/ccr)));
        });
        check(err < 0.017, fmt("first bending: within %.2f %% of the friction limit of the closed form of a helical layer", 100.0*err));
        const double top = b.mid()(1);
        bool first = true;
        auto work = [&]()
        {
            std::vector<Vec3> dir;
            const double c = b.s->line_curvature(0, &dir)[5]*(dir[5](1) < 0.0 ? -1.0 : 1.0), M = b.mid()(1);
            if(!first) E += 0.5*(M + m0)*(c - c0);
            first = false;
            c0 = c;
            m0 = M;
        };
        work();
        b.go(3.0, dt, fro, work);
        const double low = b.mid()(1);
        b.s->save_state(state);
        tsave = b.t;
        b.go(5.0, dt, fro, work);
        for(const Vec3 &x : b.s->line_nodes(0)) at5.push_back(x(1));
        mlast = b.mid()(1);
        // three sliders: E = sum 4 y (ka - slip); y, slip = 0.7684 .. of the fit
        const double w[3] = {0.7684, 0.1945, 0.0371}, s[3] = {1.0727, 1.6313, (4.0/M_PI - 0.7684*1.0727 - 0.1945*1.6313)/0.0371};
        double Ex = 0.0;
        for(int j=0; j<3; ++j) Ex += 4.0*w[j]*s[j]*0.25*M_PI*Mf*(ka - s[j]*ccr);
        check(std::fabs(low + top) < 1.0e-4*Mf && std::fabs(b.mid()(1) - top) < 1.0e-4*Mf, fmt("bent to and fro: a closed loop, %.1f and %.1f N m", top, low));
        check(std::fabs(E/Ex - 1.0) < 2.0e-3, fmt("its energy %.1f J/m, closed form %.1f J/m", E, Ex));
    }
    {
        // from the checkpoint at 3 s on
        bench b;
        size_t k = 0;
        const bool ok = b.s->load_state(state, k) && k == state.size();
        b.t = tsave;
        b.go(5.0, dt, fro);
        bool same = ok && b.mid()(1) == mlast;
        const auto x = b.s->line_nodes(0);
        for(size_t i=0; same && i<x.size(); ++i) same = x[i](1) == at5[i];
        check(same, "restart in the loop: the same bit for bit");
    }
    {
        // two sections as one line
        bench a(false), b(true);
        double d = 0.0;
        auto cmp = [&]() {};
        a.go(2.0, dt, fro, cmp);
        b.go(2.0, dt, fro, cmp);
        const auto ma = a.s->line_friction_moment(0), m1 = b.s->line_friction_moment(0), m2 = b.s->line_friction_moment(1);
        for(int i=0; i<=5; ++i) d = std::max({d, (ma[i] - m1[i]).norm(), (ma[5+i] - m2[i]).norm()});
        check(d < 1.0e-6*Mf && ma[5].norm() > 0.1*Mf, fmt("through the junction of two sections: as one line (%.1e of the limit)", d/Mf));
    }
    {
        // bent in the plane y, then the bench turned by 100 deg about an axis across it: the moment turns with the cable (a turn about
        // its own axis is none for the line, it does not roll)
        const Vec3 ax = Vec3(-std::sin(0.5*ka), std::cos(0.5*ka), 1.0).normalized();      // across the tangent at the middle
        auto turn = [&](double t, Vec3 &k, Mat3 &Q)
        {
            k = Vec3(0.0, ka*ease(t), 0.0);
            Q = Eigen::AngleAxisd(100.0*M_PI/180.0*ease(0.25*(t - 1.0)), ax).toRotationMatrix();
        };
        bench b;
        b.go(1.0, dt, turn);
        const Vec3 m1 = b.mid();
        b.go(5.2, dt, turn);
        const Mat3 Q = Eigen::AngleAxisd(100.0*M_PI/180.0, ax).toRotationMatrix();
        check((b.mid() - Q*m1).norm() < 0.02*Mf && m1.norm() > 0.95*Mf, fmt("the bench turned: the moment with it (off by %.2f %%)", 100.0*(b.mid() - Q*m1).norm()/Mf));
    }
    {
        // the direction of the bending goes around: the friction moment stays at its limit and follows the way of the curvature
        auto around = [&](double t, Vec3 &k, Mat3 &Q)
        {
            const double p = 2.0*M_PI*ease(0.125*(t - 1.0));
            k = ka*ease(t)*Vec3(0.0, std::cos(p), std::sin(p));
            Q.setIdentity();
        };
        bench b;
        double mx = 0.0;
        b.go(5.0, dt, around, [&]() {mx = std::max(mx, b.mid().norm());});
        // at 5 s, half way: the curvature at -y moving towards -z
        const Vec3 u = b.mid()/Mf;
        check(mx < (1.0 + 1.0e-9)*Mf && u(2) < -0.97 && std::fabs(u(1)) < 0.2, fmt("bending that goes around: friction moment (%.3f, %.3f) of the limit across the curvature", u(1), u(2)));
    }
    {
        // the limit grows with the tension: a taut line whose clamp turns, the moment at the clamp
        const double c = 5.0e-2;
        model m;
        rigid_body h;
        m.gravity = Vec3::Zero();
        h.mass = 1.0e4; h.inertia = 1.0e4*Mat3::Identity(); h.name = "head"; h.x = Vec3::Zero();
        const int ib = m.add_body(h);
        mooring_system s(m, nullptr, Vec3::Zero(), "umb");
        mooring_end a, b;
        a.body = ib;
        const double T = 1.0e5, EA = 2.0e7;
        b.p = Vec3(10.0*(1.0 + T/EA), 0.0, 0.0);
        mooring_props p = bench::props(10.0, c);
        p.rho = 1000.0; p.Cdn = 20.0; p.M_slip = 500.0;
        s.add_line(m, "umb", a, b, p, 40, -1.0e30);
        s.set_clamp(0, 0, m, Vec3::UnitX());
        s.initialize(m, 0.0);
        double t = 0.0, mx = 0.0;
        while(t < 2.0 - 1.0e-9)
        {
            t += 5.0e-3;
            m.bodies[ib].R = Eigen::AngleAxisd(0.3*ease(t/2.0), Vec3::UnitZ()).toRotationMatrix();
            s.commit(m, t, 5.0e-3);
            mx = std::max(mx, s.line_friction_moment(0)[0].norm()/(500.0 + c*s.line_tension(0, 0)));
        }
        check(mx > 0.995 && mx < 1.005 && s.line_tension(0, 0) > 0.99*T, fmt("a taut line at a turned clamp: the friction moment reaches %.4f (M_slip + M_slip_T T), T %.0f kN", mx, s.line_tension(0, 0)/1.0e3));
    }
    {
        // the stress of the friction moment in the fatigue: the range 2 M_f kM of the loop
        cable_component k;
        k.lines = "umb"; k.name = "armour"; k.kM = 1.0e4; k.sn.a = 1.0e15; k.sn.m = 4.0; k.sn.ref = 1.0e6; k.n = 16;
        bench b;
        b.m.load_list.push_back(std::move(b.s));
        mooring_system *s = dynamic_cast<mooring_system*>(b.m.load_list.back().get());
        b.s.reset(s);
        cable_fatigue f;
        f.open("none", b.m, {k}, 0.99, 600.0, 0.0);
        b.go(9.0, dt, fro, [&]() {f.sample(b.m, b.t);});
        const double R = 2.0*b.mid().norm()*1.0e4/1.0e6, D = 2.0*std::pow(R, 4.0)/1.0e15;
        const auto r = f.results();
        check(std::fabs(r[5].damage/D - 1.0) < 1.0e-3, fmt("fatigue with kM alone: damage %.4e, two cycles of %.1f MPa %.4e", r[5].damage, R, D));
        b.s.release();
    }
    auto err_of = [](const std::string &l)
    {
        std::string c = lazy_wave;
        const size_t p = c.find("EI 2.0e4 MBR");
        c.insert(p + 9, l + " ");
        try {coral_case q; q.read_string(c, ".");}
        catch(const std::exception &e) {return std::string(e.what());}
        return std::string();
    };
    check(err_of("EI_stick 2.0e6 M_slip 500 M_slip_T 0.01").empty() && !err_of("EI_stick 1.0e4 M_slip 500").empty() && !err_of("EI_stick 2.0e6").empty()
          && !err_of("M_slip 500").empty(), "keywords EI_stick, M_slip, M_slip_T: a stick stiffness below EI, one without the other refused");
}

// a tether that ends on the junction of the sections of a cable, bend stiffeners on both sides of it
static const mooring_system* system_of(const coral_case &c)
{
    for(const auto &l : c.m.load_list)
        if(const auto *q = dynamic_cast<const mooring_system*>(l.get()))
            return q;
    return nullptr;
}
static void test_tether()
{
    std::cout<<"a tether on the junction of a cable's sections"<<std::endl;
    // a beam of 20 m in air (10 kg/m) pinned at both ends and hung up in its middle: each half a propped cantilever. The
    // reaction R of the pinned end: R int x^2/EI ds = w/2 int x^3/EI ds, x from that end; M = R L - w L^2/2 at the tether
    const double L = 10.0, EI = 2.0e5, w = 10.0*9.80665;
    for(int k=0; k<2; ++k)
    {
        double i2 = 0.0, i3 = 0.0, E0 = EI;
        const int n = 20000;
        for(int i=0; i<n; ++i)
        {
            const double s = (i + 0.5)*L/n, D = 0.30 + (0.08 - 0.30)*s/3.0, x = L - s;
            const double e = k==1 && s < 3.0 ? EI + 5.0e9*M_PI/64.0*(std::pow(D, 4) - std::pow(0.05, 4)) : EI;
            if(i==0) E0 = e;
            i2 += x*x/e*L/n;
            i3 += x*x*x/e*L/n;
        }
        const double R = 0.5*w*i3/i2, M = 0.5*w*L*L - R*L, T = 2.0*(w*L - R);
        coral_case c;
        c.read_string("gravity 0 0 -9.80665\nrho 0.001\ntime dt 0.01 end 1\nline_type beam d 0.05 mass 10 EA 1e6 EI 2e5 Cdn 0 Cdt 0 Can 0\n"
                      "mooring q dynamic a ground -10 0 0 b ground 10 0 0 no_seabed section beam 10 40 section beam 10 40"
                      + std::string(k==1 ? " bend_stiffener_p1 3 0.30 0.08 5e9" : "") + "\n"
                      "mooring t dynamic a ground 0 0 5 b q.p1 L 5 nseg 2 no_seabed d 0.01 mass 0.01 EA 1e8 Cdn 0 Cdt 0 Can 0\n");
        timeint ti(c.run.ti);
        ti.initialize(c.m, 0.0);
        const mooring_system *s = system_of(c);
        const bool ok = s && s->nlines()==3 && s->npoints()==1;
        const double Tt = ok ? s->line_tension(2, 1) : 0.0;
        const std::vector<double> a = ok ? s->line_curvature(0) : std::vector<double>(1), b = ok ? s->line_curvature(1) : std::vector<double>(1);
        check(ok && std::fabs(Tt - T) < 0.002*T && std::fabs(a.back()*E0/M - 1.0) < 0.01 && std::fabs(a.back() - b.front()) < 1.0e-9,
              fmt(k==0 ? "beam over a middle support: tether %.1f N (%.1f N), moment there %.1f N m (%.1f N m)"
                       : "with bend stiffeners on both sides of it: %.1f N (%.1f N), %.1f N m (%.1f N m)", Tt, T, a.back()*E0, M));
    }
    // without bending the same as lines that meet in a point
    {
        const std::string head = "time dt 0.05 end 5\nrho 1025\nbody b mass 1e7 cog 0 0 0\njoint f fixed ground b point 0 0 0\n"
                                 "waves depth 50\nwaves regular H 4 T 8\n",
                          p = "d 0.1 mass 20 EA 1e7 BA -0.5 Cdn 1.2 ", rope = " L 21 nseg 6 d 0.04 mass 2 EA 1e6 BA -0.5 current 0.5 0 0\n";
        coral_case A, B;
        A.read_string(head + "line_type c " + p + "\nmooring q dynamic a ground 80 0 -50 b b 0 0 0 section c 40 20 section c 65 32 current 0.5 0 0\n"
                      "mooring t dynamic a ground 40 10 -50 b q.p1" + rope);
        B.read_string(head + "point j 45 0 -40\nmooring q1 dynamic a ground 80 0 -50 b j L 40 nseg 20 " + p + "current 0.5 0 0\n"
                      "mooring q2 dynamic a j b b 0 0 0 L 65 nseg 32 " + p + "current 0.5 0 0\nmooring t dynamic a ground 40 10 -50 b j" + rope);
        double d = 1.0e9, v = 0.0;
        const mooring_system *sa = system_of(A), *sb = system_of(B);
        if(sa && sb && sa->nlines()==3 && sb->nlines()==3)
        {
            timeint ta(A.run.ti), tb(B.run.ti);
            ta.initialize(A.m, 0.0);
            tb.initialize(B.m, 0.0);
            const Vec3 x0 = sa->point_position(0);
            for(int i=0; i<100; ++i) {ta.step(A.m, 0.05*i, 0.05); tb.step(B.m, 0.05*i, 0.05);}
            d = (sa->point_position(0) - sb->point_position(0)).norm();
            for(int k=0; k<3; ++k) d = std::max(d, std::fabs(sa->line_tension(k, 0) - sb->line_tension(k, 0))/1.0e4);
            v = (sa->point_position(0) - x0).norm();
        }
        check(d < 1.0e-4 && v > 0.01, fmt("5 s in waves as lines that meet in a point: within %.1e m, moved %.3f m", d, v));
    }
    auto err = [](const std::string &t) -> std::string
    {
        try {coral_case c; c.read_string("time dt 0.05 end 1\nline_type c d 0.1 mass 20 EA 1e7 EI 1e3\n" + t, ".");}
        catch(const std::exception &e) {return e.what();}
        return "";
    };
    const std::string q = "mooring q dynamic a ground 80 0 -50 b ground 0 0 0 section c 40 20 section c 65 32",
                      t = "mooring t dynamic a ground 40 0 -50 b q.p1 L 21 d 0.04 mass 2 EA 1e6\n";
    check(err(q + "\n" + t).empty() && err(t + q + "\n").find("must stand before") != std::string::npos, "the tether after the cable; before it refused");
    check(err(q + " bend_stiffener_p2 2 0.3 0.12 1e8\n").find("no such junction") != std::string::npos
          && !err("point q.p1 0 0 0\n" + q + "\n").empty() && !err(q + "\nmooring t dynamic a ground 40 0 -50 b q.p2 L 21 d 0.04 mass 2 EA 1e6\n").empty(),
          "a junction that is not there, a point with its name refused");
}

static void test_monopile()
{
    std::cout<<"a cable beside a monopile, on the bed"<<std::endl;
    // the flow around the pile: at rest in front, twice the velocity at the side, the convective acceleration that of the
    // potential flow (the gradient of |u|^2/2)
    {
        const pile_flow P(3.0, -2.0, 10.0);
        const Vec3 U(1.2, 0.5, 0.1), A(0.3, -0.2, 0.05), e = Vec3(1.2, 0.5, 0.0).normalized(), s(-e(1), e(0), 0.0), c(3.0, -2.0, 0.0);
        auto vel = [&](const Vec3 &p) {Vec3 u = U, a = Vec3::Zero(); P.around(p, u, a); return u;};
        const Vec3 f = vel(c - 5.0*e), g = vel(c + 5.0*s);
        check(std::hypot(f(0), f(1)) < 1.0e-12 && (g - Vec3(2.0*U(0), 2.0*U(1), U(2))).norm() < 1.0e-12, "no flow in front of the pile, twice the flow at its side");
        double err = 0.0;
        for(int k=0; k<12; ++k)
        {
            const double q = 0.55*k, r = 5.2 + 0.8*k, h = 1.0e-4;
            const Vec3 p = c + Vec3(r*std::cos(q), r*std::sin(q), 1.0);
            Vec3 u = U, a = A, u0 = A, z = Vec3::Zero();
            P.around(p, u, a);
            P.around(p, u0, z);           // the unsteady part: A goes around like U
            auto half = [&](const Vec3 &x) {const Vec3 v = vel(x); return 0.5*(v(0)*v(0) + v(1)*v(1));};
            const Vec3 n((half(p + Vec3(h, 0, 0)) - half(p - Vec3(h, 0, 0)))/(2.0*h), (half(p + Vec3(0, h, 0)) - half(p - Vec3(0, h, 0)))/(2.0*h), 0.0);
            err = std::max(err, (a - u0 - n).norm());
        }
        check(err < 1.0e-7, fmt("the acceleration: that of the water without the pile, turned, and the gradient of u^2/2 (within %.1e m/s^2)", err));
    }
    // the drag on a taut line that stands beside the pile, at 1.5 R from its axis across the current
    {
        double D[2];
        for(int k=0; k<2; ++k)
        {
            coral_case c;
            c.read_string("rho 1025\ntime dt 0.01 end 1\nwaves depth 50\n" + std::string(k ? "pile_flow 0 0 10\n" : "") +
                          "mooring q dynamic a ground 0 7.5 -40 b ground 0 7.5 -30 no_seabed L 9.9 nseg 20 d 0.1 mass 20 EA 1e8 Can 0 current 1 0 0\n");
            timeint ti(c.run.ti);
            ti.initialize(c.m, 0.0);
            Vec3 a, b;
            system_of(c)->line_end_forces(0, a, b);
            D[k] = std::fabs(a(0) + b(0));
        }
        const double f = std::pow(1.0 + 1.0/2.25, 2.0);
        check(std::fabs(D[1]/D[0] - f) < 0.002*f, fmt("the drag on a line at 1.5 radii beside it: %.4f times that without the pile (%.4f)", D[1]/D[0], f));
    }
    // a loose cable on a flat bed in a current across it: it stays while 1/2 rho d Cd U^2 < mu (w - 1/2 rho d Cl U^2); faster, it
    // slides with U - Uc
    {
        const double d = 0.2, mass = 40.0, mu = 0.6, Cd = 1.2, Cl = 0.9, g = 9.80665, q = 0.5*1025.0*d;
        const double w = (mass - 1025.0*0.25*M_PI*d*d)*g, Uc = std::sqrt(mu*w/(q*(Cd + mu*Cl))), Fn = w - q*Cl*Uc*Uc;
        double y[3], path = 0.0, work = 0.0;
        const double F[3] = {0.97, 1.03, 1.3};
        for(int k=0; k<3; ++k)
        {
            coral_case c;
            char t[600];
            std::snprintf(t, sizeof(t), "gravity 0 0 -9.80665\nrho 1025\ntime dt 0.01 end 1\nwaves depth 50\npoint e 0 0 -50\npoint f 10 0 -50\n"
                          "mooring q dynamic a e b f seabed -50 L 10 nseg 20 d %g mass %g EA 1e6 BA -0.5 EI 1e4 Cdn %g Cdt 0 kb 1e5 cb 1e4 mu %g near_bed %g current 0 %.10g 0 outputs s\n",
                          d, mass, Cd, mu, Cl, F[k]*Uc);
            c.read_string(t);
            timeint ti(c.run.ti);
            ti.initialize(c.m, 0.0);
            const mooring_system *s = system_of(c);
            double y0 = 0.0;
            for(int i=0; i<2000; ++i)
            {
                if(i==1000) {y0 = s->line_nodes(0)[10](1); path = s->slid(0, 10); work = s->slid_work(0, 10);}
                ti.step(c.m, 0.01*i, 0.01);
            }
            y[k] = (s->line_nodes(0)[10](1) - y0)/10.0;
            path = s->slid(0, 10) - path;
            work = s->slid_work(0, 10) - work;
        }
        check(std::fabs(y[0]) < 1.0e-6 && y[1] > 0.5*0.03*Uc, fmt("a loose cable on the bed stays at %.2f and slides at %.2f of the current of the closed form (%.3f m/s)", F[0], F[1], Uc));
        check(std::fabs(y[2]/(0.3*Uc) - 1.0) < 0.01 && std::fabs(path/(10.0*y[2]) - 1.0) < 1.0e-3 && std::fabs(work/(Fn*path) - 1.0) < 0.01,
              fmt("at 1.3 times it slides at %.4f m/s (%.4f), the path counted %.3f m, the contact force %.1f N/m", y[2], 0.3*Uc, path, work/path) + fmt(" (%.1f)", Fn));
    }
    // the path goes on after a restart
    {
        const std::string t = "rho 1025\ntime dt 0.01 end 1\nwaves depth 50\npoint e 0 0 -50\npoint f 10 0 -50\n"
                              "mooring q dynamic a e b f seabed -50 L 10 nseg 10 d 0.2 mass 40 EA 1e6 BA -0.5 EI 1e4 kb 1e5 cb 1e4 mu 0.6 current 0 1 0 outputs s viv coupled near_bed 0.9\n";
        coral_case A, B;
        A.read_string(t);
        B.read_string(t);
        timeint ta(A.run.ti), tb(B.run.ti);
        ta.initialize(A.m, 0.0);
        tb.initialize(B.m, 0.0);
        std::vector<double> v;
        for(int i=0; i<200; ++i) ta.step(A.m, 0.01*i, 0.01);
        system_of(A)->save_state(v);
        size_t k = 0;
        const bool ok = const_cast<mooring_system*>(system_of(B))->load_state(v, k) && k==v.size();
        const double p = system_of(A)->slid(0, 5);
        check(ok && p > 0.01 && system_of(B)->slid(0, 5)==p && system_of(B)->slid_work(0, 5)==system_of(A)->slid_work(0, 5), fmt("the path is in the state of a restart (%.3f m)", p));
    }
    auto err = [](const std::string &t) -> std::string
    {
        try {coral_case c; c.read_string("time dt 0.05 end 1\n" + t, ".");}
        catch(const std::exception &e) {return e.what();}
        return "";
    };
    check(!err("pile_flow 0 0 0\n").empty() && !err("pile_flow 0 0 5\npile_flow 9 0 5\n").empty()
          && !err("mooring q dynamic a ground 0 0 -5 b ground 9 0 -5 L 10 d 0.1 mass 20 EA 1e7 near_bed -1\n").empty(), "a pile without a diameter, two piles, a negative lift refused");
}

int main()
{
    test_joint();
    test_stiffener();
    test_lazy_wave();
    test_modules();
    test_input();
    test_phases();
    test_coupled();
    test_fatigue();
    test_wires();
    test_armour();
    test_tether();
    test_monopile();
    std::cout<<(nfail ? "FAILED: " : "all passed")<<(nfail ? std::to_string(nfail) : "")<<std::endl;
    return nfail ? 1 : 0;
}
