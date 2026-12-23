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
// in-line vibration (lock-in, the in-line vibration at twice the frequency, the mean drag, restart).
// Architect: Hans Bihs
#include"coral/core/coral_model.h"
#include"coral/core/coral_timeint.h"
#include"coral/io/coral_input.h"
#include"coral/mooring/coral_mooring.h"
#include<algorithm>
#include<cmath>
#include<cstdio>
#include<iostream>
#include<memory>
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
    // the mean deflection against that of the string at rest: 1 + 1.043 (2 Yrms/d)^0.65 = 2.0 at 0.7 D, over the length
    // with the sine of the mode 1.8
    check(a.ym/n.ym > 1.5 && a.ym/n.ym < 2.2, fmt("mean drag: deflection %.3f D, %.2f times that without vibration", a.ym, a.ym/n.ym));
    check(o.A < 0.25*a.A, fmt("beyond the synchronization (U 0.9 m/s): %.3f D", o.A));
    check(r.r==a.r && r.A==a.A && r.B==a.B, fmt("restart at 10 s: the run continues bit for bit (node 3 at z %.6f m)", a.r(2)));
}

int main()
{
    test_joint();
    test_stiffener();
    test_lazy_wave();
    test_input();
    test_phases();
    test_coupled();
    std::cout<<(nfail ? "FAILED: " : "all passed")<<(nfail ? std::to_string(nfail) : "")<<std::endl;
    return nfail ? 1 : 0;
}
