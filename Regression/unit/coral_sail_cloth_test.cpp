// REEF3D::CORAL unit test of sails of cloth (coral/sail/coral_sail_rig, coral/aero/coral_lifting): the two-dimensional sail held
// at luff and leech without friction against thin airfoil theory of a membrane (Thwaites, Nielsen; solved here): lift, tension
// and camber at two excess lengths; a main sail with boom, battens and sheet on a mast: the static shape is at rest in time, the
// loads on mast and sheet are those of the air, with a polar those of the lifting line, the other tack is the mirror image,
// hauling in; a jib on a stay; a sheet whose length follows a table; restart bit for bit; the start under way
// ('static rig') against a sail standing in the apparent wind; a wide head in strong wind, pushed; keywords.
// Architect: Hans Bihs
#include"coral/sail/coral_sail_rig.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_static.h"
#include"coral/core/coral_timeint.h"
#include"coral/io/coral_input.h"
#include<cmath>
#include<cstdio>
#include<fstream>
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
static std::string fmt(const char *f, double a, double b=0.0, double c=0.0, double d=0.0, double e=0.0, double g=0.0)
{
    char s[400];
    std::snprintf(s, sizeof(s), f, a, b, c, d, e, g);
    return s;
}
static const double D2R = M_PI/180.0;

// thin airfoil theory of a flexible sail of the excess length eps at the incidence al: C_T y'' = -dcp, dcp = 2 gamma/U, gamma from
// y' (vortices at 1/4, flow along the sail at 3/4 of N parts of the chord); C_T by bisection above its critical value 1.727
struct theory {double cl, ct, h;};
static theory membrane(double eps, double al)
{
    const int N = 200;
    const double d = 1.0/N;
    MatX A(N, N), D = MatX::Zero(N, N-1), K = MatX::Zero(N-1, N-1), P = MatX::Zero(N-1, N);
    for(int i=0; i<N; ++i)
    {
        for(int j=0; j<N; ++j) A(i, j) = 1.0/(2.0*M_PI*((i + 0.75 - j - 0.25)*d));
        if(i < N-1) D(i, i) = 1.0/d;
        if(i > 0) D(i, i-1) = -1.0/d;
    }
    for(int i=0; i<N-1; ++i)
    {
        // the pull of the bent sail on a node against the lift of the vortices beside it (quarter points: 3/4 of the one before)
        K(i, i) = 2.0/d;
        if(i > 0) K(i, i-1) = -1.0/d;
        if(i < N-2) K(i, i+1) = -1.0/d;
        P(i, i) = 2.0*0.25;
        P(i, i+1) = 2.0*0.75;
    }
    const MatX G = A.inverse();
    const VecX one = VecX::Ones(N);
    VecX y, g;
    auto excess = [&](double ct)
    {
        y = (ct*K + P*G*D).fullPivLu().solve(P*G*one*al);
        g = G*(al*one - D*y);
        return 0.5*(D*y).squaredNorm()*d;
    };
    double lo = 1.75, hi = 50.0;
    for(int i=0; i<60; ++i) {const double c = 0.5*(lo + hi); (excess(c) > eps ? lo : hi) = c;}
    excess(hi);
    return {2.0*g.sum(), hi, y.maxCoeff()};
}

static void test_theory()
{
    std::cout<<"two-dimensional sail"<<std::endl;
    const double U = 10.0, rho = 1.2, q = 0.5*rho*U*U;
    for(const auto &[eps, al] : {std::pair(0.005, 4.0), std::pair(0.02, 2.0)})
    {
        const int C = 12;
        model m;
        m.gravity.setZero();
        // a parabola whose arc is longer than its chord by eps
        auto arc = [](double h) {double L = 0.0; for(int i=0; i<1000; ++i) L += std::sqrt(1.0 + std::pow(4.0*h*(1.0 - 2.0*(i + 0.5)/1000), 2))/1000; return L;};
        double lo = 0.0, hi = 0.5;
        for(int i=0; i<60; ++i) {const double h = 0.5*(lo + hi); (arc(h) > 1.0 + eps ? hi : lo) = h;}
        sail_sections s;
        for(double z : {-200.0, 0.0, 200.0})
        {
            s.emplace_back();
            for(int j=0; j<=40; ++j) {const double x = j/40.0; s.back().push_back(Vec3(-x, 4.0*lo*x*(1.0 - x), z));}
        }
        lifting_surface d;
        d.name = "sail"; d.body = -1; d.shape = s; d.section = lifting_section::frictionless(); d.n = 11; d.panels = C;
        sail_cloth_spec p;
        p.Et = 3.0e6; p.nu = 0.0; p.rows = 4; p.cols = C; p.leech = true;
        auto net = std::make_unique<net_system>(nullptr, rho, 9.81, "sail");
        auto rig = std::make_shared<sail_rig>(*net, m, -1, "sail", s, p);
        net->finish(m);
        const net_system *ns = net.get();
        auto sys = std::make_unique<lifting_system>(std::make_shared<uniform_inflow>(Vec3(-U*std::cos(al*D2R), U*std::sin(al*D2R), 0.0)), rho,
                                                    image_plane::none, 0.0, "sails");
        sys->add(m, d);
        sys->set_flexible(0, rig);
        const lifting_system *ls = sys.get();
        m.add_load(std::move(net));
        m.add_load(std::move(sys));
        m.initialize(0.0);
        const static_result r = static_solve(m, 0.0, static_settings());
        std::vector<sail_sheet> o;
        ls->pressures(m, 0.0, o, false);
        double g = 0.0, T = 0.0, h = 0.0;
        for(int j=0; j<C; ++j) g += o[0].gamma[5*C + j];
        for(int i=2*C; i<6*C; ++i) T += ns->fabric_force(m, i)/(4*C);
        sail_sections x, v;
        rig->rows(m, x, v);
        for(const Vec3 &c : x[2]) h = std::max(h, c.y());
        const theory t = membrane(eps, al*D2R);
        const double cl = 2.0*std::fabs(g)/U;
        check(r.converged && std::fabs(cl/t.cl - 1.0) < 0.03 && std::fabs(T/q/t.ct - 1.0) < 0.05 && std::fabs(h/t.h - 1.0) < 0.03,
              fmt("excess length %.3f, %.0f deg: lift %.3f (theory %.3f)", eps, al, cl, t.cl) + fmt(", tension %.3f (%.3f), camber %.4f (%.4f)", T/q, t.ct, h, t.h));
    }
}

// a triangular main sail of 4 m x 12 m on a mast at x = 0, sections turned from 8 deg at the foot to 18 deg at the head, camber 10 %
static void files(double side)
{
    std::ofstream f(side > 0 ? "/tmp/coral_cloth_main.txt" : "/tmp/coral_cloth_mirror.txt"), j("/tmp/coral_cloth_jib.txt"), t("/tmp/coral_cloth_L.txt");
    f.precision(12);
    for(int i=0; i<=5; ++i)
    {
        const double e = i/5.0, c = 4.0 - 3.9*e, a = (8.0 + 10.0*e)*D2R, m = i ? 0.10 : 0.0;
        for(int k=0; k<=6; ++k)
        {
            const double u = k/6.0, h = 4.0*m*u*(1.0 - u)*c, X = u*c;
            f<<-X*std::cos(a) + h*std::sin(a)<<" "<<side*(X*std::sin(a) + h*std::cos(a))<<" "<<1.5 + 12.0*e<<" ";
            j<<6.0 - 5.0*e - X*std::cos(a) + h*std::sin(a)<<" "<<X*std::sin(a) + h*std::cos(a)<<" "<<1.0 + 10.0*e<<" ";
        }
        f<<"\n";
        j<<"\n";
    }
    t<<"0 1.35\n0.2 1.35\n1 1.2\n";
}
static const std::string head = "gravity off\nrho_air 1.2\nbody mast mass 1000 inertia 1000 1000 1000\njoint foot fixed mast ground point 0 0 0\nlift_section thin frictionless\n";
static std::string deck(double side, const std::string &sheet, const std::string &wind="U 5")
{
    return head + "wind steady " + wind + " z_ref 10 direction " + (side > 0 ? "154" : "-154") + "\nsail s body mast section thin shape " + (side > 0 ? "coral_cloth_main.txt" : "coral_cloth_mirror.txt")
         + " elements 12 panels 6\nsail_cloth s Et 3e5 mass 0.3 rows 8 cols 6 boom 3e6 6 battens 4 300\nsail_sheet r sail s body ground to -3.8 " + (side > 0 ? "0.2" : "-0.2")
         + " 0.3 EA 3e5 " + sheet + "\n";
}
struct run
{
    coral_case c;
    std::ostringstream log;
    lifting_system *ls = nullptr;
    net_system *net = nullptr;
    timeint ti;
    double t = 0.0;
    bool ok = true;
    explicit run(const std::string &in, bool rest=true)
    {
        c.msg_out = &log;
        c.read_string(in, "/tmp");
        for(const auto &l : c.m.load_list)
        {
            if(auto *a = dynamic_cast<lifting_system*>(l.get())) ls = a;
            if(auto *a = dynamic_cast<net_system*>(l.get())) if(!net) net = a;
        }
        c.m.initialize(0.0);
        if(rest) ok = static_solve(c.m, 0.0, static_settings()).converged;
        ti.initialize(c.m, 0.0);
    }
    void steps(int n, double h) {for(int i=0; i<n && ok; ++i) {ok = ti.step(c.m, t, h); t += h;}}
    Vec3 air() const {lifting_system::result r; ls->solve(c.m, t, r); return r.s[0].F;}
    // what the mast gets from luff and boom, plus the sheet on the ground
    Vec3 mast() const {VecX f; const_cast<model&>(c.m).forces(t, f); return f.head(3);}
    double value(const std::string &n) const
    {
        std::vector<std::string> a;
        std::vector<double> v;
        for(const auto &l : c.m.load_list) {l->channel_names(a); l->channel_values(c.m, t, v);}
        for(size_t i=0; i<a.size(); ++i) if(a[i]==n) return v[i];
        return NAN;
    }
};
static void test_main()
{
    std::cout<<"main sail on a mast"<<std::endl;
    run a(deck(1.0, "length 1.3"));
    const Vec3 F0 = a.air();
    const double T0 = a.value("r_Ta");
    check(a.ok && T0 > 0.0, fmt("static: %.1f N ahead, %.1f N to the side, sheet %.1f N", F0.x(), F0.y(), T0));
    // the sheet pulls on the ground, all the rest of the force on the cloth comes to the mast
    const Vec3 Fc(a.value("s_cloth_Fx"), a.value("s_cloth_Fy"), a.value("s_cloth_Fz"));
    check(std::fabs((Fc - a.mast()).norm()/T0 - 1.0) < 2e-3, fmt("force on the cloth less that on the mast: %.2f N, sheet %.2f N", (Fc - a.mast()).norm(), T0));
    check(std::fabs(Fc.y()/F0.y() - 1.0) < 0.04, fmt("without friction by the lattice: %.1f N to the side, by the lifting line %.1f N", Fc.y(), F0.y()));
    double s1 = 0.0, s2 = 0.0, T1 = 0.0, T2 = 0.0;
    a.steps(100, 0.01);
    for(int i=0; i<100 && a.ok; ++i) {a.steps(1, 0.01); const double y = a.air().y(), T = a.value("r_Ta"); s1 += y/100; s2 += y*y/100; T1 += T/100; T2 += T*T/100;}
    check(a.ok && std::fabs(s1/F0.y() - 1.0) < 0.02 && std::fabs(T1/T0 - 1.0) < 0.02, fmt("the same after 2 s: %.1f N to the side, sheet %.1f N", s1, T1)
          + fmt(" (standard deviations %.2f, %.2f)", std::sqrt(std::max(0.0, s2 - s1*s1)), std::sqrt(std::max(0.0, T2 - T1*T1))));
    run b(deck(-1.0, "length 1.3"));
    const Vec3 G = b.air();
    check(b.ok && std::fabs(G.x()/F0.x() - 1.0) < 1e-3 && std::fabs(-G.y()/F0.y() - 1.0) < 1e-3, fmt("the mirror image on the other tack: %.1f %.1f N", G.x(), G.y()));
    {
        // with measured sections: the force on the cloth is that of the lifting line
        std::ofstream p("/tmp/coral_cloth_polar.txt");
        for(int k=-30; k<=30; ++k) p<<k<<" "<<std::clamp(1.0*(k > 0) - 1.0*(k < 0) + 0.06*k, -1.6, 1.6)<<" "<<0.05 + 2e-4*k*k<<" "<<(k > 0 ? -0.2 : k < 0 ? 0.2 : 0.0)<<"\n";
    }
    std::string in = deck(1.0, "length 1.3");
    in.replace(in.find("lift_section thin frictionless"), 30, "lift_section thin polar coral_cloth_polar.txt");
    run e(in);
    const Vec3 E = e.air(), Ec(e.value("s_cloth_Fx"), e.value("s_cloth_Fy"), e.value("s_cloth_Fz"));
    check(e.ok && (E - Ec).norm() < 1e-3*E.norm(), fmt("with a polar: lifting line %.1f %.1f N, cloth %.1f %.1f N", E.x(), E.y(), Ec.x(), Ec.y()));
    run d(deck(1.0, "length 1.15"));
    check(d.ok && d.value("r_Ta") > 1.1*T0 && d.air().norm() > F0.norm(), fmt("hauled in: sheet %.1f N, air %.1f N (before %.1f and %.1f N)", d.value("r_Ta"), d.air().norm(), T0, F0.norm()));
}
static void test_jib()
{
    std::cout<<"jib on a stay, sheet by a table, restart"<<std::endl;
    const std::string in = head + "wind steady U 5 z_ref 10 direction 154\nsail j body mast section thin shape coral_cloth_jib.txt elements 12 panels 6\n"
        "sail_cloth j Et 3e5 mass 0.3 rows 8 cols 6 stay 3e6 4000 battens 4 300\nsail_sheet r sail j body ground to 1.9 0.6 0.3 EA 3e5 ";
    run a(in);
    const double T = a.value("j_stay_Tmax"), A = a.air().norm();
    // a stay under the even load w per length hangs through by w L^2/(8 T); here the load falls towards the head
    check(a.ok && T > 3800.0 && T < 6000.0 && A > 50.0, fmt("static: air %.1f N, stay %.0f N (set up with 4000 N), sheet %.1f N", A, T, a.value("r_Ta")));
    run b(deck(1.0, "length_file coral_cloth_L.txt"));
    const double T0 = b.value("r_Ta");
    b.steps(60, 0.01);
    std::vector<double> v;
    b.ti.save_state(v);
    b.c.m.save_state(v);
    b.steps(60, 0.01);
    check(b.ok && b.value("r_Ta") > 1.1*T0, fmt("the sheet hauled in by 0.15 m within 0.8 s: %.1f N to %.1f N", T0, b.value("r_Ta")));
    run d(deck(1.0, "length_file coral_cloth_L.txt"), false);
    size_t k = 0;
    const bool l = d.ti.load_state(d.c.m, v, k) && d.c.m.load_state(v, k) && k==v.size();
    d.t = 0.0;
    for(int i=0; i<60; ++i) d.t += 0.01;
    d.steps(60, 0.01);
    check(l && d.ok && (b.c.m.cq - d.c.m.cq).cwiseAbs().maxCoeff()==0.0, fmt("restart after 0.6 s, 0.6 s on: difference %.1e", (b.c.m.cq - d.c.m.cq).cwiseAbs().maxCoeff()));
}
// a body under way: found at rest with 'static rig', the sail has the same loads as on a body that stands in the apparent wind
static void test_under_way()
{
    std::cout<<"under way, strong wind"<<std::endl;
    auto in = [](bool way)
    {
        // true wind 6 m/s to (-1, 0.5), speed 3 m/s along x: apparent wind (-8.367, 2.683), 8.786 m/s from 17.79 deg
        std::string s = "gravity off\nrho_air 1.2\nbody mast mass 1e9 inertia 1e9 1e9 1e9 velocity " + std::string(way ? "3" : "0") + " 0 0\nlift_section thin frictionless\n";
        s += way ? "wind steady U 6 z_ref 10 direction 153.434949\n" : "wind steady U 8.7860726 z_ref 10 direction 162.216\n";
        return s + "sail s body mast section thin shape coral_cloth_main.txt elements 12 panels 6\nsail_cloth s Et 3e5 mass 0.3 rows 8 cols 6 boom 3e6 6 battens 4 300\n"
                   "sail_sheet r sail s body mast to -3.8 0.2 0.3 EA 3e5\nstatic rig\ntime dt 0.01 end 1\n";
    };
    double T[2], F[2], T1[2], x = 0.0;
    bool ok = true;
    for(int k=0; k<2; ++k)
    {
        run a(in(k==1), false);
        const Vec3 x0 = a.c.m.body(0).x;
        ok = ok && static_solve(a.c.m, 0.0, a.c.static_settings_for(nullptr)).converged && (a.c.m.body(0).x - x0).norm()==0.0 && a.c.m.body(0).v.x()==(k ? 3.0 : 0.0);
        a.ti.initialize(a.c.m, 0.0);
        T[k] = a.value("r_Ta");
        F[k] = a.air().norm();
        a.steps(100, 0.01);
        ok = ok && a.ok;
        T1[k] = a.value("r_Ta");
        x = a.c.m.body(0).x.x();
    }
    check(ok && std::fabs(T[1]/T[0] - 1.0) < 1e-3 && std::fabs(F[1]/F[0] - 1.0) < 1e-3, fmt("static rig: sheet %.2f N under way, %.2f N standing in the apparent wind, air %.2f and %.2f N", T[1], T[0], F[1], F[0]));
    check(ok && std::fabs(T1[1]/T[1] - 1.0) < 0.01 && std::fabs(T1[0]/T[0] - 1.0) < 0.01 && std::fabs(x - 3.0) < 1e-3, fmt("after 1 s and %.3f m: sheet %.2f N and %.2f N", x, T1[1], T1[0]));
    // a head with a chord (headboard), in a wind in which the sail flogged without the force of the turning chord on the air's mass
    std::ifstream f("/tmp/coral_cloth_main.txt");
    std::ofstream g("/tmp/coral_cloth_wide.txt");
    g.precision(12);
    std::string l;
    for(int i=0; std::getline(f, l); ++i)
    {
        std::istringstream q(l);
        const double e = i/5.0, w = (4.0 - 2.9*e)/(4.0 - 3.9*e);
        for(double a, b, c; q>>a>>b>>c;) g<<a*w<<" "<<b*w<<" "<<c<<" ";
        g<<"\n";
    }
    g.close();
    std::string w = deck(1.0, "length 1.25", "U 13");
    w.replace(w.find("coral_cloth_main"), 16, "coral_cloth_wide");
    w.replace(w.find("lift_section thin frictionless"), 30, "lift_section thin polar coral_cloth_polar.txt");
    run b(w);
    double lo = 1e30, hi = 0.0;
    const double T0 = b.value("r_Ta");
    // a push: the wind sees the sail moving
    for(int i=0; i<(int)b.c.m.cv.size(); i+=3) b.c.m.cv(i + 1) = 0.5;
    b.ti.initialize(b.c.m, 0.0);
    b.steps(100, 0.01);
    for(int i=0; i<100 && b.ok; ++i) {b.steps(1, 0.01); lo = std::min(lo, b.value("r_Ta")); hi = std::max(hi, b.value("r_Ta"));}
    check(b.ok && lo > 0.98*T0 && hi < 1.02*T0, fmt("wide head, 13 m/s, pushed at 0.5 m/s: sheet %.0f N at rest, %.0f to %.0f N in the second after", T0, lo, hi));
}
static std::string error_of(const std::string &in)
{
    std::ostringstream log;
    coral_case c;
    c.msg_out = &log;
    try {c.read_string(in, "/tmp");}
    catch(const std::exception &e) {return e.what();}
    return "";
}
static void test_input()
{
    std::cout<<"keywords"<<std::endl;
    const std::string wind = "wind steady U 5 z_ref 10 direction 154\n", sail = "sail s body mast section thin shape coral_cloth_main.txt\n", cloth = "sail_cloth s Et 3e5 mass 0.3";
    auto fails = [](const std::string &in, const std::string &msg, const std::string &what) {check(error_of(in).find(msg)!=std::string::npos, what);};
    check(error_of(deck(1.0, "")).empty(), "a sail with cloth and sheet");
    fails(head + wind + sail + cloth + "\n", "nothing holds its clew", "no sheet");
    fails(head + wind + sail + "sail_sheet r sail s body ground to 0 0 0 EA 1e5\n", "has no sail_cloth", "a sheet without cloth");
    fails(head + wind + "sail s body mast section thin root 0 0 1 tip 0 0 9 chord 2\n" + cloth + "\n", "shape", "cloth without a shape");
    fails(head + wind + sail + "sail_cloth q Et 3e5 mass 0.3\n", "unknown sail", "cloth of no sail");
    fails(head + wind + sail + cloth + " rows 4 battens 6 200 leech_fixed\n", "more battens than rows", "too many battens");
    fails(deck(1.0, "length_file coral_cloth_none.txt"), "coral_cloth_none.txt", "a table that is not there");
}
int main()
{
    files(1.0);
    files(-1.0);
    test_theory();
    test_main();
    test_jib();
    test_under_way();
    test_input();
    std::cout<<(nfail ? "FAILED" : "all passed")<<std::endl;
    return nfail;
}
