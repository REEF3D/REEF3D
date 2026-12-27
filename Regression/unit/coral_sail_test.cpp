// REEF3D::CORAL unit test of soft sails given by their shape (coral/aero/coral_sail_lattice, coral_lifting): the splines; the
// planform from the sections; the pressure over a flat and a cambered plate of large span against thin airfoil theory; the
// lattice without friction against the lifting line with the polars of thin sections (wing, sail with twist and camber, two
// sails); the pressure with measured sections: force and moment of each sail those of the lifting line, attached and stalled;
// the other tack as a mirror image, a tack with a sail that is trimmed, checkpoint; polars between two cambers; many elements; input, output shape, vtp.
// Architect: Hans Bihs
#include"coral/aero/coral_lifting.h"
#include"coral/core/coral_model.h"
#include"coral/io/coral_input.h"
#include"coral/io/coral_shape.h"
#include"coral/io/coral_vtp.h"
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
static std::string fmt(const char *f, double a, double b=0.0, double c=0.0, double d=0.0)
{
    char s[300];
    std::snprintf(s, sizeof(s), f, a, b, c, d);
    return s;
}
static const double D2R = M_PI/180.0;

static airfoil polar(double (*cl)(double), double cd, double cm)
{
    std::ostringstream o;
    o.precision(17);
    for(int a=-60; a<=60; ++a) o<<a<<" "<<cl(a*D2R)<<" "<<cd<<" "<<cm<<"\n";
    airfoil f;
    std::string msg;
    airfoil::read_string(o.str(), f, msg);
    return f;
}
// sections across z from z0 to z1: chord c0 to c1, parabolic camber m, chord turned by the twist, luff forward (+x)
static sail_sections sheet(double x0, double z0, double z1, double c0, double c1, double m, double tw0, double tw1, int ns=5, int np=7)
{
    sail_sections s(ns);
    for(int i=0; i<ns; ++i)
    {
        const double e = double(i)/(ns-1), c = c0 + e*(c1 - c0), a = (tw0 + e*(tw1 - tw0))*D2R;
        for(int j=0; j<np; ++j)
        {
            const double u = double(j)/(np-1), h = 4.0*m*u*(1.0 - u);
            const double x = 0.25*c - u*c, y = h*c;
            s[i].push_back(Vec3(x0 + x*std::cos(a) - y*std::sin(a), x*std::sin(a) + y*std::cos(a), z0 + e*(z1 - z0)));
        }
    }
    return s;
}
struct rig
{
    model m;
    std::shared_ptr<wind_inflow> w;
    rig(const Vec3 &U) {rigid_body b; b.name = "b"; b.mass = 1.0; b.inertia = Mat3::Identity(); m.add_body(b); w = std::make_shared<uniform_inflow>(U);}
};
static lifting_surface soft(const std::string &n, const sail_sections &s, const lifting_section &q, int ne, int np)
{
    lifting_surface d;
    d.name = n; d.body = 0; d.shape = s; d.section = q; d.n = ne; d.panels = np;
    return d;
}
static Vec3 sum(const sail_sheet &o)
{
    Vec3 F = Vec3::Zero();
    for(size_t i=0; i<o.dp.size(); ++i) F += o.dp[i]*o.area[i]*o.normal[i];
    return F;
}
static Vec3 vortices(const sail_sheet &o)
{
    Vec3 F = Vec3::Zero();
    for(const Vec3 &f : o.force) F += f;
    return F;
}

static void test_shape()
{
    std::cout<<"splines, planform"<<std::endl;
    std::vector<double> x = {0.0, 0.15, 0.4, 0.55, 0.8, 1.0}, y, u, z;
    auto f = [](double a) {return 0.3 - a + 2.0*a*a - 1.7*a*a*a;};
    for(double a : x) y.push_back(f(a));
    for(int i=0; i<=20; ++i) u.push_back(i/20.0);
    double e = 0.0;
    z = chord_spline(x, y, u);
    for(int i=0; i<=20; ++i) e = std::max(e, std::fabs(z[i] - f(u[i])));
    check(e < 1e-13, fmt("a cubic by the chord's spline (%.0e)", e));
    z = span_spline({0.0, 1.0, 2.0, 3.0}, {0.0, 0.0, 1.0, 1.0}, {0.5, 1.5, 2.5});
    check(z[0]==0.0 && std::fabs(z[1] - 0.5) < 1e-14 && z[2]==1.0, "no overshoot along the span");

    rig r(Vec3(-10.0, 0.0, 0.0));
    lifting_system s(r.w, 1.2, image_plane::none, 0.0, "s");
    lifting_section q;
    q.af = polar([](double a) {return 2.0*M_PI*a;}, 0.0, 0.0);
    s.add(r.m, soft("a", sheet(1.0, 2.0, 12.0, 3.0, 1.0, 0.1, 10.0, -5.0), q, 10, 8));
    const lifting_surface &d = s.surface(0);
    check((d.root - Vec3(1, 0, 2)).norm() < 1e-9 && (d.tip - Vec3(1, 0, 12)).norm() < 1e-9 && std::fabs(d.chord.front() - 3.0) < 1e-9
          && std::fabs(d.chord.back() - 1.0) < 1e-9 && std::fabs(d.twist.front() - 10.0*D2R) < 1e-9 && std::fabs(d.twist.back() + 5.0*D2R) < 1e-9,
          "quarter-chord line, chord and twist from the sections");
    const std::vector<Vec3> p = s.cloth(r.m, 0, 0.0);
    check(p.size()==11*9 && std::fabs(p[4].y() - (0.1*3.0*std::cos(10*D2R) - 0.25*3.0*std::sin(10*D2R))) < 1e-9, "the cloth goes through the points");
    const std::vector<Vec3> t = s.cloth(r.m, 0, 0.3);
    const Vec3 v = p[4] - Vec3(1, 0, 2);
    check((t[4] - Vec3(1, 0, 2) - Vec3(v.x()*std::cos(0.3) - v.y()*std::sin(0.3), v.x()*std::sin(0.3) + v.y()*std::cos(0.3), v.z())).norm() < 1e-9,
          "it turns with the sheet about the quarter-chord line");
}

static void test_plate()
{
    std::cout<<"pressure in plane flow"<<std::endl;
    // span 400 chords: the middle strip; onset at 4 deg to a flat plate, along the chord of a parabola of 5 %
    for(int k=0; k<2; ++k)
    {
        const double a = k ? 0.0 : 4.0*D2R, m = k ? 0.05 : 0.0;
        rig r(Vec3(-10.0*std::cos(a), 10.0*std::sin(a), 0.0));
        lifting_system s(r.w, 1.2, image_plane::none, 0.0, "s");
        lifting_section q;
        q.af = polar([](double x) {return 2.0*M_PI*x;}, 0.0, 0.0);
        s.add(r.m, soft("a", sheet(0.0, -200.0, 200.0, 1.0, 1.0, m, 0.0, 0.0, 3, 9), q, 21, 20));
        s.initialize(r.m, 0.0);
        std::vector<sail_sheet> o;
        s.pressures(r.m, 0.0, o, false);
        // circulation of the panels against the integral of gamma/U = 2 a sqrt((1-x)/x) + 8 m sqrt(x (1-x))
        double cl = 0.0, e = 0.0;
        for(int j=0; j<20; ++j)
        {
            auto I = [&](double x)
            {
                const double t = std::acos(1.0 - 2.0*x);
                return a*(t + std::sin(t)) + 2.0*m*(t - 0.5*std::sin(2.0*t));
            };
            const double g = -o[0].gamma[10*20 + j]/10.0;      // lift to port: against s x x_c
            cl += 2.0*g;
            if(j > 1 && j < 18) e = std::max(e, std::fabs(g - (I((j+1)/20.0) - I(j/20.0))));
        }
        const double ex = 2.0*M_PI*(a + 2.0*m);
        e *= 2.0*20.0/ex;
        check(std::fabs(cl/ex - 1.0) < 0.01 && e < 0.09, fmt(k ? "parabolic camber 5 %%: cl %.4f (thin airfoil %.4f), pressure from 10 to 90 %% of the chord within %.1f %% of its mean"
                                                                : "flat plate at 4 deg: cl %.4f (thin airfoil %.4f), pressure from 10 to 90 %% of the chord within %.1f %% of its mean", cl, ex, 100.0*e));
    }
}

static void test_lattice()
{
    std::cout<<"without friction: lattice and lifting line"<<std::endl;
    // thin sections: cl = 2 pi sin(alpha + 2 m), the lift slope and the zero lift angle of a parabola of 0 and 8 %
    lifting_section q;
    q.family = {{0.0, polar([](double a) {return 2.0*M_PI*std::sin(a);}, 0.0, 0.0)}, {0.08, polar([](double a) {return 2.0*M_PI*std::sin(a + 0.16);}, 0.0, 0.0)}};
    q.af = q.family.front().second;
    q.flip = true;
    for(int k=0; k<3; ++k)
    {
        rig r(Vec3(-10.0*std::cos(20*D2R), 10.0*std::sin(20*D2R), 0.0));
        lifting_system s(r.w, 1.2, k ? image_plane::wall : image_plane::none, 0.0, "s");
        if(k==0) s.add(r.m, soft("a", sheet(0.0, 0.0, 6.0, 1.0, 1.0, 0.0, -14.0, -14.0, 3), q, 24, 10));
        else s.add(r.m, soft("a", sheet(0.0, 1.0, 13.0, 4.0, 0.8, 0.08, -2.0, -8.0), q, 24, 10));
        if(k==2) s.add(r.m, soft("b", sheet(3.5, 1.0, 11.0, 3.0, 0.3, 0.08, -8.0, -16.0), q, 24, 10));
        s.initialize(r.m, 0.0);
        lifting_system::result a;
        s.solve(r.m, 0.0, a);
        std::vector<sail_sheet> o;
        s.pressures(r.m, 0.0, o, false);
        Vec3 L = Vec3::Zero(), V = Vec3::Zero();
        for(size_t i=0; i<o.size(); ++i) {L += a.s[i].F; V += vortices(o[i]);}
        const double lift = L.dot(Vec3(std::sin(20*D2R), std::cos(20*D2R), 0)), lv = V.dot(Vec3(std::sin(20*D2R), std::cos(20*D2R), 0));
        check(std::fabs(lv/lift - 1.0) < 0.04, fmt(k==0 ? "wing of aspect ratio 6: lift %.1f N, lifting line %.1f N" : k==1 ? "a cambered, twisted sail over the water: %.1f N, %.1f N"
                                                          : "jib and main: %.1f N, %.1f N", lv, lift));
    }
}

static void test_pressure()
{
    std::cout<<"with sections: the pressure has the loads of the lifting line"<<std::endl;
    auto cl = [](double a) {const double x = a/D2R; return x < -15 ? -0.6 : x < 12 ? 0.9 + 0.09*x : 1.98 - 0.06*(x - 12) < 0.9 ? 0.9 : 1.98 - 0.06*(x - 12);};
    lifting_section q;
    q.af = polar(cl, 0.03, -0.2);
    q.flip = true;
    double Fy[3] = {0.0, 0.0, 0.0};
    std::vector<double> dp0;
    for(int k=0; k<3; ++k)
    {
        const double side = k==1 ? -1.0 : 1.0, b = (k==2 ? 60.0 : 25.0)*D2R;       // the other tack; far out: stalled
        rig r(Vec3(-10.0*std::cos(b), side*10.0*std::sin(b), 0.0));
        lifting_system s(r.w, 1.2, image_plane::wall, 0.0, "s");
        lifting_surface A = soft("a", sheet(0.0, 1.0, 13.0, 4.0, 0.8, 0.1, -10.0, -18.0), q, 20, 10);
        s.add(r.m, A);
        s.initialize(r.m, 0.0);
        lifting_system::result a;
        s.solve(r.m, 0.0, a);
        std::vector<sail_sheet> o;
        s.pressures(r.m, 0.0, o);
                double e = 0.0, em = 0.0, big = 0.0;
        for(int i=0; i<20; ++i)
        {
            const double q = 80.0*0.5*(1.0 - std::cos(M_PI*(i + 0.5)/20));     // the twist at its 81 stations
            const int l = (int)q;
            const std::vector<double> &tw = s.surface(0).twist;
            const double w = side*(tw[l] + (q - l)*(tw[l+1] - tw[l])), c = std::cos(w), t = std::sin(w);
            const Vec3 n(-t, c, 0.0);
            double N = 0.0, M = 0.0;
            for(int j=0; j<10; ++j)
            {
                const int h = i*10 + j;
                const double f = o[0].dp[h]*o[0].area[h]*o[0].normal[h].dot(n);
                N += f;
                M += f*(o[0].centre[h] - a.P[i]).dot(Vec3(c, t, 0));
            }
            big = std::max(big, std::fabs(a.F[i].dot(n)));
            e = std::max(e, std::fabs(N - a.F[i].dot(n)));
            em = std::max(em, std::fabs(M - a.M[i].z()));
        }
        check(a.converged && e < 1e-9*big && em < 1e-3*big, fmt(k==2 ? "stalled: the strips' normal force within %.0e, moment %.0e of the largest force" :
              "attached: the strips' normal force within %.0e, moment %.0e of the largest force", e/big, em/big));
        Fy[k] = sum(o[0]).y();
        if(k==0) dp0 = o[0].dp;
        if(k==1)
        {
            double d = 0.0, m = 0.0;
            for(size_t h=0; h<dp0.size(); ++h) {d = std::max(d, std::fabs(dp0[h] + o[0].dp[h])); m = std::max(m, std::fabs(dp0[h]));}
            check(std::fabs(Fy[0] + Fy[1]) < 1e-9*std::fabs(Fy[0]) && d < 1e-9*m, "the other tack: the mirror image");
        }
    }
}

static void test_tack()
{
    std::cout<<"through the wind"<<std::endl;
    lifting_section q;
    q.af = polar([](double a) {return std::clamp(1.0 + 4.0*a, -0.4, 1.9);}, 0.03, -0.2);
    q.flip = true;
    // the wind turns from port over the bow to starboard; trimmed to 9 deg: the same forces on both sides, the mean chord at the incidence
    rig r(Vec3(-8.0, -4.0, 0.0));
    struct turning : wind_inflow
    {
        Vec3 velocity(const Vec3&, double t) const override {const double a = (30.0 - 6.0*std::min(t, 10.0))*D2R; return Vec3(-9.0*std::cos(a), -9.0*std::sin(a), 0.0);}
        double hub_speed(double) const override {return 9.0;}
    };
    r.w = std::make_shared<turning>();
    lifting_system s(r.w, 1.2, image_plane::wall, 0.0, "s");
    lifting_surface A = soft("a", sheet(0.0, 1.0, 13.0, 4.0, 0.8, 0.1, -10.0, -18.0), q, 16, 8);
    A.control.kind = lifting_control::incidence;
    A.control.value = 9.0*D2R;
    A.control.rate = 20.0*D2R;
    s.add(r.m, A);
    s.initialize(r.m, 0.0);
    lifting_system::result a, b;
    s.solve(r.m, 0.0, a);
    const std::vector<Vec3> p = s.cloth(r.m, 0, s.control(0));
    bool ok = a.converged;
    double big = 0.0;
    for(int i=1; i<=400; ++i)
    {
        s.solve(r.m, 0.05*i, b);
        ok = ok && b.converged;
        big = std::max(big, b.s[0].F.norm());
        s.commit(r.m, 0.05*i, 0.05);
    }
    s.solve(r.m, 20.0, b);
    const std::vector<Vec3> w = s.cloth(r.m, 0, s.control(0));
    double e = 0.0;
    for(size_t i=0; i<p.size(); ++i) e = std::max(e, (p[i] - Vec3(w[i].x(), -w[i].y(), w[i].z())).norm());
    check(ok && e < 1e-6 && std::fabs(a.s[0].F.y() + b.s[0].F.y()) < 1e-5*std::fabs(a.s[0].F.y()) && std::fabs(a.s[0].F.x() - b.s[0].F.x()) < 1e-5*a.s[0].F.x(),
          fmt("the mirror image afterwards: drive %.1f and %.1f N, side %.1f and %.1f N", a.s[0].F.x(), b.s[0].F.x(), a.s[0].F.y(), b.s[0].F.y()));
    check(std::fabs(std::fabs(a.s[0].alpha) - 9.0*D2R) < 1e-9 && std::fabs(std::fabs(b.s[0].alpha) - 9.0*D2R) < 1e-6 && big < 3.0*a.s[0].F.norm(),
          fmt("mean chord at 9 deg on both; the largest force on the way %.2f times", big/a.s[0].F.norm()));
    // restart: the side goes with it
    std::vector<double> st;
    s.save_state(st);
    lifting_system z(r.w, 1.2, image_plane::wall, 0.0, "s");
    z.add(r.m, A);
    size_t k = 0;
    const bool l = z.load_state(st, k);
    lifting_system::result c;
    z.solve(r.m, 20.0, c);
    check(l && k==st.size() && (c.s[0].F - b.s[0].F).norm() < 1e-9*b.s[0].F.norm(), "from a checkpoint");
}

static void test_family()
{
    std::cout<<"polars between two cambers, many elements"<<std::endl;
    lifting_section q;
    q.flip = true;
    auto c0 = [](double a) {const double y = 2.0*M_PI*std::sin(a); return std::clamp(y, -0.8, 0.8);};
    auto c1 = [](double a) {return a < 0.0 ? 1.2 + 4.0*a : std::min(1.2 + 3.0*a, 2.0);};
    q.family = {{0.0, polar(c0, 0.02, 0.0)}, {0.12, polar(c1, 0.06, -0.3)}};
    q.af = q.family.front().second;
    const airfoil_coef a = q.with_camber(0.03).coef(5*D2R, 0.0);
    check(std::fabs(a.cl - (0.75*c0(5*D2R) + 0.25*c1(5*D2R))) < 1e-12 && std::fabs(a.cd - 0.03) < 1e-12 && std::fabs(a.cm + 0.075) < 1e-12, "3 % between 0 and 12 %");
    check(std::fabs(q.with_camber(0.2).coef(5*D2R, 0.0).cl - c1(5*D2R)) < 1e-12, "beyond the last one: that one");
    // a sail with a foot of 4.5 m chord over narrow elements: before the start with a linear angle of attack the first
    // solution was lost from some 30 elements on
    double F = 0.0;
    for(int n : {20, 40, 56})
    {
        rig r(Vec3(-7.0*std::cos(38*D2R), 7.0*std::sin(38*D2R), 0.0));
        lifting_system s(r.w, 1.2, image_plane::wall, 0.0, "s");
        sail_sections j = sheet(4.0, 1.2, 11.5, 4.7, 0.1, 0.13, -8.0, -28.0, 6, 6), m = sheet(0.0, 2.5, 14.5, 4.4, 0.15, 0.08, -4.0, -18.0, 6, 6);
        for(Vec3 &p : j.front()) p.y() = p.y() - 4.7*0.13*4.0*((5.2 - p.x())/4.7)*(1.0 - (5.2 - p.x())/4.7);       // nearly flat foot
        s.add(r.m, soft("jib", j, q, n, 6));
        s.add(r.m, soft("main", m, q, n, 6));
        s.initialize(r.m, 0.0);
        lifting_system::result a;
        s.solve(r.m, 0.0, a);
        const double f = a.s[0].F.norm() + a.s[1].F.norm();
        if(n==20) F = f;
        check(a.converged && std::fabs(f/F - 1.0) < 0.01, fmt("jib and main with %.0f elements each: %.1f N", n, f));
    }
}

static void write(const std::string &f, const std::string &s) {std::ofstream o(f); o<<s;}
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
    std::cout<<"input and output"<<std::endl;
    write("/tmp/coral_sail_p0.txt", "-20 -0.8 0.2 0\n0 0 0.02 0\n20 0.8 0.2 0\n");
    write("/tmp/coral_sail_p1.txt", "-20 -0.2 0.3 -0.1\n0 1.2 0.05 -0.3\n20 2 0.3 -0.35\n");
    std::ostringstream o;
    o<<"# foot to head\n";
    for(const auto &s : sheet(0.0, 1.0, 13.0, 4.0, 0.8, 0.1, -10.0, -20.0)) {for(const Vec3 &p : s) o<<p(0)<<" "<<p(1)<<" "<<p(2)<<" "; o<<"\n";}
    write("/tmp/coral_sail_shape.txt", o.str());
    write("/tmp/coral_sail_bad.txt", "0 0 0 1 0 0\n");
    const std::string base = "rho_air 1.2\nwind steady U 8 z_ref 10 direction 150\nbody b mass 1 inertia 1 1 1\nlift_section c polars 0 coral_sail_p0.txt 0.12 coral_sail_p1.txt flip\n"
                             "lift_section w polar coral_sail_p0.txt\n";
    const std::string sail = "sail s body b section c shape coral_sail_shape.txt elements 12 panels 8";
    std::ostringstream log;
    coral_case c;
    c.msg_out = &log;
    c.read_string(base + sail + "\n", "/tmp");
    c.m.initialize(0.0);
    shape_mesh sh;
    structure_shape(c.m, 0.0, sh);
    int blades = 0;
    for(int q : sh.part) blades += q==shape_mesh::blade;
    check(blades==2*12*8, "the cloth in the output shape");
    check(write_vtp(c.m, "/tmp/coral_sail.vtp"), "vtp written");
    std::ifstream in("/tmp/coral_sail.vtp");
    const std::string v((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    check(v.find("NumberOfPolys=\"96\"")!=std::string::npos && v.find("sail_pressure")!=std::string::npos, "with the pressure over it");
    check(error_of(base + sail + " chord 2\n").find("no 'chord'")!=std::string::npos, "shape and chord");
    check(error_of(base + "sail s body b section c root 0 0 1 tip 0 0 9 chord 2\n").find("need a sail with 'shape'")!=std::string::npos, "polars of cambers without a shape");
    check(error_of(base + "sail s body b section w shape coral_sail_bad.txt\n").find("three points or more")!=std::string::npos, "a section of two points");
    check(error_of(base + "sail s body b section w root 0 0 1 tip 0 0 9 chord 2 panels 8\n").find("go with 'shape'")!=std::string::npos, "panels without a shape");
    check(error_of(base + "lift_section d polars 0.1 coral_sail_p0.txt 0.05 coral_sail_p1.txt\n").find("must increase")!=std::string::npos, "cambers that fall");
    check(error_of(base + "foil f body b section w shape coral_sail_shape.txt\n").find("shape is for sails")!=std::string::npos, "a foil");
}

int main()
{
    test_shape();
    test_plate();
    test_lattice();
    test_pressure();
    test_tack();
    test_family();
    test_input();
    std::cout<<(nfail ? "FAILED: " + std::to_string(nfail) : std::string("all passed"))<<std::endl;
    return nfail ? 1 : 0;
}
