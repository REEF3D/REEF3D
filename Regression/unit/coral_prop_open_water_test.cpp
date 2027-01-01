// REEF3D::CORAL unit test of thrust and power in open water (coral/prop/coral_prop_viscous.cpp, 'performance'): the angle at which a laminar layer leaves the nose of
// a parabola; the suction of a nose against the pressure on the section; the vortex that takes the place of what is lost, its direction and torque; the friction of a
// screw without load against Blasius and a turbulent plate, rough blades; the narrowing of the wake against the momentum of a disc; the loss of lift
// against blades turned by the same angle and against the sections alone; in time the same as steady, restart; what
// is off changes nothing; the input: errors, the revolutions and the power for a thrust.
// Author: Ahmet Soydan
#include"coral/core/coral_model.h"
#include"coral/core/coral_parallel.h"
#include"coral/io/coral_coupling.h"
#include"coral/io/coral_input.h"
#include"coral/io/coral_runner.h"
#include"coral/prop/coral_prop_flow.h"
#include<algorithm>
#include<array>
#include<cmath>
#include<cstdio>
#include<fstream>
#include<functional>
#include<iostream>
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
static std::string fmt(const char *f, double a, double b=0.0, double c=0.0, double d=0.0, double e=0.0)
{
    char s[300];
    std::snprintf(s, sizeof(s), f, a, b, c, d, e);
    return s;
}
static bool throws(const std::function<void()> &f, const std::string &word)
{
    try {f();} catch(const std::exception &e) {return std::string(e.what()).find(word) != std::string::npos;}
    return false;
}
static prop_geometry read(const std::string &file)
{
    prop_geometry g;
    std::string msg;
    if(!g.read(file, msg)) throw std::runtime_error(msg);
    return g;
}
static prop_geometry e779a() {return read("coral_prop_e779a.txt");}

// Z blades of constant pitch P/D without camber, NACA four-digit sections of the thickness t; back: how far the tip lies behind the root along the helix, over D; D = 1 m;
// less: angle [rad] at r/D by which the sections are turned out of that pitch
static prop_geometry screw(int Z, double P, double t, double chord, double back=0.0, const std::function<double(double)> &less={})
{
    const std::string file = "coral_prop_open_water_screw.txt";
    std::ofstream o(file);
    o << "name screw\ndiameter 1\nblades " << Z << "\nrotation right\noffset_unit 1\nsharp 0.95\nhub -0.45 0 -0.44 0.02 -0.41 0.045 -0.36 0.07 -0.3 0.088 -0.24 0.097 -0.18 0.1 0 0.1 1 0.1 1.3 0.085 1.45 0.04 1.5 0\nstations";
    std::vector<double> x;
    for(int i = 0; i <= 24; ++i) x.push_back(0.5*(1.0 - std::cos(M_PI*i/24.0)));
    for(double q : x) o << " " << q;
    for(double r : {0.2, 0.4, 0.6, 0.8, 0.9, 0.95, 0.98, 0.998})
    {
        const double c = chord*(r > 0.9 ? std::sqrt((1.0 - r)/0.1) : 1.0);
        const double P1 = less ? M_PI*r*std::tan(std::atan(P/(M_PI*r)) - less(0.5*r)) : P;
        o << "\nsection " << r << " " << P1 << " " << c << " " << 0.5*c - back*(r - 0.2)/0.8 << " 0";
        for(int s : {1, -1})
        {
            o << (s > 0 ? "\n  back" : "\n  face");
            for(double q : x) o << " " << s*t*c*5.0*(0.2969*std::sqrt(q) - 0.126*q - 0.3516*q*q + 0.2843*q*q*q - 0.1036*q*q*q*q);
        }
    }
    o << "\n";
    o.close();
    const prop_geometry g = read(file);
    std::remove(file.c_str());
    return g;
}

// ---- the nose

// a laminar layer on a parabola at the angle a, U = (x + a)/sqrt(1 + x^2) (x: over the root of 2 radius x length, lengths over the radius): does its friction vanish?
static bool leaves(double a)
{
    const int N = 200;
    const double h = 9.0/N;
    std::vector<double> f(N + 1), g(N + 1), f1, g1, A(N + 1), B(N + 1), C(N + 1), D(N + 1), q(N + 1);
    for(int i = 0; i <= N; ++i) {g[i] = 1.0 - std::exp(-1.2*i*h); f[i] = i*h - g[i]/1.2;}
    f1 = f;
    g1 = g;
    double x = -a, s = 0.0;
    for(int k = 0; x < 12.0; ++k)
    {
        const double d = k ? 0.002*std::max(1.0, 4.0*std::fabs(x - 2.0) - 2.0) : 0.0, x1 = x + d, s1 = s + 0.5*d*(std::sqrt(1.0 + x*x) + std::sqrt(1.0 + x1*x1));
        x = x1;
        const double w = 1.0 + x*x, U = (x + a)/std::sqrt(w), dU = (w - x*(x + a))/(w*w), m = k ? s1/U*dU : 1.0, b = 0.5*(1.0 + m), e = k ? s1/(s1 - s) : 0.0;
        s = s1;
        double change = 1.0;
        for(int it = 0; it < 60 && change > 1e-9; ++it)
        {
            B[0] = 1.0; C[0] = D[0] = A[N] = 0.0; B[N] = D[N] = 1.0;
            for(int i = 1; i < N; ++i)
            {
                const double F = b*f[i] + e*(f[i] - f1[i]);
                A[i] = 1.0/(h*h) - 0.5*F/h;
                C[i] = 1.0/(h*h) + 0.5*F/h;
                B[i] = -2.0/(h*h) - 2.0*m*g[i] - e*(2.0*g[i] - g1[i]);
                D[i] = -m - m*g[i]*g[i] - e*g[i]*g[i];
            }
            for(int i = 1; i <= N; ++i) {const double r = A[i]/B[i - 1]; B[i] -= r*C[i - 1]; D[i] -= r*D[i - 1];}
            q[N] = D[N]/B[N];
            for(int i = N - 1; i >= 0; --i) q[i] = (D[i] - C[i]*q[i + 1])/B[i];
            change = 0.0;
            for(int i = 0; i <= N; ++i) {change = std::max(change, std::fabs(q[i] - g[i])); g[i] = q[i];}
            for(int i = 1; i <= N; ++i) f[i] = f[i - 1] + 0.5*h*(g[i] + g[i - 1]);
            if(!(change < 1e3)) return true;
        }
        if(change > 1e-9 || 4.0*g[1] - g[2] < 0.0) return true;
        f1 = f;
        g1 = g;
    }
    return false;
}

static void test_nose()
{
    std::cout<<"the nose of a section"<<std::endl;
    double lo = 1.0, hi = 1.3;
    for(int i = 0; i < 8; ++i) {const double a = 0.5*(lo + hi); (leaves(a) ? hi : lo) = a;}
    check(std::fabs(0.5*(lo + hi)/1.1556 - 1.0) < 0.01, fmt("a laminar layer leaves a parabola from the angle %.3f on (1.1556)", 0.5*(lo + hi)));

    // blades without camber: the force along the chord is the suction of the nose alone
    const prop_geometry g = screw(3, 1.0, 0.015, 0.08);
    prop_settings s;
    s.nc = 90; s.ns = 9; s.nh = 6;              // the nose is thin: with 30 panels the pressures have 0.6 of its suction
    s.align = 3; s.tol = 0.0;                   // as many wakes in all runs
    const double n = 10.0;
    const prop_geometry swept = screw(3, 1.0, 0.03, 0.08, 0.5);
    for(double J : {0.6, 1.3, -0.6})            // < 0: the swept blades
    {
        const bool b = J < 0.0;
        const prop_geometry &h = b ? swept : g;
        propeller p(h, s);
        p.steady(std::fabs(J)*n, n);
        double e = 0.0, side = 0.0, least = 1e9, angle = 0.0, sweep = 1.0;
        for(int j = 2; j < 7; ++j)
        {
            const prop_grid &q = p.flow().blade();
            const Vec3 c = (q.at(0, j) + q.at(0, j + 1) - q.at(s.nc, j) - q.at(s.nc, j + 1)).normalized();
            double F = 0.0;
            for(int i = 0; i < 2*s.nc; ++i) {const int k = i*s.ns + j; F -= s.rho*p.flow().pressure(k, 0)*p.flow().panel()[k].a.dot(c);}
            Vec3 f, m;
            const propeller::nose a = p.leading_edge(j, 0, &f, &m);
            e = std::max(e, std::fabs(-F/(a.held + a.lost)/(q.at(s.nc, j + 1) - q.at(s.nc, j)).normalized().cross(c).norm() - 1.0));
            side = std::max(side, std::fabs(a.lost) + f.norm() + m.norm());
            least = std::min(least, a.load);
            // its load by the suction; nose radius of these sections 1.1019 t^2 c
            const Vec3 l = p.flow().blade().at(s.nc, j + 1) - p.flow().blade().at(s.nc, j), x = 0.5*(p.flow().blade().at(s.nc, j + 1) + p.flow().blade().at(s.nc, j));
            const double ua2 = (a.held + a.lost)/(M_PI*s.rho*l.norm()), across = l.normalized().cross(c).norm(), W = n*std::hypot(2.0*M_PI*std::hypot(x(1), x(2)), J)*across, t = b ? 0.03 : 0.015;
            angle = std::max(angle, std::fabs(std::sqrt(2.0*ua2/(1.1019*t*t*0.08))/W/a.load - 1.0));
            sweep = std::min(sweep, across);
        }
        // at J 1.3 the pressures have more with every refinement: 60 panels 23 %, 90 11 % apart
        check(e < 0.12 && side == 0.0 && least > 1.1556 && angle < 0.15 && (!b || sweep < 0.85), fmt("J %.1f, cosine of the sweep %.2f: suction by the strength at the nose and by the pressure along the chord %.1f %% apart, angle %.1f %%; nothing lost without 'edge'", std::fabs(J), sweep, 100.0*e, 100.0*angle));
    }

    s.nc = 30;
    // what is beyond the limit turns normal to the blade: more thrust and torque on the back, less on the face
    prop_settings t = s;
    t.edge = 1.1556;
    for(double J : {0.6, 1.3})
    {
        propeller p(g, s), q(g, t);
        p.steady(J*n*g.D, n);
        q.steady(J*n*g.D, n);
        const prop_load_sum a = p.blade(0), b = q.blade(0);
        Vec3 F = Vec3::Zero(), M = Vec3::Zero();
        double e = 0.0, h = 0.0;
        for(int j = 0; j < s.ns; ++j)
        {
            Vec3 f, m;
            const propeller::nose c = q.leading_edge(j, 0, &f, &m);
            F += f;
            M += m;
            if(c.load <= t.edge) {e = std::max(e, f.norm()); continue;}
            // as much across the edge as the nose loses; it holds that of the limit
            const Vec3 l = (q.flow().blade().at(s.nc, j + 1) - q.flow().blade().at(s.nc, j)).normalized();
            e = std::max({e, std::fabs(f.norm()/(std::sqrt(2.0)*c.lost) - 1.0), std::fabs(f.dot(l))/f.norm()});
            h = std::max(h, std::fabs(c.held/(c.held + c.lost)*std::pow(c.load/t.edge, 2) - 1.0));
        }
        const double sign = J < 1.0 ? -1.0 : 1.0;                       // thrust is against x
        check(e < 1e-9 && h < 1e-9 && (b.F - a.F - F).norm() < 1e-9*F.norm() && (b.M - a.M - M).norm() < 1e-9*M.norm() && (b.Fe - F).norm() < 1e-9*F.norm() && sign*F(0) > 0.0
              && std::fabs(q.KT_potential()/p.KT_potential() - 1.0) < 1e-12 && std::fabs(q.KT() - p.KT() + 3.0*F(0)/(s.rho*n*n)) < 1e-9,
              fmt("J %.1f: the vortex adds KT %+.4f and 10 KQ %+.4f to %.4f, %.4f", J, q.KT() - p.KT(), 10.0*(q.KQ() - p.KQ()), p.KT(), 10.0*p.KQ()));
        check((q.KQ() - p.KQ())*(J < 1.0 ? 1.0 : -1.0) > 0.0 || J > 1.0, "the torque grows with it when it drives");
    }
}

// ---- friction

static void test_friction()
{
    std::cout<<"friction by the boundary layers"<<std::endl;
    // no load: a screw that advances by its pitch
    const prop_geometry g = screw(2, 1.0, 0.02, 0.15);
    prop_settings s;
    s.nc = 30; s.ns = 10; s.nh = 6; s.layers = true;
    const double n = 2.0, J = 1.0;
    auto drag = [&](double Re, double trip, double rough)
    {
        // Re at 0.7 R; friction of a strip there over 1/2 rho W^2 and both sides
        const double W = n*std::hypot(0.7*M_PI, J);
        s.nu = W*0.15/Re;
        s.trip = trip;
        s.roughness = rough;
        propeller p(g, s);
        p.steady(J*n, n);
        int j = 0;
        while(j < s.ns - 1 && std::hypot(p.flow().panel()[(size_t)s.nc*s.ns + j].c(1), p.flow().panel()[(size_t)s.nc*s.ns + j].c(2)) < 0.33) ++j;
        const Vec3 &c = p.flow().panel()[(size_t)s.nc*s.ns + j].c;
        const double r = std::hypot(c(1), c(2)), w = n*std::hypot(2.0*M_PI*r, J);
        double D = 0.0, S = 0.0;
        for(int i = 0; i < 2*s.nc; ++i) {const int k = i*s.ns + j; const double v = p.flow().velocity(k, 0).norm(); D += p.drag(j)*v*v*p.flow().panel()[k].S; S += p.flow().panel()[k].S;}
        return std::vector<double>{D/(w*w*S), w*0.15/s.nu, p.KT(), std::fabs(p.KT_potential()), p.KQ()};
    };
    const std::vector<double> a = drag(1.0e5, -1.0, 0.0), b = drag(3.0e6, 0.0, 0.0), c = drag(3.0e6, -1.0, 0.0), d = drag(3.0e6, 0.0, 1.0e-4);
    const double blasius = 1.328/std::sqrt(a[1]), plate = 0.455/std::pow(std::log10(b[1]), 2.58), rough = std::pow(1.89 + 1.62*std::log10(0.15/1.0e-4), -2.5);
    check(a[3] < 2e-3 && a[2] < 0.0 && a[4] > 0.0 && std::fabs(a[0]/blasius - 1.0) < 0.08, fmt("laminar, Re %.3g: %.5f, Blasius %.5f", a[1], a[0], blasius));
    check(std::fabs(b[0]/plate - 1.0) < 0.12, fmt("turbulent from the nose on, Re %.3g: %.5f, Schlichting's plate %.5f", b[1], b[0], plate));
    check(c[0] < 0.9*b[0] && c[0] > 1.328/std::sqrt(c[1]), fmt("laminar at first: %.5f", c[0]));
    // thick sections: the friction counts more where the water is fast. NACA 0012 at zero lift, turbulent, Re 6e6: cd 0.0081 (Ladson, NASA TM 4074, tripped)
    {
        const prop_geometry h = screw(2, 1.0, 0.12, 0.08);
        const double W = n*std::hypot(0.7*M_PI, J);
        prop_settings t = s;
        t.nu = W*0.08/6.0e6;
        t.trip = 0.0;
        t.roughness = 0.0;
        propeller p(h, t);
        p.steady(J*n, n);
        const int j = 5;
        const prop_grid &q = p.flow().blade();
        const Vec3 x = 0.5*(q.at(s.nc, j) + q.at(s.nc, j + 1));
        const double w = n*std::hypot(2.0*M_PI*std::hypot(x(1), x(2)), J), span = (q.at(s.nc, j + 1) - q.at(s.nc, j)).norm();
        const Vec3 c = (q.at(0, j) + q.at(0, j + 1) - q.at(s.nc, j) - q.at(s.nc, j + 1)).normalized();
        double D = 0.0;
        for(int i = 0; i < 2*s.nc; ++i) {const int k = i*s.ns + j; const Vec3 &v = p.flow().velocity(k, 0); D += p.drag(j)*v.norm()*v.dot(c)*p.flow().panel()[k].S;}
        const double cd = D/(w*w*0.08*span);
        check(std::fabs(cd/0.0081 - 1.0) < 0.1, fmt("NACA 0012, Re %.2g: cd %.5f (0.0081)", w*0.08/t.nu, cd));
    }
    check(std::fabs(d[0]/rough - 1.0) < 0.08 && d[0] > 1.2*b[0], fmt("sand of 1e-4 m: %.5f, ITTC 1978 %.5f without the thickness", d[0], rough));
}

// ---- the wake

static void test_contraction()
{
    std::cout<<"the wake becomes narrower"<<std::endl;
    // many blades, a light and a heavy load: momentum of a disc, r/R far behind = root of (1 + a)/(1 + 2 a), a = (root(1 + CT) - 1)/2
    const prop_geometry g = screw(6, 1.1, 0.03, 0.12);
    prop_settings s;
    s.nc = 16; s.ns = 12; s.nh = 5; s.contract = true;
    propeller p(g, s);
    const double n = 10.0;
    double last = 1.0, e = 0.0;
    std::string o;
    bool less = true;
    for(double J : {1.0, 0.8, 0.6})
    {
        p.steady(J*n, n);
        const double CT = 8.0*p.KT()/(M_PI*J*J)/(1.0 - 0.04), a = 0.5*(std::sqrt(1.0 + CT) - 1.0);                     // the disc without the hub
        const double far = std::sqrt(0.04 + 0.96*(1.0 + a)/(1.0 + 2.0*a)), r = p.wake_radius(s.ns, 3.0*2.0*M_PI), q = p.wake_radius(s.ns, 0.5);
        less = less && r < last && q < 1.0 && q > r && r > far;                 // a disc has the same load everywhere, blades have less at the ends
        last = r;
        // what the water of the narrow wake has gained is the thrust
        const prop_grid &w = p.flow().wake();
        double T = 0.0, T1 = 0.0;
        for(int j = 0; j < s.ns; ++j)
        {
            auto area = [&](int i) {const Vec3 &a = w.at(i, j), &b = w.at(i, j + 1); return M_PI*(b(1)*b(1) + b(2)*b(2) - a(1)*a(1) - a(2)*a(2));};
            const double V = J*n, u = std::sqrt(V*V + 2.0*n*g.blades*p.flow().jump()(j, 0)) - V;       // from the work of the blades
            T += s.rho*(J*n + u)*u*area(w.ni);
            T1 += s.rho*(J*n + u)*u*area(0);
        }
        const double K = s.rho*n*n;
        e = std::max(e, std::fabs(T/K/p.KT() - 1.0));
        o += fmt(" CT %.2f: %.3f (%.3f), momentum/thrust %.3f (constant radius %.3f);", CT, r, far, T/K/p.KT(), T1/K/p.KT());
    }
    check(less && e < 0.05, "radius of the wake over that of the blades, three revolutions behind (a disc):" + o);

    // as much water between two lines as at the blade
    const prop_grid &w = p.flow().wake();
    bool order = true;
    for(int i = 0; i <= w.ni; ++i) for(int j = 0; j < s.ns; ++j) order = order && std::hypot(w.at(i, j + 1)(1), w.at(i, j + 1)(2)) > std::hypot(w.at(i, j)(1), w.at(i, j)(2));
    s.contract = false;
    propeller q(g, s);
    q.steady(0.6*n, n);
    check(order && std::fabs(q.wake_radius(s.ns, 10.0) - 1.0) < 1e-12 && p.KT() > q.KT() && p.KT() < 1.06*q.KT(), fmt("KT at J 0.6: %.4f, with a wake of constant radius %.4f", p.KT(), q.KT()));
}

// ---- the loss of lift

static void test_lift()
{
    std::cout<<"the lift that the layers take away"<<std::endl;
    const double n = 2.0, J = 0.8, lost = 1.0;                  // degrees
    prop_settings s;
    s.nc = 20; s.ns = 10; s.nh = 6; s.nu = 0.0; s.align = 0;
    auto at = [&](double P, double given, double chord=0.15)
    {
        prop_settings t = s;
        t.lift = given != 0.0;
        t.lift_given = given*M_PI/180.0;
        propeller p(screw(3, P, 0.06, chord), t);
        p.steady(J*n, n);
        return std::array<double, 4>{p.circulation(0.35), p.KT_potential(), p.KQ_potential(), p.circulation(0.25)};
    };
    // the blades themselves turned by that angle about the radius 0.7 R; the wake stays where it was with the pitch of the middle: align 0
    const double turned = 0.7*M_PI*std::tan(std::atan(1.0/(0.7*M_PI)) - lost*M_PI/180.0);
    const auto a = at(1.0, 0.0), b = at(1.0, lost), c = at(turned, 0.0);
    check(b[0] < 0.97*a[0] && std::fabs((b[0] - a[0])/(c[0] - a[0]) - 1.0) < 0.02, fmt("an angle of 1 degree given: circulation at 0.7 R %.5f to %.5f; blades with the pitch turned so: %.5f", a[0], b[0], c[0]));
    check(std::fabs((b[1] - a[1])/(c[1] - a[1]) - 1.0) < 0.05 && std::fabs((b[2] - a[2])/(c[2] - a[2]) - 1.0) < 0.1, fmt("its force has no false drag: KT %.4f to %.4f (%.4f), KQ %.5f", a[1], b[1], c[1], b[2]) + fmt(" (%.5f)", c[2]));
    // wide blades go far around the shaft: the span has another direction at each edge
    const auto wa = at(1.0, 0.0, 0.45), wb = at(1.0, lost, 0.45), wc = at(turned, 0.0, 0.45);
    check(std::fabs((wb[0] - wa[0])/(wc[0] - wa[0]) - 1.0) < 0.03 && std::fabs((wb[1] - wa[1])/(wc[1] - wa[1]) - 1.0) < 0.05, fmt("the same with a chord of 0.45 D: %.5f to %.5f; turned %.5f; KT %.4f", wa[0], wb[0], wc[0], wb[1]) + fmt(" (%.4f)", wc[1]));
    // computed: the loss of every strip is that of its section alone
    const prop_geometry g = e779a();
    s.nc = 16; s.ns = 8; s.nh = 5; s.nu = 1.01e-6; s.align = 6; s.contract = s.layers = s.lift = true; s.edge = 1.1556; s.trip = 0.0;
    propeller p(g, s);
    const double rate = 11.79;
    p.steady(0.7*rate*g.D, rate);
    s.lift = false;
    propeller q(g, s);
    q.steady(0.7*rate*g.D, rate);
    std::string all_of;
    for(int j = 0; j < s.ns; ++j) all_of += fmt(" %.3f", p.lost_angle(j)*180.0/M_PI);
    // (one strip can gain: where the edge is rounded, the measured offsets end in a small hook, which a flow without layers feels and a thick layer does not)
    const double way = 1.0 - p.KT()/q.KT();
    check(p.strips_without_section() == 0 && p.lost_angle(0) > 2.0*p.lost_angle(4) && way > 0.005 && way < 0.08 && q.lost_angle(3) == 0.0,
          fmt("E779A, J 0.7: KT %.4f, without the loss %.4f; lost from the root to the tip [deg]:", p.KT(), q.KT()) + all_of + fmt("; %.0f strips without a section", p.strips_without_section()));
    // sections whose trailing edge is sharp by themselves
    const prop_geometry h = screw(3, 1.0, 0.08, 0.15);
    s.lift = true;
    s.nu = 2.0e-6;
    propeller u(h, s);
    u.steady(0.8*n, n);
    const int j = 4;
    const prop_grid &w = u.flow().blade();
    const Vec3 x = 0.5*(w.at(s.nc, j) + w.at(s.nc, j + 1));
    const double r = std::hypot(x(1), x(2)), ch = h.section(r).chord, W = n*std::hypot(0.8, 2.0*M_PI*r), cl = 2.0*u.flow().jump()(j, 0)/(W*ch);
    std::vector<double> px, py, sx, sy;
    for(int i = 0; i <= 120; ++i)
    {
        const double t = M_PI*(1.0 - i/60.0), v = 0.5*(1.0 - std::cos(t));
        px.push_back(v);
        py.push_back(h.offset(r, t)/ch + 4.0*u.curved(j)*v*(1.0 - v));
    }
    section_nodes(px, py, 160, sx, sy);
    prop_section_flow f(sx, sy);
    double lo = f.potential_angle(cl), hi = lo + 0.05;
    section_flow o;
    for(int i = 0; i < 20; ++i) {const double m = 0.5*(lo + hi); o = f.solve(m, W*ch/s.nu, 9.0, 0.05, 0.05); (o.cl < cl ? lo : hi) = m;}
    const double alone = lo - f.potential_angle(cl);
    bool all = u.strips_without_section() == 0;
    for(int i = 0; i < s.ns; ++i) all = all && u.lost_angle(i) > 0.0;
    check(all && o.found && std::fabs(u.lost_angle(j)/alone - 1.0) < 0.1, fmt("strip at %.2f R, cl %.3f: %.4f degrees, its section alone %.4f", 2.0*r, cl, u.lost_angle(j)*180.0/M_PI, alone*180.0/M_PI));
}

static void test_twist()
{
    // the computed loss against blades without it whose sections are turned by the same angles
    prop_settings s;
    s.nc = 20; s.ns = 10; s.nh = 6; s.nu = 6.0e-6; s.align = 0; s.layers = true; s.trip = 0.0; s.edge = 1.1556;
    const double n = 2.0, J = 0.7;
    propeller a(screw(3, 1.0, 0.08, 0.2), s);
    a.steady(J*n, n);
    s.lift = true;
    propeller b(screw(3, 1.0, 0.08, 0.2), s);
    b.steady(J*n, n);
    s.lift = false;
    std::vector<double> r;
    const prop_grid &w = b.flow().blade();
    for(int j = 0; j < s.ns; ++j) {const Vec3 x = 0.5*(w.at(s.nc, j) + w.at(s.nc, j + 1)); r.push_back(std::hypot(x(1), x(2)));}
    auto lost = [&](double q)
    {
        int j = 0;
        while(j < s.ns - 2 && r[j + 1] < q) ++j;
        const double t = std::min(1.0, std::max(0.0, (q - r[j])/(r[j + 1] - r[j])));
        return (1.0 - t)*b.lost_angle(j) + t*b.lost_angle(j + 1);
    };
    propeller c(screw(3, 1.0, 0.08, 0.2, 0.0, lost), s);
    c.steady(J*n, n);
    double e = 0.0;
    std::string o;
    for(double q : {0.25, 0.35, 0.45})
    {
        const double x = (b.circulation(q) - a.circulation(q))/(c.circulation(q) - a.circulation(q));
        e = std::max(e, std::fabs(x - 1.0));
        o += fmt(" %.3f", x);
    }
    check(b.strips_without_section() == 0 && lost(0.35) > 0.1*M_PI/180.0 && e < 0.12, fmt("the computed loss, %.3f degrees at 0.7 R, KT %.4f to %.4f, against blades twisted by it, change of the circulation at 0.5, 0.7, 0.9 R:", lost(0.35)*180.0/M_PI, a.KT(), b.KT()) + o);
}

static void test_thin_edge()
{
    // a section that has lost nearly all its thickness at 0.93 of the chord, like the roots of the B-series: its strips must have a solution
    const std::string file = "coral_prop_open_water_edge.txt";
    std::ofstream o(file);
    o << "name edge\ndiameter 1\nblades 3\nrotation right\noffset_unit 1\nsharp 0.95\nhub -0.45 0 -0.44 0.02 -0.36 0.07 -0.24 0.097 -0.18 0.1 0 0.1 1 0.1 1.3 0.085 1.5 0\nstations";
    std::vector<double> x;
    for(int i = 0; i <= 24; ++i) x.push_back(0.5*(1.0 - std::cos(M_PI*i/24.0)));
    for(double q : x) o << " " << q;
    for(double r : {0.2, 0.4, 0.6, 0.8, 0.95, 0.998})
    {
        const double c = 0.25*(r > 0.9 ? std::sqrt((1.0 - r)/0.1) : 1.0);
        o << "\nsection " << r << " 1 " << c << " " << 0.5*c << " 0";
        for(int s : {1, -1})
        {
            o << (s > 0 ? "\n  back" : "\n  face");
            for(double q : x) o << " " << c*(0.03*4.0*q*(1.0 - q) + s*0.06*(q < 0.3 ? std::sqrt(1.0 - std::pow((0.3 - q)/0.3, 2)) : std::max(0.0, 1.0 - std::pow((q - 0.3)/0.67, 2))));
        }
    }
    o << "\n";
    o.close();
    const prop_geometry g = read(file);
    std::remove(file.c_str());
    prop_settings s;
    s.nc = 16; s.ns = 8; s.nh = 5; s.nu = 1.5e-6; s.contract = s.layers = s.lift = true; s.edge = 1.1556; s.trip = 0.0;
    propeller p(g, s);
    p.steady(1.4, 2.0);
    check(p.strips_without_section() == 0 && p.lost_angle(3) > 0.0, fmt("sections without thickness before their end: %.0f strips without a section, lost %.3f degrees in the middle", p.strips_without_section(), p.lost_angle(3)*180.0/M_PI));
}

// ---- in time

static void test_time()
{
    std::cout<<"in time"<<std::endl;
    const prop_geometry g = e779a();
    prop_settings s;
    s.nc = 14; s.ns = 8; s.nh = 5; s.nu = 1.01e-6; s.steps = 48; s.revs = 1.0; s.far = 3.0;
    s.contract = s.layers = true;
    s.edge = 1.1556;
    const double n = 11.79, V = 0.5*n*g.D;
    auto stream = [V](const Vec3&) {return Vec3(V, 0.0, 0.0);};
    propeller p(g, s, true);
    p.start(stream, n);
    const double k = p.KT(), q = p.KQ();
    double e = 0.0;
    for(int i = 0; i < 20; ++i) {p.step(); e = std::max({e, std::fabs(p.KT() - k), std::fabs(p.KQ() - q)});}
    check(e < 1e-11 && p.blades().Fe.norm() > 0.01*p.blades().F.norm() && std::hypot(p.blades().F(1), p.blades().F(2)) < 1e-9*p.blades().F.norm(), fmt("in uniform inflow KT %.4f and KQ stay: %.1e", k, e));
    {
        prop_settings t = s;
        t.lift = true;
        t.trip = 0.0;
        propeller c(g, t, true), d(g, t, true);
        c.start(stream, n);
        const double k0 = c.KT();
        double m = 0.0;
        for(int i = 0; i < 12; ++i) {c.step(); m = std::max(m, std::fabs(c.KT() - k0));}
        std::vector<double> kept;
        state_out o{kept};
        c.save(o);
        state_in in{kept};
        bool same = d.load(in, stream) && k0 < k;
        for(int i = 0; i < 6; ++i) {c.step(); d.step(); same = same && (c.blades().F - d.blades().F).norm() == 0.0;}
        check(m < 1e-11 && same, fmt("with the loss of lift: KT %.4f stays (%.1e), from a saved state the same bytes", k0, m));
    }
    // side wind: the vortex of a blade follows its angle; from a saved state the same
    auto wind = [V](const Vec3&) {return Vec3(V, 0.0, 0.15*V);};
    propeller a(g, s, true), b(g, s, true);
    a.start(wind, n);
    for(int i = 0; i < 10; ++i) a.step();
    std::vector<double> kept;
    state_out o{kept};
    a.save(o);
    state_in in{kept};
    const bool ok = b.load(in, wind);
    double d = 0.0, lo = 1e9, hi = 0.0;
    for(int i = 0; i < 48; ++i)
    {
        a.step();
        b.step();
        d = std::max(d, (a.blades().F - b.blades().F).norm());
        const double f = a.blade(0).Fe.norm();
        lo = std::min(lo, f);
        hi = std::max(hi, f);
    }
    check(ok && d == 0.0 && hi > 1.2*lo, fmt("oblique inflow: the vortex of a blade between %.3g and %.3g N; from a saved state the same bytes", lo, hi));
}

// ---- the input

static void test_input()
{
    std::cout<<"input"<<std::endl;
    std::ostringstream msg;
    auto in = [&](const std::string &t, bool check_only) {coral_case c; c.check_only = check_only; c.msg_out = &msg; c.m.msg = &msg; c.read_string(t, ".");};
    auto table = [](const std::string &file)
    {
        std::ifstream f(file);
        std::vector<std::vector<double>> v;
        for(std::string l; std::getline(f, l);)
        {
            if(l.empty() || l[0] == '#') continue;
            std::istringstream q(l);
            v.emplace_back();
            for(double x; q >> x;) v.back().push_back(x);
        }
        f.close();
        std::remove(file.c_str());
        return v;
    };
    const std::string p = "rho 1000\npropeller_open_water E file coral_prop_e779a.txt nu 1.01e-6 panels 12 8 5 save coral_prop_open_water_out.dat ", file = "coral_prop_open_water_out.dat";
    check(throws([&] {in(p + "rps 11.79 J 0.6 0.8 2 trip 0\n", true);}, "performance") && throws([&] {in(p + "rps 11.79 J 0.6 0.8 2 performance trip 1\n", true);}, "trip")
          && throws([&] {in(p + "rps 11.79 J 0.6 0.8 2 performance roughness -1\n", true);}, "roughness") && throws([&] {in(p + "thrust 100\n", true);}, "speed")
          && throws([&] {in(p + "thrust -100 speed 2\n", true);}, "thrust") && throws([&] {in(p + "rps 11.79 thrust 100 speed 2\n", true);}, "rps")
          && throws([&] {in(p + "performance\n", true);}, "rps") && throws([&] {in(p + "rps 11.79 J 0.6 0.8 2 lift_loss\n", true);}, "performance")
          && throws([&] {in(p + "rps 11.79 J 0.6 0.8 2 performance lift_loss\n", true);}, "trip"), "errors with their line");
    in(p + "rps 11.79 J 0.6 0.6 1\n", false);
    const auto a = table(file);
    in(p + "rps 11.79 J 0.6 0.6 1 performance\n", false);
    const auto b = table(file);
    const double D = 0.22727, n = 11.79, w = 1000.0*n*n*std::pow(D, 4);
    check(a.size() == 1 && a[0].size() == 6 && b.size() == 1 && b[0].size() == 9 && b[0][1] > a[0][1] && std::fabs(b[0][6]/(b[0][1]*w) - 1.0) < 1e-4 && std::fabs(b[0][8]/(2.0*M_PI*n*b[0][2]*w*D) - 1.0) < 1e-4,
          fmt("J 0.6: KT %.4f, with performance %.4f; thrust %.4g N, power %.4g W", a[0][1], b[0][1], b[0][6], b[0][8]));
    {
        prop_settings t;
        t.nc = 12; t.ns = 8; t.nh = 5; t.nu = 1.01e-6; t.rho = 1000.0; t.contract = t.layers = true; t.edge = 1.1556;
        propeller q(e779a(), t);
        q.steady(0.6*n*D, n);
        check(std::fabs(q.KT() - b[0][1]) < 6e-6 && std::fabs(q.KQ() - b[0][2]) < 6e-7, "performance: the three parts, the nose up to 1.1556");
    }
    {
        in(p + "rps 11.79 J 0.6 0.6 1 performance trip 0\n", false);
        const auto d = table(file);
        in(p + "rps 11.79 J 0.6 0.6 1 performance trip 0 lift_loss\n", false);
        const auto e = table(file);
        check(e.size() == 1 && e[0][1] < 0.995*d[0][1] && e[0][1] > 0.92*d[0][1], fmt("lift_loss: KT %.4f, without it %.4f", e[0][1], d[0][1]));
    }
    // the other way round: the revolutions for this thrust
    std::ostringstream t;
    t.precision(12);
    t << p << "performance speed " << 0.6*n*D << " thrust " << b[0][1]*w << "\n";
    msg.str("");
    in(t.str(), false);
    const auto c = table(file);
    check(c.size() == 1 && std::fabs(c[0][0] - 0.6) < 5e-4 && std::fabs(c[0][8]/b[0][8] - 1.0) < 1e-3 && msg.str().find("power") != std::string::npos, fmt("for that thrust and speed: J %.4f, power %.4g W", c[0][0], c[0][8]));
    // a propeller of a run takes the word too
    check(!throws([&] {in("propeller P body ground file coral_prop_e779a.txt hub 0 0 0 rps 10 speed 2 performance trip 0 roughness 30e-6\n", true);}, ""), "'propeller .. performance trip 0 roughness 30e-6' is read");
}

int main()
{
    if(threads() < 2) set_threads(4);
    test_nose();
    test_friction();
    test_contraction();
    test_lift();
    test_twist();
    test_thin_edge();
    test_time();
    test_input();
    std::cout<<(nfail ? std::to_string(nfail) + " failed" : "all passed")<<std::endl;
    return nfail ? 1 : 0;
}
