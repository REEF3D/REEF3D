// REEF3D::CORAL unit test of the sound that a rigid body in the water throws back (coral/acoustic/coral_acoustic_scatter, and its files by coral/io/coral_sound):
// a rigid sphere, half in the water surface or in water without end, beside a point source against the exact series of spherical waves, ka 0.05 to 6, also at the frequencies
// where the equation without its derivative has no unique answer, quadrilaterals and triangles, observers far away and close by; turning sources and forces without the body
// against the FW-H kernel in time, in water that moves; with the body against the series; the energy that the source gives against what arrives far away; a ship that moves
// against water that moves; forces as a mass source moved; the inside of a body; errors of the input. A propeller beside a float: files, sums, the ship's speed.
//   coral_scatter_test [part ...]     sphere turning energy frame files errors
// Author: Ahmet Soydan
#include"coral/acoustic/coral_acoustic_scatter.h"
#include"coral/acoustic/coral_acoustic_spectrum.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_parallel.h"
#include"coral/io/coral_input.h"
#include"coral/prop/coral_prop_flow.h"
#include"coral/prop/coral_prop_load.h"
#include<algorithm>
#include<cmath>
#include<complex>
#include<cstdio>
#include<fstream>
#include<functional>
#include<iostream>
#include<map>
#include<memory>
#include<sstream>
#include<string>

using namespace coral;
using cd = std::complex<double>;
static const cd I(0.0, 1.0);

static int nfail = 0;
static void check(bool ok, const std::string &what)
{
    std::cout<<(ok ? "  PASS  " : "  FAIL  ")<<what<<std::endl;
    if(!ok) ++nfail;
}
static std::string fmt(const char *f, double a, double b=0.0, double c=0.0, double d=0.0, double e=0.0)
{
    char s[400];
    std::snprintf(s, sizeof(s), f, a, b, c, d, e);
    return s;
}
static bool throws(const std::function<void()> &f)
{
    try {f();} catch(const std::exception&) {return true;}
    return false;
}
// the larger one; not a number stays: std::max would lose it
static double larger(double a, double b) {return b <= a || a != a ? a : b;}
static double dB(double x) {return 20.0*std::log10(x);}
static Vec3 below(const Vec3 &x) {return Vec3(x.x(), x.y(), -x.z());}

using polygons = std::vector<std::vector<Vec3>>;
// a cube with n (even) x n squares on each side blown up to a sphere with the radius 1, its part below z = 0 or all of it
static polygons sphere(int n, bool half, bool triangles=false, const Vec3 &at=Vec3::Zero(), const Vec3 &axes=Vec3::Ones())
{
    polygons o;
    auto g = [&](int i) {return std::tan(M_PI/4.0*(2.0*i/n - 1.0));};
    for(int a = 0; a < 3; ++a) for(int s = -1; s < 2; s += 2) for(int i = 0; i < n; ++i) for(int j = 0; j < n; ++j)
    {
        std::vector<Vec3> p;
        for(auto [u, v] : {std::pair{0, 0}, {1, 0}, {1, 1}, {0, 1}}) {Vec3 x; x(a) = s; x((a + 1)%3) = g(i + u); x((a + 2)%3) = g(j + v); p.push_back(x.normalized());}
        if(s < 0) std::swap(p[1], p[3]);
        if(half && (p[0] + p[1] + p[2] + p[3]).z() > -1e-9) continue;
        for(Vec3 &x : p) {if(std::fabs(x.z()) < 1e-12) x.z() = 0.0; x = at + axes.cwiseProduct(x);}
        if(triangles) {o.push_back({p[0], p[1], p[2]}); o.push_back({p[0], p[2], p[3]});}
        else o.push_back(p);
    }
    return o;
}

// what a rigid sphere with the radius 1 at the origin adds at x to the sound of a point source at y with p = e^{-ikr}/(4 pi r): a series of spherical waves,
//   ik/(4 pi) sum (2n+1) P_n [j_n'(k)/h_n'(k)] h_n(k|y|) h_n(k|x|),   h of the second kind.
// The functions overflow: h by the ratios of neighbours, j(k) times c_n = 1 3 5 .. (2n-1)/k^n (not by ratios: j may be 0)
static cd series(const Vec3 &y, const Vec3 &x, double k)
{
    const int N = 400;
    const double ry = y.norm(), rx = x.norm(), c = y.dot(x)/(ry*rx);
    std::vector<double> J(N + 2, 0.0);
    J[N] = 1.0;
    for(int n = N; n > 0; --n)
    {
        J[n - 1] = (2.0*n + 1.0)/(2.0*n - 1.0)*J[n] - k*k/((2.0*n - 1.0)*(2.0*n + 1.0))*J[n + 1];
        if(std::fabs(J[n - 1]) > 1e200) for(int m = n - 1; m <= N; ++m) J[m] *= 1e-200;
    }
    const double j0 = std::sin(k)/k, j1 = (std::sin(k)/k - std::cos(k))/(k*k), a = std::fabs(j0) > std::fabs(j1*k) ? j0/J[0] : j1/J[1];
    auto h0 = [](double z) {return I*std::polar(1.0, -z)/z;};
    auto ratio = [](cd r, int n, double z) {return n == 1 ? 1.0/z + I : (2*n - 1)/z - 1.0/r;};         // h_n/h_{n-1}
    cd ra = 0.0, ryy = 0.0, rxx = 0.0, h = h0(k), q = h0(k*ry)/h0(k)*h0(k*rx)/h0(k), sum = 0.0;         // h: over c_n
    double P0 = 0.0, P1 = 1.0;
    for(int n = 0; n < N; ++n)
    {
        if(n > 0)
        {
            ra = ratio(ra, n, k); ryy = ratio(ryy, n, k*ry); rxx = ratio(rxx, n, k*rx);
            h *= ra*k/(2.0*n - 1.0);
            q *= ryy*rxx/(ra*ra);
            const double P = ((2*n - 1)*c*P1 - (n - 1)*P0)/n;
            P0 = P1;
            P1 = P;
        }
        // f' = n/z f_n - f_{n+1}
        const double dj = a*(n/k*J[n] - k/(2.0*n + 1.0)*J[n + 1]);
        const cd t = (2.0*n + 1.0)*dj/((double)n/k - ratio(ra, n + 1, k))*h*q;
        sum += t*P1;
        if(n > 2*k + 3 && std::abs(t) < 1e-15*std::abs(sum)) break;
    }
    return I*k/(4.0*M_PI)*sum;
}
static cd wave(const Vec3 &y, const Vec3 &x, double k) {const double r = (x - y).norm(); return std::polar(1.0/(4.0*M_PI*r), -k*r);}
// a source m and a force F on the water at y: without the sphere, and what it adds
static cd green(const Vec3 &y, const Vec3 &x, double k, bool body, bool surface) {cd s = body ? series(y, x, k) : wave(y, x, k); if(surface) s -= body ? series(below(y), x, k) : wave(below(y), x, k); return s;}
static cd field(const Vec3 &y, cd m, const Vec3 &F, const Vec3 &x, double k, bool body, bool surface)
{
    cd p = m*green(y, x, k, body, surface);
    const double e = 1e-4;
    for(int i = 0; i < 3; ++i) if(F(i) != 0.0) p += F(i)*(green(y + e*Vec3::Unit(i), x, k, body, surface) - green(y - e*Vec3::Unit(i), x, k, body, surface))/(2.0*e);
    return p;
}
static Vec3 direction(double t, double f) {t *= M_PI/180.0; f *= M_PI/180.0; return Vec3(std::cos(t), std::sin(t)*std::sin(f), -std::sin(t)*std::cos(f));}

// a source at rest that pulsates: two steps in a revolution are not enough, three are
static sound_harmonics pulse(sound_harmonics h, double k, const Vec3 &y, double m, const Vec3 &F)
{
    // m cos(wt), F cos(wt): q = m sin(wt)/w
    const double c = 1500.0, f = k*c/(2.0*M_PI), w = k*c;
    const int N = 8;
    for(int s = 0; s < N; ++s) {const double t = 0.3 + s/(N*f); h.step(t, {{y, m*std::sin(w*t)/w, F*std::cos(w*t)}});}
    return h;
}
static sound_harmonics one(const std::vector<sound_harmonics::point> &x, double k, bool surface, const Vec3 &y, double m, const Vec3 &F)
{
    return pulse(sound_harmonics(x, 1500.0, Vec3::Zero(), surface, k*1500.0/(2.0*M_PI), 1, 8), k, y, m, F);
}
static sound_harmonics one(std::shared_ptr<const scatter_body> b, double k, const Vec3 &y, double m, const Vec3 &F)
{
    return pulse(sound_harmonics(b, 1500.0, Vec3::Zero(), k*1500.0/(2.0*M_PI), 1, 8), k, y, m, F);
}

static void test_sphere()
{
    std::cout<<"a rigid sphere beside a point source against the series"<<std::endl;
    {
        // the series itself: no flow through the sphere
        double e = 0.0, top = 0.0;
        const Vec3 y(1.6, 0.3, -0.5);
        for(double k : {0.05, 1.0, M_PI, 4.4934, 9.0}) for(double t : {10.0, 60.0, 130.0})
        {
            const Vec3 n = direction(t, 40.0);
            auto p = [&](double r) {return wave(y, r*n, k) + series(y, r*n, k);};
            const double d = 1e-3;
            e = larger(e, std::abs(-3.0*p(1.0) + 4.0*p(1.0 + d) - p(1.0 + 2.0*d))/(2.0*d));
            top = larger(top, std::abs(wave(y, (1.0 + d)*n, k) - wave(y, (1.0 - d)*n, k))/(2.0*d));
        }
        check(e < 1e-4*top, fmt("the series lets no water through the sphere: %.1e of that of the source", e/top));
    }
    struct one_case {double ka, per, limit; bool half, tri; Vec3 y;};
    const Vec3 y0(2.0, 0.0, -0.6);
    for(const one_case &a : {one_case{1, 12, 0.5, true, false, y0}, {2, 12, 0.5, true, false, y0}, {4.4934, 12, 0.5, true, false, y0}, {5, 12, 0.5, true, false, y0}, {2, 12, 0.5, true, true, y0},
                             {1, 12, 0.5, false, false, y0}, {M_PI, 12, 0.5, false, false, y0}, {4.4934, 12, 0.5, false, false, y0},
                             {1.003*4.4934, 12, 0.5, false, false, y0},         // where the body of 1176 panels has it: 2 dB with the weight 0
                             {0.05, 1500, 0.5, true, false, Vec3(1.15, 0.0, -0.6)}, {0.3, 250, 0.5, true, false, Vec3(1.15, 0.0, -0.6)}})
    {
        const int n = 2*std::max(1, (int)std::ceil(M_PI/2.0/(2.0*M_PI/a.ka/a.per)/2.0));
        const auto b = std::make_shared<scatter_body>(sphere(n, a.half, a.tri), a.half);
        const sound_harmonics h = one(b, a.ka, a.y, 1.0, Vec3::Zero());
        const sound_scatter s(b, a.ka);
        double top = 0.0, worst = 0.0, close = 0.0, ctop = 0.0;
        std::vector<std::pair<double, double>> v;
        const double r = 300.0;
        std::vector<Vec3> at;
        for(double t = 0.0; t <= 180.0; t += 15.0) for(double f = -75.0; f < 90.0; f += 30.0) for(double R : {r, 1.3}) at.push_back(R*direction(t, f));
        const std::vector<cd> got = s.at(h, 1, at);
        for(size_t i = 0; i < at.size(); i += 2)
        {
            const Vec3 x = at[i], z = at[i + 1];
            const cd p0 = field(a.y, 1.0, Vec3::Zero(), x, a.ka, false, a.half);
            v.emplace_back(std::abs(p0 + field(a.y, 1.0, Vec3::Zero(), x, a.ka, true, a.half)), std::abs(p0 + got[i]));
            top = larger(top, v.back().first);
            const cd q = field(a.y, 1.0, Vec3::Zero(), z, a.ka, true, a.half);
            close = larger(close, std::abs(got[i + 1] - q));
            ctop = larger(ctop, std::abs(q));
        }
        for(auto [p, q] : v) if(p > 0.1*top) worst = larger(worst, std::fabs(dB(q/p)));
        // on the sphere: a mass source, a force
        double on[2];
        for(int kind = 0; kind < 2; ++kind)
        {
            const double m = kind ? 0.0 : 1.0;
            const Vec3 F = kind ? Vec3(1.0, 0.5, -0.7) : Vec3(0.0, 0.0, 0.0);
            const sound_harmonics g = one(b, a.ka, a.y, m, F);
            const sound_vector u = s.on_body(g.pressure(1), g.slope(1));
            double e = 0.0, most = 0.0;
            for(int i = 0; i < b->size(); ++i)
            {
                const Vec3 x = b->at(i).c.normalized();
                const cd q = field(a.y, m, F, x, a.ka, false, a.half) + field(a.y, m, F, x, a.ka, true, a.half);
                e = larger(e, std::abs(u(i) - q));
                most = larger(most, std::abs(q));
            }
            on[kind] = e/most;
        }
        check(worst < a.limit, fmt("ka %g, %g panels: far away %.3f dB, 0.3 radii away %.4f of the largest", a.ka, b->size(), worst, close/ctop) + (a.half ? ", half in the surface" : ", no surface") + (a.tri ? ", triangles" : ""));
        check(on[0] < 0.08 && on[1] < 0.12, fmt("  the pressure on it: error over the largest, mass source %.4f, force %.4f", on[0], on[1]));
    }
}

// Z blades with sources and forces on circles about the x axis, downstream -x, that change with the angle of the blade
struct turning
{
    int Z = 3;
    double n = 2.0, R = 0.4;
    Vec3 hub = Vec3(1.7, 0.2, -0.9);
    std::vector<fwh_panel> at(double t, const Vec3 &U) const    // small panels: thickness by v.n, load by p
    {
        std::vector<fwh_panel> o;
        for(int b = 0; b < Z; ++b) for(int i = 0; i < 2; ++i)
        {
            const double a = 2.0*M_PI*(n*t + (double)b/Z), w = 2.0*M_PI*n, r = R*(1.0 - 0.4*i);
            fwh_panel q;
            const Vec3 e(0.0, std::cos(a), std::sin(a)), g(0.0, -std::sin(a), std::cos(a));
            q.y = hub + r*e;
            q.v = w*r*g;
            q.n = Vec3(0.6*(i ? 0.5 : 1.0), 0.0, 0.0) + 0.8*g;
            q.dS = 0.02*(1.0 + 0.1*i);
            q.p = 1e4*(1.0 + 0.5*std::cos(a) + 0.3*std::sin(2.0*a) + 0.2*std::cos(3.0*a)) + 0.0*U.x();
            o.push_back(q);
        }
        return o;
    }
};
static std::vector<sound_harmonics::source> as_sources(const std::vector<fwh_panel> &p, const Vec3 &U, double c0, double rho, const Vec3 &back=Vec3::Zero())
{
    std::vector<sound_harmonics::source> o;
    for(const fwh_panel &q : p) {const fwh_strength s = strength(fwh_surface::impermeable, q, U, c0, rho); o.push_back({q.y - back, s.q, s.F});}
    return o;
}

static void test_turning()
{
    std::cout<<"turning sources"<<std::endl;
    const turning g;
    const double rho = 1000.0, f = g.Z*g.n;
    for(double M : {0.0, 0.01})
    {
        // without a body, against the kernel in time; slow sound: the distance is not small against the wave
        const double c0 = 60.0;
        const Vec3 U(-M*c0, 0.0, 0.0);
        const int steps = 240;
        const double dt = 1.0/(g.n*steps);
        std::vector<sound_harmonics::point> x;
        for(const Vec3 &y : {Vec3(3.0, 0.5, -1.4), Vec3(0.0, 2.0, -3.0), Vec3(-40.0, 10.0, -30.0), Vec3(60.0, 0.0, -20.0)}) x.push_back({y, Vec3(0.6, 0.0, -0.8)});
        fwh_kernel k(c0, rho, dt);
        k.add_surface(fwh_surface::impermeable, 2*g.Z);
        const double d = 0.01;
        for(const auto &a : x) for(double e : {0.0, d, -d}) k.add_mirror(k.add_observer(a.x + e*a.n), 0.0, -1.0);
        k.set_medium_velocity(U);
        sound_harmonics h(x, c0, U, true, f, 3, steps);
        for(int s = 0; s < 4*steps; ++s)
        {
            const auto p = g.at(s*dt, U);
            k.step(s*dt, p);
            h.step(s*dt, as_sources(p, U, c0, rho));
        }
        double e = 0.0, es = 0.0;
        for(int i = 0; i < (int)x.size(); ++i)
        {
            std::vector<sound_tone> a[3];
            for(int j = 0; j < 3; ++j)
            {
                double t0;
                std::vector<double> p = k.complete_signal(3*i + j, t0);
                const size_t skip = p.size() - 2*steps;
                p.erase(p.begin(), p.begin() + (long)skip);
                a[j] = sound_tones(p, t0 + skip*dt, dt, f, 3);
            }
            auto of = [](const sound_tone &t) {return cd(t.a, -t.b);};
            double top = 0.0, stop = 0.0;
            for(int j = 1; j <= 3; ++j) {top = larger(top, std::abs(of(a[0][j]))); stop = larger(stop, std::abs(of(a[1][j]) - of(a[2][j]))/(2.0*d));}
            for(int j = 1; j <= 3; ++j)
            {
                const cd s = h.stream(j, x[i].x);
                e = larger(e, std::abs(s*h.pressure(j)(i) - of(a[0][j]))/top);
                es = larger(es, std::abs(s*(h.slope(j)(i) + I*h.wave_number(j)*U.dot(x[i].n)/c0*h.pressure(j)(i)) - (of(a[1][j]) - of(a[2][j]))/(2.0*d))/stop);
            }
        }
        // left out: M^2 k r = 0.004 at 60 m, and M^2
        check(h.turns() == 4 && e < 5e-3 && es < 5e-3, fmt("three harmonics without a body against the kernel in time, Mach %g: %.1e, their slope %.1e", M, e, es));
    }
    {
        // with the half sphere: the series of all sources at all times
        const double c0 = 30.0;
        const int steps = 60;
        const double dt = 1.0/(g.n*steps);
        const auto b = std::make_shared<scatter_body>(sphere(16, true), true);
        sound_harmonics h(b, c0, Vec3::Zero(), f, 2, steps);
        std::vector<Vec3> x{Vec3(30.0, 10.0, -20.0), Vec3(-40.0, 0.0, -10.0), Vec3(0.0, 0.0, -50.0), Vec3(-1.0, 1.0, -1.0), Vec3(1.2, -0.9, -0.3)};
        std::vector<std::vector<cd>> want(2, std::vector<cd>(x.size(), 0.0)), free = want;
        for(int s = 0; s < steps; ++s)
        {
            const double t = 0.7 + s*dt;
            const auto q = as_sources(g.at(t, Vec3::Zero()), Vec3::Zero(), c0, rho);
            h.step(t, q);
            for(int j = 1; j <= 2; ++j) for(size_t i = 0; i < x.size(); ++i) for(const auto &a : q)
            {
                const double w = 2.0*M_PI*f*j, k = w/c0;
                want[j - 1][i] += 2.0/steps*std::polar(1.0, -w*t)*field(a.y, I*w*a.q, a.F, x[i], k, true, true);
                free[j - 1][i] += 2.0/steps*std::polar(1.0, -w*t)*field(a.y, I*w*a.q, a.F, x[i], k, false, true);
            }
        }
        double worst = 0.0, whole = 0.0;
        for(int j = 1; j <= 2; ++j)
        {
            const sound_scatter s(b, h.wave_number(j));
            const std::vector<cd> got = s.at(h, j, x);
            for(size_t i = 0; i < x.size(); ++i)
            {
                const cd p = got[i], a = want[j - 1][i], z = free[j - 1][i];
                worst = larger(worst, std::abs(p - a)/std::abs(a));
                whole = larger(whole, std::fabs(dB(std::abs(p + z)/std::abs(a + z))));
            }
        }
        check(worst < 0.03 && whole < 0.2, fmt("with a half sphere, two harmonics (ka 1.3, 2.5), 5 observers far and near: %.4f of what the sphere adds, level %.3f dB", worst, whole));
    }
    {
        // the load of a blade that turns with it is no sound, nor may its passing be one: loads 50 times what changes with the blade rate, 0.2 radii from the sphere, 12 panels on a quarter
        const int Z = 5, S = 100;
        const double c0 = 60.0, n = 1.2;
        const auto b = std::make_shared<scatter_body>(sphere(12, true), true);
        std::vector<Vec3> x;
        for(double t : {20.0, 60.0, 90.0, 130.0, 170.0}) x.push_back(10.0*direction(t, 25.0));
        sound_harmonics h(b, c0, Vec3::Zero(), Z*n, 2, S);
        std::vector<std::vector<cd>> want(2, std::vector<cd>(x.size(), 0.0));
        for(int s = 0; s < 2*S; ++s)
        {
            const double t = s/(n*S);
            std::vector<sound_harmonics::source> q;
            for(int i = 0; i < Z; ++i) for(int j = 0; j < 3; ++j)
            {
                const double a = 2.0*M_PI*(n*t + (double)i/Z), r = 0.2 + 0.1*j, L = 100.0*(1.0 + 0.02*std::cos(Z*a));
                const Vec3 e(0.0, std::cos(a), std::sin(a)), g(0.0, -std::sin(a), std::cos(a));
                q.push_back({Vec3(1.2, 0.05, -0.5) + r*e, 0.0, Vec3(L, 0.0, 0.0) - 0.4*L*g});
            }
            h.step(t, q);
            if(s < S/Z)
                for(int j = 1; j <= 2; ++j) for(size_t i = 0; i < x.size(); ++i) for(const auto &a : q)
                    want[j - 1][i] += 2.0*Z/S*std::polar(1.0, -2.0*M_PI*j*Z*n*t)*field(a.y, 0.0, a.F, x[i], 2.0*M_PI*j*Z*n/c0, true, true);
        }
        double e[2] = {0.0, 0.0};
        for(int j = 1; j <= 2; ++j)
        {
            double top = 0.0;
            const std::vector<cd> got = sound_scatter(b, h.wave_number(j)).at(h, j, x);
            for(size_t i = 0; i < x.size(); ++i) {e[j - 1] = larger(e[j - 1], std::abs(got[i] - want[j - 1][i])); top = larger(top, std::abs(want[j - 1][i]));}
            e[j - 1] /= top;
        }
        check(e[0] < 0.01 && e[1] < 0.2, fmt("five blades with a steady load 50 times the unsteady one: blade rate %.4f, twice it %.4f of what the sphere adds", e[0], e[1]));
    }
}

// the power that arrives far away over that which a source m (or force F) at y gives to the water with the body there
static double power_ratio(std::shared_ptr<const scatter_body> b, double k, const Vec3 &y, double m, const Vec3 &F, double L, double &gain)
{
    const sound_harmonics h = one(b, k, y, m, F);
    const sound_scatter s(b, k);
    const double r = 2000.0*L;
    auto free = [&](const Vec3 &x) {const std::vector<sound_harmonics::point> q{{x, Vec3::UnitX()}}; return one(q, k, b->surface(), y, m, F).pressure(1)(0);};
    double far = 0.0, without = 0.0;
    const int n = 24;
    std::vector<double> a(n*n), c(n*n);
    std::vector<Vec3> at(n*n);
    for(int i = 0; i < n*n; ++i)
    {
        const double z = -(b->surface() ? 1.0 : 2.0)*(i/n + 0.5)/n + (b->surface() ? 0.0 : 1.0), f = 2.0*M_PI*(i%n + 0.5)/n, q = std::sqrt(1.0 - z*z);
        at[i] = r*Vec3(q*std::cos(f), q*std::sin(f), z);
    }
    const std::vector<cd> got = s.at(h, 1, at);
    parallel_for(n*n, [&](int i)
    {
        const cd p = free(at[i]);
        a[i] = std::norm(p + got[i]);
        c[i] = std::norm(p);
    });
    for(int i = 0; i < n*n; ++i) {far += a[i]; without += c[i];}
    const double S = (b->surface() ? 2.0 : 4.0)*M_PI*r*r/(n*n);
    gain = 10.0*std::log10(far/without);
    // at the source, all but its own wave: p of the body and of the image. Volume flow q/rho = m/(i w rho), velocity i/(w rho) grad p; everything times 2 rho c0
    const double e = 1e-3*L;
    cd at_y = s.at(h, 1, {y})[0], slope = 0.0;
    auto rest = [&](const Vec3 &x) {return s.at(h, 1, {x})[0] + (b->surface() ? free(x) - one({{x, Vec3::UnitX()}}, k, false, y, m, F).pressure(1)(0) : cd(0.0));};
    if(b->surface()) at_y = rest(y + e*Vec3::UnitX()*1e-3);
    for(int i = 0; i < 3; ++i) if(F(i) != 0.0) slope += F(i)*(rest(y + e*Vec3::Unit(i)) - rest(y - e*Vec3::Unit(i)))/(2.0*e);
    const double own = m*m/(4.0*M_PI) + k*k*F.squaredNorm()/(12.0*M_PI);
    const double given = own + (at_y*std::conj(m/(I*k))).real() + (I/k*slope).real();
    return far*S/given;
}
static void test_energy()
{
    std::cout<<"energy: what the source gives arrives far away"<<std::endl;
    const Vec3 O = Vec3::Zero();
    struct one_case {const char *what; bool half; double k; Vec3 y; double m; Vec3 F; Vec3 axes; int n;};
    for(const one_case &a : {one_case{"sphere, source", false, 1.3, Vec3(1.7, 0.2, 0.5), 1.0, O, Vec3::Ones(), 8}, {"half sphere in the surface, source", true, 0.8, Vec3(1.3, 0.0, -0.4), 1.0, O, Vec3::Ones(), 8},
                             {"the same, force", true, 0.8, Vec3(1.3, 0.0, -0.4), 0.0, Vec3(1.0, 0.3, 0.5), Vec3::Ones(), 8},
                             {"a flat float 10 x 2 x 0.5, source below it", true, 0.4, Vec3(4.0, 0.3, -0.8), 1.0, O, Vec3(5.0, 1.0, 0.25), 24}})
    {
        double gain = 0.0;
        const double r = power_ratio(std::make_shared<scatter_body>(sphere(a.n, a.half, false, O, a.axes), a.half), a.k, a.y, a.m, a.F, 1.0, gain);
        check(std::fabs(10.0*std::log10(r)) < 0.1, std::string(a.what) + fmt(": %.4f of it, %.3f dB; the body changes the power by %+.2f dB", r, 10.0*std::log10(r), gain));
    }
}

static void test_frame()
{
    std::cout<<"a ship that moves, forces, threads"<<std::endl;
    const turning g;
    const double c0 = 60.0, rho = 1000.0, f = g.Z*g.n;
    const int steps = 48;
    const auto b = std::make_shared<scatter_body>(sphere(8, true), true);
    const Vec3 V(1.5, 0.0, 0.0), x(20.0, 5.0, -12.0);
    // water that moves past them, and the same through water at rest
    sound_harmonics h(b, c0, -V, f, 1, steps), q = h;
    turning m = g;
    for(int s = 0; s < steps; ++s)
    {
        const double t = s/(g.n*steps);
        h.step(t, as_sources(g.at(t, -V), -V, c0, rho));
        std::vector<fwh_panel> p = g.at(t, Vec3::Zero());
        for(fwh_panel &a : p) {a.y += V*t; a.v += V;}
        q.step(t, as_sources(p, Vec3::Zero(), c0, rho, V*t));
    }
    const sound_scatter s(b, h.wave_number(1));
    const cd p = s.at(h, 1, {x})[0], r = s.at(q, 1, {x})[0];
    check(std::abs(p - r) < 1e-10*std::abs(p), fmt("ship or water moves: %.1e", std::abs(p - r)/std::abs(p)));
    // a force is two sources of opposite sign close to each other
    const Vec3 y(1.6, 0.1, -0.5), F(0.3, -0.2, 0.9);
    const double e = 1e-4;
        const sound_vector A = one(b, 1.0, y, 0.0, F).slope(1), B = (one(b, 1.0, y + e*F, 1.0/(2.0*e), Vec3::Zero()).slope(1) - one(b, 1.0, y - e*F, 1.0/(2.0*e), Vec3::Zero()).slope(1));
    check((A - B).norm() < 1e-6*A.norm(), fmt("a force as a pair of sources: %.1e", (A - B).norm()/A.norm()));
    // on the water surface the pressure is 0
    const sound_harmonics o = one({{Vec3(4.0, 2.0, 0.0), Vec3::UnitZ()}}, 1.0, true, y, 1.0, F);
    check(std::abs(s.at(h, 1, {Vec3(4.0, 2.0, 0.0)})[0]) < 1e-14*std::abs(s.at(h, 1, {Vec3(4.0, 2.0, -1.0)})[0]) + 1e-300 && std::abs(o.pressure(1)(0)) < 1e-15, "the pressure is 0 on the water surface");
    // threads
    set_threads(3);
    sound_harmonics h3(b, c0, -V, f, 1, steps);
    for(int i = 0; i < steps; ++i) {const double t = i/(g.n*steps); h3.step(t, as_sources(g.at(t, -V), -V, c0, rho));}
    const sound_scatter s3(b, h.wave_number(1));
    const cd p3 = s3.at(h3, 1, {x})[0];
    set_threads(1);
    check(p3 == p, "3 threads: the same digits");
    // whole revolutions only
    sound_harmonics w = h;
    for(int i = 0; i < steps/2; ++i) w.step(i/(g.n*steps), as_sources(g.at(i/(g.n*steps), -V), -V, c0, rho));
    check(w.turns() == 1 && (w.pressure(1) - h.pressure(1)).norm() == 0.0, "half a revolution more changes nothing");
}

// through the input: a propeller beside a half sphere, both under way, and the file against the series with the blades' panels
static void write_sphere(const char *file, int n, bool half)
{
    std::ofstream o(file);
    o.precision(15);
    polygons p = sphere(n, half);
    if(half) p.push_back({Vec3(0.3, 0.3, 0.0), Vec3(-0.3, 0.3, 0.0), Vec3(-0.3, -0.3, 0.0), Vec3(0.3, -0.3, 0.0)});      // a lid, as meshes for the motions in waves have: not a part of the hull
    o << "sphere\n1 9.81\n0 0\n" << p.size() << "\n";
    for(const auto &q : p) for(const Vec3 &v : q) o << v.x() << " " << v.y() << " " << v.z() << "\n";
}
struct row {std::string o, name; int h; double f; cd without, hull, with; double level, change;};
struct result {std::vector<row> r; std::vector<std::vector<double>> arc; std::string text; std::vector<std::vector<fwh_panel>> last; std::vector<double> t; std::vector<cd> tones;};
static const double rps = 25.0, V = 3.0, Rs = 0.4;
static const Vec3 at_s(0.56, 0.05, 0.0), beside(0.3, 0.42, -0.2), within(0.6, 0.0, -0.1);
static std::string case_of(const std::string &hull, const std::string &more="", double mass=1e9)
{
    std::ostringstream o;
    const int steps = 60;
    o.precision(15);
    o << "gravity 0 0 0\nrho 1000\ntime dt " << 1.0/(rps*steps) << " end " << 2.0/rps << "\nbody ship mass " << mass << " inertia 1e9 1e9 1e9 cog 0 0 0 velocity " << V << " 0 0\n"
      << "propeller P body ship file coral_prop_e779a.txt hub 0 0 -0.18 rps " << rps << " steps " << steps << " panels 8 6 3 wake_length 1.5 4 wake_field coral_scatter_wake.txt\n"
      << "acoustics c0 1500 surface from " << 0.9/rps << "\n" << hull << "\nacoustic_observer A 6 2 -5 moving ship\nacoustic_observer B -1 0.5 -0.6 moving ship\nacoustic_observer C 0 0 -40 moving ship\n" << more;
    return o.str();
}
// force: with a body beside the propeller, a force at rest on the ship that changes with the blade rate, at that point
static result run(const std::string &text, const Vec3 *force=nullptr)
{
    result r;
    std::ostringstream msg;
    coral_case c;
    c.msg_out = &msg;
    c.m.msg = &msg;
    c.read_string(text, ".");
    prop_load *p = nullptr;
    for(const auto &q : c.m.load_list) if(!p) p = dynamic_cast<prop_load*>(q.get());
    std::function<void(double, const std::vector<prop_volume>&)> body;
    if(force) body = c.sound->add_body("F", *p);
    const auto old = p->listener;
    p->listener = [&](double t, const std::vector<prop_surface> &x)
    {
        old(t, x);
        if(!r.t.empty() && !(t > r.t.back() + 1e-9)) return;
        std::vector<fwh_panel> q;
        const int sector = p->flow().flow().panels(), hub = p->flow().hub_shape().panels();
        for(size_t i = 0; i < x.size(); ++i)
        {
            if((int)i%sector >= sector - hub) continue;         // the hub is a part of the hull
            fwh_panel a;
            a.y = x[i].y; a.v = x[i].v; a.n = x[i].n; a.dS = x[i].dS; a.p = x[i].p; a.u = x[i].u;
            q.push_back(a);
        }
        r.t.push_back(t);
        r.last.push_back(q);
        if(force) body(t, {{*force + Vec3(V*t, 0.0, 0.0), 0.0, 0.0, Vec3(2.0, 1.0, -3.0)*(5.0 + std::cos(2.0*M_PI*4.0*rps*t))}});
    };
    timeint ti(c.run.ti);
    ti.initialize(c.m, 0.0);
    const int n = (int)std::lround(c.run.t_end/c.run.dt);
    for(int i = 0; i < n; ++i) ti.advance(c.m, i*c.run.dt, c.run.dt);
    for(const char *q : {"sound_hull.dat", "sound_hull_directivity.dat"}) std::remove(q);
    c.sound->write(".", c.run.t_end, &msg);
    r.text = msg.str();
    const double deg = M_PI/180.0;
    std::string l;
    std::ifstream f("sound_hull.dat");
    while(std::getline(f, l))
    {
        row a;
        double p0, a0, p1, a1, p2, a2;
        std::istringstream q(l);
        if(l[0] == '#' || !(q >> a.o >> a.name >> a.h >> a.f >> p0 >> a0 >> p1 >> a1 >> p2 >> a2 >> a.level >> a.change)) continue;
        a.without = std::polar(p0, a0*deg);
        a.hull = std::polar(p1, a1*deg);
        a.with = std::polar(p2, a2*deg);
        r.r.push_back(a);
    }
    std::ifstream g("sound_hull_directivity.dat");
    while(std::getline(g, l))
    {
        if(l[0] == '#') continue;
        std::istringstream q(l);
        std::string a, b;
        q >> a >> b;
        std::vector<double> v;
        for(std::string x; q >> x;) v.push_back(std::strtod(x.c_str(), nullptr));
        r.arc.push_back(v);
    }
    std::ifstream h("sound_tones.dat");
    while(std::getline(h, l))
    {
        std::istringstream q(l);
        std::string a, b;
        double x[9];
        if(l[0] == '#' || !(q >> a >> b)) continue;
        for(double &y : x) q >> y;
        r.tones.push_back(std::polar(x[6], x[7]*deg));
    }
    for(const char *q : {"sound_hull.dat", "sound_hull_directivity.dat", "sound_directivity.dat", "sound_tones.dat", "sound_A.dat", "sound_B.dat", "sound_C.dat", "sound_D.dat", "sound_E.dat", "coral_results.dat"}) std::remove(q);
    return r;
}
static void test_files()
{
    std::cout<<"propeller beside a half sphere, through the input"<<std::endl;
    write_sphere("coral_scatter_half.gdf", 16, true);
    write_sphere("coral_scatter_whole.gdf", 8, false);
    {
        std::ofstream o("coral_scatter_wake.txt");              // four times around: thrust with the blade rate
        for(double q : {0.2, 0.6, 1.0}) for(int a = 0; a < 360; a += 10) o << q << " " << a << " " << 0.8 + 0.1*std::cos(4.0*a*M_PI/180.0) + 0.1*q*std::cos(a*M_PI/180.0) << " 0 0\n";
    }
    const std::string hull = "acoustic_hull coral_scatter_half.gdf scale 0.4 at 0.56 0.05 0 moving ship";
    const std::vector<Vec3> X{Vec3(6.0, 2.0, -5.0), Vec3(-1.0, 0.5, -0.6), Vec3(0.0, 0.0, -40.0)};
    const double f = 4.0*rps, w = 2.0*M_PI*f, k = w/1500.0;
    // of forces and sources in the frame of the ship: what the sphere adds
    auto of = [&](const Vec3 &y, cd m, const Vec3 &F, const Vec3 &x) {return field((y - at_s)/Rs, m/Rs, F/(Rs*Rs), (x - at_s)/Rs, k*Rs, true, true);};
    {
        const result r = run(case_of(hull, "acoustic_arc R 0 0 0 radius 40 plane yz n 4 moving ship\n"));
        double e = 0.0, e2 = 0.0, e3 = 0.0;
        const int n = 60;                                       // the revolution that the hull hears
        const size_t first = std::upper_bound(r.t.begin(), r.t.end(), 0.9/rps - 1e-6) - r.t.begin();
        std::vector<cd> want(3, 0.0);
        for(int s = 0; s < n; ++s)
            for(const fwh_panel &q : r.last.at(first + s))
            {
                const fwh_strength a = strength(fwh_surface::impermeable, q, Vec3::Zero(), 1500.0, 1000.0);
                const double t = r.t[first + s];
                for(int o = 0; o < 3; ++o) want[o] += 2.0/n*std::polar(1.0, -w*t)*of(q.y - Vec3(V*t, 0.0, 0.0), I*w*a.q, a.F, X[o]);
            }
        const bool all = r.r.size() == 3 && r.tones.size() == 3;
        double change = 0.0;
        for(int o = 0; o < 3 && all; ++o)
        {
            const row &a = r.r[o];
            e = larger(e, std::abs(a.hull - want[o])/std::abs(want[o]));
            e2 = larger(e2, std::abs(a.with - a.without - a.hull)/std::abs(a.with) + std::abs(a.without - r.tones[o])/std::abs(a.without));
            e3 = larger(e3, std::fabs(a.level - dB(std::abs(a.with)/std::sqrt(2.0)/1e-6)) + std::fabs(a.change - dB(std::abs(a.with)/std::abs(a.without))));
            change = larger(change, a.change);
        }
        check(all && e < 0.03, fmt("sound_hull.dat, blade rate, %g panels of the blades: what the sphere adds against the series, 3 observers: %.4f; it raises the level by up to %.2f dB", r.last.back().size(), e, change));
        check(all && e2 < 1e-3 && e3 < 3e-3, fmt("sum of the pressures, sound_tones.dat stays without the hull: %.1e, levels %.1e dB", e2, e3));
        check(all && r.arc.size() > 1 && std::fabs(r.arc.back()[0] - 270.0) < 1e-9 && std::fabs(r.arc.back()[1] - r.arc.back()[3]) < 2e-3 && std::fabs(r.arc.back()[2] - r.r[2].level) < 2e-3
              && std::fabs(r.arc.back()[1] - dB(std::abs(r.tones[2])/std::sqrt(2.0)/1e-6)) < 2e-3, "sound_hull_directivity.dat: the point below as the observer there");
        check(r.text.find("sound: A: with the hull ") != std::string::npos && r.text.find("768 panels") != std::string::npos && r.text.find("WARNING") == std::string::npos, "messages");
        check(run(case_of(hull, "", 1.0)).text.find("WARNING: P moved by") != std::string::npos, "a ship that the propeller drives away from the hull's velocity: a warning");
        // a sphere around the hub: the roots of the blades are in it and beside it
        const std::string s = run(case_of("acoustic_hull coral_scatter_whole.gdf scale 0.03 at 0 0 -0.18 moving ship")).text;
        check(r.text.find("closer to the hull") == std::string::npos && s.find("panels of the blades of P are closer to the hull") != std::string::npos, "blades close to the hull: a message");
    }
    {
        // a body beside the propeller, and the sum
        const result r = run(case_of(hull), &beside);
        double e = 0.0, e2 = 0.0;
        for(const row &a : r.r) if(a.name == "F")
        {
            const int o = a.o[0] - 'A';
            const cd z = of(beside, 0.0, Vec3(2.0, 1.0, -3.0), X[o]);
            e = larger(e, std::abs(a.hull - z)/std::abs(z));
            e2 = larger(e2, std::abs(r.r[(size_t)o*3].hull + a.hull - r.r[(size_t)o*3 + 2].hull)/std::abs(r.r[(size_t)o*3 + 2].hull));
        }
        check(r.r.size() == 9 && e < 0.02 && e2 < 1e-3, fmt("a force beside the sphere (as of a rudder) against the series: %.4f, the sum with the propeller %.1e", e, e2));
        // inside it nobody hears it
        const result q = run(case_of(hull), &within);
        double s = 0.0;
        for(const row &a : q.r) if(a.name == "F") s = larger(s, std::abs(a.with)/std::abs(a.without));
        check(q.r.size() == 9 && s < 0.02 && q.text.find("100 % of the panels of F are inside the hull") != std::string::npos, fmt("a force inside the hull: %.4f of its sound is left", s));
    }
    {
        // without the word, and with a hull that is far away
        const result r = run(case_of("")), q = run(case_of("acoustic_hull coral_scatter_half.gdf scale 0.02 at -30 40 0 moving ship"));
        double e = 0.0, s = 0.0;
        for(size_t i = 0; i < 3; ++i) {e = larger(e, std::abs(r.tones[i] - q.tones[i])); s = larger(s, std::fabs(q.r[i].change));}
        check(r.r.empty() && r.text.find("hull") == std::string::npos && q.r.size() == 3 && e == 0.0 && s < 1e-3, fmt("no files without the word; a small float far away: %.1e dB", s));
        // an observer that stays behind, one inside; no revolution yet
        const result a = run(case_of(hull, "acoustic_observer D 6 2 -5\nacoustic_observer E 0.6 0 -0.1 moving ship\n"));
        check(a.r.size() == 3 && a.text.find("D does not go with the ship") != std::string::npos && a.text.find("E is inside the hull") != std::string::npos, "observers that do not hear the hull");
        std::string t = case_of(hull);
        t.replace(t.find("from "), 5, "from 0.05 ");
        t.replace(t.find("0.05 ") + 5, t.find("\n", t.find("0.05 ")) - t.find("0.05 ") - 5, "");
        check(run(t).text.find("less than a revolution of P") != std::string::npos, "less than a revolution");
    }
    auto error = [&](const std::string &t, const std::string &word)
    {
        std::ostringstream msg;
        coral_case c;
        c.msg_out = &msg;
        c.m.msg = &msg;
        try {c.read_string(t, "."); timeint ti(c.run.ti); ti.initialize(c.m, 0.0); ti.advance(c.m, 0.0, c.run.dt);}
        catch(const std::exception &x) {if(std::string(x.what()).find(word) != std::string::npos) return true; std::cout<<"  not '"<<word<<"': "<<x.what()<<std::endl; return false;}
        std::cout<<"  no error with '"<<word<<"'"<<std::endl;
        return false;
    };
    std::string before = case_of("");
    before.insert(before.find("acoustics"), hull + "\n");
    check(error(before, "acoustics") && error(case_of(hull + "\n" + hull), "one hull") && error(case_of("acoustic_hull coral_scatter_half.gdf scale 0"), "scale") && error(case_of(hull + " nn 1"), "nn") && error(case_of("acoustic_hull coral_scatter_no.gdf"), "coral_scatter_no")
          && error(case_of("acoustic_hull coral_scatter_whole.gdf scale 0.4 at 0.56 0.05 0"), "above the water") && error(case_of("acoustic_hull coral_scatter_half.gdf scale 0.4 at 0 0 0 moving ship"), "disc of the propeller"),
          "errors of the input name what is wrong");
    for(const char *q : {"coral_scatter_half.gdf", "coral_scatter_whole.gdf", "coral_scatter_wake.txt"}) std::remove(q);
}

static void test_errors()
{
    std::cout<<"bodies and errors"<<std::endl;
    const scatter_body half(sphere(6, true), true), whole(sphere(6, false), false);
    check(half.inside(Vec3(0.2, 0.1, -0.5)) && half.inside(Vec3(0.0, 0.0, -0.9)) && !half.inside(Vec3(0.0, 0.0, -1.1)) && !half.inside(Vec3(1.2, 0.0, -0.01)) && whole.inside(Vec3(0.3, 0.0, 0.5)) && !whole.inside(Vec3(0.9, 0.9, 0.0)),
          "inside and outside");
    double A = 0.0;
    for(int i = 0; i < whole.size(); ++i) for(double w : whole.at(i).w) A += w;
    check(std::fabs(A/(4.0*M_PI) - 1.0) < 0.05 && whole.longest() > 0.1 && whole.longest() < 0.5, fmt("area %.4f of the sphere's, panels up to %.3f", A/(4.0*M_PI), whole.longest()));
    // very slow, a constant is a solution of the equation itself: p/2 - D p = p. A box: flat panels
    polygons box = sphere(6, false);
    for(auto &q : box) for(Vec3 &v : q) v = Vec3(v/v.cwiseAbs().maxCoeff()).cwiseProduct(Vec3(2.0, 1.0, 0.6));
    const int n = (int)box.size();
    const sound_vector p = sound_scatter(std::make_shared<scatter_body>(box, false), 1e-4).on_body(sound_vector::Ones(n), sound_vector::Zero(n));
    double e = 0.0;
    for(int i = 0; i < n; ++i) e = larger(e, std::abs(p(i) - 1.0));
    check(e < 1e-3, fmt("a constant pressure on a box: %.1e", e));
    // gradients on the panels, of a linear function on the box and of z on its lower half with the images: exact, as it does not look around the edges
    e = 0.0;
    for(int surface = 0; surface < 2; ++surface)
    {
        polygons q;
        for(const auto &a : box) if(!surface || (a[0] + a[1] + a[2] + a[3]).z() < -1e-9) q.push_back(a);
        const scatter_body b(q, surface);
        const Vec3 g = surface ? Vec3::UnitZ() : Vec3(0.3, -0.8, 0.5);
        for(int i = 0; i < b.size(); ++i) for(int a = 0; a < 2; ++a)
        {
            double d = -g.dot(b.at(i).e[a]);
            for(const auto &m : b.around(i)) d += m.w[a]*((m.i < 0 ? -g.dot(b.at(~m.i).c) : g.dot(b.at(m.i).c)) - g.dot(b.at(i).c));
            e = larger(e, std::fabs(d));
        }
    }
    check(e < 1e-9, fmt("gradients on the panels of a box: %.1e", e));
    check(throws([] {scatter_body(sphere(6, true), false);}), "a hull that is open at the water, without the surface");
    check(throws([] {polygons p = sphere(6, true); p.erase(p.begin()); scatter_body(p, true);}), "a panel missing");
    check(throws([] {scatter_body(sphere(6, false), true);}), "a body above the water");
    check(throws([] {scatter_body({{Vec3::Zero(), Vec3::UnitX()}}, true);}), "a panel with two vertices");
    check(throws([&] {sound_scatter(std::make_shared<scatter_body>(half), 0.0);}), "wave number 0");
    check(throws([&] {sound_harmonics(std::make_shared<scatter_body>(half), 1500.0, Vec3::Zero(), 8.0, 3, 6);}), "fewer steps than the harmonics need");
}

int main(int argc, char **argv)
{
    std::cout<<"coral_scatter_test"<<std::endl;
    const std::vector<std::pair<std::string, void(*)()>> parts{{"sphere", test_sphere}, {"turning", test_turning}, {"energy", test_energy}, {"frame", test_frame}, {"files", test_files}, {"errors", test_errors}};
    for(const auto &[name, f] : parts)
    {
        bool on = argc < 2;
        for(int i = 1; i < argc; ++i) on = on || name == argv[i];
        if(on) f();
    }
    std::cout<<(nfail ? "FAILED: " + std::to_string(nfail) : std::string("all passed"))<<std::endl;
    return nfail ? 1 : 0;
}
