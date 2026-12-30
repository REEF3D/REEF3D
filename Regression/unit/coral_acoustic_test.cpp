// REEF3D::CORAL unit test of the sound of moving surfaces (coral/acoustic): the FW-H kernel against the exact fields of
// acoustic point sources in motion (mass source, force), which stand on the panels as the input, and a rigid sphere that
// oscillates in compressible water: monopole and dipole pair in a box at rest, order in panel size (2) and time step (4);
// sources that move straight or in a circle at Mach 0.02 to 0.6 in a surface that moves with them or stays; observers at
// rest, in motion, inside the surface; impermeable surface (thickness and loading) at ka 0.1 to 3; the free surface as a
// mirror; the frame of a flow solver (medium velocity); random time steps; ranks, threads; small volumes in motion against
// their exact field and against the thickness noise of small spheres, transpiration as a part of a permeable surface; the tones of four rotating
// blade forces; the tones of turning forces and volumes with harmonics against a series in the frequency domain. The spectra: tones, power density, third octaves, levels, files. Broadband sound: the lift function of a plate in turbulence
// where its two forms meet, sections against measured spectra (Paterson and Amiet 1976), a random force that turns against the FW-H kernel,
// also below a free surface, with a moving observer and close by; strips, cells, threads. Sheet cavitation: Brown's formula by hand, against five
// tunnels and the thrusters of six ships (its errors are part of the test). The vortex from the tip: the radius of its cavity by an integral of the
// pressure, where it begins against two tunnels, its hump by hand. Trailing edges: the lift against the pressure on the plate integrated, the
// wall pressure against the curves of its authors and Goody's, a section against measured sound (Brooks and Hodgson 1981), Amiet's formula, the
// place of the source by its image in a free surface. Errors of the input.
// Author: Ahmet Soydan
#include"coral/acoustic/coral_acoustic_broadband.h"
#include"coral/acoustic/coral_acoustic_kernel.h"
#include"coral/acoustic/coral_acoustic_spectrum.h"
#include"coral/core/coral_parallel.h"
#include<algorithm>
#include<array>
#include<cmath>
#include<complex>
#include<cstdio>
#include<fstream>
#include<functional>
#include<iostream>
#include<random>
#include<string>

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
static bool throws(const std::function<void()> &f)
{
    try {f();} catch(const std::exception&) {return true;}
    return false;
}

static const double RHO = 1000.0;

// motion of a point: position, velocity, acceleration
struct motion {std::function<void(double, Vec3&, Vec3&, Vec3&)> at;};
static motion rest(const Vec3 &x0) {return {[=](double, Vec3 &x, Vec3 &v, Vec3 &a) {x = x0; v.setZero(); a.setZero();}};}
static motion straight(const Vec3 &x0, const Vec3 &v0) {return {[=](double t, Vec3 &x, Vec3 &v, Vec3 &a) {x = x0 + v0*t; v = v0; a.setZero();}};}
static motion circle(double R, double om, double ph=0.0)        // about the x axis
{
    return {[=](double t, Vec3 &x, Vec3 &v, Vec3 &a)
    {
        const double c = std::cos(om*t + ph), s = std::sin(om*t + ph);
        x = Vec3(0.0, R*c, R*s); v = Vec3(0.0, -R*om*s, R*om*c); a = -om*om*x;
    }};
}

// a point source in motion, the exact solution of the wave equation with S the retarded distance r - d.v/c:
//  volume flow q:  phi = -q/(4 pi S), p = -rho dphi/dt, u = grad phi;   force F:  p = -div(F/(4 pi S))
struct source
{
    motion m;
    std::function<double(double)> q, qd;
    double sign = 1.0;
    std::function<Vec3(double)> F, Fd;
};
static void field(const std::vector<source> &src, double c, const Vec3 &x, double t, double &p, Vec3 *u=nullptr)
{
    p = 0.0;
    if(u) u->setZero();
    for(const source &s : src)
    {
        Vec3 y, v, a;
        double tau = t;
        for(int k = 0; k < 200; ++k)
        {
            s.m.at(tau, y, v, a);
            const double r = (x - y).norm(), g = t - tau - r/c;                   // Newton
            const double d = g/(1.0 - (x - y).dot(v)/(r*c));
            tau += d;
            if(std::fabs(d) < 1e-16*(1.0 + std::fabs(t))) break;
        }
        s.m.at(tau, y, v, a);
        const Vec3 d = x - y;
        const double r = d.norm(), S = r - d.dot(v)/c, Sd = -d.dot(v)/r + (v.squaredNorm() - d.dot(a))/c;
        const Vec3 gt = -d/(c*S), gS = d/r - v/c;                                 // grad of tau; of S at fixed tau
        if(s.q)
        {
            const double q = s.sign*s.q(tau), g = s.sign*s.qd(tau)/S - q*Sd/(S*S);
            p += RHO/(4.0*M_PI)*g*r/S;
            if(u) *u -= (g*gt - q/(S*S)*gS)/(4.0*M_PI);
        }
        else
        {
            const Vec3 F = s.F(tau), g = s.Fd(tau)/S - F*Sd/(S*S);
            p -= (g.dot(gt) - F.dot(gS)/(S*S))/(4.0*M_PI);
        }
    }
}
static source tone(const motion &m, double w, double A=1e-3, double sign=1.0)
{
    source s;
    s.m = m;
    s.q = [=](double t) {return A*(std::sin(w*t) + 0.5*std::sin(2.2*w*t + 0.7));};
    s.qd = [=](double t) {return A*w*(std::cos(w*t) + 1.1*std::cos(2.2*w*t + 0.7));};
    s.sign = sign;
    return s;
}

// points of a surface about its centre
struct node {Vec3 xi, n; double dS;};
static std::vector<node> box(const Vec3 &h, double npm)
{
    std::vector<node> r;
    for(int a = 0; a < 3; ++a)
        for(int side = -1; side < 2; side += 2)
        {
            const int b = (a + 1)%3, c = (a + 2)%3;
            const int nb = std::max(1, (int)std::lround(2.0*h(b)*npm)), nc = std::max(1, (int)std::lround(2.0*h(c)*npm));
            for(int i = 0; i < nb; ++i)
                for(int j = 0; j < nc; ++j)
                {
                    node q;
                    q.n.setZero();
                    q.n(a) = side;
                    q.xi(a) = side*h(a);
                    q.xi(b) = -h(b) + (i + 0.5)*2.0*h(b)/nb;
                    q.xi(c) = -h(c) + (j + 0.5)*2.0*h(c)/nc;
                    q.dS = 4.0*h(b)*h(c)/(nb*nc);
                    r.push_back(q);
                }
        }
    return r;
}
static std::vector<node> sphere(double R, int n)        // Gauss-Legendre x trapezoidal: no error of the surface integral
{
    std::vector<node> r;
    for(int i = 0; i < n; ++i)
    {
        double z = std::cos(M_PI*(i + 0.75)/(n + 0.5)), dp = 1.0;
        for(int k = 0; k < 50; ++k)
        {
            double p1 = 1.0, p2 = 0.0;
            for(int j = 1; j <= n; ++j) {const double p3 = p2; p2 = p1; p1 = ((2*j - 1)*z*p2 - (j - 1)*p3)/j;}
            dp = n*(z*p1 - p2)/(z*z - 1.0);
            z -= p1/dp;
        }
        for(int j = 0; j < 2*n; ++j)
        {
            const double f = M_PI*(j + 0.5)/n, s = std::sqrt(1.0 - z*z);
            node q;
            q.n = Vec3(z, s*std::cos(f), s*std::sin(f));
            q.xi = R*q.n;
            q.dS = R*R*2.0/((1.0 - z*z)*dp*dp)*M_PI/n;
            r.push_back(q);
        }
    }
    return r;
}

struct watcher {Vec3 x, v = Vec3::Zero();};
struct run_setup
{
    double c = 1500.0;
    std::vector<source> src;                    // on the panels
    std::vector<source> exact;                  // at the observers (empty: src)
    std::vector<node> surf;
    motion m = rest(Vec3::Zero());              // of the surface's centre
    double spin = 0.0;                          // turns about x as well
    double dt = 1e-4, dto = 1e-4, tend = 0.1, vary = 0.0;
    std::vector<watcher> ob;
    double mirror = 1.0e300;                    // plane of a pressure-release surface
    Vec3 U = Vec3::Zero();                      // the input in a frame in which the water moves with U
    int ranks = 1;
};
struct run_result {std::vector<double> err, peak; std::vector<std::vector<double>> sig; std::vector<double> t0;};

static run_result run(const run_setup &S)
{
    std::vector<fwh_kernel> k;
    std::vector<std::vector<int>> own(S.ranks);
    for(int i = 0; i < (int)S.surf.size(); ++i) own[S.ranks > 2 ? i%(S.ranks - 1) : i%S.ranks].push_back(i);      // of 3 ranks one has none
    for(int r = 0; r < S.ranks; ++r)
    {
        k.emplace_back(S.c, RHO, S.dto);
        k[r].add_surface(fwh_surface::permeable, (int)own[r].size());
        for(const watcher &o : S.ob)
        {
            const int id = k[r].add_observer(o.x, o.v + S.U);
            if(S.mirror < 1.0e299) k[r].add_mirror(id, S.mirror, -1.0);
        }
        k[r].set_medium_velocity(S.U);
    }
    std::mt19937 gen(12345);
    std::vector<fwh_panel> P;
    for(double t = 0.0; t <= S.tend;)
    {
        Vec3 y, v, a;
        S.m.at(t, y, v, a);
        const Eigen::AngleAxisd R(S.spin*t, Vec3::UnitX());
        for(int r = 0; r < S.ranks; ++r)
        {
            P.resize(own[r].size());
            for(size_t i = 0; i < P.size(); ++i)
            {
                const node &q = S.surf[own[r][i]];
                const Vec3 xi = R*q.xi;
                P[i].n = R*q.n;
                P[i].dS = q.dS;
                P[i].v = v + Vec3(S.spin, 0.0, 0.0).cross(xi) + S.U;
                field(S.src, S.c, y + xi, t, P[i].p, &P[i].u);
                P[i].u += S.U;
                P[i].y = y + xi + S.U*t;
            }
            k[r].step(t, P);
        }
        t += S.dt*(1.0 + S.vary*(2.0*(double)gen()/(double)gen.max() - 1.0));
    }
    run_result res;
    for(int o = 0; o < (int)S.ob.size(); ++o)
    {
        double b = -1.0e300, e = 1.0e300;
        std::vector<double> sum;
        for(fwh_kernel &q : k)
        {
            double b1, e1;
            q.complete_range(o, b1, e1);
            b = std::max(b, b1);
            e = std::min(e, e1);
            const std::vector<double> g = q.signal(o);
            if(g.size() > sum.size()) sum.resize(g.size(), 0.0);
            for(size_t m = 0; m < g.size(); ++m) sum[m] += g[m];
        }
        const long i0 = (long)std::floor(b/S.dto) + 1 - k[0].first_index(), i1 = (long)std::floor(e/S.dto) - k[0].first_index();
        std::vector<double> sig;
        double err = 0.0, pk = 0.0;
        for(long m = i0; m <= i1 && m < (long)sum.size(); ++m)
        {
            const double t = (double)(m + k[0].first_index())*S.dto;
            double pe;
            field(S.exact.empty() ? S.src : S.exact, S.c, S.ob[o].x + S.ob[o].v*t, t, pe);
            err = std::max(err, std::fabs(sum[m] - pe));
            pk = std::max(pk, std::fabs(pe));
            sig.push_back(sum[m]);
        }
        res.err.push_back(sig.size() > 20 ? err/pk : 1.0e30);
        res.peak.push_back(pk);
        res.t0.push_back((double)(i0 + k[0].first_index())*S.dto);
        res.sig.push_back(std::move(sig));
    }
    return res;
}
static double worst(const run_result &r) {return *std::max_element(r.err.begin(), r.err.end());}

// the exact fields themselves: p = -rho dphi/dt and u = grad phi of a source in a circle at Mach 0.3 satisfy
// rho du/dt = -grad p, div u = -1/(rho c^2) dp/dt
static void test_exact()
{
    std::cout<<"the exact fields of the test"<<std::endl;
    const double c = 1500.0, w = 2.0*M_PI*200.0;
    source f;
    f.m = circle(0.5, 900.0);
    f.F = [=](double t) {return Vec3(3.0 + std::sin(w*t), std::cos(0.6*w*t), 0.0);};
    f.Fd = [=](double t) {return Vec3(w*std::cos(w*t), -0.6*w*std::sin(0.6*w*t), 0.0);};
    const std::vector<source> q = {tone(circle(0.5, 900.0), w)}, F = {f};
    const Vec3 x(0.7, 1.1, -0.4);
    const double t = 0.0123, h = 2e-3, ht = h/c;
    double p0, e1 = 0.0, n1 = 0.0, div = 0.0, pa, pb;
    Vec3 ua, ub;
    field(q, c, x, t + ht, pa, &ua);
    field(q, c, x, t - ht, pb, &ub);
    const Vec3 ut = (ua - ub)/(2.0*ht);
    const double pt = (pa - pb)/(2.0*ht);
    for(int i = 0; i < 3; ++i)
    {
        Vec3 d = Vec3::Zero();
        d(i) = h;
        field(q, c, x + d, t, pa, &ua);
        field(q, c, x - d, t, pb, &ub);
        e1 = std::max(e1, std::fabs(RHO*ut(i) + (pa - pb)/(2.0*h)));
        n1 = std::max(n1, std::fabs(RHO*ut(i)));
        div += (ua(i) - ub(i))/(2.0*h);
    }
    check(e1/n1 < 1e-3 && std::fabs(div + pt/(RHO*c*c))/std::fabs(pt/(RHO*c*c)) < 1e-2,
          fmt("mass source: momentum %.1e, continuity %.1e", e1/n1, std::fabs(div + pt/(RHO*c*c))/std::fabs(pt/(RHO*c*c))));
    // the force: wave equation
    double lap = 0.0, ptt;
    field(F, c, x, t, p0);
    field(F, c, x, t + ht, pa);
    field(F, c, x, t - ht, pb);
    ptt = (pa - 2.0*p0 + pb)/(ht*ht);
    for(int i = 0; i < 3; ++i)
    {
        Vec3 d = Vec3::Zero();
        d(i) = h;
        field(F, c, x + d, t, pa);
        field(F, c, x - d, t, pb);
        lap += (pa - 2.0*p0 + pb)/(h*h);
    }
    check(std::fabs(lap - ptt/(c*c))/std::fabs(ptt/(c*c)) < 1e-2, fmt("force: wave equation %.1e", std::fabs(lap - ptt/(c*c))/std::fabs(ptt/(c*c))));
}

static void test_rest()
{
    std::cout<<"surface at rest"<<std::endl;
    const double w = 2.0*M_PI*400.0;
    run_setup S;
    S.src = {tone(rest(Vec3::Zero()), w)};
    S.surf = box(Vec3(0.5, 0.5, 0.5), 30.0);
    S.dt = S.dto = 1.0/(880.0*40.0);
    S.tend = 0.035;
    S.ob = {{Vec3(30.0, 0.0, 0.0)}, {Vec3(17.0, 17.0, 17.0)}, {Vec3(1.5, 0.0, 0.0)}, {Vec3(1.2, 1.2, -1.2)}};
    run_result r = run(S);
    check(worst(r) < 1e-3, fmt("monopole in a box, observers at 1.5 to 30 m: max error %.2e < 1e-3", worst(r)));

    S.src = {tone(rest(Vec3(0.0, 0.0, 0.05)), w), tone(rest(Vec3(0.0, 0.0, -0.05)), w, 1e-3, -1.0)};
    S.ob = {{Vec3(0.0, 0.0, 30.0)}, {Vec3(20.0, 0.0, 20.0)}, {Vec3(0.0, 0.0, -1.5)}};
    r = run(S);
    check(worst(r) < 1e-3, fmt("dipole pair: max error %.2e < 1e-3", worst(r)));

    // inside the surface the integral vanishes
    S.src = {tone(rest(Vec3::Zero()), w)};
    S.ob = {{Vec3(0.2, -0.15, 0.1)}};
    r = run(S);
    double m = 0.0;
    for(double q : r.sig[0]) m = std::max(m, std::fabs(q));
    check(m/r.peak[0] < 1e-4, fmt("observer inside the surface: %.2e of the field there < 1e-4", m/r.peak[0]));

    // the terms of second order, which the linear fields do not show: a steady panel at rest with a dense, fast fluid,
    // 4 pi p' = L.r/r^2, L = p n + rho u (u.n), rho = rho0 + p/c0^2
    {
        fwh_kernel k(1500.0, RHO, 1e-3);
        k.add_surface(fwh_surface::permeable, 1);
        k.add_observer(Vec3(1.0, 2.0, 2.0));
        std::vector<fwh_panel> q(1);
        q[0].n = Vec3(0.0, 0.6, 0.8);
        q[0].dS = 0.3;
        q[0].p = 2.25e8;                                    // rho = 1100
        q[0].u = Vec3(300.0, -100.0, 200.0);
        for(int i = 0; i < 20; ++i) k.step(i*1e-3, q);
        double t0;
        const std::vector<double> g = k.complete_signal(0, t0);
        const Vec3 L = q[0].p*q[0].n + 1100.0*q[0].u*q[0].u.dot(q[0].n);
        const double pe = 0.3*L.dot(Vec3(1.0, 2.0, 2.0)/3.0)/(4.0*M_PI*9.0);
        check(g.size() > 5 && std::fabs(g[3]/pe - 1.0) < 1e-12, fmt("momentum flux of a dense, fast fluid: %.6e Pa (%.6e)", g[3], pe));
    }

    // order in space (time step small) and in time (no error in space)
    double e[3], g[3];
    S.ob = {{Vec3(1.5, 0.3, 0.2)}};
    for(int l = 0; l < 3; ++l) {S.surf = box(Vec3(0.5, 0.5, 0.5), 5.0*(1<<l)); e[l] = worst(run(S));}
    check(std::log2(e[1]/e[2]) > 1.8 && std::log2(e[1]/e[2]) < 2.3, fmt("5, 10, 20 panels per m: %.2e %.2e %.2e, order %.2f", e[0], e[1], e[2], std::log2(e[1]/e[2])));
    S.surf = sphere(0.5, 14);
    S.ob = {{Vec3(20.0, 3.0, -2.0)}};
    for(int l = 0; l < 3; ++l) {S.dt = 1.0/(880.0*10.0*(1<<l)); S.dto = 1.0/(880.0*37.0); g[l] = worst(run(S));}
    check(std::log2(g[1]/g[2]) > 3.6 && std::log2(g[1]/g[2]) < 4.4, fmt("10, 20, 40 steps per period: %.2e %.2e %.2e, order %.2f", g[0], g[1], g[2], std::log2(g[1]/g[2])));

    S.surf = sphere(0.5, 14);
    S.dt = S.dto = 1.0/(880.0*40.0);
    S.vary = 0.4;
    S.ob = {{Vec3(30.0, 0.0, 0.0)}, {Vec3(1.5, 0.0, 0.0)}};
    r = run(S);
    check(worst(r) < 2e-4, fmt("time steps +-40 %% at random: max error %.2e < 2e-4", worst(r)));
}

static void test_moving()
{
    std::cout<<"moving sources, surfaces and observers"<<std::endl;
    const double c = 1500.0, w = 2.0*M_PI*400.0;
    for(double M : {0.02, 0.3, 0.6})
    {
        run_setup S;
        const Vec3 V(M*c, 0.0, 0.0);
        S.src = {tone(straight(Vec3(-0.5*M*c*0.03, 0.05, 0.0), V), w)};
        S.m = straight(Vec3(-0.5*M*c*0.03, 0.0, 0.0), V);
        S.surf = sphere(0.4, 16);
        S.dt = S.dto = 1.0/(880.0*(M > 0.5 ? 80.0 : 40.0));
        S.tend = 0.03;
        // ahead, behind, beside the path, with the source, towards it
        S.ob = {{Vec3(40.0, 0.0, 0.0)}, {Vec3(-40.0, 0.0, 0.0)}, {Vec3(0.0, 5.0, 1.0)}, {Vec3(3.0 - 0.5*M*c*0.03, 1.0, 0.0), V}, {Vec3(30.0, 5.0, 0.0), Vec3(-0.2*c, 0.0, 30.0)}};
        const run_result r = run(S);
        check(worst(r) < 1e-4, fmt("straight at Mach %.2f: ahead %.1e, behind %.1e, beside %.1e", M, r.err[0], r.err[1], r.err[2]) + fmt(", observer with it %.1e, towards it %.1e < 1e-4", r.err[3], r.err[4]));
        // the frequencies ahead and behind: f/(1 -+ M)
        if(M == 0.3)
        {
            double f[2];
            for(int o = 0; o < 2; ++o)
            {
                // the frequency at which two tones f and 2.2 f explain the signal best (tones of 0.2 f: 5 and 11)
                double best = 1e300;
                for(double s = 0.6; s < 1.6; s += 0.0005)
                {
                    double A[4][5] = {};
                    for(size_t i = 0; i < r.sig[o].size(); ++i)
                    {
                        const double x = w*s*(double)i*S.dto, h[5] = {std::cos(x), std::sin(x), std::cos(2.2*x), std::sin(2.2*x), r.sig[o][i]};
                        for(int a = 0; a < 4; ++a) for(int b = 0; b < 5; ++b) A[a][b] += h[a]*h[b];
                    }
                    Eigen::Matrix4d N; Eigen::Vector4d R;
                    for(int a = 0; a < 4; ++a) {for(int b = 0; b < 4; ++b) N(a, b) = A[a][b]; R(a) = A[a][4];}
                    const double q = -R.dot(N.ldlt().solve(R));
                    if(q < best) {best = q; f[o] = s;}
                }
            }
            check(std::fabs(f[0]*0.7 - 1.0) < 2e-3 && std::fabs(f[1]*1.3 - 1.0) < 2e-3, fmt("Doppler shift at Mach 0.3: ahead %.4f (1/0.7 = %.4f), behind %.4f (1/1.3 = %.4f)", f[0], 1.0/0.7, f[1], 1.0/1.3));
        }
    }
    double keep = 0.0;
    for(double M : {0.02, 0.3})
    {
        const double R = 0.5, om = M*c/R, f = 2.3*om;
        run_setup S;
        S.src = {tone(circle(R, om), f)};
        S.surf = sphere(0.25, 14);
        S.m = circle(R, om);
        S.spin = om;
        S.dt = S.dto = 2.0*M_PI/(2.2*f*40.0);
        S.tend = 0.045 + 4.0*2.0*M_PI/om;
        S.ob = {{Vec3(3.0, 1.0, 0.5)}, {Vec3(0.0, 2.0, -1.0)}, {Vec3(-20.0, 30.0, 10.0)}};
        const run_result r = run(S);
        check(worst(r) < 1e-4, fmt("in a circle at Mach %.2f, surface turning with it: max error %.2e < 1e-4", M, worst(r)));
        // a surface around the whole circle, at rest
        S.surf = sphere(1.2, 32);
        S.m = rest(Vec3::Zero());
        S.spin = 0.0;
        const run_result q = run(S);
        for(size_t o = 0; o < S.ob.size(); ++o)
        {
            const double shift = std::round((q.t0[o] - r.t0[o])/S.dto);
            const long a = std::max(0L, (long)shift), b = std::max(0L, (long)-shift);
            for(size_t i = 0; a + i < r.sig[o].size() && b + i < q.sig[o].size(); ++i) keep = std::max(keep, std::fabs(r.sig[o][a + i] - q.sig[o][b + i])/r.peak[o]);
        }
        check(worst(q) < 5e-4, fmt("the same source, a surface at rest around the circle: %.2e < 5e-4", worst(q)));
    }
    check(keep < 5e-4, fmt("the two surfaces give the same sound: max difference %.2e < 5e-4", keep));
}

// a rigid sphere of radius a that oscillates with V cos(w t) along x in compressible water, small amplitude:
// phi = B h'(r) cos(theta), h = exp(ikr)/r, B h''(a) = V, p = i w rho phi (time factor exp(-i w t))
static void test_sphere()
{
    std::cout<<"impermeable surface: oscillating rigid sphere"<<std::endl;
    using cd = std::complex<double>;
    const double a = 0.5, c = 1500.0;
    for(double ka : {0.1, 1.0, 3.0})
    {
        const double k = ka/a, w = k*c, V = 1e-5*w*a;
        const cd B = V*a*a*a/(std::exp(cd(0.0, ka))*cd(2.0 - ka*ka, -2.0*ka));
        auto pr = [&](double r, double ct, double t) {return (cd(0.0, w*RHO)*B*std::exp(cd(0.0, k*r))*cd(-1.0, k*r)/(r*r)*ct*std::exp(cd(0.0, -w*t))).real();};
        const std::vector<node> s = sphere(a, 20);
        const double dt = 2.0*M_PI/(w*60.0);
        fwh_kernel K(c, RHO, dt);
        K.add_surface(fwh_surface::impermeable, (int)s.size());
        const Vec3 ob[3] = {Vec3(1.0, 0.4, 0.0), Vec3(0.0, 0.6, 1.5), Vec3(-30.0, 10.0, 5.0)};
        for(const Vec3 &x : ob) K.add_observer(x);
        std::vector<fwh_panel> P(s.size());
        for(int n = 0; n < 60*3 + (int)(0.025/dt); ++n)
        {
            const double t = n*dt;
            for(size_t i = 0; i < s.size(); ++i)
            {
                P[i].y = s[i].xi + Vec3(V/w*std::sin(w*t), 0.0, 0.0);
                P[i].v = Vec3(V*std::cos(w*t), 0.0, 0.0);
                P[i].n = s[i].n;
                P[i].dS = s[i].dS;
                P[i].p = pr(a, s[i].n(0), t);
            }
            K.step(t, P);
        }
        double e = 0.0, eT = 0.0;
        for(int o = 0; o < 3; ++o)
        {
            double t0, em = 0.0, pm = 0.0, tm = 0.0;
            const std::vector<double> g = K.complete_signal(o, t0), T = K.signal(o, 0, 0);
            const long i0 = std::lround(t0/dt) - K.first_index();
            const double r = ob[o].norm();
            for(size_t m = 0; m < g.size(); ++m)
            {
                const double pe = pr(r, ob[o](0)/r, t0 + m*dt);
                em = std::max(em, std::fabs(g[m] - pe));
                tm = std::max(tm, std::fabs(T[i0 + m] - pe));
                pm = std::max(pm, std::fabs(RHO*std::abs(cd(0.0, w)*B*cd(-1.0, k*r)/(r*r))));
            }
            e = std::max(e, g.size() > 60 ? em/pm : 1e30);
            eT = std::max(eT, tm/pm);
        }
        check(e < 1e-4 && eT > 0.1, fmt("ka = %.1f: thickness + loading, max error %.2e < 1e-4 (thickness alone misses %.0f %%)", ka, e, 100.0*eT));
    }
}

static void test_mirror()
{
    std::cout<<"free surface"<<std::endl;
    const double c = 1500.0, R = 0.5, om = 0.2*c/R, f = 1.7*om, zs = -2.0;
    auto shifted = [&](double sgn) {const motion m = circle(R, om); return motion{[=](double t, Vec3 &x, Vec3 &v, Vec3 &a) {m.at(t, x, v, a); x(2) = sgn*(x(2) + zs); v(2) *= sgn; a(2) *= sgn;}};};
    run_setup S;
    S.src = {tone(shifted(1.0), f), tone(shifted(-1.0), f, 1e-3, -1.0)};           // the field of the source below a free surface
    S.surf = sphere(0.25, 16);
    S.m = shifted(1.0);
    S.spin = om;
    S.dt = S.dto = 2.0*M_PI/(2.2*f*40.0);
    S.tend = 0.045;
    S.mirror = 0.0;
    S.ob = {{Vec3(25.0, 0.0, -5.0)}, {Vec3(3.0, 2.0, -0.3)}, {Vec3(0.0, 0.0, -30.0)}, {Vec3(10.0, 0.0, -4.0), Vec3(-20.0, 0.0, 5.0)}, {Vec3(6.0, 2.0, -1e-9)}};
    const run_result r = run(S);
    const double e = std::max(std::max(r.err[0], r.err[1]), std::max(r.err[2], r.err[3]));
    check(e < 1e-4, fmt("source in a circle 2 m below it, mirrored observers (one moves): max error %.2e < 1e-4", e));
    double m = 0.0;
    for(double q : r.sig[4]) m = std::max(m, std::fabs(q));
    check(m < 1e-6*r.peak[1], fmt("pressure on the free surface: %.1e of that 0.3 m below", m/r.peak[1]));
}

static void test_frame()
{
    std::cout<<"frame of a flow solver: the water moves with U"<<std::endl;
    // the same case in the frame of the water and in one that moves; Mach 0.3, compressible
    const double c = 1500.0, w = 2.0*M_PI*400.0;
    run_setup S;
    S.src = {tone(circle(0.3, 0.2*c/0.3), w)};
    S.surf = sphere(0.7, 24);
    S.dt = S.dto = 1.0/(880.0*40.0);
    S.tend = 0.03;
    S.ob = {{Vec3(3.0, 2.0, 0.0)}, {Vec3(15.0, 0.0, 5.0), Vec3(20.0, 0.0, 0.0)}};
    const run_result a = run(S);
    S.U = Vec3(-0.3*c, 40.0, 0.0);
    const run_result b = run(S);
    double d = 0.0;
    for(int o = 0; o < 2; ++o)
        for(size_t i = 0; i < std::min(a.sig[o].size(), b.sig[o].size()); ++i) d = std::max(d, std::fabs(a.sig[o][i] - b.sig[o][i])/a.peak[o]);
    check(worst(a) < 1e-4 && worst(b) < 1e-4 && d < 1e-7, fmt("errors %.2e and %.2e < 1e-4, difference %.1e < 1e-7", worst(a), worst(b), d));
}

static void test_split()
{
    std::cout<<"ranks and threads"<<std::endl;
    const double c = 1500.0, om = 0.3*c/0.5;
    run_setup S;
    S.src = {tone(circle(0.5, om), 1.9*om)};
    S.surf = sphere(0.25, 12);
    S.m = circle(0.5, om);
    S.spin = om;
    S.dt = S.dto = 2.0*M_PI/(2.2*1.9*om*30.0);
    S.tend = 0.03;
    S.mirror = 8.0;
    S.ob = {{Vec3(3.0, 1.0, 0.5)}, {Vec3(-5.0, 7.0, 1.0)}, {Vec3(0.0, 2.0, -6.0)}};
    const run_result a = run(S);
    S.ranks = 4;
    const run_result b = run(S);
    double d = 0.0;
    bool same = true;
    for(int o = 0; o < 3; ++o)
    {
        same = same && a.sig[o].size() == b.sig[o].size() && a.t0[o] == b.t0[o] && a.sig[o].size() > 50;
        for(size_t i = 0; i < std::min(a.sig[o].size(), b.sig[o].size()); ++i) d = std::max(d, std::fabs(a.sig[o][i] - b.sig[o][i])/a.peak[o]);
    }
    check(same && d < 1e-12, fmt("4 ranks, one without panels: same times, difference %.1e < 1e-12", d));
    S.ranks = 1;
    set_threads(4);
    const run_result t = run(S);
    set_threads(1);
    check(a.sig == t.sig, "4 threads: the same to the last bit");
}

// four blade forces (thrust only) at 0.7 R in a circle, full scale: D 7.9 m, 1.6 rev/s, observer at 790 m, 30 deg from the
// shaft (the thrust is not heard in the plane of the disk); uniform inflow and a wake that raises the load by 40 %
// (Gaussian, 20 deg)
// 4 pi p' = rho d^2/dt^2 [V/(r (1 - Mr))]_ret at a point that does not move, by differences of the retarded solution
struct pulse
{
    double w, V0;
    double V(double t) const {return V0*(1.0 + 0.6*std::sin(w*t) + 0.3*std::sin(2.2*w*t + 0.7));}
    double Vt(double t) const {return V0*w*(0.6*std::cos(w*t) + 0.66*std::cos(2.2*w*t + 0.7));}
    double p(const motion &m, double c, const Vec3 &x, double t) const
    {
        auto G = [&](double te)
        {
            Vec3 y, v, a;
            double tau = te;
            for(int k = 0; k < 100; ++k)
            {
                m.at(tau, y, v, a);
                const double q = (te - tau - (x - y).norm()/c)/(1.0 - (x - y).dot(v)/((x - y).norm()*c));
                tau += q;
                if(std::fabs(q) < 1e-17) break;
            }
            m.at(tau, y, v, a);
            return V(tau)/((x - y).norm() - (x - y).dot(v)/c);
        };
        const double h = 0.02/w, g = G(t);
        return RHO/(4.0*M_PI)*(-(G(t + 2*h) - g) - (G(t - 2*h) - g) + 16.0*(G(t + h) - g) + 16.0*(G(t - h) - g))/(12.0*h*h);
    }
};

static void test_volume()
{
    std::cout<<"small volumes, transpiration"<<std::endl;
    const double c = 1500.0, R = 0.5, zs = 2.0;
    double e[2] = {0.0, 0.0}, rough = 0.0;
    std::string o;
    for(int n = 0; n < 2; ++n)          // 40 and 20 steps per period
        for(double M : {0.0, 0.02, 0.3})
            for(int k = 0; k < (M > 0.0 ? 2 : 1); ++k)
            {
                const double om = M*c/R;
                const pulse q{k ? 2.3*om : 2.0*M_PI*400.0, 1e-4};
                const motion m = M == 0.0 ? rest(Vec3(0.1, 0.0, 0.0)) : k ? circle(R, om) : straight(Vec3(-0.015*M*c, 0.05, 0.0), Vec3(M*c, 0.0, 0.0));
                const Vec3 U(-0.1*c, 30.0, 0.0);                        // of the water in the frame of the input
                const double dt = 2.0*M_PI/(2.2*q.w*(n ? 20.0 : 40.0));
                fwh_kernel K(c, RHO, dt);
                K.add_surface(fwh_surface::impermeable, 0);
                K.add_surface(fwh_surface::volume, 1);
                const std::vector<watcher> ob = {{Vec3(3.0, 1.0, 0.5)}, {Vec3(-20.0, 30.0, 10.0)}, {Vec3(4.0, -3.0, 1.0), Vec3(0.1*c, 0.0, -0.05*c)}, {Vec3(0.0, 2.0, 1.2)}};
                for(const watcher &x : ob) K.add_observer(x.x, x.v + U);
                K.add_mirror(3, zs, -1.0);
                K.set_medium_velocity(U);
                std::vector<fwh_panel> P(1);
                const int steps = 20 + (int)std::ceil((0.04 + 3.0*2.0*M_PI/q.w)/dt);
                for(int i = 0; i < steps; ++i)
                {
                    Vec3 v, a;
                    const double t = i*dt;
                    m.at(t, P[0].y, v, a);
                    P[0].y += U*t;
                    P[0].V = q.V(t);
                    P[0].Vt = q.Vt(t);
                    K.step(t, P);
                }
                motion image = m;
                image.at = [m, zs](double t, Vec3 &x, Vec3 &v, Vec3 &a) {m.at(t, x, v, a); x(2) = 2.0*zs - x(2); v(2) *= -1.0; a(2) *= -1.0;};
                double worst = 0.0;
                for(size_t i = 0; i < ob.size(); ++i)
                {
                    double t0, d = 0.0, pk = 0.0, co = 0.0;
                    const std::vector<double> g = K.complete_signal((int)i, t0);
                    for(size_t j = 0; j < g.size(); j += 3)
                    {
                        const double t = t0 + (double)j*dt;
                        const Vec3 x = ob[i].x + ob[i].v*t;
                        double pe = q.p(m, c, x, t);
                        if(i == 3) pe -= q.p(image, c, x, t);
                        d = std::max(d, std::fabs(g[j] - pe));
                        pk = std::max(pk, std::fabs(pe));
                        // the formula for a volume at rest at the centre of the circle
                        co = std::max(co, std::fabs(q.p(rest(Vec3::Zero()), c, x, t) - pe));
                    }
                    worst = std::max(worst, g.size() > 60 ? d/pk : 1e30);
                    if(n == 0 && k == 1 && M == 0.02 && i == 0) rough = co/pk;
                }
                e[n] = std::max(e[n], worst);
                if(n == 0) o += fmt(k ? ", circle %.2f: %.1e" : M == 0.0 ? " at rest %1.0f: %.1e" : ", straight, Mach %.2f: %.1e", M, worst);
            }
    check(e[0] < 1e-4, "against the exact field:" + o + " < 1e-4");
    check(std::log2(e[1]/e[0]) > 3.0, fmt("half as many steps: %.1e, order %.1f", e[1], std::log2(e[1]/e[0])));
    check(rough > 0.05, fmt("the compact formula for a volume at rest misses %.0f %% at 3 m from a circle of 0.5 m, Mach 0.02", 100.0*rough));

    // a force on the water that turns and changes, at a moving point: p' = - div [F/(4 pi r (1 - Mr))]
    std::string of;
    double ef = 0.0;
    for(int k = 0; k < 3; ++k)
    {
        const double M = k == 1 ? 0.02 : 0.3, om = M*c/R, w = k ? 2.3*om : 2.0*M_PI*400.0, dt = 2.0*M_PI/(2.2*w*40.0);
        const motion m = k ? circle(R, om) : straight(Vec3(-0.015*M*c, 0.05, 0.0), Vec3(M*c, 0.0, 0.0));
        auto F = [w](double t) {return Vec3(1.0 + 0.5*std::sin(w*t), std::cos(2.2*w*t), 0.4*std::sin(1.3*w*t + 0.5));};
        auto G = [&](const Vec3 &x, double te)
        {
            Vec3 y, v, a;
            double tau = te;
            for(int j = 0; j < 100; ++j)
            {
                m.at(tau, y, v, a);
                const double q = (te - tau - (x - y).norm()/c)/(1.0 - (x - y).dot(v)/((x - y).norm()*c));
                tau += q;
                if(std::fabs(q) < 1e-17) break;
            }
            m.at(tau, y, v, a);
            return Vec3(F(tau)/((x - y).norm() - (x - y).dot(v)/c));
        };
        fwh_kernel K(c, RHO, dt);
        K.add_surface(fwh_surface::volume, 1);
        const watcher ob = {Vec3(3.0, 1.0, 0.5), Vec3(0.1*c, 0.0, -0.05*c)};
        K.add_observer(ob.x, ob.v);
        std::vector<fwh_panel> P(1);
        for(int i = 0; i < 300; ++i)
        {
            Vec3 v, a;
            m.at(i*dt, P[0].y, v, a);
            const Vec3 f = F(i*dt);
            P[0].p = -f.norm();
            P[0].n = -f/f.norm();
            P[0].dS = 1.0;
            K.step(i*dt, P);
        }
        double t0, d = 0.0, pk = 0.0;
        const std::vector<double> g = K.complete_signal(0, t0);
        for(size_t j = 0; j < g.size(); j += 3)
        {
            const double t = t0 + (double)j*dt, h = 2e-3;
            const Vec3 x = ob.x + ob.v*t;
            double pe = 0.0;
            for(int i = 0; i < 3; ++i)
            {
                const Vec3 b = h*Vec3::Unit(i);
                pe -= (G(x - 2.0*b, t)(i) - 8.0*G(x - b, t)(i) + 8.0*G(x + b, t)(i) - G(x + 2.0*b, t)(i))/(12.0*h)/(4.0*M_PI);
            }
            d = std::max(d, std::fabs(g[j] - pe));
            pk = std::max(pk, std::fabs(pe));
        }
        const double e1 = g.size() > 60 ? d/pk : 1e30;
        ef = std::max(ef, e1);
        of += fmt(k ? ", circle %.2f: %.1e" : " straight, Mach %.2f: %.1e", M, e1);
    }
    check(ef < 1e-4, "a force there against the exact field:" + of + " < 1e-4");

    // the thickness noise of a small sphere that pulsates and moves is that of its volume
    const double om = 0.1*c/R, w = 2.3*om, dt = 2.0*M_PI/(2.2*w*40.0);
    const motion m = circle(R, om);
    double er[2];
    for(int k = 0; k < 2; ++k)
    {
        const double a0 = k ? 0.02 : 0.04;
        const std::vector<node> s = sphere(1.0, 12);
        fwh_kernel K(c, RHO, dt);
        K.add_surface(fwh_surface::impermeable, (int)s.size());
        K.add_surface(fwh_surface::volume, 1);
        K.add_observer(Vec3(1.0, 0.4, 0.3));
        std::vector<fwh_panel> P(s.size() + 1);
        for(int i = 0; i < 300; ++i)
        {
            const double t = i*dt, a = a0*(1.0 + 0.2*std::sin(w*t)), at = a0*0.2*w*std::cos(w*t);
            Vec3 y, v, b;
            m.at(t, y, v, b);
            for(size_t j = 0; j < s.size(); ++j) {P[j].y = y + a*s[j].n; P[j].v = v + at*s[j].n; P[j].n = s[j].n; P[j].dS = a*a*s[j].dS;}
            P.back().y = y;
            P.back().V = 4.0/3.0*M_PI*a*a*a;
            P.back().Vt = 4.0*M_PI*a*a*at;
            K.step(t, P);
        }
        const std::vector<double> x = K.signal(0, 0, 0), y = K.signal(0, 1, 0);
        double b, f, d = 0.0, pk = 0.0;
        K.complete_range(0, b, f);
        for(long i = (long)std::floor(b/dt) + 1; i <= (long)std::floor(f/dt); ++i)
        {
            const size_t j = (size_t)(i - K.first_index());
            d = std::max(d, std::fabs(x[j] - y[j]));
            pk = std::max(pk, std::fabs(y[j]));
        }
        er[k] = d/pk;
    }
    check(er[1] < 1e-3 && er[0]/er[1] > 3.5, fmt("thickness noise of a sphere of 0.02 m in a circle, its volume: %.1e; of 0.04 m %.1e", er[1], er[0]));

    // permeable = impermeable + transpiration
    std::mt19937 gen(7);
    auto rnd = [&]() {return 2.0*(double)gen()/(double)gen.max() - 1.0;};
    fwh_kernel A(c, RHO, 1e-4), B(c, RHO, 1e-4);
    A.add_surface(fwh_surface::permeable, 5);
    B.add_surface(fwh_surface::impermeable, 5);
    B.add_surface(fwh_surface::transpiration, 5);
    for(fwh_kernel *k : {&A, &B}) {k->add_observer(Vec3(3.0, 1.0, 0.5)); k->set_medium_velocity(Vec3(5.0, -3.0, 0.0));}
    for(int i = 0; i < 80; ++i)
    {
        std::vector<fwh_panel> P(5);
        for(fwh_panel &q : P)
        {
            q.y = Vec3(rnd(), rnd(), rnd()); q.v = 20.0*Vec3(rnd(), rnd(), rnd()); q.n = Vec3(rnd(), rnd(), rnd()).normalized();
            q.dS = 0.1 + 0.05*rnd(); q.p = 1e5*rnd(); q.u = 20.0*Vec3(rnd(), rnd(), rnd());
        }
        A.step(i*1e-4, P);
        P.insert(P.end(), P.begin(), P.begin() + 5);
        B.step(i*1e-4, P);
    }
    double t0, d = 0.0, pk = 0.0;
    const std::vector<double> x = A.complete_signal(0, t0), y = B.complete_signal(0, t0);
    for(size_t i = 0; i < x.size(); ++i) {d = std::max(d, std::fabs(x[i] - y[i])); pk = std::max(pk, std::fabs(x[i]));}
    check(x.size() == y.size() && x.size() > 20 && d < 1e-11*pk, fmt("a permeable surface is an impermeable one and transpiration: %.1e", d/pk));
}

// quadrupoles: a point of them in motion (longitudinal, lateral, any tensor that turns), and the stress around a sphere
static void test_quadrupole()
{
    std::cout<<"quadrupoles"<<std::endl;
    const double c = 1500.0, R = 0.5, zs = 2.0;
    typedef std::function<Mat3(double)> tensor;
    // d^2/dx_i dx_j [Q_ij/(4 pi S)] from the exact field of forces, -d/dx_i [F_i/(4 pi S)]: minus its derivatives
    auto exact = [&](const motion &m, const tensor &Q, const tensor &Qd, const Vec3 &x, double t)
    {
        const double h = 0.02, w[3] = {45.0/60.0, -9.0/60.0, 1.0/60.0};
        double p = 0.0;
        for(int j = 0; j < 3; ++j)
        {
            source s;
            s.m = m;
            s.F = [&Q, j](double tau) {return Vec3(Q(tau).col(j));};
            s.Fd = [&Qd, j](double tau) {return Vec3(Qd(tau).col(j));};
            for(int k = 0; k < 3; ++k)
                for(int g = -1; g < 2; g += 2)
                {
                    double f;
                    field({s}, c, x + g*(k + 1)*h*Vec3::Unit(j), t, f);
                    p -= g*w[k]*f/h;
                }
        }
        return p;
    };
    double e[2] = {0.0, 0.0}, far = 0.0;
    std::string o;
    for(int n = 0; n < 2; ++n)          // 40 and 20 steps per period
        for(int kind = 0; kind < 3; ++kind)
            for(double M : {0.0, 0.02, 0.3})
            {
                // longitudinal at rest or straight, lateral in a circle, any tensor straight and in a circle
                const bool turn = M > 0.0 && (kind == 1 || (kind == 2 && M < 0.1));
                const double om = M*c/R, w = turn ? 2.3*om : 2.0*M_PI*400.0, dt = 2.0*M_PI/(2.2*w*(n ? 20.0 : 40.0));
                const motion m = M == 0.0 ? rest(Vec3(0.1, 0.0, 0.0)) : turn ? circle(R, om) : straight(Vec3(-0.015*M*c, 0.05, 0.0), Vec3(M*c, 0.0, 0.0));
                Mat3 A = Mat3::Zero(), B = Mat3::Zero();
                if(kind == 0) A(0, 0) = 1.0;
                if(kind == 1) A(0, 1) = A(1, 0) = 1.0;
                if(kind == 2) {A<<1.0, 0.3, -0.4, 0.3, -0.7, 0.8, -0.4, 0.8, 0.5; B<<0.2, -0.5, 0.1, -0.5, 0.9, 0.3, 0.1, 0.3, -0.6;}
                const tensor Q = [=](double t) {return Mat3(std::sin(w*t)*A + (0.3 + std::cos(2.2*w*t + 0.7))*B);};
                const tensor Qd = [=](double t) {return Mat3(w*std::cos(w*t)*A - 2.2*w*std::sin(2.2*w*t + 0.7)*B);};
                const Vec3 U(-0.1*c, 30.0, 0.0);                        // of the water in the frame of the input
                fwh_kernel K(c, RHO, dt);
                K.add_surface(fwh_surface::impermeable, 0);
                K.add_surface(fwh_surface::quadrupole, 1);
                const std::vector<watcher> ob = {{Vec3(3.0, 1.0, 0.5)}, {Vec3(-20.0, 30.0, 10.0)}, {Vec3(4.0, -3.0, 1.0), Vec3(0.1*c, 0.0, -0.05*c)}, {Vec3(0.4, 2.0, 1.2)}};
                for(const watcher &x : ob) K.add_observer(x.x, x.v + U);
                K.add_mirror(3, zs, -1.0);
                K.set_medium_velocity(U);
                std::vector<fwh_panel> P(1);
                const int steps = 20 + (int)std::ceil((0.04 + 3.0*2.0*M_PI/w)/dt);
                for(int i = 0; i < steps; ++i)
                {
                    Vec3 v, a;
                    const double t = i*dt, V = 2.0 + std::sin(0.7*w*t);          // stress and size of the cell apart: only their product counts
                    m.at(t, P[0].y, v, a);
                    P[0].y += U*t;
                    const Mat3 q = Q(t)/V;
                    const double T[6] = {q(0, 0), q(1, 1), q(2, 2), q(1, 2), q(2, 0), q(0, 1)};
                    std::copy(T, T + 6, P[0].T);
                    P[0].V = V;
                    K.step(t, P);
                }
                // the mirror image: the place and the tensor
                motion image = m;
                image.at = [m, zs](double t, Vec3 &x, Vec3 &v, Vec3 &a) {m.at(t, x, v, a); x(2) = 2.0*zs - x(2); v(2) *= -1.0; a(2) *= -1.0;};
                const Mat3 Z = Vec3(1.0, 1.0, -1.0).asDiagonal();
                const tensor Qi = [=](double t) {return Mat3(Z*Q(t)*Z);}, Qdi = [=](double t) {return Mat3(Z*Qd(t)*Z);};
                double worst = 0.0;
                for(size_t i = 0; i < ob.size(); ++i)
                {
                    double t0, d = 0.0, pk = 0.0;
                    const std::vector<double> g = K.complete_signal((int)i, t0);
                    for(size_t j = 0; j < g.size(); j += 5)
                    {
                        const double t = t0 + (double)j*dt;
                        const Vec3 x = ob[i].x + ob[i].v*t;
                        double pe = exact(m, Q, Qd, x, t);
                        if(i == 3) pe -= exact(image, Qi, Qdi, x, t);
                        d = std::max(d, std::fabs(g[j] - pe));
                        pk = std::max(pk, std::fabs(pe));
                    }
                    worst = std::max(worst, g.size() > 60 ? d/pk : 1e30);
                }
                e[n] = std::max(e[n], worst);
                if(n == 0) o += fmt(kind == 0 ? ", longitudinal Mach %.2f: %.1e" : kind == 1 ? ", lateral %.2f: %.1e" : ", any %.2f: %.1e", M, worst);
                // far away only part 0 is left, with the second derivative
                if(n == 0 && kind == 2 && M == 0.0)
                {
                    const double r = 2000.0, x = (r - 0.1)/r;
                    fwh_kernel F(c, RHO, dt);
                    F.add_surface(fwh_surface::quadrupole, 1);
                    F.add_observer(Vec3(r, 0.0, 0.0));
                    for(int i = 0; i < 200; ++i)
                    {
                        const Mat3 q = Q(i*dt);
                        const double T[6] = {q(0, 0), q(1, 1), q(2, 2), q(1, 2), q(2, 0), q(0, 1)};
                        std::copy(T, T + 6, P[0].T);
                        P[0].y = Vec3(0.1, 0.0, 0.0);
                        P[0].V = 1.0;
                        F.step(i*dt, P);
                    }
                    const std::vector<double> p0 = F.signal(0, 0, 0), p1 = F.signal(0, 0, 1);
                    double b, f, pk = 0.0, d = 0.0;
                    F.complete_range(0, b, f);
                    for(long k = (long)std::floor(b/dt) + 1; k <= (long)std::floor(f/dt); ++k)
                    {
                        const double t = k*dt - x*r/c, pe = (-w*w*std::sin(w*t)*A(0, 0) - 4.84*w*w*std::cos(2.2*w*t + 0.7)*B(0, 0))/(4.0*M_PI*c*c*x*r);
                        const size_t a = (size_t)(k - F.first_index());
                        d = std::max({d, std::fabs(p0[a] - pe), std::fabs(p1[a])});
                        pk = std::max(pk, std::fabs(pe));
                    }
                    far = d/pk;
                }
            }
    check(e[0] < 2e-4, "a point against the exact field:" + o.substr(1) + " < 2e-4");
    check(std::log2(e[1]/e[0]) > 2.8, fmt("half as many steps: %.1e, order %.1f", e[1], std::log2(e[1]/e[0])));
    check(far < 1e-3, fmt("2000 m away: the second derivative of Q along r, the rest is gone: %.1e", far));

    // a sphere that surges as far as its radius, potential flow: the sound of its surface and of the stress between it and a surface at rest is
    // that of this surface. The cells reach from the one to the other: they move and change their size
    const double a = 0.5, b = 1.3, w = 2.0*M_PI, U0 = 0.6*w*a, cs = 1.0e7;
    auto X = [=](double t) {return Vec3(U0/w*std::sin(w*t), 0.0, 0.0);};
    auto flow = [=](const Vec3 &x, double t, double &p, Vec3 &u)
    {
        const Vec3 d = x - X(t);
        const double r = d.norm(), U = U0*std::cos(w*t), Ud = -U0*w*std::sin(w*t), k = -0.5*a*a*a;
        u = k*U*(Vec3::UnitX()/std::pow(r, 3) - 3.0*d(0)*d/std::pow(r, 5));
        p = -RHO*(k*Ud*d(0)/std::pow(r, 3) - U*u(0) + 0.5*u.squaredNorm());
    };
    const std::vector<node> S = sphere(1.0, 22);
    const int nr = 14, N = (int)S.size();
    std::vector<double> gx, gw;
    for(const node &q : sphere(1.0, nr)) if(q.n(2) > 0.0 && std::fabs(std::atan2(q.n(2), q.n(1)) - 0.5*M_PI/nr) < 1e-9) {gx.push_back(0.5*(1.0 + q.n(0))); gw.push_back(q.dS*nr/(2.0*M_PI));}
    const int steps = 200;
    const double dt = 1.0/steps;
    fwh_kernel K(cs, RHO, dt);
    K.add_surface(fwh_surface::impermeable, N);
    K.add_surface(fwh_surface::permeable, N);
    K.add_surface(fwh_surface::quadrupole, N*(int)gx.size());
    const std::vector<Vec3> ob = {Vec3(2.0, 0.5, 0.0), Vec3(0.0, 3.0, 0.0), Vec3(20.0, 10.0, 5.0)};
    for(const Vec3 &x : ob) K.add_observer(x);
    std::vector<fwh_panel> P;
    for(int i = 0; i <= steps + 10; ++i)
    {
        const double t = i*dt;
        P.clear();
        for(int k = 0; k < 2; ++k)
            for(const node &q : S)
            {
                fwh_panel f;
                f.n = q.n;
                f.y = k ? Vec3(b*q.n) : Vec3(X(t) + a*q.n);
                f.dS = q.dS*(k ? b*b : a*a);
                if(!k) f.v = Vec3(U0*std::cos(w*t), 0.0, 0.0);
                flow(f.y, t, f.p, f.u);
                P.push_back(f);
            }
        for(size_t j = 0; j < gx.size(); ++j)
            for(const node &q : S)
            {
                const double z = gx[j], r = (1.0 - z)*a + z*b;
                fwh_panel f;
                f.y = (1.0 - z)*X(t) + r*q.n;
                f.V = r*r*q.dS*(b - a - X(t).dot(q.n))*gw[j];
                double p;
                Vec3 u;
                flow(f.y, t, p, u);
                const double T[6] = {u(0)*u(0), u(1)*u(1), u(2)*u(2), u(1)*u(2), u(2)*u(0), u(0)*u(1)};
                for(int l = 0; l < 6; ++l) f.T[l] = RHO*T[l];
                P.push_back(f);
            }
        K.step(t, P);
    }
    std::string so;
    double id = 0.0;
    for(int i = 0; i < (int)ob.size(); ++i)
    {
        double x, y, d = 0.0, pk = 0.0, qk = 0.0, ek = 0.0;
        K.complete_range(i, x, y);
        std::vector<double> s[3];
        for(int k = 0; k < 3; ++k) {s[k] = K.signal(i, k, 0); const std::vector<double> z = K.signal(i, k, 1); for(size_t j = 0; j < z.size(); ++j) s[k][j] += z[j];}
        for(long k = (long)std::floor(x/dt) + 1; k <= (long)std::floor(y/dt); ++k)
        {
            const size_t j = (size_t)(k - K.first_index());
            double p;
            Vec3 u;
            flow(ob[i], k*dt, p, u);
            d = std::max(d, std::fabs(s[0][j] + s[2][j] - s[1][j]));
            ek = std::max(ek, std::fabs(s[1][j] - p));
            qk = std::max(qk, std::fabs(s[2][j]));
            pk = std::max(pk, std::fabs(s[1][j]));
        }
        id = std::max(id, d/pk);
        so += fmt(i ? ", %.2f %%" : " %.2f %%", 100.0*qk/pk);
        if(i == 0) check(ek/pk < 0.05, fmt("sphere: the surface at rest against the pressure of the flow: %.1e of it (what is outside is left out)", ek/pk));
    }
    check(id < 1e-6, fmt("sphere + stress up to a surface around it - this surface: %.1e of the sound < 1e-6; share of the stress", id) + so);
}

static void test_tones()
{
    std::cout<<"tones of rotating blade forces"<<std::endl;
    const double c = 1500.0, D = 7.9, n = 1.6, Om = 2.0*M_PI*n, R = 0.35*D, F0 = 0.155*RHO*n*n*std::pow(D, 4)/4.0, sg = 20.0*M_PI/180.0;
    const Vec3 xo(790.0*std::cos(M_PI/6.0), 0.0, 790.0*std::sin(M_PI/6.0));
    double lev[2][2][4], ex[2][4];                                                // wake, steps, tone
    for(int wake = 0; wake < 2; ++wake)
    {
        std::vector<source> s(4);
        for(int b = 0; b < 4; ++b)
        {
            const double ph = b*M_PI/2.0;
            s[b].m = circle(R, Om, ph);
            auto g = [=](double t, bool d) {const double y = std::remainder(Om*t + ph - 1.0, 2.0*M_PI), e = 0.4*wake*std::exp(-0.5*y*y/(sg*sg)); return d ? -y/(sg*sg)*Om*e : 1.0 + e;};
            s[b].F = [=](double t) {return Vec3(F0*g(t, false), 0.0, 0.0);};
            s[b].Fd = [=](double t) {return Vec3(F0*g(t, true), 0.0, 0.0);};
        }
        const int N = 480;
        std::vector<double> pe(N);
        for(int i = 0; i < N; ++i) field(s, c, xo, 2.0 + i/(n*N), pe[i]);
        const std::vector<sound_tone> te = sound_tones(pe, 2.0, 1.0/(n*N), 4.0*n, 3);
        for(int m = 1; m < 4; ++m) ex[wake][m] = sound_level(te[m].mean_square());
        for(int l = 0; l < 2; ++l)
        {
            const int steps = l ? 360 : 120;
            fwh_kernel K(c, RHO, 1.0/(n*N));
            K.add_surface(fwh_surface::impermeable, 4);
            K.add_observer(xo);
            std::vector<fwh_panel> P(4);
            for(int i = 0; i < 2*steps + 10; ++i)
            {
                const double t = i/(n*steps);
                for(int b = 0; b < 4; ++b)
                {
                    Vec3 a;
                    s[b].m.at(t, P[b].y, P[b].v, a);
                    P[b].n = Vec3::UnitX();
                    P[b].dS = 1.0;
                    P[b].p = s[b].F(t)(0);
                }
                K.step(t, P);
            }
            double t0;
            const std::vector<double> g = K.complete_signal(0, t0);
            const std::vector<sound_tone> tn = sound_tones(g, t0, K.dt(), 4.0*n, 3);
            for(int m = 1; m < 4; ++m) lev[wake][l][m] = sound_level(tn[m].mean_square());
        }
    }
    for(int l = 0; l < 2; ++l)
    {
        const double e1 = lev[1][l][1] - ex[1][1], e3 = lev[1][l][3] - ex[1][3];
        check(std::fabs(e1) < 0.01 && std::fabs(e3) < (l ? 0.01 : 0.1), fmt("%.0f steps per revolution, wake: BPF %.1f dB (error %+.4f), 3 BPF %.1f dB (error %+.4f)", l ? 360.0 : 120.0, ex[1][1], e1, ex[1][3], e3));
        check(lev[0][l][3] < ex[1][3] - 40.0, fmt("  uniform inflow: BPF %.1f dB (exact %.1f); false 3 BPF %.1f dB, %.0f dB below that of the wake", lev[0][l][1], ex[0][1], lev[0][l][3], ex[1][3] - lev[0][l][3]));
    }
}

// the tones of turning sources by another way than the kernel, without time and without differences: a series of spherical waves. Water that flows with U
// along x; a source at (x', r') that turns with Om and stands at the angle th0 (from z towards y) at t = 0, with the harmonics a_l exp(i l Om t), l = 0 .. (real
// signals), of a mass flow over the density (q) and of a force on the water, axial, tangential and radial. Amplitude p_n, p = Re sum p_n exp(i n Om t). In the mean
// over a revolution only the azimuthal order m = l - n is left of
//   exp(-iKS)/(4 pi S) = -iK/(4 pi) sum_j (2j+1) j_j(K R') h_j(K R) sum_m P_j^m(cos a) P_j^m(cos a') (j-|m|)!/(j+|m|)! exp(i m (th - th'))
// (K, S and the places after Prandtl and Glauert)
struct turning_source {double x, r, th0; std::vector<std::complex<double>> q, fx, ft, fr;};
static std::complex<double> series(double c, double U, double Om, int n, const Vec3 &X, const turning_source &o)
{
    typedef std::complex<double> cd;
    const double M = U/c, B = std::sqrt(1.0 - M*M), K = n*Om/c/B, xs = o.x/B, xo = X(0)/B, ro = std::hypot(X(1), X(2)), R = std::hypot(xo, ro), Rs = std::hypot(xs, o.r);
    const double ca = xo/R, sa = ro/R, cs = xs/Rs, ss = o.r/Rs, z = K*R, h = Rs/R, th = std::atan2(X(1), X(2)) - o.th0;
    auto A = [](int j, double u) {double t = 1.0, s = 1.0; for(int i = 1; i < 40; ++i) s += t *= -0.5*u*u/(i*(2.0*j + 2*i + 1)); return s;};       // j_j(u) (2j+1)!!/u^j
    auto at = [](const std::vector<cd> &v, int l) {return std::abs(l) >= (int)v.size() ? cd(0.0) : l == 0 ? v[0] : 0.5*(l > 0 ? v[l] : std::conj(v[-l]));};
    const int L = (int)std::max({o.q.size(), o.fx.size(), o.ft.size(), o.fr.size()});
    cd p = 0.0;
    for(int l = -L; l <= L; ++l)
    {
        const int m = l - n, a = std::abs(m), J = a + 10 + (int)(40.0/-std::log(h));
        std::vector<double> P(J + 2, 0.0), Q(J + 2, 0.0);                       // Legendre functions with the root of the factorials
        P[a] = Q[a] = 1.0;
        for(int i = 1; i <= a; ++i) {const double e = std::sqrt((2.0*i - 1)/(2.0*i)); P[a] *= e*sa; Q[a] *= e*ss;}
        auto w = [a](int j) {return std::sqrt((double)(j*j - a*a));};
        for(int j = a; j <= J; ++j) {P[j + 1] = ((2*j + 1)*ca*P[j] - (j > a ? w(j)*P[j - 1] : 0.0))/w(j + 1); Q[j + 1] = ((2*j + 1)*cs*Q[j] - (j > a ? w(j)*Q[j - 1] : 0.0))/w(j + 1);}
        std::vector<cd> b(J + 2);                                               // h_j(z) z^(j+1)/(2j-1)!!
        b[0] = cd(0, 1)*std::polar(1.0, -z); b[1] = cd(-z, 1)*std::polar(1.0, -z);
        for(int j = 1; j <= J; ++j) b[j + 1] = b[j] - z*z*b[j - 1]/((2.0*j + 1)*(2.0*j - 1));
        cd s = 0.0, sx = 0.0, sr = 0.0;
        for(int j = a; j <= J; ++j)
        {
            const double Aj = A(j, K*Rs), dR = (j*Aj - K*K*Rs*Rs*A(j + 1, K*Rs)/(2.0*j + 3))/Rs*Q[j], da = Aj*(j*cs*Q[j] - (j > a ? w(j)*Q[j - 1] : 0.0))/ss/Rs;
            const cd e = cd(0, -1)*b[j]*P[j]*std::pow(h, j);
            s += e*Aj*Q[j]; sx += e*(dR*cs - da*ss); sr += e*(dR*ss + da*cs);
        }
        const cd gx = (sx - cd(0, K*M)*s)/B;
        p += std::polar(1.0/(4.0*M_PI*R*B), m*th + K*M*(xo - xs))*(RHO*at(o.q, l)*(cd(0, n*Om)*s - U*gx) + at(o.fx, l)*gx + at(o.ft, l)*cd(0, -m)/o.r*s + at(o.fr, l)*sr);
    }
    return 2.0*p;
}

static void test_series()
{
    std::cout<<"tones of turning forces and volumes with harmonics against a series in the frequency domain"<<std::endl;
    typedef std::complex<double> cd;
    const double c = 1500.0, D = 7.9, n = 1.6;
    const int Z = 4;
    // a steady thrust and torque far away: Gutin's formula (NACA TM 1195)
    {
        const double Om = 2.0*M_PI*n, T = 1.4e6, Q = 1.8e6, r = 0.35*D, R = 1.0e6;
        double e = 0.0;
        for(int k = 0; k < 12; ++k) for(int m = Z; m <= 2*Z; m += Z)
        {
            const double a = M_PI*(k + 0.5)/12;
            const cd p = (double)Z*series(c, 0.0, Om, m, R*Vec3(std::cos(a), 0.0, std::sin(a)), {0.0, r, 0.3, {}, {T/Z}, {Q/r/Z}, {}});
            const double g = m*Om/(2.0*M_PI*c*R)*std::fabs(T*std::cos(a) + Q*c/(Om*r*r))*std::fabs(jn(m, m*Om*r/c*std::sin(a)));
            e = std::max(e, std::fabs(std::abs(p)/g - 1.0));
        }
        check(e < 1e-6, fmt("the series against Gutin's formula, 1000 km away: %.1e", e));
    }
    const std::vector<Vec3> X = {D*Vec3(0.02, 0.1, 0.62), 12.0*D*Vec3(-0.6, 0.5, -0.62), 100.0*D*Vec3(0.2, -0.7, 0.68)};
    for(int fast = 0; fast < 2; ++fast)
    {
        const double rate = fast ? 0.3*c/(0.4*D*2.0*M_PI) : n, Om = 2.0*M_PI*rate, U = fast ? 0.2*c : 8.97;       // Mach 0.02 or 0.3
        const std::vector<cd> fx = {3e5, cd(6e4, 4e4), cd(-2e4, 3e4), cd(1e4, 1e4), cd(8e3, -5e3), cd(3e3, 2e3), 0.0, 0.0, cd(6e3, 2e3)}, ft = {1e5, cd(-2e4, 2e4), cd(1e4, 5e3), 0.0, cd(-3e3, 4e3)}, fr = {2e4, cd(1e4, -8e3), 0.0, 0.0, cd(2e3, 3e3)};
        const std::vector<cd> V = {0.03, cd(0.015, 0.01), cd(0.006, -0.004), 0.0, cd(0.002, 0.003), 0.0, 0.0, 0.0, cd(0.0004, 0.0003)};
        auto sum = [](const std::vector<cd> &a, double ph, double d=0.0) {double s = 0.0; for(size_t l = 0; l < a.size(); ++l) s += ((d != 0.0 ? cd(0, l*d) : cd(1.0))*a[l]*std::polar(1.0, l*ph)).real(); return s;};
        double err[2][2][2] = {};                                               // forces or volumes; steps; harmonic
        for(int l = 0; l < 2; ++l)
        {
            const int N = l ? 240 : 120;
            fwh_kernel F(c, RHO, 1.0/(rate*N)), W(c, RHO, 1.0/(rate*N));
            F.add_surface(fwh_surface::impermeable, Z); W.add_surface(fwh_surface::volume, Z);
            for(const Vec3 &x : X) {F.add_observer(x); W.add_observer(x);}
            F.set_medium_velocity(Vec3(U, 0.0, 0.0));
            std::vector<fwh_panel> f(Z), w(Z);
            const int last = (int)(N*(2.2 + rate*110.0*D/(c - U)));
            for(int i = 0; i < last; ++i)
            {
                const double t = i/(rate*N);
                for(int b = 0; b < Z; ++b)
                {
                    const double ph = Om*t + 2.0*M_PI*b/Z, s = std::sin(ph), e = std::cos(ph), r = 0.4*D;
                    const Vec3 L = Vec3(sum(fx, ph), sum(ft, ph)*e + sum(fr, ph)*s, -sum(ft, ph)*s + sum(fr, ph)*e);
                    f[b].y = w[b].y = Vec3(0.3, r*s, r*e);
                    f[b].v = Om*r*Vec3(0.0, e, -s);
                    f[b].dS = 1.0; f[b].p = L.norm(); f[b].n = L/f[b].p;
                    w[b].V = sum(V, ph); w[b].Vt = sum(V, ph, Om);
                }
                F.step(t, f); W.step(t, w);
            }
            for(size_t o = 0; o < X.size(); ++o)
            {
                auto tones = [&](const fwh_kernel &k, int part)
                {
                    double b, e; k.complete_range((int)o, b, e);
                    const std::vector<double> q = k.signal((int)o, 0, part);
                    const long i = (long)std::floor(e/k.dt() + 1e-9) - k.first_index();
                    return sound_tones(std::vector<double>(q.begin() + (i - N + 1), q.begin() + (i + 1)), (i - N + 1 + k.first_index())*k.dt(), k.dt(), Z*rate, 2);
                };
                const std::vector<sound_tone> tf = tones(F, 1), tw = tones(W, 0);
                for(int h = 1; h <= 2; ++h)
                {
                    cd a = 0.0, v = 0.0;
                    for(int b = 0; b < Z; ++b)
                    {
                        const double ph = 2.0*M_PI*b/Z;
                        auto turn = [ph](std::vector<cd> q) {for(size_t j = 0; j < q.size(); ++j) q[j] *= std::polar(1.0, j*ph); return q;};
                        turning_source s = {0.3, 0.4*D, ph, {}, turn(fx), turn(ft), turn(fr)};
                        a += series(c, U, Om, h*Z, X[o], s);
                        s = {0.3, 0.4*D, ph, turn(V), {}, {}, {}};              // a volume: rho d2/dt2 instead of rho d/dt
                        v += cd(0, h*Z*Om)*series(c, 0.0, Om, h*Z, X[o], s);
                    }
                    err[0][l][h - 1] = std::max(err[0][l][h - 1], std::abs(cd(tf[h].a, -tf[h].b) - a)/std::abs(a));
                    err[1][l][h - 1] = std::max(err[1][l][h - 1], std::abs(cd(tw[h].a, -tw[h].b) - v)/std::abs(v));
                }
            }
        }
        // forces: order 4 in the time step. Volumes: order 2, since the third derivative of the distance comes from five source times; its part grows with the Mach number
        const std::string at = fmt(", Mach %.2f, 0.7 to 100 D away, amplitude and phase: BPF", fast ? 0.3 : 0.4*D*Om/c);
        auto say = [&](int k) {return at + fmt(" %.1e, 2 BPF %.1e with 120 steps; %.1e, %.1e with 240, order %.1f", err[k][0][0], err[k][0][1], err[k][1][0], err[k][1][1], std::log2(err[k][0][1]/err[k][1][1]));};
        check(err[0][0][0] < 2e-4 && err[0][0][1] < 3e-3 && err[0][1][1] < 0.1*err[0][0][1], "forces, water flowing" + say(0));
        check(err[1][0][0] < 5e-3 && err[1][0][1] < 1.5e-2 && err[1][1][0] < 0.3*err[1][0][0], "volumes" + say(1));
    }
}

static void test_spectrum()
{
    std::cout<<"levels and spectra"<<std::endl;
    const double dt = 1.0/4096.0;
    std::vector<double> p(8192), q(8192);
    for(size_t i = 0; i < p.size(); ++i) {p[i] = 5.0 + std::sqrt(2.0)*std::cos(2.0*M_PI*100.0*(1.0 + i*dt) + 0.4); q[i] = -p[i];}
    check(std::fabs(sound_level(sound_mean_square(p)) - 120.0) < 1e-9, fmt("1 Pa rms on a steady pressure: %.6f dB re 1 uPa (120)", sound_level(sound_mean_square(p))));
    std::vector<double> s = p;
    for(size_t i = 0; i < s.size(); ++i) s[i] += q[i];
    check(sound_mean_square(s) == 0.0, "two signals of opposite phase, added as pressures: silence");

    // tones that fit no whole number of samples per period
    std::vector<double> r(5000);
    const double f1 = 7.3, h = 1.37e-3, t0 = 0.77;
    for(size_t i = 0; i < r.size(); ++i) {const double t = t0 + i*h; r[i] = 0.3 + 2.0*std::cos(2.0*M_PI*f1*t - 1.1) + 1e-6*std::cos(2.0*M_PI*5.0*f1*t + 2.5);}
    const std::vector<sound_tone> t = sound_tones(r, t0, h, f1, 8);
    check(std::fabs(t[1].amplitude() - 2.0) < 1e-10 && std::fabs(t[1].phase() + 1.1) < 1e-10 && std::fabs(t[5].amplitude() - 1e-6) < 1e-11 && std::fabs(t[5].phase() - 2.5) < 1e-5 && t[3].amplitude() < 1e-11,
          fmt("tones: amplitude %.10f, phase %.10f; one 126 dB weaker %.6e, phase %.6f; an absent one %.0e", t[1].amplitude(), t[1].phase(), t[5].amplitude(), t[5].phase(), t[3].amplitude()));

    // power density: a sine keeps its power, white noise its density
    const sound_density d = sound_power_density(p, dt, 1024);
    check(d.segments == 15 && std::fabs(d.mean_square() - 1.0) < 1e-6, fmt("power density of the sine: integral %.8f Pa^2 (1), %.0f segments", d.mean_square(), d.segments));
    std::mt19937 gen(7);
    std::vector<double> w(1<<18);
    for(double &x : w) {x = 0.0; for(int k = 0; k < 12; ++k) x += (double)gen()/(double)gen.max(); x -= 6.0;}
    const sound_density n = sound_power_density(w, dt, 4096);
    double lo = 0.0;
    for(int m = 200; m < 1800; ++m) lo += n.S[m]/1600.0;
    check(std::fabs(n.mean_square()/sound_mean_square(w) - 1.0) < 1e-2 && std::fabs(lo*2048.0 - 1.0) < 1e-2, fmt("white noise: integral/mean square %.4f, density %.4e Pa^2/Hz (1/2048 = %.4e)", n.mean_square()/sound_mean_square(w), lo, 1.0/2048.0));

    // third octaves: the band of the tone, equal density
    const std::vector<sound_band> b = sound_third_octaves(d, 2000.0), c = sound_third_octaves(n, 1700.0);
    double in = 0.0, out = 0.0;
    for(const sound_band &x : b) (x.f0 < 100.0 && x.f1 > 100.0 ? in : out) += x.mean_square;
    double e = 0.0, sum = 0.0, gap = 0.0;
    for(size_t i = 0; i < c.size(); ++i)
    {
        sum += c[i].mean_square;
        if(c[i].fc > 100.0) e = std::max(e, std::fabs(c[i].mean_square/((c[i].f1 - c[i].f0)/2048.0) - 1.0));
        if(i) gap = std::max(gap, std::fabs(c[i].f0/c[i - 1].f1 - 1.0));
    }
    check(std::fabs(in - 1.0) < 1e-3 && out < 1e-3, fmt("third octaves of the 100 Hz tone: %.5f Pa^2 in its band, %.1e in all others", in, out));
    check(e < 0.12 && gap < 1e-12 && c.back().f1 <= 1700.0 && std::fabs(sum/((c.back().f1 - c.front().f0)/2048.0) - 1.0) < 0.02,
          fmt("third octaves of white noise: bands within %.0f %%, sum/exact %.4f, no gaps, last edge %.0f Hz", 100.0*e, sum/((c.back().f1 - c.front().f0)/2048.0), c.back().f1));

    // files
    write_sound_signals("coral_acoustic_test.tmp", t0, h, {"total", "loading"}, {r, {1.0, 2.0}});
    std::ifstream f("coral_acoustic_test.tmp");
    std::string head;
    std::getline(f, head);
    double x[3], y[3];
    f>>x[0]>>x[1]>>x[2]>>y[0]>>y[1]>>y[2];
    check(head == "# t [s] total [Pa] loading [Pa]" && std::fabs(x[1] - r[0]) < 1e-8 && y[2] == 2.0 && std::fabs(y[0] - t0 - h) < 1e-10, "file of signals: " + head);
    write_sound_tones("coral_acoustic_test.tmp", t);
    std::ifstream g("coral_acoustic_test.tmp");
    std::getline(g, head);
    g>>x[0]>>x[1]>>x[2]>>y[0];
    check(std::fabs(x[0] - f1) < 1e-8 && std::fabs(y[0] - (120.0 + 10.0*std::log10(2.0))) < 1e-6, fmt("file of tones: %.1f Hz, %.3f dB", x[0], y[0]));
    write_sound_density("coral_acoustic_test.tmp", d, 500.0);
    write_sound_bands("coral_acoustic_test.tmp", b);
    std::remove("coral_acoustic_test.tmp");
    check(throws([&] {write_sound_tones("no/such/folder/x", t);}), "a file that cannot be written is an error");
}

// a force of constant density in every direction
struct white : section_noise
{
    std::string name() const override {return "white";}
    std::complex<double> force(const sound_strip&, double, double, double, const sound_medium&) const override {return 1.0;}
};

// a strip that turns about the x axis, its normal inclined to the axis; no flow over it
static sound_strip turning(double R, double om, double t, double pitch)
{
    const double c = std::cos(om*t), s = std::sin(om*t);
    const Vec3 er(0.0, c, s), et(0.0, -s, c);
    sound_strip q;
    q.y = R*er;
    q.v = R*om*et;
    q.s = er;
    q.e = std::cos(pitch)*et + std::sin(pitch)*Vec3::UnitX();
    q.span = 1e-6;
    return q;
}

static void test_broadband()
{
    std::cout<<"broadband sound"<<std::endl;
    using cplx = std::complex<double>;
    // Fresnel's integral against a sum over many points, where the two forms meet, and far out
    double e = 0.0;
    for(double x : {1e-6, 0.01, 0.7, 3.0, 11.0, 29.0, 35.9999, 36.0, 40.0})
    {
        cplx s = 0.0;
        const int n = 200000;
        const double h = std::sqrt(x)/n;
        for(int k = 0; k < n; ++k) {const double u = (k + 0.5)*h; s += h*std::exp(cplx(0.0, -u*u));}
        e = std::max(e, std::abs(2.0/std::sqrt(2.0*M_PI)*s - sound_fresnel(x)));
    }
    check(e < 2e-9 && std::abs(sound_fresnel(1e12) - cplx(0.5, -0.5)) < 1e-6 && sound_fresnel(0.0) == 0.0, fmt("Fresnel's integral: %.1e", e));

    // the two forms of the lift where they meet; phase about the leading edge
    double dl = 0.0, dph = 0.0;
    for(double M : {0.01, 0.02, 0.1, 0.35, 0.5})
        for(double X : {-0.9, -0.5, 0.0, 0.5, 0.9})
        {
            const double K = 0.4*(1.0 - M*M)/M;
            const cplx a = turbulence_noise::lift(K, M, X, turbulence_noise::compact), b = turbulence_noise::lift(K, M, X, turbulence_noise::long_plate);
            const cplx a0 = turbulence_noise::lift(K, M, 0.0, turbulence_noise::compact), b0 = turbulence_noise::lift(K, M, 0.0, turbulence_noise::long_plate);
            dl = std::max(dl, std::fabs(20.0*std::log10(std::abs(a/b))));
            dph = std::max(dph, std::fabs(std::arg(a/a0*b0/b)));
        }
    check(dl < 1.5 && dph < 0.15, fmt("lift of the short and the long plate at mu 0.4: %.2f dB apart, change of the phase with the direction %.3f rad", dl, dph));
    const cplx in = turbulence_noise::lift(5.0, 0.3, 0.9989), at = turbulence_noise::lift(5.0, 0.3, 1.2);
    check(std::abs(in/at - 1.0) < 2e-3 && std::isfinite(std::abs(turbulence_noise::lift(5.0, 0.3, -1.0))), "along the plate: finite");

    // the spectrum in the force: that of isotropic turbulence, integrated over the wave numbers across the blade; the limits of the bands
    {
        const double u = 0.4, len = 0.3, ke = std::sqrt(M_PI)*std::tgamma(5.0/6.0)/std::tgamma(1.0/3.0)/len;
        const double A = 55.0/(9.0*std::sqrt(M_PI))*std::tgamma(5.0/6.0)/std::tgamma(1.0/3.0)*u*u/ke;
        sound_strip q;
        q.W = Vec3(30.0, 0.0, 0.0);
        q.chord = 0.2;
        q.span = 0.1;
        sound_medium m;
        m.c0 = 60.0;                                            // Mach 0.5: a wave number along the span that matters
        double worst = 0.0;
        for(double f : {2.0, 20.0, 200.0}) for(double Y : {0.0, 0.6, -1.5})
        {
            const double w = 2.0*M_PI*f, k2 = std::pow(w/30.0, 2) + std::pow(w*Y/m.c0, 2), a = std::sqrt(k2 + ke*ke);
            double Phi = 0.0;
            const int n = 4000;
            for(int i = 0; i < n; ++i)                          // kz = a tan(x)
            {
                const double x = ((i + 0.5)/n - 0.5)*M_PI, kz = a*std::tan(x), K = k2 + kz*kz, E = A*std::pow(K/(ke*ke), 2)/std::pow(1.0 + K/(ke*ke), 17.0/6.0);
                Phi += E/(4.0*M_PI*K)*(1.0 - kz*kz/K)*a/std::pow(std::cos(x), 2)*M_PI/n;
            }
            const double S = 32.0*std::pow(M_PI, 4)*m.rho*m.rho*0.01*30.0*0.1*std::norm(turbulence_noise::lift(w*0.1/30.0, 0.5, 0.2))*Phi;
            worst = std::max(worst, std::fabs(std::norm(turbulence_noise(u, len).force(q, f, 0.2, Y, m))/S - 1.0));
        }
        bool bands = true;
        for(double from : {45.0, 48.0, 53.0, 56.0, 63.0}) for(double to : {900.0, 1100.0, 1150.0})
        {
            const std::vector<sound_band> b = sound_third_octaves(from, to);
            bands = bands && b[0].f0 <= from && from < b[0].f1 && b.back().f0 <= to && to < b.back().f1;
            for(size_t i = 1; i < b.size(); ++i) bands = bands && std::fabs(b[i].f0/b[i - 1].f1 - 1.0) < 1e-12;
        }
        check(worst < 2e-4 && bands, fmt("the spectrum of the gusts against the integral of the spectrum tensor after von Karman: %.1e; third octaves between two frequencies", worst));
    }

    // NACA 0012, chord 0.23 m, span 0.53 m, behind a grid, 2.25 m above it (NASA CR-2733, figure 13, digitised within 0.2 dB): U, turbulence [%],
    // angle and level correction of the shear layer, first frequency, then dB re 20 uPa every 100 Hz; without the points that the report corrects
    // by more than 2 dB for background noise
    struct run_data {double U, w, th, a, f0; std::vector<double> L;};
    const std::vector<run_data> data = {
        {165, 4.14, 69, 1.4, 300, {78.3, 80.0, 80.5, 80.2, 80.5, 80.1, 79.0, 79.9, 77.7, 76.7, 74.7, 75.3, 72.4, 72.2, 71.2, 71.2, 71.0, 71.5, 72.2, 71.7, 71.2,
                                   70.4, 69.5, 69.6, 68.5, 67.7, 67.4, 66.1, 66.5, 65.3, 65.9, 64.7, 64.4, 63.9, 62.2, 63.5, 62.2, 63.3, 63.1, 61.7, 62.5}},
        {120, 4.14, 75, 0.8, 300, {74.6, 75.9, 76.1, 74.5, 74.3, 74.2, 71.9, 71.6, 68.9, 67.8, 64.6, 64.2, 63.9, 63.3, 62.3, 62.2, 62.3, 61.8, 62.0, 61.4, 60.9, 59.9, 59.1}},
        {90, 4.82, 79, 0.5, 300, {69.1, 70.8, 70.0, 69.5, 67.9, 66.8, 64.1, 63.9, 60.7, 59.7, 56.9, 55.1, 54.0, 54.5, 53.1}},
        {60, 3.92, 83, 0.3, 200, {60.0, 61.7, 62.9, 61.9, 59.8, 57.4, 55.9, 52.4, 52.2, 48.3}},
        {40, 4.53, 86, 0.2, 200, {52.4, 51.9, 51.3, 49.3, 46.3, 44.0, 41.3, 37.7, 36.5, 33.1, 31.2, 28.7}}};
    sound_medium air;
    air.c0 = 340.0;
    air.rho = 1.2;
    double sum = 0.0, thin = 0.0, mean = 0.0;
    int n = 0, nthin = 0;
    for(const run_data &d : data)
    {
        turbulence_noise g(0.01*d.w*d.U, 0.030);
        g.span_scale = 0.75;                                    // measured, figure 5 of the report
        sound_strip q;
        q.W = air.U = Vec3(d.U, 0.0, 0.0);
        q.chord = 0.23;
        q.span = 0.53;
        const double th = d.th*M_PI/180.0;
        for(size_t i = 0; i < d.L.size(); ++i)
        {
            const double f = d.f0 + 100.0*i;
            const std::vector<double> S = strip_sound(g, air, {{0.0, {q}}}, Vec3(2.25*std::cos(th), 0.0, 2.25*std::sin(th)), Vec3::Zero(), -1.0, 1.0, {f - 0.5, f + 0.5});
            const double r = sound_level(S[0], 20e-6) - d.a - d.L[i];
            sum += r*r; mean += r; ++n;
            if(f*0.12*0.23/d.U < 0.5) {thin += r*r; ++nthin;}
        }
    }
    check(n == 101 && std::sqrt(sum/n) < 2.5 && std::sqrt(thin/nthin) < 2.0, fmt("section in turbulence, 40 to 165 m/s, against measured spectra: mean %+.1f, rms %.2f dB (%.0f points); f thickness/U < 0.5: %.2f dB (%.0f)",
          mean/n, std::sqrt(sum/n), n, std::sqrt(thin/nthin), nthin));

    // a force of random history and constant density turns: the kernel in time against the formula, in third octaves above twice the shaft
    // rate (below, the force does not go straight on while the sound forms: +1.7 and +4.2 dB at 1.75 times the shaft rate at Mach 0.3)
    struct turn_case {const char *what; double c, om, U, weight; Vec3 x, v; bool moving_water;};
    const double R = 1.0, pitch = 0.6;
    const std::vector<turn_case> cases = {
        {"Mach 0.02", 1500.0, 30.0, 0.0, 0.0, Vec3(20.0, 0.0, 30.0), Vec3::Zero(), false},
        {"Mach 0.3, water moving", 1500.0, 450.0, 150.0, 0.0, Vec3(-20.0, 5.0, 30.0), Vec3::Zero(), true},
        {"Mach 0.3, in the plane, observer coming at Mach 0.1", 1500.0, 450.0, 0.0, 0.0, Vec3(0.0, 0.0, 2500.0), Vec3(0.0, 0.0, -150.0), false},
        {"close: 1 m from the circle", 1500.0, 30.0, 0.0, 0.0, Vec3(1.0, 0.0, 1.0), Vec3::Zero(), false},
        {"below a free surface", 1500.0, 30.0, 0.0, -1.0, Vec3(25.0, 0.0, 1.0), Vec3::Zero(), false}};
    const double fs = 24000.0, T = 4.0, fa = 60.0, fb = 1500.0;
    std::mt19937 gen(7);
    std::normal_distribution<double> gauss;
    // white noise between fa and fb, 1 N^2/Hz: tones at all multiples of 1/T with random amplitudes
    const int n0 = (int)(fa*T), n1 = (int)(fb*T), N = (int)(fs*T);
    std::vector<double> F(N, 0.0);
    {
        std::vector<cplx> z(n1 - n0), w(n1 - n0);
        for(int k = 0; k < n1 - n0; ++k) {z[k] = std::sqrt(0.5/T)*cplx(gauss(gen), gauss(gen))*std::sqrt(2.0); w[k] = std::exp(cplx(0.0, 2.0*M_PI*(n0 + k)/T/fs));}
        for(int i = 0; i < N; ++i) for(int k = 0; k < n1 - n0; ++k) {F[i] += z[k].real(); z[k] *= w[k];}
    }
    const double Sf = [&] {const sound_density d = sound_power_density(F, 1.0/fs, 4800); double s = 0.0; int m = 0; for(int k = 20; k*d.df < 1300.0; ++k) {s += d.S[k]; ++m;} return s/m;}();
    for(const turn_case &c : cases)
    {
        const double depth = c.weight != 0.0 ? 3.0 : 0.0;       // of the centre below the surface
        fwh_kernel k(c.c, RHO, 1.0/fs);
        k.add_surface(fwh_surface::volume, 1);
        const int o = k.add_observer(c.x, c.v);
        if(depth > 0.0) k.add_mirror(o, depth, c.weight);
        sound_medium m;
        m.c0 = c.c;
        m.rho = RHO;
        m.mirror = depth;
        m.weight = c.weight;
        if(c.moving_water) m.U = Vec3(c.U, 0.0, 0.0);
        k.set_medium_velocity(m.U);
        std::vector<fwh_panel> p(1);
        std::vector<sound_strips> all;
        for(int i = 0; i < N; ++i)
        {
            const double t = i/fs;
            const sound_strip q = turning(R, c.om, t, pitch);
            p[0].y = q.y;
            p[0].v = q.v;
            p[0].n = q.e.cross(q.s);
            p[0].dS = 1.0;
            p[0].p = F[i];
            k.step(t, p);
            if(i%80 == 0) all.push_back({t, {q}});
        }
        double t0;
        const std::vector<double> y = k.complete_signal(o, t0);
        const auto a = sound_third_octaves(sound_power_density(y, 1.0/fs, 4800), 900.0);
        double worst = 0.0, off = 0.0, r2 = 0.0;
        int nb = 0;
        for(const sound_band &b : a) if(b.f0 > 100.0 && b.fc > c.om/M_PI)
        {
            const std::vector<double> S = strip_sound(white(), m, all, c.x, c.v, t0, t0 + (y.size() - 1.0)/fs, {b.f0, std::sqrt(b.f0*b.f1), b.f1});
            const double d = 10.0*std::log10(Sf*(S[0]*(std::sqrt(b.f0*b.f1) - b.f0) + S[1]*(b.f1 - std::sqrt(b.f0*b.f1)))/b.mean_square);
            if(std::fabs(d) > std::fabs(worst)) worst = d;
            off += d; r2 += d*d; ++nb;
        }
        check(nb >= 8 && std::fabs(off/nb) < 0.2 && std::sqrt(r2/nb) < 0.5, std::string("random force that turns, ") + c.what + fmt(": against the kernel mean %+.2f, rms %.2f, largest %+.2f dB (%.0f bands)", off/nb, std::sqrt(r2/nb), worst, nb));
    }

    // a blade below a free surface: the same with one strip as with 30, with 3 cells as with 300; no sound on the surface; far below it and
    // at high frequency the two paths add their powers
    sound_medium w;
    w.mirror = 0.0;
    w.weight = -1.0;
    const turbulence_noise g(0.3, 0.5);
    auto blade = [](int n, double depth)
    {
        std::vector<sound_strip> s(n);
        for(int i = 0; i < n; ++i)
        {
            sound_strip &q = s[i];
            q.s = Vec3(0.0, 0.6, 0.8);
            q.e = Vec3(0.6, 0.64, -0.48);
            q.y = Vec3(0.0, 0.0, -depth) + ((i + 0.5)/n - 0.5)*2.0*q.s;
            q.v = -20.0*q.e;
            q.W = 20.0*q.e;
            q.chord = 1.0;
            q.span = 2.0/n;
        }
        return std::vector<sound_strips>{{0.0, s}};
    };
    auto cells = [](double a, double b, int n) {std::vector<double> e; for(int i = 0; i <= n; ++i) e.push_back(a*std::pow(b/a, (double)i/n)); return e;};
    auto total = [&](const std::vector<double> &S, const std::vector<double> &e) {double s = 0.0; for(size_t i = 0; i < S.size(); ++i) s += S[i]*(e[i + 1] - e[i]); return s;};
    auto sound = [&](const sound_medium &m, int n, double depth, const Vec3 &x, const std::vector<double> &c) {return total(strip_sound(g, m, blade(n, depth), x, Vec3::Zero(), -1.0, 9.0, c), c);};
    const Vec3 far(60.0, 30.0, -15.0);
    double es = 0.0, ec = 0.0;
    for(double f : {20.0, 80.0, 300.0, 1000.0, 5000.0})
    {
        const double a = sound(w, 30, 6.0, far, cells(f, 1.26*f, 300));
        es = std::max(es, std::fabs(sound(w, 1, 6.0, far, cells(f, 1.26*f, 300))/a - 1.0));
        ec = std::max(ec, std::fabs(sound(w, 30, 6.0, far, cells(f, 1.26*f, 3))/a - 1.0));
    }
    check(es < 0.02 && ec < 0.02, fmt("below a free surface: 1 strip against 30 %.1e, 3 cells per third octave against 300 %.1e", es, ec));
    sound_medium open = w;
    open.weight = 0.0;
    const std::vector<double> low = cells(5.0, 6.0, 4), high = cells(8000.0, 16000.0, 40);
    const double on = sound(w, 10, 6.0, Vec3(60.0, 30.0, 0.0), high)/sound(open, 10, 6.0, Vec3(60.0, 30.0, 0.0), high);
    const double both = 10.0*std::log10(sound(w, 10, 60.0, Vec3(60.0, 30.0, -55.0), high)/sound(open, 10, 60.0, Vec3(60.0, 30.0, -55.0), high));
    const double image = sound(open, 10, 60.0, Vec3(60.0, 30.0, 55.0), high)/sound(open, 10, 60.0, Vec3(60.0, 30.0, -55.0), high);
    check(on < 1e-14 && std::fabs(both - 10.0*std::log10(1.0 + image)) < 0.02, fmt("on the surface %.0e of the sound without it; high frequency: %+.2f dB, the sum of the powers of both paths %+.2f dB", on, both, 10.0*std::log10(1.0 + image)));
    // low frequency against the two forces with their signs, by hand
    {
        const std::vector<sound_strips> b = blade(1, 6.0);
        const sound_strip &q = b[0].s[0];
        const double f = std::sqrt(low[0]*low[1]);
        cplx p = 0.0;
        for(double z : {1.0, -1.0})
        {
            const Vec3 d = Vec3(far(0), far(1), z*far(2)) - q.y;
            const double r = d.norm(), k = 2.0*M_PI*f/w.c0, nr = q.e.cross(q.s).dot(d)/r;
            p += z*nr*(cplx(0.0, k)/r + 1.0/(r*r))/(4.0*M_PI)*std::exp(cplx(0.0, -k*r));
        }
        const double S = std::norm(p*g.force(q, f, 0.0, 0.0, open)), a = strip_sound(g, w, b, far, Vec3::Zero(), -1.0, 9.0, {low[0], low[1]})[0];
        const double c = strip_sound(g, open, b, far, Vec3::Zero(), -1.0, 9.0, {low[0], low[1]})[0];
        check(std::fabs(10.0*std::log10(a/S)) < 0.35, fmt("low frequency, force and image with their phases: %.2f dB apart (Mach 0.013 left out by hand); the surface makes %+.1f dB", 10.0*std::log10(a/S), 10.0*std::log10(a/c)));
    }

    // white force at rest close to the surface, where the near field turns the phase of the two paths by different angles: the exact field
    {
        sound_strip q;
        q.y = Vec3(0.2, 0.0, -1.0);
        q.e = Vec3(0.6, 0.0, 0.8);
        q.span = 1e-6;
        double worst = 0.0;
        for(double f : {40.0, 150.0, 400.0, 900.0}) for(const Vec3 &x : {Vec3(1.0, 0.7, -0.6), Vec3(-0.5, 0.2, -2.5)})
        {
            cplx p = 0.0;
            for(double z : {1.0, -1.0})
            {
                const Vec3 d = Vec3(x(0), x(1), z*x(2)) - q.y;
                p += z*q.e.cross(q.s).dot(d)/d.norm()*(cplx(0.0, 2.0*M_PI*f/w.c0)/d.norm() + 1.0/d.squaredNorm())/(4.0*M_PI)*std::exp(cplx(0.0, -2.0*M_PI*f/w.c0*d.norm()));
            }
            worst = std::max(worst, std::fabs(strip_sound(white(), w, {{0.0, {q}}}, x, Vec3::Zero(), -1.0, 9.0, {f*0.9999, f*1.0001})[0]/std::norm(p) - 1.0));
        }
        // an observer that rises: the sound of the image is that of blades mirrored in the surface
        std::vector<sound_strips> b = blade(10, 60.0), c = b;
        for(sound_strip &s : c[0].s) for(Vec3 *v : {&s.y, &s.v, &s.W, &s.e, &s.s}) (*v)(2) *= -1.0;
        const Vec3 x(60.0, 30.0, -25.0), v(100.0, 0.0, 400.0);
        const double sum = total(strip_sound(g, open, b, x, v, -1.0, 9.0, high), high) + total(strip_sound(g, open, c, x, v, -1.0, 9.0, high), high);
        const double d = 10.0*std::log10(total(strip_sound(g, w, b, x, v, -1.0, 9.0, high), high)/sum);
        // on the surface nothing is left, also not a density below 0
        double least = 1.0;
        for(int i = 0; i < 20; ++i) for(double s : strip_sound(g, w, blade(10, 6.0), Vec3(3.0*i, 7.0, 0.0), Vec3::Zero(), -1.0, 9.0, high)) least = std::min(least, s);
        check(worst < 1e-5 && std::fabs(d) < 0.02 && least >= 0.0, fmt("force and image at rest, close: %.1e from the exact field; observer rising at Mach 0.27: %.3f dB from the powers of blades and mirrored blades", worst, d));
    }

    // threads, times, input
    std::vector<sound_strips> all;
    for(int i = 0; i < 40; ++i) {all.push_back(blade(5, 6.0)[0]); all.back().t = 0.1*i; for(sound_strip &q : all.back().s) q.y(0) -= 0.5*i;}
    const std::vector<double> e3 = cells(10.0, 10000.0, 30), s1 = strip_sound(g, w, all, far, Vec3::Zero(), 1.0, 3.0, e3);
    set_threads(4);
    const bool same = strip_sound(g, w, all, far, Vec3::Zero(), 1.0, 3.0, e3) == s1;
    set_threads(1);
    const double r = far.norm()/w.c0;
    const std::vector<sound_strips> part(all.begin() + 10, all.begin() + 30);       // sent from 1.0 to 2.9 s, there 0.05 s later
    check(same && s1.size() == 30 && strip_sound(g, w, part, far, Vec3::Zero(), -9.0, 99.0, e3) == s1 && strip_sound(g, w, all, far, Vec3::Zero(), 4.0 + r, 9.0, e3).empty(),
          "4 threads: bitwise; only what arrives in the time that is asked for");
    {std::ofstream o("coral_acoustic_test.tmp"); o << "# r/R w L\n0.4 0.1 0.2   # inner\n\n0.8 0.3 0.4\n";}
    turbulence_noise t;
    std::string msg;
    const bool ok = t.read("coral_acoustic_test.tmp", msg);
    check(ok && std::fabs(t.velocity(0.5) - 0.15) < 1e-15 && std::fabs(t.length(0.5) - 0.25) < 1e-15 && t.velocity(0.1) == 0.1 && t.length(1.0) == 0.4, "turbulence over the radius from a file");
    int bad = 0;
    for(const char *l : {"0.4 0.1\n", "0.4 0.1 0.2 3\n", "0.4 0.1 0\n", "0.4 -1 0.2\n", "0.4 0.1 0.2\n0.3 0.1 0.2\n", "x 0.1 0.2\n", "# nothing\n"})
    {
        {std::ofstream o("coral_acoustic_test.tmp"); o << l;}
        msg.clear();
        bad += !t.read("coral_acoustic_test.tmp", msg) && !msg.empty();
    }
    std::remove("coral_acoustic_test.tmp");
    check(bad == 7 && !t.read("no_such_file", msg) && throws([&] {strip_sound(g, w, all, far, Vec3::Zero(), 0.0, 1.0, {10.0, 5.0});}) && throws([&] {strip_sound(g, w, all, far, Vec3(1600.0, 0.0, 0.0), 0.0, 1.0, e3);}),
          "errors of the file, of the frequencies, an observer faster than the sound");
}

// Brown's formula: a level given to the strips with a cavity
static void test_cavitation()
{
    std::cout<<"sheet cavitation, an empirical level"<<std::endl;
    // the blades of a propeller in the plane x = 0, in 'steps' angles, with a cavity from the radius x1 (over R) on while a blade is within 'half'
    // [degrees] of the top; D [m], n [1/s]
    struct disc
    {
        int Z; double D, n, x1, half, depth;
        std::vector<sound_strips> at(int rings, int steps) const
        {
            std::vector<sound_strips> a(steps);
            for(int i = 0; i < steps; ++i)
            {
                a[i].t = i/(n*steps);
                for(int j = 0; j < rings; ++j) for(int k = 0; k < Z; ++k)
                {
                    const double r0 = x1 + (1.0 - x1)*j/rings, r1 = x1 + (1.0 - x1)*(j + 1)/rings, r = 0.25*D*(r0 + r1), th = 360.0*(i + 0.5)/steps + 360.0*k/Z;
                    const double c = std::cos(th*M_PI/180.0), s = std::sin(th*M_PI/180.0);
                    sound_strip q;
                    q.y = Vec3(0.0, -r*s, r*c - depth);
                    q.v = 2.0*M_PI*n*r*Vec3(0.0, -c, -s);
                    q.W = -q.v;
                    q.e = Vec3(0.0, c, s);
                    q.s = Vec3(0.0, -s, c);
                    q.chord = 0.1*D;
                    q.span = 0.5*D*(r1 - r0);
                    q.place = 0.5*(r0 + r1);
                    if(std::fabs(std::remainder(th, 360.0)) < half) q.swept = (r1*r1 - r0*r0)/Z;
                    a[i].s.push_back(q);
                }
            }
            return a;
        }
    };
    sound_medium m;
    const Vec3 far(1000.0, 0.0, 0.0);                           // on the shaft: the blades neither come nor go
    auto near = [](double f) {return std::vector<double>{f*0.999, f*1.001};};
    // the formula by hand, far away, for a ring and for a sector of it: part of the disc (1 - x1^2) half/180
    double worst = 0.0;
    for(const disc &d : {disc{5, 0.75, 19.025, 0.7, 181.0, 0.0}, disc{4, 7.9, 1.6, 0.4, 60.0, 0.0}, disc{3, 3.0, 2.5, 0.9, 25.0, 0.0}})
        for(int kind : {0, 1})
        {
            const cavitation_noise b(d.Z, d.D, d.n, kind ? cavitation_noise::thruster : cavitation_noise::propeller, 100.0);
            for(double f : {130.0, 1000.0, 9000.0})
            {
                const double a = (1.0 - d.x1*d.x1)*std::min(1.0, d.half/180.0), q = d.Z*std::pow(d.D, 4)*std::pow(d.n, 3)*a;
                const double L = kind ? 133.0 + 10.0*std::log10(q/f) : 163.0 + 10.0*std::log10(q/(f*f));
                const std::vector<double> S = strip_sound(b, m, d.at(7, 72*5), far, Vec3::Zero(), -1.0, 9.0, near(f));
                worst = std::max({worst, std::fabs(sound_level(S[0]) + 60.0 - L), std::fabs(b.level(f, a) - L)});
            }
        }
    check(worst < 1e-3, fmt("a ring and two sectors of it, both formulas, 1 km away: %.4f dB from the formula by hand", worst));
    const cavitation_noise p(5, 0.75, 19.025), t(5, 0.75, 19.025, cavitation_noise::thruster);
    check(std::fabs(p.level(1000.0, 0.3) - t.level(1000.0, 0.3)) < 1e-12 && std::fabs(p.level(1e4, 0.3) - t.level(1e4, 0.3) + 10.0) < 1e-12
          && std::fabs(p.level(1000.0, 1.0) - (163.0 - 60.0 + 10.0*std::log10(5*std::pow(0.75, 4)*std::pow(19.025, 3)))) < 1e-12, "both are equal at 1 kHz; at 10 kHz that for thrusters is 10 dB higher");

    // from 50 revolutions per second (or 10 kHz) on, whole third octaves; a level is not changed by the motion, not at Mach 0.3 either
    const disc ring{5, 0.75, 19.025, 0.7, 181.0, 0.0};
    const std::vector<sound_band> bands = sound_third_octaves(100.0, 20000.0);
    std::vector<double> e;
    for(const sound_band &b : bands) for(int c = 0; c < 4; ++c) e.push_back(b.f0*std::pow(b.f1/b.f0, c/4.0));
    e.push_back(bands.back().f1);
    auto first = [&](const cavitation_noise &b)
    {
        const std::vector<double> S = strip_sound(b, m, ring.at(1, 5), far, Vec3::Zero(), -1.0, 9.0, e);
        size_t i = 0;
        while(i < S.size() && S[i] == 0.0) ++i;
        bool on = i%4 == 0;
        for(size_t k = i; k < S.size(); ++k) on = on && S[k] > 0.0;
        return on ? bands[i/4].fc : 0.0;
    };
    const double f0 = first(p), f1 = first(t), f2 = first({5, 0.75, 19.025, cavitation_noise::propeller, 500.0}), f3 = first({5, 0.75, 19.025, cavitation_noise::thruster, 1130.0});
    check(std::fabs(f0 - 1000.0) < 1e-9 && std::fabs(f1 - 1e4) < 1e-9 && std::fabs(f2 - 501.187) < 1e-3 && std::fabs(f3 - 1258.925) < 1e-3 && std::fabs(p.from() - 891.251) < 1e-3,
          fmt("nothing below the lowest third octave: %.0f and %.0f Hz, 500 Hz given %.0f, 1130 Hz given %.0f", f0, f1, f2, f3));
    disc quick = ring;
    quick.n = 1500.0*0.3/(M_PI*0.75);
    const cavitation_noise b(5, 0.75, quick.n, cavitation_noise::propeller, 100.0);
    const double w = 10.0*std::log10(strip_sound(b, m, quick.at(3, 360), Vec3(0.0, 0.0, 1000.0), Vec3::Zero(), -1.0, 9.0, near(2000.0))[0]) + 180.0 - b.level(2000.0, 1.0 - 0.49);
    // an observer that goes away at Mach 0.2 hears it from where it is when the sound arrives
    const double go = 10.0*std::log10(strip_sound(b, m, quick.at(3, 360), Vec3(0.0, 0.0, 1000.0), Vec3(0.0, 0.0, 300.0), -1.0, 9.0, near(2000.0))[0]) + 180.0 - b.level(2000.0, 1.0 - 0.49) - 20.0*std::log10(0.8);
    check(std::fabs(w) < 0.01 && std::fabs(go) < 0.05, fmt("tips at Mach 0.3, in the plane of the disc: %.4f dB from the level; observer going away at Mach 0.2 %.4f dB", w, go));

    // a free surface: the same source twice with opposite signs, by hand (without the mean over the span of a strip); nothing on the surface; the cavity at the top is closer to it
    m.weight = -1.0;
    const disc top{4, 7.9, 1.6, 0.6, 30.0, 6.0};
    disc all = top;
    all.half = 181.0;
    const cavitation_noise g(4, 7.9, 1.6, cavitation_noise::propeller, 10.0);
    const Vec3 x(300.0, 40.0, -20.0);
    double es = 0.0, low[2];
    for(double f : {20.0, 85.0, 400.0})
        for(int i = 0; i < 2; ++i)
        {
            std::vector<sound_strips> s = (i ? all : top).at(5, 90);
            for(sound_strips &q : s) for(sound_strip &k : q.s) k.v = Vec3::Zero();       // no Doppler shift by hand
            double sum = 0.0, a = 0.0;
            for(const sound_strips &q : s) for(const sound_strip &k : q.s)
            {
                const double r = (x - k.y).norm(), r2 = (x - Vec3(k.y(0), k.y(1), -k.y(2))).norm();
                sum += k.swept*(1.0/(r*r) + 1.0/(r2*r2) - 2.0*std::cos(2.0*M_PI*f*(r2 - r)/m.c0)/(r*r2))/s.size();
                a += k.swept/s.size();
            }
            const double S = strip_sound(g, m, s, x, Vec3::Zero(), -9.0, 9.0, {f*0.9999, f*1.0001})[0];
            es = std::max(es, std::fabs(10.0*std::log10(S/(1e-12*std::pow(10.0, 0.1*g.level(f, 1.0))*sum))));
            if(f < 30.0) low[i] = S/a;
        }
    double on = 0.0;
    for(double S : strip_sound(g, m, top.at(5, 90), Vec3(300.0, 40.0, 0.0), Vec3::Zero(), -9.0, 9.0, {100.0, 200.0, 5000.0})) on = std::max(on, S/std::pow(10.0, 0.1*g.level(100.0, 1.0) - 12.0)*9e4);
    const double shallow = 10.0*std::log10(low[0]/low[1]);
    check(es < 0.01 && on < 1e-12 && shallow < -1.0, fmt("below a free surface: %.4f dB from both paths by hand; on it %.0e; with the cavity at the top %.1f dB less at 20 Hz for the same part of the disc", es, on, shallow));

    // no cavity, no sound; the class for a force has no source
    disc none = top;
    none.half = 0.0;
    sound_strip one = top.at(1, 1)[0].s[0];
    one.swept = 1.0;
    check(strip_sound(g, m, none.at(3, 12), x, Vec3::Zero(), -9.0, 9.0, {100.0, 200.0})[0] == 0.0 && g.of_cavity() && !turbulence_noise(1.0, 1.0).of_cavity() && turbulence_noise(1.0, 1.0).source(one, 100.0) == 0.0
          && g.force(one, 100.0, 0.0, 0.0, m) == 0.0 && throws([] {cavitation_noise(4, 0.0, 1.0);}) && throws([] {cavitation_noise(4, 1.0, 0.0);}) && throws([] {cavitation_noise(0, 1.0, 1.0);})
          && throws([] {cavitation_noise(4, 1.0, 1.0, cavitation_noise::propeller, -5.0);}), "without a cavity no sound; errors");

    // measured. Propeller of the Princess Royal, 5 blades, scaled to 0.75 m and 19.025 1/s, five tunnels (G. Tani et al., Ocean Eng. 213, 2020, digitised):
    // radius from which on a sheet was seen, level of 3 to 12.5 kHz [dB re 1 uPa at 1 m]; conditions C1 and C3
    const double tunnel[10][2] = {{0.8, 149.45}, {0.7, 148.79}, {0.8, 150.78}, {0.75, 158.51}, {0.7, 158.18}, {0.6, 164.75}, {0.3, 154.61}, {0.8, 166.33}, {0.65, 160.42}, {0.3, 176.13}};
    double mean[2] = {0.0, 0.0}, sq[2] = {0.0, 0.0};
    m.weight = 0.0;
    for(const auto &q : tunnel)
        for(int i = 0; i < 2; ++i)
        {
            const cavitation_noise c(5, 0.75, 19.025, i ? cavitation_noise::thruster : cavitation_noise::propeller, 2000.0);
            disc d = ring;
            d.x1 = q[0];
            std::vector<double> E;
            for(int k = 0; k <= 60; ++k) E.push_back(3000.0*std::pow(12.5/3.0, k/60.0));
            const std::vector<double> S = strip_sound(c, m, d.at(4, 12), far, Vec3::Zero(), -1.0, 9.0, E);
            double s = 0.0;
            for(int k = 0; k < 60; ++k) s += S[k]*(E[k + 1] - E[k]);
            const double r = sound_level(s) + 60.0 - q[1];
            mean[i] += r/10.0;
            sq[i] += r*r/10.0;
        }
    // the same ten, with the formula at the size of each test and then the law with which the authors scaled their measurements (their equations for
    // frequency and level): diameter, shaft rate, sigma_n in C1 and C3 of the tunnels in the order above
    const double test[5][4] = {{0.22, 35.0, 2.223, 0.721}, {0.25, 17.0, 2.57, 0.72}, {0.22, 45.5, 3.081, 0.801}, {0.25, 35.0, 2.14, 1.13}, {0.22, 45.45, 2.34, 0.79}};
    double mean2 = 0.0, sq2 = 0.0;
    for(int i = 0; i < 10; ++i)
    {
        const double D = test[i % 5][0], n = test[i % 5][1], r = 1.06/test[i % 5][2 + i/5], x = tunnel[i][0];
        const double shift = 19.025/n*std::sqrt(r), law = 20.0*std::log10(std::pow(r, 0.75)*std::pow(19.025*0.75/(n*D), 1.5)*std::pow(0.75/D, 1.5));
        const cavitation_noise c(5, D, n);
        double s = 0.0;
        for(int k = 0; k < 400; ++k)
        {
            const double f0 = 3000.0*std::pow(12.5/3.0, k/400.0), f1 = 3000.0*std::pow(12.5/3.0, (k + 1)/400.0);
            s += std::pow(10.0, 0.1*(c.level(std::sqrt(f0*f1)/shift, 1.0 - x*x) + law))*(f1 - f0);
        }
        const double e = 10.0*std::log10(s) - tunnel[i][1];
        mean2 += e/10.0;
        sq2 += e*e/10.0;
    }
    const double sd2 = std::sqrt((sq2 - mean2*mean2)*10.0/9.0);
    // ducted thrusters of six ships at their highest power, 10 kHz (N. A. Brown, Dynamic Positioning Conf. 1999, figure 1, digitised): Z D^4 n^3,
    // level [dB re 1 uPa^2 m^2/Hz]. The whole disc with a cavity is the most that the formulas can give
    const double ship[6][2] = {{10274, 127.8}, {4706, 126.9}, {11499, 130.0}, {8775, 126.8}, {14189, 123.0}, {17773, 130.9}};
    double most[2] = {0.0, 0.0};
    bool above = true;
    for(const auto &q : ship)
    {
        const cavitation_noise c(1, 1.0, std::cbrt(q[0])), h(1, 1.0, std::cbrt(q[0]), cavitation_noise::thruster);
        most[0] += (c.level(1e4, 1.0) - q[1])/6.0;
        most[1] += (h.level(1e4, 1.0) - q[1])/6.0;
        above = above && h.level(1e4, 1.0) > q[1];
    }
    const double sd = std::sqrt((sq[0] - mean[0]*mean[0])*10.0/9.0);
    check(std::fabs(mean[0] - 5.8) < 0.3 && std::fabs(sd - 8.0) < 0.3 && std::fabs(mean[1] - 13.3) < 0.3, fmt("against five tunnels, 3 to 12.5 kHz, formula at the size to which they were scaled: %+.1f dB, standard deviation %.1f; that for thrusters %+.1f dB", mean[0], sd, mean[1]));
    check(std::fabs(mean2 - 7.9) < 0.1 && std::fabs(sd2 - 8.8) < 0.1, fmt("the same, formula at the size of each test, scaled as the measurements: %+.1f dB, standard deviation %.1f", mean2, sd2));
    check(above && std::fabs(most[0] + 4.4) < 0.3 && std::fabs(most[1] - 5.6) < 0.3, fmt("against ducted thrusters at 10 kHz, the whole disc with a cavity: %+.1f dB; that for thrusters %+.1f dB, above all of them", most[0], most[1]));
}

// the hump of the cavity in the vortex from the tip: its radius, frequency and level
static void test_vortex()
{
    std::cout<<"vortex from the tip, an empirical hump"<<std::endl;
    const double z = 1.2564312086;
    // the pressure in the vortex, integrated from far away: v = G/(2 pi r) (1 - exp(-z (r/c)^2))
    auto integral = [&](double u)
    {
        double s = 0.5e-8;                                      // beyond u = 1e4
        const int n = 20000;
        const double a = std::log(std::max(u, 1e-5)), b = std::log(1e4);
        for(int i = 0; i <= n; ++i) {const double x = std::exp(a + (b - a)*i/n), g = -std::expm1(-z*x*x)/x; s += (i == 0 || i == n ? 0.5 : 1.0)*g*g*(b - a)/n;}
        return s;
    };
    double e = 0.0;
    for(double u : {0.0, 0.05, 0.3, 0.8, 1.0, 1.7, 3.0, 12.0, 60.0}) e = std::max(e, std::fabs(vortex_noise::deficit(u)/integral(u) - 1.0));
    check(e < 1e-6 && std::fabs(vortex_noise::deficit(0.0) - z*std::log(2.0)) < 1e-12 && std::fabs(vortex_noise::deficit(60.0)*2.0*3600.0 - 1.0) < 1e-4, fmt("pressure in the vortex against its integral: %.1e", e));

    // the propeller of the Princess Royal in the tunnel of UNIGE
    const int Z = 5;
    const double D = 0.22, n = 35.0, rho = 998.2, nu = 1e-6, one = n*D*D;
    auto pascal = [&](double s) {return 0.5*s*rho*n*n*D*D;};
    auto tip = [&](double g, double J) {sound_vortex v; v.circulation = g*one; v.chord = 0.2885*D; v.U = n*D*std::hypot(J, 0.95*M_PI); return v;};
    // the radius: there the pressure of vapour; the vortex without a core; where it begins
    double p = 0.0;
    bool begins = true;
    for(double s : {0.4, 1.3, 2.2, 5.0})
        for(double g : {0.03, 0.045})
        {
            const vortex_noise w(Z, D, n, rho, nu, pascal(s), 5.25);
            const vortex_noise::cavity a = w.of(tip(g, 0.4)), b = w.of(tip(-g, 0.4));
            const double q = g*one/(2.0*M_PI*a.core);
            p = std::max({p, std::fabs(rho*q*q*integral(a.radius/a.core)/pascal(s) - 1.0), std::fabs(a.inception/5.25 - 1.0), std::fabs(a.radius - b.radius)/D});
            begins = begins && a.radius > 0.0 && vortex_noise(Z, D, n, rho, nu, pascal(5.249), 5.25).of(tip(g, 0.4)).radius > 0.0 && vortex_noise(Z, D, n, rho, nu, pascal(5.251), 5.25).of(tip(g, 0.4)).radius == 0.0;
        }
    const vortex_noise thin(Z, D, n, rho, nu, pascal(2.22), 1e6);
    const double bare = thin.of(tip(0.0434, 0.4)).radius*2.0*M_PI*std::sqrt(2.22)/(0.0434*D);
    check(p < 1e-6 && begins && std::fabs(bare - 1.0) < 1e-4, fmt("the pressure of vapour at the radius: %.1e; the vortex without a core: %.6f of G/(2 pi n D s^0.5); no cavity above the number at which it begins", p, bare));

    // the core of other propellers by hand: P4119 itself, and with the Reynolds number
    const vortex_noise w(Z, D, n, rho, nu, pascal(2.22));
    const double U4 = std::hypot(0.833, 0.95*M_PI), Re4 = 7.3e5*0.2775/0.4622*U4/std::hypot(0.833, 0.7*M_PI);
    sound_vortex v4 = tip(0.04, 0.4), v8 = v4;
    v4.chord = 0.2775*D;
    v4.U = Re4*nu/v4.chord;
    v8.chord = v4.chord;
    v8.U = 30.0*v4.U;
    const double c4 = w.of(v4).core/(0.5*D), c8 = w.of(v8).core/w.of(v4).core, hand = std::pow(std::log10(30.0*Re4)/std::log10(Re4), -2.58);
    // against the tests of UNIGE and ECT (G. Tani et al. 2017, figure 10): the circulation at these thrust coefficients from CORAL's panels
    const double seen[4][3] = {{0.0466, 0.383, 4.85}, {0.0364, 0.480, 3.30}, {0.0466, 0.383, 5.25}, {0.0369, 0.475, 3.87}};
    double r[4];
    for(int i = 0; i < 4; ++i) r[i] = w.of(tip(seen[i][0], seen[i][1])).inception/seen[i][2];
    check(std::fabs(c4 - 0.0102) < 1e-9 && std::fabs(c8/hand - 1.0) < 1e-9 && std::fabs(r[0] - 1.0) < 0.05 && std::fabs(r[1] - 0.89) < 0.05 && std::fabs(r[2] - 0.92) < 0.05 && std::fabs(r[3] - 0.78) < 0.05,
          fmt("core of P4119 %.4f of R; against tests of another propeller the vortex begins at %.2f and %.2f, ends at %.2f and %.2f of the measured cavitation number", c4, r[0], r[1], r[2], r[3]));

    // the shape: points of the author's figure 7.7 [dB below the top]
    auto below = [](double x) {return 10.0*std::log10(vortex_noise::shape(x));};
    double top = 0.0;
    for(double x = 0.02; x < 20.0; x *= 1.001) top = std::max(top, vortex_noise::shape(x));
    check(std::fabs(below(1.0)) < 1e-9 && top < 1.02 && std::fabs(below(1.65) + 9.7) < 0.2 && std::fabs(below(0.2) + 30.1) < 0.2 && std::fabs(below(10.0) + 25.2) < 0.2 && std::fabs(below(0.6) + 5.99) < 1.5 && std::fabs(below(20.0) - below(10.0) + 6.02) < 0.05,
          fmt("the shape: %.1f, %.1f and %.1f dB at 0.2, 1.65 and 10 fc", below(0.2), below(1.65), below(10.0)));

    // blades around, far away on the shaft: level and frequency by hand from the radius; five blades that are not correlated
    auto blades = [&](const sound_vortex &v, double depth)
    {
        std::vector<sound_strips> a(24);
        for(int i = 0; i < 24; ++i)
        {
            a[i].t = i/(24.0*n);
            for(int k = 0; k < Z; ++k) for(int j = 0; j < 3; ++j)
            {
                const double th = 2.0*M_PI*(i/24.0 + (double)k/Z), r = D*(0.2 + 0.14*j);
                sound_strip q;
                q.y = Vec3(0.0, -r*std::sin(th), r*std::cos(th) - depth);
                q.s = Vec3(0.0, -std::sin(th), std::cos(th));
                q.e = Vec3(0.0, std::cos(th), std::sin(th));
                q.chord = 0.3*D;
                q.span = 0.14*D;
                q.swept = 0.01;
                if(j == 2) q.vortex = v;
                a[i].s.push_back(q);
            }
        }
        return a;
    };
    sound_medium m;
    m.c0 = 1480.0;
    m.rho = rho;
    const Vec3 far(1000.0, 0.0, 0.0);
    const vortex_noise w5(Z, D, n, rho, nu, pascal(2.22), 5.25);
    const vortex_noise::cavity a = w5.of(tip(0.0434, 0.4));
    const double x = a.radius/D, f = vortex_noise::B*n*std::sqrt(2.22)/x, L = 10.0*std::log10(rho*rho*n*n*n*std::pow(D, 6)*5.0*std::pow(x, 4)*2.22) + vortex_noise::A;
    double worst = std::max(std::fabs(a.f/f - 1.0), std::fabs(a.level - L));
    for(double g : {0.3, 1.0, 1.3, 4.0})
        worst = std::max(worst, std::fabs(10.0*std::log10(strip_sound(w5, m, blades(tip(0.0434, 0.4), 0.0), far, Vec3::Zero(), -1.0, 9.0, {f*g*0.9999, f*g*1.0001})[0]) + 180.0 - L - below(g)));
    // the same propeller six times as large at a sixth of the speed of rotation: p r with rho n^1.5 D^3, frequency with n
    const double k = 6.0;
    sound_vortex big = tip(0.0434, 0.4);
    big.circulation *= k;
    const vortex_noise::cavity b = vortex_noise(Z, k*D, n/k, rho, nu, 0.5*2.22*rho*n*n*D*D, 5.25).of(big);
    check(worst < 1e-3 && std::fabs(b.level - a.level - 20.0*std::log10(k) - 10.0*std::log10(k)) < 1e-9 && std::fabs(b.f*k/a.f - 1.0) < 1e-12 && std::fabs(b.radius/a.radius/k - 1.0) < 1e-12,
          fmt("hump by hand: %.1e dB; a propeller 6 times as large with the same speed of the tips: %.2f dB more", worst, b.level - a.level));
    // Z blades of the energy a^2 L s rho n^2 D^2 with L ~ a, n times in a second, n D s^0.5/c0 of it heard, over a band fc: the same law (s and radius apart)
    {
        double lo = 1e9, hi = -1e9, freq = 0.0, turn = 0.0;
        for(double s0 : {0.8, 1.5, 3.0}) for(double g : {0.03, 0.045}) for(double c : {1.0, 1.7}) for(int z : {3, 6})
        {
            const double k0 = c*n, d = D/c;
            sound_vortex v = tip(g, 0.4);
            v.circulation *= k0*d*d/one;
            const vortex_noise::cavity q = vortex_noise(z, d, k0, rho, nu, 0.5*s0*rho*k0*k0*d*d, 5.25).of(v);
            const double E = q.radius*q.radius*q.radius*s0*rho*k0*k0*d*d*z*k0*rho*k0*d*std::sqrt(s0)/q.f, r = q.level - 10.0*std::log10(E);
            lo = std::min(lo, r);
            hi = std::max(hi, r);
            freq = std::max(freq, std::fabs(q.f*q.radius/d/(k0*std::sqrt(s0))/vortex_noise::B - 1.0));
        }
        // the beginning of the cavity moved: as with another inception
        for(double c : {0.9, 1.1}) {const auto q = w5.of(tip(0.0434, 0.4), c), r = vortex_noise(Z, D, n, rho, nu, pascal(2.22), 5.25*c).of(tip(0.0434, 0.4)); turn = std::max({turn, std::fabs(q.level - r.level), std::fabs(q.inception/r.inception - 1.0)});}
        check(hi - lo < 1e-9 && freq < 1e-12 && turn < 1e-9, fmt("the level is that of the energy of the cavity: %.0e dB over 24 propellers and pressures; another beginning %.0e", hi - lo, turn));
    }

    // below a free surface: with both paths by hand, nothing on it
    m.weight = -1.0;
    std::vector<sound_strips> s = blades(tip(0.0434, 0.4), 1.0);
    const Vec3 o(300.0, 40.0, -20.0);
    double sum = 0.0;
    for(const sound_strips &q : s) for(const sound_strip &c : q.s) if(c.vortex.circulation > 0.0)
    {
        const double r1 = (o - c.y).norm(), r2 = (o - Vec3(c.y(0), c.y(1), -c.y(2))).norm();
        sum += (1.0/(r1*r1) + 1.0/(r2*r2) - 2.0*std::cos(2.0*M_PI*f*(r2 - r1)/m.c0)/(r1*r2))/(Z*s.size());
    }
    const double es = 10.0*std::log10(strip_sound(w5, m, s, o, Vec3::Zero(), -1.0, 9.0, {f*0.9999, f*1.0001})[0]/(1e-12*std::pow(10.0, 0.1*L)*sum));
    const double on = strip_sound(w5, m, s, Vec3(300.0, 40.0, 0.0), Vec3::Zero(), -1.0, 9.0, {f, 1.1*f})[0]*9e4/(1e-12*std::pow(10.0, 0.1*L));
    m.weight = 0.0;
    const bool none = strip_sound(w5, m, blades(sound_vortex(), 0.0), far, Vec3::Zero(), -1.0, 9.0, {f, 1.1*f})[0] == 0.0
                      && strip_sound(vortex_noise(Z, D, n, rho, nu, pascal(5.3), 5.25), m, blades(tip(0.0434, 0.4), 0.0), far, Vec3::Zero(), -1.0, 9.0, {f, 1.1*f})[0] == 0.0;
    check(std::fabs(es) < 0.01 && on < 1e-12 && none, fmt("below a free surface: %.4f dB from both paths by hand, on it %.0e; no vortex or no cavity in it: no sound", es, on));
    check(w5.of_vortex() && !w5.of_cavity() && !turbulence_noise(1.0, 1.0).of_vortex() && !cavitation_noise(4, 1.0, 1.0).of_vortex() && w5.note(s[0].s[2], 1.0, 1.0, 0.0).find("NOT confirmed") != std::string::npos
          && throws([] {vortex_noise(0, 1.0, 1.0, 1000.0, 1e-6, 1e4);}) && throws([] {vortex_noise(4, 0.0, 1.0, 1000.0, 1e-6, 1e4);}) && throws([] {vortex_noise(4, 1.0, 0.0, 1000.0, 1e-6, 1e4);})
          && throws([] {vortex_noise(4, 1.0, 1.0, 1000.0, 1e-6, 0.0);}) && throws([] {vortex_noise(4, 1.0, 1.0, 1000.0, 0.0, 1e4);}) && throws([] {vortex_noise(4, 1.0, 1.0, 1000.0, 1e-6, 1e4, -1.0);})
          && !throws([] {vortex_noise(4, 1.0, 1.0, 1000.0, 0.0, 1e4, 3.0);}), "what it needs, what it says, errors");
}

static void test_trailing()
{
    std::cout<<"sound of trailing edges"<<std::endl;
    using cplx = std::complex<double>;
    const cplx I(0.0, 1.0);
    // the pressure exp(-i kx x) (1 + i) E(-B x) on a plate that never ends ahead (its edge at 0, half chord 1; Amiet 1976), integrated over the chord. The
    // turbulence comes gradually, not at the leading edge: its own part from there on ahead is added
    double e = 0.0;
    for(double M : {0.01, 0.1, 0.3}) for(double K : {1.0, 8.0, 30.0}) for(double X : {-0.8, 0.0, 0.7}) for(double Y : {0.0, 0.6})
    {
        const double be2 = 1.0 - M*M, mu = M*K/be2, kx = K/0.8, B = kx + mu*std::sqrt(1.0 - be2*Y*Y) + M*mu, A = kx + mu*(M - X);
        cplx L = I/A*std::exp(2.0*I*A);
        const int n = 40000;
        for(int i = 0; i < n; ++i) {const double q = (i + 0.5)/n, x = 2.0*q*q; L += 4.0*q/n*std::exp(I*A*x)*(1.0 + I)*sound_fresnel(B*x);}
        e = std::max(e, std::abs(L/trailing_noise::lift(K, M, X, Y) - 1.0));
    }
    check(e < 1e-5, fmt("the lift against the pressure integrated over the chord: %.1e", e));

    // the wall pressure under four layers with a rising pressure against the curves of Rozenberg et al. 2012, figures 17 and 20 (read within 0.3 dB)
    auto dB = [](double S) {return 10.0*std::log10(S/4e-10);};
    const double rho = 1.2, nu = 1.5e-5;
    auto make = [&](double U, double d, double d1, double tau, double beta)
    {
        sound_layer a;
        a.U = U; a.delta = d; a.delta1 = d1; a.shear = tau; a.gradient = beta; a.scales = d*tau/(rho*U*nu);
        return a;
    };
    const sound_layer bh = make(64.6, 0.0142, 0.00236, 5.43, 3.51);
    double w = 0.0;
    auto curve = [&](const sound_layer &a, const std::vector<std::array<double, 2>> &v) {for(const auto &q : v) w = std::max(w, std::fabs(dB(trailing_noise::wall_pressure(a, q[0])) - q[1]));};
    curve(make(43.6, 0.0256, 0.00526, 1.99, 2.07), {{400, 80.7}, {1000, 78.9}, {5000, 67.8}, {10000, 60.6}});
    curve(make(19.8, 0.00387, 0.000992, 0.75, 1.68), {{400, 65.8}, {1000, 67.7}, {5000, 59.8}, {10000, 37.6}});
    curve(make(16.9, 0.00498, 0.00224, 0.167, 20.9), {{400, 66.2}, {1000, 67.3}, {5000, 51.5}, {10000, 33.4}});
    curve(bh, {{300, 80.0}, {1000, 82.9}, {5000, 76.4}, {9500, 70.0}});
    // beyond the fit, no gradient against Goody 2004, no layer
    auto same = [&](double a, double b) {sound_layer x = bh, y = bh; x.gradient = a; y.gradient = b; return trailing_noise::wall_pressure(x, 700.0) == trailing_noise::wall_pressure(y, 700.0);};
    double g = 0.0;
    const sound_layer flat = make(35.0, 0.0225, 0.00277, 0.5*1.2*0.00188*35.0*35.0, 0.0);
    for(double q : {0.01, 0.1, 1.0})
    {
        const double f = q*flat.U/flat.delta, o = 2.0*M_PI*q;
        const double G = 2.0*M_PI*flat.shear*flat.shear*flat.delta/flat.U*3.0*o*o/(std::pow(std::pow(o, 0.75) + 0.5, 3.7) + std::pow(1.1*std::pow(flat.scales, -0.57)*o, 7.0));
        g = std::max(g, std::fabs(dB(trailing_noise::wall_pressure(flat, f)/G*4e-10)));
    }
    check(w < 1.2 && same(21.0, 60.0) && same(0.0, -5.0) && !same(20.0, 21.0) && trailing_noise::wall_pressure(sound_layer(), 700.0) == 0.0 && g < 3.0,
          fmt("the wall pressure against its authors' curves: at most %.2f dB; without a gradient against Goody's %.2f dB", w, g));

    // a strip at rest in a flow against Amiet's formula in his coordinates, in all directions; the two sides are not correlated
    sound_medium m;
    m.c0 = 340.0;
    m.rho = rho;
    m.U = Vec3(69.5, 0.0, 0.0);
    sound_strip q;
    q.W = m.U;
    q.chord = 0.6096;
    q.span = 0.46;
    q.layer[0] = bh;
    q.layer[1] = make(40.0, 0.02, 0.004, 2.0, 8.0);
    auto density = [&](const sound_strip &a, const Vec3 &x, double f) {return strip_sound(trailing_noise(), m, {{0.0, {a}}}, x, Vec3::Zero(), -99.0, 99.0, {f*0.9999, f*1.0001})[0];};
    double far = 0.0;
    for(double f : {200.0, 1000.0, 6000.0}) for(const Vec3 &u : {Vec3(0.0, 0.0, 1.0), Vec3(0.6, 0.3, 0.7), Vec3(-0.5, -0.6, -0.6)})
    {
        const Vec3 x = 3000.0*u;
        const double M = 69.5/340.0, o = 2.0*M_PI*f, b = 0.5*q.chord, s = std::sqrt(x(0)*x(0) + (1.0 - M*M)*(x(1)*x(1) + x(2)*x(2))), kx = o/(0.8*69.5), ky = o*x(1)/(m.c0*s);
        const double l = 0.62/(0.62*0.62 + ky*ky/(kx*kx))/kx, c = o*b*x(2)/(2.0*M_PI*m.c0*s*s);
        const double S = c*c*0.5*q.span*l*std::norm(trailing_noise::lift(o*b/69.5, M, x(0)/s, x(1)/s))*(trailing_noise::wall_pressure(q.layer[0], f) + trailing_noise::wall_pressure(q.layer[1], f));
        far = std::max(far, std::fabs(density(q, x, f)/S - 1.0));
    }
    sound_strip bare = q;
    bare.layer[0] = bare.layer[1] = sound_layer();
    check(far < 2e-3 && density(bare, Vec3(0.0, 0.0, 3000.0), 1000.0) == 0.0, fmt("a strip against Amiet's formula: %.1e; without turbulent layers no sound", far));

    // NACA 0012, chord 0.61 m, 69.5 m/s, 1.2 m above it (Brooks and Hodgson 1981, digitised from Rozenberg et al., figure 21); the layer after XFOIL, 18 mm ahead of the edge
    const std::vector<std::array<double, 2>> data = {{613, 38.1}, {671, 38.3}, {733, 39.1}, {802, 39.1}, {877, 40.6}, {959, 43.1}, {1049, 42.2}, {1147, 42.2}, {1254, 41.9}, {1372, 40.1}, {1500, 38.8}, {1640, 38.6},
        {1793, 36.7}, {1961, 36.1}, {2144, 34.5}, {2345, 34.4}, {2564, 32.7}, {2804, 32.2}, {3066, 31.1}, {3353, 30.8}, {3673, 30.7}, {4017, 27.9}, {4392, 27.8}, {4803, 28.7}};
    q.layer[1] = bh;
    double mean = 0.0, rms = 0.0;
    for(const auto &d : data) {const double x = dB(density(q, Vec3(0.0, 0.0, 1200.0), d[0])*1e6) - d[1]; mean += x/data.size(); rms += x*x/data.size();}
    check(std::fabs(mean) < 3.0 && std::sqrt(rms) < 3.5, fmt("measured section: theory %+.1f dB, rms %.1f dB", mean, std::sqrt(rms)));

    // a blade that hangs down from 1 m below the surface to 5 m: the image says how deep the source is
    sound_medium sea;
    sea.weight = -1.0;
    sound_strip h;
    h.y = Vec3(0.0, 0.0, -1.0);
    h.e = -Vec3::UnitZ();
    h.s = Vec3::UnitY();
    h.W = 10.0*h.e;
    h.chord = 4.0;
    h.span = 0.01;
    h.layer[0] = bh;
    double deep = 0.0, shallow = 0.0;
    for(double f : {150.0, 400.0, 900.0})
    {
        const Vec3 x(-20000.0, 0.0, -2000.0);
        sound_medium open = sea;
        open.weight = 0.0;
        const std::vector<double> cell = {f*0.99999, f*1.00001};
        const double r = strip_sound(trailing_noise(), sea, {{0.0, {h}}}, x, Vec3::Zero(), -99.0, 99.0, cell)[0]/strip_sound(trailing_noise(), open, {{0.0, {h}}}, x, Vec3::Zero(), -99.0, 99.0, cell)[0];
        // both paths from the trailing edge, 5 m deep; the lift about it is another one in each direction
        const double M = 10.0/sea.c0, K = 2.0*M_PI*f*2.0/10.0, r1 = std::hypot(20000.0, 1995.0), r2 = std::hypot(20000.0, 2005.0);
        const cplx L1 = trailing_noise::lift(K, M, 1995.0/r1 + M, 0.0), L2 = trailing_noise::lift(K, M, -2005.0/r2 + M, 0.0);
        const double want = std::abs(1.0 - L2/L1*std::exp(-I*(2.0*M_PI*f/sea.c0*(r2 - r1))));
        deep = std::max(deep, std::fabs(std::sqrt(r)/want - 1.0));
        shallow = std::max(shallow, std::fabs(std::sqrt(r)/std::abs(1.0 - L2/L1*std::exp(-I*(2.0*M_PI*f/sea.c0*0.2*(r2 - r1)))) - 1.0));
    }
    check(deep < 0.01 && shallow > 0.3, fmt("below a free surface the sound comes from the trailing edge: %.4f; from the leading edge it would be %.2f away", deep, shallow));
    const std::string note = trailing_noise().note(q, 100.0, 5.0, 0.0);
    check(trailing_noise().of_layer() && trailing_noise(0.1).trip() == 0.1 && !turbulence_noise().of_layer() && note.find("EMPIRICAL") != std::string::npos && note.find("displacement 0.00236 m") != std::string::npos
          && throws([] {trailing_noise x(1.0);}), "what it says about itself; a trip at the trailing edge is an error");
}

static void test_errors()
{
    std::cout<<"errors"<<std::endl;
    const std::vector<fwh_panel> one(1);
    check(throws([] {fwh_kernel k(0.0, RHO, 1e-3);}), "sound speed 0");
    check(throws([&] {fwh_kernel k(1500.0, RHO, 1e-3); k.add_surface(fwh_surface::impermeable, 2); k.step(0.0, one);}), "wrong number of panels");
    check(throws([&] {fwh_kernel k(1500.0, RHO, 1e-3); k.add_surface(fwh_surface::impermeable, 1); k.step(0.0, one); k.step(0.0, one);}), "source time that does not increase");
    check(throws([&] {fwh_kernel k(1500.0, RHO, 1e-3); k.add_surface(fwh_surface::impermeable, 1); k.step(0.0, one); k.add_observer(Vec3::Zero());}), "observer after the first step");
    check(throws([&] {fwh_kernel k(1500.0, RHO, 1e-3); k.add_observer(Vec3::Zero(), Vec3(1600.0, 0.0, 0.0)); k.step(0.0, {});}), "observer faster than sound");
    auto fast = [&](double M)
    {
        fwh_kernel k(1500.0, RHO, 1e-3);
        k.add_surface(fwh_surface::impermeable, 1);
        k.add_observer(Vec3(1000.0, 0.0, 0.0));
        std::vector<fwh_panel> p(1);
        p[0].dS = 1.0;
        p[0].v = Vec3(M*1500.0, 0.0, 0.0);
        for(int i = 0; i < 12; ++i) {p[0].y = p[0].v*(i*1e-3); k.step(i*1e-3, p);}
    };
    check(!throws([&] {fast(0.9);}) && throws([&] {fast(1.1);}), "panel faster than sound (Mach 1.1; 0.9 runs)");
    check(throws([] {sound_tones(std::vector<double>(10, 1.0), 0.0, 0.01, 5.0, 1);}), "tones of a signal shorter than a period");
    check(throws([] {sound_tones(std::vector<double>(1000, 1.0), 0.0, 0.01, 5.0, 10);}), "tones above half the sampling rate");
}

int main()
{
    test_exact();
    test_rest();
    test_moving();
    test_sphere();
    test_mirror();
    test_frame();
    test_split();
    test_volume();
    test_quadrupole();
    test_tones();
    test_series();
    test_spectrum();
    test_broadband();
    test_cavitation();
    test_vortex();
    test_trailing();
    test_errors();
    std::cout<<(nfail ? std::to_string(nfail) + " failed" : "all passed")<<std::endl;
    return nfail ? 1 : 0;
}
