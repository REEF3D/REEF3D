// REEF3D::CORAL unit test of the sound of moving surfaces (coral/acoustic): the FW-H kernel against the exact fields of
// acoustic point sources in motion (mass source, force), which stand on the panels as the input, and a rigid sphere that
// oscillates in compressible water: monopole and dipole pair in a box at rest, order in panel size (2) and time step (4);
// sources that move straight or in a circle at Mach 0.02 to 0.6 in a surface that moves with them or stays; observers at
// rest, in motion, inside the surface; impermeable surface (thickness and loading) at ka 0.1 to 3; the free surface as a
// mirror; the frame of a flow solver (medium velocity); random time steps; ranks, threads; small volumes in motion against
// their exact field and against the thickness noise of small spheres, transpiration as a part of a permeable surface; the tones of four rotating
// blade forces. The spectra: tones, power density, third octaves, levels, files. Errors of the input.
// Author: Ahmet Soydan
#include"coral/acoustic/coral_acoustic_kernel.h"
#include"coral/acoustic/coral_acoustic_spectrum.h"
#include"coral/core/coral_parallel.h"
#include<algorithm>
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
    test_spectrum();
    test_errors();
    std::cout<<(nfail ? std::to_string(nfail) + " failed" : "all passed")<<std::endl;
    return nfail ? 1 : 0;
}
