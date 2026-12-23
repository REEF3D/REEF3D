// Standalone tests of the REEF3D::CORAL shells on the water (src/coral/hydro/coral_sheet_flow, coral_sheet_fluid,
// core/coral_interface_qn, io/coral_coupling sheet_*): no MPI, no REEF3D.
// Build:  see coral_tests.sh (links all CORAL objects)
// Run:    ./coral_sheet_test
//
// Tests: the flow under a sheet (added mass of a strip, a disc and a square plate; |k| tanh(k h) for a wave under a long
// strip); heave and draft of a floating plate by itself (hydrostatics and added mass); the coupled step with a model fluid
// (linear potential flow, periodic in x, Fourier modes, RK3 as FNPF): a floating strip for structural masses of 1e-3 to
// 10 times the added mass and bending stiffnesses from a foil to a rigid plate, whether it stays bounded, the passes it
// takes, the same with the added mass wrong by a factor 2; one pass without the added mass blows up; second-order in the
// time step; the input (shell, fluid_sheet).
// Architect: Hans Bihs
#include"coral/core/coral_model.h"
#include"coral/core/coral_static.h"
#include"coral/core/coral_gravity.h"
#include"coral/core/coral_rotation.h"
#include"coral/hydro/coral_sheet_flow.h"
#include"coral/hydro/coral_sheet_fluid.h"
#include"coral/io/coral_input.h"
#include"coral/io/coral_coupling.h"
#include"coral/linear/coral_modes.h"
#include"coral/structure/coral_shell_mesh.h"
#include<cmath>
#include<complex>
#include<cstdio>
#include<iostream>
#include<sstream>
#include<string>

using namespace coral;
using Vec2 = Eigen::Vector2d;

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

static std::vector<std::vector<Vec2>> strip_facets(double L, int n)
{
    std::vector<std::vector<Vec2>> f;
    for(int i=0; i<n; ++i)
        f.push_back({Vec2(L*i/n, 0), Vec2(L*(i+1)/n, 0), Vec2(L*(i+1)/n, 1), Vec2(L*i/n, 1)});
    return f;
}
static double heave_mass(const std::vector<std::vector<Vec2>> &f, double depth, bool strip, double rho=1.0)
{
    const MatX S = sheet_flow(f, depth, strip);
    VecX A(f.size());
    for(size_t i=0; i<f.size(); ++i)
    {
        double a = 0.0;
        for(size_t k=0; k<f[i].size(); ++k)
        {
            const Vec2 &u = f[i][k], &v = f[i][(k+1)%f[i].size()];
            a += 0.5*(u.x()*v.y() - u.y()*v.x());
        }
        A(i) = std::fabs(a);
    }
    return rho*A.dot(S.partialPivLu().solve(VecX::Ones(f.size())));
}

static void test_flow()
{
    std::cout<<"flow under a sheet"<<std::endl;
    const double ms = heave_mass(strip_facets(2.0, 80), -1.0, true);
    check(std::fabs(ms/(M_PI/2.0) - 1.0) < 0.02, fmt("strip of half width 1: heave added mass %.4f against pi/2 = %.4f", ms, M_PI/2));
    // disc and square: extrapolated from two meshes (the error of the facets at the edge is of first order)
    auto disc = [](int nr)
    {
        const shell_mesh d = shell_mesh::cylinder(0, 0, 1.0, 0.0, 1.0, 4*nr, 1, nr, 0.0);
        std::vector<std::vector<Vec2>> f;
        for(const auto &c : d.cell)
        {
            std::vector<Vec2> q;
            bool flat = true;
            for(int i : c) {q.push_back(d.x[i].head<2>()); flat = flat && std::fabs(d.x[i](2)) < 1e-12;}
            if(flat) f.push_back(q);
        }
        return heave_mass(f, -1.0, false);
    };
    const double d1 = disc(8), d2 = disc(16), md = 2.0*d2 - d1;
    check(std::fabs(md/(4.0/3.0) - 1.0) < 0.02, fmt("disc of radius 1: heave added mass %.4f (16 rings: %.4f) against 4/3", md, d2));
    auto square = [](int n)
    {
        std::vector<std::vector<Vec2>> f;
        for(int j=0; j<n; ++j)
            for(int i=0; i<n; ++i)
                f.push_back({Vec2(double(i)/n, double(j)/n), Vec2(double(i)/n, double(j+1)/n), Vec2(double(i+1)/n, double(j+1)/n), Vec2(double(i+1)/n, double(j)/n)});
        return heave_mass(f, -1.0, false);
    };
    const double q1 = square(12), q2 = square(24), mq = 2.0*q2 - q1, mr = 0.5*0.579*M_PI/4.0;
    check(std::fabs(mq/mr - 1.0) < 0.02, fmt("square plate of side 1: heave added mass %.4f (24 x 24: %.4f) against %.4f (half of DNV's 0.579 pi/4)", mq, q2, mr));
    // a wave under the middle of a long strip
    for(double h : {-1.0, 0.5})
    {
        const int N = 400;
        const double L = 40.0, k = 2.0*M_PI/4.0;
        const MatX S = sheet_flow(strip_facets(L, N), h, true);
        VecX p(N);
        for(int i=0; i<N; ++i) p(i) = std::sin(k*L*(i+0.5)/N);
        const VecX w = S*p;
        double a = 0.0, b = 0.0;
        for(int i=N/4; i<3*N/4; ++i) {a += w(i)*p(i); b += p(i)*p(i);}
        const double ex = h > 0.0 ? k*std::tanh(k*h) : k;
        check(std::fabs(a/b/ex - 1.0) < 0.04, fmt(h > 0.0 ? "wave, depth 0.5: w/phi %.4f against k tanh(kh) = %.4f" : "wave, deep water: w/phi %.4f against k = %.4f", a/b, ex));
    }
}

static void test_alone()
{
    std::cout<<"floating plate by itself"<<std::endl;
    coral_case c;
    std::ostringstream o;
    c.msg_out = &o;
    // 4 m x 4 m, 100 kg/m2: draft 0.1 m; rigid: heave w^2 = rho g A/(m + Ma)
    c.read_string("rho 1000\ntime dt 0.01 end 1\nshell mat plate -2 -2 0.2 size 4 4 cells 8 8 Cm 1e9 D 1e9 mass 100 nu 0.3 sensor c 0 0 0.2\n"
                  "fluid_sheet sea shell mat offset 0\n");
    const static_result r = static_solve(c.m, 0.0);
    const VecX z = c.sheet->heights(c.m);
    check(r.converged && std::fabs(z.mean() + 0.1) < 1e-6 && z.maxCoeff() - z.minCoeff() < 1e-6, fmt("draft %.6f m against 0.1", -z.mean()));
    const double Ma = c.sheet->added_mass(VecX::Ones(c.sheet->nfacet()));
    const mode_result mr = modes(c.m, 0.0, 12);
    const double wex = std::sqrt(1000*9.81*16.0/(1600.0 + Ma));
    double best = 1e9;
    for(int i=0; i<mr.frequency.size(); ++i)
        if(std::fabs(2.0*M_PI*mr.frequency(i) - wex) < std::fabs(best - wex)) best = 2.0*M_PI*mr.frequency(i);
    check(std::fabs(best/wex - 1.0) < 2e-3, fmt("heave frequency %.4f rad/s against %.4f (added mass %.0f kg, mass 1600 kg)", best, wex, Ma));
}

// the tangent against central differences of the forces, displaced and tilted, part of the corners on a rigid body
static void test_tangent()
{
    std::cout<<"tangent"<<std::endl;
    model m;
    rigid_body b;
    b.name = "float";
    b.mass = 1.0;
    b.inertia = Mat3::Identity();
    b.x = Vec3(-0.3, 0.2, 0.4);
    m.add_body(b);
    shell_spec sp;
    sp.name = "s";
    sp.mesh = shell_mesh::plate(Vec3::Zero(), Vec3(2, 0, 0), Vec3(0, 1, 0), 3, 2);
    sp.mesh.cell.push_back({3, 7, 1});      // a triangle, turned over
    sp.section = shell_section::isotropic(1e6, 0.3, 0.1, 100.0);
    sp.attach = {{{Vec3(0, 0, 0), Vec3(0, 1, 0)}, 0}};
    const shell &sh = add_shell(m, sp);
    std::vector<sheet_fluid::facet> fc;
    for(int c=0; c<6; ++c)
    {
        sheet_fluid::facet f;
        for(int q : sh.cell(c)) f.push_back({sh.node(q).body, sh.node(q).s});
        fc.push_back(f);
    }
    sheet_fluid s(m, fc, 1000.0, 0.05, 1.5, false);
    auto rnd = [](int k) {return std::sin(12.9898*k + 4.1)*std::cos(3.7*k);};
    int k = 0;
    for(auto &q : m.bodies)
        for(int c=0; c<3; ++c) {q.x(c) += 0.05*rnd(++k); q.vd(c) = rnd(++k); q.wd(c) = rnd(++k);}
    for(auto &q : m.bodies) q.R = matrix_from_euler(0.1*Vec3(rnd(k+1), rnd(k+2), rnd(k+3))), k += 3;
    const int n = m.ndof();
    double worst = 0.0;
    for(int mode=0; mode<3; ++mode)         // hydrostatic, acceleration, coupled step
    {
        if(mode==2)
        {
            s.couple(m, 1.0/3.0, 4.0/9.0, 0.61, 0.31);
            const VecX p = s.begin(0.1);
            s.pass(p, s.heights(m) + 0.01*VecX::LinSpaced(6, -1, 2));
        }
        // at rest for the hydrostatic pressure (the added-mass force turns with the pose, which the tangent leaves out)
        if(mode==0) m.zero_rates();
        std::vector<triplet> T;
        s.tangent(m, 0.0, mode==1 ? 0.0 : 1.0, 0.0, mode==1 ? 1.0 : 0.0, T);
        MatX K = MatX::Zero(n, n), F = K;
        for(const auto &t : T) K(t.row(), t.col()) += t.value();
        const model::config c0 = m.save_config();
        for(int i=0; i<n; ++i)
        {
            VecX d = VecX::Zero(n), fp = d, fm = d;
            const double e = mode==1 ? 1e-2 : 1e-6;
            d(i) = e;
            for(int sg=0; sg<2; ++sg)
            {
                if(mode==1)
                {
                    rigid_body &q = m.bodies[i/6];
                    double &a = i%6 < 3 ? q.vd(i%6) : q.wd(i%6-3);
                    const double a0 = a;
                    a = a0 + (sg ? -e : e);
                    s.eval(m, 0.0, sg ? fm : fp);
                    a = a0;
                }
                else
                {
                    m.set_config(c0, d, sg ? -1.0 : 1.0);
                    s.eval(m, 0.0, sg ? fm : fp);
                    m.set_config(c0, VecX::Zero(n));
                }
            }
            F.col(i) = (fp - fm)/(2.0*e);
        }
        const double err = (K - F).norm()/F.norm();
        worst = std::max(worst, err);
    }
    check(worst < 1e-6, fmt("hydrostatic, added mass and coupled step against finite differences: %.1e", worst));
}

// the water beside the free edges: with other pressures on the facets than in still water the horizontal force of a level sheet
// is the sum of (p^2 - p0^2)/(2 rho g) over its edges, towards the sheet; none without a coupled fluid
static void test_edges()
{
    std::cout<<"edges"<<std::endl;
    for(int strip=0; strip<2; ++strip)
    {
        model m;
        shell_spec sp;
        sp.name = "s";
        sp.mesh = shell_mesh::plate(Vec3(0, 0, -0.03), Vec3(2, 0, 0), Vec3(0, 1, 0), 4, 2 - strip);
        sp.section = shell_section::isotropic(1e6, 0.3, 0.1, 300.0);
        const shell &sh = add_shell(m, sp);
        std::vector<sheet_fluid::facet> fc;
        for(int c=0; c<sh.ncell(); ++c)
        {
            sheet_fluid::facet f;
            for(int q : sh.cell(c)) f.push_back({sh.node(q).body, sh.node(q).s});
            fc.push_back(f);
        }
        sheet_fluid s(m, fc, 1000.0, 0.0, 2.0, strip==1);
        auto sum = [&](Vec3 &F)
        {
            VecX f = VecX::Zero(m.ndof());
            s.eval(m, 0.0, f);
            F.setZero();
            for(int b=0; b<m.nbody(); ++b) F += f.segment<3>(6*b);
        };
        Vec3 F0, F1, F2, E = Vec3::Zero();
        sum(F0);
        s.couple(m, 0.0, 0.0, 0.5, 0.25);
        sum(F1);
        const double p0 = 1000.0*9.81*0.03;
        // a step with pressures that grow to the right and to the back
        s.begin(0.1);
        VecX P(fc.size());
        const auto x = s.corners(m);
        for(size_t i=0; i<fc.size(); ++i)
        {
            Vec3 c = Vec3::Zero();
            for(const Vec3 &q : x[i]) c += q/4.0;
            P(i) = 200.0 + 300.0*c(0) + 500.0*c(1);
        }
        s.pass(P, s.heights(m));
        s.commit(m, 0.0, 0.1);
        const VecX pm = s.pressure();
        for(size_t i=0; i<fc.size(); ++i)
        {
            Vec3 c = Vec3::Zero();
            for(const Vec3 &q : x[i]) c += q/4.0;
            const double q = (pm(i)*pm(i) - p0*p0)/(2.0*1000.0*9.81);
            if(c(0) < 0.5) E(0) += q/(2 - strip);
            if(c(0) > 1.5) E(0) -= q/(2 - strip);
            if(strip==0) E(1) += (c(1) < 0.5 ? 0.5 : -0.5)*q;
        }
        sum(F2);
        check(F0.head<2>().norm() + F1.head<2>().norm() < 1e-9 && E.norm() > 1.0 && (F2 - E).head<2>().norm() < 1e-9*E.norm(),
              fmt(strip ? "2D flow: %.3f N along the waves, %.1e N across" : "still water: none; else %.3f and %.3f N, as given by the pressures", F2(0), F2(1)));
    }
}

// ---- the model fluid: eta_t = S phi, phi_t = -g eta - p/rho on a periodic line, S = k tanh(k h)

struct line_fluid
{
    int n;
    double L, h, g = 9.81, rho = 1000.0;
    VecX eta, phi, p, pb;             // the pressure p + tau pb, tau = 0 .. 1 over the step
    MatX S;
    line_fluid(int n, double L, double h) : n(n), L(L), h(h), eta(VecX::Zero(n)), phi(VecX::Zero(n)), p(VecX::Zero(n)), pb(VecX::Zero(n))
    {
        VecX s = VecX::Zero(n);         // the first column of the circulant operator
        for(int q=1; q<=n/2; ++q)
        {
            const double k = 2.0*M_PI*q/L, a = k*std::tanh(k*h)*(2*q==n ? 1.0 : 2.0)/n;
            for(int i=0; i<n; ++i) s(i) += a*std::cos(2.0*M_PI*q*i/n);
        }
        S.resize(n, n);
        for(int j=0; j<n; ++j) for(int i=0; i<n; ++i) S(i, j) = s((i - j + n)%n);
    }
    void step(double dt)
    {
        auto f = [&](const VecX &e, const VecX &q, double tau, VecX &de, VecX &dq) {de = S*q; dq = -g*e - (p + tau*pb)/rho;};
        VecX a, b, e1, q1, e2, q2;
        f(eta, phi, 0.0, a, b); e1 = eta + dt*a; q1 = phi + dt*b;
        f(e1, q1, 1.0, a, b); e2 = 0.75*eta + 0.25*(e1 + dt*a); q2 = 0.75*phi + 0.25*(q1 + dt*b);
        f(e2, q2, 0.5, a, b); eta = (eta + 2.0*(e2 + dt*a))/3.0; phi = (phi + 2.0*(q2 + dt*b))/3.0;
    }
    double energy() const {return 0.5*rho*L/n*(g*eta.squaredNorm() + phi.dot(S*phi));}
};

struct sheet_run
{
    double growth = 0.0, passes = 0.0, dist = 0.0;
    int worst = 0;
    bool failed = false, open = false;
    VecX z;
};

// a strip of Ls = 8 m (cells of the fluid 0.25 m) floats in the middle of 32 m; a wave group comes from the left
static sheet_run run(double mass, double D, double dt, double T, int maxpass, double flow=1.0, double tol=1e-3)
{
    sheet_run r;
    const int N = 128, ns = 32, i0 = 48;
    line_fluid w(N, 32.0, 2.0);
    char b[512];
    std::snprintf(b, sizeof(b), "rho 1000\ntime dt %g end 1\nstatic\nshell mat plate 12 0 0 size 8 1 cells %d 1 Cm %g D %g mass %g nu 0 %s\n"
                  "fluid_sheet sea shell mat offset 0 tol %g\n", dt, ns, std::min(1e8, 12.0*D/(5e-3*5e-3)), D, mass, D < 1.0 ? "fabric" : "", tol);
    coral_case c;
    std::ostringstream o;
    c.msg_out = &o;
    c.m.msg = &o;
    c.read_string(b);
    c.run.out_file = "coral_sheet_test.dat";
    // the flow with an error: a sheet flow at the wrong scale
    c.sheet->set_flow(c.m, 1000.0, 2.0, true);
    if(flow != 1.0) c.sheet->scale_flow(flow);
    coupling cp(c, o, false);
    cp.ini(0.0, ".");
    cp.sheet_start();
    // the start: the draft, and a wave group of 3 m length and 0.05 m amplitude running to the right
    const double k = 2.0*M_PI/3.0, om = std::sqrt(9.81*k*std::tanh(2.0*k));
    for(int i=0; i<N; ++i)
    {
        const double x = (i + 0.5)*0.25, e = 0.05*std::exp(-std::pow((x - 6.0)/2.0, 2));
        w.eta(i) = e*std::cos(k*x);
        w.phi(i) = e*9.81/om*std::sin(k*x);
    }
    const double E0 = w.energy();
    const VecX pst = c.sheet->pressure();
    for(int i=0; i<ns; ++i) w.eta(i0 + i) -= pst(i)/(1000.0*9.81);
    const int n = int(std::lround(T/dt));
    double Emax = 0.0;
    try
    {
        for(int q=0; q<n; ++q)
        {
            const double t = q*dt;
            VecX P1 = cp.sheet_begin(t, t + dt), eta(ns), pa, pb;
            const VecX e0 = w.eta, f0 = w.phi;
            bool ok = false;
            for(int j=0; j<maxpass && !ok; ++j)
            {
                w.eta = e0; w.phi = f0;
                w.p.setZero();
                w.pb.setZero();
                c.sheet->profile(P1, pa, pb);
                for(int i=0; i<ns; ++i) {w.p(i0 + i) = pa(i); w.pb(i0 + i) = pb(i);}
                w.step(dt);
                for(int i=0; i<ns; ++i) eta(i) = w.eta(i0 + i);
                ok = cp.sheet_pass(P1, eta);
            }
            cp.sheet_accept();
            r.open = r.open || !ok;
            r.passes += double(cp.sheet_passes())/n;
            r.worst = std::max(r.worst, cp.sheet_passes());
            r.dist = std::max(r.dist, cp.sheet_distance());
            // the waves without the static depression
            VecX e = w.eta;
            for(int i=0; i<ns; ++i) e(i0 + i) += pst(i)/(1000.0*9.81);
            const double E = 0.5*1000.0*0.25*9.81*e.squaredNorm();
            Emax = std::max(Emax, E);
            if(!(E < 100.0*E0)) {r.failed = true; break;}
        }
    }
    catch(const std::exception &e) {r.failed = true; std::cout<<e.what()<<std::endl;}
    r.growth = Emax/E0;
    r.z = c.sheet->heights(c.m);
    return r;
}

static void test_coupled()
{
    std::cout<<"coupled with a model fluid (strip of 8 m, waves of 3 m, h 2 m)"<<std::endl;
    const double Ma = 1000.0*3.0/(2.0*M_PI);     // rho/k: the added mass per area of the waves
    std::printf("        %10s %10s | %8s %7s %7s %10s\n", "m/m_a", "D/(rho g/k^4)", "energy", "passes", "most", "distance");
    const double k = 2.0*M_PI/3.0, D0 = 1000.0*9.81/std::pow(k, 4);
    bool ok = true;
    double most = 0.0;
    // the mass from a thousandth of the added mass to ten times of it, the bending stiffness from a cover of foil (0.05 N m;
    // light sheets only) to a rigid plate; the step is the longest the fluid takes (omega dt = 1), half of it for the foil,
    // a quarter for the lightest (0.5 kg/m^2, 0.05 N m: the pressure on its edges folds it otherwise)
    struct {double mu, d, dt;} cases[] = {{1e-3, 1e-4, 0.0225}, {1e-2, 1e-4, 0.045}, {1e-1, 1e-4, 0.045}, {1e-3, 1.0, 0.09}, {1e-1, 1.0, 0.09},
                                          {10.0, 1.0, 0.09}, {1e-3, 1e4, 0.09}, {1e-1, 1e4, 0.09}, {10.0, 1e4, 0.09}};
    for(const auto &q : cases)
    {
        const sheet_run r = run(q.mu*Ma, q.d*D0, q.dt, 14.0, 12);
        std::printf("        %10.0e %10.0e | %8.3f %7.2f %7d %10.1e %s\n", q.mu, q.d, r.growth, r.passes, r.worst, r.dist, r.failed ? "FAILED" : r.open ? "open" : "");
        ok = ok && !r.failed && !r.open && r.growth < 1.5;
        most = std::max(most, r.passes);
    }
    check(ok && most < 5.0, fmt("bounded for m/m_a 1e-3 .. 10 and D from a foil to a rigid plate, at most %.2f passes per step on average", most));
    for(double f : {0.5, 2.0})
    {
        const sheet_run r = run(0.01*Ma, D0, 0.09, 20.0, 12, f);
        check(!r.failed && !r.open && r.growth < 1.5 && r.passes < 8.0, fmt("added mass wrong by the factor %.1f: %.2f passes (most %.0f), bounded", 1.0/f, r.passes, r.worst));
    }
    const sheet_run e = run(0.01*Ma, D0, 0.09, 20.0, 1, 50.0);
    check(e.failed, "one pass and hardly any added mass (an explicit coupling): blows up, as expected");
    // the time step: errors against a small one
    const double T = 4.32;
    const VecX zr = run(0.05*Ma, D0, 0.0075, T, 20, 1.0, 1e-7).z;
    const double e1 = (run(0.05*Ma, D0, 0.06, T, 20, 1.0, 1e-7).z - zr).norm(), e2 = (run(0.05*Ma, D0, 0.03, T, 20, 1.0, 1e-7).z - zr).norm();
    const double ord = std::log2(e1/e2);
    check(ord > 1.6, fmt("error at dt 0.06 and 0.03 s: %.2e, %.2e m, order %.2f", e1, e2, ord));
}

// a restart: a second case takes the state of the first one in the middle of the run and goes on with it, bit for bit
static void test_restart()
{
    std::cout<<"restart"<<std::endl;
    const int N = 128, ns = 32, i0 = 48;
    const double dt = 0.05;
    const std::string b = "rho 1000\ntime dt 0.05 end 1\nstatic\nshell mat plate 12 0 0 size 8 1 cells 32 1 E 1e8 nu 0 t 0.03 rho 300 node bow 12 0 0\n"
                          "spring moor a bow 12 0 0 b ground 6 0 0 k 100\nfluid_sheet sea shell mat offset 0\n";
    std::ostringstream o;
    auto make = [&](coral_case &c)
    {
        c.msg_out = &o;
        c.m.msg = &o;
        c.read_string(b);
        c.run.out_file = "coral_sheet_test.dat";
        c.sheet->set_flow(c.m, 1000.0, 2.0, true);
    };
    auto step = [&](coral_case &c, coupling &cp, line_fluid &w, double t)
    {
        VecX P1 = cp.sheet_begin(t, t + dt), eta(ns), pa, pb;
        const VecX e0 = w.eta, f0 = w.phi;
        for(int j=0; j<12; ++j)
        {
            w.eta = e0; w.phi = f0;
            w.p.setZero(); w.pb.setZero();
            c.sheet->profile(P1, pa, pb);
            w.p.segment(i0, ns) = pa;
            w.pb.segment(i0, ns) = pb;
            w.step(dt);
            eta = w.eta.segment(i0, ns);
            if(cp.sheet_pass(P1, eta)) break;
        }
        cp.sheet_accept();
    };
    coral_case a;
    make(a);
    coupling ca(a, o, false);
    ca.ini(0.0, ".");
    ca.sheet_start();
    line_fluid wa(N, 32.0, 2.0);
    const double k = 2.0*M_PI/3.0, om = std::sqrt(9.81*k*std::tanh(2.0*k));
    for(int i=0; i<N; ++i)
    {
        const double x = (i + 0.5)*0.25, e = 0.05*std::exp(-std::pow((x - 8.0)/2.0, 2));
        wa.eta(i) = e*std::cos(k*x);
        wa.phi(i) = e*9.81/om*std::sin(k*x);
    }
    wa.eta.segment(i0, ns) -= a.sheet->pressure()/(1000.0*9.81);
    for(int q=0; q<60; ++q)
        step(a, ca, wa, ca.time());
    std::vector<double> st;
    ca.save_state(st);
    line_fluid wb = wa;
    coral_case c;
    make(c);
    coupling cb(c, o, false);
    cb.set_restart();
    cb.ini(ca.time(), ".");
    cb.sheet_start();
    const bool ok = cb.load_state(st);
    double e = 0.0, v = 0.0;
    for(int q=0; q<10; ++q)
    {
        step(a, ca, wa, ca.time());
        step(c, cb, wb, cb.time());
        for(int i=0; i<a.m.nbody(); ++i)
        {
            e = std::max(e, (a.m.bodies[i].x - c.m.bodies[i].x).norm());
            v = std::max(v, (a.m.bodies[i].v - c.m.bodies[i].v).norm());
        }
        if(q==0) std::cout<<"        after one step "<<e<<" m, "<<v<<" m/s"<<std::endl;
    }
    check(ok && e == 0.0 && v == 0.0, fmt("ten steps after a restart in the middle: differences %.1e m, %.1e m/s", e, v));
}

static void test_input()
{
    std::cout<<"input"<<std::endl;
    auto msg = [](const std::string &s)
    {
        coral_case c;
        std::ostringstream o;
        c.msg_out = &o;
        try {c.read_string("time dt 0.01 end 1\n" + s);}
        catch(const std::exception &e) {return std::string(e.what());}
        return std::string();
    };
    const std::string p = "shell a plate 0 0 0 size 2 1 cells 4 2 E 1e7 nu 0.3 t 0.05 rho 900 ";
    check(msg(p + "clamp 0 0 * * * * support z 2 2 * * * * node tip 2 0.5 0 sensor s 1 0.5 0\nspring k tip 0 0 0 ground 2 0.5 5 k 10").find("unknown body") == std::string::npos, "node name known as a body");
    check(msg(p + "\n" + p).find("defined twice") != std::string::npos, "shell defined twice refused");
    check(msg("shell a plate 0 0 0 size 2 1 cells 4 2 E 1e7 nu 0.3 t 0.05\n").find("'rho' is required") != std::string::npos, "missing density named");
    check(msg(p + "\nfluid_sheet f shell b\n").find("unknown shell 'b'") != std::string::npos, "fluid_sheet: unknown shell named");
    check(msg(p + "\nfluid_sheet f shell a tol 1e-3 passes 6\n").empty(), "fluid_sheet read");
}

int main()
{
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    test_flow();
    test_alone();
    test_tangent();
    test_edges();
    test_input();
    test_restart();
    test_coupled();
    std::cout<<(nfail ? std::to_string(nfail) + " FAILED" : std::string("all passed"))<<std::endl;
    return nfail ? 1 : 0;
}
