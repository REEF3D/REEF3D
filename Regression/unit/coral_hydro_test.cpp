// Standalone tests of the REEF3D::CORAL engineering hydrodynamics (src/coral/hydro): no MPI, no REEF3D.
// Build:  g++ -O2 -std=c++20 -I../../ThirdParty/eigen-5.0.0 -DEIGEN_MPL2_ONLY -I../../src
//         coral_hydro_test.cpp ../../src/coral/core/*.cpp ../../src/coral/structure/*.cpp
//         ../../src/coral/hydro/*.cpp -o coral_hydro_test
// Run:    ./coral_hydro_test
//
// A synthetic database with an analytic radiation kernel (B(w) = b (w/c)^2 exp(-(w/c)^2),
// K(t) = b c/(2 sqrt(pi)) (1 - c^2 t^2/2) exp(-c^2 t^2/4)) and A(w) from the Kramers-Kronig relation.
// Tests: waves (dispersion, spectrum Hs, kinematics consistent with the elevation), retardation
// function against the analytic kernel, infinite-frequency added mass (Ogilvie), state-space
// realization of K, database file round trip, WAMIT reader (nondimensional files), heave response in
// regular waves against the frequency-domain RAO (convolution and state-space), decay with
// convolution against state-space, hydrostatic pitch stiffness with the reference point away from
// the centre of gravity (buoyancy at the reference point) and of a body that has turned, two bodies with hydrodynamic coupling
// against the 2-DOF frequency-domain solution; Morison: inertia force on a submerged vertical
// cylinder in deep-water waves, drag in a current, added mass of a free member (Newton with
// acceleration-dependent loads).
// Architect: Hans Bihs
#include"coral/core/coral_model.h"
#include"coral/core/coral_force.h"
#include"coral/core/coral_timeint.h"
#include"coral/core/coral_gravity.h"
#include"coral/core/coral_rotation.h"
#include"coral/hydro/coral_waves.h"
#include"coral/hydro/coral_hydro_db.h"
#include"coral/hydro/coral_radiation.h"
#include"coral/hydro/coral_hydro_load.h"
#include"coral/hydro/coral_float_point.h"
#include"coral/structure/coral_spring.h"
#include"coral/hydro/coral_morison.h"
#include"coral/hydro/coral_body_drag.h"
#include"coral/hydro/coral_roll_damping.h"
#include"coral/hydro/coral_fk_load.h"
#include"coral/hydro/coral_hull_slam.h"
#include"coral/hydro/coral_hull_strips.h"
#include"coral/panel/coral_panel_mesh.h"
#include"coral/panel/coral_panel_modes.h"
#include"coral/io/coral_input.h"
#include"coral/structure/coral_linear6.h"
#include"coral/structure/coral_modal.h"
#include"coral/core/coral_constraint.h"
#include<algorithm>
#include<iostream>
#include<iomanip>
#include<fstream>
#include<string>
#include<cstdio>
#include<cmath>
#include<complex>
#include<functional>
#include<memory>

using namespace coral;
using cplx = std::complex<double>;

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

// synthetic heave body: cylinder-like numbers
static const double rho = 1025.0, grav = 9.81;
static const double C33 = 31600.0, mass = 3220.0, Ainf33 = 1500.0, bK = 2000.0, cK = 2.0;

static double Bsyn(double w) {const double x = w/cK; return bK*x*x*std::exp(-x*x);}
static double Ksyn(double t) {return bK*cK/(2.0*std::sqrt(M_PI))*(1.0 - 0.5*cK*cK*t*t)*std::exp(-0.25*cK*cK*t*t);}
static double Asyn(double w)
{
    // A(w) = A_inf - 1/w int_0^inf K(t) sin(w t) dt (Simpson, K negligible beyond 12/c)
    const int n = 20000;
    const double T = 12.0/cK, h = T/n;
    double s = 0.0;
    for(int i=0; i<=n; ++i)
    {
        const double t = i*h;
        s += (i==0 || i==n ? 1.0 : (i%2 ? 4.0 : 2.0))*Ksyn(t)*std::sin(w*t);
    }
    return Ainf33 - s*h/3.0/w;
}
static cplx Xsyn(double w) {return C33*std::exp(-std::pow(w/2.5, 2))*std::exp(cplx(0.0, -0.3*w));}

// one body, coefficients only in heave (the other modes are constrained in the tests)
static std::shared_ptr<hydro_db> make_db(bool with_ainf)
{
    auto db = std::make_shared<hydro_db>();
    const int n = 160;
    db->resize(1, n, 1);
    db->rho = rho;
    db->g = grav;
    db->body[0].name = "buoy";
    db->body[0].ref = Vec3::Zero();
    db->body[0].volume = mass/rho;
    db->C(2,2) = C33;
    for(int k=0; k<n; ++k)
    {
        const double w = 0.05*(k+1);
        db->w[k] = w;
        db->A[k](2,2) = Asyn(w);
        db->B[k](2,2) = Bsyn(w);
        db->X[k][0](2) = Xsyn(w);
    }
    if(with_ainf)
    {
        db->Ainf(2,2) = Ainf33;
        db->has_ainf = true;
    }
    return db;
}

static void test_waves()
{
    std::cout<<"waves"<<std::endl;
    const double w = 1.3;
    check(std::fabs(wave_field::wavenumber(w, -1.0, grav) - w*w/grav) < 1.0e-14, "deep water k = w^2/g");
    const double kd = wave_field::wavenumber(0.2, 5.0, grav);
    check(std::fabs(0.2/kd - std::sqrt(grav*5.0)) < 0.01*std::sqrt(grav*5.0), fmt("shallow water c = sqrt(g d) (%.4f vs %.4f m/s)", 0.2/kd, std::sqrt(grav*5.0)));
    const double k20 = wave_field::wavenumber(w, 20.0, grav);
    check(std::fabs(grav*k20*std::tanh(k20*20.0) - w*w) < 1.0e-12, "finite depth: dispersion residual");

    wave_field js(-1.0, grav);
    js.add_spectrum(wave_spectrum::jonswap, 2.5, 9.0, 3.3, 0.0, 0.2, 2.5, 300, 7u);
    check(std::fabs(js.hs() - 2.5) < 0.02*2.5, fmt("JONSWAP: Hs of the components %.3f m (2.5 m)", js.hs()));
    wave_field js2(-1.0, grav);
    js2.add_spectrum(wave_spectrum::jonswap, 2.5, 9.0, 3.3, 0.0, 0.2, 2.5, 300, 7u);
    check(js2.components()[17].phase==js.components()[17].phase, "same seed, same phases");
    // directional spreading cos^s (one direction per frequency): the frequencies, amplitudes and phases of the
    // long-crested sea with the same seed; the directions within +-90 deg of the mean, E[cos^2] = (s + 1)/(s + 2)
    for(double s : {2.0, 10.0})
    {
        wave_field sp(-1.0, grav);
        sp.add_spectrum(wave_spectrum::jonswap, 2.5, 9.0, 3.3, 0.3, 0.2, 2.5, 4000, 7u, s);
        wave_field lc(-1.0, grav);
        lc.add_spectrum(wave_spectrum::jonswap, 2.5, 9.0, 3.3, 0.3, 0.2, 2.5, 4000, 7u);
        double c2 = 0.0, mean = 0.0, dmax = 0.0;
        bool same = true;
        for(size_t i = 0; i < sp.components().size(); ++i)
        {
            const auto &a = sp.components()[i], &b = lc.components()[i];
            same = same && a.w == b.w && a.a == b.a && a.phase == b.phase;
            const double d = a.beta - 0.3;
            c2 += std::cos(d)*std::cos(d); mean += d; dmax = std::max(dmax, std::fabs(d));
        }
        const double n = (double)sp.components().size();
        c2 /= n; mean /= n;
        const double ex = (s + 1.0)/(s + 2.0);
        check(same && dmax <= 0.5*M_PI && std::fabs(c2 - ex) < 0.01 && std::fabs(mean) < 0.03,
              fmt("spread cos^%.0f: frequencies, amplitudes, phases as long-crested; E[cos^2] %.3f (%.3f), mean direction", s, c2, ex)
              + fmt(" %+.3f rad, largest %.2f rad", mean, dmax));
    }

    // regular wave in finite depth: w = d eta/dt at the surface, Bernoulli p/rho = g eta at z = 0
    wave_field rw(10.0, grav);
    rw.add_regular(1.0, 6.0, 0.4, 0.3);
    const Vec3 p(3.0, -2.0, 0.0);
    const double t = 2.7, dt = 1.0e-5;
    Vec3 u, du; double pr;
    rw.kinematics(p, t, u, du, pr);
    const double deta = (rw.elevation(p(0), p(1), t + dt) - rw.elevation(p(0), p(1), t - dt))/(2.0*dt);
    check(std::fabs(u(2) - deta) < 1.0e-7, fmt("vertical velocity at z = 0 = d eta/dt (%.6f vs %.6f)", u(2), deta));
    check(std::fabs(pr - grav*rw.elevation(p(0), p(1), t)) < 1.0e-12, "dynamic pressure at z = 0 = g eta");
    Vec3 u1, du1, u2, du2; double q;
    rw.kinematics(p, t + dt, u1, du1, q);
    rw.kinematics(p, t - dt, u2, du2, q);
    check(((u1 - u2)/(2.0*dt) - du).norm() < 1.0e-6, "acceleration = du/dt");
    // horizontal velocity along the direction of propagation
    check(std::fabs(u(0)*std::sin(0.4) - u(1)*std::cos(0.4)) < 1.0e-14, "horizontal velocity along beta");
}

// the return flow under wave groups: two waves of 1.0 and 0.6 m, against the balance by hand (Longuet-Higgins & Stewart)
static void test_return_flow()
{
    const double d = 30.0, w1 = 0.75, w2 = 0.85, a1 = 1.0, a2 = 0.6, pi = M_PI;
    auto q = [&](double w)
    {
        const double k = wave_field::wavenumber(w, d, grav), n = 0.5*(1.0 + 2.0*k*d/std::sinh(2.0*k*d)), cg = n*w/k;
        const double M = 0.5*grav*k/w, S = 0.5*grav*(2.0*n - 0.5), eta = -S/(grav*d - cg*cg);
        return (M - cg*eta)/d;
    };
    wave_field two(d, grav), one(d, grav), other(d, grav), deep(-1.0, grav), cross(d, grav), off(d, grav);
    for(wave_field *f : {&two, &one, &other, &deep, &cross}) f->set_return_flow(true);
    off.add_component(a1, w1); off.add_component(a2, w2);
    two.add_component(a1, w1); two.add_component(a2, w2);
    one.add_component(a1, w1); other.add_component(a2, w2);
    deep.add_component(a1, w1); deep.add_component(a2, w2);
    auto uk = [](const wave_field &f, const Vec3 &p, double t) {Vec3 u, a; double r; f.kinematics(p, t, u, a, r); return u;};
    auto us = [](const wave_field &f, const Vec3 &p, double t) {Vec3 u, a; double r, e; f.sample(nullptr, 0, &p, 1, t, &u, &a, &r, &e); return u;};
    // what the two together have beyond their sum
    double err = 0.0, mean = 0.0, low = 0.0;
    const int n = 2000;
    const double T = 2.0*pi/(w2 - w1);
    for(int i=0; i<n; ++i)
    {
        const double t = i*T/n;
        const Vec3 p(12.0, 5.0, -8.0), g = uk(two, p, t) - uk(one, p, t) - uk(other, p, t);
        const double dk = wave_field::wavenumber(w2, d, grav) - wave_field::wavenumber(w1, d, grav);
        err = std::max({err, std::fabs(g(0) + 2.0*a1*a2*std::sqrt(q(w1)*q(w2))*std::cos((w2 - w1)*t - dk*p(0))), std::fabs(g(1)), std::fabs(g(2)),
                        (us(two, p, t) - uk(two, p, t)).norm()});
        mean += g(0)/n;
        low = std::min(low, g(0));
    }
    std::cout<<"  return flow under a group of 1.6 m: "<<low<<" m/s below its mean"<<std::endl;
    check((uk(off, Vec3(1.0, 0.0, -3.0), 4.0) - uk(one, Vec3(1.0, 0.0, -3.0), 4.0) - uk(other, Vec3(1.0, 0.0, -3.0), 4.0)).norm() < 1.0e-14,
          "return flow: off unless it is asked for");
    check(err < 1.0e-12, "return flow under a wave group: the balance by hand, both evaluations");
    check(std::fabs(mean) < 1.0e-12, "return flow: no mean over the groups");
    const Vec3 p(3.0, 0.0, -4.0);
    check((us(one, p, 2.0) - uk(one, p, 2.0)).norm() < 1.0e-12 && std::fabs(uk(one, Vec3(0.0, 0.0, 0.0), 0.0)(0)
          - a1*w1/std::tanh(wave_field::wavenumber(w1, d, grav)*d)) < 1.0e-12, "return flow: none in regular waves");
    const double g0 = a1*w1 + a2*w2;
    check(std::fabs(uk(deep, Vec3::Zero(), 0.0)(0) - g0) < 1.0e-12, "return flow: none in infinite depth");
    // a group along y: the same flow, turned
    cross.add_component(a1, w1, 0.5*pi); cross.add_component(a2, w2, 0.5*pi);
    const Vec3 v = us(cross, Vec3(0.0, 12.0, -8.0), 7.0), u = us(two, Vec3(12.0, 0.0, -8.0), 7.0);
    check(std::fabs(v(1) - u(0)) + std::fabs(v(0)) + std::fabs(v(2) - u(2)) < 1.0e-12, "return flow: along the waves in any direction");
}

static void test_retardation()
{
    std::cout<<"radiation kernel"<<std::endl;
    auto db = make_db(false);
    retardation K;
    K.compute(*db, 10.0, 0.01);
    double err = 0.0;
    for(int s=0; s<K.nsample(); ++s)
        err = std::max(err, std::fabs(K.sample(s)(2,2) - Ksyn(s*0.01)));
    const double kmax = Ksyn(0.0);
    check(err < 2.0e-3*kmax, fmt("K(t) from B(w) against the analytic kernel: max error %.1e of K(0)", err/kmax));
    const MatX Ai = ogilvie_ainf(*db, K);
    check(std::fabs(Ai(2,2) - Ainf33) < 0.005*Ainf33, fmt("A_inf (Ogilvie) %.1f kg (exact %.1f kg)", Ai(2,2), Ainf33));
    radiation_ss ss;
    ss.identify(K, 1.0e-5, 12);
    check(ss.pairs.size()==1 && ss.pairs[0].i==2 && ss.pairs[0].j==2, "state-space: one pair (heave-heave)");
    if(!ss.pairs.empty())
    {
        check(ss.pairs[0].error < 5.0e-3, fmt("state-space: order %.0f, fit error %.1e of max |K|", (double)ss.pairs[0].lam.size(), ss.pairs[0].error));
        bool stable = true;
        for(int r=0; r<ss.pairs[0].lam.size(); ++r)
            stable = stable && ss.pairs[0].lam(r).real() < 0.0;
        check(stable, "state-space: all poles stable");
    }
}

static void test_db_files()
{
    std::cout<<"database files"<<std::endl;
    auto db = make_db(true);
    db->write("/tmp/coral_hydro_test.chd");
    hydro_db rd;
    rd.read("/tmp/coral_hydro_test.chd");
    double e = std::fabs(rd.C(2,2) - db->C(2,2)) + std::fabs(rd.Ainf(2,2) - db->Ainf(2,2)) + std::fabs(rd.body[0].volume - db->body[0].volume);
    for(int k=0; k<db->nfreq(); ++k)
        e += std::fabs(rd.w[k] - db->w[k]) + (rd.A[k] - db->A[k]).norm() + (rd.B[k] - db->B[k]).norm() + (rd.X[k][0] - db->X[k][0]).norm();
    check(e < 1.0e-8 && rd.body[0].name=="buoy" && rd.has_ainf, fmt("CORAL format: write and read back (difference %.1e)", e));
    const double wq = 1.234;
    check(std::fabs(rd.added_mass(wq)(2,2) - Asyn(wq)) < 0.5 && std::fabs(rd.damping(wq)(2,2) - Bsyn(wq)) < 1.0
          && std::abs(rd.excitation(wq, 0.0)(2) - Xsyn(wq)) < 5.0, "interpolation between frequencies");

    // WAMIT: nondimensional files with ULEN = 2
    const double L = 2.0;
    {
        std::ofstream f1("/tmp/coral_wamit.1"), f3("/tmp/coral_wamit.3"), fh("/tmp/coral_wamit.hst");
        f1<<"  -1.0  3  3  0.9\n   0.0  3  3  0.5\n";    // PER -1: zero frequency, PER 0: infinite frequency
        f3<<std::scientific;
        for(double P : {8.0, 4.0})
        {
            const double om = 2.0*M_PI/P;
            f1<<P<<"  3  3  "<<0.6<<"  "<<0.2<<"\n"<<P<<"  5  5  "<<0.03<<"  "<<0.01<<"\n"<<P<<"  3  5  "<<0.02<<"  "<<0.004<<"\n";
            f3<<P<<"  0.0  3  1.0  -30.0  "<<std::cos(-M_PI/6.0)<<"  "<<std::sin(-M_PI/6.0)<<"\n";
            f3<<P<<"  0.0  5  0.1  0.0  0.1  0.0\n";
            (void)om;
        }
        fh<<"  3  3  3.14\n  5  5  0.8\n";
    }
    hydro_db wd;
    wd.read_wamit("/tmp/coral_wamit", 1, L, rho, grav);
    const double w8 = 2.0*M_PI/8.0;
    bool ok = wd.nfreq()==2 && std::fabs(wd.w[0] - w8) < 1.0e-12;
    ok = ok && std::fabs(wd.A[0](2,2) - 0.6*rho*std::pow(L,3)) < 1.0e-9;
    ok = ok && std::fabs(wd.B[0](2,2) - 0.2*rho*w8*std::pow(L,3)) < 1.0e-9;
    ok = ok && std::fabs(wd.A[0](4,4) - 0.03*rho*std::pow(L,5)) < 1.0e-9;
    ok = ok && std::fabs(wd.A[0](2,4) - 0.02*rho*std::pow(L,4)) < 1.0e-9;
    ok = ok && wd.has_ainf && std::fabs(wd.Ainf(2,2) - 0.5*rho*std::pow(L,3)) < 1.0e-9;
    ok = ok && std::abs(wd.X[0][0](2) - std::polar(rho*grav*L*L, -M_PI/6.0)) < 1.0e-6*rho*grav*L*L;
    ok = ok && std::abs(wd.X[0][0](4) - 0.1*rho*grav*std::pow(L,3)) < 1.0e-6;
    ok = ok && std::fabs(wd.C(2,2) - 3.14*rho*grav*L*L) < 1.0e-6 && std::fabs(wd.C(4,4) - 0.8*rho*grav*std::pow(L,4)) < 1.0e-6;
    check(ok, "WAMIT .1/.3/.hst: periods, A, B, A_inf (PER 0), X and C made dimensional (ULEN, rho, g)");
}

// heave-only body in a hydrodynamic database; returns the model, waves set by the caller
struct heave_case
{
    model m;
    std::shared_ptr<wave_field> waves;
    hydro_load *hl = nullptr;
};

static void build_heave(heave_case &hc, std::shared_ptr<hydro_db> db, std::shared_ptr<wave_field> waves, bool ss, double Bpto)
{
    rigid_body b;
    b.name = "buoy";
    b.mass = mass;
    b.inertia = Vec3(5000.0, 5000.0, 3000.0).asDiagonal();
    hc.m.add_body(b);
    hc.m.add_load(std::make_unique<gravity_load>());
    hydro_settings s;
    s.state_space = ss;
    s.t_memory = 8.0;
    s.dt_memory = 0.005;
    s.linear_damping = MatX::Zero(6, 6);
    s.linear_damping(2,2) = Bpto;
    hc.hl = &static_cast<hydro_load&>(hc.m.add_load(std::make_unique<hydro_load>(hc.m, db, std::vector<int>{0}, waves, s)));
    hc.m.add_constraint(std::make_unique<joint>(hc.m, joint_type::prismatic, -1, 0, Vec3::Zero(), Vec3::UnitZ()));
    hc.waves = waves;
}

// amplitude and phase of z(t) = Re{Z exp(i w t)} over [t0, t1] by least squares
static cplx fit(const std::vector<double> &t, const std::vector<double> &z, double w, double t0)
{
    double cc = 0, ss = 0, cs = 0, zc = 0, zs = 0;
    for(size_t i=0; i<t.size(); ++i)
    {
        if(t[i] < t0) continue;
        const double c = std::cos(w*t[i]), s = std::sin(w*t[i]);
        cc += c*c; ss += s*s; cs += c*s; zc += z[i]*c; zs += z[i]*s;
    }
    const double det = cc*ss - cs*cs;
    const double a = (zc*ss - zs*cs)/det, b = (zs*cc - zc*cs)/det;    // z = a cos - b' sin: Z = a + i b'
    return cplx(a, -b);
}

static void test_rao(bool ss)
{
    std::cout<<"heave in regular waves against the frequency-domain RAO ("<<(ss ? "state-space" : "convolution")<<")"<<std::endl;
    auto db = make_db(true);
    const double Bpto = 800.0, amp = 0.5;
    for(double w : {0.8, 1.6, 2.6})
    {
        auto waves = std::make_shared<wave_field>(-1.0, grav);
        waves->add_component(amp, w, 0.0, 0.0);
        const double T = 2.0*M_PI/w;
        waves->set_ramp(3.0*T);
        heave_case hc;
        build_heave(hc, db, waves, ss, Bpto);
        timeint ti;
        const double h = T/120.0;
        ti.initialize(hc.m, 0.0);
        std::vector<double> tt, zz;
        const int n = (int)std::lround(30.0*T/h);
        for(int i=0; i<n; ++i)
        {
            if(!ti.step(hc.m, i*h, h)) {std::cout<<"  step failed"<<std::endl; break;}
            tt.push_back((i+1)*h);
            zz.push_back(hc.m.bodies[0].x(2));
        }
        const cplx Z = fit(tt, zz, w, 20.0*T);
        const cplx Zfd = amp*Xsyn(w)/(C33 - w*w*(mass + Asyn(w)) + cplx(0.0, w*(Bsyn(w) + Bpto)));
        const double e = std::abs(Z - Zfd)/std::abs(Zfd);
        check(e < 7.0e-3, fmt("w = %.1f rad/s: |Z| %.5f m vs %.5f m, phase error %.4f rad", w, std::abs(Z), std::abs(Zfd), std::arg(Z/Zfd)) + fmt(" (rel. error %.1e)", e));
    }
}

static void test_decay()
{
    std::cout<<"heave decay: convolution against state-space"<<std::endl;
    auto db = make_db(true);
    std::vector<double> z[2];
    for(int k=0; k<2; ++k)
    {
        heave_case hc;
        build_heave(hc, db, nullptr, k==1, 0.0);
        hc.m.bodies[0].x(2) = 0.2;
        timeint ti;
        ti.initialize(hc.m, 0.0);
        const double h = 0.01;
        for(int i=0; i<2000; ++i)
        {
            ti.step(hc.m, i*h, h);
            z[k].push_back(hc.m.bodies[0].x(2));
        }
    }
    double d = 0.0, zm = 0.0;
    for(size_t i=0; i<z[0].size(); ++i)
    {
        d = std::max(d, std::fabs(z[0][i] - z[1][i]));
        zm = std::max(zm, std::fabs(z[0][i]));
    }
    check(d < 2.0e-3*0.2, fmt("max difference %.1e m (initial offset 0.2 m)", d));
    // logarithmic decrement of the positive peaks against B(w_n) / (2 (m + A(w_n)) w_n)
    std::vector<double> peaks;
    for(size_t i=1; i+1<z[0].size(); ++i)
        if(z[0][i] > z[0][i-1] && z[0][i] >= z[0][i+1] && z[0][i] > 0.0)
            peaks.push_back(z[0][i]);
    const double wn = std::sqrt(C33/(mass + Ainf33));
    double wn2 = wn;
    for(int it=0; it<20; ++it) wn2 = std::sqrt(C33/(mass + Asyn(wn2)));
    const double zeta_ex = Bsyn(wn2)/(2.0*(mass + Asyn(wn2))*wn2);
    const double zeta = peaks.size() > 4 ? std::log(peaks[1]/peaks[4])/(3.0*2.0*M_PI) : 0.0;
    check(std::fabs(zeta - zeta_ex) < 0.2*zeta_ex, fmt("damping ratio from the decay %.4f vs B/(2 (m+A) w_n) = %.4f", zeta, zeta_ex));
    double tcross = -1.0;
    for(size_t i=1; i<z[0].size(); ++i)
        if(z[0][i-1] > 0.0 && z[0][i] <= 0.0) {tcross = 0.01*i; break;}
    const double Tn = 2.0*M_PI/wn2;
    check(std::fabs(4.0*tcross - Tn) < 0.1*Tn, fmt("first zero crossing at %.3f s ~ T_n/4 = %.3f s", tcross, Tn/4.0));
}

static void test_pitch_stiffness()
{
    std::cout<<"hydrostatic pitch stiffness with the reference point away from the CoG"<<std::endl;
    // database body with the reference point 0.5 m above the CoG; C55 about the reference point
    auto db = std::make_shared<hydro_db>();
    db->resize(1, 2, 1);
    db->rho = rho;
    db->g = grav;
    db->w = {0.5, 1.0};
    const Vec3 G(0.0, 0.0, -1.0), O(0.0, 0.0, -0.5);
    db->body[0].ref = O;
    db->body[0].volume = mass/rho;
    const double C55 = 40000.0;
    db->C(4,4) = C55;
    model m;
    rigid_body b;
    b.mass = mass;
    b.inertia = Vec3(4000.0, 4000.0, 3000.0).asDiagonal();
    b.x = G;
    m.add_body(b);
    m.add_load(std::make_unique<gravity_load>());
    hydro_settings s;
    s.radiation = false;
    s.excitation = false;
    s.linear_damping = MatX::Zero(6, 6);
    s.linear_damping(4,4) = 20000.0;
    m.add_load(std::make_unique<hydro_load>(m, db, std::vector<int>{0}, nullptr, s));
    m.add_constraint(std::make_unique<joint>(m, joint_type::revolute, -1, 0, G, Vec3::UnitY()));
    const double M = 500.0;
    struct moment_load : public load
    {
        double M;
        explicit moment_load(double M_) : M(M_) {}
        std::string name() const override {return "moment";}
        void eval(const model &mm, double, VecX &f) const override {mm.add_moment(f, 0, Vec3(0.0, M, 0.0));}
    };
    m.add_load(std::make_unique<moment_load>(M));
    timeint ti;
    ti.initialize(m, 0.0);
    for(int i=0; i<4000; ++i)
        ti.step(m, i*0.01, 0.01);
    const double theta = log_so3(m.bodies[0].R)(1);
    // about G: C55_G = C55_O + rho g V (z_O - z_G)
    const double C55G = C55 + rho*grav*(mass/rho)*(O(2) - G(2));
    check(std::fabs(theta - M/C55G) < 1.0e-3*M/C55G, fmt("static pitch %.6e rad = M / (C55_O + B (z_O - z_G)) = %.6e rad", theta, M/C55G));
}

static void test_two_bodies()
{
    std::cout<<"two bodies with hydrodynamic coupling against the 2-DOF frequency domain"<<std::endl;
    // database with two bodies, heave only: coupling A13, B13 (body 1 heave - body 2 heave), X for both
    const int n = 160;
    auto db = std::make_shared<hydro_db>();
    db->resize(2, n, 1);
    db->rho = rho;
    db->g = grav;
    db->body[0].ref = Vec3::Zero();
    db->body[1].ref = Vec3(0.0, 0.0, -3.0);
    db->body[0].volume = mass/rho;
    db->body[1].volume = 2.0*mass/rho;
    db->C(2,2) = C33;
    db->C(8,8) = 0.5*C33;
    db->Ainf(2,2) = Ainf33; db->Ainf(8,8) = 2.0*Ainf33; db->Ainf(2,8) = db->Ainf(8,2) = 0.3*Ainf33;
    db->has_ainf = true;
    for(int k=0; k<n; ++k)
    {
        const double w = 0.05*(k+1);
        db->w[k] = w;
        const double dA = Asyn(w) - Ainf33;
        db->A[k](2,2) = Asyn(w);
        db->A[k](8,8) = 2.0*Ainf33 + 1.5*dA;
        db->A[k](2,8) = db->A[k](8,2) = 0.3*Ainf33 + 0.4*dA;
        db->B[k](2,2) = Bsyn(w);
        db->B[k](8,8) = 1.5*Bsyn(w);
        db->B[k](2,8) = db->B[k](8,2) = 0.4*Bsyn(w);
        db->X[k][0](2) = Xsyn(w);
        db->X[k][0](8) = 0.6*Xsyn(w)*std::exp(cplx(0.0, 0.5));
    }
    const double w = 1.4, amp = 0.4, T = 2.0*M_PI/w;
    auto waves = std::make_shared<wave_field>(-1.0, grav);
    waves->add_component(amp, w);
    waves->set_ramp(3.0*T);
    model m;
    rigid_body b1, b2;
    b1.mass = mass; b1.inertia = Vec3(5000,5000,3000).asDiagonal();
    b2.mass = 2.0*mass; b2.inertia = Vec3(9000,9000,5000).asDiagonal(); b2.x = Vec3(0.0, 0.0, -3.0);
    m.add_body(b1);
    m.add_body(b2);
    m.add_load(std::make_unique<gravity_load>());
    hydro_settings s;
    s.t_memory = 8.0;
    s.dt_memory = 0.005;
    s.linear_damping = MatX::Zero(12, 12);
    s.linear_damping(2,2) = 500.0;
    s.linear_damping(8,8) = 3000.0;
    m.add_load(std::make_unique<hydro_load>(m, db, std::vector<int>{0, 1}, waves, s));
    m.add_constraint(std::make_unique<joint>(m, joint_type::prismatic, -1, 0, Vec3::Zero(), Vec3::UnitZ()));
    m.add_constraint(std::make_unique<joint>(m, joint_type::prismatic, -1, 1, Vec3(0,0,-3), Vec3::UnitZ()));
    timeint ti;
    ti.initialize(m, 0.0);
    const double h = T/120.0;
    std::vector<double> tt, z1, z2;
    for(int i=0; i<(int)std::lround(30.0*T/h); ++i)
    {
        ti.step(m, i*h, h);
        tt.push_back((i+1)*h);
        z1.push_back(m.bodies[0].x(2));
        z2.push_back(m.bodies[1].x(2) + 3.0);
    }
    const cplx Z1 = fit(tt, z1, w, 20.0*T), Z2 = fit(tt, z2, w, 20.0*T);
    Eigen::Matrix2cd Kd;
    const MatX A = db->added_mass(w), B = db->damping(w);
    Kd(0,0) = C33 - w*w*(mass + A(2,2)) + cplx(0.0, w*(B(2,2) + 500.0));
    Kd(1,1) = 0.5*C33 - w*w*(2.0*mass + A(8,8)) + cplx(0.0, w*(B(8,8) + 3000.0));
    Kd(0,1) = -w*w*A(2,8) + cplx(0.0, w*B(2,8));
    Kd(1,0) = -w*w*A(8,2) + cplx(0.0, w*B(8,2));
    const VecXc Xw = db->excitation(w, 0.0);
    const Eigen::Vector2cd Zfd = Kd.inverse()*Eigen::Vector2cd(amp*Xw(2), amp*Xw(8));
    const double e1 = std::abs(Z1 - Zfd(0))/std::abs(Zfd(0)), e2 = std::abs(Z2 - Zfd(1))/std::abs(Zfd(1));
    check(e1 < 5.0e-3 && e2 < 5.0e-3, fmt("|Z1| %.5f m (%.5f), |Z2| %.5f m (%.5f)", std::abs(Z1), std::abs(Zfd(0)), std::abs(Z2), std::abs(Zfd(1))) + fmt(", rel. errors %.1e %.1e", e1, e2));
}

static void test_morison()
{
    std::cout<<"Morison members"<<std::endl;
    model m;
    // (a) fixed vertical cylinder from z = -40 to -2 in deep-water waves, inertia only
    auto waves = std::make_shared<wave_field>(-1.0, grav);
    const double a = 0.5, w = 1.0, D = 1.0;
    waves->add_component(a, w);
    morison_member mb;
    mb.p1 = Vec3(0, 0, -40.0); mb.p2 = Vec3(0, 0, -2.0); mb.D = D; mb.Cd = 0.0; mb.Ca = 1.0; mb.Cm = 2.0; mb.n = 400;
    morison_load fixed(m, -1, {mb}, waves, rho);
    double Fmax = 0.0;
    for(int i=0; i<400; ++i)
    {
        Vec3 F, M;
        fixed.total(m, i*2.0*M_PI/w/400.0, F, M);
        Fmax = std::max(Fmax, std::fabs(F(0)));
    }
    const double k = w*w/grav, A = 0.25*M_PI*D*D;
    const double Fex = rho*2.0*A*a*w*w*(std::exp(-2.0*k) - std::exp(-40.0*k))/k;
    check(std::fabs(Fmax - Fex) < 1.0e-3*Fex, fmt("inertia force amplitude %.1f N vs %.1f N (deep water)", Fmax, Fex));
    // (b) drag in a uniform current
    morison_member md;
    md.p1 = Vec3(0, 0, -10.0); md.p2 = Vec3(0, 0, -1.0); md.D = 0.5; md.Cd = 1.2; md.n = 10;
    const double U = 1.5;
    morison_load drag(m, -1, {md}, nullptr, rho, Vec3(U, 0, 0));
    Vec3 F, M;
    drag.total(m, 0.0, F, M);
    const double Fd = 0.5*rho*1.2*0.5*9.0*U*U;
    check(std::fabs(F(0) - Fd) < 1.0e-9*Fd && std::fabs(F(2)) < 1.0e-12, fmt("drag in a current %.2f N = 1/2 rho Cd D L U^2 = %.2f N", F(0), Fd));
    // (c) free member pushed sideways in still water: a = F0 / (m + rho Ca V)
    model mf;
    rigid_body b;
    b.mass = 500.0;
    b.inertia = Vec3(1000, 1000, 100).asDiagonal();
    b.x = Vec3(0, 0, -6.0);
    mf.add_body(b);
    morison_member mm;
    mm.p1 = Vec3(0, 0, -10.0); mm.p2 = Vec3(0, 0, -2.0); mm.D = 0.6; mm.Cd = 0.0; mm.Ca = 1.0; mm.n = 8;
    mf.add_load(std::make_unique<morison_load>(mf, 0, std::vector<morison_member>{mm}, nullptr, rho));
    const double F0 = 1000.0;
    struct push : public load
    {
        double F0;
        explicit push(double f) : F0(f) {}
        std::string name() const override {return "push";}
        void eval(const model &mm2, double, VecX &f) const override {mm2.add_force(f, 0, mm2.bodies[0].x, Vec3(F0, 0, 0));}
    };
    mf.add_load(std::make_unique<push>(F0));
    timeint ti;
    ti.initialize(mf, 0.0);
    for(int i=0; i<100; ++i)
        ti.step(mf, i*0.01, 0.01);
    const double ma = rho*1.0*0.25*M_PI*0.36*8.0;
    const double xex = 0.5*F0/(500.0 + ma);
    check(std::fabs(mf.bodies[0].x(0) - xex) < 1.0e-9, fmt("added mass of the member: x(1 s) = %.6f m = F0/(2 (m + rho Ca V)) = %.6f m", mf.bodies[0].x(0), xex));
}

// quadratic damping of a body (drag): a heaving body on a spring released from an offset against the ODE
// m z'' + Q |z'| z' + k z = 0 (fine RK4); Cd and area of the keyword; a pitch coefficient (moment)
static void test_drag()
{
    std::cout<<"quadratic damping (drag)"<<std::endl;
    const double mass = 250.0, k = 8000.0, Q = 400.0, z0 = 0.2;
    model m;
    rigid_body b;
    b.mass = mass;
    b.inertia = Vec3(10, 10, 10).asDiagonal();
    m.add_body(b);
    m.gravity = Vec3::Zero();
    m.add_constraint(std::make_unique<joint>(m, joint_type::prismatic, -1, 0, Vec3::Zero(), Vec3::UnitZ()));
    Mat6 K = Mat6::Zero();
    K(2,2) = k;
    m.add_load(std::make_unique<linear6>(m, 0, Vec3::Zero(), K, Mat6::Zero()));
    m.add_load(std::make_unique<body_drag>(m, 0, Vec3::Zero(), Vec3::UnitZ(), Q, "drag"));
    m.bodies[0].x(2) = z0;
    timeint ti;
    ti.initialize(m, 0.0);
    // reference: RK4 with a 100 times smaller step
    auto rhs = [&](double z, double v) {return (-k*z - Q*std::fabs(v)*v)/mass;};
    double zr = z0, vr = 0.0, err = 0.0, Ediss = 0.0;
    const double h = 0.005, hr = h/100.0;
    for(int i=0; i<int(4.0/h); ++i)
    {
        ti.step(m, i*h, h);
        for(int j=0; j<100; ++j)
        {
            const double k1z = vr, k1v = rhs(zr, vr);
            const double k2z = vr + 0.5*hr*k1v, k2v = rhs(zr + 0.5*hr*k1z, vr + 0.5*hr*k1v);
            const double k3z = vr + 0.5*hr*k2v, k3v = rhs(zr + 0.5*hr*k2z, vr + 0.5*hr*k2v);
            const double k4z = vr + hr*k3v, k4v = rhs(zr + hr*k3z, vr + hr*k3v);
            zr += hr*(k1z + 2*k2z + 2*k3z + k4z)/6.0;
            vr += hr*(k1v + 2*k2v + 2*k3v + k4v)/6.0;
            Ediss += hr*Q*std::fabs(vr)*vr*vr;
        }
        err = std::max(err, std::fabs(m.bodies[0].x(2) - zr));
    }
    check(err < 2.0e-3*z0, fmt("heave decay against m z'' + Q |z'| z' + k z = 0: max error %.1e m (offset %.1f m)", err, z0));
    const double E = 0.5*k*m.bodies[0].x(2)*m.bodies[0].x(2) + 0.5*mass*m.bodies[0].v.squaredNorm();
    check(std::fabs((0.5*k*z0*z0 - E) - Ediss) < 0.01*Ediss, fmt("energy lost %.2f J = drag work %.2f J", 0.5*k*z0*z0 - E, Ediss));

    coral_case c;
    c.read_string("rho 1000\ntime dt 0.01 end 1\nbody b mass 1 inertia 1 1 1 cog 0 0 0\n"
                  "drag d body b Cd 0.15 area 2.4\ndrag p body b Q 0 0 0 0 7 0\n", ".");
    const body_drag *dz = nullptr, *dp = nullptr;
    for(const auto &l : c.m.load_list)
        if(auto q = dynamic_cast<const body_drag*>(l.get()))
            (q->name()=="d" ? dz : dp) = q;
    c.m.bodies[0].v = Vec3(0.3, 0.0, -0.5);
    c.m.bodies[0].w = Vec3(0.0, 0.2, 0.0);
    const Vec6 Fz = dz->force(c.m), Fp = dp->force(c.m);
    const double Fex = 0.5*1000.0*0.15*2.4*0.25;
    check(dz && dp && std::fabs(Fz(2) - Fex) < 1.0e-12*Fex && Fz(0)==0.0 && Fz.tail<3>().norm()==0.0
          && std::fabs(dz->power(c.m) + Fex*0.5) < 1.0e-12 && std::fabs(Fp(4) + 7.0*0.04) < 1.0e-14 && Fp.head<3>().norm()==0.0,
          fmt("keyword drag: Cd A along z (%.2f N up for 0.5 m/s down), power, pitch coefficient", Fz(2)));
}

// the excitation and the QTF of a body away from the origin, interpolated between frequencies and headings: the incident
// wave's phase at the body's reference point is taken out and put back (hydro_db::ref_phase), so the body at (400, 150)
// gets those of the same body at the origin times its phase, also off the grid (a farm: before, the phase turned by
// k dx = 2.4 rad between two frequencies 0.05 rad/s apart and the linear interpolation lost it)
static void test_db_phase()
{
    const int n = 12, m = 5;
    hydro_db a, b;
    for(hydro_db *d : {&a, &b})
    {
        d->resize(1, n, m); d->depth = 60.0; d->g = grav;
        for(int k = 0; k < n; ++k) d->w[k] = 0.4 + 0.05*k;
        for(int j = 0; j < m; ++j) d->beta[j] = (-20.0 + 10.0*j)*M_PI/180.0;
        d->clear_qtf(); d->has_qtf = true; d->clear_qtf_sum(); d->has_qtf_sum = true;
    }
    b.body[0].ref = Vec3(400.0, 150.0, 0.0);
    // smooth coefficients of the body at the origin
    auto xs = [](double w, double be, int i) {return std::complex<double>(1.0 + 0.3*i + w*w, 0.2*std::sin(w + be + i));};
    auto ts = [](double w1, double w2, double b1, double b2, int i) {return std::complex<double>(1.0 + i + w1*w2, 0.1*(w1 - w2) + 0.05*(b1 + b2));};
    for(int k = 0; k < n; ++k)
        for(int j = 0; j < m; ++j)
            for(int i = 0; i < 6; ++i)
            {
                a.X[k][j](i) = xs(a.w[k], a.beta[j], i);
                b.X[k][j](i) = a.X[k][j](i)*b.ref_phase(0, b.w[k], b.beta[j]);
            }
    for(int k = 0; k < n; ++k) for(int l = 0; l < n; ++l) for(int j1 = 0; j1 < m; ++j1) for(int j2 = 0; j2 < m; ++j2)
        for(int i = 0; i < 6; ++i)
        {
            a.qtf_at(k, l, j1, j2)(i) = ts(a.w[k], a.w[l], a.beta[j1], a.beta[j2], i);
            b.qtf_at(k, l, j1, j2)(i) = a.qtf_at(k, l, j1, j2)(i)*b.ref_phase(0, b.w[k], b.beta[j1])*std::conj(b.ref_phase(0, b.w[l], b.beta[j2]));
            a.qtfs_at(k, l, j1, j2)(i) = ts(a.w[k], a.w[l], a.beta[j1], a.beta[j2], i);
            b.qtfs_at(k, l, j1, j2)(i) = a.qtfs_at(k, l, j1, j2)(i)*b.ref_phase(0, b.w[k], b.beta[j1])*b.ref_phase(0, b.w[l], b.beta[j2]);
        }
    double ex = 0.0, eq = 0.0, es = 0.0, plain = 0.0;
    for(double w1 : {0.427, 0.611, 0.893})
        for(double h1 : {-0.31, 0.02, 0.27})
        {
            const double w2 = w1 - 0.083, h2 = h1 + 0.07;
            const std::complex<double> p1 = b.ref_phase(0, w1, h1), p2 = b.ref_phase(0, w2, h2);
            ex = std::max(ex, (b.excitation(w1, h1) - a.excitation(w1, h1)*p1).norm()/a.excitation(w1, h1).norm());
            eq = std::max(eq, (b.qtf(w1, w2, h1, h2) - a.qtf(w1, w2, h1, h2)*p1*std::conj(p2)).norm()/a.qtf(w1, w2, h1, h2).norm());
            es = std::max(es, (b.qtf_sum(w1, w2, h1, h2) - a.qtf_sum(w1, w2, h1, h2)*p1*p2).norm()/a.qtf_sum(w1, w2, h1, h2).norm());
            // linear in the complex values, as before: the phase turns between the grid frequencies
            int k = 0; while(k + 2 < n && b.w[k + 1] <= w1) ++k;
            const double f = (w1 - b.w[k])/(b.w[k + 1] - b.w[k]);
            const VecXc lin = (1.0 - f)*b.X[k][2] + f*b.X[k + 1][2];
            plain = std::max(plain, (lin - a.excitation(w1, b.beta[2])*b.ref_phase(0, w1, b.beta[2])).norm()/a.excitation(w1, b.beta[2]).norm());
        }
    // a body at the origin is unchanged (ref_phase 1)
    check(ex < 1e-12 && eq < 1e-12 && es < 1e-12 && a.ref_phase(0, 0.7, 0.3) == std::complex<double>(1.0, 0.0),
          fmt("a body at (400, 150) m: excitation, QTF and sum-frequency QTF off the grid with its phase: %.1e, %.1e, %.1e", ex, eq, es)
          + fmt(" (plain linear interpolation of the excitation: %.2f)", plain));
}

// slow_drift qtf in the time domain: Re sum_kl A_k conj(A_l) T(w_k, w_l) exp(i (w_k - w_l) t) over all pairs, against the load's sum, which
// takes the lower half of the Hermitian matrix as far as its band reaches (qtf_band); components in order of frequency and not
static void test_qtf_drift()
{
    const int n = 14;
    double err[4] = {0.0, 0.0, 0.0, 0.0};
    for(int c=0; c<4; ++c)
    {
        const int band = c < 2 ? -1 : 3;
        auto d = std::make_shared<hydro_db>();
        d->resize(1, n, 1); d->depth = 40.0; d->g = grav;
        for(int k=0; k<n; ++k) d->w[k] = 0.4 + 0.05*k;
        d->beta = {0.0};
        d->clear_qtf(band); d->has_qtf = true; d->has_drift = true;
        d->D.assign(n, std::vector<VecX>(1, VecX::Zero(6)));
        for(int k=0; k<n; ++k)
            for(int l=0; l<=k; ++l)
            {
                if(band >= 0 && k - l > band) continue;
                for(int i=0; i<6; ++i)
                {
                    const std::complex<double> T(1.0 + i + std::sin(3.0*k + l), k == l ? 0.0 : std::cos(2.0*k - l + i));
                    d->qtf_at(k, l, 0)(i) = T;
                    d->qtf_at(l, k, 0)(i) = std::conj(T);
                }
            }
        auto waves = std::make_shared<wave_field>(40.0, grav);
        std::vector<int> o(n);
        for(int k=0; k<n; ++k) o[k] = c%2 ? (5*k)%n : k;                       // 5 and 14 have no common factor
        for(int k : o) waves->add_component(0.3 + 0.1*std::sin(1.7*k), d->w[k], 0.0, 0.9*k*k);
        model m;
        rigid_body b;
        b.mass = 1.0e6; b.inertia = Vec3(1e8, 1e8, 1e8).asDiagonal();
        m.add_body(b);
        hydro_settings s;
        s.drift = 3; s.radiation = false;
        const hydro_load h(m, d, std::vector<int>{0}, waves, s);
        double big = 0.0;
        for(double t=0.0; t<60.0; t+=1.7)
        {
            VecX F = VecX::Zero(6);
            const auto &q = waves->components();
            for(const auto &x : q)
                for(const auto &y : q)
                    F += x.a*y.a*(d->qtf(x.w, y.w, 0.0)*std::exp(std::complex<double>(0.0, (x.w - y.w)*t + x.phase - y.phase))).real();
            err[c] = std::max(err[c], (h.drift_force(t) - F).norm());
            big = std::max(big, F.norm());
        }
        err[c] /= big;
    }
    check(std::max({err[0], err[1], err[2], err[3]}) < 1.0e-12,
          fmt("slow_drift qtf against the sum over all pairs: all pairs %.1e and %.1e (order of the components), a band of three %.1e", err[0], err[1], err[2]) + fmt(" and %.1e", err[3]));
}

// excitation from a wave field known at points (fluid_excitation): a database whose X(w, beta) holds exactly the
// heading harmonics |n| <= 2 for a body at (12, -7) in 5 m of water; the force from the five channels (eta, u, v and
// the two velocity-gradient combinations at the body) against the analytic excitation of the wave components, the
// waves lag seconds earlier: regular, short-crested (cos^2) and a standing wave; one heading only for the latter
static void test_fluid_excitation()
{
    std::cout<<"excitation from the waves at points (fluid_excitation)"<<std::endl;
    const double h = 5.0;
    const int n = 75, m = 24;
    auto db = std::make_shared<hydro_db>();
    db->resize(1, n, m); db->rho = rho; db->g = grav; db->depth = h;
    db->body[0].ref = Vec3(12.0, -7.0, 0.0);
    for(int j = 0; j < m; ++j) db->beta[j] = j*2.0*M_PI/m;
    for(int k = 0; k < n; ++k)
    {
        const double w = 0.2 + 0.05*k, g = std::exp(-std::pow((w - 1.4)/0.6, 2));
        db->w[k] = w;
        const double kw = wave_field::wavenumber(w, h, grav);
        for(int j = 0; j < m; ++j)
        {
            const double be = db->beta[j];
            for(int d = 0; d < 6; ++d)
            {
                cplx x = 0.0;
                for(int q = -2; q <= 2; ++q)
                    x += (1.0 + 0.3*d - 0.2*q*q + 0.1*q)*1e4*g*std::exp(cplx(0.0, 0.4*q + 0.2*d - 0.5*w + q*be));
                db->X[k][j](d) = x*std::exp(cplx(0.0, -kw*(12.0*std::cos(be) - 7.0*std::sin(be))));
            }
        }
    }
    hydro_settings hs; hs.radiation = false; hs.hydrostatics = false; hs.buoyancy = false;
    model mo;
    rigid_body b; b.mass = 1000.0; b.inertia = Vec3(1,1,1).asDiagonal(); b.x = Vec3(12.0, -7.0, 0.0);
    mo.add_body(b);
    auto run = [&](std::shared_ptr<wave_field> wf, int harmonics, double heading, double &lag)
    {
        hydro_load a(mo, db, {0}, wf, hs), f(mo, db, {0}, wf, hs);
        fluid_excitation_settings fs; fs.harmonics = harmonics; fs.heading = heading; fs.w_max = 3.5;
        f.use_fluid_excitation(wf, fs);
        a.initialize(mo, 0.0); f.initialize(mo, 0.0);
        lag = f.fluid()->lag();
        Vec6 e = Vec6::Zero(), nrm = Vec6::Zero();
        for(double t = 25.0; t <= 70.0; t += 0.037)
        {
            const VecX fa = a.excitation_force(t - lag), ff = f.excitation_force(t);
            e += (ff - fa).cwiseAbs2(); nrm += fa.cwiseAbs2();
            f.commit(mo, t, 0.037);
        }
        return std::sqrt((e.array()/nrm.array()).maxCoeff());
    };
    auto reg = std::make_shared<wave_field>(h, grav); reg->add_regular(0.4, 2.0*M_PI/1.3, 40.0*M_PI/180.0, 0.3);
    auto sea = std::make_shared<wave_field>(h, grav);
    sea->add_spectrum(wave_spectrum::jonswap, 0.8, 4.5, 3.3, 20.0*M_PI/180.0, 0.7, 2.6, 200, 5u, 2.0);
    auto stand = std::make_shared<wave_field>(h, grav);
    stand->add_regular(0.4, 2.0*M_PI/1.3, 40.0*M_PI/180.0, 0.0); stand->add_regular(0.4, 2.0*M_PI/1.3, 220.0*M_PI/180.0, 0.7);
    double lag, lag1;
    const double er = run(reg, 2, 0.0, lag), es = run(sea, 2, 0.0, lag), et = run(stand, 2, 0.0, lag);
    const double hr = run(reg, 0, 40.0*M_PI/180.0, lag1), ht = run(stand, 0, 40.0*M_PI/180.0, lag1);
    check(er < 0.02 && es < 0.03 && et < 0.02 && hr < 0.02 && ht > 0.3,
          fmt("five channels (lag %.2f s): regular %.3f, cos^2 sea %.3f, standing wave %.3f; one heading: regular %.3f", lag, er, es, et)
          + fmt(", standing wave %.2f (largest rms error / rms over the DOFs)", ht));

    // a longer lag: the same force later; a shorter one than tau_c + dt is refused
    {
        hydro_load f1(mo, db, {0}, reg, hs), f2(mo, db, {0}, reg, hs);
        fluid_excitation_settings fs; fs.w_max = 3.5;
        f1.use_fluid_excitation(reg, fs); f2.use_fluid_excitation(reg, fs);
        const double l0 = f1.fluid()->lag();
        f2.set_fluid_lag(l0 + 1.3);
        f1.initialize(mo, 0.0); f2.initialize(mo, 0.0);
        double e = 0.0, nrm = 0.0;
        for(double t = 25.0; t <= 40.0; t += 0.037)
        {
            const VecX a1 = f1.excitation_force(t - 1.3), a2 = f2.excitation_force(t);
            e = std::max(e, (a2 - a1).cwiseAbs().maxCoeff()); nrm = std::max(nrm, a1.cwiseAbs().maxCoeff());
        }
        bool refused = false;
        try {f2.set_fluid_lag(0.5*l0);} catch(const std::exception&) {refused = true;}
        check(e <= 1e-9*nrm && refused, fmt("set_fluid_lag: lag + 1.3 s gives the force 1.3 s later (difference %.1e), ", e/nrm)
              + "a lag below tau_c + dt is refused");
    }
    // several hydro lines with excitation fluid and no lag: all take the largest; a lag of its own stays
    {
        db->body[0].name = "hull";
        db->write("/tmp/coral_fluid_lag.chd");
        coral_case c;
        c.read_string("rho 1025\ngravity 0 0 -9.81\nwaves depth 5\nwaves regular H 0.4 T 4 direction 40\ntime dt 0.05 end 1\n"
                      "body a mass 1000 cog 0 0 0\nbody b mass 1000 cog 20 0 0\nbody c mass 1000 cog 40 0 0\n"
                      "hydro ha file /tmp/coral_fluid_lag.chd at 0 0 0 bodies a no_radiation excitation fluid kernel_wmax 3.5\n"
                      "hydro hb file /tmp/coral_fluid_lag.chd at 20 0 0 bodies b no_radiation excitation fluid kernel_wmax 1.5\n"
                      "hydro hc file /tmp/coral_fluid_lag.chd at 40 0 0 bodies c no_radiation excitation fluid kernel_wmax 3.5 lag 20\n", ".");
        std::vector<const hydro_load*> h;
        for(const auto &l : c.m.load_list)
            if(auto p = dynamic_cast<const hydro_load*>(l.get())) h.push_back(p);
        hydro_load own(mo, db, {0}, reg, hs);
        fluid_excitation_settings fs; fs.w_max = 1.5; own.use_fluid_excitation(reg, fs);
        fs.w_max = 3.5; hydro_load own2(mo, db, {0}, reg, hs); own2.use_fluid_excitation(reg, fs);
        const double la = own2.fluid()->lag(), lb = own.fluid()->lag();
        check(h.size()==3 && std::fabs(h[0]->fluid()->lag() - std::max(la, lb)) < 1e-12
              && std::fabs(h[1]->fluid()->lag() - std::max(la, lb)) < 1e-12 && std::fabs(h[2]->fluid()->lag() - 20.0) < 1e-12
              && std::fabs(la - lb) > 0.1,
              fmt("common lag: own lags %.2f and %.2f s, both run with %.2f s; lag 20 stays", la, lb, h.size()==3 ? h[0]->fluid()->lag() : -1.0));
    }
    // the output in the time of the fluid: the common lag rounded up to the output interval; not with model_time or
    // with a load that takes the waves in CORAL's time
    {
        const std::string base = "rho 1025\ngravity 0 0 -9.81\nwaves depth 5\nwaves regular H 0.4 T 4 direction 40\ntime dt 0.05 end 1\n"
                                 "body a mass 1000 cog 0 0 0\nbody b mass 1000 cog 20 0 0\n"
                                 "hydro ha file /tmp/coral_fluid_lag.chd at 0 0 0 bodies a no_radiation excitation fluid kernel_wmax 3.5\n"
                                 "hydro hb file /tmp/coral_fluid_lag.chd at 20 0 0 bodies b no_radiation excitation fluid kernel_wmax 1.5\n"
                                 "spring s a a 0 0 0 b ground 0 0 -3 k 1000\n";
        coral_case c1, c2, c3;
        c1.read_string(base + "output dt 0.5\n", ".");
        c2.read_string(base + "output dt 0.5 model_time\n", ".");
        c3.read_string(base + "output dt 0.5\nmorison m body a p1 0 0 -2 p2 0 0 0 D 0.5 Cd 1 Ca 1 n 4\n", ".");
        const hydro_load *h1 = nullptr;
        for(const auto &l : c1.m.load_list) if(auto p = dynamic_cast<const hydro_load*>(l.get())) {h1 = p; break;}
        const double s1 = c1.run.out_shift;
        check(h1 && std::fabs(s1 - 18.5) < 1e-12 && std::fabs(h1->fluid()->lag() - 18.5) < 1e-12 && c2.run.out_shift==0.0
              && c3.run.out_shift==0.0,
              fmt("output in the time of the fluid: shift %.2f s (lag 18.4 rounded up to the output interval 0.5); ", s1)
              + fmt("model_time %.0f, with a Morison member %.0f", c2.run.out_shift, c3.run.out_shift));
    }
    // a model lag seconds late is the model in time, shifted: a body on a spring, driven by excitation fluid with
    // lags of 12 and 13.3 s, moves the same 1.3 s later
    {
        auto run = [&](double lag, std::vector<double> &z)
        {
            coral_case c;
            c.read_string("rho 1025\ngravity 0 0 0\nwaves depth 5\nwaves regular H 0.4 T 4 direction 40\nwaves ramp 3\ntime dt 0.05 end 1\n"
                          "body a mass 20000 cog 0 0 0 inertia 1e5 1e5 1e5\n"
                          "hydro ha file /tmp/coral_fluid_lag.chd at 0 0 0 bodies a no_radiation excitation fluid kernel_wmax 3.5 lag "
                          + std::to_string(lag) + "\nspring s a a 0 0 0 b ground 0 0 -3 k 2e5 c 1e4 L0 3\n"
                          "spring s2 a a 1 0 0 b ground 4 0 0 k 2e5 c 1e4 L0 3\nspring s3 a a 0 1 0 b ground 0 4 0 k 2e5 c 1e4 L0 3\n", ".");
            timeint ti;
            ti.initialize(c.m, 0.0);
            z.clear();
            for(int i=0; i<800; ++i)
            {
                if(!ti.step(c.m, i*0.05, 0.05)) break;
                z.push_back(c.m.bodies[0].x(2));
            }
        };
        std::vector<double> z1, z2;
        run(12.0, z1); run(13.3, z2);
        double e = 0.0, nrm = 0.0;
        for(size_t i=26; i<z2.size() && i<z1.size(); ++i)
        {
            e = std::max(e, std::fabs(z2[i] - z1[i-26]));
            nrm = std::max(nrm, std::fabs(z1[i-26]));
        }
        check(z1.size()==800 && z2.size()==800 && nrm > 1e-4 && e <= 1e-9*nrm,
              fmt("lags 12 and 13.3 s: the heave 1.3 s later the same (difference %.1e of %.3f m)", e/nrm, nrm));
    }
}

// excitation from a wave field along a line (fluid_excitation, line): a body 48 m long in waves of 24 to 160 m (a bridge pontoon), its
// X(w, beta) that of sources spread over its length, turned by 120 degrees; the force from eta, u, v at 9 points on the line against the
// analytic excitation of a short-crested sea and of a standing wave; the harmonics |n| <= 2 at the centre alone are far off
static void test_fluid_excitation_line()
{
    std::cout<<"excitation of a body as long as the waves (fluid_excitation, line)"<<std::endl;
    const int n = 50, m = 36, ns = 48;
    const double th = 120.0*M_PI/180.0, L = 48.0, xb = 30.0, yb = 12.0;
    auto db = std::make_shared<hydro_db>();
    db->resize(1, n, m); db->rho = rho; db->g = grav; db->depth = -1.0;
    db->body[0].ref = Vec3(xb, yb, 0.0);
    db->has_drift = true;
    db->D.assign(n, std::vector<VecX>(m, VecX::Zero(6)));
    for(int j = 0; j < m; ++j) db->beta[j] = j*2.0*M_PI/m;
    for(int k = 0; k < n; ++k)
    {
        const double w = 0.1 + 0.06*k, kw = w*w/grav, g = 1e4*std::exp(-std::pow((w - 1.0)/0.7, 2));
        db->w[k] = w;
        for(int j = 0; j < m; ++j)
        {
            const double be = db->beta[j];
            for(int d = 0; d < 6; ++d)
            {
                cplx x = 0.0;
                for(int q = 0; q < ns; ++q)
                {
                    const double s = ((q + 0.5)/ns - 0.5)*L;
                    const cplx a = d < 3 ? cplx(1.0, 0.3*d) + cplx(0.2, 0.8)*std::cos(be - 0.4*d) : cplx(0.7*s/L, 0.2)*(1.0 + 0.5*std::sin(be + d));
                    x += a*std::exp(cplx(0.0, -kw*s*std::cos(be - th)))*g/(double)ns;
                }
                db->X[k][j](d) = x*std::exp(cplx(0.0, -kw*(xb*std::cos(be) + yb*std::sin(be))));
            }
            db->D[k][j](0) = g*kw*std::cos(be - th)*std::fabs(std::cos(be - th));
            db->D[k][j](1) = g*kw*std::sin(be - th);
        }
    }
    hydro_settings hs; hs.radiation = false; hs.hydrostatics = false; hs.buoyancy = false;
    model mo;
    rigid_body b; b.mass = 1000.0; b.inertia = Vec3(1,1,1).asDiagonal(); b.x = Vec3(xb, yb, 0.0);
    mo.add_body(b);
    auto run = [&](std::shared_ptr<wave_field> wf, int line)
    {
        hydro_load a(mo, db, {0}, wf, hs), f(mo, db, {0}, wf, hs);
        fluid_excitation_settings fs; fs.dt = 0.1; fs.line = line; fs.line_length = L; fs.line_angle = th;
        f.use_fluid_excitation(wf, fs);
        a.initialize(mo, 0.0); f.initialize(mo, 0.0);
        const double lag = f.fluid()->lag();
        Vec6 e = Vec6::Zero(), nrm = Vec6::Zero();
        for(double t = 65.0; t <= 160.0; t += 0.23)
        {
            const VecX fa = a.excitation_force(t - lag), ff = f.excitation_force(t);
            e += (ff - fa).cwiseAbs2(); nrm += fa.cwiseAbs2();
            f.commit(mo, t, 0.23);
        }
        return std::sqrt((e.array()/nrm.array()).maxCoeff());
    };
    auto sea = std::make_shared<wave_field>(-1.0, grav);
    sea->add_spectrum(wave_spectrum::jonswap, 2.0, 5.5, 2.3, 100.0*M_PI/180.0, 0.7, 2.2, 200, 5u, 8.0);
    auto stand = std::make_shared<wave_field>(-1.0, grav);
    stand->add_regular(1.0, 5.5, 60.0*M_PI/180.0, 0.0); stand->add_regular(1.0, 5.5, 240.0*M_PI/180.0, 0.7);
    const double es = run(sea, 9), et = run(stand, 9), eh = run(sea, 0);
    check(es < 0.06 && et < 0.05 && eh > 0.25,
          fmt("9 points on the line: cos^8 sea %.3f, standing wave %.3f; the harmonics at the centre: %.2f", es, et, eh)
          + " (largest rms error / rms over the DOFs)");
    // the slow drift from the same channels: a regular wave gives the mean drift of its heading
    {
        auto reg = std::make_shared<wave_field>(-1.0, grav); reg->add_regular(1.0, 5.5, 85.0*M_PI/180.0, 0.3);
        hydro_settings hd = hs; hd.drift = 2;
        hydro_load f(mo, db, {0}, reg, hd);
        fluid_excitation_settings fs; fs.dt = 0.1; fs.line = 9; fs.line_length = L; fs.line_angle = th;
        f.use_fluid_excitation(reg, fs);
        f.initialize(mo, 0.0);
        const VecX D = f.fluid()->drift(*reg, nullptr, 90.0), D0 = 0.25*db->drift(2.0*M_PI/5.5, 85.0*M_PI/180.0);
        const double ed = std::max(std::fabs(D(0) - D0(0)), std::fabs(D(1) - D0(1)))/std::hypot(D0(0), D0(1));
        check(ed < 0.05, fmt("slow drift of a regular wave against the mean drift: %.3f", ed));
    }
    bool refused = false;
    try {fluid_excitation_settings fs; fs.line = 4; fs.line_length = L; fluid_excitation x(*db, fs);}
    catch(const std::exception&) {refused = true;}
    check(refused, "an even number of points is refused");
}

// the buoyancy at the centre of buoyancy: a hull with its CoG above the CoB but the reference point elsewhere floats
// level (gravity and buoyancy balance at rest); without a known CoB (WAMIT) the buoyancy stays at the reference point
// forward speed: a database at encounter frequencies over the headings 90 - 270 deg whose X(we, beta) is exactly the five
// channels' transfers at the wave's own frequency w0(we, beta); the ship (reference point at the origin) advances at U
// along its course, the channels sampled at points moving with it (wave field in the fluid's frame, the directions
// turned by the course) against the components' excitation at the encounter frequencies (relative headings): a regular
// wave from 150 deg and a short-crested sea about head seas (cos^2), courses 0 and 135 deg; the elevation alone (head
// seas' X) misses the short-crested sea
static void test_fluid_excitation_speed()
{
    std::cout<<"excitation at forward speed from the waves at moving points (fluid_excitation)"<<std::endl;
    const double U = 1.5, zs = -1.0;
    const int n = 116, m = 13;
    auto db = std::make_shared<hydro_db>();
    db->resize(1, n, m); db->rho = rho; db->g = grav; db->depth = -1.0;
    for(int j = 0; j < m; ++j) db->beta[j] = (90.0 + 15.0*j)*M_PI/180.0;
    db->speed = U; db->Ainf = MatX::Identity(6, 6); db->has_ainf = true; db->Binf = MatX::Zero(6, 6); db->Cspeed = MatX::Zero(6, 6);
    for(int k = 0; k < n; ++k)
    {
        const double we = 0.25 + 0.05*k, g = std::exp(-std::pow((we - 1.8)/0.8, 2));
        db->w[k] = we;
        for(int j = 0; j < m; ++j)
        {
            const double be = db->beta[j], w0 = db->omega0(we, be), kk = w0*w0/grav, wf = w0*std::exp(kk*zs);
            const cplx T[5] = {1.0, wf*std::cos(be), wf*std::sin(be), cplx(0.0, -kk*wf*std::cos(2.0*be)), cplx(0.0, -kk*wf*std::sin(2.0*be))};
            for(int d = 0; d < 6; ++d)
            {
                cplx x = 0.0;
                for(int q = 0; q < 5; ++q)
                    x += (1.0 + 0.3*d - 0.1*q)*1e4*g*std::exp(cplx(0.0, 0.4*q + 0.2*d - 0.3*we))*T[q]/(q == 0 ? 1.0 : (q < 3 ? 1.5 : 2.0));
                db->X[k][j](d) = x;
            }
        }
    }
    hydro_settings hs; hs.radiation = false; hs.hydrostatics = false; hs.buoyancy = false;
    model mo;
    rigid_body b; b.mass = 1000.0; b.inertia = Vec3(1,1,1).asDiagonal();
    mo.add_body(b);
    // rel: the waves in the ship's frame (headings relative to the ship), glob: the same turned by the course
    auto run = [&](std::shared_ptr<wave_field> rel, std::shared_ptr<wave_field> glob, double course, int harmonics, double &lag)
    {
        hydro_load a(mo, db, {0}, rel, hs), f(mo, db, {0}, glob, hs);
        fluid_excitation_settings fs; fs.harmonics = harmonics; fs.heading = M_PI + course; fs.course = course; fs.w_max = 5.5;
        f.use_fluid_excitation(glob, fs);
        a.initialize(mo, 0.0); f.initialize(mo, 0.0);
        lag = f.fluid()->lag();
        Vec6 e = Vec6::Zero(), nrm = Vec6::Zero();
        for(double t = 25.0; t <= 70.0; t += 0.037)
        {
            const VecX fa = a.excitation_force(t - lag), ff = f.excitation_force(t);
            e += (ff - fa).cwiseAbs2(); nrm += fa.cwiseAbs2();
            f.commit(mo, t, 0.037);
        }
        return std::sqrt((e.array()/nrm.array()).maxCoeff());
    };
    auto pair = [&](bool sea, double course)
    {
        std::array<std::shared_ptr<wave_field>, 2> w;
        for(int i = 0; i < 2; ++i)
        {
            const double c = i == 0 ? 0.0 : course;
            w[i] = std::make_shared<wave_field>(-1.0, grav);
            if(sea) w[i]->add_spectrum(wave_spectrum::jonswap, 0.8, 4.5, 3.3, M_PI + c, 0.8, 2.6, 200, 5u, 2.0);
            else w[i]->add_regular(0.4, 2.0*M_PI/1.3, 150.0*M_PI/180.0 + c, 0.3);
        }
        return w;
    };
    double lag, lag0;
    const auto r0 = pair(false, 0.0), s0 = pair(true, 0.0), r1 = pair(false, 0.75*M_PI), s1 = pair(true, 0.75*M_PI);
    const double er0 = run(r0[0], r0[1], 0.0, 2, lag), es0 = run(s0[0], s0[1], 0.0, 2, lag);
    const double er1 = run(r1[0], r1[1], 0.75*M_PI, 2, lag), es1 = run(s1[0], s1[1], 0.75*M_PI, 2, lag);
    const double eh = run(s0[0], s0[1], 0.0, 0, lag0);
    check(er0 < 0.02 && es0 < 0.03 && er1 < 0.02 && es1 < 0.03 && eh > 0.1,
          fmt("U %.2g m/s, five channels fitted over 90 - 270 deg (lag %.2f s): regular wave from 150 deg %.3f, cos^2 sea %.3f;", U, lag, er0, es0)
          + fmt(" course 135 deg %.3f, %.3f; elevation alone at head seas: sea %.2f (largest rms error / rms)", er1, es1, eh));
    // the database's sector: a heading's encounter frequency of a following wave beyond tau = 1/4 has no w0
    check(std::isnan(db->omega0(10.0, 0.0)) && std::fabs(db->omega0(2.0, M_PI) + db->omega0(2.0, M_PI)*db->omega0(2.0, M_PI)/grav*U - 2.0) < 1e-12,
          "w0(we, beta): head seas we = w0 + k U, none for following seas beyond tau = 1/4");
}

// the slow drift from the waves at points (fluid_excitation drift, Newman's approximation): a database with a mean drift
// D(w, beta) that holds the heading harmonics |n| <= 2 (surge ~ cos, sway ~ sin, yaw ~ sin 2 beta); a regular wave gives
// a^2 D, constant; two waves the mean of both and the difference-frequency term a1 a2 (r1 D2/r2 + r2 D1/r1); a JONSWAP
// sea the same mean and slow variation as Newman's approximation of CORAL's own wave components (low-passed: it also has
// the sum-frequency terms); only slow_drift newman is accepted with excitation fluid
static void test_fluid_drift()
{
    std::cout<<"slow drift from the waves at points (fluid_excitation drift)"<<std::endl;
    const double h = 5.0, xb = 12.0, yb = -7.0;
    const int n = 75, m = 24;
    auto Amp = [](double w) {return 2.0e3*w*w*std::exp(-std::pow((w - 1.4)/0.7, 2));};
    auto Dan = [&](double w, double be)
    {
        Vec6 D = Vec6::Zero();
        D(0) = -Amp(w)*(0.1 + 0.6*std::cos(be) + 0.2*std::cos(2.0*be));
        D(1) = -Amp(w)*(0.7*std::sin(be) + 0.15*std::sin(2.0*be));
        D(2) = 0.05*Amp(w);
        D(5) = -5.0*Amp(w)*(std::sin(2.0*be) + 0.2*std::sin(be));
        return D;
    };
    auto db = std::make_shared<hydro_db>();
    db->resize(1, n, m); db->rho = rho; db->g = grav; db->depth = h;
    db->body[0].ref = Vec3(xb, yb, 0.0);
    for(int j = 0; j < m; ++j) db->beta[j] = j*2.0*M_PI/m;
    for(int k = 0; k < n; ++k)
    {
        const double w = 0.2 + 0.05*k, g = std::exp(-std::pow((w - 1.4)/0.6, 2));
        db->w[k] = w;
        const double kw = wave_field::wavenumber(w, h, grav);
        for(int j = 0; j < m; ++j)
        {
            const double be = db->beta[j];
            for(int d = 0; d < 6; ++d)
                db->X[k][j](d) = 1e4*g*(1.0 + 0.3*d)*std::exp(cplx(0.0, 0.2*d - 0.5*w + be))
                                 *std::exp(cplx(0.0, -kw*(xb*std::cos(be) + yb*std::sin(be))));
            db->D[k][j] = Dan(w, be);
        }
    }
    db->has_drift = true;
    // r_d(w) as the fluid_excitation takes it: sqrt(max over the database's headings |D_d|)
    auto rd = [&](double w)
    {
        Vec6 r = Vec6::Zero();
        for(int j = 0; j < m; ++j) r = r.cwiseMax(Dan(w, db->beta[j]).cwiseAbs());
        return Vec6(r.cwiseSqrt());
    };
    hydro_settings hs; hs.radiation = false; hs.hydrostatics = false; hs.buoyancy = false; hs.drift = 2;
    model mo;
    rigid_body b; b.mass = 1000.0; b.inertia = Vec3(1,1,1).asDiagonal(); b.x = Vec3(xb, yb, 0.0);
    mo.add_body(b);
    const int dofs[4] = {0, 1, 2, 5};
    // the drift of the sampled waves over [t1, t2] (CORAL's time), every dt
    auto series = [&](std::shared_ptr<wave_field> wf, double t1, double t2, double dt, std::vector<double> &tt, std::vector<Vec6> &F, double &lag, std::string &sum,
                      double drift_tau = 0.0)
    {
        hydro_load f(mo, db, {0}, wf, hs);
        fluid_excitation_settings fs; fs.w_max = 3.5; fs.drift_tau = drift_tau;
        f.use_fluid_excitation(wf, fs);
        f.initialize(mo, 0.0);
        lag = f.fluid()->lag(); sum = f.fluid()->summary();
        for(double t = 0.0; t <= t2 + 1e-9; t += dt)
        {
            if(t >= t1) {tt.push_back(t - lag); F.push_back(f.drift_force(t).segment<6>(0));}
            f.commit(mo, t, dt);
        }
    };
    // a regular wave: a^2 D(w, beta), constant
    {
        const double H = 0.6, w = 1.4, be = 40.0*M_PI/180.0, a = 0.5*H;
        auto reg = std::make_shared<wave_field>(h, grav); reg->add_regular(H, 2.0*M_PI/w, be, 0.3);
        std::vector<double> tt; std::vector<Vec6> F; double lag; std::string sum;
        series(reg, 40.0, 100.0, 0.05, tt, F, lag, sum);
        const Vec6 Dx = a*a*Dan(w, be);
        double em = 0.0, ev = 0.0;
        for(int d : dofs)
        {
            double mean = 0.0, dev = 0.0;
            for(const Vec6 &f : F) mean += f(d)/F.size();
            for(const Vec6 &f : F) dev = std::max(dev, std::fabs(f(d) - mean));
            em = std::max(em, std::fabs(mean - Dx(d))/std::fabs(Dx(d)));
            ev = std::max(ev, dev/std::fabs(Dx(d)));
        }
        std::cout<<"  "<<sum<<std::endl;
        check(em < 0.01 && ev < 0.01, fmt("a regular wave 0.6 m, 4.5 s from 40 deg (lag %.2f s): the drift a^2 D within %.4f", lag, em)
              + fmt(" (surge, sway, heave, yaw), constant to %.4f", ev));
        // the drift kernels cut at 6 s: the lag that of the excitation, D smoothed a little
        std::vector<double> t6; std::vector<Vec6> F6; double lag6;
        series(reg, 40.0, 100.0, 0.05, t6, F6, lag6, sum, 6.0);
        hydro_load x(mo, db, {0}, reg, hs);
        fluid_excitation_settings fx; fx.w_max = 3.5; x.use_fluid_excitation(reg, fx);
        double e6 = 0.0;
        for(int d : dofs)
        {
            double mean = 0.0;
            for(const Vec6 &f : F6) mean += f(d)/F6.size();
            e6 = std::max(e6, std::fabs(mean - Dx(d))/std::fabs(Dx(d)));
        }
        hs.drift = 0;
        hydro_load x0(mo, db, {0}, reg, hs);
        x0.use_fluid_excitation(reg, fx);
        hs.drift = 2;
        const double lx = x0.fluid()->lag();
        check(lag6 < lag && std::fabs(lag6 - std::max(lx, 6.0 + 0.05)) < 0.06 && e6 < 0.03,
              fmt("drift_tau 6 s: lag %.2f s (the excitation's alone %.2f s), the drift a^2 D within %.4f", lag6, lx, e6));
    }
    // two waves of one direction: the mean and the difference-frequency term
    {
        const double w1 = 1.2, w2 = 1.5, a1 = 0.25, a2 = 0.3, be = 40.0*M_PI/180.0, dw = w2 - w1;
        auto bi = std::make_shared<wave_field>(h, grav);
        bi->add_regular(2.0*a1, 2.0*M_PI/w1, be, 0.4); bi->add_regular(2.0*a2, 2.0*M_PI/w2, be, 1.9);
        std::vector<double> tt; std::vector<Vec6> F; double lag; std::string sum;
        // a whole number of beat periods
        const double Tb = 2.0*M_PI/dw, t1 = 40.0, t2 = t1 + 5.0*Tb;
        series(bi, t1, t2, 0.02, tt, F, lag, sum);
        const Vec6 D1 = Dan(w1, be), D2 = Dan(w2, be), r1 = rd(w1), r2 = rd(w2);
        double em = 0.0, ea = 0.0, er = 0.0;
        for(int d : dofs)
        {
            // least squares c0 + c1 cos dw t + c2 sin dw t (trapezoid over whole periods: the plain sums)
            double c0 = 0.0, c1 = 0.0, c2 = 0.0;
            const int np = (int)F.size() - 1;
            for(int i = 0; i < np; ++i) {c0 += F[i](d)/np; c1 += 2.0*F[i](d)*std::cos(dw*tt[i])/np; c2 += 2.0*F[i](d)*std::sin(dw*tt[i])/np;}
            double res = 0.0;
            for(int i = 0; i < np; ++i) res = std::max(res, std::fabs(F[i](d) - c0 - c1*std::cos(dw*tt[i]) - c2*std::sin(dw*tt[i])));
            const double mean = a1*a1*D1(d) + a2*a2*D2(d), amp = a1*a2*(r1(d)*D2(d)/r2(d) + r2(d)*D1(d)/r1(d));
            em = std::max(em, std::fabs(c0 - mean)/std::fabs(mean));
            ea = std::max(ea, std::fabs(std::hypot(c1, c2) - std::fabs(amp))/std::fabs(amp));
            er = std::max(er, res/std::fabs(amp));
        }
        check(em < 0.01 && ea < 0.01 && er < 0.02, fmt("two waves 1.2 and 1.5 rad/s: the mean within %.4f, the difference-frequency term %.4f", em, ea)
              + fmt(", nothing else (%.4f)", er));
    }
    // a JONSWAP sea against Newman's approximation of CORAL's wave components (both low-passed over 2 s)
    {
        auto sea = std::make_shared<wave_field>(h, grav);
        sea->add_spectrum(wave_spectrum::jonswap, 0.8, 4.5, 3.3, 40.0*M_PI/180.0, 0.7, 2.6, 200, 5u, 0.0);
        std::vector<double> tt; std::vector<Vec6> F; double lag; std::string sum;
        const double dt = 0.05, t1 = 40.0, t2 = 1240.0;
        series(sea, t1, t2, dt, tt, F, lag, sum);
        hydro_load a(mo, db, {0}, sea, hs);
        a.initialize(mo, 0.0);
        std::vector<Vec6> G;
        for(double t : tt) G.push_back(a.drift_force(t).segment<6>(0));
        const int nw = (int)std::lround(2.0/dt);
        auto lp = [&](const std::vector<Vec6> &x)
        {
            std::vector<Vec6> y;
            Vec6 acc = Vec6::Zero();
            for(int i = 0; i < (int)x.size(); ++i)
            {
                acc += x[i];
                if(i >= nw) acc -= x[i - nw];
                if(i >= nw - 1) y.push_back(acc/nw);
            }
            return y;
        };
        const std::vector<Vec6> Fl = lp(F), Gl = lp(G);
        double em = 0.0, es = 0.0;
        for(int d : dofs)
        {
            double mf = 0.0, mg = 0.0, sf = 0.0, sg = 0.0;
            for(size_t i = 0; i < Fl.size(); ++i) {mf += Fl[i](d)/Fl.size(); mg += Gl[i](d)/Gl.size();}
            for(size_t i = 0; i < Fl.size(); ++i) {sf += std::pow(Fl[i](d) - mf, 2)/Fl.size(); sg += std::pow(Gl[i](d) - mg, 2)/Gl.size();}
            em = std::max(em, std::fabs(mf - mg)/std::fabs(mg));
            es = std::max(es, std::fabs(std::sqrt(sf/sg) - 1.0));
        }
        check(em < 0.03 && es < 0.10, fmt("JONSWAP 0.8 m, 4.5 s, 20 min, against Newman of the wave components: mean %.3f, std of the slow drift %.3f", em, es));
    }
    // the input: slow_drift newman with excitation fluid, the other drift forces refused naming the line
    {
        db->body[0].name = "hull";
        db->write("/tmp/coral_fluid_drift.chd");
        const std::string base = "rho 1025\ngravity 0 0 -9.81\nwaves depth 5\nwaves regular H 0.4 T 4 direction 40\ntime dt 0.05 end 1\n"
                                 "body a mass 1000 cog 12 -7 0\n"
                                 "hydro ha file /tmp/coral_fluid_drift.chd bodies a no_radiation excitation fluid kernel_wmax 3.5 slow_drift ";
        bool ok = true, refused = false, line = false;
        try {coral_case c; c.read_string(base + "newman\n", "."); ok = false; for(const auto &l : c.m.load_list) if(auto *q = dynamic_cast<const hydro_load*>(l.get())) ok = q->fluid() && q->fluid()->has_drift();}
        catch(const std::exception &e) {ok = false; std::cout<<"  "<<e.what()<<std::endl;}
        try {coral_case c; c.read_string(base + "mean\n", ".");}
        catch(const std::exception &e) {refused = true; line = std::string(e.what()).find("line 7") != std::string::npos;}
        check(ok && refused && line, "slow_drift newman with excitation fluid accepted, slow_drift mean refused (line 7)");
    }
}

// the restoring of a body that has turned: tilted by th about the horizontal axis n after a turn psi about its own axis, a
// body of revolution is brought back about n whatever psi (a spar that yaws while it leans: its tilt keeps its plane); a ship
// (roll and pitch stiffness, their coupling and the centre of buoyancy off the reference point) feels in her own axes the
// same at every heading
static void test_restoring_heading()
{
    std::cout<<"hydrostatic restoring of a body that has turned"<<std::endl;
    auto moment = [&](const MatX &C, const Vec3 &cob, const Mat3 &R)
    {
        auto db = std::make_shared<hydro_db>();
        db->resize(1, 2, 1); db->rho = rho; db->g = grav; db->w = {0.5, 1.0};
        db->body[0].volume = 10.0;
        db->body[0].cob = cob;
        db->body[0].has_cob = true;
        db->C = C;
        model m;
        rigid_body b; b.mass = rho*10.0; b.inertia = Mat3::Identity();
        m.add_body(b);
        hydro_settings s; s.radiation = false; s.excitation = false;
        m.add_load(std::make_unique<hydro_load>(m, db, std::vector<int>{0}, nullptr, s));
        m.bodies[0].R = R;
        VecX f = VecX::Zero(6);
        m.forces(0.0, f);
        return Vec3(R*f.segment<3>(3));
    };
    const double deg = M_PI/180.0, th = 5.0*deg;
    MatX C = MatX::Zero(6, 6);
    C(3,3) = C(4,4) = -5.0e6;                  // a spar's: the buoyancy below the reference point
    double e = 0.0;
    for(double psi : {-3.0, 3.0, 20.0, 60.0, 150.0})
        for(double al : {0.0, 40.0, 90.0})
        {
            const Vec3 n(std::cos(al*deg), std::sin(al*deg), 0.0);
            const Vec3 M = moment(C, Vec3::Zero(), exp_so3(th*n)*exp_so3(Vec3(0.0, 0.0, psi*deg)));
            e = std::max(e, (M - 5.0e6*th*n).norm()/(5.0e6*th));
        }
    check(e < 0.005, fmt("body of revolution leaning 5 deg: the moment about the axis of the tilt at any turn (off by %.2e)", e));
    C(3,3) = 2.0e6; C(4,4) = 9.0e7; C(3,4) = C(4,3) = 3.0e5; C(2,2) = 1.0e6; C(2,4) = C(4,2) = -4.0e6;
    const Mat3 Q = exp_so3(Vec3(0.0, 0.02, 0.0))*exp_so3(Vec3(0.06, 0.0, 0.0));
    const Vec3 M0 = moment(C, Vec3(0.3, 0.0, -0.4), Q);
    e = 0.0;
    for(double psi : {-120.0, 5.0, 45.0, 90.0, 170.0})
    {
        const Mat3 Rz = exp_so3(Vec3(0.0, 0.0, psi*deg));
        e = std::max(e, (Rz.transpose()*moment(C, Vec3(0.3, 0.0, -0.4), Rz*Q) - M0).norm()/M0.norm());
    }
    check(e < 1e-12, fmt("a ship with heel and trim: the same moment in her axes at every heading (off by %.1e)", e));
    // her database as it comes from a solver: C holds in its yaw column the moment of the buoyancy for a small yaw, which turns already
    const Vec3 cob(0.3, -0.1, -0.4);
    const double B = rho*grav*10.0;
    const Vec3 M1 = moment(C, cob, Q);
    MatX Cy = C;
    Cy(3,5) = -B*cob(0); Cy(4,5) = -B*cob(1);
    e = 0.0;
    for(double psi : {-120.0, -1.0, 5.0, 45.0, 170.0})
    {
        const Mat3 Rz = exp_so3(Vec3(0.0, 0.0, psi*deg));
        e = std::max(e, (Rz.transpose()*moment(Cy, cob, Rz*Q) - M1).norm()/M1.norm());
    }
    check(e < 1e-12, fmt("the same with the yaw column of the hydrostatic matrix: the buoyancy's moment once (off by %.1e)", e));
}

static void test_buoyancy_cob()
{
    std::cout<<"buoyancy at the centre of buoyancy"<<std::endl;
    auto make = [&](bool cob, Vec3 &M)
    {
        auto db = std::make_shared<hydro_db>();
        db->resize(1, 2, 1); db->rho = rho; db->g = grav; db->w = {0.5, 1.0};
        db->body[0].ref = Vec3(0.0, 0.0, 0.0);
        db->body[0].volume = 9.31;
        db->body[0].cob = Vec3(-0.638, 0.05, -0.234);
        db->body[0].has_cob = cob;
        db->C(2,2) = 2.2e5; db->C(3,3) = 1.0e5; db->C(4,4) = 1.4e6;
        db->write("/tmp/coral_cob.chd");
        hydro_db rd;
        rd.read("/tmp/coral_cob.chd");
        model m;
        rigid_body b; b.mass = rho*9.31; b.inertia = Vec3(1e4, 6e4, 6e4).asDiagonal(); b.x = Vec3(-0.638, 0.05, 0.25);
        m.add_body(b);
        m.gravity = Vec3(0.0, 0.0, -grav);
        m.add_load(std::make_unique<gravity_load>());
        hydro_settings s; s.radiation = false; s.excitation = false;
        m.add_load(std::make_unique<hydro_load>(m, std::make_shared<hydro_db>(rd), std::vector<int>{0}, nullptr, s));
        VecX f = VecX::Zero(6);
        m.forces(0.0, f);
        M = f.segment<3>(3);
        return rd.body[0].has_cob == cob;
    };
    Vec3 M1, M0;
    const bool r1 = make(true, M1), r0 = make(false, M0);
    const double B = rho*grav*9.31;
    check(r1 && r0 && M1.norm() < 1e-9*B && std::fabs(M0(1) - (-0.638)*B) < 1e-6*B && std::fabs(M0(0) + 0.05*B) < 1e-6*B,
          fmt("CoG over the CoB, reference point 0.64 m away: moment at rest %.1e N m with the CoB (file: kept), ", M1.norm())
          + fmt("%.0f N m without it (buoyancy at the reference point)", M0.norm()));
}

// a spring end on the water surface (float): it follows the elevation lag seconds late, exactly or like a
// critically damped oscillator (follow T); through a checkpoint; with excitation fluid the same lag as the bodies
static void test_float_point()
{
    std::cout<<"spring end on the water surface (float)"<<std::endl;
    const double Tw = 4.0, a = 0.2, w = 2.0*M_PI/Tw;
    auto wf = std::make_shared<wave_field>(5.0, grav);
    wf->add_regular(2.0*a, Tw, 30.0*M_PI/180.0, 0.4);
    const double x = 3.0, y = -2.0;
    model m0;
    // exactly, 1.5 s late
    float_point f(wf, x, y, 0.5, 0.0, 0.05, "f");
    f.set_lag(1.5);
    f.initialize(m0, 0.0);
    double e1 = 0.0;
    Vec3 p, v;
    for(double t = 0.0; t <= 30.0; t += 0.0137)
    {
        f.at(t, p, v);
        const double ref = 0.5 + (t >= 1.5 ? wf->elevation(x, y, t - 1.5) : 0.0);
        if(t > 1.6) e1 = std::max(e1, std::fabs(p(2) - ref));
        f.commit(m0, t, 0.0137);
    }
    // the checkpoint: the same values after save / load
    std::vector<double> st;
    f.save_state(st);
    float_point g(wf, x, y, 0.5, 0.0, 0.05, "g");
    size_t k = 0;
    const bool lk = g.load_state(st, k) && k == st.size();
    double e2 = 0.0;
    for(double t = 30.01; t <= 40.0; t += 0.0137)
    {
        Vec3 p1, v1, p2, v2;
        f.at(t, p1, v1); g.at(t, p2, v2);
        e2 = std::max(e2, (p1 - p2).norm() + (v1 - v2).norm());
    }
    // follow T = Tw: amplitude 1/(1 + (w/w0)^2) = 1/2 of the wave's (critically damped)
    float_point h(wf, x, y, 0.0, Tw, 0.05, "h");
    h.set_lag(0.05);
    h.initialize(m0, 0.0);
    double zmax = 0.0, zmin = 0.0;
    for(double t = 0.0; t <= 80.0; t += 0.05)
    {
        h.at(t, p, v);
        if(t > 50.0) {zmax = std::max(zmax, p(2)); zmin = std::min(zmin, p(2));}
        h.commit(m0, t, 0.05);
    }
    const double ratio = 0.5*(zmax - zmin)/a;
    (void)w;
    // in a model: a spring from a fixed body to a float end; with excitation fluid the float has the bodies' lag
    coral_case c;
    c.read_string("rho 1025\ngravity 0 0 -9.81\nwaves depth 5\nwaves regular H 0.4 T 4 direction 40\ntime dt 0.05 end 1\n"
                  "output dt 0.5\nbody a mass 1000 cog 0 0 0\nbody q mass 1000 cog 20 0 0\n"
                  "hydro ha file /tmp/coral_fluid_lag.chd at 0 0 0 bodies a no_radiation excitation fluid kernel_wmax 3.5\n"
                  "spring s a a 0 0 -2 b ground 0 0 0.5 k 1e5 L0 2.5 float\n"
                  "spring s2 a q 20 0 -2 b ground 20 0 0.5 k 1e5 L0 2.5 float follow 2\n", ".");
    const float_point *fa = nullptr; const spring_damper *sa = nullptr;
    for(const auto &l : c.m.load_list)
    {
        if(auto q = dynamic_cast<const float_point*>(l.get())) if(!fa) fa = q;
        if(auto q = dynamic_cast<const spring_damper*>(l.get())) if(!sa) sa = q;
    }
    double e3 = 1.0;
    if(fa && sa)
    {
        e3 = 0.0;
        const double lag = fa->lag();
        for(double t = 20.0; t <= 30.0; t += 0.05)
        {
            Vec3 q, u;
            fa->at(t, q, u);
            e3 = std::max(e3, std::fabs(sa->length(c.m, t) - (2.5 + c.waves->elevation(0.0, 0.0, t - lag))));
        }
    }
    check(e1 < 2e-3*a && lk && e2 < 1e-14 && std::fabs(ratio - 0.5) < 0.01 && fa && std::fabs(fa->lag() - c.run.out_shift) < 1e-12
          && c.run.out_shift > 1.0 && e3 < 2e-3*a,
          fmt("exactly, 1.5 s late: %.1e of the amplitude; through a checkpoint %.0e; follow T = the wave period: amplitude ratio %.3f (1/2); ",
              e1/a, e2, ratio)
          + fmt("in a model: the bodies' lag %.2f s, the spring length = 2.5 m + the elevation then (%.1e of the amplitude)",
                fa ? fa->lag() : -1.0, e3/a));
}

// a source that knows only its last time levels (as the sampled fluid): a request older than 0.12 s before "now" is
// flagged. The fluid excitation with a lag longer than tau_c + dt (a common lag) and the float ends must sample as the
// time passes, not when the lagged value is needed.
struct recent_waves : public wave_kinematics
{
    std::shared_ptr<wave_field> w;
    double now = 0.0;
    mutable int stale = 0;
    void check(double t) const {if(t < now - 0.12) ++stale;}
    double elevation(double x, double y, double t) const override {check(t); return w->elevation(x, y, t);}
    void kinematics(const Vec3 &p, double t, Vec3 &u, Vec3 &du, double &pr) const override {check(t); w->kinematics(p, t, u, du, pr);}
};

static void test_recent_source()
{
    std::cout<<"lagged excitation and float ends from a source that keeps only its last time levels"<<std::endl;
    const double h = 5.0;
    auto wf = std::make_shared<wave_field>(h, grav);
    wf->add_regular(0.4, 4.0, 30.0*M_PI/180.0, 0.4);
    auto src = std::make_shared<recent_waves>(); src->w = wf;
    // the database of test_fluid_excitation (written there)
    hydro_db db; db.read("/tmp/coral_fluid_lag.chd");
    auto pdb = std::make_shared<hydro_db>(db);
    model mo;
    rigid_body b; b.mass = 1000.0; b.inertia = Vec3(1,1,1).asDiagonal(); b.x = pdb->body[0].ref;
    mo.add_body(b);
    hydro_settings hs; hs.radiation = false; hs.hydrostatics = false; hs.buoyancy = false;
    hydro_load fr(mo, pdb, {0}, wf, hs), fa(mo, pdb, {0}, wf, hs);
    fluid_excitation_settings fs; fs.w_max = 3.5;
    fr.use_fluid_excitation(src, fs); fa.use_fluid_excitation(wf, fs);
    const double lag = fr.fluid()->lag() + 0.6;          // as a common lag rounded up
    fr.set_fluid_lag(lag); fa.set_fluid_lag(lag);
    fr.initialize(mo, 0.0); fa.initialize(mo, 0.0);
    float_point fp(src, 3.0, -2.0, 0.5, 0.0, 0.05, "f");
    fp.set_lag(lag);
    fp.initialize(mo, 0.0);
    double e = 0.0, nrm = 0.0, ez = 0.0;
    for(double t = 0.0; t <= 40.0; t += 0.05)
    {
        src->now = t;
        const VecX a = fr.excitation_force(t), r = fa.excitation_force(t);
        e = std::max(e, (a - r).cwiseAbs().maxCoeff()); nrm = std::max(nrm, r.cwiseAbs().maxCoeff());
        Vec3 p, v;
        fp.at(t, p, v);
        if(t > lag + 0.1) ez = std::max(ez, std::fabs(p(2) - 0.5 - wf->elevation(3.0, -2.0, t - lag)));
        fr.commit(mo, t, 0.05); fa.commit(mo, t, 0.05); fp.commit(mo, t, 0.05);
    }
    check(src->stale == 0 && e <= 1e-12*nrm && ez < 1e-12,
          fmt("lag tau_c + 0.65 s: no request older than 0.12 s (%.0f), excitation as from the full wave field (%.0e), ", src->stale, e/nrm)
          + fmt("float end the elevation lag seconds ago (%.0e m)", ez));
}


// Ikeda's roll damping: the eddy coefficient of the 2-D models of Ikeda, Himeno, Tanaka (1977, Table 1 and Fig. 22), the
// lift slope of their 1978 Table 1, the simple formula against its published value, the scaling of the components, the
// fit B1, B2, the load in a roll decay and the keyword
static void test_roll_damping()
{
    std::cout<<"roll damping (Ikeda)"<<std::endl;
    // C_R: B, d, sigma, bilge radius (negative: from the formula), measured (read off Fig. 22; 0: not measured there)
    // and the value of an independent evaluation of the 1977 formulas
    struct {const char *n; double B, d, sg, R, meas, ref;} cs[] = {
        {"A", 0.28, 0.112, 1.0, 0.0, 0.0, 7.111}, {"B", 0.28, 0.112, 0.997, 0.01, 0.0, 2.777}, {"C", 0.28, 0.112, 0.995, 0.02, 0.0, 0.941},
        {"D", 0.28, 0.112, 0.988, 0.03, 0.0, 0.631}, {"G", 0.185, 0.192, 0.799, -1.0, 0.07, 0.077}, {"H", 0.398, 0.193, 0.893, -1.0, 0.02, 0.017},
        {"I", 0.237, 0.096, 0.977, -1.0, 0.39, 0.423}, {"J", 0.343, 0.192, 0.593, -1.0, 0.10, 0.141}, {"K", 0.193, 0.125, 0.541, -1.0, 0.30, 0.308},
        {"L", 0.151, 0.144, 0.430, -1.0, 1.0, 1.106}};
    double er = 0.0, em = 0.0;
    for(const auto &q : cs)
    {
        ikeda_section e;
        e.B = q.B; e.d = q.d; e.sigma = q.sg; e.R = q.R;
        const double cr = ikeda_eddy_cr(e, 0.0);
        er = std::max(er, std::fabs(cr/q.ref - 1.0));
        if(q.meas > 0.0) em = std::max(em, std::fabs(cr - q.meas));
    }
    check(er < 0.02 && em < 0.12, fmt("eddy C_R of ten 2-D models (1977): within %.1e of the reference evaluation, within %.2f of the six measured (0.02 - 1.0)", er, em));
    // the bilge radius: a sharper bilge sheds more
    {
        ikeda_section e;
        e.B = 0.28; e.d = 0.112; e.sigma = 0.995;
        double o[7], c0, c1;
        e.R = 0.02; c0 = ikeda_eddy_cr(e, 0.0, o);
        e.R = -1.0; c1 = ikeda_eddy_cr(e, 0.0, o);
        check(std::fabs(o[6]*e.d - 2.0*e.d*std::sqrt(1.25*0.005/(4.0 - M_PI))) < 1.0e-12 && std::fabs(c0 - c1) < 0.05*c0,
              fmt("bilge radius from H0 and sigma: %.4f m for the 2 cm model, C_R %.3f against %.3f", o[6]*e.d, c1, c0));
    }
    // lift slope k_N l_0/d, printed table of 1978 (the two Series 60 rows with rounded dimensions: 2 %)
    struct {double L, B, d, Cm, ref;} ls[] = {{2.0, 0.364, 0.119, 0.995, 0.175}, {2.0, 0.333, 0.121, 0.990, 0.171}, {1.75, 0.254, 0.095, 0.970, 0.119},
        {1.8, 0.237, 0.096, 0.977, 0.148}, {1.8, 0.257, 0.103, 0.986, 0.156}, {1.8, 0.277, 0.111, 0.994, 0.172}, {2.0, 0.319, 0.130, 0.991, 0.178}};
    double el = 0.0;
    for(const auto &q : ls) el = std::max(el, std::fabs(0.3*ikeda_lift_slope(q.L, q.B, q.d, q.Cm)/q.ref - 1.0));
    check(el < 0.021, fmt("lift slope of seven models (1978, Table 1): within %.1f %%", 100.0*el));
    // the simple formula: L/B 6, B/d 4, Cb 0.65, Cm 0.98, 10 deg, bilge keels 0.025 B x 0.2 L, OG/d -0.2, w^ 0.6
    const double L = 300.0, B = 50.0, d = 12.5, Cb = 0.65, wh = 0.6, w = wh/std::sqrt(0.5*B/9.81), nd = 1025.0*L*B*d*Cb*B*B/std::sqrt(0.5*B/9.81);
    bool in = false;
    const ikeda_components c = ikeda_simple(L, B, d, Cb, 0.98, -0.2*d, 0.025*B, 0.2*L, 1.14e-6, 1025.0, 9.81, 10.0*M_PI/180.0, w, &in);
    check(std::fabs((c.total() + c.wave)/nd/0.010156148773301035 - 1.0) < 1.0e-9 && in && std::fabs(c.wave/nd - 3.49354e-3) < 1.0e-8
          && std::fabs(c.eddy/nd - 9.95030e-4) < 1.0e-9 && std::fabs(c.bk_normal/nd - 5.65270e-3) < 1.0e-8,
          fmt("simple formula (Kawahara 2009): B44^ %.9f against the published 0.010156149 (wave %.3e, eddy %.3e, bilge keels %.3e)",
              (c.total() + c.wave)/nd, c.wave/nd, c.eddy/nd, c.bk_normal/nd));
    bool out = true;
    ikeda_simple(L, B, d, 0.9, 0.98, 0.0, 0.0, 0.0, 1.14e-6, 1025.0, 9.81, 0.1, w, &out);
    check(!out, "simple formula: Cb 0.9 is reported outside its limits");
    // the sections' sum on a hull of that form (parabolic waterline, sections of sigma 0.98 amidships falling to the
    // ends) against the simple formula: the same order (the regression is of real hull forms)
    ikeda_hull h;
    h.L = L; h.B = B; h.d = d; h.Cm = 0.98; h.OG = -0.2*d; h.bk_b = 0.025*B; h.bk_x0 = -0.1*L; h.bk_x1 = 0.1*L;
    double vol = 0.0;
    for(int i=0; i<=40; ++i)
    {
        ikeda_section q;
        const double xi = -1.0 + 0.05*i, sh = 1.0 - std::pow(std::fabs(xi), 4.0);
        q.x = 0.5*L*xi; q.B = std::max(1.0e-9, B*sh); q.d = d; q.sigma = 0.55 + 0.43*sh;
        h.sec.push_back(q);
        if(i) vol += 0.5*(q.sigma*q.B*q.d + h.sec[i-1].sigma*h.sec[i-1].B*h.sec[i-1].d)*0.025*L;
    }
    h.Cb = vol/(L*B*d);
    const ikeda_components f = ikeda_damping(h, 1025.0, 10.0*M_PI/180.0, w, 0.0);
    const ikeda_components s = ikeda_simple(L, B, d, h.Cb, 0.98, h.OG, h.bk_b, 0.2*L, 1.14e-6, 1025.0, 9.81, 10.0*M_PI/180.0, w);
    {
        char t[320];
        std::snprintf(t, sizeof(t), "sections' sum against the simple formula (Cb %.3f): friction %.2e / %.2e, eddy %.2e / %.2e, bilge keels %.2e / %.2e (B44^)",
                      h.Cb, f.friction/nd, s.friction/nd, f.eddy/nd, s.eddy/nd, (f.bk_normal + f.bk_hull)/nd, s.bk_normal/nd);
        check(std::fabs(f.friction/s.friction - 1.0) < 0.03 && std::fabs(f.eddy/s.eddy - 1.0) < 0.25
              && std::fabs((f.bk_normal + f.bk_hull)/s.bk_normal - 1.0) < 0.25, t);
    }
    // scaling: eddy linear in amplitude and frequency, friction independent of the amplitude, the speed: lift linear,
    // eddy falling with (0.04 K)^2/(1 + (0.04 K)^2), friction rising with 1 + 4.1 U/(w L)
    const ikeda_components f2 = ikeda_damping(h, 1025.0, 5.0*M_PI/180.0, w, 0.0), fu = ikeda_damping(h, 1025.0, 10.0*M_PI/180.0, w, 8.0),
                           fv = ikeda_damping(h, 1025.0, 10.0*M_PI/180.0, w, 16.0);
    const double K = 0.04*w*L/8.0;
    check(std::fabs(f.eddy/f2.eddy - 2.0) < 1.0e-12 && std::fabs(f.friction/f2.friction - 1.0) < 1.0e-12 && f.lift == 0.0
          && std::fabs(fv.lift/fu.lift - 2.0) < 1.0e-12 && std::fabs(fu.eddy/f.eddy - K*K/(1.0 + K*K)) < 1.0e-12
          && std::fabs(fu.friction/f.friction - (1.0 + 4.1*8.0/(w*L))) < 1.0e-12 && fu.bk_normal == f.bk_normal,
          fmt("scaling with amplitude and speed: eddy x %.3f at half the amplitude, x %.3f at 8 m/s; lift %.3e N m s at 8 m/s", f2.eddy/f.eddy, fu.eddy/f.eddy, fu.lift));
    // the fit: B_e = B1 + 8/(3 pi) w phi B2 gives back the total at the amplitude and at half of it, and without
    // bilge keels (no hull-pressure part) at any amplitude
    double B1, B2;
    ikeda_fit(h, 1025.0, 10.0*M_PI/180.0, w, 8.0, B1, B2);
    const double e1 = std::fabs((B1 + 8.0/(3.0*M_PI)*w*10.0*M_PI/180.0*B2)/fu.total() - 1.0);
    const double e3 = std::fabs((B1 + 8.0/(3.0*M_PI)*w*3.0*M_PI/180.0*B2)/ikeda_damping(h, 1025.0, 3.0*M_PI/180.0, w, 8.0).total() - 1.0);
    ikeda_hull hn = h;
    hn.bk_b = 0.0;
    double C1, C2;
    ikeda_fit(hn, 1025.0, 10.0*M_PI/180.0, w, 8.0, C1, C2);
    const double e4 = std::fabs((C1 + 8.0/(3.0*M_PI)*w*3.0*M_PI/180.0*C2)/ikeda_damping(hn, 1025.0, 3.0*M_PI/180.0, w, 8.0).total() - 1.0);
    check(e1 < 1.0e-12 && e4 < 1.0e-10 && e3 < 0.1 && B1 > 0.0 && B2 > 0.0,
          fmt("B1, B2 fitted at 10 deg: the total at 10 deg to %.0e; at 3 deg within %.1e without bilge keels and %.1f %% with them", e1, e4, 100.0*e3));

    // the load: roll decay I p' + B1 p + B2 |p| p + k phi = 0 against RK4
    {
        const double I = 40.0, k = 600.0, b1 = 3.0, b2 = 25.0, p0 = 0.3;
        model m;
        rigid_body b;
        b.mass = 100.0;
        b.inertia = Vec3(I, 50, 50).asDiagonal();
        m.add_body(b);
        m.gravity = Vec3::Zero();
        m.add_constraint(std::make_unique<joint>(m, joint_type::revolute, -1, 0, Vec3::Zero(), Vec3::UnitX()));
        Mat6 Kk = Mat6::Zero();
        Kk(3,3) = k;
        m.add_load(std::make_unique<linear6>(m, 0, Vec3::Zero(), Kk, Mat6::Zero()));
        m.add_load(std::make_unique<roll_damping>(m, 0, b1, b2, "rd"));
        m.bodies[0].w(0) = p0;
        timeint ti;
        ti.initialize(m, 0.0);
        auto rhs = [&](double a, double p) {return (-k*a - (b1 + b2*std::fabs(p))*p)/I;};
        double ar = 0.0, pr = p0, err = 0.0;
        const double hs = 0.005, hr = hs/100.0;
        for(int i=0; i<int(6.0/hs); ++i)
        {
            ti.step(m, i*hs, hs);
            for(int j=0; j<100; ++j)
            {
                const double k1a = pr, k1p = rhs(ar, pr);
                const double k2a = pr + 0.5*hr*k1p, k2p = rhs(ar + 0.5*hr*k1a, pr + 0.5*hr*k1p);
                const double k3a = pr + 0.5*hr*k2p, k3p = rhs(ar + 0.5*hr*k2a, pr + 0.5*hr*k2p);
                const double k4a = pr + hr*k3p, k4p = rhs(ar + hr*k3a, pr + hr*k3p);
                ar += hr*(k1a + 2*k2a + 2*k3a + k4a)/6.0;
                pr += hr*(k1p + 2*k2p + 2*k3p + k4p)/6.0;
            }
            err = std::max(err, std::fabs(m.bodies[0].w(0) - pr));
        }
        check(err < 2.0e-3*p0, fmt("roll decay against I p' + B1 p + B2 |p| p + k phi = 0: max error %.1e rad/s (start %.1f rad/s, %.3f at the end)", err, p0, pr));
    }
    // the keyword: coefficients, Ikeda from sections, the simple formula, and the refusals
    {
        coral_case c1;
        c1.read_string("rho 1025\ntime dt 0.01 end 1\nbody s mass 1 inertia 1 1 1 cog 0 0 2.5\n"
                       "roll_damping a body s linear 3 quadratic 25\n"
                       "roll_damping b body s ikeda simple length 300 beam 50 draft 12.5 cb 0.65 cm 0.98 bilge_keel 1.25 -30 30 period 16.7216 amplitude 10\n"
                       "roll_damping c body s ikeda section -150 1e-9 12.5 0.55 section -75 46.875 12.5 0.953 section 0 50 12.5 0.98 section 75 46.875 12.5 0.953 "
                       "section 150 1e-9 12.5 0.55 speed 8 period 10 amplitude 5\n", ".");
        const roll_damping *ra = nullptr, *rb = nullptr, *rc = nullptr;
        for(const auto &l : c1.m.load_list)
        {
            if(l->name()=="a") ra = dynamic_cast<const roll_damping*>(l.get());
            if(l->name()=="b") rb = dynamic_cast<const roll_damping*>(l.get());
            if(l->name()=="c") rc = dynamic_cast<const roll_damping*>(l.get());
        }
        const double wk = 2.0*M_PI/16.7216, ph = 10.0*M_PI/180.0;
        const ikeda_components sk = ikeda_simple(300, 50, 12.5, 0.65, 0.98, -2.5, 1.25, 60, 1.14e-6, 1025, 9.81, ph, wk);
        const bool ok = ra && rb && rc && ra->B1() == 3.0 && ra->B2() == 25.0
                     && std::fabs((rb->B1() + 8.0/(3.0*M_PI)*wk*ph*rb->B2())/sk.total() - 1.0) < 1.0e-12 && rc->B1() > 0.0 && rc->B2() > 0.0;
        check(ok, fmt("keyword roll_damping: coefficients; ikeda simple (og from the cog: -2.5 m) total %.4e N m s; ikeda with sections B1 %.3e, B2 %.3e",
                      sk.total(), rc ? rc->B1() : 0.0, rc ? rc->B2() : 0.0));
        int nref = 0;
        for(const char *bad : {"roll_damping a body s\n", "roll_damping a body s ikeda period 5 amplitude 5\n", "roll_damping a body s ikeda simple length 300 beam 50 draft 12.5 cb 0.65 cm 0.98 amplitude 5\n",
                               "roll_damping a body s ikeda simple length 300 beam 50 draft 12.5 cb 0.65 cm 0.98 speed 3 period 6 amplitude 5\n", "roll_damping a body s linear 1 ikeda simple period 5 amplitude 5\n"})
        {
            coral_case cb;
            try {cb.read_string(std::string("rho 1025\ntime dt 0.01 end 1\nbody s mass 1 inertia 1 1 1 cog 0 0 0\n") + bad, ".");}
            catch(const std::exception&) {++nref;}
        }
        check(nref == 5, fmt("keyword roll_damping: %.0f of 5 incomplete or contradictory entries refused", double(nref)));
    }
    // a ship that does not lie along the body's x axis: the roll rate and the moment about its own axis, in the body frame
    {
        coral_case c;
        c.read_string("rho 1000\ntime dt 0.01 end 1\nbody s mass 1 inertia 1 1 1 cog 0 0 0\nroll_damping a body s linear 3 quadratic 25 axis -4 3 0\n", ".");
        const roll_damping *rd = nullptr;
        for(const auto &l : c.m.load_list)
            if(!rd) rd = dynamic_cast<const roll_damping*>(l.get());
        rigid_body &b = c.m.bodies[0];
        const Vec3 e(-0.8, 0.6, 0.0);
        b.R = (Eigen::AngleAxisd(0.3, Vec3::UnitX())*Eigen::AngleAxisd(-0.7, Vec3::UnitZ())).toRotationMatrix();
        b.w = 0.4*e + 0.3*Vec3(0.6, 0.8, 0.0) - 0.2*Vec3::UnitZ();
        VecX f = VecX::Zero(c.m.ndof());
        rd->eval(c.m, 0.0, f);
        const Vec3 M = f.segment<3>(3), body = -(3.0*0.4 + 25.0*0.16)*e;
        const double d = std::min((M - body).norm(), (M - b.R*body).norm());
        bool refused = false;
        try {coral_case q; q.read_string("body s mass 1 inertia 1 1 1\nroll_damping a body s linear 1 quadratic 2 strips 4 span -1 1 axis 0 1 0\n", ".");}
        catch(const std::exception &) {refused = true;}
        check(d < 1.0e-12 && refused, fmt("axis -4 3 0: moment %.4f N m about it, within %.0e; with strips refused", M.norm(), d));
    }
    // the hull in strips, flexible (set_strips, ikeda_strips): a box barge 2.4 x 0.6 x 0.12 m
    {
        ikeda_hull h;
        h.L = 2.4; h.B = 0.6; h.d = 0.12; h.Cb = 1.0; h.Cm = 1.0; h.OG = -0.04;
        for(int q = 0; q < 2; ++q) {ikeda_section e; e.x = -1.2 + 2.4*q; e.B = 0.6; e.d = 0.12; e.sigma = 1.0; e.R = 0.0; h.sec.push_back(e);}
        const double w = 4.6, phi = 0.05;
        double B1, B2;
        ikeda_fit(h, 1000.0, phi, w, 0.0, B1, B2);
        std::vector<double> xs, b1, b2;
        ikeda_strips(h, 1000.0, phi, w, 0.0, 12, xs, b1, b2);
        double s1 = 0.0, s2 = 0.0, eu = 0.0;
        for(int q = 0; q < 12; ++q) {s1 += b1[q]; s2 += b2[q]; eu = std::max({eu, std::fabs(b2[q]*12.0/B2 - 1.0), std::fabs(xs[q] - (-1.1 + 0.2*q))});}
        // the eddy damping of the sharp-cornered barge (Ikeda, Fujiwara, Katayama 1993), for comparison
        const double H0 = 2.5, og = h.OG/h.d, bb = 2.0/M_PI*1000.0*h.L*std::pow(h.d, 4)*(H0*H0 + 1.0 - og)*(H0*H0 + (1.0 - og)*(1.0 - og))*phi*w;
        const double be = ikeda_damping(h, 1000.0, phi, w, 0.0).eddy;
        check(std::fabs(s1 - B1) < 1e-12*(std::fabs(B1) + 1.0) && std::fabs(s2/B2 - 1.0) < 1e-12 && eu < 1e-9 && be > 0.5*bb && be < 2.0*bb,
              fmt("ikeda_strips, box barge in 12 strips: sums B1 %.4g, B2 %.4g as the hull's, strips equal within %.1e; eddy %.3f N m s",
                  s1, s2, eu, be) + fmt(" (the 1993 formula of the sharp-cornered barge %.3f)", bb));
        // without modes the strips give the hull's moment; with a twist theta_x = x/1.2 q the modes' force is
        // -sum (B1_s + B2_s |dq theta_s|) dq theta_s^2 and the body has no moment
        model m;
        rigid_body b;
        b.mass = 170.0; b.inertia = Vec3(9.0, 80.0, 80.0).asDiagonal();
        m.add_body(b);
        const int c0 = m.add_coordinates(1, "q");
        roll_damping r0(m, 0, B1, B2, "r0"), r1(m, 0, 0.0, 0.0, "r1"), r2(m, 0, 0.0, 0.0, "r2");
        r1.set_strips(m, b1, b2, {}, -1);
        std::vector<double> th;
        for(double x : xs) th.push_back(x/1.2);
        r2.set_strips(m, b1, b2, {th}, c0);
        m.bodies[0].w = Vec3(0.3, 0.1, -0.2);
        const double e0 = std::fabs(r1.moment(m)/r0.moment(m) - 1.0);
        m.bodies[0].w.setZero(); m.cv(c0) = 0.4;
        double qe = 0.0;
        for(int q = 0; q < 12; ++q) qe -= (b1[q] + b2[q]*std::fabs(0.4*th[q]))*0.4*th[q]*th[q];
        const double Q = r2.mode_force(m)(0), Mb = r2.moment(m);
        VecX f = VecX::Zero(m.ndof());
        r2.eval(m, 0.0, f);
        // roll and twist together: the strips at their own velocities, the power negative
        m.bodies[0].w = Vec3(0.2, 0.0, 0.0);
        std::vector<double> v;
        r2.channel_values(m, 0.0, v);
        double pw = 0.0;
        for(int q = 0; q < 12; ++q) {const double ps = 0.2 + 0.4*th[q]; pw -= (b1[q] + b2[q]*std::fabs(ps))*ps*ps;}
        check(e0 < 1e-13 && std::fabs(Q/qe - 1.0) < 1e-13 && Q < 0.0 && std::fabs(Mb) < 1e-12*std::fabs(Q) && f(m.coord_dof(c0)) == Q
              && v.size() == 3 && std::fabs(v[1]/pw - 1.0) < 1e-12,
              fmt("roll_damping in strips: the hull's moment without modes (%.1e); a twist at 0.4 /s: Q %.5f N (sum over the strips %.5f), no moment "
                  "on the body", e0, Q, qe) + fmt("; roll and twist: power %.5f W (%.5f)", v[1], pw));
        // the keyword: Ikeda with sections in strips and a mode from a file; coefficients over a span
        {
            std::ofstream fmo("roll_strip_modes.dat");
            fmo<<"# test\n# per mode: body x y z ux uy uz rx ry rz\n# mode 1 1 Hz modal_mass 2\n";
            for(int q = 0; q <= 24; ++q) {const double x = -1.2 + 0.1*q; fmo<<"h:"<<q<<" "<<x<<" 0 0 0 0 0 "<<x/1.2<<" 0 0\n";}
        }
        coral_case c;
        c.read_string("rho 1000\ngravity 0 0 -9.81\ntime dt 0.1 end 0.1\nbody s mass 170 inertia 9 80 80 cog 0 0 0.04\nmodal hull mass 2 frequency 1\n"
                      "roll_damping a body s ikeda section -1.2 0.6 0.12 1 section 1.2 0.6 0.12 1 period 1.365914 amplitude 2.864789 strips 12 "
                      "mode shapes roll_strip_modes.dat 1 nodes h: modal hull\n"
                      "roll_damping d body s linear 1.2 quadratic 6 strips 4 span -1.2 1.2\n", ".");
        std::remove("roll_strip_modes.dat");
        const roll_damping *ka = nullptr, *kd = nullptr;
        for(const auto &l : c.m.load_list)
            if(auto *q = dynamic_cast<const roll_damping*>(l.get())) (q->name() == "a" ? ka : kd) = q;
        bool ok = ka && kd && ka->nstrip() == 12 && ka->nmode() == 1 && kd->nstrip() == 4 && kd->nmode() == 0 && std::fabs(kd->B2() - 6.0) < 1e-12;
        double qk = 0.0;
        if(ok)
        {
            c.m.bodies[0].w.setZero(); c.m.cv.setZero(); c.m.cv(0) = 0.4;
            qk = ka->mode_force(c.m)(0);
        }
        bool refused = false;
        try {coral_case e; e.read_string("body s mass 1 inertia 1 1 1\nroll_damping a body s linear 1 quadratic 2 strips 4\n", ".");}
        catch(const std::exception&) {refused = true;}
        check(ok && qk < 0.0 && std::fabs(ka->B2()/B2 - 1.0) < 0.3 && refused,
              fmt("keyword roll_damping strips, mode ... modal: 12 strips and a mode (Q %.5f N at 0.4 /s, B2 %.4g); linear and quadratic over a span; "
                  "strips without sections or span refused", qk, ka ? ka->B2() : 0.0));
    }
}


// a closed box (x in +-L/2, y in +-B/2, z from z0 to z1) as triangles with the normals outward, n cells per edge
static std::vector<std::array<Vec3,3>> box_triangles(double L, double B, double z0, double z1, int n)
{
    std::vector<std::array<Vec3,3>> t;
    auto face = [&](const Vec3 &o, const Vec3 &a, const Vec3 &b)        // a x b outward
    {
        for(int i=0; i<n; ++i)
            for(int j=0; j<n; ++j)
            {
                const Vec3 p0 = o + a*(double(i)/n) + b*(double(j)/n), p1 = p0 + a/n, p2 = p1 + b/n, p3 = p0 + b/n;
                t.push_back({p0, p1, p2});
                t.push_back({p0, p2, p3});
            }
    };
    const Vec3 c(-0.5*L, -0.5*B, z0), ex(L, 0, 0), ey(0, B, 0), ez(0, 0, z1 - z0);
    face(c, ey, ex);                 // bottom, -z
    face(c + ez, ex, ey);            // top, +z
    face(c, ex, ez);                 // y = -B/2, -y
    face(c + ey, ez, ex);            // y = +B/2, +y
    face(c, ez, ey);                 // x = -L/2, -x
    face(c + ex, ey, ez);            // x = +L/2, +x
    return t;
}

// body-nonlinear Froude-Krylov and hydrostatics: a box against the wall-sided formulas, the linear Froude-Krylov force
// against the integral of the Airy pressure, the nonlinear force tending to it, free heave and roll, the keyword
static void test_fk_load()
{
    std::cout<<"body-nonlinear Froude-Krylov and hydrostatics"<<std::endl;
    const double L = 4.0, B = 2.0, T = 1.0, g = 9.81;
    fk_settings fs;
    fs.rho = rho; fs.g = g;
    auto make = [&](model &m, const std::vector<std::array<Vec3,3>> &tri, std::shared_ptr<const wave_kinematics> w, const fk_settings &s)
    {
        rigid_body b;
        b.mass = rho*L*B*T;
        b.inertia = Vec3(b.mass*0.6*0.6, b.mass*1.2*1.2, b.mass*1.2*1.2).asDiagonal();
        m.add_body(b);
        return std::make_unique<fk_load>(m, 0, tri, w, s, "fk");
    };
    // 1. still water: sunk and heeled, the buoyancy rho g V and the wall-sided righting arm sin(phi) (GM + BM tan^2(phi)/2)
    {
        model m;
        const auto fk = make(m, box_triangles(L, B, -T, T, 2), nullptr, fs);
        m.bodies[0].x(2) = -0.3;
        const Vec6 F1 = fk->force(m, 0.0);
        const double e1 = std::fabs(F1(2)/(rho*g*L*B*(T + 0.3)) - 1.0) + (F1.head<2>().norm() + F1.tail<3>().norm())/(rho*g*L*B*T);
        m.bodies[0].x(2) = 0.0;
        const double phi = 0.3, BM = B*B/(12.0*T), GM = BM - 0.5*T;
        m.bodies[0].R = exp_so3(Vec3(phi, 0.0, 0.0));
        double wet = 0.0;
        const Vec6 F2 = fk->force(m, 0.0, &wet);
        const double GZ = std::sin(phi)*(GM + 0.5*BM*std::tan(phi)*std::tan(phi)), V = L*B*T;
        const double e2 = std::fabs(F2(2)/(rho*g*V) - 1.0) + std::fabs(F2(3) + rho*g*V*GZ)/(rho*g*V*B);
        // the wetted area of the heeled box: bottom, the two ends (B T each) and the sides T -+ B tan(phi)/2 deep
        const double e3 = std::fabs(wet - (L*B + 2.0*B*T + 2.0*L*T))/(L*B);
        // pitch: GZ along the length with BM_L = L^2/(12 T)
        const double th = 0.2, BML = L*L/(12.0*T), GZL = std::sin(th)*(BML - 0.5*T + 0.5*BML*std::tan(th)*std::tan(th));
        m.bodies[0].R = exp_so3(Vec3(0.0, th, 0.0));
        const Vec6 F3 = fk->force(m, 0.0);
        const double e4 = std::fabs(F3(4) + rho*g*V*GZL)/(rho*g*V*L);
        check(e1 < 1.0e-12 && e2 < 1.0e-12 && e3 < 1.0e-12 && e4 < 1.0e-12,
              fmt("box in still water: sunk 0.3 m %.0e, heeled 0.3 rad (righting arm %.4f m) %.0e, wetted area and pitched 0.2 rad %.0e", e1, GZ, e2, e4 > e3 ? e4 : e3));
    }
    // 2. the linear Froude-Krylov force of a wave along x: F_z = rho g a exp(-k T) B (2/k) sin(k L/2) cos(w t),
    //    F_x = -2 rho g a B (1 - exp(-k T))/k sin(k L/2) sin(w t), M_y from the bottom and the ends
    const double a = 0.05, w = 2.0, k = w*w/g;
    auto wf = std::make_shared<wave_field>(-1.0, g);
    wf->add_component(a, w, 0.0, 0.0);
    {
        model m;
        fs.linear_fk = true;
        const auto fk = make(m, box_triangles(L, B, -T, T, 24), wf, fs);
        double ez = 0.0, ex = 0.0, em = 0.0;
        for(double t : {0.0, 0.4, 1.1, 2.3})
        {
            const Vec6 F = fk->linear_fk(t);
            const double Fz = rho*g*a*std::exp(-k*T)*B*2.0/k*std::sin(0.5*k*L)*std::cos(w*t);
            const double Fx = -2.0*rho*g*a*B*(1.0 - std::exp(-k*T))/k*std::sin(0.5*k*L)*std::sin(w*t);
            // M_y = int (z F_x' - x F_z'): the bottom int x p dx = -sin(w t) (2 sin(kL/2)/k^2 - L cos(kL/2)/k) ..., the ends
            // int z exp(k z) dz = (-1 + exp(-k T)(1 + k T))/k^2
            const double Ib = rho*g*a*std::exp(-k*T)*B*std::sin(w*t)*(2.0*std::sin(0.5*k*L)/(k*k) - L*std::cos(0.5*k*L)/k);
            const double Ie = -2.0*rho*g*a*B*std::sin(0.5*k*L)*std::sin(w*t)*(-1.0 + std::exp(-k*T)*(1.0 + k*T))/(k*k);
            const double My = Ie - Ib;
            ez = std::max(ez, std::fabs(F(2) - Fz)); ex = std::max(ex, std::fabs(F(0) - Fx)); em = std::max(em, std::fabs(F(4) - My));
        }
        const double F0 = rho*g*a*B*L;
        check(ez < 1.0e-4*F0 && ex < 1.0e-4*F0 && em < 1.0e-4*F0*L, fmt("linear Froude-Krylov force on the box (24 cells per edge): F_z %.1e, F_x %.1e, M_y/L %.1e of rho g a B L", ez/F0, ex/F0, em/F0/L));
        // 3. the nonlinear force on the fixed box minus the still-water buoyancy tends to the linear one: the rest of
        //    second order in the amplitude
        double r[2];
        for(int j=0; j<2; ++j)
        {
            const double aj = j ? 0.5*a : a;
            auto wj = std::make_shared<wave_field>(-1.0, g);
            wj->add_component(aj, w, 0.0, 0.0);
            model mj;
            const auto fj = make(mj, box_triangles(L, B, -T, T, 24), wj, fs);
            const Vec6 d = fj->force(mj, 0.4) - fj->linear_fk(0.4) - Vec6((Vec6()<<0, 0, rho*g*L*B*T, 0, 0, 0).finished());
            r[j] = d.head<3>().norm()/(rho*g*aj*B*L);
        }
        check(r[0] < 0.05 && std::fabs(r[0]/r[1] - 2.0) < 0.3, fmt("nonlinear minus linear force on the fixed box: %.4f of rho g a B L at a = %.3f m, %.4f at half of it (second order)", r[0], a, r[1]));
        const Vec6 Ft = fk->total(m, 0.4), Fd = fk->force(m, 0.4) - fk->linear_fk(0.4);
        check((Ft - Fd).norm() == 0.0, "linear_fk: the load is the integral minus the linear Froude-Krylov force");
        // a body that has moved on: 'displaced' takes the linear force where it is now, that of the time shifted by its way
        fs.displaced = true;
        model md;
        const auto fd = make(md, box_triangles(L, B, -T, T, 24), wf, fs);
        const double d = 7.3;
        md.bodies[0].x(0) += d;
        const Vec6 F1 = fd->linear_fk(md, 0.9), F2 = fd->linear_fk(0.9 - k*d/w);
        const Vec6 R = fd->total(md, 0.9) - Vec6((Vec6()<<0, 0, rho*g*L*B*T, 0, 0, 0).finished());
        check((F1 - F2).norm() < 1e-9*F0 && R.head<3>().norm() < 0.05*F0, fmt("displaced: %.1e off the time shift, %.3f of rho g a B L left of the wave's force after %.1f m", (F1 - F2).norm()/F0, R.head<3>().norm()/F0, d));
        // a hull that sails heeled: the mean surface of the linear force heeled as she is, afloat with the same volume
        // (a wall-sided box turns about the middle of its water line)
        const double phi = 0.3;
        const Vec3 G(0.0, 0.0, 0.5);
        double rise = 0.0, left[2];
        const auto up = box_triangles(L, B, -T, T, 24);
        const auto he = panel_mesh::heeled(up, G, phi, rise);
        const double V = panel_mesh::below_water(he).hydrostatics(0).volume;
        check(std::fabs(rise + 0.5*(1.0 - std::cos(phi))) < 1e-6 && std::fabs(V/(L*B*T) - 1.0) < 1e-6, fmt("heeled hull: rise %.5f m, volume %.6f of the upright", rise, V/(L*B*T)));
        auto beam = std::make_shared<wave_field>(-1.0, g);
        beam->add_component(a, w, 0.5*M_PI, 0.0);
        for(int j=0; j<2; ++j)
        {
            model mh;
            rigid_body b;
            b.mass = rho*L*B*T; b.inertia = Vec3(b.mass, b.mass, b.mass).asDiagonal(); b.x = G;
            mh.add_body(b);
            fk_load fh(mh, 0, up, beam, fs, "fk");
            if(j) fh.set_mean(he, G + Vec3(0.0, 0.0, rise));
            mh.bodies[0].x(2) += rise;
            mh.bodies[0].R = exp_so3(Vec3(phi, 0.0, 0.0));
            fk_load still(mh, 0, he, nullptr, fk_settings{rho, g}, "still");
            left[j] = 0.0;
            for(double t : {0.0, 0.4, 0.8, 1.2}) left[j] = std::max(left[j], std::fabs((fh.total(mh, t) - still.force(mh, t))(3))/(rho*g*a*B*L*B));
        }
        check(left[1] < 0.02 && left[0] > 5.0*left[1], fmt("heeled 0.3 rad in beam waves: roll moment left %.4f of rho g a B^2 L with the heeled mean surface, %.4f with the upright", left[1], left[0]));
        // vertical: heave, roll and pitch as before, no horizontal force and no yaw moment
        {
            model mh;
            rigid_body b;
            b.mass = rho*L*B*T; b.inertia = Vec3(b.mass, b.mass, b.mass).asDiagonal(); b.x = G;
            mh.add_body(b);
            fk_settings fv = fs;
            fv.vertical = true;
            fk_load f0(mh, 0, up, beam, fs, "fk"), f1(mh, 0, up, beam, fv, "fk");
            mh.bodies[0].R = exp_so3(Vec3(0.1, 0.05, 0.0));
            const Vec6 A = f0.total(mh, 0.3), C = f1.total(mh, 0.3);
            check(C(0) == 0.0 && C(1) == 0.0 && C(5) == 0.0 && (A - C).segment<3>(2).norm() < 1.0e-9*A.norm() && std::fabs(A(1)) > 1.0,
                  fmt("vertical: the horizontal part (%.0f N) left out, heave, roll and pitch the same", A(1)));
        }
        fs.displaced = false;
        fs.linear_fk = false;
    }
    // 4. free in still water (gravity and this load alone): heave from 0.4 m keeps the period 2 pi sqrt(T/g) of the
    //    wall-sided box; small roll about G at the water level is unstable for this box (GM < 0), a wider one rolls
    //    with 2 pi sqrt(I/(rho g V GM))
    {
        model m;
        const auto tri = box_triangles(L, B, -T, T, 2);
        rigid_body b;
        b.mass = rho*L*B*T;
        b.inertia = Vec3(b.mass, b.mass, b.mass).asDiagonal();
        m.add_body(b);
        m.gravity = Vec3(0.0, 0.0, -g);
        m.add_load(std::make_unique<gravity_load>());
        m.add_load(std::make_unique<fk_load>(m, 0, tri, nullptr, fs, "fk"));
        m.bodies[0].x(2) = 0.4;
        timeint ti;
        ti.initialize(m, 0.0);
        const double h = 0.002;
        double tc[2] = {0.0, 0.0}, zp = 0.4, zmin = 0.0;
        int nc = 0;
        for(int i=0; i<int(5.0/h) && nc<2; ++i)
        {
            ti.step(m, i*h, h);
            const double z = m.bodies[0].x(2);
            zmin = std::min(zmin, z);
            if(zp > 0.0 && z <= 0.0) tc[nc++] = (i + 1)*h - h*z/(z - zp)*(-1.0);
            zp = z;
        }
        const double Tn = 2.0*M_PI*std::sqrt(T/g);
        check(nc == 2 && std::fabs((tc[1] - tc[0])/Tn - 1.0) < 2.0e-3 && std::fabs(zmin + 0.4) < 2.0e-3,
              fmt("free heave of the box from 0.4 m: period %.4f s against %.4f s, lowest point %.4f m", tc[1] - tc[0], Tn, zmin));
    }
    // 5. the keyword: a box written as STL, the buoyancy of the body sunk by its initial position
    {
        const auto tri = box_triangles(L, B, -T, T, 1);
        std::ofstream f("fk_box_test.stl");
        f<<"solid box\n";
        for(const auto &q : tri)
        {
            const Vec3 n = (q[1] - q[0]).cross(q[2] - q[0]).normalized();
            f<<"facet normal "<<n(0)<<" "<<n(1)<<" "<<n(2)<<"\nouter loop\n";
            for(const Vec3 &v : q) f<<"vertex "<<v(0)<<" "<<v(1)<<" "<<v(2)<<"\n";
            f<<"endloop\nendfacet\n";
        }
        f<<"endsolid box\n";
        f.close();
        coral_case c;
        c.read_string("rho 1025\ngravity 0 0 -9.81\ntime dt 0.01 end 1\nwaves regular H 0.1 T 3 direction 0\nbody s mass 8200 inertia 1 1 1 cog 0 0 0\n"
                      "fk f body s mesh fk_box_test.stl at 0 0 -0.25 no_waves\nfk l body s mesh fk_box_test.stl linear_fk speed 1.5\n", ".");
        const fk_load *ff = nullptr, *fl = nullptr;
        for(const auto &l : c.m.load_list)
        {
            if(l->name()=="f") ff = dynamic_cast<const fk_load*>(l.get());
            if(l->name()=="l") fl = dynamic_cast<const fk_load*>(l.get());
        }
        const double Fz = ff ? ff->force(c.m, 0.0)(2) : 0.0;
        int nref = 0;
        try {coral_case cb; cb.read_string("rho 1025\ntime dt 0.01 end 1\nbody s mass 1 inertia 1 1 1 cog 0 0 0\nfk l body s mesh fk_box_test.stl linear_fk\n", ".");}
        catch(const std::exception&) {++nref;}
        try {coral_case cb; cb.read_string("rho 1025\ntime dt 0.01 end 1\nbody s mass 1 inertia 1 1 1 cog 0 0 0\nfk l body s mesh no_such_file.stl\n", ".");}
        catch(const std::exception&) {++nref;}
        // the waterline's file is of the upright hull at her place
        int nwl = 0;
        for(const char *q : {"heel 5", "displaced"})
        {
            try
            {
                coral_case cb;
                cb.read_string(std::string("rho 1025\ntime dt 0.01 end 1\nwaves regular H 0.1 T 3 direction 0\nbody s mass 1 inertia 1 1 1 cog 0 0 0\n"
                                           "fk l body s mesh fk_box_test.stl linear_fk waterline none.dat ") + q + "\n", ".");
            }
            catch(const std::exception &e) {if(std::string(e.what()).find("not with heel or displaced") != std::string::npos) ++nwl;}
        }
        check(nwl == 2, "keyword fk: waterline with heel or displaced refused");
        std::remove("fk_box_test.stl");
        check(ff && fl && std::fabs(Fz/(1025.0*9.81*L*B*1.25) - 1.0) < 1.0e-12 && nref == 2,
              fmt("keyword fk: the box from an STL file moved 0.25 m down, buoyancy %.1f N (rho g L B 1.25: %.1f); linear_fk without waves and a missing file refused", Fz, 1025.0*9.81*L*B*1.25));
    }
}
// slamming of a hull's sections by the momentum theory (hull_slam): the sections of a V-bottomed prism, the wedge's force
// rho pi p^2 h V^2/tan^2 beta entering still water (von Karman, Wagner), none leaving or above the chine; the added mass
// of the sections (Lewis forms) and the relief by it when the ship is slowed down; the relative velocity and its rate in
// waves at speed; the modes' generalized force; the keywords; headings of a database out of order
static void test_hull_slam()
{
    std::cout<<"hull slamming (momentum theory)"<<std::endl;
    const double L = 6.0, B = 2.0, T = 0.5, Fb = 0.5, tb = T/(0.5*B);        // tan(beta) = 0.5
    // the prism: keel at z = -T, chines at z = 0, vertical sides to z = Fb; triangles' normals outward
    std::vector<std::array<Vec3,3>> tri;
    auto quad = [&](const Vec3 &a, const Vec3 &b, const Vec3 &c, const Vec3 &d) {tri.push_back({a, b, c}); tri.push_back({a, c, d});};
    for(int sg = -1; sg <= 1; sg += 2)
    {
        const Vec3 k0(-0.5*L, 0, -T), k1(0.5*L, 0, -T), c0(-0.5*L, sg*0.5*B, 0), c1(0.5*L, sg*0.5*B, 0), d0(-0.5*L, sg*0.5*B, Fb), d1(0.5*L, sg*0.5*B, Fb);
        if(sg > 0) {quad(k0, k1, c1, c0); quad(c0, c1, d1, d0);}
        else {quad(k0, c0, c1, k1); quad(c0, d0, d1, c1);}
    }
    const std::vector<slam_section> sec = hull_slam::sections(tri, 12, 20);
    double es = 0.0;
    for(const slam_section &q : sec)
        for(size_t j = 0; j < q.z.size(); ++j)
            es = std::max(es, std::fabs(q.c[j] - std::min(q.z[j]/tb, 0.5*B)) + std::fabs(q.zk + T) + std::fabs(q.dx - L/12.0));
    check(sec.size() == 12 && es < 1e-12, fmt("sections of a V-bottomed prism: 12 stations, keel, length and half breadth z/tan(beta) to the chine within %.1e", es));
    auto make = [&](model &m, std::shared_ptr<const wave_kinematics> w, double p, double U)
    {
        rigid_body b;
        b.mass = 1000.0;
        b.inertia = Vec3(1000.0, 1000.0, 1000.0).asDiagonal();
        m.add_body(b);
        hull_slam_settings hs;
        hs.rho = rho; hs.pileup = p; hs.speed = U; hs.exchange = false;
        return std::make_unique<hull_slam>(m, 0, sec, w, hs, "sl");
    };
    {
        double e = 0.0, f1 = 0.0;
        for(double p : {1.0, 0.5*M_PI})
        {
            model m;
            const auto sl = make(m, nullptr, p, 0.0);
            const double V = 2.0, h = 0.2;
            m.bodies[0].x(2) = T - h;            // the keel h below the still water
            m.bodies[0].v(2) = -V;
            VecX f = VecX::Zero(m.ndof());
            sl->eval(m, 0.0, f);
            const double ref = L*rho*M_PI*p*p*h*V*V/(tb*tb);
            e = std::max(e, std::fabs(f(2)/ref - 1.0) + std::fabs(f(4))/(ref*L));
            if(p == 1.0) f1 = f(2);
            // leaving the water, and the chine wet: none
            m.bodies[0].v(2) = V;
            VecX g1 = VecX::Zero(m.ndof());
            sl->eval(m, 0.0, g1);
            m.bodies[0].v(2) = -V; m.bodies[0].x(2) = T - 1.01*T/p;
            VecX g2 = VecX::Zero(m.ndof());
            sl->eval(m, 0.0, g2);
            e = std::max(e, (g1.norm() + g2.norm())/ref);
        }
        check(e < 1e-12, fmt("wedge entering still water at 2 m/s, keel 0.2 m deep: %.1f N (rho pi h V^2 L/tan^2 beta), Wagner's (pi/2)^2 times it, "
                             "within %.1e; none leaving or with the chine wet", f1, e));
    }
    // the added mass: half ellipses are Lewis forms with a33 = rho pi/2 b^2 at any draught; a deep narrow V less than that
    {
        double e = 0.0;
        for(double H : {0.5, 1.0, 2.0})
        {
            slam_section q;
            for(int j = 0; j <= 4000; ++j) {const double z = 0.5*(1.0 - std::cos(M_PI*j/4000.0)); q.z.push_back(z); q.c.push_back(H*std::sqrt(std::max(0.0, 1.0 - (1.0 - z)*(1.0 - z))));}
            e = std::max(e, std::fabs(q.added_mass(1.0)/(0.5*M_PI*H*H) - 1.0));
        }
        slam_section v;
        v.z = {0.0, 2.0}; v.c = {0.0, 1.0};
        const double C1 = v.added_mass(1.0)/(0.5*M_PI*0.25), C2 = v.added_mass(2.0)/(0.5*M_PI);
        check(e < 1e-5 && std::fabs(C1/C2 - 1.0) < 1e-12 && C1 > 0.70 && C1 < 0.85 && v.added_mass(3.0) == v.added_mass(2.0) && v.added_mass(-1.0) == 0.0,
              fmt("added mass of the sections: half ellipses rho pi/2 b^2 within %.1e; a V twice as deep as its half breadth %.3f of it", e, C1));
    }
    // the added mass over that at the draught h0 times the rate of V: 0.7 of it below the draught, relief and pull when
    // the entry slows down, a pull when the section is lifted out; all of it above, so that with the database's
    // m(h0) dV/dt none is left in the air; the mode's acceleration counts as the body's
    {
        slam_section q;
        q.x = 0.0; q.y = 0.0; q.zk = -0.2; q.dx = 1.0;
        for(int j = 0; j <= 50; ++j) {q.z.push_back(0.02*j); q.c.push_back(0.02*j/tb);}
        model m;
        rigid_body b;
        m.add_body(b);
        const int c0 = m.add_coordinates(1, "q");
        hull_slam_settings hs;
        hs.rho = rho; hs.pileup = 1.0;
        hull_slam sl(m, 0, {q}, nullptr, hs, "sl");
        sl.set_modes(m, {{0.5}}, c0);
        const double V = 2.0, h = 0.6, h0 = 0.2;
        const double fv = rho*M_PI*h*V*V/(tb*tb), dm = rho*(q.added_mass(h) - q.added_mass(h0));
        m.bodies[0].x(2) = h0 - h;
        m.bodies[0].v(2) = -V;
        auto force = [&](double a, double ca) {m.bodies[0].vd(2) = a; m.ca(c0) = ca; return sl.line_force(m, 0.0)[0];};
        const double e = std::max({std::fabs(force(0.0, 0.0)/fv - 1.0), std::fabs(force(3.0, 0.0)/(fv - 2.1*dm) - 1.0),
                                   std::fabs(force(2.0, 2.0)/(fv - 2.1*dm) - 1.0), std::fabs(force(-3.0, 0.0)/(fv + 2.1*dm) - 1.0),
                                   std::fabs(force(100.0, 0.0)/(fv - 70.0*dm) - 1.0)});
        m.bodies[0].v(2) = V;                // lifted out, the lift slowing down and speeding up
        const double e1 = std::max(std::fabs(force(3.0, 0.0)/(-2.1*dm) - 1.0), std::fabs(force(-3.0, 0.0)/(2.1*dm) - 1.0));
        m.bodies[0].v(2) = -V;
        m.bodies[0].x(2) = 0.1;              // 0.1 m deep, above the draught
        const double f1 = rho*M_PI*0.1*V*V/(tb*tb), d1 = rho*(q.added_mass(0.1) - q.added_mass(h0));
        const double e2 = std::fabs(force(-1.0, 0.0)/(f1 + d1) - 1.0);
        m.bodies[0].x(2) = 0.5;              // in the air, falling: the database's force taken off
        const double e3 = std::fabs(force(-9.81, 0.0)/(-rho*q.added_mass(h0)*9.81) - 1.0);
        m.bodies[0].x(2) = 0.0;              // at the draught: V^2 alone
        const double e4 = std::fabs(force(5.0, 0.0)/(rho*M_PI*h0*V*V/(tb*tb)) - 1.0);
        check(std::max({e, e1, e2, e3, e4}) < 1e-12 && fv - 70.0*dm < 0.0,
              fmt("flared section 0.4 m below its draught, slowed down at 3 m/s2: %.1f of %.1f N/m; ", fv - 2.1*dm, fv)
              + fmt("lifted out %.1f N/m; in the air less the database's added mass; within %.1e", -2.1*dm, std::max({e, e1, e2, e3, e4})));
    }
    // the water piled up beside a section, by its shape: a wedge that enters fast has the force of the similarity solution
    // (Zhao & Faltinsen 1993: 14.139 rho V^3 t at 30 degrees) until the water is at the chine, 2/pi of its height deep; one
    // that hardly moves has none piled up
    {
        slam_section q;
        q.zk = 0.0; q.dx = 1.0;
        const double t30 = std::tan(M_PI/6.0);
        for(int j = 0; j <= 80; ++j) {q.z.push_back(0.025*j); q.c.push_back(std::min(q.z.back()/t30, 1.0/t30));}     // chine 1 m above the keel
        model m;
        rigid_body b;
        m.add_body(b);
        hull_slam_settings hs;
        hs.rho = rho;
        hull_slam sl(m, 0, {q}, nullptr, hs, "sl");
        auto force = [&](double h, double V) {m.bodies[0].x(2) = -h; m.bodies[0].v(2) = -V; return sl.line_force(m, 0.0)[0];};
        double e = 0.0;
        for(double h : {0.2, 0.3, 0.4, 0.5}) e = std::max(e, std::fabs(force(h, 100.0)/(14.139*rho*1.0e4*h) - 1.0));
        const double c = 1.0/t30, weight = rho*9.81*2.0*c*(1.0 - 2.0/M_PI);      // the chine wet: 1 - 2/pi of water stays piled up on the side
        const double e1 = std::fabs(force(1.2, 100.0)/weight - 1.0), slow = force(0.4, 0.01)/(rho*9.81*0.4*0.4/t30);
        check(e < 0.02 && e1 < 0.02 && slow > 0.0 && slow < 1.0e-3,
              fmt("water piled up beside a wedge of 30 degrees: the similarity solution's force within %.4f, with the chine wet the weight of the water alone (%.4f); ", e, e1)
              + fmt("at 0.01 m/s %.1e of its buoyancy", slow));
    }
    // the water ahead of the front of a flat bottom that comes down with trim: 0.3 of the breadth along it (Savitsky 1964)
    {
        const int n = 60;
        const double S = 0.2, half = 1.0;
        std::vector<slam_section> sc;
        std::vector<double> uz;
        for(int k = 0; k < n; ++k)
        {
            slam_section q;
            q.dx = 0.1; q.x = (k + 0.5)*q.dx; q.zk = -0.01; uz.push_back(-(q.x - 3.0));      // turned: deeper forward, at the water line at 3 m
            q.z = {0.0, 0.002, 1.0, 2.0}; q.c = {0.0, half, half, half};
            sc.push_back(q);
        }
        model m;
        rigid_body b;
        m.add_body(b);
        const int c0 = m.add_coordinates(1, "q");
        hull_slam_settings hs;
        hs.rho = rho;
        hull_slam sl(m, 0, sc, nullptr, hs, "sl");
        sl.set_modes(m, {uz}, c0);
        m.cq(c0) = S;
        m.bodies[0].x(2) = 0.01;
        m.bodies[0].v(2) = -50.0;
        const std::vector<double> f = sl.line_force(m, 0.0);
        int first = 0;
        while(first < n && f[first] <= 0.0) ++first;
        const double ahead = 3.0 - (sc[first].x - 0.5*sc[first].dx);
        m.bodies[0].v(2) = -0.1;
        const std::vector<double> g = sl.line_force(m, 0.0);
        int slow = 0;
        while(slow < n && g[slow] <= 0.0) ++slow;
        check(std::fabs(ahead - 0.6) < 0.16 && sc[slow].x > 2.8,
              fmt("a trimmed flat bottom, breadth 2 m: the water %.2f m ahead of the still water's line (Savitsky 0.60 m)", ahead));
    }
    // the water along the hull: the added mass of rectangular plates and of a cylinder whose cross motion varies as cos kx,
    // as in theory; a load up on every section stays one; two hulls' lengths apart do not feel each other; one section 2D
    {
        const int n = 400;
        auto run = [&](double L, double kc, bool gap)
        {
            std::vector<slam_section> sc;
            std::vector<double> uz;
            for(int k = 0; k < n; ++k)
            {
                slam_section q;
                q.dx = L/n; q.x = -0.5*L + (k + 0.5)*q.dx + (gap && k >= n/2 ? 5.0 : 0.0); q.zk = 0.5;     // half breadth 1, above the water at rest
                q.z = {0.0, 0.5, 2.0}; q.c = {0.0, 1.0, 1.0};
                sc.push_back(q);
                uz.push_back(kc > 0.0 ? std::cos(kc*q.x) : 1.0);
            }
            model m;
            rigid_body b;
            m.add_body(b);
            const int c0 = m.add_coordinates(1, "q");
            hull_slam_settings hs;
            hs.rho = rho;
            hull_slam sl(m, 0, sc, nullptr, hs, "sl");
            sl.set_modes(m, {uz}, c0);
            m.bodies[0].x(2) = -1.5;
            m.ca(c0) = -1.0;
            std::vector<double> f = sl.line_force(m, 0.0);
            for(double &q : f) q /= 0.7*rho*sc[0].added_mass(1.0);
            return f;
        };
        double ep = 0.0, pmin = 1.0;
        const double LB[3] = {1.0, 2.0, 3.0}, ref[3] = {0.579, 0.757, 0.830};
        for(int i = 0; i < 3; ++i)
        {
            const std::vector<double> f = run(2.0*LB[i], 0.0, false);
            double s = 0.0;
            for(double q : f) {s += q/n; pmin = std::min(pmin, q);}
            ep = std::max(ep, std::fabs(s - ref[i]));
        }
        double ew = 0.0;
        const double KC[3] = {0.5, 1.0, 1.5}, cyl[3] = {0.782, 0.588, 0.464};       // K1(a)/(a (K0(a) + K1(a)/a)), a = kc
        for(int i = 0; i < 3; ++i) ew = std::max(ew, std::fabs(run(16.0*M_PI/KC[i], KC[i], false)[n/2] - cyl[i]));
        const std::vector<double> f1 = run(4.0, 0.0, true), f2 = run(2.0, 0.0, false);
        const double eg = std::fabs(f1[0] - f1[n/2 - 1]) + std::fabs(f1[n/4] - f2[n/2]);
        check(ep < 0.03 && ew < 0.09 && pmin > 0.0 && eg < 2e-3,
              fmt("the water along the hull: rectangular plates (length/breadth 1, 2, 3) within %.3f of 0.58, 0.76, 0.83 of their strips, ", ep)
              + fmt("a motion cos kx within %.3f of the exact cylinder; hulls apart by themselves", ew));
    }
    // a wedge that planes with the trim tau at the speed U is one that falls at U sin(tau) cos(tau) on each slab of the
    // water it runs over (von Karman 1929), the ship or the frame moving
    {
        double e = 0.0, F = 0.0;
        const double Up = 6.0, tau = 0.05, hm = 0.25;
        for(int i=0; i<2; ++i)
        {
            model m;
            const auto sl = make(m, nullptr, 1.0, i == 0 ? Up : 0.0);
            m.bodies[0].R = Eigen::AngleAxisd(-tau, Vec3(0.0, 1.0, 0.0)).toRotationMatrix();       // bow up
            m.bodies[0].x(2) = T*std::cos(tau) - hm;
            if(i == 1) m.bodies[0].v(0) = Up;
            std::vector<double> h, V;
            const std::vector<double> q = sl->line_force(m, 0.0, &h, &V);
            const double V0 = Up*std::sin(tau)*std::cos(tau);
            for(size_t k=0; k<q.size(); ++k)
            {
                const double ref = rho*M_PI*h[k]*V0*V0/(tb*tb);
                e = std::max(e, std::fabs(V[k]/V0 - 1.0) + std::fabs(q[k]/ref - 1.0));
                if(i == 0) F += q[k]*sec[k].dx;
            }
        }
        check(e < 1e-9, fmt("a wedge planing at 6 m/s with 0.05 rad of trim: %.1f N, the drop at U sin(tau) cos(tau), within %.1e, the ship or the frame moving", F, e));
    }
    // waves at speed: V of the sections is the rate of h following the water along the hull; the entry force on the
    // sections entering only, the waves' acceleration at the draught that the section has; a mode: Q = sum f dx u_z
    {
        auto w = std::make_shared<wave_field>(-1.0, grav);
        w->add_regular(0.4, 2.5, M_PI, 0.0);
        model m;
        rigid_body b;
        m.add_body(b);
        const int c0 = m.add_coordinates(1, "q");
        hull_slam_settings hs;
        hs.rho = rho; hs.speed = 3.0; hs.exchange = false; hs.pileup = 1.0;      // the sections as strips
        hull_slam sl(m, 0, sec, w, hs, "sl");
        std::vector<double> uz;
        for(const slam_section &q : sec) uz.push_back(q.x*q.x/9.0);
        sl.set_modes(m, {uz}, c0);
        m.bodies[0].x(2) = 0.35;
        const double t = 0.7, d = 1.0e-4;
        std::vector<double> h, V, A, hp, hm;
        const std::vector<double> q = sl.line_force(m, t, &h, &V, &A);
        sl.line_force(m, t + d, &hp);
        sl.line_force(m, t - d, &hm);
        double ev = 0.0, ea = 0.0, am = 0.0, Q = 0.0, ef = 0.0;
        int nin = 0;
        for(size_t k = 0; k < sec.size(); ++k)
        {
            const size_t a = k > 0 ? k - 1 : k, e = k + 1 < sec.size() ? k + 1 : k;
            const double xw = sec[k].x + 3.0*t;
            Vec3 u, du, du0;
            double pr;
            w->kinematics(Vec3(xw, 0.0, 0.0), t, u, du, pr);
            ev = std::max(ev, std::fabs(V[k] - (hp[k] - hm[k])/(2.0*d) - (u(0) - 3.0)*(h[e] - h[a])/(sec[e].x - sec[a].x)));
            ea = std::max(ea, std::fabs(A[k] - (hp[k] - 2.0*h[k] + hm[k])/(d*d)));
            am = std::max(am, std::fabs(A[k]));
            const bool in = V[k] > 0.0 && h[k] > 0.0 && h[k] < T;
            if(in) ++nin;
            // the added mass between the heights of the section (levels of 0.05 m) linear
            const int j = (int)(h[k]/sec[k].z[1]);
            const double mk = h[k] <= 0.0 ? 0.0 : h[k] >= T ? sec[k].added_mass(T)
                            : sec[k].added_mass(sec[k].z[j]) + (sec[k].added_mass(sec[k].z[j+1]) - sec[k].added_mass(sec[k].z[j]))*(h[k]/sec[k].z[1] - j);
            const double hd = -sec[k].zk, m0 = sec[k].added_mass(hd);
            // the mean draught, the area over the breadth, from the levels as well (the wedge's: h/2 at a level)
            auto draught = [&](double z)
            {
                if(z <= 0.0) return 0.0;
                if(z >= T) return 0.5*T;
                const double dz = sec[k].z[1], j = std::floor(z/dz);
                return 0.5*dz*(j*j + (2.0*j + 1.0)*(z/dz - j))*dz/z;
            };
            w->kinematics(Vec3(xw, 0.0, -draught(h[k])), t, u, du, pr);
            w->kinematics(Vec3(xw, 0.0, -0.5*hd), t, u, du0, pr);
            ef = std::max(ef, std::fabs(q[k] - ((in ? rho*M_PI*h[k]*V[k]*V[k]/(tb*tb) : 0.0) + (h[k] < hd ? 1.0 : 0.7)*rho*(mk - m0)*A[k]
                                                + rho*m0*(du(2) - du0(2)))));
            Q += q[k]*sec[k].dx*uz[k];
        }
        VecX f = VecX::Zero(m.ndof());
        sl.eval(m, t, f);
        // the deflection of the mode lowers the sections: h grows by q u_z
        m.cq(c0) = -0.05;
        std::vector<double> h2;
        sl.line_force(m, t, &h2);
        check(ev < 1e-5 && ea < 2e-3*am && nin > 0 && nin < 12 && ef < 1e-9*std::fabs(Q) && std::fabs(f(m.coord_dof(c0))/Q - 1.0) < 1e-12
              && std::fabs(h2[0] - h[0] - 0.05*uz[0]) < 1e-12,
              fmt("head waves at 3 m/s: V = Dh/Dt following the water within %.1e m/s, ", ev) + fmt("d2h/dt2 within %.1e of %.1f m/s2; ", ea, am)
              + fmt("%.0f of 12 sections entering, the wedge's force and the added mass' on them; the mode's force %.1f N = sum f dx u_z", (double)nin, Q));
    }
    // the keywords: the prism from an STL file, a bending mode on a modal structure
    {
        std::ofstream f("slam_test.stl");
        f<<"solid prism\n";
        for(const auto &q : tri)
        {
            const Vec3 n = (q[1] - q[0]).cross(q[2] - q[0]).normalized();
            f<<"facet normal "<<n(0)<<" "<<n(1)<<" "<<n(2)<<"\nouter loop\n";
            for(const Vec3 &v : q) f<<"vertex "<<v(0)<<" "<<v(1)<<" "<<v(2)<<"\n";
            f<<"endloop\nendfacet\n";
        }
        f<<"endsolid prism\n";
        f.close();
        const std::string head = "rho 1025\ngravity 0 0 -9.81\ntime dt 0.01 end 1\nwaves regular H 0.4 T 2.5 direction 180\nbody s mass 3000 inertia 1 1 1 cog 0 0 0\n"
                                 "modal hull beam 3000 1e6 6 modes 1 moment mid 0 1e6\n";
        coral_case c;
        c.read_string(head + "hull_slam sl body s mesh slam_test.stl speed 3 stations 12 levels 20 wagner mode bending 1 -3 3 modal hull\n"
                             "fk f body s mesh slam_test.stl speed 3 mode bending 1 -3 3 modal hull\n", ".");
        const hull_slam *sl = nullptr;
        const fk_load *ff = nullptr;
        for(const auto &l : c.m.load_list)
        {
            if(l->name()=="sl") sl = dynamic_cast<const hull_slam*>(l.get());
            if(l->name()=="f") ff = dynamic_cast<const fk_load*>(l.get());
        }
        std::vector<std::string> ch;
        if(sl) sl->channel_names(ch);
        for(const auto &l : c.m.load_list) if(l->name()=="hull") l->channel_names(ch);
        int nref = 0;
        try {coral_case cb; cb.read_string(head + "hull_slam sl body s mesh slam_test.stl mode bending 1 -3 3\n", ".");}
        catch(const std::exception&) {++nref;}
        try {coral_case cb; cb.read_string(head + "fk f body s mesh slam_test.stl mode bending 1 -3 3 mode bending 2 -3 3 modal hull\n", ".");}
        catch(const std::exception&) {++nref;}
        std::remove("slam_test.stl");
        check(sl && ff && sl->sec().size() == 12 && ff->nmode() == 1 && nref == 2
              && std::find(ch.begin(), ch.end(), "sl_Q1") != ch.end() && std::find(ch.begin(), ch.end(), "hull_mid") != ch.end(),
              "keywords hull_slam and fk with a bending mode on a modal structure (moment of a beam's modes); modes without modal and a wrong number refused");
    }
    // headings of the panel solver in any order: the database holds them ascending; a file with them out of order refused
    {
        const std::string head = "rho 1000\ngravity 0 0 -9.81\ntime dt 0.01 end 1\nbody buoy mass 2094.4 inertia 1 1 1 cog 0 0 0\n"
                                 "hydro bem panel sphere 1.0 12 4 bodies buoy frequencies 1.0 2.0 2 ";
        const std::string fa = "hslam_a.db", fb = "hslam_b.db", fc = "hslam_c.db";
        coral_case ca, cb;
        ca.read_string(head + "headings 0 40 90 save " + fa + "\n", ".");
        cb.read_string(head + "headings 90 0 40 save " + fb + "\n", ".");
        hydro_db a, b;
        a.read(fa); b.read(fb);
        const double hd = 25.0*M_PI/180.0, e = (a.excitation(1.3, hd) - b.excitation(1.3, hd)).norm()/a.excitation(1.3, hd).norm();
        int nref = 0;
        try {coral_case cc; cc.read_string(head + "headings 0 40 40\n", ".");}
        catch(const std::exception&) {++nref;}
        std::ifstream in(fa);
        std::stringstream s;
        s<<in.rdbuf();
        std::string txt = s.str();
        const size_t p = txt.find("\n", txt.find("headings 3")) + 1;
        txt.replace(p, txt.find("\n", p) - p, "90 0 40");
        {std::ofstream out(fc); out<<txt;}
        try {hydro_db x; x.read(fc);}
        catch(const std::exception &x) {if(std::string(x.what()).find("ascending") != std::string::npos) ++nref;}
        for(const std::string &f : {fa, fb, fc}) std::remove(f.c_str());
        check(e < 1e-12 && b.beta.size() == 3 && b.beta[0] < b.beta[1] && b.beta[1] < b.beta[2] && nref == 2,
              fmt("headings 90 0 40 deg of the panel solver as 0 40 90, between them the same excitation (%.1e); a heading twice and a file out of order refused", e));
    }
}

// a hull that travels in waves by strip theory: the mean drag of the waves from the energy that she radiates, the terms of speed
static void test_hull_strips()
{
    std::cout<<"hull that travels in waves, strip theory (hull_strips)"<<std::endl;
    const double g = 9.81, a = 0.2, w = 1.4, k = w*w/g, d = 0.5, be = 2.2, B0 = 3.0e4;
    auto wf = std::make_shared<wave_field>(-1.0, g);
    wf->add_component(a, w, be, 0.3);
    // so that the frequency they are taken at shows
    const auto A3 = [&](double x) -> Vec6 {Vec6 c; c<<0.0, -2.0e3/x, 4.0e4/x, 5.0e3/x, 0.0, 0.0; return c;};
    const auto B3 = [&](double x) -> Vec6 {Vec6 c; c<<0.0, -1.5e3*x, B0*x, 4.0e3*x, 0.0, 0.0; return c;};
    std::vector<strip_section> sec;
    for(int i=0; i<20; ++i) sec.push_back({Vec3(-4.75 + 0.5*i, 0.0, -d), 1.0, 0.3});
    // mode 0: held at speed U; 1: U = 0; 2: goes up and down with the water; 3: held above the water; 4: held with a trim
    double F[5], we[5], N[5], ang = 0.0;
    const double U = 3.0;
    for(int j=0; j<5; ++j)
    {
        model m;
        rigid_body b;
        b.mass = 1.0e4; b.inertia = Vec3(1.0e4, 1.0e5, 1.0e5).asDiagonal();
        m.add_body(b);
        hull_strips dr(m, 0, sec, A3, B3, wf, true, false, 4.0, "wd");
        const double dt = 0.02, u = j == 1 ? 0.0 : U;
        rigid_body &q = m.bodies[0];
        if(j == 3) q.x(2) = 2.0;
        if(j == 4) q.R = exp_so3(Vec3(0.0, 0.1, 0.0));
        double s = 0.0;
        F[j] = N[j] = we[j] = 0.0;
        for(int i=0; i<=6000; ++i)
        {
            const double t = i*dt;
            q.x(0) = u*t; q.v = Vec3(u, 0.0, 0.0);
            if(j == 2)
            {
                Vec3 uw, du; double p;
                wf->kinematics(Vec3(q.x(0), 0.0, -d), t, uw, du, p);
                q.v(2) = uw(2); q.x(2) = 0.0;
            }
            if(i == 0) dr.initialize(m, 0.0); else dr.commit(m, t, dt);
            if(i > 3000)
            {
                s += 1.0; F[j] += dr.force().norm(); N[j] += dr.moment(); we[j] += dr.encounter_frequency();
                if(j == 0) ang = std::atan2(dr.force().y(), dr.force().x());
            }
        }
        F[j] /= s; N[j] /= s; we[j] /= s;
    }
    const double w0 = w - k*U*std::cos(be), V2 = 0.5*a*a*w*w*std::exp(-2.0*k*d);
    check(std::fabs(we[0]/w0 - 1.0) < 2.0e-3 && std::fabs(we[1]/w - 1.0) < 2.0e-3, fmt("encounter frequency from the motion of the water %.4f rad/s (%.4f), at rest %.4f (%.1f)", we[0], w0, we[1], w));
    const double e0 = F[0]/(k/w0*B0*w0*V2) - 1.0, e1 = F[1]/(k/w*B0*w*V2) - 1.0;
    check(std::fabs(e0) < 0.01 && std::fabs(e1) < 0.01, fmt("held hull: k/w_e B33 <w^2>, error %.1e at 3 m/s, %.1e at rest", e0, e1));
    check(std::fabs(ang - be) < 1.0e-9 && std::fabs(N[0]) < 0.02*F[0]*5.0, fmt("in the direction of the waves (%.4f rad), yaw moment of a symmetric hull %.1e of F L/2", ang, N[0]/(5.0*F[0])));
    // a hull that goes with the water at her middle has only the difference over her length left
    double lo = 0.0;
    for(int i=0; i<20; ++i) lo += (1.0 - std::cos(k*std::cos(be)*(-4.75 + 0.5*i)))*2.0/20.0;
    check(std::fabs(F[2]/(F[0]*lo) - 1.0) < 0.05 && F[2] < 0.5*F[0], fmt("hull that goes up and down with the water at her middle: %.3f of the held hull's (%.3f)", F[2]/F[0], lo));
    check(F[3] == 0.0 || F[3] < 1.0e-9*F[0], "none above the water");
    check(std::fabs(F[4]/F[0] - 1.0) < 0.1, fmt("a steady trim of 0.1 rad at 3 m/s: %.3f of the drag without (its mean velocity does not count)", F[4]/F[0]));
    // with the waves: the smaller root, and at the maximum of w - k U its wave number
    model m;
    rigid_body b; b.mass = 1.0; b.inertia = Mat3::Identity();
    m.add_body(b);
    const hull_strips dr(m, 0, sec, A3, B3, wf, true, false, 4.0, "wd");
    const double k1 = dr.wave_number(w - k*2.0, 2.0), k2 = dr.wave_number(5.0, 2.0);
    check(std::fabs(k1/k - 1.0) < 1.0e-6 && std::fabs(k2 - g/16.0) < 1.0e-9, fmt("following waves: k %.5f (%.5f), beyond the largest encounter frequency %.4f", k1, k, k2));
    // the speed terms against strip theory written out: 0: heave and pitch without waves, 1: held in the waves
    for(int j=0; j<2; ++j)
    {
        auto wv = std::make_shared<wave_field>(-1.0, g);
        wv->add_component(j == 0 ? 1.0e-9 : a, w, be, 0.3);
        model n;
        n.add_body(b);
        rigid_body &q = n.bodies[0];
        hull_strips st(n, 0, sec, A3, B3, wv, false, true, 20.0, "st"), s2(n, 0, sec, A3, B3, wv, false, true, 20.0, "st");
        const double om = w0, dt = 0.01, Z = 0.1, T = 0.02;
        const Vec6 M = A3(om), B = B3(om), M0 = A3(w), Bw = B3(w);
        const double M2 = M(2), B2 = B(2);
        const auto water = [&](double t, double x) {Vec3 u, du; double pr; wv->kinematics(Vec3(U*t + x, 0.0, -d), t, u, du, pr); return u(2);};
        const auto fixed = [&](double t, double x) {Vec3 u, du; double pr; wv->kinematics(Vec3(U*t + x, 0.0, -d), t, u, du, pr); return du(2);};
        double e[4] = {0.0, 0.0, 0.0, 0.0}, r[4] = {0.0, 0.0, 0.0, 0.0}, hor = 0.0, start = 0.0, sm = 0.0, back = 1.0;
        for(int i=0; i<=36000; ++i)
        {
            const double t = i*dt, th = j == 0 ? T*std::sin(om*t) : 0.0, dth = j == 0 ? T*om*std::cos(om*t) : 0.0;
            const double z = j == 0 ? Z*std::cos(om*t) : 0.0, dz = j == 0 ? -Z*om*std::sin(om*t) : 0.0;
            q.x = Vec3(U*t, 0.0, z); q.v = Vec3(U, 0.0, dz);
            q.R = exp_so3(Vec3(0.0, th, 0.0)); q.w = Vec3(0.0, dth, 0.0);
            if(i == 0) st.initialize(n, 0.0); else st.commit(n, t, dt);
            VecX f = VecX::Zero(6);
            st.eval(n, t, f);
            if(t < 20.0) start = std::max(start, f.norm());
            if(t < 320.0) continue;
            Vec6 S = Vec6::Zero();
            if(j == 0)
            {
                S = -(M*U*dth + B*U*th);
                S(4) = U*(M2*(dz + U*th) + B2*(z - U*T/om*std::cos(om*t)));
            }
            else
            {
                double mv = 0.0, v = 0.0;
                for(const strip_section &x : sec)
                {
                    const double h = 1.0e-4, W = water(t, x.p.x())/20.0, D = (water(t + h, x.p.x()) - water(t - h, x.p.x()))/(2.0*h)/20.0, P = fixed(t, x.p.x())/20.0;
                    S += M*D + B*W - M0*P - Bw*W;
                    mv -= x.p.x()*(M2*D + B2*W - M0(2)*P - Bw(2)*W);
                    v -= W;
                    // int V dt of a wave: -w at a quarter period before, over the frequency of encounter
                    mv += U*B2*(-water(t - 0.5*M_PI/om, x.p.x())/om)/20.0;
                }
                S(4) = mv + U*M2*v;
            }
            const double c[4] = {S(1), S(2), S(3), S(4)}, o[4] = {f(1), f(2), f(3), f(4)};
            for(int l=0; l<4; ++l) {e[l] += (o[l] - c[l])*(o[l] - c[l]); r[l] += c[l]*c[l];}
            hor += std::fabs(f(0)); sm += std::fabs(f(2));
            if(i == 36000)
            {
                std::vector<double> state;
                st.save_state(state);
                size_t at = 0;
                VecX f2 = VecX::Zero(6);
                const bool ok = s2.load_state(state, at);
                s2.eval(n, t, f2);
                back = ok && at == state.size() ? (f2 - f).norm()/f.norm() : 1.0;
            }
        }
        for(int l=0; l<4; ++l) e[l] = std::sqrt(e[l]/r[l]);
        check(std::max({e[0], e[1], e[2], e[3]}) < 0.05, fmt(j == 0 ? "heave and pitch at 3 m/s: sway %.3f heave %.3f roll %.3f pitch %.3f off strip theory" :
              "held at 3 m/s in the waves: sway %.3f heave %.3f roll %.3f pitch %.3f off strip theory", e[0], e[1], e[2], e[3]));
        check(hor < 1.0e-9*sm && start < 1.0e-12*sm && back < 1.0e-12, "   no force along the course, none before the means have settled, the same after a restart");
    }
}

// the Froude-Krylov and hydrostatic loads on a flexible hull (fk_load::set_modes): the derivative of the generalized forces
// at rest against the hydrostatic restoring of the modes (flex_restoring), the still-water load taken off, linear_fk
// the diffracted and radiated waves in fk's wetted surface (set_waterline): the table from a file, and the force they
// add on a fixed box, rho g B (eta_inc zeta_d + zeta_d^2/2) at each end
static void test_fk_waterline()
{
    std::cout<<"fk with the waterline's diffracted and radiated waves"<<std::endl;
    const double L = 4.0, B = 2.0, T = 1.0, g = 9.81, a = 0.1, w = 3.0;
    const std::string file = "coral_fk_waterline_test.dat";
    {
        std::ofstream f(file);
        f<<"# CORAL relative wave elevation\n# heading 0 deg\n# x y |zeta| arg |zeta_inc| arg length weight |n_h|\n";
        for(int b = 0; b < 2; ++b)
        {
            f<<"# Fr 0 lambda/L 1 w0 "<<(b ? 4.0 : 2.0)<<" we "<<(b ? 4.0 : 2.0)<<"\n";
            for(int s = 1; s >= -1; s -= 2)
            {
                for(double x = -2.0; x < 2.01; x += 0.5) f<<x<<" "<<s*1.0<<" "<<(b ? 1.8 : 1.4)<<" 0 1 0 0.5 0 1\n";
                f<<"-1.9 "<<s*0.5<<" 50 90 1 0 0.5 0 0.2\n";       // under a flat counter: no disturbance
            }
            f<<"\n";
        }
    }
    const fk_waterline W = fk_load::read_waterline(file, 41);
    std::remove(file.c_str());
    double er = std::fabs(W.heading) + std::fabs(W.x0 + 2.0) + std::fabs(W.dx - 0.1);
    for(int b = 0; b < 2; ++b)
        for(int s = 0; s < 2; ++s)
            for(int i = 0; i < 41; ++i)
            {
                // station 1 (x -1.9) has the counter's edge alone: 0, and the stations to the next edge at -1.5 between
                const double d = b ? 0.8 : 0.4;
                er = std::max(er, std::abs(W.D[b][s][i] - (i >= 1 && i < 5 ? d*(i - 1)/4.0 : d)));
            }
    check(W.D.size() == 2 && W.D[0][0].size() == 41 && er < 1e-12,
          fmt("fk waterline: the table of a file on 41 stations (zeta - zeta_inc, none under the counter) within %.1e", er));
    auto wf = std::make_shared<wave_field>(-1.0, g);
    wf->add_component(a, w, 0.0, 0.0);
    fk_settings fs;
    fs.rho = rho; fs.g = g; fs.linear_fk = true;
    int nb = 32;
    auto make = [&](model &m, std::shared_ptr<const wave_field> wv, const fk_settings &s)
    {
        rigid_body b;
        b.mass = rho*L*B*T;
        b.inertia = Vec3(b.mass*0.6*0.6, b.mass*1.2*1.2, b.mass*1.2*1.2).asDiagonal();
        m.add_body(b);
        return std::make_unique<fk_load>(m, 0, box_triangles(L, B, -T, T, nb), wv, s, "fk");
    };
    model m0, m1;
    auto f0 = make(m0, wf, fs), f1 = make(m1, wf, fs);
    f1->set_waterline(W, wf);
    const double t = 0.1, k = w*w/g, d = 0.6*a*std::cos(w*t);
    const double am = a*std::cos(w*t + k*0.5*L), ap = a*std::cos(w*t - k*0.5*L);
    const Vec6 dF = f1->total(m1, t) - f0->total(m0, t);
    const double Fx = rho*g*B*d*(am - ap), ex = std::fabs(dF(0) - Fx)/std::fabs(Fx);
    const double eo = (std::fabs(dF(1)) + std::fabs(dF(2)))/std::fabs(Fx) + (std::fabs(dF(3)) + std::fabs(dF(5)))/std::fabs(Fx*L);
    const double ez = std::fabs(f1->waterline_elevation(0.3, -0.5, t) - d);
    // (the strip is exact; the difference is the incident pressure below it, an exponential on triangles cut at
    // another height: second order in their size)
    nb = 8;
    model m2, m3;
    auto f2 = make(m2, wf, fs), f3 = make(m3, wf, fs);
    f3->set_waterline(W, wf);
    const double ex8 = std::fabs((f3->total(m3, t) - f2->total(m2, t))(0) - Fx)/std::fabs(Fx);
    nb = 32;
    check(ex < 2e-3 && ex8 > 8.0*ex && ex8 < 32.0*ex && eo < 1e-10 && ez < 1e-14,
          fmt("fk waterline, fixed box: the added force rho g B zeta_d (eta_inc at the stern - at the bow) = %.3f N within %.1e (8 triangles a side: %.1e), no other force (%.1e)", Fx, ex, ex8, eo)
          + fmt("; zeta_d between the frequencies %.4f m", d));
    // heaved by 0.05 m: the strip moves with the hull, the force along x the same; the bottom's pressure too, no lift
    m1.bodies[0].x(2) = 0.05; m0.bodies[0].x(2) = 0.05;
    const Vec6 dH = f1->total(m1, t) - f0->total(m0, t);
    check(std::fabs(dH(0) - Fx) < 2e-3*std::fabs(Fx) && std::fabs(dH(2)) < 1e-10*std::fabs(Fx),
          fmt("fk waterline, the box heaved 0.05 m: the same force (%.1e), no lift (%.1e)", std::fabs(dH(0) - Fx)/std::fabs(Fx), std::fabs(dH(2)/Fx)));
    // the wrong heading, the wrong speed, without linear_fk
    int thrown = 0;
    {
        auto wb = std::make_shared<wave_field>(-1.0, g);
        wb->add_component(a, w, M_PI, 0.0);
        model m;
        auto f = make(m, wb, fs);
        try {f->set_waterline(W, wb);} catch(const std::exception &) {++thrown;}
    }
    {
        fk_settings s2 = fs; s2.speed = 1.0;
        model m;
        auto f = make(m, wf, s2);
        try {f->set_waterline(W, wf);} catch(const std::exception &) {++thrown;}
    }
    {
        fk_settings s2 = fs; s2.linear_fk = false;
        model m;
        auto f = make(m, wf, s2);
        try {f->set_waterline(W, wf);} catch(const std::exception &) {++thrown;}
    }
    check(thrown == 3, "fk waterline: another heading, another speed and no linear_fk fail");
}

static void test_fk_modes()
{
    std::cout<<"fk on generalized modes"<<std::endl;
    const double L = 8.0, B = 1.0, T = 0.5, g = 9.81;
    fk_settings fs;
    fs.rho = rho; fs.g = g;
    const std::vector<flex_mode> fm = {flex_mode::bending(1, -0.5*L, 0.5*L), flex_mode::bending(2, -0.5*L, 0.5*L)};
    const auto tri = box_triangles(L, B, -T, T, 80);
    std::vector<std::vector<std::array<Vec3,3>>> mu(2, std::vector<std::array<Vec3,3>>(tri.size()));
    for(int q = 0; q < 2; ++q)
        for(size_t k = 0; k < tri.size(); ++k)
            for(int v = 0; v < 3; ++v) {Mat3 G; fm[q].displacement(tri[k][v], mu[q][k][v], G);}
    auto build = [&](model &m, std::shared_ptr<const wave_kinematics> w, const fk_settings &s)
    {
        rigid_body b;
        b.mass = rho*L*B*T;
        b.inertia = Vec3(b.mass, b.mass, b.mass).asDiagonal();
        m.add_body(b);
        const int c0 = m.add_coordinates(2, "q");
        auto fk = std::make_unique<fk_load>(m, 0, tri, w, s, "fk");
        fk->set_modes(m, mu, c0);
        return fk;
    };
    panel_mesh pm;
    pm.append(panel_mesh::box(L, B, T, 160, 10, 5), 0);
    const MatX C = flex_restoring(pm, 0, Vec3::Zero(), {&fm[0], &fm[1]}, rho*g);
    {
        model m;
        const auto fk = build(m, nullptr, fs);
        const VecX Q0 = fk->mode_force(m, 0.0);
        const double d = 1.0e-4;
        // the modes' forces and the body's against each coordinate and against heave and pitch (central differences)
        auto at = [&](int what, double v)
        {
            m.cq.setZero(); m.bodies[0].x.setZero(); m.bodies[0].R.setIdentity();
            if(what < 2) m.cq(what) = v;
            else if(what == 2) m.bodies[0].x(2) = v;
            else m.bodies[0].R = exp_so3(Vec3(0.0, v, 0.0));
            VecX F(8);
            F.head<6>() = fk->force(m, 0.0);
            F.tail<2>() = fk->mode_force(m, 0.0);
            return F;
        };
        const int row[4] = {6, 7, 2, 4};       // the rows of F and of C for the two modes, heave, pitch
        double e = 0.0, cmax = 0.0;
        MatX K(4, 4);
        for(int a = 0; a < 4; ++a)
        {
            const VecX dF = (at(a, d) - at(a, -d))/(2.0*d);
            for(int b = 0; b < 4; ++b) K(b, a) = -dF(row[b]);
        }
        for(int a = 0; a < 4; ++a)
            for(int b = 0; b < 4; ++b)
            {
                if(a >= 2 && b >= 2) continue;      // the rigid pairs: test_fk_load
                e = std::max(e, std::fabs(K(b, a) - C(row[b], row[a])));
                cmax = std::max(cmax, std::fabs(C(row[b], row[a])));
            }
        at(0, 0.0);
        // (the shapes linear over the triangles: second order, 5.8e-3 with 40 triangles along the length, 1.9e-3 with 80)
        check(Q0.norm() < 1e-9*cmax && e < 3e-3*cmax && K(0,0) > 0.0 && std::fabs(K(3,1)) > 0.05*cmax,
              fmt("fk, modes of a box at rest: still-water force taken off (%.1e); -dQ/dq against flex_restoring within %.1e of C77 %.1f "
                  "(two modes, with heave and pitch; pitch - three-node mode %.1f)", Q0.norm()/cmax, e/cmax, C(6,6), K(3,1))
              + fmt(", C %.1f %.1f", C(4,7), C(7,4)));
    }
    // the stiffness of the still-water loads (set_mode_stiffness, the keyword mode_weight): -dQ/dq is then flex_restoring +
    // flex_geometric, the restoring of the database with mode_weight
    {
        const double mass = rho*L*B*T, zg = 0.1, d = 1.0e-4;
        const MatX Cg = flex_geometric(pm, 0, {&fm[0], &fm[1]}, rho*g, g, mass, zg);
        model m;
        auto fk = build(m, nullptr, fs);
        fk->set_mode_stiffness(Cg);
        MatX K(2, 2);
        for(int a = 0; a < 2; ++a)
        {
            m.cq.setZero(); m.cq(a) = d;
            const VecX Fp = fk->mode_force(m, 0.0);
            m.cq(a) = -d;
            K.col(a) = -(Fp - fk->mode_force(m, 0.0))/(2.0*d);
        }
        m.cq.setZero();
        const MatX Ct = C.bottomRightCorner(2, 2) + Cg;
        // the keyword: the same stiffness from the load's own triangles
        {
            std::ofstream f("fk_geo_test.stl");
            f<<std::setprecision(12)<<"solid box\n";
            for(const auto &q : tri)
            {
                f<<"facet normal 0 0 0\nouter loop\n";
                for(const Vec3 &v : q) f<<"vertex "<<v(0)<<" "<<v(1)<<" "<<v(2)<<"\n";
                f<<"endloop\nendfacet\n";
            }
            f<<"endsolid box\n";
        }
        coral_case c;
        c.read_string("rho 1025\ngravity 0 0 -9.81\ntime dt 0.1 end 0.1\nbody b mass 4100 inertia 1 1 1 cog 0 0 0\nmodal hull beam 4100 1e6 8 modes 2\n"
                      "fk f body b mesh fk_geo_test.stl mode bending 1 -4 4 mode bending 2 -4 4 modal hull mode_weight 4100 0.1\n", ".");
        double qk = 0.0, qd = 0.0;
        {
            model &mk = c.m;
            mk.cq.setZero(); mk.cq(0) = 1.0e-3;
            VecX f = VecX::Zero(mk.ndof());
            for(const auto &l : mk.load_list) if(dynamic_cast<const fk_load*>(l.get())) l->eval(mk, 0.0, f);
            qk = -f(mk.coord_dof(0))/1.0e-3;
            m.cq(0) = 1.0e-3;
            qd = -fk->mode_force(m, 0.0)(0)/1.0e-3;
            m.cq.setZero();
        }
        std::remove("fk_geo_test.stl");
        check((K - Ct).norm() < 3e-3*C(6,6) && Ct(0,0) < 0.8*C(6,6) && std::fabs(qk/qd - 1.0) < 5e-2,
              fmt("fk with the stiffness of the still-water loads: -dQ1/dq1 %.1f against flex_restoring + flex_geometric %.1f (without %.1f); "
                  "the keyword mode_weight %.1f", K(0,0), Ct(0,0), C(6,6), qk));
    }
    // waves: the modes' force with linear_fk is of second order in the wave amplitude; without, linear in it
    {
        auto run = [&](double a, bool lin)
        {
            auto w = std::make_shared<wave_field>(-1.0, g);
            w->add_regular(2.0*a, 2.0*M_PI/3.0, 0.0, 0.0);
            fk_settings s = fs;
            s.linear_fk = lin;
            model m;
            const auto fk = build(m, w, s);
            double q = 0.0;
            for(int i = 0; i < 12; ++i) q = std::max(q, std::fabs(fk->mode_force(m, i*2.0*M_PI/3.0/12.0)(0)));
            return q;
        };
        const double f1 = run(0.001, false), f2 = run(0.002, false), n1 = run(0.001, true), n2 = run(0.002, true);
        check(std::fabs(f2/f1 - 2.0) < 0.01 && n1 < 0.01*f1 && std::fabs(n2/n1 - 4.0) < 0.5,
              fmt("fk, modes in waves: force %.4g, %.4g at a 1, 2 mm (linear); with linear_fk %.3g, %.3g (second order)", f1, f2, n1, n2));
    }
}


// generalized modes of a database on a modal structure: heave of the body and one mode coupled through the added mass
// and the restoring; released in each eigenvector of the 2 x 2 system they swing with its frequency; the keywords
static void test_modal()
{
    std::cout<<"generalized modes of a database on a modal structure"<<std::endl;
    auto db = std::make_shared<hydro_db>();
    db->resize(1, 4, 1, 1);
    db->rho = rho; db->g = 9.81;
    db->w = {0.5, 1.0, 2.0, 4.0};
    db->beta = {0.0};
    db->body[0].name = "s";
    db->mode[0].name = "bend";
    const double a3 = 800.0, a37 = -150.0, a7 = 60.0, c3 = 4000.0, c37 = 300.0, c7 = 900.0, M = 1000.0, mq = 50.0, wq = 2.0*M_PI*1.5;
    MatX A = MatX::Zero(7, 7);
    A(2, 2) = a3; A(2, 6) = A(6, 2) = a37; A(6, 6) = a7;
    for(int k=0; k<4; ++k) db->A[k] = A;
    db->Ainf = A; db->has_ainf = true;
    db->C(2, 2) = c3; db->C(2, 6) = db->C(6, 2) = c37; db->C(6, 6) = c7;
    MatX Mm(2, 2), Kk(2, 2);
    Mm << M + a3, a37, a37, mq + a7;
    Kk << c3, c37, c37, mq*wq*wq + c7;
    const Eigen::GeneralizedSelfAdjointEigenSolver<MatX> es(Kk, Mm);
    double err = 0.0, per[2] = {0.0, 0.0}, pex[2] = {0.0, 0.0}, erat = 0.0;
    for(int e=0; e<2; ++e)
    {
        model m;
        m.gravity = Vec3::Zero();
        rigid_body b;
        b.name = "s";
        b.mass = M;
        b.inertia = Vec3(500.0, 500.0, 500.0).asDiagonal();
        m.add_body(b);
        const modal_structure &mo = static_cast<modal_structure&>(m.add_load(std::make_unique<modal_structure>(m, VecX::Constant(1, mq), VecX::Constant(1, wq), VecX::Zero(1), "fm")));
        hydro_settings hs;
        hs.buoyancy = false;
        hs.t_memory = 2.0; hs.dt_memory = 0.05;
        m.add_load(std::make_unique<hydro_load>(m, db, std::vector<int>{0}, nullptr, hs, "h", mo.coord0()));
        const Eigen::Vector2d v = es.eigenvectors().col(e)/es.eigenvectors().col(e).cwiseAbs().maxCoeff();
        m.bodies[0].x(2) = 0.01*v(0);
        m.cq(mo.coord0()) = 0.01*v(1);
        timeint_settings ts;
        ts.rho_inf = 1.0;
        timeint ti(ts);
        ti.initialize(m, 0.0);
        pex[e] = 2.0*M_PI/std::sqrt(es.eigenvalues()(e));
        const double h = pex[e]/400.0;
        // the larger of the two coordinates watched
        const bool wz = std::fabs(v(0)) >= std::fabs(v(1));
        double xp = wz ? m.bodies[0].x(2) : m.cq(mo.coord0());
        std::vector<double> zc;
        for(int i=0; i<2400; ++i)
        {
            ti.step(m, i*h, h);
            const double x = wz ? m.bodies[0].x(2) : m.cq(mo.coord0());
            if(xp*x < 0.0) zc.push_back(i*h + h*xp/(xp - x));
            xp = x;
        }
        per[e] = zc.size() > 2 ? 2.0*(zc.back() - zc.front())/(zc.size() - 1) : 0.0;
        err = std::max(err, std::fabs(per[e]/pex[e] - 1.0));
        // the ratio of the two stays that of the eigenvector (at the end, a multiple of the period)
        erat = std::max(erat, std::fabs(m.cq(mo.coord0())*v(0) - m.bodies[0].x(2)*v(1))/0.01);
    }
    check(err < 1.0e-3 && erat < 2.0e-2, fmt("heave and a mode coupled through A_inf and C: periods %.5f, %.5f s against %.5f, %.5f s of the eigenvalues", per[0], per[1], pex[0], pex[1]));
    // the keywords: modal before hydro, the damping and a sensor; the database's modes without a modal are refused
    {
        db->write("hydro_modal_test.db");
        const std::string head = "rho 1025\ngravity 0 0 0\ntime dt 0.01 end 1\nbody s mass 1000 inertia 500 500 500 cog 0 0 0\n";
        coral_case c;
        c.read_string(head + "modal fm mass 50 frequency 1.5 zeta 0.02 sensor tip 2.0\nhydro h file hydro_modal_test.db bodies s modal fm no_buoyancy\n", ".");
        const modal_structure *mo = nullptr;
        std::vector<std::string> ch;
        for(const auto &l : c.m.load_list)
        {
            if(auto q = dynamic_cast<const modal_structure*>(l.get())) mo = q;
            l->channel_names(ch);
        }
        auto has = [&ch](const std::string &n) {return std::find(ch.begin(), ch.end(), n) != ch.end();};
        int nref = 0;
        for(const char *bad : {"hydro h file hydro_modal_test.db bodies s no_buoyancy\n",
                               "modal fm mass 50 60 frequency 1.5 2.5\nhydro h file hydro_modal_test.db bodies s modal fm\n",
                               "modal fm beam 100 1e6\n"})
        {
            coral_case c2;
            try {c2.read_string(head + bad, ".");}
            catch(const std::exception&) {++nref;}
        }
        coral_case c3;
        c3.read_string(head + "modal fb beam 1000 2.0e6 10 modes 2 zeta 0.03\n", ".");
        const modal_structure *mb = nullptr;
        for(const auto &l : c3.m.load_list) if(auto q = dynamic_cast<const modal_structure*>(l.get())) mb = q;
        const double k1 = 250.0*std::pow(4.730040744862704/10.0, 4)*2.0e6*10.0/1000.0;
        check(mo && c.m.ncoord() == 1 && std::fabs(mo->damping()(0) - 2.0*0.02*50.0*wq) < 1e-9 && has("fm_q1") && has("fm_tip") && has("h_bend_exc")
              && nref == 3 && mb && mb->nmode() == 2 && std::fabs(mb->mass()(0) - 250.0) < 1e-12 && std::fabs(mb->stiffness()(0)/k1 - 1.0) < 1e-9
              && std::fabs(mb->damping()(0)/(2.0*0.03*std::sqrt(k1*250.0)) - 1.0) < 1e-9 && std::fabs(mb->damping()(1)/(2.0*0.03*250.0*std::sqrt(mb->stiffness()(1)/250.0)) - 1.0) < 1e-9,
              fmt("keywords modal (mass and frequency, uniform beam: k1 %.1f N/m) and hydro ... modal; %.0f wrong inputs refused", mb ? mb->stiffness()(0) : 0.0, nref));
        std::remove("hydro_modal_test.db");
    }
}

// the excitation at the displaced position (hydro ... displaced_excitation, HydroDyn's ExctnDisp 1): a body moved by dx
// along the waves feels them k dx later in phase, F(t) = F_0(t - k dx/w), across them the same; a body at rest the same
// as without; and a load replayed from a table (force ... file), linear in time and zero outside it
static void test_displaced_excitation()
{
    std::cout<<"excitation at the displaced position, a load from a table"<<std::endl;
    {
        std::ofstream f1("/tmp/coral_disp.1"), f3("/tmp/coral_disp.3"), fh("/tmp/coral_disp.hst");
        f1<<"  -1.0  1  1  0.9\n   0.0  1  1  0.5\n  -1.0  3  3  0.9\n   0.0  3  3  0.5\n";
        for(double P : {16.0, 8.0, 4.0})
        {
            f1<<P<<"  1  1  0.6  0.2\n"<<P<<"  3  3  0.6  0.2\n";
            for(double h : {0.0, 90.0})
            {
                f3<<P<<"  "<<h<<"  1  0.8  -30.0  "<<0.8*std::cos(-M_PI/6.0)<<"  "<<0.8*std::sin(-M_PI/6.0)<<"\n";
                f3<<P<<"  "<<h<<"  3  1.0  20.0  "<<std::cos(M_PI/9.0)<<"  "<<std::sin(M_PI/9.0)<<"\n";
            }
        }
        fh<<"  3  3  3.14\n";
        std::ofstream ft("/tmp/coral_force_table.txt");
        ft<<"# t Fx Fy Fz Mx My Mz\n0 0 0 0 0 0 0\n2 100 -50 20 1 2 3\n4 300 0 0 0 0 0\n";
    }
    auto make = [](coral_case &c, double dir, const std::string &opt)
    {
        c.read_string("rho 1025\ngravity 0 0 -9.81\ntime dt 0.05 end 1\nwaves depth 50\nwaves regular H 2 T 9 direction "
                      + std::to_string(dir) + "\nbody b mass 1e6 inertia 1e8 1e8 1e8 cog 0 0 0\n"
                      "hydro h wamit /tmp/coral_disp ulen 10 bodies b memory 20 0.05" + opt + "\n"
                      "force f body b point 0 0 0 file /tmp/coral_force_table.txt scale 2\n", ".");
    };
    auto hl = [](const coral_case &c) {const hydro_load *h = nullptr;
        for(const auto &l : c.m.load_list) if(auto p = dynamic_cast<const hydro_load*>(l.get())) h = p; return h;};
    coral_case a, d, dy;
    make(a, 0.0, "");
    make(d, 0.0, " displaced_excitation");
    make(dy, 90.0, " displaced_excitation");
    const double w = 2.0*M_PI/9.0, k = wave_field::wavenumber(w, 50.0, 9.81), dx = 30.0;
    double e_rest = 0.0, e_along = 0.0, e_across = 0.0, Fmax = 0.0;
    for(int i=0; i<20; ++i)
    {
        const double t = 3.0 + 0.45*i;
        e_rest = std::max(e_rest, (hl(d)->excitation_force(d.m, t) - hl(a)->excitation_force(t)).norm());
        Fmax = std::max(Fmax, hl(a)->excitation_force(t).norm());
    }
    d.m.bodies[0].x += Vec3(dx, 0.0, 0.0);
    coral_case dy2;                // across the waves, without: the reference
    make(dy2, 90.0, "");
    dy.m.bodies[0].x += Vec3(dx, 0.0, 0.0);
    for(int i=0; i<20; ++i)
    {
        const double t = 3.0 + 0.45*i;
        e_along = std::max(e_along, (hl(d)->excitation_force(d.m, t) - hl(a)->excitation_force(t - k*dx/w)).norm());
        e_across = std::max(e_across, (hl(dy)->excitation_force(dy.m, t) - hl(dy2)->excitation_force(t)).norm());
    }
    check(Fmax > 0.0 && e_rest < 1e-9*Fmax && e_along < 1e-9*Fmax && e_across < 1e-9*Fmax,
          fmt("displaced 30 m along the waves: k dx/w = %.2f s later (%.1e); across them (%.1e), at rest (%.1e) the same",
              k*dx/w, e_along/Fmax, e_across/Fmax, e_rest/Fmax));
    const point_force *pf = nullptr;
    for(const auto &l : a.m.load_list) if(auto p = dynamic_cast<const point_force*>(l.get())) pf = p;
    Vec3 F1, M1, F3, M3, F5, M5;
    pf->table_at(1.0, F1, M1);
    pf->table_at(3.0, F3, M3);
    pf->table_at(5.0, F5, M5);
    check((F1 - Vec3(100, -50, 20)).norm() < 1e-12 && (M1 - Vec3(1, 2, 3)).norm() < 1e-12 && (F3 - Vec3(400, -50, 20)).norm() < 1e-12
          && F5.norm() + M5.norm() == 0.0, "force ... file: linear in time, the scale, zero outside the table");
}

int main()
{
    test_waves();
    test_return_flow();
    test_retardation();
    test_db_files();
    test_db_phase();
    test_qtf_drift();
    test_displaced_excitation();
    test_fluid_excitation();
    test_fluid_excitation_line();
    test_fluid_excitation_speed();
    test_fluid_drift();
    test_buoyancy_cob();
    test_restoring_heading();
    test_float_point();
    test_recent_source();
    test_rao(false);
    test_rao(true);
    test_decay();
    test_pitch_stiffness();
    test_two_bodies();
    test_morison();
    test_drag();
    test_roll_damping();
    test_fk_load();
    test_fk_waterline();
    test_hull_strips();
    test_fk_modes();
    test_hull_slam();
    test_modal();
    std::cout<<(nfail ? "FAILED: " : "all passed")<<(nfail ? std::to_string(nfail) : "")<<std::endl;
    return nfail ? 1 : 0;
}
