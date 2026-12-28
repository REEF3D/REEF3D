// Unit tests of what runs on and beside a fish farm (REEF3D::CORAL):
//   the towed law of the screen force, the block LU, waves at many points at once, threads; the blockage of the current in waves
//   wind on pipes, handrails, jump and bird nets; stresses of the pipes; a ship alongside; hauling and crowding; feeding;
//   a vehicle; inputs set during a run, state of a run saved and set back, the estimation from measurements, the FMU archive
//
// g++ -O2 -std=c++20 -DEIGEN_MPL2_ONLY -I ThirdParty/eigen-5.0.0 -I src Regression/unit/coral_operations_test.cpp <coral objects> -ldl
// Architect: Hans Bihs

#include"coral/aqua/coral_feeder.h"
#include"coral/aqua/coral_float_pipe.h"
#include"coral/aqua/coral_net.h"
#include"coral/aqua/coral_net_shield.h"
#include"coral/aqua/coral_pen_ship.h"
#include"coral/aqua/coral_rov.h"
#include"coral/aqua/coral_screen.h"
#include"coral/core/coral_block_lu.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_parallel.h"
#include"coral/core/coral_rotation.h"
#include"coral/core/coral_timeint.h"
#include"coral/hydro/coral_waves.h"
#include"coral/io/coral_input.h"
#include"coral/io/coral_live.h"
#include"coral/io/coral_output.h"
#include"coral/io/coral_runner.h"
#include"coral/structure/coral_pipe_check.h"
#include<algorithm>
#include<cmath>
#include<cstdio>
#include<fstream>
#include<iostream>
#include<random>
#include<sstream>
#include<string>
#include<sys/stat.h>

using namespace coral;

static int nfail = 0;
static void check(bool ok, const std::string &what)
{
    std::printf("  %s  %s\n", ok ? "PASS" : "FAIL", what.c_str());
    if(!ok) ++nfail;
}
static std::string str(const char *f, double a, double b=0.0, double c=0.0, double d=0.0)
{
    char s[300];
    std::snprintf(s, sizeof(s), f, a, b, c, d);
    return s;
}
static std::ostringstream quiet;

static double channel(const coral_case &c, const std::string &name, double t)
{
    std::vector<std::string> n;
    std::vector<double> v;
    column_names(c.m, n);
    column_values(c.m, t, v);
    for(size_t i=0; i<n.size(); ++i) if(n[i]==name) return v[i];
    std::printf("no channel %s\n", name.c_str());
    ++nfail;
    return std::nan("");
}

// largest error of the analytic tangent of a load against central differences, over its largest entry; about a random state
static double tangent_error(model &m, const load &l, double t, const std::vector<int> &dofs, double hx=1.0e-6, int pipes=0)
{
    const int n = m.ndof();
    const model::config c = m.save_config();
    double worst = 0.0;
    for(int k=0; k<3; ++k)
    {
        std::vector<triplet> T;
        l.tangent(m, t, k==0, k==1, k==2, T);
        MatX A = MatX::Zero(n, n);
        for(const auto &x : T) A(x.row(), x.col()) += x.value();
        double big = 0.0, err = 0.0;
        for(int j : dofs)
        {
            // pipes: of the positions only the height (1), or none (2, posts): the tangent of a pipe leaves out how the length and
            // direction of its elements change
            if(k==0 && (pipes==2 || (pipes==1 && j%6 != 2))) continue;
            VecX f[2] = {VecX::Zero(n), VecX::Zero(n)};
            const double h = k==0 ? hx : 1.0e-6;
            for(int q=0; q<2; ++q)
            {
                const double d = q==0 ? h : -h;
                double *p = nullptr;
                if(k==0) {VecX dq = VecX::Zero(n); dq(j) = d; m.set_config(c, dq);}
                else if(j >= 6*m.nbody()) p = k==1 ? &m.cv(j - 6*m.nbody()) : &m.ca(j - 6*m.nbody());
                else {rigid_body &b = m.bodies[j/6]; p = j%6 < 3 ? (k==1 ? &b.v(j%6) : &b.vd(j%6)) : (k==1 ? &b.w(j%6-3) : &b.wd(j%6-3));}
                if(p) *p += d;
                l.eval(m, t, f[q]);
                if(p) *p -= d;
            }
            const VecX g = (f[0] - f[1])/(2.0*h);
            big = std::max(big, g.cwiseAbs().maxCoeff());
            err = std::max(err, (g - A.col(j)).cwiseAbs().maxCoeff());
        }
        VecX z = VecX::Zero(n);
        m.set_config(c, z);
        if(big > 0.0) worst = std::max(worst, err/big);
    }
    return worst;
}

static const load *load_of(const coral_case &c, const std::string &name)
{
    for(const auto &l : c.m.load_list) if(l->name()==name) return l.get();
    return nullptr;
}

static bool run(coral_case &c, double t0, double t1, double dt)
{
    timeint ti(c.run.ti);
    ti.initialize(c.m, t0);
    for(int i=0; i<(int)std::lround((t1 - t0)/dt); ++i) if(!ti.step(c.m, t0 + i*dt, dt)) return false;
    return true;
}

static void laws()
{
    std::printf("the towed law of the screen force\n");
    screen_props s;
    s.law = screen_law::towed;
    s.d = 0.0025;
    const double nu = 1.35e-6, rho = 1025.0;
    double err = 0.0;
    for(double Sn : {0.15, 0.25, 0.32})
        for(double U : {0.5, 1.0})
            for(double deg : {0.0, 30.0, 60.0})
            {
                s.Sn = Sn;
                const double c = std::cos(deg*M_PI/180.0), q = 1.0 - c*c, Re = std::clamp(s.d*U/nu, 100.0, 5500.0);
                const double C9 = 1.391*std::pow(Sn, -0.0933)*std::pow(Re/1000.0, -0.133), C0 = 0.172*std::pow(Sn, -0.407)*std::pow(Re, -0.031);
                const double cd = Sn*(C9*c + (C0 - 0.71*c)*q), cl = 0.55*std::pow(Sn, 1.2)*C9*std::sqrt(q)*c;
                const Vec3 n(c, std::sqrt(q), 0.0), F = screen_force(s, rho, nu, 2.0*n, 2.0, Vec3(U, 0.0, 0.0), false)/(rho*U*U);
                err = std::max({err, std::fabs(F(0) - cd), std::fabs(F(1) - cl)});
            }
    check(err < 0.02, str("drag and lift against the fitted formulas, largest difference %.1e", err));
    // Fore et al. (2020), face-on, 0.5 and 1 m/s: the panels were towed (validation 95)
    s.Sn = 0.45;
    const double hi = screen_force(s, rho, nu, Vec3::UnitX(), 1.0, Vec3::UnitX(), false)(0)/(0.5*rho);
    s.law = screen_law::kristiansen;
    const double kr = screen_force(s, rho, nu, Vec3::UnitX(), 1.0, Vec3::UnitX(), false)(0)/(0.5*rho);
    check(hi > 0.55 && hi < 0.75 && kr > 1.0, str("solidity 0.45: %.2f (measured 0.71), Kristiansen and Faltinsen's %.2f", hi, kr));
    std::mt19937 g(3);
    std::uniform_real_distribution<double> R(-1.0, 1.0);
    double te = 0.0;
    s.law = screen_law::towed;
    s.Sn = 0.27;
    for(int i=0; i<40; ++i)
    {
        const Vec3 a(R(g), R(g), R(g)), u(R(g), R(g), R(g));
        Mat3 Fu, Fa, Nu, Na;
        screen_force(s, rho, nu, a, a.norm(), u, false, Fu, Fa);
        for(int k=0; k<3; ++k)
        {
            const Vec3 h = 1.0e-6*Vec3::Unit(k);
            Nu.col(k) = (screen_force(s, rho, nu, a, a.norm(), u + h, false) - screen_force(s, rho, nu, a, a.norm(), u - h, false))/2.0e-6;
            Na.col(k) = (screen_force(s, rho, nu, a + h, a.norm(), u, false) - screen_force(s, rho, nu, a - h, a.norm(), u, false))/2.0e-6;
        }
        te = std::max({te, (Fu - Nu).norm()/Nu.norm(), (Fa - Na).norm()/Na.norm()});
    }
    check(te < 1.0e-4, str("its derivatives against differences: %.1e", te));
}

static void solver()
{
    std::printf("block LU, waves at many points, threads\n");
    std::mt19937 g(1);
    std::uniform_real_distribution<double> R(-1.0, 1.0);
    // a grid of nodes with their neighbours, twice (two pens), joined by a few
    const int nb = 220, N = 3*nb;
    std::vector<Eigen::Triplet<double>> T;
    MatX D = MatX::Zero(N, N);
    auto put = [&](int i, int j, double f)
    {
        for(int a=0; a<3; ++a) for(int b=0; b<3; ++b)
        {
            const double v = f*R(g) + (i==j && a==b ? 14.0 : 0.0);
            T.emplace_back(3*i + a, 3*j + b, v);
            D(3*i + a, 3*j + b) += v;
        }
    };
    for(int i=0; i<nb; ++i)
        for(int j : {i, i-1, i+1, i-10, i+10})
            if(j >= 0 && j < nb && !((i < 100) != (j < 100) && i%7)) put(i, j, 1.0);
    VecX b(N), x;
    for(int i=0; i<N; ++i) b(i) = R(g);
    block_lu lu;
    double e[3];
    for(int k=0; k<3; ++k)
    {
        set_threads(k + 1);
        const bool ok = lu.compute(N, T) && lu.solve(b, x);
        e[k] = ok ? (D*x - b).norm()/b.norm() : 1.0;
    }
    set_threads(1);
    check(std::max({e[0], e[1], e[2]}) < 1.0e-11 && e[0]==e[2], str("residual %.1e, the same on 1 and 3 threads", e[0]));

    coral_case c;
    c.msg_out = &quiet;
    c.read_string("gravity 0 0 -9.81\nwaves jonswap Hs 2 Tp 7 gamma 2 seed 4 direction 20\nwaves depth 40\nbody b mass 1 inertia 1 1 1\n");
    std::vector<Vec3> p, u(60), a(60);
    std::vector<double> pr(60), eta(60);
    for(int i=0; i<60; ++i) p.push_back(Vec3(30.0*R(g), 30.0*R(g), -19.0 + 20.0*R(g)));
    c.waves->sample(nullptr, 0, p.data(), 60, 12.3, u.data(), a.data(), pr.data(), eta.data());
    double w = 0.0;
    for(int i=0; i<60; ++i)
    {
        Vec3 v, d;
        double q;
        c.waves->kinematics(p[i], 12.3, v, d, q);
        w = std::max({w, (v - u[i]).norm(), (d - a[i]).norm(), std::fabs(q - pr[i])/9.81, std::fabs(eta[i] - c.waves->elevation(p[i](0), p[i](1), 12.3))});
    }
    check(w < 1.0e-10, str("waves of many points at once: %.1e", w));

    // the same farm on one and three threads
    double r[2];
    for(int k=0; k<2; ++k)
    {
        set_threads(k==0 ? 1 : 3);
        coral_case f;
        f.msg_out = &quiet;
        std::string s = "gravity 0 0 -9.81\nwaves regular H 1 T 5\nwaves depth 30\ncurrent 0.3 0 0\nnet_type t d 0.003 l 0.025 EA 1500 beta 0.01\n";
        for(int i=0; i<3; ++i)
        {
            const std::string q = std::to_string(i), x0 = std::to_string(30*i);
            s += "collar c" + q + " center " + x0 + " 0 0 R 8 n 12 pipe 0.315 0.0286\nnet n" + q + " type t circular " + x0 + " 0 R 8 top 0 depth 6 cone 2 2 n 12 3 attach c" + q
                 + "\nsinkers w" + q + " net n" + q + " n 6 mass 60 volume 0.01\nspring k" + q + " a c" + q + ".p5:1 " + std::to_string(30*i - 8) + " 0 0 b ground "
                 + std::to_string(30*i - 9) + " 0 0 k 3000\n";
        }
        f.read_string(s);
        const bool ok = run(f, 0.0, 2.0, 0.1);
        r[k] = ok ? channel(f, "n2_Ttop", 2.0) : -1.0;
    }
    set_threads(1);
    check(r[0] > 0.0 && r[0]==r[1], str("three pens in waves: %.10g N on one thread, %.10g on three", r[0], r[1]));
}

static const char *PEN = "gravity 0 0 -9.81\nrho 1025\nnet_type t d 0.003 l 0.025 EA 1500 beta 0.01\nnet_type bn d 0.0012 l 0.05 EA 500 beta 0.01 sag 0.02\n"
                         "collar c center 0 0 0 R 8 n 12 pipe 0.315 0.0286 brackets 6 bracket 0.2 0.02 handrail 1.0 0.11 0.01\n";

static std::vector<int> some(const coral_case &c, int n)
{
    std::mt19937 g(9);
    std::vector<int> v;
    for(int i=0; i<n; ++i) v.push_back((int)(g()%(unsigned)c.m.ndof()));
    return v;
}

static void shake(coral_case &c, double d, double v)
{
    std::mt19937 g(4);
    std::uniform_real_distribution<double> R(-1.0, 1.0);
    for(auto &b : c.m.bodies)
    {
        b.x += d*Vec3(R(g), R(g), R(g));
        b.v = v*Vec3(R(g), R(g), R(g));
        b.R = b.R*exp_so3(0.3*d*Vec3(R(g), R(g), R(g)));
    }
    for(int i=0; i<c.m.ncoord(); ++i) {c.m.cq(i) = 0.5*d*R(g); c.m.cv(i) = v*R(g);}
}

static void wind()
{
    std::printf("wind\n");
    coral_case c;
    c.msg_out = &quiet;
    c.read_string(std::string(PEN) + "wind steady U 20 z_ref 10\njump_net j type t collar c\nbird_net b type bn collar c R 2 height 2.5 n 2 segments 6\n");
    c.m.initialize(0.0);
    // the handrail: a ring of 6 sides in a uniform wind; its strips see U |sin| across them
    const double s = 2.0*8.0*std::sin(M_PI/6.0);
    double F = 0.0;
    for(int k=0; k<6; ++k)
    {
        const double a = (k + 0.5)*M_PI/3.0 + 0.5*M_PI, sn = std::fabs(std::sin(a));      // the side's direction against the wind
        F += 0.5*1.225*0.11*s*400.0*sn*sn*sn;
    }
    // posts: vertical from the inner pipe, inclined from the outer one; brackets half in the water. The profile is uniform
    F += 6*0.5*1.225*0.2*1.0*400.0;
    const double all = channel(c, "c_top_wind_Fx", 0.0), l = 0.63;
    double rest = 0.0;
    for(int k=0; k<6; ++k)
    {
        const double a = k*M_PI/3.0;
        for(int q=0; q<2; ++q)
        {
            const Vec3 d = q==0 ? Vec3(-l*std::cos(a), -l*std::sin(a), 1.0) : Vec3(l*std::cos(a), l*std::sin(a), 0.0), e = d.normalized();
            const Vec3 un = 20.0*(Vec3::UnitX() - e(0)*e);
            rest += (q==0 ? 1.0 : 0.5)*0.5*1.225*0.2*d.norm()*un.norm()*un(0);
        }
    }
    check(std::fabs(all/(F + rest) - 1.0) < 0.02, str("handrail, posts and brackets %.0f N, by hand %.0f N", all, F + rest));
    const double Fj = channel(c, "j_wind_Fx", 0.0), Fb = channel(c, "b_wind_Fx", 0.0);
    screen_props sp;
    sp.law = screen_law::towed;
    sp.Sn = 0.2256;
    sp.d = 0.003;
    double Fh = 0.0;
    for(int k=0; k<6; ++k)
    {
        const double a = (k + 0.5)*M_PI/3.0;
        const Vec3 n = s*1.0*Vec3(std::cos(a), std::sin(a), 0.0);
        Fh += screen_force(sp, 1.225, 1.48e-5, n, s, Vec3(20.0, 0.0, 0.0), false)(0);
    }
    check(std::fabs(Fj/Fh - 1.0) < 0.03 && Fb > 0.0, str("jump net %.0f N, its panels one by one %.0f N; bird net %.0f N", Fj, Fh, Fb));
    shake(c, 0.05, 0.3);
    c.m.commit(0.0, 0.1);
    const double e1 = tangent_error(c.m, *load_of(c, "c_top"), 0.0, some(c, 200), 1.0e-6, 2), e2 = tangent_error(c.m, *load_of(c, "c_outer"), 0.0, some(c, 200), 1.0e-6, 1);
    std::vector<int> dofs;
    for(int i=0; i<c.m.ncoord(); i+=3) dofs.push_back(c.m.coord_dof(i));
    const double e3 = tangent_error(c.m, *load_of(c, "b"), 0.0, dofs);
    check(e1 < 1.0e-5 && e2 < 1.0e-2 && e3 < 1.0e-4, str("tangents: handrail %.1e, pipe %.1e, bird net %.1e", e1, e2, e3));
}

static void pipes()
{
    std::printf("stresses of a pipe\n");
    // a cantilever: M = F L at its root, N = P
    const double D = 0.45, t = 0.0256, E = 1.0e9, L = 10.0;
    coral_case c;
    c.msg_out = &quiet;
    c.read_string("gravity 0 0 0\nsection s EA " + std::to_string(E*M_PI/4.0*(D*D - std::pow(D - 2*t, 2))) + " EIy " + std::to_string(E*M_PI/64.0*(std::pow(D, 4) - std::pow(D - 2*t, 4)))
                  + " EIz " + std::to_string(E*M_PI/64.0*(std::pow(D, 4) - std::pow(D - 2*t, 4))) + " GJ 1e8 m 40 D 0.45\nmember a0 p1 0 0 0 p2 10 0 0 n 4 section s end1 ground\n"
                  "pipe_check p members a 1 D 0.45 t 0.0256 E 1e9\nstatic\n");
    int tip = -1;
    for(int i=0; i<c.m.nbody(); ++i) if(std::fabs(c.m.body(i).x(0) - L) < 1.0e-9) tip = i;
    struct pull : public load
    {
        int b; Vec3 F;
        std::string name() const override {return "pull";}
        void eval(const model &m, double, VecX &f) const override {m.add_force(f, b, m.body(b).x, F);}
    };
    auto q = std::make_unique<pull>();
    q->b = tip;
    q->F = Vec3(5000.0, 0.0, 300.0);
    c.m.add_load(std::move(q));
    const static_result r = static_solve(c.m, 0.0);
    const double I = M_PI/64.0*(std::pow(D, 4) - std::pow(D - 2*t, 4)), A = M_PI/4.0*(D*D - std::pow(D - 2*t, 2));
    // the axial force straightens the beam: M = F tanh(k L)/k, k^2 = P/EI
    const double k = std::sqrt(5000.0/(E*I)), Mr = 300.0*std::tanh(k*L)/k;
    const double sg = channel(c, "p_stress", 0.0), by = Mr*0.5*D/I + 5000.0/A;
    check(r.converged && std::fabs(sg/by - 1.0) < 0.03, str("%.4g Pa, by hand %.4g Pa", sg, by));
    const double Rm = 0.5*(D - t), Mb = 2.0*std::sqrt(2.0)*M_PI/9.0*E*Rm*t*t/std::sqrt(1.0 - 0.16);
    check(std::fabs(channel(c, "p_buckling", 0.0)/(Mr/Mb) - 1.0) < 0.03, str("share of the collapse moment %.4f (%.0f N m)", channel(c, "p_buckling", 0.0), Mb));
}

static void shelter()
{
    std::printf("two pipes beside each other\n");
    // along y, D 0.4 and 0.8 m apart, half in the water; the current along x
    const double D = 0.4, d = 0.8, L = 10.0, U = 0.5;
    coral_case c;
    c.msg_out = &quiet;
    c.read_string("gravity 0 0 -9.81\nsection s EA 1e7 EIy 1e5 EIz 1e5 GJ 1e5 m 60 D 0.4\nmember a0 p1 0 0 0 p2 0 10 0 n 4 section s\n"
                  "member b0 p1 0.8 0 0 p2 0.8 10 0 n 4 section s\nfloat_pipe fa members a 1 D 0.4 beside b\nfloat_pipe fb members b 1 D 0.4 beside a\n");
    float_pipe *a = dynamic_cast<float_pipe*>(const_cast<load*>(load_of(c, "fa"))), *b = dynamic_cast<float_pipe*>(const_cast<load*>(load_of(c, "fb")));
    auto u = std::make_shared<Vec3>(Vec3::Zero());
    a->set_live_current(u);
    b->set_live_current(u);
    c.m.initialize(0.0);
    const double F1 = 0.25*1025.0*D*L*U*U, k = float_pipe::lee(d/D);
    double t = 0.0;
    // the way x of the water, in small steps
    auto go = [&](double x) {const int n = 200; const double h = std::fabs(x)/U/n; *u = Vec3(std::copysign(U, x), 0.0, 0.0); for(int i=0; i<n; ++i) c.m.commit(t += h, h);};
    auto Fa = [&]() {return a->total(c.m, t)(0)/F1;};
    auto Fb = [&]() {return b->total(c.m, t)(0)/F1;};
    go(0.9*d);
    const double e0 = std::fabs(Fa() - 1.0) + std::fabs(Fb() - 1.0);
    go(1.2*d);
    const double e1 = std::fabs(Fa() - 1.0) + std::fabs(Fb() - k);
    check(e0 < 1.0e-9 && e1 < 1.0e-9 && k < 0.0, str("before the wake is there %.1e, after it (drag of the pipe in the lee %.2f) %.1e", e0, k, e1));
    // the water turns: at first no pipe in a wake, then the other one
    go(-0.5*d);
    const double c2 = float_pipe::after_turn(0.5*d/D), e2 = std::fabs(Fa() + c2) + std::fabs(Fb() + c2);
    go(-4.0*d);
    const double e3 = std::fabs(Fa() + k) + std::fabs(Fb() + 1.0);
    check(e2 < 1.0e-9 && e3 < 1.0e-9 && c2 > 1.5, str("after a turn: first both as single pipes with %.2f times the drag %.1e, then the other one in the lee %.1e", c2, e2, e3));
    // along the pipes and across the line between them: no shelter
    *u = Vec3(0.0, U, 0.0);
    c.m.initialize(t);
    const double g0 = std::fabs(a->total(c.m, t)(1) - b->total(c.m, t)(1));
    *u = Vec3(0.5*U, 0.0, std::sqrt(0.75)*U);
    c.m.initialize(t);
    check(g0 < 1.0e-9 && std::fabs(Fb() - Fa()) < 1.0e-9, "none with the flow along the pipes or 60 degrees off the line between them");
    // at rest in a steady current: at once
    *u = Vec3(U, 0.0, 0.0);
    t += 1.0;                                   // (the water is kept per time)
    c.m.static_begin(t);
    c.m.static_end(t);
    check(std::fabs(Fb() - k) < 1.0e-9, "static equilibrium: the wake is there");
    std::vector<double> v;
    b->save_state(v);
    go(-3.0*d);
    size_t j = 0;
    const bool ok = b->load_state(v, j) && j == v.size();
    *u = Vec3(U, 0.0, 0.0);
    std::vector<int> all;
    for(int i=0; i<c.m.ndof(); ++i) all.push_back(i);
    c.m.bodies[1].v = Vec3(0.05, 0.02, 0.1);
    b->commit(c.m, t, 0.0);
    const double e = tangent_error(c.m, *b, t, all, 1.0e-6, 2);
    check(ok && std::fabs(k) > 0.0 && e < 1.0e-5, str("state restored, tangent %.1e", e));
    // in the crest of a linear wave: drag alone, with the velocity a w (2 - e^(-k a)) at the height a
    coral_case w;
    w.msg_out = &quiet;
    w.read_string("gravity 0 0 -9.81\nsection s EA 1e7 EIy 1e5 EIz 1e5 GJ 1e5 m 60 D 0.4\nmember a0 p1 0 0 1 p2 0 10 1 n 4 section s\nwaves regular H 2 T 6 direction 0\nfloat_pipe fa members a 1 D 0.4\n");
    w.m.initialize(0.0);
    const float_pipe *p = dynamic_cast<const float_pipe*>(load_of(w, "fa"));
    const double om = 2.0*M_PI/6.0, uc = om*(2.0 - std::exp(-om*om/9.81)), F = 0.25*1025.0*D*L*uc*uc;
    const double Fc = p->total(w.m, 0.0)(0);
    check(std::fabs(Fc/F - 1.0) < 1.0e-6, str("in the crest of a wave %.1f N, by hand %.1f N", Fc, F));
}

static void ship()
{
    std::printf("a ship alongside\n");
    coral_case c;
    c.msg_out = &quiet;
    c.read_string("gravity 0 0 -9.81\ncollar c center 0 0 0 R 8 n 24 pipe 0.315 0.0286\nbody s mass 1e6 inertia 1e8 1e8 1e8 pos 13 0 0\n"
                  "ship_side q ship s collar c at 8.7 0 0 normal -1 0 0 size 40 6 D 0.315 stiffness 5e4 friction 0.4\n");
    c.m.initialize(0.0);
    const double F0 = channel(c, "q_Fx", 0.0);
    check(F0 > 0.0, str("the pen pushes the ship away: %.0f N on %.2f m of pipe", F0, channel(c, "q_length", 0.0)));
    shake(c, 0.02, 0.1);
    VecX f = VecX::Zero(c.m.ndof());
    const load *l = load_of(c, "q");
    l->eval(c.m, 0.0, f);
    Vec3 S = Vec3::Zero(), M = Vec3::Zero();
    for(int i=0; i<c.m.nbody(); ++i)
    {
        S += f.segment<3>(6*i);
        M += c.m.body(i).x.cross(Vec3(f.segment<3>(6*i))) + c.m.body(i).R*Vec3(f.segment<3>(6*i+3));
    }
    check(S.norm() < 1.0e-8*f.norm() && M.norm() < 1.0e-7*f.norm()*10.0, str("force and moment on pen and ship cancel: %.1e, %.1e", S.norm(), M.norm()));
    std::vector<int> d;
    for(int i=0; i<c.m.nbody(); ++i) if(c.m.body(i).x(0) > 7.0 && c.m.body(i).name != "s") for(int k=0; k<3; ++k) d.push_back(6*i + k);
    const int s = c.m.find_body("s");
    for(int k=0; k<3; ++k) d.push_back(6*s + k);
    const double e = tangent_error(c.m, *l, 0.0, d, 1.0e-7);
    check(e < 1.0e-3, str("tangent: %.1e", e));
}

static void hauling()
{
    std::printf("hauling and crowding\n");
    {
        coral_case c;
        c.msg_out = &quiet;
        c.read_string("gravity 0 0 -9.81\nrope_type r d 0.02 mass 0.3 EA 1e6 beta 0.02\nrope a type r a ground 0 0 -1 b at 0 0 -11 n 5\nnode_weight w at a:5 mass 50 volume 0.01\n"
                      "haul a speed 0.5 from 1 until 5 min 2\nhaul a speed -0.2 from 6 until 8\n");
        const bool ok = run(c, 0.0, 10.0, 0.05);
        check(ok && std::fabs(channel(c, "a_length", 10.0) - 8.4) < 1.0e-9 && std::fabs(channel(c, "w_z", 10.0) + 9.4) < 0.01,
              str("a weight hauled up 2 m and lowered 0.4 m hangs at %.3f m", channel(c, "w_z", 10.0)));
    }
    coral_case c;
    c.msg_out = &quiet;
    c.read_string("gravity 0 0 -9.81\nrho 1000\nnet_type t d 0.003 l 0.025 EA 3000 beta 0.02\nnet n type t circular 0 0 R 5 top 0 depth 6 cone 2 3 n 24 4\n"
                  "sinkers k net n n 24 mass 40 volume 0.002\nnode_weight w at n:centre mass 30\ncrowd n mass 100000 packed 180 stiffness 400\n");
    c.m.initialize(0.0);
    const double A = 12.0*25.0*std::sin(2.0*M_PI/24.0), V = A*6.0 + A*2.0/3.0;
    check(std::fabs(channel(c, "n_water", 0.0)/V - 1.0) < 1.0e-6, str("water in the net %.2f m^3, prism and pyramid %.2f", channel(c, "n_water", 0.0), V));
    const bool ok = run(c, 0.0, 15.0, 0.1);
    const double rho = channel(c, "n_density", 15.0), p = channel(c, "n_crowding", 15.0);
    check(ok && std::fabs(p - 400.0*(rho/180.0 - 1.0)) < 0.5 && p > 0.0, str("fish at %.1f kg/m^3 push with %.2f Pa", rho, p));
    std::vector<int> d;
    for(int i=0; i<c.m.ncoord(); i+=4) d.push_back(c.m.coord_dof(i));
    const double e = tangent_error(c.m, *load_of(c, "n"), 15.0, d);
    check(e < 1.0e-4, str("tangent: %.1e", e));
}

static void feeding()
{
    std::printf("feeding\n");
    coral_case c;
    c.msg_out = &quiet;
    c.read_string("gravity 0 0 -9.81\nnet_type t d 0.002 l 0.025 EA 3000 beta 0.02\nnet n type t circular 0 0 R 10 top 0 depth 10 cone 2 3 n 24 5 rigid no_wake\ncurrent 0.1 0 0\n"
                  "feeding f net n rate 2 at 0 0 ring 0 0.01 sink 0.1 fish -3 -8 tau 1e9 until 1 diffusivity 0 parcels 50\n"
                  "");
    coral_case c2;
    c2.msg_out = &quiet;
    c2.read_string("gravity 0 0 -9.81\nnet_type t d 0.002 l 0.025 EA 3000 beta 0.02\nnet n type t circular 0 0 R 10 top 0 depth 10 cone 2 3 n 24 5 rigid no_wake\n"
                  "feeding g net n rate 2 at 0 0 ring 0 5 sink 0.1 fish -3 -8 tau 10 until 1 diffusivity 0.001 parcels 4000\n");
    c.m.initialize(0.0);
    const feeder *f = dynamic_cast<const feeder*>(load_of(c, "f")), *g = dynamic_cast<const feeder*>(load_of(c2, "g"));
    c2.m.initialize(0.0);
    VecX q = VecX::Zero(c.m.ndof());
    c.m.forces(0.0, q);
    const double in = f->inside_factor(0.0);
    check(in > 0.8 && in < 1.0, str("behind the front of the net: %.3f of the current", in));
    double left = 0.0;
    for(int i=0; i<1300; ++i)
    {
        c.m.commit(0.1*(i+1), 0.1);
        c2.m.commit(0.1*(i+1), 0.1);
        if(left == 0.0 && f->lost() > 1.0) left = 0.1*(i+1);
    }
    // a pellet drifts u t and sinks w t: out through the wall at R/u, 104 s here (its depth then 10.4 m: through the cone)
    const double u = 0.1*in, t = 10.0*std::cos(M_PI/24.0)/u;
    double tc = 0.0;
    while(0.1*tc < 10.0 + 2.0*(1.0 - u*tc/10.0) && tc < t) tc += 0.05;
    check(std::fabs(left - tc - 0.5) < 2.0, str("pellets leave after %.1f s, %.1f s by hand", left, tc));
    check(std::fabs(f->fed() - 2.0) < 0.05 && std::fabs(f->fed() - f->eaten() - f->lost()) < 1.0e-9, str("fed %.3f = eaten %.3f + lost %.3f kg", f->fed(), f->eaten(), f->lost()));
    const double want = 1.0 - std::exp(-50.0/10.0);
    check(std::fabs(g->eaten()/g->fed() - want) < 0.01, str("eaten in 50 s among the fish: %.4f, %.4f by the rate", g->eaten()/g->fed(), want));
}

static void vehicle()
{
    std::printf("a vehicle\n");
    coral_case c;
    c.msg_out = &quiet;
    c.read_string("gravity 0 0 -9.81\nrho 1025\nbody v mass 100 inertia 8 8 8 pos 0 0 -5\ncurrent 0.4 0 0\n"
                  "rov r body v volume 0.0976 CdA 0.6 0.8 1.0 added 60 90 120 turning 20 20 20 added_inertia 5 5 5 thrust 500 400 400 150 ff 0 "
                  "way 0 0 0 -5 0 way 20 4 0 -8 90 way 21 4 0 -8 90\ninput px rov r x\n");
    const Vec3 x0 = c.m.body(0).x;
    c.inputs[0].set(4.0);
    timeint ti(c.run.ti);
    ti.initialize(c.m, 0.0);
    bool ok = true;
    for(int i=0; i<800 && ok; ++i) ok = ti.step(c.m, 0.1*i, 0.1);
    const Vec3 x = c.m.body(0).x;
    check(ok && (x - Vec3(4.0, 0.0, -8.0)).norm() < 0.05, str("from (%.0f, 0, -5) to its place: %.3f %.3f %.3f", x0(0), x(0), x(1), x(2)));
    c.m.bodies[0].v = Vec3(0.3, 0.1, -0.2);
    c.m.bodies[0].w = Vec3(0.1, -0.2, 0.3);
    c.m.bodies[0].vd = Vec3(0.1, 0.2, 0.05);
    const double te = tangent_error(c.m, *load_of(c, "r"), 80.0, {0, 1, 2, 3, 4, 5});
    check(te < 1.0e-6, str("tangent: %.1e", te));
    const double Y = channel(c, "r_Y", 80.0), D = 0.5*1025.0*0.8*0.16;
    check(std::fabs(std::fabs(Y)/D - 1.0) < 0.03 && std::fabs(channel(c, "r_heading", 80.0) - 90.0) < 0.5, str("across the current: thrust %.1f N, drag %.1f N", std::fabs(Y), D));
}

static void live()
{
    std::printf("inputs, state, estimation\n");
    mkdir("ops_test", 0777);
    const std::string base = "gravity 0 0 -9.81\nrho 1025\nnet_type t d 0.003 l 0.025 EA 3000 beta 0.02\nrope_type r d 0.02 mass 0.3 EA 2e5 beta 0.02\n"
                             "net n type t sheet 0 -2 -1 0 4 0 0 0 -4 n 4 4\nsinkers k net n n 5 mass 20 volume 0.005\nrope a type r a n:bottom.2 b ground -10 0 -12 n 4 L 15\n"
                             "input U current 1 0 0\ninput S drag n\ncurrent 0.2 0 0\nwaves regular H 0.3 T 4\nwaves depth 20\nstatic\ntime dt 0.1 end 30\n";
    std::ofstream("ops_test/a.txt")<<base;
    case_runner a("ops_test/a.txt");
    a.c.inputs[0].set(0.3);
    a.advance(5.0);
    std::vector<double> s, x, y;
    a.save_state(s);
    a.c.inputs[0].set(0.5);
    a.advance(9.0);
    a.values(x);
    const bool ok = a.load_state(s);
    const double U = a.c.inputs[0].value;
    a.c.inputs[0].set(0.5);
    a.advance(9.0);
    a.values(y);
    double e = x.size()==y.size() ? 0.0 : 1.0e300;
    for(size_t i=0; i<x.size() && i<y.size(); ++i) e = std::max(e, std::fabs(x[i] - y[i])/std::max(1.0, std::fabs(x[i])));
    check(ok && U==0.3 && e < 1.0e-9, str("a run set back to an earlier state repeats itself: %.1e", e));

    // measurements of a run with a current of 0.2 + 0.25 m/s and 1.4 times the drag, with noise, from which both are found
    std::mt19937 g(2);
    std::normal_distribution<double> N(0.0, 1.0);
    case_runner b("ops_test/a.txt");
    b.c.inputs[0].set(0.25);
    b.c.inputs[1].set(1.4);
    int iF = -1, iu = -1;
    for(size_t i=0; i<b.names().size(); ++i) {if(b.names()[i]=="n_Ttop") iF = (int)i; if(b.names()[i]=="a_Ta") iu = (int)i;}
    std::ostringstream m;
    m<<"# t n_Ttop a_Ta\n";
    for(int i=1; i<=600; ++i)
    {
        b.advance(0.2*i);
        b.values(x);
        m<<0.2*i<<" "<<x[iF]*(1.0 + 0.02*N(g))<<" "<<(i%50==0 ? std::string("-") : std::to_string(x[iu]*(1.0 + 0.02*N(g))))<<"\n";
    }
    const double Ft = x[iF];
    (void)Ft;
    // the drag alone cannot tell them apart; the current measured beside the net does
    std::ofstream("ops_test/b.txt")<<base<<"estimate S sigma 0.4 min 0.5 max 3\nestimate U sigma 0.3\nmeasure n_Ttop sigma 5\nmeasure a_Ta sigma 5\nlive window 8 settle 8\n";
    std::istringstream in(m.str());
    const live_result r = run_live("ops_test/b.txt", in, "ops_test", quiet);
    // what the forces determine: the drag, S (0.2 + U)^2 nearly
    const double want = 1.4*0.45*0.45, got = r.x[0]*std::pow(0.2 + r.x[1], 2.0);
    check(r.updates >= 5 && std::fabs(got/want - 1.0) < 0.05, str("%.0f estimates: S (U0 + U)^2 = %.4f, of the measured run %.4f", r.updates, got, want));
}

// ---- the current that waves keep from a net

static void blockage()
{
    std::cout<<"blockage of the current in waves"<<std::endl;
    // water that moves to and fro all alike, as in long waves
    class sway : public wave_kinematics
    {
    public:
        double a = 0.0, w = 2.0*M_PI/8.0;
        double elevation(double, double, double) const override {return 0.0;}
        void kinematics(const Vec3&, double t, Vec3 &u, Vec3 &du, double &p) const override
        {
            u = Vec3(a*std::cos(w*t), 0.0, 0.0);
            du = Vec3(-a*w*std::sin(w*t), 0.0, 0.0);
            p = 0.0;
        }
    };
    net_props q;
    q.screen.Sn = 0.25;
    q.screen.d = 0.003;
    q.l = q.screen.d/(1.0 - std::sqrt(1.0 - q.screen.Sn));
    q.EA = 2000.0;
    // two rigid sheets of 20 m x 10 m across the current, one 20 m behind the other: mean forces, mean wake factor
    auto two = [&](double U, double a, bool waves, double &F1, double &F2, double &wake, double &cd)
    {
        model m;
        std::shared_ptr<sway> w;
        if(waves) {w = std::make_shared<sway>(); w->a = a;}
        auto s = std::make_unique<net_system>(w, 1025.0, 9.81, "n");
        s->nu = 1.0e-6;
        s->set_shield(std::make_shared<net_shield>());
        s->set_current(Vec3(U,0,0));
        for(int i=0; i<2; ++i)
        {
            int n0;
            const net_mesh g = net_mesh::sheet(Vec3(20.0*i,-10,-10), Vec3(0,20,0), Vec3(0,0,-10), 6, 3);
            s->add_net(g, q, i ? "b" : "a", &n0);
            for(int k=0; k<(int)g.x.size(); ++k) s->fix_node(m, n0 + k, -1);
        }
        s->finish(m);
        net_system *p = s.get();
        m.add_load(std::move(s));
        m.initialize(0.0);
        cd = screen_cd0(q.screen, q.screen.Sn, U, 1.0e-6);
        const double dt = 0.1, T = 400.0;
        double sum = 0.0;
        F1 = F2 = wake = 0.0;
        for(double t=dt; t<T; t+=dt)
        {
            const double f1 = p->part_force(m, t, 0)(0), f2 = p->part_force(m, t, 1)(0);
            p->commit(m, t, dt);
            if(t < T - 80.0) continue;
            F1 += f1; F2 += f2; wake += p->shield_factors()[p->panels().size() - 5]; sum += 1.0;
        }
        F1 /= sum; F2 /= sum; wake /= sum;
    };
    double A1, A2, r, cd, B1, B2, rb, C1, C2, rc, D1, D2, rd;
    two(0.5, 0.0, false, A1, A2, r, cd);
    two(0.5, 0.0, true, B1, B2, rb, cd);
    check(std::fabs(B1/A1 - 1.0) < 1.0e-9 && std::fabs(B2/A2 - 1.0) < 1.0e-9 && std::fabs(rb - r) < 1.0e-9,
          str("calm water: the forces and the wake (%.4f) of the current alone", rb));
    // Morison's drag without blockage, mean over the period
    auto mean = [&](double U, double a)
    {
        double f = 0.0;
        for(int i=0; i<720; ++i)
            f += screen_force(q.screen, 1025.0, 1.0e-6, Vec3(200.0,0,0), 200.0, Vec3(U + a*std::cos(i*M_PI/360.0),0,0), false)(0)/720.0;
        return f;
    };
    // the balance of Taylor, Santo & Choo (2013) solved here: the current Us at the first sheet from
    // F(Us) = 2 rho A Us (U - Us), F(Us) the mean of Morison's drag. The towed coefficient holds for the undisturbed current:
    // cd = 4 a (1 - a), so that a sheet with Us at it has the force of the undisturbed current Us/(1 - a);
    // the to and fro is at the sheet as it is
    const double U = 0.5, a = 1.2, ia = 0.5*(1.0 - std::sqrt(1.0 - cd));
    two(U, a, true, C1, C2, rc, cd);
    double Us = U;
    for(int it=0; it<200; ++it) Us = 0.5*Us + 0.5*(U - mean(Us/(1.0 - ia), a/(1.0 - ia))/(2.0*1025.0*200.0*Us));
    const double expected = mean(Us/(1.0 - ia), a/(1.0 - ia));
    // of the growth of the deficit against calm water that this balance asks for, 0.4 (pen resolved with NHFLOW)
    double b = 1.0;
    for(int it=0; it<200; ++it)
    {
        const double Rm = mean(b*U, a/(1.0 - ia))/mean(U, 0.0)/b;
        b = 0.5*b + 0.5*(1.0 - ia*(1.0 + 0.4*(Rm - 1.0)))/(1.0 - ia);
    }
    const double part = mean(b*U, a/(1.0 - ia));
    check(std::fabs(C1/part - 1.0) < 0.02 && C1 > expected && C1 < 0.95*mean(U, a/(1.0 - ia)),
          str("waves of 1.2 m/s on a current of 0.5 m/s: %.0f N, by hand %.0f N (the full momentum balance %.0f, without blockage %.0f N)", C1, part, expected, mean(U, a/(1.0 - ia))));
    check(rc < r - 0.05 && C2 < C1, str("the wake behind it falls from %.3f to %.3f", r, rc));
    // small current: at least half of it goes through the net
    two(0.1, a, true, D1, D2, rd, cd);
    check(D1 > 0.98*mean(0.05/(1.0 - ia), a/(1.0 - ia)) && D1 < mean(0.1, a/(1.0 - ia)), str("a small current of 0.1 m/s: %.0f N, between the half (%.0f N) and all of it (%.0f N)", D1, mean(0.05/(1.0 - ia), a/(1.0 - ia)), mean(0.1, a/(1.0 - ia))));
}

// NaN at the end of the step from 0 to 0.1 until t = 0.075 has been evaluated: the step of h and the second sub-step of
// h/2 fail, those of h/4 go through; keeps the times that are committed
class trap : public load
{
public:
    std::string name() const override {return "trap";}
    void eval(const model&, double t, VecX &f) const override
    {
        if(t > 0.07 && t < 0.08) armed_ = false;
        if(armed_ && t > 0.1 - 1.0e-9) f(0) = std::nan("");
    }
    void commit(const model&, double t, double) override {times.push_back(t);}
    mutable bool armed_ = true;
    std::vector<double> times;
};

static void sub_steps()
{
    std::cout<<"a step that needs sub-steps, standalone and in an FMU\n";
    std::ofstream("ops_test/sub.txt")<<"time dt 0.1 end 1\nbody b mass 2 inertia 1 1 1 cog 0 0 0\n";
    case_runner r("ops_test/sub.txt");
    auto p = std::make_unique<trap>();
    trap *q = p.get();
    r.c.m.add_load(std::move(p));
    r.start();
    r.advance(0.1);
    const double z = r.c.m.bodies[0].x(2), e = -0.5*9.81*0.01;
    check(std::fabs(z/e - 1.0) < 1.0e-9, str("free fall over it: %.6g m, exact %.6g m", z, e));
    bool on = q->times.size() == 3;
    for(size_t i=1; i<q->times.size(); ++i) on = on && q->times[i] > q->times[i-1];
    check(on, str("no time is committed twice or out of order: %.0f sub-steps, the last to %.4g s", (double)q->times.size(), q->times.empty() ? 0.0 : q->times.back()));
}

int main()
{
    laws();
    blockage();
    solver();
    wind();
    pipes();
    shelter();
    ship();
    hauling();
    feeding();
    vehicle();
    live();
    sub_steps();
    std::printf(nfail ? "%d FAILED\n" : "all passed\n", nfail);
    return nfail ? 1 : 0;
}
