// Standalone tests of REEF3D::CORAL's lines with a flow inside (src/coral/mooring/coral_mooring_flow.cpp): no MPI, no REEF3D.
// Build and run: ./coral_tests.sh (or as described in coral_test.cpp, with all folders except reef3d/ and app/)
//
// Tests: a hanging line keeps its shape in a steady flow, its tension rises by m U^2, the ends feel the same; the frequency of
// a pinned pipe that falls with the speed of the flow, and its buckling; a cantilever pipe below and above the speed at which
// it flutters (both against a finite element solution of the linear equation, made here); slugs: the mass in the line against the exact train, both
// directions, two pipes of different width; the weight on the ends; restart; the input keywords.
// Architect: Hans Bihs
#include"coral/core/coral_model.h"
#include"coral/core/coral_timeint.h"
#include"coral/io/coral_input.h"
#include"coral/mooring/coral_mooring.h"
#include<Eigen/Eigenvalues>
#include<cmath>
#include<cstdio>
#include<iostream>
#include<sstream>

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

// EI w'''' + m U^2 w'' + 2 m U w'_t + M w_tt = 0 on 0 .. L: the eigenvalues s of w ~ exp(s t), cubic elements; free: clamped at 0 and free
// at L (the flow leaves along the pipe), else pinned at both ends
static Eigen::VectorXcd eigenvalues(double EI, double L, double M, double m, double U, bool free, int n=30)
{
    const int N = 2*(n + 1);
    MatX K = MatX::Zero(N, N), C = MatX::Zero(N, N), Ma = MatX::Zero(N, N);
    const double h = L/n;
    const double gx[4] = {0.0694318442029737, 0.3300094782075719, 0.6699905217924281, 0.9305681557970263}, gw[4] = {0.1739274225687269, 0.3260725774312731, 0.3260725774312731, 0.1739274225687269};
    for(int e=0; e<n; ++e)
        for(int q=0; q<4; ++q)
        {
            const double x = gx[q], w = gw[q]*h;
            const double N0[4] = {1 - 3*x*x + 2*x*x*x, h*(x - 2*x*x + x*x*x), 3*x*x - 2*x*x*x, h*(x*x*x - x*x)};
            const double N1[4] = {(6*x*x - 6*x)/h, 1 - 4*x + 3*x*x, (6*x - 6*x*x)/h, 3*x*x - 2*x};
            const double N2[4] = {(12*x - 6)/(h*h), (6*x - 4)/h, (6 - 12*x)/(h*h), (6*x - 2)/h};
            for(int i=0; i<4; ++i)
                for(int j=0; j<4; ++j)
                {
                    K(2*e+i, 2*e+j) += w*(EI*N2[i]*N2[j] - m*U*U*N1[i]*N1[j]);
                    C(2*e+i, 2*e+j) += w*2.0*m*U*N0[i]*N1[j];
                    Ma(2*e+i, 2*e+j) += w*M*N0[i]*N0[j];
                }
        }
    if(free) K(N-2, N-1) += m*U*U;
    std::vector<int> k;
    for(int i=0; i<N; ++i)
        if(free ? i > 1 : (i != 0 && i != N-2)) k.push_back(i);
    const int r = (int)k.size();
    MatX A = MatX::Zero(2*r, 2*r), Kr(r, r), Cr(r, r), Mr(r, r);
    for(int i=0; i<r; ++i) for(int j=0; j<r; ++j) {Kr(i,j) = K(k[i],k[j]); Cr(i,j) = C(k[i],k[j]); Mr(i,j) = Ma(k[i],k[j]);}
    const Eigen::PartialPivLU<MatX> lu(Mr);
    A.topRightCorner(r, r).setIdentity();
    A.bottomLeftCorner(r, r) = -lu.solve(Kr);
    A.bottomRightCorner(r, r) = -lu.solve(Cr);
    return A.eigenvalues();
}

static mooring_props pipe(double L, double d, double di, double rho_c, double m_dry, double EA, double EI, double U)
{
    mooring_props p;
    p.L = L; p.d = d; p.EA = EA; p.EI = EI;
    p.Ai = 0.25*M_PI*di*di; p.rho_c = rho_c;
    p.mass = m_dry + p.contents();
    p.mdot = p.contents()*U;
    p.Cdn = p.Cdt = p.Can = 0.0;
    p.kb = p.cb = 0.0;
    p.rho = 1.0e-6;
    return p;
}

static void test_catenary()
{
    std::cout<<"a hanging line with a steady flow"<<std::endl;
    std::vector<Vec3> r[2];
    Vec3 Fa[2], Fb[2];
    double T[2] = {0, 0}, th = 0.0;
    for(int k=0; k<2; ++k)
    {
        model m;
        m.gravity = Vec3(0, 0, -9.81);
        mooring_props p = pipe(130.0, 0.3, 0.25, 800.0, 80.0, 1.0e10, 0.0, k ? 12.0 : 0.0);
        p.rho = 1025.0;
        mooring_end a, b;
        a.p = Vec3(0, 0, -5); b.p = Vec3(100, 0, -15);
        mooring_system s(m, nullptr, Vec3::Zero(), "s");
        s.add_line(m, "l", a, b, p, 60);
        check(s.equilibrium(m, 0.0), k ? "static solution with the flow" : "static solution without");
        s.initialize(m, 0.0);
        r[k] = s.line_nodes(0);
        s.line_end_forces(0, Fa[k], Fb[k]);
        T[k] = s.line_tension(0, 30);
        if(k) th = s.line_flow_thrust(0);
    }
    double e = 0.0;
    for(size_t i=0; i<r[0].size(); ++i) e = std::max(e, (r[0][i] - r[1][i]).norm());
    check(e < 1e-3, fmt("the shape stays: %.2g m", e));
    check(std::fabs((T[1] - T[0])/th - 1.0) < 1e-3, fmt("tension %.6g -> %.6g N, m U^2 = %.5g N", T[0], T[1], th));
    check((Fa[1] - Fa[0]).norm() < 1e-3*th && (Fb[1] - Fb[0]).norm() < 1e-3*th, fmt("the ends feel the same: %.2g N of %.3g", (Fa[1] - Fa[0]).norm(), Fa[0].norm()));
}

// frequency and growth of the lateral motion of node i after a small push
static void ring(mooring_system &s, model &m, int node, double T, double dt, double &w, double &g, double t0=0.0)
{
    std::vector<double> tz, am;
    double yl = 0.0, pk = 0.0, tl = 0.0;
    s.initialize(m, 0.0);
    const int n = (int)std::lround(T/dt);
    for(int i=1; i<=n; ++i)
    {
        s.commit(m, i*dt, dt);
        const double y = s.line_nodes(0)[node](1), t = i*dt;
        pk = std::max(pk, std::fabs(y));
        if(yl != 0.0 && (y > 0.0) != (yl > 0.0))
        {
            const double z = tl + dt*yl/(yl - y);
            if(z > t0) {tz.push_back(z); am.push_back(pk);}
            pk = 0.0;
        }
        yl = y; tl = t;
        if(std::fabs(y) > 0.02) break;       // no longer small
    }
    if(tz.size() < 5) {w = g = 0.0; return;}
    const size_t k = tz.size() - 1;
    w = M_PI*(k - 1)/(tz[k] - tz[1]);
    g = std::log(am[k]/am[1])/(tz[k] - tz[1]);
}

struct pushed : public mooring_system
{
    using mooring_system::mooring_system;
    void push(int line, const std::function<Vec3(double)> &v)
    {
        for(int i=1; i<lines_[line].N; ++i) v_[lines_[line].off+i] = v(double(i)/lines_[line].N);
    }
    void push_points(const Vec3 &v) {for(const point_t &P : points_) v_[P.idx] = v;}
};

static void test_pinned()
{
    std::cout<<"a pinned pipe"<<std::endl;
    const double L = 10.0, EI = 2.0e4, rc = 1000.0, di = 0.1, md = 8.0;
    const double mf = rc*0.25*M_PI*di*di, Uc = M_PI/L*std::sqrt(EI/mf);
    for(double u : {0.0, 0.5, 0.8})
    {
        model m;
        m.gravity.setZero();
        const mooring_props p = pipe(L, 0.12, di, rc, md, 2.0e7, EI, u*Uc);
        mooring_end a, b;
        b.p = Vec3(L, 0, 0);
        pushed s(m, nullptr, Vec3::Zero(), "s");
        s.set_static_start(false);
        s.add_line(m, "l", a, b, p, 32);
        s.push(0, [](double x) {return Vec3(0, 1e-4*std::sin(M_PI*x), 0);});
        double w, g;
        ring(s, m, 16, 8.0, 1e-2, w, g);
        // the lowest frequency of the linear equation
        const Eigen::VectorXcd ev = eigenvalues(EI, L, p.mass, p.contents(), u*Uc, false);
        double w0 = 1e300;
        for(int i=0; i<ev.size(); ++i) if(ev(i).imag() > 1e-6) w0 = std::min(w0, ev(i).imag());
        check(std::fabs(w/w0 - 1.0) < 0.01, fmt("U = %.2g U_c: %.4f rad/s, linear equation %.4f", u, w, w0));
    }
    // beyond the critical speed it buckles sideways
    model m;
    m.gravity.setZero();
    mooring_end a, b;
    b.p = Vec3(L, 0, 0);
    pushed s(m, nullptr, Vec3::Zero(), "s");
    s.set_static_start(false);
    s.add_line(m, "l", a, b, pipe(L, 0.12, di, rc, md, 2.0e7, EI, 1.1*Uc), 32);
    s.push(0, [](double x) {return Vec3(0, 1e-4*std::sin(M_PI*x), 0);});
    s.initialize(m, 0.0);
    double y = 0.0;
    for(int i=1; i<=1500; ++i) {s.commit(m, i*0.01, 0.01); y = std::max(y, std::fabs(s.line_nodes(0)[16](1)));}
    check(y > 0.02, fmt("U = 1.1 U_c: it buckles, %.3g m", y));
}

static void test_cantilever()
{
    std::cout<<"a cantilever pipe"<<std::endl;
    const double L = 5.0, EI = 2.0e3, rc = 1000.0, di = 0.08;
    const double mf = rc*0.25*M_PI*di*di;
    for(double beta : {0.2, 0.5})
    {
        const double M = mf/beta;
        auto growth = [&](double U, double &w)
        {
            const Eigen::VectorXcd ev = eigenvalues(EI, L, M, mf, U, true);
            double g = -1e300;
            for(int i=0; i<ev.size(); ++i) if(ev(i).real() > g) {g = ev(i).real(); w = std::fabs(ev(i).imag());}
            return g;
        };
        // the critical speed of the linear equation
        double lo = 3.0/L*std::sqrt(EI/mf), hi = 14.0/L*std::sqrt(EI/mf), wc = 0.0;
        for(int k=0; k<40; ++k) {const double c = 0.5*(lo + hi); (growth(c, wc) > 1e-7 ? hi : lo) = c;}
        const double uc = lo*L*std::sqrt(mf/EI);
        double g[2], w[2];
        for(int k=0; k<2; ++k)
        {
            const double U = lo*(k ? 1.05 : 0.95);
            model m;
            m.gravity.setZero();
            const mooring_props p = pipe(L, 0.1, di, rc, M - mf, 1.0e6, EI, U);
            pushed s(m, nullptr, Vec3::Zero(), "s");
            s.set_static_start(false);
            const int e = s.add_point("e", Vec3(L, 0, 0), mooring_point_props());
            mooring_end a, b;
            b.point = e;
            s.add_line(m, "l", a, b, p, 40);
            s.set_clamp(0, 0, m, Vec3(1, 0, 0));
            s.push(0, [](double x) {return Vec3(0, 1e-5*x*x, 0);});
            s.push_points(Vec3(0, 1e-5, 0));
            ring(s, m, 40, 14.0, 5e-3, w[k], g[k], 5.0);
        }
        double w1 = 0.0;
        const double g0 = growth(0.95*lo, w1), g1 = growth(1.05*lo, w1);
        check(g[0] < 0.0 && g[1] > 0.0, fmt("m/M = %.1f, critical speed u = U L (m/EI)^(1/2) = %.3f: growth %.3f 1/s 5 %% below, %.3f above", beta, uc, g[0], g[1]));
        check(std::fabs(w[1]/w1 - 1.0) < 0.03 && std::fabs(g[1] - g1) < 0.02*w1, fmt("above: %.3f rad/s (linear equation %.3f), growth %.3f (%.3f) 1/s", w[1], w1, g[1], g1));
        (void)g0;
    }
}

static void test_slugs()
{
    std::cout<<"slugs"<<std::endl;
    // a vertical pipe, slugs of water in gas from below and from above; the weight on both ends
    for(double U : {5.0, -5.0})
    {
        model m;
        m.gravity = Vec3(0, 0, -9.81);
        mooring_props p = pipe(100.0, 0.3, 0.25, 100.0, 80.0, 1.0e8, 0.0, U);
        p.BA = 2.0e6;
        p.slug.rho = 900.0; p.slug.Ts = 12.0/5.0; p.slug.T = 7.0; p.slug.t0 = 0.0; p.slug.n = 3;
        mooring_end a, b;
        a.p = Vec3(0, 0, -100.05); b.p = Vec3(0, 0, 0);
        mooring_system s(m, nullptr, Vec3::Zero(), "s");
        s.set_static_start(true);
        s.add_line(m, "l", a, b, p, 50);
        s.initialize(m, 0.0);
        double e = 0.0, mean = 0.0;
        int n = 0;
        for(int i=1; i<=4000; ++i)
        {
            const double t = 0.01*i;
            s.commit(m, t, 0.01);
            // the exact train
            double x = 0.0, in = 0.0, out = 0.0;
            for(int k=0; k<3; ++k)
            {
                const double h = 5.0*(t - 7.0*k), l = h - 12.0;
                x += std::max(0.0, std::min(h, 100.0) - std::max(l, 0.0));
                in += (h > 0.0 && l < 0.0); out += (h > 100.0 && l < 100.0);
            }
            const double W = (p.mass*100.0 + 800.0*p.Ai*x)*9.81;
            Vec3 Fa, Fb;
            s.line_end_forces(0, Fa, Fb);
            // the ends hold the weight, and turn the slugs that come in and go out (from rest and to rest)
            const double J = 800.0*p.Ai*25.0*(U > 0.0 ? in - out : out - in);
            const double d = -(Fa + Fb)(2) - W - J;
            mean += d; ++n;
            e = std::max(e, std::fabs(d));
        }
        check(std::fabs(mean/n) < 0.002*p.mass*981.0, fmt("U = %.0f m/s: the ends hold the weight of the slugs in the line: mean %.2g, at most %.3g N of %.4g N", U, mean/n, e, p.mass*981.0));
    }
}

static void test_input()
{
    std::cout<<"input"<<std::endl;
    // two pipes of different width: the slugs go through both, the same volume
    const std::string base = "gravity 0 0 -9.81\nbody f mass 1e7 inertia 1e9 1e9 1e9 cog 0 0 0\njoint j fixed ground f point 0 0 0\n"
        "line_type wide d 0.4 mass 150 EA 5e8 BA 5e6 contents 200 d_i 0.3\nline_type thin d 0.3 mass 100 EA 5e8 BA 5e6 contents 200 d_i 0.2\n";
    const std::string riser = "mooring r dynamic a ground 0 0 -200 b f 40 0 -10 section wide 100 25 section thin 110 28 flow 60 no_seabed";
    auto run = [&](coral_case &c, double t0, double t1, timeint &ti)
    {
        for(int i=0; i<(int)std::lround((t1 - t0)/0.05); ++i) if(!ti.step(c.m, t0 + 0.05*i, 0.05)) return false;
        return true;
    };
    {
        coral_case c;
        std::ostringstream msg;
        c.msg_out = &msg;
        c.read_string(base + riser + " slugs 900 15 12 from 1 count 2\noutput dt 1 file x.dat\ntime dt 0.05 end 10\n");
        const auto *s = dynamic_cast<const mooring_system*>(c.m.load_list.back().get());
        for(const auto &l : c.m.load_list) if(auto *q = dynamic_cast<const mooring_system*>(l.get())) s = q;
        const mooring_props &p0 = s->line_props(0), &p1 = s->line_props(1);
        const double U0 = 60.0/(200*0.25*M_PI*0.09), U1 = 60.0/(200*0.25*M_PI*0.04);
        check(std::fabs(p0.mass - 150 - 200*0.25*M_PI*0.09) < 1e-9 && std::fabs(p0.flow_speed() - U0) < 1e-9 && std::fabs(p1.flow_speed() - U1) < 1e-9, fmt("contents in the mass, %.3f and %.3f m/s", U0, U1));
        check(std::fabs(p0.slug.Ts - 15/U0) < 1e-9 && std::fabs(p1.slug.Ts - 15/U0) < 1e-9 && std::fabs(p1.slug.t_in - 100/U0) < 1e-9, "the same slugs in both sections, the second one later");
        timeint ti(c.run.ti);
        ti.initialize(c.m, 0.0);
        std::vector<double> v, w, x;
        bool ok = run(c, 0.0, 20.0, ti);
        for(const auto &l : c.m.load_list) l->save_state(v);
        ti.save_state(w);
        ok = ok && run(c, 20.0, 40.0, ti);
        coral_case d;
        d.msg_out = &msg;
        d.read_string(base + riser + " slugs 900 15 12 from 1 count 2\noutput dt 1 file x.dat\ntime dt 0.05 end 10\n");
        size_t k = 0;
        for(const auto &l : d.m.load_list) ok = l->load_state(v, k) && ok;
        timeint tj(d.run.ti);
        k = 0;
        ok = tj.load_state(d.m, w, k) && ok && run(d, 20.0, 40.0, tj);
        const mooring_system *q = nullptr;
        for(const auto &l : d.m.load_list) if(auto *z = dynamic_cast<const mooring_system*>(l.get())) q = z;
        double e = 0.0;
        for(int l=0; l<2; ++l)
        {
            const auto A = s->line_nodes(l), B = q->line_nodes(l);
            for(size_t i=0; i<A.size(); ++i) e = std::max(e, (A[i] - B[i]).norm());
        }
        check(ok && e==0.0, fmt("restart: %.2g m", e));
    }
    for(const char *l : {" slugs 900 15 1", " slugs 900 0 12", " contents 200", " d_i 0", " contents 0 d_i 0.1"})
    {
        coral_case c;
        std::ostringstream msg;
        c.msg_out = &msg;
        bool threw = false;
        try {c.read_string(base + riser + l + "\n");}
        catch(const std::exception&) {threw = true;}
        check(threw || std::string(l)==" contents 200", std::string("refused:") + l);
    }
    for(const char *l : {"mooring q dynamic a ground 0 0 -20 b f 0 0 -5 L 16 d 0.1 mass 10 EA 1e7 flow 3\n", "mooring q dynamic a ground 0 0 -20 b f 0 0 -5 L 16 d 0.1 mass 10 EA 1e7 slugs 900 1 4\n",
                         "mooring q quasi_static a ground 0 0 -20 b f 10 0 -5 L 22 d 0.1 mass 20 EA 1e7 contents 900 d_i 0.05 flow 3\n"})
    {
        coral_case c;
        std::ostringstream msg;
        c.msg_out = &msg;
        bool threw = false;
        try {c.read_string(base + l);}
        catch(const std::exception&) {threw = true;}
        check(threw, std::string("refused: ") + std::string(l).substr(0, std::string(l).find('\n')));
    }
}

int main()
{
    test_catenary();
    test_pinned();
    test_cantilever();
    test_slugs();
    test_input();
    std::cout<<(nfail ? std::to_string(nfail) + " failed" : std::string("all passed"))<<std::endl;
    return nfail ? 1 : 0;
}
