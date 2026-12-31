// Standalone tests of REEF3D::CORAL's dynamic positioning (src/coral/control/coral_dp, coral_thrusters): no MPI, no REEF3D.
// Build and run: ./coral_tests.sh (or as described in coral_test.cpp, with all folders except reef3d/ and app/)
//
// Tests: the thrust allocation (equal use, against random feasible forces, forbidden sectors, a rudder, what is missing beyond the
// limits, the reach in one direction); the thruster behind its command (lag, rates, the propeller near the surface); the
// observer (the waves taken out, the steady force found); a ship that is moved off her place against the exact solution of the
// controlled ship, a steady force taken by the integral, the static start, wind fed forward, saturation, a thruster that fails, a new
// set point, a track, another body followed, restart; the input keywords; the capability against the balance by hand.
// Architect: Hans Bihs
#include"coral/control/coral_dp.h"
#include"coral/core/coral_force.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_static.h"
#include"coral/core/coral_timeint.h"
#include"coral/hydro/coral_hydro_db.h"
#include"coral/io/coral_input.h"
#include"coral/io/coral_input_dp.h"
#include<cmath>
#include<cstdio>
#include<fstream>
#include<iostream>
#include<random>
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
static const double deg = M_PI/180.0;

static thruster azimuth(const std::string &n, double x, double y, double T)
{
    thruster q;
    q.name = n; q.kind = thruster::azimuth; q.p = Vec3(x, y, -5.0); q.Tmax = T;
    return q;
}
static thruster line(const std::string &n, thruster::kind_t k, double x, double y, double T, double axis)
{
    thruster q = azimuth(n, x, y, T);
    q.kind = k; q.axis = axis;
    return q;
}
static std::vector<Vec2> arms(const std::vector<thruster> &t)
{
    std::vector<Vec2> a;
    for(const thruster &q : t) a.push_back(Vec2(q.p(0), q.p(1)));
    return a;
}
static Vec3 sum(const std::vector<thruster> &t, const std::vector<Vec2> &T)
{
    Vec3 s = Vec3::Zero();
    for(size_t i=0; i<t.size(); ++i) s += Vec3(T[i](0), T[i](1), t[i].p(0)*T[i](1) - t[i].p(1)*T[i](0));
    return s;
}

static void test_allocation()
{
    std::cout<<"thrust allocation"<<std::endl;
    {
        // four azimuths at the corners: a force alone is shared evenly
        std::vector<thruster> t = {azimuth("a", 40, 10, 5e5), azimuth("b", 40, -10, 5e5), azimuth("c", -40, 10, 5e5), azimuth("d", -40, -10, 5e5)};
        thrust_allocation al(t, arms(t), 40.0, 0.0);
        std::vector<Vec2> T(4, Vec2::Zero());
        const Vec3 s = al.solve(Vec3(4e5, 8e5, 0.0), T, {true, true, true, true});
        double e = 0.0;
        for(const Vec2 &q : T) e = std::max(e, (q - Vec2(1e5, 2e5)).norm());
        check(e < 5.0 && s.norm() < 50.0, fmt("four azimuths share a force evenly: off by %.2g N of 224 kN", e));
        // beyond the limits: all at their limit along the demand, the rest is reported
        const Vec3 m = al.solve(Vec3(0.0, 3e6, 0.0), T, {true, true, true, true});
        check(std::fabs(m(1) - 1e6) < 100.0 && std::fabs(sum(t, T)(1) - 2e6) < 100.0, fmt("beyond the limits: %.4g N given, %.4g N missing", sum(t, T)(1), m(1)));
        // one lost: the other three hold the force without a yaw moment
        const Vec3 l = al.solve(Vec3(2e5, 6e5, 0.0), T, {true, false, true, true});
        check(T[1].norm()==0.0 && l.norm() < 100.0 && (sum(t, T) - Vec3(2e5, 6e5, 0.0)).norm() < 100.0, "one thruster lost: the others give the force");
        const double f = al.reach(Vec3(0.0, 1.0, 0.0), {true, true, true, true}, 1e7);
        check(std::fabs(f/2e6 - 1.0) < 2e-3, fmt("reach across the ship: %.6g of 2e6 N", f));
    }
    {
        // against random forces in the allowed sets that give the same demand: none needs less effort
        std::vector<thruster> t = {line("bow", thruster::tunnel, 35, 0, 2e5, 90*deg), azimuth("b", 25, 0, 4e5), azimuth("c", -38, 6, 6e5), azimuth("d", -38, -6, 6e5)};
        t[2].forbidden = {{60*deg, 110*deg}};
        t[3].forbidden = {{-110*deg, -60*deg}, {150*deg, 170*deg}};
        thrust_allocation al(t, arms(t), 38.0, 0.0);
        const std::vector<bool> on(4, true);
        std::mt19937 g(3);
        std::uniform_real_distribution<double> u(-1.0, 1.0);
        auto effort = [&](const std::vector<Vec2> &T)
        {
            double c = 0.0;
            for(size_t i=0; i<4; ++i) c += T[i].squaredNorm()/(t[i].Tmax*t[i].Tmax);
            return c;
        };
        auto allowed = [&](size_t i, const Vec2 &T)
        {
            if(T.norm() > t[i].Tmax*(1.0 + 1e-9)) return false;
            if(T.norm() < 1.0) return true;
            for(const auto &f : t[i].forbidden)
            {
                double d = std::fmod(std::atan2(T(1), T(0)) - f.first, 2.0*M_PI);
                if(d < 0.0) d += 2.0*M_PI;
                if(d > 1e-6 && d < f.second - f.first - 1e-6) return false;
            }
            return true;
        };
        int nb = 0, bad = 0, out = 0;
        double worst = 1e300;
        for(int k=0; k<200; ++k)
        {
            // a demand that these thrusters can give: from random allowed forces
            std::vector<Vec2> R(4);
            R[0] = Vec2(0.0, u(g)*2e5);
            for(int i=1; i<4; ++i) do R[i] = 0.7*t[i].Tmax*Vec2(u(g), u(g)); while(!allowed(i, R[i]));
            const Vec3 tau = sum(t, R);
            std::vector<Vec2> T(4, Vec2::Zero());
            const Vec3 s = al.solve(tau, T, on);
            if(std::hypot(s(0), s(1)) > 200.0 || std::fabs(s(2)) > 2e4) ++bad;
            for(int i=0; i<4; ++i) if(!allowed(i, T[i])) ++out;
            if(std::fabs(T[0](0)) > 1e-6) ++out;
            const double c0 = effort(T);
            worst = std::min(worst, effort(R) - c0);
            // forces near the solution with the same sum: the null space of the 3 x 8 matrix
            Eigen::Matrix<double,3,7> A;
            A.col(0) = Vec3(0.0, 1.0, 35.0);
            for(int i=1; i<4; ++i) {A.col(2*i-1) = Vec3(1.0, 0.0, -t[i].p(1)); A.col(2*i) = Vec3(0.0, 1.0, t[i].p(0));}
            const Eigen::MatrixXd N = Eigen::FullPivLU<Eigen::MatrixXd>(A).kernel();
            for(int q=0; q<200; ++q)
            {
                Eigen::VectorXd z(N.cols());
                for(int j=0; j<z.size(); ++j) z(j) = u(g);
                const Eigen::VectorXd d = std::pow(10.0, 3.0 + 2.5*(0.5 + 0.5*u(g)))*(N*z);
                std::vector<Vec2> Q = T;
                Q[0](1) += d(0);
                bool ok = std::fabs(Q[0](1)) <= 2e5;
                for(int i=1; i<4 && ok; ++i) {Q[i] += Vec2(d(2*i-1), d(2*i)); ok = allowed(i, Q[i]);}
                if(!ok) continue;
                ++nb;
                worst = std::min(worst, effort(Q) - c0);
            }
        }
        check(bad==0 && out==0 && nb > 1000 && worst > -1e-3, fmt("200 demands, tunnel and three azimuths with forbidden sectors: %.0f not given, %.0f forbidden, %.0f others need more effort (least %.2g)", bad, out, nb, worst));
    }
    {
        // propeller with a rudder and a bow tunnel: side force and no yaw
        std::vector<thruster> t = {line("bow", thruster::tunnel, 40, 0, 2e5, 90*deg), line("prop", thruster::propeller, -45, 0, 8e5, 0.0)};
        t[1].rudder = 30*deg;
        thrust_allocation al(t, arms(t), 45.0, 0.0);
        std::vector<Vec2> T(2, Vec2::Zero());
        const Vec3 s = al.solve(Vec3(2e5, 1.7e5, 0.0), T, {true, true});
        check(s.norm() < 1e3 && std::fabs(T[1](1) - 1.7e5*40/85) < 100.0, fmt("rudder: side force %.4g N at the stern, thrust %.4g N", T[1](1), T[1](0)));
        const Vec3 b = al.solve(Vec3(-6e5, 0.0, 0.0), T, {true, true});
        check(std::fabs(T[1](0) + 4.8e5) < 10.0 && std::fabs(b(0) + 1.2e5) < 100.0, fmt("astern at most 0.6 T_max: %.4g N", T[1](0)));
    }
}

static void test_thruster()
{
    std::cout<<"thruster behind its command"<<std::endl;
    thruster q = azimuth("a", 0, 0, 1e5);
    q.lag = 2.0; q.t_full = 0.0; q.turn = 10*deg;
    thruster_state s;
    double e = 0.0;
    for(int i=1; i<=100; ++i)
    {
        s.advance(q, Vec2(1e5, 0.0), 0.05);
        e = std::max(e, std::fabs(s.T - 1e5*(1.0 - std::exp(-0.05*i/2.0))));
    }
    check(e < 1e-6, fmt("first-order lag: off by %.2g N", e));
    // turned by 90 deg: 9 s at 10 deg/s, no thrust at first
    double T0 = 1e300;
    for(int i=1; i<=180; ++i) {s.advance(q, Vec2(0.0, 1e5), 0.05); T0 = std::min(T0, s.T);}
    check(std::fabs(s.a - 90*deg) < 1e-9 && T0 < 5e4, fmt("the azimuth turns 90 deg in 9 s, thrust down to %.3g N on the way", T0));
    q.lag = 0.0; q.t_full = 8.0;
    s = thruster_state();
    for(int i=0; i<40; ++i) s.advance(q, Vec2(1e5, 0.0), 0.1);
    check(std::fabs(s.T - 5e4) < 1e-6, fmt("rate: half of the thrust after 4 of 8 s: %.4g N", s.T));
    check(thruster_state::ventilation(1.4)==1.0 && std::fabs(thruster_state::ventilation(0.0) - 0.325) < 1e-12 && thruster_state::ventilation(-1.0)==0.0,
          "near the surface: full below 1.3 R, 0.325 half out, none in the air");
    q.Pmax = 2e6; s.T = 5e4;
    check(std::fabs(q.Pmax*std::pow(0.5, 1.5) - s.power(q)) < 1e-6, "power with the thrust to 1.5");
}

static void test_observer()
{
    std::cout<<"observer"<<std::endl;
    // a held ship that rolls in the waves: y = 2 m sin(0.7 t), and a steady force
    dp_observer o;
    const Vec3 M(6e6, 9e6, 4e9);
    o.setup(M, Vec3::Zero(), 0.7, 1.0e9);
    o.start(Vec3::Zero(), Vec3::Zero(), Vec3::Zero());
    const Vec3 b(1e5, -2e5, 3e6);
    double r = 0.0, rv = 0.0;
    Vec3 bm = Vec3::Zero();                      // its mean over the last 200 s
    for(int i=0; i<4000; ++i)
    {
        const double t = 0.25*(i + 1);
        o.step(Vec3(1.0, 5.0, 0.1) + Vec3(1.0, 2.0, 0.02)*std::sin(0.7*t), -Vec3(std::cos(0.1)*b(0) + std::sin(0.1)*b(1), -std::sin(0.1)*b(0) + std::cos(0.1)*b(1), b(2)), 0.25);
        if(t > 800.0) {r = std::max(r, std::fabs(o.eta()(1) - 5.0)); rv = std::max(rv, std::fabs(o.nu()(1))); bm += o.bias()/799.0;}
    }
    check(r < 0.09*2.0, fmt("motion in the waves of 2 m: %.3g m left, velocity %.3g of 1.4 m/s", r, rv));
    check((bm - b).cwiseQuotient(b).cwiseAbs().maxCoeff() < 0.02, fmt("steady force found: %.4g %.4g N, %.4g N m", bm(0), bm(1), bm(2)));
}

static rigid_body ship(double m, const Vec3 &x, double psi=0.0)
{
    rigid_body b;
    b.name = "ship"; b.mass = m; b.inertia = Vec3(m*100, m*600, m*600).asDiagonal(); b.x = x;
    b.R = Eigen::AngleAxisd(psi, Vec3::UnitZ()).toRotationMatrix();
    return b;
}
static dp_settings strong(double m)
{
    // quick thrusters without limits: the bare controller
    dp_settings s;
    s.M = Vec3(m, m, 600*m);
    for(double x : {40.0, -40.0}) for(double y : {10.0, -10.0})
    {
        thruster q = azimuth("t" + std::to_string(s.thr.size()), x, y, 1e9);
        q.p(2) = 0.0; q.lag = 0.0; q.t_full = 0.0; q.turn = 1e6;
        s.thr.push_back(q);
    }
    s.period = 0.05;
    s.smooth = 0.0;
    return s;
}
struct steady_force : public load
{
    Vec3 F, M;
    double t1 = 1e300;
    steady_force(const Vec3 &f, const Vec3 &q) : F(f), M(q) {}
    std::string name() const override {return "steady";}
    void eval(const model &m, double t, VecX &f) const override
    {
        if(t > t1) return;
        m.add_force(f, 0, m.body(0).x, F);
        m.add_moment(f, 0, M);
    }
};
static bool run(model &m, timeint &ti, double t0, double t1, double h, const std::function<void(double)> &f={})
{
    const int n = (int)std::lround((t1 - t0)/h);
    for(int i=0; i<n; ++i)
    {
        if(!ti.step(m, t0 + i*h, h)) return false;
        if(f) f(t0 + (i + 1)*h);
    }
    return true;
}

static void test_ship()
{
    std::cout<<"a ship held by dp"<<std::endl;
    const double M = 5e6;
    {
        // 3 m off her place: x'' + 2 z w x' + w^2 x + 0.1 w^3 int x = 0
        model m;
        m.gravity.setZero();
        m.add_body(ship(M, Vec3::Zero(), 30*deg));
        dp_settings s = strong(M);
        for(thruster &q : s.thr) q.p = m.body(0).R*q.p;
        const double w = 2.0*M_PI/100.0;
        s.t = {0.0};
        s.sp = {Vec3(3.0, -2.0, 30*deg)};
        s.T_ref = 1e-3; s.v_max = 1e9; s.r_max = 1e9;
        m.add_load(std::make_unique<dynamic_positioning>(m, 0, s));
        timeint ti;
        ti.initialize(m, 0.0);
        // exact: the three roots
        Eigen::Matrix3d A;
        A << 0, 1, 0, -w*w, -2*0.8*w, -0.1*w*w*w, 1, 0, 0;
        Eigen::EigenSolver<Eigen::Matrix3d> es(A);
        const Eigen::Vector3cd c0 = es.eigenvectors().inverse()*Eigen::Vector3cd(1.0, 0.0, 0.0);
        double e = 0.0;
        check(run(m, ti, 0.0, 300.0, 0.05, [&](double t)
        {
            double x = 0.0;
            for(int k=0; k<3; ++k) x += (es.eigenvectors()(0,k)*c0(k)*std::exp(es.eigenvalues()(k)*t)).real();
            e = std::max(e, (m.body(0).x - Vec3(3.0*(1 - x), -2.0*(1 - x), 0.0)).norm());
        }), "runs");
        check(e < 0.01, fmt("back from 3.6 m off: within %.3g m of the exact motion of the controlled ship", e));
    }
    {
        // a steady force and moment: the integral takes them; and from the static start at once
        for(int st=0; st<2; ++st)
        {
            model m;
            m.gravity.setZero();
            m.add_body(ship(M, Vec3::Zero()));
            dp_settings s = strong(M);
            const Vec3 F(1e5, -2e5, 0.0), N(0.0, 0.0, 4e6);
            m.add_load(std::make_unique<steady_force>(F, N));
            auto &dp = static_cast<dynamic_positioning&>(m.add_load(std::make_unique<dynamic_positioning>(m, 0, s)));
            if(st)
            {
                check(static_solve(m, 0.0).converged, "static solution");
                check(m.body(0).x.norm() < 0.2, fmt("static: %.3g m off", m.body(0).x.norm()));
            }
            timeint ti;
            ti.initialize(m, 0.0);
            double e = 0.0;
            run(m, ti, 0.0, st ? 100.0 : 2000.0, 0.05, [&](double){e = std::max(e, m.body(0).x.head<2>().norm());});
            const Vec3 g = dp.given();
            if(!st) check(m.body(0).x.norm() < 1e-2 && (g + Vec3(F(0), F(1), N(2))).norm() < 5e4, fmt("the integral takes a steady force: %.2g m off, %.4g N %.4g N %.4g N m given", m.body(0).x.norm(), g(0), g(1), g(2)));
            else check(e < 0.2, fmt("from the static start she stays: %.2g m off at most", e));
        }
    }
    {
        // not enough thrust: 4 x 50 kN against 300 kN for 200 s; the integral does not run away
        model m;
        m.gravity.setZero();
        m.add_body(ship(M, Vec3::Zero()));
        dp_settings s = strong(M);
        for(thruster &q : s.thr) q.Tmax = 5e4;
        auto &F = static_cast<steady_force&>(m.add_load(std::make_unique<steady_force>(Vec3(0.0, 3e5, 0.0), Vec3::Zero())));
        F.t1 = 200.0;
        auto &dp = static_cast<dynamic_positioning&>(m.add_load(std::make_unique<dynamic_positioning>(m, 0, s)));
        timeint ti;
        ti.initialize(m, 0.0);
        double e = 0.0, mi = 0.0, under = 0.0;
        run(m, ti, 0.0, 2500.0, 0.1, [&](double t) {const double y = m.body(0).x(1); e = std::max(e, y); under = std::min(under, y); if(t < 200.0) mi = std::max(mi, dp.missing().head<2>().norm());});
        check(e > 300.0 && mi > 9e4 && std::fabs(m.body(0).x(1)) < 1.0 && under > -10.0, fmt("overpowered: %.4g m off, %.3g N missing, back to %.2g m, %.3g m beyond", e, mi, m.body(0).x(1), under));
    }
    {
        // a thruster fails; a new set point at limited speed; restart bitwise
        auto build = [&](model &m)
        {
            m.gravity.setZero();
            m.add_body(ship(M, Vec3::Zero()));
            dp_settings s;
            s.M = Vec3(1.1*M, 1.7*M, 900*M);
            for(double x : {40.0, -40.0}) for(double y : {8.0, -8.0}) {
                s.thr.push_back(azimuth("t" + std::to_string(s.thr.size()), x, y, 3e5));
                s.thr.back().p(2) = 0.0;         // no heel: nothing rights the body here
            }
            s.thr[0].fail = 150.0;
            s.thr[2].forbidden = {{250*deg, 290*deg}};
            s.t = {0.0, 200.0, 400.0};
            s.sp = {Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 0.0), Vec3(80.0, 30.0, 40*deg)};
            s.w0 = 0.7;
            m.add_load(std::make_unique<steady_force>(Vec3(5e4, 1e5, 0.0), Vec3::Zero()));
            m.add_load(std::make_unique<dynamic_positioning>(m, 0, s));
        };
        model m;
        build(m);
        auto &dp = static_cast<dynamic_positioning&>(*m.load_list[1]);
        timeint ti;
        ti.initialize(m, 0.0);
        std::vector<double> v, w;
        double e = 0.0, vm = 0.0;
        run(m, ti, 0.0, 300.0, 0.1);
        dp.save_state(v); ti.save_state(w);
        const Vec3 x3 = m.body(0).x, v3 = m.body(0).v, w3 = m.body(0).w; const Mat3 R3 = m.body(0).R; const Vec3 a3 = m.body(0).vd, b3 = m.body(0).wd;
        run(m, ti, 300.0, 1400.0, 0.1, [&](double t) {vm = std::max(vm, m.body(0).v.norm()); if(t > 1100.0) e = std::max(e, (m.body(0).x - Vec3(80.0, 30.0, 0.0)).norm());});
        std::vector<double> c;
        dp.channel_values(m, 1400.0, c);
        check(e < 0.5 && std::fabs(std::atan2(m.body(0).R(1,0), m.body(0).R(0,0)) - 40*deg) < 0.01, fmt("a thruster lost, a new place and heading 85 m away: %.3g m off, at most %.3g m/s", e, vm));
        check(std::fabs(c[12]) < 1e-3 && dp.missing().head<2>().norm() < 1e3, fmt("the lost thruster gives %.2g N, missing %.2g N", c[12], dp.missing().head<2>().norm()));
        model q;
        build(q);
        auto &dq = static_cast<dynamic_positioning&>(*q.load_list[1]);
        rigid_body &B = q.bodies[0];
        B.x = x3; B.v = v3; B.w = w3; B.R = R3; B.vd = a3; B.wd = b3;
        size_t k = 0;
        bool ok = dq.load_state(v, k) && k==v.size();
        timeint tq;
        k = 0;
        ok = ok && tq.load_state(q, w, k);
        run(q, tq, 300.0, 1400.0, 0.1);
        check(ok && (q.body(0).x - m.body(0).x).norm()==0.0, fmt("restart: %.2g m off", (q.body(0).x - m.body(0).x).norm()));
    }
}

static void test_input()
{
    std::cout<<"input"<<std::endl;
    const std::string base = "gravity 0 0 0\nwind steady U 12 z_ref 10 direction 180\nbody ship mass 5e6 inertia 5e8 3e9 3e9 cog 0 0 0\nbody rig mass 1e7 inertia 1e9 1e9 1e9 cog 0 60 0 velocity 0.1 0 0\n"
        "linear6 h body ship point 0 0 0 k 0 0 1e8 1e9 1e10 0 c 0 0 1e7 1e8 1e9 0\nhull_wind w body ship length 90 area_front 350 area_side 900 type supply_vessel point 0 0 0 centroid 5 5\n"
        "thruster dp bow1 tunnel at 35 0 0 T_max 1.5e5 P_max 1e6\nthruster dp bow2 azimuth at 30 0 0 T_max 1.5e5 P_max 1e6 forbidden 80 100\n"
        "thruster dp port azimuth at -40 6 0 T_max 3e5 P_max 2e6\nthruster dp star propeller at -40 -6 0 T_max 3e5 rudder 30 P_max 2e6 loss 0.05\n";
    {
        std::ostringstream msg;
        coral_case c;
        c.msg_out = &msg;
        bool ok = true;
        std::string what;
        try {c.read_string(base + "dp dp body ship point 0 0 0 mass 5.5e6 8e6 4e9 periods 90 100 80 follow rig 0 0 0 heading 15 speed 0.3 0.5\noutput dt 1 file x.dat\ntime dt 0.1 end 10\n");}
        catch(const std::exception &e) {ok = false; what = e.what();}
        check(ok, "dp, thruster: read " + what);
        if(ok)
        {
            timeint ti(c.run.ti);
            ti.initialize(c.m, 0.0);
            run(c.m, ti, 0.0, 1500.0, 0.1);
            const Vec3 d = c.m.body(0).x - c.m.body(1).x + Vec3(0.0, 60.0, 0.0);       // the point of the rig that she started at
            check(std::hypot(d(0), d(1)) < 1.0, fmt("she follows the other body at 0.1 m/s: %.3g m off", std::hypot(d(0), d(1))));
            check(std::fabs(std::atan2(c.m.body(0).R(1,0), c.m.body(0).R(0,0)) - 15*deg) < 0.2*deg, "with the heading asked for");
        }
    }
    for(const char *l : {"dp dp body ship\n", "dp dp body ship mass 1 1 1 perods 1 1 1\n", "dp d2 body ship mass 1 1 1\n", "dp dp body nobody mass 1 1 1\n", "thruster x a azimuth at 0 0 0 T_max 1\n",
                         "thruster dp x azimuth at 0 0 0 T_max 0\ndp dp body ship mass 1 1 1\n", "dp dp body ship mass 1 1 1 setpoint 0 0 0 follow rig 0 0 0\n", "dp_capability dp\n"})
    {
        coral_case c;
        std::ostringstream msg;
        c.msg_out = &msg;
        bool threw = false;
        try {c.read_string(base + l);}
        catch(const std::exception&) {threw = true;}
        check(threw, std::string("refused: ") + std::string(l).substr(0, std::string(l).find('\n')));
    }
    {
        // a ship with a database that does not turn with her: a warning
        hydro_db db;
        db.resize(1, 2, 1); db.rho = 1025.0; db.g = 9.81; db.w = {0.5, 1.0};
        db.body[0].volume = 5e6/1025.0;
        for(int i=0; i<6; ++i) db.A[0](i,i) = db.A[1](i,i) = 1e6;
        db.write("/tmp/dp_test.chd");
        std::string got[2];
        for(int i=0; i<2; ++i)
        {
            std::ostringstream msg;
            coral_case c;
            c.msg_out = &msg;
            c.read_string(base + "hydro hs file dp_test.chd bodies ship no_radiation" + (i ? " ship_axes" : "") + "\ndp dp body ship periods 90 100 80\n", "/tmp");
            got[i] = msg.str();
        }
        check(got[0].find("without ship_axes") != std::string::npos && got[1].find("without ship_axes") == std::string::npos,
              "hydro without ship_axes: a warning, with it none");
    }
    {
        // the capability in wind alone: from ahead 1/2 rho A CX V^2 against all thrust ahead
        const std::string dir = "/tmp";
        std::ostringstream msg;
        coral_case c;
        c.msg_out = &msg;
        c.read_string("gravity 0 0 0\nwind steady U 1 z_ref 10\nbody ship mass 5e6 inertia 5e8 3e9 3e9\nhull_wind w body ship length 90 area_front 350 area_side 900 coefficients dp_test_c.dat point 0 0 0\n"
                      "thruster dp a azimuth at 40 0 -3 T_max 1e5\nthruster dp b azimuth at -40 0 -3 T_max 1e5\nthruster dp c azimuth at 0 0 -3 T_max 1e5\n"
                      "dp dp body ship mass 5e6 5e6 3e9\ndp_capability dp sea none step 45 V_max 80\n", dir);
        std::ifstream in(dir + "/dp_capability.dat");
        std::string l;
        std::vector<double> V, V1;
        std::vector<std::string> who;
        while(std::getline(in, l))
        {
            if(l[0]=='#') continue;
            std::istringstream s(l);
            double a, v, h, n, v1; std::string w;
            s >> a >> v >> h >> n >> v1 >> w;
            V.push_back(v); V1.push_back(v1); who.push_back(w);
        }
        const double v0 = std::sqrt(3e5/(0.5*1.225*350*0.8)), v90 = std::sqrt(3e5/(0.5*1.225*900*1.0));
        check(V.size()==8 && std::fabs(V[0]/v0 - 1.0) < 2e-3 && std::fabs(V[2]/v90 - 1.0) < 2e-3 && std::fabs(V[6]/v90 - 1.0) < 2e-3,
              fmt("capability in wind alone: %.4g (%.4g) m/s from ahead, %.4g (%.4g) from the side", V[0], v0, V[2], v90));
        // without the bow thruster the two others balance the side force only by the one amidships
        check(std::fabs(V1[2]/std::sqrt(1e5/(0.5*1.225*900)) - 1.0) < 2e-3 && who[2] != "c", fmt("after the loss of an end thruster %.4g m/s from the side", V1[2]));
        check(std::fabs(V1[0]/v0 - std::sqrt(2.0/3.0)) < 2e-3, fmt("from ahead %.4g m/s", V1[0]));
    }
}

int main()
{
    {
        std::ofstream o("/tmp/dp_test_c.dat");
        o<<"0 -0.8 0 0\n90 0 1 0\n180 0.8 0 0\n";
    }
    test_allocation();
    test_thruster();
    test_observer();
    test_ship();
    test_input();
    std::cout<<(nfail ? std::to_string(nfail) + " failed" : std::string("all passed"))<<std::endl;
    return nfail ? 1 : 0;
}
