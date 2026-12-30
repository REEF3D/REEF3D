// Standalone tests of REEF3D::CORAL for a ship moored at a berth (src/coral/): no MPI, no REEF3D.
// Build and run: ./coral_tests.sh (or as described in coral_test.cpp, with all folders except reef3d/ and app/)
//
// Tests: hawsers (coral_hawser): line and tail in series, pretension, a slipping brake, a constant-tension winch (dead
// band, drum speeds), parting, restart; fenders (coral_fender): the cone curve, berthing energy, the share lost on the way
// back, friction (stick, slide), a warning; ship sections (coral_ship_sections); the flow of a passing ship
// (coral_passing_ship): sources and sinks, the two-dimensional far field, walls, accelerations against time differences, the
// slender-body theory of Wang (1975) in deep water; the long-wave loads (coral_hull_flow) against the panel solver's
// excitation; a hull beside a quay (coral_panel_quay): the radiated energy against Haskind's relation, the wall far away
// from the body, its mean and slow drift forces against the exact solution of a pile beside a wall; the weights of hull_flow beside a quay (coral_panel_hull_quay): reciprocity, open water, an independent
// solution; the input keywords.
// Architect: Hans Bihs
#include"coral/core/coral_model.h"
#include"coral/core/coral_timeint.h"
#include"coral/core/coral_gravity.h"
#include"coral/core/coral_force.h"
#include"coral/core/coral_state.h"
#include"coral/aero/coral_hull_wind.h"
#include"coral/hydro/coral_hull_calm.h"
#include"coral/hydro/coral_hull_flow.h"
#include"coral/hydro/coral_hydro_load.h"
#include"coral/hydro/coral_passing_ship.h"
#include"coral/hydro/coral_radiation.h"
#include"coral/hydro/coral_waves.h"
#include"coral/io/coral_input.h"
#include"coral/panel/coral_panel_hull_quay.h"
#include"coral/panel/coral_panel_quay.h"
#include"coral/panel/coral_panel_solver.h"
#include"coral/structure/coral_fender.h"
#include"coral/structure/coral_hawser.h"
#include<algorithm>
#include<cmath>
#include<complex>
#include<cstdio>
#include<fstream>
#include<functional>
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
static rigid_body body(double mass, const Vec3 &x, const Vec3 &v=Vec3::Zero())
{
    rigid_body b;
    b.name = "ship";
    b.mass = mass;
    b.inertia = mass*Mat3::Identity();
    b.x = x;
    b.v = v;
    return b;
}
static void run(model &m, double t0, double t1, double h, const std::function<void(double)> &each)
{
    timeint ti;
    ti.initialize(m, t0);
    const int n = (int)std::lround((t1 - t0)/h);
    for(int i=0; i<n; ++i)
    {
        if(!ti.step(m, t0 + i*h, h)) {check(false, "step failed"); return;}
        each(t0 + (i + 1)*h);
    }
}

static void test_hawser()
{
    std::cout<<"hawsers"<<std::endl;
    // wire of 40 m, EA 60 MN, with a tail of 10 m, piecewise linear: in series
    hawser_settings s;
    s.line = rope_curve::linear(60.0e6);
    s.L_tail = 10.0;
    s.tail.e = {0.05, 0.15};
    s.tail.T = {0.1e6, 0.6e6};
    s.T_pre = 0.2e6;
    model m;
    m.gravity.setZero();
    m.add_body(body(1.0e12, Vec3::Zero()));
    hawser h(m, 0, Vec3::Zero(), -1, Vec3(50.0, 0.0, 0.0), s, "h");
    const double Lw = h.unstretched() - 10.0;
    double err = 0.0;
    for(double T : {0.02e6, 0.1e6, 0.35e6, 0.6e6, 0.9e6})
    {
        const double et = T <= 0.1e6 ? 0.05*T/0.1e6 : 0.05 + (T - 0.1e6)*0.1/0.5e6;
        const double L = Lw*(1.0 + T/60.0e6) + 10.0*(1.0 + et);
        err = std::max(err, std::fabs(h.elastic(L, Lw) - T)/T);
    }
    check(err < 1.0e-9 && std::fabs(h.tension(m, 0.0) - 0.2e6) < 1.0 && h.elastic(Lw + 9.99, Lw) == 0.0,
          fmt("line and tail in series: the tension of a length to %.0e, pretension %.0f N, slack below the unstretched length", err, h.tension(m, 0.0)));

    // a ship drifting off at 0.1 m/s (its mass so large that the line does not stop it): the brake renders at 0.5 MN
    {
        model q;
        q.gravity.setZero();
        q.add_body(body(1.0e14, Vec3::Zero(), Vec3(-0.1, 0.0, 0.0)));
        hawser_settings b = s;
        b.T_brake = 0.5e6;
        auto &l = static_cast<hawser&>(q.add_load(std::make_unique<hawser>(q, 0, Vec3::Zero(), -1, Vec3(50.0, 0.0, 0.0), b, "b")));
        double Tmax = 0.0;
        run(q, 0.0, 40.0, 0.1, [&](double t) {Tmax = std::max(Tmax, l.tension(q, t));});
        const double e = l.unstretched_for(54.0, 0.5e6) - l.unstretched_for(50.0, 0.2e6);
        check(std::fabs(Tmax - 0.5e6) < 1.0 && std::fabs(l.payout() - e) < 1.0e-5,
              fmt("the brake slips at %.0f N; %.4f m paid out after 4 m of drift (exact %.4f m)", Tmax, l.payout(), e));
        // and back by 1 m: the line paid out stays out, the tension falls along the elastic curve
        q.bodies[0].v = Vec3(0.1, 0.0, 0.0);
        run(q, 40.0, 50.0, 0.1, [](double) {});
        const double T = l.tension(q, 50.0), Te = l.elastic(53.0, l.unstretched() - 10.0);
        check(std::fabs(l.payout() - e) < 1.0e-5 && std::fabs(T - Te) < 50.0 && T < 0.4e6,
              fmt("moving back 1 m the drum holds and the tension falls to %.0f N", T));
        // restart in the middle
        std::vector<double> v;
        l.save_state(v);
        hawser l2(q, 0, Vec3::Zero(), -1, Vec3(50.0, 0.0, 0.0), b, "b");
        size_t k = 0;
        const bool ok = l2.load_state(v, k);
        check(ok && k == v.size() && l2.payout() == l.payout(), "the state of a hawser in a checkpoint");
    }
    // constant tension 0.2 MN +-10 %, drum 0.15 m/s in, 0.3 m/s out
    {
        hawser_settings c = s;
        c.T_set = 0.2e6;
        c.v_in = 0.15;
        c.v_out = 0.3;
        for(double V : {0.1, 0.5})
        {
            model q;
            q.gravity.setZero();
            q.add_body(body(1.0e14, Vec3::Zero(), Vec3(-V, 0.0, 0.0)));
            auto &l = static_cast<hawser&>(q.add_load(std::make_unique<hawser>(q, 0, Vec3::Zero(), -1, Vec3(50.0, 0.0, 0.0), c, "c")));
            double Tlast = 0.0, p0 = 0.0, p1 = 0.0;
            run(q, 0.0, 10.0, 0.05, [&](double t) {Tlast = l.tension(q, t); if(std::fabs(t - 5.0) < 0.01) p0 = l.payout(); p1 = l.payout();});
            const double rate = (p1 - p0)/5.0;
            if(V < 0.3)
                check(std::fabs(Tlast - 0.22e6) < 1.0 && std::fabs(rate - V) < 0.01*V,
                      fmt("constant tension: a ship moving off at %.1f m/s is followed at the upper edge of the band, %.0f N", V, Tlast));
            else
                check(Tlast > 0.3e6 && std::fabs(rate - 0.3) < 1.0e-9,
                      fmt("at %.1f m/s the drum pays out at its %.2f m/s and the tension rises (%.0f N)", V, rate, Tlast));
            q.bodies[0].v = Vec3(0.1, 0.0, 0.0);
            run(q, 10.0, 60.0, 0.05, [&](double t) {Tlast = l.tension(q, t);});
            if(V < 0.3)
                check(std::fabs(Tlast - 0.18e6) < 1.0, fmt("coming back it heaves in at the lower edge, %.0f N", Tlast));
        }
    }
    // parting
    {
        model q;
        std::ostringstream log;
        q.msg = &log;
        q.gravity.setZero();
        q.add_body(body(1.0e14, Vec3::Zero(), Vec3(-0.5, 0.0, 0.0)));
        hawser_settings b = s;
        b.T_break = 0.7e6;
        auto &l = static_cast<hawser&>(q.add_load(std::make_unique<hawser>(q, 0, Vec3::Zero(), -1, Vec3(50.0, 0.0, 0.0), b, "p")));
        double Tb = 0.0;
        run(q, 0.0, 10.0, 0.01, [&](double t) {if(!l.broken()) Tb = l.tension(q, t);});
        const double te = (l.unstretched_for(50.0, 0.2e6)*(1.0 + 0.7/60.0) + 10.0*(1.0 + 0.15 + 0.02) - 50.0)/0.5;
        check(l.broken() && std::fabs(l.time_broken() - te) < 0.011 && l.tension(q, 10.0) == 0.0 && log.str().find("p parted") != std::string::npos,
              fmt("it parts at its breaking load, t = %.2f s (exact %.3f s), last tension %.0f N", l.time_broken(), te, Tb));
    }
    bool threw = false;
    try {hawser_settings b = s; b.T_brake = 0.1e6; hawser x(m, 0, Vec3::Zero(), -1, Vec3(50.0, 0.0, 0.0), b, "x");}
    catch(const std::exception&) {threw = true;}
    check(threw, "a pretension above the brake's is refused");
}

static void test_fender()
{
    std::cout<<"fenders"<<std::endl;
    fender_settings s;
    s.height = 1.2;
    s.cone(1.5e6);
    const double Er = s.energy(s.d_rated);
    check(std::fabs(s.reaction(s.d_rated) - 1.5e6) < 1.0 && std::fabs(Er/(1.5e6*1.2) - 0.5314) < 1.0e-3,
          fmt("the generic cone: rated reaction %.0f N at %.3f m, energy %.4f R H", s.reaction(s.d_rated), s.d_rated, Er/(1.5e6*1.2)));

    // berthing: 30 000 t at 0.2 m/s on two fenders 40 m apart
    for(double loss : {0.0, 0.3})
    {
        s.loss = loss;
        model m;
        m.gravity.setZero();
        m.add_body(body(3.0e7, Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.15, 0.0)));
        fender *f[2];
        for(int i=0; i<2; ++i)
            f[i] = &static_cast<fender&>(m.add_load(std::make_unique<fender>(m, -1, Vec3(i ? 20.0 : -20.0, 10.0 + 1.2 + 0.3, 0.0), Vec3(0.0, -1.0, 0.0),
                                                    0, Vec3(0.0, 10.0, 0.0), s, "f")));
        double dmax = 0.0;
        run(m, 0.0, 40.0, 0.01, [&](double) {dmax = std::max(dmax, f[0]->evaluate(m).defl);});
        const double E = 0.25*3.0e7*0.15*0.15;                  // per fender
        const double v1 = -m.bodies[0].v(1);
        check(std::fabs(s.energy(dmax)/E - 1.0) < 5.0e-3 && std::fabs(v1/(0.15*std::sqrt(1.0 - loss)) - 1.0) < 1.0e-2,
              fmt("berthing with loss %.1f: deflection %.3f m, energy taken %.4f of the ship's, thrown back at %.4f m/s", loss, dmax, s.energy(dmax)/E, v1));
    }
    // friction: the ship pressed on by 1 MN and pulled along the quay
    s.loss = 0.0;
    s.mu = 0.3;
    s.k_shear = 2.0e6;
    for(double Fx : {0.2e6, 0.5e6})
    {
        model m;
        std::ostringstream log;
        m.msg = &log;
        m.gravity.setZero();
        m.add_body(body(1.0e7, Vec3::Zero()));
        auto &f = static_cast<fender&>(m.add_load(std::make_unique<fender>(m, -1, Vec3(0.0, 11.2, 0.0), Vec3(0.0, -1.0, 0.0), 0, Vec3(0.0, 10.0, 0.0), s, "f")));
        // damping for the settling
        class push : public load
        {
        public:
            double Fx;
            explicit push(double F) : Fx(F) {}
            std::string name() const override {return "push";}
            void eval(const model &q, double t, VecX &r) const override
            {
                const double a = std::min(1.0, t/20.0), b = t < 40.0 ? 0.0 : std::min(1.0, (t - 40.0)/20.0);
                q.add_force(r, 0, q.body(0).x + Vec3(0.0, 10.0, 0.0), Vec3(b*Fx, 1.0e6*a, 0.0) - 8.0e6*q.body(0).v);
                q.add_moment(r, 0, -1.0e9*q.body(0).omega_global() - 1.0e12*Vec3(0.0, 0.0, q.body(0).R(1,0)));
            }
        };
        m.add_load(std::make_unique<push>(Fx));
        double x60 = 0.0, x100 = 0.0;
        run(m, 0.0, 140.0, 0.02, [&](double t) {if(std::fabs(t - 100.0) < 0.01) x60 = m.bodies[0].x(0); x100 = m.bodies[0].x(0);});
        const double R = f.evaluate(m).R, Ft = f.evaluate(m).Ft.norm(), v = m.bodies[0].v(0);
        if(Fx < 0.3e6)
            check(std::fabs(x100 - Fx/2.0e6) < 1.0e-3 && std::fabs(x100 - x60) < 1.0e-4,
                  fmt("below mu R the ship's side sticks: %.4f m of shear (F/k_s %.4f m)", x100, Fx/2.0e6));
        else
            check(std::fabs(Ft - 0.3*R) < 1.0 && std::fabs(v - (Fx - 0.3*R)/8.0e6) < 2.0e-4,
                  fmt("above it slides: friction %.0f N = mu R, %.4f m/s along the quay", Ft, v));
    }
    // too fast: the warning once, and the state
    {
        model m;
        std::ostringstream log;
        m.msg = &log;
        m.gravity.setZero();
        m.add_body(body(3.0e7, Vec3::Zero(), Vec3(0.0, 0.4, 0.0)));
        auto &f = static_cast<fender&>(m.add_load(std::make_unique<fender>(m, -1, Vec3(0.0, 11.2, 0.0), Vec3(0.0, -1.0, 0.0), 0, Vec3(0.0, 10.0, 0.0), s, "hard")));
        run(m, 0.0, 6.0, 0.01, [](double) {});
        const std::string l = log.str();
        std::vector<double> v;
        f.save_state(v);
        fender g(m, -1, Vec3(0.0, 11.2, 0.0), Vec3(0.0, -1.0, 0.0), 0, Vec3(0.0, 10.0, 0.0), s, "hard");
        size_t k = 0;
        const bool ok = g.load_state(v, k);
        check(l.find("hard beyond its rated deflection") != std::string::npos && l.find("beyond", l.find("beyond") + 6) == std::string::npos
              && ok && k == v.size() && g.max_deflection() == f.max_deflection(), "beyond the rated deflection: one warning; the state in a checkpoint");
    }
}

static void test_passing()
{
    std::cout<<"passing ships"<<std::endl;
    const ship_sections h1 = ship_sections::simple(200.0, 30.0, 10.0, 0.8, 40), h2 = ship_sections::simple(200.0, 30.0, 10.0, 0.55, 80);
    check(std::fabs(h1.volume()/(0.8*200.0*30.0*10.0) - 1.0) < 1.0e-12 && std::fabs(h2.volume()/(0.55*200.0*30.0*10.0) - 1.0) < 1.0e-12,
          "sections from the main dimensions: the volume is Cb L B T");

    const double g = 9.81, h = 15.0, V = 4.0;
    passing_ship s;
    s.name = "p";
    s.hull = h1;
    s.heading = 0.3;
    s.speed = V;
    passing_ship_flow f(h, g);
    f.add_ship(s);
    // the flux of the depth-averaged flow through a circle around the bow only: the water the bow pushes aside, V S_max
    Vec3 c = f.position(0, 0.0) + 100.0*Vec3(std::cos(0.3), std::sin(0.3), 0.0);
    double Q = 0.0;
    const double beta = std::sqrt(1.0 - V*V/(g*h));
    for(int i=0; i<720; ++i)
    {
        const double a = 2.0*M_PI*(i + 0.5)/720.0;
        const Vec3 n(std::cos(a), std::sin(a), 0.0);
        for(int k=0; k<30; ++k)
        {
            const double z = -h*(k + 0.5)/30.0;
            Vec3 u, du;
            double p;
            f.kinematics(c + 95.0*n + Vec3(0.0, 0.0, z), 0.0, u, du, p);
            // the mass balance of the long wave: div(h u) = -d eta/dt; without it (rigid lid) the flux of beta^2 u_s, u_r
            const Vec3 t(std::cos(0.3), std::sin(0.3), 0.0);
            const Vec3 w = u - (1.0 - beta*beta)*u.dot(t)*t;
            Q += w.dot(n)*95.0*2.0*M_PI/720.0*h/30.0;
        }
    }
    check(std::fabs(Q/(V*300.0) - 1.0) < 0.01, fmt("the flow out of the bow region: %.1f m3/s of V S = %.1f", Q, V*300.0));
    // accelerations and elevation against differences in time and Bernoulli
    double ea = 0.0, amax = 0.0;
    for(double x : {-150.0, 0.0, 80.0, 190.0})
        for(double y : {40.0, -90.0})
        {
            Vec3 u, du, u1, u2, d;
            double p;
            f.kinematics(Vec3(x, y, -5.0), 3.0, u, du, p);
            f.kinematics(Vec3(x, y, -5.0), 3.01, u2, d, p);
            f.kinematics(Vec3(x, y, -5.0), 2.99, u1, d, p);
            ea = std::max(ea, (du - (u2 - u1)/0.02).norm());
            amax = std::max(amax, du.norm());
        }
    check(ea < 1.0e-5*amax, fmt("the acceleration is the time derivative of the velocity (%.1e)", ea/amax));
    // a quay: no flow through it, the elevation there twice the open water's to first order
    {
        passing_ship_flow w(h, g), w2(h, g), o(h, g);
        passing_ship q = s;
        q.heading = 0.0;
        w.add_ship(q); w2.add_ship(q); o.add_ship(q);
        flow_wall a;
        a.p = Vec3(0.0, 80.0, 0.0);
        w.add_wall(a);
        w2.add_wall(a);
        flow_wall b;
        b.p = Vec3(0.0, -120.0, 0.0);
        w2.add_wall(b);
        double vn = 0.0, vn2 = 0.0, umax = 0.0;
        for(double x : {-120.0, -30.0, 60.0, 140.0})
        {
            Vec3 u, du;
            double p;
            w.kinematics(Vec3(x, 80.0, -5.0), 0.0, u, du, p);
            vn = std::max(vn, std::fabs(u(1)));
            umax = std::max(umax, u.norm());
            w2.kinematics(Vec3(x, 80.0, -5.0), 0.0, u, du, p);
            vn2 = std::max(vn2, std::fabs(u(1)));
            w2.kinematics(Vec3(x, -120.0, -5.0), 0.0, u, du, p);
            vn2 = std::max(vn2, std::fabs(u(1)));
        }
        const double r = w.elevation(0.0, 80.0, 0.0)/o.elevation(0.0, 80.0, 0.0);
        check(vn < 1.0e-12 && vn2 < 0.02*umax && r > 1.9 && r < 2.3,
              fmt("a quay: no flow through it (two parallel walls: %.1e of the flow), the drawdown there %.2f times the open water's", vn2/umax, r));
    }
    // Wang's slender-body theory in deep water, circular sections (c22 = 1): the surge and sway forces on the moored ship
    // X = rho V^2/(2 pi) int S1' int S2' (x2 - x1 + xi)/[(x2 - x1 + xi)^2 + eta^2]^(3/2),
    // Y = rho V^2 eta/pi int S1' int S2' /[..]^(3/2)      (xi: the passing ship's position, eta the distance)
    {
        const double L = 200.0, T = 4.0, B = 12.0, eta = 100.0, V2 = 1.0;
        ship_sections a = ship_sections::simple(L, B, T, 0.8, 100);
        passing_ship q;
        q.hull = a;
        q.name = "w";
        q.speed = V2;
        q.p0 = Vec3(0.0, eta, 0.0);
        auto fl = std::make_shared<passing_ship_flow>(4000.0, g);
        fl->add_ship(q);
        model m;
        m.add_body(body(1.0e7, Vec3::Zero()));
        hull_flow_settings hs;
        hs.c22 = 1.0;
        hull_flow lf(m, 0, a, Vec3::Zero(), 0.0, fl, hs, "f");
        std::vector<double> x(101), dS(101);
        for(int i=0; i<=100; ++i)
        {
            x[i] = -100.0 + 2.0*i;
            dS[i] = (i < 100 ? a.S[i] : 0.0) - (i > 0 ? a.S[i-1] : 0.0);
        }
        double ex = 0.0, ey = 0.0, Xm = 0.0, Ym = 0.0;
        for(double xi = -400.0; xi <= 400.0; xi += 20.0)
        {
            double X = 0.0, Y = 0.0;
            for(int i=0; i<=100; ++i)
                for(int j=0; j<=100; ++j)
                {
                    const double d = x[j] - x[i] + xi, r3 = std::pow(d*d + eta*eta, 1.5);
                    X += dS[i]*dS[j]*d/r3;
                    Y += dS[i]*dS[j]*eta/r3;
                }
            X *= 1025.0*V2*V2/(2.0*M_PI);
            Y *= 1025.0*V2*V2/M_PI;
            const Vec6 F = lf.wave_load(xi/V2);
            ex = std::max(ex, std::fabs(F(0) - X));
            ey = std::max(ey, std::fabs(F(1) - Y));
            Xm = std::max(Xm, std::fabs(X));
            Ym = std::max(Ym, std::fabs(Y));
        }
        check(ex < 0.02*Xm && ey < 0.03*Ym,
              fmt("Wang's theory in deep water over the whole passage: surge within %.1f %%, sway within %.1f %% of the peaks (%.0f, %.0f N)",
                  100.0*ex/Xm, 100.0*ey/Ym, Xm, Ym));
    }
    bool threw = false;
    try {passing_ship q = s; q.speed = 12.0; passing_ship_flow x(h, g); x.add_ship(q);}
    catch(const std::exception&) {threw = true;}
    check(threw, "a critical speed is refused");
}

static void test_hull_flow()
{
    std::cout<<"long-wave loads on a hull"<<std::endl;
    // a box hull 120 x 16 x 6 m in 9 m of water: the strips against the panel solver's excitation, waves of 1 to 6 lengths
    const double L = 120.0, B = 16.0, T = 6.0, h = 9.0;
    panel_mesh pm;
    pm.append(panel_mesh::box(L, B, T, 30, 6, 4), 0);
    panel_options po;
    po.depth = h;
    po.verbose = false;
    po.ainf = false;
    std::vector<double> lam = {720.0, 360.0, 180.0};
    for(double l : lam)
    {
        const double k = 2.0*M_PI/l;
        po.w.push_back(std::sqrt(9.81*k*std::tanh(k*h)));
    }
    std::sort(po.w.begin(), po.w.end());
    po.beta = {0.0, 45.0*M_PI/180.0, 90.0*M_PI/180.0};
    const hydro_db db = panel_solver(pm, po).solve();
    const double V = L*B*T;
    hull_flow_settings s;                                   // the added mass of the longest wave
    s.c22 = db.A[0](1,1)/(1025.0*V);
    s.c11 = db.A[0](0,0)/(1025.0*V);
    s.c66 = db.A[0](5,5)/(1025.0*V*L*L/12.0);
    s.z22 = -db.A[0](3,1)/db.A[0](1,1);
    ship_sections hull = ship_sections::simple(L, B, T, 1.0, 40);
    model m;
    m.add_body(body(1.0e7, Vec3::Zero()));
    const char *dof[] = {"surge", "sway", "heave", "roll", "pitch", "yaw"};
    double worst[2][6] = {{0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0}};          // wave length >= 3 L, 1.5 L
    for(size_t k=0; k<po.w.size(); ++k)
        for(size_t j=0; j<po.beta.size(); ++j)
        {
            auto w = std::make_shared<wave_field>(h);
            w->add_component(1.0, po.w[k], po.beta[j]);
            hull_flow f(m, 0, hull, Vec3::Zero(), 0.0, w, s, "f");
            const Vec6 a = f.wave_load(0.0), b = f.wave_load(0.5*M_PI/po.w[k]);
            for(int d=0; d<6; ++d)
            {
                double ref = 0.0;                   // the largest of this mode over the headings
                for(size_t q=0; q<po.beta.size(); ++q)
                    ref = std::max(ref, std::abs(db.X[k][q](d)));
                double &e = worst[k < 2 ? 0 : 1][d];
                e = std::max(e, std::abs(std::complex<double>(a(d), -b(d)) - db.X[k][j](d))/ref);
            }
        }
    for(int r=0; r<2; ++r)
    {
        std::string t = std::string("waves of ") + (r ? "1.5 L" : "3 and 6 L") + ", 0, 45, 90 deg, against the panel solver (amplitude and phase):";
        bool ok = true;
        for(int d=0; d<6; ++d)
        {
            t += fmt(" %.0f %%", 100.0*worst[r][d]) + " " + dof[d];
            ok = ok && worst[r][d] < (r ? 0.5 : (d == 3 ? 0.35 : 0.2));
        }
        check(ok, t);
    }

    // a steady current across and along: the drag, and the damping of the ship's own motion
    class steady : public wave_kinematics
    {
    public:
        double elevation(double, double, double) const override {return 0.0;}
        void kinematics(const Vec3&, double, Vec3 &u, Vec3 &du, double &p) const override {u = Vec3(1.0, 0.5, 0.0); du.setZero(); p = 0.0;}
    };
    hull_flow f(m, 0, hull, Vec3::Zero(), 0.5*M_PI, std::make_shared<steady>(), s, "f");       // bow along +y
    const Vec6 F = f.viscous_load(m, 0.0);
    const double Fy = -0.5*1025.0*1.0*T*L, Fx = 0.5*1025.0*0.004*(B + 2.0*T)*L*0.25;
    VecX g = VecX::Zero(6);
    f.eval(m, 0.0, g);
    m.bodies[0].v = Vec3(1.0, 0.5, 0.0);
    const Vec6 F0 = f.viscous_load(m, 0.0);
    check(std::fabs(F(1)/Fy - 1.0) < 1.0e-12 && std::fabs(F(0)/Fx - 1.0) < 1.0e-12 && std::fabs(g(0) + Fy) < 1.0e-6 && std::fabs(g(1) - Fx) < 1.0e-6
          && F0.norm() < 1.0e-9, fmt("a current on a ship across it: %.0f N across, %.0f N along; none when she drifts with it", -F(1), F(0)));
}

static void test_quay()
{
    std::cout<<"a hull beside a quay (panel solver)"<<std::endl;
    const double h = 20.0;
    panel_options po;
    po.depth = h;
    po.verbose = false;
    po.ainf = false;
    po.w = {0.3, 0.6};
    const int nb = 36;
    for(int i=0; i<nb; ++i) po.beta.push_back(M_PI*(i + 0.5)/nb);         // the waves come from the water side
    // the radiated energy of a hemisphere of 10 m radius, 5 m off the quay: B_ii = k/(8 pi rho g cg) int_0^pi |X_i|^2 dbeta
    // over the half plane of the waves
    {
        panel_mesh ps;
        ps.append(panel_mesh::sphere(10.0, 0.0, 36, 9), 0);
        const hydro_db d = solve_beside_quay(ps, po, 15.0, false);
        double worst = 0.0;
        for(size_t k=0; k<po.w.size(); ++k)
            for(int i=0; i<3; ++i)
            {
                const double w = po.w[k], kw = wave_field::wavenumber(w, h, 9.81), cg = 0.5*w/kw*(1.0 + 2.0*kw*h/std::sinh(2.0*kw*h));
                double I = 0.0;
                for(int j=0; j<nb; ++j) I += std::norm(d.X[k][j](i))*M_PI/nb;
                worst = std::max(worst, std::fabs(kw/(8.0*M_PI*1025.0*9.81*cg)*I/d.B[k](i,i) - 1.0));
            }
        check(worst < 0.05, fmt("a hemisphere: damping against Haskind's relation over the half plane within %.1f %% (surge, sway, heave)", 100.0*worst));
    }
    panel_mesh pm;
    pm.append(panel_mesh::box(80.0, 14.0, 6.0, 16, 4, 3), 0);
    po.w = {0.2};
    po.depth = 12.0;
    po.beta = {0.5*M_PI, 0.0};
    const hydro_db d = solve_beside_quay(pm, po, 11.0, false);
    // a long wave onto the quay: the standing wave lifts the ship twice as much as the incident wave's height says
    const double lift = std::abs(d.X[0][0](2))/(1025.0*9.81*80.0*14.0);
    check(lift > 1.6 && lift < 2.05, fmt("a long wave onto the quay lifts her with %.2f rho g a A_wp (2: the standing wave)", lift));
    // symmetry of A and B, and the sway added mass beside the quay against open water
    const hydro_db o = panel_solver(pm, po).solve();
    const double as = (d.A[0] - d.A[0].transpose()).norm()/d.A[0].norm();
    check(as < 0.02 && std::fabs(d.C(2,2)/o.C(2,2) - 1.0) < 1.0e-9 && d.A[0](1,1) > 1.05*o.A[0](1,1),
          fmt("A symmetric (%.1e); sway added mass %.2f of open water's 4 m off the quay", as, d.A[0](1,1)/o.A[0](1,1)));
    bool threw = false;
    try {solve_beside_quay(pm, po, 3.0, false);}
    catch(const std::exception&) {threw = true;}
    check(threw, "a quay through the hull is refused");
}

// mean and slow drift beside a quay: a pile of 1 m radius on the bed (3 m of water) 2 m from the wall against the exact solution
// (multiple scattering between the pile and its image, pressure and waterline integrated; CORAL/validation/144, pile_wall.py)
static void test_quay_drift()
{
    std::cout<<"drift forces beside a quay (panel solver)"<<std::endl;
    typedef std::complex<double> cplx;
    const double d = M_PI/180.0;
    panel_mesh pm;
    pm.append(panel_mesh::cylinder(1.0, 3.0, 24, 6, 1, false), 0);
    panel_options po;
    po.depth = 3.0;
    po.verbose = false;
    po.ainf = false;
    po.w = {1.75, 2.0};
    po.beta = {40.0*d, 70.0*d};
    po.drift = 1;
    po.qtf = true;
    const hydro_db q = solve_beside_quay(pm, po, 2.0, false);
    struct ex {int k, l, i, j; cplx x, y;};
    const ex E[] = {{1, 1, 0, 0, {7724.4, 0.0}, {-3886.7, 0.0}}, {1, 0, 0, 0, {7503.8, 288.4}, {-2549.5, 667.9}}, {1, 0, 0, 1, {3325.8, 452.0}, {-12326.6, -2838.2}}};
    double worst = 0.0;
    for(const ex &e : E)
    {
        const VecXc &T = q.qtf_at(e.k, e.l, e.i, e.j);
        worst = std::max(worst, std::sqrt((std::norm(T(0) - e.x) + std::norm(T(1) - e.y))/(std::norm(e.x) + std::norm(e.y))));
    }
    const VecXc &t = q.qtf_at(1, 0, 0, 1), &c = q.qtf_at(0, 1, 1, 0);
    check(worst < 0.17, fmt("a pile 2 m from the wall: mean drift and QTF (two frequencies, two headings) within %.0f %% of the exact solution, amplitude and phase", 100.0*worst));
    check((t - c.conjugate()).norm() < 1.0e-9*t.norm() && q.has_drift && std::fabs(q.D[1][0](1) - q.qtf_at(1, 1, 0, 0)(1).real()) < 1.0e-9*std::fabs(q.D[1][0](1)),
          "T(w2, w1, b2, b1) = conj T(w1, w2, b1, b2), its diagonal is the mean drift");

    // a free hemisphere, waves along the quay: the near field against the momentum through a surface round it (two-body problem)
    const double y0 = 8.0, V = 2.0/3.0*M_PI*125.0;
    panel_mesh ps, pp;
    ps.append(panel_mesh::sphere(5.0, 0.0, 24, 6), 0);
    pp.append(ps, 0, 1.0, 0.0, Vec3(0.0, -y0, 0.0));
    pp.append(ps, 1, 1.0, 0.0, Vec3(0.0, y0, 0.0));
    panel_options o;
    o.depth = 12.0;
    o.verbose = false;
    o.ainf = false;
    o.w = {1.4};
    o.beta = {0.0};
    o.drift = 2;
    o.mass = {1025.0*V};
    o.cog = {Vec3(0.5, 0.3, -2.0)};                                     // off the middle: all six motions coupled
    Mat3 I = 8.0*Mat3::Identity();
    I(0,2) = I(2,0) = 1.0;
    o.inertia = {1025.0*V*I};
    o.ref = {Vec3::Zero()};
    const hydro_db f = solve_beside_quay(ps, o, y0, false);
    panel_options oo = o;
    oo.drift_method = 3;
    const Mat3 S = Vec3(1.0, -1.0, 1.0).asDiagonal();
    oo.cog = {o.cog[0] - Vec3(0.0, y0, 0.0), S*(o.cog[0] - Vec3(0.0, y0, 0.0))};
    oo.mass = {o.mass[0], o.mass[0]};
    oo.inertia = {o.inertia[0], S*o.inertia[0]*S};
    oo.ref = {Vec3(0.0, -y0, 0.0), Vec3(0.0, y0, 0.0)};
    const hydro_db g = panel_solver(pp, oo).solve();
    // along the quay the incident and the reflected wave are one: twice the amplitude, four times the drift
    const double a = std::hypot(f.D[0][0](0) - 4.0*g.D[0][0](0), f.D[0][0](1) - 4.0*g.D[0][0](1))/std::hypot(f.D[0][0](0), f.D[0][0](1));
    check(a < 0.1, fmt("a free body, waves along the quay: near field %.0f and %.0f N/m2 (surge, sway), ", f.D[0][0](0), f.D[0][0](1))
          + fmt("momentum round the body %.0f and %.0f", 4.0*g.D[0][0](0), 4.0*g.D[0][0](1)));

    // the same with the quay on the other side: the mirror image
    panel_options om = o;
    om.cog = {S*o.cog[0]};
    om.inertia = {S*o.inertia[0]*S};
    om.beta = {-0.7};
    o.beta = {0.7};
    const hydro_db m1 = solve_beside_quay(ps, o, y0, false), m2 = solve_beside_quay(ps, om, -y0, false);
    double e = 0.0;
    for(int i=0; i<6; ++i) e = std::max(e, std::fabs(m1.D[0][0](i) - (i%2 ? -1.0 : 1.0)*m2.D[0][0](i)));
    check(e < 1.0e-6*m1.D[0][0].norm(), fmt("a free body and the quay on the other side: the mirror image (%.1e)", e/m1.D[0][0].norm()));

    // a damping lid in the gap: a barge 1.5 m off the quay against the full two-body problem with the lid across the plane of the
    // wall; without damping the lid changes nothing; the drift forces with it
    {
        panel_mesh b, c, q, r;
        b.append(panel_mesh::box(30.0, 8.0, 3.0, 12, 4, 3), 0);
        q.append(b, 0); q.add_gap_lid(-15.0, 15.0, 4.0, 5.5, 0.1, 12, 3);
        r.append(b, 0); r.add_gap_lid(-15.0, 15.0, 4.0, 5.5, 0.0, 12, 3);
        c.append(b, 0, 1.0, 0.0, Vec3(0.0, -5.5, 0.0));
        c.append(b, 1, 1.0, 0.0, Vec3(0.0, 5.5, 0.0));
        c.add_gap_lid(-15.0, 15.0, -1.5, 1.5, 0.1, 12, 6);
        panel_options g1;
        g1.depth = 10.0; g1.verbose = false; g1.ainf = false; g1.drift = 1;
        g1.w = {0.8, 0.95, 1.1, 1.25};
        g1.beta = {0.5*M_PI};
        const std::string f1 = "berth_gap_1.dat", f2 = "berth_gap_2.dat";
        const hydro_db a0 = solve_beside_quay(b, g1, 5.5, false), a1 = solve_beside_quay(r, g1, 5.5, false, f1),
                       a2 = solve_beside_quay(q, g1, 5.5, false, f2);
        panel_options g2 = g1;
        g2.beta = {0.5*M_PI, -0.5*M_PI};
        g2.ref = {Vec3(0.0, -5.5, 0.0), Vec3(0.0, 5.5, 0.0)};
        const hydro_db a3 = panel_solver(c, g2).solve();
        double same = 0.0, pair = 0.0, x0 = 0.0, x2 = 0.0, d0 = 0.0, d2 = 0.0;
        for(int k=0; k<4; ++k)
        {
            same = std::max(same, (a1.X[k][0] - a0.X[k][0]).norm()/a0.X[k][0].norm());
            same = std::max(same, (a1.D[k][0] - a0.D[k][0]).norm()/a0.D[k][0].norm());
            pair = std::max(pair, std::fabs(std::abs(a2.X[k][0](1)) - std::abs(a3.X[k][0](1) + a3.X[k][1](1)))/std::abs(a2.X[k][0](1)));
            x0 = std::max(x0, std::abs(a0.X[k][0](1))); x2 = std::max(x2, std::abs(a2.X[k][0](1)));
            d0 = std::max(d0, std::fabs(a0.D[k][0](1))); d2 = std::max(d2, std::fabs(a2.D[k][0](1)));
        }
        double e1 = 0.0, e2 = 0.0, y[5];
        int n1 = 0;
        for(const std::string &f : {f1, f2})
        {
            std::ifstream in(f);
            std::string l;
            while(std::getline(in, l))
                if(l[0] != '#' && std::sscanf(l.c_str(), "%lf %lf %lf %lf %lf", y, y+1, y+2, y+3, y+4) == 5)
                    {double &e3 = f == f1 ? e1 : e2; e3 = std::max(e3, y[2]); ++n1;}
            std::remove(f.c_str());
        }
        check(same < 1.0e-9 && pair < 1.0e-6, fmt("a damping lid between hull and quay: no change with epsilon 0 (%.1e), the two-body problem with the lid across the wall (%.1e)", same, pair));
        check(n1 == 8 && e2 < 0.8*e1 && x2 < 0.95*x0 && d2 < 0.95*d0, fmt("epsilon 0.1 at the resonance: elevation in the gap %.2f to %.2f, ", e1, e2)
              + fmt("sway force to %.2f, ", x2/x0) + fmt("mean drift to %.2f of the undamped", d2/d0));
    }
    bool threw = false;
    o.qtf = o.qtf_potential = true;
    try {solve_beside_quay(ps, o, y0, false);}
    catch(const std::exception&) {threw = true;}
    check(threw, "the second-order potential beside a quay is refused");
}

static void test_hull_quay()
{
    std::cout<<"hull_flow beside a quay"<<std::endl;
    panel_mesh pm;
    pm.append(panel_mesh::box(100.0, 24.0, 10.0, 20, 8, 4), 0);
    std::vector<double> x;
    for(int i=0; i<20; ++i) x.push_back(-47.5 + 5.0*i);
    auto sum = [](const std::vector<double> &v) {double s = 0.0; for(double q : v) s += q; return s;};
    const quay_weights q = hull_beside_quay(pm, 15.0, -14.0, x, 5.0);
    // the same box, depth and quay in CORAL/validation/110 (tools/panch.c): A11, A22, A66 and the sway of the water at rest at the quay
    check(std::fabs(q.A[0]/9206.73 - 1.0) < 1.0e-3 && std::fabs(q.A[1]/66354.4 - 1.0) < 1.0e-3 && std::fabs(q.A[2]/3.4497e7 - 1.0) < 1.0e-3
          && std::fabs(sum(q.v[1])/23771.6 - 1.0) < 2.0e-3,
          fmt("2 m off the quay: water at rest there meets %.3f of the sway added mass of %.0f m3", sum(q.v[1])/q.A[1], q.A[1]));
    // surge: the flow along the ship meets her own added mass; the quay on the other side: the mirror image
    const quay_weights m = hull_beside_quay(pm, 15.0, 14.0, x, 5.0);
    double e = std::fabs(sum(q.u[0])/q.A[0] - 1.0), a = 0.0;
    for(int i=0; i<20; ++i)
    {
        e = std::max({e, std::fabs(m.v[1][i] - q.v[1][i])/q.A[1], std::fabs(m.u[1][i] + q.u[1][i])/q.A[1]});
        a = std::max(a, std::fabs(q.u[1][i])/q.A[1]);
    }
    check(e < 1.0e-6 && a > 0.01, fmt("surge and the mirrored quay (%.1e); the flow along the ship takes part in the sway", e));
    // the quay far away: open water
    const quay_weights o = hull_beside_quay(pm, 15.0, -4000.0, x, 5.0);
    double c = 0.0;
    for(int i=0; i<20; ++i) c = std::max({c, std::fabs(o.u[1][i])/o.A[1], std::fabs(o.u[2][i] - o.u[2][19-i])/o.A[2]});
    check(std::fabs(sum(o.v[1])/o.A[1] - 1.0) < 1.0e-3 && c < 1.0e-3, fmt("far from the quay all of the sway added mass (%.4f), no share of the surge (%.1e)", sum(o.v[1])/o.A[1], c));
    bool threw = false;
    try {hull_beside_quay(pm, 15.0, -11.0, x, 5.0);}
    catch(const std::exception&) {threw = true;}
    check(threw, "a quay inside of the ship is refused");
}

static void test_input()
{
    std::cout<<"input"<<std::endl;
    const std::string base =
        "rho 1025\nwaves depth 12\n"
        "body ship mass 2.46e7 inertia 1e9 2e10 2e10 cog 0 0 -1\n"
        "hydro h panel box 100 24 10 10 3 2 frequencies 0.1 0.5 2 bodies ship no_excitation\n";
    coral_case c;
    std::ostringstream log;
    c.msg_out = &log;
    c.read_string(base +
        "time dt 0.1 end 60\n"
        "passing_ship p length 150 beam 25 draft 9 cb 0.8 from -300 80 speed 5\n"
        "flow_wall 0 -14 normal 0 1\n"
        "hull_flow flow body ship length 100 beam 24 draft 10 cb 1 hydro h\n"
        "hawser bow a ship 45 12 8 b ground 70 -20 4 EA 3e7 MBL 1.1e6 tail 11 tail_EA 6e6 pretension 1e5 brake 6.6e5\n"
        "hawser auto a ship -45 12 8 b ground -70 -20 4 EA 3e7 constant_tension 1e5 band 0.2 winch_speed 0.1 0.2\n"
        "fender f1 at 30 -13.2 2 direction 0 1 0 height 1.2 ship ship cone 1.2e6 loss 0.2 friction 0.2\n"
        "fender f2 at -30 -13.2 2 direction 0 1 0 height 1.2 ship ship linear 2e6\n");
    const hawser *hb = nullptr, *ha = nullptr;
    const fender *f1 = nullptr;
    const hull_flow *hf = nullptr;
    for(const auto &l : c.m.load_list)
    {
        if(l->name() == "bow") hb = dynamic_cast<const hawser*>(l.get());
        if(l->name() == "auto") ha = dynamic_cast<const hawser*>(l.get());
        if(l->name() == "f1") f1 = dynamic_cast<const fender*>(l.get());
        if(l->name() == "flow") hf = dynamic_cast<const hull_flow*>(l.get());
    }
    check(hb && ha && f1 && hf && hb->settings().T_break == 1.1e6 && hb->settings().L_tail == 11.0 && hb->settings().T_brake == 6.6e5
          && std::fabs(hb->tension(c.m, 0.0) - 1.0e5) < 1.0e-3 && ha->settings().T_set == 1.0e5 && ha->settings().v_out == 0.2
          && ha->settings().T_break == 0.0 && f1->settings().mu == 0.2 && std::fabs(f1->settings().k_shear - 0.2*0.19*1.2e6/0.06) < 1.0
          && log.str().find("added mass coefficients") != std::string::npos, "hawser, fender, passing_ship, flow_wall and hull_flow with their numbers");
    // the moored ship while the other one passes: she stays at her berth
    timeint ti;
    ti.initialize(c.m, 0.0);
    double ymax = 0.0, Fmax = 0.0;
    bool ok = true;
    for(int i=0; i<600 && ok; ++i)
    {
        ok = ti.step(c.m, 0.1*i, 0.1);
        ymax = std::max(ymax, c.m.bodies[0].x.head<2>().norm());
        Fmax = std::max(Fmax, std::fabs(hf->wave_load(0.1*(i + 1))(0)));
    }
    check(ok && ymax > 1.0e-3 && ymax < 5.0 && Fmax > 1.0e4, fmt("a passage: %.0f kN of surge force, the ship moves %.2f m", 1.0e-3*Fmax, ymax));
    auto refused = [&](const std::string &line, const std::string &word)
    {
        coral_case q;
        std::ostringstream l;
        q.msg_out = &l;
        q.check_only = true;
        try {q.read_string(base + line + "\n");}
        catch(const std::exception &e) {const std::string w = e.what(); return w.find("line 5") != std::string::npos && w.find(word) != std::string::npos;}
        return false;
    };
    check(refused("hawser x a ship 0 0 0 b ground 10 0 0", "EA") && refused("hawser x a ship 0 0 0 b ground 10 0 0 EA 1e6 L0 9 pretension 1", "both")
          && refused("fender x at 0 -13 0 direction 0 1 0 height 1 ship ship", "one of") && refused("fender x at 0 -13 0 direction 0 1 0 height 1 ship boat linear 1", "boat")
          && refused("hull_flow x body ship length 100 beam 24 draft 10 added_mass 2", "needs") && refused("passing_ship x length 100 beam 20 draft 8 speed 3", "from")
          && refused("flow_wall 0 0 normal 0 1", "passing_ship"), "errors that name the line");
}

static void test_memory()
{
    std::cout<<"memory of the sway and of the radiation"<<std::endl;
    // beam seas on a box hull 120 x 16 x 6 m in 18 m of water, waves of 1.5 and 1 ship lengths: the sway force with the
    // memory against the panel solver's excitation
    std::string db;
    double err[2][2];
    double phase = 0.0;
    for(int q=0; q<2; ++q)
        for(int mem=0; mem<2; ++mem)
        {
            const double k = 2.0*M_PI/(q ? 120.0 : 180.0), w = std::sqrt(9.81*k*std::tanh(k*18.0)), T = 2.0*M_PI/w;
            const int np = 50;
            char b[1200];
            std::snprintf(b, sizeof(b), "rho 1025\nwaves depth 18\nwaves component a 1 w %.12g direction 90\ntime dt %.12g end 1\n"
                          "body ship mass 1.18e7 inertia 1e9 1e10 1e10\nhydro h %s bodies ship no_excitation\n"
                          "hull_flow f body ship length 120 beam 16 draft 6 cb 1 hydro h Cd 0 Cf 0 %s\n", w, T/np,
                          db.empty() ? "panel box 120 16 6 20 4 3 frequencies 0.1 1.6 16 headings 90 save coral_berth_test.db" : ("file " + db).c_str(),
                          mem ? "" : "no_memory");
            coral_case c;
            std::ostringstream log;
            c.msg_out = &log;
            c.read_string(b);
            db = "coral_berth_test.db";
            hull_flow *f = nullptr;
            const hydro_load *hl = nullptr;
            for(const auto &l : c.m.load_list)
            {
                if(l->name() == "f") f = dynamic_cast<hull_flow*>(l.get());
                if(dynamic_cast<const hydro_load*>(l.get())) hl = dynamic_cast<const hydro_load*>(l.get());
            }
            f->initialize(c.m, 0.0);
            std::complex<double> A = 0.0;
            for(int i=1; i<=12*np; ++i)
            {
                const double t = i*T/np;
                if(i > 11*np) A += f->wave_load(t)(1)*std::exp(std::complex<double>(0.0, -w*t))*(2.0/np);
                f->commit(c.m, t, T/np);
            }
            const std::complex<double> r = A/hl->database().excitation(w, 0.5*M_PI)(1);
            err[q][mem] = std::abs(r - 1.0);
            if(mem) phase = std::max(phase, std::fabs(std::arg(r))*180.0/M_PI);
        }
    std::remove("coral_berth_test.db");
    check(err[0][1] < 0.06 && err[1][1] < 0.12 && err[0][0] > 0.15 && err[1][0] > 0.25 && phase < 5.0,
          fmt("sway in waves of 1.5 L: %.1f %% off (%.0f %% without the memory)", 100.0*err[0][1], 100.0*err[0][0])
          + fmt(", of 1 L: %.1f %% (%.0f %%)", 100.0*err[1][1], 100.0*err[1][0]));

    // a database that ends at its largest damping: B = b w up to 1 rad/s. The damping of the cut memory, int K cos, has
    // ripples below zero above 1 rad/s, that of the tapered one has none
    hydro_db d;
    d.resize(1, 10, 1);
    for(int i=0; i<10; ++i)
    {
        d.w[i] = 0.1*(i + 1);
        d.B[i] = d.w[i]*MatX::Identity(6, 6);
        d.A[i] = MatX::Identity(6, 6);
    }
    double lowest[2] = {0.0, 0.0};
    for(int k=0; k<2; ++k)
    {
        retardation K;
        K.compute(d, 60.0, 0.05);
        if(k) K.taper();
        for(double w=0.02; w<3.0; w+=0.02)
        {
            double B = 0.0;
            for(int i=0; i<K.nsample(); ++i)
                B += (i == 0 || i == K.nsample() - 1 ? 0.5 : 1.0)*K.sample(i)(0,0)*std::cos(w*0.05*i)*0.05;
            lowest[k] = std::min(lowest[k], B);
        }
    }
    check(lowest[0] < -0.02 && lowest[1] > -1.0e-3, fmt("lowest damping of a memory cut at 60 s %.3f, tapered (hydro ... taper) %.5f", lowest[0], lowest[1]));
}

static void test_wind()
{
    std::cout<<"wind on the hull"<<std::endl;
    hull_wind_settings s;
    s.L = 180.0; s.AF = 760.0; s.AL = 2950.0; s.sL = -4.0; s.sH = 8.6; s.rho = 1.17;
    check(hull_wind_type("gas_tanker", s) && !hull_wind_type("raft", s), "types of ships");
    const double U = 25.0, q = 0.5*1.17*U*U;
    // the ship's heading psi and the wind from eps off her bow: the loads in her axes do not know psi
    auto at = [&](double eps, double psi, const Vec3 &v, VecX &f)
    {
        model m;
        rigid_body b = body(3.2e7, Vec3::Zero(), v);
        b.R = Eigen::AngleAxisd(psi, Vec3::UnitZ()).toRotationMatrix();
        m.add_body(b);
        auto w = std::make_shared<wind_field>(U, 10.0, eps + psi + M_PI);
        hull_wind h(m, 0, w, s);
        f = VecX::Zero(6);
        h.eval(m, 0.0, f);
        return h.loads(m, 0.0);
    };
    VecX f;
    const double deg = M_PI/180.0;
    hull_wind::result r = at(0.0, 0.7, Vec3::Zero(), f);
    check(std::fabs(r.X + q*760.0*0.60) < 1.0 && std::fabs(r.Y) < 1.0, fmt("from ahead: X %.1f kN (-q AF 0.60)", r.X/1e3));
    check(std::fabs(f(0) - r.X*std::cos(0.7)) < 1.0 && std::fabs(f(1) - r.X*std::sin(0.7)) < 1.0, "turned with the heading");
    r = at(90.0*deg, 0.0, Vec3::Zero(), f);
    check(std::fabs(r.Y + q*2950.0*0.70) < 1.0 && std::fabs(r.N - 4.0*q*2950.0*0.70) < 10.0,
          fmt("from the port beam: Y %.1f kN to starboard (q AL 0.70), N %.2f MNm at the centroid", r.Y/1e3, r.N/1e6));
    check(std::fabs(f(3) - 1.1*8.6*q*2950.0*0.70) < 10.0, fmt("roll moment %.2f MNm, Y at 1.1 s_H", f(3)/1e6));
    // Blendermann's formulas at 45 deg by hand: sin^2(2 eps) = 1, CDl = 0.60 AF/AL, D = 1 - 0.25 (1 - CDl/0.70)
    const double D = 1.0 - 0.25*(1.0 - 0.60*760.0/2950.0/0.70), c = std::sqrt(0.5);
    r = at(-45.0*deg, 0.0, Vec3::Zero(), f);
    check(std::fabs(r.X + q*760.0*0.60*c/D) < 1.0 && std::fabs(r.Y - q*2950.0*0.70*c/D) < 1.0
          && std::fabs(r.N/r.Y - (-4.0 + 0.18*180.0*0.25*M_PI)) < 1.0e-6,
          fmt("45 deg off the starboard bow: X %.1f, Y %.1f kN, lever %.2f m", r.X/1e3, r.Y/1e3, r.N/r.Y));
    r = at(180.0*deg, 0.0, Vec3(5.0, 0.0, 0.0), f);
    check(std::fabs(r.X - 0.5*1.17*400.0*760.0*0.65) < 1.0, "relative to the moving ship");
    // the same coefficients as a table
    hull_wind_settings t = s;
    for(int i=0; i<=180; ++i)
    {
        const double e = i*deg, cl = i <= 90 ? 0.60 : 0.65, s2 = std::sin(2.0*e), Dt = 1.0 - 0.25*(1.0 - cl*760.0/2950.0/0.70)*s2*s2;
        t.eps.push_back(e); t.CX.push_back(-cl*std::cos(e)/Dt); t.CY.push_back(0.70*std::sin(e)/Dt);
        t.CN.push_back((-4.0/180.0 - 0.18*(e - 0.5*M_PI))*0.70*std::sin(e)/Dt);
    }
    model m;
    m.add_body(body(3.2e7, Vec3::Zero()));
    auto w = std::make_shared<wind_field>(U, 10.0, 0.0);
    hull_wind a(m, 0, w, s), b(m, 0, w, t);
    double e = 0.0;
    for(double x=0.05; x<3.1; x+=0.1)
    {
        double p[3], g[3];
        a.coefficients(x, p[0], p[1], p[2]); b.coefficients(x, g[0], g[1], g[2]);
        e = std::max({e, std::fabs(p[0] - g[0]), std::fabs(p[1] - g[1]), std::fabs(p[2] - g[2])});
    }
    check(e < 2.0e-3, fmt("coefficients from a table of 1 deg: within %.1e", e));
    // every type, every angle: finite, the side force to leeward, mirrored from the other side; no wind, no load
    bool ok = true;
    for(const char *ty : {"car_carrier", "cargo_loaded", "container_loaded", "ferry", "gas_tanker", "supply_vessel", "tanker_loaded", "tanker_ballast"})
    {
        hull_wind_settings z = s;
        ok = ok && hull_wind_type(ty, z);
        for(int i=-180; i<=180; ++i)
        {
            hull_wind::result q[2];
            for(int k=0; k<2; ++k)
            {
                auto wi = std::make_shared<wind_field>(U, 10.0, (k ? -i : i)*deg + M_PI);
                q[k] = hull_wind(m, 0, wi, z).loads(m, 0.0);
            }
            ok = ok && std::isfinite(q[0].X + q[0].Y + q[0].N) && (std::abs(i) % 180 == 0 || q[0].Y*i < 0.0)
                 && std::fabs(q[0].X - q[1].X) + std::fabs(q[0].Y + q[1].Y) < 1.0 && std::fabs(q[0].N + q[1].N) < 100.0;
        }
        const hull_wind::result c0 = hull_wind(m, 0, std::make_shared<wind_field>(0.0, 10.0, 0.3), z).loads(m, 0.0);
        ok = ok && c0.X == 0.0 && c0.Y == 0.0 && c0.N == 0.0;
    }
    check(ok, "8 types, all round: finite, to leeward, mirrored; no wind, no load");
    // a measured direction that passes north turns the short way
    {
        std::ofstream o("coral_berth_wind.wnd");
        o << "! t U dir\n0 10 350\n100 10 10\n200 10 200\n";
    }
    std::vector<wind_field::series_row> rows;
    std::string msg;
    wind_field g(10.0, 10.0);
    const bool rd = wind_field::read_uniform("coral_berth_wind.wnd", rows, msg);
    g.set_series(rows, 1.0);
    const Vec3 v50 = g.velocity(Vec3(0.0, 0.0, 10.0), 50.0), v200 = g.velocity(Vec3(0.0, 0.0, 10.0), 200.0);
    check(rd && std::fabs(v50.x() - 10.0) < 1.0e-9 && std::fabs(v50.y()) < 1.0e-9 && std::fabs(v200.x() - 10.0*std::cos(200.0*deg)) < 1.0e-9
          && std::fabs(v200.y() + 10.0*std::sin(200.0*deg)) < 1.0e-9, "wind file: from 350 to 10 deg through north");
    {std::ofstream o("coral_berth_wind.wnd"); o << "0 10 350\n100 nan 10\n";}
    check(!wind_field::read_uniform("coral_berth_wind.wnd", rows, msg), "wind file: a gap in the record is refused");
    std::remove("coral_berth_wind.wnd");
}

// hull_wind in strips: the same loads in one wind, the front of a squall, the shelter of what stands on the quay
static void test_wind_strips()
{
    std::cout<<"wind on the hull in strips"<<std::endl;
    const double deg = M_PI/180.0, U = 25.0;
    hull_wind_settings s;
    s.L = 400.0; s.AF = 3100.0; s.AL = 17600.0; s.sL = -6.0; s.sH = 23.0; s.rho = 1.17;
    auto force = [&](const hull_wind_settings &q, const std::shared_ptr<wind_field> &w, double psi, const Vec3 &v, double r, double t, VecX &f)
    {
        model m;
        rigid_body b = body(2.0e8, Vec3::Zero(), v);
        b.R = Eigen::AngleAxisd(psi, Vec3::UnitZ()).toRotationMatrix();
        b.w = Vec3(0.0, 0.0, r);
        m.add_body(b);
        hull_wind h(m, 0, w, q);
        f = VecX::Zero(6);
        h.eval(m, t, f);
        return h.loads(m, t);
    };
    // one wind, from all round, on a drifting ship: the loads without strips, also for kappa > 2
    VecX f, g;
    double e = 0.0;
    for(const char *ty : {"container_loaded", "tanker_loaded"})
    {
        hull_wind_type(ty, s);
        hull_wind_settings z = s;
        const double hs[8] = {12.0, 45.0, 60.0, 48.0, 50.0, 47.0, 40.0, 18.0};
        for(int i=0; i<8; ++i) z.strips.push_back({-200.0 + 50.0*i, -150.0 + 50.0*i, hs[i]});
        for(double front : {0.0, 15.0})
            for(int i=-175; i<=180; i+=5)
            {
                z.front = front;
                auto w = std::make_shared<wind_field>(U, 10.0, i*deg + 0.7 + M_PI);
                force(s, w, 0.7, Vec3(1.0, -2.0, 0.0), 0.0, 0.0, f);
                force(z, w, 0.7, Vec3(1.0, -2.0, 0.0), 0.0, 0.0, g);
                e = std::max(e, (f - g).lpNorm<Eigen::Infinity>()/(0.5*1.17*U*U*s.AL*s.L));
            }
    }
    check(e < 1.0e-12, fmt("one wind, from all round: forces and moments as without strips to %.0e", e));

    // coefficients CY 1, CN 0 and eight equal strips: q dA on each
    hull_wind_settings q = s;
    q.sL = 0.0; q.kappa = 1.4;
    q.eps = {0.0, 10.0*deg, 170.0*deg, M_PI}; q.CX = {0.0, 0.0, 0.0, 0.0}; q.CY = {0.0, 1.0, 1.0, 0.0}; q.CN = {0.0, 0.0, 0.0, 0.0};
    for(int i=0; i<8; ++i) q.strips.push_back({-200.0 + 50.0*i, -150.0 + 50.0*i, 44.0});
    const double F = 0.5*1.17*U*U*s.AL;
    // a jump of the wind, 30 deg off the port bow, over the ship at 10 m/s: at amidships after 100 s
    {
        std::ofstream o("coral_berth_front.wnd");
        o << "0 0 150\n100 0 150\n100.001 25 150\n1000 25 150\n";
    }
    std::vector<wind_field::series_row> rows;
    std::string msg;
    auto w = std::make_shared<wind_field>(U, 10.0);
    const bool rd = wind_field::read_uniform("coral_berth_front.wnd", rows, msg);
    std::remove("coral_berth_front.wnd");
    w->set_series(rows, 1.0);
    q.front = 10.0;
    const hull_wind::result a = force(q, w, 0.0, Vec3::Zero(), 0.0, 100.5, f), b = force(q, w, 0.0, Vec3::Zero(), 0.0, 84.0, f),
                            c = force(q, w, 0.0, Vec3::Zero(), 0.0, 116.0, f);
    check(rd && std::fabs(a.Y + 0.5*F) < 1.0e-6*F && std::fabs(a.N + 0.5*F*100.0) < 1.0e-4*F && b.Y == 0.0 && std::fabs(c.Y + F) < 1.0e-6*F,
          fmt("a front from the port bow: half the force at 100 s, %.2f m ahead of amidships, none at 84 s, all of it at 116 s", a.N/a.Y));
    // a ship that turns in a beam wind: N = -rho U r sum A x^2
    q.front = 0.0;
    const hull_wind::result y = force(q, std::make_shared<wind_field>(U, 10.0, -0.5*M_PI), 0.0, Vec3::Zero(), 0.01, 0.0, f);
    check(std::fabs(y.N + 1.17*U*0.01*s.AL*13125.0) < 1.0e-6*std::fabs(y.N), fmt("a ship that turns at 0.01 rad/s: damping %.1f MNm", y.N/1.0e6));

    // Perera's wake: 15 m high, 60 m behind it, 40 % gaps, by hand at 22.5 m; no wake above, the lowest value held below
    const double p = hull_wind::shelter(22.5, 15.0, 60.0, 0.4, 0.03);
    bool ok = std::fabs(p - 0.895483) < 1.0e-5 && hull_wind::shelter(60.0, 15.0, 60.0, 0.4, 0.03) > 0.9999
              && hull_wind::shelter(-3.0, 15.0, 60.0, 0.4, 0.03) == hull_wind::shelter(2.0, 15.0, 60.0, 0.4, 0.03)
              && hull_wind::shelter(5.0, 15.0, 60.0, 1.0, 0.03) == 1.0;
    for(double x=5.0; x<2000.0; x*=1.2)
        for(double h=0.0; h<80.0; h+=1.0)
        {
            const double v = hull_wind::shelter(h, 15.0, x, 0.0, 0.03);
            ok = ok && v >= 0.0 && v <= 1.0 && hull_wind::shelter(h + 1.0, 15.0, x, 0.0, 0.03) >= v - 1.0e-12;
        }
    check(ok, fmt("shelter 60 m behind 15 m, 22.5 m high: %.4f of the wind, more with the height", p));
    // stacks to port: the force is the integral of (1 + m) zeta^m s^2, kappa 1.4: m = 4/3; from starboard nothing changes
    for(auto &i : q.strips) {i.H = 15.0; i.d = 60.0;}
    q.lee = 1; q.zq = 4.0; q.gaps = 0.4;
    double I = 0.0, J = 0.0;
    for(int i=0; i<4000; ++i)
    {
        const double k = (i + 0.5)/4000, v = hull_wind::shelter(44.0*k - 4.0, 15.0, 60.0/std::sin(50.0*deg), 0.4, 0.03);
        const double d = 7.0/3.0*std::pow(k, 4.0/3.0)*v*v/4000;
        I += d; J += d*44.0*k;
    }
    const hull_wind::result l = force(q, std::make_shared<wind_field>(U, 10.0, 230.0*deg), 0.0, Vec3::Zero(), 0.0, 0.0, f),
                            o = force(q, std::make_shared<wind_field>(U, 10.0, 130.0*deg), 0.0, Vec3::Zero(), 0.0, 0.0, f);
    const double rest = 1.4*23.0 - 0.7*44.0;
    check(std::fabs(-l.Y/F - I) < 2.0e-3 && std::fabs(l.K/F - J - rest*I) < 0.1 && std::fabs(o.Y - F) < 1.0e-9*F && I < 0.95,
          fmt("50 deg off the bow behind the stacks: %.4f of the side force (integral %.4f), all of it from the open side", -l.Y/F, I));

    // the input
    {
        std::ofstream t("coral_berth_strips.txt");
        t << "# x0 x1 h H d\n-50 0 10\n0 50 20 15 60\n";
        std::ofstream u("coral_berth_strips_bad.txt");
        u << "0 50 20 15 60\n-50 0 10\n";
    }
    const std::string base = "rho 1025\nwind steady U 20 z_ref 10\ntime dt 0.1 end 1\nbody ship mass 2.46e7 inertia 1e9 2e10 2e10 cog 0 0 -1\n",
                      hw = "hull_wind air body ship length 100 area_front 400 type container_loaded area_side ";
    auto reads = [&](const std::string &line, const std::string &word)
    {
        coral_case t;
        std::ostringstream lg;
        t.msg_out = &lg;
        try {t.read_string(base + line + "\n");}
        catch(const std::exception &x) {const std::string m = x.what(); return !word.empty() && m.find("line 5") != std::string::npos && m.find(word) != std::string::npos;}
        return word.empty();
    };
    check(reads(hw + "1500 strips coral_berth_strips.txt front 15 shelter port 4 gaps 0.4 z0 0.03", "") && reads(hw + "1500 strips coral_berth_strips.txt", "")
          && reads(hw + "1000 strips coral_berth_strips.txt", "10 %") && reads(hw + "1500 strips coral_berth_strips_bad.txt", "forward")
          && reads(hw + "1500 front 15", "need strips") && reads(hw + "1500 strips coral_berth_strips.txt shelter left 4", "port|starboard")
          && reads(hw + "1500 strips none.txt", "none.txt"), "input: strips, front and shelter, errors that name the line");
    std::remove("coral_berth_strips.txt");
    std::remove("coral_berth_strips_bad.txt");
}

// the database turned with the ship (hydro ... ship_axes)
static void test_ship_axes()
{
    std::cout<<"a ship that turns"<<std::endl;
    const double deg = M_PI/180.0;
    auto make = [&](coral_case &c, std::ostringstream &log, const std::string &opt, double beta, const std::string &end)
    {
        c.msg_out = &log;
        c.read_string("rho 1025\nwaves depth 30\nwaves component a 0.8 w 0.7 direction " + std::to_string(beta/deg) + " phase 20\n"
                      "waves component a 0.5 w 0.9 direction " + std::to_string(beta/deg + 25.0) + "\n"
                      "body ship mass 2.46e7 inertia 1.6e9 2e10 2e10 cog 0 0 -1\n"
                      "hydro h panel box 100 24 10 10 3 2 frequencies 0.1 1.3 7 headings 0 30 60 90 120 150 180 210 240 270 300 330 drift fixed "
                      "bodies ship memory 40 0.1 damping 4 2e8 slow_drift newman " + opt + "\ntime dt 0.1 end " + end + "\n");
        for(const auto &l : c.m.load_list)
            if(auto *h = dynamic_cast<hydro_load*>(l.get())) return h;
        return (hydro_load*)nullptr;
    };
    // the state of the ship and the waves turned together by any angle: the loads turn with them
    const double Q = 73.0*deg;
    VecX f[2];
    double big = 0.0;
    for(int k=0; k<2; ++k)
    {
        coral_case c;
        std::ostringstream log;
        hydro_load *h = make(c, log, "ship_axes", 40.0*deg + k*Q, "1");
        const Mat3 T = Eigen::AngleAxisd(k*Q, Vec3::UnitZ()).toRotationMatrix();
        rigid_body &b = c.m.bodies[0];
        const Mat3 R = (Eigen::AngleAxisd(0.4, Vec3::UnitZ())*Eigen::AngleAxisd(0.03, Vec3::UnitY())*Eigen::AngleAxisd(-0.05, Vec3::UnitX())).toRotationMatrix();
        b.R = T*R;
        b.x = T*Vec3(35.0, -12.0, -0.8);
        for(int i=0; i<=60; ++i)
        {
            const double t = 0.1*i;
            b.v = T*Vec3(0.5 + 0.1*std::sin(t), 0.8*std::cos(0.5*t), 0.2*std::sin(t)); b.w = Vec3(0.01, 0.005*std::cos(t), 0.02);
            b.vd = T*Vec3(0.1*std::cos(t), -0.4*std::sin(0.5*t), 0.2*std::cos(t)); b.wd = Vec3(0.002, 0.001, 0.003);
            if(i == 0) h->initialize(c.m, t); else if(i < 60) h->commit(c.m, t, 0.1);
        }
        f[k] = VecX::Zero(6);
        h->eval(c.m, 6.0, f[k]);
        f[k].head<3>() = T.transpose()*f[k].head<3>();          // the moment is in the body's axes already
        big = std::max(big, f[k].head<2>().norm());
    }
    check((f[0] - f[1]).norm() < 1.0e-9*f[0].norm(), fmt("ship and waves turned together by 73 deg: the loads turn with them (within %.0e)", (f[0] - f[1]).norm()/f[0].norm()));
    // no turn, no way: the same as without
    for(int k=0; k<2; ++k)
    {
        coral_case c;
        std::ostringstream log;
        hydro_load *h = make(c, log, k ? "ship_axes" : "", 30.0*deg, "1");
        h->initialize(c.m, 0.0);
        f[k] = h->excitation_force(3.0) + h->drift_force(3.0) + h->hydrostatic_force(c.m);
    }
    check((f[0] - f[1]).norm() < 1.0e-9*f[0].norm(), "at her first place and heading: as without ship_axes");
    // Munk's moment and the force of the turning axes, steady motion
    {
        coral_case c;
        std::ostringstream log;
        hydro_load *h = make(c, log, "ship_axes no_excitation", 0.0, "1");
        const MatX &A = h->database().A.front();
        rigid_body &b = c.m.bodies[0];
        const double u = 1.0, v = 0.6, r = 0.01;
        b.v = Vec3(u, v, 0.0); b.w = Vec3(0.0, 0.0, r);
        b.vd = Vec3(-r*v, r*u, 0.0);                                  // u, v, r constant in the ship's axes
        h->initialize(c.m, 0.0);
        const VecX F = h->radiation_force(c.m, 0.0);
        const double N = -(A(1,1) - A(0,0))*u*v, X = A(1,1)*v*r, Y = -A(0,0)*u*r;
        check(std::fabs(F(5)/N - 1.0) < 0.01 && std::fabs(F(0)/X - 1.0) < 0.01 && std::fabs(F(1)/Y - 1.0) < 0.01,
              fmt("steady turn: Munk's moment %.1f MNm, X %.0f and Y %.0f kN of the added mass", F(5)/1e6, F(0)/1e3, F(1)/1e3));
    }
    // the ship lies 60 deg off her first heading and rolls freely: as the ship at her first heading
    std::vector<double> roll[3];
    for(int k=0; k<3; ++k)
    {
        coral_case c;
        std::ostringstream log;
        make(c, log, std::string("no_excitation ") + (k < 2 ? "ship_axes" : ""), k ? 60.0*deg : 0.0, "1");      // (the drift of the waves turned too)
        rigid_body &b = c.m.bodies[0];
        b.R = (Eigen::AngleAxisd(k ? 60.0*deg : 0.0, Vec3::UnitZ())*Eigen::AngleAxisd(4.0*deg, Vec3::UnitX())).toRotationMatrix();
        run(c.m, 0.0, 60.0, 0.05, [&](double) {roll[k].push_back(std::asin(c.m.bodies[0].R(2,1))/deg);});
    }
    double er = 0.0, e0 = 0.0;
    for(size_t i=0; i<roll[0].size(); ++i) {er = std::max(er, std::fabs(roll[1][i] - roll[0][i])); e0 = std::max(e0, std::fabs(roll[2][i] - roll[0][i]));}
    check(roll[0].size() == 1200 && er < 1.0e-3 && e0 > 1.0,
          fmt("free roll from 4 deg, turned by 60 deg: within %.1e deg of the ship at her first heading (%.1f deg off with the first axes kept)", er, e0));
    // what it does not do is refused
    auto refused = [&](const std::string &opt)
    {
        coral_case c;
        std::ostringstream log;
        try {make(c, log, "ship_axes " + opt, 0.0, "1");}
        catch(const std::exception &e) {return std::string(e.what()).find("ship_axes") != std::string::npos;}
        return false;
    };
    check(refused("drift_damping") && refused("excitation fluid") && refused("displaced_excitation"),
          "drift_damping, excitation fluid and displaced_excitation are refused with ship_axes");
    // the current in time (hull_calm ... current_file) against the same uniform current, with the side force and with munk
    {std::ofstream o("coral_berth_current.dat"); o << "# t Ux Uy\n0 0 0\n100 0.4 -0.8\n";}
    auto calm = [&](const std::string &opt, double t, std::string &out)
    {
        coral_case c;
        std::ostringstream log;
        c.msg_out = &log;
        c.read_string("rho 1025\nbody ship mass 2.46e7 inertia 1.6e9 2e10 2e10 cog 0 0 -1\n"
                      "hydro h panel box 100 24 10 10 3 2 frequencies 0.1 1.3 7 headings 0 90 180 bodies ship memory 40 0.1 ship_axes\n"
                      "hull_calm hc body ship crossflow 1.0 10 -50 50 " + opt + "\ntime dt 0.1 end 1\n");
        out = log.str();
        VecX q = VecX::Zero(6);
        for(const auto &l : c.m.load_list)
            if(auto *h = dynamic_cast<hull_calm*>(l.get())) h->eval(c.m, t, q);
        return q;
    };
    std::string l1, l2, l3;
    const VecX qa = calm("side 10 15 current_file coral_berth_current.dat", 50.0, l1), qb = calm("side 10 15 current 0.2 -0.4", 0.0, l2);
    const VecX qc = calm("current_file coral_berth_current.dat", 500.0, l3), qd = calm("current 0.4 -0.8", 0.0, l3);
    check(qb.norm() > 1.0e4 && (qa - qb).norm() < 1.0e-9*qb.norm() && (qc - qd).norm() < 1.0e-9*qd.norm(),
          "hull_calm current_file: in between and beyond the end as the uniform current");
    check(l1.find("counts twice") != std::string::npos && l3.find("counts twice") == std::string::npos,
          "the yaw moment of side together with ship_axes is reported");
    std::remove("coral_berth_current.dat");
}

int main()
{
    test_wind();
    test_wind_strips();
    test_ship_axes();
    test_hawser();
    test_fender();
    test_passing();
    test_hull_flow();
    test_memory();
    test_quay();
    test_quay_drift();
    test_hull_quay();
    test_input();
    std::cout<<(nfail==0 ? "all passed" : "FAILED: " + std::to_string(nfail))<<std::endl;
    return nfail==0 ? 0 : 1;
}
