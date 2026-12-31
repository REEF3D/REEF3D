// REEF3D::CORAL unit test of the rotor wakes (coral/aero/coral_wake): the Gaussian deficit (Bastankhah and
// Porte-Agel) against its formula and the momentum deficit of the thrust, the near-wake limit, the added turbulence
// intensity (Crespo and Hernandez) and the growth rate; two rotors in a row (the inflow of the downstream one, no
// wake upstream, a rotor does not see its own wake); the travel time of a change at the rotor; wakes that grow from
// the rotors (startup); meandering: without fluctuations the steady model, with a steady cross wind the drift of the
// wake centre; the state saved and loaded; several wakes summed or root-sum-squared; the mean wind direction; the
// keyword `wake` and its errors.
// Architect: Hans Bihs
#include "coral/aero/coral_wake.h"
#include "coral/core/coral_model.h"
#include "coral/io/coral_input.h"
#include <cmath>
#include <cstdio>
#include <iostream>
#include <string>

using namespace coral;

static int nfail = 0;
static void check(bool ok, const std::string &what)
{
    std::cout << (ok ? "  PASS  " : "  FAIL  ") << what << std::endl;
    if(!ok)
        ++nfail;
}
static std::string fmt(const char *f, double a, double b = 0.0, double c = 0.0, double d = 0.0)
{
    char s[256];
    std::snprintf(s, sizeof(s), f, a, b, c, d);
    return s;
}
static const double D = 240.0, R = 120.0, Z = 150.0, RHO = 1.225, U0 = 10.0;
static double thrust(double Ct, double U) { return Ct * 0.5 * RHO * M_PI * R * R * U * U; }

// a rotor of the test: hub and thrust set from outside
struct rotor_state
{
    Vec3 c;
    double T;
};
struct fake_rotor : wake_source
{
    const rotor_state *s;
    explicit fake_rotor(const rotor_state *q) : s(q) {}
    void state(const model &, double, Vec3 &hub, double &r, double &T, double &rho) const override
    {
        hub = s->c;
        r = R;
        T = s->T;
        rho = RHO;
    }
};
// uniform wind with a steady cross wind
struct cross_wind : wind_inflow
{
    double v;
    explicit cross_wind(double q) : v(q) {}
    Vec3 velocity(const Vec3 &, double) const override { return Vec3(U0, v, 0.0); }
    double hub_speed(double) const override { return U0; }
    Vec3 mean_direction(const Vec3 &, double) const override { return Vec3::UnitX(); }
};
static std::shared_ptr<wake_field> farm(std::shared_ptr<const wind_inflow> w, const wake_settings &s, const std::vector<rotor_state> &r)
{
    auto f = std::make_shared<wake_field>(std::move(w), s);
    for(size_t i = 0; i < r.size(); ++i)
        f->add_source(std::make_unique<fake_rotor>(&r[i]), "r" + std::to_string(i + 1));
    return f;
}

static void test_deficit()
{
    std::cout << "Gaussian deficit" << std::endl;
    const double Ct = 0.8, k = 0.03, xD = 7.0;
    const double s = std::sqrt(1.0 - Ct), sg = k * xD + 0.2 * std::sqrt(0.5 * (1.0 + s) / s), C = 1.0 - std::sqrt(1.0 - Ct / (8.0 * sg * sg));
    check(std::fabs(wake_sigma(Ct, k, xD) - sg) < 1e-14 && std::fabs(sg - 0.4644) < 1e-4, fmt("sigma/D %.5f at 7 D (Ct 0.8, k 0.03)", sg));
    check(std::fabs(wake_centre_deficit(Ct, k, xD) - C) < 1e-14 && std::fabs(C - 0.26765) < 2e-5, fmt("centre-line deficit %.5f", C));
    const double r = 100.0;
    check(std::fabs(wake_deficit(Ct, k, D, xD * D, r) - C * std::exp(-r * r / (2.0 * sg * sg * D * D))) < 1e-14, "Gaussian across the wake");
    // momentum deficit: rho int U (U0 - U) dA = T
    double M = 0.0;
    const int n = 20000;
    const double rmax = 8.0 * sg * D, dr = rmax / n;
    for(int i = 0; i < n; ++i)
    {
        const double rr = (i + 0.5) * dr, d = wake_deficit(Ct, k, D, xD * D, rr);
        M += (1.0 - d) * d * 2.0 * M_PI * rr * dr;
    }
    check(std::fabs(M / (Ct * M_PI * R * R / 2.0) - 1.0) < 1e-6, fmt("momentum deficit of the wake / thrust: %.7f", M / (Ct * M_PI * R * R / 2.0)));
    check(std::fabs(wake_centre_deficit(0.9, k, 0.5) - (1.0 - std::sqrt(0.1))) < 1e-14, "near wake: the deficit of the momentum theory, 1 - sqrt(1 - Ct)");
    check(wake_deficit(Ct, k, D, -1.0, 0.0) == 0.0 && wake_deficit(0.0, k, D, 500.0, 0.0) == 0.0, "no deficit upstream and without thrust");
    const double a = 0.5 * (1.0 - s), Ip = 0.73 * std::pow(a, 0.8325) * std::pow(0.08, 0.0325) * std::pow(7.0, -0.32);
    check(std::fabs(wake_added_ti(Ct, 0.08, 7.0) - Ip) < 1e-14 && Ip > 0.11 && Ip < 0.14, fmt("added turbulence intensity %.4f at 7 D", Ip));
}

static void test_row()
{
    std::cout << "two rotors in a row" << std::endl;
    model m;
    std::vector<rotor_state> r = {{Vec3(0, 0, Z), thrust(0.8, U0)}, {Vec3(7.0 * D, 0, Z), thrust(0.5, U0)}};
    wake_settings s;
    s.k = 0.03;
    s.added_ti = false;
    auto w = std::make_shared<wind_field>(U0, Z);
    auto f = farm(w, s, r);
    f->initialize(m, 0.0);
    const double C = wake_centre_deficit(0.8, 0.03, 7.0), sg = wake_sigma(0.8, 0.03, 7.0) * D;
    const Vec3 h1 = r[1].c;
    check(std::fabs(f->inflow(1)->velocity(h1, 0.0)(0) - U0 * (1.0 - C)) < 1e-12, fmt("wind at the hub of rotor 2: %.4f m/s", U0 * (1.0 - C)));
    check(std::fabs(f->inflow(0)->velocity(h1, 0.0)(0) - U0) < 1e-12 && std::fabs(f->inflow(1)->velocity(r[0].c, 0.0)(0) - U0) < 1e-12,
          "rotor 1 does not see its own wake, nor rotor 2's upstream of it");
    const double Ud = U0 * (1.0 - C * (1.0 + 8.0 * std::exp(-0.49 * R * R / (2.0 * sg * sg))) / 9.0);
    check(std::fabs(f->last(1).U - Ud) < 1e-12 && std::fabs(f->last(0).U - U0) < 1e-12, fmt("disc-averaged inflow of rotor 2: %.4f m/s", Ud));
    check(std::fabs(f->last(0).Ct - 0.8) < 1e-12 && std::fabs(f->last(1).Ct - 0.5 * U0 * U0 / (Ud * Ud)) < 1e-12, "Ct from the thrust and the rotor's own inflow");
    check(f->deficit(-1, Vec3(-50.0, 0, Z), 0.0).norm() == 0.0, "no deficit upstream of the first rotor");
    // the hub of rotor 1 moves 50 m across at t = 100 s: 1200 m downstream after 120 s
    const Vec3 pa(1200.0, 0.0, Z), pb(1200.0, 50.0, Z);
    double da0 = 0, db0 = 0, da1 = 0, db1 = 0, da2 = 0, db2 = 0;
    for(int i = 1; i <= 260; ++i)
    {
        if(i == 101)
            r[0].c(1) = 50.0;
        f->commit(m, (double)i, 1.0);
        if(i == 90)
        {
            da0 = f->deficit(1, pa, 90.0)(0);
            db0 = f->deficit(1, pb, 90.0)(0);
        }
        if(i == 215)
        {
            da1 = f->deficit(1, pa, 215.0)(0);
            db1 = f->deficit(1, pb, 215.0)(0);
        }
        if(i == 225)
        {
            da2 = f->deficit(1, pa, 225.0)(0);
            db2 = f->deficit(1, pb, 225.0)(0);
        }
    }
    check(da0 > db0 && std::fabs(da1 - da0) < 1e-12 && std::fabs(db1 - db0) < 1e-12, "5 D downstream the wake is where it was until the change arrives (120 s)");
    check(std::fabs(db2 - da0) < 1e-12 && std::fabs(da2 - db0) < 1e-12, fmt("after that it is centred on the new hub position (%.3f m/s)", db2));

    wake_settings g = s;
    g.developed = false;
    std::vector<rotor_state> q = {{Vec3(0, 0, Z), thrust(0.8, U0)}};
    auto fg = farm(w, g, q);
    fg->initialize(m, 0.0);
    for(int i = 1; i <= 100; ++i)
        fg->commit(m, (double)i, 1.0);
    check(fg->deficit(-1, Vec3(500.0, 0, Z), 100.0)(0) > 1.0 && fg->deficit(-1, Vec3(1200.0, 0, Z), 100.0).norm() == 0.0,
          "startup: after 100 s the wake reaches 1000 m, not 1200 m");
}

static void test_meander()
{
    std::cout << "meandering" << std::endl;
    model m;
    std::vector<rotor_state> r = {{Vec3(0, 0, Z), thrust(0.8, U0)}, {Vec3(7.0 * D, 0, Z), thrust(0.8, U0)}};
    wake_settings s;
    s.k = 0.03;
    s.added_ti = false;
    wake_settings sm = s;
    sm.meander = true;
    auto w = std::make_shared<wind_field>(U0, Z);
    auto f = farm(w, s, r), fm = farm(w, sm, r);
    f->initialize(m, 0.0);
    fm->initialize(m, 0.0);
    double e = 0.0;
    auto diff = [&](double t)
    {
        for(double x : {30.0, 333.0, 1200.0, 1680.0, 2500.0, 5000.0})
            for(double y : {0.0, 80.0, 250.0})
                e = std::max(e, (f->deficit(-1, Vec3(x, y, Z + 0.3 * y), t) - fm->deficit(-1, Vec3(x, y, Z + 0.3 * y), t)).norm());
    };
    diff(0.0);
    for(int i = 1; i <= 400; ++i)
    {
        f->commit(m, 0.5 * i, 0.5);
        fm->commit(m, 0.5 * i, 0.5);
        if(i % 50 == 0)
            diff(0.5 * i);
    }
    check(e < 1e-10, fmt("without fluctuations: the steady model (largest difference %.1e m/s)", e));
    check(std::fabs(f->last(1).U - fm->last(1).U) < 1e-10, "and the same inflow of the downstream rotor");

    // a steady cross wind of 0.5 m/s: the planes drift across, after the filter's lag
    std::vector<rotor_state> q = {{Vec3(0, 0, Z), thrust(0.8, U0)}};
    auto fc = farm(std::make_shared<cross_wind>(0.5), sm, q);
    fc->initialize(m, 0.0);
    for(int i = 1; i <= 800; ++i)
        fc->commit(m, 0.5 * i, 0.5);
    Vec3 c;
    const bool ok = fc->centre(0, 5.0 * D, c);
    check(ok && c(1) > 0.5 * (120.0 - 20.0) && c(1) < 0.5 * 120.0 && std::fabs(c(2) - Z) < 1e-9,
          fmt("cross wind 0.5 m/s: the wake centre 5 D downstream is %.1f m off the axis (travel time 120 s, filter lag)", c(1)));
    const double x5 = 5.0 * D;
    check(fc->deficit(-1, Vec3(x5, c(1), Z), 400.0)(0) > fc->deficit(-1, Vec3(x5, 0.0, Z), 400.0)(0) && std::fabs(fc->deficit(-1, Vec3(x5, c(1), Z), 400.0)(0) - U0 * wake_centre_deficit(0.8, 0.03, 5.0)) < 2e-3,
          "the deficit is centred on the moved wake");
    // filter: larger eddies only -> slower response
    wake_settings sl = sm;
    sl.filter = 8.0;
    auto fl = farm(std::make_shared<cross_wind>(0.5), sl, q);
    fl->initialize(m, 0.0);
    for(int i = 1; i <= 800; ++i)
        fl->commit(m, 0.5 * i, 0.5);
    Vec3 cl;
    const bool okl = fl->centre(0, 5.0 * D, cl);
    check(okl && cl(1) < c(1) - 5.0 && cl(1) > 30.0, fmt("filter over 8 wake diameters: %.1f m (2 diameters: %.1f m)", cl(1), c(1)));

    // state
    std::vector<double> st;
    fc->save_state(st);
    auto fr = farm(std::make_shared<cross_wind>(0.5), sm, q);
    size_t k = 0;
    const bool lo = fr->load_state(st, k);
    for(int i = 801; i <= 900; ++i)
    {
        fc->commit(m, 0.5 * i, 0.5);
        fr->commit(m, 0.5 * i, 0.5);
    }
    double es = 0.0;
    for(double x : {200.0, 1200.0, 3000.0})
        es = std::max(es, (fc->deficit(-1, Vec3(x, 30.0, Z), 450.0) - fr->deficit(-1, Vec3(x, 30.0, Z), 450.0)).norm());
    check(lo && k == st.size() && es == 0.0, "state saved and loaded: the run continues bit for bit");
}

static void test_sum()
{
    std::cout << "several wakes, added turbulence" << std::endl;
    model m;
    std::vector<rotor_state> r = {{Vec3(0, 0, Z), thrust(0.8, U0)}, {Vec3(5.0 * D, 0, Z), thrust(0.5, U0)}, {Vec3(10.0 * D, 30.0, Z), thrust(0.4, U0)}};
    auto w = std::make_shared<wind_field>(U0, Z);
    const Vec3 p(14.0 * D, 20.0, Z + 15.0);
    for(int rss = 0; rss < 2; ++rss)
    {
        wake_settings s;
        s.TI = 0.08;
        s.rss = rss == 1;
        auto f = farm(w, s, r);
        f->initialize(m, 0.0);
        double sum = 0.0, sq = 0.0;
        for(int j = 0; j < 3; ++j)
        {
            const auto &q = f->last(j);
            const Vec3 d = p - q.c;
            const double du = q.U * wake_deficit(q.Ct, q.k, q.D, d(0), std::hypot(d(1), d(2)));
            sum += du;
            sq += du * du;
        }
        const double got = f->deficit(-1, p, 0.0)(0);
        check(std::fabs(got - (rss ? std::sqrt(sq) : sum)) < 1e-12, fmt(rss ? "root of the sum of squares: %.4f m/s" : "sum of the deficits: %.4f m/s", got));
        if(!rss)
        {
            const double Ip = wake_added_ti(f->last(0).Ct, 0.08, 5.0), I = std::sqrt(0.0064 + Ip * Ip);
            check(std::fabs(f->last(0).I - 0.08) < 1e-14 && std::fabs(f->last(0).k - (0.3837 * 0.08 + 0.003678)) < 1e-14, fmt("first rotor: ambient I, k = %.4f", f->last(0).k));
            check(std::fabs(f->last(1).I - I) < 1e-12 && std::fabs(f->last(1).k - (0.3837 * I + 0.003678)) < 1e-12, fmt("second rotor: I %.4f with the added turbulence, k = %.4f", I, f->last(1).k));
            check(f->last(1).U < U0 && f->last(2).U < f->last(1).U + 1.0, "the inflow falls along the row");
        }
    }
}

static void test_input()
{
    std::cout << "mean direction, keyword" << std::endl;
    const double a = 30.0 * M_PI / 180.0;
    wind_field w(U0, 90.0, a);
    check((w.mean_direction(Vec3(0, 0, 90.0), 0.0) - Vec3(std::cos(a), std::sin(a), 0.0)).norm() < 1e-14, "mean direction of a wind field");
    cross_wind cw(0.0);
    const wind_inflow &b = cw;
    check((b.wind_inflow::mean_direction(Vec3::Zero(), 0.0) - Vec3::UnitX()).norm() < 1e-14, "default: the horizontal direction of the velocity");
    coral_case c;
    c.read_string("wind steady U 10 z_ref 90\nwake k 0.03 meander k_m 0.02 filter 3 sum rss startup\nbody b mass 1\nwind_probe hub 0 0 90\n", ".");
    check(c.wakes && c.wakes->settings().meander && c.wakes->settings().rss && !c.wakes->settings().developed && c.wakes->settings().k_m == 0.02 && c.wakes->settings().filter == 3.0 && c.wakes->size() == 0, "wake keyword read");
    auto err = [](const std::string &s)
    {
        try
        {
            coral_case k;
            k.read_string(s, ".");
        }
        catch(const std::exception &e)
        {
            return std::string(e.what());
        }
        return std::string();
    };
    check(err("wake k 0.03\n").find("needs a wind") != std::string::npos, "wake without wind: error");
    check(err("wind steady U 10 z_ref 90\nwake sum max\n").find("sum linear or sum rss") != std::string::npos, "unknown superposition: error");
    check(err("wind steady U 10 z_ref 90\nwake k_m 0.02\n").find("goes with meander") != std::string::npos, "k_m without meander: error");
    check(err("wind steady U 10 z_ref 90\nwake\nwake\n").find("twice") != std::string::npos, "wake given twice: error");
}

int main()
{
    test_deficit();
    test_row();
    test_meander();
    test_sum();
    test_input();
    std::cout << (nfail ? "FAILED: " : "all passed") << (nfail ? std::to_string(nfail) : "") << std::endl;
    return nfail ? 1 : 0;
}
