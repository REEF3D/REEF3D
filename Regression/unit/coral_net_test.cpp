// Standalone tests of the REEF3D::CORAL nets (src/coral/aqua: screen force, net meshes, net system with twines, ropes,
// weights, fabric, enclosed water, contact, biofouling, wakes between panels): no MPI, no REEF3D.
// Build:  see coral_tests.sh (links all CORAL objects)
// Run:    ./coral_net_test
//
// Tests: screen coefficients against Kristiansen and Faltinsen's formulas, the force the same for both signs of the
// normal, its derivatives, the undisturbed velocity of the momentum theory; area, volume and twine length of the pen
// meshes; the tangents of a net system with everything in it (a net on a turning body, a rope, weights at the surface,
// fabric, enclosed water, contact) against finite differences of its forces; a rope as a catenary; a swinging rope with
// time steps far above the explicit limit (period, energy); slack twines; the drag of a sheet and of a pen with the wake
// factor; the fabric taut, wrinkled, slack; a bag full of water: level, load on its rim, mass, sloshing; a net on a tube
// and a chain on a net (contact force = weight), friction; a weight on the seabed; biofouling; restart bit for bit.
// Architect: Hans Bihs
#include"coral/aqua/coral_net.h"
#include"coral/aqua/coral_net_shield.h"
#include"coral/aqua/coral_biofouling.h"
#include"coral/core/coral_gravity.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_rotation.h"
#include"coral/core/coral_static.h"
#include"coral/core/coral_timeint.h"
#include"coral/hydro/coral_waves.h"
#include<cmath>
#include<cstdio>
#include<iostream>
#include<memory>
#include<random>
#include<string>

using namespace coral;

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
static bool near(double a, double b, double tol) {return std::fabs(a - b) <= tol*std::max(1.0e-300, std::fabs(b));}

// a net of the usual kind
static net_props twine(double Sn=0.23, double d=0.0018)
{
    net_props p;
    p.screen.Sn = Sn;
    p.screen.d = d;
    p.l = d/(1.0 - std::sqrt(1.0 - Sn));
    p.EA = 2000.0;
    return p;
}

static void test_screen()
{
    std::cout<<"screen force"<<std::endl;
    screen_props s;
    s.Sn = 0.25;
    s.d = 0.0024;
    const double nu = 1.0e-6, U = 0.6, rho = 1025.0;
    // Kristiansen and Faltinsen's formulas evaluated here in angles
    double err = 0.0;
    for(double deg : {0.0, 15.0, 30.0, 45.0, 60.0, 80.0})
    {
        const double th = deg*M_PI/180.0, Re = s.d*U/(nu*(1.0 - s.Sn));
        const double cc = cylinder_drag(Re), cd0 = cc*s.Sn*(2.0 - s.Sn)/(2.0*std::pow(1.0 - s.Sn, 2));
        const double cd = cd0*((1.0 - 0.01387 - 0.01361)*std::cos(th) + 0.01387*std::cos(3*th) + 0.01361*std::cos(5*th));
        const double cn = 0.5*cd0, ct = 0.25*M_PI*4.0*cn/(8.0 + cn), cl45 = (0.5*cd0 - ct)/std::sqrt(2.0);
        const double cl = cl45*(1.2291*std::sin(2*th) + 0.1116*std::sin(4*th));
        const Vec3 u(U, 0.0, 0.0), n(std::cos(th), std::sin(th), 0.0);
        const Vec3 F = screen_force(s, rho, nu, 2.0*n, 2.0, u, false), G = screen_force(s, rho, nu, -2.0*n, 2.0, u, false);
        const double q = 0.5*rho*2.0*U*U;
        err = std::max({err, std::fabs(F(0)/q - cd), std::fabs(F(1)/q - cl), (F - G).norm()/q});
    }
    check(err < 1e-12, fmt("coefficients at six angles, both signs of the normal: difference %.1e", err));
    check(near(cylinder_drag(1000.0), 1.0052, 1e-3) && near(cylinder_drag(100.0), 1.3609, 1e-3), "drag of the twine at Re 100 and 1000 (1.361, 1.005)");
    // derivatives, with induction and a sheared panel (the solidity rises)
    double e = 0.0;
    for(bool ind : {false, true})
    {
        const Vec3 a(0.8, 0.5, -0.3), u(0.5, -0.1, 0.2);
        Mat3 Du, Da;
        screen_force(s, rho, nu, a, 1.3, u, ind, Du, Da);
        const Vec3 da(0.3, -0.7, 0.4), du(0.2, 0.5, -0.6);
        const double h = 1.0e-4;
        const Vec3 d1 = (screen_force(s, rho, nu, a + h*da, 1.3, u, ind) - screen_force(s, rho, nu, a - h*da, 1.3, u, ind))/(2*h);
        const Vec3 d2 = (screen_force(s, rho, nu, a, 1.3, u + h*du, ind) - screen_force(s, rho, nu, a, 1.3, u - h*du, ind))/(2*h);
        e = std::max({e, (Da*da - d1).norm()/d1.norm(), (Du*du - d2).norm()/d2.norm()});
    }
    check(e < 1e-6, fmt("derivatives in the velocity and the area vector: %.1e", e));
    // the momentum theory: the force from the velocity at the net is that from the undisturbed velocity
    double cd;
    const Vec3 Fu = screen_force(s, rho, nu, Vec3(1,0,0), 1.0, Vec3(U,0,0), false, &cd);
    const Vec3 Fn = screen_force(s, rho, nu, Vec3(1,0,0), 1.0, Vec3(2.0*U/(std::sqrt(1.0 + cd) + 1.0),0,0), true);
    check(near(Fn(0), Fu(0), 1e-5), fmt("undisturbed velocity from the one at the net: force ratio %.6f", Fn(0)/Fu(0)));
}

static void test_mesh()
{
    std::cout<<"meshes"<<std::endl;
    const net_mesh c = net_mesh::circular(Vec3(3,2,0), 10.0, 10.0, 0.0, -8.0, -12.0, 48, 6, 4);
    const double pg = 0.5*48*100.0*std::sin(2*M_PI/48);       // area of the polygon
    check(near(c.volume(c.x), pg*8.0 + pg*4.0/3.0, 1e-9), fmt("volume of a pen with a cone %.2f m3", c.volume(c.x)));
    double L0 = 0.0, L1 = 0.0;
    for(const auto &b : c.bars) (b.dir==0 ? L0 : L1) += b.width*(c.x[b.b] - c.x[b.a]).norm();
    check(near(L1, c.total_area(), 0.02) && near(L0, c.total_area(), 0.03),
          fmt("tributary widths: bars x width = %.1f and %.1f m2 of %.1f m2 of net", L0, L1, c.total_area()));
    const net_mesh b = net_mesh::box(Vec3::Zero(), 6.0, 4.0, 0.0, -5.0, 6, 4, 5, true);
    check(near(b.volume(b.x), 120.0, 1e-12) && near(b.total_area(), 2*10*5.0 + 24.0, 1e-12), "volume and area of a box pen");
    int out = 0;
    for(const auto &p : b.panels) out += net_mesh::area(p, b.x).dot(net_mesh::centroid(p, b.x) - Vec3(0,0,-2.5)) > 0.0;
    check(out == (int)b.panels.size(), "all its panels face outwards");
}

// a net system with all kinds of parts; returns it (owned by the model)
static net_system *everything(model &m, bool bag=true)
{
    rigid_body rb;
    rb.name = "float";
    rb.mass = 200.0;
    rb.inertia = Vec3(50.0, 60.0, 70.0).asDiagonal();
    rb.x = Vec3(0.0, 0.0, 0.3);
    m.add_body(rb);
    auto w = std::make_shared<wave_field>(20.0, 9.81);
    w->add_regular(0.4, 5.0, 0.4);
    auto s = std::make_unique<net_system>(w, 1025.0, 9.81, "sys");
    s->set_current(Vec3(0.4, 0.1, 0.0));
    int n0;
    const net_mesh pen = net_mesh::circular(Vec3::Zero(), 1.5, 1.4, 0.05, -2.0, -2.5, 8, 3, 2);
    const int k = s->add_net(pen, twine(), "pen", &n0);
    (void)k;
    for(int i : pen.top) s->fix_node(m, n0 + i, 0);
    rope_props r;
    r.EA = 5.0e4; r.mass = 0.4; r.d = 0.02; r.r_contact = 0.05;
    const int top = s->add_node(m, 0, Vec3(1.62, 0.0, 0.05)), low = s->add_node(Vec3(1.46, 0.0, -2.3));
    s->add_rope(top, low, 4, r, 2.3, "chain");
    weight_props q;
    q.mass = 8.0; q.volume = 0.003; q.CdA = 0.02;
    s->add_weight(low, q);
    s->add_weight(n0 + pen.centre, q);
    // a buoy at the surface on a rope
    const int bu = s->add_node(Vec3(3.0, 1.0, 0.02));
    s->add_rope(top, bu, 2, r, 1.6, "line");
    weight_props f;
    f.mass = 2.0; f.volume = 0.01; f.CdA = 0.05;
    s->add_weight(bu, f);
    cloth_props c;
    c.Et = 2.0e4; c.mass = 0.8; c.beta = 0.002; c.Ca = 0.1; c.eta = 30.0;
    const net_mesh bg = net_mesh::circular(Vec3(6.0, 0.0, 0.0), 1.0, 0.9, 0.4, -1.2, -1.5, 8, 3, 2);
    const int kb = s->add_cloth(bg, c, "bag");
    const int b0 = s->find_node(bg.x[0], 1e-9);
    for(int i : bg.top) s->fix_node(m, b0 + i, -1);
    if(bag) s->set_bag(kb, 0.1);
    s->add_tube(n0 + pen.bottom[2], n0 + pen.bottom[3], 0.02);
    const int t1 = s->add_node(m, 0, Vec3(-1.2, -1.1, -0.6)), t2 = s->add_node(m, 0, Vec3(-1.2, 1.1, -0.6));
    s->add_tube(t1, t2, 0.25);
    s->set_seabed(std::make_shared<seabed_plane>(-2.45, 0.02, 0.0));
    s->finish(m);
    net_system *p = s.get();
    m.add_load(std::move(s));
    return p;
}

static void test_tangent()
{
    std::cout<<"tangents"<<std::endl;
    model m;
    net_system *s = everything(m);
    m.initialize(0.0);
    std::mt19937 gen(5);
    std::uniform_real_distribution<double> U(-1.0, 1.0);
    for(int i=0; i<m.ncoord(); ++i) {m.cq(i) = 0.01*U(gen); m.cv(i) = 0.05*U(gen); m.ca(i) = 0.2*U(gen);}
    rigid_body &b = m.bodies[0];
    b.R = exp_so3(Vec3(0.02, -0.03, 0.01));
    b.x += Vec3(0.01, 0.0, -0.01);
    b.v = Vec3(0.1, -0.05, 0.02);
    s->commit(m, 1.0, 0.1);                 // contacts and water at this state
    b.wd = Vec3(0.1, 0.2, -0.1);
    b.vd = Vec3(0.3, 0.1, 0.2);
    const int n = m.ndof();
    const model::config c = m.save_config();
    const double t = 1.7;
    MatX A[3], N[3];
    for(int k=0; k<3; ++k)
    {
        std::vector<triplet> T;
        s->tangent(m, t, k==0, k==1, k==2, T);
        A[k] = MatX::Zero(n, n);
        for(const auto &x : T) A[k](x.row(), x.col()) += x.value();
        N[k] = MatX::Zero(n, n);
        for(int j=0; j<n; ++j)
        {
            VecX f1 = VecX::Zero(n), f2 = f1;
            const double h = k==0 ? 1.0e-7 : 1.0e-6;
            for(int q=0; q<2; ++q)
            {
                const double d = q==0 ? h : -h;
                VecX dq = VecX::Zero(n);
                if(k==0) {dq(j) = d; m.set_config(c, dq);}
                double *p = nullptr;
                if(k > 0)
                {
                    if(j < 3) p = k==1 ? &b.v(j) : &b.vd(j);
                    else if(j < 6) p = k==1 ? &b.w(j-3) : &b.wd(j-3);
                    else p = k==1 ? &m.cv(j-6) : &m.ca(j-6);
                    *p += d;
                }
                s->eval(m, t, q==0 ? f1 : f2);
                if(p) *p -= d;
            }
            m.set_config(c, VecX::Zero(n));
            N[k].col(j) = (f1 - f2)/(2.0*h);
        }
        MatX D = A[k] - N[k];
        int r, q;
        const double e = D.cwiseAbs().maxCoeff(&r, &q)/N[k].cwiseAbs().maxCoeff();
        const char *nm[3] = {"stiffness", "damping", "mass"};
        check(e < (k==0 ? 1e-3 : 1e-5), std::string(nm[k]) + fmt(": largest difference to finite differences %.1e of the largest entry (%.0f unknowns)", e, n)
              + (e < 1e-5 ? "" : " at " + m.dof_name(r) + ", " + m.dof_name(q) + fmt(" %.4g %.4g", A[k](r,q), N[k](r,q))));
    }
}

static void test_rope()
{
    std::cout<<"rope"<<std::endl;
    // a rope hung between two points: the catenary
    model m;
    auto s = std::make_unique<net_system>(nullptr, 0.0, 9.81, "r");
    const double S = 12.0, L = 10.0;
    const int a = s->add_node(m, -1, Vec3(0,0,0)), b = s->add_node(m, -1, Vec3(L,0,0));
    rope_props r;
    r.EA = 1.0e7; r.mass = 2.0;
    // the start: a sagging polygon
    const int k = s->add_rope(a, b, 40, r, S, "rope");
    (void)k;
    for(int i=1; i<40; ++i) s->set_start(b + i, Vec3(L*i/40.0, 0.0, -3.0*std::sin(M_PI*i/40.0)));
    s->finish(m);
    net_system *p = s.get();
    m.add_load(std::move(s));
    const static_result res = static_solve(m, 0.0);
    // 2 c sinh(L/2c) = S
    double lo = 0.5, hi = 100.0;
    for(int i=0; i<200; ++i) {const double c = 0.5*(lo + hi); (2*c*std::sinh(0.5*L/c) > S ? lo : hi) = c;}
    const double c = 0.5*(lo + hi), sag = c*(std::cosh(0.5*L/c) - 1.0), H = c*r.mass*9.81;
    const double z = -p->position(m, b + 20)(2), T0 = p->bar_tension(m, 20);
    check(res.converged && near(z, sag, 1e-3) && near(T0, H, 2e-3), fmt("sag %.4f m (catenary %.4f), tension in the middle %.2f N (%.2f)", z, sag, T0, H));

    // a hanging rope released from an angle, steps of 0.02 s: its explicit limit is 4e-5 s
    model q;
    auto w = std::make_unique<net_system>(nullptr, 0.0, 9.81, "r");
    const int u = w->add_node(q, -1, Vec3::Zero()), v = w->add_node(Vec3(2.0*std::sin(0.05), 0.0, -2.0*std::cos(0.05)));
    rope_props g;
    g.EA = 1.0e8; g.mass = 0.02; g.beta = 0.0;
    w->add_rope(u, v, 4, g, -1.0, "rope");
    weight_props pw;
    pw.mass = 10.0;
    w->add_weight(v, pw);
    w->finish(q);
    net_system *pw_ = w.get();
    q.add_load(std::move(w));
    timeint_settings ts;
    ts.rho_inf = 0.9;
    timeint ti(ts);
    ti.initialize(q, 0.0);
    double t = 0.0, xo = 1.0, tz = 0.0, tl = 0.0;
    int nz = 0;
    bool ok = true;
    double xmax = 0.0;
    while(t < 20.0 && ok)
    {
        ok = ti.step(q, t, 0.02);
        t += 0.02;
        const double x = pw_->position(q, v)(0);
        if(xo < 0.0 && x >= 0.0) {const double tc = t - 0.02*x/(x - xo); if(nz==0) tz = tc; tl = tc; ++nz;}
        if(t > 17.0) xmax = std::max(xmax, x);
        xo = x;
    }
    const double T = (tl - tz)/(nz - 1), Te = 2*M_PI*std::sqrt(2.0/9.81)*(1.0 + 0.05*0.05/16.0);
    check(ok && near(T, Te, 3e-3), fmt("pendulum with dt 0.02 s (explicit limit 4e-5 s): period %.4f s (%.4f)", T, Te));
    check(near(xmax, 2.0*std::sin(0.05), 0.02), fmt("its amplitude after 20 s: %.4f m of %.4f m", xmax, 2.0*std::sin(0.05)));
}

static void test_slack()
{
    std::cout<<"slack twines"<<std::endl;
    model m;
    auto s = std::make_unique<net_system>(nullptr, 0.0, 9.81, "n");
    int n0;
    net_mesh g = net_mesh::sheet(Vec3::Zero(), Vec3(1,0,0), Vec3(0,0,-1), 4, 4);
    s->add_net(g, twine(), "n", &n0);
    for(int i : g.top) s->fix_node(m, n0 + i, -1);
    s->finish(m);
    net_system *p = s.get();
    m.add_load(std::move(s));
    m.initialize(0.0);
    // pushed together: no force but the weight
    for(int i=0; i<m.ncoord(); i+=3) m.cq(i+2) = 0.2;
    double T = 0.0;
    for(int b=0; b<p->nbars(); ++b)
        if(p->bars()[b].a >= 5 || p->bars()[b].b >= 5) T = std::max(T, p->bar_tension(m, b));
    VecX f = VecX::Zero(m.ndof());
    p->eval(m, 0.0, f);
    double fz = 0.0;
    for(int i=2; i<f.size(); i+=3) fz += f(i);
    const net_props q = twine();
    check(T <= 0.026*q.EA*1e-3*20 && fz < 0.0 && std::fabs(fz) < 1.0*q.twine_mass()*9.81*1.1, fmt("largest tension in a net pushed together %.2e N, vertical force %.3f N", T, fz));
    // swinging in air with slack and taut twines, light damping: energy does not grow
    model h;
    auto r = std::make_unique<net_system>(nullptr, 0.0, 9.81, "n");
    r->add_net(g, twine(), "n", &n0);
    for(int i : g.top) r->fix_node(h, n0 + i, -1);
    for(int i=0; i<25; ++i) if(i >= 5) r->set_start(n0 + i, Vec3(g.x[i](0), -0.8*g.x[i](2), 0.6*g.x[i](2)));
    r->finish(h);
    net_system *pr = r.get();
    h.add_load(std::move(r));
    timeint ti;
    ti.initialize(h, 0.0);
    double t = 0.0, e0 = pr->potential(h), emax = -1e300;
    bool ok = true;
    int steps = 0;
    while(t < 4.0 && ok)
    {
        ok = ti.step(h, t, 0.01);
        t += 0.01;
        ++steps;
        double ek = 0.0;
        const double mn = q.twine_mass()/25.0*1.0;
        for(int i=5; i<25; ++i) ek += 0.5*mn*pr->velocity(h, i).squaredNorm();
        emax = std::max(emax, ek*0.5 + pr->potential(h) - e0);
    }
    check(ok && emax < 0.02*std::fabs(e0), fmt("a net falling and swinging in air, %.0f steps of 0.01 s: %.1f iterations per step, largest gain of energy %.1e J", steps,
          (double)ti.stats.iterations/steps, emax));
}

static void test_drag()
{
    std::cout<<"drag, wakes"<<std::endl;
    // a rigid sheet across the current
    model m;
    auto s = std::make_unique<net_system>(nullptr, 1000.0, 9.81, "n");
    s->nu = 1.0e-6;
    s->set_current(Vec3(0.5,0,0));
    int n0;
    const net_mesh g = net_mesh::sheet(Vec3(0,0,-1), Vec3(0,1.2,0), Vec3(0,0,-1), 6, 5);
    const net_props q = twine();
    s->add_net(g, q, "n", &n0);
    for(int i=0; i<(int)g.x.size(); ++i) s->fix_node(m, n0 + i, -1);
    s->finish(m);
    net_system *p = s.get();
    m.add_load(std::move(s));
    m.initialize(0.0);
    const double F = p->part_force(m, 0.0, 0)(0), cd = screen_cd0(q.screen, q.screen.Sn, 0.5, 1e-6);
    check(near(F, 0.5*1000*1.2*0.25*cd, 1e-9), fmt("sheet: %.3f N = 1/2 rho A cd U2", F));

    // a pen: the rear half in the wake of the front
    model c;
    auto r = std::make_unique<net_system>(nullptr, 1000.0, 9.81, "n");
    auto sh = std::make_shared<net_shield>();
    r->set_shield(sh);
    r->set_current(Vec3(0.5,0,0));
    const net_mesh pen = net_mesh::circular(Vec3::Zero(), 5.0, 5.0, -0.5, -6.5, 0.0, 32, 6, 0);
    r->add_net(pen, q, "n", &n0);
    for(int i=0; i<(int)pen.x.size(); ++i) r->fix_node(c, n0 + i, -1);
    r->finish(c);
    net_system *pc = r.get();
    c.add_load(std::move(r));
    c.initialize(0.0);
    double front = 0.0, rear = 0.0, rmin = 1.0;
    int nf = 0, nr = 0;
    for(int k=0; k<(int)pc->panels().size(); ++k)
    {
        const double x = net_mesh::centroid(pen.panels[k], pen.x)(0), f = pc->shield_factors()[k];
        if(x < 0.0) {front += f; ++nf;} else {rear += f; ++nr; rmin = std::min(rmin, f);}
    }
    const double cdp = pc->panel_cd(15);            // the panel at the front (its normal along the current within half a panel)
    check(near(front/nf, 1.0, 1e-12) && rear/nr < 1.0, fmt("pen: factor of the front %.3f, of the rear %.3f (mean)", front/nf, rear/nr));
    check(near(pc->shield_factors()[0], wake_factor(cdp), 1e-3), fmt("behind the panel at the front %.4f = 1 - 0.46 cd (%.4f)", pc->shield_factors()[0], wake_factor(cdp)));
    double rc = 0.0;
    for(double f : pc->shield_factors()) rc += f != 1.0;
    check(rc >= 0.45*pc->panels().size(), fmt("%.0f of %.0f panels in a wake", rc, (double)pc->panels().size()));

    // two sheets of 1.2 m across the current, one 3 m behind the other: the wake fades over 4 widths, or over the length given
    for(double L : {0.0, 2.0})
    {
        model d;
        auto w = std::make_shared<net_shield>(L);
        net_system *two[2];
        for(int j=0; j<2; ++j)
        {
            auto b = std::make_unique<net_system>(nullptr, 1000.0, 9.81, j ? "b" : "a");
            b->set_shield(w);
            b->set_current(Vec3(0.5,0,0));
            const net_mesh h = net_mesh::sheet(Vec3(3.0*j,0,-1), Vec3(0,1.2,0), Vec3(0,0,-1), 6, 5);
            b->add_net(h, q, "n", &n0);
            for(int i=0; i<(int)h.x.size(); ++i) b->fix_node(d, n0 + i, -1);
            b->finish(d);
            two[j] = b.get();
            d.add_load(std::move(b));
        }
        d.initialize(0.0);
        const double f = 1.0 - (1.0 - wake_factor(two[0]->panel_cd(7)))*std::exp(-3.0/(L > 0.0 ? L : 4.8));
        check(near(two[1]->shield_factors()[7], f, 1e-3) && near(two[0]->shield_factors()[7], 1.0, 1e-12), fmt("3 m behind a sheet of 1.2 m: factor %.4f, by hand %.4f", two[1]->shield_factors()[7], f));
    }
}

static void test_cloth()
{
    std::cout<<"fabric"<<std::endl;
    model m;
    auto s = std::make_unique<net_system>(nullptr, 0.0, 0.0, "c");
    cloth_props c;
    c.Et = 1000.0; c.nu = 0.3; c.beta = 0.0;
    const net_mesh g = net_mesh::sheet(Vec3::Zero(), Vec3(1,0,0), Vec3(0,1,0), 3, 3);
    s->add_cloth(g, c, "c");
    s->finish(m);
    net_system *p = s.get();
    m.add_load(std::move(s));
    m.initialize(0.0);
    auto strain = [&](double ex, double ey)
    {
        for(int i=0; i<16; ++i) m.cq.segment<3>(3*i) = Vec3(ex*g.x[i](0), ey*g.x[i](1), 0.0);
        VecX f = VecX::Zero(m.ndof());
        p->eval(m, 0.0, f);
        Vec3 r = Vec3::Zero();           // the force on the edges x = 1 and y = 1
        for(int i=0; i<16; ++i)
        {
            if(g.x[i](0) > 0.99) r(0) -= f(3*i);
            if(g.x[i](1) > 0.99) r(1) -= f(3*i+1);
        }
        return r;
    };
    const double e = 1e-3;
    Vec3 r = strain(e, e);
    check(near(r(0), 1000.0/(1-0.3)*e, 3e-3) && near(r(1), r(0), 1e-9), fmt("biaxial: %.4f N/m (%.4f)", r(0), 1000.0/0.7*e));
    r = strain(e, -0.1);
    check(near(r(0), 1000.0*e, 1e-1) && std::fabs(r(1)) < 1e-9, fmt("wrinkled: %.4f N/m along the tension, %.1e across", r(0), r(1)));
    r = strain(-e, -e);
    check(r.norm() < 1e-12, "slack: nothing");
}

static void test_bag()
{
    std::cout<<"enclosed water"<<std::endl;
    model m;
    auto s = std::make_unique<net_system>(nullptr, 1000.0, 9.81, "s");
    cloth_props c;
    c.Et = 2.0e6; c.mass = 1.0; c.rho = 1000.0; c.Cdn = 0.0; c.Cdt = 0.0; c.beta = 0.02;
    const double R = 3.0, H = 4.0, head = 0.05;
    const net_mesh g = net_mesh::circular(Vec3::Zero(), R, R, 0.6, -H, -H, 24, 6, 3);
    const int k = s->add_cloth(g, c, "bag");
    for(int i : g.top) s->fix_node(m, i, -1);
    s->set_bag(k, head, 1.2);          // a fifth more water than the flat-floored shape holds: a taut bag
    s->finish(m);
    net_system *p = s.get();
    m.add_load(std::move(s));
    const static_result res = static_solve(m, 0.0);
    m.zero_rates();
    const double pg = 0.5*24*R*R*std::sin(2*M_PI/24);
    const Vec3 Rim = p->rim_force(m, 0.0, 0);
    const double level = p->bag_level(m), V = p->bag_water(0);
    // the rim carries the water above the free surface outside, the buoyancy of the bag below it off, and the dry fabric
    const double W = 1000.0*9.81*(V - p->bag_volume_below(m, 0, 0.0)) + 9.81*c.mass*0.6*2.0*M_PI*R;
    check(res.converged && level > head && level < 0.6 && near(p->bag_volume_below(m, 0, level), V, 1e-8), fmt("static: level %.4f m, %.2f m3 below it, the water %.2f m3", level, p->bag_volume_below(m, 0, level), V));
    check(near(-Rim(2), W, 0.01), fmt("load on the rim %.0f N, the weight of the water less the buoyancy and of the fabric %.0f N", -Rim(2), W));
    // the mass of the bag as it is accelerated: f = -M a for unit accelerations of all nodes
    std::vector<triplet> T;
    p->tangent(m, 0.0, 0.0, 0.0, 1.0, T);
    double Mx = 0.0, Mz = 0.0;
    for(const auto &t : T)
    {
        if(t.row() >= 3*(int)(g.x.size() - g.top.size()) || t.col() >= 3*(int)(g.x.size() - g.top.size())) continue;
        if(t.row()%3 == 0 && t.col()%3 == 0) Mx -= t.value();
        if(t.row()%3 == 2 && t.col()%3 == 2) Mz -= t.value();
    }
    const double fabric = c.mass*g.total_area();
    check(near(Mz, 1000.0*V + fabric, 0.03), fmt("mass in heave %.0f kg, water %.0f kg", Mz, 1000.0*V));
    const double kk = 1.8412/std::sqrt(pg/M_PI), h = V/pg, r1 = 2.0/kk*1.8412*std::tanh(kk*h)/(h*1.8412*(1.8412*1.8412 - 1.0));
    check(near(Mx, 1000.0*V*(1.0 - r1) + fabric, 0.10), fmt("in sway %.0f kg and %.0f kg sloshing", Mx, 1000.0*V*r1));
}

static void test_contact()
{
    std::cout<<"contact"<<std::endl;
    // a net held at one edge, lying over a tube and hanging down behind it, in water
    model m;
    auto s = std::make_unique<net_system>(nullptr, 1000.0, 9.81, "s");
    net_props q = twine();
    q.beta = 0.01;
    q.rho_twine = 7000.0;         // wire: heavy enough in water
    int n0;
    const net_mesh g = net_mesh::sheet(Vec3(-0.5,-0.5,-2.0), Vec3(1.6,0,0), Vec3(0,1,0), 16, 5);
    s->add_net(g, q, "n", &n0);
    for(int j=0; j<=5; ++j) s->fix_node(m, n0 + 17*j, -1);
    const int a = s->add_node(m, -1, Vec3(0,-1,-2.3)), b0 = s->add_node(m, -1, Vec3(0,1,-2.3));
    s->add_tube(a, b0, 0.25);
    contact_props c;
    c.k = 500.0; c.c = 5.0; c.mu = 0.4;
    s->set_contact(c);
    s->finish(m);
    net_system *p = s.get();
    m.add_load(std::move(s));
    timeint_settings ts;
    ts.rho_inf = 0.5;
    timeint ti(ts);
    ti.initialize(m, 0.0);
    double t = 0.0;
    bool ok = true;
    for(int i=0; i<1000 && ok; ++i) {ok = ti.step(m, t, 0.01); t += 0.01;}
    double zt = 1.0, vm = 0.0;
    for(int i=0; i<(int)g.x.size(); ++i)
    {
        const Vec3 x = p->position(m, n0 + i);
        zt = std::min(zt, Vec3(x(0), 0.0, x(2) + 2.3).norm());
        vm = std::max(vm, p->velocity(m, n0 + i).norm());
    }
    double Ft = 0.0;
    const double W = (q.twine_mass() - 1000.0*q.twine_volume())*1.6*9.81;
    for(int i=0; i<=5; ++i) Ft += p->node_force(m, t, n0 + 17*i)(2);
    const double Fz = -(p->node_force(m, t, a) + p->node_force(m, t, b0))(2);
    check(ok && zt > 0.23 && vm < 0.05, fmt("a net over a tube: its nodes at least %.4f m from the axis (radius 0.25), at rest (%.1e m/s)", zt, vm));
    check(near(Fz - Ft, W, 0.05), fmt("the tube carries %.3f N, the held edge %.3f N, together the weight %.3f N", Fz, -Ft, W));

    // a weight on the seabed
    model b;
    auto r = std::make_unique<net_system>(nullptr, 1000.0, 9.81, "s");
    const int top = r->add_node(b, -1, Vec3(0,0,-2)), low = r->add_node(Vec3(0,0,-4.9));
    rope_props rp;
    rp.EA = 1e5; rp.mass = 0.1; rp.d = 0.01;
    r->add_rope(top, low, 4, rp, 3.2, "rope");
    weight_props w;
    w.mass = 50.0; w.volume = 0.02; w.CdA = 0.1;
    r->add_weight(low, w);
    r->set_seabed(std::make_shared<seabed_plane>(-5.0, 0.0, 0.0));
    r->finish(b);
    net_system *pb = r.get();
    b.add_load(std::move(r));
    timeint tj;
    tj.initialize(b, 0.0);
    t = 0.0;
    ok = true;
    for(int i=0; i<1000 && ok; ++i) {ok = tj.step(b, t, 0.01); t += 0.01;}
    const double z = pb->position(b, low)(2);
    check(ok && std::fabs(z + 5.0) < 0.05 && pb->velocity(b, low).norm() < 0.02 && pb->bar_tension(b, 0) < 15.0, fmt("a weight comes to rest on the seabed: z %.3f m, %.1e m/s, the rope to it carries %.1f N", z, pb->velocity(b, low).norm(), pb->bar_tension(b, 0)));
}

static void test_fouling()
{
    std::cout<<"biofouling"<<std::endl;
    biofouling b = biofouling::table({{0, 0.0, 0.0}, {30, 0.1, 1.0}, {60, 0.3, 4.0}});
    b.set_time(0.0, 1.0);
    check(near(b.at(45.0, 0.0, 0.2).Sn, 0.4, 1e-12) && near(b.at(45.0, 0.0, 0.2).mass, 2.5, 1e-12), "table: solidity and mass on day 45");
    b.add_washing(45.0, 0.5);
    check(near(b.at(45.0, 0.0, 0.2).Sn, 0.3, 1e-9) && near(b.at(60.0, 0.0, 0.2).Sn, 0.4, 1e-9), "washing leaves half, the growth goes on from there");
    const biofouling g = biofouling::logistic(0.2, 3.0, 40.0, 8.0);
    check(g.growth(0.0).first == 0.0 && near(g.growth(400.0).first, 0.2, 1e-9) && near(g.growth(40.0).second, 1.5, 0.02), "logistic curve");
    // on a net: the drag and the weight in air grow
    model m;
    auto s = std::make_unique<net_system>(nullptr, 1025.0, 9.81, "n");
    s->set_current(Vec3(0.5,0,0));
    int n0;
    const net_mesh sh = net_mesh::sheet(Vec3(0,0,-1), Vec3(0,1,0), Vec3(0,0,-1), 4, 4);
    const net_props q = twine();
    s->add_net(sh, q, "n", &n0);
    for(int i=0; i<25; ++i) s->fix_node(m, n0 + i, -1);
    auto f = std::make_shared<biofouling>(biofouling::table({{0, 0.0, 0.0}, {30, 0.1, 1.0}}));
    f->set_time(30.0, 0.0);
    s->set_fouling(0, f);
    s->finish(m);
    net_system *p = s.get();
    m.add_load(std::move(s));
    m.initialize(0.0);
    screen_props a = q.screen;
    a.d = square_mesh_twine(q.screen.Sn + 0.1, q.l);
    const double cd = screen_cd0(a, q.screen.Sn + 0.1, 0.5, p->nu);
    check(near(p->part_force(m, 0.0, 0)(0), 0.5*1025*0.25*cd, 1e-9), "drag of the fouled net from its solidity and twine");
}

static void test_restart()
{
    std::cout<<"restart"<<std::endl;
    auto run = [&](model &m, timeint &ti, double t0, int n, double h)
    {
        bool ok = true;
        for(int i=0; i<n && ok; ++i) ok = ti.step(m, t0 + i*h, h);
        return ok;
    };
    model a;
    a.add_load(std::make_unique<gravity_load>());
    net_system *pa = everything(a);
    timeint ta;
    ta.initialize(a, 0.0);
    bool ok = run(a, ta, 0.0, 40, 0.02);
    std::vector<double> v;
    ta.save_state(v);
    a.save_state(v);
    ok = ok && run(a, ta, 0.8, 20, 0.02);
    model b;
    b.add_load(std::make_unique<gravity_load>());
    net_system *pb = everything(b);
    timeint tb;
    tb.initialize(b, 0.0);
    size_t k = 0;
    ok = ok && tb.load_state(b, v, k) && b.load_state(v, k) && k == v.size();
    ok = ok && run(b, tb, 0.8, 20, 0.02);
    if(!ok) std::cout<<ta.failure()<<tb.failure();
    check(ok && (a.cq - b.cq).cwiseAbs().maxCoeff() == 0.0 && a.bodies[0].x == b.bodies[0].x, fmt("everything together, 60 steps of 0.02 s, restarted after 40: difference %.1e (%.1f iterations per step, %.0f retries)",
          (a.cq - b.cq).cwiseAbs().maxCoeff(), (double)ta.stats.iterations/ta.stats.steps, (double)ta.stats.retries));
    (void)pa; (void)pb;
}

static void test_wall()
{
    std::cout<<"fabric as a wall of the water"<<std::endl;
    model m;
    auto s = std::make_unique<net_system>(nullptr, 1000.0, 9.81, "w");
    cloth_props c;
    c.Et = 1.0e5; c.mass = 1.0; c.rho = 1000.0; c.Cdn = 1.0; c.Cdt = 0.1; c.beta = 0.0;
    const net_mesh g = net_mesh::sheet(Vec3::Zero(), Vec3(1,0,0), Vec3(0,0,-1), 4, 4);
    const int k = s->add_cloth(g, c, "w");
    const int w = s->set_wall(k);
    s->finish(m);
    net_system *p = s.get();
    m.add_load(std::move(s));
    m.initialize(0.0);
    // a pressure on it: the nodes take the forces given, with the part linear in the velocity and the mass
    net_system::wall_load l;
    const int n = (int)p->wall_nodes(w).size();
    double A = 0.0;
    std::vector<double> an(n, 0.0);
    for(const auto &t : p->wall_triangles(w))
    {
        const Vec3 a = 0.5*(g.x[p->wall_nodes(w)[t[1]]] - g.x[p->wall_nodes(w)[t[0]]]).cross(g.x[p->wall_nodes(w)[t[2]]] - g.x[p->wall_nodes(w)[t[0]]]);
        A += a.norm();
        for(int i : t) an[i] += a.norm()/3.0;
    }
    const double pr = 50.0, C = 200.0, M = 30.0, v0 = 0.02, h = 0.01;
    const Mat3 N = Vec3::UnitY()*Vec3::UnitY().transpose();
    for(int i=0; i<n; ++i)
    {
        l.f.push_back(pr*an[i]*Vec3::UnitY());
        l.C.push_back(C*an[i]*N);
        l.M.push_back(M*an[i]*N);
        l.v.push_back(v0*Vec3::UnitY());
    }
    p->set_wall_load(w, l);
    timeint_settings ts;
    ts.rho_inf = 0.0;
    timeint ti(ts);
    ti.initialize(m, 0.0);
    double t = 0.0;
    for(int i=0; i<400; ++i, t+=h) ti.step(m, t, h);
    // all nodes alike: (m + M) dv/dt = p - C (v - v0), no drag of its own in 4 s
    const double ve = v0 + pr/C, v = p->velocity(m, 0)(1);
    check(near(A, 1.0, 1e-12) && near(v, ve, 1e-6), fmt("end velocity %.6f m/s, p/C + v0 = %.6f", v, ve));
    check(near(p->part_force(m, t, k)(1), pr, 1e-9), fmt("force of the water %.4f N", p->part_force(m, t, k)(1)));
    // the same step again after retry: the same state; other loads change it
    std::vector<double> a, b;
    ti.solve(m, t, h);
    const double v1 = p->velocity(m, 5)(1);
    ti.retry(m);
    for(Vec3 &f : l.f) f *= 3.0;
    p->set_wall_load(w, l);
    ti.solve(m, t, h);
    const double v2 = p->velocity(m, 5)(1);
    ti.retry(m);
    for(Vec3 &f : l.f) f /= 3.0;
    p->set_wall_load(w, l);
    ti.solve(m, t, h);
    check(near(p->velocity(m, 5)(1), v1, 1e-9) && v2 > v1 + 0.01, fmt("repeated steps: %.6f, with three times the load %.6f m/s", v1, v2));
}


int main()
{
    test_screen();
    test_mesh();
    test_tangent();
    test_rope();
    test_slack();
    test_drag();
    test_cloth();
    test_bag();
    test_wall();
    test_contact();
    test_fouling();
    test_restart();
    std::cout<<(nfail ? "FAILED: " : "all passed")<<(nfail ? std::to_string(nfail) : "")<<std::endl;
    return nfail ? 1 : 0;
}
