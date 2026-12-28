// REEF3D::CORAL unit test of the wind turbine rotor in the multibody model (coral/aero/coral_rotor, coral_rotor_aero,
// coral/structure/coral_drivetrain, coral_blade_table): a three-bladed rotor of the Glauert optimum design in
// uniform axial wind = the steady blade element momentum (rotor_steady) at any azimuth; cone (Vx and Vy of the coned
// element); spin-up of the free rotor against J domega/dt = Q(omega) of the steady rotor; the k omega^2 generator
// settles where Q(omega) = K omega^2; constant torque and the slip generator; torsion of the flexible drivetrain at
// its natural frequency; yawed inflow with the skewed wake (yaw angle, larger induction downwind; the skew from the
// inflow averaged over the stations, a cross flow only off the hub); tower potential
// flow; mass and inertia of hub and blades (flexible: the table's integral, also with stations inside the
// elements); a damping ratio per blade mode (blade_zeta); ElastoDyn's blade file (with and without PitchAxis); the keyword with its
// channels; the gyroscopic whirl of the spinning rotor on a nacelle with tilt and yaw springs (analytic frequencies,
// no energy drift; with a generator behind a gearbox, rigid or on its own body: the angular momentum J_gen N Omega);
// the gearbox's reaction of the generator's inertia on the nacelle (roll and torsion modes, the angular momentum); the
// idling rotor at rest, feathered (starts, the element load continuous through Vy = 0); the pitch
// actuator under a steady moment about the pitch axis (with its integral action the blade holds the command, without
// it sits off by M/k; the static equilibrium starts the run on the command).
// Architect: Hans Bihs
#include"coral/aero/coral_rotor.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_timeint.h"
#include"coral/core/coral_force.h"
#include"coral/core/coral_static.h"
#include"coral/core/coral_rotation.h"
#include"coral/structure/coral_linear6.h"
#include"coral/io/coral_input.h"
#include"coral/wind/coral_wind.h"
#include"coral/linear/coral_modes.h"
#include<cmath>
#include<cstdio>
#include<fstream>
#include<iostream>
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
static const double deg = M_PI/180.0;
static const double U0 = 10.0, R = 40.0, LAM = 7.0, OM = LAM*U0/R;

static airfoil thin()
{
    airfoil af;
    af.tables.emplace_back();
    polar_table &p = af.tables.back();
    for(int i=-180; i<=180; ++i)
    {
        const double a = i*deg;
        // 2 pi alpha up to 12 deg, a flat plate beyond (smooth enough for the tests)
        const double cl = std::fabs(a) < 12*deg ? 2*M_PI*a : 2*M_PI*12*deg*(a > 0 ? 1 : -1)*std::cos(a)*std::cos(a)/std::pow(std::cos(12*deg), 2);
        p.alpha.push_back(a); p.cl.push_back(cl); p.cd.push_back(0.008 + 1.2*std::sin(a)*std::sin(a)); p.cm.push_back(-0.05*std::sin(a));
    }
    return af;
}

static rotor_spec design(int n=30)
{
    rotor_spec sp;
    sp.B = 3;
    sp.hub = Vec3(0, 0, 90.0);
    sp.axis = Vec3(1, 0, 0);
    sp.R_hub = 2.0;
    sp.airfoils.push_back(thin());
    const double ad = 6.0*deg, cld = 2*M_PI*ad;
    for(int i=0; i<=n; ++i)
    {
        const double r = sp.R_hub + (R - sp.R_hub)*i/n;
        const double phi = 2.0/3.0*std::atan(1.0/(LAM*r/R));
        blade_station s;
        s.r = r;
        s.chord = std::min(8.0*M_PI*r*(1.0 - std::cos(phi))/(sp.B*cld), 4.0);
        s.twist = phi - ad;
        sp.stations.push_back(s);
    }
    sp.hub_mass = 50000.0;
    sp.hub_J = 1.0e5;
    sp.structure.frac = {0.0, 0.5, 1.0};
    sp.structure.mass = {400.0, 250.0, 100.0};
    sp.structure.pitch_axis = sp.structure.twist = sp.structure.EI_flap = sp.structure.EI_edge = {0, 0, 0};
    sp.omega0 = OM;
    sp.aero.rho = 1.225;
    return sp;
}

static double sp_twist(const rotor_spec &sp, int i) {return sp.stations[i].twist;}

static rotor_def steady_def(const rotor_spec &sp)
{
    rotor_def rd;
    rd.B = sp.B; rd.R_hub = sp.R_hub; rd.R_tip = sp.stations.back().r;
    rd.stations = sp.stations; rd.airfoils = sp.airfoils;
    return rd;
}

static void test_steady()
{
    std::cout<<"rotor in uniform axial wind = steady BEM"<<std::endl;
    rotor_spec sp = design();
    auto w = std::make_shared<wind_field>(U0, 90.0);
    model m;
    m.gravity = Vec3::Zero();
    const rotor_handles h = build_rotor(m, w, sp);
    const rotor_result rs = rotor_steady(steady_def(sp), U0, OM, 0.0, 1.225);
    double e = 0.0;
    for(double az : {0.0, 17.0, 60.0, 133.0})
    {
        // turn the rotor body to the azimuth
        const Vec3 ex(1, 0, 0);
        m.bodies[h.hub].R = Eigen::AngleAxisd(az*deg, ex).toRotationMatrix();
        m.bodies[h.hub].w = OM*m.bodies[h.hub].R.transpose()*ex;
        std::vector<station_load> L;
        h.aero->station_loads(m, 0.0, L);
        const auto v = h.aero->values(m, 0.0, L);
        e = std::max(e, std::max(std::fabs(v.T/rs.T - 1.0), std::fabs(v.Q/rs.Q - 1.0)));
    }
    check(e < 1e-10, fmt("thrust %.1f kN, torque %.1f kN m (Cp %.4f) = rotor_steady at four azimuths (err %.1e)", rs.T/1e3, rs.Q/1e3, rs.Cp, e));
    check(std::fabs(h.R_tip - 40.0) < 1e-12 && h.aero->stations().size()==93, "93 stations on three blades, R_tip 40 m");
    // mass and inertia: hub + three blades of 38 m with 400 - 250 - 100 kg/m (trapezoid on the 3 stations)
    const double mb = 0.5*19.0*(400 + 250) + 0.5*19.0*(250 + 100);
    const double Jb = 0.5*19.0*400*4.0 + 19.0*250*21.0*21.0 + 0.5*19.0*100*40.0*40.0;
    check(std::fabs(h.mass - (50000.0 + 3*mb)) < 1e-6 && std::fabs(h.J - (1e5 + 3*Jb)) < 1e-3,
          fmt("rotor mass %.0f kg, inertia %.4e kg m^2 (hub + blade point masses)", h.mass, h.J));
}

static void test_cone()
{
    std::cout<<"cone and tilt"<<std::endl;
    rotor_spec sp = design();
    sp.precone = -2.5*deg;
    const double tilt = 5.0*deg;
    sp.axis = Vec3(std::cos(tilt), 0, -std::sin(tilt));
    auto w = std::make_shared<wind_field>(U0, 90.0);
    model m;
    const rotor_handles h = build_rotor(m, w, sp);
    std::vector<station_load> L;
    h.aero->station_loads(m, 0.0, L);
    // a coned element in tilted wind: Vx = U (cone/tilt), Vy = Omega r cos(cone) +- the in-plane wind, r in the plane
    const aero_station &s = h.aero->stations()[20];
    const Vec3 P = m.body(h.hub).point(s.s), n = L[20].n, t = L[20].t;
    const Vec3 V = Vec3(U0, 0, 0) - m.body(h.hub).point_velocity(s.s);
    const double rr = sp.stations[20].r*std::cos(sp.precone);
    const Vec3 d = P - sp.hub, e = sp.axis.normalized();
    check(std::fabs((d - d.dot(e)*e).norm() - rr) < 1e-9 && std::fabs(n.dot(e) - std::cos(sp.precone)) < 1e-12 && std::fabs(t.dot(e)) < 1e-12
          && std::fabs(L[20].theta - sp.stations[20].twist) < 1e-12,
          fmt("blade 1 coned upwind by 2.5 deg: in-plane radius %.4f m, normal tilted by the cone, theta = twist from the chord", rr));
    bem_element el;
    el.r = rr; el.chord = s.chord; el.theta = sp.stations[20].twist; el.R = 40*std::cos(sp.precone); el.R_hub = 2*std::cos(sp.precone); el.B = 3;
    el.af = &sp.airfoils[0];
    bem_options o;
    // the skewed wake from the tilt (5 deg): its factor
    const bem_result b0 = bem_solve(el, V.dot(n), -V.dot(t), 1.225, o);
    const double gam = tilt, chi = (0.6*b0.a + 1)*gam;
    const Vec3 dr = d - d.dot(e)*e, cr = (Vec3(U0, 0, 0) - U0*std::cos(tilt)*e).normalized();
    const double K = 15*M_PI/32*(rr/el.R)*std::tan(0.5*chi)*dr.dot(cr)/rr;
    const bem_result b = bem_solve(el, V.dot(n), -V.dot(t), 1.225, o, K);
    check(std::fabs(L[20].bem.fn - b.fn) < 1e-9*std::fabs(b.fn) && std::fabs(L[20].bem.a - b.a) < 1e-12,
          fmt("the station's element = BEM of its own Vx %.3f, Vy %.3f m/s with the tilt's skew factor %.4f", V.dot(n), -V.dot(t), K));
    const auto v = h.aero->values(m, 0.0, L);
    check(std::fabs(v.yaw - tilt) < 1e-12, fmt("skew angle of the inflow = the tilt (%.2f deg)", v.yaw/deg));
}

static void test_spinup()
{
    std::cout<<"free rotor spin-up, k omega^2 generator, constant torque, slip"<<std::endl;
    rotor_spec sp = design(15);
    sp.omega0 = 0.6;
    auto w = std::make_shared<wind_field>(U0, 90.0);
    model m;
    m.gravity = Vec3::Zero();
    rotor_handles h = build_rotor(m, w, sp);
    timeint ti;
    ti.initialize(m, 0.0);
    const double dt = 0.05;
    // reference: J domega/dt = Q(omega) with RK4 on rotor_steady
    const rotor_def rd = steady_def(sp);
    auto Q = [&](double om) {return rotor_steady(rd, U0, om, 0.0, 1.225).Q;};
    double om = 0.6, emax = 0.0;
    for(int i=0; i<200; ++i)
    {
        ti.step(m, i*dt, dt);
        const double k1 = Q(om)/h.J, k2 = Q(om + 0.5*dt*k1)/h.J, k3 = Q(om + 0.5*dt*k2)/h.J, k4 = Q(om + dt*k3)/h.J;
        om += dt/6*(k1 + 2*k2 + 2*k3 + k4);
        emax = std::max(emax, std::fabs(h.drive->omega_rotor(m) - om));
    }
    check(emax < 1e-3*om, fmt("free rotor from 0.6 rad/s: %.4f rad/s after 10 s, the torque balance %.4f (largest difference %.1e)", h.drive->omega_rotor(m), om, emax));

    // k omega^2: equilibrium Q(omega) = K omega^2 with K = Q(OM)/OM^2
    rotor_spec s2 = design(15);
    const double K = Q(OM)/(OM*OM);
    s2.omega0 = 1.6;
    s2.dt.law = generator_law::k_omega2; s2.dt.K = K;
    model m2;
    m2.gravity = Vec3::Zero();
    rotor_handles h2 = build_rotor(m2, w, s2);
    timeint t2;
    t2.initialize(m2, 0.0);
    for(int i=0; i<3000; ++i) t2.step(m2, i*dt, dt);
    const double ws = h2.drive->omega_rotor(m2);
    check(std::fabs(ws/OM - 1.0) < 1e-4, fmt("k omega^2 generator settles at %.5f rad/s, where Q = K omega^2 (%.5f)", ws, OM));
    std::vector<std::string> nm; std::vector<double> vv;
    h2.drive->channel_names(nm); h2.drive->channel_values(m2, 150.0, vv);
    check(nm[3]=="rotor_dt_P_gen" && std::fabs(vv[3]/(Q(ws)*ws) - 1.0) < 1e-3, fmt("generator power %.1f kW = aerodynamic power", vv[3]/1e3));

    // gearbox 50: generator torque Q/50 on the high-speed shaft at 50 OM holds the speed (constant torque)
    rotor_spec s3 = design(15);
    s3.dt.N = 50.0; s3.dt.law = generator_law::constant; s3.dt.T = Q(OM)/50.0; s3.J_gen = 20.0;
    model m3;
    m3.gravity = Vec3::Zero();
    rotor_handles h3 = build_rotor(m3, w, s3);
    timeint t3;
    t3.initialize(m3, 0.0);
    for(int i=0; i<100; ++i) t3.step(m3, i*dt, dt);
    check(std::fabs(h3.drive->omega_rotor(m3)/OM - 1.0) < 1e-6 && std::fabs(h3.drive->omega_hss(m3)/(50*OM) - 1.0) < 1e-6,
          "constant torque Q/N on the high-speed shaft (N = 50) holds the design speed");
    // slip generator with a steep slope: the speed stays near the synchronous one
    rotor_spec s4 = design(15);
    s4.omega0 = 1.0;
    s4.dt.law = generator_law::slip; s4.dt.slope = 1.0e8; s4.dt.omega_sync = 1.2;
    model m4;
    m4.gravity = Vec3::Zero();
    rotor_handles h4 = build_rotor(m4, w, s4);
    timeint t4;
    t4.initialize(m4, 0.0);
    for(int i=0; i<200; ++i) t4.step(m4, i*dt, dt);
    const double sl = h4.drive->omega_rotor(m4) - 1.2;
    check(std::fabs(sl - Q(1.2 + sl)/1.0e8) < 1e-9, fmt("slip generator: slip %.2e rad/s = Q/slope", sl));
}

static void test_torsion()
{
    std::cout<<"flexible drivetrain"<<std::endl;
    rotor_spec sp = design(15);
    sp.omega0 = 0.0;
    sp.aero.rho = 0.0;                 // no aerodynamic load
    sp.dt.N = 97.0; sp.J_gen = 534.116; sp.dt.k = 8.676e8; sp.dt.c = 0.0;
    auto w = std::make_shared<wind_field>(0.0, 90.0);
    model m;
    m.gravity = Vec3::Zero();
    rotor_handles h = build_rotor(m, w, sp);
    m.bodies[h.gen].w = Vec3(0.01, 0, 0);     // the generator side starts to turn
    timeint_settings ts;
    ts.rho_inf = 1.0;
    timeint ti(ts);
    ti.initialize(m, 0.0);
    const double Jr = h.J, Jg = 534.116*97*97;
    const double fn = std::sqrt(8.676e8*(Jr + Jg)/(Jr*Jg))/(2*M_PI);
    const double dt = 1.0/(fn*200.0);
    double tp = 0.0, last = 0.0, prev = h.drive->shaft_torque(m);
    int nz = 0;
    for(int i=0; i<2000; ++i)
    {
        ti.step(m, i*dt, dt);
        const double T = h.drive->shaft_torque(m);
        if(prev < 0.0 && T >= 0.0)
        {
            const double tz = (i + prev/(prev - T))*dt;
            if(nz++ > 0) tp = tz - last;
            last = tz;
        }
        prev = T;
    }
    check(nz > 3 && std::fabs(1.0/tp/fn - 1.0) < 2e-3, fmt("torsion at %.4f Hz = sqrt(k (J_r + N^2 J_g)/(J_r N^2 J_g))/2 pi = %.4f Hz", 1.0/tp, fn));
    const double Lr = Jr*h.drive->omega_rotor(m) + Jg*m.body(h.gen).w(0);
    check(std::fabs(Lr - Jg*0.01) < 1e-6*Jg*0.01, "angular momentum of rotor and generator kept");
}

static void test_yaw_tower()
{
    std::cout<<"yawed inflow, tower potential flow"<<std::endl;
    rotor_spec sp = design();
    auto w = std::make_shared<wind_field>(U0, 90.0, 30.0*deg);
    model m;
    const rotor_handles h = build_rotor(m, w, sp);
    std::vector<station_load> L;
    // blade 1 horizontal: on the downwind side of the cross flow (the cross flow points to +y, blade 1 at azimuth
    // -90 deg points along +y for the clockwise rotor)
    m.bodies[h.hub].R = Eigen::AngleAxisd(-90.0*deg, Vec3::UnitX()).toRotationMatrix();
    h.aero->station_loads(m, 0.0, L);
    const auto v = h.aero->values(m, 0.0, L);
    const Vec3 P1 = L[20].P - sp.hub;
    // the same station on the opposite side: rotate the rotor by 180 deg
    m.bodies[h.hub].R = Eigen::AngleAxisd(90.0*deg, Vec3::UnitX()).toRotationMatrix();
    std::vector<station_load> L2;
    h.aero->station_loads(m, 0.0, L2);
    check(std::fabs(v.yaw - 30*deg) < 1e-12 && P1(1) > 0.0 && L[20].bem.a > L2[20].bem.a,
          fmt("yaw 30 deg: induction a %.4f on the downwind side, %.4f upwind", L[20].bem.a, L2[20].bem.a));
    const rotor_result rs = rotor_steady(steady_def(sp), U0, OM, 0.0, 1.225);
    check(v.T < rs.T && v.T > 0.6*rs.T, fmt("thrust %.0f kN, %.0f kN without yaw", v.T/1e3, rs.T/1e3));

    rotor_spec st = design();
    st.aero.tower = true;
    st.aero.tower_base = Vec3(5.0, 0, 0); st.aero.tower_top = Vec3(5.0, 0, 88.0);
    st.aero.D_base = 6.0; st.aero.D_top = 4.0;
    auto w0 = std::make_shared<wind_field>(U0, 90.0);
    model mt;
    const rotor_handles ht = build_rotor(mt, w0, st);
    const Vec3 u(U0, 0, 0);
    // at z = 44 the diameter is 5 m: 2 radii upstream and 2 radii to the side
    const Vec3 a = ht.aero->tower_influence(mt, Vec3(0.0, 0, 44.0), u), b = ht.aero->tower_influence(mt, Vec3(5.0, 5.0, 44.0), u);
    const Vec3 c = ht.aero->tower_influence(mt, Vec3(2.5, 2.5, 44.0), u), d = ht.aero->tower_influence(mt, Vec3(0.0, 0, 95.0), u);
    check(std::fabs(a(0) + 0.25*U0) < 1e-12 && std::fabs(b(0) - 0.25*U0) < 1e-12 && std::fabs(b(1)) < 1e-12
          && std::fabs(c(1) + 2*U0*(-1.0*1.0)/4.0) < 1e-12 && d.norm()==0.0,
          "potential flow: u 0.75 U two radii upstream, 1.25 U beside, v at 45 deg, nothing above the tower top");
}

static void test_pitch()
{
    std::cout<<"pitch bearings and actuators"<<std::endl;
    auto w = std::make_shared<wind_field>(U0, 90.0);
    rotor_spec a = design(), b = design();
    a.pitch = b.pitch = 5.0*deg;
    b.pitch_joints = true;
    model ma, mb;
    const rotor_handles ha = build_rotor(ma, w, a), hb = build_rotor(mb, w, b);
    std::vector<station_load> La, Lb;
    ha.aero->station_loads(ma, 0.0, La); hb.aero->station_loads(mb, 0.0, Lb);
    const auto va = ha.aero->values(ma, 0.0, La), vb = hb.aero->values(mb, 0.0, Lb);
    check(hb.pitch_bodies.size()==3 && std::fabs(vb.T/va.T - 1.0) < 1e-10 && std::fabs(vb.Q/va.Q - 1.0) < 1e-10
          && std::fabs(Lb[20].theta - (sp_twist(b, 20) + 5.0*deg)) < 1e-12,
          fmt("pitch 5 deg in the geometry (pitch bearings) = in the aerodynamics: thrust %.1f kN, torque %.1f kN m", vb.T/1e3, vb.Q/1e3));
    check(std::fabs(hb.mass - ha.mass) < 1e-6 && std::fabs(hb.J - ha.J) < 1e-3, "the same rotor mass and inertia");
    // step of the command from 5 to 10 deg, no aerodynamic load: second-order response, 2 Hz, damping 0.7
    rotor_spec c = design(10);
    c.omega0 = 0.0; c.aero.rho = 0.0; c.pitch = 5.0*deg; c.pitch_joints = true;
    c.pitch_ki = 0.0;
    model mc;
    mc.gravity = Vec3::Zero();
    const rotor_handles hc = build_rotor(mc, w, c);
    hc.pitch->set_command_all(10.0*deg);
    timeint_settings ts;
    ts.rho_inf = 1.0;
    timeint ti(ts);
    ti.initialize(mc, 0.0);
    double peak = 0.0, tpeak = 0.0;
    const double dt = 0.002;
    for(int i=0; i<1000; ++i)
    {
        ti.step(mc, i*dt, dt);
        const double th = hc.pitch->angle(mc, 1);
        if(th > peak) {peak = th; tpeak = (i + 1)*dt;}
    }
    const double z = 0.7, wn = 2*M_PI*2.0, wd = wn*std::sqrt(1 - z*z);
    const double over = std::exp(-z*M_PI/std::sqrt(1 - z*z));
    check(std::fabs((peak - 5.0*deg)/(5.0*deg) - (1.0 + over)) < 2e-3 && std::fabs(tpeak - M_PI/wd) < 0.01
          && std::fabs(hc.pitch->angle(mc, 2) - 10.0*deg) < 1e-5,
          fmt("command step 5 -> 10 deg: overshoot %.2f %% at %.3f s (second order: %.2f %% at %.3f s), settles at 10 deg",
              ((peak - 5.0*deg)/(5.0*deg) - 1)*100, tpeak, over*100, M_PI/wd));
    // a steady moment about the pitch axis of blade 1 (the aerodynamic moment, the thrust on a prebent blade), 0.02 k:
    // the second-order actuator alone leaves the blade 0.02 rad off its command, the integral action brings it back
    double off[2], ini = 0.0, drift = 0.0;
    for(int q=0; q<3; ++q)
    {
        rotor_spec d = c;
        d.pitch_ki = q==0 ? 0.0 : 0.2;
        model md;
        md.gravity = Vec3::Zero();
        const rotor_handles hd = build_rotor(md, w, d);
        const double Mp = 0.02*hd.pitch->k;
        const rigid_body &pb = md.bodies[hd.pitch_bodies[0]];
        // the pitch axis of blade 1 (up at azimuth 0), positive towards feather
        const Vec3 ax = hd.pitch_joints[0]->axis(md);
        md.add_load(std::make_unique<point_force>(md, hd.pitch_bodies[0], pb.x, Vec3::Zero(), Vec3(Mp*ax)));
        // the rotor held about its shaft (a free rotor has no static equilibrium)
        Mat6 Kh = Mat6::Zero();
        Kh(3, 3) = 1.0e9;
        md.add_load(std::make_unique<linear6>(md, hd.hub, md.bodies[hd.hub].x, Kh, Mat6::Zero()));
        if(q==2)
        {
            // static equilibrium first: the actuator holds the blade, the integral takes over the torque
            const static_result sr = static_solve(md, 0.0);
            ini = sr.converged ? std::fabs(hd.pitch->angle(md, 0) - 5.0*deg) : 1.0;
        }
        timeint ti2(ts);
        ti2.initialize(md, 0.0);
        for(int i=0; i<2500; ++i)
        {
            ti2.step(md, i*dt, dt);
            if(q==2) drift = std::max(drift, std::fabs(hd.pitch->angle(md, 0) - 5.0*deg));
        }
        if(q < 2) off[q] = hd.pitch->angle(md, 0) - 5.0*deg;
        if(ti2.stats.failures) drift = 1.0;
    }
    check(std::fabs(std::fabs(off[0]) - 0.02) < 1e-5 && std::fabs(off[1]) < 1e-6,
          fmt("steady pitch moment 0.02 k: off the command by %.4f deg without, %.2e deg with the integral action", off[0]/deg, off[1]/deg));
    check(ini > 0.0 && ini < 1e-5 && drift < 1e-5, fmt("after the static equilibrium: %.2e deg off (the stiff hold), at most %.2e deg in 5 s", ini/deg, drift/deg));
}

// a uniform blade: mass 300 kg/m, EI flap 5e9, edge 1e10
static blade_structure uniform_blade()
{
    blade_structure b;
    b.frac = {0.0, 1.0};
    b.mass = {300.0, 300.0};
    b.EI_flap = {5.0e9, 5.0e9};
    b.EI_edge = {1.0e10, 1.0e10};
    b.twist = {0.0, 0.0};
    b.pitch_axis = {0.25, 0.25};
    return b;
}

static void test_flexible()
{
    std::cout<<"flexible blades"<<std::endl;
    auto w = std::make_shared<wind_field>(U0, 90.0);
    // undeformed: the stations on the nodes give the rigid rotor's loads
    rotor_spec a = design(), b = design();
    b.blade_elements = 12;
    model ma, mb;
    const rotor_handles ha = build_rotor(ma, w, a), hb = build_rotor(mb, w, b);
    std::vector<station_load> La, Lb;
    ha.aero->station_loads(ma, 0.0, La); hb.aero->station_loads(mb, 0.0, Lb);
    const auto va = ha.aero->values(ma, 0.0, La), vb = hb.aero->values(mb, 0.0, Lb);
    check(hb.blade_nodes.size()==3 && hb.blade_nodes[0].size()==13 && std::fabs(vb.T/va.T - 1.0) < 1e-10 && std::fabs(vb.Q/va.Q - 1.0) < 1e-10,
          fmt("12 beam elements per blade: the undeformed rotor's thrust %.1f kN and torque %.1f kN m = the rigid one's", vb.T/1e3, vb.Q/1e3));

    // the blade mass: the table's integral, also with stations inside the elements, on 1 kg pitch bearings
    {
        rotor_spec p = design();
        p.structure.frac = {0.0, 0.13, 1.0};
        p.structure.mass = {400.0, 900.0, 100.0};
        p.structure.EI_flap = p.structure.EI_edge = {1e10, 1e9, 1e8};
        p.structure.pitch_axis = p.structure.twist = {0, 0, 0};
        p.blade_elements = 12;
        p.pitch_joints = true;
        model mp;
        build_rotor(mp, w, p);
        double mbl = 0.0;
        for(const rigid_body &q : mp.bodies)
            if(q.name.find("_b") != std::string::npos || q.name.find("_pitch") != std::string::npos) mbl += q.mass;
        for(const auto &q : mp.point_masses) mbl += q.mass;
        const double Lb = R - p.R_hub, mt = Lb*(0.5*(400.0 + 900.0)*0.13 + 0.5*(900.0 + 100.0)*0.87);
        check(std::fabs(mbl - 3.0*(mt + 1.0)) < 1e-6*mt, fmt("flexible blades: %.3f kg = 3 x (the table's integral %.3f kg + a 1 kg bearing)", mbl, 3.0*(mt + 1.0)));
    }

    // the uniform cantilever blade at rest: first flap and edge frequencies 3.516/(2 pi) sqrt(EI/(m L^4))
    rotor_spec u = design(10);
    u.R_hub = 0.0;
    for(size_t i=0; i<u.stations.size(); ++i) u.stations[i].r = 40.0*i/(u.stations.size() - 1);
    u.structure = uniform_blade();
    u.blade_elements = 20;
    u.omega0 = 0.0; u.aero.rho = 0.0;
    model mu;
    mu.gravity = Vec3::Zero();
    build_rotor(mu, w, u);
    const mode_result mr = modes(mu, 0.0, 10);
    const double ff = 3.516/(2*M_PI)*std::sqrt(5.0e9/(300.0*std::pow(40.0, 4))), fe = ff*std::sqrt(2.0);
    int nf = 0, ne = 0;
    double ef = 0.0, ee = 0.0;
    for(int i=0; i<mr.frequency.size(); ++i)
    {
        const double f = mr.frequency(i);
        if(std::fabs(f/ff - 1.0) < 0.02) {++nf; ef = std::max(ef, std::fabs(f/ff - 1.0));}
        if(std::fabs(f/fe - 1.0) < 0.02) {++ne; ee = std::max(ee, std::fabs(f/fe - 1.0));}
    }
    check(mr.ok && nf==3 && ne >= 2 && ef < 3e-3 && ee < 3e-3,
          fmt("non-rotating: 3 flap modes at %.4f Hz (%.2f %%), the edge modes at %.4f Hz (%.2f %%; the collective one with the hub)",
              ff, ef*100, fe, ee*100));

    // blade_zeta: the ratios of the first flap, first edge and second flap mode of each blade
    {
        rotor_spec z = u;
        z.blade_zeta = {0.01, 0.02, 0.03};
        model mz;
        mz.gravity = Vec3::Zero();
        const rotor_handles hz = build_rotor(mz, w, z);
        const auto &dz = hz.blade_damping;
        const mode_result mq = modes(mz, 0.0, 24, true);
        const double f2 = ff*22.034/3.516;
        int n1 = 0, n2 = 0, n3 = 0;
        double e1 = 0.0, e2 = 0.0, e3 = 0.0;
        for(int i=0; i<mq.frequency.size(); ++i)
        {
            const double f = mq.frequency(i), d = mq.damping(i);
            if(std::fabs(f/ff - 1.0) < 0.02) {++n1; e1 = std::max(e1, std::fabs(d - 0.01));}
            if(std::fabs(f/fe - 1.0) < 0.02) {++n2; e2 = std::max(e2, std::fabs(d - 0.02));}
            if(std::fabs(f/f2 - 1.0) < 0.02) {++n3; e3 = std::max(e3, std::fabs(d - 0.03));}
        }
        check(mq.ok && dz.size()==3 && n1==3 && n2 >= 2 && n3==3 && e1 < 1e-6 && e2 < 1e-5 && e3 < 1e-5,
              fmt("blade_zeta 1, 2, 3 %%: the damping of the first flap, first edge and second flap modes off by %.1e, %.1e, %.1e", e1, e2, e3));
    }

    // spinning at 4 rad/s: the flap frequency in the rotating frame rises to sqrt(w0^2 + 1.193 Omega^2) (Southwell)
    rotor_spec r = u;
    r.omega0 = 4.0;
    model mr2;
    mr2.gravity = Vec3::Zero();
    const rotor_handles hr = build_rotor(mr2, w, r);
    const std::vector<int> &bn = hr.blade_nodes[0];
    const Vec3 e(1, 0, 0);
    for(size_t q=1; q<bn.size(); ++q)
    {
        const double x = (double)q/(bn.size() - 1);
        mr2.bodies[bn[q]].v += 0.05*x*x*e;
    }
    timeint ti;
    ti.initialize(mr2, 0.0);
    const double dt = 0.004;
    std::vector<double> tip;
    for(int i=0; i<5000; ++i)
    {
        ti.step(mr2, i*dt, dt);
        tip.push_back((mr2.body(bn.back()).x - mr2.body(hr.hub).x).dot(e));
    }
    // frequency from the zero crossings of the flap deflection about its mean
    double mean = 0.0;
    for(double x : tip) mean += x/tip.size();
    double t0 = -1, t1 = -1;
    int nz = 0;
    for(size_t i=1; i<tip.size(); ++i)
        if(tip[i-1] < mean && tip[i] >= mean)
        {
            const double tz = (i - 1 + (mean - tip[i-1])/(tip[i] - tip[i-1]))*dt;
            if(t0 < 0) t0 = tz;
            t1 = tz; ++nz;
        }
    const double fr = (nz - 1)/(t1 - t0);
    const double w0 = 2*M_PI*ff, fs = std::sqrt(w0*w0 + 1.193*16.0)/(2*M_PI);
    check(std::fabs(fr/fs - 1.0) < 0.01, fmt("rotating at 4 rad/s: flap at %.4f Hz, Southwell %.4f Hz (%.4f Hz at rest)", fr, fs, ff));
    check(std::fabs(hr.drive->omega_rotor(mr2) - 4.0) < 0.01, fmt("rotor speed kept: %.4f rad/s", hr.drive->omega_rotor(mr2)));
}

static void test_input()
{
    std::cout<<"keyword"<<std::endl;
    {
        std::ofstream f("rotor_test_af.dat");
        f<<"! plain polar\n";
        const airfoil af = thin();
        for(size_t i=0; i<af.tables[0].alpha.size(); ++i)
            f<<af.tables[0].alpha[i]/deg<<" "<<af.tables[0].cl[i]<<" "<<af.tables[0].cd[i]<<" "<<af.tables[0].cm[i]<<"\n";
        std::ofstream b("rotor_test_blade.dat");
        const rotor_spec sp = design(10);
        b<<"------- AERODYN v15.00.* BLADE DEFINITION INPUT FILE ----\ntest\n====== Blade Properties ====\n"
         <<sp.stations.size()<<"   NumBlNds\nBlSpn BlCrvAC BlSwpAC BlCrvAng BlTwist BlChord BlAFID\n(m) (m) (m) (deg) (deg) (m) (-)\n";
        for(const blade_station &s : sp.stations)
            b<<s.r - 2.0<<" 0 0 0 "<<s.twist/deg<<" "<<s.chord<<" 1\n";
        std::ofstream e("rotor_test_ed.dat");
        e<<"------- ELASTODYN V1.00.* INDIVIDUAL BLADE INPUT FILE ----\ntest\n---- BLADE PARAMETERS ----\n"
         <<"          3   NBlInpSt    - Number of blade input stations (-)\n     1.0   AdjBlMs\n     1.0   AdjFlSt\n     1.0   AdjEdSt\n"
         <<"---- DISTRIBUTED BLADE PROPERTIES ----\nBlFract PitchAxis StrcTwst BMassDen FlpStff EdgStff\n(-) (-) (deg) (kg/m) (Nm^2) (Nm^2)\n"
         <<"0.0 0.25 13.3 400 1e10 1e10\n0.5 0.30 5.0 250 1e9 2e9\n1.0 0.25 0.1 100 1e7 2e7\n"
         <<"---- BLADE MODE SHAPES ----\n    0.0622   BldFl1Sh(2)\n    1.7254   BldFl1Sh(3)\n";
    }
    coral_case c;
    c.read_string("time dt 0.05 end 1\n"
                  "gravity 0 0 0\n"
                  "wind steady U 10 z_ref 90\n"
                  "body nacelle mass 1000 cog 0 0 90\n"
                  "joint yaw fixed ground nacelle point 0 0 90\n"
                  "rotor rotor hub 0 0 90 axis 1 0 0 R_hub 2 blade rotor_test_blade.dat airfoils 1 rotor_test_af.dat \\\n"
                  "   structure rotor_test_ed.dat hub_mass 50000 hub_inertia 1e5 nacelle nacelle rpm 16.71127 \\\n"
                  "   gearbox 50 gen_inertia 20 generator k_omega2 0.1\n", ".");
    std::remove("rotor_test_af.dat"); std::remove("rotor_test_blade.dat"); std::remove("rotor_test_ed.dat");
    load *ra = nullptr, *dt = nullptr;
    for(auto &l : c.m.load_list)
    {
        if(l->name()=="rotor") ra = l.get();
        if(l->name()=="rotor_dt") dt = l.get();
    }
    check(ra && dt && c.m.find_body("rotor_hub") >= 0 && c.joints.count("rotor_shaft"), "rotor, drivetrain, hub body and shaft joint from the keyword");
    if(!ra) return;
    std::vector<std::string> n;
    std::vector<double> v;
    ra->channel_names(n);
    ra->channel_values(c.m, 0.0, v);
    const rotor_spec sp = design(10);
    const rotor_result rs = rotor_steady(steady_def(sp), U0, OM, 0.0, 1.225);
    check(n.size()==17 && n[2]=="rotor_T" && std::fabs(v[1] - OM*30/M_PI) < 1e-3 && std::fabs(v[2]/rs.T - 1.0) < 1e-5 && std::fabs(v[5]/rs.Cp - 1.0) < 1e-5,
          fmt("channels: rpm %.3f, thrust %.1f kN, Cp %.4f as the steady rotor", v[1], v[2]/1e3, v[5]));
    check(v[11] > 0.0 && v[12] > 0.0, fmt("blade 1 root moments out of plane %.0f kN m, in plane %.0f kN m", v[11]/1e3, v[12]/1e3));
    auto err = [](const std::string &s)
    {
        try {coral_case k; k.read_string(s, ".");} catch(const std::exception &e) {return std::string(e.what());}
        return std::string();
    };
    check(err("rotor r hub 0 0 90 axis 1 0 0 R_hub 2 blade x.dat airfoils 1 a.dat\n").find("needs a wind") != std::string::npos, "rotor without wind: error");
    // ElastoDyn's blade file of OpenFAST 3.5 and later: no PitchAxis column, the columns by the header's names
    {
        const std::string head = "------- ELASTODYN V1.00.* INDIVIDUAL BLADE INPUT FILE ----\ntest\n---- BLADE PARAMETERS ----\n"
                                 "          3   NBlInpSt    - Number of blade input stations (-)\n     1.0   AdjBlMs\n     2.0   AdjFlSt\n     1.0   AdjEdSt\n"
                                 "---- DISTRIBUTED BLADE PROPERTIES ----\n";
        blade_structure a, b;
        std::string msg;
        const bool oka = blade_structure::read_string(head + "BlFract PitchAxis StrcTwst BMassDen FlpStff EdgStff\n(-) (-) (deg) (kg/m) (Nm^2) (Nm^2)\n"
            "0.0 0.25 13.3 400 1e10 1e10\n0.5 0.25 5.0 250 1e9 2e9\n1.0 0.25 0.1 100 1e7 2e7\n---- BLADE MODE SHAPES ----\n    0.0622   BldFl1Sh(2)\n", a, msg);
        const bool okb = blade_structure::read_string(head + "BlFract StrcTwst BMassDen FlpStff EdgStff\n(-) (deg) (kg/m) (Nm^2) (Nm^2)\n"
            "0.0 13.3 400 1e10 1e10\n0.5 5.0 250 1e9 2e9\n1.0 0.1 100 1e7 2e7\n---- BLADE MODE SHAPES ----\n    0.0622   BldFl1Sh(2)\n", b, msg);
        check(oka && okb && a.frac==b.frac && a.twist==b.twist && a.mass==b.mass && a.EI_flap==b.EI_flap && a.EI_edge==b.EI_edge
              && b.EI_flap[1]==2e9 && b.pitch_axis[1]==0.25,
              "ElastoDyn blade file without the PitchAxis column (OpenFAST 3.5 and later): the same table, AdjFlSt applied");
    }
}


// the generator behind a gearbox about the shaft: 1/2 J_gen (N w_g - (N - 1) w_n)^2. A nacelle that rolls about the shaft
// on a spring, the hub on the flexible (or rigid) shaft, the generator: the natural frequencies of the 3 x 3 (2 x 2)
// system; without the spring a torque step of the generator leaves the total angular momentum as it is
static void test_gearbox_reaction()
{
    std::cout<<"gearbox: the generator's inertia about the shaft on the nacelle"<<std::endl;
    const double In = 3.0e6, Jr = 4.0e7, Jg = 534.116, N = 97.0, ks = 8.67637e8, kn = 4.0e8;
    const Vec3 e = Vec3(std::cos(0.1), 0.0, -std::sin(0.1));
    auto build = [&](model &m, bool flexible, bool spring, generator_law law, int &n, int &h, int &g, drivetrain *&dt)
    {
        m.gravity = Vec3::Zero();
        rigid_body b;
        b.name = "nacelle"; b.mass = 1.0e5; b.inertia = In*Mat3::Identity();
        n = m.add_body(b);
        m.add_constraint(std::make_unique<joint>(m, joint_type::revolute, -1, n, Vec3::Zero(), e, "roll"));
        if(spring)
        {
            Mat6 K = Mat6::Zero();
            K.block<3,3>(3,3) = kn*Mat3::Identity();
            m.add_load(std::make_unique<linear6>(m, n, Vec3::Zero(), K, Mat6::Zero()));
        }
        b.name = "hub"; b.mass = 1.0e5; b.inertia = Jr*Mat3::Identity();
        if(!flexible) b.inertia += N*N*Jg*e*e.transpose();
        h = m.add_body(b);
        joint &shaft = static_cast<joint&>(m.add_constraint(std::make_unique<joint>(m, joint_type::revolute, n, h, Vec3::Zero(), e, "shaft")));
        joint *gj = nullptr;
        g = h;
        if(flexible)
        {
            b.name = "gen"; b.mass = 1.0; b.inertia = N*N*Jg*Mat3::Identity();
            g = m.add_body(b);
            gj = &static_cast<joint&>(m.add_constraint(std::make_unique<joint>(m, joint_type::revolute, n, g, Vec3::Zero(), e, "gen")));
        }
        drivetrain_settings s;
        s.N = N; s.k = flexible ? ks : 0.0; s.J_gen = Jg; s.law = law; s.T = 4.0e4;
        dt = &static_cast<drivetrain&>(m.add_load(std::make_unique<drivetrain>(shaft, gj, s)));
    };
    for(bool flexible : {true, false})
    {
        model m;
        int n, h, g;
        drivetrain *dt;
        build(m, flexible, true, generator_law::none, n, h, g, dt);
        const mode_result r = modes(m, 0.0, flexible ? 3 : 2);
        const int q = flexible ? 3 : 2;
        MatX M = MatX::Zero(q, q), K = MatX::Zero(q, q);       // nacelle, (hub,) generator
        const int c = q - 1;
        M(0,0) = In + (N - 1)*(N - 1)*Jg; M(0,c) = M(c,0) = -N*(N - 1)*Jg; M(c,c) = N*N*Jg;
        K(0,0) = kn;
        if(flexible) {M(1,1) = Jr; K(1,1) = K(2,2) = ks; K(1,2) = K(2,1) = -ks;}
        else M(1,1) += Jr;
        Eigen::GeneralizedSelfAdjointEigenSolver<MatX> es(K, M);
        double err = 0.0;
        for(int i=1; i<q; ++i)
            err = std::max(err, std::fabs(r.frequency(i)/(std::sqrt(es.eigenvalues()(i))/(2*M_PI)) - 1.0));
        check(r.ok && err < 1e-5, fmt(flexible ? "flexible drivetrain: roll and torsion modes at %.4f, %.4f Hz (analytic to %.1e)"
                                               : "rigid drivetrain: roll mode at %.4f Hz (%.4f with the inertias added to the hub; analytic to %.1e)",
                                      r.frequency(1), flexible ? r.frequency(2) : std::sqrt(kn/In)/(2*M_PI), err));
    }
    for(bool flexible : {true, false})
    {
        model m;
        int n, h, g;
        drivetrain *dt;
        build(m, flexible, false, generator_law::constant, n, h, g, dt);
        m.bodies[h].w = m.bodies[g].w = 1.2*e;
        auto L = [&]()
        {
            const double wn = m.body(n).omega_global().dot(e), wh = m.body(h).omega_global().dot(e), wg = m.body(g).omega_global().dot(e);
            return In*wn + Jr*wh + Jg*(N*wg - (N - 1.0)*wn);
        };
        const double L0 = L();
        timeint ti;
        ti.initialize(m, 0.0);
        double d = 0.0;
        for(int i=0; i<400; ++i)
        {
            ti.step(m, 0.005*i, 0.005);
            d = std::max(d, std::fabs(L()/L0 - 1.0));
        }
        const double wn = m.body(n).omega_global().dot(e);
        check(d < 1e-8 && ti.stats.failures==0 && std::fabs(wn) > 0.05,
              fmt(flexible ? "flexible: the generator's torque leaves the angular momentum of nacelle, rotor and generator (%.1e; the nacelle at %.2f rad/s)"
                           : "rigid: the generator's torque leaves the angular momentum of nacelle, rotor and generator (%.1e; the nacelle at %.2f rad/s)", d, wn));
    }
}

// gyroscopics of the spinning rotor: the rotor (hub and the blades' masses, no air) turns at Omega on a nacelle held by
// rotational springs k about its pitch and yaw axes; a moment pulse starts the tilt and yaw whirl. With the polar
// inertia J and the nacelle's total transverse inertia I about the spring point (the rotor's transverse inertia and its
// mass at the hub offset included): I th'' + J Omega x th' + k th = 0, whirl frequencies
// w = sqrt(k/I + (J Omega/2I)^2) -+ J Omega/2I; no damping: the amplitude stays (the integrator neither adds nor takes energy)
static void test_gyroscopic()
{
    std::cout<<"gyroscopic whirl of the spinning rotor on a nacelle with tilt and yaw springs"<<std::endl;
    // gen: a generator behind a gearbox N = 97 whose inertia N^2 J_gen on the low-speed side is half the rotor's (0:
    // none, 1: rigid drivetrain, 2: on a body of its own): its angular momentum is J_gen N Omega, not N^2 J_gen Omega
    struct cfg {double Om; int gen;};
    for(const cfg cf : {cfg{0.0, 0}, cfg{OM, 0}, cfg{OM, 1}, cfg{OM, 2}})
    {
        const double Om = cf.Om, Ng = 97.0;
        model m;
        m.gravity = Vec3::Zero();
        const Vec3 P(0, 0, 90.0);
        rigid_body nac;
        nac.name = "nac"; nac.mass = 2.0e4; nac.inertia = 1.0e5*Mat3::Identity(); nac.x = P;
        const int nb = m.add_body(nac);
        const double k = 2.0e8;
        Mat6 K = Mat6::Zero(), C = Mat6::Zero();
        for(int i=0; i<3; ++i) {K(i,i) = 1.0e11; K(i+3,i+3) = k;}
        m.add_load(std::make_unique<linear6>(m, nb, P, K, C));
        auto kick = std::make_unique<point_force>(m, nb, P, Vec3::Zero(), Vec3(0, 2.0e6, 0));
        kick->until = 0.2;
        m.add_load(std::move(kick));
        rotor_spec sp = design(15);
        sp.hub = P - Vec3(5.0, 0, 0);
        sp.nacelle = nb;
        sp.omega0 = Om;
        sp.aero.rho = 1.0e-12;
        double Jg = 0.0;
        if(cf.gen > 0)
        {
            rotor_spec s0 = sp;
            s0.nacelle = -1;
            model m0;
            Jg = 0.5*build_rotor(m0, std::make_shared<wind_field>(U0, 90.0), s0).J/(Ng*Ng);
            sp.dt.N = Ng;
            sp.J_gen = Jg;
            if(cf.gen == 2) {sp.dt.k = 1.0e10; sp.dt.c = 1.0e7;}
        }
        auto w = std::make_shared<wind_field>(U0, 90.0);
        rotor_handles h = build_rotor(m, w, sp);
        // the rotor's polar and transverse inertia (planar blades: half the polar) and its mass at the hub offset;
        // the angular momentum of the rotor and the generator
        const double J = h.J, I = 1.0e5 + 0.5*h.J + h.mass*25.0, a = (J + Jg*Ng)*Om/(2.0*I);
        const double wb = std::sqrt(k/I + a*a) - a, wf = std::sqrt(k/I + a*a) + a;
        timeint ti;
        ti.initialize(m, 0.0);
        const double dt = 0.005;
        std::vector<double> t, p, y;
        for(int i=0; i<12000; ++i)
        {
            ti.step(m, i*dt, dt);
            const Vec3 e = euler_from_matrix(m.bodies[nb].R);
            t.push_back((i + 1)*dt); p.push_back(e(1)); y.push_back(e(2));
        }
        // the tilt's spectrum (two whirl frequencies when spinning), the amplitude early and late
        auto peakf = [&](double lo, double hi)
        {
            double best = 0.0, fb = 0.0;
            for(double f=lo; f<=hi; f+=1.0e-4)
            {
                double c = 0.0, s = 0.0;
                for(size_t i=0; i<t.size(); ++i) if(t[i] > 0.3) {c += p[i]*std::cos(2*M_PI*f*t[i]); s += p[i]*std::sin(2*M_PI*f*t[i]);}
                if(c*c + s*s > best) {best = c*c + s*s; fb = f;}
            }
            return fb;
        };
        auto amp = [&](double t0, double t1)
        {
            double mx = 0.0;
            for(size_t i=0; i<t.size(); ++i) if(t[i] >= t0 && t[i] < t1) mx = std::max(mx, std::hypot(p[i], y[i]));
            return mx;
        };
        const double fb = wb/(2*M_PI), ff = wf/(2*M_PI);
        const double gb = peakf(0.9*fb, 1.1*fb);
        const double gf = Om > 0.0 ? peakf(0.9*ff, 1.1*ff) : gb;
        const double a0 = amp(1.0, 11.0), a1 = amp(49.0, 59.0);
        check(std::fabs(gb/fb - 1.0) < 3e-3 && std::fabs(gf/ff - 1.0) < 3e-3 && std::fabs(a1/a0 - 1.0) < 2e-3,
              Om > 0.0 ? std::string(cf.gen == 0 ? "" : cf.gen == 1 ? "with the generator (rigid drivetrain), " : "with the generator (on its own body), ")
                         + fmt("Omega %.2f rad/s: whirl %.4f / %.4f Hz", Om, gb, gf) + fmt(" (analytic %.4f / %.4f), amplitude after 50 s x %.4f", fb, ff, a1/a0)
                       : fmt("at rest: tilt %.4f Hz (analytic %.4f), amplitude after 50 s x %.4f", gb, fb, a1/a0));
    }
}

// the idling rotor: at rest, pitched to feather (90 deg) in 11 m/s, it must start turning (the inductions fade out
// towards Vy = 0, where the element switches to no induction; before: the first time step failed), and the element
// loads stay continuous as the rotation (Vy) passes zero
static void test_idle()
{
    std::cout<<"idling rotor at rest, feathered"<<std::endl;
    rotor_spec sp = design(15);
    sp.omega0 = 0.0;
    sp.pitch = 90.0*deg;
    model m;
    m.gravity = Vec3::Zero();
    auto w = std::make_shared<wind_field>(11.0, 90.0);
    rotor_handles h = build_rotor(m, w, sp);
    timeint ti;
    ti.initialize(m, 0.0);
    bool ok = true;
    for(int i=0; i<400 && ok; ++i) ok = ti.step(m, i*0.05, 0.05);
    check(ok && std::isfinite(h.drive->omega_rotor(m)), fmt("20 s from rest: the steps converge, rotor at %.4f rad/s", h.drive->omega_rotor(m)));
    // one element: Vx = 11 m/s, Vy from -0.2 to 0.2 m/s
    bem_element e;
    e.r = 10.0; e.chord = 3.0; e.theta = 90.0*deg + sp.stations[3].twist; e.R = R; e.R_hub = 2.0; e.B = 3; e.af = &sp.airfoils[0];
    bem_options o;
    double jmp = 0.0, scale = 0.0, prev = 0.0;
    for(int j=-200; j<=200; ++j)
    {
        const bem_result r = bem_solve(e, 11.0, 0.001*j, 1.225, o);
        if(j > -200) jmp = std::max(jmp, std::fabs(r.fn - prev));
        scale = std::max(scale, std::fabs(r.fn));
        prev = r.fn;
    }
    check(jmp < 0.02*scale, fmt("Vx 11 m/s, Vy -0.2 .. 0.2 m/s: the normal load continuous (largest step %.2f %% of %.1f N/m)", 100*jmp/scale, scale));
    // an operating element (local speed ratio 1) is not touched by the fade
    bem_options of = o; of.induction_fade = 0.0;
    e.theta = sp.stations[8].twist;
    const bem_result r1 = bem_solve(e, 10.0, 10.0, 1.225, o), r0 = bem_solve(e, 10.0, 10.0, 1.225, of);
    check(r1.a == r0.a && r1.ap == r0.ap && r1.a > 0.05, fmt("operating element (Vy/Vx = 1): the inductions unchanged (a %.4f)", r1.a));
}

// static equilibrium of a turning rotor (static, static thrust): the drivetrain holds the rotor, its speed is kept; without
// its aerodynamic loads the tower stays straight, with them it leans by the thrust's deflection; a parked rotor as before
static void test_static_turning()
{
    std::cout<<"static equilibrium with a turning rotor"<<std::endl;
    {
        std::ofstream f("rotor_st_af.dat");
        f<<"! plain polar\n";
        const airfoil af = thin();
        for(size_t i=0; i<af.tables[0].alpha.size(); ++i)
            f<<af.tables[0].alpha[i]/deg<<" "<<af.tables[0].cl[i]<<" "<<af.tables[0].cd[i]<<" "<<af.tables[0].cm[i]<<"\n";
        std::ofstream b("rotor_st_blade.dat");
        const rotor_spec sp = design(10);
        b<<"------- AERODYN v15.00.* BLADE DEFINITION INPUT FILE ----\ntest\n====== Blade Properties ====\n"
         <<sp.stations.size()<<"   NumBlNds\nBlSpn BlCrvAC BlSwpAC BlCrvAng BlTwist BlChord BlAFID\n(m) (m) (m) (deg) (deg) (m) (-)\n";
        for(const blade_station &s : sp.stations)
            b<<s.r - 2.0<<" 0 0 0 "<<s.twist/deg<<" "<<s.chord<<" 1\n";
    }
    const double EI = 5.0e11, L = 88.0, zh = 90.0;
    auto make = [&](coral_case &c, double rpm, const std::string &st)
    {
        char rp[32];
        std::snprintf(rp, sizeof(rp), "%.6f", rpm);
        c.read_string("time dt 0.05 end 1\n"
                      "gravity 0 0 -9.81\n"
                      "wind steady U 10 z_ref 90\n"
                      "section s EA 1e12 EIy 5e11 EIz 5e11 GJ 4e11 m 1\n"
                      "member t p1 0 0 0 p2 0 0 88 n 8 section s orient 1 0 0 end1 ground\n"
                      "body nacelle mass 1000 cog 0 0 90\n"
                      "joint top fixed t:8 nacelle point 0 0 88\n"
                      "rotor rotor hub 0 0 90 axis 1 0 0 R_hub 2 blade rotor_st_blade.dat airfoils 1 rotor_st_af.dat \\\n"
                      "   hub_mass 50000 hub_inertia 1e5 nacelle nacelle rpm " + std::string(rp) + " gearbox 50 gen_inertia 20 \\\n"
                      "   shaft 1e9 1e6 generator k_omega2 0.1\n" + st + "\n", ".");
    };
    auto run = [&](coral_case &c, std::vector<std::string> &held)
    {
        const static_settings ss = c.static_settings_for(&held);
        return static_solve(c.m, 0.0, ss);
    };
    const double om = OM*30.0/M_PI;
    // static: no aerodynamic loads, the rotor held and still turning afterwards
    coral_case a;
    make(a, om, "static");
    const int hub = a.m.find_body("rotor_hub"), top = a.m.find_body("t:8");
    const Vec3 w0 = a.m.body(hub).w;
    std::vector<std::string> held;
    const static_result ra = run(a, held);
    check(ra.converged && held.size()==1 && (a.m.body(hub).w - w0).norm() < 1e-12*w0.norm()
          && std::fabs(a.m.body(top).x(0)) < 1e-6,
          fmt("static: converged (%.0f iterations), the rotor held and turning at %.3f rpm after it, the tower straight (top %.1e m)",
              ra.iterations, a.m.body(hub).w.norm()*30.0/M_PI, a.m.body(top).x(0)));
    // static thrust: the thrust at the initial speed leans the tower
    coral_case b;
    make(b, om, "static thrust");
    held.clear();
    const double wb = b.m.body(hub).w.norm();
    const static_result rb = run(b, held);
    const rotor_spec sp = design(10);
    const rotor_result rs = rotor_steady(steady_def(sp), U0, OM, 0.0, 1.225);
    const double e = zh - L, u = rs.T*(L*L*L/3.0 + e*L*L/2.0)/EI;
    const double x = b.m.body(top).x(0);
    check(rb.converged && std::fabs(x/u - 1.0) < 0.03 && std::fabs(b.m.body(hub).w.norm() - wb) < 1e-12*wb,
          fmt("static thrust: tower top %.4f m against T (L^3/3 + e L^2/2)/EI = %.4f m (thrust %.0f kN), still %.3f rpm",
              x, u, rs.T/1e3, b.m.body(hub).w.norm()*30.0/M_PI));
    // a parked rotor: not held, the loads at rest as before
    coral_case p;
    make(p, 0.0, "static");
    held.clear();
    p.static_settings_for(&held);
    check(held.empty(), "a parked rotor is not held (static as before)");
    // the input
    auto err = [&](const std::string &st)
    {
        try {coral_case k; make(k, om, st);} catch(const std::exception &e) {return std::string(e.what());}
        return std::string();
    };
    check(err("static warm").find("static takes nothing, thrust or rig") != std::string::npos, "static warm: error");
    std::remove("rotor_st_af.dat"); std::remove("rotor_st_blade.dat");
}

// a cross flow that grows with the square of the height above the hub: none at the hub, its mean over the rotor not
class cross_curve : public wind_inflow
{
public:
    double c = 2.0/(R*R);
    Vec3 velocity(const Vec3 &p, double) const override {const double dz = p(2) - 90.0; return Vec3(U0, c*dz*dz, 0.0);}
    double hub_speed(double) const override {return U0;}
};

static void test_skew_average()
{
    std::cout<<"the skewed wake from the inflow averaged over the stations (AeroDyn's disk average)"<<std::endl;
    rotor_spec sp = design();
    auto w = std::make_shared<cross_curve>();
    model m;
    const rotor_handles h = build_rotor(m, w, sp);
    // blade 1 along +y, across the cross flow
    m.bodies[h.hub].R = Eigen::AngleAxisd(-90.0*deg, Vec3::UnitX()).toRotationMatrix();
    std::vector<station_load> L;
    h.aero->station_loads(m, 0.0, L);
    const auto &st = h.aero->stations();
    Vec3 Va = Vec3::Zero();
    for(const aero_station &s : st)
        Va += w->velocity(m.body(s.body).point(s.s), 0.0) - m.body(s.body).point_velocity(s.s);
    Va /= double(st.size());
    const Vec3 e = sp.axis.normalized(), cr = (Va - Va.dot(e)*e).normalized();
    const double gam = std::atan2((Va - Va.dot(e)*e).norm(), Va.dot(e));
    const Vec3 Vh = w->velocity(sp.hub, 0.0) - m.body(h.hub).point_velocity(m.body(h.hub).to_body(sp.hub));
    check(gam > 1.0*deg && (Vh - Vh.dot(e)*e).norm() < 1e-12,
          fmt("no cross flow at the hub, its mean over the stations %.3f m/s: skew %.2f deg", (Va - Va.dot(e)*e).norm(), gam/deg));
    const aero_station &s = st[20];
    const Vec3 P = m.body(s.body).point(s.s), n = L[20].n, t = L[20].t;
    const Vec3 V = w->velocity(P, 0.0) - m.body(s.body).point_velocity(s.s);
    const Vec3 d = P - sp.hub, dr = d - d.dot(e)*e;
    bem_element el;
    el.r = dr.norm(); el.chord = s.chord; el.theta = L[20].theta; el.R = 40.0; el.R_hub = 2.0; el.B = 3;
    el.af = &sp.airfoils[0];
    const bem_result b0 = bem_solve(el, V.dot(n), -V.dot(t), 1.225, bem_options());
    const double chi = (0.6*b0.a + 1)*gam;
    const double K = 15*M_PI/32*(el.r/el.R)*std::tan(0.5*chi)*dr.dot(cr)/el.r;
    const bem_result b = bem_solve(el, V.dot(n), -V.dot(t), 1.225, bem_options(), K);
    check(std::fabs(dr.dot(cr)/el.r - 1.0) < 1e-9 && std::fabs(L[20].bem.a - b.a) < 1e-12 && std::fabs(b.a - b0.a) > 1e-3*b0.a,
          fmt("blade 1 downwind of the mean cross flow: a %.5f with the averaged skew (%.5f without, as from the hub point)", b.a, b0.a));
}

int main()
{
    test_steady();
    test_cone();
    test_spinup();
    test_torsion();
    test_yaw_tower();
    test_skew_average();
    test_pitch();
    test_flexible();
    test_gyroscopic();
    test_gearbox_reaction();
    test_idle();
    test_input();
    test_static_turning();
    std::cout<<(nfail ? "FAILED: " : "all passed")<<(nfail ? std::to_string(nfail) : "")<<std::endl;
    return nfail ? 1 : 0;
}
