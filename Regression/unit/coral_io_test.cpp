#include <chrono>
// Standalone tests of the REEF3D::CORAL input and output (src/coral/io): no MPI, no REEF3D.
// Build:  g++ -O2 -std=c++20 -I../../ThirdParty/eigen-5.0.0 -DEIGEN_MPL2_ONLY -I../../src
//         coral_io_test.cpp ../../src/coral/core/*.cpp ../../src/coral/structure/*.cpp ../../src/coral/hydro/*.cpp
//         ../../src/coral/pto/*.cpp ../../src/coral/mooring/*.cpp ../../src/coral/io/*.cpp -o coral_io_test
// Run:    ./coral_io_test
//
// Tests: a model with every keyword (bodies with inertia products, Euler angles and velocities,
// joints, waves, hydrodynamic database, PTO, spring, linear6, quasi-static and dynamic mooring,
// Morison) is read with the right numbers; line continuation and comments; errors name the line;
// a pendulum read from the input runs bit for bit like the same model built in code; the output
// file has one column per channel; structure keywords (section, member, point_mass, static, modes,
// output vtp) build the same frame as the code and give bit for bit the same modes, the mode table
// (kinetic energy split) and the VTP file are written; offshore keywords (superelement, soil,
// soil_layer, pile, morison on frame and superelement members, point_mass at an offset, force, linear6
// with full matrices) build the expected loads and the model finds its static equilibrium; initial_pose
// turns and moves the whole model with its joints closed; output ... only selects the columns.
// Architect: Hans Bihs
#include"coral/core/coral_gravity.h"
#include"coral/core/coral_rotation.h"
#include"coral/core/coral_constraint.h"
#include"coral/core/coral_timeint.h"
#include"coral/hydro/coral_hydro_db.h"
#include"coral/io/coral_input.h"
#include"coral/mooring/coral_mooring.h"
#include"coral/io/coral_output.h"
#include"coral/io/coral_shape.h"
#include"coral/io/coral_modes_out.h"
#include"coral/io/coral_vtp.h"
#include"coral/core/coral_static.h"
#include"coral/structure/coral_frame.h"
#include"coral/linear/coral_modes.h"
#include"coral/structure/coral_superelement.h"
#include"coral/structure/coral_linear6.h"
#include"coral/core/coral_force.h"
#include"coral/soil/coral_soil.h"
#include"coral/hydro/coral_member_morison.h"
#include<cmath>
#include<cstdio>
#include<algorithm>
#include<fstream>
#include<iostream>
#include<memory>
#include<sstream>
#include<string>

using namespace coral;

static int nfail = 0;
static void check(bool ok, const std::string &what)
{
    std::cout<<(ok ? "  PASS  " : "  FAIL  ")<<what<<std::endl;
    if(!ok) ++nfail;
}

static std::string fmt_n(const char *f, int n)
{
    char b[256];
    std::snprintf(b, sizeof(b), f, n);
    return b;
}

static std::string fmt_modes(const mode_result &r)
{
    char b[256];
    std::snprintf(b, sizeof(b), "input file and code give bit for bit the same modes (%.4f %.4f %.4f %.4f Hz)",
                  r.frequency(0), r.frequency(1), r.frequency(2), r.frequency(3));
    return b;
}

static void test_full_model()
{
    std::cout<<"model with every keyword"<<std::endl;
    // a one-body heave database
    hydro_db db;
    db.resize(1, 3, 1);
    db.rho = 1000.0;
    db.w = {1.0, 2.0, 3.0};
    db.C(2,2) = 700.0;
    for(int k=0; k<3; ++k) {db.A[k](2,2) = 5.0; db.B[k](2,2) = 2.0*k;}
    db.body[0].volume = 0.01;
    db.write("/tmp/coral_io_test.chd");

    const std::string text = R"(
# test model
gravity 0 0 -9.81
rho 1000
time dt 0.01 end 1.0 rho_inf 0.7
output dt 0.05 file /tmp/coral_io_test_out.dat
body buoy mass 9.0 inertia 0.1 0.2 0.3 0.01 0.02 0.03 cog 0 0 -0.05 \
     rpy 0 0 90 velocity 0 0 0.1
body plate mass 2.0 inertia 1 1 1 cog 0 0 -0.5
joint heave prismatic ground buoy point 0 0 0 axis 0 0 1
joint hinge revolute buoy plate point 0 0 -0.3 axis 0 1 0
waves depth 1.0
waves ramp 2.0
waves regular H 0.04 T 1.0
waves jonswap Hs 0.05 Tp 1.2 gamma 3.3 wmin 3 wmax 11 n 16 seed 4
hydro bem file /tmp/coral_io_test.chd bodies buoy damping 3 40 drag 3 5
pto p1 joint heave c 40 stops -0.1 0.1 1e5
pto p2 joint hinge rotational k 3 c 0.5
spring tether a ground 0 0 -1 b buoy 0 0 -0.15 k 150 T0 15 tension_only
linear6 moor body plate point 0 0 -0.5 k 1 2 3 4 5 6 c 0 0 0 0 0 0
mooring m1 quasi_static a ground 10 0 -1 b buoy 0 0 -0.1 L 11 d 0.01 mass 0.5 EA 1e6
mooring m2 dynamic a ground -10 0 -1 b buoy 0 0 -0.1 L 11 d 0.01 mass 0.5 EA 1e6 nseg 8
morison leg body plate p1 0 0 -0.8 p2 0 0 -0.4 D 0.1 Cd 1.0 Ca 1.0 n 4
)";
    coral_case c;
    bool ok = true;
    try {c.read_string(text, "/tmp");} catch(const std::exception &e) {std::cout<<"  "<<e.what()<<std::endl; ok = false;}
    check(ok, "reads without error");
    if(!ok) return;
    check(c.m.nbody()==2 && c.m.bodies[0].name=="buoy" && c.m.bodies[1].name=="plate", "two bodies by name");
    const rigid_body &b = c.m.bodies[0];
    check(b.mass==9.0 && b.inertia(0,0)==0.1 && b.inertia(1,1)==0.2 && b.inertia(0,1)==0.01 && b.inertia(1,2)==0.03, "mass and inertia with products");
    check(std::fabs(b.R(0,1) + 1.0) < 1.0e-12 && std::fabs(b.v(2) - 0.1) < 1.0e-15 && std::fabs(b.x(2) + 0.05) < 1.0e-15, "Euler angles (yaw 90 deg), velocity and CoG (continued line)");
    check(c.joints.size()==2 && c.m.ncon()==10, "two joints, 10 constraint equations");
    check(c.waves && c.waves->components().size()==17 && c.waves->depth()==1.0 && std::fabs(c.waves->ramp(1.0) - 0.5) < 1.0e-15, "waves: 17 components, depth and ramp");
    // gravity, hydro, 2 pto, spring, linear6, 2 mooring, morison
    check(c.m.load_list.size()==9, "nine loads (gravity included)");
    check(c.run.dt==0.01 && c.run.t_end==1.0 && c.run.ti.rho_inf==0.7 && c.run.out_dt==0.05 && c.run.out_file=="/tmp/coral_io_test_out.dat", "time and output settings");
    // run it briefly
    timeint ti(c.run.ti);
    ti.initialize(c.m, 0.0);
    time_series out;
    out.open(c.run.out_file, c.m);
    for(int i=0; i<20; ++i) {ti.step(c.m, i*0.01, 0.01); out.write(c.m, (i+1)*0.01);}
    out.close();
    std::ifstream in(c.run.out_file);
    std::string l1, l2, l3;
    std::getline(in, l1); std::getline(in, l2); std::getline(in, l3);
    std::istringstream h(l2), d(l3);
    std::string w;
    int nh = -1, nd = 0;     // '#' is not a column
    while(h >> w) ++nh;
    while(d >> w) ++nd;
    check(nh==(int)out.columns().size() && nd==nh && ti.stats.failures==0, "output: header and values have one column per channel (" + std::to_string(nd) + ")");
}

static void test_errors()
{
    std::cout<<"errors name the line"<<std::endl;
    auto msg = [](const std::string &text)
    {
        try {coral_case c; c.read_string(text);} catch(const std::exception &e) {return std::string(e.what());}
        return std::string();
    };
    std::string e = msg("body a mass 1\n\nfoo 3\n");
    check(e.find("line 3")!=std::string::npos && e.find("unknown keyword")!=std::string::npos, "unknown keyword: " + e);
    e = msg("body a mass 1\njoint j revolute ground b point 0 0 0\n");
    check(e.find("line 2")!=std::string::npos && e.find("unknown body 'b'")!=std::string::npos, "unknown body: " + e);
    e = msg("body a inertia 1 1 1\n");
    check(e.find("line 1")!=std::string::npos && e.find("'mass' is required")!=std::string::npos, "missing value: " + e);
    e = msg("body a mass x1\n");
    check(e.find("is not a number")!=std::string::npos, "not a number: " + e);
}

static void test_unknown_words()
{
    // a word the reader does not know was passed over: a run with 'depth' on a CORAL without it gave deep water
    std::cout<<"unknown words on a known line"<<std::endl;
    auto msg = [](const std::string &text, bool check_only)
    {
        try {coral_case c; c.check_only = check_only; c.read_string(text);} catch(const std::exception &e) {return std::string(e.what());}
        return std::string();
    };
    auto names = [](const std::string &e, const std::string &line, const std::string &word)
    {
        return e.find(line) != std::string::npos && e.find("'" + word + "' is not known here") != std::string::npos;
    };
    std::string e = msg("body a mass 1 inertia 1 1 1\nbody b mass 1 inertia 1 1 1 cgo 0 0 1\n", false);
    check(names(e, "line 2", "cgo"), "body: " + e);
    // the seakeeping line stops before anything is solved: this mesh and 400 frequencies would take minutes
    const std::string sk = "seakeeping s panel wigley 3 0.3 0.1875 60 12 froude 0.3 wavelengths 0.5 2 400 gyration 0.75 0.75 0.75 method rankine ";
    const auto t0 = std::chrono::steady_clock::now();
    e = msg(sk + "dept 0.5\n", false);
    const double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    check(names(e, "line 1", "dept") && t < 5.0, "seakeeping, before the solution (" + std::to_string(t) + " s): " + e);
    check(msg(sk + "depth 0.5 verbose uniform_fade 1.4 1.2 kochin_strip all radiation auto save x.dat waterline w.dat\n", true).empty(),
          "seakeeping: words with values, files and the words of the output are known");
    e = msg("resistance r panel wigley 3 0.3 0.1875 40 8 froude 0.3 methd michell\n", false);
    check(names(e, "line 1", "methd"), "resistance: " + e);
    const std::string by = "body a mass 1 inertia 1 1 1\nbody b mass 1 inertia 1 1 1\n", hy = "hydro h panel box 1 1 0.5 4 4 2 ";
    e = msg(by + hy + "frequencies 1 2 2 bodies a no_radiaton\n", false);
    check(names(e, "line 3", "no_radiaton"), "hydro: " + e);
    e = msg(by + hy + "at 0 2 0 panel box 1 1 0.5 4 4 2 at 0 -2 0 frequencies 1 2 2 bodies a bb\n", false);
    check(e.find("line 3") != std::string::npos && e.find("more 'panel' meshes than bodies") != std::string::npos, "hydro, a body misspelt: " + e);
    check(msg(by + hy + "frequencies 1 2 2 headings 0 90 bodies a excitation fluid lag 0.5 slow_drift newman save h.db no_buoyancy damping 3 10\n", true).empty(),
          "hydro: the words read after the solution are known");
    check(msg(by + hy + "frequencies 1 2 2 headings 0 90 bodies a excitation fluid line 2 3 90 displaced_excitation save h.db\n", true).empty()
          && msg(by + hy + "frequencies 1 2 2 headings 0 90 bodies a ship_axes slow_drift newman\n", true).empty(),
          "hydro: line, displaced_excitation and ship_axes too");
    // the lines of a fish farm (checked first, coral_input_farm_check.cpp: with the word that was meant): those that stand for many others, and the general ones
    auto meant = [](const std::string &e, const std::string &line, const std::string &word, const std::string &key)
    {
        return e.find(line) != std::string::npos && e.find("unknown word '" + word + "', is it '" + key + "'?") != std::string::npos;
    };
    const std::string pen = "collar c center 0 0 0 R 8 n 24 pipe 0.315 0.0286", net = "\nnet_type t d 0.003 l 0.025 EA 3000", rope = "rope_type r d 0.02 mass 0.3 EA 1e6\n";
    const std::string weed = "seaweed g a 0 0 -2 b 20 0 -2 type r n 10 fronds 4 1 0.2 0.001 rho 1100 ";
    e = msg(pen + " handrial 1 0.1 0.01\n", false);
    check(meant(e, "line 1 (collar)", "handrial", "handrail"), "collar: " + e);
    e = msg(pen + net + " drga towed\n", false);
    check(meant(e, "line 2 (net_type)", "drga", "drag"), "net_type: " + e);
    e = msg(rope + weed + "Cdd 1.2\n", false);
    check(meant(e, "line 2 (seaweed)", "Cdd", "Cd"), "seaweed: " + e);
    check(msg(pen + " pipes 2 spacing 0.8 brackets 12 handrail 1 0.1 0.01 no_shelter" + net + " drag towed\n", false).empty() && msg(rope + weed + "Cd 1.2\n", false).empty(),
          "the same lines with the right words are read");
    // names of members in a list, and a side of the ship
    const std::string tower = "section s tube D 5 t 0.04 E 2.1e11 G 8.08e10 rho 8500\nmember t1 p1 0 0 0 p2 0 0 40 n 4 section s orient 1 0 0 end1 ground\n"
                              "member t2 p1 0 0 40 p2 0 0 80 n 4 section s orient 1 0 0\nmodal_damping d members t1 t2 zeta 0.01 0.01 ";
    e = msg(tower + "tip_mas 1000\n", false);
    check(msg(tower + "tip_mass 1000\n", false).empty() && e.find("line 4 (modal_damping): 'tip_mas'") != std::string::npos, "modal_damping: " + e);
    {
        std::ofstream f("io_strips.txt");
        f<<"-60 0 10 15 60\n0 60 15 15 60\n";
    }
    const std::string ship = "body v mass 1 inertia 1 1 1\nwind steady U 10 z_ref 10\nhull_wind w body v length 120 area_front 300 type container_loaded area_side 1500 strips io_strips.txt ";
    e = msg(ship + "shelter port 4 gap 0.4\n", false);
    const std::string good = msg(ship + "shelter port 4 gaps 0.4\n", false);
    check(good.empty() && names(e, "line 3 (hull_wind)", "gap"), "hull_wind, shelter: " + e + good);
    std::remove("io_strips.txt");
}

static void test_same_as_code()
{
    std::cout<<"input file and code give the same run"<<std::endl;
    coral_case c;
    c.read_string("body bob mass 2 inertia 0.008 0.008 0.008 cog 1.5 0 0\njoint pin revolute ground bob point 0 0 0 axis 0 1 0\n");
    model m;
    rigid_body b;
    b.name = "bob";
    b.mass = 2.0;
    b.inertia = Vec3(0.008, 0.008, 0.008).asDiagonal();
    b.x = Vec3(1.5, 0, 0);
    m.add_body(b);
    m.add_load(std::make_unique<gravity_load>());
    m.add_constraint(std::make_unique<joint>(m, joint_type::revolute, -1, 0, Vec3::Zero(), Vec3::UnitY()));
    timeint t1, t2;
    t1.initialize(c.m, 0.0);
    t2.initialize(m, 0.0);
    for(int i=0; i<200; ++i) {t1.step(c.m, i*0.005, 0.005); t2.step(m, i*0.005, 0.005);}
    check(c.m.bodies[0].x==m.bodies[0].x && c.m.bodies[0].R==m.bodies[0].R, "pendulum: bit for bit the same state after 1 s");
}

static void test_structure()
{
    std::cout<<"structure keywords"<<std::endl;
    const std::string text = R"(
section a tube D 0.5 t 0.02 E 2.1e11 G 8.08e10 rho 7850
section b EA 1e9 EIy 2e7 EIz 3e7 GJ 1e7 m 100 rIx 1 GAy 4e8
member post p1 0 0 0 p2 0 0 10 n 4 section a orient 1 0 0 end1 ground
member arm p1 0 0 10 p2 5 0 10 n 2 section b orient 0 0 1
point_mass arm:2 mass 500 inertia 1 2 3
static
modes 4
output vtp 0.5
time dt 0.01 end 0
)";
    coral_case c;
    bool ok = true;
    try {c.read_string(text);} catch(const std::exception &e) {std::cout<<"  "<<e.what()<<std::endl; ok = false;}
    check(ok, "reads without error");
    if(!ok) return;
    const run_settings &r = c.run;
    check(r.static_ini && r.modes==4 && !r.modes_damped && r.vtp_dt==0.5 && r.t_end==0.0, "static, modes, output vtp, time");
    int tip = -1;
    for(int b=0; b<c.m.nbody(); ++b) if(c.m.bodies[b].name=="arm:2") tip = b;
    check(c.m.nbody()==6 && tip >= 0 && c.m.bodies[tip].mass > 500.0 && c.m.bodies[tip].inertia(2,2) > 3.0,
          "six node bodies (shared corner node), point mass and inertia on 'arm:2'");
    // the same frame in code
    model m;
    {
        frame_builder fb(m);
        member_spec post, arm;
        post.name = "post"; post.p2 = Vec3(0, 0, 10); post.n = 4; post.s1 = beam_section::tube(0.5, 0.02, 2.1e11, 8.08e10, 7850.0);
        post.orient = Vec3::UnitX(); post.body1 = -1;
        beam_section b;
        b.EA = 1e9; b.EIy = 2e7; b.EIz = 3e7; b.GJ = 1e7; b.m = 100.0; b.rIx = 1.0; b.GAy = 4e8;
        arm.name = "arm"; arm.p1 = Vec3(0, 0, 10); arm.p2 = Vec3(5, 0, 10); arm.n = 2; arm.s1 = b; arm.orient = Vec3::UnitZ();
        fb.add_member(post);
        fb.add_member(arm);
        fb.finish();
    }
    m.bodies[tip].mass += 500.0;
    m.bodies[tip].inertia += Mat3(Vec3(1, 2, 3).asDiagonal());
    m.add_load(std::make_unique<gravity_load>());     // after the members, as the input does
    const static_result s1 = static_solve(c.m, 0.0), s2 = static_solve(m, 0.0);
    check(s1.converged && s2.converged, "static equilibrium of both");
    const mode_result r1 = modes(c.m, 0.0, 4), r2 = modes(m, 0.0, 4);
    check(r1.ok && r2.ok && r1.frequency==r2.frequency, fmt_modes(r1));
    write_modes("/tmp/coral_io_test_", c.m, r1);
    std::ifstream mf("/tmp/coral_io_test_modes.dat");
    std::string line;
    int nl = 0;
    bool sum1 = true;
    while(std::getline(mf, line))
    {
        if(line.empty() || line[0]=='#') continue;
        std::istringstream l(line);
        double q, f, T, z, e, es = 0.0;
        l>>q>>f>>T>>z;
        for(int k=0; k<6; ++k) {l>>e; es += e;}
        sum1 = sum1 && std::fabs(es - 1.0) < 1.0e-3 && std::fabs(f - r1.frequency(nl)) < 1.0e-6*f;
        ++nl;
    }
    check(nl==4 && sum1, "modes.dat: four modes, kinetic energy split sums to 1");
    std::ifstream sf("/tmp/coral_io_test_mode_shapes.dat");
    int ns = 0;
    while(std::getline(sf, line)) if(!line.empty() && line[0]!='#') ++ns;
    check(ns==4*6, "mode_shapes.dat: one line per body and mode");
    check(write_vtp(c.m, "/tmp/coral_io_test.vtp"), "VTP written");
    std::ifstream vf("/tmp/coral_io_test.vtp");
    std::stringstream vs;
    vs<<vf.rdbuf();
    check(vs.str().find("NumberOfLines=\"6\"")!=std::string::npos, "VTP: six beam elements as lines");
}

static void test_offshore()
{
    std::cout<<"offshore keywords"<<std::endl;
    const std::string text = R"(
rho 1025
waves depth 30
waves regular H 2 T 9
section leg tube D 1.2 t 0.04 E 2.1e11 G 8.08e10 rho 7850
section tw tube D 5 t 0.04 E 2.1e11 G 8.08e10 rho 7850
section pl tube D 2 t 0.05 E 2.1e11 G 8.08e10 rho 7850
body tp mass 2e5 inertia 4e6 4e6 6e6 cog 0 0 10
member l1 p1 8 0 -30 p2 3 0 10 n 6 section leg end1 ground end2 tp orient 0 0 1
member l2 p1 -4 6.93 -30 p2 -1.5 2.6 10 n 6 section leg end1 ground end2 tp orient 0 0 1
member l3 p1 -4 -6.93 -30 p2 -1.5 -2.6 10 n 6 section leg end1 ground end2 tp orient 0 0 1
superelement jacket members l1 l2 l3 modes 12 zeta 0.01
member tower p1 0 0 10 p2 0 0 70 n 10 section tw end1 tp orient 1 0 0
point_mass tp mass 1e4 at 3 0 10
member p p1 20 0 -30 p2 20 0 -60 n 15 section pl orient 1 0 0
soil s1 mudline -30
soil_layer s1 clay top 0 bottom 20 su 20e3 su_bottom 80e3 gamma 8e3 eps50 0.01
soil_layer s1 sand top 20 bottom 40 phi 33 gamma 10e3 k 2e7
pile p soil s1 D 2
morison wl1 member l1 Cd 1.0 Ca 1.0
morison wt member tower Cd 0.7 Ca 1.0
force push body tp point 0 0 12 F 1e5 0 0 M 0 0 1e4 ramp 2
linear6 cs body tp point 0 0 10 K 1e9 0 0 0 0 0 0 1e9 0 0 0 0 0 0 1e9 0 0 0 0 0 0 1e10 0 0 0 0 0 0 1e10 0 0 0 0 0 0 1e10
static
time dt 0.05 end 0
)";
    coral_case c;
    bool ok = true;
    try {c.read_string(text);} catch(const std::exception &e) {std::cout<<"  "<<e.what()<<std::endl; ok = false;}
    check(ok, "reads without error");
    if(!ok) return;
    int nse = 0, nsoil = 0, nmor = 0, nl6 = 0, nmodes = 0, nforce = 0;
    for(const auto &l : c.m.load_list)
    {
        if(const auto *se = dynamic_cast<const superelement*>(l.get())) {++nse; nmodes = se->nmode();}
        if(dynamic_cast<const soil_spring*>(l.get())) ++nsoil;
        if(dynamic_cast<const member_morison*>(l.get())) ++nmor;
        if(dynamic_cast<const linear6*>(l.get())) ++nl6;
        if(dynamic_cast<const point_force*>(l.get())) ++nforce;
    }
    check(nse==1 && nmodes==12 && c.m.ncoord()==12, "superelement with 12 modes (12 generalized coordinates)");
    check(nforce==1, "point force");
    check(nsoil==15 && nmor==2 && nl6==1 && c.m.point_masses.size()==2, fmt_n("15 pile springs below the mudline (%d), two Morison members, linear6, point masses at offsets (point_mass, tower end on tp)", nsoil));
    // tower nodes and the pile are frame nodes; the jacket legs are not
    check(c.m.find_body("tower:3") >= 0 && c.m.find_body("p:3") >= 0 && c.m.find_body("l1:3") < 0, "frame nodes for the tower and the pile, none for the superelement legs");
    const static_result r = static_solve(c.m, 0.0);
    check(r.converged, fmt_n("static equilibrium in %d iterations", r.iterations));
    check(write_vtp(c.m, "/tmp/coral_io_test_offshore.vtp"), "VTP written");
    std::ifstream vf("/tmp/coral_io_test_offshore.vtp");
    std::stringstream vs;
    vs<<vf.rdbuf();
    check(vs.str().find("\n3\n")!=std::string::npos, "VTP: superelement elements (kind 3)");
}

// names that are also keys of their line (a body "mass", a spring "k", a mooring line "d", a drag "Cd")
static void test_names_as_keys()
{
    std::cout<<"names that are keys"<<std::endl;
    coral_case c;
    bool ok = true;
    try
    {
        c.read_string("rho 1000\ntime dt 0.01 end 1\nbody mass mass 2 cog 0 0 -1\nbody L mass 3 cog 0 0 -2\n"
                      "joint k prismatic ground mass point 0 0 -1 axis 0 0 1\n"
                      "spring k a ground 0 0 0 b mass 0 0 -1 k 50\n"
                      "mooring d quasi_static a ground 10 0 -20 b L 0 0 -2 L 25 d 0.1 mass 50 EA 1e8\n"
                      "drag Cd body L Cd 1 area 2\n", ".");
    }
    catch(const std::exception &e)
    {
        std::cout<<"  "<<e.what()<<std::endl;
        ok = false;
    }
    check(ok && c.m.nbody()==2 && std::fabs(c.m.body(0).mass - 2.0) < 1e-15 && std::fabs(c.m.body(1).mass - 3.0) < 1e-15
          && c.m.load_list.size() >= 3, "body 'mass', joint and spring 'k', mooring line 'd', drag 'Cd' read with the right numbers");
}

// mooring systems: free points and the lines that end on them, grouped by their connections
static void test_mooring_points()
{
    std::cout<<"mooring points and systems"<<std::endl;
    coral_case c;
    bool ok = true;
    try
    {
        c.read_string("time dt 0.05 end 1\n"
                      "body buoy mass 2e5 inertia 1e7 1e7 1e7 cog 0 0 0\n"
                      "point bridle -15 0 -10\n"
                      "point clump -60 0 -45 mass 4000 volume 0.5\n"
                      "mooring b1 dynamic a buoy -5 4 -2 b bridle L 12 d 0.1 mass 50 EA 1e8 BA 2e5 nseg 6\n"
                      "mooring b2 dynamic a buoy -5 -4 -2 b bridle L 12 d 0.1 mass 50 EA 1e8 BA 2e5 nseg 6\n"
                      "mooring main dynamic a bridle b clump L 50 d 0.1 mass 50 EA 1e8 BA 2e5 nseg 10\n"
                      "mooring tail dynamic a clump b ground -120 0 -50 L 80 d 0.1 mass 50 EA 1e8 BA 2e5 nseg 12\n"
                      "mooring alone dynamic a ground 120 0 -50 b buoy 5 0 -2 L 135 d 0.1 mass 50 EA 1e8 BA 2e5 nseg 20\n", ".");
    }
    catch(const std::exception &e)
    {
        std::cout<<"  "<<e.what()<<std::endl;
        ok = false;
    }
    int nsys = 0, nl = 0, np = 0;
    const mooring_system *sys = nullptr;
    for(const auto &l : c.m.load_list)
        if(const auto *s = dynamic_cast<const mooring_system*>(l.get()))
        {
            ++nsys;
            nl += s->nlines();
            np += s->npoints();
            if(s->npoints()) sys = s;
        }
    check(ok && nsys==2 && nl==5 && np==2 && sys && sys->nlines()==4 && sys->find_point("clump")==1,
          "two systems: bridle, main and tail with two points; the single line on its own");
    std::vector<std::string> ch;
    if(sys) sys->channel_names(ch);
    check(ch.size()==4*9 + 2*3 && ch[36]=="bridle_x" && ch[0]=="b1_Fa_x", "channels of the lines and the points");
    // the clump weight rests on the seabed of the group (the anchor height): its centre one radius above it
    timeint ti(c.run.ti);
    ti.initialize(c.m, 0.0);
    bool steps = true;
    for(int i=0; i<20; ++i)
        steps = steps && ti.step(c.m, i*0.05, 0.05);
    char msg[160];
    std::snprintf(msg, sizeof(msg), "20 steps of the moored buoy: clump at z %.3f m, buoy x %.3f m", sys ? sys->point_position(1)(2) : 0.0, c.m.body(0).x(0));
    const double rc = std::cbrt(0.75*0.5/M_PI);
    check(steps && sys && std::fabs(sys->point_position(1)(2) - (-50.0 + rc)) < 0.02 && std::fabs(c.m.body(0).x(0)) < 0.5
          && std::fabs(c.m.body(0).x(1)) < 1.0e-6, msg);
    bool err = false;
    try
    {
        coral_case d;
        d.read_string("time dt 0.05 end 1\npoint lost 0 0 -10\n", ".");
    }
    catch(const std::exception &e) {err = std::string(e.what()).find("lost") != std::string::npos;}
    check(err, "a point without lines is an error");
}

// line types and lines of several sections (chain - polyester - chain)
static void test_mooring_sections()
{
    std::cout<<"mooring line types and sections"<<std::endl;
    coral_case c;
    bool ok = true;
    try
    {
        c.read_string("time dt 0.05 end 1\n"
                      "line_type chain d 0.15 mass 140 EA 1.5e9 BA 1e6 Cdn 2.4 Cdt 0.4 mu 1.0 mu_axial 0.7 mu_static 1.4 ks 1e6 cs 2e5\n"
                      "line_type poly d 0.16 mass 22 EA 2e8 BA 1e6 BA_slack Cl 0.8 cF 0.17\n"
                      "body fpso mass 1e7 inertia 1e9 1e9 1e9 cog 0 0 0\n"
                      "mooring leg dynamic a ground -640 0 -200 b fpso -20 0 -10 section chain 150 15 section poly 450 30 section chain 60 6\n"
                      "mooring opp dynamic a ground 640 0 -200 b fpso 20 0 -10 type chain L 660 nseg 40 BA 2e6 BA_slack Cl 0.6 dF 0.05 viv_tau 2\n", ".");
    }
    catch(const std::exception &e)
    {
        std::cout<<"  "<<e.what()<<std::endl;
        ok = false;
    }
    const mooring_system *leg = nullptr, *opp = nullptr;
    for(const auto &l : c.m.load_list)
        if(const auto *s = dynamic_cast<const mooring_system*>(l.get()))
            (s->npoints() ? leg : opp) = s;
    check(ok && leg && opp && leg->nlines()==3 && leg->npoints()==2 && leg->line_name(1)=="leg.2" && leg->point_name(0)=="leg.p1"
          && leg->line_nseg(1)==30, "chain-polyester-chain: three lines leg.1-3, junctions leg.p1, leg.p2");
    if(!leg || !opp)
        return;
    timeint ti(c.run.ti);
    ti.initialize(c.m, 0.0);
    // the static start: the horizontal tension is the same all along the line (no friction), the vertical one
    // grows by the weight of the suspended part
    Vec3 F1a, F1b, F2a, F2b, F3a, F3b;
    leg->line_end_forces(0, F1a, F1b);
    leg->line_end_forces(1, F2a, F2b);
    leg->line_end_forces(2, F3a, F3b);
    const double H = F3b(0);
    char msg[200];
    std::snprintf(msg, sizeof(msg), "horizontal tension %.2f kN at the fairlead, %.2f kN at the junctions, %.2f kN at the anchor",
                  -H/1e3, F2b(0)/1e3, F1a(0)/1e3);
    check(std::fabs(F1a(0) + H) < 1.0e-3*std::fabs(H) && std::fabs(F2a(0) + F1b(0)) < 1.0e-6*std::fabs(H)
          && std::fabs(F3a(0) + F2b(0)) < 1.0e-6*std::fabs(H), msg);
    const Vec3 p1 = leg->point_position(0), p2 = leg->point_position(1);
    std::snprintf(msg, sizeof(msg), "junctions at (%.1f, %.1f) and (%.1f, %.1f) m", p1(0), p1(2), p2(0), p2(2));
    check(p1(0) > -640.0 && p1(0) < p2(0) && p2(0) < -20.0 && p2(2) > p1(2), msg);
    std::vector<std::string> ch;
    opp->channel_names(ch);
    check(ch[0]=="opp_Fa_x", "a line of one type: a single line");
    const mooring_props &pc = leg->line_props(0);
    check(pc.mu==1.0 && pc.mu_axial==0.7 && pc.mu_static==1.4 && pc.ks==1.0e6 && pc.cs==2.0e5 && pc.v_eps==0.0 && opp->line_props(0).mu==1.0
          && leg->line_props(1).mu==0.0, "stick-slip friction from the line type (mu, mu_axial, mu_static, ks, cs)");
    check(!leg->line_props(0).BA_slack && leg->line_props(1).BA_slack && !leg->line_props(2).BA_slack && opp->line_props(0).BA_slack,
          "BA_slack from the line type (the polyester section) and from the line");
    const mooring_props &pp = leg->line_props(1), &po = opp->line_props(0);
    check(leg->line_props(0).Cl==0.0 && pp.Cl==0.8 && pp.cF==0.17 && pp.dF==0.08 && pp.viv_tau < 0.0
          && po.Cl==0.6 && po.cF==0.18 && po.dF==0.05 && po.viv_tau==2.0,
          "VIV from the line type (Cl, cF; dF, viv_tau default) and from the line (Cl, dF, viv_tau)");
    bool bad = false;
    try
    {
        coral_case c2;
        c2.read_string("time dt 0.05 end 1\n"
                       "body fpso mass 1e7 inertia 1e9 1e9 1e9 cog 0 0 0\n"
                       "mooring opp dynamic a ground 640 0 -200 b fpso 20 0 -10 L 660 d 0.15 mass 140 EA 1.5e9 Cl 0.7 viv_tau 0\n", ".");
    }
    catch(const std::exception &e)
    {
        bad = std::string(e.what()).find("viv_tau") != std::string::npos;
    }
    check(bad, "VIV: viv_tau 0 refused");
}

// bathymetry: a grid file under a dynamic line
static void test_bathymetry_input()
{
    std::cout<<"bathymetry"<<std::endl;
    {
        std::ofstream g("/tmp/coral_io_test_bathy.txt");
        g<<"# a 2 % slope rising to +x\n3 2 -200 -50 100 100\n";
        for(int j=0; j<2; ++j) for(int i=0; i<3; ++i) g<<-52.0 + 0.02*(-200.0 + 100.0*i)<<" ";
        g<<"\n";
    }
    coral_case c;
    bool ok = true;
    try
    {
        c.read_string("time dt 0.05 end 1\nbathymetry grid /tmp/coral_io_test_bathy.txt\n"
                      "mooring m dynamic a ground -150 0 -55 b ground 0 0 -5 L 190 d 0.1 mass 50 EA 1e8 BA 2e5 nseg 38\n"
                      "mooring f dynamic a ground -150 10 -55 b ground 0 10 -5 L 190 d 0.1 mass 50 EA 1e8 BA 2e5 nseg 38 seabed -55\n", ".");
    }
    catch(const std::exception &e)
    {
        std::cout<<"  "<<e.what()<<std::endl;
        ok = false;
    }
    std::vector<mooring_system*> ls;
    for(auto &l : c.m.load_list)
        if(auto *s = dynamic_cast<mooring_system*>(l.get())) ls.push_back(s);
    for(auto *s : ls)
        s->initialize(c.m, 0.0);
    // on the slope the lowest nodes lie on it (z = -52 + 0.02 x); the line with 'seabed -55' keeps the flat seabed
    double dmax = 0.0, zflat = 0.0;
    if(ls.size()==2)
    {
        for(const Vec3 &r : ls[0]->line_nodes(0))
            if(r(0) < -100.0) dmax = std::max(dmax, std::fabs(r(2) - (-52.0 + 0.02*r(0))));
        for(const Vec3 &r : ls[1]->line_nodes(0)) zflat = std::min(zflat, r(2));
    }
    char msg[160];
    std::snprintf(msg, sizeof(msg), "nodes near the anchor on the grid's slope to %.4f m; the flat line down to %.3f m", dmax, zflat);
    check(ok && ls.size()==2 && dmax < 0.01 && zflat < -54.99, msg);
}

// initial_pose: the whole model turned and moved after the set-up; the joints stay closed, the velocities turn
static void test_initial_pose()
{
    std::cout<<"initial_pose"<<std::endl;
    coral_case c;
    c.read_string("time dt 0.05 end 1\ngravity 0 0 -9.81\n"
                  "body a mass 1000 cog 0 0 -5 inertia 10 10 10\n"
                  "body b mass 100 cog 0 0 20 inertia 1 1 1 velocity 1 0 0 omega 0 0 2\n"
                  "joint j revolute a b point 0 0 10 axis 0 0 1\n"
                  "initial_pose offset 5 0 0 rpy 0 30 0\n", ".");
    const model &m = c.m;
    const rigid_body &a = m.body(m.find_body("a")), &b = m.body(m.find_body("b"));
    const double s = 0.5, co = std::sqrt(3.0)/2.0;
    const Mat3 Ry = (Mat3() << co, 0, s, 0, 1, 0, -s, 0, co).finished();
    VecX g; MatX G;
    m.constraints(g, G);
    const double e = (a.x - Vec3(5 - 5*s, 0, -5*co)).norm() + (b.x - Vec3(5 + 20*s, 0, 20*co)).norm()
                   + (a.R - Ry).norm() + (b.R - Ry).norm() + (b.v - Vec3(co, 0, -s)).norm() + (b.w - Vec3(0, 0, 2)).norm();
    char msg[160];
    std::snprintf(msg, sizeof(msg), "initial_pose: bodies turned 30 deg about y and moved 5 m (error %.1e), joint closed (|g| %.1e)", e, g.norm());
    check(e < 1e-12 && g.norm() < 1e-12, msg);
}

// output ... only: the columns whose names start with the given prefixes
static void test_output_only()
{
    std::cout<<"output only"<<std::endl;
    coral_case c;
    c.read_string("time dt 0.05 end 1\noutput dt 0.1 file /tmp/coral_only.dat only a_ sp_\n"
                  "body a mass 1 cog 0 0 0\nbody b mass 1 cog 1 0 0\nspring sp a a 0 0 0 b b 1 0 0 k 10\n", ".");
    time_series ts;
    ts.open("/tmp/coral_only.dat", c.m, false, c.run.out_only);
    ts.write(c.m, 0.0);
    ts.close();
    std::ifstream f("/tmp/coral_only.dat");
    std::string l1, l2, l3;
    std::getline(f, l1); std::getline(f, l2); std::getline(f, l3);
    std::istringstream h(l2), d(l3);
    std::vector<std::string> names; std::string w;
    h>>w;
    while(h>>w) names.push_back(w);
    int nv = 0; double x;
    while(d>>x) ++nv;
    bool ok = c.run.out_only.size()==2 && names.size()==ts.columns().size() && (int)names.size()==nv && names[0]=="t";
    for(size_t i=1; i<names.size(); ++i) ok = ok && (names[i].rfind("a_", 0)==0 || names[i].rfind("sp_", 0)==0);
    check(ok && names.size() == 13 + (size_t)std::count_if(names.begin(), names.end(), [](const std::string &n){return n.rfind("sp_", 0)==0;}),
          "output only a_ sp_: t, the 12 columns of body a and the spring's channels; header and values agree");
}

// output ... only with patterns: * and ? against the whole name (many bodies: one channel of each)
static void test_output_pattern()
{
    std::cout<<"output only with patterns"<<std::endl;
    coral_case c;
    c.read_string("time dt 0.05 end 1\noutput dt 0.1 file /tmp/coral_only2.dat only *_tension b?_z a_x\n"
                  "body a mass 1 cog 0 0 0\nbody b1 mass 1 cog 1 0 0\nbody b2 mass 1 cog 2 0 0\nbody b10 mass 1 cog 3 0 0\n"
                  "spring s1 a a 0 0 0 b b1 1 0 0 k 10\nspring s2 a b1 1 0 0 b b2 2 0 0 k 10\n", ".");
    time_series ts;
    ts.open("/tmp/coral_only2.dat", c.m, false, c.run.out_only);
    const std::vector<std::string> &got = ts.columns();
    std::string all;
    for(const auto &n : got) all += n + " ";
    // a_x a prefix (a_x only here); b?_z: b1_z and b2_z, not b10_z; *_tension: both springs
    const bool ok = got.size()==6 && got[0]=="t" && got[1]=="a_x" && got[2]=="b1_z" && got[3]=="b2_z"
                    && got[4]=="s1_tension" && got[5]=="s2_tension";
    check(ok, "output only *_tension b?_z a_x: " + all);
    ts.close();
}

// the output in the time of the fluid: the column t is CORAL's time minus the shift, lines before the start left out
static void test_output_shift()
{
    std::cout<<"output shifted to the time of the fluid"<<std::endl;
    coral_case c;
    c.read_string("time dt 0.05 end 1\nbody a mass 1 cog 0 0 0\n", ".");
    time_series ts;
    ts.open("/tmp/coral_shift.dat", c.m, false, {"a_x"}, 1.0, 0.0);
    for(double t : {0.0, 0.5, 1.0, 1.5}) {c.m.bodies[0].x(0) = t; ts.write(c.m, t);}
    ts.close();
    std::ifstream f("/tmp/coral_shift.dat");
    std::string l, note;
    std::vector<std::pair<double, double>> rows;
    while(std::getline(f, l))
    {
        if(l.rfind("# t:", 0)==0) note = l;
        if(l.empty() || l[0]=='#') continue;
        std::istringstream r(l); double t, x; r>>t>>x; rows.push_back({t, x});
    }
    const bool ok = rows.size()==2 && rows[0].first==0.0 && rows[0].second==1.0 && rows[1].first==0.5 && rows[1].second==1.5
                    && note.find("- 1 s")!=std::string::npos;
    check(ok, "shift 1 s: the states at CORAL's 1 and 1.5 s written as t = 0 and 0.5, the earlier ones left out, header note");
}

// statistics of the channels: mean, std, extremes and their times, angles unwrapped, sums through a checkpoint
static void test_statistics()
{
    std::cout<<"statistics of the channels"<<std::endl;
    coral_case c;
    c.read_string("time dt 0.1 end 1\nbody a mass 1 cog 0 0 0\nbody b mass 1 cog 1 0 0\n"
                  "spring sp a a 0 0 0 b b 1 0 0 k 10 L0 0.5\n", ".");
    auto set = [&](int i)
    {
        // a_x: 0 1 2 ... 9 (i = 0..9); the yaw of a goes from 172 through 180 to 217 deg; b stays
        c.m.bodies[0].x(0) = double(i);
        c.m.bodies[0].R = matrix_from_euler(Vec3(0.0, 0.0, (172.0 + 5.0*i)*M_PI/180.0));
    };
    channel_statistics st, st2;
    st.open("/tmp/coral_stats.txt", c.m, {"a_x", "a_yaw", "sp_*"}, 0.2, 0.0);
    st2.open("/tmp/coral_stats.txt", c.m, {"a_x", "a_yaw", "sp_*"}, 0.2, 0.0);
    std::vector<double> ck;
    for(int i=0; i<12; ++i)
    {
        set(std::min(i, 9));
        st.sample(c.m, 0.1*i);
        if(i==6)
        {
            st.save_state(ck);
            size_t k = 0;
            if(!st2.load_state(ck, k) || k != ck.size()) st2 = channel_statistics();
        }
        if(i > 6) st2.sample(c.m, 0.1*i);
    }
    // samples from t = 0.2: i = 2..11 -> x = 2..9, 9, 9
    const std::vector<double> x = {2, 3, 4, 5, 6, 7, 8, 9, 9, 9};
    double m = 0.0, v = 0.0;
    for(double q : x) m += q/x.size();
    for(double q : x) v += (q - m)*(q - m)/(x.size() - 1);
    double mean, sd, mn, tmn, mx, tmx, ym, ysd, ymn, ytmn, ymx, ytmx;
    (void)ym; (void)ysd; (void)ytmn; (void)ytmx;
    const auto &names = st.columns();
    st.column(0, mean, sd, mn, tmn, mx, tmx);
    st.column(1, ym, ysd, ymn, ytmn, ymx, ytmx);
    bool same = st2.samples()==st.samples() && st2.columns().size()==names.size();
    for(size_t i=0; same && i<names.size(); ++i)
    {
        double a[6], b[6];
        st.column(i, a[0], a[1], a[2], a[3], a[4], a[5]); st2.column(i, b[0], b[1], b[2], b[3], b[4], b[5]);
        for(int q=0; q<6; ++q) same = same && std::fabs(a[q] - b[q]) <= 1e-12*(1.0 + std::fabs(a[q]));
    }
    st.write();
    std::ifstream f("/tmp/coral_stats.txt");
    std::string l; int lines = 0;
    while(std::getline(f, l)) if(!l.empty() && l[0]!='#') ++lines;
    const bool ok = names.size() >= 3 && names[0]=="a_x" && names[1]=="a_yaw" && names[2].rfind("sp_", 0)==0
                    && st.samples()==10 && std::fabs(mean - m) < 1e-12 && std::fabs(sd - std::sqrt(v)) < 1e-12
                    && mn==2.0 && std::fabs(tmn - 0.2) < 1e-12 && mx==9.0 && std::fabs(tmx - 0.9) < 1e-12
                    && std::fabs(std::remainder(ymn - 182.0, 360.0)) < 1e-9 && std::fabs(ymx - ymn - 35.0) < 1e-9
                    && same && lines==(int)names.size();
    char msg[400];
    std::snprintf(msg, sizeof(msg), "a_x from t = 0.2: mean %.3f, std %.3f, min %.0f at %.1f s, max %.0f at %.1f s; the yaw through "
                  "180 deg unwrapped: %.1f to %.1f deg (182 to 217); %s", mean, sd, mn, tmn, mx, tmx, ymn, ymx,
                  same ? "the same after a checkpoint" : "NOT the same after a checkpoint");
    check(ok, msg);
}

// shape <body> stl: the surface of a body (all triangles of the STL), placed like a hull's database; the rigid motion per
// output in the time of the fluid: the bodies of an output at fluid time T written once CORAL is the shift past it,
// interpolated between CORAL's steps, with the output's time and step (body_motion_output)
static void test_body_shape_output()
{
    std::cout<<"bodies with a shape, their motion per output (LAGOON bodies)"<<std::endl;
    {
        std::ofstream f("/tmp/coral_tri.stl");
        f<<"solid t\n facet normal 0 0 1\n  outer loop\n   vertex 0 0 -0.5\n   vertex 2 0 -0.5\n   vertex 0 1 0.8\n  endloop\n endfacet\n"
           " facet normal 0 0 1\n  outer loop\n   vertex 0 0 0.9\n   vertex -1 0 0.9\n   vertex 0 -1 0.9\n  endloop\n endfacet\nendsolid t\n";
    }
    coral_case c;
    c.read_string("time dt 0.1 end 4\nfluid_coupling origin 0 0 1.95\nbody a mass 1 cog 1.4 2 0.25 rpy 0 0 30\nbody b mass 1 cog 5 0 0\n"
                  "shape a stl /tmp/coral_tri.stl at 1 2 0 rotz 30\nshape b stl /tmp/coral_tri.stl at 5 0 0\n", ".");
    const Mat3 Rz = matrix_from_euler(Vec3(0.0, 0.0, 30.0*M_PI/180.0));
    double eshape = 0.0;
    const std::vector<Vec3> stl = {Vec3(0,0,-0.5), Vec3(2,0,-0.5), Vec3(0,1,0.8), Vec3(0,0,0.9), Vec3(-1,0,0.9), Vec3(0,-1,0.9)};
    if(c.body_shapes.size()==2 && c.body_shapes[0].vertices.size()==6)
        for(int i=0; i<6; ++i)
            eshape = std::max(eshape, (c.m.bodies[0].R*c.body_shapes[0].vertices[i] + c.m.bodies[0].x - (Rz*stl[i] + Vec3(1, 2, 0))).norm());
    else
        eshape = 1.0;
    c.run.out_shift = 1.0;
    struct rec {int body; double t; long long step; Vec3 c; Mat3 R; double ex, ex0;};
    std::vector<rec> out;
    const Vec3 xa0 = c.m.bodies[0].x, xb0 = c.m.bodies[1].x;
    const Mat3 Ra0 = c.m.bodies[0].R;
    const Vec3 o(0.0, 0.0, 1.95);
    body_motion_output bm(c, [&](int body, int points, const double *x0, const double *x, const double R[9], const double cc[3],
                                 double t, long long step)
    {
        rec r; r.body = body; r.t = t; r.step = step; r.c = Vec3(cc[0], cc[1], cc[2]); r.ex = 0.0; r.ex0 = 0.0;
        for(int i=0; i<3; ++i) for(int j=0; j<3; ++j) r.R(i, j) = R[3*i+j];
        for(int p=0; p<points; ++p)
        {
            const Vec3 v0(x0[3*p], x0[3*p+1], x0[3*p+2]), v(x[3*p], x[3*p+1], x[3*p+2]);
            r.ex = std::max(r.ex, (v - (r.R*v0 + r.c)).norm());
            // the mesh at the start, in the fluid's frame
            const Vec3 start = body==0 ? Vec3(Rz*stl[p] + Vec3(1, 2, 0)) : Vec3(stl[p] + Vec3(5, 0, 0));
            r.ex0 = std::max(r.ex0, (v0 + (body==0 ? xa0 : xb0) + o - (start + o)).norm());
        }
        out.push_back(r);
        return true;
    }, 0.0);
    // CORAL steps of 0.1 s: body a moves 0.3 m/s along x and turns 10 deg/s about z, b heaves 0.2 m/s; fluid outputs at
    // 0.25, 0.75, 2.0 and 3.5 s
    const std::vector<std::pair<double, long long>> outputs = {{0.25, 1}, {0.75, 2}, {2.0, 3}, {3.5, 4}};
    size_t next = 0;
    for(int i=1; i<=40; ++i)
    {
        const double t = 0.1*i;
        c.m.bodies[0].x = xa0 + Vec3(0.3*t, 0.0, 0.0);
        c.m.bodies[0].R = matrix_from_euler(Vec3(0.0, 0.0, 10.0*t*M_PI/180.0))*Ra0;
        c.m.bodies[1].x = xb0 + Vec3(0.0, 0.0, 0.2*t);
        bm.after_step(t);
        while(next < outputs.size() && outputs[next].first <= t + 1e-12)
        {
            bm.output(outputs[next].first, outputs[next].second, t);
            ++next;
        }
    }
    // the outputs 0.25, 0.75, 2.0 written (CORAL past 1.25, 1.75, 3.0), 3.5 still waiting
    double ec = 0.0, eR = 0.0, ex = 0.0, ex0 = 0.0;
    bool order = out.size()==6;
    for(size_t k=0; k<out.size(); ++k)
    {
        const rec &r = out[k];
        const double T = r.t + 1.0;
        const Vec3 cref = r.body==0 ? Vec3(xa0 + Vec3(0.3*T, 0, 0) + o) : Vec3(xb0 + Vec3(0, 0, 0.2*T) + o);
        const Mat3 Rref = r.body==0 ? matrix_from_euler(Vec3(0.0, 0.0, 10.0*T*M_PI/180.0)) : Mat3::Identity();
        ec = std::max(ec, (r.c - cref).norm()); eR = std::max(eR, (r.R - Rref).norm());
        ex = std::max(ex, r.ex); ex0 = std::max(ex0, r.ex0);
        order = order && r.t==outputs[k/2].first && r.step==outputs[k/2].second && r.body==int(k%2);
    }
    char msg[400];
    std::snprintf(msg, sizeof(msg), "shapes in the body frames (%.1e, the triangle above the water kept); 3 outputs of 2 bodies written "
                  "1 s late with their times and steps, 1 waiting (%d); motion at t + 1 s: centre %.1e, rotation %.1e; "
                  "corners = R x0 + c (%.1e); x0 the mesh at the start (%.1e)", eshape, int(bm.waiting()), ec, eR, ex, ex0);
    check(eshape < 1e-12 && order && bm.waiting()==1 && ec < 1e-12 && eR < 1e-12 && ex < 1e-12 && ex0 < 1e-12, msg);
}

// the read-only check (CORAL <file> check, LAGOON's parts editor): the model built, the panel solver's work left out, the
// errors with their lines as in a run
static void test_check_only()
{
    std::cout<<"check only: the input read without the panel solver's work"<<std::endl;
    const std::string text = "body b mass 4000 cog 0 0 0\n"
                             "hydro h panel sphere 1 8 4 bodies b frequencies 1 2 2\n"
                             "time dt 0.01 end 1\n";
    coral_case full, quick;
    quick.check_only = true;
    bool ok = true;
    try {full.read_string(text); quick.read_string(text);}
    catch(const std::exception &e) {std::cout<<"  "<<e.what()<<std::endl; ok = false;}
    check(ok && full.m.load_list.size() == quick.m.load_list.size() + 1 && quick.m.nbody() == 1,
          "the hydro load of the panel database left out, the body there (" + std::to_string(full.m.load_list.size()) + " vs "
          + std::to_string(quick.m.load_list.size()) + " loads)");
    auto msg = [](const std::string &t)
    {
        try {coral_case c; c.check_only = true; c.read_string(t);} catch(const std::exception &e) {return std::string(e.what());}
        return std::string();
    };
    std::string e = msg("body b mass 1\nhydro h panel sphere 1 8 4 bodies c frequencies 1 2 2\n");
    check(e.find("line 2")!=std::string::npos, "an unknown body of the panel database, line 2: " + e);
    e = msg("body b mass 1\nseakeeping s panel wigley 10 1 0.5 8 4\n");
    check(e.find("line 2")!=std::string::npos, "seakeeping without speeds is still said: " + e);
    e = msg("body b mass 1\nresistance r panel wigley 10 1 0.5 8 4 froude 0.3\ntime dt 0.01 end 1\n");
    check(e.empty(), "resistance read, not computed" + (e.empty() ? std::string() : ": " + e));
}

// initial_pose moves every body: refused when beam elements are clamped to the ground (their elements there would start
// strained), allowed on a floating frame
static void test_initial_pose_ground()
{
    std::cout<<"initial_pose with beams on the ground"<<std::endl;
    const std::string beam = "section s tube D 1 t 0.02 E 2.1e11 G 8.1e10 rho 7850\n";
    auto msg = [](const std::string &t)
    {
        try {coral_case c; c.read_string(t);} catch(const std::exception &e) {return std::string(e.what());}
        return std::string();
    };
    std::string e = msg(beam + "member m p1 0 0 0 p2 0 0 10 n 4 section s end1 ground\ninitial_pose offset 0 0 -0.01\ntime dt 0.01 end 0.1\n");
    check(e.find("initial_pose")!=std::string::npos && e.find("ground")!=std::string::npos, "a member clamped to the ground refused: " + e);
    e = msg(beam + "member m p1 0 0 0 p2 0 0 10 n 4 section s end1 ground\ninitial_pose offset 0 0 0\ntime dt 0.01 end 0.1\n");
    check(e.empty(), "a zero pose allowed" + (e.empty() ? std::string() : ": " + e));
    e = msg(beam + "member m p1 0 0 0 p2 0 0 10 n 4 section s\ninitial_pose offset 1 0 0 rpy 0 5 0\ntime dt 0.01 end 0.1\n");
    check(e.empty(), "a free member moved" + (e.empty() ? std::string() : ": " + e));
}

int main()
{
    test_full_model();
    test_check_only();
    test_initial_pose_ground();
    test_errors();
    test_unknown_words();
    test_same_as_code();
    test_structure();
    test_offshore();
    test_names_as_keys();
    test_mooring_points();
    test_mooring_sections();
    test_bathymetry_input();
    test_output_pattern();
    test_output_shift();
    test_statistics();
    test_body_shape_output();
    test_initial_pose();
    test_output_only();
    std::cout<<(nfail ? "FAILED: " : "all passed")<<(nfail ? std::to_string(nfail) : "")<<std::endl;
    return nfail ? 1 : 0;
}
