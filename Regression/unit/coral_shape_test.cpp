// REEF3D::CORAL unit test of the shape of the structure (coral/io/coral_shape: the triangle surface REEF3D writes to
// its LAGOON store with P 18): a strip-theory column of 10 strips is one closed tube (every edge in two triangles of
// opposite sense, the volume of the 16-sided prism, normals outward) that moves with its body; Morison members on the
// ground; tubes of different diameters stay apart; beam elements: the section's D, else the thin-walled tube of the
// stiffness (a tube section without D within 1 %), else on the line of a rotor's tower its linear diameter; the rotor:
// each blade the planform through its stations (leading edge a quarter chord before the station, the chord's angle
// from the rotor plane that of the aerodynamics, pitch included), hub, nacelle and the post to the tower top; the beam
// elements of flexible blades are not drawn as tubes.
// Build and run: coral_tests.sh (or as coral_io_test, with ../../src/coral/aero/*.cpp ../../src/coral/wind/*.cpp)
// Architect: Hans Bihs
#include "coral/aero/coral_rotor.h"
#include "coral/aero/coral_rotor_aero.h"
#include "coral/core/coral_model.h"
#include "coral/core/coral_rotation.h"
#include "coral/hydro/coral_morison.h"
#include "coral/hydro/coral_strip_hydro.h"
#include "coral/io/coral_shape.h"
#include "coral/structure/coral_beam.h"
#include "coral/wind/coral_wind.h"
#include <cmath>
#include <cstdio>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <utility>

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
static const double deg = M_PI / 180.0;

static int count(const shape_mesh &s, int part)
{
    int n = 0;
    for(int p : s.part)
        n += p == part;
    return n;
}
// closed and consistently oriented: every directed edge once, its reverse once
static bool closed(const shape_mesh &s, int part)
{
    std::map<std::pair<int, int>, int> e;
    for(size_t i = 0; i < s.tri.size(); ++i)
        if(s.part[i] == part)
            for(int q = 0; q < 3; ++q)
                ++e[{s.tri[i][q], s.tri[i][(q + 1) % 3]}];
    for(const auto &k : e)
        if(k.second != 1 || e.count({k.first.second, k.first.first}) == 0 || e[{k.first.second, k.first.first}] != 1)
            return false;
    return !e.empty();
}
// enclosed volume (divergence theorem): positive for outward normals
static double volume(const shape_mesh &s, int part)
{
    double V = 0.0;
    for(size_t i = 0; i < s.tri.size(); ++i)
        if(s.part[i] == part)
            V += s.points[s.tri[i][0]].dot(s.points[s.tri[i][1]].cross(s.points[s.tri[i][2]])) / 6.0;
    return V;
}

static void test_tubes()
{
    std::cout << "members as tubes" << std::endl;
    model m;
    rigid_body rb;
    rb.mass = 1.0e6;
    rb.inertia = Mat3::Identity() * 1.0e8;
    rb.x = Vec3(0, 0, -5.0);
    const int b = m.add_body(rb);
    strip_member c;
    c.p1 = Vec3(0, 0, -20.0);
    c.p2 = Vec3(0, 0, 10.0);
    c.D = 10.0;
    c.n = 10;
    m.add_load(std::make_unique<strip_hydro>(m, b, std::vector<strip_member>{c}, nullptr, 1025.0, 9.81, Vec3::Zero(), "col"));
    shape_mesh s;
    structure_shape(m, 0.0, s, 16);
    const double Vp = 0.5 * 16 * 25.0 * std::sin(2 * M_PI / 16) * 30.0;
    check(s.tri.size() == 64 && s.points.size() == 34 && closed(s, shape_mesh::hull),
          "a column of 10 strips: one closed tube of 16 sides (64 triangles, 34 points), every edge twice in opposite sense");
    check(std::fabs(volume(s, shape_mesh::hull) / Vp - 1.0) < 1e-12, fmt("its volume %.2f m^3 = the 16-sided prism's (normals outward)", Vp));
    // moved and turned with its body
    const shape_mesh s0 = s;
    m.bodies[b].x = Vec3(3.0, -2.0, -4.0);
    m.bodies[b].R = exp_so3(Vec3(0.1, -0.05, 0.3));
    structure_shape(m, 0.0, s, 16);
    double e = 0.0;
    for(size_t i = 0; i < s.points.size(); ++i)
        e = std::max(e, (s.points[i] - (m.bodies[b].x + m.bodies[b].R * (s0.points[i] - Vec3(0, 0, -5.0)))).norm());
    check(e < 1e-12 && s.body[0] == b, fmt("it moves with its body (%.1e m)", e));

    // Morison members on the ground, a thinner one continuing the column: two tubes
    model g;
    morison_member a, d;
    a.p1 = Vec3(0, 0, -10);
    a.p2 = Vec3(0, 0, 0);
    a.D = 2.0;
    a.n = 5;
    d.p1 = Vec3(0, 0, 0);
    d.p2 = Vec3(0, 0, 10);
    d.D = 1.0;
    d.n = 5;
    g.add_load(std::make_unique<morison_load>(g, -1, std::vector<morison_member>{a, d}, nullptr));
    structure_shape(g, 0.0, s, 12);
    check(s.tri.size() == 2 * 48 && s.body[0] == -1, "Morison members on the ground of different diameters: two tubes");
}

static void test_beams()
{
    std::cout << "beam elements" << std::endl;
    model m;
    const beam_section tube = beam_section::tube(6.0, 0.03, 2.1e11, 8.1e10, 7850.0);
    beam_section bare = tube;
    bare.D = 0.0;
    m.add_load(std::make_unique<beam_element>(m, beam_end{-1, Vec3(0, 0, 0)}, beam_end{-1, Vec3(0, 0, 10)}, tube));
    m.add_load(std::make_unique<beam_element>(m, beam_end{-1, Vec3(20, 0, 0)}, beam_end{-1, Vec3(20, 0, 10)}, bare));
    shape_mesh s;
    structure_shape(m, 0.0, s, 16);
    // radius of each tube from its first ring
    const double r1 = (s.points[0] - Vec3(0, 0, 0)).norm(), r2 = (s.points[34] - Vec3(20, 0, 0)).norm();
    check(count(s, shape_mesh::beam) == 128 && std::fabs(r1 - 3.0) < 1e-12, "a tube section: its D");
    check(std::fabs(r2 / 3.0 - 1.0) < 0.01, fmt("without D: the thin-walled tube of its stiffness, D %.3f m for 6 m", 2 * r2));
}

static airfoil flat()
{
    airfoil af;
    af.tables.emplace_back();
    for(int i = -180; i <= 180; ++i)
    {
        const double a = i * deg;
        af.tables.back().alpha.push_back(a);
        af.tables.back().cl.push_back(2 * M_PI * std::sin(a) * std::cos(a));
        af.tables.back().cd.push_back(0.01 + std::sin(a) * std::sin(a));
        af.tables.back().cm.push_back(0.0);
    }
    return af;
}
static rotor_spec design(int n)
{
    rotor_spec sp;
    sp.B = 3;
    sp.hub = Vec3(-6.0, 0, 90.0);
    sp.axis = Vec3(std::cos(5 * deg), 0, -std::sin(5 * deg));
    sp.precone = -2.5 * deg;
    sp.R_hub = 2.0;
    sp.airfoils.push_back(flat());
    for(int i = 0; i <= n; ++i)
    {
        blade_station st;
        st.r = 2.0 + 38.0 * i / n;
        st.chord = 3.5 - 2.5 * i / n;
        st.twist = (12.0 - 12.0 * i / n) * deg;
        sp.stations.push_back(st);
    }
    sp.hub_mass = 5.0e4;
    sp.hub_J = 1.0e5;
    sp.structure.frac = {0.0, 1.0};
    sp.structure.mass = {300.0, 300.0};
    sp.structure.EI_flap = {5.0e9, 5.0e9};
    sp.structure.EI_edge = {1.0e10, 1.0e10};
    sp.structure.twist = {0.0, 0.0};
    sp.structure.pitch_axis = {0.25, 0.25};
    sp.omega0 = 1.0;
    sp.pitch = 7.0 * deg;
    sp.aero.tower = true;
    sp.aero.tower_base = Vec3(0, 0, 0);
    sp.aero.tower_top = Vec3(0, 0, 86.0);
    sp.aero.D_base = 6.0;
    sp.aero.D_top = 4.0;
    return sp;
}

static void test_rotor()
{
    std::cout << "rotor" << std::endl;
    auto w = std::make_shared<wind_field>(10.0, 90.0);
    rotor_spec sp = design(20);
    model m;
    m.gravity = Vec3::Zero();
    const rotor_handles h = build_rotor(m, w, sp);
    m.bodies[h.hub].R = m.bodies[h.hub].R * exp_so3(Vec3(0.4, 0, 0));  // turned by some azimuth
    // the tower as two beam elements on the ground without D
    beam_section sec;
    sec.EA = 1.0e11;
    sec.EIy = sec.EIz = 5.0e11;
    m.add_load(std::make_unique<beam_element>(m, beam_end{-1, Vec3(0, 0, 0)}, beam_end{-1, Vec3(0, 0, 43)}, sec));
    m.add_load(std::make_unique<beam_element>(m, beam_end{-1, Vec3(0, 0, 43)}, beam_end{-1, Vec3(0, 0, 86)}, sec));
    shape_mesh s;
    structure_shape(m, 0.0, s, 16);
    check(count(s, shape_mesh::blade) == 3 * 2 * 20, "the blades: 3 x 20 quads of their planform");
    // the chord: its length and its angle from the rotor plane as the aerodynamics has it
    std::vector<station_load> L;
    h.aero->station_loads(m, 0.0, L);
    // blade points: after the tubes of the beams (2 x 34)
    int i0 = 2 * 34;
    double ec = 0.0, et = 0.0, ep = 0.0;
    const auto &st = h.aero->stations();
    for(int k = 0; k < (int)st.size(); ++k)
    {
        // the stations of a blade are in order from the root; the shape sorts them by the distance from the hub
        const Vec3 &le = s.points[i0 + 2 * k], &te = s.points[i0 + 2 * k + 1];
        const Vec3 cvec = le - te;
        ec = std::max(ec, std::fabs(cvec.norm() - st[k].chord));
        const Vec3 cd = cvec / cvec.norm();
        et = std::max(et, std::fabs(std::atan2(-cd.dot(L[k].n), cd.dot(L[k].t)) - L[k].theta));
        ep = std::max(ep, (te + 0.75 * cvec - L[k].P).norm());
    }
    check(ec < 1e-12 && ep < 1e-12, fmt("leading and trailing edge a chord apart (%.1e m), the station a quarter chord behind the leading edge (%.1e m)", ec, ep));
    check(et < 1e-12, fmt("the chord at the aerodynamic angle from the rotor plane, twist and 7 deg pitch (%.1e rad)", et));
    // the tower beams with the diameters of the tower potential flow: 6 m at the base, 5 m in the middle, 4 m at the top
    const double rb = (s.points[0] - Vec3(0, 0, 0)).norm(), rm = (s.points[16] - Vec3(0, 0, 43)).norm(),
                 rt = (s.points[34 + 16] - Vec3(0, 0, 86)).norm();
    check(std::fabs(rb - 3.0) < 1e-12 && std::fabs(rm - 2.5) < 1e-12 && std::fabs(rt - 2.0) < 1e-12,
          fmt("beams on the rotor's tower: its diameters %.2f, %.2f, %.2f m", 2 * rb, 2 * rm, 2 * rt));
    check(count(s, shape_mesh::hub) == 3 * 64 && closed(s, shape_mesh::hub) && volume(s, shape_mesh::hub) > 0.0,
          "hub, nacelle and the post to the tower top: three closed tubes");

    // flexible blades: their beam elements are not drawn as tubes
    rotor_spec fx = design(20);
    fx.blade_elements = 6;
    model mf;
    mf.gravity = Vec3::Zero();
    build_rotor(mf, w, fx);
    structure_shape(mf, 0.0, s, 16);
    int nbeam = 0;
    for(const auto &l : mf.load_list)
        nbeam += dynamic_cast<const beam_element *>(l.get()) != nullptr;
    check(nbeam == 18 && count(s, shape_mesh::beam) == 0 && count(s, shape_mesh::blade) == 3 * 2 * 20,
          "flexible blades (18 beam elements): drawn as their planform only");
}

int main()
{
    test_tubes();
    test_beams();
    test_rotor();
    std::cout << (nfail ? std::to_string(nfail) + " failed" : std::string("all passed")) << std::endl;
    return nfail ? 1 : 0;
}
