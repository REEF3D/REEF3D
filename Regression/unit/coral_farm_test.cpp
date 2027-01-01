/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2026 Hans Bihs

This file is part of REEF3D.

REEF3D is free software; you can redistribute it and/or modify it
under the terms of the GNU General Public License as published by
the Free Software Foundation; either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT
ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License
for more details.

You should have received a copy of the GNU General Public License
along with this program; if not, see <http://www.gnu.org/licenses/>.
--------------------------------------------------------------------
Architect: Hans Bihs
--------------------------------------------------------------------*/
// REEF3D::CORAL: fish farms and other aquaculture structures from their input: the keywords that stand for many lines,
// collar and pipes in water, frame moorings, skirts, closed cages, longlines, seaweed, nets on supports moved from outside,
// cycle counting, extremes and the load cases after NS 9415.
//   g++ -O2 -DEIGEN_NO_DEBUG -std=c++20 -I../../ThirdParty/eigen-5.0.0 -I../../src coral_farm_test.cpp <coral objects> -ldl

#include"coral/aqua/coral_hung.h"
#include"coral/aqua/coral_net.h"
#include"coral/core/coral_static.h"
#include"coral/io/coral_input.h"
#include"coral/io/coral_input_farm.h"
#include"coral/io/coral_output.h"
#include"coral/loadcase/coral_ns9415.h"
#include"coral/post/coral_extremes.h"
#include"coral/post/coral_fatigue.h"
#include"coral/post/coral_results.h"
#include<cmath>
#include<cstdio>
#include<fstream>
#include<iostream>
#include<random>
#include<sstream>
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

static double channel(coral_case &c, const std::string &name, double t)
{
    for(const auto &l : c.m.load_list)
    {
        std::vector<std::string> n;
        std::vector<double> v;
        l->channel_names(n);
        l->channel_values(c.m, t, v);
        for(size_t i=0; i<n.size() && i<v.size(); ++i) if(n[i] == name) return v[i];
    }
    return std::nan("");
}

static bool run(coral_case &c, double t0, double t1, double dt)
{
    timeint ti(c.run.ti);
    ti.initialize(c.m, t0);
    const int n = (int)std::lround((t1 - t0)/dt);
    for(int i=0; i<n; ++i)
        if(!ti.step(c.m, t0 + i*dt, dt))
            for(int k=0; k<8; ++k)
                if(!ti.step(c.m, t0 + i*dt + k*dt/8.0, dt/8.0)) return false;
    return true;
}

static const char *COLLAR = "gravity 0 0 -9.81\ncollar c center 0 0 0 R 8 n 24 pipe 0.315 0.0286 pipes 2 spacing 0.8 brackets 12 handrail 1 0.11 0.01 beta 0.02\n";

int main()
{
    std::printf("collar\n");
    {
        coral_case c;
        c.msg_out = &quiet;
        c.read_string(COLLAR);
        double mass = 0.0;
        for(const auto &b : c.m.bodies) mass += b.mass;
        const static_result r = static_solve(c.m, 0.0);
        double z = 0.0;
        for(int i=0; i<24; ++i) z += c.m.body(c.m.find_body(i==0 ? "c.p0:0" : "c.p" + std::to_string(i-1) + ":1")).x(2)/24.0;
        // two circular pipes (polygons of 24 sides) carry it: the wet area of a circle from its draft
        const double L = 24.0*2.0*std::sin(M_PI/24.0)*(8.0 + 8.8);
        const double R = 0.1575, h = -z, a = std::acos(std::clamp(-h/R, -1.0, 1.0));       // half the wet angle from below
        const double A = R*R*(a - std::sin(a)*std::cos(a));
        check(r.converged, str("floats in its equilibrium, draft of the axis %.4f m, %.0f kg", h, mass));
        check(std::fabs(1025.0*A*L/mass - 1.0) < 0.02, str("displaced water %.1f kg", 1025.0*A*L));
        // heave: pushed down and let go, it comes back
        for(auto &b : c.m.bodies) b.x(2) -= 0.05;
        const bool ok = run(c, 0.0, 6.0, 0.05);
        check(ok && std::fabs(c.m.body(c.m.find_body("c.p5:1")).x(2) - z) < 0.02, str("5 cm down and let go: %.4f m after 6 s, %.4f at rest", c.m.body(c.m.find_body("c.p5:1")).x(2), z));
    }

    std::printf("frame mooring\n");
    {
        coral_case c;
        c.msg_out = &quiet;
        c.read_string("gravity 0 0 -9.81\ncollar c1 center 0 0 0 R 8 n 24 pipe 0.315 0.0286 beta 0.02\ncollar c2 center 40 0 0 R 8 n 24 pipe 0.315 0.0286 beta 0.02\n"
                      "rope_type frame d 0.048 mass 1.1 EA 5e6\nrope_type anchor d 0.056 mass 1.6 EA 6e6\nrope_type chain d 0.03 mass 18 EA 5e7\n"
                      "mooring_grid g cages 2 1 center 20 0 spacing 40 frame_depth 6 seabed -40 collars c1 c2 bridles 2 frame frame anchor anchor "
                      "bridle frame anchor_length 110 chain chain 15 plate 60 buoy 1.0 120 1.0\n"
                      "net_type t d 0.003 l 0.025 EA 1500 beta 0.01\n"
                      "net n1 type t circular 0 0 R 8 top 0 depth 10 cone 3 2 n 24 3 attach c1\nnet n2 type t circular 40 0 R 8 top 0 depth 10 cone 3 2 n 24 3 attach c2\n"
                      "sinkers s1 net n1 n 8 mass 80 volume 0.01 CdA 0.05\nsinkers s2 net n2 n 8 mass 80 volume 0.01 CdA 0.05\ncurrent 0.5 0 0\n");
        const static_result r = static_solve(c.m, 0.0);
        check(r.converged, str("static equilibrium of two cages in a current: %.0f iterations", r.iterations));
        c.m.initialize(0.0);
        // the anchors hold all the drag: the sum of the horizontal forces at the anchors and the drag of nets, pipes, ropes
        const double up = channel(c, "g.ax0_0c_Ta", 0.0), down = channel(c, "g.ax1_0c_Ta", 0.0);
        const double d1 = channel(c, "n1_Fx", 0.0), d2 = channel(c, "n2_Fx", 0.0);
        check(up > 2.0*down, str("anchor line against the current %.0f N, with it %.0f N", up, down));
        check(d2 < 0.9*d1 && d2 > 0.5*d1, str("drag of the front cage %.0f N, of the one in its wake %.0f N", d1, d2));
        double Fa = 0.0;
        const net_system *g = nullptr;
        for(const net_system *s : c.nets) if(s->name() == "g.fx0_0") g = s;
        if(g)
            for(int i=0; i<g->nnodes(); ++i)
                if(g->position(c.m, i)(2) < -39.9 && g->velocity(c.m, i).norm() == 0.0 && std::fabs(g->node_start(i)(2) + 40.0) < 1.0e-6)
                {
                    const Vec3 F = g->node_force(c.m, 0.0, i);
                    if(std::fabs(F(0)) > 1.0e-9 || std::fabs(F(1)) > 1.0e-9) Fa += F(0);
                }
        double all = 0.0;
        for(const auto &l : c.m.load_list)
        {
            std::vector<std::string> n;
            std::vector<double> v;
            l->channel_names(n);
            l->channel_values(c.m, 0.0, v);
            for(size_t i=0; i<n.size() && i<v.size(); ++i) if(n[i].size() > 3 && n[i].substr(n[i].size() - 3) == "_Fx") all += v[i];
        }
        // the buoys and sinkers have no channel of their drag
        check(Fa > all && Fa < 1.08*all, str("horizontal force on the anchors %.0f N, drag of nets, ropes and pipes %.0f N", Fa, all));
    }

    std::printf("a broken line\n");
    {
        coral_case c;
        c.msg_out = &quiet;
        c.read_string("gravity 0 0 -9.81\nrho 1025\nrope_type r d 0.02 mass 1.0 EA 1e5\nrope a type r a ground 0 0 -5 b at 0 0 -10 n 5\n"
                      "node_weight w at a:5 mass 50 volume 0.01\nrope b type r a a:5 b ground 5 0 -10 n 5 break_time 1.0\n");
        run(c, 0.0, 2.0, 0.02);
        check(channel(c, "b_Tb", 2.0) == 0.0 && channel(c, "a_Tmax", 2.0) > 300.0, "lets go at its time, the other rope holds the weight");
    }

    std::printf("a light net at a large time step\n");
    {
        // a sheet of 0.3 m with twines of milligrams in a slow current: with the damping of rigid structures (0.8) its
        // twines started to vibrate after 2 s
        coral_case c;
        c.msg_out = &quiet;
        c.read_string("gravity 0 0 -9.81\nrho 1000\nwater nu 1e-6\nnet_type pe d 0.0026 l 0.020 EA 1160 k2 32.155 Sn 0.243 rho 950\n"
                      "net s type pe sheet 1 0.05 -0.001 0 0.3 0 0 0 -0.3 n 9 9\nsinkers bar net s n 10 mass 0.0073 volume 9.5e-7 CdA 2.1e-4\n"
                      "current 0.058 0 0\ntime dt 0.02 end 5\n");
        timeint ti(c.run.ti);
        ti.initialize(c.m, 0.0);
        double lo = 1.0e30, hi = 0.0, side = 0.0;
        for(int i=0; i<400; ++i)
        {
            if(!ti.step(c.m, 0.02*i, 0.02)) {hi = 1.0e30; break;}
            if(i < 250) continue;
            const double F = channel(c, "s_Fx", 0.02*(i+1));
            lo = std::min(lo, F);
            hi = std::max(hi, F);
            side = std::max(side, std::fabs(channel(c, "s_Fy", 0.02*(i+1))));
        }
        check(hi - lo < 1.0e-3*lo && side < 1.0e-9, str("drag %.5f to %.5f N over 3 s, across %.1e N", lo, hi, side));
    }

    std::printf("skirt\n");
    {
        double F[2];
        for(int k=0; k<2; ++k)
        {
            coral_case c;
            c.msg_out = &quiet;
            c.read_string(std::string("gravity 0 0 -9.81\nnet_type t d 0.003 l 0.025 EA 1500 beta 0.01\ncloth_type f Et 2e5 mass 0.6\n"
                          "net p type t circular 0 0 R 8 top 0 depth 10 cone 3 2 n 24 5\nsinkers s net p n 12 mass 60 volume 0.008 CdA 0.05\ncurrent 0.3 0 0\n")
                          + (k ? "skirt sk type f net p depth 4\n" : ""));
            static_solve(c.m, 0.0);
            c.m.initialize(0.0);
            F[k] = channel(c, "p_Fx", 0.0) + (k ? channel(c, "sk_Fx", 0.0) : 0.0);
        }
        check(F[1] > 1.2*F[0], str("drag of the pen %.0f N, with a skirt over 4 m %.0f N", F[0], F[1]));
    }

    std::printf("closed cage\n");
    {
        coral_case c;
        c.msg_out = &quiet;
        c.read_string("gravity 0 0 -9.81\ncollar c center 0 0 0 R 8 n 24 pipe 0.8 0.0471 pipes 2 spacing 1 brackets 12 beta 0.02\ncloth_type pvc Et 5e5 mass 1.1 rho 1300 beta 0.01\n"
                      "bag b type pvc circular 0 0 R 8 top 0.3 depth 6 cone 3 2 n 24 4 attach c head 0.05\n");
        const bool ok = run(c, 0.0, 15.0, 0.05);
        const double lv = channel(c, "b_level", 15.0), V = channel(c, "b_Vwater", 15.0);
        check(ok && lv > 0.0 && lv < 0.08 && V > 1300.0, str("the water inside stands %.3f m above the one outside, %.0f m3", lv, V));
    }

    std::printf("longline, seaweed\n");
    {
        coral_case c;
        c.msg_out = &quiet;
        c.read_string("gravity 0 0 -9.81\nrope_type bb d 0.032 mass 0.6 EA 8e5\nrope_type mus d 0.10 mass 9.4 EA 5e4 Cd 1.3\nrope_type anc d 0.04 mass 1.0 EA 2e6\n"
                      "longline l a -50 0 -3 b 50 0 -3 type bb n 50 L 101 droppers 20 6 mus 6 buoys 11 0.4 15 0.5 anchors -90 0 -30 90 0 -30 anc 50\ncurrent 0 0.4 0\n");
        const static_result r = static_solve(c.m, 0.0);
        const Vec3 x = c.nets[0]->position(c.m, c.nets[0]->find_node(Vec3(0,0,-3), 8.0));
        check(r.converged && x(1) > 1.0, str("longline in a cross current: static after %.0f iterations, its middle %.2f m down the current", r.iterations, x(1)));
        coral_case s;
        s.msg_out = &quiet;
        s.read_string("gravity 0 0 -9.81\nrope_type gl d 0.024 mass 0.35 EA 5e5\nseaweed s a -5 0 -3 b 5 0 -3 type gl n 10 L 10.05 fronds 30 1.5 0.15 0.002 rho 1040 E 5e6 segments 5\n"
                      "node_weight e0 at s:0 mass 1000\nnode_weight e1 at s:10 mass 1000\ncurrent 0 0.5 0 ramp 2\n");
        (void)run(s, 0.0, 0.5, 0.05);
        check(s.nets.size() == 1 && s.nets[0]->nnodes() == 11 + 11*5, str("seaweed line: %.0f nodes, fronds of 5 rods on 11 nodes", s.nets.empty() ? 0 : s.nets[0]->nnodes()));
    }

    std::printf("nets on supports moved from outside\n");
    {
        // a rope between two supports, the upper one in a circle: repeated stages do not change the result
        double T[2];
        std::vector<double> kept;
        for(int k=0; k<2; ++k)
        {
            hung_system h(1025.0, 9.81, "line");
            rope_props r;
            r.EA = 1.0e6;
            r.mass = 5.0;
            r.d = 0.03;
            const int a = h.net().add_node(Vec3(0,0,-20)), b = h.net().add_node(Vec3(15,0,0));
            h.support(a);
            h.support(b);
            h.net().add_rope(a, b, 10, r, 26.0, "l");
            h.net().drape(0);
            h.start(0.0, true);
            for(int i=1; i<=100; ++i)
            {
                const double t = 0.05*i;
                const Vec3 x(15.0 + std::sin(t), 0.0, 0.5*(1.0 - std::cos(t)));
                if(k==1) {h.move({Vec3(0,0,-20), x + Vec3(0.3,0,0)}); h.advance(0.05);}
                h.move({Vec3(0,0,-20), x});
                h.advance(0.05);
                h.accept();
            }
            T[k] = h.force(1).norm();
        }
        check(T[0] == T[1] && T[0] > 500.0, str("tension %.4f N, with a repeated stage %.4f N", T[0], T[1]));
    }

    std::printf("cycle counting and extremes\n");
    {
        // the example of ASTM E1049-85, figure 6: ranges 3 (1/2), 4 (1 1/2), 6 (1/2), 8 (1), 9 (1/2)
        const auto c = rainflow({-2, 1, -3, 5, -1, 3, -4, 4, -2});
        double n[10] = {0};
        for(const auto &q : c) n[(int)std::lround(q.range)] += q.count;
        check(n[3] == 0.5 && n[4] == 1.5 && n[6] == 0.5 && n[8] == 1.0 && n[9] == 0.5, "the example of ASTM E1049");
        std::vector<double> x;
        for(int i=0; i<=2000; ++i) x.push_back(100.0*std::sin(2.0*M_PI*i/20.0 + 0.3));
        sn_curve s;
        s.a = 1.0e10;
        s.m = 3.0;
        const auto cy = rainflow(x);
        const double r0 = 200.0*0.988, D = fatigue_damage(cy, s);
        check(std::fabs(D/(100.0*std::pow(r0, 3.0)/1.0e10) - 1.0) < 0.06, str("a sine of 100 cycles: damage %.3e", D));
        check(std::fabs(equivalent_range(cy, 3.0, 100.0)/r0 - 1.0) < 0.02, str("equivalent range %.1f", equivalent_range(cy, 3.0, 100.0)));
        const sn_curve ch = sn_curve::named("studless", 0.076);
        check(std::fabs(ch.cycles(50.0*2.0*0.25*M_PI*0.076*0.076*1.0e6)/(6.0e10/125000.0) - 1.0) < 1.0e-12, "studless chain, 50 MPa: 480 000 cycles");
        std::mt19937 g(1);
        std::uniform_real_distribution<double> U(0.0, 1.0);
        std::vector<double> m;
        for(int i=0; i<4000; ++i) m.push_back(10.0 - 2.0*std::log(-std::log(U(g))));
        const gumbel f = gumbel::fit(m);
        check(std::fabs(f.u - 10.0) < 0.1 && std::fabs(f.b - 2.0) < 0.08, str("Gumbel fit u %.3f (10), b %.3f (2)", f.u, f.b));
        check((int)peaks(x).size() >= 98, "peaks between upcrossings of the mean");
    }

    std::printf("load cases after NS 9415\n");
    {
        const std::string d = "/tmp/coral_ns9415_test";
        mkdir(d.c_str(), 0777);
        std::ofstream(d + "/farm.txt")<<"gravity 0 0 -9.81\nnet_type t d 0.003 l 0.025 EA 1500\nrope_type r d 0.03 mass 0.6 EA 5e5\n"
            "rope m1 type r a ground -30 0 -10 b at 0 0 0 n 6 L 32\nrope m2 type r in m1 a ground 30 5 -10 b m1:6 n 6 L 33\nrope m3 type r in m1 a ground 30 -5 -10 b m1:6 n 6 L 33\n"
            "node_weight buoy at m1:6 mass 200 volume 1.0 CdA 1.5\n";
        std::ofstream(d + "/site.txt")<<"base farm.txt\nsector 0 Hs 1.5 1.2 Tp 5 4.6 Vc 0.8 0.6 Vw 25 20\nsector 90 Hs 1.0 0.8 Tp 4 3.8 Vc 0.5 0.4\n"
            "waves regular periods 3\ntime dt 0.05 ramp 5\nfouling 1.5\naccident m2\n"
            "component line m1_Tmax capacity 150e3 rope\ncomponent all m?_Tmax capacity 150e3 rope\nstate 1.0 0 Hs 0.5 Tp 4 Vc 0.2\nfatigue line curve polyester 150e3\nlife 10\n";
        ns9415 lc(d + "/site.txt");
        const auto v = lc.cases();
        check(v.size() == 4 + 4 + 1, str("%.0f cases: 2 sectors x 2 combinations, the same with a broken line, 1 sea state", (double)v.size()));
        check(v[0].Hs == 1.5 && v[0].Vc == 0.6 && v[1].Hs == 1.2 && v[1].Vc == 0.8, "50-year waves with the 10-year current, and the reverse");
        std::ostringstream log;
        lc.generate(d + "/cases", log);
        std::stringstream in;
        in<<std::ifstream(d + "/cases/ALS1_000_m2/coral.txt").rdbuf();
        check(in.str().find("Sn 0.3") != std::string::npos && in.str().find("break_time 5") != std::string::npos && in.str().find("H 2.85") != std::string::npos,
              "marine growth, the broken line and the wave height 1.9 Hs in the input");
        bool ok = true;
        for(const auto &q : v)
        {
            coral_case c;
            c.msg_out = &quiet;
            c.read(d + "/cases/" + q.name + "/coral.txt");
            timeint ti(c.run.ti);
            ti.initialize(c.m, 0.0);
            time_series o;
            o.open(d + "/cases/" + q.name + "/coral_results.dat", c.m);
            o.write(c.m, 0.0);
            const int n = (int)std::lround(c.run.t_end/c.run.dt);
            for(int i=0; i<n && ok; ++i)
            {
                ok = ti.step(c.m, i*c.run.dt, c.run.dt);
                for(int k=0; k<8 && !ok; ++k) {ok = ti.step(c.m, (i + k/8.0)*c.run.dt, c.run.dt/8.0); if(!ok) break; if(k<7) ok = false;}
                o.write(c.m, (i+1)*c.run.dt);
            }
        }
        check(ok, "all cases run");
        std::stringstream w1, w2, rep;
        w1<<std::ifstream(d + "/cases/ULS1_000/coral.txt").rdbuf();
        w2<<std::ifstream(d + "/cases/ULS2_000/coral.txt").rdbuf();
        check(w1.str().find("wind steady U 25") != std::string::npos && w2.str().find("wind steady U 20") != std::string::npos, "the wind goes with the waves: of 50 years, of 10 years");
        lc.evaluate(d + "/cases", log);
        rep<<std::ifstream(d + "/cases/ns9415_report.md").rdbuf();
        check(rep.str().find("25.00 / 20.00") != std::string::npos && rep.str().find("| ULS2_090 |") != std::string::npos, "the report names the site and every case");
        std::vector<ns9415::row> r;
        std::vector<ns9415::life> l;
        lc.check(d + "/cases", r, l, log);
        check(r.size() == 4 && r[0].component == "line", str("%.0f rows", (double)r.size()));
        for(const auto &q : r)
            if(q.component == "line" && q.type == "ULS")
                check(q.gf == 1.15 && q.gm == 2.5 && std::fabs(q.utilisation() - q.F*1.15*2.5/150.0e3) < 1.0e-12, str("line in ULS: %.0f N, utilisation %.3f", q.F, q.utilisation()));
        for(const auto &q : r) if(q.type == "ALS") check(std::fabs(q.gm - 2.5/1.5) < 1.0e-12 && q.gf == 1.0, "ALS: load factor 1, material factor over 1.5");
        check(l.size() == 1 && l[0].years > 10.0, str("fatigue life %.3g years", l.empty() ? 0.0 : l[0].years));
    }

    std::printf("wrong input\n");
    {
        auto refused = [](const std::string &text) -> std::string
        {
            coral_case c;
            c.msg_out = &quiet;
            try {c.read_string(text);} catch(const std::exception &e) {return e.what();}
            return "";
        };
        const std::string g = "gravity 0 0 -9.81\n", nt = "net_type t d 0.003 l 0.025 EA 1500 beta 0.01\n", body = "circular 0 0 R 8 top 0 depth 6 cone 2 2 n 24 2";
        const std::string cf = "cloth_type f Et 5e5 mass 1.1\n", ct = COLLAR, net = "net a type t " + body;
        check(refused(ct + nt + net + " attach c\n").empty(), "the net as it should be is read");
        struct {std::string text, says, what;} q[] = {
            {ct + nt + net + " attachx c\n", "is it 'attach'?", "a misspelt key"},
            {g + cf + "bag b type f circular 0 0 R 8 top 0.3 depth 6 conex 3 2 n 24 4 head 0\n", "is it 'cone'?", "a bag that would have no floor"},
            {g + "net_type t d 0.003 l 0.025 EA 1500 rho\n", "missing after 'rho'", "a value that is missing at the end"},
            {g + "net_type t d 0.003 l EA 1500\n", "before 'EA'", "a value that is missing in between"},
            {g + "net_type t d nan l 0.025 EA 1500\n", "not a finite number", "nan"},
            {g + "net_type t d -0.003 l 0.025 EA 1500\n", "must be > 0", "a negative diameter"},
            {g + nt + "net a type t circular 0 0 R 8 top 0 depth 6 n 24.5 2\n", "whole number", "half a mesh"},
            {g + nt + "net a type t circular 0 0 R 8 top 0 depth 6 n 40000 50\n", "more than 1000000", "a net that does not fit into any memory"},
            {ct + nt + net + " attach c attach ground\n", "given twice", "a key given twice"},
            {g + "current 0.5 0 0 0.3\n", "belongs to nothing", "a number too many"},
            {g + nt + net + "\ncurrent 0.5 0 0\ncurrent 0.7 0 0\n", "current is given twice", "two currents"},
            {ct + nt + net + " attach c\n" + net + " attach c\n", "", "two nets of one name"},
            {g + cf + "bag b type f circular 0 0 R 8 top 0.3 depth 6 cone 3 2 n 24 4 attach ground head 0 pump -1 10 5\n", "t1 lies before t0", "a pump that ends before it starts"},
            {ct + nt + "net a type t circular 0 0 R 8 top 0 depth 6 n 24 2 attach c\nfeeding f net a rate 0.1 sink 0.1 tau 60 at 0 0\n", "open at the bottom", "feeding in a net without a bottom"}};
        for(const auto &e : q)
        {
            const std::string w = refused(e.text);
            check(!w.empty() && w.find(e.says) != std::string::npos, e.what + ": " + w);
        }
    }

    std::printf("closed cage pumped dry\n");
    {
        coral_case c;
        std::ostringstream told;
        c.msg_out = &told;
        c.read_string("gravity 0 0 -9.81\ncloth_type f Et 5e5 mass 1.1 rho 1300 beta 0.01 break 1e5\n"
                      "bag b type f circular 0 0 R 4 top 0.3 depth 2.5 cone 1 2 n 12 2 attach ground head 0.02 pump -20 0 100\n");
        const bool rest = static_solve(c.m, 0.0).converged;
        const double V0 = channel(c, "b_Vwater", 0.0);
        const bool ok = run(c, 0.0, 15.0, 0.05);
        const double V = channel(c, "b_Vwater", 15.0), level = channel(c, "b_level", 15.0);
        check(rest && ok && V >= 0.0 && V < 0.01*V0, str("%.1f m3 at the start, %.3f m3 after 15 s with 20 m3/s", V0, V));
        check(level > -4.0 && level < 0.1, str("level inside %.2f m", level));
        size_t n = 0;
        for(size_t k = told.str().find("b: empty"); k != std::string::npos; k = told.str().find("b: empty", k + 1)) ++n;
        check(n == 1, str("told %.0f time", (double)n));
    }

    std::printf("states that do not fit\n");
    {
        // the state of a net does not go into one with other meshes, nor cut off
        const std::string head = "gravity 0 0 -9.81\nnet_type t d 0.003 l 0.025 EA 1500 beta 0.01\ncurrent 0.3 0 0\nnet a type t circular 0 0 R 4 top 0 depth 4 cone 1 2 n ";
        coral_case a, b, d;
        for(coral_case *c : {&a, &b, &d}) c->msg_out = &quiet;
        a.read_string(head + "12 2 attach ground\n");
        b.read_string(head + "12 2 attach ground\n");
        d.read_string(head + "12 3 attach ground\n");
        for(coral_case *c : {&a, &b, &d}) c->m.initialize(0.0);
        run(a, 0.0, 0.5, 0.05);
        std::vector<double> s;
        a.nets[0]->save_state(s);
        size_t k = 0;
        check(b.nets[0]->load_state(s, k) && k == s.size(), "the state of the same net is taken");
        k = 0;
        check(!d.nets[0]->load_state(s, k), "that of a net with fewer meshes is refused");
        s.resize(s.size()/2);
        k = 0;
        check(!b.nets[0]->load_state(s, k), "half a state is refused");
    }

    std::printf("a line that softens\n");
    {
        // T = EA (s + k2 s^2) with k2 < 0 rises to EA/(4 |k2|) and stays there
        coral_case c;
        c.msg_out = &quiet;
        c.read_string("gravity 0 0 0\nrope_type r d 0.02 mass 0.4 EA 1e5 k2 -2\nrope l type r a ground 0 0 0 b ground 15 0 0 L 10 n 1\n");
        c.m.initialize(0.0);
        const double T = channel(c, "l_Ta", 0.0);
        check(std::fabs(T/12.5e3 - 1.0) < 1.0e-6, str("50 %% strain: %.1f N, largest of its law 12500 N", T));
    }

    std::printf(nfail ? "%d FAILED\n" : "all passed\n", nfail);
    return nfail ? 1 : 0;
}
