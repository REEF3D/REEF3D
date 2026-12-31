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
Author: Ahmet Soydan
--------------------------------------------------------------------*/
#include"coral/io/coral_self_propulsion.h"
#include"coral/core/coral_model.h"
#include<algorithm>
#include<cmath>
#include<cstdio>
#include<stdexcept>

namespace coral
{

namespace
{
    // where the propeller is in the input, in the water that comes to it along its shaft
    prop_load_settings captive(const model &m, const prop_load &p)
    {
        prop_load_settings s = p.settings();
        const rigid_body &b = m.body(s.body);
        s.speed -= s.downstream.normalized().dot(b.point_velocity(b.to_body(s.hub)));
        s.body = -1;
        return s;
    }

    // advance coefficient in open water with this KT; KQ there
    double identity(const prop_load &p, double n, double KT, double J, double &KQ)
    {
        const prop_geometry &g = p.flow().geometry();
        prop_settings s = p.settings().flow;
        s.cavity = nullptr;
        s.vapour.reset();
        const double D = g.D;
        double a = J, b = 0.0, fa = 0.0, fb = 0.0;
        for(int i = 0; i < 20; ++i)
        {
            if(!(a > 0.05)) throw std::runtime_error("no advance coefficient in open water with KT " + std::to_string(KT));
            // a new one each time: the wake of the one before would stay in the result (KQ 3e-4)
            propeller o(g, s);
            o.steady(a*n*D, n);
            fa = o.KT() - KT;
            KQ = o.KQ();
            if(std::fabs(fa) < 1e-5) return a;
            const double c = i && std::fabs(fa - fb) > 1e-9 ? a - fa*(a - b)/(fa - fb) : a + 2.0*fa;
            b = a;
            fb = fa;
            a = std::clamp(c, a - 0.3, a + 0.3);
        }
        throw std::runtime_error("no advance coefficient in open water with KT " + std::to_string(KT));
    }
}

self_propulsion_run captive_run(const model &m, const prop_load &p, const hull_propeller *h, double n, int turns)
{
    model q;
    q.gravity = m.gravity;
    q.msg = m.msg;
    prop_load_settings s = captive(m, p);
    s.n = n;
    prop_load &a = static_cast<prop_load&>(q.add_load(std::make_unique<prop_load>(q, p.flow().geometry(), s, p.name())));
    hull_propeller *b = nullptr;
    if(h)
    {
        hull_propeller_settings c = h->settings();
        c.save_wake = c.save_effective = "";
        b = static_cast<hull_propeller*>(&q.add_load(std::make_unique<hull_propeller>(h->hull(), a, s.flow.rho, c)));
    }
    self_propulsion_run r;
    r.n = n;
    q.initialize(0.0);
    const int N = s.flow.steps;
    const double dt = a.dt();
    for(int i = 1; i <= turns*N; ++i)
    {
        q.commit(i*dt, dt);
        if(i <= (turns - 1)*N) continue;
        const prop_load_sum f = a.flow().blades();
        r.T -= f.F(0)/N;
        r.Q += f.M(0)/N;
    }
    if(b) {r.t = b->deduction(); r.interaction = b->added(false); r.contraction = b->added(true); r.change = b->change();}
    else r.t = s.thrust_deduction;
    return r;
}

self_propulsion_result self_propulsion(const model &m, const prop_load &p, const hull_propeller *h, const self_propulsion_settings &s)
{
    const bool given = s.thrust > 0.0;
    self_propulsion_result r;
    r.needed = given ? s.thrust : s.resistance - s.tow;
    if(!(r.needed > 0.0)) throw std::runtime_error("the propeller has nothing to do: resistance minus tow, or thrust, must be > 0");
    if(p.settings().turbulence) throw std::runtime_error("not with turbulence: its thrust has no steady mean");
    if(!(s.tolerance > 0.0) || s.turns < 2 || s.most < 2 || s.deduction >= 1.0) throw std::runtime_error("tolerance > 0, turns 2 or more, thrust_deduction below 1");
    const prop_load_settings c = captive(m, p);
    r.speed = c.speed;
    double x = std::log(c.n), x0 = 0.0, y0 = 0.0;
    const double usual = 4.0;                                   // d ln T/d ln n of a propeller behind a ship: only the first step needs it
    for(int i = 0;; ++i)
    {
        self_propulsion_run a = captive_run(m, p, h, std::exp(x), s.turns);
        if(s.deduction >= 0.0) a.t = s.deduction;
        r.runs.push_back(a);
        const double F = given ? a.T : a.T*(1.0 - a.t);
        if(std::fabs(F/r.needed - 1.0) < s.tolerance) break;
        if(i + 1 >= s.most) throw std::runtime_error("the revolutions are not found in " + std::to_string(s.most) + " runs, last " + std::to_string(a.n) + " 1/s with " + std::to_string(F)
                                                     + " N of " + std::to_string(r.needed) + " N");
        const double y = F > 0.0 ? std::log(F/r.needed) : -1.0;
        double k = usual;
        if(i && F > 0.0 && std::fabs(x - x0) > 1e-9) k = std::clamp((y - y0)/(x - x0), 1.5, 15.0);
        x0 = x;
        y0 = y;
        x -= std::clamp(y/k, -0.25, 0.25);
    }
    const self_propulsion_run &a = r.runs.back();
    const prop_geometry &g = p.flow().geometry();
    const double D = g.D, rho = c.flow.rho;
    r.KT = a.T/(rho*a.n*a.n*std::pow(D, 4));
    r.KQ = a.Q/(rho*a.n*a.n*std::pow(D, 5));
    double KQ0;
    r.J = identity(p, a.n, r.KT, r.speed/(a.n*D)*(c.wake ? c.wake->mean(g.root_radius()/g.tip_radius(), 1.0) : 1.0), KQ0);
    r.w = 1.0 - r.J*a.n*D/r.speed;
    r.open = r.J*r.KT/(2.0*M_PI*KQ0);
    r.rotative = KQ0/r.KQ;
    r.hull = (1.0 - a.t)/(1.0 - r.w);
    r.power = 2.0*M_PI*a.n*a.Q;
    return r;
}

void write_self_propulsion(const std::string &file, const std::string &name, const self_propulsion_result &r, const self_propulsion_settings &s)
{
    std::FILE *f = std::fopen(file.c_str(), "w");
    if(!f) throw std::runtime_error("cannot write " + file);
    if(s.thrust > 0.0) std::fprintf(f, "# REEF3D::CORAL self_propulsion %s: thrust %g N given, %g m/s\n", name.c_str(), s.thrust, r.speed);
    else std::fprintf(f, "# REEF3D::CORAL self_propulsion %s: resistance %g N given, tow %g N, %g m/s\n", name.c_str(), s.resistance, s.tow, r.speed);
    std::fprintf(f, "# runs, the last one is the result: n[1/s] T[N] Q[Nm] t(%s) T(1-t)[N] wake_interaction wake_contraction wake_change\n", s.deduction >= 0.0 ? "given" : "computed, or that of the propeller's line");
    for(const auto &a : r.runs) std::fprintf(f, "# %.6f %.6g %.6g %.5f %.6g %.5f %.5f %.1e\n", a.n, a.T, a.Q, a.t, a.T*(1.0 - a.t), a.interaction, a.contraction, a.change);
    const self_propulsion_run &a = r.runs.back();
    std::fprintf(f, "# n[1/s] T[N] Q[Nm] KT KQ t w J eta_open eta_rotative eta_hull eta_all power[W]\n%.6f %.6g %.6g %.5f %.6f %.5f %.5f %.5f %.4f %.4f %.4f %.4f %.6g\n", a.n, a.T, a.Q, r.KT, r.KQ, a.t, r.w, r.J,
                 r.open, r.rotative, r.hull, r.open*r.rotative*r.hull, r.power);
    std::fclose(f);
}

}
