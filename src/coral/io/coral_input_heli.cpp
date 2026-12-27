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

#include"coral/io/coral_input_heli.h"
#include"coral/core/coral_model.h"
#include"coral/heli/coral_deck_pilot.h"
#include"coral/heli/coral_heli_rotor.h"
#include"coral/heli/coral_oleo.h"
#include"coral/wind/coral_air_wake.h"
#include<cmath>

namespace coral
{

const std::set<std::string> &heli_keywords()
{
    static const std::set<std::string> k = {"heli_rotor", "oleo", "deck_pilot", "air_wake"};
    return k;
}

namespace
{
    const double deg = M_PI/180.0;

    int body_named(const model &m, const input_item &it, const std::string &name)
    {
        if(name=="ground") return -1;
        const int b = m.find_body(name);
        if(b < 0) it.fail("unknown body '" + name + "'");
        return b;
    }

    template<class L>
    L *load_named(const model &m, const std::string &name)
    {
        for(const auto &l : m.load_list)
            if(L *q = dynamic_cast<L*>(l.get()))
                if(q->name()==name)
                    return q;
        return nullptr;
    }

    void add_rotor(model &m, const input_item &it, std::shared_ptr<const wind_inflow> wind, double rho_air)
    {
        heli_rotor_settings s;
        s.body = body_named(m, it, it.word("body"));
        s.hub = it.need_vec("hub");
        s.R = it.need("R");
        s.blades = (int)it.need("blades");
        s.chord = it.need("chord");
        s.omega = it.need("rpm")*M_PI/30.0;
        s.twist = it.get("twist", 0.0)*deg;
        s.axis = it.vec("axis", s.axis);
        s.forward = it.vec("forward", s.forward);
        s.mass = it.get("mass", s.mass);
        s.a = it.get("lift_slope", s.a);
        s.cd0 = it.get("cd0", s.cd0);
        s.B = it.get("tip_loss", s.B);
        s.hub_k = it.get("hub_k", 0.0);
        s.fe = it.get("fe", 0.0);
        s.rho = rho_air;
        if(it.has("flap_hinge") || it.has("flap_inertia"))
        {
            s.flap_e = it.need("flap_hinge");
            s.flap_I = it.need("flap_inertia");
            if(!(s.flap_I > 0.0)) it.fail("flap_inertia must be positive");
            s.flap_S = it.get("flap_moment", -1.0);
            s.flap_m = it.get("blade_mass", -1.0);
            s.flap_k = it.get("flap_spring", 0.0);
            if(it.has("hub_k")) it.fail("hub_k comes from the flap hinges, leave it out");
        }
        const int i = it.find("deck");
        if(i >= 0)
        {
            s.deck = true;
            s.deck_body = body_named(m, it, it.word(i+1));
            s.deck_p = it.vec(i+2);
            s.deck_n = it.vec("normal", s.deck_n);
            s.deck_along = it.vec("along", s.deck_along);
            const int j = it.find("size");
            if(j < 0) it.fail("deck needs size <length> <width>");
            s.deck_L = it.num(j+1);
            s.deck_W = it.num(j+2);
        }
        if(it.has("wake"))
        {
            s.wake = load_named<air_wake>(m, it.word("wake"));
            if(!s.wake) it.fail("no air_wake '" + it.word("wake") + "' before this line");
        }
        m.add_load(std::make_unique<heli_rotor>(m, s, wind, it.word(1)));
    }

    void add_wake(model &m, const input_item &it, const std::string &dir)
    {
        auto w = std::make_unique<air_wake>(it.word(1));
        std::string file = it.word("file"), msg;
        if(!file.empty() && file[0] != '/') file = dir + "/" + file;
        if(!w->read(file, msg)) it.fail(msg);
        const double U = it.need("U"), taper = it.get("taper", 2.0);
        if(!(U >= 0.0)) it.fail("U must not be negative");
        w->place(m, body_named(m, it, it.word("body")), it.need_vec("at"), it.vec("along", Vec3::UnitX()), it.vec("up", Vec3::UnitZ()),
                 U, it.get("start", 0.0), taper);
        m.add_load(std::move(w));
    }

    void add_oleo(model &m, const input_item &it)
    {
        const int ia = it.find("a"), ib = ia < 0 ? -1 : it.find("b", ia + 5);
        if(ia < 0 || ib < 0) it.fail("'a <body> <x y z>' and 'b <body> <x y z>' are required");
        oleo_settings o;
        o.F0 = it.need("F0");
        o.H = it.need("gas");
        o.stroke = it.need("stroke");
        o.C = it.need("C");
        o.C_rebound = it.get("C_rebound", -1.0);
        o.n = it.get("n", o.n);
        o.Fc = it.get("friction", 0.0);
        o.k_stop = it.get("k_stop", -1.0);
        o.L0 = it.get("L0", -1.0);
        m.add_load(std::make_unique<oleo>(m, body_named(m, it, it.word(ia+1)), it.vec(ia+2), body_named(m, it, it.word(ib+1)), it.vec(ib+2),
                                          o, it.word(1)));
    }

    void add_pilot(model &m, const input_item &it)
    {
        static const std::set<std::string> keys = {"rotor", "foot", "spot", "hover", "sink", "approach", "go", "quiet", "flat_pitch", "dump",
                                                   "w_z", "w_h"};
        heli_rotor *r = load_named<heli_rotor>(m, it.word("rotor"));
        if(!r) it.fail("no heli_rotor '" + it.word("rotor") + "' before this line");
        std::vector<const contact_load*> w;
        const int iw = it.find("wheels");
        if(iw < 0) it.fail("'wheels' is required");
        for(int i=iw+1; i<(int)it.t.size() && !keys.count(it.t[i]); ++i)
        {
            w.push_back(load_named<contact_load>(m, it.word(i)));
            if(!w.back()) it.fail("no contact '" + it.t[i] + "' before this line");
        }
        deck_pilot_settings p;
        p.foot = it.need_vec("foot");
        p.spot = it.need_vec("spot");
        p.hover = it.get("hover", p.hover);
        p.sink = it.get("sink", p.sink);
        p.go = it.get("go", p.go);
        if(const int i = it.find("approach"); i >= 0) {p.t0 = it.num(i+1); p.T = it.num(i+2);}
        if(const int i = it.find("quiet"); i >= 0)
        {
            p.roll = it.num(i+1)*deg;
            p.pitch = it.num(i+2)*deg;
            p.speed = it.num(i+3);
            p.quiet = it.num(i+4);
        }
        p.flat = it.get("flat_pitch", 0.0)*deg;
        p.dump = it.get("dump", p.dump);
        p.level = it.get("level", 0.0) != 0.0;
        p.w_z = it.get("w_z", p.w_z);
        p.w_h = it.get("w_h", p.w_h);
        m.add_load(std::make_unique<deck_pilot>(m, *r, w, p, it.word(1)));
    }
}

void build_heli(model &m, const input_item &it, std::shared_ptr<const wind_inflow> wind, double rho_air, const std::string &dir)
{
    auto run = [&](auto f)
    {
        try {f();}
        catch(const std::exception &e)
        {
            const std::string w = e.what();
            if(w.rfind("CORAL input", 0) == 0) throw;       // it.fail: the line is in it
            it.fail(w);
        }
    };
    const std::string &k = it.t[0];
    if(k=="heli_rotor") run([&] {add_rotor(m, it, wind, rho_air);});
    else if(k=="oleo") run([&] {add_oleo(m, it);});
    else if(k=="deck_pilot") run([&] {add_pilot(m, it);});
    else if(k=="air_wake") run([&] {add_wake(m, it, dir);});
}

}
