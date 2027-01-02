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

#include"coral/io/coral_input_prop.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_parallel.h"
#include"coral/core/coral_rotation.h"
#include"coral/core/coral_state.h"
#include"coral/hydro/coral_hull_waves.h"
#include"coral/hydro/coral_waves.h"
#include"coral/io/coral_hull_pressure.h"
#include"coral/io/coral_hull_propeller.h"
#include"coral/io/coral_self_propulsion.h"
#include"coral/io/coral_slipstream.h"
#include"coral/prop/coral_prop_cavity.h"
#include"coral/prop/coral_prop_flow.h"
#include"coral/prop/coral_prop_inflow.h"
#include"coral/prop/coral_prop_load.h"
#include<algorithm>
#include<cmath>
#include<cstdio>
#include<fstream>

namespace coral
{

const std::set<std::string> &prop_keywords()
{
    static const std::set<std::string> k = {"propeller", "propeller_open_water", "acoustics", "acoustic_observer", "acoustic_arc", "acoustic_hull", "acoustic_permeable", "acoustic_broadband", "slipstream", "hull_propeller", "self_propulsion", "hull_pressure"};
    return k;
}

namespace
{
    std::string in_folder(const std::string &f, const std::string &dir) {return f.empty() || f[0]=='/' || dir.empty() ? f : dir + "/" + f;}

    int body_named(const model &m, const input_item &it, const std::string &name)
    {
        if(name=="ground") return -1;
        const int b = m.find_body(name);
        if(b < 0) it.fail("unknown body '" + name + "'");
        return b;
    }

    // of a line before this one
    prop_load &propeller_named(const model &m, const input_item &it, const std::string &name)
    {
        for(const auto &l : m.load_list)
            if(auto *q = dynamic_cast<prop_load*>(l.get()); q && q->name() == name) return *q;
        it.fail("no propeller '" + name + "' before this line");
    }

    prop_geometry geometry(const input_item &it, const std::string &dir)
    {
        prop_geometry g;
        std::string msg;
        if(!g.read(in_folder(it.word("file"), dir), msg)) it.fail(msg);
        return g;
    }

    prop_settings settings(const input_item &it, double rho)
    {
        prop_settings s;
        s.rho = rho;
        s.nu = it.get("nu", 1.19e-6);
        if(const int i = it.find("panels"); i >= 0) {s.nc = (int)it.num(i + 1); s.ns = (int)it.num(i + 2); s.nh = (int)it.num(i + 3);}
        s.kutta_edge = it.has("kutta_edge");
        if(it.has("performance"))
        {
            s.contract = s.layers = true;
            s.edge = 1.1556;
            s.trip = it.get("trip", s.trip);
            s.roughness = it.get("roughness", s.roughness);
            s.lift = it.has("lift_loss");
            if(s.lift && s.trip < 0.0) it.fail("lift_loss: with trip (the sections were checked with turbulent layers only)");
            if(!(s.nu > 0.0) || s.trip >= 0.97 || s.roughness < 0.0) it.fail("performance: nu > 0, trip < 0.97, roughness >= 0");
        }
        else if(it.has("trip") || it.has("roughness") || it.has("lift_loss")) it.fail("trip, roughness and lift_loss: with performance");
        return s;
    }

    // the ship's own waves of a table of the seakeeping solver (hydro/coral_hull_waves.h) at the propeller: her motion about where she is at the start, in the axes of the table
    // (x ahead along the shaft, z up, its place at the hub)
    class ship_waves : public prop_load_settings::sea_settings::own_waves
    {
    public:
        ship_waves(const hull_wave_table &t, const rigid_body &b, const Vec3 &hub, const Vec3 &ahead, const Vec3 &stream, std::shared_ptr<const wave_field> waves)
            : h_(t, std::move(waves), std::atan2(ahead(1), ahead(0))), stream_(stream), R0_(b.R)
        {
            A_.col(0) = Vec3(ahead(0), ahead(1), 0.0).normalized();
            A_.col(2) = Vec3::UnitZ();
            A_.col(1) = A_.col(2).cross(A_.col(0));
            hub_ = b.to_body(hub);
            ref0_ = hub + A_*(t.ref - t.centre);
            ref_ = b.to_body(ref0_);
        }
        void move(double t, const Vec3 &x, const Mat3 &R, const Vec3 &v, const Vec3 &w) override
        {
            Eigen::Matrix<double,6,1> xi, rate;
            xi << A_.transpose()*(x + R*ref_ - ref0_), A_.transpose()*log_so3(R*R0_.transpose());
            rate << A_.transpose()*(v + R*w.cross(ref_)), A_.transpose()*(R*w);
            x_ = x + R*hub_;
            R_ = R*R0_.transpose()*A_;
            h_.move(t, xi, rate, x_ - stream_*t);
        }
        void at(const Vec3 &x, Vec3 &u, double &p) const override
        {
            h_.at(R_.transpose()*(x - x_), u, p);
            u = A_*u;
        }
        void save(std::vector<double> &v) const override {state_out o{v}; o.m(x_); o.m(R_); h_.save(v);}
        bool load(const std::vector<double> &v, size_t &k) override
        {
            state_in o{v, k};
            o.m(x_); o.m(R_);
            k = o.k;
            return o.ok && h_.load(v, k);
        }
        const hull_waves &field() const {return h_;}
    private:
        hull_waves h_;
        Vec3 stream_, hub_, ref_, ref0_, x_ = Vec3::Zero();     // in the body's axes: the hub, the reference point; the latter at the start, the hub now
        Mat3 R0_, A_, R_ = Mat3::Identity();
    };

    // the waves at the propeller, with what the hull leaves of them
    prop_load_settings::sea_settings sea_of(const input_item &it, const Vec3 &downstream, const std::shared_ptr<const wave_field> &waves)
    {
        prop_load_settings::sea_settings s;
        s.immersion = it.get("immersion", s.immersion);
        if(!(s.immersion >= 1.0)) it.fail("immersion: of the centre over the radius, 1 or more: the tip stays in the water");
        const double L = it.get("hull_length", 0.0), a = it.get("wave_factor", 1.0);
        if(it.has("hull_length") && (it.has("wave_factor") || !(L > 0.0))) it.fail("hull_length <L>, above 0, or wave_factor <a>");
        if(!(a >= 0.0)) it.fail("wave_factor: 0 or more");
        if(!waves) return s;
        auto w = std::make_shared<wave_field>(*waves);
        const Vec3 d = downstream.normalized();
        if(L > 0.0) w->scale([&](const wave_component &c) {return std::min(1.0, 0.5 + 0.2*2.0*M_PI/(c.k*L*std::max(1e-9, std::fabs(d(0)*std::cos(c.beta) + d(1)*std::sin(c.beta)))));});
        else w->scale([a](const wave_component&) {return a;});
        s.waves = [w](const Vec3 &x, double t, Vec3 &u, double &p) {Vec3 du; w->kinematics(x, t, u, du, p);};
        s.surface = [waves](double x, double y, double t) {return waves->elevation(x, y, t);};
        return s;
    }

    std::shared_ptr<ship_waves> own_of(const model &m, const input_item &it, const prop_load_settings &s, double R, const std::string &dir, const std::shared_ptr<const wave_field> &waves)
    {
        if(it.has("hull_length") || it.has("wave_factor")) it.fail("hull_waves has what the hull leaves of the waves in it: without hull_length and wave_factor");
        hull_wave_table t;
        const std::string file = in_folder(it.word("hull_waves"), dir);
        try {t = hull_wave_table::read(file);}
        catch(const std::exception &e) {it.fail(e.what());}
        const Vec3 d = s.downstream.normalized(), stream = s.speed*d;
        char l[400];
        auto fail = [&](const char *f, double a, double b) {std::snprintf(l, sizeof(l), f, a, b); it.fail("hull_waves " + it.word("hull_waves") + l);};
        if(!(std::fabs(s.speed*std::hypot(d(0), d(1)) - t.speed) <= 0.02*std::max(t.speed, 1e-9))) fail(": made for a ship at %.4g m/s, 'speed' gives %.4g m/s: the ship stays where she is, the water moves", t.speed, s.speed);
        if(!(std::fabs(s.hub(2) - t.centre(2)) <= 0.25*R)) fail(": made for a propeller %.4g m below the surface, the hub is at %.4g m", -t.centre(2), -s.hub(2));
        if(!(t.radius > 0.8*R && t.radius < 2.0*R)) fail(": for a radius of %.4g m, that of the propeller is %.4g m: 0.8 to 2 times", t.radius, R);
        if(waves && ((waves->depth() > 0.0) != (t.depth > 0.0) || std::fabs(waves->depth() - t.depth) > 0.02*std::fabs(t.depth)) && (waves->depth() > 0.0 || t.depth > 0.0))
            fail(": made for the depth %.4g m, the waves have %.4g m (-1: deep)", t.depth, waves->depth());
        std::shared_ptr<ship_waves> w;
        try {w = std::make_shared<ship_waves>(t, m.body(s.body), s.hub, -d, stream, waves);}
        catch(const std::exception &e) {it.fail(e.what());}
        const hull_waves &f = w->field();
        std::printf("propeller %s: waves of the hull from %s: encounter frequencies %.4g to %.4g rad/s; left out by the polynomials around it %.1f %%, by the memory of %.3g s %.1f %%%s\n", it.word(1).c_str(),
                    it.word("hull_waves").c_str(), t.w.front(), t.w.back(), 100.0*f.field_error(), f.memory(), 100.0*f.memory_error(),
                    f.beyond() > 0.01 ? (", " + std::to_string((int)std::lround(100.0*f.beyond())) + " % of the energy of the waves is beyond these frequencies").c_str() : "");
        return w;
    }

    void add_propeller(model &m, const input_item &it, double rho, const std::string &dir, bool check_only, const std::shared_ptr<const wave_field> &waves)
    {
        const std::string name = it.word(1);
        for(const auto &l : m.load_list) if(dynamic_cast<const prop_load*>(l.get()) && l->name() == name) it.fail("the name '" + name + "' is used twice");
        prop_load_settings s;
        s.body = body_named(m, it, it.word("body"));
        s.hub = it.need_vec("hub");
        s.downstream = it.vec("downstream", s.downstream);
        s.n = it.need("rps");
        s.speed = it.get("speed", 0.0);
        s.thrust_deduction = it.get("thrust_deduction", 0.0);
        s.flow = settings(it, rho);
        s.flow.steps = (int)it.get("steps", s.flow.steps);
        if(const int i = it.find("wake_length"); i >= 0) {s.flow.revs = it.num(i + 1); s.flow.far = it.num(i + 2);}
        if(it.has("wake_field"))
        {
            auto w = std::make_shared<prop_inflow>();
            std::string msg;
            if(!w->read(in_folder(it.word("wake_field"), dir), msg)) it.fail(msg);
            const double L = it.get("wake_continuity", 2.0);
            if(L < 0.0) it.fail("wake_continuity: a length over the radius, or 0");
            w->free_of_divergence(L > 0.0, L > 0.0 ? L : 1.0);
            s.wake = w;
        }
        if(it.has("cavity"))
        {
            auto c = std::make_shared<prop_cavity>();
            std::string msg;
            if(!c->read(in_folder(it.word("cavity"), dir), msg)) it.fail(msg);
            s.flow.cavity = c;
        }
        if(it.has("cavitation"))
        {
            if(s.flow.cavity) it.fail("cavity <file> or cavitation <Pa>, not both");
            if(s.flow.kutta_edge) it.fail("kutta_edge: not with cavitation <Pa> (that solution has its own condition at the trailing edge)");
            prop_settings::vapour_settings c;
            c.pressure = it.need("cavitation");
            if(!(c.pressure > 0.0)) it.fail("cavitation: the static pressure minus that of vapour must be positive");
            c.smooth = it.has("smooth");
            if(c.smooth && !(s.flow.nu > 0.0)) it.fail("smooth: the layer on the blade needs a viscosity, nu > 0");
            s.flow.vapour = c;
        }
        else if(it.has("smooth")) it.fail("smooth belongs to cavitation <Pa>");
        if(const int i = it.find("turbulence"); i >= 0)
        {
            prop_load_settings::turbulence_settings u;
            u.w = it.num(i + 1);
            u.length = it.num(i + 2);
            // propellers side by side do not meet the same eddies
            u.seed = 1;
            for(const auto &l : m.load_list) if(dynamic_cast<const prop_load*>(l.get())) ++u.seed;
            u.seed = (int)it.get("turbulence_seed", u.seed);
            u.waves = (int)it.get("turbulence_waves", u.waves);
            if(!(u.w >= 0.0) || !(u.length > 0.0)) it.fail("turbulence: velocity >= 0, length > 0");
            if(u.waves < 100) it.fail("turbulence_waves: 100 or more");
            s.turbulence = u;
        }
        if(it.has("in_waves"))
        {
            s.sea = sea_of(it, s.downstream, waves);
            // while the input is only looked through a line before this one may not have written the file yet
            if(const std::string f = it.has("hull_waves") ? in_folder(it.word("hull_waves"), dir) : ""; !f.empty() && !(check_only && !std::ifstream(f))) s.sea->own = own_of(m, it, s, geometry(it, dir).tip_radius(), dir, waves);
            s.flow.follow = it.get("follow", 0.2);
            if(!(s.flow.follow >= 0.0 && s.flow.follow < 0.5)) it.fail("follow: between 0 and 0.5");
        }
        else for(const char *w : {"hull_length", "wave_factor", "hull_waves", "immersion", "follow"}) if(it.has(w)) it.fail(std::string(w) + " belongs to in_waves");
        const prop_geometry g = geometry(it, dir);
        it.finish();
        if(check_only) return;
        m.add_load(std::make_unique<prop_load>(m, g, s, name));
    }

    void add_slipstream(model &m, const input_item &it, double rho, bool check_only)
    {
        const std::string foil = it.word(1), prop = it.word(2);
        slipstream_settings s;
        s.thickness = it.get("thickness", 0.0);
        s.core = it.get("core", s.core);
        s.contraction = !it.has("no_contraction");
        s.width = !it.has("no_width");
        s.one_way = it.has("one_way");
        const bool hull = it.has("behind_hull");
        s.answer = !it.has("no_answer");
        if(it.has("blade_rate"))
        {
            s.rate = 32;
            // the number of points may follow
            const int i = it.find("blade_rate") + 1;
            char *end = nullptr;
            if(i < (int)it.t.size() && (std::strtod(it.t[i].c_str(), &end), end != it.t[i].c_str())) s.rate = (int)it.num(i);
            if(s.rate < 8) it.fail("blade_rate: 8 points along the chord or more");
        }
        if(!s.answer && !hull) it.fail("no_answer belongs to behind_hull");
        it.finish();
        if(check_only) return;                          // no propellers then
        prop_load &p = propeller_named(m, it, prop);
        for(const auto &l : m.load_list)
            if(const auto *q = dynamic_cast<const slipstream*>(l.get()); q && q->name() == "slipstream " + foil) it.fail("the foil '" + foil + "' is in a slipstream already");
        const hull_propeller *h = nullptr;
        for(const auto &l : m.load_list) if(const auto *q = dynamic_cast<const hull_propeller*>(l.get()); q && &q->prop() == &p) h = q;
        if(hull && !h) it.fail("behind_hull: a line 'hull_propeller " + prop + " ...' is needed before it");
        for(const auto &l : m.load_list)
            if(auto *q = dynamic_cast<lifting_system*>(l.get()); q && q->name() == "foils")
                for(int i = 0; i < q->size(); ++i)
                    if(q->surface(i).name == foil) {m.add_load(std::make_unique<slipstream>(*q, i, p, rho, s, hull ? h : nullptr)); return;}
        it.fail("no foil '" + foil + "' before this line");
    }

    void add_hull(model &m, const input_item &it, double rho, const std::string &dir, bool check_only)
    {
        const std::string prop = it.word(1), file = in_folder(it.word("hull"), dir);
        hull_propeller_settings s;
        s.core = it.get("core", s.core);
        s.looks = (int)it.get("looks", s.looks);
        s.interaction = !it.has("no_interaction");
        s.contraction = !it.has("no_contraction");
        if(it.has("save_wake")) s.save_wake = in_folder(it.word("save_wake"), dir);
        if(it.has("save_effective")) s.save_effective = in_folder(it.word("save_effective"), dir);
        const double scale = it.get("scale", 1.0);
        const Vec3 at = it.vec("at", Vec3::Zero());
        if(!(scale > 0.0)) it.fail("scale > 0");
        it.finish();
        if(check_only) return;                          // no propellers then
        prop_load &p = propeller_named(m, it, prop);
        for(const auto &l : m.load_list) if(l->name() == "hull_propeller " + prop) it.fail("the propeller '" + prop + "' has a hull already");
        panel_mesh hull;
        hull.append(panel_mesh::read(file), 0, scale, 0.0, at);
        m.add_load(std::make_unique<hull_propeller>(hull_potential(hull), p, rho, s));
    }

    void find_revolutions(model &m, const input_item &it, const std::string &dir, bool check_only, bool sound, std::ostream &out)
    {
        const std::string prop = it.word(1), save = it.has("save") ? it.word("save") : prop + "_self_propulsion.dat";
        self_propulsion_settings s;
        s.resistance = it.get("resistance", 0.0);
        s.tow = it.get("tow", 0.0);
        s.thrust = it.get("thrust", 0.0);
        s.deduction = it.get("thrust_deduction", -1.0);
        s.turns = (int)it.get("turns", s.turns);
        s.tolerance = it.get("tolerance", s.tolerance);
        s.most = (int)it.get("runs", s.most);
        const int at_once = (int)it.get("threads", 1.0);
        if(it.has("resistance") == it.has("thrust")) it.fail("'resistance <N>' or 'thrust <N>'");
        if(it.has("thrust") && (it.has("tow") || it.has("thrust_deduction"))) it.fail("tow and thrust_deduction belong to resistance");
        if(it.has("thrust_deduction") && !(s.deduction >= 0.0)) it.fail("thrust_deduction between 0 and 1");
        it.finish();
        if(sound) it.fail("the revolutions change: before the line 'acoustics'");
        if(check_only) return;                          // no propellers then
        prop_load &p = propeller_named(m, it, prop);
        const hull_propeller *h = nullptr;
        for(const auto &l : m.load_list)
        {
            if(const auto *q = dynamic_cast<const hull_propeller*>(l.get()); q && &q->prop() == &p) h = q;
            if(dynamic_cast<const slipstream*>(l.get())) it.fail("a rudder is not in the search: before the line 'slipstream'");
        }
        if(p.settings().sea && p.settings().sea->waves) it.fail("the propeller is in waves: self_propulsion is for calm water");
        // the threads of the line 'time' come after the input has been read
        struct for_a_while {int n = threads(); ~for_a_while() {set_threads(n);}} before;
        if(at_once > 1) set_threads(at_once);
        const self_propulsion_result r = self_propulsion(m, p, h, s);
        write_self_propulsion(in_folder(save, dir), prop, r, s);
        const double n = r.runs.back().n;
        p.set_rate(n);
        char l[300];
        std::snprintf(l, sizeof(l), "CORAL: self_propulsion %s: %.4f 1/s after %d runs, KT %.4f KQ %.5f, t %.3f, w %.3f, efficiency %.3f, power %.4g W, %s", prop.c_str(), n, (int)r.runs.size(), r.KT, r.KQ,
                      r.runs.back().t, r.w, r.open*r.rotative*r.hull, r.power, save.c_str());
        out << l << std::endl;
    }

    void add_pressure(model &m, const input_item &it, double rho, const std::string &dir, bool check_only)
    {
        const std::string prop = it.word(1), file = in_folder(it.word("hull"), dir);
        hull_pressure_settings s;
        s.turns = (int)it.get("turns", s.turns);
        s.harmonics = (int)it.get("harmonics", s.harmonics);
        s.reach = it.get("reach", s.reach);
        s.deep = it.has("deep");
        s.file = in_folder(it.has("save") ? it.word("save") : prop + "_hull_pressure", dir);
        const double scale = it.get("scale", 1.0);
        const Vec3 at = it.vec("at", Vec3::Zero());
        if(!(scale > 0.0)) it.fail("scale > 0");
        it.finish();
        if(check_only) return;                          // no propellers then
        prop_load &p = propeller_named(m, it, prop);
        panel_mesh hull;
        hull.append(panel_mesh::read(file), 0, scale, 0.0, at);
        m.add_load(std::make_unique<hull_pressure>(hull, p, rho, s));
    }

    // revolutions at which the propeller has the thrust T [N] at the speed V [m/s]
    double rate_for_thrust(propeller &p, double T, double V)
    {
        const prop_geometry &g = p.geometry();
        auto miss = [&](double n) {p.steady(V, n); return p.KT()*p.settings().rho*n*n*std::pow(g.D, 4)/T - 1.0;};
        double n0 = V/(0.9*g.section(0.35*g.D).pitch), f0 = miss(n0), n1 = n0*(f0 < 0.0 ? 1.15 : 0.95), f1 = miss(n1);
        for(int i = 0; i < 30; ++i)
        {
            if(std::fabs(f1) < 1.0e-5) return n1;
            // the thrust grows with the revolutions; no step beyond a quarter of them
            const double slope = (f1 - f0)/(n1 - n0), d = slope > 0.0 ? -f1/slope : f1 < 0.0 ? n1 : -n1, n = n1 + std::clamp(d, -0.25*n1, 0.25*n1);
            n0 = n1;
            f0 = f1;
            n1 = n;
            f1 = miss(n1);
        }
        throw std::runtime_error("no revolutions for this thrust");
    }

    void open_water(const input_item &it, double rho, const std::string &dir, bool check_only, std::ostream &out)
    {
        const std::string name = it.word(1), save = it.has("save") ? it.word("save") : name + "_open_water.dat";
        const prop_geometry g = geometry(it, dir);
        const prop_settings s = settings(it, rho);
        const bool wanted = it.has("thrust"), full = it.has("performance");
        const double T = wanted ? it.need("thrust") : 0.0, V = wanted ? it.need("speed") : 0.0;
        double n = wanted ? 0.0 : it.need("rps"), a = 0.0, b = 0.0;
        int k = 1;
        if(!wanted)
        {
            const int i = it.find("J");
            if(i < 0) it.fail("'J <from> <to> <number>' is required");
            a = it.num(i + 1);
            b = it.num(i + 2);
            k = (int)it.num(i + 3);
            if(!(a > 0.05) || k < 1 || (k > 1 && !(b > a))) it.fail("J: 0.05 < from < to, number >= 1");
        }
        else if(!(T > 0.0) || !(V > 0.0)) it.fail("thrust and speed > 0");
        it.finish();
        if(check_only) return;
        propeller p(g, s);
        if(wanted)
        {
            n = rate_for_thrust(p, T, V);
            a = V/(n*g.D);
        }
        FILE *f = std::fopen(in_folder(save, dir).c_str(), "w");
        if(!f) it.fail("cannot write " + save);
        std::fprintf(f, "# REEF3D::CORAL propeller_open_water %s: %s, D %g m, %g rps, rho %g, nu %g, panels %d %d %d%s%s\n# J KT KQ eta KT_pot KQ_pot (without friction)%s\n",
                     name.c_str(), g.name.c_str(), g.D, n, s.rho, s.nu, s.nc, s.ns, s.nh, s.kutta_edge ? ", kutta_edge" : "", s.lift ? ", performance, lift_loss" : full ? ", performance" : "", full || wanted ? " thrust [N] torque [N m] power [W]" : "");
        try
        {
            for(int q = 0; q < k; ++q)
            {
                const double J = k > 1 ? a + (b - a)*q/(k - 1.0) : a;
                p.steady(J*n*g.D, n);
                std::fprintf(f, "%.4f %.5f %.6f %.4f %.5f %.6f", J, p.KT(), p.KQ(), J/(2.0*M_PI)*p.KT()/p.KQ(), p.KT_potential(), p.KQ_potential());
                const double w = s.rho*n*n*std::pow(g.D, 4), Q = p.KQ()*w*g.D;
                if(full || wanted) std::fprintf(f, " %.6g %.6g %.6g", p.KT()*w, Q, 2.0*M_PI*n*Q);
                std::fprintf(f, "\n");
            }
        }
        catch(...) {std::fclose(f); throw;}
        std::fclose(f);
        out << "CORAL: propeller_open_water " << name << ": ";
        if(wanted)
        {
            const double Q = p.KQ()*s.rho*n*n*std::pow(g.D, 5);
            char l[200];
            std::snprintf(l, sizeof(l), "%.5g 1/s, J %.4f, power %.5g W, efficiency %.4f, ", n, a, 2.0*M_PI*n*Q, T*V/(2.0*M_PI*n*Q));
            out << l;
        }
        else out << k << " points, ";
        out << save << std::endl;
    }
}

void build_prop(model &m, std::shared_ptr<sound_output> &sound, const input_item &it, double rho, const std::string &dir, bool check_only, std::ostream &out, std::shared_ptr<const wave_field> waves)
{
    try
    {
        const std::string &k = it.t[0];
        if(k=="propeller") add_propeller(m, it, rho, dir, check_only, waves);
        else if(k=="propeller_open_water") open_water(it, rho, dir, check_only, out);
        else if(k=="acoustics")
        {
            if(sound) it.fail("one line 'acoustics', before the observers");
            sound_settings s;
            s.rho = rho;
            s.c0 = it.get("c0", s.c0);
            s.pref = it.get("pref", s.pref);
            s.surface = it.has("surface");
            s.from = it.get("from", s.from);
            s.every = it.get("every", s.every);
            s.sampling = it.get("sampling", s.sampling);
            if(!(s.c0 > 0.0) || !(s.pref > 0.0) || s.every < 0.0) it.fail("c0 and pref > 0, every >= 0");
            if(it.has("sampling") && !(s.sampling > 0.0)) it.fail("sampling: a frequency > 0");
            s.encounter = it.get("sidebands", 0.0);
            s.orders = (int)it.get("orders", s.orders);
            s.level_time = it.has("level_time");
            if(it.has("sidebands") && !(s.encounter > 0.0)) it.fail("sidebands: the encounter period in s, > 0");
            if(s.orders < 1 || (it.has("orders") && !it.has("sidebands"))) it.fail("orders: 1 or more, with sidebands");
            sound = std::make_shared<sound_output>(s);
        }
        else if(k=="acoustic_permeable")
        {
            if(!sound) it.fail("a line 'acoustics' is needed before it");
            const std::string of = it.word("propeller");
            prop_permeable_settings s;
            s.radius = it.get("radius", s.radius);
            s.from = it.get("from", s.from);
            s.to = it.get("to", s.to);
            s.caps = (int)it.get("caps", s.caps);
            s.spacing = it.get("spacing", s.spacing);
            s.core = it.get("core", s.core);
            s.points = (int)it.get("points", s.points);
            it.finish();
            if(check_only) return;                      // no propellers then
            sound->add_permeable(it.word(1), propeller_named(m, it, of), s);
        }
        else if(k=="acoustic_hull")
        {
            if(!sound) it.fail("a line 'acoustics' is needed before it");
            const std::string file = in_folder(it.word(1), dir);
            const double scale = it.get("scale", 1.0);
            const Vec3 at = it.vec("at", Vec3::Zero());
            Vec3 v = Vec3::Zero();
            if(it.has("moving")) v = m.body(body_named(m, it, it.word("moving"))).v;
            if(!(scale > 0.0)) it.fail("scale > 0");
            it.finish();
            if(check_only) return;
            panel_mesh hull;
            hull.append(panel_mesh::read(file), 0, scale, 0.0, at);
            std::vector<std::vector<Vec3>> q;
            for(const panel &p : hull.p)
            {
                // a lid of the mesh, for the motions in waves, is not the hull
                bool lid = sound->settings().surface;
                for(int i = 0; i < p.nv; ++i) lid = lid && std::fabs(p.v[i].z()) < 1e-6*p.size;
                if(!lid) q.emplace_back(p.v, p.v + p.nv);
            }
            sound->set_hull(std::make_shared<scatter_body>(q, sound->settings().surface), v);
        }
        else if(k=="slipstream") add_slipstream(m, it, rho, check_only);
        else if(k=="hull_propeller") add_hull(m, it, rho, dir, check_only);
        else if(k=="self_propulsion") find_revolutions(m, it, dir, check_only, (bool)sound, out);
        else if(k=="hull_pressure") add_pressure(m, it, rho, dir, check_only);
        else if(k=="acoustic_broadband")
        {
            if(!sound) it.fail("a line 'acoustics' is needed before it");
            const std::string of = it.word(1);
            const int i = it.find("turbulence");
            if((i >= 0) + it.has("cavitation") + it.has("trailing_edge") + it.has("tip_vortex") > 1) it.fail("one mechanism per line: turbulence, trailing_edge, cavitation or tip_vortex");
            if(it.has("tip_vortex"))
            {
                const double given = it.get("pressure", 0.0), inception = it.get("inception", 0.0), to = it.get("to", 20000.0);
                if(it.has("pressure") && !(given > 0.0)) it.fail("pressure: static pressure at the shaft minus that of vapour [Pa], > 0");
                if(it.has("inception") && !(inception > 0.0)) it.fail("inception: a cavitation number > 0");
                it.finish();
                if(check_only) return;                  // no propellers then
                prop_load &p = propeller_named(m, it, of);
                const prop_geometry &g = p.flow().geometry();
                const prop_settings &s = p.settings().flow;
                if(s.vapour && it.has("pressure")) it.fail("pressure: the propeller has it already, 'cavitation' on its line");
                if(!s.vapour && !it.has("pressure")) it.fail("'pressure <Pa>' is required, static pressure at the shaft minus that of vapour, or 'cavitation <Pa>' on the line of the propeller");
                sound->add_broadband(p, std::make_shared<vortex_noise>(g.blades, g.D, p.settings().n, rho, s.nu, s.vapour ? s.vapour->pressure : given, inception), to);
                return;
            }
            if(it.has("trailing_edge"))
            {
                const double trip = it.get("trip", -1.0), to = it.get("to", 20000.0);
                if(it.has("trip") && !(trip >= 0.0 && trip < 0.9)) it.fail("trip: part of the chord, 0 to 0.9");
                it.finish();
                if(check_only) return;                  // no propellers then
                sound->add_broadband(propeller_named(m, it, of), std::make_shared<trailing_noise>(trip), to);
                return;
            }
            if(it.has("cavitation"))
            {
                const cavitation_noise::formula kind = it.has("thruster") ? cavitation_noise::thruster : cavitation_noise::propeller;
                const double from = it.get("from", 0.0), to = it.get("to", 20000.0);
                if(it.has("from") && !(from > 0.0)) it.fail("from: a frequency > 0");
                it.finish();
                if(check_only) return;                  // no propellers then
                prop_load &p = propeller_named(m, it, of);
                const prop_geometry &g = p.flow().geometry();
                auto x = std::make_shared<cavitation_noise>(g.blades, g.D, p.settings().n, kind, from);
                if(!(to > x->from())) it.fail("to: a frequency above the lowest one of the formula, " + std::to_string(x->from()) + " Hz");
                sound->add_broadband(p, x, to);
                return;
            }
            if(i < 0) it.fail("'turbulence <w> <length>', 'turbulence file <name>', 'trailing_edge', 'cavitation' or 'tip_vortex' is required");
            auto x = std::make_shared<turbulence_noise>();
            if(it.has("file"))
            {
                std::string msg;
                if(!x->read(in_folder(it.word("file"), dir), msg)) it.fail(msg);
            }
            else
            {
                const double w = it.num(i + 1), length = it.num(i + 2);
                if(!(w >= 0.0) || !(length > 0.0)) it.fail("turbulence: velocity >= 0, length > 0");
                *x = turbulence_noise(w, length);
            }
            const double to = it.get("to", 20000.0);
            it.finish();
            if(check_only) return;                      // no propellers then
            sound->add_broadband(propeller_named(m, it, of), x, to);
        }
        else
        {
            if(!sound) it.fail("a line 'acoustics' is needed before the observers");
            const Vec3 x = it.vec(2);
            Vec3 v = Vec3::Zero();
            if(it.has("moving")) v = m.body(body_named(m, it, it.word("moving"))).v;
            if(k=="acoustic_observer") {sound->add_observer(it.word(1), x, v); return;}
            const std::string plane = it.word("plane");
            if(plane != "xy" && plane != "xz" && plane != "yz") it.fail("plane: xy, xz or yz");
            sound->add_arc(it.word(1), x, it.get("radius", 0.0), plane == "yz" ? Vec3::UnitY() : Vec3::UnitX(), plane == "xy" ? Vec3::UnitY() : Vec3::UnitZ(), (int)it.get("n", 36.0), v);
        }
    }
    catch(const std::exception &e)
    {
        const std::string w = e.what();
        if(w.rfind("CORAL input", 0) == 0) throw;       // it.fail: the line is in it
        it.fail(w);
    }
}

void finish_prop(model &m, std::shared_ptr<sound_output> &sound, std::ostream &out)
{
    if(!sound) return;
    for(const auto &l : m.load_list)
        if(auto *p = dynamic_cast<prop_load*>(l.get())) sound->add_propeller(*p);
    for(const auto &l : m.load_list)
        if(auto *q = dynamic_cast<slipstream*>(l.get()); q && q->has_rate()) q->listener = sound->add_body(q->foil(), q->prop());
    if(!sound->propellers() || !sound->observers())
    {
        out << "CORAL: WARNING acoustics: no " << (sound->propellers() ? "acoustic_observer or acoustic_arc" : "propeller") << ", nothing is written" << std::endl;
        for(const auto &l : m.load_list)
            if(auto *p = dynamic_cast<prop_load*>(l.get())) {p->listener = nullptr; p->clear_permeable();}
            else if(auto *q = dynamic_cast<slipstream*>(l.get())) q->listener = nullptr;
        sound.reset();
    }
}

}
