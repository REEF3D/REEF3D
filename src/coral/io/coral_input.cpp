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

#include"coral/io/coral_input.h"
#include"coral/io/coral_input_item.h"
#include"coral/io/coral_input_farm.h"
#include"coral/io/coral_input_dp.h"
#include"coral/io/coral_input_heli.h"
#include"coral/io/coral_input_prop.h"
#include"coral/io/coral_output.h"
#include"coral/io/coral_input_plan.h"
#include"coral/core/coral_constraint.h"
#include"coral/core/coral_gravity.h"
#include"coral/core/coral_force.h"
#include"coral/core/coral_rotation.h"
#include"coral/structure/coral_spring.h"
#include"coral/structure/coral_contact.h"
#include"coral/structure/coral_winch.h"
#include"coral/structure/coral_mass_transfer.h"
#include"coral/structure/coral_linear6.h"
#include"coral/structure/coral_frame.h"
#include"coral/structure/coral_superelement.h"
#include"coral/solid/coral_breaking_solid.h"
#include"coral/solid/coral_fem_solid.h"
#include"coral/solid/coral_solid_mesh.h"
#include"coral/solid/coral_solid_part.h"
#include"coral/solid/coral_solid_water.h"
#include"coral/structure/coral_modal.h"
#include"coral/soil/coral_soil.h"
#include"coral/hydro/coral_hydro_db.h"
#include"coral/hydro/coral_hydro_load.h"
#include"coral/hydro/coral_lifted_object.h"
#include"coral/hydro/coral_float_point.h"
#include"coral/panel/coral_panel_mesh.h"
#include"coral/panel/coral_panel_solver.h"
#include"coral/panel/coral_panel_resistance.h"
#include"coral/panel/coral_panel_own_waves.h"
#include"coral/panel/coral_panel_rankine.h"
#include"coral/panel/coral_panel_hull_quay.h"
#include"coral/panel/coral_panel_quay.h"
#include"coral/hydro/coral_hull_flow.h"
#include"coral/hydro/coral_passing_ship.h"
#include"coral/structure/coral_fender.h"
#include"coral/structure/coral_hawser.h"
#include"coral/hydro/coral_morison.h"
#include"coral/hydro/coral_strip_hydro.h"
#include"coral/hydro/coral_member_morison.h"
#include"coral/hydro/coral_member_slam.h"
#include"coral/core/coral_points.h"
#include"coral/pto/coral_pto.h"
#include"coral/pto/coral_joint_drive.h"
#include"coral/pto/coral_joint_force.h"
#include"coral/pto/coral_flywheel.h"
#include"coral/pto/coral_pto_wec_control.h"
#include"coral/pto/coral_generator.h"
#include"coral/hydro/coral_radiation.h"
#include"coral/hydro/coral_hydro_db.h"
#include"coral/hydro/coral_fluid_load.h"
#include"coral/hydro/coral_body_drag.h"
#include"coral/hydro/coral_roll_damping.h"
#include"coral/hydro/coral_fk_load.h"
#include"coral/hydro/coral_hull_slam.h"
#include"coral/hydro/coral_hull_strips.h"
#include"coral/hydro/coral_sampled_kinematics.h"
#include"coral/hydro/coral_skirt_loss.h"
#include"coral/hydro/coral_member_fluid_load.h"
#include"coral/mooring/coral_mooring.h"
#include"coral/mooring/coral_seabed.h"
#include"coral/rock/coral_rock_bed.h"
#include"coral/rock/coral_fluid_rocks.h"
#include"coral/wind/coral_wind.h"
#include"coral/wind/coral_wind_grid.h"
#include"coral/wind/coral_wind_probe.h"
#include"coral/aero/coral_wake.h"
#include"coral/aero/coral_wind_drag.h"
#include"coral/aero/coral_sheet_wind.h"
#include"coral/aqua/coral_net.h"
#include"coral/aero/coral_lifting.h"
#include"coral/sail/coral_sail_rig.h"
#include"coral/hydro/coral_hull_calm.h"
#include"coral/aero/coral_hull_wind.h"
#include"coral/structure/coral_beam.h"
#include"coral/structure/coral_beam_modes.h"
#include"coral/structure/coral_shell.h"
#include"coral/structure/coral_shell_mesh.h"
#include"coral/hydro/coral_sheet_fluid.h"
#include"coral/aero/coral_rotor.h"
#include"coral/aero/coral_rotor_tune.h"
#include"coral/control/coral_turbine_controller.h"
#include<cstring>
#include<algorithm>
#include<array>
#include<cmath>
#include<cstdlib>
#include<fstream>
#include<iostream>
#include<functional>
#include<limits>
#include<set>
#include<sstream>
#include<stdexcept>

namespace coral
{

namespace
{
    std::string read_text(const std::string &file)
    {
        std::ifstream in(file);
        if(!in)
            throw std::runtime_error("CORAL input: cannot open " + file);
        std::stringstream ss;
        ss << in.rdbuf();
        return ss.str();
    }
}

namespace
{
    // the water of the foils: a current and the waves
    class water_inflow : public uniform_inflow
    {
    public:
        // carried >= 0: the waves are in the water that moves with U (a ship under way computed at rest: met at the encounter
        // frequency), their velocities times this factor
        water_inflow(const Vec3 &U, std::shared_ptr<const wave_kinematics> w, double carried=-1.0) : uniform_inflow(U), w_(std::move(w)), U_(U), a_(carried) {}
        Vec3 velocity_at(const void *owner, int i, const Vec3 &p, double t, Vec3 &du) const override
        {
            Vec3 u;
            double q;
            if(a_ < 0.0) w_->kinematics_at(owner, i, p, t, u, du, q);
            else
            {
                w_->kinematics(p - U_*t, t, u, du, q);
                du *= a_;
                u *= a_;
            }
            return u + velocity(p, t);
        }
        const void *kinematics_source() const override {return w_.get();}
        double surface_at(const void *owner, int i, const Vec3 &p, double t) const override
        {
            if(a_ < 0.0) return w_->elevation_at(owner, i, p, t);
            return w_->elevation(p(0) - U_(0)*t, p(1) - U_(1)*t, t);
        }

    private:
        std::shared_ptr<const wave_kinematics> w_;
        Vec3 U_;
        double a_;
    };
}

void coral_case::read(const std::string &file)
{
    const std::string text = read_text(file);
    const size_t slash = file.find_last_of('/');
    read_string(text, slash==std::string::npos ? "." : file.substr(0, slash));
}

std::vector<std::pair<int, std::vector<std::string>>> coral_case::split_file(const std::string &file)
{
    return split(read_text(file));
}

std::vector<std::pair<int, std::vector<std::string>>> coral_case::split(const std::string &text)
{
    std::vector<std::pair<int, std::vector<std::string>>> lines;
    std::istringstream in(text);
    std::string raw, acc;
    int ln = 0, start = 0;
    while(std::getline(in, raw))
    {
        ++ln;
        const size_t c = raw.find('#');
        if(c != std::string::npos) raw = raw.substr(0, c);
        while(!raw.empty() && (raw.back()=='\r' || raw.back()==' ' || raw.back()=='\t')) raw.pop_back();
        if(acc.empty()) start = ln;
        bool cont = false;
        if(!raw.empty() && raw.back()=='\\') {raw.pop_back(); cont = true;}
        acc += " " + raw;
        if(cont) continue;
        std::istringstream ws(acc);
        std::vector<std::string> t;
        std::string w;
        while(ws >> w) t.push_back(w);
        if(!t.empty()) lines.push_back({start, t});
        acc.clear();
    }
    return lines;
}

void coral_case::read_string(const std::string &text, const std::string &dir)
{
    parse(split(text), dir);
}

void coral_case::parse(const std::vector<std::pair<int, std::vector<std::string>>> &input, const std::string &dir)
{
    // collars, frame moorings, longlines, ... written out in the general keywords (coral_input_farm.h)
    const input_lines lines = expand_farm(input);
    using item = input_item;
    std::vector<item> items;
    // items whose second word is a name (of a body, joint, load, ...): keys are searched after it
    static const std::set<std::string> named = {"body", "joint", "pto", "drive", "jforce", "flywheel", "spring", "contact", "winch", "lifted", "transfer", "linear6", "force", "drag", "skirt_loss", "roll_damping", "fk", "modal",
        "mooring", "morison", "section", "member", "superelement", "solid", "breaking_solid", "solid_water", "pile", "point_mass", "fluid_body", "fluid_member", "hydro",
        "point", "line_type", "line_contact", "wind_probe", "rotor", "controller", "strip_member", "beam_sensor", "member_sensor", "slam", "resistance", "seakeeping", "hull_slam", "hull_strips",
        "shell", "fluid_sheet", "hawser", "fender", "passing_ship", "hull_flow", "wind_drag", "sheet_wind", "modal_damping"};
    for(const auto &l : lines)
    {
        items.push_back(item{l.first, l.second});
        const std::string w0 = l.second.empty() ? std::string() : l.second[0];
        if(named.count(w0) || w0=="lift_section" || w0=="sail" || w0=="foil" || w0=="hull_calm" || w0=="hull_wind" || farm_named().count(w0) || dp_keywords().count(w0) || heli_keywords().count(w0) || plan_keywords().count(w0) || (prop_keywords().count(w0) && w0 != "acoustics"))
            items.back().first = 2;
    }
    auto path = [&](const std::string &f) {return (f.empty() || f[0]=='/') ? f : dir + "/" + f;};
    auto body_of = [&](const item &it, const std::string &name) -> int
    {
        if(name=="ground") return -1;
        const int b = m.find_body(name);
        if(b < 0) it.fail("unknown body '" + name + "'");
        return b;
    };
    const double deg = M_PI/180.0;
    // a word of the line (after the name) that is neither a number, a known key, nor the word that follows one of worded:
    // a misspelt key would otherwise pass unseen
    auto only_known = [&](const item &it, const std::set<std::string> &worded, const std::set<std::string> &keys)
    {
        for(int i=2; i<(int)it.t.size(); ++i)
        {
            const std::string &w = it.t[i];
            if(worded.count(w)) {++i; continue;}
            if(keys.count(w)) continue;
            bool number = true;
            try {size_t n; std::stod(w, &n); number = n==w.size();} catch(...) {number = false;}
            if(!number) it.fail("unknown word '" + w + "'");
        }
    };

    // pass 1: settings, waves, bodies
    std::vector<std::pair<int, Vec3>> offsets;    // initial displacement of bodies, applied after the set-up
    bool pose_on = false;                         // initial_pose: all bodies moved rigidly after the set-up
    Vec3 pose_d = Vec3::Zero(), pose_p = Vec3::Zero();
    Mat3 pose_R = Mat3::Identity();
    std::vector<std::pair<mooring_system*, double>> settles;
    std::map<std::string, beam_section> sections;
    bool gravity_on = true;
    bool rho_inf_given = false;
    bool tol_given = false;
    int fluid_kin_order = -1;            // fluid_kinematics: order of the time polynomial, -1: not used
    double wdepth = -1.0, wramp = 0.0;
    std::vector<item> wave_items, wind_items;
    const item *wake_item = nullptr;
    for(const item &it : items)
    {
        const std::string &k = it.t[0];
        if(k=="wake")
        {
            if(wake_item) it.fail("wake given twice");
            wake_item = &it;
        }
        else if(k=="wind")
        {
            if(it.t.size() < 2) it.fail("wind type missing");
            wind_items.push_back(it);
        }
        else if(k=="rho_air") rho_air = it.num(1);
        else if(k=="gravity")
        {
            if(it.t.size()>1 && it.is(1, "off")) {gravity_on = false; m.gravity = Vec3::Zero();}
            else m.gravity = it.vec(1);
        }
        else if(k=="rho") rho = it.num(1);
        else if(k=="initial_pose")
        {
            pose_on = true;
            pose_d = it.vec("offset", Vec3::Zero());
            pose_R = matrix_from_euler(it.vec("rpy", Vec3::Zero())*deg);
            pose_p = it.vec("about", Vec3::Zero());
        }
        else if(k=="time")
        {
            run.dt = it.need("dt");
            run.t_end = it.need("end");
            run.t_start = it.get("start", 0.0);
            run.ti.rho_inf = it.get("rho_inf", run.ti.rho_inf);
            rho_inf_given = it.has("rho_inf");
            run.ti.tol = it.get("tol", run.ti.tol);
            tol_given = it.has("tol");
            run.ti.full_newton = it.has("full_newton");
            run.threads = (int)it.get("threads", 0.0);
            if(it.has("then"))
            {
                run.dt_then = it.need("then");
                run.t_then = it.need("from");
                const double q = run.dt_then/run.dt;
                if(!(q >= 1.0) || std::fabs(q - std::round(q)) > 1.0e-6*q) it.fail("then: a multiple of dt");
            }
        }
        else if(k=="output")
        {
            if(it.t.size() > 1 && it.is(1, "vtp"))
                run.vtp_dt = it.num(2);
            else
            {
                run.out_dt = it.get("dt", 0.0);
                if(it.has("file")) run.out_file = it.word("file");
                run.out_model_time = it.has("model_time");
                const int io = it.find("only");
                if(io >= 0)
                {
                    for(int i=io+1; i<(int)it.t.size() && it.t[i]!="dt" && it.t[i]!="file" && it.t[i]!="model_time"; ++i)
                        run.out_only.push_back(it.word(i));
                    if(run.out_only.empty()) it.fail("only needs at least one column prefix");
                }
            }
        }
        else if(k=="statistics")
        {
            if(it.t.size() < 2 || it.is(1, "from") || it.is(1, "every") || it.is(1, "only"))
                it.fail("statistics <file> [from <t>] [every <s>] [only <prefix or pattern> ...]");
            run.stats_file = it.word(1);
            run.stats_from = it.get("from", std::nan(""));
            run.stats_every = it.get("every", run.stats_every);
            if(run.stats_every <= 0.0) it.fail("statistics: every must be > 0");
            const int io = it.find("only");
            if(io >= 0)
            {
                for(int i=io+1; i<(int)it.t.size() && it.t[i]!="from" && it.t[i]!="every"; ++i)
                    run.stats_only.push_back(it.word(i));
                if(run.stats_only.empty()) it.fail("only needs at least one column prefix or pattern");
            }
        }
        else if(k=="cable_fatigue")
        {
            if(it.t.size() < 3)
                it.fail("cable_fatigue <line> <component> kT <Pa/N> kC <Pa m> [kM <Pa/(N m)>] log_a <a> m <m> [m2 <m2> N_knee <N>] [points <n>]");
            cable_component c;
            c.lines = it.word(1);
            c.name = it.word(2);
            c.kT = it.need("kT");
            c.kC = it.need("kC");
            c.kM = it.get("kM", 0.0);
            c.sn.a = std::pow(10.0, it.need("log_a"));
            c.sn.m = it.need("m");
            c.sn.m2 = it.get("m2", 0.0);
            c.sn.N_knee = it.get("N_knee", 0.0);
            c.sn.ref = 1.0e6;
            c.n = (int)it.get("points", c.n);
            if(c.kT < 0.0 || c.kC < 0.0 || c.kM < 0.0) it.fail("cable_fatigue: kT, kC and kM must not be negative");
            if(!(c.sn.m > 0.0)) it.fail("cable_fatigue: m must be > 0");
            if((c.sn.m2 > 0.0) != (c.sn.N_knee > 0.0)) it.fail("cable_fatigue: m2 and N_knee go together");
            if(c.n < 4) it.fail("cable_fatigue: at least 4 points");
            run.fatigue.push_back(c);
        }
        else if(k=="cable_fatigue_output")
        {
            if(it.has("file")) run.fatigue_file = it.word("file");
            run.fatigue_from = it.get("from", std::nan(""));
            run.fatigue_every = it.get("every", run.fatigue_every);
            if(run.fatigue_every <= 0.0) it.fail("cable_fatigue_output: every must be > 0");
        }
        else if(k=="static")
        {
            run.static_ini = true;
            run.static_thrust = it.is(1, "thrust");
            run.static_rig = it.is(1, "rig");
            if(it.t.size() > 1 && !run.static_thrust && !run.static_rig)
                it.fail("static takes nothing, thrust or rig");
        }
        else if(k=="modes")
        {
            run.modes = (int)it.num(1);
            run.modes_damped = it.has("damped");
        }
        else if(k=="section")
        {
            const std::string name = it.word(1);
            beam_section s;
            if(it.t.size() > 2 && it.is(2, "tube"))
                s = beam_section::tube(it.need("D"), it.need("t"), it.need("E"), it.need("G"), it.need("rho"));
            else
            {
                s.EA = it.need("EA"); s.EIy = it.need("EIy"); s.EIz = it.need("EIz"); s.GJ = it.need("GJ"); s.m = it.need("m");
                s.GAy = it.get("GAy", 0.0); s.GAz = it.get("GAz", 0.0);
                s.rIx = it.get("rIx", 0.0); s.rIy = it.get("rIy", 0.0); s.rIz = it.get("rIz", 0.0); s.D = it.get("D", 0.0);
            }
            sections[name] = s;
        }
        else if(k=="fluid_kinematics")
        {
            fluid_kin_order = (int)it.get("order", 2.0);
            if(fluid_kin_order < 0 || fluid_kin_order > 2) it.fail("order must be 0, 1 or 2");
        }
        else if(k=="waves")
        {
            if(it.t.size() < 2) it.fail("wave type missing");
            if(it.is(1, "depth")) wdepth = it.num(2);
            else if(it.is(1, "ramp")) wramp = it.num(2);
            else wave_items.push_back(it);
        }
        else if(k=="body")
        {
            rigid_body b;
            b.name = it.word(1);
            if(m.find_body(b.name) >= 0) it.fail("body '" + b.name + "' defined twice");
            b.mass = it.need("mass");
            if(!(b.mass >= 0.0)) it.fail("the mass must not be negative");
            const int ii = it.find("inertia");
            if(ii >= 0)
            {
                b.inertia = it.vec(ii+1).asDiagonal();
                if(!(b.inertia.diagonal().minCoeff() >= 0.0)) it.fail("moments of inertia must not be negative");
                if(ii+6 < (int)it.t.size())
                {
                    bool more = true;
                    try {std::stod(it.t[ii+4]);} catch(...) {more = false;}
                    if(more)
                    {
                        const Vec3 o = it.vec(ii+4);
                        b.inertia(0,1) = b.inertia(1,0) = o(0);
                        b.inertia(0,2) = b.inertia(2,0) = o(1);
                        b.inertia(1,2) = b.inertia(2,1) = o(2);
                    }
                }
            }
            b.x = it.vec("cog", Vec3::Zero());
            b.R = matrix_from_euler(it.vec("rpy", Vec3::Zero())*deg);
            b.v = it.vec("velocity", Vec3::Zero());
            b.w = it.vec("omega", Vec3::Zero());
            const int bi = m.add_body(b);
            if(it.has("offset"))
                offsets.push_back({bi, it.need_vec("offset")});
        }
    }
    if(!wave_items.empty())
    {
        waves = std::make_shared<wave_field>(wdepth, std::fabs(m.gravity(2)) > 0.0 ? std::fabs(m.gravity(2)) : 9.81);
        waves->set_ramp(wramp);
        waves->set_return_flow(std::any_of(items.begin(), items.end(), [](const item &it) {return it.t[0]=="net";}));
        for(const item &it : wave_items)
        {
            const std::string type = it.word(1);
            const double dir = it.get("direction", 0.0)*deg;
            if(type=="regular")
                waves->add_regular(it.need("H"), it.need("T"), dir, it.get("phase", 0.0)*deg);
            else if(type=="component")
                waves->add_component(it.need("a"), it.need("w"), dir, it.get("phase", 0.0)*deg);
            else if(type=="jonswap" || type=="pm")
            {
                const double Tp = it.need("Tp");
                const double wp = 2.0*M_PI/Tp;
                waves->add_spectrum(type=="jonswap" ? wave_spectrum::jonswap : wave_spectrum::pierson_moskowitz,
                                    it.need("Hs"), Tp, it.get("gamma", type=="jonswap" ? 3.3 : 1.0), dir,
                                    it.get("wmin", 0.5*wp), it.get("wmax", 3.0*wp), (int)it.get("n", 200),
                                    (unsigned)it.get("seed", 1), it.get("spread", 0.0));
            }
            else
                it.fail("unknown wave type '" + type + "'");
        }
    }
    // wind inflow: steady or uniform in time (wind steady / wind file) with IEC events and turbulence, or a
    // TurbSim full field (wind turbsim)
    if(!wind_items.empty())
    {
        const item *base = nullptr, *ts = nullptr, *iec = nullptr, *ev = nullptr, *turb = nullptr;
        for(const item &it : wind_items)
        {
            const std::string type = it.word(1);
            const item **slot = type=="steady" || type=="file" ? &base : type=="turbsim" ? &ts : type=="iec" ? &iec
                                : type=="event" ? &ev : type=="turbulence" ? &turb : nullptr;
            if(!slot) it.fail("unknown wind type '" + type + "'");
            if(*slot) it.fail("wind " + type + " given twice (or wind steady and wind file)");
            *slot = &it;
        }
        iec_turbine tc;
        if(iec)
        {
            if(iec->t.size() < 4 || !tc.set_class(iec->word(2), iec->word(3)))
                iec->fail("wind iec <I|II|III> <A+|A|B|C> z_hub <z> D <D>");
            tc.z_hub = iec->need("z_hub");
            tc.D = iec->need("D");
        }
        if(ts)
        {
            if(base || ev || turb) ts->fail("wind turbsim is a full field: no wind steady, file, event or turbulence with it");
            auto g = std::make_shared<wind_grid>();
            std::string msg;
            if(!g->read_bts(path(ts->word(2)), msg)) ts->fail(msg);
            g->direction = ts->get("direction", 0.0)*deg;
            const int io = ts->find("origin");
            if(io >= 0) g->origin = Vec3(ts->num(io+1), ts->num(io+2), 0.0);
            g->xi0 = ts->get("x0", 0.0);
            wind = g;
        }
        else
        {
            if(!base) wind_items[0].fail("wind steady or wind file is needed (or wind turbsim)");
            const item &b = *base;
            const double zr = b.get("z_ref", iec ? tc.z_hub : -1.0);
            if(zr <= 0.0) b.fail("'z_ref <z>' is required (or wind iec ... z_hub)");
            auto w = std::make_shared<wind_field>(b.is(1, "steady") ? b.need("U") : 0.0, zr, b.get("direction", 0.0)*deg);
            if(b.is(1, "file"))
            {
                std::vector<wind_field::series_row> rows;
                std::string msg;
                if(!wind_field::read_uniform(path(b.word(2)), rows, msg)) b.fail(msg);
                w->set_series(rows, b.get("L_ref", iec ? tc.D : 1.0));
            }
            if(b.has("shear") && b.has("log")) b.fail("shear (power law) or log, not both");
            if(b.has("shear")) w->set_power_law(b.need("shear"));
            if(b.has("log")) w->set_log_law(b.need("log"));
            w->set_veer(b.get("veer", 0.0)*deg);
            w->set_upflow(b.get("upflow", 0.0)*deg);
            w->set_ramp(b.get("ramp", 0.0));
            const int io = b.find("origin");
            if(io >= 0) w->set_origin(b.num(io+1), b.num(io+2));
            const double Vh = w->speed(0.0, iec ? tc.z_hub : zr, 0.0);
            if(ev)
            {
                if(!iec) ev->fail("wind event needs wind iec");
                const iec_event e = iec_event_from(ev->word(2));
                if(e==iec_event::none) ev->fail("unknown event '" + ev->word(2) + "' (eog, edc+, edc-, ecd+, ecd-, ews_v+, ews_v-, ews_h+, ews_h-)");
                w->set_event(e, tc, ev->need("t0"));
            }
            if(turb)
            {
                const item &u = *turb;
                if(!iec) u.fail("wind turbulence needs wind iec");
                if(u.word(2) != "kaimal") u.fail("turbulence model must be kaimal");
                const std::string tm = u.t.size() > 3 && (u.is(3, "ntm") || u.is(3, "etm") || u.is(3, "ewm")) ? u.word(3) : "ntm";
                const double s1 = tm=="ntm" ? tc.sigma_ntm(Vh) : tm=="etm" ? tc.sigma_etm(Vh) : tc.sigma_ewm(Vh);
                wind_grid::kaimal_settings ks;
                ks.ny = (int)u.get("ny", ks.ny); ks.nz = (int)u.get("nz", ks.nz);
                ks.width = u.get("width", 1.1*tc.D); ks.height = u.get("height", 1.1*tc.D);
                ks.T = u.get("T", run.t_end + 10.0); ks.dt = u.get("dt", ks.dt);
                ks.seed = (unsigned)u.get("seed", 1.0);
                ks.coherence_vw = u.has("coherence_vw");
                ks.scale_hub = u.has("scale_hub");
                if(ks.ny < 2 || ks.nz < 2 || ks.dt <= 0.0 || ks.T <= 0.0) u.fail("ny, nz >= 2, dt > 0 and T > 0 needed");
                if(tc.z_hub - 0.5*ks.height <= 0.0) u.fail("the grid reaches below z = 0 (height)");
                if(Vh <= 0.0) u.fail("the hub speed must be positive");
                auto g = std::make_shared<wind_grid>(wind_grid::kaimal(tc, Vh, s1, ks));
                if(u.has("write"))
                {
                    std::string msg;
                    if(!g->write_bts(path(u.word("write")), "CORAL IEC Kaimal " + tm, msg, w.get())) u.fail(msg);
                }
                w->set_turbulence(g);
            }
            wind = w;
        }
    }
    if(wake_item)
    {
        const item &w = *wake_item;
        if(!wind) w.fail("wake needs a wind inflow (wind ...)");
        wake_settings ws;
        ws.k = w.get("k", ws.k);
        ws.TI = w.get("TI", ws.TI);
        if(w.has("sum"))
        {
            const std::string s = w.word("sum");
            if(s != "linear" && s != "rss") w.fail("sum linear or sum rss");
            ws.rss = s=="rss";
        }
        if(w.has("no_added_ti")) ws.added_ti = false;
        ws.advection = w.get("advection", ws.advection);
        ws.dt = w.get("dt", ws.dt);
        if(w.has("startup")) ws.developed = false;
        ws.length = w.get("length", ws.length);
        if(w.has("meander")) ws.meander = true;
        ws.k_m = w.get("k_m", ws.k_m);
        ws.filter = w.get("filter", ws.filter);
        if(w.has("k") && ws.k < 0.0) w.fail("k must not be negative");
        if(w.has("k_m") && (ws.k_m < 0.0 || !ws.meander)) w.fail("k_m (not negative) goes with meander");
        if(ws.TI < 0.0 || ws.advection <= 0.0 || ws.dt <= 0.0 || ws.length <= 0.0 || ws.filter <= 0.0)
            w.fail("TI >= 0, advection, dt, length and filter > 0 needed");
        wakes = std::make_shared<wake_field>(wind, ws);
    }
    // the kinematics of Morison members and mooring lines: CORAL's waves, or the resolved fluid of REEF3D
    // sampled at their points (with CORAL's waves outside the fluid domain and before the first sample)
    std::shared_ptr<const wave_kinematics> kin = waves;
    if(fluid_kin_order >= 0)
    {
        fluid_kin = std::make_shared<sampled_kinematics>(waves);
        fluid_kin->order = fluid_kin_order;
        kin = fluid_kin;
    }
    // members (nodes are bodies: before the joints and loads), superelements, point masses, soil
    std::map<std::string, std::vector<int>> stations;     // frame member -> node bodies
    std::map<std::string, member_spec> frame_specs;
    std::map<std::string, solid_part*> solids;
    std::map<std::string,breaking_solid*> breaking;
    std::map<std::string, superelement*> super_of;        // superelement member -> its superelement
    {
        auto parse_member = [&](const item &it)
        {
            member_spec ms;
            ms.name = it.word(1);
            ms.p1 = it.need_vec("p1");
            ms.p2 = it.need_vec("p2");
            ms.n = (int)it.get("n", 10);
            const std::string s1 = it.word("section");
            if(!sections.count(s1)) it.fail("unknown section '" + s1 + "'");
            ms.s1 = sections[s1];
            if(it.has("section2"))
            {
                const std::string s2 = it.word("section2");
                if(!sections.count(s2)) it.fail("unknown section '" + s2 + "'");
                ms.s2 = sections[s2];
                ms.tapered = true;
            }
            ms.orient = it.vec("orient", Vec3::UnitZ());
            ms.beta = it.get("beta", 0.0);
            if(it.has("end1")) ms.body1 = body_of(it, it.word("end1"));
            if(it.has("end2")) ms.body2 = body_of(it, it.word("end2"));
            return ms;
        };
        // members that belong to a superelement
        std::map<std::string, std::string> in_super;
        for(const item &it : items)
        {
            if(it.t[0] != "superelement") continue;
            const int i0 = it.find("members");
            if(i0 < 0) it.fail("'members' is required");
            for(int i=i0+1; i<(int)it.t.size() && it.t[i]!="modes" && it.t[i]!="zeta" && it.t[i]!="beta"; ++i)
            {
                if(in_super.count(it.t[i])) it.fail("member '" + it.t[i] + "' in two superelements");
                in_super[it.word(i)] = it.word(1);
            }
        }
        frame_builder fb(m);
        bool any = false;
        std::map<std::string, member_spec> super_members;
        for(const item &it : items)
        {
            if(it.t[0] != "member") continue;
            const member_spec ms = parse_member(it);
            if(stations.count(ms.name) || super_members.count(ms.name)) it.fail("member '" + ms.name + "' defined twice");
            if(in_super.count(ms.name))
            {
                super_members[ms.name] = ms;
                continue;
            }
            stations[ms.name] = fb.add_member(ms);
            frame_specs[ms.name] = ms;
            any = true;
        }
        if(any) fb.finish();
        for(const item &it : items)
        {
            if(it.t[0] != "superelement") continue;
            std::vector<member_spec> list;
            const int i0 = it.find("members");
            for(int i=i0+1; i<(int)it.t.size() && it.t[i]!="modes" && it.t[i]!="zeta" && it.t[i]!="beta"; ++i)
            {
                if(!super_members.count(it.t[i])) it.fail("unknown member '" + it.t[i] + "'");
                list.push_back(super_members[it.word(i)]);
            }
            try
            {
                auto se = std::make_unique<superelement>(m, it.word(1), list, (int)it.get("modes", 10), it.get("zeta", 0.0),
                                                         it.get("beta", 0.0), gravity_on ? m.gravity : Vec3::Zero());
                for(const auto &ms : list) super_of[ms.name] = se.get();
                m.add_load(std::move(se));
            }
            catch(const std::exception &e) {it.fail(e.what());}
        }
        // elastic solids: the mesh of the solid solver, reduced to its interfaces and modes (coral_solid_part.h)
        const auto solid_file = [&](const item &it)
        {
            if(!it.has("file")) it.fail("'file <mesh.dat>' is required");
            const std::string file = it.word(it.find("file") + 1);
            std::ifstream in(path(file));
            if(!in) it.fail("cannot open '" + path(file) + "'");
            // STL files: from the folder of the case, as the file itself
            std::string text;
            for(std::string line; std::getline(in, line);)
            {
                std::istringstream w(line);
                std::string k, stl, rest;
                if(w>>k && (k=="stl" || k=="remove_stl") && w>>stl)
                {
                    std::getline(w, rest);
                    line = k + " " + path(stl) + rest;
                }
                text += line + "\n";
            }
            return text;
        };
        const auto solid_interfaces = [&](const item &it)
        {
            std::vector<solid_interface> si;
            for(int i=it.find("interface"); i>=0; i=it.find("interface", i+1))
            {
                solid_interface s;
                s.body = body_of(it, it.word(i+1));
                for(int q=0; q<3; ++q)
                {
                    if(it.word(i+2+2*q) != "*") s.lo(q) = it.num(i+2+2*q);
                    if(it.word(i+3+2*q) != "*") s.hi(q) = it.num(i+3+2*q);
                }
                si.push_back(s);
            }
            if(si.empty()) it.fail("'interface <body> <x0> <x1> <y0> <y1> <z0> <z1>' is required");
            return si;
        };
        for(const item &it : items)
        {
            if(it.t[0] != "solid") continue;
            std::istringstream text(solid_file(it));
            const std::string file = it.word(it.find("file") + 1);
            const std::vector<solid_interface> si = solid_interfaces(it);
            try
            {
                solid_mesh mesh;
                if(file.size() > 4 && file.substr(file.size() - 4)==".msh")
                {
                    // Gmsh: one material, named as in fem.dat (steel S355, concrete C30, ...) or by its numbers
                    const int k = it.find("material");
                    if(k < 0) it.fail("with a Gmsh file: 'material <type> <grade>' or 'material elastic <rho> <E> <nu> [fy <yield stress>]'");
                    solid_mesh::material mt;
                    mt.name = it.word(k+1);
                    if(mt.name=="elastic") {mt.rho = it.num(k+2); mt.E = it.num(k+3); mt.nu = it.num(k+4);}
                    else
                    {
                        fem_solid::material p;
                        if(!fem_solid::preset(it.word(k+1), it.word(k+2), p))
                            it.fail("unknown material '" + it.word(k+1) + " " + it.word(k+2) + "'; there are " + fem_solid::preset_list());
                        mt = {it.word(k+1) + " " + it.word(k+2), p.rho, p.E, p.nu, p.type==fem_solid::MAT_J2 ? p.sigy : 0.0};
                    }
                    mt.fy = it.get("fy", mt.fy);
                    mesh = solid_mesh::read_gmsh(text, mt, it.get("scale", 1.0));
                }
                else
                {
                    fem_solid f;
                    f.read(text);
                    if(!f.lattice_given()) it.fail("'" + file + "' needs the size of the elements: lattice <hx> <hy> <hz> [<x0> <y0> <z0>]");
                    f.build();
                    mesh = solid_mesh::from(f);
                }
                auto sp = std::make_unique<solid_part>(m, it.word(1), mesh, si, (int)it.get("modes", 10), it.get("zeta", 0.0),
                                                       it.get("beta", 0.0), gravity_on ? m.gravity : Vec3::Zero());
                for(int i=it.find("stress"); i>=0; i=it.find("stress", i+1)) sp->stress_point(it.word(i+1), it.vec(i+2));
                if(m.msg)
                {
                    (*m.msg) << "solid " << it.word(1) << ": " << sp->nelem() << " elements, " << sp->nnode() << " nodes, mass " << sp->mass()
                             << " kg, centre " << sp->cog().transpose() << " m";
                    for(int k=0; k<std::min(3, sp->nmode()); ++k) (*m.msg) << (k ? ", " : "; interfaces held ") << sp->frequencies()(k);
                    (*m.msg) << (sp->nmode() ? " Hz" : "") << std::endl;
                }
                solids[it.word(1)] = sp.get();
                m.add_load(std::move(sp));
            }
            catch(const std::exception &e)
            {
                if(std::string(e.what()).rfind("CORAL input", 0)==0) throw;
                it.fail(e.what());
            }
        }
        // solids that crack and break, and the bodies that strike them (coral_breaking_solid.h)
        for(const item &it : items)
        {
            if(it.t[0] != "breaking_solid") continue;
            const std::string text = solid_file(it);
            const auto read = [&](fem_solid &f)
            {
                std::istringstream s(text);
                f.read(s);
                if(!f.lattice_given()) throw std::runtime_error("the file needs the size of the elements: lattice <hx> <hy> <hz> [<x0> <y0> <z0>]");
            };
            breaking_solid_settings st;
            st.tol = it.get("tolerance", st.tol);
            st.max_runs = (int)it.get("max_runs", st.max_runs);
            st.freeze = it.get("freeze", st.freeze);
            st.freeze_quiet = it.get("freeze_quiet", st.freeze_quiet);
            if(!(st.freeze_quiet > 0.0)) it.fail("freeze_quiet: a time > 0");
            if(!(st.tol > 0.0) || st.max_runs < 1) it.fail("tolerance > 0 and max_runs >= 1 needed");
            if(gravity_on) st.g = m.gravity;
            st.msg = m.msg;
            const std::vector<solid_interface> si = solid_interfaces(it);
            try
            {
                auto bs = std::make_unique<breaking_solid>(m, it.word(1), read, si, st);
                if(m.msg)
                    (*m.msg) << "breaking_solid " << it.word(1) << ": " << bs->solid().nelem() << " elements, " << bs->solid().nnode() << " nodes, mass "
                             << bs->elastic().mass() << " kg; its own time step " << bs->solid().critical_dt() << " s at most" << std::endl;
                breaking[it.word(1)] = bs.get();
                m.add_load(std::move(bs));
            }
            catch(const std::exception &e) {it.fail(e.what());}
        }
        // shells and plates (their nodes are bodies), and the water under them
        for(const item &it : items)
        {
            if(it.t[0] != "shell") continue;
            shell_spec sp;
            sp.name = it.word(1);
            if(shells.count(sp.name)) it.fail("shell '" + sp.name + "' defined twice");
            const std::string type = it.word(2);
            const auto bound = [&](int i, double open) {return it.word(i)=="*" ? open : it.num(i);};
            const auto box = [&](int i)
            {
                shell_box b;
                for(int q=0; q<3; ++q)
                {
                    b.lo(q) = bound(i + 2*q, -1.0e30);
                    b.hi(q) = bound(i + 2*q + 1, 1.0e30);
                }
                return b;
            };
            const auto after = [&](const char *key)
            {
                const int i = it.find(key);
                if(i < 0) it.fail(std::string("'") + key + "' is required");
                return i + 1;
            };
            std::vector<std::pair<std::string, Vec3>> sensors;
            try
            {
                if(type=="plate")
                {
                    const int s = after("size"), c = after("cells");
                    sp.mesh = shell_mesh::plate(it.vec(3), Vec3(it.num(s), 0.0, 0.0), Vec3(0.0, it.num(s+1), 0.0), (int)it.num(c), (int)it.num(c+1));
                }
                else if(type=="cylinder")
                {
                    const int z = after("z"), c = after("cells");
                    const double z0 = it.num(z);
                    const int nr = (int)it.get("bottom", 0.0);
                    if(it.has("bottom") && nr < 1) it.fail("bottom <nr>: at least one ring");
                    sp.mesh = shell_mesh::cylinder(it.num(3), it.num(4), it.need("radius"), z0, it.num(z+1), (int)it.num(c), (int)it.num(c+1), nr, it.get("tip", z0));
                }
                else if(type=="mesh")
                {
                    sp.mesh = shell_mesh::read(path(it.word(3)));
                    sp.mesh.transform(it.get("scale", 1.0), matrix_from_euler(Vec3(0.0, 0.0, it.get("rotz", 0.0)*deg)), it.vec("at", Vec3::Zero()));
                }
                else
                    it.fail("plate, cylinder or mesh expected");
                if(it.has("E"))
                {
                    if(it.has("Cm") || it.has("D")) it.fail("either E, nu, t and rho, or Cm, D and mass");
                    sp.section = shell_section::isotropic(it.need("E"), it.need("nu"), it.need("t"), it.need("rho"));
                }
                else
                {
                    sp.section.Cm = it.need("Cm");
                    sp.section.D = it.need("D");
                    sp.section.m = it.need("mass");
                    sp.section.nu = it.get("nu", 0.3);
                    sp.section.t = it.get("t", 0.0);
                }
                if(!(sp.section.Cm > 0.0) || !(sp.section.D > 0.0) || !(sp.section.m > 0.0) || sp.section.nu < 0.0 || sp.section.nu >= 0.5)
                    it.fail("stiffnesses and mass > 0, 0 <= nu < 0.5 needed");
                sp.section.fabric = it.has("fabric");
                sp.section.T0 = it.get("pretension", 0.0);
                if(!(std::fabs(sp.section.T0) < 0.2*sp.section.Cm)) it.fail("pretension [N/m]: small against the membrane stiffness");
                sp.beta = it.get("beta", 0.0);
                for(int i=it.find("clamp"); i>=0; i=it.find("clamp", i+1))
                    sp.clamp.push_back(box(i+1));
                for(int i=it.find("support"); i>=0; i=it.find("support", i+1))
                {
                    const std::string d = it.word(i+1);
                    if(d.empty() || d.find_first_not_of("xyz") != std::string::npos) it.fail("support: the displacements held, e.g. z or xyz");
                    sp.support.push_back({box(i+2), {d.find('x')!=std::string::npos, d.find('y')!=std::string::npos, d.find('z')!=std::string::npos}});
                }
                for(int i=it.find("attach"); i>=0; i=it.find("attach", i+1))
                    sp.attach.push_back({box(i+2), body_of(it, it.word(i+1))});
                for(int i=it.find("node"); i>=0; i=it.find("node", i+1))
                    sp.alias.emplace_back(it.word(i+1), it.vec(i+2));
                shell &sh = add_shell(m, sp);
                for(int i=it.find("sensor"); i>=0; i=it.find("sensor", i+1))
                    sh.sensor(it.word(i+1), it.vec(i+2));
                shells[sp.name] = &sh;
            }
            catch(const std::exception &e)
            {
                if(std::string(e.what()).rfind("CORAL input", 0)==0) throw;
                it.fail(e.what());
            }
        }
        for(const item &it : items)
        {
            if(it.t[0] != "fluid_sheet") continue;
            if(sheet) it.fail("one fluid_sheet (it can hold several shells)");
            const int i0 = it.find("shell");
            if(i0 < 0) it.fail("'shell' is required");
            std::vector<sheet_fluid::facet> fc;
            double off = 0.0;
            std::set<std::string> used;
            for(int i=i0+1; i<(int)it.t.size() && it.t[i]!="offset" && it.t[i]!="tol" && it.t[i]!="passes"; ++i)
            {
                if(!shells.count(it.t[i])) it.fail("unknown shell '" + it.t[i] + "'");
                if(!used.insert(it.t[i]).second) it.fail("shell '" + it.t[i] + "' given twice");
                const shell &s = *shells[it.word(i)];
                for(int c=0; c<s.ncell(); ++c)
                {
                    sheet_fluid::facet f;
                    for(int q : s.cell(c)) f.push_back({s.node(q).body, s.node(q).s});
                    fc.push_back(f);
                }
                off = std::max(off, 0.5*s.section().t);
            }
            sheet_tol = it.get("tol", sheet_tol);
            sheet_passes = (int)it.get("passes", sheet_passes);
            if(sheet_tol <= 0.0 || sheet_passes < 1) it.fail("tol > 0 and passes >= 1 needed");
            try
            {
                sheet = &static_cast<sheet_fluid&>(m.add_load(std::make_unique<sheet_fluid>(m, fc, rho, it.get("offset", off), wdepth, false, it.word(1))));
            }
            catch(const std::exception &e) {it.fail(e.what());}
            // the heights agree with the water to sheet_tol only: no need for Newton to go to round-off in every pass
            if(!tol_given)
                run.ti.tol = 1.0e-10;
        }
        for(const item &it : items)
        {
            if(it.t[0] != "point_mass") continue;
            const int b = body_of(it, it.word(1));
            if(b < 0) it.fail("point mass on the ground");
            Mat3 J = Mat3::Zero();
            const int ii = it.find("inertia");
            if(ii >= 0) J = it.vec(ii+1).asDiagonal();
            if(it.has("at"))
                m.add_point_mass(b, it.need_vec("at"), it.need("mass"), J);
            else
            {
                m.bodies[b].mass += it.need("mass");
                m.bodies[b].inertia += J;
            }
        }
        // soil profiles and pile springs
        std::map<std::string, soil_profile> soils;
        for(const item &it : items)
        {
            if(it.t[0] != "soil") continue;
            soil_profile sp;
            sp.name = it.word(1);
            sp.mudline = it.need("mudline");
            soils[sp.name] = sp;
        }
        for(const item &it : items)
        {
            if(it.t[0] != "soil_layer") continue;
            const std::string sn = it.word(1);
            if(!soils.count(sn)) it.fail("unknown soil '" + sn + "'");
            soil_layer l;
            const std::string type = it.word(2);
            l.top = it.need("top");
            l.bottom = it.need("bottom");
            l.gamma = it.get("gamma", l.gamma);
            l.cyclic = it.has("cyclic");
            if(type=="sand")
            {
                l.type = soil_layer::kind::sand;
                l.phi = it.need("phi");
                l.k = it.get("k", 0.0);
                l.delta = it.get("delta", -1.0);
                l.K = it.get("K", l.K);
                l.Nq = it.get("Nq", l.Nq);
            }
            else if(type=="clay")
            {
                l.type = soil_layer::kind::clay;
                l.su_top = it.need("su");
                l.su_bottom = it.get("su_bottom", -1.0);
                l.eps50 = it.get("eps50", l.eps50);
                l.J = it.get("J", l.J);
                l.residual = it.get("residual", l.residual);
            }
            else if(type=="linear")
            {
                l.type = soil_layer::kind::linear;
                l.kh = it.need("kh");
                l.kv = it.get("kv", 0.0);
                l.kq = it.get("kq", 0.0);
            }
            else
                it.fail("unknown soil layer type '" + type + "'");
            if(l.bottom <= l.top) it.fail("bottom must lie below top (depths below the mudline)");
            soils[sn].layers.push_back(l);
        }
        for(const item &it : items)
        {
            if(it.t[0] != "pile") continue;
            const std::string mem = it.word(1), sn = it.word("soil");
            if(!stations.count(mem)) it.fail("unknown frame member '" + mem + "'");
            if(!soils.count(sn)) it.fail("unknown soil '" + sn + "'");
            const bool all = !it.has("py") && !it.has("tz") && !it.has("qz");
            std::vector<int> nodes;
            for(int b : stations[mem]) if(b >= 0) nodes.push_back(b);
            try
            {
                add_pile_springs(m, soils[sn], nodes, it.need("D"), all || it.has("py"), all || it.has("tz"),
                                 all || it.has("qz"), it.has("linear"), "pile:" + mem);
            }
            catch(const std::exception &e) {it.fail(e.what());}
        }
    }

    if(gravity_on && m.nbody() > 0)
        m.add_load(std::make_unique<gravity_load>());

    // pass 2: joints
    for(const item &it : items)
    {
        if(it.t[0] != "joint") continue;
        const std::string name = it.word(1), type = it.word(2);
        joint_type jt;
        if(type=="fixed") jt = joint_type::fixed;
        else if(type=="spherical") jt = joint_type::spherical;
        else if(type=="revolute") jt = joint_type::revolute;
        else if(type=="prismatic") jt = joint_type::prismatic;
        else if(type=="cylindrical") jt = joint_type::cylindrical;
        else if(type=="planar") jt = joint_type::planar;
        else it.fail("unknown joint type '" + type + "'");
        const int a = body_of(it, it.word(3)), b = body_of(it, it.word(4));
        if(a==b) it.fail("joint between a body and itself");
        if(joints.count(name)) it.fail("joint '" + name + "' defined twice");
        joint &j = static_cast<joint&>(m.add_constraint(std::make_unique<joint>(m, jt, a, b, it.need_vec("point"), it.vec("axis", Vec3::UnitZ()), name)));
        joints[name] = &j;
    }

    // bathymetry of the dynamic mooring lines: plane, grid file, or the resolved fluid's bed (with
    // fluid_kinematics)
    std::shared_ptr<const seabed_surface> bathy;
    for(const item &it : items)
        if(it.t[0]=="bathymetry")
        {
            const std::string type = it.word(1);
            if(type=="plane")
                bathy = std::make_shared<seabed_plane>(it.num(2), it.t.size() > 3 ? it.num(3) : 0.0, it.t.size() > 4 ? it.num(4) : 0.0);
            else if(type=="grid")
                bathy = std::make_shared<seabed_grid>(seabed_grid::read(path(it.word(2))));
            else if(type=="fluid")
            {
                if(!fluid_kin) it.fail("bathymetry fluid needs fluid_kinematics");
                fluid_bed = true;
            }
            else
                it.fail("bathymetry plane <z0> [<sx> <sy>] | grid <file> | fluid");
        }
    // a pile beside the dynamic mooring lines: the waves and the current go around it
    std::shared_ptr<const pile_flow> pile;
    for(const item &it : items)
        if(it.t[0]=="pile_flow")
        {
            if(pile) it.fail("one pile_flow only");
            if(!(it.num(3) > 0.0)) it.fail("pile_flow <x> <y> <D>: the diameter must be > 0");
            pile = std::make_shared<pile_flow>(it.num(1), it.num(2), it.num(3));
        }
    // movable rocks under and on the dynamic mooring lines (REEF3D::DEM), added to the model after the lines
    std::unique_ptr<rock_bed> rocks;
    std::unique_ptr<fluid_rocks> stones;               // those of REEF3D::DEM in the resolved fluid (rocks <name> fluid)
    line_obstacles *under = nullptr;                   // either
    const item *rock_item = nullptr;
    for(const item &it : items)
        if(it.t[0]=="rocks")
        {
            if(rocks || stones) it.fail("one rocks only");
            // so far the lines and points reach from the surface of a rock
            double dl = 0.0;
            for(const item &q : items)
            {
                if(q.t[0]=="line_type" || q.t[0]=="mooring") dl = std::max(dl, q.get("d", 0.0));
                if(q.t[0]=="point") dl = std::max({dl, 1.5*q.get("radius", 0.0), 1.5*std::cbrt(0.75*std::max(0.0, q.get("volume", 0.0))/M_PI)});
            }
            if(it.has("fluid"))
            {
                for(const char *k : {"file", "frozen", "current", "current_profile", "output", "Cd", "Cl", "Ca", "dt", "iterations"})
                    if(it.has(k)) it.fail(std::string("the stones of the fluid are those of REEF3D::DEM (dem.txt, E 10 1): ") + k + " belongs there");
                stones = std::make_unique<fluid_rocks>(it.word(1), std::max(dl, 0.05));
                under = stones.get();
                continue;
            }
            rock_props rp;
            rp.rho = rho;
            rp.Cd = it.get("Cd", rp.Cd); rp.Cl = it.get("Cl", rp.Cl); rp.Ca = it.get("Ca", rp.Ca);
            rp.dt = it.get("dt", rp.dt);
            if(it.has("dt") && !(rp.dt > 0.0)) it.fail("dt must be > 0");
            rp.iterations = (int)it.get("iterations", (double)rp.iterations);
            rp.frozen = it.has("frozen");
            if(rp.Cd < 0.0 || rp.Cl < 0.0 || rp.Ca < 0.0 || rp.iterations < 1) it.fail("Cd, Cl, Ca must be >= 0, iterations >= 1");
            rp.reach = std::max(dl, 0.05);
            // the seabed of the case under the rocks, if their file has none
            for(const item &q : items)
            {
                if(q.t[0]=="bathymetry" && q.t.size() > 2 && q.t[1]=="plane")
                {
                    rp.floor = true;
                    rp.z0 = q.num(2); rp.sx = q.t.size() > 3 ? q.num(3) : 0.0; rp.sy = q.t.size() > 4 ? q.num(4) : 0.0;
                    break;
                }
                if(q.t[0]=="waves" && q.has("depth") && !rp.floor && q.get("depth", 0.0) > 0.0)
                {
                    rp.floor = true;
                    rp.z0 = -q.get("depth", 0.0);
                }
            }
            for(const item &q : items)
                if(q.t[0]=="bathymetry" && q.t.size() > 1 && q.t[1]!="plane") rp.floor = false;
            try {rocks = std::make_unique<rock_bed>(it.word(1), path(it.word("file")), rp, m.gravity);}
            catch(const std::exception &e) {it.fail(e.what());}
            rocks->set_water(kin);
            rocks->set_pile(pile);
            rocks->set_current(it.vec("current", Vec3::Zero()));
            if(it.has("output"))
            {
                const int i = it.find("output");
                rocks->set_output(path(it.word(i+1)), it.num(i+2));
            }
            under = rocks.get();
            rock_item = &it;
        }
    // a table file of numbers, ncol per line ('#' comments)
    auto read_table = [&](const item &it, const std::string &file, int ncol)
    {
        std::ifstream f(path(file));
        if(!f) it.fail("cannot open " + path(file));
        std::vector<std::vector<double>> rows;
        std::string l;
        int ln = 0;
        while(std::getline(f, l))
        {
            ++ln;
            const size_t c = l.find('#');
            if(c != std::string::npos) l = l.substr(0, c);
            std::istringstream ls(l);
            std::vector<double> r;
            double x;
            while(ls >> x) r.push_back(x);
            if(!ls.eof()) it.fail(file + ", line " + std::to_string(ln) + ": not a number");
            if(r.empty()) continue;
            if((int)r.size() != ncol) it.fail(file + ", line " + std::to_string(ln) + ": " + std::to_string(ncol) + " numbers expected");
            rows.push_back(r);
        }
        if(rows.empty()) it.fail(file + " has no data");
        return rows;
    };
    // the ends of 'a <body> <x y z> b <body> <x y z>': the key b after a's body, which may be called b
    auto find_b = [](const item &it, int ia)
    {
        const int i = ia >= 0 ? it.find("b", ia+2) : -1;
        return i >= 0 ? i : it.find("b");
    };
    // a force curve of two columns (compression or strain, force)
    auto curve_file = [&](const item &it, const std::string &key)
    {
        std::vector<double> x, y;
        for(const auto &r : read_table(it, it.word(key), 2)) {x.push_back(r[0]); y.push_back(r[1]);}
        try {return force_curve(x, y);}
        catch(const std::exception &e) {it.fail(key + ": " + e.what());}
    };
    // line types: properties of mooring lines for 'type' and 'section'
    std::map<std::string, mooring_props> line_types;
    auto read_props = [&](const item &it, mooring_props p, bool need)
    {
        p.mass -= p.contents();
        if(need || it.has("d")) p.d = need ? it.need("d") : it.get("d", p.d);
        if(need || it.has("mass")) p.mass = need ? it.need("mass") : it.get("mass", p.mass);
        if(it.has("EA_curve"))
        {
            // nonlinear elasticity: strain and tension per line, the strains increasing from >= 0
            p.EA_strain.clear();
            p.EA_tension.clear();
            for(const auto &r : read_table(it, it.word("EA_curve"), 2))
            {
                if(!p.EA_strain.empty() && !(r[0] > p.EA_strain.back())) it.fail("EA_curve: the strains must increase");
                if(r[0] < 0.0 || r[1] < 0.0) it.fail("EA_curve: strains and tensions must not be negative");
                p.EA_strain.push_back(r[0]);
                p.EA_tension.push_back(r[1]);
            }
            if(p.EA_strain.size() < 2 || !(p.EA_strain.back() > 0.0)) it.fail("EA_curve: at least two points, the last at a strain > 0");
            p.EA = p.EA_secant();
        }
        else if(need || it.has("EA"))
        {
            p.EA = need ? it.need("EA") : it.get("EA", p.EA);
            p.EA_strain.clear();
            p.EA_tension.clear();
        }
        p.BA = it.get("BA", p.BA); p.CB = it.get("CB", p.CB);
        p.Cdn = it.get("Cdn", p.Cdn); p.Cdt = it.get("Cdt", p.Cdt); p.Can = it.get("Can", p.Can); p.Cat = it.get("Cat", p.Cat);
        p.kb = it.get("kb", p.kb); p.cb = it.get("cb", p.cb); p.mu = it.get("mu", p.mu);
        p.mu_axial = it.get("mu_axial", p.mu_axial); p.v_eps = it.get("v_eps", p.v_eps);
        p.mu_static = it.get("mu_static", p.mu_static); p.ks = it.get("ks", p.ks); p.cs = it.get("cs", p.cs);
        if(!(p.mu_static > 0.0)) it.fail("mu_static (static / kinetic friction) must be > 0");
        p.EI = it.get("EI", p.EI);
        p.EI_stick = it.get("EI_stick", p.EI_stick); p.M_slip = it.get("M_slip", p.M_slip); p.M_slip_T = it.get("M_slip_T", p.M_slip_T);
        if(p.EI_stick < 0.0 || (p.EI_stick > 0.0 && p.EI_stick < p.EI) || p.M_slip < 0.0 || p.M_slip_T < 0.0
           || (p.EI_stick > 0.0 && (!(p.EI > 0.0) || !(p.M_slip + p.M_slip_T > 0.0))) || (!(p.EI_stick > 0.0) && p.M_slip + p.M_slip_T > 0.0))
            it.fail("stick and slip of the armour: EI (all slipped) and EI_stick >= EI (none), the friction moment M_slip [N m] and, with the tension, M_slip_T [m]");
        p.Cl_bed = it.get("near_bed", p.Cl_bed);
        if(p.Cl_bed < 0.0) it.fail("near_bed <Cl>: the lift coefficient of the cable on the bed must be >= 0");
        p.MBR = it.get("MBR", p.MBR);
        if(p.MBR < 0.0) it.fail("MBR (smallest allowed bending radius) must be > 0");
        if(it.has("BA_slack")) p.BA_slack = true;
        // viv coupled: the coupled cross-flow and in-line model with its own coefficients, over which those given go
        if(it.has("viv"))
        {
            if(it.word("viv") != "coupled") it.fail("viv coupled (the coupled cross-flow and in-line model; the cross-flow model of MoorDyn: Cl alone)");
            p.set_viv_coupled();
        }
        p.Cl_il = it.get("Cl_il", p.Cl_il);
        if(p.Cl_il < 0.0 || (it.has("Cl_il") && !p.viv_coupled)) it.fail("Cl_il >= 0, with viv coupled");
        p.Cl = it.get("Cl", p.Cl); p.cF = it.get("cF", p.cF); p.dF = it.get("dF", p.dF);
        p.viv_tau = it.get("viv_tau", p.viv_tau);
        if(p.Cl < 0.0 || (p.Cl > 0.0 && !(p.cF > 0.0)) || p.dF < 0.0 || p.viv_tau == 0.0)
            it.fail("VIV: Cl and dF must be >= 0, cF > 0, viv_tau > 0 (or < 0: five shedding periods)");
        if(p.v_eps < 0.0) it.fail("v_eps must be >= 0 (0: stick-slip friction)");
        if(p.d <= 0.0 || p.EA <= 0.0 || p.mass < 0.0 || p.EI < 0.0) it.fail("d and EA must be > 0, mass and EI >= 0");
        p.rho = rho;
        // the contents of a pipe, and their mass flow from end a to end b
        if(it.has("contents") || it.has("d_i"))
        {
            p.rho_c = it.get("contents", p.rho_c);
            if(it.has("d_i")) p.Ai = 0.25*M_PI*it.need("d_i")*it.need("d_i");
            if(!(p.rho_c >= 0.0) || !(p.Ai > 0.0)) it.fail("contents <density> with the inner diameter d_i > 0");
        }
        p.mdot = it.get("flow", p.mdot);
        if(p.mdot != 0.0 && !(p.contents() > 0.0)) it.fail("flow <kg/s> needs contents <density> d_i <inner diameter>");
        p.mass += p.contents();
        return p;
    };
    // slugs <density> <length> <period> [from <t>] [count <n>]: they enter where the flow does; the length in the pipe there. The time that
    // the flow needs through the sections before it
    auto slugs = [&](const item &it, std::vector<mooring_props*> sec)
    {
        const int i = it.find("slugs");
        if(i < 0) return;
        for(const mooring_props *p : sec)
            if(p->mdot == 0.0) it.fail("slugs need a flow <kg/s>, in every section");
        if(sec[0]->mdot < 0.0) std::reverse(sec.begin(), sec.end());
        mooring_props::slug_train s;
        s.rho = it.num(i+1);
        s.Ts = it.num(i+2)/std::fabs(sec[0]->flow_speed());
        s.T = it.num(i+3);
        s.t0 = it.get("from", run.t_start);
        s.n = it.get("count", s.n);
        if(s.rho < 0.0 || !(s.Ts > 0.0) || !(s.T >= s.Ts) || !(s.n >= 1.0)) it.fail("slugs <density> <length> <period>: the period at least the length over the speed of the flow ("
                                                                            + std::to_string(std::fabs(sec[0]->flow_speed())) + " m/s), count >= 1");
        for(mooring_props *p : sec)
        {
            if(p->slug.on()) it.fail("slugs twice");
            p->slug = s;
            s.t_in += p->L/std::fabs(p->flow_speed());
        }
    };
    for(const item &it : items)
        if(it.t[0]=="line_type")
        {
            const std::string n = it.word(1);
            if(line_types.count(n)) it.fail("line type '" + n + "' is defined twice");
            line_types[n] = read_props(it, mooring_props(), true);
        }
    auto line_type = [&](const item &it, const std::string &n) -> const mooring_props&
    {
        const auto q = line_types.find(n);
        if(q == line_types.end()) it.fail("unknown line type '" + n + "'");
        return q->second;
    };
    // the sections of a line: 'section <type> <L> <nseg>' (in order from a to b)
    struct line_section {mooring_props p; int nseg;};
    auto sections_of = [&](const item &it)
    {
        std::vector<line_section> v;
        for(int i=it.find("section"); i >= 0; i=it.find("section", i+1))
        {
            // the properties given on the line itself go over those of the types, in all its sections
            line_section q{read_props(it, line_type(it, it.word(i+1)), false), (int)it.num(i+3)};
            q.p.L = it.num(i+2);
            if(q.p.L <= 0.0 || q.nseg < 1) it.fail("section: length > 0 and at least one segment");
            v.push_back(q);
        }
        return v;
    };

    // line_contact <name> lines <l1> ... [against <l2> ...]: the lines named after a key (names or patterns with * ?)
    auto name_matches = [](const std::string &p, const std::string &n) {return p.find_first_of("*?")==std::string::npos ? p==n : column_selected(n, {p});};
    auto contact_names = [&](const item &it, const char *key)
    {
        static const std::set<std::string> stop = {"lines", "against", "k", "c", "mu", "v_eps", "wake", "lift", "no_contact"};
        std::vector<std::string> v;
        const int i = it.find(key);
        for(int j=i+1; i >= 0 && j < (int)it.t.size() && !stop.count(it.t[j]); ++j) v.push_back(it.word(j));
        return v;
    };
    auto in_contact = [&](const item &it, const std::string &line)
    {
        for(const char *key : {"lines", "against"})
            for(const std::string &p : contact_names(it, key))
                if(name_matches(p, line)) return true;
        return false;
    };
    for(const item &it : items)
        if(it.t[0]=="line_contact")
            for(const char *key : {"lines", "against"})
                for(const std::string &p : contact_names(it, key))
                {
                    bool found = false;
                    for(const item &q : items) found = found || (q.t[0]=="mooring" && q.t.size() > 2 && q.t[2]=="dynamic" && name_matches(p, q.t[1]));
                    if(!found) it.fail("no dynamic line '" + p + "'");
                }
    // mooring systems: the free points (point) and the dynamic lines that end on them, grouped by their
    // connections (a line of several sections is a group with its junctions as points); a group is built
    // where its first line stands in the file
    struct moor_group {std::vector<const item*> lines; std::vector<const item*> points; bool built = false;};
    std::vector<moor_group> groups;
    std::map<const item*, int> group_of_line;
    std::map<std::string, const item*> point_item;
    // the junctions '<line>.p1' .. of the dynamic lines of several sections, on which other lines can end (a tether
    // clamped to a cable): the line of each
    std::map<std::string, std::string> junction_line;
    for(const item &it : items)
        if(it.t[0]=="mooring" && it.t.size() > 2 && it.t[2]=="dynamic")
        {
            const int n = (int)sections_of(it).size();
            for(int q=1; q<n; ++q) junction_line[it.word(1) + ".p" + std::to_string(q)] = it.word(1);
        }
    {
        std::vector<const item*> pts;
        for(const item &it : items)
            if(it.t[0]=="point")
            {
                const std::string n = it.word(1);
                if(point_item.count(n)) it.fail("point '" + n + "' is defined twice");
                if(junction_line.count(n)) it.fail("point '" + n + "': a junction of the sections of a line has that name");
                if(n=="ground" || m.find_body(n) >= 0) it.fail("point '" + n + "': a body has that name");
                point_item[n] = &it;
                pts.push_back(&it);
            }
        // union-find over the points; the lines join the points they end on
        std::map<std::string, std::string> parent;
        std::function<std::string(const std::string&)> root = [&](const std::string &x) -> std::string
        {
            return parent[x]==x ? x : (parent[x] = root(parent[x]));
        };
        for(const auto &q : point_item) parent[q.first] = q.first;
        std::vector<std::pair<const item*, std::vector<std::string>>> dl;
        for(const item &it : items)
            if(it.t[0]=="mooring" && it.t.size() > 2 && it.is(2, "dynamic"))
            {
                std::vector<std::string> pe;
                for(const char *key : {"a", "b"})
                {
                    const int i = it.find(key);
                    if(i >= 0 && i+1 < (int)it.t.size() && point_item.count(it.t[i+1]))
                        pe.push_back(it.word(i+1));
                    else if(i >= 0 && i+1 < (int)it.t.size() && junction_line.count(it.t[i+1]))
                    {
                        const std::string j = "\x01" + junction_line[it.word(i+1)];
                        if(!parent.count(j)) parent[j] = j;
                        pe.push_back(j);
                    }
                }
                // lines that touch or shelter each other (line_contact)
                for(const item &q : items)
                    if(q.t[0]=="line_contact" && in_contact(q, it.word(1)))
                    {
                        const std::string j = "\x02" + q.word(1);
                        if(!parent.count(j)) parent[j] = j;
                        pe.push_back(j);
                    }
                if(sections_of(it).size() > 1)
                {
                    // the junctions of the sections: a group of its own (joined with the points at the ends)
                    const std::string j = "\x01" + it.word(1);
                    if(!parent.count(j)) parent[j] = j;
                    pe.push_back(j);
                }
                for(size_t q=1; q<pe.size(); ++q) parent[root(pe[0])] = root(pe[q]);
                if(!pe.empty()) dl.push_back({&it, pe});
            }
        std::map<std::string, int> gid;
        for(const auto &x : dl)
        {
            const std::string r = root(x.second[0]);
            if(!gid.count(r)) {gid[r] = (int)groups.size(); groups.emplace_back();}
            groups[gid[r]].lines.push_back(x.first);
            group_of_line[x.first] = gid[r];
        }
        for(const item *it : pts)
        {
            const std::string r = root(it->word(1));
            if(!gid.count(r)) it->fail("point '" + it->word(1) + "' is not an end of a dynamic mooring line");
            groups[gid[r]].points.push_back(it);
        }
    }
    // the properties of a line: its own keys, over those of 'type <line type>' if given
    auto line_props = [&](const item &it)
    {
        const bool typed = it.has("type");
        mooring_props p = read_props(it, typed ? line_type(it, it.word("type")) : mooring_props(), !typed);
        // with a pretension the length is solved (L: its start value, default the estimate of pretension_length)
        p.L = it.has("pretension") ? it.get("L", 0.0) : it.need("L");
        return p;
    };
    // pretension <T> [pretension_end a|b]: the tension of the end segment at that end (default: the end on a body,
    // b if both or neither are) in the static equilibrium at the start positions; returns the end (-1: none)
    auto pretension_end = [&](const item &it, const mooring_end &ea, const mooring_end &eb)
    {
        if(!it.has("pretension"))
            return -1;
        if(!(it.need("pretension") > 0.0)) it.fail("pretension must be > 0");
        if(sections_of(it).size() > 1) it.fail("pretension: a line of one section");
        if(it.has("pretension_end"))
        {
            const std::string e = it.word("pretension_end");
            if(e=="a") return 0;
            if(e=="b") return 1;
            it.fail("pretension_end must be a or b");
        }
        const bool ba = ea.point < 0 && ea.body >= 0, bb = eb.point < 0 && eb.body >= 0;
        return (ba && !bb) ? 0 : 1;
    };
    // the start value of the length of a line with a pretension (L <= 0: the estimate)
    auto pretension_length = [&](const item &it, mooring_props &p, const Vec3 &pa, const Vec3 &pb, int e, double zbed)
    {
        if(e < 0 || p.L > 0.0)
            return;
        p.L = mooring_pretension_length(pa, pb, p, it.need("pretension"), e, zbed, m.gravity.norm());
        if(!(p.L > 0.0)) it.fail("pretension: no start length");
    };
    // an end 'a <body> <x y z>' or 'a <point>' (point: index in the group's points, else -1)
    auto line_end = [&](const item &it, const char *key, const std::map<std::string, int> &pidx)
    {
        const int i = it.find(key);
        if(i < 0) it.fail("'a <body> <x y z>' (or 'a <point>') and 'b <body> <x y z>' are required");
        mooring_end e;
        const std::string n = it.word(i+1);
        const auto q = pidx.find(n);
        if(q != pidx.end())
            e.point = q->second;
        else if(junction_line.count(n))
            it.fail("'" + n + "': the line '" + junction_line[n] + "' must stand before a line that ends on its junction");
        else
        {
            e.body = body_of(it, n);
            e.p = it.vec(i+2);
        }
        return e;
    };
    // bending: clamp_a [<dx dy dz>], clamp_b [...]: the end clamped to its body along the direction (default: the
    // start tangent of the line there)
    auto clamps = [&](const item &it, mooring_system &sys, int ka, int kb)
    {
        for(int e=0; e<2; ++e)
        {
            const int i = it.find(e==0 ? "clamp_a" : "clamp_b");
            if(i < 0)
                continue;
            Vec3 d = Vec3::Zero();
            auto isnum = [&](int j) {if(j >= (int)it.t.size()) return false; try {size_t n; std::stod(it.t[j], &n); return n==it.t[j].size();} catch(...) {return false;}};
            if(isnum(i+1) && isnum(i+2) && isnum(i+3))
                d = it.vec(i+1);
            try {sys.set_clamp(e==0 ? ka : kb, e, m, d);}
            catch(const std::exception &x) {it.fail(x.what());}
        }
    };
    // bend stiffeners at the clamped ends: bend_stiffener_a <length> <D_root> <D_tip> <E>, bend_stiffener_b ...
    // bend_stiffener_p<i> ...: on both sides of the junction <line>.p<i> of the sections (a clamp on a cable)
    auto stiffeners = [&](const item &it, mooring_system &sys, int ka, int kb)
    {
        auto put = [&](const std::string &key, const std::vector<std::pair<int, int>> &ends)
        {
            const int i = it.find(key);
            if(i < 0)
                return;
            bend_stiffener b;
            b.L = it.num(i+1); b.D0 = it.num(i+2); b.D1 = it.num(i+3); b.E = it.num(i+4);
            try {for(const auto &q : ends) sys.set_bend_stiffener(q.first, q.second, b);}
            catch(const std::exception &x) {it.fail(x.what());}
        };
        put("bend_stiffener_a", {{ka, 0}});
        put("bend_stiffener_b", {{kb, 1}});
        for(int k=ka; k<kb; ++k) put("bend_stiffener_p" + std::to_string(k-ka+1), {{k, 1}, {k+1, 0}});
        for(const std::string &w : it.t)
            if(w.rfind("bend_stiffener_p", 0)==0)
            {
                bool ok = false;
                for(int k=ka; k<kb; ++k) ok = ok || w=="bend_stiffener_p" + std::to_string(k-ka+1);
                if(!ok) it.fail(w + ": no such junction of sections (.p1 to .p" + std::to_string(kb-ka) + ")");
            }
    };
    // failure of a dynamic line: break_time <t>, break_tension <T>, break_end <a|b>
    auto line_break = [&](const item &it, bool &any)
    {
        mooring_break b;
        b.t = it.get("break_time", b.t);
        b.T = it.get("break_tension", b.T);
        if(it.has("break_end"))
        {
            const std::string e = it.word("break_end");
            if(e=="a") b.end = 0;
            else if(e=="b") b.end = 1;
            else it.fail("break_end must be a or b");
        }
        any = it.has("break_time") || it.has("break_tension");
        if(any && !(b.T > 0.0)) it.fail("break_tension must be > 0");
        return b;
    };
    // current_profile <file>: heights and velocities 'z ux uy uz' per line, linear in z, the end values outside
    auto current_profile = [&](const item &it, mooring_system &sys)
    {
        if(!it.has("current_profile"))
            return;
        std::vector<double> z;
        std::vector<Vec3> u;
        for(const auto &r : read_table(it, it.word("current_profile"), 4))
        {
            z.push_back(r[0]);
            u.push_back(Vec3(r[1], r[2], r[3]));
        }
        try {sys.set_current_profile(z, u);}
        catch(const std::exception &x) {it.fail(x.what());}
    };
    if(rocks && rock_item->has("current_profile"))
    {
        std::vector<double> z;
        std::vector<Vec3> u;
        for(const auto &r : read_table(*rock_item, rock_item->word("current_profile"), 4))
        {
            z.push_back(r[0]);
            u.push_back(Vec3(r[1], r[2], r[3]));
        }
        try {rocks->set_current_profile(z, u);}
        catch(const std::exception &x) {rock_item->fail(x.what());}
    }
    // outputs <flags>: node positions (p), segment tensions (t), curvatures (c), bending moments (m) and VIV amplitudes (v) of the dynamic line
    auto line_outputs = [&](const item &it, mooring_system &sys, int k0, int k1)
    {
        if(!it.has("outputs"))
            return;
        const std::string f = it.word("outputs");
        if(f.find_first_not_of("ptcmvs") != std::string::npos) it.fail("outputs: the flags are p (node positions), t (segment tensions), c (curvatures), m (bending moments), v (VIV amplitudes) and s (sliding on the bed)");
        for(int k=k0; k<=k1; ++k) sys.set_line_outputs(k, f);
    };
    auto build_group = [&](moor_group &g)
    {
        const item &first = *g.lines[0];
        auto sys = std::make_unique<mooring_system>(m, kin, first.vec("current", Vec3::Zero()), first.word(1));
        current_profile(first, *sys);
        if(bathy || fluid_bed)
            sys->set_seabed(bathy, fluid_bed);
        sys->set_pile(pile);
        if(under) sys->set_obstacles(std::shared_ptr<line_obstacles>(under, [](line_obstacles*){}));      // the model owns them
        std::map<std::string, int> pidx;
        // the seabed of the group: the lowest ground end of its lines
        double zsys = -1.0e30;
        bool any = false;
        for(const item *li : g.lines)
            for(const char *key : {"a", "b"})
            {
                const int i = li->find(key);
                const std::string n = li->word(i+1);
                if(!point_item.count(n) && !junction_line.count(n) && body_of(*li, n) < 0)
                {
                    const double z = li->num(i+4);
                    zsys = any ? std::min(zsys, z) : z;
                    any = true;
                }
            }
        for(const item *pi : g.points)
        {
            mooring_point_props pp;
            pp.mass = pi->get("mass", 0.0);
            pp.volume = pi->get("volume", 0.0);
            pp.CdA = pi->get("CdA", 0.0);
            pp.Ca = pi->get("Ca", 0.0);
            pp.radius = pi->get("radius", -1.0);
            pp.kb = pi->get("kb", pp.kb);
            pp.cb = pi->get("cb", pp.cb);
            pp.mu = pi->get("mu", 0.0);
            pp.v_eps = pi->get("v_eps", pp.v_eps);
            pp.mu_static = pi->get("mu_static", pp.mu_static);
            pp.ks = pi->get("ks", pp.ks);
            pp.cs = pi->get("cs", pp.cs);
            if(pp.v_eps < 0.0 || !(pp.mu_static > 0.0)) pi->fail("v_eps must be >= 0 (0: stick-slip friction), mu_static > 0");
            if(pp.mass < 0.0 || pp.volume < 0.0 || pp.CdA < 0.0) pi->fail("mass, volume and CdA must not be negative");
            const double zb = pi->has("no_seabed") ? -1.0e30 : pi->get("seabed", zsys);
            pidx[pi->word(1)] = sys->add_point(pi->word(1), pi->vec(2), pp, zb);
            if(pi->has("seabed")) sys->set_point_flat(pidx[pi->word(1)]);
        }
        double dt = 0.0, settle = 0.0;
        bool exact = false, nostatic = false;
        for(const item *li : g.lines)
        {
            const item &it = *li;
            const mooring_end ea = line_end(it, "a", pidx), eb = line_end(it, "b", pidx);
            const bool ground = (ea.body < 0 && ea.point < 0) || (eb.body < 0 && eb.point < 0);
            const double zdef = ground ? default_seabed(ea, eb) : zsys;
            const double zbed = it.has("no_seabed") ? -1.0e30 : it.get("seabed", zdef);
            if((it.vec("current", Vec3::Zero()) - first.vec("current", Vec3::Zero())).norm() > 0.0
               || (it.has("current_profile") && (!first.has("current_profile") || it.word("current_profile") != first.word("current_profile"))))
                it.fail("the lines of a mooring system take one current (that of " + first.word(1) + ")");
            std::vector<line_section> sec = sections_of(it);
            if(sec.size() > 1)
            {
                if(it.has("pretension")) it.fail("pretension: a line of one section");
                // junction points between the sections (no mass, volume or drag of their own), the sections
                // as lines '<name>.1' .. '<name>.n', the junctions '<name>.p1' ..
                auto pos = [&](const mooring_end &e) {return e.point >= 0 ? sys->point_position(e.point) : e.p;};
                {
                    std::vector<mooring_props*> ps;
                    for(line_section &q : sec) ps.push_back(&q.p);
                    slugs(it, ps);
                }
                std::vector<mooring_props> sp;
                for(const auto &q : sec) sp.push_back(q.p);
                const std::vector<Vec3> J = mooring_junctions(pos(ea), pos(eb), sp, zbed, m.gravity.norm());
                std::vector<mooring_end> ends(sec.size() + 1);
                ends[0] = ea;
                ends[sec.size()] = eb;
                for(size_t q=0; q<J.size(); ++q)
                {
                    ends[q+1].point = sys->add_point(it.word(1) + ".p" + std::to_string(q+1), J[q], mooring_point_props(), zbed);
                    pidx[it.word(1) + ".p" + std::to_string(q+1)] = ends[q+1].point;
                    if(it.has("seabed")) sys->set_point_flat(ends[q+1].point);
                }
                int first = -1, last = -1;
                for(size_t q=0; q<sec.size(); ++q)
                {
                    last = sys->add_line(m, it.word(1) + "." + std::to_string(q+1), ends[q], ends[q+1], sec[q].p, sec[q].nseg, zbed);
                    if(it.has("seabed")) sys->set_line_flat(last);
                    if(q==0) first = last;
                    // the bending of a cable goes on through the junction
                    if(q > 0 && sec[q-1].p.EI > 0.0 && sec[q].p.EI > 0.0)
                    {
                        sys->set_bend_joint(last-1, 1, last, 0);
                        sys->set_messages(msg_out);
                    }
                }
                clamps(it, *sys, first, last);
                stiffeners(it, *sys, first, last);
                line_outputs(it, *sys, first, last);
                // a failure of the line: of the section at that end (the tension: at either end)
                bool any = false;
                const mooring_break b = line_break(it, any);
                if(any)
                {
                    mooring_break ba = b, bb = b;
                    ba.end = 0;
                    bb.end = 1;
                    if(b.end != 1) {if(b.end < 0) ba.t = std::numeric_limits<double>::infinity(); sys->set_break(first, ba);}
                    if(b.end != 0) sys->set_break(last, bb);
                }
            }
            else
            {
                mooring_props p = sec.size()==1 ? sec[0].p : line_props(it);
                const int pe = pretension_end(it, ea, eb);
                auto pos = [&](const mooring_end &e) {return e.point >= 0 ? sys->point_position(e.point) : e.p;};
                pretension_length(it, p, pos(ea), pos(eb), pe, zbed);
                slugs(it, {&p});
                const int q = sys->add_line(m, it.word(1), ea, eb, p, sec.size()==1 ? sec[0].nseg : (int)it.get("nseg", 20), zbed);
                if(pe >= 0)
                {
                    if(it.has("no_static")) it.fail("pretension needs the static start (no no_static)");
                    sys->set_pretension(q, it.need("pretension"), pe);
                    sys->set_messages(msg_out);
                }
                if(it.has("seabed")) sys->set_line_flat(q);
                clamps(it, *sys, q, q);
                stiffeners(it, *sys, q, q);
                line_outputs(it, *sys, q, q);
                bool any = false;
                const mooring_break b = line_break(it, any);
                if(any) sys->set_break(q, b);
            }
            const double d = it.get("dt_line", 0.0);
            if(d > 0.0) dt = dt > 0.0 ? std::min(dt, d) : d;
            exact = exact || it.has("exact_kinematics");
            nostatic = nostatic || it.has("no_static");
            if(it.has("settle")) settle = std::max(settle, it.need("settle"));
        }
        // lines that touch or shelter each other
        for(const item &it : items)
        {
            if(it.t[0] != "line_contact") continue;
            line_contact c;
            c.name = it.word(1);
            const std::vector<std::string> na = contact_names(it, "lines"), nb = contact_names(it, "against");
            std::vector<std::pair<int, std::string>> A, B;           // line, its name in the input
            for(const item *li : g.lines)
            {
                const std::string n = li->word(1);
                bool a = false, b = false;
                for(const std::string &p : na) a = a || name_matches(p, n);
                for(const std::string &p : nb) b = b || name_matches(p, n);
                if(!a && !b) continue;
                for(int k=0; k<sys->nlines(); ++k)
                {
                    const std::string &x = sys->line_name(k);
                    if(x != n && x.rfind(n + ".", 0) != 0) continue;
                    if(a) A.push_back({k, n});
                    if(b) B.push_back({k, n});
                }
            }
            if(A.empty() && B.empty()) continue;                     // of another system
            only_known(it, {}, [&]() {std::set<std::string> s = {"lines", "against", "k", "c", "mu", "v_eps", "wake", "lift", "no_contact"};
                                      s.insert(na.begin(), na.end()); s.insert(nb.begin(), nb.end()); return s;}());
            c.touch = !it.has("no_contact");
            c.k = it.get("k", c.k);
            c.c = it.get("c", c.c);
            c.mu = it.get("mu", c.mu);
            c.v_eps = it.get("v_eps", c.v_eps);
            c.wake = it.has("wake");
            c.lift = it.get("lift", c.lift);
            if((it.has("k") && !(c.k > 0.0)) || (it.has("c") && c.c < 0.0) || c.mu < 0.0 || !(c.v_eps > 0.0) || c.lift < 0.0) it.fail("k and v_eps > 0, c, mu and lift >= 0");
            if(!c.touch && !c.wake) it.fail("no_contact without wake: nothing left");
            if(it.has("lift") && !c.wake) it.fail("lift: with wake");
            // every pair of different lines once
            for(size_t i=0; i<A.size(); ++i)
                for(size_t j=(nb.empty() ? i + 1 : 0); j<(nb.empty() ? A.size() : B.size()); ++j)
                {
                    const auto &o = nb.empty() ? A[j] : B[j];
                    const std::pair<int, int> q(std::min(A[i].first, o.first), std::max(A[i].first, o.first));
                    if(o.second != A[i].second && std::find(c.pairs.begin(), c.pairs.end(), q)==c.pairs.end()) c.pairs.push_back(q);
                }
            if(c.pairs.empty()) it.fail("a pair of different dynamic lines is needed (lines <line 1> <line 2> ... [against <line> ...])");
            sys->add_contact(c);
            sys->set_messages(msg_out);
        }
        sys->set_dt_line(dt);
        sys->set_exact_kinematics(exact);
        sys->set_static_start(!nostatic);
        if(settle > 0.0)
            settles.push_back({sys.get(), settle});
        m.add_load(std::move(sys));
        g.built = true;
    };

    // the flow of passing ships (coral_passing_ship.h): all of them in one field, for hull_flow
    auto sections_of_hull = [&](const item &it, int n) -> ship_sections
    {
        // 'mesh <file> [scale <s>]' (bow along +x, amidships at x = 0, still water level z = 0), or 'length beam draft [cb]'
        try
        {
            if(!it.has("mesh"))
                return ship_sections::simple(it.need("length"), it.need("beam"), it.need("draft"), it.get("cb", 0.8), n);
            panel_mesh pm;
            pm.append(panel_mesh::read(path(it.word("mesh"))), 0, it.get("scale", 1.0));
            ship_sections s;
            for(const auto &q : pm.sections(0, n))
            {
                s.x.push_back(q[0]);
                s.b.push_back(q[1]);
                s.S.push_back(q[3]);
                // the centroid by Morrish's rule from the fullness of the section
                s.z.push_back(q[1]*q[2] > 0.0 ? -q[2]*(1.0/6.0 + q[3]/(3.0*q[1]*q[2])) : 0.0);
                s.draft = std::max(s.draft, q[2]);
            }
            s.dx = s.x[1] - s.x[0];
            return s;
        }
        catch(const std::runtime_error &e) {it.fail(e.what());}
    };
    std::shared_ptr<passing_ship_flow> passing, passing_waves;      // without and with the waves of the case
    {
        double h = wdepth;
        for(const item &it : items)
            if(it.t[0]=="passing_ship" && it.has("depth")) h = it.need("depth");
        for(const item &it : items)
        {
            if(it.t[0] != "passing_ship") continue;
            if(!passing)
            {
                const double g = std::fabs(m.gravity(2)) > 0.0 ? std::fabs(m.gravity(2)) : 9.81;
                if(!(h > 0.0)) it.fail("the water depth is required ('depth <h>' or 'waves depth <h>')");
                passing = std::make_shared<passing_ship_flow>(h, g);
                passing_waves = std::make_shared<passing_ship_flow>(h, g, waves);
            }
            passing_ship s;
            s.name = it.word(1);
            s.hull = sections_of_hull(it, (int)it.get("stations", 40));
            const int i = it.find("from");
            if(i < 0) it.fail("'from <x> <y>' (amidships at t0) is required");
            s.p0 = Vec3(it.num(i+1), it.num(i+2), 0.0);
            s.t0 = it.get("t0", run.t_start);
            s.heading = it.get("heading", 0.0)*deg;
            s.speed = it.need("speed");
            try
            {
                passing->add_ship(s);
                passing_waves->add_ship(s);
            }
            catch(const std::exception &e) {it.fail(e.what());}
        }
        for(const item &it : items)
        {
            if(it.t[0] != "flow_wall") continue;
            if(!passing) it.fail("flow_wall goes with passing_ship");
            flow_wall w;
            w.p = Vec3(it.num(1), it.num(2), 0.0);
            const int i = it.find("normal");
            if(i < 0) it.fail("flow_wall <x> <y> normal <nx> <ny>");
            w.n = Vec3(it.num(i+1), it.num(i+2), 0.0);
            try
            {
                passing->add_wall(w);
                passing_waves->add_wall(w);
            }
            catch(const std::exception &e) {it.fail(e.what());}
        }
    }

    // pass 3: loads in file order
    std::map<std::string, const hydro_load*> hydros;
    std::map<std::string, std::shared_ptr<const hydro_db>> db_files;   // each database file read once (many boats, one hull)
    std::map<std::string, lifting_section> lift_sections;
    lifting_system *lifting[2] = {nullptr, nullptr};                     // the sails in the air, the foils in the water
    std::map<std::string, const modal_structure*> modals;               // the modal structures by name
    // the generalized modes of a line: 'mode shapes <mode_shapes.dat> <q> [nodes <prefix>]' or 'mode bending <n> <x0> <x1>
    // [axis <z>]' (coral_panel_modes.h; as in the database), the coordinates of 'modal <name>': returns the first
    // coordinate (-1 without modes)
    auto line_modes = [&](const item &it, const std::string &k, std::vector<flex_mode> &fms) -> int
    {
        for(int i=it.find("mode"); i>=0; i=it.find("mode", i+1))
        {
            const std::string kind = it.word(i+1);
            flex_mode fm;
            try
            {
                if(kind=="shapes")
                {
                    const bool pre = i+5 < (int)it.t.size() && it.is(i+4, "nodes");
                    fm = flex_mode::read(path(it.word(i+2)), (int)it.num(i+3), pre ? it.word(i+5) : std::string());
                }
                else if(kind=="bending")
                {
                    const bool ax = i+6 < (int)it.t.size() && it.is(i+5, "axis");
                    fm = flex_mode::bending((int)it.num(i+2), it.num(i+3), it.num(i+4), ax ? it.num(i+6) : 0.0);
                }
                else it.fail("mode shapes <mode_shapes.dat> <q> [nodes <prefix>] | bending <n> <x0> <x1> [axis <z>]");
            }
            catch(const std::exception &e) {it.fail(e.what());}
            fms.push_back(fm);
        }
        if(fms.empty()) return -1;
        if(!it.has("modal")) it.fail(k + " mode: 'modal <name>' (the modal structure of these modes) is required");
        const auto mo = modals.find(it.word("modal"));
        if(mo == modals.end()) it.fail("modal '" + it.word("modal") + "' is not defined before this line");
        if(mo->second->nmode() != (int)fms.size())
            it.fail("modal '" + it.word("modal") + "' has " + std::to_string(mo->second->nmode()) + " modes, the line " + std::to_string(fms.size()));
        return mo->second->coord0();
    };
    std::vector<hydro_load*> fluid_exc_auto;                           // excitation fluid without lag: one common lag
    std::vector<float_point*> floats;                                  // spring ends on floating pontoons
    std::map<std::string, std::vector<std::array<Vec3,3>>> stl_cache;  // shape: each STL file read once
    section_table sections_2d;      // section_waves, for the walls of plan_waves
    for(const item &it : items)
    {
        const std::string &k = it.t[0];
        if(k=="hydro")
        {
            const std::string name = it.word(1);
            auto db = std::make_shared<hydro_db>();
            const int ib = it.find("bodies");
            if(ib < 0) it.fail("'bodies' is required");
            std::vector<int> map;
            for(int i=ib+1; i<(int)it.t.size(); ++i)
            {
                const int b = m.find_body(it.t[i]);
                if(b < 0) break;
                it.word(i);
                map.push_back(b);
            }
            if(map.empty()) it.fail("no known body after 'bodies'");
            if(it.has("file"))
            {
                const std::string f = path(it.word("file"));
                auto &cached = db_files[f];
                if(!cached)
                {
                    auto d = std::make_shared<hydro_db>();
                    try {d->read(f);}
                    catch(const std::exception &e) {it.fail(e.what());}
                    cached = d;
                }
                *db = *cached;
            }
            else if(it.has("panel"))
            {
                // the CORAL panel solver: one 'panel <mesh>' per body, in the order of 'bodies'
                panel_mesh pm;
                int nbp = 0;
                const double heel = it.get("heel", 0.0)*M_PI/180.0;      // the database of the heeled hull
                double rise = 0.0;
                if(heel != 0.0 && (map.size() > 1 || it.has("scale") || it.has("rotz") || it.has("at") || it.word("panel") == "sphere"
                                   || it.word("panel") == "cylinder" || it.word("panel") == "box" || it.word("panel") == "wigley"))
                    it.fail("heel: one body, its whole hull as an STL file in place (no scale, rotz, at)");
                auto isnum = [&it](int i){if(i >= (int)it.t.size()) return false; char *e; std::strtod(it.t[i].c_str(), &e); return *e == 0;};
                for(int i=it.find("panel"); i>=0; i=it.find("panel", i+1))
                {
                    if(nbp >= (int)map.size()) it.fail("more 'panel' meshes than bodies");
                    const std::string sh = it.word(i+1);
                    int j = i+2;
                    panel_mesh one;
                    if(sh=="sphere") {one = panel_mesh::sphere(it.num(j), 0.0, (int)it.num(j+1), (int)it.num(j+2)); j += 3;}
                    else if(sh=="cylinder") {one = panel_mesh::cylinder(it.num(j), it.num(j+1), (int)it.num(j+2), (int)it.num(j+3), (int)it.num(j+4)); j += 5;}
                    else if(sh=="box") {one = panel_mesh::box(it.num(j), it.num(j+1), it.num(j+2), (int)it.num(j+3), (int)it.num(j+4), (int)it.num(j+5)); j += 6;}
                    else if(sh=="wigley") {one = panel_mesh::wigley(it.num(j), it.num(j+1), it.num(j+2), (int)it.num(j+3), (int)it.num(j+4), 0.0, 0.0, 0, true); j += 5;}
                    else
                    {
                        try
                        {
                            const std::string ext = sh.size() > 4 ? sh.substr(sh.size() - 4) : "";
                            if(heel == 0.0) one = panel_mesh::read(path(sh), true);   // (cut_warped)
                            else if(ext == ".stl" || ext == ".STL")
                                one = panel_mesh::below_water(panel_mesh::heeled(panel_mesh::stl_triangles(path(sh)), m.body(map[0]).x, heel, rise));
                            else throw std::runtime_error("heel needs the whole hull as an STL file");
                        }
                        catch(const std::exception &e) {it.fail(e.what());}
                    }
                    double sc = 1.0, rz = 0.0;
                    Vec3 at = Vec3::Zero();
                    for(bool more = true; more && j < (int)it.t.size(); )
                    {
                        if(it.is(j, "at")) {at = it.vec(j+1); j += 4;}
                        else if(it.is(j, "rotz")) {rz = it.num(j+1)*M_PI/180.0; j += 2;}
                        else if(it.is(j, "scale")) {sc = it.num(j+1); j += 2;}
                        else more = false;
                    }
                    pm.append(one, nbp, sc, rz, at);
                    ++nbp;
                }
                if(nbp != (int)map.size()) it.fail("one 'panel <mesh>' per body is required");
                panel_options po;
                po.rho = rho;
                po.g = std::fabs(m.gravity(2));
                po.depth = it.get("depth", waves ? waves->depth() : wdepth);
                const int ifr = it.find("frequencies");
                if(ifr < 0) it.fail("'frequencies <w_min> <w_max> <n>' is required with 'panel'");
                const double w0 = it.num(ifr+1), w1 = it.num(ifr+2);
                const int nw = (int)it.num(ifr+3);
                if(!(w0 > 0.0) || w1 < w0 || nw < 1) it.fail("frequencies: 0 < w_min <= w_max, n >= 1");
                for(int k=0; k<nw; ++k) po.w.push_back(nw == 1 ? w0 : w0 + (w1 - w0)*k/(nw - 1));
                const int ih = it.find("headings");
                if(ih >= 0) for(int k=ih+1; isnum(k); ++k) po.beta.push_back(it.num(k)*M_PI/180.0);
                // ascending, as the interpolation between them needs it
                std::sort(po.beta.begin(), po.beta.end());
                for(size_t k=1; k<po.beta.size(); ++k) if(po.beta[k] - po.beta[k-1] < 1.0e-9) it.fail("headings: a heading twice");
                // the linear systems: dense LU or iterative (hierarchical matrices with ACA, GMRES)
                if(it.has("solver"))
                {
                    const std::string sw = it.word("solver");
                    if(sw=="dense") po.solver = 0;
                    else if(sw=="iterative") po.solver = 1;
                    else it.fail("solver: dense or iterative");
                }
                po.aca_eps = it.get("aca_eps", po.aca_eps);
                po.aca_eta = it.get("aca_eta", po.aca_eta);
                po.aca_leaf = (int)it.get("aca_leaf", po.aca_leaf);
                po.gmres_tol = it.get("gmres_tol", po.gmres_tol);
                po.gmres_restart = (int)it.get("gmres_restart", po.gmres_restart);
                po.gmres_maxit = (int)it.get("gmres_maxit", po.gmres_maxit);
                if(!(po.aca_eps > 0.0) || !(po.aca_eta > 0.0) || po.aca_leaf < 1 || !(po.gmres_tol > 0.0) || po.gmres_restart < 1
                   || po.gmres_maxit < 1)
                    it.fail("aca_eps, aca_eta, gmres_tol: positive; aca_leaf, gmres_restart, gmres_maxit: at least 1");
                for(int i=0; i<(int)map.size(); ++i)
                {
                    po.name.push_back(m.body(map[i]).name);
                    po.ref.push_back(m.body(map[i]).x + Vec3(0.0, 0.0, rise));
                }
                for(int i=it.find("ref"); i>=0; i=it.find("ref", i+1))
                {
                    const int b = (int)it.num(i+1) - 1;
                    if(b < 0 || b >= (int)map.size()) it.fail("ref: body index out of range");
                    po.ref[b] = it.vec(i+2);
                }
                // mean drift: the body held fixed or free (its mass, centre of gravity and inertia from the model)
                const int idr = it.find("drift");
                if(idr >= 0)
                {
                    const std::string dm = it.word(idr+1);
                    if(dm=="fixed") po.drift = 1;
                    else if(dm=="free") po.drift = 2;
                    else it.fail("drift fixed|free");
                    if(it.has("drift_method"))
                    {
                        const std::string mm = it.word("drift_method");
                        if(mm=="far") po.drift_method = 0;
                        else if(mm=="near") po.drift_method = 1;
                        else if(mm=="both") po.drift_method = 2;
                        else if(mm=="control") po.drift_method = 3;
                        else if(mm=="all") po.drift_method = 4;
                        else it.fail("drift_method far|near|both|control|all");
                    }
                    else if(map.size() > 1)
                        po.drift_method = 3;            // several bodies: the control surface about each
                    po.qtf = it.has("qtf") || it.has("qtf_potential");
                    po.qtf_potential = it.has("qtf_potential");
                    po.qtf_dw = it.get("qtf_dw", po.qtf_dw);
                    po.qtf_sum = it.get("qtf_sum", 0.0);
                    if(po.qtf_sum > 0.0) po.qtf = true;
                    {
                        const int i = it.find("qtf_fs");
                        if(i >= 0) {po.qtf_fs_radius = it.num(i+1); po.qtf_fs_ds = it.num(i+2);}
                        if(po.qtf_fs_radius <= 1.0) it.fail("qtf_fs: the radius factor must be > 1");
                    }
                    po.qtf_fs_far = !it.has("qtf_fs_direct");
                    po.qtf_band = it.get("qtf_band", 0.0);
                    if(it.has("qtf_heading_band"))
                    {
                        po.qtf_heading_band = it.get("qtf_heading_band", 0.0)*M_PI/180.0;
                        if(po.qtf_heading_band < 0.0) it.fail("qtf_heading_band: the angle must be >= 0");
                    }
                    po.interaction = it.has("interaction");
                    po.interaction_dw = it.get("interaction_dw", 0.0);
                    if(po.interaction_dw > 0.0) po.interaction = true;
                    if(po.interaction && po.drift_method != 1 && po.drift > 0) po.drift_method = 1;   // near field only
                    if(it.has("drift_control"))
                    {
                        po.drift_control = it.need("drift_control");
                        if(po.drift_control <= 1.0) it.fail("drift_control: the factor must be > 1");
                    }
                    const int nd = 6*(int)map.size();
                    for(int i=0; i<(int)map.size(); ++i)
                    {
                        const rigid_body &b = m.body(map[i]);
                        po.mass.push_back(b.mass);
                        po.cog.push_back(b.x);
                        po.inertia.push_back(b.R*b.inertia*b.R.transpose());
                    }
                    // the mass properties of the whole floating system (e.g. platform, tower and RNA as separate bodies)
                    for(int i=it.find("drift_mass"); i>=0; i=it.find("drift_mass", i+1))
                    {
                        const int b = (int)it.num(i+1) - 1;
                        if(b < 0 || b >= (int)map.size()) it.fail("drift_mass: body index out of range");
                        po.mass[b] = it.num(i+2);
                        po.cog[b] = it.vec(i+3);
                        po.inertia[b] = it.vec(i+6).asDiagonal();
                    }
                    for(int i=it.find("drift_stiffness"); i>=0; i=it.find("drift_stiffness", i+1))
                    {
                        if(po.c_ext.size()==0) po.c_ext = MatX::Zero(nd, nd);
                        const int d = (int)it.num(i+1) - 1;
                        if(d < 0 || d >= nd) it.fail("drift_stiffness mode out of range");
                        po.c_ext(d,d) = it.num(i+2);
                    }
                    for(int i=it.find("damping"); i>=0; i=it.find("damping", i+1))
                    {
                        if(po.b_ext.size()==0) po.b_ext = MatX::Zero(nd, nd);
                        const int d = (int)it.num(i+1) - 1;
                        if(d < 0 || d >= nd) it.fail("damping mode out of range");
                        po.b_ext(d,d) = it.num(i+2);
                    }
                }
                // generalized modes (coral_panel_modes.h): 'mode <body> shapes <mode_shapes.dat> <q> [nodes <prefix>]', the mode q
                // of a linear analysis, or 'mode <body> bending <n> <x0> <x1> [axis <z>]', a uniform free-free beam's
                for(int i=it.find("mode"); i>=0; i=it.find("mode", i+1))
                {
                    const int b = (int)it.num(i+1) - 1;
                    if(b < 0 || b >= (int)map.size()) it.fail("mode: body index out of range");
                    const std::string kind = it.word(i+2);
                    flex_mode fm;
                    try
                    {
                        if(kind=="shapes")
                        {
                            const bool pre = i+6 < (int)it.t.size() && it.is(i+5, "nodes");
                            fm = flex_mode::read(path(it.word(i+3)), (int)it.num(i+4), pre ? it.word(i+6) : std::string());
                        }
                        else if(kind=="bending")
                        {
                            const bool ax = i+7 < (int)it.t.size() && it.is(i+6, "axis");
                            fm = flex_mode::bending((int)it.num(i+3), it.num(i+4), it.num(i+5), ax ? it.num(i+7) : 0.0);
                        }
                        else it.fail("mode <body> shapes <mode_shapes.dat> <q> [nodes <prefix>] | bending <n> <x0> <x1> [axis <z>]");
                    }
                    catch(const std::exception &e) {it.fail(e.what());}
                    fm.body = b;
                    fm.name = "mode" + std::to_string(po.modes.size() + 1);
                    po.modes.push_back(fm);
                }
                // 'mode_weight <mass> <zg>': the weight of the flexible body, uniform along it: the stiffness of the still-water
                // loads on the modes (flex_geometric)
                if(it.has("mode_weight"))
                {
                    const int i = it.find("mode_weight");
                    po.mode_mass = it.num(i+1); po.mode_zg = it.num(i+2);
                    if(!(po.mode_mass > 0.0) || po.modes.empty()) it.fail("mode_weight <mass> <zg>: a positive mass, with modes");
                }
                // the damping lids between the hulls: 'gap_lid <x0> <x1> <y0> <y1> <epsilon> [<nx> <ny>]'
                struct gap_rect {double r[5]; int nx = 0, ny = 0;};
                std::vector<gap_rect> gaps;
                for(int i=it.find("gap_lid"); i>=0; i=it.find("gap_lid", i+1))
                {
                    gap_rect q;
                    for(int j=0; j<5; ++j) q.r[j] = it.num(i+1+j);
                    if(isnum(i+6)) {q.nx = (int)it.num(i+6); q.ny = (int)it.num(i+7);}
                    gaps.push_back(q);
                }
                // the surface fitted between bodies does not go with a damping patch of eps > 0 (below): pressure integration,
                // unless drift_control asks for the control surface
                if(po.drift > 0 && !it.has("drift_method") && !it.has("drift_control") && map.size() > 1)
                    for(int i=it.find("fs_damping"); i>=0; i=it.find("fs_damping", i+1))
                        if(it.num(i+1) > 0.0) po.drift_method = 1;
                if(it.has("gap_elevation") && gaps.empty()) it.fail("gap_elevation needs a gap_lid (epsilon 0: no damping)");
                // before the solution, the words of its output and of the hydro load below
                it.finish({"quay", "lid", "fs_damping", "ref", "volume", "damping", "drag", "current", "memory", "taper", "fit_restoring", "state_space", "no_radiation",
                           "no_excitation", "no_hydrostatics", "no_buoyancy", "drift_damping", "sum_frequency", "fluid", "heading", "harmonics", "lag",
                           "sample_depth", "stencil", "kernel_dt", "kernel_tol", "kernel_modes", "kernel_wmax", "drift_tau", "course",
                           "displaced_excitation", "ship_axes", "line"},
                          {"elevation", "vtk", "gap_elevation", "save", "slow_drift", "excitation", "modal"});
                if(check_only) continue;  // the mesh read; no database solved, no hydro load
                // beside a solid quay along x at y = quay (coral_panel_quay.h)
                const bool quay = it.has("quay");
                if(quay && (it.has("fs_damping") || it.has("elevation"))) it.fail("quay: not with fs_damping or elevation");
                if(!gaps.empty() && it.has("fs_damping")) it.fail("gap_lid and fs_damping: one of the two");
                if(it.has("lid") && !quay) pm.add_lid();
                // 'fs_damping <eps> <x0> <x1> <y0> <y1> <h>': the free surface damped on a rectangle (cells of h; the gap
                // between two hulls); 'elevation <file> <x> <y> [<x> <y> ...]': the elevation at points
                for(int i=it.find("fs_damping"); i>=0; i=it.find("fs_damping", i+1))
                {
                    po.fs_damping = it.num(i+1);
                    int nd = 0;
                    try {nd = pm.add_damping(it.num(i+2), it.num(i+3), it.num(i+4), it.num(i+5), it.num(i+6));}
                    catch(const std::exception &e) {it.fail(e.what());}
                    if(nd < 1) it.fail("fs_damping <eps> <x0> <x1> <y0> <y1> <h>: no free surface in the rectangle");
                }
                const int iel = it.find("elevation");
                if(iel >= 0)
                {
                    for(int i=iel+2; isnum(i) && isnum(i+1); i+=2) po.probes.push_back(Vec3(it.num(i), it.num(i+1), 0.0));
                    if(po.probes.empty()) it.fail("elevation <file> <x> <y> [<x> <y> ...]");
                }
                std::vector<Eigen::MatrixXcd> probe_eta;
                try
                {
                    for(const gap_rect &q : gaps)
                        if(pm.add_gap_lid(q.r[0], q.r[1], q.r[2], q.r[3], q.r[4], q.nx, q.ny) == 0)
                            throw std::runtime_error("gap_lid: no free surface in this rectangle");
                    if(it.has("vtk")) pm.write_vtk(path(it.word("vtk")));
                    if(quay)
                        *db = solve_beside_quay(pm, po, it.need("quay"), it.has("lid"), it.has("gap_elevation") ? path(it.word("gap_elevation")) : "");
                    else
                    {
                        panel_solver ps(pm, po);
                        *db = ps.solve();
                        probe_eta = ps.probe_eta;
                        if(it.has("gap_elevation")) ps.write_gap(path(it.word("gap_elevation")));
                    }
                }
                catch(const std::exception &e) {it.fail(e.what());}
                if(iel >= 0)
                {
                    // per frequency and point: x, y, then re, im of the elevation per unit wave amplitude for each
                    // heading (bodies fixed), then per unit displacement of each mode (radiation); exp(i w t)
                    std::ofstream f(path(it.word(iel+1)));
                    f.precision(10);
                    f << "# elevation at points (REEF3D::CORAL panel solver), exp(i w t): x y, re im per heading (fixed bodies, per unit\n"
                      << "# wave amplitude), re im per mode (radiation, per unit displacement); fs_damping " << po.fs_damping << "\n";
                    const int nrad = db->ndof();
                    for(int kf=0; kf<(int)probe_eta.size(); ++kf)
                    {
                        f << "frequency " << kf+1 << "   # w = " << db->w[kf] << " rad/s\n";
                        const Eigen::MatrixXcd &e = probe_eta[kf];
                        for(int a=0; a<(int)po.probes.size(); ++a)
                        {
                            f << po.probes[a](0) << " " << po.probes[a](1);
                            for(int c=nrad; c<(int)e.cols(); ++c) f << " " << e(a,c).real() << " " << e(a,c).imag();
                            for(int c=0; c<nrad; ++c) f << " " << e(a,c).real() << " " << e(a,c).imag();
                            f << "\n";
                        }
                    }
                }
                if(heel != 0.0) db->body[0].ref.z() -= rise;       // a point of the body: her centre of gravity upright
                if(it.has("save")) db->write(path(it.word("save")));
            }
            else if(it.has("wamit"))
                db->read_wamit(path(it.word("wamit")), (int)map.size(), it.need("ulen"), rho, std::fabs(m.gravity(2)), waves ? waves->depth() : -1.0);
            else
                it.fail("'file', 'wamit' or 'panel' is required");
            // a database placed: its frame turned by rotz about z and moved by at (file and wamit; panel meshes have their own
            // 'at' and 'rotz')
            if(!it.has("panel") && (it.has("at") || it.has("rotz")))
            {
                const Vec3 at = it.has("at") ? it.vec(it.find("at") + 1) : Vec3::Zero();
                const double rz = it.get("rotz", 0.0)*M_PI/180.0;
                if(std::fabs(at(2)) > 0.0) it.fail("at: the database moves horizontally only (z = 0)");
                *db = db->placed(at, rz);
            }
            // the database of another depth than the waves': said, not refused (deep-water databases in deep enough water)
            if(it.has("file") && waves)
            {
                const double hd = db->depth > 0.0 ? db->depth : 0.0, hw = waves->depth() > 0.0 ? waves->depth() : 0.0;
                if(std::fabs(hd - hw) > 0.01*std::max(hd, hw))
                    std::printf("hydro: note: the database is of depth %.4g m, the waves of %.4g m (0: deep water)\n", hd, hw);
            }
            if(db->nbody() != (int)map.size())
                it.fail("the database has " + std::to_string(db->nbody()) + " bodies, 'bodies' lists " + std::to_string(map.size()));
            for(int i=it.find("volume"); i>=0; i=it.find("volume", i+1))
                db->body.at((int)it.num(i+1) - 1).volume = it.num(i+2);
            for(int i=it.find("ref"); i>=0; i=it.find("ref", i+1))
                db->body.at((int)it.num(i+1) - 1).ref = it.vec(i+2);
            hydro_settings s;
            s.state_space = it.has("state_space");
            s.radiation = !it.has("no_radiation");
            s.excitation = !it.has("no_excitation");
            s.displaced_excitation = it.has("displaced_excitation");
            s.hydrostatics = !it.has("no_hydrostatics");
            s.buoyancy = !it.has("no_buoyancy");
            if(it.has("slow_drift"))
            {
                const std::string sd = it.word("slow_drift");
                if(sd=="mean") s.drift = 1;
                else if(sd=="newman") s.drift = 2;
                else if(sd=="qtf") s.drift = 3;
                else if(sd=="qtf_mean") s.drift = 4;
                else it.fail("slow_drift mean|newman|qtf|qtf_mean");
                if(!db->has_drift) it.fail("slow_drift: the database has no drift forces ('drift fixed|free' with 'panel', or a database with drift)");
                if(s.drift >= 3 && !db->has_qtf) it.fail("slow_drift qtf: the database has no QTF ('qtf' with 'panel ... drift', or WAMIT .12d)");
            }
            s.drift_damping = it.has("drift_damping");
            s.sum_frequency = it.has("sum_frequency");
            s.ship_axes = it.has("ship_axes");
            {
                const int ic = it.find("current");
                if(ic >= 0)
                {
                    const double U = it.num(ic+1), dir = it.num(ic+2)*M_PI/180.0;
                    s.current = Vec3(U*std::cos(dir), U*std::sin(dir), 0.0);
                    s.drift_damping = true;
                }
            }
            if(s.sum_frequency && !db->has_qtf_sum) it.fail("sum_frequency: the database has no sum-frequency QTF ('qtf_sum' with 'panel', or WAMIT .12s)");
            if(s.drift_damping && !db->has_drift) it.fail("drift_damping: the database has no drift forces");
            const int im = it.find("memory");
            if(im >= 0) {s.t_memory = it.num(im+1); s.dt_memory = it.num(im+2);}
            s.taper_memory = it.has("taper");
            {
                const int ifr = it.find("fit_restoring");
                if(ifr >= 0)
                {
                    if(!db->has_speed()) it.fail("fit_restoring: for a database at forward speed");
                    s.fit_restoring = it.num(ifr+1);
                    if(s.fit_restoring != 0.0 && !(s.fit_restoring > 0.25)) it.fail("fit_restoring <tau_min>: tau_min above 1/4, or 0 for the database's C_speed");
                    s.fit_restoring_required = s.fit_restoring > 0.0;
                }
            }
            const int nd = db->ndof();
            for(int i=it.find("damping"); i>=0; i=it.find("damping", i+1))
            {
                if(s.linear_damping.size()==0) s.linear_damping = MatX::Zero(nd, nd);
                const int d = (int)it.num(i+1) - 1;
                if(d < 0 || d >= nd) it.fail("damping mode out of range");
                s.linear_damping(d,d) = it.num(i+2);
            }
            for(int i=it.find("drag"); i>=0; i=it.find("drag", i+1))
            {
                if(s.quadratic_drag.size()==0) s.quadratic_drag = MatX::Zero(nd, nd);
                const int d = (int)it.num(i+1) - 1;
                if(d < 0 || d >= nd) it.fail("drag mode out of range");
                s.quadratic_drag(d,d) = it.num(i+2);
            }
            // the excitation from a wave field known at points: the sampled fluid (fluid_kinematics), else CORAL's waves
            const int ie = it.find("excitation");
            const bool fluid_exc = ie >= 0 && ie + 1 < (int)it.t.size() && it.is(ie+1, "fluid");
            fluid_excitation_settings fes;
            if(fluid_exc)
            {
                if(s.sum_frequency || s.drift_damping || (s.drift && s.drift != 2))
                    it.fail("excitation fluid: of the drift forces only slow_drift newman (from the sampled waves); slow_drift mean, qtf, "
                            "qtf_mean, sum_frequency and drift_damping need CORAL's own wave components");
                if(!fluid_kin && !waves) it.fail("excitation fluid needs fluid_kinematics (the resolved fluid) or waves");
                if(it.has("heading")) {fes.harmonics = 0; fes.heading = it.need("heading")*M_PI/180.0;}
                if(it.has("harmonics"))
                {
                    if(fes.harmonics == 0) it.fail("heading and harmonics exclude each other");
                    fes.harmonics = (int)it.need("harmonics");
                    if(fes.harmonics < 1 || fes.harmonics > 2) it.fail("harmonics 1 or 2");
                }
                if(it.has("line"))
                {
                    if(it.has("heading") || it.has("harmonics")) it.fail("line excludes heading and harmonics");
                    // line <L> <n> [<deg>]: the direction in the database's frame, turned with it (rotz)
                    const int il = it.find("line");
                    fes.line_length = it.num(il+1);
                    fes.line = (int)it.num(il+2);
                    double a = 0.0;
                    if(il + 3 < (int)it.t.size())
                    {
                        char *e; const double v = std::strtod(it.t[il+3].c_str(), &e);
                        if(*e == 0) a = v;
                    }
                    if(fes.line < 3 || fes.line%2 == 0 || !(fes.line_length > 0.0)) it.fail("line <length> <number of points, odd, >= 3> [<deg>]");
                    fes.line_angle = (a + (it.has("panel") ? 0.0 : it.get("rotz", 0.0)))*M_PI/180.0;
                }
                fes.lag = it.get("lag", -1.0);
                fes.z_sample = it.get("sample_depth", fes.z_sample);
                fes.spacing = it.get("stencil", fes.spacing);
                fes.dt = it.get("kernel_dt", fes.dt);
                fes.tol = it.get("kernel_tol", fes.tol);
                {
                    // kernel_modes <list of 1 - 6>: the modes whose kernels set tau_c (and with it the lag); those the
                    // joints hold (roll of a ship free in heave and pitch) need not lengthen it
                    const int ikm = it.find("kernel_modes");
                    if(ikm >= 0)
                    {
                        for(int d=0; d<6; ++d) fes.tauc_modes[d] = false;
                        int nm = 0;
                        auto isn = [&it](int j){if(j >= (int)it.t.size()) return false; char *e; std::strtod(it.t[j].c_str(), &e); return *e == 0;};
                        for(int q=ikm+1; isn(q); ++q)
                        {
                            const int d = (int)it.num(q);
                            if(d < 1 || d > 6) it.fail("kernel_modes: modes 1 - 6");
                            fes.tauc_modes[d-1] = true; ++nm;
                        }
                        if(nm == 0) it.fail("kernel_modes <list of modes 1 - 6>");
                    }
                }
                fes.w_max = it.get("kernel_wmax", 0.0);
                fes.drift_tau = it.get("drift_tau", 0.0);
                fes.course = it.get("course", 0.0)*M_PI/180.0;
                if(it.has("course") && !db->has_speed()) it.fail("course: a forward-speed database (seakeeping ... database)");
                if(fes.drift_tau < 0.0) it.fail("drift_tau >= 0");
            }
            // generalized modes of the database: the coordinates of a modal structure ('modal <name>', defined before)
            int coord0 = -1;
            if(db->nmode() > 0)
            {
                if(!it.has("modal")) it.fail("the database has " + std::to_string(db->nmode()) + " generalized modes: 'modal <name>' (a modal structure) is required");
                const auto mo = modals.find(it.word("modal"));
                if(mo == modals.end()) it.fail("modal '" + it.word("modal") + "' is not defined before this line");
                if(mo->second->nmode() != db->nmode())
                    it.fail("modal '" + it.word("modal") + "' has " + std::to_string(mo->second->nmode()) + " modes, the database " + std::to_string(db->nmode()));
                coord0 = mo->second->coord0();
            }
            else if(it.has("modal")) it.fail("modal: the database has no generalized modes");
            if(s.ship_axes && (map.size() != 1 || db->nmode() > 0 || db->has_speed() || s.drift >= 3 || s.drift_damping || s.sum_frequency
                               || s.displaced_excitation || fluid_exc))
                it.fail("ship_axes: one rigid body without forward speed; slow_drift mean or newman; not with current, drift_damping, "
                        "sum_frequency, displaced_excitation (ship_axes has the waves at her place already) or excitation fluid");
            hydro_load &hl = static_cast<hydro_load&>(m.add_load(std::make_unique<hydro_load>(m, db, map, waves, s, name, coord0)));
            if(fluid_exc)
            {
                try {hl.use_fluid_excitation(fluid_kin ? std::shared_ptr<const wave_kinematics>(fluid_kin) : std::shared_ptr<const wave_kinematics>(waves), fes);}
                catch(const std::exception &e) {it.fail(e.what());}
                (*msg_out) << "CORAL: hydro " << name << ": excitation from the " << (fluid_kin ? "sampled fluid" : "waves at points")
                          << ": " << hl.fluid()->summary() << std::endl;
                if(fes.lag < 0.0)
                    fluid_exc_auto.push_back(&hl);
            }
            hydros[name] = &hl;
        }
        else if(k=="pto")
        {
            const std::string name = it.word(1);
            const bool link = !it.has("joint");
            const std::string jn = link ? std::string() : it.word("joint");
            if(!link && !joints.count(jn)) it.fail("unknown joint '" + jn + "'");
            const bool rot = it.has("rotational");
            if(link && rot) it.fail("a link PTO (a ... b ...) acts along the line, 'rotational' needs a joint");
            pto_settings s;
            s.k = it.get("k", 0.0);
            s.c = it.get("c", 0.0);
            s.q0 = it.get("q0", 0.0);
            s.F0 = it.get("F0", 0.0);
            s.coulomb = it.get("coulomb", 0.0);
            s.v_eps = it.get("v_eps", s.v_eps);
            s.c_loss = it.get("c_loss", 0.0);
            s.coulomb_loss = it.get("coulomb_loss", 0.0);
            if(s.c_loss < 0.0 || s.coulomb_loss < 0.0) it.fail("c_loss and coulomb_loss must be >= 0");
            s.F_max = it.get("F_max", 0.0);
            s.P_max = it.get("P_max", 0.0);
            const int is = it.find("stops");
            if(is >= 0)
            {
                s.q_min = it.num(is+1);
                s.q_max = it.num(is+2);
                s.k_stop = it.num(is+3);
                if(is+4 < (int)it.t.size()) {try {s.c_stop = std::stod(it.t[is+4]);} catch(...) {}}
            }
            const int il = it.find("latching");
            if(il >= 0)
            {
                s.control = pto_control::latching;
                s.t_hold = it.num(il+1);
                s.c_latch = it.num(il+2);
                if(il+3 < (int)it.t.size()) {try {s.k_latch = std::stod(it.t[il+3]);} catch(...) {}}
            }
            const int idc = it.find("declutching");
            if(idc >= 0) {s.control = pto_control::declutching; s.t_hold = it.num(idc+1);}

            // generator: electrical power of the direct drive or of the hydraulic motor's shaft
            generator_settings gs;
            bool has_gen = false;
            const int ig = it.find("generator");
            if(ig >= 0)
            {
                has_gen = true;
                const std::string kind = it.word(ig+1);
                if(kind == "ideal")
                {
                    gs.kind = generator_kind::ideal;
                    gs.eta = it.get("eta", 1.0);
                }
                else if(kind == "map")
                {
                    std::string msg;
                    if(!generator_model::read_map(path(it.word(ig+2)), gs, msg)) it.fail(msg);
                }
                else if(kind == "pmsg")
                {
                    gs.kind = generator_kind::pmsg;
                    gs.kt = it.need("kt");
                    gs.R = it.get("R", 0.0);
                    gs.k_fe = it.get("k_fe", 0.0);
                }
                else
                    it.fail("generator ideal | map <file> | pmsg kt <kt> R <R> expected");
                gs.ratio = it.get("ratio", 1.0);
                gs.eta_gear = it.get("eta_gear", 1.0);
                gs.eta_conv = it.get("eta_conv", 1.0);
                const std::string msg = generator_model(gs).check();
                if(!msg.empty()) it.fail("generator: " + msg);
            }

            // hydraulic PTO (cylinder, check valves, accumulators, motor)
            if(it.has("hydraulic"))
            {
                hydraulic_settings h;
                h.A_a = it.need("A_a");
                h.A_b = it.get("A_b", h.A_a);
                h.V_a0 = it.need("V_a0");
                h.V_b0 = it.get("V_b0", h.V_a0);
                h.beta = it.get("beta", h.beta);
                h.rho = it.get("rho_oil", h.rho);
                h.Cd = it.get("Cd", h.Cd);
                h.A_v = it.need("A_v");
                h.dp_crack = it.get("dp_crack", h.dp_crack);
                h.dp_open = it.get("dp_open", h.dp_open);
                h.V_hp = it.need("V_hp");
                h.p_hp_pre = it.need("p_hp_pre");
                h.p_hp0 = it.get("p_hp0", h.p_hp_pre);
                h.V_lp = it.need("V_lp");
                h.p_lp_pre = it.need("p_lp_pre");
                h.p_lp0 = it.get("p_lp0", h.p_lp_pre);
                h.kappa = it.get("kappa", h.kappa);
                h.D = it.need("D");
                h.C_leak = it.get("C_leak", 0.0);
                h.eta_m = it.get("eta_m", 1.0);
                h.J = it.need("J");
                h.c_w = it.get("c_w", 0.0);
                h.w0 = it.get("w0", 0.0);
                h.b_gen = it.need("b_gen");
                h.T_max = it.get("T_max", 0.0);
                h.p_relief = it.get("p_relief", 0.0);
                h.K_r = it.get("K_r", 0.0);
                if(h.K_r > 0.0 && h.p_relief <= 0.0) it.fail("the relief valve needs p_relief > 0");
                h.dt_sub = it.get("dt_sub", h.dt_sub);
                h.has_gen = has_gen;
                h.gen = gs;
                const std::string msg = h.check();
                if(!msg.empty()) it.fail("hydraulic: " + msg);
                s.has_hydraulic = true;
                s.hydraulic = h;
            }
            else if(has_gen)
            {
                s.has_generator = true;
                s.generator = gs;
            }

            // the single-DOF plant along the PTO for tuning and MPC: mass, and the hydrodynamics of a
            // database mode (hydro <name> mode <i>) or a table w A B (tune)
            auto plant_mass = [&]() -> double
            {
                if(it.has("mass")) return it.need("mass");
                if(link || rot) it.fail("'mass' (mass or inertia along the PTO) is required for a link or rotational PTO");
                const int b = joints[jn]->body_b;
                if(b < 0) it.fail("'mass' is required (body b of the joint is the ground)");
                return m.bodies[b].mass;
            };
            const hydro_load *hl = nullptr;
            int mode = -1;
            if(it.has("hydro"))
            {
                const std::string hn = it.word("hydro");
                if(!hydros.count(hn)) it.fail("unknown hydro '" + hn + "' (the hydro line must come first)");
                hl = hydros[hn];
                mode = (int)it.need("mode") - 1;
                if(mode < 0 || mode >= hl->database().ndof()) it.fail("mode out of range of the database");
            }

            // tuned passive or reactive gains at the period T
            const int itn = it.find("tune");
            if(itn >= 0)
            {
                const std::string how = it.word(itn+1);
                if(how != "passive" && how != "reactive") it.fail("tune passive | reactive expected");
                const double T = it.need("T");
                if(T <= 0.0) it.fail("the period T must be positive");
                const double w = 2.0*M_PI/T, mass = plant_mass();
                double A = 0.0, B = 0.0, C = 0.0;
                if(it.has("table"))
                {
                    pto_hydro_table tab;
                    if(!tab.read(path(it.word("table")))) it.fail("cannot read the table w A B '" + it.word("table") + "'");
                    A = tab.A(w);
                    B = tab.B(w);
                    C = it.need("C");
                }
                else if(hl)
                {
                    A = hl->database().added_mass(w)(mode, mode);
                    B = hl->database().damping(w)(mode, mode);
                    C = it.get("C", hl->database().C(mode, mode));
                }
                else
                    it.fail("tune needs 'table <file>' or 'hydro <name> mode <i>'");
                const double Bl = s.c_loss;
                if(how == "passive")
                    s.c = pto_bopt(w, mass, A, B, C, Bl);
                else
                    pto_reactive(w, mass, A, B, C, Bl, s.k, s.c);
            }

            const int isch = it.find("schedule"), iu = it.find("user"), impc = it.find("mpc");
            if((isch >= 0) + (iu >= 0) + (impc >= 0) > 1) it.fail("one of schedule, user, mpc");
            if((isch >= 0 || iu >= 0 || impc >= 0) && (s.control != pto_control::passive))
                it.fail("schedule, user and mpc set the generator force: not with latching or declutching");
            s.commanded = (isch >= 0 || iu >= 0 || impc >= 0);

            pto_load *pl = nullptr;
            if(link)
            {
                const int ia = it.find("a"), ib = it.find("b");
                if(ia < 0 || ib < 0) it.fail("'joint <joint>' or 'a <body> <x y z> b <body> <x y z>' is required");
                const int a = body_of(it, it.word(ia+1)), b = body_of(it, it.word(ib+1));
                const Vec3 pa = it.vec(ia+2), pb = it.vec(ib+2);
                if((pb - pa).norm() < 1.0e-9) it.fail("the two points of a link PTO must not coincide");
                pl = &static_cast<pto_load&>(m.add_load(std::make_unique<pto_load>(m, a, pa, b, pb, s, name)));
            }
            else
                pl = &static_cast<pto_load&>(m.add_load(std::make_unique<pto_load>(*joints[jn], rot, s, name)));

            if(isch >= 0)
            {
                std::vector<double> t, kk, cc, F0;
                std::string msg;
                if(!pto_ctrl_schedule::read(path(it.word(isch+1)), t, kk, cc, F0, msg)) it.fail(msg);
                pl->add_controller(std::make_unique<pto_ctrl_schedule>(t, kk, cc, F0));
            }
            if(iu >= 0)
            {
                std::vector<double> par;
                const int ip = it.find("params");
                if(ip >= 0)
                {
                    const int n = (int)it.num(ip+1);
                    for(int q=0; q<n; ++q) par.push_back(it.num(ip+2+q));
                }
                try
                {
                    pl->add_controller(std::make_unique<pto_ctrl_user>(path(it.word(iu+1)), par, it.get("period", 0.0), s.k, s.c, s.F0));
                }
                catch(const std::exception &e) {it.fail(e.what());}
            }
            if(impc >= 0)
            {
                mpc_settings ms;
                ms.Tc = it.need("Tc");
                ms.N = (int)it.get("N", 40.0);
                ms.r = it.get("r", 0.0);
                ms.F_max = s.F_max;
                ms.q_max = it.get("q_max", 0.0);
                ms.w_q = it.get("w_q", 0.0);
                mpc_model mm;
                mm.m = plant_mass();
                mm.B = it.get("B", 0.0) + s.c_loss;
                if(hl)
                {
                    const hydro_db &db = hl->database();
                    mm.A_inf = it.get("A_inf", hl->ainf()(mode, mode));
                    mm.C = it.get("C", db.C(mode, mode));
                    if(hl->settings().radiation && !it.has("no_radiation"))
                    {
                        radiation_ss ss;
                        const radiation_ss *rs = &hl->state_space();
                        if(rs->pairs.empty())
                        {
                            ss.identify(hl->memory(), hl->settings().ss_tol, hl->settings().ss_order);
                            rs = &ss;
                        }
                        for(const auto &q : rs->pairs)
                            if(q.i == mode && q.j == mode)
                                radiation_ss::real_form(q, mm.Ar, mm.Br, mm.Cr);
                    }
                    if(!it.has("excitation"))
                    {
                        const int md = mode;
                        mm.Fe = [hl, md](double t) {return hl->excitation_force(t)(md);};
                    }
                }
                else
                {
                    mm.A_inf = it.get("A_inf", 0.0);
                    mm.C = it.get("C", 0.0);
                }
                if(it.has("excitation"))
                {
                    jforce_settings fs;
                    std::string msg;
                    if(!joint_force::read_table(path(it.word("excitation")), fs.t, fs.F, msg)) it.fail(msg);
                    auto tab = std::make_shared<jforce_settings>(fs);
                    mm.Fe = [tab](double t)
                    {
                        const auto &T = tab->t, &F = tab->F;
                        if(t <= T.front() || t >= T.back()) return 0.0;
                        const size_t n = size_t(std::upper_bound(T.begin(), T.end(), t) - T.begin());
                        const double r = (t - T[n-1])/(T[n] - T[n-1]);
                        return (1.0 - r)*F[n-1] + r*F[n];
                    };
                }
                if(!mm.Fe) it.fail("mpc needs the excitation: 'hydro <name> mode <i>' or 'excitation <t Fe table>'");
                try {pl->add_controller(std::make_unique<pto_ctrl_mpc>(mm, ms));}
                catch(const std::exception &e) {it.fail(e.what());}
            }
        }
        else if(k=="drive")
        {
            // prescribed motion of a joint coordinate (forced oscillation)
            const std::string name = it.word(1), jn = it.word("joint");
            if(!joints.count(jn)) it.fail("unknown joint '" + jn + "'");
            drive_settings s;
            const int is = it.find("sine");
            if(it.has("file"))
            {
                if(is >= 0) it.fail("'sine' or 'file', not both");
                std::string msg;
                if(!joint_drive::read_table(path(it.word("file")), s.t, s.q, msg)) it.fail(msg);
                s.scale = it.get("scale", 1.0);
                s.periodic = it.has("periodic");
            }
            else
            {
                if(is < 0) it.fail("'sine <amplitude> <period>' or 'file <t q table>' is required");
                s.amp = it.num(is+1);
                s.period = it.num(is+2);
                if(s.period <= 0.0) it.fail("the period must be positive");
            }
            s.q0 = it.get("q0", 0.0);
            s.phase = it.get("phase", 0.0);
            s.ramp = it.get("ramp", 0.0);
            s.k = it.get("k", s.k);
            s.c = it.get("c", s.c);
            m.add_load(std::make_unique<joint_drive>(*joints[jn], it.has("rotational"), s, name));
        }
        else if(k=="jforce")
        {
            // prescribed force along a joint axis from a table t F (system identification)
            const std::string name = it.word(1), jn = it.word("joint");
            if(!joints.count(jn)) it.fail("unknown joint '" + jn + "'");
            jforce_settings s;
            std::string msg;
            if(!joint_force::read_table(path(it.word("file")), s.t, s.F, msg)) it.fail(msg);
            s.scale = it.get("scale", 1.0);
            s.ramp = it.get("ramp", 0.0);
            s.periodic = it.has("periodic");
            m.add_load(std::make_unique<joint_force>(*joints[jn], it.has("rotational"), s, name));
        }
        else if(k=="flywheel")
        {
            // a balanced wheel on board, its speed or its motor's torque prescribed
            flywheel_settings s;
            const int b = body_of(it, it.word("body"));
            if(b < 0) it.fail("a flywheel is on a body, not on the ground");
            s.axis = it.need_vec("axis");
            if(!(s.axis.norm() > 0.0)) it.fail("the axis must not be zero");
            s.J = it.need("J");
            if(!(s.J > 0.0)) it.fail("J must be positive");
            const int i = it.find("speed"), j = it.find("torque");
            if((i < 0) == (j < 0)) it.fail("'speed' or 'torque' is required, one of them");
            s.torque = j >= 0;
            const int q = s.torque ? j : i;
            const double rpm = M_PI/30.0, unit = s.torque ? 1.0 : rpm, scale = it.get("scale", 1.0);
            const std::string how = it.word(q+1);
            if(how=="sine")
            {
                s.amp = scale*unit*it.num(q+2);
                s.period = it.num(q+3);
                if(!(s.period > 0.0)) it.fail("the period must be positive");
                s.phase = it.get("phase", 0.0);
                if(it.has("periodic")) it.fail("periodic needs a table (file)");
            }
            else if(how=="file")
            {
                for(const auto &r : read_table(it, it.word(q+2), 2))
                {
                    if(!s.t.empty() && r[0] <= s.t.back()) it.fail(it.word(q+2) + ": the times must increase");
                    s.t.push_back(r[0]);
                    s.y.push_back(scale*unit*r[1]);
                }
                if(s.t.size() < 2) it.fail(it.word(q+2) + ": at least two lines needed");
                s.periodic = it.has("periodic");
                if(it.has("phase")) it.fail("phase belongs to the sine");
            }
            else
                it.fail("'sine <amplitude> <period>' or 'file <table>' is required after speed or torque");
            s.W0 = rpm*it.get("rpm0", 0.0);
            s.ramp = it.get("ramp", 0.0);
            if(s.torque && s.ramp > 0.0) it.fail("ramp goes with speed; a torque starts as its table does");
            m.add_load(std::make_unique<flywheel>(b, s, it.word(1)));
        }
        else if(k=="spring")
        {
            const int ia = it.find("a"), ib = find_b(it, ia);
            if(ia < 0 || ib < 0) it.fail("'a <body> <x y z>' and 'b <body> <x y z>' are required");
            const int a = body_of(it, it.word(ia+1)), b = body_of(it, it.word(ib+1));
            const bool curved = it.has("EA_curve");
            if(curved && (it.has("k") || it.has("T0"))) it.fail("EA_curve takes the place of k and T0");
            auto &sp = static_cast<spring_damper&>(m.add_load(std::make_unique<spring_damper>(m, a, it.vec(ia+2), b, it.vec(ib+2),
                                                   curved ? 0.0 : it.need("k"), it.get("c", 0.0), it.get("L0", -1.0), it.get("T0", 0.0),
                                                   it.has("tension_only"), it.word(1))));
            if(it.has("break_tension"))
            {
                const double Tb = it.need("break_tension");
                if(!(Tb > 0.0)) it.fail("break_tension must be > 0");
                sp.set_break_tension(Tb);
            }
            if(it.has("break_time")) sp.set_break_time(it.need("break_time"));
            if(curved) sp.set_curve(curve_file(it, "EA_curve"));
            if(it.has("float"))
            {
                // end b on a floating pontoon: z of b is its height above the water surface (hydro/coral_float_point.h)
                if(b != -1) it.fail("float: end b must be on the ground (b ground <x y z> float)");
                if(!fluid_kin && !waves) it.fail("float needs fluid_kinematics (the resolved fluid) or waves");
                const Vec3 pb = it.vec(ib+2);
                const double T = it.get("follow", 0.0);
                if(T < 0.0) it.fail("follow must be >= 0");
                std::shared_ptr<const wave_kinematics> src = fluid_kin ? std::shared_ptr<const wave_kinematics>(fluid_kin)
                                                                        : std::shared_ptr<const wave_kinematics>(waves);
                auto &fp = static_cast<float_point&>(m.add_load(std::make_unique<float_point>(src, pb(0), pb(1), pb(2), T, 0.05,
                                                                                               it.word(1) + "_float")));
                floats.push_back(&fp);
                sp.set_moving_b(&fp);
            }
        }
        else if(k=="contact")
        {
            // unilateral contact: fender, deck support, mating cone (structure/coral_contact.h)
            const int ia = it.find("a"), ib = find_b(it, ia), ip = it.find("plane"), ic = it.find("cone");
            if(ia < 0 || ib < 0 || (ip < 0) == (ic < 0))
                it.fail("contact <name> a <body> <x y z> b <body> (plane <x y z> normal <nx ny nz> | cone <x y z> axis <ax ay az> ...) ...");
            contact_surface s;
            contact_law c;
            c.r = it.get("radius", 0.0);
            if(ip >= 0)
            {
                s.p = it.vec(ip+1);
                s.n = it.need_vec("normal");
                if(it.has("size"))
                {
                    const int i = it.find("size");
                    s.length = it.num(i+1); s.width = it.num(i+2);
                    if(!(s.length > 0.0) || !(s.width > 0.0)) it.fail("size <length> <width>: both > 0");
                    s.along = it.need_vec("along");
                }
            }
            else
            {
                s.kind = contact_surface::cone;
                s.p = it.vec(ic+1);
                s.n = it.vec("axis", Vec3::UnitZ());
                s.R_seat = it.need("seat_radius");
                s.angle = it.need("angle")*deg;
                s.height = it.need("height");
            }
            auto law = [&](const std::string &kk, const std::string &kc, const force_curve *def)
            {
                if(it.has(kk) && it.has(kc)) it.fail(kk + " and " + kc + " exclude each other");
                if(it.has(kc)) return curve_file(it, kc);
                if(!it.has(kk) && def) return *def;
                const double kv = it.need(kk), ex = it.get("exponent", 1.0);
                try {return force_curve(kv, ex);}
                catch(const std::runtime_error &e) {it.fail(e.what());}
            };
            c.f = law("k", "curve", nullptr);
            c.f_seat = ic >= 0 ? law("seat_k", "seat_curve", &c.f) : force_curve();
            c.chi = it.get("chi", 0.0);
            c.mu = it.get("mu", 0.0);
            c.kt = it.get("kt", -1.0);
            c.ct = it.get("ct", -1.0);
            const int a = body_of(it, it.word(ia+1)), b = body_of(it, it.word(ib+1));
            const Vec3 pa = it.vec(ia+2);
            try {m.add_load(std::make_unique<contact_load>(m, a, pa, b, s, c, it.word(1)));}
            catch(const std::exception &e) {it.fail(e.what());}
        }
        else if(k=="winch")
        {
            // a wire on a winch: hoisting, constant tension, heave compensation (structure/coral_winch.h)
            const int ia = it.find("a"), ib = find_b(it, ia);
            if(ia < 0 || ib < 0) it.fail("'a <body> <x y z>' and 'b <body> <x y z>' are required");
            winch_settings w;
            w.EA = it.need("EA");
            w.k_a = it.get("k_a", 0.0);
            w.c = it.get("c", 0.0);
            w.L0 = it.get("L0", -1.0);
            w.T0 = it.get("T0", 0.0);
            if(it.has("L0") && it.has("T0")) it.fail("L0 and T0 exclude each other");
            // from, until, ramp right after the key they belong to
            auto options = [&](int i, double *from, double *until, double *ramp)
            {
                for(; i+1 < (int)it.t.size(); i += 2)
                {
                    if(it.is(i, "from") && from) *from = it.num(i+1);
                    else if(it.is(i, "until") && until) *until = it.num(i+1);
                    else if(it.is(i, "ramp") && ramp) *ramp = it.num(i+1);
                    else break;
                }
                return i;
            };
            for(int i=it.find("hoist"); i>=0; i=it.find("hoist", i+1))
            {
                if(i+1 < (int)it.t.size() && it.is(i+1, "file"))
                {
                    if(!w.t_table.empty()) it.fail("hoist file: one table per winch");
                    for(const auto &r : read_table(it, it.word(i+2), 2)) {w.t_table.push_back(r[0]); w.h_table.push_back(r[1]);}
                    continue;
                }
                winch_settings::run r;
                r.v = it.num(i+1);
                r.t0 = run.t_start;
                options(i+2, &r.t0, &r.t1, &r.ramp);
                w.hoist.push_back(r);
            }
            {
                const int i = it.find("tension");
                if(i >= 0)
                {
                    w.T_set = it.num(i+1);
                    if(w.T_set < 0.0) it.fail("tension must not be negative");
                    options(i+2, &w.ct_from, &w.ct_until, nullptr);
                }
            }
            {
                const int i = it.find("compensate");
                if(i >= 0)
                {
                    w.ahc = it.num(i+1);
                    if(!(w.ahc > 0.0)) it.fail("compensate <efficiency>: > 0 (1: ideal)");
                    int j = i + 2;
                    for(; j+1 < (int)it.t.size(); j += 2)
                    {
                        if(it.is(j, "from")) w.ahc_from = it.num(j+1);
                        else if(it.is(j, "until")) w.ahc_until = it.num(j+1);
                        else if(it.is(j, "tau")) w.ahc_tau = it.num(j+1);
                        else if(it.is(j, "ramp")) w.ahc_ramp = it.num(j+1);
                        else if(it.is(j, "delay")) w.ahc_delay = it.num(j+1);
                        else if(it.is(j, "stroke")) w.ahc_stroke = it.num(j+1);
                        else if(it.is(j, "centre")) w.ahc_centre = it.num(j+1);
                        else break;
                    }
                    if(it.is(j, "to")) {w.ref = body_of(it, it.word(j+1)); w.p_ref = it.vec(j+2);}
                }
            }
            w.v_max = it.get("v_max", w.v_max);
            if(!(w.v_max > 0.0)) it.fail("v_max must be > 0");
            w.wire_mass = it.get("wire_mass", 0.0);
            w.wire_weight = it.get("wire_weight", w.wire_mass*std::fabs(m.gravity(2)));
            w.T_break = it.get("break_tension", 0.0);
            w.t_break = it.get("break_time", w.t_break);
            const int a = body_of(it, it.word(ia+1)), b = body_of(it, it.word(ib+1));
            const Vec3 pa = it.vec(ia+2), pb = it.vec(ib+2);
            try {m.add_load(std::make_unique<winch>(m, a, pa, b, pb, w, it.word(1)));}
            catch(const std::exception &e) {it.fail(e.what());}
        }
        else if(k=="lifted")
        {
            // an object on the hook through the surface of the water (hydro/coral_lifted_object.h)
            lifted_settings c;
            const int b = body_of(it, it.word("body"));
            if(it.has("cylinder")) {c.cylinder = true; c.Lx = c.Ly = it.need("cylinder"); c.H = it.need("height"); c.nx = 4; c.ny = 3;}
            else {const Vec3 d = it.need_vec("box"); c.Lx = d(0); c.Ly = d(1); c.H = d(2);}
            c.volume = it.get("volume", -1.0);
            c.perforation = it.get("perforation", 0.0);
            c.Cs = it.get("Cs", c.Cs);
            c.Cd_z = it.get("Cd_z", c.Cd_z);
            c.Cd_pierce = it.get("Cd_pierce", c.Cd_pierce);
            c.Cd_x = it.get("Cd_x", c.Cd_x);
            c.Cd_y = it.get("Cd_y", c.cylinder ? c.Cd_x : c.Cd_y);
            c.k33 = it.get("k33", 1.0);
            c.k11 = it.get("k11", 1.0);
            if(it.has("added_mass"))
                for(const auto &r : read_table(it, it.word("added_mass"), 2)) {c.th.push_back(r[0]); c.tA.push_back(r[1]);}
            const int in = it.find("columns");
            if(in >= 0) {c.nx = (int)it.num(in+1); c.ny = (int)it.num(in+2);}
            const int ic = it.find("chamber");
            if(ic >= 0)
            {
                c.chamber = true;
                if(it.word(ic+1)=="open") c.A_bottom = -1.0;
                else if(it.word(ic+1)=="holes") c.A_bottom = it.num(ic+2);
                else it.fail("chamber open | holes <area>");
                c.A_vent = it.get("vent", 0.0);
                c.Cd_vent = it.get("Cd_vent", c.Cd_vent);
                c.Cd_bottom = it.get("Cd_holes", c.Cd_bottom);
                c.cushion = it.get("cushion", c.cushion);
                c.A_chamber = it.get("area", -1.0);
            }
            else if(it.has("vent")) it.fail("vent: only with a chamber");
            try {m.add_load(std::make_unique<lifted_object>(m, b, it.need_vec("at"), c, kin, rho, std::fabs(m.gravity(2)), it.word(1)));}
            catch(const std::exception &e) {it.fail(e.what());}
        }
        else if(k=="transfer")
        {
            // mass from one body to another in time: cargo, ballast (structure/coral_mass_transfer.h)
            const int ia = it.find("from"), ib = it.find("to");
            if(ia < 0 || ib < 0) it.fail("'from <body> <x y z>' and 'to <body> <x y z>' are required (ground: from or to outside)");
            std::vector<double> tt, mt;
            if(it.has("file"))
                for(const auto &r : read_table(it, it.word("file"), 2)) {tt.push_back(r[0]); mt.push_back(r[1]);}
            else
            {
                const double t0 = it.get("start", run.t_start), T = it.need("duration");
                if(!(T > 0.0)) it.fail("duration must be > 0");
                tt = {t0, t0 + T};
                mt = {0.0, it.need("mass")};
            }
            const int a = body_of(it, it.word(ia+1)), b = body_of(it, it.word(ib+1));
            const Vec3 pa = a < 0 ? Vec3(0, 0, 0) : it.vec(ia+2), pb = b < 0 ? Vec3(0, 0, 0) : it.vec(ib+2);
            try {m.add_load(std::make_unique<mass_transfer>(m, a, pa, b, pb, tt, mt, it.word(1)));}
            catch(const std::exception &e) {it.fail(e.what());}
        }
        else if(k=="hawser")
        {
            // a berthed ship's mooring line on a winch (structure/coral_hawser.h)
            const int ia = it.find("a"), ib = it.find("b");
            if(ia < 0 || ib < 0) it.fail("'a <body> <x y z>' (the chock) and 'b <body|ground> <x y z>' (the bollard) are required");
            const int a = body_of(it, it.word(ia+1)), b = body_of(it, it.word(ib+1));
            hawser_settings s;
            const double MBL = it.get("MBL", 0.0);
            auto curve_of = [&](const std::string &kc, const std::string &ke, const std::string &kr)
            {
                // a stiffness, or a table strain, tension (the tension per MBL with 'relative')
                if(!it.has(kc)) return rope_curve::linear(it.need(ke));
                rope_curve c;
                const bool rel = it.has(kr);
                if(rel && !(MBL > 0.0)) it.fail(kr + " needs MBL");
                for(const auto &r : read_table(it, it.word(kc), 2))
                {
                    if(c.e.empty() && r[0] == 0.0 && r[1] == 0.0) continue;
                    c.e.push_back(r[0]);
                    c.T.push_back(rel ? r[1]*MBL : r[1]);
                }
                return c;
            };
            s.line = curve_of("curve", "EA", "relative");
            s.L_tail = it.get("tail", 0.0);
            if(s.L_tail > 0.0) s.tail = curve_of("tail_curve", "tail_EA", "relative");
            s.L_inboard = it.get("inboard", 0.0);
            s.c = it.get("c", 0.0);
            s.T_pre = it.get("pretension", 0.0);
            if(it.has("L0"))
            {
                if(it.has("pretension")) it.fail("L0 or pretension, not both");
                s.L0 = it.need("L0");
                if(!(s.L0 > 0.0)) it.fail("L0 must be > 0");
            }
            if(!it.has("no_break")) s.T_break = MBL;
            s.T_brake = it.get("brake", 0.0);
            s.T_set = it.get("constant_tension", 0.0);
            s.band = it.get("band", s.band);
            const int iv = it.find("winch_speed");
            if(iv >= 0) {s.v_in = it.num(iv+1); s.v_out = it.num(iv+2);}
            try {m.add_load(std::make_unique<hawser>(m, a, it.vec(ia+2), b, it.vec(ib+2), s, it.word(1)));}
            catch(const std::runtime_error &e) {it.fail(e.what());}
        }
        else if(k=="fender")
        {
            // a fender between the quay (or a body) and the flat side of a ship (structure/coral_fender.h)
            const int b = body_of(it, it.word("ship")), a = it.has("on") ? body_of(it, it.word("on")) : -1;
            const Vec3 P = it.need_vec("at"), n = it.need_vec("direction");
            if(!(n.norm() > 0.0)) it.fail("direction must not be zero");
            fender_settings s;
            s.height = it.need("height");
            if((int)it.has("cone") + (int)it.has("curve") + (int)it.has("linear") != 1)
                it.fail("one of 'cone <rated reaction>', 'curve <file>' (deflection, reaction) and 'linear <k>'");
            if(it.has("cone")) s.cone(it.need("cone"));
            else if(it.has("linear")) s.linear(it.need("linear"));
            else
                for(const auto &r : read_table(it, it.word("curve"), 2))
                {
                    if(s.d.empty() && r[0] == 0.0 && r[1] == 0.0) continue;
                    s.d.push_back(r[0]);
                    s.R.push_back(r[1]);
                }
            s.d_rated = it.get("rated_deflection", s.d_rated);
            s.loss = it.get("loss", 0.0);
            s.mu = it.get("friction", 0.0);
            s.k_shear = it.get("shear", s.d.empty() ? 0.0 : 0.2*s.R[0]/s.d[0]);
            s.diameter = it.get("diameter", 0.0);
            try {m.add_load(std::make_unique<fender>(m, a, P, n, b, it.vec("side", P + s.height*n.normalized()), s, it.word(1)));}
            catch(const std::runtime_error &e) {it.fail(e.what());}
        }
        else if(k=="hull_flow")
        {
            // the loads of long waves, passing ships and currents on a moored ship (hydro/coral_hull_flow.h)
            const int b = body_of(it, it.word("body"));
            if(b < 0) it.fail("the ground has no hull");
            const ship_sections h = sections_of_hull(it, (int)it.get("stations", 40));
            hull_flow_settings s;
            s.rho = rho;
            s.g = std::fabs(m.gravity(2)) > 0.0 ? std::fabs(m.gravity(2)) : 9.81;
            const rigid_body &rb = m.body(b);
            Vec3 o(rb.x(0), rb.x(1), 0.0);
            const int io = it.find("at");
            if(io >= 0) o = Vec3(it.num(io+1), it.num(io+2), 0.0);
            const double head = it.has("heading") ? it.need("heading")*deg : std::atan2(rb.R(1,0), rb.R(0,0));
            const int ic = it.find("added_mass");
            if(ic >= 0)
            {
                s.c22 = it.num(ic+1);
                s.c11 = it.get("added_mass_surge", 0.0);
            }
            else if(it.has("hydro"))
            {
                // the added mass of the ship at the lowest frequency of its database
                const std::string hn = it.word("hydro");
                if(!hydros.count(hn))
                {
                    if(check_only) {it.skip(); continue;}
                    it.fail("unknown hydro '" + hn + "' (the hydro line must come first)");
                }
                const hydro_load *hl = hydros[hn];
                std::vector<int> cb;
                hl->coupled_bodies(cb);
                const int q = int(std::find(cb.begin(), cb.end(), b) - cb.begin());
                if(q >= (int)cb.size()) it.fail("the hydro '" + hn + "' does not hold this body");
                const hydro_db &d = hl->database();
                const Mat3 A = d.A.front().block<3,3>(6*q, 6*q);
                const Vec3 ex(std::cos(head), std::sin(head), 0.0), ey(-std::sin(head), std::cos(head), 0.0);
                s.c11 = std::max(0.0, ex.dot(A*ex)/(d.rho*h.volume()));
                s.c22 = std::max(0.0, ey.dot(A*ey)/(d.rho*h.volume()));
                // yaw about amidships and the height of the sway added mass, from the reference point of the database
                Mat3 Q;
                Q.col(0) = ex; Q.col(1) = ey; Q.col(2) = Vec3::UnitZ();
                const Mat3 A11 = Q.transpose()*A*Q, A21 = Q.transpose()*d.A.front().block<3,3>(6*q + 3, 6*q)*Q,
                           A22 = Q.transpose()*d.A.front().block<3,3>(6*q + 3, 6*q + 3)*Q;
                const Vec3 r = Q.transpose()*(d.body[q].ref - o);          // from amidships at the water line
                double Sx2 = 0.0;
                for(int i=0; i<h.size(); ++i) Sx2 += h.S[i]*h.x[i]*h.x[i]*h.dx;
                if(A11(1,1) > 0.0)
                {
                    s.c66 = std::max(0.0, (A22(2,2) + 2.0*r(0)*A21(2,1) + r(0)*r(0)*A11(1,1))/(d.rho*Sx2));
                    s.z22 = std::min(-1.0e-6, std::max(-h.draft, r(2) - A21(0,1)/A11(1,1)));
                }
                (*msg_out) << "CORAL: hull_flow " << it.word(1) << ": added mass coefficients of " << hn << " at " << d.w.front()
                           << " rad/s: surge " << s.c11 << ", sway " << s.c22 << " (at z " << s.z22 << " m), yaw " << s.c66 << std::endl;
            }
            else
                it.fail("'hydro <hydro>' or 'added_mass <c22> [added_mass_surge <c11>]' is required");
            quay_weights quay;
            if(!it.has("quay") && it.has("hydro"))
                for(const item &q : items)
                    if(q.t[0] == "hydro" && q.word(1) == it.word("hydro") && q.has("quay"))
                        (*msg_out) << "CORAL: warning: hull_flow " << it.word(1) << ": the added mass of " << q.word(1)
                                   << " is that beside a quay; without 'quay " << q.word("quay") << "' in hull_flow the water moves across the ship as if the quay were not there, sway and yaw are too large" << std::endl;
            if(it.has("quay"))
            {
                // the water of a passing ship is at rest at the quay (coral_panel_hull_quay.h)
                if(std::fabs(std::sin(head)) > 1.0e-3) it.fail("quay: the ship must lie along x, as beside the quay of 'hydro ... panel'");
                const double yq = (it.need("quay") - o(1))*(std::cos(head) > 0.0 ? 1.0 : -1.0);
                const double hd = it.get("depth", it.has("hydro") ? hydros[it.word("hydro")]->database().depth : -1.0);
                if(!(hd > 0.0)) it.fail("quay: 'depth <h>' is required (the hydro database has none)");
                panel_mesh pm;
                if(it.has("mesh"))
                    pm.append(panel_mesh::read(path(it.word("mesh"))), 0, it.get("scale", 1.0));
                else
                {
                    // boxes of the sections' breadth and area from edge to edge of the strips, closed at the ends
                    const int n = h.size();
                    auto at = [&](const std::vector<double> &v, int e) {return e == 0 ? v[0] : e == n ? v[n-1] : 0.5*(v[e-1] + v[e]);};
                    auto pt = [&](int e, double y, double z)
                    {
                        const double b = std::max(at(h.b, e), 1.0e-6*h.length());
                        return Vec3(h.x[0] + (e - 0.5)*h.dx, 0.5*y*b, -z*at(h.S, e)/b);
                    };
                    for(int k=0; k<4; ++k)
                    {
                        const double z0 = 0.25*k, z1 = z0 + 0.25, y0 = -1.0 + 0.5*k, y1 = y0 + 0.5;
                        for(int e=0; e<n; ++e)
                        {
                            pm.add({pt(e, 1.0, z0), pt(e+1, 1.0, z0), pt(e+1, 1.0, z1), pt(e, 1.0, z1)}, 0);
                            pm.add({pt(e+1, -1.0, z0), pt(e, -1.0, z0), pt(e, -1.0, z1), pt(e+1, -1.0, z1)}, 0);
                            pm.add({pt(e, y0, 1.0), pt(e, y1, 1.0), pt(e+1, y1, 1.0), pt(e+1, y0, 1.0)}, 0);
                        }
                        for(int l=0; l<4; ++l)
                        {
                            const double w0 = 0.25*l, w1 = w0 + 0.25;
                            pm.add({pt(n, y0, w1), pt(n, y1, w1), pt(n, y1, w0), pt(n, y0, w0)}, 0);
                            pm.add({pt(0, y1, w1), pt(0, y0, w1), pt(0, y0, w0), pt(0, y1, w0)}, 0);
                        }
                    }
                }
                try {quay = hull_beside_quay(pm, hd, yq, h.x, h.dx);}
                catch(const std::runtime_error &e) {it.fail(e.what());}
                double v2 = 0.0, u2 = 0.0;
                for(int i=0; i<h.size(); ++i)
                {
                    v2 += quay.v[1][i];
                    u2 += std::fabs(quay.u[1][i]);
                }
                (*msg_out) << "CORAL: hull_flow " << it.word(1) << ": quay " << std::fabs(yq) << " m from the centre line; of the sway added mass the water that rests at the quay meets "
                           << v2/quay.A[1] << ", the flow along the ship " << u2/quay.A[1] << std::endl;
            }
            s.Cd = it.get("Cd", s.Cd);
            s.Cf = it.get("Cf", s.Cf);
            // with enough frequencies in the database: the sway disturbance follows the frequency (relative motion)
            double ainf = 1.0;
            std::vector<double> Ks;
            double dtk = 0.1;                                       // finer at model scale
            if(it.has("hydro") && !it.has("no_memory"))
            {
                const hydro_load *hl = hydros[it.word("hydro")];
                std::vector<int> cb;
                hl->coupled_bodies(cb);
                const int q = int(std::find(cb.begin(), cb.end(), b) - cb.begin());
                const hydro_db &d = hl->database();
                const Vec3 ey(-std::sin(head), std::cos(head), 0.0);
                auto e22 = [&](const MatX &M) {return ey.dot(M.block<3,3>(6*q, 6*q)*ey);};
                if(d.nfreq() >= 5 && !d.has_speed() && e22(d.A.front()) > 0.0)
                {
                    dtk = std::min(dtk, 0.3/d.w.back());
                    retardation K;
                    K.compute(d, it.get("memory", 60.0), dtk);
                    const double A0 = e22(d.A.front()), w0 = d.w.front(), tm = K.tmax();
                    double I = 0.0;
                    for(int i=0; i<K.nsample(); ++i)
                    {
                        // a cosine taper over the last fifth
                        const double t = i*dtk, x = (t - 0.8*tm)/(0.2*tm);
                        Ks.push_back(e22(K.sample(i))/A0*(x > 0.0 ? 0.5*(1.0 + std::cos(M_PI*std::min(x, 1.0))) : 1.0));
                        I += (i == 0 ? 0.5 : 1.0)*Ks.back()*std::sin(w0*t)/w0*dtk;
                    }
                    // A_inf so that the long waves get the added mass of the lowest frequency: A(w0) = A_inf - 1/w0 int K sin
                    ainf = 1.0 + I;
                    (*msg_out) << "CORAL: hull_flow " << it.word(1) << ": sway added mass at high frequency " << ainf*s.c22
                               << " (the database's A_inf " << (d.has_ainf ? e22(d.Ainf)/(d.rho*h.volume()) : 0.0) << "), memory " << tm << " s" << std::endl;
                }
            }
            // the water: the resolved fluid, else the passing ships (with_waves: and the waves of the case), else the waves
            std::shared_ptr<const wave_kinematics> src;
            if(fluid_kin) src = fluid_kin;
            else if(passing) src = it.has("with_waves") ? passing_waves : passing;
            else src = waves;
            if(!src) it.fail("needs fluid_kinematics (the resolved fluid), a passing_ship or waves");
            try
            {
                auto &hf = static_cast<hull_flow&>(m.add_load(std::make_unique<hull_flow>(m, b, h, o, head, src, s, it.word(1))));
                if(!quay.u[0].empty()) hf.set_quay(quay);
                if(!Ks.empty()) hf.set_memory(ainf, Ks, dtk);
            }
            catch(const std::runtime_error &e) {it.fail(e.what());}
        }
        else if(k=="shape")
        {
            // the surface of a body for the output (the LAGOON store of REEF3D): an STL turned by rotz, then moved by
            // at (the same placement as its hull's database), kept in the body's frame
            const int b = body_of(it, it.word(1));
            if(b < 0) it.fail("shape: the ground has no shape");
            if(it.find("stl") != 2) it.fail("shape <body> stl <file> [at <x y z>] [rotz <deg>] [scale <s>]");
            const std::string f = path(it.word(3));
            auto st = stl_cache.find(f);
            if(st == stl_cache.end())
            {
                try {st = stl_cache.emplace(f, panel_mesh::stl_triangles(f)).first;}
                catch(const std::exception &e) {it.fail(e.what());}
                if(st->second.empty()) it.fail("shape: no triangles in " + f);
            }
            const Vec3 at = it.vec("at", Vec3::Zero());
            const double rz = it.get("rotz", 0.0)*M_PI/180.0, sc = it.get("scale", 1.0);
            const Mat3 Rz = Eigen::AngleAxisd(rz, Vec3::UnitZ()).toRotationMatrix();
            const rigid_body &rb = m.body(b);
            body_shape bs;
            bs.body = b;
            bs.vertices.reserve(3*st->second.size());
            for(const auto &t : st->second)
                for(const Vec3 &v : t)
                    bs.vertices.push_back(rb.R.transpose()*(Rz*(sc*v) + at - rb.x));
            body_shapes.push_back(std::move(bs));
        }
        else if(k=="linear6")
        {
            const int b = body_of(it, it.word("body"));
            Mat6 K = Mat6::Zero(), C = Mat6::Zero();
            const int ik = it.find("k"), ic = it.find("c"), iK = it.find("K"), iC = it.find("C");
            for(int d=0; d<6; ++d)
            {
                if(ik >= 0) K(d,d) = it.num(ik+1+d);
                if(ic >= 0) C(d,d) = it.num(ic+1+d);
            }
            // full matrices, row by row
            for(int d=0; d<36; ++d)
            {
                if(iK >= 0) K(d/6, d%6) = it.num(iK+1+d);
                if(iC >= 0) C(d/6, d%6) = it.num(iC+1+d);
            }
            m.add_load(std::make_unique<linear6>(m, b, it.need_vec("point"), K, C, Vec6::Zero(), it.word(1)));
        }
        else if(k=="drag")
        {
            // quadratic damping of a body (coral_body_drag.h)
            const int b = body_of(it, it.word("body"));
            if(b < 0) it.fail("the ground has no drag");
            const Vec3 P = it.vec("point", m.body(b).x);
            const double r = it.get("rho", rho);
            const int iq = it.find("Q");
            if(iq >= 0)
            {
                Vec6 Q;
                for(int d=0; d<6; ++d)
                    Q(d) = it.num(iq+1+d);
                m.add_load(std::make_unique<body_drag>(m, b, P, Q, it.word(1)));
            }
            else
            {
                const Vec3 e = it.vec("axis", Vec3(0.0, 0.0, 1.0));
                if(e.norm() <= 0.0) it.fail("axis must not be zero");
                m.add_load(std::make_unique<body_drag>(m, b, P, e, 0.5*r*it.need("Cd")*it.need("area"), it.word(1)));
            }
        }
        else if(k=="skirt_loss")
        {
            // the vortices at the skirts of a long pontoon, relative to the water (coral_skirt_loss.h)
            const int b = body_of(it, it.word("body"));
            if(b < 0) it.fail("the ground has no motion");
            const double B = it.need("breadth");
            double Q3, Q5;
            const int iq = it.find("Q");
            if(iq >= 0)
            {
                Q3 = it.num(iq+1);
                Q5 = it.num(iq+2);
            }
            else if(it.has("Cd"))
            {
                const double D = it.need("skirts"), rho = it.get("rho", 1025.0);
                if(!(D > 0.0)) it.fail("skirts: the depth of the skirts below the water, > 0");
                Q3 = skirt_loss::heave(it.need("Cd"), B, D, rho);
                Q5 = skirt_loss::pitch(it.need("Cd"), B, D, rho);
            }
            else
                it.fail("'Q <Q3> <Q5>' or 'Cd <Cd> skirts <D>' is required");
            try
            {
                auto s = std::make_unique<skirt_loss>(m, b, it.need_vec("p1"), it.need_vec("p2"), B, Q3, Q5,
                                                      (int)it.get("strips", 1.0), it.get("band", 0.0), kin, it.word(1));
                s->reaction = it.has("reaction");
                m.add_load(std::move(s));
            }
            catch(const std::exception &e) {it.fail(e.what());}
            if(!kin) (*msg_out) << "CORAL: WARNING skirt_loss " << it.word(1) << ": without fluid_kinematics or waves the water is taken as still" << std::endl;
        }
        else if(k=="modal")
        {
            // structural modes as generalized coordinates (coral_modal.h): from a linear analysis' mode_shapes.dat (frequency
            // and modal mass in its comment lines), of a uniform free-free beam, or given
            const std::string name = it.word(1);
            if(modals.count(name)) it.fail("modal '" + name + "' defined twice");
            auto list = [&it](const std::string &key)
            {
                std::vector<double> v;
                const int i = it.find(key);
                if(i < 0) return v;
                for(int j=i+1; j<(int)it.t.size(); ++j)
                {
                    char *e; const double x = std::strtod(it.t[j].c_str(), &e);
                    if(*e != 0 || e == it.t[j].c_str()) break;
                    v.push_back(x);
                }
                return v;
            };
            std::vector<double> ms, om;
            std::vector<flex_mode> shapes;
            if(it.has("file"))
            {
                const std::vector<double> qs = list("modes");
                if(qs.empty()) it.fail("modal ... file <mode_shapes.dat> modes <q1 q2 ...>");
                for(double q : qs)
                {
                    flex_mode fm;
                    try {fm = flex_mode::read(path(it.word("file")), (int)q);}
                    catch(const std::exception &e) {it.fail(e.what());}
                    if(!(fm.mass > 0.0)) it.fail("mode " + std::to_string((int)q) + " of " + it.word("file") + " has no modal mass (a mode_shapes.dat of this version)");
                    ms.push_back(fm.mass);
                    om.push_back(2.0*M_PI*fm.frequency);
                    shapes.push_back(fm);
                }
            }
            else if(it.has("beam"))
            {
                // 'beam <mass> <EI> <length> modes <n>': the first n vertical bending modes of a uniform free-free beam, the
                // largest deflection 1 (flex_mode::bending)
                const int i = it.find("beam");
                const double mass = it.num(i+1), EI = it.num(i+2), L = it.num(i+3);
                const int n = (int)it.need("modes");
                if(!(mass > 0.0) || !(EI > 0.0) || !(L > 0.0) || n < 1) it.fail("modal ... beam <mass> <EI> <length> modes <n>");
                for(int q=1; q<=n; ++q)
                {
                    const double b = flex_mode::free_free_beta(q);
                    ms.push_back(0.25*mass);
                    om.push_back(b*b/(L*L)*std::sqrt(EI*L/mass));
                    shapes.push_back(flex_mode::bending(q, -0.5*L, 0.5*L));      // for 'moment': x from the middle of the beam
                }
            }
            else
            {
                ms = list("mass");
                for(double f : list("frequency")) om.push_back(2.0*M_PI*f);
                if(ms.empty() || ms.size() != om.size()) it.fail("modal: file <mode_shapes.dat> modes <q ...> | beam <mass> <EI> <length> modes <n> | mass <m ...> frequency <f ... Hz>");
            }
            std::vector<double> ze = list("zeta");
            if(ze.size() == 1) {const double z0 = ze[0]; ze.assign(ms.size(), z0);}
            if(ze.empty()) ze.assign(ms.size(), 0.0);
            if(ze.size() != ms.size()) it.fail("zeta: one value, or one per mode");
            const int n = (int)ms.size();
            modal_structure *mo = nullptr;
            try
            {
                mo = static_cast<modal_structure*>(&m.add_load(std::make_unique<modal_structure>(m, Eigen::Map<VecX>(ms.data(), n),
                                                   Eigen::Map<VecX>(om.data(), n), Eigen::Map<VecX>(ze.data(), n), name)));
                // 'sensor <name> <factor per mode>': the channel <modal>_<name> = sum factor_j q_j
                for(int i=it.find("sensor"); i>=0; i=it.find("sensor", i+1))
                {
                    VecX f(n);
                    for(int j=0; j<n; ++j) f(j) = it.num(i+2+j);
                    mo->sensor(it.word(i+1), f);
                }
                // 'moment <name> <x> <EI>' (modes of a file; of a beam: x from its middle): the vertical bending moment at x,
                // EI d theta_y/dx summed over the modes (hogging positive)
                for(int i=it.find("moment"); i>=0; i=it.find("moment", i+1))
                {
                    if(shapes.empty()) it.fail("moment: with the modes of a file or of a beam");
                    VecX f(n);
                    for(int j=0; j<n; ++j) f(j) = it.num(i+3)*shapes[j].curvature(it.num(i+2));
                    mo->sensor(it.word(i+1), f);
                }
            }
            catch(const std::exception &e) {it.fail(e.what());}
            modals[name] = mo;
            std::cout<<"modal "<<name<<":";
            for(int j=0; j<n; ++j) std::cout<<" mode "<<j+1<<" "<<om[j]/(2.0*M_PI)<<" Hz mass "<<ms[j];
            std::cout<<std::endl;
        }
        else if(k=="roll_damping")
        {
            // viscous roll damping of a ship (coral_roll_damping.h): linear and quadratic coefficients, or Ikeda's method
            const int b = body_of(it, it.word("body"));
            if(b < 0) it.fail("the ground has no roll damping");
            double B1 = it.get("linear", 0.0), B2 = it.get("quadratic", 0.0);
            ikeda_hull hs;                         // the hull of Ikeda's method (for the strips)
            if(it.has("ikeda"))
            {
                if(it.has("linear") || it.has("quadratic")) it.fail("roll_damping: ikeda, or linear and quadratic");
                const double gr = std::fabs(m.gravity(2)), r = it.get("rho", rho);
                ikeda_hull h;
                double vol = 0.0, amax = 0.0, xa = 1.0e300, xb = -1.0e300;
                auto add = [&](double x, double B, double d, double A)
                {
                    ikeda_section q;
                    q.x = x; q.B = B; q.d = d; q.sigma = B*d > 0.0 ? std::min(1.0, A/(B*d)) : 1.0;
                    h.sec.push_back(q);
                    h.B = std::max(h.B, B); h.d = std::max(h.d, d);
                    if(A > amax) {amax = A; h.Cm = q.sigma;}
                };
                if(it.has("mesh"))
                {
                    panel_mesh pm;
                    try {pm.append(panel_mesh::read(path(it.word("mesh"))), 0, it.get("scale", 1.0));}
                    catch(const std::exception &e) {it.fail(e.what());}
                    const int n = (int)it.get("stations", 40);
                    if(n < 3) it.fail("stations: at least 3");
                    const ikeda_hull hm = ikeda_from_sections(pm.sections(0, n), &vol);
                    h.sec = hm.sec; h.B = hm.B; h.d = hm.d; h.Cm = hm.Cm;
                    xa = hm.sec.front().x; xb = hm.sec.back().x;
                }
                for(int i=it.find("section"); i>=0; i=it.find("section", i+1))
                {
                    if(it.has("mesh")) it.fail("roll_damping: mesh, or section entries");
                    add(it.num(i+1), it.num(i+2), it.num(i+3), it.num(i+2)*it.num(i+3)*it.num(i+4));
                    if(it.num(i+2) <= 0.0 || it.num(i+3) <= 0.0 || it.num(i+4) <= 0.0) it.fail("section <x> <breadth> <draught> <sigma>: positive");
                }
                if(!it.has("mesh"))
                {
                    std::sort(h.sec.begin(), h.sec.end(), [](const ikeda_section &p, const ikeda_section &q) {return p.x < q.x;});
                    for(size_t i=0; i+1<h.sec.size(); ++i)
                        vol += 0.5*(h.sec[i].sigma*h.sec[i].B*h.sec[i].d + h.sec[i+1].sigma*h.sec[i+1].B*h.sec[i+1].d)*(h.sec[i+1].x - h.sec[i].x);
                    if(h.sec.size() > 1) {xa = h.sec.front().x; xb = h.sec.back().x;}
                }
                const bool simple = it.has("simple");
                if(h.sec.size() < 2 && !simple) it.fail("roll_damping ikeda: mesh <file>, or two or more section entries, or simple");
                h.L = it.has("length") ? it.need("length") : xb - xa;
                h.B = it.get("beam", h.B); h.d = it.get("draft", h.d);
                if(!(h.L > 0.0 && h.B > 0.0 && h.d > 0.0)) it.fail("roll_damping ikeda: length, beam and draft (or the sections that give them)");
                h.Cb = it.has("cb") ? it.need("cb") : vol/(h.L*h.B*h.d);
                h.Cm = it.get("cm", h.Cm);
                if(!(h.Cb > 0.0 && h.Cm > 0.0)) it.fail("roll_damping ikeda: cb and cm (or the sections that give them)");
                h.OG = it.get("og", -m.body(b).x(2));                  // the centre of gravity below the still water level z = 0
                h.nu = it.get("nu", h.nu);
                const int ik = it.find("bilge_keel");
                if(ik >= 0)
                {
                    h.bk_b = it.num(ik+1); h.bk_x0 = std::min(it.num(ik+2), it.num(ik+3)); h.bk_x1 = std::max(it.num(ik+2), it.num(ik+3));
                    if(h.bk_b <= 0.0 || h.bk_x1 <= h.bk_x0) it.fail("bilge_keel <breadth> <x0> <x1>");
                }
                const double U = it.get("speed", 0.0), w = 2.0*M_PI/it.need("period"), phi = it.need("amplitude")*M_PI/180.0;
                if(!(w > 0.0 && phi > 0.0)) it.fail("roll_damping ikeda: period and amplitude [deg] positive");
                ikeda_components c, ch;
                try
                {
                    if(simple)
                    {
                        if(U != 0.0) it.fail("roll_damping ikeda simple: zero speed only");
                        bool in = true;
                        c = ikeda_simple(h.L, h.B, h.d, h.Cb, h.Cm, h.OG, h.bk_b, h.bk_x1 - h.bk_x0, h.nu, r, gr, phi, w, &in);
                        ch = ikeda_simple(h.L, h.B, h.d, h.Cb, h.Cm, h.OG, h.bk_b, h.bk_x1 - h.bk_x0, h.nu, r, gr, 0.5*phi, w);
                        if(!in) std::cout<<"roll_damping "<<it.word(1)<<": warning: the hull is outside the limits of the simple formula"<<std::endl;
                        B2 = (c.total() - ch.total())/(8.0/(3.0*M_PI)*w*0.5*phi);
                        B1 = c.total() - 8.0/(3.0*M_PI)*w*phi*B2;
                    }
                    else
                    {
                        c = ikeda_damping(h, r, phi, w, U);
                        ikeda_fit(h, r, phi, w, U, B1, B2);
                    }
                }
                catch(const std::exception &e) {it.fail(e.what());}
                char line[512];
                std::snprintf(line, sizeof(line), "roll_damping %s (Ikeda%s): L %.4g B %.4g d %.4g Cb %.3f Cm %.3f OG %.4g, B44 at %.3g deg, %.4g rad/s, %.4g m/s: "
                              "friction %.4g eddy %.4g lift %.4g bilge keels %.4g + %.4g, total %.4g N m s; B1 %.4g N m s, B2 %.4g N m s^2",
                              it.word(1).c_str(), simple ? ", simple formula" : "", h.L, h.B, h.d, h.Cb, h.Cm, h.OG, phi*180.0/M_PI, w, U,
                              c.friction, c.eddy, c.lift, c.bk_normal, c.bk_hull, c.total(), B1, B2);
                std::cout<<line<<std::endl;
                hs = h;
            }
            else if(!it.has("linear") && !it.has("quadratic")) it.fail("roll_damping: linear <B1> and quadratic <B2>, or ikeda");
            auto rd = std::make_unique<roll_damping>(m, b, B1, B2, it.word(1));
            if(it.has("axis"))
            {
                if(it.has("strips")) it.fail("roll_damping: axis, or strips along the body's x axis");
                try {rd->set_axis(m, it.vec("axis", Vec3::UnitX()));}
                catch(const std::exception &e) {it.fail(e.what());}
            }
            // the hull in strips, flexible: 'strips <n>' and the modes of the line (line_modes); the strips' coefficients
            // from Ikeda's method with sections (hs), or shares of B1, B2 by length over 'span <x0> <x1>'
            std::vector<flex_mode> fms;
            const int mc0 = line_modes(it, k, fms);
            if(it.has("strips") || !fms.empty())
            {
                const int ns = (int)it.get("strips", 20);
                if(ns < 1) it.fail("strips: one or more");
                std::vector<double> xs, b1, b2;
                if(hs.sec.size() >= 2 && !it.has("simple") && !it.has("span"))
                {
                    try {ikeda_strips(hs, it.get("rho", rho), it.need("amplitude")*M_PI/180.0, 2.0*M_PI/it.need("period"), it.get("speed", 0.0), ns, xs, b1, b2);}
                    catch(const std::exception &e) {it.fail(e.what());}
                }
                else
                {
                    if(!it.has("span")) it.fail("roll_damping strips: Ikeda's method with sections, or 'span <x0> <x1>' (shares of B1, B2 by length)");
                    const int i = it.find("span");
                    const double x0 = it.num(i+1), x1 = it.num(i+2);
                    if(!(x1 > x0)) it.fail("span <x0> <x1>: x1 > x0");
                    for(int q=0; q<ns; ++q) {xs.push_back(x0 + (q + 0.5)*(x1 - x0)/ns); b1.push_back(B1/ns); b2.push_back(B2/ns);}
                }
                std::vector<std::vector<double>> thx;
                for(const flex_mode &fm : fms)
                {
                    std::vector<double> t;
                    for(double x : xs) {Vec3 ax, ts; fm.section(x, ax, ts); t.push_back(ts(0));}
                    thx.push_back(t);
                }
                try {rd->set_strips(m, b1, b2, thx, mc0);}
                catch(const std::exception &e) {it.fail(e.what());}
            }
            m.add_load(std::move(rd));
        }
        else if(k=="fk" || k=="hull_slam" || k=="hull_strips")
        {
            // body-nonlinear Froude-Krylov and hydrostatic loads on the instantaneous wetted surface (coral_fk_load.h);
            // slamming of the hull's sections by the momentum theory (coral_hull_slam.h); what strip theory adds to a zero-speed
            // database: mean drag of the waves, speed terms (coral_hull_strips.h)
            const int b = body_of(it, it.word("body"));
            if(b < 0) it.fail("the ground has no " + k + " load");
            const std::string file = it.word("mesh");
            const double sc = it.get("scale", 1.0);
            const Vec3 at = it.vec("at", Vec3::Zero());
            std::vector<std::array<Vec3,3>> tri;
            try
            {
                const std::string ext = file.size() > 4 ? file.substr(file.size() - 4) : "";
                if(ext == ".stl" || ext == ".STL")
                    tri = panel_mesh::stl_triangles(path(file));             // all of the hull, not only below z = 0
                else
                {
                    const panel_mesh pm = panel_mesh::read(path(file));
                    for(const panel &q : pm.p)
                    {
                        if(q.lid) continue;
                        for(int i=1; i+1<q.nv; ++i)
                        {
                            std::array<Vec3,3> a = {q.v[0], q.v[i], q.v[i+1]};
                            if((a[1] - a[0]).cross(a[2] - a[0]).dot(q.n) < 0.0) std::swap(a[1], a[2]);
                            tri.push_back(a);
                        }
                    }
                }
            }
            catch(const std::exception &e) {it.fail(e.what());}
            if(tri.empty()) it.fail(k + ": no triangles in the mesh");
            for(auto &a : tri)
                for(Vec3 &v : a) v = sc*v + at;
            if(k=="hull_strips")
            {
                only_known(it, {"body", "mesh", "hydro"}, {"scale", "at", "tau", "stations", "no_drag", "no_speed"});
                const std::string hn = it.word("hydro");
                if(!hydros.count(hn)) it.fail("unknown hydro '" + hn + "' (the hydro line must come first)");
                if(!waves) it.fail("hull_strips: no waves");
                const hydro_load *hl = hydros[hn];
                const bool drag = !it.has("no_drag"), sp = !it.has("no_speed");
                if(drag && hl->settings().drift != 0) it.fail("hull_strips: hydro " + hn + " has the drift of its database already (slow_drift): no_drag");
                if(hl->database().nbody() != 1) it.fail("hull_strips: a database of one body");
                if(sp && hl->database().speed > 0.0) it.fail("hull_strips: the database of hydro " + hn + " has the speed already: no_speed");
                std::vector<strip_section> sec;
                try
                {
                    for(const slam_section &q : hull_slam::sections(tri, (int)it.get("stations", 40), 40))
                    {
                        double c, d, S = 0.0;
                        q.breadth(-q.zk, c, d);
                        if(!(c > 0.0)) continue;                 // above the still water
                        for(size_t i=1; i<q.z.size() && q.z[i-1]<-q.zk; ++i)
                        {
                            const double f = std::min(1.0, (-q.zk - q.z[i-1])/(q.z[i] - q.z[i-1]));
                            S += f*(q.z[i] - q.z[i-1])*(2.0*q.c[i-1] + f*(q.c[i] - q.c[i-1]));
                        }
                        const double dm = S/(2.0*c);             // the mean draught
                        sec.push_back({Vec3(q.x, q.y, -dm), q.dx*c*c, -q.zk - dm});
                    }
                    const std::shared_ptr<const hydro_db> db = std::make_shared<hydro_db>(hl->database());
                    m.add_load(std::make_unique<hull_strips>(m, b, sec, [db](double w) -> Vec6 {return db->added_mass(w).col(2);},
                                                             [db](double w) -> Vec6 {return db->damping(w).col(2);}, waves, drag, sp,
                                                             it.get("tau", 5.0), it.word(1)));
                }
                catch(const std::exception &e) {it.fail(e.what());}
                continue;
            }
            // the hull flexible (line_modes)
            std::vector<flex_mode> fms;
            const int mc0 = line_modes(it, k, fms);
            if(k=="hull_slam")
            {
                hull_slam_settings hs;
                hs.rho = it.get("rho", rho);
                hs.speed = it.get("speed", 0.0);
                hs.pileup = it.has("wagner") ? 0.5*M_PI : it.get("pileup", 0.0);
                const int nx = (int)it.get("stations", 40), nz = (int)it.get("levels", 40);
                try
                {
                    auto sl = std::make_unique<hull_slam>(m, b, hull_slam::sections(tri, nx, nz), kin, hs, it.word(1));
                    std::vector<std::vector<double>> uz;
                    for(const flex_mode &fm : fms)
                    {
                        std::vector<double> u;
                        for(const slam_section &q : sl->sec())
                        {
                            Vec3 d; Mat3 G;
                            fm.displacement(Vec3(q.x, q.y, q.zk), d, G);
                            u.push_back(d(2));
                        }
                        uz.push_back(u);
                    }
                    if(!uz.empty()) sl->set_modes(m, uz, mc0);
                    m.add_load(std::move(sl));
                }
                catch(const std::exception &e) {it.fail(e.what());}
                continue;
            }
            fk_settings fs;
            fs.rho = it.get("rho", rho); fs.g = std::fabs(m.gravity(2));
            fs.depth = it.get("depth", waves ? waves->depth() : -1.0);
            fs.speed = it.get("speed", 0.0);
            fs.wheeler = !it.has("no_stretching");
            fs.hydrostatic = !it.has("no_hydrostatics");
            fs.dynamic = !it.has("no_waves");
            fs.linear_fk = it.has("linear_fk");
            fs.displaced = it.has("displaced");
            if(fs.displaced && !fs.linear_fk) it.fail("fk displaced: goes with linear_fk");
            fs.vertical = it.has("vertical");
            if(fs.vertical && !fs.linear_fk) it.fail("fk vertical: goes with linear_fk");
            if(fs.linear_fk && !kin) it.fail("fk linear_fk: no waves");
            auto fk = std::make_unique<fk_load>(m, b, tri, kin, fs, it.word(1));
            if(it.has("heel"))
            {
                if(!fs.linear_fk) it.fail("fk heel: goes with linear_fk");
                if(!fms.empty()) it.fail("fk: heel or modes");
                double rise = 0.0;
                try
                {
                    const std::vector<std::array<Vec3,3>> h = panel_mesh::heeled(tri, m.body(b).x, it.need("heel")*M_PI/180.0, rise);
                    fk->set_mean(h, m.body(b).x + Vec3(0.0, 0.0, rise));
                }
                catch(const std::exception &e) {it.fail(e.what());}
            }
            // 'waterline <file>': the diffracted and radiated waves of a Rankine run (seakeeping ... waterline <file>) in
            // the wetted surface
            if(it.has("waterline"))
            {
                if(!fs.linear_fk || !waves || kin.get() != waves.get())
                    it.fail("fk waterline <file>: with linear_fk and CORAL's own waves (beside the database of the same run)");
                if(it.has("heel") || fs.displaced)
                    it.fail("fk waterline: not with heel or displaced (the file is of the upright hull at her place)");
                try {fk->set_waterline(fk_load::read_waterline(path(it.word("waterline"))), waves);}
                catch(const std::exception &e) {it.fail(e.what());}
            }
            if(!fms.empty())
            {
                std::vector<std::vector<std::array<Vec3,3>>> mu;
                for(const flex_mode &fm : fms)
                {
                    std::vector<std::array<Vec3,3>> u(tri.size());
                    for(size_t q=0; q<tri.size(); ++q)
                        for(int v=0; v<3; ++v)
                        {
                            Mat3 G;
                            fm.displacement(tri[q][v], u[q][v], G);
                        }
                    mu.push_back(u);
                }
                try {fk->set_modes(m, mu, mc0);}
                catch(const std::exception &e) {it.fail(e.what());}
                // 'mode_weight <mass> <zg>': the stiffness of the still-water loads on the modes (flex_geometric), as in the
                // database; the hull at rest below z = 0
                if(it.has("mode_weight"))
                {
                    const int i = it.find("mode_weight");
                    const double mw = it.num(i+1), zg = it.num(i+2);
                    if(!(mw > 0.0) || !fs.hydrostatic) it.fail("mode_weight <mass> <zg>: a positive mass, with the hydrostatic pressure (no no_hydrostatics)");
                    std::vector<const flex_mode*> fp;
                    for(const flex_mode &fm : fms) fp.push_back(&fm);
                    fk->set_mode_stiffness(flex_geometric(panel_mesh::below_water(tri), 0, fp, fs.rho*fs.g, fs.g, mw, zg));
                }
            }
            else if(it.has("mode_weight")) it.fail("mode_weight: with modes");
            m.add_load(std::move(fk));
        }
        else if(k=="mooring")
        {
            const std::string name = it.word(1), type = it.word(2);
            if(group_of_line.count(&it))
            {
                moor_group &g = groups[group_of_line[&it]];
                if(!g.built)
                    build_group(g);
                continue;
            }
            const int ia = it.find("a"), ib = it.find("b");
            if(ia < 0 || ib < 0) it.fail("'a <body> <x y z>' and 'b <body> <x y z>' are required");
            mooring_end ea, eb;
            ea.body = body_of(it, it.word(ia+1)); ea.p = it.vec(ia+2);
            eb.body = body_of(it, it.word(ib+1)); eb.p = it.vec(ib+2);
            const std::vector<line_section> sec = sections_of(it);
            if(sec.size() > 1) it.fail("a quasi-static line has one section (several: a dynamic line)");
            mooring_props p = sec.size()==1 ? sec[0].p : line_props(it);
            // the seabed: at the ground end (the lower of two), none between two bodies (shared lines)
            const double zbed = it.has("no_seabed") ? -1.0e30 : it.get("seabed", default_seabed(ea, eb));
            // pretension: the start value of the length (the quasi-static line: its length, of the elastic catenary)
            const int pe = pretension_end(it, ea, eb);
            if(type=="quasi_static" && pe >= 0) p.L = 0.0;
            pretension_length(it, p, ea.p, eb.p, pe, zbed);
            slugs(it, {&p});
            if(type=="quasi_static")
            {
                if(p.mdot != 0.0) it.fail("flow: in a dynamic line");
                if(pe >= 0)
                {
                    const std::streamsize pr = msg_out->precision(10);
                    (*msg_out)<<"CORAL: mooring line "<<name<<": pretension "<<it.need("pretension")<<" N at end "<<(pe==0 ? "a" : "b")
                              <<", unstretched length "<<p.L<<" m (elastic catenary)"<<std::endl;
                    msg_out->precision(pr);
                }
                m.add_load(std::make_unique<mooring_qs>(m, ea, eb, p, name, zbed));
            }
            else if(type=="dynamic")
            {
                auto l = std::make_unique<mooring_line>(m, ea, eb, p, sec.size()==1 ? sec[0].nseg : (int)it.get("nseg", 20), kin, it.vec("current", Vec3::Zero()),
                                                        zbed, it.get("dt_line", 0.0), name);
                if(pe >= 0)
                {
                    if(it.has("no_static")) it.fail("pretension needs the static start (no no_static)");
                    l->set_pretension(0, it.need("pretension"), pe);
                    l->set_messages(msg_out);
                }
                l->set_exact_kinematics(it.has("exact_kinematics"));
                l->set_static_start(!it.has("no_static"));
                current_profile(it, *l);
                line_outputs(it, *l, 0, 0);
                if((bathy || fluid_bed) && !it.has("seabed"))
                    l->set_seabed(bathy, fluid_bed);
                l->set_pile(pile);
                if(under) l->set_obstacles(std::shared_ptr<line_obstacles>(under, [](line_obstacles*){}));
                clamps(it, *l, 0, 0);
                stiffeners(it, *l, 0, 0);
                bool any = false;
                const mooring_break b = line_break(it, any);
                if(any) l->set_break(0, b);
                if(it.has("settle"))
                    settles.push_back({l.get(), it.need("settle")});
                m.add_load(std::move(l));
            }
            else
                it.fail("mooring type must be quasi_static or dynamic");
        }
        else if(k=="force")
        {
            const int b = body_of(it, it.word("body"));
            auto pf = std::make_unique<point_force>(m, b, it.vec("point", m.body(b).x), it.vec("F", Vec3::Zero()),
                                                    it.vec("M", Vec3::Zero()), it.get("ramp", 0.0), it.word(1));
            pf->until = it.get("until", pf->until);
            if(it.has("file"))
            {
                // F and M in time: 't Fx Fy Fz Mx My Mz' (global), zero outside the table
                std::vector<double> tt;
                std::vector<Vec3> Ft, Mt;
                for(const auto &r : read_table(it, it.word("file"), 7))
                {
                    if(!tt.empty() && r[0] <= tt.back()) it.fail(it.word("file") + ": the times must increase");
                    tt.push_back(r[0]);
                    Ft.emplace_back(r[1], r[2], r[3]);
                    Mt.emplace_back(r[4], r[5], r[6]);
                }
                pf->set_table(tt, Ft, Mt, it.get("scale", 1.0));
                pf->periodic = it.has("periodic");
                if(pf->periodic && tt.size() < 2) it.fail("periodic needs a table of at least two lines");
            }
            else if(it.has("periodic")) it.fail("periodic needs a table (file)");
            if(it.has("frame"))
            {
                const std::string fr = it.word("frame");
                if(fr!="body" && fr!="global") it.fail("frame must be body or global");
                pf->body_frame = fr=="body";
            }
            m.add_load(std::move(pf));
        }
        else if(k=="solid_water")
        {
            // the water's pressure on the surface of an elastic solid (coral_solid_water.h)
            if(!it.has("solid")) it.fail("'solid <name>' is required");
            const auto sp = solids.find(it.word(it.find("solid") + 1));
            const auto bp = breaking.find(it.word(it.find("solid") + 1));
            if(sp==solids.end() && bp==breaking.end()) it.fail("unknown solid '" + it.word(it.find("solid") + 1) + "'");
            solid_water_settings st;
            st.rho = rho;
            st.g = std::fabs(m.gravity(2)) > 0.0 ? std::fabs(m.gravity(2)) : 9.81;
            st.depth = waves ? waves->depth() : -1.0;
            st.sampled = fluid_kin != nullptr;
            st.flooded = it.has("flooded");
            st.wheeler = !it.has("no_stretching");
            if(it.has("axis"))
            {
                const std::string a = it.word(it.find("axis") + 1);
                if(a!="x" && a!="y" && a!="z") it.fail("axis: x, y or z");
                st.axis = a[0] - 'x';
            }
            st.strips = (int)it.get("strips", 12);
            st.Ca = it.get("Ca", 0.0);
            st.Cd = it.get("Cd", 0.0);
            st.D = it.get("D", 0.0);
            if(st.strips < 0 || st.strips > 200) it.fail("strips: 0 to 200");
            if((st.Ca != 0.0 || st.Cd != 0.0) && !(st.D > 0.0)) it.fail("Ca and Cd need the diameter D of the column");
            for(int i=it.find("dry"); i>=0; i=it.find("dry", i+1))
            {
                std::array<Vec3,2> b{Vec3::Constant(-1.0e300), Vec3::Constant(1.0e300)};
                for(int q=0; q<3; ++q)
                {
                    if(it.word(i+1+2*q) != "*") b[0](q) = it.num(i+1+2*q);
                    if(it.word(i+2+2*q) != "*") b[1](q) = it.num(i+2+2*q);
                }
                st.dry.push_back(b);
            }
            if(bp!=breaking.end())
            {
                // on a solid that breaks (coral_breaking_water.h)
                for(const char *w : {"Ca", "Cd", "D", "axis", "strips"})
                    if(it.has(w)) it.fail(std::string(w) + ": not on a breaking_solid (added mass and drag: a Morison load on the bodies)");
                breaking_water_settings bw;
                bw.rho = st.rho;
                bw.g = st.g;
                bw.depth = st.depth;
                bw.sampled = st.sampled;
                bw.wheeler = st.wheeler;
                bw.flooded = st.flooded;
                bw.dry = st.dry;
                bw.hole = it.get("hole", bw.hole);
                bw.Ca = it.get("loose_Ca", bw.Ca);
                bw.Cd = it.get("loose_Cd", bw.Cd);
                if(!(bw.hole >= 0.0) || !(bw.Ca >= 0.0) || !(bw.Cd >= 0.0)) it.fail("hole, loose_Ca and loose_Cd: not negative");
                try {bp->second->set_water(it.has("no_waves") ? nullptr : kin, bw);}
                catch(const std::exception &e) {it.fail(e.what());}
                if(m.msg)
                {
                    const breaking_water &w = *bp->second->water();
                    (*m.msg) << "solid_water " << it.word(1) << ": " << w.wettable_area() << " m2 of the surface can get wet";
                    for(const auto &c : w.compartments()) (*m.msg) << (bw.flooded ? ", open to the sea: " : ", a dry compartment of ") << c.volume << " m3";
                    (*m.msg) << std::endl;
                }
                continue;
            }
            for(const char *w : {"hole", "loose_Ca", "loose_Cd"})
                if(it.has(w)) it.fail(std::string(w) + ": on a breaking_solid only");
            try
            {
                auto sw = std::make_unique<solid_water>(it.word(1), *sp->second, it.has("no_waves") ? nullptr : kin, st);
                if(m.msg) (*m.msg) << "solid_water " << it.word(1) << ": " << sw->wettable_area() << " m2 of the surface can get wet" << std::endl;
                m.add_load(std::move(sw));
            }
            catch(const std::exception &e) {it.fail(e.what());}
        }
        else if(k=="morison" && it.has("member"))
        {
            // distributed Morison loads on a frame member or a superelement member
            const std::string mem = it.word("member");
            member_morison_coef c;
            c.Cd = it.get("Cd", 1.0);
            c.Ca = it.get("Ca", 1.0);
            c.Cm = it.get("Cm", 1.0 + c.Ca);
            c.n = (int)it.get("n", 2);
            c.buoyancy = !it.has("no_buoyancy");
            if(it.has("model"))
            {
                const std::string mo = it.word("model");
                if(mo=="morison") c.model = slender_model::morison;
                else if(mo=="lagrangian") c.model = slender_model::lagrangian;
                else if(mo=="extended") c.model = slender_model::extended;
                else if(mo=="rainey") c.model = slender_model::rainey;
                else if(mo=="kf") c.model = slender_model::kf;
                else it.fail("model must be morison, lagrangian, extended, rainey or kf");
            }
            c.step = it.get("step", -1.0);
            c.plane = it.has("plane");
            // the seabed of CORAL's waves (finite depth): no load in the soil
            if(waves && waves->depth() > 0.0)
                c.seabed = -waves->depth();
            c.seabed = it.get("seabed", c.seabed);      // given: with REEF3D's waves or in still water (no depth here)
            c.wall_pressure = it.has("wall_pressure");
            c.Cp_end = it.get("Cp_end", 1.0);
            c.end_pressure = it.has("end_pressure");
            c.wet_to_swl = it.has("wet_to_swl");
            std::shared_ptr<const point_set> pts;
            std::vector<std::pair<int,int>> elems;
            const double g = std::fabs(m.gravity(2)) > 0.0 ? std::fabs(m.gravity(2)) : 9.81;
            if(stations.count(mem))
            {
                const member_spec &ms = frame_specs[mem];
                c.D = it.get("D", ms.s1.D);
                auto bp = std::make_shared<body_points>();
                const std::vector<int> &st = stations[mem];
                const int n = (int)st.size() - 1;
                auto on_body = [&](int i) {return (i==0 && ms.body1 > -2) || (i==n && ms.body2 > -2);};
                for(int i=0; i<=n; ++i)
                {
                    bp->add(m, st[i], ms.p1 + (double)i/n*(ms.p2 - ms.p1));
                    if(i > 0) elems.emplace_back(i-1, i);
                }
                pts = bp;
                // flooded member: the inner water below the still water level as node mass
                if(it.has("flooded"))
                {
                    const double Din = it.need("flooded"), Ai = 0.25*M_PI*Din*Din;
                    c.Din = Din;
                    c.inner_water.assign(n, 0.0);
                    for(int i=0; i<n; ++i)
                    {
                        const Vec3 pa = ms.p1 + (double)i/n*(ms.p2 - ms.p1), pb = ms.p1 + (double)(i+1)/n*(ms.p2 - ms.p1);
                        // the part of the element below the still water level and above the seabed
                        const double za = pa(2), zb = pb(2), lo = c.seabed==c.seabed ? c.seabed : -1.0e30;
                        double f = 0.0;
                        if(za != zb)
                            f = std::max(0.0, std::min(0.0, std::max(za, zb)) - std::max(lo, std::min(za, zb)))/std::fabs(zb - za);
                        else if(za <= 0.0 && za >= lo)
                            f = 1.0;
                        const double mw = 0.5*rho*Ai*(pb - pa).norm()*f;
                        c.inner_water[i] = 2.0*mw;
                        for(int e=0; e<2; ++e)
                        {
                            const int b = st[i+e];
                            if(b < 0 || mw <= 0.0) continue;
                            if(on_body(i+e)) m.add_point_mass(b, e ? pb : pa, mw);
                            else m.bodies[b].mass += mw;
                        }
                    }
                }
            }
            else if(super_of.count(mem))
            {
                superelement *se = super_of[mem];
                if(it.has("flooded")) it.fail("flooded superelement members: put the inner water into the section mass");
                c.D = it.get("D", se->member_diameter(mem));
                pts = std::shared_ptr<const point_set>(std::shared_ptr<const point_set>(), se);     // owned by the model
                const std::vector<int> nd = se->member_nodes(mem);
                for(size_t i=1; i<nd.size(); ++i) elems.emplace_back(nd[i-1], nd[i]);
            }
            else
                it.fail("unknown member '" + mem + "'");
            if(c.D <= 0.0) it.fail("'D' is required (the section has no diameter)");
            m.add_load(std::make_unique<member_morison>(pts, elems, c, kin, rho, g, it.vec("current", Vec3::Zero()), it.word(1)));
        }
        else if(k=="wind_drag")
        {
            // the wind's drag on frame or superelement members (towers): D and Cd constant or from a table in z
            if(!wind) it.fail("wind_drag needs a wind inflow (wind ...)");
            const int ns = (int)it.get("n", 2.0);
            if(ns < 1) it.fail("n must be at least 1");
            std::vector<double> tz, tD, tC;
            if(it.has("table"))
            {
                const int i0 = it.find("table"), nt = (int)it.num(i0 + 1);
                if(nt < 1) it.fail("table needs at least one row <z D Cd>");
                for(int r=0; r<nt; ++r)
                {
                    tz.push_back(it.num(i0 + 2 + 3*r)); tD.push_back(it.num(i0 + 3 + 3*r)); tC.push_back(it.num(i0 + 4 + 3*r));
                    if(r > 0 && tz[r] <= tz[r-1]) it.fail("table: z must increase");
                }
            }
            auto lerp = [&](const std::vector<double> &y, double z)
            {
                if(z <= tz.front()) return y.front();
                if(z >= tz.back()) return y.back();
                const size_t j = std::upper_bound(tz.begin(), tz.end(), z) - tz.begin();
                const double s = (z - tz[j-1])/(tz[j] - tz[j-1]);
                return (1.0 - s)*y[j-1] + s*y[j];
            };
            const double Cd0 = it.get("Cd", 1.0);
            std::vector<member_wind_drag::element> el;
            int nmem = 0;
            for(int i=it.find("member"); i >= 0; i=it.find("member", i+2))
            {
                const std::string mem = it.word(i+1);
                ++nmem;
                std::shared_ptr<const point_set> pts;
                std::vector<std::pair<int,int>> ends;
                std::vector<Vec3> P;
                double Dsec = 0.0;
                if(stations.count(mem))
                {
                    const member_spec &ms = frame_specs[mem];
                    Dsec = ms.s1.D;
                    auto bp = std::make_shared<body_points>();
                    const std::vector<int> &st = stations[mem];
                    const int n = (int)st.size() - 1;
                    for(int j=0; j<=n; ++j)
                    {
                        P.push_back(ms.p1 + (double)j/n*(ms.p2 - ms.p1));
                        bp->add(m, st[j], P.back());
                        if(j > 0) ends.emplace_back(j-1, j);
                    }
                    pts = bp;
                }
                else if(super_of.count(mem))
                {
                    superelement *se = super_of[mem];
                    Dsec = se->member_diameter(mem);
                    pts = std::shared_ptr<const point_set>(std::shared_ptr<const point_set>(), se);     // owned by the model
                    const std::vector<int> nd = se->member_nodes(mem);
                    for(size_t j=1; j<nd.size(); ++j) ends.emplace_back(nd[j-1], nd[j]);
                    P.resize(se->npoints());
                    for(int j : nd) {Vec3 v, a; se->point_state(m, j, P[j], v, a);}
                }
                else
                    it.fail("unknown member '" + mem + "'");
                for(const auto &ab : ends)
                {
                    member_wind_drag::element e;
                    e.pts = pts; e.a = ab.first; e.b = ab.second;
                    for(int j=0; j<ns; ++j)
                    {
                        const double z = (P[ab.first] + (j + 0.5)/ns*(P[ab.second] - P[ab.first]))(2);
                        const double D = !tz.empty() ? lerp(tD, z) : it.get("D", Dsec);
                        if(D <= 0.0) it.fail("member '" + mem + "': the diameter D is required (the section has none)");
                        e.D.push_back(D);
                        e.Cd.push_back(!tz.empty() ? lerp(tC, z) : Cd0);
                    }
                    el.push_back(e);
                }
            }
            if(nmem == 0) it.fail("'member' is required");
            m.add_load(std::make_unique<member_wind_drag>(std::move(el), wind, rho_air, it.word(1)));
        }
        else if(k=="sheet_wind")
        {
            // the wind on a shell that floats flat on the water: friction, pressure behind the edge, what stands on the edge
            if(!wind) it.fail("sheet_wind needs a wind inflow (wind ...)");
            only_known(it, {"shell", "z", "Cf"}, {"Cp", "Cp_lee", "edge"});
            const std::string sn = it.word("shell");
            if(!shells.count(sn)) it.fail("unknown shell '" + sn + "'");
            sheet_wind::settings s;
            s.rho = rho_air;
            s.z_ref = it.get("z", s.z_ref);
            s.Cf = it.get("Cf", 0.0);
            for(const auto &[key, tab] : {std::make_pair("Cp", &s.Cp), std::make_pair("Cp_lee", &s.Cp_lee)})
            {
                const int i = it.find(key);
                if(i < 0) continue;
                const int n = (int)it.num(i+1);
                if(n < 1) it.fail(std::string(key) + " <n> <distance Cp> ...: at least one row");
                for(int r=0; r<n; ++r)
                    tab->emplace_back(it.num(i + 2 + 2*r), it.num(i + 3 + 2*r));
            }
            if(const int i = it.find("edge"); i >= 0)
            {
                s.CdD_wind = it.num(i+1);
                s.CdD_lee = it.num(i+2);
            }
            if(!(s.z_ref > 0.0) || s.Cf < 0.0 || s.CdD_wind < 0.0 || s.CdD_lee < 0.0) it.fail("z > 0, Cf and edge not negative");
            try
            {
                m.add_load(std::make_unique<sheet_wind>(m, *shells[sn], wind, s, it.word(1)));
            }
            catch(const std::exception &e) {it.fail(e.what());}
        }
        else if(k=="slam")
        {
            // slamming of breaking waves on a frame or superelement member (coral_member_slam.h)
            const std::string mem = it.word("member");
            member_slam_coef c;
            if(it.has("model"))
            {
                const std::string mo = it.word("model");
                if(mo=="wo") c.model = slam_model::wo;
                else if(mo=="goda") c.model = slam_model::goda;
                else if(mo=="cw") c.model = slam_model::cw;
                else if(mo=="custom") c.model = slam_model::custom;
                else it.fail("model must be wo, goda, cw or custom");
            }
            c.lambda = it.get("lambda", c.lambda);
            if(c.model == slam_model::custom)
            {
                c.cs0 = it.need("cs0");
                c.tau_end = it.need("tau");
                c.constant = it.has("constant");
                if(c.tau_end <= 0.0) it.fail("'tau' must be > 0");
            }
            if(it.has("trigger"))
            {
                const std::string tr = it.word("trigger");
                if(tr=="breaking") c.trigger = slam_trigger::breaking;
                else if(tr=="kinematic") c.trigger = slam_trigger::kinematic;
                else if(tr=="time") c.trigger = slam_trigger::time;
                else it.fail("trigger must be breaking, kinematic or time");
            }
            if(c.trigger == slam_trigger::kinematic)
                c.Bc = it.get("B", c.Bc);
            c.period = it.get("period", -1.0);
            c.depth = it.get("depth", -1.0);
            if(c.trigger == slam_trigger::time)
            {
                const int i = it.find("at");
                if(i < 0) it.fail("trigger time: 'at <t1> [<t2> ...]' is required");
                for(int j=i+1; j<(int)it.t.size(); ++j)
                {
                    try {size_t n; const double v = std::stod(it.t[j], &n); if(n != it.t[j].size()) break; c.times.push_back(v);}
                    catch(...) {break;}
                }
                if(c.times.empty()) it.fail("trigger time: no times after 'at'");
                c.eta_b = it.get("eta", -1.0);
            }
            {
                const int iv = it.find("velocity");
                if(iv >= 0 && iv + 1 < (int)it.t.size() && it.is(iv+1, "crest")) c.crest_velocity = true;
                else c.V = it.get("velocity", -1.0);
            }
            if(c.period <= 0.0 && (c.trigger == slam_trigger::kinematic || (c.V <= 0.0 && !c.crest_velocity)))
                it.fail("'period' is required (the celerity of the kinematic trigger and of the impact velocity)");
            if(c.period > 0.0 && c.depth <= 0.0)
                sample_bed = true;
            c.vfac = it.get("vfac", 1.0);
            c.n = (int)it.get("n", 4);
            if(c.lambda <= 0.0 || c.lambda > 1.0) it.fail("'lambda' must be in (0, 1]");
            std::shared_ptr<const point_set> pts;
            std::vector<std::pair<int,int>> elems;
            const double g = std::fabs(m.gravity(2)) > 0.0 ? std::fabs(m.gravity(2)) : 9.81;
            if(stations.count(mem))
            {
                const member_spec &ms = frame_specs[mem];
                c.D = it.get("D", ms.s1.D);
                auto bp = std::make_shared<body_points>();
                const std::vector<int> &st = stations[mem];
                const int n = (int)st.size() - 1;
                for(int i=0; i<=n; ++i)
                {
                    bp->add(m, st[i], ms.p1 + (double)i/n*(ms.p2 - ms.p1));
                    if(i > 0) elems.emplace_back(i-1, i);
                }
                pts = bp;
            }
            else if(super_of.count(mem))
            {
                superelement *se = super_of[mem];
                c.D = it.get("D", se->member_diameter(mem));
                pts = std::shared_ptr<const point_set>(std::shared_ptr<const point_set>(), se);     // owned by the model
                const std::vector<int> nd = se->member_nodes(mem);
                for(size_t i=1; i<nd.size(); ++i) elems.emplace_back(nd[i-1], nd[i]);
            }
            else
                it.fail("unknown member '" + mem + "'");
            if(c.D <= 0.0) it.fail("'D' is required (the section has no diameter)");
            if(!kin && (c.trigger != slam_trigger::time || c.V <= 0.0 || c.eta_b <= 0.0))
                it.fail("slam needs waves or fluid_kinematics (without them: trigger time with velocity and eta, along x)");
            m.add_load(std::make_unique<member_slam>(pts, elems, c, kin, rho, g, it.word(1)));
        }
        else if(k=="strip_member")
        {
            // strip theory with nonlinear hydrostatics for a rigid floater (coral_strip_hydro.h)
            strip_member sm;
            sm.p1 = it.need_vec("p1");
            sm.p2 = it.need_vec("p2");
            sm.D = it.need("D");
            // drag_only: the viscous part beside a potential-flow model (HydroDyn's PropPot): drag on the members and
            // the end faces, no buoyancy, Froude-Krylov, diffraction, added mass or end pressure
            const bool dro = it.has("drag_only");
            sm.Cd = it.get("Cd", 1.0);
            sm.Ca = it.get("Ca", dro ? 0.0 : 1.0);
            sm.Cm = it.get("Cm", dro ? 0.0 : 1.0 + sm.Ca);
            sm.n = (int)it.get("n", 20);
            sm.end1 = it.has("end1");
            sm.end2 = it.has("end2");
            sm.Ca_end = it.get("Ca_end", dro ? 0.0 : 1.0);
            sm.Cd_end = it.get("Cd_end", 1.0);
            sm.buoyancy = !dro && !it.has("no_buoyancy");
            sm.end_pressure = !dro;
            const int b = body_of(it, it.word("body"));
            if(b < 0) it.fail("strip_member needs a body");
            const double g = std::fabs(m.gravity(2)) > 0.0 ? std::fabs(m.gravity(2)) : 9.81;
            auto sh = std::make_unique<strip_hydro>(m, b, std::vector<strip_member>{sm}, kin, rho, g, it.vec("current", Vec3::Zero()), it.word(1));
            sh->exact_kinematics = it.has("exact_kinematics");
            m.add_load(std::move(sh));
        }
        else if(k=="morison")
        {
            morison_member mb;
            mb.p1 = it.need_vec("p1");
            mb.p2 = it.need_vec("p2");
            mb.D = it.need("D");
            mb.Cd = it.get("Cd", 1.0);
            mb.Ca = it.get("Ca", 1.0);
            mb.Cm = it.get("Cm", 1.0 + mb.Ca);
            mb.n = (int)it.get("n", 20);
            const int b = body_of(it, it.word("body"));
            m.add_load(std::make_unique<morison_load>(m, b, std::vector<morison_member>{mb}, kin, rho, it.vec("current", Vec3::Zero()), it.word(1)));
        }
        else if(k=="fluid_body")
        {
            // body driven by the resolved fluid of REEF3D (coral/reef3d): one fluid load for all of them
            fluid_body_spec fb;
            fb.body = body_of(it, it.word(1));
            if(fb.body < 0) it.fail("the ground cannot be a fluid body");
            fb.n = (int)it.get("n", (double)(fluid_bodies.size() + fluid_members.size()));
            fb.own_mass = it.has("own_mass");
            fb.one_way = it.has("one_way");
            fb.excitation = it.has("excitation");
            if(fb.excitation && !fb.one_way) it.fail("excitation needs one_way");
            const int ia = it.find("added_mass");
            if(ia >= 0)
            {
                if(fb.one_way) it.fail("added_mass is for two-way bodies, not one_way");
                for(int d=0; d<6; ++d)
                {
                    fb.added_mass(d) = it.num(ia+1+d);
                    if(fb.added_mass(d) < 0.0) it.fail("added_mass must not be negative");
                }
            }
            for(const auto &o : fluid_bodies)
            {
                if(o.body == fb.body) it.fail("body '" + it.word(1) + "' is a fluid body twice");
                if(o.n == fb.n) it.fail("REEF3D body " + std::to_string(fb.n) + " mapped twice");
            }
            for(const auto &o : fluid_members)
                if(o.n == fb.n && !fb.one_way) it.fail("REEF3D body " + std::to_string(fb.n) + " is a fluid_member: as fluid_body only one_way");
            fluid_bodies.push_back(fb);
        }
        else if(k=="fluid_member")
        {
            // distributed one-way loads of a REEF3D 6DOF body on a frame or superelement member
            const std::string mem = it.word("member");
            std::shared_ptr<const point_set> pts;
            std::vector<std::pair<int,int>> elems;
            if(stations.count(mem))
            {
                const member_spec &ms = frame_specs[mem];
                auto bp = std::make_shared<body_points>();
                const std::vector<int> &st = stations[mem];
                const int n = (int)st.size() - 1;
                for(int i=0; i<=n; ++i)
                {
                    bp->add(m, st[i], ms.p1 + (double)i/n*(ms.p2 - ms.p1));
                    if(i > 0) elems.emplace_back(i-1, i);
                }
                pts = bp;
            }
            else if(super_of.count(mem))
            {
                superelement *se = super_of[mem];
                pts = std::shared_ptr<const point_set>(std::shared_ptr<const point_set>(), se);
                const std::vector<int> nd = se->member_nodes(mem);
                for(size_t i=1; i<nd.size(); ++i) elems.emplace_back(nd[i-1], nd[i]);
            }
            else
                it.fail("unknown member '" + mem + "'");
            if(elems.empty()) it.fail("member '" + mem + "' has no elements");
            Vec3 pa, pb, v, a;
            pts->point_state(m, elems.front().first, pa, v, a);
            pts->point_state(m, elems.back().second, pb, v, a);
            const int ns = (int)it.get("strips", (double)(2*elems.size()));
            auto l = std::make_unique<member_fluid_load>(m, pts, elems, pa, pb, ns, it.word(1));
            l->order = (int)it.get("order", 2.0);
            l->excitation = it.has("excitation");
            fluid_member_spec fm;
            fm.load = l.get();
            fm.n = (int)it.get("n", (double)(fluid_bodies.size() + fluid_members.size()));
            for(const auto &o : fluid_bodies)
                if(o.n == fm.n && !o.one_way) it.fail("REEF3D body " + std::to_string(fm.n) + " is a two-way fluid_body");
            for(const auto &o : fluid_members)
                if(o.n == fm.n) it.fail("REEF3D body " + std::to_string(fm.n) + " mapped twice");
            fluid_members.push_back(fm);
            m.add_load(std::move(l));
        }
        else if(k=="rotor")
        {
            // wind turbine rotor with rigid blades, drivetrain and generator (coral/aero/coral_rotor.h)
            if(!wind) it.fail("rotor needs a wind inflow (wind ...)");
            rotor_spec sp;
            sp.name = it.word(1);
            sp.B = (int)it.get("blades", 3.0);
            sp.hub = it.need_vec("hub");
            sp.axis = it.need_vec("axis");
            if(sp.axis.norm() <= 0.0) it.fail("axis must not be zero");
            sp.R_hub = it.need("R_hub");
            std::string msg;
            if(!read_aerodyn_blade(path(it.word("blade")), sp.R_hub, sp.stations, msg)) it.fail(msg);
            const int ia = it.find("airfoils");
            if(ia < 0) it.fail("'airfoils <n> <file 1> .. <file n>' is required");
            const int na = (int)it.num(ia+1);
            for(int q=0; q<na; ++q)
            {
                airfoil af;
                if(!airfoil::read(path(it.word(ia+2+q)), af, msg)) it.fail(msg);
                sp.airfoils.push_back(af);
            }
            if(it.has("structure") && !blade_structure::read(path(it.word("structure")), sp.structure, msg)) it.fail(msg);
            sp.hub_mass = it.get("hub_mass", 0.0);
            const int ij = it.find("hub_inertia");
            if(ij >= 0)
            {
                sp.hub_J = it.num(ij+1);
                double v;
                if(ij+2 < (int)it.t.size()) {try {size_t n; v = std::stod(it.t[ij+2], &n); if(n==it.t[ij+2].size()) sp.hub_Jt = v;} catch(...) {}}
            }
            sp.precone = it.get("precone", 0.0)*deg;
            sp.azimuth0 = it.get("azimuth", 0.0)*deg;
            sp.ccw = it.has("ccw");
            if(it.has("nacelle")) sp.nacelle = body_of(it, it.word("nacelle"));
            sp.omega0 = it.get("rpm", 0.0)*M_PI/30.0;
            sp.pitch = it.get("pitch", 0.0)*deg;
            if(it.has("pitch_file"))
            {
                if(!joint_force::read_table(path(it.word("pitch_file")), sp.pitch_t, sp.pitch_v, msg)) it.fail(msg);
                for(double &x : sp.pitch_v) x *= deg;
            }
            sp.dt.N = it.get("gearbox", 1.0);
            sp.J_gen = it.get("gen_inertia", 0.0);
            const int is = it.find("shaft");
            if(is >= 0) {sp.dt.k = it.num(is+1); sp.dt.c = it.num(is+2);}
            sp.dt.eta = it.get("efficiency", 1.0);
            const int ig = it.find("generator");
            if(ig >= 0)
            {
                const std::string g = it.word(ig+1);
                if(g=="none") sp.dt.law = generator_law::none;
                else if(g=="constant") {sp.dt.law = generator_law::constant; sp.dt.T = it.num(ig+2);}
                else if(g=="slip") {sp.dt.law = generator_law::slip; sp.dt.slope = it.num(ig+2); sp.dt.omega_sync = it.num(ig+3)*M_PI/30.0;}
                else if(g=="k_omega2")
                {
                    sp.dt.law = generator_law::k_omega2;
                    sp.dt.K = it.num(ig+2);
                    double v;
                    if(ig+3 < (int)it.t.size()) {try {size_t n; v = std::stod(it.t[ig+3], &n); if(n==it.t[ig+3].size()) sp.dt.T = v;} catch(...) {}}
                }
                else it.fail("generator must be none, constant <T>, slip <slope> <rpm> or k_omega2 <K> [<T_max>]");
            }
            sp.pitch_joints = it.has("pitch_joints");
            sp.pitch_freq = it.get("pitch_freq", sp.pitch_freq);
            sp.pitch_zeta = it.get("pitch_zeta", sp.pitch_zeta);
            sp.pitch_ki = it.get("pitch_ki", sp.pitch_ki);
            sp.blade_elements = (int)it.get("blade_elements", 0.0);
            sp.blade_beta = it.get("blade_beta", sp.blade_beta);
            if(const int iz = it.find("blade_zeta"); iz >= 0)
            {
                for(int j=iz+1; j<(int)it.t.size(); ++j)
                {
                    char *e; const double x = std::strtod(it.t[j].c_str(), &e);
                    if(*e != 0 || e == it.t[j].c_str()) break;
                    sp.blade_zeta.push_back(x);
                }
                if(sp.blade_zeta.empty()) it.fail("blade_zeta: the damping ratios of the blade's first modes");
                if(it.has("blade_beta")) it.fail("blade_zeta or blade_beta, not both");
                if(sp.blade_elements < 1) it.fail("blade_zeta needs flexible blades (blade_elements)");
            }
            sp.ea_per_mass = it.get("ea_per_mass", sp.ea_per_mass);
            sp.gj_factor = it.get("gj_factor", sp.gj_factor);
            if(sp.blade_elements < 0) it.fail("blade_elements must not be negative");
            sp.aero.rho = rho_air;
            sp.aero.skew = !it.has("no_skew");
            sp.aero.bem.skew_loss = !it.has("skew_no_loss");
            sp.aero.bem.tip_loss = !it.has("no_tip_loss");
            sp.aero.bem.hub_loss = !it.has("no_hub_loss");
            sp.aero.bem.tangential = !it.has("no_tangential");
            sp.aero.bem.induction = !it.has("no_induction");
            sp.aero.bem.drag_in_induction = !it.has("no_drag_induction");
            sp.aero.dyn_inflow.on = it.has("dynamic_inflow");
            sp.aero.dyn_inflow.tau1 = it.get("di_tau1", 0.0);
            sp.aero.dyn_inflow.k = it.get("di_k", sp.aero.dyn_inflow.k);
            if(it.has("dynamic_stall"))
            {
                const std::string ds = it.word("dynamic_stall");
                if(ds=="oye") sp.aero.dyn_stall.model = 1;
                else if(ds=="hgm") sp.aero.dyn_stall.model = 2;
                else it.fail("dynamic_stall must be oye or hgm");
                sp.aero.dyn_stall.T_f0 = it.get("ds_T_f0", -1.0);
                sp.aero.dyn_stall.T_p = it.get("ds_T_p", -1.0);
            }
            const int it_ = it.find("tower");
            if(it_ >= 0)
            {
                sp.aero.tower = true;
                sp.aero.tower_base = it.vec(it_+1);
                sp.aero.tower_top = it.vec(it_+4);
                sp.aero.D_base = it.num(it_+7);
                sp.aero.D_top = it.num(it_+8);
                if(it.has("tower_body")) sp.aero.tower_body = body_of(it, it.word("tower_body"));
            }
            try
            {
                const rotor_handles h = build_rotor(m, wakes ? wakes->inflow(wakes->size()) : wind, sp);
                if(wakes) wakes->add_rotor(h.aero, sp.name);
                rotors[sp.name] = h;
                rotor_specs_[sp.name] = sp;
                joints[sp.name + "_shaft"] = h.shaft;
                if(h.gen_joint) joints[sp.name + "_gen_shaft"] = h.gen_joint;
                for(size_t q=0; q<h.pitch_joints.size(); ++q) joints[sp.name + "_pitch" + std::to_string(q + 1)] = h.pitch_joints[q];
            }
            catch(const std::exception &e) {it.fail(e.what());}
        }
        else if(k=="controller")
        {
            const std::string rn = it.word("rotor");
            if(!rotors.count(rn)) it.fail("unknown rotor '" + rn + "' (the rotor line must come first)");
            rotor_handles &h = rotors[rn];
            const rotor_spec &sp = rotor_specs_[rn];
            const double N = sp.dt.N, rpm = M_PI/30.0;
            turbine_controller_settings cs;
            // the rated power: P_rated is the mechanical power at the generator shaft (DISCON's VS_RtPwr),
            // P_electrical the generator's output, P_rated = P_electrical/efficiency of the rotor's drivetrain
            if(it.has("P_rated") && it.has("P_electrical"))
                it.fail("P_rated (mechanical) and P_electrical (P_rated = P_electrical/efficiency): give one of them");
            const bool has_P = it.has("P_rated") || it.has("P_electrical");
            const double P_in = it.has("P_electrical") ? it.need("P_electrical")/sp.dt.eta : it.get("P_rated", cs.P_rated);
            if(it.has("tune"))
            {
                if(!has_P) it.fail("tune needs P_rated (mechanical) or P_electrical");
                const double Pr = P_in, Or = it.need("rpm_rated")*rpm;
                rotor_def rd;
                rd.B = sp.B; rd.R_hub = sp.R_hub; rd.R_tip = sp.stations.back().r; rd.stations = sp.stations; rd.airfoils = sp.airfoils;
                const rotor_tuning tu = tune_rotor(rd, rho_air, Pr, Or, 25.0, sp.aero.bem);
                // a tip-speed limited rotor (the k omega^2 curve at lambda_opt reaches the rated power below the rated speed)
                // needs its own K below Pr/Omega_rated^3 (region 2 then runs above lambda_opt), given with K
                if(tu.K*Or*Or*Or >= Pr && !it.has("K"))
                    it.fail("the k omega^2 curve reaches the rated power below the rated speed (K Omega_rated^3 = "
                            + std::to_string(tu.K*Or*Or*Or) + " W at lambda_opt): lower rpm_rated, raise P_rated or give K "
                            "(N m s^2 on the generator side; the NREL 5 MW: K Omega_rated^3 = 0.82 of the rated power)");
                if(it.has("K") && it.need("K")*N*N*N*Or*Or*Or >= Pr)
                    it.fail("K: K Omega_rated^3 must stay below P_rated (the mechanical rated power, " + std::to_string(Pr)
                            + " W; with P_electrical: P_electrical/efficiency; region 2.5 between them)");
                if(it.has("write") && !tu.write(path(it.word("write")))) it.fail("cannot write " + it.word("write"));
                const double wref = N*Or;
                cs.w_ref = wref;
                cs.w_rated = 0.99*wref;
                cs.w_cutin = 0.571*wref;
                cs.w_rgn2 = 0.742*wref;
                cs.P_rated = Pr;
                cs.K = tu.K/(N*N*N);
                cs.T_max = 1.1*Pr/cs.w_rated;
                cs.T_rate = 0.35*Pr/cs.w_rated;
                cs.theta_K = tu.theta_K;
                const double J = h.J + sp.J_gen*N*N;
                turbine_controller_settings::pi_gains(J, Or, N, tu.dPdtheta0, it.get("omega_n", 0.6), it.get("zeta", 0.7), cs.KP, cs.KI);
                if(it.has("floating"))
                {
                    // the drivetrain model of the compensation at U_float (1.25 U_rated)
                    const double Uf = it.get("U_float", 1.25*tu.U_rated);
                    const rotor_sensitivity rs = rotor_sensitivities(rd, tu, rho_air, Pr, Or, Uf, sp.aero.bem);
                    cs.float_A = (rs.dQ_dOmega + (Uf > tu.U_rated ? Pr/(rs.Omega*rs.Omega) : -2.0*tu.K*rs.Omega))/J;
                    cs.float_B = -N*rs.dQ_dU/J;
                }
            }
            else if(it.has("floating") && !(it.has("float_A") && it.has("float_B")))
                it.fail("floating without tune needs float_A and float_B");
            cs.float_A = it.get("float_A", cs.float_A);
            cs.float_B = it.get("float_B", cs.float_B);
            cs.float_gain = it.get("float_gain", cs.float_gain);
            if(cs.floating() && cs.float_A >= 0.0) it.fail("float_A must be negative (a stable drivetrain model)");
            cs.K = it.get("K", cs.K);
            cs.w_cutin = it.get("rpm_cutin", cs.w_cutin/rpm)*rpm;
            cs.w_rgn2 = it.get("rpm_rgn2", cs.w_rgn2/rpm)*rpm;
            cs.w_rated = it.get("rpm_rated_torque", cs.w_rated/rpm)*rpm;
            if(!it.has("tune")) cs.P_rated = P_in;
            cs.slip = it.get("slip", cs.slip);
            cs.T_max = it.get("T_max", cs.T_max);
            cs.T_rate = it.get("T_rate", cs.T_rate);
            cs.T_rgn3 = it.get("T_rgn3", cs.T_rgn3);
            if(cs.T_rgn3 < 0.0) it.fail("T_rgn3 must be >= 0 (0: constant power in region 3)");
            cs.pitch_rgn3 = it.get("pitch_rgn3", cs.pitch_rgn3/deg)*deg;
            cs.w_ref = it.get("rpm_ref", cs.w_ref/rpm)*rpm;
            cs.KP = it.get("KP", cs.KP);
            cs.KI = it.get("KI", cs.KI);
            cs.theta_K = it.get("theta_K", cs.theta_K/deg)*deg;
            cs.theta_min = it.get("theta_min", cs.theta_min/deg)*deg;
            cs.theta_max = it.get("theta_max", cs.theta_max/deg)*deg;
            cs.theta_rate = it.get("theta_rate", cs.theta_rate/deg)*deg;
            cs.omega_c = it.get("corner", cs.omega_c/(2.0*M_PI))*2.0*M_PI;
            cs.dt = it.get("dt", 0.0);
            cs.pitch_control = !it.has("no_pitch");
            cs.torque_control = !it.has("no_torque");
            controller_load::io f;
            drivetrain *dt = h.drive;
            if(cs.torque_control) dt->settings.law = generator_law::command;
            f.speed = [dt](const model &mm) {return dt->omega_hss(mm);};
            f.torque = [dt](const model &mm) {return dt->generator_torque(mm);};
            f.set_torque = [dt](double T) {dt->set_torque_command(T);};
            if(h.pitch)
            {
                pitch_actuator *pa = h.pitch;
                f.pitch = [pa](const model &mm) {return pa->angle(mm, 0);};
                f.set_pitch = [pa](double th) {pa->set_command_all(th);};
            }
            else
            {
                rotor_aero *ra = h.aero;
                const int B = sp.B;
                f.pitch = [ra](const model&) {return ra->pitch(0, 0.0);};
                f.set_pitch = [ra, B](double th) {ra->set_pitch_table({}, {}); for(int q=0; q<B; ++q) ra->set_pitch(q, th);};
            }
            if(cs.floating())
            {
                // the hub centre's velocity along the shaft (turned with the hub; downwind positive)
                const int hb = h.hub;
                const Vec3 e0 = sp.axis.normalized();
                f.nacelle_velocity = [hb, e0](const model &mm)
                {
                    const rigid_body &b = mm.body(hb);
                    return b.v.dot(b.R*b.R0.transpose()*e0);
                };
            }
            m.add_load(std::make_unique<controller_load>(cs, f, it.word(1)));
        }
        else if(k=="modal_damping")
        {
            // a chain of frame members (a tower) damped mode by mode (coral_beam_modes.h)
            const int im = it.find("members"), iz = it.find("zeta");
            if(im < 0 || iz < 0) it.fail("'members <m1> ...' and 'zeta <z1> ...' are required");
            static const std::set<std::string> stop = {"members", "zeta", "tip_mass", "beta"};
            std::vector<beam_element*> el;
            std::vector<int> held;
            int tip = -1, foot = -1;
            bool ground = false;
            for(int i=im+1; i<(int)it.t.size() && !stop.count(it.t[i]); ++i)
            {
                const std::string mem = it.word(i);
                if(super_of.count(mem)) it.fail("member '" + mem + "' belongs to a superelement: its zeta damps it mode by mode");
                if(!stations.count(mem)) it.fail("unknown member '" + mem + "'");
                const member_spec &ms = frame_specs[mem];
                if(ms.beta > 0.0) it.fail("member '" + mem + "' has a beta of its own: leave it out (the modes above get 2 zeta_n/w_n, or this item's beta)");
                const std::vector<int> &st = stations[mem];
                if(ms.body1 > -1) held.push_back(ms.body1);
                if(ms.body2 > -1) held.push_back(ms.body2);
                ground = ground || ms.body1==-1 || ms.body2==-1;
                if(foot < 0) foot = st.front();
                tip = st.back();
                for(size_t e=0; e+1<st.size(); ++e)
                    for(const auto &l : m.load_list)
                        if(l->name()==mem + ".e" + std::to_string(e))
                            if(auto *b = dynamic_cast<beam_element*>(l.get()))
                            {
                                if(b->modal_damped()) it.fail("member '" + mem + "' is damped twice");
                                el.push_back(b);
                                break;
                            }
            }
            if(held.empty() && !ground) held.push_back(foot);     // a tower on a node of the frame under it
            std::vector<double> z;
            for(int i=iz+1; i<(int)it.t.size() && !stop.count(it.t[i]); ++i) z.push_back(it.num(i));
            try
            {
                const auto &md = static_cast<const beam_modal_damping&>(m.add_load(std::make_unique<beam_modal_damping>(m, el, held, z,
                    it.word(1), it.get("tip_mass", 0.0), tip, it.get("beta", -1.0))));
                std::cout<<"modal_damping "<<it.word(1)<<":";
                for(size_t j=0; j<z.size(); ++j) std::cout<<" "<<md.frequencies()[j]<<" Hz "<<100.0*z[j]<<" %"<<(j+1<z.size() ? "," : "");
                std::cout<<"; above beta "<<md.beta()<<" s"<<std::endl;
            }
            catch(const std::exception &e)
            {
                if(std::string(e.what()).rfind("CORAL input", 0)==0) throw;
                it.fail(e.what());
            }
        }
        else if(k=="beam_sensor")
        {
            const std::string en = it.word("element");
            const beam_element *be = nullptr;
            for(const auto &l : m.load_list)
                if(l->name()==en)
                    if((be = dynamic_cast<const beam_element*>(l.get()))) break;
            if(!be) it.fail("no beam element '" + en + "' (members: <member>.e<k>, k from 0; rotor blades: <rotor>_b<k>e<i>.e0)");
            m.add_load(std::make_unique<beam_sensor>(*be, it.word(1)));
        }
        else if(k=="member_sensor")
        {
            // the section forces of a frame or superelement member at one of its ends (coral_superelement.h)
            const std::string mem = it.word("member");
            const std::string end = it.has("end") ? it.word("end") : "a";
            if(end!="a" && end!="b") it.fail("end must be a or b");
            const bool at_b = end=="b";
            if(stations.count(mem))
            {
                const int n = (int)stations[mem].size() - 1;
                const std::string en = mem + ".e" + std::to_string(at_b ? n - 1 : 0);
                const beam_element *be = nullptr;
                for(const auto &l : m.load_list)
                    if(l->name()==en)
                        if((be = dynamic_cast<const beam_element*>(l.get()))) break;
                if(!be) it.fail("no beam element '" + en + "' of member '" + mem + "'");
                m.add_load(std::make_unique<member_sensor>(*be, at_b, it.word(1)));
            }
            else if(super_of.count(mem))
            {
                const superelement *se = super_of[mem];
                const std::vector<int> es = se->member_elements(mem);
                if(es.empty()) it.fail("member '" + mem + "' has no elements");
                // the static correction of the modes left out (default on)
                const std::string sc = it.has("static_correction") ? it.word("static_correction") : "on";
                if(sc!="on" && sc!="off") it.fail("static_correction must be on or off");
                m.add_load(std::make_unique<member_sensor>(*se, at_b ? es.back() : es.front(), at_b, it.word(1), sc=="on"));
            }
            else
                it.fail("unknown member '" + mem + "'");
        }
        else if(k=="wind_probe")
        {
            if(!wind) it.fail("wind_probe needs a wind inflow (wind ...)");
            const int b = it.has("body") ? body_of(it, it.word("body")) : -1;
            m.add_load(std::make_unique<wind_probe>(m, wakes ? wakes->inflow(-1) : wind, b, it.vec(2), it.word(1)));
        }
        else if(k=="lift_section")
        {
            if(it.t.size()==3 && it.is(2, "frictionless"))
            {
                lifting_section s = lifting_section::frictionless();
                s.name = it.word(1);
                if(lift_sections.count(s.name)) it.fail("lift_section '" + s.name + "' defined twice");
                lift_sections[s.name] = s;
                continue;
            }
            {
                item w = it;                // without the files of 'polars'
                const int ip = w.find("polars");
                if(ip >= 0) while(ip < (int)w.t.size() && w.t[ip]!="flip" && w.t[ip]!="whole") w.t.erase(w.t.begin() + ip);
                only_known(w, {"polar", "rotor"}, {"whole", "flip"});
            }
            // the section (or the whole surface) of sails and foils (coral_lifting.h)
            lifting_section s;
            s.name = it.word(1);
            if(lift_sections.count(s.name)) it.fail("lift_section '" + s.name + "' defined twice");
            std::string msg;
            if(it.has("rotor"))
            {
                if(!lifting_section::read_rotor(path(it.word("rotor")), s, msg)) it.fail(msg);
                if(it.has("flip")) it.fail("flip is for polars");
                if(!it.has("whole") && m.msg)
                    (*m.msg) << "CORAL: lift_section " << s.name << ": a rotor from section data: the separation at its ends and end "
                             << "plates are not in it; with the coefficients of a whole rotor add 'whole'" << std::endl;
            }
            else
            {
                double e = 0.0;
                const int ip = it.find("polars");
                if(ip >= 0)
                {
                    // the polars of a family of sections: <camber> <file> ...
                    if(it.has("polar")) it.fail("either polar or polars");
                    if(it.has("whole")) it.fail("polars are for sections, not for a whole sail");
                    for(int i=ip+1; i<(int)it.t.size() && it.t[i]!="flip" && it.t[i]!="whole"; i+=2)
                    {
                        lifting_section q;
                        const double h = it.num(i);
                        if(!airfoil::read(path(it.word(i+1)), q.af, msg)) it.fail(msg);
                        if(q.af.tables.size() != 1) it.fail("polars: files with one table");
                        if(!s.family.empty() && h <= s.family.back().first) it.fail("polars <camber> <file> ...: the cambers must increase");
                        const double x = q.complete();
                        if(x > 0.0) e = e > 0.0 ? std::min(e, x) : x;
                        s.family.push_back({h, q.af});
                    }
                    if(s.family.empty()) it.fail("polars <camber> <file> [<camber> <file> ...]");
                    s.af = s.family.front().second;
                }
                else
                {
                    if(!airfoil::read(path(it.word("polar")), s.af, msg)) it.fail(msg);
                    e = s.complete();
                }
                if(e > 0.0 && m.msg)
                    (*m.msg) << "CORAL: lift_section " << s.name << ": the polar ends at " << e/deg
                             << " deg; from its ends on it goes over to a flat plate" << std::endl;
            }
            s.whole = it.has("whole");
            s.flip = it.has("flip");
            lift_sections[s.name] = s;
        }
        else if(k=="sail" || k=="foil")
        {
            // a lifting surface in the wind (sail) or in the water (foil); all of one medium in one lifting line system
            const bool air = k=="sail";
            only_known(it, {"body", "section", "planform", "control_file", "shape"},
                       {"root", "tip", "chord", "twist", "elements", "angle", "incidence", "rpm", "spin", "rate", "limit", "helm", "Ki",
                        "current", "pivot", "quasi_steady", "no_waves", "waves_with_current", "panels"});
            if(air && !wind) it.fail("sail needs a wind inflow (wind ...)");
            lifting_surface d;
            d.name = it.word(1);
            d.body = body_of(it, it.word("body"));
            const std::string sec = it.word("section");
            if(!lift_sections.count(sec)) it.fail("unknown lift_section '" + sec + "' (its line must come first)");
            d.section = lift_sections[sec];
            const bool rot = d.section.rotor;
            const bool soft = it.has("shape");
            if(!soft && d.section.thin) it.fail("lift_section '" + sec + "' without friction: for a sail with 'shape'");
            if(!soft && !d.section.family.empty()) it.fail("lift_section '" + sec + "' has polars for cambers: they need a sail with 'shape'");
            if(soft)
            {
                // a soft sail by its sections: root, tip and planform follow from them
                if(!air) it.fail("shape is for sails");
                if(rot || d.section.whole) it.fail("shape is for a sail with a polar of its sections");
                for(const char *q : {"root", "tip", "chord", "twist", "planform"})
                    if(it.has(q)) it.fail(std::string("shape gives the planform: no '") + q + "'");
                std::string msg;
                if(!read_sail_sections(path(it.word("shape")), d.shape, msg)) it.fail(msg);
                d.panels = (int)it.get("panels", 10.0);
                if(d.panels < 2 || d.panels > 60) it.fail("panels: 2 to 60");
            }
            else
            {
                if(it.has("panels")) it.fail("panels go with 'shape'");
                d.root = it.need_vec("root");
                d.tip = it.need_vec("tip");
            }
            d.n = (int)it.get("elements", 20.0);
            if(d.n < 1 || d.n > 400) it.fail("elements: 1 to 400");
            d.pivot = it.get("pivot", 0.25);
            if(rot && it.has("pivot")) it.fail("pivot is for sections with a polar");
            d.unsteady = !it.has("quasi_steady");
            if(air && (it.has("helm") || it.has("Ki") || it.has("current") || it.has("no_waves") || it.has("waves_with_current")))
                it.fail("helm, Ki, current, no_waves and waves_with_current are for foils");
            d.nu = air ? 1.5e-5 : 1.19e-6;
            if(soft) {}
            else if(it.has("planform"))
            {
                // rows: fraction of the span from the root, chord, [twist deg]
                std::ifstream in(path(it.word("planform")));
                if(!in) it.fail("cannot open " + it.word("planform"));
                std::string raw;
                while(std::getline(in, raw))
                {
                    raw = raw.substr(0, raw.find('#'));
                    std::istringstream ws(raw);
                    double e, c, w = 0.0;
                    if(!(ws >> e)) continue;
                    if(!(ws >> c)) it.fail("planform: rows of fraction, chord [, twist]");
                    ws >> w;
                    d.eta.push_back(e); d.chord.push_back(c); d.twist.push_back(w*deg);
                }
            }
            else
            {
                const int ic = it.find("chord");
                if(ic < 0) it.fail("'chord <root> [<tip>]' (rotor: the diameter) or 'planform <file>' is required");
                const double cr = it.num(ic+1);
                double ct = cr;
                if(ic+2 < (int)it.t.size()) {try {size_t n; const double v = std::stod(it.t[ic+2], &n); if(n==it.t[ic+2].size()) ct = v;} catch(...) {}}
                d.eta = {0.0, 1.0}; d.chord = {cr, ct}; d.twist = {0.0, it.get("twist", 0.0)*deg};
            }
            lifting_control &c = d.control;
            const double unit = rot ? M_PI/30.0 : deg;
            int nc = 0;
            for(const char *q : {"angle", "rpm", "control_file", "incidence", "spin", "helm"})
                if(it.has(q)) ++nc;
            if(nc > 1) it.fail("one control: angle, incidence, helm (rotor: rpm, spin) or control_file");
            if(rot && (it.has("angle") || it.has("incidence") || it.has("helm"))) it.fail("a rotor takes rpm, spin or control_file");
            if(!rot && (it.has("rpm") || it.has("spin"))) it.fail("rpm and spin are for rotors");
            if(it.has("control_file"))
            {
                c.kind = lifting_control::table;
                std::string msg;
                if(!joint_force::read_table(path(it.word("control_file")), c.t, c.v, msg)) it.fail(msg);
                for(double &x : c.v) x *= unit;
            }
            else if(it.has("incidence")) {c.kind = lifting_control::incidence; c.value = it.need("incidence")*deg;}
            else if(it.has("spin")) {c.kind = lifting_control::spin; c.value = it.need("spin");}
            else if(it.has("helm"))
            {
                const int ih = it.find("helm");
                c.kind = lifting_control::helm;
                c.value = it.num(ih+1)*deg;
                c.Kp = it.num(ih+2);
                c.Kd = it.num(ih+3);
                c.Ki = it.get("Ki", 0.0);
            }
            else c.value = it.get(rot ? "rpm" : "angle", 0.0)*unit;
            c.rate = it.get("rate", 0.0)*unit;
            c.limit = it.get("limit", 0.0)*unit;
            if(c.rate < 0.0 || c.limit < 0.0) it.fail("rate and limit must not be negative");
            lifting_system *&sys = lifting[air ? 0 : 1];
            if(!sys)
            {
                // the plane of the medium: 'lift_plane air|water ...', default the still water level as a wall
                image_plane pl = image_plane::wall;
                double zp = 0.0;
                for(const item &o : items)
                    if(o.t[0]=="lift_plane" && o.word(1)==(air ? "air" : "water"))
                    {
                        const std::string w = o.word(2);
                        if(w=="none") pl = image_plane::none;
                        else if(w=="wall") pl = image_plane::wall;
                        else if(w=="free_surface") pl = image_plane::free_surface;
                        else o.fail("lift_plane <air|water> <wall|free_surface|none> [<z>]");
                        if(o.t.size() > 3) zp = o.num(3);
                    }
                std::shared_ptr<const wind_inflow> flow = wakes ? wakes->inflow(-1) : wind;
                if(!air)
                {
                    Vec3 U = Vec3::Zero();
                    for(const item &o : items)
                        if(o.t[0]=="foil" && o.has("current"))
                        {
                            const int iu = o.find("current");
                            U = Vec3(o.num(iu+1), o.num(iu+2), 0.0);
                        }
                    // with the orbital velocity of the waves (or the resolved fluid at the elements)
                    bool still = !kin;
                    for(const item &o : items)
                        if(o.t[0]=="foil" && o.has("no_waves")) still = true;
                    double carried = -1.0;
                    for(const item &o : items)
                        if(const int iw = o.t[0]=="foil" ? o.find("waves_with_current") : -1; iw >= 0)
                        {
                            carried = iw + 1 < (int)o.t.size() && !std::isalpha((unsigned char)o.t[iw + 1][0]) ? o.num(iw + 1) : 1.0;
                            if(still) o.fail("waves_with_current needs 'waves' and no no_waves");
                            if(!(carried >= 0.0)) o.fail("waves_with_current [<factor>], 0 or more");
                            if(!dynamic_cast<const wave_field*>(kin.get())) o.fail("waves_with_current is for CORAL's waves, not for a sampled fluid");
                        }
                    if(still) flow = std::make_shared<uniform_inflow>(U);
                    else flow = std::make_shared<water_inflow>(U, kin, carried);
                }
                sys = &static_cast<lifting_system&>(m.add_load(std::make_unique<lifting_system>(flow, air ? rho_air : rho, pl, zp,
                                                                                                 air ? "sails" : "foils")));
            }
            try {sys->add(m, d);}
            catch(const std::exception &e) {it.fail(e.what());}
            // a sail of cloth (coral/sail): sail_cloth <sail> ..., its sheets: sail_sheet <name> sail <sail> ...
            for(const item &o : items)
            {
                if(o.t[0] != "sail_cloth" || o.word(1) != d.name) continue;
                only_known(o, {"luff"}, {"Et", "nu", "mass", "beta", "sag", "rows", "cols", "stay", "boom", "battens", "foot_fixed", "leech_fixed"});
                if(!soft) o.fail("the sail '" + d.name + "' needs a 'shape'");
                if(nc > 0) o.fail("a sail of cloth has no angle or incidence: its sheets hold it");
                sail_cloth_spec p;
                p.Et = o.need("Et");
                p.nu = o.get("nu", p.nu);
                p.mass = o.need("mass");
                p.beta = o.get("beta", p.beta);
                p.sag = o.get("sag", 0.0);
                p.rows = (int)o.get("rows", p.rows);
                p.cols = (int)o.get("cols", p.cols);
                p.foot = o.has("foot_fixed");
                p.leech = o.has("leech_fixed");
                if(!(p.Et > 0.0) || !(p.mass > 0.0)) o.fail("Et and mass must be positive");
                if(p.rows < 2 || p.rows > 100 || p.cols < 2 || p.cols > 60) o.fail("rows 2 to 100, cols 2 to 60");
                const int is = o.find("stay"), ib = o.find("boom"), it2 = o.find("battens");
                if(it2 >= 0)
                {
                    p.battens = (int)o.num(it2+1);
                    p.batten_EI = o.num(it2+2);
                    if(p.battens < 1 || !(p.batten_EI > 0.0)) o.fail("battens <number> <EI>");
                }
                if(is >= 0)
                {
                    p.stay_EA = o.num(is+1);
                    p.stay_T = o.num(is+2);
                    if(!(p.stay_EA > 0.0) || p.stay_T < 0.0) o.fail("stay <EA> <pretension>");
                }
                if(ib >= 0)
                {
                    p.boom_EA = o.num(ib+1);
                    p.boom_mass = o.num(ib+2);
                    if(!(p.boom_EA > 0.0) || !(p.boom_mass > 0.0)) o.fail("boom <EA> <mass per length>");
                }
                try
                {
                    auto net = std::make_unique<net_system>(nullptr, rho_air, -m.gravity.z(), d.name);
                    auto rig = std::make_shared<sail_rig>(*net, m, d.body, d.name, d.shape, p);
                    int ns = 0;
                    for(const item &q : items)
                    {
                        if(q.t[0] != "sail_sheet" || q.word("sail") != d.name) continue;
                        only_known(q, {"sail", "body", "length_file"}, {"to", "EA", "length", "mass"});
                        std::vector<double> t, L;
                        std::string msg;
                        if(q.has("length_file") && !joint_force::read_table(path(q.word("length_file")), t, L, msg)) q.fail(msg);
                        for(double x : L) if(!(x > 0.0)) q.fail("the lengths of a sheet must be positive");
                        rig->add_sheet(m, q.word(1), body_of(q, q.word("body")), q.need_vec("to"), q.need("EA"), q.get("length", -1.0), t, L, q.get("mass", 0.1));
                        ++ns;
                    }
                    if(!ns && !p.leech && !p.foot) o.fail("the sail '" + d.name + "' has no sail_sheet: nothing holds its clew");
                    net->finish(m);
                    sys->set_flexible(sys->size() - 1, rig);
                    sail_nets.push_back(net.get());
                    m.add_load(std::move(net));
                }
                catch(const std::runtime_error &e) {o.fail(e.what());}
            }
        }
        else if(k=="sail_cloth")
        {
            bool found = false;
            for(const item &o : items) found = found || (o.t[0]=="sail" && o.word(1)==it.word(1));
            if(!found) it.fail("unknown sail '" + it.word(1) + "'");
        }
        else if(k=="sail_sheet")
        {
            bool found = false;
            for(const item &o : items) found = found || (o.t[0]=="sail_cloth" && o.word(1)==it.word("sail"));
            if(!found) it.fail("the sail '" + it.word("sail") + "' has no sail_cloth");
        }
        else if(k=="lift_plane")
        {
            if(it.word(1)!="air" && it.word(1)!="water") it.fail("lift_plane <air|water> <wall|free_surface|none> [<z>]");
            it.word(2);
        }
        else if(k=="hull_calm")
        {
            // resistance, cross-flow drag and Munk moment of a travelling hull (coral_hull_calm.h)
            only_known(it, {"body", "resistance", "current_file"}, {"point", "crossflow", "munk", "current", "side", "windage"});
            const int b = body_of(it, it.word("body"));
            if(b < 0) it.fail("the ground does not travel");
            hull_calm_settings s;
            s.point = it.vec("point", m.body(b).x);
            s.rho = rho;
            if(it.has("resistance"))
            {
                std::string msg;
                if(!joint_force::read_table(path(it.word("resistance")), s.U, s.R, msg)) it.fail(msg);
                if(s.U.empty() || s.U.front() < 0.0) it.fail("resistance: rows U R with U >= 0");
            }
            const int ix = it.find("crossflow");
            if(ix >= 0)
            {
                s.Cd = it.num(ix+1); s.draught = it.num(ix+2); s.x0 = it.num(ix+3); s.x1 = it.num(ix+4);
                if(s.x1 <= s.x0) it.fail("crossflow <Cd> <draught> <x0> <x1>, x0 < x1");
            }
            s.dm = it.get("munk", 0.0);
            const int is = it.find("side");
            if(is >= 0)
            {
                s.side_T = it.num(is+1); s.side_x = it.num(is+2);
                if(!(s.side_T > 0.0)) it.fail("side <draught> <x>: the draught must be positive");
                if(it.has("munk")) it.fail("either side or munk: the side force has the yaw moment of the hull");
            }
            const int iw = it.find("windage");
            if(iw >= 0)
            {
                if(!wind) it.fail("windage needs a wind inflow (wind ...)");
                s.CdAx = it.num(iw+1); s.CdAy = it.num(iw+2);
                if(!(s.CdAx >= 0.0 && s.CdAy >= 0.0)) it.fail("windage <CdA ahead> <CdA abeam> <x y z>: the areas must not be negative");
                s.wind_point = it.vec(iw+3);
                {
                    std::shared_ptr<const wind_inflow> w = wind;
                    s.wind = [w](const Vec3 &p, double t) -> Vec3 {return w->velocity(p, t);};
                }
                s.rho_air = rho_air;
            }
            if(waves && !fluid_kin)
            {
                std::shared_ptr<const wave_kinematics> w = waves;
                s.water = [w](const Vec3 &p, double t) -> Vec3
                {
                    Vec3 u, du;
                    double q;
                    w->kinematics(p, t, u, du, q);
                    return u;
                };
            }
            const int iu = it.find("current");
            if(iu >= 0) s.current = Vec3(it.num(iu+1), it.num(iu+2), 0.0);
            if(it.has("current_file"))
            {
                // the mean current over the draught in time: rows t Ux Uy (global axes)
                if(iu >= 0) it.fail("either current or current_file");
                std::ifstream in(path(it.word("current_file")));
                if(!in) it.fail("cannot open '" + it.word("current_file") + "'");
                std::string line;
                while(std::getline(in, line))
                {
                    const size_t i0 = line.find_first_not_of(" \t\r");
                    if(i0==std::string::npos || line[i0]=='#') continue;
                    std::istringstream ls(line);
                    double t, x, y;
                    if(!(ls >> t >> x >> y) || !std::isfinite(t + x + y)) it.fail("current_file: rows t Ux Uy");
                    if(!s.ct.empty() && t <= s.ct.back()) it.fail("current_file: the times must increase");
                    s.ct.push_back(t); s.cu.push_back(Vec3(x, y, 0.0));
                }
                if(s.ct.empty()) it.fail("current_file: no data");
            }
            if(s.dm != 0.0 || s.side_T > 0.0)
                for(const auto &h : hydros)
                    if(h.second->settings().ship_axes)
                        (*msg_out) << "CORAL: hull_calm " << it.word(1) << ": " << (s.dm != 0.0 ? "munk" : "the yaw moment of side")
                                   << " counts twice with the ship_axes of hydro " << h.first << std::endl;
            m.add_load(std::make_unique<hull_calm>(m, b, s, it.word(1)));
        }
        else if(k=="hull_wind")
        {
            // the wind on hull and superstructure (coral_hull_wind.h)
            if(!wind) it.fail("hull_wind needs a wind inflow (wind ...)");
            const int b = body_of(it, it.word("body"));
            if(b < 0) it.fail("the ground feels no wind");
            hull_wind_settings s;
            s.point = it.vec("point", Vec3(m.body(b).x(0), m.body(b).x(1), 0.0));
            s.L = it.need("length"); s.AF = it.need("area_front"); s.AL = it.need("area_side");
            if(s.L <= 0.0 || s.AF <= 0.0 || s.AL <= 0.0) it.fail("length, area_front and area_side > 0");
            const int ic = it.find("centroid");
            if(ic >= 0) {s.sL = it.num(ic+1); s.sH = it.num(ic+2);}
            s.z = it.get("height", s.z);
            s.rho = rho_air;
            if(it.has("type") == it.has("coefficients")) it.fail("either type <ship> or coefficients <file>");
            if(it.has("type"))
            {
                if(!hull_wind_type(it.word("type"), s))
                    it.fail("unknown type '" + it.word("type") + "' (car_carrier, cargo_loaded, container_loaded, ferry, gas_tanker, "
                            "supply_vessel, tanker_loaded, tanker_ballast)");
            }
            else
            {
                std::ifstream in(path(it.word("coefficients")));
                if(!in) it.fail("cannot open '" + it.word("coefficients") + "'");
                std::string line;
                while(std::getline(in, line))
                {
                    const size_t i0 = line.find_first_not_of(" \t\r");
                    if(i0==std::string::npos || line[i0]=='#') continue;
                    std::istringstream ls(line);
                    double e, x, y, n;
                    if(!(ls >> e >> x >> y >> n) || !std::isfinite(e + x + y + n)) it.fail("coefficients: rows angle CX CY CN");
                    if(!s.eps.empty() && e*deg <= s.eps.back()) it.fail("coefficients: the angles must increase");
                    s.eps.push_back(e*deg); s.CX.push_back(x); s.CY.push_back(y); s.CN.push_back(n);
                }
                if(s.eps.size() < 2 || s.eps.front() > 1.0e-9 || s.eps.back() < M_PI - 1.0e-6) it.fail("coefficients: angles from 0 to 180 deg");
                // the usual slips of a table from elsewhere: the angle counted from astern (OCIMF), the side force to windward
                if(s.CX.front() > 0.0 && s.CX.back() < 0.0) it.fail("coefficients: CX > 0 at 0 deg pushes the ship into the wind from ahead: turn the angles by 180 deg (OCIMF)");
                double ym = 0.0;
                for(double y : s.CY) if(std::fabs(y) > std::fabs(ym)) ym = y;
                if(ym < 0.0) it.fail("coefficients: CY is positive towards the lee side");
                if(std::fabs(s.CY.front()) + std::fabs(s.CY.back()) > 0.1*std::fabs(ym)) it.fail("coefficients: CY has to vanish at 0 and 180 deg");
            }
            if(it.has("strips"))
            {
                // rows x0 x1 h [H d]: the side above the water along the ship, and what stands beside it on the quay
                std::ifstream in(path(it.word("strips")));
                if(!in) it.fail("cannot open '" + it.word("strips") + "'");
                std::string line;
                double A0 = 0.0, A1 = 0.0, Ah = 0.0;
                while(std::getline(in, line))
                {
                    const size_t i0 = line.find_first_not_of(" \t\r");
                    if(i0==std::string::npos || line[i0]=='#') continue;
                    std::istringstream ls(line);
                    hull_wind_settings::strip q;
                    if(!(ls >> q.x0 >> q.x1 >> q.h) || !std::isfinite(q.x0 + q.x1 + q.h)) it.fail("strips: rows x0 x1 h [H d]");
                    if(ls >> q.H && (!(ls >> q.d) || !std::isfinite(q.H + q.d))) it.fail("strips: rows x0 x1 h [H d]");
                    if(q.x1 <= q.x0 || q.h <= 0.0 || q.H < 0.0 || (q.H > 0.0 && q.d <= 0.0)) it.fail("strips: x1 > x0, h > 0, H >= 0, d > 0");
                    if(!s.strips.empty() && q.x0 < s.strips.back().x1 - 1.0e-6*s.L) it.fail("strips: the rows go forward and do not overlap");
                    const double dA = (q.x1 - q.x0)*q.h;
                    A0 += dA; A1 += dA*0.5*(q.x0 + q.x1); Ah += dA*0.5*q.h;
                    s.strips.push_back(q);
                }
                if(s.strips.size() < 2) it.fail("strips: at least two rows");
                if(std::fabs(A0/s.AL - 1.0) > 0.1) it.fail("strips: their area is more than 10 % off area_side");
                if(ic < 0) {s.sL = A1/A0; s.sH = Ah/A0;}
            }
            s.front = it.get("front", 0.0);
            const int ih = it.find("shelter");
            if(ih >= 0)
            {
                const std::string side = ih + 1 < (int)it.t.size() ? it.word(ih+1) : "";
                if(side!="port" && side!="starboard") it.fail("shelter <port|starboard> <height of the quay above the water>");
                s.lee = side=="port" ? 1 : -1;
                s.zq = it.num(ih+2);
                s.gaps = it.get("gaps", s.gaps);
                s.z0 = it.get("z0", s.z0);
                if(s.gaps < 0.0 || s.gaps > 1.0 || s.z0 <= 0.0) it.fail("shelter: 0 <= gaps <= 1, z0 > 0");
                for(const hull_wind_settings::strip &q : s.strips)
                    if(q.H > 0.0 && q.H < 3.0*s.z0) it.fail("shelter: obstacles of three times z0 and more");
            }
            if(s.strips.empty() && (s.front != 0.0 || s.lee)) it.fail("front and shelter need strips <file>");
            if(s.front < 0.0) it.fail("front >= 0");
            m.add_load(std::make_unique<hull_wind>(m, b, wind, s, it.word(1)));
        }
        else if(k=="resistance" || k=="seakeeping")
        {
            // the steady wave resistance of a hull in calm water (Michell, Dawson; coral_panel_resistance.h), written at once
            const std::string name = it.word(1);
            const int ip = it.find("panel");
            if(ip < 0) it.fail("'panel <mesh>' is required");
            const std::string sh = it.word(ip+1);
            int j = ip+2;
            panel_mesh one;
            if(sh=="wigley")
            {
                const int j0 = j;
                j += 5;
                double a2 = 0.0;
                if(j < (int)it.t.size() && it.is(j, "a2")) {a2 = it.num(j+1); j += 2;}
                double fb = 0.0;
                int nf = 0;
                if(j < (int)it.t.size() && it.is(j, "freeboard"))
                {
                    fb = it.num(j+1); nf = (int)it.num(j+2); j += 3;
                    if(!(fb > 0.0) || nf < 1) it.fail("freeboard <height> <panels>");
                }
                one = panel_mesh::wigley(it.num(j0), it.num(j0+1), it.num(j0+2), (int)it.num(j0+3), (int)it.num(j0+4), a2, fb, nf);
            }
            else if(sh=="box") {one = panel_mesh::box(it.num(j), it.num(j+1), it.num(j+2), (int)it.num(j+3), (int)it.num(j+4), (int)it.num(j+5)); j += 6;}
            else if(sh=="sphere") {one = panel_mesh::sphere(it.num(j), 0.0, (int)it.num(j+1), (int)it.num(j+2)); j += 3;}
            else
            {
                try {one = panel_mesh::read(path(sh));}
                catch(const std::exception &e) {it.fail(e.what());}
            }
            double sc = 1.0, rz = 0.0;
            Vec3 at = Vec3::Zero();
            for(bool more = true; more && j < (int)it.t.size(); )
            {
                if(it.is(j, "at")) {at = it.vec(j+1); j += 4;}
                else if(it.is(j, "rotz")) {rz = it.num(j+1)*M_PI/180.0; j += 2;}
                else if(it.is(j, "scale")) {sc = it.num(j+1); j += 2;}
                else more = false;
            }
            panel_mesh pm;
            pm.cut_warped = false;
            pm.append(one, 0, sc, rz, at);
            if(it.has("lid")) pm.add_lid();
            resistance_options ro;
            ro.rho = rho;
            ro.g = std::fabs(m.gravity(2));
            ro.L = it.get("length", 0.0);
            // resistance: depth <h> a flat sea bed, tank <W> the walls of a tank of this width (Dawson's or the nonlinear method; tank_width
            // <W>: the same for the nonlinear one)
            if(k=="resistance")
            {
                ro.depth = it.get("depth", 0.0);
                const std::string me = it.has("method") ? it.word("method") : "";
                const bool tw = me=="nonlinear" && it.has("tank_width");
                if(tw && it.has("tank")) it.fail("tank or tank_width, not both");
                ro.tank = it.get(tw ? "tank_width" : "tank", 0.0);
                if(it.has("depth") && !(ro.depth > 0.0)) it.fail("depth <h>: positive (deep water: leave it out)");
                if((tw || it.has("tank")) && !(ro.tank > 0.0)) it.fail("tank <W>: positive (open water: leave it out)");
                if(ro.tank > 0.0) ro.michell = false;
                if(ro.tank > 0.0 && !me.empty() && me!="dawson" && me!="nonlinear") it.fail("tank: method dawson or nonlinear");
                if(ro.tank > 0.0 && !tw && it.has("fs_width")) it.fail("tank: the free surface ends at the walls, no fs_width");
                if(!it.has("depth") && (waves ? waves->depth() : wdepth) > 0.0)
                    std::printf("resistance %s: note: deep water; 'depth <h>' for the depth of the waves (%.4g m)\n", name.c_str(), waves ? waves->depth() : wdepth);
            }
            auto isnum = [&it](int i){if(i >= (int)it.t.size()) return false; char *e; std::strtod(it.t[i].c_str(), &e); return *e == 0;};
            const bool fr = it.has("froude");
            const int iu = fr ? it.find("froude") : it.find("speeds");
            if(iu < 0) it.fail("'froude <Fr ...>' or 'speeds <U ...>' is required");
            std::vector<double> v;
            for(int i=iu+1; isnum(i); ++i) v.push_back(it.num(i));
            if(v.empty()) it.fail("no value after 'froude' / 'speeds'");
            // running_trim [iterations <n>] [tolerance <x>] with mass and cog as of seakeeping: the hull with its freeboard
            if(k=="resistance" && it.has("running_trim"))
            {
                ro.running_trim = true;
                ro.trim_iter = (int)it.get("iterations", (double)ro.trim_iter);
                ro.trim_tol = it.get("tolerance", ro.trim_tol);
                ro.mass = it.get("mass", 0.0);
                if(it.has("cog")) {ro.has_cog = true; ro.cog = it.vec(it.find("cog")+1);}
                if(ro.trim_iter < 1 || !(ro.trim_tol > 0.0)) it.fail("running_trim: iterations >= 1, tolerance > 0");
            }
            if(it.has("method") && k=="resistance" && (it.word("method")=="nonlinear" || it.word("method")=="all")) ro.nonlinear = true;
            hull_waterline hw;
            try {hw = waterline(ro.running_trim || ro.nonlinear ? pm.below_water() : pm);}
            catch(const std::exception &e) {it.fail(e.what());}
            const double L = ro.L > 0.0 ? ro.L : hw.xb - hw.xs;
            for(double x : v)
            {
                if(x < 0.0 || (x == 0.0 && k=="resistance")) it.fail("speeds and Froude numbers must be positive");
                ro.U.push_back(fr ? x*std::sqrt(ro.g*L) : x);
            }
            if(it.has("method") && k=="resistance")
            {
                const std::string me = it.word("method");
                if(me=="michell") ro.dawson = false;
                else if(me=="dawson") ro.michell = false;
                else if(me=="nonlinear") ro.michell = ro.dawson = false;
                else if(me!="both" && me!="all") it.fail("method: michell, dawson, both, nonlinear or all");
            }
            if(ro.nonlinear)
            {
                ro.nl_iter = (int)it.get("nl_iterations", (double)ro.nl_iter);
                ro.nl_tol = it.get("nl_tolerance", ro.nl_tol);
                ro.nl_relax = it.get("nl_relax", ro.nl_relax);
                ro.fs_raise = it.get("fs_raise", ro.fs_raise);
                if(!ro.running_trim)
                {
                    ro.mass = it.get("mass", 0.0);
                    if(it.has("cog")) {ro.has_cog = true; ro.cog = it.vec(it.find("cog")+1);}
                }
                if(ro.nl_iter < 1 || !(ro.nl_tol > 0.0) || !(ro.nl_relax > 0.0) || ro.nl_relax > 1.0 || (it.has("fs_raise") && !(ro.fs_raise > 0.0)))
                    it.fail("nl_iterations >= 1, nl_tolerance and fs_raise > 0, 0 < nl_relax <= 1");
            }
            ro.lambda_max = it.get("lambda_max", ro.lambda_max);
            ro.fs_up = it.get("fs_up", ro.fs_up);
            ro.fs_down = it.get("fs_down", ro.fs_down);
            ro.fs_width = it.get("fs_width", ro.nonlinear && ro.depth > 0.0 ? 2.5 : ro.fs_width);
            ro.fs_per_wave = it.get("fs_per_wave", ro.fs_per_wave);
            ro.fs_dx_max = it.get("fs_dx_max", ro.fs_dx_max);
            ro.fs_growth = it.get("fs_growth", ro.fs_growth);
            ro.fs_points = (int)it.get("fs_points", (double)ro.fs_points);
            if(ro.fs_points < 2 || ro.fs_points > 8) it.fail("fs_points <n>: 2 to 8 points of the upwind difference (Dawson: 4)");
            if(it.has("free_surface")) ro.fs_out = path(it.word("free_surface"));
            // nonlinear <n> [nl_raise <x>] [nl_relax <x>] [nl_tol <x>]: the nonlinear steady flow after Dawson's (Raven's iteration);
            // not the nonlinear of 'method nonlinear', which is a method of its own (above)
            int in = k=="resistance" ? it.find("nonlinear") : -1;
            if(in > 0 && it.t[in-1]=="method") in = it.find("nonlinear", in+1);
            if(in > 0)
            {
                ro.raven = (int)it.num(in+1);
                if(ro.raven < 1) it.fail("nonlinear <n>: at least one step");
                if(ro.running_trim) it.fail("nonlinear: not with running_trim (fixed sinkage and trim)");
                if(!ro.dawson) it.fail("nonlinear: Dawson's method");
            }
            // (without 'nonlinear <n>' they have no effect: not asked for, so finish() names them)
            if(in > 0 || k=="seakeeping")
            {
                ro.raven_raise = it.get("nl_raise", ro.raven_raise);
                ro.raven_relax = it.get("nl_relax", ro.raven_relax);
                ro.raven_tol = it.get("nl_tol", ro.raven_tol);
            }
            if(!(ro.raven_raise > 0.0) || !(ro.raven_relax > 0.0 && ro.raven_relax <= 1.0) || !(ro.raven_tol > 0.0)) it.fail("nl_raise > 0, 0 < nl_relax <= 1, nl_tol > 0");
            if(k=="resistance" && it.has("hull_pressure"))
            {
                if(!ro.dawson) it.fail("hull_pressure <prefix>: Dawson's method");
                ro.hp_out = path(it.word("hull_pressure"));
            }
            // Dawson's linear systems: dense LU or iterative (hierarchical matrices with ACA, GMRES)
            if(k=="resistance")
            {
                if(it.has("solver"))
                {
                    const std::string sw = it.word("solver");
                    if(sw=="dense") ro.solver = 0;
                    else if(sw=="iterative") ro.solver = 1;
                    else it.fail("solver: dense or iterative");
                }
                ro.aca_eps = it.get("aca_eps", ro.aca_eps);
                ro.aca_eta = it.get("aca_eta", ro.aca_eta);
                ro.aca_leaf = (int)it.get("aca_leaf", ro.aca_leaf);
                ro.gmres_tol = it.get("gmres_tol", ro.gmres_tol);
                ro.gmres_restart = (int)it.get("gmres_restart", ro.gmres_restart);
                ro.gmres_maxit = (int)it.get("gmres_maxit", ro.gmres_maxit);
                if(!(ro.aca_eps > 0.0) || !(ro.aca_eta > 0.0) || ro.aca_leaf < 1 || !(ro.gmres_tol > 0.0) || ro.gmres_restart < 1
                   || ro.gmres_maxit < 1)
                    it.fail("aca_eps, aca_eta, gmres_tol: positive; aca_leaf, gmres_restart, gmres_maxit: at least 1");
            }
            if(it.has("vtk")) pm.write_vtk(path(it.word("vtk")));
            if(k=="seakeeping")
            {
                // motions and added resistance in regular waves at forward speed (panel_solver::seakeeping)
                panel_options po;
                po.rho = ro.rho;
                po.g = ro.g;
                po.verbose = it.has("verbose") || !it.has("quiet");        // verbose: the default, said
                seakeeping_options so;
                so.beta = it.get("heading", 180.0)*M_PI/180.0;
                // depth <h>: a flat sea bed (method rankine); deep water without it, also with 'waves depth' (said so)
                const double depth = it.get("depth", -1.0);
                if(it.has("depth") && !(depth > 0.0)) it.fail("depth <h>: positive (deep water: leave it out)");
                if(it.has("depth") && !(it.has("method") && it.word("method")=="rankine")) it.fail("depth <h>: method rankine");
                if(!it.has("depth") && (waves ? waves->depth() : wdepth) > 0.0)
                    std::printf("seakeeping %s: note: deep water; 'depth <h>' for the depth of the waves (%.4g m)\n", name.c_str(), waves ? waves->depth() : wdepth);
                std::vector<double> w0;
                if(it.has("wavelengths"))
                {
                    const int iw = it.find("wavelengths");
                    const double l0 = it.num(iw+1), l1 = it.num(iw+2);
                    const int n = (int)it.num(iw+3);
                    if(!(l0 > 0.0) || l1 < l0 || n < 1) it.fail("wavelengths: 0 < lambda_min/L <= lambda_max/L, n >= 1");
                    for(int i=0; i<n; ++i)
                    {
                        const double lam = (n == 1 ? l0 : l0 + (l1 - l0)*i/(n - 1))*L;
                        w0.push_back(std::sqrt(ro.g*2.0*M_PI/lam*(depth > 0.0 ? std::tanh(2.0*M_PI/lam*depth) : 1.0)));
                    }
                }
                else if(it.has("frequencies"))
                {
                    const int iw = it.find("frequencies");
                    const double a = it.num(iw+1), b = it.num(iw+2);
                    const int n = (int)it.num(iw+3);
                    if(!(a > 0.0) || b < a || n < 1) it.fail("frequencies: 0 < w_min <= w_max, n >= 1");
                    for(int i=0; i<n; ++i) w0.push_back(n == 1 ? a : a + (b - a)*i/(n - 1));
                }
                else if(it.has("encounter"))
                {
                    // encounter frequencies (several headings: the database on one grid of we; w0 per heading below)
                    const int iw = it.find("encounter");
                    const double a = it.num(iw+1), b = it.num(iw+2);
                    const int n = (int)it.num(iw+3);
                    if(!(a > 0.0) || b < a || n < 1) it.fail("encounter: 0 < we_min <= we_max, n >= 1");
                    for(int i=0; i<n; ++i) w0.push_back(n == 1 ? a : a + (b - a)*i/(n - 1));
                }
                else it.fail("'wavelengths <min> <max> <n>' (lambda/L), 'frequencies <w_min> <w_max> <n>' or 'encounter <we_min> <we_max> <n>' is required");
                std::sort(w0.begin(), w0.end());
                const bool encounter = !it.has("wavelengths") && !it.has("frequencies");
                // several headings [deg] (the database: rankine, encounter frequencies); a heading and its mirror image
                // about the ship's centre plane (360 - heading) are solved once (the hull symmetric about y = 0)
                std::vector<double> hdeg;
                {
                    const int ih = it.find("headings");
                    if(ih >= 0)
                        for(int i=ih+1; isnum(i); ++i) hdeg.push_back(it.num(i));
                    if(ih >= 0 && hdeg.empty()) it.fail("headings: one or more headings [deg]");
                }
                if(!hdeg.empty() && (!encounter || !it.has("database")))
                    it.fail("headings: a database (database <file>, method rankine) on encounter frequencies (encounter <we_min> <we_max> <n>)");
                if(encounter && hdeg.empty() && !it.has("database"))
                    it.fail("encounter: with a database");
                so.w0 = w0;
                po.w = w0;
                po.beta = {so.beta};
                so.mass = it.get("mass", 0.0);
                if(it.has("cog")) so.cog = it.need_vec("cog");
                // ref <x y z> | ref cog: the reference point of the modes (global; default the origin): the motions, A, B, X, C
                // and M about it, and a mode held fixed (not in free) is held there (e.g. sway at the cog of a model on a gimbal)
                Vec3 ref0 = Vec3::Zero();
                if(it.has("ref")) ref0 = it.word("ref")=="cog" ? so.cog : it.need_vec("ref");
                po.ref = {ref0};
                const double mass = so.mass > 0.0 ? so.mass : ro.rho*pm.hydrostatics(0).volume;
                if(it.has("gyration"))
                {
                    const Vec3 kg = it.need_vec("gyration");
                    so.inertia = (mass*kg.cwiseProduct(kg)).asDiagonal();
                }
                else if(it.has("inertia")) so.inertia = it.need_vec("inertia").asDiagonal();
                else it.fail("'gyration <kxx> <kyy> <kzz>' or 'inertia <Ixx> <Iyy> <Izz>' is required");
                const int ifr = it.find("free");
                if(ifr >= 0)
                    for(int i=ifr+1; isnum(i); ++i)
                    {
                        const int d = (int)it.num(i) - 1;
                        if(d < 0) it.fail("free: modes 1..6 (7..: the generalized modes)");
                        so.free.push_back(d);
                    }
                so.m_range = it.get("m_range", so.m_range);
                so.m_panel = it.get("m_panel", so.m_panel);
                if(so.m_panel < 0.0) it.fail("m_panel <c>: not negative (0: off)");
                // viscous roll damping on a free roll (coral_roll_damping.h): roll_linear <B44> [N m s] and/or roll_ikeda (Ikeda's
                // method on roll_stations <n> sections of the hull, default 40; roll_og <OG> the roll axis below the water,
                // default -cog z; roll_bilge_keel <b> <x0> <x1>; roll_nu <nu>) at the encounter frequency and the speed, at
                // roll_amplitude <deg> or at the amplitude of the computed roll in waves of roll_wave_amplitude <a> [m]
                if(it.has("roll_ikeda") || it.has("roll_linear"))
                {
                    const double b0 = it.get("roll_linear", 0.0);
                    if(b0 < 0.0) it.fail("roll_linear <B44>: B44 >= 0 [N m s]");
                    std::shared_ptr<ikeda_hull> h;
                    if(it.has("roll_ikeda"))
                    {
                        const int n = (int)it.get("roll_stations", 40);
                        if(n < 3) it.fail("roll_stations: at least 3");
                        try {h = std::make_shared<ikeda_hull>(ikeda_from_sections(pm.sections(0, n)));}
                        catch(const std::exception &e) {it.fail(e.what());}
                        h->OG = it.get("roll_og", -so.cog(2));
                        h->nu = it.get("roll_nu", h->nu);
                        const int ik = it.find("roll_bilge_keel");
                        if(ik >= 0)
                        {
                            h->bk_b = it.num(ik+1); h->bk_x0 = std::min(it.num(ik+2), it.num(ik+3)); h->bk_x1 = std::max(it.num(ik+2), it.num(ik+3));
                            if(h->bk_b <= 0.0 || h->bk_x1 <= h->bk_x0) it.fail("roll_bilge_keel <breadth> <x0> <x1>");
                        }
                        if(!(it.has("roll_amplitude") || it.has("roll_wave_amplitude"))) it.fail("roll_ikeda: roll_amplitude <deg> or roll_wave_amplitude <a>");
                        so.roll_amp = it.get("roll_amplitude", 0.0)*M_PI/180.0;
                        so.roll_wave_amp = it.get("roll_wave_amplitude", 0.0);
                        if(so.roll_amp < 0.0 || so.roll_wave_amp < 0.0) it.fail("roll_amplitude, roll_wave_amplitude: positive");
                        std::printf("seakeeping %s: roll_ikeda L %.4g B %.4g d %.4g Cb %.3f Cm %.3f OG %.4g, %zu sections\n", name.c_str(),
                                    h->L, h->B, h->d, h->Cb, h->Cm, h->OG, h->sec.size());
                    }
                    else so.roll_amp = 1.0;            // roll_linear alone: the amplitude does not matter
                    const double rr = ro.rho;
                    so.roll_b44 = [h, b0, rr](double phi, double we, double U) {return b0 + (h ? ikeda_damping(*h, rr, phi, we, U).total() : 0.0);};
                }
                const std::string fn = path(it.has("save") ? it.word("save") : name + "_seakeeping.dat");
                const bool rankine = it.has("method") && it.word("method")=="rankine";
                if(it.has("method") && !rankine && it.word("method")!="encounter") it.fail("method: encounter or rankine");
                rankine_options rk;
                rk.rho = ro.rho;
                rk.g = ro.g;
                rk.ref = ref0;
                rk.depth = depth;
                // tank <W>: the walls of a towing tank at y = +-W/2
                rk.tank = it.get("tank", 0.0);
                if(it.has("tank") && !(rk.tank > 0.0)) it.fail("tank <W>: positive (open water: leave it out)");
                if(it.has("tank") && !rankine) it.fail("tank <W>: method rankine");
                if(it.has("tank") && it.has("fs_width")) it.fail("tank: the free surface ends at the walls, no fs_width");
                if(it.has("tank") && it.has("database") && !(it.has("drift") && it.word("drift")!="far")) it.fail("tank: no far field; drift near or uniform with the database");
                rk.verbose = po.verbose;
                rk.fs_up = it.get("fs_up", rk.fs_up);
                rk.fs_down = it.get("fs_down", rk.fs_down);
                // finite depth: wider by default, the waves of shallow water leave sideways faster (DTC, h/T 2, 0.872 m/s, lambda/L 0.55:
                // zf 0.334 on 0.6 lengths, 0.307 on 1.0, 0.310 on 1.4)
                if(depth > 0.0) rk.fs_width = 1.0;
                rk.fs_width = it.get("fs_width", rk.fs_width);
                rk.fs_per_wave = it.get("fs_per_wave", rk.fs_per_wave);
                rk.fs_dx_max = it.get("fs_dx_max", rk.fs_dx_max);
                rk.fs_growth = it.get("fs_growth", rk.fs_growth);
                rk.fs_points = (int)it.get("fs_points", (double)rk.fs_points);
                if(rk.fs_points < 2 || rk.fs_points > 4) it.fail("fs_points <n>: 2 to 4 points of the upwind difference (default 3)");
                rk.double_body = !it.has("neumann_kelvin");
                rk.steady_restoring = it.has("steady_restoring");
                rk.hull_flux = it.has("hull_flux");
                rk.hull_pressure = it.has("hull_pressure");
                if(rk.hull_pressure && (!rankine || it.has("database")))
                    it.fail("hull_pressure <prefix>: method rankine, not with a database");
                if(rk.hull_pressure) it.word("hull_pressure");
                // the double-body flow faded to the uniform stream from x1 to x0 (e.g. over the stern counter); may repeat
                for(int i=it.find("uniform_fade"); i>=0; i=it.find("uniform_fade", i+1))
                {
                    const double fx0 = it.num(i+1), fx1 = it.num(i+2);
                    if(fx0 == fx1) it.fail("uniform_fade <x0> <x1>: two different x (uniform stream at x0, double body at x1)");
                    rk.fade.push_back({fx0, fx1});
                }
                rk.fade_potential = it.has("fade_potential");
                // two flows: the motions from this one, the added resistance from a second solve with these fades
                for(int i=it.find("near_fade"); i>=0; i=it.find("near_fade", i+1))
                {
                    const double fx0 = it.num(i+1), fx1 = it.num(i+2);
                    if(fx0 == fx1) it.fail("near_fade <x0> <x1>: two different x (uniform stream at x0, double body at x1)");
                    rk.near_fade.push_back({fx0, fx1});
                }
                // restoring_add <C33> <C35> <C53> <C55>: a restoring of heave and pitch given from outside
                if(const int i=it.find("restoring_add"); i>=0)
                    rk.restoring_add = Eigen::Vector4d(it.num(i+1), it.num(i+2), it.num(i+3), it.num(i+4));
                rk.frequency_threads = (int)it.get("frequency_threads", (double)rk.frequency_threads);
                // hull_lift <b> [x_p] | hull_lift auto [x_p]: auto: the hull as a wing of low aspect ratio,
                // b = rho/2 U L B C_La with C_La = pi (B/L)/2, that is rho pi U B^2/4 (per speed)
                double lift_per_U = 0.0;
                if(it.has("hull_lift"))
                {
                    if(!rankine) it.fail("hull_lift: method rankine");
                    if(it.has("database")) it.fail("hull_lift: not with a database (the lift is in the motions of the frequency domain only)");
                    const int il = it.find("hull_lift");
                    if(it.word("hull_lift") == "auto")
                    {
                        double ya = 0.0;
                        for(const auto &q : pm.p) for(const Vec3 &v : q.v) ya = std::max(ya, std::fabs(v(1)));
                        lift_per_U = 0.25*ro.rho*M_PI*4.0*ya*ya;
                    }
                    else so.lift = it.num(il+1);
                    if(!(so.lift >= 0.0)) it.fail("hull_lift <b> [x_p] | auto [x_p]: b >= 0 [N s/m]");
                    if(il+2 < (int)it.t.size())
                    {
                        try {size_t n; const double v = std::stod(it.t[il+2], &n); if(n == it.t[il+2].size()) so.lift_x = v;}
                        catch(...) {}
                    }
                }
                if(rk.frequency_threads < 1) it.fail("frequency_threads <n>: at least 1");
                if(rk.fade_potential && rk.fade.empty()) it.fail("fade_potential: with uniform_fade <x0> <x1>");
                rk.wl_min_nh = it.get("wl_min_nh", rk.wl_min_nh);
                rk.wl_max_kz = it.get("wl_max_kz", rk.wl_max_kz);
                rk.gp_on_panel = it.has("gp_on_panel");
                rk.near_body = it.has("near_body");
                if(rk.near_body && !rankine) it.fail("near_body: method rankine");
                rk.kochin_strip = it.has("kochin_strip");
                if(const int i=it.find("kochin_strip"); i>=0) rk.kochin_strip_all = i+1 < (int)it.t.size() && it.is(i+1, "all");
                rk.fs_wave = it.get("fs_wave", rk.fs_wave);
                rk.control = it.get("control", rk.control);
                rk.control_depth = it.get("control_depth", rk.control_depth);
                // steady_wave: Dawson's steady wave in the base flow (one speed)
                if(it.has("steady_wave"))
                {
                    if(!rankine) it.fail("steady_wave: method rankine");
                    if(ro.U.size() != 1 || !(ro.U[0] > 0.0)) it.fail("steady_wave: one speed, positive");
                    if(it.has("neumann_kelvin")) it.fail("steady_wave: not with neumann_kelvin");
                    rk.steady_wave = ro.U[0];
                }
                rk.sw_fs_per_wave = it.get("sw_fs_per_wave", rk.sw_fs_per_wave);
                rk.sw_points = (int)it.get("sw_points", (double)rk.sw_points);
                if(rk.sw_points < 2 || rk.sw_points > 8) it.fail("sw_points <n>: 2 to 8");
                rk.sw_fade = it.has("sw_fade");
                rk.fs_dawson = it.has("fs_dawson");
                if(rk.fs_dawson && !rankine) it.fail("fs_dawson: method rankine");
                // fs_phizz is the default (coral 224); no_fs_phizz: the condition without the transfer term, as before
                if((it.has("fs_phizz") || it.has("no_fs_phizz")) && !rankine) it.fail("fs_phizz, no_fs_phizz: method rankine");
                if(it.has("fs_phizz") && it.has("no_fs_phizz")) it.fail("fs_phizz or no_fs_phizz, not both");
                rk.fs_phizz = !it.has("no_fs_phizz");
                rk.fs_cross = it.has("fs_cross");
                if(rk.fs_cross && !rankine) it.fail("fs_cross: method rankine");
                // steady_surface [ss_band <m>] [ss_scale <s>]: the linearisation on Dawson's steady wave surface
                rk.steady_surface = it.has("steady_surface");
                if(rk.steady_surface && !(rk.steady_wave > 0.0)) it.fail("steady_surface: with steady_wave");
                rk.ss_band = it.get("ss_band", rk.ss_band);
                // steady_nonlinear <n>: the steady wave of steady_surface from the nonlinear steady flow (nl_raise, nl_relax,
                // nl_tol)
                if(it.has("steady_nonlinear"))
                {
                    rk.steady_nonlinear = (int)it.get("steady_nonlinear", 0.0);
                    if(rk.steady_nonlinear < 1 || !rk.steady_surface) it.fail("steady_nonlinear <n>: at least one step, with steady_surface");
                }
                rk.nl_raise = it.get("nl_raise", rk.nl_raise);
                rk.nl_relax = it.get("nl_relax", rk.nl_relax);
                rk.nl_tol = it.get("nl_tol", rk.nl_tol);
                if(!(rk.nl_tol > 0.0)) it.fail("nl_tol > 0");
                rk.ss_scale = it.get("ss_scale", rk.ss_scale);
                if(rk.ss_band < 0.0) it.fail("ss_band <m>: not negative");
                // ss_freeboard <mesh>: the hull with its freeboard (as the panel mesh: its scale, rotz, at), cut at the steady
                // wave instead of the band
                if(it.has("ss_freeboard"))
                {
                    if(!rk.steady_surface) it.fail("ss_freeboard <mesh>: with steady_surface");
                    panel_mesh f;
                    try {f = panel_mesh::read(path(it.word("ss_freeboard")));}
                    catch(const std::exception &e) {it.fail(e.what());}
                    rk.ss_freeboard.cut_warped = false;
                    rk.ss_freeboard.append(f, 0, sc, rz, at);
                }
                // generalized modes (coral_panel_modes.h): 'mode shapes <mode_shapes.dat> <q> [nodes <prefix>]' or
                // 'mode bending <n> <x0> <x1> [axis <z>]'; their structure (modal mass, stiffness, damping) from
                // 'modal <name>', a modal structure defined before, else the mass and frequency of the shapes' file
                for(int i=it.find("mode"); i>=0; i=it.find("mode", i+1))
                {
                    const std::string kind = it.word(i+1);
                    flex_mode fm;
                    try
                    {
                        if(kind=="shapes")
                        {
                            const bool pre = i+5 < (int)it.t.size() && it.is(i+4, "nodes");
                            fm = flex_mode::read(path(it.word(i+2)), (int)it.num(i+3), pre ? it.word(i+5) : std::string());
                        }
                        else if(kind=="bending")
                        {
                            const bool ax = i+6 < (int)it.t.size() && it.is(i+5, "axis");
                            fm = flex_mode::bending((int)it.num(i+2), it.num(i+3), it.num(i+4), ax ? it.num(i+6) : 0.0);
                        }
                        else it.fail("mode shapes <mode_shapes.dat> <q> [nodes <prefix>] | bending <n> <x0> <x1> [axis <z>]");
                    }
                    catch(const std::exception &e) {it.fail(e.what());}
                    fm.name = "mode" + std::to_string(rk.modes.size() + 1);
                    rk.modes.push_back(fm);
                }
                if(!rk.modes.empty() && !rankine) it.fail("mode: method rankine (at zero speed: hydro ... panel ... mode)");
                if(it.has("mode_weight"))
                {
                    const int i = it.find("mode_weight");
                    rk.mode_mass = it.num(i+1); rk.mode_zg = it.num(i+2);
                    if(!(rk.mode_mass > 0.0) || rk.modes.empty()) it.fail("mode_weight <mass> <zg>: a positive mass, with modes");
                }
                if(it.has("modal"))
                {
                    const auto mo = modals.find(it.word("modal"));
                    if(mo == modals.end()) it.fail("modal '" + it.word("modal") + "' is not defined before this line");
                    if(mo->second->nmode() != (int)rk.modes.size())
                        it.fail("modal '" + it.word("modal") + "' has " + std::to_string(mo->second->nmode()) + " modes, the line " + std::to_string(rk.modes.size()));
                    for(int q=0; q<mo->second->nmode(); ++q)
                    {
                        so.mode_mass.push_back(mo->second->mass()(q));
                        so.mode_stiffness.push_back(mo->second->stiffness()(q));
                        so.mode_damping.push_back(mo->second->damping()(q));
                    }
                }
                for(int d : so.free) if(d >= 6 + (int)rk.modes.size()) it.fail("free: a mode that is not there");
                // the added resistance in the database: far (Maruo), near (pressure integration) or uniform (the near field
                // with the uniform stream: for a run about the double-body flow a second solve at the same frequencies;
                // KCS needs it, validation 13)
                const std::string drift = it.has("drift") ? it.word("drift") : "far";
                if(drift!="far" && drift!="near" && drift!="uniform") it.fail("drift: far, near or uniform");
                if(it.has("drift") && !it.has("database")) it.fail("drift: the added resistance of a database (database <file>)");
                if(it.has("radiation"))
                {
                    const std::string rw = it.word("radiation");
                    if(rw=="auto") rk.radiation = 0;
                    else if(rw=="upwind") rk.radiation = 1;
                    else if(rw=="damping") rk.radiation = 2;
                    else it.fail("radiation: auto, upwind or damping");
                }
                rk.damping_tau = it.get("damping_tau", rk.damping_tau);
                if(!(rk.damping_tau >= 0.25)) it.fail("damping_tau: at least 1/4 (the upwind scheme needs tau > 1/4)");
                rk.beach_width = it.get("beach_width", rk.beach_width);
                rk.beach_strength = it.get("beach_strength", rk.beach_strength);
                // the linear system: dense LU or iterative (hierarchical matrices with ACA, GMRES)
                if(it.has("solver"))
                {
                    const std::string sw = it.word("solver");
                    if(sw=="dense") rk.solver = 0;
                    else if(sw=="iterative") rk.solver = 1;
                    else it.fail("solver: dense or iterative");
                }
                rk.aca_eps = it.get("aca_eps", rk.aca_eps);
                rk.aca_eta = it.get("aca_eta", rk.aca_eta);
                rk.aca_leaf = (int)it.get("aca_leaf", rk.aca_leaf);
                rk.gmres_tol = it.get("gmres_tol", rk.gmres_tol);
                rk.gmres_restart = (int)it.get("gmres_restart", rk.gmres_restart);
                rk.gmres_maxit = (int)it.get("gmres_maxit", rk.gmres_maxit);
                if(!(rk.aca_eps > 0.0) || !(rk.aca_eta > 0.0) || rk.aca_leaf < 1 || !(rk.gmres_tol > 0.0) || rk.gmres_restart < 1
                   || rk.gmres_maxit < 1)
                    it.fail("aca_eps, aca_eta, gmres_tol: positive; aca_leaf, gmres_restart, gmres_maxit: at least 1");
                rk.precond_block = (int)it.get("precond_block", (double)rk.precond_block);
                rk.precond_overlap = it.get("precond_overlap", rk.precond_overlap);
                if(rk.precond_block < 1000 || !(rk.precond_overlap >= 0.0))
                    it.fail("precond_block <n>: at least 1000; precond_overlap <grid steps>: not negative");
                // hull_waves <file> <x y z> <R>: the ship's own waves around a place, for a propeller there (panel/coral_panel_own_waves.h); may repeat
                struct own_place {std::string file; Vec3 c; double R;};
                std::vector<own_place> own;
                for(int i=it.find("hull_waves"); i>=0; i=it.find("hull_waves", i+1))
                {
                    own.push_back({it.word(i+1), Vec3(it.num(i+2), it.num(i+3), it.num(i+4)), it.num(i+5)});
                    if(!rankine || !it.has("database") || it.has("pair") || it.has("ship2") || !rk.modes.empty()) it.fail("hull_waves <file> <x y z> <R>: method rankine, one ship, with a database, without mode");
                    try {for(const Vec3 &x : own_wave_points(pm, own.back().c, own.back().R)) rk.probes.push_back(x);}
                    catch(const std::exception &e) {it.fail(e.what());}
                }
                // before the solution, the words of a second ship and of the output
                it.finish({"pair", "whole", "a2", "at", "scale", "cog2", "mass2", "gyration2", "inertia2", "roll_linear2", "roll_og2", "roll_bilge_keel2"},
                          {"ship2", "waterline", "equations", "database"});
                if(check_only) continue;  // read, not computed
                try
                {
                    panel_solver ps(pm, po);
                    std::unique_ptr<rankine_seakeeping> rs, ru;
                    // pair <d>: two identical ships abreast, their centre planes at y = +d and -d (rankine_options::pair):
                    // the mesh is moved to y = +d (ship A), with it the reference point and the centre of gravity
                    panel_mesh pmp;
                    if(it.has("whole") && !it.has("pair")) it.fail("whole: with pair <d>");
                    // ship2 <mesh> | wigley <L> <B> <T> <nx> <nz> [a2 <a>] [scale <s>] at <x> <y> <z>: a second ship beside the
                    // first at the same speed and course (rankine_options::ships), its mesh moved by 'at' (y < 0: the first
                    // ship on its port side); it may differ in form, length and position along x. mass2 <m> (default the
                    // displacement), cog2 <x y z> (in the second mesh's own coordinates, moved with it; default the first
                    // ship's numbers) and gyration2 <kxx kyy kzz> | inertia2 <Ixx Iyy Izz>; its reference point the first
                    // ship's, moved with it (ref cog: its centre of gravity). The same modes free on both
                    if(it.has("ship2"))
                    {
                        if(!rankine || it.has("pair") || ref0(1) != 0.0) it.fail("ship2: method rankine, not with pair, the first ship's reference point on y = 0");
                        if(it.has("database") || encounter || drift!="far" || it.has("hull_lift") || it.has("restoring_add")
                           || it.has("equations"))
                            it.fail("ship2: not with database, encounter, drift, hull_lift, restoring_add or equations");
                        const int i2 = it.find("ship2");
                        const std::string s2 = it.word(i2+1);
                        int j2 = i2+2;
                        panel_mesh two;
                        if(s2=="wigley")
                        {
                            const int j0 = j2;
                            j2 += 5;
                            double a2 = 0.0;
                            if(j2 < (int)it.t.size() && it.is(j2, "a2")) {a2 = it.num(j2+1); j2 += 2;}
                            two = panel_mesh::wigley(it.num(j0), it.num(j0+1), it.num(j0+2), (int)it.num(j0+3), (int)it.num(j0+4), a2);
                        }
                        else
                        {
                            try {two = panel_mesh::read(path(s2));}
                            catch(const std::exception &e) {it.fail(e.what());}
                        }
                        double sc2 = 1.0;
                        Vec3 at2 = Vec3::Zero();
                        bool has_at = false;
                        for(bool more = true; more && j2 < (int)it.t.size(); )
                        {
                            if(it.is(j2, "at")) {at2 = it.vec(j2+1); j2 += 4; has_at = true;}
                            else if(it.is(j2, "scale")) {sc2 = it.num(j2+1); j2 += 2;}
                            else more = false;
                        }
                        if(!has_at || !(at2(1) < 0.0))
                            it.fail("ship2 <mesh> [scale <s>] at <x> <y> <z>: y < 0 (the second ship on the starboard side of the first)");
                        pmp = pm;
                        pmp.append(two, 1, sc2, 0.0, at2);
                        const Vec3 c2 = (it.has("cog2") ? it.need_vec("cog2") : so.cog) + at2;
                        const double m2 = it.get("mass2", 0.0), mm2 = m2 > 0.0 ? m2 : ro.rho*pmp.hydrostatics(1).volume;
                        Mat3 in2;
                        if(it.has("gyration2"))
                        {
                            const Vec3 kg = it.need_vec("gyration2");
                            in2 = (mm2*kg.cwiseProduct(kg)).asDiagonal();
                        }
                        else if(it.has("inertia2")) in2 = it.need_vec("inertia2").asDiagonal();
                        else it.fail("ship2: 'gyration2 <kxx> <kyy> <kzz>' or 'inertia2 <Ixx> <Iyy> <Izz>' is required");
                        rk.ships.push_back({rk.ref, so.cog, so.mass, so.inertia});
                        rk.ships.push_back({it.has("ref") && it.word("ref")=="cog" ? c2 : Vec3(ref0 + at2), c2, m2, in2});
                        // the second ship's roll damping: roll_linear2 <B44> and, with roll_ikeda, Ikeda's method on its own sections
                        // (roll_og2, default -cog2 z; roll_bilge_keel2 <b> <x0> <x1>, x in its own coordinates); the amplitude
                        // options (roll_amplitude, roll_wave_amplitude), roll_stations and roll_nu are common
                        if(it.has("roll_linear") && !it.has("roll_linear2")) it.fail("ship2 with roll_linear <B44>: also roll_linear2 <B44>, the second ship's (0: none)");
                        if(so.roll_b44)
                        {
                            const double b0 = it.get("roll_linear2", 0.0);
                            if(b0 < 0.0) it.fail("roll_linear2 <B44>: B44 >= 0 [N m s]");
                            std::shared_ptr<ikeda_hull> h;
                            if(it.has("roll_ikeda"))
                            {
                                panel_mesh own;
                                own.append(two, 0, sc2, 0.0, Vec3(0.0, 0.0, at2(2)));
                                try {h = std::make_shared<ikeda_hull>(ikeda_from_sections(own.sections(0, (int)it.get("roll_stations", 40))));}
                                catch(const std::exception &e) {it.fail(e.what());}
                                h->OG = it.get("roll_og2", -c2(2));
                                h->nu = it.get("roll_nu", h->nu);
                                const int ik = it.find("roll_bilge_keel2");
                                if(ik >= 0)
                                {
                                    h->bk_b = it.num(ik+1); h->bk_x0 = std::min(it.num(ik+2), it.num(ik+3)); h->bk_x1 = std::max(it.num(ik+2), it.num(ik+3));
                                    if(h->bk_b <= 0.0 || h->bk_x1 <= h->bk_x0) it.fail("roll_bilge_keel2 <breadth> <x0> <x1>");
                                }
                                std::printf("seakeeping %s: roll_ikeda, second ship: L %.4g B %.4g d %.4g Cb %.3f Cm %.3f OG %.4g, %zu sections\n", name.c_str(),
                                            h->L, h->B, h->d, h->Cb, h->Cm, h->OG, h->sec.size());
                            }
                            const double rr = ro.rho;
                            so.roll_b44_b = [h, b0, rr](double phi, double we, double U) {return b0 + (h ? ikeda_damping(*h, rr, phi, we, U).total() : 0.0);};
                        }
                        rs = std::make_unique<rankine_seakeeping>(pmp, rk);
                    }
                    else
                    if(it.has("pair"))
                    {
                        rk.pair = it.get("pair", 0.0);
                        if(!rankine || !(rk.pair > 0.0)) it.fail("pair <d>: method rankine, d > 0 (the centre planes at y = +d and -d)");
                        if(it.has("database") || encounter || so.roll_b44 || drift!="far")
                            it.fail("pair: not with database, encounter, roll damping or drift");
                        pmp.append(pm, 0, 1.0, 0.0, Vec3(0.0, rk.pair, 0.0));
                        rk.ref = ref0 + Vec3(0.0, rk.pair, 0.0);
                        so.cog(1) += rk.pair;
                        // pair <d> whole: the same two ships without the symmetry about y = 0 (rankine_options::ships), ship
                        // B meshed as well: the same results from four times the unknowns, the check of that solution
                        if(it.has("whole"))
                        {
                            pmp.append(pm, 1, 1.0, 0.0, Vec3(0.0, -rk.pair, 0.0));
                            Mat3 ib = so.inertia;
                            ib(0,1) = -ib(0,1); ib(1,0) = -ib(1,0); ib(1,2) = -ib(1,2); ib(2,1) = -ib(2,1);
                            rk.ships.push_back({rk.ref, so.cog, so.mass, so.inertia});
                            rk.ships.push_back({Vec3(rk.ref(0), -rk.ref(1), rk.ref(2)), Vec3(so.cog(0), -so.cog(1), so.cog(2)), so.mass, ib});
                            rk.pair = 0.0;
                        }
                        rs = std::make_unique<rankine_seakeeping>(pmp, rk);
                    }
                    else
                    if(rankine) rs = std::make_unique<rankine_seakeeping>(pm, rk);
                    if(rankine && drift=="uniform" && rk.double_body)
                    {
                        rankine_options rn = rk;
                        rn.double_body = false;
                        ru = std::make_unique<rankine_seakeeping>(pm, rn);
                    }
                    // the database's added resistance per result (empty: the far field)
                    auto db_raw = [&](const std::vector<seakeeping_result> &res, const seakeeping_options &sx)
                    {
                        std::vector<double> v;
                        if(drift=="far") return v;
                        const std::vector<seakeeping_result> u = ru ? ru->solve(sx) : res;
                        for(size_t i=0; i<res.size(); ++i)
                        {
                            if(std::fabs(u[i].we - res[i].we) > 1e-9*res[i].we) it.fail("drift uniform: the encounter frequencies differ");
                            v.push_back(u[i].raw_near);
                        }
                        return v;
                    };
                    FILE *f = std::fopen(fn.c_str(), "w");
                    if(!f) it.fail("cannot write " + fn);
                    char dtext[48] = "";
                    if(depth > 0.0) std::snprintf(dtext, sizeof(dtext), "depth %.6g m, ", depth);
                    if(rk.tank > 0.0) std::snprintf(dtext + std::strlen(dtext), sizeof(dtext) - std::strlen(dtext), "tank %.6g m, ", rk.tank);
                    std::fprintf(f, "# CORAL seakeeping: L %.6g m, heading %.6g deg, rho %.6g, %sreference point %.6g %.6g %.6g; per unit wave "
                                 "amplitude, exp(-i we t), phase against the wave at the origin [deg]\n# Fr lambda/L w0 we |xi1| |xi2| |xi3| |xi4| |xi5| |xi6| arg_xi3 arg_xi5 "
                                 "Raw[N/m2] Raw_fixed[N/m2] A33 B33 A55 B55 A35 B35 A53 B53 |X3| |X5| Raw_near Raw_near_fixed (Rankine: pressure integration) "
                                 "Raw_near parts: waterline %s rotation%s%s%s\n", L, so.beta*180.0/M_PI, ro.rho,
                                 dtext,
                                 rk.ref(0), rk.ref(1), rk.ref(2),
                                 rk.near_body ? "quadratic d.(alpha x W) (near_body: in the ship's axes)" : "grad-phi^2 motion-through-grad-p1", it.has("pair") ? " (pair: the columns before are ship A's, at y = +d) |xi1| arg_xi1 .. |xi6| arg_xi6 of ship B, Raw_near Raw_near_fixed of ship B, A39 B39 (heave force on ship A by the heave of ship B)"
                                 : it.has("ship2") ? " (ship2: the columns before are the first ship's, Raw the far field of both; L the first ship's) |xi1| arg_xi1 .. |xi6| arg_xi6 of the second ship, Raw_near Raw_near_fixed of the second ship, A39 B39 (heave force on the first ship by the heave of the second)"
                                 : rk.modes.empty() ? "" : " |q1| arg_q1 .. (generalized modes)", so.roll_b44_b ? " B44_visc[N m s] arg_xi4 B44_visc of the second ship" : so.roll_b44 ? " B44_visc[N m s] arg_xi4" : "",
                                 !it.has("control") ? "" : it.has("pair") ? " Raw_ctrl Raw_ctrl_fixed (control surface, ship A) the same of ship B, of the water between the ships" : " Raw_ctrl Raw_ctrl_fixed (control surface)");
                    if(it.has("database") && !rankine) it.fail("database: method rankine");
                    for(size_t iu = 0; iu < ro.U.size(); ++iu)
                    {
                        const double U = ro.U[iu];
                        so.U = U;
                        // several speeds: _1, _2, .. before the extension
                        auto per_speed = [&](std::string n)
                        {
                            const size_t dot = n.find_last_of('.');
                            return ro.U.size() < 2 ? n : n.insert(dot == std::string::npos ? n.size() : dot, "_" + std::to_string(iu + 1));
                        };
                        if(lift_per_U > 0.0) so.lift = lift_per_U*U;
                        if(so.lift > 0.0) std::printf("seakeeping %s: hull_lift b %.6g N s/m at x %.6g m\n", name.c_str(), so.lift, so.lift_x);
                        if(encounter)
                        {
                            if(!rankine) it.fail("encounter: method rankine");
                            if(!(U > 0.0)) it.fail("database: the speed must be positive (the zero-speed database: panel)");
                            // the headings in [0, 360), ascending; each solved at w0(we) or as the mirror image of one solved
                            std::vector<double> hb;
                            for(double d : (hdeg.empty() ? std::vector<double>{so.beta*180.0/M_PI} : hdeg))
                            {
                                double b = std::fmod(d*M_PI/180.0, 2.0*M_PI);
                                if(b < 0.0) b += 2.0*M_PI;
                                hb.push_back(b);
                            }
                            std::sort(hb.begin(), hb.end());
                            for(size_t j=1; j<hb.size(); ++j) if(hb[j] - hb[j-1] < 1e-9) it.fail("headings: a heading twice");
                            std::vector<std::vector<seakeeping_result>> rh(hb.size());
                            std::vector<std::vector<double>> rd(hb.size());
                            std::vector<int> solved(hb.size(), -1);
                            // the headings to solve (the rest mirror images 2 pi - beta of one of them), each at w0(we)
                            std::vector<size_t> js;
                            std::vector<double> bs;
                            std::vector<std::vector<double>> ws;
                            for(size_t j=0; j<hb.size(); ++j)
                            {
                                for(size_t q=0; q<j; ++q)
                                    if(solved[q] == (int)q && std::fabs(std::fmod(hb[q] + hb[j], 2.0*M_PI)) < 1e-9) {solved[j] = (int)q; break;}
                                if(solved[j] >= 0) continue;
                                solved[j] = (int)j;
                                std::vector<double> wj;
                                for(double we : w0)
                                {
                                    const double w = wave_field::own_frequency(we, U*std::cos(hb[j]), depth, ro.g);
                                    if(!(w > 0.0))
                                        it.fail("encounter: no wave of heading " + std::to_string(hb[j]*180.0/M_PI) + " deg meets the ship at we "
                                                + std::to_string(we) + (depth > 0.0 ? " (following seas, this depth)" : " (following seas beyond tau = 1/4)"));
                                    wj.push_back(w);
                                }
                                js.push_back(j);
                                bs.push_back(hb[j]);
                                ws.push_back(wj);
                            }
                            // all of them together: per encounter frequency one system (coral_panel_rankine.h)
                            {
                                const auto r = rs->solve_headings(so, bs, ws);
                                const auto u = drift=="uniform" && ru ? ru->solve_headings(so, bs, ws) : r;
                                for(size_t a=0; a<js.size(); ++a)
                                {
                                    rh[js[a]] = r[a];
                                    if(drift=="far") continue;
                                    for(size_t i=0; i<r[a].size(); ++i)
                                    {
                                        if(std::fabs(u[a][i].we - r[a][i].we) > 1e-9*r[a][i].we) it.fail("drift uniform: the encounter frequencies differ");
                                        rd[js[a]].push_back(u[a][i].raw_near);
                                    }
                                }
                            }
                            for(size_t j=0; j<hb.size(); ++j)
                            {
                                if(solved[j] == (int)j) continue;
                                rh[j] = rh[solved[j]];
                                rd[j] = rd[solved[j]];         // the added resistance of the mirror image the same
                                for(seakeeping_result &x : rh[j])
                                {
                                    for(int d : {1, 3, 5}) {x.X(d) = -x.X(d); x.xi(d) = -x.xi(d);}
                                    for(size_t q=0; q<rk.modes.size(); ++q)
                                        if(rk.modes[q].parity() < 0) {x.X(6 + q) = -x.X(6 + q); x.xi(6 + q) = -x.xi(6 + q);}
                                    if(!rk.probes.empty()) mirror_probes(rk.probes, x.probe);
                                }
                            }
                            std::string dbf = it.word("database");
                            if(ro.U.size() > 1)
                            {
                                const size_t dot = dbf.find_last_of('.');
                                const std::string sfx = "_" + std::to_string(iu + 1);
                                dbf = dot == std::string::npos ? dbf + sfx : dbf.substr(0, dot) + sfx + dbf.substr(dot);
                            }
                            rs->database(rh, hb, so, drift=="far" ? std::vector<std::vector<double>>{} : rd).write(path(dbf));
                            for(const own_place &q : own) own_waves(*rs, rk, rh, hb, U, q.c, q.R).write(path(per_speed(q.file)));
                            for(size_t j=0; j<hb.size(); ++j)
                            {
                                std::fprintf(f, "# heading %.6g deg\n", hb[j]*180.0/M_PI);
                                for(const auto &r : rh[j])
                                {
                                    std::fprintf(f, "%.6g %.6g %.6g %.6g", U/std::sqrt(ro.g*L), 2.0*M_PI/r.k0/L, r.w0, r.we);
                                    for(int d=0; d<6; ++d) std::fprintf(f, " %.6e", std::abs(r.xi(d)));
                                    std::fprintf(f, " %.4f %.4f %.6e %.6e", std::arg(r.xi(2))*180.0/M_PI, std::arg(r.xi(4))*180.0/M_PI, r.raw, r.raw_fixed);
                                    std::fprintf(f, " %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e", r.A(2,2), r.B(2,2), r.A(4,4), r.B(4,4),
                                                 r.A(2,4), r.B(2,4), r.A(4,2), r.B(4,2), std::abs(r.X(2)), std::abs(r.X(4)));
                            std::fprintf(f, " %.6e %.6e %.6e %.6e %.6e %.6e", r.raw_near, r.raw_near_fixed, r.raw_near_parts(0),
                                         r.raw_near_parts(1), r.raw_near_parts(2), r.raw_near_parts(3));
                            for(int q=6; q<(int)r.xi.size(); ++q) std::fprintf(f, " %.6e %.4f", std::abs(r.xi(q)), std::arg(r.xi(q))*180.0/M_PI);
                            if(so.roll_b44) std::fprintf(f, " %.6e %.4f", r.b44_visc, std::arg(r.xi(3))*180.0/M_PI);
                            std::fprintf(f, "\n");
                                }
                            }
                            continue;
                        }
                        const auto res = rankine ? rs->solve(so) : ps.seakeeping(so);
                        if(it.has("database"))
                        {
                            // the time-domain database (hydro ... file), one per speed (several: _1, _2, .. before the extension)
                            std::string dbf = it.word("database");
                            if(ro.U.size() > 1)
                            {
                                const size_t dot = dbf.find_last_of('.');
                                const std::string sfx = "_" + std::to_string(iu + 1);
                                dbf = dot == std::string::npos ? dbf + sfx : dbf.substr(0, dot) + sfx + dbf.substr(dot);
                            }
                            if(!(U > 0.0)) it.fail("database: the speed must be positive (the zero-speed database: panel)");
                            rs->database(res, so, db_raw(res, so)).write(path(dbf));
                            for(const own_place &q : own) own_waves(*rs, rk, {res}, {so.beta}, U, q.c, q.R).write(path(per_speed(q.file)));
                        }
                        for(const auto &r : res)
                        {
                            std::fprintf(f, "%.6g %.6g %.6g %.6g", U/std::sqrt(ro.g*L), 2.0*M_PI/r.k0/L, r.w0, r.we);
                            for(int d=0; d<6; ++d) std::fprintf(f, " %.6e", std::abs(r.xi(d)));
                            std::fprintf(f, " %.4f %.4f %.6e %.6e", std::arg(r.xi(2))*180.0/M_PI, std::arg(r.xi(4))*180.0/M_PI, r.raw, r.raw_fixed);
                            std::fprintf(f, " %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e", r.A(2,2), r.B(2,2), r.A(4,4), r.B(4,4),
                                         r.A(2,4), r.B(2,4), r.A(4,2), r.B(4,2), std::abs(r.X(2)), std::abs(r.X(4)));
                            std::fprintf(f, " %.6e %.6e %.6e %.6e %.6e %.6e", r.raw_near, r.raw_near_fixed, r.raw_near_parts(0),
                                         r.raw_near_parts(1), r.raw_near_parts(2), r.raw_near_parts(3));
                            for(int q=6; q<(int)r.xi.size(); ++q) std::fprintf(f, " %.6e %.4f", std::abs(r.xi(q)), std::arg(r.xi(q))*180.0/M_PI);
                            if(it.has("pair") || it.has("ship2")) std::fprintf(f, " %.6e %.6e %.6e %.6e", r.raw_near_b, r.raw_near_fixed_b, r.A(2,8), r.B(2,8));
                            if(so.roll_b44) std::fprintf(f, " %.6e %.4f", r.b44_visc, std::arg(r.xi(3))*180.0/M_PI);
                            if(so.roll_b44_b) std::fprintf(f, " %.6e", r.b44_visc_b);
                            if(rk.control > 0.0) std::fprintf(f, " %.6e %.6e", r.raw_ctrl, r.raw_ctrl_fixed);
                            if(rk.control > 0.0 && it.has("pair"))
                                std::fprintf(f, " %.6e %.6e %.6e %.6e", r.raw_ctrl_b, r.raw_ctrl_fixed_b, r.raw_ctrl_gap, r.raw_ctrl_fixed_gap);
                            std::fprintf(f, "\n");
                        }
                        if(it.has("equations") && it.has("pair")) it.fail("equations: not with pair");
                        if(it.has("equations"))
                        {
                            // the motions' equation per frequency (Rankine): the complex wave forces and motions and the
                            // matrices M, C, A, B of heave and pitch; several speeds: _1, _2, .. before the extension
                            if(!rankine) it.fail("equations <file>: method rankine");
                            std::string ef = it.word("equations");
                            if(ro.U.size() > 1)
                            {
                                const size_t dot = ef.find_last_of('.');
                                const std::string sfx = "_" + std::to_string(iu + 1);
                                ef = dot == std::string::npos ? ef + sfx : ef.substr(0, dot) + sfx + ef.substr(dot);
                            }
                            FILE *fe = std::fopen(path(ef).c_str(), "w");
                            if(!fe) it.fail("cannot write " + ef);
                            std::fprintf(fe, "# CORAL seakeeping, the motions' equation (C - we^2 (M + A) - i we B) xi = X about the reference "
                                         "point, per unit wave amplitude, exp(-i we t), heading %.9g deg\n# Fr lambda/L w0 we; X1..X6 (re im); "
                                         "xi1..xi6 (re im); then for (i,j) = 33 35 53 55: M C A B\n", so.beta*180.0/M_PI);
                            for(const auto &r : res)
                            {
                                std::fprintf(fe, "%.6g %.6g %.9g %.9g", U/std::sqrt(ro.g*L), 2.0*M_PI/r.k0/L, r.w0, r.we);
                                for(int d=0; d<6; ++d) std::fprintf(fe, " %.9e %.9e", r.X(d).real(), r.X(d).imag());
                                for(int d=0; d<6; ++d) std::fprintf(fe, " %.9e %.9e", r.xi(d).real(), r.xi(d).imag());
                                const int ij[4][2] = {{2,2}, {2,4}, {4,2}, {4,4}};
                                for(const auto &q : ij)
                                    std::fprintf(fe, " %.9e %.9e %.9e %.9e", r.M(q[0],q[1]), r.C(q[0],q[1]), r.A(q[0],q[1]), r.B(q[0],q[1]));
                                std::fprintf(fe, "\n");
                            }
                            std::fclose(fe);
                        }
                        if(rk.hull_pressure)
                            // the pressure on the hull panels, one VTK file per speed and frequency: <prefix>[_<speed>]_<i>.vtk
                            for(size_t n=0; n<res.size(); ++n)
                            {
                                char b[32];
                                std::snprintf(b, sizeof(b), "_%02d.vtk", (int)n);
                                write_hull_pressure(path(it.word("hull_pressure")) + (ro.U.size() > 1 ? "_" + std::to_string(iu + 1) : "") + b,
                                                    res[n], ro.rho, ro.g);
                            }
                        if(it.has("waterline"))
                        {
                            // the relative wave elevation along the waterline (Rankine with the near field), one block per
                            // frequency; several speeds: _1, _2, .. before the extension
                            if(!rankine || !rk.near_field) it.fail("waterline <file>: Rankine with the near field");
                            std::string wf = it.word("waterline");
                            if(ro.U.size() > 1)
                            {
                                const size_t dot = wf.find_last_of('.');
                                const std::string sfx = "_" + std::to_string(iu + 1);
                                wf = dot == std::string::npos ? wf + sfx : wf.substr(0, dot) + sfx + wf.substr(dot);
                            }
                            FILE *fw = std::fopen(path(wf).c_str(), "w");
                            if(!fw) it.fail("cannot write " + wf);
                            std::fprintf(fw, "# CORAL relative wave elevation at the waterline per unit wave amplitude, exp(-i we t), phase [deg]\n"
                                         "# heading %.9g deg\n"
                                         "# zeta: incident, diffracted and radiated waves less the vertical motion; zeta_inc: the incident "
                                         "wave alone less the motion\n# x y |zeta| arg |zeta_inc| arg length weight(n_x dl/|n_h|, 0: not in "
                                         "the added resistance) |n_h|\n", so.beta*180.0/M_PI);
                            for(const auto &r : res)
                            {
                                std::fprintf(fw, "# Fr %.6g lambda/L %.6g w0 %.9g we %.9g\n", U/std::sqrt(ro.g*L), 2.0*M_PI/r.k0/L, r.w0, r.we);
                                for(const auto &w : r.wl)
                                    std::fprintf(fw, "%.6e %.6e %.6e %.4f %.6e %.4f %.6e %.6e %.4f\n", w.x(0), w.x(1), std::abs(w.zeta),
                                                 std::arg(w.zeta)*180.0/M_PI, std::abs(w.zeta_inc), std::arg(w.zeta_inc)*180.0/M_PI, w.len, w.weight, w.nh);
                                std::fprintf(fw, "\n");
                            }
                            std::fclose(fw);
                        }
                    }
                    std::fclose(f);
                }
                catch(const std::exception &e) {it.fail(e.what());}
                continue;
            }
            it.finish({}, {"save"});
            if(check_only) continue;  // read, not computed
            try
            {
                const auto res = ship_resistance(pm, ro);
                write_resistance(path(it.has("save") ? it.word("save") : name + "_resistance.dat"), res, ro);
            }
            catch(const std::exception &e) {it.fail(e.what());}
        }
        else if(heli_keywords().count(k))
            build_heli(m, it, wakes ? wakes->inflow(-1) : wind, rho_air, dir);      // coral_input_heli.h
        else if(prop_keywords().count(k))
            build_prop(m, sound, it, rho, dir, check_only, *msg_out, waves);      // coral_input_prop.h
        else if(dp_keywords().count(k))
            build_dp(m, it, items, waves, kin, dir, check_only, *msg_out);      // coral_input_dp.h
        else if(plan_keywords().count(k))
            run_plan_item(it, sections_2d, rho, m.gravity.norm(), dir, check_only, *msg_out);      // coral_input_plan.h
        else if(k=="fluid_coupling")
        {
            fluid_order = (int)it.get("order", (double)fluid_order);
            if(fluid_order < 0 || fluid_order > 2) it.fail("order must be 0, 1 or 2");
            if(it.has("no_predictor")) fluid_predictor = false;
            if(it.has("no_net_reaction")) net_reaction = false;
            if(it.has("origin")) fluid_origin = it.need_vec("origin");
            if(it.has("record")) fluid_record = it.word("record");
        }
        else if(k!="gravity" && k!="rho" && k!="time" && k!="output" && k!="statistics" && k!="cable_fatigue" && k!="cable_fatigue_output" && k!="waves" && k!="body" && k!="joint"
                && k!="section" && k!="member" && k!="point_mass" && k!="static" && k!="modes"
                && k!="superelement" && k!="solid" && k!="breaking_solid" && k!="soil" && k!="soil_layer" && k!="pile" && k!="force" && k!="fluid_kinematics"
                && k!="point" && k!="line_type" && k!="line_contact" && k!="bathymetry" && k!="pile_flow" && k!="rocks" && k!="wind" && k!="rho_air" && k!="initial_pose" && k!="wake"
                && k!="shell" && k!="fluid_sheet" && k!="passing_ship" && k!="flow_wall" && !farm_keywords().count(k))
            it.fail("unknown keyword");
    }
    finish_prop(m, sound, *msg_out);
    if(rocks) m.add_load(std::move(rocks));
    if(stones) m.add_load(std::move(stones));
    // nets, ropes, collars and what belongs to them
    {
        farm_context fc;
        fc.stations = &stations;
        fc.kin = kin;
        fc.bathymetry = bathy;
        fc.fluid_bed = fluid_bed;
        fc.rho = rho;
        fc.wind = wind;
        fc.rho_air = rho_air;
        fc.g = m.gravity.norm();
        fc.dir = dir;
        fc.msg = msg_out;
        build_farm(*this, items, fc);
        // nets and ropes: their light nodes on stiff twines vibrate far above what the time step resolves, and the
        // geometry couples these vibrations to the motion of the net. With the default damping of the time integration
        // they grow at large time steps, with 0.4 they die out; what the step resolves keeps second order
        if(!nets.empty() && !rho_inf_given) run.ti.rho_inf = 0.4;
        // fabric as a wall of the resolved water weighs next to nothing against it: the pressures would alternate from
        // step to step with (minus) the spectral radius
        if(!walls.empty() && !rho_inf_given) run.ti.rho_inf = 0.0;
        for(auto &l : m.load_list)
            if(auto *bs = dynamic_cast<breaking_solid*>(l.get())) bs->integrator(run.ti.rho_inf);
        // and the step is repeated until its velocities agree with the water's to 1 %: no need for round-off in each
        if(!walls.empty() && !tol_given) run.ti.tol = 1.0e-6;
    }
    // no word passed over in silence
    for(const item &it : items)
        it.finish();
    // all hydro loads with excitation fluid and no lag of their own follow the fluid by the same lag, the largest they
    // need: the bodies of different hulls move with the waves of the same time
    if(fluid_exc_auto.size() > 1)
    {
        double lag = 0.0;
        for(const hydro_load *h : fluid_exc_auto)
            lag = std::max(lag, h->fluid()->lag());
        for(hydro_load *h : fluid_exc_auto)
            h->set_fluid_lag(lag);
        (*msg_out) << "CORAL: " << fluid_exc_auto.size() << " hydro loads with excitation fluid: common lag " << lag << " s" << std::endl;
    }
    if(wakes && wakes->size() > 0)
        m.add_load(std::make_unique<wake_load>(wakes));
    if(!fluid_bodies.empty())
    {
        std::vector<int> b;
        for(const auto &o : fluid_bodies)
            b.push_back(o.body);
        fluid = &static_cast<fluid_load&>(m.add_load(std::make_unique<fluid_load>(m, b, "fluid")));
        fluid->order = fluid_order;
        for(int k=0; k<(int)fluid_bodies.size(); ++k)
            if(fluid_bodies[k].added_mass.any())
                fluid->set_artificial_added_mass(k, fluid_bodies[k].added_mass.asDiagonal());
    }

    // the output in the time of the fluid (excitation fluid): the bodies follow the fluid by one lag; when nothing else
    // takes the waves or the fluid, the model lag seconds late is the model in time, shifted
    if(std::isnan(run.stats_from))
        run.stats_from = run.t_start;
    if(std::isnan(run.fatigue_from))
        run.fatigue_from = run.t_start;
    if(!run.fatigue.empty())
        cable_fatigue().open(run.fatigue_file, m, run.fatigue, run.fatigue_from, run.fatigue_every, 0.0);     // the names
    run.out_shift = 0.0;
    {
        std::vector<hydro_load*> fe;
        std::string why;
        for(const auto &l : m.load_list)
        {
            if(auto *h = dynamic_cast<hydro_load*>(l.get()))
            {
                if(h->fluid()) fe.push_back(h);
                else if(why.empty()) why = "hydro " + h->name() + " takes the waves of CORAL's time";
            }
            else if(!dynamic_cast<const spring_damper*>(l.get()) && !dynamic_cast<const gravity_load*>(l.get())
                    && !dynamic_cast<const contact_load*>(l.get()) && !dynamic_cast<const hawser*>(l.get())
                    && !dynamic_cast<const fender*>(l.get()) && !dynamic_cast<const float_point*>(l.get()) && why.empty())
                why = "load " + l->name() + " is not a hydro load with excitation fluid, a spring, a contact, a hawser, a fender, a float or gravity";
        }
        if(!fe.empty())
        {
            bool same = true, autolag = true;
            for(const hydro_load *h : fe)
            {
                same = same && std::fabs(h->fluid()->lag() - fe[0]->fluid()->lag()) < 1.0e-12;
                autolag = autolag && std::find(fluid_exc_auto.begin(), fluid_exc_auto.end(), h) != fluid_exc_auto.end();
            }
            if(!same && why.empty()) why = "the hydro loads with excitation fluid have different lags";
            if(run.out_model_time) why = "output ... model_time";
            if(why.empty())
            {
                double lag = fe[0]->fluid()->lag();
                if(autolag)
                {
                    // rounded up to a multiple of the output interval (or the step): the lines of the output at round times
                    const double q = run.out_dt > 0.0 && std::fabs(run.out_dt/run.dt - std::round(run.out_dt/run.dt)) < 1.0e-9
                                     ? run.out_dt : run.dt;
                    lag = std::ceil(lag/q - 1.0e-9)*q;
                    for(hydro_load *h : fe)
                        h->set_fluid_lag(lag);
                }
                run.out_shift = lag;
                for(float_point *f : floats)
                    f->set_lag(lag);
                (*msg_out) << "CORAL: the output in the time of the fluid: t = CORAL's time - " << lag
                          << " s (the bodies follow the sampled waves by that lag)" << std::endl;
            }
            else
                (*msg_out) << "CORAL: the output in CORAL's time (the bodies follow the fluid by their lag; not shifted: "
                          << why << ")" << std::endl;
        }
        // the floating spring ends follow the water as late as the bodies (the largest lag; at least their sampling step)
        if(run.out_shift == 0.0 && !floats.empty())
        {
            double lag = 0.0;
            for(const hydro_load *h : fe)
                lag = std::max(lag, h->fluid()->lag());
            for(float_point *f : floats)
                f->set_lag(lag);
        }
        if(!floats.empty())
            (*msg_out) << "CORAL: " << floats.size() << " spring end" << (floats.size() > 1 ? "s" : "") << " on the water surface"
                      << " (float), " << floats[0]->lag() << " s late" << std::endl;
    }

    // initial displacements (the joints, the reference positions of the loads and the line attachments
    // belong to the configuration above), then the dynamic lines settle in the displaced configuration
    for(const auto &o : offsets)
        m.bodies[o.first].x += o.second;
    // initial_pose: the whole model turned about a point and moved (a floater with all on it, as OpenFAST's initial
    // platform displacements); the body-frame rates stay, the global velocities turn with it
    if(pose_on && (pose_d.norm() > 0.0 || !pose_R.isIdentity()))
        for(const auto &l : m.load_list)
            if(const auto *be = dynamic_cast<const beam_element*>(l.get()))
            {
                std::vector<int> cb;
                be->coupled_bodies(cb);
                if(std::find(cb.begin(), cb.end(), -1) != cb.end())
                    throw std::runtime_error("initial_pose moves every body, but the beam element " + be->name()
                        + " ends on the ground: the elements at clamped ends would start strained (initial_pose is for"
                        " floating models; a superelement clamped to the ground may be moved by its interface)");
            }
    if(pose_on)
        for(rigid_body &b : m.bodies)
        {
            b.x = pose_p + pose_d + pose_R*(b.x - pose_p);
            b.R = pose_R*b.R;
            b.v = pose_R*b.v;
            b.vd = pose_R*b.vd;
        }
    if(pose_on)
    {
        for(const net_system *s : nets) s->displace(m, pose_p, pose_R, pose_d);
        for(const net_system *s : sail_nets) s->displace(m, pose_p, pose_R, pose_d);
    }
    for(const auto &st : settles)
        st.first->settle(m, st.second);
}

static_settings coral_case::static_settings_for(std::vector<std::string> *held)
{
    static_settings s;
    if(run.static_rig)
    {
        s.hold_bodies = s.keep_rates_during = true;
        for(int b=0; b<m.nbody(); ++b) s.keep_rates.push_back(b);
        return s;
    }
    for(auto &[name, h] : rotors)
    {
        if(h.hub < 0 || !h.drive || m.body(h.hub).w.norm() == 0.0)
            continue;
        h.drive->hold_in_static = true;
        if(h.aero)
            h.aero->static_loads = run.static_thrust;
        s.keep_rates.push_back(h.hub);
        if(h.gen >= 0) s.keep_rates.push_back(h.gen);
        for(int b : h.pitch_bodies) s.keep_rates.push_back(b);
        for(const auto &blade : h.blade_nodes)
            for(int b : blade) s.keep_rates.push_back(b);
        s.keep_rates_during = run.static_thrust;
        if(held) held->push_back(name);
    }
    std::sort(s.keep_rates.begin(), s.keep_rates.end());
    s.keep_rates.erase(std::unique(s.keep_rates.begin(), s.keep_rates.end()), s.keep_rates.end());
    return s;
}

}
