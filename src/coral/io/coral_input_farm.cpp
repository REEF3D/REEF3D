/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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

#include"coral/io/coral_input_farm.h"
#include"coral/io/coral_input.h"
#include"coral/aqua/coral_ballast.h"
#include"coral/aqua/coral_biofouling.h"
#include"coral/aqua/coral_feeder.h"
#include"coral/aqua/coral_float_pipe.h"
#include"coral/aqua/coral_net.h"
#include"coral/aqua/coral_net_shield.h"
#include"coral/aqua/coral_pen_ship.h"
#include"coral/aqua/coral_rov.h"
#include"coral/core/coral_inputs.h"
#include"coral/core/coral_model.h"
#include"coral/structure/coral_beam.h"
#include"coral/structure/coral_pipe_check.h"
#include"coral/structure/coral_winch.h"
#include<algorithm>
#include<cmath>
#include<fstream>
#include<functional>
#include<limits>
#include<set>
#include<sstream>

namespace coral
{

const std::set<std::string> &farm_keywords()
{
    static const std::set<std::string> k = {"current", "water", "net_type", "rope_type", "cloth_type", "net", "rope", "tie", "hang",
        "node_weight", "sinkers", "net_contact", "fouling", "bag", "skirt", "ballast", "float_pipe", "pipe_ring", "fronds", "fish",
        "pipe_check", "ship_side", "haul", "crowd", "feeding", "rov", "input", "estimate", "measure", "live", "follow"};
    return k;
}

const std::set<std::string> &farm_named()
{
    static const std::set<std::string> k = {"net_type", "rope_type", "cloth_type", "net", "rope", "tie", "hang", "node_weight",
        "sinkers", "net_contact", "fouling", "bag", "skirt", "ballast", "float_pipe", "pipe_ring", "fronds",
        "pipe_check", "ship_side", "haul", "crowd", "feeding", "rov", "input", "estimate", "measure", "follow"};
    return k;
}

namespace
{
    using item = input_item;

    std::map<std::string, rope_props> rope_types_of(const std::vector<item> &items)
    {
        std::map<std::string, rope_props> r;
        for(const item &it : items)
        {
            if(it.t[0] != "rope_type") continue;
            rope_props p;
            p.d = it.need("d");
            p.mass = it.need("mass");
            p.EA = it.need("EA");
            p.k2 = it.get("k2", 0.0);
            p.beta = it.get("beta", p.beta);
            p.D = it.get("D", p.D);
            p.Cdn = it.get("Cd", p.Cdn);
            p.Cdt = it.get("Cdt", p.Cdt);
            p.Ca = it.get("Ca", p.Ca);
            p.EI = it.get("EI", 0.0);
            p.T_break = it.get("break", 0.0);
            p.r_contact = it.get("contact", 0.0);
            p.compression = it.has("compression");
            if(!(p.d > 0.0) || !(p.mass > 0.0) || !(p.EA > 0.0)) it.fail("d, mass and EA must be > 0");
            if(r.count(it.word(1))) it.fail("rope type '" + it.word(1) + "' is defined twice");
            r[it.word(1)] = p;
        }
        return r;
    }

    std::map<std::string, net_props> net_types_of(const std::vector<item> &items)
    {
        std::map<std::string, net_props> r;
        for(const item &it : items)
        {
            if(it.t[0] != "net_type") continue;
            net_props p;
            p.screen.d = it.need("d");
            p.l = it.need("l");
            if(!(p.screen.d > 0.0) || !(p.l > p.screen.d)) it.fail("the twine diameter d must be > 0 and smaller than the bar length l");
            p.screen.Sn = it.get("Sn", square_mesh_solidity(p.screen.d, p.l));
            const double A = 0.25*M_PI*p.screen.d*p.screen.d;
            if(it.has("EA") == it.has("E")) it.fail("EA (stiffness of one twine) or E (of its material)");
            p.EA = it.has("EA") ? it.need("EA") : it.need("E")*A;
            p.k2 = it.get("k2", 0.0);
            p.rho_twine = it.get("rho", p.rho_twine);
            p.beta = it.get("beta", p.beta);
            p.Ca = it.get("Ca", p.Ca);
            p.T_break = it.get("break", 0.0);
            p.sag = it.get("sag", 0.0);
            p.screen.Cd_scale = it.get("Cd_scale", 1.0);
            p.screen.cd_max = it.get("cd_max", p.screen.cd_max);
            p.screen.Sn_max = it.get("Sn_max", p.screen.Sn_max);
            p.screen.law = it.has("lift") ? screen_law::kristiansen : screen_law::towed;
            if(it.has("drag"))
            {
                const std::string l = it.word("drag");
                if(l=="kristiansen") p.screen.law = screen_law::kristiansen;
                else if(l!="towed" || it.has("lift")) it.fail("drag towed or kristiansen; 'lift' belongs to kristiansen");
            }
            if(it.has("lift"))
            {
                const std::string l = it.word("lift");
                if(l=="kristiansen") p.screen.lift = screen_lift::kristiansen;
                else if(l=="high") p.screen.lift = screen_lift::high;
                else it.fail("lift kristiansen or high");
            }
            if(!(p.EA > 0.0) || p.screen.Sn <= 0.0 || p.screen.Sn >= 1.0) it.fail("stiffness > 0 and a solidity between 0 and 1 are needed");
            if(r.count(it.word(1))) it.fail("net type '" + it.word(1) + "' is defined twice");
            r[it.word(1)] = p;
        }
        return r;
    }

    std::map<std::string, cloth_props> cloth_types_of(const std::vector<item> &items)
    {
        std::map<std::string, cloth_props> r;
        for(const item &it : items)
        {
            if(it.t[0] != "cloth_type") continue;
            cloth_props p;
            p.Et = it.need("Et");
            p.mass = it.need("mass");
            p.nu = it.get("nu", p.nu);
            p.rho = it.get("rho", p.rho);
            p.beta = it.get("beta", p.beta);
            p.Cdn = it.get("Cd", p.Cdn);
            p.Cdt = it.get("Cdt", p.Cdt);
            p.Ca = it.get("Ca", p.Ca);
            p.sag = it.get("sag", 0.0);
            p.T_break = it.get("break", 0.0);
            if(!(p.Et > 0.0) || !(p.mass > 0.0)) it.fail("Et and mass must be > 0");
            if(r.count(it.word(1))) it.fail("cloth type '" + it.word(1) + "' is defined twice");
            r[it.word(1)] = p;
        }
        return r;
    }

    // the mesh of 'circular ...', 'box ...' or 'sheet ...'
    net_mesh shape_of(const item &it)
    {
        const int in = it.find("n");
        if(in < 0) it.fail("'n' (the panels) is required");
        auto count = [&](int i)
        {
            const int k = (int)std::lround(it.num(i));
            if(k < 1 || std::fabs(it.num(i) - k) > 1.0e-9) it.fail("the numbers of panels are whole numbers > 0");
            return k;
        };
        try
        {
            if(it.has("circular"))
            {
                const int i = it.find("circular");
                const double R = it.need("R"), zt = it.need("top"), h = it.need("depth");
                double zc = 0.0;
                int nr = 0;
                if(it.has("cone"))
                {
                    const int j = it.find("cone");
                    zc = it.num(j+1);
                    nr = count(j+2);
                }
                return net_mesh::circular(Vec3(it.num(i+1), it.num(i+2), 0.0), R, it.get("R_bottom", R), zt, zt - h, zt - h - zc,
                                          count(in+1), count(in+2), nr);
            }
            if(it.has("box"))
            {
                const int i = it.find("box");
                const double zt = it.need("top"), h = it.need("depth");
                return net_mesh::box(Vec3(it.num(i+1), it.num(i+2), 0.0), it.num(i+3), it.num(i+4), zt, zt - h, count(in+1), count(in+2),
                                     count(in+3), !it.has("open"));
            }
            if(it.has("sheet"))
            {
                const int i = it.find("sheet");
                return net_mesh::sheet(it.vec(i+1), it.vec(i+4), it.vec(i+7), count(in+1), count(in+2));
            }
        }
        catch(const std::runtime_error &e)
        {
            const std::string w = e.what();
            if(w.rfind("CORAL input", 0) == 0) throw;
            it.fail(w);
        }
        it.fail("a shape is needed: circular, box or sheet");
    }

    std::vector<std::vector<double>> table(const item &it, const std::string &file, int ncol)
    {
        std::ifstream f(file);
        if(!f) it.fail("cannot open " + file);
        std::vector<std::vector<double>> rows;
        std::string l;
        while(std::getline(f, l))
        {
            const size_t c = l.find('#');
            if(c != std::string::npos) l = l.substr(0, c);
            std::istringstream ls(l);
            std::vector<double> r;
            double x;
            while(ls >> x) r.push_back(x);
            if(!ls.eof()) it.fail(file + ": not a number in '" + l + "'");
            if(r.empty()) continue;
            if((int)r.size() != ncol) it.fail(file + ": " + std::to_string(ncol) + " numbers per line expected");
            rows.push_back(r);
        }
        if(rows.empty()) it.fail(file + " has no data");
        return rows;
    }

    // the wind of the farm times a factor that is set while the model runs
    class live_wind : public wind_inflow
    {
    public:
        explicit live_wind(std::shared_ptr<const wind_inflow> w) : w_(std::move(w)) {}
        Vec3 velocity(const Vec3 &p, double t) const override {return f*w_->velocity(p, t);}
        double hub_speed(double t) const override {return f*w_->hub_speed(t);}
        double f = 1.0;
    private:
        std::shared_ptr<const wind_inflow> w_;
    };

    // the current of the inputs: the sum of their directions times their values
    struct live_flow
    {
        std::shared_ptr<Vec3> u = std::make_shared<Vec3>(Vec3::Zero());
        std::vector<std::pair<Vec3, double>> part;
        void set(size_t k, double v)
        {
            part[k].second = v;
            u->setZero();
            for(const auto &p : part) *u += p.second*p.first;
        }
    };

    // a net system under construction and what it is called
    struct system_t {std::unique_ptr<net_system> s; std::string name; bool wake = true; double recovery = 0.0; bool nets = false;};
    struct part_t {int sys = -1; int part = -1; int node0 = 0; net_mesh mesh;};           // net, bag
    struct line_t {int sys = -1; std::vector<int> nodes;};                               // rope: its nodes in order
    struct ring_t {std::vector<int> body; std::vector<Vec3> x; std::vector<double> D;};
}

void build_farm(coral_case &c, const std::vector<input_item> &items, const farm_context &ctx0)
{
    model &m = c.m;
    farm_context ctx = ctx0;
    auto flow = std::make_shared<live_flow>();
    std::shared_ptr<live_wind> gale;
    bool live_current = false;
    for(const item &it : items)
        if(it.t[0]=="input")
        {
            live_current = live_current || it.word(2)=="current";
            if(it.word(2)=="wind" && !gale)
            {
                if(!ctx.wind) it.fail("input " + it.word(1) + " wind: the wind of the input file (wind ...) is what it scales");
                gale = std::make_shared<live_wind>(ctx.wind);
                ctx.wind = gale;
            }
        }
    const auto ropes = rope_types_of(items);
    const auto nets = net_types_of(items);
    const auto cloths = cloth_types_of(items);
    auto path = [&](const std::string &f) {return (f.empty() || f[0]=='/') ? f : ctx.dir + "/" + f;};
    auto rope_type = [&](const item &it, const std::string &n)
    {
        const auto q = ropes.find(n);
        if(q == ropes.end()) it.fail("unknown rope type '" + n + "'");
        return q->second;
    };

    // current and viscosity
    Vec3 cur = Vec3::Zero();
    std::vector<double> cz;
    std::vector<Vec3> cu;
    double ramp = 0.0, nu = 1.35e-6;
    int ncur = 0, nwater = 0;
    for(const item &it : items)
    {
        if(it.t[0]=="current" && ++ncur > 1) it.fail("the current is given twice");
        if(it.t[0]=="water" && ++nwater > 1) it.fail("the water is given twice");
        if(it.t[0]=="current")
        {
            cur = it.vec(1);
            ramp = it.get("ramp", 0.0);
            if(it.has("profile"))
                for(const auto &r : table(it, path(it.word("profile")), 4)) {cz.push_back(r[0]); cu.push_back(Vec3(r[1], r[2], r[3]));}
        }
        else if(it.t[0]=="water")
            nu = it.need("nu");
    }

    // rings of pipes
    std::map<std::string, ring_t> rings;
    for(const item &it : items)
    {
        if(it.t[0] != "pipe_ring") continue;
        const int i = it.find("members");
        if(i < 0) it.fail("'members <prefix> <n>' is required");
        if(rings.count(it.word(1))) it.fail("the ring '" + it.word(1) + "' is defined twice");
        ring_t r;
        const int n = (int)it.num(i+2);
        for(int k=0; k<n; ++k)
        {
            const auto q = ctx.stations->find(it.word(i+1) + std::to_string(k));
            if(q == ctx.stations->end()) it.fail("unknown member '" + it.word(i+1) + std::to_string(k) + "'");
            for(size_t j=0; j+1<q->second.size(); ++j)
            {
                r.body.push_back(q->second[j]);
                r.x.push_back(m.body(q->second[j]).x);
            }
        }
        rings[it.word(1)] = r;
    }
    for(const item &it : items)
    {
        if(it.t[0] != "float_pipe") continue;
        if(it.find("members") < 0) it.fail("'members <prefix> <n>' is required");
        float_pipe_props p;
        p.D = it.need("D");
        p.Cd = it.get("Cd", p.Cd);
        p.Cdt = it.get("Cdt", p.Cdt);
        p.Ca = it.get("Ca", p.Ca);
        p.n = (int)it.get("strips", p.n);
        p.Cda = it.get("Cda", p.Cda);
        std::vector<float_pipe::element> el;
        // one or several groups of members, each with the diameter that follows it
        for(int i=it.find("members"); i>=0; i=it.find("members", i+1))
        {
            const int n = (int)it.num(i+2), id = it.find("D", i), next = it.find("members", i+1);
            int ib = it.find("beside", i);
            if(next >= 0 && ib > next) ib = -1;
            for(int k=0; k<n; ++k)
            {
                const auto q = ctx.stations->find(it.word(i+1) + std::to_string(k));
                if(q == ctx.stations->end()) it.fail("unknown member '" + it.word(i+1) + std::to_string(k) + "'");
                const auto s = ib >= 0 ? ctx.stations->find(it.word(ib+1) + std::to_string(k)) : ctx.stations->end();
                if(ib >= 0 && (s == ctx.stations->end() || s->second.size() != q->second.size()))
                    it.fail("beside: no member '" + it.word(ib+1) + std::to_string(k) + "' with as many elements");
                for(size_t j=1; j<q->second.size(); ++j)
                {
                    float_pipe::element e;
                    e.a = q->second[j-1];
                    e.b = q->second[j];
                    if(e.a < 0 || e.b < 0) it.fail("a pipe that ends on the ground");
                    e.pa = m.body(e.a).x;
                    e.pb = m.body(e.b).x;
                    if(id >= 0) e.D = it.num(id+1);
                    if(ib >= 0)
                    {
                        e.na = s->second[j-1];
                        e.nb = s->second[j];
                        if(e.na < 0 || e.nb < 0) it.fail("a pipe that ends on the ground");
                        e.qa = m.body(e.na).x;
                        e.qb = m.body(e.nb).x;
                    }
                    el.push_back(e);
                }
            }
        }
        Vec3 u = cur;
        if(!cz.empty()) u += cu.back();
        auto f = std::make_unique<float_pipe>(m, el, p, ctx.kin, ctx.rho, ctx.g, u, it.word(1));
        f->set_current_ramp(ramp);
        if(ctx.wind) f->set_wind(ctx.wind, ctx.rho_air);
        if(live_current) f->set_live_current(flow->u);
        m.add_load(std::move(f));
    }

    std::vector<system_t> sys;
    std::map<std::string, int> system_of;            // the names of systems and of all parts in them
    std::map<std::string, part_t> parts;
    std::map<std::string, line_t> lines;
    auto new_system = [&](const std::string &name)
    {
        system_t s;
        s.name = name;
        s.s = std::make_unique<net_system>(ctx.kin, ctx.rho, ctx.g, name);
        s.s->nu = nu;
        s.s->set_current(cur);
        if(!cz.empty()) s.s->set_current_profile(cz, cu);
        s.s->set_current_ramp(ramp);
        if(ctx.wind) s.s->set_wind(ctx.wind, ctx.rho_air);
        if(live_current) s.s->set_live_current(flow->u);
        if(ctx.bathymetry || ctx.fluid_bed) s.s->set_seabed(ctx.bathymetry, ctx.fluid_bed);
        sys.push_back(std::move(s));
        system_of[name] = (int)sys.size() - 1;
        return (int)sys.size() - 1;
    };
    // the system of an item: 'in <net, rope or bag>', else a new one with its name
    auto system_for = [&](const item &it) -> int
    {
        if(it.has("in"))
        {
            const auto q = system_of.find(it.word("in"));
            if(q == system_of.end()) it.fail("'in " + it.word("in") + "': no net, bag or rope of that name before this line");
            return q->second;
        }
        return new_system(it.word(1));
    };
    auto unique = [&](const item &it)
    {
        const std::string n = it.word(1);
        if(parts.count(n) || lines.count(n)) it.fail("'" + n + "' is defined twice");
        if(n.find(':') != std::string::npos) it.fail("a name without ':'");
    };
    // the top row of a part on what it hangs on
    auto attach = [&](const item &it, net_system &s, const part_t &p)
    {
        std::vector<int> row = p.mesh.top;
        if(it.has("rigid"))
        {
            row.clear();
            for(int i=0; i<(int)p.mesh.x.size(); ++i) row.push_back(i);
        }
        const std::string to = it.has("attach") ? it.word("attach") : "";
        if(!to.empty() && to != "body" && to != "frame" && to != "ground")
        {
            const auto r = rings.find(it.word("attach"));
            if(r == rings.end()) it.fail("unknown collar '" + it.word("attach") + "'");
            // a net that is not where its collar is hangs on it with long rigid arms
            double pitch = 0.0, far = 0.0;
            for(size_t k=1; k<r->second.x.size(); ++k) pitch = std::max(pitch, (r->second.x[k] - r->second.x[k-1]).norm());
            for(int i : row)
            {
                int b = -1;
                double d = 1.0e300;
                for(size_t k=0; k<r->second.x.size(); ++k)
                {
                    const double e = (r->second.x[k] - p.mesh.x[i]).norm();
                    if(e < d) {d = e; b = r->second.body[k];}
                }
                s.fix_node(m, p.node0 + i, b);
                far = std::max(far, d);
            }
            if(ctx.msg && far > std::max(pitch, 1.0) && !it.has("rigid"))
                (*ctx.msg)<<"CORAL: warning: the top of "<<it.word(1)<<" lies up to "<<far<<" m away from "<<it.word("attach")
                          <<", it hangs on it with rigid arms of this length"<<std::endl;
        }
        else if(it.has("body"))
        {
            const int b = m.find_body(it.word("body"));
            if(b < 0) it.fail("unknown body '" + it.word("body") + "'");
            for(int i : row) s.fix_node(m, p.node0 + i, b);
        }
        else if(it.has("frame"))
        {
            // the nodes within tol of a node of the frame, wherever they are in the net
            const double tol = it.get("tol", 0.0);
            const std::string pre = it.word("frame");
            std::vector<int> b;
            for(const auto &q : *ctx.stations)
                if(q.first.rfind(pre, 0) == 0)
                    for(int k : q.second) if(k >= 0) b.push_back(k);
            if(b.empty()) it.fail("no member starts with '" + pre + "'");
            int n = 0;
            for(int i=0; i<(int)p.mesh.x.size(); ++i)
                for(int k : b)
                    if((m.body(k).x - p.mesh.x[i]).norm() <= tol + 1.0e-6) {s.fix_node(m, p.node0 + i, k); ++n; break;}
            if(n==0) it.fail("no node of the net lies within tol of the frame");
        }
        else
            for(int i : row) s.fix_node(m, p.node0 + i, -1);
    };
    // "<name>:<node>": system and node; -1 node: not a node reference
    auto node_ref = [&](const item &it, const std::string &w, int want) -> std::pair<int,int>
    {
        const size_t k = w.find(':');
        if(k == std::string::npos) return {-1, -1};
        const std::string n = w.substr(0, k), r = w.substr(k+1);
        auto number = [&](const std::string &x, int size)
        {
            int i = -1;
            try {size_t e; i = std::stoi(x, &e); if(e != x.size()) i = -1;} catch(...) {i = -1;}
            if(i < 0 || i >= size) it.fail("node '" + w + "': a number from 0 to " + std::to_string(size - 1) + " expected after '" + n + ":'");
            return i;
        };
        if(parts.count(n))
        {
            const part_t &p = parts[n];
            if(r=="centre")
            {
                if(p.mesh.centre < 0) it.fail("'" + n + "' has no centre (no bottom)");
                return {p.sys, p.node0 + p.mesh.centre};
            }
            for(const char *row : {"top.", "bottom."})
                if(r.rfind(row, 0) == 0)
                {
                    const std::vector<int> &v = row[0]=='t' ? p.mesh.top : p.mesh.bottom;
                    return {p.sys, p.node0 + v[number(r.substr(std::string(row).size()), (int)v.size())]};
                }
            return {p.sys, p.node0 + number(r, (int)p.mesh.x.size())};
        }
        if(lines.count(n)) return {lines[n].sys, lines[n].nodes[number(r, (int)lines[n].nodes.size())]};
        if(rings.count(n))
        {
            const ring_t &q = rings[n];
            const int i = number(r, (int)q.body.size());
            if(want < 0) return {-2, i};
            return {want, sys[want].s->add_node(m, q.body[i], q.x[i])};
        }
        it.fail("unknown net, rope or ring '" + n + "' in '" + w + "'");
    };

    if(!c.resolved_walls && ctx.msg)
        for(const item &it : items)
            if((it.t[0]=="bag" || it.t[0]=="skirt") && it.has("wall"))
                (*ctx.msg)<<"CORAL: "<<it.word(1)<<": 'wall' is for NHFLOW; here the fabric has its drag"
                          <<(it.t[0]=="bag" && !it.has("open") ? " and the model of the water it encloses" : "")<<std::endl;

    // nets and bags first, then ropes in the order of the file
    for(const item &it : items)
    {
        if(it.t[0] != "net" && it.t[0] != "bag") continue;
        unique(it);
        const bool bag = it.t[0]=="bag";
        const std::string type = it.word("type");
        part_t p;
        p.mesh = shape_of(it);
        p.sys = system_for(it);
        system_t &s = sys[p.sys];
        try
        {
            if(bag)
            {
                const auto q = cloths.find(type);
                if(q == cloths.end()) it.fail("unknown cloth type '" + type + "'");
                p.node0 = s.s->nnodes();
                p.part = s.s->add_cloth(p.mesh, q->second, it.word(1));
                attach(it, *s.s, p);
                if(it.has("wall") && c.resolved_walls)
                {
                    coral_case::wall_spec w;
                    w.s = s.s.get();
                    w.part = p.part;
                    w.wall = s.s->set_wall(p.part);
                    w.closed = p.mesh.closed;
                    if(w.closed)
                    {
                        w.head = it.get("head", 0.0);
                        w.filling = it.get("filling", 1.0);
                        if(!(w.filling > 0.0) || w.filling > 1.0) it.fail("filling must be > 0 and at most 1 with 'wall'");
                        if(it.has("pump")) {const int i = it.find("pump"); w.Q = it.num(i+1); w.t0 = it.num(i+2); w.t1 = it.num(i+3);}
                        if(w.t1 < w.t0) it.fail("pump <Q> <t0> <t1>: t1 lies before t0");
                        if(it.has("leak")) it.fail("'leak' is not available with 'wall'");
                    }
                    c.walls.push_back(w);
                }
                else if(!it.has("open") && p.mesh.closed)
                {
                    s.s->set_bag_sloshing(!it.has("no_sloshing"));
                    s.s->set_bag(p.part, it.need("head"), it.get("filling", 1.0));
                    double Q = 0.0, t0 = 0.0, t1 = 0.0;
                    if(it.has("pump")) {const int i = it.find("pump"); Q = it.num(i+1); t0 = it.num(i+2); t1 = it.num(i+3);}
                    if(t1 < t0) it.fail("pump <Q> <t0> <t1>: t1 lies before t0");
                    s.s->set_bag_flow(Q, t0, t1, it.get("leak", 0.0));
                }
            }
            else
            {
                const auto q = nets.find(type);
                if(q == nets.end()) it.fail("unknown net type '" + type + "'");
                p.part = s.s->add_net(p.mesh, q->second, it.word(1), &p.node0);
                attach(it, *s.s, p);
                s.nets = true;
                if(it.has("no_wake")) s.wake = false;
                s.recovery = std::max(s.recovery, it.get("wake_recovery", 0.0));
            }
        }
        catch(const std::runtime_error &e)
        {
            const std::string w = e.what();
            if(w.rfind("CORAL input", 0) == 0) throw;
            it.fail(w);
        }
        parts[it.word(1)] = p;
        system_of[it.word(1)] = p.sys;
    }
    for(const item &it : items)
    {
        if(it.t[0] != "skirt") continue;
        const std::string n = it.word("net"), type = it.word("type");
        if(!parts.count(n)) it.fail("unknown net '" + n + "'");
        const auto q = cloths.find(type);
        if(q == cloths.end()) it.fail("unknown cloth type '" + type + "'");
        const part_t &p = parts[n];
        const double d = it.need("depth");
        double zt = -1.0e300;
        for(int i : p.mesh.top) zt = std::max(zt, p.mesh.x[i](2));
        // the panels of the net whose lowest node lies above the edge of the skirt
        net_mesh k;
        std::map<int, int> index;
        std::vector<int> nodes, covered;
        for(int j=0; j<(int)p.mesh.panels.size(); ++j)
        {
            const auto &a = p.mesh.panels[j];
            double z = 1.0e300;
            for(int i=0; i<a.np; ++i) z = std::min(z, p.mesh.x[a.n[i]](2));
            if(z < zt - d - 1.0e-6*std::max(1.0, d) || a.part != 0) continue;
            net_mesh::panel b = a;
            for(int i=0; i<a.np; ++i)
            {
                if(!index.count(a.n[i]))
                {
                    index[a.n[i]] = (int)k.x.size();
                    k.x.push_back(p.mesh.x[a.n[i]]);
                    nodes.push_back(p.node0 + a.n[i]);
                }
                b.n[i] = index[a.n[i]];
            }
            k.panels.push_back(b);
            covered.push_back(j);
        }
        if(k.panels.empty()) it.fail("depth: the skirt covers no whole panel of the net (its panels are larger)");
        for(int i : p.mesh.top) if(index.count(i)) k.top.push_back(index[i]);
        const int sk = sys[p.sys].s->add_cloth(k, q->second, it.word(1), nodes);
        if(it.has("wall") && c.resolved_walls)
        {
            coral_case::wall_spec w;
            w.s = sys[p.sys].s.get();
            w.part = sk;
            w.wall = w.s->set_wall(sk);
            c.walls.push_back(w);
        }
        for(int j : covered) sys[p.sys].s->cover_panel(p.part, j);
        system_of[it.word(1)] = p.sys;
    }

    auto rope_end = [&](const item &it, const char *key, int want) -> std::pair<int,int>
    {
        const int i = it.find(key);
        if(i < 0) it.fail("the ends 'a ..' and 'b ..' are required");
        const std::string w = it.word(i+1);
        // the bodies of a collar have a colon in their name as well: 'c.p0:3 <x y z>'
        if(w.find(':') != std::string::npos && m.find_body(w) < 0) return node_ref(it, w, want);
        if(want < 0) return {-1, -1};
        if(w=="at") return {want, sys[want].s->add_node(it.vec(i+2))};
        const int b = w=="ground" ? -1 : m.find_body(w);
        if(b < 0 && w != "ground") it.fail("unknown body '" + w + "'");
        return {want, sys[want].s->add_node(m, b, it.vec(i+2))};
    };
    for(const item &it : items)
    {
        if(it.t[0]=="rope")
        {
            unique(it);
            // the system: 'in', or that of a node it ends on
            int k = -1;
            if(it.has("in")) k = system_for(it);
            for(const char *key : {"a", "b"})
            {
                const int q = rope_end(it, key, -1).first;
                if(q < 0) continue;
                if(k >= 0 && q != k) it.fail("its ends belong to different systems (put the nets into one with 'in')");
                k = q;
            }
            if(k < 0) k = new_system(it.word(1));
            const auto a = rope_end(it, "a", k), b = rope_end(it, "b", k);
            const int n = (int)it.get("n", 10), first = sys[k].s->nnodes();
            try {sys[k].s->add_rope(a.second, b.second, n, rope_type(it, it.word("type")), it.get("L", -1.0), it.word(1));
                 if(it.has("seabed")) sys[k].s->set_seabed(std::make_shared<seabed_plane>(it.need("seabed"), 0.0, 0.0));
                 sys[k].s->drape(sys[k].s->nparts() - 1);
                 const double Lr = it.get("L", -1.0), gap = (sys[k].s->node_start(b.second) - sys[k].s->node_start(a.second)).norm();
                 if(ctx.msg && Lr > 0.0 && gap > 1.2*Lr && !sys[k].s->node_free(a.second) && !sys[k].s->node_free(b.second))
                     (*ctx.msg)<<"CORAL: warning: rope "<<it.word(1)<<" of "<<Lr<<" m starts between ends "<<gap<<" m apart, stretched by "
                               <<std::lround(100.0*(gap/Lr - 1.0))<<" %"<<std::endl;
                 if(it.has("break_time")) sys[k].s->set_failure(sys[k].s->nparts() - 1, it.need("break_time"));}
            catch(const std::runtime_error &e) {const std::string w = e.what(); if(w.rfind("CORAL input", 0) == 0) throw; it.fail(w);}
            line_t l;
            l.sys = k;
            l.nodes.push_back(a.second);
            for(int i=0; i<n-1; ++i) l.nodes.push_back(first + i);
            l.nodes.push_back(b.second);
            lines[it.word(1)] = l;
            system_of[it.word(1)] = k;
        }
        else if(it.t[0]=="fronds")
        {
            const std::string r = it.word("on");
            if(!lines.count(r)) it.fail("unknown rope '" + r + "'");
            const line_t l = lines[r];
            const int i = it.find("fronds", it.find("nodes"));
            if(i < 0) it.fail("'fronds <per node> <length> <width> <thickness>' is required");
            const double k = it.num(i+1), L = it.num(i+2), b = it.num(i+3), h = it.num(i+4), A = b*h;
            if(!(k > 0.0) || !(L > 0.0) || !(A > 0.0)) it.fail("fronds: number, length, width and thickness > 0");
            const double rf = it.get("rho", 1050.0), E = it.get("E", 5.0e6);
            const int ns = (int)it.get("segments", 5);
            // k blades side by side: their stiffness, mass, volume and width together
            rope_props p;
            p.EA = k*E*A;
            p.EI = k*E*b*h*h*h/12.0;
            p.mass = k*rf*A;
            p.d = std::sqrt(4.0*k*A/M_PI);
            p.D = k*b;
            p.Cdn = it.get("Cd", 1.2);
            p.Cdt = it.get("Cdt", 0.02);
            p.Ca = it.get("Ca", 1.0);
            p.beta = it.get("beta", 0.02);
            net_system &s = *sys[l.sys].s;
            for(size_t q=0; q<l.nodes.size(); ++q)
            {
                const int tip = s.add_node(s.node_start(l.nodes[q]) - Vec3(0.0, 0.0, L));
                s.add_rope(l.nodes[q], tip, ns, p, L, it.word(1) + std::to_string(q));
            }
        }
        else if(it.t[0]=="tie")
        {
            const std::string n = it.word(1), r = it.word("ring");
            if(!parts.count(n)) it.fail("unknown net '" + n + "'");
            if(!rings.count(r)) it.fail("unknown ring '" + r + "'");
            const part_t &p = parts[n];
            const ring_t &q = rings[r];
            net_system &s = *sys[p.sys].s;
            int j = 0;
            for(int i : p.mesh.bottom)
            {
                size_t b = 0;
                for(size_t k=1; k<q.x.size(); ++k)
                    if((q.x[k] - p.mesh.x[i]).norm() < (q.x[b] - p.mesh.x[i]).norm()) b = k;
                if(!it.has("type")) s.fix_node(m, p.node0 + i, q.body[b]);
                else
                    s.add_rope(p.node0 + i, s.add_node(m, q.body[b], q.x[b]), (int)it.get("n", 1), rope_type(it, it.word("type")),
                               it.get("L", -1.0), n + "_tie" + std::to_string(j));
                ++j;
            }
        }
        else if(it.t[0]=="hang")
        {
            const std::string r = it.word("ring"), f = it.word("from");
            if(!rings.count(r)) it.fail("unknown ring '" + r + "'");
            if(!rings.count(f)) it.fail("unknown collar '" + f + "'");
            // from the outer pipe of a double collar
            const ring_t &lo = rings[r], &up = rings.count(f + ".outer") ? rings[f + ".outer"] : rings[f];
            const int k = system_for(it), n = (int)it.need("n");
            if(n < 1 || n > (int)up.x.size()) it.fail("n: from 1 to the number of nodes of the collar");
            for(int i=0; i<n; ++i)
            {
                const size_t a = (size_t)((long)i*(long)up.x.size()/n);
                size_t b = 0;
                for(size_t j=1; j<lo.x.size(); ++j)
                    if((lo.x[j] - up.x[a]).norm() < (lo.x[b] - up.x[a]).norm()) b = j;
                net_system &s = *sys[k].s;
                const int na = s.add_node(m, up.body[a], up.x[a]), nb = s.add_node(m, lo.body[b], lo.x[b]);
                s.add_rope(na, nb, (int)it.need("segments"), rope_type(it, it.word("type")), it.get("L", -1.0), it.word(1) + std::to_string(i));
            }
        }
    }
    std::set<std::string> crowded, fouled;
    for(const item &it : items)
    {
        weight_props w;
        if(it.t[0]=="node_weight" || it.t[0]=="sinkers")
        {
            w.mass = it.need("mass");
            w.volume = it.get("volume", 0.0);
            w.CdA = it.get("CdA", 0.0);
            w.Ca = it.get("Ca", w.Ca);
            w.height = it.get("height", -1.0);
        }
        if(it.t[0]=="node_weight")
        {
            const auto q = node_ref(it, it.word("at"), -1);
            if(q.first < 0) it.fail("'at': a node of a net or rope (<net>:centre, <rope>:<i>)");
            sys[q.first].s->add_weight(q.second, w);
            sys[q.first].s->name_node(q.second, it.word(1));
        }
        else if(it.t[0]=="sinkers")
        {
            const std::string n = it.word("net");
            if(!parts.count(n)) it.fail("unknown net '" + n + "'");
            const part_t &p = parts[n];
            const int in = it.find("n", it.find("net") + 2);       // the net may be called n
            if(in < 0) it.fail("'n' is required");
            const int k = (int)it.num(in + 1), size = (int)p.mesh.bottom.size();
            if(k < 1 || k > size) it.fail("n: from 1 to " + std::to_string(size) + ", the nodes of the bottom row");
            for(int i=0; i<k; ++i)
            {
                // around a pen; from edge to edge of a sheet
                const int j = p.mesh.ring ? (int)((long)i*size/k) : k==1 ? size/2 : (int)std::lround((double)i*(size - 1)/(k - 1));
                sys[p.sys].s->add_weight(p.node0 + p.mesh.bottom[j], w);
            }
        }
        else if(it.t[0]=="net_contact")
        {
            const std::string n = it.word(1);
            if(!system_of.count(n)) it.fail("unknown net '" + n + "'");
            net_system &s = *sys[system_of[n]].s;
            contact_props q;
            q.k = it.get("k", q.k);
            q.c = it.get("c", q.c);
            q.mu = it.get("mu", q.mu);
            q.v_eps = it.get("v_eps", q.v_eps);
            s.set_contact(q);
            for(int i=it.find("ring"); i>=0; i=it.find("ring", i+1))
            {
                const std::string r = it.word(i+1);
                if(!rings.count(r)) it.fail("unknown ring '" + r + "'");
                const ring_t &g = rings[r];
                const double rad = 0.5*it.need("D");
                std::vector<int> id;
                for(size_t k=0; k<g.x.size(); ++k) id.push_back(s.add_node(m, g.body[k], g.x[k]));
                for(size_t k=0; k<g.x.size(); ++k) s.add_tube(id[k], id[(k+1)%g.x.size()], rad);
            }
        }
        else if(it.t[0]=="fouling")
        {
            const std::string n = it.word(1);
            if(!parts.count(n)) it.fail("unknown net '" + n + "'");
            if(!fouled.insert(n).second) it.fail("the fouling of the net '" + n + "' is given twice");
            try
            {
                biofouling b;
                if(it.has("file"))
                {
                    std::vector<biofouling::row> rows;
                    for(const auto &r : table(it, path(it.word("file")), 3)) rows.push_back({r[0], r[1], r[2]});
                    b = biofouling::table(rows);
                }
                else if(it.has("logistic"))
                    b = biofouling::logistic(it.need("dSn"), it.need("mass"), it.get("d50", 30.0), it.get("tau", 10.0));
                else
                    it.fail("logistic or file");
                b.set_time(it.get("day", 0.0), it.get("rate", 1.0/86400.0));
                b.set_depth_scale(it.get("depth", 0.0));
                b.set_density(it.get("rho", b.density()));
                for(int i=it.find("wash"); i>=0; i=it.find("wash", i+1)) b.add_washing(it.num(i+1), it.num(i+2));
                sys[parts[n].sys].s->set_fouling(parts[n].part, std::make_shared<biofouling>(b));
            }
            catch(const std::runtime_error &e) {const std::string x = e.what(); if(x.rfind("CORAL input", 0) == 0) throw; it.fail(x);}
        }
        else if(it.t[0]=="fish")
        {
            const auto q = parts.find(it.word(1));
            if(q == parts.end()) it.fail("unknown net '" + it.word(1) + "'");
            if(!q->second.mesh.closed) it.fail("the net " + it.word(1) + " is open at the bottom, it holds no fish");
            c.fish_nets.push_back({sys[q->second.sys].s.get(), q->second.part});
        }
        else if(it.t[0]=="haul")
        {
            const std::string n = it.word(1);
            if(!lines.count(n)) it.fail("unknown rope '" + n + "'");
            net_system &s = *sys[lines[n].sys].s;
            for(int k=0; k<s.nparts(); ++k)
                if(s.part_name(k)==n)
                    try {s.haul_rope(k, it.need("speed"), it.need("from"), it.need("until"), it.get("min", 0.1));}
                    catch(const std::runtime_error &e) {const std::string x = e.what(); if(x.rfind("CORAL input", 0) == 0) throw; it.fail(x);}
        }
        else if(it.t[0]=="crowd")
        {
            const auto q = parts.find(it.word(1));
            if(q == parts.end()) it.fail("unknown net '" + it.word(1) + "'");
            if(!crowded.insert(it.word(1)).second) it.fail("the fish of the net '" + it.word(1) + "' are given twice");
            try {sys[q->second.sys].s->set_crowd(q->second.part, it.need("mass"), it.get("packed", 250.0), it.get("stiffness", 500.0));}
            catch(const std::runtime_error &e) {const std::string x = e.what(); if(x.rfind("CORAL input", 0) == 0) throw; it.fail(x);}
        }
        else if(it.t[0]=="ballast")
        {
            const int b = m.find_body(it.word("body"));
            if(b < 0) it.fail("unknown body '" + it.word("body") + "'");
            const double t0 = it.get("t0", 0.0), t1 = it.get("t1", t0);
            if(t1 < t0) it.fail("t1 lies before t0");
            m.add_load(std::make_unique<ballast_tank>(m, b, it.vec("at", m.body(b).x), it.need("mass"), t0, t1, it.word(1)));
        }
    }

    // two parts of one name would share their channels
    std::set<std::string> named_parts;
    for(const system_t &s : sys)
        for(int k=0; k<s.s->nparts(); ++k)
            if(!named_parts.insert(s.s->part_name(k)).second)
                throw std::runtime_error("CORAL input: two nets, ropes or cloths are called '" + s.s->part_name(k) + "'");

    // the wakes: one shield for all nets with the same recovery length, so that pens lie in the wake of others
    std::map<double, std::shared_ptr<net_shield>> shields;
    for(system_t &s : sys)
    {
        try {s.s->finish(m);}
        catch(const std::runtime_error &e) {throw std::runtime_error(std::string("CORAL input: ") + e.what());}
        if(s.nets && s.wake)
        {
            auto &h = shields[s.recovery];
            if(!h) h = std::make_shared<net_shield>(s.recovery);
            s.s->set_shield(h);
        }
        if(ctx.msg)
        {
            std::ostream *o = ctx.msg;
            s.s->message = [o](const std::string &t) {(*o)<<"CORAL: "<<t<<std::endl;};
            (*o)<<"CORAL: net system "<<s.name<<": "<<s.s->nparts()<<" parts, "<<s.s->nnodes()<<" nodes, "<<s.s->panels().size()<<" panels, "
                <<s.s->nbars()<<" bars, "<<s.s->cloths().size()<<" cloth triangles"<<std::endl;
        }
        c.nets.push_back(s.s.get());
        m.add_load(std::move(s.s));
    }

    // what works on the finished nets: stresses of the pipes, a ship alongside, feeding, vehicles
    auto net_of = [&](const item &it, const std::string &n, int &part) -> net_system*
    {
        const auto q = parts.find(n);
        if(q == parts.end()) it.fail("unknown net '" + n + "'");
        part = q->second.part;
        for(net_system *s : c.nets) if(s->name() == sys[q->second.sys].name) return s;
        it.fail("unknown net '" + n + "'");
    };
    auto free_flow = [cur, cz, cu, ramp, flow](double z, double t) -> Vec3
    {
        Vec3 u = cur;
        if(!cz.empty())
        {
            const size_t k = std::upper_bound(cz.begin(), cz.end(), z) - cz.begin();
            if(k == 0) u += cu.front();
            else if(k == cz.size()) u += cu.back();
            else {const double s = (z - cz[k-1])/(cz[k] - cz[k-1]); u += (1.0 - s)*cu[k-1] + s*cu[k];}
        }
        if(ramp > 0.0 && t < ramp) u *= 0.5*(1.0 - std::cos(M_PI*std::max(t, 0.0)/ramp));
        return u + *flow->u;
    };
    std::map<std::string, rov*> rovs;
    for(const item &it : items)
    {
        try
        {
            if(it.t[0]=="pipe_check")
            {
                std::vector<const beam_element*> e;
                for(int i=it.find("members"); i>=0; i=it.find("members", i+1))
                    for(int k=0; k<(int)it.num(i+2); ++k)
                    {
                        const std::string n = it.word(i+1) + std::to_string(k) + ".e";
                        const size_t before = e.size();
                        for(const auto &l : m.load_list)
                            if(l->name().rfind(n, 0) == 0)
                                if(const beam_element *b = dynamic_cast<const beam_element*>(l.get())) e.push_back(b);
                        if(e.size() == before) it.fail("no beam element '" + n + "<k>'");
                    }
                m.add_load(std::make_unique<pipe_check>(e, it.need("D"), it.need("t"), it.need("E"), it.word(1)));
            }
            else if(it.t[0]=="ship_side")
            {
                const int b = m.find_body(it.word("ship"));
                if(b < 0) it.fail("unknown body '" + it.word("ship") + "'");
                const std::string cn = it.word("collar");
                std::vector<pen_ship::element> e;
                for(const std::string &n : {cn, cn + ".outer"})
                {
                    if(!rings.count(n)) continue;
                    const ring_t &r = rings[n];
                    for(size_t k=0; k<r.body.size(); ++k)
                    {
                        pen_ship::element q;
                        q.a = r.body[k];
                        q.b = r.body[(k + 1)%r.body.size()];
                        q.D = it.need("D");
                        e.push_back(q);
                    }
                }
                if(e.empty()) it.fail("unknown collar '" + cn + "'");
                pen_ship_props p;
                p.k = it.get("stiffness", p.k);
                p.c = it.get("damping", p.c);
                p.mu = it.get("friction", p.mu);
                if(it.has("size")) {const int i = it.find("size"); p.length = it.num(i+1); p.height = it.num(i+2);}
                m.add_load(std::make_unique<pen_ship>(m, e, b, it.need_vec("at"), it.need_vec("normal"), p, it.word(1)));
            }
            else if(it.t[0]=="feeding")
            {
                int part;
                const net_system *s = net_of(it, it.word("net"), part);
                if(!parts.at(it.word("net")).mesh.closed) it.fail("the net " + it.word("net") + " is open at the bottom: all feed would count as lost");
                feeder_props p;
                p.rate = it.need("rate");
                p.sink = it.need("sink");
                p.t0 = it.get("from", p.t0);
                p.t1 = it.get("until", p.t1);
                if(it.has("at")) {const int i = it.find("at"); p.x = it.num(i+1); p.y = it.num(i+2);}
                if(it.has("ring")) {const int i = it.find("ring"); p.R0 = it.num(i+1); p.R1 = it.num(i+2);}
                if(it.has("fish")) {const int i = it.find("fish"); p.z1 = it.num(i+1); p.z2 = it.num(i+2);}
                p.tau = it.need("tau");
                p.D = it.get("diffusivity", p.D);
                p.parcels = (int)it.get("parcels", p.parcels);
                p.seed = (unsigned)it.get("seed", p.seed);
                m.add_load(std::make_unique<feeder>(*s, part, p, ctx.kin, free_flow, it.word(1)));
            }
            else if(it.t[0]=="rov")
            {
                const int b = m.find_body(it.word("body"));
                if(b < 0) it.fail("unknown body '" + it.word("body") + "'");
                rov_props p;
                p.rho = ctx.rho;
                p.g = ctx.g;
                p.V = it.need("volume");
                p.zb = it.get("zb", p.zb);
                p.CdA = it.need_vec("CdA");
                p.ma = it.need_vec("added");
                p.K = it.vec("turning", Vec3::Zero());
                p.ia = it.vec("added_inertia", Vec3::Zero());
                const int i = it.find("thrust");
                if(i < 0) it.fail("'thrust <surge> <sway> <heave> <yaw>' is required");
                for(int k=0; k<4; ++k) p.T[k] = it.num(i+1+k);
                p.tau = it.get("lag", p.tau);
                p.wn = it.get("wn", p.wn);
                p.zeta = it.get("zeta", p.zeta);
                p.ff = it.get("ff", p.ff);
                auto v = std::make_unique<rov>(m, b, p, ctx.kin, free_flow, it.word(1));
                std::vector<rov::waypoint> way;
                for(int k=it.find("way"); k>=0; k=it.find("way", k+1)) way.push_back({it.num(k+1), it.vec(k+2), it.num(k+5)*M_PI/180.0});
                for(size_t k=1; k<way.size(); ++k) if(!(way[k].t > way[k-1].t)) it.fail("way: the times must increase");
                v->set_way(way);
                if(it.has("inspect"))
                {
                    rov::inspection q;
                    q.net = net_of(it, it.word("inspect"), q.part);
                    q.distance = it.get("distance", q.distance);
                    if(it.has("depths")) {const int k = it.find("depths"); q.z1 = it.num(k+1); q.z2 = it.num(k+2); q.step = it.num(k+3);}
                    q.speed = it.get("speed", q.speed);
                    q.t0 = it.get("from", 0.0);
                    q.outside = it.has("outside");
                    const Vec3 x = m.body(b).x;
                    Vec3 o = Vec3::Zero();
                    for(int n : q.net->part_top(q.part)) o += q.net->node_start(n)/(double)q.net->part_top(q.part).size();
                    q.start = std::atan2(x(1) - o(1), x(0) - o(0));
                    v->set_inspection(q);
                }
                rovs[it.word(1)] = v.get();
                m.add_load(std::move(v));
            }
        }
        catch(const std::runtime_error &e) {const std::string x = e.what(); if(x.rfind("CORAL input", 0) == 0) throw; it.fail(x);}
    }
    for(const item &it : items)
    {
        if(it.t[0] != "input") continue;
        live_input q;
        q.name = it.word(1);
        for(const live_input &o : c.inputs) if(o.name == q.name) it.fail("input '" + q.name + "' is defined twice");
        const std::string &k = it.word(2);
        double start = 0.0;
        if(k=="current")
        {
            flow->part.push_back({it.vec(3), 0.0});
            const size_t i = flow->part.size() - 1;
            q.unit = "m/s";
            q.what = "current along the given direction, added to the one of the input file";
            q.apply = [flow, i](double v) {flow->set(i, v);};
        }
        else if(k=="wind")
        {
            start = 1.0;
            q.unit = "1";
            q.what = "factor on the wind of the input file";
            q.apply = [gale](double v) {gale->f = v;};
        }
        else if(k=="force")
        {
            const int b = m.find_body(it.word(3));
            if(b < 0) it.fail("unknown body '" + it.word(3) + "'");
            const Vec3 d = it.vec(7);
            if(!(d.norm() > 0.0)) it.fail("the direction of the force must not be zero");
            live_force *f = static_cast<live_force*>(&m.add_load(std::make_unique<live_force>(m, b, it.vec(4), d.normalized(), q.name)));
            q.unit = "N";
            q.what = "force on " + it.word(3);
            q.apply = [f](double v) {f->set(v);};
        }
        else if(k=="haul")
        {
            const std::string n = it.word(3);
            q.unit = "m/s";
            q.what = "speed at which " + n + " is hauled in";
            for(const auto &l : m.load_list)
                if(l->name() == n)
                    if(winch *w = dynamic_cast<winch*>(l.get())) q.apply = [w](double v) {w->set_live_speed(v);};
            for(net_system *s : c.nets)
                for(int i=0; i<s->nparts(); ++i)
                    if(s->part_name(i) == n && s->part_kind(i) == net_system::kind::rope)
                    {
                        s->haul_rope(i, 0.0, 0.0, 1.0);
                        q.apply = [s, i](double v) {s->set_haul_speed(i, v);};
                    }
            if(!q.apply) it.fail("no winch or rope '" + n + "'");
        }
        else if(k=="drag")
        {
            int part;
            net_system *s = net_of(it, it.word(3), part);
            start = 1.0;
            q.unit = "1";
            q.what = "factor on the drag and lift of the net " + it.word(3);
            q.apply = [s, part](double v) {s->set_drag_factor(part, v);};
        }
        else if(k=="rov")
        {
            const auto r = rovs.find(it.word(3));
            if(r == rovs.end()) it.fail("unknown rov '" + it.word(3) + "'");
            rov *v = r->second;
            const std::string a = it.word(4);
            const int i = a=="x" ? 0 : a=="y" ? 1 : a=="z" ? 2 : a=="heading" ? 3 : -1;
            if(i < 0) it.fail("x, y, z or heading");
            start = v->wanted_start(i);
            q.unit = i < 3 ? "m" : "deg";
            q.what = "wanted " + a + " of " + it.word(3);
            q.apply = [v, i](double y) {v->set_wanted(i, i < 3 ? y : y*M_PI/180.0);};
        }
        else
            it.fail("input " + q.name + ": current, wind, force, haul, drag or rov");
        q.set(it.get("start", start));
        c.inputs.push_back(q);
    }
    // of a run beside measurements
    for(const item &it : items)
    {
        if(it.t[0]=="estimate")
        {
            live_settings::unknown u;
            u.input = it.word(1);
            u.sigma = it.need("sigma");
            u.has_start = it.has("start");
            u.start = it.get("start", 0.0);
            u.drift = it.get("drift", 0.0);
            u.min = it.get("min", u.min);
            u.max = it.get("max", u.max);
            u.step = it.get("step", 0.0);
            if(!(u.sigma > 0.0)) it.fail("sigma must be > 0");
            c.live.x.push_back(u);
        }
        else if(it.t[0]=="measure")
        {
            live_settings::sensor y;
            y.channel = it.word(1);
            y.sigma = it.need("sigma");
            y.column = (int)it.get("column", 0);
            y.factor = it.get("factor", 1.0);
            y.offset = it.get("offset", 0.0);
            if(!(y.sigma > 0.0)) it.fail("sigma must be > 0");
            c.live.y.push_back(y);
        }
        else if(it.t[0]=="follow")
        {
            live_settings::feed u;
            u.input = it.word(1);
            u.column = (int)it.need("column");
            u.factor = it.get("factor", 1.0);
            u.offset = it.get("offset", 0.0);
            if(u.column < 1) it.fail("column: 1 is the first after the time");
            c.live.u.push_back(u);
        }
        else if(it.t[0]=="live")
        {
            c.live.window = it.get("window", c.live.window);
            c.live.settle = it.get("settle", c.live.settle);
            if(!(c.live.window > 0.0) || c.live.settle < 0.0) it.fail("window > 0 and settle >= 0");
        }
    }
}

}
