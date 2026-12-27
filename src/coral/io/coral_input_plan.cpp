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
#include"coral/io/coral_input_plan.h"
#include"coral/panel/coral_plan_waves.h"
#include<algorithm>
#include<cmath>
#include<cstdlib>
#include<fstream>
#include<sstream>

namespace coral
{
namespace
{
    std::string in_folder(const std::string &f, const std::string &dir) {return f.empty() || f[0]=='/' || dir.empty() ? f : dir + "/" + f;}

    bool is_number(const input_item &it, int i)
    {
        if(i >= (int)it.t.size()) return false;
        char *e;
        std::strtod(it.t[i].c_str(), &e);
        return *e == 0;
    }

    // the words of the line in turn: every one has to belong to a key
    void section_item(const input_item &it, section_table &sections, double rho, double g, const std::string &dir, bool check_only, std::ostream &out)
    {
        const std::string name = it.word(1);
        section_waves_options o;
        o.rho = rho;
        o.g = g;
        std::vector<double> T, beta;
        std::string save = name + "_section.dat";
        for(int i=2; i<(int)it.t.size(); )
        {
            const std::string k = it.word(i++);
            if(k=="box") {o.box.push_back({it.num(i), it.num(i+1), it.num(i+2)}); i += 3;}
            else if(k=="periods")
            {
                const double a = it.num(i), b = it.num(i+1);
                const int n = (int)it.num(i+2);
                i += 3;
                if(!(a > 0.0) || n < 1 || (n > 1 && !(b > a))) it.fail("periods: 0 < T_min < T_max and n >= 1");
                for(int j=0; j<n; ++j) T.push_back(n > 1 ? a + (b - a)*j/(n - 1.0) : a);
            }
            else if(k=="heading") {if(!is_number(it, i)) it.fail("heading: a number is needed"); while(is_number(it, i)) beta.push_back(it.num(i++)*M_PI/180.0);}
            else if(k=="depth") o.depth = it.num(i++);
            else if(k=="mass") {o.mass = it.num(i++); if(!(o.mass > 0.0)) it.fail("mass must be > 0");}
            else if(k=="cog") {o.cog_x = it.num(i); o.cog_z = it.num(i+1); i += 2;}
            else if(k=="gyration") {o.gyration = it.num(i++); if(!(o.gyration > 0.0)) it.fail("gyration must be > 0");}
            else if(k=="spring") {o.spring_x = it.num(i++); if(is_number(it, i)) o.spring_z = it.num(i++);}
            else if(k=="pitch_damping") {o.pitch_damping = it.num(i++); if(o.pitch_damping < 0.0) it.fail("pitch_damping must be >= 0");}
            else if(k=="heave_damping") {o.heave_damping = it.num(i++); if(o.heave_damping < 0.0) it.fail("heave_damping must be >= 0");}
            else if(k=="cell") o.cell = it.num(i++);
            else if(k=="save") save = it.word(i++);
            else it.fail("unknown key '" + k + "'");
        }
        if(T.empty()) it.fail("'periods <T_min> <T_max> <n>' is required");
        if(beta.empty()) beta.push_back(0.0);
        if(sections.count(name)) it.fail("the name '" + name + "' is used twice");
        std::vector<section_waves_result> r;
        try
        {
            const section_waves s(o);
            if(std::fabs(s.mass() - s.displaced()) > 0.05*s.displaced())
                out << "CORAL: WARNING section_waves " << name << ": mass " << s.mass() << " kg/m, displaced water " << s.displaced() << " kg/m" << std::endl;
            if(!check_only)
            {
                for(double b : beta)
                    for(double t : T) r.push_back(s.solve(t, b));
                section_waves::write(in_folder(save, dir), s, name, r);
                out << "CORAL: section_waves " << name << ": " << r.size() << " waves, " << save << std::endl;
            }
        }
        catch(const std::exception &e) {it.fail(e.what());}
        sections[name] = r;
    }

    void plan_item(const input_item &it, const section_table &sections, double g, const std::string &dir, bool check_only, std::ostream &out)
    {
        const std::string name = it.word(1);
        const int ig = it.find("grid", 2);
        if(ig < 0) it.fail("'grid <x0> <x1> <y0> <y1> <dx>' is required");
        plan_sea s;
        bool sea = false, direction = false;
        double depth = 0.0, sponge = 0.0;
        std::string save = name + "_plan.dat", vtk;
        std::vector<plan_land> lands;
        std::vector<plan_wall> walls;
        std::vector<std::pair<std::string, plan_line>> areas;
        try
        {
            for(int i=2; i<(int)it.t.size(); )
            {
                const std::string k = it.word(i++);
                if(k=="grid") i += 5;
                else if(k=="sea") {s.Hs = it.num(i); s.Tp = it.num(i+1); i += 2; sea = true;}
                else if(k=="gamma") s.gamma = it.num(i++);
                else if(k=="direction") {s.direction = it.num(i++)*M_PI/180.0; direction = true;}
                else if(k=="spread") s.spread = it.num(i++);
                else if(k=="components") {s.nf = (int)it.num(i); s.nd = (int)it.num(i+1); i += 2;}
                else if(k=="depth") depth = it.num(i++);
                else if(k=="sponge") sponge = it.num(i++);
                else if(k=="save") save = it.word(i++);
                else if(k=="vtk") vtk = it.word(i++);
                else if(k=="land") {lands.push_back({plan_waves::read_line(in_folder(it.word(i), dir)), it.num(i+1)}); i += 2;}
                else if(k=="area") {areas.push_back({it.word(i), plan_waves::read_line(in_folder(it.word(i+1), dir))}); i += 2;}
                else if(k=="wall")
                {
                    plan_wall w;
                    w.p = plan_waves::read_line(in_folder(it.word(i), dir));
                    const std::string m = it.word(i+1);
                    i += 2;
                    if(m=="closed") {w.T = {1.0}; w.Kt = {0.0};}
                    else if(m=="open")
                    {
                        w.T = {1.0};
                        w.Kt = {it.num(i++)};
                        if(is_number(it, i)) w.Kr = {it.num(i++)};
                    }
                    else if(m=="table")
                    {
                        std::ifstream f(in_folder(it.word(i), dir));
                        if(!f) it.fail("cannot open " + it.word(i));
                        ++i;
                        std::string l;
                        while(std::getline(f, l))
                        {
                            std::istringstream q(l.substr(0, l.find('#')));
                            double a, b, c;
                            if(!(q >> a >> b)) continue;
                            w.T.push_back(a);
                            w.Kt.push_back(b);
                            if(q >> c) w.Kr.push_back(c);
                        }
                    }
                    else if(m=="section")
                    {
                        const auto q = sections.find(it.word(i));
                        const std::string h = it.word(i+1);
                        i += 2;
                        if(q == sections.end()) it.fail("wall: no section_waves line '" + it.t[i-2] + "' before this one");
                        if(h!="free" && h!="held") it.fail("wall: section <name> <free | held>");
                        for(const auto &r : q->second)
                        {
                            if(r.beta != q->second.front().beta) break;
                            w.T.push_back(r.T);
                            w.Kt.push_back(std::min(1.0, h=="free" ? r.Kt : r.Kt_held));
                        }
                        if(check_only) {w.T = {1.0}; w.Kt = {0.0};}
                    }
                    else it.fail("wall: closed, open <Kt> [<Kr>], table <file> or section <name> <free | held>");
                    walls.push_back(w);
                }
                else it.fail("unknown key '" + k + "'");
            }
            if(!sea || !direction) it.fail("'sea <Hs> <Tp>' and 'direction <deg>' are required");
            plan_waves p(it.num(ig+1), it.num(ig+2), it.num(ig+3), it.num(ig+4), it.num(ig+5), depth, g, sponge);
            for(const auto &l : lands) p.add_land(l);
            for(const auto &w : walls) p.add_wall(w);
            const auto f = plan_waves::frequencies(s, depth, g);
            for(const auto &w : walls)
                if(w.T.size() > 1 && (w.T.front() > f.back().T || w.T.back() < f.front().T))
                    out << "CORAL: WARNING plan_waves " << name << ": the transmission of a wall is known for " << w.T.front() << " - " << w.T.back()
                        << " s, the sea has " << f.back().T << " - " << f.front().T << " s; the end values are kept" << std::endl;
            if(check_only) return;
            const auto Hs = p.sea_state(s, &out);
            std::ofstream o(in_folder(save, dir));
            if(!o) it.fail("cannot write " + save);
            o << "# REEF3D::CORAL plan_waves " << name << ": sea Hs " << s.Hs << " m, Tp " << s.Tp << " s, " << f.size() << " frequencies, "
              << plan_waves::directions(s).size() << " directions, " << p.nx() << " x " << p.ny() << " cells\n# area  Hs [m]  over the sea's  cells\n";
            for(const auto &a : areas)
            {
                int n;
                const double h = p.mean(Hs, a.second, n);
                o << a.first << " " << h << " " << h/s.Hs << " " << n << "\n";
                out << "CORAL: plan_waves " << name << ": " << a.first << " Hs " << h << " m (" << h/s.Hs << " of the sea)" << std::endl;
            }
            if(!vtk.empty())
            {
                std::vector<double> q = Hs;
                for(double &v : q) v /= s.Hs;
                p.write_vtk(in_folder(vtk, dir), {"Hs", "Hs_over_sea"}, {Hs, q});
            }
        }
        catch(const std::exception &e)
        {
            const std::string m = e.what();
            if(m.rfind("CORAL input", 0) == 0) throw;
            it.fail(m);
        }
    }
}

const std::set<std::string>& plan_keywords()
{
    static const std::set<std::string> k = {"section_waves", "plan_waves"};
    return k;
}

void run_plan_item(const input_item &it, section_table &sections, double rho, double g, const std::string &dir, bool check_only, std::ostream &out)
{
    if(it.t[0]=="section_waves") section_item(it, sections, rho, g, dir, check_only, out);
    else plan_item(it, sections, g, dir, check_only, out);
}
}
