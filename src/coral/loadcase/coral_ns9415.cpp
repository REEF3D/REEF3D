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
// REEF3D::CORAL: load cases of a fish farm following NS 9415, see coral_ns9415.h.

#include"coral/loadcase/coral_ns9415.h"
#include"coral/aqua/coral_screen.h"
#include"coral/core/coral_version.h"
#include"coral/io/coral_input.h"
#include"coral/io/coral_input_farm.h"
#include"coral/io/coral_input_item.h"
#include"coral/post/coral_extremes.h"
#include"coral/post/coral_results.h"
#include<algorithm>
#include<cmath>
#include<fstream>
#include<iomanip>
#include<iostream>
#include<sstream>
#include<stdexcept>
#include<sys/stat.h>

namespace coral
{

using item = input_item;

ns9415::ns9415(const std::string &file)
{
    site_ = file;
    const size_t cut = file.find_last_of('/');
    const std::string dir = cut == std::string::npos ? "" : file.substr(0, cut + 1);
    std::vector<item> comps, fats;
    for(const auto &l : coral_case::split_file(file))
    {
        item it;
        it.line = l.first;
        it.t = l.second;
        const std::string &k = it.t[0];
        auto pair = [&](const char *key, double *v)
        {
            const int i = it.find(key);
            if(i < 0) it.fail(std::string("'") + key + " <50 years> <10 years>' is required");
            v[0] = it.num(i+1);
            v[1] = it.num(i+2);
        };
        if(k == "base") base_ = it.word(1)[0] == '/' ? it.word(1) : dir + it.word(1);
        else if(k == "sector")
        {
            sector_t s;
            s.dir = it.num(1);
            s.cdir = it.get("current_direction", s.dir);
            pair("Hs", s.Hs);
            pair("Tp", s.Tp);
            pair("Vc", s.Vc);
            s.Vw[0] = s.Vw[1] = 0.0;
            if(it.has("Vw")) pair("Vw", s.Vw);
            sector_.push_back(s);
        }
        else if(k == "waves")
        {
            irregular_ = it.word(1) == "irregular";
            if(!irregular_ && it.word(1) != "regular") it.fail("regular or irregular");
            hfac_ = it.get("factor", hfac_);
            periods_ = it.get("periods", periods_);
            gamma_ = it.get("gamma", gamma_);
            if(irregular_) {duration_ = it.need("duration"); seeds_ = (int)it.need("seeds");}
        }
        else if(k == "wind") {wind_z_ = it.get("z_ref", wind_z_); wind_a_ = it.get("shear", wind_a_);}
        else if(k == "time") {dt_ = it.need("dt"); ramp_ = it.get("ramp", ramp_);}
        else if(k == "fouling") foul_ = it.num(1);
        else if(k == "accident") accident_.insert(accident_.end(), it.t.begin() + 1, it.t.end());
        else if(k == "component") comps.push_back(it);
        else if(k == "fatigue") fats.push_back(it);
        else if(k == "state") state_.push_back({it.num(1), it.num(2), it.need("Hs"), it.need("Tp"), it.need("Vc")});
        else if(k == "life") {life_ = it.num(1); dff_ = it.get("factor", dff_);}
        else if(k == "factors")
            for(size_t i=1; i+1<it.t.size(); i+=2)
            {
                if(it.t[i] == "load") gf_ = it.num((int)i+1);
                else if(it.t[i] == "accident") als_ = it.num((int)i+1);
                else gm_[it.t[i]] = it.num((int)i+1);
            }
        else it.fail("unknown keyword '" + k + "' of a site file");
    }
    for(const item &it : comps)
    {
        component_t c;
        c.name = it.word(1);
        c.channel = it.word(2);
        const int i = it.find("capacity");
        if(i < 0) it.fail("'capacity <N>' is required");
        c.capacity = it.num(i+1);
        if(it.has("material")) c.gm = it.need("material");
        else
        {
            const auto q = gm_.find(it.word(i+2));
            if(q == gm_.end()) it.fail("no material factor for '" + it.word(i+2) + "' (factors, or 'material <gamma_m>')");
            c.gm = q->second;
        }
        comp_.push_back(c);
    }
    for(const item &it : fats)
    {
        component_t *c = nullptr;
        for(component_t &q : comp_) if(q.name == it.word(1)) c = &q;
        if(!c) it.fail("unknown component '" + it.word(1) + "'");
        const int i = it.find("curve");
        if(i < 0) it.fail("'curve' is required");
        c->fatigue = true;
        if(it.word(i+1) == "a") {c->sn.a = it.need("a"); c->sn.m = it.need("m"); c->sn.ref = it.get("ref", 1.0);}
        else c->sn = sn_curve::named(it.word(i+1), it.num(i+2));
    }
    if(base_.empty()) throw std::runtime_error("NS 9415: 'base <coral.txt>' is required in " + file);
    if(sector_.empty()) throw std::runtime_error("NS 9415: at least one 'sector' is required in " + file);
}

std::vector<ns9415::load_case> ns9415::cases() const
{
    std::vector<load_case> v;
    auto add = [&](const std::string &type, const std::string &name, load_case c)
    {
        c.type = type;
        for(int s=1; s<=(irregular_ ? seeds_ : 1); ++s)
        {
            c.seed = s;
            c.name = name + (irregular_ && seeds_ > 1 ? "_s" + std::to_string(s) : "");
            v.push_back(c);
        }
    };
    std::vector<load_case> uls;
    for(size_t i=0; i<sector_.size(); ++i)
        for(int k=0; k<2; ++k)
        {
            const sector_t &s = sector_[i];
            load_case c;
            c.dir = s.dir;
            c.cdir = s.cdir;
            c.Hs = s.Hs[k];
            c.Tp = s.Tp[k];
            c.Vc = s.Vc[1-k];
            c.Vw = s.Vw[k];
            char b[64];
            std::snprintf(b, sizeof(b), "%d_%03d", k+1, (int)std::lround(std::fmod(s.dir + 360.0, 360.0)));
            c.name = b;
            uls.push_back(c);
        }
    for(const load_case &c : uls) add("ULS", "ULS" + c.name, c);
    for(const std::string &a : accident_)
        for(load_case c : uls)
        {
            c.fails = a;
            add("ALS", "ALS" + c.name + "_" + a, c);
        }
    for(size_t i=0; i<state_.size(); ++i)
    {
        load_case c;
        c.dir = c.cdir = state_[i].dir;
        c.Hs = state_[i].Hs;
        c.Tp = state_[i].Tp;
        c.Vc = state_[i].Vc;
        c.share = state_[i].share;
        char b[64];
        std::snprintf(b, sizeof(b), "FLS_%03d", (int)i+1);
        add("FLS", b, c);
    }
    return v;
}

double ns9415::t_end(const load_case &c) const
{
    // an accident: the farm swings to its new position after the ramp, once more the time of the ramp
    const double T = irregular_ ? duration_ : periods_*c.Tp;
    return ramp_*(c.type == "ALS" ? 2.0 : 1.0) + T;
}

std::string ns9415::input(const load_case &c) const
{
    std::ostringstream s;
    s<<std::setprecision(10)<<"# "<<c.name<<": "<<c.type<<", waves Hs "<<c.Hs<<" m Tp "<<c.Tp<<" s to "<<c.dir<<" deg, current "<<c.Vc<<" m/s to "<<c.cdir
     <<" deg"<<(c.Vw > 0.0 ? ", wind " + std::to_string(c.Vw) + " m/s with the waves" : "")<<(c.fails.empty() ? "" : ", " + c.fails + " fails")<<"\n";
    bool failed = c.fails.empty(), stat = false;
    // the wind first: the collars then get the parts above the water
    input_lines lines;
    for(auto &l : coral_case::split_file(base_)) if(l.second[0] != "wind") lines.push_back(l);
    if(c.Vw > 0.0)
        lines.push_back({0, {"wind", "steady", "U", std::to_string(c.Vw), "z_ref", std::to_string(wind_z_), "shear", std::to_string(wind_a_), "direction",
                             std::to_string(c.dir)}});
    for(const auto &l : expand_farm(lines))
    {
        std::vector<std::string> t = l.second;
        if(t[0] == "current" || t[0] == "waves" || t[0] == "time") {if(t[0] == "waves" && t.size() > 1 && t[1] == "depth") for(size_t i=0; i<t.size(); ++i) s<<t[i]<<(i+1 < t.size() ? " " : "\n"); continue;}
        stat = stat || t[0] == "static";
        if(t[0] == "net_type" && foul_ != 1.0)
        {
            item it;
            it.line = l.first;
            it.t = t;
            const double Sn = it.has("Sn") ? it.need("Sn") : square_mesh_solidity(it.need("d"), it.need("l"));
            const int i = it.find("Sn");
            const std::string v = std::to_string(std::min(0.95, Sn*foul_));
            if(i >= 0) t[i+1] = v;
            else {t.push_back("Sn"); t.push_back(v);}
        }
        if((t[0] == "mooring" || t[0] == "rope") && t.size() > 1 && t[1] == c.fails)
        {
            t.push_back("break_time");
            t.push_back(std::to_string(ramp_));
            failed = true;
        }
        for(size_t i=0; i<t.size(); ++i) s<<t[i]<<(i+1 < t.size() ? " " : "\n");
    }
    if(!failed) throw std::runtime_error("NS 9415: accident: no mooring line or rope '" + c.fails + "' (CORAL <base> expand prints the names)");
    const double a = c.cdir*M_PI/180.0;
    s<<"current "<<c.Vc*std::cos(a)<<" "<<c.Vc*std::sin(a)<<" 0 ramp "<<0.5*ramp_<<"\n";
    if(c.Hs > 0.0)
    {
        if(irregular_) s<<"waves jonswap Hs "<<c.Hs<<" Tp "<<c.Tp<<" gamma "<<gamma_<<" seed "<<c.seed<<" direction "<<c.dir<<"\n";
        else s<<"waves regular H "<<hfac_*c.Hs<<" T "<<c.Tp<<" direction "<<c.dir<<"\n";
        s<<"waves ramp "<<ramp_<<"\n";
    }
    s<<"time dt "<<dt_<<" end "<<t_end(c)<<"\n";
    return s.str();
}

void ns9415::generate(const std::string &folder, std::ostream &log) const
{
    mkdir(folder.c_str(), 0777);
    std::ofstream list(folder + "/cases.txt"), run(folder + "/run.sh");
    list<<"# name type waves_to[deg] current_to[deg] Hs[m] Tp[s] Vc[m/s] fails share Vw[m/s]\n";
    run<<"#!/bin/sh\n# all cases, JOBS at a time (default 4): ./run.sh [CORAL executable]\ncd \"$(dirname \"$0\")\"\nC=$(command -v \"${1:-CORAL}\")\n"
       <<"case $C in /*) ;; *) C=$PWD/$C ;; esac\ngrep -v '^#' cases.txt | cut -d' ' -f1 | xargs -P \"${JOBS:-4}\" -I{} sh -c 'cd {} && \"'\"$C\"'\" coral.txt > log.txt 2>&1 && echo {} done || echo {} FAILED'\n";
    const auto v = cases();
    for(const load_case &c : v)
    {
        mkdir((folder + "/" + c.name).c_str(), 0777);
        std::ofstream(folder + "/" + c.name + "/coral.txt")<<input(c);
        list<<c.name<<" "<<c.type<<" "<<c.dir<<" "<<c.cdir<<" "<<c.Hs<<" "<<c.Tp<<" "<<c.Vc<<" "<<(c.fails.empty() ? "-" : c.fails)<<" "<<c.share<<" "<<c.Vw<<"\n";
    }
    run.close();
    chmod((folder + "/run.sh").c_str(), 0755);
    log<<"NS 9415: "<<v.size()<<" cases in "<<folder<<" (cases.txt), run.sh runs them"<<std::endl;
}

void ns9415::check(const std::string &folder, std::vector<row> &rows, std::vector<life> &lives, std::ostream &log, std::vector<row> *all) const
{
    rows.clear();
    lives.clear();
    std::map<std::pair<int,std::string>, row> worst;
    std::vector<double> damage(comp_.size(), 0.0);
    double share = 0.0;
    const auto v = cases();
    for(size_t i=0; i<v.size(); )
    {
        // the seeds of one case
        const int ns = irregular_ ? seeds_ : 1;
        std::vector<std::vector<double>> mx(comp_.size());
        for(int s=0; s<ns; ++s)
        {
            const load_case &c = v[i+s];
            const result_series r = result_series::read(folder + "/" + c.name + "/coral_results.dat");
            const double t0 = t_end(c) - (irregular_ ? duration_ : periods_*c.Tp), t1 = r.col[0].empty() ? 0.0 : r.col[0].back();
            const size_t nt = r.col[0].size();
            const double each = nt > 1 ? r.col[0][nt-1] - r.col[0][nt-2] : 0.0;           // the interval of the output
            if(t1 < t_end(c) - 1.5*std::max(dt_, each)) throw std::runtime_error("NS 9415: " + c.name + " ended at t = " + std::to_string(t1) + " s");
            for(size_t k=0; k<comp_.size(); ++k)
            {
                const auto cols = r.match(comp_[k].channel);
                if(cols.empty()) throw std::runtime_error("NS 9415: no channel " + comp_[k].channel + " in the results of " + c.name);
                double m = 0.0, D = 0.0;
                for(int q : cols)
                {
                    const auto x = r.from(q, t0);
                    m = std::max(m, *std::max_element(x.begin(), x.end()));
                    if(c.type == "FLS" && comp_[k].fatigue)
                        D = std::max(D, fatigue_damage(rainflow(x), comp_[k].sn)/(t1 - t0));
                }
                mx[k].push_back(m);
                damage[k] += c.share*D/ns;
            }
        }
        const load_case &c = v[i];
        if(c.type == "FLS") share += c.share;
        else
            for(size_t k=0; k<comp_.size(); ++k)
            {
                double F = 0.0;
                for(double m : mx[k]) F += m/ns;
                const std::string name = irregular_ && ns > 1 ? c.name.substr(0, c.name.rfind("_s")) : c.name;
                if(ns >= 5)
                {
                    const gumbel g = gumbel::fit(mx[k]);
                    log<<"  "<<name<<" "<<comp_[k].name<<": mean of the maxima "<<F<<" N, Gumbel 90 % "<<g.quantile(0.9)<<" N"<<std::endl;
                }
                row q;
                q.component = comp_[k].name;
                q.type = c.type;
                q.worst = name;
                auto ends = [&](const std::string &e) {const std::string &n = comp_[k].channel; return n.size() >= e.size() && n.compare(n.size() - e.size(), e.size(), e) == 0;};
                if(ends("_stress")) {q.unit = "MPa"; q.scale = 1.0e-6;}
                if(ends("_buckling")) {q.unit = "-"; q.scale = 1.0;}
                q.F = F;
                q.capacity = comp_[k].capacity;
                q.gf = c.type == "ALS" ? 1.0 : gf_;
                q.gm = c.type == "ALS" ? std::max(1.0, comp_[k].gm/als_) : comp_[k].gm;
                if(all) all->push_back(q);
                row &w = worst[{(int)k, c.type}];
                if(w.component.empty() || F > w.F) w = q;
            }
        i += ns;
    }
    for(const auto &w : worst) rows.push_back(w.second);
    for(size_t k=0; k<comp_.size(); ++k)
        if(comp_[k].fatigue && share > 0.0)
        {
            const double year = 365.25*86400.0;
            lives.push_back({comp_[k].name, damage[k] > 0.0 ? 1.0/(damage[k]*year) : 1.0e30, life_*dff_});
        }
    if(!state_.empty() && std::fabs(share - 1.0) > 0.01)
        log<<"NS 9415: the shares of the states add up to "<<share<<", the rest of the time counts as calm"<<std::endl;
}

std::string ns9415::report(const std::vector<row> &rows, const std::vector<row> &all, const std::vector<life> &lives) const
{
    std::ostringstream s;
    s<<std::fixed<<std::setprecision(2);
    auto cut = [](const std::string &f) {const size_t k = f.find_last_of('/'); return k == std::string::npos ? f : f.substr(k + 1);};
    s<<"# Load cases after NS 9415\n\nSite `"<<cut(site_)<<"`, farm `"<<cut(base_)<<"`, "<<banner()<<".\n\n"
     <<"The factors below are those of the site file or CORAL's defaults, which come from a published summary of the standard. They are to be\n"
     <<"checked against NS 9415:2021 before these results are used for a certificate.\n\n"
     <<"## Site\n\n| to [deg] | Hs 50 / 10 years [m] | Tp [s] | current 50 / 10 [m/s] | to [deg] | wind 50 / 10 [m/s] |\n|---|---|---|---|---|---|\n";
    bool wind = false;
    for(const sector_t &q : sector_)
    {
        wind = wind || q.Vw[0] > 0.0;
        s<<"| "<<q.dir<<" | "<<q.Hs[0]<<" / "<<q.Hs[1]<<" | "<<q.Tp[0]<<" / "<<q.Tp[1]<<" | "<<q.Vc[0]<<" / "<<q.Vc[1]<<" | "<<q.cdir<<" | "
         <<(q.Vw[0] > 0.0 ? std::to_string(q.Vw[0]).substr(0, 5) + " / " + std::to_string(q.Vw[1]).substr(0, 5) : "none")<<" |\n";
    }
    s<<"\nCases: waves"<<(wind ? " and wind" : "")<<" of 50 years with the current of 10, and the current of 50 years with the waves"<<(wind ? " and wind" : "")
     <<" of 10, for every sector.\n";
    if(irregular_) s<<"Irregular waves (JONSWAP, gamma "<<gamma_<<"), "<<seeds_<<" x "<<duration_<<" s after a ramp of "<<ramp_<<" s; the mean of the maxima of the seeds counts.\n";
    else s<<"Regular waves with H = "<<hfac_<<" Hs, "<<periods_<<" periods after a ramp of "<<ramp_<<" s; the maximum after the ramp counts.\n";
    s<<"Marine growth: the solidity of the nets times "<<foul_<<".\n";
    if(!accident_.empty())
    {
        s<<"Accident: every case once more with the failure of";
        for(const std::string &a : accident_) s<<" "<<a;
        s<<".\n";
    }
    s<<"\n## Governing cases\n\nUtilisation = F gamma_f gamma_m / capacity.\n\n"
     <<"| component | state | governing case | F | gamma_f | gamma_m | capacity | utilisation |\n|---|---|---|---|---|---|---|---|\n";
    for(const row &r : rows)
        s<<"| "<<r.component<<" | "<<r.type<<" | "<<r.worst<<" | "<<r.F*r.scale<<" "<<r.unit<<" | "<<r.gf<<" | "<<r.gm<<" | "<<r.capacity*r.scale<<" "<<r.unit
         <<" | "<<(r.utilisation() > 1.0 ? "**" : "")<<r.utilisation()<<(r.utilisation() > 1.0 ? " exceeded**" : "")<<" |\n";
    if(!lives.empty())
    {
        s<<"\n## Fatigue\n\nRainflow counting, Miner's sum over "<<state_.size()<<" sea states.\n\n| component | life [years] | required |\n|---|---|---|\n";
        for(const life &l : lives)
        {
            s<<"| "<<l.component<<" | ";
            if(l.years > 1.0e6) s<<"> 1e6"; else s<<l.years;
            s<<" | "<<l.required<<(l.years < l.required ? " **too short**" : "")<<" |\n";
        }
    }
    s<<"\n## All cases\n\nUtilisation per component.\n\n| case |";
    std::vector<std::string> names;
    for(const component_t &c : comp_) {s<<" "<<c.name<<" |"; names.push_back(c.name);}
    s<<"\n|---|";
    for(size_t i=0; i<names.size(); ++i) s<<"---|";
    s<<"\n";
    for(size_t i=0; i<all.size(); i+=names.size())
    {
        s<<"| "<<all[i].worst<<" |";
        for(size_t k=0; k<names.size() && i+k<all.size(); ++k) s<<" "<<all[i+k].utilisation()<<" |";
        s<<"\n";
    }
    return s.str();
}

void ns9415::evaluate(const std::string &folder, std::ostream &log) const
{
    std::vector<row> rows, all;
    std::vector<life> lives;
    check(folder, rows, lives, log, &all);
    std::ofstream(folder + "/ns9415_report.md")<<report(rows, all, lives);
    std::ostringstream s;
    s<<std::left<<"NS 9415 load cases: "<<cases().size()<<" runs\n\n"<<std::setw(22)<<"component"<<std::setw(6)<<"state"<<std::setw(26)<<"governing case"<<std::right
     <<std::setw(12)<<"F"<<std::setw(8)<<"g_f"<<std::setw(8)<<"g_m"<<std::setw(14)<<"capacity"<<std::setw(6)<<""<<std::setw(13)<<"utilisation"<<"\n";
    for(const row &r : rows)
        s<<std::left<<std::setw(22)<<r.component<<std::setw(6)<<r.type<<std::setw(26)<<r.worst<<std::right<<std::fixed<<std::setprecision(3)<<std::setw(12)<<r.F*r.scale
         <<std::setprecision(2)<<std::setw(8)<<r.gf<<std::setw(8)<<r.gm<<std::setw(14)<<r.capacity*r.scale<<" "<<std::left<<std::setw(5)<<r.unit<<std::right<<std::setw(13)<<r.utilisation()
         <<(r.utilisation() > 1.0 ? "  exceeded" : "")<<"\n";
    if(!lives.empty())
    {
        s<<"\n"<<std::left<<std::setw(22)<<"component"<<std::right<<std::setw(22)<<"fatigue life [years]"<<std::setw(12)<<"required"<<"\n";
        for(const life &l : lives)
        {
            s<<std::left<<std::setw(22)<<l.component<<std::right<<std::setw(22);
            if(l.years > 1.0e6) s<<"> 1e6"; else s<<std::fixed<<std::setprecision(1)<<l.years;
            s<<std::setw(12)<<std::fixed<<std::setprecision(1)<<l.required<<(l.years < l.required ? "  too short" : "")<<"\n";
        }
    }
    s<<"\nThe load and material factors are those of the site file or the defaults of CORAL (coral/loadcase/coral_ns9415.h): check\n"
     <<"them against NS 9415:2021.\n";
    std::ofstream(folder + "/ns9415_results.txt")<<s.str();
    log<<s.str();
}

}
