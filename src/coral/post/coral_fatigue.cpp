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
// REEF3D::CORAL: cycle counting and fatigue, see coral_fatigue.h.

#include"coral/post/coral_fatigue.h"
#include<algorithm>
#include<cmath>
#include<fstream>
#include<limits>
#include<set>
#include<sstream>
#include<stdexcept>

namespace coral
{

std::vector<load_cycle> rainflow(const std::vector<double> &x)
{
    std::vector<load_cycle> c;
    cycle_counter n;
    auto put = [&](double range, double mean, double count) {c.push_back({range, mean, count});};
    for(double v : x) n.push(v, put);
    n.rest(put);
    return c;
}

double fatigue_damage(const std::vector<load_cycle> &c, const sn_curve &s)
{
    double D = 0.0;
    for(const load_cycle &q : c) D += q.count/s.cycles(q.range);
    return D;
}

double equivalent_range(const std::vector<load_cycle> &c, double m, double n_eq)
{
    double s = 0.0;
    for(const load_cycle &q : c) s += q.count*std::pow(q.range, m);
    return n_eq > 0.0 ? std::pow(s/n_eq, 1.0/m) : 0.0;
}

std::vector<cable_life> sum_cable_damage(const std::vector<std::pair<std::string, double>> &tables)
{
    struct row {std::string line, comp; int node; double s; std::vector<std::vector<double>> D; std::vector<double> theta;};       // per table: D per point, theta of the worst
    std::vector<row> R;
    std::set<std::string> wires;          // components of single armour wires: the points are wires, not places
    for(size_t q=0; q<tables.size(); ++q)
    {
        std::ifstream f(tables[q].first);
        if(!f) throw std::runtime_error("cannot read " + tables[q].first);
        std::string l;
        size_t i = 0;
        while(std::getline(f, l))
        {
            if(l.rfind("# wires ", 0) == 0) wires.insert(l.substr(8, l.find(':') - 8));
            if(l.empty() || l[0]=='#') continue;
            std::istringstream s(l);
            row r;
            std::string w;
            int n = 0;
            s>>r.line>>r.comp>>r.node>>r.s;
            double th = 0.0;
            for(int k=0; k<8; ++k) s>>w;            // T, curvature, stress
            s>>th>>w;                               // theta, life ("inf")
            s>>n;
            std::vector<double> D(n);
            for(double &x : D) s>>x;
            if(!s || n < 1) throw std::runtime_error(tables[q].first + ": not a table of cable_fatigue");
            if(q==0) {r.D.resize(tables.size()); r.theta.resize(tables.size()); R.push_back(r);}
            if(i >= R.size() || R[i].line != r.line || R[i].comp != r.comp || R[i].node != r.node || (q > 0 && R[i].D[0].size() != D.size()))
                throw std::runtime_error(tables[q].first + ": other lines, components or nodes than " + tables[0].first);
            for(double &x : D) x *= tables[q].second;
            R[i].theta[q] = th;
            R[i++].D[q] = D;
        }
        if(i != R.size()) throw std::runtime_error(tables[q].first + ": other lines, components or nodes than " + tables[0].first);
    }
    std::vector<cable_life> v;
    std::vector<double> best;
    for(const row &r : R)
    {
        size_t k = 0;
        while(k < v.size() && (v[k].line != r.line || v[k].component != r.comp)) ++k;
        if(k == v.size())
        {
            v.push_back({r.line, r.comp, std::numeric_limits<double>::infinity(), r.s, 0.0, std::vector<double>(tables.size(), 0.0)});
            best.push_back(0.0);
        }
        for(size_t j=0; j<r.D[0].size(); ++j)
        {
            double D = 0.0;
            for(const auto &d : r.D) D += d[j];
            if(!(D > best[k])) continue;
            best[k] = D;
            v[k].life = 1.0/D;
            v[k].s = r.s;
            v[k].theta = 360.0*(double)j/(double)r.D[0].size();
            for(size_t q=0; q<tables.size(); ++q) v[k].share[q] = r.D[q][j]/D;
            if(wires.count(r.comp))             // where it lies in the table with the largest share
                v[k].theta = r.theta[std::max_element(v[k].share.begin(), v[k].share.end()) - v[k].share.begin()];
        }
    }
    return v;
}

}
