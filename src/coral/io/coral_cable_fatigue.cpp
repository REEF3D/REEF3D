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
// REEF3D::CORAL: fatigue of cables from tension and curvature, see coral_cable_fatigue.h.

#include"coral/io/coral_cable_fatigue.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_state.h"
#include"coral/core/coral_version.h"
#include"coral/io/coral_output.h"
#include"coral/mooring/coral_mooring.h"
#include<cstdio>
#include<fstream>
#include<limits>
#include<ostream>
#include<stdexcept>

namespace coral
{

namespace
{
    constexpr double year = 365.25*86400.0;

    // the name of the line that a section belongs to
    std::string cable_name(const std::string &n)
    {
        const size_t p = n.rfind('.');
        if(p == std::string::npos || p + 1 == n.size() || n.find_first_not_of("0123456789", p + 1) != std::string::npos)
            return n;
        return n.substr(0, p);
    }
    std::string number(double x)
    {
        char b[40];
        std::snprintf(b, sizeof(b), "%g", x);
        return b;
    }
    bool matches(const std::string &pattern, const std::string &name)
    {
        return pattern.find_first_of("*?") == std::string::npos ? pattern == name : column_selected(name, {pattern});
    }
}

void cable_fatigue::open(const std::string &file, const model &m, const std::vector<cable_component> &comp, double from, double every, double shift)
{
    file_ = file;
    comp_ = comp;
    from_ = from;
    every_ = every;
    shift_ = shift;
    next_write_ = from + every;
    cable_.clear();
    node_.clear();
    track_.clear();
    n_ = 0;
    std::vector<char> used(comp_.size(), 0);
    for(const auto &l : m.load_list)
    {
        const mooring_system *sys = dynamic_cast<const mooring_system*>(l.get());
        if(!sys)
            continue;
        for(int k=0; k<sys->nlines(); ++k)
        {
            const std::string &full = sys->line_name(k), base = cable_name(full);
            std::vector<int> c;
            for(int q=0; q<(int)comp_.size(); ++q)
                if(matches(comp_[q].lines, base) || matches(comp_[q].lines, full))
                {
                    c.push_back(q);
                    used[q] = 1;
                }
            if(c.empty())
                continue;
            // a new cable, or the next section of the last one
            const bool go_on = !cable_.empty() && base != full && cable_.back() == base && node_.back().sys == sys;
            if(!go_on)
                cable_.push_back(base);
            const double s0 = go_on ? node_.back().s : 0.0;
            const int k0 = go_on ? node_.back().k + 1 : 0;
            const int N = sys->line_nseg(k);
            for(int i=0; i<=N; ++i)
            {
                node_t a;
                a.sys = sys; a.line = k; a.i = i;
                a.cable = (int)cable_.size() - 1;
                a.k = k0 + i;
                a.s = s0 + sys->line_length(k)*i/N;
                a.u = Vec3::Zero();
                node_.push_back(a);
                for(int q : c)
                    track_.push_back({(int)node_.size() - 1, q, std::vector<point>(comp_[q].n)});
            }
        }
    }
    for(size_t q=0; q<comp_.size(); ++q)
        if(!used[q])
            throw std::runtime_error("cable_fatigue: no dynamic line '" + comp_[q].lines + "'");
}

void cable_fatigue::sample(const model&, double t)
{
    if(t - shift_ < from_ - 1.0e-9*std::max(1.0, std::fabs(from_)) || (n_ > 0 && t <= t1_))
        return;
    if(n_ == 0)
    {
        t0_ = t;
        // the direction across the vertical plane of each cable: normal to its chord
        for(size_t a=0; a<node_.size(); )
        {
            size_t b = a;
            while(b < node_.size() && node_[b].cable == node_[a].cable) ++b;
            const Vec3 pa = node_[a].sys->line_nodes(node_[a].line).front(), pb = node_[b-1].sys->line_nodes(node_[b-1].line).back();
            Vec3 h(pb(0) - pa(0), pb(1) - pa(1), 0.0);
            h = h.norm() > 1.0e-3*(pb - pa).norm() ? Vec3(h.normalized()) : Vec3::UnitX();
            for(; a<b; ++a)
                node_[a].u = Vec3::UnitZ().cross(h);
        }
    }
    t1_ = t;
    ++n_;
    std::vector<double> c, sig;
    std::vector<Vec3> dir, tan, mf;
    std::vector<double> cs, sn;
    int line = -1;
    const mooring_system *sys = nullptr;
    size_t tr = 0;
    for(size_t a=0; a<node_.size(); ++a)
    {
        node_t &q = node_[a];
        if(q.sys != sys || q.line != line)
        {
            sys = q.sys;
            line = q.line;
            c = sys->line_curvature(line, &dir, &tan);
            mf = sys->line_friction_moment(line);
        }
        const int N = sys->line_nseg(line);
        const double T = 0.5*(sys->line_tension(line, std::max(q.i - 1, 0)) + sys->line_tension(line, std::min(q.i, N - 1)));
        const Vec3 &tg = tan[q.i];
        // a line that has turned into the direction across its plane takes the axis least along it instead
        Vec3 u = q.u - tg*q.u.dot(tg);
        if(n_ == 1 && u.norm() < 0.3)
        {
            int j = 0;
            tg.cwiseAbs().minCoeff(&j);
            q.u = Vec3::Unit(j);
            u = q.u - tg*q.u.dot(tg);
        }
        u.normalize();
        const Vec3 w = tg.cross(u);
        const double cu = c[q.i]*dir[q.i].dot(u), cw = c[q.i]*dir[q.i].dot(w);
        const double mu = mf[q.i].dot(u), mw = mf[q.i].dot(w);
        q.T_mean += (T - q.T_mean)/(double)n_;
        q.c_mean += (c[q.i] - q.c_mean)/(double)n_;
        q.T_max = n_ == 1 ? T : std::max(q.T_max, T);
        q.c_max = std::max(q.c_max, c[q.i]);
        for(; tr<track_.size() && track_[tr].node == (int)a; ++tr)
        {
            const cable_component &k = comp_[track_[tr].comp];
            std::vector<point> &P = track_[tr].p;
            for(int j=0; j<k.n; ++j)
            {
                const double th = 2.0*M_PI*j/k.n;
                const double s = k.kT*T - (k.kC*cu + k.kM*mu)*std::cos(th) - (k.kC*cw + k.kM*mw)*std::sin(th);
                point &p = P[j];
                p.c.push(s, [&](double range, double, double count) {p.D += count/k.sn.cycles(range);});
                const double d = s - p.mean;
                p.mean += d/(double)n_;
                p.m2 += d*(s - p.mean);
                p.mn = n_ == 1 ? s : std::min(p.mn, s);
                p.mx = n_ == 1 ? s : std::max(p.mx, s);
            }
        }
    }
}

std::vector<cable_fatigue::result> cable_fatigue::results() const
{
    std::vector<result> v;
    const double Tn = time();
    for(const track &tk : track_)
    {
        const node_t &q = node_[tk.node];
        const cable_component &k = comp_[tk.comp];
        result r;
        r.line = cable_[q.cable];
        r.component = k.name;
        r.node = q.k;
        r.s = q.s;
        r.T_mean = q.T_mean; r.T_max = q.T_max; r.c_mean = q.c_mean; r.c_max = q.c_max;
        int jm = 0;
        std::vector<double> D(k.n);
        for(int j=0; j<k.n; ++j)
        {
            D[j] = tk.p[j].D;
            tk.p[j].c.rest([&](double range, double, double count) {D[j] += count/k.sn.cycles(range);});
            if(D[j] > D[jm]) jm = j;
            r.rate.push_back(Tn > 0.0 ? D[j]*year/Tn : 0.0);
        }
        const point &p = tk.p[jm];
        r.theta = 360.0*jm/k.n;
        r.damage = D[jm];
        r.life = D[jm] > 0.0 ? Tn/(D[jm]*year) : std::numeric_limits<double>::infinity();
        r.sig_mean = p.mean; r.sig_std = n_ > 0 ? std::sqrt(p.m2/(double)n_) : 0.0;
        r.sig_min = p.mn; r.sig_max = p.mx;
        v.push_back(r);
    }
    return v;
}

void cable_fatigue::written(double t)
{
    while(next_write_ <= t - shift_)
        next_write_ += every_;
}

void cable_fatigue::write() const
{
    const std::string tmp = file_ + ".tmp";
    {
        std::ofstream o(tmp);
        o<<"# "<<banner()<<"\n# fatigue of cables from tension and curvature, "<<time()<<" s counted from t = "<<t0_ - shift_<<" s, "<<n_<<" samples\n";
        for(const auto &k : comp_)
            o<<"# "<<k.lines<<" "<<k.name<<": kT "<<k.kT<<" Pa/N, kC "<<k.kC<<" Pa m, "<<(k.kM > 0.0 ? "kM " + number(k.kM) + " Pa/(N m), " : std::string())<<"log_a "<<std::log10(k.sn.a)<<" m "<<k.sn.m
             <<(k.sn.m2 > 0.0 ? " m2 " + std::to_string(k.sn.m2) + " N_knee " + std::to_string(k.sn.N_knee) : std::string())<<"\n";
        o<<"# line component node s[m] T_mean[N] T_max[N] curv_mean[1/m] curv_max[1/m] sig_mean[MPa] sig_std[MPa] sig_min[MPa] sig_max[MPa]"
           " theta[deg] life[years] n damage_per_year(theta_j = 360 j/n, j = 0 .. n-1)\n";
        char b[400];
        for(const result &r : results())
        {
            std::snprintf(b, sizeof(b), "%s %s %d %.4f %.6g %.6g %.6g %.6g %.6g %.6g %.6g %.6g %.5g %.6g %d", r.line.c_str(), r.component.c_str(), r.node, r.s,
                          r.T_mean, r.T_max, r.c_mean, r.c_max, r.sig_mean*1.0e-6, r.sig_std*1.0e-6, r.sig_min*1.0e-6, r.sig_max*1.0e-6, r.theta, r.life,
                          (int)r.rate.size());
            o<<b;
            for(double x : r.rate) {std::snprintf(b, sizeof(b), " %.5g", x); o<<b;}
            o<<"\n";
        }
    }
    std::rename(tmp.c_str(), file_.c_str());
}

void cable_fatigue::summary(std::ostream &o) const
{
    const auto v = results();
    std::vector<const result*> best;
    for(const result &r : v)
    {
        const result **b = nullptr;
        for(auto &q : best)
            if(q->line == r.line && q->component == r.component) b = &q;
        if(!b) best.push_back(&r);
        else if(r.damage > (*b)->damage) *b = &r;
    }
    char b[300];
    for(const result *r : best)
    {
        std::snprintf(b, sizeof(b), "cable fatigue: %s %s: shortest life %.3g years at s = %.1f m, %.0f deg around it (stress std %.3g MPa)\n",
                      r->line.c_str(), r->component.c_str(), r->life, r->s, r->theta, r->sig_std*1.0e-6);
        o<<b;
    }
}

void cable_fatigue::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.i(n_); o.d(t0_); o.d(t1_); o.d(next_write_);
    o.i((long)node_.size());
    o.i((long)track_.size());
    for(const node_t &q : node_)
        for(double x : {q.u(0), q.u(1), q.u(2), q.T_mean, q.T_max, q.c_mean, q.c_max}) o.d(x);
    for(const track &k : track_)
        for(const point &p : k.p)
        {
            o.vd(p.c.state());
            for(double x : {p.D, p.mean, p.m2, p.mn, p.mx}) o.d(x);
        }
}

bool cable_fatigue::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    size_t nn = 0, nt = 0;
    in.i(n_); in.d(t0_); in.d(t1_); in.d(next_write_); in.i(nn); in.i(nt);
    if(!in.ok || nn != node_.size() || nt != track_.size())
        return false;
    for(node_t &q : node_)
        for(double *x : {&q.u(0), &q.u(1), &q.u(2), &q.T_mean, &q.T_max, &q.c_mean, &q.c_max}) in.d(*x);
    for(track &tk : track_)
        for(point &p : tk.p)
        {
            size_t n = 0;
            in.i(n);
            if(!in.has(n)) return false;
            std::vector<double> s(n);
            for(double &x : s) in.d(x);
            p.c.set_state(s);
            for(double *x : {&p.D, &p.mean, &p.m2, &p.mn, &p.mx}) in.d(*x);
        }
    k = in.k;
    return in.ok;
}

}
