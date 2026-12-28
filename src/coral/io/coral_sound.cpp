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

#include"coral/io/coral_sound.h"
#include"coral/acoustic/coral_acoustic_spectrum.h"
#include<algorithm>
#include<cmath>
#include<cstdio>
#include<stdexcept>
#include<utility>

namespace coral
{

void sound_output::add_observer(const std::string &name, const Vec3 &x, const Vec3 &v)
{
    for(const observer &o : obs_) if(o.name == name) throw std::runtime_error("the observer '" + name + "' is there already");
    if(!(v.norm() < s_.c0)) throw std::runtime_error("the observer '" + name + "' is faster than the sound");
    obs_.push_back({name, x, v});
}

void sound_output::add_propeller(prop_load &p)
{
    auto q = std::make_unique<source>();
    q->name = p.name();
    q->p = &p;
    q->f = p.blade_rate();
    q->nh = std::max(1, p.settings().flow.steps/(10*p.flow().geometry().blades));
    q->U = p.water();
    source *s = q.get();
    p.listener = [this, s](double t, const std::vector<prop_surface> &x) {step(*s, t, x);};
    dt_ = src_.empty() ? p.dt() : std::min(dt_, p.dt());
    src_.push_back(std::move(q));
}

void sound_output::add_permeable(const std::string &name, prop_load &p, const prop_permeable_settings &x)
{
    for(const auto &s : per_) if(s->name == name) throw std::runtime_error("the surface '" + name + "' is there already");
    auto q = std::make_unique<source>();
    q->name = name;
    q->p = &p;
    q->f = p.blade_rate();
    q->U = p.water();
    q->number = p.add_permeable(x);
    per_.push_back(std::move(q));
    p.permeable_listener = [this, &p](int i, double t, const std::vector<prop_surface> &y)
    {
        for(const auto &s : per_) if(s->p == &p && s->number == i) step(*s, t, y);
    };
}

void sound_output::step(source &s, double t, const std::vector<prop_surface> &x)
{
    if(!s.k)
    {
        s.k = std::make_unique<fwh_kernel>(s_.c0, s_.rho, dt_);
        s.k->add_surface(s.number < 0 ? fwh_surface::impermeable : fwh_surface::permeable, (int)x.size());
        if(s.number >= 0)
        {
            const int Z = s.p->flow().geometry().blades, steps = s.p->settings().flow.steps;
            s.nh = std::max(1, std::min(steps/(10*Z), steps/s.p->permeable(s.number)->every()/(7*Z)));
            if(s_.surface) for(const prop_surface &q : x) if(q.y(2) > 0.0) throw std::runtime_error("the permeable surface '" + s.name + "' reaches above the free surface");
            // the solid angle of the surface: 4 pi inside, 0 outside
            for(const observer &o : obs_)
            {
                double w = 0.0;
                for(const prop_surface &q : x) {const Vec3 d = q.y - o.x; w += q.dS*q.n.dot(d)/std::pow(d.squaredNorm(), 1.5);}
                s.inside.push_back(w > 1.0);
            }
        }
        for(const observer &o : obs_)
        {
            const int i = s.k->add_observer(o.x, o.v);
            if(s_.surface) s.k->add_mirror(i, 0.0, -1.0);
        }
        s.k->set_medium_velocity(s.U);
        s.from = std::isnan(s_.from) ? t + 2.0*s.p->flow().geometry().blades/s.f : s_.from;
        if(s_.every > 0.0 && next_ == 0.0) next_ = t + s_.every;
    }
    // a coupled run may repeat a step: the kernel keeps what it had first
    if(!(t > s.last + 1e-6*dt_)) return;
    s.last = t;
    buf_.resize(x.size());
    for(size_t i = 0; i < x.size(); ++i)
    {
        buf_[i].y = x[i].y;
        buf_[i].v = x[i].v;
        buf_[i].n = x[i].n;
        buf_[i].dS = x[i].dS;
        buf_[i].p = x[i].p;
        buf_[i].u = x[i].u;
    }
    s.k->step(t, buf_);
}

// the elements m with begin < m dt <= end for all of them
bool sound_output::range(const std::vector<const source*> &q, int o, double dt, long &k0, long &k1)
{
    double a = -1.0e300, b = 1.0e300;
    for(const source *s : q)
    {
        double x, y;
        if(!s->k || !s->k->complete_range(o, x, y)) return false;
        a = std::max(a, x);
        b = std::min(b, y);
    }
    if(q.empty()) return false;
    k0 = (long)std::floor(a/dt + 1e-9) + 1;
    k1 = (long)std::floor(b/dt + 1e-9);
    return k1 >= k0;
}

void sound_output::add(const source &s, int o, int part, long k0, std::vector<double> &p)
{
    const std::vector<double> x = s.k->signal(o, 0, part);
    const long f = s.k->first_index();
    for(long k = 0; k < (long)p.size(); ++k)
        if(k + k0 - f >= 0 && k + k0 - f < (long)x.size()) p[(size_t)k] += x[(size_t)(k + k0 - f)];
}

bool sound_output::signal(int o, int prop, int part, double &t0, std::vector<double> &p) const
{
    std::vector<const source*> q;
    for(const auto &s : src_) q.push_back(s.get());
    long k0, k1;
    if(!range(q, o, dt_, k0, k1)) return false;
    t0 = k0*dt_;
    p.assign((size_t)(k1 - k0 + 1), 0.0);
    for(int i = 0; i < propellers(); ++i)
        for(int a = 0; a < 2; ++a)
            if((prop < 0 || prop == i) && (part < 0 || part == a)) add(*q[i], o, a, k0, p);
    return true;
}

bool sound_output::permeable_signal(int o, int i, double &t0, std::vector<double> &p, std::vector<double> &blades) const
{
    std::vector<const source*> q(1, per_[i].get());
    if(q[0]->k && q[0]->inside[o]) return false;
    for(const auto &s : src_) if(s->p == q[0]->p) q.push_back(s.get());
    long k0, k1;
    if(!range(q, o, dt_, k0, k1)) return false;
    t0 = k0*dt_;
    p.assign((size_t)(k1 - k0 + 1), 0.0);
    blades = p;
    for(int a = 0; a < 2; ++a)
    {
        add(*q[0], o, a, k0, p);
        for(size_t m = 1; m < q.size(); ++m) add(*q[m], o, a, k0, blades);
    }
    return true;
}

std::vector<sound_tone> sound_output::tones(const std::vector<double> &c, double t0, double from, const source &s, int nh) const
{
    // whole revolutions, by the shaft rate: every Z-th tone
    const int Z = s.p->flow().geometry().blades;
    const double T = Z/s.f;
    const long n = (long)c.size(), k = std::max(0L, (long)std::ceil((from - t0)/dt_)), m = (long)std::floor((double)(n - k)*dt_/T + 1e-6);
    if((double)(n - k)*dt_ < (1.0 + 1e-6)*T) return {};
    const long len = std::min(n - k, std::lround(m*T/dt_));
    return sound_tones(std::vector<double>(c.end() - len, c.end()), t0 + (double)(n - len)*dt_, dt_, s.f, nh);
}

void sound_output::restarted(double t)
{
    char l[40];
    std::snprintf(l, sizeof(l), "_t%.6g", t);
    label_ = l;
}

bool sound_output::one_rate() const
{
    for(const auto &s : src_) if(std::fabs(s->f - src_[0]->f) > 1e-9*src_[0]->f) return false;
    return src_.size() > 1;
}

void sound_output::write(const std::string &dir, double t, std::ostream *msg)
{
    while(s_.every > 0.0 && next_ <= t) next_ += s_.every;
    if(src_.empty() || obs_.empty()) return;
    const std::string file = dir + "/sound_tones" + label_ + ".dat";
    FILE *f = std::fopen(file.c_str(), "w");
    if(!f) throw std::runtime_error("cannot write " + file);
    std::fprintf(f, "# REEF3D::CORAL sound of propellers: c0 %g m/s, rho %g kg/m^3, level re %g Pa%s\n"
                    "# p = amplitude cos(2 pi f t + phase); harmonics with at least 10 steps of the propeller per period\n"
                    "# observer propeller harmonic f[Hz] thickness[Pa] phase[deg] loading[Pa] phase[deg] sum[Pa] phase[deg] level[dB]\n",
                 s_.c0, s_.rho, s_.pref, s_.surface ? ", free surface at z = 0" : "");
    const double deg = 180.0/M_PI;
    for(int o = 0; o < observers(); ++o)
    {
        std::vector<std::string> names;
        std::vector<std::vector<double>> col;
        double t0 = 0.0;
        for(int i = 0; i < propellers(); ++i)
            for(int q = 0; q < 2; ++q)
            {
                std::vector<double> p;
                if(!signal(o, i, q, t0, p)) break;
                names.push_back(src_[i]->name + (q ? "_loading" : "_thickness"));
                col.push_back(std::move(p));
            }
        if((int)col.size() < 2*propellers())
        {
            if(msg) *msg << "sound: " << obs_[o].name << ": the sound has not arrived yet" << std::endl;
            continue;
        }
        std::vector<double> sum(col[0].size(), 0.0);
        for(const auto &c : col) for(size_t k = 0; k < sum.size(); ++k) sum[k] += c[k];
        names.push_back("sum");
        col.push_back(sum);
        write_sound_signals(dir + "/sound_" + obs_[o].name + label_ + ".dat", t0, dt_, names, col);
        // each propeller, then all together (their pressures added) if they turn at the same rate
        for(int i = 0; i < propellers() + (one_rate() ? 1 : 0); ++i)
        {
            const bool all = i == propellers();
            const source &s = *src_[all ? 0 : i];
            const std::string name = all ? "all" : s.name;
            double from = s.from;
            int nh = s.nh;
            if(all) for(const auto &q : src_) {from = std::max(from, q->from); nh = std::min(nh, q->nh);}
            const size_t n = col[0].size();
            std::vector<double> th(n, 0.0), lo(n, 0.0);
            for(int q = 0; q < propellers(); ++q)
                if(all || q == i) for(size_t j = 0; j < n; ++j) {th[j] += col[2*q][j]; lo[j] += col[2*q + 1][j];}
            const auto a = tones(th, t0, from, s, nh), b = tones(lo, t0, from, s, nh);
            if(a.empty())
            {
                if(msg) *msg << "sound: " << obs_[o].name << ": less than a revolution of " << name << " after t = " << from << " s, no tones" << std::endl;
                continue;
            }
            double ms = 0.0;
            for(int h = 1; h <= nh; ++h)
            {
                sound_tone c = a[h];
                c.a += b[h].a;
                c.b += b[h].b;
                ms += c.mean_square();
                std::fprintf(f, "%s %s %d %.6g %.6e %.2f %.6e %.2f %.6e %.2f %.3f\n", obs_[o].name.c_str(), name.c_str(), h, c.f, a[h].amplitude(), deg*a[h].phase(),
                             b[h].amplitude(), deg*b[h].phase(), c.amplitude(), deg*c.phase(), sound_level(c.mean_square(), s_.pref));
            }
            if(msg)
            {
                char l[200];
                std::snprintf(l, sizeof(l), "sound: %s: %.1f dB re %g Pa from %s, blade rate %.4g Hz, %d harmonic%s", obs_[o].name.c_str(), sound_level(ms, s_.pref), s_.pref,
                              name.c_str(), s.f, nh, nh > 1 ? "s" : "");
                *msg << l << std::endl;
            }
        }
    }
    std::fclose(f);
    if(msg) *msg << "sound: " << file << ", sound_<observer>" << label_ << ".dat" << std::endl;
    if(!per_.empty()) write_permeable(dir, msg);
}

void sound_output::write_permeable(const std::string &dir, std::ostream *msg)
{
    const std::string file = dir + "/sound_permeable" + label_ + ".dat";
    FILE *f = std::fopen(file.c_str(), "w");
    if(!f) throw std::runtime_error("cannot write " + file);
    std::fprintf(f, "# REEF3D::CORAL sound of the permeable surfaces, each a total of its own (the blades are inside: do not add them), and of the blades alone\n"
                    "# p = amplitude cos(2 pi f t + phase), level re %g Pa; harmonics with at least 7 evaluations of the surface per period\n"
                    "# observer surface propeller harmonic f[Hz] permeable[Pa] phase[deg] level[dB] blades[Pa] phase[deg] level[dB]\n", s_.pref);
    const double deg = 180.0/M_PI;
    for(int o = 0; o < observers(); ++o)
    {
        for(int i = 0; i < permeables(); ++i)
        {
            const source &s = *per_[i];
            double t0;
            std::vector<double> p, b;
            if(!permeable_signal(o, i, t0, p, b))
            {
                if(msg && s.k && s.inside[o]) *msg << "sound: " << obs_[o].name << " is inside the surface " << s.name << ", left out" << std::endl;
                continue;
            }
            write_sound_signals(dir + "/sound_" + obs_[o].name + "_" + s.name + label_ + ".dat", t0, dt_, {s.name, s.p->name() + "_blades"}, {p, b});
            const auto a = tones(p, t0, s.from, s, s.nh), c = tones(b, t0, s.from, s, s.nh);
            for(int h = 1; h < (int)a.size(); ++h)
                std::fprintf(f, "%s %s %s %d %.6g %.6e %.2f %.3f %.6e %.2f %.3f\n", obs_[o].name.c_str(), s.name.c_str(), s.p->name().c_str(), h, a[h].f, a[h].amplitude(),
                             deg*a[h].phase(), sound_level(a[h].mean_square(), s_.pref), c[h].amplitude(), deg*c[h].phase(), sound_level(c[h].mean_square(), s_.pref));
        }
    }
    std::fclose(f);
    if(msg) *msg << "sound: " << file << ", sound_<observer>_<surface>" << label_ << ".dat" << std::endl;
}

}
