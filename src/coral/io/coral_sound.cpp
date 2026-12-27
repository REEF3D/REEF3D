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

void sound_output::step(source &s, double t, const std::vector<prop_surface> &x)
{
    if(!s.k)
    {
        s.k = std::make_unique<fwh_kernel>(s_.c0, s_.rho, dt_);
        s.k->add_surface(fwh_surface::impermeable, (int)x.size());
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
    }
    s.k->step(t, buf_);
}

bool sound_output::signal(int o, int prop, int part, double &t0, std::vector<double> &p) const
{
    // the elements m with begin < m dt <= end for all propellers
    double a = -1.0e300, b = 1.0e300;
    for(const auto &s : src_)
    {
        double x, y;
        if(!s->k || !s->k->complete_range(o, x, y)) return false;
        a = std::max(a, x);
        b = std::min(b, y);
    }
    if(src_.empty()) return false;
    const long k0 = (long)std::floor(a/dt_ + 1e-9) + 1, k1 = (long)std::floor(b/dt_ + 1e-9);
    if(k1 < k0) return false;
    t0 = k0*dt_;
    p.assign((size_t)(k1 - k0 + 1), 0.0);
    for(int i = 0; i < propellers(); ++i)
    {
        if(prop >= 0 && prop != i) continue;
        for(int q = 0; q < 2; ++q)
        {
            if(part >= 0 && part != q) continue;
            const std::vector<double> x = src_[i]->k->signal(o, 0, q);
            const long f = src_[i]->k->first_index();
            for(long k = k0; k <= k1; ++k)
                if(k - f >= 0 && k - f < (long)x.size()) p[(size_t)(k - k0)] += x[(size_t)(k - f)];
        }
    }
    return true;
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
            const long k = std::max(0L, (long)std::ceil((from - t0)/dt_));
            const size_t n = col[0].size();
            if((double)((long)n - k)*dt_ < (1.0 + 1e-6)*s.p->flow().geometry().blades/s.f)
            {
                if(msg) *msg << "sound: " << obs_[o].name << ": less than a revolution of " << name << " after t = " << from << " s, no tones" << std::endl;
                continue;
            }
            // whole revolutions, by the shaft rate: every Z-th tone
            const int Z = s.p->flow().geometry().blades;
            const double T = Z/s.f;
            const long m = (long)std::floor((double)((long)n - k)*dt_/T + 1e-6);
            const size_t len = std::min(n - (size_t)k, (size_t)std::lround(m*T/dt_));
            auto tones = [&](const std::vector<double> &c)
            {
                return sound_tones(std::vector<double>(c.end() - (long)len, c.end()), t0 + (double)(n - len)*dt_, dt_, s.f, nh);
            };
            std::vector<double> th(n, 0.0), lo(n, 0.0);
            for(int q = 0; q < propellers(); ++q)
                if(all || q == i) for(size_t j = 0; j < n; ++j) {th[j] += col[2*q][j]; lo[j] += col[2*q + 1][j];}
            const auto a = tones(th), b = tones(lo);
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
}

}
