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
#include"coral/core/coral_parallel.h"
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

void sound_output::add_arc(const std::string &name, const Vec3 &x, double radius, const Vec3 &a, const Vec3 &b, int n, const Vec3 &v)
{
    for(const arc &c : arc_) if(c.name == name) throw std::runtime_error("the arc '" + name + "' is there already");
    if(!(radius > 0.0) || n < 1) throw std::runtime_error("the arc '" + name + "' needs a radius > 0 and at least one point");
    arc c{name, {}};
    for(int i = 0; i < n; ++i)
    {
        const double t = 2.0*M_PI*i/n;
        const Vec3 y = x + radius*(std::cos(t)*a + std::sin(t)*b);
        if(s_.surface && y(2) > 0.0) continue;
        char l[40];
        std::snprintf(l, sizeof(l), "/%d", i);
        c.at.emplace_back(observers(), 360.0*i/n);
        add_observer(name + l, y, v);
        obs_.back().arc = true;
    }
    if(c.at.empty()) throw std::runtime_error("the arc '" + name + "' is above the free surface");
    arc_.push_back(std::move(c));
}

void sound_output::set_hull(std::shared_ptr<const scatter_body> b, const Vec3 &v)
{
    if(hull_) throw std::runtime_error("one hull for the sound");
    if(b->surface() != s_.surface) throw std::runtime_error("the hull and the sound: both with a free surface or both without");
    hull_ = std::move(b);
    hull_v_ = v;
}

bool sound_output::hears_hull(int o) const {return (obs_[o].v - hull_v_).norm() < 1e-6*s_.c0 && !hull_->inside(obs_[o].x);}

namespace
{
    // angles in the file of a cavity per period of the blade rate
    double angles_per_period(const prop_load &p)
    {
        if(!p.settings().flow.cavity) return 1e9;
        const double s = p.settings().flow.cavity->largest_step();
        return s > 0.0 ? 2.0*M_PI/(s*p.flow().geometry().blades) : 1e9;
    }

    fwh_panel as_panel(const prop_volume &v)
    {
        fwh_panel q;
        q.y = v.y;
        q.V = v.V;
        q.Vt = v.Vt;
        q.p = v.F.norm();
        if(q.p > 0.0) q.n = v.F/q.p;
        q.dS = 1.0;
        return q;
    }
}

void sound_output::add_propeller(prop_load &p)
{
    auto q = std::make_unique<source>();
    q->name = p.name();
    q->p = &p;
    q->f = p.blade_rate();
    q->nh = std::max(1, p.settings().flow.steps/(10*p.flow().geometry().blades));
    q->nh = std::max(1, std::min(q->nh, (int)std::floor(angles_per_period(p)/8.0 + 1e-9)));
    q->U = p.water();
    for(const auto &b : broad_) if(b.first == &p) q->model.push_back(b.second);
    // the vortex from the tip: its circulation without sheets
    for(const auto &x : q->model) if(x->of_vortex()) p.keep_wetted();
    {
        // at least 24 angles of a blade in a revolution; 90 for a cavity, that begins and ends at an angle
        int na = 24;
        for(const auto &x : q->model) if(x->of_cavity()) na = 90;
        const int Z = p.flow().geometry().blades, steps = p.settings().flow.steps, a = std::max(1, steps/(Z*((na - 1 + Z)/Z))), m = std::max(1, steps/a);
        q->keep = a;
        q->again = m%Z == 0 ? m/Z : m;
    }
    source *s = q.get();
    p.listener = [this, s](double t, const std::vector<prop_surface> &x) {step(*s, t, x);};
    dt_ = s_.sampling > 0.0 ? 1.0/s_.sampling : src_.empty() ? p.dt() : std::min(dt_, p.dt());
    if(const double top = std::max(q->nh*q->f, p.turbulence() ? p.turbulence_top() : 0.0); s_.sampling > 0.0 && 8.0*top*dt_ > 1.0 + 1e-9)
    {
        char l[200];
        std::snprintf(l, sizeof(l), "sampling %g Hz: at least %g Hz are needed, 8 values per period of the highest frequency that is resolved of the propeller '", s_.sampling, 8.0*top);
        throw std::runtime_error(l + p.name() + "'");
    }
    src_.push_back(std::move(q));
}

std::function<void(double t, const std::vector<prop_volume>&)> sound_output::add_body(const std::string &name, prop_load &p)
{
    const source *of = nullptr;
    for(const auto &s : src_)
    {
        if(s->name == name) throw std::runtime_error("the source of sound '" + name + "' is there already");
        if(s->p == &p && !s->body) of = s.get();
    }
    if(!of) throw std::runtime_error("the propeller of '" + name + "' has no sound");
    auto q = std::make_unique<source>();
    q->name = name;
    q->p = &p;
    q->body = true;
    q->f = of->f;
    q->nh = of->nh;
    q->U = of->U;
    source *s = q.get();
    src_.push_back(std::move(q));
    return [this, s](double t, const std::vector<prop_volume> &x)
    {
        if(!s->k)
        {
            s->k = std::make_unique<fwh_kernel>(s_.c0, s_.rho, dt_);
            s->k->add_surface(fwh_surface::volume, (int)x.size());
            open(*s, t);
        }
        if(!(t > s->last + 1e-6*dt_)) return;
        s->last = t;
        std::vector<fwh_panel> b(x.size());
        for(size_t i = 0; i < x.size(); ++i) b[i] = as_panel(x[i]);
        s->k->step(t, b);
        feed_hull(*s, t, b);
    };
}

void sound_output::add_broadband(const prop_load &p, std::shared_ptr<const section_noise> x, double to)
{
    for(const auto &b : broad_) if(b.first == &p && b.second->name() == x->name()) throw std::runtime_error(x->name() + " of the propeller '" + p.name() + "' is there already");
    if(!(to > p.blade_rate())) throw std::runtime_error("the frequency must be above the blade rate");
    if(x->of_cavity() && !p.flow().cavitates()) throw std::runtime_error("the propeller '" + p.name() + "' has no cavity: 'cavity <file>' or 'cavitation <Pa>' is needed on its line");
    if(x->of_layer() && !(p.settings().flow.nu > 0.0)) throw std::runtime_error(x->name() + " needs a viscosity: 'nu' on the line of the propeller '" + p.name() + "' > 0");
    broad_.emplace_back(&p, std::move(x));
    to_ = std::max(to_, to);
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

void sound_output::open(source &s, double t)
{
    for(const observer &o : obs_)
    {
        const int i = s.k->add_observer(o.x, o.v);
        if(s_.surface) s.k->add_mirror(i, 0.0, -1.0);
    }
    s.k->set_medium_velocity(s.U);
    s.from = std::isnan(s_.from) ? t + 2.0*s.p->flow().geometry().blades/s.f : s_.from;
    if(s_.every > 0.0 && next_ == 0.0) next_ = t + s_.every;
    if(!hull_ || s.number >= 0) return;
    // the disc of the propeller is not in the hull
    const double R = s.p->flow().geometry().tip_radius();
    if(!s.body)
        for(int i = 0; i < 12; ++i)
            if(hull_->inside(s.p->there(R*Vec3(0.0, std::cos(M_PI*i/6.0), std::sin(M_PI*i/6.0))) - hull_v_*t)) throw std::runtime_error("the hull for the sound reaches into the disc of the propeller '" + s.name + "'");
    const int steps = s.p->settings().flow.steps;
    std::vector<sound_harmonics::point> x;
    for(const observer &o : obs_) x.push_back({o.x, Vec3::UnitX()});
    s.at_hull = std::make_unique<sound_harmonics>(hull_, s_.c0, s.U - hull_v_, s.f, s.nh, steps);
    s.hidden = std::make_unique<sound_harmonics>(x, s_.c0, s.U - hull_v_, s_.surface, s.f, s.nh, steps);
}

void sound_output::feed_hull(source &s, double t, const std::vector<fwh_panel> &p) const
{
    if(!s.at_hull || t < s.from - 1e-6*dt_) return;
    // the blades, then the cavity on them; not the same cavity as volumes. Not the hub: it is a part of the boss, which cuts through its surface, and the pressure on what is left of
    // it alone would sound as loud as the blades. A boss that goes on as the hub is a part of the body
    const size_t blades = p.size() - (s.body ? 0 : s.cavity.size() + (s.cavity.empty() ? 0 : s.p->cavities().size())), n = blades + s.cavity.size();
    const size_t sector = s.body ? n : s.p->flow().flow().panels(), blade = s.body ? n : sector - s.p->flow().hub_shape().panels();
    std::vector<sound_harmonics::source> q(n), out, in;
    std::vector<char> hides(n);
    parallel_for((int)n, [&](int i)
    {
        if((size_t)i < blades && i%sector >= blade) {hides[i] = 2; return;}
        const fwh_strength g = strength(s.body ? fwh_surface::volume : i < blades ? fwh_surface::impermeable : fwh_surface::transpiration, p[i], s.U, s_.c0, s_.rho);
        q[i] = {p[i].y - hull_v_*t, g.q, g.F};
        hides[i] = hull_->inside(q[i].y);
    });
    for(size_t i = 0; i < n; ++i)
        if(hides[i] == 1) in.push_back({q[i].y, -q[i].q, -q[i].F});
        else if(!hides[i]) out.push_back(q[i]);
    s.at_hull->step(t, out);
    s.hidden->step(t, in);
    const Vec3 hub = s.p->there(Vec3::Zero()) - hull_v_*t;
    if(!s.fed)
    {
        s.hub = hub;
        if(!s.body)
            for(size_t i = 0; i < blades; ++i)
                for(int j = 0; !hides[i] && j < hull_->size(); ++j)
                    if((hull_->at(j).c - q[i].y).norm() < hull_->at(j).size) {++s.close; break;}
    }
    s.drift = std::max(s.drift, (hub - s.hub).norm());
    s.hides += ((double)in.size()/(in.size() + out.size()) - s.hides)/++s.fed;
}

void sound_output::step(source &s, double t, const std::vector<prop_surface> &x)
{
    if(!s.k)
    {
        s.k = std::make_unique<fwh_kernel>(s_.c0, s_.rho, dt_);
        s.k->add_surface(s.number < 0 ? fwh_surface::impermeable : fwh_surface::permeable, (int)x.size());
        if(s.number < 0 && s.p->flow().cavitates())
        {
            s.cavity = s.p->flow().cavity_panels();
            s.k->add_surface(fwh_surface::transpiration, (int)s.cavity.size());
            s.k->add_surface(fwh_surface::volume, (int)s.p->cavities().size());
        }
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
        open(s, t);
    }
    // a coupled run may repeat a step: the kernel keeps what it had first
    if(!(t > s.last + 1e-6*dt_)) return;
    s.last = t;
    if(!s.model.empty()) keep_strips(s, t);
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
    if(!s.cavity.empty())
    {
        for(int i : s.cavity) buf_.push_back(buf_[(size_t)i]);
        for(const prop_volume &v : s.p->cavities()) buf_.push_back(as_panel(v));
    }
    s.k->step(t, buf_);
    feed_hull(s, t, buf_);
}

void sound_output::keep_strips(source &s, double t)
{
    const long i = s.steps++;
    if((i - std::max(0L, s.first))%s.keep) return;
    sound_strips a;
    a.t = t;
    std::vector<prop_strip> strips = s.p->strips();
    // what everybody hears before the time of the tones is not needed
    bool late = obs_.empty();
    for(const observer &o : obs_) late = late || t + 1.2*(o.x + o.v*t - strips[0].y).norm()/s_.c0 >= s.from;
    if(!late) return;
    for(const auto &x : s.model) if(x->of_layer()) strips = s.p->strips(true, x->trip());
    const prop_geometry &g = s.p->flow().geometry();
    const double turns = s.p->flow().rate(), tip = 0.95*0.5*g.D;
    bool has_vortex = false;
    for(const auto &x : s.model) has_vortex = has_vortex || x->of_vortex();
    for(const prop_strip &q : strips)
    {
        sound_strip b;
        b.y = q.y; b.v = q.v; b.W = q.W; b.e = q.e; b.s = q.s;
        b.chord = q.chord; b.span = q.span; b.thickness = q.thickness;
        b.place = q.r/s.p->flow().geometry().tip_radius();
        b.swept = q.swept;
        for(int side : {0, 1})
        {
            const prop_layer &l = q.layer[side];
            if(!l.turbulent()) continue;
            sound_layer &y = b.layer[side];
            y.U = l.U;
            y.delta = l.delta;
            y.delta1 = l.delta1;
            y.shear = 0.5*s_.rho*l.cf*l.U*l.U;
            y.gradient = l.gradient();
            y.scales = 0.5*l.cf*l.U*l.delta/s.p->settings().flow.nu;
            y.separated = l.separated;
        }
        const int j = (int)(&q - strips.data()) - ((int)strips.size() - g.blades);
        if(j >= 0) b.vortex = {s.p->flow().circulation(tip, j, has_vortex), g.section(tip).chord, std::hypot(s.p->flow().J()*turns*g.D, 2.0*M_PI*turns*tip)};
        a.s.push_back(b);
    }
    if(s.first < 0) s.first = i;
    s.strips.push_back(std::move(a));
    // a long run: fewer of them, at other revolutions but at all angles as before
    if((int)s.strips.size() <= 48*(s.again + 1)) return;
    size_t n = 0;
    for(size_t k = 0; k < s.strips.size(); k += s.again + 1) {if(k != n) s.strips[n] = std::move(s.strips[k]); ++n;}
    s.strips.resize(n);
    s.keep *= s.again + 1;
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
    // of the cavity both parts of its surface
    if(part > 1 && s.cavity.empty()) return;
    std::vector<double> x = s.k->signal(o, part > 1 ? part - 1 : 0, part > 1 ? 0 : part);
    if(part > 1) {const std::vector<double> y = s.k->signal(o, part - 1, 1); for(size_t i = 0; i < x.size(); ++i) x[i] += y[i];}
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
        for(int a = 0; a < 4; ++a)
            if((prop < 0 || prop == i) && (part < 0 ? a < 3 : part == a)) add(*q[i], o, a, k0, p);
    return true;
}

bool sound_output::permeable_signal(int o, int i, double &t0, std::vector<double> &p, std::vector<double> &blades) const
{
    std::vector<const source*> q(1, per_[i].get());
    if(q[0]->k && q[0]->inside[o]) return false;
    for(const auto &s : src_) if(s->p == q[0]->p && !s->body) q.push_back(s.get());
    long k0, k1;
    if(!range(q, o, dt_, k0, k1)) return false;
    t0 = k0*dt_;
    p.assign((size_t)(k1 - k0 + 1), 0.0);
    blades = p;
    for(int a = 0; a < 3; ++a)
    {
        add(*q[0], o, a, k0, p);
        for(size_t m = 1; m < q.size(); ++m) add(*q[m], o, a, k0, blades);
    }
    return true;
}

long sound_output::whole(long n, double t0, double from, const source &s) const
{
    const double T = s.p->flow().geometry().blades/s.f;
    const long k = std::max(0L, (long)std::ceil((from - t0)/dt_)), m = (long)std::floor((double)(n - k)*dt_/T + 1e-6);
    if((double)(n - k)*dt_ < (1.0 + 1e-6)*T) return 0;
    return std::min(n - k, std::lround(m*T/dt_));
}

std::vector<sound_tone> sound_output::tones(const std::vector<double> &c, double t0, double from, const source &s, int nh) const
{
    // whole revolutions, by the shaft rate: every Z-th tone
    const long n = (long)c.size(), len = whole(n, t0, from, s);
    if(!len) return {};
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

bool sound_output::cavity() const
{
    for(const auto &s : src_) if(s->p->flow().cavitates()) return true;
    return false;
}

double sound_output::computed() const
{
    double f = 0.0;
    for(const auto &s : src_) if(s->p->turbulence()) f = std::max(f, s->p->turbulence_top());
    return f;
}

sound_density sound_output::between_tones(int o, int i) const
{
    const source &s = *src_[i];
    double t0;
    std::vector<double> p;
    if(s.body || !s.p->turbulence() || !signal(o, i, -1, t0, p)) return {};
    const long n = (long)p.size(), len = whole(n, t0, s.from, s), seg = std::lround(4.0*s.p->flow().geometry().blades/(s.f*dt_));
    if(len < seg) return {};
    // the first harmonic above those of the tones as well: it would leak into the highest band
    const std::vector<sound_tone> c = tones(p, t0, s.from, s, std::max(s.nh, std::min(s.nh + 1, (int)(0.4/(dt_*s.f)))));
    std::vector<double> x(p.end() - len, p.end());
    t0 += (double)(n - len)*dt_;
    for(long k = 0; k < len; ++k)
        for(const sound_tone &q : c) {const double a = 2.0*M_PI*q.f*(t0 + (double)k*dt_); x[k] -= q.a*std::cos(a) + q.b*std::sin(a);}
    return sound_power_density(x, dt_, (int)seg);
}

void sound_output::write(const std::string &dir, double t, std::ostream *msg)
{
    while(s_.every > 0.0 && next_ <= t) next_ += s_.every;
    if(src_.empty() || obs_.empty()) return;
    const std::string file = dir + "/sound_tones" + label_ + ".dat";
    FILE *f = std::fopen(file.c_str(), "w");
    if(!f) throw std::runtime_error("cannot write " + file);
    const bool cav = cavity();
    for(const auto &s : src_)
        if(double a; msg && (a = angles_per_period(*s->p)) < 8.0 - 1e-9)
            *msg << "sound: WARNING " << s->name << ": the file of the cavity has " << a << " angles per period of the blade rate, 8 are needed for 5 %" << std::endl;
    const int np = cav ? 4 : 2;                                 // parts of a propeller; the fourth is in no sum
    std::fprintf(f, "# REEF3D::CORAL sound of propellers: c0 %g m/s, rho %g kg/m^3, level re %g Pa%s\n"
                    "# p = amplitude cos(2 pi f t + phase); harmonics with at least 10 steps of the propeller per period%s\n"
                    "# observer propeller harmonic f[Hz] thickness[Pa] phase[deg] loading[Pa] phase[deg] sum[Pa] phase[deg] level[dB]%s\n",
                 s_.c0, s_.rho, s_.pref, s_.surface ? ", free surface at z = 0" : "",
                 cav ? ", and 8 angles of the file of a given cavity\n# sum: thickness, loading and cavity (as sources on the blades); beside it, not in the sum, the same cavity as volumes" : "",
                 cav ? " cavity[Pa] phase[deg] cavity_as_volumes[Pa] phase[deg]" : "");
    const double deg = 180.0/M_PI;
    std::vector<tone_sum> sums;
    static const char *const part_name[4] = {"_thickness", "_loading", "_cavity", "_cavity_as_volumes(not_in_sum)"};
    for(int o = 0; o < observers(); ++o)
    {
        if(obs_[o].arc) continue;
        std::vector<std::string> names;
        std::vector<std::vector<double>> col;
        double t0 = 0.0;
        for(int i = 0; i < propellers(); ++i)
            for(int q = 0; q < np; ++q)
            {
                std::vector<double> p;
                if(!signal(o, i, q, t0, p)) break;
                names.push_back(src_[i]->name + part_name[q]);
                col.push_back(std::move(p));
            }
        if((int)col.size() < np*propellers())
        {
            if(msg) *msg << "sound: " << obs_[o].name << ": the sound has not arrived yet" << std::endl;
            continue;
        }
        const size_t n = col[0].size();
        std::vector<double> sum(n, 0.0);
        for(size_t c = 0; c < col.size(); ++c) if((int)c%np < 3) for(size_t k = 0; k < n; ++k) sum[k] += col[c][k];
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
            std::vector<std::vector<sound_tone>> a;
            for(int c = 0; c < np; ++c)
            {
                std::vector<double> x(n, 0.0);
                for(int q = 0; q < propellers(); ++q) if(all || q == i) for(size_t j = 0; j < n; ++j) x[j] += col[np*q + c][j];
                a.push_back(tones(x, t0, from, s, nh));
            }
            if(a[0].empty())
            {
                if(msg) *msg << "sound: " << obs_[o].name << ": less than a revolution of " << name << " after t = " << from << " s, no tones" << std::endl;
                continue;
            }
            sums.push_back({o, i, t0 + (double)((long)n - 1 - whole((long)n, t0, from, s))*dt_, t0 + (double)((long)n - 1)*dt_, {}});
            double ms = 0.0, mv = 0.0;
            for(int h = 1; h <= nh; ++h)
            {
                sound_tone c = a[0][h];
                for(int q = 1; q < std::min(np, 3); ++q) {c.a += a[q][h].a; c.b += a[q][h].b;}
                ms += c.mean_square();
                sums.back().c.push_back(c);
                std::fprintf(f, "%s %s %d %.6g %.6e %.2f %.6e %.2f %.6e %.2f %.3f", obs_[o].name.c_str(), name.c_str(), h, c.f, a[0][h].amplitude(), deg*a[0][h].phase(),
                             a[1][h].amplitude(), deg*a[1][h].phase(), c.amplitude(), deg*c.phase(), sound_level(c.mean_square(), s_.pref));
                if(cav)
                {
                    std::fprintf(f, " %.6e %.2f %.6e %.2f", a[2][h].amplitude(), deg*a[2][h].phase(), a[3][h].amplitude(), deg*a[3][h].phase());
                    c.a += a[3][h].a - a[2][h].a;
                    c.b += a[3][h].b - a[2][h].b;
                    mv += c.mean_square();
                }
                std::fprintf(f, "\n");
            }
            if(msg)
            {
                char l[200], v[80] = "";
                if(cav) std::snprintf(v, sizeof(v), " (with the cavity as volumes %.1f dB)", sound_level(mv, s_.pref));
                std::snprintf(l, sizeof(l), "sound: %s: %.1f dB re %g Pa from %s%s, blade rate %.4g Hz, %d harmonic%s", obs_[o].name.c_str(), sound_level(ms, s_.pref), s_.pref,
                              name.c_str(), v, s.f, nh, nh > 1 ? "s" : "");
                *msg << l << std::endl;
            }
        }
    }
    std::fclose(f);
    if(msg) *msg << "sound: " << file << ", sound_<observer>" << label_ << ".dat" << std::endl;
    if(s_.encounter > 0.0) write_sidebands(dir, msg);
    if(s_.level_time) write_level_time(dir);
    if(!arc_.empty()) write_directivity(dir, msg);
    if(hull_) write_hull(dir, sums, msg);
    if(!per_.empty()) write_permeable(dir, msg);
    if(!broad_.empty() || computed() > 0.0) write_broadband(dir, sums, msg);
}

bool sound_output::whole_signal(int o, int i, double &t0, std::vector<double> &p, int &nh, double &f) const
{
    const bool all = i == propellers();
    double from = src_[all ? 0 : i]->from;
    nh = src_[all ? 0 : i]->nh;
    f = src_[all ? 0 : i]->f;
    if(all) for(const auto &q : src_) {from = std::max(from, q->from); nh = std::min(nh, q->nh);}
    if(!signal(o, all ? -1 : i, -1, t0, p)) return false;
    const long k = std::max(0L, (long)std::ceil((from - t0)/dt_ - 1e-9));
    if(k >= (long)p.size()) return false;
    p.erase(p.begin(), p.begin() + k);
    t0 += (double)k*dt_;
    return true;
}

void sound_output::write_sidebands(const std::string &dir, std::ostream *msg) const
{
    const std::string file = dir + "/sound_sidebands" + label_ + ".dat";
    FILE *out = std::fopen(file.c_str(), "w");
    if(!out) throw std::runtime_error("cannot write " + file);
    const double fe = 1.0/s_.encounter;
    std::fprintf(out, "# REEF3D::CORAL sound of propellers in waves: tones at harmonic*(blade rate) + order/%g s, level re %g Pa; p = amplitude cos(2 pi f t + phase)\n"
                      "# observer propeller harmonic order f[Hz] amplitude[Pa] phase[deg] level[dB] over_the_harmonic[dB] encounters\n", s_.encounter, s_.pref);
    for(int o = 0; o < observers(); ++o)
        for(int i = 0; i < propellers() + (one_rate() ? 1 : 0) && !obs_[o].arc; ++i)
        {
            const std::string name = i == propellers() ? "all" : src_[i]->name;
            double t0, f;
            std::vector<double> p;
            int nh;
            if(!whole_signal(o, i, t0, p, nh, f)) continue;
            const int periods = (int)std::floor((double)p.size()*dt_*fe*(1.0 + 1e-9));
            // those of two harmonics must not meet
            const int M = std::min(s_.orders, (int)std::ceil(0.5*f/fe - 1e-9) - 1);
            if(periods < 2 || M < 1)
            {
                if(msg) *msg << "sound: " << obs_[o].name << ": " << (M < 1 ? "the encounter frequency is above half the blade rate" : "less than two encounter periods") << " of " << name << ", no sidebands" << std::endl;
                continue;
            }
            const long n = std::min((long)p.size(), std::lround(periods*s_.encounter/dt_));
            t0 += (double)((long)p.size() - n)*dt_;
            p.erase(p.begin(), p.end() - n);
            std::vector<double> q;
            for(int m = 1; m <= M; ++m) q.push_back(m*fe);
            for(int k = 1; k <= nh; ++k) for(int m = -M; m <= M; ++m) q.push_back(k*f + m*fe);
            const std::vector<sound_tone> c = sound_tones(p, t0, dt_, q);
            for(int k = 0; k <= nh; ++k)
                for(int m = k ? -M : 1; m <= M; ++m)
                {
                    const sound_tone &a = c[k ? 1 + M + (k - 1)*(2*M + 1) + m + M : m];
                    const double L = sound_level(a.mean_square(), s_.pref);
                    std::fprintf(out, "%s %s %d %d %.8g %.6e %.2f %.3f %.3f %d\n", obs_[o].name.c_str(), name.c_str(), k, m, a.f, a.amplitude(), 180.0/M_PI*a.phase(), L,
                                 k ? L - sound_level(c[1 + M + (k - 1)*(2*M + 1) + M].mean_square(), s_.pref) : 0.0, periods);
                }
        }
    std::fclose(out);
    if(msg) *msg << "sound: " << file << std::endl;
}

void sound_output::write_level_time(const std::string &dir) const
{
    for(int o = 0; o < observers(); ++o)
    {
        if(obs_[o].arc) continue;
        FILE *out = nullptr;
        // one block per propeller: their rates may differ
        for(int i = 0; i < propellers() + (one_rate() ? 1 : 0); ++i)
        {
            double t0, f;
            std::vector<double> p;
            int nh;
            if(!whole_signal(o, i, t0, p, nh, f)) continue;
            const int Z = src_[i == propellers() ? 0 : i]->p->flow().geometry().blades;
            const long n = std::lround(Z/(f*dt_)), m = std::max(1L, std::lround(1.0/(f*dt_)));
            if((long)p.size() < n) continue;
            if(!out)
            {
                const std::string file = dir + "/sound_" + obs_[o].name + "_level" + label_ + ".dat";
                if(!(out = std::fopen(file.c_str(), "w"))) throw std::runtime_error("cannot write " + file);
                std::fprintf(out, "# REEF3D::CORAL level against time, dB re %g Pa, over the revolution around t\n", s_.pref);
            }
            std::fprintf(out, "# %s: t[s], all harmonics together, then harmonics 1 .. %d of %.6g Hz\n", i == propellers() ? "all" : src_[i]->name.c_str(), nh, f);
            for(long k = 0; k + n <= (long)p.size(); k += m)
            {
                std::vector<double> q;
                for(int h = 1; h <= nh; ++h) q.push_back(h*f);
                const std::vector<sound_tone> c = sound_tones(std::vector<double>(p.begin() + k, p.begin() + k + n), t0 + (double)k*dt_, dt_, q);
                double ms = 0.0;
                for(const sound_tone &a : c) ms += a.mean_square();
                std::fprintf(out, "%.8g %.3f", t0 + ((double)k + 0.5*(double)(n - 1))*dt_, sound_level(ms, s_.pref));
                for(int h = 1; h <= nh; ++h) std::fprintf(out, " %.3f", sound_level(c[h].mean_square(), s_.pref));
                std::fprintf(out, "\n");
            }
            std::fprintf(out, "\n");
        }
        if(out) std::fclose(out);
    }
}

sound_medium sound_output::medium(const source &s) const
{
    sound_medium m;
    m.c0 = s_.c0;
    m.rho = s_.rho;
    m.U = s.U;
    m.weight = s_.surface ? -1.0 : 0.0;
    return m;
}

double sound_output::swept(int i) const
{
    // over whole periods of the blades, in the time of the tones if there is one of them
    const std::vector<sound_strips> &s = src_[i]->strips;
    const size_t n = (size_t)src_[i]->again;
    size_t k = 0;
    while(k < s.size() && s[k].t < src_[i]->from - 1e-6*dt_) ++k;
    if(s.size() - k < n) k = 0;
    if(s.size() - k >= n) k += (s.size() - k)%n;
    double a = 0.0;
    for(size_t j = k; j < s.size(); ++j) for(const sound_strip &q : s[j].s) a += q.swept/(double)(s.size() - k);
    return a;
}

sound_vortex sound_output::vortex(int i) const
{
    sound_vortex a;
    for(const sound_strips &q : src_[i]->strips) for(const sound_strip &b : q.s) if(std::fabs(b.vortex.circulation) > std::fabs(a.circulation)) a = b.vortex;
    return a;
}

std::vector<double> sound_output::broadband(int o, int i, int k, double t0, double t1, const std::vector<double> &edges) const
{
    const source &s = *src_[i];
    if(s.model[k]->of_vortex())
    {
        // measured levels belong to the strongest vortex of a revolution
        std::vector<sound_strips> a = s.strips;
        const sound_vortex v = vortex(i);
        for(sound_strips &q : a) for(sound_strip &b : q.s) if(b.vortex.chord > 0.0) b.vortex = v;
        return strip_sound(*s.model[k], medium(s), a, obs_[o].x, obs_[o].v, t0, t1, edges);
    }
    return strip_sound(*s.model[k], medium(s), s.strips, obs_[o].x, obs_[o].v, t0, t1, edges);
}

bool sound_output::has(const source &s, const std::string &mechanism)
{
    for(const auto &q : s.model) if(q->name() == mechanism) return true;
    return false;
}

void sound_output::write_broadband(const std::string &dir, const std::vector<tone_sum> &sums, std::ostream *msg)
{
    const int cells = 4;                                        // per third octave
    static const char *const panels = "turbulence_panels", *const strips = "turbulence", *const sheet = "cavitation", *const vortices = "tip_vortex";
    double low = 1e300;
    std::vector<std::string> kinds;                             // the mechanisms of all propellers
    if(computed() > 0.0) kinds.push_back(panels);
    bool empirical = false;
    for(const auto &s : src_)
    {
        low = std::min(low, s->f);
        for(const auto &q : s->model) if(std::find(kinds.begin(), kinds.end(), q->name()) == kinds.end()) kinds.push_back(q->name());
        for(const auto &q : s->model) empirical = empirical || q->of_cavity() || q->of_vortex();
    }
    const double to = std::max(to_, computed()*std::pow(10.0, -0.1));   // of the panels whole bands
    if(!(to > low))
    {
        if(msg) *msg << "sound: WARNING turbulence: resolved up to " << computed() << " Hz only, about the blade rate: no broadband file, more steps or panels are needed" << std::endl;
        return;
    }
    const std::vector<sound_band> bands = sound_third_octaves(low, to);
    std::vector<double> edges;
    for(const sound_band &b : bands) for(int c = 0; c < cells; ++c) edges.push_back(b.f0*std::pow(b.f1/b.f0, (double)c/cells));
    edges.push_back(bands.back().f1);

    const std::string file = dir + "/sound_broadband" + label_ + ".dat", file2 = dir + "/sound_broadband_density" + label_ + ".dat";
    FILE *f = std::fopen(file.c_str(), "w"), *g = std::fopen(file2.c_str(), "w");
    if(!f || !g)
    {
        if(f) std::fclose(f);
        if(g) std::fclose(g);
        throw std::runtime_error("cannot write " + (f ? file2 : file));
    }
    for(FILE *q : {f, g})
    {
        std::fprintf(q, "# REEF3D::CORAL broadband sound of propellers from models: c0 %g m/s, rho %g kg/m^3, level re %g Pa%s\n", s_.c0, s_.rho, s_.pref, s_.surface ? ", free surface at z = 0" : "");
        for(int i = 0; i < propellers(); ++i)
        {
            const std::unique_ptr<source> &s = src_[i];
            const double R = s->p->flow().geometry().tip_radius();
            if(const prop_turbulence *u = s->body ? nullptr : s->p->turbulence())
            {
                double T = 0.0;
                for(const tone_sum &a : sums) if(a.i == i) T = a.t1 - a.t0;
                std::fprintf(q, "# %s, %s: modelled inflow, computed answer: %d frozen waves, w %.4g m/s and integral length %.4g m of the input, the same everywhere, seed %d; "
                                "waves longer than %.3g m, with %.0f %% of w^2\n"
                                "# %s, %s: the signal between the tones, up to %.4g Hz (%.3g blade rates)%s; %.1f revolutions: error of a third octave about %.1f dB at the blade rate, "
                                "less above. If the body moves, what that changes in the sound is in it too\n",
                             s->name.c_str(), panels, u->waves(), u->velocity(), u->length(), s->p->settings().turbulence->seed, u->shortest(), 100.0*u->resolved(),
                             s->name.c_str(), panels, s->p->turbulence_top(), s->p->turbulence_top()/s->f, has(*s, strips) ? "; in the total up to there, 'turbulence' above" : "",
                             T*s->p->settings().n, T > 0.0 ? 4.34/std::sqrt(0.23*s->f*T) : 0.0);
            }
            if(s->strips.empty()) continue;
            const sound_strip *at = &s->strips.back().s[0];
            for(const sound_strip &a : s->strips.back().s) if(std::fabs(a.place - 0.7) < std::fabs(at->place - 0.7)) at = &a;
            sound_strip outer = *at;
            outer.vortex = vortex(i);
            if(has(*s, sheet) && has(*s, vortices))
                std::fprintf(q, "# %s: in the total only the larger one of '%s' and '%s' in every cell: the formula of the sheet is through levels of whole propellers with their vortices\n",
                             s->name.c_str(), sheet, vortices);
            for(const auto &k : s->model)
            {
                std::fprintf(q, "# %s, %s: %s\n", s->name.c_str(), k->name().c_str(), k->note(k->of_vortex() ? outer : *at, s->f, s->p->flow().J()*s->p->flow().rate()*s->p->flow().geometry().D, swept(i)).c_str());
                if(!k->of_layer()) continue;
                // parts of the wetted area of both sides, over the times that are kept
                double all = 0.0, on = 0.0, off = 0.0;
                for(const sound_strips &a : s->strips) for(const sound_strip &b : a.s) for(const sound_layer &l : b.layer)
                {
                    const double A = b.chord*b.span;
                    all += A;
                    if(l.U > 0.0) on += A;
                    if(l.separated) off += A;
                }
                std::fprintf(q, "# %s, %s: turbulent layers on %.0f %% of the area of the blades, on %.0f %% separated ahead of the trailing edge (their last values before it are used)\n",
                             s->name.c_str(), k->name().c_str(), 100.0*on/all, 100.0*off/all);
            }
            std::fprintf(q, "# %s: resolved tones up to %.4g Hz (harmonic %d of the blade rate): there are more above, they are not in it\n", s->name.c_str(), s->nh*s->f, s->nh);
        }
    }
    std::fprintf(f, "# third octaves; mean squares are added, never levels; -inf: none in the band. tones: resolved, sound_tones%s.dat\n# observer propeller fc[Hz] from to", label_.c_str());
    std::fprintf(g, "# mean over %d cells per third octave\n# observer propeller f[Hz]", cells);
    for(const std::string &k : kinds) {std::fprintf(f, " %s[Pa^2] level[dB]", k.c_str()); std::fprintf(g, " %s[Pa^2/Hz] level[dB]", k.c_str());}
    std::fprintf(f, " tones[Pa^2] level[dB] total[Pa^2] level[dB]\n");
    std::fprintf(g, "\n");

    const size_t nb = bands.size(), nk = kinds.size();
    using table = std::vector<std::vector<double>>;             // mechanism x cell
    for(int o = 0; o < observers(); ++o)
    {
        if(obs_[o].arc) continue;
        table all(nk, std::vector<double>(edges.size() - 1, 0.0));
        std::vector<double> every(edges.size() - 1, 0.0);       // of the total
        std::vector<sound_tone> tones, common;
        int found = 0, with = 0;
        auto print = [&](const std::string &name, const table &S, const std::vector<double> &W, const std::vector<sound_tone> &c)
        {
            double sb = 0.0, st = 0.0;
            for(size_t b = 0; b < nb; ++b)
            {
                std::fprintf(f, "%s %s %.6g %.6g %.6g", obs_[o].name.c_str(), name.c_str(), bands[b].fc, bands[b].f0, bands[b].f1);
                double sum = 0.0, t = 0.0;
                for(const auto &k : S)
                {
                    double q = 0.0;
                    for(size_t i = b*cells; i < (b + 1)*cells; ++i) q += k[i]*(edges[i + 1] - edges[i]);
                    std::fprintf(f, " %.6e %.3f", q, sound_level(q, s_.pref));
                }
                for(size_t i = b*cells; i < (b + 1)*cells; ++i) sum += W[i]*(edges[i + 1] - edges[i]);
                for(const sound_tone &a : c) if(a.f >= bands[b].f0 && a.f < bands[b].f1) t += a.mean_square();
                std::fprintf(f, " %.6e %.3f %.6e %.3f\n", t, sound_level(t, s_.pref), sum + t, sound_level(sum + t, s_.pref));
                sb += sum;
                st += t;
            }
            for(size_t i = 0; i + 1 < edges.size(); ++i)
            {
                std::fprintf(g, "%s %s %.6g", obs_[o].name.c_str(), name.c_str(), std::sqrt(edges[i]*edges[i + 1]));
                for(const auto &k : S) std::fprintf(g, " %.6e %.3f", k[i], sound_level(k[i], s_.pref));
                std::fprintf(g, "\n");
            }
            if(!msg) return;
            char l[240];
            std::snprintf(l, sizeof(l), "sound: %s: broadband %.1f dB re %g Pa from %s (%s, %.4g to %.4g Hz), tones %.1f dB, together %.1f dB", obs_[o].name.c_str(), sound_level(sb, s_.pref),
                          s_.pref, name.c_str(), empirical ? "models, cavitation empirical" : "modelled", edges.front(), edges.back(), sound_level(st, s_.pref), sound_level(sb + st, s_.pref));
            *msg << l << std::endl;
        };
        for(const tone_sum &q : sums) if(q.o == o)
        {
            if(q.i == propellers()) {common = q.c; continue;}
            const source &s = *src_[q.i];
            ++found;
            tones.insert(tones.end(), q.c.begin(), q.c.end());
            const bool u = !s.body && s.p->turbulence() != nullptr;
            if(s.model.empty() && !u) continue;
            table S(nk, std::vector<double>(edges.size() - 1, 0.0));
            std::vector<double> W(edges.size() - 1, 0.0);
            bool heard = true;
            size_t own = 0;                                     // cells that the panels resolve
            if(u)
            {
                const sound_density d = between_tones(o, q.i);
                if(d.S.empty())
                {
                    if(msg) *msg << "sound: WARNING " << obs_[o].name << ": less than 4 revolutions of " << s.name << " in the time of the tones, no " << panels << std::endl;
                }
                else
                {
                    while(own + 1 < edges.size() && edges[own + 1] <= s.p->turbulence_top()*(1.0 + 1e-9)) ++own;
                    for(size_t i = 0; i < own; ++i) S[0][i] = W[i] = sound_mean_square(d, edges[i], edges[i + 1])/(edges[i + 1] - edges[i]);
                }
            }
            for(size_t k = 0; k < s.model.size(); ++k)
            {
                const size_t c = (size_t)(std::find(kinds.begin(), kinds.end(), s.model[k]->name()) - kinds.begin());
                const std::vector<double> d = broadband(o, q.i, (int)k, q.t0, q.t1, edges);
                if(d.empty()) {heard = false; break;}
                S[c] = d;
                // sheet and vortex: the second of them adds only what it has more than the first one
                const std::string n = s.model[k]->name(), other = n == sheet ? vortices : n == vortices ? sheet : "";
                const std::vector<double> *had = nullptr;
                for(size_t j = 0; j < k; ++j) if(s.model[j]->name() == other) had = &S[(size_t)(std::find(kinds.begin(), kinds.end(), other) - kinds.begin())];
                for(size_t i = n == strips ? own : 0; i < d.size(); ++i) W[i] += had ? std::max(0.0, d[i] - (*had)[i]) : d[i];
            }
            if(!heard)
            {
                if(msg) *msg << "sound: " << obs_[o].name << ": no broadband sound of " << s.name << " in the time of the tones" << std::endl;
                continue;
            }
            ++with;
            for(size_t i = 0; i < W.size(); ++i) {every[i] += W[i]; for(size_t k = 0; k < nk; ++k) all[k][i] += S[k][i];}
            print(s.name, S, W, q.c);
        }
        // tones of the same blade rate are added with their phases, others as mean squares
        if(propellers() > 1 && found == propellers() && with) print("all", all, every, common.empty() ? tones : common);
    }
    std::fclose(f);
    std::fclose(g);
    if(msg) *msg << "sound: " << file << ", sound_broadband_density" << label_ << ".dat" << std::endl;
}

void sound_output::write_directivity(const std::string &dir, std::ostream *msg)
{
    const std::string file = dir + "/sound_directivity" + label_ + ".dat";
    FILE *f = std::fopen(file.c_str(), "w");
    if(!f) throw std::runtime_error("cannot write " + file);
    const int np = cavity() ? 3 : 2;
    int most = 1;
    for(const auto &s : src_) most = std::max(most, s->nh);
    std::fprintf(f, "# REEF3D::CORAL directivity of the resolved tones of propellers on arcs of observers: levels [dB re %g Pa], of thickness, loading%s and their sum over all\n"
                    "# harmonics, then of the sum per harmonic; -inf: not resolved for this propeller. Points above the free surface are left out\n"
                    "# arc propeller angle[deg] sum thickness loading%s", s_.pref, np > 2 ? ", cavity" : "", np > 2 ? " cavity" : "");
    for(int h = 1; h <= most; ++h) std::fprintf(f, " harmonic_%d", h);
    std::fprintf(f, "\n");
    for(const arc &c : arc_)
        for(int i = 0; i < propellers() + (one_rate() ? 1 : 0); ++i)
        {
            const bool all = i == propellers();
            const source &s = *src_[all ? 0 : i];
            const std::string name = all ? "all" : s.name;
            double from = s.from, low = 1e300, high = -1e300, at_low = 0.0, at_high = 0.0;
            int nh = s.nh;
            if(all) for(const auto &q : src_) {from = std::max(from, q->from); nh = std::min(nh, q->nh);}
            for(const auto &[o, angle] : c.at)
            {
                std::vector<sound_tone> sum;
                double part[3] = {0.0, 0.0, 0.0}, total = 0.0;
                for(int q = 0; q < np; ++q)
                {
                    double t0;
                    std::vector<double> p;
                    if(!signal(o, all ? -1 : i, q, t0, p)) break;
                    const std::vector<sound_tone> a = tones(p, t0, from, s, nh);
                    if(a.empty()) break;
                    if(q == 0) sum = a;
                    for(int h = 1; h <= nh; ++h)
                    {
                        part[q] += a[h].mean_square();
                        if(q > 0) {sum[h].a += a[h].a; sum[h].b += a[h].b;}
                    }
                }
                if(sum.empty()) continue;                       // not a revolution yet
                for(int h = 1; h <= nh; ++h) total += sum[h].mean_square();
                const double L = sound_level(total, s_.pref);
                std::fprintf(f, "%s %s %.6g %.3f", c.name.c_str(), name.c_str(), angle, L);
                for(int q = 0; q < np; ++q) std::fprintf(f, " %.3f", sound_level(part[q], s_.pref));
                for(int h = 1; h <= most; ++h) std::fprintf(f, " %.3f", sound_level(h <= nh ? sum[h].mean_square() : 0.0, s_.pref));
                std::fprintf(f, "\n");
                if(L < low) {low = L; at_low = angle;}
                if(L > high) {high = L; at_high = angle;}
            }
            if(!msg) continue;
            char l[200];
            if(high < low) std::snprintf(l, sizeof(l), "sound: arc %s: less than a revolution of %s has arrived", c.name.c_str(), name.c_str());
            else std::snprintf(l, sizeof(l), "sound: arc %s: tones of %s from %.1f dB re %g Pa at %.4g deg to %.1f dB at %.4g deg", c.name.c_str(), name.c_str(), low, s_.pref, at_low, high, at_high);
            *msg << l << std::endl;
        }
    std::fclose(f);
    if(msg) *msg << "sound: " << file << std::endl;
}

void sound_output::write_hull(const std::string &dir, const std::vector<tone_sum> &sums, std::ostream *msg)
{
    const bool sum = one_rate();
    int most = 1;
    for(const auto &s : src_) most = std::max(most, s->nh);
    // [propeller, last: all][harmonic][observer]
    std::vector<std::vector<std::vector<std::complex<double>>>> from(propellers() + sum);
    for(int i = 0; i < propellers(); ++i)
        for(int h = 1; h <= src_[i]->nh; ++h) from[i].push_back({});
    // one solver per frequency for all sources of that rate
    for(int i = 0; i < propellers(); ++i)
    {
        const sound_harmonics *in = src_[i]->at_hull.get();
        if(!in || in->turns() < 1)
        {
            if(msg) *msg << "sound: less than a revolution of " << src_[i]->name << " after t = " << src_[i]->from << " s, no sound from the hull" << std::endl;
            return;
        }
    }
    std::vector<char> hears(obs_.size());
    parallel_for(observers(), [&](int o) {hears[o] = hears_hull(o);});
    std::vector<Vec3> x;
    for(const observer &o : obs_) x.push_back(o.x);
    for(int i = 0; i < propellers(); ++i)
        for(int h = 1; h <= src_[i]->nh; ++h)
        {
            if(!from[i][h - 1].empty()) continue;
            const double k = src_[i]->at_hull->wave_number(h);
            const sound_scatter solver(hull_, k);
            for(int q = i; q < propellers(); ++q)
            {
                const sound_harmonics &in = *src_[q]->at_hull;
                if(h > src_[q]->nh || std::fabs(in.wave_number(h) - k) > 1e-9*k) continue;
                const std::vector<std::complex<double>> back = solver.at(in, h, x);
                const sound_vector hidden = src_[q]->hidden->pressure(h);
                std::vector<std::complex<double>> &a = from[q][h - 1];
                a.assign(obs_.size(), 0.0);
                for(int o = 0; o < observers(); ++o) if(hears[o]) a[o] = in.stream(h, obs_[o].x)*(back[o] + hidden(o));
            }
        }
    if(sum)
    {
        int nh = most;
        for(const auto &s : src_) nh = std::min(nh, s->nh);
        for(int h = 0; h < nh; ++h)
        {
            from.back().push_back(from[0][h]);
            for(int i = 1; i < propellers(); ++i) for(int o = 0; o < observers(); ++o) from.back()[h][o] += from[i][h][o];
        }
    }
    double top = 0.0;
    for(const auto &s : src_) top = std::max(top, s->nh*s->f);
    const double per_wave = s_.c0/(top*hull_->longest()), deg = 180.0/M_PI;
    char note[300];
    std::snprintf(note, sizeof(note), "%d panels, the largest %.3g m: %.3g per wave length at the highest frequency, %.4g Hz%s", hull_->size(), hull_->longest(), per_wave, top, per_wave < 12.0 ? " (WARNING: 12 are needed for 0.5 dB)" : "");
    const std::string file = dir + "/sound_hull" + label_ + ".dat", file2 = dir + "/sound_hull_directivity" + label_ + ".dat";
    FILE *f = std::fopen(file.c_str(), "w");
    if(!f) throw std::runtime_error("cannot write " + file);
    std::fprintf(f, "# REEF3D::CORAL tones of propellers with the sound that the rigid hull throws back: %s\n"
                    "# p = amplitude cos(2 pi f t + phase), level re %g Pa; without: as in sound_tones%s.dat; the pressures are added, not the levels\n"
                    "# observer propeller harmonic f[Hz] without[Pa] phase[deg] hull[Pa] phase[deg] with[Pa] phase[deg] level[dB] change[dB]\n", note, s_.pref, label_.c_str());
    for(const tone_sum &a : sums)
    {
        const std::string name = a.i == propellers() ? "all" : src_[a.i]->name;
        if(!hears[a.o])
        {
            if(msg) *msg << "sound: " << obs_[a.o].name << ((obs_[a.o].v - hull_v_).norm() < 1e-6*s_.c0 ? " is inside the hull" : " does not go with the ship") << ", no sound from the hull there" << std::endl;
            continue;
        }
        double before = 0.0, after = 0.0;
        for(int h = 1; h <= (int)a.c.size(); ++h)
        {
            const sound_tone &p = a.c[h - 1];
            sound_tone q, w = p;
            q.f = p.f;
            q.a = from[a.i][h - 1][a.o].real();
            q.b = -from[a.i][h - 1][a.o].imag();
            w.a += q.a;
            w.b += q.b;
            before += p.mean_square();
            after += w.mean_square();
            std::fprintf(f, "%s %s %d %.6g %.6e %.2f %.6e %.2f %.6e %.2f %.3f %+.3f\n", obs_[a.o].name.c_str(), name.c_str(), h, p.f, p.amplitude(), deg*p.phase(), q.amplitude(), deg*q.phase(),
                         w.amplitude(), deg*w.phase(), sound_level(w.mean_square(), s_.pref), sound_level(w.mean_square(), 1.0) - sound_level(p.mean_square(), 1.0));
        }
        char l[200];
        std::snprintf(l, sizeof(l), "sound: %s: with the hull %.1f dB from %s, %+.1f dB", obs_[a.o].name.c_str(), sound_level(after, s_.pref), name.c_str(), sound_level(after, 1.0) - sound_level(before, 1.0));
        if(msg) *msg << l << std::endl;
    }
    std::fclose(f);
    if(msg)
    {
        for(const auto &s : src_)
            if(s->hides > 0.01) *msg << "sound: " << (int)std::lround(100.0*s->hides) << " % of the panels of " << s->name << " are inside the hull and not heard with it" << std::endl;
        for(const auto &s : src_)
            if(s->close) *msg << "sound: " << s->close << " panels of the blades of " << s->name << " are closer to the hull than the size of its panels: it has to be round there and its panels at equal angles"
                                 " about the shaft, or the steady load sounds at the blade rate (coral/io/README.md)" << std::endl;
        for(const auto &s : src_)
            if(!s->body && s->drift > 0.02*s->p->flow().geometry().tip_radius())
                *msg << "sound: WARNING: " << s->name << " moved by " << s->drift << " m relative to the hull, which keeps its velocity: the sound from the hull is wrong" << std::endl;
        *msg << "sound: hull, " << note << "\nsound: " << file << std::endl;
    }
    if(arc_.empty()) return;
    f = std::fopen(file2.c_str(), "w");
    if(!f) throw std::runtime_error("cannot write " + file2);
    std::fprintf(f, "# REEF3D::CORAL directivity of the tones of propellers with the sound that the rigid hull throws back: %s\n"
                    "# levels [dB re %g Pa] over all harmonics without the hull (as in sound_directivity%s.dat) and with it, then of every harmonic without and with it; -inf: not resolved\n"
                    "# arc propeller angle[deg] without with", note, s_.pref, label_.c_str());
    for(int h = 1; h <= most; ++h) std::fprintf(f, " without_%d with_%d", h, h);
    std::fprintf(f, "\n");
    for(const arc &c : arc_)
        for(int i = 0; i < propellers() + sum; ++i)
        {
            const bool all = i == propellers();
            double start = src_[all ? 0 : i]->from;
            if(all) for(const auto &q : src_) start = std::max(start, q->from);
            const int nh = (int)from[i].size();
            for(const auto &[o, angle] : c.at)
            {
                double t0, before = 0.0, after = 0.0;
                std::vector<double> p, L;
                if(!hears[o] || !signal(o, all ? -1 : i, -1, t0, p)) continue;
                const std::vector<sound_tone> a = tones(p, t0, start, *src_[all ? 0 : i], nh);
                if(a.empty()) continue;
                for(int h = 1; h <= most; ++h)
                {
                    double x = 0.0, y = 0.0;
                    if(h <= nh)
                    {
                        sound_tone w = a[h];
                        w.a += from[i][h - 1][o].real();
                        w.b -= from[i][h - 1][o].imag();
                        x = a[h].mean_square();
                        y = w.mean_square();
                    }
                    before += x;
                    after += y;
                    L.push_back(sound_level(x, s_.pref));
                    L.push_back(sound_level(y, s_.pref));
                }
                std::fprintf(f, "%s %s %.6g %.3f %.3f", c.name.c_str(), all ? "all" : src_[i]->name.c_str(), angle, sound_level(before, s_.pref), sound_level(after, s_.pref));
                for(double x : L) std::fprintf(f, " %.3f", x);
                std::fprintf(f, "\n");
            }
        }
    std::fclose(f);
    if(msg) *msg << "sound: " << file2 << std::endl;
}

void sound_output::write_permeable(const std::string &dir, std::ostream *msg)
{
    const std::string file = dir + "/sound_permeable" + label_ + ".dat";
    FILE *f = std::fopen(file.c_str(), "w");
    if(!f) throw std::runtime_error("cannot write " + file);
    std::fprintf(f, "# REEF3D::CORAL sound of the permeable surfaces, each a total of its own (the blades are inside: do not add them), and of the blades alone\n"
                    "# p = amplitude cos(2 pi f t + phase), level re %g Pa; harmonics with at least 7 evaluations of the surface per period\n"
                    "# difference: permeable - blades, share: its amplitude over that of the blades. The quadrupoles inside the surface and what the model does wrong there\n"
                    "# observer surface propeller harmonic f[Hz] permeable[Pa] phase[deg] level[dB] blades[Pa] phase[deg] level[dB] difference[Pa] phase[deg] share[%%]\n", s_.pref);
    const double deg = 180.0/M_PI;
    for(int o = 0; o < observers(); ++o)
    {
        if(obs_[o].arc) continue;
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
            {
                sound_tone d = a[h];
                d.a -= c[h].a;
                d.b -= c[h].b;
                std::fprintf(f, "%s %s %s %d %.6g %.6e %.2f %.3f %.6e %.2f %.3f %.6e %.2f %.2f\n", obs_[o].name.c_str(), s.name.c_str(), s.p->name().c_str(), h, a[h].f, a[h].amplitude(),
                             deg*a[h].phase(), sound_level(a[h].mean_square(), s_.pref), c[h].amplitude(), deg*c[h].phase(), sound_level(c[h].mean_square(), s_.pref), d.amplitude(),
                             deg*d.phase(), c[h].amplitude() > 0.0 ? 100.0*d.amplitude()/c[h].amplitude() : 0.0);
            }
        }
    }
    std::fclose(f);
    if(msg) *msg << "sound: " << file << ", sound_<observer>_<surface>" << label_ << ".dat" << std::endl;
}

}
