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
#include"coral/io/coral_hull_pressure.h"
#include"coral/core/coral_model.h"
#include"coral/core/coral_parallel.h"
#include"coral/core/coral_state.h"
#include<algorithm>
#include<cmath>
#include<cstdio>
#include<stdexcept>

namespace coral
{

hull_pressure::hull_pressure(const panel_mesh &hull, prop_load &prop, double rho, const hull_pressure_settings &s)
    : prop_(prop), rho_(rho), s_(s), hull_(hull, !s.deep)
{
    const int st = prop_.settings().flow.steps, Z = prop_.flow().geometry().blades;
    nh_ = std::min(s_.harmonics, st/(10*Z));
    if(s_.turns == 0) s_.turns = (int)std::ceil(prop_.flow().settled() - 1e-9);
    if(s_.harmonics < 1 || s_.turns < 1) throw std::runtime_error("harmonics and turns: 1 or more");
    if(nh_ < 1) throw std::runtime_error("steps of the propeller: " + std::to_string(10*Z) + " or more per revolution for its blade rate");
    if(!(s_.reach > 1.0)) throw std::runtime_error("reach: more than 1, over the radius of the propeller");
    if(prop_.settings().turbulence) throw std::runtime_error("a propeller with turbulence has no steady harmonics");
    passage_ = st%Z ? st : st/Z;                                // a blade passage of whole steps, or the revolution
    // 6 looks or more per period of the highest harmonic, and 24 per blade passage: near the blades there are more harmonics than those asked for
    const int looks = std::max(6*nh_, 24)*(st%Z ? Z : 1);
    for(every_ = passage_/looks; every_ > 1 && passage_%every_; --every_) {}
    every_ = std::max(every_, 1);
    if(!s_.deep) fast_ = std::make_unique<hull_dipoles>(hull);
    prop_.after.push_back([this] {step();});
}

void hull_pressure::initialize(const model &m, double)
{
    msg_ = m.msg;
    if(early() && msg_) *msg_ << name() << ": " << s_.turns << " turns are less than the " << prop_.flow().settled() << " that fill the slipstream (wake_length + 1): the pressures far from the propeller "
                              << "and the force on the hull are those of the start" << std::endl;
    steps_ = 0;
    done_ = false;
    at_ = place(hull_, prop_, name());
    const int n = hull_.size();
    const rigid_body &b = m.body(prop_.settings().body);
    stream_ = prop_.water() - b.point_velocity(b.to_body(at_.o));       // also across the shaft
    // the flow about the hull does not rise the water: with a mirror
    V0_.assign(n, stream_);
    const std::vector<Vec3> v = hull_.on_hull(hull_.sources(V0_));
    for(int i = 0; i < n; ++i) V0_[i] += v[i];
    near_.clear();
    const double R = prop_.flow().geometry().tip_radius();
    for(int i = 0; i < n; ++i) if(at_.in[i] == 0.0 && at_.X[i].norm() < s_.reach*R) near_.push_back(i);
    if(near_.empty()) throw std::runtime_error(name() + ": no part of the hull within the reach of the propeller");
    off_the_hub();
    sum_.assign(near_.size()*nh_*16, 0.0);
    p_.clear();
    q_.clear();
}

// the boss of a ship and the hub of the propeller's model, which goes on upstream inside it, can be one surface. On it the flow of the hub's flat panels jumps from the water to the
// inside of the hub; as much as one of these panels is wide away from it, it does not any more
void hull_pressure::off_the_hub()
{
    const prop_geometry &g = prop_.flow().geometry();
    const double w = 1.5*2.0*M_PI*g.root_radius()/(g.blades*prop_.settings().flow.nh);          // the longest panels of the hub
    out_.assign(hull_.size(), 0.0);
    for(int i = 0; i < hull_.size(); ++i)
    {
        const Vec3 &X = at_.X[i];
        const double r = std::hypot(X.y(), X.z()), rh = g.hub_radius(X.x());
        if(rh > 0.0 && r > 0.0 && r < rh + w) out_[i] = (rh + w)/r;
    }
}

void hull_pressure::step()
{
    const long last = (long)s_.turns*prop_.settings().flow.steps;
    ++steps_;
    if(done_ || steps_ <= last - passage_) return;
    if((last - steps_)%every_ == 0) look();
    if(steps_ < last) return;
    solve();
    done_ = true;
    if(!s_.file.empty()) write();
}

void hull_pressure::look()
{
    const double w = 2.0*M_PI*prop_.blade_rate(), t = prop_.time();
    const double f0 = 2.0*every_/passage_;
    const MatX wake = prop_.flow().faded_wake();
    parallel_for((int)near_.size(), [&](int k)
    {
        const int i = near_[k];
        double f[8] = {0.0};
        for(int j = 0; j < (s_.deep ? 1 : 2); ++j)
        {
            Vec3 X = j ? at_.Y[i] : at_.X[i], v;
            if(!j && out_[i] > 0.0)
            {
                // no water through the hub
                const Vec3 e = Vec3(0.0, X.y(), X.z()).normalized();
                X = Vec3(X.x(), out_[i]*X.y(), out_[i]*X.z());
                v = prop_.flow().velocity(X, 0.0, 0.0, true, &wake);
                v -= v.dot(e)*e;
            }
            else v = prop_.flow().velocity(X, 0.0, 0.0, true, &wake);
            v = prop_.turned(v);
            if(j) v = -below(v);
            f[4*j] = (j ? -1.0 : 1.0)*prop_.flow().potential(X, &wake);
            for(int c = 0; c < 3; ++c) f[4*j + 1 + c] = v(c);
        }
        for(int h = 0; h < nh_; ++h)
        {
            const double a = f0*std::cos((h + 1)*w*t), b = f0*std::sin((h + 1)*w*t);
            double *s = &sum_[((size_t)h*near_.size() + k)*16];
            for(int c = 0; c < 8; ++c) {s[c] += a*f[c]; s[8 + c] += b*f[c];}
        }
    });
}

void hull_pressure::solve()
{
    const int n = hull_.size(), m = (int)near_.size();
    p_.assign(nh_, std::vector<cd>(n, 0.0));
    q_ = p_;
    for(int h = 0; h < nh_; ++h)
    {
        const double w = 2.0*M_PI*prop_.blade_rate()*(h + 1);
        // f = a cos wt + b sin wt = Re((a - i b) exp(i w t))
        auto part = [&](int c, double phi, const Vec3 &v, const Vec3 &V) {const cd F = c ? cd(0.0, -1.0) : cd(1.0, 0.0); return -rho_*(cd(0.0, w)*phi + V.dot(v))*F;};
        for(int c = 0; c < 2; ++c)
        {
            std::vector<double> phi(n, 0.0);
            std::vector<Vec3> v(n, Vec3::Zero());
            for(int k = 0; k < m; ++k)
            {
                const double *s = &sum_[((size_t)h*m + k)*16 + 8*c];
                const Vec3 a(s[1], s[2], s[3]), b(s[5], s[6], s[7]);
                phi[near_[k]] = s[0] + s[4];
                v[near_[k]] = a + b;
                q_[h][near_[k]] += part(c, s[0], a, stream_);
            }
            // what the hull adds: 'deep' from sources
            hull_dipoles::flow f;
            VecX s;
            if(fast_) f = fast_->answer(v);
            else s = hull_.sources(v);
            parallel_for(n, [&](int i)
            {
                if(at_.in[i] > 0.0) return;
                const Vec3 &x = hull_.at(i).c;
                p_[h][i] += part(c, phi[i] + (fast_ ? f.phi(i) : hull_.potential(s, x, i)), v[i] + (fast_ ? f.v[i] : hull_.velocity(s, x, i)), V0_[i]);
            });
        }
    }
}

Eigen::Vector3cd hull_pressure::force(int h) const
{
    Eigen::Vector3cd F = Eigen::Vector3cd::Zero();
    for(int i = 0; i < hull_.size(); ++i) F -= p_[h-1][i]*hull_.at(i).area*hull_.at(i).n.cast<cd>();
    return F;
}

void hull_pressure::write() const
{
    const std::string file = s_.file + ".dat";
    std::FILE *f = std::fopen(file.c_str(), "w");
    if(!f) throw std::runtime_error(name() + ": cannot write " + file);
    const double deg = 180.0/M_PI, n = prop_.settings().n;
    std::fprintf(f, "# REEF3D::CORAL %s: pressures on the hull, blade passage up to t = %g s (%d revolutions), %s\n", name().c_str(), prop_.time(), s_.turns,
                 s_.deep ? "no water plane" : "potential 0 on the water plane");
    std::string head;
    if(early()) head = "# the slipstream was not full yet: far from the propeller, and for the force, take more turns\n";
    for(int h = 1; h <= nh_; ++h)
    {
        int k = 0;
        for(int i = 0; i < hull_.size(); ++i) if(std::abs(p_[h-1][i]) > std::abs(p_[h-1][k])) k = i;
        const Vec3 &x = hull_.at(k).c;
        const Eigen::Vector3cd F = force(h);
        const double free = std::abs(q_[h-1][k]);
        char l[400];
        std::snprintf(l, sizeof(l), "harmonic %d, %.4g Hz: largest amplitude %.6g Pa at %.6g %.6g %.6g (%.3f of the propeller alone); force on the hull %.6g %.6g %.6g N, phases %.1f %.1f %.1f",
                      h, h*prop_.blade_rate(), std::abs(p_[h-1][k]), x.x(), x.y(), x.z(), free > 0.0 ? std::abs(p_[h-1][k])/free : 0.0, std::abs(F(0)), std::abs(F(1)), std::abs(F(2)),
                      deg*std::arg(F(0)), deg*std::arg(F(1)), deg*std::arg(F(2)));
        std::string line = l;
        // next to the roots of the blades, on the end of the boss, the pressure is that of the panels there: also the largest one farther out than the tips
        const double R = prop_.flow().geometry().tip_radius();
        int o = -1;
        for(int i = 0; i < hull_.size(); ++i) if(std::hypot(at_.X[i].y(), at_.X[i].z()) > R && (o < 0 || std::abs(p_[h-1][i]) > std::abs(p_[h-1][o]))) o = i;
        if(o >= 0 && o != k)
        {
            const Vec3 &y = hull_.at(o).c;
            const double alone = std::abs(q_[h-1][o]);
            std::snprintf(l, sizeof(l), "; outside the radius of the propeller %.6g Pa at %.6g %.6g %.6g (%.3f)", std::abs(p_[h-1][o]), y.x(), y.y(), y.z(), alone > 0.0 ? std::abs(p_[h-1][o])/alone : 0.0);
            line += l;
        }
        head += "# " + line + "\n";
        if(msg_) *msg_ << name() << ": " << line << std::endl;
    }
    std::fprintf(f, "%s# rho n^2 D^2 %g Pa\n# x y z  nx ny nz  area", head.c_str(), rho_*n*n*std::pow(prop_.flow().geometry().D, 2));
    for(int h = 1; h <= nh_; ++h) std::fprintf(f, "  p%d[Pa] phase%d[deg] alone%d[Pa]", h, h, h);
    std::fprintf(f, "\n");
    std::vector<panel> v;
    std::vector<panel_field> field;
    for(int h = 1; h <= nh_; ++h) for(const char *q : {"_amplitude", "_phase", "_factor"}) field.push_back({"p" + std::to_string(h) + q, 1, {}});
    for(int i = 0; i < hull_.size(); ++i)
    {
        const panel &q = hull_.at(i);
        v.push_back(q);
        std::fprintf(f, "%.6g %.6g %.6g  %.5f %.5f %.5f  %.6g", q.c.x(), q.c.y(), q.c.z(), q.n.x(), q.n.y(), q.n.z(), q.area);
        for(int h = 0; h < nh_; ++h)
        {
            const double a = std::abs(p_[h][i]), b = std::abs(q_[h][i]);
            std::fprintf(f, "  %.6e %.2f %.6e", a, deg*std::arg(p_[h][i]), b);
            field[3*h].v.push_back(a);
            field[3*h + 1].v.push_back(deg*std::arg(p_[h][i]));
            field[3*h + 2].v.push_back(b > 0.0 ? a/b : 0.0);
        }
        std::fprintf(f, "\n");
    }
    std::fclose(f);
    write_panel_fields(s_.file + ".vtk", "REEF3D::CORAL " + name() + " [Pa, deg]", v, field);
    if(msg_) *msg_ << name() << ": " << file << ", .vtk" << std::endl;
}

void hull_pressure::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.i(steps_); o.i(done_); o.m(at_.o); o.m(at_.A);
    o.vd(sum_);
}

bool hull_pressure::load_state(const std::vector<double> &v, size_t &k)
{
    state_in o{v, k};
    int done = 0;
    Vec3 at = Vec3::Zero();
    Mat3 A = Mat3::Identity();
    o.i(steps_); o.i(done); o.m(at); o.m(A);
    std::vector<double> s;
    o.vd(s);
    k = o.k;
    if(!o.ok || s.size() != sum_.size()) return false;
    done_ = done;
    sum_ = s;
    // the hull is where the first run had it, not where the ship is now
    at_.o = at;
    at_.A = A;
    for(int i = 0; i < hull_.size(); ++i) {at_.X[i] = A.transpose()*(hull_.at(i).c - at); at_.Y[i] = A.transpose()*(below(hull_.at(i).c) - at);}
    off_the_hub();
    return true;
}

}
