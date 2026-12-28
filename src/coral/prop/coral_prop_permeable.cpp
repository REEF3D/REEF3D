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

#include"coral/prop/coral_prop_permeable.h"
#include"coral/core/coral_parallel.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>
#include<string>

namespace coral
{

prop_permeable::prop_permeable(const propeller &p, const prop_permeable_settings &s) : s_(s)
{
    auto fail = [](const std::string &why) {throw std::runtime_error("permeable surface: " + why);};
    const double R = p.geometry().tip_radius();
    const int steps = p.settings().steps;
    Z_ = p.geometry().blades;
    if(!(s_.spacing > 0.0) || s_.caps < 1 || !(s_.core > 0.0)) fail("spacing and core > 0, at least 1 cap");
    // the propeller must be inside
    double x0 = 1e300, x1 = -1e300;
    for(const prop_panel &q : p.flow().panel()) for(const Vec3 &c : q.q) {x0 = std::min(x0, c(0)/R); x1 = std::max(x1, c(0)/R);}
    if(std::isnan(s_.from)) s_.from = x0 - std::max(0.3, 2.0*s_.spacing);
    if(!(s_.radius > 1.0 + s_.spacing) || !(s_.from < x0 - s_.spacing) || !(s_.to > x1 + s_.spacing))
        fail("the propeller with its hub, x/R " + std::to_string(x0) + " to " + std::to_string(x1) + ", must be inside, farther from it than the spacing");
    if(s_.points == 0) for(int k = Z_; k <= 60; k += Z_) if(steps%k == 0) s_.points = k;
    np_ = s_.points;
    if(np_ < 8 || steps%np_ || np_%Z_) fail("points per ring: a divisor of the " + std::to_string(steps) + " steps per revolution and a multiple of the " + std::to_string(Z_)
                                            + " blades, at least 8" + (steps%Z_ ? "; take a multiple of the blades for the steps" : ""));
    every_ = steps/np_;

    // one wave length of the blade rate, by the pitch of the wake at 0.7 R
    int j = 0;
    const prop_grid &b = p.flow().blade();
    while(j < b.nj && std::hypot(b.at(0, j)(1), b.at(0, j)(2)) < 0.7*R) ++j;
    const double wave = p.wake_pitch(j)*2.0/Z_, gap = wave/s_.caps;
    auto side = [&](double a, double e, double w)
    {
        const int n = std::max(1, (int)std::lround((e - a)/s_.spacing));
        for(int i = 0; i < n; ++i) ring_.push_back({R*(a + (e - a)*(i + 0.5)/n), R*s_.radius, w*2.0*M_PI*s_.radius*(e - a)/n*R*R/np_, 0});
    };
    auto end = [&](double x, int dir, double w)
    {
        const int n = std::max(4, (int)std::lround(s_.radius/s_.spacing));
        for(int i = 0; i < n; ++i)
        {
            const double a = s_.radius*i/n, e = s_.radius*(i + 1)/n;
            ring_.push_back({R*x, R*std::sqrt(0.5*(a*a + e*e)), w*M_PI*(e*e - a*a)*R*R/np_, dir});
        }
    };
    end(s_.from, -1, 1.0);
    side(s_.from, s_.to, 1.0);
    for(int i = 0; i < s_.caps; ++i)
    {
        if(i) side(s_.to + gap*(i - 1), s_.to + gap*i, 1.0 - (double)i/s_.caps);
        end(s_.to + gap*i, 1, 1.0/s_.caps);
    }
    prepare(p);
}

void prop_permeable::prepare(const propeller &p)
{
    const prop_bem &b = p.flow();
    const prop_grid &w = b.wake();
    nq_ = b.strengths();
    if(C_[0].cols() == nq_ && w.x.size() == wake_.x.size())
    {
        double d = 0.0;
        for(size_t i = 0; i < w.x.size(); ++i) d = std::max(d, (w.x[i] - wake_.x[i]).cwiseAbs().maxCoeff());
        if(d < 1e-12*p.geometry().D) return;
    }
    wake_ = w;
    for(auto &c : C_) c.resize(panels(), nq_);
    const double core = s_.core*p.geometry().tip_radius();
    parallel_for(panels(), [&](int i)
    {
        const ring &g = ring_[i/np_];
        const double th = 2.0*M_PI*(i%np_)/np_, s = std::sin(th), c = std::cos(th);
        std::vector<double> f;
        std::vector<Vec3> u;
        b.influence(Vec3(g.x, g.r*s, g.r*c), core, f, u);
        for(int q = 0; q < nq_; ++q)
        {
            C_[0](i, q) = (float)f[q];
            C_[1](i, q) = (float)u[q](0);
            C_[2](i, q) = (float)(u[q](1)*s + u[q](2)*c);
            C_[3](i, q) = (float)(u[q](1)*c - u[q](2)*s);
        }
    });
}

void prop_permeable::start(const propeller &p)
{
    p.flow().strengths(q_[0]);
    q_[1] = q_[2] = q_[0];
}

bool prop_permeable::step(const propeller &p)
{
    q_[2].swap(q_[1]);
    q_[1].swap(q_[0]);
    p.flow().strengths(q_[0]);
    return p.steps_done()%every_ == 0;
}

const std::vector<prop_surface> &prop_permeable::surface(const propeller &p)
{
    const Eigen::MatrixXf q = q_[0].cast<float>(), dq = ((1.5*q_[0] - 2.0*q_[1] + 0.5*q_[2])/p.dt()).cast<float>();
    // of every sector as if it were sector 0
    MatX f[4];
    for(MatX &a : f) a.resize(panels(), Z_);
    parallel_for((int)ring_.size(), [&](int r)
    {
        for(int i = r*np_; i < (r + 1)*np_; ++i)
            for(int k = 0; k < Z_; ++k)
                for(int c = 0; c < 4; ++c) f[c](i, k) = C_[c].row(i).dot((c ? q : dq).col(k));
    });
    // the angle of the blades in points; sector k at the angle of sector 0 is k np/Z points back
    const int turn = (int)((p.steps_done()/every_)%np_);
    const double om = 2.0*M_PI*p.rate(), rho = p.settings().rho;
    out_.resize(panels());
    parallel_for((int)ring_.size(), [&](int r)
    {
        const ring &g = ring_[r];
        for(int j = 0; j < np_; ++j)
        {
            double v[4] = {0.0, 0.0, 0.0, 0.0};
            for(int k = 0; k < Z_; ++k)
            {
                const int i = r*np_ + (((j - turn - k*(np_/Z_))%np_) + 2*np_)%np_;
                for(int c = 0; c < 4; ++c) v[c] += f[c](i, k);
            }
            const double th = 2.0*M_PI*j/np_, s = std::sin(th), c = std::cos(th);
            const Vec3 u(v[1], v[2]*s + v[3]*c, v[2]*c - v[3]*s);
            prop_surface &o = out_[(size_t)r*np_ + j];
            o.y = Vec3(g.x, g.r*s, g.r*c);
            o.v.setZero();
            o.n = g.end ? Vec3(g.end, 0.0, 0.0) : Vec3(0.0, s, c);
            o.dS = g.dS;
            const Vec3 W = p.water(o.y);
            o.p = -rho*((W - om*g.r*Vec3(0.0, c, -s)).dot(u) + 0.5*u.squaredNorm() + v[0]);
            o.u = W + u;
        }
    });
    return out_;
}

void prop_permeable::save(state_out &o) const {for(const MatX &q : q_) o.m(q);}

bool prop_permeable::load(state_in &o)
{
    for(MatX &q : q_)
    {
        q.resize(nq_, Z_);
        o.m(q);
    }
    return o.ok;
}

}
