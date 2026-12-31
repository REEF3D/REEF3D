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

#include "coral/hydro/coral_float_point.h"
#include "coral/core/coral_state.h"
#include <cmath>
#include <stdexcept>

namespace coral {

float_point::float_point(std::shared_ptr<const wave_kinematics> kin, double x, double y, double height, double follow,
                         double dt, const std::string &name)
    : kin_(std::move(kin)), name_(name), x_(x), y_(y), h_(height), T_(follow), dt_(dt), lag_(dt)
{
    if(!kin_)
        throw std::runtime_error("coral::float_point: needs a wave field or the sampled fluid");
    if(!(dt_ > 0.0) || T_ < 0.0)
        throw std::runtime_error("coral::float_point: dt > 0 and follow >= 0");
}

void float_point::set_lag(double lag)
{
    // the values at t - lag come from samples at times up to t
    lag_ = std::max(lag, dt_);
}

void float_point::initialize(const model &, double t0)
{
    t0_ = t0;
    n0_ = 0;
    eta_.clear();
    z_.clear();
    w_.clear();
}

void float_point::sample_to(long n) const
{
    const Vec3 p(x_, y_, 0.0);
    for(long q = n0_ + (long)eta_.size(); q <= n; ++q)
    {
        const double e = kin_->elevation_at(this, 0, p, t0_ + q * dt_);
        double z = e, w = 0.0;
        if(!eta_.empty())
        {
            const double ep = eta_.back(), zp = z_.back(), wp = w_.back();
            if(T_ > 0.0)
            {
                // z'' + 2 om z' + om^2 z = om^2 eta, trapezoidal rule over one dt
                const double om = 2.0 * M_PI / T_, h = dt_;
                const double a11 = 1.0, a12 = -0.5 * h, a21 = 0.5 * h * om * om, a22 = 1.0 + h * om;
                const double b1 = zp + 0.5 * h * wp;
                const double b2 = wp + 0.5 * h * (om * om * (ep - zp) - 2.0 * om * wp) + 0.5 * h * om * om * e;
                const double det = a11 * a22 - a12 * a21;
                z = (b1 * a22 - a12 * b2) / det;
                w = (a11 * b2 - a21 * b1) / det;
            }
            else
                w = (e - ep) / dt_;
        }
        else if(T_ > 0.0)
            z = e;  // the first sample (still water at the start): at rest on it
        eta_.push_back(e);
        z_.push_back(z);
        w_.push_back(w);
    }
}

double float_point::z_grid(long n) const
{
    // still water before the start
    if(n < 0)
        return 0.0;
    sample_to(n);
    if(n < n0_)
        return z_.front();
    return z_[n - n0_];
}

void float_point::at(double t, Vec3 &p, Vec3 &v) const
{
    // every sample up to the current time now, while the source has it (the sampled fluid keeps only its last time
    // levels: a sample lag seconds old asked for later would be an extrapolation)
    sample_to((long)std::floor((t - t0_) / dt_ + 1.0e-9));
    const double s = (t - lag_ - t0_) / dt_;
    const long j = (long)std::floor(s);
    const double f = s - j, z0 = z_grid(j), z1 = z_grid(j + 1);
    p = Vec3(x_, y_, h_ + (1.0 - f) * z0 + f * z1);
    v = Vec3(0.0, 0.0, j + 1 < 0 ? 0.0 : (z1 - z0) / dt_);
}

void float_point::commit(const model &, double t, double)
{
    sample_to((long)std::floor((t - t0_) / dt_ + 1.0e-9));
    // keep the samples from the one before t - lag on
    const long keep = (long)std::floor((t - lag_ - t0_) / dt_) - 2;
    while(keep > n0_ && eta_.size() > 1)
    {
        eta_.pop_front();
        z_.pop_front();
        w_.pop_front();
        ++n0_;
    }
}

void float_point::kinematics_points(const model &, const void *source, std::vector<Vec3> &pts) const
{
    if(source == kin_.get())
        pts.push_back(Vec3(x_, y_, 0.0));
}

void float_point::channel_names(std::vector<std::string> &c) const
{
    c.push_back(name_ + "_z");
}

void float_point::channel_values(const model &, double t, std::vector<double> &v) const
{
    Vec3 p, u;
    at(t, p, u);
    v.push_back(p(2));
}

void float_point::save_state(std::vector<double> &v) const
{
    state_out o{v};
    o.d(t0_);
    o.d(lag_);
    o.i(n0_);
    o.vd(std::vector<double>(eta_.begin(), eta_.end()));
    o.vd(std::vector<double>(z_.begin(), z_.end()));
    o.vd(std::vector<double>(w_.begin(), w_.end()));
}

bool float_point::load_state(const std::vector<double> &v, size_t &k)
{
    state_in in{v, k};
    std::vector<double> e, z, w;
    in.d(t0_);
    in.d(lag_);
    in.i(n0_);
    in.vd(e);
    in.vd(z);
    in.vd(w);
    if(!in.ok || e.size() != z.size() || e.size() != w.size())
        return false;
    eta_.assign(e.begin(), e.end());
    z_.assign(z.begin(), z.end());
    w_.assign(w.begin(), w.end());
    k = in.k;
    return true;
}

}  // namespace coral
