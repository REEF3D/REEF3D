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

#include"coral/pto/coral_flywheel.h"
#include"coral/pto/coral_joint_drive.h"
#include"coral/core/coral_model.h"
#include<algorithm>
#include<cmath>

namespace coral
{

flywheel::flywheel(int b, const flywheel_settings &s, const std::string &name)
    : settings(s), name_(name), b_(b), e_(s.axis.normalized())
{
    if(s.torque)
    {
        H_.assign(s.t.size(), 0.0);
        for(size_t i=1; i<s.t.size(); ++i)
            H_[i] = H_[i-1] + 0.5*(s.t[i] - s.t[i-1])*(s.y[i] + s.y[i-1]);
        double T;
        torque_at(0.0, T, H0_);
    }
}

void flywheel::torque_at(double t, double &T, double &H) const
{
    const flywheel_settings &s = settings;
    if(s.t.empty())
    {
        const double w = 2.0*M_PI/s.period, a = w*t + s.phase*M_PI/180.0;
        T = s.amp*std::sin(a);
        H = -s.amp/w*std::cos(a);
        return;
    }
    const double t0 = s.t.front(), P = s.t.back() - t0;
    T = H = 0.0;
    if(s.periodic)
    {
        const double n = std::floor((t - t0)/P);
        t -= n*P;
        H = n*H_.back();
    }
    else if(t < t0 || t > s.t.back())
    {
        H = t < t0 ? 0.0 : H_.back();
        return;
    }
    const size_t j = std::clamp<size_t>(std::upper_bound(s.t.begin(), s.t.end(), t) - s.t.begin(), 1, s.t.size() - 1), i = j - 1;
    const double u = t - s.t[i], g = (s.y[j] - s.y[i])/(s.t[j] - s.t[i]);
    T = s.y[i] + g*u;
    H += H_[i] + (s.y[i] + 0.5*g*u)*u;
}

void flywheel::speed(const model &m, double t, double &W, double &Wd) const
{
    const flywheel_settings &s = settings;
    if(s.torque)
    {
        double T, H;
        torque_at(t, T, H);
        const rigid_body &B = m.body(b_);
        W = s.W0 + (H - H0_)/s.J - B.w.dot(e_);
        Wd = T/s.J - B.wd.dot(e_);
        return;
    }
    double Y, Yd, Ydd;
    if(s.t.empty())
    {
        const double w = 2.0*M_PI/s.period, a = w*t + s.phase*M_PI/180.0;
        Y = s.amp*std::sin(a);
        Yd = s.amp*w*std::cos(a);
    }
    else
        hermite_table(s.t, s.y, s.periodic, t, Y, Yd, Ydd);
    double r = 1.0, rd = 0.0;
    if(s.ramp > 0.0 && t < s.ramp)
    {
        const double v = M_PI/s.ramp;
        r = t > 0.0 ? 0.5*(1.0 - std::cos(v*t)) : 0.0;
        rd = t > 0.0 ? 0.5*v*std::sin(v*t) : 0.0;
    }
    W = s.W0 + r*Y;
    Wd = rd*Y + r*Yd;
}

double flywheel::motor_torque(const model &m, double t) const
{
    double W, Wd;
    speed(m, t, W, Wd);
    return settings.J*(Wd + m.body(b_).wd.dot(e_));
}

Vec3 flywheel::moment(const model &m, double t) const
{
    double W, Wd;
    speed(m, t, W, Wd);
    const Vec3 h = settings.J*W*e_;
    return -settings.J*Wd*e_ - m.body(b_).w.cross(h);
}

void flywheel::eval(const model &m, double t, VecX &f) const
{
    if(static_)
        return;
    m.add_moment(f, b_, m.body(b_).R*moment(m, t));
}

void flywheel::channel_names(std::vector<std::string> &c) const
{
    for(const char *x : {"rpm", "T", "P", "Mx", "My", "Mz"})
        c.push_back(name_ + "_" + x);
}

void flywheel::channel_values(const model &m, double t, std::vector<double> &v) const
{
    double W, Wd;
    speed(m, t, W, Wd);
    const double T = motor_torque(m, t);
    const Vec3 M = moment(m, t);
    v.push_back(W*30.0/M_PI);
    v.push_back(T);
    v.push_back(T*W);
    for(int i=0; i<3; ++i)
        v.push_back(M(i));
}

}
