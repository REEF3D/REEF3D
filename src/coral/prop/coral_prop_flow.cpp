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

#include"coral/prop/coral_prop_flow.h"
#include"coral/core/coral_parallel.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

namespace
{
    // by the angle t from z towards y
    Mat3 turn(double t)
    {
        const double c = std::cos(t), s = std::sin(t);
        Mat3 R;
        R<<1.0, 0.0, 0.0, 0.0, c, s, 0.0, -s, c;
        return R;
    }
    Vec3 tangent(const Vec3 &p) {const double r = std::hypot(p(1), p(2)); return r > 0.0 ? Vec3(0.0, p(2)/r, -p(1)/r) : Vec3::Zero();}
    const int coarse = 24;                                      // rows per revolution of the far wake
}

propeller::propeller(const prop_geometry &g, const prop_settings &s, bool unsteady) : geo_(g), set_(s), unsteady_(unsteady)
{
    if(s.nc < 5 || s.ns < 4 || s.nh < 3) throw std::runtime_error("propeller: at least 5 x 4 panels on a side of the blade and 3 on the hub");
    if(s.steps < 24 || !(s.revs >= 1.0) || !(s.far >= 0.0)) throw std::runtime_error("propeller: at least 24 steps per revolution and a wake of 1");
    if(!(s.rho > 0.0) || s.nu < 0.0) throw std::runtime_error("propeller: density > 0, viscosity >= 0");
    blade_ = geo_.blade_grid(s.nc, s.ns);
    hub_ = geo_.hub_grid(blade_, s.nh, 0.9*geo_.section(geo_.root_radius()).pitch);
    int tip = 0;
    for(int j = 0; j < s.ns; ++j)
    {
        const Vec3 p = 0.5*(blade_.at(0, j) + blade_.at(0, j + 1));
        if(std::hypot(p(1), p(2)) > s.tip*geo_.tip_radius()) ++tip;
    }
    bem_.set_tip(tip);
    if(s.kutta_edge && s.vapour) throw std::runtime_error("propeller: kutta_edge is not there for a cavity that follows from the pressure");
    bem_.set_edge(s.kutta_edge);
    bem_.set_body(blade_, {hub_}, geo_.blades, unsteady);
    for(const prop_panel &p : bem_.panel())
        for(int k = 0; k < 4; ++k)
        {
            const double g = 0.5/std::sqrt(3.0), u = 0.5 + (k%2 ? g : -g), v = 0.5 + (k/2 ? g : -g);
            const Vec3 &a = p.q[0], &b = p.q[1], &c = p.q[2], &d = p.q[3];
            gp_.push_back({(1.0 - u)*(1.0 - v)*a + u*(1.0 - v)*b + u*v*c + (1.0 - u)*v*d,
                           0.25*((1.0 - v)*(b - a) + v*(c - d)).cross((1.0 - u)*(d - a) + u*(c - b))});
        }
    for(double a : {25.0, 35.0, 55.0, 80.0, 115.0, 160.0, 205.0, 250.0, 295.0, 340.0}) age_.push_back(a*M_PI/180.0);
    ux_.setZero((int)age_.size(), s.ns + 1);
    wt_ = ux_;
    va_strip_.assign(s.ns + 1, 0.0);
    far_.setZero(s.ns);
    if(s.edge < 0.0 || s.roughness < 0.0) throw std::runtime_error("propeller: edge and roughness >= 0");
    if(s.layers && !(s.nu > 0.0)) throw std::runtime_error("propeller: boundary layers need the viscosity");
    if(s.cavity)
    {
        if(!unsteady) throw std::runtime_error("propeller: a cavity needs a run in time");
        sheet_.emplace(*s.cavity, geo_, blade_, bem_.panel(), geo_.blades);
    }
    if(s.vapour && (!unsteady || s.cavity)) throw std::runtime_error("propeller: a computed cavity needs a run in time and no given one");
    if(s.vapour && s.vapour->smooth && !(s.nu > 0.0)) throw std::runtime_error("propeller: a cavity on a smooth blade needs the viscosity");
}

// the wake with rows of 2 pi/steps
prop_wake propeller::wake(int steps) const
{
    const int na = (int)age_.size(), nn = (int)std::lround(set_.revs*steps), nf = (int)std::lround(set_.far*coarse);
    prop_wake w;
    w.near = prop_grid(nn, set_.ns);
    w.far = prop_grid(nf, set_.ns);
    for(int j = 0; j <= set_.ns; ++j)
    {
        const Vec3 te = blade_.at(0, j);
        double x = te(0), th = std::atan2(te(1), te(2)), a = 0.0;
        const double r = std::hypot(te(1), te(2));
        // the mean over the second half of the first revolution from there on
        double xm = 0.0, wm = 0.0;
        int n = 0;
        for(int k = 0; k < na; ++k) if(age_[k] > M_PI) {xm += ux_(k, j); wm += wt_(k, j); ++n;}
        xm /= n; wm /= n;
        auto at = [&](double b, const MatX &u, double m)
        {
            if(b >= age_[na - 1]) return m;
            if(b <= age_[0]) return u(0, j);
            const int k = std::min(na - 2, (int)(std::upper_bound(age_.begin(), age_.end(), b) - age_.begin()) - 1);
            const double q = (b - age_[k])/(age_[k + 1] - age_[k]);
            double v = (1.0 - q)*u(k, j) + q*u(k + 1, j);
            const double f = std::min(1.0, std::max(0.0, (b - M_PI)/(age_[na - 1] - M_PI)));      // into the mean
            return (1.0 - f)*v + f*m;
        };
        auto row = [&](double da)
        {
            const double dt = da/omega_, b = a + 0.5*da;
            x += (va_strip_[j] + at(b, ux_, xm))*dt;
            th += (-omega_ + at(b, wt_, wm))*dt;
            a += da;
            return Vec3(x, r*std::sin(th), r*std::cos(th));
        };
        w.near.at(0, j) = te;
        for(int i = 1; i <= nn; ++i) w.near.at(i, j) = row(2.0*M_PI/steps);
        w.far.at(0, j) = w.near.at(nn, j);
        for(int i = 1; i <= nf; ++i) w.far.at(i, j) = row(2.0*M_PI/coarse);
    }
    if(!set_.contract) return w;
    // as much water between two lines as at the blade: the velocity there grows from half to all of far_, as in the tube of vortices of a disc
    const int ns = set_.ns;
    VecX mid(ns), lag(ns), ring(ns);                            // strips: middle of the blade, speed and area (over pi) where the wake begins
    auto speed = [&](int j, double x)
    {
        const double V = 0.5*(va_strip_[j] + va_strip_[j + 1]), z = (x - mid(j))/geo_.tip_radius();
        return std::make_pair(V, 0.5*far_(j)*(1.0 + z/std::sqrt(1.0 + z*z)));
    };
    auto r2 = [](const Vec3 &p) {return p(1)*p(1) + p(2)*p(2);};
    for(int j = 0; j < ns; ++j)
    {
        const Vec3 &a = blade_.at(0, j), &b = blade_.at(0, j + 1);
        mid(j) = 0.25*(a(0) + b(0) + blade_.at(set_.nc, j)(0) + blade_.at(set_.nc, j + 1)(0));
        const auto v = speed(j, 0.5*(a(0) + b(0)));
        lag(j) = v.first + v.second;
        ring(j) = r2(b) - r2(a);
    }
    auto narrow = [&](prop_grid &g, int first)
    {
        for(int i = first; i <= g.ni; ++i)
        {
            double q = r2(g.at(i, 0));
            for(int j = 0; j < ns; ++j)
            {
                const auto v = speed(j, 0.5*(g.at(i, j)(0) + g.at(i, j + 1)(0)));
                // far from the use of this: no tube to half or twice its area
                const double f = lag(j) > 0.0 && v.first + v.second > 0.0 ? std::min(2.0, std::max(0.5, lag(j)/(v.first + v.second))) : 1.0;
                q += f*ring(j);
                Vec3 &p = g.at(i, j + 1);
                const double k = std::sqrt(q/r2(p));
                p(1) *= k;
                p(2) *= k;
            }
        }
    };
    narrow(w.near, 1);
    narrow(w.far, 0);
    return w;
}

prop_wake propeller::wake(const wake_state &a, int steps)
{
    wake_state keep = {ux_, wt_, va_strip_, far_};
    ux_ = a.ux; wt_ = a.wt; va_strip_ = a.va; far_ = a.far;
    prop_wake w = wake(steps);
    ux_.swap(keep.ux); wt_.swap(keep.wt); va_strip_.swap(keep.va); far_.swap(keep.far);
    return w;
}

void propeller::more_wakes()
{
    if(set_.follow > 0.0) for(const wake_state &a : side_) bem_.add_wake(wake(a, set_.steps));
}

double propeller::through() const
{
    const double r0 = geo_.root_radius(), r1 = geo_.tip_radius();
    double u = 0.0, area = 0.0;
    for(int k = 0; k < 6; ++k)
    {
        const double r = r0 + (r1 - r0)*(k + 0.5)/6.0;
        for(int j = 0; j < 24; ++j) u += r*inflow_(Vec3(0.0, r*std::sin(j*M_PI/12.0), r*std::cos(j*M_PI/12.0)))(0)/24.0;
        area += r;
    }
    return u/area;
}

void propeller::follow()
{
    if(!(set_.follow > 0.0)) return;
    ratio_ = through()/through0_;
    const double q = std::min(1.5, std::max(-1.5, (ratio_ - 1.0)/set_.follow));
    // an inflow that does not change gives the same sum as at the start
    bem_.mix({1.0 - std::fabs(q), std::max(0.0, -q), std::max(0.0, q)});
}

double propeller::wake_pitch(int j) const
{
    const int na = (int)age_.size();
    double x = 0.0, w = 0.0;
    int n = 0;
    for(int k = 0; k < na; ++k) if(age_[k] > M_PI) {x += ux_(k, j); w += wt_(k, j); ++n;}
    return 2.0*M_PI*(va_strip_[j] + x/n)/(omega_ - w/n)/geo_.D;
}

// the velocities of the wake from the present solution, and how much the largest of them differs from the one that the wake has [nD]
double propeller::align(MatX &ux, MatX &wt) const
{
    const int na = (int)age_.size(), ns = set_.ns;
    const prop_wake w = wake(60);
    MatX u(na, ns), v(na, ns);
    parallel_for(na*ns, [&](int q)
    {
        const int k = q/ns, j = q%ns, i = std::min(w.near.ni - 1, (int)(age_[k]*60.0/(2.0*M_PI)));
        const Vec3 P = 0.25*(w.near.at(i, j) + w.near.at(i + 1, j) + w.near.at(i, j + 1) + w.near.at(i + 1, j + 1));
        const Vec3 g = bem_.gradient(P, 0.05*geo_.tip_radius());
        u(k, j) = g(0);
        v(k, j) = g.dot(tangent(P))/std::hypot(P(1), P(2));
    });
    // to the edges of the strips
    ux.resize(na, ns + 1);
    wt.resize(na, ns + 1);
    double most = 0.0;
    for(int k = 0; k < na; ++k)
        for(int j = 0; j <= ns; ++j)
        {
            const int a = std::max(0, j - 1), b = std::min(ns - 1, j);
            ux(k, j) = u(k, a) + u(k, b);
            wt(k, j) = v(k, a) + v(k, b);
            most = std::max(most, std::fabs(0.5*ux(k, j) - ux_(k, j)));
        }
    // twice the velocities: the halves are taken with the step
    return most/(n_*geo_.D);
}

void propeller::solve_steady(const std::vector<Vec3> &Vin, const MatX &flux)
{
    vin_.assign(geo_.blades, Vin);
    // sections: chord, thickness, Reynolds number
    cf_.assign(set_.ns, 0.0);
    const int le = blade_.ni/2;
    for(int j = 0; j < set_.ns && set_.nu > 0.0; ++j)
    {
        const Vec3 &p = bem_.panel()[(size_t)le*set_.ns + j].c;
        const double r = std::hypot(p(1), p(2)), c = geo_.section(r).chord, W = Vin[(size_t)le*set_.ns + j].norm(), Re = std::max(1.0e4, W*c/set_.nu);
        cf_[j] = (1.0 + 2.0*geo_.thickness(r)/c)*(0.044*std::pow(Re, -1.0/6.0) - 5.0*std::pow(Re, -2.0/3.0));
    }
    // the wake moves by a part of the difference between its velocities and those of the solution. At a high load that step is too large: the innermost
    // strips leap until the wake cuts a blade. No part of a wake changes by 2 nD, so then: back to the first wake, and half the step
    double last = 1.0e300, keep = 0.3;
    int most = set_.align;
    const MatX x0 = ux_, t0 = wt_;
    const VecX f0 = far_;
    VecX f1, f;
    MatX x1, t1, x, t;                                          // twice the velocities at the first wake, at the present one
    for(nalign_ = 0; ; ++nalign_)
    {
        bem_.set_wake(wake(60), false);
        if(!set_.lift) bem_.steady(Vin, set_.kutta, flux);
        for(int q = 0; set_.lift; ++q)
        {
            if(q == 0 && nalign_ == 0) turn_.clear();           // the sections are made for the flow without a loss
            std::vector<Vec3> V = Vin;
            MatX Q = flux;
            turn_inflow(V, Q, 0);
            vin_.assign(geo_.blades, V);
            bem_.steady(V, set_.kutta, Q);
            if(turn_.empty()) make_sections();
            std::vector<double> turn;
            if(lift_loss(turn) < 1.0e-4 || q == 10) break;
            turn_ = turn;
        }
        const double k = KT();
        if(std::fabs(k - last) < set_.tol*(1.0 - keep)/0.7 || most == 0 || keep == 1.0) break;          // a smaller step changes less
        const bool leap = align(x, t) > 2.0 && nalign_ > 0;
        if(!leap && nalign_ >= most) break;
        if(set_.contract) f = far_speed();
        if(nalign_ == 0) {x1 = x; t1 = t; f1 = f;}
        last = k;
        if(leap)
        {
            ux_ = x0;
            wt_ = t0;
            x = x1;
            t = t1;
            f = f1;
            far_ = f0;
            last = 1.0e300;
            most = 4*set_.align;
            keep = nalign_ < most ? 0.5*(1.0 + keep) : 1.0;     // 1: it stays there
        }
        const double step = 1.0 - keep;
        for(index j = 0; j < ux_.cols(); ++j)
            for(index i = 0; i < ux_.rows(); ++i)
            {
                ux_(i, j) = keep*ux_(i, j) + step*0.5*x(i, j);
                wt_(i, j) = keep*wt_(i, j) + step*0.5*t(i, j);
            }
        if(set_.contract) far_ = keep*far_ + step*f;
    }
    if(set_.layers) layer_friction();
}

void propeller::steady(double Va, double n)
{
    if(!(n > 0.0)) throw std::runtime_error("propeller: revolutions must be > 0");
    n_ = n;
    omega_ = 2.0*M_PI*n;
    va_ = Va;
    t_ = 0.0;
    va_strip_.assign(set_.ns + 1, Va);
    if(ux_.cwiseAbs().maxCoeff() == 0.0 && set_.align > 0)
    {
        // a first guess: the pitch between that of the inflow and that of the blade
        for(int j = 0; j <= set_.ns; ++j) ux_.col(j).setConstant(0.5*std::max(0.0, geo_.section(std::hypot(blade_.at(0, j)(1), blade_.at(0, j)(2))).pitch*n - Va));
    }
    std::vector<Vec3> V(bem_.panels());
    MatX Q(bem_.panels(), 1);
    for(size_t i = 0; i < V.size(); ++i)
    {
        const Vec3 &c = bem_.panel()[i].c;
        V[i] = Vec3(Va, 0.0, 0.0) - omega_*std::hypot(c(1), c(2))*tangent(c);
        Q((index)i, 0) = flux((int)i, Mat3::Identity(), [Va](const Vec3&) {return Vec3(Va, 0.0, 0.0);});
    }
    solve_steady(V, Q);
}

double propeller::flux(int i, const Mat3 &R, const std::function<Vec3(const Vec3&)> &inflow) const
{
    double q = 0.0;
    for(int k = 0; k < 4; ++k)
    {
        const gauss &g = gp_[(size_t)4*i + k];
        q += (R.transpose()*inflow(R*g.x) - omega_*Vec3(0.0, g.x(2), -g.x(1))).dot(g.a);
    }
    return q;
}

// the inflow relative to the blades at the present angle, in the axes of sector 0
void propeller::relative(const std::function<Vec3(const Vec3&)> &inflow)
{
    const int N = bem_.panels();
    flux_.resize(N, geo_.blades);
    parallel_for(N, [&](int i)
    {
        const Vec3 &c = bem_.panel()[i].c;
        for(int k = 0; k < geo_.blades; ++k)
        {
            const Mat3 R = turn(angle(k));
            vin_[k][i] = R.transpose()*inflow(R*c) - omega_*std::hypot(c(1), c(2))*tangent(c);
            flux_(i, k) = flux(i, R, inflow);
        }
    });
    if(!gust_)
    {
        for(int k = 0; k < geo_.blades; ++k) turn_inflow(vin_[k], flux_, k);
        return;
    }
    const int nb = blade_.panels();
    MatX q(nb, geo_.blades);
    parallel_for(nb, [&](int i)
    {
        for(int k = 0; k < geo_.blades; ++k)
        {
            const Mat3 R = turn(angle(k));
            vin_[k][i] += R.transpose()*gust_(R*bem_.panel()[i].c);
            q(i, k) = 0.0;
            for(int g = 0; g < 4; ++g) q(i, k) += (R.transpose()*gust_(R*gp_[(size_t)4*i + g].x)).dot(gp_[(size_t)4*i + g].a);
        }
    });
    double S = 0.0;
    for(int i = nb; i < N; ++i) S += bem_.panel()[i].S;
    flux_.topRows(nb) += q;
    for(int k = 0; k < geo_.blades; ++k) for(int i = nb; i < N; ++i) flux_(i, k) -= q.col(k).sum()*bem_.panel()[i].S/S;
    for(int k = 0; k < geo_.blades; ++k) turn_inflow(vin_[k], flux_, k);
}

void propeller::start(const std::function<Vec3(const Vec3&)> &inflow, double n)
{
    if(!unsteady_) throw std::runtime_error("propeller: made for steady flow");
    if(!(n > 0.0)) throw std::runtime_error("propeller: revolutions must be > 0");
    inflow_ = inflow;
    n_ = n;
    omega_ = 2.0*M_PI*n;
    t_ = 0.0;
    for(MatX *q : {&mom_[0], &mom_[1], &mom_[2], &cf6_}) q->setZero(6, cavitates() ? geo_.blades*lines() : 0);
    const int N = bem_.panels(), m = set_.steps;
    // means over the circumference
    std::vector<Vec3> V(N, Vec3::Zero());
    MatX Q = MatX::Zero(N, 1);
    std::vector<Mat3> R(m);
    for(int k = 0; k < m; ++k) R[k] = turn(2.0*M_PI*k/m);
    parallel_for(N, [&](int i)
    {
        const Vec3 &c = bem_.panel()[i].c;
        for(int k = 0; k < m; ++k)
        {
            V[i] += R[k].transpose()*inflow(R[k]*c)/m;
            Q(i, 0) += flux(i, R[k], inflow)/m;
        }
        V[i] -= omega_*std::hypot(c(1), c(2))*tangent(c);
    });
    double area = 0.0;
    va_ = 0.0;
    const double r0 = geo_.root_radius(), r1 = geo_.tip_radius();
    for(int k = 0; k < 40; ++k)
    {
        const double r = r0 + (r1 - r0)*(k + 0.5)/40.0;
        for(int j = 0; j < m; ++j) va_ += r*inflow(R[j]*Vec3(0.0, 0.0, r))(0)/m;
        area += r;
    }
    va_ /= area;
    for(int j = 0; j <= set_.ns; ++j)
    {
        const Vec3 p(0.0, 0.0, std::hypot(blade_.at(0, j)(1), blade_.at(0, j)(2)));
        va_strip_[j] = 0.0;
        for(int k = 0; k < m; ++k) va_strip_[j] += inflow(R[k]*p)(0)/m;
    }
    if(ux_.cwiseAbs().maxCoeff() == 0.0 && set_.align > 0)
        for(int j = 0; j <= set_.ns; ++j) ux_.col(j).setConstant(0.5*std::max(0.0, geo_.section(std::hypot(blade_.at(0, j)(1), blade_.at(0, j)(2))).pitch*n - va_strip_[j]));
    solve_steady(V, Q);
    if(set_.follow > 0.0)
    {
        if(!(set_.follow < 0.5)) throw std::runtime_error("propeller: the wake follows the speed between shapes at less than half of it to each side");
        through0_ = through();
        ratio_ = 1.0;
        const wake_state mid = {ux_, wt_, va_strip_, far_};
        const std::vector<double> cf = cf_, turn = turn_, lost = lost_;
        const int n = nalign_;
        for(int k = 0; k < 2; ++k)
        {
            // the mean inflow times s, the same revolutions
            const double s = k ? 1.0 + set_.follow : 1.0 - set_.follow;
            std::vector<Vec3> Vs(N);
            MatX Qs(N, 1);
            parallel_for(N, [&](int i)
            {
                const Vec3 &c = bem_.panel()[i].c, w = omega_*std::hypot(c(1), c(2))*tangent(c);
                const double q = flux(i, Mat3::Identity(), [](const Vec3&) {return Vec3(Vec3::Zero());});
                Vs[i] = s*(V[i] + w) - w;
                Qs(i, 0) = s*(Q(i, 0) - q) + q;
            });
            for(size_t j = 0; j < mid.va.size(); ++j) va_strip_[j] = s*mid.va[j];
            solve_steady(Vs, Qs);
            side_[k] = {ux_, wt_, va_strip_, far_};
            ux_ = mid.ux; wt_ = mid.wt; va_strip_ = mid.va; far_ = mid.far;
        }
        cf_ = cf;
        turn_ = turn;
        lost_ = lost;
        nalign_ = n;
        vin_.assign(geo_.blades, V);
    }
    // the same wake with a row per time step
    bem_.set_wake(wake(set_.steps), true);
    turn_inflow(V, Q, 0);
    if(set_.lift) vin_.assign(geo_.blades, V);
    bem_.steady(V, true, Q);
    more_wakes();
    bem_.start(dt(), set_.steps);
    wet_.reset();
    if(keep_ && cavitates()) wet_ = bem_.now();
    if(sheet_) set_cavity();
    if(!set_.vapour) return;
    make_vapour();
    // the ramp starts from a pressure without cavities
    above_ = set_.vapour->pressure;
    for(int i = 0; i < vapour_->cells(); ++i)
    {
        const Vec3 &c = vapour_->centre(i);
        above_ = std::max(above_, set_.rho*(std::hypot(c(1), c(2))*set_.vapour->gravity.norm() - bem_.pressure(vapour_->panel(i), 0)));
    }
}

void propeller::make_vapour()
{
    vapour_.emplace(bem_, set_.vapour->face);
    vapour_->surface = set_.vapour->surface;
    for(int j = 0; j < set_.ns; ++j)
    {
        const Vec3 &c = vapour_->centre(j);
        if(std::hypot(c(1), c(2)) > set_.vapour->reach*geo_.tip_radius()) ++vapour_->tip;
    }
}

void propeller::set_vapour()
{
    const double x = std::min(1.0, t_*n_), g = x*x*x*(10.0 + x*(6.0*x - 15.0)), d = above_ + g*(set_.vapour->pressure - above_);
    for(int k = 0; k < geo_.blades; ++k)
    {
        const Mat3 R = turn(angle(k));
        for(int c = 0; c < vapour_->cells(); ++c) vapour_->limit(c, k) = -d/set_.rho - (static_ ? static_(R*vapour_->centre(c)) : set_.vapour->gravity.dot(R*vapour_->centre(c)));
    }
}

void propeller::step()
{
    if(!inflow_) throw std::runtime_error("propeller: step without start");
    t_ += dt();
    relative(inflow_);
    follow();
    if(wet_)
    {
        bem_.swap(*wet_);
        bem_.step(vin_, flux_);
        bem_.swap(*wet_);
    }
    if(vapour_)
    {
        // the start is a blow, from the mean inflow to that of every blade: it dies out without cavities, over a twentieth of a revolution
        set_vapour();
        vapour_->none = std::lround(t_/dt()) <= std::max(3, set_.steps/20);
        if(set_.vapour->smooth) hold_vapour();
        bem_.step(vin_, flux_, *vapour_);
        cavity_forces();
        return;
    }
    if(!sheet_) {bem_.step(vin_, flux_); return;}
    set_cavity();
    bem_.step(vin_, flux_, [&](const std::vector<Vec3> &V0, MatX &q)
    {
        const int f = sheet_->first();
        for(int k = 0; k < geo_.blades; ++k) sheet_->sources(k, &V0[(size_t)k*bem_.panels() + f], &q(f, k));
    });
    cavity_forces();
}

void propeller::cavity_forces()
{
    const int ns = lines(), n = sheet_ ? sheet_->panels() : vapour_->cells();
    mom_[2].swap(mom_[1]);
    mom_[1].swap(mom_[0]);
    mom_[0].setZero(6, geo_.blades*ns);
    MatX out = MatX::Zero(6, geo_.blades*ns);
    for(int k = 0; k < geo_.blades; ++k)
    {
        const Mat3 R = turn(angle(k));
        for(int p = 0; p < n; ++p)
        {
            const int i = sheet_ ? sheet_->first() + p : vapour_->panel(p);
            const Vec3 y = R*bem_.panel()[i].c, u = omega_*std::hypot(y(1), y(2))*tangent(y) + R*bem_.velocity(i, k);
            VecX m(6);
            m<<u, y.cross(u);
            mom_[0].col(k*ns + p%ns) += set_.rho*(sheet_ ? sheet_->volume(k, p) : vapour_->volume(p, k))*m;
            out.col(k*ns + p%ns) += set_.rho*bem_.source(i, k)*bem_.panel()[i].S*m;
            if(!vapour_ || p < n - ns) continue;
            // what leaves an open cavity at its end has this velocity
            const Vec3 w = omega_*std::hypot(y(1), y(2))*tangent(y) + R*vapour_->velocity(p, k);
            m<<w, y.cross(w);
            out.col(k*ns + p%ns) -= set_.rho*vapour_->open(k, p%ns)*m;
        }
    }
    cf6_ = out - (1.5*mom_[0] - 2.0*mom_[1] + 0.5*mom_[2])/dt();
}

void propeller::set_cavity()
{
    // over the first revolution from 0 to 1, with two derivatives that are 0 at both ends
    const double T = 1.0/n_, x = std::min(1.0, t_/T);
    const double g = x*x*x*(10.0 + x*(6.0*x - 15.0)), gt = 30.0*x*x*(1.0 - x)*(1.0 - x)/T;
    for(int k = 0; k < geo_.blades; ++k) sheet_->set(k, angle(k), omega_, g, gt);
}

std::vector<int> propeller::cavity_panels(bool with_hub) const
{
    std::vector<int> a;
    const int n = with_hub ? bem_.panels() : blade_.panels();
    if(sheet_)
        for(int k = 0; k < geo_.blades; ++k)
            for(int i = 0; i < sheet_->panels(); ++i) a.push_back(k*n + sheet_->first() + i);
    if(vapour_)
        for(int k = 0; k < geo_.blades; ++k)
            for(int i = 0; i < vapour_->cells(); ++i) a.push_back(k*n + vapour_->panel(i));
    return a;
}

double propeller::edge(int j) const
{
    // the edges of the strips follow the hub
    const Vec3 &l = blade_.at(set_.nc, j), &t = blade_.at(0, j);
    return 0.5*(std::hypot(l(1), l(2)) + std::hypot(t(1), t(2)));
}

bool propeller::under(int j, int k, int side) const
{
    return vapour_ && (side == 1 ? vapour_->on(j, k) : set_.vapour->face && vapour_->on(set_.ns + j, k));
}

double propeller::swept(int k, int j) const
{
    const double R = geo_.tip_radius(), r0 = edge(j)/R, r1 = edge(j + 1)/R;
    if(sheet_) return sheet_->data().ring(r0, r1, angle(k));
    return under(j, k, 0) || under(j, k, 1) ? r1*r1 - r0*r0 : 0.0;
}

double propeller::swept() const
{
    double a = 0.0;
    for(int k = 0; k < geo_.blades; ++k) for(int j = 0; j < set_.ns; ++j) a += swept(k, j)/geo_.blades;
    return a;
}

bool propeller::wall(int j, int k, int side, std::vector<double> &s, std::vector<double> &U, std::vector<int> &panel) const
{
    const int nc = set_.nc, ns = set_.ns, n = 2*nc;
    // along the strip from the trailing edge over the face, the leading edge and the back; u: velocity that way
    std::vector<double> a(n, 0.0), u(n);
    auto point = [&](int i) -> const Vec3& {return bem_.panel()[(size_t)i*ns + j].c;};
    for(int i = 0; i < n; ++i)
    {
        if(i) a[i] = a[i - 1] + (point(i) - point(i - 1)).norm();
        u[i] = bem_.velocity(i*ns + j, k).dot((point(std::min(n - 1, i + 1)) - point(std::max(0, i - 1))).normalized());
    }
    // the stagnation point next to the leading edge
    int m = -1;
    for(int i = 1; i < n - 2; ++i) if(u[i] < 0.0 && u[i + 1] >= 0.0 && (m < 0 || std::abs(i - nc + 1) < std::abs(m - nc + 1))) m = i;
    if(m < 0) return false;
    const double q = -u[m]/(u[m + 1] - u[m]);
    s = {0.0};
    U = {0.0};
    panel = {-1};
    const int d = side ? 1 : -1;
    for(int i = side ? m + 1 : m; i >= 0 && i < n; i += d)
    {
        const double x = std::fabs(a[i] - a[m] - q*(a[m + 1] - a[m]));
        if(!(x > s.back())) continue;
        s.push_back(x);
        U.push_back(std::fabs(u[i]));
        panel.push_back(i);
    }
    return s.size() >= 4;
}

prop_layer propeller::layer(int j, int k, int side, double trip) const
{
    if(under(j, k, side) || (side == 1 && sheet_ && swept(k, j) > 0.0)) return {};
    std::vector<double> s, U;
    std::vector<int> panel;
    if(!wall(j, k, side, s, U, panel)) return {};
    const int nc = set_.nc;
    const double at = 0.97;
    auto chord = [&](int i) {return 0.5*(1.0 - std::cos(M_PI*(i + 0.5 - nc)/nc));};       // coral_prop_geometry.h
    double end = 0.0, from = trip < 0.0 ? -1.0 : 1.0e30, before = 0.0;
    for(size_t p = 1; p < s.size(); ++p)
    {
        // ahead of the leading edge the wall goes on around it
        const int i = panel[p];
        const double z = chord(i);
        const bool past = side ? i >= nc : i < nc;
        auto part = [&](double q) {return before < q ? s[p - 1] + (s[p] - s[p - 1])*(q - before)/(z - before) : 0.0;};
        if(past && trip >= 0.0 && from > 1.0e29 && z >= trip) from = part(trip);
        if(past && end == 0.0 && z >= at) end = part(at);
        before = past ? z : 0.0;
    }
    if(end == 0.0) end = s.back();
    return boundary_layer(s, U, set_.nu, end, from);
}

void propeller::hold_vapour()
{
    const int nl = vapour_->strips(), rows = vapour_->rows();
    std::vector<double> s, U;
    std::vector<int> panel;
    for(int k = 0; k < geo_.blades; ++k)
        for(int j = 0; j < nl; ++j)
        {
            if(vapour_->on(j, k)) continue;                         // as when it began
            const int side = j < set_.ns ? 1 : 0;                   // the back, the face
            double &row = vapour_->start(j, k);
            row = rows;
            int last = -1;                                          // with a pressure below that of vapour
            for(int e = 0; e < rows; ++e) if(bem_.pressure(vapour_->panel(e*nl + j), k) < vapour_->limit(e*nl + j, k)) last = e;
            if(last < 0) continue;
            if(!wall(j%set_.ns, k, side, s, U, panel)) {row = 0.0; continue;}
            // along the wall the rows of the panels, from the leading edge on
            auto cell = [&](size_t p) {return side ? panel[p] - set_.nc : set_.nc - 1 - panel[p];};
            size_t p = 1;
            while(p + 1 < s.size() && cell(p) < last) ++p;
            const prop_layer a = boundary_layer(s, U, set_.nu, s[p]);
            if(!a.turbulent()) continue;
            p = 1;
            while(p + 1 < s.size() && s[p] < a.start) ++p;
            row = std::max(0, cell(p));
        }
}

double propeller::circulation(double r, int blade, bool wetted) const
{
    if(wetted && cavitates() && !wet_) throw std::runtime_error("propeller: circulation without a cavity: keep_wetted before the start");
    const MatX &jump = wetted && wet_ ? wet_->jump : bem_.jump();
    const int c = unsteady_ ? blade : 0;
    auto mid = [&](int j) {return 0.5*(edge(j) + edge(j + 1));};
    int j = 0;
    while(j + 2 < set_.ns && mid(j + 1) < r) ++j;
    const double a = mid(j), w = std::clamp((r - a)/(mid(j + 1) - a), 0.0, 1.0);
    return (1.0 - w)*jump(j, c) + w*jump(j + 1, c);
}

std::vector<prop_strip> propeller::strips(bool layers, double trip) const
{
    std::vector<prop_strip> a;
    for(int j = 0; j < set_.ns; ++j)
    {
        const double r0 = edge(j), r1 = edge(j + 1), r = 0.5*(r0 + r1);
        const prop_section g = geo_.section(r);
        const double ph = std::atan(g.pitch/(2.0*M_PI*r));
        // on the nose-tail line, u from the reference line (coral_prop_geometry.h)
        auto point = [&](double u) {const double th = -u*std::cos(ph)/r; return Vec3(g.rake + u*std::sin(ph), r*std::sin(th), r*std::cos(th));};
        const Vec3 le = point(-g.lead), q = point(-g.lead + 0.25*g.chord);
        prop_strip s;
        s.r = r;
        s.span = r1 - r0;
        s.chord = g.chord;
        s.thickness = geo_.thickness(r);
        // the axes where the lift is, at a quarter of the chord: the blade is curved
        const Vec3 e = std::sin(ph)*Vec3::UnitX() - std::cos(ph)*tangent(q), er(0.0, q(1)/r, q(2)/r);
        for(int k = 0; k < geo_.blades; ++k)
        {
            const Mat3 R = turn(angle(k));
            s.y = R*le;
            s.e = R*e;
            s.s = R*er;
            s.v = omega_*r*tangent(R*q);
            s.W = water(R*q) - s.v;
            s.swept = swept(k, j)/geo_.blades;
            a.push_back(s);
        }
    }
    // before the threads start: an error in one of them ends the program
    if(layers && !(set_.nu > 0.0)) throw std::runtime_error("propeller: the layers on the blades need the viscosity");
    if(layers) parallel_for((int)a.size(), [&](int i) {for(int side : {0, 1}) a[i].layer[side] = layer(i/geo_.blades, unsteady_ ? i%geo_.blades : 0, side, trip);});
    return a;
}

std::vector<prop_volume> propeller::cavities() const
{
    std::vector<prop_volume> a;
    for(int k = 0; vapour_ && k < geo_.blades; ++k)
        for(int j = 0; j < lines(); ++j)
        {
            a.push_back(vapour_->lump(k, j));
            a.back().y = turn(angle(k))*a.back().y;
            a.back().F = cf6_.col(k*lines() + j).head(3);
        }
    if(sheet_)
        for(int k = 0; k < geo_.blades; ++k)
            for(int j = 0; j < sheet_->strips(); ++j)
            {
                a.push_back(sheet_->lump(k, j));
                a.back().y = turn(angle(k))*a.back().y;
                a.back().F = cf6_.col(k*set_.ns + j).head(3);
            }
    return a;
}

void propeller::save(state_out &o) const
{
    o.d(va_); o.d(n_); o.d(t_);
    o.vd(cf_); o.vd(va_strip_);
    o.m(ux_); o.m(wt_);
    if(set_.contract) o.m(far_);
    if(set_.lift) {o.vd(turn_); o.vd(lost_);}
    if(set_.follow > 0.0) {o.d(through0_); for(const wake_state &a : side_) {o.m(a.ux); o.m(a.wt); o.vd(a.va); if(set_.contract) o.m(a.far);}}
    bem_.save(o, cavitates());
    if(cavitates()) for(const MatX *q : {&mom_[0], &mom_[1], &mom_[2], &cf6_}) o.m(*q);
    if(vapour_)
    {
        o.d(above_);
        vapour_->save(o);
        if(set_.vapour->smooth) o.m(vapour_->start);
    }
    if(!wet_) return;
    // the rest of it follows from these in the next step
    for(const MatX *q : {&wet_->jump, &wet_->phi1, &wet_->phi2}) o.m(*q);
    for(const MatX &q : wet_->hist) o.m(q);
}

bool propeller::load(state_in &o, const std::function<Vec3(const Vec3&)> &inflow)
{
    if(!unsteady_) return false;
    o.d(va_); o.d(n_); o.d(t_);
    o.vd(cf_); o.vd(va_strip_);
    o.m(ux_); o.m(wt_);
    if(!o.ok || !(n_ > 0.0) || (int)va_strip_.size() != set_.ns + 1 || (int)cf_.size() != set_.ns || ux_.cols() != set_.ns + 1 || ux_.rows() != (int)age_.size()
       || wt_.cols() != ux_.cols() || wt_.rows() != ux_.rows()) return false;
    auto far = [&](VecX &q) {MatX a; o.m(a); if(!o.ok || a.cols() != 1 || a.rows() != set_.ns) return false; q = a.col(0); return true;};
    if(set_.contract && !far(far_)) return false;
    if(set_.lift)
    {
        o.vd(turn_); o.vd(lost_);
        if(!o.ok || (int)turn_.size() != blade_.panels() || (int)lost_.size() != set_.ns) return false;
        set_axes();
    }
    omega_ = 2.0*M_PI*n_;
    inflow_ = inflow;
    vin_.assign(geo_.blades, std::vector<Vec3>(bem_.panels(), Vec3::Zero()));
    bem_.set_wake(wake(set_.steps), true);
    if(set_.follow > 0.0)
    {
        o.d(through0_);
        for(wake_state &a : side_)
        {
            o.m(a.ux); o.m(a.wt); o.vd(a.va);
            if(!o.ok || a.ux.rows() != ux_.rows() || a.ux.cols() != ux_.cols() || a.wt.rows() != ux_.rows() || a.wt.cols() != ux_.cols() || a.va.size() != va_strip_.size()) return false;
            if(set_.contract && !far(a.far)) return false;
        }
        more_wakes();
    }
    bem_.load(o, cavitates());
    if(!cavitates()) return o.ok;
    if(o.ok && set_.vapour) make_vapour();
    for(MatX *q : {&mom_[0], &mom_[1], &mom_[2], &cf6_}) {o.m(*q); if(q->rows() != 6 || q->cols() != geo_.blades*lines()) o.ok = false;}
    if(o.ok && sheet_) set_cavity();
    if(o.ok && vapour_)
    {
        o.d(above_);
        vapour_->load(o);
        MatX &a = vapour_->start;
        if(set_.vapour->smooth) {o.m(a); if(a.rows() != lines() || a.cols() != geo_.blades) o.ok = false;}
    }
    wet_.reset();
    if(!o.ok || !keep_) return o.ok;
    wet_ = bem_.now();
    wet_->q.resize(0, 0);
    auto read = [&](MatX &q) {const Eigen::Index r = q.rows(), c = q.cols(); o.m(q); if(q.rows() != r || q.cols() != c) o.ok = false;};
    for(MatX *q : {&wet_->jump, &wet_->phi1, &wet_->phi2}) read(*q);
    for(MatX &q : wet_->hist) read(q);
    return o.ok;
}

prop_load_sum propeller::load(int first, int last, int k) const
{
    prop_load_sum s;
    const int nb = blade_.panels();
    for(int i = first; i < last; ++i)
    {
        const prop_panel &q = bem_.panel()[i];
        // no friction under a computed cavity
        const int c = vapour_ ? vapour_->cell(i) : -1;
        const double dry = c >= 0 ? vapour_->covered(c, k) : 0.0;
        const Vec3 f = turned(i, -set_.rho*bem_.pressure(i, k)*q.a, -1.0);
        s.F += f;
        s.M += q.c.cross(f);
        if(i >= nb) continue;
        const Vec3 &v = bem_.velocity(i, k), t = 0.5*set_.rho*(1.0 - dry)*cf_[i%set_.ns]*v.norm()*q.S*v;
        s.Ff += t;
        s.Mf += q.c.cross(t);
    }
    s.F += s.Ff;
    s.M += s.Mf;
    const Mat3 R = turn(angle(k));
    s.F = R*s.F; s.M = R*s.M; s.Ff = R*s.Ff; s.Mf = R*s.Mf;
    return s;
}

prop_load_sum propeller::blade(int k) const
{
    prop_load_sum s = load(0, blade_.panels(), k);
    if(set_.edge > 0.0)
    {
        const Mat3 R = turn(angle(k));
        for(int j = 0; j < set_.ns; ++j)
        {
            Vec3 f, m;
            leading_edge(j, k, &f, &m);
            s.Fe += R*f;
            s.Me += R*m;
        }
        s.F += s.Fe;
        s.M += s.Me;
    }
    if(cf6_.cols()) for(int j = 0; j < lines(); ++j) {s.F -= cf6_.col(k*lines() + j).head(3); s.M -= cf6_.col(k*lines() + j).tail(3);}
    return s;
}

prop_load_sum propeller::blades() const
{
    prop_load_sum s;
    for(int k = 0; k < geo_.blades; ++k)
    {
        const prop_load_sum b = blade(k);
        s.F += b.F; s.M += b.M; s.Ff += b.Ff; s.Mf += b.Mf; s.Fe += b.Fe; s.Me += b.Me;
    }
    return s;
}

prop_load_sum propeller::hub() const
{
    prop_load_sum s;
    for(int k = 0; k < geo_.blades; ++k)
    {
        const prop_load_sum b = load(blade_.panels(), bem_.panels(), k);
        s.F += b.F; s.M += b.M;
    }
    return s;
}

std::vector<prop_surface> propeller::surface(bool with_hub) const
{
    const int n = with_hub ? bem_.panels() : blade_.panels();
    std::vector<prop_surface> s;
    s.reserve((size_t)n*geo_.blades);
    for(int k = 0; k < geo_.blades; ++k)
    {
        const Mat3 R = turn(angle(k));
        for(int i = 0; i < n; ++i)
        {
            const prop_panel &q = bem_.panel()[i];
            prop_surface p;
            p.y = R*q.c;
            p.v = omega_*std::hypot(q.c(1), q.c(2))*tangent(p.y);
            p.n = R*q.n;
            p.dS = q.S;
            p.p = set_.rho*bem_.pressure(i, k);
            if(unsteady_) p.u = p.v + R*bem_.velocity(i, k);
            s.push_back(p);
        }
    }
    return s;
}

double propeller::potential(const Vec3 &X, const MatX *wake) const {return bem_.potential(turn(angle()).transpose()*X, wake);}

Vec3 propeller::velocity(const Vec3 &X, double core, double turned, bool hub, const MatX *wake) const
{
    const Mat3 R = turn(angle() + turned);
    return R*bem_.gradient(R.transpose()*X, core, hub ? -1 : blade_.panels(), wake);
}

}
