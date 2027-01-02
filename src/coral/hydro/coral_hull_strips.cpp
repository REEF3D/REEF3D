/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2027 Hans Bihs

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
#include"coral/hydro/coral_hull_strips.h"
#include"coral/core/coral_model.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>

namespace coral
{

hull_strips::hull_strips(const model &m, int body, const std::vector<strip_section> &sec, std::function<Vec6(double)> A3,
                         std::function<Vec6(double)> B3, std::shared_ptr<const wave_field> w, bool drag, bool speed, double tau,
                         const std::string &name)
    : name_(name), b_(body), sec_(sec), A3_(A3), B3_(B3), w_(w), drag_(drag), speed_(speed), tau_(tau)
{
    if(!w_ || w_->components().empty()) throw std::runtime_error("coral::hull_strips: no waves");
    if(sec_.empty() || !A3_ || !B3_ || !(tau_ > 0.0)) throw std::runtime_error("coral::hull_strips: sections, coefficients and tau > 0 are needed");
    double sum = 0.0;
    for(const strip_section &q : sec_) {s_.push_back(m.body(body).to_body(q.p)); sum += q.share;}
    if(!(sum > 0.0)) throw std::runtime_error("coral::hull_strips: the sections have no breadth at the still water level");
    for(strip_section &q : sec_) q.share /= sum;
    // the direction of the waves, by the square of their vertical velocity
    double dx = 0.0, dy = 0.0, e0 = 0.0, e2 = 0.0;
    for(const wave_component &c : w_->components())
    {
        const double e = c.a*c.a*c.w*c.w;
        dx += e*std::cos(c.beta); dy += e*std::sin(c.beta);
        e0 += e; e2 += e*c.w*c.w;
    }
    if(!(std::hypot(dx, dy) > 0.0)) throw std::runtime_error("coral::hull_strips: the waves have no mean direction");
    dir_ = Vec3(dx, dy, 0.0).normalized();
    wg_ = std::sqrt(e2/e0);
    const size_t n = sec_.size();
    V_.assign(n, 0.0); m_ = q1_ = q2_ = V_;
    h_.assign(4, 0.0);
}

hull_strips::axes hull_strips::frame(const model &m) const
{
    const rigid_body &b = m.body(b_);
    axes a;
    a.x = b.R.col(0);
    a.e = Vec3(a.x.x(), a.x.y(), 0.0);
    a.e = a.e.norm() > 1.0e-6 ? Vec3(a.e.normalized()) : Vec3(Vec3::UnitX());
    a.y = Vec3::UnitZ().cross(a.e);
    a.n = Vec3::UnitZ() - a.x.z()*a.x;
    a.n = a.n.norm() > 1.0e-6 ? Vec3(a.n.normalized()) : Vec3(Vec3::UnitZ());
    a.U = b.v.dot(a.e);
    a.VU = a.U*a.n.dot(a.e);
    return a;
}

std::vector<double> hull_strips::velocity(const model &m, double t, std::vector<char> *wet) const
{
    const rigid_body &b = m.body(b_);
    const Vec3 n = frame(m).n;
    std::vector<double> V(sec_.size(), 0.0);
    for(size_t k=0; k<sec_.size(); ++k)
    {
        const Vec3 P = b.point(s_[k]);
        if(wet) (*wet)[k] = P.z() - sec_[k].keel < w_->elevation(P.x(), P.y(), t);
        Vec3 u, du;
        double p;
        w_->kinematics(Vec3(P.x(), P.y(), std::min(sec_[k].p.z(), 0.0)), t, u, du, p);
        V[k] = n.dot(b.point_velocity(s_[k]) - u);
    }
    return V;
}

double hull_strips::wave_number(double we, double Ud) const
{
    const double g = 9.81, h = w_->depth();
    // we(k) = w(k) - k Ud; ahead of the waves (Ud < 0) it rises with k; with them it has a maximum: the smaller root, or the k there
    const auto f = [&](double k) {return std::sqrt(g*k*(h > 0.0 ? std::tanh(k*h) : 1.0)) - k*Ud;};
    double lo = 0.0, hi = we*we/g + 1.0e-6;
    if(Ud > 0.0)
    {
        hi = g/(4.0*Ud*Ud);
        if(f(hi) <= we) return hi;
    }
    else
        for(int i=0; i<60 && f(hi) < we; ++i) hi *= 2.0;
    for(int i=0; i<60; ++i)
    {
        const double k = 0.5*(lo + hi);
        (f(k) < we ? lo : hi) = k;
    }
    return 0.5*(lo + hi);
}

void hull_strips::initialize(const model &m, double t0)
{
    V_ = velocity(m, t0);
    m_ = V_;
    std::fill(q1_.begin(), q1_.end(), 0.0);
    q2_ = q1_;
    std::fill(h_.begin(), h_.end(), 0.0);
    F_.setZero(); N_ = we_ = 0.0;
    mu_ = frame(m).VU;
    mv_ = I_ = mi_ = d_ = 0.0;
    for(size_t k=0; k<V_.size(); ++k) mv_ += sec_[k].share*V_[k];
    t_ = t0_ = t0;
    started_ = true;
}

void hull_strips::commit(const model &m, double t, double dt)
{
    if(!started_) {initialize(m, t); return;}
    if(!(dt > 0.0)) return;
    // the running means start as true means over the time so far, so that the first value does not stay in them for long
    const double T = std::max(t - t0_, dt), c = std::max(1.0 - std::exp(-dt/tau_), dt/T);
    // the speed terms: the integral of the fluctuation (it forgets over 2 tau) and the means
    {
        const std::vector<double> V = velocity(m, t);
        double v = 0.0;
        for(size_t k=0; k<V.size(); ++k) v += sec_[k].share*V[k];
        mu_ += c*(frame(m).VU - mu_);
        mv_ += c*(v - mv_);
        I_ = (I_ + 0.5*dt*ramp(t)*(d_ + v - mv_))*std::exp(-0.5*dt/tau_);
        if(T > tau_) mi_ += std::max(1.0 - std::exp(-0.5*dt/tau_), dt/(T - tau_ + dt))*(I_ - mi_);
        d_ = v - mv_;
        t_ = t;
    }
    std::vector<char> wet(sec_.size(), 1);
    const std::vector<double> V = velocity(m, t, &wet);
    const double r = ramp(t), cp = 1.0 - std::exp(-dt/tau_);
    double P = 0.0, E = 0.0, A = 0.0;
    for(size_t k=0; k<V.size(); ++k)
    {
        const double d0 = V_[k] - m_[k];
        m_[k] += c*(V[k] - m_[k]);
        const double d = V[k] - m_[k], a = (d - d0)/dt;
        if(r <= 0.0) continue;
        q1_[k] += cp*((wet[k] ? d*d : 0.0) - q1_[k]); q2_[k] += cp*(q1_[k] - q2_[k]);
        P += sec_[k].share*q2_[k]; E += sec_[k].share*d*d; A += sec_[k].share*a*a;
    }
    h_[0] += cp*(E - h_[0]); h_[1] += cp*(h_[0] - h_[1]);
    h_[2] += cp*(A - h_[2]); h_[3] += cp*(h_[2] - h_[3]);
    V_ = V;
    F_.setZero(); N_ = we_ = 0.0;
    if(!(P > 0.0) || !(h_[1] > 0.0) || !(h_[3] > 0.0)) return;
    we_ = std::sqrt(h_[3]/h_[1]);
    if(!drag_) return;
    const rigid_body &b = m.body(b_);
    const double w = t - t0_ > 2.0*tau_ ? we_ : frequency(m);
    // the running mean takes 1/(1 + (w_e tau)^2) of the energy of the waves with it
    const double K = wave_number(w, b.v.dot(dir_))/w*std::max(0.0, B3_(w)(2))*(1.0 + 1.0/(w*w*tau_*tau_));
    F_ = K*P*dir_;                       // (P comes in with the running means)
    for(size_t k=0; k<V.size(); ++k)
        N_ += (b.point(s_[k]) - b.x).cross(Vec3(K*sec_[k].share*q2_[k]*dir_)).z();
}

double hull_strips::frequency(const model &m) const
{
    // of the waves met at the hull's speed, by the square of their vertical velocity
    const Vec3 &v = m.body(b_).v;
    double e0 = 0.0, e2 = 0.0;
    for(const wave_component &c : w_->components())
    {
        const double e = c.a*c.a*c.w*c.w, we = c.w - c.k*(v.x()*std::cos(c.beta) + v.y()*std::sin(c.beta));
        e0 += e; e2 += e*we*we;
    }
    return std::max(0.2*wg_, std::sqrt(e2/e0));
}

Vec6 hull_strips::speed_terms(const model &m, double t) const
{
    const axes a = frame(m);
    const rigid_body &b = m.body(b_);
    const double w = frequency(m);
    const Vec6 M = A3_(w), B = B3_(w), M0 = A3_(wg_), B0 = B3_(wg_);
    const std::vector<double> V = velocity(m, t);
    // V_U is uniform along the hull; the water's velocity w, dw/dt and U dw/dx are not: their sums and first moments along the hull
    const double au = a.U*b.omega_global().dot(a.y), e = 1.0/(w*w*tau_);
    double vu = a.VU - mu_;
    double v = 0.0, xs = 0.0;
    Vec3 g = Vec3::Zero(), xg = Vec3::Zero();
    for(size_t i=0; i<V.size(); ++i)
    {
        const Vec3 P = b.point(s_[i]), p(P.x(), P.y(), std::min(sec_[i].p.z(), 0.0));
        Mat3 G;
        Vec3 sl, u, du;
        double pr;
        w_->gradients(p, t, G, sl);
        w_->kinematics(p, t, u, du, pr);
        const double q = sec_[i].share, x = (P - b.x).dot(a.x);
        const Vec3 y = q*Vec3(a.n.dot(u), a.n.dot(du), a.U*a.n.dot(G*a.e));
        g += y; xg += x*y; xs += x*q;
        v += q*V[i];
    }
    v -= mv_;
    double I = I_ - mi_ + 0.5*(t - t_)*ramp(t)*(d_ + v);
    // the running means put the fluctuations ahead by 1/(w tau), the integral by twice that: back to their phase at w
    vu -= e*(au - vu/tau_);
    I -= 2.0*e*v;
    v += I/tau_;
    const auto dif = [&](int j, const Vec3 &c) {return M(j)*(c(1) + c(2)) + B(j)*c(0) - M0(j)*c(1) - B0(j)*c(0);};
    Vec6 F = Vec6::Zero();
    // the pitch moment: of a uniform velocity that of the database, the rest along the sections
    for(int j : {1, 2, 3, 4}) F(j) = dif(j, g) - M(j)*au - B(j)*vu;
    F(4) += a.U*(M(2)*v + B(2)*I) - dif(2, xg - xs*g);
    F(5) = -a.U*(M(1)*v + B(1)*I);
    return ramp(t)*F;
}

double hull_strips::ramp(double t) const
{
    const double x = std::min(1.0, std::max(0.0, (t - t0_)/tau_ - 1.0));
    return x*x*(3.0 - 2.0*x);
}

void hull_strips::eval(const model &m, double t, VecX &f) const
{
    m.add_force(f, b_, m.body(b_).x, F_);
    m.add_moment(f, b_, Vec3(0.0, 0.0, N_));
    if(!speed_) return;
    const Vec6 F = speed_terms(m, t);
    const axes a = frame(m);
    // upright and not with the pitching hull: turned with her they had a horizontal mean, one part only of the drag of the waves
    m.add_force(f, b_, m.body(b_).x, F(1)*a.y + F(2)*Vec3::UnitZ());
    m.add_moment(f, b_, F(3)*a.e + F(4)*a.y + F(5)*Vec3::UnitZ());
}

void hull_strips::save_state(std::vector<double> &s) const
{
    for(const std::vector<double> *v : {&V_, &m_, &q1_, &q2_, &h_}) s.insert(s.end(), v->begin(), v->end());
    s.insert(s.end(), {started_ ? 1.0 : 0.0, we_, N_, F_(0), F_(1), F_(2), mu_, mv_, I_, d_, t_, t0_, mi_});
}

bool hull_strips::load_state(const std::vector<double> &s, size_t &k)
{
    if(s.size() < k + 4*V_.size() + h_.size() + 13) return false;
    for(std::vector<double> *v : {&V_, &m_, &q1_, &q2_, &h_})
    {
        std::copy(s.begin() + k, s.begin() + k + v->size(), v->begin());
        k += v->size();
    }
    started_ = s[k] > 0.5; we_ = s[k+1]; N_ = s[k+2]; F_ = Vec3(s[k+3], s[k+4], s[k+5]);
    mu_ = s[k+6]; mv_ = s[k+7]; I_ = s[k+8]; d_ = s[k+9]; t_ = s[k+10]; t0_ = s[k+11]; mi_ = s[k+12];
    k += 13;
    return true;
}

void hull_strips::channel_names(std::vector<std::string> &c) const
{
    for(const char *x : {"X", "Y", "N", "we"}) c.push_back(name_ + "_" + x);
    if(speed_)
        for(const char *x : {"Fy", "Fz", "Mx", "My", "Mz"}) c.push_back(name_ + "_" + x);
}

void hull_strips::channel_values(const model &m, double t, std::vector<double> &v) const
{
    const rigid_body &b = m.body(b_);
    const double psi = std::atan2(b.R(1,0), b.R(0,0)), c = std::cos(psi), s = std::sin(psi);
    for(double x : {c*F_.x() + s*F_.y(), -s*F_.x() + c*F_.y(), N_, we_}) v.push_back(x);
    if(!speed_) return;
    const Vec6 F = speed_terms(m, t);
    for(int j=1; j<6; ++j) v.push_back(F(j));
}

}
