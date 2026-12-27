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

#include"coral/heli/coral_heli_blades.h"
#include<algorithm>
#include<cmath>
#include<stdexcept>
#include<string>

namespace coral
{

namespace
{
    const double deg = M_PI/180.0;

    // lift and drag of the section: linear to 13 deg, a flat plate from 20 deg on
    void section(double alpha, double a, double cd0, double &cl, double &cd)
    {
        const double x = std::clamp((std::fabs(alpha) - 13.0*deg)/(7.0*deg), 0.0, 1.0), w = x*x*(3.0 - 2.0*x);
        const double s = std::sin(alpha), c = std::cos(alpha);
        cl = (1.0 - w)*a*alpha + w*2.0*s*c;
        cd = cd0 + w*2.0*s*s;
    }
}

heli_blades::heli_blades(const heli_blade_settings &s) : s_(s)
{
    auto fail = [](const char *why) {throw std::runtime_error(std::string("coral::heli_blades: ") + why);};
    if(s_.N < 3 || s_.N > heli_blade_state::most) fail("3 to 8 blades");
    if(!(s_.e >= 0.0) || !(s_.e < 0.5*s_.R)) fail("the flap hinge must be between the shaft and half the radius");
    if(!(s_.I > 0.0) || !(s_.S > 0.0) || !(s_.m > 0.0) || s_.S*s_.S > s_.I*s_.m*(1.0 + 1.0e-9)) fail("flap inertia, first moment and mass must be positive, S^2 not more than I m");
    A_ = M_PI*s_.R*s_.R;
    const double r0 = std::max(s_.cut*s_.R, s_.e), r1 = s_.B*s_.R;
    if(!(r1 > r0)) fail("no blade between the cut-out and the tip");
    // Gauss points, 8 of them
    static const double x[4] = {0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363},
                        w[4] = {0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
    for(int i=0; i<8; ++i)
    {
        const double q = i < 4 ? -x[3-i] : x[i-4], g = i < 4 ? w[3-i] : w[i-4];
        r_.push_back(0.5*(r0 + r1) + 0.5*(r1 - r0)*q);
        dr_.push_back(0.5*(r1 - r0)*g);
        lift_.push_back(true);
    }
    if(r1 < s_.R) {r_.push_back(0.5*(r1 + s_.R)); dr_.push_back(s_.R - r1); lift_.push_back(false);}
    nu_ = std::sqrt(1.0 + s_.e*s_.S/s_.I + s_.k/(s_.I*s_.omega*s_.omega));
    for(size_t i=0; i<r_.size(); ++i)
        if(lift_[i])
        {
            const double q = 0.5*s_.rho*s_.a*s_.chord*dr_[i]*(r_[i] - s_.e)/s_.I;
            mt_ += q*r_[i]*r_[i];
            mb_ += q*r_[i]*(r_[i] - s_.e);
        }
}

double heli_blades::hub_stiffness() const
{
    return 0.5*s_.N*(s_.e*s_.S*s_.omega*s_.omega + s_.k);
}

// (nu^2 - 1) b_c + m_b b_s = m_t th_c,  (nu^2 - 1) b_s - m_b b_c = m_t th_s  with b_c = -fwd, b_s = -left
void heli_blades::cyclic(double fwd, double left, double &tc, double &ts) const
{
    const double q = nu_*nu_ - 1.0;
    tc = (-q*fwd - mb_*left)/mt_;
    ts = (-q*left + mb_*fwd)/mt_;
}

void heli_blades::disc(const heli_blade_state &s, double &coning, double &fwd, double &left) const
{
    coning = fwd = left = 0.0;
    for(int j=0; j<s_.N; ++j)
    {
        const double p = s.psi + 2.0*M_PI*j/s_.N;
        coning += s.b[j]/s_.N;
        fwd -= 2.0*s.b[j]*std::cos(p)/s_.N;
        left -= 2.0*s.b[j]*std::sin(p)/s_.N;
    }
}

double heli_blades::factor(const heli_hub &h) const
{
    const Vec3 Vt = h.V - h.V.dot(h.n)*h.n;
    const double q = Vt.norm()/std::max(h.vG, 0.1);
    return 1.0/(1.0 + h.G0/(1.0 + q*q));
}

void heli_blades::sample(const heli_blade_state &s, const heli_hub &h, const air &u, field &F) const
{
    F.resize(size_t(s_.N)*r_.size());
    size_t k = 0;
    for(int j=0; j<s_.N; ++j)
    {
        const double p = s.psi + 2.0*M_PI*j/s_.N, cb = std::cos(s.b[j]), sb = std::sin(s.b[j]);
        const Vec3 er = std::cos(p)*h.f + std::sin(p)*h.l, es = cb*er + sb*h.n;
        for(double r : r_)
            F[k++] = u(h.p + s_.e*er + (r - s_.e)*es, s.t);
    }
}

void heli_blades::rates(const heli_blade_state &s, const heli_hub &h, double theta, double tc, double ts, const field &air_at, rate &d, heli_blade_loads *out) const
{
    const Vec3 w = h.w + s_.omega*h.n, wd = h.wd + s_.omega*h.w.cross(h.n), ag = h.a - h.g;
    auto acc = [&](const Vec3 &x) {return Vec3(wd.cross(x) + w.cross(w.cross(x)));};
    const double kG = factor(h), T0 = 1.0/s_.R;
    double T = 0.0, Mf = 0.0, Ml = 0.0, Q = 0.0, amax = 0.0;
    Vec3 F = Vec3::Zero(), M = Vec3::Zero();
    size_t k = 0;
    for(int j=0; j<s_.N; ++j)
    {
        const double p = s.psi + 2.0*M_PI*j/s_.N, cp = std::cos(p), sp = std::sin(p), cb = std::cos(s.b[j]), sb = std::sin(s.b[j]);
        const Vec3 er = cp*h.f + sp*h.l, et = cp*h.l - sp*h.f, es = cb*er + sb*h.n, eb = cb*h.n - sb*er;
        const double pitch = theta + tc*cp + ts*sp, vh = s.vf*cp + s.vl*sp;
        const Vec3 vr = h.v + w.cross(s_.e*er), we = w.cross(es) + s.bd[j]*eb;
        double Mb = 0.0;
        Vec3 Fa = Vec3::Zero(), Ma = Vec3::Zero();
        for(size_t i=0; i<r_.size(); ++i)
        {
            const double x = r_[i] - s_.e, q = r_[i]*T0;
            const Vec3 W = vr + x*we - air_at[k++];
            const double Ut = W.dot(et), Up = W.dot(eb) + (kG*s.v0 + q*vh)*cb;
            const double U = std::hypot(Ut, Up);
            const double al = std::remainder(pitch + s_.twist*(q - 0.75) - std::atan2(Up, Ut), 2.0*M_PI);
            double cl, cd;
            section(al, s_.a, s_.cd0, cl, cd);
            if(!lift_[i]) cl = 0.0;
            const double g = 0.5*s_.rho*s_.chord*dr_[i]*U;
            const double fb = g*(cl*Ut - cd*Up), ft = g*(-cl*Up - cd*Ut);           // along e_b and in the direction of the turning
            const Vec3 dF = fb*eb + ft*et;
            Mb += x*fb;
            Fa += dF;
            Ma += x*es.cross(dF);
            const double L = g*cl*Ut*cb;
            T += L;
            Mf += L*q*cp;
            Ml += L*q*sp;
            Q -= r_[i]*ft;
            if(q > 0.5 && lift_[i]) amax = std::max(amax, std::fabs(al));
        }
        const double bdd = (Mb - eb.dot(s_.S*ag + acc(s_.e*s_.S*er + s_.I*es)) - s_.k*s.b[j])/s_.I;
        d.bd[j] = s.bd[j];
        d.bdd[j] = bdd;
        if(out)
        {
            const Vec3 ez = er.cross(h.n);                                          // the flap axis
            const Vec3 H = Fa - acc(s_.m*s_.e*er + s_.S*es) - 2.0*w.cross(s_.S*s.bd[j]*eb) - s_.S*(bdd*eb - s.bd[j]*s.bd[j]*es);
            // about the hinge: what the hinge does not let go (lag and torsion), and the spring
            Vec3 Mh = Ma - es.cross(s_.S*ag + acc(s_.e*s_.S*er + s_.I*es) + 2.0*w.cross(s_.I*s.bd[j]*eb) + s_.I*bdd*eb);
            Mh -= Mh.dot(ez)*ez;
            F += H;
            M += s_.e*er.cross(H) + Mh + s_.k*s.b[j]*ez;
        }
    }
    // dynamic inflow, axes: aft (the way the air goes over the disc) and across it
    const double Vn = h.V.dot(h.n);
    const Vec3 Vt = h.V - Vn*h.n;
    const double mu = Vt.norm(), lam = Vn + kG*s.v0, VT = std::max(std::hypot(mu, lam), 0.01*s_.omega*s_.R);
    const double V1 = std::max((mu*mu + (lam + kG*s.v0)*lam)/VT, 0.25*VT);
    const double cx = std::fabs(lam)/std::max(std::hypot(mu, lam), 1.0e-9), X = std::sqrt(std::max(1.0 - cx, 0.0)/(1.0 + cx));
    const Vec3 ea = mu > 1.0e-6 ? Vec3(-Vt/mu) : Vec3(-h.f);
    const double af = ea.dot(h.f), al = ea.dot(h.l);
    const double Fa = Mf*af + Ml*al, Fb = -Mf*al + Ml*af, va = s.vf*af + s.vl*al, vb = -s.vf*al + s.vl*af;
    // L = [1/2, -c; c, 4 cos/(1 + cos)] for (v_0, v_a), c = 15 pi/64 X; across 4/(1 + cos)
    const double c = 15.0*M_PI/64.0*X, L2 = 4.0*cx/(1.0 + cx), det = 0.5*L2 + c*c, m = s_.rho*A_*s_.R;
    const double r0 = VT*(L2*s.v0 + c*va)/det, r1 = V1*(-c*s.v0 + 0.5*va)/det, r2 = V1*vb*(1.0 + cx)/4.0;
    const double m0 = 8.0/(3.0*M_PI), m1 = 16.0/(45.0*M_PI);
    d.v0 = (T - s_.rho*A_*r0)/(m0*m);
    const double da = (Fa - s_.rho*A_*r1)/(m1*m), db = (Fb - s_.rho*A_*r2)/(m1*m);
    d.vf = da*af - db*al;
    d.vl = da*al + db*af;
    if(out)
    {
        out->F = F;
        out->M = M - M.dot(h.n)*h.n;
        out->T = T; out->Q = Q; out->kG = kG; out->alpha = amax;
    }
}

heli_blade_state heli_blades::advance(const heli_blade_state &s0, double t, const heli_hub &h, double theta, double tc, double ts, const air &u) const
{
    heli_blade_state s = s0;
    const double dt = t - s0.t;
    if(!(dt > 0.0)) return s;
    const int n = std::max(1, int(std::ceil(dt*s_.omega/(6.0*deg) - 1.0e-9)));
    const double k = dt/n;
    field air_at;
    rate q[4];
    auto moved = [&](const rate &r, double c)
    {
        heli_blade_state x = s;
        x.t += c; x.psi += s_.omega*c;
        for(int j=0; j<s_.N; ++j) {x.b[j] += c*r.bd[j]; x.bd[j] += c*r.bdd[j];}
        x.v0 += c*r.v0; x.vf += c*r.vf; x.vl += c*r.vl;
        return x;
    };
    for(int i=0; i<n; ++i)
    {
        heli_blade_state mid = s;
        mid.t += 0.5*k; mid.psi += 0.5*k*s_.omega;
        sample(mid, h, u, air_at);
        rates(s, h, theta, tc, ts, air_at, q[0], nullptr);
        rates(moved(q[0], 0.5*k), h, theta, tc, ts, air_at, q[1], nullptr);
        rates(moved(q[1], 0.5*k), h, theta, tc, ts, air_at, q[2], nullptr);
        rates(moved(q[2], k), h, theta, tc, ts, air_at, q[3], nullptr);
        rate r;
        for(int j=0; j<s_.N; ++j)
        {
            r.bd[j] = (q[0].bd[j] + 2.0*(q[1].bd[j] + q[2].bd[j]) + q[3].bd[j])/6.0;
            r.bdd[j] = (q[0].bdd[j] + 2.0*(q[1].bdd[j] + q[2].bdd[j]) + q[3].bdd[j])/6.0;
        }
        r.v0 = (q[0].v0 + 2.0*(q[1].v0 + q[2].v0) + q[3].v0)/6.0;
        r.vf = (q[0].vf + 2.0*(q[1].vf + q[2].vf) + q[3].vf)/6.0;
        r.vl = (q[0].vl + 2.0*(q[1].vl + q[2].vl) + q[3].vl)/6.0;
        s = moved(r, k);
    }
    s.t = t;
    s.psi = std::fmod(s0.psi + s_.omega*dt, 2.0*M_PI);
    return s;
}

heli_blade_loads heli_blades::loads(const heli_blade_state &s, const heli_hub &h, double theta, double tc, double ts, const air &u) const
{
    field air_at;
    sample(s, h, u, air_at);
    rate r;
    heli_blade_loads q;
    rates(s, h, theta, tc, ts, air_at, r, &q);
    return q;
}

}
