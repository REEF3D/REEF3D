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


// REEF3D::CORAL: cross-flow vortex-induced vibration of the dynamic mooring lines (Thorsen's synchronization
// model, as MoorDyn v2): the lift at the inner nodes and the shedding phases, which advance with the nodes in the
// Runge-Kutta sub-steps; and the coupled cross-flow and in-line model (viv_coupled). In its own file for the same reason
// as coral_mooring_friction.cpp.

#include"coral/mooring/coral_mooring.h"
#include<cmath>

namespace coral
{

// the lift of inner node i of line L: 1/2 rho d |vp| Cl cos(phi) (q x vp) sl with vp the relative flow normal to
// the line (vrn) and the phase phi of the running stage (vc_->ps); the phase rate 2 pi |vp| / d (cF + dF
// sin(phi_yd - phi)) into vc_->pd. phi_yd: the phase of the cross-flow motion, atan2(-ydd / rms(ydd), yd / rms(yd))
// with yd, ydd the node's velocity and last acceleration along q x vp / |vp|. The mean squares relax towards yd^2,
// ydd^2 with the time constant viv_tau (< 0: five shedding periods d / (cF |vp|)) over the sub-step vh_; upd:
// kept (MoorDyn: 500 of its time steps, the mean squares kept once per step)
Vec3 mooring_system::viv_lift(const line_t &L, int i, const Vec3 &vx, const Vec3 &q, const Vec3 &vrn, double sl,
                              bool upd) const
{
    const mooring_props &p = L.p;
    viv_t &V = *vc_;
    const double vp = vrn.norm();
    if(!(vp > 0.0))
    {
        V.pd[i] = 0.0;
        return Vec3::Zero();
    }
    const Vec3 qv = q.cross(vrn);
    const Vec3 e = qv/vp;
    const double yd = vx.dot(e), ydd = V.acc[i].dot(e);
    const double tau = p.viv_tau > 0.0 ? p.viv_tau : 5.0*p.d/(p.cF*vp);
    const double w = std::min(1.0, vh_/tau);
    const double y2 = V.y2[i] + w*(yd*yd - V.y2[i]);
    const double a2 = V.a2[i] + w*(ydd*ydd - V.a2[i]);
    if(upd)
    {
        V.y2[i] = y2;
        V.a2[i] = a2;
    }
    const double phi_yd = (y2 > 0.0 && a2 > 0.0) ? std::atan2(-ydd/std::sqrt(a2), yd/std::sqrt(y2)) : std::atan2(-ydd, yd);
    const double phi = V.ps[i];
    V.pd[i] = 2.0*M_PI*(p.cF + p.dF*std::sin(phi_yd - phi))*vp/p.d;
    return (0.5*p.rho*p.d*vp*p.Cl*std::cos(phi)*sl)*qv;
}

// the Strouhal number of a circular cylinder (Fey, Koenig and Eckelmann, Phys. Fluids 10, 1998: St = S + m / sqrt(Re),
// 47 < Re < 2e5) over that at Re 1e4, where the coefficients were measured; constant beyond (rough surfaces have no
// drag crisis with its high Strouhal numbers), 0 below Re 47 (no shedding)
static double strouhal_ratio(double Re)
{
    if(!(Re > 47.0))
        return 0.0;
    const double x = 1.0/std::sqrt(std::min(Re, 2.0e5));
    double St;
    if(Re < 180.0) St = 0.2684 - 1.0356*x;
    else if(Re < 230.0) St = 0.2437 - 0.8607*x;
    else if(Re < 360.0) St = 0.187 + (Re - 230.0)/130.0*0.0155;       // the transition of the wake
    else if(Re < 1300.0) St = 0.2257 - 0.4402*x;
    else if(Re < 5000.0) St = 0.2040 + 0.3364*x;
    else St = 0.1776 + 2.2023*x;
    return St/0.199623;
}

// the amplitude over the diameter d of a vibration with the mean squares v2, a2 of its velocity and acceleration at the
// shedding rate w (wd = w d), see viv_coupled
static double viv_amplitude(double v2, double a2, double wd, double d)
{
    const double a = std::min(std::sqrt(2.0*v2)/wd, std::sqrt(2.0*a2)*d/(wd*wd));
    return a <= 1.2 ? a : std::max(0.0, 2.4 - a);
}

// the added mass coefficient that a cylinder has beyond 1 while it vibrates at x = f d / |v|, less the part of the lift in phase
// with the acceleration, which the force law has already: VIVANA's curve (Gopalkrishnan's tests of a rigid cylinder that moves
// across the flow only, Re 1e4, 0.5 d: -0.6 below 0.15, 2 above 0.17, falling to 1 at 0.4) less that of the force law with
// Cl 1.15, cF 0.19, dF 0.07; 0 where the shedding does not follow the vibration
static double viv_added_mass(double x)
{
    static constexpr int n = 13;
    static constexpr double X[n] = {0.14, 0.15, 0.16, 0.165, 0.17, 0.175, 0.18, 0.19, 0.20, 0.21, 0.24, 0.27, 0.33};
    static constexpr double C[n] = {0.00, -0.44, -0.46, 0.41, 1.29, 1.33, 1.39, 1.33, 1.29, 1.00, 0.47, 0.15, 0.00};
    for(int k=0; k<n-1; ++k)
        if(x >= X[k] && x < X[k+1])
            return C[k] + (x - X[k])/(X[k+1] - X[k])*(C[k+1] - C[k]);
    return 0.0;
}

// the coupled model at inner node i of line L. The force of the vortices per length is that of the time-domain models of
// Thorsen, Ulveseter, Kim and co-workers (NTNU; VIVANA-TD):
//   1/2 rho d |v| [Cl f(ay) cos(phi) (q x v) + Cl_il f(ax) cos(phi_x) v]
// with v the relative flow normal to the line. The phase rates: dphi/dt = 2 pi |v| / d S (cF + dF sin(theta)) across,
// twice that + 2 pi |v| / d S dFx sin(theta_x) along the flow (theta, theta_x: the phases of the vibration velocities
// less those of the forces; S: strouhal_ratio), so the in-line force follows twice the cross-flow shedding, whatever
// frequency that locked in to, and synchronizes with the in-line motion around it.
// The vibration is the motion of the node less its slow motion vm (filtered over tau, five shedding periods), across and
// along the slow relative flow vs, so a cable that follows waves or its floater does not count as vibrating. ay, ax: its
// amplitudes over the diameter from the rms velocity and the rate of the phase w, sqrt(2) vrms/w, or from the rms
// acceleration, sqrt(2) arms/w^2, if that is less: the same for a synchronized vibration, much less for a motion that
// is slower than the shedding and passes the filter. Beyond 1.2 d, the most that vortices drive, they fade out (0 at
// 2.4 d): there something else moves the cable in a weak flow across it (viv_amplitude). The forces grow with them,
//   f = c0 + (1 - c0) min(1, a/a1), across c0 0.2, a1 0.4, along the flow c0 0.1, a1 0.07
// (a fixed cylinder sheds in short cells, a vibrating one along its length); the drag of the vibration limits them.
// Cl, c0, a1, cF 0.19 and dF 0.07 are fitted to the cross-flow excitation coefficients of VIVANA (from Gopalkrishnan's tests,
// rigid cylinder, Re 1e4) with Cdn 1.2, the in-line ones to VIVANA's in-line tables (preliminary there; a compromise between
// pure in-line vibration and that with a cross-flow one). The added mass across the
// flow changes with the frequency of the vibration (its rms acceleration over its rms velocity) and grows with the amplitude
// like the lift: viv_added_mass.
// A line also moves along the flow and then sheds more slowly than those cylinders (Strouhal number 0.14 to 0.16 instead of
// 0.2: Potts, Marcollo and Jayasinghe, J. Offshore Mech. Arct. Eng. 144, 2022; Chaplin et al., J. Fluids Struct. 21, 2005):
// cF and dF are 0.9 times those of the fit, and viv_added_mass is stretched with cF (cF 0.19 dF 0.07: the rigid cylinder). This
// 0.9 is chosen among 0.85, 0.9 and 1 with three tests (CORAL/validation 134), the rest is fitted to no riser or cable test
// The mean drag of a vibrating cylinder is 1 + 1.043 (2 Yrms/d)^0.65 times that of a fixed one (Vandiver 1983); what
// the relative velocity in the drag and the inclined lift do not give already acts along vs, without damping the vibration
Vec3 mooring_system::viv_coupled(const line_t &L, int i, const Vec3 &vx, const Vec3 &q, const Vec3 &vrn, double sl,
                                 bool upd) const
{
    static const double nu = 1.2e-6, c0y = 0.2, a1y = 0.4, c0x = 0.1, a1x = 0.07, dFx = 0.2;
    const mooring_props &p = L.p;
    viv_t &V = *vc_;
    const double vp = vrn.norm(), tp = 2.0*M_PI;
    V.pd[i] = V.pdx[i] = V.mc[i] = 0.0;
    const double S = strouhal_ratio(vp*p.d/nu);
    const double tau = p.viv_tau > 0.0 ? p.viv_tau : (S > 0.0 ? 5.0*p.d/(p.cF*S*vp) : 1.0e300);
    const double w = std::min(1.0, vh_/tau);
    // the slow motion, the slow relative flow and the vibration
    const Vec3 vm = V.vm[i] + w*(vx - V.vm[i]);
    if(upd)
        V.vm[i] = vm;
    const Vec3 vd = vx - vm;
    const Vec3 vs = vrn + vd - vd.dot(q)*q;
    const double vsn = vs.norm();
    if(!(S > 0.0) || !(vsn > 1.0e-3*vp))
    {
        if(upd)
            V.ay[i] = V.ax[i] = 0.0;
        return Vec3::Zero();
    }
    const Vec3 ex = vs/vsn, ey = q.cross(ex), ad = V.acc[i] - vd/tau;
    const double yd = vd.dot(ey), ydd = ad.dot(ey), xd = vd.dot(ex), xdd = ad.dot(ex);
    const double y2 = V.y2[i] + w*(yd*yd - V.y2[i]), a2 = V.a2[i] + w*(ydd*ydd - V.a2[i]);
    const double x2 = V.x2[i] + w*(xd*xd - V.x2[i]), b2 = V.b2[i] + w*(xdd*xdd - V.b2[i]);
    // sine and cosine of theta, the phase of the motion (velocity u, acceleration a, over their rms) less that of the force
    struct angle {double s, c;};
    auto theta = [](double u, double a, double u2, double a2, const angle &f) -> angle
    {
        double c = u, s = -a;
        if(u2 > 0.0 && a2 > 0.0) {c *= std::sqrt(a2); s *= std::sqrt(u2);}
        const double h = std::sqrt(c*c + s*s);
        if(h > 0.0) {c /= h; s /= h;}
        else {c = 1.0; s = 0.0;}
        return {s*f.c - c*f.s, c*f.c + s*f.s};
    };
    const angle fy{std::sin(V.ps[i]), std::cos(V.ps[i])}, fx{std::sin(V.psx[i]), std::cos(V.psx[i])};
    const angle ty = theta(yd, ydd, y2, a2, fy), tx = theta(xd, xdd, x2, b2, fx);
    const double ry = S*(p.cF + p.dF*ty.s), rx = 2.0*ry + S*dFx*tx.s;
    V.pd[i] = tp*vp/p.d*ry;
    V.pdx[i] = tp*vp/p.d*rx;
    const double ay = viv_amplitude(y2, a2, tp*vsn*ry, p.d), ax = viv_amplitude(x2, b2, tp*vsn*std::max(rx, ry), p.d);
    if(upd)
    {
        V.y2[i] = y2;
        V.a2[i] = a2;
        V.x2[i] = x2;
        V.b2[i] = b2;
        V.ay[i] = ay;
        V.ax[i] = ax;
    }
    const double gy = std::min(1.0, ay/a1y);
    if(y2 > 0.0)
        V.mc[i] = 0.25*M_PI*p.rho*p.d*p.d*sl*gy*viv_added_mass(std::sqrt(a2/y2)*p.d/(tp*vsn*S)*(0.19/p.cF));
    V.me[i] = ey;
    const double cy = p.Cl*(c0y + (1.0 - c0y)*gy);
    const double cx = p.Cl_il*(c0x + (1.0 - c0x)*std::min(1.0, ax/a1x));
    // the mean drag: less the parts of the drag's relative velocity and of the lift, inclined with the velocity
    const double sy = std::sqrt(0.5*y2)/vsn;
    const double cd = std::max(0.0, p.Cdn*(1.043*std::pow(std::sqrt(2.0)*ay, 0.65) - sy*sy) - cy*sy*ty.c);
    const double k = 0.5*p.rho*p.d*sl;
    return (k*vp*cy*fy.c)*q.cross(vrn) + (k*vp*cx*fx.c)*vrn + (k*cd*vsn)*vs;
}

// the phases of the inner nodes of the lines with VIV for stage k (-1: the sub-step's start)
void mooring_system::viv_stage(int k, double c) const
{
    viv_t &V = *vc_;
    for(const line_t &L : lines_)
    {
        if(!(L.p.Cl > 0.0))
            continue;
        for(int i=L.off+1; i<L.off+L.N; ++i)
        {
            V.ps[i] = k < 0 ? V.phi[i] : V.phi[i] + c*V.d[k][i];
            if(L.p.viv_coupled)
                V.psx[i] = k < 0 ? V.phx[i] : V.phx[i] + c*V.dx[k][i];
        }
    }
}

void mooring_system::viv_keep(int k) const
{
    viv_t &V = *vc_;
    for(const line_t &L : lines_)
    {
        if(!(L.p.Cl > 0.0))
            continue;
        for(int i=L.off+1; i<L.off+L.N; ++i)
        {
            V.d[k][i] = V.pd[i];
            if(L.p.viv_coupled)
                V.dx[k][i] = V.pdx[i];
        }
    }
}

// RK4 step of the phases (rates of stages 1-3 kept, stage 4 in pd), mapped to 0 .. 2 pi
void mooring_system::viv_advance(double h) const
{
    viv_t &V = *vc_;
    const double tp = 2.0*M_PI;
    for(const line_t &L : lines_)
    {
        if(!(L.p.Cl > 0.0))
            continue;
        for(int i=L.off+1; i<L.off+L.N; ++i)
        {
            double f = V.phi[i] + h/6.0*(V.d[0][i] + 2.0*V.d[1][i] + 2.0*V.d[2][i] + V.pd[i]);
            f -= tp*std::floor(f/tp);
            V.phi[i] = f;
            if(L.p.viv_coupled)
            {
                double g = V.phx[i] + h/6.0*(V.dx[0][i] + 2.0*V.dx[1][i] + 2.0*V.dx[2][i] + V.pdx[i]);
                g -= tp*std::floor(g/tp);
                V.phx[i] = g;
            }
        }
    }
}

void mooring_system::viv_resize(viv_t &V) const
{
    const size_t n = r_.size();
    V.phi.resize(n, 0.0);
    V.y2.resize(n, 0.0);
    V.a2.resize(n, 0.0);
    V.acc.resize(n, Vec3::Zero());
    V.ps.assign(n, 0.0);
    V.pd.assign(n, 0.0);
    for(int k=0; k<3; ++k)
        V.d[k].assign(n, 0.0);
    if(!viv2_)
        return;
    V.vm.resize(n, Vec3::Zero());
    for(std::vector<double> *q : {&V.phx, &V.x2, &V.b2, &V.ay, &V.ax})
        q->resize(n, 0.0);
    V.mc.assign(n, 0.0);
    V.me.assign(n, Vec3::Zero());
    V.psx.assign(n, 0.0);
    V.pdx.assign(n, 0.0);
    for(int k=0; k<3; ++k)
        V.dx[k].assign(n, 0.0);
}

// the start: phases 2 pi j / N over the inner nodes j of each line (MoorDyn), mean squares and accelerations zero;
// a node array that grew (a line failure: a new point) keeps the phases of the lines
void mooring_system::viv_start()
{
    viv_t &V = vv_;
    const bool fresh = V.phi.empty();
    viv_resize(V);
    if(!fresh)
        return;
    for(const line_t &L : lines_)
    {
        if(!(L.p.Cl > 0.0))
            continue;
        for(int j=1; j<L.N; ++j)
        {
            V.phi[L.off+j] = 2.0*M_PI*j/double(L.N);
            if(L.p.viv_coupled)
                V.phx[L.off+j] = 2.0*V.phi[L.off+j];
        }
    }
}

}
