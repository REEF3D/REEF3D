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

#include"6DOF_brain.h"
#include<cmath>
#include<algorithm>

namespace
{
    // times in tail beats of the gait (seconds at f0 = 1 Hz), speeds in L f0 (m/s for L = 1 m and f0 = 1 Hz): a body of
    // another size and frequency makes the same decisions in its own units (patch 0035; before, these were seconds
    // and m/s)
    const double brain_tau = 1.5;          // time to turn onto the wanted heading [1/f0]
    const double brain_kturn = 1.3;        // default turn rate of the gait: omega = k b U_w/L (U_w through the water)
    const double brain_slow = 1.5;         // slower within this distance of the target [L]
    const double brain_arrive = 0.25;      // at the target within this distance [L]
    const double brain_front = 0.35;       // the head stations of the lateral line: s/L below
    const double brain_tauu = 0.8;         // default response time of the swimming speed to the gait (X 201) [1/f0]
    const double brain_s0 = 0.5;           // default prior of the stride per tail beat at full amplitude [L]
    const double brain_tfloor = 2.5;       // the speed for a turn: the turn in this time at b_max [1/f0]
    const double brain_psifloor = 1.0;     // ... beyond this angle to the wanted heading [rad]
    const double brain_reaff = 0.5;        // head pressure difference of a turn: -reaff b q_w
    const double brain_burst = 0.5;        // a gliding fish beats again beyond this distance of the target [L]
    const double brain_tauc0 = 2.0;        // prior of the coasting time: the speed of a glide decays with it [1/f0]
    const double brain_cknown = 0.2;       // a glide: the current known within this (sqrt of its variance) [L f0]
    const int brain_nknown = 3;            // a glide at the target: the filter updated this many times at least
    const double brain_cdrift = 0.1;       // ... and its drift over the coasting time below this [L]
    const double brain_brake = 2.5;        // braking while gliding: the body bent with this bias (0: no braking)
    const double brain_uesc = 0.3;         // an escape: the pressures in units of q at this speed at least [L f0]
    const double brain_c0 = 0.3;           // the filter: the prior spread of the current [L f0]
    const double brain_noise = 0.07;       // ... the noise of the ground velocity of an interval [L f0]
    const double brain_cwalk = 2.5e-3;     // ... the random walk of the current [(L f0)^2 f0]
    const double brain_swalk = 1.0e-4;     // ... the random walk of the stride (0.3 s0 spread) [f0]
    const double brain_tdec = 0.5;         // the decisions: every half tail beat, at most this apart [1/f0]
    const double brain_tT = 1.0;           // the velocity of the target seen: smoothed over this time [1/f0]
    const double brain_cstart[4] = {0.08, 0.15, 0.2, 0.4};   // the C-start: the bend in, the bend held, the release, the next decision [1/f0]
    const double brain_refr = 2.0;         // ... no new escape for this time [1/f0]
    const double brain_snout = 0.1;        // the speed through the water from the probes of the lateral line ahead of this [L]
    const double brain_pnoise = 0.03;      // ... their noise over an interval [L f0]
    const double brain_slip = 0.06;        // ... with them: the noise of the ground velocity across the axis (the sideslip) [L f0]
    const double brain_smodel = 0.1;       // ... the error of the model of the speed of the gait, relative, for the stride
    const double brain_beta0 = 0.2;        // ... the prior spread of the slip beta (velocity across over along the axis)
    const double brain_bwalk = 1.0e-3;     // ... its random walk [f0]
    const double brain_tesc[2] = {0.1, 0.5};   // the escape: the head signals over these windows, every time step [1/f0]:
                                               // the short one above 2 th_esc (a brief strong stimulus), the long one
                                               // above th_esc (as the mean over half a tail beat at the decisions before)
    const double brain_flee[2] = {1.5, 4.0};   // the flight from a sound: its speed [f0 s L], on after the last sound for [1/f0]
    const double brain_scent[3] = {5.0, 1.0472, 0.05};     // smell: the turn towards the stronger nostril [rad], at most [rad]; a current it reads as one [L f0]
    const double brain_cast[4] = {1.0, 0.75, 0.3, 2.0};    // the cast: starts after [1/f0], its width and what it grows by [L], the fall back [U_des], no turn at an obstacle within [1/f0] of the last
    const double brain_gap = 0.12;         // the way through a gap: the half width that the body needs [L]
    const double brain_leave[5] = {4.0, 0.5, 2.4, 1.0, 10.0};  // stuck at a wall: no further than [L] (the 2nd) in [1/f0] (the 1st); it leaves
                                           // by the angle to its wanted heading [rad], [L] further each time that it is stuck there, for at most [1/f0] each
    const double brain_spot[6] = {0.5, 2.5, 0.8, 5.0, 0.35, 2.0};  // ... with the wall at its snout it turns on the spot: the amplitude and the bias of the C-start, down
                                           // to this angle [rad]; turned by less than [rad] in [1/f0] (the 5th in the 4th), it drifts with the water for [1/f0]
    const double brain_loop[2] = {2.0, 25.0};      // ... it circles: no further than [L] in [1/f0]
    const double brain_mem[3] = {0.75, 100.0, 1.5};  // ... it knows a place again within [L], for [1/f0], and gives up there after [1/f0]
    const double brain_cd = 0.1;           // ... not while the bias is more than this off the target of the last decision
                                           // (the own bending: the corollary discharge, validation 28)
}

sixdof_brain::sixdof_brain(double U_des, double b_max, double D_vis, double th_esc, double f0, double L, double rho,
                           double t_start, int lateral, const std::vector<target_point> &tp, double s0, double k_turn,
                           double tau_u, double tau_d, double n_u, double n_d, double s_sd, double tau_c, double kappa,
                           double C_d)
             : Udes_(U_des), bmax_(b_max>0.0 ? b_max : 1.0), Dvis_(D_vis), the_(th_esc), f0_(f0), L_(L), rho_(rho),
               tstart_(t_start), s0_(s0>0.0 ? s0 : brain_s0), kturn_(k_turn!=0.0 ? k_turn : brain_kturn),
               tauu_(tau_u>0.0 ? tau_u : brain_tauu/f0), taud_(tau_d>0.0 ? tau_d : brain_tauu/f0),
               nu_(std::max(0.0, n_u)), nd_(n_d>0.0 ? n_d : std::max(0.0, n_u)),
               ssd_(std::max(0.0, s_sd)), tc0_(tau_c>0.0 ? tau_c : brain_tauc0/f0), tf_(1.0/f0), uf_(L*f0),
               kap_(kappa), cd_(std::max(0.0, C_d)), lat_(lateral), tp_(tp)
{
    std::stable_sort(tp_.begin(), tp_.end(), [](const target_point &a, const target_point &b) {return a.t<b.t;});
    t_start_ = tstart_;
}

double sixdof_brain::glide_speed(double u0, double dt, double g, bool drag, double L)
{
    // exponential: g the coasting time; the drag law (X 209): g the drag coefficient, dU/dt = -g U|U|/L
    return drag ? u0/(1.0 + g*u0*dt/L) : u0*std::exp(-dt/g);
}

double sixdof_brain::glide_learn(double u0, double u1, double dt, bool drag, double L, double tf, double g0)
{
    // the constant that takes u0 to u1 in dt: the coasting time within 0.5-30 T, or the drag coefficient within
    // 0.1-10 times its prior g0
    if(!drag)
    return std::min(30.0*tf, std::max(0.5*tf, dt/std::log(u0/u1)));
    return std::min(10.0*g0, std::max(0.1*g0, L*(1.0/u1 - 1.0/u0)/dt));
}

double sixdof_brain::glide_dist(double u0, double u1, double g, bool drag, double L)
{
    if(u0<=u1)
    return 0.0;
    return drag ? L/g*std::log(u0/u1) : (u0 - u1)*g;
}

double sixdof_brain::glide_reach(double u0, double umin, double g, double L)
{
    // the drag law turning linear below umin, dU/dt = -g U (U + umin)/L: to rest
    return (u0>0.0) ? L/g*std::log(1.0 + u0/umin) : 0.0;
}

const std::vector<double> &sixdof_brain::rays()
{
    static const double d = 3.14159265358979323846/180.0;
    static const std::vector<double> r = {0.0, 25.0*d, -25.0*d, 50.0*d, -50.0*d, 75.0*d, -75.0*d};
    return r;
}

Eigen::Vector3d sixdof_brain::target(double t) const
{
    // linear in t between the points, constant before the first and after the last
    if(tp_.empty())
    return c_;

    if(t<=tp_.front().t)
    return Eigen::Vector3d(tp_.front().x, tp_.front().y, tp_.front().z);

    for(size_t k=1; k<tp_.size(); ++k)
    if(t<=tp_[k].t)
    {
        const target_point &a = tp_[k-1], &b = tp_[k];
        const double w = (b.t>a.t) ? (t - a.t)/(b.t - a.t) : 1.0;
        return Eigen::Vector3d(a.x + w*(b.x - a.x), a.y + w*(b.y - a.y), a.z + w*(b.z - a.z));
    }

    return Eigen::Vector3d(tp_.back().x, tp_.back().y, tp_.back().z);
}

void sixdof_brain::sense(double dt, const Eigen::Vector3d &ax, const Eigen::Vector3d &lat, const Eigen::Vector3d &c,
                         const Eigen::Vector3d &U, const std::vector<double> *ll_p, const std::vector<double> &ll_s,
                         const std::vector<int> &ll_side, const std::vector<double> *ll_ua)
{
    T_ += dt;
    ax_ += dt*ax;
    lt_ += dt*lat;
    Uax_ += dt*U.dot(ax);
    c_ = c;

    if(ll_p!=nullptr && !ll_p->empty())
    {
        if(llp_.size()!=ll_p->size())
        llp_.assign(ll_p->size(),0.0);

        for(size_t q=0; q<ll_p->size(); ++q)
        llp_[q] += dt*(*ll_p)[q];

        // the fluid velocity along the axis relative to the hull at the probes (B1, patch 0039)
        if(ll_ua!=nullptr && ll_ua->size()==ll_p->size())
        {
            if(llua_.size()!=ll_ua->size())
            llua_.assign(ll_ua->size(),0.0);
            for(size_t q=0; q<ll_ua->size(); ++q)
            llua_[q] += dt*(*ll_ua)[q];
        }

        llT_ += dt;
        lls_ = ll_s;
        llside_ = ll_side;
        llnow_ = *ll_p;
    }
    else
    llnow_.clear();

    dtl_ = dt;
    axn_ = ax;
    Un_ = U;
}

bool sixdof_brain::head_signals(const std::vector<double> &p, double q, double b, double &dpl, double &phd) const
{
    // the lateral line at the head: the pressure difference across (p+ - p-) and the excess of the head pressure over
    // the mean of all probes, in units of q through the water; the signal of the own turn (-reaff b q) removed
    dpl = phd = 0.0;

    if(p.empty() || p.size()!=lls_.size() || p.size()!=llside_.size())
    return false;

    double dsum = 0.0, hsum = 0.0, asum = 0.0;
    int nd = 0, nh = 0;

    for(size_t k=0; k<p.size(); ++k)
    {
        asum += p[k];

        if(lls_[k]<brain_front)
        {
            dsum += llside_[k]*p[k];
            hsum += p[k];
            ++nh;

            if(llside_[k]>0)
            ++nd;
        }
    }

    if(nd==0 || nh==0)
    return false;

    dpl = (dsum/nd)/q + brain_reaff*b;
    phd = (hsum/nh - asum/double(p.size()))/q;
    return true;
}

sixdof_brain::decision sixdof_brain::reflex(double t, double f, double a, double b)
{
    // the escape, every time step on the head signals of the last 0.1 T (above 2 th_esc) and of the last 0.5 T (above
    // th_esc) (patch 0036; before, at the decisions on the mean over half a tail beat: up to 0.5 s late, and a short
    // stimulus diluted). Not while the body bends
    // on its own: the bias more than brain_cd off the target of the last decision, gliding, braking or in a C-start
    // (the pressures of the own bending, added mass included, are far above the stimulus; the window starts again)
    decision d;
    d.t = t;

    // q through the water now: the speed along the axis over the ground less the current read
    const int nrm = (lat_==1) ? 2 : 1, p1 = (nrm==1) ? 2 : 1;
    Eigen::Vector3d e = axn_;
    e(nrm) = 0.0;
    const double en = e.norm();
    const double uw = (en>0.0) ? (Un_.dot(e) - (kf_x_[1]*e(0) + kf_x_[2]*e(p1)))/en : 0.0;
    const double q = 0.5*rho_*std::pow(std::max(uw, 0.1*uf_), 2.0);
    double dpl, phd;

    if(the_<=0.0 || !kf_on_ || !head_signals(llnow_, q, b, dpl, phd))
    return d;

    if(std::fabs(b - bdec_)>brain_cd || a<0.95 || adec_<0.95 || glide_)
    {
        esc_.clear();
        return d;
    }

    esc_.push_back(dtl_);
    esc_.push_back(dpl);
    esc_.push_back(phd);

    // the windows: the last brain_tesc T, the newest steps first (the oldest steps dropped while the rest still covers
    // the long window)
    const double tws = brain_tesc[0]*tf_, twl = brain_tesc[1]*tf_;
    double T = 0.0;
    for(size_t k=0; k<esc_.size(); k+=3)
    T += esc_[k];
    while(esc_.size()>3 && T - esc_[0]>=twl*(1.0 - 1.0e-9))
    {
        T -= esc_[0];
        esc_.erase(esc_.begin(), esc_.begin()+3);
    }

    if(t<refr_)
    return d;

    // the pressures against q at brain_uesc at least: at a low speed (the start, a station) the pressures of the
    // own turns and of the start-up are large against q of that speed, and they are no stimulus
    const double qesc = q/std::max(q, 0.5*rho_*std::pow(brain_uesc*uf_, 2.0));

    double dm = 0.0, hm = 0.0, Tw = 0.0;
    bool fire = false;
    for(size_t k=esc_.size(); k>=3; k-=3)
    {
        Tw += esc_[k-3];
        dm += esc_[k-3]*esc_[k-2];
        hm += esc_[k-3]*esc_[k-1];

        // the short window (2 th_esc), then the long one (th_esc)
        const bool shrt = Tw>=tws*(1.0 - 1.0e-9) && Tw - esc_[k-3]<tws*(1.0 - 1.0e-9);
        const bool lng = Tw>=twl*(1.0 - 1.0e-9);
        if(shrt || lng)
        {
            const double th = shrt ? 2.0*the_ : the_;
            if(std::fabs(dm/Tw)*qesc>th || hm/Tw*qesc>th)
            {
                fire = true;
                break;
            }
        }
        if(lng)
        break;
    }

    if(!fire)
    return d;

    dm /= Tw;
    hm /= Tw;

    // a C-start away from the side of the higher pressure, out of the cycle of the decisions
    const double fmx = fmax();
    const double sg = (dm>=0.0) ? 1.0 : -1.0;
    d.on = true;
    d.f = f; d.a = 0.5; d.b = -2.5*sg; d.ts = brain_cstart[0]*tf_;
    d.second = true;
    d.t2 = t + brain_cstart[1]*tf_; d.f2 = std::min(1.5*f, fmx); d.a2 = 1.0; d.b2 = 0.0; d.ts2 = brain_cstart[2]*tf_;
    refr_ = t + brain_refr*tf_;
    next_ = t + brain_cstart[3]*tf_;
    bdec_ = d.b;
    adec_ = d.a;
    glide_ = false;
    bside_ = 0.0;
    esc_.clear();

    const Eigen::Vector3d T3 = target(t);
    rec_.t = t; rec_.tx = T3(0); rec_.ty = T3(1); rec_.tz = T3(2);
    rec_.Ff = d.f2; rec_.Fa = d.a; rec_.Fb = d.b; rec_.dpl = dm; rec_.phd = hm; rec_.mode = 2;
    return d;
}

sixdof_brain::decision sixdof_brain::decide(double t, double f, double a, double b, const std::vector<double> *vis)
{
    decision d;
    d.t = t;

    if(T_<=0.0)
    {
        next_ = t + std::min(0.5/std::max(f,1.0e-3), brain_tdec*tf_);
        return d;
    }

    // the plane of the undulation: its normal (3D: z, 2D: y); the mean axes in it
    const int nrm = (lat_==1) ? 2 : 1;
    Eigen::Vector3d ex = ax_/T_, el = lt_/T_;
    ex(nrm) = 0.0;
    el(nrm) = 0.0;
    ex.normalize();
    el = el - el.dot(ex)*ex;
    el.normalize();

    const double U = Uax_/T_;                                   // the speed along the axis over the ground
    const int p0 = 0, p1 = (nrm==1) ? 2 : 1;                    // the axes of the plane of the undulation
    const double fmx = fmax();

    // 1. the speed of the gait over the time since the last decision; from it and the track over the
    // ground the estimate of the stride and of the current (Kalman filter on s, c_p0, c_p1):
    //    ground velocity = s U_g ex + c,   dU_g/dt = (f a L - U_g)/tau_u
    if(!kf_on_)
    {
        kf_x_[0] = s0_; kf_x_[1] = kf_x_[2] = 0.0;
        for(int i=0; i<3; ++i)
        for(int j=0; j<3; ++j)
        kf_P_[i][j] = 0.0;
        // the spread of the stride: 0.3 s0, or how well the body knows it (X 203 sd)
        kf_P_[0][0] = (ssd_>0.0) ? ssd_*ssd_*s0_*s0_ : 0.09*s0_*s0_; kf_P_[1][1] = kf_P_[2][2] = (brain_c0*uf_)*(brain_c0*uf_);
        // the speed of the gait: from the track over the first interval (a body that starts from rest may
        // still be accelerating), not yet known
        ug_ = -1.0;
        E0_ = 0.0;
        // (with the drag law of X 209 the constant of the glide is the drag coefficient, from X 209 and learnt from the
        // glides; X 204 is then the decay of the water that passed the body at the start alone)
        tauc_ = (cd_>0.0) ? cd_ : tc0_;

        // with the speed in tail beats (X 202): the body at rest over the ground at t = 0 (as REEF3D starts it),
        // the speed of its gait from rest over the ramp of the gait (to the start of the brain, at f0), and the
        // water that passed the body at rest, -c along the axis, decaying with the coasting time: the ground
        // velocity along the axis s U_g + (1 - E0) c ex, so the first interval reads the current (validation 25)
        if(nu_>0.0)
        {
            const int n = std::max(1, int(std::ceil(t/(0.01*tf_))));
            const double h = t/n;
            double u = 0.0;
            for(int i=0; i<n; ++i)
            u += h*f0_/nu_*(f0_*L_*std::min(1.0, (i + 0.5)*h/std::max(t, 1.0e-9)) - u);
            ug_ = u;
            E0_ = std::exp(-t/tstart());
        }
        tdec_ = t;
        pdec_ = c_;
        bdec_ = b;
        adec_ = a;
        Tset_ = false;
        vT_.setZero();
        nkf_ = 0;
        kf_on_ = true;
        // no escape in the first tail beat: the pressures of the start-up (the gait still ramping up) are no
        // stimulus
        refr_ = std::max(refr_, t + 1.0/f0_);
    }

    const double dt = t - tdec_;

    // B1 (patch 0039): the speed through the water along the axis from the head probes of the lateral line (s/L below
    // brain_snout, 1 cell off the hull: kappa = 1 for the 2D swimmer, validation 29); with it the filter also has the
    // slip beta (the velocity across the axis through the water over the speed along it) and takes the ground velocity
    // along and across the axis apart
    double wa = 0.0;
    bool hasw = false;
    if(kap_>0.0 && llT_>0.0 && !llua_.empty() && llua_.size()==lls_.size())
    {
        double sw = 0.0;
        int nw = 0;
        for(size_t k=0; k<llua_.size(); ++k)
        if(lls_[k]<brain_snout)
        {
            sw -= llua_[k]/llT_;
            ++nw;
        }
        if(nw>0)
        {
            wa = sw/(nw*kap_);
            hasw = true;
        }
    }
    if(hasw && !wset_)
    {
        // the slip: from 0 with its prior spread, not correlated with the rest
        kf_x_[3] = 0.0;
        for(int i=0; i<4; ++i)
        kf_P_[i][3] = kf_P_[3][i] = 0.0;
        kf_P_[3][3] = brain_beta0*brain_beta0;
        wset_ = true;
    }

    if(dt>0.0)
    {
        const double y[2] = {(c_(p0) - pdec_(p0))/dt, (c_(p1) - pdec_(p1))/dt};
        const double ya = y[0]*ex(p0) + y[1]*ex(p1), yl = y[0]*el(p0) + y[1]*el(p1);

        if(ug_<0.0)
        {
            // the first interval: the speed of the gait from the track (no current assumed), no update; with the
            // probes from them
            const double uw = hasw ? wa : ya;
            ug_ = std::min(f*a*L_, std::max(0.0, uw)/kf_x_[0]);
        }
        else if(hasw && std::min(a, adec_)<0.95)
        {
            // gliding with the probes: the speed of the gait from them; the current along the axis from the track
            // less the speed through the water while the body is straight (not for a bent, braking body)
            const double Em = (E0_>0.0) ? E0_*tstart()/dt*(1.0 - std::exp(-dt/tstart())) : 0.0;
            E0_ *= std::exp(-dt/tstart());
            const double u0 = ug_*kf_x_[0];
            const bool straight = std::max(std::fabs(b), std::fabs(bdec_))<0.05;
            if(straight)
            {
                kf_walk(dt);
                const double R = (brain_noise*uf_)*(brain_noise*uf_) + (brain_pnoise*uf_)*(brain_pnoise*uf_);
                const double H[4] = {0.0, ex(p0), ex(p1), 0.0};
                kf_row(H, ya - wa, R);
            }
            ug_ = std::max(0.0, wa)/kf_x_[0];

            // the coasting time from the slowing down over a whole glide, as without the probes
            const double cm = std::sqrt(kf_x_[1]*kf_x_[1] + kf_x_[2]*kf_x_[2]);
            if(std::max(a, adec_)<0.05 && straight && wa>3.0*cm + 0.05*uf_ && wa<u0)
            tauc_ = 0.7*tauc_ + 0.3*((cd_>0.0) ? glide_learn(u0, wa, dt, true, L_, tf_, cd_)
                                                : std::min(30.0*tf_, std::max(0.5*tf_, dt/std::log(u0/wa))));
        }
        else if(std::min(a, adec_)<0.95)
        {
            // gliding (or just after it): the body coasts, the model of the speed does not hold; no update of
            // the estimate, the speed of the gait from the track (the velocity through the water along the axis)
            // (the water that passed the body at the start, X 202: the current felt only by 1 - E0)
            const double Em = (E0_>0.0) ? E0_*tstart()/dt*(1.0 - std::exp(-dt/tstart())) : 0.0;
            E0_ *= std::exp(-dt/tstart());
            double uw = (Em>0.0) ? (y[0] - (1.0 - Em)*kf_x_[1])*ex(p0) + (y[1] - (1.0 - Em)*kf_x_[2])*ex(p1)
                                 : (y[0] - kf_x_[1])*ex(p0) + (y[1] - kf_x_[2])*ex(p1);
            const double u0 = ug_*kf_x_[0];

            // a coasting body does not move backwards through the water: drifting back faster than the current
            // read allows (the fish straight, no brake, the tail still), the current along the axis is at least
            // that drift (a fish that glides in a current it underestimates learns it from its drift)
            if(uw<0.0 && std::max(a, adec_)<0.05 && std::max(std::fabs(b), std::fabs(bdec_))<0.05)
            {
                kf_x_[1] += uw*ex(p0);
                kf_x_[2] += uw*ex(p1);
                uw = 0.0;
            }
            ug_ = std::max(0.0, uw)/kf_x_[0];

            // the coasting time from the slowing down over a whole glide (gliding at both decisions), well
            // above the uncertainty of the current
            const double cm = std::sqrt(kf_x_[1]*kf_x_[1] + kf_x_[2]*kf_x_[2]);
            if(std::max(a, adec_)<0.05 && std::max(std::fabs(b), std::fabs(bdec_))<0.05 && uw>3.0*cm + 0.05*uf_ && uw<u0)
            tauc_ = 0.7*tauc_ + 0.3*((cd_>0.0) ? glide_learn(u0, uw, dt, true, L_, tf_, cd_)
                                                : std::min(30.0*tf_, std::max(0.5*tf_, dt/std::log(u0/uw))));
        }
        else
        {
            const double fal = f*a*L_;
            // the speed follows a faster gait with tau_u, a slower one with tau_d (X 201), or with n_u, n_d tail
            // beats of the gait (X 202)
            const double tu = (nu_>0.0) ? ((fal>=ug_) ? nu_ : nd_)/std::max(f, 0.1*f0_) : ((fal>=ug_) ? tauu_ : taud_);
            const double e = std::exp(-dt/tu);
            const double ug1 = fal + (ug_ - fal)*e;
            const double ugm = fal + (ug_ - fal)*(tu/dt)*(1.0 - e);
            ug_ = ug1;
            const double bm = 0.5*(b + bdec_);
            const double R = (brain_noise*uf_)*(brain_noise*uf_)*(1.0 + 4.0*bm*bm);
            // the water that passed the body at the start (X 202): the current along the axis felt by 1 - E0 only
            const double Em = (E0_>0.0) ? E0_*tstart()/dt*(1.0 - std::exp(-dt/tstart())) : 0.0;
            E0_ *= std::exp(-dt/tstart());
            const double H0[2][3] = {{ugm*ex(p0), 1.0, 0.0}, {ugm*ex(p1), 0.0, 1.0}};
            const double H1[2][3] = {{ugm*ex(p0), 1.0 - Em*ex(p0)*ex(p0), -Em*ex(p1)*ex(p0)},
                                     {ugm*ex(p1), -Em*ex(p0)*ex(p1), 1.0 - Em*ex(p1)*ex(p1)}};
            if(!hasw)
            kf_update(Em>0.0 ? H1 : H0, y, R, dt);
            else
            {
                // with the probes: the current along the axis is the ground velocity along it less the speed through the
                // water w_a (whatever the model of the speed), across it the ground velocity is c.el + beta w_a (the
                // slip), and the stride from w_a = s U_g - E c.ex, with the error of the model of the speed (10 %)
                kf_walk(dt);
                const double Hc[4] = {0.0, ex(p0), ex(p1), 0.0};
                const double Hl[4] = {0.0, el(p0), el(p1), wa};
                const double Hw[4] = {ugm, -Em*ex(p0), -Em*ex(p1), 0.0};
                const double Rp = (brain_pnoise*uf_)*(brain_pnoise*uf_);
                kf_row(Hc, ya - wa, R + Rp);
                kf_row(Hl, yl, R + (brain_slip*uf_)*(brain_slip*uf_));
                kf_row(Hw, wa, Rp + (brain_smodel*wa)*(brain_smodel*wa));
                kf_x_[0] = std::min(1.6*s0_, std::max(0.5*s0_, kf_x_[0]));
            }
            ++nkf_;
        }
    }

    const double s = kf_x_[0];
    Eigen::Vector3d cur = Eigen::Vector3d::Zero();
    cur(p0) = kf_x_[1];
    cur(p1) = kf_x_[2];
    const double Uw = std::max((ug_<0.0 ? U : ug_*s), 0.1*uf_);
    const double q = 0.5*rho_*Uw*Uw;

    // 2. the target: the wanted velocity over the ground (towards the target, U_des, slower within
    // 1.5 L; plus the velocity of the target as seen), and the velocity through the water that gives it
    const bool has_t = !tp_.empty();
    const Eigen::Vector3d T = target(t);
    Eigen::Vector3d r = T - c_;
    r(nrm) = 0.0;
    const double dist = has_t ? std::sqrt(r(0)*r(0) + r(1)*r(1) + r(2)*r(2)) : 0.0;

    if(has_t && Tset_ && dt>0.0)
    {
        const double al = std::min(1.0, dt/(brain_tT*tf_));
        for(int k=0; k<3; ++k)
        vT_(k) = (1.0 - al)*vT_(k) + al*(T(k) - Tprev_(k))/dt;
    }
    Tprev_ = T;
    Tset_ = has_t;

    Eigen::Vector3d vw = Eigen::Vector3d::Zero();

    if(has_t)
    {
        double sp = (Udes_>0.0 ? Udes_ : f0_*s*L_)*std::min(1.0, dist/(brain_slow*L_));

        // cruising: the closing speed also on a detour (the target up to 60 deg off the axis)
        if(dist>brain_slow*L_)
        {
            const double ca = (r(0)*ex(0) + r(1)*ex(1) + r(2)*ex(2))/dist;
            if(ca>0.0)
            sp = sp/std::max(ca, 0.5);
        }

        for(int k=0; k<3; ++k)
        vw(k) = vT_(k) + (dist>1.0e-9 ? sp*r(k)/dist : 0.0);
    }

    // the wanted velocity of a behaviour that comes before the target: then it is the goal (gmode its mode), and the
    // fish does not glide
    bool goal = has_t;
    int gmode = -1;

    // smell
    const double scp = (nT_>0.0) ? ncp_/nT_ : 0.0, scm = (nT_>0.0) ? ncm_/nT_ : 0.0;
    if(cth_>0.0 && !net_.on())
    {
        gmode = scent_goal(t, s, ex, el, cur, p0, p1, has_t, scp, scm, vw);
        if(gmode>=0)
        goal = true;
    }

    // hearing: a sound above the level it flees from sets the direction, away from the source, and the time
    if(ear_ && !net_.on())
    {
        Eigen::Vector3d h = hdir_;
        h(nrm) = 0.0;
        const double hn = h.norm();
        if(((flo_>0.0 && hlo_>flo_) || (fhi_>0.0 && hhi_>fhi_)) && hn>0.0)
        {
            fdir_ = h/hn;
            fend_ = t + brain_flee[1]*tf_;
        }
        if(t<fend_)
        {
            vw = std::min(brain_flee[0]*f0_, fmx)*s*L_*fdir_;
            goal = true;
            gmode = 7;
        }
    }

    // stuck at a wall: it leaves, before everything but the escape (not with a learnt goal, and not at its target)
    if(!net_.on() && leave(t, vw, ex, el, p0, p1, goal && (gmode>=0 || dist>brain_slow*L_)))
    {
        vw = std::min(std::max(Udes_, 0.5*f0_*s*L_), fmx*s*L_)*ldir_;
        goal = true;
        gmode = 11;
    }

    Eigen::Vector3d w = vw - cur;

    // a learnt goal in the place of these: the wanted velocity through the water
    if(net_.on())
    {
        net_goal(t, s, Uw, ex, el, cur, p0, p1, has_t, r, dist, scp, scm, w);
        goal = true;
        gmode = 10;
    }
    w(nrm) = 0.0;
    const double Ureq = std::sqrt(w(0)*w(0) + w(1)*w(1) + w(2)*w(2));
    double psi = (Ureq>0.02*uf_) ? std::atan2(w(0)*el(0) + w(1)*el(1) + w(2)*el(2), w(0)*ex(0) + w(1)*ex(1) + w(2)*ex(2)) : 0.0;

    // the way: for the goals without a target the free way that is closest to the wanted heading, also through a gap; not in
    // a flight that starts with a turn-around: fast as it is, it swerves from what it sees, to the side with more room
    const bool mode11 = gmode==11;
    const bool way = gmode>=7 && gmode!=10 && (gmode!=7 || std::fabs(psi)<0.5*3.14159265358979323846)
                     && vis!=nullptr && Dvis_>0.0 && vis->size()==rays().size();
    double wclear = 1.0;
    if(way)
    psi = free_way(*vis, psi, wclear);

    // 3. the frequency from the speed through the water (no integrator), at least the speed a turn-around
    // needs; the bias from the turn rate psi/tau at the speed through the water
    double ft = std::max(0.3*f0_, std::min(fmx, f)), bt = 0.0;
    int mode = 0;

    if(goal)
    {
        const double Uturn = (std::fabs(psi)>brain_psifloor) ? std::min(std::fabs(psi)/(brain_tfloor*tf_)*L_/(std::fabs(kturn_)*bmax_), fmx*s*L_) : 0.0;
        const double Ucmd = std::max(Ureq, Uturn);
        ft = std::max(0.3*f0_, std::min(fmx, Ucmd/(s*L_)));
        bt = (psi/(brain_tau*tf_))*L_/(kturn_*Uw);
        mode = (gmode>=0) ? gmode : ((dist<brain_arrive*L_) ? 3 : 0);
    }

    bt = std::max(-bmax_, std::min(bmax_, bt));

    // the lateral line at the head over the time since the last decision (for the log; the escape is a reflex,
    // every time step)
    double dpl = 0.0, phd = 0.0;

    if(llT_>0.0 && !llp_.empty())
    {
        std::vector<double> pm(llp_.size());
        for(size_t k=0; k<llp_.size(); ++k)
        pm[k] = llp_[k]/llT_;
        head_signals(pm, q, 0.5*(b + bdec_), dpl, phd);
    }

    // vision: the closest ray, the free space on both sides
    double dvis = -1.0, threat = 0.0, side = 0.0;
    
    if(vis!=nullptr && Dvis_>0.0 && vis->size()==rays().size())
    {
        const double D = Dvis_*L_;
        double fp = 0.0, fm = 0.0;
        dvis = D;
        
        for(size_t k=0; k<vis->size(); ++k)
        {
            const double dk = std::min((*vis)[k], D);
            dvis = std::min(dvis, dk);
            // (up a scent, in flight, with a learnt goal: what lies behind the wanted heading is no obstacle, else a fish
            // that wants to leave a bank follows it as long as it sees it)
            if(!way && (gmode<0 || std::cos(rays()[k] - psi)>0.0))
            threat = std::max(threat, (1.0 - dk/D)*(1.0 - dk/D));
            
            if(rays()[k]>0.0)
            fp += dk;
            if(rays()[k]<0.0)
            fm += dk;
        }
        
        // (with the way chosen: what lies in it)
        if(way)
        threat = (1.0 - wclear)*(1.0 - wclear);

        // the side with the longer rays (+: the lateral axis); equal: away from the wanted heading; kept
        // while the threat lasts (no dithering in front of an obstacle)
        side = (fp>fm) ? 1.0 : ((fm>fp) ? -1.0 : (psi>=0.0 ? -1.0 : 1.0));

        if(threat>0.0 && side_!=0.0)
        side = side_;

        side_ = (threat>0.0) ? side : 0.0;
        dvis /= L_;
        
        free_[0] = std::min((*vis)[0], D)/D;
        free_[1] = fp/(3.0*D);
        free_[2] = fm/(3.0*D);
    }
    
    // glide: in a current and with a target slower than its slowest swimming speed through the water and
    // seeing nothing close, the fish stops beating its tail and coasts (amplitude 0, no bias)
    //  - early: the target ahead (within 30 deg of the axis) and the coasting distance (its speed through
    //    the water times the coasting time, learnt from its glides; with the drag law of X 209, its coefficient
    //    learnt from the glides, the distance to rest with the drag turning linear below the slowest swimming
    //    speed) reaching it, the current known
    //  - at the target (brain_arrive), needing less than that speed, the current learnt (within brain_cknown,
    //    after brain_nknown updates of the filter: a glide stops the estimate, and a fish that arrives before
    //    it has learnt the current drifts off)
    // It beats again beyond brain_burst of the target when the coast no longer reaches the target ahead, and
    // with the target behind only beyond twice brain_burst, while the bent body turns it back (burst and
    // coast), for at least a tail beat
    double at = 1.0;
    {
        const double Umin = 0.3*f0_*s*L_;
        const double cm = std::sqrt(cur(p0)*cur(p0) + cur(p1)*cur(p1));
        // the coasting distance, to rest: exponential; with the drag law (X 209), which alone never stops the body,
        // turning linear below the slowest swimming speed (dU/dt = -C U (U + Umin)/L, its coefficient learnt); the
        // time of the coast as the distance over the speed (the coasting time when exponential)
        const double u0 = std::max(0.0, ug_)*s;
        const double dstop = (cd_>0.0) ? glide_reach(u0, Umin, tauc_, L_) : u0*tauc_;
        const double tcoast = (cd_>0.0) ? ((u0>0.0) ? dstop/u0 : 0.0) : tauc_;
        const double rx = r(0)*ex(0) + r(1)*ex(1) + r(2)*ex(2), ry = r(0)*el(0) + r(1)*el(1) + r(2)*el(2);
        const bool onaxis = has_t && rx>0.0 && std::fabs(std::atan2(ry, rx))<0.5236;
        const bool calm = cm<Umin && vT_.norm()<Umin;
        const bool cvar = kf_P_[1][1] + kf_P_[2][2]<std::pow(brain_cknown*uf_, 2.0);
        const bool known = cvar && cm*tcoast<brain_cdrift*L_;
        const bool learnt = cvar && nkf_>=brain_nknown;

        if(!has_t || gmode>=0 || threat>0.0 || !calm)
        glide_ = false;
        else if(glide_)
        {
            // beyond brain_burst of the target it beats again: with the target ahead when the coast no longer
            // reaches it; with the target behind only beyond twice brain_burst, until then it keeps braking (the
            // bent body turns it towards the target; beating with the target behind costs a turn-round of 1.5 L)
            glide_ = !(dist>brain_burst*L_ && (rx<=0.0 ? dist>2.0*brain_burst*L_ : dstop<dist - brain_burst*L_));
            if(!glide_)
            tburst_ = t + 1.0/f0_;
        }
        else if(t>=tburst_)
        glide_ = (known && onaxis && dstop>=dist - brain_arrive*L_) || (learnt && dist<brain_arrive*L_ && Ureq<Umin);

        if(glide_)
        {
            // the tail still: the slowest frequency, so that the bend of the body is released slowly (released
            // at the frequency of a turn, the bend of the brake throws the fish forward); braking keeps the
            // frequency of the turn, so that the bend builds quickly
            const double fturn = ft;
            ft = 0.3*f0_;
            at = 0.0;
            bt = 0.0;
            mode = 5;

            // braking: the coast would carry the fish past the target, carries it away from it, or past it
            // to the side (the target ahead but off the axis): the body bent, to the side that turns it towards
            // the wanted heading at the start of the braking, kept while it brakes (bending to and fro would
            // swim); so the fish turns towards the target while it coasts, and beats again with it ahead
            if(brain_brake>0.0 && (rx>0.0 ? (dstop>dist + brain_arrive*L_ || (!onaxis && dist>brain_arrive*L_)) : dist>brain_arrive*L_))
            {
                if(bside_==0.0)
                bside_ = (psi*kturn_>=0.0) ? 1.0 : -1.0;
                bt = bside_*brain_brake;
                ft = fturn;
                mode = 6;
            }
            else
            bside_ = 0.0;
        }
        else
        bside_ = 0.0;
    }

    rec_ = {t, T(0), T(1), T(2), dist, psi, U, f, a, b, dpl, phd, dvis, s, cur(0), cur(1), cur(2), Uw, 0};
    rec_.wa = hasw ? wa : 0.0;
    rec_.slip = hasw ? kf_x_[3] : 0.0;
    rec_.hlo = perc_.hlo = hlo_;
    rec_.hhi = perc_.hhi = hhi_;
    perc_.hdir = hdir_;
    rec_.cp = perc_.cp = scp;
    rec_.cm = perc_.cm = scm;
    nT_ = ncp_ = ncm_ = 0.0;
    thr_ = threat;
    wall_ = dvis>=0.0 && dvis<(1.0 - 1.0e-9)*Dvis_;
    hlo_ = hhi_ = 0.0;
    
    perc_.ex = ex;
    perc_.el = el;
    perc_.c = c_;
    perc_.T = T;
    perc_.U = U;
    perc_.stride = s;
    perc_.target = has_t;
    perc_.llp.assign(llp_.size(), 0.0);
    for(size_t k=0; k<llp_.size() && llT_>0.0; ++k)
    perc_.llp[k] = llp_[k]/llT_;
    perc_.rays = (vis!=nullptr) ? *vis : std::vector<double>();
    perc_.llua.assign(llua_.size(), 0.0);
    for(size_t k=0; k<llua_.size() && llT_>0.0; ++k)
    perc_.llua[k] = llua_[k]/llT_;
    perc_.wa = hasw ? wa : 0.0;
    perc_.slip = hasw ? kf_x_[3] : 0.0;

    // reset the senses
    T_ = Uax_ = llT_ = 0.0;
    ax_.setZero();
    lt_.setZero();
    std::fill(llp_.begin(), llp_.end(), 0.0);
    std::fill(llua_.begin(), llua_.end(), 0.0);

    tdec_ = t;
    pdec_ = c_;
    bdec_ = bt;
    adec_ = at;
    d.on = true;

    // (1. the escape: a reflex, every time step, sixdof_brain::reflex)

    // 2. avoidance: a turn to the free side, blended in with the threat, slower; the bias that turns the body to
    // that side has the sign of its turn rate k (X 200; a body that turns away from its bias has k < 0, and
    // before patch 0034 it turned into the obstacle)
    if(threat>0.0)
    {
        const double wv = std::min(1.0, threat/0.25);
        bt = (1.0 - wv)*bt + wv*side*(kturn_>=0.0 ? 1.0 : -1.0)*bmax_;
        ft = std::max(0.3*f0_, ft*(1.0 - 0.3*wv));
        bdec_ = bt;

        if(wv>0.2)
        mode = 1;
    }

    // leaving a wall: a tail beat that pushes the snout into the wall holds the body there; it bends and turns first,
    // through the side where it sees further (in a corner the shorter way round is through the wall), at one place
    // the same way round as long as that works
    if(mode11 && tside_==0.0)
    tside_ = (std::fabs(free_[1] - free_[2])>0.05) ? (free_[1]>free_[2] ? 1.0 : -1.0) : (psi>=0.0 ? 1.0 : -1.0);
    lblk_ = mode11 && std::fabs(psi)<=brain_spot[2] && threat>0.5;
    if(mode11 && std::fabs(psi)>brain_spot[2] && dvis>=0.0 && dvis<0.5*Dvis_)
    {
        // it does not come round (the current holds it at the wall): it falls back with the water, then the other way round
        if(lbeg_<0.0)
        {
            lbeg_ = t;
            lax_ = ex;
        }
        else if(t>=lbeg_ + brain_spot[3]*tf_)
        {
            const bool held = lax_.dot(ex)>std::cos(brain_spot[4]);
            lbeg_ = t + (held ? brain_spot[5]*tf_ : 0.0);
            lax_ = ex;
            if(held)
            tside_ = -tside_;
        }
        const bool drift = t<lbeg_;
        at = drift ? 0.0 : brain_spot[0];
        bt = drift ? 0.0 : tside_*(kturn_>=0.0 ? 1.0 : -1.0)*brain_spot[1];
        ft = drift ? f0_ : std::max(f0_, ft);
        bdec_ = bt;
        adec_ = at;
        mode = 11;
    }
    else
    lbeg_ = -1.0;

    d.f = ft; d.a = at; d.b = bt; d.ts = 0.0;
    next_ = t + std::min(0.5/ft, brain_tdec*tf_);
    rec_.Ff = ft; rec_.Fa = at; rec_.Fb = bt; rec_.mode = mode;

    return d;
}

void sixdof_brain::net_goal(double t, double s, double Uw, const Eigen::Vector3d &ex, const Eigen::Vector3d &el, const Eigen::Vector3d &cur, int p0, int p1,
                            bool has_t, const Eigen::Vector3d &r, double dist, double cp, double cm, Eigen::Vector3d &w)
{
    // the senses of the network, all of order one, in the frame of the body
    const double m = 0.5*(cp + cm);
    const double l = (cth_>0.0) ? std::max(-1.0, std::min(1.0, 0.5*std::log10(std::max(m, 1.0e-30)/cth_))) : -1.0;
    if(cth_>0.0 && m>cth_)
    tsm_ = t;
    const double hl = (ear_ && flo_>0.0) ? std::max(0.0, std::min(1.0, 0.5 + 0.5*std::log10(std::max(hlo_, 1.0e-30)/flo_))) : 0.0;
    const Eigen::Vector3d h = hdir_;

    double x[sixdof_brain_net::nx];
    x[0] = l;                                                                            // the scent, a decade of c_th 0.5
    x[1] = (cp + cm>0.0 && m>0.01*cth_) ? std::max(-1.0, std::min(1.0, 5.0*(cp - cm)/(cp + cm))) : 0.0;  // the nostrils
    x[2] = std::max(-1.0, std::min(1.0, 5.0*(l - nl_)));                                 // the scent getting stronger
    x[3] = (tsm_<-1.0e29) ? 1.0 : std::tanh((t - tsm_)/(10.0*tf_));                      // the time since the last smell
    x[4] = 2.0*(cur(p0)*ex(p0) + cur(p1)*ex(p1))/uf_;                                    // the current along and across
    x[5] = 2.0*(cur(p0)*el(p0) + cur(p1)*el(p1))/uf_;
    x[6] = hl;                                                                           // the infrasound, where it goes
    x[7] = hl>0.0 ? h(p0)*ex(p0) + h(p1)*ex(p1) : 0.0;
    x[8] = hl>0.0 ? h(p0)*el(p0) + h(p1)*el(p1) : 0.0;
    x[9] = 1.0 - free_[0];                                                               // what it saw ahead, left, right
    x[10] = 1.0 - free_[1];
    x[11] = 1.0 - free_[2];
    x[12] = Uw/uf_;                                                                      // its speed
    const double rn = has_t ? std::max(dist, 1.0e-9) : 1.0;                              // the target
    x[13] = has_t ? (r(0)*ex(0) + r(1)*ex(1) + r(2)*ex(2))/rn : 0.0;
    x[14] = has_t ? (r(0)*el(0) + r(1)*el(1) + r(2)*el(2))/rn : 0.0;
    x[15] = has_t ? std::tanh(dist/(3.0*L_)) : 0.0;
    x[16] = 1.0;

    // the reward since the last decision: the scent stronger (or the target closer), no loud sound, no effort
    double rw = 0.0;
    if(cth_>0.0) rw = 2.0*(l - nl_);
    else if(has_t && ndist_>=0.0) rw = (ndist_ - dist)/L_;
    if(hl>0.5) rw -= 0.5;
    rw -= 0.01*nspd_*nspd_*nspd_;

    double turn, speed;
    net_.decide(x, rw, turn, speed);
    nl_ = l;
    ndist_ = has_t ? dist : -1.0;
    nspd_ = speed;

    w = std::min(speed*f0_, fmax())*s*L_*(std::cos(turn)*ex + std::sin(turn)*el);
}

int sixdof_brain::scent_goal(double t, double s, const Eigen::Vector3d &ex, const Eigen::Vector3d &el, const Eigen::Vector3d &cur, int p0, int p1,
                             bool has_t, double cp, double cm, Eigen::Vector3d &vw)
{
    const double U = (Udes_>0.0) ? Udes_ : f0_*s*L_;

    // upstream, by the current the fish reads, and across it (turned from upstream as the lateral axis is from the axis)
    const double c = std::sqrt(cur(p0)*cur(p0) + cur(p1)*cur(p1));
    const bool flows = c>brain_scent[2]*uf_;
    Eigen::Vector3d u = Eigen::Vector3d::Zero(), n = Eigen::Vector3d::Zero();
    u(p0) = flows ? -cur(p0)/c : ex(p0);
    u(p1) = flows ? -cur(p1)/c : ex(p1);
    const double sg = (ex(p0)*el(p1) - ex(p1)*el(p0)>=0.0) ? 1.0 : -1.0;
    n(p0) = -sg*u(p1);
    n(p1) = sg*u(p0);
    const double m = 0.5*(cp + cm);

    if(m>cth_)
    {
        // surge
        const double d = (cp - cm)/(cp + cm)*(el(p0)*n(p0) + el(p1)*n(p1));
        const double th = std::max(-brain_scent[1], std::min(brain_scent[1], brain_scent[0]*d));
        if(std::fabs(d)>0.01)
        ssd2_ = (d>0.0) ? 1.0 : -1.0;
        vw = U*(std::cos(th)*u + std::sin(th)*n);
        vsurge_ = vw;
        tsm_ = t;
        ncast_ = 0;
        clost_ = c_;
        return 8;
    }

    const bool never = tsm_<-1.0e29;

    if(never && has_t)
    return -1;

    if(!never && t<tsm_ + brain_cast[0]*tf_)
    {
        vw = vsurge_;
        return 8;
    }

    // cast
    if(ncast_==0)
    {
        ncast_ = 1;
        cside_ = ssd2_;
        clost_ = c_;
        tflip_ = t;
    }

    const double y = (c_(p0) - clost_(p0))*n(p0) + (c_(p1) - clost_(p1))*n(p1);
    if(cside_*y>brain_cast[1]*ncast_*L_ || (thr_>0.2 && t>tflip_ + brain_cast[3]*tf_ && cside_*(ex(p0)*n(p0) + ex(p1)*n(p1))>0.0))
    {
        cside_ = -cside_;
        ++ncast_;
        tflip_ = t;
    }
    vw = U*cside_*n;
    if(ncast_>=3 && !never)
    vw -= brain_cast[2]*U*u;
    return 9;
}

double sixdof_brain::free_way(const std::vector<double> &vis, double psi, double &clear) const
{
    // the clear length of a heading (over the range D): up to the first point that the rays see within the half width of the
    // body beside it; between two rays also the shorter of the two if both end at a wall
    const double D = Dvis_*L_, W = brain_gap*L_, amax = 75.0*3.14159265358979323846/180.0, da = 25.0*3.14159265358979323846/180.0;
    const std::vector<double> &a = rays();
    clear = 1.0;

    auto len = [&](double th)
    {
        double c = D, dl = -1.0, dr = -1.0;
        for(size_t k=0; k<a.size(); ++k)
        {
            const double d = std::min(vis[k], D), e = a[k] - th;
            if(d<D && std::cos(e)>0.0 && d*std::fabs(std::sin(e))<W)
            c = std::min(c, d*std::cos(e));
            if(e>=0.0 && e<da) dl = d;
            if(e<=0.0 && e>-da) dr = d;
        }
        if(dl>=0.0 && dr>=0.0 && dl<D && dr<D)
        c = std::min(c, std::min(dl, dr));
        return c/D;
    };

    // what lies behind it, it does not see: it turns
    if(std::fabs(psi)>0.5*3.14159265358979323846)
    return psi;

    double best = -1.0, th = psi;
    const double p = std::max(-amax, std::min(amax, psi));
    for(size_t k=0; k<=a.size(); ++k)
    {
        const double h = (k==0) ? p : a[k-1];
        const double c = len(h), v = c*(0.6 + 0.4*std::cos(h - psi));
        if(v>best + 1.0e-9)
        {
            best = v;
            th = (k==0) ? psi : h;
            clear = c;
        }
    }
    return th;
}

bool sixdof_brain::leave(double t, const Eigen::Vector3d &vw, const Eigen::Vector3d &ex, const Eigen::Vector3d &el, int p0, int p1, bool wants)
{
    auto far = [&](const Eigen::Vector3d &a) {return std::hypot(c_(p0) - a(p0), c_(p1) - a(p1));};

    // on its way along the wall; a closed side (it faces it and sees no way): the other one at once
    const bool closed = t<lend_ && lblk_;
    if(t<lend_ && !closed)
    {
        if(far(lpos_)<brain_leave[3]*nlv_*L_)
        return true;
        lend_ = -1.0;
        ta_ = -1.0;
    }
    lblk_ = false;

    // it comes forward, or there is nothing that holds it
    if(ta_<0.0 || !wants || !wall_ || far(pa_)>brain_leave[1]*L_)
    {
        ta_ = t;
        pa_ = c_;
    }

    // it circles between walls: not still, but no further either
    if(tb_<0.0 || !wants || far(pb_)>brain_loop[0]*L_)
    {
        tb_ = t;
        pb_ = c_;
    }
    const bool circles = wall_ && t - tb_>=brain_loop[1]*tf_;

    // a place that it knows (within R): it gives up sooner
    std::array<double,7> *known = nullptr;
    for(std::array<double,7> &m : mem_)
    if(t - m[3]<brain_mem[1]*tf_ && std::hypot(c_(p0) - m[p0], c_(p1) - m[p1])<brain_mem[0]*L_ && (known==nullptr || m[3]>(*known)[3]))
    known = &m;

    const double v = std::hypot(vw(p0), vw(p1));
    if((!closed && !circles && t - ta_<(known!=nullptr ? brain_mem[2] : brain_leave[0])*tf_) || v<=0.0)
    return false;

    // along the wall and back, first to the side where it sees further; stuck there again (within 1.5 L, or at a place that it
    // knows): to the other side, unless it knows that one closed, and further each time, after the third as the first
    const double sg = (ex(p0)*el(p1) - ex(p1)*el(p0)>=0.0) ? 1.0 : -1.0;
    const bool again = nlv_>0 && far(lpos_)<1.5*L_;
    double open = (known!=nullptr) ? (*known)[6] : 0.0;
    if(closed)
    {
        // this side is closed here, it remembers that; the other one, as far
        lside_ = -lside_;
        open = (open==0.0 || open==lside_) ? lside_ : 0.0;
    }
    else if(circles)
    {
        // as far as it searches, to the other side than last
        nlv_ = 3;
        lside_ = -lside_;
        tside_ = 0.0;
        open = 0.0;
    }
    else if(again || known!=nullptr)
    {
        nlv_ = (known!=nullptr ? int((*known)[4]) : nlv_) + 1;
        if(nlv_>3)
        {
            nlv_ = 1;
            open = 0.0;
        }
        lside_ = (open!=0.0) ? open : -((known!=nullptr) ? (*known)[5] : lside_);
        if(!again)
        tside_ = 0.0;
    }
    else
    {
        nlv_ = 1;
        tside_ = 0.0;
        lside_ = (free_[1]>=free_[2]) ? 1.0 : -1.0;
    }
    lpos_ = c_;
    if(known==nullptr)
    {
        known = &mem_[0];
        for(std::array<double,7> &m : mem_)
        if(m[3]<(*known)[3])
        known = &m;
        for(int k=0; k<3; ++k)
        (*known)[k] = c_(k);
    }
    (*known)[3] = t;
    (*known)[4] = nlv_;
    (*known)[5] = lside_;
    (*known)[6] = open;
    const double th = sg*lside_*brain_leave[2];
    ldir_.setZero();
    ldir_(p0) = (std::cos(th)*vw(p0) - std::sin(th)*vw(p1))/v;
    ldir_(p1) = (std::cos(th)*vw(p1) + std::sin(th)*vw(p0))/v;
    lend_ = t + brain_leave[4]*nlv_*tf_;
    ta_ = tb_ = -1.0;
    return true;
}

void sixdof_brain::kf_update(const double H[2][3], const double y[2], double R, double dt)
{
    // random walk of the stride and of the current, then the two components of the ground velocity
    kf_P_[0][0] += (ssd_>0.0) ? brain_swalk*f0_*dt*ssd_*ssd_/0.09 : brain_swalk*f0_*dt;
    kf_P_[1][1] += brain_cwalk*uf_*uf_*f0_*dt;
    kf_P_[2][2] += brain_cwalk*uf_*uf_*f0_*dt;

    for(int m=0; m<2; ++m)
    {
        double Ph[3], K[3];
        for(int i=0; i<3; ++i)
        Ph[i] = kf_P_[i][0]*H[m][0] + kf_P_[i][1]*H[m][1] + kf_P_[i][2]*H[m][2];
        const double S = H[m][0]*Ph[0] + H[m][1]*Ph[1] + H[m][2]*Ph[2] + R;
        for(int i=0; i<3; ++i)
        K[i] = Ph[i]/S;
        const double e = y[m] - (H[m][0]*kf_x_[0] + H[m][1]*kf_x_[1] + H[m][2]*kf_x_[2]);
        for(int i=0; i<3; ++i)
        kf_x_[i] += K[i]*e;
        for(int i=0; i<3; ++i)
        for(int j=0; j<3; ++j)
        kf_P_[i][j] -= K[i]*Ph[j];
    }

    kf_x_[0] = std::min(1.6*s0_, std::max(0.5*s0_, kf_x_[0]));
}

void sixdof_brain::kf_walk(double dt)
{
    // the random walks over an interval (with the probes, B1: also the slip)
    kf_P_[0][0] += (ssd_>0.0) ? brain_swalk*f0_*dt*ssd_*ssd_/0.09 : brain_swalk*f0_*dt;
    kf_P_[1][1] += brain_cwalk*uf_*uf_*f0_*dt;
    kf_P_[2][2] += brain_cwalk*uf_*uf_*f0_*dt;
    kf_P_[3][3] += brain_bwalk*f0_*dt;
}

void sixdof_brain::kf_row(const double H[4], double y, double R)
{
    // one scalar measurement y = H x + noise (R) of the state s, c_p0, c_p1, beta
    double Ph[4], K[4];
    for(int i=0; i<4; ++i)
    Ph[i] = kf_P_[i][0]*H[0] + kf_P_[i][1]*H[1] + kf_P_[i][2]*H[2] + kf_P_[i][3]*H[3];
    const double S = H[0]*Ph[0] + H[1]*Ph[1] + H[2]*Ph[2] + H[3]*Ph[3] + R;
    for(int i=0; i<4; ++i)
    K[i] = Ph[i]/S;
    const double e = y - (H[0]*kf_x_[0] + H[1]*kf_x_[1] + H[2]*kf_x_[2] + H[3]*kf_x_[3]);
    for(int i=0; i<4; ++i)
    kf_x_[i] += K[i]*e;
    for(int i=0; i<4; ++i)
    for(int j=0; j<4; ++j)
    kf_P_[i][j] -= K[i]*Ph[j];
}

void sixdof_brain::ckpt_state(std::vector<double> &v) const
{
    v.push_back(13.0);     // version
    for(double x : {T_, Uax_, llT_, t_start_, next_, refr_, side_, kf_on_ ? 1.0 : 0.0, ug_, tdec_, bdec_, Tset_ ? 1.0 : 0.0, glide_ ? 1.0 : 0.0, adec_, tauc_, tburst_, bside_, double(nkf_), E0_})
    v.push_back(x);
    for(int k=0; k<3; ++k)
    {
        v.push_back(ax_(k));
        v.push_back(lt_(k));
        v.push_back(c_(k));
        v.push_back(pdec_(k));
        v.push_back(Tprev_(k));
        v.push_back(vT_(k));
        v.push_back(kf_x_[k]);
        for(int j=0; j<3; ++j)
        v.push_back(kf_P_[k][j]);
    }
    v.push_back(double(llp_.size()));
    v.insert(v.end(), llp_.begin(), llp_.end());
    // version 7 (patch 0036): the window of the escape
    v.push_back(double(esc_.size()));
    v.insert(v.end(), esc_.begin(), esc_.end());
    // version 8 (patch 0039): the slip and its covariances, the flow along the axis at the probes
    v.push_back(wset_ ? 1.0 : 0.0);
    v.push_back(kf_x_[3]);
    for(int i=0; i<4; ++i)
    v.push_back(kf_P_[i][3]);
    for(int j=0; j<3; ++j)
    v.push_back(kf_P_[3][j]);
    v.push_back(double(llua_.size()));
    v.insert(v.end(), llua_.begin(), llua_.end());
    // version 9: the flight from a sound (patch 0059)
    v.push_back(fend_);
    for(int k=0; k<3; ++k)
    v.push_back(fdir_(k));
    // version 10: the smell (patch 0059)
    for(double x : {nT_, ncp_, ncm_, tsm_, ssd2_, cside_, tflip_, thr_, double(ncast_)})
    v.push_back(x);
    for(int k=0; k<3; ++k)
    {
        v.push_back(clost_(k));
        v.push_back(vsurge_(k));
    }
    // version 11: the learnt goal (patch 0059)
    for(double x : {nl_, ndist_, nspd_, free_[0], free_[1], free_[2]})
    v.push_back(x);
    net_.state(v);
    // version 12: stuck at a wall (patch 0064)
    for(double x : {ta_, lbeg_, lend_, double(nlv_), lside_, tside_, lblk_ ? 1.0 : 0.0, wall_ ? 1.0 : 0.0})
    v.push_back(x);
    for(int k=0; k<3; ++k)
    for(double x : {pa_(k), lpos_(k), ldir_(k), lax_(k)})
    v.push_back(x);
    // version 13: the places without a way on, and since when and where it circles (patch 0065)
    for(double x : {tb_, pb_(0), pb_(1), pb_(2)})
    v.push_back(x);
    for(const std::array<double,7> &m : mem_)
    v.insert(v.end(), m.begin(), m.end());
}

bool sixdof_brain::ckpt_restore(const std::vector<double> &v)
{
    // version 4 (patches 0016-0022): without the count of the updates (taken as learnt); version 5 (0023-0030)
    // without the water that passed the body at the start (0); version 6 (0031-0035) without the window of the
    // escape (empty); version 7 (0036-0038) without the slip of B1 and the flow at the probes
    const int ver = v.empty() ? 0 : int(v[0]);
    if(v.size()<55 || ver<4 || ver>13)
    return false;

    size_t k = 1;
    T_ = v[k++]; Uax_ = v[k++]; llT_ = v[k++]; t_start_ = v[k++]; next_ = v[k++]; refr_ = v[k++]; side_ = v[k++];
    kf_on_ = (v[k++]!=0.0);
    ug_ = v[k++]; tdec_ = v[k++]; bdec_ = v[k++];
    Tset_ = (v[k++]!=0.0);
    glide_ = (v[k++]!=0.0);
    adec_ = v[k++];
    tauc_ = v[k++];
    tburst_ = v[k++];
    bside_ = v[k++];
    nkf_ = (ver>=5) ? int(v[k++]) : brain_nknown;
    E0_ = (ver>=6) ? v[k++] : 0.0;
    for(int j=0; j<3; ++j)
    {
        ax_(j) = v[k++];
        lt_(j) = v[k++];
        c_(j) = v[k++];
        pdec_(j) = v[k++];
        Tprev_(j) = v[k++];
        vT_(j) = v[k++];
        kf_x_[j] = v[k++];
        for(int i=0; i<3; ++i)
        kf_P_[j][i] = v[k++];
    }
    const size_t n = size_t(v[k++]);
    if(v.size()<k+n)
    return false;
    llp_.assign(v.begin()+k, v.begin()+k+n);
    k += n;
    esc_.clear();
    if(ver>=7)
    {
        if(v.size()<k+1)
        return false;
        const size_t ne = size_t(v[k++]);
        if(v.size()<k+ne)
        return false;
        esc_.assign(v.begin()+k, v.begin()+k+ne);
        k += ne;
    }
    // version 8: the slip (before: none; it starts with the probes at the next decision)
    wset_ = false;
    kf_x_[3] = 0.0;
    for(int i=0; i<4; ++i)
    kf_P_[i][3] = kf_P_[3][i] = 0.0;
    llua_.clear();
    if(ver>=8)
    {
        if(v.size()<k+10)
        return false;
        wset_ = (v[k++]!=0.0);
        kf_x_[3] = v[k++];
        for(int i=0; i<4; ++i)
        kf_P_[i][3] = v[k++];
        for(int j=0; j<3; ++j)
        kf_P_[3][j] = v[k++];
        const size_t nu = size_t(v[k++]);
        if(v.size()<k+nu)
        return false;
        llua_.assign(v.begin()+k, v.begin()+k+nu);
        k += nu;
    }
    // version 9: the flight from a sound (before: none)
    fend_ = -1.0e30;
    fdir_.setZero();
    if(ver>=9)
    {
        if(v.size()<k+4)
        return false;
        fend_ = v[k++];
        for(int j=0; j<3; ++j)
        fdir_(j) = v[k++];
    }
    // version 10: the smell (before: never smelled)
    if(ver>=10)
    {
        if(v.size()<k+15)
        return false;
        for(double *x : {&nT_, &ncp_, &ncm_, &tsm_, &ssd2_, &cside_, &tflip_, &thr_})
        *x = v[k++];
        ncast_ = int(v[k++]);
        for(int j=0; j<3; ++j)
        {
            clost_(j) = v[k++];
            vsurge_(j) = v[k++];
        }
    }
    // version 11: the learnt goal (before: as at the start)
    if(ver>=11)
    {
        if(v.size()<k+7)
        return false;
        for(double *x : {&nl_, &ndist_, &nspd_, &free_[0], &free_[1], &free_[2]})
        *x = v[k++];
        if(!net_.restore(v,k))
        return false;
    }
    // version 12: stuck at a wall (before: not)
    ta_ = lbeg_ = lend_ = -1.0;
    nlv_ = 0;
    lside_ = 1.0;
    tside_ = 0.0;
    lblk_ = false;
    wall_ = false;
    if(ver>=12)
    {
        if(v.size()<k+20)
        return false;
        ta_ = v[k++];
        lbeg_ = v[k++];
        lend_ = v[k++];
        nlv_ = int(v[k++]);
        lside_ = v[k++];
        tside_ = v[k++];
        lblk_ = (v[k++]!=0.0);
        wall_ = (v[k++]!=0.0);
        for(int j=0; j<3; ++j)
        for(Eigen::Vector3d *x : {&pa_, &lpos_, &ldir_, &lax_})
        (*x)(j) = v[k++];
    }
    // version 13: the places without a way on (before: none)
    for(std::array<double,7> &m : mem_)
    m = {0.0, 0.0, 0.0, -1.0e30, 0.0, 1.0, 0.0};
    tb_ = -1.0;
    if(ver>=13)
    {
        if(v.size()<k+4+7*mem_.size())
        return false;
        for(double *x : {&tb_, &pb_(0), &pb_(1), &pb_(2)})
        *x = v[k++];
        for(std::array<double,7> &m : mem_)
        for(double &x : m)
        x = v[k++];
    }
    return true;
}

void sixdof_brain::external(const decision &d, double next)
{
    rec_.Ff = d.second ? d.f2 : d.f;
    rec_.Fa = d.a;
    rec_.Fb = d.b;
    rec_.mode = 4;
    next_ = next;
}
