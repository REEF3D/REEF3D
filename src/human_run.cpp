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

#include"human_motor.h"
#include"human_motor.h"
#include<cmath>
#include<algorithm>

//  Running: from about twice the walking speed of a stroll the body flies from one foot to the other.  The leg that stands pushes
//  the body up again as a spring would, by just as much as the next flight needs; the force on the ground goes through the
//  centre of mass but for what holds the trunk; the speed is held by where the foot lands: under the middle of the way of the
//  body over the foot, farther ahead to slow down, farther behind to speed up (Raibert 1986).  The free leg folds and comes
//  through under the body, the arms swing with bent elbows.

namespace
{
    const double pi = 3.14159265358979323846;
    typedef human_body HB;
    inline double clamp(double x, double a, double b) {return std::max(a,std::min(b,x));}
    inline double wrap(double a) {while(a>pi) a -= 2.0*pi; while(a<-pi) a += 2.0*pi; return a;}
    inline double smooth(double s) {s = clamp(s,0.0,1.0); return s*s*s*(10.0 + s*(-15.0 + 6.0*s));}
}

// from a walk: the foot stance_ has just landed
void human_motor::start_run()
{
    set_mode(RUN);
    fly_ = false; ts_ = 0.0; trun_ = 0.0;
    vint_ = 0.0;
    vtd_ = b->vcom(2); ztd_ = b->com(2);
    for(int side=0; side<2; ++side) {lift_[side] = b->sole(side); toff2_[side] = 0.0; pit_[side] = 0.6;}
}

void human_motor::run(double h)
{
    const vec C = b->com;
    const vec2 c = C.head<2>(), v = b->vcom.head<2>();
    const double M = b->M, W = M*b->g, sl = std::sqrt(b->leg/0.9275), Hs = b->H/1.75;

    // the heading and the speed
    const double rt = std::min(R.rate,R.alat/std::max(1.0,vcmd_.norm()))*h;
    head_ = wrap(head_+clamp(wrap(hwant-head_),-rt,rt));
    const double turn = wrap(hwant-head_);
    // (no running in water higher than the shins)
    const double vmax = R.vmax*sl + smooth((waterdepth()/b->H-0.08)/0.06)*(1.2-R.vmax)*sl;
    const double s0 = vwant.norm(), s1 = std::min(s0,vmax)*std::max(0.3,std::cos(turn));
    const vec2 fx(std::cos(head_),std::sin(head_)), fy(-std::sin(head_),std::cos(head_));
    vcmd_ += clamp(s1-vcmd_.norm(),-R.dec*h,R.acc*h)*fx;
    vcmd_ = vcmd_.dot(fx)*fx;
    const double vc = std::max(0.5,vcmd_.dot(fx));
    ts_ += h; trun_ += h;
    vavg_ += h/(0.4+h)*(v.dot(fx)-vavg_);
    if(trun_>0.4) vint_ = clamp(vint_+R.ki*h*(vavg_-vc),-R.xi,R.xi);

    // the time on the ground and in the air
    const double Ts = sl*R.ts*std::pow(3.0*sl/std::max(1.2,vc),R.tx), Tf = sl*R.tf*smooth((trun_+0.35)/0.7);
    const int sw = 1-stance_;

    vec F[2] = {vec::Zero(),vec::Zero()}, p[2] = {b->sole(0),b->sole(1)};
    double Tz[2] = {0.0,0.0};
    bool st[2] = {false,false};
    const double load = b->footload[0]+b->footload[1];

    // ------------------------------------------------------------------------------------------------------------
    // the ground or the air
    // ------------------------------------------------------------------------------------------------------------
    if(!fly_ && (ts_>Ts || (ts_>0.6*Ts && load<0.02*W)))
    {
        // off the ground
        fly_ = true;
        const HB::segment &S = b->seg[stance_==0 ? HB::FOOT_R : HB::FOOT_L];
        lift_[stance_] = b->sole(stance_);
        toff2_[stance_] = 0.0;
        pit_[stance_] = clamp(std::atan2(-S.R(2,0),std::hypot(S.R(0,0),S.R(1,0))),-0.2,1.2);
        ts_ = 0.0;
        stance_ = sw;
    }
    else if(fly_ && ts_>0.3*Tf && b->footload[stance_]>0.05*W)
    {
        // landed on the other foot
        fly_ = false; ts_ = 0.0; ++nstep_;
        vtd_ = b->vcom(2); ztd_ = C(2);
        // slow enough to walk again (the body, too, not only what it wants)
        if(vc<R.vwalk*sl && (vavg_<1.8*sl || vc<0.6*sl))
        {
            vcmd_ = std::min(vc,1.3*sl)*fx;
            set_mode(WALK);
            vint_ = 0.0; offn_ = 3.0;
            zref_ = C(2);
            start_step(1-stance_);
            balance(h);
            return;
        }
    }

    // ------------------------------------------------------------------------------------------------------------
    // the leg that stands
    // ------------------------------------------------------------------------------------------------------------
    if(!fly_)
    {
        const int s = stance_;
        const vec so = b->sole(s);
        st[s] = true;
        // the push: half a sine over the time on the ground; the speed upwards at its end carries over the next flight,
        // and brings the body to the height it should run at
        const double zn = zg(c(0),c(1))+R.z0*b->leg+0.06*b->H;      // of the centre of mass at the landing
        const double vup = clamp(0.5*b->g*Tf + R.kz*(zn-ztd_),0.0,1.6);
        const double J = M*(b->g*Ts+vup-vtd_), Fm = 0.5*pi/Ts*J;
        const double q = clamp(ts_/Ts,0.0,1.0);
        const double vz = vtd_ + J/M*0.5*(1.0-std::cos(pi*q)) - b->g*ts_;
        double Fz = Fm*std::sin(pi*q) + R.dz*M*(vz-b->vcom(2));
        Fz = clamp(Fz,0.0,R.fmax*W);

        // the trunk upright, leaning a little into the run
        const mat &Rt = b->seg[HB::PELVIS].R;
        const mat Rd = (Eigen::AngleAxisd(head_,vec::UnitZ())*Eigen::AngleAxisd(R.lean*vc/3.0,vec::UnitY())).toRotationMatrix();
        const Eigen::AngleAxisd er(Rd*Rt.transpose());
        const vec th = wrap(er.angle())*er.axis();
        vec Td = (R.kt*th - R.dt*b->seg[HB::PELVIS].w)*M/75.0*Hs;
        const int l = sw==0 ? HB::HIP_R_P : HB::HIP_L_P;
        for(int n=0; n<3; ++n) Td += R.sw*(b->tau(l+n)-b->tff(l+n)+tacc_[n])*b->jnt[l+n].aw;
        const double tm = R.tmax*M/75.0*std::min(1.0,Fz/(0.5*W));
        for(int n=0; n<2; ++n) Td(n) = clamp(Td(n),-tm,tm);
        Td(2) = clamp(Td(2),-0.02*Fz,0.02*Fz);

        // the centre of pressure rolls from the middle of the foot to its ball
        const mat &Rf = b->seg[s==0 ? HB::FOOT_R : HB::FOOT_L].R;
        vec2 ax(Rf(0,0),Rf(1,0)); ax.normalize();
        const double z = std::max(0.4*b->leg,C(2)-so(2));
        const vec2 pc = so.head<2>() + ax*b->sole_l*(R.c0+(R.c1-R.c0)*q);
        p[s].head<2>() = pc;
        F[s](2) = Fz;
        F[s](0) = (Fz*(c(0)-pc(0)) - Td(1))/z;
        F[s](1) = (Fz*(c(1)-pc(1)) + Td(0))/z;
        const double fh = std::hypot(F[s](0),F[s](1)), fm = 0.9*std::min(0.5,b->grip())*Fz;
        if(fh>fm) {F[s](0) *= fm/fh; F[s](1) *= fm/fh;}
        Tz[s] = Td(2);

        const int k = s==0 ? HB::HIP_R_P : HB::HIP_L_P;
        const double kds[6] = {4.0,6.0,3.0,4.0,2.0,2.0};
        for(int n=0; n<6; ++n)
        {
            b->kp(k+n) = 0.0; b->kd(k+n) = kds[n]*M/75.0; b->qdt(k+n) = 0.0; b->qt(k+n) = b->q(k+n);
            qtl_(k+n) = b->q(k+n);
        }
    }

    // ------------------------------------------------------------------------------------------------------------
    // the free legs
    // ------------------------------------------------------------------------------------------------------------
    double acc[2][6] = {{0.0}};
    for(int side=0; side<2; ++side)
    if(!st[side])
    {
        toff2_[side] += h;
        const double sg = side==0 ? -1.0 : 1.0;
        // the time to its landing
        const double left = side==stance_ && fly_ ? Tf-ts_ : (fly_ ? Tf-ts_+Ts+Tf : Ts-ts_+Tf);
        const double tot = std::max(0.2,toff2_[side]+left);
        const vec2 dv = v-vcmd_;
        // the centre of the way of the body over the foot, more or less for the speed
        vec2 tg = c + v*std::max(0.0,left) + 0.5*Ts*v + clamp(R.kv*dv.dot(fx)+vint_,-R.xa,R.xb)*fx + (R.kv*dv.dot(fy)+sg*R.wide*Hs)*fy;
        // (less the way of the centre of pressure to the ball of the foot)
        tg -= 0.5*(R.c0+R.c1)*b->sole_l*fx;
        vec2 d = tg-(c+v*std::max(0.0,left));
        const double dn = d.norm(), dm = 0.62*b->leg;
        if(dn>dm) tg -= d*(1.0-dm/dn);
        const double zt = zg(tg(0),tg(1));
        const vec to(tg(0),tg(1),zt);
        if(side==stance_) to_ = to;
        vec xt[3]; double pitch[3];
        const double cl = R.clear*Hs*clamp(vc/3.0,0.5,1.3);
        for(int n=0; n<3; ++n)
        {
            const double tn = toff2_[side]+(n-1)*0.010, r = clamp(tn/tot,0.0,1.0);
            const double a = smooth(r);
            xt[n] = lift_[side] + a*(to-lift_[side]);
            // up behind first, then forward low
            const double u = r<0.35 ? smooth(r/0.35*0.5+0.5)*2.0-1.0 : 1.0-smooth((r-0.35)/0.65);
            xt[n](2) = lift_[side](2)*(1.0-a)+a*zt + cl*std::max(0.0,u);
            pitch[n] = (pit_[side]+R.fold*std::sin(pi*clamp(r/0.7,0.0,1.0)))*(1.0-smooth((r-0.25)/0.70)) - 0.03*a;
            if(tn>tot) xt[n](2) -= 1.0*(tn-tot);
        }
        swing(h,side,xt,pitch,head_,ground(tg(0),tg(1)));
        for(int n=0; n<6; ++n) acc[side][n] = tacc_[n];
    }

    // ------------------------------------------------------------------------------------------------------------
    // the trunk and the arms
    // ------------------------------------------------------------------------------------------------------------
    {
        const double s = M/75.0;
        const double yw = wrap(std::atan2(b->seg[HB::PELVIS].R(1,0),b->seg[HB::PELVIS].R(0,0))-head_);
        pose(HB::WAIST_P,0.06,1000.0*s,h,3.0); pose(HB::WAIST_R,0.0,1000.0*s,h,3.0);
        pose(HB::WAIST_Y,clamp(1.5*yw,-0.5,0.5),400.0*s,h,6.0);
        pose(HB::NECK_P,-0.08,80.0*s,h,3.0); pose(HB::NECK_R,0.0,80.0*s,h,3.0); pose(HB::NECK_Y,0.0,40.0*s,h,3.0);
        const double hr = b->q(HB::HIP_R_P), hl = b->q(HB::HIP_L_P);
        for(int side=0; side<2; ++side)
    {
        // the hands from the hip up to the chest and towards the middle: the elbow closes in front and opens behind
        const double sw = R.arm*(side==0 ? hl-hr : hr-hl);
        arm(side,sw-0.22,0.13,-0.40-0.25*sw,clamp(1.62+0.55*sw,1.0,2.1),60.0*s,h,9.0);
    }
    }
    feedforward(h,F,p,Tz,st);
    for(int side=0; side<2; ++side)
    if(!st[side])
    for(int n=0; n<6; ++n) b->tff((side==0 ? HB::HIP_R_P : HB::HIP_L_P)+n) += acc[side][n];
    for(int n=0; n<6; ++n) tacc_[n] = acc[sw][n];

    margin = 0.05; lean = 0.0;
    const double up = b->seg[HB::THORAX].R(2,2), low = C(2)-zg(c(0),c(1));
    if(up<0.6 || low<0.7*b->leg) {set_mode(FALL); return;}
}
