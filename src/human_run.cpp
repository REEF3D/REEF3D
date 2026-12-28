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
#include<cmath>
#include<algorithm>

//  Running: from about twice the walking speed of a stroll the body flies from one foot to the other.  The leg that stands pushes
//  the body up again as a spring would, by just as much as the next flight needs; the force on the ground goes through the
//  centre of mass but for what holds the trunk.  The way of the body over a foot is that of an inverted pendulum under this push: it is
//  integrated ahead over the rest of the stance, the flight and the next stance, linear in where the foot lands and where under the sole
//  the force acts.  From this follows where the foot has to land for the speed wanted after it, forward and sideways (the simplest
//  case: Raibert 1986), and how the ankle corrects what is left while the foot stands.  The free leg folds and comes through under the
//  body, trunk and arms move as measured on runners (the mean course of 24 runs at 2.7 to 4.2 m/s of three persons in the motion capture
//  database of Carnegie Mellon University).

namespace
{
    const double pi = 3.14159265358979323846;
    typedef human_body HB;
    inline double clamp(double x, double a, double b) {return std::max(a,std::min(b,x));}
    inline double wrap(double a) {while(a>pi) a -= 2.0*pi; while(a<-pi) a += 2.0*pi; return a;}
    inline double smooth(double s) {s = clamp(s,0.0,1.0); return s*s*s*(10.0 + s*(-15.0 + 6.0*s));}

    // the push over the stance: half a sine, by sk earlier (the leg that stretches fast at the end pushes little)
    inline double push(double q, double sk) {return std::sin(pi*q)+sk*std::sin(2.0*pi*q);}

    // the way over a foot under this push, from the part q0 of the stance to its end: x'' = k(t) (x-p), linear in the place
    // and the speed at the start, in the centre of pressure (from c0 to c1 over the part cq of the stance) and in a steady acceleration
    struct pendulum {double xx = 1.0, vx = 0.0, xv = 0.0, vv = 1.0, xp = 0.0, vp = 0.0, xa = 0.0, va = 0.0;};
    inline double rolled(double q, double c0, double c1, double cq) {return c0+(c1-c0)*std::min(1.0,q/cq);}
    pendulum over(double q0, double T, double jz, double c0, double c1, double cq, double sk)
    {
        // (jz: the push over the mass and the height)
        pendulum P;
        const int N = std::max(2,int(14.0*(1.0-q0))+1);
        const double dt = (1.0-q0)*T/N;
        for(int n=0; n<N; ++n)
        {
            const double q = q0+(n+0.5)*(1.0-q0)/N, k = jz*0.5*pi/T*push(q,sk), p = rolled(q,c0,c1,cq);
            auto go = [&](double &x, double &v, double f, double a)
            {
                const double xm = x+0.5*dt*v;
                v += dt*(k*(xm-f)+a);
                x = xm+0.5*dt*v;
            };
            go(P.xx,P.vx,0.0,0.0); go(P.xv,P.vv,0.0,0.0); go(P.xp,P.vp,p,0.0); go(P.xa,P.va,0.0,1.0);
        }
        return P;
    }
}

// from a walk: the body comes over the foot stance_, the other one is on its way
void human_motor::start_run()
{
    set_mode(RUN);
    fly_ = false; trun_ = 0.0; trip_ = 0.0; T_ = R.ts*std::sqrt(b->leg/0.9275)*R.t0; ts_ = R.q0*T_;
    vint_ = 0.0; miss_ = 0.0; vup_ = 0.0; px_ = 0.15*b->leg; low_ = 0.0; vlat_ = 0.0; mwf_.setZero();
    // (it is already on its foot: the landing that would have led to where it is now, and the push goes on from there)
    {
        const vec2 f(std::cos(head_),std::sin(head_));
        const double q = R.q0, g = b->g, vup = 0.5*g*0.05+along(b->com.head<2>(),f,0.5*b->leg)*b->vcom.head<2>().dot(f);
        const double A = 0.5*(1.0-std::cos(pi*q)+0.5*R.sk*(1.0-std::cos(2.0*pi*q)));
        vtd_ = (b->vcom(2)+g*ts_-(g*T_+vup)*A)/(1.0-A);
        ztd_ = b->com(2) - vtd_*ts_ - (g*T_+vup-vtd_)*0.5*(ts_*(1.0+0.5*R.sk)-T_/pi*(std::sin(pi*q)+0.25*R.sk*std::sin(2.0*pi*q))) + 0.5*g*ts_*ts_;
    }
    for(int side=0; side<2; ++side)
    {
        const HB::segment &S = b->seg[side==0 ? HB::FOOT_R : HB::FOOT_L];
        lift_[side] = S.x-b->seg[side==0 ? HB::THIGH_R : HB::THIGH_L].x; toff2_[side] = 0.0;
        pit_[side] = clamp(std::atan2(-S.R(2,0),std::hypot(S.R(0,0),S.R(1,0))),-0.2,1.2);
    }
    vcmd_ = std::max(b->vcom.head<2>().norm(),vcmd_.norm())*vec2(std::cos(head_),std::sin(head_));
}

void human_motor::run(double h)
{
    const vec C = b->com;
    const vec2 c = C.head<2>(), v = b->vcom.head<2>();
    const double M = b->M, W = M*b->g, sl = std::sqrt(b->leg/0.9275), Hs = b->H/1.75;

    // the heading and the speed
    // (it does not turn away from the way that the body really goes: that takes its steps to the side)
    const double lead = std::fabs(vlat_)/std::max(1.0,vavg_), rate = std::min(R.rate,R.alat/std::max(1.0,vcmd_.norm()))*clamp((R.lead-lead)/(0.5*R.lead),0.0,1.0);
    double om = clamp(wrap(hwant-head_)/0.15,-rate,rate);
    // (nor from its hips and shoulders)
    const mat &Rq = b->seg[HB::PELVIS].R, &Rs = b->seg[HB::THORAX].R;
    const double ahead = -0.5*(wrap(std::atan2(Rq(1,0),Rq(0,0))-head_)+wrap(std::atan2(Rs(1,0),Rs(0,0))-head_));
    om *= clamp((R.lead-ahead*(om>0.0 ? 1.0 : -1.0))/(0.5*R.lead),0.0,1.0);
    head_ = wrap(head_+om*h);
    const double turn = wrap(hwant-head_);
    const vec2 fx(std::cos(head_),std::sin(head_)), fy(-std::sin(head_),std::cos(head_));
    const double gk = along(c,fx,0.5*b->leg), gs = along(c,fy,0.3*b->leg);
    // (slower on slopes, and in water, the higher it is up to the shins; higher than that nobody runs)
    const double dry = R.vmax*sl/(1.0+R.su*std::max(0.0,gk)+R.sd*std::max(0.0,-gk)+R.sc*std::fabs(gs));
    // (and up a steep bank they walk)
    const double steep = smooth((gk-0.18)/0.06);
    const double vmax = dry + clamp((waterdepth()/b->H-0.01)/0.09,0.0,1.0)*(std::min(1.2*sl,dry)-dry);
    const double sw0 = vwant.norm(), s0 = sw0<R.vwalk*sl ? std::min(sw0,R.vb*sl) : sw0;     // (to a walk: braked to below it, or the first step is too long)
    const double s1 = std::min(s0,vmax+steep*(std::min(1.1*sl,vmax)-vmax))*std::max(0.3,std::cos(turn))*(1.0-R.los*low_);
    vcmd_ = std::max(0.0,std::min(std::max(std::max(vavg_+R.lag,1.7*sl),vcmd_.norm()-R.dec*h),vcmd_.norm()+clamp(s1-vcmd_.norm(),-R.dec*h,R.acc*h)))*fx;
    const double vc = std::max(0.5,vcmd_.dot(fx));
    ts_ += h; trun_ += h;
    mwf_ += h/(0.3+h)*(b->Mw.head<2>()-mwf_);
    vavg_ += h/(0.4+h)*(v.dot(fx)-vavg_);
    vlat_ += h/(0.3+h)*(v.dot(fy)-vlat_);
    if(trun_>0.6) vint_ = clamp(vint_+R.ki*h*(vc-vavg_),-R.xi,R.xi);

    // the time on the ground and in the air
    const int sw = 1-stance_;
    const double Tf = sl*std::max(0.03,R.tf+R.tg*(vc/sl-3.0))*smooth((trun_+0.35)/0.7)/(1.0+R.tfd*std::max(0.0,-gk))*(1.0-R.lof*low_), T0 = sl*R.ts*std::pow(3.0*sl/std::max(R.vt*sl,vc),R.tx);
    const double Ts = fly_ ? T0 : T_;

    vec F[2] = {vec::Zero(),vec::Zero()}, p[2] = {b->sole(0),b->sole(1)};
    double Tz[2] = {0.0,0.0};
    bool st[2] = {false,false};
    const double load = b->footload[0]+b->footload[1];

    // of the centre of mass over the ground at a landing, the foot so far ahead [legs]
    auto height = [&](double reach) {return (R.z0-R.z1*reach*reach+R.zd*clamp(-gk,0.0,0.35))*b->leg+0.06*b->H;};
    auto ground_time = [&](double ahead, double vx, double off)
    {
        // longer when the free leg has left the ground late and has to come through, shorter when the foot would be left behind
        const double T = clamp(R.tsw*sl-off-Tf,T0,1.5*T0);
        return std::max(0.6*T0,std::min(T,(R.back*b->leg+ahead)/std::max(1.0,vx)));
    };

    // ------------------------------------------------------------------------------------------------------------
    // the ground or the air
    // ------------------------------------------------------------------------------------------------------------
    if(!fly_ && (ts_>Ts || (ts_>0.6*Ts && load<0.02*W) || (c-b->sole(stance_).head<2>()).dot(fx)>(R.back+0.08)*b->leg))
    {
        // off the ground
        fly_ = true;
        if(trun_>0.3 && vavg_<vc+0.2*sl) {miss_ = clamp(miss_+R.kl*(vup_-b->vcom(2)),-0.3,0.8);}
        const HB::segment &S = b->seg[stance_==0 ? HB::FOOT_R : HB::FOOT_L];
        lift_[stance_] = S.x-b->seg[stance_==0 ? HB::THIGH_R : HB::THIGH_L].x;
        toff2_[stance_] = 0.0;
        pit_[stance_] = clamp(std::atan2(-S.R(2,0),std::hypot(S.R(0,0),S.R(1,0))),-0.2,1.2);
        ts_ = 0.0; trip_ = 0.0;
        stance_ = sw;
    }
    // (a foot that touches the ground on its way, far from its place, goes on, and higher)
    else if(fly_ && ts_<Tf && b->footload[stance_]>0.05*W && b->footload[stance_]<0.5*W && (to_.head<2>()-b->sole(stance_).head<2>()).dot(fx)>0.14*b->leg) trip_ = 1.0;
    else if(fly_ && ts_>0.3*Tf && b->footload[stance_]>0.05*W)
    {
        // landed on the other foot
        fly_ = false; ts_ = 0.0; ++nstep_;
        T_ = ground_time((b->sole(stance_).head<2>()-c).dot(fx),v.dot(fx),toff2_[1-stance_]);
        vtd_ = b->vcom(2); ztd_ = C(2);
        // (too low: the leg gets the time to push the body up again)
        low_ = clamp((height(0.5*vc*T0/b->leg)+zg(c(0)+0.15*b->leg*fx(0),c(1)+0.15*b->leg*fx(1))-C(2))/(0.06*b->leg)-0.2,0.0,1.0);
        T_ *= 1.0+R.lot*low_;
        // slow enough to walk again (the body, too, not only what it wants)
        // (and straight: not in the middle of a turn, and not while the hips are turned off the way)
        const mat &Rp = b->seg[HB::PELVIS].R;
        const double skew = std::fabs(wrap(std::atan2(Rp(1,0),Rp(0,0))-head_)), side = std::fabs(v.dot(fy));
        const bool even = (skew<0.2 && side<0.35*sl) || vavg_<0.5*sl;
        const double vh = std::min(R.vwalk*sl,s1+R.vs*sl);     // (to a stop: slower first)
        if(even && ((s1<R.vwalk*sl && vc<vh && (vavg_<1.8*sl || vc<0.6*sl)) || (trun_>1.0 && vavg_<0.7*sl)))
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

    // where the right leg is in its cycle
    const double fs = 0.5*Ts/(Ts+Tf), ps = fly_ ? 1.0-(0.5-fs)*(1.0-clamp(ts_/Tf,0.0,1.0)) : fs*clamp(ts_/Ts,0.0,1.0);
    phr_ = stance_==0 ? ps : ps+0.5;

    // ------------------------------------------------------------------------------------------------------------
    // the way of the body: the height at the next landing, the speed upwards that leads there, the next stances
    // ------------------------------------------------------------------------------------------------------------
    const double g = b->g, wd = R.wide*Hs, sL = b->sole_l;
    const double zs = height(0.5*vc*Ts/b->leg);
    const vec2 cn = c + fx*vc*(fly_ ? std::max(0.0,Tf-ts_) : Ts-ts_+Tf);
    const double zn = zg(cn(0)+0.15*b->leg*fx(0),cn(1)+0.15*b->leg*fx(1))+zs;
    // in the air: how long the flight still lasts (as planned, or longer until the leg reaches the ground), the height of the body at its end
    double tl = std::max(0.0,Tf-ts_);
    if(fly_)
    {
        const double vz = b->vcom(2), dz = C(2)-zn;
        if(dz>0.0 || vz*vz+2.0*b->g*dz>0.0) tl = clamp((vz+std::sqrt(std::max(0.0,vz*vz+2.0*b->g*dz)))/b->g,tl,Tf+0.12);
    }
    // (when it slows down the leg ahead brakes and lifts the body by itself)
    const double slow = clamp((vavg_-vc)/(0.6*sl),0.0,1.0);
    const double es = 0.5*(1.0+0.5*R.sk), vup0 = 0.5*g*Tf, vupn = (zn-ztd_-(1.0-es)*vtd_*Ts-(es-0.5)*g*Ts*Ts+0.5*g*Tf*Tf)/(Tf+es*Ts), vup = clamp(vup0+gk*vc+R.kz*(1.0-0.7*slow)*(vupn-vup0-gk*vc),-1.0,2.4), miss = miss_*(1.0-slow)*clamp((vc/sl-R.vj)/1.0,0.0,1.0);
    const vec2 af(Fwf(0)/M,Fwf(1)/M);               // of the water
    // (the next stance, with the push of a steady step)
    const double Tn = ground_time(px_,std::max(v.dot(fx),0.5*(v.dot(fx)+vc)),R.tsw*sl);
    const pendulum N = over(0.0,Tn,(g*Tn+2.0*vup0)/zs,R.c0*sL,R.c1*sL,R.cq,R.sk);
    const double swy = wd*N.vx/(1.0+N.vv);          // the speed sideways that takes the body from foot to foot
    const double vgo = vc+vint_;

    // the state at the next landing
    double zl = C(2)+b->vcom(2)*tl-0.5*g*tl*tl;
    vec2 ct = c+v*tl, vt = v;
    pendulum S;
    if(!fly_)
    {
        const vec so = b->sole(stance_);
        const double q = clamp(ts_/Ts,0.0,1.0), z = std::max(0.4*b->leg,C(2)-so(2));
        S = over(q,Ts,(g*Ts+vup-vtd_)/z,R.c0*sL,R.c1*sL,R.cq,R.sk);
        const vec2 r = c-so.head<2>();
        const double sg = stance_==0 ? -1.0 : 1.0;
        // (what a turn asks for to the side until then)
        const double vy = R.ct*vgo*std::sin(clamp(om*(Ts-ts_),-0.5,0.5));
        // what the ankle does: the centre of pressure off its way, for the speed wanted at the end of the stance
        const double ex = S.vx*r.dot(fx)+S.vv*v.dot(fx)+S.vp+S.va*af.dot(fx)-vgo, ey = S.vx*r.dot(fy)+S.vv*v.dot(fy)+S.va*af.dot(fy)+sg*swy-vy;
        const double pn = rolled(q,R.c0,R.c1,R.cq)*sL, dx = clamp(pn+clamp(R.kc*ex/std::max(S.vx,0.8),-R.cx*sL,R.cx*sL),-0.9*sL,0.95*sL)-pn, dy = clamp(R.kc*ey/std::max(S.vx,0.8),-0.8*b->sole_w,0.8*b->sole_w);
        const vec2 u = fx*(S.xx*r.dot(fx)+S.xv*v.dot(fx)+S.xp+S.xa*af.dot(fx)+(1.0-S.xx)*dx) + fy*(S.xx*r.dot(fy)+S.xv*v.dot(fy)+S.xa*af.dot(fy)+(1.0-S.xx)*dy);
        vt = fx*(ex+vgo-S.vx*dx) + fy*(ey-sg*swy+vy-S.vx*dy);
        ct = so.head<2>()+u+vt*Tf;
        zl = ztd_+(1.0-es)*vtd_*Ts+es*vup*Ts+(es-0.5)*g*Ts*Ts+vup*Tf-0.5*g*Tf*Tf;

        // --------------------------------------------------------------------------------------------------------
        // the leg that stands
        // --------------------------------------------------------------------------------------------------------
        const int s = stance_;
        st[s] = true;
        // the push: half a sine over the time on the ground, and the way up and down held to it
        vup_ = vup;
        const double J = M*(g*Ts+vup+miss-vtd_), Fm = 0.5*pi/Ts*J;
        const double vz = vtd_ + J/M*0.5*(1.0-std::cos(pi*q)+0.5*R.sk*(1.0-std::cos(2.0*pi*q))) - g*ts_;
        const double zp = ztd_ + vtd_*ts_ + J/M*0.5*(ts_*(1.0+0.5*R.sk)-Ts/pi*(std::sin(pi*q)+0.25*R.sk*std::sin(2.0*pi*q))) - 0.5*g*ts_*ts_;
        double Fz = Fm*push(q,R.sk) + M*std::min(1.0,4.0*std::min(q,1.0-q))*(R.dz*(vz-b->vcom(2))+R.pz*(zp-C(2)));
        Fz = clamp(Fz,0.0,R.fmax*W);

        // the trunk upright, leaning a little into the run and up the slope, and into a turn
        const mat &Rt = b->seg[HB::PELVIS].R;
        lean = clamp(R.lean*vc/(3.0*sl)+R.leans*gk,-0.1,0.35);
        const mat Rd = (Eigen::AngleAxisd(head_,vec::UnitZ())*Eigen::AngleAxisd(lean,vec::UnitY())*Eigen::AngleAxisd(-R.bank*std::atan(om*vavg_/g),vec::UnitX())).toRotationMatrix();
        const Eigen::AngleAxisd er(Rd*Rt.transpose());
        const vec th = wrap(er.angle())*er.axis();
        vec Td = (R.kt*th - R.dt*b->seg[HB::PELVIS].w)*M/75.0*Hs;
        const int l = sw==0 ? HB::HIP_R_P : HB::HIP_L_P;
        for(int n=0; n<3; ++n) Td += R.sw*(b->tau(l+n)-b->tff(l+n)+tacc_[n])*b->jnt[l+n].aw;
        // (and against what the water does to the legs)
        const double tm = R.tmax*M/75.0*std::min(1.0,Fz/(0.5*W));
        for(int n=0; n<2; ++n) Td(n) = clamp(Td(n),-tm,tm) - clamp(R.mw*mwf_(n)*(Ts+Tf)/Ts,-tm,tm);
        // (about the vertical: the turning of the whole body, not the swing of the hips that belongs to a step)
        const mat &Rb = b->seg[HB::THORAX].R;
        const double yaw = 0.5*(wrap(std::atan2(Rt(1,0),Rt(0,0))-head_)+wrap(std::atan2(Rb(1,0),Rb(0,0))-head_));
        const double tz = -(R.ky0*yaw*M/75.0*Hs*Hs + R.kyl*b->hang(2));
        Td(2) = clamp(tz,-R.tz*Fz,R.tz*Fz);

        // along the foot and across it
        const mat &Rf = b->seg[s==0 ? HB::FOOT_R : HB::FOOT_L].R;
        vec2 ax(Rf(0,0),Rf(1,0)); ax.normalize();
        const vec2 ay(-ax(1),ax(0));
        const vec2 pc = so.head<2>() + ax*(pn+dx) + ay*dy;
        p[s].head<2>() = pc;
        F[s](2) = Fz;
        F[s](0) = (Fz*(c(0)-pc(0)) - Td(1))/z;
        F[s](1) = (Fz*(c(1)-pc(1)) + Td(0))/z;
        // what turns the body back that the sole cannot hold: to the side ahead of the body, and back behind it
        {
            const double rx = (pc-c).dot(fx), my = clamp(R.ty*(tz-Td(2)),-0.08*Fz,0.08*Fz);
            const double fs = my*rx/(rx*rx+0.02*b->leg*b->leg);
            F[s](0) += fs*fy(0); F[s](1) += fs*fy(1);
        }
        const double fh = std::hypot(F[s](0),F[s](1)), fm = 0.9*b->grip()*Fz;
        if(fh>fm) {F[s](0) *= fm/fh; F[s](1) *= fm/fh;}
        Tz[s] = Td(2);

        const int k = s==0 ? HB::HIP_R_P : HB::HIP_L_P;
        const double kds[6] = {4.0,6.0,3.0,4.0,2.0,2.0};
        for(int n=0; n<6; ++n)
        {
            b->kp(k+n) = 0.0; b->kd(k+n) = R.kd*kds[n]*M/75.0; b->qdt(k+n) = 0.0; b->qt(k+n) = b->q(k+n);
            qtl_(k+n) = b->q(k+n);
        }
    }

    // ------------------------------------------------------------------------------------------------------------
    // the free legs: in the measured course against the hip, to where the foot has to land
    // ------------------------------------------------------------------------------------------------------------
    double acc[2][6] = {{0.0}};
    G.ks = R.ks; G.acc = R.as;
    for(int side=0; side<2; ++side)
    if(!st[side])
    {
        toff2_[side] += h;
        const double sg = side==0 ? -1.0 : 1.0;
        const bool next = side!=stance_ || fly_;    // it lands next (not the one that has just left the ground while the other flies)
        const bool lands = fly_ ? side==stance_ : next;
        // the time to its landing
        const double left = fly_ ? (lands ? tl : tl+Ts+Tf) : Ts-ts_+Tf;
        const double tot = std::max(0.2,toff2_[side]+left);
        // the place under the sole for the speed wanted after it, as far as the leg reaches
        const double vf = vt.dot(fx);
        // (the less the faster it is already, and not while the body is low)
        const double dv = clamp(R.kx*(vgo-vf),-R.xb,R.xa*clamp(2.5*(1.0-vf/(1.15*R.vmax*sl)),0.1,2.0)*clamp(1.0-(zs-zl+zg(ct(0),ct(1)))/(0.06*b->leg),0.0,1.0));
        double px = (N.vp+(N.vv-1.0)*vf-dv)/N.vx, py = sg*wd;
        px += N.va/N.vx*af.dot(fx);
        py += R.ky*N.vv/N.vx*(vt.dot(fy)-sg*swy) + N.va/N.vx*af.dot(fy) - R.ct*vgo*std::sin(clamp(om*(left+Ts),-0.7,0.7))/N.vx;
        vec2 cl = ct;
        if(!lands) {cl = c+v*std::max(0.0,left); px = 0.5*vc*Ts; py = sg*wd;}
        py = sg*std::max(sg*py,-0.12*b->leg);
        px = clamp(px,-0.35*b->leg,0.55*b->leg);
        const double dn = std::hypot(px,py), dm = 0.60*b->leg;
        if(dn>dm) {px *= dm/dn; py *= dm/dn;}
        const vec2 tg = cl+px*fx+py*fy;
        const double zt = zg(tg(0),tg(1));
        const vec to(tg(0),tg(1),zt);
        if(lands) {to_ = to; px_ = px;}
        // the hip at the landing, the ankle against it
        const vec &hip = b->seg[side==0 ? HB::THIGH_R : HB::THIGH_L].x, &vh = b->vel;
        const mat Rg = ground(tg(0),tg(1));
        const vec hl(hip(0)+cl(0)-c(0),hip(1)+cl(1)-c(1),hip(2)+(lands ? clamp(zl,zt+0.8*zs,zt+1.03*zs) : zt+zs)-C(2));
        const vec at = to - Rg*Eigen::AngleAxisd(head_,vec::UnitZ())*b->solec, rt1 = at-hl;
        const double am = R.fold*std::pow(clamp(vc/(3.4*sl),0.3,1.3),R.foldv)*b->leg;
        if(trip_<1.0 && lands && !fly_ && b->footload[side]>0.02*W && toff2_[side]<0.75*tot) trip_ = 1.0;
        vec xt[3]; double pitch[3];
        for(int n=0; n<3; ++n)
        {
            const double tn = toff2_[side]+(n-1)*0.010, r = clamp(tn/tot,0.0,1.0), a = smooth(r);
            const double s1 = std::sin(pi*r), s2 = std::sin(2.0*pi*r), s3 = std::sin(3.0*pi*r), s4 = std::sin(4.0*pi*r);
            vec d = lift_[side] + a*(rt1-lift_[side]);
            const double fw = am*(-0.145*s1-0.092*s2+0.022*s3-0.035*s4);
            d(0) += fw*fx(0); d(1) += fw*fx(1);
            d(2) += am*(0.293*s1+0.074*s2-0.074*s3-0.016*s4);
            pitch[n] = pit_[side]*(1.0-a) + am/b->leg*(0.879*s1+0.312*s2-0.174*s3);
            const mat Rf = Eigen::AngleAxisd(head_,vec::UnitZ())*Eigen::AngleAxisd(pitch[n],vec::UnitY()).toRotationMatrix();
            xt[n] = hip + (n-1)*0.010*vh + d + Rf*b->solec;
            // (the height against the ground the closer it comes to it: the hips go up and down)
            xt[n](2) += a*(hl(2)-hip(2)-(n-1)*0.010*vh(2));
            // over what stands up from the ground
            const vec toe = xt[n]+Rf*vec(sL,0.0,0.0);
            const double low = std::min(toe(2),xt[n](2)) - std::max(zg(toe(0),toe(1)),zg(xt[n](0),xt[n](1)));
            const double up = (R.clear*Hs+0.05*trip_*Hs)*smooth(std::min(4.0*r,8.0*(1.0-r))) - low;
            if(up>0.0 && r>0.05 && r<0.98) xt[n](2) += up*smooth(6.0*std::min(r-0.05,0.98-r)+0.2);
            if(tn>tot) xt[n](2) -= 1.0*(tn-tot);
        }
        swing(h,side,xt,pitch,head_,Rg);
        for(int n=0; n<6; ++n) acc[side][n] = tacc_[n];
    }

    upper(h);
    feedforward(h,F,p,Tz,st);
    for(int n=0; n<6; ++n) tacc_[n] = acc[sw][n];

    margin = 0.05;
    const double up = b->seg[HB::THORAX].R(2,2), low = C(2)-zg(c(0),c(1));
    if(up<0.6 || low<0.7*b->leg) {set_mode(FALL); return;}
}
