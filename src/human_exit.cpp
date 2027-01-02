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


#include"human_exit.h"
#include<cmath>
#include<algorithm>

namespace
{
    inline double smooth(double x) {x = std::max(0.0,std::min(1.0,x)); return x*x*(3.0-2.0*x);}
    const double pi = 3.14159265358979;
}

double human_exit::force(const car_body &c, int k)
{
    // the levels above the lower edge of the door, 0.08 m above the floor; 1 m wide, pushed at 0.9 of it
    const double x = k<2 ? 0.5*(c.door0+c.door1) : 0.5*(c.door1+c.door2), z = c.gc+0.10;
    const vec p = c.world(vec(x,(k%2==0 ? -0.5 : 0.5)*c.B,z));
    const double ho = c.w.wet ? std::max(0.0,c.level(p(0),p(1))-p(2)) : 0.0, in = c.cabin();
    // (filled up to the roof: the pressure inside is the one outside)
    const double hi = in>=c.H ? ho : std::max(0.0,in-0.08);
    return 30.0+std::max(0.0,0.5*9810.0*(ho*ho-hi*hi)*0.5/0.9);
}

human_exit::vec human_exit::beside(const car_body &c, int k)
{
    const double x = k<2 ? 0.55*c.door1+0.45*c.door0 : 0.5*(c.door1+c.door2);
    return c.world(vec(x,(k%2==0 ? -1.0 : 1.0)*(0.5*c.B+0.42),0.0));
}

int human_exit::pick(const car_body &c, const human_map &m, const std::vector<box> &O, const bool *busy, double &T) const
{
    // the own side and the other one; then over the seats, to the front or to the rear
    int best = -1; double cost = 1.0e20;
    const vec p0 = c.world(vec::Zero());
    for(int n=0; n<(c.type==car_body::VAN ? 2 : 4); ++n)
    {
        const int k = seat^n;
        const double reach = (n%2==1 ? 4.0 : 0.0)+(n>1 ? 6.0 : 0.0);
        const vec x = beside(c,k);
        // room beside the car: no wall, no other car
        bool room = m.inside(x(0),x(1)) && m.zg[m.at(x(0),x(1))]<p0(2)+0.6;
        for(const box &o : O)
        {
            const double dx = x(0)-o.x(0), dy = x(1)-o.x(1);
            if(std::fabs(o.c*dx+o.s*dy)<o.a+0.25 && std::fabs(-o.s*dx+o.c*dy)<o.b+0.25) room = false;
        }
        if(!room || c.R(2,2)<0.5) continue;
        const double F = force(c,k);
        const bool open = c.door[k]>0.5;
        if(!busy[k] && F<push && (n<2 || open))
        {
            // (the door is the better way as long as it opens, but not in a car that floats)
            const double T1 = (open ? 1.0 : 3.0+7.0*(F/push)*(F/push))+reach, C = T1+(afloat && !open ? 30.0 : 0.0);
            if(C<cost) {cost = C; best = k; T = T1;}
        }
        // the window: before the water reaches its edge; belt, glass down
        const vec e = c.world(vec(k<2 ? 0.5*(c.door0+c.door1) : 0.5*(c.door1+c.door2),(k%2==0 ? -0.5 : 0.5)*c.B,c.waist));
        const bool dry = !c.w.wet || c.level(e(0),e(1))<e(2)-0.02, down = c.window[k]>0.5;
        if(!busy[4+k] && dry && (n<2 || down))
        {
            const double T1 = (down ? 1.0 : 6.0)+reach, C = T1+(afloat ? 0.0 : 30.0);
            if(C<cost) {cost = C; best = 4+k; T = T1;}
        }
    }
    return best;
}

int human_exit::step(double t, double dt, bool lost, car_body &c, const human_map &m, const std::vector<box> &O, bool *busy)
{
    if(stage==OUTSIDE) return NONE;
    if(lost && tlost_<0.0) tlost_ = t;

    // nobody steps out of a car that is carried along faster than one runs
    const bool fast = c.v.head<2>().norm()>1.5;
    if(stage==SEATED)
    {
        if(tlost_<0.0 || t<tlost_+react || t<ttry_ || fast) return NONE;
        double T = 0.0;
        const int k = pick(c,m,O,busy,T);
        if(k<0)
        {
            // neither door nor window: again in a moment
            ttry_ = t+0.5;
            bool all = true;
            for(int n : {0,1}) all = all && !busy[seat^n] && !busy[4+(seat^n)];
            if(told_ || !all) return NONE;
            told_ = true;
            return SHUT;
        }
        way_ = k; busy[k] = true;
        stage = k<4 ? DOOR : WINDOW;
        t0_ = t; t1_ = t+T;
        return STARTS;
    }

    busy[way_] = true;
    if(stage==DOOR)
    {
        if(t<t1_ || (fast && c.door[way_]<=0.2)) return NONE;
        if(force(c,way_)>=push) {stage = SEATED; busy[way_] = false; ttry_ = t; return NONE;}
        c.door[way_] = std::min(1.1,c.door[way_]+1.4*dt);
        if(c.door[way_]<1.0) return NONE;
        stage = STEP; t0_ = t; t1_ = t+3.0;
        return OPENS;
    }
    if(stage==WINDOW)
    {
        if(t<t1_ || fast) return NONE;
        c.window[way_-4] = 1.0;
        stage = CLIMB; t0_ = t; t1_ = t+5.0;
        return THROUGH;
    }

    if(stage==STEP) c.door[way_] = 1.1;
    // the seat is empty as soon as the weight is on the sill
    if(t>t0_+0.6*(t1_-t0_)) c.seat[seat] = 0.0;
    if(t<t1_) return NONE;
    stage = OUTSIDE; tout = t; busy[way_] = false;
    return OUT;
}

void human_exit::pose(human_body &b, const car_body &c, const human_map &m, double t) const
{
    typedef human_body B;
    const double side = way_%2==0 ? -1.0 : 1.0;

    struct key {vec x; double yaw, pitch; double waist, neck, hip, knee, ankle, sho, elb, abd;};
    // on the seat: leant back, the thighs level, the hands ahead; the head stays under the roof
    key k0;
    k0.x = c.sit(seat);
    const double back = 0.35;
    const double xh = k0.x(0)-0.62*std::sin(back)*b.H/1.75;
    k0.x(2) = std::min(k0.x(2),c.top(xh)-0.07-0.46*b.H);
    k0.x(2) = std::max(k0.x(2),c.gc+0.16);
    k0.yaw = 0.0; k0.pitch = -back; k0.waist = 0.10; k0.neck = 0.20; k0.hip = 1.35; k0.knee = seat<2 ? 1.05 : 1.40; k0.ankle = 0.05;
    k0.sho = seat==1 ? 0.95 : 0.55; k0.elb = seat==1 ? 0.55 : 0.95; k0.abd = 0.12;

    const double s = stage==STEP || stage==CLIMB ? std::max(0.0,std::min(1.0,(t-t0_)/(t1_-t0_))) : 0.0;
    std::vector<key> K = {k0};
    std::vector<double> at = {0.0};
    const double hw = 0.5*c.B;
    if(stage==STEP)
    {
        // turned to the door, the feet on the sill; bent over it; upright beside the car
        const double xd = (way_<2 ? 0.55*c.door1+0.45*c.door0 : 0.5*(c.door1+c.door2));
        key a = k0; a.x = vec(0.5*(k0.x(0)+xd),side*(hw-0.30),k0.x(2)); a.yaw = side*0.5*pi; a.pitch = 0.10; a.waist = 0.35; a.hip = 1.45; a.knee = 1.30; a.sho = 0.6; a.elb = 0.6;
        key d = a; d.x = vec(xd,side*(hw+0.12),std::max(k0.x(2)+0.12,0.36*b.H)); d.pitch = 0.45; d.waist = 0.45; d.neck = -0.2; d.hip = 1.25; d.knee = 1.20; d.sho = 0.5; d.elb = 0.5; d.abd = 0.35;
        K.push_back(a); K.push_back(d); at.push_back(0.38); at.push_back(0.70);
    }
    else if(stage==CLIMB)
    {
        // the head and the arms out of the window, over the edge on the belly
        const double xd = (way_<6 ? 0.55*c.door1+0.45*c.door0 : 0.5*(c.door1+c.door2));
        key a = k0; a.x = vec(0.5*(k0.x(0)+xd),side*(hw-0.42),std::max(k0.x(2)+0.10,c.waist-0.35)); a.yaw = side*0.5*pi; a.pitch = 0.45; a.waist = 0.45; a.neck = -0.3; a.hip = 1.2; a.knee = 1.5; a.sho = 1.6; a.elb = 0.6;
        key d = a; d.x = vec(xd,side*(hw-0.05),c.waist+0.17); d.pitch = 1.35; d.waist = 0.25; d.neck = -0.45; d.hip = 0.35; d.knee = 0.5; d.sho = 2.3; d.elb = 0.4; d.abd = 0.25;
        K.push_back(a); K.push_back(d); at.push_back(0.40); at.push_back(0.72);
    }

    // the last one: beside the car, in the world
    size_t i = 0;
    while(i+1<K.size() && s>at[i+1]) ++i;
    auto world = [&](const key &k, vec &x, Eigen::Quaterniond &q)
    {
        x = c.world(k.x);
        q = c.quat*Eigen::Quaterniond(Eigen::AngleAxisd(k.yaw,vec::UnitZ())*Eigen::AngleAxisd(k.pitch,vec::UnitY()));
    };
    key e = K[i], f; double u = 0.0;
    vec x0, x1; Eigen::Quaterniond q0, q1;
    world(e,x0,q0);
    f = e; x1 = x0; q1 = q0;
    if(i+1<K.size()) {f = K[i+1]; world(f,x1,q1); u = smooth((s-at[i])/(at[i+1]-at[i]));}
    else if(stage==STEP || stage==CLIMB)
    {
        // as human_body::place leaves it
        const vec p = beside(c,way_%4);
        const double hd = c.heading()+side*0.5*pi;
        f.waist = f.neck = 0.0; f.hip = 0.12; f.knee = 0.24; f.ankle = 0.12; f.sho = 0.0; f.elb = 0.2; f.abd = 0.1;
        x1 = vec(p(0),p(1),m.ground(p(0),p(1))+stand+std::max(0.0,m.depth(m.at(p(0),p(1)))-0.86*b.H));
        q1 = Eigen::Quaterniond(Eigen::AngleAxisd(hd,vec::UnitZ()));
        u = smooth((s-at[i])/(1.0-at[i]));
    }
    auto mix = [&](double a, double d) {return a+u*(d-a);};
    b.q.setZero(); b.qd.setZero();
    b.q(B::WAIST_P) = mix(e.waist,f.waist); b.q(B::NECK_P) = mix(e.neck,f.neck);
    for(int l : {0,B::HIP_L_P-B::HIP_R_P})
    {
        b.q(B::HIP_R_P+l) = mix(e.hip,f.hip); b.q(B::KNEE_R+l) = mix(e.knee,f.knee); b.q(B::ANK_R_P+l) = mix(e.ankle,f.ankle);
        b.q(B::HIP_R_R+l) = 0.05; b.q(B::ANK_R_R+l) = -0.05;
    }
    b.q(B::SHO_R_P) = b.q(B::SHO_L_P) = mix(e.sho,f.sho); b.q(B::ELB_R) = b.q(B::ELB_L) = mix(e.elb,f.elb);
    b.q(B::SHO_R_R) = b.q(B::SHO_L_R) = mix(e.abd,f.abd);
    b.pos = x0+u*(x1-x0);
    b.quat = q0.slerp(u,q1);
    b.vel = c.vel(b.pos); b.om = c.om;
    b.kinematics();
    for(human_body::element &E : b.elem) {E.chi = 0.0; E.I.setZero(); E.slope = 0.0;}
}

void human_exit::pack(std::vector<double> &v) const
{
    for(double x : {double(stage),double(way_),t0_,t1_,tlost_,ttry_,double(told_),tout}) v.push_back(x);
}

void human_exit::unpack(const double *&v)
{
    stage = int(std::lround(*v++)); way_ = int(std::lround(*v++)); t0_ = *v++; t1_ = *v++; tlost_ = *v++; ttry_ = *v++; told_ = *v++>0.5; tout = *v++;
}
