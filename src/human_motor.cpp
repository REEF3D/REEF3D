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

#include"human_motor.h"
#include<cmath>
#include<algorithm>

namespace
{
    const double pi = 3.14159265358979323846;
    const double deg = pi/180.0;
    typedef human_body HB;

    inline double clamp(double x, double a, double b) {return std::max(a,std::min(b,x));}
    inline double wrap(double a) {while(a>pi) a -= 2.0*pi; while(a<-pi) a += 2.0*pi; return a;}
    inline double smooth(double s) {s = clamp(s,0.0,1.0); return s*s*s*(10.0 + s*(-15.0 + 6.0*s));}
}

void human_motor::setup(human_body *body, const std::function<double(double,double)> &ground)
{
    b = body;
    zg = ground;
    // nobody walks like the other: the swing of the arms, the bend of the elbow, how far the toes point outwards
    const double k = 91.7*b->H+13.3*b->M;
    own_[0] = 1.0+0.25*std::sin(k); own_[1] = 0.07*std::sin(2.3*k+1.0); own_[2] = 0.05*std::sin(3.7*k+2.0);
}

void human_motor::place(double heading)
{
    head_ = hwant = heading;
    vcmd_.setZero();
    mode_ = STAND; t_ = tmode_ = 0.0;
    stance_ = 0; step_ = false; trise_ = -10.0;
    qtl_ = b->q;
    Ff_.setZero();
    Fwf.setZero(); Fpf_.setZero(); Mpf_.setZero(); Nf = b->M*b->g; margin = 0.1; lean = 0.0;
    zref_ = b->com(2);
    xi = b->com.head<2>();
}

void human_motor::set_mode(int m)
{
    if(m==mode_) return;
    // (a fall counts once until the person stands again)
    if(m==STAND) stage_ = 0;
    if(m==FALL || (m==GETUP && mode_==FLOAT)) {if(stage_==0) ++falls_; stage_ = 1;}
    mode_ = m; tmode_ = t_;
    tstage_ = t_; sph_ = 0.0;
    step_ = false;
}

// how hard the ground is to walk on for its slope: across the way more than along it, straight uphill least
double human_motor::steepness(const vec &n) const
{
    const vec2 f(std::cos(head_),std::sin(head_)), g = -n.head<2>()/n(2);
    const double a = g.dot(f), c = g(1)*f(0)-g(0)*f(1);
    return std::hypot(a>0.0 ? Nsu*a : a,Nsc*c);
}

// ---------------------------------------------------------------------------------------------------------------
// what the person feels, through the time of the senses
// ---------------------------------------------------------------------------------------------------------------
void human_motor::senses(double h)
{
    const double c = h/(G.tsense+h);
    const vec &C = b->com;
    const double z = std::max(0.3,C(2)-0.5*(b->sole(0)(2)+b->sole(1)(2)));
    // the push of the water as the shift of the balance, times the weight
    const vec P(b->Mw(1)+b->Fw(0)*z,-b->Mw(0)+b->Fw(1)*z,b->Fw(2));
    Fwf += c*(P-Fwf);
    Nf += c*(b->M*b->g - b->Fb(2) - Nf);
    // and that of a car, a wall, somebody who pushes: a steady one is leant against, as the water is
    vec Fp = b->Fext, Mp = (b->point(HB::THORAX,b->xext)-C).cross(b->Fext);
    for(const HB::contact &k : b->cp) if(k.on && !k.sole) {Fp += k.F; Mp += (k.xw-C).cross(k.F);}
    shove_ = Fp.head<2>().norm();
    Fpf_ += h/(Tpush+h)*(vec(Mp(1)+Fp(0)*z,-Mp(0)+Fp(1)*z,0.0)-Fpf_);
    Mpf_ += h/(Tpush+h)*(vec(Mp(0),Mp(1),0.0)-Mpf_);

    // the torques of the water on the joints
    for(int k=0; k<HB::NJ; ++k)
    {
        double t = 0.0;
        const vec &a = b->jnt[k].aw, &x = b->seg[b->jnt[k].seg].x;
        for(const HB::element &E : b->elem)
        if(E.chi>0.0 && b->ancestor(k,E.seg))
        t -= a.dot((E.xw-x).cross(E.F));
        Ff_(k) += c*(t-Ff_(k));
    }
}

// ---------------------------------------------------------------------------------------------------------------
// the joints carry what they hold: weight and buoyancy, the water (as felt), the force of the ground on the soles
// ---------------------------------------------------------------------------------------------------------------
void human_motor::feedforward(double h, const vec *F, const vec *p, const double *Tz, const bool *st)
{
    vec fs[HB::NSEG], ms[HB::NSEG];                 // force, moment about the origin of the pelvis, of each segment
    const vec O = b->pos;
    for(int s=0; s<HB::NSEG; ++s)
    {
        fs[s] = vec(0.0,0.0,-b->g*b->seg[s].m);
        ms[s] = (b->seg[s].xc-O).cross(fs[s]);
    }
    // a runner: the body falls and is thrown up, and the free legs swing fast; what that takes of the joints
    if(mode_==RUN)
    {
        vec ar[HB::NSEG], al[HB::NSEG], a0 = F[0]+F[1];
        for(int s=0; s<HB::NSEG; ++s) {ar[s].setZero(); al[s].setZero();}
        for(int side=0; side<2; ++side)
        if(!st[side])
        for(int n=0; n<3; ++n)
        {
            const int s = (side==0 ? HB::THIGH_R : HB::THIGH_L)+n, P = b->seg[s].parent;
            const HB::segment &S = b->seg[s], &Q = b->seg[P];
            const vec r = S.x-Q.x;
            vec w = n==0 ? vec(vec::Zero()) : vec(Q.w-b->seg[HB::PELVIS].w), e = al[P], x = n==0 ? vec(vec::Zero()) : ar[P];
            x += al[P].cross(r) + w.cross(w.cross(r));
            for(int k : S.dof)
            {
                const vec dw = b->jnt[k].aw*b->qd(k);
                e += w.cross(dw) + b->jnt[k].aw*qa_[side][k-(side==0 ? HB::HIP_R_P : HB::HIP_L_P)];
                w += dw;
            }
            al[s] = e; ar[s] = x;
        }
        vec fr[HB::NSEG];
        for(int s=0; s<HB::NSEG; ++s)
        {
            const HB::segment &S = b->seg[s];
            const vec rc = S.xc-S.x, w = S.w-b->seg[HB::PELVIS].w;
            const bool leg = al[s].squaredNorm()+ar[s].squaredNorm()>0.0;
            fr[s] = leg ? vec(-S.m*(ar[s]+al[s].cross(rc)+w.cross(w.cross(rc)))) : vec(vec::Zero());
            a0 += fr[s];
        }
        for(int s=0; s<HB::NSEG; ++s)
        {
            const HB::segment &S = b->seg[s];
            const mat Iw = S.R*S.I*S.R.transpose();
            const vec w = S.w-b->seg[HB::PELVIS].w;
            fs[s] = fr[s] - S.m/b->M*a0;
            ms[s] = (S.xc-O).cross(fs[s]);
            if(fr[s].squaredNorm()>0.0) ms[s] -= Iw*al[s] + w.cross(Iw*w);
        }
    }
    for(const HB::element &E : b->elem)
    if(E.chi>0.0)
    {
        const vec f(0.0,0.0,b->rho*b->g*E.V*E.chi);
        fs[E.seg] += f;
        ms[E.seg] += (E.xw-O).cross(f);
    }
    for(int side=0; side<2; ++side)
    if(st[side])
    {
        const int s = side==0 ? HB::FOOT_R : HB::FOOT_L;
        fs[s] += F[side];
        ms[s] += (p[side]-O).cross(F[side]) + vec(0.0,0.0,Tz[side]);
    }
    for(int s=HB::NSEG-1; s>0; --s)
    {
        const int q = b->seg[s].parent;
        fs[q] += fs[s]; ms[q] += ms[s];
    }
    for(int k=0; k<HB::NJ; ++k)
    {
        const int s = b->jnt[k].seg;
        const vec &a = b->jnt[k].aw;
        b->tff(k) = -a.dot(ms[s] - (b->seg[s].x-O).cross(fs[s])) + Ff_(k);
    }
}

void human_motor::pose(int k, double q, double kp, double h, double rate)
{
    // the target moves at most with the rate
    q = clamp(q,b->jnt[k].lo,b->jnt[k].hi);
    const double d = clamp(q-qtl_(k),-rate*h,rate*h);
    const double qn = qtl_(k)+d;
    b->qt(k) = qn;
    b->qdt(k) = d/h;
    qtl_(k) = qn;
    b->kp(k) = kp;
    b->kd(k) = 0.1*kp;
}

void human_motor::leg(int side, double hp, double hr, double hy, double kn, double ap, double ar, double kp, double h, double rate)
{
    const int l = side==0 ? 0 : HB::HIP_L_P-HB::HIP_R_P;
    pose(HB::HIP_R_P+l,hp,kp,h,rate);
    pose(HB::HIP_R_R+l,hr,kp,h,rate);
    pose(HB::HIP_R_Y+l,hy,0.4*kp,h,rate);
    pose(HB::KNEE_R+l,kn,kp,h,rate);
    pose(HB::ANK_R_P+l,ap,0.4*kp,h,rate);
    pose(HB::ANK_R_R+l,ar,0.3*kp,h,rate);
}

void human_motor::arm(int side, double sp, double sr, double sy, double el, double kp, double h, double rate)
{
    const int l = side==0 ? 0 : HB::SHO_L_P-HB::SHO_R_P;
    pose(HB::SHO_R_P+l,sp,kp,h,rate);
    pose(HB::SHO_R_R+l,sr,kp,h,rate);
    pose(HB::SHO_R_Y+l,sy,0.5*kp,h,rate);
    pose(HB::ELB_R+l,el,0.7*kp,h,rate);
}

// ---------------------------------------------------------------------------------------------------------------
// the joint angles of a leg for a place and an orientation of the sole
// ---------------------------------------------------------------------------------------------------------------
bool human_motor::legik(int side, const vec &sole, const mat &Rf, double *q, const double *head) const
{
    const double sg = side==0 ? 1.0 : -1.0;
    const mat &Rp = b->seg[HB::PELVIS].R;
    const vec hip = b->point(HB::PELVIS,vec(0.0,-sg*b->hip_y,0.0));
    const vec ank = sole - Rf*b->solec;
    vec r = Rp.transpose()*(ank-hip);
    const double L1 = b->thigh_l, L2 = b->shank_l;
    double D = r.norm();
    bool ok = true;
    const double Dm = 0.998*(L1+L2);
    if(D>Dm) {r *= Dm/D; D = Dm; ok = false;}
    if(D<0.35*(L1+L2)) {r *= 0.35*(L1+L2)/std::max(D,1.0e-6); D = 0.35*(L1+L2);}

    const double kn = pi - std::acos(clamp((L1*L1+L2*L2-D*D)/(2.0*L1*L2),-1.0,1.0));

    // the rotation of the leg about its long axis: the foot against the pelvis
    const mat Rr = Rp.transpose()*Rf;
    // (a runner's foot points down and farther as it comes through: its direction is that of the way)
    const vec hd = head!=nullptr ? vec(Rp.transpose()*vec(std::cos(*head),std::sin(*head),0.0)) : vec(Rr.col(0));
    const double yaw = clamp(std::atan2(hd(1),hd(0)),-40.0*deg,40.0*deg);

    const double vx0 = -L2*std::sin(kn), vz = -L1-L2*std::cos(kn);
    const double vx = vx0*std::cos(yaw), vy = vx0*std::sin(yaw);
    // r_y = vy cos(al) - vz sin(al)
    const double A = std::sqrt(vy*vy+vz*vz);
    const double al = std::asin(clamp(r(1)/A,-1.0,1.0)) - std::atan2(vy,-vz);
    const double z1 = vy*std::sin(al)+vz*std::cos(al);
    // R_y(th) (vx, ., z1) = (r_x, ., r_z)
    const double th = std::atan2(r(0),r(2)) - std::atan2(vx,z1);

    q[0] = -wrap(th);
    q[1] = -sg*al;
    q[2] = -sg*yaw;
    q[3] = kn;

    const mat Rs = Rp*(Eigen::AngleAxisd(-q[0],vec::UnitY())*Eigen::AngleAxisd(al,vec::UnitX())*Eigen::AngleAxisd(yaw,vec::UnitZ())
                       *Eigen::AngleAxisd(kn,vec::UnitY())).toRotationMatrix();
    const mat Ra = Rs.transpose()*Rf;
    q[4] = -std::atan2(-Ra(2,0),Ra(0,0));
    q[5] = -sg*std::atan2(-Ra(1,2),Ra(1,1));
    return ok;
}

double human_motor::along(const vec2 &c, const vec2 &f, double l) const
{
    // (a kerb or a wall ahead or behind is no slope)
    const double z0 = zg(c(0),c(1)), da = zg(c(0)+l*f(0),c(1)+l*f(1))-z0, db = z0-zg(c(0)-l*f(0),c(1)-l*f(1)), dm = 0.42*l;
    const bool a = std::fabs(da)<dm, e = std::fabs(db)<dm;
    return (a && e ? 0.5*(da+db) : a ? da : e ? db : 0.0)/l;
}

// slower towards a kerb, a step or a stair, and until both feet are past it: the speed on the way f
double human_motor::kerb(const vec2 &c, const vec2 &f) const
{
    const double a = 0.15;
    double z[13], v = 1.0e3;
    for(int n=0; n<13; ++n) z[n] = zg(c(0)+(n-4)*a*f(0),c(1)+(n-4)*a*f(1));
    for(int n=2; n<11; ++n)
    {
        // (a step, not a slope)
        const double d = std::fabs(z[n+1]-z[n-1]), e = std::max(std::fabs(z[n-1]-z[n-2]),std::fabs(z[n+2]-z[n+1]));
        if(d>0.05 && d>4.0*e) v = std::min(v,Eg.v+0.9*std::max(0.0,std::fabs((n-4)*a)-0.4));
    }
    return v;
}

// a place for a foot: not half over an edge (a kerb, a stair), but in front of it or behind it, whichever is closer
human_motor::vec2 human_motor::foothold(const vec2 &p, const vec2 &f, double &side) const
{
    const double L = b->sole_l+Eg.sole, ds = 0.25*L;
    double z0 = zg(p(0)-L*f(0),p(1)-L*f(1)), a = 0.0, m = 0.0;
    for(int n=-3; n<=4; ++n)
    {
        const double z = zg(p(0)+n*ds*f(0),p(1)+n*ds*f(1));
        if(std::fabs(z-z0)>std::fabs(m)) {m = z-z0; a = (n-0.5)*ds;}
        z0 = z;
    }
    // (over a quarter of the sole: steeper than people walk)
    if(std::fabs(m)<0.7*ds || std::fabs(m)<0.02 || m>0.0) return p;
    // (down: with the heel well past it; and it keeps to that for the step)
    if(side==0.0) side = a>Eg.part*L ? -1.0 : 1.0;
    return p+(side<0.0 ? a-L : a+L+Eg.over)*f;
}

human_motor::mat human_motor::ground(double x, double y) const
{
    // the slope over a foot's length; a kerb is no slope
    const double e = 0.12;
    double g[2];
    for(int n=0; n<2; ++n)
    {
        const double z1 = zg(x+(n==0 ? e : 0.0),y+(n==1 ? e : 0.0)), z0 = zg(x-(n==0 ? e : 0.0),y-(n==1 ? e : 0.0));
        g[n] = (z1-z0)/(2.0*e);
        if(std::fabs(g[n])>0.45) g[n] = 0.0;
    }
    return Eigen::Quaterniond::FromTwoVectors(vec::UnitZ(),vec(-g[0],-g[1],1.0).normalized()).toRotationMatrix();
}

void human_motor::swing(double h, int side, const vec *x, const double *pitch, double yaw, const mat &Rg)
{
    // the joint angles 10 ms ago, now and in 10 ms, the pelvis moving on as it does: their rates and accelerations
    const double dl = 0.010;
    double q[3][6];
    for(int n=0; n<3; ++n)
    {
        const mat Rf = Rg*(Eigen::AngleAxisd(yaw,vec::UnitZ())*Eigen::AngleAxisd(pitch[n],vec::UnitY())).toRotationMatrix();
        legik(side,x[n] - (n-1)*dl*b->vel,Rf,q[n],mode_==RUN ? &yaw : nullptr);
    }
    const int l = side==0 ? HB::HIP_R_P : HB::HIP_L_P;
    const double s = b->M/75.0*b->H/1.75;
    // (a foot that has to get to a new place fast: with all the strength there is)
    const double hurry = mode_==WALK ? smooth((lag_-Lh0)/Lh1) : 0.0, ks = G.ks*(1.0+Lks*hurry);
    // (and at the side and about its axis stiffer where it walks as measured; on a slope, where the ground comes earlier or later, softer)
    const double even = mode_==WALK ? nat_*(1.0-Nks*(1.0-even_)) : 0.0, kr = 1.0+even*(Nkr-1.0), ky = 1.0+even*(Nky-1.0);
    const double k[6] = {ks*s,kr*ks*s,0.21*ky*ks*s,0.71*ks*s,0.23*ks*s,0.09*ks*s};
    double qa[6];
    for(int n=0; n<6; ++n)
    {
        const HB::joint &j = b->jnt[l+n];
        b->qt(l+n) = clamp(q[1][n],j.lo,j.hi);
        b->qdt(l+n) = clamp((q[2][n]-q[0][n])/(2.0*dl),-0.8*j.wmax,0.8*j.wmax);
        b->kp(l+n) = k[n]; b->kd(l+n) = (mode_==RUN ? R.kq : 0.1)*k[n];
        qtl_(l+n) = b->qt(l+n);
        const double am = mode_==RUN ? R.qa : 120.0+hurry*Lqa;
        qa[n] = clamp((q[2][n]-2.0*q[1][n]+q[0][n])/(dl*dl),-am,am);
    }

    // the inertia of the leg (and of the water that moves with it)
    for(int n=0; n<6; ++n)
    {
        double t = 0.0;
        for(int j=0; j<6; ++j) t += b->inertia(l+n,l+j)*qa[j];
        tacc_[n] = G.acc*t;
        qa_[side][n] = G.acc*qa[n];
    }
}

// ---------------------------------------------------------------------------------------------------------------
// trunk, head and arms
// ---------------------------------------------------------------------------------------------------------------
void human_motor::upper(double h)
{
    const double s = b->M/75.0;
    const bool go = mode_==WALK && step_;
    // where the right leg is in its cycle (0: it lands), the speed over the root of g times the leg against that of a usual walk
    const double pr = 0.5*clamp(ts_/std::max(0.1,T_),0.0,1.0) + (stance_==0 ? 0.0 : 0.5);
    const double am = go ? std::pow(clamp(std::max(vavg_,0.0)/std::sqrt(b->g*b->leg)/0.43,0.1,1.4),1.5) : 0.0;
    // (trunk and arms swing as much as the body is fast: little in the first step and the last one)
    const double aw = go ? aw_ : 0.0;

    // the trunk over the pelvis, the head over the trunk: turned and inclined against the way, not against the pelvis, so that the turning
    // of the hips does not go up to the shoulders and the eyes stay level; the angles measured on people who walk
    auto follow = [&](int j, const mat &below, const mat &R, double kp, double kr, double ky, double rate)
    {
        const mat E = below.transpose()*R;
        pose(j,std::atan2(E(0,2),E(2,2)),kp*s,h,rate);
        pose(j+1,std::asin(clamp(E(1,2),-1.0,1.0)),kr*s,h,rate);
        pose(j+2,std::atan2(E(1,0),E(1,1)),ky*s,h,rate);
    };
    auto turned = [&](double yaw, double fwd, double left)
    {
        return mat((Eigen::AngleAxisd(yaw,vec::UnitZ())*Eigen::AngleAxisd(fwd,vec::UnitY())*Eigen::AngleAxisd(-left,vec::UnitX())).toRotationMatrix());
    };
    const mat &Rp = b->seg[HB::PELVIS].R, &Rt = b->seg[HB::THORAX].R;
    const double dg = pi/180.0, c1 = std::cos(2.0*pi*pr), s1 = std::sin(2.0*pi*pr);
    const double hp = std::atan2(Rp(1,0),Rp(0,0)), hd = hp+clamp(wrap(head_-hp),-0.5,0.5);
    // (from where the water reaches the hands on: they are held above it, the elbows bent)
    const double wet = smooth((waterdepth()/b->H-Uw0)/Uw1);
    // (and out at the sides where it pushes or carries, or is deep: a wider body is turned and tilted less)
    const double wide = std::max(smooth((waterdepth()/b->H-Ua0)/Ua1),smooth(waterdepth()/(0.08*b->H))*smooth((cf_-careful-Ua2)/0.3));
    if(mode_==WALK)
    {
        const double a = std::min(1.2,am);
        // (and a little with the pelvis when the body turns off its way: the trunk takes up what the foot cannot hold)
        const double ul = Uyl+(Uyw-Uyl)*std::max(std::max(wet,Uyo*std::min(1.0,offn_)),Uyc*smooth((cf_-careful-0.1)/0.3));
        const double kn = smooth(calm_/Nkn)*even_;      // (the hold of the undisturbed walk, or that after a push and in water)
        const double st = clamp((Uwy+kn*(Uwn-Uwy))*(hp-hd-yw_)+(1.0-kn)*Uwd*b->seg[HB::PELVIS].w(2),-ul,ul);
        // (inclined with the pelvis)
        const mat Rh = turned(hd,0.0,0.0), Rl = Rh.transpose()*Rp;
        const double pp = std::atan2(Rl(0,2),Rl(2,2));
        const mat Rw = turned(hp+clamp(hd-hp+(go ? Uy*aw*gu.chest(pr) : 0.0)+st,-0.7,0.7),lv(pp+Ol*dg,Ul*dg)+0.8*a*(c1*c1-s1*s1)*dg+Ug*gk_,Uli*aw*gu.lean(pr));
        // (in the measured walk the hips turn and tilt against the shoulders, from the waist: the planned angle between the two, whichever way the
        // pelvis is now; only the trunk as a whole is held by the ground, see balance())
        const double rel = go ? even_*nat_*(1.0-std::min(1.0,offn_)) : 0.0;
        const mat Ep = turned(gt.yaw(pr)*hip_y_*Nyw,pp,hip_l_*Nli*gt.list(pr)).transpose()*turned(Uy*aw*gu.chest(pr),std::atan2(Rw(0,2)*std::cos(hd)+Rw(1,2)*std::sin(hd),Rw(2,2)),Uli*aw*gu.lean(pr));
        {
            const mat E = Rp.transpose()*Rw;
            auto mix = [&](double x, double y) {return x+rel*(y-x);};
            pose(HB::WAIST_P,std::atan2(E(0,2),E(2,2)),1000.0*s,h,6.0);
            pose(HB::WAIST_R,mix(std::asin(clamp(E(1,2),-1.0,1.0)),std::asin(clamp(Ep(1,2),-1.0,1.0))),1000.0*s,h,6.0);
            pose(HB::WAIST_Y,mix(std::atan2(E(1,0),E(1,1)),std::atan2(Ep(1,0),Ep(1,1))),(Nwk+rel*(Nwr-Nwk))*s,h,6.0);
        }
        follow(HB::NECK_P,Rt,turned(hd,0.03,0.0),80.0,80.0,40.0,6.0);
    }
    else if(mode_==RUN)
    {
        // a runner: the shoulders against the hips, the eyes level (as measured, see run())
        const double c2 = std::cos(2.0*pi*phr_), s2 = std::sin(2.0*pi*phr_), a = R.ya*clamp(vcmd_.norm()/(3.4*std::sqrt(b->leg/0.9275)),0.5,1.2);
        const mat Rh = turned(hd,0.0,0.0), Rl = Rh.transpose()*Rp;
        const double pp = std::atan2(Rl(0,2),Rl(2,2)), pl = std::asin(clamp(Rl(1,2),-1.0,1.0));
        // (the waist holds the hips against the shoulders, too: turned off their way they are brought back by the inertia of the trunk)
        const double dp = R.yp*clamp(wrap(hp-head_-a*dg*(-4.5*c2-1.4*s2)),-1.0,1.0);
        const mat Rb = Eigen::AngleAxisd(-dp,vec::UnitZ())*Rp;
        follow(HB::WAIST_P,Rb,turned(hp-dp+clamp(hd-hp+dp+a*dg*(-10.4*c2+4.0*s2),-0.7,0.7),0.5*pp+0.5*lean,0.5*pl),1000.0,1000.0,R.yk,10.0);
        follow(HB::NECK_P,Rt,turned(hd,0.03,0.0),80.0,80.0,40.0,10.0);
        for(int side=0; side<2; ++side)
        {
            const double p = 2.0*pi*(phr_+(side==0 ? 0.0 : 0.5)), cp = std::cos(p), sp = std::sin(p), aa = R.ar*a;
            const double fl = dg*(-26.0+aa*(-11.2*cp+15.4*sp)) + std::atan2(Rt(0,2)*std::cos(hd)+Rt(1,2)*std::sin(hd),Rt(2,2));
            arm(side,fl,0.18-0.08*aa*cp,-0.26-0.12*aa*sp,dg*(106.0+aa*(1.8*cp+12.0*sp)),60.0*s,h,12.0);
        }
        return;
    }
    else
    {
        pose(HB::WAIST_P,0.03,1000.0*s,h,3.0);
        pose(HB::WAIST_R,0.0,1000.0*s,h,3.0);
        pose(HB::WAIST_Y,0.0,400.0*s,h,6.0);
        pose(HB::NECK_P,0.0,80.0*s,h,3.0);
        pose(HB::NECK_R,0.0,80.0*s,h,3.0);
        pose(HB::NECK_Y,0.0,40.0*s,h,3.0);
    }

    // the arms swing against the legs; in deep water they are out at the sides, at the surface
    double depth = 0.0;
    for(const HB::element &E : b->elem)
    if(E.seg==HB::PELVIS && E.w.wet) depth = std::max(depth,E.w.zs-b->pos(2));
    const double up = clamp(depth/(0.12*b->H),0.0,1.0);
    // arms out when the balance goes (in a step: when it is off its course)
    const double little = clamp((0.03-margin)/0.10,0.0,1.0), need = (step_ ? off_ : little)*(1.0-wet);
    const vec2 dm = xi-0.5*(b->sole(0)+b->sole(1)).head<2>();
    const double lt = clamp((dm(1)*std::cos(head_)-dm(0)*std::sin(head_))/(0.10*b->H),-1.0,1.0);
    for(int side=0; side<2; ++side)
    {
        // the swing as measured on people who walk, against the leg of the same side; in water, where the hands are held up, less of it
        const double pa = pr+(side==0 ? 0.0 : 0.5), sa = Uar*own_[0]*aw, df = go ? clamp((side==0 ? 1.0 : -1.0)*(b->q(HB::HIP_L_P)-b->q(HB::HIP_R_P)),-1.0,1.0) : 0.0;
        const double as = -0.09+(go ? sa*(gu.shoulder(pa)+0.09) : 0.0), ar = 0.085+sa*(gu.away(pa)-0.066), at = -0.10+0.5*sa*(gu.twist(pa)-0.16), ae = 0.50+own_[1]+sa*(gu.elbow(pa)-0.53);
        // (the arm on the side where it goes to lower and ahead, the other one up)
        const double own = clamp(side==0 ? -lt : lt,-1.0,1.0), dry = (1.0-up)*(1.0-need);
        const double sp = dry*((1.0-wet)*as+wet*(0.10+Uaw*df))+0.35*up+need*(1.0-up)*(0.45-0.15*own);
        const double sr = 0.09*(1.0-dry)+dry*((1.0-wet)*ar+wet*(0.09+0.05*df)+Uwa*wide)+0.9*up+(1.0-up)*need*(0.45-0.40*own);
        const double el = dry*((1.0-wet)*ae+wet*(0.34+0.12*am+Uel*df))+0.80*up+0.75*need*(1.0-up);
        arm(side,sp,sr,(dry*(1.0-wet)*(at+0.20)-0.20)*(1.0-up),el,60.0*s,h,6.0);
    }
}

void human_motor::start_step(int side)
{
    // the measured walk needs a body that moves
    natv_ = smooth((std::min(vcmd_.norm(),b->vcom.head<2>().dot(vec2(std::cos(head_),std::sin(head_))))/std::sqrt(b->leg/0.9275)-Nv0)/Nv1);
    step_ = true;
    stance_ = 1-side;
    ts_ = 0.0;
    from_ = b->sole(side);
    to_ = from_;
    ++nstep_;
}

// ---------------------------------------------------------------------------------------------------------------
// standing and walking
// ---------------------------------------------------------------------------------------------------------------
void human_motor::balance(double h)
{
    const vec C = b->com;
    const vec2 c = C.head<2>(), v = b->vcom.head<2>();
    const double N = std::max(0.12*b->M*b->g,Nf);
    const double m = b->M*(1.0+0.9*b->subm);
    const vec s0 = b->sole(0), s1 = b->sole(1);
    const vec sf = stance_==0 ? s0 : s1;
    const double zs = step_ ? sf(2) : 0.5*(s0(2)+s1(2));
    // on a slope the body goes along the ground: its height over the plane through the foot that carries, and its way upwards
    const vec2 fh(std::cos(head_),std::sin(head_));
    const double lk = 0.35*b->leg;
    const double gk = mode_==WALK ? Ngk*along(c,fh,lk) : 0.0;
    gk_ = gk;
    const double z = std::max(0.4*b->leg,C(2)-zs-(step_ ? gk*(c-sf.head<2>()).dot(fh) : 0.0));
    const double w = std::sqrt(N/(m*z));

    const vec2 e(Fwf(0)/N,Fwf(1)/N), ep(Fpf_(0)/N,Fpf_(1)/N);
    xi = c + v/w + e + ep;
    lean = e.norm();

    // the heading follows the wanted one
    // (not farther ahead of the pelvis than the legs can turn in a step)
    const double tup = t_-trise_;                   // just up again: the balance first, then the turn, then the way
    const double lead = wrap(head_-std::atan2(b->seg[HB::PELVIS].R(1,0),b->seg[HB::PELVIS].R(0,0)));
    // a fast walker turns in a wider arc
    // (undisturbed, on level ground, in no more than shallow water)
    const vec gc = ground(c(0),c(1)).col(2);
    const double ql = (1.0-smooth((waterdepth()/b->H-Nw0)/Nw1))*(1.0-smooth((steepness(gc)-Ng0)/Ng1));
    level_ += h/((ql<level_ ? 0.05 : 1.0)+h)*(ql-level_);
    const double calm = clamp(1.0-(cf_-careful)/Ncf,0.0,1.0)*(1.0-std::min(1.0,offn_))*level_;
    calm_ = calm;
    // (uphill, downhill and on a wet ground the hips tilt and turn less, and the steadier set of gains holds the body: the gains that follow the
    // measured walk closest are made for dry and level ground, and let people fall elsewhere)
    even_ += h/(0.15+h)*((1.0-smooth((steepness(gc)-Ne0)/Ne1))*(1.0-smooth((waterdepth()-0.003)/0.009))-even_);
    hip_l_ = Nel+(1.0-Nel)*even_; hip_y_ = Ney+(1.0-Ney)*even_;
    const double quick = clamp(1.0-(cf_-careful)/Ncf,0.0,1.0)*level_;
    // (by the speed it still has, not only the one it wants; and the heading does not run away from the way the body really goes)
    const double sp = v.norm(), rt = std::min(G.rate+quick*(Nro-G.rate),(G.alat+quick*(Nal-G.alat))/std::max(0.1,std::max(vcmd_.norm(),sp)))*h;
    double dh = tup<1.8 ? 0.0 : clamp(wrap(hwant-head_),-rt,rt);
    if(sp>0.2)
    {
        const double from = wrap(head_-std::atan2(v(1),v(0)))*(dh>0.0 ? 1.0 : -1.0);
        dh *= 1.0-smooth((sp-0.25)/0.25)*(1.0-clamp((Tlv-from)/(0.5*Tlv),0.0,1.0))*(from<2.0 ? 1.0 : 0.0);
    }
    if(dh*lead<=0.0 || std::fabs(lead)<G.lead+calm*(Nle-G.lead))
    {
        head_ += dh;
        // (the way turns with the body)
        vcmd_ = Eigen::Rotation2Dd(calm*dh)*vcmd_;
    }
    // (turned away by the water: back from where the body faces now, not farther than the legs turn)
    // (after a push at once: the next step is that of the body as it stands now)
    const double lm = 1.2-(1.2-Lpd)*std::min(1.0,std::max(off_,offn_));
    if(std::fabs(lead)>lm) head_ -= std::min(std::fabs(lead)-lm,lm<1.19 ? 6.0*h : 9.0)*(lead>0.0 ? 1.0 : -1.0);
    head_ = wrap(head_);
    // while the body turns, the person goes along with it, and slower
    const double turn = wrap(hwant-head_);
    // the hands leave the ground (or the knees)
    if(tup<1.5) support(1.0-smooth(tup/1.5),b->pos(2),0.05);
    // in water to the hips the feet carry little and slip round: the hands in the water hold the body straight
    {
        const double sc = b->M/75.0*b->H/1.75, hands = smooth((waterdepth()/b->H-0.42)/0.08);
        b->Tsup(2) += hands*clamp(20.0*sc*lead-12.0*sc*b->seg[HB::PELVIS].w(2),-10.0*sc,10.0*sc);
    }
    // and speeds up and slows down over a few steps
    // (and slower on steep ground: from a slope of 0.12 along the way, 0.17 across it; downhill, and where the ground is slippery, more)
    const vec gn = ground(c(0),c(1)).col(2);
    const double sg0 = this->vwant.norm(), sa = sg0>0.05 ? -gn.head<2>().dot(this->vwant)/(sg0*gn(2)) : 0.0;
    const double slope2 = gn.head<2>().squaredNorm()/(gn(2)*gn(2));
    const double slow = (sa>0.0 ? Stu : Std) + Stw*clamp((b->mudry-b->grip())/0.2,0.0,1.0);
    // (down a bank into the water, or across it, from the gentlest slope on)
    const double from = 0.12*(1.0-Stb*smooth(waterdepth()/(0.10*b->H))*smooth((0.05-sa)/0.05));
    const double steep = clamp(1.0-slow*(std::sqrt(sa*sa+0.5*std::max(0.0,slope2-sa*sa))-from),0.25,1.0);
    // (not faster than this gait holds: a limit that grows with the root of the leg)
    // (nor, for the first steps after a run, than a walk that can still take up what is left of it)
    const double after = std::sqrt(b->leg/0.9275)*(offn_>1.0 ? 1.05 : 1.0e3);
    // (nor through water faster than the legs hold their way against its drag)
    const double wade = waterdepth()/b->H<0.05 ? 1.0e3 : std::cbrt(std::min(1.0,fit))*std::sqrt(b->leg/0.9275)*std::max(0.55,1.62-2.3*waterdepth()/b->H);
    const double keep = std::min(1.0,std::min(std::min(Fr*std::sqrt(b->g*b->leg),std::min(after,wade)),kerb(c,fh)*std::sqrt(b->leg/0.9275))/std::max(sg0,1.0e-6));
    // (and slower when the water has turned it off its way: what a sole holds about the vertical is little)
    const double askew = 1.0-Kyw*smooth(waterdepth()/(0.10*b->H))*smooth((std::fabs(wrap(head_-std::atan2(b->seg[HB::PELVIS].R(1,0),b->seg[HB::PELVIS].R(0,0))))-0.2)/0.4);
    const vec2 dv = (tup<1.8 ? 0.0 : askew*steep*keep)*(Eigen::Rotation2Dd(-turn)*this->vwant)*std::max(0.15+calm*(Ntm-0.15),std::cos((1.0-Nts*calm)*turn)) - vcmd_;
    // (slowing down: over two or three steps, not in one long one)
    const double brk = nat_*smooth(-dv.dot(vcmd_)/std::max(1.0e-9,dv.norm()*vcmd_.norm()));
    vcmd_ += dv*std::min(1.0,(G.amax+brk*(Nbr-G.amax))*h/std::max(dv.norm(),1.0e-9));
    // (a person notices that it is slower than it wants to be, and lengthens the step: on dry ground)
    {
        const vec2 hx(std::cos(head_),std::sin(head_));
        const double vs = vcmd_.dot(hx);
        vavg_ += h/(0.6+h)*(v.dot(hx)-vavg_);
        // (trunk and arms: see upper())
        const double vu = std::max(vavg_,0.0)/std::sqrt(b->g*b->leg);
        aw_ = smooth(vu/Uas); gu.set(b,std::max(vu,0.28)*std::sqrt(b->g*b->leg));
        if(vs>0.2 && mode_==WALK && off_<0.3) vint_ = clamp(vint_+h*Kv*(vs-vavg_),-0.1*vs,Kvm*vs*clamp(1.25*(1.0-cf_),0.0,1.0)*(1.0-smooth(waterdepth()/(0.06*b->H))));
        else vint_ *= std::exp(-h/0.5);
    }
    const vec2 vwant = vcmd_ + vint_*vec2(std::cos(head_),std::sin(head_));
    const vec2 fx(std::cos(head_),std::sin(head_)), fy(-std::sin(head_),std::cos(head_));

    const double speed = vwant.norm();
    const bool walk = speed>0.05;

    // the step: longer in time when the water takes the weight
    const double wdry = std::sqrt(b->g/(1.03*b->leg));
    // (in the time of a pendulum as long as the leg: a child steps faster)
    const double sl = std::sqrt(b->leg/0.9275);
    double Tn = clamp(G.T0*sl*std::pow(wdry/w,0.75)*(walk ? std::pow(std::max(speed/sl,0.3)/1.3,-G.texp) : G.Trec),0.28,1.6);
    // on firm ground, undisturbed: the walk as measured on people (human_gait), as far as it is not the careful one
    nat_ = walk ? calm*natv_ : 0.0;
    if(nat_<0.01) nat_ = 0.0;
    if(nat_>0.0) {gt.set(b,vwant.dot(fx)); Tn += nat_*(gt.T*lv(Ott,Ntt)-Tn);}
    // (slowing down does not make the step that is under way longer)
    if(!step_ || ts_<=0.5*h) Tst_ = Tn;
    else Tn += calm*(std::min(Tn,Tst_)-Tn);

    vec F[2] = {vec::Zero(),vec::Zero()}, p[2] = {s0,s1};
    double Tz[2] = {0.0,0.0};
    bool st[2] = {true,true}, roll = false;

    // the soles as the support: a point clamped to a sole
    auto onsole = [&](int side, const vec2 &x, double fl, double fw)
    {
        const vec s = side==0 ? s0 : s1;
        const mat &R = b->seg[side==0 ? HB::FOOT_R : HB::FOOT_L].R;
        vec2 ax(R(0,0),R(1,0)); ax.normalize();
        const vec2 ay(-ax(1),ax(0));
        const vec2 d = x-s.head<2>();
        return vec2(s.head<2>() + ax*clamp(d.dot(ax),-fl*b->sole_l,fl*b->sole_l) + ay*clamp(d.dot(ay),-fw*b->sole_w,fw*b->sole_w));
    };

    // the margin of the balance: xi against the soles and the area between them
    {
        const vec2 a = s0.head<2>(), d = s1.head<2>()-s0.head<2>();
        const double t = clamp((xi-a).dot(d)/std::max(d.squaredNorm(),1.0e-6),0.0,1.0);
        const vec2 near = a+t*d;
        const vec2 r = xi-near;
        // half the length of the sole in this direction, half its width across
        const double u = r.norm()>1.0e-6 ? std::fabs(r.dot(fx))/r.norm() : 0.0;
        margin = (u*b->sole_l + std::sqrt(std::max(0.0,1.0-u*u))*b->sole_w) - r.norm();
        if(step_) margin = std::min(margin,0.05);
    }

    vec2 pd;                                        // the centre of pressure wanted

    if(!step_)
    {
        const vec2 mid = 0.5*(s0+s1).head<2>();
        pd = xi + G.kxi/w*(xi-mid);

        // how the feet should stand: apart, one ahead of the other against the water (the feet of a person who braces)
        bool go = false; int side = 0;
        place_ = adjust_ = false;
        if(walk) {go = true; side = (xi-s0.head<2>()).norm()<(xi-s1.head<2>()).norm() ? 1 : 0; if((s1-s0).head<2>().dot(fx)*(side==0?1.0:-1.0)<-0.05) side = 1-side;}
        else if(margin<0.0)
        {
            go = true;
            // the foot on the other side of xi stays; the one nearer to the direction of the fall steps, unless the legs would cross
            const vec2 r = xi-mid;
            if(std::fabs(r.dot(fy))>0.25*std::fabs(r.dot(fx))) side = r.dot(fy)>0.0 ? 1 : 0;
            else side = ((s0-s1).head<2>().dot(fx)*r.dot(fx)<0.0) ? 0 : 1;
            // (not onto a foot that is far behind: that one is brought up first, beside the one the body is over)
            const double ds = (xi-(side==0 ? s1 : s0).head<2>()).norm(), dt = (xi-(side==0 ? s0 : s1).head<2>()).norm();
            if(ds>Cst*b->leg && dt<0.5*ds) side = 1-side;
        }
        else if(since()>0.4 && margin>0.03)
        {
            const double yr = std::atan2(b->seg[HB::FOOT_R].R(1,0),b->seg[HB::FOOT_R].R(0,0)), yl = std::atan2(b->seg[HB::FOOT_L].R(1,0),b->seg[HB::FOOT_L].R(0,0));
            const double wd = (s1-s0).head<2>().dot(fy);
            const double er = std::fabs(wrap(yr-head_)), el = std::fabs(wrap(yl-head_));
            const double ah = (s1-s0).head<2>().dot(fx);        // the left foot ahead of the right one
            if(wd<0.10 || std::max(er,el)>0.5) {go = true; side = er>el ? 0 : 1;}
            // (the feet too far apart, after a push: once the body is calm, the weight over to one, the other beside it)
            else if(wd>0.55 && ((since()>0.9 && v.norm()<0.12) || tshift_>0.0))
            {
                go = adjust_ = true;
                side = tshift_>0.0 ? adjs_ : ((xi-s0.head<2>()).norm()>(xi-s1.head<2>()).norm() ? 0 : 1);
                adjs_ = side;
            }
            // bracing against the water: one foot forward, where the push comes from
            // (as long as the feet carry enough and the water does not push yet: no foot leaves the ground in a strong current)
            else if(br_>0.5 && Nf>0.65*b->M*b->g && lean<0.08 && b->Fw.head<2>().norm()<0.08*b->M*b->g && std::fabs(ah)<0.6*stag*b->H) {go = place_ = true; side = ah>-0.05 ? 1 : 0;}
        }
        // walking off: first the weight over to the leg that will stand, pushed by the other foot
        if(go && (walk || place_ || adjust_) && mode_==STAND && margin>0.0 && tshift_<(adjust_ ? 1.5 : 0.6))
        {
            const vec &a = side==0 ? s1 : s0;
            const double yn = (xi-a.head<2>()).dot(fy)*(side==0 ? -1.0 : 1.0);
            if(yn>1.5*G.width*b->H/1.75/(std::exp(w*Tn)+1.0))
            {
                go = false;
                tshift_ += h;
                // xi goes straight to the standing foot, and a little ahead
                pd = 2.0*xi - a.head<2>() - 0.02*b->H/1.75*fx;
            }
        }
        if(go)
        {
            tshift_ = 0.0;
            start_step(side);
            settle_ = 0;
            if(mode_!=WALK) set_mode(WALK), step_ = true;
        }
        else if(!walk) {if(!place_ && !adjust_) tshift_ = 0.0; if(mode_==WALK) set_mode(STAND);}
    }

    if(step_)
    {
        const int sw = 1-stance_;
        ts_ += h;
        const vec2 p0 = sf.head<2>();
        const double sg = sw==0 ? -1.0 : 1.0;       // the side of the swing foot (left: +)
        // in a hurry, and fast enough: it pushes off to a run as the body comes over the foot that stands, the other one on its way
        // (and who is pushed on faster than a walk can follow runs it out)
        const bool pushed = fit>0.84 && v.dot(fx)>Rcv*sl && margin<0.0 && std::fabs(v.dot(fy))<0.25*v.dot(fx);
        if(walk && (this->vwant.norm()>R.vrun*sl || pushed) && waterdepth()<R.wet*b->H && gk<0.2 && std::fabs(turn)<0.5 && ts_>ds_+0.08 && b->footload[sw]<0.02*N
           && v.dot(fx)>(gk<-0.04 ? 0.88 : 1.0)*R.von*sl && (c-p0).dot(fx)>0.0 && (c-p0).dot(fx)<0.15*b->leg && b->seg[HB::THORAX].R(2,2)>0.95)
        {
            step_ = false;
            start_run();
            run(h);
            return;
        }
        // how the foot behind stands: as the step begins (it rolls off over its toes from there), and as it leaves the ground
        const int fs = sw==0 ? HB::FOOT_R : HB::FOOT_L;
        const mat Gb = ground(b->sole(sw)(0),b->sole(sw)(1));
        if(ts_<=1.5*h || ts_<=ds_+h)
        {
            const mat Rf = Gb.transpose()*b->seg[fs].R;
            const double pt = clamp(std::atan2(-Rf(2,0),std::hypot(Rf(0,0),Rf(1,0))),-0.2,1.1);
            if(ts_<=1.5*h) yaw0_ = std::atan2(Rf(1,0),Rf(0,0));
            from_ = b->sole(sw);
            pitch0_ = pt;
        }
        const double W = G.width*b->H/1.75 + (walk ? 0.0 : 0.06);
        const double E = std::exp(w*Tn);

        // the double support of this step: the weight goes over from the foot behind; short when the balance is short
        if(ts_<=1.5*h) ds_ = walk ? std::max(0.02,G.ds*Tn*clamp(1.4+margin/0.10,0.0,1.0)*clamp(speed/0.5,0.4,1.0)) : 0.02;
        if(ts_<=1.5*h) ds_ += nat_*((2.0*gt.off-1.0)*Tn*lv(Ods,Nds)*clamp(1.4+margin/0.10,0.3,1.0)-ds_);
        const double kd = 1.0 - (1.0-std::exp(-w*ds_))/(w*ds_);

        // the course of xi over a step, seen from the foot that stands, with the centre of pressure going over from the foot
        // behind in the double support: at the landing (b: ahead, y: at the side) and a step later (b + v T, W - y)
        const double g = (1.0-kd*E)/(E-1.0);
        // (the foot behind pushes with its toes: roll of half a sole ahead of its middle)
        const double vx = vwant.dot(fx), a = walk ? G.roll*b->sole_l*clamp(vx/0.4,0.0,1.0) : 0.0;
        double bx = vx*Tn*g + a*kd*E/(E-1.0);
        const double bv = vwant.dot(fy)*Tn*g, by = W*(1.0+kd*E)/(E+1.0);
        // the measured walk: the centre of pressure goes from the heel (pc) to the ball of the foot (pe) while the foot stands
        const double pc = -nat_*Npc*b->sole_l, pe = nat_*Npe*b->sole_l, Lx = vx*Tn;
        // int w exp(w(T-s)) p ds over a piece of the way of the centre of pressure, from tau0 to tau1 before the end of the step
        auto piece = [&](double t0, double t1, double q0, double q1)
        {
            if(t0-t1<1.0e-6) return 0.0;
            const double be = (q1-q0)/(t0-t1)/w;
            return std::exp(w*t0)*(q0+be) - std::exp(w*t1)*(q1+be);
        };
        if(nat_>0.0) bx += nat_*((Lx+piece(Tn,Tn-ds_,-Lx+pe,pc)+piece(Tn-ds_,0.0,pc,pe))/(E-1.0)-bx);
        const double ex = bx+Lx, ev = bv+vwant.dot(fy)*Tn, ey = W-by;

        // the time of the step: xi reaches the place at the side where the other foot takes over
        const double yn = (xi-p0).dot(fy)*sg;
        double tr = Tn-ts_;
        if(ts_>ds_)
        {
            const double yT = std::max(0.02,ey + ev*sg);
            const double tl = yn>0.15*yT ? std::log(std::max(yT/yn,1.0))/w : 2.0*Tn;
            tr = clamp(tl,G.tlo*(Tn-ts_)-0.08,G.thi*(Tn-ts_)+0.05);
            // xi on the outer side of the stance foot: the other foot down at once, beside it, and the next step catches up
            if(yn<-G.out*b->H/1.75) tr = std::max(0.0,G.tout*Tn-ts_);
        }
        tr = std::max(0.0,tr);
        T_ = ts_+tr;

        // the centre of pressure now, and the course of xi from here to the end of the step
        // (in the double support the pressure goes over from the foot behind; so, too, when wading)
        double pn = 0.0, xn = ex*std::exp(-w*tr);
        if(nat_>0.0 || (walk && waterdepth()>0.10*b->H && cf_<careful+Ncf))
        {
            const double tq = std::min(tr,Tn), td = Tn-ds_;
            const bool dsn = tq>td;
            pn = dsn ? -Lx+pe + (pc+Lx-pe)*(Tn-tq)/ds_ : pc + (pe-pc)*(1.0-tq/std::max(0.05,td));
            const double I = dsn ? piece(tq,td,pn,pc)+piece(td,0.0,pc,pe) : piece(tq,0.0,pn,pe);
            xn = std::exp(-w*tq)*(ex+I);
        }
        const vec2 xr = p0 + fx*xn + (fy*ev + fy*sg*ey)*std::exp(-w*tr);
        // xi at the end of the step; the foot goes there less the offset
        const vec2 xe = p0 + fx*ex + fy*ev + fy*sg*ey + (xi-xr)*std::exp(w*std::max(0.0,tr));
        vec2 tg = xe - fx*bx - fy*bv + fy*sg*by;

        // within reach, not across the other leg; a person who walks steps forward
        vec2 d = tg-p0;
        double dy = d.dot(fy)*sg, dx = d.dot(fx);
        // pushed over the outer edge of the stance foot: a step across, in front of the leg that stands
        const double cr = walk ? smooth((-yn/b->H*1.75-0.02)/0.04) : 0.0;
        dy = clamp(dy,G.dymin*b->H/1.75*(1.0-cr)-cross*cr*b->H/1.75,0.80*b->leg);
        const double over = smooth((G.dymin*b->H/1.75-dy)/0.05);
        dx = std::max(dx,0.8*b->sole_l*over+dx*(1.0-over));
        const double Lm = G.Lmax*b->leg;
        dx = clamp(dx,-0.8*Lm,Lm);
        // (unless the balance is lost backward)
        if(vwant.dot(fx)>0.1 && dx>-Bck*b->leg) dx = std::max(dx,G.fwd*vwant.dot(fx)*Tn);
        const double dn = std::sqrt(dx*dx+dy*dy);
        if(dn>Lm) {dx *= Lm/dn; dy *= Lm/dn;}
        tg = p0 + fx*dx + fy*sg*dy;
        if(ts_>ds_)
        {
            // a push late in the step: the time that the foot needs to get to its new place at the side
            const double miss = (tg-b->sole(sw).head<2>()).dot(fy)*sg;
            // (and ahead: a step cut short at the side still has to reach there)
            const double ahead = (tg-b->sole(sw).head<2>()).dot(fx);
            const double need = std::max(std::fabs(miss)>Msy*b->H/1.75 ? std::fabs(miss)/Vfy : 0.0,std::fabs(ahead)>Msx*b->H/1.75 && ts_<Lt*Tst_ ? std::fabs(ahead)/Vfx : 0.0);
            if(need>tr) {tr = std::min(need,0.35); T_ = ts_+tr;}
        }
        if(walk || yn<0.0) place_ = adjust_ = false;
        if(place_) tg = p0 + fx*stag*b->H + fy*sg*std::max(dy,W);
        // (a foot set right: beside the other one)
        if(adjust_) tg = p0 + fx*clamp(dx,-0.3*b->sole_l,0.3*b->sole_l) + fy*sg*std::max(dy,W);

        // the trajectory of the swing foot: after the double support, down at the end
        const double Ts = std::max(0.15,T_-ds_);
        const double s = clamp((ts_-ds_)/Ts,0.0,1.0);
        if(ts_<=ds_) edge_ = 0.0;
        if(walk && ts_>ds_) tg = foothold(tg,fx,edge_);
        if(ts_<=h) tgf_ = tg;
        const double ct = h/(G.tfoot+h);
        tgf_ += ct*(tg-tgf_);
        tg = tgf_;
        const double zt = zg(tg(0),tg(1));
        to_ = vec(tg(0),tg(1),zt);
        const double fwd = clamp((tg-from_.head<2>()).dot(fx)/0.6,-0.3,1.0);
        trip_ = ts_<=1.5*h ? 0.0 : trip_*std::exp(-h/0.2);
        const double cl = G.clear*b->H/1.75 + 0.6*std::max(0.0,zt-from_(2)) + Trp*trip_*b->H/1.75;
        vec xt[3]; double pitch[3];
        // the foot leaves with the heel up as it stood on its toes, swings through level and lands on the heel
        const double zf = from_(2) - b->sole_l*std::fabs(std::sin(pitch0_));
        // off a kerb: the foot goes on level over the edge, and down behind it
        const double way = (to_-from_).head<2>().dot(fx), drop = std::min(0.0,zt-zf-std::min(0.0,gk*way)), sd = smooth((-drop-0.02)/0.03);
        auto down = [&](double r) {return (1.0-sd)*smooth(std::min(1.0,1.3*r)) + sd*smooth((r-Eg.t0)/Eg.dt);};
        for(int n=0; n<3; ++n)
        {
            const double tn = ts_ + (n-1)*0.010;
            const double r = clamp((tn-ds_)/Ts,0.0,1.0);
            pitch[n] = pitch0_*(1.0-smooth(r/0.8)) + fwd*(G.toe*std::exp(-std::pow((r-0.27)/0.19,2)) - G.heel*smooth((r-0.60)/0.38));
            xt[n] = from_ + smooth(r)*(to_-from_);
            // (past the leg that stands first, then across)
            const vec2 al = fy*((to_-from_).head<2>().dot(fy)*(smooth((r-0.4*over)/(1.0-0.4*over))-smooth(r)));
            xt[n].head<2>() += al;
            xt[n](2) = zf + down(r)*(zt-zf) + cl*std::sin(pi*r) + b->sole_l*std::fabs(std::sin(pitch[n]));
            if(nat_>0.0)
            {
                // the way of the foot of the measured walk, from where it left the ground to where it lands
                const double p1 = gt.off + std::pow(r,lv(Oge,Nge))*(1.0-gt.off), q = 1.0-smooth(r/0.5), S = 2.0*vx*Tn;
                const human_gait::foot f0 = gt.at(gt.off), f1 = gt.at(1.0), f = gt.at(p1);
                const double u = (S*p1+f.x-S*gt.off-f0.x)/std::max(0.1,S*(1.0-gt.off)+f1.x-f0.x);
                vec x = from_ + u*(to_-from_);
                x.head<2>() += fy*((to_-from_).head<2>().dot(fy)*(smooth(r)-u)) + al;
                // (the ground under it: the slope, and a step up or down on top of it early on the way)
                const double up = zt-zf, pl = clamp(gk*(to_-from_).head<2>().dot(fx),std::min(0.0,up),std::max(0.0,up));
                x(2) = zf + u*pl + down(r)*(up-pl) + gt.height(p1)+f.z - Nzm*b->H/1.75*std::pow(std::sin(pi*r),2) + q*(from_(2)-zf-gt.height(gt.off)-f0.z)
                     + (0.6*std::max(0.0,zt-from_(2)-pl)*smooth(std::fabs(up-pl)/0.03) + (Trp*trip_+Ncl+Ncs*std::fabs(gk))*b->H/1.75)*std::sin(pi*r)
                     - (gt.height(1.0)+f1.low+Nld*b->H/1.75)*smooth((r-0.4)/0.6);
                const double pp = f.pitch + q*(pitch0_-f0.pitch);
                xt[n] += Nsw*nat_*(x-xt[n]); pitch[n] += Nsw*nat_*(pp-pitch[n]);
            }
            if(sd>0.0 && r>0.02 && r<1.0)
            {
                // (over the ground until the heel is past the edge)
                const double L = b->sole_l;
                auto at = [&](double l) {return zg(xt[n](0)+l*fx(0),xt[n](1)+l*fx(1));};
                const double heel = 0.2*(at(-L)+at(-L-0.25*Eg.past)+at(-L-0.5*Eg.past)+at(-L-0.75*Eg.past)+at(-L-Eg.past));
                const double zm = std::max(heel,std::max(at(0.0),at(L))) + Eg.clear*smooth(6.0*std::min(r,1.0-r)) + L*std::fabs(std::sin(pitch[n]));
                xt[n](2) += sd*std::max(0.0,zm-xt[n](2));
            }
            if(r>=1.0) xt[n](2) -= 0.25*(tn-ds_-Ts);
        }

        // (a leg that cannot follow so fast: the foot stays up until it is there)
        if(ts_>ds_ && walk)
        {
            const double late = (xt[1]-b->sole(sw)).head<2>().norm()/b->H*1.75;
            lag_ = late;
            const double r = smooth((late-Lg0)/Lg1)*(1.0-smooth((ts_-Lt*Tst_)/(0.15*Tst_)));
            if(r>0.0)
            for(int n=0; n<3; ++n)
            {
                const double low = zg(xt[n](0),xt[n](1)) + Lup*b->H/1.75 + b->sole_l*std::max(std::fabs(std::sin(pitch[n])),std::fabs(b->seg[fs].R(2,0)));
                xt[n](2) += r*std::max(0.0,low-xt[n](2));
            }
        }
        if(ts_>ds_)
        {
            st[sw] = false;
            swing(h,sw,xt,pitch,yaw0_+smooth(s/0.7)*wrap(head_+nat_*sg*(Nto+own_[2])-yaw0_),ground(tg(0),tg(1)));
        }
        else roll = walk && ds_>0.04;

        // the centre of pressure on the stance foot: xi kept on its course
        // the balance is off its course (a push, a slip): short quick steps for a while
        if(ts_>ds_)
        {
            const double de = std::hypot((xi-xr).dot(fx),Slat*(xi-xr).dot(fy))/b->H*1.75;
            off_ = std::max(off_*std::exp(-h/1.5),smooth((de-Soff)/0.05));
            // (and less than that: not the measured walk for a while, but the one that takes a push best)
            // (and at once when it feels a shove)
            const double shove = smooth((shove_/(b->M*b->g)-0.03)/0.05);
            offn_ = std::max(offn_*std::exp(-h/Nsd),std::max(smooth((de-Nso)/0.05),shove));
        }

        const vec2 ke = (1.0+G.kxi/w)*(xi-xr);
        pd = p0 + fx*(ts_>ds_ ? pn : 0.0) + ke;
        if(st[sw])
        {
            // the weight goes over to the stance foot
            const double r = clamp(ts_/ds_,0.0,1.0);
            pd = (1.0-r)*onsole(sw,pd,1.0,1.0) + r*onsole(stance_,pd,1.0,1.0);
            if(nat_>0.0) pd = (1.0-nat_)*pd + nat_*((1.0-r)*onsole(sw,b->sole(sw).head<2>()+fx*pe+ke,1.0,1.0) + r*onsole(stance_,p0+fx*pc+ke,1.0,1.0));
        }

        // where the leg that stands is in its cycle: by the time, corrected by how far the hip has come over the foot
        phs_ = 0.5*clamp(ts_/std::max(0.1,T_),0.0,1.0);
        if(nat_>0.0)
        {
            const vec hip = b->point(HB::PELVIS,vec(0.0,stance_==0 ? -b->hip_y : b->hip_y,0.0));
            const double xh = (hip.head<2>()-p0).dot(fx), S = 2.0*std::max(0.2,vx)*gt.T;
            phs_ = clamp(phs_+nat_*lv(Oph,Nph)*clamp((xh+gt.at(phs_).x)/S,-0.12,0.12),0.0,0.56);
        }
        // the pressure where the foot touches: under the heel as it lands, under the ball once the heel is up
        if(nat_>0.0 && Nct>0.0)
        {
            const double pt = gt.at(phs_).pitch, ra = b->seg[stance_==0 ? HB::FOOT_R : HB::FOOT_L].R(2,0);
            const double hi = 1.0-2.0*nat_*Nct*smooth(std::max(-pt,0.0)/0.12-0.3), lo = -1.0+2.0*nat_*Nct*smooth((std::max(pt,-std::asin(clamp(ra,-1.0,1.0)))-Nt0)/Nt1);
            const double q = (pd-p0).dot(fx);
            if(!st[sw]) pd += fx*(clamp(q,lo*b->sole_l,std::max(hi,lo)*b->sole_l)-q);
        }

        // landed
        const bool contact = b->footload[sw]>(s>0.85 ? 0.03 : 0.25)*N;
        // (a foot that touches the ground on its way goes on, and higher)
        const double miss = (tg-b->sole(sw).head<2>()).dot(fx);
        const bool scuff = walk && s<0.92 && miss>Scf*b->H/1.75;
        if(!st[sw] && scuff && contact) trip_ = 1.0;
        if(!st[sw] && ((s>0.6 && contact && !scuff) || (ts_>T_+0.35)))
        {
            const bool wide = (b->sole(sw)-sf).head<2>().dot(fy)*sg>0.08;
            // standing again when the balance is back on both feet
            if(!walk)
            {
                const vec2 a = s0.head<2>(), dd = s1.head<2>()-a;
                const double t = clamp((xi-a).dot(dd)/std::max(dd.squaredNorm(),1.0e-6),0.0,1.0);
                const double off = (xi-(a+t*dd)).norm();
                settle_ = (off<0.8*b->sole_l && wide) ? settle_+1 : 0;
                if(settle_>=1) step_ = false;
            }
            place_ = adjust_ = false;
            if(step_) start_step(stance_);
            st[0] = st[1] = true;
        }
    }

    // ------------------------------------------------------------------------------------------------------------
    // the force on the ground: height, weight, the trunk upright
    // ------------------------------------------------------------------------------------------------------------
    // the pelvis as high as the legs reach
    double zp = 1.0e20;
    for(int side=0; side<2; ++side)
    if(st[side] && !(step_ && side==1-stance_))
    {
        const vec hip = b->point(HB::PELVIS,vec(0.0,side==0 ? -b->hip_y : b->hip_y,0.0));
        vec a = b->seg[side==0 ? HB::FOOT_R : HB::FOOT_L].x;
        // the height of the ankle over the ground, not over a raised heel
        a(2) = std::min(a(2),zg(a(0),a(1))+b->ankle_h+0.015);
        const double L = (b->thigh_l+b->shank_l)*(mode_==WALK ? G.ext : 0.988-Kbr*br_);
        const double d2 = (hip-a).head<2>().squaredNorm();
        // ahead of the foot the heel comes up: the leg turns about the ball of the foot
        const double ah = (hip-a).head<2>().dot(fx);
        if(walk) a(2) += G.rise*b->H*smooth((ah-0.08*b->H)/(0.14*b->H));
        zp = std::min(zp,a(2) + std::sqrt(std::max(0.55*L*L,L*L-d2)) + b->pos(2)-hip(2));
    }
    // the measured walk: the hip over the ground as the angles of the legs give it (and not beyond their reach)
    double az = 0.0, vz = 0.0;
    if(nat_>0.0 && step_)
    {
        const double ph = phs_, d = 0.02, h0 = gt.height(ph);
        const double zh = zg(sf(0),sf(1)) + gk*(b->pos.head<2>()-sf.head<2>()).dot(fx) + h0 - (Nzd+Nzk*std::fabs(gk))*b->leg + b->pos(2) - b->point(HB::PELVIS,vec::Zero())(2);
        // as far as the leg reaches, the heel up as measured
        const double pt = gt.at(ph).pitch, L = 0.997*(b->thigh_l+b->shank_l), xb = b->solec(0)+b->sole_l*(pt>0.0 ? 1.0 : -1.0);
        const vec hip = b->point(HB::PELVIS,vec(0.0,stance_==0 ? -b->hip_y : b->hip_y,0.0));
        const vec2 ball = sf.head<2>()+fx*(b->sole_l*(pt>0.0 ? 1.0 : -1.0)), an = ball-fx*(xb*std::cos(pt)-b->ankle_h*std::sin(pt));
        const double zan = zg(ball(0),ball(1)) + b->ankle_h*std::cos(pt) + xb*std::sin(pt);
        const double zr = zan + std::sqrt(std::max(0.55*L*L,L*L-(hip.head<2>()-an).squaredNorm())) + b->pos(2)-hip(2);
        zp += Nhh*nat_*(std::min(zr,zh)-zp);
        az = nat_*lv(Oaz,Naz)*(gt.height(ph+d)-2.0*h0+gt.height(ph-d))/(d*d)*0.25/(T_*T_);
        vz = nat_*lv(Oaz,Naz)*(gt.height(ph+d)-gt.height(ph-d))/(2.0*d)*0.5/T_;
    }
    // the pelvis sinks until the foot that comes reaches its place: early for a step down (a slope, a kerb), late on the level
    const double ledge = step_ ? smooth((sf(2)-to_(2)+std::min(0.0,gk*(to_.head<2>()-sf.head<2>()).dot(fx))-0.03)/0.04) : 0.0;   // (a step down, not a slope)
    const double low1 = step_ && !st[1-stance_] ? smooth((sf(2)-to_(2))/0.02) : 0.0;
    const double low2 = step_ && !st[1-stance_] ? (walk ? Sk*(1.0-cf_)*(1.0-Nsk*nat_) : (place_ ? 1.0 : Skr*(1.0-smooth(b->subm/0.25)))) : 0.0;
    if(low1>0.0 || low2>0.0)
    {
        const int sw = 1-stance_;
        const vec hip = b->point(HB::PELVIS,vec(0.0,sw==0 ? -b->hip_y : b->hip_y,0.0));
        // (across a slope the lower foot needs more: the pelvis sinks farther, that the leg does not hang stretched over the ground)
        const double L = (b->thigh_l+b->shank_l)*(0.988-0.2*std::sqrt(std::max(0.0,slope2-nat_*gk*gk)));
        // where the hip will be at the landing
        const vec2 x = hip.head<2>() + std::max(0.0,T_-ts_)*v;
        const double d2 = (x-to_.head<2>()).squaredNorm();
        const double zl = to_(2) + b->ankle_h + std::sqrt(std::max(0.55*L*L,L*L-d2)) + b->pos(2)-hip(2);
        const double r = clamp((ts_-ds_)/std::max(0.05,T_-ds_),0.0,1.0);
        zp = std::min(zp,zp+(zl-zp)*std::max(low1*((1.0-ledge)*smooth(1.4*r)+ledge*smooth(r)),low2*smooth((r-Sr)/(1.0-Sr)*1.2)));
    }
    const double zc = zp + (C(2)-b->pos(2));
    zref_ += clamp(zc-zref_,-0.5*h,0.5*h);
    const double kzz = G.kz+nat_*(lv(Okz,Nkz)-G.kz), dzz = G.dz+nat_*(lv(Odz,Ndz)-G.dz);
    double Fz = N + (kzz*(zref_-C(2)) + dzz*(vz+gk*v.dot(fx)-b->vcom(2)))*b->M/75.0 + m*clamp(az,-4.0,4.0);
    Fz = clamp(Fz,0.35*N,1.7*std::max(N,0.35*b->M*b->g));

    // the trunk: upright, the pelvis towards the heading
    const mat &Rt = b->seg[HB::PELVIS].R;
    const double lf = mode_==WALK ? 0.04*clamp(speed,0.0,1.5) : 0.0;
    // (and it turns and tilts with the legs)
    const double pr = step_ ? 0.5*clamp(ts_/std::max(0.1,T_),0.0,1.0)+(stance_==0 ? 0.0 : 0.5) : 0.0;
    yw_ = nat_>0.0 && step_ ? nat_*hip_y_*Nyw*gt.yaw(pr) : 0.0;
    const double ywd = nat_>0.0 && step_ ? nat_*hip_y_*Nyw*(gt.yaw(pr+0.01)-gt.yaw(pr-0.01))/0.02*0.5/std::max(0.1,T_) : 0.0;
    const double li = nat_>0.0 && step_ ? nat_*hip_l_*Nli*gt.list(pr) : 0.0;
    const mat Rd = (Eigen::AngleAxisd(head_+yw_,vec::UnitZ())*Eigen::AngleAxisd(lf*(1.0-0.5*nat_),vec::UnitY())*Eigen::AngleAxisd(-li,vec::UnitX())).toRotationMatrix();
    const Eigen::AngleAxisd er(Rd*Rt.transpose());
    vec th = wrap(er.angle())*er.axis();
    // (it is to turn and tilt as fast as the steps ask for, not to stand still)
    const double lid = nat_>0.0 && step_ ? nat_*hip_l_*Nli*(gt.list(pr+0.01)-gt.list(pr-0.01))/0.02*0.5/std::max(0.1,T_) : 0.0;
    const vec wrd = -even_*lid*vec(std::cos(head_+yw_),std::sin(head_+yw_),0.0) + even_*ywd*vec::UnitZ();
    vec we = b->seg[HB::PELVIS].w-wrd;
    if(nat_>0.0 && step_)
    {
        // (the trunk: its tilt to the side and, with the hips, the way it faces)
        const double rel = even_*nat_*(1.0-std::min(1.0,offn_)), ch = std::cos(head_), sh = std::sin(head_), r2 = 0.5/std::max(0.1,T_)/0.02;
        const mat &Rh = b->seg[HB::THORAX].R;
        const double rt = -Uli*aw_*gu.lean(pr) - std::atan2(Rh(2,1),Rh(2,2)), rd = -Uli*aw_*(gu.lean(pr+0.01)-gu.lean(pr-0.01))*r2;
        const double yt = wrap(head_+Uy*aw_*gu.chest(pr)-std::atan2(Rh(1,0),Rh(0,0))), yd = Uy*aw_*(gu.chest(pr+0.01)-gu.chest(pr-0.01))*r2;
        const vec fw(ch,sh,0.0), &wt = b->seg[HB::THORAX].w;
        th += rel*(rt-th.dot(fw))*fw; we += rel*(wt.dot(fw)-rd-we.dot(fw))*fw;
        th(2) += rel*Nwy*(yt-th(2)); we(2) += rel*Nwy*(wt(2)-yd-we(2));
    }
    vec Td = (G.kt*th - G.dt*we)*b->M/75.0*b->H/1.75;

    // the swing leg pushes back on the pelvis: carried by the other hip
    if(step_ && !st[1-stance_])
    {
        const int l = stance_==1 ? HB::HIP_R_P : HB::HIP_L_P;
        for(int n=0; n<3; ++n) Td += G.sw*(b->tau(l+n)-b->tff(l+n)+tacc_[n])*b->jnt[l+n].aw;
    }

    // beyond the edge of the sole: the hips and the arms (angular momentum) help the ankles
    {
        const vec2 ps = (st[0] && st[1]) ? pd : onsole(st[0] ? 0 : 1,pd,1.0,1.0);
        const vec2 dp = pd-ps;
        const double hm = G.hip*b->M/75.0;
        if(st[0]!=st[1])
        {
            Td(1) += clamp(Fz*dp(0),-hm,hm);
            Td(0) -= clamp(Fz*dp(1),-hm,hm);
        }
    }
    for(int n=0; n<2; ++n) Td(n) = clamp(Td(n),-160.0,160.0);
    const double turnm = Td(2);                     // about the vertical: a sole alone carries little of it
    // (more when the body has turned away from its heading: up to what the friction under a sole gives)
    const double tzm = G.tz + (Tzt+calm*(Nzt-Tzt))*b->H/1.75*smooth((std::fabs(th(2))-Tza-calm*(Nza-Tza))/0.25);
    Td(2) = clamp(Td(2),-tzm*Fz,tzm*Fz);
    // (and in the walk the sole holds against a turning that is not that of the steps, softly, as far as its friction goes)
    if(mode_==WALK)
    {
        const double kn = smooth(calm/Nkn)*even_, sc = b->M/75.0*b->H/1.75, tf = (Nfm+kn*(Nfn-Nfm))*b->H/1.75*Fz;
        // (a turn that is wanted goes on, in water faster, on the spot than on the way)
        const double te = wrap(hwant-std::atan2(Rt(1,0),Rt(0,0))), wt = (te>0.0 ? 1.0 : -1.0)*(Nyt+(Nys-Nyt)*(1.0-smooth(vcmd_.norm()/Nyv)))*smooth((std::fabs(te)-0.2)/0.5)*smooth(waterdepth()/(0.12*b->H));
        Td(2) = clamp(Td(2) + clamp(-(Nyd+kn*(Nyn-Nyd))*(b->seg[HB::PELVIS].w(2)-ywd-wt)*sc,-tf,tf),-std::max(tzm*Fz,tf),std::max(tzm*Fz,tf));
    }

    // (a sole that spins on the ground holds nothing more: the leg lets go until the friction has stopped it)
    if(mode_==WALK && step_ && !st[1-stance_])
    {
        const double ws = b->seg[stance_==0 ? HB::FOOT_R : HB::FOOT_L].w(2);
        if(Td(2)*ws<0.0) Td(2) *= 1.0-smooth((std::fabs(ws)-Ws0)/Ws1);
    }

    // split over the feet
    double wt[2] = {st[0] ? 1.0 : 0.0,st[1] ? 1.0 : 0.0};
    if(st[0] && st[1])
    {
        const vec2 a = s0.head<2>(), d = s1.head<2>()-a;
        double t = clamp((pd-a).dot(d)/std::max(d.squaredNorm(),1.0e-6),0.02,0.98);
        wt[0] = 1.0-t; wt[1] = t;
        const vec2 off = pd-(a+t*d);
        for(int side=0; side<2; ++side)
        {
            const vec2 ps = onsole(side,(side==0 ? s0 : s1).head<2>()+off,1.0,1.0);
            p[side].head<2>() = ps;
        }
        pd = wt[0]*p[0].head<2>() + wt[1]*p[1].head<2>();
    }
    else
    {
        const int side = st[0] ? 0 : 1;
        pd = onsole(side,pd,1.0,1.0);
        p[side].head<2>() = pd;
    }

    vec Fg;
    Fg(2) = Fz;
    // (p-c) x F + Mw = Td
    Fg(0) = (Fz*(c(0)-pd(0)) + (Fwf(0)-0.0) - Td(1))/z;
    Fg(1) = (Fz*(c(1)-pd(1)) + (Fwf(1)-0.0) + Td(0))/z;
    // (Fwf holds the moment and the force times z: the part of the force is carried by the ground as well)
    Fg(0) -= Fwf(0)/z; Fg(1) -= Fwf(1)/z;
    const vec Mc(b->Mw(0)+Mpf_(0),b->Mw(1)+Mpf_(1),0.0);
    Fg(0) += Mc(1)/z; Fg(1) -= Mc(0)/z;
    // within the cone of friction about the normal of the ground: on a slope little is left uphill
    {
        const vec ng = ground(sf(0),sf(1)).col(2);
        const double fm = 0.9*b->grip();
        auto holds = [&](double k) {const vec f(k*Fg(0),k*Fg(1),Fz); const double fn = f.dot(ng); return fn>0.0 && (f-fn*ng).norm()<=fm*fn;};
        if(!holds(1.0))
        {
            double lo = 0.0, hi = 1.0;
            for(int n=0; n<12; ++n) {const double k = 0.5*(lo+hi); if(holds(k)) lo = k; else hi = k;}
            Fg(0) *= lo; Fg(1) *= lo;
        }
    }

    for(int side=0; side<2; ++side)
    {
        F[side] = wt[side]*Fg;
        Tz[side] = wt[side]*Td(2);
    }

    // on both feet: they push against each other to turn the body, or to hold it against the turning of the water
    if(st[0] && st[1] && mode_==STAND)
    {
        const vec2 d = (s1-s0).head<2>();
        const double L = std::max(0.1,d.norm()), fc = 0.4*b->grip()*std::min(wt[0],wt[1])*Fz;
        const double f = clamp((clamp(turnm,-60.0*b->M/75.0,60.0*b->M/75.0)-Td(2))/L,-fc,fc);
        const vec2 n(-d(1)/L,d(0)/L);
        F[1].head<2>() += f*n; F[0].head<2>() -= f*n;
    }

    // the joints of the legs that carry: the force of the ground, a little stiffness
    for(int side=0; side<2; ++side)
    if(st[side])
    {
        const int l = side==0 ? HB::HIP_R_P : HB::HIP_L_P;
        const double kds[6] = {6.0,6.0,3.0,6.0,3.0,1.5};
        for(int n=0; n<6; ++n)
        {
            b->kp(l+n) = 0.0; b->kd(l+n) = kds[n]*b->M/75.0; b->qdt(l+n) = 0.0; b->qt(l+n) = b->q(l+n);
            qtl_(l+n) = b->q(l+n);
        }
        if(nat_>0.0 && step_)
        {
            // the foot lands on the heel, comes down, and rolls off over its ball as measured: knee and ankle follow
            const double ph = side==stance_ ? phs_ : 0.5+0.5*clamp(ts_/std::max(0.1,T_),0.0,1.0), d = 0.01;
            const human_gait::foot f = gt.at(ph);
            const mat Gs = ground(b->sole(side)(0),b->sole(side)(1));
            const mat Rf = Gs.transpose()*b->seg[side==0 ? HB::FOOT_R : HB::FOOT_L].R;
            const double yf = std::atan2(Rf(1,0),Rf(0,0));
            const vec e(f.pitch>0.0 ? b->sole_l : -b->sole_l,0.0,0.0);
            const mat Rn = Gs*(Eigen::AngleAxisd(yf,vec::UnitZ())*Eigen::AngleAxisd(f.pitch,vec::UnitY())).toRotationMatrix();
            // (about the point of the sole that stays on the ground)
            const vec x = b->sole(side) + b->seg[side==0 ? HB::FOOT_R : HB::FOOT_L].R*e - Rn*e;
            double q[6]; legik(side,x,Rn,q);
            // the rates: of the measured walk, and those that the way of the hips gives (on a slope the leg stretches more)
            double qr[6]; const double dl = 0.010, rv = std::min(0.6,Nrs*std::max(0.0,gk));
            {
                const mat Rr = Gs*(Eigen::AngleAxisd(yf,vec::UnitZ())*Eigen::AngleAxisd(gt.at(ph+0.5*dl/std::max(0.1,T_)).pitch,vec::UnitY())).toRotationMatrix();
                legik(side,x+Rn*e-Rr*e-dl*b->vel,Rr,qr);
            }
            const double rt = 0.5/std::max(0.1,T_)/(2.0*d), sc = nat_*b->M/75.0*b->H/1.75, be = side==stance_ ? 1.0 : lv(Obe,Nbe), bk = side==stance_ ? 1.0 : lv(Obk,Nbk);
            const HB::joint &ja = b->jnt[l+4], &jk = b->jnt[l+3];
            b->qt(l+4) = clamp(q[4],ja.lo,ja.hi); b->kp(l+4) = lv(Oka,Nka)*be*sc; b->kd(l+4) = 3.0+0.06*lv(Oka,Nka)*be*sc; b->qdt(l+4) = ((1.0-rv)*(gt.ankle(ph+d)-gt.ankle(ph-d))*rt + rv*clamp((qr[4]-q[4])/dl,-8.0,8.0))*nat_;
            b->qt(l+3) = clamp(q[3],jk.lo,jk.hi); b->kp(l+3) = lv(Okk,Nkk)*bk*sc; b->kd(l+3) = 6.0+0.06*lv(Okk,Nkk)*bk*sc; b->qdt(l+3) = ((1.0-rv)*(gt.knee(ph+d)-gt.knee(ph-d))*rt + rv*clamp((qr[3]-q[3])/dl,-8.0,8.0))*nat_;
        }
        if(roll && side==1-stance_ && nat_<0.5)
        {
            // the foot behind rolls off over its toes: the calf pushes the heel up, the knee gives way
            const double r = smooth(1.5*ts_/ds_)*clamp(speed/1.1,0.3,1.2), sc = b->M/75.0;
            const HB::joint &ja = b->jnt[l+4], &jk = b->jnt[l+3];
            b->qt(l+4) = clamp(-0.45,ja.lo,ja.hi); b->kp(l+4) = 250.0*G.push*r*sc; b->kd(l+4) = 6.0*sc;
            b->qt(l+3) = clamp(0.75,jk.lo,jk.hi);  b->kp(l+3) = 250.0*G.give*r*sc;
        }
    }

    upper(h);
    feedforward(h,F,p,Tz,st);
    for(int side=0; side<2; ++side)
    if(!st[side])
    for(int n=0; n<6; ++n) b->tff((side==0 ? HB::HIP_R_P : HB::HIP_L_P)+n) += tacc_[n];

    // ------------------------------------------------------------------------------------------------------------
    // the balance is lost
    // ------------------------------------------------------------------------------------------------------------
    const double up = b->seg[HB::THORAX].R(2,2);
    const double low = C(2)-zs;
    const double reach = step_ ? (xi-sf.head<2>()).norm() : -margin;
    // in deep water the feet come off the ground: the wave lifts the body, which stays upright and comes down again
    const double wd = waterdepth();
    const bool deep = wd>0.42*b->H && b->strength>0.5;
    toff_ = b->footload[0]+b->footload[1]<0.03*b->M*b->g ? toff_+h : 0.0;
    if(deep && up>0.5 && (toff_>aft.off || low<0.62*(b->leg+0.03*b->H) || reach>aft.reach*b->leg)) {set_mode(FLOAT); return;}
    if(up<(t_-trise_>2.5 ? 0.5 : 0.1) || (low<0.62*(b->leg+0.03*b->H) && t_-trise_>2.5) || low<0.25*b->leg || reach>2.1*b->leg)
    set_mode(FALL);
}

double human_motor::waterdepth() const
{
    double zs = -1.0e20;
    for(const HB::element &E : b->elem)
    if(E.seg==HB::PELVIS && E.w.wet) zs = std::max(zs,E.w.zs);
    return std::max(0.0,zs-zg(b->com(0),b->com(1)));
}

// ---------------------------------------------------------------------------------------------------------------
// afloat, upright: the arms scull at the sides, the legs reach for the ground; once they carry, the balance takes over
// ---------------------------------------------------------------------------------------------------------------
void human_motor::lifted(double h)
{
    const double s = b->M/75.0*b->H/1.75;
    const mat &Rt = b->seg[HB::THORAX].R;
    const double up = Rt(2,2);

    // the hands press against the water: a moment against the inclination and the turning, as far as the arms are in it
    double wa = 0.0; int na = 0;
    for(const HB::element &E : b->elem)
    if(E.seg==HB::FARM_R || E.seg==HB::FARM_L) {wa += E.chi; ++na;}
    wa /= std::max(1,na);
    const mat &Rp = b->seg[HB::PELVIS].R;
    // (the heading once upright, also from a strong inclination)
    const double hd = std::atan2(Rp(1,0)-Rp(2,0)*Rp(1,2),Rp(0,0)-Rp(2,0)*Rp(0,2));
    // about to swim: first towards the way, then forward onto the water
    vec zt = vec::UnitZ();
    if(swim)
    {
        const double la = smooth((0.9-std::fabs(wrap(hwant-hd)))/0.5);
        if(since()>4.0 || (up<0.55 && Rp(2,0)<-0.5)) {set_mode(SWIM); return;}
        zt = vec(1.2*la*std::cos(hd),1.2*la*std::sin(hd),1.0-0.8*la).normalized();
    }
    vec ax = vec(Rp.col(2)+Rt.col(2)).normalized().cross(zt);
    if(!swim && up<-0.5 && ax.norm()<0.3) ax = Rt.col(1);
    const vec w = b->seg[HB::PELVIS].w;
    vec T = 220.0*s*ax - 45.0*s*vec(w(0),w(1),0.0);
    T(2) = clamp(20.0*s*wrap(hwant-hd)*smooth((up-0.4)/0.4) - 12.0*s*w(2),-10.0*s,10.0*s);
    const double tm = Us*s*wa;
    if(T.norm()>tm) T *= tm/std::max(1.0e-9,T.norm());
    b->Tsup = T;

    // the legs stretched: heavier than the trunk with its lungs, they bring the body upright like a keel; the knees soft
    // (still inclined after a while, or low: the knees drawn up until the trunk is upright, then the feet down)
    const double lh = b->pos(2)-zg(b->pos(0),b->pos(1))-b->ankle_h;
    // (the feet far from under the hips: the knees bend more and bring them there)
    const double aside = (0.5*(b->sole(0)+b->sole(1))-b->pos).head<2>().norm();
    const double far = swim ? 0.0 : smooth((since()-aft.tuck-0.6)/0.4)*smooth((aside-0.30*b->leg)/(0.25*b->leg));
    const double tk = swim ? 0.0 : std::max(far,smooth((since()-aft.tuck)/0.2)*smooth((aft.tup-up)/aft.tband));
    sph_ += h*0.8;
    if(sph_>=1.0) sph_ -= 1.0;
    for(int side=0; side<2; ++side)
    {
        const double q = std::sin(2.0*pi*(sph_+0.5*side));
        leg(side,(0.12+0.10*q)*(1.0-tk)+aft.thip*tk,0.10,0.0,0.22+(aft.tknee+1.2*far-0.22)*tk,0.08+0.3*tk,0.0,400.0*s,h,8.0);
        arm(side,0.35+0.25*q,0.75+0.15*std::sin(4.0*pi*sph_),0.0,0.7,70.0*s,h,6.0);
    }
    pose(HB::WAIST_P,0.05,500.0*s,h,4.0); pose(HB::WAIST_R,0.0,500.0*s,h,4.0); pose(HB::WAIST_Y,0.0,250.0*s,h,4.0);
    pose(HB::NECK_P,0.0,80.0*s,h,4.0); pose(HB::NECK_R,0.0,60.0*s,h,4.0); pose(HB::NECK_Y,0.0,40.0*s,h,4.0);
    b->tff.setZero();

    const double load = b->footload[0]+b->footload[1];
    toff_ = up>aft.up && load>aft.load*std::max(Nf,0.1*b->M*b->g) ? toff_+h : 0.0;
    if(toff_>0.03 && !swim)
    {
        head_ = hd;
        vcmd_.setZero();
        step_ = false; toff_ = 0.0; tshift_ = 0.0;
        zref_ = b->com(2);
        stance_ = b->footload[0]>b->footload[1] ? 0 : 1;
        trise_ = t_-1.5;
        set_mode(STAND);
        return;
    }
    // down on the ground, and the water low enough to stand: up from there
    if(rise && since()>0.2 && lh<aft.low*(b->thigh_l+b->shank_l) && waterdepth()<(up>aft.squat ? aft.deep : aft.stand)*b->H)
    {
        set_mode(GETUP);
        tstage_ = t_; sph_ = up>aft.squat ? 1.4 : (up>0.5 ? 0.7 : 0.0);
        head_ = hd;
    }
}

// ---------------------------------------------------------------------------------------------------------------
// falling: the arms out, the knees soft
// ---------------------------------------------------------------------------------------------------------------
void human_motor::fall(double h)
{
    const double s = b->M/75.0;
    const mat &R = b->seg[HB::THORAX].R;

    // which way it goes: the trunk inclined, seen from the body: ahead, to the left
    vec2 fx(b->seg[HB::PELVIS].R(0,0),b->seg[HB::PELVIS].R(1,0));
    if(fx.norm()<0.2 || R(2,2)<0.2) fx = vec2(R(0,2),R(1,2))*(R(2,0)<0.0 ? 1.0 : -1.0);
    fx /= std::max(1.0e-6,fx.norm());
    const vec2 to = vec2(R(0,2),R(1,2)) + 0.3*b->vcom.head<2>()*clamp(R(2,2),0.0,1.0);
    const double tn = std::max(0.25,to.norm()), fw = to.dot(fx)/tn, lt = (to(1)*fx(0)-to(0)*fx(1))/tn;
    const double wf = smooth(fw), wb = smooth(-fw);

    // the arms fly out first, then the hands go to the ground on the side of the fall; they give way as they take the weight,
    // and go limp once the body lies
    const double early = 1.0-smooth((since()-0.12)/0.20), lies = mode_==DOWN ? smooth(since()/0.4) : 0.0;
    const double soft = 1.0-0.7*lies;
    for(int side=0; side<2; ++side)
    {
        const double own = clamp(side==0 ? -lt : lt,0.0,1.0);        // the side it falls to
        const double low = b->seg[side==0 ? HB::FARM_R : HB::FARM_L].x(2)-zg(b->pos(0),b->pos(1));
        const double give = low<0.25 ? 0.4 : 1.0;
        const double sp = 1.25*wf-0.75*wb+0.15, sr = 0.35+0.75*own+0.25*wb, el = 0.35+0.15*wb;
        arm(side,sp+early*(0.5-sp),sr+early*(1.25-sr),0.0,el+early*0.35,80.0*s*give*soft,h,early>0.5 ? 12.0 : 8.0);
    }

    // the head away from the ground, the trunk round when it goes backward
    pose(HB::WAIST_P,0.10*wf+0.45*wb+0.10,180.0*s*soft,h,5.0);
    pose(HB::WAIST_R,0.0,120.0*s*soft,h,5.0);
    pose(HB::WAIST_Y,0.0,80.0*s*soft,h,5.0);
    pose(HB::NECK_P,0.6*wb-0.45*wf,50.0*s,h,6.0);
    pose(HB::NECK_R,0.0,40.0*s,h,6.0);
    pose(HB::NECK_Y,0.0,25.0*s,h,6.0);

    // the legs give way: the knees bend, one more than the other; backward the person sits down
    for(int side=0; side<2; ++side)
    {
        const double u = side==stance_ ? 0.0 : 1.0;
        leg(side,0.25+0.25*u+0.65*wb,0.10+0.05*u,0.0,0.45+0.35*u+0.55*wb,0.0,0.0,(60.0+50.0*wb)*s*(1.0-0.6*lies),h,5.0);
    }
    // a body that lies: the limbs sink to where the weight and the water bring them
    if(lies>0.0)
    for(int k=HB::SHO_R_P; k<HB::NJ; ++k)
    {
        const double sc = s*(k<=HB::ELB_L ? 1.0 : 2.5);
        qtl_(k) += lies*(b->q(k)-qtl_(k));
        b->qt(k) = qtl_(k); b->qdt(k) = (1.0-lies)*b->qdt(k);
        b->kp(k) = (1.0-lies)*b->kp(k)+lies*4.0*sc; b->kd(k) = (1.0-lies)*b->kd(k)+lies*2.0*sc;
    }
    b->tff.setZero();

    if(mode_==FALL && since()>0.6 && (swim || b->vcom.norm()<0.6 || since()>3.0))
    set_mode(DOWN);
}

// ---------------------------------------------------------------------------------------------------------------
// a movement from its poses: between them by cubic splines without overshoot of the rate (Catmull-Rom)
// ---------------------------------------------------------------------------------------------------------------
void human_motor::play(const script &S, double t, bool cyclic, double h, double fr, double fl, const double *add)
{
    int k = 0;
    while(k<S.n-1 && t>=S.t[k+1]) ++k;
    const int k1 = k+1<S.n ? k+1 : (cyclic ? 0 : S.n-1);
    const double t0 = S.t[k], t1 = k+1<S.n ? S.t[k+1] : (cyclic ? 1.0+S.t[0] : S.t[S.n-1]+1.0);
    const double u = clamp((t-t0)/std::max(1.0e-6,t1-t0),0.0,1.0);
    const int km = k>0 ? k-1 : (cyclic ? S.n-1 : 0), kn = k1+1<S.n ? k1+1 : (cyclic ? 0 : S.n-1);
    double q[NQ];
    for(int n=0; n<NQ; ++n)
    {
        if(cyclic)
        {
            const double a = S.q[km][n], b0 = S.q[k][n], c = S.q[k1][n], d = S.q[kn][n];
            const double m0 = 0.5*(c-a), m1 = 0.5*(d-b0);
            const double u2 = u*u, u3 = u2*u;
            q[n] = (2.0*u3-3.0*u2+1.0)*b0 + (u3-2.0*u2+u)*m0 + (-2.0*u3+3.0*u2)*c + (u3-u2)*m1;
        }
        else q[n] = S.q[k][n] + smooth(u)*(S.q[k1][n]-S.q[k][n]);
    }
    if(add!=nullptr) {q[4] += add[0]; q[0] += add[1]; q[9] += add[2];}
    const double s = b->M/75.0, kp = S.kp*s;
    const double f[2] = {fr,fl};
    for(int side=0; side<2; ++side)
    {
        // the sweep of the arm: more on one side to turn
        const double sr = q[1]*f[side];
        const int a = side==0 ? 0 : HB::SHO_L_P-HB::SHO_R_P, l = side==0 ? 0 : HB::HIP_L_P-HB::HIP_R_P;
        const double r = 16.0;
        pose(HB::SHO_R_P+a,q[0],0.6*kp,h,r); pose(HB::SHO_R_R+a,sr,0.6*kp,h,r); pose(HB::SHO_R_Y+a,q[2],0.25*kp,h,r); pose(HB::ELB_R+a,q[3],0.35*kp,h,r);
        pose(HB::HIP_R_P+l,q[4],kp,h,r); pose(HB::HIP_R_R+l,q[5],kp,h,r); pose(HB::HIP_R_Y+l,q[6],0.4*kp,h,r);
        pose(HB::KNEE_R+l,q[7],kp,h,r); pose(HB::ANK_R_P+l,q[8],0.35*kp,h,r); pose(HB::ANK_R_R+l,0.0,0.2*kp,h,r);
    }
    pose(HB::WAIST_P,q[9],1.5*kp,h,8.0); pose(HB::WAIST_R,0.0,1.2*kp,h,8.0); pose(HB::WAIST_Y,0.0,0.6*kp,h,8.0);
    pose(HB::NECK_P,q[10],70.0*s,h,8.0); pose(HB::NECK_R,0.0,60.0*s,h,8.0); pose(HB::NECK_Y,0.0,30.0*s,h,8.0);
}

//                                        shoulder            elbow   hip                 knee  ankle trunk neck
human_motor::script human_motor::swimming =
{4,{0.000,0.282,0.591,0.848},
 {{1.986,0.317,0.153,0.699,-0.152,-0.684,0.859,-0.221,-1.660,-0.438,-1.461},
  {1.832,0.313,0.110,0.105,-1.106,-0.104,0.548,-0.002,-1.992,-1.094,-1.243},
  {1.808,0.156,-0.302,1.333,0.251,0.510,0.536,1.788,0.749,-1.162,-1.210},
  {2.259,-0.618,1.079,1.359,0.009,1.117,0.149,-0.440,0.017,-0.379,-1.595}},
 260.0};

// ---------------------------------------------------------------------------------------------------------------
// the support of the hands and the knees on the ground while a person gets up, as a force and a moment on the pelvis:
// towards the height zp over the ground, the pitch and the heading wanted, xi over the feet; what it can carry is
// limited to parts of the weight left by the buoyancy, so that a strong current keeps a person down
// ---------------------------------------------------------------------------------------------------------------
void human_motor::support(double part, double zp, double pitch)
{
    const double N = std::max(0.12*b->M*b->g,Nf), s = b->M/75.0;
    const vec s0 = b->sole(0), s1 = b->sole(1);
    const HB::segment &P = b->seg[HB::PELVIS];

    vec F;
    F(2) = part*clamp(6000.0*s*(zp-b->pos(2)) - 900.0*s*b->vel(2),0.0,Uz*N);

    const double z = std::max(0.3,b->com(2)-0.5*(s0(2)+s1(2)));
    const vec2 v = b->vcom.head<2>();
    vec2 fh = -2.0*b->M*v;
    const double l0 = b->footload[0], l1 = b->footload[1];
    if(l0+l1>0.15*N) fh += 2.0*N/z*((l0*s0+l1*s1).head<2>()/(l0+l1) - b->com.head<2>() - vec2(Fwf(0)/N,Fwf(1)/N));
        const double fm = std::min(Uh,0.5*b->grip())*std::max(N,0.3*b->M*b->g);
    if(fh.norm()>fm) fh *= fm/fh.norm();
    F.head<2>() = part*fh;

    const mat Rd = (Eigen::AngleAxisd(head_,vec::UnitZ())*Eigen::AngleAxisd(pitch,vec::UnitY())).toRotationMatrix();
    const Eigen::AngleAxisd er(Rd*P.R.transpose());
    vec T = 500.0*s*wrap(er.angle())*er.axis() - 60.0*s*P.w;
    const double tm = Ut*(0.6*b->M*b->g+0.4*N)*b->H;
    if(T.norm()>tm) T *= tm/T.norm();
    // the hands push the chest up
    const HB::segment &C = b->seg[HB::THORAX];
    b->Fhand = vec(0.0,0.0,part*clamp(3000.0*s*(b->pos(2)+0.17*b->H-C.xc(2)) - 500.0*s*C.v(2),0.0,Uc*N));
    b->Fsup = F;
    b->Tsup = part*T;
}

// ---------------------------------------------------------------------------------------------------------------
// getting up from the ground: the legs under the body and the trunk up, then the legs straighten; the balance takes over
// ---------------------------------------------------------------------------------------------------------------
void human_motor::getup(double h)
{
    // sph_: the time of the movement; the legs straighten only while the trunk is up and the feet are under it
    const double t = t_-tstage_, s = b->M/75.0;
    const double T1 = 1.4, T2 = 2.2;
    // (faster where the water carries a part of the weight)
    const double fw = 1.0+aft.fast*smooth(waterdepth()/(0.3*b->H)), hw = h*fw;
    if(sph_<T1) sph_ += hw;
    else
    {
        // (crouched in water it carries the body and the feet have nothing to stand on: the legs go down until they do)
        const bool hangs = waterdepth()>0.25*b->H;
        const vec2 over = hangs ? vec2(b->com.head<2>()+0.3*b->vcom.head<2>()) : xi;
        const bool under = b->seg[HB::THORAX].R(2,2)>0.6 && (over-0.5*(b->sole(0)+b->sole(1)).head<2>()).norm()<0.32*b->H/1.75
                           && (hangs || b->footload[0]+b->footload[1]>0.05*Nf);
        sph_ = std::max(T1,sph_ + (under ? hw : -hw));
    }
    const double r = smooth((sph_-T1)/T2);
    // a: the thigh and the shank against the vertical, p: the trunk
    const double a = 1.20-1.08*r, p = 0.55-0.50*r;
    for(int side=0; side<2; ++side)
    {
        leg(side,a+p,0.12,0.0,2.0*a,std::min(a,0.55),0.0,500.0*s,h,4.0*fw);
        arm(side,0.9-0.7*r,0.35-0.15*r,0.0,0.4,60.0*s,h,5.0);
    }
    pose(HB::WAIST_P,0.2*(1.0-r),700.0*s,h,3.0); pose(HB::WAIST_R,0.0,700.0*s,h,3.0); pose(HB::WAIST_Y,0.0,300.0*s,h,3.0);
    pose(HB::NECK_P,-0.3*(1.0-r),70.0*s,h,4.0); pose(HB::NECK_R,0.0,60.0*s,h,4.0); pose(HB::NECK_Y,0.0,30.0*s,h,4.0);

    const double zp = zg(b->pos(0),b->pos(1)) + b->ankle_h + (b->thigh_l+b->shank_l)*std::cos(a) + (b->pos(2)-b->point(HB::PELVIS,vec(0.0,-b->hip_y,0.0))(2));
    support(smooth(t*fw/0.5),zp,p);

    // the soles that stand carry the weight
    const double N = std::max(0.12*b->M*b->g,Nf);
    const vec s0 = b->sole(0), s1 = b->sole(1);
    const double lo = b->footload[0]+b->footload[1];
    vec F[2] = {vec::Zero(),vec::Zero()}; const vec q[2] = {s0,s1};
    const double Tz[2] = {0.0,0.0};
    bool st[2];
    for(int side=0; side<2; ++side)
    {
        st[side] = t>0.6*T1/fw && b->footload[side]>0.05*N;
        F[side](2) = st[side] ? clamp(N-b->Fsup(2)-b->Fhand(2),0.0,N)*b->footload[side]/lo : 0.0;
    }
    feedforward(h,F,q,Tz,st);

    const double z = std::max(0.3,b->com(2)-0.5*(s0(2)+s1(2)));
    xi = b->com.head<2>() + b->vcom.head<2>()/std::sqrt(N/(b->M*(1.0+0.9*b->subm)*z)) + vec2(Fwf(0)/N,Fwf(1)/N);
    const vec2 off = xi-0.5*(s0+s1).head<2>();
    if(sph_>T1+(fw>1.5 ? 0.85 : 1.0)*T2 && lo>0.35*N && off.norm()<0.25 && std::min(b->seg[HB::FOOT_R].R(2,2),b->seg[HB::FOOT_L].R(2,2))>0.8
       && b->pos(2)>zp-0.12 && b->seg[HB::THORAX].R(2,2)>0.8)
    {
        head_ = b->heading();
        vcmd_.setZero();
        set_mode(STAND);
        zref_ = b->com(2);
        trise_ = t_;
        return;
    }
    if(t>8.0) set_mode(DOWN);
    // the water comes up meanwhile: up with it
    else if(waterdepth()>std::max(aft.lift,aft.deep+0.03)*b->H && b->strength>0.5) set_mode(FLOAT);
}

// ---------------------------------------------------------------------------------------------------------------
// swimming
// ---------------------------------------------------------------------------------------------------------------
void human_motor::stroke(double h)
{
    // the direction of the body: its long axis, lying; standing in the water its front
    const mat &R = b->seg[HB::THORAX].R;
    const vec ax = R.col(2)*(1.0-std::fabs(R(2,2))) + R.col(0)*std::max(0.0,R(2,2));
    const double hd = std::atan2(ax(1),ax(0));
    // (all the way round: always over the left, not to and fro)
    auto turn = [](double e) {return e<-2.4 ? -e : e;};
    const double er = turn(wrap(hwant-hd));
    const bool go = vwant.norm()>0.05;
    // turning to the left: the right arm sweeps more
    const double tu = clamp(K.turn*er - 0.3*b->om(2),-0.7,0.7)*(go ? 1.0 : 0.0);
    // about the long axis: the side that lies deeper pushes down
    const double ro = R.col(1)(2);                  // the left side up: positive
    const double rl = clamp(K.roll*ro,-0.4,0.4);
    sph_ += h*K.f;
    if(sph_>=1.0) sph_ -= 1.0;
    // the front down: hips, shoulders and trunk against the inclination
    const double ep = clamp(R(2,0)+0.7,-0.5,1.5);
    const double add[3] = {K.pitch[0]*ep,K.pitch[1]*ep,K.pitch[2]*ep};
    play(swimming,sph_,true,h,clamp(1.0+tu,0.2,1.5),clamp(1.0-tu,0.2,1.5),add);
    // rolling back: the trunk and the arms against each other
    pose(HB::SHO_R_P,qtl_(HB::SHO_R_P)-rl,150.0*b->M/75.0,h,16.0);
    pose(HB::SHO_L_P,qtl_(HB::SHO_L_P)+rl,150.0*b->M/75.0,h,16.0);
    b->tff.setZero();
    // on the back: the arms turn the body over about its long axis
    const double bk = b->seg[HB::PELVIS].R(2,0);
    const mat &Pp = b->seg[HB::PELVIS].R;
    // where the feet reach the ground: they push off, the knees drawn up
    const double low = go ? smooth((0.80-waterdepth()/b->H)/0.08) : 0.0;
    if(go && (Pp(2,2)>0.6 || (bk>0.1 && Pp(2,2)>0.3)))
    {
        // upright, also leant back: forward onto the water, towards the way
        const double s = b->M/75.0*b->H/1.75*(1.0+1.2*low), ho = std::atan2(Pp(1,0),Pp(0,0)), la = smooth((0.9-std::fabs(wrap(hwant-ho)))/0.5);
        const vec zt = vec(1.2*la*std::cos(ho),1.2*la*std::sin(ho),1.0-0.8*la).normalized(), w = b->seg[HB::PELVIS].w;
        vec T = 220.0*s*Pp.col(2).cross(zt) - 45.0*s*vec(w(0),w(1),0.0);
        T(2) = clamp(20.0*s*turn(wrap(hwant-ho)) - 12.0*s*w(2),-10.0*s,10.0*s);
        if(T.norm()>Us*s) T *= Us*s/T.norm();
        const double up = smooth((Pp(2,2)-(bk>0.1 ? 0.3 : 0.6))/0.2);
        b->Tsup = up*T;
        for(int l : {0,HB::HIP_L_P-HB::HIP_R_P})
        if(low*up>0.3)
        {
            pose(HB::HIP_R_P+l,0.7,150.0*b->M/75.0,h,12.0);
            pose(HB::KNEE_R+l,1.7,120.0*b->M/75.0,h,12.0);
        }
    }
    else if(bk>0.1)
    {
        const double s = b->M/75.0*b->H/1.75, sd = ro>=0.0 ? 1.0 : -1.0;
        const vec al = b->seg[HB::PELVIS].R.col(2);
        b->Tsup = (sd*0.6*Us*s*smooth((bk-0.1)/0.3) - 8.0*s*b->seg[HB::PELVIS].w.dot(al))*al;
    }
    else if(low>0.0)
    {
        // lying over the ground: a hand and a foot turn the body
        const double s = low*b->M/75.0*b->H/1.75;
        b->Tsup = vec(0.0,0.0,clamp(25.0*s*er - 10.0*s*b->om(2),-25.0*s,25.0*s));
    }
    if(!swim && waterdepth()>0.42*b->H) set_mode(FLOAT);
    else if(!swim && b->com(2)-zg(b->com(0),b->com(1))<0.75*b->leg) set_mode(DOWN);
}

// ---------------------------------------------------------------------------------------------------------------
// lying or floating: what next
// ---------------------------------------------------------------------------------------------------------------
void human_motor::down(double h)
{
    fall(h);
    if(swim) {set_mode(SWIM); return;}
    const double slow = b->vcom.norm();
    if(rise && b->strength>0.5 && waterdepth()>aft.stand*b->H) {set_mode(FLOAT); return;}
    if(rise && since()>0.6 && slow<0.8 && b->strength>0.5)
    {
        set_mode(GETUP);
        tstage_ = t_;
        // the heading of the body once it is upright: from the back the feet point ahead, from the front the head
        const mat &R = b->seg[HB::PELVIS].R;
        head_ = std::atan2(R(1,0)-R(2,0)*R(1,2),R(0,0)-R(2,0)*R(0,2));
    }
}

void human_motor::control(double h)
{
    senses(h);
    {
        // how careful: the part of the weight that the water carries, the push of the water against the length of the foot
        const double lost = std::max(1.0-Nf/(b->M*b->g),b->Fb(2)/(b->M*b->g)), e = std::hypot(Fwf(0),Fwf(1))/std::max(0.12*b->M*b->g,Nf);
        // on steep ground downhill or across, and uphill where it is steeper
        const vec gn = ground(b->com(0),b->com(1)).col(2);
        const double dn = vcmd_.norm()>0.1 ? gn.head<2>().dot(vcmd_)/(vcmd_.norm()*gn(2)) : 0.0, sl = steepness(gn);
        const double cs = std::max(smooth((dn-Nd0)/0.06),smooth((sl-Nd1)/0.08));
        br_ += h/(0.3+h)*(brace-br_);
        const double q = std::max(std::max(std::max(careful,cs),off_),std::max(smooth((lost-0.25)/0.25),smooth((e-0.05)/0.06)));
        cf_ += h/((q>cf_ ? 0.05 : 0.5)+h)*(q-cf_);
        const double *n = &N.T0, *w = (vwant.norm()>0.05 || vcmd_.norm()>0.2) ? &W.T0 : &S.T0, *pg = &P.T0, *qg = &Q.T0;
        if(mode_!=WALK) nat_ = 0.0;
        double *g = &G.T0;
        for(size_t k=0; k<sizeof(gait)/sizeof(double); ++k) {g[k] = n[k] + cf_*(w[k]-n[k]); g[k] += nat_*(qg[k]+even_*(pg[k]-qg[k])-g[k]);}
    }
    b->Fsup.setZero(); b->Tsup.setZero(); b->Fhand.setZero();
    b->tendon = mode_==RUN ? R.ten : 0.0;
    if(swim && (mode_==STAND || mode_==WALK || mode_==GETUP)) set_mode(waterdepth()>0.55*b->H ? FLOAT : SWIM);
    switch(mode_)
    {
        case STAND:
        case WALK: balance(h); break;
        case FALL: fall(h); break;
        case DOWN: down(h); break;
        case GETUP: getup(h); break;
        case SWIM: stroke(h); break;
        case FLOAT: lifted(h); break;
        case RUN: run(h); break;
        default: fall(h);
    }
    t_ += h;
}

// ---------------------------------------------------------------------------------------------------------------
// checkpoints
// ---------------------------------------------------------------------------------------------------------------
void human_motor::pack(std::vector<double> &v) const
{
    for(int n : {mode_,falls_,nstep_,stance_,settle_,stage_,int(step_),int(swim),int(rise),int(place_),int(fly_),int(adjust_),adjs_}) v.push_back(double(n));
    for(double x : {t_,tmode_,ts_,T_,trise_,head_,zref_,sph_,tstage_,vwant(0),vwant(1),hwant,tgf_(0),tgf_(1),Nf,margin,lean,xi(0),xi(1),vcmd_(0),vcmd_(1),tshift_,ds_,pitch0_,yaw0_,cf_,off_,toff_,vavg_,vint_,natv_,offn_,level_,Tst_,nat_,phs_,yw_,brace,br_,trip_,trun_,vtd_,ztd_,miss_,vup_,low_,vlat_,px_,edge_,mwf_(0),mwf_(1),toff2_[0],toff2_[1],pit_[0],pit_[1],Fpf_(0),Fpf_(1),Mpf_(0),Mpf_(1),shove_,lag_,aw_,calm_,even_,hip_l_,hip_y_}) v.push_back(x);
    for(int n=0; n<3; ++n) {v.push_back(from_(n)); v.push_back(to_(n)); v.push_back(Fwf(n)); v.push_back(lift_[0](n)); v.push_back(lift_[1](n));}
    for(int n=0; n<6; ++n) v.push_back(tacc_[n]);
    for(int k=0; k<human_body::NJ; ++k)
    {
        v.push_back(qtl_(k)); v.push_back(Ff_(k));
        v.push_back(b->qt(k)); v.push_back(b->qdt(k)); v.push_back(b->kp(k)); v.push_back(b->kd(k)); v.push_back(b->tff(k)); v.push_back(b->tau(k));
    }
    // what the senses take from the last sub-step of the body
    for(int n=0; n<3; ++n) {v.push_back(b->Fw(n)); v.push_back(b->Mw(n)); v.push_back(b->Fb(n));}
    v.push_back(b->subm); v.push_back(b->footload[0]); v.push_back(b->footload[1]);
}

void human_motor::unpack(const double *&v)
{
    int st, sw, ri, pl, fl, ad;
    for(int *n : {&mode_,&falls_,&nstep_,&stance_,&settle_,&stage_,&st,&sw,&ri,&pl,&fl,&ad,&adjs_}) *n = int(std::lround(*v++));
    step_ = st!=0; swim = sw!=0; rise = ri!=0; place_ = pl!=0; fly_ = fl!=0; adjust_ = ad!=0;
    for(double *x : {&t_,&tmode_,&ts_,&T_,&trise_,&head_,&zref_,&sph_,&tstage_,&vwant(0),&vwant(1),&hwant,&tgf_(0),&tgf_(1),&Nf,&margin,&lean,&xi(0),&xi(1),&vcmd_(0),&vcmd_(1),&tshift_,&ds_,&pitch0_,&yaw0_,&cf_,&off_,&toff_,&vavg_,&vint_,&natv_,&offn_,&level_,&Tst_,&nat_,&phs_,&yw_,&brace,&br_,&trip_,&trun_,&vtd_,&ztd_,&miss_,&vup_,&low_,&vlat_,&px_,&edge_,&mwf_(0),&mwf_(1),&toff2_[0],&toff2_[1],&pit_[0],&pit_[1],&Fpf_(0),&Fpf_(1),&Mpf_(0),&Mpf_(1),&shove_,&lag_,&aw_,&calm_,&even_,&hip_l_,&hip_y_}) *x = *v++;
    for(int n=0; n<3; ++n) {from_(n) = *v++; to_(n) = *v++; Fwf(n) = *v++; lift_[0](n) = *v++; lift_[1](n) = *v++;}
    for(int n=0; n<6; ++n) tacc_[n] = *v++;
    for(int k=0; k<human_body::NJ; ++k)
    {
        qtl_(k) = *v++; Ff_(k) = *v++;
        b->qt(k) = *v++; b->qdt(k) = *v++; b->kp(k) = *v++; b->kd(k) = *v++; b->tff(k) = *v++; b->tau(k) = *v++;
    }
    for(int n=0; n<3; ++n) {b->Fw(n) = *v++; b->Mw(n) = *v++; b->Fb(n) = *v++;}
    b->subm = *v++; b->footload[0] = *v++; b->footload[1] = *v++;
}
