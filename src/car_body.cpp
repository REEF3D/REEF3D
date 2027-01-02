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


#include"car_body.h"
#include<cmath>
#include<algorithm>

namespace
{
    inline double clamp(double x, double a, double b) {return std::max(a,std::min(b,x));}

    // a point of the hull in the ground: out by the side where that is nearer than up (the edge of a terrace, a high kerb)
    void side(const human_map &m, const car_body::vec &x, human_body::ground &G)
    {
        typedef car_body::vec vec;
        double up = (G.p-x).dot(G.n);
        if(G.dw<-1.0e-9 || up<0.03) return;
        const int i = m.ci(x(0)), j = m.cj(x(1));
        const double xl = m.x0+i*m.dx, yl = m.y0+j*m.dy;
        const double dl[4] = {x(0)-xl,xl+m.dx-x(0),x(1)-yl,yl+m.dy-x(1)};
        static const int di[4] = {-1,1,0,0}, dj[4] = {0,0,-1,1};
        for(int k=0; k<4; ++k)
        for(int r=1; r<=8; ++r)
        {
            const double d = dl[k]+(r-1)*(k<2 ? m.dx : m.dy);
            const int ii = i+r*di[k], jj = j+r*dj[k];
            if(d>=up || ii<0 || ii>=m.nx || jj<0 || jj>=m.ny) break;
            const double z = m.zg[m.id(ii,jj)];
            if(z>=x(2)) continue;
            up = d;
            G.dw = -d; G.nw = vec(di[k],dj[k],0.0); G.pw = x;
            G.p = vec(x(0),x(1),z); G.n = vec::UnitZ();
            break;
        }
    }
}

const char* car_body::name(int t)
{
    static const char *n[] = {"small","sedan","suv","van"};
    return n[t];
}

void car_body::setup(int t, double L_, double B_, double H_, double M_, double gc_, bool sealed_, double rho_, double g_)
{
    //                              L     B     H      M      gc    base  rw    tw    hood  waist front-share
    static const double T[NTYPE][11] = {{4.00,1.69,1.50,1050.0,0.155,2.50,0.30,0.185,0.95,0.92,0.60},
                                        {4.60,1.80,1.46,1450.0,0.150,2.70,0.315,0.205,0.92,0.93,0.57},
                                        {4.85,1.92,1.78,2100.0,0.215,2.85,0.37,0.255,1.12,1.12,0.54},
                                        {5.30,1.95,2.20,1950.0,0.180,3.10,0.34,0.215,1.15,1.20,0.56}};
    const double *q = T[t];
    type = t; rho = rho_; g = g_; sealed = sealed_;
    L = L_>0.0 ? L_ : q[0]; B = B_>0.0 ? B_ : q[1]; H = H_>0.0 ? H_ : q[2]; M = M_>0.0 ? M_ : q[3]; gc = gc_>0.0 ? gc_ : q[4];
    const double sl = L/q[0], sh = H/q[2];
    base = q[5]*sl; rw = std::min(q[6]*sh,0.45*H); tw = q[7]*B/q[1]; hood = q[8]*sh; waist = q[9]*sh;
    track = B-tw-0.04*B;
    front = 0.5*L-0.195*L;
    // the bonnet, the windscreen, the roof, the rear window
    if(t==VAN) {xh = 0.5*L-0.17*L; xs = 0.5*L-0.33*L; xr = -0.49*L; xb = -0.5*L;}
    else if(t==SEDAN) {xh = 0.5*L-0.28*L; xs = 0.5*L-0.45*L; xr = -0.5*L+0.31*L; xb = -0.5*L+0.13*L;}
    else {xh = 0.5*L-0.26*L; xs = 0.5*L-0.43*L; xr = -0.5*L+(t==SUV ? 0.07 : 0.12)*L; xb = -0.5*L+0.01*L;}
    cgx = front-base*(1.0-(share>0.0 ? share : q[10])); cgz = 0.37*H;
    cg = vec(cgx,0.0,cgz);

    // the doors: from behind the front wheel to the post in the middle, the rear one above the arch of the wheel
    door0 = std::min(xs+0.42,front-1.25*rw); door1 = 0.5*(xs+xr)-0.02*L; door2 = std::max(door1-0.95,front-base+0.2*rw);
    if(t==VAN) {door0 = std::min(xh-0.25,front-1.25*rw); door1 = xs-0.75; door2 = door1;}

    // about the centre of mass (measured cars: yaw about M (0.27 L)^2, pitch a little less, roll M (0.37 B)^2)
    I0 = vec(M*0.137*B*B,M*0.068*L*L,M*0.073*L*L).asDiagonal();

    // the wheels: springs that give 0.08 m under the weight (a model car has none)
    sag = sealed ? 0.01 : 0.08;
    kw = M*g/4.0/sag; dw = 2.0*0.35*std::sqrt(kw*M/4.0);

    // the columns that displace water
    col.clear();
    for(int z=0; z<NZONE; ++z) {zarea[z] = 0.0; zfloor[z] = 0.0;}
    const int nx = 24, ny = 10;
    for(int i=0; i<nx; ++i)
    for(int j=0; j<ny; ++j)
    {
        column c;
        c.x = ((i+0.5)/nx-0.5)*L; c.y = ((j+0.5)/ny-0.5)*B;
        c.a = L*B/(nx*ny); c.z1 = top(c.x); c.f = 1.0;
        if(sealed) {c.zone = CABIN; c.z0 = gc;}
        else if(c.x>front-rw-0.06) {c.zone = ENGINE; c.z0 = gc; c.f = 0.25; c.z1 = std::min(c.z1,0.9*hood);}
        else if(c.x>front-base-0.10*sl) {c.zone = CABIN; c.z0 = gc+0.02; c.a *= 0.80;}
        else {c.zone = BOOT; c.z0 = gc+0.17; c.a *= 0.88;}
        if(c.z1>c.z0) {col.push_back(c); zarea[c.zone] += c.a; zfloor[c.zone] = c.z0;}
    }
    if(!sealed)
    for(int k=0; k<4; ++k)
    {
        const vec x = wheel(k);
        for(double s : {-0.5,0.5})
        col.push_back({x(0)+s*rw,x(1),rw*tw,0.05*rw,1.6*rw,0.85,WHEELS});
    }

    pts.clear();
    for(double z : {gc+0.10*sh,0.85*waist})
    {
        for(double x : {-0.5,-0.25,0.0,0.25,0.5}) for(double y : {-0.5,0.5}) pts.push_back(vec(x*L,y*B,z));
        pts.push_back(vec(0.5*L,0.0,z)); pts.push_back(vec(-0.5*L,0.0,z));
    }
    for(double x : {xs,xr}) for(double y : {-0.4,0.4}) pts.push_back(vec(x,y*B,H));
    lam_.assign(3*(4+2*pts.size()),0.0);
}

double car_body::top(double x) const
{
    if(x>=xh) return hood*(1.0-0.22*(x-xh)/(0.5*L-xh));
    if(x>=xs) return hood+(H-hood)*(xh-x)/(xh-xs);
    if(x>=xr) return H;
    const double hb = type==VAN ? H : (type==SEDAN ? 1.06*waist : 1.02*waist);
    if(x>=xb) return hb+(H-hb)*(x-xb)/std::max(xr-xb,1.0e-6);
    return hb;
}

double car_body::cabin() const
{
    if(sealed || zarea[CABIN]<=0.0 || in[CABIN]<=0.0) return 0.0;
    // the level at which the columns of the cabin, narrower at the windows, hold it
    auto volume = [&](double h) {double V = 0.0; for(const column &c : col) if(c.zone==CABIN) V += c.a*c.f*std::min(h,c.z1-c.z0); return 0.92*V;};
    double a = 0.0, b = H;
    if(volume(b)<=1.02*in[CABIN]) return b;
    for(int n=0; n<24; ++n) {const double h = 0.5*(a+b); (volume(h)<in[CABIN] ? a : b) = h;}
    return 0.5*(a+b);
}

car_body::vec car_body::sit(int k) const
{
    const double x = type==VAN ? xs-0.20 : xs-(k<2 ? 0.30 : 1.15);
    return vec(x,(k%2==0 ? -0.21 : 0.21)*B,gc+(type==VAN ? 0.55 : 0.31+(k<2 ? 0.0 : 0.03)));
}

bool car_body::inside(const vec &x) const
{
    if(std::fabs(x(0))>0.5*L || std::fabs(x(1))>0.5*B) return false;
    if(x(2)>=gc) return x(2)<=top(x(0));
    if(x(2)<0.0) return false;
    for(int k=0; k<4; ++k)
    {
        const vec w0 = wheel(k);
        if(std::fabs(x(1)-w0(1))<0.5*tw && std::hypot(x(0)-w0(0),x(2)-rw)<rw) return true;
    }
    return false;
}

bool car_body::near(const vec &x, double r, double &d, vec &n, bool &roof) const
{
    const double dx = std::fabs(x(0))-0.5*L, dy = std::fabs(x(1))-0.5*B;
    roof = false;
    if(dx>r || dy>r || x(2)<-0.3) return false;
    const double zt = top(clamp(x(0),-0.5*L,0.5*L));
    if(x(2)>zt+r) return false;
    if(dx<0.0 && dy<0.0 && x(2)>zt-0.30 && zt-x(2)<-std::max(dx,dy)+0.05)
    {
        // on the bonnet or on the roof
        d = x(2)-zt; n = vec::UnitZ(); roof = true;
        return d<r;
    }
    const double sx = x(0)>0.0 ? 1.0 : -1.0, sy = x(1)>0.0 ? 1.0 : -1.0;
    if(dx>0.0 && dy>0.0) {d = std::hypot(dx,dy); n = vec(sx*dx/std::max(d,1.0e-9),sy*dy/std::max(d,1.0e-9),0.0);}
    else if(dx>dy) {d = dx; n = vec(sx,0.0,0.0);}
    else {d = dy; n = vec(0.0,sy,0.0);}
    return d<r;
}

void car_body::place(double x, double y, double heading, const human_map &m)
{
    const double c = std::cos(heading), s = std::sin(heading);
    double z[4];
    for(int k=0; k<4; ++k)
    {
        const vec q = wheel(k);
        z[k] = m.ground(x+c*q(0)-s*q(1),y+s*q(0)+c*q(1));
    }
    const double pitch = -std::atan((0.5*(z[0]+z[1])-0.5*(z[2]+z[3]))/base), rl = std::atan((0.5*(z[1]+z[3])-0.5*(z[0]+z[2]))/track);
    quat = Eigen::AngleAxisd(heading,vec::UnitZ())*Eigen::AngleAxisd(pitch,vec::UnitY())*Eigen::AngleAxisd(rl,vec::UnitX());
    R = quat.toRotationMatrix();
    // (the reference point is above the middle of the wheels, not of the car)
    const double zm = 0.25*(z[0]+z[1]+z[2]+z[3])-R(2,0)*(front-0.5*base);
    com = vec(x,y,zm)+R*cg;
    v.setZero(); om.setZero();
}

// -----------------------------------------------------------------------------------------------------------------
// the mass and the forces of a sub-step: A v = b, the drag, the added mass and the damping implicit
// -----------------------------------------------------------------------------------------------------------------
void car_body::assemble(double h)
{
    const mat Iw = R*I0*R.transpose();
    vec F(0.0,0.0,-M*g), T = -om.cross(Iw*om);

    double wetarea = 0.0;
    double out[NZONE] = {0.0,0.0,0.0,0.0};
    Fb.setZero(); sub = 0.0; depth = 0.0;
    double area = 0.0;
    if(w.wet)
    {
        const vec p0 = world(vec::Zero());
        depth = std::max(0.0,level(p0(0),p0(1))-p0(2));
        for(const column &c : col)
        {
            const vec a = world(vec(c.x,c.y,c.z0)), b = world(vec(c.x,c.y,c.z1));
            area += c.a*c.f;
            const double fa = level(a(0),a(1))-a(2), fb = level(b(0),b(1))-b(2);
            if(fa<=0.0 && fb<=0.0) continue;
            double s0 = 0.0, s1 = 1.0;
            if(fa<0.0) s0 = fa/(fa-fb); else if(fb<0.0) s1 = fa/(fa-fb);
            const double V = c.a*c.f*(c.z1-c.z0)*(s1-s0);
            const vec x = a+0.5*(s0+s1)*(b-a);
            const vec f(measured ? 0.0 : -rho*g*V*w.sx,measured ? 0.0 : -rho*g*V*w.sy,rho*g*V);
            F += f; T += (x-com).cross(f); Fb += f; sub += V;
            out[c.zone] += V;
            wetarea += c.a*c.f;
        }
    }
    // the water that has come in: its weight, and more of it through the gaps
    double inm = 0.0;
    for(int z : {CABIN,BOOT})
    if(!sealed && zarea[z]>0.0)
    {
        const double Az = 0.92*zarea[z], ho = out[z]/zarea[z], hi = in[z]/Az, dh = ho-hi;
        double Q = (z==CABIN ? 1.0 : 0.1)*leak*0.6*std::sqrt(2.0*g*std::fabs(dh));
        double open = 0.0;
        // through an open door, and over the edge of an open window
        if(z==CABIN)
        for(int k=0; k<4; ++k)
        {
            const double hm = std::max(ho,hi);
            if(door[k]>0.2) open += 0.6*0.6*hm*std::sqrt(2.0*g*std::fabs(dh));
            if(window[k]>0.5) open += 0.6*0.7*std::max(0.0,hm-(waist-zfloor[z]))*std::sqrt(2.0*g*std::fabs(dh));
        }
        if(open>0.0) Q += open;
        in[z] = std::max(0.0,in[z]+(dh>0.0 ? 1.0 : -1.0)*std::min(h*Q,std::fabs(dh)*Az));
        inm += rho*in[z];
        const vec x = world(vec(z==CABIN ? 0.5*(front-rw+front-base) : -0.40*L,0.0,zfloor[z]+0.5*hi)), f(0.0,0.0,-rho*g*in[z]);
        F += f; T += (x-com).cross(f);
    }

    for(int k=0; k<4; ++k)
    if(seat[k]>0.0)
    {
        const vec f(0.0,0.0,-seat[k]*g);
        inm += seat[k];
        F += f; T += (world(sit(k))-com).cross(f);
    }

    A.setZero();
    for(int c=0; c<3; ++c) A(c,c) = M+inm;
    A.block<3,3>(3,3) = Iw;
    // heave, roll and pitch of a hull in the water: the water below it moves along, and the waves take energy
    const double wet = area>0.0 ? wetarea/area : 0.0;
    const double ma = 0.20*rho*L*B*wet, da = 0.25*2.0*std::sqrt(rho*g*0.6*L*B*(M+ma))*wet;
    A(2,2) += ma+h*da;
    const vec ex = R.col(0), ey = R.col(1);
    A.block<3,3>(3,3) += (ma+h*da)*(B*B/12.0*ex*ex.transpose()+L*L/12.0*ey*ey.transpose());
    vec6 b;
    b.head<3>() = (M+inm)*v; b.tail<3>() = Iw*om;
    b(2) += ma*v(2);
    b.tail<3>() += ma*(B*B/12.0*ex*ex.dot(om)+L*L/12.0*ey*ey.dot(om));

    Fd.setZero();
    if(measured)
    {
        // the force of the last step holds the inertia of the water around the car and of the water in its place (which the
        // body does not have): both given back with the acceleration of that step, and the one around taken along now.
        // (0.9: the water in its place follows a little less than the car moves)
        for(int c=0; c<2; ++c) {A(c,c) += Cm; b(c) += Cm*(v(c)+1.8*h*dvp(c));}
        A(5,5) += Cz; b(5) += Cz*(om(2)+1.8*h*dwp);
        // and the push gets less as the car takes the speed of the water: none at that speed
        for(int c=0; c<2; ++c) {A(c,c) += h*Kd; b(c) += h*Kd*v0_(c);}
        A(5,5) += h*Kd*L*L/12.0; b(5) += h*Kd*L*L/12.0*om0_(2);
        F += Fm; T += Tm;
        Fd = Fm;
    }
    else if(w.wet)
    {
        const vec p0 = world(vec::Zero());
        const double hw = clamp(depth-0.35*gc,0.0,0.9*H);
        const vec ur(w.u(0)-v(0),w.u(1)-v(1),0.0);
        const double U = ur.norm(), hd = heading();
        if(hw>0.0 && U>1.0e-6)
        {
            const double cs = std::fabs(ur(0)*std::cos(hd)+ur(1)*std::sin(hd))/U, sn = std::sqrt(std::max(0.0,1.0-cs*cs));
            const double k = 0.5*rho*cd*hw*(cs*B+sn*L)*U;
            for(int c=0; c<2; ++c) {A(c,c) += h*k; b(c) += h*k*w.u(c);}
            Fd = k*ur;
            const vec x(p0(0),p0(1),p0(2)+0.35*gc+0.5*hw);
            // (the moment of the force in the height; the yaw is only damped)
            T += (x-com).cross(Fd)-vec(0.0,0.0,((x-com).cross(Fd))(2));
            A(5,5) += h*k*L*L/12.0;
        }
    }
    F += Fp; T += Tp;
    b.head<3>() += h*F; b.tail<3>() += h*T;
    llt.compute(A);
    vn = llt.solve(b);
}

void car_body::begin()
{
    v0_ = v; om0_ = om; bump = 0.0; Fwheels.setZero();
    for(double &x : load) x = 0.0;
}

void car_body::finish(double dt)
{
    const double lim = 20.0;
    dvp = (v-v0_)/dt; dvp(2) = 0.0;
    if(dvp.norm()>lim) dvp *= lim/dvp.norm();
    dwp = clamp((om(2)-om0_(2))/dt,-lim,lim);
    Fwheels /= dt; for(double &x : load) x /= dt;
    slid += v.head<2>().norm()*dt;
}

// -----------------------------------------------------------------------------------------------------------------
// a sub-step of all cars: the contacts by projected Gauss-Seidel
// -----------------------------------------------------------------------------------------------------------------
void car_body::step(std::vector<car_body*> &C, const human_map &m, double h)
{
    static thread_local std::vector<hit> H;
    H.clear();
    const int N = int(C.size());

    auto basis = [](hit &q)
    {
        const vec a = std::fabs(q.n(2))>0.7 ? vec(vec::UnitY()) : vec(vec::UnitZ());
        q.t1 = q.n.cross(a).normalized(); q.t2 = q.n.cross(q.t1);
    };

    for(int c=0; c<N; ++c)
    {
        car_body &b = *C[c];
        b.assemble(h);
        human_body::ground G;
        for(int k=0; k<4; ++k)
        {
            const vec x = b.world(b.wheel(k));
            m.contact(vec(x(0),x(1),x(2)+0.05),G);
            const double phi = (x-G.p).dot(G.n);
            // the spring: b.sag of travel under the weight, unloaded by as much
            if(phi>b.sag || b.R(2,2)<0.2) {for(int d=0; d<3; ++d) b.lam_[3*k+d] = 0.0; continue;}
            hit q; q.a = c; q.b = -1; q.id = k; q.wheel = true; q.x = x; q.n = G.n;
            q.phi = phi-b.sag; q.k = b.kw; q.d = b.dw; q.mu = b.mu;
            vec e = b.R.col(0);
            if(k<2) e = std::cos(b.steer)*b.R.col(0)+std::sin(b.steer)*b.R.col(1);
            q.t1 = (e-e.dot(q.n)*q.n).normalized(); q.t2 = q.n.cross(q.t1);
            q.lim1 = b.locked ? -1.0 : 0.25*b.fdrive+0.015*b.M*b.g/4.0; q.v1 = b.locked ? 0.0 : b.vdrive;
            for(int d=0; d<3; ++d) q.lam[d] = b.lam_[3*k+d];
            H.push_back(q);
        }
        for(size_t p=0; p<b.pts.size(); ++p)
        {
            const vec x = b.world(b.pts[p]);
            m.contact(x,G);
            side(m,x,G);
            const double pg = (x-G.p).dot(G.n), pw = G.dw+(x-G.pw).dot(G.nw);
            for(int s=0; s<2; ++s)
            {
                const int id = 4+2*int(p)+s;
                if((s==0 ? pg : pw)>0.01) {for(int d=0; d<3; ++d) b.lam_[3*id+d] = 0.0; continue;}
                hit q; q.a = c; q.b = -1; q.id = id; q.wheel = false; q.x = x; q.n = s==0 ? G.n : G.nw;
                q.phi = s==0 ? pg : pw; q.k = 4.0e5*b.M/1200.0; q.d = 2.0e4*b.M/1200.0; q.mu = 0.35; q.lim1 = -1.0; q.v1 = 0.0;
                basis(q);
                for(int d=0; d<3; ++d) q.lam[d] = b.lam_[3*id+d];
                H.push_back(q);
            }
        }
        // the corners of walls that stand into its side
        {
            const vec p0 = b.world(vec::Zero());
            const double r0 = b.radius();
            for(int j=m.cj(p0(1)-r0); j<=m.cj(p0(1)+r0); ++j)
            for(int i=m.ci(p0(0)-r0); i<=m.ci(p0(0)+r0); ++i)
            {
                const double zt = m.zg[m.id(i,j)], zl = p0(2)+human_map::hstep;
                if(zt<zl+0.1) continue;
                for(int e=0; e<4; ++e)
                {
                    const int di = e%2==0 ? -1 : 1, dj = e<2 ? -1 : 1;
                    if(i+di<0 || i+di>=m.nx || j+dj<0 || j+dj>=m.ny || m.zg[m.id(i+di,j)]>zl || m.zg[m.id(i,j+dj)]>zl) continue;
                    const vec x(m.x0+(i+(di+1)/2)*m.dx,m.y0+(j+(dj+1)/2)*m.dy,std::min(zt,b.com(2)));
                    vec l = b.local(x); l(2) = 0.4*b.hood;
                    double d; vec n; bool roof;
                    if(!b.near(l,0.01,d,n,roof) || roof) continue;
                    hit q; q.a = c; q.b = -1; q.id = -1; q.wheel = false; q.x = x; q.n = -(b.R*n); q.n(2) = 0.0; q.n.normalize();
                    q.phi = d; q.k = 4.0e5*b.M/1200.0; q.d = 2.0e4*b.M/1200.0; q.mu = 0.35; q.lim1 = -1.0; q.v1 = 0.0;
                    basis(q);
                    for(int k=0; k<3; ++k) q.lam[k] = 0.0;
                    H.push_back(q);
                }
            }
        }
        // against the others
        for(int o=0; o<N; ++o)
        if(o!=c && (C[o]->com-b.com).head<2>().norm()<C[o]->radius()+b.radius()+0.1)
        for(const vec &pt : b.pts)
        {
            const vec x = b.world(pt);
            double d; vec n; bool roof;
            if(!C[o]->near(C[o]->local(x),0.01,d,n,roof)) continue;
            hit q; q.a = c; q.b = o; q.id = -1; q.wheel = false; q.x = x; q.n = C[o]->R*n;
            q.phi = d; q.k = 4.0e5*b.M/1200.0; q.d = 2.0e4*b.M/1200.0; q.mu = 0.3; q.lim1 = -1.0; q.v1 = 0.0;
            basis(q);
            for(int e=0; e<3; ++e) q.lam[e] = 0.0;
            H.push_back(q);
        }
    }

    // rows: J of the bodies, A^-1 J^T, the diagonal
    struct row {vec6 Ja, Jb, Ya, Yb; double g, bias, reg;};
    static thread_local std::vector<row> Rw;
    Rw.resize(3*H.size());
    for(size_t q=0; q<H.size(); ++q)
    {
        const hit &c = H[q];
        for(int d=0; d<3; ++d)
        {
            row &r = Rw[3*q+d];
            const vec &e = d==0 ? c.n : (d==1 ? c.t1 : c.t2);
            r.Ja.head<3>() = e; r.Ja.tail<3>() = (c.x-C[c.a]->com).cross(e);
            r.Ya = C[c.a]->llt.solve(r.Ja);
            r.g = r.Ja.dot(r.Ya);
            if(c.b>=0)
            {
                r.Jb.head<3>() = -e; r.Jb.tail<3>() = -(c.x-C[c.b]->com).cross(e);
                r.Yb = C[c.b]->llt.solve(r.Jb);
                r.g += r.Jb.dot(r.Yb);
            }
            if(d==0)
            {
                r.reg = 1.0/(h*(h*c.k+c.d));
                r.bias = c.phi>0.0 ? c.phi/h : c.phi*c.k/(h*c.k+c.d);
            }
            else {r.reg = 0.0; r.bias = d==1 ? -c.v1 : 0.0;}
            if(c.lam[d]!=0.0)
            {
                C[c.a]->vn += r.Ya*c.lam[d];
                if(c.b>=0) C[c.b]->vn += r.Yb*c.lam[d];
            }
        }
    }
    for(int it=0; it<40; ++it)
    {
        double ch = 0.0;
        for(size_t q=0; q<H.size(); ++q)
        {
            hit &c = H[q];
            auto want = [&](int d)
            {
                const row &r = Rw[3*q+d];
                double u = r.Ja.dot(C[c.a]->vn);
                if(c.b>=0) u += r.Jb.dot(C[c.b]->vn);
                return c.lam[d]-(u+r.bias+r.reg*c.lam[d])/(r.g+r.reg);
            };
            auto give = [&](int d, double l)
            {
                const row &r = Rw[3*q+d];
                const double dl = l-c.lam[d];
                if(dl==0.0) return;
                C[c.a]->vn += r.Ya*dl; if(c.b>=0) C[c.b]->vn += r.Yb*dl;
                c.lam[d] = l;
                ch = std::max(ch,std::fabs(dl)*r.g);
            };
            give(0,std::max(0.0,want(0)));
            const double N0 = c.mu*c.lam[0];
            double l1 = want(1), l2 = want(2);
            if(c.lim1>=0.0)
            {
                // a wheel that rolls: along it as much as the engine or the brakes give, the grip that is left across
                const double m1 = std::min(N0,h*c.lim1);
                l1 = clamp(l1,-m1,m1);
                const double s = std::sqrt(std::max(0.0,N0*N0-l1*l1));
                l2 = clamp(l2,-s,s);
            }
            else
            {
                const double T = std::hypot(l1,l2);
                if(T>N0) {l1 *= N0/T; l2 *= N0/T;}
            }
            give(1,l1); give(2,l2);
        }
        if(ch<1.0e-6) break;
    }

    for(const hit &c : H)
    {
        car_body &b = *C[c.a];
        const vec J = c.n*c.lam[0]+c.t1*c.lam[1]+c.t2*c.lam[2];
        if(c.id>=0) for(int d=0; d<3; ++d) b.lam_[3*c.id+d] = c.lam[d];
        if(c.wheel) {b.Fwheels += J; b.load[c.id] += c.lam[0];}
        else {b.bump = std::max(b.bump,J.norm()/h); if(c.b>=0) C[c.b]->bump = std::max(C[c.b]->bump,J.norm()/h);}
    }
    for(car_body *b : C)
    {
        b->v = b->vn.head<3>(); b->om = b->vn.tail<3>();
        b->com += h*b->v;
        const vec a = h*b->om; const double n = a.norm();
        if(n>1.0e-14) b->quat = Eigen::Quaterniond(Eigen::AngleAxisd(n,a/n))*b->quat;
        b->quat.normalize();
        b->R = b->quat.toRotationMatrix();
        for(int k=0; k<4; ++k)
        if(!b->locked) b->roll[k] += h*b->v.dot(b->R.col(0))/b->rw;
    }
}

void car_body::pack(std::vector<double> &s) const
{
    for(int c=0; c<3; ++c) {s.push_back(com(c)); s.push_back(v(c)); s.push_back(om(c)); s.push_back(Fm(c)); s.push_back(Tm(c)); s.push_back(dvp(c)); s.push_back(Fp(c)); s.push_back(Tp(c)); s.push_back(w.u(c));}
    for(double x : {quat.w(),quat.x(),quat.y(),quat.z(),in[0],in[1],in[2],in[3],Cm,Cz,Kd,dwp,double(w.wet),w.z0,w.sx,w.sy,double(locked),vdrive,fdrive,steer,slid,depth,sub,bump,roll[0],roll[1],roll[2],roll[3]}) s.push_back(x);
    for(int k=0; k<4; ++k) {s.push_back(load[k]); s.push_back(seat[k]); s.push_back(door[k]); s.push_back(window[k]);}
    s.insert(s.end(),lam_.begin(),lam_.end());
}

void car_body::unpack(const double *&s)
{
    for(int c=0; c<3; ++c) {com(c) = *s++; v(c) = *s++; om(c) = *s++; Fm(c) = *s++; Tm(c) = *s++; dvp(c) = *s++; Fp(c) = *s++; Tp(c) = *s++; w.u(c) = *s++;}
    quat.w() = *s++; quat.x() = *s++; quat.y() = *s++; quat.z() = *s++;
    for(double &x : in) x = *s++;
    Cm = *s++; Cz = *s++; Kd = *s++; dwp = *s++; w.wet = *s++>0.5; w.z0 = *s++; w.sx = *s++; w.sy = *s++; locked = *s++>0.5;
    for(double *x : {&vdrive,&fdrive,&steer,&slid,&depth,&sub,&bump,&roll[0],&roll[1],&roll[2],&roll[3]}) *x = *s++;
    for(int k=0; k<4; ++k) {load[k] = *s++; seat[k] = *s++; door[k] = *s++; window[k] = *s++;}
    for(double &x : lam_) x = *s++;
    R = quat.toRotationMatrix();
}
