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


#include"car_driver.h"
#include<cmath>
#include<queue>
#include<algorithm>

namespace
{
    inline double clamp(double x, double a, double b) {return std::max(a,std::min(b,x));}
}

void car_driver::setup(car_body *body, const human_map *map)
{
    b = body; g = map;
    sub_ = std::max(1,int(std::ceil(0.5/std::min(g->dx,g->dy)-1.0e-9)));
    rx_ = (g->nx+sub_-1)/sub_; ry_ = (g->ny+sub_-1)/sub_;
    const size_t n = size_t(rx_)*ry_;
    shut0_.assign(n,0); h_.assign(n,0.0f); T_.assign(n,1.0e20f); to_.assign(n,-1);

    // steps higher than a low kerb: no way for wheels; and none within half the width of the car
    std::vector<vec2> edge;
    for(int j=0; j<g->ny; ++j)
    for(int i=0; i<g->nx; ++i)
    {
        const double z = g->zg[g->id(i,j)], x = g->x0+(i+0.5)*g->dx, y = g->y0+(j+0.5)*g->dy;
        if(i+1<g->nx && std::fabs(g->zg[g->id(i+1,j)]-z)>std::max(0.14,0.25*g->dx)) edge.push_back(vec2(x+0.5*g->dx,y));
        if(j+1<g->ny && std::fabs(g->zg[g->id(i,j+1)]-z)>std::max(0.14,0.25*g->dy)) edge.push_back(vec2(x,y+0.5*g->dy));
        if((i==0 && !g->open[0]) || (i==g->nx-1 && !g->open[1])) edge.push_back(vec2(i==0 ? g->x0 : g->x0+g->nx*g->dx,y));
        if((j==0 && !g->open[2]) || (j==g->ny-1 && !g->open[3])) edge.push_back(vec2(x,j==0 ? g->y0 : g->y0+g->ny*g->dy));
    }
    const double R = 0.5*b->B+0.30;
    const double ddx = sub_*g->dx, ddy = sub_*g->dy;
    for(const vec2 &e : edge)
    {
        const int ic = int((e(0)-g->x0)/ddx), jc = int((e(1)-g->y0)/ddy), mi = int(R/ddx)+1, mj = int(R/ddy)+1;
        for(int j=std::max(0,jc-mj); j<=std::min(ry_-1,jc+mj); ++j)
        for(int i=std::max(0,ic-mi); i<=std::min(rx_-1,ic+mi); ++i)
        if((rc(j*rx_+i)-e).norm()<R) shut0_[size_t(j)*rx_+i] = 1;
    }
}

int car_driver::rid(double x, double y) const
{
    return (g->cj(y)/sub_)*rx_ + g->ci(x)/sub_;
}

car_driver::vec2 car_driver::rc(int c) const
{
    return vec2(g->x0+((c%rx_)+0.5)*sub_*g->dx,g->y0+((c/rx_)+0.5)*sub_*g->dy);
}

void car_driver::look()
{
    const vec2 x = b->com.head<2>();
    const double ze = b->world(car_body::vec(0.0,0.0,1.2))(2);
    const int R = int(sight/(sub_*std::min(g->dx,g->dy)))+1, c0 = rid(x(0),x(1)), i0 = c0%rx_, j0 = c0/rx_;
    for(int j=std::max(0,j0-R); j<=std::min(ry_-1,j0+R); ++j)
    for(int i=std::max(0,i0-R); i<=std::min(rx_-1,i0+R); ++i)
    {
        const int c = j*rx_+i;
        const vec2 q = rc(c), r = q-x;
        const double L = r.norm();
        if(L>sight) continue;
        const double h = g->depth(g->at(q(0),q(1)));
        if(std::fabs(h-h_[c])<0.02) continue;
        // hidden behind a wall
        bool seen = true;
        for(double s=1.0; s<L && seen; s+=0.5) seen = g->zg[g->at(x(0)+s/L*r(0),x(1)+s/L*r(1))]<ze;
        if(seen) h_[c] = float(h);
    }
}

void car_driver::route(bool through)
{
    typedef std::pair<float,int> node;
    std::priority_queue<node,std::vector<node>,std::greater<node>> Q;
    const size_t n = size_t(rx_)*ry_;
    std::fill(T_.begin(),T_.end(),1.0e20f);
    std::fill(to_.begin(),to_.end(),-1);

    std::vector<char> shut = shut0_;
    for(size_t c=0; c<n; ++c) if(h_[c]>dare && !through) shut[c] = 1;
    const double R = 0.5*b->B+0.25;
    for(const box &k : cars)
    {
        // those that stand
        if(k.v.norm()>0.5) continue;
        const double E = std::hypot(k.a,k.b)+R;
        const int c0 = rid(k.x(0)-E,k.x(1)-E), c1 = rid(k.x(0)+E,k.x(1)+E);
        for(int j=c0/rx_; j<=c1/rx_; ++j)
        for(int i=c0%rx_; i<=c1%rx_; ++i)
        {
            const vec2 r = rc(j*rx_+i)-k.x;
            const double dx = std::max(0.0,std::fabs(k.c*r(0)+k.s*r(1))-k.a), dy = std::max(0.0,std::fabs(-k.s*r(0)+k.c*r(1))-k.b);
            if(std::hypot(dx,dy)<R) shut[size_t(j)*rx_+i] = 1;
        }
    }

    for(size_t c=0; c<n; ++c)
    if((rc(int(c))-goal).norm()<2.0 && !shut[c]) {T_[c] = 0.0f; Q.push(node(0.0f,int(c)));}

    static const int di[8] = {1,-1,0,0,1,1,-1,-1}, dj[8] = {0,0,1,-1,1,-1,1,-1};
    while(!Q.empty())
    {
        const node N = Q.top(); Q.pop();
        const int c = N.second;
        if(N.first>T_[c]) continue;
        const int i = c%rx_, j = c/rx_;
        for(int k=0; k<8; ++k)
        {
            const int ii = i+di[k], jj = j+dj[k];
            if(ii<0 || ii>=rx_ || jj<0 || jj>=ry_) continue;
            const int a = jj*rx_+ii;
            // (he may be where there is no room: out of there)
            const double w = shut[a] ? 40.0 : 1.0+6.0*h_[a]/std::max(dare,0.05);
            if(shut[a] && (rc(a)-b->com.head<2>()).norm()>3.0) continue;
            const float T = float(T_[c]+w*std::hypot(di[k]*sub_*g->dx,dj[k]*sub_*g->dy));
            if(T<T_[a]) {T_[a] = T; to_[a] = c; Q.push(node(T,a));}
        }
    }
}

void car_driver::decide(double t)
{
    if(t<tnext_-1.0e-9) return;
    tnext_ = t+0.1;

    const vec2 e(b->R(0,0),b->R(1,0)), f(-e(1),e(0));
    const vec2 nose = b->world(car_body::vec(0.5*b->L,0.0,0.0)).head<2>();
    const vec2 axle = b->world(car_body::vec(b->front-b->base,0.0,0.0)).head<2>();
    const double V = b->v.head<2>().dot(e.normalized());

    auto halt = [&](int a) {act_ = a; b->locked = std::fabs(V)<0.3 || a==STALLED; b->vdrive = 0.0; b->fdrive = 6.0*b->M;};

    if(act_==STALLED || act_==THERE || act_==EMPTY) return;
    if(t<start) {halt(WAITING); return;}

    // the water at the front: the intake (the level around the car; where it is not known, that of the map)
    const car_body::vec x3 = b->world(car_body::vec(0.5*b->L,0.0,0.0));
    const vec2 q = nose+0.3*e;
    if((b->w.wet ? b->level(x3(0),x3(1))-x3(2) : g->depth(g->at(q(0),q(1))))>stall) {halt(STALLED); return;}

    if((nose-goal).norm()<2.5 || (b->com.head<2>()-goal).norm()<1.5) {halt(THERE); b->locked = true; return;}

    if(t>=troute_) 
    {
        look();
        route(false);
        troute_ = t+1.0;
        shore_ = T_[rid(b->com(0),b->com(1))]>=1.0e19f;
        if(shore_) route(true);
    }
    int c = rid(b->com(0),b->com(1));
    if(T_[c]>=1.0e19f) {halt(WATER); return;}

    // the point of the way ahead
    const double Ld = clamp(1.0*std::fabs(V)+3.0,3.5,9.0);
    // (as far as the straight line to it has room)
    for(int n=0, a=to_[c]; n<200 && a>=0; ++n, a=to_[a])
    {
        const vec2 r = rc(a)-axle;
        const double s = r.norm();
        bool room = true;
        if(s>2.5) for(double u=1.0; u<s && room; u+=0.4) {const vec2 x = axle+u/s*r; room = !shut0_[rid(x(0),x(1))];}
        if(!room) break;
        c = a;
        if(s>Ld) break;
    }
    const vec2 r = rc(c)-axle;
    const double al = std::atan2(r.dot(f),r.dot(e)), D = std::max(1.0,r.norm());

    // several moves: back with the wheel the other way, until the place is in front or there is no more room
    auto gap = [&](double dir, bool all)
    {
        // free length ahead (dir 1) or behind (-1) in the width of the car
        double L = 30.0;
        const double h0 = 0.5*b->L;
        const vec2 m = b->world(car_body::vec::Zero()).head<2>();
        if(all)
        for(const vec2 &x : people)
        {
            const vec2 d = x-m; const double u = dir*d.dot(e);
            if(u>0.0 && std::fabs(d.dot(f))<0.5*b->B+0.5) L = std::min(L,std::max(0.0,u-h0-0.6));
        }
        for(const box &k : cars)
        {
            const vec2 d = k.x-m; const double u = dir*d.dot(e);
            const double hu = std::fabs(k.c*e(0)+k.s*e(1))*k.a+std::fabs(-k.s*e(0)+k.c*e(1))*k.b, hv = std::fabs(k.c*f(0)+k.s*f(1))*k.a+std::fabs(-k.s*f(0)+k.c*f(1))*k.b;
            if(u>0.0 && std::fabs(d.dot(f))<0.5*b->B+hv+0.1) L = std::min(L,std::max(0.0,u-h0-hu-0.6));
        }
        for(double u=0.3; u<std::min(L,12.0); u+=0.3)
        for(double o : {-0.45,0.0,0.45})
        {
            const vec2 x = m+dir*(h0+u)*e+o*b->B*f;
            if(!g->inside(x(0),x(1)) ? g->closed(x(0),x(1)) : (g->ground(x(0),x(1))>b->world(car_body::vec::Zero())(2)+0.30+0.25*u || g->depth(g->at(x(0),x(1)))>dare)) {L = std::min(L,std::max(0.0,u-0.6)); break;}
        }
        return L;
    };
    const double ga = gap(1.0,true), gb = gap(-1.0,true);
    // (he waits for people; before a wall or a car he goes back after a moment)
    if(std::fabs(V)>0.2 || gap(1.0,false)>0.5) tstop_ = t;
    if(!back_ && t-tback_>1.0 && (std::fabs(al)>1.9 || (t-tstop_>1.5 && !shore_)) && gb>1.0 && std::fabs(V)<1.5) {back_ = true; tback_ = t;}
    if(back_ && ((std::fabs(al)<0.35 && ga>4.0) || gb<0.3 || t-tback_>4.0)) {back_ = false; tback_ = t;}

    if(shore_ && ga<0.8) {halt(WATER); return;}
    act_ = DRIVING;
    b->locked = false;
    double v = std::min(speed,std::sqrt(2.0*3.0*(back_ ? gb : ga)));
    // into water at a walking pace
    for(double u=0.0; u<0.5*V*V/3.0+3.0; u+=0.5)
    {
        const vec2 x = nose+u*e;
        if(g->depth(g->at(x(0),x(1)))>0.08) {v = std::min(v,std::sqrt(4.0+2.0*3.0*u)); break;}
    }
    if(back_) v = -std::min(v,1.5);
    else
    {
        v = std::min(v,std::sqrt(2.0*D/(2.0*std::fabs(std::sin(al))+0.02)));
        if(std::fabs(al)>1.0) v = std::min(v,2.0);
        // in time before the place
        v = std::min(v,std::sqrt(2.0*2.0*std::max(0.1,double(T_[rid(b->com(0),b->com(1))])-1.0)));
    }
    const double st = back_ ? (al>0.0 ? -0.6 : 0.6) : (std::fabs(al)>1.57 ? std::copysign(0.6,al) : std::atan(2.0*b->base*std::sin(al)/D));
    b->steer += clamp(clamp(st,-0.6,0.6)-b->steer,-0.08,0.08);
    // (gently off, hard on the brake)
    const bool brake = std::fabs(v)<std::fabs(V) || v*V<0.0;
    b->vdrive = v;
    b->fdrive = (brake ? 6.0 : 2.5)*b->M;
}

void car_driver::pack(std::vector<double> &v) const
{
    for(double x : {double(act_),tnext_,troute_,double(back_),tback_,double(shore_),tstop_}) v.push_back(x);
    for(size_t c=0; c<h_.size(); ++c) {v.push_back(h_[c]); v.push_back(T_[c]); v.push_back(to_[c]);}
}

void car_driver::unpack(const double *&v)
{
    act_ = int(std::lround(*v++)); tnext_ = *v++; troute_ = *v++; back_ = *v++>0.5; tback_ = *v++; shore_ = *v++>0.5; tstop_ = *v++;
    for(size_t c=0; c<h_.size(); ++c) {h_[c] = float(*v++); T_[c] = float(*v++); to_[c] = int(std::lround(*v++));}
}
