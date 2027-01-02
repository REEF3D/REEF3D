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

#include"human_brain.h"
#include<cmath>
#include<queue>
#include<algorithm>

namespace
{
    const double pi = 3.14159265358979323846;
    inline double clamp(double x, double a, double b) {return std::max(a,std::min(b,x));}
}

const char* human_brain::name(int a)
{
    static const char *n[] = {"waiting","standing","going","bracing","swimming","down","arrived","gone"};
    return n[a];
}

void human_brain::setup(const human_body *body, const human_motor *motor, const human_map *map)
{
    b = body; m = motor; g = map;

    sub_ = std::max(1,int(std::ceil(0.5/std::min(g->dx,g->slab ? g->dx : g->dy)-1.0e-9)));
    // at most 1.5e5 cells: the way is found again every second
    while(double(g->nx/sub_+1)*double(g->ny/sub_+1)>1.5e5) ++sub_;
    rx_ = (g->nx+sub_-1)/sub_;
    ry_ = (g->ny+sub_-1)/sub_;
    dr_ = sub_*g->dx;

    const size_t n = size_t(rx_)*size_t(ry_);
    rz_.assign(n,0.0f); rs_.assign(n,0); near_.assign(n,0);
    kh_.assign(n,0.0f); ku_.assign(n,0.0f); kv_.assign(n,0.0f); k0_.assign(n,0.0f);
    T_.assign(n,1.0e20f); to_.assign(n,-1);

    // the ground of a route cell: the lowest, and closed where a step stands in it
    for(int j=0; j<ry_; ++j)
    for(int i=0; i<rx_; ++i)
    {
        double lo = 1.0e20, st = 0.0;
        const int q1 = std::min((j+1)*sub_,g->ny), r1 = std::min((i+1)*sub_,g->nx);
        for(int q=j*sub_; q<q1; ++q)
        for(int r=i*sub_; r<r1; ++r)
        {
            const double z = g->zg[g->id(r,q)];
            lo = std::min(lo,z);
            if(r+1<r1) st = std::max(st,std::fabs(g->zg[g->id(r+1,q)]-z));
            if(q+1<q1) st = std::max(st,std::fabs(g->zg[g->id(r,q+1)]-z));
        }
        const size_t c = size_t(j)*rx_+i;
        rz_[c] = float(lo);
        rs_[c] = st>human_map::hstep ? 1 : 0;
    }

    // the steps to the four neighbours, on the cells of the ground as the feet find them: 0 none, 1 a high one, 2 a wall
    static const int di[4] = {1,-1,0,0}, dj[4] = {0,0,1,-1};
    st_.assign(4*n,0);
    for(int j=0; j<ry_; ++j)
    for(int i=0; i<rx_; ++i)
    for(int k=0; k<4; ++k)
    {
        const int ii = i+di[k], jj = j+dj[k];
        const size_t c = size_t(j)*rx_+i;
        if(ii<0 || ii>=rx_ || jj<0 || jj>=ry_ || rs_[c] || rs_[size_t(jj)*rx_+ii]) {st_[4*c+k] = 2; continue;}
        double s = 0.0;
        for(int o=0; o<sub_; ++o)
        {
            const int r = std::min(g->nx-1,k==0 ? (i+1)*sub_-1 : k==1 ? i*sub_ : i*sub_+o);
            const int q = std::min(g->ny-1,k==2 ? (j+1)*sub_-1 : k==3 ? j*sub_ : j*sub_+o);
            s = std::max(s,std::fabs(g->zg[g->id(r+di[k],q+dj[k])]-g->zg[g->id(r,q)]));
        }
        // a slope of up to 1 : 2 is no step
        st_[4*c+k] = s>human_map::hstep ? 2 : s>std::max(0.17,0.5*std::min(g->dx,g->slab ? g->dx : g->dy)) ? 1 : 0;
    }
    // next to a wall: passable, but not liked (the shoulders need room, above all at a corner)
    for(int j=0; j<ry_; ++j)
    for(int i=0; i<rx_; ++i)
    for(int q=std::max(0,j-1); q<=std::min(ry_-1,j+1); ++q)
    for(int r=std::max(0,i-1); r<=std::min(rx_-1,i+1); ++r)
    if(q==j || r==i)
    for(int k=0; k<4; ++k)
    {
        const int ii = r+di[k], jj = q+dj[k];
        if(ii>=0 && ii<rx_ && jj>=0 && jj<ry_ && std::abs(ii-i)<=1 && std::abs(jj-j)<=1 && st_[4*(size_t(q)*rx_+r)+k]==2) near_[size_t(j)*rx_+i] = 1;
    }
    vk_ = speed;
}

int human_brain::rid(double x, double y) const
{
    return (g->cj(y)/sub_)*rx_ + g->ci(x)/sub_;
}

human_brain::vec2 human_brain::rc(int c) const
{
    return vec2(g->x0+((c%rx_)+0.5)*sub_*g->dx,g->slab ? b->com(1) : g->y0+((c/rx_)+0.5)*sub_*g->dy);
}

bool human_brain::visible(double x, double y, double x1, double y1) const
{
    // the line from the eyes to the water: hidden where the ground stands above it
    const double d = std::hypot(x1-x,y1-y);
    const int n = int(d/(0.8*std::min(g->dx,g->slab ? g->dx : g->dy)));
    const double z0 = b->seg[human_body::HEAD].xc(2), z1 = g->zg[g->at(x1,y1)]+0.05;
    for(int k=1; k<n; ++k)
    {
        const double s = double(k)/n;
        if(g->zg[g->at(x+s*(x1-x),y+s*(y1-y))]>z0+s*(z1-z0)) return false;
    }
    return true;
}

void human_brain::look(double t)
{
    // the water within sight; what is out of sight stays as it was seen last
    if(h_>0.1) tseen_ = std::min(tseen_,t);
    const double x = b->com(0), y = b->com(1);
    const int R = int(sight/dr_)+1;
    const int c0 = rid(x,y), i0 = c0%rx_, j0 = c0/rx_;

    for(int j=std::max(0,j0-R); j<=std::min(ry_-1,j0+R); ++j)
    for(int i=std::max(0,i0-R); i<=std::min(rx_-1,i0+R); ++i)
    {
        const int c = j*rx_+i;
        const vec2 q = rc(c);
        const double d = (q-vec2(x,y)).norm();
        if(d>sight) continue;
        const size_t a = g->at(q(0),q(1));
        const double h = g->depth(a);
        // only cells whose water changed need a line of sight
        if(std::fabs(h-kh_[c])<0.01 && std::fabs(g->u[a]-ku_[c])<0.1 && std::fabs(g->v[a]-kv_[c])<0.1) continue;
        if(d>2.0*dr_ && !visible(x,y,q(0),q(1))) continue;
        kh_[c] = float(h);
        ku_[c] = float(g->u[a]);
        kv_[c] = float(g->v[a]);
        if(h>0.03)
        {
            zmax_ = std::max(zmax_,g->zs[a]);
            // water that was there from the start, a sea or a river, is no flood unless it rises or comes
            if(tlook_<0.0) k0_[c] = float(h);
            if(k0_[c]<0.03f || h>k0_[c]+0.3 || (h>0.1 && std::hypot(ku_[c],kv_[c])>1.0)) tseen_ = std::min(tseen_,t);
        }
    }
}

double human_brain::wade(double h, double c) const
{
    // the speed v at which the work against the water, 0.5 rho cd A(h) (v+c)|v+c| v, is what the person keeps up
    if(h<0.02) return speed;
    const double H = b->H;
    const double A = 0.22*H/1.75*std::min(h,0.5*H) + 0.38*H/1.75*clamp(h-0.5*H,0.0,0.35*H);
    const double k = 0.5*b->rho*1.23*b->cd*A;
    double lo = 0.0, hi = speed;
    if(k*(hi+c)*std::fabs(hi+c)*hi<=Pmax) return hi;
    for(int n=0; n<18; ++n)
    {
        const double v = 0.5*(lo+hi);
        if(k*(v+c)*std::fabs(v+c)*v>Pmax) hi = v; else lo = v;
    }
    return std::max(lo,0.02);
}

bool human_brain::blocked(const vec2 &q, double room) const
{
    for(const box &k : cars)
    {
        if((q-k.x).norm()>k.a+k.b+room+1.5*k.v.norm()) continue;
        if(k.dist(q)<room) return true;
        if(k.v.norm()>0.2)
        for(double s : {0.75,1.5}) if(k.dist(q-s*k.v)<room) return true;
    }
    return false;
}

void human_brain::route()
{
    typedef std::pair<float,int> node;
    std::priority_queue<node,std::vector<node>,std::greater<node>> Q;
    std::fill(T_.begin(),T_.end(),1.0e20f);
    std::fill(to_.begin(),to_.end(),-1);

    if(!refuges.empty())
    {
        for(int c=0; c<rx_*ry_; ++c)
        {
            if(rs_[c]) continue;
            const vec2 q = rc(c);
            for(const refuge &r : refuges)
            if(std::hypot(q(0)-r.x,g->slab ? 0.0 : q(1)-r.y)<=std::max(r.r,0.75*dr_)) {T_[c] = 0.0f; Q.push(node(0.0f,c));}
        }
    }
    else
    {
        // the ground 0.5 m above the highest water seen
        for(int c=0; c<rx_*ry_; ++c)
        if(!rs_[c] && rz_[c]>zmax_+0.5 && kh_[c]<0.02f) {T_[c] = 0.0f; Q.push(node(0.0f,c));}
    }

    // the danger of a cell: depth times velocity over what it trusts itself to stand in, and half of the worst
    // one beside it (the edge of deep fast water is no place to walk)
    std::vector<float> dg(size_t(rx_)*ry_,0.0f), da;
    for(int c=0; c<rx_*ry_; ++c) dg[c] = float(kh_[c]*std::hypot(ku_[c],kv_[c])/hvmax);
    da = dg;
    for(int j=0; j<ry_; ++j)
    for(int i=0; i<rx_; ++i)
    for(int q=std::max(0,j-1); q<=std::min(ry_-1,j+1); ++q)
    for(int r=std::max(0,i-1); r<=std::min(rx_-1,i+1); ++r)
    da[size_t(j)*rx_+i] = std::max(da[size_t(j)*rx_+i],0.5f*dg[size_t(q)*rx_+r]);

    // where a car stands is no way; a shoulder's width from it
    std::vector<char> shut;
    if(!cars.empty())
    {
        shut.assign(size_t(rx_)*ry_,0);
        for(const box &k : cars)
        {
            const double R = std::hypot(k.a,k.b)+0.4+1.5*k.v.norm();
            const int c0 = rid(k.x(0)-R,k.x(1)-R), c1 = rid(k.x(0)+R,k.x(1)+R);
            for(int j=c0/rx_; j<=c1/rx_; ++j)
            for(int i=c0%rx_; i<=c1%rx_; ++i)
            if(!shut[size_t(j)*rx_+i] && blocked(rc(j*rx_+i),0.32)) shut[size_t(j)*rx_+i] = 1;
        }
    }

    // (who swims already goes on to where it stands up)
    const double deep = (m->swim ? 0.54 : 0.72)*b->H;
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
            if(rs_[a] || (!shut.empty() && shut[a])) continue;
            // no way over a wall, nor past its corner
            int sk;
            if(k<4) sk = st_[4*size_t(c)+k];
            else
            {
                // round the corner on both sides: k = 4..7 is (kx,ky) of the straight neighbours
                const int kx = di[k]>0 ? 0 : 1, ky = dj[k]>0 ? 2 : 3;
                const int a1 = j*rx_+ii, a2 = jj*rx_+i;
                sk = std::max(std::max(st_[4*size_t(c)+kx],st_[4*size_t(a1)+ky]),std::max(st_[4*size_t(c)+ky],st_[4*size_t(a2)+kx]));
            }
            if(sk==2) continue;

            // from a to c
            const double L = std::hypot(di[k]*dr_,dj[k]*sub_*g->dy);
            const vec2 e(-di[k]*dr_/L,-dj[k]*sub_*g->dy/L);
            const double h = 0.5*(kh_[a]+kh_[c]);
            const vec2 u(0.5*(ku_[a]+ku_[c]),0.5*(kv_[a]+kv_[c]));
            const double along = u.dot(e);
            double w;
            if(h<deep)
            {
                double v = wade(h,-along);
                const double r = std::max(da[a],da[c]);
                // what it does not trust itself to stand in: only when there is no other way
                w = 1.0/v*(1.0 + 4.0*std::pow(std::min(r,1.0),4.0));
                if(r>1.0) w = 25.0*r;
            }
            else
            {
                // swimming: what is left along the way once the drift across it is made up for.  Against a current as fast
                // as the swimmer there is no way, with it and slantwise to the bank there is
                const double vs = 0.55, across = std::fabs(u.dot(vec2(-e(1),e(0))));
                const double v = across<vs ? along+std::sqrt(vs*vs-across*across) : 0.5*along*vs/across;
                w = 3.0/std::max(0.05,v);
            }
            if(near_[a] || near_[c]) w *= 2.5;
            if(sk==1) w += 6.0;
            // slower uphill and downhill, as the motor walks there: 0.8 m/s at 1 : 4, 0.5 m/s at 1 : 3
            const double sl = std::fabs(rz_[c]-rz_[a])/L;
            w *= 1.0 + 6.8*clamp(sl-0.12,0.0,0.5);
            // too steep to walk on
            if(sk==0 && sl>0.42) w *= 6.0;
            // low ground is where the water will be: ground below the level seen counts more
            if(zmax_>-1.0e19 && h<0.05) w *= 1.0 + 0.6*clamp((zmax_-rz_[a])/0.5,0.0,1.0);

            const float t = float(T_[c]+w*L);
            if(t<T_[a]) {T_[a] = t; to_[a] = c; Q.push(node(t,a));}
        }
    }
}

human_brain::vec2 human_brain::follow()
{
    // towards the farthest cell of the way (up to 4 m ahead) that is in a straight line without a wall
    const vec2 x(b->com(0),b->com(1));
    int c = rid(x(0),x(1));
    if(T_[c]>=1.0e19f)
    {
        // on a closed cell: the best neighbour
        const int i = c%rx_, j = c/rx_; int k = -1;
        for(int q=std::max(0,j-2); q<=std::min(ry_-1,j+2); ++q)
        for(int r=std::max(0,i-2); r<=std::min(rx_-1,i+2); ++r)
        if(k<0 || T_[q*rx_+r]<T_[k]) k = q*rx_+r;
        if(k<0 || T_[k]>=1.0e19f) {tleft_ = 1.0e20; return vec2::Zero();}
        c = k;
    }
    tleft_ = T_[c];
    if(T_[c]<=0.0f) return vec2::Zero();

    // the water of a cell, as the way weighs it: a short cut does not lead through worse water than the way does
    auto risk = [&](int a) {return kh_[a]*(0.3 + std::hypot(ku_[a],kv_[a]));};
    double worst = to_[c]>=0 ? risk(to_[c]) : 0.0;

    int best = to_[c], q = to_[c];
    for(int n=0; n<int(4.0/dr_)+1 && q>=0; ++n)
    {
        const vec2 y = rc(q);
        const double L = (y-x).norm();
        bool ok = true;
        worst = std::max(worst,risk(q));
        // a body's width of free ground at both sides
        const vec2 e = (y-x)/std::max(L,1.0e-9), f(-e(1),e(0));
        for(double o : {-0.45,0.0,0.45})
        {
            double z0 = g->zg[g->at(x(0),x(1))];
            for(double s=0.0; s<L && ok; s+=0.5*std::min(g->dx,g->slab ? g->dx : g->dy))
            {
            const vec2 w = x+s*e+(g->slab ? 0.0 : o)*f;
            const double z = g->zg[g->at(w(0),w(1))];
            // (nor over the edge of a bank or a kerb that the way itself goes round)
            if(std::fabs(z-z0)>std::max(0.12,0.4*g->dx) || risk(rid(w(0),w(1)))>1.1*worst+0.03) ok = false;
            if(o==0.0 && !cars.empty() && s>0.3 && blocked(w,0.28)) ok = false;
            z0 = z;
            }
        }
        if(ok) best = q;
        q = to_[q];
    }
    const vec2 r = rc(best)-x;
    return r.norm()>1.0e-6 ? vec2(r.normalized()) : vec2::Zero();
}

bool human_brain::alarm(double t)
{
    if(!g->inside(b->com(0),b->com(1))) return true;
    if(t>=tlook_) {look(t); tlook_ = t+0.25;}
    return t>=std::min(warned,tseen_);
}

void human_brain::decide(double t, double dt, human_motor &mot)
{
    if(t<tnext_-1.0e-9) return;
    const double step = 0.1;
    tnext_ = t+step;
    (void) dt;

    // where it stands: depth, current; the elements in the water feel it themselves
    const size_t a = g->at(b->com(0),b->com(1));
    double hs = 0.0; vec2 us = vec2::Zero(); int ns = 0;
    for(const human_body::element &E : b->elem)
    if(E.chi>0.5) {us += E.w.u.head<2>(); ++ns;}
    if(ns>0) us /= ns;
    hs = g->depth(a);
    h_ += 0.5*(hs-h_);
    uc_ += 0.4*(us-uc_);
    hv_ = h_*uc_.norm();
    // and over the last seconds: a wave that passes is not a flood
    hm_ += step/2.0*(h_-hm_);
    um_ += step/2.0*(uc_-um_);
    tdeep_ = h_>0.72*b->H ? tdeep_+step*(h_>1.1*b->H ? 2.0 : 1.0) : (h_<0.65*b->H ? 0.0 : tdeep_);
    const double hvm = hm_*um_.norm();

    if(act_==GONE) return;
    if(!g->inside(b->com(0),b->com(1))) {act_ = GONE; return;}

    const int mode = m->mode();
    const double W = b->M*b->g;
    const bool afloat = m->Nf<0.18*W;

    // ----------------------------------------------------------------------------------------------------
    // the way and the wish to go
    // ----------------------------------------------------------------------------------------------------
    vec2 want = vec2::Zero();
    if(task==EVACUATE)
    {
        if(t>=tlook_) {look(t); tlook_ = t+0.25;}
        const double t0 = std::min(warned,tseen_)+react;
        // water that comes after it: run, as long as the ground is dry enough and the breath lasts
        if(t>=t0 && h_<0.06*b->H && tired_<90.0)
        {
            const vec2 x = b->com.head<2>();
            const int R = int(std::min(sight,30.0)/dr_)+1, c0 = rid(x(0),x(1)), i0 = c0%rx_, j0 = c0/rx_;
            for(int j=std::max(0,j0-R); j<=std::min(ry_-1,j0+R); ++j)
            for(int i=std::max(0,i0-R); i<=std::min(rx_-1,i0+R); ++i)
            {
                const int c = j*rx_+i;
                if(kh_[c]<0.08f) continue;
                const vec2 r = x-rc(c);
                const double d = r.norm(), un = (ku_[c]*r(0)+kv_[c]*r(1))/std::max(d,0.1);
                if(un>0.5 && d<15.0*un) {trun_ = t; j = ry_; break;}
            }
        }
        if(t>=t0)
        {
            if(tgo_>1.0e19) {tgo_ = t; troute_ = -1.0;}
            if(t>=troute_) {route(); troute_ = t+1.0;}
            want = follow();
            if(want.norm()<0.5 && tleft_<=0.0 && act_!=ARRIVED && mode!=human_motor::FALL && mode!=human_motor::DOWN && mode!=human_motor::SWIM) act_ = ARRIVED;
        }
    }
    else if(task==WALK) want = vec2(std::cos(wdir),std::sin(wdir));
    // out of the way of a car that comes: to the side that is nearer
    vec2 dodge = vec2::Zero();
    for(const box &k : cars)
    {
        const double V = k.v.norm();
        if(V<0.25) continue;
        const vec2 r = b->com.head<2>()-k.x, e = k.v/V, f(-e(1),e(0));
        const double along = r.dot(e), side = r.dot(f);
        // (half of its extent across its way, and along)
        const double hb = std::fabs(f(0)*k.c+f(1)*k.s)*k.a+std::fabs(-f(0)*k.s+f(1)*k.c)*k.b, hl = std::fabs(e(0)*k.c+e(1)*k.s)*k.a+std::fabs(-e(0)*k.s+e(1)*k.c)*k.b;
        if(along>-hl && along<hl+2.5*V+0.5 && std::fabs(side)<hb+0.35) dodge += (side>=0.0 ? 1.0 : -1.0)*f*(1.0-0.5*std::min(1.0,std::max(0.0,along-hl)/(2.5*V+0.5)));
    }
    if(dodge.norm()>0.1)
    {
        dodge.normalize();
        if(want.norm()<0.5) want = dodge; else want = (want+1.5*dodge).normalized();
    }
    const bool going = want.norm()>0.5;
    if(going) dir_ = want;
    // (and slows down in time before the refuge)
    run_ = going && t-trun_<3.0 && h_<0.10*b->H && srun>speed && (task!=EVACUATE || tleft_>4.0);
    if(run_) tired_ += step; else tired_ = std::max(0.0,tired_-0.3*step);
    // (nobody runs onto a steep bank or over a high kerb: at a walk before it)
    bool bank = false;
    if(run_)
    for(double q=0.0; q<3.1 && !bank; q+=0.6)
    {
        const vec2 x = b->com.head<2>()+q*dir_, f(-dir_(1),dir_(0));
        const double d = std::max(0.4,g->dx), a1 = g->ground(x(0)+d*dir_(0),x(1)+d*dir_(1))-g->ground(x(0)-d*dir_(0),x(1)-d*dir_(1)),
                     a2 = g->slab ? 0.0 : g->ground(x(0)+d*f(0),x(1)+d*f(1))-g->ground(x(0)-d*f(0),x(1)-d*f(1));
        bank = (std::fabs(a1)<human_map::hstep && std::fabs(a1)>0.36*d) || (std::fabs(a2)<human_map::hstep && std::fabs(a2)>0.36*d);
    }
    const double sp = run_ && !bank ? srun : speed;

    // ----------------------------------------------------------------------------------------------------
    // the pace: the work against the water
    // ----------------------------------------------------------------------------------------------------
    const double v = b->vcom.head<2>().dot(dir_);
    const double D = std::max(0.0,-b->Fw.head<2>().dot(dir_));
    const double vq = run_ && !bank ? sp : wade(h_,-uc_.dot(dir_));
    // the drag now, against the one of the estimate: the estimate, corrected by what is felt
    const double P = D*std::max(v,0.05);
    if(P>1.15*Pmax) vk_ = std::max(0.1,vk_*(1.0-0.25*step));
    else vk_ += clamp(vq-vk_,-(run_ ? 1.5 : 0.5)*step,(run_ ? 1.5 : 0.5)*step);
    vk_ = std::min(vk_,sp);

    // ----------------------------------------------------------------------------------------------------
    // what to do
    // ----------------------------------------------------------------------------------------------------
    // a front: water that will be 0.25 m higher here within a second
    bool front = false; vec2 fdir = vec2::Zero();
    if(task!=FREE && t>=tno_)
    {
        const double z0 = std::max(g->zg[a],g->wet[a] ? g->zs[a] : -1.0e20);
        for(int k=0; k<16; ++k)
        {
            const vec2 e(std::cos(k*pi/8.0),std::sin(k*pi/8.0));
            // a front is steep: the water behind it stands higher within half a metre (the backwash only slopes)
            double zq = z0, jump = 0.0;
            for(double s=0.5; s<4.6; s+=0.5)
            {
                const vec2 x = b->com.head<2>()+s*e;
                if(!g->inside(x(0),x(1))) break;
                const size_t c = g->at(x(0),x(1));
                if(g->zg[c]>z0+1.2) break;          // behind a wall
                const double un = -(g->u[c]*e(0)+g->v[c]*e(1));
                const double zc = g->wet[c] ? g->zs[c] : g->zg[c];
                jump = std::max(jump,zc-zq); zq = zc;
                if(g->wet[c] && g->zs[c]>z0+0.25 && jump>0.10 && un*1.2>s && un>fdir.norm()) {front = true; fdir = un*e; break;}
            }
        }
    }

    // one shoulder towards the wave: less of the body in its way, and the feet one behind the other along it
    auto sideways = [&](double a)
    {
        const double d = std::remainder(a-b->heading(),2.0*pi), turn = pi/3.0;
        return a+(d>0.0 ? -turn : turn);
    };

    // the way starts again from what the person does
    if(!going || mode==human_motor::FALL || mode==human_motor::DOWN || mode==human_motor::GETUP || mode==human_motor::SWIM) way_.setZero();

    mot.brace = 0.0;
    if(front) {twave_ = t; wave_ = fdir.normalized();}

    const double use = m->lean/(b->sole_l+0.08);    // the part of the balance the push of the water takes
    const double U = uc_.norm();

    if(mode==human_motor::FALL || mode==human_motor::DOWN || mode==human_motor::GETUP)
    {
        act_ = DOWNED;
        mot.vwant.setZero();
        // (up where a person can stand: swimming in water to the hips the legs kick the ground and the head stays under)
        mot.swim = mot.swim ? (h_>0.42*b->H && (going || hm_>0.58*b->H) && (hm_>0.54*b->H || hvm>1.1*hvmax))
                            : (tdeep_>2.5 || (going && hm_>0.60*b->H) || (hm_>0.50*b->H && hvm>1.1*hvmax));
        mot.rise = !mot.swim && hvm<1.1*hvmax;
        if(going) mot.hwant = std::atan2(dir_(1),dir_(0));
        return;
    }

    bool sw = mot.swim;
    // too deep for longer than a wave: the feet do not find the ground again
    // (who wants to get somewhere swims as soon as the water carries it, and until it can walk)
    if(!sw && (tdeep_>2.5 || (afloat && hm_>(going ? 0.58 : 0.66)*b->H))) sw = true;
    if(sw && (h_<0.42*b->H || (!going && hm_<0.58*b->H) || (hm_<0.54*b->H && hvm<1.1*hvmax))) sw = false;
    mot.swim = sw;
    // afloat, the feet lost, and the water no longer too fast: up again (what was decided while down does not hold any more)
    if(mode==human_motor::FLOAT && !sw && hvm<1.1*hvmax) mot.rise = true;

    if(sw)
    {
        act_ = SWIMMING;
        if(going)
        {
            // through the water: across the current rather than against it
            const double vs = 0.6;
            const vec2 un = uc_;
            const double cross = dir_(0)*(-un(1))+dir_(1)*un(0);
            vec2 w;
            const double s = cross/vs;
            if(std::fabs(s)<0.95) w = dir_*std::sqrt(1.0-s*s) + s*vec2(-dir_(1),dir_(0));
            else w = (s>0.0 ? 1.0 : -1.0)*vec2(-dir_(1),dir_(0));
            mot.hwant = std::atan2(w(1),w(0));
            mot.vwant = w*vs;
        }
        else mot.vwant.setZero();
        return;
    }

    // the front that was braced for did not come within 3 s: go on, and mind the next one only after a while
    if(front && act_==BRACING && t-tact_>3.0 && use<0.55) {front = false; tno_ = t+10.0; tact_ = t-1.0;}
    const bool brace = front || (act_==BRACING ? (use>0.55 || t-tact_<1.0) : use>0.85) ;
    if(brace && act_!=ARRIVED)
    {
        if(act_!=BRACING)
        {
            act_ = BRACING; tact_ = t;
            if(!front && t-twave_>12.0 && uc_.norm()>0.3) {twave_ = t; wave_ = -uc_.normalized();}
        }
        mot.vwant.setZero();
        mot.brace = 1.0;
        // (the backwash of a wave does not turn the person round: the next one comes from where the last one came)
        const vec2 f = front ? fdir : (t-twave_<12.0 ? wave_ : vec2(-uc_));
        if(f.norm()>0.2) mot.hwant = sideways(std::atan2(f(1),f(0)));
        return;
    }

    if(act_!=ARRIVED) act_ = going ? GOING : (tgo_<1.0e19 || task!=EVACUATE ? STANDING : WAITING);

    if(going)
    {
        // slower where the balance is short
        const double sf = clamp(1.6-1.2*use,0.25,1.0);
        vec2 w = dir_*vk_*sf;
        // around the others
        const vec2 x = b->com.head<2>(), side(-dir_(1),dir_(0));
        for(const vec2 &o : others)
        {
            const vec2 r = x-o;
            const double d = r.norm();
            if(d>1.8 || d<1.0e-3) continue;
            const double k = 0.9*std::exp(-(d-0.6)/0.35);
            // ahead: pass on the side where one already is
            const double a = -r.dot(dir_)/d;
            w += std::min(k,0.8)*(r/d + (a>0.7 ? (r.dot(side)>=0.0 ? 1.0 : -1.0) : 0.0)*side);
        }
        // a shoulder's width from the side of a car
        for(const box &k : cars)
        {
            vec2 n;
            const double d = k.dist(x,&n);
            if(d<0.42) w += 1.6*(0.42-std::max(d,0.0))/0.42*n;
        }
        if(w.norm()>sp) w *= sp/w.norm();
        // it turns first and goes then: slower as long as the way is not where the body faces
        if(w.norm()>0.15)
        {
            const double off = std::fabs(std::remainder(std::atan2(w(1),w(0))-m->head(),2.0*pi));
            const double lim = 0.5+(sp-0.5)*clamp((1.6-off)/1.1,0.0,1.0);
            if(w.norm()>lim) w *= lim/w.norm();
        }
        // nobody can change the way at once: neither to the side nor to and fro when others are passed
        {
            const vec2 d = w-way_;
            const double q = d.norm(), lim = 2.0*step;
            way_ += q>lim ? vec2(d*(lim/q)) : d;
            w = way_;
        }
        // nobody walks into a wall that is seen: slower towards it from an arm's length on, along it as before
        double dw[16];
        for(int k=0; k<16; ++k)
        {
            const double an = k*0.39269908169872414;
            const vec2 e(std::cos(an),std::sin(an));
            dw[k] = 1.0e3;
            if(g->slab && std::fabs(e(1))>1.0e-6) continue;
            const double ds = 0.4*std::min(g->dx,g->slab ? g->dx : g->dy);
            double z0 = g->zg[a];
            for(double d=ds; d<1.0+ds && dw[k]>1.0e2; d+=ds)
            {
                const vec2 y = x+d*e;
                const double z = g->zg[g->at(y(0),y(1))];
                if(std::fabs(z-z0)>human_map::hstep || g->closed(y(0),y(1))) dw[k] = d;
                for(const box &q : cars) if(q.dist(y)<0.0) dw[k] = std::min(dw[k],d);
                z0 = z;
            }
        }
        // (the way to the wall is the shortest one: who walks along it is not held back)
        for(int k=0; k<16; ++k)
        if(dw[k]<1.0e2 && dw[k]<=dw[(k+1)%16] && dw[k]<=dw[(k+15)%16])
        {
            const vec2 e(std::cos(k*0.39269908169872414),std::sin(k*0.39269908169872414));
            const double to = w.dot(e), lim = std::max(-0.15,(dw[k]-0.20*b->H)/0.7);
            if(to>lim) w -= (to-lim)*e;
        }
        mot.vwant = w;
        mot.hwant = w.norm()>0.15 ? std::atan2(w(1),w(0)) : std::atan2(dir_(1),dir_(0));
    }
    else
    {
        // (it stops as it faces, and does not turn on)
        if(mot.vwant.norm()>0.05) mot.hwant = m->head();
        mot.vwant.setZero();
        mot.brace = t-twave_<12.0 || (U>0.4 && h_>0.2) ? 1.0 : 0.0;
        if(t-twave_<12.0) mot.hwant = sideways(std::atan2(wave_(1),wave_(0)));
        else if(U>0.4 && h_>0.2) mot.hwant = std::atan2(-uc_(1),-uc_(0));
    }
}

void human_brain::pack(std::vector<double> &v) const
{
    for(double x : {double(act_),tnext_,troute_,tlook_,tgo_,tseen_,tact_,tno_,hv_,h_,tleft_,vk_,zmax_,uc_(0),uc_(1),dir_(0),dir_(1),hm_,um_(0),um_(1),tdeep_,twave_,wave_(0),wave_(1),double(run_),trun_,tired_,way_(0),way_(1)}) v.push_back(x);
    for(size_t c=0; c<kh_.size(); ++c) {v.push_back(kh_[c]); v.push_back(ku_[c]); v.push_back(kv_[c]); v.push_back(T_[c]); v.push_back(to_[c]); v.push_back(k0_[c]);}
}

void human_brain::unpack(const double *&v)
{
    act_ = int(std::lround(*v++));
    for(double *x : {&tnext_,&troute_,&tlook_,&tgo_,&tseen_,&tact_,&tno_,&hv_,&h_,&tleft_,&vk_,&zmax_,&uc_(0),&uc_(1),&dir_(0),&dir_(1),&hm_,&um_(0),&um_(1),&tdeep_,&twave_,&wave_(0),&wave_(1)}) *x = *v++;
    run_ = *v++>0.5; trun_ = *v++; tired_ = *v++; way_(0) = *v++; way_(1) = *v++;
    for(size_t c=0; c<kh_.size(); ++c) {kh_[c] = float(*v++); ku_[c] = float(*v++); kv_[c] = float(*v++); T_[c] = float(*v++); to_[c] = int(std::lround(*v++)); k0_[c] = float(*v++);}
}
