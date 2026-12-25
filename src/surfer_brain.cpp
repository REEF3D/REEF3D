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

#include"surfer_brain.h"
#include<cmath>
#include<algorithm>

namespace
{
    const double deg = 3.14159265358979323846/180.0;
    const double big = 1.0e3;
}

const char* surfer_brain::endname(int e)
{
    static const char *n[] = {"none","missed","washed","caught","dived","fell","lost","faded","ashore","rode_out"};
    return e>=0 && e<=RODE_OUT ? n[e] : "?";
}

void surfer_brain::setup(double s)
{
    // from a beginner (1) to a professional (8): what the body does, and how far ahead the head is
    skill = s;
    const double f = std::max(0.0,std::min(1.0,(s-1.0)/7.0));
    board.leanmax = (15.0+43.0*f)*deg;
    board.rollrate = 1.2+2.8*f;
    board.loadmax = 1.6+1.9*f;
    board.dtrim = 3.0*(1.0-f)*deg;
    board.power = 90.0+80.0*f;
    // pumping for speed is learned at level 3 (Hutt et al. 2001)
    board.pump = s<3.0 ? 0.0 : 250.0*std::min(1.0,(s-2.0)/4.0);
    board.leanpop = 25.0*f*deg;
    react = 0.45-0.30*f;
    tpop = 1.6-0.95*f;
    vland = 0.7+1.8*f;
    back = 0.12*f;
    horizon = 1.0+1.5*f;
    angle = s<2.0 ? 0.0 : (15.0+30.0*f)*deg;
    nphase = s<2.0 ? 0 : (s<3.0 ? 1 : 2);
    // the board goes with the level: 2.75 m for the beginner, 1.90 m from level 6 on; longer boards paddle and plane more easily
    board.Lb = Lboard>0.0 ? Lboard : 1.90+0.17*std::max(0.0,6.0-s);
    board.B = 0.42+0.10*std::min(1.0,std::max(0.0,(board.Lb-1.90)/0.85));
    board.setup();
}

void surfer_brain::sit(const surfer_wave &W, double t)
{
    board.put(W.still(hx,hy),hx,hy);
    st = WAITING;
    tstate = t;
    memo.clear();
    V.ok = false;
    margin[0] = margin[1] = big;
    closing[0] = closing[1] = 0.0;
    placed = true;
}

void surfer_brain::finish(int e, double t)
{
    now.end = e;
    now.t1 = t;
    now.x1 = board.x; now.y1 = board.y;
    now.along = now.ts>0.0 ? std::fabs((now.x1-now.x0)*Tx+(now.y1-now.y0)*Ty) : 0.0;
    rides.push_back(now);
    st = RESTING;
    tstate = t;
}

// ---------------------------------------------------------------------------------------------------------------------
// the eyes: the wave, and along the crest the broken water on both sides, with the speed at which it comes closer
// ---------------------------------------------------------------------------------------------------------------------
void surfer_brain::see(const surfer_wave &W, double t)
{
    const surfer_wave::view n = W.look(board.x,board.y,8.0);
    if(!n.ok) {V.ok = false; return;}
    if(!V.ok) V = n;
    else
    {
        // the eye smooths the direction and the speed of the crest
        const double a = 0.35;
        double ex = (1.0-a)*V.nx+a*n.nx, ey = (1.0-a)*V.ny+a*n.ny;
        const double l = std::max(1.0e-9,std::hypot(ex,ey));
        const double c = (1.0-a)*V.c+a*n.c;
        V = n; V.nx = ex/l; V.ny = ey/l; V.c = c;
    }
    if(memo.empty()) {Tx = -V.ny; Ty = V.nx;}       // the direction along the crest that the memory uses

    seen q;
    q.t = t;
    for(int s=0; s<2; ++s)
    {
        const double sg = s==0 ? 1.0 : -1.0;        // 0: to the left of n
        const double tx = -sg*V.ny, ty = sg*V.nx;
        margin[s] = big;
        q.ok[s] = false; q.e[s] = 0.0;
        for(double a=0.0; a<=25.0 && margin[s]==big; a+=0.5)
        for(double b=V.sc-1.0; b<=0.5*(V.sc+V.st)+1.0; b+=0.5)
        {
            const double xe = board.x+a*tx+b*V.nx, ye = board.y+a*ty+b*V.ny;
            if(W.broken(xe,ye)>0.5)
            {
                margin[s] = a;
                q.ok[s] = true;
                q.e[s] = (board.x+a*tx)*Tx+(board.y+a*ty)*Ty;
                break;
            }
        }
    }
    memo.push_back(q);
    while(!memo.empty() && memo.front().t<t-0.8) memo.erase(memo.begin());

    for(int s=0; s<2; ++s)
    {
        // the speed of the edge over the ground, along the crest, towards the surfer
        double n1 = 0.0, st1 = 0.0, se = 0.0, stt = 0.0, ste = 0.0;
        for(const seen &m : memo) if(m.ok[s])
        {n1 += 1.0; st1 += m.t-t; se += m.e[s]; stt += (m.t-t)*(m.t-t); ste += (m.t-t)*m.e[s];}
        closing[s] = 0.0;
        if(n1<2.5) {if(margin[s]<big) closing[s] = 0.5*V.c; continue;}
        const double det = n1*stt-st1*st1;
        if(det<1.0e-6) continue;
        const double ve = (n1*ste-st1*se)/det;
        const double sg = s==0 ? 1.0 : -1.0;
        closing[s] = std::max(0.0,std::min(30.0,-sg*ve));
    }
}

// ---------------------------------------------------------------------------------------------------------------------
// the feet: the lean that takes the board to a speed w relative to the crest (across it), going to the side s
// ---------------------------------------------------------------------------------------------------------------------
surfer_board::control surfer_brain::steer(const surfer_board &b, int s, double w, const surfer_wave::view &v) const
{
    surfer_board::control c;
    const double sp = std::max(0.5,std::hypot(b.vx,b.vy));
    const double vn = std::max(-0.95*sp,std::min(0.995*sp,v.c+w));
    const double th = s==0 ? 0.0 : std::acos(vn/sp);              // angle from n, 0: straight to the shore
    const double sg = s>0 ? 1.0 : -1.0;                           // +1: to the left of n
    const double dx = std::cos(th)*v.nx-sg*std::sin(th)*v.ny, dy = std::cos(th)*v.ny+sg*std::sin(th)*v.nx;
    const double err = std::atan2(b.vx*dy-b.vy*dx,b.vx*dx+b.vy*dy);
    // the turn over about 0.35 s: S = m V err/0.35, tan(lean) = S/N
    const double k = sp*err/(0.35*b.g*std::max(0.4,b.nload));
    c.lean = std::max(-b.leanmax,std::min(b.leanmax,std::atan(k)));
    c.pump = sp<11.0 ? 1.0 : 0.0;
    return c;
}

// ---------------------------------------------------------------------------------------------------------------------
// one line in the head: the seen wave as a form that moves on unchanged, the own board on it; the smaller the better
// ---------------------------------------------------------------------------------------------------------------------
double surfer_brain::dream(const surfer_wave &W, const line &l, double up) const
{
    surfer_board b = board;
    const double h = 0.05;
    const int n = int((horizon+up)/h+0.5);
    b.pos = up>0.0 ? surfer_board::POPUP : surfer_board::STANDING;
    // the form moves with the crest and, where the breaking runs along it, with that as well: the pocket stays with the breaker
    double w = 0.0;
    if(margin[0]<0.5*big) w -= closing[0];
    if(margin[1]<0.5*big) w += closing[1];
    if(margin[0]<0.5*big && margin[1]<0.5*big) w = margin[0]<margin[1] ? -closing[0] : closing[1];
    const double cx = V.c*V.nx-w*V.ny, cy = V.c*V.ny+w*V.nx;
    const double a0 = b.x*V.nx+b.y*V.ny, s0 = -b.x*V.ny+b.y*V.nx;
    double J = 0.0;
    for(int i=0; i<n; ++i)
    {
        const double t = i*h;
        surfer_wave::point p = W.still(b.x-cx*t,b.y-cy*t);
        const double left = double(n-i)/n;
        if(!p.in) return J+20.0*left;
        p.zt = -(cx*p.zx+cy*p.zy);
        p.zxt = -(cx*p.zxx+cy*p.zxy); p.zyt = -(cx*p.zxy+cy*p.zyy);
        p.ztt = cx*cx*p.zxx+2.0*cx*cy*p.zxy+cy*cy*p.zyy;
        p.brk = 0.0;
        if(t>=up) b.pos = surfer_board::STANDING;
        const bool f = t<up+tfirst;
        const surfer_board::control c = steer(b,f ? l.s1 : l.s2,f ? l.w1 : l.w2,V);
        b.step(p,c,h);
        if(b.air) {b.land(W.still(b.x-cx*(t+h),b.y-cy*(t+h))); if(!b.air && b.vfall>vland) return J+60.0+60.0*left;}

        // where that is in the wave
        const double a = b.x*V.nx+b.y*V.ny-a0-V.c*(t+h);
        const double s = -b.x*V.ny+b.y*V.nx-s0;
        const double m0 = margin[0]-s-closing[0]*(t+h), m1 = margin[1]+s-closing[1]*(t+h);
        const double mb = std::min(m0,m1);
        const bool front = a<0.5*(V.sc+V.st)+2.0;
        if(margin[0]<0.5*big || margin[1]<0.5*big)
        {
            if(mb<0.3 && front) return J+50.0+100.0*left;
            if(mb<2.5) J += 6.0*h*(2.5-mb)*(2.5-mb);
            const double mm = std::min(margin[0]<0.5*big ? m0 : big,margin[1]<0.5*big ? m1 : big);
            if(mm>7.0) J += 0.4*h*(mm-7.0);
        }
        if(a<V.sc-0.3) return J+30.0+60.0*left;
        if(a>V.st) J += 3.0*h*(1.0+a-V.st);
        if(b.dive>back) return J+60.0+60.0*left;
        if(b.nload>b.loadmax) J += 40.0*h*(b.nload-b.loadmax);
        if(b.Vr<2.0 && !b.air) J += 20.0*h;
        const double z = (p.z-V.zt)/std::max(0.1,V.zc-V.zt);
        J += h*(2.0*(z-0.6)*(z-0.6) - 0.25*std::hypot(b.vx,b.vy) + 3.0*std::max(0.0,0.10-std::hypot(p.zx,p.zy)));
    }
    return J;
}

double surfer_brain::decide(const surfer_wave &W, double t, double up)
{
    line best;
    double Jb = 1.0e20;
    lines = 0;
    auto test = [&](const line &l)
    {
        const double J = dream(W,l,up) + (l.s1!=cur.s1 && cur.s1!=0 ? 1.0 : 0.0);
        ++lines;
        if(J<Jb) {Jb = J; best = l;}
    };
    line s0; s0.s1 = s0.s2 = 0;
    if(nphase==0) {test(s0);}
    else
    {
        static const double w[] = {-3.0,-1.5,-0.6,0.0,0.8,2.0,4.0};
        const int nw = 7;
        for(int sg=-1; sg<=1; sg+=2)
        {
            if(side!=0 && sg!=(side>0 ? -1 : 1)) continue;        // side +1: to the right of the travel direction
            for(int i=0; i<nw; ++i)
            {
                line l; l.s1 = l.s2 = sg; l.w1 = l.w2 = w[i];
                test(l);
                if(nphase>1) for(int j=0; j<nw; ++j) if(j!=i) {l.w2 = w[j]; test(l);}
                if(nphase>1 && skill>=5.0 && side==0) for(int j=1; j<nw; j+=2) {l.s2 = -sg; l.w2 = w[j]; test(l);}
            }
        }
        test(s0);
    }
    // the body follows after the reaction time; a new thought on the way does not start the clock again
    todo.push_back({t+react,best});
    return Jb;
}

// ---------------------------------------------------------------------------------------------------------------------
// over one interval of the wave
// ---------------------------------------------------------------------------------------------------------------------
void surfer_brain::advance(const surfer_wave &W)
{
    if(!W.ready()) return;
    const double ta = W.told(), tb = W.tnew();
    if(!placed) sit(W,ta);
    const double dt = tb-ta;

    if(st==RESTING)
    {
        if(tb>tstate+3.0)
        {
            // back in the line-up once the wave is through
            const surfer_wave::view n = W.look(hx,hy,12.0,0.0);
            if(!n.ok || n.zc-n.zt<0.5*Hmin || n.sc<-9.0) sit(W,tb);
        }
        return;
    }

    if(st==WAITING)
    {
        const surfer_wave::point p = W.still(hx,hy);
        board.z = p.z; board.vx = p.u; board.vy = p.v;
        if(tb<tnext) return;
        tnext = tb+0.1;
        const surfer_wave::view n = W.look(hx,hy,28.0,0.1);
        if(!n.ok || n.zc-n.zt<Hmin || n.sc>=0.0) return;
        // it needs 2 to 3 s of paddling before the face arrives
        const double tc = -0.5*(n.sc+n.st)/std::max(1.0,n.c-1.5);
        if(tc>2.8) return;
        if(W.broken(hx+n.sc*n.nx,hy+n.sc*n.ny)>0.5) return;       // white water only: it lets it pass
        now = ride();
        now.t0 = tb;
        board.put(p,hx,hy);
        st = PADDLING;
        tstate = tb;
        V = n;
        memo.clear();
        tbrk = tbog = tover = 0.0;
        railside = 0;
        cur = line(); cur.s1 = cur.s2 = 0;
        todo.clear();
        return;
    }

    // a look at the wave
    if(tb>=tnext-1.0e-9)
    {
        tnext = tb+0.1;
        see(W,tb);
        if(st==RIDING && V.ok) decide(W,tb,0.0);
        if(st==STANDING_UP && V.ok && nphase>1) decide(W,tb,std::max(0.05,tstate+tpop-tb));
        // before it stands up: is there a line at all? The better ones let a wave go or paddle on until there is one
        go = true;
        if(st==PADDLING && V.ok && nphase>1 && board.vx*V.nx+board.vy*V.ny>0.6*V.c)
        {
            go = decide(W,tb,tpop)<40.0;
            todo.clear();
        }
    }

    const int ns = std::max(1,int(std::ceil(dt/0.005-1.0e-9)));
    const double h = dt/ns;
    for(int i=0; i<ns; ++i)
    {
        const double t = ta+i*h;
        const surfer_wave::point p = W.at(board.x,board.y,t);
        if(!p.in) {finish(st==RIDING ? RODE_OUT : MISSED,t); return;}      // out at the side of the water it knows
        const double depth = p.z+W.depth(board.x,board.y);
        surfer_board::control c;

        if(st==PADDLING)
        {
            // to the shore, the better ones at an angle away from the broken water
            const double an = margin[0]==margin[1] ? 0.0 : (margin[0]>margin[1] ? 1.0 : -1.0)*angle;
            c.paddle = 1.0; c.px = std::cos(an)*V.nx-std::sin(an)*V.ny; c.py = std::cos(an)*V.ny+std::sin(an)*V.nx;
            const double vn = board.vx*V.nx+board.vy*V.ny, sl = -(p.zx*V.nx+p.zy*V.ny);
            // it stands up when the wave has it: as fast as the crest, or on the steep part of the face
            if(V.ok && go && vn>2.2 && ((vn>V.c && sl>0.15) || (vn>0.70*V.c && sl>0.25)))
            {
                st = STANDING_UP; tstate = t;
                board.pos = surfer_board::POPUP;
                now.x0 = board.x; now.y0 = board.y; now.H = V.zc-V.zt;
            }
            else if(V.ok && V.sc>0.7 && t>tstate+1.0) {finish(MISSED,t); return;}
            else if(t>tstate+9.0) {finish(MISSED,t); return;}
        }
        else if(st==STANDING_UP)
        {
            while(!todo.empty() && t>=todo.front().t) {cur = todo.front().l; tover = t; todo.erase(todo.begin());}
            if(cur.s1!=0) c = steer(board,cur.s1,cur.w1,V);
            if(t>=tstate+tpop)
            {
                st = RIDING; tstate = t; tnext = -1.0;
                board.pos = surfer_board::STANDING;
                now.ts = t; now.x0 = board.x; now.y0 = board.y; now.H = V.zc-V.zt;
            }
        }
        else
        {
            while(!todo.empty() && t>=todo.front().t) {cur = todo.front().l; tover = t; todo.erase(todo.begin());}
            const bool f = t<tover+tfirst;
            c = steer(board,f ? cur.s1 : cur.s2,f ? cur.w1 : cur.w2,V);
        }

        const double xo = board.x, yo = board.y;
        board.step(p,c,h);
        if(board.air)
        {
            const surfer_wave::point q = W.at(board.x,board.y,std::min(tb,t+h));
            if(q.in) board.land(q);
            if(!board.air && board.vfall>vland) {finish(FELL,t); return;}
        }
        if(!std::isfinite(board.x+board.y+board.vx+board.vy)) {finish(FELL,t); return;}

        if(st==STANDING_UP || st==RIDING)
        {
            const double sp = std::hypot(board.vx,board.vy);
            if(st==RIDING)
            {
                now.way += std::hypot(board.x-xo,board.y-yo);
                now.vmax = std::max(now.vmax,sp);
                now.vsum += sp*h; now.tsum += h;
                now.slope = std::max(now.slope,std::hypot(p.zx,p.zy));
                now.load = std::max(now.load,board.nload);
                if(std::min(margin[0],margin[1])<4.0) now.pocket += h;
                const int r = board.lean>20.0*deg ? 1 : (board.lean<-20.0*deg ? -1 : 0);
                if(r!=0 && r!=railside) {if(railside!=0) ++now.turns; railside = r;}
                now.dir = (board.x-now.x0)*(-V.ny)+(board.y-now.y0)*V.nx>0.0 ? -1 : 1;
            }
            hdown = (p.z-V.zt)/std::max(0.1,V.zc-V.zt);
            if(board.dive>back) {finish(DIVED,t); return;}
            tbog = board.Vr<1.8 && !board.air ? tbog+h : 0.0;
            if(tbog>0.6) {finish(V.ok && V.sc>-0.5 ? LOST : FADED,t); return;}
            // the load on the legs, for longer than a blow
            if(board.nload>board.loadmax*1.15) {finish(FELL,t); return;}
            if(V.ok && V.sc>1.0) {finish(LOST,t); return;}
        }
        // the broken water has it
        const bool in = p.brk>0.5 || (st==RIDING && V.ok && margin[0]<0.3 && margin[1]<0.3);     // in it, or behind its front
        tbrk = in ? tbrk+h : 0.0;
        if(tbrk>0.30) {finish(st==PADDLING || st==STANDING_UP ? WASHED : CAUGHT,t); return;}
        if(depth<0.35) {finish(ASHORE,t); return;}
    }
}
