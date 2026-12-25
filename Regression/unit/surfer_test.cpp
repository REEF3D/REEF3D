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

// The surfer (Z 60) without a flow solver: the surface it sees, the board, the brain.
//   g++ -std=c++20 -O3 -I../../src surfer_test.cpp ../../src/surfer_wave.cpp ../../src/surfer_board.cpp ../../src/surfer_brain.cpp -o surfer_test && ./surfer_test

#include"surfer_brain.h"
#include<cstdio>
#include<cmath>
#include<functional>
#include<algorithm>

static int bad = 0, num = 0;
static void check(const char *what, double a, double b, double tol)
{
    ++num;
    const bool ok = std::fabs(a-b)<=tol;
    if(!ok) ++bad;
    std::printf("%s  %-74s %12.6g  %12.6g  (%.1e)\n",ok ? "ok  " : "FAIL",what,a,b,tol);
}
static void need(const char *what, bool ok, double v)
{
    ++num;
    if(!ok) ++bad;
    std::printf("%s  %-74s %12.6g\n",ok ? "ok  " : "FAIL",what,v);
}

static void fill(surfer_wave &W, double t, const std::function<double(double,double,double)> &e)
{
    surfer_wave::frame &f = W.next();
    for(int j=0; j<W.ny; ++j)
    for(int i=0; i<W.nx; ++i)
    {
        const int n = W.id(i,j);
        f.eta[n] = float(e(W.x0+(i+0.5)*W.dx,W.y0+(j+0.5)*W.dy,t));
        f.u[n] = f.v[n] = f.w[n] = f.brk[n] = 0.0f;
    }
    W.push(t);
}

// a wave of height H in the depth H/0.8 that travels in +x and breaks along a line at the peel angle a to its crest;
// sg = -1: mirrored in y
static void peel(surfer_wave &W, double t, double H, double a, int sg)
{
    const double h = H/0.8, c = std::sqrt(9.81*(h+H)), ye = c*t/std::tan(a);
    surfer_wave::frame &f = W.next();
    for(int j=0; j<W.ny; ++j)
    {
        const double y = sg*(W.y0+(j+0.5)*W.dy), d = y-ye;
        const double Hl = d<0.0 ? H*std::max(0.5,1.0+0.05*d) : H*(0.55+0.45*std::exp(-d/14.0));
        const double s = 0.30+0.60*(d<0.0 ? 1.0 : std::exp(-d/5.6)), kf = s/(0.77*Hl);
        for(int i=0; i<W.nx; ++i)
        {
            const double x = W.x0+(i+0.5)*W.dx-c*t, k = x>0.0 ? kf : 0.35*kf, q = 1.0/std::cosh(std::min(50.0,std::fabs(k*x)));
            const int n = W.id(i,j);
            const double z = Hl*q*q;
            f.eta[n] = float(z); f.u[n] = float(c*z/(h+z)); f.v[n] = f.w[n] = 0.0f;
            f.brk[n] = d<0.0 && x>-1.0 && x<1.6/kf ? 1.0f : 0.0f;
        }
    }
    W.push(t);
}

static surfer_brain::ride best(double H, double deg, double skill, int sg, double dy0 = 0.0)
{
    const double T = 14.0, a = deg*M_PI/180.0, c = std::sqrt(9.81*(H/0.8+H));
    surfer_wave W;
    const double L = c*T/std::tan(a)+70.0;
    W.size(int((c*T+60.0)/0.5),int(L/0.5),-30.0,sg>0 ? -20.0 : -20.0-(0.5*int(L/0.5)-40.0),0.5,0.5);
    std::vector<surfer_brain> S;
    for(double d=6.0+dy0; d<=26.0; d+=4.0)
    {
        surfer_brain b;
        b.setup(skill); b.Hmin = 0.3; b.hx = 25.0; b.hy = sg*(25.0/std::tan(a)+d);
        S.push_back(b);
    }
    for(double t=0.0; t<T; t+=0.05)
    {
        peel(W,t,H,a,sg);
        for(surfer_brain &b : S) if(b.rides.empty()) b.advance(W);
    }
    surfer_brain::ride r;
    for(surfer_brain &b : S)
    {
        const surfer_brain::ride &q = b.rides.empty() ? b.now : b.rides[0];
        if(q.tsum>r.tsum) r = q;
    }
    return r;
}

int main()
{
    // the surface: a quadratic form in space and time comes back exactly
    {
        surfer_wave W;
        W.size(40,40,0.0,0.0,0.5,0.5);
        auto e = [](double x, double y, double t) {return 0.3+0.1*x-0.05*y+0.02*x*x-0.01*x*y+0.015*y*y+0.2*t+0.04*x*t-0.3*t*t;};
        fill(W,0.0,e); fill(W,0.1,e); fill(W,0.25,e);
        const double x = 9.13, y = 8.71, t = 0.17;
        const surfer_wave::point p = W.at(x,y,t);
        check("surface: level",p.z,e(x,y,t),1.0e-5);
        check("surface: slope in x",p.zx,0.1+0.04*x-0.01*y+0.04*t,1.0e-5);
        check("surface: slope in y",p.zy,-0.05-0.01*x+0.03*y,1.0e-5);
        check("surface: curvature xx",p.zxx,0.04,2.0e-4);
        check("surface: curvature xy",p.zxy,-0.01,2.0e-4);
        check("surface: rate",p.zt,0.2+0.04*x-0.6*t,1.0e-4);
        check("surface: rate of the slope",p.zxt,0.04,1.0e-4);
        check("surface: acceleration",p.ztt,-0.6,2.0e-3);
    }
    // the eyes: speed and direction of an oblique crest
    {
        surfer_wave W;
        W.size(120,120,0.0,0.0,0.5,0.5);
        const double c = 6.0, th = 25.0*M_PI/180.0;
        auto e = [&](double x, double y, double t) {const double s = (x-30.0)*std::cos(th)+(y-30.0)*std::sin(th)-c*t; return 1.5/std::pow(std::cosh(0.35*s),2);};
        fill(W,0.0,e); fill(W,0.05,e); fill(W,0.10,e);
        const surfer_wave::view v = W.look(32.0,31.0,12.0);
        check("eyes: speed of the crest [m/s]",v.c,c,0.12);
        check("eyes: direction [deg]",std::atan2(v.ny,v.nx)*180.0/M_PI,25.0,0.3);
        check("eyes: height of the wave [m]",v.zc-v.zt,1.5,0.05);
        check("eyes: the crest behind the surfer [m]",v.sc,c*0.1-2.0*std::cos(th)-1.0*std::sin(th),0.30);
        check("eyes: steepest slope",v.slope,0.77*1.5*0.35,0.03);
    }
    // the board
    {
        surfer_board b;
        b.setup();
        check("board: lift coefficient of Savitsky (1964), 4 deg, 2 beams, Cv 4",surfer_board::savitsky_CL(4.0,2.0,4.0),4.59479*(0.0120*std::sqrt(2.0)+0.0055*std::pow(2.0,2.5)/16.0),1.0e-5);
        double lam, tau;
        const double D = b.planing_drag(7.0,b.m*b.g,0.0,&lam,&tau);
        const double q = 0.5*b.rho*49.0*b.B*b.B;
        check("board: the plate carries the weight at 7 m/s, lift/weight",surfer_board::savitsky_CL(tau*180.0/M_PI,lam,7.0/std::sqrt(b.g*b.B))*q/(b.m*b.g),1.0,0.03);
        need("board: lift/drag at 7 m/s between 4 and 9",b.m*b.g/D>4.0 && b.m*b.g/D<9.0,b.m*b.g/D);

        // down a plane slope at rest: the speed settles where the weight along the slope is the drag of water, fins and air
        surfer_wave::point p;
        p.in = true; p.zx = -0.25;
        b.pos = surfer_board::STANDING;
        b.vx = 6.0;
        surfer_board::control c;
        for(int i=0; i<12000; ++i) b.step(p,c,0.005);
        const double s = std::sqrt(1.0+0.0625), V = b.vx*s;
        const double Dw = b.planing_drag(V,b.m*b.g/s,0.0)+0.5*b.rho*V*V*b.Af*0.012;
        const double Da = 0.6*b.CdA*b.vx*b.vx;
        check("board: steady speed down a slope 1:4, weight along the slope [N]",b.m*b.g*0.25/s,Dw+Da*s,1.0);

        // floating on water that goes up and down: the load is that of the vertical acceleration
        surfer_board f;
        f.setup();
        p = surfer_wave::point(); p.in = true; p.ztt = 2.0;
        for(int i=0; i<400; ++i) f.step(p,c,0.005);
        check("board: load on a rising surface",f.nload,(f.g+2.0)/f.g,1.0e-6);

        // the surface falls away: it flies and comes back with the speed of the fall
        f.put(p,0.0,0.0);
        p.ztt = -30.0;
        for(int i=0; i<200 && !f.air; ++i) f.step(p,c,0.005);
        need("board: flies when the surface falls faster than it can",f.air,1.0);
        f.z = 0.5; f.vz = 0.0;
        surfer_wave::point w; w.in = true;
        int n = 0;
        while(f.air && n<1000) {f.step(w,c,0.005); f.land(w); ++n;}
        check("board: speed at the landing from 0.5 m [m/s]",f.vfall,std::sqrt(2.0*9.81*0.5),0.06);

        // a lean of 45 deg on flat water: the circle v^2/(g tan)
        surfer_board k;
        k.setup();
        k.pos = surfer_board::STANDING; k.vx = 8.0; k.leanmax = 0.9; k.lean = M_PI/4.0; c.lean = M_PI/4.0;
        const double a0 = std::atan2(k.vy,k.vx);
        double vm = 0.0;
        for(int i=0; i<40; ++i) {k.step(w,c,0.005); vm += std::hypot(k.vx,k.vy)/40.0;}
        const double rate = (std::atan2(k.vy,k.vx)-a0)/0.2;
        check("board: rate of the turn at a lean of 45 deg [rad/s]",rate,k.g/vm,0.03);
    }
    // the brain
    {
        const surfer_brain::ride a = best(1.5,60.0,8.0,1);
        need("brain: a professional rides a 1.5 m wave that peels at 60 deg, > 7 s",a.tsum>7.0,a.tsum);
        need("brain: along the crest it keeps up with the breaking, > 6 m/s over the ground",a.tsum>0.0 && a.vsum/a.tsum>6.0,a.tsum>0.0 ? a.vsum/a.tsum : 0.0);
        const surfer_brain::ride m = best(1.5,60.0,8.0,-1);
        need("brain: the mirrored wave is ridden as well, > 7 s",m.tsum>7.0,m.tsum);
        need("brain: to the left on the one (seen by the surfer), to the right on the other",a.dir==-1 && m.dir==1,a.dir-m.dir);
        const surfer_brain::ride b = best(1.5,15.0,8.0,1);
        need("brain: nobody makes a wave that closes out (15 deg), < 3 s",b.tsum<3.0,b.tsum);
        const surfer_brain::ride g = best(1.5,45.0,2.0,1);
        need("brain: a learner does not make 45 deg, < 4 s",g.tsum<4.0,g.tsum);
        const surfer_brain::ride h = best(1.0,80.0,2.0,1);
        need("brain: but a slow 1 m wave (80 deg), > 4 s",h.tsum>4.0,h.tsum);
    }
    std::printf("%d checks, %d failed\n",num,bad);
    return bad>0;
}
