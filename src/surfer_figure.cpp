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

#include"surfer_figure.h"
#include<Eigen/Dense>
#include<cmath>
#include<algorithm>

namespace
{
    typedef Eigen::Vector3d vec;
    const double pi = 3.14159265358979323846;

    struct builder
    {
        surfer_figure &f;
        vec o, ex, ey, ez;                       // the frame of the board: forward, left, up
        double fac = 1.0;
        int point(const vec &a, int part)
        {
            const vec q = o+a(0)*ex+a(1)*ey+a(2)*ez;
            for(int c=0; c<3; ++c) f.xyz.push_back(float(q(c)));
            f.part.push_back(part);
            return int(f.part.size())-1;
        }
        // a tube with round ends
        void limb(const vec &a, const vec &b, double ra, double rb, int part, double flat = 1.0)
        {
            const int n = 10;
            vec d = b-a;
            const double l = std::max(1.0e-6,d.norm());
            d /= l;
            vec u = std::fabs(d(2))<0.9 ? vec(0,0,1).cross(d) : vec(0,1,0).cross(d);
            u.normalize();
            const vec w = d.cross(u);
            struct ring {double s, r;};
            const ring R[8] = {{-0.98*ra,0.15*ra},{-0.7*ra,0.71*ra},{0.0,ra},{0.33*l,ra+(rb-ra)*0.33},{0.67*l,ra+(rb-ra)*0.67},{l,rb},{l+0.7*rb,0.71*rb},{l+0.98*rb,0.15*rb}};
            int first = 0;
            for(int k=0; k<8; ++k)
            for(int i=0; i<n; ++i)
            {
                const double th = 2.0*pi*i/n;
                const int id = point(a+R[k].s*d+R[k].r*(std::cos(th)*u+flat*std::sin(th)*w),part);
                if(k==0 && i==0) first = id;
            }
            strip(first,8,n);
        }
        void strip(int first, int nr, int n)
        {
            for(int k=0; k+1<nr; ++k)
            for(int i=0; i<n; ++i)
            {
                const int a = first+k*n+i, b = first+k*n+(i+1)%n, c = a+n, e = b+n;
                const int t[6] = {a,b,e,a,e,c};
                f.tri.insert(f.tri.end(),t,t+6);
            }
        }
    };
}

void surfer_figure::add(const state &s)
{
    builder B{*this,vec(s.x,s.y,s.z),vec(1,0,0),vec(0,1,0),vec(0,0,1)};
    // the tangent plane, turned by the lean about the heading and by the trim
    vec n(-s.sx,-s.sy,1.0);
    n.normalize();
    vec e(s.hx,s.hy,s.hx*s.sx+s.hy*s.sy);
    e.normalize();
    vec l = n.cross(e);
    const double cl = std::cos(s.lean), sl = std::sin(s.lean);
    // to the left: the left rail goes down
    const vec n1 = cl*n+sl*l, l1 = cl*l-sl*n;
    const double ct = std::cos(s.trim), st = std::sin(s.trim);
    B.ex = ct*e+st*n1; B.ez = ct*n1-st*e; B.ey = l1;

    // the board: length Lb, 0.48 m wide, 6 cm thick, nose and tail rocker
    const int nr = 15, m = 12;
    int first = 0;
    for(int k=0; k<nr; ++k)
    {
        const double q = -1.0+2.0*k/(nr-1);                      // tail .. nose
        const double x = 0.5*s.Lb*q+0.10;
        const double w = 0.24*(q>0.0 ? std::pow(std::max(0.0,1.0-std::pow(q,2.2)),0.62) : std::pow(std::max(0.0,1.0-0.72*std::pow(-q,2.6)),0.8))+0.004;
        const double h = 0.030*std::sqrt(std::max(0.02,1.0-0.9*q*q));
        const double r = q>0.0 ? 0.13*q*q*q : 0.045*q*q;
        for(int i=0; i<m; ++i)
        {
            const double th = 2.0*pi*i/m;
            const int id = B.point(vec(x,w*std::cos(th),r+0.03+h*std::sin(th)),0);
            if(k==0 && i==0) first = id;
        }
    }
    B.strip(first,nr,m);
    for(int k=-1; k<=1; ++k)
    B.limb(vec(-0.62+(k==0 ? -0.12 : 0.12),0.13*k,0.02),vec(-0.72+(k==0 ? -0.12 : 0.12),0.145*k,-0.11),0.035,0.012,1,0.2);

    const double zb = 0.065;
    if(s.mode==0)
    {
        // sitting, the legs in the water
        B.limb(vec(-0.10,0,zb+0.10),vec(-0.08,0,zb+0.30),0.13,0.11,3,0.75);
        B.limb(vec(-0.08,0,zb+0.32),vec(-0.03,0,zb+0.60),0.12,0.14,4,0.7);
        for(int k=-1; k<=1; k+=2)
        {
            B.limb(vec(-0.05,0.10*k,zb+0.07),vec(0.22,0.30*k,zb+0.01),0.08,0.06,2);
            B.limb(vec(0.22,0.30*k,zb+0.01),vec(0.14,0.33*k,zb-0.42),0.055,0.04,2);
            B.limb(vec(-0.02,0.17*k,zb+0.62),vec(0.08,0.24*k,zb+0.36),0.05,0.04,2);
            B.limb(vec(0.08,0.24*k,zb+0.36),vec(0.26,0.12*k,zb+0.20),0.04,0.03,2);
        }
        B.limb(vec(0.0,0,zb+0.72),vec(0.01,0,zb+0.80),0.05,0.05,2);
        B.limb(vec(0.02,0,zb+0.88),vec(0.02,0,zb+0.93),0.095,0.085,2);
        B.limb(vec(0.0,0,zb+0.94),vec(0.0,0,zb+0.97),0.092,0.07,5);
        return;
    }
    if(s.mode==1)
    {
        // lying, crawling
        B.limb(vec(-0.42,0,zb+0.09),vec(-0.22,0,zb+0.10),0.11,0.11,3,1.4);
        B.limb(vec(-0.20,0,zb+0.11),vec(0.18,0,zb+0.20),0.11,0.13,4,1.5);
        B.limb(vec(0.34,0,zb+0.29),vec(0.38,0,zb+0.32),0.09,0.09,2);
        B.limb(vec(0.33,0,zb+0.33),vec(0.36,0,zb+0.36),0.085,0.07,5);
        for(int k=-1; k<=1; k+=2)
        {
            B.limb(vec(-0.45,0.09*k,zb+0.08),vec(-0.88,0.10*k,zb+0.06),0.075,0.05,2);
            B.limb(vec(-0.88,0.10*k,zb+0.06),vec(-1.28,0.10*k,zb+0.10),0.05,0.035,2);
            const double ph = 2.0*pi*0.9*s.t+(k>0 ? pi : 0.0);
            const double c = std::cos(ph), q = std::sin(ph);
            const vec sh(0.20,0.18*k,zb+0.20), el = sh+vec(0.28*c,0.10*k,0.16*q+0.02), ha = el+vec(0.26*c+0.06,0.02*k,0.20*q-0.06);
            B.limb(sh,el,0.045,0.04,2);
            B.limb(el,ha,0.038,0.028,2);
        }
        return;
    }
    // standing sideways: the feet over the fins and before the middle; the knees take the load; s.stand: getting up
    const double u = std::max(0.0,std::min(1.0,s.stand));
    const double crouch = std::max(0.55,std::min(1.0,0.98-0.18*s.load-0.10*std::fabs(s.lean)))*(0.45+0.55*u);
    const double hip = zb+0.10+0.80*crouch;
    // the body leans less than the board: against the turn at the hips
    const double in = 0.18*std::sin(s.lean);
    const vec H(-0.12,0.02+0.10*in,hip), C(-0.02,0.05+in,hip+0.42*(0.75+0.25*crouch)), N(0.05,0.05+1.2*in,C(2)+0.13);
    const double fx[2] = {-0.52,0.32};
    for(int k=0; k<2; ++k)
    {
        const vec F(fx[k],0.0,zb+0.03), J(H(0)+(k==0 ? -0.05 : 0.08),0.0,H(2)-0.02);
        // the knee by the lengths of thigh and shank (0.45 m)
        const vec D = F-J;
        const double L = std::max(0.05,std::min(0.895,D.norm())), b = std::sqrt(std::max(0.0,0.45*0.45-0.25*L*L));
        const vec K = J+0.5*D+b*vec(k==0 ? 0.25 : 0.55,0.80,0.0).normalized();
        B.limb(J,K,0.085,0.058,k==0 ? 3 : 3);
        B.limb(K,F,0.055,0.038,2);
        B.limb(F+vec(0,-0.05,-0.01),F+vec(0,0.16,-0.015),0.035,0.03,2,0.6);
    }
    B.limb(H+vec(0,0,-0.02),H+0.35*(C-H),0.125,0.115,3,0.85);
    B.limb(H+0.4*(C-H),C,0.115,0.14,4,0.8);
    B.limb(C+0.4*(N-C),N,0.055,0.05,2);
    const vec Hd = N+vec(0.05,0.02,0.10);
    B.limb(Hd-vec(0,0,0.03),Hd+vec(0.01,0,0.03),0.09,0.085,2);
    B.limb(Hd+vec(-0.015,-0.01,0.04),Hd+vec(-0.01,-0.01,0.07),0.09,0.065,5);
    // the arms out along the board, the front one low, up with the turn
    const double ar = 0.10+0.25*std::sin(s.lean);
    const vec S1 = C+vec(0.16,0.0,0.05), S2 = C+vec(-0.17,0.0,0.05);
    const vec E1 = S1+vec(0.24,0.12,-0.10-0.3*ar), E2 = S2+vec(-0.23,-0.02,0.03+0.4*ar);
    B.limb(S1,E1,0.048,0.04,2);  B.limb(E1,E1+vec(0.22,0.10,0.05-0.2*ar),0.038,0.028,2);
    B.limb(S2,E2,0.048,0.04,2);  B.limb(E2,E2+vec(-0.20,0.08,0.10+0.2*ar),0.038,0.028,2);
}

surfer_figure::state surfer_pose(const surfer_brain &b, const surfer_wave &W, double t)
{
    const surfer_board &d = b.board;
    const surfer_wave::point q = W.still(d.x,d.y);
    surfer_figure::state a;
    a.x = d.x; a.y = d.y; a.z = d.z;
    const double v = std::hypot(d.vx,d.vy);
    const int m = b.state();
    a.mode = m==surfer_brain::PADDLING ? 1 : (m==surfer_brain::STANDING_UP || m==surfer_brain::RIDING ? 2 : 0);
    if(v>0.8 && a.mode>0) {a.hx = d.vx/v; a.hy = d.vy/v;}
    a.sx = q.zx; a.sy = q.zy;
    a.lean = d.lean; a.load = d.nload;
    a.trim = a.mode==2 ? d.trim : 0.0;
    a.stand = m==surfer_brain::RIDING ? 1.0 : 0.4;
    a.t = t; a.Lb = d.Lb;
    return a;
}
