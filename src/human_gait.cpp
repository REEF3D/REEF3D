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

#include"human_gait.h"
#include<cmath>
#include<algorithm>

namespace
{
    // mean, cosine and sine of each harmonic [deg], each c0 + c1 u + c2 u^2 with u = (vh-0.43)/0.26; the hip against the vertical of an
    // upright pelvis (the tilt of the pelvis taken off), flexion positive; the ankle: toes up positive
    const double hip[11][3] = {{7.03,0.45,-1.66},{21.02,5.90,-1.05},{-3.38,-1.57,0.26},{-3.66,-1.95,1.55},{-0.78,1.99,-0.77},{-0.03,0.08,-0.35},
        {1.71,0.44,-0.72},{-0.21,-0.28,0.00},{-0.08,0.01,0.01},{-0.27,0.00,0.12},{0.25,0.04,-0.17}};
    const double knee[17][3] = {{22.91,3.71,-3.15},{-2.11,1.08,2.40},{-18.72,-2.53,0.25},{-13.68,-2.13,2.07},{7.40,4.72,-2.92},
        {-0.40,0.20,-0.78},{4.48,-0.06,-0.77},{-0.79,-0.78,0.27},{0.50,-0.08,0.01},{-0.56,-0.04,0.28},{0.73,0.10,-0.32},{0.08,-0.02,-0.06},
        {0.19,-0.15,-0.11},{-0.04,-0.04,0.04},{0.01,-0.04,0.00},{0.05,0.03,-0.00},{0.03,-0.01,-0.03}};
    const double ankle[17][3] = {{0.63,-2.28,0.30},{-2.26,4.43,0.37},{6.84,2.91,-2.89},{0.73,-2.62,-1.46},{-7.20,-2.02,1.77},{-4.66,-0.08,1.78},
        {0.95,1.87,-0.80},{2.25,0.71,-1.61},{0.28,-1.27,-0.41},{-0.46,-0.74,0.41},{-1.41,0.10,1.12},{0.23,0.39,0.07},{0.49,0.06,-0.56},
        {0.52,-0.15,-0.38},{-0.45,-0.21,0.34},{-0.04,-0.00,0.23},{-0.06,0.16,0.04}};
    const double yaw[7][3] = {{0.00,0.00,0.00},{3.83,2.53,0.63},{2.17,-1.32,0.38},{0.00,0.00,0.00},{0.00,0.00,0.00},{0.40,0.30,0.20},
        {-0.38,-0.43,0.24}};
    const double list[7][3] = {{0.00,0.00,0.00},{1.95,0.49,0.36},{2.21,1.85,0.24},{0.00,0.00,0.00},{0.00,0.00,0.00},{-1.21,-0.29,0.39},
        {0.22,-0.17,-0.43}};
    const double chest[7][3] = {{0.00,0.00,0.00},{-2.89,1.04,0.00},{-0.32,-0.87,0.00},{0.00,0.00,0.00},{0.00,0.00,0.00},{0.67,0.35,0.00},{-0.28,-0.88,0.00}};
    const double lean[7][3] = {{0.00,0.00,0.00},{-1.27,-0.22,0.00},{-1.42,-2.50,0.00},{0.00,0.00,0.00},{0.00,0.00,0.00},{0.34,0.41,0.00},{-0.01,-0.07,0.00}};
    const double shoulder[5][3] = {{-5.14,2.36,0.00},{-11.49,-13.42,0.00},{-1.81,-5.24,0.00},{1.19,-0.37,0.00},{-1.00,-0.47,0.00}};
    const double away[5][3] = {{3.76,0.16,0.00},{-3.29,-3.19,0.00},{-0.26,-1.76,0.00},{0.88,0.93,0.00},{-0.10,1.17,0.00}};
    const double twist[5][3] = {{9.22,7.34,0.00},{14.80,23.15,0.00},{7.28,15.64,0.00},{-0.91,3.05,0.00},{4.18,6.06,0.00}};
    const double elbow[7][3] = {{30.24,1.66,0.00},{-10.83,-15.07,0.00},{-5.03,-11.35,0.00},{2.57,-0.30,0.00},{0.50,5.52,0.00},{0.55,1.44,0.00},{-0.17,0.36,0.00}};

    template<int N> void at_speed(const double (&c)[N][3], double u, double *r)
    {
        for(int k=0; k<N; ++k) r[k] = (c[k][0] + u*(c[k][1] + u*c[k][2]))*3.14159265358979323846/180.0;
    }
}

void human_gait::set(const human_body *b, double speed)
{
    vh = std::max(0.15,std::min(0.72,speed/std::sqrt(b->g*b->leg)));
    const double u = (vh-0.43)/0.26;
    at_speed(::hip,u,ch); at_speed(::knee,u,ck); at_speed(::ankle,u,ca); at_speed(::yaw,u,cy); at_speed(::list,u,cl);
    at_speed(::chest,u,cc); at_speed(::lean,u,cb); at_speed(::shoulder,u,cs); at_speed(::away,u,cw); at_speed(::twist,u,ct); at_speed(::elbow,u,ce);
    T = 1.0/((0.567 + u*(0.2076 - 0.0214*u))*std::sqrt(b->g/b->leg));
    off = 0.5908 + u*(-0.0556 + 0.0294*u);
    L1 = b->thigh_l; L2 = b->shank_l; ah = b->ankle_h; xm = b->solec(0); ls = b->sole_l;
}

double human_gait::series(const double *c, int m, double ph)
{
    const double a = 2.0*3.14159265358979323846*ph, c1 = std::cos(a), s1 = std::sin(a);
    double r = c[0], cm = c1, sm = s1;
    for(int k=0; k<m; ++k)
    {
        r += c[1+2*k]*cm + c[2+2*k]*sm;
        const double t = cm*c1-sm*s1; sm = sm*c1+cm*s1; cm = t;
    }
    return r;
}

human_gait::foot human_gait::at(double ph) const
{
    const double t = hip(ph), s = t-knee(ph), f = s+ankle(ph);      // thigh, shank: ahead; foot: toes up
    const double xa = L1*std::sin(t)+L2*std::sin(s), za = -L1*std::cos(t)-L2*std::cos(s);
    foot r;
    r.x = xa + xm*std::cos(f) + ah*std::sin(f);
    r.z = za + xm*std::sin(f) - ah*std::cos(f);
    r.pitch = -f;
    r.low = r.z - ls*std::fabs(std::sin(f));
    return r;
}

double human_gait::height(double ph) const
{
    double p = ph-0.5*std::floor(2.0*ph);
    if(p>0.25) p -= 0.5;
    // p: since the landing of the one leg, the other one half a cycle on
    double w = std::max(0.0,std::min(1.0,(p+0.05)/0.13));
    w = w*w*(3.0-2.0*w);
    return -(w>0.0 ? w*at(p).low : 0.0) - (w<1.0 ? (1.0-w)*at(p+0.5).low : 0.0);
}
