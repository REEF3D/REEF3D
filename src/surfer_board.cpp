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

#include"surfer_board.h"
#include<cmath>
#include<algorithm>

namespace
{
    const double deg = 3.14159265358979323846/180.0;
}

double surfer_board::savitsky_CL(double t, double lam, double Cv)
{
    return std::pow(t,1.1)*(0.0120*std::sqrt(lam) + 0.0055*std::pow(lam,2.5)/(Cv*Cv));
}

double surfer_board::plate(double V, double Lift, double tau, double &lam) const
{
    const double q = 0.5*rho*V*V, CL = Lift/(q*B*B), Cv = V/std::sqrt(g*B), t = tau/deg;
    const double lmax = 0.80*Lb/B;          // the nose stays out
    if(savitsky_CL(t,lmax,Cv)<CL) {lam = lmax; return 1.0e9;}
    double a = 0.02, b = lmax;
    for(int it=0; it<40; ++it)
    {
        const double c = 0.5*(a+b);
        if(savitsky_CL(t,c,Cv)<CL) a = c; else b = c;
    }
    lam = 0.5*(a+b);
    const double Re = std::max(1.0e4,V*lam*B/1.1e-6);
    const double lg = std::log10(Re)-2.0;
    const double Cf = 0.075/(lg*lg) + 0.0004;
    return Lift*std::tan(tau) + Cf*q*lam*B*B/std::cos(tau);
}

void surfer_board::setup()
{
    tD.assign(NV*NL,0.0f); tT.assign(NV*NL,0.0f); tW.assign(NV*NL,0.0f);
    for(int j=0; j<NL; ++j)
    for(int i=0; i<NV; ++i)
    {
        const double V = Vmin*std::pow(Vmax/Vmin,double(i)/(NV-1));
        const double Lift = Lmin*std::pow(Lmax/Lmin,double(j)/(NL-1));
        double best = 1.0e9, tb = 16.0*deg, lb = 0.80*Lb/B;
        for(double t=1.5; t<=16.0; t+=0.1)
        {
            double lam;
            const double D = plate(V,Lift,t*deg,lam);
            if(D<best) {best = D; tb = t*deg; lb = lam;}
        }
        // not carried by the speed at any trim: the tail sinks
        if(best>1.0e8) best = 4.0*Lift;
        tD[j*NV+i] = best; tT[j*NV+i] = tb; tW[j*NV+i] = lb;
    }
}

double surfer_board::planing_drag(double V, double Lift, double extra, double *lam, double *tau) const
{
    const double a = std::max(0.0,std::min(NV-1.001,std::log(std::max(V,Vmin)/Vmin)/std::log(Vmax/Vmin)*(NV-1)));
    const double b = std::max(0.0,std::min(NL-1.001,std::log(std::max(Lift,Lmin)/Lmin)/std::log(Lmax/Lmin)*(NL-1)));
    const int i = int(a), j = int(b);
    const double f = a-i, h = b-j;
    auto T = [&](const std::vector<float> &t)
    {return (1.0-h)*((1.0-f)*t[j*NV+i]+f*t[j*NV+i+1]) + h*((1.0-f)*t[(j+1)*NV+i]+f*t[(j+1)*NV+i+1]);};
    const double t0 = T(tT);
    double D = T(tD);
    if(Lift<Lmin) D *= std::max(0.0,Lift)/Lmin;
    if(lam) *lam = T(tW);
    if(tau) *tau = t0+extra;
    return D + Lift*(std::tan(t0+extra)-std::tan(t0));
}

double surfer_board::board_drag(double V, double Lift, double extra, double *lam, double *tau) const
{
    // the floating board: lying on 1.9 m 2 m/s take 150 W, less on a longer one, standing it sinks to the knees
    const double Df = (pos==PRONE ? 18.75*1.90/Lb : 60.0)*V*V;
    const double Dp = planing_drag(V,Lift,extra,lam,tau);
    return std::min(Df,Dp);
}

void surfer_board::put(const surfer_wave::point &p, double xs, double ys)
{
    x = xs; y = ys; z = p.z;
    vx = p.u; vy = p.v; vz = p.zt+p.zx*vx+p.zy*vy;
    lean = 0.0; nload = 1.0; air = false; vfall = 0.0; pos = PRONE;
    Vr = drag = side = wetted = trim = dive = 0.0;
}

void surfer_board::land(const surfer_wave::point &p)
{
    if(!air || z>p.z) return;
    const double ws = p.zt+p.zx*vx+p.zy*vy;
    vfall = std::max(0.0,ws-vz);
    air = false;
    z = p.z; vz = ws;
    nload = 1.0+vfall/(g*std::max(legs,0.02));
}

void surfer_board::step(const surfer_wave::point &p, const control &c, double h)
{
    // the lean follows the rider
    const double lm = pos==STANDING ? leanmax : (pos==POPUP ? leanpop : 0.0);
    const double lw = std::max(-lm,std::min(lm,c.lean));
    lean += std::max(-rollrate*h,std::min(rollrate*h,lw-lean));

    const double s2 = 1.0+p.zx*p.zx+p.zy*p.zy, s = std::sqrt(s2);
    const double nx = -p.zx/s, ny = -p.zy/s, nz = 1.0/s;
    const double kap = p.ztt + 2.0*(vx*p.zxt+vy*p.zyt) + vx*vx*p.zxx + 2.0*vx*vy*p.zxy + vy*vy*p.zyy;

    if(air)
    {
        x += vx*h; y += vy*h; vz -= g*h; z += vz*h;
        nload = 0.0; normal = side = 0.0;
        drag = 0.0;
        return;                 // then land(), with the surface at the new place
    }

    // the load: the legs take the short part of the vertical acceleration of the surface
    const double nw = (g+kap)/g;
    const double a = legs>0.0 ? 1.0-std::exp(-h/legs) : 1.0;
    nload += a*(nw-nload);
    if(nload<=0.0)
    {
        air = true;
        vz = p.zt+p.zx*vx+p.zy*vy;
        z = p.z;
        nload = 0.0;
        return;
    }
    const double N = m*g*nload/s;

    // the speed through the water, in the tangent plane
    const double ws = p.zt+p.zx*vx+p.zy*vy, ww = p.zt+p.zx*p.u+p.zy*p.v;
    double rx = vx-p.u, ry = vy-p.v, rz = ws-ww;
    Vr = std::sqrt(rx*rx+ry*ry+rz*rz);
    double tx = 0.0, ty = 0.0;
    if(Vr>1.0e-6)
    {
        rx /= Vr; ry /= Vr; rz /= Vr;
        // to the left of the motion: n x r
        const double lx = ny*rz-nz*ry, ly = nz*rx-nx*rz;
        const double q = 0.5*rho*Vr*Vr;
        double S = 0.0;
        if(pos!=PRONE)
        {
            S = N*std::tan(lean);
            const double Sm = 2.0*q*Af;           // half on the fins, up to a lift coefficient of 1
            S = std::max(-Sm,std::min(Sm,S));
        }
        const double Lift = std::sqrt(N*N+S*S);
        double D = board_drag(Vr,Lift,(pos==PRONE ? 0.0 : dtrim)+c.stall,&wetted,&trim);
        const double cf = q>0.0 ? 0.5*std::fabs(S)/(q*Af) : 0.0;
        D += q*Af*(0.012+cf*cf/(3.14159265*3.0*0.9));
        D = std::min(D,0.5*m*Vr/h);
        // pumping: the work of the legs against the changing load, as a mean thrust along the way; not on the edge of a hard turn
        if(pos==STANDING && c.pump>0.0)
        D -= c.pump*std::min(90.0,pump/std::max(Vr,1.0))*std::max(0.0,1.0-std::fabs(lean)/0.9);
        side = S; drag = D;
        tx = -D*rx+S*lx; ty = -D*ry+S*ly;
    }
    if(pos==PRONE)
    {
        // the board keeps its direction: drifting sideways through the water is hard
        const double cx = c.px, cy = c.py;
        const double lat = -(vx-p.u)*cy+(vy-p.v)*cx;
        const double Fl = std::min(150.0*std::fabs(lat),0.5*m/h)*lat;
        tx += Fl*cy; ty -= Fl*cx;
        if(c.paddle>0.0)
        {
            const double va = std::max(0.0,(vx-p.u)*cx+(vy-p.v)*cy);
            const double P = c.paddle*std::min(110.0,power/std::max(va,0.3))*std::max(0.0,1.0-std::max(0.0,va-2.5)/2.0);   // the arms are too slow above 4.5 m/s
            tx += P*cx; ty += P*cy;
        }
    }
    normal = N;

    // the air at rest
    const double va = std::sqrt(vx*vx+vy*vy), Fa = 0.6*(pos==PRONE ? 0.4 : 1.0)*CdA*va;
    tx -= Fa*vx; ty -= Fa*vy;

    // m a = N n - m g z + T, horizontal components; the vertical one follows from the surface
    vx += h*(N*nx+tx)/m;
    vy += h*(N*ny+ty)/m;
    x += h*vx; y += h*vy;
    z = p.z; vz = ws;
    // the nose: the surface 1 m ahead of the wetted middle against the tangent plane, the rocker and the trim
    const double vh = std::max(1.0e-6,va);
    const double dx = vx/vh, dy = vy/vh;
    const double cur = p.zxx*dx*dx+2.0*p.zxy*dx*dy+p.zyy*dy*dy;
    const double ln = 0.55*Lb;
    dive = Vr>2.5 ? 0.5*cur*ln*ln - (0.12+ln*std::tan(std::max(trim,0.0)+0.10)) : -1.0;   // 0.10 rad: the weight goes back
}
