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
Author: Hans Bihs
--------------------------------------------------------------------*/

#include"fnpf_ice.h"
#include"lexer.h"
#include<iomanip>
#include<algorithm>

// Large loose floes at a ship hull (L > 2*l, l the characteristic length, Lu et al. 2016, Cold Reg. Sci. Technol. 123).
//
// The hull breaks cusps out of such a floe as out of level ice, so it does not stay convex. From its first contact
// with the hull on it is a plate: a set of convex parts with frozen = 1 and the same number plate > 0, rigidly joined.
// A plate drifts and turns in the plane under the water drag, the hull and the contact with other ice, it stays
// level at its floating position. It splits as a whole along the heading when the horizontal load of the hull reaches
//     F = C*K_IC*h*sqrt(D),   D = 2*sqrt(area/pi)   (A 392)
// and it falls apart where the cuts leave no connection. What is left with L <= l are loose floes again. For the unconfined floe Lu et al. (2015, Cold Reg. Sci.
// Technol. 110) give C = 0.36 or so on the total load, about 0.9 for a floe held at its sides by other ice.
//
// Not included: heave and tilt of the plate, its bending in waves.

void fnpf_ice::plates(map<int,ice_plate> &pl) const
{
    pl.clear();

    for(size_t f=0; f<floe.size(); ++f)
    {
    const fnpf_ice_floe &fl = floe[f];
    if(fl.type!=0 || fl.frozen==0 || fl.plate<=0)
    continue;
    ice_plate &P = pl[fl.plate];
    P.part.push_back(int(f));
    P.m += fl.mass;
    P.area += fl.area;
    P.x += fl.mass*fl.x[0];
    P.y += fl.mass*fl.x[1];
    P.u += fl.mass*fl.v[0];
    P.v += fl.mass*fl.v[1];
    P.w = fl.w[2];
    }

    for(auto &kv : pl)
    {
    ice_plate &P = kv.second;
    P.x /= P.m;
    P.y /= P.m;
    P.u /= P.m;
    P.v /= P.m;
    for(int f : P.part)
    P.I += floe[f].Ib[2][2] + floe[f].mass*(pow(floe[f].x[0]-P.x,2.0) + pow(floe[f].x[1]-P.y,2.0));
    }
}

void fnpf_ice::plate_move(const ice_plate &P, double u, double v, double w, double t)
{
    // new velocity of the plate, and a displacement of t times the change of the velocity (t < 0: |t| times the
    // new velocity)
    const double tau = fabs(t);
    const double du = t<0.0 ? u : u-P.u;
    const double dv = t<0.0 ? v : v-P.v;
    const double dw = t<0.0 ? w : w-P.w;
    const double ca=cos(tau*dw), sa=sin(tau*dw);
    const double ch=cos(0.5*tau*dw), sh=sin(0.5*tau*dw);
    const double xn=P.x+tau*du, yn=P.y+tau*dv;

    for(int f : P.part)
    {
    fnpf_ice_floe &fl = floe[f];
    const double rx=fl.x[0]-P.x, ry=fl.x[1]-P.y;
    const double sx=ca*rx-sa*ry, sy=sa*rx+ca*ry;
    fl.x[0] = xn+sx;
    fl.x[1] = yn+sy;
    const double q0=fl.q[0], q3=fl.q[3];
    fl.q[0] = ch*q0 - sh*q3;
    fl.q[1] = fl.q[2] = 0.0;
    fl.q[3] = ch*q3 + sh*q0;
    quat_normalize(fl.q);
    fl.v[0] = u - w*sy;
    fl.v[1] = v + w*sx;
    fl.v[2] = 0.0;
    fl.w[0] = fl.w[1] = 0.0;
    fl.w[2] = w;
    }
}

void fnpf_ice::plate_free(lexer *p, map<int,ice_plate> &pl)
{
    // free motion of the plates over the step: hydrodynamic load of their parts, form drag of the plate as a whole
    const double dt = p->dt;

    for(auto &kv : pl)
    {
    ice_plate &P = kv.second;
    double Fx=0.0,Fy=0.0,Mz=0.0;
    for(int f : P.part)
    {
    const fnpf_ice_floe &fl = floe[f];
    Fx += fl.F[0];
    Fy += fl.F[1];
    Mz += fl.M[2] + (fl.x[0]-P.x)*fl.F[1] - (fl.x[1]-P.y)*fl.F[0];
    }
    const fnpf_ice_floe &f0 = floe[P.part[0]];
    const double b = sqrt(P.area);
    const double kd = 0.5*rhow*Ce*draft_eff(f0)*b;
    const double u = (P.u + dt*Fx/P.m)/(1.0 + dt*kd*sqrt(P.u*P.u+P.v*P.v)/P.m);
    const double v = (P.v + dt*Fy/P.m)/(1.0 + dt*kd*sqrt(P.u*P.u+P.v*P.v)/P.m);
    const double w = (P.w + dt*Mz/P.I)/(1.0 + dt*kd*b*b*b/16.0*fabs(P.w)/P.I);
    plate_move(P,u,v,w,-dt);
    }
}

int fnpf_ice::plate_new() const
{
    int n=0;
    for(const auto &fl : floe)
    n = MAX(n,MAX(fl.plate,fl.from));
    return n+1;
}

void fnpf_ice::plate_make(fnpf_ice_floe &fl)
{
    double roll,pitch,yaw;
    quat_to_euler(fl.q,roll,pitch,yaw);
    fl.q[0] = cos(0.5*yaw);
    fl.q[1] = fl.q[2] = 0.0;
    fl.q[3] = sin(0.5*yaw);
    fl.x[2] = wd - fl.rho*fl.h/rhow + 0.5*fl.h;
    fl.v[2] = fl.w[0] = fl.w[1] = 0.0;
    fl.plate = plate_new();
    fl.frozen = 1;
    fl.seed = fl.id+1;
    kinematics(fl);
    sheetcut = 1;
}

void fnpf_ice::put_part(fnpf_ice_floe &fl)
{
    // parts of the sheet and of the plates use the freed entries of the list first
    if(!sheetfree.empty())
    {
    fl.id = sheetfree.back();
    sheetfree.pop_back();
    floe[fl.id] = fl;
    }
    else
    {
    fl.id = int(floe.size());
    floe.push_back(fl);
    }
}

void fnpf_ice::plate_split(lexer *p, const fnpf_ice_floe &hl, int plate, double F)
{
    // crack through the plate along the heading of the hull, from the contact point (hl.x)
    const double nx=-hl.hd[1], ny=hl.hd[0];
    const double s=nx*hl.x[0]+ny*hl.x[1];

    vector<int> list;
    double A=0.0, h=0.0;
    for(size_t f=0; f<floe.size(); ++f)
    if(floe[f].type==0 && floe[f].frozen && floe[f].plate==plate)
    {
    list.push_back(int(f));
    A += floe[f].area;
    h = floe[f].h;
    }
    const double Fs = Csplit*KIC*h*sqrt(2.0*sqrt(A/PI));

    if(list.empty() || KIC<=0.0 || F<Fs)
    return;

    vector<double> px,py,ax,ay,bx,by;
    double Ap=0.0;
    for(int f : list)
    {
    world_polygon(floe[f],px,py);
    clip_halfplane(px,py,nx,ny,s,1.0,ax,ay);
    fnpf_ice_floe q;
    if(ax.size()<3)
    continue;
    q.bx=ax;
    q.by=ay;
    geometry(q);
    Ap += q.area;
    }
    // no slivers
    if(MIN(Ap,A-Ap)<0.05*A)
    return;

    const int np=plate_new();
    vector<fnpf_ice_floe> add;
    for(int f : list)
    {
        world_polygon(floe[f],px,py);
        clip_halfplane(px,py,nx,ny,s, 1.0,ax,ay);
        clip_halfplane(px,py,nx,ny,s,-1.0,bx,by);

        auto piece = [&](const vector<double> &x, const vector<double> &y, int pl)
        {
            double a=0.0,cx=0.0,cy=0.0;
            const int n=int(x.size());
            for(int i=0; i<n; ++i)
            {
            const int j=(i+1)%n;
            const double c=(x[i]-x[0])*(y[j]-y[0])-(x[j]-x[0])*(y[i]-y[0]);
            a+=0.5*c;
            cx+=(x[i]+x[j]-2.0*x[0])*c;
            cy+=(y[i]+y[j]-2.0*y[0])*c;
            }
            if(n<3 || a<1.0e-5)
            return;
            cx=x[0]+cx/(6.0*a);
            cy=y[0]+cy/(6.0*a);
            const fnpf_ice_floe &sr=floe[f];
            fnpf_ice_floe q=sr;
            q.plate=pl;
            q.bx=x;
            q.by=y;
            for(int i=0; i<n; ++i)
            {
            q.bx[i]-=cx;
            q.by[i]-=cy;
            }
            q.q[0]=1.0;
            q.q[1]=q.q[2]=q.q[3]=0.0;
            geometry(q);
            q.x[0]=cx;
            q.x[1]=cy;
            q.v[0]=sr.v[0]-sr.w[2]*(cy-sr.x[1]);
            q.v[1]=sr.v[1]+sr.w[2]*(cx-sr.x[0]);
            kinematics(q);
            add.push_back(q);
        };
        piece(ax,ay,np);
        piece(bx,by,plate);
        floe[f].type=2;
        sheetfree.push_back(f);
    }
    nfloe += int(add.size())-int(list.size());
    for(auto &q : add)
    put_part(q);

    ++nbreak;
    sheetcut = 1;
    if(breakout.is_open())
    breakout<<setprecision(9)<<p->simtime+p->dt<<" "<<-plate<<" "<<-np<<" 6 "<<F<<" "<<Fs<<" "<<A-Ap<<" "<<Ap<<endl;
    cout<<mdl<<" ice: large floe split at t = "<<p->simtime+p->dt<<", "<<A-Ap<<" m2 and "<<Ap<<" m2"<<endl;
}

void fnpf_ice::plate_connect(int plate)
{
    // parts that are not connected any more are plates of their own
    vector<int> list;
    vector<vector<double>> X,Y;
    double h=0.0;
    for(size_t f=0; f<floe.size(); ++f)
    if(floe[f].type==0 && floe[f].frozen && floe[f].plate==plate)
    {
    list.push_back(int(f));
    X.emplace_back();
    Y.emplace_back();
    world_polygon(floe[f],X.back(),Y.back());
    h=floe[f].h;
    }

    auto joined = [&](int i, int j)
    {
        const fnpf_ice_floe &a=floe[list[i]], &b=floe[list[j]];
        if(pow(a.x[0]-b.x[0],2.0)+pow(a.x[1]-b.x[1],2.0) > pow(a.rbound+b.rbound,2.0))
        return false;
        double L=0.0;
        const int n=int(X[i].size()), m=int(X[j].size());
        for(int k=0; k<n; ++k)
        {
            const int k2=(k+1)%n;
            double ex=X[i][k2]-X[i][k], ey=Y[i][k2]-Y[i][k];
            const double len=sqrt(ex*ex+ey*ey);
            if(len<1.0e-9)
            continue;
            ex/=len;
            ey/=len;
            for(int r=0; r<m; ++r)
            {
            const int r2=(r+1)%m;
            const double x0=X[j][r]-X[i][k], y0=Y[j][r]-Y[i][k], x1=X[j][r2]-X[i][k], y1=Y[j][r2]-Y[i][k];
            if(fabs(ex*y0-ey*x0)>1.0e-4 || fabs(ex*y1-ey*x1)>1.0e-4)
            continue;
            const double t0=ex*x0+ey*y0, t1=ex*x1+ey*y1;
            L += MAX(0.0, MIN(len,MAX(t0,t1)) - MAX(0.0,MIN(t0,t1)));
            }
        }
        return L>0.02*h;
    };

    const int n=int(list.size());
    vector<int> comp(n,0),st;
    int nc=0;
    for(int i=0; i<n; ++i)
    if(comp[i]==0)
    {
        ++nc;
        comp[i]=nc;
        st.assign(1,i);
        while(!st.empty())
        {
        const int u=st.back();
        st.pop_back();
        for(int j=0; j<n; ++j)
        if(comp[j]==0 && joined(u,j))
        {
        comp[j]=nc;
        st.push_back(j);
        }
        }
    }

    const int first=plate_new();
    for(int i=0; i<n; ++i)
    if(comp[i]>1)
    floe[list[i]].plate=first+comp[i]-2;
    if(nc>1)
    sheetcut=1;

    // remains of the size of the broken pieces: loose floes, slivers are crushed ice
    for(int c=1; c<=nc; ++c)
    {
        double A=0.0;
        for(int i=0; i<n; ++i)
        if(comp[i]==c)
        A += floe[list[i]].area;
        if(sqrt(A)>ice_length(h))
        continue;

        for(int i=0; i<n; ++i)
        if(comp[i]==c)
        {
        fnpf_ice_floe &fl=floe[list[i]];
        if(fl.area<0.25*h*h || fl.wmin<0.3*h)
        {
        Arubble += fl.area;
        fl.type = 2;
        sheetfree.push_back(list[i]);
        --nfloe;
        }
        else
        {
        fl.frozen = 0;
        fl.plate = 0;
        fl.from = -1;
        fl.rl = fl.rz = 0.0;
        fl.upright = (fl.wmin<4.0*dxmean) ? 1 : 0;
        }
        }
        sheetcut=1;
    }
}
