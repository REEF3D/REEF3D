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
Author: Hans Bihs
--------------------------------------------------------------------*/

#include"fnpf_ice.h"
#include"lexer.h"
#include<iomanip>
#include<algorithm>
#include<random>

// Ship in ice: hull with a sloping bow (hull after an obstacle in ice_floes.dat) and level ice (sheet).
//
// Hull. The waterline is the obstacle polygon, the bow surface below it falls off along straight buttocks
// with the stem angle phi to the horizontal, down to the draft T:
//     z = -min(T, xi*tan(phi)),   xi = distance ahead to the waterline along the heading.
// A waterline edge with the horizontal normal n has the slope tan(psi) = tan(phi)/(n.d), d the heading
// (Lindqvist 1989). The hull does not take part in the planar contact, it loads the ice from above:
//
//   level ice    crushing pressure sigma_c (A 398) on the contact band xi < h/tan(phi) at the ice edge,
//                normal to the hull plus friction mu along the relative sliding velocity. When the vertical
//                part reaches the bearing capacity of the ice wedge
//                    P_f = C_f*(theta/pi)^2*sigma_f*h^2,   C_f = 1.4 + 1.2*v^0.4
//                the piece breaks off in bending and floats freely. theta: opening angle of the wedge, i.e.
//                the angle under which the contact point sees the edges still frozen to the sheet.
//   free ice     is pressed down by the hull and slides along it: the buoyancy (rho_w - rho_i)*g*h acts
//                normal to the hull, with friction. The work to bring the ice down to the draft and the
//                friction on bow and bottom are the submersion resistance.
//
// Level ice. The sheet is a mosaic of convex pieces of random shape, frozen in place (no surge, sway, yaw)
// until they break off. Their mean area is that of a half disc with the breaking radius
//     R = C_l*C_v*l,   C_l = 0.8 - 0.7*(h/3)^0.4,   C_v = 1 - (v/(3*sqrt(g*h)))^0.7,
//     l = (E*h^3/(12*(1-nu^2)*rho_w*g))^(1/4)   (A 397),   v: speed of the hull.
// Coefficients C_f, C_l, C_v: Zhou et al. 2020, J. Mar. Sci. Eng. 8, 179.
//
// Not included: ventilation and rotation inertia of the breaking pieces, waves and wake of the ship,
// bending of the sheet between the pieces in waves.

double fnpf_ice::hull_speed() const
{
    double v=0.0;
    for(const auto &fl : floe)
    if(fl.type==1 && fl.Th>0.0)
    v = MAX(v, sqrt(fl.v[0]*fl.v[0] + fl.v[1]*fl.v[1]));
    return v;
}

void fnpf_ice::sheet(lexer *p, double xs, double xe, double ys, double ye, double h, double rho, int seed)
{
    if(is2D || xe<=xs || ye<=ys || h<=0.0)
    {
    cout<<"FNPF ice: sheet needs a 3D domain, xe > xs, ye > ys and h > 0, ignored"<<endl;
    return;
    }

    if(p->A398<=0.0 || Emod<=0.0)
    cout<<"FNPF ice: warning, the sheet needs the crushing strength (A 398 > 0) and E (A 397 > 0)"<<endl;

    const double v = hull_speed();
    const double E = Emod>0.0 ? Emod : 5.0e9;
    const double l = pow(E*h*h*h/(12.0*(1.0-nu*nu)*rhow*g),0.25);
    const double Cl = MAX(0.1, 0.8 - 0.7*pow(h/3.0,0.4));
    const double Cv = MAX(0.2, 1.0 - pow(v/(3.0*sqrt(g*h)),0.7));
    const double R = Cl*Cv*l;

    // seeds on a jittered hexagonal lattice, pieces: Voronoi cells
    const double A0 = 0.5*PI*R*R;
    const double a = sqrt(2.0*A0/sqrt(3.0));
    const double b = 0.5*sqrt(3.0)*a;
    mt19937 gen(seed);
    uniform_real_distribution<double> U(-0.3,0.3);

    // the lattice is turned by 15 deg against the sheet: rows of pieces parallel to the heading would line
    // their joints up with the side of the ship over the whole run
    const double ca = cos(PI/12.0), sa = sin(PI/12.0);
    const double xm = 0.5*(xs+xe), ym = 0.5*(ys+ye);
    const double rm = 0.5*sqrt((xe-xs)*(xe-xs) + (ye-ys)*(ye-ys));
    const int nr = 2*int(rm/b+2.0)+1;
    const int nc = 2*int(rm/a+2.0)+1;
    const double p1 = U(gen), p2 = U(gen);

    vector<double> sx(nr*nc), sy(nr*nc);
    vector<char> in(nr*nc);
    for(int r=0; r<nr; ++r)
    for(int c=0; c<nc; ++c)
    {
    const double u = (c - nc/2 + (r%2 ? 0.5 : 0.0) + U(gen) + p1)*a;
    const double w = (r - nr/2 + U(gen) + p2)*b;
    const int n = r*nc+c;
    sx[n] = xm + ca*u - sa*w;
    sy[n] = ym + sa*u + ca*w;
    in[n] = (sx[n]>xs && sx[n]<xe && sy[n]>ys && sy[n]<ye);
    }

    const size_t n0 = floe.size();
    const double gap = 0.005*a;
    vector<double> px,py,qx,qy;

    for(int r=0; r<nr; ++r)
    for(int c=0; c<nc; ++c)
    if(in[r*nc+c])
    {
        const double x0=sx[r*nc+c], y0=sy[r*nc+c];
        px = {xs,xe,xe,xs};
        py = {ys,ys,ye,ye};

        for(int r2=MAX(0,r-4); r2<=MIN(nr-1,r+4); ++r2)
        for(int c2=MAX(0,c-4); c2<=MIN(nc-1,c+4); ++c2)
        if((r2!=r || c2!=c) && in[r2*nc+c2])
        {
            const double ex=sx[r2*nc+c2]-x0, ey=sy[r2*nc+c2]-y0;
            const double d=sqrt(ex*ex+ey*ey);
            clip_halfplane(px,py,ex/d,ey/d,(ex*x0+ey*y0)/d + 0.5*d - 0.5*gap,1.0,qx,qy);
            px.swap(qx);
            py.swap(qy);
        }

        if(px.size()<3)
        continue;

        add_polygon(p,px,py,h,0);
        floe.back().rho = rho;
        geometry(floe.back());
        place(p,floe.back(),floe.back().x[0],floe.back().x[1],0.0,0.0,0.0,0.0);
        floe.back().frozen = 1;
    }

    cout<<"FNPF ice: level ice sheet, h = "<<h<<" m, characteristic length "<<l<<" m, breaking radius "<<R<<" m, "
        <<floe.size()-n0<<" pieces of "<<A0<<" m2 on average"<<endl;

    if(dxmean<2.0*h)
    cout<<"FNPF ice: warning, cell size "<<dxmean<<" m below twice the ice thickness: the surface gets steep in the gaps"
        <<" between broken pieces, dx >= "<<2.0*h<<" m is recommended"<<endl;
}

void fnpf_ice::sheet_neighbours()
{
    // which piece is on the other side of each edge, from the positions of the frozen pieces
    const size_t nf = floe.size();
    sheetnb.assign(nf,vector<int>());

    vector<size_t> fz;
    for(size_t f=0; f<nf; ++f)
    if(floe[f].type==0 && floe[f].frozen)
    fz.push_back(f);

    vector<vector<double>> wx(nf),wy(nf);
    for(size_t f : fz)
    world_polygon(floe[f],wx[f],wy[f]);

    for(size_t f : fz)
    {
        const int nv = int(wx[f].size());
        sheetnb[f].assign(nv,-1);

        for(int q=0; q<nv; ++q)
        {
            const int q2=(q+1)%nv;
            const double ex=wx[f][q2]-wx[f][q], ey=wy[f][q2]-wy[f][q];
            const double len=sqrt(ex*ex+ey*ey);
            const double off=0.03*sqrt(floe[f].area);
            if(len<=0.0)
            continue;
            const double mx=0.5*(wx[f][q]+wx[f][q2])+off*ey/len, my=0.5*(wy[f][q]+wy[f][q2])-off*ex/len;

            for(size_t o : fz)
            {
                if(o==f || fabs(floe[o].x[0]-mx)>floe[o].rbound || fabs(floe[o].x[1]-my)>floe[o].rbound)
                continue;
                bool in=true;
                const int no = int(wx[o].size());
                for(int k=0; k<no && in; ++k)
                {
                const int k2=(k+1)%no;
                in = (wx[o][k2]-wx[o][k])*(my-wy[o][k]) - (wy[o][k2]-wy[o][k])*(mx-wx[o][k]) >= 0.0;
                }
                if(in)
                {
                sheetnb[f][q] = int(o);
                break;
                }
            }
        }
    }
}

double fnpf_ice::wedge_angle(size_t f, double cx, double cy)
{
    // angle under which the contact point sees the edges of the piece that are still frozen to the sheet
    if(f>=sheetnb.size())
    return 0.0;

    vector<double> wx,wy;
    world_polygon(floe[f],wx,wy);
    const int nv = MIN(int(wx.size()),int(sheetnb[f].size()));
    double th=0.0;

    for(int q=0; q<nv; ++q)
    {
        const int o = sheetnb[f][q];
        if(o<0 || floe[o].type!=0 || floe[o].frozen==0)
        continue;
        const int q2=(q+1)%nv;
        const double ax=wx[q]-cx, ay=wy[q]-cy, bx=wx[q2]-cx, by=wy[q2]-cy;
        th += fabs(atan2(ax*by-ay*bx, ax*bx+ay*by));
    }
    return MIN(th,PI);
}

void fnpf_ice::hull_loads(lexer *p)
{
    // Rank 0, at t^n+1 before the planar contact. The overlap of hull and ice is integrated on strips along
    // the heading, exact in that direction.
    const double dt = p->dt;
    const int ns = 100;

    for(size_t hn=0; hn<floe.size(); ++hn)
    {
        if(floe[hn].type!=1 || floe[hn].Th<=0.0)
        continue;

        const fnpf_ice_floe hl = floe[hn];
        const double dx=hl.hd[0], dy=hl.hd[1];          // heading, left normal (-dy,dx)
        const double tphi = tan(hl.phih);
        const double speed = sqrt(hl.v[0]*hl.v[0] + hl.v[1]*hl.v[1]);
        const double ahead = hl.v[0]*dx + hl.v[1]*dy;
        const double Cf = 1.4 + 1.2*pow(speed,0.4);
        const double xiT = hl.Th/tphi;                  // length of the sloping bow along the heading
        const int nv = int(hl.bx.size());

        // waterline in heading coordinates relative to the hull centre: front, rear and front normal per strip
        double smin=1.0e20,smax=-1.0e20;
        vector<double> ha(nv),hb(nv);
        for(int q=0; q<nv; ++q)
        {
        ha[q] =  dx*hl.bx[q] + dy*hl.by[q];
        hb[q] = -dy*hl.bx[q] + dx*hl.by[q];
        smin = MIN(smin,hb[q]);
        smax = MAX(smax,hb[q]);
        }
        const double ds = (smax-smin)/double(ns);
        vector<double> xf(ns,-1.0e20),xr(ns,1.0e20),na(ns,1.0),nb(ns,0.0);

        auto range = [](const vector<double> &a, const vector<double> &b, double s, double &a0, double &a1, int &q1)
        {
            const int n=int(a.size());
            a0=1.0e20; a1=-1.0e20; q1=-1;
            for(int q=0; q<n; ++q)
            {
                const int q2=(q+1)%n;
                if((b[q]<=s && b[q2]>s) || (b[q]>s && b[q2]<=s))
                {
                const double x = a[q] + (s-b[q])/(b[q2]-b[q])*(a[q2]-a[q]);
                if(x<a0) a0=x;
                if(x>a1) {a1=x; q1=q;}
                }
            }
        };

        for(int s=0; s<ns; ++s)
        {
            int q1;
            range(ha,hb,smin+(s+0.5)*ds,xr[s],xf[s],q1);
            if(q1<0)
            continue;
            const int q2=(q1+1)%nv;
            const double ex=ha[q2]-ha[q1], ey=hb[q2]-hb[q1];
            const double len=sqrt(ex*ex+ey*ey);
            na[s] = MAX(ey/len,1.0e-3);
            nb[s] = -ex/len;
        }

        double Fbr[2]={0.0,0.0}, Fsu[2]={0.0,0.0};      // on the hull: breaking, submersion
        int nbroken=0;

        // the load on level ice builds up over a few decimetres of travel: substeps of 0.02 h at most, the
        // free ice once at the end of the step (sub = nsb)
        double hmin=1.0e20;
        for(const auto &fl : floe)
        if(fl.type==0 && fl.frozen)
        hmin = MIN(hmin,fl.h);
        const int nsb = hmin<1.0e19 ? MIN(50,MAX(1,int(ceil(speed*dt/(0.02*hmin))))) : 0;

        for(int sub=0; sub<=nsb; ++sub)
        for(size_t f=0; f<floe.size(); ++f)
        {
            fnpf_ice_floe &fl = floe[f];
            if(fl.type!=0 || (fl.frozen!=0)!=(sub<nsb))
            continue;
            const double back = sub<nsb ? dt*(1.0-double(sub+1)/double(nsb)) : 0.0;
            const double hx = hl.x[0]-back*hl.v[0], hy = hl.x[1]-back*hl.v[1];
            const double cx=fl.x[0]-hx, cy=fl.x[1]-hy;
            if(cx*cx+cy*cy > (fl.rbound+hl.rbound)*(fl.rbound+hl.rbound))
            continue;

            vector<double> wx,wy;
            world_polygon(fl,wx,wy);
            const int nw=int(wx.size());
            vector<double> a(nw),b(nw);
            double bmin=1.0e20,bmax=-1.0e20;
            for(int q=0; q<nw; ++q)
            {
            const double rx=wx[q]-hx, ry=wy[q]-hy;
            a[q] =  dx*rx + dy*ry;
            b[q] = -dy*rx + dx*ry;
            bmin=MIN(bmin,b[q]);
            bmax=MAX(bmax,b[q]);
            }

            // relative velocity of the hull, heading coordinates
            const double ux=hl.v[0]-fl.v[0], uy=hl.v[1]-fl.v[1];
            const double ua=dx*ux+dy*uy, ub=-dy*ux+dx*uy;

            // forces on the ice: normal Fn, friction Ff, heading coordinates; area moments of the contact
            double Fna=0.0,Fnb=0.0,Fnz=0.0,Ffa=0.0,Ffb=0.0,Ffz=0.0,Mz=0.0,Mzf=0.0,Ac=0.0,Aa=0.0,Ab=0.0;
            const double fa=dx*cx+dy*cy, fb=-dy*cx+dx*cy;

            auto load = [&](double N, double n1, double n2, double n3, double pa, double pb)
            {
                // friction on the ice along the sliding velocity of the hull in the hull surface
                const double un = ua*n1 + ub*n2;
                const double ta=ua-un*n1, tb=ub-un*n2, tz=-un*n3;
                const double tl=sqrt(ta*ta+tb*tb+tz*tz);
                const double fr = tl>1.0e-10 ? hl.muh*N/tl : 0.0;
                Fna+=N*n1; Fnb+=N*n2; Fnz+=N*n3;
                Ffa+=fr*ta; Ffb+=fr*tb; Ffz+=fr*tz;
                Mz  += (pa-fa)*N*n2 - (pb-fb)*N*n1;
                Mzf += (pa-fa)*fr*tb - (pb-fb)*fr*ta;
            };

            const int s0=MAX(0,int((bmin-smin)/ds-0.5)), s1=MIN(ns-1,int((bmax-smin)/ds+0.5));
            for(int s=s0; s<=s1; ++s)
            {
                const double sb=smin+(s+0.5)*ds;
                double a0,a1;
                int q1;
                range(a,b,sb,a0,a1,q1);
                if(q1<0)
                continue;
                const double o1=MAX(a0,xr[s]), o2=MIN(a1,xf[s]);
                if(o2<=o1)
                continue;
                const double xi1=xf[s]-o2, xi2=xf[s]-o1;
                const double sl=sqrt(na[s]*na[s]+tphi*tphi);
                const double cpsi=na[s]/sl, spsi=tphi/sl;

                if(fl.frozen)
                {
                    const double e=MIN(xi2,fl.h/tphi);
                    if(e<=xi1 || ahead<=0.0)
                    continue;
                    const double dA=(e-xi1)*ds, pa=xf[s]-0.5*(e+xi1);
                    load(p->A398*dA/cpsi,na[s]*spsi,nb[s]*spsi,-cpsi,pa,sb);
                    Ac+=dA;
                    Aa+=dA*pa;
                    Ab+=dA*sb;
                }
                else
                {
                    const double q0=(rhow-fl.rho)*g*fl.h;
                    const double e1=MIN(xi2,xiT), e2=MAX(xi1,xiT);
                    if(e1>xi1)
                    load(q0*(e1-xi1)*ds/cpsi,na[s]*spsi,nb[s]*spsi,-cpsi,xf[s]-0.5*(e1+xi1),sb);
                    if(xi2>e2)
                    load(q0*(xi2-e2)*ds,0.0,0.0,-1.0,xf[s]-0.5*(xi2+e2),sb);
                }
            }

            if(fl.frozen)
            {
                if(Ac<=0.0)
                continue;

                const double pa=Aa/Ac, pb=Ab/Ac;
                const double th=wedge_angle(f,hx+dx*pa-dy*pb,hy+dy*pa+dx*pb);
                const double Pf=Cf*(th/PI)*(th/PI)*fl.sigf*fl.h*fl.h;
                const double Fv=-(Fnz+Ffz);
                double fac=1.0;

                if(Fv>=Pf)
                {
                fac = Fv>0.0 ? Pf/Fv : 0.0;            // the load does not exceed the bearing capacity
                fl.frozen=0;
                ++nbroken;
                ++nbreak;
                if(breakout.is_open())
                breakout<<setprecision(9)<<p->simtime+dt<<" "<<fl.id<<" "<<fl.id<<" 4 "<<Fv<<" "<<Pf<<" "<<fl.area<<" 0"<<endl;
                }

                const double Ga=fac*(Fna+Ffa), Gb=fac*(Fnb+Ffb);
                Fbr[0]-=(dx*Ga-dy*Gb)/double(nsb);
                Fbr[1]-=(dy*Ga+dx*Gb)/double(nsb);
                continue;
            }

            // free ice: friction at most brings the piece to the speed of the hull within the step
            const double Fr=sqrt(Ffa*Ffa+Ffb*Ffb);
            const double lim = Fr>0.0 ? MIN(1.0, fl.mass*sqrt(ua*ua+ub*ub)/(dt*Fr)) : 0.0;
            const double Ga=Fna+lim*Ffa, Gb=Fnb+lim*Ffb;
            const double Gx=dx*Ga-dy*Gb, Gy=dy*Ga+dx*Gb;

            Fsu[0]-=Gx;
            Fsu[1]-=Gy;

            const double dvx=dt*Gx/fl.mass, dvy=dt*Gy/fl.mass;
            fl.v[0]+=dvx;
            fl.v[1]+=dvy;
            fl.x[0]+=dt*dvx;
            fl.x[1]+=dt*dvy;
            fl.w[2]+=dt*(Mz+lim*Mzf)/fl.Ib[2][2];
        }

        // pieces that lost all their neighbours are free
        if(nbroken>0)
        for(size_t f=0; f<sheetnb.size(); ++f)
        if(floe[f].type==0 && floe[f].frozen)
        {
            bool held=false;
            for(int o : sheetnb[f])
            if(o>=0 && floe[o].type==0 && floe[o].frozen)
            held=true;
            if(!held)
            floe[f].frozen=0;
        }

        floe[hn].Fc[0] = Fbr[0]+Fsu[0];
        floe[hn].Fc[1] = Fbr[1]+Fsu[1];
        floe[hn].Fsub[0] = Fsu[0];
        floe[hn].Fsub[1] = Fsu[1];
    }
}
