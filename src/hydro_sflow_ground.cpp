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

#include"hydro_sflow_ground.h"
#include"hydro_sflow.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"reefckpt.h"
#include"reefmg2D.h"
#include"sflow_subgrid.h"
#include"si_eta2D.h"
#include<algorithm>
#include<cmath>
#include<functional>
#include<iomanip>
#include<iostream>
#include<sstream>
#include<sys/stat.h>

using namespace std;

hydro_sflow_ground::hydro_sflow_ground(lexer *p, fdm2D *b, ghostcell *pgc) : H(p), W(p), B(p), K(p), Kv(p), Sy(p), z0(p), zb(p), dc(p), dz(p),
                                       ref(p), S0(p), phi(p), dphi(p), D(p), stand(p), rhs(p), react(p), q0(p), kx(p), ax(p), ky(p), ay(p)
{
    if(p->geo_mb>0 || p->G1>0 || p->geo_curv==1)
    stop(p,pgc,"not with multi-block grids, mesh refinement and curvilinear grids");

    if(p->R100==2 || p->S10>0)
    stop(p,pgc,"not with the catchment model (R 100 2) and sediment (S 10)");

    film = b->sg!=nullptr ? 0.0 : p->A244;
    wd = p->wd;
    rech = 0.0;
    tacc = 0.0;
    iter = 0;

    psi = new si_eta2D(p);
    psolv = new reefmg2D(p,pgc);

    read(p,pgc);

    // the base not above the ground
    double kmax = 0.0;

    SLICELOOP4
    {
    zb(i,j) = MIN(z0(i,j), b->sg!=nullptr ? b->sg->low(i,j) : film - b->depth(i,j));
    kmax = MAX(kmax,MAX(K(i,j),Kv(i,j)));
    }

    for(slice *f : {(slice*)&K})
    pgc->gcslparax(p,*f,4);

    dtmax = MIN(1.0e-3/MAX(pgc->globalmax(kmax),1.0e-20),300.0);

    // conductivity of the faces: the harmonic mean over the distance of the centres
    auto open = [&](int a, int c) {return p->flagslice4[(a-p->imin)*p->jmax + (c-p->jmin)]>0;};

    for(int a=-1; a<p->knox; ++a)
    for(int c=-1; c<p->knoy; ++c)
    {
        kx(a,c) = ky(a,c) = 0.0;

        if(c>=0 && open(a,c) && open(a+1,c) && K(a,c)>0.0 && K(a+1,c)>0.0)
        kx(a,c) = (p->DXN[a+marge]+p->DXN[a+1+marge])/(p->DXN[a+marge]/K(a,c) + p->DXN[a+1+marge]/K(a+1,c));

        if(a>=0 && p->j_dir==1 && open(a,c) && open(a,c+1) && K(a,c)>0.0 && K(a,c+1)>0.0)
        ky(a,c) = (p->DYN[c+marge]+p->DYN[c+1+marge])/(p->DYN[c+marge]/K(a,c) + p->DYN[c+1+marge]/K(a,c+1));
    }

    // the water table at the start (read put its level into H)
    double v = 0.0;

    SLICELOOP4
    {
        const double e = level(b,i,j);

        H(i,j) = MIN(MAX(H(i,j),zb(i,j)),e);
        W(i,j) = ground(b,i,j,H(i,j));

        if(!perched(b,i,j,e))
        H(i,j) = e;
        B(i,j) = 0.0;
        v += W(i,j)*p->cellarea(i,j);
    }

    V0 = V = pgc->globalsum(v);
    pgc->gcsl_start4(p,H,50);

    if(p->mpirank==0)
    {
        mkdir("./REEF3D_SFLOW_Log",0777);

        if(reefckpt_open(out,"./REEF3D_SFLOW_Log/REEF3D-SFLOW-Hydro-Groundwater.dat",p->I45))
        {
        out<<"# REEF3D::HYDRO groundwater, cumulative volumes [m3] since the start; error = dS - (down - up + recharge + sides - drains + wells)"<<endl;
        out<<"# time [s] \t down \t up \t recharge \t sides \t drains \t wells \t storage \t dS \t error \t iterations"<<endl;
        }

    cout<<"HYDRO: groundwater (R 130 1), storage "<<V<<" m3, a step of the ground every "<<dtmax<<" s"<<endl;
    }
}

hydro_sflow_ground::~hydro_sflow_ground()
{
    delete psi;
    delete psolv;
}

void hydro_sflow_ground::stop(lexer *p, ghostcell *pgc, const string &msg) const
{
    if(p->mpirank==0)
    cout<<endl<<"!!! HYDRO groundwater (R 130 1): "<<msg<<" !!!"<<endl<<endl;

    pgc->final(true);
}

void hydro_sflow_ground::read(lexer *p, ghostcell *pgc)
{
    ifstream f("groundwater.dat");

    if(pgc->globalimin(f ? 1 : 0)==0)
    stop(p,pgc,"no file groundwater.dat");

    SLICEBASELOOP
    {
    K(i,j) = z0(i,j) = zb(i,j) = H(i,j) = W(i,j) = B(i,j) = dc(i,j) = dz(i,j) = 0.0;
    phi(i,j) = dphi(i,j) = D(i,j) = stand(i,j) = q0(i,j) = 0.0;
    Kv(i,j) = -1.0;
    Sy(i,j) = 0.2;
    }

    string line;
    int nl = 0;
    bool hk = false, hb = false;

    auto bad = [&](const string &m) {stop(p,pgc,"groundwater.dat line " + to_string(nl) + ": " + m);};

    // a number for all cells or a raster; the raster leaves the cells outside as they are
    auto fill = [&](istringstream &ls, slice4 &s, double off)
    {
        string w;

        if(!(ls>>w))
        bad("a number or a raster is missing");

        size_t c = 0;
        double v = 0.0;

        try {v = stod(w,&c);} catch(...) {c = 0;}

        if(c==w.size())
        {
            SLICEBASELOOP
            s(i,j) = v + off;
        return;
        }

        hydro_raster r;
        string err;
        const int ok = r.read(w,err) ? 1 : 0;

        if(pgc->globalimin(ok)==0)
        bad(err.empty() ? w : err);

        SLICELOOP4
        if(r.at(p->Xout(p->XP[IP],p->YP[JP]),p->Yout(p->XP[IP],p->YP[JP]),v))
        s(i,j) = v + off;
    };

    while(getline(f,line))
    {
        ++nl;
        line = line.substr(0,line.find('#'));
        istringstream ls(line);
        string k;

        if(!(ls>>k))
        continue;

        if(k=="conductivity") {fill(ls,K,0.0); hk = true;}
        else if(k=="vertical") fill(ls,Kv,0.0);
        else if(k=="yield") fill(ls,Sy,0.0);
        else if(k=="base") {fill(ls,z0,-wd); hb = true;}
        else if(k=="level") fill(ls,H,-wd);

        else if(k=="recharge")
        {
            if(!(ls>>rech))
            bad("recharge r [mm/h]");
            rech /= 3.6e6;
        }

        else if(k=="side")
        {
            string w, v;
            const vector<string> nm = {"west","east","south","north"};

            if(!(ls>>w>>v) || find(nm.begin(),nm.end(),w)==nm.end())
            bad("side west|east|south|north z | file.dat");

            side &s = sd[find(nm.begin(),nm.end(),w)-nm.begin()];
            size_t c = 0;
            double z = 0.0;
            try {z = stod(v,&c);} catch(...) {c = 0;}
            s = side();
            s.on = true;

            if(c==v.size())
            {
            s.t.push_back(0.0);
            s.z.push_back(z);
            }

            else if(!hydro_sflow::read_series(v,s.t,s.z))
            bad("no readable " + v + " (lines t [s] z [m], times increasing)");
        }

        else if(k=="drain")
        {
            drain d;

            if(!(ls>>d.x1>>d.y1>>d.x2>>d.y2>>d.z>>d.c) || d.c<0.0)
            bad("drain x1 y1 x2 y2 z c, c >= 0 [1/s]");
            drains.push_back(d);
        }

        else if(k=="well")
        {
            well w;

            if(!(ls>>w.x>>w.y>>w.Q))
            bad("well x y Q");
            wells.push_back(w);
        }

        else
        bad("'" + k + "', known are conductivity, vertical, yield, base, level, recharge, side, drain and well");
    }

    if(!hk || !hb)
    stop(p,pgc,"groundwater.dat needs conductivity and base");

    int err = 0;

    SLICELOOP4
    {
        if(Kv(i,j)<0.0)
        Kv(i,j) = K(i,j);

        if(K(i,j)<0.0 || Sy(i,j)<=0.0 || Sy(i,j)>1.0)
        err = 1;

        const double x = p->Xout(p->XP[IP],p->YP[JP]), y = p->Yout(p->XP[IP],p->YP[JP]);

        for(const drain &d : drains)
        if(x>=MIN(d.x1,d.x2) && x<=MAX(d.x1,d.x2) && y>=MIN(d.y1,d.y2) && y<=MAX(d.y1,d.y2))
        {
        dc(i,j) = d.c;
        dz(i,j) = d.z - wd;
        }
    }

    if(pgc->globalimax(err)==1)
    stop(p,pgc,"conductivity >= 0 and 0 < yield <= 1 are needed in all cells");

    // the wells: the cell whose centre is next to the point
    for(well &w : wells)
    {
        w.here = false;

        SLICELOOP4
        {
            const double x = p->XP[IP], y = p->YP[JP];
            const double dx = p->Xin(w.x,w.y) - x, dy = p->Yin(w.x,w.y) - y;

            if(dx>=-0.5*p->DXN[IP] && dx<0.5*p->DXN[IP] && (p->j_dir==0 || (dy>=-0.5*p->DYN[JP] && dy<0.5*p->DYN[JP])))
            {
            w.i = i;
            w.j = j;
            w.here = true;
            }
        }

        if(pgc->globalimax(w.here ? 1 : 0)==0)
        stop(p,pgc,"a well lies outside the grid");
    }
}

double hydro_sflow_ground::surf(fdm2D *b, int ii, int jj, double h)
{
    return b->sg!=nullptr ? b->sg->volume(ii,jj,h) : MAX(h - film + b->depth(ii,jj), 0.0);
}

double hydro_sflow_ground::wet(fdm2D *b, int ii, int jj, double h)
{
    return b->sg!=nullptr ? b->sg->share(ii,jj,h) : (h>film-b->depth(ii,jj) ? 1.0 : 0.0);
}

double hydro_sflow_ground::full(fdm2D *b, int ii, int jj)
{
    return Sy(ii,jj)*(film - b->depth(ii,jj) - zb(ii,jj));
}

double hydro_sflow_ground::level(fdm2D *b, int ii, int jj)
{
    return b->sg!=nullptr ? b->sg->level(ii,jj,b->WL(ii,jj)) : MAX(b->WL(ii,jj),film) - b->depth(ii,jj);
}

double hydro_sflow_ground::capacity(fdm2D *b, int ii, int jj, double pw, double fs, double rain, double dt)
{
    const double e = level(b,ii,jj), h = H(ii,jj), w = W(ii,jj) + B(ii,jj);
    double f = 0.0;

    // under water, where the water table has not reached the level of the surface water
    if(perched(b,ii,jj,e))
    {
        const double low = b->sg!=nullptr ? b->sg->low(ii,jj) : film - b->depth(ii,jj);
        const double r = fs>=0.0 ? fs : Kv(ii,jj)*dt*(1.0 + (e - low)/MAX(low - h, 2.0e-3));

        f = MIN(pw*r, MAX(ground(b,ii,jj,e) - w, 0.0));
    }

    // the dry part of a subgrid cell
    if(pw<1.0)
    f += (1.0 - pw)*MIN(fs>=0.0 ? fs : Kv(ii,jj)*dt, rain);

    return MIN(f, MAX(full(b,ii,jj) - w, 0.0));
}

void hydro_sflow_ground::step(lexer *p, fdm2D *b, ghostcell *pgc, double &up, double &down)
{
    up = down = 0.0;
    tacc += p->dt;

    if(tacc<dtmax*(1.0-1.0e-9))
    return;

    const double dt = tacc;
    tacc = 0.0;

    const int siter = p->solveriter;
    const double sres = p->final_res;

    for(side &s : sd)
    if(s.on)
    s.now = hydro_sflow::ipol(s.t,s.z,p->simtime,1) - wd;

    double vol[7] = {0.0,0.0,0.0,0.0,0.0,0.0,0.0};     // down, up, recharge, sides, drains, wells, storage

    // the water of the balance: in the ground, on its way down, and on the ground where that is full. Surface water above a
    // water table that has not reached it (ref: its level) stays out, water that comes up lies on top of it
    SLICELOOP4
    {
        const double e = level(b,i,j), av = b->sg!=nullptr ? b->WL(i,j) : MAX(b->WL(i,j) - film, 0.0);
        const bool apart = av>0.0 && perched(b,i,j,e);

        ref(i,j) = apart ? e : -1.0e20;
        S0(i,j) = W(i,j) + B(i,j) + (apart ? 0.0 : av);
        phi(i,j) = (apart || av<=0.0) ? H(i,j) : e;
        q0(i,j) = rech*dt;
        vol[0] += B(i,j)*p->cellarea(i,j);
        vol[2] += q0(i,j)*p->cellarea(i,j);
    }

    for(const well &w : wells)
    if(w.here)
    {
        const double A = p->cellarea(w.i,w.j), q = MAX(w.Q*dt/A, -0.9*S0(w.i,w.j));
        q0(w.i,w.j) += q;
        vol[5] += q*A;
    }

    auto on = [&](int ii, int jj, double h) {return ref(ii,jj)<-1.0e19 ? surf(b,ii,jj,h) : MAX(surf(b,ii,jj,h) - surf(b,ii,jj,ref(ii,jj)), 0.0);};

    // thickness of a face: the mean (exact for Dupuit flow over a flat base), none out of an empty ground
    auto face = [](double d1, double d2, double h1, double h2) {return MIN(0.5*(d1+d2), 2.0*(h1>=h2 ? d1 : d2));};

    // thickness times conductivity over distance of a face, c between the two centres. Beside a bank or a dike the water stands
    // at the face itself: over its depth only the half of the dry cell is left to pass
    auto bank = [&](int a1, int c1, int a2, int c2, double c, double d1, double d2)
    {
        const double d = face(D(a1,c1),D(a2,c2),phi(a1,c1),phi(a2,c2));

        if(b->sg!=nullptr || d<=0.0)
        return d*c;

        const double s1 = stand(a1,c1), s2 = stand(a2,c2);

        if((s1>0.0)==(s2>0.0))
        return d*c;

        const double s = MIN(s1+s2,d);
        return (d-s)*c + s*2.0*(s1>0.0 ? K(a2,c2)/d2 : K(a1,c1)/d1);
    };

    // the sides with a given head: conductance per cell area times dt [-] of the cell (i,j)
    auto cond = [&](int q, int ii, int jj, double h)
    {
        const int o = q<2 ? ii + p->origin_i : jj + p->origin_j;

        if(!sd[q].on || (q>=2 && p->j_dir==0) || o!=(q==0 || q==2 ? 0 : (q==1 ? p->gknox-1 : p->gknoy-1)))
        return 0.0;

        const double dx = q<2 ? p->DXN[ii+marge] : p->DYN[jj+marge];
        return 2.0*dt*K(ii,jj)*face(thick(ii,jj,h),thick(ii,jj,sd[q].now),h,sd[q].now)/(dx*dx);
    };

    double cs[4];

    for(iter=0; ; ++iter)
    {
        SLICELOOP4
        D(i,j) = thick(i,j,phi(i,j));

        // water above the ground (bank): kept from the 10th iterate on, a cell about to get wet would switch it to and fro
        if(iter<10)
        SLICELOOP4
        stand(i,j) = b->sg!=nullptr ? 0.0 : surf(b,i,j,phi(i,j));

        for(slice *f : {(slice*)&phi,(slice*)&D,(slice*)&stand})
        {
        pgc->gcslparax(p,*f,4);
        pgc->gcslparacox(p,*f,14);
        }

        for(int a=-1; a<p->knox; ++a)
        for(int c=-1; c<p->knoy; ++c)
        {
        ax(a,c) = kx(a,c)>0.0 ? dt*bank(a,c,a+1,c,kx(a,c)/p->DXP[a+marge],p->DXN[a+marge],p->DXN[a+1+marge]) : 0.0;
        ay(a,c) = ky(a,c)>0.0 ? dt*bank(a,c,a,c+1,ky(a,c)/p->DYP[c+marge],p->DYN[c+marge],p->DYN[c+1+marge]) : 0.0;
        }

        double res = 0.0;

        SLICELOOP4
        {
            const double h = phi(i,j), pw = wet(b,i,j,h);
            double r = S0(i,j) + q0(i,j) + (ax(i,j)*(phi(i+1,j)-h) - ax(i-1,j)*(h-phi(i-1,j)))/p->DXN[IP];
            double s = Sy(i,j)*(1.0-pw) + (h>ref(i,j) ? pw : 0.0);

            if(p->j_dir==1)
            r += (ay(i,j)*(phi(i,j+1)-h) - ay(i,j-1)*(h-phi(i,j-1)))/p->DYN[JP];

            for(int q=0; q<4; ++q)
            {
            cs[q] = cond(q,i,j,h);
            r += cs[q]*(sd[q].now-h);
            s += cs[q];
            }

            if(h>dz(i,j))
            {
            r -= dc(i,j)*dt*(h-dz(i,j));
            s += dc(i,j)*dt;
            }

            // the balance of the cell with the fluxes of this iterate, less what the ground holds at its head
            rhs(i,j) = r;
            react(i,j) = MAX(s,1.0e-6);
            res = MAX(res,fabs(r - ground(b,i,j,h) - on(i,j,h)));
        }

        res = pgc->globalmax(res);

        if(res<1.0e-9 || iter>=50)
        {
            if(iter>=50 && p->mpirank==0)
            cout<<"!!! HYDRO groundwater: "<<iter<<" iterations, residual "<<res<<" m"<<endl;

        break;
        }

        SLICELOOP4
        {
        D(i,j) = rhs(i,j) - ground(b,i,j,phi(i,j)) - on(i,j,phi(i,j));
        dphi(i,j) = 0.0;
        }

        psi->solve(p,pgc,psolv,ax,ay,D,dphi,react);

        // a head that keeps jumping between the two sides of a kink: half the step
        const double fac = iter<15 ? 1.0 : 0.5;

        SLICELOOP4
        phi(i,j) += fac*dphi(i,j);
    }

    // the new water of every cell from the fluxes (rhs), shared between the ground and its surface
    SLICELOOP4
    {
        const double A = p->cellarea(i,j), h = phi(i,j), F = full(b,i,j);
        const bool apart = ref(i,j)>-1.0e19;
        const double av = apart ? 0.0 : (b->sg!=nullptr ? b->WL(i,j) : MAX(b->WL(i,j) - film, 0.0));

        for(int q=0; q<4; ++q)
        vol[3] += cond(q,i,j,h)*(sd[q].now-h)*A;

        if(h>dz(i,j))
        vol[4] += dc(i,j)*dt*(h-dz(i,j))*A;

        double s = on(i,j,h), w = rhs(i,j) - s;

        if(w>F)
        {
        s += w-F;
        w = F;
        }

        W(i,j) = w;
        B(i,j) = 0.0;
        H(i,j) = h;
        vol[6] += w*A;

        const double d = s - av;

        if(d==0.0)
        continue;

        (d>0.0 ? vol[1] : vol[0]) += fabs(d)*A;
        (d>0.0 ? up : down) += fabs(d)*A;

        const double WL0 = b->WL(i,j);
        b->WL(i,j) = WL0 + d;
        b->eta(i,j) = b->sg!=nullptr ? b->sg->level(i,j,b->WL(i,j)) : b->WL(i,j) - b->depth(i,j);
        b->hydro->L(i,j) -= d;

        // what goes down takes its momentum with it, what comes up has none
        if(d<0.0)
        {
            const double f = b->WL(i,j)/WL0;
            b->UH(i,j) *= f;
            b->VH(i,j) *= f;
            b->WH(i,j) *= f;
        }
    }

    if(p->mpi_size>1)
    for(slice *f : {(slice*)&b->UH,(slice*)&b->VH,(slice*)&b->WH})
    {
    pgc->gcslparax(p,*f,4);
    pgc->gcslparacox(p,*f,14);
    }

    pgc->gcsl_start4(p,H,50);
    pgc->globalsum(vol,7);
    up = pgc->globalsum(up);
    down = pgc->globalsum(down);

    Vdown += vol[0];
    Vup += vol[1];
    Vrech += vol[2];
    Vside += vol[3];
    Vdrain += vol[4];
    Vwell += vol[5];
    V = vol[6];

    p->solveriter = siter;
    p->final_res = sres;
}

void hydro_sflow_ground::output(lexer *p, bool due)
{
    if(p->mpirank!=0)
    return;

    const double err = V - V0 - (Vdown - Vup + Vrech + Vside - Vdrain + Vwell);

    if(due)
    out<<setprecision(10)<<p->simtime<<" \t "<<Vdown<<" \t "<<Vup<<" \t "<<Vrech<<" \t "<<Vside<<" \t "<<Vdrain<<" \t "<<Vwell
       <<" \t "<<V<<" \t "<<V-V0<<" \t "<<err<<" \t "<<iter<<endl;

    if(p->count%p->P12==0)
    cout<<"hydro groundwater: storage "<<setprecision(5)<<V<<" m3, down "<<Vdown<<" m3, up "<<Vup<<" m3, error "<<err<<" m3, iterations "<<iter<<endl;
}

vector<double> hydro_sflow_ground::state() const
{
    return {tacc,Vdown,Vup,Vrech,Vside,Vdrain,Vwell,V0,V};
}

bool hydro_sflow_ground::restore(const vector<double> &v)
{
    if(v.size()!=9)
    return false;

    tacc = v[0];
    Vdown = v[1];
    Vup = v[2];
    Vrech = v[3];
    Vside = v[4];
    Vdrain = v[5];
    Vwell = v[6];
    V0 = v[7];
    V = v[8];
    return true;
}
