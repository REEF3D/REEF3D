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

#include"sflow_transport.h"
#include"sflow_curv.h"
#include"sflow_structures.h"
#include"sflow_subgrid.h"
#include"sflow_vegetation.h"
#include"hydro_sflow.h"
#include"seastate_sflow.h"
#include"hydro_raster.h"
#include"lexer.h"
#include"fdm2D.h"
#include"ghostcell.h"
#include"reefckpt.h"
#include<algorithm>
#include<iomanip>
#include<sstream>
#include<sys/stat.h>

using namespace std;

namespace
{
    const double DAY = 86400.0;
    const double CRX = 0.95;        // the share of its content that a cell gives explicitly in a step, at most
    const double HMIN = 1.0e-6;     // [m] water that counts for a concentration
}

bool sflow_transport::on(const lexer *p)
{
    return p->A10==2 && p->A245==1;
}

void sflow_transport::stop(lexer *p, ghostcell *pgc, const string &s) const
{
    if(p->mpirank==0)
    cout<<endl<<"!!! SFLOW transport (A 245 1): "<<s<<" !!!"<<endl<<endl;

    pgc->final(true);
    exit(1);
}

double sflow_transport::series::at(double x) const
{
    if(t.empty())
    return 0.0;

    if(x<=t.front())
    return v.front();

    if(x>=t.back())
    return v.back();

    const size_t k = upper_bound(t.begin(),t.end(),x)-t.begin();
    return v[k-1] + (v[k]-v[k-1])*(x-t[k-1])/(t[k]-t[k-1]);
}

sflow_transport::sflow_transport(lexer *p, fdm2D *b, ghostcell *pgc) : Tx(p),Dx(p),Ty(p),Dy(p),h0(p),h1(p),cr(p),th(p),res(p),evap(p),rhs(p),dg(p),Cn(p),act(p)
{
    if(p->G1>0 || p->geo_mb>0)
    stop(p,pgc,"not with mesh refinement and multi-block grids");

    if(p->N60>0)
    stop(p,pgc,"not on the device (N 60)");

    read(p,pgc);

    for(auto &s : sb)
    {
        s->C.reset(new slice4(p));
        s->M.reset(new slice4(p));
    }

    SLICEBASELOOP
    {
        h0(i,j) = h1(i,j) = cr(i,j) = th(i,j) = res(i,j) = evap(i,j) = rhs(i,j) = dg(i,j) = Cn(i,j) = 0.0;

        for(auto &s : sb)
        (*s->C)(i,j) = (*s->M)(i,j) = 0.0;
    }

    // the fluid cells with all ghost layers of the partition (flagslice4 has one)
    for(i=p->imin; i<p->imin+p->imax; ++i)
    for(j=p->jmin; j<p->jmin+p->jmax; ++j)
    act(i,j) = 0.0;

    SLICELOOP4
    act(i,j) = 1.0;

    pgc->gcslparax(p,act,4);

    if(!muds.empty() || !lay.empty())
    {
        bedt.reset(new slice4(p));
        taub.reset(new slice4(p));

        for(size_t q=0; q<lay.size()*muds.size(); ++q)
        bedm.emplace_back(new slice4(p));

        SLICEBASELOOP
        {
            (*bedt)(i,j) = (*taub)(i,j) = 0.0;

            for(auto &q : bedm)
            (*q)(i,j) = 0.0;
        }

        hydro_raster map;
        string err;

        if(!bedmap.empty() && !map.read(bedmap,err))
        stop(p,pgc,err);

        SLICELOOP4
        {
            double x = p->geo_curv==1 ? p->XC2D[IJ] : p->XP[IP], y = p->geo_curv==1 ? p->YC2D[IJ] : p->YP[JP], f = 1.0;
            p->XYout(x,y);

            if(!bedmap.empty() && !map.at(x,y,f))
            f = 0.0;

            if(!bedarea.empty() && none_of(bedarea.begin(),bedarea.end(),[&](const box &q){return q.in(x,y);}))
            f = 0.0;

            for(size_t l=0; l<lay.size(); ++l)
            for(size_t q=0; q<muds.size(); ++q)
            {
            const double m = MAX(f,0.0)*lay[l].m0/double(muds.size());
            (*bedm[l*muds.size()+q])(i,j) = m;
            (*bedt)(i,j) += m/lay[l].rho;
            }
        }

        pgc->gcsl_start4(p,*bedt,1);
    }

    // the discharges of the continuity (sflow_eta::update, sflow_momentum_SI::eta_update)
    if(b->FEacc_x==nullptr)
    {
    b->FEacc_x = new slice1(p);
    b->FEacc_y = new slice2(p);
    }

    initial(p,b,pgc);

    // gauges P 51: the cell that holds the point
    for(int n=0; n<p->P51; ++n)
    {
        int a = -1, c = 0, f = 0;

        if(p->geo_curv==1)
        f = p->geo_cell(p->P51_x[n],p->P51_y[n],a,c) ? 1 : 0;

        else
        {
        a = p->posc_i(p->P51_x[n]);
        c = p->j_dir==1 ? p->posc_j(p->P51_y[n]) : 0;
        f = (a>=0 && a<p->knox && c>=0 && c<p->knoy) ? 1 : 0;
        }

        gi.push_back(a);
        gj.push_back(c);
        gf.push_back(f);
    }

    if(p->mpirank==0)
    {
        mkdir("./REEF3D_SFLOW_Log",0777);

        for(auto &s : sb)
        {
            if(reefckpt_open(s->log,("./REEF3D_SFLOW_Log/REEF3D-SFLOW-Transport-"+s->name+".dat").c_str(),p->I45))
            s->log<<"# "<<s->name<<" ["<<s->unit<<"], amounts in "<<s->unit<<" x m3 since the start: time [s], content, in over the boundaries, out, "
                  <<"sources and loads, processes, error of the balance"<<endl;

            s->log<<setprecision(12);

            if(p->P51>0)
            {
                if(reefckpt_open(s->gau,("./REEF3D_SFLOW_Log/REEF3D-SFLOW-Transport-Gauges-"+s->name+".dat").c_str(),p->I45))
                s->gau<<"# "<<s->name<<" ["<<s->unit<<"] at the gauges P 51: time [s], P1, P2, ..."<<endl;

                s->gau<<setprecision(8);
            }
        }

        cout<<"SFLOW transport (A 245 1):";
        for(auto &s : sb)
        cout<<" "<<s->name;
        cout<<endl;
    }
}

void sflow_transport::initial(lexer *p, fdm2D *b, ghostcell *pgc)
{
    vector<hydro_raster> ras;
    vector<int> id;

    for(auto &s : sb)
    for(auto &q : s->ini)
    {
        id.push_back(q.file.empty() ? -1 : int(ras.size()));

        if(!q.file.empty())
        {
            string err;
            ras.emplace_back();
            if(!ras.back().read(q.file,err))
            stop(p,pgc,err);
        }
    }

    SLICELOOP4
    {
        double x = p->geo_curv==1 ? p->XC2D[IJ] : p->XP[IP], y = p->geo_curv==1 ? p->YC2D[IJ] : p->YP[JP];
        p->XYout(x,y);
        h1(i,j) = b->WL(i,j);

        // the semi-implicit step takes the film of the wetting criterion off the dry cells (sflow_momentum_SI)
        if(p->A226==1 && b->sg==nullptr && !hydro_sflow::wetting(p) && h1(i,j)<=p->A244+1.0e-6)
        h1(i,j) = 0.0;

        size_t n = 0;

        for(auto &s : sb)
        {
            for(auto &q : s->ini)
            {
                double v = q.c;
                const int r = id[n++];

                if(r<0 ? q.b.in(x,y) : ras[r].at(x,y,v))
                (*s->C)(i,j) = v;
            }

            (*s->M)(i,j) = h1(i,j)*(*s->C)(i,j);
        }
    }

    pgc->gcsl_start4(p,h1,1);

    for(auto &s : sb)
    {
    pgc->gcsl_start4(p,*s->C,1);
    pgc->gcsl_start4(p,*s->M,1);
    s->m0 = content(p,pgc,*s->M);
    }

    set = true;
}

double sflow_transport::content(lexer *p, ghostcell *pgc, slice4 &f)
{
    double v = 0.0;

    SLICELOOP4
    v += f(i,j)*area(p,i,j);

    return pgc->globalsum(v);
}

double sflow_transport::face_len(lexer *p, int dir, int ii, int jj) const
{
    if(p->geo_curv==1)
    return dir==1 ? p->LEN1[(ii-p->imin)*p->jmax + (jj-p->jmin)] : p->LEN2[(ii-p->imin)*p->jmax + (jj-p->jmin)];

    if(dir==1)
    return p->DYN[jj+marge];

    return p->DXN[ii+marge];
}

double sflow_transport::face_dn(lexer *p, int dir, int ii, int jj) const
{
    if(p->geo_curv==1)
    return max(sflow_curv::dnorm(p,dir,ii,jj),1.0e-12);

    return dir==1 ? p->DXP[ii+marge] : p->DYP[jj+marge];
}

double sflow_transport::area(lexer *p, int ii, int jj) const
{
    if(p->geo_curv==1)
    return p->AREA2D[(ii-p->imin)*p->jmax + (jj-p->jmin)];

    return p->DXN[ii+marge]*p->DYN[jj+marge];
}

// the depth of the wet part of a cell (subgrid A 237)
double sflow_transport::local_depth(fdm2D *b, int ii, int jj)
{
    return b->sg!=nullptr ? b->sg->local(ii,jj,h1(ii,jj)) : h1(ii,jj);
}

double sflow_transport::temperature(int ii, int jj) {return nT>=0 ? (*sb[nT]->C)(ii,jj) : Tfix;}
double sflow_transport::salinity(int ii, int jj) {return nS>=0 ? max((*sb[nS]->C)(ii,jj),0.0) : Sfix;}

void sflow_transport::start(lexer *p, fdm2D *b, ghostcell *pgc)
{
    // the weather at the end of the step
    if(!wt.empty())
    now = wt.at(p->simtime+p->dt);

    water(p,b,pgc);

    for(auto &s : sb)
    transport(p,b,pgc,*s);

    processes(p,b,pgc);
    write(p,b,pgc);
}

void sflow_transport::water(lexer *p, fdm2D *b, ghostcell *pgc)
{
    const double dt = p->dt;

    SLICELOOP4
    {
    h0(i,j) = h1(i,j);
    h1(i,j) = b->WL(i,j);
    evap(i,j) = 0.0;
    }

    pgc->gcsl_start4(p,h0,1);
    pgc->gcsl_start4(p,h1,1);

    // the discharge of the faces; walls and solids closed
    const bool acc = (b->FEacc_step==p->count);

    for(i=-1; i<p->knox; ++i)
    for(j=0; j<p->knoy; ++j)
    Tx(i,j) = acc ? (*b->FEacc_x)(i,j) : 0.0;

    for(i=0; i<p->knox; ++i)
    for(j=-1; j<p->knoy; ++j)
    Ty(i,j) = (acc && p->j_dir==1) ? (*b->FEacc_y)(i,j) : 0.0;

    if(b->struc!=nullptr)
    b->struc->faces(p,Tx,Ty);

    for(i=-1; i<p->knox; ++i)
    for(j=0; j<p->knoy; ++j)
    {
        const bool eW = (i+p->origin_i==-1), eE = (i+p->origin_i==p->gknox-1);

        if((!eW && p->flagslice4[IJ]<0) || (!eE && p->flagslice4[Ip1J]<0))
        Tx(i,j) = 0.0;

        Tx(i,j) *= face_len(p,1,i,j);
    }

    if(p->j_dir==1)
    for(i=0; i<p->knox; ++i)
    for(j=-1; j<p->knoy; ++j)
    {
        const bool eS = (j+p->origin_j==-1), eN = (j+p->origin_j==p->gknoy-1);

        if((!eS && p->flagslice4[IJ]<0) || (!eN && p->flagslice4[IJp1]<0))
        Ty(i,j) = 0.0;

        Ty(i,j) *= face_len(p,2,i,j);
    }

    cd.clear();
    if(b->struc!=nullptr)
    b->struc->conduits([&](int r1, int i1, int j1, double A1, int r2, int i2, int j2, double A2, double Q)
    {
        if(Q>=0.0) cd.push_back({r1,i1,j1,A1,r2,i2,j2,A2,Q});
        else       cd.push_back({r2,i2,j2,A2,r1,i1,j1,A1,-Q});
    });

    // the rest of the water balance of the cell: res>0 water of an unknown origin (relaxation zones, the sewer), res<0 water
    // that leaves with its concentration (infiltration, intakes). Evaporated water leaves without
    SLICELOOP4
    {
        const double A = area(p,i,j);
        const double out = MAX(Tx(i,j),0.0) - MIN(Tx(i-1,j),0.0) + (p->j_dir==1 ? MAX(Ty(i,j),0.0) - MIN(Ty(i,j-1),0.0) : 0.0);
        const double net = Tx(i-1,j) - Tx(i,j) + (p->j_dir==1 ? Ty(i,j-1) - Ty(i,j) : 0.0);
        cr(i,j) = dt*out/A;
        res(i,j) = h1(i,j) - h0(i,j) - dt*net/A;

        if(b->hydro!=nullptr)
        {
        if(p->R20>0.0)
        evap(i,j) = MIN(p->R20/1000.0/DAY*dt, MAX(b->hydro->L(i,j),0.0));

        res(i,j) += evap(i,j) - dt*b->hydro->S(i,j);
        }
    }

    for(const conduit &q : cd)
    {
        if(q.r1==1)
        {
        cr(q.i1,q.j1) += dt*q.Q/q.A1;
        res(q.i1,q.j1) += dt*q.Q/q.A1;
        }

        if(q.r2==1)
        res(q.i2,q.j2) -= dt*q.Q/q.A2;
    }

    // the implicit share of the outflow
    int imp = 0;

    SLICELOOP4
    {
        cr(i,j) = cr(i,j)<=0.0 ? 0.0 : (h0(i,j)>1.0e-12 ? cr(i,j)/h0(i,j) : 1.0e20);
        th(i,j) = cr(i,j)>CRX ? 1.0 - CRX/cr(i,j) : 0.0;

        if(th(i,j)>0.0)
        imp = 1;
    }

    pgc->gcsl_start4(p,cr,1);
    pgc->gcsl_start4(p,th,1);

    // conductance of the diffusion [m3/s]
    const bool dif = K0>0.0 || Kstar>0.0 || p->A260>0;

    auto Kc = [&](int a, int c)
    {
        double K = K0;

        if(Kstar>0.0 && h1(a,c)>HMIN)
        {
        const double n = pow(b->ks(a,c),1.0/6.0)/20.0, U = sqrt(b->U(a,c)*b->U(a,c) + b->V(a,c)*b->V(a,c));
        K += Kstar*sqrt(fabs(p->W22))*n*U*pow(h1(a,c),5.0/6.0);
        }

        if(p->A260>0)
        K += b->eddyv(a,c)/0.7;

        return K;
    };

    auto wet = [&](int a, int c)
    {
        return p->flagslice4[(a-p->imin)*p->jmax + (c-p->jmin)]>0 && h0(a,c)>p->A244 && h1(a,c)>p->A244;
    };

    for(i=-1; i<p->knox; ++i)
    for(j=0; j<p->knoy; ++j)
    {
        const bool edge = (i+p->origin_i==-1) || (i+p->origin_i==p->gknox-1);
        Dx(i,j) = (dif && !edge && wet(i,j) && wet(i+1,j)) ? 0.5*(Kc(i,j)+Kc(i+1,j))*MIN(h1(i,j),h1(i+1,j))*face_len(p,1,i,j)/face_dn(p,1,i,j) : 0.0;
    }

    for(i=0; i<p->knox; ++i)
    for(j=-1; j<p->knoy; ++j)
    {
        const bool edge = (j+p->origin_j==-1) || (j+p->origin_j==p->gknoy-1);
        Dy(i,j) = (dif && p->j_dir==1 && !edge && wet(i,j) && wet(i,j+1)) ? 0.5*(Kc(i,j)+Kc(i,j+1))*MIN(h1(i,j),h1(i,j+1))*face_len(p,2,i,j)/face_dn(p,2,i,j) : 0.0;
    }

    impl = pgc->globalimax(imp)>0 || dif;
}

void sflow_transport::transport(lexer *p, fdm2D *b, ghostcell *pgc, substance &s)
{
    const double dt = p->dt, t = p->simtime+0.5*dt;
    slice4 &C = *s.C, &M = *s.M;
    double bin = 0.0, bout = 0.0, bsrc = 0.0;

    SLICELOOP4
    Cn(i,j) = C(i,j);

    pgc->gcsl_start4(p,Cn,1);

    auto open = [&](int a, int c)
    {
        return act(a,c)>0.5 && h0(a,c)>HMIN;
    };

    // the explicit value at a face: upwind with the limited correction (van Leer, Lax-Wendroff factor 1 - nu), scaled down
    // where the cell gives more than half of its content, so that it never gives more than it has
    auto face = [&](int dir, int a, int c, double T)
    {
        const int da = dir==1 ? 1 : 0, dc = dir==2 ? 1 : 0;
        const int s1 = T>=0.0 ? 0 : 1, sd = T>=0.0 ? 1 : -1;
        const int ua = a+s1*da, uc = c+s1*dc;           // upwind cell
        const double cu = Cn(ua,uc);

        if(!open(ua,uc) || !open(ua+sd*da,uc+sd*dc) || !open(ua-sd*da,uc-sd*dc) || cr(ua,uc)>=1.0)
        return cu;

        const double d1 = Cn(ua+sd*da,uc+sd*dc) - cu, d0 = cu - Cn(ua-sd*da,uc-sd*dc);

        if(d0*d1<=0.0)
        return cu;

        const double nu = MIN(dt*fabs(T)/(area(p,ua,uc)*h0(ua,uc)),1.0);
        const double lim = cr(ua,uc)>0.5 ? (1.0-cr(ua,uc))/cr(ua,uc) : 1.0;
        return cu + lim*(1.0-nu)*d0*d1/(d0+d1);
    };

    // concentration of the water that enters at an edge face
    auto cin = [&](double x, double y)
    {
        p->XYout(x,y);

        for(size_t n=s.in.size(); n-->0;)
        if(s.in[n].b.in(x,y))
        return s.in[n].c.at(t);

        return 0.0;
    };

    auto xe = [&](int a, int c) {return p->geo_curv==1 ? p->XC2D[(a-p->imin)*p->jmax + (c-p->jmin)] : p->XP[a+marge];};
    auto ye = [&](int a, int c) {return p->geo_curv==1 ? p->YC2D[(a-p->imin)*p->jmax + (c-p->jmin)] : p->YP[c+marge];};

    // the explicit fluxes; the values stay in ex, ey for the update after the implicit part
    slice1 ex(p);
    slice2 ey(p);

    for(i=-1; i<p->knox; ++i)
    for(j=0; j<p->knoy; ++j)
    {
        const double T = Tx(i,j);
        const bool eW = (i+p->origin_i==-1), eE = (i+p->origin_i==p->gknox-1);
        ex(i,j) = 0.0;

        if(eW && T>0.0) {ex(i,j) = T*cin(xe(i+1,j),ye(i+1,j)); bin += ex(i,j);}
        else if(eE && T<0.0) {ex(i,j) = T*cin(xe(i,j),ye(i,j)); bin -= ex(i,j);}
        else if(T!=0.0) ex(i,j) = T*(1.0 - (T>0.0 ? th(i,j) : th(i+1,j)))*face(1,i,j,T);
    }

    for(i=0; i<p->knox; ++i)
    for(j=-1; j<p->knoy; ++j)
    {
        const double T = Ty(i,j);
        const bool eS = (j+p->origin_j==-1), eN = (j+p->origin_j==p->gknoy-1);
        ey(i,j) = 0.0;

        if(eS && T>0.0) {ey(i,j) = T*cin(xe(i,j+1),ye(i,j+1)); bin += ey(i,j);}
        else if(eN && T<0.0) {ey(i,j) = T*cin(xe(i,j),ye(i,j)); bin -= ey(i,j);}
        else if(T!=0.0) ey(i,j) = T*(1.0 - (T>0.0 ? th(i,j) : th(i,j+1)))*face(2,i,j,T);
    }

    // the known sources: rain, runoff, point sources, loads
    SLICELOOP4
    {
        double q = MAX(res(i,j),0.0)*Cn(i,j);

        if(b->hydro!=nullptr)
        {
        const double r = b->hydro->R(i,j)*s.rain.at(t) + (b->hydro->cpl ? b->hydro->C(i,j)*s.runoff.at(t) : 0.0);
        q += dt*r;
        }

        rhs(i,j) = q;
    }

    if(b->hydro!=nullptr)
    b->hydro->point_cells([&](int ID, int ci, int cj, double rate)
    {
        for(const source &q : s.src)
        if(q.ID==ID)
        rhs(ci,cj) += dt*rate*q.c.at(t);
    });

    for(const load &q : s.ld)
    if(q.r==1)
    rhs(q.i,q.j) += dt*q.q.at(t)/area(p,q.i,q.j);

    SLICELOOP4
    {
        bsrc += rhs(i,j)*area(p,i,j);

        const double A = area(p,i,j);
        double out = MAX(Tx(i,j),0.0) - MIN(Tx(i-1,j),0.0);
        double d = Dx(i,j) + Dx(i-1,j);
        double e = ex(i-1,j) - ex(i,j);

        if(p->j_dir==1)
        {
        out += MAX(Ty(i,j),0.0) - MIN(Ty(i,j-1),0.0);
        d += Dy(i,j) + Dy(i,j-1);
        e += ey(i,j-1) - ey(i,j);
        }

        rhs(i,j) += M(i,j) + dt*e/A;
        dg(i,j) = h1(i,j) - MIN(res(i,j),0.0) + dt*(th(i,j)*out + d)/A;
    }

    vector<double> cc(cd.size(),0.0);

    for(size_t n=0; n<cd.size(); ++n)
    {
        const conduit &q = cd[n];

        // explicit part of the withdrawal
        if(q.r1==1)
        {
        const double e = dt*q.Q*(1.0-th(q.i1,q.j1))/q.A1;
        cc[n] = (1.0-th(q.i1,q.j1))*Cn(q.i1,q.j1);
        rhs(q.i1,q.j1) -= e*Cn(q.i1,q.j1);
        dg(q.i1,q.j1) += dt*q.Q*th(q.i1,q.j1)/q.A1;
        }
    }

    // the coupled part: Gauss-Seidel. The off-diagonals are the inflow from cells with an implicit share and the diffusion,
    // so that few sweeps do where only some shallow cells are implicit
    auto coupled = [&](int a, int c)
    {
        double q = 0.0;
        const double w = Tx(a-1,c), e = Tx(a,c);

        if(w>0.0 && a+p->origin_i>0) q += w*th(a-1,c)*C(a-1,c);
        if(e<0.0 && a+p->origin_i<p->gknox-1) q -= e*th(a+1,c)*C(a+1,c);
        q += Dx(a-1,c)*C(a-1,c) + Dx(a,c)*C(a+1,c);

        if(p->j_dir==1)
        {
        const double so = Ty(a,c-1), n = Ty(a,c);
        if(so>0.0 && c+p->origin_j>0) q += so*th(a,c-1)*C(a,c-1);
        if(n<0.0 && c+p->origin_j<p->gknoy-1) q -= n*th(a,c+1)*C(a,c+1);
        q += Dy(a,c-1)*C(a,c-1) + Dy(a,c)*C(a,c+1);
        }

        return q;
    };

    const int nmax = impl ? 500 : 1;
    vector<double> cw(cd.size(),0.0);

    pgc->gcsl_start4(p,C,1);

    for(int it=0; it<nmax; ++it)
    {
        double err = 0.0, big = 0.0;

        // the conduits: the concentration of the intake
        for(size_t n=0; n<cd.size(); ++n)
        cw[n] = pgc->globalsum(cd[n].r1==1 ? cc[n] + th(cd[n].i1,cd[n].j1)*C(cd[n].i1,cd[n].j1) : 0.0);

        const bool fw = it%2==0;

        for(int m=0; m<p->knox*p->knoy; ++m)
        {
            const int q = fw ? m : p->knox*p->knoy-1-m;
            i = q/p->knoy;
            j = q%p->knoy;

            if(p->flagslice4[IJ]<0 || dg(i,j)<=1.0e-14)
            continue;

            double r = rhs(i,j);

            if(impl)
            r += dt*coupled(i,j)/area(p,i,j);

            for(size_t n=0; n<cd.size(); ++n)
            if(cd[n].r2==1 && cd[n].i2==i && cd[n].j2==j)
            r += dt*cd[n].Q/cd[n].A2*cw[n];

            const double c = r/dg(i,j);
            err = MAX(err,fabs(c-C(i,j)));
            big = MAX(big,fabs(c));
            C(i,j) = c;
        }

        if(!impl)
        break;

        pgc->gcsl_start4(p,C,1);

        double v[2] = {err,big};
        pgc->globalmax(v,2);

        if(v[0]<=1.0e-11*v[1])
        break;
    }

    // the content from the fluxes: conservative whatever the sweeps left
    for(size_t n=0; n<cd.size(); ++n)
    cw[n] = pgc->globalsum(cd[n].r1==1 ? cc[n] + th(cd[n].i1,cd[n].j1)*C(cd[n].i1,cd[n].j1) : 0.0);

    for(i=-1; i<p->knox; ++i)
    for(j=0; j<p->knoy; ++j)
    {
        const double T = Tx(i,j);
        const bool eW = (i+p->origin_i==-1), eE = (i+p->origin_i==p->gknox-1);

        // implicit upwind part and diffusion
        double f = 0.0;

        if(T>0.0 && !eW) f = T*th(i,j)*C(i,j);
        if(T<0.0 && !eE) f = T*th(i+1,j)*C(i+1,j);
        if(eE && T>0.0) bout += ex(i,j)+f;
        if(eW && T<0.0) bout -= ex(i,j)+f;

        ex(i,j) = f - Dx(i,j)*(C(i+1,j)-C(i,j));
    }

    for(i=0; i<p->knox; ++i)
    for(j=-1; j<p->knoy; ++j)
    {
        const double T = Ty(i,j);
        const bool eS = (j+p->origin_j==-1), eN = (j+p->origin_j==p->gknoy-1);
        double f = 0.0;

        if(T>0.0 && !eS) f = T*th(i,j)*C(i,j);
        if(T<0.0 && !eN) f = T*th(i,j+1)*C(i,j+1);
        if(eN && T>0.0) bout += ey(i,j)+f;
        if(eS && T<0.0) bout -= ey(i,j)+f;

        ey(i,j) = f - (p->j_dir==1 ? Dy(i,j)*(C(i,j+1)-C(i,j)) : 0.0);
    }

    SLICELOOP4
    {
        const double A = area(p,i,j);
        double m = rhs(i,j) + dt*(ex(i-1,j) - ex(i,j))/A + MIN(res(i,j),0.0)*C(i,j);

        if(p->j_dir==1)
        m += dt*(ey(i,j-1) - ey(i,j))/A;

        bsrc += MIN(res(i,j),0.0)*C(i,j)*A;
        M(i,j) = m;
    }

    for(size_t n=0; n<cd.size(); ++n)
    {
        const conduit &q = cd[n];

        if(q.r1==1)
        M(q.i1,q.j1) -= dt*q.Q/q.A1*th(q.i1,q.j1)*C(q.i1,q.j1);

        if(q.r2==1)
        M(q.i2,q.j2) += dt*q.Q/q.A2*cw[n];
    }

    SLICELOOP4
    if(h1(i,j)>HMIN)
    C(i,j) = M(i,j)/h1(i,j);

    double v[3] = {dt*bin,dt*bout,bsrc};
    pgc->globalsum(v,3);
    s.bin += v[0];
    s.bout += v[1];
    s.bsrc += v[2];
}

// the orbital velocity at the bed: of SEASTATE, or of a wave height and period with linear theory
void sflow_transport::waves(lexer *p, fdm2D *b, ghostcell*)
{
    if(!Uw)
    for(unique_ptr<slice4> *q : {&Uw,&Tw,&ew[0],&ew[1]})
    q->reset(new slice4(p));

    if(wav==1)
    {
        slice4 Hs(p), Tm(p), Tp(p), Dr(p);
        b->wave->bed_waves(p,Hs,Tm,Tp,*Uw,*Tw,*ew[0],*ew[1],Dr);

        SLICELOOP4
        (*Uw)(i,j) *= sqrt(2.0);                // of the regular wave of the same energy

        return;
    }

    const double H = wH.at(p->simtime+p->dt), T = wT.at(p->simtime+p->dt);

    SLICELOOP4
    {
        (*Uw)(i,j) = (*Tw)(i,j) = 0.0;

        if(!(H>0.0) || !(T>0.0) || h1(i,j)<=p->A244)
        continue;

        const double h = local_depth(b,i,j), kh = water_quality::wave_number(T,h,fabs(p->W22))*h;
        (*Tw)(i,j) = T;

        if(kh<25.0)
        (*Uw)(i,j) = sqrt(2.0)*MIN(H,0.55*h)/4.0*6.283185307179586/T/sinh(kh);
    }
}

void sflow_transport::processes(lexer *p, fdm2D *b, ghostcell *pgc)
{
    using namespace water_quality;

    const double dt = p->dt, dd = dt/DAY, rho = p->W1, g = fabs(p->W22);
    vector<double> dm(sb.size(),0.0);

    const bool sun = !wt.empty();

    if(wav>0 && !muds.empty())
    waves(p,b,pgc);

    SLICELOOP4
    if(h1(i,j)>MAX(p->A244,1.0e-4) && p->wet[IJ]==1)
    {
        const double h = h1(i,j), hl = local_depth(b,i,j), A = area(p,i,j);
        const double U = sqrt(b->U(i,j)*b->U(i,j) + b->V(i,j)*b->V(i,j));

        // the new concentration of substance n
        auto put = [&](size_t n, double c)
        {
            slice4 &C = *sb[n]->C;
            const double d = h*(c-C(i,j));
            (*sb[n]->M)(i,j) += d;
            dm[n] += d*A;
            C(i,j) = c;
        };

        // heat
        if(nT>=0)
        {
            const substance &s = *sb[nT];
            const double T = (*s.C)(i,j);

            if(s.Kex>=0.0)
            put(nT,s.Tex + (T-s.Tex)*exp(-s.Kex*dt/(rho*4184.0*hl)));

            else if(sun)
            put(nT,heat_step(T,hl,dt,now,rho*4184.0));
        }

        const double T = temperature(i,j), S = salinity(i,j);

        for(size_t n=0; n<sb.size(); ++n)
        {
            const substance &s = *sb[n];
            double k = s.k>0.0 ? arrhenius(s.k,s.theta,T) : 0.0;

            if(s.type==BACTERIA)
            k += mancini(T,S,sun ? now.sun : 0.0,s.ke,hl);

            if(s.w>0.0 && s.type!=MUD)
            k += s.w/hl;

            if(k>0.0)
            {
                const double c0 = (*s.C)(i,j), c1 = c0*exp(-k*dd);
                put(n,c1);

                // the part that decays (not that which settles) becomes the products
                for(const product &q : s.pr)
                put(q.n,(*sb[q.n]->C)(i,j) + q.y*(c0-c1)*(k - (s.w>0.0 && s.type!=MUD ? s.w/hl : 0.0))/k);
            }

            if(s.type!=OXYGEN)
            continue;

            // oxygen: reaeration exact against the sources of the step; the oxidation takes what is there
            const double O = (*s.C)(i,j), Os = oxygen_saturation(T,S);
            double ka = s.law==4 ? s.ka : (U>1.0e-6 ? (s.law==0 ? covar(U,hl) : (s.law==1 ? oconnor_dobbins(U,hl) : (s.law==2 ? churchill(U,hl) : owens_gibbs(U,hl)))) : 0.0);

            if(sun && s.law!=4)
            ka = MAX(ka,banks_herrera(now.W)/hl);

            ka = arrhenius(ka,1.024,T);

            const double f = s.half>0.0 ? MAX(O,0.0)/(MAX(O,0.0)+s.half) : 1.0;
            double need = 0.0;
            vector<double> ds(s.ox.size(),0.0);

            for(size_t q=0; q<s.ox.size(); ++q)
            {
            ds[q] = MAX((*sb[s.ox[q].n]->C)(i,j),0.0)*(1.0-exp(-arrhenius(s.ox[q].k,s.ox[q].theta,T)*f*dd));
            need += s.ox[q].o*ds[q];
            }

            const double e = exp(-ka*dd), w = ka*dd>1.0e-8 ? (1.0-e)/(ka*dd) : 1.0;      // a constant source of the step
            const double Oa = Os + (O-Os)*e + w*dd*(s.P - s.R - (s.sod>0.0 ? arrhenius(s.sod,s.sodtheta,T)/hl : 0.0));
            const double share = need*w>MAX(Oa,0.0) ? MAX(Oa,0.0)/(need*w) : 1.0;

            for(size_t q=0; q<s.ox.size(); ++q)
            {
            put(s.ox[q].n,(*sb[s.ox[q].n]->C)(i,j) - share*ds[q]);

            for(const product &r : sb[s.ox[q].n]->pr)
            put(r.n,(*sb[r.n]->C)(i,j) + r.y*share*ds[q]);
            }

            put(n,MAX(Oa - share*need*w,0.0));
        }

        // mud
        if(!muds.empty())
        {
            const double n = nbed>0.0 ? nbed : pow(b->ks(i,j),1.0/6.0)/20.0, cb = g*n*n/pow(hl,1.0/3.0);
            double tau = rho*cb*U*U;

            if(b->veg!=nullptr)
            tau *= b->veg->bed_share(i,j,cb,hl);

            const double us = sqrt(tau/rho), G = sqrt(us*us*U/(hl*p->W2));

            // waves: the largest stress of the cycle
            if(wav>0)
            {
            const double z0 = pow(20.0*n,6.0)/30.0;
            const double c = U>1.0e-10 ? (b->U(i,j)*(*ew[0])(i,j) + b->V(i,j)*(*ew[1])(i,j))/U : 1.0;
            tau = wave_current(tau,wave_stress((*Uw)(i,j),(*Tw)(i,j),z0,rho),wav==1 ? c : 1.0);
            }

            (*taub)(i,j) = tau;
            double Cs = 0.0;

            for(int m : muds)
            Cs += (*sb[m]->C)(i,j);

            // deposition, implicit
            vector<double> cm(muds.size());

            for(size_t q=0; q<muds.size(); ++q)
            {
                const double c = (*sb[muds[q]]->C)(i,j);
                const double c1 = c/(1.0 + dt*deposition(sb[muds[q]]->md,sb[muds[q]]->md.k>0.0 ? Cs : c,tau,us,hl,G)/hl);

                if(!lay.empty())
                (*bedm[q])(i,j) += h*(c-c1);

                cm[q] = c1;
            }

            // erosion: layer by layer, each for the time it lasts
            double left = dt;

            for(size_t l=0; l<lay.size() && left>0.0; ++l)
            {
                double m = 0.0;

                for(size_t q=0; q<muds.size(); ++q)
                m += (*bedm[l*muds.size()+q])(i,j);

                if(m<=1.0e-12)
                continue;

                // (a cell that is partly wet, A 237: the wet part)
                const double E = erosion(tau,lay[l].taue,lay[l].M)*MIN(h/hl,1.0);

                if(E<=0.0)
                break;

                const double d = MIN(E*left,m);
                left -= d/E;

                for(size_t q=0; q<muds.size(); ++q)
                {
                    slice4 &B = *bedm[l*muds.size()+q];
                    const double x = d*B(i,j)/m;
                    B(i,j) -= x;
                    cm[q] += x/h;
                }

                if(d<m)
                break;
            }

            for(size_t q=0; q<muds.size(); ++q)
            put(muds[q],cm[q]);
        }
    }

    // the bed consolidates also below dry cells
    if(!lay.empty())
    {
        SLICELOOP4
        {
            double z = 0.0;

            for(size_t q=0; q<muds.size(); ++q)
            {
                for(size_t l=lay.size()-1; l>0; --l)
                if(lay[l-1].r>0.0)
                {
                    const double x = (*bedm[(l-1)*muds.size()+q])(i,j)*(1.0-exp(-lay[l-1].r*dd));
                    (*bedm[(l-1)*muds.size()+q])(i,j) -= x;
                    (*bedm[l*muds.size()+q])(i,j) += x;
                }

                for(size_t l=0; l<lay.size(); ++l)
                z += (*bedm[l*muds.size()+q])(i,j)/lay[l].rho;
            }

            (*bedt)(i,j) = z;
        }

        pgc->gcsl_start4(p,*bedt,1);
        pgc->gcsl_start4(p,*taub,1);
    }

    pgc->globalsum(dm.data(),int(dm.size()));

    for(size_t n=0; n<sb.size(); ++n)
    {
        sb[n]->bproc += dm[n];
        pgc->gcsl_start4(p,*sb[n]->C,1);
        pgc->gcsl_start4(p,*sb[n]->M,1);
    }
}

void sflow_transport::write(lexer *p, fdm2D*, ghostcell *pgc)
{
    const double t = p->simtime+p->dt;

    for(auto &s : sb)
    {
        const double m = content(p,pgc,*s->M);

        if(p->mpirank==0)
        s->log<<t<<" "<<m<<" "<<s->bin<<" "<<s->bout<<" "<<s->bsrc<<" "<<s->bproc<<" "<<m - (s->m0 + s->bin - s->bout + s->bsrc + s->bproc)<<"\n";

        if(p->P51>0)
        {
            vector<double> v(p->P51,-1.0e20);

            for(int n=0; n<p->P51; ++n)
            if(gf[n]==1)
            v[n] = (*s->C)(gi[n],gj[n]);

            pgc->globalmax(v.data(),p->P51);

            if(p->mpirank==0)
            {
                s->gau<<t;
                for(double q : v)
                s->gau<<" "<<q;
                s->gau<<"\n";
            }
        }
    }

    if(p->count%200==0)
    flush();
}

void sflow_transport::flush()
{
    for(auto &s : sb)
    {
    s->log.flush();
    s->gau.flush();
    }
}

void sflow_transport::fields(const function<void(const string&, const string&, slice4&)> &f)
{
    for(auto &s : sb)
    f(s->name,s->unit,*s->C);

    if(taub)
    f("mud_bed_shear_stress","N/m2",*taub);

    if(bedt && !lay.empty())
    f("mud_bed_thickness","m",*bedt);
}

void sflow_transport::offset_vtp(lexer *p, int *offset, int &n)
{
    fields([&](const string&, const string&, slice4&)
    {
    offset[n] = offset[n-1] + sizeof(float)*(p->pointnum2D) + sizeof(int);
    ++n;
    });
}

void sflow_transport::name_vtp(ostream &out, int *offset, int &n)
{
    fields([&](const string &name, const string&, slice4&)
    {
    out<<"<DataArray type=\"Float32\" Name=\""<<name<<"\" format=\"appended\" offset=\""<<offset[n]<<"\"/>\n";
    ++n;
    });
}

void sflow_transport::name_pvtp(ostream &out)
{
    fields([&](const string &name, const string&, slice4&) {out<<"<PDataArray type=\"Float32\" Name=\""<<name<<"\"/>\n";});
}

void sflow_transport::print_vtp(lexer *p, ostream &out)
{
    // at a node the mean of the wet cells around it: the concentration of a dry cell is the one it had
    fields([&](const string&, const string&, slice4 &f)
    {
        const int len = sizeof(float)*p->pointnum2D;
        out.write((const char*)&len,sizeof(int));

        TPSLICELOOP
        {
            double v = 0.0, w = 0.0;

            for(int a=0; a<2; ++a)
            for(int c=0; c<2; ++c)
            {
            const int jj = p->j_dir==1 ? j+c : 0;
            const double q = h1(i+a,jj)>HMIN ? 1.0 : 1.0e-9;
            v += q*f(i+a,jj);
            w += q;
            }

            const float x = float(v/w);
            out.write((const char*)&x,sizeof(float));
        }
    });
}

void sflow_transport::ckpt_fields(const function<void(const char*, char, double*)> &fd)
{
    fd("transport_h",'S',h1.V);

    for(size_t n=0; n<sb.size(); ++n)
    {
    fd(("transport_C_"+to_string(n)).c_str(),'S',sb[n]->C->V);
    fd(("transport_M_"+to_string(n)).c_str(),'S',sb[n]->M->V);
    }

    for(size_t n=0; n<bedm.size(); ++n)
    fd(("transport_bed_"+to_string(n)).c_str(),'S',bedm[n]->V);

    if(bedt)
    {
    fd("transport_bedt",'S',bedt->V);
    fd("transport_taub",'S',taub->V);
    }
}

void sflow_transport::ckpt_state(vector<double> &v) const
{
    v.assign(1,double(sb.size()));

    for(const auto &s : sb)
    for(double q : {s->bin,s->bout,s->bsrc,s->bproc,s->m0})
    v.push_back(q);
}

bool sflow_transport::ckpt_restore(const vector<double> &v)
{
    if(v.size()!=1+5*sb.size() || v[0]!=double(sb.size()))
    return false;

    size_t k = 1;

    for(auto &s : sb)
    for(double *q : {&s->bin,&s->bout,&s->bsrc,&s->bproc,&s->m0})
    *q = v[k++];

    return true;
}
