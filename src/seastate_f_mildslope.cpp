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


#include"seastate_f.h"
#include"seastate_mildslope.h"
#include"fdm_seastate.h"
#include"seastate_grid.h"
#include"seastate_store.h"
#include"seastate_dispersion.h"
#include"lexer.h"
#include"ghostcell.h"
#include<algorithm>
#include<cmath>
#include<cstdint>
#include<cstdio>
#include<fstream>
#include<iomanip>
#include<iostream>
#include<mpi.h>

/*--------------------------------------------------------------------
Diffraction by SEASTATE itself (A 718 4)

  transfer_solve   after the first solution of a stationary run: the waves
                   around the structures, islands and shoals of the
                   domain from the mild-slope equation
                   (seastate_mildslope), one solution per frequency for
                   all directions, as the transfer function K that A 718 3
                   reads from an FNPF run. The run needs no input for it:

    first axis     the axis of the grid next to the mean direction of the
                   waves
    box            the domain without the three cells at its edges
    incident       the spectrum in the unsheltered cells of the offshore
                   edge of the box
    band, sector   the frequencies with 0.5 to 98.5 % of its energy, up to
                   12 bands; the directions with 98 % of it, the bins of
                   SEASTATE, less than 85 deg from the first axis
    cells          twelve per wave length in the mean depth of the box, a
                   whole number per cell of SEASTATE, for every frequency
                   its own, or, where the cells of SEASTATE are smaller,
                   a whole number of them per cell for all frequencies.
                   Down to five where more than Nmax cells were needed
    shore          reflects by its slope under water, the frequency and Hs
                   at the offshore edge (Battjes): a flat one absorbs, a
                   quay or a breakwater reflects

                   The frequencies are shared out to the ranks. K goes
                   through the file seastate-diffraction.r3k (format of
                   seastate_transfer), which is removed again, to all
                   ranks; from there on everything is as with A 718 3
--------------------------------------------------------------------*/

namespace
{
    const double pi = 3.14159265358979323846;
    const double cpl = 12.0;            // cells per wave length
    const double Nmax = 1.0e6;          // cells of a mild-slope grid

    double turn(double a)
    {
        return a - 2.0*pi*std::floor((a+pi)/(2.0*pi));
    }

    template<class T> void put(std::ofstream &o, const T *v, size_t n)
    {
        o.write(reinterpret_cast<const char*>(v),std::streamsize(n*sizeof(T)));
    }
}

void seastate_f::transfer_solve(lexer *p, ghostcell *pgc)
{
    const seastate_grid &g = *e->grid;
    const double t0 = pgc->timer();
    const int gx = p->gknox, gy = p->gknoy;
    auto sum = [&](std::vector<double> &v) {MPI_Allreduce(MPI_IN_PLACE,v.data(),int(v.size()),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);};
    auto stop = [&](const std::string &msg)
    {
        if(p->mpirank==0)
        cout<<endl<<"SEASTATE input error  --  A 718 4: "<<msg<<endl<<endl;
        pgc->final(true);
    };

    // the grid, the depth (land: minus the height of the bed over the water) and Hs of the whole domain
    std::vector<double> xf(gx+1,0.0), yf(gy+1,0.0), d(size_t(gx)*gy,0.0), hs(d.size(),0.0), q(4,0.0);
    ILOOP
    xf[i+p->origin_i+1] = p->origin_j==0 ? p->XN[IP1] : 0.0;
    JLOOP
    yf[j+p->origin_j+1] = p->origin_i==0 ? p->YN[JP1] : 0.0;
    if(p->origin_i==0 && p->origin_j==0)
    {
    i=0; j=0;
    xf[0] = p->XN[IP];
    yf[0] = p->YN[JP];
    }

    double ex = 0.0, ey = 0.0;
    SLICELOOP4
    if(e->wet(i,j)==1)
    {
    const float *N = e->N->spec(i,j);
        for(int l=0; l<g.nsig; ++l)
        for(int m=0; m<g.ndir; ++m)
        {
        const double a = double(N[g.bin(l,m)])*g.sig[l]*g.sig[l]*g.dth[m];
        ex += a*g.costh[m];
        ey += a*g.sinth[m];
        }
    q[0] += 1.0;
    q[1] += e->bed(i,j)+e->depth(i,j);
    }
    q[2] = ex;
    q[3] = ey;
    sum(q);
    sum(xf);
    sum(yf);
    if(!(q[0]>0.0) || !(std::hypot(q[2],q[3])>0.0))
    return;
    const double zlev = q[1]/q[0];

    SLICELOOP4
    {
    const size_t c = size_t(i+p->origin_i)*gy+(j+p->origin_j);
    d[c] = e->wet(i,j)==1 ? e->depth(i,j) : -std::max(e->bed(i,j)-zlev,0.01);
    hs[c] = e->wet(i,j)==1 ? e->Hs(i,j) : 0.0;
    }
    sum(d);
    sum(hs);

    // the first axis next to the mean direction
    const int turns = (int(std::lround(std::atan2(q[3],q[2])/(0.5*pi)))+4)%4;
    const double alpha = turn(0.5*pi*turns);
    const double ca = turns==0 ? 1.0 : (turns==2 ? -1.0 : 0.0), sa = turns==1 ? 1.0 : (turns==3 ? -1.0 : 0.0);

    const int rim = 3;
    if(gx<2*rim+8 || gy<2*rim+8)
    stop("the domain has too few cells");
    const int i0 = rim, i1 = gx-1-rim, j0 = rim, j1 = gy-1-rim;
    const double X0 = xf[i0], X1 = xf[i1+1], Y0 = yf[j0], Y1 = yf[j1+1];
    const double Lx = (turns%2==0) ? X1-X0 : Y1-Y0, Ly = (turns%2==0) ? Y1-Y0 : X1-X0;
    // the corner of the box where the first axis starts, its second axis to the left
    const double ox = (turns==0 || turns==3) ? X0 : X1, oy = (turns==0 || turns==1) ? Y0 : Y1;

    // the offshore edge: its wet cells with at least 70 % of the largest Hs of the edge
    std::vector<std::pair<int,int>> row, ref;
    if(turns%2==0)
    for(int b=j0; b<=j1; ++b)
    row.push_back({turns==0 ? i0 : i1,b});
    else
    for(int a=i0; a<=i1; ++a)
    row.push_back({a,turns==1 ? j0 : j1});
    double hm = 0.0;
    for(auto &r : row)
    hm = std::max(hm,hs[size_t(r.first)*gy+r.second]);
    double dref = 0.0;
    for(auto &r : row)
    if(hm>0.0 && hs[size_t(r.first)*gy+r.second]>=0.7*hm)
    {
    ref.push_back(r);
    dref += d[size_t(r.first)*gy+r.second];
    }
    if(ref.empty())
    stop("no waves at the offshore edge of the domain");
    dref /= double(ref.size());

    // the incident spectrum there; what goes out through this edge again, turned over the shallow water, is no part of it
    std::vector<double> E(size_t(g.nbin),0.0);
    for(auto &r : ref)
    {
    const int a = r.first-p->origin_i, b = r.second-p->origin_j;
        if(a<0 || b<0 || a>=p->knox || b>=p->knoy)
        continue;
    const float *N = e->N->spec(a,b);
        for(int l=0; l<g.nsig; ++l)
        for(int m=0; m<g.ndir; ++m)
        E[size_t(l)*g.ndir+m] += double(N[g.bin(l,m)])*g.sig[l]*g.dsig[l]*g.dth[m]/double(ref.size());
    }
    sum(E);
    double etot = 0.0;
    std::vector<double> el(g.nsig,0.0), em(g.ndir,0.0);
    for(int l=0; l<g.nsig; ++l)
    for(int m=0; m<g.ndir; ++m)
    if(std::fabs(turn(g.theta[m]-alpha))<85.0*pi/180.0)
    {
    const double v = E[size_t(l)*g.ndir+m];
    etot += v;
    el[l] += v;
    em[m] += v;
    }
    const double Hin = 4.0*std::sqrt(etot);

    int l0 = 0, l1 = g.nsig-1;
    for(double s=0.0; l0<l1; ++l0)
    if((s += el[l0])>0.005*etot)
    break;
    for(double s=0.0; l1>l0; --l1)
    if((s += el[l1])>0.015*etot)
    break;

    // the sector: from the bin of the mean direction to both sides
    const double dth = g.dtheta;
    double cx = 0.0, cy = 0.0;
    for(int m=0; m<g.ndir; ++m)
    {
    cx += em[m]*g.costh[m];
    cy += em[m]*g.sinth[m];
    }
    const double mean = std::atan2(cy,cx);
    int mm = 0;
    for(int m=0; m<g.ndir; ++m)
    if(std::cos(g.theta[m]-mean)>std::cos(g.theta[mm]-mean))
    mm = m;
    int side = 0;
    for(double in=0.0; std::fabs(turn(g.theta[mm]-alpha))+(side+1)*dth<85.0*pi/180.0; ++side)
    {
    in = 0.0;
        for(int m=0; m<g.ndir; ++m)
        if(std::fabs(turn(g.theta[m]-g.theta[mm]))<(side+0.5)*dth)
        in += em[m];
        if(in>=0.98*etot)
        break;
    }
    const int nd = 2*side+1;
    const double th0 = g.theta[mm]-side*dth;
    std::vector<double> th(nd);
    for(int n=0; n<nd; ++n)
    th[n] = th0+n*dth-alpha;            // in the frame of the box

    // the cells of the mild-slope grid
    double dmean = 0.0, nwet = 0.0, cell = 1.0e30;
    for(int a=i0; a<=i1; ++a)
    for(int b=j0; b<=j1; ++b)
    if(d[size_t(a)*gy+b]>0.0)
    {
    dmean += d[size_t(a)*gy+b];
    nwet += 1.0;
    }
    dmean /= std::max(nwet,1.0);
    for(int a=i0; a<=i1; ++a)
    cell = std::min(cell,xf[a+1]-xf[a]);
    for(int b=j0; b<=j1; ++b)
    cell = std::min(cell,yf[b+1]-yf[b]);
    auto length = [&](double fr) {return 2.0*pi/seastate_wavenumber(2.0*pi*fr,std::max(dmean,0.1));};
    double flo = (g.sig[l0]-0.5*g.dsig[l0])/(2.0*pi), fhi = (g.sig[l1]+0.5*g.dsig[l1])/(2.0*pi);

    // the shortest waves that Nmax cells hold with five cells per length: shorter ones stay without diffraction
    const double lmin = 5.0*std::sqrt(Lx*Ly/Nmax);
    const double fall = fhi;
    while(l1>l0+1 && length(fhi)<lmin)
    {
    --l1;
    fhi = (g.sig[l1]+0.5*g.dsig[l1])/(2.0*pi);
    }
    double band = 0.0;
    for(int l=l0; l<=l1; ++l)
    band += el[l];
    if(length(fhi)<lmin || band<0.3*etot)
    stop("the domain is too large for diffraction: more than "+std::to_string(int(Nmax))+" cells for waves of "+std::to_string(lmin)
         +" m. A smaller domain (G 1 does not help here), or A 718 3 with the transfer function of a part of it");
    if(fhi<fall && p->mpirank==0)
    cout<<endl<<"!!! SEASTATE A 718 4: the domain is large: waves above "<<fhi<<" Hz, "<<100.0*(1.0-band/etot)<<" % of the energy, stay without diffraction !!!"<<endl<<endl;

    const int nf = std::min(std::max(l1-l0+1,4),12);
    const double df = (fhi-flo)/nf, f0 = flo+0.5*df;
    const double lam = length(fhi);

    // the cells of the file: those of SEASTATE, or cn of them where they are finer than needed
    const int cn = std::max(int(std::floor(lam/cpl/cell+0.01)),1);
    const double pc = cell*cn;
    const int px = int(std::floor(Lx/pc+1.0e-6)), py = int(std::floor(Ly/pc+1.0e-6));
    if(double(px)*py>Nmax)
    stop("the domain has more than "+std::to_string(int(Nmax))+" cells");

    // nb x nb cells of the mild-slope grid in one of them, for the frequency n
    std::vector<int> nbf(nf,1);
    for(int n=0; n<nf; ++n)
    {
    nbf[n] = std::max(int(std::ceil(pc/(length(f0+n*df)/cpl)-0.05)),1);
    while(nbf[n]>1 && double(px)*py*nbf[n]*nbf[n]>1.3*Nmax)
    --nbf[n];
    }

    // the depth: between the centres of the cells of SEASTATE, or the mean over those in a cell; land where half of them are
    // land, or where land closes it from side to side
    auto sample = [&](double X, double Y, int nb)
    {
        const int a = std::min(std::max(int(std::upper_bound(xf.begin(),xf.end(),X)-xf.begin())-1,0),gx-1);
        const int b = std::min(std::max(int(std::upper_bound(yf.begin(),yf.end(),Y)-yf.begin())-1,0),gy-1);
        const double v = d[size_t(a)*gy+b];
        if(!(v>0.0) || nb==1)
        return std::max(v,0.0);
        // linear between the centres of the cells; towards land its height counts up to the depth here: the water ends at
        // the face of the cell at the earliest
        const double x = 0.5*(xf[a]+xf[a+1]), y = 0.5*(yf[b]+yf[b+1]);
        const int a1 = std::min(std::max(X>x ? a+1 : a-1,0),gx-1), b1 = std::min(std::max(Y>y ? b+1 : b-1,0),gy-1);
        const double v1 = std::max(d[size_t(a1)*gy+b],-v), v2 = std::max(d[size_t(a)*gy+b1],-v), v3 = std::max(d[size_t(a1)*gy+b1],-v);
        const double u = a1!=a ? (X-x)/(0.5*(xf[a1]+xf[a1+1])-x) : 0.0, w = b1!=b ? (Y-y)/(0.5*(yf[b1]+yf[b1+1])-y) : 0.0;
        return std::max((1.0-u)*((1.0-w)*v+w*v2)+u*((1.0-w)*v1+w*v3),0.02*v);
    };
    auto depths = [&](int nb, std::vector<double> &dm)
    {
    const int ns = nb>1 ? 1 : cn, mx = px*nb, my = py*nb;
    const double dx = pc/nb;
    dm.assign(size_t(mx)*my,0.0);
        for(int a=0; a<mx; ++a)
        for(int b=0; b<my; ++b)
        {
        double w = 0.0, sw = 0.0;
        std::vector<int> ra(ns,0), rb(ns,0);
            for(int u=0; u<ns; ++u)
            for(int v=0; v<ns; ++v)
            {
            const double A = (a+(u+0.5)/ns)*dx, B = (b+(v+0.5)/ns)*dx, z = sample(ox+ca*A-sa*B,oy+sa*A+ca*B,nb);
                if(z>0.0)
                {
                w += 1.0;
                sw += z;
                }
                else
                ra[u] = rb[v] = 1;
            }
        const bool shut = *std::min_element(ra.begin(),ra.end())==1 || *std::min_element(rb.begin(),rb.end())==1;
        dm[size_t(a)*my+b] = (w<0.5*ns*ns || shut) && w<ns*ns ? 0.0 : sw/w;
        }
    };

    // the frequencies shared out to the ranks, the largest grids first: |K|^2 and the energy flux, means over the points
    // of the file
    const int size = p->mpi_size, me = p->mpirank;
    std::vector<std::vector<float>> P(nf);
    std::vector<double> dm;
    depths(1,dm);
    std::vector<float> wp(size_t(px)*py), dp(wp.size());
    for(size_t c=0; c<wp.size(); ++c)
    {
    wp[c] = dm[c]>0.0 ? 1.0f : 0.0f;
    dp[c] = float(dm[c]);
    }

    std::vector<int> owner(nf,0);
    std::vector<double> load(size,0.0);
    for(int n=nf-1; n>=0; --n)
    {
    owner[n] = int(std::min_element(load.begin(),load.end())-load.begin());
    load[owner[n]] += std::pow(double(nbf[n]),3.0);
    }

    double res = 0.0, sec = 0.0;
    seastate_mildslope *ms = nullptr;
    int nb = 0;
    for(int n=nf-1; n>=0; --n)
    if(owner[n]==me)
    {
        if(nbf[n]!=nb)
        {
        nb = nbf[n];
        depths(nb,dm);
        delete ms;
        ms = new seastate_mildslope(px*nb,py*nb,pc/nb,dm,dref);
        ms->shore(Hin);
        }
    const int mx = px*nb, my = py*nb;
    std::vector<std::vector<float>> K, U, V;
    ms->solve(f0+n*df,th,K,U,V);
    res = std::max(res,ms->residual);
    sec += ms->seconds;
    P[n].assign(size_t(px)*py*nd*3,0.0f);
    std::vector<float> w(size_t(px)*py,0.0f);
        for(int a=0; a<mx; ++a)
        for(int b=0; b<my; ++b)
        {
        const size_t c = size_t(a)*my+b, t = size_t(a/nb)*py+b/nb;
            if(!(dm[c]>0.0))
            continue;
        w[t] += 1.0f;
            for(int k=0; k<nd; ++k)
            {
            float *o = &P[n][t*nd*3+3*k];
            o[0] += K[k][c];
            o[1] += U[k][c]*K[k][c];
            o[2] += V[k][c]*K[k][c];
            }
        }
        for(size_t c=0; c<w.size(); ++c)
        for(int k=0; k<nd; ++k)
        {
        float *o = &P[n][c*nd*3+3*k];
        const float r = o[0]>0.0f ? 1.0f/std::max(o[0],std::hypot(o[1],o[2])) : 0.0f;
        const float x = o[1]*r, y = o[2]*r;
        o[0] /= std::max(w[c],1.0f);
        o[1] = float(ca)*x-float(sa)*y;             // in the frame of the model
        o[2] = float(sa)*x+float(ca)*y;
        }
    }
    delete ms;
    res = pgc->globalmax(res);
    sec = pgc->globalmax(sec);

    // the file, a row of points at a time
    tname = "seastate-diffraction.r3k";
    std::ofstream out;
    if(me==0)
    {
    out.open(tname,std::ios::binary);
    const int32_t hd[6] = {2,px,py,nf,nd,int32_t(ref.size())};
    const double s = pc, v[12] = {ox+(ca-sa)*0.5*s,oy+(sa+ca)*0.5*s,s,s,alpha,f0,df,th0,dth,dref,zlev,0.0};
    put(out,"R3KT",4);
    put(out,hd,6);
    put(out,v,12);
        for(auto &r : ref)
        {
        const double xy[2] = {0.5*(xf[r.first]+xf[r.first+1]),0.5*(yf[r.second]+yf[r.second+1])};
        put(out,xy,2);
        }
    }

    const double taper = std::max(4.0*cell,0.25*lam);
    const size_t len = size_t(py)*nd*3, nc = size_t(nf)*nd;
    std::vector<float> line(size_t(py)*(2+3*nc)), all(len*nf);
    for(int a=0; a<px; ++a)
    {
        for(int n=0; n<nf; ++n)
        {
        const int r = owner[n];
        if(r==me && me!=0)
        MPI_Send(&P[n][size_t(a)*len],int(len),MPI_FLOAT,0,n,pgc->mpi_comm);
        if(me==0 && r==0)
        std::copy(&P[n][size_t(a)*len],&P[n][size_t(a)*len]+len,&all[len*n]);
        if(me==0 && r!=0)
        MPI_Recv(&all[len*n],int(len),MPI_FLOAT,r,n,pgc->mpi_comm,MPI_STATUS_IGNORE);
        }
        if(me!=0)
        continue;

        for(int b=0; b<py; ++b)
        {
        const size_t c = size_t(a)*py+b;
        float *o = &line[size_t(b)*(2+3*nc)];
        // 1 from taper on, falling to the edges but the offshore one; not 0 on water: K feeds the companion solution
        const double u = std::min(std::max(std::min(std::min((px-1-a)*pc,b*pc),(py-1-b)*pc)/taper,0.0),1.0);
        o[0] = wp[c]>0.0f ? float(std::max(u*u*(3.0-2.0*u),1.0e-4)) : 0.0f;
        o[1] = dp[c];
            for(int n=0; n<nf; ++n)
            for(int k=0; k<nd; ++k)
            for(int s=0; s<3; ++s)
            o[2+size_t(s)*nc+size_t(n)*nd+k] = all[len*n+size_t(b)*nd*3+3*k+s];
        }
    put(out,line.data(),line.size());
    }
    if(me==0)
    out.close();
    MPI_Barrier(pgc->mpi_comm);

    if(me==0)
    {
    const streamsize pr = cout.precision();
    cout<<setprecision(4)<<"SEASTATE diffraction (A 718 4): the waves around the structures from the mild-slope equation, "<<Lx<<" x "<<Ly<<" m, cells of "
        <<pc/nbf[nf-1]<<" m for the shortest waves of "<<lam<<" m and "<<pc/nbf[0]<<" m for the longest; "<<nf<<" frequencies "<<flo<<" to "<<fhi<<" Hz, "<<nd<<" directions of "<<dth*180.0/pi
        <<" deg around "<<g.theta[mm]*180.0/pi<<" deg; incident Hs "<<Hin<<" m in "<<dref<<" m; "<<pgc->timer()-t0<<" s ("<<sec
        <<" s in the solver), residual "<<setprecision(1)<<res<<endl;
    cout.precision(pr);
    }

    transfer_ini(p,pgc);

    MPI_Barrier(pgc->mpi_comm);
    if(me==0)
    std::remove(tname.c_str());
}
