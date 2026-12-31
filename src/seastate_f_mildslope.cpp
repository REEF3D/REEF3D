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
#include"seastate_transfer.h"
#include"fdm_seastate.h"
#include"seastate_grid.h"
#include"seastate_store.h"
#include"seastate_dispersion.h"
#include"seastate_source.h"
#include"seastate_implicit.h"
#include"seastate_param.h"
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

  transfer_solve   after the first solution of the run: the waves around the
                   structures, islands and shoals of the domain from the
                   mild-slope equation (seastate_mildslope), one solution
                   per frequency for all directions, as the transfer
                   function K that A 718 3 reads from an FNPF run. The run
                   needs no input for it:

    first axis     the axis of the grid next to the mean direction of the
                   waves
    box            the domain without the three cells at its edges
    incident       the spectrum in the unsheltered cells of the offshore
                   edge of the box
    band, sector   the frequencies with 0.5 to 98.5 % of its energy, up to
                   12 bands; the directions with 98 % of it, the bins of
                   SEASTATE, less than 85 deg from the first axis
    cells          sixteen per wave length in the mean depth of the box, a
                   whole number per cell of SEASTATE, for every frequency
                   its own, or, where the cells of SEASTATE are smaller,
                   a whole number of them per cell for all frequencies.
                   Down to five where more than Nmax cells were needed
    shoreline      through the cells, where the bed between the centres of
                   the cells of SEASTATE meets the water; at the faces of
                   a cell that is higher than the water next to it is deep
    sides          with zero gradient (A 712 2) the coast goes on beyond the
                   side as it is there, a beach, a breakwater, else (A 712 0,
                   1) it ends there and open water goes on
    shore          reflects by its slope under water, the frequency and Hs
                   in front of it (seastate_mildslope): a flat one
                   absorbs, a quay or a breakwater reflects
    speed          of the waves by their height (Kirby and Dalrymple 1986)
    losses         breaking (A 740 1, Battjes and Janssen with A 741) of the
                   whole sea and friction at the bed (A 742 1, A 743) in the
                   solutions themselves. The sea comes from the solutions:
                   up to eight rounds, until its Hs changes by less than 1 %
                   of the incident one. Reefs and skerries that the waves
                   break on let little through; without the losses the
                   waves behind them are far too high. The companion
                   solution (seastate_f::companion) has the same losses of
                   the run (transfer_losses), else they would count twice

                   The frequencies are shared out to the ranks. K goes
                   through the file seastate-diffraction.r3k (format of
                   seastate_transfer), which is removed again, to all
                   ranks; from there on everything is as with A 718 3
  transfer_renew   K holds for the depths and the sea it was solved for. Runs
                   with SFLOW or NHFLOW and nonstationary runs solve again
                   when they have changed:
    depths         tide, surge, set-up, the bed: the wave number of the mean
                   frequency by 2 % in the mean of the wet cells, or the
                   mean depth of the shallow ones, less than twice the
                   incident Hs, where the waves break, by 3 % (the changes
                   without their sign; cells that dry or are flooded too)
    sea            at the reference points: Hs by 10 %, the mean frequency
                   by 5 %, the mean direction by 5 deg
                   The solution starts from the sea of the last one. In
                   between K is held, the spectra around it are those of
                   the time, and the waves lose by breaking what the
                   solutions lose, not what their Hs gives in the depth of
                   now (breaking, for the force on the current, the roller):
                   the rate is steep in Hs/h, a set-up a few cm off would
                   take the force away that makes it. The waves are taken as in balance with the
                   sea at the offshore edge, and K knows no current
--------------------------------------------------------------------*/

namespace
{
    // the loss rate of the energy E [m^2] of a sea in the depth h, Battjes and Janssen (1978) as in seastate_source; km: the
    // mean wave number of WAM for the limit of the steepness (without whitecapping), 0: none
    double breaking_rate(double E, double h, double sig, double km, double alpha, double gamma)
    {
        const double Hm = km>0.0 ? 0.88/km*std::tanh(gamma*h*km/0.88) : gamma*h, b = 8.0*E/(Hm*Hm), Qb = seastate_source::Qb_bj(std::sqrt(8.0*E),Hm);
        return b<1.0 ? (b>0.0 ? alpha/3.14159265358979323846*Qb*sig/b : 0.0) : alpha/3.14159265358979323846*sig;
    }

    const double pi = 3.14159265358979323846;
    const double cpl = 16.0;            // cells per wave length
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

// the sea at the reference points: energy [m^2], mean frequency sig [rad/s], mean direction [rad]
void seastate_f::transfer_sea(ghostcell *pgc, double q[3]) const
{
    const seastate_grid &g = *e->grid;
    std::vector<double> v(size_t(g.nbin),0.0), w(v.size(),0.0);
    for(size_t n=0; n<tref_i.size(); ++n)
    {
    const float *N = e->N->spec(tref_i[n],tref_j[n]);
        for(int l=0; l<g.nsig; ++l)
        for(int m=0; m<g.ndir; ++m)
        v[size_t(l)*g.ndir+m] += double(N[g.bin(l,m)])*g.sig[l]*g.dsig[l]*g.dth[m]/tref_n;
    }
    MPI_Allreduce(v.data(),w.data(),int(w.size()),MPI_DOUBLE,MPI_SUM,pgc->mpi_comm);
    double E = 0.0, s = 0.0, x = 0.0, y = 0.0;
        for(int l=0; l<g.nsig; ++l)
        for(int m=0; m<g.ndir; ++m)
        {
        const double a = w[size_t(l)*g.ndir+m];
        E += a;
        s += a*g.sig[l];
        x += a*g.costh[m];
        y += a*g.sinth[m];
        }
    q[0] = E;
    q[1] = E>0.0 ? s/E : 0.0;
    q[2] = std::atan2(y,x);
}

void seastate_f::transfer_renew(lexer *p, ghostcell *pgc)
{
    if(ptrans==nullptr)
    {
        // not before the first solution
        if(iter_done<1)
        return;
    mswhy = "";
    }
    else
    {
    double q[3];
    transfer_sea(pgc,q);
        if(!(q[0]>0.0))
        return;

    // the depths: k of the mean frequency in all wet cells, the depth in the shallow ones
    const double Hs = 4.0*std::sqrt(mssea[0]);
    double c[4] = {0.0,0.0,0.0,0.0};
        SLICELOOP4
        {
        const double a = msd[size_t(i)*p->knoy+j], b = e->wet(i,j)==1 ? e->depth(i,j) : 0.0;
            if(!(a>0.0) && !(b>0.0))
            continue;
        const double r = std::fabs(a-b)/std::max(a,b);
            if(a>0.0 && b>0.0)
            {
            c[0] += r>1.0e-3 ? std::fabs(seastate_wavenumber(mssea[1],a)/seastate_wavenumber(mssea[1],b)-1.0) : 0.0;
            c[1] += 1.0;
            }
            if(std::max(a,b)<2.0*Hs)
            {
            c[2] += std::fabs(a-b);
            c[3] += std::max(a,b);
            }
        }
        for(double &v : c)
        v = pgc->globalsum(v);

    const bool deep = c[0]>0.02*c[1] || c[2]>0.03*c[3];
    const double r = std::sqrt(q[0]/mssea[0]);
    const bool sea = std::fabs(r-1.0)>0.1 || std::fabs(q[1]/mssea[1]-1.0)>0.05 || std::fabs(turn(q[2]-mssea[2]))>5.0*pi/180.0;
        if(!deep && !sea)
        return;
    mswhy = deep ? (sea ? "the depths and the sea have changed" : "the depths have changed") : "the sea has changed";
    }

    transfer_solve(p,pgc);
        if(ptrans==nullptr)
        return;

    transfer_sea(pgc,mssea);
    msd.assign(size_t(p->knox)*p->knoy,0.0);
        SLICELOOP4
        if(e->wet(i,j)==1)
        msd[size_t(i)*p->knoy+j] = e->depth(i,j);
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
    const double zlev = 1.0e-6*std::round(1.0e6*q[1]/q[0]);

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
    for(auto &r : ref)                  // one by one: the same on any number of ranks
    {
    std::vector<double> q(size_t(g.nbin),0.0);
    const int a = r.first-p->origin_i, b = r.second-p->origin_j;
        if(a>=0 && b>=0 && a<p->knox && b<p->knoy)
        {
        const float *N = e->N->spec(a,b);
            for(int l=0; l<g.nsig; ++l)
            for(int m=0; m<g.ndir; ++m)
            q[size_t(l)*g.ndir+m] = double(N[g.bin(l,m)])*g.sig[l]*g.dsig[l]*g.dth[m]/double(ref.size());
        }
    sum(q);
        for(size_t n=0; n<E.size(); ++n)
        E[n] += q[n];
    }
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

    // the bed with a sign, land negative: its height counts up to the depth of the water next to it, so that the shoreline of
    // a quay or a breakwater is at the face of its cells and that of a beach where the water ends
    std::vector<double> dl(d);
    for(int a=0; a<gx; ++a)
    for(int b=0; b<gy; ++b)
    if(!(d[size_t(a)*gy+b]>0.0))
    {
    double q[2] = {0.0,0.0}, r[2] = {0.0,0.0};
        for(int u=std::max(a-1,0); u<=std::min(a+1,gx-1); ++u)
        for(int v=std::max(b-1,0); v<=std::min(b+1,gy-1); ++v)
        {
        const double h = d[size_t(u)*gy+v];
            if(h>0.0)
            {
            const int n = (u==a || v==b) ? 0 : 1;
            q[n] += h;
            r[n] += 1.0;
            }
        }
        const int n = r[0]>0.0 ? 0 : 1;
        if(r[n]>0.0)
        dl[size_t(a)*gy+b] = std::max(d[size_t(a)*gy+b],-q[n]/r[n]);
    }

    // the depth and the shape of the shoreline (positive: water): linear between the centres of the cells of SEASTATE, or the
    // mean over those in a cell; land where half of them are land, or where land closes it from side to side
    auto sample = [&](double X, double Y, int nb)
    {
        const int a = std::min(std::max(int(std::upper_bound(xf.begin(),xf.end(),X)-xf.begin())-1,0),gx-1);
        const int b = std::min(std::max(int(std::upper_bound(yf.begin(),yf.end(),Y)-yf.begin())-1,0),gy-1);
        const double v = dl[size_t(a)*gy+b];
        if(nb==1)
        return v;
        const double x = 0.5*(xf[a]+xf[a+1]), y = 0.5*(yf[b]+yf[b+1]);
        const int a1 = std::min(std::max(X>x ? a+1 : a-1,0),gx-1), b1 = std::min(std::max(Y>y ? b+1 : b-1,0),gy-1);
        const double v1 = dl[size_t(a1)*gy+b], v2 = dl[size_t(a)*gy+b1], v3 = dl[size_t(a1)*gy+b1];
        const double u = a1!=a ? (X-x)/(0.5*(xf[a1]+xf[a1+1])-x) : 0.0, w = b1!=b ? (Y-y)/(0.5*(yf[b1]+yf[b1+1])-y) : 0.0;
        return (1.0-u)*((1.0-w)*v+w*v2)+u*((1.0-w)*v1+w*v3);
    };
    auto depths = [&](int nb, std::vector<double> &dm, std::vector<double> &shape)
    {
    const int ns = nb>1 ? 1 : cn, mx = px*nb, my = py*nb;
    const double dx = pc/nb;
    dm.assign(size_t(mx)*my,0.0);
    shape = dm;
        for(int a=0; a<mx; ++a)
        for(int b=0; b<my; ++b)
        {
        double w = 0.0, sw = 0.0, sl = 0.0;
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
                {
                ra[u] = rb[v] = 1;
                sl += z;
                }
            }
        const bool shut = *std::min_element(ra.begin(),ra.end())==1 || *std::min_element(rb.begin(),rb.end())==1;
        const bool land = (w<0.5*ns*ns || shut) && w<ns*ns;
        dm[size_t(a)*my+b] = land ? 0.0 : sw/w;
        shape[size_t(a)*my+b] = land ? std::min(sl/(ns*ns-w),-1.0e-3) : sw/w;
        }
    };

    // the frequencies shared out to the ranks, the largest grids first: |K|^2 and the energy flux, means over the points
    // of the file
    const int size = p->mpi_size, me = p->mpirank;
    std::vector<std::vector<float>> P(nf);
    std::vector<double> dm, shape;
    depths(1,dm,shape);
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

    // the losses: friction at the bed per frequency, breaking (Battjes and Janssen 1978, as in the source terms) of the whole
    // sea, whose energy at the points of the file comes from the solutions of all frequencies: solved again until its Hs
    // settles, at first with the Hs of the run. It also sets the reflection of the shores
    const bool brk = (p->A740==1);
    const double Cb = (p->A742==1) ? p->A743 : 0.0;
    std::vector<double> eb(size_t(nf)*nd,0.0), ecov(size_t(g.nbin),0.0);
    double sm = 0.0;
    for(int l=0; l<g.nsig; ++l)
    for(int m=0; m<g.ndir; ++m)
    {
    const double v = E[size_t(l)*g.ndir+m];
    const int k = int(std::lround(turn(g.theta[m]-th0-0.5*(nd-1)*dth)/dth+0.5*(nd-1)));
        if(!(std::fabs(turn(g.theta[m]-alpha))<85.0*pi/180.0))
        continue;
    sm += v*g.sig[l];
        if(k<0 || k>=nd)
        continue;
        for(int s=0; s<8; ++s)
        {
        const double u = ((g.sig[l]+((s+0.5)/8.0-0.5)*g.dsig[l])/(2.0*pi)-f0)/df;
            if(u<-0.5 || u>nf-0.5)
            continue;
        const double w = std::min(std::max(u,0.0),nf-1.0);
        const int n = std::min(int(w),nf-2);
        eb[size_t(n)*nd+k] += 0.125*v*(1.0-(w-n));
        eb[size_t(n+1)*nd+k] += 0.125*v*(w-n);
        ecov[size_t(l)*g.ndir+m] += 0.125;
        }
    }
    const double sig01 = sm/std::max(etot,1.0e-30);

    // the mean wave number of WAM of this sea by the depth, steps of 1 %
    const double h1 = 0.01;
    std::vector<double> kwam;
        if(brk && !(p->A732>=1))
        for(double h=h1; h<1.0e4 && kwam.size()<1400; h*=1.01)
        {
        double q = 0.0, r = 0.0;
            for(int l=0; l<g.nsig; ++l)
            if(el[l]>0.0)
            {
            q += el[l];
            r += el[l]/std::sqrt(seastate_wavenumber(g.sig[l],h));
            }
        kwam.push_back((q/r)*(q/r));
        }
    auto wam = [&](double h)
    {
        if(kwam.empty())
        return 0.0;
        const int n = int(std::lround(std::log(std::max(h,h1)/h1)/std::log(1.01)));
        return kwam[std::min(n,int(kwam.size())-1)];
    };

    // at the points: the energy of the run, and the part of it that K does not have
    std::vector<double> e0(wp.size(),0.0), e1(wp.size(),0.0), ek(wp.size(),0.0), cnt(wp.size(),0.0);
    // and the energy times the frequency: the long waves of a sea go further up a beach, they break at their own mean frequency
    std::vector<double> m0(wp.size(),0.0), m1(wp.size(),0.0), mk(wp.size(),0.0);
    {
    SLICELOOP4
    if(e->wet(i,j)==1)
    {
    const double A = ca*(p->XP[IP]-ox)+sa*(p->YP[JP]-oy), B = -sa*(p->XP[IP]-ox)+ca*(p->YP[JP]-oy);
    const int a = int(std::floor(A/pc)), b = int(std::floor(B/pc));
        if(a<0 || b<0 || a>=px || b>=py)
        continue;
    const float *N = e->N->spec(i,j);
    double t = 0.0, u = 0.0, ts = 0.0, us = 0.0;
        for(int l=0; l<g.nsig; ++l)
        for(int m=0; m<g.ndir; ++m)
        {
        const double v = double(N[g.bin(l,m)])*g.sig[l]*g.dsig[l]*g.dth[m];
        t += v;
        ts += v*g.sig[l];
        // turned by the refraction, a wave is still one that K has: the share of its frequency
        double q = 0.0;
            for(int k=0; k<g.ndir; ++k)
            q = std::max(q,ecov[size_t(l)*g.ndir+k]);
        u += v*(1.0-q);
        us += v*(1.0-q)*g.sig[l];
        }
    e0[size_t(a)*py+b] += t;
    e1[size_t(a)*py+b] += u;
    m0[size_t(a)*py+b] += ts;
    m1[size_t(a)*py+b] += us;
    cnt[size_t(a)*py+b] += 1.0;
    }
    sum(e0);
    sum(e1);
    sum(m0);
    sum(m1);
    sum(cnt);
    for(size_t c=0; c<e0.size(); ++c)
    {
    e0[c] /= std::max(cnt[c],1.0);
    e1[c] /= std::max(cnt[c],1.0);
    m0[c] = e0[c]>0.0 ? m0[c]/std::max(cnt[c],1.0)/e0[c] : sig01;
    m1[c] /= std::max(cnt[c],1.0);
    }
    }

    // again: from the sea of the last time, with its share of the incident energy
    if(mse.size()==e0.size()+1 && msturns==turns)
        for(size_t c=0; c<e0.size(); ++c)
        if(mse[c]>0.0 && wp[c]>0.0f)
        e0[c] = mse[c]*Hin*Hin/mse.back();

    // the sides along the first axis, low and high end of the second one: with zero gradient (A 712 2) the coast goes on beyond
    const int sd[4] = {p->A712_ym,p->A712_xp,p->A712_yp,p->A712_xm};
    const bool on[2] = {sd[turns]==2,sd[(turns+2)%4]==2};

    const bool shores = *std::min_element(shape.begin(),shape.end())<=0.0;
    double res = 0.0, sec = 0.0, change = 0.0;
    int rounds = 0;
    std::vector<float> wl;
    std::vector<std::vector<double>> xh, rh;
    for(; rounds<8; ++rounds)
    {
    seastate_mildslope *ms = nullptr;
    int nb = 0;
    for(int n=nf-1; n>=0; --n)
    if(owner[n]==me)
    {
        if(nbf[n]!=nb)
        {
        nb = nbf[n];
        depths(nb,dm,shape);
        delete ms;
        ms = new seastate_mildslope(px*nb,py*nb,pc/nb,dm,dref,shape,on[0],on[1]);
        // the shores reflect by the sea in front of them, in a deep shadow by at least 5 % of the incoming one
        wl.assign(dm.size(),0.0f);
            for(int a=0; a<px*nb; ++a)
            for(int b=0; b<py*nb; ++b)
            wl[size_t(a)*py*nb+b] = float(std::max(4.0*std::sqrt(e0[size_t(a/nb)*py+b/nb]),0.05*Hin));
        ms->shore(wl);
        wl.clear();
            if(brk)
            {
            wl.assign(dm.size(),0.0f);
                for(int a=0; a<px*nb; ++a)
                for(int b=0; b<py*nb; ++b)
                {
                const size_t c = size_t(a)*py*nb+b;
                    if(dm[c]>0.0)
                    wl[c] = float(breaking_rate(e0[size_t(a/nb)*py+b/nb],dm[c],m0[size_t(a/nb)*py+b/nb],wam(dm[c]),p->A741_alpha,p->A741_gamma));
                }
            }
        ms->loss(wl,Cb);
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

    // the breaking that these solutions hold, from the rank with the first frequency
    msw.assign(wp.size(),0.0);
        if(brk && owner[0]==me && !wl.empty())
        {
        const int nb = nbf[0];
        depths(nb,dm,shape);
            for(int a=0; a<px; ++a)
            for(int b=0; b<py; ++b)
            {
            double w = 0.0, c = 0.0;
                for(int u=0; u<nb; ++u)
                for(int v=0; v<nb; ++v)
                {
                const size_t t = (size_t(a)*nb+u)*py*nb+size_t(b)*nb+v;
                    if(dm[t]>0.0)
                    {
                    w += wl[t];
                    c += 1.0;
                    }
                }
            msw[size_t(a)*py+b] = w/std::max(c,1.0);
            }
        }
    sum(msw);

    // the energy of the sea with these solutions
    std::fill(ek.begin(),ek.end(),0.0);
    std::fill(mk.begin(),mk.end(),0.0);
    for(int n=0; n<nf; ++n)             // one by one: the same on any number of ranks
    {
    std::vector<double> q(ek.size(),0.0);
        if(owner[n]==me)
        for(size_t c=0; c<ek.size(); ++c)
        for(int k=0; k<nd; ++k)
        q[c] += double(P[n][c*nd*3+3*k])*eb[size_t(n)*nd+k];
    sum(q);
        for(size_t c=0; c<ek.size(); ++c)
        {
        ek[c] += q[c];
        mk[c] += 2.0*pi*(f0+n*df)*q[c];
        }
    }
        for(size_t c=0; c<ek.size(); ++c)
        if(ek[c]+e1[c]>0.0)
        m0[c] = (mk[c]+m1[c])/(ek[c]+e1[c]);
    // the next one from this and the last two rounds (Anderson 1965): waves that break less are higher further on, break
    // more there and so on, and taking the new Hs alone swings to and fro. x: the amplitude used, r: what comes out less x
    std::vector<double> x(ek.size(),0.0), r(ek.size(),0.0);
    change = 0.0;
    double q = 0.0;
        for(size_t c=0; c<ek.size(); ++c)
        if(wp[c]>0.0f)
        {
        x[c] = std::sqrt(e0[c]);
        r[c] = std::sqrt(ek[c]+e1[c])-x[c];
        change += 16.0*r[c]*r[c];
        q += 1.0;
        }
    change = std::sqrt(change/std::max(q,1.0))/Hin;
    xh.push_back(x);
    rh.push_back(r);
        if(xh.size()>3)
        {
        xh.erase(xh.begin());
        rh.erase(rh.begin());
        }
    // the combination of the differences with the smallest r
    const int nh = int(xh.size())-1;
    double a11 = 0.0, a12 = 0.0, a22 = 0.0, b1 = 0.0, b2 = 0.0, g1 = 0.0, g2 = 0.0;
        for(size_t c=0; c<ek.size() && nh>0; ++c)
        {
        const double u = r[c]-rh[nh-1][c], v = nh>1 ? r[c]-rh[0][c] : 0.0;
        a11 += u*u;
        a12 += u*v;
        a22 += v*v;
        b1 += u*r[c];
        b2 += v*r[c];
        }
        if(nh>0 && a11>0.0)
        {
        const double w = a11*a22-a12*a12;
            if(nh>1 && w>1.0e-6*a11*a22)
            {
            g1 = (b1*a22-b2*a12)/w;
            g2 = (b2*a11-b1*a12)/w;
            }
            else
            g1 = b1/a11;
        }
        for(size_t c=0; c<ek.size(); ++c)
        {
        double y = x[c]+0.6*r[c];
            if(nh>0)
            y -= g1*(x[c]-xh[nh-1][c]+0.6*(r[c]-rh[nh-1][c]));
            if(nh>1)
            y -= g2*(x[c]-xh[0][c]+0.6*(r[c]-rh[0][c]));
        // no further than from half to twice of what came out
        const double z = x[c]+r[c];
        y = std::min(std::max(y,0.5*z),2.0*z);
        e0[c] = y*y;
        }
        // without breaking the sea only sets the reflection of the shores: once is enough, without land none
        if((rounds>0 && (change<0.01 || !brk)) || (!brk && !shores))
        {
        ++rounds;
        break;
        }
    }
    res = pgc->globalmax(res);
    sec = pgc->globalmax(sec);
    mse = e0;
    mse.push_back(Hin*Hin);
    msturns = turns;
    const double fr[5] = {ox,oy,ca,sa,pc};
    std::copy(fr,fr+5,msf);
    msp[0] = px;
    msp[1] = py;
        if(!brk)
        msw.clear();
    ++msn;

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

    if(me==0 && msn>1)
    {
    const streamsize pr = cout.precision();
    cout<<setprecision(4)<<"SEASTATE diffraction (A 718 4) solved again at "<<tnew<<" s, "<<mswhy<<": incident Hs "<<Hin<<" m in "<<dref<<" m, "<<rounds
        <<(rounds==1 ? " round" : " rounds")<<(brk ? ", the last one changed Hs by "+std::to_string(int(std::lround(1000.0*change)))+" in 1000" : "")<<"; "
        <<pgc->timer()-t0<<" s"<<endl;
    cout.precision(pr);
    }
    else if(me==0)
    {
    const streamsize pr = cout.precision();
    cout<<setprecision(4)<<"SEASTATE diffraction (A 718 4): the waves around the structures from the mild-slope equation, "<<Lx<<" x "<<Ly<<" m, cells of "
        <<pc/nbf[nf-1]<<" m for the shortest waves of "<<lam<<" m and "<<pc/nbf[0]<<" m for the longest; "<<nf<<" frequencies "<<flo<<" to "<<fhi<<" Hz, "<<nd<<" directions of "<<dth*180.0/pi
        <<" deg around "<<g.theta[mm]*180.0/pi<<" deg; incident Hs "<<Hin<<" m in "<<dref<<" m; "<<pgc->timer()-t0<<" s ("<<sec
        <<" s in the solver), "<<rounds<<(rounds==1 ? " round" : " rounds")<<(brk ? " with breaking, the last one changed Hs by "+std::to_string(int(std::lround(1000.0*change)))+" in 1000" : "")<<", residual "<<setprecision(1)<<res<<endl;
    cout.precision(pr);
    }

    transfer_ini(p,pgc);

    MPI_Barrier(pgc->mpi_comm);
    if(me==0)
    std::remove(tname.c_str());
}

void seastate_f::transfer_losses(lexer *p, ghostcell*)
{
    // of the spectra of the run (second_begin has put them aside)
    const bool brk = (p->A740==1), fri = (p->A742==1);
    tloss.clear();
    if((!brk && !fri) || !tpat.empty())
    {
    ptsolv->loss_field(nullptr,0);
    return;
    }

    const seastate_grid &g = *e->grid;
    tloss.assign(size_t(p->knox)*p->knoy*g.nsig,0.0f);
    SLICELOOP4
    if(e->wet(i,j)==1)
    {
    const float *N = second_N->spec(i,j), *k = e->kw->spec(i,j);
    const double h = e->depth(i,j);
    double E0 = 0.0, E1 = 0.0, E2 = 0.0;
        for(int l=0; l<g.nsig; ++l)
        for(int m=0; m<g.ndir; ++m)
        {
        const double v = double(N[g.bin(l,m)])*g.sig[l]*g.dsig[l]*g.dth[m];
        E0 += v;
        E1 += v*g.sig[l];
        E2 += v/std::sqrt(double(k[l]));
        }
    const double w = brk && E0>0.0 ? breaking_rate(E0,h,E1/E0,p->A732>=1 ? 0.0 : (E0/E2)*(E0/E2),p->A741_alpha,p->A741_gamma) : 0.0;
        for(int l=0; l<g.nsig; ++l)
        {
        const double q = g.sig[l]/std::sinh(std::min(30.0,double(k[l])*h));
        tloss[(size_t(i)*p->knoy+j)*g.nsig+l] = float(w+(fri ? p->A743/(9.81*9.81)*q*q : 0.0));
        }
    }
    ptsolv->loss_field(&tloss,p->knoy);
}

double seastate_f::breaking(lexer *p, int ii, int jj, double r) const
{
    if(p->A718!=4 || msw.empty() || ptrans==nullptr)
    return r;

    const double u = ptrans->weight(ii+p->margin,jj+p->jmargin);
    const double x = p->XP[ii+marge]-msf[0], y = p->YP[jj+marge]-msf[1];
    const int a = int(std::floor((msf[2]*x+msf[3]*y)/msf[4])), b = int(std::floor((-msf[3]*x+msf[2]*y)/msf[4]));
    if(!(u>0.0) || a<0 || b<0 || a>=msp[0] || b>=msp[1])
    return r;

    return u*msw[size_t(a)*msp[1]+b] + (1.0-u)*r;
}
