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
                   absorbs, a steep one reflects; a solid (S 10 ..) is a
                   vertical wall and reflects all
    speed          of the waves by their height (Kirby and Dalrymple 1986)
    losses         breaking (A 740 1, Battjes and Janssen with A 741) of the
                   whole sea and friction at the bed (A 742 1, A 743) in the
                   solutions themselves. The sea comes from the solutions:
                   rounds until its Hs changes by less than 1 % of the
                   incident one, the first ones on cells of twice the
                   side with a third of the frequencies; from the sea
                   of the last time none of these. Reefs and skerries that the waves
                   break on let little through; without the losses the
                   waves behind them are far too high. The companion
                   solution (seastate_f::companion) has the same losses of
                   the run (transfer_losses), else they would count twice

    current        the waves of the solutions are on the current of the host
                   (A 753 2) or of A 720, where it is more than 1 % of their
                   group velocity: it turns them, makes them higher and
                   shorter against it, and stops short ones. Their
                   frequencies are then absolute ones (seastate_transfer::
                   flow). The direction about which the solver is linear is
                   the mean one of SEASTATE, smoothed over a wave length.
                   The companion solution has the current too. The energy
                   that the current makes longer or shorter goes to the bins
                   of its intrinsic frequency. Without a current everything
                   is as before

                   The frequencies are shared out to the ranks, one with
                   much work to several. K goes through the file
                   seastate-diffraction-1.r3k, -2 .. (format of
                   seastate_transfer) to all ranks, they are removed at the
                   end of the run; from there on everything is as with
                   A 718 3
  transfer_renew   K holds for the depths and the sea it was solved for. Runs
                   with SFLOW or NHFLOW and nonstationary runs solve again
                   when they have changed:
    depths         tide, surge, set-up, the bed: the wave number of the mean
                   frequency by 2 % in the mean of the wet cells, or the
                   mean depth of the shallow ones, less than twice the
                   incident Hs, where the waves break, by 3 % (the changes
                   without their sign; cells that dry or are flooded too)
    current        its change over the group velocity by 2 % in the mean of
                   the wet cells, together with that of the wave number, or
                   by 5 % in the mean of those with a current, by its
                   strength
    sea            at the reference points: Hs by 10 %, the mean frequency
                   by 5 %, the mean direction by 5 deg
                   The solution starts from the sea of the closest one of
                   those before. They stay in files until the end of the
                   run (the last 24), and one that is closer than half of
                   these limits is taken again: the tide comes back to its
                   levels. In
                   between K is held, the spectra around it are those of
                   the time, and the waves lose by breaking what the
                   solutions lose, not what their Hs gives in the depth of
                   now (breaking, for the force on the current, the roller):
                   the rate is steep in Hs/h, a set-up a few cm off would
                   take the force away that makes it. The waves are taken as in balance with the
                   sea at the offshore edge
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

    // the files of the solutions go with the program, also in a coupled run, which has no end of its own for the waves
    struct files
    {
        ~files() {for(const std::string &f : names) std::remove(f.c_str());}
        std::vector<std::string> names;
    } written;

    // the ranks first .. first+size-1 of the run, that share a frequency
    struct team : seastate_team
    {
        explicit team(MPI_Comm c) : comm(c) {}
        void send(const void *v, size_t bytes, int to) override {MPI_Send(v,int(bytes),MPI_BYTE,first+to,718,comm);}
        void recv(void *v, size_t bytes, int from) override {MPI_Recv(v,int(bytes),MPI_BYTE,first+from,718,comm,MPI_STATUS_IGNORE);}

        void sum(double *v, int n) override
        {
            gather(v,size_t(n));
            if(rank==0)
            for(int q=1; q<size; ++q)
            send(v,size_t(n)*sizeof(double),q);
            else
            recv(v,size_t(n)*sizeof(double),0);
        }

        // the sum on the first one
        template<class T> void gather(T *v, size_t n)
        {
            if(rank>0)
            {
            send(v,n*sizeof(T),0);
            return;
            }
            std::vector<T> u(size>1 ? n : 0);
            for(int q=1; q<size; ++q)
            {
            recv(u.data(),n*sizeof(T),q);
                for(size_t c=0; c<n; ++c)
                v[c] += u[c];
            }
        }

        MPI_Comm comm;
        int first = 0;
    };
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

// how far the depths of now and the sea q are from those of the solution s, 1: it has to be solved again. deep, sea: why
double seastate_f::transfer_distance(lexer *p, ghostcell *pgc, const own_solution &s, const double q[3], double &deep, double &sea) const
{
    // the depths: k of the mean frequency in all wet cells, the depth in the shallow ones; the current along the waves over their
    // group velocity, which is what it changes k by: in all cells and in those that have one
    const double Hs = 4.0*std::sqrt(s.sea[0]);
    double c[6] = {0.0,0.0,0.0,0.0,0.0,0.0};
        for(int ii=0; ii<p->knox; ++ii)
        for(int jj=0; jj<p->knoy; ++jj)
        {
        const double a = s.depth[size_t(ii)*p->knoy+jj], b = e->wet(ii,jj)==1 ? e->depth(ii,jj) : 0.0;
            if(!(a>0.0) && !(b>0.0))
            continue;
        const double r = std::fabs(a-b)/std::max(a,b);
            if(a>0.0 && b>0.0)
            {
            c[0] += r>1.0e-3 ? std::fabs(seastate_wavenumber(s.sea[1],a)/seastate_wavenumber(s.sea[1],b)-1.0) : 0.0;
            c[1] += 1.0;
            }
            if(std::max(a,b)<2.0*Hs)
            {
            c[2] += std::fabs(a-b);
            c[3] += std::max(a,b);
            }
        const double u0 = s.u.empty() ? 0.0 : double(s.u[size_t(ii)*p->knoy+jj]), v0 = s.v.empty() ? 0.0 : double(s.v[size_t(ii)*p->knoy+jj]);
        const double u1 = b>0.0 ? e->U(ii,jj) : 0.0, v1 = b>0.0 ? e->V(ii,jj) : 0.0;
            if(u0!=u1 || v0!=v1)
            {
            const double h = std::max(a,b), cg = seastate_cg(s.sea[1],seastate_wavenumber(s.sea[1],h),h);
            const double w = std::max(std::hypot(u0,v0),std::hypot(u1,v1))/cg, dw = std::hypot(u1-u0,v1-v0)/cg;
            c[0] += dw;
            c[4] += dw*w;
            c[5] += w;
            }
        }
        for(double &v : c)
        v = pgc->globalsum(v);

    deep = std::max(c[0]/std::max(0.02*c[1],1.0e-30),c[2]/std::max(0.03*c[3],1.0e-30));
    deep = std::max(deep,c[4]/std::max(0.05*c[5],1.0e-30));
    sea = std::max(std::fabs(std::sqrt(q[0]/s.sea[0])-1.0)/0.1,std::max(std::fabs(q[1]/s.sea[1]-1.0)/0.05,std::fabs(turn(q[2]-s.sea[2]))/(5.0*pi/180.0)));
    return std::max(deep,sea);
}

void seastate_f::transfer_renew(lexer *p, ghostcell *pgc)
{
    mswhy = "";
    msfrom = -1;

    if(ptrans==nullptr)
    {
        // not before the first solution
        if(iter_done<1)
        return;
    }
    else
    {
    double q[3], deep, sea;
    transfer_sea(pgc,q);
        if(!(q[0]>0.0))
        return;

        if(transfer_distance(p,pgc,msall[msnow],q,deep,sea)<=1.0)
        return;
    mswhy = deep>1.0 ? (sea>1.0 ? "the depths and the sea have changed" : "the depths have changed") : "the sea has changed";

    // the closest one of those before: the tide comes back to its levels
    double best = 0.0;
        for(int n=0; n<int(msall.size()); ++n)
        {
        double u, v;
        const double w = transfer_distance(p,pgc,msall[n],q,u,v);
            if(msfrom<0 || w<best)
            {
            msfrom = n;
            best = w;
            }
        }

        if(best<0.5)
        {
        msnow = msfrom;
        ++msagain;
            if(p->mpirank==0)
            cout<<"SEASTATE diffraction (A 718 4) at "<<tnew<<" s, "<<mswhy<<": the solution of "<<msall[msnow].time<<" s again"<<endl;
        tname = msall[msnow].file;
        transfer_ini(p,pgc);
        transfer_flow(p);
        return;
        }
    }

    own_solution s;
    transfer_solve(p,pgc,s);
        if(ptrans==nullptr)
        return;

    transfer_sea(pgc,s.sea);
    s.time = tnew;
    s.depth.assign(size_t(p->knox)*p->knoy,0.0);
        SLICELOOP4
        if(e->wet(i,j)==1)
        s.depth[size_t(i)*p->knoy+j] = e->depth(i,j);
    s.u.assign(s.depth.size(),0.0f);
    s.v = s.u;
        SLICELOOP4
        if(e->wet(i,j)==1)
        {
        s.u[size_t(i)*p->knoy+j] = float(e->U(i,j));
        s.v[size_t(i)*p->knoy+j] = float(e->V(i,j));
        }

        // no more than 24 of them
        if(msall.size()>=24)
        {
            if(p->mpirank==0)
            std::remove(msall.front().file.c_str());
        msall.erase(msall.begin());
        }
    msall.push_back(s);
    msnow = int(msall.size())-1;
    transfer_flow(p);
}

// the current that the solution in use was solved for, for the frequencies of its waves (seastate_transfer::flow)
void seastate_f::transfer_flow(lexer *p)
{
    const own_solution &s = msall[msnow];
    if(s.flow.empty())
    return;

    const size_t n = s.flow.size()/3;
    ptrans->flow(s.u0,s.v0,std::vector<float>(s.flow.begin(),s.flow.begin()+n),std::vector<float>(s.flow.begin()+n,s.flow.begin()+2*n),
                 std::vector<float>(s.flow.begin()+2*n,s.flow.end()));
}

void seastate_f::transfer_solve(lexer *p, ghostcell *pgc, own_solution &sol)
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

    // the solids (flagslice4), vertical walls whatever the cells of SEASTATE can show of their slope
    std::vector<double> wall(size_t(gx)*gy,0.0);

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

    // the current and the direction of the waves
    std::vector<double> cu(d.size(),0.0), cv(d.size(),0.0), tx(d.size(),0.0), ty(d.size(),0.0);
    double ex = 0.0, ey = 0.0, cmax = 0.0;
    SLICELOOP4
    if(e->wet(i,j)==1)
    {
    const double wx = ex, wy = ey, E = e->Hs(i,j)*e->Hs(i,j)/16.0;
    const float *N = e->N->spec(i,j);
        for(int l=0; l<g.nsig; ++l)
        for(int m=0; m<g.ndir; ++m)
        {
        const double a = double(N[g.bin(l,m)])*g.sig[l]*g.sig[l]*g.dth[m];
        ex += a*g.costh[m];
        ey += a*g.sinth[m];
        }
    const size_t c = size_t(i+p->origin_i)*gy+(j+p->origin_j);
    const double w = std::hypot(ex-wx,ey-wy), sm = e->Tm01(i,j)>0.0 ? 2.0*pi/e->Tm01(i,j) : 1.0;
        if(w>0.0 && E>0.0)
        {
        tx[c] = (ex-wx)/w;
        ty[c] = (ey-wy)/w;
        cmax = std::max(cmax,std::hypot(e->U(i,j),e->V(i,j))/seastate_cg(sm,seastate_wavenumber(sm,e->depth(i,j)),e->depth(i,j)));
        }
    cu[c] = e->U(i,j);
    cv[c] = e->V(i,j);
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

    // a current of more than 1 % of the group velocity somewhere
    const bool cur = pgc->globalmax(cmax)>0.01;
    if(cur)
    for(auto *v : {&cu,&cv,&tx,&ty})
    sum(*v);

    SLICELOOP4
    {
    const size_t c = size_t(i+p->origin_i)*gy+(j+p->origin_j);
    d[c] = e->wet(i,j)==1 ? e->depth(i,j) : -std::max(e->bed(i,j)-zlev,0.01);
    hs[c] = e->wet(i,j)==1 ? e->Hs(i,j) : 0.0;
    }
    ILOOP
    JLOOP
    if(p->flagslice4[IJ]<=0)
    wall[size_t(i+p->origin_i)*gy+(j+p->origin_j)] = 1.0;
    sum(wall);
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
    double uref = 0.0, vref = 0.0;
    for(auto &r : ref)
    if(cur)
    {
    uref += cu[size_t(r.first)*gy+r.second]/double(ref.size());
    vref += cv[size_t(r.first)*gy+r.second]/double(ref.size());
    }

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
    // the frequencies of the solutions are absolute ones: of an intrinsic one at the offshore edge, for a direction there
    auto absolute = [&](double sig, double t) {return cur ? sig+seastate_wavenumber(sig,dref)*(uref*std::cos(t)+vref*std::sin(t)) : sig;};
    double flo = absolute(g.sig[l0]-0.5*g.dsig[l0],mean)/(2.0*pi), fhi = absolute(g.sig[l1]+0.5*g.dsig[l1],mean)/(2.0*pi);

    // waves against a current are shorter, and need smaller cells: of nine tenths of the cells with water the longest k over that at
    // rest. Up to a third more the sixteen cells per wave length hold (still twelve)
    double shorter = 1.0;
    if(cur)
    {
    std::vector<double> v;
        for(int a=i0; a<=i1; ++a)
        for(int b=j0; b<=j1; ++b)
        {
        const size_t c = size_t(a)*gy+b;
            if(d[c]>0.0)
            {
            const double om = 2.0*pi*fhi, s = seastate_intrinsic(om,d[c],cu[c]*tx[c]+cv[c]*ty[c]);
            v.push_back(seastate_wavenumber(s,d[c])/seastate_wavenumber(om,d[c]));
            }
        }
    const size_t n = v.size()*9/10;
        if(n<v.size())
        {
        std::nth_element(v.begin(),v.begin()+n,v.end());
        shorter = std::max(0.75*v[n],1.0);
        }
    }

    // the shortest waves that Nmax cells hold with five cells per length: shorter ones stay without diffraction
    const double lmin = 5.0*std::sqrt(Lx*Ly/Nmax);
    const double fall = fhi;
    while(l1>l0+1 && length(fhi)<lmin)
    {
    --l1;
    fhi = absolute(g.sig[l1]+0.5*g.dsig[l1],mean)/(2.0*pi);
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
    const int cn = std::max(int(std::floor(lam/(cpl*shorter)/cell+0.01)),1);
    const double pc = cell*cn;
    const int px = int(std::floor(Lx/pc+1.0e-6)), py = int(std::floor(Ly/pc+1.0e-6));
    if(double(px)*py>Nmax)
    stop("the domain has more than "+std::to_string(int(Nmax))+" cells");

    // nb x nb cells of the mild-slope grid in one of them, for the frequency n
    std::vector<int> nbf(nf,1);
    for(int n=0; n<nf; ++n)
    {
    nbf[n] = std::max(int(std::ceil(pc/(length(f0+n*df)/(cpl*shorter))-0.05)),1);
    while(nbf[n]>1 && double(px)*py*nbf[n]*nbf[n]>1.3*Nmax)
    --nbf[n];
    }

    // the bed with a sign, land negative: its height counts up to the depth of the water next to it, so that the shoreline of
    // a quay or a breakwater is at the face of its cells and that of a beach where the water ends
    // (dl). In front of a solid the water is as deep as in its cells up to the wall: a shallow strip along it would trap waves (dw)
    std::vector<double> dl(d), dw(d);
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
        if(r[n]>0.0 && wall[size_t(a)*gy+b]>0.0)
        dw[size_t(a)*gy+b] = q[n]/r[n];
        if(r[n]>0.0)
        dl[size_t(a)*gy+b] = wall[size_t(a)*gy+b]>0.0 ? -q[n]/r[n] : std::max(d[size_t(a)*gy+b],-q[n]/r[n]);
    }

    const bool walls = *std::max_element(wall.begin(),wall.end())>0.0;
    std::vector<double> dd(dl);
    for(size_t c=0; c<dd.size() && walls; ++c)
    if(wall[c]>0.0 && dw[c]>0.0)
    dd[c] = dw[c];

    // the current next to land: that of the water along it, the directions of the waves as they are
    std::vector<double> ul(cu), vl(cv);
    if(cur)
    for(int a=0; a<gx; ++a)
    for(int b=0; b<gy; ++b)
    if(!(d[size_t(a)*gy+b]>0.0))
    {
    double x = 0.0, y = 0.0, r = 0.0;
        for(int u=std::max(a-1,0); u<=std::min(a+1,gx-1); ++u)
        for(int v=std::max(b-1,0); v<=std::min(b+1,gy-1); ++v)
        if(d[size_t(u)*gy+v]>0.0)
        {
        const double w = (u==a || v==b) ? 2.0 : 1.0;
        x += w*cu[size_t(u)*gy+v];
        y += w*cv[size_t(u)*gy+v];
        r += w;
        }
        if(r>0.0)
        {
        ul[size_t(a)*gy+b] = x/r;
        vl[size_t(a)*gy+b] = y/r;
        }
    }

    // the depth and the shape of the shoreline (positive: water): linear between the centres of the cells of SEASTATE, or the
    // mean over those in a cell; land where half of them are land, or where land closes it from side to side
    auto sample = [&](const std::vector<double> &dl, double X, double Y, int nb)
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
        double w = 0.0, sw = 0.0, sz = 0.0, sl = 0.0;
        std::vector<int> ra(ns,0), rb(ns,0);
            for(int u=0; u<ns; ++u)
            for(int v=0; v<ns; ++v)
            {
            const double A = (a+(u+0.5)/ns)*dx, B = (b+(v+0.5)/ns)*dx, z = sample(dl,ox+ca*A-sa*B,oy+sa*A+ca*B,nb);
                if(z>0.0)
                {
                w += 1.0;
                sz += z;
                sw += walls ? std::max(sample(dd,ox+ca*A-sa*B,oy+sa*A+ca*B,nb),z) : z;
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
        shape[size_t(a)*my+b] = land ? std::min(sl/(ns*ns-w),-1.0e-3) : sz/w;
        }
    };

    // the cells of the mild-slope grid with a solid in the cells of SEASTATE that their depth comes from
    auto solids = [&](int nb)
    {
    const int mx = px*nb, my = py*nb;
    const double dx = pc/nb;
    std::vector<char> v(size_t(mx)*my,0);
        for(int a=0; a<mx; ++a)
        for(int b=0; b<my; ++b)
        for(int s=0; s<9; ++s)
        {
        const double u = (s/3-1)*0.5*std::max(cell,dx), w = (s%3-1)*0.5*std::max(cell,dx), A = (a+0.5)*dx+u, B = (b+0.5)*dx+w, X = ox+ca*A-sa*B, Y = oy+sa*A+ca*B;
        const int i1 = std::min(std::max(int(std::upper_bound(xf.begin(),xf.end(),X)-xf.begin())-1,0),gx-1);
        const int j1 = std::min(std::max(int(std::upper_bound(yf.begin(),yf.end(),Y)-yf.begin())-1,0),gy-1);
            if(wall[size_t(i1)*gy+j1]>0.0)
            v[size_t(a)*my+b] = 1;
        }
    return v;
    };

    // the current in the frame of the box on the cells of the mild-slope grid
    auto currents = [&](int nb, std::vector<float> &u, std::vector<float> &v)
    {
    const int ns = nb>1 ? 1 : cn, mx = px*nb, my = py*nb;
    const double dx = pc/nb;
    u.assign(size_t(mx)*my,0.0f);
    v = u;
        for(int a=0; a<mx; ++a)
        for(int b=0; b<my; ++b)
        {
        double x = 0.0, y = 0.0;
            for(int s=0; s<ns*ns; ++s)
            {
            const double A = (a+(s/ns+0.5)/ns)*dx, B = (b+(s%ns+0.5)/ns)*dx, X = ox+ca*A-sa*B, Y = oy+sa*A+ca*B;
            x += sample(ul,X,Y,nb)/(ns*ns);
            y += sample(vl,X,Y,nb)/(ns*ns);
            }
        u[size_t(a)*my+b] = float(ca*x+sa*y);
        v[size_t(a)*my+b] = float(ca*y-sa*x);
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

    // the frequencies on the ranks: owner, the first one, and how many. A frequency with more work than its share of all goes to
    // 2, 4, 8 .. ranks, together one part each (seastate_mildslope); they come first on these, the others follow where there is
    // the least work. The work grows with the 1.15 power of the cells
    std::vector<int> owner(nf,0), ranks(nf,1);
    std::vector<char> use(nf,1);
    auto schedule = [&]()
    {
        std::vector<double> load(size,0.0);
        double all = 0.0;
        for(int n=0; n<nf; ++n)
        if(use[n])
        all += std::pow(double(nbf[n]),2.3);
        int next = 0;
        for(int n=nf-1; n>=0; --n)
        if(use[n])
        {
        double w = std::pow(double(nbf[n]),2.3);
        int g = 1;
            while(next+2*g<=size)
            {
                if(w<1.2*all/size || g>=64)
                break;
            g *= 2;
            w *= 0.6;
            }
        ranks[n] = g;
            if(g>1)
            {
            owner[n] = next;
            next += g;
            }
            else
            owner[n] = int(std::min_element(load.begin(),load.end())-load.begin());
            for(int q=owner[n]; q<owner[n]+g; ++q)
            load[q] += w;
        }
    };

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
    const double v = E[size_t(l)*g.ndir+m], fa = cur ? (absolute(g.sig[l],g.theta[m])-g.sig[l])/(2.0*pi) : 0.0;
    const int k = int(std::lround(turn(g.theta[m]-th0-0.5*(nd-1)*dth)/dth+0.5*(nd-1)));
        if(!(std::fabs(turn(g.theta[m]-alpha))<85.0*pi/180.0))
        continue;
    sm += v*g.sig[l];
        if(k<0 || k>=nd)
        continue;
        for(int s=0; s<8; ++s)
        {
        const double u = ((g.sig[l]+((s+0.5)/8.0-0.5)*g.dsig[l])/(2.0*pi)+fa-f0)/df;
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

    // turned by the refraction, a wave is still one that K has: the share of its frequency
    std::vector<double> has(g.nsig,0.0);
    for(int l=0; l<g.nsig; ++l)
    has[l] = *std::max_element(&ecov[size_t(l)*g.ndir],&ecov[size_t(l)*g.ndir]+g.ndir);

    // at the points: the energy of the run, and the part of it that K does not have
    std::vector<double> e0(wp.size(),0.0), e1(wp.size(),0.0), ek(wp.size(),0.0), cnt(wp.size(),0.0);
    // and the energy times the frequency: the long waves of a sea go further up a beach, they break at their own mean frequency
    std::vector<double> m0(wp.size(),0.0), m1(wp.size(),0.0), mk(wp.size(),0.0);
    // with a current: the direction of the waves (model frame) by their energy and the current at the points
    std::vector<double> wex(cur ? wp.size() : 0,0.0), wey(wex), pu(wex), pv(wex);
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
        double in = has[l];
            // the share of the bin in the band, by the absolute frequency
            if(cur)
            {
            const double f = (g.sig[l]+double(e->kw->spec(i,j)[l])*(e->U(i,j)*g.costh[m]+e->V(i,j)*g.sinth[m]))/(2.0*pi), w = g.dsig[l]/(2.0*pi);
            in = std::min(std::max((std::min(f+0.5*w,fhi)-std::max(f-0.5*w,flo))/w,0.0),1.0);
            }
        t += v;
        ts += v*g.sig[l];
        u += v*(1.0-in);
        us += v*(1.0-in)*g.sig[l];
        }
        if(cur)
        {
        const size_t c = size_t(i+p->origin_i)*gy+(j+p->origin_j), o = size_t(a)*py+b;
        wex[o] += t*tx[c];
        wey[o] += t*ty[c];
        pu[o] += e->U(i,j);
        pv[o] += e->V(i,j);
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
    if(cur)
    for(auto *v : {&wex,&wey,&pu,&pv})
    sum(*v);
    for(size_t c=0; c<pu.size(); ++c)
    {
    pu[c] /= std::max(cnt[c],1.0);
    pv[c] /= std::max(cnt[c],1.0);
    }
    for(size_t c=0; c<e0.size(); ++c)
    {
    e0[c] /= std::max(cnt[c],1.0);
    e1[c] /= std::max(cnt[c],1.0);
    m0[c] = e0[c]>0.0 ? m0[c]/std::max(cnt[c],1.0)/e0[c] : sig01;
    m1[c] /= std::max(cnt[c],1.0);
    }
    }

    // again: from the sea of the last time, with its share of the incident energy
    const std::vector<double> none, &mse = msfrom>=0 ? msall[msfrom].energy : none;
    const bool known = mse.size()==e0.size()+1 && msall[msfrom].turns==turns;
    if(known)
        for(size_t c=0; c<e0.size(); ++c)
        if(mse[c]>0.0 && wp[c]>0.0f)
        e0[c] = mse[c]*Hin*Hin/mse.back();
    // the direction at the points, by energy, over about a wave length: where it jumps, at the edge of a shadow, it would scatter
    // waves. It only says where the solver follows the current exactly, for the others the error is of the second order in their angle
    if(cur)
    {
    const int w = std::max(int(0.5*2.0*pi/seastate_wavenumber(sig01,std::max(dmean,0.1))/pc+0.5),1);
        for(int t=0; t<3; ++t)
        for(int s=0; s<2; ++s)
        for(std::vector<double> *v : {&wex,&wey})
        {
        const std::vector<double> o(*v);
        const int n = s==0 ? px : py, st = s==0 ? py : 1, rows = s==0 ? py : px, sr = s==0 ? 1 : py;
            for(int a=0; a<rows; ++a)
            {
            double q = 0.0;
                for(int b=-w; b<n; ++b)
                {
                if(b+w<n)
                q += o[size_t(a)*sr+size_t(b+w)*st];
                if(b-w-1>=0)
                q -= o[size_t(a)*sr+size_t(b-w-1)*st];
                if(b>=0)
                (*v)[size_t(a)*sr+size_t(b)*st] = q;
                }
            }
        }
    }
    // the direction of the waves at a cell, linear between the points, those on land without one
    auto towards = [&](double a, double b)
    {
        const double u = std::min(std::max(a-0.5,0.0),px-1.0), v = std::min(std::max(b-0.5,0.0),py-1.0);
        const int i0 = std::min(int(u),std::max(px-2,0)), j0 = std::min(int(v),std::max(py-2,0));
        double x = 1.0e-6*ca, y = 1.0e-6*sa;
        for(int s=0; s<4; ++s)
        {
        const int i1 = std::min(i0+s/2,px-1), j1 = std::min(j0+s%2,py-1);
        const size_t c = size_t(i1)*py+j1;
        const double l = std::hypot(wex[c],wey[c]), w = (s/2==0 ? 1.0-u+i0 : u-i0)*(s%2==0 ? 1.0-v+j0 : v-j0);
            if(l>0.0)
            {
            x += w*wex[c]/l;
            y += w*wey[c]/l;
            }
        }
        return float(std::atan2(ca*y-sa*x,ca*x+sa*y));
    };
    // the current along them at a point
    auto along = [&](size_t c)
    {
        const double l = std::hypot(wex[c],wey[c]);
        return l>0.0 ? (pu[c]*wex[c]+pv[c]*wey[c])/l : 0.0;
    };
    // k of the mean frequency at a point over that without the current, for the limit of the steepness
    auto steeper = [&](size_t c)
    {
        const double u = cur ? along(c) : 0.0;
        if(u==0.0 || !(dp[c]>0.0f))
        return 1.0;
        const double om = absolute(sig01,mean);
        return seastate_wavenumber(seastate_intrinsic(om,dp[c],u),dp[c])/seastate_wavenumber(sig01,dp[c]);
    };

    // the sides along the first axis, low and high end of the second one: with zero gradient (A 712 2) the coast goes on beyond
    const int sd[4] = {p->A712_ym,p->A712_xp,p->A712_yp,p->A712_xm};
    const bool on[2] = {sd[turns]==2,sd[(turns+2)%4]==2};

    const bool shores = *std::min_element(shape.begin(),shape.end())<=0.0;
    double res = 0.0, sec = 0.0, change = 0.0;
    int rounds = 0, nrough = 0;
    std::vector<double> msw;        // the breaking dissipation D/E at the points
    std::vector<float> wl;
    // the first rounds only look for the sea: on cells of twice the side, and one frequency for three with their energy. Not
    // from the sea of the last time, that is as good. er, fr: the energy and the frequency that each one stands for
    const std::vector<int> fine = nbf;
    std::vector<double> er = eb, fr(nf,0.0), rc;
        for(int n=0; n<nf; ++n)
        fr[n] = f0+n*df;
    bool rough = (brk || shores) && !known && nbf[nf-1]>1;
        if(rough)
        {
        std::fill(er.begin(),er.end(),0.0);
        std::vector<double> en(nf,0.0), ef(nf,0.0);
            for(int n=0; n<nf; ++n)
            {
            const int q = nf<6 ? n : std::min(n/3*3+1,nf-1);
                for(int k=0; k<nd; ++k)
                {
                er[size_t(q)*nd+k] += eb[size_t(n)*nd+k];
                en[q] += eb[size_t(n)*nd+k];
                ef[q] += eb[size_t(n)*nd+k]*fr[n];
                }
            }
            for(int n=0; n<nf; ++n)
            {
            use[n] = en[n]>0.0;
            fr[n] = use[n] ? ef[n]/en[n] : fr[n];
            nbf[n] = (nbf[n]+1)/2;
            }
        }
    std::vector<std::vector<double>> xh, rh;
    for(; rounds<14; ++rounds)
    {
    schedule();
    seastate_mildslope *ms = nullptr;
    int nb = 0;
    team tm(pgc->mpi_comm);
    tm.first = -1;
    for(int n=nf-1; n>=0; --n)
    if(use[n] && me>=owner[n] && me<owner[n]+ranks[n])
    {
        if(nbf[n]!=nb || owner[n]!=tm.first || ranks[n]!=tm.size)
        {
        nb = nbf[n];
        tm.first = owner[n];
        tm.size = ranks[n];
        tm.rank = me-owner[n];
        depths(nb,dm,shape);
        delete ms;
        ms = new seastate_mildslope(px*nb,py*nb,pc/nb,dm,dref,shape,on[0],on[1],cur ? 24 : 8);
        ms->share(&tm);
            if(walls)
            ms->solid(solids(nb));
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
            std::vector<double> ks;
                for(size_t c=0; c<wp.size() && cur && !kwam.empty(); ++c)
                ks.push_back(steeper(c));
                for(int a=0; a<px*nb; ++a)
                for(int b=0; b<py*nb; ++b)
                {
                const size_t c = size_t(a)*py*nb+b, t = size_t(a/nb)*py+b/nb;
                    if(dm[c]>0.0)
                    wl[c] = float(breaking_rate(e0[t],dm[c],m0[t],ks.empty() ? wam(dm[c]) : wam(dm[c])*ks[t],p->A741_alpha,p->A741_gamma));
                }
            }
        ms->loss(wl,Cb);
            if(cur)
            {
            std::vector<float> u, v, t(dm.size());
            currents(nb,u,v);
                for(int a=0; a<px*nb; ++a)
                for(int b=0; b<py*nb; ++b)
                t[size_t(a)*py*nb+b] = towards((a+0.5)/nb,(b+0.5)/nb);
            ms->current(u,v,t,ca*uref+sa*vref,ca*vref-sa*uref,turn(mean-alpha));
            }
        }
    const int mx = px*nb, my = py*nb;
    std::vector<std::vector<float>> K, U, V;
    ms->solve(f0+n*df,th,K,U,V);
    res = std::max(res,ms->residual);
    sec += ms->seconds;
    // the last entries: the cells with water
    std::vector<float> &w = P[n];
    w.assign(size_t(px)*py*(nd*3+1),0.0f);
    const size_t w0 = size_t(px)*py*nd*3;
        for(int a=0; a<mx; ++a)
        for(int b=0; b<my; ++b)
        {
        const size_t c = size_t(a)*my+b, t = size_t(a/nb)*py+b/nb;
            if(!(dm[c]>0.0))
            continue;
            if(tm.rank==0)
            w[w0+t] += 1.0f;
            for(int k=0; k<nd; ++k)
            {
            float *o = &P[n][t*nd*3+3*k];
            o[0] += K[k][c];
            o[1] += U[k][c]*K[k][c];
            o[2] += V[k][c]*K[k][c];
            }
        }
    tm.gather(w.data(),w.size());
        if(owner[n]!=me)
        {
        w = std::vector<float>();
        continue;
        }
        for(size_t c=0; c<size_t(px)*py; ++c)
        for(int k=0; k<nd; ++k)
        {
        float *o = &P[n][c*nd*3+3*k];
        const float r = o[0]>0.0f ? 1.0f/std::max(o[0],std::hypot(o[1],o[2])) : 0.0f;
        const float x = o[1]*r, y = o[2]*r;
        o[0] /= std::max(w[w0+c],1.0f);
        o[1] = float(ca)*x-float(sa)*y;             // in the frame of the model
        o[2] = float(sa)*x+float(ca)*y;
        }
    }
    delete ms;

    // the breaking that these solutions hold, from the rank with the first frequency
    msw.assign(wp.size(),0.0);
        if(brk && !rough && owner[0]==me && !wl.empty())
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
    if(use[n])
    {
    std::vector<double> q(ek.size(),0.0);
        if(owner[n]==me)
        for(size_t c=0; c<ek.size(); ++c)
        for(int k=0; k<nd; ++k)
        q[c] += double(P[n][c*nd*3+3*k])*er[size_t(n)*nd+k];
    sum(q);
        if(cur)
        {
        // their intrinsic frequency here
            for(size_t c=0; c<ek.size(); ++c)
            {
            ek[c] += q[c];
            mk[c] += q[c]*seastate_intrinsic(2.0*pi*fr[n],dp[c],along(c));
            }
        continue;
        }
        for(size_t c=0; c<ek.size(); ++c)
        {
        ek[c] += q[c];
        mk[c] += 2.0*pi*fr[n]*q[c];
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
        // the same sea as in the last rough round: what the fine cells give more. The steps of the rough rounds go on with it
        if(!rc.empty())
        {
        for(auto &h : rh)
            for(size_t c=0; c<r.size(); ++c)
            h[c] += r[c]-rc[c];
        xh.pop_back();
        rh.pop_back();
        rc.clear();
        }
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
        // without breaking the sea only sets the reflection of the shores: that of a rough round or of the last time is enough
        if(rough)
        {
        ++nrough;
            if(change<0.005 || !brk || nrough>=8)
            {
            rough = false;
            nbf = fine;
            er = eb;
            std::fill(use.begin(),use.end(),1);
                for(int n=0; n<nf; ++n)
                fr[n] = f0+n*df;
                for(size_t c=0; c<x.size(); ++c)
                e0[c] = x[c]*x[c];
            rc = r;
            }
        }
        else if(change<0.01 || (!brk && (rounds>0 || known || !shores)))
        {
        ++rounds;
        break;
        }
    }
    res = pgc->globalmax(res);
    sec = pgc->globalmax(sec);
    sol.energy = e0;
    sol.energy.push_back(Hin*Hin);
    sol.turns = turns;
    sol.u0 = uref;
    sol.v0 = vref;
    sol.flow.clear();
        if(cur)
        {
        // on the cells of seastate_transfer::map, with the halo
        const int mi = p->margin, mj = p->jmargin, ni = p->knox+2*mi, nj = p->knoy+2*mj;
        sol.flow.assign(size_t(ni)*nj*3,0.0f);
            for(int a=0; a<ni; ++a)
            for(int b=0; b<nj; ++b)
            {
            const int u = a-mi+p->origin_i, v = b-mj+p->origin_j;
                if(u<0 || v<0 || u>=gx || v>=gy)
                continue;
            const size_t c = size_t(a)*nj+b, o = size_t(u)*gy+v;
            sol.flow[c] = float(cu[o]);
            sol.flow[c+size_t(ni)*nj] = float(cv[o]);
            sol.flow[c+2*size_t(ni)*nj] = float(std::max(d[o],0.0));
            }
        }
    sol.frame = {ox,oy,ca,sa,pc};
    sol.nx = px;
    sol.ny = py;
        if(brk)
        sol.breaking = msw;
    ++msn;

    // the file, a row of points at a time
    sol.file = "seastate-diffraction-"+std::to_string(msn)+".r3k";
    tname = sol.file;
        if(me==0)
        written.names.push_back(sol.file);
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
        <<" s in the solver"<<(cur ? ", on the current" : "")<<"), "<<rounds<<(rounds==1 ? " round" : " rounds")<<(brk ? " with breaking, the last one changed Hs by "+std::to_string(int(std::lround(1000.0*change)))+" in 1000" : "")<<", residual "<<setprecision(1)<<res<<endl;
    cout.precision(pr);
    }

    transfer_ini(p,pgc);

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
    if(p->A718!=4 || ptrans==nullptr || msall.empty() || msall[msnow].breaking.empty())
    return r;

    const own_solution &s = msall[msnow];
    const double u = ptrans->weight(ii+p->margin,jj+p->jmargin);
    const double x = p->XP[ii+marge]-s.frame[0], y = p->YP[jj+marge]-s.frame[1];
    const int a = int(std::floor((s.frame[2]*x+s.frame[3]*y)/s.frame[4])), b = int(std::floor((-s.frame[3]*x+s.frame[2]*y)/s.frame[4]));
    if(!(u>0.0) || a<0 || b<0 || a>=s.nx || b>=s.ny)
    return r;

    return u*s.breaking[size_t(a)*s.ny+b] + (1.0-u)*r;
}
